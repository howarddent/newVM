{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later

  newVM is free software: you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free
  Software Foundation, either version 3 of the License, or (at your
  option) any later version. It is distributed WITHOUT ANY WARRANTY; see
  the file LICENSE at the top of the repository for details.
}

unit uweaklapgmsh;

{*******************************************************************************

     The capacitor of uweaklapmodel.pas on an unstructured mesh of
     triangles made by gmsh, solved with the FEM4 library and PARDISO
     (compare uweaklapfem.pas, which uses the demo's square grid).

     MESH. A .geo file is written to the temporary folder: the box, and
     the two plates as lines embedded in its surface, so that element
     edges lie along them. The element size is set by two distance
     fields, not by the points: SizeEnd at the four plate ends, where
     the charge density is singular, and SizePlate along the plates,
     each growing linearly to SizeFar half a unit away. gmsh is run as a
     program (Sto_ShellExecute, "gmsh file.geo -2") and the mesh read
     back by TGmsh in its version 1 format, as the FEM4 examples do.
     Physical groups mark the wall (1), top plate (2) and bottom plate
     (3) line elements, and those give the fixed nodes.

     SOLVE. One TFace_T3V1 a triangle, TAssembly with the fixed nodes
     eliminated, TripletsToSparse, PardisoSolve. The charge on a plate
     node is the reaction K u there; Sigma is that over the half-lengths
     of the plate edges meeting at the node.

     LOOKING THINGS UP. The triangles are sorted into a square array of
     bins by their bounding boxes; Locate finds the triangle holding a
     point from its bin. ValueAt is the linear interpolant there and
     FieldAt minus its gradient, constant in a triangle.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM, newVMsparse;

type
  TTriangle = array[0..2] of Integer;

  { TGmshCapacitor }
  TGmshCapacitor = class
  private
    FBins: array of array of Integer;
    FNBin: Integer;
    FLast: Integer;
    procedure BuildBins;
    function Inside(T: Integer; PX, PY: Double; out L0, L1, L2: Double): Boolean;
  public
    NNodes, NTri: Integer;
    X, Y, U: TDoubleArray;
    Tri: array of TTriangle;
    PlateX, SigmaTop: TVMobj;          { (1, top plate nodes), by x }
    QTop, QBot: Double;
    Unknowns, NonZeros: Integer;
    MeshMs, AssembleMs, SolveMs: Double;
    { plates at y = +-HalfSep, |x| <= HalfWidth. Raises an exception if
      gmsh cannot be run. }
    constructor Create(HalfSep, HalfWidth, SizeEnd, SizePlate, SizeFar: Double);
    function Locate(PX, PY: Double; out L0, L1, L2: Double): Integer;
    function ValueAt(PX, PY: Double): Double;
    procedure FieldAt(PX, PY: Double; out EX, EY: Double);
    { the solution at the nodes of an N x N grid on -1 .. 1 }
    function SampleGrid(N: Integer): TVMobj;
  end;

implementation

uses
  hirestimer, CXS.FEMLAP.ShellExec, CXS.FEMLAP.Gmsh, CXS.FEMLAP.Assembly,
  CXS.FEMLAP.Face_T3V1;

const
{$IFDEF WINDOWS}
  GmshExecutable = 'c:\gmsh\gmsh.exe';
{$ELSE}
  GmshExecutable = 'gmsh';
{$ENDIF}

constructor TGmshCapacitor.Create(HalfSep, HalfWidth, SizeEnd, SizePlate,
  SizeFar: Double);
var
  Base: string;
  Geo: TextFile;
  FS: TFormatSettings;
  Gmsh: TGmsh;
  Code: Cardinal;
  T0, S, Len: Double;
  I, J, K, N0, N1, MSize, Cnt, NTop: Integer;
  IsFixed: TBooleanArray;
  Known, React, HalfLen: TDoubleArray;
  OldToNew, R1, C1, Order: TIntegerArray;
  V1: TDoubleArray;
  NodeId: array[0..2] of Integer;
  Elem: TFace_T3V1;
  Assembly: TAssembly;
  Ke, Fe, Fg, Ug: TVMobj;
  Kg: TVMSparseMtx;
  Touches: Boolean;

  function Num(V: Double): string;
  begin
    Result := FloatToStrF(V, ffGeneral, 12, 0, FS);
  end;

  procedure SetElem(T: Integer);
  var
    Q: Integer;
  begin
    for Q := 0 to 2 do begin
      NodeId[Q] := Tri[T][Q];
      Elem.NodeId[Q] := NodeId[Q];
      Elem.CoordX[Q] := X[NodeId[Q]];
      Elem.CoordY[Q] := Y[NodeId[Q]];
      Elem.CoordZ[Q] := 0;
    end;
    Elem.Calc;
  end;

begin
  inherited Create;
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  Base := GetTempDir + 'weaklaplace_' + IntToStr(GetProcessID);

  T0 := HighResTimer.MilliSeconds;
  AssignFile(Geo, Base + '.geo');
  Rewrite(Geo);
  WriteLn(Geo, 'Mesh.MshFileVersion = 1;');
  WriteLn(Geo, 'Point(1) = {-1, -1, 0};  Point(2) = {1, -1, 0};');
  WriteLn(Geo, 'Point(3) = {1, 1, 0};    Point(4) = {-1, 1, 0};');
  WriteLn(Geo, 'Point(5) = {', Num(-HalfWidth), ', ', Num(HalfSep), ', 0};');
  WriteLn(Geo, 'Point(6) = {', Num(HalfWidth), ', ', Num(HalfSep), ', 0};');
  WriteLn(Geo, 'Point(7) = {', Num(-HalfWidth), ', ', Num(-HalfSep), ', 0};');
  WriteLn(Geo, 'Point(8) = {', Num(HalfWidth), ', ', Num(-HalfSep), ', 0};');
  WriteLn(Geo, 'Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {4, 1};');
  WriteLn(Geo, 'Line(5) = {5, 6};  Line(6) = {7, 8};');
  WriteLn(Geo, 'Curve Loop(1) = {1, 2, 3, 4};  Plane Surface(1) = {1};');
  WriteLn(Geo, 'Curve{5, 6} In Surface{1};');
  WriteLn(Geo, 'Field[1] = Distance;  Field[1].PointsList = {5, 6, 7, 8};');
  WriteLn(Geo, 'Field[2] = Threshold;  Field[2].InField = 1;');
  WriteLn(Geo, 'Field[2].SizeMin = ', Num(SizeEnd), ';  Field[2].SizeMax = ', Num(SizeFar), ';');
  WriteLn(Geo, 'Field[2].DistMin = 0;  Field[2].DistMax = 0.5;');
  WriteLn(Geo, 'Field[3] = Distance;  Field[3].CurvesList = {5, 6};  Field[3].Sampling = 200;');
  WriteLn(Geo, 'Field[4] = Threshold;  Field[4].InField = 3;');
  WriteLn(Geo, 'Field[4].SizeMin = ', Num(SizePlate), ';  Field[4].SizeMax = ', Num(SizeFar), ';');
  WriteLn(Geo, 'Field[4].DistMin = 0;  Field[4].DistMax = 0.5;');
  WriteLn(Geo, 'Field[5] = Min;  Field[5].FieldsList = {2, 4};');
  WriteLn(Geo, 'Background Field = 5;');
  WriteLn(Geo, 'Mesh.MeshSizeFromPoints = 0;  Mesh.MeshSizeFromCurvature = 0;');
  WriteLn(Geo, 'Mesh.MeshSizeExtendFromBoundary = 0;');
  WriteLn(Geo, 'Physical Curve(1) = {1, 2, 3, 4};');
  WriteLn(Geo, 'Physical Curve(2) = {5};  Physical Curve(3) = {6};');
  WriteLn(Geo, 'Physical Surface(4) = {1};');
  CloseFile(Geo);

  DeleteFile(Base + '.msh');
  Code := 1;
  if not Sto_ShellExecute(GmshExecutable, [Base + '.geo', '-2', '-v', '0'],
    Code, 120000, True) or (Code <> 0) or not FileExists(Base + '.msh') then
    raise Exception.Create('gmsh could not be run, or made no mesh (is it installed?)');

  Gmsh := TGmsh.Create;
  try
    Gmsh.OpenFile(Base + '.msh');
    Gmsh.ReadMesh;
    Gmsh.Close;
    NNodes := Gmsh.NbNodes;
    SetLength(X, NNodes);
    SetLength(Y, NNodes);
    SetLength(IsFixed, NNodes);
    SetLength(Known, NNodes);
    SetLength(HalfLen, NNodes);
    for I := 0 to NNodes - 1 do begin
      X[I] := Gmsh.CoordX[I];
      Y[I] := Gmsh.CoordY[I];
    end;
    SetLength(Tri, Gmsh.NbElements);
    NTri := 0;
    for I := 0 to Gmsh.NbElements - 1 do
      if Gmsh.ElementType[I] = GMSH_TRI then begin
        for J := 0 to 2 do Tri[NTri][J] := Gmsh.ElementNode[I, J];
        Inc(NTri);
      end
      else if Gmsh.ElementType[I] = GMSH_BEAM then begin
        N0 := Gmsh.ElementNode[I, 0];
        N1 := Gmsh.ElementNode[I, 1];
        IsFixed[N0] := True;
        IsFixed[N1] := True;
        case Gmsh.ElementPhysicalRegion[I] of
          2: S := 1;
          3: S := -1;
        else
          S := 0;
        end;
        if S <> 0 then begin
          Known[N0] := S;
          Known[N1] := S;
          Len := Hypot(X[N1] - X[N0], Y[N1] - Y[N0]);
          HalfLen[N0] := HalfLen[N0] + 0.5 * Len;
          HalfLen[N1] := HalfLen[N1] + 0.5 * Len;
        end;
      end;
    SetLength(Tri, NTri);
  finally
    Gmsh.Free;
  end;
  DeleteFile(Base + '.geo');
  DeleteFile(Base + '.msh');
  MeshMs := HighResTimer.MilliSeconds - T0;

  SetLength(OldToNew, NNodes);
  MSize := 0;
  for I := 0 to NNodes - 1 do
    if IsFixed[I] then OldToNew[I] := -1
    else begin
      OldToNew[I] := MSize;
      Inc(MSize);
    end;

  Elem := TFace_T3V1.Create;
  Assembly := TAssembly.Create;
  try
    T0 := HighResTimer.MilliSeconds;
    SetLength(R1, NTri * 9);
    SetLength(C1, NTri * 9);
    SetLength(V1, NTri * 9);
    Fg := TVMobj.Create(MSize, 1);
    Cnt := 0;
    for I := 0 to NTri - 1 do begin
      SetElem(I);
      Ke := Elem.K;
      Fe := Elem.b;
      Assembly.Add(Ke, Fe, Fg, R1, C1, V1, Cnt, 3, NodeId, MSize, IsFixed,
        Known, OldToNew);
    end;
    SetLength(R1, Cnt);
    SetLength(C1, Cnt);
    SetLength(V1, Cnt);
    Kg := TripletsToSparse(MSize, MSize, R1, C1, V1);
    AssembleMs := HighResTimer.MilliSeconds - T0;
    Unknowns := MSize;
    NonZeros := Kg.NonZeros;

    T0 := HighResTimer.MilliSeconds;
    Ug := PardisoSolve(Kg, Fg, True);
    SolveMs := HighResTimer.MilliSeconds - T0;

    SetLength(U, NNodes);
    for I := 0 to NNodes - 1 do
      if IsFixed[I] then U[I] := Known[I]
      else U[I] := Ug[OldToNew[I], 0];

    { reactions at the plate nodes }
    SetLength(React, NNodes);
    for I := 0 to NTri - 1 do begin
      Touches := False;
      for J := 0 to 2 do
        if Known[Tri[I][J]] <> 0 then Touches := True;
      if not Touches then Continue;
      SetElem(I);
      Ke := Elem.K;
      for J := 0 to 2 do
        if Known[NodeId[J]] <> 0 then begin
          S := 0;
          for K := 0 to 2 do S := S + Ke[J, K] * U[NodeId[K]];
          React[NodeId[J]] := React[NodeId[J]] + S;
        end;
    end;
  finally
    Assembly.Free;
    Elem.Free;
  end;

  QTop := 0;
  QBot := 0;
  NTop := 0;
  SetLength(Order, NNodes);
  for I := 0 to NNodes - 1 do
    if Known[I] > 0 then begin
      QTop := QTop + React[I];
      Order[NTop] := I;
      Inc(NTop);
    end
    else if Known[I] < 0 then
      QBot := QBot + React[I];
  { the top plate's nodes in order of x (insertion sort: a few hundred) }
  for I := 1 to NTop - 1 do begin
    K := Order[I];
    J := I - 1;
    while (J >= 0) and (X[Order[J]] > X[K]) do begin
      Order[J + 1] := Order[J];
      Dec(J);
    end;
    Order[J + 1] := K;
  end;
  PlateX := TVMobj.Create(1, NTop);
  SigmaTop := TVMobj.Create(1, NTop);
  for I := 0 to NTop - 1 do begin
    PlateX[0, I] := X[Order[I]];
    SigmaTop[0, I] := React[Order[I]] / HalfLen[Order[I]];
  end;

  BuildBins;
end;

procedure TGmshCapacitor.BuildBins;
var
  T, J, BX, BY, X0, X1, Y0, Y1: Integer;
  Count: array of Integer;
  XLo, XHi, YLo, YHi: Double;

  function BinOf(V: Double): Integer;
  begin
    Result := EnsureRange(Trunc((V + 1) * 0.5 * FNBin), 0, FNBin - 1);
  end;

begin
  FNBin := Max(4, Round(Sqrt(NTri / 4)));
  SetLength(FBins, FNBin * FNBin);
  SetLength(Count, FNBin * FNBin);
  for T := 0 to NTri - 1 do begin
    XLo := X[Tri[T][0]];  XHi := XLo;
    YLo := Y[Tri[T][0]];  YHi := YLo;
    for J := 1 to 2 do begin
      XLo := Min(XLo, X[Tri[T][J]]);  XHi := Max(XHi, X[Tri[T][J]]);
      YLo := Min(YLo, Y[Tri[T][J]]);  YHi := Max(YHi, Y[Tri[T][J]]);
    end;
    X0 := BinOf(XLo);  X1 := BinOf(XHi);
    Y0 := BinOf(YLo);  Y1 := BinOf(YHi);
    for BY := Y0 to Y1 do
      for BX := X0 to X1 do begin
        J := BY * FNBin + BX;
        if Count[J] = Length(FBins[J]) then
          SetLength(FBins[J], 2 * Count[J] + 8);
        FBins[J][Count[J]] := T;
        Inc(Count[J]);
      end;
  end;
  for J := 0 to High(FBins) do SetLength(FBins[J], Count[J]);
  FLast := 0;
end;

{ barycentric coordinates of the point in triangle T }
function TGmshCapacitor.Inside(T: Integer; PX, PY: Double;
  out L0, L1, L2: Double): Boolean;
var
  AX, AY, BX, BY, CX, CY, Det: Double;
begin
  AX := X[Tri[T][0]];  AY := Y[Tri[T][0]];
  BX := X[Tri[T][1]];  BY := Y[Tri[T][1]];
  CX := X[Tri[T][2]];  CY := Y[Tri[T][2]];
  Det := (BX - AX) * (CY - AY) - (CX - AX) * (BY - AY);
  L1 := ((PX - AX) * (CY - AY) - (CX - AX) * (PY - AY)) / Det;
  L2 := ((BX - AX) * (PY - AY) - (PX - AX) * (BY - AY)) / Det;
  L0 := 1 - L1 - L2;
  Result := (L0 >= -1e-9) and (L1 >= -1e-9) and (L2 >= -1e-9);
end;

function TGmshCapacitor.Locate(PX, PY: Double; out L0, L1, L2: Double): Integer;
var
  B, K: Integer;
begin
  PX := EnsureRange(PX, -1, 1);
  PY := EnsureRange(PY, -1, 1);
  if Inside(FLast, PX, PY, L0, L1, L2) then Exit(FLast);
  B := EnsureRange(Trunc((PY + 1) * 0.5 * FNBin), 0, FNBin - 1) * FNBin
    + EnsureRange(Trunc((PX + 1) * 0.5 * FNBin), 0, FNBin - 1);
  for K := 0 to High(FBins[B]) do
    if Inside(FBins[B][K], PX, PY, L0, L1, L2) then begin
      FLast := FBins[B][K];
      Exit(FLast);
    end;
  Result := -1;
end;

function TGmshCapacitor.ValueAt(PX, PY: Double): Double;
var
  T: Integer;
  L0, L1, L2: Double;
begin
  T := Locate(PX, PY, L0, L1, L2);
  if T < 0 then Exit(0);
  Result := L0 * U[Tri[T][0]] + L1 * U[Tri[T][1]] + L2 * U[Tri[T][2]];
end;

procedure TGmshCapacitor.FieldAt(PX, PY: Double; out EX, EY: Double);
var
  T: Integer;
  L0, L1, L2, AX, AY, BX, BY, CX, CY, Det, UA, UB, UC: Double;
begin
  EX := 0;
  EY := 0;
  T := Locate(PX, PY, L0, L1, L2);
  if T < 0 then Exit;
  AX := X[Tri[T][0]];  AY := Y[Tri[T][0]];  UA := U[Tri[T][0]];
  BX := X[Tri[T][1]];  BY := Y[Tri[T][1]];  UB := U[Tri[T][1]];
  CX := X[Tri[T][2]];  CY := Y[Tri[T][2]];  UC := U[Tri[T][2]];
  Det := (BX - AX) * (CY - AY) - (CX - AX) * (BY - AY);
  EX := -((UB - UA) * (CY - AY) - (UC - UA) * (BY - AY)) / Det;
  EY := -((UC - UA) * (BX - AX) - (UB - UA) * (CX - AX)) / Det;
end;

function TGmshCapacitor.SampleGrid(N: Integer): TVMobj;
var
  IX, IY: Integer;
begin
  Result := TVMobj.Create(N, N);
  for IY := 1 to N - 2 do
    for IX := 1 to N - 2 do
      Result[IY, IX] := ValueAt(-1 + 2 * IX / (N - 1), -1 + 2 * IY / (N - 1));
end;

end.
