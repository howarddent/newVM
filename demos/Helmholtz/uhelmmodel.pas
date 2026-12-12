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

unit uhelmmodel;

{*******************************************************************************

     The magnetic field of a pair of coaxial circular coils (a Helmholtz
     pair when their separation equals their radius), by finite elements
     with the FEM4 library (Delphi OOFEM/FEM4, units CXS.FEMLAP.*) on an
     unstructured mesh of triangles made by gmsh, solved by PARDISO.

     EQUATION. The field is axisymmetric: the current flows round the
     axis, the vector potential has only the component A(r, z) round it,
     and  B_r = -dA/dz,  B_z = (1/r) d(r A)/dr.  Ampere's law is

         d/dr( (1/r) d(r A)/dr ) + d2A/dz2 = -mu0 J.

     Solved for A, or for the flux function psi = r A, linear elements
     give a poor field on the axis, where psi goes as r^2. The unknown
     here is instead

         u = A / r      (so psi = r^2 u),

     which tends to B_z/2 on the axis and is smooth there. Then

         B_z = 2 u + r du/dr,    B_r = -r du/dz,

     and the equation becomes   div( r^3 grad u ) = -mu0 J r^2   in the
     (r, z) half-plane: a plane Poisson equation with "conductivity" r^3
     and source mu0 J r^2. Its weak form,

         integral r^3 grad u . grad v dr dz = mu0 integral J r^2 v dr dz,

     is what a heat-conduction triangle assembles, so each element is a
     TFace_T3V1 with Conductivity = the mean of r^3 over the triangle
     and SetSourceOnFace(mu0 J x the mean of r^2) in the windings. The
     axis needs no condition: the conductivity vanishes there.

     DOMAIN. 0 <= r <= R, |z| <= R with R ten coil radii. On the outer
     boundary u is set to the field of a point dipole with the coils'
     moment, u = mu0 m/(4 pi rho^3), so that cutting the domain off
     costs only the next multipole.

     MESH. gmsh, from a .geo written to the temporary folder: each
     winding a square of side Winding centred on the coil radius, a
     surface of its own (physical surfaces 2 and 3; the air is 1).
     Element size Winding/4 at the windings and Radius/40 in the
     central region between the coils, growing outwards; Fineness
     scales both.

     THE FIELD. u is linear in a triangle, so B is found in each
     triangle at each of its corners and averaged at the nodes, weighted
     by area; between nodes it is interpolated linearly. Everything is
     solved once for one ampere-turn a coil and scaled by the caller.

     EXACT FIELD, for checking: a circular filament's field in complete
     elliptic integrals (LoopField), summed over 4 x 4 Gauss points of
     each winding's cross-section (ExactField).

     Lengths are metres, fields tesla per ampere-turn.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM, newVMsparse;

const
  Mu0 = 4e-7 * Pi;

type
  TTriangle = array[0..2] of Integer;

  { THelmBase: the data every method leaves, and the exact field }
  THelmBase = class
  protected
    FRadius, FSep, FWinding, FOuter: Double;
  public
    MethodName: string;
    NNodes, NTri, NElem: Integer;
    R, Z, U: TDoubleArray;            { node positions and u = A/r }
    BzN, BrN, Psi: TDoubleArray;      { at the nodes, per ampere-turn }
    Tri: array of TTriangle;          { triangles for contouring }
    { the elements' edges, r0 z0 r1 z1 each, when they are not Tri's }
    ElemLines: array of array[0..3] of Double;
    Unknowns, NonZeros: Integer;
    MeshMs, AssembleMs, SolveMs: Double;
    { the field at a point (|PR| is used) }
    procedure FieldAt(PR, PZ: Double; out BR, BZ: Double); virtual; abstract;
    { the exact field of the same windings: NG x NG Gauss points each }
    procedure ExactField(PR, PZ: Double; out BR, BZ: Double; NG: Integer = 4);
    { the exact u = A/r, the same way }
    function ExactU(PR, PZ: Double; NG: Integer = 4): Double;
    { the exact largest field, which is on the windings' inner face:
      searched over a grid there, each winding summed over 60 x 60
      filaments }
    procedure ExactMax(out B, PR, PZ: Double);
    property Radius: Double read FRadius;
    property Sep: Double read FSep;
    property Winding: Double read FWinding;
    property Outer: Double read FOuter;
  end;

  { THelmholtz: FEM4 triangles on a gmsh mesh }
  THelmholtz = class(THelmBase)
  private
    FBins: array of array of Integer;
    FNBin: Integer;
    FLast: Integer;
    procedure BuildBins;
    function Inside(T: Integer; PR, PZ: Double; out L0, L1, L2: Double): Boolean;
    function Locate(PR, PZ: Double; out L0, L1, L2: Double): Integer;
  public
    { Radius: the windings' mean radius. Sep: between the coils' mid
      planes. Winding: the side of each winding's square cross-section.
      Fineness scales the element sizes (1 = normal, smaller = finer). }
    constructor Create(Radius, Sep, Winding, Fineness: Double);
    procedure FieldAt(PR, PZ: Double; out BR, BZ: Double); override;
  end;

{ the field of a circular filament of radius A at height ZA carrying 1 A }
procedure LoopField(A, ZA, PR, PZ: Double; out BR, BZ: Double);
{ and its u = A_phi / r }
function LoopU(A, ZA, PR, PZ: Double): Double;
{ the N-point Gauss-Legendre rule on -1 .. 1 }
procedure GaussRule(N: Integer; out T, W: TDoubleArray);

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

procedure GaussRule(N: Integer; out T, W: TDoubleArray);
var
  I, K, It: Integer;
  X, P0, P1, P2, DP, DX: Double;
begin
  SetLength(T, N);
  SetLength(W, N);
  for I := 0 to N - 1 do begin
    X := -Cos(Pi * (I + 0.75) / (N + 0.5));
    DP := 1;
    for It := 1 to 60 do begin
      P0 := 1;
      P1 := X;
      for K := 2 to N do begin
        P2 := ((2 * K - 1) * X * P1 - (K - 1) * P0) / K;
        P0 := P1;
        P1 := P2;
      end;
      if N = 1 then P0 := 1;
      DP := N * (P0 - X * P1) / (1 - X * X);
      DX := P1 / DP;
      X := X - DX;
      if Abs(DX) < 1e-15 then Break;
    end;
    T[I] := X;
    W[I] := 2 / ((1 - X * X) * DP * DP);
  end;
end;

{ complete elliptic integrals K(m) and E(m), m = k^2 < 1, by the
  arithmetic-geometric mean }
procedure EllipticKE(M: Double; out K, E: Double);
var
  A, B, C, T, Sum, Pow: Double;
  I: Integer;
begin
  A := 1;
  B := Sqrt(1 - M);
  C := Sqrt(M);
  Sum := 0.5 * C * C;
  Pow := 0.5;
  for I := 1 to 40 do begin
    if Abs(C) < 1e-17 then Break;
    T := 0.5 * (A + B);
    C := 0.5 * (A - B);
    B := Sqrt(A * B);
    A := T;
    Pow := 2 * Pow;
    Sum := Sum + Pow * C * C;
  end;
  K := Pi / (2 * A);
  E := K * (1 - Sum);
end;

procedure LoopField(A, ZA, PR, PZ: Double; out BR, BZ: Double);
var
  DZ, Q, Dn, K, E, C: Double;
begin
  PR := Abs(PR);
  DZ := PZ - ZA;
  Q := Sqr(A + PR) + DZ * DZ;
  Dn := Sqr(A - PR) + DZ * DZ;
  EllipticKE(4 * A * PR / Q, K, E);
  C := Mu0 / (2 * Pi * Sqrt(Q));
  BZ := C * (K + (A * A - PR * PR - DZ * DZ) / Dn * E);
  if PR < 1e-9 * A then
    BR := 0
  else
    BR := C * DZ / PR * (-K + (A * A + PR * PR + DZ * DZ) / Dn * E);
end;

function LoopU(A, ZA, PR, PZ: Double): Double;
var
  DZ, Q, M, K, E: Double;
begin
  PR := Abs(PR);
  DZ := PZ - ZA;
  Q := Sqr(A + PR) + DZ * DZ;
  M := 4 * A * PR / Q;
  if M < 1e-3 then
    { the series: the closed form cancels as r goes to 0 }
    Result := Mu0 * A * A / (4 * Q * Sqrt(Q)) * (1 + 0.75 * M + 75 / 128 * M * M)
  else begin
    EllipticKE(M, K, E);
    Result := Mu0 / (Pi * Sqrt(M)) * Sqrt(A / PR) * ((1 - 0.5 * M) * K - E) / PR;
  end;
end;

procedure THelmBase.ExactField(PR, PZ: Double; out BR, BZ: Double; NG: Integer);
var
  Coil, I, J: Integer;
  ZC, FR, FZ, W: Double;
  GT, GW: TDoubleArray;
begin
  GaussRule(NG, GT, GW);
  BR := 0;
  BZ := 0;
  for Coil := 0 to 1 do begin
    if Coil = 0 then ZC := 0.5 * FSep else ZC := -0.5 * FSep;
    for I := 0 to NG - 1 do
      for J := 0 to NG - 1 do begin
        LoopField(FRadius + 0.5 * FWinding * GT[I],
          ZC + 0.5 * FWinding * GT[J], PR, PZ, FR, FZ);
        W := 0.25 * GW[I] * GW[J];
        BR := BR + W * FR;
        BZ := BZ + W * FZ;
      end;
  end;
end;

function THelmBase.ExactU(PR, PZ: Double; NG: Integer): Double;
var
  Coil, I, J: Integer;
  ZC: Double;
  GT, GW: TDoubleArray;
begin
  GaussRule(NG, GT, GW);
  Result := 0;
  for Coil := 0 to 1 do begin
    if Coil = 0 then ZC := 0.5 * FSep else ZC := -0.5 * FSep;
    for I := 0 to NG - 1 do
      for J := 0 to NG - 1 do
        Result := Result + 0.25 * GW[I] * GW[J] * LoopU(
          FRadius + 0.5 * FWinding * GT[I], ZC + 0.5 * FWinding * GT[J], PR, PZ);
  end;
end;

procedure THelmBase.ExactMax(out B, PR, PZ: Double);
const
  NF = 60;
var
  IR, IZ, Coil, I, J: Integer;
  QR, QZ, SR, SZ, FR, FZ, ZC, V: Double;
begin
  B := 0;  PR := 0;  PZ := 0;
  for IR := 0 to 12 do
    for IZ := 0 to 24 do begin
      { offset a little so that no point falls on a filament }
      QR := FRadius - 0.6 * FWinding + IR * 0.05 * FWinding + 1e-9;
      QZ := 0.5 * FSep - 0.6 * FWinding + IZ * 0.05 * FWinding + 1e-9;
      SR := 0;  SZ := 0;
      for Coil := 0 to 1 do begin
        if Coil = 0 then ZC := 0.5 * FSep else ZC := -0.5 * FSep;
        for I := 0 to NF - 1 do
          for J := 0 to NF - 1 do begin
            LoopField(FRadius + FWinding * ((I + 0.5) / NF - 0.5),
              ZC + FWinding * ((J + 0.5) / NF - 0.5), QR, QZ, FR, FZ);
            SR := SR + FR;
            SZ := SZ + FZ;
          end;
      end;
      V := Hypot(SR, SZ) / (NF * NF);
      if V > B then begin
        B := V;  PR := QR;  PZ := QZ;
      end;
    end;
end;

constructor THelmholtz.Create(Radius, Sep, Winding, Fineness: Double);
var
  Base: string;
  Geo: TextFile;
  FS: TFormatSettings;
  Gmsh: TGmsh;
  Code: Cardinal;
  T0, S, Moment, Rho, J0, R0, R1, R2, MeanR2, MeanR3, Det, UR, UZ, Area: Double;
  I, J, K, MSize, Cnt, N0: Integer;
  IsFixed: TBooleanArray;
  Known, Weight: TDoubleArray;
  OldToNew, RowI, ColI, Region: TIntegerArray;
  Val: TDoubleArray;
  NodeId: array[0..2] of Integer;
  Elem: TFace_T3V1;
  Assembly: TAssembly;
  Ke, Fe, Fg, Ug: TVMobj;
  Kg: TVMSparseMtx;

  function Num(V: Double): string;
  begin
    Result := FloatToStrF(V, ffGeneral, 12, 0, FS);
  end;

  procedure Rect(P0, L0: Integer; ZC: Double);
  var
    RA, RB, ZA, ZB: string;
  begin
    RA := Num(Radius - 0.5 * Winding);  RB := Num(Radius + 0.5 * Winding);
    ZA := Num(ZC - 0.5 * Winding);      ZB := Num(ZC + 0.5 * Winding);
    WriteLn(Geo, Format('Point(%d) = {%s, %s, 0};  Point(%d) = {%s, %s, 0};',
      [P0, RA, ZA, P0 + 1, RB, ZA]));
    WriteLn(Geo, Format('Point(%d) = {%s, %s, 0};  Point(%d) = {%s, %s, 0};',
      [P0 + 2, RB, ZB, P0 + 3, RA, ZB]));
    WriteLn(Geo, Format('Line(%d) = {%d, %d};  Line(%d) = {%d, %d};',
      [L0, P0, P0 + 1, L0 + 1, P0 + 1, P0 + 2]));
    WriteLn(Geo, Format('Line(%d) = {%d, %d};  Line(%d) = {%d, %d};',
      [L0 + 2, P0 + 2, P0 + 3, L0 + 3, P0 + 3, P0]));
  end;

begin
  inherited Create;
  MethodName := 'FEM4 triangles (TFace_T3V1), gmsh mesh';
  FRadius := Radius;
  FSep := Sep;
  FWinding := Winding;
  FOuter := 10 * Radius;
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  Base := GetTempDir + 'helmholtz_' + IntToStr(GetProcessID);

  T0 := HighResTimer.MilliSeconds;
  AssignFile(Geo, Base + '.geo');
  Rewrite(Geo);
  WriteLn(Geo, 'Mesh.MshFileVersion = 1;');
  WriteLn(Geo, 'R = ', Num(FOuter), ';');
  WriteLn(Geo, 'Point(1) = {0, -R, 0};  Point(2) = {R, -R, 0};');
  WriteLn(Geo, 'Point(3) = {R, R, 0};   Point(4) = {0, R, 0};');
  WriteLn(Geo, 'Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {4, 1};');
  Rect(11, 11, 0.5 * Sep);
  Rect(21, 21, -0.5 * Sep);
  WriteLn(Geo, 'Curve Loop(1) = {1, 2, 3, 4};');
  WriteLn(Geo, 'Curve Loop(2) = {11, 12, 13, 14};  Curve Loop(3) = {21, 22, 23, 24};');
  WriteLn(Geo, 'Plane Surface(1) = {1, 2, 3};');
  WriteLn(Geo, 'Plane Surface(2) = {2};  Plane Surface(3) = {3};');
  WriteLn(Geo, 'Field[1] = Distance;  Field[1].CurvesList = {11, 12, 13, 14, 21, 22, 23, 24};');
  WriteLn(Geo, 'Field[1].Sampling = 20;');
  WriteLn(Geo, 'Field[2] = Threshold;  Field[2].InField = 1;');
  WriteLn(Geo, 'Field[2].SizeMin = ', Num(Fineness * Winding / 4),
    ';  Field[2].SizeMax = ', Num(Fineness * FOuter / 10), ';');
  WriteLn(Geo, 'Field[2].DistMin = 0;  Field[2].DistMax = R;');
  WriteLn(Geo, 'Field[3] = Box;  Field[3].VIn = ', Num(Fineness * Radius / 40),
    ';  Field[3].VOut = ', Num(Fineness * FOuter / 10), ';');
  WriteLn(Geo, 'Field[3].XMin = 0;  Field[3].XMax = ', Num(0.9 * Radius), ';');
  WriteLn(Geo, 'Field[3].YMin = ', Num(-0.5 * Sep - 0.3 * Radius),
    ';  Field[3].YMax = ', Num(0.5 * Sep + 0.3 * Radius), ';');
  WriteLn(Geo, 'Field[3].ZMin = -1;  Field[3].ZMax = 1;  Field[3].Thickness = ',
    Num(3 * Radius), ';');
  WriteLn(Geo, 'Field[4] = Min;  Field[4].FieldsList = {2, 3};');
  WriteLn(Geo, 'Background Field = 4;');
  WriteLn(Geo, 'Mesh.MeshSizeFromPoints = 0;  Mesh.MeshSizeFromCurvature = 0;');
  WriteLn(Geo, 'Mesh.MeshSizeExtendFromBoundary = 0;');
  WriteLn(Geo, 'Physical Surface(1) = {1};  Physical Surface(2) = {2};');
  WriteLn(Geo, 'Physical Surface(3) = {3};  Physical Curve(10) = {1, 2, 3};');
  CloseFile(Geo);

  DeleteFile(Base + '.msh');
  Code := 1;
  if not Sto_ShellExecute(GmshExecutable, [Base + '.geo', '-2', '-v', '0'],
    Code, 120000, True) or (Code <> 0) or not FileExists(Base + '.msh') then
    raise Exception.Create('gmsh could not be run, or made no mesh (is it installed?)');

  { the coils' dipole moment for one ampere-turn each, for the outer
    boundary: pi x the mean of r^2 over the winding, twice }
  Moment := 2 * Pi * (Radius * Radius + Winding * Winding / 12);

  Gmsh := TGmsh.Create;
  try
    Gmsh.OpenFile(Base + '.msh');
    Gmsh.ReadMesh;
    Gmsh.Close;
    NNodes := Gmsh.NbNodes;
    SetLength(R, NNodes);
    SetLength(Z, NNodes);
    SetLength(IsFixed, NNodes);
    SetLength(Known, NNodes);
    for I := 0 to NNodes - 1 do begin
      R[I] := Gmsh.CoordX[I];
      Z[I] := Gmsh.CoordY[I];
    end;
    SetLength(Tri, Gmsh.NbElements);
    SetLength(Region, Gmsh.NbElements);
    NTri := 0;
    for I := 0 to Gmsh.NbElements - 1 do
      if Gmsh.ElementType[I] = GMSH_TRI then begin
        for J := 0 to 2 do Tri[NTri][J] := Gmsh.ElementNode[I, J];
        Region[NTri] := Gmsh.ElementPhysicalRegion[I];
        Inc(NTri);
      end
      else if (Gmsh.ElementType[I] = GMSH_BEAM)
        and (Gmsh.ElementPhysicalRegion[I] = 10) then
        for J := 0 to 1 do begin
          N0 := Gmsh.ElementNode[I, J];
          IsFixed[N0] := True;
          Rho := Hypot(R[N0], Z[N0]);
          Known[N0] := Mu0 * Moment / (4 * Pi * Rho * Rho * Rho);
        end;
    SetLength(Tri, NTri);
    NElem := NTri;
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

  J0 := 1 / (Winding * Winding);          { one ampere-turn over the winding }
  Elem := TFace_T3V1.Create;
  Assembly := TAssembly.Create;
  try
    T0 := HighResTimer.MilliSeconds;
    SetLength(RowI, NTri * 9);
    SetLength(ColI, NTri * 9);
    SetLength(Val, NTri * 9);
    Fg := TVMobj.Create(MSize, 1);
    Cnt := 0;
    for I := 0 to NTri - 1 do begin
      for J := 0 to 2 do begin
        NodeId[J] := Tri[I][J];
        Elem.NodeId[J] := NodeId[J];
        Elem.CoordX[J] := R[NodeId[J]];
        Elem.CoordY[J] := Z[NodeId[J]];
        Elem.CoordZ[J] := 0;
      end;
      R0 := R[NodeId[0]];  R1 := R[NodeId[1]];  R2 := R[NodeId[2]];
      { means of r^2 and r^3 over the triangle, exact for r linear in it }
      MeanR2 := (R0 * R0 + R1 * R1 + R2 * R2 + R0 * R1 + R0 * R2 + R1 * R2) / 6;
      MeanR3 := (R0 * R0 * R0 + R1 * R1 * R1 + R2 * R2 * R2
        + R0 * R0 * (R1 + R2) + R1 * R1 * (R0 + R2) + R2 * R2 * (R0 + R1)
        + R0 * R1 * R2) / 10;
      Elem.Conductivity := MeanR3;
      Elem.Calc;
      if Region[I] <> 1 then Elem.SetSourceOnFace(Mu0 * J0 * MeanR2);
      Ke := Elem.K;
      Fe := Elem.b;
      Assembly.Add(Ke, Fe, Fg, RowI, ColI, Val, Cnt, 3, NodeId, MSize, IsFixed,
        Known, OldToNew);
    end;
    SetLength(RowI, Cnt);
    SetLength(ColI, Cnt);
    SetLength(Val, Cnt);
    Kg := TripletsToSparse(MSize, MSize, RowI, ColI, Val);
    AssembleMs := HighResTimer.MilliSeconds - T0;
    Unknowns := MSize;
    NonZeros := Kg.NonZeros;

    T0 := HighResTimer.MilliSeconds;
    Ug := PardisoSolve(Kg, Fg, True);
    SolveMs := HighResTimer.MilliSeconds - T0;
  finally
    Assembly.Free;
    Elem.Free;
  end;

  SetLength(U, NNodes);
  SetLength(Psi, NNodes);
  for I := 0 to NNodes - 1 do begin
    if IsFixed[I] then U[I] := Known[I]
    else U[I] := Ug[OldToNew[I], 0];
    Psi[I] := R[I] * R[I] * U[I];
  end;

  { the field at the nodes: each triangle's own value at its corners,
    averaged by area }
  SetLength(BzN, NNodes);
  SetLength(BrN, NNodes);
  SetLength(Weight, NNodes);
  for I := 0 to NTri - 1 do begin
    N0 := Tri[I][0];
    J := Tri[I][1];
    K := Tri[I][2];
    Det := (R[J] - R[N0]) * (Z[K] - Z[N0]) - (R[K] - R[N0]) * (Z[J] - Z[N0]);
    UR := ((U[J] - U[N0]) * (Z[K] - Z[N0]) - (U[K] - U[N0]) * (Z[J] - Z[N0])) / Det;
    UZ := ((U[K] - U[N0]) * (R[J] - R[N0]) - (U[J] - U[N0]) * (R[K] - R[N0])) / Det;
    Area := 0.5 * Abs(Det);
    for Cnt := 0 to 2 do begin
      N0 := Tri[I][Cnt];
      BzN[N0] := BzN[N0] + Area * (2 * U[N0] + R[N0] * UR);
      BrN[N0] := BrN[N0] - Area * R[N0] * UZ;
      Weight[N0] := Weight[N0] + Area;
    end;
    N0 := Tri[I][0];
  end;
  for I := 0 to NNodes - 1 do begin
    S := 1 / Weight[I];
    BzN[I] := BzN[I] * S;
    BrN[I] := BrN[I] * S;
  end;

  BuildBins;
end;

procedure THelmholtz.BuildBins;
var
  T, J, BX, BY, X0, X1, Y0, Y1: Integer;
  Count: array of Integer;
  XLo, XHi, YLo, YHi: Double;

  function BinR(V: Double): Integer;
  begin
    Result := EnsureRange(Trunc(V / FOuter * FNBin), 0, FNBin - 1);
  end;

  function BinZ(V: Double): Integer;
  begin
    Result := EnsureRange(Trunc((V + FOuter) / (2 * FOuter) * FNBin), 0, FNBin - 1);
  end;

begin
  { the elements are far smaller near the coils than the bins, which is
    harmless: a bin there just holds more of them }
  FNBin := 400;
  SetLength(FBins, FNBin * FNBin);
  SetLength(Count, FNBin * FNBin);
  for T := 0 to NTri - 1 do begin
    XLo := R[Tri[T][0]];  XHi := XLo;
    YLo := Z[Tri[T][0]];  YHi := YLo;
    for J := 1 to 2 do begin
      XLo := Min(XLo, R[Tri[T][J]]);  XHi := Max(XHi, R[Tri[T][J]]);
      YLo := Min(YLo, Z[Tri[T][J]]);  YHi := Max(YHi, Z[Tri[T][J]]);
    end;
    X0 := BinR(XLo);  X1 := BinR(XHi);
    Y0 := BinZ(YLo);  Y1 := BinZ(YHi);
    for BY := Y0 to Y1 do
      for BX := X0 to X1 do begin
        J := BY * FNBin + BX;
        if Count[J] = Length(FBins[J]) then
          SetLength(FBins[J], 2 * Count[J] + 4);
        FBins[J][Count[J]] := T;
        Inc(Count[J]);
      end;
  end;
  for J := 0 to High(FBins) do SetLength(FBins[J], Count[J]);
  FLast := 0;
end;

function THelmholtz.Inside(T: Integer; PR, PZ: Double;
  out L0, L1, L2: Double): Boolean;
var
  AX, AY, BX, BY, CX, CY, Det: Double;
begin
  AX := R[Tri[T][0]];  AY := Z[Tri[T][0]];
  BX := R[Tri[T][1]];  BY := Z[Tri[T][1]];
  CX := R[Tri[T][2]];  CY := Z[Tri[T][2]];
  Det := (BX - AX) * (CY - AY) - (CX - AX) * (BY - AY);
  L1 := ((PR - AX) * (CY - AY) - (CX - AX) * (PZ - AY)) / Det;
  L2 := ((BX - AX) * (PZ - AY) - (PR - AX) * (BY - AY)) / Det;
  L0 := 1 - L1 - L2;
  Result := (L0 >= -1e-9) and (L1 >= -1e-9) and (L2 >= -1e-9);
end;

function THelmholtz.Locate(PR, PZ: Double; out L0, L1, L2: Double): Integer;
var
  B, K: Integer;
begin
  PR := EnsureRange(Abs(PR), 0, FOuter);
  PZ := EnsureRange(PZ, -FOuter, FOuter);
  if Inside(FLast, PR, PZ, L0, L1, L2) then Exit(FLast);
  B := EnsureRange(Trunc((PZ + FOuter) / (2 * FOuter) * FNBin), 0, FNBin - 1) * FNBin
    + EnsureRange(Trunc(PR / FOuter * FNBin), 0, FNBin - 1);
  for K := 0 to High(FBins[B]) do
    if Inside(FBins[B][K], PR, PZ, L0, L1, L2) then begin
      FLast := FBins[B][K];
      Exit(FLast);
    end;
  Result := -1;
end;

procedure THelmholtz.FieldAt(PR, PZ: Double; out BR, BZ: Double);
var
  T: Integer;
  L0, L1, L2: Double;
begin
  BR := 0;
  BZ := 0;
  T := Locate(PR, PZ, L0, L1, L2);
  if T < 0 then Exit;
  BZ := L0 * BzN[Tri[T][0]] + L1 * BzN[Tri[T][1]] + L2 * BzN[Tri[T][2]];
  BR := L0 * BrN[Tri[T][0]] + L1 * BrN[Tri[T][1]] + L2 * BrN[Tri[T][2]];
  if PR < 0 then BR := -BR;
end;

end.
