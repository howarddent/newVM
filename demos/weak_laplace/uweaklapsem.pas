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

unit uweaklapsem;

{*******************************************************************************

     The capacitor of uweaklapmodel.pas by the spectral element method:
     finite elements of high order, each a rectangle carrying the
     tensor product of Lagrange polynomials of degree P on its (P+1)^2
     Gauss-Lobatto-Legendre points, with the integrals done by Gauss-
     Lobatto quadrature on those same points.

     THE ELEMENT is FEM4's TFace_QnV1 (Delphi OOFEM/FEM4, unit
     CXS.FEMLAP.Face_QnV1, written for this demo): its Calc gives the
     stiffness matrix, and TAssembly.Add eliminates the fixed nodes, as
     for the library's other elements in uweaklapfem.pas. For a
     rectangle hx by hy the matrix has, between nodes (i, j) and (k, l),

         (hy/hx) K1[i,k] w_j   if j = l,   plus
         (hx/hy) w_i K1[j,l]   if i = k,

     K1 = D' diag(w) D the one-dimensional stiffness matrix and w the
     Gauss-Lobatto weights; the element forms it densely, as it must for
     a general quadrangle.

     MESH. Rectangles from lines x = const and y = const. The plates lie
     along element edges and end at element corners. Base lines are
     about BaseSize apart. With Layers > 0 further lines are added
     towards each plate end, at distances h Ratio^k (k = 1 .. Layers)
     either side of x = +-HalfWidth and of y = +-HalfSep, h the base
     element there: a mesh graded geometrically to the four points where
     the solution is singular (the charge density goes as 1/sqrt(distance
     from the end)). Without them a high order gains little, since the
     polynomial cannot follow the singularity; with them the error falls
     quickly as the order and the layers go up together.

     SOLUTION. TripletsToSparse and PardisoSolve as in uweaklapfem.pas. The charge
     at a plate node is the reaction K u there, and the density that
     over the node's quadrature weight along the plate.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM, newVMsparse;

type
  { TSpectralCapacitor }
  TSpectralCapacitor = class
  private
    FP: Integer;
    FXi, FW, FBary: TDoubleArray;        { reference points, weights }
    function Lines(Half, BaseSize, Ratio: Double; Layers: Integer): TDoubleArray;
    procedure Basis(const B: TDoubleArray; V: Double; out E: Integer;
      out Phi: TDoubleArray);
  public
    XB, YB: TDoubleArray;                { the mesh lines }
    XN, YN: TDoubleArray;                { node coordinates along x and y }
    U: TDoubleArray;                     { node values, index iy * NX + ix }
    NX, NY, NElem, Unknowns, NonZeros: Integer;
    PlateX, SigmaTop: TVMobj;            { the top plate's nodes, ends left out }
    QTop, QBot: Double;
    AssembleMs, SolveMs: Double;
    constructor Create(HalfSep, HalfWidth: Double; Order, Layers: Integer;
      BaseSize: Double = 0.25; Ratio: Double = 0.15);
    function ValueAt(PX, PY: Double): Double;
    { the solution at the N x N nodes of the uniform grid on -1 .. 1 }
    function SampleGrid(N: Integer): TVMobj;
    property Order: Integer read FP;
  end;

implementation

uses
  hirestimer, CXS.FEMLAP.Assembly, CXS.FEMLAP.Face_QnV1;

{ the mesh lines along one axis: -1, -Half, Half, 1 with each interval
  cut into equal parts about BaseSize long, then the graded lines either
  side of -Half and Half }
function TSpectralCapacitor.Lines(Half, BaseSize, Ratio: Double;
  Layers: Integer): TDoubleArray;
const
  Key: array[0..3] of Double = (-1, -1, 1, 1);
var
  Base: TDoubleArray;
  Pt: array[0..3] of Double;
  I, J, K, N, Cnt, Parts: Integer;
  H, V: Double;

  procedure Add(X: Double);
  begin
    Result[Cnt] := X;
    Inc(Cnt);
  end;

begin
  Pt[0] := Key[0];  Pt[1] := -Half;  Pt[2] := Half;  Pt[3] := Key[3];
  SetLength(Base, 0);
  N := 0;
  for I := 0 to 2 do begin
    Parts := Max(1, Round((Pt[I + 1] - Pt[I]) / BaseSize));
    SetLength(Base, N + Parts);
    for J := 0 to Parts - 1 do
      Base[N + J] := Pt[I] + J * (Pt[I + 1] - Pt[I]) / Parts;
    Inc(N, Parts);
  end;
  SetLength(Base, N + 1);
  Base[N] := 1;
  SetLength(Result, N + 1 + 4 * Layers);
  Cnt := 0;
  for I := 0 to N do begin
    Add(Base[I]);
    for J := 1 to 2 do
      if Abs(Base[I] - Pt[J]) < 1e-12 then begin
        { the graded lines in the elements before and after this one }
        H := Base[I] - Base[I - 1];
        for K := 1 to Layers do Add(Base[I] - H * Power(Ratio, K));
        H := Base[I + 1] - Base[I];
        for K := 1 to Layers do Add(Base[I] + H * Power(Ratio, K));
      end;
  end;
  { insertion sort: nearly in order already }
  for I := 1 to Cnt - 1 do begin
    V := Result[I];
    J := I - 1;
    while (J >= 0) and (Result[J] > V) do begin
      Result[J + 1] := Result[J];
      Dec(J);
    end;
    Result[J + 1] := V;
  end;
end;

constructor TSpectralCapacitor.Create(HalfSep, HalfWidth: Double;
  Order, Layers: Integer; BaseSize: Double; Ratio: Double);
var
  NEX, NEY, EX, EY, I, J, K, Id, Cnt, MSize, NE: Integer;
  IX0, IX1, IYTop, IYBot, IY, Pass: Integer;
  T0, S: Double;
  IsFixed: TBooleanArray;
  Known, Val, React, WPlate: TDoubleArray;
  OldToNew, RowI, ColI: TIntegerArray;
  NodeId: array of Integer;
  Elem: TFace_QnV1;
  Assembly: TAssembly;
  Ke, Fe, Fg, Ug: TVMobj;
  PK: PDouble;
  Kg: TVMSparseMtx;
  Keep: array of Integer;

  { element (QX, QY): its corners, its nodes' numbers, its matrices }
  procedure SetElement(QX, QY: Integer);
  var
    LI, LJ: Integer;
  begin
    Elem.SetCorners(XB[QX], YB[QY], XB[QX + 1], YB[QY], XB[QX + 1], YB[QY + 1],
      XB[QX], YB[QY + 1]);
    for LJ := 0 to FP do
      for LI := 0 to FP do begin
        NodeId[LJ * (FP + 1) + LI] := (QY * FP + LJ) * NX + QX * FP + LI;
        Elem.NodeId[LJ * (FP + 1) + LI] := NodeId[LJ * (FP + 1) + LI];
      end;
    Elem.Calc;
  end;

  function LineIndex(const Bk: TDoubleArray; X: Double): Integer;
  var
    Q: Integer;
  begin
    Result := -1;
    for Q := 0 to High(Bk) do
      if Abs(Bk[Q] - X) < 1e-12 then Result := Q;
    if Result < 0 then raise Exception.Create('spectral mesh: a plate is not on a line');
  end;

begin
  inherited Create;
  FP := Order;
  Elem := TFace_QnV1.CreateOrder(FP);
  Assembly := TAssembly.Create;
  try
    SetLength(FXi, FP + 1);
    SetLength(FW, FP + 1);
    SetLength(FBary, FP + 1);
    for I := 0 to FP do begin
      FXi[I] := Elem.Xi[I];
      FW[I] := Elem.Weight[I];
    end;
    for I := 0 to FP do begin
      S := 1;
      for J := 0 to FP do
        if J <> I then S := S * (FXi[I] - FXi[J]);
      FBary[I] := 1 / S;
    end;

    XB := Lines(HalfWidth, BaseSize, Ratio, Layers);
    YB := Lines(HalfSep, BaseSize, Ratio, Layers);
    NEX := High(XB);
    NEY := High(YB);
    NElem := NEX * NEY;
    NX := NEX * FP + 1;
    NY := NEY * FP + 1;
    SetLength(XN, NX);
    SetLength(YN, NY);
    for EX := 0 to NEX - 1 do
      for I := 0 to FP do
        XN[EX * FP + I] := XB[EX] + 0.5 * (FXi[I] + 1) * (XB[EX + 1] - XB[EX]);
    for EY := 0 to NEY - 1 do
      for I := 0 to FP do
        YN[EY * FP + I] := YB[EY] + 0.5 * (FXi[I] + 1) * (YB[EY + 1] - YB[EY]);

    IX0 := LineIndex(XB, -HalfWidth) * FP;
    IX1 := LineIndex(XB, HalfWidth) * FP;
    IYTop := LineIndex(YB, HalfSep) * FP;
    IYBot := LineIndex(YB, -HalfSep) * FP;

    SetLength(IsFixed, NX * NY);
    SetLength(Known, NX * NY);
    SetLength(OldToNew, NX * NY);
    MSize := 0;
    for IY := 0 to NY - 1 do
      for I := 0 to NX - 1 do begin
        Id := IY * NX + I;
        IsFixed[Id] := (I = 0) or (I = NX - 1) or (IY = 0) or (IY = NY - 1);
        if (I >= IX0) and (I <= IX1) then
          if IY = IYTop then begin
            IsFixed[Id] := True;
            Known[Id] := 1;
          end
          else if IY = IYBot then begin
            IsFixed[Id] := True;
            Known[Id] := -1;
          end;
        if IsFixed[Id] then OldToNew[Id] := -1
        else begin
          OldToNew[Id] := MSize;
          Inc(MSize);
        end;
      end;

    T0 := HighResTimer.MilliSeconds;
    NE := (FP + 1) * (FP + 1);
    SetLength(NodeId, NE);
    SetLength(RowI, NElem * NE * NE);
    SetLength(ColI, NElem * NE * NE);
    SetLength(Val, NElem * NE * NE);
    Fg := TVMobj.Create(MSize, 1);
    Cnt := 0;
    for EY := 0 to NEY - 1 do
      for EX := 0 to NEX - 1 do begin
        SetElement(EX, EY);
        Ke := Elem.K;
        Fe := Elem.b;
        Assembly.Add(Ke, Fe, Fg, RowI, ColI, Val, Cnt, NE, NodeId, MSize, IsFixed,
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

    SetLength(U, NX * NY);
    for Id := 0 to NX * NY - 1 do
      if IsFixed[Id] then U[Id] := Known[Id]
      else U[Id] := Ug[OldToNew[Id], 0];

    { the reactions at the plate nodes, from the elements that touch the
      plates' rows }
    SetLength(React, NX * NY);
    for Pass := 0 to 1 do begin
      if Pass = 0 then K := IYTop div FP else K := IYBot div FP;
      for EY := K - 1 to K do
        for EX := 0 to NEX - 1 do begin
          SetElement(EX, EY);
          Ke := Elem.K;
          PK := Ke.DataPtr;
          for J := 0 to NE - 1 do
            if IsFixed[NodeId[J]] and (Known[NodeId[J]] <> 0) then begin
              S := 0;
              for I := 0 to NE - 1 do
                S := S + PDouble(PByte(PK) + (J * NE + I) * SizeOf(Double))^
                  * U[NodeId[I]];
              React[NodeId[J]] := React[NodeId[J]] + S;
            end;
        end;
    end;
  finally
    Assembly.Free;
    Elem.Free;
  end;

  QTop := 0;
  QBot := 0;
  SetLength(WPlate, NX);
  for EX := IX0 div FP to IX1 div FP - 1 do
    for I := 0 to FP do
      WPlate[EX * FP + I] := WPlate[EX * FP + I]
        + 0.5 * FW[I] * (XB[EX + 1] - XB[EX]);
  SetLength(Keep, NX);
  Cnt := 0;
  for I := IX0 to IX1 do begin
    QTop := QTop + React[IYTop * NX + I];
    QBot := QBot + React[IYBot * NX + I];
    { the density is singular at the ends: leave out what is within
      0.004 of them, which would only set the plot's scale }
    if (XN[I] > -HalfWidth + 0.004) and (XN[I] < HalfWidth - 0.004) then begin
      Keep[Cnt] := I;
      Inc(Cnt);
    end;
  end;
  PlateX := TVMobj.Create(1, Cnt);
  SigmaTop := TVMobj.Create(1, Cnt);
  for K := 0 to Cnt - 1 do begin
    PlateX[0, K] := XN[Keep[K]];
    SigmaTop[0, K] := React[IYTop * NX + Keep[K]] / WPlate[Keep[K]];
  end;
end;

{ the element of the lines B that holds V, and the P+1 Lagrange
  polynomials' values there }
procedure TSpectralCapacitor.Basis(const B: TDoubleArray; V: Double;
  out E: Integer; out Phi: TDoubleArray);
var
  Lo, Hi, Mid, I: Integer;
  T, S, D: Double;
begin
  V := EnsureRange(V, -1, 1);
  Lo := 0;
  Hi := High(B);
  while Hi - Lo > 1 do begin
    Mid := (Lo + Hi) div 2;
    if B[Mid] <= V then Lo := Mid else Hi := Mid;
  end;
  E := Lo;
  T := 2 * (V - B[E]) / (B[E + 1] - B[E]) - 1;
  SetLength(Phi, FP + 1);
  for I := 0 to FP do
    if Abs(T - FXi[I]) < 1e-14 then begin
      Phi[I] := 1;                         { on a node: the others are 0 }
      Exit;
    end;
  S := 0;
  for I := 0 to FP do begin
    D := FBary[I] / (T - FXi[I]);
    Phi[I] := D;
    S := S + D;
  end;
  for I := 0 to FP do Phi[I] := Phi[I] / S;
end;

function TSpectralCapacitor.ValueAt(PX, PY: Double): Double;
var
  EX, EY, I, J: Integer;
  PhiX, PhiY: TDoubleArray;
  S: Double;
begin
  Basis(XB, PX, EX, PhiX);
  Basis(YB, PY, EY, PhiY);
  Result := 0;
  for J := 0 to FP do begin
    S := 0;
    for I := 0 to FP do
      S := S + PhiX[I] * U[(EY * FP + J) * NX + EX * FP + I];
    Result := Result + PhiY[J] * S;
  end;
end;

function TSpectralCapacitor.SampleGrid(N: Integer): TVMobj;
var
  IX, IY, I, J: Integer;
  EX, EY: TIntegerArray;
  PhiX, PhiY: array of TDoubleArray;
  S, V: Double;
begin
  Result := TVMobj.Create(N, N);
  SetLength(EX, N);
  SetLength(EY, N);
  SetLength(PhiX, N);
  SetLength(PhiY, N);
  for I := 0 to N - 1 do begin
    Basis(XB, -1 + 2 * I / (N - 1), EX[I], PhiX[I]);
    Basis(YB, -1 + 2 * I / (N - 1), EY[I], PhiY[I]);
  end;
  for IY := 0 to N - 1 do
    for IX := 0 to N - 1 do begin
      V := 0;
      for J := 0 to FP do begin
        S := 0;
        for I := 0 to FP do
          S := S + PhiX[IX][I] * U[(EY[IY] * FP + J) * NX + EX[IX] * FP + I];
        V := V + PhiY[IY][J] * S;
      end;
      Result[IY, IX] := V;
    end;
end;

end.
