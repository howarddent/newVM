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

unit uhelmsem;

{*******************************************************************************

     The Helmholtz coils of uhelmmodel.pas by spectral elements: FEM4's
     TFace_QnV1 (quadrangles of order P with Gauss-Lobatto nodes) on a
     mesh of rectangles, in place of three-node triangles on a gmsh
     mesh. The equation, the unknown u = A/r, the domain and the outer
     boundary's dipole value are the same.

     COEFFICIENTS. div(r^3 grad u) = -mu0 J r^2: the element takes r^3
     at its nodes (SetNodeConductivity) and, in a winding, mu0 J r^2 at
     its nodes (SetSourceOnFace), both into its Gauss-Lobatto
     quadrature.

     MESH. Lines r = const and z = const. Each winding is one element
     (more with Layers), so the current density's jump is on element
     edges. Away from the windings the elements double in size at each
     step, up to Radius/4 inside the coils and without limit outside
     them. With Layers > 0 further lines close in on each winding's
     edges, at Winding x 0.15^k either side: the solution's higher
     derivatives are singular at the windings' corners.

     THE FIELD. B_z = 2u + r du/dr and B_r = -r du/dz from the
     element's own polynomial, differentiated exactly (FieldAt). At the
     nodes the elements sharing one are averaged.

     For drawing, each element is cut into its (P x P) cells of nodes
     and those into two triangles, which the form contours as it does
     the gmsh mesh's.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM, newVMsparse, uhelmmodel;

type
  { THelmholtzSEM }
  THelmholtzSEM = class(THelmBase)
  private
    FP: Integer;
    FXi, FBary: TDoubleArray;
    FD: array of TDoubleArray;
    FRB, FZB: TDoubleArray;            { the mesh lines }
    FNR, FNZ: Integer;                 { nodes along r and along z }
    function Fill(A, B, HA, HB, Cap: Double): TDoubleArray;
    procedure Basis(const Bk: TDoubleArray; V: Double; out E: Integer;
      out Phi, DPhi: TDoubleArray);
  public
    { Layers: lines closing in on the windings' edges. ExactBoundary:
      the exact u on the outer boundary in place of the dipole's. }
    constructor Create(Radius, Sep, Winding: Double; Order, Layers: Integer;
      ExactBoundary: Boolean = False);
    procedure FieldAt(PR, PZ: Double; out BR, BZ: Double); override;
    property Order: Integer read FP;
  end;

implementation

uses
  hirestimer, CXS.FEMLAP.Assembly, CXS.FEMLAP.Face_QnV1;

{ lines from A to B: steps of HA from A and of HB from B (0 = no limit
  at that end), doubling as they go, to Cap at most (0 = none), until
  they meet. A and B themselves are not returned. }
function THelmholtzSEM.Fill(A, B, HA, HB, Cap: Double): TDoubleArray;
var
  X, Y, H, K, V: Double;
  N, I, J: Integer;

  procedure Add(P: Double);
  begin
    SetLength(Result, N + 1);
    Result[N] := P;
    Inc(N);
  end;

  function Grow(S: Double): Double;
  begin
    Result := 2 * S;
    if (Cap > 0) and (Result > Cap) then Result := Cap;
  end;

begin
  SetLength(Result, 0);
  N := 0;
  X := A;
  Y := B;
  H := HA;
  K := HB;
  if (H = 0) and (K = 0) then Exit;
  while True do begin
    if (H > 0) and ((K = 0) or (H <= K)) then begin
      if Y - X <= 1.5 * H then Break;
      X := X + H;
      Add(X);
      H := Grow(H);
    end
    else begin
      if Y - X <= 1.5 * K then Break;
      Y := Y - K;
      Add(Y);
      K := Grow(K);
    end;
  end;
  for I := 1 to N - 1 do begin
    V := Result[I];
    J := I - 1;
    while (J >= 0) and (Result[J] > V) do begin
      Result[J + 1] := Result[J];
      Dec(J);
    end;
    Result[J + 1] := V;
  end;
end;

constructor THelmholtzSEM.Create(Radius, Sep, Winding: Double;
  Order, Layers: Integer; ExactBoundary: Boolean);
var
  Elem: TFace_QnV1;
  Assembly: TAssembly;
  NER, NEZ, ER, EZ, I, J, K, Id, Cnt, MSize, NE, A, B, C, D: Integer;
  T0, S, Moment, Rho, J0, HR, HZ, UR, UZ: Double;
  IsFixed: TBooleanArray;
  Known, Val, Cond, Src, Weight: TDoubleArray;
  OldToNew, RowI, ColI: TIntegerArray;
  NodeId: array of Integer;
  Ke, Fe, Fg, Ug: TVMobj;
  Kg: TVMSparseMtx;
  InWinding: Boolean;

  procedure Append(var L: TDoubleArray; const More: TDoubleArray);
  var
    Q, N0: Integer;
  begin
    N0 := Length(L);
    SetLength(L, N0 + Length(More));
    for Q := 0 to High(More) do L[N0 + Q] := More[Q];
  end;

  procedure Append1(var L: TDoubleArray; V: Double);
  begin
    SetLength(L, Length(L) + 1);
    L[High(L)] := V;
  end;

  { a winding's two edges at C - W/2 and C + W/2, with the graded lines
    either side of each (Room: the space outside each edge) }
  procedure WindingLines(var L: TDoubleArray; C, RoomLo, RoomHi: Double);
  var
    Q: Integer;
    G: Double;
  begin
    Append1(L, C - 0.5 * Winding);
    Append1(L, C + 0.5 * Winding);
    for Q := 1 to Layers do begin
      G := Winding * Power(0.15, Q);
      Append1(L, C - 0.5 * Winding + G);
      Append1(L, C + 0.5 * Winding - G);
      if G < 0.45 * RoomLo then Append1(L, C - 0.5 * Winding - G);
      if G < 0.45 * RoomHi then Append1(L, C + 0.5 * Winding + G);
    end;
  end;

  procedure Sort(var L: TDoubleArray);
  var
    Q, P: Integer;
    V: Double;
  begin
    for Q := 1 to High(L) do begin
      V := L[Q];
      P := Q - 1;
      while (P >= 0) and (L[P] > V) do begin
        L[P + 1] := L[P];
        Dec(P);
      end;
      L[P + 1] := V;
    end;
  end;

  procedure SetElement(QR, QZ: Integer);
  var
    LI, LJ, LA: Integer;
    RR: Double;
  begin
    Elem.SetCorners(FRB[QR], FZB[QZ], FRB[QR + 1], FZB[QZ], FRB[QR + 1],
      FZB[QZ + 1], FRB[QR], FZB[QZ + 1]);
    for LJ := 0 to FP do
      for LI := 0 to FP do begin
        LA := LJ * (FP + 1) + LI;
        NodeId[LA] := (QZ * FP + LJ) * FNR + QR * FP + LI;
        Elem.NodeId[LA] := NodeId[LA];
        RR := R[NodeId[LA]];
        Cond[LA] := RR * RR * RR;
        Src[LA] := Mu0 * J0 * RR * RR;
      end;
    Elem.SetNodeConductivity(Cond);
    Elem.Calc;
  end;

begin
  inherited Create;
  FP := Order;
  FRadius := Radius;
  FSep := Sep;
  FWinding := Winding;
  FOuter := 10 * Radius;
  MethodName := Format('FEM4 spectral elements (TFace_QnV1), order %d', [FP]);

  T0 := HighResTimer.MilliSeconds;
  { the lines along r }
  SetLength(FRB, 0);
  Append1(FRB, 0);
  Append1(FRB, FOuter);
  WindingLines(FRB, Radius, Radius - 0.5 * Winding, FOuter);
  Append(FRB, Fill(0, Radius - 0.5 * Winding, 0, Winding, 0.25 * Radius));
  Append(FRB, Fill(Radius + 0.5 * Winding, FOuter, Winding, 0, 0));
  Sort(FRB);
  { and along z }
  SetLength(FZB, 0);
  Append1(FZB, -FOuter);
  Append1(FZB, FOuter);
  WindingLines(FZB, 0.5 * Sep, Sep - Winding, FOuter);
  WindingLines(FZB, -0.5 * Sep, FOuter, Sep - Winding);
  Append(FZB, Fill(-0.5 * Sep + 0.5 * Winding, 0.5 * Sep - 0.5 * Winding, Winding,
    Winding, 0.25 * Radius));
  Append(FZB, Fill(0.5 * Sep + 0.5 * Winding, FOuter, Winding, 0, 0));
  Append(FZB, Fill(-FOuter, -0.5 * Sep - 0.5 * Winding, 0, Winding, 0));
  Sort(FZB);

  Elem := TFace_QnV1.CreateOrder(FP);
  Assembly := TAssembly.Create;
  try
    SetLength(FXi, FP + 1);
    SetLength(FBary, FP + 1);
    SetLength(FD, FP + 1);
    for I := 0 to FP do begin
      FXi[I] := Elem.Xi[I];
      SetLength(FD[I], FP + 1);
      for J := 0 to FP do FD[I][J] := Elem.Deriv[I, J];
    end;
    for I := 0 to FP do begin
      S := 1;
      for J := 0 to FP do
        if J <> I then S := S * (FXi[I] - FXi[J]);
      FBary[I] := 1 / S;
    end;

    NER := High(FRB);
    NEZ := High(FZB);
    NElem := NER * NEZ;
    FNR := NER * FP + 1;
    FNZ := NEZ * FP + 1;
    NNodes := FNR * FNZ;
    SetLength(R, NNodes);
    SetLength(Z, NNodes);
    for EZ := 0 to NEZ - 1 do
      for J := 0 to FP do
        for ER := 0 to NER - 1 do
          for I := 0 to FP do begin
            Id := (EZ * FP + J) * FNR + ER * FP + I;
            R[Id] := FRB[ER] + 0.5 * (FXi[I] + 1) * (FRB[ER + 1] - FRB[ER]);
            Z[Id] := FZB[EZ] + 0.5 * (FXi[J] + 1) * (FZB[EZ + 1] - FZB[EZ]);
          end;
    { exactly on the axis and the boundary, whatever the rounding }
    for J := 0 to FNZ - 1 do begin
      R[J * FNR] := 0;
      R[J * FNR + FNR - 1] := FOuter;
    end;

    Moment := 2 * Pi * (Radius * Radius + Winding * Winding / 12);
    SetLength(IsFixed, NNodes);
    SetLength(Known, NNodes);
    SetLength(OldToNew, NNodes);
    MSize := 0;
    for J := 0 to FNZ - 1 do
      for I := 0 to FNR - 1 do begin
        Id := J * FNR + I;
        IsFixed[Id] := (I = FNR - 1) or (J = 0) or (J = FNZ - 1);
        if IsFixed[Id] then begin
          if ExactBoundary then
            Known[Id] := ExactU(R[Id], Z[Id], 4)
          else begin
            Rho := Hypot(R[Id], Z[Id]);
            Known[Id] := Mu0 * Moment / (4 * Pi * Rho * Rho * Rho);
          end;
          OldToNew[Id] := -1;
        end
        else begin
          OldToNew[Id] := MSize;
          Inc(MSize);
        end;
      end;
    MeshMs := HighResTimer.MilliSeconds - T0;

    T0 := HighResTimer.MilliSeconds;
    J0 := 1 / (Winding * Winding);
    NE := (FP + 1) * (FP + 1);
    SetLength(NodeId, NE);
    SetLength(Cond, NE);
    SetLength(Src, NE);
    SetLength(RowI, NElem * NE * NE);
    SetLength(ColI, NElem * NE * NE);
    SetLength(Val, NElem * NE * NE);
    Fg := TVMobj.Create(MSize, 1);
    Cnt := 0;
    for EZ := 0 to NEZ - 1 do
      for ER := 0 to NER - 1 do begin
        SetElement(ER, EZ);
        S := 0.5 * (FRB[ER] + FRB[ER + 1]);
        Rho := Abs(0.5 * (FZB[EZ] + FZB[EZ + 1]));
        InWinding := (Abs(S - Radius) < 0.5 * Winding)
          and (Abs(Rho - 0.5 * Sep) < 0.5 * Winding);
        if InWinding then Elem.SetSourceOnFace(Src);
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
  finally
    Assembly.Free;
    Elem.Free;
  end;

  SetLength(U, NNodes);
  SetLength(Psi, NNodes);
  for Id := 0 to NNodes - 1 do begin
    if IsFixed[Id] then U[Id] := Known[Id]
    else U[Id] := Ug[OldToNew[Id], 0];
    Psi[Id] := R[Id] * R[Id] * U[Id];
  end;

  { the field at the nodes: each element's own derivative there, the
    elements sharing a node averaged }
  SetLength(BzN, NNodes);
  SetLength(BrN, NNodes);
  SetLength(Weight, NNodes);
  for EZ := 0 to NEZ - 1 do
    for ER := 0 to NER - 1 do begin
      HR := FRB[ER + 1] - FRB[ER];
      HZ := FZB[EZ + 1] - FZB[EZ];
      for J := 0 to FP do
        for I := 0 to FP do begin
          Id := (EZ * FP + J) * FNR + ER * FP + I;
          UR := 0;
          UZ := 0;
          for K := 0 to FP do begin
            UR := UR + FD[I][K] * U[(EZ * FP + J) * FNR + ER * FP + K];
            UZ := UZ + FD[J][K] * U[(EZ * FP + K) * FNR + ER * FP + I];
          end;
          UR := UR * 2 / HR;
          UZ := UZ * 2 / HZ;
          BzN[Id] := BzN[Id] + 2 * U[Id] + R[Id] * UR;
          BrN[Id] := BrN[Id] - R[Id] * UZ;
          Weight[Id] := Weight[Id] + 1;
        end;
    end;
  for Id := 0 to NNodes - 1 do begin
    BzN[Id] := BzN[Id] / Weight[Id];
    BrN[Id] := BrN[Id] / Weight[Id];
  end;

  { triangles for contouring: two a cell of nodes }
  NTri := 2 * (FNR - 1) * (FNZ - 1);
  SetLength(Tri, NTri);
  Cnt := 0;
  for J := 0 to FNZ - 2 do
    for I := 0 to FNR - 2 do begin
      A := J * FNR + I;
      B := A + 1;
      C := A + FNR + 1;
      D := A + FNR;
      Tri[Cnt][0] := A;  Tri[Cnt][1] := B;  Tri[Cnt][2] := C;
      Inc(Cnt);
      Tri[Cnt][0] := A;  Tri[Cnt][1] := C;  Tri[Cnt][2] := D;
      Inc(Cnt);
    end;
  SetLength(ElemLines, Length(FRB) + Length(FZB));
  for I := 0 to High(FRB) do begin
    ElemLines[I][0] := FRB[I];  ElemLines[I][1] := -FOuter;
    ElemLines[I][2] := FRB[I];  ElemLines[I][3] := FOuter;
  end;
  for I := 0 to High(FZB) do begin
    ElemLines[Length(FRB) + I][0] := 0;       ElemLines[Length(FRB) + I][1] := FZB[I];
    ElemLines[Length(FRB) + I][2] := FOuter;  ElemLines[Length(FRB) + I][3] := FZB[I];
  end;
end;

{ the element of the lines Bk that holds V, the P+1 Lagrange polynomials'
  values there and their derivatives with respect to V }
procedure THelmholtzSEM.Basis(const Bk: TDoubleArray; V: Double; out E: Integer;
  out Phi, DPhi: TDoubleArray);
var
  Lo, Hi, Mid, I, Q, Hit: Integer;
  T, S, D: Double;
begin
  V := EnsureRange(V, Bk[0], Bk[High(Bk)]);
  Lo := 0;
  Hi := High(Bk);
  while Hi - Lo > 1 do begin
    Mid := (Lo + Hi) div 2;
    if Bk[Mid] <= V then Lo := Mid else Hi := Mid;
  end;
  E := Lo;
  T := 2 * (V - Bk[E]) / (Bk[E + 1] - Bk[E]) - 1;
  SetLength(Phi, FP + 1);
  SetLength(DPhi, FP + 1);
  Hit := -1;
  for I := 0 to FP do
    if Abs(T - FXi[I]) < 1e-13 then Hit := I;
  if Hit >= 0 then begin
    for I := 0 to FP do Phi[I] := 0;
    Phi[Hit] := 1;
  end
  else begin
    S := 0;
    for I := 0 to FP do begin
      D := FBary[I] / (T - FXi[I]);
      Phi[I] := D;
      S := S + D;
    end;
    for I := 0 to FP do Phi[I] := Phi[I] / S;
  end;
  { a polynomial's derivative is the interpolant of its node values }
  for I := 0 to FP do begin
    S := 0;
    for Q := 0 to FP do S := S + Phi[Q] * FD[Q][I];
    DPhi[I] := S * 2 / (Bk[E + 1] - Bk[E]);
  end;
end;

procedure THelmholtzSEM.FieldAt(PR, PZ: Double; out BR, BZ: Double);
var
  ER, EZ, I, J: Integer;
  PhiR, DPhiR, PhiZ, DPhiZ: TDoubleArray;
  V, VR, VZ, S, SR, UV: Double;
  Neg: Boolean;
begin
  Neg := PR < 0;
  PR := Abs(PR);
  Basis(FRB, PR, ER, PhiR, DPhiR);
  Basis(FZB, PZ, EZ, PhiZ, DPhiZ);
  V := 0;
  VR := 0;
  VZ := 0;
  for J := 0 to FP do begin
    S := 0;
    SR := 0;
    for I := 0 to FP do begin
      UV := U[(EZ * FP + J) * FNR + ER * FP + I];
      S := S + PhiR[I] * UV;
      SR := SR + DPhiR[I] * UV;
    end;
    V := V + PhiZ[J] * S;
    VR := VR + PhiZ[J] * SR;
    VZ := VZ + DPhiZ[J] * S;
  end;
  BZ := 2 * V + PR * VR;
  BR := -PR * VZ;
  if Neg then BR := -BR;
end;

end.
