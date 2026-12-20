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

unit umrimodel;

{*******************************************************************************

     The stray magnetic field of a whole-body MRI magnet, by spectral
     finite elements (FEM4's TFace_QnV1 on a graded mesh of rectangles,
     solved by PARDISO), and from it the surface outside which the
     field is below a safety level (0.5 mT, "5 gauss").

     THE MAGNET. A solenoid: a winding of rectangular cross-section,
     inner radius = the bore's (0.30 m), length 1.5 m, thickness
     Thick, carrying a uniform current density round the axis, set so
     that the field at the centre is B0 (3 T). That is all the
     question gives; a real magnet has several coils placed to make
     the centre field uniform, which changes the field far away very
     little (it is the dipole moment that counts there).

     MULTI-COIL MAGNET (MultiCoil). Nearer a real one: eight main coils
     of inner radius 0.50 m and two shield coils of inner radius 0.95 m
     carrying the reverse current, all at one current density, inside
     |z| <= 0.70 m - what a cryostat 1.5 m long with a 0.9 m warm bore
     holds; the 0.6 m patient bore is what the gradient and body coils
     leave of that. The coils' positions and sections (mricoils.inc)
     come from design_magnet.py, a least-squares search that makes the
     axial field's terms to z^12 and the dipole moment vanish. It is a
     plausible layout, not any maker's design.

     ACTIVE SHIELDING of the solenoid (optional). A second winding of the same length
     and thickness at ShieldFactor x the bore radius, carrying the
     opposite current, of the size that cancels the magnet's dipole
     moment (current density x (R2^3 - R1^3) equal for the two). The
     main current rises to keep B0. By symmetry about the mid plane
     the next moment left is the octupole, falling as distance^-5.
     Every clinical 3 T magnet is shielded in this way (with shield
     coils at the ends rather than a full-length winding).

     EQUATION. As demos/Helmholtz (uhelmmodel.pas has the derivation):
     the field is axisymmetric, the unknown is u = A/r (A the
     azimuthal vector potential), and
         div( r^3 grad u ) = -mu0 J r^2     in the (r, z) half plane,
         B_z = 2 u + r du/dr,   B_r = -r du/dz.
     The element takes r^3 at its nodes (SetNodeConductivity) and
     mu0 J r^2 at its nodes in a winding (SetSourceOnFace).

     DOMAIN. 0 <= r <= Outer, |z| <= Outer (default 30 m). On the outer
     boundary u is a point dipole's, mu0 m/(4 pi rho^3), with the
     windings' own moment m (zero when shielded).

     MESH. Lines r = const and z = const. Every coil's faces are on
     lines, so the current density's jump is on element edges. From
     each face the elements double in size from Step, among the coils
     up to 0.15 m and outside them without limit: the field's own
     length scale is the distance from the magnet. (Further lines
     closing in on the coils' corners were tried and change nothing.)

     EXACT FIELD, for checking: a circular filament's field in complete
     elliptic integrals (uhelmmodel.LoopField), summed over Gauss
     points of each winding's cross-section (ExactField); and on the
     axis at the centre the closed form for a thick solenoid
     (ExactCentre).

     Lengths are metres and fields tesla, after scaling to B0.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, Math, newVM, newVMsparse, uhelmmodel;

type
  TMRIWinding = record
    R1, R2, Z1, Z2: Double;     { cross-section R1..R2 by Z1..Z2 }
    J: Double;                  { current density, A/m2, signed }
  end;

  { TMRIMagnet }
  TMRIMagnet = class
  private
    FP: Integer;
    FXi, FBary: TDoubleArray;
    FD: array of TDoubleArray;
    FRB, FZB: TDoubleArray;            { the mesh lines }
    FNR, FNZ: Integer;                 { nodes along r and along z }
    FOuter, FB0: Double;
    function Fill(A, B, HA, HB, Cap: Double): TDoubleArray;
    procedure Basis(const Bk: TDoubleArray; V: Double; out E: Integer;
      out Phi, DPhi: TDoubleArray);
  public
    Windings: array of TMRIWinding;
    NNodes, NElem, Unknowns, NonZeros: Integer;
    R, Z, U: TDoubleArray;             { node positions and u = A/r, scaled }
    MeshMs, AssembleMs, SolveMs: Double;
    Moment: Double;                    { dipole moment, A m2 }
    PeakB, PeakR, PeakZ: Double;       { largest field at a node, and where }
    Description: string;
    { for the picture: the patient bore's radius, the cryostat's inner
      and outer radii and half length, and the inner radius of the
      main coils }
    BoreRadius, CryoR1, CryoR2, CryoHalfLen, CoilRadius: Double;
    { Coils: their sections, with relative current densities, which
      are scaled to give B0 at the centre. Step: the elements' size at
      the coils' faces. }
    constructor Create(const Coils: array of TMRIWinding; B0, Step: Double;
      Order: Integer; Outer: Double = 30);
    { a solenoid. Bore: its diameter. Len: the winding's length. Thick:
      its radial thickness. ShieldFactor: the shield winding's inner
      radius over the bore's. }
    class function Solenoid(Bore, Len, Thick, B0: Double; Shielded: Boolean;
      ShieldFactor: Double; Order: Integer): TMRIMagnet;
    { the multi-coil shielded magnet of mricoils.inc }
    class function MultiCoil(B0: Double; Order: Integer): TMRIMagnet;
    { peak-to-peak variation of B_z over a sphere of the given diameter
      about the centre, parts per million of B0 }
    function Uniformity(Diameter: Double; Exact: Boolean = False): Double;
    { the field at a point (|PR| is used), tesla }
    procedure FieldAt(PR, PZ: Double; out BR, BZ: Double);
    function BMag(PR, PZ: Double): Double;
    { u = A/r there; the flux function is r^2 u }
    function UAt(PR, PZ: Double): Double;
    { the exact field of the same windings }
    procedure ExactField(PR, PZ: Double; out BR, BZ: Double);
    function ExactMag(PR, PZ: Double): Double;
    { the exact centre field from the closed form }
    function ExactCentre: Double;
    { how far from the centre the field falls to Level along the ray at
      Angle (radians) from the axis; Exact uses the exact field }
    function Reach(Level, Angle: Double; Exact: Boolean = False): Double;
    { the same along the line at Depth below the axis: along the axis's
      direction (Across = False) or across it in the mid plane }
    function FloorReach(Level, Depth: Double; Across: Boolean): Double;
    { total ampere-turns of winding i }
    function AmpereTurns(I: Integer): Double;
    { stored energy, joules:  pi x integral of J r^2 u  over the windings }
    function Energy: Double;
    property Order: Integer read FP;
    property Outer: Double read FOuter;
    property B0: Double read FB0;
    property RLines: TDoubleArray read FRB;
    property ZLines: TDoubleArray read FZB;
  end;

implementation

uses
  hirestimer, CXS.FEMLAP.Assembly, CXS.FEMLAP.Face_QnV1;

{$I mricoils.inc}

class function TMRIMagnet.Solenoid(Bore, Len, Thick, B0: Double;
  Shielded: Boolean; ShieldFactor: Double; Order: Integer): TMRIMagnet;
var
  C: array of TMRIWinding;
begin
  if Shielded then SetLength(C, 2) else SetLength(C, 1);
  C[0].R1 := 0.5 * Bore;
  C[0].R2 := 0.5 * Bore + Thick;
  C[0].Z1 := -0.5 * Len;
  C[0].Z2 := 0.5 * Len;
  C[0].J := 1;
  if Shielded then begin
    C[1] := C[0];
    C[1].R1 := ShieldFactor * 0.5 * Bore;
    C[1].R2 := C[1].R1 + Thick;
    { the current that cancels the dipole moment }
    C[1].J := -(Power(C[0].R2, 3) - Power(C[0].R1, 3))
      / (Power(C[1].R2, 3) - Power(C[1].R1, 3));
  end;
  Result := TMRIMagnet.Create(C, B0, Thick, Order);
  if Shielded then Result.Description := 'solenoid with a shield winding'
  else Result.Description := 'solenoid, unshielded';
  Result.BoreRadius := 0.5 * Bore;
  Result.CoilRadius := 0.5 * Bore;
  Result.CryoR1 := 0.5 * Bore - 0.02;
  Result.CryoR2 := C[High(C)].R2 + 0.12;
  Result.CryoHalfLen := 0.5 * Len + 0.12;
end;

class function TMRIMagnet.MultiCoil(B0: Double; Order: Integer): TMRIMagnet;
var
  C: array of TMRIWinding;
  K: Integer;
begin
  SetLength(C, 2 * MultiCoilCount);
  for K := 0 to MultiCoilCount - 1 do begin
    C[2 * K].R1 := MultiCoils[K, 0];
    C[2 * K].R2 := MultiCoils[K, 1];
    C[2 * K].Z1 := MultiCoils[K, 2];
    C[2 * K].Z2 := MultiCoils[K, 3];
    C[2 * K].J := MultiCoils[K, 4];
    C[2 * K + 1] := C[2 * K];
    C[2 * K + 1].Z1 := -MultiCoils[K, 3];
    C[2 * K + 1].Z2 := -MultiCoils[K, 2];
  end;
  Result := TMRIMagnet.Create(C, B0, 0.04, Order);
  Result.Description := Format('%d main coils and 2 shield coils',
    [2 * MultiCoilCount - 2]);
  Result.BoreRadius := 0.30;
  Result.CoilRadius := MultiCoils[0, 0];
  Result.CryoR1 := 0.45;
  Result.CryoR2 := 1.08;
  Result.CryoHalfLen := 0.75;
end;

{ lines from A to B: steps of HA from A and of HB from B (0 = no limit
  at that end), doubling as they go, to Cap at most (0 = none), until
  they meet. A and B themselves are not returned. }
function TMRIMagnet.Fill(A, B, HA, HB, Cap: Double): TDoubleArray;
var
  X, Y, H, K: Double;
  N: Integer;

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
end;

constructor TMRIMagnet.Create(const Coils: array of TMRIWinding; B0, Step: Double;
  Order: Integer; Outer: Double);
const
  CapIn = 0.15;
var
  Elem: TFace_QnV1;
  Assembly: TAssembly;
  NER, NEZ, ER, EZ, I, J, K, W, Id, Cnt, MSize, NE: Integer;
  T0, S, Rho, HR, HZ, UR, UZ, MC, ZC, Scale, BR, BZ, V, JHere, RTop, ZTop: Double;
  IsFixed: TBooleanArray;
  Known, Val, Cond, Src, Weight, BzN, BrN, Hard: TDoubleArray;
  OldToNew, RowI, ColI: TIntegerArray;
  NodeId: array of Integer;
  Ke, Fe, Fg, Ug: TVMobj;
  Kg: TVMSparseMtx;

  procedure Append(var L: TDoubleArray; const More: TDoubleArray);
  var
    Q, N0: Integer;
  begin
    N0 := Length(L);
    SetLength(L, N0 + Length(More));
    for Q := 0 to High(More) do L[N0 + Q] := More[Q];
  end;

  procedure Append1(var L: TDoubleArray; V1: Double);
  begin
    SetLength(L, Length(L) + 1);
    L[High(L)] := V1;
  end;

  { in order, and each value once }
  procedure Sort(var L: TDoubleArray);
  var
    Q, P, N: Integer;
    V1: Double;
  begin
    for Q := 1 to High(L) do begin
      V1 := L[Q];
      P := Q - 1;
      while (P >= 0) and (L[P] > V1) do begin
        L[P + 1] := L[P];
        Dec(P);
      end;
      L[P + 1] := V1;
    end;
    N := 1;
    for Q := 1 to High(L) do
      if L[Q] - L[N - 1] > 1e-9 then begin
        L[N] := L[Q];
        Inc(N);
      end;
    SetLength(L, N);
  end;

  { the lines between the faces in Hd (in order, from Lo to the outer
    boundary): doubling from Step at each face, to CapIn at most as far
    as Top, the coils' own extent }
  procedure Grade(var L: TDoubleArray; const Hd: TDoubleArray; Lo, Top: Double);
  var
    Q: Integer;
    HA, HB, Cap: Double;
  begin
    for Q := 0 to High(Hd) - 1 do begin
      if Hd[Q] <= Lo then HA := 0 else HA := Step;
      if Q + 1 = High(Hd) then HB := 0 else HB := Step;
      if Hd[Q + 1] <= Top + 1e-9 then Cap := CapIn else Cap := 0;
      if (HA = 0) and (HB = 0) then Continue;
      Append(L, Fill(Hd[Q], Hd[Q + 1], HA, HB, Cap));
    end;
    Append(L, Hd);
  end;

  procedure SetElement(QR, QZ: Integer; JJ: Double);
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
        Src[LA] := Mu0 * JJ * RR * RR;
      end;
    Elem.SetNodeConductivity(Cond);
    Elem.Calc;
  end;

begin
  inherited Create;
  FP := Order;
  FOuter := Outer;
  FB0 := B0;
  SetLength(Windings, Length(Coils));
  for W := 0 to High(Coils) do Windings[W] := Coils[W];

  { dipole moment: integral of J pi r^2 over the cross-sections }
  MC := 0;
  RTop := 0;
  ZTop := 0;
  for W := 0 to High(Windings) do begin
    MC := MC + Windings[W].J * Pi * (Windings[W].Z2 - Windings[W].Z1)
      * (Power(Windings[W].R2, 3) - Power(Windings[W].R1, 3)) / 3;
    RTop := Max(RTop, Windings[W].R2);
    ZTop := Max(ZTop, Max(Abs(Windings[W].Z1), Abs(Windings[W].Z2)));
  end;

  T0 := HighResTimer.MilliSeconds;
  { the lines along r }
  SetLength(Hard, 0);
  Append1(Hard, 0);
  Append1(Hard, FOuter);
  for W := 0 to High(Windings) do begin
    Append1(Hard, Windings[W].R1);
    Append1(Hard, Windings[W].R2);
  end;
  Sort(Hard);
  SetLength(FRB, 0);
  Grade(FRB, Hard, 0, RTop);
  Sort(FRB);
  { and along z: the upper half, then its mirror image }
  SetLength(Hard, 0);
  Append1(Hard, 0);
  Append1(Hard, FOuter);
  for W := 0 to High(Windings) do begin
    Append1(Hard, Abs(Windings[W].Z1));
    Append1(Hard, Abs(Windings[W].Z2));
  end;
  Sort(Hard);
  SetLength(Known, 0);
  Grade(Known, Hard, 0, ZTop);
  SetLength(FZB, 0);
  for I := 0 to High(Known) do begin
    Append1(FZB, Known[I]);
    Append1(FZB, -Known[I]);
  end;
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

    SetLength(IsFixed, NNodes);
    SetLength(Known, NNodes);
    SetLength(OldToNew, NNodes);
    MSize := 0;
    for J := 0 to FNZ - 1 do
      for I := 0 to FNR - 1 do begin
        Id := J * FNR + I;
        IsFixed[Id] := (I = FNR - 1) or (J = 0) or (J = FNZ - 1);
        if IsFixed[Id] then begin
          Rho := Hypot(R[Id], Z[Id]);
          Known[Id] := Mu0 * MC / (4 * Pi * Rho * Rho * Rho);
          OldToNew[Id] := -1;
        end
        else begin
          OldToNew[Id] := MSize;
          Inc(MSize);
        end;
      end;
    MeshMs := HighResTimer.MilliSeconds - T0;

    T0 := HighResTimer.MilliSeconds;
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
        S := 0.5 * (FRB[ER] + FRB[ER + 1]);
        ZC := 0.5 * (FZB[EZ] + FZB[EZ + 1]);
        JHere := 0;
        for W := 0 to High(Windings) do
          if (S > Windings[W].R1) and (S < Windings[W].R2)
            and (ZC > Windings[W].Z1) and (ZC < Windings[W].Z2) then
            JHere := Windings[W].J;
        SetElement(ER, EZ, JHere);
        if JHere <> 0 then Elem.SetSourceOnFace(Src);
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
  for Id := 0 to NNodes - 1 do
    if IsFixed[Id] then U[Id] := Known[Id]
    else U[Id] := Ug[OldToNew[Id], 0];

  { scale to the centre field asked for }
  FieldAt(0, 0, BR, BZ);
  Scale := B0 / BZ;
  for Id := 0 to NNodes - 1 do U[Id] := U[Id] * Scale;
  for W := 0 to High(Windings) do Windings[W].J := Windings[W].J * Scale;
  Moment := MC * Scale;

  { the largest field, looked for at the nodes: each element's own
    derivative there, the elements sharing a node averaged }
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
  PeakB := 0;
  for Id := 0 to NNodes - 1 do begin
    V := Hypot(BzN[Id], BrN[Id]) / Weight[Id];
    if V > PeakB then begin
      PeakB := V;
      PeakR := R[Id];
      PeakZ := Z[Id];
    end;
  end;
end;

{ the element of the lines Bk that holds V, the P+1 Lagrange polynomials'
  values there and their derivatives with respect to V }
procedure TMRIMagnet.Basis(const Bk: TDoubleArray; V: Double; out E: Integer;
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

procedure TMRIMagnet.FieldAt(PR, PZ: Double; out BR, BZ: Double);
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

function TMRIMagnet.BMag(PR, PZ: Double): Double;
var
  BR, BZ: Double;
begin
  FieldAt(PR, PZ, BR, BZ);
  Result := Hypot(BR, BZ);
end;

function TMRIMagnet.UAt(PR, PZ: Double): Double;
var
  ER, EZ, I, J: Integer;
  PhiR, DPhiR, PhiZ, DPhiZ: TDoubleArray;
  S: Double;
begin
  PR := Abs(PR);
  Basis(FRB, PR, ER, PhiR, DPhiR);
  Basis(FZB, PZ, EZ, PhiZ, DPhiZ);
  Result := 0;
  for J := 0 to FP do begin
    S := 0;
    for I := 0 to FP do
      S := S + PhiR[I] * U[(EZ * FP + J) * FNR + ER * FP + I];
    Result := Result + PhiZ[J] * S;
  end;
end;

procedure TMRIMagnet.ExactField(PR, PZ: Double; out BR, BZ: Double);
const
  NG = 4;
var
  W, Pn, NPan, I, J: Integer;
  GT, GW: TDoubleArray;
  HP, ZM, RM, HT, FR, FZ, Wt: Double;
begin
  GaussRule(NG, GT, GW);
  BR := 0;
  BZ := 0;
  for W := 0 to High(Windings) do begin
    HT := 0.5 * (Windings[W].R2 - Windings[W].R1);
    RM := 0.5 * (Windings[W].R2 + Windings[W].R1);
    { panels along the winding about as long as it is thick }
    NPan := Max(1, Ceil(0.5 * (Windings[W].Z2 - Windings[W].Z1) / HT));
    HP := 0.5 * (Windings[W].Z2 - Windings[W].Z1) / NPan;
    for Pn := 0 to NPan - 1 do begin
      ZM := Windings[W].Z1 + (2 * Pn + 1) * HP;
      for I := 0 to NG - 1 do
        for J := 0 to NG - 1 do begin
          LoopField(RM + HT * GT[I], ZM + HP * GT[J], PR, PZ, FR, FZ);
          Wt := Windings[W].J * HT * HP * GW[I] * GW[J];
          BR := BR + Wt * FR;
          BZ := BZ + Wt * FZ;
        end;
    end;
  end;
end;

function TMRIMagnet.ExactMag(PR, PZ: Double): Double;
var
  BR, BZ: Double;
begin
  ExactField(PR, PZ, BR, BZ);
  Result := Hypot(BR, BZ);
end;

function TMRIMagnet.ExactCentre: Double;
var
  W: Integer;

  function G(D, R1, R2: Double): Double;
  begin
    Result := D * Ln((R2 + Hypot(R2, D)) / (R1 + Hypot(R1, D)));
  end;

begin
  Result := 0;
  for W := 0 to High(Windings) do
    Result := Result + 0.5 * Mu0 * Windings[W].J
      * (G(Windings[W].Z2, Windings[W].R1, Windings[W].R2)
        - G(Windings[W].Z1, Windings[W].R1, Windings[W].R2));
end;

function TMRIMagnet.Uniformity(Diameter: Double; Exact: Boolean): Double;
var
  K: Integer;
  A, BR, BZ, Lo, Hi: Double;
begin
  Lo := 1e30;
  Hi := -1e30;
  for K := 0 to 90 do begin
    A := 0.5 * Pi * K / 90;
    if Exact then
      ExactField(0.5 * Diameter * Sin(A), 0.5 * Diameter * Cos(A), BR, BZ)
    else
      FieldAt(0.5 * Diameter * Sin(A), 0.5 * Diameter * Cos(A), BR, BZ);
    Lo := Min(Lo, BZ);
    Hi := Max(Hi, BZ);
  end;
  Result := (Hi - Lo) / FB0 * 1e6;
end;

function TMRIMagnet.Reach(Level, Angle: Double; Exact: Boolean): Double;
var
  A, B, M, C, S, V: Double;
  I: Integer;

  function F(D: Double): Double;
  begin
    if Exact then Result := ExactMag(D * S, D * C)
    else Result := BMag(D * S, D * C);
  end;

begin
  C := Cos(Angle);
  S := Sin(Angle);
  { outwards from the far side until the field first exceeds the level,
    so that it is the outermost crossing that is found }
  B := 0.98 * FOuter;
  if F(B) >= Level then Exit(B);
  A := B;
  repeat
    B := A;
    A := 0.97 * A;
    V := F(A);
  until (V >= Level) or (A < 0.05);
  if V < Level then Exit(0);
  for I := 1 to 60 do begin
    M := 0.5 * (A + B);
    if F(M) >= Level then A := M else B := M;
  end;
  Result := 0.5 * (A + B);
end;

function TMRIMagnet.FloorReach(Level, Depth: Double; Across: Boolean): Double;
var
  A, B, M, V: Double;
  I: Integer;

  function F(D: Double): Double;
  begin
    if Across then Result := BMag(Hypot(D, Depth), 0)
    else Result := BMag(Depth, D);
  end;

begin
  B := 0.9 * FOuter;
  if F(B) >= Level then Exit(B);
  A := B;
  repeat
    B := A;
    A := A - 0.02 * FOuter / 30 * (1 + A);
    V := F(Max(A, 0));
  until (V >= Level) or (A <= 0);
  if V < Level then Exit(0);
  A := Max(A, 0);
  for I := 1 to 60 do begin
    M := 0.5 * (A + B);
    if F(M) >= Level then A := M else B := M;
  end;
  Result := 0.5 * (A + B);
end;

function TMRIMagnet.AmpereTurns(I: Integer): Double;
begin
  Result := Windings[I].J * (Windings[I].R2 - Windings[I].R1)
    * (Windings[I].Z2 - Windings[I].Z1);
end;

function TMRIMagnet.Energy: Double;
const
  NG = 6;
var
  W, Pn, NPan, I, J: Integer;
  GT, GW: TDoubleArray;
  HP, ZM, RM, HT, RR: Double;
begin
  GaussRule(NG, GT, GW);
  Result := 0;
  for W := 0 to High(Windings) do begin
    HT := 0.5 * (Windings[W].R2 - Windings[W].R1);
    RM := 0.5 * (Windings[W].R2 + Windings[W].R1);
    NPan := 4 * Max(1, Ceil(0.5 * (Windings[W].Z2 - Windings[W].Z1) / HT));
    HP := 0.5 * (Windings[W].Z2 - Windings[W].Z1) / NPan;
    for Pn := 0 to NPan - 1 do begin
      ZM := Windings[W].Z1 + (2 * Pn + 1) * HP;
      for I := 0 to NG - 1 do
        for J := 0 to NG - 1 do begin
          RR := RM + HT * GT[I];
          Result := Result + Pi * Windings[W].J * HT * HP * GW[I] * GW[J]
            * RR * RR * UAt(RR, ZM + HP * GT[J]);
        end;
    end;
  end;
end;

end.
