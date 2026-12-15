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

unit urfcoilmodel;

{*******************************************************************************

     A small air-cored coil for VHF (the classic few turns of 20 SWG
     wound on a 4 mm drill, for the 88-108 MHz broadcast band): its
     inductance, resistance, self-capacitance, self-resonant frequency
     and Q, by spectral finite elements (FEM4's TFace_QnV1, PARDISO).

     MODEL. The helix is taken as N coaxial circular turns (rings) of
     round wire, so the problem is axisymmetric in (r, z). At 100 MHz
     the skin depth in copper is 6.6 um against a wire radius of
     0.46 mm, so the current is a sheet on the wire's surface and
     there is no field inside it: the wire is a perfect conductor for
     the field, and its loss follows from the surface current and the
     surface resistance Rs = sqrt(pi f mu0 rho).

     MAGNETIC FIELD. Unknown u = A/r (A the azimuthal vector potential,
     as demos/Helmholtz), div(r^3 grad u) = 0 in the air. The flux
     function psi = r A = r^2 u is constant on each turn (no flux
     enters it): psi = c_k on turn k, the c_k such that every turn
     carries the same current. One solve a turn with psi = 1 on it and
     0 on the others gives
         G[i,j] = integral of grad psi_i . grad psi_j / r
     (from the reactions at the turn's nodes, plus the closed-form
     boundary term 4 integral r^-3 over the wire's section that the
     change of variable psi -> u leaves), the currents are I = G c/mu0,
     and with c = mu0 I G^-1 1 the inductance is
         L = 2 pi mu0 sum(G^-1).
     The surface current density is K = (1/(mu0 r)) dpsi/dn, the loss
     (1/2) Rs integral K^2 dS, which gives the resistance with the
     proximity effect in it; the field inside the skin adds the
     internal inductance R/omega.

     ELECTRIC FIELD. div(r grad phi) = 0 on the same mesh, phi = 1 on
     one turn and 0 on the others: the capacitance matrix (again from
     the reactions). The self-capacitance is the stored energy with
     the turns at the potentials they have at resonance (each turn's
     share of the voltage is its share of the flux, c_k), for the coil
     floating (no net charge) and with one end earthed.

     MESH. Lines r = const and z = const, doubling in size away from
     the coil to an earthed boundary 200 coil sizes away; each wire in
     a box of 4 x Sides elements whose inside is an O-grid of two
     layers of quadrangles out from the wire. The element is straight
     sided, so the wire is a regular polygon of 4 x Sides sides, of
     the circle's area. Lengths are millimetres inside; results SI.

     NOT IN THE MODEL: the helix's pitch (the wire's true length is
     used for the resistance), the leads, the circuit board, the
     dielectric of any former or enamel, radiation (micro-ohms).

*******************************************************************************}

{$mode delphi}{$H+}{$POINTERMATH ON}

interface

uses
  SysUtils, Math, newVM, newVMsparse;

const
  Mu0 = 4e-7 * Pi;
  Eps0 = 8.8541878128e-12;
  CopperRho = 1.724e-8;

type
  TRFCoilParams = record
    InnerDia, WireDia, Pitch: Double;  { mm; pitch is centre to centre }
    Turns: Integer;
    Freq, Resistivity: Double;         { Hz, ohm m }
    Order, Sides: Integer;             { element order; elements a box side }
    EqualArea: Boolean;                { polygon of the circle's area }
    OuterFactor: Double;               { boundary distance / coil size }
  end;

  TRFSeg = record
    R0, Z0, R1, Z1: Single;            { along the field's direction }
    Level: Integer;
  end;
  TRFSegArray = array of TRFSeg;
  TRFMatrix = array of TDoubleArray;
  TQuadVerts = array[0..3] of Integer;

  { TRFCoil }
  TRFCoil = class
  private
    FOrd, FN1, FNE: Integer;
    FXi, FWt, FBary: TDoubleArray;
    FDm: array of TDoubleArray;
    FVR, FVZ: TDoubleArray;
    FQuad: array of TQuadVerts;
    FConn, FSurfElem, FSurfWire, FCondOf, FFree: TIntegerArray;
    FSol: array[0..1] of TRFMatrix;
    FLast, FLast2: Integer;
    FBoxR0, FBoxR1, FBoxZ0, FBoxZ1: TDoubleArray;
    FReact: array[0..1] of TRFMatrix;
    FPolyR: Double;
    procedure BuildMesh;
    procedure SolveKind(Kind: Integer);
    procedure Derive;
    procedure Lagrange(X: Double; var Phi: TDoubleArray);
  public
    Par: TRFCoilParams;
    WireRad, MeanRad, Outer, CoilSize, Length_: Double;   { mm }
    NNodes, NElem, Unknowns, NonZeros: Integer;
    NodeR, NodeZ, U, Psi: TDoubleArray;    { u and r^2 u for mu0 I = 1, mm }
    MeshMs, SolveMs: Double;
    { results, SI }
    Lext, Lint, L, Rac, Rdc, RacAlone, Cfloat, Cearth, Fsrf, FsrfEarth,
      Q, SkinDepth, Rs, WireLen, BCentre, Squares, HelixFactor: Double;
    TurnFlux, TurnSquares, TurnCurrent: TDoubleArray;
    LMat, CMat: TRFMatrix;
    { round each turn, a value a side of the polygon: angle (degrees,
      from the outward direction) and the surface current density over
      the uniform I/(2 pi a) }
    SurfAngle, SurfK: array of TDoubleArray;
    { the electric potential with turn k at 1 V and the others at 0 }
    TurnPhi: TRFMatrix;
    constructor Create(const Params: TRFCoilParams);
    { capacitance to resonate at F, less the coil's own; farads }
    function TuneCap(F: Double): Double;
    function UAt(PR, PZ: Double): Double;
    { the element that holds a point and where in it; False inside a wire }
    function Locate(PR, PZ: Double; out E: Integer; out Xi, Eta: Double): Boolean;
    { a nodal field there }
    function Interp(const Fld: TDoubleArray; PR, PZ: Double): Double;
    { B / (mu0 I) there, 1/mm:  B_z = 2 u + r du/dr,  B_r = -r du/dz }
    function FieldAt(PR, PZ: Double; out BR, BZ: Double): Boolean;
    { pieces of the lines psi = Levels[k] x largest psi within r < RMax,
      |z| < ZMax }
    function FluxLines(RMax, ZMax: Double; const Levels: array of Double): TRFSegArray;
    { the mesh's element edges there, for drawing }
    function MeshEdges(RMax, ZMax: Double): TRFSegArray;
    property Order: Integer read FOrd;
  end;

function DefaultCoil: TRFCoilParams;
function FillLines(A, B, HA, HB, Cap: Double): TDoubleArray;
procedure AppendTo(var Lst: TDoubleArray; const More: TDoubleArray);
procedure Append1(var Lst: TDoubleArray; V: Double);
procedure SortLines(var Lst: TDoubleArray; Tol: Double);
function FindLine(const Lst: TDoubleArray; V, Tol: Double): Integer;
procedure InvertSmall(const M: TRFMatrix; out Inv: TRFMatrix);
{ complete elliptic integrals of modulus squared K2 }
procedure EllipticKE(K2: Double; out KK, EE: Double);
{ mutual inductance of two coaxial circular filaments, radii RA, RB,
  D apart (metres, henries) }
function FilamentMutual(RA, RB, D: Double): Double;
{ the coil's inductance from thin-wire formulas: each turn
  mu0 R (ln(8R/a) - 2), plus the filaments' mutual inductances }
function ThinWireInductance(const P: TRFCoilParams): Double;
{ Wheeler's 1928 formula for a single-layer coil }
function WheelerInductance(const P: TRFCoilParams): Double;

implementation

uses
  hirestimer, CXS.FEMLAP.Face_QnV1;

function DefaultCoil: TRFCoilParams;
begin
  Result.InnerDia := 4.0;
  Result.WireDia := 0.914;
  Result.Pitch := 2 * 0.914;
  Result.Turns := 4;
  Result.Freq := 98e6;
  Result.Resistivity := CopperRho;
  Result.Order := 6;
  Result.Sides := 8;
  Result.EqualArea := True;
  Result.OuterFactor := 200;
end;

procedure EllipticKE(K2: Double; out KK, EE: Double);
var
  A0, B0, C0, T, S, Pw: Double;
  I: Integer;
begin
  A0 := 1;
  B0 := Sqrt(1 - K2);
  C0 := Sqrt(K2);
  S := 0.5 * C0 * C0;
  Pw := 0.5;
  for I := 1 to 40 do begin
    T := 0.5 * (A0 + B0);
    C0 := 0.5 * (A0 - B0);
    B0 := Sqrt(A0 * B0);
    A0 := T;
    Pw := 2 * Pw;
    S := S + Pw * C0 * C0;
    if Abs(C0) < 1e-17 then Break;
  end;
  KK := Pi / (2 * A0);
  EE := KK * (1 - S);
end;

function FilamentMutual(RA, RB, D: Double): Double;
var
  K2, K, KK, EE: Double;
begin
  K2 := 4 * RA * RB / (Sqr(RA + RB) + D * D);
  K := Sqrt(K2);
  EllipticKE(K2, KK, EE);
  Result := Mu0 * Sqrt(RA * RB) * ((2 / K - K) * KK - (2 / K) * EE);
end;

function ThinWireInductance(const P: TRFCoilParams): Double;
var
  I, J: Integer;
  Rm, Aw: Double;
begin
  Aw := 0.5e-3 * P.WireDia;
  Rm := 0.5e-3 * P.InnerDia + Aw;
  Result := P.Turns * Mu0 * Rm * (Ln(8 * Rm / Aw) - 2);
  for I := 0 to P.Turns - 1 do
    for J := 0 to P.Turns - 1 do
      if I <> J then
        Result := Result + FilamentMutual(Rm, Rm, Abs(I - J) * P.Pitch * 1e-3);
end;

function WheelerInductance(const P: TRFCoilParams): Double;
var
  Rin, Lin: Double;
begin
  Rin := (0.5 * P.InnerDia + 0.5 * P.WireDia) / 25.4;
  Lin := P.Turns * P.Pitch / 25.4;
  Result := 1e-6 * Rin * Rin * P.Turns * P.Turns / (9 * Rin + 10 * Lin);
end;

{ lines from A to B: steps of HA from A and of HB from B (0 = none from
  that end), doubling as they go, to Cap at most (0 = no limit), until
  they meet. A and B themselves are not returned. }
function FillLines(A, B, HA, HB, Cap: Double): TDoubleArray;
var
  X, Y, H, K: Double;
  N: Integer;

  procedure Add(V: Double);
  begin
    SetLength(Result, N + 1);
    Result[N] := V;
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

procedure AppendTo(var Lst: TDoubleArray; const More: TDoubleArray);
var
  Q, N0: Integer;
begin
  N0 := Length(Lst);
  SetLength(Lst, N0 + Length(More));
  for Q := 0 to High(More) do Lst[N0 + Q] := More[Q];
end;

procedure Append1(var Lst: TDoubleArray; V: Double);
begin
  SetLength(Lst, Length(Lst) + 1);
  Lst[High(Lst)] := V;
end;

procedure SortLines(var Lst: TDoubleArray; Tol: Double);
var
  Q, K, N: Integer;
  V: Double;
begin
  for Q := 1 to High(Lst) do begin
    V := Lst[Q];
    K := Q - 1;
    while (K >= 0) and (Lst[K] > V) do begin
      Lst[K + 1] := Lst[K];
      Dec(K);
    end;
    Lst[K + 1] := V;
  end;
  N := 1;
  for Q := 1 to High(Lst) do
    if Lst[Q] - Lst[N - 1] > Tol then begin
      Lst[N] := Lst[Q];
      Inc(N);
    end;
  SetLength(Lst, N);
end;

function FindLine(const Lst: TDoubleArray; V, Tol: Double): Integer;
var
  Q: Integer;
begin
  Result := -1;
  for Q := 0 to High(Lst) do
    if Abs(Lst[Q] - V) <= Tol then Exit(Q);
  raise Exception.Create('rf coil mesh: a line is missing');
end;

type
  TEdgeKey = record
    Key: Int64;
    Idx: Integer;
  end;
  TEdgeKeys = array of TEdgeKey;

procedure SortKeys(var Ks: TEdgeKeys; Lo, Hi: Integer);
var
  I, J: Integer;
  Pv: Int64;
  T: TEdgeKey;
begin
  while Lo < Hi do begin
    I := Lo;
    J := Hi;
    Pv := Ks[(Lo + Hi) div 2].Key;
    repeat
      while Ks[I].Key < Pv do Inc(I);
      while Ks[J].Key > Pv do Dec(J);
      if I <= J then begin
        T := Ks[I];  Ks[I] := Ks[J];  Ks[J] := T;
        Inc(I);
        Dec(J);
      end;
    until I > J;
    if J - Lo < Hi - I then begin
      SortKeys(Ks, Lo, J);
      Lo := I;
    end
    else begin
      SortKeys(Ks, I, Hi);
      Hi := J;
    end;
  end;
end;

procedure InvertSmall(const M: TRFMatrix; out Inv: TRFMatrix);
var
  N, I, J, K, Pv: Integer;
  W: TRFMatrix;
  T, F: Double;
  Row: TDoubleArray;
begin
  N := Length(M);
  SetLength(W, N);
  for I := 0 to N - 1 do begin
    SetLength(W[I], 2 * N);
    for J := 0 to N - 1 do W[I][J] := M[I][J];
    for J := 0 to N - 1 do W[I][N + J] := Ord(I = J);
  end;
  for K := 0 to N - 1 do begin
    Pv := K;
    for I := K + 1 to N - 1 do
      if Abs(W[I][K]) > Abs(W[Pv][K]) then Pv := I;
    Row := W[K];  W[K] := W[Pv];  W[Pv] := Row;
    T := 1 / W[K][K];
    for J := 0 to 2 * N - 1 do W[K][J] := W[K][J] * T;
    for I := 0 to N - 1 do
      if I <> K then begin
        F := W[I][K];
        if F <> 0 then
          for J := 0 to 2 * N - 1 do W[I][J] := W[I][J] - F * W[K][J];
      end;
  end;
  SetLength(Inv, N);
  for I := 0 to N - 1 do begin
    SetLength(Inv[I], N);
    for J := 0 to N - 1 do Inv[I][J] := W[I][N + J];
  end;
end;

{ TRFCoil }

constructor TRFCoil.Create(const Params: TRFCoilParams);
var
  T0: Double;
begin
  inherited Create;
  Par := Params;
  if Par.OuterFactor <= 0 then Par.OuterFactor := 200;
  if Par.Resistivity <= 0 then Par.Resistivity := CopperRho;
  if Par.Pitch < 1.05 * Par.WireDia then
    raise Exception.Create('The turns must be at least 0.05 wire diameters apart');
  FOrd := Par.Order;
  FN1 := FOrd + 1;
  FNE := FN1 * FN1;
  T0 := HighResTimer.MilliSeconds;
  BuildMesh;
  MeshMs := HighResTimer.MilliSeconds - T0;
  T0 := HighResTimer.MilliSeconds;
  SolveKind(0);
  SolveKind(1);
  SolveMs := HighResTimer.MilliSeconds - T0;
  Derive;
end;

procedure TRFCoil.Lagrange(X: Double; var Phi: TDoubleArray);
var
  I, Hit: Integer;
  S, D: Double;
begin
  Hit := -1;
  for I := 0 to FOrd do
    if Abs(X - FXi[I]) < 1e-13 then Hit := I;
  if Hit >= 0 then begin
    for I := 0 to FOrd do Phi[I] := 0;
    Phi[Hit] := 1;
    Exit;
  end;
  S := 0;
  for I := 0 to FOrd do begin
    D := FBary[I] / (X - FXi[I]);
    Phi[I] := D;
    S := S + D;
  end;
  for I := 0 to FOrd do Phi[I] := Phi[I] / S;
end;

procedure TRFCoil.BuildMesh;
const
  NLay = 2;
  Frac: array[0..NLay] of Double = (0, 0.4, 1);
var
  Elem: TFace_QnV1;
  M, NT, K, Q, S, Lay, I, J, E, NRL, NZL, IB, NG, NV, NQ, NS4, Le, V1, V2,
    NEdges, Nd, LA, Pm1, NSurf, T: Integer;
  HR, HZ, SR, SZ, Tol, ZC, Gap, Phi, CR, CZ, PR, PZ, S0: Double;
  Tn, RL, ZL: TDoubleArray;
  JB, VNode, EdgeOf, EBase: TIntegerArray;
  Keys: TEdgeKeys;
  InBox: Boolean;
  N0, N1, N2, N3: Double;

  function GridId(IR, JZ: Integer): Integer;
  begin
    Result := JZ * NRL + IR;
  end;

  function Perim(Kw, Sx: Integer): Integer;
  var
    Sd, Qx: Integer;
  begin
    Sd := Sx div M;
    Qx := Sx mod M;
    case Sd of
      0: Result := GridId(IB + Qx, JB[Kw]);
      1: Result := GridId(IB + M, JB[Kw] + Qx);
      2: Result := GridId(IB + M - Qx, JB[Kw] + M);
    else
      Result := GridId(IB, JB[Kw] + M - Qx);
    end;
  end;

  function RingV(Kw, Ly, Sx: Integer): Integer;
  begin
    Sx := Sx mod NS4;
    if Ly = NLay then Result := Perim(Kw, Sx)
    else Result := NG + (Kw * NLay + Ly) * NS4 + Sx;
  end;

  procedure AddQuad(A0, A1, A2, A3: Integer);
  begin
    if NQ = Length(FQuad) then SetLength(FQuad, 2 * NQ + 64);
    FQuad[NQ][0] := A0;  FQuad[NQ][1] := A1;
    FQuad[NQ][2] := A2;  FQuad[NQ][3] := A3;
    Inc(NQ);
  end;

  function EdgeNodeId(Ex, Lx, Tpos, Va, Vb: Integer): Integer;
  { node Tpos (1..P-1) along local edge Lx, which runs from Va to Vb }
  begin
    if Va < Vb then Result := EBase[EdgeOf[Ex * 4 + Lx]] + Tpos - 1
    else Result := EBase[EdgeOf[Ex * 4 + Lx]] + FOrd - 1 - Tpos;
  end;

begin
  M := Par.Sides;
  NT := Par.Turns;
  NS4 := 4 * M;
  WireRad := 0.5 * Par.WireDia;
  MeanRad := 0.5 * Par.InnerDia + WireRad;
  Length_ := NT * Par.Pitch;
  CoilSize := Max(MeanRad + WireRad, 0.5 * Length_);
  Outer := Par.OuterFactor * CoilSize;
  Tol := 1e-9 * CoilSize;
  if Par.EqualArea then
    FPolyR := WireRad * Sqrt((2 * Pi / NS4) / Sin(2 * Pi / NS4))
  else
    FPolyR := WireRad;
  HR := Min(1.8 * WireRad, 0.5 * (MeanRad + WireRad));
  HZ := Min(1.8 * WireRad, 0.5 * Par.Pitch);
  SetLength(Tn, M + 1);
  for Q := 0 to M do Tn[Q] := Tan(-0.25 * Pi + 0.5 * Pi * Q / M);
  Tn[0] := -1;
  Tn[M] := 1;
  SR := HR * (Tn[1] - Tn[0]);
  SZ := HZ * (Tn[1] - Tn[0]);

  { lines along r }
  SetLength(RL, 0);
  Append1(RL, 0);
  AppendTo(RL, FillLines(0, MeanRad - HR, 0, SR, Max(SR, 0.5 * MeanRad)));
  for Q := 0 to M do Append1(RL, MeanRad + HR * Tn[Q]);
  AppendTo(RL, FillLines(MeanRad + HR, Outer, SR, 0, 0));
  Append1(RL, Outer);
  SortLines(RL, Tol);
  { and along z }
  SetLength(ZL, 0);
  Append1(ZL, -Outer);
  Append1(ZL, Outer);
  for K := 0 to NT - 1 do begin
    ZC := (K - 0.5 * (NT - 1)) * Par.Pitch;
    for Q := 0 to M do Append1(ZL, ZC + HZ * Tn[Q]);
    if K < NT - 1 then begin
      Gap := Par.Pitch - 2 * HZ;
      if Gap > 10 * Tol then
        AppendTo(ZL, FillLines(ZC + HZ, ZC + HZ + Gap, SZ, SZ, 0));
    end;
  end;
  ZC := 0.5 * (NT - 1) * Par.Pitch + HZ;
  AppendTo(ZL, FillLines(ZC, Outer, SZ, 0, 0));
  Tn := FillLines(ZC, Outer, SZ, 0, 0);
  for Q := 0 to High(Tn) do Append1(ZL, -Tn[Q]);
  SortLines(ZL, Tol);
  SetLength(Tn, M + 1);
  for Q := 0 to M do Tn[Q] := Tan(-0.25 * Pi + 0.5 * Pi * Q / M);
  Tn[0] := -1;
  Tn[M] := 1;

  NRL := Length(RL);
  NZL := Length(ZL);
  IB := FindLine(RL, MeanRad - HR, 10 * Tol);
  if Abs(RL[IB + M] - (MeanRad + HR)) > 10 * Tol then
    raise Exception.Create('rf coil mesh: the lines across a wire are wrong');
  SetLength(JB, NT);
  for K := 0 to NT - 1 do begin
    ZC := (K - 0.5 * (NT - 1)) * Par.Pitch;
    JB[K] := FindLine(ZL, ZC - HZ, 10 * Tol);
    if Abs(ZL[JB[K] + M] - (ZC + HZ)) > 10 * Tol then
      raise Exception.Create('rf coil mesh: the lines along a wire are wrong');
  end;

  { vertices: the grid's, then the rings round each wire }
  NG := NRL * NZL;
  NV := NG + NT * NLay * NS4;
  SetLength(FVR, NV);
  SetLength(FVZ, NV);
  for J := 0 to NZL - 1 do
    for I := 0 to NRL - 1 do begin
      FVR[GridId(I, J)] := RL[I];
      FVZ[GridId(I, J)] := ZL[J];
    end;
  for K := 0 to NT - 1 do begin
    ZC := (K - 0.5 * (NT - 1)) * Par.Pitch;
    for S := 0 to NS4 - 1 do begin
      Phi := -0.75 * Pi + 0.5 * Pi * S / M;
      CR := MeanRad + FPolyR * Cos(Phi);
      CZ := ZC + FPolyR * Sin(Phi);
      PR := FVR[Perim(K, S)];
      PZ := FVZ[Perim(K, S)];
      for Lay := 0 to NLay - 1 do begin
        FVR[RingV(K, Lay, S)] := CR + Frac[Lay] * (PR - CR);
        FVZ[RingV(K, Lay, S)] := CZ + Frac[Lay] * (PZ - CZ);
      end;
    end;
  end;

  { quadrangles: the rings first (the wire's own layer first of all) }
  NQ := 0;
  SetLength(FQuad, 0);
  NSurf := NT * NS4;
  SetLength(FSurfElem, NSurf);
  SetLength(FSurfWire, NSurf);
  for K := 0 to NT - 1 do
    for S := 0 to NS4 - 1 do begin
      FSurfElem[K * NS4 + S] := NQ;
      FSurfWire[K * NS4 + S] := K;
      AddQuad(RingV(K, 0, S + 1), RingV(K, 0, S), RingV(K, 1, S), RingV(K, 1, S + 1));
    end;
  for K := 0 to NT - 1 do
    for Lay := 1 to NLay - 1 do
      for S := 0 to NS4 - 1 do
        AddQuad(RingV(K, Lay, S + 1), RingV(K, Lay, S), RingV(K, Lay + 1, S),
          RingV(K, Lay + 1, S + 1));
  for J := 0 to NZL - 2 do
    for I := 0 to NRL - 2 do begin
      InBox := False;
      if (I >= IB) and (I < IB + M) then
        for K := 0 to NT - 1 do
          if (J >= JB[K]) and (J < JB[K] + M) then InBox := True;
      if not InBox then
        AddQuad(GridId(I, J), GridId(I + 1, J), GridId(I + 1, J + 1), GridId(I, J + 1));
    end;
  SetLength(FQuad, NQ);
  NElem := NQ;

  { nodes: corners, then edges, then insides }
  Pm1 := FOrd - 1;
  SetLength(VNode, NV);
  for I := 0 to NV - 1 do VNode[I] := -1;
  Nd := 0;
  for E := 0 to NQ - 1 do
    for Le := 0 to 3 do
      if VNode[FQuad[E][Le]] < 0 then begin
        VNode[FQuad[E][Le]] := Nd;
        Inc(Nd);
      end;
  SetLength(Keys, 4 * NQ);
  for E := 0 to NQ - 1 do
    for Le := 0 to 3 do begin
      V1 := FQuad[E][Le];
      V2 := FQuad[E][(Le + 1) mod 4];
      Keys[E * 4 + Le].Key := Int64(Min(V1, V2)) * NV + Max(V1, V2);
      Keys[E * 4 + Le].Idx := E * 4 + Le;
    end;
  SortKeys(Keys, 0, High(Keys));
  SetLength(EdgeOf, 4 * NQ);
  NEdges := 0;
  for I := 0 to High(Keys) do begin
    if (I = 0) or (Keys[I].Key <> Keys[I - 1].Key) then Inc(NEdges);
    EdgeOf[Keys[I].Idx] := NEdges - 1;
  end;
  SetLength(EBase, NEdges);
  for I := 0 to NEdges - 1 do EBase[I] := Nd + I * Pm1;
  Nd := Nd + NEdges * Pm1;
  NNodes := Nd + NQ * Pm1 * Pm1;

  Elem := TFace_QnV1.CreateOrder(FOrd);
  try
    SetLength(FXi, FN1);
    SetLength(FWt, FN1);
    SetLength(FBary, FN1);
    SetLength(FDm, FN1);
    for I := 0 to FOrd do begin
      FXi[I] := Elem.Xi[I];
      FWt[I] := Elem.Weight[I];
      SetLength(FDm[I], FN1);
      for J := 0 to FOrd do FDm[I][J] := Elem.Deriv[I, J];
    end;
  finally
    Elem.Free;
  end;
  for I := 0 to FOrd do begin
    S0 := 1;
    for J := 0 to FOrd do
      if J <> I then S0 := S0 * (FXi[I] - FXi[J]);
    FBary[I] := 1 / S0;
  end;

  SetLength(FConn, NQ * FNE);
  SetLength(NodeR, NNodes);
  SetLength(NodeZ, NNodes);
  for E := 0 to NQ - 1 do begin
    for J := 0 to FOrd do
      for I := 0 to FOrd do begin
        LA := J * FN1 + I;
        if (I = 0) and (J = 0) then T := VNode[FQuad[E][0]]
        else if (I = FOrd) and (J = 0) then T := VNode[FQuad[E][1]]
        else if (I = FOrd) and (J = FOrd) then T := VNode[FQuad[E][2]]
        else if (I = 0) and (J = FOrd) then T := VNode[FQuad[E][3]]
        else if J = 0 then T := EdgeNodeId(E, 0, I, FQuad[E][0], FQuad[E][1])
        else if I = FOrd then T := EdgeNodeId(E, 1, J, FQuad[E][1], FQuad[E][2])
        else if J = FOrd then T := EdgeNodeId(E, 2, I, FQuad[E][3], FQuad[E][2])
        else if I = 0 then T := EdgeNodeId(E, 3, J, FQuad[E][0], FQuad[E][3])
        else T := Nd + E * Pm1 * Pm1 + (J - 1) * Pm1 + I - 1;
        FConn[E * FNE + LA] := T;
        N0 := 0.25 * (1 - FXi[I]) * (1 - FXi[J]);
        N1 := 0.25 * (1 + FXi[I]) * (1 - FXi[J]);
        N2 := 0.25 * (1 + FXi[I]) * (1 + FXi[J]);
        N3 := 0.25 * (1 - FXi[I]) * (1 + FXi[J]);
        NodeR[T] := N0 * FVR[FQuad[E][0]] + N1 * FVR[FQuad[E][1]]
          + N2 * FVR[FQuad[E][2]] + N3 * FVR[FQuad[E][3]];
        NodeZ[T] := N0 * FVZ[FQuad[E][0]] + N1 * FVZ[FQuad[E][1]]
          + N2 * FVZ[FQuad[E][2]] + N3 * FVZ[FQuad[E][3]];
      end;
  end;

  { which nodes are held: -2 the outer boundary, k >= 0 turn k }
  SetLength(FCondOf, NNodes);
  SetLength(FFree, NNodes);
  for I := 0 to NNodes - 1 do begin
    if NodeR[I] < Tol then NodeR[I] := 0;
    if (NodeR[I] >= Outer - Tol) or (Abs(NodeZ[I]) >= Outer - Tol) then FCondOf[I] := -2
    else FCondOf[I] := -1;
  end;
  for S := 0 to NSurf - 1 do
    for I := 0 to FOrd do FCondOf[FConn[FSurfElem[S] * FNE + I]] := FSurfWire[S];
  Unknowns := 0;
  for I := 0 to NNodes - 1 do
    if FCondOf[I] = -1 then begin
      FFree[I] := Unknowns;
      Inc(Unknowns);
    end
    else FFree[I] := -1;
  SetLength(FBoxR0, NQ);
  SetLength(FBoxR1, NQ);
  SetLength(FBoxZ0, NQ);
  SetLength(FBoxZ1, NQ);
  for E := 0 to NQ - 1 do begin
    FBoxR0[E] := 1e300;  FBoxR1[E] := -1e300;
    FBoxZ0[E] := 1e300;  FBoxZ1[E] := -1e300;
    for Le := 0 to 3 do begin
      FBoxR0[E] := Min(FBoxR0[E], FVR[FQuad[E][Le]]);
      FBoxR1[E] := Max(FBoxR1[E], FVR[FQuad[E][Le]]);
      FBoxZ0[E] := Min(FBoxZ0[E], FVZ[FQuad[E][Le]]);
      FBoxZ1[E] := Max(FBoxZ1[E], FVZ[FQuad[E][Le]]);
    end;
  end;
  FLast := 0;
  FLast2 := 0;
end;

{ Kind 0: the magnetic problem, weight r^3, u = 1/r^2 on a turn.
  Kind 1: the electric one, weight r, phi = 1 on a turn. }
procedure TRFCoil.SolveKind(Kind: Integer);
var
  Elem: TFace_QnV1;
  E, A, B, K, NT, Cnt, GA, GB, S, I, J, Cap: Integer;
  RR, V, Acc: Double;
  Cond, Wgt, Val: TDoubleArray;
  RowI, ColI: TIntegerArray;
  Rhs: array of TDoubleArray;
  SurfRows: array of TDoubleArray;
  SurfOf: TIntegerArray;
  Ke, Bv, Xv: TVMobj;
  PK, PX: PDouble;
  Kg: TVMSparseMtx;
  Fac: TPardisoFactor;
begin
  NT := Par.Turns;
  SetLength(Cond, FNE);
  SetLength(Wgt, NNodes);
  for I := 0 to NNodes - 1 do
    if (Kind = 0) and (FCondOf[I] >= 0) then Wgt[I] := 1 / Sqr(NodeR[I])
    else Wgt[I] := 1;
  SetLength(Rhs, NT);
  for K := 0 to NT - 1 do SetLength(Rhs[K], Unknowns);
  SetLength(SurfOf, NElem);
  for E := 0 to NElem - 1 do SurfOf[E] := -1;
  for S := 0 to High(FSurfElem) do SurfOf[FSurfElem[S]] := S;
  SetLength(SurfRows, Length(FSurfElem));
  Cap := NElem * FNE * (2 * FOrd + 2);
  SetLength(RowI, Cap);
  SetLength(ColI, Cap);
  SetLength(Val, Cap);
  Cnt := 0;
  Elem := TFace_QnV1.CreateOrder(FOrd);
  try
    for E := 0 to NElem - 1 do begin
      Elem.SetCorners(FVR[FQuad[E][0]], FVZ[FQuad[E][0]], FVR[FQuad[E][1]],
        FVZ[FQuad[E][1]], FVR[FQuad[E][2]], FVZ[FQuad[E][2]], FVR[FQuad[E][3]],
        FVZ[FQuad[E][3]]);
      for A := 0 to FNE - 1 do begin
        RR := NodeR[FConn[E * FNE + A]];
        Elem.NodeId[A] := FConn[E * FNE + A];
        if Kind = 0 then Cond[A] := RR * RR * RR else Cond[A] := RR;
      end;
      Elem.SetNodeConductivity(Cond);
      Elem.Calc;
      Ke := Elem.K;
      PK := Ke.DataPtr;
      if SurfOf[E] >= 0 then begin
        SetLength(SurfRows[SurfOf[E]], FN1 * FNE);
        Move(PK^, SurfRows[SurfOf[E]][0], FN1 * FNE * SizeOf(Double));
      end;
      if Cnt + FNE * FNE > Length(Val) then begin
        SetLength(RowI, 2 * Length(Val) + FNE * FNE);
        SetLength(ColI, Length(RowI));
        SetLength(Val, Length(RowI));
      end;
      for A := 0 to FNE - 1 do begin
        GA := FConn[E * FNE + A];
        if FCondOf[GA] <> -1 then Continue;
        for B := 0 to FNE - 1 do begin
          V := PK[A * FNE + B];
          if V = 0 then Continue;
          GB := FConn[E * FNE + B];
          K := FCondOf[GB];
          if K = -1 then begin
            RowI[Cnt] := FFree[GA];
            ColI[Cnt] := FFree[GB];
            Val[Cnt] := V;
            Inc(Cnt);
          end
          else if K >= 0 then
            Rhs[K][FFree[GA]] := Rhs[K][FFree[GA]] - V * Wgt[GB];
        end;
      end;
    end;
  finally
    Elem.Free;
  end;
  SetLength(RowI, Cnt);
  SetLength(ColI, Cnt);
  SetLength(Val, Cnt);
  Kg := TripletsToSparse(Unknowns, Unknowns, RowI, ColI, Val);
  NonZeros := Kg.NonZeros;
  SetLength(RowI, 0);
  SetLength(ColI, 0);
  SetLength(Val, 0);

  SetLength(FSol[Kind], NT);
  Fac := TPardisoFactor.Create(Kg, 2);
  try
    Bv := TVMobj.Create(Unknowns, 1);
    for K := 0 to NT - 1 do begin
      Move(Rhs[K][0], Bv.DataPtr^, Unknowns * SizeOf(Double));
      Xv := Fac.Solve(Bv);
      PX := Xv.DataPtr;
      SetLength(FSol[Kind][K], NNodes);
      for I := 0 to NNodes - 1 do
        if FCondOf[I] = -1 then FSol[Kind][K][I] := PX[FFree[I]]
        else if FCondOf[I] = K then FSol[Kind][K][I] := Wgt[I]
        else FSol[Kind][K][I] := 0;
    end;
  finally
    Fac.Free;
  end;

  { reactions: FReact[i][j] = a(u_j, u_i's boundary values) }
  SetLength(FReact[Kind], NT);
  for I := 0 to NT - 1 do begin
    SetLength(FReact[Kind][I], NT);
    for J := 0 to NT - 1 do FReact[Kind][I][J] := 0;
  end;
  for S := 0 to High(FSurfElem) do begin
    E := FSurfElem[S];
    I := FSurfWire[S];
    for J := 0 to NT - 1 do begin
      Acc := 0;
      for A := 0 to FOrd do begin
        V := 0;
        for B := 0 to FNE - 1 do
          V := V + SurfRows[S][A * FNE + B] * FSol[Kind][J][FConn[E * FNE + B]];
        Acc := Acc + Wgt[FConn[E * FNE + A]] * V;
      end;
      FReact[Kind][I][J] := FReact[Kind][I][J] + Acc;
    end;
  end;
end;

procedure TRFCoil.Derive;
var
  NT, NS4, I, J, K, S, E, A, Qi, Nd, Cnt: Integer;
  G, GInv: TRFMatrix;
  CS, Omega, R1, R2, Z1, Z2, ZC, PsiXi, PsiEta, RXi, ZXi, REta, ZEta, Det,
    PR, PZ, TLen, Kn, Xi, SumK2, SumK, Off, S1, S2, Tot, RingLen: Double;
  PsiE, Volt: TDoubleArray;
begin
  NT := Par.Turns;
  NS4 := 4 * Par.Sides;
  { G = reactions + the boundary term on each turn's own surface }
  SetLength(G, NT);
  for I := 0 to NT - 1 do begin
    SetLength(G[I], NT);
    for J := 0 to NT - 1 do G[I][J] := 0.5 * (FReact[0][I][J] + FReact[0][J][I]);
    ZC := (I - 0.5 * (NT - 1)) * Par.Pitch;
    for S := 0 to NS4 - 1 do begin
      R1 := MeanRad + FPolyR * Cos(-0.75 * Pi + 2 * Pi * S / NS4);
      Z1 := ZC + FPolyR * Sin(-0.75 * Pi + 2 * Pi * S / NS4);
      R2 := MeanRad + FPolyR * Cos(-0.75 * Pi + 2 * Pi * (S + 1) / NS4);
      Z2 := ZC + FPolyR * Sin(-0.75 * Pi + 2 * Pi * (S + 1) / NS4);
      G[I][I] := G[I][I] - 2 * (Z2 - Z1) / (R1 * R2);
    end;
  end;
  InvertSmall(G, GInv);
  SetLength(TurnFlux, NT);
  SetLength(LMat, NT);
  CS := 0;
  for I := 0 to NT - 1 do begin
    TurnFlux[I] := 0;
    SetLength(LMat[I], NT);
    for J := 0 to NT - 1 do begin
      TurnFlux[I] := TurnFlux[I] + GInv[I][J];
      LMat[I][J] := 2 * Pi * Mu0 * GInv[I][J] * 1e-3;
    end;
    CS := CS + TurnFlux[I];
  end;
  Lext := 2 * Pi * Mu0 * CS * 1e-3;

  { the field with the same current in every turn }
  SetLength(U, NNodes);
  SetLength(Psi, NNodes);
  for Nd := 0 to NNodes - 1 do begin
    U[Nd] := 0;
    for K := 0 to NT - 1 do U[Nd] := U[Nd] + TurnFlux[K] * FSol[0][K][Nd];
    Psi[Nd] := Sqr(NodeR[Nd]) * U[Nd];
  end;
  for Nd := 0 to NNodes - 1 do
    if FCondOf[Nd] >= 0 then Psi[Nd] := TurnFlux[FCondOf[Nd]];

  { surface current and loss }
  SetLength(PsiE, FNE);
  SetLength(TurnSquares, NT);
  SetLength(TurnCurrent, NT);
  SetLength(SurfAngle, NT);
  SetLength(SurfK, NT);
  for K := 0 to NT - 1 do begin
    TurnSquares[K] := 0;
    TurnCurrent[K] := 0;
    SetLength(SurfAngle[K], NS4);
    SetLength(SurfK[K], NS4);
  end;
  for S := 0 to High(FSurfElem) do begin
    E := FSurfElem[S];
    K := FSurfWire[S];
    ZC := (K - 0.5 * (NT - 1)) * Par.Pitch;
    for A := 0 to FNE - 1 do PsiE[A] := Psi[FConn[E * FNE + A]];
    RXi := 0.5 * (FVR[FQuad[E][1]] - FVR[FQuad[E][0]]);
    ZXi := 0.5 * (FVZ[FQuad[E][1]] - FVZ[FQuad[E][0]]);
    TLen := Hypot(RXi, ZXi);
    SumK2 := 0;
    SumK := 0;
    for I := 0 to FOrd do begin
      Xi := FXi[I];
      REta := 0.25 * ((1 - Xi) * (FVR[FQuad[E][3]] - FVR[FQuad[E][0]])
        + (1 + Xi) * (FVR[FQuad[E][2]] - FVR[FQuad[E][1]]));
      ZEta := 0.25 * ((1 - Xi) * (FVZ[FQuad[E][3]] - FVZ[FQuad[E][0]])
        + (1 + Xi) * (FVZ[FQuad[E][2]] - FVZ[FQuad[E][1]]));
      PsiXi := 0;
      PsiEta := 0;
      for Qi := 0 to FOrd do begin
        PsiXi := PsiXi + FDm[I][Qi] * PsiE[Qi];
        PsiEta := PsiEta + FDm[0][Qi] * PsiE[Qi * FN1 + I];
      end;
      Det := RXi * ZEta - REta * ZXi;
      PR := (ZEta * PsiXi - ZXi * PsiEta) / Det;
      PZ := (-REta * PsiXi + RXi * PsiEta) / Det;
      Nd := FConn[E * FNE + I];
      { K/I = -(1/r) dpsi/dn, n out of the wire }
      Kn := -(PR * (-ZXi) + PZ * RXi) / TLen / NodeR[Nd];
      SumK2 := SumK2 + FWt[I] * Kn * Kn * 2 * Pi * NodeR[Nd] * TLen;
      SumK := SumK + FWt[I] * Kn * TLen;
    end;
    { the mean over this side of the polygon (at its corners the density
      has a weak singularity that a round wire has not) }
    Cnt := S mod NS4;
    SurfAngle[K][Cnt] := RadToDeg(ArcTan2(
      0.5 * (FVZ[FQuad[E][0]] + FVZ[FQuad[E][1]]) - ZC,
      0.5 * (FVR[FQuad[E][0]] + FVR[FQuad[E][1]]) - MeanRad));
    SurfK[K][Cnt] := SumK / (2 * TLen) * 2 * Pi * WireRad;
    TurnSquares[K] := TurnSquares[K] + SumK2;
    TurnCurrent[K] := TurnCurrent[K] + SumK;
  end;
  Squares := 0;
  for K := 0 to NT - 1 do Squares := Squares + TurnSquares[K];

  Omega := 2 * Pi * Par.Freq;
  Rs := Sqrt(Pi * Par.Freq * Mu0 * Par.Resistivity);
  SkinDepth := Sqrt(Par.Resistivity / (Pi * Par.Freq * Mu0));
  RingLen := 2 * Pi * MeanRad;
  HelixFactor := Sqrt(1 + Sqr(Par.Pitch / RingLen));
  WireLen := NT * RingLen * HelixFactor * 1e-3;
  Rac := Rs * Squares * HelixFactor;
  RacAlone := Rs * WireLen / (2 * Pi * WireRad * 1e-3);
  Rdc := Par.Resistivity * WireLen / (Pi * Sqr(WireRad * 1e-3));
  Lint := Rac / Omega;
  L := Lext + Lint;
  Q := Omega * L / Rac;
  BCentre := Mu0 * 2 * UAt(0, 0) * 1e3;

  { capacitance }
  SetLength(CMat, NT);
  for I := 0 to NT - 1 do begin
    SetLength(CMat[I], NT);
    for J := 0 to NT - 1 do
      CMat[I][J] := 2 * Pi * Eps0 * 1e-3 * 0.5 * (FReact[1][I][J] + FReact[1][J][I]);
  end;
  SetLength(Volt, NT);
  Tot := 0;
  for K := 0 to NT - 1 do begin
    Volt[K] := (Tot + 0.5 * TurnFlux[K]) / CS;
    Tot := Tot + TurnFlux[K];
  end;
  S1 := 0;
  S2 := 0;
  Cearth := 0;
  for I := 0 to NT - 1 do
    for J := 0 to NT - 1 do begin
      Cearth := Cearth + Volt[I] * CMat[I][J] * Volt[J];
      S1 := S1 + CMat[I][J] * Volt[J];
      S2 := S2 + CMat[I][J];
    end;
  Off := S1 / S2;
  Cfloat := 0;
  for I := 0 to NT - 1 do
    for J := 0 to NT - 1 do
      Cfloat := Cfloat + (Volt[I] - Off) * CMat[I][J] * (Volt[J] - Off);
  { one turn is at one potential here: its capacitance across the gap
    between its ends is not in an axisymmetric model }
  if NT < 2 then begin
    Cfloat := 0;
    Cearth := 0;
    Fsrf := 0;
    FsrfEarth := 0;
  end
  else begin
    Fsrf := 1 / (2 * Pi * Sqrt(L * Cfloat));
    FsrfEarth := 1 / (2 * Pi * Sqrt(L * Cearth));
  end;
  { the magnetic solutions one turn at a time are no longer needed }
  SetLength(FSol[0], 0);
  TurnPhi := FSol[1];
end;

function TRFCoil.TuneCap(F: Double): Double;
begin
  Result := 1 / (Sqr(2 * Pi * F) * L) - Cfloat;
end;

function TRFCoil.Locate(PR, PZ: Double; out E: Integer; out Xi, Eta: Double): Boolean;
var
  Tol: Double;
  K: Integer;

  function TryElem(Q: Integer): Boolean;
  var
    X, Y: array[0..3] of Double;
    C, It: Integer;
    FX, FY, XXi, XEta, YXi, YEta, Det, DXi, DEta: Double;
  begin
    Result := False;
    if (PR < FBoxR0[Q] - Tol) or (PR > FBoxR1[Q] + Tol) or (PZ < FBoxZ0[Q] - Tol)
      or (PZ > FBoxZ1[Q] + Tol) then Exit;
    for C := 0 to 3 do begin
      X[C] := FVR[FQuad[Q][C]];
      Y[C] := FVZ[FQuad[Q][C]];
    end;
    Xi := 0;
    Eta := 0;
    for It := 1 to 30 do begin
      FX := 0.25 * ((1 - Xi) * (1 - Eta) * X[0] + (1 + Xi) * (1 - Eta) * X[1]
        + (1 + Xi) * (1 + Eta) * X[2] + (1 - Xi) * (1 + Eta) * X[3]) - PR;
      FY := 0.25 * ((1 - Xi) * (1 - Eta) * Y[0] + (1 + Xi) * (1 - Eta) * Y[1]
        + (1 + Xi) * (1 + Eta) * Y[2] + (1 - Xi) * (1 + Eta) * Y[3]) - PZ;
      XXi := 0.25 * ((1 - Eta) * (X[1] - X[0]) + (1 + Eta) * (X[2] - X[3]));
      YXi := 0.25 * ((1 - Eta) * (Y[1] - Y[0]) + (1 + Eta) * (Y[2] - Y[3]));
      XEta := 0.25 * ((1 - Xi) * (X[3] - X[0]) + (1 + Xi) * (X[2] - X[1]));
      YEta := 0.25 * ((1 - Xi) * (Y[3] - Y[0]) + (1 + Xi) * (Y[2] - Y[1]));
      Det := XXi * YEta - XEta * YXi;
      DXi := (YEta * FX - XEta * FY) / Det;
      DEta := (-YXi * FX + XXi * FY) / Det;
      Xi := Xi - DXi;
      Eta := Eta - DEta;
      if Abs(DXi) + Abs(DEta) < 1e-13 then Break;
      if (Abs(Xi) > 5) or (Abs(Eta) > 5) then Exit;
    end;
    if (Abs(Xi) > 1 + 1e-7) or (Abs(Eta) > 1 + 1e-7) then Exit;
    Xi := EnsureRange(Xi, -1, 1);
    Eta := EnsureRange(Eta, -1, 1);
    E := Q;
    Result := True;
  end;

begin
  PR := Abs(PR);
  Tol := 1e-9 * CoilSize;
  E := -1;
  Xi := 0;
  Eta := 0;
  if TryElem(FLast) then Exit(True);
  if TryElem(FLast2) then begin
    K := FLast;  FLast := FLast2;  FLast2 := K;
    Exit(True);
  end;
  for K := 0 to NElem - 1 do
    if TryElem(K) then begin
      FLast2 := FLast;
      FLast := K;
      Exit(True);
    end;
  Result := False;
end;

function TRFCoil.Interp(const Fld: TDoubleArray; PR, PZ: Double): Double;
var
  E, I, J: Integer;
  Xi, Eta, S: Double;
  PhiA, PhiB: TDoubleArray;
begin
  Result := 0;
  if not Locate(PR, PZ, E, Xi, Eta) then Exit;
  SetLength(PhiA, FN1);
  SetLength(PhiB, FN1);
  Lagrange(Xi, PhiA);
  Lagrange(Eta, PhiB);
  for J := 0 to FOrd do begin
    S := 0;
    for I := 0 to FOrd do S := S + PhiA[I] * Fld[FConn[E * FNE + J * FN1 + I]];
    Result := Result + PhiB[J] * S;
  end;
end;

function TRFCoil.UAt(PR, PZ: Double): Double;
begin
  Result := Interp(U, PR, PZ);
end;

function TRFCoil.FieldAt(PR, PZ: Double; out BR, BZ: Double): Boolean;
var
  E, I, J, Qx, C: Integer;
  Xi, Eta, S, SD, UV, UXi, UEta, XXi, XEta, YXi, YEta, Det, UR, UZ, Val: Double;
  X, Y: array[0..3] of Double;
  PhiA, PhiB, DA, DB: TDoubleArray;
begin
  BR := 0;
  BZ := 0;
  PR := Abs(PR);
  Result := Locate(PR, PZ, E, Xi, Eta);
  if not Result then Exit;
  SetLength(PhiA, FN1);
  SetLength(PhiB, FN1);
  SetLength(DA, FN1);
  SetLength(DB, FN1);
  Lagrange(Xi, PhiA);
  Lagrange(Eta, PhiB);
  for I := 0 to FOrd do begin
    S := 0;
    SD := 0;
    for Qx := 0 to FOrd do begin
      S := S + PhiA[Qx] * FDm[Qx][I];
      SD := SD + PhiB[Qx] * FDm[Qx][I];
    end;
    DA[I] := S;
    DB[I] := SD;
  end;
  Val := 0;
  UXi := 0;
  UEta := 0;
  for J := 0 to FOrd do begin
    S := 0;
    SD := 0;
    for I := 0 to FOrd do begin
      UV := U[FConn[E * FNE + J * FN1 + I]];
      S := S + PhiA[I] * UV;
      SD := SD + DA[I] * UV;
    end;
    Val := Val + PhiB[J] * S;
    UXi := UXi + PhiB[J] * SD;
    UEta := UEta + DB[J] * S;
  end;
  for C := 0 to 3 do begin
    X[C] := FVR[FQuad[E][C]];
    Y[C] := FVZ[FQuad[E][C]];
  end;
  XXi := 0.25 * ((1 - Eta) * (X[1] - X[0]) + (1 + Eta) * (X[2] - X[3]));
  YXi := 0.25 * ((1 - Eta) * (Y[1] - Y[0]) + (1 + Eta) * (Y[2] - Y[3]));
  XEta := 0.25 * ((1 - Xi) * (X[3] - X[0]) + (1 + Xi) * (X[2] - X[1]));
  YEta := 0.25 * ((1 - Xi) * (Y[3] - Y[0]) + (1 + Xi) * (Y[2] - Y[1]));
  Det := XXi * YEta - XEta * YXi;
  UR := (YEta * UXi - YXi * UEta) / Det;
  UZ := (-XEta * UXi + XXi * UEta) / Det;
  BZ := 2 * Val + PR * UR;
  BR := -PR * UZ;
end;

function TRFCoil.FluxLines(RMax, ZMax: Double; const Levels: array of Double): TRFSegArray;
const
  NS = 10;
var
  IM: array of TDoubleArray;
  V, Tmp: TDoubleArray;
  E, I, J, A, B, Lv, N, Cnt, K, KM: Integer;
  X, Y: array[0..3] of Double;
  Cv, PX, PY: array[0..3] of Double;
  VMin, VMax, Lev, PMax, S, Cross, T: Double;

  procedure CrossAt(VA, VB, XA, YA, XB, YB: Double);
  var
    F: Double;
  begin
    if (VA >= Lev) = (VB >= Lev) then Exit;
    F := (Lev - VA) / (VB - VA);
    PX[Cnt] := XA + F * (XB - XA);
    PY[Cnt] := YA + F * (YB - YA);
    Inc(Cnt);
  end;

  procedure MapPt(GX, GY: Double; out OR_, OZ: Single);
  var
    Xi, Eta: Double;
  begin
    Xi := -1 + 2 * GX / NS;
    Eta := -1 + 2 * GY / NS;
    OR_ := 0.25 * ((1 - Xi) * (1 - Eta) * X[0] + (1 + Xi) * (1 - Eta) * X[1]
      + (1 + Xi) * (1 + Eta) * X[2] + (1 - Xi) * (1 + Eta) * X[3]);
    OZ := 0.25 * ((1 - Xi) * (1 - Eta) * Y[0] + (1 + Xi) * (1 - Eta) * Y[1]
      + (1 + Xi) * (1 + Eta) * Y[2] + (1 - Xi) * (1 + Eta) * Y[3]);
  end;

begin
  SetLength(Result, 4096);
  N := 0;
  PMax := MaxValue(TurnFlux);
  SetLength(IM, NS + 1);
  for I := 0 to NS do begin
    SetLength(IM[I], FN1);
    Lagrange(-1 + 2 * I / NS, IM[I]);
  end;
  SetLength(V, (NS + 1) * (NS + 1));
  SetLength(Tmp, FN1 * (NS + 1));
  for E := 0 to NElem - 1 do begin
    for K := 0 to 3 do begin
      X[K] := FVR[FQuad[E][K]];
      Y[K] := FVZ[FQuad[E][K]];
    end;
    if (MinValue(X) > RMax) or (MinValue(Y) > ZMax) or (MaxValue(Y) < -ZMax) then Continue;
    { the flux function on an even grid of the element }
    for J := 0 to FOrd do
      for A := 0 to NS do begin
        S := 0;
        for I := 0 to FOrd do S := S + IM[A][I] * Psi[FConn[E * FNE + J * FN1 + I]];
        Tmp[J * (NS + 1) + A] := S;
      end;
    VMin := 1e300;
    VMax := -1e300;
    for B := 0 to NS do
      for A := 0 to NS do begin
        S := 0;
        for J := 0 to FOrd do S := S + IM[B][J] * Tmp[J * (NS + 1) + A];
        V[B * (NS + 1) + A] := S;
        if S < VMin then VMin := S;
        if S > VMax then VMax := S;
      end;
    for Lv := 0 to High(Levels) do begin
      Lev := Levels[Lv] * PMax;
      if (Lev < VMin) or (Lev > VMax) then Continue;
      for B := 0 to NS - 1 do
        for A := 0 to NS - 1 do begin
          Cv[0] := V[B * (NS + 1) + A];
          Cv[1] := V[B * (NS + 1) + A + 1];
          Cv[2] := V[(B + 1) * (NS + 1) + A + 1];
          Cv[3] := V[(B + 1) * (NS + 1) + A];
          Cnt := 0;
          CrossAt(Cv[0], Cv[1], A, B, A + 1, B);
          CrossAt(Cv[1], Cv[2], A + 1, B, A + 1, B + 1);
          CrossAt(Cv[2], Cv[3], A + 1, B + 1, A, B + 1);
          CrossAt(Cv[3], Cv[0], A, B + 1, A, B);
          KM := 0;
          for K := 1 to 3 do
            if Cv[K] > Cv[KM] then KM := K;
          K := 0;
          while K + 1 < Cnt do begin
            { the field runs with the larger flux on its right }
            Cross := (PX[K + 1] - PX[K]) * (B + Ord(KM >= 2) - PY[K])
              - (PY[K + 1] - PY[K]) * (A + Ord((KM = 1) or (KM = 2)) - PX[K]);
            if Cross > 0 then begin
              T := PX[K];  PX[K] := PX[K + 1];  PX[K + 1] := T;
              T := PY[K];  PY[K] := PY[K + 1];  PY[K + 1] := T;
            end;
            if N = Length(Result) then SetLength(Result, 2 * N);
            MapPt(PX[K], PY[K], Result[N].R0, Result[N].Z0);
            MapPt(PX[K + 1], PY[K + 1], Result[N].R1, Result[N].Z1);
            Result[N].Level := Lv;
            Inc(N);
            Inc(K, 2);
          end;
        end;
    end;
  end;
  SetLength(Result, N);
end;

function TRFCoil.MeshEdges(RMax, ZMax: Double): TRFSegArray;
var
  E, K, N: Integer;
  X, Y: array[0..3] of Double;
begin
  SetLength(Result, 4 * NElem);
  N := 0;
  for E := 0 to NElem - 1 do begin
    for K := 0 to 3 do begin
      X[K] := FVR[FQuad[E][K]];
      Y[K] := FVZ[FQuad[E][K]];
    end;
    if (MinValue(X) > RMax) or (MinValue(Y) > ZMax) or (MaxValue(Y) < -ZMax) then Continue;
    for K := 0 to 3 do begin
      Result[N].R0 := X[K];
      Result[N].Z0 := Y[K];
      Result[N].R1 := X[(K + 1) mod 4];
      Result[N].Z1 := Y[(K + 1) mod 4];
      Result[N].Level := 0;
      Inc(N);
    end;
  end;
  SetLength(Result, N);
end;

end.
