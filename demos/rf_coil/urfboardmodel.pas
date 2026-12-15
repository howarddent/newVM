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

unit urfboardmodel;

{*******************************************************************************

     The coil of urfcoilmodel.pas mounted on a copper-clad printed circuit
     board and fed from an SMA connector at the board's edge.

     LAYOUT (X along the strip and the coil's axis, Y across, Z up from
     the copper; millimetres)
     The board is BoardSize square, copper on top. The SMA is at the edge
     X = -BoardSize/2. Its centre pin is soldered to a strip StripWidth
     wide that is cut out of the copper by a gap GapWidth wide on either
     side (a coplanar line: the copper either side is the ground). The
     strip runs to under the coil's first leg. The coil lies over the
     middle of the board, axis along X, its lowest wire Clearance above
     the copper; its second leg is soldered to the ground copper.

     HOW IT IS CALCULATED
     Three two-dimensional spectral element problems (FEM4's TFace_QnV1)
     and what joins them:

     1. The coil in free space: TRFCoil (inductance, loss, capacitance
        matrix, and its fields everywhere).

     2. The strip's cross-section: Laplace's equation with the board's
        permittivity, on rectangles graded towards the copper's edges
        (TCPWLine). Capacitance a metre with the board (C) and with the
        board taken away (C0) give Z0 = 1/(c sqrt(C C0)) and the
        effective permittivity C/C0. Copper loss by Wheeler's rule: the
        change of inductance when every copper face moves back by a
        little, from two more solutions. Dielectric loss from the change
        of C with the permittivity, one more solution.

     3. The ground copper under the coil, as a perfect conductor (it is
        five skin depths thick), by images in it of the coil's own
        computed fields:
          - the image coil's flux through the turns lowers the
            inductance (a coil with its axis along the plane has an
            image with the same sense, whose returning flux opposes);
          - the current the field induces in the copper, K = 2 H along
            the plane, gives a loss Rs integral K^2 over the board;
          - the image charges change the capacitance matrix:
            C' = C (I - A)^-1, A[i,j] the mean over turn i's mirror
            image of the potential that has turn j at 1 volt.
        The coil's own current is taken as unchanged by the plane.

     The legs are straight wires with their images (closed formulas).
     Then circuit theory: the coil's R + jwL with its self-capacitance
     across it, at the end of the strip as a transmission line, seen
     from the 50 ohm connector.

     NOT IN THE MODEL: the connector's own few millimetres and its pin's
     capacitance; the strip's open end beyond the leg; the cut in the
     ground under the first leg; radiation; the board's edge as seen by
     the coil.

*******************************************************************************}

{$mode delphi}{$POINTERMATH ON}

interface

uses
  SysUtils, Math, newVM, newVMsparse, urfcoilmodel;

type
  TCx = record
    Re, Im: Double;
  end;

  TRFBoardParams = record
    Coil: TRFCoilParams;
    BoardSize, BoardThick, CopperThick: Double;   { mm }
    EpsR, TanDelta: Double;
    StripWidth, GapWidth: Double;                 { mm }
    Clearance: Double;                 { coil's lowest wire to the copper }
    BackCopper: Boolean;               { copper on the underside as well }
    PortZ: Double;                     { ohm }
  end;

  { a cross-section of the strip, its gaps and the ground }
  TCPWGeom = record
    XS, XG, XB, XD: Double;      { strip edge, ground's edges, board edge }
    Y0, Y1: Double;              { copper from Y0 to Y1 }
    Thick: Double;               { board below y = 0 }
    Back: Boolean;
    YB0, YB1: Double;            { copper underneath }
    XO, H0: Double;              { outer box; smallest step }
  end;

  { TCPWLine }
  TCPWLine = class
  public
    C, C0, Z0, EpsEff, LPerM, RPerM, GPerM: Double;   { per metre, at Freq }
    Freq: Double;
    Unknowns, Elements: Integer;
    SolveMs: Double;
    constructor Create(StripW, Gap, BoardW, Thick, Copper, EpsR, TanD: Double;
      Back: Boolean; AFreq, Resistivity: Double; Order: Integer);
  end;

  TRFPolyline = record
    X, Y, Z: array of Single;
    Frac: Single;
  end;
  TRFPolylines = array of TRFPolyline;

  { TRFBoard }
  TRFBoard = class
  public
    Par: TRFBoardParams;
    Coil: TRFCoil;
    Line: TCPWLine;
    AxisHeight, LegLen, LegSep, StripLen, StripEnd: Double;   { mm }
    { the coil as mounted, SI, at Par.Coil.Freq }
    MImage, LLegs, LTotal, RPlane, RLegs, RTotal, Q, CSelf, CSelfFree, Fsrf,
      CLine, LLine, FRes: Double;
    CMatPlane: TRFMatrix;
    ImageMs: Double;
    { the Q of the capacitors at the connector, the same at every
      frequency: each has a series resistance of its reactance / CapQ.
      0 = lossless. }
    CapQ: Double;
    constructor Create(const Params: TRFBoardParams);
    destructor Destroy; override;
    { the coil and its legs, with its self-capacitance, to ground }
    function CoilZ(F: Double): TCx;
    { at the connector }
    function PortZ(F: Double): TCx;
    function Reflection(F: Double): TCx;
    { capacitance across the connector that resonates it at F }
    function TuneCap(F: Double): Double;
    { a capacitor Ct across the connector and a capacitor Cs in series
      from there to the source (Cs = 0: none): the reflection the source
      sees }
    function NetGamma(F, Ct, Cs: Double): TCx;
    { where the power the source delivers goes: fractions in the board
      (coil, legs, strip), in Ct and in Cs }
    procedure PowerShares(F, Ct, Cs: Double; out InBoard, InCt, InCs: Double);
    { the two capacitors that match the board to the source at F: Ct
      leaves the connector a little inductive, with a series resistance
      of PortZ, and Cs cancels what reactance is left }
    function MatchAt(F: Double; out Ct, Cs: Double): Boolean;
    { B / (mu0 I), 1/mm, above the copper: the coil and its image }
    function FieldAt(PX, PY, PZ: Double; out BX, BY, BZ: Double): Boolean;
    function FieldLines(Rings, Around: Integer): TRFPolylines;
  end;

function DefaultBoard: TRFBoardParams;
{ capacitance a metre (farads) of the half section mirrored about x = 0 }
function SolveCPW(const G: TCPWGeom; EpsR: Double; Order: Integer;
  out Unknowns, Elements: Integer): Double;
{ a coplanar line with ground strips of finite width in one medium, by
  conformal mapping: half widths A (strip), B (to the ground), C (to the
  ground's outer edge) }
function CoplanarZ0(A, B, C, EpsEff: Double): Double;
{ the gap that gives the strip the impedance Target; 0 if none between
  0.03 and 3 mm }
function GapForZ0(StripW, BoardW, Thick, Copper, EpsR: Double; Back: Boolean;
  Target: Double; Order: Integer): Double;
function Cx(Re, Im: Double): TCx;
function CxAbs(const A: TCx): Double;

implementation

uses
  CXS.FEMLAP.Face_QnV1;

const
  LightSpeed = 299792458.0;

function Cx(Re, Im: Double): TCx;
begin
  Result.Re := Re;
  Result.Im := Im;
end;

function CxAdd(const A, B: TCx): TCx;
begin
  Result.Re := A.Re + B.Re;
  Result.Im := A.Im + B.Im;
end;

function CxMul(const A, B: TCx): TCx;
begin
  Result.Re := A.Re * B.Re - A.Im * B.Im;
  Result.Im := A.Re * B.Im + A.Im * B.Re;
end;

function CxDiv(const A, B: TCx): TCx;
var
  D: Double;
begin
  D := B.Re * B.Re + B.Im * B.Im;
  Result.Re := (A.Re * B.Re + A.Im * B.Im) / D;
  Result.Im := (A.Im * B.Re - A.Re * B.Im) / D;
end;

function CxAbs(const A: TCx): Double;
begin
  Result := Hypot(A.Re, A.Im);
end;

function CxSqrt(const A: TCx): TCx;
var
  M: Double;
begin
  M := CxAbs(A);
  Result.Re := Sqrt(Max(0.5 * (M + A.Re), 0.0));
  Result.Im := Sqrt(Max(0.5 * (M - A.Re), 0.0));
  if A.Im < 0 then Result.Im := -Result.Im;
end;

function CxTanh(const A: TCx): TCx;
var
  T, U: Double;
begin
  T := Tanh(A.Re);
  U := Tan(A.Im);
  Result := CxDiv(Cx(T, U), Cx(1, T * U));
end;

function DefaultBoard: TRFBoardParams;
begin
  Result.Coil := DefaultCoil;
  Result.BoardSize := 40;
  Result.BoardThick := 1.6;
  Result.CopperThick := 0.035;
  Result.EpsR := 4.4;
  Result.TanDelta := 0.02;
  Result.StripWidth := 2;
  Result.GapWidth := 1;
  Result.Clearance := 2;
  Result.BackCopper := False;
  Result.PortZ := 50;
end;

function CoplanarZ0(A, B, C, EpsEff: Double): Double;
var
  K2, K1, K2c, E1: Double;
begin
  K2 := Sqr(A / B) * (1 - Sqr(B / C)) / (1 - Sqr(A / C));
  EllipticKE(K2, K1, E1);
  EllipticKE(1 - K2, K2c, E1);
  Result := 30 * Pi / Sqrt(EpsEff) * K2c / K1;
end;

function SolveCPW(const G: TCPWGeom; EpsR: Double; Order: Integer;
  out Unknowns, Elements: Integer): Double;
const
  Tol = 1e-9;
var
  LX, LY, GX, GY, Fixed, Cond, Rhs, Val, SVal, Phi: TDoubleArray;
  IsFixed: TBooleanArray;
  FreeNo, RowI, ColI, SCol: TIntegerArray;
  NXc, NYc, NXn, NYn, N1, NE, I, J, EX, EY, A, B, GA, GB, Cnt, SCnt, Nd: Integer;
  XC, YC, V, Eps, Energy, YTop, YBot: Double;
  Elem: TFace_QnV1;
  Ke, Bv, Xv: TVMobj;
  PK, PX: PDouble;
  Kg: TVMSparseMtx;
  Fac: TPardisoFactor;

  function InStrip(X, Y: Double): Boolean;
  begin
    Result := (X <= G.XS + Tol) and (Y >= G.Y0 - Tol) and (Y <= G.Y1 + Tol);
  end;

  function InGround(X, Y: Double): Boolean;
  begin
    Result := (X >= G.XG - Tol) and (X <= G.XB + Tol) and (Y >= G.Y0 - Tol)
      and (Y <= G.Y1 + Tol);
    if (not Result) and G.Back then
      Result := (X <= G.XB + Tol) and (Y >= G.YB0 - Tol) and (Y <= G.YB1 + Tol);
  end;

begin
  { the lines }
  SetLength(LX, 0);
  Append1(LX, 0);
  Append1(LX, G.XS);
  Append1(LX, G.XG);
  Append1(LX, G.XB);
  Append1(LX, G.XO);
  AppendTo(LX, FillLines(0, G.XS, 0, G.H0, 0));
  AppendTo(LX, FillLines(G.XS, G.XG, G.H0, G.H0, 0));
  AppendTo(LX, FillLines(G.XG, G.XB, G.H0, 4 * G.H0, 2));
  if (EpsR > 1) and (Abs(G.XD - G.XB) > 1e-6) then begin
    Append1(LX, G.XD);
    AppendTo(LX, FillLines(Max(G.XB, G.XD), G.XO, 4 * G.H0, 0, 0));
  end
  else
    AppendTo(LX, FillLines(G.XB, G.XO, 4 * G.H0, 0, 0));
  SortLines(LX, 1e-7);

  SetLength(LY, 0);
  Append1(LY, -G.XO);
  Append1(LY, -G.Thick);
  Append1(LY, G.Y0);
  Append1(LY, G.Y1);
  Append1(LY, G.XO);
  if Abs(G.Y0) > 1e-7 then Append1(LY, 0);
  AppendTo(LY, FillLines(G.Y1, G.XO, G.H0, 0, 0));
  YTop := Min(G.Y0, 0);
  YBot := -G.Thick;
  if G.Back then begin
    Append1(LY, G.YB0);
    Append1(LY, G.YB1);
    AppendTo(LY, FillLines(Max(G.YB1, -G.Thick), YTop, G.H0, G.H0, 0));
    YBot := Min(G.YB0, -G.Thick);
    AppendTo(LY, FillLines(-G.XO, YBot, 0, G.H0, 0));
  end
  else begin
    AppendTo(LY, FillLines(-G.Thick, YTop, 8 * G.H0, G.H0, 0));
    AppendTo(LY, FillLines(-G.XO, -G.Thick, 0, 8 * G.H0, 0));
  end;
  SortLines(LY, 1e-7);

  NXc := Length(LX) - 1;
  NYc := Length(LY) - 1;
  N1 := Order + 1;
  NE := N1 * N1;
  NXn := NXc * Order + 1;
  NYn := NYc * Order + 1;
  Elem := TFace_QnV1.CreateOrder(Order);
  try
    SetLength(GX, NXn);
    SetLength(GY, NYn);
    for EX := 0 to NXc - 1 do
      for I := 0 to Order do
        GX[EX * Order + I] := LX[EX] + 0.5 * (Elem.Xi[I] + 1) * (LX[EX + 1] - LX[EX]);
    for EY := 0 to NYc - 1 do
      for I := 0 to Order do
        GY[EY * Order + I] := LY[EY] + 0.5 * (Elem.Xi[I] + 1) * (LY[EY + 1] - LY[EY]);
    for EX := 1 to NXc - 1 do GX[EX * Order] := LX[EX];
    for EY := 1 to NYc - 1 do GY[EY * Order] := LY[EY];

    SetLength(IsFixed, NXn * NYn);
    SetLength(Fixed, NXn * NYn);
    SetLength(FreeNo, NXn * NYn);
    Unknowns := 0;
    for J := 0 to NYn - 1 do
      for I := 0 to NXn - 1 do begin
        Nd := J * NXn + I;
        Fixed[Nd] := 0;
        if InStrip(GX[I], GY[J]) then begin
          IsFixed[Nd] := True;
          Fixed[Nd] := 1;
        end
        else
          IsFixed[Nd] := InGround(GX[I], GY[J]) or (I = NXn - 1) or (J = 0)
            or (J = NYn - 1);
        if IsFixed[Nd] then FreeNo[Nd] := -1
        else begin
          FreeNo[Nd] := Unknowns;
          Inc(Unknowns);
        end;
      end;

    SetLength(Rhs, Unknowns);
    SetLength(Cond, NE);
    Cnt := 0;
    SCnt := 0;
    SetLength(RowI, NXc * NYc * NE * (2 * Order + 1));
    SetLength(ColI, Length(RowI));
    SetLength(Val, Length(RowI));
    SetLength(SCol, 1024);
    SetLength(SVal, 1024);
    Elements := 0;
    for EY := 0 to NYc - 1 do
      for EX := 0 to NXc - 1 do begin
        XC := 0.5 * (LX[EX] + LX[EX + 1]);
        YC := 0.5 * (LY[EY] + LY[EY + 1]);
        if InStrip(XC, YC) or InGround(XC, YC) then Continue;
        Inc(Elements);
        Eps := 1;
        if (EpsR > 1) and (XC < G.XD) and (YC < 0) and (YC > -G.Thick) then Eps := EpsR;
        Elem.SetCorners(LX[EX], LY[EY], LX[EX + 1], LY[EY], LX[EX + 1], LY[EY + 1],
          LX[EX], LY[EY + 1]);
        for A := 0 to NE - 1 do begin
          Cond[A] := Eps;
          Elem.NodeId[A] := (EY * Order + A div N1) * NXn + EX * Order + A mod N1;
        end;
        Elem.SetNodeConductivity(Cond);
        Elem.Calc;
        Ke := Elem.K;
        PK := Ke.DataPtr;
        if Cnt + NE * NE > Length(Val) then begin
          SetLength(RowI, 2 * Length(Val) + NE * NE);
          SetLength(ColI, Length(RowI));
          SetLength(Val, Length(RowI));
        end;
        for A := 0 to NE - 1 do begin
          GA := (EY * Order + A div N1) * NXn + EX * Order + A mod N1;
          if IsFixed[GA] then begin
            if Fixed[GA] = 0 then Continue;
            { a row on the strip: kept for the energy }
            for B := 0 to NE - 1 do begin
              V := PK[A * NE + B];
              if V = 0 then Continue;
              if SCnt = Length(SCol) then begin
                SetLength(SCol, 2 * SCnt);
                SetLength(SVal, 2 * SCnt);
              end;
              SCol[SCnt] := (EY * Order + B div N1) * NXn + EX * Order + B mod N1;
              SVal[SCnt] := V;
              Inc(SCnt);
            end;
            Continue;
          end;
          for B := 0 to NE - 1 do begin
            V := PK[A * NE + B];
            if V = 0 then Continue;
            GB := (EY * Order + B div N1) * NXn + EX * Order + B mod N1;
            if not IsFixed[GB] then begin
              RowI[Cnt] := FreeNo[GA];
              ColI[Cnt] := FreeNo[GB];
              Val[Cnt] := V;
              Inc(Cnt);
            end
            else if Fixed[GB] <> 0 then
              Rhs[FreeNo[GA]] := Rhs[FreeNo[GA]] - V * Fixed[GB];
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
  SetLength(Phi, NXn * NYn);
  Fac := TPardisoFactor.Create(Kg, 2);
  try
    Bv := TVMobj.Create(Unknowns, 1);
    Move(Rhs[0], Bv.DataPtr^, Unknowns * SizeOf(Double));
    Xv := Fac.Solve(Bv);
    PX := Xv.DataPtr;
    for Nd := 0 to NXn * NYn - 1 do
      if IsFixed[Nd] then Phi[Nd] := Fixed[Nd] else Phi[Nd] := PX[FreeNo[Nd]];
  finally
    Fac.Free;
  end;
  Energy := 0;
  for I := 0 to SCnt - 1 do Energy := Energy + SVal[I] * Phi[SCol[I]];
  Result := 2 * Eps0 * Energy;
end;

function GapForZ0(StripW, BoardW, Thick, Copper, EpsR: Double; Back: Boolean;
  Target: Double; Order: Integer): Double;
var
  A, B, M: Double;
  It: Integer;

  function ZAt(Gap: Double): Double;
  var
    G: TCPWGeom;
    U, E: Integer;
    C1, C0: Double;
  begin
    G.XS := 0.5 * StripW;
    G.XG := G.XS + Gap;
    G.XB := 0.5 * BoardW;
    G.XD := G.XB;
    G.Y0 := 0;
    G.Y1 := Copper;
    G.Thick := Thick;
    G.Back := Back;
    G.YB1 := -Thick;
    G.YB0 := -Thick - Copper;
    G.XO := 5 * BoardW;
    G.H0 := Max(0.5 * Copper, 0.004);
    C1 := SolveCPW(G, EpsR, Order, U, E);
    C0 := SolveCPW(G, 1, Order, U, E);
    Result := 1 / (LightSpeed * Sqrt(C1 * C0));
  end;

begin
  A := 0.03;
  B := 3;
  if (ZAt(A) > Target) or (ZAt(B) < Target) then Exit(0);
  for It := 1 to 9 do begin
    M := Sqrt(A * B);
    if ZAt(M) > Target then B := M else A := M;
  end;
  Result := Sqrt(A * B);
end;

{ TCPWLine }

constructor TCPWLine.Create(StripW, Gap, BoardW, Thick, Copper, EpsR, TanD: Double;
  Back: Boolean; AFreq, Resistivity: Double; Order: Integer);
const
  dEps = 0.02;
var
  G, GR: TCPWGeom;
  D, CP, CM, CE, Rs: Double;
  U, E: Integer;
  T0: QWord;

  function Recessed(Dn: Double): TCPWGeom;
  begin
    Result := G;
    Result.XS := G.XS - Dn;
    Result.XG := G.XG + Dn;
    Result.XB := G.XB - Dn;
    Result.Y0 := G.Y0 + Dn;
    Result.Y1 := G.Y1 - Dn;
    Result.YB0 := G.YB0 + Dn;
    Result.YB1 := G.YB1 - Dn;
  end;

begin
  T0 := GetTickCount64;
  Freq := AFreq;
  G.XS := 0.5 * StripW;
  G.XG := G.XS + Gap;
  G.XB := 0.5 * BoardW;
  G.XD := G.XB;
  G.Y0 := 0;
  G.Y1 := Copper;
  G.Thick := Thick;
  G.Back := Back;
  G.YB1 := -Thick;
  G.YB0 := -Thick - Copper;
  G.XO := 5 * BoardW;
  G.H0 := Max(0.5 * Copper, 0.004);
  C := SolveCPW(G, EpsR, Order, Unknowns, Elements);
  C0 := SolveCPW(G, 1, Order, U, E);
  Z0 := 1 / (LightSpeed * Sqrt(C * C0));
  EpsEff := C / C0;
  LPerM := 1 / (Sqr(LightSpeed) * C0);
  { dielectric loss: G = w tan(delta) eps dC/d eps }
  CE := SolveCPW(G, EpsR * (1 + dEps), Order, U, E);
  GPerM := 2 * Pi * Freq * TanD * (CE - C) / dEps;
  { copper loss, Wheeler: R = (Rs / mu0) dL/dn, every face moved back }
  D := 0.04 * Copper;
  GR := Recessed(D);
  CP := SolveCPW(GR, 1, Order, U, E);
  GR := Recessed(-D);
  CM := SolveCPW(GR, 1, Order, U, E);
  Rs := Sqrt(Pi * Freq * Mu0 * Resistivity);
  RPerM := Rs / Mu0 * (1 / CP - 1 / CM) / Sqr(LightSpeed) / (2 * D * 1e-3);
  SolveMs := GetTickCount64 - T0;
end;

{ TRFBoard }

constructor TRFBoard.Create(const Params: TRFBoardParams);
const
  NRad = 6;
  NAng = 16;
  GX: array[0..5] of Double = (0.0337652428984240, 0.1693953067668677,
    0.3806904069584015, 0.6193095930415985, 0.8306046932331323, 0.9662347571015760);
  GW: array[0..5] of Double = (0.0856622461895852, 0.1803807865240693,
    0.2339569672863455, 0.2339569672863455, 0.1803807865240693, 0.0856622461895852);
var
  NT, I, J, K, A, NXs, NYs: Integer;
  Dd, Zk, Rho, Th, RR, BR, BZ, Sum, Flux, Step, PXv, PYv, Ht2, Tot, CS, Lm, WireA,
    Ls, Mm, W, F0, F1, FM, X0, X1: Double;
  AM, Inv, P: TRFMatrix;
  Volt: TDoubleArray;
  T0: QWord;
begin
  Par := Params;
  Coil := TRFCoil.Create(Par.Coil);
  Line := TCPWLine.Create(Par.StripWidth, Par.GapWidth, Par.BoardSize, Par.BoardThick,
    Par.CopperThick, Par.EpsR, Par.TanDelta, Par.BackCopper, Par.Coil.Freq,
    Par.Coil.Resistivity, Par.Coil.Order);
  T0 := GetTickCount64;
  NT := Par.Coil.Turns;
  AxisHeight := Par.Clearance + Coil.MeanRad + Coil.WireRad;
  LegLen := Par.Clearance + Coil.WireRad;
  LegSep := NT * Par.Coil.Pitch;
  StripLen := 0.5 * Par.BoardSize - 0.5 * LegSep;
  StripEnd := -0.5 * LegSep + 0.5 * Par.StripWidth;
  if StripLen < 2 then
    raise Exception.Create('The coil is too long for the board.');
  Dd := 2 * AxisHeight;

  { the image coil's flux through the turns }
  Sum := 0;
  for K := 0 to NT - 1 do begin
    Zk := (K - 0.5 * (NT - 1)) * Par.Coil.Pitch;
    Flux := 0;
    for I := 0 to NRad - 1 do begin
      Rho := Coil.MeanRad * GX[I];
      for A := 0 to NAng - 1 do begin
        Th := 2 * Pi * (A + 0.5) / NAng;
        RR := Hypot(Dd + Rho * Cos(Th), Rho * Sin(Th));
        Coil.FieldAt(RR, Zk, BR, BZ);
        Flux := Flux + GW[I] * Coil.MeanRad * Rho * (2 * Pi / NAng) * BZ;
      end;
    end;
    Sum := Sum + Flux;
  end;
  MImage := Mu0 * Sum * 1e-3;

  { the loss in the copper under the coil: K = 2 H along the plane }
  Step := 0.4;
  NXs := Round(Par.BoardSize / Step);
  NYs := Round(0.5 * Par.BoardSize / Step);
  Sum := 0;
  for I := 0 to NXs - 1 do begin
    PXv := -0.5 * Par.BoardSize + (I + 0.5) * Par.BoardSize / NXs;
    for J := 0 to NYs - 1 do begin
      PYv := (J + 0.5) * 0.5 * Par.BoardSize / NYs;
      RR := Hypot(PYv, AxisHeight);
      Coil.FieldAt(RR, PXv, BR, BZ);
      Ht2 := BZ * BZ + Sqr(BR * PYv / RR);
      Sum := Sum + 4 * Ht2;
    end;
  end;
  RPlane := Coil.Rs * 2 * Sum * (Par.BoardSize / NXs) * (0.5 * Par.BoardSize / NYs);

  { the legs and their images: two wires 2 LegLen long, LegSep apart,
    with opposite currents; half of that loop is above the copper }
  Lm := 2 * LegLen * 1e-3;
  WireA := Coil.WireRad * 1e-3;
  Dd := LegSep * 1e-3;
  Ls := Mu0 * Lm / (2 * Pi) * (Ln(2 * Lm / WireA) - 1);
  Mm := Mu0 * Lm / (2 * Pi) * (Ln(Lm / Dd + Sqrt(1 + Sqr(Lm / Dd)))
    - Sqrt(1 + Sqr(Dd / Lm)) + Dd / Lm);
  LLegs := Ls - Mm;
  RLegs := 2 * Coil.Rs * LegLen / (2 * Pi * Coil.WireRad);

  LTotal := Coil.L + MImage + LLegs;
  RTotal := Coil.Rac + RPlane + RLegs;
  W := 2 * Pi * Par.Coil.Freq;
  Q := W * LTotal / RTotal;

  { the capacitance matrix with the copper: C (I - A)^-1 }
  Dd := 2 * AxisHeight;
  SetLength(AM, NT);
  for I := 0 to NT - 1 do begin
    SetLength(AM[I], NT);
    Zk := (I - 0.5 * (NT - 1)) * Par.Coil.Pitch;
    for J := 0 to NT - 1 do begin
      Sum := 0;
      for A := 0 to NAng - 1 do begin
        Th := 2 * Pi * (A + 0.5) / NAng;
        RR := Hypot(Dd + Coil.MeanRad * Cos(Th), Coil.MeanRad * Sin(Th));
        Sum := Sum + Coil.Interp(Coil.TurnPhi[J], RR, Zk);
      end;
      AM[I][J] := -Sum / NAng;
      if I = J then AM[I][J] := AM[I][J] + 1;
    end;
  end;
  InvertSmall(AM, Inv);
  SetLength(P, NT);
  for I := 0 to NT - 1 do begin
    SetLength(P[I], NT);
    for J := 0 to NT - 1 do begin
      P[I][J] := 0;
      for K := 0 to NT - 1 do P[I][J] := P[I][J] + Coil.CMat[I][K] * Inv[K][J];
    end;
  end;
  SetLength(CMatPlane, NT);
  for I := 0 to NT - 1 do begin
    SetLength(CMatPlane[I], NT);
    for J := 0 to NT - 1 do CMatPlane[I][J] := 0.5 * (P[I][J] + P[J][I]);
  end;
  { each turn's voltage is its share of the flux, the far end at 0 }
  SetLength(Volt, NT);
  CS := 0;
  for K := 0 to NT - 1 do CS := CS + Coil.TurnFlux[K];
  Tot := 0;
  for K := NT - 1 downto 0 do begin
    Volt[K] := (Tot + 0.5 * Coil.TurnFlux[K]) / CS;
    Tot := Tot + Coil.TurnFlux[K];
  end;
  CSelf := 0;
  CSelfFree := 0;
  for I := 0 to NT - 1 do
    for J := 0 to NT - 1 do begin
      CSelf := CSelf + Volt[I] * CMatPlane[I][J] * Volt[J];
      CSelfFree := CSelfFree + Volt[I] * Coil.CMat[I][J] * Volt[J];
    end;
  Fsrf := 1 / (2 * Pi * Sqrt(LTotal * CSelf));
  CLine := Line.C * StripLen * 1e-3;
  LLine := Line.LPerM * StripLen * 1e-3;
  ImageMs := GetTickCount64 - T0;

  { the first parallel resonance seen at the connector }
  FRes := 0;
  F0 := 1.2 * Par.Coil.Freq;
  X0 := PortZ(F0).Im;
  while F0 < 2e10 do begin
    F1 := F0 * 1.02;
    X1 := PortZ(F1).Im;
    if (X0 > 0) and (X1 <= 0) then begin
      for I := 1 to 50 do begin
        FM := 0.5 * (F0 + F1);
        if PortZ(FM).Im > 0 then F0 := FM else F1 := FM;
      end;
      FRes := 0.5 * (F0 + F1);
      Break;
    end;
    F0 := F1;
    X0 := X1;
  end;
end;

destructor TRFBoard.Destroy;
begin
  Line.Free;
  Coil.Free;
  inherited Destroy;
end;

function TRFBoard.CoilZ(F: Double): TCx;
var
  W, S: Double;
  Y: TCx;
begin
  W := 2 * Pi * F;
  S := Sqrt(F / Par.Coil.Freq);
  Y := CxDiv(Cx(1, 0), Cx(RTotal * S, W * LTotal));
  Y.Im := Y.Im + W * CSelf;
  Result := CxDiv(Cx(1, 0), Y);
end;

function TRFBoard.PortZ(F: Double): TCx;
var
  W, S, Len: Double;
  Ser, Sh, Gam, Zc, T, ZL: TCx;
begin
  W := 2 * Pi * F;
  S := F / Par.Coil.Freq;
  Len := StripLen * 1e-3;
  Ser := Cx(Line.RPerM * Sqrt(S), W * Line.LPerM);
  Sh := Cx(Line.GPerM * S, W * Line.C);
  Gam := CxSqrt(CxMul(Ser, Sh));
  Zc := CxSqrt(CxDiv(Ser, Sh));
  T := CxTanh(Cx(Gam.Re * Len, Gam.Im * Len));
  ZL := CoilZ(F);
  Result := CxMul(Zc, CxDiv(CxAdd(ZL, CxMul(Zc, T)), CxAdd(Zc, CxMul(ZL, T))));
end;

function TRFBoard.Reflection(F: Double): TCx;
var
  Z: TCx;
begin
  Z := PortZ(F);
  Result := CxDiv(Cx(Z.Re - Par.PortZ, Z.Im), Cx(Z.Re + Par.PortZ, Z.Im));
end;

function TRFBoard.TuneCap(F: Double): Double;
var
  Y: TCx;
begin
  Y := CxDiv(Cx(1, 0), PortZ(F));
  Result := -Y.Im / (2 * Pi * F);
end;

{ the admittance of a capacitor of quality QC }
function CapY(W, C, QC: Double): TCx;
begin
  if C <= 0 then Exit(Cx(0, 0));
  if QC <= 0 then Exit(Cx(0, W * C));
  Result := CxDiv(Cx(W * C, 0), Cx(1 / QC, -1));
end;

function TRFBoard.NetGamma(F, Ct, Cs: Double): TCx;
var
  W: Double;
  Y, Z: TCx;
begin
  W := 2 * Pi * F;
  Y := CxAdd(CxDiv(Cx(1, 0), PortZ(F)), CapY(W, Ct, CapQ));
  Z := CxDiv(Cx(1, 0), Y);
  if Cs > 0 then Z := CxAdd(Z, CxDiv(Cx(1, 0), CapY(W, Cs, CapQ)));
  Result := CxDiv(Cx(Z.Re - Par.PortZ, Z.Im), Cx(Z.Re + Par.PortZ, Z.Im));
end;

procedure TRFBoard.PowerShares(F, Ct, Cs: Double; out InBoard, InCt, InCs: Double);
var
  W, PB, PT, PS, Tot: Double;
  YB, YT, Y, ZS: TCx;
begin
  { one volt across the connector }
  W := 2 * Pi * F;
  YB := CxDiv(Cx(1, 0), PortZ(F));
  YT := CapY(W, Ct, CapQ);
  Y := CxAdd(YB, YT);
  PB := YB.Re;
  PT := YT.Re;
  PS := 0;
  if Cs > 0 then begin
    ZS := CxDiv(Cx(1, 0), CapY(W, Cs, CapQ));
    PS := (Sqr(Y.Re) + Sqr(Y.Im)) * ZS.Re;
  end;
  Tot := PB + PT + PS;
  InBoard := PB / Tot;
  InCt := PT / Tot;
  InCs := PS / Tot;
end;

function TRFBoard.MatchAt(F: Double; out Ct, Cs: Double): Boolean;
var
  W, Bp, Gt, Rt, X, K: Double;
  Y, YT: TCx;
  It: Integer;
begin
  Ct := 0;
  Cs := 0;
  W := 2 * Pi * F;
  Y := CxDiv(Cx(1, 0), PortZ(F));
  K := 1;
  if CapQ > 0 then K := 1 + 1 / Sqr(CapQ);
  X := 0;
  Result := False;
  { with lossy capacitors: Ct's own conductance adds to the board's, and
    Cs's series resistance comes off what the rest has to show }
  for It := 1 to 60 do begin
    YT := CapY(W, Ct, CapQ);
    Gt := Y.Re + YT.Re;
    Rt := Par.PortZ;
    if CapQ > 0 then Rt := Rt - X / CapQ;
    if (Gt <= 0) or (Rt <= 0) or (Gt >= 1 / Rt) then Exit;
    Bp := -Sqrt(Gt / Rt - Sqr(Gt));
    Ct := (Bp - Y.Im) / W * K;
    if Ct <= 0 then Exit;
    X := -Bp / (Sqr(Gt) + Sqr(Bp));
    Cs := 1 / (W * X);
  end;
  Result := True;
end;

function TRFBoard.FieldAt(PX, PY, PZ: Double; out BX, BY, BZ: Double): Boolean;
var
  RR, BR, BA, DZ: Double;
begin
  BX := 0;
  BY := 0;
  BZ := 0;
  DZ := PZ - AxisHeight;
  RR := Hypot(PY, DZ);
  Result := Coil.FieldAt(RR, PX, BR, BA);
  if not Result then Exit;
  BX := BA;
  if RR > 1e-12 then begin
    BY := BR * PY / RR;
    BZ := BR * DZ / RR;
  end;
  { the image: the coil's field at the mirror point, its part square to
    the copper reversed }
  DZ := -PZ - AxisHeight;
  RR := Hypot(PY, DZ);
  if Coil.FieldAt(RR, PX, BR, BA) then begin
    BX := BX + BA;
    BY := BY + BR * PY / RR;
    BZ := BZ - BR * DZ / RR;
  end;
end;

function TRFBoard.FieldLines(Rings, Around: Integer): TRFPolylines;
const
  MaxSteps = 2500;
var
  Ds, Lim, RIn: Double;
  IR, IA, N, NB, NF, I: Integer;
  FX, FY, FZ, BXs, BYs, BZs: array of Single;
  Closed: Boolean;

  function Dir(X, Y, Z, Sgn: Double; out DX, DY, DZ: Double): Boolean;
  var
    M: Double;
  begin
    Result := FieldAt(X, Y, Z, DX, DY, DZ);
    if not Result then Exit;
    M := Sqrt(DX * DX + DY * DY + DZ * DZ);
    if M < 1e-14 then Exit(False);
    DX := Sgn * DX / M;
    DY := Sgn * DY / M;
    DZ := Sgn * DZ / M;
  end;

  procedure Trace(X, Y, Z, Sgn: Double; var QX, QY, QZ: array of Single;
    out Count: Integer; out Loop: Boolean);
  var
    X0, Y0, Z0, DX, DY, DZ, EX, EY, EZ: Double;
  begin
    Count := 0;
    Loop := False;
    X0 := X;  Y0 := Y;  Z0 := Z;
    while Count < MaxSteps do begin
      QX[Count] := X;  QY[Count] := Y;  QZ[Count] := Z;
      Inc(Count);
      if not Dir(X, Y, Z, Sgn, DX, DY, DZ) then Break;
      if not Dir(X + 0.5 * Ds * DX, Y + 0.5 * Ds * DY, Z + 0.5 * Ds * DZ, Sgn,
        EX, EY, EZ) then Break;
      X := X + Ds * EX;
      Y := Y + Ds * EY;
      Z := Z + Ds * EZ;
      if (Abs(X) > Lim) or (Abs(Y) > Lim) or (Z > 1.2 * Lim) or (Z < 0.02) then Break;
      if (Count > 20) and (Sqr(X - X0) + Sqr(Y - Y0) + Sqr(Z - Z0) < Sqr(1.2 * Ds)) then begin
        QX[Count] := X0;  QY[Count] := Y0;  QZ[Count] := Z0;
        Inc(Count);
        Loop := True;
        Break;
      end;
    end;
  end;

begin
  Ds := 0.025 * Coil.CoilSize;
  Lim := 0.5 * Par.BoardSize;
  RIn := Coil.MeanRad - Coil.WireRad;
  SetLength(FX, MaxSteps + 2);  SetLength(FY, MaxSteps + 2);  SetLength(FZ, MaxSteps + 2);
  SetLength(BXs, MaxSteps + 2); SetLength(BYs, MaxSteps + 2); SetLength(BZs, MaxSteps + 2);
  SetLength(Result, Rings * Around);
  N := 0;
  for IR := 0 to Rings - 1 do
    for IA := 0 to Around - 1 do begin
      Trace(0, RIn * (IR + 0.7) / (Rings + 0.2) * Cos(2 * Pi * (IA + 0.5) / Around),
        AxisHeight + RIn * (IR + 0.7) / (Rings + 0.2) * Sin(2 * Pi * (IA + 0.5) / Around),
        1, FX, FY, FZ, NF, Closed);
      NB := 0;
      if not Closed then
        Trace(FX[0], FY[0], FZ[0], -1, BXs, BYs, BZs, NB, Closed);
      if NB > 0 then Dec(NB);   { the seed is in both }
      SetLength(Result[N].X, NB + NF);
      SetLength(Result[N].Y, NB + NF);
      SetLength(Result[N].Z, NB + NF);
      for I := 0 to NB - 1 do begin
        Result[N].X[I] := BXs[NB - I];
        Result[N].Y[I] := BYs[NB - I];
        Result[N].Z[I] := BZs[NB - I];
      end;
      for I := 0 to NF - 1 do begin
        Result[N].X[NB + I] := FX[I];
        Result[N].Y[NB + I] := FY[I];
        Result[N].Z[NB + I] := FZ[I];
      end;
      Result[N].Frac := (IR + 0.5) / Rings;
      Inc(N);
    end;
end;

end.
