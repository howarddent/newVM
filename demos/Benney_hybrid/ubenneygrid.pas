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

unit ubenneygrid;

{*******************************************************************************

     The 1-D Benney equation of demos/Benney (ubenneymodel has it and its
     parameters),

       h_t + h^2 h_x + eps [ (a h^6 - b h^3) h_x + c h^3 h_xxx ]_x = 0,
       a = 2 Re/5,  b = cot(theta)/3,  c = We eps^2/3,

     on a NON-PERIODIC domain -Ax .. Ax, where demos/Benney is periodic:
     the film is flat at both ends,

       h = 1 and h_x = 0 at x = -Ax and x = Ax

     (four conditions for a fourth-order equation). The unknown is
     v = h - 1. Three grids:

     CHEBYSHEV (bgCheb, Alpha = 0)   one polynomial, the conditions built
     into the basis as in demos/KdV: v = (1 - xi^2)^2 q(xi), q through
     the N - 1 interior points xi_j = cos(pi j/N), barycentric weights
     (-1)^j sin^2(pi j/N). The fourth derivative's matrix has entries
     ~N^8/Ax^4: 6e6 times the equation's coefficient at N = 256 - and it
     is too badly rounded to use by then.

     MAPPED CHEBYSHEV (bgCheb, Alpha > 0)   Kosloff & Tal-Ezer:
     x = Ax asin(alpha xi)/asin(alpha). The same polynomial in xi; with
     p = dxi/dx = asin(alpha) sqrt(1 - alpha^2 xi^2)/(Ax alpha) the x
     derivatives are (' = d/dxi)

       D1 = p d
       D2 = p^2 d2 + p p' d
       D3 = p^3 d3 + 3 p^2 p' d2 + (p p'^2 + p^2 p'') d
       D4 = p^4 d4 + 6 p^3 p' d3 + (7 p^2 p'^2 + 4 p^3 p'') d2
            + (p p'^3 + 4 p^2 p' p'' + p^3 p''') d .

     Alpha too near 1 for the N gives the operator a spurious unstable
     eigenvalue (+1.8 at alpha = 0.9999, N = 256): the mapping's
     singularities at xi = +-1/alpha come too close to be resolved.
     0.999 is safe from N = 256.

     FOURIER CONTINUATION (bgFC)   N + 1 evenly spaced points, FC(Gram)
     derivatives as demos/KdV_hybrid's ukdvfc (the same tables). The
     conditions: v = 0 at the two end points, and v_x = 0 through the
     points next to them, v[1] = v[2]/4 and v[N-1] = v[N-2]/4.

     Each grid ends up as four matrices M[1..4], v -> its x derivatives,
     so the right-hand side (Derivs), its analytic Jacobian (Jacobn) and
     the steppers are common:

       Kaps-Rentrop   through Derivs/Jacobn (ukapsrentrop's OdeInt);
       explicit RK4   at 0.8 of the stability limit of the equation
                      linearised about the flat film (MaxExplicitDt);
       Lawson RK4     that linear part, v_t = -v_x - eps[(a - b) v_xx +
                      c v_xxxx], advanced exactly by a matrix exponential
                      and the rest by RK4 (see KdV_hybrid's ukdvhybrid).

     ETDRK4 (Cox & Matthews 2002)   exponential time differencing, the
     other way of using the exact linear solution. With the equation
     v_t = L v + N(v), the exact step is

       v(t + dt) = e^(dt L) v + integral_0^dt e^((dt - s) L) N(v(t + s)) ds.

     Lawson's method applies RK4 to the transformed equation, which
     amounts to treating e^(-sL) N as a polynomial in s; ETD treats N
     alone as a polynomial in s and integrates the exponential against it
     exactly. The integrals are the functions

       phi_1(z) = (e^z - 1)/z,   phi_2 = (e^z - 1 - z)/z^2,
       phi_3 = (e^z - 1 - z - z^2/2)/z^3

     of z = dt L, and the step is, with E = e^z, E2 = e^(z/2),
     Q = (dt/2) phi_1(z/2),

       a = E2 v + Q N(v)
       b = E2 v + Q N(a)
       c = E2 a + Q (2 N(b) - N(v))
       v <- E v + dt [ (phi_1 - 3 phi_2 + 4 phi_3) N(v)
                       + 2 (phi_2 - 2 phi_3) (N(a) + N(b))
                       + (4 phi_3 - phi_2) N(c) ].

     Where the linear part decays fast (dt |lambda| large) Lawson damps
     the nonlinear term's contribution to nothing, e^(dt lambda) N, where
     the true answer is -N/lambda; ETD gets that right, so its error
     constant is smaller and it keeps a constant solution of
     L v + N = 0 exactly.

     The phi functions cancel badly if formed from their formulas.
     Kassam & Trefethen's remedy is a contour integral; here they come
     from one matrix exponential instead (PhiFunctions): for

       W = [ A I 0 0 ]
           [ 0 0 I 0 ]
           [ 0 0 0 I ]
           [ 0 0 0 0 ]      e^W has first block row  e^A, phi_1(A),
                                                     phi_2(A), phi_3(A).

     On an even grid the equation is hardly stiff at all: the linear
     part's largest eigenvalue is eps c (pi/dx)^4, 22 at 513 points on
     -100 .. 100, against 1e10 for the plain Chebyshev grid.

     TBenneyWave is the reference: demos/Benney's solitary wave, found
     on its periodic grid and evaluated anywhere by its Fourier series.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, oneapi, newVM, newVMComplex, ubenneymodel;

type
  TBenneyGridKind = (bgCheb, bgFC);

  TBenneyGrid = class
  private
    FP: TBenneyParams;
    FKind: TBenneyGridKind;
    FAlpha: Double;
    FNU: Integer;                  // unknowns
    FA, FB, FC: Double;            // the equation's a, b, c
    FXi, FW: array of Double;      // Chebyshev: nodes and barycentric weights
    FE: TVMobj;
    FLawsonDt: Double;
    FLin: TVMobj;
    FEtdDt: Double;
    FEt, FEt2, FQ, FF1, FF2, FF3: TVMobj;
    // exp(A) and phi_1..phi_Count(A), from one exponential - see ETDRK4
    procedure PhiFunctions(const A: TVMobj; Count: Integer; out Ex: TVMobj;
      out Phi: array of TVMobj);
    procedure BuildCheb;
    procedure BuildFC;
    function NonLin(const v: TVMobj): TVMobj;
  public
    X: TVMobj;                     // (NU, 1)
    M: array[1..4] of TVMobj;      // v -> d^k v/dx^k at the points
    Calls, MatVecs: Integer;
    SetupMs: Double;
    // P.N: the polynomial order (Chebyshev) or the number of intervals (FC)
    constructor Create(const P: TBenneyParams; AKind: TBenneyGridKind; AAlpha: Double);
    // v = h - 1 throughout
    function Derivs(t: Double; const y: TVMobj): TVMobj;
    procedure Jacobn(t: Double; const y: TVMobj; out dfdx, dfdy: TVMobj);
    function Linear: TVMobj;       // the operator linearised about v = 0
    function SpectralRadius: Double;
    function MaxExplicitDt: Double;
    procedure FixBC(var v: TVMobj);    // FC: the end values from the conditions
    procedure StepExplicit(var v: TVMobj; Dt: Double);
    procedure PrepareLawson(Dt: Double);
    procedure StepLawson(var v: TVMobj);
    procedure PrepareETD(Dt: Double);
    procedure StepETD(var v: TVMobj);
    // demos/Benney's starting bump(s), as v
    function Bump: TVMobj;
    // (MD, NU): v at the points -> v at MD evenly spaced x on -Ax .. Ax
    // (Chebyshev: the polynomial itself; FC: linear between the points)
    function InterpMatrix(MD: Integer): TVMobj;
    function MinSpacing: Double;
    property Params: TBenneyParams read FP;
    property Kind: TBenneyGridKind read FKind;
    property Alpha: Double read FAlpha;
    property Unknowns: Integer read FNU;
  end;

  TBenneyWave = class
  private
    FRe, FIm, FK: array of Double;
    FAx: Double;
  public
    Speed, Height, Width: Double;
    Found: Boolean;
    Msg: string;
    // the solitary wave at P.Re, on a periodic grid of NPer points
    constructor Create(const P: TBenneyParams; NPer: Integer = 512);
    // v = H(x - x0) - 1 at one x, and at a column of them
    function At(x, x0: Double): Double;
    function OnGrid(const Xs: TVMobj; x0: Double): TVMobj;
  end;

implementation

uses ukdvhybrid;   // ExpM

{$I ../KdV_hybrid/fcgram.inc}

{ TBenneyGrid }

constructor TBenneyGrid.Create(const P: TBenneyParams; AKind: TBenneyGridKind; AAlpha: Double);
var
  t0: QWord;
begin
  inherited Create;
  t0 := GetTickCount64;
  FP := P; FKind := AKind;
  FAlpha := EnsureRange(AAlpha, 0, 0.999999);
  FA := 0.4 * P.Re;
  FB := 1 / (3 * Tan(P.Theta));
  FC := P.We * Sqr(P.Eps) / 3;
  if AKind = bgCheb then BuildCheb else BuildFC;
  SetupMs := GetTickCount64 - t0;
end;

procedure TBenneyGrid.BuildCheb;
var
  n, i, j, k: Integer;
  s, s1, s2, s3: array of Double;
  Dq, D2, D3, D4: TVMobj;
  P1, P2, P3, P4: PDouble;
  a1, a2, a3, a4, kk, r, p, pd, pdd, pddd, Ax: Double;
  c: array[1..4, 1..4] of Double;
begin
  n := FP.N - 1; FNU := n; Ax := FP.Ax;
  SetLength(FXi, n); SetLength(FW, n);
  SetLength(s, n); SetLength(s1, n); SetLength(s2, n); SetLength(s3, n);
  X := TVMobj.Create(n, 1);
  for i := 0 to n - 1 do
  begin
    FXi[i] := Cos(Pi * (i + 1) / FP.N);
    FW[i] := Sqr(Sin(Pi * (i + 1) / FP.N));
    if Odd(i + 1) then FW[i] := -FW[i];
    s[i] := Sqr(1 - Sqr(FXi[i]));
    s1[i] := -4 * FXi[i] * (1 - Sqr(FXi[i]));
    s2[i] := 12 * Sqr(FXi[i]) - 4;
    s3[i] := 24 * FXi[i];            // and s'''' = 24
    if FAlpha > 0 then
      X.DataPtr[i] := Ax * ArcSin(FAlpha * FXi[i]) / ArcSin(FAlpha)
    else
      X.DataPtr[i] := Ax * FXi[i];
  end;
  Dq := TVMobj.Create(n, n);
  P1 := Dq.DataPtr;
  for i := 0 to n - 1 do
  begin
    P1[i * n + i] := 0;
    for j := 0 to n - 1 do
      if j <> i then
      begin
        P1[i * n + j] := (FW[j] / FW[i]) / (FXi[i] - FXi[j]);
        P1[i * n + i] := P1[i * n + i] - P1[i * n + j];
      end;
  end;
  D2 := MatMult(Dq, Dq); D3 := MatMult(D2, Dq); D4 := MatMult(D2, D2);
  P2 := D2.DataPtr; P3 := D3.DataPtr; P4 := D4.DataPtr;
  for k := 1 to 4 do M[k] := TVMobj.Create(n, n);
  for i := 0 to n - 1 do
  begin
    // c[k, m]: the coefficient of d^m/dxi^m in d^k/dx^k
    FillChar(c, SizeOf(c), 0);
    if FAlpha > 0 then
    begin
      kk := ArcSin(FAlpha) / (Ax * FAlpha);
      r := 1 - Sqr(FAlpha * FXi[i]);
      p := kk * Sqrt(r);
      pd := -kk * Sqr(FAlpha) * FXi[i] / Sqrt(r);
      pdd := -kk * Sqr(FAlpha) / Power(r, 1.5);
      pddd := -3 * kk * IntPower(FAlpha, 4) * FXi[i] / Power(r, 2.5);
    end
    else
    begin
      p := 1 / Ax; pd := 0; pdd := 0; pddd := 0;
    end;
    c[1, 1] := p;
    c[2, 2] := p * p;           c[2, 1] := p * pd;
    c[3, 3] := p * p * p;       c[3, 2] := 3 * p * p * pd;
    c[3, 1] := p * pd * pd + p * p * pdd;
    c[4, 4] := IntPower(p, 4);  c[4, 3] := 6 * p * p * p * pd;
    c[4, 2] := 7 * p * p * pd * pd + 4 * p * p * p * pdd;
    c[4, 1] := p * pd * pd * pd + 4 * p * p * pd * pdd + p * p * p * pddd;
    for j := 0 to n - 1 do
    begin
      // xi derivatives of v = s q, v given at the points
      a1 := s[i] * P1[i * n + j];
      a2 := 2 * s1[i] * P1[i * n + j] + s[i] * P2[i * n + j];
      a3 := 3 * s2[i] * P1[i * n + j] + 3 * s1[i] * P2[i * n + j] + s[i] * P3[i * n + j];
      a4 := 4 * s3[i] * P1[i * n + j] + 6 * s2[i] * P2[i * n + j] + 4 * s1[i] * P3[i * n + j]
        + s[i] * P4[i * n + j];
      if i = j then
      begin
        a1 := a1 + s1[i]; a2 := a2 + s2[i]; a3 := a3 + s3[i]; a4 := a4 + 24;
      end;
      a1 := a1 / s[j]; a2 := a2 / s[j]; a3 := a3 / s[j]; a4 := a4 / s[j];
      M[1].DataPtr[i * n + j] := c[1, 1] * a1;
      M[2].DataPtr[i * n + j] := c[2, 2] * a2 + c[2, 1] * a1;
      M[3].DataPtr[i * n + j] := c[3, 3] * a3 + c[3, 2] * a2 + c[3, 1] * a1;
      M[4].DataPtr[i * n + j] := c[4, 4] * a4 + c[4, 3] * a3 + c[4, 2] * a2 + c[4, 1] * a1;
    end;
  end;
end;

procedure TBenneyGrid.BuildFC;
var
  n, mm, i, j, k, mc: Integer;
  h, s, f, re: Double;
  Ext, R: TVMobj;
  Z, W: TVMobjZ;
  e: array of Double;
  cr, cl: array[0..FCd - 1] of Double;
  Q: PDouble;
  PZ, PW: PComplex16;
begin
  n := FP.N + 1; FNU := n;
  mm := n + FCC;
  h := 2 * FP.Ax / FP.N;
  X := TVMobj.Create(n, 1);
  for i := 0 to n - 1 do X.DataPtr[i] := -FP.Ax + i * h;
  for k := 1 to 4 do M[k] := TVMobj.Create(n, n);
  SetLength(e, n);
  for j := 0 to n - 1 do
  begin
    // the unit vector with the boundary conditions applied
    for i := 0 to n - 1 do e[i] := 0;
    e[j] := 1;
    e[0] := 0; e[n - 1] := 0;
    e[1] := 0.25 * e[2]; e[n - 2] := 0.25 * e[n - 3];
    Ext := TVMobj.Create(mm, 1);
    Q := Ext.DataPtr;
    Move(e[0], Q^, n * SizeOf(Double));
    for k := 0 to FCd - 1 do
    begin
      cr[k] := 0; cl[k] := 0;
      for i := 0 to FCd - 1 do
      begin
        cr[k] := cr[k] + FCQ[i, k] * e[n - FCd + i];
        cl[k] := cl[k] + FCQ[i, k] * e[FCd - 1 - i];
      end;
    end;
    for mc := 0 to FCC - 1 do
    begin
      s := 0;
      for k := 0 to FCd - 1 do
        s := s + FCA[mc, k] * cr[k] + FCA[FCC - 1 - mc, k] * cl[k];
      Q[n + mc] := s;
    end;
    Z := FFT_R2C(Ext);
    PZ := Z.DataPtr;
    for k := 1 to 4 do
    begin
      W := CopyObjZ(Z);
      PW := W.DataPtr;
      for i := 0 to mm div 2 do
      begin
        f := IntPower(2 * Pi * i / (mm * h), k);
        // (i w)^k: i, -1, -i, 1 times w^k
        case k of
          1: begin re := PZ[i].re; PW[i].re := -f * PZ[i].im; PW[i].im := f * re; end;
          2: begin PW[i].re := -f * PZ[i].re; PW[i].im := -f * PZ[i].im; end;
          3: begin re := PZ[i].re; PW[i].re := f * PZ[i].im; PW[i].im := -f * re; end;
          4: begin PW[i].re := f * PZ[i].re; PW[i].im := f * PZ[i].im; end;
        end;
      end;
      R := FFT_C2R(W, mm);
      for i := 2 to n - 3 do
        M[k].DataPtr[i * n + j] := R.DataPtr[i];
    end;
  end;
end;

procedure TBenneyGrid.FixBC(var v: TVMobj);
var
  P: PDouble;
begin
  if FKind <> bgFC then Exit;
  P := v.DataPtr;
  P[0] := 0; P[FNU - 1] := 0;
  P[1] := 0.25 * P[2]; P[FNU - 2] := 0.25 * P[FNU - 3];
end;

function TBenneyGrid.Derivs(t: Double; const y: TVMobj): TVMobj;
var
  d1, d2, d3, d4: TVMobj;
  i: Integer;
  h, h2, h3, e: Double;
  Y_, P1, P2, P3, P4, R: PDouble;
begin
  Inc(Calls); Inc(MatVecs, 4);
  d1 := MatMult(M[1], y); d2 := MatMult(M[2], y);
  d3 := MatMult(M[3], y); d4 := MatMult(M[4], y);
  Result := TVMobj.Create(FNU, 1);
  Y_ := y.DataPtr; R := Result.DataPtr;
  P1 := d1.DataPtr; P2 := d2.DataPtr; P3 := d3.DataPtr; P4 := d4.DataPtr;
  e := FP.Eps;
  for i := 0 to FNU - 1 do
  begin
    h := 1 + Y_[i]; h2 := h * h; h3 := h2 * h;
    R[i] := -h2 * P1[i] - e * ((6 * FA * h3 * h2 - 3 * FB * h2) * P1[i] * P1[i]
      + (FA * h3 * h3 - FB * h3) * P2[i] + 3 * FC * h2 * P1[i] * P3[i] + FC * h3 * P4[i]);
  end;
end;

procedure TBenneyGrid.Jacobn(t: Double; const y: TVMobj; out dfdx, dfdy: TVMobj);
var
  d1, d2, d3, d4: TVMobj;
  i, j, n: Integer;
  h, h2, h3, e, c0, c1, c2, c3, c4: Double;
  Y_, P1, P2, P3, P4, JP, Q1, Q2, Q3, Q4: PDouble;
begin
  n := FNU;
  dfdx := TVMobj.Create(n, 1);
  dfdy := TVMobj.Create(n, n);
  d1 := MatMult(M[1], y); d2 := MatMult(M[2], y);
  d3 := MatMult(M[3], y); d4 := MatMult(M[4], y);
  Y_ := y.DataPtr; JP := dfdy.DataPtr;
  P1 := d1.DataPtr; P2 := d2.DataPtr; P3 := d3.DataPtr; P4 := d4.DataPtr;
  Q1 := M[1].DataPtr; Q2 := M[2].DataPtr; Q3 := M[3].DataPtr; Q4 := M[4].DataPtr;
  e := FP.Eps;
  for i := 0 to n - 1 do
  begin
    h := 1 + Y_[i]; h2 := h * h; h3 := h2 * h;
    c0 := -2 * h * P1[i] - e * ((30 * FA * h2 * h2 - 6 * FB * h) * P1[i] * P1[i]
      + (6 * FA * h3 * h2 - 3 * FB * h2) * P2[i] + 6 * FC * h * P1[i] * P3[i] + 3 * FC * h2 * P4[i]);
    c1 := -h2 - e * (2 * (6 * FA * h3 * h2 - 3 * FB * h2) * P1[i] + 3 * FC * h2 * P3[i]);
    c2 := -e * (FA * h3 * h3 - FB * h3);
    c3 := -e * 3 * FC * h2 * P1[i];
    c4 := -e * FC * h3;
    for j := 0 to n - 1 do
      JP[i * n + j] := c1 * Q1[i * n + j] + c2 * Q2[i * n + j] + c3 * Q3[i * n + j] + c4 * Q4[i * n + j];
    if (FKind = bgCheb) or ((i >= 2) and (i <= n - 3)) then
      JP[i * n + i] := JP[i * n + i] + c0;
  end;
end;

function TBenneyGrid.Linear: TVMobj;
begin
  if FLin.Rows = 0 then
    FLin := -(M[1] + (M[2] * (FA - FB) + M[4] * FC) * FP.Eps);
  Result := FLin;
end;

function TBenneyGrid.SpectralRadius: Double;
var
  Ev, Vec: TVMobjZ;
  i: Integer;
begin
  EigDecompose(Linear, Ev, Vec);
  Result := 0;
  for i := 0 to Ev.Rows - 1 do
    Result := Max(Result, Hypot(Ev.DataPtr[i].re, Ev.DataPtr[i].im));
end;

function TBenneyGrid.MaxExplicitDt: Double;
begin
  Result := 0.8 * 2.78 / SpectralRadius;
end;

procedure TBenneyGrid.StepExplicit(var v: TVMobj; Dt: Double);
var
  a, b, c, d: TVMobj;
begin
  a := Derivs(0, v);
  b := Derivs(0, v + a * (0.5 * Dt));
  c := Derivs(0, v + b * (0.5 * Dt));
  d := Derivs(0, v + c * Dt);
  v := v + (a + (b + c) * 2.0 + d) * (Dt / 6);
  FixBC(v);
end;

procedure TBenneyGrid.PrepareLawson(Dt: Double);
var
  t0: QWord;
begin
  t0 := GetTickCount64;
  FLawsonDt := Dt;
  FE := ExpM(Linear * (0.5 * Dt));
  SetupMs := SetupMs + (GetTickCount64 - t0);
end;

function TBenneyGrid.NonLin(const v: TVMobj): TVMobj;
begin
  Inc(MatVecs);
  Result := Derivs(0, v) - MatMult(FLin, v);
end;

procedure TBenneyGrid.StepLawson(var v: TVMobj);
var
  a, b, c, d, Ev: TVMobj;
  Dt: Double;
begin
  Dt := FLawsonDt;
  Inc(MatVecs, 5);
  Ev := MatMult(FE, v);
  a := NonLin(v);
  b := NonLin(MatMult(FE, v + a * (0.5 * Dt)));
  c := NonLin(Ev + b * (0.5 * Dt));
  d := NonLin(MatMult(FE, Ev + c * Dt));
  v := MatMult(FE, Ev + MatMult(FE, a) * (Dt / 6) + (b + c) * (Dt / 3)) + d * (Dt / 6);
  FixBC(v);
end;

procedure TBenneyGrid.PhiFunctions(const A: TVMobj; Count: Integer; out Ex: TVMobj;
  out Phi: array of TVMobj);
var
  n, b, i, k, big: Integer;
  W, R: TVMobj;
  WP: PDouble;
begin
  n := A.Rows;
  b := Count + 1;
  big := b * n;
  W := TVMobj.Create(big, big);
  WP := W.DataPtr;
  for i := 0 to n - 1 do
  begin
    Move(A.DataPtr[i * n], WP[i * big], n * SizeOf(Double));
    for k := 0 to Count - 1 do
      WP[(k * n + i) * big + (k + 1) * n + i] := 1;
  end;
  R := ExpM(W);
  Ex := SubMatrix(R, 0, 0, n, n);
  for k := 1 to Count do
    Phi[k - 1] := SubMatrix(R, 0, k * n, n, n);
end;

procedure TBenneyGrid.PrepareETD(Dt: Double);
var
  t0: QWord;
  Ph: array[0..2] of TVMobj;
  P1: array[0..0] of TVMobj;
begin
  t0 := GetTickCount64;
  FEtdDt := Dt;
  PhiFunctions(Linear * Dt, 3, FEt, Ph);
  FF1 := (Ph[0] - Ph[1] * 3.0 + Ph[2] * 4.0) * Dt;
  FF2 := (Ph[1] - Ph[2] * 2.0) * (2 * Dt);       // the 2 of 2 f2 (Na + Nb)
  FF3 := (Ph[2] * 4.0 - Ph[1]) * Dt;
  PhiFunctions(Linear * (0.5 * Dt), 1, FEt2, P1);
  FQ := P1[0] * (0.5 * Dt);
  SetupMs := SetupMs + (GetTickCount64 - t0);
end;

procedure TBenneyGrid.StepETD(var v: TVMobj);
var
  Nv, Na, Nb, Nc, a, b, c, E2v: TVMobj;
begin
  Inc(MatVecs, 10);
  Nv := NonLin(v);
  E2v := MatMult(FEt2, v);
  a := E2v + MatMult(FQ, Nv);
  Na := NonLin(a);
  b := E2v + MatMult(FQ, Na);
  Nb := NonLin(b);
  c := MatMult(FEt2, a) + MatMult(FQ, Nb * 2.0 - Nv);
  Nc := NonLin(c);
  v := MatMult(FEt, v) + MatMult(FF1, Nv) + MatMult(FF2, Na + Nb) + MatMult(FF3, Nc);
  FixBC(v);
end;

function TBenneyGrid.Bump: TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(FNU, 1);
  for i := 0 to FNU - 1 do
    Result.DataPtr[i] := FP.Amp * Exp(-0.4 * Sqr(X.DataPtr[i] + FP.Ax - 15))
      + FP.Amp2 * Exp(-0.4 * Sqr(X.DataPtr[i] + FP.Ax - 35));
  FixBC(Result);
end;

function TBenneyGrid.MinSpacing: Double;
var
  i: Integer;
begin
  Result := Infinity;
  for i := 1 to FNU - 1 do
    Result := Min(Result, Abs(X.DataPtr[i] - X.DataPtr[i - 1]));
end;

function TBenneyGrid.InterpMatrix(MD: Integer): TVMobj;
var
  n, r, j, hit, i0: Integer;
  z, sz, den, xx, f, h: Double;
  c: array of Double;
  RP: PDouble;
begin
  n := FNU;
  Result := TVMobj.Create(MD, n);
  RP := Result.DataPtr;
  if FKind = bgFC then
  begin
    h := 2 * FP.Ax / (n - 1);
    for r := 0 to MD - 1 do
    begin
      xx := 2 * FP.Ax * r / (MD - 1) / h;
      i0 := Min(Trunc(xx), n - 2);
      f := xx - i0;
      RP[r * n + i0] := 1 - f;
      RP[r * n + i0 + 1] := f;
    end;
    Exit;
  end;
  SetLength(c, n);
  for r := 1 to MD - 2 do
  begin
    z := -1 + 2 * r / (MD - 1);
    if FAlpha > 0 then z := Sin(z * ArcSin(FAlpha)) / FAlpha;
    sz := Sqr(1 - z * z);
    hit := -1;
    for j := 0 to n - 1 do
      if Abs(z - FXi[j]) < 1e-14 then hit := j;
    if hit >= 0 then
    begin
      RP[r * n + hit] := 1;
      Continue;
    end;
    den := 0;
    for j := 0 to n - 1 do
    begin
      c[j] := FW[j] / (z - FXi[j]);
      den := den + c[j];
    end;
    for j := 0 to n - 1 do
      RP[r * n + j] := sz * c[j] / (den * Sqr(1 - Sqr(FXi[j])));
  end;
end;

{ TBenneyWave }

constructor TBenneyWave.Create(const P: TBenneyParams; NPer: Integer);
var
  Q: TBenneyParams;
  Mo: TBenneyModel;
  H: TVMobj;
  Z: TVMobjZ;
  i, nc: Integer;
begin
  inherited Create;
  Q := P; Q.N := NPer; Q.ScaleByLength := True;
  Mo := TBenneyModel.Create(Q);
  try
    Found := Mo.SolitaryWave(H, Speed, Height, Width, Msg);
    if not Found then Exit;
    for i := 0 to NPer - 1 do H.DataPtr[i] := H.DataPtr[i] - 1;
    Z := FFT_R2C(H);
    nc := NPer div 2 + 1;
    SetLength(FRe, nc); SetLength(FIm, nc); SetLength(FK, nc);
    for i := 0 to nc - 1 do
    begin
      FK[i] := Pi * i / Q.Ax;
      FRe[i] := 2 * Z.DataPtr[i].re / NPer;
      FIm[i] := 2 * Z.DataPtr[i].im / NPer;
    end;
    FRe[0] := 0.5 * FRe[0]; FIm[0] := 0;
    FRe[nc - 1] := 0.5 * FRe[nc - 1]; FIm[nc - 1] := 0.5 * FIm[nc - 1];
    FAx := Q.Ax;         // the periodic grid starts at -Ax
  finally
    Mo.Free;
  end;
end;

function TBenneyWave.At(x, x0: Double): Double;
var
  i: Integer;
  a: Double;
begin
  Result := FRe[0];
  for i := 1 to High(FK) do
  begin
    a := FK[i] * (x - x0 + FAx);
    Result := Result + FRe[i] * Cos(a) - FIm[i] * Sin(a);
  end;
end;

function TBenneyWave.OnGrid(const Xs: TVMobj; x0: Double): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(Xs.Rows, 1);
  for i := 0 to Xs.Rows - 1 do
    Result.DataPtr[i] := At(Xs.DataPtr[i], x0);
end;

end.
