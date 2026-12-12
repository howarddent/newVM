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

unit ukdvkte;

{*******************************************************************************

     demos/KdV's Chebyshev model of  u_t + 6 u u_x + u_xxx = 0  with the
     Kosloff & Tal-Ezer mapping (J. Comput. Phys. 104, 1993).

     THE MAPPING   The Chebyshev points xi_j = cos(pi j/N) crowd to
     within pi^2/(2 N^2) of each other at the ends. Take instead

         x = L g(xi),   g(xi) = arcsin(alpha xi) / arcsin(alpha),

     0 < alpha < 1. As alpha -> 1 the points x_j tend to evenly spaced
     ones; at alpha -> 0 they are the Chebyshev points. The solution is
     still one polynomial, in xi, with demos/KdV's boundary conditions
     built into the basis (u = (1-xi)^2 (1+xi) q(xi): g' is finite at
     the ends, so u_x(L) = 0 is u_xi(1) = 0). Derivatives in x come from
     those in xi by the chain rule, with x' = L g':

         u_x   = u_xi / x'
         u_xxx = u_xixixi / x'^3 - 3 x'' u_xixi / x'^4
                 + (3 x''^2 / x'^5 - x''' / x'^4) u_xi

     so the matrices are demos/KdV's M1, M3 and the matching second
     derivative in xi, scaled row by row.

     WHAT IT BUYS   The third derivative's largest eigenvalue falls from
     1e7 (N = 128, L = 20) to 9e4 at alpha = 0.99, 5e3 at 0.999 and 1e3
     at 0.9999, so explicit RK4 on the whole equation becomes possible.
     And the points move from the ends, where nothing happens, to the
     middle, where the solitons are: the space error at N = 128 falls
     from 2.5e-3 to 1e-5. The price is that functions of x are no longer
     polynomials in xi: the mapping has singularities at xi = +-1/alpha,
     which limit the accuracy for a given N as alpha -> 1 (Kosloff and
     Tal-Ezer: alpha = 1/cosh(|ln eps|/N) for accuracy eps) - not seen
     here up to 0.9999, with u ~ 0 near the ends.

     Time stepping: explicit RK4 at 0.9 of its stability limit (found
     from the eigenvalues of the linearised operator, EigDecompose),
     Lawson's integrating-factor RK4 (ukdvhybrid's ExpM), or Kaps-Rentrop
     through Derivs/Jacobn.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  SysUtils, Math, oneapi, newVM, newVMComplex, ukdvmodel, ukdvhybrid;

type
  TKdVKTEMethod = (ktExplicit, ktLawson, ktKapsRentrop);

  TKdVKTE = class
  private
    FModel: TKdVModel;
    FN: Integer;
    FL, FAlpha, FDt: Double;
    FX, FM1, FM3, FE: TVMobj;
    FXi, FW: array of Double;
    procedure Build;
    function NonLin(const u: TVMobj): TVMobj;
  public
    MatVecs, Calls: Integer;
    SetupMs: Double;
    // the model gives N, L and the exact solution
    constructor Create(AModel: TKdVModel; AAlpha: Double);
    function Initial: TVMobj;
    function Exact(t: Double): TVMobj;
    function Derivs(t: Double; const y: TVMobj): TVMobj;
    procedure Jacobn(t: Double; const y: TVMobj; out dfdx, dfdy: TVMobj);
    // the largest eigenvalue's size of the third-derivative matrix
    function SpectralRadius: Double;
    // explicit RK4's largest stable step, with 0.9 in hand
    function MaxExplicitDt: Double;
    // Lawson needs this before stepping: works out exp(-dt/2 M3)
    procedure PrepareLawson(ADt: Double);
    procedure StepExplicit(var u: TVMobj; ADt: Double);
    procedure StepLawson(var u: TVMobj);
    // (M, N-1): u at the nodes -> u at M evenly spaced x on -L .. L
    function InterpMatrix(M: Integer): TVMobj;
    function MinSpacing: Double;
    property X: TVMobj read FX;
    property Alpha: Double read FAlpha;
    property M1: TVMobj read FM1;
    property M3: TVMobj read FM3;
  end;

implementation

constructor TKdVKTE.Create(AModel: TKdVModel; AAlpha: Double);
var
  t0: QWord;
begin
  inherited Create;
  t0 := GetTickCount64;
  FModel := AModel;
  FN := AModel.Params.N; FL := AModel.Params.L;
  FAlpha := EnsureRange(AAlpha, 1e-6, 0.999999);
  Build;
  SetupMs := GetTickCount64 - t0;
end;

procedure TKdVKTE.Build;
var
  n, i, j: Integer;
  s, s1, s2, g1, g2, g3: array of Double;
  Dq, Dq2, Dq3: TVMobj;
  DP, D2P, D3P, P1, P3: PDouble;
  a, r, a1, a2, a3, c1, c2, c3: Double;
begin
  n := FN - 1;
  SetLength(FXi, n); SetLength(FW, n);
  SetLength(s, n); SetLength(s1, n); SetLength(s2, n);
  SetLength(g1, n); SetLength(g2, n); SetLength(g3, n);
  FX := TVMobj.Create(n, 1);
  a := ArcSin(FAlpha);
  for i := 0 to n - 1 do
  begin
    FXi[i] := Cos(Pi * (i + 1) / FN);
    FW[i] := Sqr(Sin(Pi * (i + 1) / FN));
    if Odd(i + 1) then FW[i] := -FW[i];
    s[i] := Sqr(1 - FXi[i]) * (1 + FXi[i]);
    s1[i] := (1 - FXi[i]) * (-1 - 3 * FXi[i]);
    s2[i] := 6 * FXi[i] - 2;
    r := 1 - Sqr(FAlpha * FXi[i]);
    g1[i] := FL * FAlpha / (a * Sqrt(r));
    g2[i] := FL * IntPower(FAlpha, 3) * FXi[i] / (a * Power(r, 1.5));
    g3[i] := FL * IntPower(FAlpha, 3) * (1 + 2 * Sqr(FAlpha * FXi[i])) / (a * Power(r, 2.5));
    FX.DataPtr[i] := FL * ArcSin(FAlpha * FXi[i]) / a;
  end;
  Dq := TVMobj.Create(n, n);
  DP := Dq.DataPtr;
  for i := 0 to n - 1 do
  begin
    DP[i * n + i] := 0;
    for j := 0 to n - 1 do
      if j <> i then
      begin
        DP[i * n + j] := (FW[j] / FW[i]) / (FXi[i] - FXi[j]);
        DP[i * n + i] := DP[i * n + i] - DP[i * n + j];
      end;
  end;
  Dq2 := MatMult(Dq, Dq);
  Dq3 := MatMult(Dq2, Dq);
  D2P := Dq2.DataPtr; D3P := Dq3.DataPtr;
  FM1 := TVMobj.Create(n, n);
  FM3 := TVMobj.Create(n, n);
  P1 := FM1.DataPtr; P3 := FM3.DataPtr;
  for i := 0 to n - 1 do
  begin
    c3 := 1 / IntPower(g1[i], 3);
    c2 := -3 * g2[i] / IntPower(g1[i], 4);
    c1 := 3 * Sqr(g2[i]) / IntPower(g1[i], 5) - g3[i] / IntPower(g1[i], 4);
    for j := 0 to n - 1 do
    begin
      // derivatives in xi of u = s q, u given at the nodes
      a1 := s[i] * DP[i * n + j];
      a2 := 2 * s1[i] * DP[i * n + j] + s[i] * D2P[i * n + j];
      a3 := 3 * s2[i] * DP[i * n + j] + 3 * s1[i] * D2P[i * n + j] + s[i] * D3P[i * n + j];
      if i = j then
      begin
        a1 := a1 + s1[i]; a2 := a2 + s2[i]; a3 := a3 + 6;
      end;
      a1 := a1 / s[j]; a2 := a2 / s[j]; a3 := a3 / s[j];
      P1[i * n + j] := a1 / g1[i];
      P3[i * n + j] := c3 * a3 + c2 * a2 + c1 * a1;
    end;
  end;
end;

function TKdVKTE.MinSpacing: Double;
var
  i: Integer;
begin
  Result := Infinity;
  for i := 1 to FX.Rows - 1 do
    Result := Min(Result, Abs(FX.DataPtr[i] - FX.DataPtr[i - 1]));
end;

function TKdVKTE.Exact(t: Double): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(FX.Rows, 1);
  for i := 0 to FX.Rows - 1 do
    Result.DataPtr[i] := FModel.ExactAt(FX.DataPtr[i], t);
end;

function TKdVKTE.Initial: TVMobj;
begin
  Result := Exact(0);
end;

function TKdVKTE.Derivs(t: Double; const y: TVMobj): TVMobj;
begin
  Inc(Calls); Inc(MatVecs, 2);
  Result := (-6.0) * (y * MatMult(FM1, y)) - MatMult(FM3, y);
end;

procedure TKdVKTE.Jacobn(t: Double; const y: TVMobj; out dfdx, dfdy: TVMobj);
var
  n, i, j: Integer;
  ux: TVMobj;
  JP, P1, P3, YP, UP: PDouble;
begin
  n := y.Rows;
  dfdx := TVMobj.Create(n, 1);
  dfdy := TVMobj.Create(n, n);
  ux := MatMult(FM1, y);
  JP := dfdy.DataPtr; P1 := FM1.DataPtr; P3 := FM3.DataPtr;
  YP := y.DataPtr; UP := ux.DataPtr;
  for i := 0 to n - 1 do
  begin
    for j := 0 to n - 1 do
      JP[i * n + j] := -6 * YP[i] * P1[i * n + j] - P3[i * n + j];
    JP[i * n + i] := JP[i * n + i] - 6 * UP[i];
  end;
end;

function TKdVKTE.SpectralRadius: Double;
var
  Ev, Vec: TVMobjZ;
  i: Integer;
begin
  EigDecompose(FM3, Ev, Vec);
  Result := 0;
  for i := 0 to Ev.Rows - 1 do
    Result := Max(Result, Hypot(Ev.DataPtr[i].re, Ev.DataPtr[i].im));
end;

function TKdVKTE.MaxExplicitDt: Double;
begin
  Result := 0.9 * 2.78 / SpectralRadius;
end;

function TKdVKTE.NonLin(const u: TVMobj): TVMobj;
begin
  Inc(MatVecs);
  Result := (u * MatMult(FM1, u)) * (-6.0);
end;

procedure TKdVKTE.StepExplicit(var u: TVMobj; ADt: Double);
var
  a, b, c, d: TVMobj;
begin
  a := Derivs(0, u);
  b := Derivs(0, u + a * (0.5 * ADt));
  c := Derivs(0, u + b * (0.5 * ADt));
  d := Derivs(0, u + c * ADt);
  u := u + (a + (b + c) * 2.0 + d) * (ADt / 6);
end;

procedure TKdVKTE.PrepareLawson(ADt: Double);
var
  t0: QWord;
begin
  t0 := GetTickCount64;
  FDt := ADt;
  FE := ExpM(FM3 * (-0.5 * ADt));
  SetupMs := SetupMs + (GetTickCount64 - t0);
end;

procedure TKdVKTE.StepLawson(var u: TVMobj);
var
  a, b, c, d, Eu: TVMobj;
begin
  Inc(MatVecs, 5);
  Eu := MatMult(FE, u);
  a := NonLin(u);
  b := NonLin(MatMult(FE, u + a * (0.5 * FDt)));
  c := NonLin(Eu + b * (0.5 * FDt));
  d := NonLin(MatMult(FE, Eu + c * FDt));
  u := MatMult(FE, Eu + MatMult(FE, a) * (FDt / 6) + (b + c) * (FDt / 3)) + d * (FDt / 6);
end;

function TKdVKTE.InterpMatrix(M: Integer): TVMobj;
var
  n, r, j, hit: Integer;
  z, sz, den, a: Double;
  c: array of Double;
  RP: PDouble;
begin
  n := FN - 1;
  SetLength(c, n);
  a := ArcSin(FAlpha);
  Result := TVMobj.Create(M, n);
  RP := Result.DataPtr;
  for r := 1 to M - 2 do
  begin
    // the xi of this x
    z := Sin((-1 + 2 * r / (M - 1)) * a) / FAlpha;
    sz := Sqr(1 - z) * (1 + z);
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
      RP[r * n + j] := sz * c[j] / (den * Sqr(1 - FXi[j]) * (1 + FXi[j]));
  end;
end;

end.
