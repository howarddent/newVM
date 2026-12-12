{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later
}

program kdvkteeval;

{ The Kosloff & Tal-Ezer mapped Chebyshev grid (ukdvkte) on demos/KdV's
  default problem, for several alpha: the operator's size, the smallest
  spacing, and for each stepper the steps, largest error at the nodes
  against the exact two-soliton solution and time. alpha = 0 is the
  plain Chebyshev grid.

  Build:  fpc -O2 -Fu../.. -Fi../.. -Fu../KdV -Fu../Benney kdvkteeval.lpr
  Usage:  kdvkteeval [--l=<L>] [--t=<time>] }

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  SysUtils, Math, cblas, newVM, ukdvmodel, ukdvhybrid, ukdvkte, newVMode;

function Opt(const Name: string; Def: Double): Double;
var
  i: Integer;
  s: string;
begin
  Result := Def;
  for i := 1 to ParamCount do
  begin
    s := ParamStr(i);
    if Copy(s, 1, Length(Name) + 3) = '--' + Name + '=' then
      Result := StrToFloat(Copy(s, Length(Name) + 4, MaxInt));
  end;
end;

function Secs: Double;
begin
  Result := Now * 86400;
end;

var
  P: TKdVParams;
  T: Double;

function ErrOf(K: TKdVKTE; const u: TVMobj): Double;
var
  ex: TVMobj;
  i: Integer;
begin
  ex := K.Exact(T);
  Result := 0;
  for i := 0 to u.Rows - 1 do
    if IsNan(u.DataPtr[i]) then Exit(Infinity)
    else Result := Max(Result, Abs(u.DataPtr[i] - ex.DataPtr[i]));
end;

procedure Run(N: Integer; Alpha: Double);
const
  Dts: array[0..2] of Double = (0.005, 0.0025, 0.00125);
  Tols: array[0..3] of Double = (1e-4, 1e-5, 1e-6, 1e-7);
var
  KROpt: TODEOptions;
  KRSt: TODEStats;
  M: TKdVModel;
  K: TKdVKTE;
  u: TVMobj;
  rho, dt, t0, hn: Double;
  ns, i, j: Integer;
  Flag: TODEStatus;
begin
  P.N := N;
  M := TKdVModel.Create(P);
  K := TKdVKTE.Create(M, Alpha);
  rho := K.SpectralRadius;
  Writeln(Format('N = %d, alpha = %.6g: largest eigenvalue %.3g, smallest spacing %.4f (even %.4f)',
    [N, Alpha, rho, K.MinSpacing, 2 * P.L / N]));
  dt := K.MaxExplicitDt; ns := Ceil(T / dt);
  if ns <= 300000 then
  begin
    dt := T / ns; u := K.Initial; t0 := Secs;
    for i := 1 to ns do K.StepExplicit(u, dt);
    Writeln(Format('  explicit RK4   dt %.2e  %7d steps   error %.2e   %6.0f ms', [dt, ns, ErrOf(K, u), (Secs - t0) * 1000]));
  end
  else
    Writeln(Format('  explicit RK4   dt %.2e  %7d steps   (not run)', [dt, ns]));
  for j := 0 to High(Dts) do
  begin
    ns := Round(T / Dts[j]); dt := T / ns;
    K.PrepareLawson(dt);
    u := K.Initial; t0 := Secs;
    for i := 1 to ns do K.StepLawson(u);
    Writeln(Format('  Lawson RK4     dt %.2e  %7d steps   error %.2e   %6.0f ms', [dt, ns, ErrOf(K, u), (Secs - t0) * 1000]));
  end;
  for j := 0 to High(Tols) do
  begin
    u := K.Initial; K.Calls := 0; t0 := Secs;
    KROpt := ODEOptions(Tols[j], Tols[j] * 2.0);
    KROpt.FirstStep := 0.01; KROpt.MinStep := 1e-12; KROpt.OnStep := nil;
    Flag := Rosenbrock(@K.Derivs, @K.Jacobn, u, 0, T, KROpt, KRSt);
    hn := KRSt.NextStep;
    if Flag = odeOK then
      Writeln(Format('  Kaps-Rentrop   tol %.0e  %7d rhs     error %.2e   %6.0f ms', [Tols[j], K.Calls, ErrOf(K, u), (Secs - t0) * 1000]))
    else
      Writeln(Format('  Kaps-Rentrop   tol %.0e  failed', [Tols[j]]));
  end;
  Writeln;
  K.Free; M.Free;
end;

const
  Ns: array[0..3] of Integer = (96, 128, 160, 192);
  Als: array[0..3] of Double = (0, 0.99, 0.999, 0.9999);
var
  i, j: Integer;
begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  FormatSettings.DecimalSeparator := '.';
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  P.L := Opt('l', 20);
  P.A1 := 2; P.A2 := 0.5; P.X1 := -12; P.X2 := -5; P.Alpha := 0;
  T := Opt('t', 5.5);
  Writeln(Format('Kosloff & Tal-Ezer mapped Chebyshev grid on -%g .. %g, to t = %g', [P.L, P.L, T]));
  Writeln;
  for i := 0 to High(Ns) do
    for j := 0 to High(Als) do Run(Ns[i], Als[j]);
end.
