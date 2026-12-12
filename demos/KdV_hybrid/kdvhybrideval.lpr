{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later
}

program kdvhybrideval;

{ The split steppers of ukdvhybrid against demos/KdV's Kaps-Rentrop, on
  that demo's default problem: solitons of height 2 and 0.5 started at
  x = -12 and -5 on -20 .. 20, run through their collision to t = 5.5.
  For each method: the steps, the largest error at the Chebyshev points
  against the exact two-soliton solution, and the time.

  Build:  fpc -O2 -Fu../.. -Fi../.. -Fu../KdV -Fu../Benney kdvhybrideval.lpr
  Usage:  kdvhybrideval [--n=<N>] [--l=<L>] [--t=<time>] [--mu=<uniform points>] }

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  SysUtils, Math, cblas, newVM, ukdvmodel, ukdvhybrid, newVMode, hirestimer;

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

function MaxErr(M: TKdVModel; const u: TVMobj; t: Double): Double;
var
  i: Integer;
  ex: TVMobj;
begin
  ex := M.Exact(t);
  Result := 0;
  for i := 0 to u.Rows - 1 do
    if IsNan(u.DataPtr[i]) then Exit(Infinity)
    else Result := Max(Result, Abs(u.DataPtr[i] - ex.DataPtr[i]));
end;

function Seconds: Double;
begin
  Result := Now * 86400;
end;

var
  KROpt: TODEOptions;
  KRSt: TODEStats;
  P: TKdVParams;
  M: TKdVModel;
  H: TKdVHybrid;
  u: TVMobj;
  T, dt, t0, el, hn, eps: Double;
  ns, MU, i: Integer;
  me: TKdVMethod;
  Flag: TODEStatus;
const
  Dts: array[0..5] of Double = (0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125);
  Eps_: array[0..4] of Double = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7);
begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  FormatSettings.DecimalSeparator := '.';
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  P.N := Round(Opt('n', 128)); P.L := Opt('l', 20);
  P.A1 := 2; P.A2 := 0.5; P.X1 := -12; P.X2 := -5; P.Alpha := 0;
  T := Opt('t', 5.5);
  MU := Round(Opt('mu', 2 * P.N + 1));
  M := TKdVModel.Create(P);
  Writeln(Format('N = %d, L = %g, to t = %g; uniform grid %d points', [P.N, P.L, T, MU or 1]));
  Writeln(Format('Largest |M3| column sum %.3g: explicit RK4 on everything would need dt < about %.2g, %.3g steps',
    [MatNorm1(M.M3), 2.8 / MatNorm1(M.M3) * 10, T * MatNorm1(M.M3) / 28]));
  Writeln;
  Writeln('Kaps-Rentrop (implicit, adaptive; demos/KdV''s method)');
  Writeln('  tolerance    steps   right-hand sides   error      ms');
  for i := 0 to High(Eps_) do
  begin
    eps := Eps_[i];
    u := M.InitialProfile;
    t0 := Seconds;
    KROpt := ODEOptions(eps, eps * 2.0);
    KROpt.FirstStep := 0.01; KROpt.MinStep := 1e-12; KROpt.OnStep := nil;
    Flag := Rosenbrock(@M.Derivs, @M.Jacobn, u, 0, T, KROpt, KRSt);
    hn := KRSt.NextStep;
    el := Seconds - t0;
    if Flag = odeOK then
      Writeln(Format('  %8.0e   %6s   %8d         %9.2e  %7.0f', [eps, '-', M.Calls, MaxErr(M, u, T), el * 1000]))
    else
      Writeln(Format('  %8.0e   failed', [eps]));
  end;
  for me := Low(TKdVMethod) to High(TKdVMethod) do
  begin
    Writeln;
    Writeln(KdVMethodName[me]);
    Writeln('      dt      steps   matrix-vector   FFTs     error      set-up ms   run ms');
    for i := 0 to High(Dts) do
    begin
      ns := Round(T / Dts[i]); dt := T / ns;
      H := TKdVHybrid.Create(M, me, dt, MU);
      u := M.InitialProfile;
      t0 := Seconds;
      H.Advance(u, ns);
      el := Seconds - t0;
      Writeln(Format('  %8.5f  %6d   %8d      %7d   %9.2e   %7.0f   %7.0f',
        [dt, ns, H.MatVecs, H.FFTs, MaxErr(M, u, T), H.SetupMs, el * 1000]));
      if (i = 0) and (me = kmStrangUniform) then
        Writeln(Format('    (round trip Chebyshev -> uniform -> Chebyshev of the start: %.1e)',
          [H.RoundTrip(M.InitialProfile)]));
      H.Free;
    end;
  end;
  M.Free;
end.
