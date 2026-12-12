{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later
}

program benneyeval;

{ The Benney equation on a non-periodic domain (ubenneygrid): plain and
  Kosloff-Tal-Ezer mapped Chebyshev grids and Fourier continuation, each
  with explicit RK4, Lawson RK4 and Kaps-Rentrop. The test is demos/
  Benney's solitary wave at Re = 4 (height 0.038, speed 1.024), started
  at x = -60 on -100 .. 100 and followed to t = 30; the error is the
  largest difference from the wave moved on by c t.

  Build:  fpc -O2 -Fu../.. -Fi../.. -Fu../Benney -Fu../KdV_hybrid -Fu../KdV benneyeval.lpr
  Usage:  benneyeval [--re=<Re>] [--t=<time>] }

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  SysUtils, Math, cblas, newVM, ubenneymodel, ubenneygrid, newVMode;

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
  P: TBenneyParams;
  W: TBenneyWave;
  T, X0: Double;

function ErrOf(G: TBenneyGrid; const v: TVMobj): Double;
var
  ex: TVMobj;
  i: Integer;
begin
  ex := W.OnGrid(G.X, X0 + W.Speed * T);
  Result := 0;
  for i := 0 to v.Rows - 1 do
    if IsNan(v.DataPtr[i]) then Exit(Infinity)
    else Result := Max(Result, Abs(v.DataPtr[i] - ex.DataPtr[i]));
end;

procedure Run(Kind: TBenneyGridKind; N: Integer; Alpha: Double);
const
  Dts: array[0..2] of Double = (0.2, 0.1, 0.05);
  Tols: array[0..2] of Double = (1e-4, 1e-6, 1e-8);
var
  KROpt: TODEOptions;
  KRSt: TODEStats;
  G: TBenneyGrid;
  v: TVMobj;
  rho, dt, t0, hn: Double;
  ns, i, j, k: Integer;
  Flag: TODEStatus;
begin
  P.N := N;
  G := TBenneyGrid.Create(P, Kind, Alpha);
  rho := G.SpectralRadius;
  if Kind = bgFC then
    Writeln(Format('Fourier continuation, %d points: largest eigenvalue %.3g, spacing %.3f',
      [N + 1, rho, G.MinSpacing]))
  else if Alpha > 0 then
    Writeln(Format('Mapped Chebyshev, N = %d, alpha = %.6g: largest eigenvalue %.3g, smallest spacing %.3f',
      [N, Alpha, rho, G.MinSpacing]))
  else
    Writeln(Format('Chebyshev, N = %d: largest eigenvalue %.3g, smallest spacing %.4f', [N, rho, G.MinSpacing]));
  // explicit: at the limit, and at a quarter of it
  for k := 0 to 1 do
  begin
    dt := G.MaxExplicitDt;
    if k = 1 then dt := dt / 4;
    ns := Ceil(T / dt);
    if ns > 200000 then
    begin
      Writeln(Format('  explicit RK4   dt %.2e  %7d steps   (not run)', [dt, ns]));
      Break;
    end;
    dt := T / ns; v := W.OnGrid(G.X, X0); G.FixBC(v); t0 := Secs;
    for i := 1 to ns do G.StepExplicit(v, dt);
    Writeln(Format('  explicit RK4   dt %.2e  %7d steps   error %.2e   %6.0f ms', [dt, ns, ErrOf(G, v), (Secs - t0) * 1000]));
  end;
  for j := 0 to High(Dts) do
  begin
    ns := Round(T / Dts[j]); dt := T / ns;
    G.PrepareLawson(dt);
    v := W.OnGrid(G.X, X0); G.FixBC(v); t0 := Secs;
    for i := 1 to ns do G.StepLawson(v);
    Writeln(Format('  Lawson RK4     dt %.2e  %7d steps   error %.2e   %6.0f ms', [dt, ns, ErrOf(G, v), (Secs - t0) * 1000]));
  end;
  for j := 0 to High(Tols) do
  begin
    v := W.OnGrid(G.X, X0); G.FixBC(v); G.Calls := 0; t0 := Secs;
    Flag := odeOK;
    // in ten parts: OdeInt allows 1000 steps a call
    hn := 0.01;
    for k := 1 to 10 do
      if Flag = odeOK then
        KROpt := ODEOptions(Tols[j], Tols[j] * W.Height);
        KROpt.FirstStep := hn; KROpt.MinStep := 1e-12; KROpt.OnStep := nil;
        Flag := Rosenbrock(@G.Derivs, @G.Jacobn, v, T * (k - 1) / 10, T * k / 10, KROpt, KRSt);
        hn := KRSt.NextStep;
    G.FixBC(v);
    if Flag = odeOK then
      Writeln(Format('  Kaps-Rentrop   tol %.0e  %7d rhs     error %.2e   %6.0f ms', [Tols[j], G.Calls, ErrOf(G, v), (Secs - t0) * 1000]))
    else
      Writeln(Format('  Kaps-Rentrop   tol %.0e  failed', [Tols[j]]));
  end;
  Writeln;
  G.Free;
end;

begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  FormatSettings.DecimalSeparator := '.';
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  P := DefaultBenneyParams;
  P.Re := Opt('re', 4);
  T := Opt('t', 30);
  X0 := -60;
  W := TBenneyWave.Create(P);
  if not W.Found then begin Writeln('no solitary wave: ', W.Msg); Halt(1); end;
  Writeln(Format('Benney equation, Re = %g, on -%g .. %g, flat film at both ends', [P.Re, P.Ax, P.Ax]));
  Writeln(Format('Solitary wave: height %.4f, speed %.5f, width %.1f; from x = %g to t = %g', [W.Height, W.Speed, W.Width, X0, T]));
  Writeln;
  Run(bgCheb, 128, 0);
  Run(bgCheb, 192, 0);
  Run(bgCheb, 192, 0.99);
  Run(bgCheb, 256, 0.99);
  Run(bgCheb, 256, 0.999);
  Run(bgCheb, 384, 0.999);
  Run(bgFC, 256, 0);
  Run(bgFC, 384, 0);
  Run(bgFC, 512, 0);
end.
