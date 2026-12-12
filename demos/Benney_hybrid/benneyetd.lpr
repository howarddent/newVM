{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later
}

program benneyetd;

{ Lawson RK4 against ETDRK4 (ubenneygrid) on benneyeval's test: the
  Benney solitary wave at Re = 4 from x = -60 to t = 30. With --amp=<A>
  the start is instead a Gaussian bump of that height at x = -60, which
  has no exact solution: the reference is then ETDRK4 at dt = 0.0125.

  Build:  fpc -O2 -Fu../.. -Fi../.. -Fu../Benney -Fu../KdV_hybrid -Fu../KdV benneyetd.lpr }

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  SysUtils, Math, cblas, newVM, ubenneymodel, ubenneygrid;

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
  T, X0, Amp: Double;

function Start(G: TBenneyGrid): TVMobj;
var
  i: Integer;
begin
  if Amp = 0 then
    Result := W.OnGrid(G.X, X0)
  else
  begin
    Result := TVMobj.Create(G.Unknowns, 1);
    for i := 0 to G.Unknowns - 1 do
      Result.DataPtr[i] := Amp * Exp(-0.05 * Sqr(G.X.DataPtr[i] - X0));
  end;
  G.FixBC(Result);
end;

function Diff(const a, b: TVMobj): Double;
var
  i: Integer;
begin
  Result := 0;
  for i := 0 to a.Rows - 1 do
    if IsNan(a.DataPtr[i]) then Exit(Infinity)
    else Result := Max(Result, Abs(a.DataPtr[i] - b.DataPtr[i]));
end;

procedure Run(Kind: TBenneyGridKind; N: Integer; Alpha: Double);
const
  Dts: array[0..5] of Double = (1.6, 0.8, 0.4, 0.2, 0.1, 0.05);
var
  G: TBenneyGrid;
  v, Ref: TVMobj;
  dt, t0, eL, eE, mL, mE, sL, sE: Double;
  ns, i, j: Integer;
begin
  P.N := N;
  G := TBenneyGrid.Create(P, Kind, Alpha);
  if Kind = bgFC then Writeln(Format('Fourier continuation, %d points', [N + 1]))
  else if Alpha > 0 then Writeln(Format('Mapped Chebyshev, N = %d, alpha = %.6g', [N, Alpha]))
  else Writeln(Format('Chebyshev, N = %d', [N]));
  // the reference: the time-converged solution on this grid
  ns := Round(T / 0.0125); G.PrepareETD(T / ns);
  Ref := Start(G);
  for i := 1 to ns do G.StepETD(Ref);
  if Amp = 0 then
    Writeln(Format('  space error (dt = 0.0125 against the exact wave): %.2e',
      [Diff(Ref, W.OnGrid(G.X, X0 + W.Speed * T))]));
  Writeln('     dt   steps    Lawson: time error   ms  set-up     ETDRK4: time error   ms  set-up');
  for j := 0 to High(Dts) do
  begin
    ns := Round(T / Dts[j]); dt := T / ns;
    G.SetupMs := 0; G.PrepareLawson(dt); sL := G.SetupMs;
    v := Start(G); t0 := Secs;
    for i := 1 to ns do G.StepLawson(v);
    mL := (Secs - t0) * 1000; eL := Diff(v, Ref);
    G.SetupMs := 0; G.PrepareETD(dt); sE := G.SetupMs;
    v := Start(G); t0 := Secs;
    for i := 1 to ns do G.StepETD(v);
    mE := (Secs - t0) * 1000; eE := Diff(v, Ref);
    Writeln(Format('  %5.3g  %5d          %9.2e  %6.0f  %6.0f           %9.2e  %6.0f  %6.0f',
      [dt, ns, eL, mL, sL, eE, mE, sE]));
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
  Amp := Opt('amp', 0);
  X0 := -60;
  W := TBenneyWave.Create(P);
  if (Amp = 0) and not W.Found then begin Writeln('no solitary wave: ', W.Msg); Halt(1); end;
  Writeln(Format('Benney equation, Re = %g, on -%g .. %g, to t = %g', [P.Re, P.Ax, P.Ax, T]));
  if Amp = 0 then
    Writeln(Format('Solitary wave: height %.4f, speed %.5f', [W.Height, W.Speed]))
  else
    Writeln(Format('Gaussian bump, height %g, at x = %g', [Amp, X0]));
  Writeln('Time error: largest difference from the same grid''s solution at dt = 0.0125');
  Writeln;
  Run(bgCheb, 192, 0);
  Run(bgCheb, 256, 0.999);
  Run(bgCheb, 384, 0.999);
  Run(bgFC, 384, 0);
  Run(bgFC, 512, 0);
end.
