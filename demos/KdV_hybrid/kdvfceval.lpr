{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later
}

program kdvfceval;

{ Fourier continuation on an equispaced grid (ukdvfc) on demos/KdV's
  default problem: steps, largest error at the grid points against the
  exact two-soliton solution, time. Compare kdvhybrideval's tables.

  Build:  fpc -O2 -Fu../.. -Fi../.. -Fu../KdV -Fu../Benney kdvfceval.lpr
  Usage:  kdvfceval [--l=<L>] [--t=<time>] }

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  SysUtils, Math, cblas, newVM, ukdvmodel, ukdvhybrid, ukdvfc;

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

var
  P: TKdVParams;
  M: TKdVModel;
  F: TKdVFC;

procedure Run(N: Integer; Me: TKdVFCMethod; dt, T: Double);
var
  u, ex: TVMobj;
  ns, i: Integer;
  t0, el, err: Double;
begin
  F := TKdVFC.Create(M, N, Me, dt);
  ns := Ceil(T / F.Dt - 1e-9);
  F.Dt := T / ns;
  if Me = kfLawson then begin F.Free; F := TKdVFC.Create(M, N, Me, T / ns); end;
  u := F.Initial;
  t0 := Now * 86400;
  for i := 1 to ns do F.Step(u);
  el := Now * 86400 - t0;
  ex := F.Exact(T);
  err := 0;
  for i := 0 to N - 1 do
    if IsNan(u.DataPtr[i]) then err := Infinity
    else err := Max(err, Abs(u.DataPtr[i] - ex.DataPtr[i]));
  Writeln(Format('  %4d   %9.2e  %7d   %8d   %8d   %9.2e   %6.0f   %7.0f',
    [N, F.Dt, ns, F.MatVecs, F.FFTs, err, F.SetupMs, el * 1000]));
  F.Free;
end;

const
  Ns: array[0..4] of Integer = (129, 161, 193, 257, 385);
  Dts: array[0..3] of Double = (0.01, 0.005, 0.0025, 0.00125);
var
  T: Double;
  i, j: Integer;
begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  FormatSettings.DecimalSeparator := '.';
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  P.N := 16; P.L := Opt('l', 20);
  P.A1 := 2; P.A2 := 0.5; P.X1 := -12; P.X2 := -5; P.Alpha := 0;
  T := Opt('t', 5.5);
  M := TKdVModel.Create(P);
  Writeln(Format('Fourier continuation, equispaced grid on -%g .. %g, to t = %g', [P.L, P.L, T]));
  Writeln;
  Writeln('Explicit RK4 at 0.9 of its stability limit');
  Writeln('     N      dt        steps   mat-vec     FFTs      error     set-up ms  run ms');
  for i := 0 to High(Ns) do Run(Ns[i], kfExplicit, 1, T);
  Writeln;
  Writeln('Lawson RK4 (exact linear step)');
  Writeln('     N      dt        steps   mat-vec     FFTs      error     set-up ms  run ms');
  for i := 0 to High(Ns) do
  begin
    for j := 0 to High(Dts) do Run(Ns[i], kfLawson, Dts[j], T);
    Writeln;
  end;
  M.Free;
end.
