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

program wave3dcheck;

{ Headless check of uwave3dmodel.pas (the Wave3D demo's numerics):
    1. the standing wave against its exact solution at t = 1, for several
       N and for dt and dt/2 - the error should be the leapfrog's: falling
       four-fold when dt is halved, and equal to its known phase error;
    2. a pulse run for many steps stays bounded (the time step is stable),
       and past the limit 5.3/N^2 it does not;
    3. the centred pulse keeps the cube's symmetry: u is unchanged when the
       axes are swapped or reversed;
    4. the time one step takes.
  Build: fpc -Sa -Fu../../.. -Fi../../.. -Fu../NormalIntegration wave3dcheck.lpr }

{$mode objfpc}{$H+}

uses
  SysUtils, Math, cblas, fftw3, newVM, uCheb, uwave3dmodel;

const
  Ns: array[0..3] of Integer = (16, 24, 32, 48);
var
  W: TWave3D;
  q, n, np, i, j, k, st: Integer;
  e1, e2, m, asym: Double;
  us: Int64;
  Bad: Boolean = False;
  PU: PDouble;

procedure Check(Ok: Boolean; const What: string);
begin
  if not Ok then begin
    WriteLn('  FAILED: ', What);
    Bad := True;
  end;
end;

function ModeErrorAt1(n: Integer; DtFactor: Double): Double;
var
  V: TWave3D;
begin
  V := TWave3D.Create(n, DtFactor);
  try
    V.Initialise(icMode);
    V.Step(Round(1/V.Dt));
    Result := V.ModeError;
  finally
    V.Free;
  end;
end;

begin
  InitializeCblas;
  InitializeFFTW3;

  WriteLn('1. standing wave sin(pi x) sin(2 pi y) sin(3 pi z) cos(pi sqrt(14) t), error at t = 1');
  WriteLn('      N         dt   error(dt)  error(dt/2)   ratio');
  for q := 0 to High(Ns) do begin
    n := Ns[q];
    e1 := ModeErrorAt1(n, 1);
    e2 := ModeErrorAt1(n, 0.5);
    WriteLn(Format('  %5d  %9.2e   %9.2e    %9.2e   %5.2f', [n, 3.0/(n*n), e1, e2, e1/e2]));
    if n >= 24 then Check((e1/e2 > 3.5) and (e1/e2 < 4.5), 'the error should fall four-fold when dt is halved');
  end;
  //the leapfrog runs fast by a phase w^3 dt^2 t/24, w = pi sqrt(14): an error of that times |sin(w t)|
  m := Abs(Sin(Pi*Sqrt(14.0)))*Power(Pi*Sqrt(14.0), 3)*Sqr(3.0/(n*n))/24;
  WriteLn(Format('  predicted from the leapfrog''s phase error at N = %d: %.2e', [n, m]));
  Check(Abs(e1/m - 1) < 0.1, 'the error at the largest N should be the leapfrog''s phase error');

  WriteLn('2. stability: off-centre pulse, N = 24, largest |u|');
  W := TWave3D.Create(24);
  try
    W.Step(4000);
    m := W.MaxAbs;
    WriteLn(Format('  dt = 3/N^2,  4000 steps (t = %.1f): %.3f', [W.T, m]));
    Check(m < 1.0, 'the pulse grew at dt = 3/N^2');
  finally
    W.Free;
  end;
  W := TWave3D.Create(24, 2);
  try
    W.Step(400);
    m := W.MaxAbs;
    WriteLn(Format('  dt = 6/N^2,   400 steps: %.3g  (past the limit 5.3/N^2: should blow up)', [m]));
    Check((m > 1e3) or IsNan(m) or IsInfinite(m), 'dt = 6/N^2 should be unstable');
  finally
    W.Free;
  end;

  WriteLn('3. symmetry: centred pulse, N = 24, after 300 steps');
  W := TWave3D.Create(24);
  try
    W.Initialise(icCentred);
    W.Step(300);
    np := W.N + 1;
    PU := W.U.DataPtr;
    asym := 0;
    for i := 0 to W.N do
      for j := 0 to W.N do
        for k := 0 to W.N do begin
          m := PU[(i*np + j)*np + k];
          asym := Max(asym, Abs(m - PU[(j*np + k)*np + i]));              // x -> y -> z -> x
          asym := Max(asym, Abs(m - PU[(j*np + i)*np + k]));              // x <-> y
          asym := Max(asym, Abs(m - PU[((W.N - i)*np + j)*np + k]));      // x -> -x
        end;
    WriteLn(Format('  largest |u| %.3f, largest difference under a swap or reversal of axes %.1e', [W.MaxAbs, asym]));
    Check(asym < 1e-9, 'the centred pulse lost its symmetry');
  finally
    W.Free;
  end;

  WriteLn('4. time for one step (Laplacian by DCT1_3D + leapfrog), and one 65 x 65 slice');
  for q := 0 to High(Ns) do begin
    n := Ns[q];
    W := TWave3D.Create(n);
    try
      W.Step(5);
      st := 50;
      us := W.Step(st);
      Write(Format('  N = %2d: %7.3f ms a step', [n, us/1000/st]));
      us := GetTickCount64;
      for i := 1 to 20 do W.Slice(2, 0.1, 64);
      WriteLn(Format(',  %6.2f ms a slice', [(GetTickCount64 - us)/20.0]));
    finally
      W.Free;
    end;
  end;

  if Bad then begin
    WriteLn('SOME CHECKS FAILED');
    Halt(1);
  end;
  WriteLn('All checks passed');
end.
