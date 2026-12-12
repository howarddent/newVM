{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later
}

program BenneyHybrid;

{ The 1-D Benney equation on a non-periodic domain: plain or Kosloff-
  Tal-Ezer mapped Chebyshev grid, or Fourier continuation on an even
  grid, with Kaps-Rentrop, explicit RK4 or Lawson RK4 time stepping.
  See ubenneygrid.pas (the method) and ubenneyhybridmain.pas (the form). }

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, Forms, cblas, ubenneyhybridmain;

begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  RequireDerivedFormResource := True;
  Application.Scaled := True;
  Application.Initialize;
  Application.CreateForm(TfmBenneyHybrid, fmBenneyHybrid);
  Application.Run;
end.
