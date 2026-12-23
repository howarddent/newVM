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

program Poisson;

{*******************************************************************************

     Demo: the 2D Poisson problem of demos/Chebyshev/2DChebBVP_FPC,
     u_xx+u_yy = 10*sin(8x(y-1)) with u=0 on the edge of [-1,1]x[-1,1],
     solved by newVMpoisson's Helmholtz2D (MKL's fast Poisson solver) and
     compared with that demo's Chebyshev collocation - see upoissonmain.pas.
     Reuses TCheb and BaryLag2D from
     demos/Chebyshev/NormalIntegration/uCheb.pas and displays via TVMPlot3D
     (Graphs/uVMPlot3D.pas).

*******************************************************************************}

{$mode objfpc}{$H+}
{$I ../../../newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  Forms, cblas, upoissonmain;

begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  RequireDerivedFormResource := True;
  Application.Scaled := True;
  Application.Initialize;
  Application.CreateForm(TfmMain, fmMain);
  Application.Run;
end.
