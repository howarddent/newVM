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

program Wave3D;

{*******************************************************************************

     Demo: the 3D wave equation u_tt = u_xx + u_yy + u_zz in the cube
     [-1,1]^3 with u = 0 on the faces, by Chebyshev pseudospectral
     differentiation and leapfrog time stepping, animated - ../Wave2D_FPC
     taken to three dimensions. The Laplacian is applied through newVM's
     DCT1_3D (uCheb.ChebLaplacianDCT). See uWave3DMain.pas (the form) and
     uwave3dmodel.pas (the numerics); wave3dcheck.lpr checks the numerics
     without the form. Planes through the solution are drawn with
     TVMPlot3D (Graphs/uVMPlot3D.pas).

*******************************************************************************}

{$mode objfpc}{$H+}
{$I ../../../newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  Forms, cblas, uWave3DMain;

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
