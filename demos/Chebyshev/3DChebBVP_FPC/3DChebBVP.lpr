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

program ThreeDChebBVP;

{*******************************************************************************

     Demo: Chebyshev-collocation solution of the 3D Poisson equation
     u_xx+u_yy+u_zz = f, u=0 on the faces of the cube [-1,1]^3 - the method
     of ../2DChebBVP_FPC taken to three dimensions. See u3DBVPMain.pas (the
     form) and ucheb3dmodel.pas (the numerics). Reuses TCheb from
     ../NormalIntegration/uCheb.pas, which also holds BaryLag3D, and
     displays planes through the solution via TVMPlot3D
     (Graphs/uVMPlot3D.pas).

*******************************************************************************}

{$mode objfpc}{$H+}
{$I ../../../newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  Forms, cblas, u3DBVPMain;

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
