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

program mentalHealthUK;

{*******************************************************************************

     Demo: mental health funding, inpatient beds, bed occupancy and
     socio-economic need on two OpenGL maps - the UK's 12 regions, and
     London's postcode districts - with a tab listing every source.
     Modelled on healthKent. See uMHMain.pas (the form), uChoroMap.pas
     (the map), uMHData.pas (the measures and the need indices, computed
     with newVM) and make_mh_data.py (which writes mhdata.inc from the
     published files).

*******************************************************************************}

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  SysUtils, Forms, cblas, uMHData, uMHMain;

begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  RequireDerivedFormResource := True;
  Application.Scaled := True;
  Application.Initialize;
  Application.CreateForm(TForm1, Form1);
  Application.Run;
end.
