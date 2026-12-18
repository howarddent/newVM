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

program Metabolic;

{*******************************************************************************

     Demo: oxygen uptake, CO2 output, respiratory quotient and metabolic
     rate of a ventilated patient from the anaesthetic monitor's figures
     (minute volume and rate, inspired and end-tidal oxygen, end-tidal
     CO2) with the alveolar ventilation estimated from weight and height,
     and the rise of the alveolar PCO2 to expect during apnoea, as text
     and on a TVMPlot2D. See uMetabolic.pas for the calculation and
     uMetabolicMain.pas for the form and the command line.

       Metabolic [--weight=<kg> ...] [--snapshot=<prefix>]

*******************************************************************************}

{$mode objfpc}{$H+}
{$I ../../newVMConfig.inc}

uses
  {$IF defined(UNIX) and not defined(DARWIN)}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  Forms, cblas, uMetabolicMain;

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
