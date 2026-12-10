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

unit ubumpmain;

{*******************************************************************************

     Demo: the smooth bump function

         f(x) = exp(1 - 1/(1 - x^2))   for |x| < 1,   0 otherwise

     It is even, 1 at x = 0, 0 at x = -1 and 1, and every derivative
     exists everywhere: all of them tend to 0 at -1 and 1, so it joins
     the zero function there with no kink of any order.

     Drawn on a TVMPlot2D over -1.5 .. 1.5, with 1 - x^2 and
     cos(pi x / 2), each cut to 0 outside -1 .. 1, for comparison: both
     meet the same three values but have a corner at -1 and 1.

     The points inside (-1, 1) are computed with newVM vector
     expressions: 1/(1 - x^2) is Reciprocal(1 - x^2), and newVM has no
     scalar-minus-vector operator, so 1 - v is AddScalar(-v, 1). The zeros outside are joined on with MergeLR (a
     new TVMobj is zero-filled). The grid points -1 and 1 themselves are
     among the zeros, so Reciprocal never sees 0.

     COMMAND LINE: --snapshot=<file.png> saves the plot and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Forms, Controls, Graphics, newVM, uVMPlot2D;

type
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlot: TVMPlot2D;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  Step    = 0.005;
  NInside = 399;     { -0.995 .. 0.995 }
  NOutside = 101;    { -1.5 .. -1, and 1 .. 1.5 }

{ Y on the inside points, with zeros on each side }
function Padded(const Inside: TVMobj): TVMobj;
var
  Zeros: TVMobj;
begin
  Zeros := TVMobj.Create(1, NOutside);
  Result := MergeLR(MergeLR(Zeros, Inside), Zeros);
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  X, Xi, D, Bump, Parabola, Cosine: TVMobj;
begin
  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := Self;
  FPlot.Align := alClient;

  X := TVMobj.Create(1, 2 * NOutside + NInside);
  X.linspace(-1.5, Step);
  Xi := TVMobj.Create(1, NInside);
  Xi.linspace(-1 + Step, Step);

  D := AddScalar(-Sqr(Xi), 1);                    { 1 - x^2 }
  Bump := Exp(AddScalar(-Reciprocal(D), 1));      { exp(1 - 1/(1 - x^2)) }
  Parabola := D;
  Cosine := Cos((Pi / 2) * Xi);

  FPlot.ClearSeries;
  FPlot.Title := 'Smooth bump function';
  FPlot.XAxisTitle := 'x';
  FPlot.YAxisTitle := 'f(x)';
  FPlot.SetSeriesStyle(0, clRed, 2.5, plsSolid, 'exp(1 - 1/(1 - x^2))');
  FPlot.SetSeriesStyle(1, clBlue, 1.5, plsDash, '1 - x^2');
  FPlot.SetSeriesStyle(2, clGreen, 1.5, plsDot, 'cos(pi x / 2)');
  FPlot.SetData(X, [Padded(Bump), Padded(Parabola), Padded(Cosine)]);
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

procedure TForm1.Snapshot(Data: PtrInt);
var
  FileName: string;
begin
  Application.ProcessMessages;   // let the plot get a first real paint
  FileName := Application.GetOptionValue('snapshot');
  if FPlot.SaveToPNG(FileName) then
    WriteLn('saved ', FileName)
  else begin
    WriteLn(StdErr, 'could not save ', FileName);
    ExitCode := 1;
  end;
  Application.Terminate;
end;

end.
