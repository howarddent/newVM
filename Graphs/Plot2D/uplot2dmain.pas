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

unit uplot2dmain;

{*******************************************************************************

     Main form for the Plot2D demo: four TVMPlot2D components
     (Graphs/uVMPlot2D.pas), each created and parented in code (FormCreate),
     the same way any LCL component can be instantiated and added to a form
     at runtime without needing a design-time package installed. See
     uVMPlot2D.pas for the component itself - its rendering approach
     (auto-fitted orthographic projection, GL-texture-cached title/tick
     text, dashed/dotted lines via GL_LINE_STIPPLE) is documented there,
     not duplicated here.

     TOP LEFT - LINES: two related y = f(x) series computed elementwise on TVMobj
     row vectors (see newVM.pas) - the same base function as
     demos/FunctionPlot, plus its cosine-phase sibling.

     BOTTOM LEFT - BARS (pstBar, SetSeriesBar): a histogram of 2000
     samples from N(0, 1) in 24 bins over [-4, 4], with the expected count
     per bin, N * binwidth * pdf(x), as a smooth red curve. The bars come
     from SetData on the bin centres; the curve lives on its own, finer
     grid, so it is added point by point with PlotXY - the two ways of
     getting data in, on one plot.

     BOTTOM RIGHT - WHISKERS (pstWhisker, SetWhiskerData): a box plot of 8
     groups of 40 samples whose centre and spread drift from group to
     group. Box = lower to upper quartile, whiskers = minimum to maximum,
     and the medians as a line with markers through the boxes; the groups
     are labelled with SetXTickLabels.

     TOP RIGHT - POLYGRAPH: the features that reproduce the Delphi
     TPolygraf component, on an invented anaesthetic record. Heart rate
     (a line) and blood pressure (PlotPressure's symbols every five
     minutes: systolic v, diastolic ^, mean x, and CVP as a circled x with
     a dotted guide line) on the left axis, fixed at 0 to 200 with
     SetY1Axis; end-tidal sevoflurane and carbon dioxide on a second axis
     on the right (series Axis = pyaY2, SetY2Axis). The X axis is time in
     seconds shown as h:min (XAxisFormat = pxfHM), fixed at 30 minutes
     with SetXAxis; the lines are made with NewLine and fed a point at a
     time with NewPoint. The first 40 minutes are there at the start, so
     the record has already run off the end of the axis once, and a timer
     then adds 20 s of record four times a second. The radio buttons
     under the plot choose what happens at the end of the axis
     (XScrollMode): it lengthens, moves on a page, or the sweep starts
     again.

     The random samples use a fixed RandSeed, so every run shows the same
     picture. COMMAND LINE: --snapshot=<prefix> saves the four plots as
     <prefix>_lines.png, <prefix>_bars.png, <prefix>_whiskers.png and
     <prefix>_polygraph.png (TVMPlot2D.SaveToPNG) and exits - for checking
     the rendering without a screen capture; the timer does not run then.
     --scroll=0|1|2 picks the scroll mode at the start.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, ExtCtrls,
  StdCtrls,
  newVM, uVMPlot2D;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormResize(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlot: TVMPlot2D;      // lines (top left)
    FPoly: TVMPlot2D;      // polygraph (top right)
    FTop, FPolyPanel: TPanel;
    FScroll: TRadioGroup;
    FTimer: TTimer;
    FPolyTime: Double;     // s of record drawn so far
    FHR, FSevo, FCO2: Integer;   // polygraph line numbers
    FHist: TVMPlot2D;      // bars (bottom left)
    FBox: TVMPlot2D;       // whiskers (bottom right)
    FBottom: TPanel;
    procedure BuildLines;
    procedure BuildHistogram;
    procedure BuildBoxPlot;
    procedure BuildPolygraph;
    procedure AdvancePolygraph;
    procedure ScrollChanged(Sender: TObject);
    procedure TimerTick(Sender: TObject);
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

const
  NumPoints = 1000;
  XRangeMin = -10.0;
  XRangeMax = 10.0;

  HistSamples = 2000;
  HistBins = 24;
  HistMin = -4.0;
  HistMax = 4.0;

  BoxGroups = 8;
  BoxSamples = 40;

  PolyStep = 20;          // s of record per point
  PolySpan = 1800;        // the time axis starts 30 minutes long
  PolyStart = 2400;       // s of record drawn before the timer starts
  PolyBPEvery = 300;      // a blood pressure every 5 minutes

implementation

{$R *.lfm}

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
begin
  RandSeed := 20261008;    // fixed: the same samples every run

  FTop := TPanel.Create(Self);
  FTop.Parent := Self;
  FTop.Align := alTop;
  FTop.BevelOuter := bvNone;

  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := FTop;
  FPlot.Align := alLeft;

  FPolyPanel := TPanel.Create(Self);
  FPolyPanel.Parent := FTop;
  FPolyPanel.Align := alClient;
  FPolyPanel.BevelOuter := bvNone;

  FScroll := TRadioGroup.Create(Self);
  FScroll.Parent := FPolyPanel;
  FScroll.Align := alBottom;
  FScroll.Height := 44;
  FScroll.Caption := 'At the end of the time axis';
  FScroll.Columns := 3;
  FScroll.Items.Add('lengthen it');
  FScroll.Items.Add('next page');
  FScroll.Items.Add('sweep again');
  FScroll.ItemIndex := EnsureRange(StrToIntDef(Application.GetOptionValue('scroll'), 0), 0, 2);
  FScroll.OnClick := @ScrollChanged;

  FPoly := TVMPlot2D.Create(Self);
  FPoly.Parent := FPolyPanel;
  FPoly.Align := alClient;

  FBottom := TPanel.Create(Self);
  FBottom.Parent := Self;
  FBottom.Align := alClient;
  FBottom.BevelOuter := bvNone;

  FHist := TVMPlot2D.Create(Self);
  FHist.Parent := FBottom;
  FHist.Align := alLeft;

  FBox := TVMPlot2D.Create(Self);
  FBox.Parent := FBottom;
  FBox.Align := alClient;

  FormResize(Self);
  BuildLines;
  BuildHistogram;
  BuildBoxPlot;
  BuildPolygraph;

  FTimer := TTimer.Create(Self);
  FTimer.Interval := 250;
  FTimer.OnTimer := @TimerTick;
  FTimer.Enabled := not Application.HasOption('snapshot');
end;

// Each plot a quarter of the form.
procedure TForm1.FormResize(Sender: TObject);
begin
  if FPlot = nil then Exit;
  FTop.Height := ClientHeight div 2;
  FPlot.Width := ClientWidth div 2;
  FHist.Width := ClientWidth div 2;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

procedure TForm1.Snapshot(Data: PtrInt);
var
  Prefix: string;
  ok: Boolean;
begin
  Application.ProcessMessages;   // let all four plots get a first real paint
  Prefix := Application.GetOptionValue('snapshot');
  ok := FPlot.SaveToPNG(Prefix + '_lines.png')
    and FHist.SaveToPNG(Prefix + '_bars.png')
    and FBox.SaveToPNG(Prefix + '_whiskers.png')
    and FPoly.SaveToPNG(Prefix + '_polygraph.png');
  if ok then WriteLn('saved ', Prefix, '_{lines,bars,whiskers,polygraph}.png')
  else begin
    WriteLn(StdErr, 'could not save the plots');
    ExitCode := 1;
  end;
  Application.Terminate;
end;

procedure TForm1.BuildLines;
var
  X, YSin, YCos, Envelope: TVMobj;
begin
  X := TVMobj.Create(1, NumPoints);
  X.linspace(XRangeMin, (XRangeMax - XRangeMin) / (NumPoints - 1));
  Envelope := Exp(-0.1 * Sqr(X));
  YSin := Envelope * Sin(3 * X);   // y = exp(-0.1*x^2) * sin(3*x)
  YCos := Envelope * Cos(3 * X);   // y = exp(-0.1*x^2) * cos(3*x)

  FPlot.Title := 'Lines: y = exp(-0.1x^2) . {sin(3x), cos(3x)}';
  FPlot.XAxisTitle := 'x';
  FPlot.YAxisTitle := 'y';
  FPlot.SetSeriesStyle(0, clRed, 2.0, plsSolid, 'exp(-0.1x^2).sin(3x)');
  FPlot.SetSeriesStyle(1, clBlue, 1.5, plsDash, 'exp(-0.1x^2).cos(3x)');
  FPlot.SetData(X, [YSin, YCos]);
end;

procedure TForm1.BuildHistogram;
const
  CurvePoints = 200;
var
  Centres, Counts: TVMobj;
  i, b: Integer;
  w, x: Double;
begin
  w := (HistMax - HistMin) / HistBins;
  Centres := TVMobj.Create(1, HistBins);
  Counts := TVMobj.Create(1, HistBins);
  for b := 0 to HistBins - 1 do begin
    Centres[0, b] := HistMin + (b + 0.5) * w;
    Counts[0, b] := 0;
  end;
  for i := 1 to HistSamples do begin
    x := RandG(0, 1);
    b := Floor((x - HistMin) / w);
    if (b >= 0) and (b < HistBins) then Counts[0, b] := Counts[0, b] + 1;
  end;

  FHist.Title := Format('Bars: histogram of %d samples from N(0, 1)', [HistSamples]);
  FHist.XAxisTitle := 'x';
  FHist.YAxisTitle := 'count per bin';
  FHist.SetSeriesBar(0, TColor($C8A064), 'samples per bin', 0.9);
  FHist.SetSeriesStyle(1, clRed, 2.0, plsSolid, 'expected: N w pdf(x)');
  FHist.SetData(Centres, [Counts]);
  // the expected-count curve on its own fine grid, point by point
  for i := 0 to CurvePoints - 1 do begin
    x := HistMin + (HistMax - HistMin) * i / (CurvePoints - 1);
    FHist.PlotXY(x, HistSamples * w * Exp(-0.5 * x * x) / Sqrt(2 * Pi), 1);
  end;
end;

// Linear-interpolation quantile (R's type 7, numpy's default) of a sorted
// array.
function Quantile(const S: array of Double; p: Double): Double;
var
  h: Double;
  i: Integer;
begin
  h := (Length(S) - 1) * p;
  i := Floor(h);
  if i >= High(S) then Exit(S[High(S)]);
  result := S[i] + (h - i) * (S[i + 1] - S[i]);
end;

procedure SortDoubles(var A: array of Double);
var
  i, j: Integer;
  t: Double;
begin
  for i := 1 to High(A) do begin      // insertion sort: 40 values
    t := A[i];
    j := i - 1;
    while (j >= 0) and (A[j] > t) do begin
      A[j + 1] := A[j];
      Dec(j);
    end;
    A[j + 1] := t;
  end;
end;

procedure TForm1.BuildBoxPlot;
var
  X, Lo, Q1, Med, Q3, Hi: TVMobj;
  Pos: array[0..BoxGroups - 1] of Double;
  Labels: array[0..BoxGroups - 1] of string;
  S: array[0..BoxSamples - 1] of Double;
  g, i: Integer;
  Centre, Spread: Double;
begin
  X := TVMobj.Create(1, BoxGroups);
  Lo := TVMobj.Create(1, BoxGroups);
  Q1 := TVMobj.Create(1, BoxGroups);
  Med := TVMobj.Create(1, BoxGroups);
  Q3 := TVMobj.Create(1, BoxGroups);
  Hi := TVMobj.Create(1, BoxGroups);
  for g := 0 to BoxGroups - 1 do begin
    Centre := 10 + 4 * Sin(0.8 * g);          // the groups drift ...
    Spread := 1 + 0.35 * g;                   // ... and spread out
    for i := 0 to BoxSamples - 1 do S[i] := RandG(Centre, Spread);
    SortDoubles(S);
    X[0, g] := g;
    Lo[0, g] := S[0];
    Q1[0, g] := Quantile(S, 0.25);
    Med[0, g] := Quantile(S, 0.5);
    Q3[0, g] := Quantile(S, 0.75);
    Hi[0, g] := S[BoxSamples - 1];
    Pos[g] := g;
    Labels[g] := 'group ' + Chr(Ord('A') + g);
  end;

  FBox.Title := Format('Whiskers: %d groups of %d samples', [BoxGroups, BoxSamples]);
  FBox.XAxisTitle := 'group';
  FBox.YAxisTitle := 'value';
  FBox.SetXTickLabels(Pos, Labels);
  FBox.SetSeriesStyle(0, TColor($2060C0), 2.0, plsSolid, 'median', pmsDiamond, 8);
  FBox.Series[1].LineColor := TColor($A0E0B0);
  FBox.Series[1].BarWidth := 0.6;
  FBox.Series[1].Name := 'box: quartiles; whiskers: min to max';
  FBox.LegendCorner := lcBottomLeft;    // groups A-C have no low values
  // lines first (SetData fills series 0), the whiskers after
  FBox.SetData(X, [Med]);
  FBox.SetWhiskerData(1, X, Lo, Q1, Q3, Hi);
end;

// The polygraph: fixed axes, a second Y axis, a time axis, lines fed a
// point at a time and blood pressure symbols.
procedure TForm1.BuildPolygraph;
begin
  FPoly.ClearSeries;
  FPoly.ClearPressures;
  FPoly.Title := 'Polygraph: an invented anaesthetic record';
  FPoly.XAxisTitle := 'time (h:min)';
  FPoly.XAxisFormat := pxfHM;                 // X is in seconds
  FPoly.SetXAxis(0, PolySpan, 300);
  FPoly.YAxisTitle := 'pressure (mmHg), heart rate (/min)';
  FPoly.SetY1Axis(0, 200, 20);
  FPoly.Y2AxisTitle := 'sevoflurane (%), CO2 (kPa)';
  FPoly.SetY2Axis(0, 10, 2);
  FPoly.LegendCorner := lcTopRight;
  FHR := FPoly.NewLine(plsSolid, 2.0, clRed, pyaY1, 'heart rate');
  FSevo := FPoly.NewLine(plsSolid, 2.0, clPurple, pyaY2, 'end-tidal sevoflurane');
  FCO2 := FPoly.NewLine(plsDash, 1.5, clTeal, pyaY2, 'end-tidal CO2');
  ScrollChanged(nil);
  FPolyTime := -PolyStep;
  while FPolyTime < PolyStart do AdvancePolygraph;
end;

// The next PolyStep seconds of the record.
procedure TForm1.AdvancePolygraph;
var
  t, m, Sys, Dia: Double;
begin
  FPolyTime := FPolyTime + PolyStep;
  t := FPolyTime;
  m := t / 60;
  FPoly.NewPoint(t, 78 - 14 * (1 - Exp(-m / 6)) + 4 * Sin(m / 1.7) + 2 * Sin(m / 0.37), FHR);
  FPoly.NewPoint(t, 2.2 * (1 - Exp(-m / 4)) + 0.15 * Sin(m / 5), FSevo);
  FPoly.NewPoint(t, 5.0 + 0.4 * Sin(m / 3.3), FCO2);
  if Round(t) mod PolyBPEvery = 0 then begin
    Sys := 135 - 35 * (1 - Exp(-m / 7)) + 7 * Sin(m / 4.1);
    Dia := 82 - 22 * (1 - Exp(-m / 7)) + 4 * Sin(m / 5.3);
    FPoly.PlotPressure(t, Sys, ppkSystolic);
    FPoly.PlotPressure(t, Dia, ppkDiastolic);
    FPoly.PlotPressure(t, Dia + (Sys - Dia) / 3, ppkMean);
    FPoly.PlotPressure(t, 8 + Sin(m / 6), ppkCVP, t = 0);   // guide line once
  end;
end;

procedure TForm1.ScrollChanged(Sender: TObject);
begin
  case FScroll.ItemIndex of
    1: FPoly.XScrollMode := psmFinite;
    2: FPoly.XScrollMode := psmRepeat;
  else
    FPoly.XScrollMode := psmInfinite;
  end;
end;

procedure TForm1.TimerTick(Sender: TObject);
begin
  AdvancePolygraph;
end;

end.
