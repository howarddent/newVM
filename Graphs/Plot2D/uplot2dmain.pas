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

     SECOND TAB - the features taken into the component from the demos
     that used to do them by hand (see uVMPlot2D.pas's header): eight
     small plots, one per group - annotations (reference lines, an arrow,
     a label, a shaded band, a gap at NaN, a hidden series), logarithmic
     axes, stacked bars, grouped bars, a histogram with a colour per bar
     (click a bar to pick it out), a step series under a cursor that the
     mouse drags, equal X and Y scales, and clipping at a fixed axis.

     The random samples use a fixed RandSeed, so every run shows the same
     picture. COMMAND LINE: --snapshot=<prefix> saves the four plots as
     <prefix>_lines.png, <prefix>_bars.png, <prefix>_whiskers.png and
     <prefix>_polygraph.png, and the second tab's as <prefix>_f1.png to
     <prefix>_f8.png (TVMPlot2D.SaveToPNG), and exits - for checking
     the rendering without a screen capture; the timer does not run then.
     --scroll=0|1|2 picks the scroll mode at the start.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, ExtCtrls,
  StdCtrls, ComCtrls,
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
    FPages: TPageControl;
    FTabBasic, FTabFeat: TTabSheet;
    FFeat: array[0..7] of TVMPlot2D;
    FBarClr: array of TColor;      // the histogram's colour per bar
    procedure BuildFeatures;
    procedure HistClick(Sender: TObject; X, Y: Double; Button: TMouseButton;
      Shift: TShiftState);
    procedure PickBar(Index: Integer);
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
var
  i: Integer;
begin
  RandSeed := 20261008;    // fixed: the same samples every run

  FPages := TPageControl.Create(Self);
  FPages.Parent := Self;
  FPages.Align := alClient;
  FTabBasic := FPages.AddTabSheet;
  FTabBasic.Caption := 'Lines, bars, whiskers, polygraph';
  FTabFeat := FPages.AddTabSheet;
  FTabFeat.Caption := 'Features taken from the demos';
  for i := 0 to High(FFeat) do begin
    FFeat[i] := TVMPlot2D.Create(Self);
    FFeat[i].Parent := FTabFeat;
  end;

  FTop := TPanel.Create(Self);
  FTop.Parent := FTabBasic;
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
  FBottom.Parent := FTabBasic;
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
  BuildFeatures;

  FTimer := TTimer.Create(Self);
  FTimer.Interval := 250;
  FTimer.OnTimer := @TimerTick;
  FTimer.Enabled := not Application.HasOption('snapshot');
end;

// Each plot a quarter of the form.
procedure TForm1.FormResize(Sender: TObject);
var
  i, cw, ch: Integer;
begin
  if FPlot = nil then Exit;
  FTop.Height := FTabBasic.ClientHeight div 2;
  FPlot.Width := FTabBasic.ClientWidth div 2;
  FHist.Width := FTabBasic.ClientWidth div 2;
  // the second tab: four across, two down
  cw := FTabBasic.ClientWidth div 4;
  ch := FTabBasic.ClientHeight div 2;
  for i := 0 to High(FFeat) do
    FFeat[i].SetBounds((i mod 4) * cw, (i div 4) * ch, cw, ch);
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
  i: Integer;
begin
  Application.ProcessMessages;   // let all four plots get a first real paint
  Prefix := Application.GetOptionValue('snapshot');
  ok := FPlot.SaveToPNG(Prefix + '_lines.png')
    and FHist.SaveToPNG(Prefix + '_bars.png')
    and FBox.SaveToPNG(Prefix + '_whiskers.png')
    and FPoly.SaveToPNG(Prefix + '_polygraph.png');
  FPages.ActivePage := FTabFeat;   // a plot needs to have been shown to be saved
  FormResize(Self);
  Application.ProcessMessages;
  PickBar(7);
  for i := 0 to High(FFeat) do
    ok := FFeat[i].SaveToPNG(Format('%s_f%d.png', [Prefix, i + 1])) and ok;
  if ok then WriteLn('saved ', Prefix, '_{lines,bars,whiskers,polygraph,f1..f8}.png')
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

// The second tab: one plot per group of features taken from the demos.
procedure TForm1.BuildFeatures;
const
  NP = 201;
  Cats: array[0..5] of string = ('Mon', 'Tue', 'Wed', 'Thu', 'Fri', 'Sat');
  CatPos: array[0..5] of Double = (0, 1, 2, 3, 4, 5);
var
  X, A, B, C, D, E: TVMobj;
  i, k: Integer;
  xv, w, r: Double;
  P: TVMPlot2D;
begin
  // 1 - annotations
  P := FFeat[0];
  X := TVMobj.Create(1, NP); A := TVMobj.Create(1, NP); B := TVMobj.Create(1, NP);
  C := TVMobj.Create(1, NP); D := TVMobj.Create(1, NP); E := TVMobj.Create(1, NP);
  for i := 0 to NP - 1 do begin
    xv := 10 * i / (NP - 1);
    X[0, i] := xv;
    C[0, i] := 2 + Sin(xv);
    A[0, i] := C[0, i] - 0.4;
    B[0, i] := C[0, i] + 0.4;
    if (xv > 2.0) and (xv < 3.0) then D[0, i] := NaN      // a gap in the record
    else D[0, i] := C[0, i] + 0.25 * Sin(7 * xv);
    E[0, i] := 50;                                         // hidden: not in the fit
  end;
  P.Title := 'Reference lines, labels, a band, a gap';
  P.XAxisTitle := 'x'; P.YAxisTitle := 'y';
  P.SetSeriesStyle(0, clBlue, 1, plsNone);
  P.SetSeriesStyle(1, clBlue, 1, plsNone);
  P.SetSeriesStyle(2, clBlue, 2, plsSolid, 'model');
  P.SetSeriesStyle(3, clMaroon, 1.5, plsSolid, 'measured');
  P.SetSeriesStyle(4, clGray, 1, plsSolid, 'hidden');
  P.Series[4].Visible := False;
  P.SetData(X, [A, B, C, D, E]);
  P.AddFillBetween(0, 1, clBlue, 0.18);
  P.AddYMarker(3.2, clRed, 'limit');
  P.AddXMarker(1.5 * Pi + 0.0, clGreen, 'trough', plsDot, 2);
  P.AddLine(7.2, 2.2, 7.75, 2.95, clBlack, plsSolid, 1.5, True);
  P.AddLabel(7.2, 2.2, 'peak', clBlack, plaBelow);
  P.AddLabel(2.5, 2.6, 'no data', clMaroon, plaAbove);
  P.YHeadroom := 0.3;                                      // room for the legend

  // 2 - logarithmic axes
  P := FFeat[1];
  for i := 0 to NP - 1 do begin
    w := Power(10, -1 + 2 * i / (NP - 1));                // 0.1 .. 10
    X[0, i] := w;
    A[0, i] := 1 / Sqrt(Sqr(1 - w * w) + Sqr(2 * 0.1 * w));
    B[0, i] := 1 / Sqrt(Sqr(1 - w * w) + Sqr(2 * 0.7 * w));
  end;
  P.Title := 'Logarithmic axes: |H(jw)|';
  P.XAxisTitle := 'w / wn'; P.YAxisTitle := 'gain';
  P.XLog := True; P.Y1Log := True;
  P.SetSeriesStyle(0, clRed, 2, plsSolid, 'zeta 0.1');
  P.SetSeriesStyle(1, clBlue, 2, plsSolid, 'zeta 0.7');
  P.SetData(X, [CopyObj(A), CopyObj(B)]);
  P.AddXBand(0.8, 1.25, TColor($80E0FF), 'resonance');
  P.AddYMarker(1 / Sqrt(2), clGray, '-3 dB');
  P.LegendCorner := lcBottomLeft;

  // 3 and 4 - stacked and grouped bars
  X := TVMobj.Create(1, 6); A := TVMobj.Create(1, 6); B := TVMobj.Create(1, 6);
  C := TVMobj.Create(1, 6);
  for i := 0 to 5 do begin
    X[0, i] := i;
    A[0, i] := 12 + 5 * Sin(i);
    B[0, i] := 7 + 3 * Cos(1.3 * i);
    C[0, i] := 4 + 0.6 * i;
  end;
  for k := 2 to 3 do begin
    P := FFeat[k];
    P.XAxisTitle := 'day'; P.YAxisTitle := 'cases';
    P.SetXTickLabels(CatPos, Cats);
    P.SetSeriesBar(0, VMPlotPaletteColor(0), 'core');
    P.SetSeriesBar(1, VMPlotPaletteColor(1), 'specialised');
    P.SetSeriesBar(2, VMPlotPaletteColor(2), 'primary');
    P.SetData(X, [A, B, C]);
    P.YHeadroom := 0.35;
  end;
  FFeat[2].Title := 'Stacked bars';
  FFeat[2].BarMode := pbmStacked;
  FFeat[3].Title := 'Grouped bars';
  FFeat[3].BarMode := pbmGrouped;

  // 5 - a histogram with a colour per bar
  P := FFeat[4];
  D := TVMobj.Create(1, 1500);
  for i := 0 to 1499 do D[0, i] := RandG(10, 2);
  P.Title := 'Histogram, a colour per bar (click one)';
  P.XAxisTitle := 'value'; P.YAxisTitle := 'count';
  P.SetHistogram(0, D, 20, clSilver);
  SetLength(FBarClr, 20);
  for i := 0 to 19 do FBarClr[i] := VMPlotBlendColor(TColor($C08040), TColor($4040E0), i / 19);
  P.SetBarColors(0, FBarClr);
  P.OnPlotClick := @HistClick;

  // 6 - a step series, and a cursor the mouse drags
  P := FFeat[5];
  X := TVMobj.Create(1, 13); A := TVMobj.Create(1, 13);
  for i := 0 to 12 do begin
    X[0, i] := i;
    A[0, i] := 2 + Round(3 * Abs(Sin(0.9 * i)));           // an infusion rate, held
  end;
  P.Title := 'Step series and a cursor (drag it)';
  P.XAxisTitle := 'time (min)'; P.YAxisTitle := 'rate, level';
  P.SetSeriesStyle(0, clTeal, 2, plsSolid, 'rate');
  P.Series[0].PlotType := pstStep;
  P.SetSeriesStyle(1, clPurple, 2, plsSolid, 'level');
  P.SetData(X, [A]);
  r := 0;
  P.BeginUpdate;                 // one fit for the whole curve
  for i := 0 to 240 do begin
    xv := i / 20;
    r := r + 0.05 * (A[0, Min(12, Trunc(xv))] - r) * 0.6;
    P.PlotXY(xv, r, 1);
  end;
  P.EndUpdate;
  P.ShowCursor := True;
  P.ShowCursorValues := True;
  P.CursorMouse := True;
  P.CursorColor := clBlack;
  P.CursorX := 6.3;
  P.LegendCorner := lcBottomRight;

  // 7 - equal scales
  P := FFeat[6];
  X := TVMobj.Create(1, NP); A := TVMobj.Create(1, NP);
  for i := 0 to NP - 1 do begin
    X[0, i] := 2 * Cos(2 * Pi * i / (NP - 1));
    A[0, i] := Sin(2 * Pi * i / (NP - 1));
  end;
  P.Title := 'EqualAspect: a 2 : 1 ellipse and y = x';
  P.XAxisTitle := 'x'; P.YAxisTitle := 'y';
  P.SetSeriesStyle(0, clNavy, 2, plsSolid);
  P.SetData(X, [A]);
  P.AddLine(-1.2, -1.2, 1.2, 1.2, clRed, plsDash, 1.5, True, 'y = x');
  P.EqualAspect := True;

  // 8 - clipping at a fixed axis
  P := FFeat[7];
  X := TVMobj.Create(1, NP); A := TVMobj.Create(1, NP); B := TVMobj.Create(1, NP);
  for i := 0 to NP - 1 do begin
    xv := 10 * i / (NP - 1);
    X[0, i] := xv;
    A[0, i] := 1.6 * Sin(xv);
    B[0, i] := 0.8 * Cos(xv);
  end;
  P.Title := 'ClipData: a fixed axis cuts the line off';
  P.XAxisTitle := 'x'; P.YAxisTitle := 'y';
  P.SetY1Axis(-1, 1, 0.5);
  P.ClipData := True;
  P.SetSeriesStyle(0, clRed, 2, plsSolid, '1.6 sin x');
  P.SetSeriesStyle(1, clBlue, 2, plsSolid, '0.8 cos x');
  P.Series[1].ShowInLegend := False;
  P.SetData(X, [A, B]);
  P.LegendCorner := lcBottomLeft;
end;

// A click in the histogram: the bar under it is picked out.
procedure TForm1.HistClick(Sender: TObject; X, Y: Double; Button: TMouseButton;
  Shift: TShiftState);
var
  px, py, ser, idx: Integer;
begin
  FFeat[4].DataToPixel(X, Y, px, py);
  if FFeat[4].BarAt(px, py, ser, idx) then PickBar(idx);
end;

procedure TForm1.PickBar(Index: Integer);
var
  Clr: array of TColor;
begin
  Clr := Copy(FBarClr, 0, Length(FBarClr));
  if (Index >= 0) and (Index <= High(Clr)) then Clr[Index] := clYellow;
  FFeat[4].SetBarColors(0, Clr);
  FFeat[4].Title := Format('Histogram: bar %d picked', [Index + 1]);
end;

procedure TForm1.TimerTick(Sender: TObject);
begin
  AdvancePolygraph;
end;

end.
