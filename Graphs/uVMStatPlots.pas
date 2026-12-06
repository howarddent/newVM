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

unit uVMStatPlots;

{*******************************************************************************

     uVMStatPlots - the usual modelling plots for newVMstats.pas's
     models, drawn on a TVMPlot2D. Each procedure takes the plot to
     draw on and replaces whatever it showed.

       PlotResidualsVsFitted   residuals against fitted values, with a
                               loess trend
       PlotQQ                  normal Q-Q of the standardised residuals
                               (or of any vector) with the quartile line
       PlotScaleLocation       sqrt |standardised residual| against fitted
       PlotResidualsVsLeverage standardised residuals against leverage
       PlotCooksDistance       Cook's distance by observation
       PlotResidualHistogram   histogram of the standardised residuals
                               under the standard normal curve
       PlotObservedVsFitted    response against fitted values
       PlotSmooth              a GAM smooth with its confidence band and,
                               optionally, the partial residuals
       PlotLoess               data, loess curve and confidence band
       PlotROC                 ROC curve of a binomial model
       PlotROCCompare          the ROC curves of several evaluations
                               (training and test rows, or several
                               models) on one plot
       PlotCalibration         observed rate against mean predicted
                               probability, by groups of predicted
                               probability, for one or more evaluations
       PlotDiagnostics         the first four on four plots, as R's
                               plot(lm) lays them out

     newVMstats.pas computes every number; this unit only draws, which
     is why it is here in Graphs/ and not in newVMstats itself - the
     statistics then need neither the LCL nor OpenGL.

     For a model with a 0/1 response the residual plots fall into two
     bands, one per outcome, and say little; the loess trend through
     them is the thing to read (it should lie near zero).

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Graphics, newVM, newVMData, newVMstats, uVMPlot2D;

const
  StatPointColor = TColor($00B48246);   //steel blue
  StatLineColor  = clRed;
  StatRefColor   = clGray;

procedure PlotResidualsVsFitted(Plot: TVMPlot2D; const M: TVMModel;
  Kind: TVMResidualType = rtDeviance);
procedure PlotQQ(Plot: TVMPlot2D; const M: TVMModel); overload;
procedure PlotQQ(Plot: TVMPlot2D; const V: TVMobj; const ATitle: string); overload;
procedure PlotScaleLocation(Plot: TVMPlot2D; const M: TVMModel);
procedure PlotResidualsVsLeverage(Plot: TVMPlot2D; const M: TVMModel);
procedure PlotCooksDistance(Plot: TVMPlot2D; const M: TVMModel);
procedure PlotResidualHistogram(Plot: TVMPlot2D; const M: TVMModel; Bins: Integer = 0);
procedure PlotObservedVsFitted(Plot: TVMPlot2D; const M: TVMModel);
{ Level is the confidence level of the band, e.g. 0.95 }
procedure PlotSmooth(Plot: TVMPlot2D; const M: TVMModel; Index: Integer;
  ShowPartialResiduals: Boolean = False; Level: Double = 0.95);
procedure PlotLoess(Plot: TVMPlot2D; const L: TVMLoess; const XTitle, YTitle: string;
  Level: Double = 0.95);
procedure PlotROC(Plot: TVMPlot2D; const M: TVMModel);
{ What EvaluateModel returned, one series each, named by Names with the
  area under the curve added. Up to eight. }
procedure PlotROCCompare(Plot: TVMPlot2D; const Evals: array of TVMEvaluation;
  const Names: array of string);
{ The evaluations' calibration groups against the line y = x }
procedure PlotCalibration(Plot: TVMPlot2D; const Evals: array of TVMEvaluation;
  const Names: array of string);
procedure PlotDiagnostics(ResidPlot, QQPlot, ScalePlot, LeveragePlot: TVMPlot2D;
  const M: TVMModel);

implementation

procedure Reset(Plot: TVMPlot2D; const ATitle, AXTitle, AYTitle: string);
var
  i: Integer;
begin
  Plot.ClearSeries;
  Plot.ClearXTickLabels;
  Plot.ClearXBands;
  Plot.ClearXMarkers;
  for i := 0 to Plot.Series.Count - 1 do Plot.Series[i].PlotType := pstLine;
  Plot.Title := ATitle;
  Plot.XAxisTitle := AXTitle;
  Plot.YAxisTitle := AYTitle;
  Plot.LegendCorner := lcTopRight;
end;

procedure Points(Plot: TVMPlot2D; Index: Integer; const X, Y: TVMobj;
  const AName: string = '');
var
  Sz: Single;
begin
  if X.Rows * X.Cols > 1500 then Sz := 3.0 else Sz := 5.0;
  Plot.SetSeriesStyle(Index, StatPointColor, 1.0, plsNone, AName, pmsCircle, Sz);
  Plot.SetSeriesData(Index, X, Y);
end;

procedure Line2(Plot: TVMPlot2D; Index: Integer; X0, Y0, X1, Y1: Double;
  AColor: TColor; AStyle: TVMPlotLineStyle; const AName: string = '');
var
  X, Y: TVMobj;
begin
  X := TVMobj.Create(2, 1);
  Y := TVMobj.Create(2, 1);
  X[0, 0] := X0; X[1, 0] := X1;
  Y[0, 0] := Y0; Y[1, 0] := Y1;
  Plot.SetSeriesStyle(Index, AColor, 1.5, AStyle, AName);
  Plot.SetSeriesData(Index, X, Y);
end;

{ A loess trend through (X, Y) as series Index; left out quietly if the
  data cannot support one }
procedure Trend(Plot: TVMPlot2D; Index: Integer; const X, Y: TVMobj);
const
  NGrid = 100;
var
  L: TVMLoess;
  G, F: TVMobj;
  Lo, Hi: Double;
  i: Integer;
begin
  try
    MaxMinValues(X, Hi, Lo);
    if Hi <= Lo then Exit;
    L := FitLoess(X, Y, 2 / 3, 1);
    G := TVMobj.Create(NGrid, 1);
    for i := 0 to NGrid - 1 do G[i, 0] := Lo + (Hi - Lo) * i / (NGrid - 1);
    F := Predict(L, G);
    for i := 0 to NGrid - 1 do
      if IsNan(F[i, 0]) then Exit;
    Plot.SetSeriesStyle(Index, StatLineColor, 2.0, plsSolid, 'loess trend');
    Plot.SetSeriesData(Index, G, F);
  except
    on E: Exception do ;
  end;
end;

function ResidualName(Kind: TVMResidualType): string;
begin
  case Kind of
    rtResponse: Result := 'Residuals';
    rtPearson: Result := 'Pearson residuals';
    rtWorking: Result := 'Working residuals';
    rtStandardized: Result := 'Standardised residuals';
  else
    Result := 'Deviance residuals';
  end;
end;

function FittedTitle(const M: TVMModel): string;
begin
  if M.Family = famGaussian then Result := 'Fitted values'
  else Result := 'Linear predictor';
end;

{ Fitted values on the scale the residual plots use: the linear
  predictor, as R does for a GLM, where the points spread evenly }
function FittedAxis(const M: TVMModel): TVMobj;
begin
  if M.Family = famGaussian then Result := M.Fitted else Result := M.LinPred;
end;

procedure PlotResidualsVsFitted(Plot: TVMPlot2D; const M: TVMModel; Kind: TVMResidualType);
var
  R, F: TVMobj;
  Lo, Hi: Double;
begin
  if (M.Family = famGaussian) and (Kind = rtDeviance) then Kind := rtResponse;
  R := Residuals(M, Kind);
  F := FittedAxis(M);
  Reset(Plot, 'Residuals vs fitted', FittedTitle(M), ResidualName(Kind));
  Points(Plot, 0, F, R);
  MaxMinValues(F, Hi, Lo);
  Line2(Plot, 1, Lo, 0, Hi, 0, StatRefColor, plsDot);
  Trend(Plot, 2, F, R);
end;

procedure PlotQQ(Plot: TVMPlot2D; const V: TVMobj; const ATitle: string);
var
  Th, Sm: TVMobj;
  A, B, Lo, Hi: Double;
begin
  QQNormal(V, Th, Sm);
  QQLine(Th, Sm, A, B);
  Reset(Plot, ATitle, 'Theoretical quantiles', 'Sample quantiles');
  Points(Plot, 0, Th, Sm);
  MaxMinValues(Th, Hi, Lo);
  Line2(Plot, 1, Lo, A + B * Lo, Hi, A + B * Hi, StatLineColor, plsDash);
end;

procedure PlotQQ(Plot: TVMPlot2D; const M: TVMModel);
begin
  PlotQQ(Plot, Residuals(M, rtStandardized), 'Normal Q-Q');
  Plot.YAxisTitle := 'Standardised residuals';
end;

procedure PlotScaleLocation(Plot: TVMPlot2D; const M: TVMModel);
var
  R, F: TVMobj;
  i: Integer;
begin
  R := Residuals(M, rtStandardized);
  for i := 0 to M.N - 1 do R[i, 0] := Sqrt(Abs(R[i, 0]));
  F := FittedAxis(M);
  Reset(Plot, 'Scale-location', FittedTitle(M), 'sqrt |standardised residual|');
  Points(Plot, 0, F, R);
  Trend(Plot, 1, F, R);
end;

procedure PlotResidualsVsLeverage(Plot: TVMPlot2D; const M: TVMModel);
var
  R: TVMobj;
  Lo, Hi: Double;
begin
  R := Residuals(M, rtStandardized);
  Reset(Plot, 'Residuals vs leverage', 'Leverage', 'Standardised residuals');
  Points(Plot, 0, M.Leverage, R);
  MaxMinValues(M.Leverage, Hi, Lo);
  Line2(Plot, 1, Lo, 0, Hi, 0, StatRefColor, plsDot);
  Trend(Plot, 2, M.Leverage, R);
end;

procedure PlotCooksDistance(Plot: TVMPlot2D; const M: TVMModel);
var
  D, Idx: TVMobj;
  i: Integer;
begin
  D := CooksDistance(M);
  Idx := TVMobj.Create(M.N, 1);
  for i := 0 to M.N - 1 do Idx[i, 0] := i + 1;
  Reset(Plot, 'Cook''s distance', 'Observation', 'Cook''s distance');
  if M.N <= 400 then begin
    Plot.SetSeriesBar(0, StatPointColor, '', 0.6);
    Plot.SetSeriesData(0, Idx, D);
  end else begin
    //too many for bars to be told apart
    Plot.SetSeriesStyle(0, StatPointColor, 1.0, plsSolid);
    Plot.SetSeriesData(0, Idx, D);
  end;
end;

procedure PlotResidualHistogram(Plot: TVMPlot2D; const M: TVMModel; Bins: Integer);
const
  NCurve = 121;
var
  R, C, Cnt, GX, GY: TVMobj;
  W, Lo, Hi: Double;
  i, n: Integer;
begin
  R := Residuals(M, rtStandardized);
  Histogram(R, Bins, C, Cnt, W);
  n := M.N;
  //counts become a density, to sit under the normal curve
  for i := 0 to C.Rows - 1 do Cnt[i, 0] := Cnt[i, 0] / (n * W);
  Reset(Plot, 'Standardised residuals', 'Standardised residual', 'Density');
  Plot.SetSeriesBar(0, StatPointColor, 'residuals', 1.0);
  Plot.SetSeriesData(0, C, Cnt);
  //not Math.Min/Max: with a literal a Single holds exactly they return a Single
  Lo := C[0, 0] - W;
  if Lo > -3.5 then Lo := -3.5;
  Hi := C[C.Rows - 1, 0] + W;
  if Hi < 3.5 then Hi := 3.5;
  GX := TVMobj.Create(NCurve, 1);
  GY := TVMobj.Create(NCurve, 1);
  for i := 0 to NCurve - 1 do begin
    GX[i, 0] := Lo + (Hi - Lo) * i / (NCurve - 1);
    GY[i, 0] := NormalPDF(GX[i, 0]);
  end;
  Plot.SetSeriesStyle(1, StatLineColor, 2.0, plsSolid, 'N(0, 1)');
  Plot.SetSeriesData(1, GX, GY);
end;

procedure PlotObservedVsFitted(Plot: TVMPlot2D; const M: TVMModel);
var
  Lo, Hi: Double;
begin
  Reset(Plot, 'Observed vs fitted', 'Fitted values', M.Response);
  Points(Plot, 0, M.Fitted, M.Y);
  MaxMinValues(M.Fitted, Hi, Lo);
  Line2(Plot, 1, Lo, Lo, Hi, Hi, StatRefColor, plsDash, 'y = x');
  Trend(Plot, 2, M.Fitted, M.Y);
end;

procedure PlotSmooth(Plot: TVMPlot2D; const M: TVMModel; Index: Integer;
  ShowPartialResiduals: Boolean; Level: Double);
const
  NGrid = 200;
var
  X, Fit, SE, Upper, Lower, PX, PR: TVMobj;
  Z: Double;
  i, k: Integer;
  Trm: TVMTerm;
begin
  Trm := SmoothTerm(M, Index);
  SmoothCurve(M, Index, NGrid, X, Fit, SE);
  if M.ScaleKnown then Z := NormalQuantile(0.5 + Level / 2)
  else Z := StudentTQuantile(0.5 + Level / 2, M.DFResidual);
  Upper := TVMobj.Create(NGrid, 1);
  Lower := TVMobj.Create(NGrid, 1);
  for i := 0 to NGrid - 1 do begin
    Upper[i, 0] := Fit[i, 0] + Z * SE[i, 0];
    Lower[i, 0] := Fit[i, 0] - Z * SE[i, 0];
  end;
  Reset(Plot, Format('%s, edf %.2f, with %.0f%% band', [SmoothLabel(Trm), Trm.EDF, 100 * Level]), Trm.Name,
    SmoothLabel(Trm));
  k := 0;
  if ShowPartialResiduals then begin
    SmoothPartialResiduals(M, Index, PX, PR);
    Points(Plot, 0, PX, PR);
    k := 1;
  end;
  //no legend: the title names the smooth, and the dashed lines are its band
  Plot.SetSeriesStyle(k, StatLineColor, 2.0, plsSolid);
  Plot.SetSeriesData(k, X, Fit);
  Plot.SetSeriesStyle(k + 1, StatLineColor, 1.0, plsDash);
  Plot.SetSeriesData(k + 1, X, Upper);
  Plot.SetSeriesStyle(k + 2, StatLineColor, 1.0, plsDash);
  Plot.SetSeriesData(k + 2, X, Lower);
  Line2(Plot, k + 3, X[0, 0], 0, X[NGrid - 1, 0], 0, StatRefColor, plsDot);
end;

procedure PlotLoess(Plot: TVMPlot2D; const L: TVMLoess; const XTitle, YTitle: string;
  Level: Double);
const
  NGrid = 200;
var
  G, F, SE, Upper, Lower: TVMobj;
  Lo, Hi, Z: Double;
  i: Integer;
begin
  MaxMinValues(L.X, Hi, Lo);
  G := TVMobj.Create(NGrid, 1);
  for i := 0 to NGrid - 1 do G[i, 0] := Lo + (Hi - Lo) * i / (NGrid - 1);
  F := Predict(L, G, SE);
  Reset(Plot, Format('Loess, span %.2g, degree %d', [L.Span, L.Degree]), XTitle, YTitle);
  Points(Plot, 0, L.X, L.Y, 'data');
  Plot.SetSeriesStyle(1, StatLineColor, 2.0, plsSolid, 'loess');
  Plot.SetSeriesData(1, G, F);
  if (not IsNan(L.Sigma)) and (L.DFResidual > 1) then begin
    Z := StudentTQuantile(0.5 + Level / 2, L.DFResidual);
    Upper := TVMobj.Create(NGrid, 1);
    Lower := TVMobj.Create(NGrid, 1);
    for i := 0 to NGrid - 1 do begin
      Upper[i, 0] := F[i, 0] + Z * SE[i, 0];
      Lower[i, 0] := F[i, 0] - Z * SE[i, 0];
    end;
    Plot.SetSeriesStyle(2, StatLineColor, 1.0, plsDash, Format('%.0f%% band', [100 * Level]));
    Plot.SetSeriesData(2, G, Upper);
    Plot.SetSeriesStyle(3, StatLineColor, 1.0, plsDash);
    Plot.SetSeriesData(3, G, Lower);
  end;
end;

procedure PlotROC(Plot: TVMPlot2D; const M: TVMModel);
var
  FPR, TPR: TVMobj;
  AUC: Double;
begin
  AUC := ROCCurve(M, FPR, TPR);
  Reset(Plot, Format('ROC curve, area %.3f', [AUC]), 'False positive rate (1 - specificity)',
    'True positive rate (sensitivity)');
  Plot.SetSeriesStyle(0, StatLineColor, 2.0, plsSolid, 'model');
  Plot.SetSeriesData(0, FPR, TPR);
  Line2(Plot, 1, 0, 0, 1, 1, StatRefColor, plsDash, 'chance');
  Plot.LegendCorner := lcBottomRight;
end;

const
  CompareColors: array[0..7] of TColor = (clRed, TColor($00B48246), TColor($00309030),
    TColor($00A03090), TColor($000080E0), TColor($00808000), clBlack, TColor($004040A0));

procedure PlotROCCompare(Plot: TVMPlot2D; const Evals: array of TVMEvaluation;
  const Names: array of string);
var
  k: Integer;
  FPR, TPR: TVMobj;
  AUC: Double;
begin
  assert((Length(Evals) >= 1) and (Length(Evals) <= 8), 'PlotROCCompare : one to eight evaluations');
  assert(Length(Names) = Length(Evals), 'PlotROCCompare : one name for each evaluation');
  Reset(Plot, 'ROC curves', 'False positive rate (1 - specificity)',
    'True positive rate (sensitivity)');
  for k := 0 to High(Evals) do begin
    AUC := ROCCurve(Evals[k].Predicted, Evals[k].Observed, FPR, TPR);
    Plot.SetSeriesStyle(k, CompareColors[k], 2.0, plsSolid, Format('%s, area %.3f', [Names[k], AUC]));
    Plot.SetSeriesData(k, FPR, TPR);
  end;
  Line2(Plot, Length(Evals), 0, 0, 1, 1, StatRefColor, plsDash, 'chance');
  Plot.LegendCorner := lcBottomRight;
end;

procedure PlotCalibration(Plot: TVMPlot2D; const Evals: array of TVMEvaluation;
  const Names: array of string);
var
  k: Integer;
begin
  assert((Length(Evals) >= 1) and (Length(Evals) <= 8), 'PlotCalibration : one to eight evaluations');
  assert(Length(Names) = Length(Evals), 'PlotCalibration : one name for each evaluation');
  Reset(Plot, 'Calibration by groups of predicted probability', 'Mean predicted probability',
    'Observed rate');
  for k := 0 to High(Evals) do begin
    assert(Evals[k].IsBinary, 'PlotCalibration : the evaluation is not of a 0/1 outcome');
    Plot.SetSeriesStyle(k, CompareColors[k], 1.5, plsSolid, Names[k], pmsCircle, 7.0);
    Plot.SetSeriesData(k, Evals[k].CalPredicted, Evals[k].CalObserved);
  end;
  Line2(Plot, Length(Evals), 0, 0, 1, 1, StatRefColor, plsDash, 'y = x');
  Plot.LegendCorner := lcTopLeft;
end;

procedure PlotDiagnostics(ResidPlot, QQPlot, ScalePlot, LeveragePlot: TVMPlot2D;
  const M: TVMModel);
begin
  PlotResidualsVsFitted(ResidPlot, M);
  PlotQQ(QQPlot, M);
  PlotScaleLocation(ScalePlot, M);
  PlotResidualsVsLeverage(LeveragePlot, M);
end;

end.
