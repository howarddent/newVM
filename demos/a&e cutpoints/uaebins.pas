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

unit uaebins;

{*******************************************************************************

     CalcBins - bin cutpoints for one predictor from a binomial GAM of a
     0/1 outcome on it: the R function calcbins, on newVMstats. The
     algorithm, and what is kept from and differs from the R code, are
     in uaecutmain.pas's header. It is in a unit of its own, with no
     form, so that demos/a&e score can use it too.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, newVM, newVMI, newVMData, newVMstats;

type
  TBinResult = record
    XName: string;
    Model: TVMModel;
    N: Integer;
    X, Y, Mu, V: TVMobj;         //(N,1), sorted by X
    K0, K00, DelSum, DelStarSum: Double;
    NBins: Integer;
    Starts: array of Double;     //a bin is x >= Starts[j], up to the next start
    RSize: array of Integer;     //as the R code counts: without the row a bin starts at
    RMean: array of Double;
    { The distinct starts, and every row from each up to the next. The
      walk can start two bins at one value when the fitted probability
      jumps far enough there to pass two thresholds; that leaves an
      empty bin in R's printout and is one cut. }
    NCuts: Integer;              //bins with rows in them
    Cuts: array of Double;       //their starts; Cuts[0] is the lowest x
    Size, Deaths: array of Integer;
  end;

{ The R function calcbins: bins for XName from a binomial GAM of
  Response on it. K is the smooth's basis size. WholePredictor takes the
  variance of the linear predictor in place of the smooth's own. }
function CalcBins(const T: TVMDataTable; const Response, XName: string; K: Integer;
  WholePredictor: Boolean): TBinResult;

implementation

function CalcBins(const T: TVMDataTable; const Response, XName: string; K: Integer;
  WholePredictor: Boolean): TBinResult;
var
  S: TVMDataTable;
  Fit, SE: TVMobj;
  DelStar, Del: array of Double;
  BinSum: array of Double;
  N, i, j, LSize, b: Integer;
  FSum, D: Double;
begin
  //rows with both values, in order of the predictor (calcbins is given them so)
  S := T.CompleteCases([Response, XName]).SortBy(XName);
  N := S.RowCount;
  Result.XName := XName;
  Result.N := N;
  Result.X := S.Numeric(XName);
  Result.Y := S.Numeric(Response);

  //gam(response ~ s(explan), family = binomial)
  Result.Model := FitGAM(S, Format('%s ~ s(%s, k=%d)', [Response, XName, K]), famBinomial);
  Result.Mu := Result.Model.Fitted;
  if WholePredictor then begin
    Fit := Predict(Result.Model, S, SE, False);
  end else
    SmoothAtValues(Result.Model, 0, Result.X, Fit, SE);
  Result.V := TVMobj.Create(N, 1);
  for i := 0 to N - 1 do Result.V[i, 0] := Sqr(SE[i, 0]);

  //delstar[i+1] = (mu[i+1] - mu[i])^2 / yvar[i]; R's last one is NA and dropped
  SetLength(DelStar, N);
  SetLength(Del, N);
  DelStar[0] := 0;
  Result.DelStarSum := 0;
  for i := 0 to N - 2 do begin
    D := Result.Mu[i + 1, 0] - Result.Mu[i, 0];
    if (D <> 0) and (Result.V[i, 0] > 0) then DelStar[i + 1] := D * D / Result.V[i, 0]
    else DelStar[i + 1] := 0;
    Result.DelStarSum := Result.DelStarSum + DelStar[i + 1];
  end;
  Result.K0 := Power(Result.DelStarSum * N * 1.0 * N / 6, 1 / 3);
  Result.DelSum := 0;
  for i := 0 to N - 1 do begin
    Del[i] := Power(DelStar[i], 1 / 3);
    Result.DelSum := Result.DelSum + Del[i];
  end;
  Result.K00 := Power(1 / 6, 1 / 3) * Result.DelSum;
  if Result.DelSum <= 0 then
    raise EVMStats.CreateFmt('CalcBins : the fitted probability does not change with %s', [XName]);

  //the walk
  SetLength(Result.Starts, N + 1);
  SetLength(Result.RSize, N + 1);
  SetLength(BinSum, N + 1);
  for i := 0 to N do begin
    BinSum[i] := 0;
    Result.RSize[i] := 0;
  end;
  FSum := 0;
  LSize := 0;
  j := 0;
  Result.Starts[0] := Result.X[0, 0];
  for i := 0 to N - 1 do begin
    FSum := FSum + Del[i] / Result.DelSum;
    if FSum >= (j + 1) / Result.K00 then begin
      Result.RSize[j] := LSize;
      LSize := 0;
      Inc(j);
      Result.Starts[j] := Result.X[i, 0];
    end else begin
      BinSum[j] := BinSum[j] + Result.Y[i, 0];
      Inc(LSize);
    end;
  end;
  Result.RSize[j] := LSize;
  Result.NBins := j + 1;
  SetLength(Result.Starts, Result.NBins);
  SetLength(Result.RSize, Result.NBins);
  SetLength(Result.RMean, Result.NBins);
  for b := 0 to Result.NBins - 1 do
    if Result.RSize[b] > 0 then Result.RMean[b] := BinSum[b] / Result.RSize[b]
    else Result.RMean[b] := NaN;

  //the distinct starts, and every row from each up to the next
  SetLength(Result.Cuts, Result.NBins);
  Result.NCuts := 0;
  for b := 0 to Result.NBins - 1 do
    if (b = 0) or (Result.Starts[b] > Result.Cuts[Result.NCuts - 1]) then begin
      Result.Cuts[Result.NCuts] := Result.Starts[b];
      Inc(Result.NCuts);
    end;
  SetLength(Result.Cuts, Result.NCuts);
  SetLength(Result.Size, Result.NCuts);
  SetLength(Result.Deaths, Result.NCuts);
  for b := 0 to Result.NCuts - 1 do begin
    Result.Size[b] := 0;
    Result.Deaths[b] := 0;
  end;
  b := 0;
  for i := 0 to N - 1 do begin
    while (b < Result.NCuts - 1) and (Result.X[i, 0] >= Result.Cuts[b + 1]) do Inc(b);
    Inc(Result.Size[b]);
    if Result.Y[i, 0] = 1 then Inc(Result.Deaths[b]);
  end;
end;

end.
