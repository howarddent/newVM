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

     THE METHOD is O'Brien's: O'Brien SM. Cutpoint selection for
     categorizing a continuous predictor. Biometrics 2004;60(2):504-509,
     doi:10.1111/j.0006-341X.2004.00196.x, PMID 15180677 - a
     nonparametric estimate of the regression function put into the
     formula for the asymptotically optimum categorization. (Checked
     against the abstract only; the full text has not been read here.)

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, newVM, newVMI, newVMData, newVMstats;

type
  { v in dstar = (step in mu)^2 / v:
      bvSmooth     the smooth's pointwise variance (SmoothAtValues), logit
                   scale - the nearest to R's gam $var, as calcbins had it;
      bvPredictor  the whole linear predictor's (Predict), logit scale;
      bvBinomial   mu (1 - mu), the variance of one row's 0/1 outcome, on
                   the probability scale with the step. This is the v the
                   bin count (1/6)^(1/3) sum d is optimal for: a bin of
                   width h over a slope f' has squared bias f'^2 h^2 / 12
                   and its mean variance sigma^2 / (N g h), whose minimum,
                   h^3 = 6 sigma^2 / (N g f'^2), gives that count with
                   sigma^2 = Var(y | x). The smooth's variance falls as
                   1/N and depends on the smoothing, so it gives more bins. }
  TBinVariance = (bvSmooth, bvPredictor, bvBinomial);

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
    { What the guards did (CalcBins' MaxLevels and MinRows). Starts,
      RSize, RMean and NBins stay the walk's own, as R prints them;
      Cuts, Size and Deaths are after the guards. }
    NLevels: Integer;            //distinct values of x
    LevelsKept: Boolean;         //every level made a bin, the walk set aside
    Merged: Integer;             //bins merged into a neighbour for having too few rows
  end;

const
  //the apps' defaults for the two guards
  DefaultMaxLevels = 8;
  DefaultMinRows = 40;

{ The R function calcbins: bins for XName from a binomial GAM of
  Response on it. K is the smooth's basis size; Variance says which v
  divides the squared step (TBinVariance).

  Two guards, both off at 0, for where the formula's assumptions fail:
    MaxLevels  a predictor with at most this many distinct values keeps
               one bin a level. The bin count is derived for a smooth
               curve over many x; a jump between two levels is a single
               small term of sum d, so the walk can merge levels whose
               death rates differ widely (conscious level 3 and 4).
    MinRows    a bin with fewer rows is merged into the neighbour whose
               death rate is nearer (the only one at either end),
               smallest first, until none is left. Without it the walk
               can leave a few rows in a sparse tail, whose rate (and a
               score's log odds) are noise. }
function CalcBins(const T: TVMDataTable; const Response, XName: string; K: Integer;
  Variance: TBinVariance; MaxLevels: Integer = 0; MinRows: Integer = 0): TBinResult;

implementation

{ Size and Deaths of every bin from Cuts }
procedure CountBins(var R: TBinResult);
var
  i, b: Integer;
begin
  SetLength(R.Size, R.NCuts);
  SetLength(R.Deaths, R.NCuts);
  for b := 0 to R.NCuts - 1 do begin
    R.Size[b] := 0;
    R.Deaths[b] := 0;
  end;
  b := 0;
  for i := 0 to R.N - 1 do begin
    while (b < R.NCuts - 1) and (R.X[i, 0] >= R.Cuts[b + 1]) do Inc(b);
    Inc(R.Size[b]);
    if R.Y[i, 0] = 1 then Inc(R.Deaths[b]);
  end;
end;

procedure ApplyGuards(var R: TBinResult; MaxLevels, MinRows: Integer);
var
  i, b, Small, Into: Integer;
  RateB: Double;
begin
  R.NLevels := 1;
  for i := 1 to R.N - 1 do
    if R.X[i, 0] <> R.X[i - 1, 0] then Inc(R.NLevels);
  R.LevelsKept := False;
  R.Merged := 0;
  if (MaxLevels > 0) and (R.NLevels <= MaxLevels) and (R.NLevels > R.NCuts) then begin
    SetLength(R.Cuts, R.NLevels);
    R.NCuts := 0;
    for i := 0 to R.N - 1 do
      if (i = 0) or (R.X[i, 0] <> R.X[i - 1, 0]) then begin
        R.Cuts[R.NCuts] := R.X[i, 0];
        Inc(R.NCuts);
      end;
    R.LevelsKept := True;
    CountBins(R);
  end;
  if MinRows <= 0 then Exit;
  repeat
    Small := -1;
    for b := 0 to R.NCuts - 1 do
      if (R.Size[b] < MinRows) and ((Small < 0) or (R.Size[b] < R.Size[Small])) then Small := b;
    if (Small < 0) or (R.NCuts < 2) then Break;
    if Small = 0 then Into := 1
    else if Small = R.NCuts - 1 then Into := Small - 1
    else begin
      RateB := R.Deaths[Small] / Max(R.Size[Small], 1);
      if Abs(R.Deaths[Small - 1] / R.Size[Small - 1] - RateB) <=
         Abs(R.Deaths[Small + 1] / R.Size[Small + 1] - RateB) then Into := Small - 1
      else Into := Small + 1;
    end;
    //merging two neighbours removes the upper one's start
    b := Max(Small, Into);
    for i := b to R.NCuts - 2 do R.Cuts[i] := R.Cuts[i + 1];
    Dec(R.NCuts);
    SetLength(R.Cuts, R.NCuts);
    Inc(R.Merged);
    CountBins(R);
  until False;
end;

function CalcBins(const T: TVMDataTable; const Response, XName: string; K: Integer;
  Variance: TBinVariance; MaxLevels: Integer; MinRows: Integer): TBinResult;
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
  Result.V := TVMobj.Create(N, 1);
  if Variance = bvBinomial then
    for i := 0 to N - 1 do Result.V[i, 0] := Result.Mu[i, 0] * (1 - Result.Mu[i, 0])
  else begin
    if Variance = bvPredictor then
      Fit := Predict(Result.Model, S, SE, False)
    else
      SmoothAtValues(Result.Model, 0, Result.X, Fit, SE);
    for i := 0 to N - 1 do Result.V[i, 0] := Sqr(SE[i, 0]);
  end;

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
  CountBins(Result);
  ApplyGuards(Result, MaxLevels, MinRows);
end;

end.
