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

unit uaescore;

{*******************************************************************************

     A points score from binned predictors - the arithmetic of
     demos/a&e score, with no form, on newVMData and newVMstats.

       DeriveBins     each predictor's cutpoints, by CalcBins
                      (demos/a&e cutpoints/uaebins.pas)
       DerivePoints   a logistic regression of the outcome on the bins
                      as factors; each bin's coefficient against the
                      lowest-risk bin of its predictor, divided by the
                      size of a point and rounded, is its points
       ScoreOf        each row's total
       ScoreRisk      the logistic regression of the outcome on the
                      total, which turns a score into a risk

     A bin with no rows in the table the points come from takes its
     lower neighbour's points.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, newVM, newVMI, newVMData, newVMstats, uaebins;

const
  ScoreVars = 3;
  ScoreVarNames: array[0..ScoreVars - 1] of string = ('Conscious Level', 'Respiratory Rate',
    'Blood Pressure');
  ScoreResponse = 'Outcome';

type
  TDoubleArr = array of Double;
  TIntArr = array of Integer;

  TScoreSystem = record
    PointSize: Double;                           //log odds to a point
    Cuts: array[0..ScoreVars - 1] of TDoubleArr; //lower edge of every bin after the first
    LogOdds: array[0..ScoreVars - 1] of TDoubleArr;  //each bin against its predictor's lowest
    Points: array[0..ScoreVars - 1] of TIntArr;
    MaxScore: Integer;
    BinModel: TVMModel;                          //the logistic regression on the bins
  end;

{ The bin of X: the number of cuts at or below it }
function BinOf(X: Double; const Cuts: TDoubleArr): Integer;
{ Variance: which v CalcBins divides the squared step by (TBinVariance in
  uaebins.pas); bvBinomial, mu(1 - mu), is the one its bin count is
  derived for }
procedure DeriveBins(const T: TVMDataTable; var S: TScoreSystem; K: Integer = 10;
  Variance: TBinVariance = bvSmooth; MaxLevels: Integer = 0; MinRows: Integer = 0);
procedure DerivePoints(const T: TVMDataTable; var S: TScoreSystem; PointSize: Double);
{ (RowCount,1). Unrounded gives the sum of the bins' log odds instead:
  the binned model's own linear predictor, less its intercept. }
function ScoreOf(const T: TVMDataTable; const S: TScoreSystem; Unrounded: Boolean = False): TVMobj;
{ Outcome ~ Score, binomial: risk = 1 / (1 + exp(-(Coef[0] + Coef[1] score))) }
function ScoreRisk(const Score, Outcome: TVMobj): TVMModel;
function ScoreTable(const Score, Outcome: TVMobj): TVMDataTable;
{ The points as a table to print, adjacent bins with the same points merged }
procedure AddPointsTable(L: TStrings; const S: TScoreSystem);

implementation

const
  BinCol: array[0..ScoreVars - 1] of string = ('CLbin', 'RRbin', 'BPbin');

function BinOf(X: Double; const Cuts: TDoubleArr): Integer;
var
  k: Integer;
begin
  Result := 0;
  for k := 0 to High(Cuts) do
    if X >= Cuts[k] then Result := k + 1;
end;

procedure DeriveBins(const T: TVMDataTable; var S: TScoreSystem; K: Integer;
  Variance: TBinVariance; MaxLevels: Integer; MinRows: Integer);
var
  v, b: Integer;
  R: TBinResult;
begin
  for v := 0 to ScoreVars - 1 do begin
    R := CalcBins(T, ScoreResponse, ScoreVarNames[v], K, Variance, MaxLevels, MinRows);
    SetLength(S.Cuts[v], R.NCuts - 1);
    for b := 1 to R.NCuts - 1 do S.Cuts[v][b - 1] := R.Cuts[b];
    S.LogOdds[v] := nil;
    S.Points[v] := nil;
  end;
end;

{ The outcome and each predictor's bin as a categorical column, the
  labels two digits so that the levels sort in bin order }
function Binned(const T: TVMDataTable; const S: TScoreSystem): TVMDataTable;
var
  v, r: Integer;
  Lab: array of string;
  X: TVMobj;
begin
  Result := Default(TVMDataTable);
  Result.AddContinuous(ScoreResponse, T.Numeric(ScoreResponse));
  SetLength(Lab, T.RowCount);
  for v := 0 to ScoreVars - 1 do begin
    X := T.Numeric(ScoreVarNames[v]);
    for r := 0 to T.RowCount - 1 do Lab[r] := Format('%.2d', [BinOf(X[r, 0], S.Cuts[v])]);
    Result.AddCategorical(BinCol[v], Lab);
  end;
end;

procedure DerivePoints(const T: TVMDataTable; var S: TScoreSystem; PointSize: Double);
var
  v, b, i, nb, Top: Integer;
  Lo: Double;
  Have: Boolean;
  Formula: string;
begin
  assert(PointSize > 0, 'DerivePoints : PointSize must be positive');
  S.PointSize := PointSize;
  //a predictor left as one bin (no cuts) is a one-level factor, which a
  //GLM can't take: it is left out and scores 0 for everyone
  Formula := '';
  for v := 0 to ScoreVars - 1 do
    if Length(S.Cuts[v]) > 0 then begin
      if Formula <> '' then Formula := Formula + ' + ';
      Formula := Formula + BinCol[v];
    end;
  if Formula = '' then Formula := '1';
  S.BinModel := FitGLM(Binned(T, S), ScoreResponse + ' ~ ' + Formula, famBinomial);
  S.MaxScore := 0;
  for v := 0 to ScoreVars - 1 do begin
    nb := Length(S.Cuts[v]) + 1;
    SetLength(S.LogOdds[v], nb);
    SetLength(S.Points[v], nb);
    for b := 0 to nb - 1 do begin
      //the first bin present is the reference, with no coefficient
      Have := False;
      S.LogOdds[v][b] := 0;
      for i := 0 to S.BinModel.P - 1 do
        if S.BinModel.CoefNames[i] = BinCol[v] + Format('%.2d', [b]) then begin
          S.LogOdds[v][b] := S.BinModel.Coef[i, 0];
          Have := True;
        end;
      if (not Have) and (b > 0) then S.LogOdds[v][b] := S.LogOdds[v][b - 1];
    end;
    Lo := S.LogOdds[v][0];
    for b := 1 to nb - 1 do Lo := Min(Lo, S.LogOdds[v][b]);
    Top := 0;
    for b := 0 to nb - 1 do begin
      S.LogOdds[v][b] := S.LogOdds[v][b] - Lo;
      S.Points[v][b] := Round(S.LogOdds[v][b] / PointSize);
      Top := Max(Top, S.Points[v][b]);
    end;
    Inc(S.MaxScore, Top);
  end;
end;

function ScoreOf(const T: TVMDataTable; const S: TScoreSystem; Unrounded: Boolean): TVMobj;
var
  v, r, b: Integer;
  X: TVMobj;
begin
  Result := TVMobj.Create(T.RowCount, 1);
  for v := 0 to ScoreVars - 1 do begin
    X := T.Numeric(ScoreVarNames[v]);
    for r := 0 to T.RowCount - 1 do begin
      b := BinOf(X[r, 0], S.Cuts[v]);
      if Unrounded then Result[r, 0] := Result[r, 0] + S.LogOdds[v][b]
      else Result[r, 0] := Result[r, 0] + S.Points[v][b];
    end;
  end;
end;

function ScoreTable(const Score, Outcome: TVMobj): TVMDataTable;
begin
  Result := Default(TVMDataTable);
  Result.AddContinuous(ScoreResponse, Outcome);
  Result.AddContinuous('Score', Score);
end;

function ScoreRisk(const Score, Outcome: TVMobj): TVMModel;
begin
  Result := FitGLM(ScoreTable(Score, Outcome), ScoreResponse + ' ~ Score', famBinomial);
end;

procedure AddPointsTable(L: TStrings; const S: TScoreSystem);
var
  v, b, b0: Integer;
  Lo, Hi, Band: string;
begin
  for v := 0 to ScoreVars - 1 do begin
    L.Add(Format('  %-28s %6s', [ScoreVarNames[v], 'points']));
    b0 := 0;
    for b := 0 to High(S.Points[v]) do
      if (b = High(S.Points[v])) or (S.Points[v][b + 1] <> S.Points[v][b]) then begin
        if b0 > 0 then Lo := FloatToStr(S.Cuts[v][b0 - 1]) else Lo := '';
        if b < High(S.Points[v]) then Hi := FloatToStr(S.Cuts[v][b]) else Hi := '';
        if (Lo = '') and (Hi = '') then Band := 'any'
        else if Lo = '' then Band := 'under ' + Hi
        else if Hi = '' then Band := Lo + ' or more'
        else Band := Lo + ' to under ' + Hi;
        L.Add(Format('    %-26s %6d', [Band, S.Points[v][b]]));
        b0 := b + 1;
      end;
  end;
end;

end.
