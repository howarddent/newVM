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

unit uaescoremain;

{*******************************************************************************

     An A&E risk score - points for conscious level, respiratory rate
     and blood pressure that add up to a score for the risk of death,
     made from the bins of demos/a&e cutpoints, and tested on rows held
     back. The arithmetic is in uaescore.pas.

     THE DATA are those of demos/AandE. The program reads
     data/a_and_e_data.csv in the newVM tree (failing that,
     ~/data/stats data/a_and_e_data.csv), or takes
     --data=<file>, or the "Open CSV" button. Outcome 1 is taken to be
     death.

     HOW THE SCORE IS MADE
       1. Each predictor is cut into bins by CalcBins (the R function
          calcbins; see demos/a&e cutpoints), with the variance chosen
          in "Bins: variance of" - the smooth's (as calcbins), the
          linear predictor's, or the binomial mu(1 - mu), the one the
          bin count is derived for. The binomial gives far fewer bins
          and can leave conscious level as a single bin, which then
          scores nothing.
       2. A logistic regression of the outcome on the three sets of bins
          gives each bin's log odds of death against the lowest-risk bin
          of its predictor.
       3. Those are divided by the size of a point and rounded. At the
          default, 0.35, a point multiplies the odds of death by 1.42.
          Adjacent bins that come to the same points are one band.
       4. A patient's score is the sum of the three. A logistic
          regression of the outcome on the score turns it into a risk.
     A smaller point gives a longer, finer scale and a slightly better
     ROC area; the combo box tries others.

     THE MEMO has the points, each bin's log odds, the patients and
     deaths at each score with the sensitivity and specificity of
     "score at or above", three risk bands (fitted risk under 20 %, 20
     to 45 %, and over), and the ROC area of the score beside those of
     the binned model before rounding and of a GAM with smooths of the
     same predictors.

     "Repeat 100 splits" is the honest test: on each of 100 fresh random
     2/3 - 1/3 splits the bins, the points and the risk equation are all
     made from the training rows and the score is then worked out for
     the test rows. It reports the test ROC area of the score, of the
     binned model unrounded, of the GAM and of a logistic regression
     with the predictors linear, and the score's calibration slope and
     Brier score. All of it is one hospital's data: it says nothing
     about another place or time.

     FOUR PLOTS
       top left      death rate at each score, with the fitted risk
       top right     patients at each score
       bottom left   ROC curves: the score and the GAM, all rows
       bottom right  sensitivity and specificity of "score at or above"

     COMMAND LINE: --data=<file>, --point=<log odds> (0.35), --var=<0|1|2>,
     --guards=0 (the guards off; see CalcBins), --minrows=<n> (40),
     --repeats=<n> (100), --seed=<n> (the splits use seeds n, n+1, ...;
     without it they are new every time) and --snapshot=<prefix>, which
     runs the splits, saves the plots as <prefix>_<n>.png and the window
     as a BMP, prints the memo and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls, Spin,
  newVM, newVMI, newVMData, newVMstats, uVMPlot2D, uVMStatPlots, uaebins, uaescore;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FTbl: TVMDataTable;
    FHaveData, FBusy: Boolean;
    FFileName: string;
    FSys: TScoreSystem;
    FScore, FY: TVMobj;
    FRisk, FGam: TVMModel;
    FRepeatText: TStringList;
    FSnapshot: string;
    FStarted: Boolean;
    pnlLeft, pnlPlots: TPanel;
    cmbPoint, cmbVar: TComboBox;
    cbGuards: TCheckBox;
    seMinRows: TSpinEdit;
    lblPoint, lblVar, lblFile: TLabel;
    btnOpen, btnRepeat: TButton;
    memSummary: TMemo;
    FPlots: array[0..3] of TVMPlot2D;
    function PointSize: Double;
    function BinVariance: TBinVariance;
    function MaxLevels: Integer;
    function MinRows: Integer;
    procedure Start(Data: PtrInt);
    procedure LoadFile(const AFileName: string);
    procedure Calculate;
    procedure ShowResults;
    procedure RepeatSplits(Count: Integer);
    procedure PlotsResize(Sender: TObject);
    procedure PointChanged(Sender: TObject);
    procedure RepeatClicked(Sender: TObject);
    procedure OpenClicked(Sender: TObject);
    procedure SnapshotException(Sender: TObject; E: Exception);
    procedure DoSnapshot;
  public
    destructor Destroy; override;
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  PointSizes: array[0..4] of Double = (0.15, 0.25, 0.35, 0.5, 0.7);
  DefaultRepeats = 100;
  LowRisk = 0.20;
  HighRisk = 0.45;
  GamFormula = 'Outcome ~ CLfactor + s(Respiratory Rate) + s(Blood Pressure)';
  LinFormula = 'Outcome ~ CLfactor + Respiratory Rate + Blood Pressure';

function AUCOf(const Score, Y: TVMobj): Double;
var
  F, T: TVMobj;
begin
  Result := ROCCurve(Score, Y, F, T);
end;

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  k, Sel: Integer;
  P: Double;
begin
  FRepeatText := TStringList.Create;
  FSnapshot := Application.GetOptionValue('snapshot');
  if FSnapshot <> '' then Application.OnException := @SnapshotException;

  pnlLeft := TPanel.Create(Self);
  pnlLeft.Parent := Self;
  pnlLeft.Align := alLeft;
  pnlLeft.Width := 640;
  pnlLeft.BevelOuter := bvNone;

  lblPoint := TLabel.Create(Self);
  lblPoint.Parent := pnlLeft;
  lblPoint.SetBounds(8, 14, 150, 18);
  lblPoint.Caption := 'One point is log odds of';

  cmbPoint := TComboBox.Create(Self);
  cmbPoint.Parent := pnlLeft;
  cmbPoint.SetBounds(170, 10, 190, 26);
  cmbPoint.Style := csDropDownList;
  P := StrToFloatDef(Application.GetOptionValue('point'), 0.35);
  Sel := 2;
  for k := 0 to High(PointSizes) do begin
    cmbPoint.Items.Add(Format('%.2f  (odds x %.2f)', [PointSizes[k], Exp(PointSizes[k])]));
    if Abs(PointSizes[k] - P) < 0.01 then Sel := k;
  end;
  cmbPoint.ItemIndex := Sel;

  btnRepeat := TButton.Create(Self);
  btnRepeat.Parent := pnlLeft;
  btnRepeat.SetBounds(372, 10, 150, 26);
  btnRepeat.Caption := Format('Repeat %d splits', [DefaultRepeats]);

  btnOpen := TButton.Create(Self);
  btnOpen.Parent := pnlLeft;
  btnOpen.SetBounds(532, 10, 100, 26);
  btnOpen.Caption := 'Open CSV...';

  lblVar := TLabel.Create(Self);
  lblVar.Parent := pnlLeft;
  lblVar.SetBounds(8, 48, 150, 18);
  lblVar.Caption := 'Bins: variance of';

  cmbVar := TComboBox.Create(Self);
  cmbVar.Parent := pnlLeft;
  cmbVar.SetBounds(170, 44, 352, 26);
  cmbVar.Style := csDropDownList;
  cmbVar.Items.Add('the smooth s(x)');
  cmbVar.Items.Add('the whole linear predictor');
  cmbVar.Items.Add('the outcome, binomial mu(1 - mu)');
  cmbVar.ItemIndex := EnsureRange(StrToIntDef(Application.GetOptionValue('var'), 0), 0, 2);

  lblFile := TLabel.Create(Self);
  lblFile.Parent := pnlLeft;
  lblFile.SetBounds(8, 110, 620, 18);
  lblFile.Caption := 'No data loaded';

  cbGuards := TCheckBox.Create(Self);
  cbGuards.Parent := pnlLeft;
  cbGuards.SetBounds(8, 80, 155, 22);
  cbGuards.Caption := 'Guards: min rows';
  cbGuards.Hint := Format('Keep every level of a predictor with %d values or fewer, and merge a bin ' +
    'with fewer rows than this into its neighbour', [DefaultMaxLevels]);
  cbGuards.ShowHint := True;
  cbGuards.Checked := Application.GetOptionValue('guards') <> '0';

  seMinRows := TSpinEdit.Create(Self);
  seMinRows.Parent := pnlLeft;
  seMinRows.SetBounds(170, 78, 70, 26);
  seMinRows.MinValue := 1;
  seMinRows.MaxValue := 1000;
  seMinRows.Value := EnsureRange(StrToIntDef(Application.GetOptionValue('minrows'), DefaultMinRows), 1, 1000);

  memSummary := TMemo.Create(Self);
  memSummary.Parent := pnlLeft;
  memSummary.SetBounds(8, 132, 624, 100);
  memSummary.Anchors := [akLeft, akTop, akRight, akBottom];
  memSummary.Height := pnlLeft.ClientHeight - 140;
  memSummary.ReadOnly := True;
  memSummary.ScrollBars := ssAutoBoth;
  memSummary.WordWrap := False;
  {$IFDEF WINDOWS}
  memSummary.Font.Name := 'Consolas';
  {$ELSE}
  memSummary.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  {$ENDIF}
  memSummary.Font.Size := 9;

  pnlPlots := TPanel.Create(Self);
  pnlPlots.Parent := Self;
  pnlPlots.Align := alClient;
  pnlPlots.BevelOuter := bvNone;
  pnlPlots.OnResize := @PlotsResize;
  for k := 0 to 3 do begin
    FPlots[k] := TVMPlot2D.Create(Self);
    FPlots[k].Parent := pnlPlots;
  end;

  cmbPoint.OnChange := @PointChanged;
  cmbVar.OnChange := @PointChanged;
  cbGuards.OnChange := @PointChanged;
  seMinRows.OnEditingDone := @PointChanged;
  btnRepeat.OnClick := @RepeatClicked;
  btnOpen.OnClick := @OpenClicked;
end;

destructor TForm1.Destroy;
begin
  FRepeatText.Free;
  inherited Destroy;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if not FStarted then begin
    FStarted := True;
    Application.QueueAsyncCall(@Start, 0);
  end;
end;

procedure TForm1.Start(Data: PtrInt);
var
  F: string;
begin
  F := Application.GetOptionValue('data');
  if F = '' then
  begin
    //the repository's copy, in data/ at the top of the newVM tree
    F := ExpandFileName(ExtractFilePath(Application.ExeName) + '..' + PathDelim + '..' + PathDelim + 'data' +
      PathDelim + 'a_and_e_data.csv');
    if not FileExists(F) then
      F := GetUserDir + 'data' + PathDelim + 'stats data' + PathDelim + 'a_and_e_data.csv';
  end;
  if FileExists(F) then LoadFile(F)
  else begin
    memSummary.Lines.Text := 'Data file not found:' + LineEnding + '  ' + F + LineEnding +
      LineEnding + 'Use "Open CSV..." or start with --data=<file>.';
    if FSnapshot <> '' then begin
      WriteLn(StdErr, 'data file not found: ', F);
      Halt(1);
    end;
  end;
  if FSnapshot <> '' then DoSnapshot;
end;

procedure TForm1.LoadFile(const AFileName: string);
begin
  try
    FTbl := TVMDataTable.LoadCSV(AFileName);
    //the file's own spelling
    if FTbl.HasColumn('Resiratory Rate') then
      FTbl.RenameColumn('Resiratory Rate', 'Respiratory Rate');
    FTbl := FTbl.CompleteCases([ScoreResponse, ScoreVarNames[0], ScoreVarNames[1], ScoreVarNames[2]]);
    //conscious level again as a factor, for the comparison models
    FTbl.AddContinuous('CLfactor', FTbl.Numeric('Conscious Level'));
    FTbl.AsCategorical('CLfactor');
    FFileName := AFileName;
    FHaveData := True;
    FRepeatText.Clear;
    Calculate;
  except
    on E: Exception do begin
      FHaveData := False;
      if FSnapshot <> '' then raise;
      memSummary.Lines.Text := 'Could not use ' + AFileName + ':' + LineEnding + E.Message;
      lblFile.Caption := 'No data loaded';
    end;
  end;
end;

function TForm1.PointSize: Double;
begin
  Result := PointSizes[EnsureRange(cmbPoint.ItemIndex, 0, High(PointSizes))];
end;

function TForm1.BinVariance: TBinVariance;
begin
  Result := TBinVariance(EnsureRange(cmbVar.ItemIndex, 0, Ord(High(TBinVariance))));
end;

//the guards' settings for CalcBins, 0 when they are off
function TForm1.MaxLevels: Integer;
begin
  if cbGuards.Checked then Result := DefaultMaxLevels else Result := 0;
end;

function TForm1.MinRows: Integer;
begin
  if cbGuards.Checked then Result := seMinRows.Value else Result := 0;
end;

procedure TForm1.Calculate;
begin
  if not FHaveData then Exit;
  Screen.Cursor := crHourGlass;
  try
    FY := FTbl.Numeric(ScoreResponse);
    DeriveBins(FTbl, FSys, 10, BinVariance, MaxLevels, MinRows);
    DerivePoints(FTbl, FSys, PointSize);
    FScore := ScoreOf(FTbl, FSys);
    FRisk := ScoreRisk(FScore, FY);
    FGam := FitGAM(FTbl, GamFormula, famBinomial);
    lblFile.Caption := Format('%s: %d rows', [ExtractFileName(FFileName), FTbl.RowCount]);
  finally
    Screen.Cursor := crDefault;
  end;
  ShowResults;
end;

procedure TForm1.ShowResults;
var
  L: TStrings;
  v, b, k, i, NS, NPos, NNeg: Integer;
  Cnt, Dth, CumN, CumD: array of Integer;
  BandN, BandD: array[0..2] of Integer;
  BandLo, BandHi: array[0..2] of Integer;
  Risk: Double;
  From: string;
  SX, SRate, SRisk, SCount, SSens, SSpec: TVMobj;
  EScore, EGam: TVMEvaluation;
const
  BandName: array[0..2] of string = ('low', 'medium', 'high');
begin
  if not FHaveData then Exit;
  NS := FSys.MaxScore + 1;
  SetLength(Cnt, NS); SetLength(Dth, NS); SetLength(CumN, NS); SetLength(CumD, NS);
  for k := 0 to NS - 1 do begin
    Cnt[k] := 0; Dth[k] := 0;
  end;
  NPos := 0;
  for i := 0 to FTbl.RowCount - 1 do begin
    k := Round(FScore[i, 0]);
    Inc(Cnt[k]);
    if FY[i, 0] = 1 then begin
      Inc(Dth[k]);
      Inc(NPos);
    end;
  end;
  NNeg := FTbl.RowCount - NPos;
  for k := NS - 1 downto 0 do begin
    CumN[k] := Cnt[k];
    CumD[k] := Dth[k];
    if k < NS - 1 then begin
      Inc(CumN[k], CumN[k + 1]);
      Inc(CumD[k], CumD[k + 1]);
    end;
  end;

  L := memSummary.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add('A RISK SCORE FOR DEATH FROM THE BIN CUTPOINTS');
    L.Add(Format('One point is %.2f of log odds: it multiplies the odds of death by %.2f.',
      [FSys.PointSize, Exp(FSys.PointSize)]));
    L.Add('Bins from CalcBins with the variance of ' + cmbVar.Items[cmbVar.ItemIndex] + '.');
    if cbGuards.Checked then
      L.Add(Format('Guards: every level kept for a predictor with %d values or fewer; ' +
        'bins of fewer than %d rows merged into a neighbour.', [DefaultMaxLevels, seMinRows.Value]))
    else
      L.Add('Guards off: the walk''s bins as they come.');
    L.Add('');
    L.Add('THE POINTS (add the three)');
    AddPointsTable(L, FSys);
    L.Add(Format('Score from 0 to %d.  Risk of death = 1 / (1 + exp(-(%.3f + %.3f x score)))',
      [FSys.MaxScore, FRisk.Coef[0, 0], FRisk.Coef[1, 0]]));
    L.Add('');
    L.Add('BY SCORE, all rows');
    L.Add(Format('%6s %7s %7s %8s %8s  | %s', ['score', 'rows', 'died', 'rate', 'fitted',
      'score at or above:  rows    sens    spec']));
    for k := 0 to NS - 1 do begin
      Risk := 1 / (1 + Exp(-(FRisk.Coef[0, 0] + FRisk.Coef[1, 0] * k)));
      L.Add(Format('%6d %7d %7d %8.3f %8.3f  | %24d %7.3f %7.3f', [k, Cnt[k], Dth[k],
        Dth[k] / Max(Cnt[k], 1), Risk, CumN[k], CumD[k] / NPos, 1 - (CumN[k] - CumD[k]) / NNeg]));
    end;
    L.Add('');
    L.Add(Format('THREE BANDS by fitted risk: under %.0f%%, %.0f to %.0f%%, and over',
      [100 * LowRisk, 100 * LowRisk, 100 * HighRisk]));
    for b := 0 to 2 do begin
      BandN[b] := 0; BandD[b] := 0; BandLo[b] := MaxInt; BandHi[b] := -1;
    end;
    for k := 0 to NS - 1 do begin
      Risk := 1 / (1 + Exp(-(FRisk.Coef[0, 0] + FRisk.Coef[1, 0] * k)));
      if Risk < LowRisk then b := 0 else if Risk < HighRisk then b := 1 else b := 2;
      Inc(BandN[b], Cnt[k]);
      Inc(BandD[b], Dth[k]);
      BandLo[b] := Min(BandLo[b], k);
      BandHi[b] := Max(BandHi[b], k);
    end;
    for b := 0 to 2 do
      if BandHi[b] >= 0 then
        L.Add(Format('  %-7s score %2d to %2d  %5d rows, %5d died (%.1f%%)', [BandName[b],
          BandLo[b], BandHi[b], BandN[b], BandD[b], 100 * BandD[b] / Max(BandN[b], 1)]));
    L.Add('');
    L.Add('ROC AREA, all rows (the rows everything was made from, so a little flattering)');
    L.Add(Format('  the score                                   %.4f', [AUCOf(FScore, FY)]));
    L.Add(Format('  the binned model before rounding to points  %.4f',
      [AUCOf(ScoreOf(FTbl, FSys, True), FY)]));
    L.Add(Format('  GAM with smooths of the same predictors     %.4f', [AUCOf(FGam.Fitted, FY)]));
    if FRepeatText.Count > 0 then begin
      L.Add('');
      L.AddStrings(FRepeatText);
    end else begin
      L.Add('');
      L.Add(Format('"Repeat %d splits" tests it on rows held back.', [DefaultRepeats]));
    end;
    L.Add('');
    L.Add('EACH BIN: log odds of death against its predictor''s lowest-risk bin');
    for v := 0 to ScoreVars - 1 do begin
      L.Add('  ' + ScoreVarNames[v]);
      for b := 0 to High(FSys.Points[v]) do begin
        if b = 0 then From := 'lowest' else From := 'from ' + FloatToStr(FSys.Cuts[v][b - 1]);
        L.Add(Format('    %-12s %7.3f  -> %d', [From, FSys.LogOdds[v][b], FSys.Points[v][b]]));
      end;
    end;
    L.Add('');
    L.Add('One hospital''s data: this says nothing about another place or time.');
  finally
    L.EndUpdate;
  end;
  memSummary.SelStart := 0;

  //the plots
  SX := TVMobj.Create(NS, 1);
  SRate := TVMobj.Create(NS, 1);
  SRisk := TVMobj.Create(NS, 1);
  SCount := TVMobj.Create(NS, 1);
  SSens := TVMobj.Create(NS, 1);
  SSpec := TVMobj.Create(NS, 1);
  for k := 0 to NS - 1 do begin
    SX[k, 0] := k;
    SRate[k, 0] := Dth[k] / Max(Cnt[k], 1);
    SRisk[k, 0] := 1 / (1 + Exp(-(FRisk.Coef[0, 0] + FRisk.Coef[1, 0] * k)));
    SCount[k, 0] := Cnt[k];
    SSens[k, 0] := CumD[k] / NPos;
    SSpec[k, 0] := 1 - (CumN[k] - CumD[k]) / NNeg;
  end;
  for i := 0 to 3 do begin
    FPlots[i].ClearSeries;
    FPlots[i].ClearXBands;
    FPlots[i].ClearXMarkers;
    FPlots[i].ClearXTickLabels;
    for k := 0 to FPlots[i].Series.Count - 1 do FPlots[i].Series[k].PlotType := pstLine;
  end;

  FPlots[0].Title := 'Death rate by score';
  FPlots[0].XAxisTitle := 'Score';
  FPlots[0].YAxisTitle := 'Proportion who died';
  FPlots[0].LegendCorner := lcTopLeft;
  FPlots[0].SetData(SX, [SRate, SRisk]);
  FPlots[0].SetSeriesBar(0, TColor($00B48246), 'observed');
  FPlots[0].SetSeriesStyle(1, clRed, 2.0, plsSolid, 'fitted risk', pmsCircle, 6.0);

  FPlots[1].Title := 'Patients at each score';
  FPlots[1].XAxisTitle := 'Score';
  FPlots[1].YAxisTitle := 'Patients';
  FPlots[1].SetData(SX, [SCount]);
  FPlots[1].SetSeriesBar(0, TColor($00B48246), '');

  EScore := EvaluateModel(FRisk);
  EGam := EvaluateModel(FGam);
  PlotROCCompare(FPlots[2], [EScore, EGam], ['score', 'GAM, smooths']);
  FPlots[2].Title := 'ROC, all rows';

  FPlots[3].Title := 'Calling "score at or above" a death';
  FPlots[3].XAxisTitle := 'Score at or above';
  FPlots[3].YAxisTitle := 'Proportion';
  FPlots[3].LegendCorner := lcBottomRight;
  FPlots[3].SetData(SX, [SSens, SSpec]);
  FPlots[3].SetSeriesStyle(0, clRed, 2.0, plsSolid, 'sensitivity', pmsCircle, 6.0);
  FPlots[3].SetSeriesStyle(1, TColor($00B48246), 2.0, plsSolid, 'specificity', pmsCircle, 6.0);
end;

{ The honest test: bins, points and risk equation from the training rows
  of each split, the score then worked out for the test rows }
procedure TForm1.RepeatSplits(Count: Integer);
const
  NStat = 7;
  StatName: array[0..NStat - 1] of string = (
    'ROC area: the score',
    'ROC area: the score, on its own training rows',
    'ROC area: binned model before rounding',
    'ROC area: GAM with smooths',
    'ROC area: logistic, predictors linear',
    'the score''s calibration slope',
    'the score''s Brier score');
var
  V: array[0..NStat - 1] of TVMobj;
  NRR, NBP: TVMobj;
  Tr, Te: TVMDataTable;
  S: TScoreSystem;
  MR, MG, ML: TVMModel;
  E: TVMEvaluation;
  YTr, YTe: TVMobj;
  i, k: Integer;
  Seed0: Cardinal;
  Lo, Hi: Double;
  T0: QWord;
begin
  if not FHaveData or FBusy or (Count < 2) then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  T0 := GetTickCount64;
  Seed0 := StrToDWordDef(Application.GetOptionValue('seed'), 0);
  try
    for k := 0 to NStat - 1 do V[k] := TVMobj.Create(Count, 1);
    NRR := TVMobj.Create(Count, 1);
    NBP := TVMobj.Create(Count, 1);
    for i := 0 to Count - 1 do begin
      //seed 0: a new split every call
      if Seed0 = 0 then FTbl.TrainTestSplit(Tr, Te, 2 / 3, 0, ScoreResponse)
      else FTbl.TrainTestSplit(Tr, Te, 2 / 3, Seed0 + Cardinal(i), ScoreResponse);
      YTr := Tr.Numeric(ScoreResponse);
      YTe := Te.Numeric(ScoreResponse);
      S := Default(TScoreSystem);
      DeriveBins(Tr, S, 10, BinVariance, MaxLevels, MinRows);
      DerivePoints(Tr, S, PointSize);
      NRR[i, 0] := Length(S.Cuts[1]) + 1;
      NBP[i, 0] := Length(S.Cuts[2]) + 1;
      V[0][i, 0] := AUCOf(ScoreOf(Te, S), YTe);
      V[1][i, 0] := AUCOf(ScoreOf(Tr, S), YTr);
      V[2][i, 0] := AUCOf(ScoreOf(Te, S, True), YTe);
      MG := FitGAM(Tr, GamFormula, famBinomial);
      V[3][i, 0] := AUCOf(Predict(MG, Te), YTe);
      ML := FitGLM(Tr, LinFormula, famBinomial);
      V[4][i, 0] := AUCOf(Predict(ML, Te), YTe);
      MR := ScoreRisk(ScoreOf(Tr, S), YTr);
      E := EvaluateModel(MR, ScoreTable(ScoreOf(Te, S), YTe));
      V[5][i, 0] := E.CalSlope;
      V[6][i, 0] := E.Brier;
      if FSnapshot = '' then begin
        lblFile.Caption := Format('split %d of %d ...', [i + 1, Count]);
        Application.ProcessMessages;
      end;
    end;
    FRepeatText.Clear;
    FRepeatText.Add(Format('%d RANDOM 2/3 - 1/3 SPLITS (%.1f s)', [Count, (GetTickCount64 - T0) / 1000]));
    FRepeatText.Add('Bins, points and risk equation from the training rows; figures from the test rows.');
    FRepeatText.Add(Format('  %-46s %7s %7s %7s %7s', ['', 'mean', 'SD', 'lowest', 'highest']));
    for k := 0 to NStat - 1 do begin
      MaxMinValues(V[k], Hi, Lo);
      FRepeatText.Add(Format('  %-46s %7.4f %7.4f %7.4f %7.4f', [StatName[k], SampleMean(V[k]),
        SampleStdDev(V[k]), Lo, Hi]));
    end;
    MaxMinValues(NRR, Hi, Lo);
    FRepeatText.Add(Format('  The training rows gave %.0f to %.0f respiratory rate bins', [Lo, Hi]));
    MaxMinValues(NBP, Hi, Lo);
    FRepeatText.Add(Format('  and %.0f to %.0f blood pressure bins.', [Lo, Hi]));
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
  lblFile.Caption := Format('%s: %d rows', [ExtractFileName(FFileName), FTbl.RowCount]);
  ShowResults;
end;

procedure TForm1.PlotsResize(Sender: TObject);
var
  k, CW, CH: Integer;
begin
  CW := pnlPlots.ClientWidth div 2;
  CH := pnlPlots.ClientHeight div 2;
  for k := 0 to 3 do
    FPlots[k].SetBounds((k mod 2) * CW, (k div 2) * CH, CW, CH);
end;

procedure TForm1.PointChanged(Sender: TObject);
begin
  if FBusy then Exit;
  FRepeatText.Clear;   //they were for another size of point or other bins
  Calculate;
end;

procedure TForm1.RepeatClicked(Sender: TObject);
begin
  RepeatSplits(DefaultRepeats);
end;

procedure TForm1.OpenClicked(Sender: TObject);
var
  Dlg: TOpenDialog;
begin
  Dlg := TOpenDialog.Create(Self);
  try
    Dlg.Filter := 'CSV files|*.csv|All files|*';
    if FFileName <> '' then Dlg.InitialDir := ExtractFilePath(FFileName);
    if Dlg.Execute then LoadFile(Dlg.FileName);
  finally
    Dlg.Free;
  end;
end;

// --snapshot runs unattended: report an exception and quit rather than
// leave the LCL's modal dialog waiting for a click
procedure TForm1.SnapshotException(Sender: TObject; E: Exception);
begin
  WriteLn(StdErr, 'error: ', E.ClassName, ': ', E.Message);
  Halt(2);
end;

procedure TForm1.DoSnapshot;
var
  k: Integer;
  F: string;
  Bmp: TBitmap;
begin
  RepeatSplits(StrToIntDef(Application.GetOptionValue('repeats'), DefaultRepeats));
  Application.ProcessMessages;
  WriteLn(memSummary.Lines.Text);
  for k := 0 to 3 do begin
    F := Format('%s_%d.png', [FSnapshot, k]);
    if FPlots[k].SaveToPNG(F) then WriteLn('saved ', F)
    else begin
      WriteLn(StdErr, 'could not save ', F);
      ExitCode := 1;
    end;
  end;
  Bmp := GetFormImage;
  try
    Bmp.SaveToFile(FSnapshot + '_window.bmp');
  finally
    Bmp.Free;
  end;
  Application.Terminate;
end;

end.
