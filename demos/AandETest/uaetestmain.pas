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

unit uaetestmain;

{*******************************************************************************

     A&E outcome models tested on rows held back - a demo of
     TVMDataTable.TrainTestSplit (newVMData.pas) and EvaluateModel,
     EvaluationTable and YoudenThreshold (newVMstats.pas), with
     PlotROCCompare and PlotCalibration (Graphs/uVMStatPlots.pas).

     THE DATA are those of demos/AandE - sex, conscious level,
     respiratory rate, heart rate, blood pressure and outcome (1 = died)
     of patients seen in accident and emergency - The program reads
     data/a_and_e_data.csv in the newVM tree (failing that,
     ~/data/stats data/a_and_e_data.csv),
     or takes --data=<file>, or the "Open CSV" button.

     WHAT IT DOES. The rows are shared out at random into a training
     set (two thirds unless another share is picked) and a test set. The
     three models of AandE - logistic regression, the same with the
     conscious level x respiratory rate interaction, and the GAM - are
     fitted to the training rows only, and each then predicts the test
     rows, which it has never seen. A model always looks better on the
     rows it was fitted to; the test rows say what to expect of it on
     new patients.

     THE SPLIT IS A NEW ONE EVERY TIME: at each start, and at each click
     of "New split". Its seed is shown, and --seed=<n> (or the seed box
     and "Use seed") brings a particular split back. With "Same death
     rate in both sets" ticked the split is stratified by Outcome.

     THE MEMO has the split, the three models' test performance side by
     side, the chosen model's training performance against its test
     performance, and that model's full test report (the 2 x 2 table and
     the calibration groups). The classification threshold is either 0.5
     or the one that maximises sensitivity + specificity on the TRAINING
     rows (Youden's index) - never chosen on the test rows, which would
     be marking one's own homework.

     "Repeat 50 splits" does exactly that with fresh random splits and
     reports the mean, standard deviation and range of each model's
     test figures: one split is one draw, and the spread shows how far
     a single one can be trusted.

     FOUR PLOTS
       top left      ROC curves of the chosen model, training and test
       top right     its calibration, by tenths of predicted risk
       bottom left   test ROC curves of the three models
       bottom right  sensitivity and specificity on the test rows
                     against the threshold, the one in use marked

     COMMAND LINE: --data=<file>, --model=<0..2>, --seed=<n>,
     --repeats=<n> and --snapshot=<prefix>, which saves the four plots
     of each model as <prefix>_<logit|inter|gam>_<n>.png and the window
     as a BMP, prints the memo, runs the repeated splits and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls,
  Spin, newVM, newVMI, newVMData, newVMstats, uVMPlot2D, uVMStatPlots;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FRaw: TVMDataTable;          //as loaded
    FHaveData: Boolean;
    FFileName: string;
    FTbl: TVMDataTable;          //the rows shared out
    FTrain, FTest: TVMDataTable;
    FSeed: Cardinal;
    FModels: array[0..2] of TVMModel;        //fitted to FTrain
    FThreshold: array[0..2] of Double;
    FEvTrain, FEvTest: array[0..2] of TVMEvaluation;
    FNExcluded: Integer;
    FRepeatText: TStringList;
    FSnapshot: string;
    FStarted, FBusy: Boolean;
    pnlLeft, pnlPlots: TPanel;
    rgModel, rgThreshold: TRadioGroup;
    cbOutliers, cbStratify: TCheckBox;
    cmbShare: TComboBox;
    seSeed: TSpinEdit;
    btnOpen, btnSplit, btnSeed, btnRepeat: TButton;
    lblFile, lblShare, lblSeed: TLabel;
    memSummary: TMemo;
    FPlots: array[0..3] of TVMPlot2D;
    function TrainShare: Double;
    procedure Start(Data: PtrInt);
    procedure LoadFile(const AFileName: string);
    procedure NewSplit(Seed: Cardinal);
    procedure FitAndEvaluate(const Train, Test: TVMDataTable; out Models: array of TVMModel;
      out Thr: array of Double; out EvTrain, EvTest: array of TVMEvaluation);
    procedure ShowResults;
    procedure PlotThresholds(Plot: TVMPlot2D; const E: TVMEvaluation);
    procedure RepeatSplits(Count: Integer);
    procedure PlotsResize(Sender: TObject);
    procedure ModelChanged(Sender: TObject);
    procedure ThresholdChanged(Sender: TObject);
    procedure SplitClicked(Sender: TObject);
    procedure SeedClicked(Sender: TObject);
    procedure RepeatClicked(Sender: TObject);
    procedure ResplitNeeded(Sender: TObject);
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
  Formulas: array[0..2] of string = (
    'Outcome ~ Sex + Conscious Level + Respiratory Rate + Heart Rate + Blood Pressure',
    'Outcome ~ Sex + Conscious Level*Respiratory Rate + Heart Rate + Blood Pressure',
    'Outcome ~ Sex + Conscious Level + s(Respiratory Rate) + s(Heart Rate) + s(Blood Pressure)');
  ModelName: array[0..2] of string = ('Logistic', 'Interaction', 'GAM');
  ModelTag: array[0..2] of string = ('logit', 'inter', 'gam');
  MaxHeartRate = 300;
  ShareText: array[0..3] of string = ('2/3 training, 1/3 test', '1/2 and 1/2',
    '3/4 and 1/4', '4/5 and 1/5');
  DefaultRepeats = 50;

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  k: Integer;
begin
  Randomize;   //the seeds of the splits are drawn with Random
  FRepeatText := TStringList.Create;
  FSnapshot := Application.GetOptionValue('snapshot');
  if FSnapshot <> '' then Application.OnException := @SnapshotException;

  pnlLeft := TPanel.Create(Self);
  pnlLeft.Parent := Self;
  pnlLeft.Align := alLeft;
  pnlLeft.Width := 640;
  pnlLeft.BevelOuter := bvNone;

  rgModel := TRadioGroup.Create(Self);
  rgModel.Parent := pnlLeft;
  rgModel.SetBounds(8, 8, 300, 96);
  rgModel.Caption := 'Model shown';
  rgModel.Items.Add('Logistic regression');
  rgModel.Items.Add('Logistic with an interaction');
  rgModel.Items.Add('Generalised additive model');
  rgModel.ItemIndex := EnsureRange(StrToIntDef(Application.GetOptionValue('model'), 2), 0, 2);

  rgThreshold := TRadioGroup.Create(Self);
  rgThreshold.Parent := pnlLeft;
  rgThreshold.SetBounds(320, 8, 312, 74);
  rgThreshold.Caption := 'Call it a death when the probability is at least';
  rgThreshold.Items.Add('0.5');
  rgThreshold.Items.Add('the best cut on the training rows');
  rgThreshold.ItemIndex := 1;

  btnOpen := TButton.Create(Self);
  btnOpen.Parent := pnlLeft;
  btnOpen.SetBounds(532, 86, 100, 26);
  btnOpen.Caption := 'Open CSV...';

  lblShare := TLabel.Create(Self);
  lblShare.Parent := pnlLeft;
  lblShare.SetBounds(8, 116, 40, 18);
  lblShare.Caption := 'Split';

  cmbShare := TComboBox.Create(Self);
  cmbShare.Parent := pnlLeft;
  cmbShare.SetBounds(48, 112, 200, 26);
  cmbShare.Style := csDropDownList;
  for k := 0 to High(ShareText) do cmbShare.Items.Add(ShareText[k]);
  cmbShare.ItemIndex := 0;

  cbStratify := TCheckBox.Create(Self);
  cbStratify.Parent := pnlLeft;
  cbStratify.SetBounds(260, 114, 250, 22);
  cbStratify.Caption := 'Same death rate in both sets';
  cbStratify.Checked := True;

  cbOutliers := TCheckBox.Create(Self);
  cbOutliers.Parent := pnlLeft;
  cbOutliers.SetBounds(320, 88, 200, 22);
  cbOutliers.Caption := Format('No heart rates over %d', [MaxHeartRate]);
  cbOutliers.Checked := True;

  btnSplit := TButton.Create(Self);
  btnSplit.Parent := pnlLeft;
  btnSplit.SetBounds(8, 144, 110, 26);
  btnSplit.Caption := 'New split';

  lblSeed := TLabel.Create(Self);
  lblSeed.Parent := pnlLeft;
  lblSeed.SetBounds(130, 149, 36, 18);
  lblSeed.Caption := 'seed';

  seSeed := TSpinEdit.Create(Self);
  seSeed.Parent := pnlLeft;
  seSeed.SetBounds(166, 144, 130, 26);
  seSeed.MinValue := 1;
  seSeed.MaxValue := MaxInt;

  btnSeed := TButton.Create(Self);
  btnSeed.Parent := pnlLeft;
  btnSeed.SetBounds(302, 144, 90, 26);
  btnSeed.Caption := 'Use seed';

  btnRepeat := TButton.Create(Self);
  btnRepeat.Parent := pnlLeft;
  btnRepeat.SetBounds(482, 144, 150, 26);
  btnRepeat.Caption := Format('Repeat %d splits', [DefaultRepeats]);

  lblFile := TLabel.Create(Self);
  lblFile.Parent := pnlLeft;
  lblFile.SetBounds(8, 176, 620, 18);
  lblFile.Caption := 'No data loaded';

  memSummary := TMemo.Create(Self);
  memSummary.Parent := pnlLeft;
  memSummary.SetBounds(8, 198, 624, 100);
  memSummary.Anchors := [akLeft, akTop, akRight, akBottom];
  memSummary.Height := pnlLeft.ClientHeight - 206;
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

  //wired up last, so setting the controls above does nothing
  rgModel.OnSelectionChanged := @ModelChanged;
  rgThreshold.OnSelectionChanged := @ThresholdChanged;
  cmbShare.OnChange := @ResplitNeeded;
  cbStratify.OnChange := @ResplitNeeded;
  cbOutliers.OnChange := @ResplitNeeded;
  btnSplit.OnClick := @SplitClicked;
  btnSeed.OnClick := @SeedClicked;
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
  //after the window is up: the plots' GL contexts exist only once shown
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

function RandomSeed: Cardinal;
begin
  Result := Cardinal(Random(MaxInt - 1)) + 1;
end;

procedure TForm1.LoadFile(const AFileName: string);
begin
  try
    FRaw := TVMDataTable.LoadCSV(AFileName);
    //the file's own spelling
    if FRaw.HasColumn('Resiratory Rate') then
      FRaw.RenameColumn('Resiratory Rate', 'Respiratory Rate');
    FRaw.AsCategorical('Sex');
    FRaw.AsCategorical('Conscious Level');
    FFileName := AFileName;
    FHaveData := True;
    //a new split at every start, unless one is asked for by its seed
    NewSplit(StrToDWordDef(Application.GetOptionValue('seed'), RandomSeed));
  except
    on E: Exception do begin
      FHaveData := False;
      if FSnapshot <> '' then raise;
      memSummary.Lines.Text := 'Could not use ' + AFileName + ':' + LineEnding + E.Message;
      lblFile.Caption := 'No data loaded';
    end;
  end;
end;

function TForm1.TrainShare: Double;
begin
  case cmbShare.ItemIndex of
    1: Result := 1 / 2;
    2: Result := 3 / 4;
    3: Result := 4 / 5;
  else Result := 2 / 3;
  end;
end;

{ Fits the three models to Train and evaluates each on Train and on Test,
  at 0.5 or at the threshold that does best on Train }
procedure TForm1.FitAndEvaluate(const Train, Test: TVMDataTable; out Models: array of TVMModel;
  out Thr: array of Double; out EvTrain, EvTest: array of TVMEvaluation);
var
  k: Integer;
begin
  for k := 0 to 2 do begin
    if k < 2 then Models[k] := FitGLM(Train, Formulas[k], famBinomial)
    else Models[k] := FitGAM(Train, Formulas[k], famBinomial);
    if rgThreshold.ItemIndex = 1 then Thr[k] := YoudenThreshold(Models[k])
    else Thr[k] := 0.5;
    EvTrain[k] := EvaluateModel(Models[k], Thr[k]);
    EvTest[k] := EvaluateModel(Models[k], Test, Thr[k]);
  end;
end;

procedure TForm1.NewSplit(Seed: Cardinal);
var
  Strat: string;
begin
  if not FHaveData then Exit;
  Screen.Cursor := crHourGlass;
  try
    FTbl := FRaw;
    FNExcluded := 0;
    if cbOutliers.Checked then begin
      FTbl := FRaw.SelectRows(Find(FRaw.Numeric('Heart Rate'), cmpLE, MaxHeartRate));
      FNExcluded := FRaw.RowCount - FTbl.RowCount;
    end;
    FSeed := Seed;
    seSeed.Value := Integer(Seed and $7FFFFFFF);
    if cbStratify.Checked then Strat := 'Outcome' else Strat := '';
    FTbl.TrainTestSplit(FTrain, FTest, TrainShare, FSeed, Strat);
    FitAndEvaluate(FTrain, FTest, FModels, FThreshold, FEvTrain, FEvTest);
    FRepeatText.Clear;
    lblFile.Caption := Format('%s: %d rows, %d to train on and %d to test on (seed %u)',
      [ExtractFileName(FFileName), FTbl.RowCount, FTrain.RowCount, FTest.RowCount, FSeed]);
  finally
    Screen.Cursor := crDefault;
  end;
  ShowResults;
end;

procedure TForm1.ShowResults;
var
  Idx, k: Integer;
  SL: TStringList;
  L: TStrings;

  procedure AddList(S: TStringList);
  begin
    try
      L.AddStrings(S);
    finally
      S.Free;
    end;
  end;

begin
  if not FHaveData then Exit;
  Idx := rgModel.ItemIndex;
  L := memSummary.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add('THE SPLIT');
    L.Add(Format('%d rows shared out at random, seed %u%s.', [FTbl.RowCount, FSeed,
      BoolToStr(cbStratify.Checked, ', keeping the death rate the same in both sets', '')]));
    if FNExcluded > 0 then
      L.Add(Format('(%d rows with a heart rate over %d left out first.)', [FNExcluded, MaxHeartRate]));
    L.Add(Format('  training  %5d rows, %4d died (%.1f%%)', [FEvTrain[0].N, FEvTrain[0].NEvents,
      100 * FEvTrain[0].MeanObserved]));
    L.Add(Format('  test      %5d rows, %4d died (%.1f%%)', [FEvTest[0].N, FEvTest[0].NEvents,
      100 * FEvTest[0].MeanObserved]));
    L.Add('The models are fitted to the training rows and have never seen the test rows.');
    L.Add('');
    L.Add('THE THREE MODELS ON THE TEST ROWS');
    AddList(EvaluationTable(FEvTest, ModelName));
    L.Add('');
    L.Add('  and on the rows they were fitted to (ROC area, with AIC):');
    for k := 0 to 2 do
      L.Add(Format('  %-12s training %.4f  test %.4f  AIC %.1f', [ModelName[k], FEvTrain[k].AUC,
        FEvTest[k].AUC, FModels[k].AIC]));
    if rgThreshold.ItemIndex = 1 then
      L.Add('The threshold is the one with the greatest sensitivity + specificity on the training rows.');
    L.Add('');
    L.Add(UpperCase(rgModel.Items[Idx]) + ': TRAINING AGAINST TEST');
    L.Add(FModels[Idx].Formula);
    AddList(EvaluationTable([FEvTrain[Idx], FEvTest[Idx]], ['training', 'test']));
    L.Add('A calibration slope under 1 on the test rows says the predictions are too extreme.');
    L.Add('');
    L.Add(UpperCase(rgModel.Items[Idx]) + ': THE TEST ROWS IN FULL');
    AddList(Summary(FEvTest[Idx]));
    if FRepeatText.Count > 0 then begin
      L.Add('');
      L.AddStrings(FRepeatText);
    end;
    L.Add('');
    L.Add('THE MODEL AS FITTED TO THE TRAINING ROWS');
    SL := Summary(FModels[Idx]);
    AddList(SL);
  finally
    L.EndUpdate;
  end;
  memSummary.SelStart := 0;

  PlotROCCompare(FPlots[0], [FEvTrain[Idx], FEvTest[Idx]], ['training', 'test']);
  FPlots[0].Title := ModelName[Idx] + ': ROC, training and test rows';
  PlotCalibration(FPlots[1], [FEvTrain[Idx], FEvTest[Idx]], ['training', 'test']);
  FPlots[1].Title := ModelName[Idx] + ': calibration by tenths of predicted risk';
  FPlots[1].XAxisTitle := 'Mean predicted probability of death';
  FPlots[1].YAxisTitle := 'Proportion who died';
  PlotROCCompare(FPlots[2], FEvTest, ModelName);
  FPlots[2].Title := 'The three models on the test rows';
  PlotThresholds(FPlots[3], FEvTest[Idx]);
end;

{ Sensitivity and specificity on the evaluated rows at every threshold
  from 0 to 1, with the threshold in use marked }
procedure TForm1.PlotThresholds(Plot: TVMPlot2D; const E: TVMEvaluation);
const
  NT = 201;
var
  T, Sens, Spec: TVMobj;
  i, r, TP, TN, NPos, NNeg: Integer;
  Thr: Double;
begin
  T := TVMobj.Create(NT, 1);
  Sens := TVMobj.Create(NT, 1);
  Spec := TVMobj.Create(NT, 1);
  NPos := E.NEvents;
  NNeg := E.N - NPos;
  for i := 0 to NT - 1 do begin
    Thr := i / (NT - 1);
    TP := 0; TN := 0;
    for r := 0 to E.N - 1 do
      if E.Predicted[r, 0] >= Thr then begin
        if E.Observed[r, 0] = 1 then Inc(TP);
      end else if E.Observed[r, 0] = 0 then Inc(TN);
    T[i, 0] := Thr;
    Sens[i, 0] := TP / NPos;
    Spec[i, 0] := TN / NNeg;
  end;
  Plot.ClearSeries;
  Plot.ClearXBands;
  Plot.ClearXMarkers;
  Plot.ClearXTickLabels;
  Plot.Title := ModelName[rgModel.ItemIndex] + ': test rows, by threshold';
  Plot.XAxisTitle := 'Probability at or above which a death is predicted';
  Plot.YAxisTitle := 'Proportion';
  Plot.LegendCorner := lcBottomRight;
  Plot.SetData(T, [Sens, Spec]);
  Plot.SetSeriesStyle(0, clRed, 2.0, plsSolid, Format('sensitivity (%.2f)', [E.Sensitivity]));
  Plot.SetSeriesStyle(1, TColor($00B48246), 2.0, plsSolid, Format('specificity (%.2f)', [E.Specificity]));
  Plot.AddXMarker(E.Threshold, clBlack, Format('threshold %.3f', [E.Threshold]));
end;

{ Fresh random splits, the three models fitted and tested on each: the
  mean, standard deviation and range of what the test rows said }
procedure TForm1.RepeatSplits(Count: Integer);
const
  NStat = 5;
  StatName: array[0..NStat - 1] of string = ('ROC area, test', 'ROC area, training',
    'Brier score, test', 'Calibration slope, test', 'Accuracy, test');
var
  V: array[0..2, 0..NStat - 1] of TVMobj;
  Tr, Te: TVMDataTable;
  Ms: array[0..2] of TVMModel;
  Thr: array[0..2] of Double;
  ETr, ETe: array[0..2] of TVMEvaluation;
  i, k, s: Integer;
  Strat: string;
  Lo, Hi: Double;
  T0: QWord;
begin
  if not FHaveData or FBusy then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  T0 := GetTickCount64;
  try
    for k := 0 to 2 do
      for s := 0 to NStat - 1 do V[k, s] := TVMobj.Create(Count, 1);
    if cbStratify.Checked then Strat := 'Outcome' else Strat := '';
    for i := 0 to Count - 1 do begin
      //Seed 0: TrainTestSplit draws a new split itself each call
      FTbl.TrainTestSplit(Tr, Te, TrainShare, 0, Strat);
      FitAndEvaluate(Tr, Te, Ms, Thr, ETr, ETe);
      for k := 0 to 2 do begin
        V[k, 0][i, 0] := ETe[k].AUC;
        V[k, 1][i, 0] := ETr[k].AUC;
        V[k, 2][i, 0] := ETe[k].Brier;
        V[k, 3][i, 0] := ETe[k].CalSlope;
        V[k, 4][i, 0] := ETe[k].Accuracy;
      end;
      if FSnapshot = '' then begin
        lblFile.Caption := Format('split %d of %d ...', [i + 1, Count]);
        Application.ProcessMessages;
      end;
    end;
    FRepeatText.Clear;
    FRepeatText.Add(Format('%d FRESH RANDOM SPLITS (%.1f s)', [Count, (GetTickCount64 - T0) / 1000]));
    FRepeatText.Add('Each: the three models fitted to the training rows and tested on the rest.');
    for s := 0 to NStat - 1 do begin
      FRepeatText.Add(StatName[s]);
      FRepeatText.Add(Format('  %-12s %8s %8s %8s %8s', ['', 'mean', 'SD', 'lowest', 'highest']));
      for k := 0 to 2 do begin
        MaxMinValues(V[k, s], Hi, Lo);
        FRepeatText.Add(Format('  %-12s %8.4f %8.4f %8.4f %8.4f', [ModelName[k],
          SampleMean(V[k, s]), SampleStdDev(V[k, s]), Lo, Hi]));
      end;
    end;
    FRepeatText.Add('The SD is how far one split''s figure can be from another''s by chance alone.');
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
  lblFile.Caption := Format('%s: %d rows, %d to train on and %d to test on (seed %u)',
    [ExtractFileName(FFileName), FTbl.RowCount, FTrain.RowCount, FTest.RowCount, FSeed]);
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

procedure TForm1.ModelChanged(Sender: TObject);
begin
  ShowResults;
end;

procedure TForm1.ThresholdChanged(Sender: TObject);
begin
  //the same split, cut at the other threshold
  if FHaveData and not FBusy then NewSplit(FSeed);
end;

procedure TForm1.SplitClicked(Sender: TObject);
begin
  if not FBusy then NewSplit(RandomSeed);
end;

procedure TForm1.SeedClicked(Sender: TObject);
begin
  if not FBusy then NewSplit(Cardinal(seSeed.Value));
end;

procedure TForm1.RepeatClicked(Sender: TObject);
begin
  RepeatSplits(DefaultRepeats);
end;

procedure TForm1.ResplitNeeded(Sender: TObject);
begin
  //other rows, or another share of them: the same seed, so only that changes
  if FHaveData and not FBusy then NewSplit(FSeed);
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
  m, k: Integer;
  F: string;
  Bmp: TBitmap;
begin
  RepeatSplits(StrToIntDef(Application.GetOptionValue('repeats'), DefaultRepeats));
  for m := 0 to 2 do begin
    rgModel.ItemIndex := m;
    ShowResults;
    Application.ProcessMessages;
    WriteLn(memSummary.Lines.Text);
    for k := 0 to 3 do begin
      F := Format('%s_%s_%d.png', [FSnapshot, ModelTag[m], k]);
      if FPlots[k].SaveToPNG(F) then WriteLn('saved ', F)
      else begin
        WriteLn(StdErr, 'could not save ', F);
        ExitCode := 1;
      end;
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
