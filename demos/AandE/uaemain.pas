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

unit uaemain;

{*******************************************************************************

     A&E outcome models - a demo of newVMData.pas (the table),
     newVMstats.pas (the models) and Graphs/uVMStatPlots.pas (the plots).

     THE DATA is a CSV of patients seen in accident and emergency:
     Sex (0/1), Conscious Level (1-4), respiratory rate, heart rate,
     systolic blood pressure and Outcome (0/1). It is anonymous
     and is in the repository, data/a_and_e_data.csv at the top of the
     newVM tree; the program reads that copy (failing that,
     ~/data/stats data/a_and_e_data.csv),
     or takes --data=<file>, or the "Open CSV" button.
     Outcome 1 is taken to be death: it is the outcome of every patient
     with a blood pressure of 0, and its rate rises from 21 % at
     conscious level 4 to 60 % at level 1.

     THREE MODELS of the probability of death, all binomial with a logit
     link:
       logistic   Outcome ~ Sex + Conscious Level + Respiratory Rate
                            + Heart Rate + Blood Pressure
       with an interaction
                  the same with Conscious Level*Respiratory Rate: the
                  respiratory rate has its own slope at each conscious
                  level. Of the ten pairs of predictors this is the
                  clinically readable one with a clear effect (deviance
                  down 12.0 on 3 degrees of freedom, p = 0.007 - one of
                  ten looked at, so not strong evidence on its own).
                  Its memo has the likelihood-ratio test against the
                  plain model and the odds ratio per 10 breaths/min at
                  each level, and the second tab plots the fitted
                  probability against respiratory rate, a line a level.
       GAM        the first with the three vital signs as smooths s()
     Sex and Conscious Level are made categorical (TVMDataTable.
     AsCategorical), so each level has its own coefficient against the
     first. Both are fitted whenever the data change; the radio group
     picks which one is shown, and the memo ends with the three side by
     side (AIC and area under the ROC curve).

     The file has two heart rates over 600, which can only be slips of
     the keyboard. With the box ticked (the default) rows with a heart
     rate over 300 are left out; they would otherwise stretch the heart
     rate smooth's knots over a range with no patients in it.

     THREE TABS
       Diagnostics       the four standard plots (PlotDiagnostics). With
                         a 0/1 response the points lie in two bands; read
                         the loess trend, which should stay near zero.
       ROC and smooths   the ROC curve and, for the GAM, each smooth
                         with its 95 % band on the logit scale; for the
                         interaction model, the fitted lines
       Calibration       observed outcome against fitted probability
                         with a loess trend (a calibrated model follows
                         y = x), Cook's distance, and the residual
                         histogram

     COMMAND LINE: --data=<file>, --model=<0..2>, and
     --snapshot=<prefix>, which saves every plot of each model as
     <prefix>_<logit|inter|gam>_<tab><n>.png and the window as a BMP, prints
     the summaries and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls,
  ComCtrls, newVM, newVMI, newVMData, newVMstats, uVMPlot2D, uVMStatPlots;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FRaw: TVMDataTable;          //as loaded
    FHaveData: Boolean;
    FFileName: string;
    FTbl: TVMDataTable;          //the rows the models were fitted to
    FModels: array[0..2] of TVMModel;   //0 logistic, 1 with the interaction, 2 GAM
    FAUC: array[0..2] of Double;
    FFitMs: array[0..2] of Integer;
    FNExcluded: Integer;
    FSnapshot: string;
    FStarted: Boolean;
    pnlLeft: TPanel;
    rgModel: TRadioGroup;
    cbOutliers, cbPartial: TCheckBox;
    btnOpen: TButton;
    lblFile: TLabel;
    memSummary: TMemo;
    pcPlots: TPageControl;
    FTabs: array[0..2] of TTabSheet;
    FPlots: array[0..2, 0..3] of TVMPlot2D;
    procedure Start(Data: PtrInt);
    procedure LoadFile(const AFileName: string);
    procedure FitModels;
    procedure ShowModel;
    procedure AddInteractionInfo(const M: TVMModel);
    procedure PlotInteraction(Plot: TVMPlot2D; const M: TVMModel);
    procedure LayoutTab(Tab: Integer);
    procedure TabResize(Sender: TObject);
    procedure ModelChanged(Sender: TObject);
    procedure OutliersChanged(Sender: TObject);
    procedure OpenClicked(Sender: TObject);
    procedure SnapshotException(Sender: TObject; E: Exception);
    procedure DoSnapshot;
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  LogitFormula = 'Outcome ~ Sex + Conscious Level + Respiratory Rate + Heart Rate + Blood Pressure';
  GamFormula   = 'Outcome ~ Sex + Conscious Level + s(Respiratory Rate) + s(Heart Rate) + s(Blood Pressure)';
  InterFormula = 'Outcome ~ Sex + Conscious Level*Respiratory Rate + Heart Rate + Blood Pressure';
  ModelTag: array[0..2] of string = ('logit', 'inter', 'gam');
  GamModel = 2;
  TabTag: array[0..2] of string = ('diag', 'terms', 'calib');
  MaxHeartRate = 300;

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  t, k: Integer;
begin
  FSnapshot := Application.GetOptionValue('snapshot');
  if FSnapshot <> '' then Application.OnException := @SnapshotException;

  pnlLeft := TPanel.Create(Self);
  pnlLeft.Parent := Self;
  pnlLeft.Align := alLeft;
  pnlLeft.Width := 600;
  pnlLeft.BevelOuter := bvNone;

  rgModel := TRadioGroup.Create(Self);
  rgModel.Parent := pnlLeft;
  rgModel.SetBounds(8, 8, 300, 96);
  rgModel.Caption := 'Model shown';
  rgModel.Items.Add('Logistic regression');
  rgModel.Items.Add('Logistic with an interaction');
  rgModel.Items.Add('Generalised additive model');
  rgModel.ItemIndex := EnsureRange(StrToIntDef(Application.GetOptionValue('model'), GamModel), 0, 2);

  cbOutliers := TCheckBox.Create(Self);
  cbOutliers.Parent := pnlLeft;
  cbOutliers.SetBounds(320, 12, 270, 22);
  cbOutliers.Caption := Format('Leave out heart rates over %d', [MaxHeartRate]);
  cbOutliers.Checked := True;

  cbPartial := TCheckBox.Create(Self);
  cbPartial.Parent := pnlLeft;
  cbPartial.SetBounds(320, 36, 270, 22);
  cbPartial.Caption := 'Partial residuals on smooths';

  btnOpen := TButton.Create(Self);
  btnOpen.Parent := pnlLeft;
  btnOpen.SetBounds(320, 60, 110, 26);
  btnOpen.Caption := 'Open CSV...';

  lblFile := TLabel.Create(Self);
  lblFile.Parent := pnlLeft;
  lblFile.SetBounds(8, 110, 580, 18);
  lblFile.Caption := 'No data loaded';

  memSummary := TMemo.Create(Self);
  memSummary.Parent := pnlLeft;
  memSummary.SetBounds(8, 132, 584, 100);
  memSummary.Anchors := [akLeft, akTop, akRight, akBottom];
  memSummary.Height := pnlLeft.ClientHeight - 122;
  memSummary.ReadOnly := True;
  memSummary.ScrollBars := ssAutoBoth;
  memSummary.WordWrap := False;
  {$IFDEF WINDOWS}
  memSummary.Font.Name := 'Consolas';
  {$ELSE}
  memSummary.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  {$ENDIF}
  memSummary.Font.Size := 9;

  pcPlots := TPageControl.Create(Self);
  pcPlots.Parent := Self;
  pcPlots.Align := alClient;
  for t := 0 to 2 do begin
    FTabs[t] := pcPlots.AddTabSheet;
    FTabs[t].Tag := t;
    FTabs[t].OnResize := @TabResize;
    for k := 0 to 3 do begin
      FPlots[t, k] := TVMPlot2D.Create(Self);
      FPlots[t, k].Parent := FTabs[t];
    end;
  end;
  FTabs[0].Caption := 'Diagnostics';
  FTabs[1].Caption := 'ROC and smooths';
  FTabs[2].Caption := 'Calibration and influence';
  FPlots[2, 3].Visible := False;

  //wired up last, so setting the controls above fits nothing
  rgModel.OnSelectionChanged := @ModelChanged;
  cbOutliers.OnChange := @OutliersChanged;
  cbPartial.OnChange := @ModelChanged;
  btnOpen.OnClick := @OpenClicked;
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
    FitModels;
  except
    on E: Exception do begin
      FHaveData := False;
      if FSnapshot <> '' then raise;
      memSummary.Lines.Text := 'Could not use ' + AFileName + ':' + LineEnding + E.Message;
      lblFile.Caption := 'No data loaded';
    end;
  end;
end;

procedure TForm1.FitModels;
var
  Tbl: TVMDataTable;
  k: Integer;
  T0: QWord;
  FPR, TPR: TVMobj;
begin
  if not FHaveData then Exit;
  Screen.Cursor := crHourGlass;
  try
    Tbl := FRaw;
    FNExcluded := 0;
    if cbOutliers.Checked then begin
      //Find gives 1 where the heart rate is plausible; SelectRows keeps those rows
      Tbl := FRaw.SelectRows(Find(FRaw.Numeric('Heart Rate'), cmpLE, MaxHeartRate));
      FNExcluded := FRaw.RowCount - Tbl.RowCount;
    end;
    FTbl := Tbl;
    for k := 0 to 2 do begin
      T0 := GetTickCount64;
      case k of
        0: FModels[k] := FitGLM(Tbl, LogitFormula, famBinomial);
        1: FModels[k] := FitGLM(Tbl, InterFormula, famBinomial);
      else FModels[k] := FitGAM(Tbl, GamFormula, famBinomial);
      end;
      FFitMs[k] := GetTickCount64 - T0;
      FAUC[k] := ROCCurve(FModels[k], FPR, TPR);
    end;
    lblFile.Caption := Format('%s: %d rows, %d used', [ExtractFileName(FFileName),
      FRaw.RowCount, FModels[0].N]);
  finally
    Screen.Cursor := crDefault;
  end;
  ShowModel;
end;

procedure TForm1.ShowModel;
var
  Idx, k, NS: Integer;
  SL: TStringList;
  M: TVMModel;
begin
  if not FHaveData then Exit;
  Idx := rgModel.ItemIndex;
  M := FModels[Idx];

  memSummary.Lines.BeginUpdate;
  try
    memSummary.Lines.Clear;
    SL := FRaw.Summary;
    try
      memSummary.Lines.Add('DATA');
      memSummary.Lines.AddStrings(SL);
    finally
      SL.Free;
    end;
    if FNExcluded > 0 then
      memSummary.Lines.Add(Format('%d rows with a heart rate over %d left out of the fits.',
        [FNExcluded, MaxHeartRate]));
    memSummary.Lines.Add('Outcome 1 is taken to be death.');
    memSummary.Lines.Add('');
    SL := Summary(M);
    try
      memSummary.Lines.AddStrings(SL);
    finally
      SL.Free;
    end;
    memSummary.Lines.Add('');
    memSummary.Lines.Add('THE THREE MODELS');
    memSummary.Lines.Add(Format('%-28s %10s %10s %8s %8s %8s',
      ['', 'deviance', 'AIC', 'edf', 'ROC area', 'fit ms']));
    for k := 0 to 2 do
      memSummary.Lines.Add(Format('%-28s %10.1f %10.1f %8.2f %8.4f %8d',
        [rgModel.Items[k], FModels[k].Deviance, FModels[k].AIC, FModels[k].EDF,
         FAUC[k], FFitMs[k]]));
    if Idx = 0 then begin
      memSummary.Lines.Add('');
      memSummary.Lines.Add('Odds ratios (exp of the coefficient, with 95% interval):');
      for k := 1 to M.P - 1 do
        memSummary.Lines.Add(Format('  %-20s %8.3f  (%.3f to %.3f)', [M.CoefNames[k],
          Exp(M.Coef[k, 0]), Exp(M.Coef[k, 0] - 1.96 * M.StdErr[k, 0]),
          Exp(M.Coef[k, 0] + 1.96 * M.StdErr[k, 0])]));
    end;
    if Idx = 1 then AddInteractionInfo(M);
  finally
    memSummary.Lines.EndUpdate;
  end;

  PlotDiagnostics(FPlots[0, 0], FPlots[0, 1], FPlots[0, 2], FPlots[0, 3], M);

  PlotROC(FPlots[1, 0], M);
  NS := SmoothCount(M);
  for k := 1 to 3 do begin
    FPlots[1, k].Visible := k <= NS;
    if k <= NS then PlotSmooth(FPlots[1, k], M, k - 1, cbPartial.Checked);
  end;
  if Idx = 1 then begin
    FPlots[1, 1].Visible := True;
    PlotInteraction(FPlots[1, 1], M);
  end;
  cbPartial.Enabled := NS > 0;

  PlotObservedVsFitted(FPlots[2, 0], M);
  FPlots[2, 0].Title := 'Calibration';
  FPlots[2, 0].XAxisTitle := 'Fitted probability of death';
  FPlots[2, 0].YAxisTitle := 'Observed outcome (1 = died)';
  FPlots[2, 0].LegendCorner := lcBottomRight;
  PlotCooksDistance(FPlots[2, 1], M);
  PlotResidualHistogram(FPlots[2, 2], M);

  for k := 0 to 2 do LayoutTab(k);
end;

function CoefIndex(const M: TVMModel; const AName: string): Integer;
var
  i: Integer;
begin
  for i := 0 to M.P - 1 do
    if M.CoefNames[i] = AName then Exit(i);
  raise Exception.CreateFmt('no coefficient "%s"', [AName]);
end;

{ What the interaction says: the likelihood-ratio test against the model
  without it, and the respiratory rate's odds ratio at each conscious
  level. At the first level that is the main effect; at the others the
  main effect plus that level's interaction coefficient, whose variance
  needs their covariance. }
procedure TForm1.AddInteractionInfo(const M: TVMModel);
var
  Lv: TVMStringArray;
  L, a, b, DF: Integer;
  B10, SE, DDev: Double;
begin
  DDev := FModels[0].Deviance - M.Deviance;
  DF := M.P - FModels[0].P;
  memSummary.Lines.Add('');
  memSummary.Lines.Add('THE INTERACTION');
  memSummary.Lines.Add(Format('Against the logistic regression without it: deviance down %.2f on ' +
    '%d degrees of freedom, p = %.2g (likelihood-ratio test).', [DDev, DF, ChiSqUpperP(DDev, DF)]));
  memSummary.Lines.Add('It was picked from the ten pairs of predictors, so read that p with care.');
  memSummary.Lines.Add('');
  memSummary.Lines.Add('Odds ratio of death per 10 breaths/min more, by conscious level (95% interval):');
  Lv := FTbl.Levels('Conscious Level');
  a := CoefIndex(M, 'Respiratory Rate');
  for L := 0 to High(Lv) do begin
    B10 := M.Coef[a, 0];
    SE := M.Cov[a, a];
    if L > 0 then begin
      b := CoefIndex(M, 'Conscious Level' + Lv[L] + ':Respiratory Rate');
      B10 := B10 + M.Coef[b, 0];
      SE := SE + M.Cov[b, b] + 2 * M.Cov[a, b];
    end;
    B10 := 10 * B10;
    SE := 10 * Sqrt(SE);
    memSummary.Lines.Add(Format('  level %-4s %8.2f  (%.2f to %.2f)', [Lv[L], Exp(B10),
      Exp(B10 - 1.96 * SE), Exp(B10 + 1.96 * SE)]));
  end;
end;

{ The interaction model's fitted probability of death against respiratory
  rate, one line for each conscious level, by Predict on a made-up table:
  the first sex, and the median heart rate and blood pressure }
procedure TForm1.PlotInteraction(Plot: TVMPlot2D; const M: TVMModel);
const
  NG = 60;
  Cols: array[0..3] of TColor = ($002020C0, $000080E0, $00A08000, $00A03030);
var
  Lv: TVMStringArray;
  U: TVMDataTable;
  X, RR: TVMobj;
  Ys: array of TVMobj;
  Lab: array of string;
  Lo, Hi, HR, BP: Double;
  L, i: Integer;
begin
  Lv := FTbl.Levels('Conscious Level');
  RR := FTbl.Numeric('Respiratory Rate');
  Lo := SampleQuantile(RR, 0.01);
  Hi := SampleQuantile(RR, 0.99);
  HR := SampleMedian(FTbl.Numeric('Heart Rate'));
  BP := SampleMedian(FTbl.Numeric('Blood Pressure'));
  X := TVMobj.Create(NG, 1);
  for i := 0 to NG - 1 do X[i, 0] := Lo + (Hi - Lo) * i / (NG - 1);
  SetLength(Ys, Length(Lv));
  SetLength(Lab, NG);
  for L := 0 to High(Lv) do begin
    U := Default(TVMDataTable);
    U.AddContinuous('Respiratory Rate', X);
    for i := 0 to NG - 1 do Lab[i] := FTbl.Levels('Sex')[0];
    U.AddCategorical('Sex', Lab);
    for i := 0 to NG - 1 do Lab[i] := Lv[L];
    U.AddCategorical('Conscious Level', Lab);
    U.AddContinuous('Heart Rate', X * 0.0);
    U.AddContinuous('Blood Pressure', X * 0.0);
    for i := 0 to NG - 1 do begin
      U.Value[i, U.Col('Heart Rate')] := HR;
      U.Value[i, U.Col('Blood Pressure')] := BP;
    end;
    Ys[L] := Predict(M, U);
  end;
  Plot.ClearSeries;
  Plot.ClearXBands;
  Plot.ClearXMarkers;
  Plot.ClearXTickLabels;
  Plot.Title := 'Fitted probability of death by conscious level';
  Plot.XAxisTitle := 'Respiratory Rate';
  Plot.YAxisTitle := Format('Probability (sex %s, median heart rate and BP)', [FTbl.Levels('Sex')[0]]);
  Plot.LegendCorner := lcTopLeft;
  Plot.SetData(X, Ys);
  for L := 0 to High(Lv) do
    Plot.SetSeriesStyle(L, Cols[L mod 4], 2.0, plsSolid, 'level ' + Lv[L]);
end;

{ The visible plots of a tab in a grid: one fills it, two sit side by
  side, three or four make two rows of two }
procedure TForm1.LayoutTab(Tab: Integer);
var
  Vis: array[0..3] of TVMPlot2D;
  n, k, CW, CH, NCols, NRows: Integer;
begin
  n := 0;
  for k := 0 to 3 do
    if FPlots[Tab, k].Visible then begin
      Vis[n] := FPlots[Tab, k];
      Inc(n);
    end;
  if n = 0 then Exit;
  if n = 1 then NCols := 1 else NCols := 2;
  NRows := (n + NCols - 1) div NCols;
  CW := FTabs[Tab].ClientWidth div NCols;
  CH := FTabs[Tab].ClientHeight div NRows;
  for k := 0 to n - 1 do
    Vis[k].SetBounds((k mod NCols) * CW, (k div NCols) * CH, CW, CH);
end;

procedure TForm1.TabResize(Sender: TObject);
begin
  LayoutTab((Sender as TTabSheet).Tag);
end;

procedure TForm1.ModelChanged(Sender: TObject);
begin
  ShowModel;
end;

procedure TForm1.OutliersChanged(Sender: TObject);
begin
  FitModels;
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
  m, t, k: Integer;
  F: string;
  Bmp: TBitmap;
begin
  for m := 0 to 2 do begin
    rgModel.ItemIndex := m;
    ShowModel;
    WriteLn(memSummary.Lines.Text);
    for t := 0 to 2 do begin
      //a hidden tab's GL control has no context until it has been shown
      pcPlots.ActivePage := FTabs[t];
      Application.ProcessMessages;
      for k := 0 to 3 do
        if FPlots[t, k].Visible then begin
          F := Format('%s_%s_%s%d.png', [FSnapshot, ModelTag[m], TabTag[t], k]);
          if FPlots[t, k].SaveToPNG(F) then WriteLn('saved ', F)
          else begin
            WriteLn(StdErr, 'could not save ', F);
            ExitCode := 1;
          end;
        end;
    end;
  end;
  pcPlots.ActivePage := FTabs[1];
  Application.ProcessMessages;
  Bmp := GetFormImage;
  try
    Bmp.SaveToFile(FSnapshot + '_window.bmp');
  finally
    Bmp.Free;
  end;
  Application.Terminate;
end;

end.
