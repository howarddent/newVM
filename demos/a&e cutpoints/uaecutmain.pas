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

unit uaecutmain;

{*******************************************************************************

     A&E bin cutpoints - where to cut conscious level, respiratory rate
     and blood pressure into bands, from a GAM of the outcome on each.
     A port to newVMstats of the user's R function calcbins(response,
     explan, df = 5), which used the gam package.

     THE DATA are those of demos/AandE and are not in the repository.
     The program looks for ~/data/stats data/a_and_e_data.csv, or takes
     --data=<file>, or the "Open CSV" button.

     WHAT calcbins DOES, and CalcBins here after it, for one predictor x
     and the 0/1 outcome y, the rows sorted by x:
       1. fit  y ~ s(x), binomial, logit link; mu = fitted probability,
          v = pointwise variance of the smooth at each row;
       2. dstar[i+1] = (mu[i+1] - mu[i])^2 / v[i]: the squared step in
          fitted probability from one row to the next, against how well
          the curve is known there;  d[i] = dstar[i]^(1/3);
       3. the number of bins is  k = (1/6)^(1/3) sum d;
       4. walk up the rows adding d[i] / sum d; each time the running
          total passes j / k a new bin starts at that row's x.
     So the cuts fall where the fitted risk changes fastest for its
     uncertainty, each bin holding an equal share of sum d, and a
     predictor with a steeper or better-determined curve gets more bins.
     Between rows with the same x the fitted value does not change, so a
     cut can only fall where x changes: a bin is "x >= its start".

     KEPT FROM THE R CODE, so the figures can be set beside R's:
       - the row at which a new bin starts is counted in neither bin's
         size nor its mean (it is skipped by the if/else). The memo gives
         those figures as R prints them, and beside them the number and
         death rate of every row from one start up to the next;
       - the step in mu is on the probability scale and the variance on
         the logit scale;
       - k0 = (sum dstar N^2 / 6)^(1/3) is worked out and not used.

     WHERE IT DIFFERS FROM R:
       - gam's s(x, 5) is a smoothing spline of a fixed 5 degrees of
         freedom. newVMstats's s(x) is a P-spline whose smoothness is
         chosen from the data (REML), so the curve's degrees of freedom,
         shown in the memo, are whatever the data support;
       - gam's $var is the variance of the smooth's non-linear part
         only. Here v is the variance of the whole centred smooth
         (SmoothAtValues), which is larger, so expect FEWER bins than R
         gives. "Variance of" in the panel switches v to that of the
         whole linear predictor, intercept included (Predict's standard
         error), which is larger again;
       - conscious level has four values, so its smooth has four basis
         functions and its bins can only be those levels, merged or not.

     COMMAND LINE: --data=<file>, --k=<basis size> (10), --var=<0|1>
     and --snapshot=<prefix>, which saves the three plots as
     <prefix>_<n>.png and the window as a BMP, prints the memo and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls,
  Spin, newVM, newVMI, newVMData, newVMstats, uVMPlot2D;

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

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FRaw: TVMDataTable;
    FHaveData: Boolean;
    FFileName: string;
    FRes: array[0..2] of TBinResult;
    FSnapshot: string;
    FStarted: Boolean;
    pnlLeft, pnlPlots: TPanel;
    rgVar: TRadioGroup;
    seK: TSpinEdit;
    lblK, lblFile: TLabel;
    btnOpen: TButton;
    memSummary: TMemo;
    FPlots: array[0..2] of TVMPlot2D;
    procedure Start(Data: PtrInt);
    procedure LoadFile(const AFileName: string);
    procedure Calculate;
    procedure ShowResults;
    procedure PlotBins(Plot: TVMPlot2D; const R: TBinResult);
    procedure PlotsResize(Sender: TObject);
    procedure SettingChanged(Sender: TObject);
    procedure OpenClicked(Sender: TObject);
    procedure SnapshotException(Sender: TObject; E: Exception);
    procedure DoSnapshot;
  end;

{ The R function calcbins: bins for XName from a binomial GAM of
  Response on it. K is the smooth's basis size. WholePredictor takes the
  variance of the linear predictor in place of the smooth's own. }
function CalcBins(const T: TVMDataTable; const Response, XName: string; K: Integer;
  WholePredictor: Boolean): TBinResult;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  Response = 'Outcome';
  VarNames: array[0..2] of string = ('Conscious Level', 'Respiratory Rate', 'Blood Pressure');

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

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  k: Integer;
begin
  FSnapshot := Application.GetOptionValue('snapshot');
  if FSnapshot <> '' then Application.OnException := @SnapshotException;

  pnlLeft := TPanel.Create(Self);
  pnlLeft.Parent := Self;
  pnlLeft.Align := alLeft;
  pnlLeft.Width := 640;
  pnlLeft.BevelOuter := bvNone;

  rgVar := TRadioGroup.Create(Self);
  rgVar.Parent := pnlLeft;
  rgVar.SetBounds(8, 8, 330, 74);
  rgVar.Caption := 'Variance of';
  rgVar.Items.Add('the smooth s(x)');
  rgVar.Items.Add('the whole linear predictor');
  rgVar.ItemIndex := EnsureRange(StrToIntDef(Application.GetOptionValue('var'), 0), 0, 1);

  lblK := TLabel.Create(Self);
  lblK.Parent := pnlLeft;
  lblK.SetBounds(352, 16, 150, 18);
  lblK.Caption := 'Smooth''s basis size k';

  seK := TSpinEdit.Create(Self);
  seK.Parent := pnlLeft;
  seK.SetBounds(510, 12, 70, 26);
  seK.MinValue := 4;
  seK.MaxValue := 40;
  seK.Value := EnsureRange(StrToIntDef(Application.GetOptionValue('k'), 10), 4, 40);

  btnOpen := TButton.Create(Self);
  btnOpen.Parent := pnlLeft;
  btnOpen.SetBounds(352, 50, 110, 26);
  btnOpen.Caption := 'Open CSV...';

  lblFile := TLabel.Create(Self);
  lblFile.Parent := pnlLeft;
  lblFile.SetBounds(8, 88, 620, 18);
  lblFile.Caption := 'No data loaded';

  memSummary := TMemo.Create(Self);
  memSummary.Parent := pnlLeft;
  memSummary.SetBounds(8, 110, 624, 100);
  memSummary.Anchors := [akLeft, akTop, akRight, akBottom];
  memSummary.Height := pnlLeft.ClientHeight - 118;
  memSummary.ReadOnly := True;
  memSummary.ScrollBars := ssAutoBoth;
  memSummary.WordWrap := False;
  {$IFDEF WINDOWS}
  memSummary.Font.Name := 'Consolas';
  {$ELSE}
  memSummary.Font.Name := 'Monospace';
  {$ENDIF}
  memSummary.Font.Size := 9;

  pnlPlots := TPanel.Create(Self);
  pnlPlots.Parent := Self;
  pnlPlots.Align := alClient;
  pnlPlots.BevelOuter := bvNone;
  pnlPlots.OnResize := @PlotsResize;
  for k := 0 to 2 do begin
    FPlots[k] := TVMPlot2D.Create(Self);
    FPlots[k].Parent := pnlPlots;
  end;

  rgVar.OnSelectionChanged := @SettingChanged;
  seK.OnEditingDone := @SettingChanged;
  btnOpen.OnClick := @OpenClicked;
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
    F := GetUserDir + 'data' + PathDelim + 'stats data' + PathDelim + 'a_and_e_data.csv';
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
    FFileName := AFileName;
    FHaveData := True;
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

procedure TForm1.Calculate;
var
  k: Integer;
begin
  if not FHaveData then Exit;
  Screen.Cursor := crHourGlass;
  try
    for k := 0 to 2 do
      FRes[k] := CalcBins(FRaw, Response, VarNames[k], seK.Value, rgVar.ItemIndex = 1);
    lblFile.Caption := Format('%s: %d rows', [ExtractFileName(FFileName), FRaw.RowCount]);
  finally
    Screen.Cursor := crDefault;
  end;
  ShowResults;
end;

function Num(V: Double): string;
begin
  Result := FloatToStr(RoundTo(V, -6));
end;

{ For a predictor with a handful of values: the death rate and the fitted
  probability at each, which is all the bins can be made from }
procedure AddValueTable(L: TStrings; const R: TBinResult);
var
  i, i0, D, NV: Integer;
begin
  NV := 1;
  for i := 1 to R.N - 1 do
    if R.X[i, 0] <> R.X[i - 1, 0] then Inc(NV);
  if NV > 8 then Exit;
  L.Add('By value:');
  L.Add(Format('  %-22s %7s %7s %9s %9s', ['', 'rows', 'died', 'rate', 'fitted']));
  i0 := 0;
  D := 0;
  for i := 0 to R.N - 1 do begin
    if R.Y[i, 0] = 1 then Inc(D);
    if (i = R.N - 1) or (R.X[i + 1, 0] <> R.X[i, 0]) then begin
      L.Add(Format('  %-22s %7d %7d %9.4f %9.4f', ['x = ' + Num(R.X[i, 0]), i - i0 + 1, D,
        D / (i - i0 + 1), R.Mu[i, 0]]));
      i0 := i + 1;
      D := 0;
    end;
  end;
end;

procedure TForm1.ShowResults;
var
  k, b: Integer;
  L: TStrings;
  SL: TStringList;
  Line, Upper: string;
  Trm: TVMTerm;
begin
  if not FHaveData then Exit;
  L := memSummary.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add('BIN CUTPOINTS FROM A GAM OF THE OUTCOME ON EACH PREDICTOR');
    L.Add('(the R function calcbins, with newVMstats''s FitGAM; outcome 1 = died)');
    L.Add('Variance used: that of ' + rgVar.Items[rgVar.ItemIndex] + '.');
    L.Add('');
    L.Add('CUTPOINTS');
    for k := 0 to 2 do begin
      Line := '';
      for b := 1 to FRes[k].NCuts - 1 do begin
        if Line <> '' then Line := Line + ', ';
        Line := Line + Num(FRes[k].Cuts[b]);
      end;
      if Line = '' then Line := 'none (one bin)';
      L.Add(Format('  %-17s %2d bins, cut at: %s', [VarNames[k], FRes[k].NCuts, Line]));
    end;
    for k := 0 to 2 do
      with FRes[k] do begin
        Trm := SmoothTerm(Model, 0);
        L.Add('');
        L.Add(UpperCase(XName));
        L.Add(Format('%d rows. s(%s): edf %.2f (basis %d), p = %.3g; deviance explained %.1f%%.',
          [N, XName, Trm.EDF, Trm.K, Trm.PValue, 100 * Model.RSquared]));
        L.Add(Format('Number of bins k = (1/6)^(1/3) x sum d = %.3f   (sum d = %.4f; k0 = %.3f, unused)',
          [K00, DelSum, K0]));
        //as the R function prints them
        Line := 'Bin sizes are:  ';
        for b := 0 to NBins - 1 do Line := Line + ' ' + IntToStr(RSize[b]);
        L.Add(Line);
        Line := 'Bin starts are: ';
        for b := 0 to NBins - 1 do Line := Line + ' ' + Num(Starts[b]);
        L.Add(Line);
        Line := 'Bin means are:  ';
        for b := 0 to NBins - 1 do
          if IsNan(RMean[b]) then Line := Line + ' NaN'
          else Line := Line + ' ' + Format('%.4f', [RMean[b]]);
        L.Add(Line);
        if NCuts < NBins then
          L.Add(Format('(%d of R''s bins start where another does and are empty: %d bins with rows.)',
            [NBins - NCuts, NCuts]));
        AddValueTable(L, FRes[k]);
        L.Add('The bins, with every row counted:');
        L.Add(Format('  %-22s %7s %7s %9s', ['', 'rows', 'died', 'rate']));
        for b := 0 to NCuts - 1 do begin
          if b < NCuts - 1 then Upper := Format('%s <= x < %s', [Num(Cuts[b]), Num(Cuts[b + 1])])
          else Upper := Format('x >= %s', [Num(Cuts[b])]);
          L.Add(Format('  %-22s %7d %7d %9.4f', [Upper, Size[b], Deaths[b],
            Deaths[b] / Max(Size[b], 1)]));
        end;
      end;
    L.Add('');
    L.Add('R''s sizes and means leave out the one row at which each new bin starts.');
    for k := 0 to 2 do begin
      L.Add('');
      L.Add('THE MODEL FOR ' + UpperCase(VarNames[k]));
      SL := Summary(FRes[k].Model);
      try
        L.AddStrings(SL);
      finally
        SL.Free;
      end;
    end;
  finally
    L.EndUpdate;
  end;
  memSummary.SelStart := 0;
  for k := 0 to 2 do PlotBins(FPlots[k], FRes[k]);
end;

{ The fitted probability against the predictor (R's plot(explan, mu)),
  each bin's death rate as a step, and a marker at each cut }
procedure TForm1.PlotBins(Plot: TVMPlot2D; const R: TBinResult);
var
  SX, SY: TVMobj;
  b: Integer;
  XEnd, Span, LastCap: Double;
begin
  Plot.ClearSeries;
  Plot.ClearXBands;
  Plot.ClearXMarkers;
  Plot.ClearXTickLabels;
  Plot.Title := Format('%s: %d bins', [R.XName, R.NCuts]);
  Plot.XAxisTitle := R.XName;
  Plot.YAxisTitle := 'Probability of death';
  Plot.LegendCorner := lcTopRight;
  Plot.SetSeriesStyle(0, clRed, 2.0, plsSolid, 'GAM fitted probability');
  Plot.SetSeriesData(0, R.X, R.Mu);
  //the bins' observed rates: two points a bin
  SX := TVMobj.Create(2 * R.NCuts, 1);
  SY := TVMobj.Create(2 * R.NCuts, 1);
  for b := 0 to R.NCuts - 1 do begin
    if b < R.NCuts - 1 then XEnd := R.Cuts[b + 1] else XEnd := R.X[R.N - 1, 0];
    SX[2 * b, 0] := R.Cuts[b];
    SX[2 * b + 1, 0] := XEnd;
    SY[2 * b, 0] := R.Deaths[b] / Max(R.Size[b], 1);
    SY[2 * b + 1, 0] := SY[2 * b, 0];
  end;
  Plot.SetSeriesStyle(1, TColor($00B48246), 2.0, plsSolid, 'death rate in each bin');
  Plot.SetSeriesData(1, SX, SY);
  //a caption only where there is room for it
  Span := R.X[R.N - 1, 0] - R.X[0, 0];
  LastCap := R.X[0, 0] - Span;
  for b := 1 to R.NCuts - 1 do
    if R.Cuts[b] - LastCap >= 0.06 * Span then begin
      Plot.AddXMarker(R.Cuts[b], clGray, Num(R.Cuts[b]));
      LastCap := R.Cuts[b];
    end else
      Plot.AddXMarker(R.Cuts[b], clGray, '');
end;

procedure TForm1.PlotsResize(Sender: TObject);
var
  k, CH: Integer;
begin
  CH := pnlPlots.ClientHeight div 3;
  for k := 0 to 2 do
    FPlots[k].SetBounds(0, k * CH, pnlPlots.ClientWidth, CH);
end;

procedure TForm1.SettingChanged(Sender: TObject);
begin
  Calculate;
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
  Application.ProcessMessages;
  WriteLn(memSummary.Lines.Text);
  for k := 0 to 2 do begin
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
