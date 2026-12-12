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

unit ubenneyhybridmain;

{ The form of the BenneyHybrid demo: the Benney film equation on a
  non-periodic domain (ubenneygrid), h - 1 drawn as a waterfall on a
  TVMPlotStack, t = 0 in front. The grid is a plain or mapped Chebyshev
  one or an even one with Fourier continuation; the stepping is
  Kaps-Rentrop, explicit RK4, Lawson RK4 or ETDRK4. The start is demos/Benney's
  solitary wave (whose exact later position gives the error and the
  white overlay) or its Gaussian bump. Every control is made in code.

  Command line: --grid=<0..2> --stepper=<0..3> --n=<N> --alpha=<a>
  --dt=<dt> --start=<0|1> --re=<Re> --time=<t> --snapshot=<prefix>. }

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls,
  ExtCtrls, ComCtrls, Spin,
  newVM, uVMPlotStack, newVMode, ubenneymodel, ubenneygrid;

type
  TfmBenneyHybrid = class;

  TBenneyThread = class(TThread)
  private
    FForm: TfmBenneyHybrid;
    FGrid: TBenneyGrid;
    FV0: TVMobj;
    FTotalTime, FDtWanted: Double;
    FSlices, FStepper: Integer;
    FProfile: TVMobj;
    FTime: Double;
    FLastReport: QWord;
    procedure KRStep(x: Double; const y: TVMobj; var Stop: Boolean);
    procedure PostProfile;
    procedure PostProgress;
  protected
    procedure Execute; override;
  public
    Flag: TODEStatus;
    Steps: Integer;
    DtUsed: Double;
    Note: string;
    constructor Create(AForm: TfmBenneyHybrid; AGrid: TBenneyGrid; const V0: TVMobj;
      ATotalTime: Double; ASlices, AStepper: Integer; ADt: Double);
  end;

  TfmBenneyHybrid = class(TForm)
    procedure FormCloseQuery(Sender: TObject; var CanClose: Boolean);
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
  private
    pnlControls, pnlPlot: TPanel;
    memInfo: TMemo;
    seRe, seAmp, seAx, seAlpha, seTime, seDt: TFloatSpinEdit;
    seN, seSlices: TSpinEdit;
    cbStart, cbGrid, cbStepper: TComboBox;
    btnRun, btnStop, btnReplay, btnReset: TButton;
    cbExact: TCheckBox;
    Progress: TProgressBar;
    tmrReplay: TTimer;
    FStack: TVMPlotStack;
    FGrid: TBenneyGrid;
    FWave: TBenneyWave;
    FWaveRe, FWaveAx: Double;
    FThread: TBenneyThread;
    FInterp: TVMobj;
    FXDisp: array of Double;
    FProfiles: array of TVMobj;
    FTimes: array of Double;
    FReplayIndex, FSteps: Integer;
    FStartTick: QWord;
    FElapsed, FDtUsed, FX0, FRho: Double;
    FSolitary: Boolean;
    FLastFlag: TODEStatus;
    FNote, FSnapshot: string;
    function AddLabel(const ACaption: string; ALeft, ATop: Integer): TLabel;
    function AddFloat(ALeft, ATop, AWidth: Integer; AMin, AMax, AValue, AInc: Double;
      ADec: Integer; const AHint: string): TFloatSpinEdit;
    function AddInt(ALeft, ATop, AWidth, AMin, AMax, AValue, AInc: Integer): TSpinEdit;
    function AddCombo(ALeft, ATop, AWidth: Integer; const Items: array of string;
      AIndex: Integer): TComboBox;
    function AddButton(const ACaption: string; ALeft, AWidth: Integer; AClick: TNotifyEvent): TButton;
    function ParamsFromForm: TBenneyParams;
    function ExactDisplay(t: Double): TVMobj;
    procedure RunClick(Sender: TObject);
    procedure StopClick(Sender: TObject);
    procedure ReplayClick(Sender: TObject);
    procedure ResetClick(Sender: TObject);
    procedure ChoiceChange(Sender: TObject);
    procedure ReplayTimer(Sender: TObject);
    procedure ThreadDone(Sender: TObject);
    procedure SetupStack;
    procedure ShowProfile(i: Integer);
    procedure WriteInfo(Running: Boolean);
    procedure SetRunning(Running: Boolean);
    procedure DoSnapshot(Data: PtrInt);
  public
    procedure ProfileReady(const V: TVMobj; t: Double);
    procedure ShowProgress(t: Double; Steps: Integer);
  end;

var
  fmBenneyHybrid: TfmBenneyHybrid;

implementation

{$R *.lfm}

const
  DisplayPoints = 601;
  KRTolerance = 1e-6;
  MaxExplicitSteps = 400000;

{ TBenneyThread }

constructor TBenneyThread.Create(AForm: TfmBenneyHybrid; AGrid: TBenneyGrid; const V0: TVMobj;
  ATotalTime: Double; ASlices, AStepper: Integer; ADt: Double);
begin
  FForm := AForm; FGrid := AGrid; FV0 := CopyObj(V0);
  FTotalTime := ATotalTime; FSlices := ASlices; FStepper := AStepper; FDtWanted := ADt;
  FreeOnTerminate := True;
  inherited Create(True);
end;

procedure TBenneyThread.KRStep(x: Double; const y: TVMobj; var Stop: Boolean);
begin
  Inc(Steps);
  FTime := x;
  if GetTickCount64 - FLastReport >= 100 then
  begin
    FLastReport := GetTickCount64;
    Synchronize(@PostProgress);
  end;
  Stop := Terminated;
end;

procedure TBenneyThread.PostProfile;
begin
  FForm.ProfileReady(FProfile, FTime);
end;

procedure TBenneyThread.PostProgress;
begin
  FForm.ShowProgress(FTime, Steps);
end;

procedure TBenneyThread.Execute;
var
  KROpt: TODEOptions;
  KRSt: TODEStats;
  v: TVMobj;
  k, i, nper: Integer;
  h, t0, t1, Floor, Big, dt: Double;
begin
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  v := FV0;
  Flag := odeOK;
  Floor := 0;
  for i := 0 to v.Rows - 1 do Floor := Max(Floor, Abs(v.DataPtr[i]));
  if Floor = 0 then Floor := 1;
  nper := 1; h := 1e-3;
  if FStepper > 0 then
  begin
    dt := FDtWanted;
    if FStepper = 1 then dt := Min(dt, FGrid.MaxExplicitDt);
    nper := Max(1, Ceil(FTotalTime / FSlices / dt - 1e-9));
    DtUsed := FTotalTime / FSlices / nper;
    if (FStepper = 1) and (Int64(nper) * FSlices > MaxExplicitSteps) then
    begin
      Note := Format('explicit RK4 would need %d steps of %.2g: not run',
        [Int64(nper) * FSlices, DtUsed]);
      Flag := odeTooManySteps;
      Exit;
    end;
    if FStepper = 2 then FGrid.PrepareLawson(DtUsed);
    if FStepper = 3 then FGrid.PrepareETD(DtUsed);
  end;
  for k := 1 to FSlices do
  begin
    t0 := FTotalTime * (k - 1) / FSlices;
    t1 := FTotalTime * k / FSlices;
    if FStepper = 0 then
    begin
      KROpt := ODEOptions(KRTolerance, KRTolerance * Floor);
      KROpt.FirstStep := h; KROpt.MinStep := 0; KROpt.OnStep := @KRStep;
      Flag := Rosenbrock(@FGrid.Derivs, @FGrid.Jacobn, v, t0, t1, KROpt, KRSt);
      h := KRSt.NextStep;
      FGrid.FixBC(v);
      if Flag <> odeOK then Break;
    end
    else
    begin
      for i := 1 to nper do
      begin
        case FStepper of
          1: FGrid.StepExplicit(v, DtUsed);
          2: FGrid.StepLawson(v);
          3: FGrid.StepETD(v);
        end;
        Inc(Steps);
        if Terminated then Break;
        if GetTickCount64 - FLastReport >= 100 then
        begin
          FLastReport := GetTickCount64;
          FTime := t0 + i * DtUsed;
          Synchronize(@PostProgress);
        end;
      end;
      if Terminated then begin Flag := odeStopped; Break; end;
      Big := 0;
      for i := 0 to v.Rows - 1 do
        if IsNan(v.DataPtr[i]) then Big := Infinity else Big := Max(Big, Abs(v.DataPtr[i]));
      if Big > 10 then
      begin
        Note := 'the solution blew up';
        Flag := odeStepTooSmall;
        Break;
      end;
    end;
    FProfile := CopyObj(v);
    FTime := t1;
    Synchronize(@PostProfile);
  end;
end;

{ TfmBenneyHybrid }

function TfmBenneyHybrid.AddLabel(const ACaption: string; ALeft, ATop: Integer): TLabel;
begin
  Result := TLabel.Create(Self);
  Result.Parent := pnlControls;
  Result.SetBounds(ALeft, ATop + 4, 60, 15);
  Result.Caption := ACaption;
end;

function TfmBenneyHybrid.AddFloat(ALeft, ATop, AWidth: Integer; AMin, AMax, AValue, AInc: Double;
  ADec: Integer; const AHint: string): TFloatSpinEdit;
begin
  Result := TFloatSpinEdit.Create(Self);
  Result.Parent := pnlControls;
  Result.SetBounds(ALeft, ATop, AWidth, 23);
  Result.DecimalPlaces := ADec;
  Result.MinValue := AMin; Result.MaxValue := AMax;
  Result.Increment := AInc;
  Result.Value := AValue;
  Result.Hint := AHint; Result.ShowHint := AHint <> '';
  Result.OnChange := @ChoiceChange;
end;

function TfmBenneyHybrid.AddInt(ALeft, ATop, AWidth, AMin, AMax, AValue, AInc: Integer): TSpinEdit;
begin
  Result := TSpinEdit.Create(Self);
  Result.Parent := pnlControls;
  Result.SetBounds(ALeft, ATop, AWidth, 23);
  Result.MinValue := AMin; Result.MaxValue := AMax;
  Result.Increment := AInc;
  Result.Value := AValue;
  Result.OnChange := @ChoiceChange;
end;

function TfmBenneyHybrid.AddCombo(ALeft, ATop, AWidth: Integer; const Items: array of string;
  AIndex: Integer): TComboBox;
var
  i: Integer;
begin
  Result := TComboBox.Create(Self);
  Result.Parent := pnlControls;
  Result.SetBounds(ALeft, ATop, AWidth, 27);
  Result.Style := csDropDownList;
  for i := 0 to High(Items) do Result.Items.Add(Items[i]);
  Result.ItemIndex := EnsureRange(AIndex, 0, High(Items));
  Result.OnChange := @ChoiceChange;
end;

function TfmBenneyHybrid.AddButton(const ACaption: string; ALeft, AWidth: Integer;
  AClick: TNotifyEvent): TButton;
begin
  Result := TButton.Create(Self);
  Result.Parent := pnlControls;
  Result.SetBounds(ALeft, 42, AWidth, 27);
  Result.Caption := ACaption;
  Result.OnClick := AClick;
end;

procedure TfmBenneyHybrid.FormCreate(Sender: TObject);

  function OptF(const Name: string; Def: Double): Double;
  begin
    Result := StrToFloatDef(Application.GetOptionValue(Name), Def);
  end;

begin
  FormatSettings.DecimalSeparator := '.';
  pnlControls := TPanel.Create(Self);
  pnlControls.Parent := Self;
  pnlControls.Align := alTop;
  pnlControls.Height := 76;
  pnlControls.BevelOuter := bvNone;
  memInfo := TMemo.Create(Self);
  memInfo.Parent := Self;
  memInfo.Align := alRight;
  memInfo.Width := 380;
  memInfo.Font.Name := 'Courier New';
  memInfo.ReadOnly := True;
  memInfo.ScrollBars := ssAutoBoth;
  memInfo.WordWrap := False;
  pnlPlot := TPanel.Create(Self);
  pnlPlot.Parent := Self;
  pnlPlot.Align := alClient;
  pnlPlot.BevelOuter := bvNone;

  // first row
  AddLabel('Re:', 8, 8);
  seRe := AddFloat(32, 8, 62, 0.5, 20, OptF('re', 4), 0.25, 2, 'Reynolds number; the flat film is unstable above 2.56');
  AddLabel('start:', 104, 8);
  cbStart := AddCombo(142, 8, 130, ['Solitary wave', 'Gaussian bump'], Round(OptF('start', 0)));
  AddLabel('bump:', 282, 8);
  seAmp := AddFloat(320, 8, 62, 0.001, 1, OptF('amp', 0.05), 0.01, 3, 'height of the Gaussian bump');
  AddLabel('half length:', 392, 8);
  seAx := AddFloat(466, 8, 66, 20, 1000, OptF('ax', 100), 10, 1, 'x runs from -this to +this');
  AddLabel('N:', 542, 8);
  seN := AddInt(560, 8, 62, 32, 1024, Round(OptF('n', 384)), 32);
  AddLabel('alpha:', 632, 8);
  seAlpha := AddFloat(672, 8, 80, 0, 0.99999, OptF('alpha', 0.999), 0.001, 5,
    'Kosloff-Tal-Ezer mapping: 0 = Chebyshev points, towards 1 = evenly spaced');
  AddLabel('run to t =', 762, 8);
  seTime := AddFloat(824, 8, 66, 1, 2000, OptF('time', 60), 10, 1, '');
  AddLabel('slices:', 900, 8);
  seSlices := AddInt(944, 8, 56, 2, 200, 40, 10);
  // second row
  btnRun := AddButton('Run', 8, 70, @RunClick);
  btnStop := AddButton('Stop', 82, 70, @StopClick);
  btnReplay := AddButton('Replay', 156, 70, @ReplayClick);
  btnReset := AddButton('Reset view', 230, 84, @ResetClick);
  cbExact := TCheckBox.Create(Self);
  cbExact.Parent := pnlControls;
  cbExact.SetBounds(324, 46, 70, 19);
  cbExact.Caption := 'Exact';
  cbExact.Checked := True;
  cbExact.OnChange := @ChoiceChange;
  Progress := TProgressBar.Create(Self);
  Progress.Parent := pnlControls;
  Progress.SetBounds(396, 47, 150, 17);
  cbGrid := AddCombo(556, 42, 230, ['Chebyshev grid', 'Mapped Chebyshev (KTE)',
    'Fourier continuation, even grid'], Round(OptF('grid', 1)));
  cbStepper := AddCombo(794, 42, 170, ['Kaps-Rentrop (implicit)', 'Explicit RK4', 'Lawson RK4', 'ETDRK4'],
    Round(OptF('stepper', 2)));
  AddLabel('dt:', 974, 42);
  seDt := AddFloat(996, 42, 80, 0.0001, 5, OptF('dt', 0.1), 0.05, 4,
    'time step (Lawson); an upper limit for explicit RK4');
  tmrReplay := TTimer.Create(Self);
  tmrReplay.Enabled := False;
  tmrReplay.Interval := 60;
  tmrReplay.OnTimer := @ReplayTimer;

  FStack := TVMPlotStack.Create(Self);
  FStack.Parent := pnlPlot;
  FStack.Align := alClient;
  FStack.Title := 'Benney equation - film thickness h - 1';
  FStack.XAxisTitle := 'x';
  FStack.YAxisTitle := 'h - 1';
  FStack.ZAxisTitle := 'time';
  FStack.UseFrequencyAxis := True;
  FStack.NewestAtBack := True;
  FStack.ClearStack;
  SetupStack;
  SetRunning(False);
  WriteInfo(False);
  FSnapshot := Application.GetOptionValue('snapshot');
  Application.QueueAsyncCall(@DoSnapshot, 0);      // start a run on opening
end;

procedure TfmBenneyHybrid.FormCloseQuery(Sender: TObject; var CanClose: Boolean);
begin
  if Assigned(FThread) then
  begin
    FThread.Terminate;
    while Assigned(FThread) do CheckSynchronize(20);
  end;
  CanClose := True;
end;

procedure TfmBenneyHybrid.FormDestroy(Sender: TObject);
begin
  FreeAndNil(FGrid);
  FreeAndNil(FWave);
end;

function TfmBenneyHybrid.ParamsFromForm: TBenneyParams;
begin
  Result := DefaultBenneyParams;
  Result.Re := seRe.Value;
  Result.Ax := seAx.Value;
  Result.N := seN.Value;
  Result.Amp := seAmp.Value;
  Result.Amp2 := 0;
end;

procedure TfmBenneyHybrid.SetupStack;
begin
  FStack.MaxSeries := seSlices.Value + 1;
  FStack.ZAxisScale := seTime.Value / seSlices.Value;
  FStack.XAxisMin := -seAx.Value;
  FStack.XAxisMax := seAx.Value;
end;

procedure TfmBenneyHybrid.SetRunning(Running: Boolean);
var
  i: Integer;
begin
  for i := 0 to pnlControls.ControlCount - 1 do
    if (pnlControls.Controls[i] is TCustomEdit) or (pnlControls.Controls[i] is TComboBox) then
      pnlControls.Controls[i].Enabled := not Running;
  btnRun.Enabled := not Running;
  btnStop.Enabled := Running;
  btnReplay.Enabled := (not Running) and (Length(FProfiles) > 0);
  if not Running then
  begin
    seAlpha.Enabled := cbGrid.ItemIndex = 1;
    seDt.Enabled := cbStepper.ItemIndex > 0;
    seAmp.Enabled := cbStart.ItemIndex = 1;
  end;
end;

procedure TfmBenneyHybrid.ChoiceChange(Sender: TObject);
var
  i: Integer;
begin
  if Assigned(FThread) or (FStack = nil) then Exit;
  SetRunning(False);
  if (Sender = cbExact) and (Length(FProfiles) > 0) and not tmrReplay.Enabled then
  begin
    FStack.ClearStack;
    SetupStack;
    for i := 0 to High(FProfiles) do ShowProfile(i);
  end;
  WriteInfo(False);
end;

procedure TfmBenneyHybrid.RunClick(Sender: TObject);
var
  P: TBenneyParams;
  V0: TVMobj;
  i: Integer;
  Al: Double;
  Kind: TBenneyGridKind;
begin
  if Assigned(FThread) then Exit;
  tmrReplay.Enabled := False;
  Screen.Cursor := crHourGlass;
  try
    P := ParamsFromForm;
    FreeAndNil(FGrid);
    Al := 0; Kind := bgCheb;
    case cbGrid.ItemIndex of
      1: Al := seAlpha.Value;
      2: Kind := bgFC;
    end;
    FGrid := TBenneyGrid.Create(P, Kind, Al);
    FInterp := FGrid.InterpMatrix(DisplayPoints);
    SetLength(FXDisp, DisplayPoints);
    for i := 0 to DisplayPoints - 1 do
      FXDisp[i] := P.Ax * (-1 + 2 * i / (DisplayPoints - 1));
    FNote := '';
    FSolitary := cbStart.ItemIndex = 0;
    if FSolitary then
    begin
      if (FWave = nil) or (FWaveRe <> P.Re) or (FWaveAx <> P.Ax) then
      begin
        FreeAndNil(FWave);
        FWave := TBenneyWave.Create(P);
        FWaveRe := P.Re; FWaveAx := P.Ax;
      end;
      if not FWave.Found then
      begin
        FNote := 'No solitary wave at this Re (' + FWave.Msg + '): bump used.';
        FSolitary := False;
      end;
    end;
    if FSolitary then
    begin
      FX0 := -P.Ax + Max(40, 2 * FWave.Width);
      V0 := FWave.OnGrid(FGrid.X, FX0);
    end
    else
      V0 := FGrid.Bump;
    FGrid.FixBC(V0);
    FRho := 0;
    if cbStepper.ItemIndex = 1 then FRho := FGrid.SpectralRadius;
  finally
    Screen.Cursor := crDefault;
  end;
  SetLength(FProfiles, 0);
  SetLength(FTimes, 0);
  FStack.ClearStack;
  SetupStack;
  Progress.Position := 0;
  FSteps := 0;
  FStartTick := GetTickCount64;
  SetRunning(True);
  WriteInfo(True);
  ProfileReady(V0, 0);
  FThread := TBenneyThread.Create(Self, FGrid, V0, seTime.Value, seSlices.Value,
    cbStepper.ItemIndex, seDt.Value);
  FThread.OnTerminate := @ThreadDone;
  FThread.Start;
end;

procedure TfmBenneyHybrid.StopClick(Sender: TObject);
begin
  if Assigned(FThread) then FThread.Terminate;
  tmrReplay.Enabled := False;
end;

procedure TfmBenneyHybrid.ThreadDone(Sender: TObject);
begin
  FSteps := FThread.Steps;
  FLastFlag := FThread.Flag;
  FDtUsed := FThread.DtUsed;
  if FThread.Note <> '' then FNote := FThread.Note;
  FElapsed := (GetTickCount64 - FStartTick) / 1000;
  FThread := nil;
  SetRunning(False);
  WriteInfo(False);
  if (FSnapshot <> '') and not Application.Terminated then
    Application.QueueAsyncCall(@DoSnapshot, 2);
end;

function TfmBenneyHybrid.ExactDisplay(t: Double): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(DisplayPoints, 1);
  for i := 0 to DisplayPoints - 1 do
    Result.DataPtr[i] := FWave.At(FXDisp[i], FX0 + FWave.Speed * t);
end;

procedure TfmBenneyHybrid.ProfileReady(const V: TVMobj; t: Double);
var
  n: Integer;
begin
  n := Length(FProfiles);
  SetLength(FProfiles, n + 1);
  SetLength(FTimes, n + 1);
  FProfiles[n] := CopyObj(V);
  FTimes[n] := t;
  ShowProfile(n);
  Progress.Position := Round(100 * t / seTime.Value);
end;

procedure TfmBenneyHybrid.ShowProgress(t: Double; Steps: Integer);
begin
  FSteps := Steps;
  Progress.Position := Round(100 * t / seTime.Value);
  if Assigned(FThread) then WriteInfo(True);
end;

procedure TfmBenneyHybrid.ShowProfile(i: Integer);
begin
  FStack.AddGraph(MatMult(FInterp, FProfiles[i]));
  if FSolitary and cbExact.Checked and (i mod 5 = 0) then
    FStack.SetSliceOverlay(i, ExactDisplay(FTimes[i]));
end;

procedure TfmBenneyHybrid.ReplayClick(Sender: TObject);
begin
  if Length(FProfiles) = 0 then Exit;
  FStack.ClearStack;
  SetupStack;
  FReplayIndex := 0;
  tmrReplay.Enabled := True;
end;

procedure TfmBenneyHybrid.ReplayTimer(Sender: TObject);
begin
  if FReplayIndex > High(FProfiles) then
  begin
    tmrReplay.Enabled := False;
    Exit;
  end;
  ShowProfile(FReplayIndex);
  Inc(FReplayIndex);
end;

procedure TfmBenneyHybrid.ResetClick(Sender: TObject);
begin
  FStack.ResetView;
end;

procedure TfmBenneyHybrid.WriteInfo(Running: Boolean);
var
  P: TBenneyParams;
  L: TStrings;
  i, j, iBig: Integer;
  err, e, vmax, vmin, t: Double;
  ex: TVMobj;
begin
  P := ParamsFromForm;
  L := memInfo.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add('Benney equation for a falling film');
    L.Add('');
    L.Add('  h_t + h^2 h_x + eps [(a h^6 - b h^3) h_x');
    L.Add('                       + c h^3 h_xxx]_x = 0');
    L.Add(Format('  a = 2 Re/5 = %.3g, b = cot(theta)/3 = %.3g,', [0.4 * P.Re, 1 / (3 * Tan(P.Theta))]));
    L.Add(Format('  c = We eps^2/3 = %.3g, eps = %.3g', [P.We * Sqr(P.Eps) / 3, P.Eps]));
    L.Add(Format('  Re = %.3g (flat film unstable above 2.56)', [P.Re]));
    L.Add(Format('on -%.4g .. %.4g, NOT periodic:', [P.Ax, P.Ax]));
    L.Add('  h = 1, h_x = 0 at both ends');
    L.Add('');
    case cbGrid.ItemIndex of
      0:
        begin
          L.Add(Format('Chebyshev grid, order N = %d', [P.N]));
          L.Add('  one polynomial, conditions in the basis:');
          L.Add('  h - 1 = (1 - xi^2)^2 q(xi)');
          L.Add(Format('  spacing %.3g at the ends, %.3g in the middle',
            [P.Ax * (1 - Cos(Pi / P.N)), P.Ax * Sin(Pi / P.N)]));
        end;
      1:
        begin
          L.Add(Format('Mapped Chebyshev grid, order N = %d', [P.N]));
          L.Add('  Kosloff & Tal-Ezer:');
          L.Add(Format('  x = %.4g asin(a xi)/asin(a), a = %.5g', [P.Ax, seAlpha.Value]));
          L.Add('  one polynomial in xi, conditions in the');
          L.Add('  basis; x derivatives by the chain rule');
        end;
      2:
        begin
          L.Add(Format('Even grid, %d points, spacing %.3g', [P.N + 1, 2 * P.Ax / P.N]));
          L.Add('  Fourier continuation (Bruno & Lyon):');
          L.Add('  27 points beyond the end join it smoothly');
          L.Add('  to the other end; FFT derivatives');
          L.Add('  conditions through the two points at');
          L.Add('  each end');
        end;
    end;
    if Assigned(FGrid) and not Running and (Length(FProfiles) > 0) and (cbGrid.ItemIndex < 2) then
      L.Add(Format('  smallest spacing in the run: %.3g', [FGrid.MinSpacing]));
    L.Add('');
    case cbStepper.ItemIndex of
      0: L.Add('Kaps-Rentrop, tol 1e-6, analytic Jacobian');
      1:
        begin
          L.Add('Explicit RK4 on the whole equation, at 0.8');
          L.Add('  of the linear stability limit (or dt)');
        end;
      2:
        begin
          L.Add('Lawson RK4: the equation linearised about');
          L.Add('  the flat film is advanced exactly by a');
          L.Add('  matrix exponential, the rest by RK4');
          L.Add(Format('  dt = %.4g', [seDt.Value]));
        end;
      3:
        begin
          L.Add('ETDRK4 (Cox & Matthews): the linearised');
          L.Add('  equation advanced exactly, the rest');
          L.Add('  integrated against the exponential');
          L.Add('  (phi functions from one matrix exp)');
          L.Add(Format('  dt = %.4g', [seDt.Value]));
        end;
    end;
    if cbStart.ItemIndex = 0 then
      L.Add('Start: solitary wave (from demos/Benney)')
    else
      L.Add(Format('Start: Gaussian bump, height %.3g', [P.Amp]));
    L.Add(Format('run to t = %.4g in %d slices', [seTime.Value, seSlices.Value]));
    L.Add('');
    if Running then
      L.Add(Format('Running... %d steps, %.1f s', [FSteps, (GetTickCount64 - FStartTick) / 1000]))
    else if Length(FProfiles) > 0 then
    begin
      t := FTimes[High(FTimes)];
      case FLastFlag of
        odeOK: L.Add(Format('Done to t = %.4g: %d steps, %.2f s', [t, FSteps, FElapsed]));
        odeStopped: L.Add(Format('Stopped at t = %.4g: %d steps', [t, FSteps]));
      else
        L.Add(Format('FAILED after t = %.4g', [t]));
      end;
      if FNote <> '' then L.Add('  ' + FNote);
      if FDtUsed > 0 then L.Add(Format('  dt = %.4g', [FDtUsed]));
      if FRho > 0 then
        L.Add(Format('  largest eigenvalue %.3g: dt < %.3g', [FRho, 2.78 / FRho]));
      if Assigned(FGrid) then
        L.Add(Format('  %d right-hand sides, set-up %.0f ms', [FGrid.Calls, FGrid.SetupMs]));
      vmax := -Infinity; vmin := Infinity;
      for j := 0 to FProfiles[High(FProfiles)].Rows - 1 do
      begin
        vmax := Max(vmax, FProfiles[High(FProfiles)].DataPtr[j]);
        vmin := Min(vmin, FProfiles[High(FProfiles)].DataPtr[j]);
      end;
      L.Add(Format('  h - 1 at the end: %.4g .. %.4g', [vmin, vmax]));
      if FSolitary and Assigned(FWave) and Assigned(FGrid) then
      begin
        L.Add('');
        L.Add(Format('Solitary wave: height %.4f, width %.1f,', [FWave.Height, FWave.Width]));
        L.Add(Format('  speed %.5f, from x = %.4g to %.4g',
          [FWave.Speed, FX0, FX0 + FWave.Speed * t]));
        err := 0; iBig := 0; e := 0;
        for i := 0 to High(FProfiles) do
        begin
          ex := FWave.OnGrid(FGrid.X, FX0 + FWave.Speed * FTimes[i]);
          e := 0;
          for j := 0 to ex.Rows - 1 do
            e := Max(e, Abs(FProfiles[i].DataPtr[j] - ex.DataPtr[j]));
          if e > err then begin err := e; iBig := i; end;
        end;
        L.Add(Format('  max |h - exact| %.2g (t = %.3g)', [err, FTimes[iBig]]));
        L.Add(Format('  at the end %.2g', [e]));
        L.Add('  (the flat film is itself unstable, so');
        L.Add('  small disturbances grow behind the wave)');
      end;
    end
    else if FNote <> '' then
      L.Add(FNote);
    L.Add('');
    L.Add('t = 0 at the front, later times behind.');
    if FSolitary and cbExact.Checked then
      L.Add('White: the exact wave, every 5th slice.');
    L.Add('Drag to rotate, wheel to zoom.');
  finally
    L.EndUpdate;
  end;
end;

procedure TfmBenneyHybrid.DoSnapshot(Data: PtrInt);
begin
  case Data of
    0: RunClick(nil);
    2:
      begin
        Application.ProcessMessages;
        with GetFormImage do
        try
          SaveToFile(FSnapshot + '.bmp');
        finally
          Free;
        end;
        WriteLn(memInfo.Lines.Text);
        Application.Terminate;
      end;
  end;
end;

end.
