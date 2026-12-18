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

unit uMetabolicMain;

{*******************************************************************************

     Main form for the Metabolic demo. On the left the patient and the
     monitor's figures (spin edits, built in code; the .lfm holds only the
     form) above the results as text; on the right a TVMPlot2D of the
     alveolar PCO2 estimated through an apnoea of the chosen length. Every
     change recalculates. The calculation is uMetabolic.pas.

     CO2 can be entered and shown in kPa or mmHg; the model works in kPa.

     --snapshot=<prefix> saves the graph as <prefix>.png and the text as
     <prefix>.txt, then exits. Before it, any of --sex=m|f --age= --weight=
     --height= --mv= --rr= --vdapp= --fio2= --eto2= --etco2= --fico2=
     --pb= --apnoea= --temp= --anaes= (CO2 in kPa, core temperature in C,
     the reduction for anaesthesia in percent) replace the starting values.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, ExtCtrls,
  StdCtrls, Spin,
  newVM, uVMPlot2D, uMetabolic;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FLeft, FInputs: TPanel;
    FMemo: TMemo;
    FPlot: TVMPlot2D;
    cbSex, cbUnits: TComboBox;
    seAge, seWeight, seHeight, seMV, seRR, seVDapp, seFiO2, seEtO2,
      seEtCO2, seFiCO2, sePb, seApnoea, seTemp, seAnaes: TFloatSpinEdit;
    lblEtCO2, lblFiCO2: TLabel;
    FUseMmHg: Boolean;
    FUpdating: Boolean;
    FSnapshot: string;
    function AddRow(var Y: Integer; const AText: string; Lo, Hi, Incr: Double;
      Decimals: Integer; const AUnits: string; out UnitLabel: TLabel): TFloatSpinEdit;
    function AddCombo(var Y: Integer; const AText: string;
      const AItems: array of string): TComboBox;
    procedure SetInput(const Inp: TMetInput);
    function GetInput: TMetInput;
    procedure SetCO2Units(UseMmHg: Boolean);
    procedure InputChanged(Sender: TObject);
    procedure UnitsChanged(Sender: TObject);
    procedure Recalculate;
    procedure DoSnapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  PlotPoints = 300;
  CurveColour = TColor($2827D6);   // tab10 red, BGR
  GreyColour = TColor($7F7F7F);

function TForm1.AddRow(var Y: Integer; const AText: string; Lo, Hi, Incr: Double;
  Decimals: Integer; const AUnits: string; out UnitLabel: TLabel): TFloatSpinEdit;
var
  L: TLabel;
begin
  L := TLabel.Create(Self);
  L.Parent := FInputs;
  L.Caption := AText;
  L.Left := 8; L.Top := Y + 4;
  Result := TFloatSpinEdit.Create(Self);
  Result.Parent := FInputs;
  Result.Left := 200; Result.Top := Y; Result.Width := 90;
  Result.MinValue := Lo; Result.MaxValue := Hi;
  Result.Increment := Incr; Result.DecimalPlaces := Decimals;
  Result.OnChange := @InputChanged;
  UnitLabel := TLabel.Create(Self);
  UnitLabel.Parent := FInputs;
  UnitLabel.Caption := AUnits;
  UnitLabel.Left := 298; UnitLabel.Top := Y + 4;
  Inc(Y, 27);
end;

function TForm1.AddCombo(var Y: Integer; const AText: string;
  const AItems: array of string): TComboBox;
var
  L: TLabel;
  i: Integer;
begin
  L := TLabel.Create(Self);
  L.Parent := FInputs;
  L.Caption := AText;
  L.Left := 8; L.Top := Y + 4;
  Result := TComboBox.Create(Self);
  Result.Parent := FInputs;
  Result.Left := 200; Result.Top := Y; Result.Width := 90;
  Result.Style := csDropDownList;
  for i := 0 to High(AItems) do
    Result.Items.Add(AItems[i]);
  Result.ItemIndex := 0;
  Inc(Y, 27);
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  Y, i, p: Integer;
  U: TLabel;
  Inp: TMetInput;
  Arg, Key: string;
  V: Double;
  FS: TFormatSettings;
begin
  Caption := 'Metabolic rate, VO2 and VCO2 from the anaesthetic monitor';
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';

  FLeft := TPanel.Create(Self);
  FLeft.Parent := Self;
  FLeft.Align := alLeft;
  FLeft.Width := 500;
  FLeft.BevelOuter := bvNone;

  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := Self;
  FPlot.Align := alClient;
  FPlot.XAxisTitle := 'time without ventilation (min)';

  FInputs := TPanel.Create(Self);
  FInputs.Parent := FLeft;
  FInputs.Align := alTop;
  FInputs.BevelOuter := bvNone;

  FUpdating := True;
  Y := 8;
  cbSex := AddCombo(Y, 'Sex', ['Male', 'Female']);
  seAge := AddRow(Y, 'Age', 1, 110, 1, 0, 'years', U);
  seWeight := AddRow(Y, 'Weight', 2, 300, 1, 1, 'kg', U);
  seHeight := AddRow(Y, 'Height', 40, 230, 1, 0, 'cm', U);
  seTemp := AddRow(Y, 'Core temperature', 20, 43, 0.1, 1, 'C', U);
  seAnaes := AddRow(Y, 'Reduction for anaesthesia', 0, 60, 1, 0,
    '% of metabolic rate  (0 if awake)', U);
  Inc(Y, 6);
  seMV := AddRow(Y, 'Minute volume', 0.1, 40, 0.1, 2, 'L/min', U);
  seRR := AddRow(Y, 'Respiratory rate', 1, 150, 1, 0, '/min', U);
  seVDapp := AddRow(Y, 'Apparatus dead space', 0, 300, 5, 0, 'mL  (filter, catheter mount)', U);
  Inc(Y, 6);
  seFiO2 := AddRow(Y, 'Inspired oxygen', 10, 100, 1, 1, '%', U);
  seEtO2 := AddRow(Y, 'End-tidal oxygen', 5, 100, 1, 1, '%', U);
  cbUnits := AddCombo(Y, 'CO2 units', ['kPa', 'mmHg']);
  seEtCO2 := AddRow(Y, 'End-tidal CO2', 0.5, 20, 0.1, 2, 'kPa', lblEtCO2);
  seFiCO2 := AddRow(Y, 'Inspired CO2', 0, 5, 0.1, 2, 'kPa', lblFiCO2);
  sePb := AddRow(Y, 'Barometric pressure', 40, 120, 0.1, 1, 'kPa', U);
  Inc(Y, 6);
  seApnoea := AddRow(Y, 'Apnoea', 1, 30, 1, 1, 'min', U);
  FInputs.Height := Y + 6;

  FMemo := TMemo.Create(Self);
  FMemo.Parent := FLeft;
  FMemo.Align := alClient;
  FMemo.BorderSpacing.Left := 8;
  FMemo.BorderSpacing.Right := 8;
  FMemo.BorderSpacing.Bottom := 8;
  FMemo.Font.Name := 'Consolas';
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssAutoBoth;
  FMemo.WordWrap := False;

  cbSex.OnChange := @InputChanged;
  cbUnits.OnChange := @UnitsChanged;

  Inp := DefaultInput;
  for i := 1 to ParamCount do
  begin
    Arg := ParamStr(i);
    p := Pos('=', Arg);
    if (Copy(Arg, 1, 2) <> '--') or (p = 0) then Continue;
    Key := LowerCase(Copy(Arg, 3, p - 3));
    Arg := Copy(Arg, p + 1, MaxInt);
    if Key = 'snapshot' then begin FSnapshot := Arg; Continue; end;
    if Key = 'sex' then
    begin
      if LowerCase(Copy(Arg, 1, 1)) = 'f' then Inp.Sex := sxFemale else Inp.Sex := sxMale;
      Continue;
    end;
    if not TryStrToFloat(Arg, V, FS) then Continue;
    case Key of
      'age': Inp.AgeYr := V;
      'weight': Inp.WeightKg := V;
      'height': Inp.HeightCm := V;
      'mv': Inp.MinuteVolume := V;
      'rr': Inp.RespRate := V;
      'vdapp': Inp.ApparatusDeadSpace := V;
      'fio2': Inp.FiO2 := V;
      'eto2': Inp.EtO2 := V;
      'etco2': Inp.EtCO2 := V;
      'fico2': Inp.FiCO2 := V;
      'pb': Inp.Barometric := V;
      'apnoea': Inp.ApnoeaMin := V;
      'temp': Inp.CoreTempC := V;
      'anaes': Inp.AnaesReduction := V;
    end;
  end;
  SetInput(Inp);
  FUpdating := False;
  Recalculate;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if FSnapshot <> '' then
    Application.QueueAsyncCall(@DoSnapshot, 0);
end;

procedure TForm1.DoSnapshot(Data: PtrInt);
begin
  Application.ProcessMessages;
  FPlot.SaveToPNG(FSnapshot + '.png');
  FMemo.Lines.SaveToFile(FSnapshot + '.txt');
  Close;
end;

// The CO2 edits hold kPa or mmHg; everything else is in the model's units.
procedure TForm1.SetCO2Units(UseMmHg: Boolean);
var
  Et, Fi, K: Double;
begin
  if FUseMmHg then K := KPaPerMmHg else K := 1;
  Et := seEtCO2.Value * K;      // to kPa in the old units
  Fi := seFiCO2.Value * K;
  FUseMmHg := UseMmHg;
  if UseMmHg then
  begin
    seEtCO2.DecimalPlaces := 1; seEtCO2.Increment := 1;
    seEtCO2.MinValue := 4; seEtCO2.MaxValue := 150;
    seFiCO2.DecimalPlaces := 1; seFiCO2.Increment := 1;
    seFiCO2.MinValue := 0; seFiCO2.MaxValue := 40;
    lblEtCO2.Caption := 'mmHg'; lblFiCO2.Caption := 'mmHg';
    K := KPaPerMmHg;
  end
  else
  begin
    seEtCO2.DecimalPlaces := 2; seEtCO2.Increment := 0.1;
    seEtCO2.MinValue := 0.5; seEtCO2.MaxValue := 20;
    seFiCO2.DecimalPlaces := 2; seFiCO2.Increment := 0.1;
    seFiCO2.MinValue := 0; seFiCO2.MaxValue := 5;
    lblEtCO2.Caption := 'kPa'; lblFiCO2.Caption := 'kPa';
    K := 1;
  end;
  seEtCO2.Value := Et / K;
  seFiCO2.Value := Fi / K;
end;

procedure TForm1.SetInput(const Inp: TMetInput);
var
  K: Double;
begin
  if FUseMmHg then K := KPaPerMmHg else K := 1;
  cbSex.ItemIndex := Ord(Inp.Sex);
  seAge.Value := Inp.AgeYr;
  seWeight.Value := Inp.WeightKg;
  seHeight.Value := Inp.HeightCm;
  seMV.Value := Inp.MinuteVolume;
  seRR.Value := Inp.RespRate;
  seVDapp.Value := Inp.ApparatusDeadSpace;
  seFiO2.Value := Inp.FiO2;
  seEtO2.Value := Inp.EtO2;
  seEtCO2.Value := Inp.EtCO2 / K;
  seFiCO2.Value := Inp.FiCO2 / K;
  sePb.Value := Inp.Barometric;
  seApnoea.Value := Inp.ApnoeaMin;
  seTemp.Value := Inp.CoreTempC;
  seAnaes.Value := Inp.AnaesReduction;
end;

function TForm1.GetInput: TMetInput;
var
  K: Double;
begin
  if FUseMmHg then K := KPaPerMmHg else K := 1;
  if cbSex.ItemIndex = 1 then Result.Sex := sxFemale else Result.Sex := sxMale;
  Result.AgeYr := seAge.Value;
  Result.WeightKg := seWeight.Value;
  Result.HeightCm := seHeight.Value;
  Result.MinuteVolume := seMV.Value;
  Result.RespRate := seRR.Value;
  Result.ApparatusDeadSpace := seVDapp.Value;
  Result.FiO2 := seFiO2.Value;
  Result.EtO2 := seEtO2.Value;
  Result.EtCO2 := seEtCO2.Value * K;
  Result.FiCO2 := seFiCO2.Value * K;
  Result.Barometric := sePb.Value;
  Result.ApnoeaMin := seApnoea.Value;
  Result.CoreTempC := seTemp.Value;
  Result.AnaesReduction := seAnaes.Value;
end;

procedure TForm1.InputChanged(Sender: TObject);
begin
  if not FUpdating then Recalculate;
end;

procedure TForm1.UnitsChanged(Sender: TObject);
begin
  if FUpdating then Exit;
  FUpdating := True;
  try
    SetCO2Units(cbUnits.ItemIndex = 1);
  finally
    FUpdating := False;
  end;
  Recalculate;
end;

procedure TForm1.Recalculate;
var
  Inp: TMetInput;
  R: TMetResult;
  X, Curve, Linear: TVMobj;
  k: Integer;
  t, Scale, P: Double;
  PUnit: string;
begin
  Inp := GetInput;
  R := Calculate(Inp);

  FMemo.Lines.BeginUpdate;
  try
    FMemo.Clear;
    Describe(Inp, R, FUseMmHg, FMemo.Lines);
  finally
    FMemo.Lines.EndUpdate;
  end;
  FMemo.SelStart := 0;

  FPlot.ClearSeries;
  FPlot.ClearXMarkers;
  if FUseMmHg then
  begin
    Scale := 1 / KPaPerMmHg; PUnit := 'mmHg';
  end
  else
  begin
    Scale := 1; PUnit := 'kPa';
  end;
  FPlot.YAxisTitle := 'alveolar PCO2 (' + PUnit + ')';
  if not R.Ok then
  begin
    FPlot.Title := 'No result: ' + R.Error;
    Exit;
  end;

  X := TVMobj.Create(1, PlotPoints);
  Curve := TVMobj.Create(1, PlotPoints);
  Linear := TVMobj.Create(1, PlotPoints);
  for k := 0 to PlotPoints - 1 do
  begin
    t := Inp.ApnoeaMin * k / (PlotPoints - 1);
    X[0, k] := t;
    Curve[0, k] := Scale * ApnoeaPCO2(Inp, R, t);
    // the later, steady rise carried back to the start
    Linear[0, k] := Scale * (Inp.EtCO2 + R.VenousStep + R.RiseRate * t);
  end;
  FPlot.SetSeriesStyle(0, CurveColour, 2.5, plsSolid, 'estimated alveolar PCO2');
  FPlot.SetSeriesStyle(1, GreyColour, 1.5, plsDash,
    'mixed venous: ' + PressureText(R.RiseRate, FUseMmHg) + ' per min');
  FPlot.SetData(X, [Curve, Linear]);
  P := ApnoeaPCO2(Inp, R, Inp.ApnoeaMin);
  FPlot.Title := Format('Apnoea: PCO2 %s to %s in %.3g min (VCO2 %.0f mL/min)',
    [PressureText(Inp.EtCO2, FUseMmHg), PressureText(P, FUseMmHg), Inp.ApnoeaMin,
     R.VCO2]);
end;

end.
