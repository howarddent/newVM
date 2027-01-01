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

unit urfcoilmain;

{ Demo: a small air-cored VHF coil by spectral finite elements - its
  inductance, resistance, self-capacitance, self-resonance and Q, with
  an OpenGL picture of the coil and its lines of force. The numerics
  are in urfcoilmodel.pas, the picture in urfcoilview.pas.

  Command line: --dia=<inner diameter, mm> --wire=<wire diameter, mm>
  --turns=<n> --gap=<gap between turns, mm> --freq=<MHz>
  --order=<4|6|8> --sweep --mesh
  --snapshot=<prefix> (saves <prefix>_3d.png, _side.png, _end.png,
  _current.png and _window.bmp, prints the figures and exits). }

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls,
  ExtCtrls, ComCtrls, Spin, newVM, uVMPlot2D, urfcoilmodel, urfcoilview;

type

  { TForm1 }
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FCoil: TRFCoil;
    FView: TRFCoilView;
    FPlot: TVMPlot2D;
    FPages: TPageControl;
    FMemo: TMemo;
    FGauge, FOrder, FPlanes: TComboBox;
    FWire, FDia, FGap, FFreq: TFloatSpinEdit;
    FTurns: TSpinEdit;
    FLines, FArrows, FMesh, FLegs: TCheckBox;
    FTimer: TTimer;
    FBusy: Boolean;
    FSweep: TStringList;
    function Params: TRFCoilParams;
    procedure Changed(Sender: TObject);
    procedure GaugeChange(Sender: TObject);
    procedure TimerTick(Sender: TObject);
    procedure ViewChange(Sender: TObject);
    procedure ResetClick(Sender: TObject);
    procedure SaveClick(Sender: TObject);
    procedure SweepClick(Sender: TObject);
    procedure Solve;
    procedure ShowFigures;
    procedure ShowPlot;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  GaugeCount = 15;
  GaugeNo: array[0..GaugeCount - 1] of Integer = (10, 12, 14, 16, 18, 19, 20,
    21, 22, 23, 24, 25, 26, 28, 30);
  GaugeMm: array[0..GaugeCount - 1] of Double = (3.251, 2.642, 2.032, 1.626,
    1.219, 1.016, 0.914, 0.813, 0.711, 0.610, 0.559, 0.508, 0.457, 0.376, 0.315);
  OrderValues: array[0..2] of Integer = (4, 6, 8);
  PlaneValues: array[0..4] of Integer = (1, 2, 4, 6, 8);
  MinGapRatio = 0.08;

function GaugeName(Dia: Double): string;
var
  K: Integer;
begin
  Result := '';
  for K := 0 to GaugeCount - 1 do
    if Abs(GaugeMm[K] - Dia) < 0.0015 then Result := Format(' (%d SWG)', [GaugeNo[K]]);
end;

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  Left1: TPanel;
  Y, K: Integer;
  Tab: TTabSheet;
  Btn: TButton;

  function AddLabel(const S: string; AY: Integer): TLabel;
  begin
    Result := TLabel.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(8, AY + 4, 190, 18);
    Result.Caption := S;
  end;

  function AddFloat(const S, Option: string; Lo, Hi, Default, Step: Double;
    Decimals: Integer): TFloatSpinEdit;
  begin
    AddLabel(S, Y);
    Result := TFloatSpinEdit.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(200, Y, 110, 26);
    Result.DecimalPlaces := Decimals;
    Result.MinValue := Lo;
    Result.MaxValue := Hi;
    Result.Increment := Step;
    Result.Value := EnsureRange(StrToFloatDef(Application.GetOptionValue(Option),
      Default), Lo, Hi);
    Result.OnChange := @Changed;
    Inc(Y, 30);
  end;

  function AddCheck(const S: string; AX: Integer; Checked1: Boolean): TCheckBox;
  begin
    Result := TCheckBox.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(AX, Y, 150, 22);
    Result.Caption := S;
    Result.Checked := Checked1;
    Result.OnChange := @ViewChange;
  end;

  function AddButton(const S: string; AX, AW: Integer; Handler: TNotifyEvent): TButton;
  begin
    Result := TButton.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(AX, Y, AW, 28);
    Result.Caption := S;
    Result.OnClick := Handler;
  end;

begin
  FSweep := TStringList.Create;
  Left1 := TPanel.Create(Self);
  Left1.Parent := Self;
  Left1.Align := alLeft;
  Left1.Width := 560;
  Left1.BevelOuter := bvNone;

  Y := 8;
  AddLabel('Wire gauge', Y);
  FGauge := TComboBox.Create(Self);
  FGauge.Parent := Left1;
  FGauge.SetBounds(200, Y, 110, 26);
  FGauge.Style := csDropDownList;
  for K := 0 to GaugeCount - 1 do
    FGauge.Items.Add(Format('%d SWG', [GaugeNo[K]]));
  FGauge.ItemIndex := 6;
  FGauge.OnChange := @GaugeChange;
  Inc(Y, 30);
  FWire := AddFloat('Wire diameter (mm)', 'wire', 0.2, 3.5, 0.914, 0.05, 3);
  FDia := AddFloat('Coil inner diameter (mm)', 'dia', 1, 40, 4, 0.5, 2);
  AddLabel('Turns', Y);
  FTurns := TSpinEdit.Create(Self);
  FTurns.Parent := Left1;
  FTurns.SetBounds(200, Y, 110, 26);
  FTurns.MinValue := 1;
  FTurns.MaxValue := 12;
  FTurns.Value := EnsureRange(StrToIntDef(Application.GetOptionValue('turns'), 4), 1, 12);
  FTurns.OnChange := @Changed;
  Inc(Y, 30);
  FGap := AddFloat('Gap between turns (mm)', 'gap', 0.02, 20, 0.914, 0.1, 3);
  FFreq := AddFloat('Frequency (MHz)', 'freq', 1, 1000, 98, 1, 1);
  AddLabel('Element order', Y);
  FOrder := TComboBox.Create(Self);
  FOrder.Parent := Left1;
  FOrder.SetBounds(200, Y, 110, 26);
  FOrder.Style := csDropDownList;
  for K := 0 to High(OrderValues) do FOrder.Items.Add(IntToStr(OrderValues[K]));
  FOrder.ItemIndex := 1;
  for K := 0 to High(OrderValues) do
    if Application.GetOptionValue('order') = IntToStr(OrderValues[K]) then
      FOrder.ItemIndex := K;
  FOrder.OnChange := @Changed;
  Inc(Y, 34);

  Y := 8;
  FLines := AddCheck('Lines of force', 340, True);
  Inc(Y, 24);
  FArrows := AddCheck('Arrows', 340, True);
  Inc(Y, 24);
  FMesh := AddCheck('Finite elements', 340, Application.HasOption('mesh'));
  Inc(Y, 24);
  FLegs := AddCheck('Legs (for show)', 340, True);
  Inc(Y, 28);
  with TLabel.Create(Self) do begin
    Parent := Left1;
    SetBounds(340, Y + 4, 90, 18);
    Caption := 'Half planes';
  end;
  FPlanes := TComboBox.Create(Self);
  FPlanes.Parent := Left1;
  FPlanes.SetBounds(440, Y, 70, 26);
  FPlanes.Style := csDropDownList;
  for K := 0 to High(PlaneValues) do FPlanes.Items.Add(IntToStr(PlaneValues[K]));
  FPlanes.ItemIndex := 2;
  FPlanes.OnChange := @ViewChange;
  Inc(Y, 34);
  AddButton('Reset view', 340, 100, @ResetClick);
  AddButton('Save picture', 446, 104, @SaveClick);
  Inc(Y, 34);
  Btn := AddButton('Sweep the gap', 340, 210, @SweepClick);
  Btn.Hint := 'Solve for a range of gaps between the turns';

  FMemo := TMemo.Create(Self);
  FMemo.Parent := Left1;
  FMemo.SetBounds(8, 226, Left1.Width - 16, 600);
  FMemo.Anchors := [akLeft, akTop, akRight, akBottom];
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssAutoBoth;
  FMemo.WordWrap := False;
  FMemo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  FMemo.Font.Size := 9;

  FPages := TPageControl.Create(Self);
  FPages.Parent := Self;
  FPages.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Coil and magnetic field';
  FView := TRFCoilView.Create(Self);
  FView.Parent := Tab;
  FView.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Current round the wire';
  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := Tab;
  FPlot.Align := alClient;

  FTimer := TTimer.Create(Self);
  FTimer.Enabled := False;
  FTimer.Interval := 350;
  FTimer.OnTimer := @TimerTick;
  FMemo.Height := ClientHeight - 234;
  ViewChange(nil);
end;

procedure TForm1.FormDestroy(Sender: TObject);
begin
  FView.SetModel(nil);
  FCoil.Free;
  FSweep.Free;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if FCoil = nil then Solve;
  if Application.HasOption('sweep') then SweepClick(nil);
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

function TForm1.Params: TRFCoilParams;
begin
  Result := DefaultCoil;
  Result.WireDia := FWire.Value;
  Result.InnerDia := FDia.Value;
  Result.Turns := FTurns.Value;
  Result.Pitch := FWire.Value + Max(FGap.Value, MinGapRatio * FWire.Value);
  Result.Freq := FFreq.Value * 1e6;
  Result.Order := OrderValues[FOrder.ItemIndex];
end;

procedure TForm1.Changed(Sender: TObject);
begin
  if FBusy then Exit;
  FSweep.Clear;
  FTimer.Enabled := False;
  FTimer.Enabled := True;
end;

procedure TForm1.GaugeChange(Sender: TObject);
begin
  FWire.Value := GaugeMm[FGauge.ItemIndex];
  Changed(Sender);
end;

procedure TForm1.TimerTick(Sender: TObject);
begin
  FTimer.Enabled := False;
  Solve;
end;

procedure TForm1.ViewChange(Sender: TObject);
begin
  FView.ShowLines := FLines.Checked;
  FView.ShowArrows := FArrows.Checked;
  FView.ShowMesh := FMesh.Checked;
  FView.ShowLegs := FLegs.Checked;
  FView.Planes := PlaneValues[FPlanes.ItemIndex];
end;

procedure TForm1.ResetClick(Sender: TObject);
begin
  FView.ResetView;
end;

procedure TForm1.SaveClick(Sender: TObject);
var
  Dlg: TSaveDialog;
begin
  Dlg := TSaveDialog.Create(Self);
  try
    Dlg.DefaultExt := 'png';
    Dlg.Filter := 'PNG|*.png';
    Dlg.FileName := 'rf_coil.png';
    if Dlg.Execute then
      if FPages.ActivePageIndex = 0 then FView.SaveToPNG(Dlg.FileName)
      else FPlot.SaveToPNG(Dlg.FileName);
  finally
    Dlg.Free;
  end;
end;

procedure TForm1.Solve;
var
  NewCoil: TRFCoil;
begin
  if FBusy then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  try
    try
      NewCoil := TRFCoil.Create(Params);
    except
      on E: Exception do begin
        FMemo.Lines.Text := 'No solution: ' + E.Message;
        Exit;
      end;
    end;
    FView.SetModel(NewCoil);
    FCoil.Free;
    FCoil := NewCoil;
    ShowFigures;
    ShowPlot;
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
end;

procedure TForm1.SweepClick(Sender: TObject);
const
  Ratios: array[0..8] of Double = (0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4);
var
  P: TRFCoilParams;
  C: TRFCoil;
  K: Integer;
begin
  if FBusy then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  try
    FSweep.Clear;
    FSweep.Add('');
    FSweep.Add(Format('GAP SWEPT (other dimensions as above, %.1f MHz)', [FFreq.Value]));
    FSweep.Add('   gap   length       L       R      Q   C self  C to tune  self-res.');
    FSweep.Add('    mm       mm      nH   mOhm              pF         pF        GHz');
    for K := 0 to High(Ratios) do begin
      P := Params;
      P.Pitch := P.WireDia * (1 + Ratios[K]);
      C := TRFCoil.Create(P);
      try
        if P.Turns > 1 then
          FSweep.Add(Format('%6.3f %8.2f %7.2f %7.1f %6.0f %8.3f %10.1f %10.2f',
            [P.Pitch - P.WireDia, (P.Turns - 1) * P.Pitch + P.WireDia, C.L * 1e9,
             C.Rac * 1e3, C.Q, C.Cfloat * 1e12, C.TuneCap(P.Freq) * 1e12, C.Fsrf * 1e-9]))
        else
          FSweep.Add(Format('%6.3f %8.2f %7.2f %7.1f %6.0f', [P.Pitch - P.WireDia,
            P.WireDia, C.L * 1e9, C.Rac * 1e3, C.Q]));
      finally
        C.Free;
      end;
      Application.ProcessMessages;
    end;
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
  if FCoil <> nil then ShowFigures;
end;

procedure TForm1.ShowFigures;
const
  Band: array[0..2] of Double = (88e6, 98e6, 108e6);
var
  L: TStrings;
  C: TRFCoil;
  P: TRFCoilParams;
  K: Integer;
  X, F, Ct, SumF, SumS: Double;
begin
  C := FCoil;
  P := C.Par;
  F := P.Freq;
  X := 2 * Pi * F * C.L;
  L := FMemo.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add('COIL');
    if P.Turns = 1 then
      L.Add(Format('  1 turn of %.3f mm copper wire%s', [P.WireDia, GaugeName(P.WireDia)]))
    else
      L.Add(Format('  %d turns of %.3f mm copper wire%s', [P.Turns, P.WireDia,
        GaugeName(P.WireDia)]));
    L.Add(Format('  diameter: inner %.2f mm, mean %.3f mm, outer %.2f mm',
      [P.InnerDia, 2 * C.MeanRad, P.InnerDia + 2 * P.WireDia]));
    L.Add(Format('  pitch %.3f mm (gap %.3f mm), length over the wire %.2f mm',
      [P.Pitch, P.Pitch - P.WireDia, (P.Turns - 1) * P.Pitch + P.WireDia]));
    L.Add(Format('  wire in the turns %.1f mm (legs not counted)', [C.WireLen * 1e3]));
    L.Add('');
    L.Add(Format('AT %.1f MHz', [F * 1e-6]));
    L.Add(Format('  Inductance        %8.2f nH   (outside the wire %.2f, in its skin %.2f)',
      [C.L * 1e9, C.Lext * 1e9, C.Lint * 1e9]));
    L.Add(Format('  Reactance         %8.2f ohm', [X]));
    L.Add(Format('  Resistance        %8.1f mOhm (d.c. %.2f mOhm)', [C.Rac * 1e3, C.Rdc * 1e3]));
    L.Add(Format('     skin effect alone %.1f mOhm; the other turns'' field x %.2f',
      [C.RacAlone * 1e3, C.Rac / C.RacAlone]));
    L.Add(Format('  Q                 %8.0f      (unloaded, copper loss only)', [C.Q]));
    if P.Turns > 1 then begin
      L.Add(Format('  Self-capacitance  %8.3f pF   (coil floating; one end earthed %.3f)',
        [C.Cfloat * 1e12, C.Cearth * 1e12]));
      L.Add(Format('  Self-resonance    %8.2f GHz  (one end earthed %.2f)',
        [C.Fsrf * 1e-9, C.FsrfEarth * 1e-9]));
    end
    else
      L.Add('  Self-capacitance: one turn has none in this model');
    L.Add(Format('  skin depth %.2f um = wire radius / %.0f; surface resistance %.2f mOhm/square',
      [C.SkinDepth * 1e6, C.WireRad * 1e-3 / C.SkinDepth, C.Rs * 1e3]));
    L.Add(Format('  field at the centre %.0f uT per ampere', [C.BCentre * 1e6]));
    L.Add('');
    L.Add('TUNING OVER THE FM BROADCAST BAND');
    L.Add('  capacitance across the coil (the circuit''s strays included):');
    for K := 0 to 2 do begin
      Ct := C.TuneCap(Band[K]);
      L.Add(Format('    %5.0f MHz  %7.1f pF', [Band[K] * 1e-6, Ct * 1e12]));
    end;
    L.Add(Format('  at %.1f MHz: tuned circuit impedance Q X = %.2f kohm, bandwidth %.0f kHz',
      [F * 1e-6, C.Q * X * 1e-3, F / C.Q * 1e-3]));
    L.Add('  (unloaded; a real circuit''s Q is set by what is connected to it)');
    L.Add('');
    L.Add('BY TURN        share of flux   share of loss   net current');
    SumF := Sum(C.TurnFlux);
    SumS := C.Squares;
    for K := 0 to P.Turns - 1 do
      L.Add(Format('  turn %2d      %8.1f %%      %8.1f %%      %9.5f', [K + 1,
        100 * C.TurnFlux[K] / SumF, 100 * C.TurnSquares[K] / SumS, C.TurnCurrent[K]]));
    L.Add('');
    L.Add('FORMULAS, FOR COMPARISON');
    L.Add(Format('  thin wires (Maxwell''s rings)   %.2f nH', [ThinWireInductance(P) * 1e9]));
    L.Add(Format('  Wheeler''s current sheet        %.2f nH', [WheelerInductance(P) * 1e9]));
    L.Add('  Both put the current at the wire''s centre; at VHF it is on the');
    L.Add('  surface and crowds to the inside of the turns, which lowers L.');
    L.Add('');
    L.Add('FINITE ELEMENTS');
    L.Add(Format('  %d spectral elements of order %d, %d unknowns', [C.NElem, C.Order,
      C.Unknowns]));
    L.Add(Format('  wire as a polygon of %d sides; boundary %.0f mm away',
      [4 * P.Sides, C.Outer]));
    L.Add(Format('  %d magnetic and %d electric solves: mesh %.0f ms, solving %.0f ms',
      [P.Turns, P.Turns, C.MeshMs, C.SolveMs]));
    L.Add('');
    L.Add('NOT IN THE MODEL: the legs and their inductance (about 1 nH/mm),');
    L.Add('the helix''s pitch, the circuit board, enamel, radiation.');
    L.AddStrings(FSweep);
  finally
    L.EndUpdate;
  end;
  FMemo.SelStart := 0;
end;

{ the surface current density round each turn, over the uniform value;
  the angle is measured from the side facing the coil's axis, positive
  towards the end of the coil the turn is nearer }
procedure TForm1.ShowPlot;
const
  Cols: array[0..5] of TColor = ($002828C8, $00C85028, $00289628, $000096DC,
    $00A03CA0, $00646464);
var
  K, I, J, N, Half: Integer;
  A, V: array of Double;
  T: Double;
  XV, YV: TVMobj;
begin
  FPlot.ClearSeries;
  FPlot.Title := 'Surface current density round the wire of each turn';
  FPlot.XAxisTitle := 'angle round the wire, degrees: 0 faces the axis, +90 the coil''s near end, -90 its middle';
  FPlot.YAxisTitle := 'K / (I / 2 pi a)';
  { the two halves of the coil are mirror images: the first half's turns }
  Half := (FCoil.Par.Turns + 1) div 2;
  for K := 0 to Half - 1 do begin
    N := Length(FCoil.SurfAngle[K]);
    SetLength(A, N);
    SetLength(V, N);
    for I := 0 to N - 1 do begin
      A[I] := FCoil.SurfAngle[K][I] - 180;
      if A[I] < -180 then A[I] := A[I] + 360;
      if A[I] >= 180 - 1e-9 then A[I] := A[I] - 360;
      V[I] := FCoil.SurfK[K][I];
    end;
    for I := 1 to N - 1 do begin
      J := I;
      while (J > 0) and (A[J - 1] > A[J]) do begin
        T := A[J];  A[J] := A[J - 1];  A[J - 1] := T;
        T := V[J];  V[J] := V[J - 1];  V[J - 1] := T;
        Dec(J);
      end;
    end;
    XV := TVMobj.Create(1, N);
    YV := TVMobj.Create(1, N);
    for I := 0 to N - 1 do begin
      XV[0, I] := A[I];
      YV[0, I] := V[I];
    end;
    FPlot.SetSeriesData(K, XV, YV);
    if K = 0 then
      FPlot.SetSeriesStyle(K, Cols[K mod 6], 2, plsSolid, 'turn 1 (end)')
    else
      FPlot.SetSeriesStyle(K, Cols[K mod 6], 2, plsSolid, Format('turn %d', [K + 1]));
  end;
end;

procedure TForm1.Snapshot(Data: PtrInt);
var
  Prefix: string;
  Bmp: TBitmap;

  procedure Report(Ok: Boolean; const FileName: string);
  begin
    if Ok then WriteLn('saved ', FileName)
    else begin
      WriteLn(StdErr, 'could not save ', FileName);
      ExitCode := 1;
    end;
  end;

begin
  Application.ProcessMessages;
  Prefix := Application.GetOptionValue('snapshot');
  Report(FView.SaveToPNG(Prefix + '_3d.png'), Prefix + '_3d.png');
  FView.SetView(0, 0, 0.75);
  Report(FView.SaveToPNG(Prefix + '_side.png'), Prefix + '_side.png');
  FView.SetView(-90, 0, 0.75);
  Report(FView.SaveToPNG(Prefix + '_end.png'), Prefix + '_end.png');
  FView.ResetView;
  FPages.ActivePageIndex := 1;
  Application.ProcessMessages;
  Report(FPlot.SaveToPNG(Prefix + '_current.png'), Prefix + '_current.png');
  FPages.ActivePageIndex := 0;
  Application.ProcessMessages;
  Bmp := GetFormImage;
  try
    Bmp.SaveToFile(Prefix + '_window.bmp');
  finally
    Bmp.Free;
  end;
  WriteLn(FMemo.Lines.Text);
  Application.Terminate;
end;

end.
