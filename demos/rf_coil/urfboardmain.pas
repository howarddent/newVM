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

unit urfboardmain;

{ Demo: the VHF coil of RFCoil mounted on a copper-clad board and fed by
  a coplanar strip from an SMA connector on the board's edge; what the
  coil is worth there and what the connector sees. The numerics are in
  urfboardmodel.pas (and urfcoilmodel.pas), the picture in
  urfboardview.pas.

  Command line: --dia --wire --turns --gap --freq --order as RFCoil;
  --clear=<coil above the copper, mm> --strip=<mm> --slot=<gap in the
  copper, mm> --board=<mm> --thick=<mm> --eps=<relative permittivity>
  --back (copper underneath as well) --find50
  --ct=<pF across the connector> --cs=<pF in series> (given: not matched
  automatically) --capq=<the capacitors' Q, 0 = lossless>
  --snapshot=<prefix> (saves <prefix>_3d.png, _top.png, _side.png,
  _impedance.png, _smith.png, _s11.png and _window.bmp, prints the figures and exits). }

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls,
  ExtCtrls, ComCtrls, Spin, newVM, uVMPlot2D, urfcoilmodel, urfboardmodel,
  urfcoilview, urfboardview;

type

  { TForm1 }
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FBoard: TRFBoard;
    FView: TRFBoardView;
    FPlot, FRL: TVMPlot2D;
    FCt, FCs, FCapQ: TFloatSpinEdit;
    FAuto: TCheckBox;
    FSmith: TPaintBox;
    FPages: TPageControl;
    FMemo: TMemo;
    FGauge, FOrder, FAround: TComboBox;
    FWire, FDia, FGap, FFreq, FClear, FStrip, FSlot, FSize, FThick, FEps: TFloatSpinEdit;
    FTurns: TSpinEdit;
    FLines, FArrows, FMesh, FBack: TCheckBox;
    FTimer: TTimer;
    FBusy: Boolean;
    FGap50: Double;
    FHave50: Boolean;
    function Params: TRFBoardParams;
    procedure Changed(Sender: TObject);
    procedure GaugeChange(Sender: TObject);
    procedure TimerTick(Sender: TObject);
    procedure ViewChange(Sender: TObject);
    procedure ResetClick(Sender: TObject);
    procedure SaveClick(Sender: TObject);
    procedure Find50Click(Sender: TObject);
    procedure Solve;
    procedure ShowFigures;
    procedure ShowPlot;
    procedure ShowS11;
    procedure ApplyMatch;
    procedure CapChange(Sender: TObject);
    procedure CapQChange(Sender: TObject);
    procedure AutoChange(Sender: TObject);
    function Bandwidth(Level: Double): Double;
    procedure SmithPaint(Sender: TObject);
    procedure DrawSmith(Cv: TCanvas; W, H: Integer);
    function SaveSmith(const FileName: string): Boolean;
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
  AroundValues: array[0..3] of Integer = (4, 6, 8, 12);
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
  Y, K, ColX: Integer;
  Tab: TTabSheet;

  function AddLabel(const S: string; AY: Integer): TLabel;
  begin
    Result := TLabel.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(ColX, AY + 4, 176, 18);
    Result.Caption := S;
  end;

  function AddFloat(const S, Option: string; Lo, Hi, Default, Step: Double;
    Decimals: Integer): TFloatSpinEdit;
  begin
    AddLabel(S, Y);
    Result := TFloatSpinEdit.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(ColX + 178, Y, 92, 26);
    Result.DecimalPlaces := Decimals;
    Result.MinValue := Lo;
    Result.MaxValue := Hi;
    Result.Increment := Step;
    Result.Value := EnsureRange(StrToFloatDef(Application.GetOptionValue(Option),
      Default), Lo, Hi);
    Result.OnChange := @Changed;
    Inc(Y, 29);
  end;

  function AddCheck(const S: string; AX, AW: Integer; Checked1: Boolean;
    Handler: TNotifyEvent): TCheckBox;
  begin
    Result := TCheckBox.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(AX, Y, AW, 22);
    Result.Caption := S;
    Result.Checked := Checked1;
    Result.OnChange := Handler;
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
  Left1 := TPanel.Create(Self);
  Left1.Parent := Self;
  Left1.Align := alLeft;
  Left1.Width := 580;
  Left1.BevelOuter := bvNone;

  { the coil }
  ColX := 8;
  Y := 8;
  AddLabel('Wire gauge', Y);
  FGauge := TComboBox.Create(Self);
  FGauge.Parent := Left1;
  FGauge.SetBounds(ColX + 178, Y, 92, 26);
  FGauge.Style := csDropDownList;
  for K := 0 to GaugeCount - 1 do
    FGauge.Items.Add(Format('%d SWG', [GaugeNo[K]]));
  FGauge.ItemIndex := 6;
  FGauge.OnChange := @GaugeChange;
  Inc(Y, 29);
  FWire := AddFloat('Wire diameter (mm)', 'wire', 0.2, 3.5, 0.914, 0.05, 3);
  FDia := AddFloat('Coil inner diameter (mm)', 'dia', 1, 20, 4, 0.5, 2);
  AddLabel('Turns', Y);
  FTurns := TSpinEdit.Create(Self);
  FTurns.Parent := Left1;
  FTurns.SetBounds(ColX + 178, Y, 92, 26);
  FTurns.MinValue := 1;
  FTurns.MaxValue := 12;
  FTurns.Value := EnsureRange(StrToIntDef(Application.GetOptionValue('turns'), 4), 1, 12);
  FTurns.OnChange := @Changed;
  Inc(Y, 29);
  FGap := AddFloat('Gap between turns (mm)', 'gap', 0.02, 20, 0.914, 0.1, 3);
  FClear := AddFloat('Coil above copper (mm)', 'clear', 0.3, 20, 2, 0.5, 2);
  FFreq := AddFloat('Frequency (MHz)', 'freq', 1, 1000, 98, 1, 1);

  { the board }
  ColX := 296;
  Y := 8;
  FStrip := AddFloat('Strip width (mm)', 'strip', 0.3, 10, 2, 0.1, 2);
  FSlot := AddFloat('Gap in the copper (mm)', 'slot', 0.05, 5, 1, 0.1, 2);
  FSize := AddFloat('Board, square (mm)', 'board', 20, 200, 40, 5, 1);
  FThick := AddFloat('Board thickness (mm)', 'thick', 0.2, 3.2, 1.6, 0.1, 2);
  FEps := AddFloat('Relative permittivity', 'eps', 1, 12, 4.4, 0.1, 2);
  FBack := AddCheck('Copper underneath as well', ColX, 260, Application.HasOption('back'),
    @Changed);
  Inc(Y, 29);
  AddLabel('Element order', Y);
  FOrder := TComboBox.Create(Self);
  FOrder.Parent := Left1;
  FOrder.SetBounds(ColX + 178, Y, 92, 26);
  FOrder.Style := csDropDownList;
  for K := 0 to High(OrderValues) do FOrder.Items.Add(IntToStr(OrderValues[K]));
  FOrder.ItemIndex := 1;
  for K := 0 to High(OrderValues) do
    if Application.GetOptionValue('order') = IntToStr(OrderValues[K]) then
      FOrder.ItemIndex := K;
  FOrder.OnChange := @Changed;

  Y := 216;
  FLines := AddCheck('Lines of force', 8, 130, True, @ViewChange);
  FArrows := AddCheck('Arrows', 140, 80, True, @ViewChange);
  FMesh := AddCheck('Coil''s elements', 222, 130, Application.HasOption('mesh'), @ViewChange);
  with TLabel.Create(Self) do begin
    Parent := Left1;
    SetBounds(366, Y + 3, 110, 18);
    Caption := 'Lines round';
  end;
  FAround := TComboBox.Create(Self);
  FAround.Parent := Left1;
  FAround.SetBounds(474, Y - 3, 92, 26);
  FAround.Style := csDropDownList;
  for K := 0 to High(AroundValues) do FAround.Items.Add(IntToStr(AroundValues[K]));
  FAround.ItemIndex := 2;
  FAround.OnChange := @ViewChange;
  Inc(Y, 28);
  AddButton('Reset view', 8, 110, @ResetClick);
  AddButton('Save picture', 124, 120, @SaveClick);
  AddButton('Find the gap for 50 ohm', 296, 270, @Find50Click);

  { the capacitors at the connector }
  Inc(Y, 34);
  with TLabel.Create(Self) do begin
    Parent := Left1;
    SetBounds(8, Y + 4, 100, 18);
    Caption := 'C across (pF)';
  end;
  FCt := TFloatSpinEdit.Create(Self);
  FCt.Parent := Left1;
  FCt.SetBounds(104, Y, 84, 26);
  FCt.DecimalPlaces := 2;
  FCt.MinValue := 0;
  FCt.MaxValue := 2000;
  FCt.Increment := 0.1;
  FCt.Value := StrToFloatDef(Application.GetOptionValue('ct'), 0);
  FCt.Hint := 'Tuning capacitor across the connector';
  FCt.ShowHint := True;
  FCt.OnChange := @CapChange;
  with TLabel.Create(Self) do begin
    Parent := Left1;
    SetBounds(198, Y + 4, 100, 18);
    Caption := 'C in series (pF)';
  end;
  FCs := TFloatSpinEdit.Create(Self);
  FCs.Parent := Left1;
  FCs.SetBounds(306, Y, 84, 26);
  FCs.DecimalPlaces := 3;
  FCs.MinValue := 0;
  FCs.MaxValue := 2000;
  FCs.Increment := 0.05;
  FCs.Value := StrToFloatDef(Application.GetOptionValue('cs'), 0);
  FCs.Hint := 'Capacitor from the source to the connector; 0 = none';
  FCs.ShowHint := True;
  FCs.OnChange := @CapChange;
  FAuto := AddCheck('Match at the frequency', 400, 176,
    not (Application.HasOption('ct') or Application.HasOption('cs')), @AutoChange);

  Inc(Y, 30);
  with TLabel.Create(Self) do begin
    Parent := Left1;
    SetBounds(8, Y + 4, 190, 18);
    Caption := 'Capacitors'' Q (0: lossless)';
  end;
  FCapQ := TFloatSpinEdit.Create(Self);
  FCapQ.Parent := Left1;
  FCapQ.SetBounds(198, Y, 84, 26);
  FCapQ.DecimalPlaces := 0;
  FCapQ.MinValue := 0;
  FCapQ.MaxValue := 100000;
  FCapQ.Increment := 50;
  FCapQ.Value := StrToFloatDef(Application.GetOptionValue('capq'), 500);
  FCapQ.Hint := 'Each capacitor has a series resistance of its reactance / Q';
  FCapQ.ShowHint := True;
  FCapQ.OnChange := @CapQChange;

  FMemo := TMemo.Create(Self);
  FMemo.Parent := Left1;
  FMemo.SetBounds(8, 344, Left1.Width - 16, 600);
  FMemo.AnchorSideRight.Control := Left1;
  FMemo.AnchorSideRight.Side := asrBottom;
  FMemo.AnchorSideBottom.Control := Left1;
  FMemo.AnchorSideBottom.Side := asrBottom;
  FMemo.BorderSpacing.Right := 8;
  FMemo.BorderSpacing.Bottom := 8;
  FMemo.Anchors := [akLeft, akTop, akRight, akBottom];
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssBoth;
  FMemo.WordWrap := False;
  FMemo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  FMemo.Font.Size := 9;

  FPages := TPageControl.Create(Self);
  FPages.Parent := Self;
  FPages.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Board, connector, coil and field';
  FView := TRFBoardView.Create(Self);
  FView.Parent := Tab;
  FView.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Impedance against frequency';
  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := Tab;
  FPlot.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Smith chart, S11';  FSmith := TPaintBox.Create(Self);
  FSmith.Parent := Tab;
  FSmith.Align := alClient;
  FSmith.OnPaint := @SmithPaint;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'S11 against frequency';
  FRL := TVMPlot2D.Create(Self);
  FRL.Parent := Tab;
  FRL.Align := alClient;

  FTimer := TTimer.Create(Self);
  FTimer.Enabled := False;
  FTimer.Interval := 450;
  FTimer.OnTimer := @TimerTick;
  ViewChange(nil);
end;

procedure TForm1.FormDestroy(Sender: TObject);
begin
  FView.SetBoard(nil);
  FBoard.Free;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if FBoard = nil then Solve;
  if Application.HasOption('find50') then Find50Click(nil);
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

function TForm1.Params: TRFBoardParams;
begin
  Result := DefaultBoard;
  Result.Coil.WireDia := FWire.Value;
  Result.Coil.InnerDia := FDia.Value;
  Result.Coil.Turns := FTurns.Value;
  Result.Coil.Pitch := FWire.Value + Max(FGap.Value, MinGapRatio * FWire.Value);
  Result.Coil.Freq := FFreq.Value * 1e6;
  Result.Coil.Order := OrderValues[FOrder.ItemIndex];
  Result.Clearance := FClear.Value;
  Result.StripWidth := FStrip.Value;
  Result.GapWidth := FSlot.Value;
  Result.BoardSize := FSize.Value;
  Result.BoardThick := FThick.Value;
  Result.EpsR := FEps.Value;
  Result.BackCopper := FBack.Checked;
end;

procedure TForm1.Changed(Sender: TObject);
begin
  if FBusy then Exit;
  FHave50 := False;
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
  FView.Around := AroundValues[FAround.ItemIndex];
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
    Dlg.FileName := 'rf_board.png';
    if Dlg.Execute then
      case FPages.ActivePageIndex of
        0: FView.SaveToPNG(Dlg.FileName);
        1: FPlot.SaveToPNG(Dlg.FileName);
        3: FRL.SaveToPNG(Dlg.FileName);
      else
        SaveSmith(Dlg.FileName);
      end;
  finally
    Dlg.Free;
  end;
end;

procedure TForm1.Find50Click(Sender: TObject);
var
  P: TRFBoardParams;
begin
  if FBusy or (FBoard = nil) then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  try
    P := FBoard.Par;
    FGap50 := GapForZ0(P.StripWidth, P.BoardSize, P.BoardThick, P.CopperThick, P.EpsR,
      P.BackCopper, P.PortZ, 4);
    FHave50 := True;
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
  ShowFigures;
end;

procedure TForm1.Solve;
var
  NewBoard: TRFBoard;
begin
  if FBusy then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  try
    try
      NewBoard := TRFBoard.Create(Params);
    except
      on E: Exception do begin
        FMemo.Lines.Text := 'No solution: ' + E.Message;
        Exit;
      end;
    end;
    FView.SetBoard(NewBoard);
    FBoard.Free;
    FBoard := NewBoard;
    FBoard.CapQ := FCapQ.Value;
    if FAuto.Checked then ApplyMatch;
    ShowFigures;
    ShowPlot;
    ShowS11;
    FSmith.Invalidate;
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
end;

{ the two capacitors that match the board at the chosen frequency }
procedure TForm1.ApplyMatch;
var
  Ct, Cs: Double;
  Was: Boolean;
begin
  if FBoard = nil then Exit;
  Was := FBusy;
  FBusy := True;
  try
    if FBoard.MatchAt(FBoard.Par.Coil.Freq, Ct, Cs) then begin
      FCt.Value := Ct * 1e12;
      FCs.Value := Cs * 1e12;
    end;
  finally
    FBusy := Was;
  end;
end;

procedure TForm1.CapChange(Sender: TObject);
begin
  if FBusy or (FBoard = nil) then Exit;
  FBusy := True;
  FAuto.Checked := False;
  FBusy := False;
  ShowFigures;
  ShowS11;
  FSmith.Invalidate;
end;

procedure TForm1.CapQChange(Sender: TObject);
begin
  if FBusy or (FBoard = nil) then Exit;
  FBoard.CapQ := FCapQ.Value;
  if FAuto.Checked then ApplyMatch;
  ShowFigures;
  ShowS11;
  FSmith.Invalidate;
end;

procedure TForm1.AutoChange(Sender: TObject);
begin
  if FBusy or (FBoard = nil) then Exit;
  if FAuto.Checked then ApplyMatch;
  ShowFigures;
  ShowS11;
  FSmith.Invalidate;
end;

{ the width of the band about the chosen frequency in which |S11| is
  below Level with the capacitors as set; 0 if it is not below it there }
function TForm1.Bandwidth(Level: Double): Double;
var
  F, Lo, Hi, Step, Ct, Cs: Double;
begin
  Result := 0;
  F := FBoard.Par.Coil.Freq;
  Ct := FCt.Value * 1e-12;
  Cs := FCs.Value * 1e-12;
  if CxAbs(FBoard.NetGamma(F, Ct, Cs)) >= Level then Exit;
  Step := F * 2e-5;
  Lo := F;
  while (Lo > 0.5 * F) and (CxAbs(FBoard.NetGamma(Lo - Step, Ct, Cs)) < Level) do
    Lo := Lo - Step;
  Hi := F;
  while (Hi < 1.5 * F) and (CxAbs(FBoard.NetGamma(Hi + Step, Ct, Cs)) < Level) do
    Hi := Hi + Step;
  Result := Hi - Lo;
end;

procedure TForm1.ShowFigures;
const
  Band: array[0..2] of Double = (88e6, 98e6, 108e6);
var
  L: TStrings;
  B: TRFBoard;
  C: TRFCoil;
  P: TRFBoardParams;
  K: Integer;
  F, W, Lam, Deg, Loss, Rp, XL, Ct, ShB, ShT, ShS: Double;
  Z, Gm: TCx;
begin
  B := FBoard;
  C := B.Coil;
  P := B.Par;
  F := P.Coil.Freq;
  W := 2 * Pi * F;
  L := FMemo.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    L.Add('BOARD AND MOUNTING');
    L.Add(Format('  board %.0f x %.0f x %.2f mm, permittivity %.2f, loss tangent %.3f',
      [P.BoardSize, P.BoardSize, P.BoardThick, P.EpsR, P.TanDelta]));
    if P.BackCopper then
      L.Add(Format('  copper %.0f um on both sides', [P.CopperThick * 1e3]))
    else
      L.Add(Format('  copper %.0f um on the top only', [P.CopperThick * 1e3]));
    L.Add(Format('  strip %.2f mm wide, a %.2f mm gap in the copper either side, %.1f mm',
      [P.StripWidth, P.GapWidth, B.StripLen]));
    L.Add('    long from the SMA on the edge to the coil''s first leg');
    L.Add(Format('  coil: %d turns of %.3f mm wire%s, inner diameter %.2f mm, pitch %.3f mm',
      [P.Coil.Turns, P.Coil.WireDia, GaugeName(P.Coil.WireDia), P.Coil.InnerDia,
       P.Coil.Pitch]));
    L.Add(Format('    axis %.2f mm above the copper (wire %.2f mm clear), legs %.2f mm,',
      [B.AxisHeight, P.Clearance, B.LegLen]));
    L.Add(Format('    %.2f mm apart; the second leg soldered to the ground copper', [B.LegSep]));
    L.Add('');
    L.Add(Format('THE COIL ON THE BOARD, AT %.1f MHz', [F * 1e-6]));
    L.Add(Format('  Inductance        %8.2f nH', [B.LTotal * 1e9]));
    L.Add(Format('      coil in free space      %7.2f', [C.L * 1e9]));
    L.Add(Format('      its image in the copper %7.2f', [B.MImage * 1e9]));
    L.Add(Format('      the two legs            %7.2f', [B.LLegs * 1e9]));
    L.Add(Format('  Reactance         %8.2f ohm', [W * B.LTotal]));
    L.Add(Format('  Resistance        %8.1f mOhm', [B.RTotal * 1e3]));
    L.Add(Format('      coil %.1f, current induced in the ground copper %.2f, legs %.1f',
      [C.Rac * 1e3, B.RPlane * 1e3, B.RLegs * 1e3]));
    L.Add(Format('  Q                 %8.0f      (unloaded; free coil %.0f)', [B.Q, C.Q]));
    L.Add(Format('  Self-capacitance  %8.3f pF   (free coil, one end earthed, %.3f)',
      [B.CSelf * 1e12, B.CSelfFree * 1e12]));
    L.Add(Format('  Self-resonance    %8.2f GHz  (coil and legs alone)', [B.Fsrf * 1e-9]));
    L.Add('');
    L.Add('THE STRIP AS A LINE');
    L.Add(Format('  Characteristic impedance %.1f ohm, effective permittivity %.2f',
      [B.Line.Z0, B.Line.EpsEff]));
    Lam := 299792458.0 / F / Sqrt(B.Line.EpsEff);
    Deg := 360 * B.StripLen * 1e-3 / Lam;
    Loss := 8.686 * 0.5 * (B.Line.RPerM / B.Line.Z0 + B.Line.GPerM * B.Line.Z0);
    L.Add(Format('  %.1f pF/m, %.0f nH/m, %.2f ohm/m, loss %.3f dB/m', [B.Line.C * 1e12,
      B.Line.LPerM * 1e9, B.Line.RPerM, Loss]));
    L.Add(Format('  this strip: %.2f pF and %.2f nH; %.1f degrees long (wavelength %.2f m)',
      [B.CLine * 1e12, B.LLine * 1e9, Deg, Lam]));
    if Abs(B.Line.Z0 - P.PortZ) > 0.05 * P.PortZ then
      L.Add(Format('  It is not a %.0f ohm line. So short, that only adds its', [P.PortZ]))
    else
      L.Add(Format('  It is close to a %.0f ohm line; so short, it adds its', [P.PortZ]));
    L.Add('  capacitance and inductance to the coil''s.');
    if FHave50 then begin
      if FGap50 > 0 then
        L.Add(Format('  A gap of %.3f mm would make this strip %.0f ohm.', [FGap50, P.PortZ]))
      else
        L.Add(Format('  No gap from 0.03 to 3 mm makes this strip %.0f ohm.', [P.PortZ]));
    end;
    L.Add('');
    L.Add(Format('AT THE SMA CONNECTOR (%.0f ohm)', [P.PortZ]));
    L.Add('    MHz       R        X      L eq.     Q    |S11|   return   phase   C to');
    L.Add('             ohm      ohm      nH                    loss dB    deg   tune pF');
    for K := 0 to 2 do begin
      Z := B.PortZ(Band[K]);
      Gm := B.Reflection(Band[K]);
      L.Add(Format('  %5.0f  %7.4f  %7.2f  %7.2f  %6.0f  %6.4f  %7.3f  %6.1f  %7.1f',
        [Band[K] * 1e-6, Z.Re, Z.Im, Z.Im / (2 * Pi * Band[K]) * 1e9, Z.Im / Z.Re,
         CxAbs(Gm), -20 * Log10(CxAbs(Gm)), RadToDeg(ArcTan2(Gm.Im, Gm.Re)),
         B.TuneCap(Band[K]) * 1e12]));
    end;
    Z := B.PortZ(F);
    XL := Z.Im;
    Rp := (Sqr(Z.Re) + Sqr(Z.Im)) / Z.Re;
    Ct := B.TuneCap(F);
    L.Add('  The connector sees an inductor: nearly all of the power sent to it');
    L.Add('  comes back. "C to tune" across the connector resonates it there.');
    L.Add(Format('  Tuned at %.1f MHz (%.1f pF): %.2f kohm unloaded; with %.0f ohm across it',
      [F * 1e-6, Ct * 1e12, Rp * 1e-3, P.PortZ]));
    L.Add(Format('  the Q is %.1f and the bandwidth %.0f MHz.',
      [Rp * P.PortZ / (Rp + P.PortZ) / XL, F * 1e-6 / (Rp * P.PortZ / (Rp + P.PortZ) / XL)]));
    if B.FRes > 0 then
      L.Add(Format('  First resonance of coil, legs and strip together: %.0f MHz', [B.FRes * 1e-6]));
    L.Add('');
    L.Add('WITH THE CAPACITORS AT THE CONNECTOR');
    L.Add(Format('  %.2f pF across the connector (tuning)', [FCt.Value]));
    if FCs.Value > 0 then
      L.Add(Format('  %.3f pF in series from the source (matching)', [FCs.Value]))
    else
      L.Add('  no capacitor in series');
    Gm := B.NetGamma(F, FCt.Value * 1e-12, FCs.Value * 1e-12);
    if B.CapQ > 0 then
      L.Add(Format('  both of Q %.0f (series resistance %.0f and %.0f mOhm at %.1f MHz)',
        [B.CapQ, 1e3 / (W * Max(FCt.Value, 1e-6) * 1e-12 * B.CapQ),
         1e3 / (W * Max(FCs.Value, 1e-6) * 1e-12 * B.CapQ), F * 1e-6]))
    else
      L.Add('  both lossless');
    L.Add(Format('  at %.1f MHz: |S11| %.4f, return loss %.1f dB, %.2f %% of the power taken',
      [F * 1e-6, CxAbs(Gm), -20 * Log10(Max(CxAbs(Gm), 1e-9)), 100 * (1 - Sqr(CxAbs(Gm)))]));
    B.PowerShares(F, FCt.Value * 1e-12, FCs.Value * 1e-12, ShB, ShT, ShS);
    L.Add(Format('    of that: %.1f %% in the coil, legs and strip, %.1f %% in the capacitor',
      [100 * ShB, 100 * ShT]));
    L.Add(Format('    across, %.1f %% in the series capacitor', [100 * ShS]));
    if Bandwidth(0.31623) > 0 then begin
      L.Add(Format('  |S11| below -10 dB over %.0f kHz, below -3 dB over %.0f kHz',
        [Bandwidth(0.31623) * 1e-3, Bandwidth(0.70795) * 1e-3]));
      L.Add(Format('  loaded Q about %.0f; unloaded, the coil on its board %.0f, and',
        [F / Max(Bandwidth(0.70711), 1), Z.Im / Z.Re]));
      if B.CapQ > 0 then
        L.Add(Format('    with the capacitors'' loss %.0f', [1 / (Z.Re / Z.Im + 1 / B.CapQ)]))
      else
        L.Add('    the same with lossless capacitors');
    end;
    Gm := B.NetGamma(F, Ct, 0);
    L.Add(Format('  A capacitor across the connector alone (%.1f pF) tunes it but leaves',
      [Ct * 1e12]));
    L.Add(Format('  %.2f kohm there: |S11| %.4f, return loss %.2f dB. The small series',
      [B.Par.PortZ * (1 + CxAbs(Gm)) / (1 - CxAbs(Gm)) * 1e-3, CxAbs(Gm),
       -20 * Log10(CxAbs(Gm))]));
    L.Add('  capacitor is what brings that down to the source''s impedance.');
    L.Add('');
    L.Add('FINITE ELEMENTS (TFace_QnV1)');
    L.Add(Format('  coil: %d elements of order %d, %d unknowns, %d solves, %.0f ms',
      [C.NElem, C.Order, C.Unknowns, 2 * P.Coil.Turns, C.MeshMs + C.SolveMs]));
    L.Add(Format('  strip''s section: %d elements, %d unknowns, 5 solves, %.0f ms',
      [B.Line.Elements, B.Line.Unknowns, B.Line.SolveMs]));
    L.Add(Format('  images in the copper from the coil''s fields: %.0f ms', [B.ImageMs]));
    L.Add('');
    L.Add('NOT IN THE MODEL: the connector''s own length and its pin''s');
    L.Add('capacitance, the strip''s open end, the cut in the copper under the');
    L.Add('first leg, the change the copper makes to the current in the turns,');
    L.Add('radiation.');
  finally
    L.EndUpdate;
  end;
  FMemo.SelStart := 0;
end;

{ |Z| at the connector, and of the coil alone, against frequency }
procedure TForm1.ShowPlot;
const
  NPts = 600;
  Ticks: array[0..7] of Double = (10, 30, 100, 300, 1000, 3000, 88, 108);
var
  I: Integer;
  XV, Y1, Y2: TVMobj;
  F, LF: Double;
  Pos: array[0..5] of Double;
  Lab: array[0..5] of string;
begin
  FPlot.ClearSeries;
  FPlot.Title := 'Impedance against frequency';
  FPlot.XAxisTitle := 'frequency (MHz, logarithmic)';
  FPlot.YAxisTitle := 'log10 |Z| (ohm)';
  XV := TVMobj.Create(1, NPts);
  Y1 := TVMobj.Create(1, NPts);
  Y2 := TVMobj.Create(1, NPts);
  for I := 0 to NPts - 1 do begin
    LF := 1 + (Log10(4000) - 1) * I / (NPts - 1);
    F := Power(10, LF) * 1e6;
    XV[0, I] := LF;
    Y1[0, I] := Log10(CxAbs(FBoard.PortZ(F)));
    Y2[0, I] := Log10(CxAbs(FBoard.CoilZ(F)));
  end;
  FPlot.SetData(XV, [Y1, Y2]);
  FPlot.SetSeriesStyle(0, $002828C8, 2, plsSolid, 'at the SMA connector');
  FPlot.SetSeriesStyle(1, $00C85028, 2, plsDash, 'coil and legs alone');
  for I := 0 to 5 do begin
    Pos[I] := Log10(Ticks[I]);
    Lab[I] := Format('%.0f', [Ticks[I]]);
  end;
  FPlot.SetXTickLabels(Pos, Lab);
  FPlot.ClearXBands;
  FPlot.AddXBand(Log10(88), Log10(108), $0060C060, 'FM');
end;

{ |S11| in decibels from 50 to 150 MHz: the board as it is, with the
  capacitor across the connector only, and with both capacitors }
procedure TForm1.ShowS11;
const
  NPts = 4000;
var
  I: Integer;
  XV, Y0, Y1, Y2: TVMobj;
  F, Ct, Cs: Double;

  function dB(const G: TCx): Double;
  begin
    Result := Max(20 * Log10(Max(CxAbs(G), 1e-9)), -60);
  end;

begin
  if FBoard = nil then Exit;
  Ct := FCt.Value * 1e-12;
  Cs := FCs.Value * 1e-12;
  FRL.ClearSeries;
  FRL.Title := Format('S11 at the source: %.2f pF across the connector, %.3f pF in series',
    [FCt.Value, FCs.Value]);
  FRL.XAxisTitle := 'frequency (MHz)';
  FRL.YAxisTitle := '|S11| (dB)';
  XV := TVMobj.Create(1, NPts);
  Y0 := TVMobj.Create(1, NPts);
  Y1 := TVMobj.Create(1, NPts);
  Y2 := TVMobj.Create(1, NPts);
  for I := 0 to NPts - 1 do begin
    F := 50e6 + 100e6 * I / (NPts - 1);
    XV[0, I] := F * 1e-6;
    Y0[0, I] := dB(FBoard.NetGamma(F, 0, 0));
    Y1[0, I] := dB(FBoard.NetGamma(F, Ct, 0));
    Y2[0, I] := dB(FBoard.NetGamma(F, Ct, Cs));
  end;
  FRL.SetData(XV, [Y0, Y1, Y2]);
  FRL.SetSeriesStyle(0, $002828C8, 2, plsSolid, 'the board as it is');
  FRL.SetSeriesStyle(1, $00C85028, 2, plsDash, 'capacitor across the connector only');
  FRL.SetSeriesStyle(2, $00289628, 2, plsSolid, 'with the series capacitor as well');
  FRL.LegendCorner := lcBottomRight;
  FRL.ClearXBands;
  FRL.AddXBand(88, 108, $0060C060, 'FM');
end;

procedure TForm1.SmithPaint(Sender: TObject);
begin
  DrawSmith(FSmith.Canvas, FSmith.Width, FSmith.Height);
end;

function TForm1.SaveSmith(const FileName: string): Boolean;
var
  Bmp: TBitmap;
  Png: TPortableNetworkGraphic;
begin
  Result := False;
  if FBoard = nil then Exit;
  Bmp := TBitmap.Create;
  Png := TPortableNetworkGraphic.Create;
  try
    Bmp.SetSize(Max(FSmith.Width, 900), Max(FSmith.Height, 800));
    DrawSmith(Bmp.Canvas, Bmp.Width, Bmp.Height);
    Png.Assign(Bmp);
    Png.SaveToFile(FileName);
    Result := True;
  finally
    Png.Free;
    Bmp.Free;
  end;
end;

{ the reflection coefficient at the connector from 50 to 150 MHz on a
  Smith chart: as the board is, and with the capacitor across the
  connector that tunes it at the chosen frequency }
procedure TForm1.DrawSmith(Cv: TCanvas; W, H: Integer);
const
  F0 = 50e6;
  F1 = 150e6;
  NPts = 4000;
  GridV: array[0..4] of Double = (0.2, 0.5, 1, 2, 5);
  Marks: array[0..4] of Double = (50e6, 88e6, 98e6, 108e6, 150e6);
  ColGrid = $00C8C8C8;
  ColBare = $002828C8;
  ColTuned = $00C85028;
  ColMatch = $00289628;
var
  CX0, CY0, Rad, I, K, S, TY: Integer;
  Z0, Ct, Cs, F, T, RV, XV: Double;
  G: TCx;
  P, Q: TPoint;
  Txt: string;

  function Pt(const A: TCx): TPoint;
  begin
    Result.X := CX0 + Round(Rad * A.Re);
    Result.Y := CY0 - Round(Rad * A.Im);
  end;

  { reflection coefficient of the normalised impedance r + jx }
  function GammaOf(R1, X1: Double): TCx;
  var
    Dn: Double;
  begin
    Dn := Sqr(R1 + 1) + Sqr(X1);
    Result.Re := ((R1 - 1) * (R1 + 1) + Sqr(X1)) / Dn;
    Result.Im := 2 * X1 / Dn;
  end;

  procedure Trace(C1, C2: Double; Col: TColor; Dashed: Boolean);
  var
    J: Integer;
    A, B: TPoint;
  begin
    Cv.Pen.Color := Col;
    Cv.Pen.Width := 3;
    if Dashed then Cv.Pen.Style := psDash else Cv.Pen.Style := psSolid;
    if Dashed then Cv.Pen.Width := 2;
    A := Pt(FBoard.NetGamma(F0, C1, C2));
    for J := 1 to NPts do begin
      B := Pt(FBoard.NetGamma(F0 + (F1 - F0) * J / NPts, C1, C2));
      Cv.Line(A, B);
      A := B;
    end;
    Cv.Pen.Style := psSolid;
  end;

  procedure Mark(Fq, C1, C2: Double; Col: TColor; Outside: Boolean);
  var
    A: TPoint;
    Gm: TCx;
    M, OX, OY: Double;
    Sx: string;
  begin
    Gm := FBoard.NetGamma(Fq, C1, C2);
    A := Pt(Gm);
    Cv.Pen.Color := clBlack;
    Cv.Pen.Width := 1;
    Cv.Brush.Color := Col;
    Cv.Brush.Style := bsSolid;
    Cv.Ellipse(A.X - 5, A.Y - 5, A.X + 6, A.Y + 6);
    Cv.Brush.Style := bsClear;
    Cv.Font.Color := Col;
    Sx := Format('%.0f MHz', [Fq * 1e-6]);
    M := Max(CxAbs(Gm), 1e-6);
    if Outside then begin
      OX := Gm.Re / M;
      OY := Gm.Im / M;
    end
    else begin
      OX := -Gm.Re / M;
      OY := -Gm.Im / M;
      if CxAbs(Gm) < 0.3 then begin
        OX := 0.7;
        OY := 0.7;
      end;
    end;
    Cv.TextOut(A.X + Round(34 * OX) - Cv.TextWidth(Sx) div 2,
      A.Y - Round(22 * OY) - Cv.TextHeight(Sx) div 2, Sx);
  end;

begin
  Cv.Brush.Color := clWhite;
  Cv.Brush.Style := bsSolid;
  Cv.FillRect(0, 0, W, H);
  if FBoard = nil then Exit;
  Z0 := FBoard.Par.PortZ;
  Rad := Max(50, Min(W - 470, H - 130) div 2);
  CX0 := 70 + Rad;
  CY0 := 70 + Rad;
  Cv.Font.Name := 'Sans';
  Cv.Font.Size := 9;
  Cv.Font.Color := $00808080;
  Cv.Brush.Style := bsClear;

  { circles of constant resistance and arcs of constant reactance }
  Cv.Pen.Color := ColGrid;
  Cv.Pen.Width := 1;
  Cv.Pen.Style := psSolid;
  for K := 0 to High(GridV) do begin
    RV := GridV[K];
    Cv.Ellipse(CX0 + Round(Rad * (RV / (1 + RV) - 1 / (1 + RV))),
      CY0 - Round(Rad / (1 + RV)), CX0 + Round(Rad * 1.0) + 1,
      CY0 + Round(Rad / (1 + RV)) + 1);
    Txt := FormatFloat('0.##', RV);
    Cv.TextOut(CX0 + Round(Rad * (RV - 1) / (RV + 1)) + 3, CY0 + 2, Txt);
    for S := 0 to 1 do begin
      XV := (1 - 2 * S) * GridV[K];
      P := Pt(GammaOf(0, XV));
      for I := 1 to 200 do begin
        T := Power(10, -3 + 5 * I / 200);
        Q := Pt(GammaOf(T, XV));
        Cv.Line(P, Q);
        P := Q;
      end;
      G := GammaOf(0, XV);
      if S = 0 then Txt := '+j' + FormatFloat('0.##', GridV[K])
      else Txt := '-j' + FormatFloat('0.##', GridV[K]);
      Cv.TextOut(CX0 + Round((Rad + 20) * G.Re) - Cv.TextWidth(Txt) div 2,
        CY0 - Round((Rad + 14) * G.Im) - Cv.TextHeight(Txt) div 2, Txt);
    end;
  end;
  Cv.Line(CX0 - Rad, CY0, CX0 + Rad, CY0);
  Cv.TextOut(CX0 - Rad - 14, CY0 + 2, '0');
  Cv.Pen.Color := $00606060;
  Cv.Pen.Width := 2;
  Cv.Ellipse(CX0 - Rad, CY0 - Rad, CX0 + Rad + 1, CY0 + Rad + 1);

  { the traces }
  Ct := FCt.Value * 1e-12;
  Cs := FCs.Value * 1e-12;
  Trace(Ct, 0, ColTuned, True);
  if Cs > 0 then Trace(Ct, Cs, ColMatch, False);
  Trace(0, 0, ColBare, False);
  Cv.Font.Size := 9;
  Cv.Font.Style := [fsBold];
  for K := 0 to High(Marks) do Mark(Marks[K], 0, 0, ColBare, True);
  Mark(FBoard.Par.Coil.Freq, Ct, 0, ColTuned, False);
  if Cs > 0 then Mark(FBoard.Par.Coil.Freq, Ct, Cs, ColMatch, False);

  { title and figures }
  Cv.Font.Color := clBlack;
  Cv.Font.Size := 12;
  Cv.TextOut(CX0 - Cv.TextWidth('S11 at the SMA connector, 50 to 150 MHz') div 2, 14,
    'S11 at the SMA connector, 50 to 150 MHz');
  Cv.Font.Size := 9;
  Cv.Font.Style := [];
  TY := 70;
  I := CX0 + Rad + 60;
  Cv.Pen.Color := ColBare;
  Cv.Pen.Width := 3;
  Cv.Line(I, TY + 8, I + 40, TY + 8);
  Cv.TextOut(I + 48, TY, 'the board as it is');
  Inc(TY, 22);
  Cv.Pen.Color := ColTuned;
  Cv.Pen.Width := 2;
  Cv.Pen.Style := psDash;
  Cv.Line(I, TY + 8, I + 40, TY + 8);
  Cv.Pen.Style := psSolid;
  Cv.TextOut(I + 48, TY, Format('with %.2f pF across the connector', [Ct * 1e12]));
  Inc(TY, 22);
  if Cs > 0 then begin
    Cv.Pen.Color := ColMatch;
    Cv.Pen.Width := 3;
    Cv.Line(I, TY + 8, I + 40, TY + 8);
    Cv.TextOut(I + 48, TY, Format('and %.3f pF in series from the source', [Cs * 1e12]));
    Inc(TY, 18);
    G := FBoard.NetGamma(FBoard.Par.Coil.Freq, Ct, Cs);
    Cv.TextOut(I + 48, TY, Format('at %.1f MHz: |S11| %.4f, %.1f dB', [FBoard.Par.Coil.Freq * 1e-6,
      CxAbs(G), 20 * Log10(Max(CxAbs(G), 1e-9))]));
    Inc(TY, 18);
    Cv.TextOut(I + 48, TY, Format('below -10 dB over %.0f kHz', [Bandwidth(0.31623) * 1e-3]));
    Inc(TY, 22);
  end;
  Inc(TY, 12);
  Cv.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  Cv.TextOut(I, TY, Format('reference %.0f ohm, the board as it is:', [Z0]));
  Inc(TY, 20);
  Cv.TextOut(I, TY, '  MHz    R       X     |S11|   angle');
  Inc(TY, 18);
  for K := 0 to 10 do begin
    F := F0 + (F1 - F0) * K / 10;
    G := FBoard.NetGamma(F, 0, 0);
    Cv.TextOut(I, TY, Format('%5.0f  %5.3f  %6.2f  %6.4f  %6.1f', [F * 1e-6,
      FBoard.PortZ(F).Re, FBoard.PortZ(F).Im, CxAbs(G), RadToDeg(ArcTan2(G.Im, G.Re))]));
    Inc(TY, 17);
  end;
  Inc(TY, 12);
  Cv.Font.Name := 'Sans';
  Cv.TextOut(I, TY, 'As it is, an inductor with little loss: the');
  Inc(TY, 17);
  Cv.TextOut(I, TY, 'trace runs just inside the rim. Matched, it follows');
  Inc(TY, 17);
  Cv.TextOut(I, TY, 'the 50 ohm resistance circle through the centre.');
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
  FView.SetView(0, 89, 0.8);
  Report(FView.SaveToPNG(Prefix + '_top.png'), Prefix + '_top.png');
  FView.SetView(0, 4, 0.45);
  Report(FView.SaveToPNG(Prefix + '_side.png'), Prefix + '_side.png');
  FView.SetView(-52, 22, 0.36);
  Report(FView.SaveToPNG(Prefix + '_close.png'), Prefix + '_close.png');
  FView.ResetView;
  FPages.ActivePageIndex := 1;
  Application.ProcessMessages;
  Report(FPlot.SaveToPNG(Prefix + '_impedance.png'), Prefix + '_impedance.png');
  Report(SaveSmith(Prefix + '_smith.png'), Prefix + '_smith.png');
  FPages.ActivePageIndex := 3;
  Application.ProcessMessages;
  Report(FRL.SaveToPNG(Prefix + '_s11.png'), Prefix + '_s11.png');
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
