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

unit umrimain;

{*******************************************************************************

     The stray field of a 3 T whole-body MRI magnet (bore 0.6 m, length
     1.5 m) and the zone round it where the field exceeds a safety
     level. The field is solved by spectral finite elements in
     umrimodel.pas (its header has the method) and drawn in three
     dimensions by umriview.pas.

     Three magnets (umrimodel.pas): a plain solenoid, the same with a
     shield winding, and a multi-coil actively shielded magnet.

     Left: the choices and the figures. Right, two tabs: the picture,
     and the field strength against distance from the centre along the
     axis and across it, with the exact field as markers.

     Every control is made in code. Command line: --magnet=<0..2>
     (solenoid, solenoid with shield winding, multi-coil; --shield is 1),
     --thick=<0..2> (winding 25, 50, 100 mm), --order=<0..3> (4, 6, 8,
     10), --level=<0|1> (0.5, 0.9 mT), --depth=<m>, --nofloor, --nocut,
     --snapshot=<prefix> (saves <prefix>_3d.png, _above.png, _side.png, _magnet.png
     _distance.png and _window.bmp, prints the figures and exits).

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls,
  ExtCtrls, ComCtrls, Spin, newVM, uVMPlot2D, umrimodel, umriview;

type

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FModel: TMRIMagnet;
    FView: TMRIView;
    FPlot: TVMPlot2D;
    FPages: TPageControl;
    FMemo: TMemo;
    FLegend: TPaintBox;
    FFloor, FCut, FSection, FLines, FFigure, FSurf: TCheckBox;
    FKind, FThick, FOrder, FLevel: TComboBox;
    FDepth: TFloatSpinEdit;
    FBusy: Boolean;
    function LevelValue: Double;
    procedure Solve(Sender: TObject);
    procedure LevelChange(Sender: TObject);
    procedure ViewChange(Sender: TObject);
    procedure ResetClick(Sender: TObject);
    procedure SaveClick(Sender: TObject);
    procedure LegendPaint(Sender: TObject);
    procedure ShowFigures;
    procedure ShowPlot;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  ThickValues: array[0..2] of Double = (0.025, 0.05, 0.1);
  OrderValues: array[0..3] of Integer = (4, 6, 8, 10);
  LevelValues: array[0..1] of Double = (0.5e-3, 0.9e-3);
  BoreDiameter = 0.6;
  MagnetLength = 1.5;
  CentreField = 3.0;
  ShieldRatio = 2.0;

{ TForm1 }

procedure TForm1.FormCreate(Sender: TObject);
var
  Left1: TPanel;
  Y, K0: Integer;
  Tab: TTabSheet;
  Btn: TButton;

  function AddLabel(const S: string; AY: Integer): TLabel;
  begin
    Result := TLabel.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(8, AY + 4, 130, 18);
    Result.Caption := S;
  end;

  function AddCombo(const S: string; const Items: array of string;
    Index: Integer; Handler: TNotifyEvent): TComboBox;
  var
    K: Integer;
  begin
    AddLabel(S, Y);
    Result := TComboBox.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(140, Y, 200, 26);
    Result.Style := csDropDownList;
    for K := 0 to High(Items) do Result.Items.Add(Items[K]);
    Result.ItemIndex := Index;
    Result.OnChange := Handler;
    Inc(Y, 30);
  end;

  function AddCheck(const S: string; AX: Integer; Checked1: Boolean;
    Handler: TNotifyEvent): TCheckBox;
  begin
    Result := TCheckBox.Create(Self);
    Result.Parent := Left1;
    Result.SetBounds(AX, Y, 170, 22);
    Result.Caption := S;
    Result.Checked := Checked1;
    Result.OnChange := Handler;
  end;

  function Opt(const S: string; Default: Integer; Hi: Integer): Integer;
  begin
    Result := EnsureRange(StrToIntDef(Application.GetOptionValue(S), Default), 0, Hi);
  end;

begin
  Left1 := TPanel.Create(Self);
  Left1.Parent := Self;
  Left1.Align := alLeft;
  Left1.Width := 600;
  Left1.BevelOuter := bvNone;

  Y := 8;
  K0 := Opt('magnet', 0, 2);
  if Application.HasOption('shield') then K0 := 1;
  FKind := AddCombo('Magnet', ['Solenoid, unshielded', 'Solenoid with shield winding',
    'Multi-coil, actively shielded'], K0, @Solve);
  FKind.Width := 300;
  FThick := AddCombo('Winding thickness', ['25 mm', '50 mm', '100 mm'],
    Opt('thick', 1, 2), @Solve);
  FOrder := AddCombo('Element order', ['4', '6', '8', '10'], Opt('order', 2, 3), @Solve);
  FLevel := AddCombo('Safety level', ['0.5 mT (5 gauss)', '0.9 mT (9 gauss)'],
    Opt('level', 0, 1), @LevelChange);

  AddLabel('Floor below axis (m)', Y);
  FDepth := TFloatSpinEdit.Create(Self);
  FDepth.Parent := Left1;
  FDepth.SetBounds(140, Y, 80, 26);
  FDepth.MinValue := 0.5;
  FDepth.MaxValue := 5;
  FDepth.Increment := 0.1;
  FDepth.DecimalPlaces := 1;
  FDepth.Value := StrToFloatDef(Application.GetOptionValue('depth'), 1.0);
  FDepth.OnChange := @ViewChange;
  Inc(Y, 32);

  FFloor := AddCheck('Floor', 8, not Application.HasOption('nofloor'), @ViewChange);
  FCut := AddCheck('Cut away a quarter', 180, not Application.HasOption('nocut'), @ViewChange);
  Inc(Y, 24);
  FSurf := AddCheck('Field surfaces', 8, True, @ViewChange);
  FSection := AddCheck('Field on the cut faces', 180, True, @ViewChange);
  Inc(Y, 24);
  FLines := AddCheck('Lines of force', 8, True, @ViewChange);
  FFigure := AddCheck('Figure (1.8 m)', 180, True, @ViewChange);
  Inc(Y, 30);

  Btn := TButton.Create(Self);
  Btn.Parent := Left1;
  Btn.SetBounds(8, Y, 110, 28);
  Btn.Caption := 'Reset view';
  Btn.OnClick := @ResetClick;
  Btn := TButton.Create(Self);
  Btn.Parent := Left1;
  Btn.SetBounds(126, Y, 130, 28);
  Btn.Caption := 'Save picture...';
  Btn.OnClick := @SaveClick;
  Inc(Y, 36);

  FLegend := TPaintBox.Create(Self);
  FLegend.Parent := Left1;
  FLegend.SetBounds(8, Y, 584, 62);
  FLegend.OnPaint := @LegendPaint;
  Inc(Y, 66);

  FMemo := TMemo.Create(Self);
  FMemo.Parent := Left1;
  FMemo.SetBounds(8, Y, 584, 100);
  FMemo.Anchors := [akLeft, akTop, akRight, akBottom];
  FMemo.Height := Left1.ClientHeight - Y - 8;
  FMemo.ScrollBars := ssAutoBoth;
  FMemo.WordWrap := False;
  FMemo.ReadOnly := True;
  FMemo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  FMemo.Font.Size := 8;

  FPages := TPageControl.Create(Self);
  FPages.Parent := Self;
  FPages.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Magnet and field in 3-D';
  FView := TMRIView.Create(Self);
  FView.Parent := Tab;
  FView.Align := alClient;
  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Field against distance';
  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := Tab;
  FPlot.Align := alClient;
  FPages.ActivePageIndex := 0;

  Solve(nil);
end;

procedure TForm1.FormDestroy(Sender: TObject);
begin
  FView.SetModel(nil, 0.5e-3);
  FModel.Free;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

function TForm1.LevelValue: Double;
begin
  Result := LevelValues[FLevel.ItemIndex];
end;

procedure TForm1.Solve(Sender: TObject);
var
  Old: TMRIMagnet;
begin
  if FBusy then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  try
    Old := FModel;
    FThick.Enabled := FKind.ItemIndex < 2;
    if FKind.ItemIndex = 2 then
      FModel := TMRIMagnet.MultiCoil(CentreField, OrderValues[FOrder.ItemIndex])
    else
      FModel := TMRIMagnet.Solenoid(BoreDiameter, MagnetLength,
        ThickValues[FThick.ItemIndex], CentreField, FKind.ItemIndex = 1,
        ShieldRatio, OrderValues[FOrder.ItemIndex]);
    ViewChange(nil);
    FView.SetModel(FModel, LevelValue);
    Old.Free;
    ShowFigures;
    ShowPlot;
    FLegend.Invalidate;
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
end;

procedure TForm1.LevelChange(Sender: TObject);
begin
  if FModel = nil then Exit;
  FView.SetModel(FModel, LevelValue);
  ShowFigures;
  ShowPlot;
  FLegend.Invalidate;
end;

procedure TForm1.ViewChange(Sender: TObject);
begin
  if FView = nil then Exit;
  FView.FloorDepth := FDepth.Value;
  FView.ShowFloor := FFloor.Checked;
  FView.CutAway := FCut.Checked;
  FView.ShowSection := FSection.Checked;
  FView.ShowLines := FLines.Checked;
  FView.ShowFigure := FFigure.Checked;
  FView.ShowSurfaces := FSurf.Checked;
  if (Sender <> nil) and (FModel <> nil) then ShowFigures;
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
    Dlg.Filter := 'PNG picture|*.png';
    Dlg.DefaultExt := 'png';
    Dlg.FileName := 'mri_magnet.png';
    if Dlg.Execute then begin
      FPages.ActivePageIndex := 0;
      Application.ProcessMessages;
      if not FView.SaveToPNG(Dlg.FileName) then
        ShowMessage('Could not save ' + Dlg.FileName);
    end;
  finally
    Dlg.Free;
  end;
end;

{ the colours' key: field strength on a logarithmic scale }
procedure TForm1.LegendPaint(Sender: TObject);
const
  Marks: array[0..5] of Double = (0.1e-3, 0.5e-3, 3e-3, 30e-3, 300e-3, 3.0);
  Names: array[0..5] of string = ('0.1 mT', '0.5', '3', '30', '300 mT', '3 T');
  LoB = 0.05e-3;
  HiB = 3.0;
var
  C: TCanvas;
  X, W, K, XM: Integer;
  B: Double;
  CR, CG, CB: Single;
  S: string;
begin
  C := FLegend.Canvas;
  W := FLegend.Width - 20;
  C.Font.Size := 8;
  C.Brush.Style := bsClear;
  C.TextOut(0, 0, 'Field strength (floor and cut faces); red line: safety level');
  for X := 0 to W - 1 do begin
    B := LoB * Power(HiB / LoB, X / (W - 1));
    FieldColour(B, LevelValue, CR, CG, CB);
    C.Pen.Color := RGBToColor(Round(255 * CR), Round(255 * CG), Round(255 * CB));
    C.Line(10 + X, 18, 10 + X, 40);
  end;
  C.Pen.Color := clBlack;
  for K := 0 to High(Marks) do begin
    XM := 10 + Round((W - 1) * Ln(Marks[K] / LoB) / Ln(HiB / LoB));
    C.Line(XM, 36, XM, 44);
    S := Names[K];
    C.TextOut(EnsureRange(XM - C.TextWidth(S) div 2, 0, FLegend.Width - C.TextWidth(S)), 45, S);
  end;
  XM := 10 + Round((W - 1) * Ln(LevelValue / LoB) / Ln(HiB / LoB));
  C.Pen.Color := RGBToColor(190, 12, 12);
  C.Pen.Width := 2;
  C.Line(XM, 16, XM, 42);
  C.Pen.Width := 1;
end;

procedure TForm1.ShowFigures;
const
  PR: array[0..5] of Double = (0.15, 0, 1.6, 0, 3.0, 4.0);
  PZ: array[0..5] of Double = (0.2, 1.5, 0, 4.0, 0, 4.0);
  Levels: array[0..4] of Double = (0.5e-3, 0.9e-3, 3e-3, 30e-3, 200e-3);
var
  L: TStrings;
  W, I: Integer;
  BR, BZ, ER, EZ, Worst, DA, DR, D45, EA, ERd, Lev, Dp, HalfLen, RC: Double;
  S: string;

  { a reach of 0 means the level is not met there }
  function Dist(V: Double): string;
  begin
    if V <= 0 then Result := '-' else Result := Format('%.2f', [V]);
  end;

begin
  L := FMemo.Lines;
  L.BeginUpdate;
  try
    L.Clear;
    HalfLen := FModel.CryoHalfLen;
    Lev := LevelValue;
    Dp := FDepth.Value;
    L.Add('MAGNET: ' + FModel.Description);
    L.Add(Format('  patient bore %.2f m, cryostat %.2f m long, centre field %.1f T',
      [2 * FModel.BoreRadius, 2 * HalfLen, FModel.B0]));
    L.Add('  coils       r (m)            z (m)          MA-turns  A/mm2');
    for W := 0 to High(FModel.Windings) do
      if FModel.Windings[W].Z2 > 0 then begin
        if FModel.Windings[W].Z1 >= 0 then S := '+-' else S := '  ';
        L.Add(Format('    %s  %.3f to %.3f   %6.3f to %.3f   %7.3f  %7.1f', [S,
          FModel.Windings[W].R1, FModel.Windings[W].R2, FModel.Windings[W].Z1,
          FModel.Windings[W].Z2, FModel.AmpereTurns(W) * 1e-6,
          FModel.Windings[W].J * 1e-6]));
      end;
    if Length(FModel.Windings) > 2 then
      L.Add('    (+-: and its mirror image below the mid plane)');
    L.Add(Format('  dipole moment %.4f MA m2', [FModel.Moment * 1e-6]));
    L.Add(Format('  field uniform to %.1f ppm over a 40 cm sphere (exact field %.1f)',
      [FModel.Uniformity(0.4), FModel.Uniformity(0.4, True)]));
    L.Add(Format('  largest field %.3f T at r %.3f, z %.3f m; stored energy %.2f MJ',
      [FModel.PeakB, FModel.PeakR, FModel.PeakZ, FModel.Energy * 1e-6]));
    L.Add('');
    L.Add('SOLUTION (FEM4 spectral elements, TFace_QnV1)');
    L.Add(Format('  order %d, %d elements, %d unknowns, domain %.0f m',
      [FModel.Order, FModel.NElem, FModel.Unknowns, FModel.Outer]));
    L.Add(Format('  mesh %.0f ms, assembly %.0f ms, solve %.0f ms',
      [FModel.MeshMs, FModel.AssembleMs, FModel.SolveMs]));
    L.Add(Format('  centre field by the closed form with this current: %.6f T',
      [FModel.ExactCentre]));
    Worst := 0;
    for I := 0 to High(PR) do begin
      FModel.FieldAt(PR[I], PZ[I], BR, BZ);
      FModel.ExactField(PR[I], PZ[I], ER, EZ);
      Worst := Max(Worst, Hypot(BR - ER, BZ - EZ) / Hypot(ER, EZ));
    end;
    L.Add(Format('  largest error at six points out to 5.7 m: %.1e of the field there',
      [Worst]));
    L.Add('');
    L.Add(Format('SAFE ZONE: field below %.1f mT (%.0f gauss)', [Lev * 1e3, Lev * 1e4]));
    DA := FModel.Reach(Lev, 0);
    DR := FModel.Reach(Lev, 0.5 * Pi);
    D45 := FModel.Reach(Lev, 0.25 * Pi);
    EA := FModel.Reach(Lev, 0, True);
    ERd := FModel.Reach(Lev, 0.5 * Pi, True);
    L.Add('  distance from the magnet''s centre at which the field falls to it:');
    L.Add(Format('    along the axis        %6.2f m  (exact %.2f; %.2f m beyond the cryostat''s end)',
      [DA, EA, DA - HalfLen]));
    L.Add(Format('    across the axis       %6.2f m  (exact %.2f), all round the axis',
      [DR, ERd]));
    L.Add(Format('    at 45 degrees         %6.2f m', [D45]));
    L.Add(Format('  on a floor %.1f m below the axis:', [Dp]));
    L.Add(Format('    along the axis        %6.2f m', [FModel.FloorReach(Lev, Dp, False)]));
    L.Add(Format('    abreast of the centre %6.2f m', [FModel.FloorReach(Lev, Dp, True)]));
    L.Add(Format('  the zone reaches %.2f m above and below the axis, so with the axis',
      [DR]));
    if DR > Dp then
      L.Add(Format('  %.1f m above the floor it goes %.2f m below that floor', [Dp, DR - Dp]))
    else
      L.Add(Format('  %.1f m above the floor it does not reach below that floor', [Dp]));
    L.Add('');
    L.Add('OTHER LEVELS (m from the centre)');
    L.Add('    level       along axis   across   on floor: along   abreast');
    for I := 0 to High(Levels) do
      L.Add(Format('  %6.1f mT    %8.2f   %8.2f   %12s   %8s', [Levels[I] * 1e3,
        FModel.Reach(Levels[I], 0), FModel.Reach(Levels[I], 0.5 * Pi),
        Dist(FModel.FloorReach(Levels[I], Dp, False)),
        Dist(FModel.FloorReach(Levels[I], Dp, True))]));
    L.Add('');
    L.Add('FIELD AT SOME PLACES (mT)');
    RC := FModel.BMag(0, HalfLen);
    L.Add(Format('  at the centre %.4f T', [FModel.BMag(0, 0)]));
    L.Add(Format('  bore entrance, on the axis %10.1f', [RC * 1e3]));
    for I := 1 to 6 do
      L.Add(Format('  %d m from the centre: on the axis %9.3f, abreast %9.3f',
        [I, FModel.BMag(0, I) * 1e3, FModel.BMag(I, 0) * 1e3]));
    L.Add('');
    L.Add('PICTURE: yellow, orange and red surfaces are the safety level,');
    L.Add('3 mT and 30 mT. Floor grid 1 m, heavier lines every 5 m. The figure');
    L.Add('(1.8 m) stands just outside the safety surface, which is widest at');
    L.Add('the axis''s height. Drag to turn, wheel to zoom.');
  finally
    L.EndUpdate;
  end;
  FMemo.SelStart := 0;
end;

{ log10 of the field in mT against distance from the centre }
procedure TForm1.ShowPlot;
const
  N = 240;
  NE = 16;
var
  X, YA, YR, YL, XE, EA, ER: TVMobj;
  I: Integer;
  DMax, D: Double;
begin
  DMax := FView.Extent;
  X := TVMobj.Create(1, N);
  YA := TVMobj.Create(1, N);
  YR := TVMobj.Create(1, N);
  YL := TVMobj.Create(1, N);
  for I := 0 to N - 1 do begin
    D := DMax * I / (N - 1);
    X[0, I] := D;
    YA[0, I] := Log10(FModel.BMag(0, D) * 1e3);
    YR[0, I] := Log10(Max(FModel.BMag(D, 0), 1e-9) * 1e3);
    YL[0, I] := Log10(LevelValue * 1e3);
  end;
  XE := TVMobj.Create(1, NE);
  EA := TVMobj.Create(1, NE);
  ER := TVMobj.Create(1, NE);
  for I := 0 to NE - 1 do begin
    D := DMax * (I + 0.5) / NE;
    XE[0, I] := D;
    EA[0, I] := Log10(FModel.ExactMag(0, D) * 1e3);
    ER[0, I] := Log10(FModel.ExactMag(D, 0) * 1e3);
  end;
  FPlot.ClearSeries;
  FPlot.Title := 'Field strength against distance from the magnet''s centre';
  FPlot.XAxisTitle := 'distance (m)';
  FPlot.YAxisTitle := 'log10 of field (mT)';
  FPlot.SetData(X, [YA, YR, YL, YA, YR]);
  FPlot.SetSeriesData(3, XE, EA);
  FPlot.SetSeriesData(4, XE, ER);
  FPlot.SetSeriesStyle(0, RGBToColor(200, 40, 40), 2, plsSolid, 'along the axis');
  FPlot.SetSeriesStyle(1, RGBToColor(40, 80, 200), 2, plsSolid, 'across the axis');
  FPlot.SetSeriesStyle(2, clBlack, 1.5, plsDash,
    Format('safety level %.1f mT', [LevelValue * 1e3]));
  FPlot.SetSeriesStyle(3, RGBToColor(200, 40, 40), 1, plsNone, 'exact, axis',
    pmsCircle, 7);
  FPlot.SetSeriesStyle(4, RGBToColor(40, 80, 200), 1, plsNone, 'exact, across',
    pmsDiamond, 7);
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
  FView.SetView(0, 89, 0.85);
  Report(FView.SaveToPNG(Prefix + '_above.png'), Prefix + '_above.png');
  FView.SetView(0, 4, 0.8);
  Report(FView.SaveToPNG(Prefix + '_side.png'), Prefix + '_side.png');
  FView.SetView(-32, 24, 0.22);
  Report(FView.SaveToPNG(Prefix + '_magnet.png'), Prefix + '_magnet.png');
  FView.ResetView;
  FPages.ActivePageIndex := 1;
  Application.ProcessMessages;
  Report(FPlot.SaveToPNG(Prefix + '_distance.png'), Prefix + '_distance.png');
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
