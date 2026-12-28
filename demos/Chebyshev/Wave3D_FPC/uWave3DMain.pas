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

unit uWave3DMain;

{*******************************************************************************

     Main form of the Wave3D demo: ../Wave2D_FPC taken to three dimensions.

       u_tt = u_xx + u_yy + u_zz  in the cube [-1,1]^3,  u = 0 on its faces

     stepped in time by leapfrog on an (N+1)^3 Chebyshev grid, the
     Laplacian applied through newVM's DCT1_3D. The numerics are in
     uwave3dmodel.pas - see its header.

     A function of three coordinates cannot be drawn as one surface, so
     the display is a plane through it, as in ../3DChebBVP_FPC: x, y or
     z = constant, chosen with the Plane box and moved with the slider
     while the wave runs. Each frame is the collocation polynomial
     evaluated by BaryLag3D at 65 x 65 points of the plane and drawn as a
     height field by TVMPlot3D.

     Controls: the starting shape; N (the time step is 3/N^2, so a finer
     grid also takes more steps to cover the same time); the plane; the
     number of time steps taken for each frame drawn; Run / Stop / Reset.
     "Fixed height scale" holds the vertical axis at -1..1 instead of
     fitting it to each frame. Fitting keeps a pulse visible as it spreads
     (in three dimensions its height falls off as 1/distance, much faster
     than in two), but hides any change that is purely one of height - so
     the box is ticked automatically for the standing wave, which does
     nothing else. The text under the controls gives the time, the cost of
     a step, the largest |u| and, for the standing wave, the error against
     its exact solution.

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

interface

uses
  Classes, SysUtils, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls,
  ComCtrls, uVMPlot3D, uVMLightPad, uwave3dmodel;

const
  DispM = 64;   // a plane is drawn at (DispM+1) x (DispM+1) points

type
  TWaveStatus = (wsReady, wsRunning, wsHalted);

  { TfmMain }

  TfmMain = class(TForm)
    ControlPanel: TPanel;
    InitialGroup: TRadioGroup;
    OrderLabel: TLabel;
    OrderCombo: TComboBox;
    PlaneLabel: TLabel;
    PlaneCombo: TComboBox;
    PlaneBar: TTrackBar;
    SpeedLabel: TLabel;
    SpeedBar: TTrackBar;
    ControlGroup: TGroupBox;
    btnRun: TButton;
    btnStop: TButton;
    btnReset: TButton;
    FixedScaleCheckBox: TCheckBox;
    VSyncCheckBox: TCheckBox;
    InfoLabel: TLabel;
    AnimTimer: TTimer;
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure btnRunClick(Sender: TObject);
    procedure btnStopClick(Sender: TObject);
    procedure btnResetClick(Sender: TObject);
    procedure InitialGroupClick(Sender: TObject);
    procedure OrderComboChange(Sender: TObject);
    procedure PlaneChange(Sender: TObject);
    procedure AnimTimerTimer(Sender: TObject);
    procedure FixedScaleCheckBoxChange(Sender: TObject);
    procedure VSyncCheckBoxChange(Sender: TObject);
  private
    FWave: TWave3D;
    FPlot: TVMPlot3D;
    FLightPad: TVMLightPad;
    FStatus: TWaveStatus;
    FReady: Boolean;
    FStepUs: Double;           // microseconds for one step, the last frame's
    procedure SetStatus(NewStatus: TWaveStatus);
    procedure LightPadChange(Sender: TObject);
    function Order: Integer;
    function Initial: TInitial3D;
    procedure Rebuild;
    procedure DoReset;
    procedure ApplyScale;
    procedure ShowPlane;
  end;

var
  fmMain: TfmMain;

implementation

{$R *.lfm}

const
  Orders: array[0..3] of Integer = (16, 24, 32, 48);
  AxisName: array[0..2] of string = ('x', 'y', 'z');

{ TfmMain }

function TfmMain.Order: Integer;
begin
  Result := Orders[OrderCombo.ItemIndex];
end;

function TfmMain.Initial: TInitial3D;
begin
  Result := TInitial3D(InitialGroup.ItemIndex);
end;

procedure TfmMain.FormCreate(Sender: TObject);
var
  LightLabel: TLabel;
  i: Integer;
begin
  FPlot := TVMPlot3D.Create(Self);
  FPlot.Parent := Self;
  FPlot.Align := alClient;
  FPlot.ZAxisTitle := 'u';
  FPlot.XAxisMin := -1;
  FPlot.XAxisMax := 1;
  FPlot.YAxisMin := -1;
  FPlot.YAxisMax := 1;

  LightLabel := TLabel.Create(Self);
  LightLabel.Parent := ControlPanel;
  LightLabel.Left := 8;
  LightLabel.Top := 498;
  LightLabel.Caption := 'Light (drag)';
  FLightPad := TVMLightPad.Create(Self);
  FLightPad.Parent := ControlPanel;
  FLightPad.Left := 8;
  FLightPad.Top := 514;
  FLightPad.OnChange := @LightPadChange;
  FPlot.LightX := FLightPad.LightX;
  FPlot.LightY := FLightPad.LightY;
  InfoLabel.Top := FLightPad.Top + FLightPad.Height + 10;
  InfoLabel.Height := 120;

  OrderCombo.Items.Clear;
  for i := 0 to High(Orders) do OrderCombo.Items.Add(IntToStr(Orders[i]));
  OrderCombo.ItemIndex := 2;       // N = 32
  PlaneCombo.ItemIndex := 2;       // z = constant
  PlaneBar.Position := DispM div 2;   // through the middle, where the pulses start

  FReady := True;
  Rebuild;
  SetStatus(wsReady);
end;

procedure TfmMain.FormDestroy(Sender: TObject);
begin
  FWave.Free;
end;

procedure TfmMain.Rebuild;
begin
  FreeAndNil(FWave);
  FWave := TWave3D.Create(Order);
  FWave.Initialise(Initial);
  FStepUs := 0;
  ApplyScale;
  ShowPlane;
end;

procedure TfmMain.DoReset;
begin
  FWave.Initialise(Initial);
  FStepUs := 0;
  ShowPlane;
  SetStatus(wsHalted);
end;

procedure TfmMain.SetStatus(NewStatus: TWaveStatus);
begin
  FStatus := NewStatus;
  btnRun.Enabled := FStatus <> wsRunning;
  btnStop.Enabled := FStatus = wsRunning;
  btnReset.Enabled := FStatus = wsHalted;
  AnimTimer.Enabled := FStatus = wsRunning;
end;

procedure TfmMain.ApplyScale;
begin
  //an equal pair means "fit every frame" to TVMPlot3D
  if FixedScaleCheckBox.Checked then begin
    FPlot.ZAxisMin := -1;
    FPlot.ZAxisMax := 1;
  end else begin
    FPlot.ZAxisMin := 0;
    FPlot.ZAxisMax := 0;
  end;
end;

procedure TfmMain.ShowPlane;
var
  Axis: Integer;
  PlanePos: Double;
  s: string;
begin
  Axis := PlaneCombo.ItemIndex;
  PlanePos := -1 + 2.0*PlaneBar.Position/DispM;
  case Axis of
    0: begin FPlot.XAxisTitle := 'y'; FPlot.YAxisTitle := 'z'; end;
    1: begin FPlot.XAxisTitle := 'x'; FPlot.YAxisTitle := 'z'; end;
  else
    begin FPlot.XAxisTitle := 'x'; FPlot.YAxisTitle := 'y'; end;
  end;
  FPlot.Title := Format('u on the plane %s = %.3f at t = %.3f', [AxisName[Axis], PlanePos, FWave.T]);
  FPlot.SetData(FWave.Slice(Axis, PlanePos, DispM));

  s := Format('N = %d: %d^3 = %d points', [FWave.N, FWave.N + 1, (FWave.N + 1)*(FWave.N + 1)*(FWave.N + 1)]) + LineEnding
     + Format('dt = %.5f, step %d', [FWave.Dt, FWave.Steps]) + LineEnding
     + Format('t = %.4f', [FWave.T]) + LineEnding;
  if FStepUs > 0 then s := s + Format('%.2f ms a step', [FStepUs/1000]) + LineEnding;
  s := s + Format('largest |u| = %.4f', [FWave.MaxAbs]);
  if FWave.Initial = icMode then
    s := s + LineEnding + Format('error against exact: %.1e', [FWave.ModeError]);
  InfoLabel.Caption := s;
end;

procedure TfmMain.AnimTimerTimer(Sender: TObject);
var
  n: Integer;
begin
  n := SpeedBar.Position;
  FStepUs := FWave.Step(n)/n;
  ShowPlane;
end;

procedure TfmMain.btnRunClick(Sender: TObject);
begin
  SetStatus(wsRunning);
end;

procedure TfmMain.btnStopClick(Sender: TObject);
begin
  SetStatus(wsHalted);
end;

procedure TfmMain.btnResetClick(Sender: TObject);
begin
  DoReset;
end;

procedure TfmMain.InitialGroupClick(Sender: TObject);
begin
  if not FReady then Exit;
  //the standing wave only changes height, which a fitted scale would hide
  FixedScaleCheckBox.Checked := Initial = icMode;
  ApplyScale;
  DoReset;
end;

procedure TfmMain.OrderComboChange(Sender: TObject);
begin
  if not FReady then Exit;
  Rebuild;
  if FStatus <> wsRunning then SetStatus(wsHalted);
end;

procedure TfmMain.PlaneChange(Sender: TObject);
begin
  if not FReady then Exit;
  ShowPlane;
end;

procedure TfmMain.FixedScaleCheckBoxChange(Sender: TObject);
begin
  if not FReady then Exit;
  ApplyScale;
  ShowPlane;
end;

procedure TfmMain.LightPadChange(Sender: TObject);
begin
  FPlot.LightX := FLightPad.LightX;
  FPlot.LightY := FLightPad.LightY;
end;

procedure TfmMain.VSyncCheckBoxChange(Sender: TObject);
begin
  FPlot.VSync := VSyncCheckBox.Checked;
end;

end.
