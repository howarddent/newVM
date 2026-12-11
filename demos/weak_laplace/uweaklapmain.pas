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

unit uweaklapmain;

{*******************************************************************************

     Demo: the two-dimensional weak Laplacian, and the potential of a
     parallel plate capacitor in an earthed box solved with it. The
     mathematics is in uweaklapmodel.pas.

     Left: the choices (grid, test function, its half-width in grid
     steps, plate separation) and a memo of figures.
     Centre: the equipotentials at -0.9 .. 0.9 in steps of 0.1, on a
     TVMPlot2D (0 is the line y = 0 and the walls, and is not drawn). They are found cell by cell from the node values
     (marching squares, linear along each cell edge) and drawn with the
     series' Segments option, since the pieces come in no order.
     With "Electric field lines" ticked, the lines of E = -grad u from
     eleven points on each face of the top plate (FieldLine), with an
     arrowhead half way along each.
     Right: the potential up the centre line x = 0, and the charge
     density along the top plate, each against five-point finite
     differences on the same grid.

     COMMAND LINE: --grid=<0..2> (41, 61, 81), --test=<0..2>,
     --width=<0..4> (1.25, 1.5, 2, 3, 4 grid steps), --sep=<0..2>
     (separation 0.2, 0.4, 0.8), --nofield, --snapshot=<prefix> saves
     <prefix>_potential.png, _centre.png and _charge.png, prints the memo
     and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, ExtCtrls, StdCtrls,
  newVM, uVMPlot2D, uweaklapmodel;

type
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlotU, FPlotC, FPlotS: TVMPlot2D;
    FLeft, FRight: TPanel;
    FGrid, FTest, FWidth, FSep: TComboBox;
    FField: TCheckBox;
    FMemo: TMemo;
    function AddCombo(const Items: array of string; const Option: string;
      Default: Integer): TComboBox;
    procedure ControlChange(Sender: TObject);
    procedure RightResize(Sender: TObject);
    procedure FormResize(Sender: TObject);
    procedure Recompute;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  GridChoice: array[0..2] of Integer = (41, 61, 81);
  WidthChoice: array[0..4] of Double = (1.25, 1.5, 2, 3, 4);
  SepChoice: array[0..2] of Double = (0.1, 0.2, 0.4);     { half-separation }
  PlateHalfWidth = 0.5;

type
  TSegments = record
    X, Y: array of Double;
    Count: Integer;
  end;

procedure AddPoint(var S: TSegments; PX, PY: Double);
begin
  if S.Count = Length(S.X) then begin
    SetLength(S.X, 2 * S.Count + 64);
    SetLength(S.Y, 2 * S.Count + 64);
  end;
  S.X[S.Count] := PX;
  S.Y[S.Count] := PY;
  Inc(S.Count);
end;

procedure ToVectors(const S: TSegments; out VX, VY: TVMobj);
var
  I: Integer;
begin
  { an empty set still needs a point, off the plot's range of interest }
  VX := TVMobj.Create(1, Max(S.Count, 2));
  VY := TVMobj.Create(1, Max(S.Count, 2));
  for I := 0 to S.Count - 1 do begin
    VX[0, I] := S.X[I];
    VY[0, I] := S.Y[I];
  end;
end;

{ The contour of U at Level, as pairs of points: each grid cell is cut
  into two triangles and the level crosses a triangle on two edges or
  none. }
procedure Contour(Model: TWeakLaplace; const U: TVMobj; Level: Double;
  var S: TSegments);
var
  IY, IX, T, E, NHit: Integer;
  VX, VY, VU: array[0..2] of Double;
  HX, HY: array[0..1] of Double;
  CX, CY, CU: array[0..3] of Double;
  F: Double;
begin
  for IY := 0 to Model.N - 2 do
    for IX := 0 to Model.N - 2 do begin
      CX[0] := Model.NodeX(IX);      CY[0] := Model.NodeX(IY);      CU[0] := U[IY, IX];
      CX[1] := Model.NodeX(IX + 1);  CY[1] := Model.NodeX(IY);      CU[1] := U[IY, IX + 1];
      CX[2] := Model.NodeX(IX + 1);  CY[2] := Model.NodeX(IY + 1);  CU[2] := U[IY + 1, IX + 1];
      CX[3] := Model.NodeX(IX);      CY[3] := Model.NodeX(IY + 1);  CU[3] := U[IY + 1, IX];
      for T := 0 to 1 do begin
        VX[0] := CX[0];  VY[0] := CY[0];  VU[0] := CU[0];
        VX[1] := CX[T + 1];  VY[1] := CY[T + 1];  VU[1] := CU[T + 1];
        VX[2] := CX[T + 2];  VY[2] := CY[T + 2];  VU[2] := CU[T + 2];
        NHit := 0;
        for E := 0 to 2 do
          if (NHit < 2) and ((VU[E] - Level) * (VU[(E + 1) mod 3] - Level) < 0) then begin
            F := (Level - VU[E]) / (VU[(E + 1) mod 3] - VU[E]);
            HX[NHit] := VX[E] + F * (VX[(E + 1) mod 3] - VX[E]);
            HY[NHit] := VY[E] + F * (VY[(E + 1) mod 3] - VY[E]);
            Inc(NHit);
          end;
        if NHit = 2 then begin
          AddPoint(S, HX[0], HY[0]);
          AddPoint(S, HX[1], HY[1]);
        end;
      end;
    end;
end;

{ -grad u at (PX, PY) from the bilinear interpolant in the cell holding
  the point. Cell by cell, not node differences: across a plate the
  gradient jumps, and a difference taken through it would mix the sides. }
procedure FieldAt(Model: TWeakLaplace; const U: TVMobj; PX, PY: Double;
  out EX, EY: Double);
var
  IX, IY: Integer;
  FX, FY: Double;
begin
  IX := EnsureRange(Trunc((PX + 1) / Model.Dx), 0, Model.N - 2);
  IY := EnsureRange(Trunc((PY + 1) / Model.Dx), 0, Model.N - 2);
  FX := (PX - Model.NodeX(IX)) / Model.Dx;
  FY := (PY - Model.NodeX(IY)) / Model.Dx;
  EX := -((1 - FY) * (U[IY, IX + 1] - U[IY, IX])
    + FY * (U[IY + 1, IX + 1] - U[IY + 1, IX])) / Model.Dx;
  EY := -((1 - FX) * (U[IY + 1, IX] - U[IY, IX])
    + FX * (U[IY + 1, IX + 1] - U[IY, IX + 1])) / Model.Dx;
end;

{ One field line from (PX, PY), followed along E (midpoint rule, a
  quarter of a grid step at a time) until it reaches a wall or the
  bottom plate, or the field dies away. It is added to S as pairs of
  points with an arrowhead half way; Mirror adds its image in y = 0
  instead, where the field runs the other way along it. }
procedure FieldLine(Model: TWeakLaplace; const U: TVMobj; PX, PY: Double;
  HalfSep, HalfWidth: Double; Mirror: Boolean; var S: TSegments);
const
  MaxSteps = 4000;
var
  LX, LY: array of Double;
  Count, K, M: Integer;
  EX, EY, EN, MX, MY, Step, Sgn, TX, TY, A0X, A0Y: Double;
begin
  Step := 0.25 * Model.Dx;
  SetLength(LX, MaxSteps + 1);
  SetLength(LY, MaxSteps + 1);
  Count := 0;
  while Count < MaxSteps do begin
    LX[Count] := PX;
    LY[Count] := PY;
    Inc(Count);
    FieldAt(Model, U, PX, PY, EX, EY);
    EN := Sqrt(EX * EX + EY * EY);
    if EN < 1e-6 then Break;
    MX := PX + 0.5 * Step * EX / EN;
    MY := PY + 0.5 * Step * EY / EN;
    FieldAt(Model, U, MX, MY, EX, EY);
    EN := Sqrt(EX * EX + EY * EY);
    if EN < 1e-6 then Break;
    PX := PX + Step * EX / EN;
    PY := PY + Step * EY / EN;
    if (Abs(PX) >= 1) or (Abs(PY) >= 1) then Break;                 { a wall }
    if (Abs(PY + HalfSep) < Step) and (Abs(PX) <= HalfWidth + Step) then begin
      LX[Count] := PX;                                    { the bottom plate }
      LY[Count] := -HalfSep;
      Inc(Count);
      Break;
    end;
  end;
  if Count < 2 then Exit;
  if Mirror then Sgn := -1 else Sgn := 1;
  for K := 0 to Count - 2 do begin
    AddPoint(S, LX[K], Sgn * LY[K]);
    AddPoint(S, LX[K + 1], Sgn * LY[K + 1]);
  end;
  { arrowhead: two barbs at the middle point, pointing along E }
  M := Count div 2;
  if (M < 1) or (M > Count - 1) then Exit;
  TX := LX[M] - LX[M - 1];
  TY := Sgn * (LY[M] - LY[M - 1]);
  EN := Sqrt(TX * TX + TY * TY);
  if EN = 0 then Exit;
  TX := TX / EN;
  TY := TY / EN;
  if Mirror then begin         { the image is traversed against the field }
    TX := -TX;
    TY := -TY;
  end;
  A0X := LX[M];
  A0Y := Sgn * LY[M];
  EN := 0.035;                                              { barb length }
  AddPoint(S, A0X, A0Y);
  AddPoint(S, A0X - EN * (0.9 * TX - 0.42 * TY), A0Y - EN * (0.9 * TY + 0.42 * TX));
  AddPoint(S, A0X, A0Y);
  AddPoint(S, A0X - EN * (0.9 * TX + 0.42 * TY), A0Y - EN * (0.9 * TY - 0.42 * TX));
end;

function TForm1.AddCombo(const Items: array of string; const Option: string;
  Default: Integer): TComboBox;
var
  K: Integer;
begin
  Result := TComboBox.Create(Self);
  Result.Parent := FLeft;
  Result.Align := alTop;
  Result.Top := 10000;                 { below the ones already there }
  Result.BorderSpacing.Bottom := 6;
  Result.Style := csDropDownList;
  for K := 0 to High(Items) do Result.Items.Add(Items[K]);
  Result.ItemIndex := EnsureRange(
    StrToIntDef(Application.GetOptionValue(Option), Default), 0, High(Items));
end;

procedure TForm1.FormCreate(Sender: TObject);
begin
  FLeft := TPanel.Create(Self);
  FLeft.Parent := Self;
  FLeft.Align := alLeft;
  FLeft.Width := 400;
  FLeft.BevelOuter := bvNone;
  FLeft.BorderSpacing.Around := 6;

  FGrid := AddCombo(['grid 41 x 41', 'grid 61 x 61',
    'grid 81 x 81 (about 1.5 GB, slower)'], 'grid', 1);
  FTest := AddCombo(TestName, 'test', 1);
  FWidth := AddCombo(['half-width h = 1.25 grid steps', 'half-width h = 1.5 grid steps',
    'half-width h = 2 grid steps', 'half-width h = 3 grid steps',
    'half-width h = 4 grid steps'], 'width', 2);
  FSep := AddCombo(['plate separation 0.2', 'plate separation 0.4',
    'plate separation 0.8'], 'sep', 1);

  FField := TCheckBox.Create(Self);
  FField.Parent := FLeft;
  FField.Align := alTop;
  FField.Top := 10000;
  FField.BorderSpacing.Bottom := 6;
  FField.Caption := 'Electric field lines';
  FField.Checked := not Application.HasOption('nofield');

  FMemo := TMemo.Create(Self);
  FMemo.Parent := FLeft;
  FMemo.Align := alClient;
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssAutoVertical;
  FMemo.Font.Name := 'Monospace';
  FMemo.Font.Size := 9;

  FRight := TPanel.Create(Self);
  FRight.Parent := Self;
  FRight.Align := alRight;
  FRight.Width := 480;
  FRight.BevelOuter := bvNone;
  FPlotC := TVMPlot2D.Create(Self);
  FPlotC.Parent := FRight;
  FPlotC.Align := alTop;
  FPlotS := TVMPlot2D.Create(Self);
  FPlotS.Parent := FRight;
  FPlotS.Align := alClient;
  FRight.OnResize := @RightResize;

  FPlotU := TVMPlot2D.Create(Self);
  FPlotU.Parent := Self;
  FPlotU.Align := alClient;

  Recompute;
  FGrid.OnChange := @ControlChange;
  FTest.OnChange := @ControlChange;
  FWidth.OnChange := @ControlChange;
  FSep.OnChange := @ControlChange;
  FField.OnChange := @ControlChange;
end;

procedure TForm1.RightResize(Sender: TObject);
begin
  FPlotC.Height := FRight.ClientHeight div 2;
end;

{ keep the equipotential plot's x and y scales about equal: its plotting
  area is some 95 pixels narrower than the control and as tall }
procedure TForm1.FormResize(Sender: TObject);
begin
  FRight.Width := Max(320, ClientWidth - FLeft.Width - 12 - (ClientHeight + 95));
end;

procedure TForm1.ControlChange(Sender: TObject);
begin
  Screen.Cursor := crHourGlass;
  try
    Recompute;
  finally
    Screen.Cursor := crDefault;
  end;
end;

procedure TForm1.Recompute;
var
  Model: TWeakLaplace;
  Cap, FD: TCapacitor;
  NGrid, K, J, Mid, IY, IX, Lev: Integer;
  HalfSep, Ratio, OpErr, MaxDiff, D, Ideal: Double;
  T0, TBuild, TSolve: QWord;
  Pos, Neg, Field, Plates, Box: TSegments;
  SeedX, Off: Double;
  VX, VY, YLine, UWeak, UFD, YIdeal, UIdeal, SIdealX, SIdealY: TVMobj;
  L: TStrings;
begin
  NGrid := GridChoice[FGrid.ItemIndex];
  HalfSep := SepChoice[FSep.ItemIndex];
  L := FMemo.Lines;

  T0 := GetTickCount64;
  Model := TWeakLaplace.Create(NGrid, FTest.ItemIndex, WidthChoice[FWidth.ItemIndex]);
  try
    TBuild := GetTickCount64 - T0;
    Ratio := Model.SymbolRatio;
    OpErr := Model.OperatorCheck;
    T0 := GetTickCount64;
    Cap := Model.Solve(HalfSep, PlateHalfWidth);
    TSolve := GetTickCount64 - T0;
    FD := Model.SolveFD(HalfSep, PlateHalfWidth);

    MaxDiff := 0;
    for IY := 0 to NGrid - 1 do
      for IX := 0 to NGrid - 1 do begin
        D := Abs(Cap.U[IY, IX] - FD.U[IY, IX]);
        if D > MaxDiff then MaxDiff := D;
      end;
    Ideal := 2 * PlateHalfWidth / (2 * HalfSep);

    L.BeginUpdate;
    L.Clear;
    L.Add('Parallel plates in an earthed box -1 .. 1');
    L.Add(Format('  plates at y = +-%.2g, |x| <= %.2g, at +-1',
      [HalfSep, PlateHalfWidth]));
    L.Add('');
    L.Add(Format('grid %d x %d, step %.4f', [NGrid, NGrid, Model.Dx]));
    L.Add('test function  phi = g(x - xa) g(y - ya)');
    L.Add('  g(s) = b(s/h)/(c h)');
    L.Add('  b(t) = ' + Copy(TestName[FTest.ItemIndex],
      System.Pos('  ', TestName[FTest.ItemIndex]) + 2, 99));
    L.Add(Format('  h = %.4f (%.3g grid steps)',
      [Model.HalfWidthH, WidthChoice[FWidth.ItemIndex]]));
    L.Add('');
    L.Add('weak Laplacian L = Kron(D2, P) + Kron(P, D2)');
    L.Add(Format('  %d x %d, built in %d ms',
      [Model.L.Rows, Model.L.Cols, TBuild]));
    L.Add(Format('  on sin(pi(x+1)) sin(pi(y+1)/2): error %.1e', [OpErr]));
    L.Add('  of the largest value (the joined-up u has');
    L.Add('  its curvature at the nodes, and a narrow');
    L.Add('  test function samples that unevenly)');
    L.Add(Format('  grid modes seen: smallest/largest %.3f', [Ratio]));
    if Ratio < 0.02 then begin
      L.Add('  ** the test function is too wide for this');
      L.Add('  grid: some grid modes are invisible to it,');
      L.Add('  so expect ripples. Narrow it.');
    end;
    L.Add('');
    L.Add(Format('solve: %d unknowns, %d ms', [Cap.Unknowns, TSolve]));
    L.Add('');
    L.Add('                    weak    finite diff.');
    L.Add(Format('charge, top      %8.4f  %8.4f', [Cap.QTop, FD.QTop]));
    L.Add(Format('charge, bottom   %8.4f  %8.4f', [Cap.QBot, FD.QBot]));
    L.Add(Format('capacitance      %8.4f  %8.4f', [Cap.QTop / 2, FD.QTop / 2]));
    L.Add(Format('  ideal (width/separation) %.4f', [Ideal]));
    L.Add('  the rest is fringing, the charge on the');
    L.Add('  plates'' outer faces, and the box');
    L.Add(Format('largest |u - u_fd|   %.4f', [MaxDiff]));
    L.Add('  (at the plate ends, where the charge');
    L.Add('  density is singular)');
    L.EndUpdate;

    { equipotentials }
    Pos.Count := 0;  Neg.Count := 0;  Field.Count := 0;
    Plates.Count := 0;  Box.Count := 0;
    for Lev := 1 to 9 do begin
      Contour(Model, Cap.U, 0.1 * Lev, Pos);
      Contour(Model, Cap.U, -0.1 * Lev, Neg);
    end;
    { field lines: from eleven points on each face of the top plate,
      followed along E. Those from its inner face end on the bottom
      plate. Those from its outer face end on the walls, and their
      images in y = 0 are the lines from the walls to the bottom plate
      (u is odd in y). }
    if FField.Checked then begin
      Off := 0.3 * Model.Dx;
      for K := 0 to 10 do begin
        SeedX := -PlateHalfWidth + K * 0.1 * 2 * PlateHalfWidth;
        FieldLine(Model, Cap.U, SeedX, HalfSep - Off, HalfSep, PlateHalfWidth,
          False, Field);
        FieldLine(Model, Cap.U, SeedX, HalfSep + Off, HalfSep, PlateHalfWidth,
          False, Field);
        FieldLine(Model, Cap.U, SeedX, HalfSep + Off, HalfSep, PlateHalfWidth,
          True, Field);
      end;
    end;
    AddPoint(Plates, -PlateHalfWidth, HalfSep);
    AddPoint(Plates, PlateHalfWidth, HalfSep);
    AddPoint(Plates, -PlateHalfWidth, -HalfSep);
    AddPoint(Plates, PlateHalfWidth, -HalfSep);
    AddPoint(Box, -1, -1);  AddPoint(Box, 1, -1);
    AddPoint(Box, 1, -1);   AddPoint(Box, 1, 1);
    AddPoint(Box, 1, 1);    AddPoint(Box, -1, 1);
    AddPoint(Box, -1, 1);   AddPoint(Box, -1, -1);

    FPlotU.ClearSeries;
    if FField.Checked then
      FPlotU.Title := 'Equipotentials and field lines from the weak Laplacian'
    else
      FPlotU.Title := 'Equipotentials from the weak Laplacian';
    FPlotU.XAxisTitle := 'x';
    FPlotU.YAxisTitle := 'y';
    FPlotU.SetSeriesStyle(0, clRed, 1.5, plsSolid, '0.1 .. 0.9');
    FPlotU.SetSeriesStyle(1, clBlue, 1.5, plsSolid, '-0.1 .. -0.9');
    FPlotU.SetSeriesStyle(2, clGreen, 1.0, plsSolid, 'electric field lines');
    FPlotU.SetSeriesStyle(3, clBlack, 5.0, plsSolid, 'plates, +1 above');
    FPlotU.SetSeriesStyle(4, clBlack, 1.5, plsSolid, 'earthed box, 0');
    for K := 0 to 4 do FPlotU.Series[K].Segments := True;
    ToVectors(Pos, VX, VY);     FPlotU.SetSeriesData(0, VX, VY);
    ToVectors(Neg, VX, VY);     FPlotU.SetSeriesData(1, VX, VY);
    ToVectors(Field, VX, VY);   FPlotU.SetSeriesData(2, VX, VY);
    ToVectors(Plates, VX, VY);  FPlotU.SetSeriesData(3, VX, VY);
    ToVectors(Box, VX, VY);     FPlotU.SetSeriesData(4, VX, VY);

    { the centre line }
    Mid := (NGrid - 1) div 2;
    YLine := TVMobj.Create(1, NGrid);
    UWeak := TVMobj.Create(1, NGrid);
    UFD := TVMobj.Create(1, NGrid);
    for J := 0 to NGrid - 1 do begin
      YLine[0, J] := Model.NodeX(J);
      UWeak[0, J] := Cap.U[J, Mid];
      UFD[0, J] := FD.U[J, Mid];
    end;
    YIdeal := TVMobj.Create(1, 2);
    UIdeal := TVMobj.Create(1, 2);
    YIdeal[0, 0] := -HalfSep;  UIdeal[0, 0] := -1;
    YIdeal[0, 1] := HalfSep;   UIdeal[0, 1] := 1;
    FPlotC.ClearSeries;
    FPlotC.Title := 'Potential on the centre line x = 0';
    FPlotC.XAxisTitle := 'y';
    FPlotC.YAxisTitle := 'u';
    FPlotC.LegendCorner := lcTopLeft;
    FPlotC.SetSeriesStyle(0, clRed, 2.5, plsSolid, 'weak Laplacian');
    FPlotC.SetSeriesStyle(1, clBlack, 1.5, plsDash, 'finite differences');
    FPlotC.SetSeriesStyle(2, clGreen, 1.5, plsDot, 'uniform field');
    FPlotC.SetSeriesData(0, YLine, UWeak);
    FPlotC.SetSeriesData(1, YLine, UFD);
    FPlotC.SetSeriesData(2, YIdeal, UIdeal);

    { charge on the top plate }
    SIdealX := TVMobj.Create(1, 2);
    SIdealY := TVMobj.Create(1, 2);
    SIdealX[0, 0] := -PlateHalfWidth;  SIdealY[0, 0] := 1 / HalfSep;
    SIdealX[0, 1] := PlateHalfWidth;   SIdealY[0, 1] := 1 / HalfSep;
    FPlotS.ClearSeries;
    FPlotS.Title := 'Charge density on the top plate';
    FPlotS.XAxisTitle := 'x';
    FPlotS.YAxisTitle := 'sigma';
    FPlotS.LegendCorner := lcTopLeft;
    FPlotS.SetSeriesStyle(0, clRed, 2.0, plsSolid, 'weak Laplacian', pmsCircle, 5.0);
    FPlotS.SetSeriesStyle(1, clBlack, 1.5, plsDash, 'finite differences');
    FPlotS.SetSeriesStyle(2, clGreen, 1.5, plsDot, 'uniform field, 2/separation');
    FPlotS.SetSeriesData(0, Cap.PlateX, Cap.SigmaTop);
    FPlotS.SetSeriesData(1, FD.PlateX, FD.SigmaTop);
    FPlotS.SetSeriesData(2, SIdealX, SIdealY);
  finally
    Model.Free;
  end;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  OnResize := @FormResize;
  FormResize(nil);
  RightResize(nil);
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

procedure TForm1.Snapshot(Data: PtrInt);
var
  Prefix: string;

  procedure Save(Plot: TVMPlot2D; const Name: string);
  begin
    if Plot.SaveToPNG(Name) then
      WriteLn('saved ', Name)
    else begin
      WriteLn(StdErr, 'could not save ', Name);
      ExitCode := 1;
    end;
  end;

begin
  Application.ProcessMessages;   // let the plots get a first real paint
  Prefix := Application.GetOptionValue('snapshot');
  Save(FPlotU, Prefix + '_potential.png');
  Save(FPlotC, Prefix + '_centre.png');
  Save(FPlotS, Prefix + '_charge.png');
  WriteLn(FMemo.Lines.Text);
  Application.Terminate;
end;

end.
