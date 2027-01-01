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
     differences, the standard Galerkin method and the FEM4 library
     with a sparse solve (uweaklapfem.pas) on the same grid.
     The fifth list chooses which of the four solutions the centre
     plot shows.

     COMMAND LINE: --grid=<0..2> (41, 61, 81), --test=<0..2>,
     --width=<0..4> (1.25, 1.5, 2, 3, 4 grid steps), --sep=<0..2>
     (separation 0.2, 0.4, 0.8), --show=<0..3> (weak, Galerkin, finite differences, FEM4), --elem=<0..4>, default 4 (FEM4 quadrilaterals, triangles, a gmsh
     unstructured mesh, which needs gmsh installed, or spectral elements
     (uweaklapsem.pas) on an even or a graded mesh), --order=<0..4>
     (spectral order 2, 4, 6, 8, 10), --nofield, --elements, --nodes (draw the grid's cells and nodes),
     --snapshot=<prefix> saves
     <prefix>_potential.png, _centre.png and _charge.png, prints the memo
     and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, StrUtils, Forms, Controls, Graphics, ExtCtrls, StdCtrls,
  newVM, uVMPlot2D, uweaklapmodel, uweaklapfem, uweaklapgmsh, uweaklapsem;

type
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlotU, FPlotC, FPlotS: TVMPlot2D;
    FLeft, FRight: TPanel;
    FGrid, FTest, FWidth, FSep, FShow, FElType, FOrder: TComboBox;
    FSemQ: array[0..1, 0..4] of Double;
    FSemN: array[0..1, 0..4] of Integer;
    FSemMs: array[0..1, 0..4] of Double;
    FSemKey: Integer;
    FField, FNodes, FElems: TCheckBox;
    FFineKey: Integer;
    FFine: array[0..2] of record Q, MeshMs: Double; T: TFemTimes; end;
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
  SemOrders: array[0..4] of Integer = (2, 4, 6, 8, 10);
  WidthChoice: array[0..4] of Double = (1.25, 1.5, 2, 3, 4);
  SepChoice: array[0..2] of Double = (0.1, 0.2, 0.4);     { half-separation }
  PlateHalfWidth = 0.5;
  FineGrid: array[0..2] of Integer = (121, 241, 481);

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

{ The contour of a mesh's solution at Level: the level crosses a triangle
  on two edges or none. }
procedure ContourMesh(GM: TGmshCapacitor; Level: Double; var S: TSegments);
var
  T, E, NHit, A, B: Integer;
  HX, HY: array[0..1] of Double;
  F: Double;
begin
  for T := 0 to GM.NTri - 1 do begin
    NHit := 0;
    for E := 0 to 2 do begin
      A := GM.Tri[T][E];
      B := GM.Tri[T][(E + 1) mod 3];
      if (NHit < 2) and ((GM.U[A] - Level) * (GM.U[B] - Level) < 0) then begin
        F := (Level - GM.U[A]) / (GM.U[B] - GM.U[A]);
        HX[NHit] := GM.X[A] + F * (GM.X[B] - GM.X[A]);
        HY[NHit] := GM.Y[A] + F * (GM.Y[B] - GM.Y[A]);
        Inc(NHit);
      end;
    end;
    if NHit = 2 then begin
      AddPoint(S, HX[0], HY[0]);
      AddPoint(S, HX[1], HY[1]);
    end;
  end;
end;

{ -grad u at (PX, PY) from the bilinear interpolant in the cell holding
  the point. Cell by cell, not node differences: across a plate the
  gradient jumps, and a difference taken through it would mix the sides. }
var
  { when set, FieldAt takes the field from this mesh's own triangles }
  CurMesh: TGmshCapacitor = nil;

procedure FieldAt(Model: TWeakLaplace; const U: TVMobj; PX, PY: Double;
  out EX, EY: Double);
var
  IX, IY: Integer;
  FX, FY: Double;
begin
  if CurMesh <> nil then begin
    CurMesh.FieldAt(PX, PY, EX, EY);
    Exit;
  end;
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
  FFineKey := -1;
  FSemKey := -1;
  FLeft := TPanel.Create(Self);
  FLeft.Parent := Self;
  FLeft.Align := alLeft;
  FLeft.Width := 470;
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

  FShow := AddCombo(['equipotentials from the weak Laplacian',
    'equipotentials from standard Galerkin',
    'equipotentials from finite differences',
    'equipotentials from FEM4, sparse solve'], 'show', 0);

  FElType := AddCombo(['FEM4 elements: quadrilaterals (4 nodes)',
    'FEM4 elements: triangles (3 nodes), two a cell',
    'FEM4 elements: gmsh unstructured triangles',
    'FEM4 spectral elements (TFace_QnV1), even mesh',
    'FEM4 spectral elements, graded to the plate ends'], 'elem', 4);
  FOrder := AddCombo(['spectral elements: order 2', 'spectral elements: order 4',
    'spectral elements: order 6', 'spectral elements: order 8',
    'spectral elements: order 10'], 'order', 2);

  FField := TCheckBox.Create(Self);
  FField.Parent := FLeft;
  FField.Align := alTop;
  FField.Top := 10000;
  FField.BorderSpacing.Bottom := 6;
  FField.Caption := 'Electric field lines';
  FField.Checked := not Application.HasOption('nofield');

  FElems := TCheckBox.Create(Self);
  FElems.Parent := FLeft;
  FElems.Align := alTop;
  FElems.Top := 10000;
  FElems.BorderSpacing.Bottom := 6;
  FElems.Caption := 'Show the elements (grid cells)';
  FElems.Checked := Application.HasOption('elements');

  FNodes := TCheckBox.Create(Self);
  FNodes.Parent := FLeft;
  FNodes.Align := alTop;
  FNodes.Top := 10000;
  FNodes.BorderSpacing.Bottom := 6;
  FNodes.Caption := 'Show the nodes';
  FNodes.Checked := Application.HasOption('nodes');

  FMemo := TMemo.Create(Self);
  FMemo.Parent := FLeft;
  FMemo.Align := alClient;
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssAutoVertical;
  FMemo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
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
  FShow.OnChange := @ControlChange;
  FElType.OnChange := @ControlChange;
  FOrder.OnChange := @ControlChange;
  FField.OnChange := @ControlChange;
  FElems.OnChange := @ControlChange;
  FNodes.OnChange := @ControlChange;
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
  Cap, FD, Gal, Fem, Lump, Shown: TCapacitor;
  FemT: TFemTimes;
  MaxDiffFL, MaxDiffFF: Double;
  Tri, UseGmsh, OnMesh: Boolean;
  GM, GF: TGmshCapacitor;
  SM, SF: TSpectralCapacitor;
  UseSem, Graded: Boolean;
  SemOrder, SemLayers, G: Integer;
  FemName: string;
  GmshError: string;
  FineKey: Integer;
  ElName: string;
  TGal, TFD: QWord;
  MaxDiffG, MaxDiffWG: Double;
  NZ: Integer;
  ShownName: string;
  NGrid, K, J, Mid, IY, IX, Lev: Integer;
  HalfSep, Ratio, OpErr, MaxDiff, D, Ideal: Double;
  T0, TBuild, TSolve: QWord;
  Pos, Neg, Field, Plates, Box, Mesh, Nodes: TSegments;
  SeedX, Off: Double;
  VX, VY, YLine, UWeak, UFD, UGal, UFem, YIdeal, UIdeal, SIdealX, SIdealY: TVMobj;
  L: TStrings;
begin
  NGrid := GridChoice[FGrid.ItemIndex];
  HalfSep := SepChoice[FSep.ItemIndex];
  L := FMemo.Lines;

  T0 := GetTickCount64;
  GM := nil;
  SM := nil;
  Model := TWeakLaplace.Create(NGrid, FTest.ItemIndex, WidthChoice[FWidth.ItemIndex]);
  try
    TBuild := GetTickCount64 - T0;
    Ratio := Model.SymbolRatio;
    OpErr := Model.OperatorCheck;
    T0 := GetTickCount64;
    Cap := Model.Solve(HalfSep, PlateHalfWidth);
    TSolve := GetTickCount64 - T0;
    T0 := GetTickCount64;
    Gal := Model.SolveGalerkin(HalfSep, PlateHalfWidth);
    TGal := GetTickCount64 - T0;
    T0 := GetTickCount64;
    FD := Model.SolveFD(HalfSep, PlateHalfWidth);
    TFD := GetTickCount64 - T0;
    { gmsh: element size dx/16 at the plate ends and dx/2 along the
      plates, growing to 3 dx half a unit away }
    GmshError := '';
    if FElType.ItemIndex = 2 then
      try
        GM := TGmshCapacitor.Create(HalfSep, PlateHalfWidth, Model.Dx / 16,
          Model.Dx / 2, 3 * Model.Dx);
      except
        on E: Exception do begin
          GmshError := E.Message;
          FElType.ItemIndex := 0;
        end;
      end;
    UseGmsh := GM <> nil;
    Tri := FElType.ItemIndex = 1;
    { spectral elements: with the graded mesh the layers go up with the
      order, to 8 at most }
    UseSem := FElType.ItemIndex >= 3;
    Graded := FElType.ItemIndex = 4;
    SemOrder := SemOrders[FOrder.ItemIndex];
    SemLayers := IfThen(Graded, Min(SemOrder, 8), 0);
    if UseSem then begin
      SM := TSpectralCapacitor.Create(HalfSep, PlateHalfWidth, SemOrder, SemLayers);
      FemName := 'spectral elements';
    end
    else
      FemName := 'FEM4, sparse solve';
    if Tri or UseGmsh then ElName := 'TFace_T3V1' else ElName := 'TFace_Q4V1';
    if UseGmsh then begin
      Fem.U := GM.SampleGrid(NGrid);
      Fem.PlateX := GM.PlateX;
      Fem.SigmaTop := GM.SigmaTop;
      Fem.QTop := GM.QTop;
      Fem.QBot := GM.QBot;
      Fem.Unknowns := GM.Unknowns;
      FemT.AssembleMs := GM.AssembleMs;
      FemT.SolveMs := GM.SolveMs;
      FemT.Unknowns := GM.Unknowns;
      FemT.NonZeros := GM.NonZeros;
    end
    else if UseSem then begin
      Fem.U := SM.SampleGrid(NGrid);
      Fem.PlateX := SM.PlateX;
      Fem.SigmaTop := SM.SigmaTop;
      Fem.QTop := SM.QTop;
      Fem.QBot := SM.QBot;
      Fem.Unknowns := SM.Unknowns;
      FemT.AssembleMs := SM.AssembleMs;
      FemT.SolveMs := SM.SolveMs;
      FemT.Unknowns := SM.Unknowns;
      FemT.NonZeros := SM.NonZeros;
    end
    else
      Fem := SolveFEM4(NGrid, HalfSep, PlateHalfWidth, Tri, FemT);
    OnMesh := UseGmsh and (FShow.ItemIndex = 3);
    MaxDiffFF := 0;
    for IY := 0 to NGrid - 1 do
      for IX := 0 to NGrid - 1 do
        MaxDiffFF := Max(MaxDiffFF, Abs(Fem.U[IY, IX] - FD.U[IY, IX]));
    Lump := Model.SolveGalerkin(HalfSep, PlateHalfWidth, True);
    MaxDiffFL := 0;
    for IY := 0 to NGrid - 1 do
      for IX := 0 to NGrid - 1 do
        MaxDiffFL := Max(MaxDiffFL, Abs(Fem.U[IY, IX] - Lump.U[IY, IX]));
    case FShow.ItemIndex of
      3: begin Shown := Fem; ShownName := FemName; end;
      1: begin Shown := Gal; ShownName := 'standard Galerkin'; end;
      2: begin Shown := FD;  ShownName := 'finite differences'; end;
    else
      Shown := Cap;
      ShownName := 'the weak Laplacian';
    end;
    { nodes in one equation: the non-zeros of L's middle row }
    NZ := 0;
    K := (Model.L.Rows - 1) div 2;
    D := 0;
    for J := 0 to Model.L.Cols - 1 do
      if Abs(Model.L[K, J]) > D then D := Abs(Model.L[K, J]);
    for J := 0 to Model.L.Cols - 1 do
      if Abs(Model.L[K, J]) > 1e-12 * D then Inc(NZ);   { not rounding dust }

    MaxDiff := 0;
    MaxDiffG := 0;
    MaxDiffWG := 0;
    for IY := 0 to NGrid - 1 do
      for IX := 0 to NGrid - 1 do begin
        D := Abs(Cap.U[IY, IX] - FD.U[IY, IX]);
        if D > MaxDiff then MaxDiff := D;
        D := Abs(Gal.U[IY, IX] - FD.U[IY, IX]);
        if D > MaxDiffG then MaxDiffG := D;
        D := Abs(Cap.U[IY, IX] - Gal.U[IY, IX]);
        if D > MaxDiffWG then MaxDiffWG := D;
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
    if UseSem then
      L.Add('                weak  Galerkin fin.diff. spectral')
    else
      L.Add('                weak  Galerkin fin.diff.     FEM4');
    L.Add('               dense     dense     dense   sparse');
    L.Add(Format('unknowns      %6d    %6d    %6d   %6d',
      [Cap.Unknowns, Gal.Unknowns, FD.Unknowns, Fem.Unknowns]));
    L.Add(Format('nodes/equation %5d     %5d     %5d    %5d',
      [NZ, 9, 5, IfThen(UseGmsh or UseSem, Round(FemT.NonZeros / FemT.Unknowns),
        IfThen(Tri, 5, 9))]));
    L.Add(Format('solve, ms      %5d     %5d     %5d  %7.1f',
      [TSolve, TGal, TFD, FemT.SolveMs]));
    L.Add(Format('charge, top  %8.4f  %8.4f  %8.4f %8.4f',
      [Cap.QTop, Gal.QTop, FD.QTop, Fem.QTop]));
    L.Add(Format('capacitance  %8.4f  %8.4f  %8.4f %8.4f',
      [Cap.QTop / 2, Gal.QTop / 2, FD.QTop / 2, Fem.QTop / 2]));
    L.Add(Format('  ideal (width/separation) %.4f', [Ideal]));
    L.Add('  the rest is fringing, the charge on the plates''');
    L.Add('  outer faces, and the box');
    L.Add('largest difference in u:');
    L.Add(Format('  weak - finite differences      %.4f', [MaxDiff]));
    L.Add(Format('  Galerkin - finite differences  %.4f', [MaxDiffG]));
    L.Add(Format('  weak - Galerkin                %.4f', [MaxDiffWG]));
    L.Add('  (all at the plate ends, where the charge density');
    L.Add('  is singular)');
    L.Add('');
    if UseSem then begin
      L.Add(Format('SPECTRAL ELEMENTS of order %d: FEM4''s TFace_QnV1,', [SemOrder]));
      L.Add(Format('%d x %d Gauss-Lobatto nodes each; TAssembly (fixed',
        [SemOrder + 1, SemOrder + 1]));
      L.Add('nodes eliminated), TripletsToSparse, PardisoSolve');
      L.Add(Format('  %d x %d elements, %d nodes, %d non-zeros',
        [High(SM.XB), High(SM.YB), SM.NX * SM.NY, FemT.NonZeros]));
      if Graded then begin
        L.Add(Format('  graded: %d layers of lines either side of each', [SemLayers]));
        L.Add('  plate end, each 0.15 of the last; smallest');
        L.Add(Format('  element %.1e', [0.25 * Power(0.15, SemLayers)]));
      end
      else begin
        L.Add('  even mesh, elements about 0.25 across. The');
        L.Add('  charge density is singular at the plate ends,');
        L.Add('  which a polynomial cannot follow: raising the');
        L.Add('  order gains little. Try the graded mesh.');
      end;
      L.Add(Format('  assembly %.1f ms, solve %.1f ms',
        [FemT.AssembleMs, FemT.SolveMs]));
      L.Add(Format('  charge %.6f', [SM.QTop]));
      L.Add('  The plates'' potential is imposed and the charge');
      L.Add('  is the reaction at each plate node. The plots');
      L.Add('  and differences use this solution evaluated at');
      L.Add('  the grid''s nodes:');
      L.Add(Format('  largest |u_spectral - u_fd| %.4f', [MaxDiffFF]));
      L.Add('');
      L.Add('Charge against order (unknowns in brackets):');
      L.Add(' order     even mesh             graded');
      if FSemKey <> FSep.ItemIndex then begin
        FSemKey := FSep.ItemIndex;
        for G := 0 to 1 do
          for K := 0 to High(SemOrders) do begin
            SF := TSpectralCapacitor.Create(HalfSep, PlateHalfWidth, SemOrders[K],
              IfThen(G = 1, Min(SemOrders[K], 8), 0));
            try
              FSemQ[G, K] := SF.QTop;
              FSemN[G, K] := SF.Unknowns;
              FSemMs[G, K] := SF.AssembleMs + SF.SolveMs;
            finally
              SF.Free;
            end;
          end;
      end;
      for K := 0 to High(SemOrders) do
        L.Add(Format('  %3d  %9.6f (%5d)  %9.6f (%6d)', [SemOrders[K],
          FSemQ[0, K], FSemN[0, K], FSemQ[1, K], FSemN[1, K]]));
      K := High(SemOrders);
      L.Add(Format('  order %d took %.0f ms even, %.0f ms graded',
        [SemOrders[K], FSemMs[0, K], FSemMs[1, K]]));
      L.Add('  (FEM4''s square grids extrapolate to 8.311 at the');
      L.Add('  default plates)');
      L.EndUpdate;
    end
    else begin
    L.Add('FEM4: ' + ElName + ' elements, TAssembly (fixed nodes');
    L.Add('eliminated), TripletsToSparse, PardisoSolve');
    if GmshError <> '' then begin
      L.Add('  ** ' + GmshError);
      L.Add('  ** quadrilaterals used instead');
    end;
    if UseGmsh then begin
      L.Add(Format('  gmsh mesh: %d nodes, %d triangles, made in',
        [GM.NNodes, GM.NTri]));
      L.Add(Format('  %.0f ms; element size %.4f at the plate ends,',
        [GM.MeshMs, Model.Dx / 16]));
      L.Add(Format('  %.4f along the plates, %.2f far away',
        [Model.Dx / 2, 3 * Model.Dx]));
      L.Add(Format('  %d non-zeros', [FemT.NonZeros]));
    end
    else
      L.Add(Format('  %d elements, %d non-zeros',
        [IfThen(Tri, 2, 1) * (NGrid - 1) * (NGrid - 1), FemT.NonZeros]));
    L.Add(Format('  assembly %.1f ms, solve %.1f ms',
      [FemT.AssembleMs, FemT.SolveMs]));
    L.Add('  The plates'' potential is imposed and the charge');
    L.Add('  is the reaction at each plate node.');
    if UseGmsh then begin
      L.Add('  The mesh is fine only where the solution needs');
      L.Add('  it, at the plate ends. The centre line plot and');
      L.Add('  the differences use this solution interpolated');
      L.Add('  at the grid''s nodes:');
      L.Add(Format('  largest |u_FEM4 - u_fd| %.4f', [MaxDiffFF]));
    end
    else if Tri then begin
      L.Add('  Triangles on a square grid assemble to the five-');
      L.Add('  point finite difference equations exactly:');
      L.Add(Format('  largest |u_FEM4 - u_fd| %.1e', [MaxDiffFF]));
    end
    else begin
      L.Add('  The dense Galerkin column has the charge as a line');
      L.Add('  density of hats reaching a cell beyond the plate');
      L.Add('  ends, hence its larger charge. With the charge');
      L.Add(Format('  taken this way: dense Galerkin charge %.4f,',
        [Lump.QTop]));
      L.Add(Format('  largest |u - u_FEM4| %.1e', [MaxDiffFL]));
    end;
    L.Add('');
    FineKey := FSep.ItemIndex + 10 * FElType.ItemIndex
      + 100 * IfThen(UseGmsh, FGrid.ItemIndex, 0);
    if UseGmsh then begin
      L.Add('FEM4 on finer gmsh meshes (every size halved):');
      L.Add('  unknowns   charge    mesh  assembly   solve');
      if FFineKey <> FineKey then begin
        FFineKey := FineKey;
        for K := 0 to 1 do begin
          D := Model.Dx / (2 shl K);
          GF := TGmshCapacitor.Create(HalfSep, PlateHalfWidth, D / 16, D / 2, 3 * D);
          try
            FFine[K].Q := GF.QTop;
            FFine[K].T.Unknowns := GF.Unknowns;
            FFine[K].T.AssembleMs := GF.AssembleMs;
            FFine[K].T.SolveMs := GF.SolveMs;
            FFine[K].MeshMs := GF.MeshMs;
          finally
            GF.Free;
          end;
        end;
      end;
      for K := 0 to 1 do
        L.Add(Format('  %8d  %7.4f %5.0f ms %6.0f ms %4.0f ms',
          [FFine[K].T.Unknowns, FFine[K].Q, FFine[K].MeshMs,
           FFine[K].T.AssembleMs, FFine[K].T.SolveMs]));
      L.Add('  (the square grids'' charges extrapolate to 8.311');
      L.Add('  at the default plates)');
    end
    else begin
      L.Add('FEM4 on finer grids (the dense solves cannot):');
      L.Add('   grid  unknowns   charge  assembly   solve');
      if FFineKey <> FineKey then begin
        FFineKey := FineKey;
        for K := 0 to High(FineGrid) do
          FFine[K].Q := SolveFEM4(FineGrid[K], HalfSep, PlateHalfWidth, Tri,
            FFine[K].T).QTop;
      end;
      for K := 0 to High(FineGrid) do
        L.Add(Format('  %5d  %8d  %7.4f %6.0f ms %4.0f ms', [FineGrid[K],
          FFine[K].T.Unknowns, FFine[K].Q, FFine[K].T.AssembleMs,
          FFine[K].T.SolveMs]));
      { the charge falls in proportion to the grid step, which halves }
      K := High(FineGrid);
      L.Add(Format('  extrapolated to a grid step of 0: %.3f',
        [2 * FFine[K].Q - FFine[K - 1].Q]));
      L.Add(Format('  (assembly is the elements'' own Calc, %.0f',
        [1000 * FFine[K].T.AssembleMs / (IfThen(Tri, 2, 1) * Sqr(FineGrid[K] - 1.0))]));
      L.Add('  microseconds an element)');
    end;
    L.EndUpdate;
    end;

    { equipotentials }
    Pos.Count := 0;  Neg.Count := 0;  Field.Count := 0;
    Plates.Count := 0;  Box.Count := 0;
    for Lev := 1 to 9 do begin
      if OnMesh then begin
        ContourMesh(GM, 0.1 * Lev, Pos);
        ContourMesh(GM, -0.1 * Lev, Neg);
      end
      else begin
        Contour(Model, Shown.U, 0.1 * Lev, Pos);
        Contour(Model, Shown.U, -0.1 * Lev, Neg);
      end;
    end;
    { field lines: from eleven points on each face of the top plate,
      followed along E. Those from its inner face end on the bottom
      plate. Those from its outer face end on the walls, and their
      images in y = 0 are the lines from the walls to the bottom plate
      (u is odd in y). }
    if OnMesh then CurMesh := GM;
    if FField.Checked then begin
      Off := 0.3 * Model.Dx;
      for K := 0 to 10 do begin
        SeedX := -PlateHalfWidth + K * 0.1 * 2 * PlateHalfWidth;
        FieldLine(Model, Shown.U, SeedX, HalfSep - Off, HalfSep, PlateHalfWidth,
          False, Field);
        FieldLine(Model, Shown.U, SeedX, HalfSep + Off, HalfSep, PlateHalfWidth,
          False, Field);
        FieldLine(Model, Shown.U, SeedX, HalfSep + Off, HalfSep, PlateHalfWidth,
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
      FPlotU.Title := 'Equipotentials and field lines from ' + ShownName
    else
      FPlotU.Title := 'Equipotentials from ' + ShownName;
    FPlotU.XAxisTitle := 'x';
    FPlotU.YAxisTitle := 'y';
    { the grid: cell (element) edges first, so that everything else is
      drawn over them, and the nodes last, as markers }
    Mesh.Count := 0;
    Nodes.Count := 0;
    if OnMesh then begin
      if FElems.Checked then
        for K := 0 to GM.NTri - 1 do
          for J := 0 to 2 do begin
            IX := GM.Tri[K][J];
            IY := GM.Tri[K][(J + 1) mod 3];
            if IX < IY then begin          { an edge shared by two: once }
              AddPoint(Mesh, GM.X[IX], GM.Y[IX]);
              AddPoint(Mesh, GM.X[IY], GM.Y[IY]);
            end;
          end;
      if FNodes.Checked then
        for K := 0 to GM.NNodes - 1 do AddPoint(Nodes, GM.X[K], GM.Y[K]);
      ElName := Format('elements (%d gmsh triangles)', [GM.NTri]);
      NZ := GM.NNodes;
    end
    else if UseSem and (FShow.ItemIndex = 3) then begin
      if FElems.Checked then begin
        for J := 0 to High(SM.XB) do begin
          AddPoint(Mesh, SM.XB[J], -1);  AddPoint(Mesh, SM.XB[J], 1);
        end;
        for J := 0 to High(SM.YB) do begin
          AddPoint(Mesh, -1, SM.YB[J]);  AddPoint(Mesh, 1, SM.YB[J]);
        end;
      end;
      if FNodes.Checked then
        for IY := 0 to SM.NY - 1 do
          for IX := 0 to SM.NX - 1 do AddPoint(Nodes, SM.XN[IX], SM.YN[IY]);
      ElName := Format('elements (%d x %d, order %d)',
        [High(SM.XB), High(SM.YB), SemOrder]);
      NZ := SM.NX * SM.NY;
    end
    else begin
      if FElems.Checked then
        for J := 0 to NGrid - 1 do begin
          AddPoint(Mesh, Model.NodeX(J), -1);  AddPoint(Mesh, Model.NodeX(J), 1);
          AddPoint(Mesh, -1, Model.NodeX(J));  AddPoint(Mesh, 1, Model.NodeX(J));
          { the triangles' diagonals, lower left to upper right }
          if Tri and (J < NGrid - 1) then begin
            AddPoint(Mesh, Model.NodeX(J), -1);  AddPoint(Mesh, 1, -Model.NodeX(J));
            if J > 0 then begin
              AddPoint(Mesh, -1, Model.NodeX(J));  AddPoint(Mesh, -Model.NodeX(J), 1);
            end;
          end;
        end;
      if FNodes.Checked then
        for IY := 0 to NGrid - 1 do
          for IX := 0 to NGrid - 1 do
            AddPoint(Nodes, Model.NodeX(IX), Model.NodeX(IY));
      ElName := Format('elements (%d x %d cells%s)', [NGrid - 1, NGrid - 1,
        IfThen(Tri, ', two triangles each', '')]);
      NZ := NGrid * NGrid;
    end;
    if FElems.Checked then
      FPlotU.SetSeriesStyle(0, TColor($C8C8C8), 1.0, plsSolid, ElName)
    else
      FPlotU.SetSeriesStyle(0, TColor($C8C8C8), 1.0, plsSolid, '');
    FPlotU.SetSeriesStyle(1, clRed, 1.5, plsSolid, '0.1 .. 0.9');
    FPlotU.SetSeriesStyle(2, clBlue, 1.5, plsSolid, '-0.1 .. -0.9');
    FPlotU.SetSeriesStyle(3, clGreen, 1.0, plsSolid, 'electric field lines');
    FPlotU.SetSeriesStyle(4, clBlack, 5.0, plsSolid, 'plates, +1 above');
    FPlotU.SetSeriesStyle(5, clBlack, 1.5, plsSolid, 'earthed box, 0');
    if FNodes.Checked then
      FPlotU.SetSeriesStyle(6, TColor($606060), 1.0, plsNone,
        Format('nodes (%d)', [NZ]), pmsCircle, 3.0)
    else
      FPlotU.SetSeriesStyle(6, TColor($606060), 1.0, plsNone, '');
    for K := 0 to 5 do FPlotU.Series[K].Segments := True;
    ToVectors(Mesh, VX, VY);    FPlotU.SetSeriesData(0, VX, VY);
    ToVectors(Pos, VX, VY);     FPlotU.SetSeriesData(1, VX, VY);
    ToVectors(Neg, VX, VY);     FPlotU.SetSeriesData(2, VX, VY);
    ToVectors(Field, VX, VY);   FPlotU.SetSeriesData(3, VX, VY);
    ToVectors(Plates, VX, VY);  FPlotU.SetSeriesData(4, VX, VY);
    ToVectors(Box, VX, VY);     FPlotU.SetSeriesData(5, VX, VY);
    ToVectors(Nodes, VX, VY);   FPlotU.SetSeriesData(6, VX, VY);

    { the centre line }
    Mid := (NGrid - 1) div 2;
    YLine := TVMobj.Create(1, NGrid);
    UWeak := TVMobj.Create(1, NGrid);
    UFD := TVMobj.Create(1, NGrid);
    UGal := TVMobj.Create(1, NGrid);
    UFem := TVMobj.Create(1, NGrid);
    for J := 0 to NGrid - 1 do begin
      YLine[0, J] := Model.NodeX(J);
      UWeak[0, J] := Cap.U[J, Mid];
      UFD[0, J] := FD.U[J, Mid];
      UGal[0, J] := Gal.U[J, Mid];
      UFem[0, J] := Fem.U[J, Mid];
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
    FPlotC.SetSeriesStyle(2, clBlue, 1.5, plsDot, 'standard Galerkin');
    FPlotC.SetSeriesStyle(3, clGreen, 1.5, plsDot, 'uniform field');
    FPlotC.SetSeriesStyle(4, clFuchsia, 1.5, plsDash, FemName);
    FPlotC.SetSeriesData(0, YLine, UWeak);
    FPlotC.SetSeriesData(1, YLine, UFD);
    FPlotC.SetSeriesData(2, YLine, UGal);
    FPlotC.SetSeriesData(3, YIdeal, UIdeal);
    FPlotC.SetSeriesData(4, YLine, UFem);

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
    FPlotS.SetSeriesStyle(2, clBlue, 1.5, plsSolid, 'standard Galerkin', pmsSquare, 4.0);
    FPlotS.SetSeriesStyle(3, clGreen, 1.5, plsDot, 'uniform field, 2/separation');
    if UseSem then
      FPlotS.SetSeriesStyle(4, clFuchsia, 1.5, plsSolid, 'spectral elements',
        pmsDiamond, 3.0)
    else
      FPlotS.SetSeriesStyle(4, clFuchsia, 1.5, plsSolid, 'FEM4, sparse (node charge/length)',
        pmsDiamond, 5.0);
    FPlotS.SetSeriesData(0, Cap.PlateX, Cap.SigmaTop);
    FPlotS.SetSeriesData(1, FD.PlateX, FD.SigmaTop);
    FPlotS.SetSeriesData(2, Gal.PlateX, Gal.SigmaTop);
    FPlotS.SetSeriesData(3, SIdealX, SIdealY);
    FPlotS.SetSeriesData(4, Fem.PlateX, Fem.SigmaTop);
  finally
    CurMesh := nil;
    GM.Free;
    SM.Free;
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
