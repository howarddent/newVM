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

unit uhelmmain;

{*******************************************************************************

     Demo: the magnetic field of a pair of Helmholtz coils - two coaxial
     coils of 100 turns and 50 mm diameter - by finite elements with the
     FEM4 library on a gmsh unstructured mesh. The mathematics is in
     uhelmmodel.pas.

     Left: the coil separation and current, the tolerance that defines
     "uniform", the mesh fineness and the winding's cross-section, and a
     memo of figures: the field at the centre, the largest field
     anywhere, and the size of the uniform region, each beside the exact
     value from elliptic integrals.

     Centre: a section through the axis (z across, r up and, mirrored,
     down) on a TVMPlot2D: the lines of force, the windings, and in red
     the edge of the region where the field is within the tolerance of
     its value at the centre. The lines of force are contours of the
     flux function r A at values that would be equally spaced in r in a
     uniform field of the centre's strength, so even spacing means a
     uniform field.

     Right: the field along the axis, and the departure from the centre
     value along the axis and along a radius, against the exact field.

     UNIFORM REGION. The departure |B - B(centre)| / |B(centre)| (the
     vector difference) is sampled on a 161 x 321 grid over r <= radius,
     |z| <= radius. The region is the points below the tolerance that
     connect to the centre. Its length along the axis, its diameter, its
     area in the plane of the section and its volume are reported.

     The model is solved for one ampere-turn; the current only scales
     it, so changing the current or the tolerance does not re-solve.

     COMMAND LINE: --sep=<mm>, --current=<A>, --tol=<0..3> (5, 1, 0.1,
     0.01 %), --mesh=<0..3> (coarse .. very fine), --winding=<0..2> (1,
     2, 4 mm), --noflux, --elements, --nodes, --snapshot=<prefix> saves
     <prefix>_field.png, _axis.png and _uniform.png, prints the memo and
     exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, ExtCtrls, StdCtrls, Spin,
  newVM, uVMPlot2D, uhelmmodel;

const
  GridR = 160;          { the uniformity grid: 0 .. radius in GridR steps }
  GridZ = 320;          { and -radius .. radius in GridZ steps }

type
  TDevGrid = array[0..GridZ, 0..GridR] of Single;

  TRegion = record
    Length, Diameter, Area, Volume: Double;      { m, m, m^2, m^3 }
    Clipped: Boolean;        { it reaches the edge of the sampled grid }
  end;

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlotF, FPlotA, FPlotD: TVMPlot2D;
    FLeft, FRight: TPanel;
    FSep, FCurrent: TFloatSpinEdit;
    FTol, FMesh, FWinding: TComboBox;
    FFlux, FElems, FNodes: TCheckBox;
    FMemo: TMemo;
    FModel: THelmholtz;
    FKey: string;
    FExMax, FExMaxR, FExMaxZ: Double;
    FDevFem, FDevExact: TDevGrid;
    FBusy: Boolean;
    procedure AddLabel(const ACaption: string);
    function AddSpin(const ACaption, Option: string; Default, Lo, Hi, Step: Double): TFloatSpinEdit;
    function AddCombo(const Items: array of string; const Option: string;
      Default: Integer): TComboBox;
    function AddCheck(const ACaption: string; AChecked: Boolean): TCheckBox;
    procedure HelmholtzClick(Sender: TObject);
    procedure ControlChange(Sender: TObject);
    procedure RightResize(Sender: TObject);
    procedure FormResize(Sender: TObject);
    procedure Solve;
    procedure Recompute;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  CoilRadius = 0.025;                       { 50 mm diameter }
  Turns = 100;
  TolChoice: array[0..3] of Double = (0.05, 0.01, 0.001, 0.0001);
  MeshChoice: array[0..3] of Double = (2, 1, 0.5, 0.25);
  WindingChoice: array[0..2] of Double = (0.001, 0.002, 0.004);
  ViewZ = 0.075;                            { the section drawn: |z| <= }
  ViewR = 0.050;                            { and |r| <= }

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

{ a piece of line in the section, z across and r up, in mm, with its
  mirror image below the axis; left out if it leaves the view }
procedure AddPiece(var S: TSegments; R0, Z0, R1, Z1: Double);
begin
  if (Abs(Z0) > ViewZ) or (Abs(Z1) > ViewZ) or (R0 > ViewR) or (R1 > ViewR) then Exit;
  AddPoint(S, 1000 * Z0, 1000 * R0);
  AddPoint(S, 1000 * Z1, 1000 * R1);
  AddPoint(S, 1000 * Z0, -1000 * R0);
  AddPoint(S, 1000 * Z1, -1000 * R1);
end;

procedure ToVectors(const S: TSegments; out VX, VY: TVMobj);
var
  I: Integer;
begin
  VX := TVMobj.Create(1, Max(S.Count, 2));
  VY := TVMobj.Create(1, Max(S.Count, 2));
  for I := 0 to S.Count - 1 do begin
    VX[0, I] := S.X[I];
    VY[0, I] := S.Y[I];
  end;
end;

{ where a level crosses a triangle: on two edges or none }
procedure TriContour(const PR, PZ, PV: array of Double; Level: Double;
  var S: TSegments);
var
  E, F, NHit: Integer;
  HR, HZ: array[0..1] of Double;
  T: Double;
begin
  NHit := 0;
  for E := 0 to 2 do begin
    F := (E + 1) mod 3;
    if (NHit < 2) and ((PV[E] - Level) * (PV[F] - Level) < 0) then begin
      T := (Level - PV[E]) / (PV[F] - PV[E]);
      HR[NHit] := PR[E] + T * (PR[F] - PR[E]);
      HZ[NHit] := PZ[E] + T * (PZ[F] - PZ[E]);
      Inc(NHit);
    end;
  end;
  if NHit = 2 then AddPiece(S, HR[0], HZ[0], HR[1], HZ[1]);
end;

{ the region below Tol connected to the centre of a departure grid }
function UniformRegion(const Dev: TDevGrid; Tol: Double): TRegion;
var
  Seen: array of Boolean;
  Stack: array of Integer;
  Top, P, IZ, IR, K, NZ, NR, ZLo, ZHi, RHi: Integer;
  DR, DZ, RR: Double;
const
  StepZ: array[0..3] of Integer = (1, -1, 0, 0);
  StepR: array[0..3] of Integer = (0, 0, 1, -1);
begin
  DR := CoilRadius / GridR;
  DZ := 2 * CoilRadius / GridZ;
  Result.Length := 0;  Result.Diameter := 0;
  Result.Area := 0;    Result.Volume := 0;
  Result.Clipped := False;
  SetLength(Seen, (GridZ + 1) * (GridR + 1));
  SetLength(Stack, (GridZ + 1) * (GridR + 1));
  if Dev[GridZ div 2, 0] >= Tol then Exit;
  Top := 0;
  Stack[0] := (GridZ div 2) * (GridR + 1);
  Seen[Stack[0]] := True;
  ZLo := GridZ div 2;  ZHi := ZLo;  RHi := 0;
  while Top >= 0 do begin
    P := Stack[Top];
    Dec(Top);
    IZ := P div (GridR + 1);
    IR := P mod (GridR + 1);
    ZLo := Min(ZLo, IZ);  ZHi := Max(ZHi, IZ);  RHi := Max(RHi, IR);
    if (IZ = 0) or (IZ = GridZ) or (IR = GridR) then Result.Clipped := True;
    { a grid point stands for a cell dr x dz, half of one on the axis }
    RR := IR * DR;
    if IR = 0 then begin
      Result.Area := Result.Area + 0.5 * DR * DZ;
      Result.Volume := Result.Volume + Pi * Sqr(0.5 * DR) * DZ;
    end
    else begin
      Result.Area := Result.Area + DR * DZ;
      Result.Volume := Result.Volume + 2 * Pi * RR * DR * DZ;
    end;
    for K := 0 to 3 do begin
      NZ := IZ + StepZ[K];
      NR := IR + StepR[K];
      if (NZ < 0) or (NZ > GridZ) or (NR < 0) or (NR > GridR) then Continue;
      P := NZ * (GridR + 1) + NR;
      if Seen[P] or (Dev[NZ, NR] >= Tol) then Continue;
      Seen[P] := True;
      Inc(Top);
      Stack[Top] := P;
    end;
  end;
  Result.Length := (ZHi - ZLo) * DZ;
  Result.Diameter := 2 * RHi * DR;
  Result.Area := 2 * Result.Area;          { both sides of the axis }
end;

procedure TForm1.AddLabel(const ACaption: string);
var
  Lab: TLabel;
begin
  Lab := TLabel.Create(Self);
  Lab.Parent := FLeft;
  Lab.Align := alTop;
  Lab.Top := 10000;
  Lab.Caption := ACaption;
end;

function TForm1.AddSpin(const ACaption, Option: string;
  Default, Lo, Hi, Step: Double): TFloatSpinEdit;
var
  FS: TFormatSettings;
begin
  AddLabel(ACaption);
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  Result := TFloatSpinEdit.Create(Self);
  Result.Parent := FLeft;
  Result.Align := alTop;
  Result.Top := 10000;
  Result.BorderSpacing.Bottom := 6;
  Result.DecimalPlaces := 2;
  Result.MinValue := Lo;
  Result.MaxValue := Hi;
  Result.Increment := Step;
  Result.Value := EnsureRange(
    StrToFloatDef(Application.GetOptionValue(Option), Default, FS), Lo, Hi);
end;

function TForm1.AddCombo(const Items: array of string; const Option: string;
  Default: Integer): TComboBox;
var
  K: Integer;
begin
  Result := TComboBox.Create(Self);
  Result.Parent := FLeft;
  Result.Align := alTop;
  Result.Top := 10000;
  Result.BorderSpacing.Bottom := 6;
  Result.Style := csDropDownList;
  for K := 0 to High(Items) do Result.Items.Add(Items[K]);
  Result.ItemIndex := EnsureRange(
    StrToIntDef(Application.GetOptionValue(Option), Default), 0, High(Items));
end;

function TForm1.AddCheck(const ACaption: string; AChecked: Boolean): TCheckBox;
begin
  Result := TCheckBox.Create(Self);
  Result.Parent := FLeft;
  Result.Align := alTop;
  Result.Top := 10000;
  Result.BorderSpacing.Bottom := 4;
  Result.Caption := ACaption;
  Result.Checked := AChecked;
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  Btn: TButton;
begin
  FLeft := TPanel.Create(Self);
  FLeft.Parent := Self;
  FLeft.Align := alLeft;
  FLeft.Width := 400;
  FLeft.BevelOuter := bvNone;
  FLeft.BorderSpacing.Around := 6;

  AddLabel(Format('Two coils, %d turns each, 50 mm mean diameter', [Turns]));
  FSep := AddSpin('Separation of the coils'' mid planes (mm)', 'sep',
    1000 * CoilRadius, 5, 100, 0.5);
  Btn := TButton.Create(Self);
  Btn.Parent := FLeft;
  Btn.Align := alTop;
  Btn.Top := 10000;
  Btn.BorderSpacing.Bottom := 6;
  Btn.Caption := 'Helmholtz spacing: separation = radius (25 mm)';
  Btn.OnClick := @HelmholtzClick;
  FCurrent := AddSpin('Current in each turn (A)', 'current', 1, 0.01, 100, 0.1);
  FTol := AddCombo(['uniform: within 5 % of the centre field',
    'uniform: within 1 % of the centre field',
    'uniform: within 0.1 % of the centre field',
    'uniform: within 0.01 % of the centre field'], 'tol', 1);
  FMesh := AddCombo(['mesh: coarse', 'mesh: normal', 'mesh: fine',
    'mesh: very fine (a few seconds)'], 'mesh', 2);
  FWinding := AddCombo(['winding cross-section 1 x 1 mm',
    'winding cross-section 2 x 2 mm', 'winding cross-section 4 x 4 mm'],
    'winding', 1);
  FFlux := AddCheck('Lines of force', not Application.HasOption('noflux'));
  FElems := AddCheck('Show the elements', Application.HasOption('elements'));
  FNodes := AddCheck('Show the nodes', Application.HasOption('nodes'));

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
  FRight.Width := 400;
  FRight.BevelOuter := bvNone;
  FPlotA := TVMPlot2D.Create(Self);
  FPlotA.Parent := FRight;
  FPlotA.Align := alTop;
  FPlotD := TVMPlot2D.Create(Self);
  FPlotD.Parent := FRight;
  FPlotD.Align := alClient;
  FRight.OnResize := @RightResize;

  FPlotF := TVMPlot2D.Create(Self);
  FPlotF.Parent := Self;
  FPlotF.Align := alClient;

  Recompute;
  FSep.OnChange := @ControlChange;
  FCurrent.OnChange := @ControlChange;
  FTol.OnChange := @ControlChange;
  FMesh.OnChange := @ControlChange;
  FWinding.OnChange := @ControlChange;
  FFlux.OnChange := @ControlChange;
  FElems.OnChange := @ControlChange;
  FNodes.OnChange := @ControlChange;
end;

procedure TForm1.FormDestroy(Sender: TObject);
begin
  FModel.Free;
end;

procedure TForm1.HelmholtzClick(Sender: TObject);
begin
  FSep.Value := 1000 * CoilRadius;
  ControlChange(nil);
end;

procedure TForm1.RightResize(Sender: TObject);
begin
  FPlotA.Height := FRight.ClientHeight div 2;
end;

{ keep the section's z and r scales equal: its plotting area is the
  control less about 75 pixels across and 100 down, and the view is
  150 mm by 100 mm }
procedure TForm1.FormResize(Sender: TObject);
begin
  FRight.Width := Max(300, ClientWidth - FLeft.Width - 12
    - (75 + Round(ViewZ / ViewR * (ClientHeight - 100))));
end;

procedure TForm1.ControlChange(Sender: TObject);
begin
  if FBusy then Exit;
  FBusy := True;
  Screen.Cursor := crHourGlass;
  try
    Recompute;
  finally
    Screen.Cursor := crDefault;
    FBusy := False;
  end;
end;

{ mesh and solve, when the geometry or the mesh has changed, and sample
  the departure from the centre field for the model and the exact field }
procedure TForm1.Solve;
var
  Key: string;
  Sep, Wind, BR, BZ, B0, E0, PR, PZ: Double;
  IZ, IR: Integer;
begin
  Wind := WindingChoice[FWinding.ItemIndex];
  { the windings must not overlap each other }
  Sep := Max(0.001 * FSep.Value, Wind + 0.0005);
  Key := Format('%.6f %d %d', [Sep, FWinding.ItemIndex, FMesh.ItemIndex]);
  if (FModel <> nil) and (Key = FKey) then Exit;
  FreeAndNil(FModel);
  FModel := THelmholtz.Create(CoilRadius, Sep, Wind, MeshChoice[FMesh.ItemIndex]);
  FKey := Key;
  FModel.ExactMax(FExMax, FExMaxR, FExMaxZ);
  FModel.FieldAt(0, 0, BR, B0);
  FModel.ExactField(0, 0, BR, E0);
  for IZ := 0 to GridZ do
    for IR := 0 to GridR do begin
      PR := IR * CoilRadius / GridR;
      PZ := -CoilRadius + IZ * 2 * CoilRadius / GridZ;
      FModel.FieldAt(PR, PZ, BR, BZ);
      FDevFem[IZ, IR] := Hypot(BZ - B0, BR) / Abs(B0);
      FModel.ExactField(PR, PZ, BR, BZ);
      FDevExact[IZ, IR] := Hypot(BZ - E0, BR) / Abs(E0);
    end;
end;

procedure TForm1.Recompute;
const
  NAxis = 301;
  NDev = 201;
var
  M: THelmholtz;
  NI, Tol, BR, BZ, B0, E0, BMax, B, MaxR, MaxZ, AxisMax, AxisMaxZ, Lim, V: Double;
  I, J, K, T, NKeep: Integer;
  RegF, RegE: TRegion;
  Flux, Uni, Coils, Mesh, Nodes, Frame: TSegments;
  PR, PZ, PV: array[0..2] of Double;
  VX, VY, ZA, BF, BE, XD, DAF, DAE, DRF, DRE, TolX, TolP, TolM: TVMobj;
  L: TStrings;
  DR, DZ, PsiMax, Level, ZC: Double;

  function Size(const Reg: TRegion; Which: Integer): string;
  begin
    case Which of
      0: Result := Format('%7.2f', [1000 * Reg.Length]);
      1: Result := Format('%7.2f', [1000 * Reg.Diameter]);
      2: Result := Format('%7.1f', [1e6 * Reg.Area]);
    else
      Result := Format('%7.3f', [1e6 * Reg.Volume]);
    end;
    if Reg.Clipped then Result := '>' + Result else Result := ' ' + Result;
  end;

begin
  L := FMemo.Lines;
  try
    Solve;
  except
    on E: Exception do begin
      L.Text := 'The model could not be solved:' + LineEnding + E.Message;
      Exit;
    end;
  end;
  M := FModel;
  NI := Turns * FCurrent.Value;
  Tol := TolChoice[FTol.ItemIndex];
  M.FieldAt(0, 0, BR, B0);
  M.ExactField(0, 0, BR, E0);

  { the largest field anywhere (at a node: the field is linear between) }
  BMax := 0;  MaxR := 0;  MaxZ := 0;
  for I := 0 to M.NNodes - 1 do begin
    B := Hypot(M.BzN[I], M.BrN[I]);
    if B > BMax then begin
      BMax := B;
      MaxR := M.R[I];
      MaxZ := M.Z[I];
    end;
  end;

  { along the axis }
  ZA := TVMobj.Create(1, NAxis);
  BF := TVMobj.Create(1, NAxis);
  BE := TVMobj.Create(1, NAxis);
  AxisMax := 0;  AxisMaxZ := 0;
  for I := 0 to NAxis - 1 do begin
    ZC := -ViewZ + I * 2 * ViewZ / (NAxis - 1);
    ZA[0, I] := 1000 * ZC;
    M.FieldAt(0, ZC, BR, BZ);
    BF[0, I] := 1000 * NI * BZ;
    if BZ > AxisMax then begin
      AxisMax := BZ;
      AxisMaxZ := ZC;
    end;
    M.ExactField(0, ZC, BR, BZ);
    BE[0, I] := 1000 * NI * BZ;
  end;

  RegF := UniformRegion(FDevFem, Tol);
  RegE := UniformRegion(FDevExact, Tol);

  L.BeginUpdate;
  L.Clear;
  L.Add(Format('Coils: %d turns each, mean diameter %.0f mm,',
    [Turns, 2000 * M.Radius]));
  L.Add(Format('  winding %.0f x %.0f mm, mid planes %.2f mm apart',
    [1000 * M.Winding, 1000 * M.Winding, 1000 * M.Sep]));
  L.Add(Format('  (separation / radius = %.3f; Helmholtz = 1)',
    [M.Sep / M.Radius]));
  L.Add(Format('Current %.2f A: %.0f ampere-turns a coil',
    [FCurrent.Value, NI]));
  L.Add('');
  L.Add('FIELD AT THE CENTRE');
  L.Add(Format('  finite elements   %9.4f mT', [1000 * NI * B0]));
  L.Add(Format('  exact             %9.4f mT',  [1000 * NI * E0]));
  L.Add(Format('    (finite elements differ by %.3f %%)',
    [100 * (B0 - E0) / E0]));
  L.Add('  thin Helmholtz pair, (4/5)^1.5 mu0 N I / a:');
  L.Add(Format('                    %9.4f mT',
    [1000 * NI * Power(0.8, 1.5) * Mu0 / M.Radius]));
  L.Add('');
  L.Add('LARGEST FIELD');
  L.Add(Format('  on the axis       %9.4f mT at z = %.1f mm',
    [1000 * NI * AxisMax, 1000 * AxisMaxZ]));
  L.Add(Format('  anywhere, exact   %9.4f mT', [1000 * NI * FExMax]));
  L.Add(Format('    at r = %.2f mm, z = %.2f mm, on the',
    [1000 * FExMaxR, 1000 * FExMaxZ]));
  L.Add('    inner face of a winding. It depends on');
  L.Add('    the winding''s cross-section: the same');
  L.Add('    current in a smaller one gives more.');
  L.Add(Format('  finite elements   %9.4f mT  (%.1f %%)',
    [1000 * NI * BMax, 100 * (BMax - FExMax) / FExMax]));
  L.Add(Format('    at r = %.2f mm, z = %.2f mm. Low: the',
    [1000 * MaxR, 1000 * MaxZ]));
  L.Add('    field changes fast there and the nodes''');
  L.Add('    values are averages over their triangles.');
  L.Add('');
  L.Add(Format('UNIFORM REGION: within %.4g %% of the centre',
    [100 * Tol]));
  L.Add('field, |B - B(centre)| / |B(centre)|');
  L.Add('                     finite el.    exact');
  L.Add(Format('  length on the axis %s  %s mm', [Size(RegF, 0), Size(RegE, 0)]));
  L.Add(Format('  diameter           %s  %s mm', [Size(RegF, 1), Size(RegE, 1)]));
  L.Add(Format('  area of section    %s  %s mm2', [Size(RegF, 2), Size(RegE, 2)]));
  L.Add(Format('  volume             %s  %s cm3', [Size(RegF, 3), Size(RegE, 3)]));
  if RegF.Clipped or RegE.Clipped then
    L.Add('  (> : it reaches the edge of the sampled square)');
  L.Add(Format('  sampled every %.3f mm; red on the section',
    [1000 * CoilRadius / GridR]));
  L.Add('');
  L.Add('FINITE ELEMENTS (FEM4, gmsh mesh, PARDISO)');
  L.Add(Format('  %d nodes, %d triangles, %d unknowns',
    [M.NNodes, M.NTri, M.Unknowns]));
  L.Add(Format('  domain r <= %.0f mm, |z| <= %.0f mm',
    [1000 * M.Outer, 1000 * M.Outer]));
  L.Add(Format('  mesh %.0f ms, assembly %.0f ms, solve %.0f ms',
    [M.MeshMs, M.AssembleMs, M.SolveMs]));
  L.Add('  unknown u = A/r; div(r^3 grad u) = -mu0 J r^2');
  L.EndUpdate;

  { the section }
  Flux.Count := 0;  Uni.Count := 0;  Coils.Count := 0;
  Mesh.Count := 0;  Nodes.Count := 0;  Frame.Count := 0;
  if FFlux.Checked then begin
    PsiMax := 0;
    for I := 0 to M.NNodes - 1 do PsiMax := Max(PsiMax, M.Psi[I]);
    for K := 1 to 60 do begin
      { in a uniform field B0 this level would lie at r = K a/10 }
      Level := 0.5 * B0 * Sqr(K * M.Radius / 10);
      if Level >= PsiMax then Break;
      for T := 0 to M.NTri - 1 do begin
        for J := 0 to 2 do begin
          I := M.Tri[T][J];
          PR[J] := M.R[I];  PZ[J] := M.Z[I];  PV[J] := M.Psi[I];
        end;
        if (Abs(PZ[0]) > ViewZ) or (PR[0] > ViewR) then Continue;
        TriContour(PR, PZ, PV, Level, Flux);
      end;
    end;
  end;
  { the edge of the uniform region, from the sampled grid }
  DR := CoilRadius / GridR;
  DZ := 2 * CoilRadius / GridZ;
  for I := 0 to GridZ - 1 do
    for J := 0 to GridR - 1 do
      for T := 0 to 1 do begin
        PR[0] := J * DR;        PZ[0] := -CoilRadius + I * DZ;        PV[0] := FDevFem[I, J];
        PR[1] := (J + 1) * DR;  PZ[1] := -CoilRadius + (I + T) * DZ;  PV[1] := FDevFem[I + T, J + 1];
        PR[2] := (J + 1 - T) * DR;  PZ[2] := -CoilRadius + (I + 1) * DZ;
        PV[2] := FDevFem[I + 1, J + 1 - T];
        TriContour(PR, PZ, PV, Tol, Uni);
      end;
  { the windings }
  for K := 0 to 1 do begin
    if K = 0 then ZC := 0.5 * M.Sep else ZC := -0.5 * M.Sep;
    B := 0.5 * M.Winding;
    AddPiece(Coils, M.Radius - B, ZC - B, M.Radius + B, ZC - B);
    AddPiece(Coils, M.Radius + B, ZC - B, M.Radius + B, ZC + B);
    AddPiece(Coils, M.Radius + B, ZC + B, M.Radius - B, ZC + B);
    AddPiece(Coils, M.Radius - B, ZC + B, M.Radius - B, ZC - B);
  end;
  AddPiece(Frame, ViewR, -ViewZ, ViewR, ViewZ);
  AddPoint(Frame, -1000 * ViewZ, -1000 * ViewR);  AddPoint(Frame, -1000 * ViewZ, 1000 * ViewR);
  AddPoint(Frame, 1000 * ViewZ, -1000 * ViewR);   AddPoint(Frame, 1000 * ViewZ, 1000 * ViewR);
  NKeep := 0;
  if FElems.Checked then
    for T := 0 to M.NTri - 1 do
      for J := 0 to 2 do begin
        I := M.Tri[T][J];
        K := M.Tri[T][(J + 1) mod 3];
        if (I < K) or (M.R[I] = 0) or (M.R[K] = 0) then
          AddPiece(Mesh, M.R[I], M.Z[I], M.R[K], M.Z[K]);
      end;
  if FNodes.Checked then
    for I := 0 to M.NNodes - 1 do
      if (Abs(M.Z[I]) <= ViewZ) and (M.R[I] <= ViewR) then begin
        AddPoint(Nodes, 1000 * M.Z[I], 1000 * M.R[I]);
        AddPoint(Nodes, 1000 * M.Z[I], -1000 * M.R[I]);
        Inc(NKeep);
      end;

  FPlotF.ClearSeries;
  FPlotF.Title := Format('Section through the axis: %.4f mT at the centre',
    [1000 * NI * B0]);
  FPlotF.XAxisTitle := 'z along the axis (mm)';
  FPlotF.YAxisTitle := 'r (mm)';
  if FElems.Checked then
    FPlotF.SetSeriesStyle(0, TColor($C8C8C8), 1.0, plsSolid,
      Format('elements (%d triangles in all)', [M.NTri]))
  else
    FPlotF.SetSeriesStyle(0, TColor($C8C8C8), 1.0, plsSolid, '');
  FPlotF.SetSeriesStyle(1, TColor($B0B0B0), 1.0, plsSolid, '');
  if FFlux.Checked then
    FPlotF.SetSeriesStyle(2, clBlue, 1.0, plsSolid, 'lines of force')
  else
    FPlotF.SetSeriesStyle(2, clBlue, 1.0, plsSolid, '');
  FPlotF.SetSeriesStyle(3, clRed, 2.5, plsSolid,
    Format('uniform to %.4g %%', [100 * Tol]));
  FPlotF.SetSeriesStyle(4, clBlack, 3.0, plsSolid, 'windings');
  if FNodes.Checked then
    FPlotF.SetSeriesStyle(5, TColor($606060), 1.0, plsNone,
      Format('nodes (%d in all)', [M.NNodes]), pmsCircle, 3.0)
  else
    FPlotF.SetSeriesStyle(5, TColor($606060), 1.0, plsNone, '');
  for K := 0 to 4 do FPlotF.Series[K].Segments := True;
  ToVectors(Mesh, VX, VY);   FPlotF.SetSeriesData(0, VX, VY);
  ToVectors(Frame, VX, VY);  FPlotF.SetSeriesData(1, VX, VY);
  ToVectors(Flux, VX, VY);   FPlotF.SetSeriesData(2, VX, VY);
  ToVectors(Uni, VX, VY);    FPlotF.SetSeriesData(3, VX, VY);
  ToVectors(Coils, VX, VY);  FPlotF.SetSeriesData(4, VX, VY);
  ToVectors(Nodes, VX, VY);  FPlotF.SetSeriesData(5, VX, VY);

  { the field on the axis }
  FPlotA.ClearSeries;
  FPlotA.ClearXMarkers;
  FPlotA.Title := 'Field on the axis';
  FPlotA.XAxisTitle := 'z (mm); red FEM, black exact, grey the coils';
  FPlotA.YAxisTitle := 'B (mT)';
  FPlotA.SetSeriesStyle(0, clRed, 2.5, plsSolid, '');
  FPlotA.SetSeriesStyle(1, clBlack, 1.5, plsDash, '');
  FPlotA.SetSeriesData(0, ZA, BF);
  FPlotA.SetSeriesData(1, ZA, BE);
  FPlotA.AddXMarker(-500 * M.Sep, clGray, '');
  FPlotA.AddXMarker(500 * M.Sep, clGray, '');

  { the departure from the centre field along the axis and a radius, out
    to where the exact one passes five times the tolerance }
  Lim := CoilRadius;
  for I := 1 to NDev - 1 do begin
    V := I * CoilRadius / (NDev - 1);
    M.ExactField(0, V, BR, BZ);
    B := Abs(BZ - E0) / E0;
    M.ExactField(V, 0, BR, BZ);
    if Max(B, Abs(BZ - E0) / E0) > 5 * Tol then begin
      Lim := V;
      Break;
    end;
  end;
  XD := TVMobj.Create(1, NDev);
  DAF := TVMobj.Create(1, NDev);  DAE := TVMobj.Create(1, NDev);
  DRF := TVMobj.Create(1, NDev);  DRE := TVMobj.Create(1, NDev);
  for I := 0 to NDev - 1 do begin
    V := I * Lim / (NDev - 1);
    XD[0, I] := 1000 * V;
    M.FieldAt(0, V, BR, BZ);     DAF[0, I] := 100 * (BZ - B0) / B0;
    M.ExactField(0, V, BR, BZ);  DAE[0, I] := 100 * (BZ - E0) / E0;
    M.FieldAt(V, 0, BR, BZ);     DRF[0, I] := 100 * (BZ - B0) / B0;
    M.ExactField(V, 0, BR, BZ);  DRE[0, I] := 100 * (BZ - E0) / E0;
  end;
  TolX := TVMobj.Create(1, 2);
  TolP := TVMobj.Create(1, 2);
  TolM := TVMobj.Create(1, 2);
  TolX[0, 1] := 1000 * Lim;
  TolP[0, 0] := 100 * Tol;   TolP[0, 1] := 100 * Tol;
  TolM[0, 0] := -100 * Tol;  TolM[0, 1] := -100 * Tol;
  FPlotD.ClearSeries;
  FPlotD.Title := 'Departure of B_z from its centre value';
  FPlotD.XAxisTitle := 'distance from the centre (mm)';
  FPlotD.YAxisTitle := 'per cent';
  FPlotD.LegendCorner := lcBottomLeft;
  FPlotD.SetSeriesStyle(0, clRed, 2.5, plsSolid, 'along the axis');
  FPlotD.SetSeriesStyle(1, clBlack, 1.5, plsDash, '  exact');
  FPlotD.SetSeriesStyle(2, clBlue, 2.5, plsSolid, 'along a radius');
  FPlotD.SetSeriesStyle(3, clBlack, 1.5, plsDot, '  exact');
  FPlotD.SetSeriesStyle(4, clGreen, 1.0, plsSolid, 'tolerance');
  FPlotD.SetSeriesStyle(5, clGreen, 1.0, plsSolid, '');
  FPlotD.SetSeriesData(0, XD, DAF);
  FPlotD.SetSeriesData(1, XD, DAE);
  FPlotD.SetSeriesData(2, XD, DRF);
  FPlotD.SetSeriesData(3, XD, DRE);
  FPlotD.SetSeriesData(4, TolX, TolP);
  FPlotD.SetSeriesData(5, TolX, TolM);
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

  procedure Save(Plot: TVMPlot2D; const FileName: string);
  begin
    if Plot.SaveToPNG(FileName) then
      WriteLn('saved ', FileName)
    else begin
      WriteLn(StdErr, 'could not save ', FileName);
      ExitCode := 1;
    end;
  end;

begin
  Application.ProcessMessages;   // let the plots get a first real paint
  Prefix := Application.GetOptionValue('snapshot');
  Save(FPlotF, Prefix + '_field.png');
  Save(FPlotA, Prefix + '_axis.png');
  Save(FPlotD, Prefix + '_uniform.png');
  WriteLn(FMemo.Lines.Text);
  Application.Terminate;
end;

end.
