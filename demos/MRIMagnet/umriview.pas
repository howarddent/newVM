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

unit umriview;

{*******************************************************************************

     An OpenGL picture of an MRI magnet's stray field (umrimodel.pas):

       - the magnet: its coils (copper; shield coils, which carry the
         reverse current, blue), inside a cryostat drawn as a shell
         with a quarter cut away, and the gradient and body coil tube
         when the patient bore is narrower than the cryostat's;
       - the surfaces of constant field strength at the safety level
         (0.5 or 0.9 mT), 3 mT and 30 mT, translucent, each the curve
         |B| = level in the (r, z) half plane turned about the axis;
       - with "cut away", the quarter of everything above the axis and
         towards the viewer removed, and the field strength painted on
         the two faces that exposes, inside the safety surface;
       - lines of force in the vertical plane through the axis;
       - a floor at a given depth below the axis, coloured by the field
         strength on it, with the same three levels as lines and a 1 m
         grid (heavier every 5 m); the surfaces are cut off at it;
       - a 1.8 m figure standing on the floor abreast of the magnet's
         centre, just far enough out that no part of it is inside the
         safety surface (which is widest at the axis's height, not at
         the floor).

     The axis of the magnet is the world's X; Y is up. The field is
     sampled once from the model on an even (r, z) grid (FieldAt), and
     everything drawn is taken from that grid: the curves by marching
     squares on log10 |B|.

     Drag turns the picture, the wheel zooms.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Controls, Graphics, GL, GLU, OpenGLContext, uVMGLControl,
  IntfGraphics, FPImage, FPWritePNG, umrimodel;

const
  MRILevelCount = 3;

type
  TMRISeg = record
    A0, A1, B0, B1: Single;       { the two ends, in grid units (col, row) }
  end;
  TMRISegArray = array of TMRISeg;

  { TMRIView }
  TMRIView = class(TVMGLControl)  // not TOpenGLControl: see Graphs/uVMGLControl.pas (Cocoa paint leak)
  private
    FModel: TMRIMagnet;
    FLevels: array[0..MRILevelCount - 1] of Double;
    FExt, FH: Double;
    FNG: Integer;
    FLogB, FPsiG: array of Single;
    FDepth: Double;
    FShowFloor, FCutAway, FShowSection, FShowLines, FShowFigure,
      FShowSurfaces: Boolean;
    FYaw, FPitch, FDist: Double;
    FDown: Boolean;
    FLastX, FLastY: Integer;
    FListBase: GLuint;
    FHaveLists, FDirty: Boolean;
    function GridLog(PR, PZ: Double): Double;
    function March(const V: array of Single; NCols, NRows: Integer;
      Lev: Single): TMRISegArray;
    procedure SampleField;
    procedure BuildLists;
    procedure BuildFloor;
    procedure BuildSection;
    procedure BuildLines;
    procedure BuildMagnet;
    procedure BuildFigure;
    procedure BuildSurface(Index: Integer);
    procedure Ring(RA, RB, ZA, ZB, Phi0, Phi1: Double);
    procedure Ball(CX, CY, CZ, Rad: Double);
    procedure SetOpt(Index: Integer; Value: Boolean);
    function GetOpt(Index: Integer): Boolean;
    procedure SetDepth(Value: Double);
    function RenderScene: Boolean;
  protected
    procedure MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    procedure MouseMove(Shift: TShiftState; X, Y: Integer); override;
    procedure MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    function DoMouseWheel(Shift: TShiftState; WheelDelta: Integer;
      MousePos: TPoint): Boolean; override;
  public
    constructor Create(TheOwner: TComponent); override;
    destructor Destroy; override;
    procedure Paint; override;
    { the model stays the caller's; Level is the safety level, tesla }
    procedure SetModel(M: TMRIMagnet; Level: Double);
    procedure ResetView;
    procedure SetView(Yaw, Pitch, Zoom: Double);
    function SaveToPNG(const FileName: string): Boolean;
    property Extent: Double read FExt;
    property FloorDepth: Double read FDepth write SetDepth;
    property ShowFloor: Boolean index 0 read GetOpt write SetOpt;
    property CutAway: Boolean index 1 read GetOpt write SetOpt;
    property ShowSection: Boolean index 2 read GetOpt write SetOpt;
    property ShowLines: Boolean index 3 read GetOpt write SetOpt;
    property ShowFigure: Boolean index 4 read GetOpt write SetOpt;
    property ShowSurfaces: Boolean index 5 read GetOpt write SetOpt;
  end;

{ the colour for a field strength B (tesla) when the safety level is
  Level: greens below it, yellow at it, through orange and red to dark
  violet at 3 T }
procedure FieldColour(B, Level: Double; out CR, CG, CB: Single);

implementation

const
  ListFloor = 0;
  ListSection = 1;
  ListLines = 2;
  ListMagnet = 3;
  ListFigure = 4;
  ListSurface = 5;
  ListCount = ListSurface + MRILevelCount;
  AzStep = 5;                     { degrees }

procedure FieldColour(B, Level: Double; out CR, CG, CB: Single);
const
  Stops: array[0..4, 0..2] of Single = (
    (1.00, 0.93, 0.45), (1.00, 0.62, 0.15), (0.88, 0.22, 0.15),
    (0.58, 0.10, 0.42), (0.22, 0.08, 0.40));
var
  T, F: Double;
  K: Integer;
begin
  if B < 1e-12 then B := 1e-12;
  if B < Level then begin
    T := EnsureRange(Log10(Level / B), 0, 1);
    CR := 0.60 + 0.24 * T;
    CG := 0.80 + 0.11 * T;
    CB := 0.60 + 0.24 * T;
  end
  else begin
    T := EnsureRange(Log10(B / Level) / Log10(3.0 / Level), 0, 1) * 4;
    K := Min(Trunc(T), 3);
    F := T - K;
    CR := Stops[K, 0] + F * (Stops[K + 1, 0] - Stops[K, 0]);
    CG := Stops[K, 1] + F * (Stops[K + 1, 1] - Stops[K, 1]);
    CB := Stops[K, 2] + F * (Stops[K + 1, 2] - Stops[K, 2]);
  end;
end;

{ TMRIView }

constructor TMRIView.Create(TheOwner: TComponent);
begin
  inherited Create(TheOwner);
  FDepth := 1.0;
  FShowFloor := True;
  FCutAway := True;
  FShowSection := True;
  FShowLines := True;
  FShowFigure := True;
  FShowSurfaces := True;
  FExt := 10;
  ResetView;
end;

destructor TMRIView.Destroy;
begin
  if FHaveLists and HandleAllocated and MakeCurrent then
    glDeleteLists(FListBase, ListCount);
  inherited Destroy;
end;

procedure TMRIView.ResetView;
begin
  FYaw := -32;
  FPitch := 24;
  FDist := 1;
  Invalidate;
end;

procedure TMRIView.SetView(Yaw, Pitch, Zoom: Double);
begin
  FYaw := Yaw;
  FPitch := Pitch;
  FDist := Zoom;
  Invalidate;
end;

function TMRIView.GetOpt(Index: Integer): Boolean;
begin
  case Index of
    0: Result := FShowFloor;
    1: Result := FCutAway;
    2: Result := FShowSection;
    3: Result := FShowLines;
    4: Result := FShowFigure;
  else
    Result := FShowSurfaces;
  end;
end;

procedure TMRIView.SetOpt(Index: Integer; Value: Boolean);
begin
  case Index of
    0: FShowFloor := Value;
    1: FCutAway := Value;
    2: FShowSection := Value;
    3: FShowLines := Value;
    4: FShowFigure := Value;
  else
    FShowSurfaces := Value;
  end;
  FDirty := True;
  Invalidate;
end;

procedure TMRIView.SetDepth(Value: Double);
begin
  FDepth := Value;
  FDirty := True;
  Invalidate;
end;

procedure TMRIView.SetModel(M: TMRIMagnet; Level: Double);
begin
  FModel := M;
  FLevels[0] := Level;
  FLevels[1] := 3e-3;
  FLevels[2] := 30e-3;
  if FModel <> nil then SampleField;
  FDirty := True;
  Invalidate;
end;

{ the field on an even grid over 0 <= r <= Ext, |z| <= Ext; row j is
  z = (j - NG) h, column i is r = i h }
procedure TMRIView.SampleField;
var
  I, J: Integer;
  BR, BZ, V, P: Double;
begin
  V := Max(FModel.Reach(FLevels[0], 0), FModel.Reach(FLevels[0], 0.5 * Pi));
  FExt := Max(3, Ceil(1.25 * V * 2) / 2);
  if FExt > 0.9 * FModel.Outer then FExt := 0.9 * FModel.Outer;
  FNG := 240;
  FH := FExt / FNG;
  SetLength(FLogB, (2 * FNG + 1) * (FNG + 1));
  SetLength(FPsiG, (2 * FNG + 1) * (FNG + 1));
  for J := 0 to FNG do
    for I := 0 to FNG do begin
      FModel.FieldAt(I * FH, J * FH, BR, BZ);
      V := Log10(Max(Hypot(BR, BZ), 1e-12));
      P := Sqr(I * FH) * FModel.UAt(I * FH, J * FH);
      FLogB[(FNG + J) * (FNG + 1) + I] := V;
      FLogB[(FNG - J) * (FNG + 1) + I] := V;
      FPsiG[(FNG + J) * (FNG + 1) + I] := P;
      FPsiG[(FNG - J) * (FNG + 1) + I] := P;
    end;
end;

{ log10 |B| from the grid, bilinear }
function TMRIView.GridLog(PR, PZ: Double): Double;
var
  X, Y, FX, FY: Double;
  I, J, K: Integer;
begin
  X := EnsureRange(Abs(PR) / FH, 0, FNG - 1e-6);
  Y := EnsureRange(PZ / FH + FNG, 0, 2 * FNG - 1e-6);
  I := Trunc(X);
  J := Trunc(Y);
  FX := X - I;
  FY := Y - J;
  K := J * (FNG + 1) + I;
  Result := (1 - FY) * ((1 - FX) * FLogB[K] + FX * FLogB[K + 1])
    + FY * ((1 - FX) * FLogB[K + FNG + 1] + FX * FLogB[K + FNG + 2]);
end;

{ marching squares: the pieces of the curve V = Lev on a grid of NRows
  rows of NCols values }
function TMRIView.March(const V: array of Single; NCols, NRows: Integer;
  Lev: Single): TMRISegArray;
var
  I, J, N, Cnt, K: Integer;
  C: array[0..3] of Single;
  PX, PY: array[0..3] of Single;

  procedure Cross(VA, VB, XA, YA, XB, YB: Single);
  var
    T: Single;
  begin
    if (VA >= Lev) = (VB >= Lev) then Exit;
    T := (Lev - VA) / (VB - VA);
    PX[Cnt] := XA + T * (XB - XA);
    PY[Cnt] := YA + T * (YB - YA);
    Inc(Cnt);
  end;

begin
  SetLength(Result, 1024);
  N := 0;
  for J := 0 to NRows - 2 do
    for I := 0 to NCols - 2 do begin
      C[0] := V[J * NCols + I];
      C[1] := V[J * NCols + I + 1];
      C[2] := V[(J + 1) * NCols + I + 1];
      C[3] := V[(J + 1) * NCols + I];
      Cnt := 0;
      Cross(C[0], C[1], I, J, I + 1, J);
      Cross(C[1], C[2], I + 1, J, I + 1, J + 1);
      Cross(C[2], C[3], I + 1, J + 1, I, J + 1);
      Cross(C[3], C[0], I, J + 1, I, J);
      K := 0;
      while K + 1 < Cnt do begin
        if N = Length(Result) then SetLength(Result, 2 * N);
        Result[N].A0 := PX[K];
        Result[N].A1 := PY[K];
        Result[N].B0 := PX[K + 1];
        Result[N].B1 := PY[K + 1];
        Inc(N);
        Inc(K, 2);
      end;
    end;
  SetLength(Result, N);
end;

{ a ring of rectangular cross-section RA..RB by ZA..ZB about the axis,
  from azimuth Phi0 to Phi1 (degrees), with its cut faces when it is not
  the whole turn }
procedure TMRIView.Ring(RA, RB, ZA, ZB, Phi0, Phi1: Double);
var
  K, N: Integer;
  A, C, S: Double;
  Whole: Boolean;

  procedure Face(Phi, Sgn: Double);
  begin
    C := Cos(DegToRad(Phi));
    S := Sin(DegToRad(Phi));
    glBegin(GL_QUADS);
    glNormal3d(0, -Sgn * S, Sgn * C);
    glVertex3d(ZA, RA * C, RA * S);
    glVertex3d(ZB, RA * C, RA * S);
    glVertex3d(ZB, RB * C, RB * S);
    glVertex3d(ZA, RB * C, RB * S);
    glEnd;
  end;

begin
  Whole := Phi1 - Phi0 >= 359.9;
  N := Max(1, Round((Phi1 - Phi0) / AzStep));
  { outer and inner faces }
  glBegin(GL_QUAD_STRIP);
  for K := 0 to N do begin
    A := DegToRad(Phi0 + (Phi1 - Phi0) * K / N);
    C := Cos(A);  S := Sin(A);
    glNormal3d(0, C, S);
    glVertex3d(ZA, RB * C, RB * S);
    glVertex3d(ZB, RB * C, RB * S);
  end;
  glEnd;
  if RA > 0 then begin
    glBegin(GL_QUAD_STRIP);
    for K := 0 to N do begin
      A := DegToRad(Phi0 + (Phi1 - Phi0) * K / N);
      C := Cos(A);  S := Sin(A);
      glNormal3d(0, -C, -S);
      glVertex3d(ZA, RA * C, RA * S);
      glVertex3d(ZB, RA * C, RA * S);
    end;
    glEnd;
  end;
  { the two ends }
  glBegin(GL_QUAD_STRIP);
  glNormal3d(-1, 0, 0);
  for K := 0 to N do begin
    A := DegToRad(Phi0 + (Phi1 - Phi0) * K / N);
    C := Cos(A);  S := Sin(A);
    glVertex3d(ZA, RA * C, RA * S);
    glVertex3d(ZA, RB * C, RB * S);
  end;
  glEnd;
  glBegin(GL_QUAD_STRIP);
  glNormal3d(1, 0, 0);
  for K := 0 to N do begin
    A := DegToRad(Phi0 + (Phi1 - Phi0) * K / N);
    C := Cos(A);  S := Sin(A);
    glVertex3d(ZB, RA * C, RA * S);
    glVertex3d(ZB, RB * C, RB * S);
  end;
  glEnd;
  if not Whole then begin
    Face(Phi0, -1);
    Face(Phi1, 1);
  end;
end;

procedure TMRIView.Ball(CX, CY, CZ, Rad: Double);
var
  I, J: Integer;
  T0, T1, P: Double;
begin
  for I := 0 to 11 do begin
    T0 := Pi * (I / 12 - 0.5);
    T1 := Pi * ((I + 1) / 12 - 0.5);
    glBegin(GL_QUAD_STRIP);
    for J := 0 to 24 do begin
      P := 2 * Pi * J / 24;
      glNormal3d(Cos(T1) * Cos(P), Sin(T1), Cos(T1) * Sin(P));
      glVertex3d(CX + Rad * Cos(T1) * Cos(P), CY + Rad * Sin(T1), CZ + Rad * Cos(T1) * Sin(P));
      glNormal3d(Cos(T0) * Cos(P), Sin(T0), Cos(T0) * Sin(P));
      glVertex3d(CX + Rad * Cos(T0) * Cos(P), CY + Rad * Sin(T0), CZ + Rad * Cos(T0) * Sin(P));
    end;
    glEnd;
  end;
end;

procedure TMRIView.BuildFloor;
const
  NF = 200;
var
  Vals: array of Single;
  I, J, L, M: Integer;
  HF, X, Zw, Y: Double;
  CR, CG, CB: Single;
  Segs: TMRISegArray;

  procedure Vertex(QI, QJ: Integer);
  begin
    FieldColour(Power(10, Vals[QJ * (NF + 1) + QI]), FLevels[0], CR, CG, CB);
    glColor3f(CR, CG, CB);
    glVertex3d(-FExt + QI * HF, Y, -FExt + QJ * HF);
  end;

begin
  if not FShowFloor then Exit;
  HF := 2 * FExt / NF;
  Y := -FDepth;
  SetLength(Vals, (NF + 1) * (NF + 1));
  for J := 0 to NF do
    for I := 0 to NF do begin
      X := -FExt + I * HF;
      Zw := -FExt + J * HF;
      Vals[J * (NF + 1) + I] := GridLog(Hypot(Zw, FDepth), X);
    end;
  glEnable(GL_POLYGON_OFFSET_FILL);
  glPolygonOffset(1, 1);
  for J := 0 to NF - 1 do begin
    glBegin(GL_QUAD_STRIP);
    for I := 0 to NF do begin
      Vertex(I, J + 1);
      Vertex(I, J);
    end;
    glEnd;
  end;
  glDisable(GL_POLYGON_OFFSET_FILL);
  { a 1 m grid, heavier every 5 m }
  M := Trunc(FExt);
  for L := 0 to 1 do begin
    if L = 0 then begin
      glLineWidth(1);
      glColor4f(0, 0, 0, 0.10);
    end
    else begin
      glLineWidth(1.5);
      glColor4f(0, 0, 0, 0.28);
    end;
    glBegin(GL_LINES);
    for I := -M to M do
      if (L = 0) xor (I mod 5 = 0) then begin
        glVertex3d(I, Y, -FExt);  glVertex3d(I, Y, FExt);
        glVertex3d(-FExt, Y, I);  glVertex3d(FExt, Y, I);
      end;
    glEnd;
  end;
  { the levels }
  for L := 0 to MRILevelCount - 1 do begin
    Segs := March(Vals, NF + 1, NF + 1, Log10(FLevels[L]));
    if L = 0 then begin
      glLineWidth(3);
      glColor3f(0.75, 0.05, 0.05);
    end
    else begin
      glLineWidth(1.5);
      glColor3f(0.25, 0.1, 0.1);
    end;
    glBegin(GL_LINES);
    for I := 0 to High(Segs) do begin
      glVertex3d(-FExt + Segs[I].A0 * HF, Y, -FExt + Segs[I].A1 * HF);
      glVertex3d(-FExt + Segs[I].B0 * HF, Y, -FExt + Segs[I].B1 * HF);
    end;
    glEnd;
  end;
  glLineWidth(1);
end;

{ the field strength on the two faces the cut exposes, inside the
  safety surface: the vertical one (Y = r, world Z = 0) and the level
  one (Y = 0, world Z = r) }
procedure TMRIView.BuildSection;
var
  I, J, K, Side, L: Integer;
  Lev: Single;
  CR, CG, CB: Single;
  Segs: TMRISegArray;

  procedure Vertex(QI, QJ: Integer);
  begin
    FieldColour(Power(10, FLogB[QJ * (FNG + 1) + QI]), FLevels[0], CR, CG, CB);
    glColor3f(CR, CG, CB);
    if Side = 0 then glVertex3d((QJ - FNG) * FH, QI * FH, 0)
    else glVertex3d((QJ - FNG) * FH, 0, QI * FH);
  end;

  procedure Pt(C0, C1: Single);
  begin
    if Side = 0 then glVertex3d((C1 - FNG) * FH, C0 * FH, 0.003 * FExt)
    else glVertex3d((C1 - FNG) * FH, 0.003 * FExt, C0 * FH);
  end;

begin
  if not (FCutAway and FShowSection) then Exit;
  Lev := Log10(FLevels[0]);
  for Side := 0 to 1 do begin
    { behind the magnet's own cut faces, which are in the same planes }
    glEnable(GL_POLYGON_OFFSET_FILL);
    glPolygonOffset(2, 2);
    glBegin(GL_QUADS);
    for J := 0 to 2 * FNG - 1 do
      for I := 0 to FNG - 1 do begin
        K := J * (FNG + 1) + I;
        if (FLogB[K] >= Lev) and (FLogB[K + 1] >= Lev)
          and (FLogB[K + FNG + 1] >= Lev) and (FLogB[K + FNG + 2] >= Lev) then begin
          Vertex(I, J);
          Vertex(I + 1, J);
          Vertex(I + 1, J + 1);
          Vertex(I, J + 1);
        end;
      end;
    glEnd;
    glDisable(GL_POLYGON_OFFSET_FILL);
    { the levels' own curves on the face }
    for L := 0 to MRILevelCount - 1 do begin
      Segs := March(FLogB, FNG + 1, 2 * FNG + 1, Log10(FLevels[L]));
      if L = 0 then begin
        glLineWidth(3);
        glColor3f(0.75, 0.05, 0.05);
      end
      else begin
        glLineWidth(1.5);
        glColor3f(0.25, 0.1, 0.1);
      end;
      glBegin(GL_LINES);
      for I := 0 to High(Segs) do begin
        Pt(Segs[I].A0, Segs[I].A1);
        Pt(Segs[I].B0, Segs[I].B1);
      end;
      glEnd;
    end;
  end;
  glLineWidth(1);
end;

{ lines of force in the vertical plane through the axis, above it:
  curves of constant flux function, at the values that are evenly
  spaced across the bore at the centre }
procedure TMRIView.BuildLines;
const
  NLines = 6;
var
  K, I: Integer;
  RK, Off: Double;
  Segs: TMRISegArray;
begin
  if not FShowLines then Exit;
  Off := 0.004 * FExt;
  glLineWidth(1.2);
  glColor4f(0.1, 0.1, 0.25, 0.75);
  glBegin(GL_LINES);
  for K := 1 to NLines do begin
    RK := FModel.CoilRadius * (K - 0.5) / NLines;
    Segs := March(FPsiG, FNG + 1, 2 * FNG + 1, RK * RK * FModel.UAt(RK, 0));
    for I := 0 to High(Segs) do begin
      glVertex3d((Segs[I].A1 - FNG) * FH, Segs[I].A0 * FH, Off);
      glVertex3d((Segs[I].B1 - FNG) * FH, Segs[I].B0 * FH, Off);
    end;
  end;
  glEnd;
  glLineWidth(1);
end;

procedure TMRIView.BuildMagnet;
var
  W: Integer;
  RC, HC, RI, P0, P1: Double;
begin
  if FCutAway then begin
    P0 := 90;  P1 := 360;
  end
  else begin
    P0 := 0;  P1 := 360;
  end;
  { the coils: the main ones whole, shield coils (reverse current) cut
    like the cryostat so that they do not hide the main ones }
  for W := 0 to High(FModel.Windings) do
    with FModel.Windings[W] do
      if J > 0 then begin
        glColor3f(0.85, 0.50, 0.22);
        Ring(R1, R2, Z1, Z2, 0, 360);
      end
      else begin
        glColor3f(0.35, 0.55, 0.80);
        Ring(R1, R2, Z1, Z2, P0, P1);
      end;
  { the cryostat: a shell round them }
  RC := FModel.CryoR2;
  HC := FModel.CryoHalfLen;
  RI := FModel.CryoR1;
  glColor3f(0.82, 0.84, 0.88);
  Ring(RC - 0.02, RC, -HC, HC, P0, P1);
  Ring(RI, RI + 0.015, -HC, HC, P0, P1);
  Ring(RI, RC, -HC, -HC + 0.02, P0, P1);
  Ring(RI, RC, HC - 0.02, HC, P0, P1);
  { what narrows the warm bore to the patient's: gradient and body coils }
  if FModel.BoreRadius < RI - 0.03 then begin
    glColor3f(0.62, 0.64, 0.68);
    Ring(FModel.BoreRadius, RI - 0.01, -0.85 * HC, 0.85 * HC, P0, P1);
  end;
end;

{ someone 1.8 m tall on the floor at the safety line, abreast of the
  magnet's centre on the viewer's side }
procedure TMRIView.BuildFigure;
var
  D, Y0: Double;
  K: Integer;
  A, C, S: Double;
begin
  if not (FShowFigure and FShowFloor) then Exit;
  { far enough out that no part of the figure is inside the surface }
  D := 0;
  for K := 0 to 18 do
    D := Max(D, FModel.FloorReach(FLevels[0], Abs(FDepth - 0.1 * K), True));
  if (D <= 0) or (D > FExt) then Exit;
  Y0 := -FDepth;
  glColor3f(0.20, 0.45, 0.95);
  { body: a cone-ish column }
  glBegin(GL_QUAD_STRIP);
  for K := 0 to 24 do begin
    A := 2 * Pi * K / 24;
    C := Cos(A);  S := Sin(A);
    glNormal3d(C, 0.1, S);
    glVertex3d(0.20 * C, Y0 + 1.52, D + 0.13 * S);
    glVertex3d(0.14 * C, Y0, D + 0.10 * S);
  end;
  glEnd;
  glBegin(GL_TRIANGLE_FAN);
  glNormal3d(0, 1, 0);
  glVertex3d(0, Y0 + 1.56, D);
  for K := 0 to 24 do begin
    A := -2 * Pi * K / 24;
    glVertex3d(0.20 * Cos(A), Y0 + 1.52, D + 0.13 * Sin(A));
  end;
  glEnd;
  Ball(0, Y0 + 1.68, D, 0.12);
end;

{ the surface |B| = level: each piece of the curve in the (r, z) half
  plane turned about the axis }
procedure TMRIView.BuildSurface(Index: Integer);
var
  Segs: TMRISegArray;
  I, K, N: Integer;
  P0, P1, A0, A1, C0, S0, C1, S1: Double;
  RA, ZA, RB, ZB, GR, GZ, NR, NZ, D, E: Double;
  CR, CG, CB: Single;
  Flip: Boolean;
  Alpha: Single;
begin
  if not FShowSurfaces then Exit;
  if FCutAway then begin
    P0 := 90;  P1 := 360;
  end
  else begin
    P0 := 0;  P1 := 360;
  end;
  N := Round((P1 - P0) / AzStep);
  FieldColour(FLevels[Index] * 1.0001, FLevels[0], CR, CG, CB);
  case Index of
    0: Alpha := 0.38;
    1: Alpha := 0.50;
  else
    Alpha := 0.65;
  end;
  glColor4f(CR, CG, CB, Alpha);
  Segs := March(FLogB, FNG + 1, 2 * FNG + 1, Log10(FLevels[Index]));
  E := 0.5 * FH;
  glBegin(GL_QUADS);
  for I := 0 to High(Segs) do begin
    RA := Segs[I].A0 * FH;  ZA := (Segs[I].A1 - FNG) * FH;
    RB := Segs[I].B0 * FH;  ZB := (Segs[I].B1 - FNG) * FH;
    { outwards is down the gradient of the field strength }
    D := 0.5 * (RA + RB);
    GR := GridLog(D + E, 0.5 * (ZA + ZB)) - GridLog(Max(D - E, 0), 0.5 * (ZA + ZB));
    GZ := GridLog(D, 0.5 * (ZA + ZB) + E) - GridLog(D, 0.5 * (ZA + ZB) - E);
    { the normal is square to the piece, on the outward side }
    NR := ZB - ZA;
    NZ := -(RB - RA);
    D := Hypot(NR, NZ);
    if D < 1e-12 then Continue;
    NR := NR / D;
    NZ := NZ / D;
    Flip := NR * GR + NZ * GZ > 0;
    if Flip then begin
      NR := -NR;
      NZ := -NZ;
    end;
    for K := 0 to N - 1 do begin
      A0 := DegToRad(P0 + (P1 - P0) * K / N);
      A1 := DegToRad(P0 + (P1 - P0) * (K + 1) / N);
      C0 := Cos(A0);  S0 := Sin(A0);
      C1 := Cos(A1);  S1 := Sin(A1);
      { anticlockwise seen from outside }
      if Flip then begin
        glNormal3d(NZ, NR * C0, NR * S0);
        glVertex3d(ZA, RA * C0, RA * S0);
        glVertex3d(ZB, RB * C0, RB * S0);
        glNormal3d(NZ, NR * C1, NR * S1);
        glVertex3d(ZB, RB * C1, RB * S1);
        glVertex3d(ZA, RA * C1, RA * S1);
      end
      else begin
        glNormal3d(NZ, NR * C0, NR * S0);
        glVertex3d(ZB, RB * C0, RB * S0);
        glVertex3d(ZA, RA * C0, RA * S0);
        glNormal3d(NZ, NR * C1, NR * S1);
        glVertex3d(ZA, RA * C1, RA * S1);
        glVertex3d(ZB, RB * C1, RB * S1);
      end;
    end;
  end;
  glEnd;
end;

procedure TMRIView.BuildLists;
var
  L: Integer;
begin
  if not FHaveLists then begin
    FListBase := glGenLists(ListCount);
    FHaveLists := True;
  end;
  glNewList(FListBase + ListFloor, GL_COMPILE);    BuildFloor;    glEndList;
  glNewList(FListBase + ListSection, GL_COMPILE);  BuildSection;  glEndList;
  glNewList(FListBase + ListLines, GL_COMPILE);    BuildLines;    glEndList;
  glNewList(FListBase + ListMagnet, GL_COMPILE);   BuildMagnet;   glEndList;
  glNewList(FListBase + ListFigure, GL_COMPILE);   BuildFigure;   glEndList;
  for L := 0 to MRILevelCount - 1 do begin
    glNewList(FListBase + ListSurface + L, GL_COMPILE);
    BuildSurface(L);
    glEndList;
  end;
  FDirty := False;
end;

function TMRIView.RenderScene: Boolean;
const
  LightPos: array[0..3] of GLfloat = (0.35, 0.55, 0.75, 0);
  Ambient: array[0..3] of GLfloat = (0.42, 0.42, 0.42, 1);
  Diffuse: array[0..3] of GLfloat = (0.75, 0.75, 0.75, 1);
var
  Plane: array[0..3] of GLdouble;
  L: Integer;
  D: Double;
begin
  Result := False;
  if (Width < 2) or (Height < 2) then Exit;
  glViewport(0, 0, Width, Height);
  glClearColor(0.95, 0.96, 0.98, 1);
  glClear(GL_COLOR_BUFFER_BIT or GL_DEPTH_BUFFER_BIT);
  if FModel = nil then Exit(True);
  if FDirty or not FHaveLists then BuildLists;

  D := 4.3 * FExt * FDist;
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity;
  gluPerspective(30, Width / Height, 0.05 * D, 4 * D + 4 * FExt);
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity;
  glLightfv(GL_LIGHT0, GL_POSITION, @LightPos[0]);
  glLightfv(GL_LIGHT0, GL_DIFFUSE, @Diffuse[0]);
  glLightModelfv(GL_LIGHT_MODEL_AMBIENT, @Ambient[0]);
  glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, 1);
  glTranslated(0, 0, -D);
  glRotated(FPitch, 1, 0, 0);
  glRotated(FYaw, 0, 1, 0);
  glTranslated(0, -0.12 * FExt, 0);

  glEnable(GL_DEPTH_TEST);
  glDepthFunc(GL_LEQUAL);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glEnable(GL_LINE_SMOOTH);
  glEnable(GL_NORMALIZE);
  glShadeModel(GL_SMOOTH);
  glDisable(GL_CULL_FACE);

  { what is opaque, unlit }
  glDisable(GL_LIGHTING);
  glCallList(FListBase + ListFloor);
  glCallList(FListBase + ListSection);
  glCallList(FListBase + ListLines);
  { and lit }
  glEnable(GL_LIGHTING);
  glEnable(GL_LIGHT0);
  glEnable(GL_COLOR_MATERIAL);
  glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
  { the solids' normals all point outwards, whichever way their faces
    happen to be wound: lit from the one side only }
  glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, 0);
  glCallList(FListBase + ListMagnet);
  glCallList(FListBase + ListFigure);
  glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, 1);

  { the surfaces: the far faces from the outermost in, then the near
    faces from the innermost out, without writing depth }
  if FShowFloor then begin
    Plane[0] := 0;  Plane[1] := 1;  Plane[2] := 0;  Plane[3] := FDepth;
    glClipPlane(GL_CLIP_PLANE0, @Plane[0]);
    glEnable(GL_CLIP_PLANE0);
  end;
  glDepthMask(GL_FALSE);
  glEnable(GL_CULL_FACE);
  glCullFace(GL_FRONT);
  for L := 0 to MRILevelCount - 1 do glCallList(FListBase + ListSurface + L);
  glCullFace(GL_BACK);
  for L := MRILevelCount - 1 downto 0 do glCallList(FListBase + ListSurface + L);
  glDisable(GL_CULL_FACE);
  glDepthMask(GL_TRUE);
  glDisable(GL_CLIP_PLANE0);
  glDisable(GL_LIGHTING);
  Result := True;
end;

procedure TMRIView.Paint;
begin
  if not MakeCurrent then Exit;
  if RenderScene then SwapBuffers;
end;

function TMRIView.SaveToPNG(const FileName: string): Boolean;
var
  W, H, X, Y, O: Integer;
  Buf: array of Byte;
  Img: TFPMemoryImage;
  Writer: TFPWriterPNG;
  C: TFPColor;
begin
  Result := False;
  if not HandleAllocated or not MakeCurrent then Exit;
  if not RenderScene then Exit;
  glFinish;
  W := Width;
  H := Height;
  SetLength(Buf, W * H * 4);
  glPixelStorei(GL_PACK_ALIGNMENT, 1);
  glReadBuffer(GL_BACK);
  glReadPixels(0, 0, W, H, GL_RGBA, GL_UNSIGNED_BYTE, @Buf[0]);
  Img := TFPMemoryImage.Create(W, H);
  Writer := TFPWriterPNG.Create;
  try
    Writer.UseAlpha := False;
    for Y := 0 to H - 1 do
      for X := 0 to W - 1 do begin
        O := ((H - 1 - Y) * W + X) * 4;
        C.red := Buf[O] * 257;
        C.green := Buf[O + 1] * 257;
        C.blue := Buf[O + 2] * 257;
        C.alpha := alphaOpaque;
        Img.Colors[X, Y] := C;
      end;
    Img.SaveToFile(FileName, Writer);
    Result := True;
  finally
    Writer.Free;
    Img.Free;
  end;
  Invalidate;
end;

procedure TMRIView.MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseDown(Button, Shift, X, Y);
  FDown := True;
  FLastX := X;
  FLastY := Y;
end;

procedure TMRIView.MouseMove(Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseMove(Shift, X, Y);
  if not FDown then Exit;
  FYaw := FYaw + 0.4 * (X - FLastX);
  FPitch := EnsureRange(FPitch + 0.4 * (Y - FLastY), -89, 89);
  FLastX := X;
  FLastY := Y;
  Invalidate;
end;

procedure TMRIView.MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseUp(Button, Shift, X, Y);
  FDown := False;
end;

function TMRIView.DoMouseWheel(Shift: TShiftState; WheelDelta: Integer;
  MousePos: TPoint): Boolean;
begin
  Result := inherited DoMouseWheel(Shift, WheelDelta, MousePos);
  if WheelDelta > 0 then FDist := Max(0.15, FDist / 1.1)
  else FDist := Min(3, FDist * 1.1);
  Invalidate;
  Result := True;
end;

end.
