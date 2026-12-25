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

unit urfcoilview;

{*******************************************************************************

     An OpenGL picture of the coil of urfcoilmodel.pas and its magnetic
     field:

       - the wire as the helix it is (the finite elements take it as
         separate rings), with two legs that are for show only;
       - lines of force in a number of half planes through the axis:
         curves of constant flux function r A, at equal steps of flux,
         so that they crowd where the field is strong; coloured from
         blue (little flux inside the line) to red (most), with an
         arrowhead where each crosses the mid plane;
       - optionally the finite elements' edges in one half plane.

     The coil's axis is the world's X; Y is up. Lengths are
     millimetres. Drag turns the picture, the wheel zooms.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Controls, Graphics, GL, GLU, OpenGLContext, uVMGLControl,
  FPImage, FPWritePNG, urfcoilmodel;

type

  { TRFCoilView }
  TRFCoilView = class(TVMGLControl)  // not TOpenGLControl: see Graphs/uVMGLControl.pas (Cocoa paint leak)
  protected
    FLegLen: Double;                 { 0: a length for show }
    FModel: TRFCoil;
    FExt: Double;
    FShowLines, FShowArrows, FShowMesh, FShowLegs: Boolean;
    FPlanes, FLineCount: Integer;
    FYaw, FPitch, FDist: Double;
    FDown: Boolean;
    FLastX, FLastY: Integer;
    FListBase: GLuint;
    FHaveLists, FDirty: Boolean;
    procedure BuildLists;
    procedure BuildCoil; virtual;
    procedure BuildLines; virtual;
    procedure BuildMesh; virtual;
    { lit solids besides the coil: none here }
    procedure BuildExtra; virtual;
    procedure Tube(const PX, PY, PZ: array of Double; Rad: Double);
    procedure Ball(CX, CY, CZ, Rad: Double);
    procedure SetOpt(Index: Integer; Value: Boolean);
    function GetOpt(Index: Integer): Boolean;
    procedure SetPlanes(Value: Integer);
    procedure SetLineCount(Value: Integer);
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
    { the model stays the caller's }
    procedure SetModel(M: TRFCoil);
    procedure ResetView; virtual;
    procedure SetView(Yaw, Pitch, Zoom: Double);
    function SaveToPNG(const FileName: string): Boolean;
    property ShowLines: Boolean index 0 read GetOpt write SetOpt;
    property ShowArrows: Boolean index 1 read GetOpt write SetOpt;
    property ShowMesh: Boolean index 2 read GetOpt write SetOpt;
    property ShowLegs: Boolean index 3 read GetOpt write SetOpt;
    property Planes: Integer read FPlanes write SetPlanes;
    property LineCount: Integer read FLineCount write SetLineCount;
  end;

{ the colour of the line with fraction F (0 .. 1) of the largest flux }
procedure FluxColour(F: Double; out CR, CG, CB: Single);

implementation

const
  ListCoil = 0;
  ListLines = 1;
  ListMesh = 2;
  ListExtra = 3;
  ListCount = 4;

procedure FluxColour(F: Double; out CR, CG, CB: Single);
const
  Stops: array[0..4, 0..2] of Single = (
    (0.20, 0.35, 0.85), (0.10, 0.62, 0.72), (0.25, 0.68, 0.25),
    (0.92, 0.62, 0.10), (0.85, 0.12, 0.12));
var
  T, G: Double;
  K: Integer;
begin
  T := EnsureRange(F, 0, 1) * 4;
  K := Min(Trunc(T), 3);
  G := T - K;
  CR := Stops[K, 0] + G * (Stops[K + 1, 0] - Stops[K, 0]);
  CG := Stops[K, 1] + G * (Stops[K + 1, 1] - Stops[K, 1]);
  CB := Stops[K, 2] + G * (Stops[K + 1, 2] - Stops[K, 2]);
end;

constructor TRFCoilView.Create(TheOwner: TComponent);
begin
  inherited Create(TheOwner);
  FShowLines := True;
  FShowArrows := True;
  FShowLegs := True;
  FPlanes := 4;
  FLineCount := 14;
  FExt := 10;
  ResetView;
end;

destructor TRFCoilView.Destroy;
begin
  if FHaveLists and HandleAllocated and MakeCurrent then
    glDeleteLists(FListBase, ListCount);
  inherited Destroy;
end;

procedure TRFCoilView.ResetView;
begin
  FYaw := -35;
  FPitch := 22;
  FDist := 0.8;
  Invalidate;
end;

procedure TRFCoilView.SetView(Yaw, Pitch, Zoom: Double);
begin
  FYaw := Yaw;
  FPitch := Pitch;
  FDist := Zoom;
  Invalidate;
end;

function TRFCoilView.GetOpt(Index: Integer): Boolean;
begin
  case Index of
    0: Result := FShowLines;
    1: Result := FShowArrows;
    2: Result := FShowMesh;
  else
    Result := FShowLegs;
  end;
end;

procedure TRFCoilView.SetOpt(Index: Integer; Value: Boolean);
begin
  case Index of
    0: FShowLines := Value;
    1: FShowArrows := Value;
    2: FShowMesh := Value;
  else
    FShowLegs := Value;
  end;
  FDirty := True;
  Invalidate;
end;

procedure TRFCoilView.SetPlanes(Value: Integer);
begin
  FPlanes := Max(1, Value);
  FDirty := True;
  Invalidate;
end;

procedure TRFCoilView.SetLineCount(Value: Integer);
begin
  FLineCount := Max(2, Value);
  FDirty := True;
  Invalidate;
end;

procedure TRFCoilView.SetModel(M: TRFCoil);
begin
  FModel := M;
  if FModel <> nil then FExt := 3.2 * FModel.CoilSize;
  FDirty := True;
  Invalidate;
end;

{ a round tube along the points given }
procedure TRFCoilView.Tube(const PX, PY, PZ: array of Double; Rad: Double);
const
  NA = 20;
var
  I, K, N: Integer;
  TX, TY, TZ, UX, UY, UZ, VX, VY, VZ, D, C, S: Double;
  RX, RY, RZ: array of array[0..NA] of Double;
  NX, NY, NZ: array of array[0..NA] of Double;
begin
  N := Length(PX);
  SetLength(RX, N);  SetLength(RY, N);  SetLength(RZ, N);
  SetLength(NX, N);  SetLength(NY, N);  SetLength(NZ, N);
  UX := 0;  UY := 0;  UZ := 0;
  for I := 0 to N - 1 do begin
    if I = 0 then begin
      TX := PX[1] - PX[0];  TY := PY[1] - PY[0];  TZ := PZ[1] - PZ[0];
    end
    else if I = N - 1 then begin
      TX := PX[I] - PX[I - 1];  TY := PY[I] - PY[I - 1];  TZ := PZ[I] - PZ[I - 1];
    end
    else begin
      TX := PX[I + 1] - PX[I - 1];  TY := PY[I + 1] - PY[I - 1];  TZ := PZ[I + 1] - PZ[I - 1];
    end;
    D := Sqrt(TX * TX + TY * TY + TZ * TZ);
    TX := TX / D;  TY := TY / D;  TZ := TZ / D;
    if I = 0 then begin
      { any direction square to the tube to start with }
      if Abs(TX) < 0.9 then begin
        UX := 1;  UY := 0;  UZ := 0;
      end
      else begin
        UX := 0;  UY := 1;  UZ := 0;
      end;
    end;
    { carried along the tube: the last one with its part along T removed }
    D := UX * TX + UY * TY + UZ * TZ;
    UX := UX - D * TX;  UY := UY - D * TY;  UZ := UZ - D * TZ;
    D := Sqrt(UX * UX + UY * UY + UZ * UZ);
    UX := UX / D;  UY := UY / D;  UZ := UZ / D;
    VX := TY * UZ - TZ * UY;
    VY := TZ * UX - TX * UZ;
    VZ := TX * UY - TY * UX;
    for K := 0 to NA do begin
      C := Cos(2 * Pi * K / NA);
      S := Sin(2 * Pi * K / NA);
      NX[I][K] := C * UX + S * VX;
      NY[I][K] := C * UY + S * VY;
      NZ[I][K] := C * UZ + S * VZ;
      RX[I][K] := PX[I] + Rad * NX[I][K];
      RY[I][K] := PY[I] + Rad * NY[I][K];
      RZ[I][K] := PZ[I] + Rad * NZ[I][K];
    end;
  end;
  for I := 0 to N - 2 do begin
    glBegin(GL_QUAD_STRIP);
    for K := 0 to NA do begin
      glNormal3d(NX[I][K], NY[I][K], NZ[I][K]);
      glVertex3d(RX[I][K], RY[I][K], RZ[I][K]);
      glNormal3d(NX[I + 1][K], NY[I + 1][K], NZ[I + 1][K]);
      glVertex3d(RX[I + 1][K], RY[I + 1][K], RZ[I + 1][K]);
    end;
    glEnd;
  end;
end;

procedure TRFCoilView.Ball(CX, CY, CZ, Rad: Double);
var
  I, J: Integer;
  T0, T1, P: Double;
begin
  for I := 0 to 9 do begin
    T0 := Pi * (I / 10 - 0.5);
    T1 := Pi * ((I + 1) / 10 - 0.5);
    glBegin(GL_QUAD_STRIP);
    for J := 0 to 20 do begin
      P := 2 * Pi * J / 20;
      glNormal3d(Cos(T1) * Cos(P), Sin(T1), Cos(T1) * Sin(P));
      glVertex3d(CX + Rad * Cos(T1) * Cos(P), CY + Rad * Sin(T1), CZ + Rad * Cos(T1) * Sin(P));
      glNormal3d(Cos(T0) * Cos(P), Sin(T0), Cos(T0) * Sin(P));
      glVertex3d(CX + Rad * Cos(T0) * Cos(P), CY + Rad * Sin(T0), CZ + Rad * Cos(T0) * Sin(P));
    end;
    glEnd;
  end;
end;

{ the helix: from the bottom of the first turn to the bottom of the last }
procedure TRFCoilView.BuildCoil;
const
  PerTurn = 72;
var
  N, I: Integer;
  PX, PY, PZ: array of Double;
  LX, LY, LZ: array[0..1] of Double;
  Th, Rm, Len, Leg: Double;
begin
  Rm := FModel.MeanRad;
  Len := FModel.Par.Turns * FModel.Par.Pitch;
  N := FModel.Par.Turns * PerTurn;
  SetLength(PX, N + 1);
  SetLength(PY, N + 1);
  SetLength(PZ, N + 1);
  for I := 0 to N do begin
    Th := Pi + 2 * Pi * I / PerTurn;
    PX[I] := (I / N - 0.5) * Len;
    PY[I] := Rm * Cos(Th);
    PZ[I] := Rm * Sin(Th);
  end;
  glColor3f(0.86, 0.52, 0.24);
  Tube(PX, PY, PZ, FModel.WireRad);
  Ball(PX[0], PY[0], PZ[0], FModel.WireRad);
  Ball(PX[N], PY[N], PZ[N], FModel.WireRad);
  if FShowLegs then begin
    Leg := 0.8 * Rm + 3 * FModel.WireRad;
    if FLegLen > 0 then Leg := FLegLen;
    for I := 0 to 1 do begin
      LX[0] := PX[I * N];  LY[0] := PY[I * N];          LZ[0] := 0;
      LX[1] := PX[I * N];  LY[1] := PY[I * N] - Leg;    LZ[1] := 0;
      Tube(LX, LY, LZ, FModel.WireRad);
    end;
  end;
end;

procedure TRFCoilView.BuildLines;
var
  Levels: array of Double;
  Segs: TRFSegArray;
  K, I, Pl: Integer;
  C, S, Size, MR, MZ, DR, DZ, D, TR, TZ: Double;
  CR, CG, CB: Single;

  procedure Pt(PR, PZ: Double);
  begin
    glVertex3d(PZ, PR * C, PR * S);
  end;

begin
  if not FShowLines then Exit;
  SetLength(Levels, FLineCount);
  for K := 0 to FLineCount - 1 do Levels[K] := (K + 0.5) / FLineCount;
  Segs := FModel.FluxLines(FExt, FExt, Levels);
  Size := 0.035 * FExt;
  for Pl := 0 to FPlanes - 1 do begin
    C := Cos(2 * Pi * Pl / FPlanes + 0.5 * Pi);
    S := Sin(2 * Pi * Pl / FPlanes + 0.5 * Pi);
    glLineWidth(1.6);
    glBegin(GL_LINES);
    for I := 0 to High(Segs) do begin
      if (Segs[I].R0 > FExt) or (Abs(Segs[I].Z0) > FExt) or (Segs[I].R1 > FExt)
        or (Abs(Segs[I].Z1) > FExt) then Continue;
      FluxColour(Levels[Segs[I].Level], CR, CG, CB);
      glColor4f(CR, CG, CB, 0.9);
      Pt(Segs[I].R0, Segs[I].Z0);
      Pt(Segs[I].R1, Segs[I].Z1);
    end;
    glEnd;
    if FShowArrows then begin
      glLineWidth(2.2);
      glBegin(GL_LINES);
      for I := 0 to High(Segs) do
        if ((Segs[I].Z0 < 0) and (Segs[I].Z1 >= 0))
          or ((Segs[I].Z0 >= 0) and (Segs[I].Z1 < 0)) then begin
          if Segs[I].R0 > FExt then Continue;
          DR := Segs[I].R1 - Segs[I].R0;
          DZ := Segs[I].Z1 - Segs[I].Z0;
          D := Hypot(DR, DZ);
          if D < 1e-12 then Continue;
          DR := DR / D;
          DZ := DZ / D;
          MR := 0.5 * (Segs[I].R0 + Segs[I].R1);
          MZ := 0.5 * (Segs[I].Z0 + Segs[I].Z1);
          TR := MR + 0.5 * Size * DR;
          TZ := MZ + 0.5 * Size * DZ;
          FluxColour(Levels[Segs[I].Level], CR, CG, CB);
          glColor4f(0.8 * CR, 0.8 * CG, 0.8 * CB, 1);
          Pt(TR, TZ);
          Pt(TR - Size * DR - 0.4 * Size * DZ, TZ - Size * DZ + 0.4 * Size * DR);
          Pt(TR, TZ);
          Pt(TR - Size * DR + 0.4 * Size * DZ, TZ - Size * DZ - 0.4 * Size * DR);
        end;
      glEnd;
    end;
  end;
  { the axis }
  glLineWidth(1);
  glColor4f(0, 0, 0, 0.35);
  glEnable(GL_LINE_STIPPLE);
  glLineStipple(2, $0F0F);
  glBegin(GL_LINES);
  glVertex3d(-FExt, 0, 0);
  glVertex3d(FExt, 0, 0);
  glEnd;
  glDisable(GL_LINE_STIPPLE);
end;

{ the elements' edges in the half plane that points up }
procedure TRFCoilView.BuildMesh;
var
  Segs: TRFSegArray;
  I: Integer;
begin
  if not FShowMesh then Exit;
  Segs := FModel.MeshEdges(FExt, FExt);
  glLineWidth(1);
  glColor4f(0, 0, 0, 0.30);
  glBegin(GL_LINES);
  for I := 0 to High(Segs) do begin
    glVertex3d(EnsureRange(Segs[I].Z0, -FExt, FExt), Min(Segs[I].R0, FExt), 0);
    glVertex3d(EnsureRange(Segs[I].Z1, -FExt, FExt), Min(Segs[I].R1, FExt), 0);
  end;
  glEnd;
end;

procedure TRFCoilView.BuildExtra;
begin
end;

procedure TRFCoilView.BuildLists;
begin
  if not FHaveLists then begin
    FListBase := glGenLists(ListCount);
    FHaveLists := True;
  end;
  glNewList(FListBase + ListCoil, GL_COMPILE);   BuildCoil;   glEndList;
  glNewList(FListBase + ListLines, GL_COMPILE);  BuildLines;  glEndList;
  glNewList(FListBase + ListMesh, GL_COMPILE);   BuildMesh;   glEndList;
  glNewList(FListBase + ListExtra, GL_COMPILE);  BuildExtra;  glEndList;
  FDirty := False;
end;

function TRFCoilView.RenderScene: Boolean;
const
  LightPos: array[0..3] of GLfloat = (0.35, 0.55, 0.75, 0);
  Ambient: array[0..3] of GLfloat = (0.40, 0.40, 0.40, 1);
  Diffuse: array[0..3] of GLfloat = (0.80, 0.80, 0.80, 1);
  Specular: array[0..3] of GLfloat = (0.55, 0.50, 0.40, 1);
  NoSpec: array[0..3] of GLfloat = (0, 0, 0, 1);
var
  D: Double;
begin
  Result := False;
  if (Width < 2) or (Height < 2) then Exit;
  glViewport(0, 0, Width, Height);
  glClearColor(0.96, 0.97, 0.99, 1);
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
  glLightfv(GL_LIGHT0, GL_SPECULAR, @Diffuse[0]);
  glLightModelfv(GL_LIGHT_MODEL_AMBIENT, @Ambient[0]);
  glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, 0);
  glTranslated(0, 0, -D);
  glRotated(FPitch, 1, 0, 0);
  glRotated(FYaw, 0, 1, 0);

  glEnable(GL_DEPTH_TEST);
  glDepthFunc(GL_LEQUAL);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glEnable(GL_LINE_SMOOTH);
  glEnable(GL_NORMALIZE);
  glShadeModel(GL_SMOOTH);
  glDisable(GL_CULL_FACE);

  glEnable(GL_LIGHTING);
  glEnable(GL_LIGHT0);
  glEnable(GL_COLOR_MATERIAL);
  glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
  glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, @Specular[0]);
  glMaterialf(GL_FRONT_AND_BACK, GL_SHININESS, 40);
  glCallList(FListBase + ListCoil);
  glCallList(FListBase + ListExtra);
  glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, @NoSpec[0]);
  glDisable(GL_LIGHTING);
  glCallList(FListBase + ListMesh);
  glCallList(FListBase + ListLines);
  Result := True;
end;

procedure TRFCoilView.Paint;
begin
  if not MakeCurrent then Exit;
  if RenderScene then SwapBuffers;
end;

function TRFCoilView.SaveToPNG(const FileName: string): Boolean;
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

procedure TRFCoilView.MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseDown(Button, Shift, X, Y);
  FDown := True;
  FLastX := X;
  FLastY := Y;
end;

procedure TRFCoilView.MouseMove(Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseMove(Shift, X, Y);
  if not FDown then Exit;
  FYaw := FYaw + 0.4 * (X - FLastX);
  FPitch := EnsureRange(FPitch + 0.4 * (Y - FLastY), -89, 89);
  FLastX := X;
  FLastY := Y;
  Invalidate;
end;

procedure TRFCoilView.MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseUp(Button, Shift, X, Y);
  FDown := False;
end;

function TRFCoilView.DoMouseWheel(Shift: TShiftState; WheelDelta: Integer;
  MousePos: TPoint): Boolean;
begin
  Result := inherited DoMouseWheel(Shift, WheelDelta, MousePos);
  if WheelDelta > 0 then FDist := Max(0.1, FDist / 1.1)
  else FDist := Min(3, FDist * 1.1);
  Invalidate;
  Result := True;
end;

end.
