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

unit urfboardview;

{*******************************************************************************

     An OpenGL picture of urfboardmodel.pas's board: the copper-clad
     board with the strip and its gaps cut in the copper, the SMA
     connector on the edge, the coil on its legs, and lines of force of
     the coil with its image in the copper (traced in three dimensions
     from points inside the coil; they keep above the copper).

     It is TRFCoilView with the board added: the coil stays at the
     origin with its axis along the world's X and Y up, so a board point
     (x, y, z) is drawn at (x, z - axis height, -y).

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, GL, GLU, OpenGLContext, urfcoilmodel, urfboardmodel,
  urfcoilview;

type

  { TRFBoardView }
  TRFBoardView = class(TRFCoilView)
  private
    FBoard: TRFBoard;
    FPoly: TRFPolylines;
    FAround: Integer;
    FH: Double;
    procedure Box(X0, X1, Y0, Y1, Z0, Z1: Double);
    procedure CylX(X0, X1, Yb, Zb, Rad: Double);
    procedure SetAround(Value: Integer);
  protected
    procedure BuildLines; override;
    procedure BuildExtra; override;
  public
    constructor Create(TheOwner: TComponent); override;
    { the board stays the caller's }
    procedure SetBoard(B: TRFBoard);
    procedure ResetView; override;
    property Around: Integer read FAround write SetAround;
  end;

implementation

constructor TRFBoardView.Create(TheOwner: TComponent);
begin
  FAround := 8;
  inherited Create(TheOwner);
end;

procedure TRFBoardView.ResetView;
begin
  SetView(-38, 30, 0.8);
end;

procedure TRFBoardView.SetAround(Value: Integer);
begin
  if Value = FAround then Exit;
  FAround := Max(2, Value);
  if FBoard <> nil then FPoly := FBoard.FieldLines(3, FAround);
  FDirty := True;
  Invalidate;
end;

procedure TRFBoardView.SetBoard(B: TRFBoard);
begin
  FBoard := B;
  if B = nil then begin
    SetLength(FPoly, 0);
    SetModel(nil);
    Exit;
  end;
  FH := B.AxisHeight;
  FLegLen := B.LegLen;
  FPoly := B.FieldLines(3, FAround);
  SetModel(B.Coil);
  FExt := 0.62 * B.Par.BoardSize;
  FDirty := True;
  Invalidate;
end;

{ a block, in the board's coordinates }
procedure TRFBoardView.Box(X0, X1, Y0, Y1, Z0, Z1: Double);

  procedure Pt(X, Y, Z: Double);
  begin
    glVertex3d(X, Z - FH, -Y);
  end;

begin
  glBegin(GL_QUADS);
  glNormal3d(0, 1, 0);
  Pt(X0, Y0, Z1);  Pt(X1, Y0, Z1);  Pt(X1, Y1, Z1);  Pt(X0, Y1, Z1);
  glNormal3d(0, -1, 0);
  Pt(X0, Y0, Z0);  Pt(X0, Y1, Z0);  Pt(X1, Y1, Z0);  Pt(X1, Y0, Z0);
  glNormal3d(-1, 0, 0);
  Pt(X0, Y0, Z0);  Pt(X0, Y0, Z1);  Pt(X0, Y1, Z1);  Pt(X0, Y1, Z0);
  glNormal3d(1, 0, 0);
  Pt(X1, Y0, Z0);  Pt(X1, Y1, Z0);  Pt(X1, Y1, Z1);  Pt(X1, Y0, Z1);
  glNormal3d(0, 0, 1);
  Pt(X0, Y0, Z0);  Pt(X1, Y0, Z0);  Pt(X1, Y0, Z1);  Pt(X0, Y0, Z1);
  glNormal3d(0, 0, -1);
  Pt(X0, Y1, Z0);  Pt(X0, Y1, Z1);  Pt(X1, Y1, Z1);  Pt(X1, Y1, Z0);
  glEnd;
end;

{ a cylinder along X with its ends closed, in the board's coordinates }
procedure TRFBoardView.CylX(X0, X1, Yb, Zb, Rad: Double);
const
  NA = 32;
var
  K, Side: Integer;
  C, S, XE: Double;
begin
  glBegin(GL_QUAD_STRIP);
  for K := 0 to NA do begin
    C := Cos(2 * Pi * K / NA);
    S := Sin(2 * Pi * K / NA);
    glNormal3d(0, S, -C);
    glVertex3d(X0, Zb + Rad * S - FH, -(Yb + Rad * C));
    glVertex3d(X1, Zb + Rad * S - FH, -(Yb + Rad * C));
  end;
  glEnd;
  for Side := 0 to 1 do begin
    if Side = 0 then XE := X0 else XE := X1;
    glBegin(GL_TRIANGLE_FAN);
    glNormal3d(2 * Side - 1, 0, 0);
    glVertex3d(XE, Zb - FH, -Yb);
    for K := 0 to NA do
      glVertex3d(XE, Zb + Rad * Sin(2 * Pi * K / NA) - FH, -(Yb + Rad * Cos(2 * Pi * K / NA)));
    glEnd;
  end;
end;

procedure TRFBoardView.BuildExtra;
const
  CuT = 0.07;       { copper drawn this thick so that it shows }
  PinZ = 0.47;
var
  S, T, W, G, XE, XL, YP, FW, K: Double;
  I: Integer;
begin
  if FBoard = nil then Exit;
  S := 0.5 * FBoard.Par.BoardSize;
  T := FBoard.Par.BoardThick;
  W := 0.5 * FBoard.Par.StripWidth;
  G := FBoard.Par.GapWidth;
  XE := FBoard.StripEnd;
  XL := 0.5 * FBoard.LegSep;
  { the laminate }
  glColor3f(0.80, 0.74, 0.46);
  Box(-S, S, -S, S, -T, -0.02);
  { the copper: the ground either side, the ground beyond the strip's
    end, the strip }
  glColor3f(0.78, 0.45, 0.25);
  Box(-S, S, W + G, S, -0.02, CuT);
  Box(-S, S, -S, -(W + G), -0.02, CuT);
  Box(XE + G, S, -(W + G), W + G, -0.02, CuT);
  glColor3f(0.90, 0.56, 0.28);
  Box(-S, XE, -W, W, -0.02, CuT);
  if FBoard.Par.BackCopper then begin
    glColor3f(0.78, 0.45, 0.25);
    Box(-S, S, -S, S, -T - CuT, -T);
  end;
  { solder at the legs' feet }
  glColor3f(0.74, 0.75, 0.78);
  Ball(-XL, CuT - FH, 0, 1.5 * FBoard.Coil.WireRad);
  Ball(XL, CuT - FH, 0, 1.5 * FBoard.Coil.WireRad);
  { the SMA connector on the edge }
  YP := Max(W + G + 0.3, 2.2);
  FW := YP + 1.0;
  glColor3f(0.86, 0.70, 0.28);
  Box(-S - 1.7, -S, -FW, FW, PinZ - FW, PinZ + FW);
  CylX(-S - 9.5, -S - 1.7, 0, PinZ, 3.1);
  { the thread, as rings }
  glColor3f(0.74, 0.60, 0.22);
  for I := 0 to 8 do begin
    K := -S - 9.2 + 0.75 * I;
    CylX(K, K + 0.3, 0, PinZ, 3.22);
  end;
  glColor3f(0.86, 0.70, 0.28);
  CylX(-S, -S + 2.8, 0, PinZ, 0.4);
  for I := 0 to 1 do begin
    K := 2 * I - 1;
    Box(-S, -S + 4.2, Min(K * YP, K * FW), Max(K * YP, K * FW), CuT, 0.95);
    Box(-S, -S + 4.2, Min(K * YP, K * FW), Max(K * YP, K * FW), -T - 0.95, -T - 0.02);
  end;
  { the insulator and the socket in the mouth }
  glColor3f(0.96, 0.96, 0.94);
  CylX(-S - 9.56, -S - 9.5, 0, PinZ, 2.1);
  glColor3f(0.86, 0.70, 0.28);
  CylX(-S - 9.62, -S - 9.56, 0, PinZ, 0.65);
end;

procedure TRFBoardView.BuildLines;
var
  L, I, N, A, Q: Integer;
  CR, CG, CB: Single;
  PX, PY, PZ, DX, DY, DZ, UX, UY, UZ, VX, VY, VZ, M, Size, TX, TY, TZ: Double;

  procedure Stroke(SU, SV: Double);
  begin
    glVertex3d(TX, TY, TZ);
    glVertex3d(TX - Size * DX + 0.35 * Size * (SU * UX + SV * VX),
      TY - Size * DY + 0.35 * Size * (SU * UY + SV * VY),
      TZ - Size * DZ + 0.35 * Size * (SU * UZ + SV * VZ));
  end;

begin
  if (FBoard = nil) or not FShowLines then Exit;
  Size := 0.9;
  for L := 0 to High(FPoly) do begin
    N := Length(FPoly[L].X);
    if N < 3 then Continue;
    FluxColour(1 - FPoly[L].Frac, CR, CG, CB);
    glColor4f(CR, CG, CB, 0.9);
    glLineWidth(1.6);
    glBegin(GL_LINE_STRIP);
    for I := 0 to N - 1 do
      glVertex3d(FPoly[L].X[I], FPoly[L].Z[I] - FH, -FPoly[L].Y[I]);
    glEnd;
    if not FShowArrows then Continue;
    glColor4f(0.75 * CR, 0.75 * CG, 0.75 * CB, 1);
    glLineWidth(2.2);
    glBegin(GL_LINES);
    for A := 1 to 3 do begin
      Q := (A * N) div 4;
      if (Q < 1) or (Q > N - 2) then Continue;
      PX := FPoly[L].X[Q];
      PY := FPoly[L].Z[Q] - FH;
      PZ := -FPoly[L].Y[Q];
      DX := FPoly[L].X[Q + 1] - FPoly[L].X[Q - 1];
      DY := FPoly[L].Z[Q + 1] - FPoly[L].Z[Q - 1];
      DZ := -(FPoly[L].Y[Q + 1] - FPoly[L].Y[Q - 1]);
      M := Sqrt(DX * DX + DY * DY + DZ * DZ);
      if M < 1e-9 then Continue;
      DX := DX / M;  DY := DY / M;  DZ := DZ / M;
      { two directions square to the line }
      if Abs(DY) < 0.9 then begin
        UX := -DZ;  UY := 0;  UZ := DX;
      end
      else begin
        UX := 0;  UY := -DZ;  UZ := DY;
      end;
      M := Sqrt(UX * UX + UY * UY + UZ * UZ);
      UX := UX / M;  UY := UY / M;  UZ := UZ / M;
      VX := DY * UZ - DZ * UY;
      VY := DZ * UX - DX * UZ;
      VZ := DX * UY - DY * UX;
      TX := PX + 0.5 * Size * DX;
      TY := PY + 0.5 * Size * DY;
      TZ := PZ + 0.5 * Size * DZ;
      Stroke(1, 0);
      Stroke(-1, 0);
      Stroke(0, 1);
      Stroke(0, -1);
    end;
    glEnd;
  end;
end;

end.
