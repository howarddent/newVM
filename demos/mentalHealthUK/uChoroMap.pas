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

unit uChoroMap;

{*******************************************************************************

     TChoroMapView - the mentalHealthUK demo's map: an OpenGL choropleth of
     any set of areas given as rings in British National Grid metres. It is
     healthKent's TKentMapView cut down to what a choropleth needs and made
     independent of the data, so the demo's two tabs (the UK's regions,
     London's postcode districts) are two instances of it.

     GEOMETRY (SetGeometry): every area is a run of rings; a ring is a run
     of points. AreaFirst[a] .. AreaFirst[a + 1] - 1 are area a's rings and
     RingStart[r] .. RingStart[r + 1] - 1 ring r's points (both arrays one
     longer than their count), healthKent's layout. Holes and islands need
     no marking: the fill is even-odd.

     FILL (SetColours): one colour an area; clNone is "no data", drawn in
     NoDataColour. Each area's rings are drawn as triangle fans into
     stencil bit $01 with INVERT, then a quad over its bounding box takes
     the colour where the bit is set and clears it. Needs StencilBits 8.

     OVERLAYS: SetOutline is a second set of rings drawn as heavier lines
     over the fill (London's boroughs or ICBs; nothing for the UK).
     SetSymbols is a list of discs with a colour, a radius in pixels and a
     caption (the mental health trusts). Area labels (SetLabels) are drawn
     at each area's label point - the centroid of its largest ring - when
     the area is wide enough on screen to take the text.

     VIEW: wheel zooms about the cursor (1x .. 40x), a left drag pans, a
     left click without a drag selects the area under the cursor
     (OnSelect; -1 for none), ResetView fits everything again.

     Paint is MakeCurrent + RenderScene + SwapBuffers, and SaveToPNG
     renders and reads the back buffer before any swap, as TKentMapView.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Controls, Graphics,
  IntfGraphics, FPImage, FPWritePNG,
  GL, OpenGLContext, uVMGLControl;

type
  TChoroSelectEvent = procedure(Sender: TObject; Area: Integer) of object;

  TChoroSymbol = record
    E, N: Double;
    RadiusPx: Double;
    Colour: TColor;
    Caption: string;
  end;

  TChoroTexture = record
    TexID: GLuint;
    W, H: Integer;
    Built: Boolean;
  end;

  TRGB = record r, g, b: Byte; end;

  { TChoroMapView }

  TChoroMapView = class(TVMGLControl)
  private
    FPtE, FPtN: array of Single;
    FRingStart, FAreaFirst: array of Integer;
    FCount: Integer;
    FBoxE0, FBoxE1, FBoxN0, FBoxN1: array of Single;
    FLabE, FLabN: array of Double;
    FColour: array of TColor;
    FLabel: array of string;
    FLabelTex: array of TChoroTexture;
    FOutE, FOutN: array of Single;
    FOutStart: array of Integer;
    FSym: array of TChoroSymbol;
    FSymTex: array of TChoroTexture;
    FPlaceE, FPlaceN: array of Double;
    FPlace: array of string;
    FPlaceTex: array of TChoroTexture;
    FTexBuilt: Boolean;
    FShowLabels, FShowOutline, FShowSymbols, FShowAreaLines: Boolean;
    FSelected: Integer;
    FOnSelect: TChoroSelectEvent;
    FEMin, FEMax, FNMin, FNMax: Double;
    FZoom, FCenE, FCenN, FScale: Double;
    FDragging, FDragged: Boolean;
    FDragX, FDragY: Integer;
    FDragCenE, FDragCenN: Double;
    procedure UpdateScale;
    procedure ToPixel(E, N: Double; out PX, PY: Double);
    procedure ToWorld(PX, PY: Double; out E, N: Double);
    function RenderScene: Boolean;
    procedure BuildTextures;
    procedure FreeTextures;
    function CreateTextTexture(const S: string; FontSize: Integer; Bold: Boolean): TChoroTexture;
    procedure DrawLabel(const Tex: TChoroTexture; X, Y: Double; Centre: Boolean);
    procedure SetBool(var F: Boolean; V: Boolean);
    procedure SetSelected(V: Integer);
    procedure SetShowLabels(V: Boolean);
    procedure SetShowOutline(V: Boolean);
    procedure SetShowSymbols(V: Boolean);
    procedure SetShowAreaLines(V: Boolean);
  protected
    procedure MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    procedure MouseMove(Shift: TShiftState; X, Y: Integer); override;
    procedure MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    function DoMouseWheel(Shift: TShiftState; WheelDelta: Integer; MousePos: TPoint): Boolean; override;
  public
    NoDataColour: TColor;
    // opacity and width of the lines between areas
    AreaLineAlpha, AreaLineWidth: Single;
    constructor Create(TheOwner: TComponent); override;
    destructor Destroy; override;
    procedure Paint; override;
    procedure Resize; override;
    procedure SetGeometry(const PtE, PtN: array of Single; const RingStart, AreaFirst: array of Integer);
    procedure SetOutline(const PtE, PtN: array of Single; const RingStart: array of Integer);
    procedure SetColours(const C: array of TColor);
    procedure SetLabels(const S: array of string);
    procedure SetSymbols(const S: array of TChoroSymbol);
    // names written at fixed points (shown with ShowLabels), for areas too small to label
    procedure SetPlaceLabels(const E, N: array of Double; const S: array of string);
    procedure ResetView;
    // centre the view on (E, N) at zoom AZoom (1 = everything)
    procedure SetView(E, N, AZoom: Double);
    function AreaAt(E, N: Double): Integer;
    function SaveToPNG(const FileName: string): Boolean;
    property AreaCount: Integer read FCount;
    property Selected: Integer read FSelected write SetSelected;
    property ShowLabels: Boolean read FShowLabels write SetShowLabels;
    property ShowOutline: Boolean read FShowOutline write SetShowOutline;
    property ShowSymbols: Boolean read FShowSymbols write SetShowSymbols;
    property ShowAreaLines: Boolean read FShowAreaLines write SetShowAreaLines;
    property OnSelect: TChoroSelectEvent read FOnSelect write FOnSelect;
  end;

const
  clSea = TColor($EFE3CF);          // BGR: RGB(207, 227, 239), healthKent's
  clNoData = TColor($D8D8D8);

  // ColorBrewer sequential and diverging schemes, low .. high
  PurplesStops: array[0..6] of TRGB = (
    (r: 242; g: 240; b: 247), (r: 218; g: 218; b: 235), (r: 188; g: 189; b: 220),
    (r: 158; g: 154; b: 200), (r: 128; g: 125; b: 186), (r: 106; g: 81; b: 163), (r: 74; g: 20; b: 134));
  BluesStops: array[0..6] of TRGB = (
    (r: 239; g: 243; b: 255), (r: 198; g: 219; b: 239), (r: 158; g: 202; b: 225),
    (r: 107; g: 174; b: 214), (r: 66; g: 146; b: 198), (r: 33; g: 113; b: 181), (r: 8; g: 69; b: 148));
  GreensStops: array[0..6] of TRGB = (
    (r: 237; g: 248; b: 233), (r: 199; g: 233; b: 192), (r: 161; g: 217; b: 155),
    (r: 116; g: 196; b: 118), (r: 65; g: 171; b: 93), (r: 35; g: 139; b: 69), (r: 0; g: 90; b: 50));
  OrRdStops: array[0..6] of TRGB = (
    (r: 254; g: 240; b: 217), (r: 253; g: 212; b: 158), (r: 253; g: 187; b: 132),
    (r: 252; g: 141; b: 89), (r: 239; g: 101; b: 72), (r: 215; g: 48; b: 31), (r: 153; g: 0; b: 0));
  // RdBu reversed: blue (below) .. white .. red (above)
  DivergeStops: array[0..8] of TRGB = (
    (r: 33; g: 102; b: 172), (r: 67; g: 147; b: 195), (r: 146; g: 197; b: 222),
    (r: 209; g: 229; b: 240), (r: 247; g: 247; b: 247), (r: 253; g: 219; b: 199),
    (r: 244; g: 165; b: 130), (r: 214; g: 96; b: 77), (r: 178; g: 24; b: 43));

function Ramp(const Stops: array of TRGB; t: Double): TColor;

implementation

const
  MarginPx = 14;
  MinZoom = 1.0;
  MaxZoom = 40.0;

function Ramp(const Stops: array of TRGB; t: Double): TColor;
var
  i: Integer;
  f: Double;
begin
  t := EnsureRange(t, 0, 1) * High(Stops);
  i := Min(Trunc(t), High(Stops) - 1);
  f := t - i;
  result := RGBToColor(Round(Stops[i].r + f * (Stops[i + 1].r - Stops[i].r)),
                       Round(Stops[i].g + f * (Stops[i + 1].g - Stops[i].g)),
                       Round(Stops[i].b + f * (Stops[i + 1].b - Stops[i].b)));
end;

procedure GLColour(C: TColor; Alpha: Single = 1);
begin
  C := ColorToRGB(C);
  glColor4f((C and $FF) / 255, ((C shr 8) and $FF) / 255, ((C shr 16) and $FF) / 255, Alpha);
end;

{ TChoroMapView }

constructor TChoroMapView.Create(TheOwner: TComponent);
begin
  inherited Create(TheOwner);
  StencilBits := 8;
  FSelected := -1;
  FShowLabels := True;
  AreaLineAlpha := 0.9;
  AreaLineWidth := 1.0;
  FShowOutline := True;
  FShowSymbols := True;
  FShowAreaLines := True;
  NoDataColour := clNoData;
  FZoom := 1;
  FEMax := 1;
  FNMax := 1;
end;

destructor TChoroMapView.Destroy;
begin
  if HandleAllocated and MakeCurrent then FreeTextures;
  inherited Destroy;
end;

procedure TChoroMapView.SetGeometry(const PtE, PtN: array of Single; const RingStart, AreaFirst: array of Integer);
var
  a, r, k, k0, k1, best: Integer;
  ar, bestAr, cx, cy, cr: Double;
begin
  SetLength(FPtE, Length(PtE));
  SetLength(FPtN, Length(PtN));
  for k := 0 to High(PtE) do begin
    FPtE[k] := PtE[k];
    FPtN[k] := PtN[k];
  end;
  SetLength(FRingStart, Length(RingStart));
  for k := 0 to High(RingStart) do FRingStart[k] := RingStart[k];
  SetLength(FAreaFirst, Length(AreaFirst));
  for k := 0 to High(AreaFirst) do FAreaFirst[k] := AreaFirst[k];
  FCount := Length(AreaFirst) - 1;
  SetLength(FBoxE0, FCount);
  SetLength(FBoxE1, FCount);
  SetLength(FBoxN0, FCount);
  SetLength(FBoxN1, FCount);
  SetLength(FLabE, FCount);
  SetLength(FLabN, FCount);
  SetLength(FColour, FCount);
  SetLength(FLabel, FCount);
  FEMin := Infinity; FEMax := -Infinity; FNMin := Infinity; FNMax := -Infinity;
  for a := 0 to FCount - 1 do begin
    FColour[a] := clNone;
    FBoxE0[a] := Infinity; FBoxE1[a] := -Infinity; FBoxN0[a] := Infinity; FBoxN1[a] := -Infinity;
    best := -1;
    bestAr := -1;
    for r := FAreaFirst[a] to FAreaFirst[a + 1] - 1 do begin
      k0 := FRingStart[r];
      k1 := FRingStart[r + 1] - 1;
      ar := 0;
      for k := k0 to k1 do begin
        if FPtE[k] < FBoxE0[a] then FBoxE0[a] := FPtE[k];
        if FPtE[k] > FBoxE1[a] then FBoxE1[a] := FPtE[k];
        if FPtN[k] < FBoxN0[a] then FBoxN0[a] := FPtN[k];
        if FPtN[k] > FBoxN1[a] then FBoxN1[a] := FPtN[k];
        if k < k1 then ar := ar + Double(FPtE[k]) * FPtN[k + 1] - Double(FPtE[k + 1]) * FPtN[k]
        else ar := ar + Double(FPtE[k]) * FPtN[k0] - Double(FPtE[k0]) * FPtN[k];
      end;
      if Abs(ar) > bestAr then begin
        bestAr := Abs(ar);
        best := r;
      end;
    end;
    // label point: the centroid of the largest ring, about its first point
    // (differences keep the sums small against grid coordinates of 1e5..1e6)
    FLabE[a] := (FBoxE0[a] + FBoxE1[a]) / 2;
    FLabN[a] := (FBoxN0[a] + FBoxN1[a]) / 2;
    if best >= 0 then begin
      k0 := FRingStart[best];
      k1 := FRingStart[best + 1] - 1;
      ar := 0; cx := 0; cy := 0;
      for k := k0 + 1 to k1 - 1 do begin
        cr := (Double(FPtE[k]) - FPtE[k0]) * (Double(FPtN[k + 1]) - FPtN[k0])
            - (Double(FPtE[k + 1]) - FPtE[k0]) * (Double(FPtN[k]) - FPtN[k0]);
        ar := ar + cr;
        cx := cx + cr * ((Double(FPtE[k]) - FPtE[k0]) + (Double(FPtE[k + 1]) - FPtE[k0]));
        cy := cy + cr * ((Double(FPtN[k]) - FPtN[k0]) + (Double(FPtN[k + 1]) - FPtN[k0]));
      end;
      if Abs(ar) > 0 then begin
        FLabE[a] := FPtE[k0] + cx / (3 * ar);
        FLabN[a] := FPtN[k0] + cy / (3 * ar);
      end;
    end;
    FEMin := Min(FEMin, FBoxE0[a]); FEMax := Max(FEMax, FBoxE1[a]);
    FNMin := Min(FNMin, FBoxN0[a]); FNMax := Max(FNMax, FBoxN1[a]);
  end;
  FSelected := -1;
  FTexBuilt := False;
  ResetView;
end;

procedure TChoroMapView.SetOutline(const PtE, PtN: array of Single; const RingStart: array of Integer);
var
  k: Integer;
begin
  SetLength(FOutE, Length(PtE));
  SetLength(FOutN, Length(PtN));
  for k := 0 to High(PtE) do begin
    FOutE[k] := PtE[k];
    FOutN[k] := PtN[k];
  end;
  SetLength(FOutStart, Length(RingStart));
  for k := 0 to High(RingStart) do FOutStart[k] := RingStart[k];
  Invalidate;
end;

procedure TChoroMapView.SetColours(const C: array of TColor);
var
  a: Integer;
begin
  for a := 0 to Min(FCount, Length(C)) - 1 do FColour[a] := C[a];
  Invalidate;
end;

procedure TChoroMapView.SetLabels(const S: array of string);
var
  a: Integer;
begin
  for a := 0 to Min(FCount, Length(S)) - 1 do FLabel[a] := S[a];
  FTexBuilt := False;
  Invalidate;
end;

procedure TChoroMapView.SetSymbols(const S: array of TChoroSymbol);
var
  k: Integer;
begin
  SetLength(FSym, Length(S));
  for k := 0 to High(S) do FSym[k] := S[k];
  FTexBuilt := False;
  Invalidate;
end;

procedure TChoroMapView.SetPlaceLabels(const E, N: array of Double; const S: array of string);
var
  k: Integer;
begin
  SetLength(FPlaceE, Length(S));
  SetLength(FPlaceN, Length(S));
  SetLength(FPlace, Length(S));
  for k := 0 to High(S) do begin
    FPlaceE[k] := E[k];
    FPlaceN[k] := N[k];
    FPlace[k] := S[k];
  end;
  FTexBuilt := False;
  Invalidate;
end;

procedure TChoroMapView.ResetView;
begin
  FZoom := 1;
  FCenE := (FEMin + FEMax) / 2;
  FCenN := (FNMin + FNMax) / 2;
  Invalidate;
end;

procedure TChoroMapView.SetView(E, N, AZoom: Double);
begin
  FZoom := EnsureRange(AZoom, MinZoom, MaxZoom);
  FCenE := E;
  FCenN := N;
  Invalidate;
end;

procedure TChoroMapView.UpdateScale;
begin
  FScale := FZoom * Min((Width - 2 * MarginPx) / Max(1, FEMax - FEMin),
                        (Height - 2 * MarginPx) / Max(1, FNMax - FNMin));
end;

procedure TChoroMapView.ToPixel(E, N: Double; out PX, PY: Double);
begin
  PX := Width / 2 + (E - FCenE) * FScale;
  PY := Height / 2 + (N - FCenN) * FScale;
end;

procedure TChoroMapView.ToWorld(PX, PY: Double; out E, N: Double);
begin
  E := FCenE + (PX - Width / 2) / FScale;
  N := FCenN + (PY - Height / 2) / FScale;
end;

procedure TChoroMapView.SetBool(var F: Boolean; V: Boolean);
begin
  if F = V then Exit;
  F := V;
  Invalidate;
end;

procedure TChoroMapView.SetSelected(V: Integer);
begin
  if FSelected = V then Exit;
  FSelected := V;
  Invalidate;
end;

procedure TChoroMapView.SetShowLabels(V: Boolean); begin SetBool(FShowLabels, V); end;
procedure TChoroMapView.SetShowOutline(V: Boolean); begin SetBool(FShowOutline, V); end;
procedure TChoroMapView.SetShowSymbols(V: Boolean); begin SetBool(FShowSymbols, V); end;
procedure TChoroMapView.SetShowAreaLines(V: Boolean); begin SetBool(FShowAreaLines, V); end;

// even-odd over the area's rings
function TChoroMapView.AreaAt(E, N: Double): Integer;
var
  a, r, k, j, k0, k1: Integer;
  inside: Boolean;
begin
  result := -1;
  for a := 0 to FCount - 1 do begin
    if (E < FBoxE0[a]) or (E > FBoxE1[a]) or (N < FBoxN0[a]) or (N > FBoxN1[a]) then Continue;
    inside := False;
    for r := FAreaFirst[a] to FAreaFirst[a + 1] - 1 do begin
      k0 := FRingStart[r];
      k1 := FRingStart[r + 1] - 1;
      j := k1;
      for k := k0 to k1 do begin
        if ((FPtN[k] > N) <> (FPtN[j] > N)) and
           (E < (Double(FPtE[j]) - FPtE[k]) * (N - FPtN[k]) / (Double(FPtN[j]) - FPtN[k]) + FPtE[k]) then
          inside := not inside;
        j := k;
      end;
    end;
    if inside then Exit(a);
  end;
end;

// ---- text textures (TVMPlot2D's technique, as TKentMapView) -------------------

function TChoroMapView.CreateTextTexture(const S: string; FontSize: Integer; Bold: Boolean): TChoroTexture;
var
  Bmp: TBitmap;
  Img: TLazIntfImage;
  px, py, W, H: Integer;
  c: TFPColor;
  TexPixels: array of Byte;
begin
  result.Built := False;
  result.TexID := 0;
  result.W := 0;
  result.H := 0;
  if S = '' then Exit;
  Bmp := TBitmap.Create;
  try
    Bmp.Canvas.Font.Size := FontSize;
    if Bold then Bmp.Canvas.Font.Style := [fsBold];
    W := Max(1, Bmp.Canvas.TextWidth(S) + 6);
    H := Max(1, Bmp.Canvas.TextHeight(S) + 2);
    Bmp.SetSize(W, H);
    Bmp.Canvas.Brush.Color := clWhite;
    Bmp.Canvas.Brush.Style := bsSolid;
    Bmp.Canvas.FillRect(0, 0, W, H);
    Bmp.Canvas.Font.Size := FontSize;
    if Bold then Bmp.Canvas.Font.Style := [fsBold];
    Bmp.Canvas.Font.Color := clBlack;
    Bmp.Canvas.Brush.Style := bsClear;
    Bmp.Canvas.TextOut(3, 1, S);
    Img := Bmp.CreateIntfImage;
    try
      SetLength(TexPixels, W * H * 4);
      for py := 0 to H - 1 do
        for px := 0 to W - 1 do begin
          c := Img.Colors[px, py];
          TexPixels[(py * W + px) * 4 + 0] := 0;
          TexPixels[(py * W + px) * 4 + 1] := 0;
          TexPixels[(py * W + px) * 4 + 2] := 0;
          TexPixels[(py * W + px) * 4 + 3] := 255 - (c.red shr 8 + c.green shr 8 + c.blue shr 8) div 3;
        end;
    finally
      Img.Free;
    end;
    glGenTextures(1, @result.TexID);
    glBindTexture(GL_TEXTURE_2D, result.TexID);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, W, H, 0, GL_RGBA, GL_UNSIGNED_BYTE, @TexPixels[0]);
    result.W := W;
    result.H := H;
    result.Built := True;
  finally
    Bmp.Free;
  end;
end;

procedure TChoroMapView.BuildTextures;
var
  i: Integer;
begin
  FreeTextures;
  SetLength(FLabelTex, FCount);
  for i := 0 to FCount - 1 do FLabelTex[i] := CreateTextTexture(FLabel[i], 8, True);
  SetLength(FSymTex, Length(FSym));
  for i := 0 to High(FSym) do FSymTex[i] := CreateTextTexture(FSym[i].Caption, 8, False);
  SetLength(FPlaceTex, Length(FPlace));
  for i := 0 to High(FPlace) do FPlaceTex[i] := CreateTextTexture(FPlace[i], 8, True);
  FTexBuilt := True;
end;

procedure TChoroMapView.FreeTextures;
var
  i: Integer;
begin
  for i := 0 to High(FLabelTex) do
    if FLabelTex[i].Built then glDeleteTextures(1, @FLabelTex[i].TexID);
  for i := 0 to High(FSymTex) do
    if FSymTex[i].Built then glDeleteTextures(1, @FSymTex[i].TexID);
  for i := 0 to High(FPlaceTex) do
    if FPlaceTex[i].Built then glDeleteTextures(1, @FPlaceTex[i].TexID);
  SetLength(FLabelTex, 0);
  SetLength(FSymTex, 0);
  SetLength(FPlaceTex, 0);
  FTexBuilt := False;
end;

// a label centred on (X, Y), or with its left edge at X, on a translucent white box
procedure TChoroMapView.DrawLabel(const Tex: TChoroTexture; X, Y: Double; Centre: Boolean);
var
  x0, y0: Double;
begin
  if not Tex.Built then Exit;
  if Centre then x0 := Round(X - Tex.W / 2) else x0 := Round(X);
  y0 := Round(Y - Tex.H / 2);
  glDisable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 0.72);
  glBegin(GL_QUADS);
    glVertex2d(x0, y0); glVertex2d(x0 + Tex.W, y0);
    glVertex2d(x0 + Tex.W, y0 + Tex.H); glVertex2d(x0, y0 + Tex.H);
  glEnd;
  glEnable(GL_TEXTURE_2D);
  glColor4f(0, 0, 0, 1);
  glBindTexture(GL_TEXTURE_2D, Tex.TexID);
  glBegin(GL_QUADS);
    glTexCoord2f(0, 1); glVertex2d(x0, y0);
    glTexCoord2f(1, 1); glVertex2d(x0 + Tex.W, y0);
    glTexCoord2f(1, 0); glVertex2d(x0 + Tex.W, y0 + Tex.H);
    glTexCoord2f(0, 0); glVertex2d(x0, y0 + Tex.H);
  glEnd;
  glDisable(GL_TEXTURE_2D);
end;

// ---- drawing --------------------------------------------------------------------

function TChoroMapView.RenderScene: Boolean;
var
  a, r, k, s: Integer;
  px, py, x0, y0, x1, y1, rad, ang: Double;

  procedure Ring(Mode: GLenum; First, Last: Integer; const E, N: array of Single);
  var
    j: Integer;
  begin
    glBegin(Mode);
      for j := First to Last do begin
        ToPixel(E[j], N[j], px, py);
        glVertex2d(px, py);
      end;
    glEnd;
  end;

  procedure AreaLines(i: Integer);
  var
    q: Integer;
  begin
    for q := FAreaFirst[i] to FAreaFirst[i + 1] - 1 do
      Ring(GL_LINE_LOOP, FRingStart[q], FRingStart[q + 1] - 1, FPtE, FPtN);
  end;

begin
  result := False;
  if (Width = 0) or (Height = 0) then Exit;
  if not FTexBuilt then BuildTextures;
  UpdateScale;
  glViewport(0, 0, Width, Height);
  glClearColor((clSea and $FF) / 255, ((clSea shr 8) and $FF) / 255, ((clSea shr 16) and $FF) / 255, 1);
  glClearStencil(0);
  glClear(GL_COLOR_BUFFER_BIT or GL_STENCIL_BUFFER_BIT);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity;
  glOrtho(0, Width, 0, Height, -1, 1);
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity;
  glDisable(GL_BLEND);
  glDisable(GL_LINE_SMOOTH);
  glDisable(GL_TEXTURE_2D);

  // ---- fills: each area even-odd into stencil bit 1, then its box in colour ----
  glEnable(GL_STENCIL_TEST);
  glStencilMask($01);
  for a := 0 to FCount - 1 do begin
    ToPixel(FBoxE0[a], FBoxN0[a], x0, y0);
    ToPixel(FBoxE1[a], FBoxN1[a], x1, y1);
    if (x1 < 0) or (x0 > Width) or (y1 < 0) or (y0 > Height) then Continue;
    glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
    glStencilFunc(GL_ALWAYS, 0, $FF);
    glStencilOp(GL_KEEP, GL_KEEP, GL_INVERT);
    for r := FAreaFirst[a] to FAreaFirst[a + 1] - 1 do
      Ring(GL_TRIANGLE_FAN, FRingStart[r], FRingStart[r + 1] - 1, FPtE, FPtN);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glStencilFunc(GL_EQUAL, $01, $01);
    glStencilOp(GL_ZERO, GL_ZERO, GL_ZERO);
    if FColour[a] = clNone then GLColour(NoDataColour) else GLColour(FColour[a]);
    glBegin(GL_QUADS);
      glVertex2d(x0 - 1, y0 - 1); glVertex2d(x1 + 1, y0 - 1);
      glVertex2d(x1 + 1, y1 + 1); glVertex2d(x0 - 1, y1 + 1);
    glEnd;
  end;
  glDisable(GL_STENCIL_TEST);
  glStencilMask($FF);

  // ---- lines ----
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glEnable(GL_LINE_SMOOTH);
  if FShowAreaLines then begin
    glLineWidth(AreaLineWidth);
    glColor4f(1, 1, 1, AreaLineAlpha);
    for a := 0 to FCount - 1 do AreaLines(a);
  end;
  if FShowOutline and (Length(FOutStart) > 1) then begin
    glLineWidth(2.0);
    glColor4f(0.15, 0.15, 0.15, 0.85);
    for r := 0 to High(FOutStart) - 1 do
      Ring(GL_LINE_LOOP, FOutStart[r], FOutStart[r + 1] - 1, FOutE, FOutN);
  end;
  if (FSelected >= 0) and (FSelected < FCount) then begin
    glLineWidth(5.0);
    glColor4f(1, 1, 1, 0.95);
    AreaLines(FSelected);
    glLineWidth(2.6);
    glColor4f(0, 0, 0, 1);
    AreaLines(FSelected);
  end;

  // ---- symbols ----
  if FShowSymbols then
    for s := 0 to High(FSym) do begin
      ToPixel(FSym[s].E, FSym[s].N, px, py);
      rad := FSym[s].RadiusPx;
      if (px < -rad) or (px > Width + rad) or (py < -rad) or (py > Height + rad) then Continue;
      GLColour(FSym[s].Colour, 0.9);
      glBegin(GL_TRIANGLE_FAN);
        glVertex2d(px, py);
        for k := 0 to 32 do begin
          ang := 2 * Pi * k / 32;
          glVertex2d(px + rad * Cos(ang), py + rad * Sin(ang));
        end;
      glEnd;
      glLineWidth(1.4);
      glColor4f(0, 0, 0, 1);
      glBegin(GL_LINE_LOOP);
        for k := 0 to 31 do begin
          ang := 2 * Pi * k / 32;
          glVertex2d(px + rad * Cos(ang), py + rad * Sin(ang));
        end;
      glEnd;
    end;
  glDisable(GL_LINE_SMOOTH);

  // ---- labels: an area's when it is wide enough for the text ----
  if FShowLabels then
    for a := 0 to FCount - 1 do
      if FLabelTex[a].Built and ((FBoxE1[a] - FBoxE0[a]) * FScale > FLabelTex[a].W * 1.5) then begin
        ToPixel(FLabE[a], FLabN[a], px, py);
        if (px > 0) and (px < Width) and (py > 0) and (py < Height) then DrawLabel(FLabelTex[a], px, py, True);
      end;
  if FShowLabels then
    for a := 0 to High(FPlaceTex) do
      if FPlaceTex[a].Built then begin
        ToPixel(FPlaceE[a], FPlaceN[a], px, py);
        if (px > 0) and (px < Width) and (py > 0) and (py < Height) then DrawLabel(FPlaceTex[a], px, py, True);
      end;
  if FShowSymbols then
    for s := 0 to High(FSym) do begin
      ToPixel(FSym[s].E, FSym[s].N, px, py);
      if (px > 0) and (px < Width) and (py > 0) and (py < Height) then
        DrawLabel(FSymTex[s], px + FSym[s].RadiusPx + 2, py, False);
    end;
  glDisable(GL_BLEND);
  result := True;
end;

procedure TChoroMapView.Paint;
begin
  if not MakeCurrent then Exit;
  if RenderScene then SwapBuffers;
end;

procedure TChoroMapView.Resize;
begin
  inherited Resize;
  Invalidate;
end;

// ---- mouse ----------------------------------------------------------------------

procedure TChoroMapView.MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseDown(Button, Shift, X, Y);
  if Button <> mbLeft then Exit;
  FDragging := True;
  FDragged := False;
  FDragX := X;
  FDragY := Y;
  FDragCenE := FCenE;
  FDragCenN := FCenN;
end;

procedure TChoroMapView.MouseMove(Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseMove(Shift, X, Y);
  if not FDragging then Exit;
  if (Abs(X - FDragX) > 3) or (Abs(Y - FDragY) > 3) then FDragged := True;
  if FDragged then begin
    UpdateScale;
    FCenE := FDragCenE - (X - FDragX) / FScale;
    FCenN := FDragCenN + (Y - FDragY) / FScale;
    Invalidate;
  end;
end;

procedure TChoroMapView.MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
var
  E, N: Double;
  i: Integer;
begin
  inherited MouseUp(Button, Shift, X, Y);
  if Button <> mbLeft then Exit;
  FDragging := False;
  if FDragged then Exit;
  UpdateScale;
  ToWorld(X, Height - Y, E, N);
  i := AreaAt(E, N);
  Selected := i;
  if Assigned(FOnSelect) then FOnSelect(Self, i);
end;

function TChoroMapView.DoMouseWheel(Shift: TShiftState; WheelDelta: Integer; MousePos: TPoint): Boolean;
var
  E, N, Z: Double;
begin
  result := True;
  UpdateScale;
  ToWorld(MousePos.X, Height - MousePos.Y, E, N);     // keep this point under the cursor
  if WheelDelta > 0 then Z := FZoom * 1.25 else Z := FZoom / 1.25;
  Z := EnsureRange(Z, MinZoom, MaxZoom);
  if Z = FZoom then Exit;
  FZoom := Z;
  UpdateScale;
  FCenE := E - (MousePos.X - Width / 2) / FScale;
  FCenN := N - (Height - MousePos.Y - Height / 2) / FScale;
  Invalidate;
end;

function TChoroMapView.SaveToPNG(const FileName: string): Boolean;
var
  W, H, px, py, o: Integer;
  Buf: array of Byte;
  Img: TFPMemoryImage;
  Writer: TFPWriterPNG;
  col: TFPColor;
begin
  result := False;
  if not HandleAllocated or not MakeCurrent then Exit;
  if not RenderScene then Exit;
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
    for py := 0 to H - 1 do
      for px := 0 to W - 1 do begin
        o := ((H - 1 - py) * W + px) * 4;
        col.red := Buf[o] * 257;
        col.green := Buf[o + 1] * 257;
        col.blue := Buf[o + 2] * 257;
        col.alpha := alphaOpaque;
        Img.Colors[px, py] := col;
      end;
    Img.SaveToFile(FileName, Writer);
    result := True;
  finally
    Writer.Free;
    Img.Free;
  end;
  Invalidate;
end;

end.
