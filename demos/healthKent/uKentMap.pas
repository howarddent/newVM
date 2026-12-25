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

unit uKentMap;

{*******************************************************************************

     TKentMapView - the healthKent demo's map: an OpenGL (TOpenGLControl)
     map of Kent and Medway's 1107 LSOAs (uKentData, British National Grid
     coordinates drawn as they are), each filled with the colour of its
     population density, a deprivation decile, or the expected heart
     attack and stroke admissions (per km2, or as a risk-factor ratio
     against England - SetColouring's Domain 0 or 1), with optional
     district and LSOA outlines, towns over 50,000 and of 10,000-50,000, motorways, trunk
     roads, primary A roads, railways, rivers and canals, the population barycentre, the
     heart attack and stroke barycentre (weighted by expected admissions)
     and
     geographic centre. Built on uCountyMap (CanterburyRain). The
     admissions follow uKentData's chosen event kind (MI + stroke, MI or
     STEMI): its density scale, barycentre label and best single site
     (call EventKindChanged after SetCvdEventKind).

     PHYSICAL (kcmPhysical): the land is uKentRelief's shaded relief (OS
     Terrain 50 on 100 m cells), one GL texture over the grid's box drawn
     where the land stencil is set, built on first use; LSOAs outside the
     chosen areas get a translucent grey wash instead of a solid fill.
     Rivers (ShowRivers) are OSM rivers and canals, drawn under the
     railways and roads, the main ones heavier.

     SUB-AREAS (SetAreas): LSOAs outside the chosen North/East/West Kent
     areas are drawn grey whatever the fill, the chosen districts get a
     heavier outline, and ResetView fits the chosen districts. When more
     than one area is chosen, SetAreaCentre gives each its own population
     barycentre, heart attack and stroke barycentre and geographic centre,
     drawn smaller than the combined ones, the population one labelled
     with the area's name.

     FILLING AND CLIPPING (stencil, 8 bits):
       bit $80  land - every district (coastline-clipped) ring drawn as a
                triangle fan with INVERT: the even-odd rule
       bit $01  one LSOA at a time, the same way; then a quad over its
                bounding box drawn in its colour where the stencil is
                $81 (in this LSOA AND on land), clearing bit $01 again
     The LSOA boundaries run to mean low water, so the land test is what
     keeps the mudflats of the Thames, Medway and Swale estuaries sea-
     coloured. Routes and LSOA outlines are drawn where bit $80 is set, so
     roads and railways stop at the coast and at the area's edge.
     Needs StencilBits := 8 in the constructor.

     DRIVE TIMES (kcmDrive, SetDriveDomain): the fill is each LSOA's
     modelled drive time to the chosen hospital (or the nearer/nearest of
     several) in 10-minute bands, and the isochrones - 15, 30, 45 and 60
     minutes, from a 500 m grid - follow the speed scenario
     (SetDriveScenario: free-flow, morning peak, blue light) and are drawn on land, over any fill, when
     ShowIsochrones is set; the longest line of each is labelled. Hospitals
     (ShowHospitals) are red squares with a white cross, the chosen ones
     larger; with them, the best single site for the scenario is a green
     star (larger when it is the chosen domain).

     VIEW: wheel zooms about the cursor (1x .. 40x), a left drag pans, a
     left click without a drag selects the LSOA under the cursor
     (OnSelectLsoa), ResetView fits the whole area again.

     LABELS: town names and the two centres' captions are text textures
     (TVMPlot2D's technique: the LCL draws the string on a bitmap, its
     darkness becomes the alpha), drawn on a translucent white box so
     they read over any fill.

     Like TVMPlot2D, Paint is MakeCurrent + RenderScene + SwapBuffers, and
     SaveToPNG renders and reads the back buffer before any swap.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Controls, Graphics,
  IntfGraphics, FPImage, FPWritePNG,
  GL, OpenGLContext, uVMGLControl,
  uKentData, uKentRelief;

type
  TKentColourMode = (kcmNone, kcmDensity, kcmDeprivation, kcmCvd, kcmDrive, kcmPhysical);
  TSelectLsoaEvent = procedure(Sender: TObject; Lsoa: Integer) of object;

  TKentCentres = record
    BE, BN, CE, CN, GE, GN: Double;   // population, admissions, geographic
  end;

  TKentTextTexture = record
    TexID: GLuint;
    W, H: Integer;
    Built: Boolean;
  end;

  { TKentMapView }

  TKentMapView = class(TVMGLControl)  // not TOpenGLControl: see Graphs/uVMGLControl.pas (Cocoa paint leak)
  private
    FMode: TKentColourMode;
    FDomain: Integer;
    FShowDistricts, FShowLsoaLines, FShowTowns, FShowSmallTowns: Boolean;
    FShowSussex: Boolean;           // East Sussex, map context only
    FShowMotorways, FShowTrunk, FShowPrimary, FShowRail, FShowRivers: Boolean;
    FReliefTex: GLuint;             // the shaded relief, built on first use
    FReliefBuilt: Boolean;
    FShowBarycentre, FShowGeoCentre, FShowCvdBarycentre: Boolean;
    FShowIsochrones, FShowHospitals, FShowMedians, FShowQuarters: Boolean;
    FQuarterHosp: array[0..3] of Integer;    // the population quarters' chosen hospitals
    FQuarterText: array[0..3] of string;
    FMedE, FMedN, FMedA1, FMedA2: Double;
    FMedQ: array[0..3] of Double;
    FDriveDomain, FDriveScenario: Integer;
    FIsoLabel: array[0..3] of Integer;   // longest line of each level, -1 none
    FBaryE, FBaryN, FGeoE, FGeoN, FCvdE, FCvdN: Double;
    FSelected: Integer;
    FAreas: TAreaSet;
    FLsoaOn, FDistrictOn: TBoolArray;
    FAreaC: array[0..AreaCount - 1] of TKentCentres;
    FOnSelectLsoa: TSelectLsoaEvent;
    FOnViewChange: TNotifyEvent;
    // view: full extent, zoom about a centre
    FEMin, FEMax, FNMin, FNMax: Double;
    FZoom, FCenE, FCenN: Double;
    FScale: Double;                 // pixels per metre at the current zoom
    // mouse
    FDragging, FDragged: Boolean;
    FDragX, FDragY: Integer;
    FDragCenE, FDragCenN: Double;
    // labels
    FTownTex: array[0..TownCount - 1] of TKentTextTexture;
    FSmallTownTex: array[0..SmallTownCount - 1] of TKentTextTexture;
    FSussexTownTex: array[0..SussexTownCount - 1] of TKentTextTexture;
    FSussexTex: TKentTextTexture;
    FBaryTex, FGeoTex, FCvdTex: TKentTextTexture;
    FAreaTex: array[0..AreaCount - 1] of TKentTextTexture;
    FHospTex: array[0..HospitalCount - 1] of TKentTextTexture;
    FIsoTex: array[0..3] of TKentTextTexture;
    FBestTex: TKentTextTexture;
    FQuadTex: array[0..3] of TKentTextTexture;
    FQuarterTex: array[0..3] of TKentTextTexture;
    FTexBuilt: Boolean;
    procedure UpdateScale;
    procedure ToPixel(E, N: Double; out PX, PY: Double);
    procedure ToWorld(PX, PY: Double; out E, N: Double);
    function RenderScene: Boolean;
    procedure DrawRoutes;
    procedure DrawRivers;
    procedure DrawRelief;
    procedure DrawMarkers;
    procedure DrawIsochrones;
    procedure FindIsoLabels;
    procedure DrawIsoLabels;
    procedure DrawHospitals;
    procedure DrawBestSite;
    procedure DrawMedianLines;
    procedure DrawQuarters;
    procedure BuildTextures;
    procedure FreeTextures;
    function CreateTextTexture(const S: string; FontSize: Integer; Bold: Boolean): TKentTextTexture;
    procedure DrawLabel(const Tex: TKentTextTexture; X, Y: Double; LeftAlign: Boolean);
    procedure SetBool(var F: Boolean; V: Boolean);
    procedure SetSelected(AValue: Integer);
    procedure SetShowDistricts(V: Boolean);
    procedure SetShowLsoaLines(V: Boolean);
    procedure SetShowTowns(V: Boolean);
    procedure SetShowSmallTowns(V: Boolean);
    procedure SetShowSussex(V: Boolean);
    procedure DrawSussexLabels;
    procedure SetShowMotorways(V: Boolean);
    procedure SetShowTrunk(V: Boolean);
    procedure SetShowPrimary(V: Boolean);
    procedure SetShowRail(V: Boolean);
    procedure SetShowRivers(V: Boolean);
    procedure SetShowBarycentre(V: Boolean);
    procedure SetShowGeoCentre(V: Boolean);
    procedure SetShowCvdBarycentre(V: Boolean);
    procedure SetShowIsochrones(V: Boolean);
    procedure SetShowHospitals(V: Boolean);
    procedure SetShowMedians(V: Boolean);
    procedure SetShowQuarters(V: Boolean);
  protected
    procedure MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    procedure MouseMove(Shift: TShiftState; X, Y: Integer); override;
    procedure MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    function DoMouseWheel(Shift: TShiftState; WheelDelta: Integer; MousePos: TPoint): Boolean; override;
  public
    constructor Create(TheOwner: TComponent); override;
    destructor Destroy; override;
    procedure Paint; override;
    procedure Resize; override;
    procedure SetColouring(AMode: TKentColourMode; ADomain: Integer);
    procedure SetBarycentre(E, N: Double);
    procedure SetGeoCentre(E, N: Double);
    procedure SetCvdBarycentre(E, N: Double);
    // admissions' weighted median lines and the quadrant shares (NW, NE, SW, SE, %)
    // (E, N) where they cross; A1, A2 their bearings, degrees clockwise from north
    procedure SetMedianLines(E, N, A1, A2: Double; const Q: array of Double);
    procedure SetDriveDomain(D: Integer);      // isochrones and hospital highlight
    // the population quarters' chosen hospitals and labels (NW, NE, SW, SE)
    procedure SetQuarters(const Hosp: array of Integer; const Labels: array of string);
    procedure SetDriveScenario(S: Integer);    // 0 free-flow, 1 peak, 2 blue light
    // after SetCvdEventKind: the best site, its isochrones and the labels follow the kind
    procedure EventKindChanged;
    procedure AmbulanceChanged;
    procedure SetAreas(S: TAreaSet);
    procedure SetAreaCentre(Area: Integer; const C: TKentCentres);   // NaN BE hides it
    procedure ResetView;
    // centre the view on (E, N) at zoom AZoom (1 = whole area)
    procedure SetView(E, N, AZoom: Double);
    function SaveToPNG(const FileName: string): Boolean;
    property Zoom: Double read FZoom;
    property Areas: TAreaSet read FAreas;
    property Selected: Integer read FSelected write SetSelected;    // -1 none
    property ShowDistricts: Boolean read FShowDistricts write SetShowDistricts;
    property ShowLsoaLines: Boolean read FShowLsoaLines write SetShowLsoaLines;
    property ShowTowns: Boolean read FShowTowns write SetShowTowns;
    // built-up areas of 10,000 to 50,000: a smaller dot and label
    property ShowSmallTowns: Boolean read FShowSmallTowns write SetShowSmallTowns;
    // East Sussex (with Brighton and Hove): its districts and its towns of over
    // 10,000 in outline, as context; none of it is in any figure. The towns follow
    // the two town layers. While shown, the whole-area view takes it in.
    property ShowSussex: Boolean read FShowSussex write SetShowSussex;
    property ShowMotorways: Boolean read FShowMotorways write SetShowMotorways;
    property ShowTrunk: Boolean read FShowTrunk write SetShowTrunk;
    property ShowPrimary: Boolean read FShowPrimary write SetShowPrimary;
    property ShowRail: Boolean read FShowRail write SetShowRail;
    property ShowRivers: Boolean read FShowRivers write SetShowRivers;
    property ShowBarycentre: Boolean read FShowBarycentre write SetShowBarycentre;
    property ShowGeoCentre: Boolean read FShowGeoCentre write SetShowGeoCentre;
    property ShowCvdBarycentre: Boolean read FShowCvdBarycentre write SetShowCvdBarycentre;
    property ShowIsochrones: Boolean read FShowIsochrones write SetShowIsochrones;
    property ShowHospitals: Boolean read FShowHospitals write SetShowHospitals;
    property ShowMedianLines: Boolean read FShowMedians write SetShowMedians;
    property ShowQuarters: Boolean read FShowQuarters write SetShowQuarters;
    property DriveDomain: Integer read FDriveDomain;
    property DriveScenario: Integer read FDriveScenario;
    property OnSelectLsoa: TSelectLsoaEvent read FOnSelectLsoa write FOnSelectLsoa;
    property OnViewChange: TNotifyEvent read FOnViewChange write FOnViewChange;
  end;

const
  DensityLo = 10.0;       // people per km2, bottom of the (log) colour scale
  DensityHi = 15000.0;    // top
  // expected admissions per km2 a year (log scale), per event kind
  // (MI + stroke, MI, STEMI): the kinds' totals are about 1 : 0.44 : 0.16
  CvdDensityLoOf: array[0..CvdEventKindCount - 1] of Double = (0.03, 0.01, 0.005);
  CvdDensityHiOf: array[0..CvdEventKindCount - 1] of Double = (50.0, 20.0, 8.0);
  CvdRatioSpan = 1.7;     // ratio scale 1/1.7 .. 1.7, log, white at 1
  clSea = TColor($EFE3CF);          // BGR: RGB(207, 227, 239)
  clLand = TColor($E9EFF2);         // RGB(242, 239, 233)
  clMotorway = TColor($B5550F);     // RGB(15, 85, 181)
  clTrunk = TColor($3A8A1F);        // RGB(31, 138, 58)
  clPrimary = TColor($0062C8);      // RGB(200, 98, 0)
  clRail = TColor($303030);
  clRiver = TColor($E6A03C);         // RGB(60, 160, 230): lighter than the motorways
  clBary = TColor($1C1CD8);         // RGB(216, 28, 28)
  clCvdBary = TColor($A01E8C);      // RGB(140, 30, 160)
  clOutside = TColor($CFCFCF);      // LSOAs outside the chosen areas
  clSussexLand = TColor($DCE2E5);   // RGB(229, 226, 220): East Sussex, not in the figures
  clSussexTown = TColor($A0B4C8);   // RGB(200, 180, 160): its built-up areas
  clSussexLine = TColor($3C5A78);   // RGB(120, 90, 60): their outlines
  clHospital = TColor($2020C8);     // RGB(200, 32, 32)
  clBestSite = TColor($3C8C14);     // RGB(20, 140, 60)
  clMedian = TColor($A05000);       // RGB(0, 80, 160)
  clQuarter = TColor($00508C);      // RGB(140, 80, 0)
  clBestZone = TColor($1E5A00);     // RGB(0, 90, 30), the star's outline: the drive fill is green near it
  clIsochrone = TColor($9900D6);    // RGB(214, 0, 153)
  DriveBandMinutes = 10;            // fill bands
  DriveBandCount = 7;               // 0-10 .. 50-60, 60+
  IsoLevelCount = 4;
  IsoLevels: array[0..IsoLevelCount - 1] of Integer = (15, 30, 45, 60);

// fill colours, shared with the form's legend
function DensityColour(D: Double): TColor;           // people per km2
function DecileColour(Decile: Integer): TColor;      // 1 (most deprived) .. 10
function CvdDensityColour(D: Double): TColor;        // admissions per km2 a year
// the chosen event kind's density scale
function CvdDensityLo: Double;
function CvdDensityHi: Double;
function CvdRatioColour(R: Double): TColor;          // against England, 1 = white
function DriveBandColour(Band: Integer): TColor;  // 0 .. DriveBandCount - 1
function DriveColour(Minutes: Double): TColor;
function LsoaFillColour(Mode: TKentColourMode; Domain, i: Integer; Scenario: Integer = 0): TColor;

implementation

const
  MarginPx = 10;
  MinZoom = 1.0;
  MaxZoom = 40.0;
  QuadName: array[0..3] of string = ('NW', 'NE', 'SW', 'SE');

type
  TRGB = record r, g, b: Byte; end;
  TBox = record Left, Top, Right, Bottom: Double; end;   // a label's box, pixels

const
  // ColorBrewer Purples, 9 classes
  PurpleStops: array[0..8] of TRGB = (
    (r: 252; g: 251; b: 253), (r: 239; g: 237; b: 245), (r: 218; g: 218; b: 235),
    (r: 188; g: 189; b: 220), (r: 158; g: 154; b: 200), (r: 128; g: 125; b: 186),
    (r: 106; g: 81; b: 163), (r: 84; g: 39; b: 143), (r: 63; g: 0; b: 125));
  // ColorBrewer RdBu, 10 classes: decile 1 (most deprived) dark red .. 10 dark blue
  DecileStops: array[1..10] of TRGB = (
    (r: 103; g: 0; b: 31), (r: 178; g: 24; b: 43), (r: 214; g: 96; b: 77),
    (r: 244; g: 165; b: 130), (r: 253; g: 219; b: 199), (r: 209; g: 229; b: 240),
    (r: 146; g: 197; b: 222), (r: 67; g: 147; b: 195), (r: 33; g: 102; b: 172),
    (r: 5; g: 48; b: 97));

  // ColorBrewer YlOrRd, 9 classes
  HeatStops: array[0..8] of TRGB = (
    (r: 255; g: 255; b: 204), (r: 255; g: 237; b: 160), (r: 254; g: 217; b: 118),
    (r: 254; g: 178; b: 76), (r: 253; g: 141; b: 60), (r: 252; g: 78; b: 42),
    (r: 227; g: 26; b: 28), (r: 189; g: 0; b: 38), (r: 128; g: 0; b: 38));
  // ColorBrewer RdBu, 9 classes, blue (lower risk) .. red (higher)
  RatioStops: array[0..8] of TRGB = (
    (r: 33; g: 102; b: 172), (r: 67; g: 147; b: 195), (r: 146; g: 197; b: 222),
    (r: 209; g: 229; b: 240), (r: 247; g: 247; b: 247), (r: 253; g: 219; b: 199),
    (r: 244; g: 165; b: 130), (r: 214; g: 96; b: 77), (r: 178; g: 24; b: 43));

  // ColorBrewer RdYlGn, 7 classes, reversed: near green .. far red
  DriveStops: array[0..DriveBandCount - 1] of TRGB = (
    (r: 26; g: 152; b: 80), (r: 145; g: 207; b: 96), (r: 217; g: 239; b: 139),
    (r: 255; g: 255; b: 191), (r: 254; g: 224; b: 139), (r: 252; g: 141; b: 89),
    (r: 215; g: 48; b: 39));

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

function DensityColour(D: Double): TColor;
begin
  if IsNan(D) or (D <= 0) then Exit(clLand);
  result := Ramp(PurpleStops, (Log10(D) - Log10(DensityLo)) / (Log10(DensityHi) - Log10(DensityLo)));
end;

function CvdDensityLo: Double; begin result := CvdDensityLoOf[CvdEventKind]; end;
function CvdDensityHi: Double; begin result := CvdDensityHiOf[CvdEventKind]; end;

function CvdDensityColour(D: Double): TColor;
begin
  if IsNan(D) or (D <= 0) then Exit(clLand);
  result := Ramp(HeatStops, (Log10(D) - Log10(CvdDensityLo)) / (Log10(CvdDensityHi) - Log10(CvdDensityLo)));
end;

function CvdRatioColour(R: Double): TColor;
begin
  if IsNan(R) or (R <= 0) then Exit(clLand);
  result := Ramp(RatioStops, 0.5 + 0.5 * Ln(R) / Ln(CvdRatioSpan));
end;

function DecileColour(Decile: Integer): TColor;
begin
  Decile := EnsureRange(Decile, 1, 10);
  with DecileStops[Decile] do result := RGBToColor(r, g, b);
end;

function DriveBandColour(Band: Integer): TColor;
begin
  with DriveStops[EnsureRange(Band, 0, DriveBandCount - 1)] do result := RGBToColor(r, g, b);
end;

function DriveColour(Minutes: Double): TColor;
begin
  if IsNan(Minutes) then Exit(clLand);
  // with the 999 ambulance on, the bands start at TimeShift (60 min)
  result := DriveBandColour(Max(0, Floor((Minutes - TimeShift) / DriveBandMinutes)));
end;

function LsoaFillColour(Mode: TKentColourMode; Domain, i: Integer; Scenario: Integer): TColor;
begin
  case Mode of
    kcmDrive: result := DriveColour(LsoaDriveMinutes(i, Domain, Scenario));
    kcmDensity: result := DensityColour(LsoaDensity(i));
    kcmDeprivation: result := DecileColour(LsoaDecileOf(i, Domain));
    kcmCvd:
      if Domain = 0 then result := CvdDensityColour(LsoaCvdDensity(i))
      else result := CvdRatioColour(LsoaCvdRatio(i));
  else
    result := clLand;
  end;
end;

procedure GLColour(C: TColor; Alpha: Single = 1);
begin
  C := ColorToRGB(C);
  glColor4f((C and $FF) / 255, ((C shr 8) and $FF) / 255, ((C shr 16) and $FF) / 255, Alpha);
end;

{ TKentMapView }

constructor TKentMapView.Create(TheOwner: TComponent);
var
  k: Integer;
begin
  inherited Create(TheOwner);
  StencilBits := 8;
  FSelected := -1;
  for k := 0 to 3 do FQuarterHosp[k] := -1;
  FMode := kcmDensity;
  FShowDistricts := True;
  FShowTowns := True;
  FShowSussex := True;
  FShowMotorways := True;
  FShowTrunk := True;
  FShowRail := True;
  FShowBarycentre := True;
  FDriveDomain := -1;
  FDriveScenario := 0;
  SetDriveDomain(DriveNearestDomain);
  FBaryE := NaN;
  FGeoE := NaN;
  FCvdE := NaN;
  FMedE := NaN;
  for k := 0 to AreaCount - 1 do FAreaC[k].BE := NaN;
  SetAreas(AllAreas);
end;

destructor TKentMapView.Destroy;
begin
  if HandleAllocated and MakeCurrent then begin
    FreeTextures;
    if FReliefBuilt then glDeleteTextures(1, @FReliefTex);
  end;
  inherited Destroy;
end;

// the chosen areas: grey the rest and fit the view to the chosen districts
procedure TKentMapView.SetAreas(S: TAreaSet);
var
  d, r, k: Integer;
  any: Boolean;
begin
  FAreas := S;
  FLsoaOn := AreaLsoaMask(S);
  FDistrictOn := AreaDistrictMask(S);
  any := False;
  for d := 0 to DistrictCount - 1 do begin
    if not FDistrictOn[d] and (S <> []) then Continue;
    for r := DistrictRingFirst[d] to DistrictRingFirst[d + 1] - 1 do
      for k := DistrictRingStart[r] to DistrictRingStart[r + 1] - 1 do begin
        if not any then begin
          FEMin := DistrictPtE[k]; FEMax := FEMin;
          FNMin := DistrictPtN[k]; FNMax := FNMin;
          any := True;
        end;
        FEMin := Min(FEMin, DistrictPtE[k]); FEMax := Max(FEMax, DistrictPtE[k]);
        FNMin := Min(FNMin, DistrictPtN[k]); FNMax := Max(FNMax, DistrictPtN[k]);
      end;
  end;
  // the whole area's view takes in East Sussex while it is shown
  if FShowSussex and ((S = AllAreas) or (S = [])) then
    for k := 0 to High(SussexDistrictPtE) do begin
      FEMin := Min(FEMin, SussexDistrictPtE[k]); FEMax := Max(FEMax, SussexDistrictPtE[k]);
      FNMin := Min(FNMin, SussexDistrictPtN[k]); FNMax := Max(FNMax, SussexDistrictPtN[k]);
    end;
  ResetView;
end;

procedure TKentMapView.SetAreaCentre(Area: Integer; const C: TKentCentres);
begin
  FAreaC[Area] := C;
  Invalidate;
end;

procedure TKentMapView.ResetView;
begin
  FZoom := 1;
  FCenE := (FEMin + FEMax) / 2;
  FCenN := (FNMin + FNMax) / 2;
  Invalidate;
  if Assigned(FOnViewChange) then FOnViewChange(Self);
end;

procedure TKentMapView.SetView(E, N, AZoom: Double);
begin
  FZoom := EnsureRange(AZoom, MinZoom, MaxZoom);
  FCenE := E;
  FCenN := N;
  Invalidate;
  if Assigned(FOnViewChange) then FOnViewChange(Self);
end;

procedure TKentMapView.UpdateScale;
begin
  FScale := FZoom * Min((Width - 2 * MarginPx) / (FEMax - FEMin), (Height - 2 * MarginPx) / (FNMax - FNMin));
end;

procedure TKentMapView.ToPixel(E, N: Double; out PX, PY: Double);
begin
  PX := Width / 2 + (E - FCenE) * FScale;
  PY := Height / 2 + (N - FCenN) * FScale;
end;

procedure TKentMapView.ToWorld(PX, PY: Double; out E, N: Double);
begin
  E := FCenE + (PX - Width / 2) / FScale;
  N := FCenN + (PY - Height / 2) / FScale;
end;

procedure TKentMapView.SetColouring(AMode: TKentColourMode; ADomain: Integer);
begin
  FMode := AMode;
  if AMode = kcmDrive then begin
    FDomain := EnsureRange(ADomain, 0, DriveChoiceCount - 1);
    SetDriveDomain(FDomain);
  end else
    FDomain := EnsureRange(ADomain, 0, DomainCount - 1);
  Invalidate;
end;

procedure TKentMapView.SetDriveDomain(D: Integer);
begin
  D := EnsureRange(D, 0, DriveChoiceCount - 1);
  if D = FDriveDomain then Exit;
  FDriveDomain := D;
  FindIsoLabels;
end;

// the 999 ambulance option changed: the fill and the isochrone labels follow
procedure TKentMapView.AmbulanceChanged;
begin
  FTexBuilt := False;
  Invalidate;
end;

procedure TKentMapView.EventKindChanged;
begin
  FTexBuilt := False;
  FindIsoLabels;
end;

procedure TKentMapView.SetDriveScenario(S: Integer);
begin
  S := EnsureRange(S, 0, DriveScenarioCount - 1);
  if S = FDriveScenario then Exit;
  FDriveScenario := S;
  FindIsoLabels;
end;

// the longest line of each isochrone level, for its label
procedure TKentMapView.FindIsoLabels;
var
  k, j, lv: Integer;
  best: array[0..IsoLevelCount - 1] of Double;
  l: Double;
begin
  for lv := 0 to IsoLevelCount - 1 do begin FIsoLabel[lv] := -1; best[lv] := 0; end;
  for k := 0 to IsoCount - 1 do begin
    if (IsoDomain[k] <> DriveDataDomain(FDriveDomain)) or (IsoScenario[k] <> FDriveScenario) then Continue;
    lv := 0;
    while (lv < IsoLevelCount - 1) and (IsoLevels[lv] <> IsoMinutes[k]) do Inc(lv);
    l := 0;
    for j := IsoStart[k] + 1 to IsoStart[k + 1] - 1 do
      l := l + Hypot(IsoPtE[j] - IsoPtE[j - 1], IsoPtN[j] - IsoPtN[j - 1]);
    if l > best[lv] then begin best[lv] := l; FIsoLabel[lv] := k; end;
  end;
  Invalidate;
end;

procedure TKentMapView.SetBarycentre(E, N: Double);
begin
  FBaryE := E;
  FBaryN := N;
  Invalidate;
end;

procedure TKentMapView.SetCvdBarycentre(E, N: Double);
begin
  FCvdE := E;
  FCvdN := N;
  Invalidate;
end;

procedure TKentMapView.SetQuarters(const Hosp: array of Integer; const Labels: array of string);
var
  k: Integer;
begin
  for k := 0 to 3 do begin
    FQuarterHosp[k] := Hosp[k];
    FQuarterText[k] := Labels[k];
  end;
  FTexBuilt := False;
  Invalidate;
end;

procedure TKentMapView.SetMedianLines(E, N, A1, A2: Double; const Q: array of Double);
var
  k: Integer;
begin
  FMedE := E;
  FMedN := N;
  FMedA1 := A1;
  FMedA2 := A2;
  for k := 0 to 3 do FMedQ[k] := Q[k];
  FTexBuilt := False;
  Invalidate;
end;

procedure TKentMapView.SetGeoCentre(E, N: Double);
begin
  FGeoE := E;
  FGeoN := N;
  Invalidate;
end;

procedure TKentMapView.SetBool(var F: Boolean; V: Boolean);
begin
  if F = V then Exit;
  F := V;
  Invalidate;
end;

procedure TKentMapView.SetSelected(AValue: Integer);
begin
  if FSelected = AValue then Exit;
  FSelected := AValue;
  Invalidate;
end;

procedure TKentMapView.SetShowDistricts(V: Boolean); begin SetBool(FShowDistricts, V); end;
procedure TKentMapView.SetShowLsoaLines(V: Boolean); begin SetBool(FShowLsoaLines, V); end;
procedure TKentMapView.SetShowTowns(V: Boolean); begin SetBool(FShowTowns, V); end;
procedure TKentMapView.SetShowSmallTowns(V: Boolean); begin SetBool(FShowSmallTowns, V); end;

procedure TKentMapView.SetShowSussex(V: Boolean);
begin
  if V = FShowSussex then Exit;
  FShowSussex := V;
  SetAreas(FAreas);              // refits the whole-area view
end;
procedure TKentMapView.SetShowMotorways(V: Boolean); begin SetBool(FShowMotorways, V); end;
procedure TKentMapView.SetShowTrunk(V: Boolean); begin SetBool(FShowTrunk, V); end;
procedure TKentMapView.SetShowPrimary(V: Boolean); begin SetBool(FShowPrimary, V); end;
procedure TKentMapView.SetShowRail(V: Boolean); begin SetBool(FShowRail, V); end;
procedure TKentMapView.SetShowRivers(V: Boolean); begin SetBool(FShowRivers, V); end;
procedure TKentMapView.SetShowBarycentre(V: Boolean); begin SetBool(FShowBarycentre, V); end;
procedure TKentMapView.SetShowGeoCentre(V: Boolean); begin SetBool(FShowGeoCentre, V); end;
procedure TKentMapView.SetShowCvdBarycentre(V: Boolean); begin SetBool(FShowCvdBarycentre, V); end;
procedure TKentMapView.SetShowIsochrones(V: Boolean); begin SetBool(FShowIsochrones, V); end;
procedure TKentMapView.SetShowHospitals(V: Boolean); begin SetBool(FShowHospitals, V); end;
procedure TKentMapView.SetShowMedians(V: Boolean); begin SetBool(FShowMedians, V); end;
procedure TKentMapView.SetShowQuarters(V: Boolean); begin SetBool(FShowQuarters, V); end;

// ---- text ---------------------------------------------------------------------

function TKentMapView.CreateTextTexture(const S: string; FontSize: Integer;
  Bold: Boolean): TKentTextTexture;
var
  Bmp: TBitmap;
  Img: TLazIntfImage;
  x, y, W, H: Integer;
  c: TFPColor;
  TexPixels: array of Byte;
begin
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
      for y := 0 to H - 1 do
        for x := 0 to W - 1 do begin
          c := Img.Colors[x, y];
          TexPixels[(y * W + x) * 4 + 0] := 0;
          TexPixels[(y * W + x) * 4 + 1] := 0;
          TexPixels[(y * W + x) * 4 + 2] := 0;
          TexPixels[(y * W + x) * 4 + 3] := 255 - (c.red shr 8 + c.green shr 8 + c.blue shr 8) div 3;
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

procedure TKentMapView.BuildTextures;
var
  i: Integer;
begin
  FreeTextures;
  for i := 0 to TownCount - 1 do
    FTownTex[i] := CreateTextTexture(TownName[i], 9, True);
  for i := 0 to SmallTownCount - 1 do
    // map labels stop at the first comma: 'Longfield, New Ash Green and Hartley' -> 'Longfield'
    if Pos(',', SmallTownName[i]) > 0 then
      FSmallTownTex[i] := CreateTextTexture(Copy(SmallTownName[i], 1, Pos(',', SmallTownName[i]) - 1), 8, False)
    else
      FSmallTownTex[i] := CreateTextTexture(SmallTownName[i], 8, False);
  for i := 0 to SussexTownCount - 1 do
    FSussexTownTex[i] := CreateTextTexture(SussexTownName[i], IfThen(SussexTownPop[i] > TownMinPopulation, 9, 8),
                                           SussexTownPop[i] > TownMinPopulation);
  FSussexTex := CreateTextTexture('EAST SUSSEX - shown for context, not in the figures', 9, True);
  FBaryTex := CreateTextTexture('population barycentre', 9, True);
  FGeoTex := CreateTextTexture('geographic centre', 9, True);
  FCvdTex := CreateTextTexture(CvdEventText + ' barycentre', 9, True);
  for i := 0 to AreaCount - 1 do
    FAreaTex[i] := CreateTextTexture(AreaName[i], 9, True);
  for i := 0 to HospitalCount - 1 do
    FHospTex[i] := CreateTextTexture(HospitalShort[i], 9, True);
  for i := 0 to IsoLevelCount - 1 do
    FIsoTex[i] := CreateTextTexture(IntToStr(Round(IsoLevels[i] + AmbulanceMinutes)) + ' min', 8, True);
  if CvdEventKind = 0 then FBestTex := CreateTextTexture('best single site', 9, True)
  else FBestTex := CreateTextTexture('best single site (' + CvdEventKindShort[CvdEventKind] + ')', 9, True);
  for i := 0 to 3 do
    if not IsNan(FMedE) then
      FQuadTex[i] := CreateTextTexture(Format('%s %.1f %%', [QuadName[i], FMedQ[i]]), 9, True);
  for i := 0 to 3 do
    if FQuarterText[i] <> '' then FQuarterTex[i] := CreateTextTexture(FQuarterText[i], 9, True);
  FTexBuilt := True;
end;

procedure TKentMapView.FreeTextures;

  procedure Del(var T: TKentTextTexture);
  begin
    if T.Built then glDeleteTextures(1, @T.TexID);
    T.Built := False;
  end;

var
  i: Integer;
begin
  for i := 0 to TownCount - 1 do Del(FTownTex[i]);
  for i := 0 to SmallTownCount - 1 do Del(FSmallTownTex[i]);
  for i := 0 to SussexTownCount - 1 do Del(FSussexTownTex[i]);
  Del(FSussexTex);
  Del(FBaryTex);
  Del(FGeoTex);
  Del(FCvdTex);
  for i := 0 to AreaCount - 1 do Del(FAreaTex[i]);
  for i := 0 to HospitalCount - 1 do Del(FHospTex[i]);
  for i := 0 to IsoLevelCount - 1 do Del(FIsoTex[i]);
  Del(FBestTex);
  for i := 0 to 3 do Del(FQuadTex[i]);
  for i := 0 to 3 do Del(FQuarterTex[i]);
  FTexBuilt := False;
end;

// a label with its left (or right) edge at X, centred on Y, on a white box
procedure TKentMapView.DrawLabel(const Tex: TKentTextTexture; X, Y: Double; LeftAlign: Boolean);
var
  x0, y0: Double;
begin
  if not Tex.Built then Exit;
  if LeftAlign then x0 := Round(X) else x0 := Round(X) - Tex.W;
  y0 := Round(Y - Tex.H / 2);
  glDisable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 0.78);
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

// ---- drawing ------------------------------------------------------------------

// the shaded relief as one texture over the grid's box, where the stencil
// allows (the caller sets it to land)
procedure TKentMapView.DrawRelief;
var
  Pix: TReliefPixels;
  x0, y0, x1, y1: Double;
begin
  if not FReliefBuilt then begin
    ReliefImage(Pix);
    glGenTextures(1, @FReliefTex);
    glBindTexture(GL_TEXTURE_2D, FReliefTex);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB, ReliefCols, ReliefRows, 0, GL_RGB, GL_UNSIGNED_BYTE, @Pix[0]);
    FReliefBuilt := True;
  end;
  ToPixel(ReliefE0, ReliefN0, x0, y0);
  ToPixel(ReliefE0 + ReliefCols * ReliefCell, ReliefN0 + ReliefRows * ReliefCell, x1, y1);
  glEnable(GL_TEXTURE_2D);
  glBindTexture(GL_TEXTURE_2D, FReliefTex);
  glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);
  glBegin(GL_QUADS);
    glTexCoord2f(0, 0); glVertex2d(x0, y0);
    glTexCoord2f(1, 0); glVertex2d(x1, y0);
    glTexCoord2f(1, 1); glVertex2d(x1, y1);
    glTexCoord2f(0, 1); glVertex2d(x0, y1);
  glEnd;
  glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_MODULATE);
  glDisable(GL_TEXTURE_2D);
end;

// rivers and canals: the main ones heavier, the rest only once zoomed in a little
procedure TKentMapView.DrawRivers;

  procedure Strokes(Kind: Integer);
  var
    r, k: Integer;
    px, py: Double;
  begin
    for r := 0 to RiverCount - 1 do begin
      if RiverKind[r] <> Kind then Continue;
      glBegin(GL_LINE_STRIP);
        for k := RiverStart[r] to RiverStart[r + 1] - 1 do begin
          ToPixel(RiverPtE[k], RiverPtN[k], px, py);
          glVertex2d(px, py);
        end;
      glEnd;
    end;
  end;

var
  zw: Single;
begin
  zw := Min(1.8, 1 + 0.2 * Log2(FZoom));
  GLColour(clRiver, 0.9);
  glLineWidth(1.0 * zw);
  Strokes(RiverMinor);
  GLColour(clRiver);
  glLineWidth(2.4 * zw);
  Strokes(RiverMain);
end;

procedure TKentMapView.DrawRoutes;

  procedure Strokes(Kind: Integer);
  var
    r, k: Integer;
    px, py: Double;
  begin
    for r := 0 to RouteCount - 1 do begin
      if RouteKind[r] <> Kind then Continue;
      glBegin(GL_LINE_STRIP);
        for k := RouteStart[r] to RouteStart[r + 1] - 1 do begin
          ToPixel(RoutePtE[k], RoutePtN[k], px, py);
          glVertex2d(px, py);
        end;
      glEnd;
    end;
  end;

  procedure Road(Kind: Integer; AColour: TColor; W: Single);
  begin
    glColor4f(1, 1, 1, 0.9);                  // casing, so the road reads over any fill
    glLineWidth(W + 2);
    Strokes(Kind);
    GLColour(AColour);
    glLineWidth(W);
    Strokes(Kind);
  end;

var
  zw: Single;
begin
  zw := Min(1.6, 1 + 0.15 * Log2(FZoom));     // a little thicker when zoomed in
  if FShowRivers then DrawRivers;
  if FShowRail then begin
    GLColour(clRail);
    glLineWidth(3 * zw);
    Strokes(RouteRail);
    glEnable(GL_LINE_STIPPLE);                 // the railway's white dashes
    glLineStipple(3, $F0F0);
    glColor4f(1, 1, 1, 1);
    glLineWidth(1.2 * zw);
    Strokes(RouteRail);
    glDisable(GL_LINE_STIPPLE);
  end;
  if FShowPrimary then Road(RoutePrimary, clPrimary, 1.4 * zw);
  if FShowTrunk then Road(RouteTrunk, clTrunk, 2.2 * zw);
  if FShowMotorways then Road(RouteMotorway, clMotorway, 3.0 * zw);
end;

// isochrones of the chosen drive-time domain: white casing, magenta
// line, the half hours heavier (dashes would read as railways)
procedure TKentMapView.DrawIsochrones;

  procedure Strokes(Minutes: Integer);
  var
    k, j: Integer;
    px, py: Double;
  begin
    for k := 0 to IsoCount - 1 do begin
      if (IsoDomain[k] <> DriveDataDomain(FDriveDomain)) or (IsoScenario[k] <> FDriveScenario)
        or (IsoMinutes[k] <> Minutes) then Continue;
      glBegin(GL_LINE_STRIP);
        for j := IsoStart[k] to IsoStart[k + 1] - 1 do begin
          ToPixel(IsoPtE[j], IsoPtN[j], px, py);
          glVertex2d(px, py);
        end;
      glEnd;
    end;
  end;

var
  lv: Integer;
  w: Single;
begin
  for lv := 0 to IsoLevelCount - 1 do begin
    if IsoLevels[lv] mod 30 = 0 then w := 3.0 else w := 1.8;
    glColor4f(1, 1, 1, 0.9);
    glLineWidth(w + 2.5);
    Strokes(IsoLevels[lv]);
    GLColour(clIsochrone);
    glLineWidth(w);
    Strokes(IsoLevels[lv]);
  end;
end;

// each level's label at the middle of its longest line
procedure TKentMapView.DrawIsoLabels;
var
  lv, k, j: Integer;
  x, y: Double;
begin
  for lv := 0 to IsoLevelCount - 1 do begin
    k := FIsoLabel[lv];
    if k < 0 then Continue;
    j := (IsoStart[k] + IsoStart[k + 1] - 1) div 2;
    ToPixel(IsoPtE[j], IsoPtN[j], x, y);
    if (x < 0) or (y < 0) or (x > Width) or (y > Height) then Continue;
    DrawLabel(FIsoTex[lv], x - FIsoTex[lv].W / 2, y, True);
  end;
end;

// red squares with a white cross; the chosen domain's hospitals larger
procedure TKentMapView.DrawHospitals;
var
  h: Integer;
  x, y, r: Double;
  chosen: Boolean;
begin
  for h := 0 to HospitalCount - 1 do begin
    ToPixel(HospitalE[h], HospitalN[h], x, y);
    chosen := DriveDomainHas(FDriveDomain, h);
    if chosen then r := 8 else r := 5.5;
    glColor4f(1, 1, 1, 1);
    glBegin(GL_QUADS);
      glVertex2d(x - r - 1.5, y - r - 1.5); glVertex2d(x + r + 1.5, y - r - 1.5);
      glVertex2d(x + r + 1.5, y + r + 1.5); glVertex2d(x - r - 1.5, y + r + 1.5);
    glEnd;
    if chosen then GLColour(clHospital) else glColor4f(0.55, 0.3, 0.3, 1);
    glBegin(GL_QUADS);
      glVertex2d(x - r, y - r); glVertex2d(x + r, y - r);
      glVertex2d(x + r, y + r); glVertex2d(x - r, y + r);
    glEnd;
    glColor4f(1, 1, 1, 1);
    glBegin(GL_QUADS);                         // the cross
      glVertex2d(x - 0.22 * r, y - 0.7 * r); glVertex2d(x + 0.22 * r, y - 0.7 * r);
      glVertex2d(x + 0.22 * r, y + 0.7 * r); glVertex2d(x - 0.22 * r, y + 0.7 * r);
      glVertex2d(x - 0.7 * r, y - 0.22 * r); glVertex2d(x + 0.7 * r, y - 0.22 * r);
      glVertex2d(x + 0.7 * r, y + 0.22 * r); glVertex2d(x - 0.7 * r, y + 0.22 * r);
    glEnd;
    DrawLabel(FHospTex[h], x + r + 3, y, True);
  end;
end;

// a green five-pointed star at the scenario's best single site
procedure TKentMapView.DrawBestSite;

  procedure Star(x, y, r: Double);
  var
    i: Integer;
    a, rr: Double;
  begin
    glBegin(GL_TRIANGLE_FAN);
      glVertex2d(x, y);
      for i := 0 to 10 do begin
        a := Pi / 2 + Pi * i / 5;
        if Odd(i) then rr := 0.45 * r else rr := r;
        glVertex2d(x + rr * Cos(a), y + rr * Sin(a));   // y up: point at the top
      end;
    glEnd;
  end;

var
  x, y, r: Double;
begin
  ToPixel(BestSiteE[BestSiteIndex(FDriveScenario)], BestSiteN[BestSiteIndex(FDriveScenario)], x, y);
  if FDriveDomain = DriveBestDomain then r := 13 else r := 10;
  glColor4f(1, 1, 1, 1);
  Star(x, y, r + 4);
  GLColour(clBestZone);
  Star(x, y, r + 2);
  GLColour(clBestSite);
  Star(x, y, r);
  DrawLabel(FBestTex, x - FBestTex.W / 2, y + r + 6 + FBestTex.H / 2, True);   // above: the barycentres' and towns' labels sit beside and below it
end;

// the weighted median lines across the chosen areas, with each
// quadrant's share of admissions out towards its corner
procedure TKentMapView.DrawMedianLines;
const
  QuadSE: array[0..3] of Integer = (-1, 1, -1, 1);   // east of line 1?
  QuadSN: array[0..3] of Integer = (1, 1, -1, -1);   // north of line 2?
var
  d1e, d1n, d2e, d2n, far, be, bn, bl, ce, cn, r, ax, ay, bx, by, lx, ly: Double;
  k, pass: Integer;
begin
  if IsNan(FMedE) or IsNan(FMedN) then Exit;
  // unit vectors along the lines: line 1 northwards, line 2 eastwards
  d1e := Sin(DegToRad(FMedA1)); d1n := Cos(DegToRad(FMedA1));
  d2e := Sin(DegToRad(FMedA2)); d2n := Cos(DegToRad(FMedA2));
  far := 2 * (Abs(FEMax - FEMin) + Abs(FNMax - FNMin));   // beyond the area either way
  for pass := 0 to 1 do begin                 // white halo, then the line
    if pass = 0 then begin glColor4f(1, 1, 1, 0.85); glLineWidth(5.0); end
    else begin GLColour(clMedian); glLineWidth(2.4); end;
    glBegin(GL_LINES);
      ToPixel(FMedE - far * d1e, FMedN - far * d1n, ax, ay);
      ToPixel(FMedE + far * d1e, FMedN + far * d1n, bx, by);
      glVertex2d(ax, ay); glVertex2d(bx, by);
      ToPixel(FMedE - far * d2e, FMedN - far * d2n, ax, ay);
      ToPixel(FMedE + far * d2e, FMedN + far * d2n, bx, by);
      glVertex2d(ax, ay); glVertex2d(bx, by);
    glEnd;
  end;
  // labels out along each quadrant's bisector, half as far as the box's
  // corner on that side, kept on screen
  for k := 0 to 3 do begin
    if not FQuadTex[k].Built then Continue;
    be := QuadSN[k] * d1e + QuadSE[k] * d2e;
    bn := QuadSN[k] * d1n + QuadSE[k] * d2n;
    bl := Hypot(be, bn);
    if bl < 1e-9 then Continue;
    if QuadSE[k] > 0 then ce := FEMax else ce := FEMin;
    if QuadSN[k] > 0 then cn := FNMax else cn := FNMin;
    r := 0.5 * Hypot(ce - FMedE, cn - FMedN);
    ToPixel(FMedE + r * be / bl, FMedN + r * bn / bl, lx, ly);
    lx := EnsureRange(lx, FQuadTex[k].W / 2 + 4, Width - FQuadTex[k].W / 2 - 4);
    ly := EnsureRange(ly, FQuadTex[k].H + 4, Height - FQuadTex[k].H - 4);
    DrawLabel(FQuadTex[k], lx - FQuadTex[k].W / 2, ly, True);
  end;
end;

// the population quarters: the two lines, each quarter's label out towards
// its corner, and a ring round each quarter's chosen hospital
procedure TKentMapView.DrawQuarters;
const
  QuadSE: array[0..3] of Integer = (-1, 1, -1, 1);
  QuadSN: array[0..3] of Integer = (1, 1, -1, -1);
var
  Q: TPopQuarters;
  ca, sa, cb, sb, x0, y0, x1, y1, cx, cy, ex, ny, lx, ly, px, py: Double;
  k, pass, i: Integer;
begin
  Q := PopQuarters;
  ca := Cos(DegToRad(Q.AngE)); sa := Sin(DegToRad(Q.AngE));
  cb := Cos(DegToRad(Q.AngN)); sb := Sin(DegToRad(Q.AngN));
  for pass := 0 to 1 do begin
    if pass = 0 then begin glColor4f(1, 1, 1, 0.85); glLineWidth(5.0); end
    else begin GLColour(clQuarter); glLineWidth(2.4); end;
    glBegin(GL_LINES);
      ToPixel((Q.CE - FNMin * sa) / ca, FNMin, x0, y0);      // near north-south
      ToPixel((Q.CE - FNMax * sa) / ca, FNMax, x1, y1);
      glVertex2d(x0, y0); glVertex2d(x1, y1);
      ToPixel(FEMin, (Q.CN + FEMin * sb) / cb, x0, y0);      // near east-west
      ToPixel(FEMax, (Q.CN + FEMax * sb) / cb, x1, y1);
      glVertex2d(x0, y0); glVertex2d(x1, y1);
    glEnd;
  end;
  for k := 0 to 3 do                             // rings round the chosen hospitals
    if (FQuarterHosp[k] >= 0) and (FQuarterHosp[k] < HospitalCount) then begin
      ToPixel(HospitalE[FQuarterHosp[k]], HospitalN[FQuarterHosp[k]], px, py);
      for pass := 0 to 1 do begin
        if pass = 0 then begin glColor4f(1, 1, 1, 0.9); glLineWidth(6.0); end
        else begin GLColour(clQuarter); glLineWidth(3.0); end;
        glBegin(GL_LINE_LOOP);
          for i := 0 to 31 do glVertex2d(px + 15 * Cos(2 * Pi * i / 32), py + 15 * Sin(2 * Pi * i / 32));
        glEnd;
      end;
    end;
  ToPixel(FEMin, FNMin, x0, y0);
  ToPixel(FEMax, FNMax, x1, y1);
  ToPixel(Q.CrossE, Q.CrossN, cx, cy);
  for k := 0 to 3 do begin                       // labels near the corners, clear of the towns
    if not FQuarterTex[k].Built then Continue;
    if QuadSE[k] > 0 then ex := x1 else ex := x0;
    if QuadSN[k] > 0 then ny := Max(y0, y1) else ny := Min(y0, y1);
    lx := cx + 0.92 * (ex - cx);
    ly := cy + 0.92 * (ny - cy);
    lx := EnsureRange(lx, FQuarterTex[k].W / 2 + 4, Width - FQuarterTex[k].W / 2 - 4);
    ly := EnsureRange(ly, FQuarterTex[k].H + 4, Height - FQuarterTex[k].H - 4);
    DrawLabel(FQuarterTex[k], lx - FQuarterTex[k].W / 2, ly, True);
  end;
end;

// East Sussex's town names, beside each outline on whichever side (right, left,
// above, below) clashes least with the labels placed so far, the other outlines
// and the window edge, largest town first; then the county's own caption in the
// north of Wealden
procedure TKentMapView.DrawSussexLabels;
var
  i, j, k, r, nb, best: Integer;
  x, y, px, py, cost, bestCost: Double;
  Out: array[0..SussexTownCount - 1] of TBox;   // each outline's box, pixels
  Boxes: array of TBox;
  Cand: array[0..3] of TBox;
  Shown: array[0..SussexTownCount - 1] of Boolean;

  function Area(const A, B: TBox): Double;
  begin
    result := Max(0, Min(A.Right, B.Right) - Max(A.Left, B.Left))
            * Max(0, Min(A.Bottom, B.Bottom) - Max(A.Top, B.Top));
  end;

  function Box(L, B, W, H: Double): TBox;     // left, bottom, size
  begin
    result.Left := L; result.Right := L + W;
    result.Top := B; result.Bottom := B + H;
  end;

begin
  for i := 0 to SussexTownCount - 1 do begin
    if SussexTownPop[i] > TownMinPopulation then Shown[i] := FShowTowns
    else Shown[i] := FShowSmallTowns;
    Out[i] := Box(1e9, 1e9, -2e9, -2e9);
    for r := SussexTownRingFirst[i] to SussexTownRingFirst[i + 1] - 1 do
      for k := SussexTownRingStart[r] to SussexTownRingStart[r + 1] - 1 do begin
        ToPixel(SussexTownPtE[k], SussexTownPtN[k], px, py);
        Out[i].Left := Min(Out[i].Left, px); Out[i].Right := Max(Out[i].Right, px);
        Out[i].Top := Min(Out[i].Top, py); Out[i].Bottom := Max(Out[i].Bottom, py);
      end;
  end;
  SetLength(Boxes, SussexTownCount);
  nb := 0;
  for i := 0 to SussexTownCount - 1 do begin
    if not Shown[i] then Continue;
    with FSussexTownTex[i] do begin
      ToPixel(SussexTownE[i], SussexTownN[i], x, y);
      Cand[0] := Box(Out[i].Right + 3, y - H / 2, W, H);
      Cand[1] := Box(Out[i].Left - 3 - W, y - H / 2, W, H);
      Cand[2] := Box(x - W / 2, Out[i].Bottom + 2, W, H);
      Cand[3] := Box(x - W / 2, Out[i].Top - 2 - H, W, H);
    end;
    best := 0;
    bestCost := Infinity;
    for k := 0 to 3 do begin
      cost := k;                                 // ties: right, left, above, below
      if (Cand[k].Left < 0) or (Cand[k].Right > Width) or (Cand[k].Top < 0) or (Cand[k].Bottom > Height) then
        cost := cost + 1e6;
      for j := 0 to nb - 1 do cost := cost + 4 * Area(Cand[k], Boxes[j]);
      for j := 0 to SussexTownCount - 1 do
        if Shown[j] then cost := cost + Area(Cand[k], Out[j]);
      if cost < bestCost then begin bestCost := cost; best := k; end;
    end;
    Boxes[nb] := Cand[best]; Inc(nb);
    DrawLabel(FSussexTownTex[i], Cand[best].Left, (Cand[best].Top + Cand[best].Bottom) / 2, True);
  end;
  ToPixel(556000, 126500, x, y);
  DrawLabel(FSussexTex, x - FSussexTex.W / 2, y, True);
end;

procedure TKentMapView.DrawMarkers;

  procedure Disc(x, y, r: Double; AColour: TColor);
  var
    i: Integer;
    a: Double;
  begin
    GLColour(AColour);
    glBegin(GL_TRIANGLE_FAN);
      glVertex2d(x, y);
      for i := 0 to 24 do begin
        a := 2 * Pi * i / 24;
        glVertex2d(x + r * Cos(a), y + r * Sin(a));
      end;
    glEnd;
    glColor4f(0, 0, 0, 1);
    glLineWidth(1.2);
    glBegin(GL_LINE_LOOP);
      for i := 0 to 23 do begin
        a := 2 * Pi * i / 24;
        glVertex2d(x + r * Cos(a), y + r * Sin(a));
      end;
    glEnd;
  end;

  procedure CrossDisc(x, y: Double; AColour: TColor);
  begin
    Disc(x, y, 8, AColour);
    glColor4f(1, 1, 1, 1);                     // white cross hair
    glLineWidth(1.5);
    glBegin(GL_LINES);
      glVertex2d(x - 5, y); glVertex2d(x + 5, y);
      glVertex2d(x, y - 5); glVertex2d(x, y + 5);
    glEnd;
  end;

var
  i, k, nb: Integer;
  x, y, r: Double;
  both, cvdEast, right: Boolean;
  Boxes: array of TBox;          // labels placed so far, so later ones can avoid them

  function LabelBox(const Tex: TKentTextTexture; X, Y: Double; AtRight: Boolean): TBox;
  begin
    if AtRight then result.Left := X else result.Left := X - Tex.W - 4;
    result.Right := result.Left + Tex.W + 4;
    result.Top := Y - Tex.H / 2 - 1;
    result.Bottom := Y + Tex.H / 2 + 1;
  end;

  function Overlap(const B: TBox): Double;   // area over labels placed so far, and off screen
  var
    j: Integer;
  begin
    result := 0;
    if (B.Left < 0) or (B.Right > Width) then result := 1e9;
    for j := 0 to nb - 1 do
      result := result + Max(0, Min(B.Right, Boxes[j].Right) - Max(B.Left, Boxes[j].Left))
                       * Max(0, Min(B.Bottom, Boxes[j].Bottom) - Max(B.Top, Boxes[j].Top));
  end;

var
  SmallRight: array of Boolean;

begin
  SetLength(Boxes, TownCount + SmallTownCount);
  SetLength(SmallRight, SmallTownCount);
  nb := 0;
  // dots first, then labels. The larger towns' labels go where they always were, to
  // the right; each smaller town's to the right of its dot, or the left if that
  // overlaps less (another label, or off screen). Smaller labels are drawn first,
  // so a larger town's stays readable where they still meet.
  if FShowTowns then
    for i := 0 to TownCount - 1 do begin
      ToPixel(TownE[i], TownN[i], x, y);
      Disc(x, y, 4, clWhite);
      Boxes[nb] := LabelBox(FTownTex[i], x + 6, y, True); Inc(nb);
    end;
  if FShowSmallTowns then
    for k := 0 to SmallTownCount - 1 do begin
      ToPixel(SmallTownE[k], SmallTownN[k], x, y);
      Disc(x, y, 2.8, clWhite);
      right := Overlap(LabelBox(FSmallTownTex[k], x + 5, y, True))
               <= Overlap(LabelBox(FSmallTownTex[k], x - 5, y, False));
      SmallRight[k] := right;
      if right then Boxes[nb] := LabelBox(FSmallTownTex[k], x + 5, y, True)
      else Boxes[nb] := LabelBox(FSmallTownTex[k], x - 5, y, False);
      Inc(nb);
    end;
  if FShowSmallTowns then
    for k := 0 to SmallTownCount - 1 do begin
      ToPixel(SmallTownE[k], SmallTownN[k], x, y);
      if SmallRight[k] then DrawLabel(FSmallTownTex[k], x + 5, y, True)
      else DrawLabel(FSmallTownTex[k], x - 5, y, False);
    end;
  if FShowTowns then
    for i := 0 to TownCount - 1 do begin
      ToPixel(TownE[i], TownN[i], x, y);
      DrawLabel(FTownTex[i], x + 6, y, True);
    end;
  if FShowGeoCentre and not IsNan(FGeoE) then begin
    ToPixel(FGeoE, FGeoN, x, y);
    r := 7;
    glColor4f(1, 1, 1, 1);
    glBegin(GL_QUADS);
      glVertex2d(x, y - r - 1.5); glVertex2d(x + r + 1.5, y); glVertex2d(x, y + r + 1.5); glVertex2d(x - r - 1.5, y);
    glEnd;
    glColor4f(0.1, 0.1, 0.1, 1);
    glBegin(GL_QUADS);
      glVertex2d(x, y - r); glVertex2d(x + r, y); glVertex2d(x, y + r); glVertex2d(x - r, y);
    glEnd;
    DrawLabel(FGeoTex, x - 10, y, False);
  end;
  // each chosen area's own centres, smaller, when more than one is chosen
  for i := 0 to AreaCount - 1 do
    with FAreaC[i] do begin
      if IsNan(BE) then Continue;
      if FShowGeoCentre and not IsNan(GE) then begin
        ToPixel(GE, GN, x, y);
        r := 5;
        glColor4f(1, 1, 1, 1);
        glBegin(GL_QUADS);
          glVertex2d(x, y - r - 1.5); glVertex2d(x + r + 1.5, y); glVertex2d(x, y + r + 1.5); glVertex2d(x - r - 1.5, y);
        glEnd;
        glColor4f(0.1, 0.1, 0.1, 1);
        glBegin(GL_QUADS);
          glVertex2d(x, y - r); glVertex2d(x + r, y); glVertex2d(x, y + r); glVertex2d(x - r, y);
        glEnd;
      end;
      if FShowCvdBarycentre and not IsNan(CE) then begin
        ToPixel(CE, CN, x, y);
        Disc(x, y, 5.5, clCvdBary);
      end;
      if FShowBarycentre then begin
        ToPixel(BE, BN, x, y);
        Disc(x, y, 5.5, clBary);
        if FShowCvdBarycentre and not IsNan(CE) and (CE >= BE) then
          DrawLabel(FAreaTex[i], x - 8, y, False)
        else
          DrawLabel(FAreaTex[i], x + 8, y, True);
      end else if FShowCvdBarycentre and not IsNan(CE) then begin
        ToPixel(CE, CN, x, y);
        DrawLabel(FAreaTex[i], x + 8, y, True);
      end;
    end;
  // the two barycentres lie a few km apart, so with both shown each
  // label goes on the side away from the other marker
  both := FShowBarycentre and FShowCvdBarycentre and not IsNan(FBaryE) and not IsNan(FCvdE);
  cvdEast := FCvdE >= FBaryE;
  if FShowBarycentre and not IsNan(FBaryE) then begin
    ToPixel(FBaryE, FBaryN, x, y);
    CrossDisc(x, y, clBary);
    if both and cvdEast then DrawLabel(FBaryTex, x - 11, y, False)
    else DrawLabel(FBaryTex, x + 11, y, True);
  end;
  if FShowCvdBarycentre and not IsNan(FCvdE) then begin
    ToPixel(FCvdE, FCvdN, x, y);
    CrossDisc(x, y, clCvdBary);
    if both and not cvdEast then DrawLabel(FCvdTex, x - 11, y, False)
    else DrawLabel(FCvdTex, x + 11, y, True);
  end;
end;

function TKentMapView.RenderScene: Boolean;
var
  i, r: Integer;
  px, py, x0, y0, x1, y1: Double;

  procedure FanRing(First, Last: Integer; const E, N: array of Single);
  var
    j: Integer;
  begin
    glBegin(GL_TRIANGLE_FAN);
      for j := First to Last do begin
        ToPixel(E[j], N[j], px, py);
        glVertex2d(px, py);
      end;
    glEnd;
  end;

  procedure LoopRing(First, Last: Integer; const E, N: array of Single);
  var
    j: Integer;
  begin
    glBegin(GL_LINE_LOOP);
      for j := First to Last do begin
        ToPixel(E[j], N[j], px, py);
        glVertex2d(px, py);
      end;
    glEnd;
  end;

  // East Sussex's towns follow the two town layers
  function SussexTownShown(t: Integer): Boolean;
  begin
    if SussexTownPop[t] > TownMinPopulation then result := FShowTowns
    else result := FShowSmallTowns;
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

  // ---- land mask (bit $80) and base colour ----
  glEnable(GL_STENCIL_TEST);
  glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
  glStencilMask($80);
  glStencilFunc(GL_ALWAYS, 0, $FF);
  glStencilOp(GL_KEEP, GL_KEEP, GL_INVERT);
  for r := 0 to DistrictRingCount - 1 do
    FanRing(DistrictRingStart[r], DistrictRingStart[r + 1] - 1, DistrictPtE, DistrictPtN);
  glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
  glStencilFunc(GL_EQUAL, $80, $80);
  glStencilOp(GL_KEEP, GL_KEEP, GL_KEEP);
  GLColour(clLand);
  glBegin(GL_QUADS);
    glVertex2d(0, 0); glVertex2d(Width, 0); glVertex2d(Width, Height); glVertex2d(0, Height);
  glEnd;
  if FMode = kcmPhysical then DrawRelief;

  // ---- East Sussex (bit $40), plain: no data, so no fill colour or relief ----
  if FShowSussex then begin
    glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
    glStencilMask($40);
    glStencilFunc(GL_ALWAYS, 0, $FF);
    glStencilOp(GL_KEEP, GL_KEEP, GL_INVERT);
    for r := 0 to SussexDistrictRingCount - 1 do
      FanRing(SussexDistrictRingStart[r], SussexDistrictRingStart[r + 1] - 1, SussexDistrictPtE, SussexDistrictPtN);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glStencilFunc(GL_EQUAL, $40, $40);
    glStencilOp(GL_ZERO, GL_ZERO, GL_ZERO);        // write mask $40: clears it again
    GLColour(clSussexLand);
    glBegin(GL_QUADS);
      glVertex2d(0, 0); glVertex2d(Width, 0); glVertex2d(Width, Height); glVertex2d(0, Height);
    glEnd;
    // its towns' built-up areas, filled lightly (each ring even-odd, so holes stay open)
    glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
    glStencilFunc(GL_ALWAYS, 0, $FF);
    glStencilOp(GL_KEEP, GL_KEEP, GL_INVERT);
    for i := 0 to SussexTownCount - 1 do
      if SussexTownShown(i) then
        for r := SussexTownRingFirst[i] to SussexTownRingFirst[i + 1] - 1 do
          FanRing(SussexTownRingStart[r], SussexTownRingStart[r + 1] - 1, SussexTownPtE, SussexTownPtN);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glStencilFunc(GL_EQUAL, $40, $40);
    glStencilOp(GL_ZERO, GL_ZERO, GL_ZERO);
    GLColour(clSussexTown);
    glBegin(GL_QUADS);
      glVertex2d(0, 0); glVertex2d(Width, 0); glVertex2d(Width, Height); glVertex2d(0, Height);
    glEnd;
    glStencilMask($FF);
    glStencilFunc(GL_EQUAL, $80, $80);
    glStencilOp(GL_KEEP, GL_KEEP, GL_KEEP);
  end;

  // ---- LSOA fills (bit $01), on land only; outside the chosen areas grey ----
  if (FMode <> kcmNone) or (FAreas <> AllAreas) then begin
    glStencilMask($01);
    if FMode = kcmPhysical then begin        // the relief stays; outside the areas a grey wash
      glEnable(GL_BLEND);
      glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    end;
    for i := 0 to LsoaCount - 1 do begin
      if (FMode in [kcmNone, kcmPhysical]) and FLsoaOn[i] then Continue;
      ToPixel(LsoaBoxE0(i), LsoaBoxN0(i), x0, y0);
      ToPixel(LsoaBoxE1(i), LsoaBoxN1(i), x1, y1);
      if (x1 < 0) or (y1 < 0) or (x0 > Width) or (y0 > Height) then Continue;   // off screen
      glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
      glStencilFunc(GL_ALWAYS, 0, $FF);
      glStencilOp(GL_KEEP, GL_KEEP, GL_INVERT);
      for r := LsoaRingFirst[i] to LsoaRingFirst[i + 1] - 1 do
        FanRing(LsoaRingStart[r], LsoaRingStart[r + 1] - 1, LsoaPtE, LsoaPtN);
      glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
      glStencilFunc(GL_EQUAL, $81, $81);
      glStencilOp(GL_ZERO, GL_ZERO, GL_ZERO);       // write mask $01: clears only this LSOA's bit
      if FLsoaOn[i] then GLColour(LsoaFillColour(FMode, FDomain, i, FDriveScenario))
      else if FMode = kcmPhysical then GLColour(clOutside, 0.7)
      else GLColour(clOutside);
      glBegin(GL_QUADS);
        glVertex2d(x0 - 1, y0 - 1); glVertex2d(x1 + 1, y0 - 1);
        glVertex2d(x1 + 1, y1 + 1); glVertex2d(x0 - 1, y1 + 1);
      glEnd;
    end;
  end;

  // ---- lines on land only ----
  glStencilMask($00);
  glStencilFunc(GL_EQUAL, $80, $80);
  glStencilOp(GL_KEEP, GL_KEEP, GL_KEEP);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glEnable(GL_LINE_SMOOTH);
  if FShowLsoaLines then begin
    glColor4f(0.2, 0.2, 0.25, 0.35);
    glLineWidth(0.7);
    for r := 0 to LsoaRingCount - 1 do
      LoopRing(LsoaRingStart[r], LsoaRingStart[r + 1] - 1, LsoaPtE, LsoaPtN);
  end;
  DrawRoutes;
  if FShowIsochrones then DrawIsochrones;
  glDisable(GL_STENCIL_TEST);
  glStencilMask($FF);

  // ---- coastline / district outlines ----
  if FShowDistricts then begin
    glColor4f(0.15, 0.15, 0.2, 0.9);
    glLineWidth(1.0);
    for r := 0 to DistrictRingCount - 1 do
      LoopRing(DistrictRingStart[r], DistrictRingStart[r + 1] - 1, DistrictPtE, DistrictPtN);
  end;
  if FShowSussex then begin
    GLColour(clSussexLine);                    // its towns' outlines
    glLineWidth(1.2);
    for i := 0 to SussexTownCount - 1 do
      if SussexTownShown(i) then
        for r := SussexTownRingFirst[i] to SussexTownRingFirst[i + 1] - 1 do
          LoopRing(SussexTownRingStart[r], SussexTownRingStart[r + 1] - 1, SussexTownPtE, SussexTownPtN);
    glColor4f(0.35, 0.35, 0.4, 0.9);           // its districts, lighter than Kent's
    glLineWidth(1.0);
    for r := 0 to SussexDistrictRingCount - 1 do
      LoopRing(SussexDistrictRingStart[r], SussexDistrictRingStart[r + 1] - 1, SussexDistrictPtE, SussexDistrictPtN);
  end;
  if (FAreas <> AllAreas) and (FAreas <> []) then begin
    glColor4f(0.1, 0.1, 0.15, 1);              // the chosen districts, heavier
    glLineWidth(2.2);
    for i := 0 to DistrictCount - 1 do
      if FDistrictOn[i] then
        for r := DistrictRingFirst[i] to DistrictRingFirst[i + 1] - 1 do
          LoopRing(DistrictRingStart[r], DistrictRingStart[r + 1] - 1, DistrictPtE, DistrictPtN);
  end;
  if (FSelected >= 0) and (FSelected < LsoaCount) then begin
    glColor4f(1, 1, 1, 1);                     // white halo, black line on top
    glLineWidth(5.0);
    for r := LsoaRingFirst[FSelected] to LsoaRingFirst[FSelected + 1] - 1 do
      LoopRing(LsoaRingStart[r], LsoaRingStart[r + 1] - 1, LsoaPtE, LsoaPtN);
    glColor4f(0, 0, 0, 1);
    glLineWidth(2.2);
    for r := LsoaRingFirst[FSelected] to LsoaRingFirst[FSelected + 1] - 1 do
      LoopRing(LsoaRingStart[r], LsoaRingStart[r + 1] - 1, LsoaPtE, LsoaPtN);
  end;
  glDisable(GL_LINE_SMOOTH);
  if FShowIsochrones then DrawIsoLabels;
  if FShowMedians then DrawMedianLines;
  if FShowQuarters then DrawQuarters;
  if FShowSussex then DrawSussexLabels;
  DrawMarkers;
  if FShowHospitals then begin
    DrawHospitals;
    DrawBestSite;
  end;
  glDisable(GL_BLEND);
  result := True;
end;

procedure TKentMapView.Paint;
begin
  if not MakeCurrent then Exit;
  if RenderScene then SwapBuffers;
end;

procedure TKentMapView.Resize;
begin
  inherited Resize;
  Invalidate;
end;

// ---- mouse ----------------------------------------------------------------------

procedure TKentMapView.MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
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

procedure TKentMapView.MouseMove(Shift: TShiftState; X, Y: Integer);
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

procedure TKentMapView.MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
var
  E, N: Double;
  i: Integer;
begin
  inherited MouseUp(Button, Shift, X, Y);
  if Button <> mbLeft then Exit;
  FDragging := False;
  if FDragged then begin
    if Assigned(FOnViewChange) then FOnViewChange(Self);
    Exit;
  end;
  UpdateScale;
  ToWorld(X, Height - Y, E, N);
  i := LsoaAt(E, N);
  if i >= 0 then begin
    Selected := i;
    if Assigned(FOnSelectLsoa) then FOnSelectLsoa(Self, i);
  end;
end;

function TKentMapView.DoMouseWheel(Shift: TShiftState; WheelDelta: Integer;
  MousePos: TPoint): Boolean;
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
  if Assigned(FOnViewChange) then FOnViewChange(Self);
end;

function TKentMapView.SaveToPNG(const FileName: string): Boolean;
var
  W, H, x, y, o: Integer;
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
    for y := 0 to H - 1 do
      for x := 0 to W - 1 do begin
        o := ((H - 1 - y) * W + x) * 4;
        col.red := Buf[o] * 257;
        col.green := Buf[o + 1] * 257;
        col.blue := Buf[o + 2] * 257;
        col.alpha := alphaOpaque;
        Img.Colors[x, y] := col;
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
