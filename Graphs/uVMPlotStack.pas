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

unit uVMPlotStack;

{*******************************************************************************

     TVMPlotStack - a reusable, droppable-on-a-form LCL component wrapping
     TOpenGLControl (LazOpenGLContext) that renders a "waterfall"/stacked
     display of real newVM (TVMobj) row/column vectors: each call to
     AddGraph(Y) pushes a new curve in at the front of the stack (Z=0,
     nearest the viewer) and every previously-added curve recedes one
     step further back along the time (Z) axis. Modelled on the classic
     oscilloscope/spectrum-analyser "waterfall" display (also the style
     famously used for the Joy Division "Unknown Pleasures" cover) - see
     AddGraph/Paint below for how that look is actually produced. Built
     the same way TVMPlot2D/TVMPlot3D were (Graphs/uVMPlot2D.pas,
     Graphs/uVMPlot3D.pas) - a standalone TOpenGLControl descendant with
     its own Create+Parent usage, added to the newVMGraphs design-time
     package - and reuses those units' camera/text-texture techniques
     directly rather than reinventing them; see their own header comments
     for the parts not repeated here.

     Usage:
       Stack := TVMPlotStack.Create(Self);
       Stack.Parent := Self;
       Stack.Align := alClient;
       Stack.MaxSeries := 40;      // how many past graphs are kept/visible
       Stack.Animate := False;     // True: stack continuously recedes over time
       Stack.AddGraph(Y);          // Y: a newVM (1,N) or (N,1) TVMobj vector

     COMPOSITING ("new graphs hide overlapping features of previous
     graphs"): each graph is drawn as an OPAQUE filled ribbon from its
     curve down to a fixed floor plane, not just a line - so it has
     something behind it to occlude with. Every frame, Paint draws every
     currently-held slice back-to-front (oldest/furthest first, the
     just-added/nearest slice last) via plain sequential overdraw - a
     textbook painter's algorithm, deliberately NOT using the GL depth
     buffer (GL_DEPTH_TEST stays disabled throughout this component's 3D
     pass) - so a nearer ribbon's fragments simply overwrite whatever an
     older, farther ribbon already drew at the same screen pixels,
     including the axis lines behind it. This is simpler than depth-
     testing and matches the intended fixed-ish "look along the time
     axis" waterfall framing exactly; the trade-off (noted once, not
     re-derived per call site) is that orbiting the camera to view the
     stack from a sufifciently extreme angle can reveal draw-order
     artifacts a depth-tested renderer wouldn't have, since draw order is
     always oldest-to-newest regardless of where the camera actually is.

     COLOUR ("darkblue -> mauve -> red transition with increasing
     amplitude, so that peaks show up better against the noise
     background" + "fade [into the distance] as it retreats"): three
     independent effects, all driven by the same per-vertex glColor3d,
     relying on GL_SMOOTH interpolating linearly between vertices as it
     fills each triangle -
     - By value, across a ribbon's own top edge: each top-edge vertex is
       coloured by where its OWN data value (Slice.Y[j]) falls between the
       stack's current auto-fit FYMin/FYMax (the same range RecomputeBounds
       already tracks for the Value axis - not that one slice's own local
       min/max, which would just as happily paint an ordinary noise
       fluctuation red for being that slice's tallest point), via a
       three-stop gradient - LowColor at the low end, MidColor at the
       midpoint, HighColor at the high end (defaults azure, amber and
       red respectively) - each half of the [0,1] fraction interpolated
       separately against its own pair of stops (see DrawSlice). The
       fraction itself is cubed before that lookup, not used linearly -
       see DrawSlice's own comment for why a global range dominated by
       rare outliers otherwise leaves ordinary data stranded in the
       gradient's washed-out middle. A genuine standout peak - well above
       where the bulk of the data (e.g. a noise floor) sits - reads as a
       hot red spike, with an amber transition band for values well above
       typical but short of a true peak; ordinary fluctuations clustered
       lower in the range stay a cool azure, exactly the contrast
       "peaks show up better against noise" asks for.
     - Vertically, within one ribbon: the top-edge vertex carries the
       value-gradient colour above; the paired bottom/floor vertex is
       always pure black - so every ribbon still reads as "bright along
       its own curve, fading to black at its own floor" regardless of
       depth, same as before this gradient was added.
     - Along Z, across the whole stack: a slice's own brightness
       (computed once per slice as Intensity, in DrawSlice) is
       1 - Age/MaxSeries - i.e. a brand new slice (Age=0) renders at full
       gradient colour, and a slice about to be dropped (Age=MaxSeries)
       has faded to Intensity=0, i.e. pure black - which is also this
       component's background colour, so the oldest visible graphs melt
       into the background rather than popping out of existence when
       finally trimmed (TrimStack).
     A short GL_LINE_STRIP is additionally drawn along each ribbon's own
     top edge, in the same per-vertex colour boosted by a small fixed
     factor and clamped to 1 - a crisp highlight on top of the smooth
     interpolated fill, cheap enough to always draw.

     ANIMATE ("an option for the stack to be stationary or to move
     backwards over time"): FAnimate (published Animate) selects between
     two ways a slice's Age - and hence its world-space depth and
     brightness, both derived from Age/MaxSeries, see DrawSlice - changes
     over time:
     - Animate=False (default): Age only changes in discrete +1 steps,
       applied to every existing slice at the moment AddGraph adds the
       next one - so the whole stack sits still between calls, exactly
       like TVMPlot3D's static surface, and only "jumps back" one slot
       when a new graph arrives.
     - Animate=True: an internal TTimer (FTimer, ~30 Hz) continuously
       adds AnimationSpeed*(interval in seconds) to every slice's Age on
       every tick (TimerTick) - so the whole stack visibly, smoothly
       recedes over time even with no new AddGraph calls at all, and a
       newly-added slice simply joins in at Age=0 and starts ageing
       alongside the rest from that point on.
     Either way, TrimStack (called after both paths) drops any slice
     whose Age has reached MaxSeries - ages are always non-decreasing
     with array index (index 0 is the most recently added, and ageing
     only ever adds the same delta to every existing slice before a new
     Age=0 slice is inserted in front), so the slices to drop are always
     a single contiguous run at the tail, found once and truncated with a
     single SetLength.

     FADE (FadeWithAge, default False since 15 Oct 2026): with it on,
     the Along-Z effect above applies - a slice dims with Age and melts
     into the background before TrimStack drops it. Off, every slice is
     drawn at full colour however old, so the earliest graphs in a stack
     stay as readable as the newest (asked for by demos/Benney, where the
     t = 0 profile is at the back). The vertical fade to black at each
     ribbon's own floor is part of the ribbon's look and stays either way.

     STACKING ORDER (NewestAtBack, default True since 19 Oct 2026, the
     way demos/Benney shows its time evolution): False is the classic
     waterfall above - each new graph enters at the FRONT and everything
     already there steps back. True turns it round for a time evolution
     read from the start: the first graph stays at the front and each
     later one is placed one step further BACK (AddGraph gives it Age =
     the number of slices already held and appends it at the end of
     FSlices, so index order still runs front to back and Paint's
     High-downto-0 loop still draws back to front). Nothing ages; once
     MaxSeries are held, the next graph scrolls the stack forward by one,
     dropping the front slice. Animate's continuous ageing is ignored in
     this mode. Asked for by demos/Benney, where the t = 0 profile now
     sits nearest the viewer. ZAxisScale (default 1) labels the depth
     axis in caller units - Age times ZAxisScale - so Benney's reads in
     time rather than slice count.

     AXIS STYLE (AxisStyle, default sasBox since 15 Oct 2026): sasBox is
     the conventional plot box TVMPlot3D's pasBox draws - three
     translucent gridded planes (the floor under the ribbons, the back
     wall behind the oldest slice and a side wall), grid lines at every
     tick, the scales along their outer edges (DrawAxisBox, and the box
     anchors in DrawAxisLabels). sasCentred is the original three white
     lines meeting at the front-left corner (DrawAxisLines). Two things
     differ from TVMPlot3D's box because this view is orthographic and
     painter-ordered (see COMPOSITING): the planes are drawn FIRST, so
     the ribbons cover them, and the perceived viewpoint is the opposite
     of the true camera direction - an orthographic image from v and -v
     differ only by a mirror, and the oldest-first draw order is what
     makes the newest slice read as nearest. So the floor and side wall
     go on the side of the TRUE camera (sign of CameraDir), which is the
     side away from the viewer as perceived, and the back wall is always
     at the oldest end (+Z), since the draw order fixes which end reads
     as the front whatever the camera does.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Controls, LCLType, Graphics, LResources,
  IntfGraphics, FPImage, ExtCtrls,
  GL, GLU, OpenGLContext, uVMGLControl,
  newVM;

type
  TVMPlotDoubleArray = array of Double;

  // sasBox: gridded floor/back/side planes (the default); sasCentred: the
  // original three axis lines at the front-left corner - see AXIS STYLE
  TVMPlotStackAxisStyle = (sasBox, sasCentred);

  // One stacked graph's render-ready state: its own curve values (already
  // pulled out of the TVMobj AddGraph was given - see AddGraph, which
  // copies into this plain Double array rather than keeping a reference
  // to the caller's TVMobj, matching the rest of newVM's "the callee owns
  // an independent copy" convention) plus Age, the single value both its
  // world-space depth and its brightness are derived from every frame -
  // see DrawSlice.
  TVMPlotStackSlice = record
    Y: array of Double;
    N: Integer;
    Age: Double;
    // optional second curve drawn over the ribbon as a white line (e.g.
    // an analytical solution to compare against) - SetSliceOverlay;
    // empty for none
    Overlay: array of Double;
  end;

  // A title/axis-title/tick-label string rendered once to a GL texture -
  // identical technique and purpose to TVMPlot2D's/TVMPlot3D's own
  // TVMPlotTextTexture (uVMPlot2D.pas/uVMPlot3D.pas) - duplicated here
  // rather than shared, matching how those two units don't share it with
  // each other either.
  TVMPlotTextTexture = record
    TexID: GLuint;
    W, H: Integer;
    Built: Boolean;
  end;

  { TVMPlotStack }

  TVMPlotStack = class(TVMGLControl)  // not TOpenGLControl: see Graphs/uVMGLControl.pas (Cocoa paint leak)
  private
    FSlices: array of TVMPlotStackSlice;   // index 0 = most recently added
    FMaxSeries: Integer;
    FAnimate: Boolean;
    FAnimationSpeed: Double;
    FTimer: TTimer;

    FLowColor, FMidColor, FHighColor: TColor;
    FLowR, FLowG, FLowB: Double;            // FLowColor, resolved+normalised
    FMidR, FMidG, FMidB: Double;            // FMidColor, resolved+normalised
    FHighR, FHighG, FHighB: Double;         // FHighColor, resolved+normalised

    FYMin, FYMax: Double;                   // auto-fit across all held slices
    FYScale: Double;                        // Max(Abs(FYMin),Abs(FYMax)) - see DrawSlice
    FFrontN: Integer;                       // most-recent slice's point count

    FYaw, FPitch, FZoom: Double;
    FDragging: Boolean;
    FLastMouseX, FLastMouseY: Integer;

    FShowAxes: Boolean;
    FAxisStyle: TVMPlotStackAxisStyle;
    FPerspective: Boolean;
    FNewestAtBack: Boolean;
    FZAxisScale: Double;
    FFadeWithAge: Boolean;
    // this frame's box planes, from DrawAxisBox, for DrawAxisLabels: the
    // side wall's x, the floor's y, the front edge's z
    FBoxX, FBoxY, FBoxFront: Double;
    FBoxTop: Double;                        // top of the value scale
    FUseFreqAxis: Boolean;
    FXAxisMin, FXAxisMax: Double;
    FTitle, FXAxisTitle, FYAxisTitle, FZAxisTitle: string;
    FXTicks, FYTicks, FZTicks: TVMPlotDoubleArray;
    FTexturesBuilt: Boolean;
    FTitleTex, FXAxisTitleTex, FYAxisTitleTex, FZAxisTitleTex: TVMPlotTextTexture;
    FXTickTex, FYTickTex, FZTickTex: array of TVMPlotTextTexture;

    FShowPeakLabels: Boolean;
    FPeakThreshold: Double;
    FPeakCount: Integer;                                    // how many of the arrays below are valid, 0..MaxPeakLabels
    FPeakWX, FPeakWY, FPeakWZ: array of Double;              // world positions of the current peak markers
    FPeakLabelTex: array of TVMPlotTextTexture;

    procedure SetMaxSeries(AValue: Integer);
    procedure SetAnimate(AValue: Boolean);
    procedure SetLowColor(AValue: TColor);
    procedure SetMidColor(AValue: TColor);
    procedure SetHighColor(AValue: TColor);
    procedure SetShowAxes(AValue: Boolean);
    procedure SetUseFrequencyAxis(AValue: Boolean);
    procedure SetXAxisMin(AValue: Double);
    procedure SetXAxisMax(AValue: Double);
    function XValueToFrac(v: Double): Double;
    procedure SetShowPeakLabels(AValue: Boolean);
    procedure SetPeakThreshold(AValue: Double);
    procedure UpdatePeakLabel;
    procedure DrawPeakMarker;
    procedure SetTitle(const AValue: string);
    procedure SetXAxisTitle(const AValue: string);
    procedure SetYAxisTitle(const AValue: string);
    procedure SetZAxisTitle(const AValue: string);
    procedure TimerTick(Sender: TObject);
    procedure TrimStack;
    procedure RecomputeBounds;
    procedure RecomputeZTicks;
    procedure DrawSlice(const Slice: TVMPlotStackSlice);
    procedure DrawAxisLines;
    procedure DrawAxisBox;
    procedure CameraDir(out vx, vy, vz: Double);
    procedure SetAxisStyle(AValue: TVMPlotStackAxisStyle);
    procedure SetFadeWithAge(AValue: Boolean);
    procedure SetPerspective(AValue: Boolean);
    procedure SetNewestAtBack(AValue: Boolean);
    procedure SetZAxisScale(AValue: Double);
    function AgeToZ(Age: Double): Double;
    function CameraDistance: Double;
    procedure DrawAxisLabels;
    function BuildDefaultDemoSlice(Phase: Double): TVMobj;
    procedure WorldToScreen(wx, wy, wz: Double; VW, VH: Integer;
      out sx, sy: Double; out infront: Boolean);
    procedure InvalidateTextures;
    procedure FreeTextTexture(var Tex: TVMPlotTextTexture);
    procedure FreeAllTextures;
    function CreateTextTexture(const S: string; FontSize: Integer;
      Bold: Boolean; TR, TG, TB: Byte): TVMPlotTextTexture;
    procedure BuildTextures;
    procedure DrawTextTexture(const Tex: TVMPlotTextTexture;
      X, Y, AngleDeg, HAlign, VAlign: Double);
  protected
    procedure Resize; override;
    procedure MouseDown(Button: TMouseButton; Shift: TShiftState;
      X, Y: Integer); override;
    procedure MouseMove(Shift: TShiftState; X, Y: Integer); override;
    procedure MouseUp(Button: TMouseButton; Shift: TShiftState;
      X, Y: Integer); override;
    function DoMouseWheel(Shift: TShiftState; WheelDelta: Integer;
      MousePos: TPoint): Boolean; override;
  public
    constructor Create(TheOwner: TComponent); override;
    destructor Destroy; override;
    procedure Paint; override;
    procedure AddGraph(const Y: TVMobj);
    // Draws Y as a white line over held slice Index (FSlices order: 0 is
    // the front slice - the newest normally, the first with NewestAtBack),
    // same length as that slice's data. SetSliceOverlay(i, ...) right
    // after the AddGraph that made slice i is the usual pattern.
    procedure SetSliceOverlay(Index: Integer; const Y: TVMobj);
    procedure ClearOverlays;
    procedure ClearStack;
    procedure ResetView;
  published
    // How many past graphs are retained/visible before fading fully to
    // black and being dropped (TrimStack) - also fixes how far back in
    // world space (and hence how dim) a given Age reads as, via
    // Age/MaxSeries - see DrawSlice.
    property MaxSeries: Integer read FMaxSeries write SetMaxSeries;
    // False (default): the stack only moves in discrete steps, one per
    // AddGraph call. True: an internal timer continuously recedes/fades
    // the whole stack, AddGraph calls or not - see this unit's own header
    // comment for the full ANIMATE rationale.
    property Animate: Boolean read FAnimate write SetAnimate;
    // Depth-units (i.e. Age) advanced per second while Animate is True.
    // 1.0 means a slice takes MaxSeries seconds to recede from the front
    // all the way to the vanishing point - same pacing a discretely-added
    // stack would show at one AddGraph per second.
    property AnimationSpeed: Double read FAnimationSpeed write FAnimationSpeed;
    // Three stops of the value-based colour gradient painted along every
    // ribbon's top edge (LowColor at the auto-fit Value-axis minimum,
    // MidColor at its midpoint, HighColor at its maximum, each half of the
    // range interpolated separately - see this unit's own COLOUR
    // rationale) for the full picture, including how this gradient then
    // also fades both vertically (to black at the floor) and with Age (to
    // black as a slice recedes).
    property LowColor: TColor read FLowColor write SetLowColor;
    property MidColor: TColor read FMidColor write SetMidColor;
    property HighColor: TColor read FHighColor write SetHighColor;
    property ShowAxes: Boolean read FShowAxes write SetShowAxes;
    // sasBox (default): gridded floor/back/side planes, as TVMPlot3D's
    // pasBox; sasCentred: the original corner axis lines - see AXIS STYLE
    property AxisStyle: TVMPlotStackAxisStyle read FAxisStyle write SetAxisStyle default sasBox;
    // False (default): every slice at full colour however old. True: a
    // slice dims with Age to black as it nears MaxSeries - see FADE
    property FadeWithAge: Boolean read FFadeWithAge write SetFadeWithAge default False;
    // True (default): a narrow (20 deg) perspective camera, so the stack
    // recedes naturally. False: the parallel (glOrtho) view, in which the
    // far end tends to look wider than the near one - see DefaultYaw
    property Perspective: Boolean read FPerspective write SetPerspective default True;
    // True (default): the first graph stays at the front and each later
    // one goes one step further back, as demos/Benney. False: each new
    // graph enters at the front (a live waterfall) - see STACKING ORDER.
    // Changing it clears the stack.
    property NewestAtBack: Boolean read FNewestAtBack write SetNewestAtBack default True;
    // Depth-axis labels are Age x ZAxisScale (e.g. the time between
    // graphs), so the scale can read in the caller's units
    property ZAxisScale: Double read FZAxisScale write SetZAxisScale;
    // False (default): the X axis is labelled/positioned purely by point
    // index, 0..(N-1) of the most recently added slice - the original,
    // only behaviour this component had. True: XAxisMin/XAxisMax (a real
    // physical unit range, e.g. frequency in MHz) are used for both the
    // axis tick VALUES (RecomputeBounds) and where those ticks are placed
    // along the X axis (XValueToFrac, used by DrawAxisLines/
    // DrawAxisLabels) - a slice's own point-index-to-world-X placement
    // (DrawSlice) is unaffected either way, since a real X unit is always
    // linear in point index (e.g. FFT bin -> frequency), just like index
    // itself is.
    property UseFrequencyAxis: Boolean read FUseFreqAxis write SetUseFrequencyAxis;
    property XAxisMin: Double read FXAxisMin write SetXAxisMin;
    property XAxisMax: Double read FXAxisMax write SetXAxisMax;
    // False (default): no peak markers/labels. True: every local maximum
    // of the front (most recently added) slice at or above PeakThreshold
    // gets a marker dot (DrawPeakMarker) plus a text label (UpdatePeakLabel,
    // built fresh on every AddGraph via the same InvalidateTextures/
    // BuildTextures path every other label already uses) showing its
    // X-axis value (bin index, or frequency when UseFrequencyAxis) and Y
    // value together - capped at MaxPeakLabels strongest, and thinned so
    // no two reported peaks sit within the same real spectral feature
    // (see UpdatePeakLabel's own comment for both).
    property ShowPeakLabels: Boolean read FShowPeakLabels write SetShowPeakLabels;
    // Minimum Y value (same units as the Value axis - e.g. dB, for a
    // power spectrum) a local maximum must reach to be reported. Only
    // meaningful in combination with ShowPeakLabels. Defaults far below
    // any real data (see Create) so out of the box every slice's local
    // maxima are eligible, subject only to MaxPeakLabels' cap - i.e.
    // "top N peaks, whatever their level" until raised. Since a
    // recalibrated absolute number (e.g. real dBm) isn't available in
    // general, a caller wanting an adaptive cutoff (e.g. "60% up the
    // currently visible range") should compute it from CurrentYMin/
    // CurrentYMax below, rather than this component guessing a fixed
    // absolute default.
    property PeakThreshold: Double read FPeakThreshold write SetPeakThreshold;
    // Read-only: the auto-fit Value-axis range currently in effect
    // (RecomputeBounds - the min/max across every held slice, not just
    // the front one). Exposed so a caller can derive an adaptive
    // PeakThreshold (e.g. a percentage slider) without needing to know
    // this data's real absolute scale up front.
    property CurrentYMin: Double read FYMin;
    property CurrentYMax: Double read FYMax;
    property Title: string read FTitle write SetTitle;
    property XAxisTitle: string read FXAxisTitle write SetXAxisTitle;
    property YAxisTitle: string read FYAxisTitle write SetYAxisTitle;
    property ZAxisTitle: string read FZAxisTitle write SetZAxisTitle;
  end;

procedure Register;

implementation

const
  // Initial/reset camera framing. Rotation uses the same mouse-drag-orbit
  // model as TVMPlot3D (uVMPlot3D.pas) - see that unit's own header/Paint
  // comments for the general yaw/pitch rationale - but the PROJECTION
  // itself deliberately is NOT TVMPlot3D's gluPerspective: a wide-FOV
  // perspective camera sitting close to the stack (as an early version of
  // this component used) makes near ribbons loom much larger than far
  // ones, an "exaggerated"/fisheye-like look that is not how this kind of
  // stacked waterfall/spectrogram plot is conventionally drawn (compare
  // e.g. matplotlib's default 3D Axes3D projection, which is close to
  // orthographic). It then used glOrtho - but a parallel projection of a
  // deep stack has its own artefact, reported on demos/Benney: with
  // nothing converging, the eye reads the far end as WIDER than the near
  // one (reverse perspective). So since 15 Oct 2026 the default is a
  // NARROW perspective (Perspective property, PerspectiveFovY = 20 deg)
  // from far enough back that the stack still fills the view: the far
  // end draws about two thirds the size of the near end, natural rather
  // than fisheye. FZoom (driven by DoMouseWheel) keeps one meaning in
  // both modes - the visible half-height at the stack's centre - so the
  // camera distance is FZoom / tan(FovY/2). Perspective := False brings
  // back the plain glOrtho view.
  //
  // DEPTH DIRECTION: the newest slice is at +Z (AgeToZ), nearest a camera
  // that really is above and in front of it. Before the perspective
  // change the newest slice was at -Z with the camera (yaw 30, pitch -25)
  // truly below and BEHIND the stack - an orthographic image is the
  // mirror of the one from the opposite direction, and the oldest-first
  // draw order made it read as seen from above-front. Perspective would
  // have exposed that (the far end would have drawn biggest), so the
  // geometry was made honest: Z negated and the default camera mirrored
  // (yaw -30, pitch +25), which leaves the orthographic picture exactly as
  // it was. Mouse dragging was negated to match, so it feels the same.
  //
  // DefaultPitch/DefaultYaw are tuned to match the conventional "look down
  // and slightly across" angle typical of this style of plot (e.g. a
  // matplotlib Axes3D default view) - steep enough to see each slice's
  // own shape clearly from above, angled enough in yaw that the time axis
  // visibly recedes into the distance rather than each slice sitting
  // directly behind the last.
  DefaultYaw = -30.0;
  DefaultPitch = 25.0;
  DefaultZoom = 7.5;        // 6.0 before perspective: the nearer end is now larger
  PerspectiveFovY = 20.0;   // degrees - narrow, see above

  // World-space extent of the rendered stack, shared by AddGraph/DrawSlice
  // (via the private world-mapping formulas), DrawAxisLines and
  // WorldToScreen's world-position calculations - same "fixed on-screen
  // scale regardless of actual data" convention as TVMPlot3D's WorldSize/
  // ZScale.
  WorldWidth = 8.0;    // X extent - one slice's point-index span
  ValueScale = 3.0;    // Y extent - the auto-fit value range
  StackDepth = 14.0;   // Z extent - the full front-to-vanishing-point span
  HalfW = WorldWidth / 2;
  HalfH = ValueScale / 2;
  HalfD = StackDepth / 2;

  DefaultMaxSeries = 40;
  DefaultAnimationSpeed = 1.0;
  TimerIntervalMs = 33;   // ~30 Hz

  // Peak detection (UpdatePeakLabel): at most this many labels are drawn
  // regardless of how many local maxima clear PeakThreshold, so a low
  // threshold on a noisy signal can't flood the display with labels.
  // MinPeakSeparationFrac*Slice.N (floored to MinPeakSeparationBins) is
  // the closest, in bins, two reported peaks are allowed to sit - greedy
  // non-maximum suppression, strongest candidate first, so one real
  // spectral feature a few bins wide (window leakage spreads any tone
  // across more than one bin) is reported once, not once per bin.
  MaxPeakLabels = 10;
  MinPeakSeparationFrac = 0.01;
  MinPeakSeparationBins = 4;
  // Default PeakThreshold: far below any real Value-axis data, so out of
  // the box every local maximum is eligible and MaxPeakLabels' cap alone
  // determines what's shown ("top N peaks, whatever their level").
  NoPeakThreshold = -1.0E300;

// "Nice" round tick step (1/2/5 x 10^n) closest to x - Heckbert's classic
// "Nice Numbers for Graph Labels" algorithm. Ported unchanged from
// uVMPlot3D.pas/uVMPlot2D.pas.
function NiceNum(x: Double): Double;
var
  e: Integer;
  f, nf: Double;
begin
  if x <= 0 then begin result := 1; Exit; end;
  e := Floor(Log10(x));
  f := x / Power(10, e);
  if f < 1.5 then nf := 1
  else if f < 3 then nf := 2
  else if f < 7 then nf := 5
  else nf := 10;
  result := nf * Power(10, e);
end;

// Tick values spaced at a "nice" step, covering [lo,hi]. Ported unchanged
// from uVMPlot3D.pas/uVMPlot2D.pas.
function ComputeTicks(lo, hi: Double; TargetCount: Integer): TVMPlotDoubleArray;
const
  MaxTicks = 1000;
var
  step, first, v: Double;
  n: Integer;
begin
  // A range too narrow for a Double to step across made the loop below
  // spin for ever (see uVMPlot2D.pas's ComputeTicks): one tick then, and
  // never more than MaxTicks in any case.
  if not (hi - lo > 1e-9 * Max(Abs(lo), Abs(hi))) then begin
    SetLength(result, 1);
    result[0] := lo;
    Exit;
  end;
  step := NiceNum((hi - lo) / Max(TargetCount - 1, 1));
  first := Ceil(lo / step) * step;
  n := 0;
  SetLength(result, 0);
  v := first;
  while (v <= hi + step * 1e-9) and (n < MaxTicks) do begin
    SetLength(result, n + 1);
    result[n] := v;
    Inc(n);
    v := v + step;
  end;
end;

function FormatTick(v: Double): string;
begin
  result := FloatToStrF(v, ffGeneral, 4, 0);
end;

{ TVMPlotStack }

constructor TVMPlotStack.Create(TheOwner: TComponent);
var
  k: Integer;
begin
  inherited Create(TheOwner);
  // See uVMPlot2D.pas's/uVMPlot3D.pas's constructor comment: without this,
  // TCustomOpenGLControl (LazOpenGLContext) skips real GL rendering under
  // csDesigning, leaving the Form Designer blank even though AddGraph
  // below succeeds.
  Options := Options + [ocoRenderAtDesignTime];

  FMaxSeries := DefaultMaxSeries;
  FAnimate := False;
  FAnimationSpeed := DefaultAnimationSpeed;
  // azure -> amber -> red: all three bright against the black background
  // (until 15 Oct 2026 dark blue -> mauve -> red, but the cubed fraction -
  // see DrawSlice - puts most values near LowColor, and dark blue on black
  // was nearly invisible; reported on demos/Benney)
  SetLowColor(RGBToColor(40, 150, 255));    // azure
  SetMidColor(RGBToColor(255, 200, 40));    // amber
  SetHighColor(RGBToColor(255, 50, 50));    // red
  FShowAxes := True;
  FAxisStyle := sasBox;
  FFadeWithAge := False;
  FPerspective := True;
  FNewestAtBack := True;
  FZAxisScale := 1;
  FUseFreqAxis := False;
  FXAxisMin := 0;
  FXAxisMax := 1;
  FShowPeakLabels := False;
  FPeakThreshold := NoPeakThreshold;
  FPeakCount := 0;
  FYaw := DefaultYaw;
  FPitch := DefaultPitch;
  FZoom := DefaultZoom;
  FTexturesBuilt := False;
  RecomputeZTicks;
  RecomputeBounds;

  FTimer := TTimer.Create(Self);
  FTimer.Interval := TimerIntervalMs;
  FTimer.Enabled := False;
  FTimer.OnTimer := @TimerTick;

  // Default demo data: DefaultMaxSeries profiles of a hump travelling
  // and slowly growing across a flat film, oldest at the front, so a
  // fresh component looks like demos/Benney's waterfall. Built
  // and added via the same AddGraph path a real caller uses - see this
  // unit's header and TVMPlot3D.BuildDefaultDemoMatrix's own comment for
  // why this is a plain Math.Sin/Exp loop (TVMobj.Create/Element are
  // themselves plain dynamic-array operations, no MKL/IPP call involved)
  // rather than anything routed through newVM's elementwise-VML/operator-
  // overload path: calling into MKL/IPP from a constructor that also runs
  // inside the Lazarus IDE's own process (true for any RunAndDesignTime
  // package's components) has previously crashed the IDE outright.
  Title := 'Waterfall Stack';
  XAxisTitle := 'Index';
  YAxisTitle := 'Value';
  ZAxisTitle := 'Time';
  for k := 0 to DefaultMaxSeries - 1 do
    AddGraph(BuildDefaultDemoSlice(k / (DefaultMaxSeries - 1)));
end;

destructor TVMPlotStack.Destroy;
begin
  // See TVMPlot2D.Destroy's/TVMPlot3D.Destroy's comment (uVMPlot2D.pas/
  // uVMPlot3D.pas) for why this guards on HandleAllocated - same
  // app-termination crash applies here.
  if HandleAllocated and MakeCurrent then FreeAllTextures;
  inherited Destroy;
end;

procedure TVMPlotStack.SetMaxSeries(AValue: Integer);
const
  s = 'TVMPlotStack.SetMaxSeries : ';
begin
  assert(AValue > 0, s + 'MaxSeries must be positive');
  if FMaxSeries = AValue then Exit;
  FMaxSeries := AValue;
  TrimStack;
  RecomputeZTicks;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetAnimate(AValue: Boolean);
begin
  if FAnimate = AValue then Exit;
  FAnimate := AValue;
  FTimer.Enabled := FAnimate;
end;

procedure TVMPlotStack.SetLowColor(AValue: TColor);
var
  Clr: TColor;
begin
  FLowColor := AValue;
  // Same ColorToRGB + and-$FF/shr-8/shr-16 byte extraction TVMPlot2D uses
  // for its own per-series LineColor (uVMPlot2D.pas) - resolves system
  // colours (e.g. clBtnFace) to real RGB first, same TColor byte layout.
  Clr := ColorToRGB(AValue);
  FLowR := (Clr and $FF) / 255;
  FLowG := ((Clr shr 8) and $FF) / 255;
  FLowB := ((Clr shr 16) and $FF) / 255;
  Invalidate;
end;

procedure TVMPlotStack.SetMidColor(AValue: TColor);
var
  Clr: TColor;
begin
  FMidColor := AValue;
  Clr := ColorToRGB(AValue);
  FMidR := (Clr and $FF) / 255;
  FMidG := ((Clr shr 8) and $FF) / 255;
  FMidB := ((Clr shr 16) and $FF) / 255;
  Invalidate;
end;

procedure TVMPlotStack.SetHighColor(AValue: TColor);
var
  Clr: TColor;
begin
  FHighColor := AValue;
  Clr := ColorToRGB(AValue);
  FHighR := (Clr and $FF) / 255;
  FHighG := ((Clr shr 8) and $FF) / 255;
  FHighB := ((Clr shr 16) and $FF) / 255;
  Invalidate;
end;

procedure TVMPlotStack.SetAxisStyle(AValue: TVMPlotStackAxisStyle);
begin
  if FAxisStyle = AValue then Exit;
  FAxisStyle := AValue;
  Invalidate;
end;

procedure TVMPlotStack.SetNewestAtBack(AValue: Boolean);
begin
  if FNewestAtBack = AValue then Exit;
  FNewestAtBack := AValue;
  ClearStack;     // the held slices' Ages mean the other thing
end;

procedure TVMPlotStack.SetZAxisScale(AValue: Double);
begin
  if (AValue <= 0) or (FZAxisScale = AValue) then Exit;
  FZAxisScale := AValue;
  RecomputeZTicks;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetPerspective(AValue: Boolean);
begin
  if FPerspective = AValue then Exit;
  FPerspective := AValue;
  Invalidate;
end;

// World Z of a slice of the given Age: the newest (Age 0) at +HalfD,
// nearest the camera, the oldest kept (Age MaxSeries) at -HalfD - see
// DEPTH DIRECTION above
function TVMPlotStack.AgeToZ(Age: Double): Double;
begin
  Result := (0.5 - Age / FMaxSeries) * StackDepth;
end;

// Perspective camera distance from the stack's centre that shows the same
// half-height (FZoom) there as the orthographic view does
function TVMPlotStack.CameraDistance: Double;
begin
  Result := FZoom / Tan(PerspectiveFovY / 2 * Pi / 180);
end;

procedure TVMPlotStack.SetFadeWithAge(AValue: Boolean);
begin
  if FFadeWithAge = AValue then Exit;
  FFadeWithAge := AValue;
  Invalidate;
end;

procedure TVMPlotStack.SetShowAxes(AValue: Boolean);
begin
  if FShowAxes = AValue then Exit;
  FShowAxes := AValue;
  Invalidate;
end;

procedure TVMPlotStack.SetUseFrequencyAxis(AValue: Boolean);
begin
  if FUseFreqAxis = AValue then Exit;
  FUseFreqAxis := AValue;
  RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetXAxisMin(AValue: Double);
begin
  if FXAxisMin = AValue then Exit;
  FXAxisMin := AValue;
  if FUseFreqAxis then begin
    RecomputeBounds;
    InvalidateTextures;
    Invalidate;
  end;
end;

procedure TVMPlotStack.SetXAxisMax(AValue: Double);
begin
  if FXAxisMax = AValue then Exit;
  FXAxisMax := AValue;
  if FUseFreqAxis then begin
    RecomputeBounds;
    InvalidateTextures;
    Invalidate;
  end;
end;

// Single source of truth for "where along the X axis, as a [0,1] fraction,
// does this value sit" - used by DrawAxisLines/DrawAxisLabels to place tick
// marks/labels. FUseFreqAxis=False (default) reproduces the original
// bin-index-only behaviour exactly (v IS the bin index, FFrontN-1 is the
// last one); FUseFreqAxis=True maps v through XAxisMin..XAxisMax instead -
// see UseFrequencyAxis's own property comment.
function TVMPlotStack.XValueToFrac(v: Double): Double;
begin
  if FUseFreqAxis then begin
    if FXAxisMax - FXAxisMin <> 0 then
      result := (v - FXAxisMin) / (FXAxisMax - FXAxisMin)
    else
      result := 0;
  end else
    result := v / Max(FFrontN - 1, 1);
end;

procedure TVMPlotStack.SetShowPeakLabels(AValue: Boolean);
begin
  if FShowPeakLabels = AValue then Exit;
  FShowPeakLabels := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetPeakThreshold(AValue: Double);
begin
  if FPeakThreshold = AValue then Exit;
  FPeakThreshold := AValue;
  if FShowPeakLabels then begin
    InvalidateTextures;
    Invalidate;
  end;
end;

// Searches the front (most recently added, index 0) slice for every
// local maximum (Y[j] >= both neighbours, or the lone exposed edge value
// where there's only one neighbour) at or above PeakThreshold, then keeps
// at most MaxPeakLabels of them: sorted strongest-first, greedily
// accepting each candidate only if it's at least
// Max(Slice.N*MinPeakSeparationFrac, MinPeakSeparationBins) bins away
// from every already-accepted one (classic non-maximum suppression) -
// without this, Hamming-window leakage spreading one real tone's energy
// across several adjacent bins would otherwise report that single
// feature several times over. Records each accepted peak's world
// position (matching DrawSlice's own per-vertex wx/wy/wz formulas
// exactly, so DrawPeakMarker's dots overlay the ribbon precisely) and
// builds its label text (X-axis value - bin index, or frequency when
// UseFrequencyAxis, same domain the tick labels use - and Y value
// together). Called only from BuildTextures, same "only touch GL texture
// state from inside a Paint call, once MakeCurrent has already
// succeeded" discipline every other *Tex field here follows - so, like
// the rest of them, this is recomputed fresh on every texture rebuild
// (i.e. after every AddGraph, via InvalidateTextures) rather than
// cached, since the front slice - and hence its peaks - changes on every
// push.
procedure TVMPlotStack.UpdatePeakLabel;
const
  PeakR = 255; PeakG = 255; PeakB = 120;   // pale yellow - distinct from the grey tick/axis labels
var
  Slice: TVMPlotStackSlice;
  CandIdx: array of Integer;
  CandVal: array of Double;
  NCand, MinSep, i, j, k: Integer;
  denom, XValue, TmpVal: Double;
  TmpIdx: Integer;
  Accepted: array of Integer;
  TooClose: Boolean;
begin
  FPeakCount := 0;
  if (not FShowPeakLabels) or (Length(FSlices) = 0) then Exit;

  Slice := FSlices[0];
  if Slice.N = 0 then Exit;

  // 1. Every local maximum at or above the threshold.
  SetLength(CandIdx, Slice.N);
  SetLength(CandVal, Slice.N);
  NCand := 0;
  for j := 0 to Slice.N - 1 do begin
    if Slice.Y[j] < FPeakThreshold then Continue;
    if (j > 0) and (Slice.Y[j - 1] > Slice.Y[j]) then Continue;
    if (j < Slice.N - 1) and (Slice.Y[j + 1] > Slice.Y[j]) then Continue;
    CandIdx[NCand] := j;
    CandVal[NCand] := Slice.Y[j];
    Inc(NCand);
  end;

  // 2. Sort candidates strongest-first (plain insertion sort - NCand is
  //    bounded by the number of genuine local maxima in one spectrum,
  //    never by Slice.N itself, so this stays cheap in practice).
  for i := 1 to NCand - 1 do begin
    j := i;
    while (j > 0) and (CandVal[j] > CandVal[j - 1]) do begin
      TmpVal := CandVal[j]; CandVal[j] := CandVal[j - 1]; CandVal[j - 1] := TmpVal;
      TmpIdx := CandIdx[j]; CandIdx[j] := CandIdx[j - 1]; CandIdx[j - 1] := TmpIdx;
      Dec(j);
    end;
  end;

  // 3. Greedily accept strongest-first, skipping anything too close to an
  //    already-accepted peak, until MaxPeakLabels are accepted or
  //    candidates run out.
  MinSep := Max(Round(Slice.N * MinPeakSeparationFrac), MinPeakSeparationBins);
  if Slice.N > 1 then denom := Slice.N - 1 else denom := 1;
  SetLength(Accepted, 0);
  SetLength(FPeakWX, MaxPeakLabels);
  SetLength(FPeakWY, MaxPeakLabels);
  SetLength(FPeakWZ, MaxPeakLabels);
  SetLength(FPeakLabelTex, MaxPeakLabels);

  for i := 0 to NCand - 1 do begin
    if FPeakCount >= MaxPeakLabels then Break;

    TooClose := False;
    for k := 0 to High(Accepted) do
      if Abs(CandIdx[i] - Accepted[k]) < MinSep then begin
        TooClose := True;
        Break;
      end;
    if TooClose then Continue;

    SetLength(Accepted, Length(Accepted) + 1);
    Accepted[High(Accepted)] := CandIdx[i];

    FPeakWX[FPeakCount] := (CandIdx[i] / denom - 0.5) * WorldWidth;
    FPeakWY[FPeakCount] := (CandVal[i] / FYScale) * HalfH;
    FPeakWZ[FPeakCount] := AgeToZ(Slice.Age);

    if FUseFreqAxis then
      XValue := FXAxisMin + (CandIdx[i] / denom) * (FXAxisMax - FXAxisMin)
    else
      XValue := CandIdx[i];

    FPeakLabelTex[FPeakCount] := CreateTextTexture(FormatTick(XValue) + '  ' + FormatTick(CandVal[i]),
      10, True, PeakR, PeakG, PeakB);
    Inc(FPeakCount);
  end;
end;

// Small marker dot at each accepted peak's world position, drawn in the
// same 3D camera pass as the ribbons themselves (called from Paint right
// after the slice loop) - independent of FShowAxes, since peak marking is
// its own feature, not part of the axis gizmo.
procedure TVMPlotStack.DrawPeakMarker;
var
  i: Integer;
begin
  if FPeakCount = 0 then Exit;
  glPointSize(8);
  glColor3f(1, 1, 1);
  glBegin(GL_POINTS);
    for i := 0 to FPeakCount - 1 do
      glVertex3d(FPeakWX[i], FPeakWY[i], FPeakWZ[i]);
  glEnd;
end;

procedure TVMPlotStack.SetTitle(const AValue: string);
begin
  if FTitle = AValue then Exit;
  FTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetXAxisTitle(const AValue: string);
begin
  if FXAxisTitle = AValue then Exit;
  FXAxisTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetYAxisTitle(const AValue: string);
begin
  if FYAxisTitle = AValue then Exit;
  FYAxisTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.SetZAxisTitle(const AValue: string);
begin
  if FZAxisTitle = AValue then Exit;
  FZAxisTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

// Advances every held slice's Age by AnimationSpeed*(interval in seconds)
// - see this unit's own ANIMATE rationale. A no-op (but still scheduled)
// while the stack is empty.
procedure TVMPlotStack.TimerTick(Sender: TObject);
var
  i: Integer;
  dAge: Double;
begin
  if Length(FSlices) = 0 then Exit;
  if FNewestAtBack then Exit;     // nothing ages in this mode
  dAge := FAnimationSpeed * (FTimer.Interval / 1000.0);
  for i := 0 to High(FSlices) do
    FSlices[i].Age := FSlices[i].Age + dAge;
  TrimStack;
  Invalidate;
end;

// Drops every slice whose Age has reached MaxSeries. FSlices is always
// kept newest (smallest Age, index 0) to oldest (largest Age) - ageing
// adds the same delta to every existing slice before a new Age=0 slice is
// inserted in front (AddGraph), and TimerTick likewise ages every slice
// uniformly - so ages are always non-decreasing with index, and whatever
// needs dropping is always a single contiguous run at the tail, found
// once and truncated with one SetLength.
procedure TVMPlotStack.TrimStack;
var
  i, cut: Integer;
begin
  cut := Length(FSlices);
  for i := 0 to High(FSlices) do
    if FSlices[i].Age >= FMaxSeries then begin
      cut := i;
      Break;
    end;
  if cut < Length(FSlices) then SetLength(FSlices, cut);
end;

// Recomputes the auto-fit value range (FYMin/FYMax, across every slice
// currently held) and the resulting FYTicks/FXTicks - FXTicks reflects
// only the most recently added slice's point count (FFrontN), the one
// most likely still relevant to a viewer, same rationale TVMPlot3D's
// index-based X/Y ticks use for an arbitrary matrix with no inherent
// domain. Called from AddGraph and ClearStack; deliberately NOT from
// TrimStack/TimerTick, since dropping/ageing a slice never changes what
// values are currently on screen.
//
// FYScale (Max(Abs(FYMin),Abs(FYMax))) is what DrawSlice/DrawAxisLines
// actually use to place a value in world space - see DrawSlice's own
// comment for why the mapping is anchored at value=0 (not at FYMin) so
// the stack's floor sits exactly in the X-T plane.
procedure TVMPlotStack.RecomputeBounds;
var
  i, j: Integer;
begin
  if Length(FSlices) = 0 then begin
    FYMin := -1;
    FYMax := 1;
    FFrontN := 0;
  end else begin
    FYMin := FSlices[0].Y[0];
    FYMax := FSlices[0].Y[0];
    for i := 0 to High(FSlices) do
      for j := 0 to FSlices[i].N - 1 do begin
        if FSlices[i].Y[j] < FYMin then FYMin := FSlices[i].Y[j];
        if FSlices[i].Y[j] > FYMax then FYMax := FSlices[i].Y[j];
      end;
    FFrontN := FSlices[0].N;
  end;
  if FYMax - FYMin < 1e-9 then begin
    FYMin := FYMin - 1;
    FYMax := FYMax + 1;
  end;
  FYScale := Max(Abs(FYMin), Abs(FYMax));
  if FYScale < 1e-9 then FYScale := 1;

  FYTicks := ComputeTicks(FYMin, FYMax, 5);
  if FUseFreqAxis then
    FXTicks := ComputeTicks(FXAxisMin, FXAxisMax, 5)
  else if FFrontN > 1 then
    FXTicks := ComputeTicks(0, FFrontN - 1, 5)
  else
    FXTicks := ComputeTicks(0, 1, 2);
end;

// Recomputes FZTicks - "nice" Age values in [0,MaxSeries], independent of
// any actual data - called whenever MaxSeries changes (and once from
// Create). Kept separate from RecomputeBounds since it doesn't depend on
// FSlices at all: these tick positions stay fixed in world space even
// while Animate continuously moves the data ribbons past them, the same
// "grid stays still, data flows through it" effect a real oscilloscope
// waterfall display has.
procedure TVMPlotStack.RecomputeZTicks;
begin
  // in caller units (ZAxisScale); positions divide it back out
  FZTicks := ComputeTicks(0, FMaxSeries * FZAxisScale, 5);
end;

procedure TVMPlotStack.ResetView;
begin
  FYaw := DefaultYaw;
  FPitch := DefaultPitch;
  FZoom := DefaultZoom;
  Invalidate;
end;

// The main entry point: pulls Y's values out into a new TVMPlotStackSlice
// (an independent copy, not a reference to Y - matching newVM's general
// "the callee owns its own data" convention, e.g. CopyObj), ages every
// already-held slice by one discrete step when Animate is False (see this
// unit's own ANIMATE rationale for why Animate=True skips that - those
// slices are already ageing continuously via FTimer), then inserts the
// new slice at index 0 (Age=0, front/nearest).
procedure TVMPlotStack.SetSliceOverlay(Index: Integer; const Y: TVMobj);
const
  s = 'TVMPlotStack.SetSliceOverlay : ';
var
  i, n: Integer;
begin
  if (Index < 0) or (Index > High(FSlices)) then Exit;
  assert((Y.Rows = 1) or (Y.Cols = 1), s + 'Y must be a row or column vector');
  n := Y.Rows * Y.Cols;
  assert(n = FSlices[Index].N, s + 'overlay length must match the slice');
  SetLength(FSlices[Index].Overlay, n);
  if Y.Rows = 1 then
    for i := 0 to n - 1 do FSlices[Index].Overlay[i] := Y[0, i]
  else
    for i := 0 to n - 1 do FSlices[Index].Overlay[i] := Y[i, 0];
  Invalidate;
end;

procedure TVMPlotStack.ClearOverlays;
var
  i: Integer;
begin
  for i := 0 to High(FSlices) do SetLength(FSlices[i].Overlay, 0);
  Invalidate;
end;

procedure TVMPlotStack.AddGraph(const Y: TVMobj);
const
  s = 'TVMPlotStack.AddGraph : ';
var
  NewSlice: TVMPlotStackSlice;
  i, n: Integer;
begin
  assert((Y.Rows = 1) or (Y.Cols = 1), s + 'Y must be a row or column vector');
  n := Y.Rows * Y.Cols;
  SetLength(NewSlice.Y, n);
  if Y.Rows = 1 then
    for i := 0 to n - 1 do NewSlice.Y[i] := Y[0, i]
  else
    for i := 0 to n - 1 do NewSlice.Y[i] := Y[i, 0];
  NewSlice.N := n;

  if FNewestAtBack then begin
    // one step behind the last; when full, scroll forward by one
    // (drop the front slice) - see STACKING ORDER
    if Length(FSlices) >= FMaxSeries then begin
      for i := 0 to High(FSlices) - 1 do begin
        FSlices[i] := FSlices[i + 1];
        FSlices[i].Age := FSlices[i].Age - 1;
      end;
      SetLength(FSlices, Length(FSlices) - 1);
    end;
    NewSlice.Age := Length(FSlices);
    SetLength(FSlices, Length(FSlices) + 1);
    FSlices[High(FSlices)] := NewSlice;
  end else begin
    NewSlice.Age := 0;
    if not FAnimate then
      for i := 0 to High(FSlices) do
        FSlices[i].Age := FSlices[i].Age + 1;

    SetLength(FSlices, Length(FSlices) + 1);
    for i := High(FSlices) downto 1 do
      FSlices[i] := FSlices[i - 1];
    FSlices[0] := NewSlice;
  end;

  TrimStack;
  RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlotStack.ClearStack;
begin
  SetLength(FSlices, 0);
  RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

// Default demo data: one profile, at fraction Phase (0..1) of the run, of
// a sech^2 hump travelling left to right across a flat film and growing
// as it goes, with a small capillary ripple ahead of it - the look of
// demos/Benney's solitary wave. See the constructor's own comment for why
// this is deliberately a plain Math loop with no MKL/IPP involvement.
function TVMPlotStack.BuildDefaultDemoSlice(Phase: Double): TVMobj;
const
  N = 200;
var
  M: TVMobj;
  i: Integer;
  x, c, a, s, ahead: Double;
begin
  M := TVMobj.Create(1, N);
  c := 40 + 110 * Phase;            // crest position, in points
  a := 0.05 + 0.10 * Phase;         // crest height
  for i := 0 to N - 1 do begin
    x := (i - c) / 8;
    s := 1 / Cosh(x);
    ahead := 0;
    if x > 0 then ahead := -0.25 * a * Exp(-0.35 * x) * Sin(1.6 * x);
    M[0, i] := a * s * s + ahead - 0.04 * a;
  end;
  result := M;
end;

// Draws one slice as an opaque filled ribbon (GL_TRIANGLE_STRIP, top
// vertex = the curve at its own value-gradient colour * Intensity, paired
// floor vertex = black) plus a crisp highlight line along its own top
// edge - see this unit's own COLOUR/COMPOSITING rationale for why. Skips
// slices that have already faded fully to black (Intensity<=0) - about to
// be dropped by TrimStack anyway, and invisible against the black
// background regardless.
//
// Each top-edge vertex's base colour (before the *Intensity fade below)
// is looked up once per vertex, into VR/VG/VB, from where that vertex's
// OWN Slice.Y[j] falls between the stack's global FYMin/FYMax - LowColor
// at the low end, MidColor at the midpoint, HighColor at the high end,
// each half of the [0,1] fraction interpolated separately against its own
// pair of stops - not that one slice's own local min/max, which would
// just as happily paint an ordinary noise fluctuation red for merely
// being that slice's tallest point. Computed into arrays up front rather
// than inline in the two glBegin/glEnd loops below, since the
// highlight-line pass needs the same per-vertex colour (boosted) as the
// fill pass just used, and recomputing the gradient lookup a second time
// would be pure duplicated work.
//
// The floor vertex sits at world Y=0, not at FYMin/HalfH as an earlier
// version of this unit had it - i.e. the ribbon's base is the X-T plane
// (the plane containing the index and time axes), the plane a value of
// exactly 0 maps to, per the wy formula below (Y[j]/FYScale, not
// (Y[j]-FYMin)/(FYMax-FYMin)) - so a slice with negative values genuinely
// dips below that base plane rather than the base plane trailing the
// data's own minimum.
//
// wz comes from AgeToZ: Age=0 (a just-added slice) at +HalfD, nearest
// the camera, Age=FMaxSeries at -HalfD. This was the other way round
// (-HalfD in front) until 15 Oct 2026, when the camera was a mirrored
// orthographic one truly behind the stack, and an even earlier version
// with this sign under THAT camera animated backwards (slices drifting
// towards the viewer as they aged). The sign and the camera must change
// together - see DEPTH DIRECTION above - and which way reads as "away"
// is worth re-confirming on a rendered animation after touching either.
procedure TVMPlotStack.DrawSlice(const Slice: TVMPlotStackSlice);
var
  j: Integer;
  wx, wy, wz, intensity, denom, frac, yRange, t: Double;
  VR, VG, VB: array of Double;
begin
  if FFadeWithAge then begin
    intensity := 1 - Slice.Age / FMaxSeries;
    if intensity <= 0 then Exit;
    if intensity > 1 then intensity := 1;
  end else
    intensity := 1;                 // no fade with age - see FADE
  wz := AgeToZ(Slice.Age);
  if Slice.N > 1 then denom := Slice.N - 1 else denom := 1;
  yRange := FYMax - FYMin;

  SetLength(VR, Slice.N);
  SetLength(VG, Slice.N);
  SetLength(VB, Slice.N);
  for j := 0 to Slice.N - 1 do begin
    if yRange > 0 then frac := (Slice.Y[j] - FYMin) / yRange else frac := 0;
    if frac < 0 then frac := 0
    else if frac > 1 then frac := 1;
    // Cubed, not used linearly: FYMin/FYMax are the GLOBAL extremes across
    // every currently-held slice, so a single rare outlier at either end
    // (one deep noise null, one genuine tall peak) stretches the range far
    // wider than where the bulk of ordinary data actually sits - linear
    // interpolation over that full range would land most everyday values
    // in the gradient's washed-out middle (a muddy blue-red blend) rather
    // than clearly at the LowColor end. Cubing frac before interpolating
    // pulls typical/mid-range values back down towards 0 (LowColor) while
    // leaving frac=1 (the true max) at HighColor untouched - so the noise
    // floor reads as a clean, consistent LowColor and only genuine
    // standout peaks pull towards HighColor/MidColor, which is the actual
    // "peaks show up better against the noise" effect asked for.
    frac := frac * frac * frac;
    // Two-stop piecewise blend, not one three-way interpolation: below the
    // midpoint, blend LowColor->MidColor; above it, MidColor->HighColor -
    // each half re-normalised to its own local [0,1] fraction t, so
    // MidColor is hit exactly at frac=0.5 rather than only approximately.
    if frac <= 0.5 then begin
      t := frac / 0.5;
      VR[j] := (FLowR + (FMidR - FLowR) * t) * intensity;
      VG[j] := (FLowG + (FMidG - FLowG) * t) * intensity;
      VB[j] := (FLowB + (FMidB - FLowB) * t) * intensity;
    end else begin
      t := (frac - 0.5) / 0.5;
      VR[j] := (FMidR + (FHighR - FMidR) * t) * intensity;
      VG[j] := (FMidG + (FHighG - FMidG) * t) * intensity;
      VB[j] := (FMidB + (FHighB - FMidB) * t) * intensity;
    end;
  end;

  glBegin(GL_TRIANGLE_STRIP);
    for j := 0 to Slice.N - 1 do begin
      wx := (j / denom - 0.5) * WorldWidth;
      wy := (Slice.Y[j] / FYScale) * HalfH;
      glColor3d(VR[j], VG[j], VB[j]);
      glVertex3d(wx, wy, wz);
      glColor3d(0, 0, 0);
      glVertex3d(wx, 0, wz);
    end;
  glEnd;

  glLineWidth(1.5);
  glBegin(GL_LINE_STRIP);
    for j := 0 to Slice.N - 1 do begin
      wx := (j / denom - 0.5) * WorldWidth;
      wy := (Slice.Y[j] / FYScale) * HalfH;
      glColor3d(Min(1.0, VR[j] * 1.3), Min(1.0, VG[j] * 1.3), Min(1.0, VB[j] * 1.3));
      glVertex3d(wx, wy, wz);
    end;
  glEnd;

  // the overlay curve, white, drawn with this slice so that nearer
  // ribbons still cover it in the painter's order
  if Length(Slice.Overlay) = Slice.N then begin
    glLineWidth(1.0);
    glColor3d(intensity, intensity, intensity);
    glBegin(GL_LINE_STRIP);
      for j := 0 to Slice.N - 1 do begin
        wx := (j / denom - 0.5) * WorldWidth;
        glVertex3d(wx, (Slice.Overlay[j] / FYScale) * HalfH, wz);
      end;
    glEnd;
  end;
end;

// Three white axis lines meeting at the stack's front-left corner - X=
// -HalfW (index 0), Y=0 (value 0, the X-T base plane every ribbon's floor
// sits in - see DrawSlice's own comment), Z=+HalfD (Age=0, the
// just-added/nearest slice's position) - rather than through the data's
// own centre, as TVMPlot3D's axes do: with the Index and Time axes lying
// flat in that Y=0 plane, this corner frame reads as the actual ground
// the stack sits on, and the Value axis is the one line that rises above
// (and dips below) it. Per-axis tick points are white too (no per-axis
// colour coding, matching the "white axes" requirement directly) -
// numeric labels are drawn separately in pixel space by DrawAxisLabels
// once this frame's camera transform is known.
procedure TVMPlotStack.DrawAxisLines;
var
  i: Integer;
begin
  glLineWidth(1.5);
  glColor3f(1, 1, 1);
  glBegin(GL_LINES);
    glVertex3d(-HalfW, -HalfH, HalfD); glVertex3d(-HalfW, HalfH, HalfD);
    glVertex3d(-HalfW, 0, HalfD); glVertex3d(HalfW, 0, HalfD);
    glVertex3d(-HalfW, 0, HalfD); glVertex3d(-HalfW, 0, -HalfD);
  glEnd;

  glPointSize(4);
  glColor3f(1, 1, 1);
  glBegin(GL_POINTS);
    for i := 0 to High(FYTicks) do
      glVertex3d(-HalfW, (FYTicks[i] / FYScale) * HalfH, HalfD);
    for i := 0 to High(FXTicks) do
      glVertex3d((XValueToFrac(FXTicks[i]) - 0.5) * WorldWidth, 0, HalfD);
    for i := 0 to High(FZTicks) do
      glVertex3d(-HalfW, 0, AgeToZ(FZTicks[i] / FZAxisScale));
  glEnd;
end;

// The direction from the scene's centre towards the camera, in world
// space: the rotation part of Paint's modelview is Rx(pitch).Ry(yaw), so
// this is its transpose applied to eye +Z - the same as
// TVMPlot3D.CameraWorldPos with unit distance.
procedure TVMPlotStack.CameraDir(out vx, vy, vz: Double);
var
  yawRad, pitchRad: Double;
begin
  yawRad := FYaw * Pi / 180;
  pitchRad := FPitch * Pi / 180;
  vx := -Cos(pitchRad) * Sin(yawRad);
  vy := Sin(pitchRad);
  vz := Cos(pitchRad) * Cos(yawRad);
end;

// The plot box (AxisStyle = sasBox): translucent floor, back wall and side
// wall with grid lines at every tick and a brighter edge frame, drawn
// BEFORE the ribbons so they cover it - see AXIS STYLE. Records the
// floor/side/front positions this frame for DrawAxisLabels.
procedure TVMPlotStack.DrawAxisBox;
const
  PadX = 1.03;       // planes this far beyond the ribbons' extent
  PadZ = 1.03;
  PadYFrac = 0.06;   // of the value span, above and below
var
  i: Integer;
  vx, vy, vz, yLo, yHi, pad, x0, x1, z0, z1, yFloor, yCeil, bx, bz, w: Double;
begin
  CameraDir(vx, vy, vz);
  yLo := Min(0, FYMin / FYScale * HalfH);
  yHi := Max(0, FYMax / FYScale * HalfH);
  pad := PadYFrac * Max(yHi - yLo, 1e-6);
  yLo := yLo - pad;
  yHi := yHi + pad;
  x0 := -HalfW * PadX; x1 := HalfW * PadX;
  z0 := HalfD * PadZ; z1 := -HalfD * PadZ;     // z0 front (newest), z1 back
  // floor and side wall on the side AWAY from the camera; the back wall
  // always at the oldest end, since the draw order fixes which end is
  // the front whatever the camera does
  if vy >= 0 then begin yFloor := yLo; yCeil := yHi; end
  else begin yFloor := yHi; yCeil := yLo; end;
  if vx >= 0 then bx := x0 else bx := x1;
  bz := z1;
  FBoxX := bx; FBoxY := yFloor; FBoxFront := z0; FBoxTop := yHi;

  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glColor4f(0.30, 0.30, 0.38, 0.35);
  glBegin(GL_QUADS);
    // floor
    glVertex3d(x0, yFloor, z0); glVertex3d(x1, yFloor, z0);
    glVertex3d(x1, yFloor, z1); glVertex3d(x0, yFloor, z1);
    // side wall x = bx
    glVertex3d(bx, yLo, z0); glVertex3d(bx, yLo, z1);
    glVertex3d(bx, yHi, z1); glVertex3d(bx, yHi, z0);
    // back wall z = bz
    glVertex3d(x0, yLo, bz); glVertex3d(x1, yLo, bz);
    glVertex3d(x1, yHi, bz); glVertex3d(x0, yHi, bz);
  glEnd;

  glLineWidth(1.0);
  glColor4f(0.55, 0.55, 0.62, 0.8);
  glBegin(GL_LINES);
    for i := 0 to High(FXTicks) do begin
      w := (XValueToFrac(FXTicks[i]) - 0.5) * WorldWidth;
      if (w < x0) or (w > x1) then Continue;
      glVertex3d(w, yFloor, z0); glVertex3d(w, yFloor, z1);   // floor, along Z
      glVertex3d(w, yLo, bz);    glVertex3d(w, yHi, bz);      // back wall, vertical
    end;
    for i := 0 to High(FYTicks) do begin
      w := (FYTicks[i] / FYScale) * HalfH;
      if (w < yLo) or (w > yHi) then Continue;
      glVertex3d(bx, w, z0); glVertex3d(bx, w, z1);           // side wall, along Z
      glVertex3d(x0, w, bz); glVertex3d(x1, w, bz);           // back wall, along X
    end;
    for i := 0 to High(FZTicks) do begin
      w := AgeToZ(FZTicks[i] / FZAxisScale);
      if (w > z0) or (w < z1) then Continue;
      glVertex3d(x0, yFloor, w); glVertex3d(x1, yFloor, w);   // floor, along X
      glVertex3d(bx, yLo, w);    glVertex3d(bx, yHi, w);      // side wall, vertical
    end;
  glEnd;

  // edge frame
  glLineWidth(1.5);
  glColor4f(0.80, 0.80, 0.86, 1.0);
  glBegin(GL_LINE_LOOP);   // floor outline
    glVertex3d(x0, yFloor, z0); glVertex3d(x1, yFloor, z0);
    glVertex3d(x1, yFloor, z1); glVertex3d(x0, yFloor, z1);
  glEnd;
  glBegin(GL_LINES);
    glVertex3d(bx, yLo, z0); glVertex3d(bx, yHi, z0);         // side wall's front edge
    glVertex3d(bx, yCeil, z0); glVertex3d(bx, yCeil, z1);     // its top edge
    glVertex3d(x0, yLo, bz); glVertex3d(x0, yHi, bz);         // back wall's sides
    glVertex3d(x1, yLo, bz); glVertex3d(x1, yHi, bz);
    glVertex3d(x0, yCeil, bz); glVertex3d(x1, yCeil, bz);     // and top edge
  glEnd;
  glDisable(GL_BLEND);
end;

// Projects a 3D world point to this frame's screen pixel coordinates by
// replaying - in plain Pascal, not via a GL matrix query - the exact
// camera transform Paint sets up on the GL matrix stack: glRotatef(FPitch,
// 1,0,0); glRotatef(FYaw,0,1,0); then an orthographic glOrtho(-FZoom*
// aspect,FZoom*aspect,-FZoom,FZoom,-100,100). No perspective divide, and
// no camera translate to account for (see the DefaultYaw/DefaultPitch/
// DefaultZoom comment above for why) - unlike TVMPlot3D.WorldToScreen
// (uVMPlot3D.pas), this is a straight orthographic projection: a world
// point's screen position depends only on its rotated (x,y), scaled by
// the same FZoom-derived factor Paint's own glOrtho call uses, regardless
// of depth. infront is always True (an orthographic projection has no
// "behind the camera" case within the generous +-100 near/far range every
// point here sits well inside) - kept as an out parameter purely so every
// call site's existing "if infront then ..." guard keeps compiling
// unchanged.
procedure TVMPlotStack.WorldToScreen(wx, wy, wz: Double; VW, VH: Integer;
  out sx, sy: Double; out infront: Boolean);
var
  yawRad, pitchRad, aspect, halfW, f: Double;
  x1, y1, z1, x2, y2, z2, ndcX, ndcY: Double;
begin
  yawRad := FYaw * Pi / 180;
  pitchRad := FPitch * Pi / 180;

  x1 := wx * Cos(yawRad) + wz * Sin(yawRad);
  y1 := wy;
  z1 := -wx * Sin(yawRad) + wz * Cos(yawRad);

  x2 := x1;
  y2 := y1 * Cos(pitchRad) - z1 * Sin(pitchRad);
  z2 := y1 * Sin(pitchRad) + z1 * Cos(pitchRad);

  aspect := VW / VH;
  if FPerspective then begin
    // Paint's glTranslatef(0,0,-D) then gluPerspective(FovY, aspect, ...)
    z2 := z2 - CameraDistance;
    infront := z2 < -0.1;
    f := 1 / Tan(PerspectiveFovY / 2 * Pi / 180);
    if not infront then z2 := -0.1;
    ndcX := (f / aspect) * x2 / -z2;
    ndcY := f * y2 / -z2;
  end else begin
    infront := True;
    halfW := FZoom * aspect;
    ndcX := x2 / halfW;
    ndcY := y2 / FZoom;
  end;

  sx := (ndcX * 0.5 + 0.5) * VW;
  sy := (ndcY * 0.5 + 0.5) * VH;
end;

procedure TVMPlotStack.InvalidateTextures;
begin
  FTexturesBuilt := False;
end;

procedure TVMPlotStack.FreeTextTexture(var Tex: TVMPlotTextTexture);
begin
  if Tex.Built then begin
    glDeleteTextures(1, @Tex.TexID);
    Tex.Built := False;
  end;
end;

procedure TVMPlotStack.FreeAllTextures;
var
  i: Integer;
begin
  FreeTextTexture(FTitleTex);
  FreeTextTexture(FXAxisTitleTex);
  FreeTextTexture(FYAxisTitleTex);
  FreeTextTexture(FZAxisTitleTex);
  for i := 0 to High(FXTickTex) do FreeTextTexture(FXTickTex[i]);
  for i := 0 to High(FYTickTex) do FreeTextTexture(FYTickTex[i]);
  for i := 0 to High(FZTickTex) do FreeTextTexture(FZTickTex[i]);
  for i := 0 to High(FPeakLabelTex) do FreeTextTexture(FPeakLabelTex[i]);
end;

// Renders S once via the LCL font engine into an RGBA GL texture, text
// colour (TR,TG,TB), alpha = 255-luminance. Identical technique to
// TVMPlot3D.CreateTextTexture (uVMPlot3D.pas) - see that function's own
// comment for the full rationale; duplicated rather than shared, same as
// WorldToScreen above.
function TVMPlotStack.CreateTextTexture(const S: string; FontSize: Integer;
  Bold: Boolean; TR, TG, TB: Byte): TVMPlotTextTexture;
var
  Bmp: TBitmap;
  IntfImg: TLazIntfImage;
  x, y, W, H: Integer;
  c: TFPColor;
  lum: Byte;
  TexPixels: array of Byte;
begin
  Bmp := TBitmap.Create;
  try
    Bmp.Canvas.Font.Size := FontSize;
    if Bold then Bmp.Canvas.Font.Style := [fsBold];
    W := Bmp.Canvas.TextWidth(S) + 4;
    H := Bmp.Canvas.TextHeight(S) + 4;
    if W < 1 then W := 1;
    if H < 1 then H := 1;
    Bmp.SetSize(W, H);

    Bmp.Canvas.Brush.Color := clWhite;
    Bmp.Canvas.Brush.Style := bsSolid;
    Bmp.Canvas.FillRect(0, 0, W, H);
    Bmp.Canvas.Font.Size := FontSize;
    if Bold then Bmp.Canvas.Font.Style := [fsBold];
    Bmp.Canvas.Font.Color := clBlack;
    Bmp.Canvas.Brush.Style := bsClear;
    Bmp.Canvas.TextOut(2, 2, S);

    IntfImg := Bmp.CreateIntfImage;
    try
      SetLength(TexPixels, W * H * 4);
      for y := 0 to H - 1 do
        for x := 0 to W - 1 do begin
          c := IntfImg.Colors[x, y];
          lum := (c.red shr 8 + c.green shr 8 + c.blue shr 8) div 3;
          TexPixels[(y * W + x) * 4 + 0] := TR;
          TexPixels[(y * W + x) * 4 + 1] := TG;
          TexPixels[(y * W + x) * 4 + 2] := TB;
          TexPixels[(y * W + x) * 4 + 3] := 255 - lum;
        end;
    finally
      IntfImg.Free;
    end;

    glGenTextures(1, @result.TexID);
    glBindTexture(GL_TEXTURE_2D, result.TexID);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, W, H, 0, GL_RGBA,
      GL_UNSIGNED_BYTE, @TexPixels[0]);
    result.W := W;
    result.H := H;
    result.Built := True;
  finally
    Bmp.Free;
  end;
end;

// TitleR/G/B is a light yellow, LabelR/G/B a light grey - both chosen for
// contrast against the black background, same rationale as TVMPlot3D's
// BuildTextures (uVMPlot3D.pas).
procedure TVMPlotStack.BuildTextures;
const
  TitleR = 255; TitleG = 220; TitleB = 40;
  LabelR = 225; LabelG = 225; LabelB = 225;
var
  i: Integer;
begin
  FreeAllTextures;
  FTitleTex := CreateTextTexture(FTitle, 14, True, TitleR, TitleG, TitleB);
  FXAxisTitleTex := CreateTextTexture(FXAxisTitle, 10, False, LabelR, LabelG, LabelB);
  FYAxisTitleTex := CreateTextTexture(FYAxisTitle, 10, False, LabelR, LabelG, LabelB);
  FZAxisTitleTex := CreateTextTexture(FZAxisTitle, 10, False, LabelR, LabelG, LabelB);

  SetLength(FXTickTex, Length(FXTicks));
  for i := 0 to High(FXTicks) do
    FXTickTex[i] := CreateTextTexture(FormatTick(FXTicks[i]), 9, False, LabelR, LabelG, LabelB);

  SetLength(FYTickTex, Length(FYTicks));
  for i := 0 to High(FYTicks) do
    FYTickTex[i] := CreateTextTexture(FormatTick(FYTicks[i]), 9, False, LabelR, LabelG, LabelB);

  SetLength(FZTickTex, Length(FZTicks));
  for i := 0 to High(FZTicks) do
    FZTickTex[i] := CreateTextTexture(FormatTick(FZTicks[i]), 9, False, LabelR, LabelG, LabelB);

  UpdatePeakLabel;
end;

procedure TVMPlotStack.DrawTextTexture(const Tex: TVMPlotTextTexture;
  X, Y, AngleDeg, HAlign, VAlign: Double);
var
  x0, y0: Double;
begin
  x0 := -Tex.W * HAlign;
  y0 := -Tex.H * VAlign;
  glPushMatrix;
  glTranslated(X, Y, 0);
  if AngleDeg <> 0 then glRotated(AngleDeg, 0, 0, 1);
  glBindTexture(GL_TEXTURE_2D, Tex.TexID);
  glBegin(GL_QUADS);
    glTexCoord2f(0, 1); glVertex2d(x0, y0);
    glTexCoord2f(1, 1); glVertex2d(x0 + Tex.W, y0);
    glTexCoord2f(1, 0); glVertex2d(x0 + Tex.W, y0 + Tex.H);
    glTexCoord2f(0, 0); glVertex2d(x0, y0 + Tex.H);
  glEnd;
  glPopMatrix;
end;

// Draws the fixed-position main title, plus - when FShowAxes is set -
// every tick label and axis title at its current-frame screen position
// (WorldToScreen). Must run in a pixel-space glOrtho(0,VW,0,VH,...) pass -
// see Paint. Structurally identical to TVMPlot3D.DrawAxisLabels
// (uVMPlot3D.pas), just against this component's own corner-frame axis
// geometry instead of through-the-origin axes.
procedure TVMPlotStack.DrawAxisLabels;
var
  i, VW, VH: Integer;
  sx, sy: Double;
  infront: Boolean;
  // where the scales sit: the side the Value ticks run up (ax), the level
  // the X and depth ticks lie at (ay), the front edge (az). The corner
  // lines' frame for sasCentred, the box's outer edges for sasBox.
  ax, ay, az, side: Double;
begin
  VW := Width;
  VH := Height;
  if FAxisStyle = sasBox then begin
    ax := FBoxX; ay := FBoxY; az := FBoxFront;
  end else begin
    ax := -HalfW; ay := 0; az := HalfD;
  end;
  if ax < 0 then side := -1 else side := 1;

  glEnable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 1);

  if FTitle <> '' then
    DrawTextTexture(FTitleTex, VW / 2, VH - 18, 0, 0.5, 0.5);

  if FShowAxes then begin
    for i := 0 to High(FYTicks) do begin
      WorldToScreen(ax, (FYTicks[i] / FYScale) * HalfH,
        az, VW, VH, sx, sy, infront);
      if infront then
        if side < 0 then DrawTextTexture(FYTickTex[i], sx - 8, sy, 0, 1, 0.5)
        else DrawTextTexture(FYTickTex[i], sx + 8, sy, 0, 0, 0.5);
    end;
    for i := 0 to High(FXTicks) do begin
      WorldToScreen((XValueToFrac(FXTicks[i]) - 0.5) * WorldWidth, ay,
        az, VW, VH, sx, sy, infront);
      if infront then DrawTextTexture(FXTickTex[i], sx, sy - 8, 0, 0.5, 1);
    end;
    for i := 0 to High(FZTicks) do begin
      WorldToScreen(ax, ay, AgeToZ(FZTicks[i] / FZAxisScale),
        VW, VH, sx, sy, infront);
      if infront then
        if side < 0 then DrawTextTexture(FZTickTex[i], sx - 8, sy - 8, 0, 1, 1)
        else DrawTextTexture(FZTickTex[i], sx + 8, sy - 8, 0, 0, 1);
    end;

    if FXAxisTitle <> '' then begin
      WorldToScreen(0, ay - HalfH * 0.15, az, VW, VH, sx, sy, infront);
      if infront then DrawTextTexture(FXAxisTitleTex, sx, sy - 8, 0, 0.5, 1);
    end;
    if FYAxisTitle <> '' then begin
      // Rotated 90 degrees (DrawTextTexture's AngleDeg, unused elsewhere
      // in this unit - every other label stays horizontal) so the label
      // runs parallel to the vertical Value axis, reading bottom-to-top -
      // the conventional orientation for a side axis title (read by
      // tilting your head to the left), rather than sideways-on
      // horizontal text competing for width with the tick labels next to
      // it. HAlign/VAlign stay centred (0.5,0.5): DrawTextTexture rotates
      // the quad about the (already-centred) anchor point, so this
      // remains centred on the axis either way.
      if FAxisStyle = sasBox then begin
        // horizontal, above the top of the value scale: the box reaches
        // nearly to the window's side, where a rotated title beside the
        // ticks was cut off
        WorldToScreen(ax, FBoxTop, az, VW, VH, sx, sy, infront);
        if infront then DrawTextTexture(FYAxisTitleTex, sx, sy + 10, 0, 0.5, 0);
      end else begin
        WorldToScreen(ax * 1.25, 0, az, VW, VH, sx, sy, infront);
        if infront then DrawTextTexture(FYAxisTitleTex, sx, sy, 90, 0.5, 0.5);
      end;
    end;
    if FZAxisTitle <> '' then begin
      WorldToScreen(ax, ay, 0, VW, VH, sx, sy, infront);
      if infront then
        if side < 0 then DrawTextTexture(FZAxisTitleTex, sx - 24, sy, 0, 1, 0.5)
        else DrawTextTexture(FZAxisTitleTex, sx + 24, sy, 0, 0, 0.5);
    end;
  end;

  // Independent of FShowAxes - peak markers/labels are their own
  // feature, not part of the axis gizmo. Each anchored above its own
  // marker (VAlign=0, so the label sits entirely above its Y) so the
  // label text never overlaps DrawPeakMarker's dot at the exact peak
  // position.
  for i := 0 to FPeakCount - 1 do begin
    WorldToScreen(FPeakWX[i], FPeakWY[i], FPeakWZ[i], VW, VH, sx, sy, infront);
    if infront then DrawTextTexture(FPeakLabelTex[i], sx, sy + 10, 0, 0.5, 0);
  end;

  glDisable(GL_TEXTURE_2D);
end;

// Unlit throughout - deliberately no GL_LIGHTING/normals anywhere in this
// component, unlike TVMPlot3D: the "bright top edge fading to black"
// look is a pure per-vertex colour gradient (see DrawSlice), not a
// lit-surface effect, and a black background/floor makes an actual light
// source unnecessary. GL_DEPTH_TEST is likewise never enabled - see this
// unit's own COMPOSITING rationale for why draw order alone is what
// produces "new graphs hide old ones" here.
procedure TVMPlotStack.Paint;
var
  aspect: Double;
  i: Integer;
begin
  if not MakeCurrent then Exit;
  if (Width = 0) or (Height = 0) then Exit;

  if not FTexturesBuilt then begin
    BuildTextures;
    FTexturesBuilt := True;
  end;

  glViewport(0, 0, Width, Height);
  aspect := Width / Height;

  // True orthographic projection - deliberately not gluPerspective - see
  // the DefaultYaw/DefaultPitch/DefaultZoom comment above for why. FZoom
  // is the view volume's half-height in world units (DoMouseWheel zooms
  // by shrinking/growing it, not by moving a camera); +-100 for near/far
  // comfortably clips nothing this component ever draws (StackDepth/
  // WorldWidth/ValueScale are all well under that).
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity;
  if FPerspective then
    gluPerspective(PerspectiveFovY, aspect, 0.5, CameraDistance + 100)
  else
    glOrtho(-FZoom * aspect, FZoom * aspect, -FZoom, FZoom, -100, 100);

  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity;
  if FPerspective then glTranslatef(0, 0, -CameraDistance);
  glRotatef(FPitch, 1, 0, 0);
  glRotatef(FYaw, 0, 1, 0);

  glClearColor(0, 0, 0, 1);
  glClear(GL_COLOR_BUFFER_BIT or GL_DEPTH_BUFFER_BIT);
  glShadeModel(GL_SMOOTH);
  glDisable(GL_LIGHTING);
  glDisable(GL_DEPTH_TEST);
  glDisable(GL_BLEND);

  // Back-to-front: oldest (largest Age, furthest) first, newest (Age~0,
  // nearest) last - see this unit's own COMPOSITING rationale for why
  // this plain draw order alone is enough for a nearer graph to hide an
  // older one's overlapping features.
  // the plot box goes in first, so every ribbon covers it - see AXIS STYLE
  if FShowAxes and (FAxisStyle = sasBox) then DrawAxisBox;

  for i := High(FSlices) downto 0 do
    DrawSlice(FSlices[i]);

  // Drawn after every ribbon too, same reason as the axis lines below -
  // with no depth test, an opaque frontmost ribbon would otherwise be
  // able to paint over the marker.
  DrawPeakMarker;

  // Axis lines/ticks are drawn AFTER every ribbon, not before - the
  // Index (X) axis sits at the same Z as the frontmost (Age=0) slice's
  // own floor (see DrawAxisLines), so with no depth test in play (see
  // this procedure's own header comment) an opaque frontmost ribbon
  // drawn on top of it would otherwise paint straight over it wherever
  // the curve swings through that row of pixels. Drawing axes last keeps
  // them always legible, in front of every graph, regardless of how tall
  // the frontmost one gets.
  if FShowAxes and (FAxisStyle = sasCentred) then DrawAxisLines;

  // --- pixel-space pass: main title, axis titles, tick labels - see
  // TVMPlot3D.Paint's own comment for why DrawAxisLabels runs against the
  // still-active 3D camera transform (via WorldToScreen) rather than
  // after switching to pixel space; only the final glOrtho/glViewport
  // below (for drawing the resulting 2D label quads) needs to be
  // pixel-space. ---
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
  glViewport(0, 0, Width, Height);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity;
  glOrtho(0, Width, 0, Height, -1, 1);
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity;

  DrawAxisLabels;

  SwapBuffers;
end;

procedure TVMPlotStack.Resize;
begin
  inherited Resize;
  Invalidate;
end;

procedure TVMPlotStack.MouseDown(Button: TMouseButton; Shift: TShiftState;
  X, Y: Integer);
begin
  inherited MouseDown(Button, Shift, X, Y);
  if Button = mbLeft then begin
    FDragging := True;
    FLastMouseX := X;
    FLastMouseY := Y;
  end;
end;

procedure TVMPlotStack.MouseMove(Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseMove(Shift, X, Y);
  if not FDragging then Exit;
  // Negated - reported as feeling backwards on both axes; see
  // TVMPlot3D.MouseMove's own comment (uVMPlot3D.pas) for the fuller
  // rationale and why this is a direct response to that report rather
  // than something re-confirmed here by actually dragging.
  // + rather than the original -: the default camera was mirrored (see
  // DEPTH DIRECTION), so the same drag now needs the opposite sign to move
  // the picture the same way
  FYaw := FYaw + (X - FLastMouseX) * 0.5;
  FPitch := EnsureRange(FPitch + (Y - FLastMouseY) * 0.5, -89.0, 89.0);
  FLastMouseX := X;
  FLastMouseY := Y;
  Invalidate;
end;

procedure TVMPlotStack.MouseUp(Button: TMouseButton; Shift: TShiftState;
  X, Y: Integer);
begin
  inherited MouseUp(Button, Shift, X, Y);
  FDragging := False;
end;

function TVMPlotStack.DoMouseWheel(Shift: TShiftState; WheelDelta: Integer;
  MousePos: TPoint): Boolean;
begin
  // Smaller FZoom = smaller ortho view volume = zoomed in, same sign
  // convention (WheelDelta>0 zooms in) as the camera-distance version
  // this replaced.
  FZoom := EnsureRange(FZoom - WheelDelta / 120 * 0.3, 1.5, 20.0);
  Invalidate;
  result := True;
end;

procedure Register;
begin
  {$I uvmplotstack_icon.lrs}
  RegisterComponents('newVM', [TVMPlotStack]);
end;

end.
