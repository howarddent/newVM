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

unit uVMPlot2D;

{*******************************************************************************

     TVMPlot2D - a reusable, droppable-on-a-form LCL component wrapping
     TOpenGLControl (LazOpenGLContext) that plots one or more newVM (TVMobj)
     vectors, each against its own X vector (see SetData vs PlotXY below
     for the two ways to get data in). This is the rendering engine of the
     Graphs/Plot2D demo (uplot2dmain.pas), lifted out into a standalone
     component so it isn't tied to that one form/function - see that unit's
     header for the original single-series version this was generalised
     from, and the TEXT RENDERING/LAYOUT notes there, which still apply
     unchanged (every title/tick label is rendered once via the LCL font
     engine into a cached GL texture; the paint handler renders in a
     data-space pass then a pixel-space chrome pass).

     Usage:
       Plot := TVMPlot2D.Create(Self);
       Plot.Parent := Self;
       Plot.Align := alClient;
       Plot.Title := 'y = sin(x), cos(x)';
       Plot.SetSeriesStyle(0, clRed, 2.0, plsSolid, 'sin(x)');
       Plot.SetSeriesStyle(1, clBlue, 1.5, plsDash, 'cos(x)');
       Plot.SetData(X, [YSin, YCos]);   // X, YSin, YCos: TVMobj row/col vectors

       // a third series drawn as points only, no connecting line:
       Plot.SetSeriesStyle(2, clGreen, 1.0, plsNone, 'samples', pmsCircle, 8.0);

       // built up one point at a time instead - e.g. streaming data -
       // rather than from a pre-built TVMobj vector:
       Plot.PlotXY(0.1, 0.4, 3);
       Plot.PlotXY(0.2, 0.55, 3);

     SetData takes a single TVMobj for X and an open array of up to
     VMPlotMaxSeries (16) TVMobj vectors for Y - each must be the same
     length as X (row or column shaped, either is accepted, matching
     newVM's (1,N)/(N,1) vector convention) - all sharing that one X for
     this call. PlotXY(X, Y, PlotLine) is the incremental alternative:
     appends a single (X,Y) point to series PlotLine, extending it by one
     point rather than replacing its whole dataset - each series keeps its
     own X internally, so PlotXY on one PlotLine never disturbs any other
     series, whether that series came from SetData or its own PlotXY
     calls (freely mixable on the same PlotLine too - it always appends to
     whatever's already there). Both recompute the combined bounding box/
     ticks from every series' data on every call, so either is fine for
     interactive/streaming use at a reasonable point rate, but repeated
     PlotXY calls against an already-large series aren't optimised for
     very high-frequency appends. Per-series LineColor/
     LineWidth/LineStyle (solid/dash/dot/none, via GL_LINE_STIPPLE)/
     MarkerShape/MarkerSize/Name are exposed both as a published `Series`
     collection (editable per-slot at design time in the Object Inspector)
     and via the SetSeriesStyle convenience method for runtime code.
     MarkerShape (square/diamond/circle, default none) draws a marker
     glyph at every data vertex, filled with the series' LineColor and
     outlined in black, at a constant pixel size set by MarkerSize -
     independent of LineStyle, so a series can show a line, markers, or
     both together; LineStyle=plsNone with a MarkerShape set gives a
     points-only series (no connecting line), e.g. for a discrete/
     collocation series plotted alongside a smooth interpolated one - see
     DrawMarker/DrawMarkers. A series' Name, when non-empty, both labels
     it in the auto-sized legend panel drawn in the top right of the plot
     rectangle (a colour/style-matched line swatch, a marker glyph if one
     is set, and the name) and is skipped from the legend entirely when
     left blank - so the legend only appears once at least one series has
     a Name set, and never needs disabling explicitly. Title/XAxisTitle/
     YAxisTitle are plain published string properties. All other
     published behaviour (Align, Anchors, Color, mouse/key events, etc.)
     comes straight from the inherited TOpenGLControl - nothing needs
     re-declaring for those.

     SEGMENTS: a line series with Series[i].Segments set draws its points
     as separate lines, one for each consecutive pair, in place of one
     joined strip. Added for demos/weak_laplace's equipotentials: the
     pieces a contouring pass returns are not in order along the curve.

     BAR SERIES: a series' PlotType (pstLine, the default, or pstBar) makes
     it a bar series - one filled bar per point, from y = 0 to the value,
     centred on its X, BarWidth (default 0.8) times that series' smallest
     X spacing wide, filled with LineColor and outlined in black, drawn
     under every line series. Line/marker styling is ignored for bars, and
     the legend shows a filled swatch. With any bar series plotted the
     Y range always includes 0, and when every value is >= 0 the axis
     starts exactly at 0 (no margin below). Several bar series share the
     same X slots and simply overlap, drawn in series order. For example:
       Plot.SetSeriesBar(0, clSkyBlue, 'monthly total');
       Plot.SetSeriesStyle(1, clRed, 2.0, plsSolid, 'average', pmsCircle);
       Plot.SetData(X, [Totals, Averages]);

     WHISKER SERIES: SetWhiskerData(Index, X, Lo, BoxLo, BoxHi, Hi) makes
     series Index a box-and-whisker series (PlotType pstWhisker): at each
     X a box from BoxLo to BoxHi filled with LineColor and outlined in
     black, and black whiskers out to Lo and Hi with short caps - e.g. a
     month's mean daily min..max as the box and its extremes as the
     whiskers. Width as for bars (BarWidth x the smallest X spacing); drawn
     after bars and before line series; the Y range covers Lo..Hi but is
     not forced to include 0. SetData only ever fills series 0..n-1, so put
     the whisker series after them, e.g.
       Plot.SetData(X, [MaxMean, MinMean]);          // series 0, 1
       Plot.SetWhiskerData(2, X, Lowest, MinMean, MaxMean, Highest);

     CATEGORY LABELS: SetXTickLabels(Positions, Labels) replaces the
     automatic numeric X ticks with labelled ones at the given positions
     (e.g. month names under bars at x = 0..11) until ClearXTickLabels.

     LABELLED X BANDS: AddXBand(X0, X1, Color, Caption) marks an X range -
     e.g. the EEG's delta/theta/alpha/beta bands on a spectrum - with a
     faint tint of Color across the full height of the plot (pass 1,
     under the gridlines and data) and a solid bar of it along the top
     edge with Caption centred inside in bold (pass 2, pixel space, so a
     constant height). Clipped to the visible X range, and a caption is
     dropped where its bar is too narrow for it; bands don't move the
     bounds. A top-corner legend moves down below the bars. The text is
     black, as every label here, so light colours read best. ClearXBands
     removes them all.

     LABELLED X MARKERS: AddXMarker(X, Color, Caption) draws a dashed
     vertical line of Color at X across the full height of the plot - e.g.
     an EEG's spectral edge frequency - with Caption in bold at its top,
     beside the line on the side away from a top legend (left of it under
     the default top-right legend, right of it otherwise, switching sides
     where the plot edge leaves no room) and below any band bars, on a
     white panel so it reads over the data. Drawn in pass 2, pixel space, after the point markers: constant
     dash length and on top of the series. Like bands they are clipped to
     the visible X range and don't move the bounds. ClearXMarkers removes
     them all.

     POLYGRAPH FEATURES (added for anaesthesia-sims' PKPD_RLS, to stand in
     for the Delphi TPolygraf chart-recorder component). All are opt-in:
     with none of them used the component behaves exactly as before.
     - SECOND Y AXIS: Series[i].Axis := pyaY2 plots a line series against
       a second Y axis drawn on the right, with its own range, ticks and
       Y2AxisTitle. Bar and whisker series always use Y1.
     - FIXED AXES: SetXAxis/SetY1Axis/SetY2Axis(Min, Max, Interval) fix an
       axis' range in place of the automatic fit, with ticks every
       Interval from Min (0 = automatic "nice" ticks). A value beyond a
       fixed Y range is drawn at the edge, as a pen at its stop, as
       TPolygraf did. AutoXAxis/AutoY1Axis/AutoY2Axis go back to fitting.
       With X and Y1 both fixed the axes are drawn before any data arrives.
     - X AXIS FORMAT: XAxisFormat labels X (in seconds) as hh:mm:ss, hh:mm
       or mm:ss, or as an integer, two decimals or milliseconds
       (TPolygraf's H_M_S, H_M, M_S, I, D, ms).
     - SCROLLING: with a fixed X axis, XScrollMode says what PlotXY does
       when a point reaches XMax: psmInfinite extends the axis by its own
       length and doubles the tick interval (the whole record stays in
       view); psmFinite turns the page, the axis starting again at that
       point with the same length; psmRepeat starts the trace again from
       the left of the same axis, like a monitor sweep (TPolygraf declared
       this one, RepeatScroll, but never implemented it). ResetXAxis puts
       back the range first given to SetXAxis.
     - AXES THROUGH ZERO: ZeroXAxis puts the X axis' ticks and labels on
       the y = 0 line and ZeroY1Axis the Y1 axis' on x = 0, where those
       lie inside the range, leaving out the label at the crossing.
     - ShowXAxis/ShowY1Axis/ShowY2Axis hide an axis' ticks, labels and
       title (TPolygraf's Options set).
     - NewLine/NewPoint/DeleteLine are TPolygraf's calls: NewLine styles
       the next unused series and returns its index, NewPoint is PlotXY,
       DeleteLine empties one series.
     - PlotPressure(Time, Pressure, Kind) adds an anaesthetic-chart symbol
       on Y1: systolic (a V with its point on the value), diastolic (an
       inverted V), mean (a cross), pulse (a dot) or CVP (a crossed
       circle), optionally with a dotted line across the plot at that
       pressure. Unlike TPolygraf's, which were painted straight onto the
       canvas and lost at the next repaint, these are kept and redrawn.
       ClearPressures removes them.


     FEATURES TAKEN FROM THE DEMOS (2026-12). A survey of every program
     using this component found the same things being done by hand around
     it; they are now part of it. All opt-in.
     - Reset puts the component back as new (data, bands, markers, lines,
       labels, fills, tick labels, pressures, every series style, the axes
       and the legend corner; the titles stay). ResetStyles does the series
       styles alone - styles outlive ClearSeries, which several demos had a
       loop for.
     - Series[i].Visible hides a series (line, bars, markers, legend entry,
       and its part in the fit) without touching its data;
       Series[i].ShowInLegend keeps a named series out of the legend;
       ShowLegend turns the whole legend off.
     - REFERENCE LINES: AddYMarker(Y, ..) a horizontal line across the plot
       with a caption at its right-hand end; AddLine(X0, Y0, X1, Y1, ..) any
       straight segment, optionally with an arrowhead of constant pixel
       size; AddXMarker has an overload taking a line style and width. None
       uses a series slot or a legend entry. Y markers and lines count in
       the fit (a target you cannot see is no use); X markers do not.
     - AddLabel(X, Y, Text, ..) writes text at a data point.
     - AddFillBetween(A, B, Colour, Opacity) shades between two series that
       share an X grid - a confidence or tolerance band.
     - RANGE: YHeadroom adds a fraction of the fitted Y1 range above the
       data (room for the legend); IncludeX/IncludeY1 make the fit cover
       given values (a minimum extent). ClipData draws values beyond a
       fixed Y range cut off at the edge in place of held on it.
       EqualAspect gives X and Y1 the same scale in pixels.
     - XLog / Y1Log: logarithmic axes for line series, markers, bands,
       reference lines and labels (values <= 0 are left out). Ticks at the
       decades, with 2 and 5 when the range is under a decade and a half.
       Bars, whiskers and pressure symbols are not transformed.
     - NaN in a line series' X or Y breaks the line there, and is left out
       of the fit and the markers.
     - pstStep draws a line series as a staircase (each value held to the
       next X).
     - BARS: SetBarColors gives each bar of a series its own colour (a
       colour-mapped or highlighted bar without a series per bar); BarMode
       pbmStacked stands each bar series on the ones before it (positive
       and negative apart), pbmGrouped puts them side by side.
       SetHistogram bins a vector into a bar series.
     - CURSOR: ShowCursor draws a vertical line at CursorX without touching
       the data or the fit; ShowCursorValues adds a dot on each line series
       at its interpolated value and a small readout; CursorMouse lets the
       user drag it, and OnCursorChange reports it. ValueAt interpolates a
       series.
     - MOUSE: OnPlotClick and OnPlotMouseMove give the position in data
       units; PixelToData/DataToPixel convert; BarAt finds the bar under a
       pixel.
     - BeginUpdate/EndUpdate put off the refit while many points go in
       with PlotXY.
     - VMPlotPaletteColor and VMPlotBlendColor give the default palette
       and a colour ramp to callers.
     VMPlotMaxSeries is 32.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Graphics, Controls, LResources,
  IntfGraphics, FPImage, FPWritePNG,
  GL, OpenGLContext, uVMGLControl,
  {$IFDEF LINUX}
  GLX,
  {$ENDIF}
  newVM;

const
  VMPlotMaxSeries = 32;   // was 10, then 16 for demos/JetVent; 32 so a chart of many coloured series fits

type
  // plsNone suppresses the connecting line entirely (appended, not
  // inserted, so it doesn't renumber the existing three - published
  // enum properties stream by name in .lfm files, not ordinal, so this
  // wasn't required for correctness, just tidiness). Combine with
  // MarkerShape below: plsNone + a MarkerShape draws point markers with
  // no connecting line ("display as a series of points"); a real
  // LineStyle + a MarkerShape draws both, matching how most charting
  // libraries combine markers with a line.
  TVMPlotLineStyle = (plsSolid, plsDash, plsDot, plsNone);

  // Point-marker glyphs drawn at each data vertex, independent of
  // LineStyle above. pmsNone (the default) draws nothing, preserving
  // every existing series' appearance exactly - markers are strictly
  // opt-in.
  TVMPlotMarkerShape = (pmsNone, pmsSquare, pmsDiamond, pmsCircle);

  // How a series is drawn: pstLine (the default - the line strip and/or
  // markers set by LineStyle/MarkerShape, exactly as before this was
  // added), pstBar (filled bars from y = 0) or pstWhisker (box-and-whisker,
  // set with SetWhiskerData) - see the BAR SERIES and WHISKER SERIES notes
  // in the header comment.
  TVMPlotSeriesType = (pstLine, pstBar, pstWhisker, pstStep);

  // Which corner of the plot rectangle the legend panel sits in.
  TVMPlotLegendCorner = (lcTopRight, lcTopLeft, lcBottomRight, lcBottomLeft);

  // The POLYGRAPH FEATURES types - see that note in the header comment.
  // Which Y axis a line series is plotted against.
  TVMPlotYAxis = (pyaY1, pyaY2);
  // How X tick values (seconds, for the three time formats) are written.
  TVMPlotXAxisFormat = (pxfNumber, pxfHMS, pxfHM, pxfMS, pxfInteger,
    pxfDecimal, pxfMillisec);
  // What PlotXY does when a point reaches the end of a fixed X axis.
  TVMPlotScrollMode = (psmNone, psmInfinite, psmFinite, psmRepeat);
  // The symbols PlotPressure draws.
  TVMPlotPressureKind = (ppkSystolic, ppkDiastolic, ppkMean, ppkPulse, ppkCVP);
  // How several bar series share an X position - see the header note.
  TVMPlotBarMode = (pbmOverlap, pbmStacked, pbmGrouped);
  // Where AddLabel's text sits against its point.
  TVMPlotLabelAlign = (plaRight, plaLeft, plaAbove, plaBelow, plaCentre);
  TVMPlotRefKind = (prkH, prkSeg);
  TVMPlotPointEvent = procedure(Sender: TObject; X, Y: Double;
    Button: TMouseButton; Shift: TShiftState) of object;
  TVMPlotMoveEvent = procedure(Sender: TObject; X, Y: Double;
    Shift: TShiftState) of object;

  { TVMPlotSeriesStyle }

  TVMPlotSeriesStyle = class(TCollectionItem)
  private
    FLineColor: TColor;
    FLineWidth: Single;
    FLineStyle: TVMPlotLineStyle;
    FMarkerShape: TVMPlotMarkerShape;
    FMarkerSize: Single;
    FName: string;
    FPlotType: TVMPlotSeriesType;
    FBarWidth: Single;
    FSegments: Boolean;
    FAxis: TVMPlotYAxis;
    FVisible, FShowInLegend: Boolean;
    procedure SetVisible(AValue: Boolean);
    procedure SetShowInLegend(AValue: Boolean);
    procedure SetAxis(AValue: TVMPlotYAxis);
    procedure SetSegments(AValue: Boolean);
    procedure SetLineColor(AValue: TColor);
    procedure SetLineWidth(AValue: Single);
    procedure SetLineStyle(AValue: TVMPlotLineStyle);
    procedure SetMarkerShape(AValue: TVMPlotMarkerShape);
    procedure SetMarkerSize(AValue: Single);
    procedure SetName(const AValue: string);
    procedure SetPlotType(AValue: TVMPlotSeriesType);
    procedure SetBarWidth(AValue: Single);
  public
    constructor Create(ACollection: TCollection); override;
    function GetDisplayName: string; override;
  published
    property LineColor: TColor read FLineColor write SetLineColor;
    property LineWidth: Single read FLineWidth write SetLineWidth;
    property LineStyle: TVMPlotLineStyle read FLineStyle write SetLineStyle;
    // Marker fill is always LineColor (one colour per series, not a
    // separate marker palette) with a fixed black outline - see
    // TVMPlot2D.DrawMarker. MarkerSize is in pixels, constant regardless
    // of the data-space zoom/axis scale, the same convention LineWidth
    // already uses (glLineWidth is a pixel width too).
    property MarkerShape: TVMPlotMarkerShape read FMarkerShape write SetMarkerShape;
    property MarkerSize: Single read FMarkerSize write SetMarkerSize;
    // Legend label for this series - see the DrawLegend note on TVMPlot2D.
    // Left blank (the default), this series is simply omitted from the
    // legend rather than appearing with an empty label.
    property Name: string read FName write SetName;
    // pstBar draws this series as bars, pstWhisker as box-and-whiskers
    // (fill = LineColor, black outline/whiskers); LineStyle/LineWidth/
    // MarkerShape are then ignored for it.
    property PlotType: TVMPlotSeriesType read FPlotType write SetPlotType default pstLine;
    // Bar width as a fraction of the series' smallest X spacing (0..1;
    // 1 = bars touching). Also the box width of a pstWhisker series.
    property BarWidth: Single read FBarWidth write SetBarWidth;
    // True draws a pstLine series' points as separate segments, each
    // consecutive pair (0-1, 2-3, ..) one line, in place of one joined
    // strip - for contour lines and other sets of unconnected pieces.
    property Segments: Boolean read FSegments write SetSegments default False;
    // pyaY2 plots a pstLine series against the second (right-hand) Y axis.
    property Axis: TVMPlotYAxis read FAxis write SetAxis default pyaY1;
    // False hides the series (and leaves it out of the fit) without
    // touching its data.
    property Visible: Boolean read FVisible write SetVisible default True;
    // False keeps a named series out of the legend.
    property ShowInLegend: Boolean read FShowInLegend write SetShowInLegend default True;
  end;

  { TVMPlotSeriesStyles }

  TVMPlotSeriesStyles = class(TOwnedCollection)
  private
    function GetTypedItem(Index: Integer): TVMPlotSeriesStyle;
  protected
    procedure Update(Item: TCollectionItem); override;
  public
    constructor Create(AOwner: TPersistent);
    property Items[Index: Integer]: TVMPlotSeriesStyle read GetTypedItem; default;
  end;

  // A title/axis-title/tick-label string rendered once to a GL texture -
  // see the TEXT RENDERING note in uplot2dmain.pas.
  TVMPlotTextTexture = record
    TexID: GLuint;
    W, H: Integer;
    Built: Boolean;
  end;

  TVMPlotDoubleArray = array of Double;
  TVMPlotSeriesData = array of Double;

  // A labelled X range (AddXBand): a faint tint across the plot and a
  // solid bar along its top edge with Caption inside - e.g. EEG bands.
  TVMPlotXBand = record
    X0, X1: Double;
    Color: TColor;
    Caption: string;
  end;

  // A labelled X position (AddXMarker): a dashed vertical line across the
  // plot with Caption at its top - e.g. a spectral edge frequency.
  TVMPlotXMarker = record
    X: Double;
    Color: TColor;
    Caption: string;
    Styled: Boolean;            // the overload with a line style and width
    Style: TVMPlotLineStyle;
    Width: Single;
  end;

  // One PlotPressure symbol, on the Y1 axis.
  TVMPlotPressureMark = record
    X, Y: Double;
    Kind: TVMPlotPressureKind;
    Guide: Boolean;
    Color: TColor;
  end;

  // AddYMarker (prkH: YA only) or AddLine (prkSeg).
  TVMPlotRefLine = record
    Kind: TVMPlotRefKind;
    XA, YA, XB, YB: Double;
    Color: TColor;
    Style: TVMPlotLineStyle;
    Width: Single;
    Axis: TVMPlotYAxis;
    Arrow: Boolean;
    Caption: string;
  end;

  // AddLabel.
  TVMPlotLabel = record
    X, Y: Double;
    Text: string;
    Color: TColor;
    Axis: TVMPlotYAxis;
    Align: TVMPlotLabelAlign;
  end;

  // AddFillBetween.
  TVMPlotFill = record
    A, B: Integer;
    Color: TColor;
    Opacity: Double;
  end;

  { TVMPlot2D }

  TVMPlot2D = class(TVMGLControl)  // not TOpenGLControl: see Graphs/uVMGLControl.pas (Cocoa paint leak)
  private
    FXData: array[0..VMPlotMaxSeries - 1] of TVMPlotSeriesData;
    FYData: array[0..VMPlotMaxSeries - 1] of TVMPlotSeriesData;
    // Box-and-whisker values for pstWhisker series (SetWhiskerData); empty
    // for every other series. FYData holds the box midpoints for those.
    FWLo, FWBoxLo, FWBoxHi, FWHi: array[0..VMPlotMaxSeries - 1] of TVMPlotSeriesData;
    FSeriesCount: Integer;
    FHasData: Boolean;
    // False only for the constructor's own default-demo SetData call -
    // see PlotXY's comment for why this matters (a fresh component's
    // first real PlotXY call should replace that placeholder, not append
    // to it).
    FUserDataStarted: Boolean;
    FXMin, FXMax, FYMin, FYMax: Double;
    FXTicks, FYTicks: TVMPlotDoubleArray;
    // Custom X tick labels (SetXTickLabels) - used instead of the automatic
    // numeric ticks while FUseXTickLabels is set.
    FUseXTickLabels: Boolean;
    FXTickLabelPos: TVMPlotDoubleArray;
    FXTickLabels: array of string;
    FTitle, FXAxisTitle, FYAxisTitle: string;
    FSeriesStyles: TVMPlotSeriesStyles;
    FTexturesBuilt: Boolean;
    FTitleTex, FXAxisTitleTex, FYAxisTitleTex: TVMPlotTextTexture;
    FXTickTex, FYTickTex, FLegendTex: array of TVMPlotTextTexture;
    FXBands: array of TVMPlotXBand;
    FXBandTex: array of TVMPlotTextTexture;
    FBandBarH: Integer;   // height of the band bars this paint, for the legend
    FXMarkers: array of TVMPlotXMarker;
    FXMarkerTex: array of TVMPlotTextTexture;
    FVSync: Boolean;
    FLegendCorner: TVMPlotLegendCorner;
    // See TVMPlot3D's own FSwapIntervalApplied comment (uVMPlot3D.pas) -
    // same idiom, mirrored here.
    FSwapIntervalApplied: Boolean;
    // --- polygraph features (see the header note) ---
    FY2Min, FY2Max: Double;
    FY2Ticks: TVMPlotDoubleArray;
    FY2TickTex: array of TVMPlotTextTexture;
    FY2AxisTitle: string;
    FY2AxisTitleTex: TVMPlotTextTexture;
    // fixed ranges: used in place of the fitted bounds while F?Fixed is set
    FXFixed, FY1Fixed, FY2Fixed: Boolean;
    FFixXMin, FFixXMax, FFixXInterval: Double;
    FFixY1Min, FFixY1Max, FFixY1Interval: Double;
    FFixY2Min, FFixY2Max, FFixY2Interval: Double;
    FOrigXMin, FOrigXMax, FOrigXInterval: Double;   // for ResetXAxis
    FSweepShift: Double;      // psmRepeat: taken off every X when drawing
    FXAxisFormat: TVMPlotXAxisFormat;
    FXScrollMode: TVMPlotScrollMode;
    FZeroXAxis, FZeroY1Axis: Boolean;
    FShowXAxis, FShowY1Axis, FShowY2Axis: Boolean;
    FLinesAllocated: Integer;                       // NewLine's counter
    FPressures: array of TVMPlotPressureMark;
    // --- features taken from the demos (see the header note) ---
    FBarColors: array[0..VMPlotMaxSeries - 1] of array of TColor;
    FBarMode: TVMPlotBarMode;
    FRefLines: array of TVMPlotRefLine;
    FRefTex: array of TVMPlotTextTexture;
    FLabels: array of TVMPlotLabel;
    FLabelTex: array of TVMPlotTextTexture;
    FFills: array of TVMPlotFill;
    FShowLegend: Boolean;
    FYHeadroom: Double;
    FIncX, FIncY1: Boolean;
    FIncXMin, FIncXMax, FIncY1Min, FIncY1Max: Double;
    FClipData, FEqualAspect, FXLog, FY1Log: Boolean;
    FUpdateCount: Integer;
    FBoundsDirty: Boolean;
    FPlotL, FPlotB, FPlotPixW, FPlotPixH: Integer;   // the plot rectangle last drawn
    FCursorX: Double;
    FShowCursor, FShowCursorValues, FCursorMouse, FDragCur: Boolean;
    FCursorColor: TColor;
    FCursorKey: string;
    FCursorTex: array of TVMPlotTextTexture;
    FOnCursorChange: TNotifyEvent;
    FOnPlotClick: TVMPlotPointEvent;
    FOnPlotMouseMove: TVMPlotMoveEvent;
    function MapX(x: Double): Double;
    function MapY(y: Double; OnY2: Boolean): Double;
    function PixX(x: Double): Double;
    function PixY(y: Double; OnY2: Boolean): Double;
    function FormatY1Tick(v: Double): string;
    function InLegend(i: Integer): Boolean;
    procedure BarRect(iser, i: Integer; hw: Double; out X0, X1, Y0, Y1: Double);
    procedure DrawSeriesLine(iser: Integer; YLo, YHi: Double; ClampY: Boolean);
    procedure DrawFills(OnY2: Boolean);
    procedure SetRefLineStyle(AStyle: TVMPlotLineStyle; AWidth: Single);
    procedure DrawRefLines;
    procedure DrawLabels;
    procedure DrawCursor;
    procedure SetBarMode(AValue: TVMPlotBarMode);
    procedure SetShowLegend(AValue: Boolean);
    procedure SetYHeadroom(AValue: Double);
    procedure SetClipData(AValue: Boolean);
    procedure SetEqualAspect(AValue: Boolean);
    procedure SetXLog(AValue: Boolean);
    procedure SetY1Log(AValue: Boolean);
    procedure SetCursorX(AValue: Double);
    procedure SetShowCursor(AValue: Boolean);
    procedure SetShowCursorValues(AValue: Boolean);
    procedure SetCursorColor(AValue: TColor);
    procedure SetY2AxisTitle(const AValue: string);
    procedure SetXAxisFormat(AValue: TVMPlotXAxisFormat);
    procedure SetXScrollMode(AValue: TVMPlotScrollMode);
    procedure SetZeroXAxis(AValue: Boolean);
    procedure SetZeroY1Axis(AValue: Boolean);
    procedure SetShowXAxis(AValue: Boolean);
    procedure SetShowY1Axis(AValue: Boolean);
    procedure SetShowY2Axis(AValue: Boolean);
    function SeriesOnY2(iser: Integer): Boolean;
    function Y2AxisVisible: Boolean;
    function FormatXTick(v: Double): string;
    procedure AxisChanged;
    procedure HandleScroll(X: Double);
    procedure DrawPressures(PlotLeft, PlotBottom, PlotW, PlotH: Integer);
    procedure SetVSync(AValue: Boolean);
    procedure SetLegendCorner(AValue: TVMPlotLegendCorner);
    procedure ApplySwapInterval;
    procedure SetTitle(const AValue: string);
    procedure SetXAxisTitle(const AValue: string);
    procedure SetYAxisTitle(const AValue: string);
    procedure SetSeriesStyles(AValue: TVMPlotSeriesStyles);
    procedure InvalidateTextures;
    procedure FreeTextTexture(var Tex: TVMPlotTextTexture);
    procedure FreeAllTextures;
    function CreateTextTexture(const S: string; FontSize: Integer;
      Bold: Boolean; AColor: TColor = clBlack): TVMPlotTextTexture;
    procedure BuildTextures;
    procedure DrawTextTexture(const Tex: TVMPlotTextTexture;
      X, Y, AngleDeg, HAlign, VAlign: Double);
    procedure DrawAxes;
    procedure ApplyLineStyle(const Style: TVMPlotSeriesStyle);
    procedure DrawMarker(PX, PY: Double; Shape: TVMPlotMarkerShape;
      MarkerSize: Single; FillColor: TColor);
    procedure DrawMarkers(PlotLeft, PlotBottom, PlotW, PlotH: Integer);
    procedure DrawLegend(PlotLeft, PlotBottom, PlotW, PlotH: Integer);
    function BarHalfWidth(iser: Integer): Double;
    procedure DrawBars;
    procedure DrawXBandTints;
    function DrawXBandBars(PlotLeft, PlotBottom, PlotW, PlotH: Integer): Integer;
    procedure DrawXMarkers(PlotLeft, PlotBottom, PlotW, PlotH, BarH: Integer);
    procedure DrawWhiskers;
    function HasWhiskerData(iser: Integer): Boolean;
    procedure RecomputeBounds;
    procedure EnsureUserDataStarted;
    function RenderScene: Boolean;
  protected
    procedure MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
    procedure MouseMove(Shift: TShiftState; X, Y: Integer); override;
    procedure MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer); override;
  public
    constructor Create(TheOwner: TComponent); override;
    destructor Destroy; override;
    procedure Paint; override;
    procedure Resize; override;
    procedure SetData(const X: TVMobj; const YSeries: array of TVMobj);
    procedure SetSeriesStyle(Index: Integer; AColor: TColor;
      ALineWidth: Single; AStyle: TVMPlotLineStyle; const AName: string = '';
      AMarkerShape: TVMPlotMarkerShape = pmsNone; AMarkerSize: Single = 6.0);
    // Appends one (X,Y) point to PlotLine's own data, extending its length
    // by one - the incremental, point-at-a-time counterpart to SetData's
    // all-at-once TVMobj vectors. See the header comment and
    // RecomputeBounds' own comment for the full contract.
    procedure PlotXY(X, Y: Double; PlotLine: Integer);
    // Replaces series Index alone with its own X and Y vectors (row or
    // column, equal length), leaving every other series as it is - the
    // bulk form of PlotXY, for series on different grids (points and a
    // fitted curve, say) without one bounds refit per point.
    procedure SetSeriesData(Index: Integer; const X, Y: TVMobj);
    { Drops every series - SetData deliberately never shrinks the series
      count (so it can't un-render a series PlotXY populated), so a caller
      that re-plots a VARYING number of series must call this first, or a
      slot the new SetData doesn't cover keeps showing its old data }
    procedure ClearSeries;
    // Makes series Index a bar series (see the BAR SERIES header note).
    procedure SetSeriesBar(Index: Integer; AColor: TColor;
      const AName: string = ''; ABarWidth: Single = 0.8);
    // Replaces the automatic numeric X ticks with Labels at Positions (same
    // length) - e.g. category names under bars - until ClearXTickLabels.
    procedure SetXTickLabels(const Positions: array of Double;
      const Labels: array of string);
    procedure ClearXTickLabels;
    // Labelled X ranges - see TVMPlotXBand. Drawn clipped to the visible X
    // range; a caption is only drawn when it fits inside its bar. They do
    // not affect the bounds, so a band beyond the data simply isn't seen.
    procedure AddXBand(X0, X1: Double; AColor: TColor; const ACaption: string);
    procedure ClearXBands;
    // Labelled X positions - see TVMPlotXMarker. A marker outside the
    // visible X range isn't drawn; markers do not affect the bounds.
    procedure AddXMarker(X: Double; AColor: TColor; const ACaption: string);
    procedure ClearXMarkers;
    // Makes series Index a box-and-whisker series over X - see the WHISKER
    // SERIES header note. All five vectors the same length.
    procedure SetWhiskerData(Index: Integer; const X, Lo, BoxLo, BoxHi, Hi: TVMobj);
    // Renders the plot as it currently stands and writes it to FileName as
    // a PNG at the control's on-screen size. Reads the back buffer before
    // any swap, so it does not depend on the window being visible or on
    // the desktop allowing screen capture. False if there is no GL context
    // yet (the control must have been shown at least once).
    function SaveToPNG(const FileName: string): Boolean;
    // --- polygraph features (see the header note) ---
    // Fix an axis' range, with ticks every AInterval from AMin (0 gives
    // automatic ticks); the Auto calls go back to fitting the data.
    procedure SetXAxis(AMin, AMax, AInterval: Double);
    procedure SetY1Axis(AMin, AMax, AInterval: Double);
    procedure SetY2Axis(AMin, AMax, AInterval: Double);
    procedure AutoXAxis;
    procedure AutoY1Axis;
    procedure AutoY2Axis;
    // Back to the range first given to SetXAxis, after scrolling.
    procedure ResetXAxis;
    // Styles the next unused series as a line on AAxis and returns its
    // index, for NewPoint/PlotXY.
    function NewLine(AStyle: TVMPlotLineStyle; AWidth: Single; AColor: TColor;
      AAxis: TVMPlotYAxis = pyaY1; const AName: string = ''): Integer;
    procedure NewPoint(X, Y: Double; Line: Integer);
    // Empties series Line, leaving its style and every other series.
    procedure DeleteLine(Line: Integer);
    procedure PlotPressure(ATime, APressure: Double; AKind: TVMPlotPressureKind;
      AGuideLine: Boolean = False; AColor: TColor = clBlack);
    procedure ClearPressures;
    // --- features taken from the demos (see the header note) ---
    // Back to a new component's state, the titles apart.
    procedure Reset;
    // Every series slot back to its default style (palette colour, solid
    // line, no marker, no name, Y1, visible).
    procedure ResetStyles;
    // Put off the refit (and the repaint) while many points go in.
    procedure BeginUpdate;
    procedure EndUpdate;
    // A horizontal line at Y across the plot, captioned at its right end.
    procedure AddYMarker(Y: Double; AColor: TColor; const ACaption: string = '';
      AStyle: TVMPlotLineStyle = plsDash; AWidth: Single = 1.5;
      AAxis: TVMPlotYAxis = pyaY1);
    procedure ClearYMarkers;
    // A straight segment in data units, captioned at its middle; AArrow
    // puts a head (constant in pixels) on the (X1, Y1) end.
    procedure AddLine(X0, Y0, X1, Y1: Double; AColor: TColor;
      AStyle: TVMPlotLineStyle = plsSolid; AWidth: Single = 1.5;
      AArrow: Boolean = False; const ACaption: string = '';
      AAxis: TVMPlotYAxis = pyaY1);
    procedure ClearLines;
    // An X marker with its own line style and width.
    procedure AddXMarker(X: Double; AColor: TColor; const ACaption: string;
      AStyle: TVMPlotLineStyle; AWidth: Single = 1.5); overload;
    // Text at a data point.
    procedure AddLabel(X, Y: Double; const AText: string; AColor: TColor = clBlack;
      AAlign: TVMPlotLabelAlign = plaRight; AAxis: TVMPlotYAxis = pyaY1);
    procedure ClearLabels;
    // Shades between series A and B (the same number of points, on A's X).
    procedure AddFillBetween(A, B: Integer; AColor: TColor; AOpacity: Double = 0.25);
    procedure ClearFills;
    // The fit also covers these values (a minimum extent).
    procedure IncludeX(AMin, AMax: Double);
    procedure IncludeY1(AMin, AMax: Double);
    procedure ClearInclude;
    // One colour per bar of bar series Index (bars beyond the array keep
    // the series colour); an empty array goes back to one colour.
    procedure SetBarColors(Index: Integer; const Colors: array of TColor);
    // Bins Data (any shape) into Bins equal bins over its range and makes
    // series Index a bar series of the counts, or of the density.
    procedure SetHistogram(Index: Integer; const Data: TVMobj; Bins: Integer;
      AColor: TColor; const AName: string = ''; Density: Boolean = False);
    // Series Index' value at X by linear interpolation; False outside its
    // X range or across a gap.
    function ValueAt(Index: Integer; X: Double; out Y: Double): Boolean;
    // Control pixels (as the mouse events give them) to data units on X
    // and Y1; False outside the plot rectangle (X and Y are still set).
    function PixelToData(PX, PY: Integer; out X, Y: Double): Boolean;
    procedure DataToPixel(X, Y: Double; out PX, PY: Integer);
    // The bar under a control pixel, topmost series first.
    function BarAt(PX, PY: Integer; out ASeries, AIndex: Integer): Boolean;
    property CursorX: Double read FCursorX write SetCursorX;
  published
    property BarMode: TVMPlotBarMode read FBarMode write SetBarMode default pbmOverlap;
    property ShowLegend: Boolean read FShowLegend write SetShowLegend default True;
    property YHeadroom: Double read FYHeadroom write SetYHeadroom;
    property ClipData: Boolean read FClipData write SetClipData default False;
    property EqualAspect: Boolean read FEqualAspect write SetEqualAspect default False;
    property XLog: Boolean read FXLog write SetXLog default False;
    property Y1Log: Boolean read FY1Log write SetY1Log default False;
    property ShowCursor: Boolean read FShowCursor write SetShowCursor default False;
    property ShowCursorValues: Boolean read FShowCursorValues write SetShowCursorValues default False;
    property CursorMouse: Boolean read FCursorMouse write FCursorMouse default False;
    property CursorColor: TColor read FCursorColor write SetCursorColor default clGray;
    property OnCursorChange: TNotifyEvent read FOnCursorChange write FOnCursorChange;
    property OnPlotClick: TVMPlotPointEvent read FOnPlotClick write FOnPlotClick;
    property OnPlotMouseMove: TVMPlotMoveEvent read FOnPlotMouseMove write FOnPlotMouseMove;
    property Y2AxisTitle: string read FY2AxisTitle write SetY2AxisTitle;
    property XAxisFormat: TVMPlotXAxisFormat read FXAxisFormat write SetXAxisFormat default pxfNumber;
    property XScrollMode: TVMPlotScrollMode read FXScrollMode write SetXScrollMode default psmNone;
    property ZeroXAxis: Boolean read FZeroXAxis write SetZeroXAxis default False;
    property ZeroY1Axis: Boolean read FZeroY1Axis write SetZeroY1Axis default False;
    property ShowXAxis: Boolean read FShowXAxis write SetShowXAxis default True;
    property ShowY1Axis: Boolean read FShowY1Axis write SetShowY1Axis default True;
    property ShowY2Axis: Boolean read FShowY2Axis write SetShowY2Axis default True;
    property Title: string read FTitle write SetTitle;
    property XAxisTitle: string read FXAxisTitle write SetXAxisTitle;
    property YAxisTitle: string read FYAxisTitle write SetYAxisTitle;
    property Series: TVMPlotSeriesStyles read FSeriesStyles write SetSeriesStyles;
    // See TVMPlot3D's own VSync property comment (uVMPlot3D.pas) for the
    // full investigation - explicitly requests (True, default) or releases
    // (False) vsync-locked SwapBuffers, rather than leaving it to whatever
    // the platform's GL driver defaults to. Mirrored here for the same
    // reason: this component's Paint also ends in an unconditional
    // SwapBuffers with no swap-interval control of its own.
    property VSync: Boolean read FVSync write SetVSync default True;
    // Corner of the plot area the legend panel is drawn in - move it off
    // whichever corner the data crowds.
    property LegendCorner: TVMPlotLegendCorner read FLegendCorner write SetLegendCorner default lcTopRight;
  end;

// The default series palette (ten colours, wrapping), and a colour part
// of the way from C0 to C1 (T in 0..1) for ramps.
function VMPlotPaletteColor(Index: Integer): TColor;
function VMPlotBlendColor(C0, C1: TColor; T: Double): TColor;

procedure Register;

implementation

{$IFDEF WINDOWS}
// See TVMPlot3D's own identical block (uVMPlot3D.pas) for the full
// rationale - duplicated rather than shared, matching this codebase's
// general per-unit-self-contained convention (e.g. the four TVMobj* units
// themselves).
type
  TWglSwapIntervalEXT = function(interval: Integer): LongBool; stdcall;
var
  WglSwapIntervalEXTProc: TWglSwapIntervalEXT = nil;
  WglSwapIntervalResolved: Boolean = False;

function wglGetProcAddress(lpszProc: PAnsiChar): Pointer; stdcall;
  external 'opengl32.dll';
{$ENDIF}

const
  s = 'TVMPlot2D : ';

  // A 10-colour, mutually-distinguishable default palette (the classic
  // "tab10" set), applied with wrap-around (i mod 10) now that
  // VMPlotMaxSeries exceeds 10 - slots 10..15 repeat the first six colours;
  // callers with that many series should style them explicitly, as
  // demos/JetVent does.
  // Original comment follows: a 10-colour palette (the classic
  // "tab10" categorical set) applied to the Series collection's slots at
  // construction, so multiple series are readable out of the box even if
  // the caller never touches SetSeriesStyle/the Series property.
  DefaultPaletteR: array[0..9] of Byte = (31, 255, 44, 214, 148, 140, 227, 127, 188, 23);
  DefaultPaletteG: array[0..9] of Byte = (119, 127, 160, 39, 103, 86, 119, 127, 189, 190);
  DefaultPaletteB: array[0..9] of Byte = (180, 14, 44, 40, 189, 75, 194, 127, 34, 207);

function VMPlotPaletteColor(Index: Integer): TColor;
begin
  Index := Abs(Index) mod 10;
  result := RGBToColor(DefaultPaletteR[Index], DefaultPaletteG[Index], DefaultPaletteB[Index]);
end;

function VMPlotBlendColor(C0, C1: TColor; T: Double): TColor;
var
  a, b: TColor;
begin
  a := ColorToRGB(C0);
  b := ColorToRGB(C1);
  T := EnsureRange(T, 0, 1);
  result := RGBToColor(
    Round((a and $FF) + T * ((b and $FF) - (a and $FF))),
    Round(((a shr 8) and $FF) + T * (((b shr 8) and $FF) - ((a shr 8) and $FF))),
    Round(((a shr 16) and $FF) + T * (((b shr 16) and $FF) - ((a shr 16) and $FF))));
end;

// Ticks for a logarithmic axis whose range lo..hi is already in log10
// units: the decades (every n-th when there are many), with 2 and 5 times
// each when the range is under a decade and a half.
function LogTicks(lo, hi: Double): TVMPlotDoubleArray;
const
  Mant: array[0..2] of Double = (1, 2, 5);
var
  k, m, n, stepk, nm: Integer;
  v: Double;
begin
  SetLength(result, 0);
  n := 0;
  stepk := Max(1, Ceil((hi - lo) / 8));
  if hi - lo < 1.5 then nm := 3 else nm := 1;
  k := Floor(lo);
  while k <= Ceil(hi) do begin
    for m := 0 to nm - 1 do begin
      v := k + Log10(Mant[m]);
      if (v >= lo - 1e-9) and (v <= hi + 1e-9) then begin
        SetLength(result, n + 1);
        result[n] := v;
        Inc(n);
      end;
    end;
    Inc(k, stepk);
  end;
end;

{ TVMPlotSeriesStyle }

constructor TVMPlotSeriesStyle.Create(ACollection: TCollection);
begin
  inherited Create(ACollection);
  FLineColor := clBlack;
  FLineWidth := 2.0;
  FLineStyle := plsSolid;
  FMarkerShape := pmsNone;
  FMarkerSize := 6.0;
  FPlotType := pstLine;
  FBarWidth := 0.8;
  FVisible := True;
  FShowInLegend := True;
end;

function TVMPlotSeriesStyle.GetDisplayName: string;
begin
  result := Format('Series %d', [Index]);
end;

procedure TVMPlotSeriesStyle.SetLineColor(AValue: TColor);
begin
  if FLineColor = AValue then Exit;
  FLineColor := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetLineWidth(AValue: Single);
begin
  if FLineWidth = AValue then Exit;
  FLineWidth := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetLineStyle(AValue: TVMPlotLineStyle);
begin
  if FLineStyle = AValue then Exit;
  FLineStyle := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetMarkerShape(AValue: TVMPlotMarkerShape);
begin
  if FMarkerShape = AValue then Exit;
  FMarkerShape := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetMarkerSize(AValue: Single);
begin
  if FMarkerSize = AValue then Exit;
  FMarkerSize := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetName(const AValue: string);
begin
  if FName = AValue then Exit;
  FName := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetPlotType(AValue: TVMPlotSeriesType);
begin
  if FPlotType = AValue then Exit;
  FPlotType := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetAxis(AValue: TVMPlotYAxis);
begin
  if FAxis = AValue then Exit;
  FAxis := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetSegments(AValue: Boolean);
begin
  if FSegments = AValue then Exit;
  FSegments := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetBarWidth(AValue: Single);
begin
  AValue := EnsureRange(AValue, 0.05, 1.0);
  if FBarWidth = AValue then Exit;
  FBarWidth := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetVisible(AValue: Boolean);
begin
  if FVisible = AValue then Exit;
  FVisible := AValue;
  Changed(False);
end;

procedure TVMPlotSeriesStyle.SetShowInLegend(AValue: Boolean);
begin
  if FShowInLegend = AValue then Exit;
  FShowInLegend := AValue;
  Changed(False);
end;

{ TVMPlotSeriesStyles }

constructor TVMPlotSeriesStyles.Create(AOwner: TPersistent);
begin
  inherited Create(AOwner, TVMPlotSeriesStyle);
end;

function TVMPlotSeriesStyles.GetTypedItem(Index: Integer): TVMPlotSeriesStyle;
begin
  result := TVMPlotSeriesStyle(inherited GetItem(Index));
end;

procedure TVMPlotSeriesStyles.Update(Item: TCollectionItem);
begin
  inherited Update(Item);
  if (GetOwner is TVMPlot2D) then begin
    // Covers a Name edit (which needs its legend-label texture rebuilt),
    // not just Color/Width/Style edits (which don't) - cheap enough that
    // singling out Name here isn't worth the extra bookkeeping, since
    // series style edits are rare (design time, or an explicit runtime
    // SetSeriesStyle call), never a per-frame thing.
    TVMPlot2D(GetOwner).InvalidateTextures;
    // PlotType/BarWidth change the bounds too (bar half-widths, the y = 0
    // floor), so refit whenever there is data to fit.
    if TVMPlot2D(GetOwner).FHasData then TVMPlot2D(GetOwner).RecomputeBounds;
    TVMPlot2D(GetOwner).Invalidate;
  end;
end;

// "Nice" round tick step (1/2/5 x 10^n) closest to x - Heckbert's classic
// "Nice Numbers for Graph Labels" algorithm, simplified to the single case
// this needs (rounding the step itself, not the axis bounds). Ported
// unchanged from uplot2dmain.pas.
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
// from uplot2dmain.pas.
function ComputeTicks(lo, hi: Double; TargetCount: Integer): TVMPlotDoubleArray;
const
  MaxTicks = 1000;
var
  step, first, v: Double;
  n: Integer;
begin
  // A range too narrow for a Double to step across (a streamed line whose
  // first points are all 825, say, autoscaled to 825 +- 1e-12) made the
  // loop below spin for ever: first + n * step never passed hi. One tick
  // then, and never more than MaxTicks in any case.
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
    // a tick at zero comes out as e.g. -5.551E-17 once rounding creeps
    // in, and is labelled so; snap it
    if Abs(v) < step * 1e-9 then v := 0;
    result[n] := v;
    Inc(n);
    v := first + n * step;   // not v + step, which accumulates the rounding
  end;
end;

// Compact, human-friendly tick label. Ported unchanged from uplot2dmain.pas.
function FormatTick(v: Double): string;
begin
  result := FloatToStrF(v, ffGeneral, 4, 0);
end;

// See TVMPlot3D's identical function (uVMPlot3D.pas) for the full
// rationale and the measured BuildTextures cost that motivated it (6-99ms
// per call on one Linux/GTK2 dev machine) - same fix, mirrored here since
// this component's SetData/PlotXY unconditionally called InvalidateTextures
// on every call too, which matters just as much for PlotXY's streaming/
// point-at-a-time use as it did for TVMPlot3D's animated SetData caller.
function TicksChanged(const OldT, NewT: TVMPlotDoubleArray): Boolean;
var
  i: Integer;
begin
  if Length(OldT) <> Length(NewT) then begin Result := True; Exit; end;
  for i := 0 to High(NewT) do
    if OldT[i] <> NewT[i] then begin Result := True; Exit; end;
  Result := False;
end;

// Ticks every Interval from lo up to hi - a fixed axis' own interval
// (SetXAxis and friends). Falls back to nice ticks if that would be
// more than 200 of them.
function IntervalTicks(lo, hi, Interval: Double): TVMPlotDoubleArray;
var
  i, n: Integer;
begin
  if (Interval <= 0) or (hi <= lo) or ((hi - lo) / Interval > 200) then begin
    result := ComputeTicks(lo, hi, 8);
    Exit;
  end;
  n := Trunc((hi - lo) / Interval + 1e-9) + 1;
  SetLength(result, n);
  for i := 0 to n - 1 do result[i] := lo + i * Interval;
end;

// Nice ticks for an axis in seconds labelled as a time: steps of 1, 2, 5,
// 10, 15, 30 s, 1, 2, 5, 10, 15, 30 min, 1, 2, 3, 6, 12, 24 h. MinStep is
// 60 for hh:mm labels, which cannot show seconds.
function ComputeTimeTicks(lo, hi: Double; TargetCount: Integer; MinStep: Double): TVMPlotDoubleArray;
const
  Steps: array[0..17] of Double = (1, 2, 5, 10, 15, 30, 60, 120, 300, 600,
    900, 1800, 3600, 7200, 10800, 21600, 43200, 86400);
var
  raw, step, first: Double;
  i, n: Integer;
begin
  raw := (hi - lo) / Max(TargetCount - 1, 1);
  if raw > Steps[High(Steps)] then begin
    result := ComputeTicks(lo, hi, TargetCount);
    Exit;
  end;
  step := Steps[High(Steps)];
  for i := 0 to High(Steps) do
    if (Steps[i] >= raw * 0.75) and (Steps[i] >= MinStep) then begin
      step := Steps[i];
      Break;
    end;
  first := Ceil(lo / step - 1e-9) * step;
  n := 0;
  SetLength(result, 0);
  while first + n * step <= hi + step * 1e-9 do begin
    SetLength(result, n + 1);
    result[n] := first + n * step;
    Inc(n);
  end;
end;

{ TVMPlot2D }

constructor TVMPlot2D.Create(TheOwner: TComponent);
var
  i: Integer;
  Item: TVMPlotSeriesStyle;
  X, YSin, YCos: TVMobj;
  t, xv, env: Double;
const
  DemoPoints = 1000;
  DemoXMin = -10.0;
  DemoXMax = 10.0;
begin
  inherited Create(TheOwner);
  // TCustomOpenGLControl (LazOpenGLContext) skips real GL rendering under
  // csDesigning unless this option is set (TCustomOpenGLControl.
  // IsOpenGLRenderAllowed, openglcontext.pas) - without it, the component
  // would build default data below but the Form Designer would still show
  // a blank/inert control, never actually painting it.
  Options := Options + [ocoRenderAtDesignTime];

  FSeriesStyles := TVMPlotSeriesStyles.Create(Self);
  for i := 0 to VMPlotMaxSeries - 1 do begin
    Item := TVMPlotSeriesStyle(FSeriesStyles.Add);
    Item.LineColor := RGBToColor(DefaultPaletteR[i mod 10], DefaultPaletteG[i mod 10], DefaultPaletteB[i mod 10]);
  end;
  FSeriesCount := 0;
  FHasData := False;
  FTexturesBuilt := False;
  FVSync := True;
  FSwapIntervalApplied := False;
  FShowXAxis := True;
  FShowY1Axis := True;
  FShowY2Axis := True;
  FY2Min := 0; FY2Max := 1;
  FShowLegend := True;
  FCursorColor := clGray;

  // Default to the same "exp(-0.1x^2).{sin(3x),cos(3x)}" example the
  // Graphs/Plot2D demo builds in its own FormCreate (uplot2dmain.pas), so a
  // freshly-dropped component already shows a representative plot - both in
  // the Form Designer at design time and at runtime before any real
  // SetData call - rather than a blank white rectangle. Harmless to
  // overwrite later: a caller's own SetData (as the demo's FormCreate still
  // does) simply replaces this.
  //
  // Built via a plain per-element loop and scalar Math.Sin/Cos/Exp, NOT the
  // demo's own linspace/elementwise-VML/operator-overload version (which
  // calls into MKL/IPP) - this component's package is RunAndDesignTime, so
  // this constructor also runs inside the Lazarus IDE's own process when a
  // component is dropped from the palette, and calling into MKL/IPP from
  // there was observed to crash the IDE with an access violation (unlike
  // the standalone demo .exe, where the same MKL calls work fine). Plain
  // scalar Math calls sidestep that entirely and are what TVMPlot3D's own
  // BuildDefaultDemoMatrix already safely uses for the same reason.
  Title := 'y = exp(-0.1x^2) . {sin(3x), cos(3x)}';
  XAxisTitle := 'x';
  YAxisTitle := 'y';
  X := TVMobj.Create(1, DemoPoints);
  YSin := TVMobj.Create(1, DemoPoints);
  YCos := TVMobj.Create(1, DemoPoints);
  for i := 0 to DemoPoints - 1 do begin
    t := i / (DemoPoints - 1);
    xv := DemoXMin + t * (DemoXMax - DemoXMin);
    env := Exp(-0.1 * xv * xv);
    X[0, i] := xv;
    YSin[0, i] := env * Sin(3 * xv);
    YCos[0, i] := env * Cos(3 * xv);
  end;
  SetSeriesStyle(0, clRed, 2.0, plsSolid, 'exp(-0.1x^2).sin(3x)');
  SetSeriesStyle(1, clBlue, 1.5, plsDash, 'exp(-0.1x^2).cos(3x)');
  SetData(X, [YSin, YCos]);
  // SetData just marked FUserDataStarted via EnsureUserDataStarted, so a
  // later real SetData/PlotXY call knows to append/replace rather than
  // clear first - but this was the constructor's own placeholder data,
  // not a real caller's, so undo that: the component should still look
  // pristine to EnsureUserDataStarted's eyes until an actual caller does
  // something.
  FUserDataStarted := False;
end;

destructor TVMPlot2D.Destroy;
begin
  // MakeCurrent reads Handle, which forces (re-)creation of the native
  // widget if not already allocated - fine during normal operation, but
  // fatal during application termination, when the widget tree is already
  // tearing down and handle (re-)creation fails, yielding Handle=0 and a
  // 'LOpenGLSwapBuffers Handle=0' exception from the LCL's GLX backend.
  // Only attempt the GL cleanup if a handle already exists; if it doesn't,
  // there's no live GL context to leak from anyway - it's going away with
  // the window.
  if HandleAllocated and MakeCurrent then FreeAllTextures;
  FSeriesStyles.Free;
  inherited Destroy;
end;

procedure TVMPlot2D.SetTitle(const AValue: string);
begin
  if FTitle = AValue then Exit;
  FTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.SetXAxisTitle(const AValue: string);
begin
  if FXAxisTitle = AValue then Exit;
  FXAxisTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.SetYAxisTitle(const AValue: string);
begin
  if FYAxisTitle = AValue then Exit;
  FYAxisTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.SetSeriesStyles(AValue: TVMPlotSeriesStyles);
begin
  FSeriesStyles.Assign(AValue);
  Invalidate;
end;

procedure TVMPlot2D.SetLegendCorner(AValue: TVMPlotLegendCorner);
begin
  if FLegendCorner = AValue then Exit;
  FLegendCorner := AValue;
  Invalidate;
end;

// ---------------------------------------------------------------------
// Polygraph features - see the header note.
// ---------------------------------------------------------------------

// After any change to an axis' range, format or visibility: refit, and
// rebuild the labels.
procedure TVMPlot2D.AxisChanged;
begin
  RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.SetY2AxisTitle(const AValue: string);
begin
  if FY2AxisTitle = AValue then Exit;
  FY2AxisTitle := AValue;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.SetXAxisFormat(AValue: TVMPlotXAxisFormat);
begin
  if FXAxisFormat = AValue then Exit;
  FXAxisFormat := AValue;
  AxisChanged;
end;

procedure TVMPlot2D.SetXScrollMode(AValue: TVMPlotScrollMode);
begin
  if FXScrollMode = AValue then Exit;
  FXScrollMode := AValue;
  FSweepShift := 0;
  AxisChanged;
end;

procedure TVMPlot2D.SetZeroXAxis(AValue: Boolean);
begin
  if FZeroXAxis = AValue then Exit;
  FZeroXAxis := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetZeroY1Axis(AValue: Boolean);
begin
  if FZeroY1Axis = AValue then Exit;
  FZeroY1Axis := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetShowXAxis(AValue: Boolean);
begin
  if FShowXAxis = AValue then Exit;
  FShowXAxis := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetShowY1Axis(AValue: Boolean);
begin
  if FShowY1Axis = AValue then Exit;
  FShowY1Axis := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetShowY2Axis(AValue: Boolean);
begin
  if FShowY2Axis = AValue then Exit;
  FShowY2Axis := AValue;
  Invalidate;
end;

// Only line series can go on Y2: bars stand on Y1's zero, and whisker
// data is fitted with Y1.
function TVMPlot2D.SeriesOnY2(iser: Integer): Boolean;
begin
  result := (FSeriesStyles[iser].Axis = pyaY2) and
    (FSeriesStyles[iser].PlotType in [pstLine, pstStep]);
end;

// The right-hand axis is drawn once something uses it: a series on it
// (with or without data yet) or a range given to SetY2Axis.
function TVMPlot2D.Y2AxisVisible: Boolean;
var
  iser: Integer;
begin
  result := False;
  if not FShowY2Axis then Exit;
  if FY2Fixed then begin result := True; Exit; end;
  for iser := 0 to Max(FSeriesCount, FLinesAllocated) - 1 do
    if SeriesOnY2(iser) then begin result := True; Exit; end;
end;

function TVMPlot2D.FormatXTick(v: Double): string;
var
  t: Int64;
  Sign: string;
begin
  if FXLog then begin
    result := FormatTick(Power(10, v));
    Exit;
  end;
  case FXAxisFormat of
    pxfHMS, pxfHM, pxfMS: begin
      t := Round(Abs(v));
      if (v < 0) and (t > 0) then Sign := '-' else Sign := '';
      case FXAxisFormat of
        pxfHMS: result := Sign + Format('%.2d:%.2d:%.2d', [t div 3600, (t div 60) mod 60, t mod 60]);
        pxfHM:  result := Sign + Format('%.2d:%.2d', [t div 3600, (t div 60) mod 60]);
      else      result := Sign + Format('%.2d:%.2d', [t div 60, t mod 60]);
      end;
    end;
    pxfInteger:  result := Format('%.0f', [v]);
    pxfDecimal:  result := Format('%.2f', [v]);
    pxfMillisec: result := IntToStr(Round(v * 1000));
  else
    result := FormatTick(v);
  end;
end;

procedure TVMPlot2D.SetXAxis(AMin, AMax, AInterval: Double);
begin
  assert(AMax > AMin, s + 'SetXAxis : AMax must exceed AMin');
  FFixXMin := AMin; FFixXMax := AMax; FFixXInterval := AInterval;
  FOrigXMin := AMin; FOrigXMax := AMax; FOrigXInterval := AInterval;
  FXFixed := True;
  FSweepShift := 0;
  AxisChanged;
end;

procedure TVMPlot2D.SetY1Axis(AMin, AMax, AInterval: Double);
begin
  assert(AMax > AMin, s + 'SetY1Axis : AMax must exceed AMin');
  FFixY1Min := AMin; FFixY1Max := AMax; FFixY1Interval := AInterval;
  FY1Fixed := True;
  AxisChanged;
end;

procedure TVMPlot2D.SetY2Axis(AMin, AMax, AInterval: Double);
begin
  assert(AMax > AMin, s + 'SetY2Axis : AMax must exceed AMin');
  FFixY2Min := AMin; FFixY2Max := AMax; FFixY2Interval := AInterval;
  FY2Fixed := True;
  AxisChanged;
end;

procedure TVMPlot2D.AutoXAxis;
begin
  FXFixed := False;
  FSweepShift := 0;
  AxisChanged;
end;

procedure TVMPlot2D.AutoY1Axis;
begin
  FY1Fixed := False;
  AxisChanged;
end;

procedure TVMPlot2D.AutoY2Axis;
begin
  FY2Fixed := False;
  AxisChanged;
end;

procedure TVMPlot2D.ResetXAxis;
begin
  if not FXFixed then Exit;
  FFixXMin := FOrigXMin; FFixXMax := FOrigXMax; FFixXInterval := FOrigXInterval;
  FSweepShift := 0;
  AxisChanged;
end;

// What TPolygraf.NewPoint did when a point reached XMax, by XScrollMode.
// Called by PlotXY before it refits, and only with a fixed X axis.
procedure TVMPlot2D.HandleScroll(X: Double);
var
  Span, Start: Double;
  iser, i, k, n: Integer;
begin
  Span := FFixXMax - FFixXMin;
  case FXScrollMode of
    psmInfinite:
      if X >= FFixXMax then begin
        // as TPolygraf: the axis grows by its own length (so about
        // doubles) and the interval doubles with it
        FFixXMax := X + Span;
        FFixXInterval := FFixXInterval * 2;
        while (FFixXInterval > 0) and ((FFixXMax - FFixXMin) / FFixXInterval > 12) do
          FFixXInterval := FFixXInterval * 2;
      end;
    psmFinite:
      if X >= FFixXMax then begin
        FFixXMin := X;
        FFixXMax := X + Span;
      end;
    psmRepeat:
      if X - FSweepShift >= FFixXMax then begin
        while X - FSweepShift >= FFixXMax do FSweepShift := FSweepShift + Span;
        // the earlier sweeps are no longer drawn: drop their points
        Start := FFixXMin + FSweepShift;
        for iser := 0 to FSeriesCount - 1 do begin
          if FSeriesStyles[iser].PlotType <> pstLine then Continue;
          n := Length(FXData[iser]);
          k := 0;
          for i := 0 to n - 1 do
            if FXData[iser][i] >= Start then begin
              FXData[iser][k] := FXData[iser][i];
              FYData[iser][k] := FYData[iser][i];
              Inc(k);
            end;
          SetLength(FXData[iser], k);
          SetLength(FYData[iser], k);
        end;
      end;
  end;
end;

function TVMPlot2D.NewLine(AStyle: TVMPlotLineStyle; AWidth: Single; AColor: TColor;
  AAxis: TVMPlotYAxis = pyaY1; const AName: string = ''): Integer;
begin
  EnsureUserDataStarted;   // the placeholder data goes, as for a first PlotXY
  assert(FLinesAllocated < VMPlotMaxSeries, s + 'NewLine : no series left');
  result := FLinesAllocated;
  Inc(FLinesAllocated);
  FSeriesStyles[result].PlotType := pstLine;
  FSeriesStyles[result].Axis := AAxis;
  SetSeriesStyle(result, AColor, AWidth, AStyle, AName);
  if result + 1 > FSeriesCount then FSeriesCount := result + 1;
  AxisChanged;
end;

procedure TVMPlot2D.NewPoint(X, Y: Double; Line: Integer);
begin
  PlotXY(X, Y, Line);
end;

procedure TVMPlot2D.DeleteLine(Line: Integer);
begin
  assert((Line >= 0) and (Line < VMPlotMaxSeries), s + 'DeleteLine : Line out of range');
  SetLength(FXData[Line], 0);
  SetLength(FYData[Line], 0);
  SetLength(FWLo[Line], 0); SetLength(FWBoxLo[Line], 0);
  SetLength(FWBoxHi[Line], 0); SetLength(FWHi[Line], 0);
  AxisChanged;
end;

procedure TVMPlot2D.PlotPressure(ATime, APressure: Double; AKind: TVMPlotPressureKind;
  AGuideLine: Boolean = False; AColor: TColor = clBlack);
var
  n: Integer;
begin
  EnsureUserDataStarted;
  n := Length(FPressures);
  SetLength(FPressures, n + 1);
  FPressures[n].X := ATime;
  FPressures[n].Y := APressure;
  FPressures[n].Kind := AKind;
  FPressures[n].Guide := AGuideLine;
  FPressures[n].Color := AColor;
  FHasData := True;
  AxisChanged;
end;

procedure TVMPlot2D.ClearPressures;
begin
  if Length(FPressures) = 0 then Exit;
  SetLength(FPressures, 0);
  AxisChanged;
end;

// Pass 2 (pixel space): the PlotPressure symbols, each about 10 px, and
// their dotted guide lines. Y1 only.
procedure TVMPlot2D.DrawPressures(PlotLeft, PlotBottom, PlotW, PlotH: Integer);
const
  h = 5.0;          // half-width of a symbol
  Segs = 16;
var
  i, k: Integer;
  px, py, ang: Double;
  Clr: TColor;
begin
  if Length(FPressures) = 0 then Exit;
  glDisable(GL_TEXTURE_2D);
  for i := 0 to High(FPressures) do begin
    px := PlotLeft + (FPressures[i].X - FSweepShift - FXMin) / (FXMax - FXMin) * PlotW;
    py := PlotBottom + (EnsureRange(FPressures[i].Y, FYMin, FYMax) - FYMin) / (FYMax - FYMin) * PlotH;
    Clr := ColorToRGB(FPressures[i].Color);
    glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
    if FPressures[i].Guide then begin
      glLineWidth(1.0);
      glEnable(GL_LINE_STIPPLE);
      glLineStipple(2, $1111);
      glBegin(GL_LINES);
        glVertex2d(PlotLeft, py); glVertex2d(PlotLeft + PlotW, py);
      glEnd;
      glDisable(GL_LINE_STIPPLE);
    end;
    glLineWidth(1.5);
    case FPressures[i].Kind of
      ppkSystolic: begin
        glBegin(GL_LINE_STRIP);
          glVertex2d(px - h, py + 1.6 * h); glVertex2d(px, py); glVertex2d(px + h, py + 1.6 * h);
        glEnd;
      end;
      ppkDiastolic: begin
        glBegin(GL_LINE_STRIP);
          glVertex2d(px - h, py - 1.6 * h); glVertex2d(px, py); glVertex2d(px + h, py - 1.6 * h);
        glEnd;
      end;
      ppkMean: begin
        glBegin(GL_LINES);
          glVertex2d(px - h, py - h); glVertex2d(px + h, py + h);
          glVertex2d(px - h, py + h); glVertex2d(px + h, py - h);
        glEnd;
      end;
      ppkPulse: begin
        glBegin(GL_TRIANGLE_FAN);
          glVertex2d(px, py);
          for k := 0 to Segs do begin
            ang := 2 * Pi * k / Segs;
            glVertex2d(px + 0.6 * h * Cos(ang), py + 0.6 * h * Sin(ang));
          end;
        glEnd;
      end;
      ppkCVP: begin
        glBegin(GL_LINE_LOOP);
          for k := 0 to Segs - 1 do begin
            ang := 2 * Pi * k / Segs;
            glVertex2d(px + h * Cos(ang), py + h * Sin(ang));
          end;
        glEnd;
        glBegin(GL_LINES);
          glVertex2d(px - 0.7 * h, py - 0.7 * h); glVertex2d(px + 0.7 * h, py + 0.7 * h);
          glVertex2d(px - 0.7 * h, py + 0.7 * h); glVertex2d(px + 0.7 * h, py - 0.7 * h);
        glEnd;
      end;
    end;
  end;
end;

procedure TVMPlot2D.SetVSync(AValue: Boolean);
begin
  if FVSync = AValue then Exit;
  FVSync := AValue;
  FSwapIntervalApplied := False;
  Invalidate;
end;

// See TVMPlot3D.ApplySwapInterval's own comment (uVMPlot3D.pas) - identical
// logic, mirrored here since this component ends its own Paint in an
// unconditional SwapBuffers too.
procedure TVMPlot2D.ApplySwapInterval;
begin
  if FSwapIntervalApplied then Exit;
  {$IFDEF LINUX}
  if Assigned(glXSwapIntervalEXT) and Assigned(glXGetCurrentDisplay) and
     Assigned(glXGetCurrentDrawable) then
    glXSwapIntervalEXT(glXGetCurrentDisplay(), glXGetCurrentDrawable(), Ord(FVSync))
  else if Assigned(glXSwapIntervalMESA) then
    glXSwapIntervalMESA(Ord(FVSync));
  {$ENDIF}
  {$IFDEF WINDOWS}
  if not WglSwapIntervalResolved then begin
    Pointer(WglSwapIntervalEXTProc) := wglGetProcAddress('wglSwapIntervalEXT');
    WglSwapIntervalResolved := True;
  end;
  if Assigned(WglSwapIntervalEXTProc) then
    WglSwapIntervalEXTProc(Ord(FVSync));
  {$ENDIF}
  FSwapIntervalApplied := True;
end;

procedure TVMPlot2D.SetSeriesStyle(Index: Integer; AColor: TColor;
  ALineWidth: Single; AStyle: TVMPlotLineStyle; const AName: string = '';
  AMarkerShape: TVMPlotMarkerShape = pmsNone; AMarkerSize: Single = 6.0);
begin
  assert((Index >= 0) and (Index < VMPlotMaxSeries),
    s + 'SetSeriesStyle : Index out of range');
  FSeriesStyles[Index].LineColor := AColor;
  FSeriesStyles[Index].LineWidth := ALineWidth;
  FSeriesStyles[Index].LineStyle := AStyle;
  FSeriesStyles[Index].Name := AName;
  FSeriesStyles[Index].MarkerShape := AMarkerShape;
  FSeriesStyles[Index].MarkerSize := AMarkerSize;
end;

// One-call convenience for a bar series - see the BAR SERIES header note.
// Series styles feed RecomputeBounds (bar half-widths, the y = 0 floor), so
// the bounds are refreshed here too in case data was assigned first.
procedure TVMPlot2D.SetSeriesBar(Index: Integer; AColor: TColor;
  const AName: string = ''; ABarWidth: Single = 0.8);
begin
  assert((Index >= 0) and (Index < VMPlotMaxSeries),
    s + 'SetSeriesBar : Index out of range');
  FSeriesStyles[Index].LineColor := AColor;
  FSeriesStyles[Index].Name := AName;
  FSeriesStyles[Index].BarWidth := ABarWidth;
  FSeriesStyles[Index].PlotType := pstBar;
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.SetXTickLabels(const Positions: array of Double;
  const Labels: array of string);
var
  i: Integer;
begin
  assert(Length(Positions) = Length(Labels),
    s + 'SetXTickLabels : Positions and Labels must be the same length');
  SetLength(FXTickLabelPos, Length(Positions));
  SetLength(FXTickLabels, Length(Labels));
  for i := 0 to High(Positions) do begin
    FXTickLabelPos[i] := Positions[i];
    FXTickLabels[i] := Labels[i];
  end;
  FUseXTickLabels := True;
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.AddXBand(X0, X1: Double; AColor: TColor; const ACaption: string);
var
  n: Integer;
begin
  n := Length(FXBands);
  SetLength(FXBands, n + 1);
  FXBands[n].X0 := Min(X0, X1);
  FXBands[n].X1 := Max(X0, X1);
  FXBands[n].Color := AColor;
  FXBands[n].Caption := ACaption;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.ClearXBands;
begin
  if Length(FXBands) = 0 then Exit;
  SetLength(FXBands, 0);
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.AddXMarker(X: Double; AColor: TColor; const ACaption: string);
var
  n: Integer;
begin
  n := Length(FXMarkers);
  SetLength(FXMarkers, n + 1);
  FXMarkers[n].X := X;
  FXMarkers[n].Color := AColor;
  FXMarkers[n].Caption := ACaption;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.ClearXMarkers;
begin
  if Length(FXMarkers) = 0 then Exit;
  SetLength(FXMarkers, 0);
  InvalidateTextures;
  Invalidate;
end;

// Pass 2 (pixel space): each marker's dashed line from the X axis up to
// the band bars (BarH, 0 with none), then its caption on a white panel
// just below the bars, on the side of the line away from a top legend.
procedure TVMPlot2D.DrawXMarkers(PlotLeft, PlotBottom, PlotW, PlotH, BarH: Integer);
const
  Gap = 4;    // between the line and its caption
  Pad = 2;    // the caption panel's margin round the text
var
  i: Integer;
  px, LineTop, tx, ty, xv: Double;
  Clr: TColor;
  HasTex: Boolean;
begin
  if Length(FXMarkers) = 0 then Exit;
  LineTop := PlotBottom + PlotH - BarH;
  for i := 0 to High(FXMarkers) do begin
    xv := MapX(FXMarkers[i].X);
    if IsNan(xv) or (xv < FXMin) or (xv > FXMax) then Continue;
    px := PlotLeft + (xv - FXMin) / (FXMax - FXMin) * PlotW;
    Clr := ColorToRGB(FXMarkers[i].Color);
    glDisable(GL_TEXTURE_2D);
    glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
    if FXMarkers[i].Styled then
      SetRefLineStyle(FXMarkers[i].Style, FXMarkers[i].Width)
    else begin
      glLineWidth(1.5);
      glEnable(GL_LINE_STIPPLE);
      glLineStipple(2, $0F0F);   // 8 px on, 8 px off - finer than plsDash
    end;
    glBegin(GL_LINES);
      glVertex2d(px, PlotBottom); glVertex2d(px, LineTop);
    glEnd;
    glDisable(GL_LINE_STIPPLE);

    HasTex := (i <= High(FXMarkerTex)) and FXMarkerTex[i].Built;
    if not HasTex then Continue;
    // on the side away from a top legend (left of the line under a
    // top-right one), unless the caption would leave the plot there
    if FLegendCorner = lcTopRight then begin
      tx := px - Gap - FXMarkerTex[i].W;
      if tx - Pad < PlotLeft then tx := px + Gap;
    end else begin
      tx := px + Gap;
      if tx + FXMarkerTex[i].W + Pad > PlotLeft + PlotW then
        tx := px - Gap - FXMarkerTex[i].W;
    end;
    ty := LineTop - Pad - FXMarkerTex[i].H;   // bottom of the text
    glColor4f(1, 1, 1, 0.85);
    glBegin(GL_QUADS);
      glVertex2d(tx - Pad, ty - Pad); glVertex2d(tx + FXMarkerTex[i].W + Pad, ty - Pad);
      glVertex2d(tx + FXMarkerTex[i].W + Pad, LineTop); glVertex2d(tx - Pad, LineTop);
    glEnd;
    glEnable(GL_TEXTURE_2D);
    glColor4f(1, 1, 1, 1);
    DrawTextTexture(FXMarkerTex[i], tx, ty, 0, 0, 0);
    glDisable(GL_TEXTURE_2D);
  end;
end;

// Pass 1 (data space): each band's faint full-height tint, under the
// gridlines and data.
procedure TVMPlot2D.DrawXBandTints;
var
  i: Integer;
  a, b: Double;
  Clr: TColor;
begin
  for i := 0 to High(FXBands) do begin
    a := MapX(FXBands[i].X0);
    b := MapX(FXBands[i].X1);
    if IsNan(b) then Continue;
    if IsNan(a) then a := FXMin;   // a log axis: the band starts at or below zero
    a := Max(a, FXMin);
    b := Min(b, FXMax);
    if b <= a then Continue;
    Clr := ColorToRGB(FXBands[i].Color);
    glColor4ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF, 40);
    glBegin(GL_QUADS);
      glVertex2d(a, FYMin); glVertex2d(b, FYMin);
      glVertex2d(b, FYMax); glVertex2d(a, FYMax);
    glEnd;
  end;
end;

// Pass 2 (pixel space): the solid bar along the top of the plot, outlined,
// with the caption centred in it when it fits. Returns the bar height
// (0 with no bands), which the legend moves down by.
function TVMPlot2D.DrawXBandBars(PlotLeft, PlotBottom, PlotW, PlotH: Integer): Integer;
var
  i: Integer;
  a, b, pa, pb, BarTop: Double;
  Clr: TColor;
begin
  result := 0;
  if Length(FXBands) = 0 then Exit;
  for i := 0 to High(FXBandTex) do
    result := Max(result, FXBandTex[i].H + 2);
  if result = 0 then result := 16;
  BarTop := PlotBottom + PlotH;
  for i := 0 to High(FXBands) do begin
    a := MapX(FXBands[i].X0);
    b := MapX(FXBands[i].X1);
    if IsNan(b) then Continue;
    if IsNan(a) then a := FXMin;   // a log axis: the band starts at or below zero
    a := Max(a, FXMin);
    b := Min(b, FXMax);
    if b <= a then Continue;
    pa := PlotLeft + (a - FXMin) / (FXMax - FXMin) * PlotW;
    pb := PlotLeft + (b - FXMin) / (FXMax - FXMin) * PlotW;
    Clr := ColorToRGB(FXBands[i].Color);
    glDisable(GL_TEXTURE_2D);
    glColor4ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF, 220);
    glBegin(GL_QUADS);
      glVertex2d(pa, BarTop - result); glVertex2d(pb, BarTop - result);
      glVertex2d(pb, BarTop); glVertex2d(pa, BarTop);
    glEnd;
    glColor3f(0.35, 0.35, 0.35);
    glLineWidth(1.0);
    glBegin(GL_LINE_LOOP);
      glVertex2d(pa, BarTop - result); glVertex2d(pb, BarTop - result);
      glVertex2d(pb, BarTop); glVertex2d(pa, BarTop);
    glEnd;
    if (i <= High(FXBandTex)) and FXBandTex[i].Built and (FXBandTex[i].W + 4 <= pb - pa) then begin
      glEnable(GL_TEXTURE_2D);
      glColor4f(1, 1, 1, 1);
      DrawTextTexture(FXBandTex[i], (pa + pb) / 2, BarTop - result / 2, 0, 0.5, 0.5);
      glDisable(GL_TEXTURE_2D);
    end;
  end;
end;

procedure TVMPlot2D.ClearXTickLabels;
begin
  if not FUseXTickLabels then Exit;
  FUseXTickLabels := False;
  SetLength(FXTickLabelPos, 0);
  SetLength(FXTickLabels, 0);
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

// Half the drawn width of each bar of series iser, in data units: half of
// BarWidth times the smallest spacing between any two of its X values
// (1 if it has fewer than two distinct X). Pairwise for modest series so
// unsorted X works; consecutive differences beyond that.
function TVMPlot2D.BarHalfWidth(iser: Integer): Double;
var
  i, j, n: Integer;
  d, dmin: Double;
begin
  n := Length(FXData[iser]);
  dmin := 0;
  if n <= 2000 then begin
    for i := 0 to n - 2 do
      for j := i + 1 to n - 1 do begin
        d := Abs(FXData[iser][j] - FXData[iser][i]);
        if (d > 0) and ((dmin = 0) or (d < dmin)) then dmin := d;
      end;
  end else
    for i := 1 to n - 1 do begin
      d := Abs(FXData[iser][i] - FXData[iser][i - 1]);
      if (d > 0) and ((dmin = 0) or (d < dmin)) then dmin := d;
    end;
  if dmin = 0 then dmin := 1;
  result := 0.5 * FSeriesStyles[iser].BarWidth * dmin;
end;

procedure TVMPlot2D.SetWhiskerData(Index: Integer; const X, Lo, BoxLo, BoxHi, Hi: TVMobj);

  function VecLen(const V: TVMobj): Integer;
  begin
    result := V.Rows * V.Cols;
  end;

  function VecAt(const V: TVMobj; idx: Integer): Double;
  begin
    if V.Rows = 1 then result := V[0, idx] else result := V[idx, 0];
  end;

var
  N, i: Integer;
  OldXTicks, OldYTicks: TVMPlotDoubleArray;
begin
  assert((Index >= 0) and (Index < VMPlotMaxSeries),
    s + 'SetWhiskerData : Index out of range');
  N := VecLen(X);
  assert((VecLen(Lo) = N) and (VecLen(BoxLo) = N) and (VecLen(BoxHi) = N) and (VecLen(Hi) = N),
    s + 'SetWhiskerData : X, Lo, BoxLo, BoxHi and Hi must be the same length');
  EnsureUserDataStarted;
  SetLength(FXData[Index], N);
  SetLength(FYData[Index], N);
  SetLength(FWLo[Index], N);
  SetLength(FWBoxLo[Index], N);
  SetLength(FWBoxHi[Index], N);
  SetLength(FWHi[Index], N);
  for i := 0 to N - 1 do begin
    FXData[Index][i] := VecAt(X, i);
    FWLo[Index][i] := VecAt(Lo, i);
    FWBoxLo[Index][i] := VecAt(BoxLo, i);
    FWBoxHi[Index][i] := VecAt(BoxHi, i);
    FWHi[Index][i] := VecAt(Hi, i);
    FYData[Index][i] := 0.5 * (FWBoxLo[Index][i] + FWBoxHi[Index][i]);
  end;
  if Index + 1 > FSeriesCount then FSeriesCount := Index + 1;
  // via the field, not the property: the property's Changed() would refit
  // the bounds through TVMPlotSeriesStyles.Update before the data is set
  FSeriesStyles[Index].FPlotType := pstWhisker;

  OldXTicks := FXTicks;
  OldYTicks := FYTicks;
  RecomputeBounds;
  FHasData := True;
  if TicksChanged(OldXTicks, FXTicks) or TicksChanged(OldYTicks, FYTicks) then
    InvalidateTextures;
  InvalidateTextures;   // the legend may have gained an entry
  Invalidate;
end;

function TVMPlot2D.HasWhiskerData(iser: Integer): Boolean;
begin
  result := (FSeriesStyles[iser].PlotType = pstWhisker) and (Length(FXData[iser]) > 0)
    and (Length(FWLo[iser]) = Length(FXData[iser]));
end;

// Every whisker series, in pass 1's data space after the bars and before
// any line series: per point a box from BoxLo to BoxHi in LineColor with a
// black outline, then black whiskers from the box out to Lo and Hi with
// caps half the box width.
procedure TVMPlot2D.DrawWhiskers;
var
  iser, i: Integer;
  hw, x: Double;
  Clr: TColor;
begin
  glDisable(GL_LINE_STIPPLE);
  for iser := 0 to FSeriesCount - 1 do begin
    if not HasWhiskerData(iser) or not FSeriesStyles[iser].Visible then Continue;
    hw := BarHalfWidth(iser);
    Clr := ColorToRGB(FSeriesStyles[iser].LineColor);
    glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
    glBegin(GL_QUADS);
      for i := 0 to High(FXData[iser]) do begin
        x := FXData[iser][i];
        glVertex2d(x - hw, FWBoxLo[iser][i]); glVertex2d(x + hw, FWBoxLo[iser][i]);
        glVertex2d(x + hw, FWBoxHi[iser][i]); glVertex2d(x - hw, FWBoxHi[iser][i]);
      end;
    glEnd;
    glColor3ub(0, 0, 0);
    glLineWidth(1.5);
    glBegin(GL_LINES);
      for i := 0 to High(FXData[iser]) do begin
        x := FXData[iser][i];
        glVertex2d(x, FWBoxHi[iser][i]); glVertex2d(x, FWHi[iser][i]);
        glVertex2d(x, FWBoxLo[iser][i]); glVertex2d(x, FWLo[iser][i]);
        glVertex2d(x - hw / 2, FWHi[iser][i]); glVertex2d(x + hw / 2, FWHi[iser][i]);
        glVertex2d(x - hw / 2, FWLo[iser][i]); glVertex2d(x + hw / 2, FWLo[iser][i]);
      end;
    glEnd;
    glLineWidth(1.0);
    for i := 0 to High(FXData[iser]) do begin
      x := FXData[iser][i];
      glBegin(GL_LINE_LOOP);
        glVertex2d(x - hw, FWBoxLo[iser][i]); glVertex2d(x + hw, FWBoxLo[iser][i]);
        glVertex2d(x + hw, FWBoxHi[iser][i]); glVertex2d(x - hw, FWBoxHi[iser][i]);
      glEnd;
    end;
  end;
end;

// Every bar series' bars, in pass 1's data space, before any line series
// (so lines and markers sit on top): a filled quad per point from y = 0
// to the value in the series' LineColor, then a thin black outline.
procedure TVMPlot2D.DrawBars;
var
  iser, i: Integer;
  hw, x0, x1, y0, y1: Double;
  Clr: TColor;
begin
  glDisable(GL_LINE_STIPPLE);
  for iser := 0 to FSeriesCount - 1 do begin
    if (FSeriesStyles[iser].PlotType <> pstBar) or not FSeriesStyles[iser].Visible then Continue;
    hw := BarHalfWidth(iser);
    glBegin(GL_QUADS);
      for i := 0 to High(FXData[iser]) do begin
        if IsNan(FYData[iser][i]) then Continue;
        // SetBarColors' colour for this bar, or the series'
        if i <= High(FBarColors[iser]) then Clr := ColorToRGB(FBarColors[iser][i])
        else Clr := ColorToRGB(FSeriesStyles[iser].LineColor);
        glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
        BarRect(iser, i, hw, x0, x1, y0, y1);
        glVertex2d(x0, y0); glVertex2d(x1, y0);
        glVertex2d(x1, y1); glVertex2d(x0, y1);
      end;
    glEnd;
    glColor3ub(0, 0, 0);
    glLineWidth(1.0);
    for i := 0 to High(FXData[iser]) do begin
      if IsNan(FYData[iser][i]) then Continue;
      BarRect(iser, i, hw, x0, x1, y0, y1);
      if y1 = y0 then Continue;    // an empty bar has no outline either
      glBegin(GL_LINE_LOOP);
        glVertex2d(x0, y0); glVertex2d(x1, y0);
        glVertex2d(x1, y1); glVertex2d(x0, y1);
      glEnd;
    end;
  end;
end;

// Marks cached title/tick GL textures for rebuild on the next paint -
// called whenever the title strings or the tick set (i.e. the data) change.
// Does not touch FTexturesBuilt's sibling per-texture GL resources itself;
// the paint handler frees the old ones via FreeAllTextures before
// rebuilding, since that needs a current GL context.
procedure TVMPlot2D.InvalidateTextures;
begin
  FTexturesBuilt := False;
end;

procedure TVMPlot2D.FreeTextTexture(var Tex: TVMPlotTextTexture);
begin
  if Tex.Built then begin
    glDeleteTextures(1, @Tex.TexID);
    Tex.Built := False;
  end;
end;

procedure TVMPlot2D.FreeAllTextures;
var
  i: Integer;
begin
  FreeTextTexture(FTitleTex);
  FreeTextTexture(FXAxisTitleTex);
  FreeTextTexture(FYAxisTitleTex);
  FreeTextTexture(FY2AxisTitleTex);
  for i := 0 to High(FY2TickTex) do FreeTextTexture(FY2TickTex[i]);
  for i := 0 to High(FXTickTex) do FreeTextTexture(FXTickTex[i]);
  for i := 0 to High(FYTickTex) do FreeTextTexture(FYTickTex[i]);
  for i := 0 to High(FLegendTex) do FreeTextTexture(FLegendTex[i]);
  for i := 0 to High(FXBandTex) do FreeTextTexture(FXBandTex[i]);
  for i := 0 to High(FXMarkerTex) do FreeTextTexture(FXMarkerTex[i]);
  for i := 0 to High(FRefTex) do FreeTextTexture(FRefTex[i]);
  for i := 0 to High(FLabelTex) do FreeTextTexture(FLabelTex[i]);
  for i := 0 to High(FCursorTex) do FreeTextTexture(FCursorTex[i]);
  SetLength(FCursorTex, 0);
  FCursorKey := '';
end;

// Recomputes the combined bounding box (every series' X and Y alike) -
// with a margin - so the orthographic projection auto-fits whatever's
// currently plotted, and precomputes "nice" tick values over that
// (padded) range. Shared by SetData and PlotXY - the only difference
// between them is how FXData/FYData/FSeriesCount got populated before
// this runs; from here on both are the same "replot everything" work.
// Scans every point of every series from scratch each call, which is
// fine for SetData (already O(total points) just to build FXData/FYData)
// and for interactive/streaming PlotXY use at a reasonable point rate,
// but isn't optimised for very high-frequency appends against an
// already-large series (each call is itself O(total points so far)).
procedure TVMPlot2D.RecomputeBounds;
const
  MarginFrac = 0.08;
  BarXMarginFrac = 0.02;   // bars already carry half a bar of space at each end
var
  i, iser: Integer;
  XMargin, YMargin, hw, xv, yv, bx0, bx1, by0, by1, sx, sy, c, half: Double;
  HasX, HasY1, HasY2, HasBars, HasRealBars, OnY2: Boolean;
  OldXTicks, OldYTicks, OldY2Ticks: TVMPlotDoubleArray;

  procedure AddX(v: Double);
  begin
    if IsNan(v) or IsInfinite(v) then Exit;
    if not HasX then begin FXMin := v; FXMax := v; HasX := True; end
    else begin
      if v < FXMin then FXMin := v;
      if v > FXMax then FXMax := v;
    end;
  end;

  procedure AddY1(v: Double);
  begin
    if IsNan(v) or IsInfinite(v) then Exit;
    if not HasY1 then begin FYMin := v; FYMax := v; HasY1 := True; end
    else begin
      if v < FYMin then FYMin := v;
      if v > FYMax then FYMax := v;
    end;
  end;

  procedure AddY2(v: Double);
  begin
    if IsNan(v) or IsInfinite(v) then Exit;
    if not HasY2 then begin FY2Min := v; FY2Max := v; HasY2 := True; end
    else begin
      if v < FY2Min then FY2Min := v;
      if v > FY2Max then FY2Max := v;
    end;
  end;

begin
  // between BeginUpdate and EndUpdate the fit waits
  if FUpdateCount > 0 then begin
    FBoundsDirty := True;
    Exit;
  end;
  HasX := False; HasY1 := False; HasY2 := False;
  // line series (bars and whiskers are fitted by their rectangles below);
  // a point with a NaN, or with a value a log axis cannot show, is left out
  for iser := 0 to FSeriesCount - 1 do begin
    if (FSeriesStyles[iser].PlotType in [pstBar, pstWhisker]) or
       not FSeriesStyles[iser].Visible then Continue;
    OnY2 := SeriesOnY2(iser);
    for i := 0 to High(FXData[iser]) do begin
      xv := MapX(FXData[iser][i]);
      yv := MapY(FYData[iser][i], OnY2);
      if IsNan(xv) or IsNan(yv) then Continue;
      AddX(xv);
      if OnY2 then AddY2(yv) else AddY1(yv);
    end;
  end;
  // PlotPressure symbols are data too (on Y1)
  for i := 0 to High(FPressures) do begin
    AddX(MapX(FPressures[i].X));
    AddY1(MapY(FPressures[i].Y, False));
  end;
  // reference lines are there to be seen: Y markers and segments count
  for i := 0 to High(FRefLines) do begin
    OnY2 := FRefLines[i].Axis = pyaY2;
    if FRefLines[i].Kind = prkSeg then begin
      AddX(MapX(FRefLines[i].XA));
      AddX(MapX(FRefLines[i].XB));
      yv := MapY(FRefLines[i].YB, OnY2);
      if OnY2 then AddY2(yv) else AddY1(yv);
    end;
    yv := MapY(FRefLines[i].YA, OnY2);
    if OnY2 then AddY2(yv) else AddY1(yv);
  end;
  if FIncX then begin AddX(MapX(FIncXMin)); AddX(MapX(FIncXMax)); end;
  if FIncY1 then begin AddY1(MapY(FIncY1Min, False)); AddY1(MapY(FIncY1Max, False)); end;

  // Bar series reach half a bar beyond their outermost X, and always down
  // (or up) to y = 0 - see the BAR SERIES header note. Stacked bars reach
  // their running total.
  HasBars := False;
  HasRealBars := False;
  for iser := 0 to FSeriesCount - 1 do begin
    if (FSeriesStyles[iser].PlotType <> pstBar) or (Length(FXData[iser]) = 0) or
       not FSeriesStyles[iser].Visible then Continue;
    HasBars := True;
    HasRealBars := True;
    hw := BarHalfWidth(iser);
    for i := 0 to High(FXData[iser]) do begin
      if IsNan(FYData[iser][i]) then Continue;
      BarRect(iser, i, hw, bx0, bx1, by0, by1);
      AddX(bx0); AddX(bx1);
      AddY1(by0); AddY1(by1);
    end;
    AddY1(0);
  end;
  // Whisker series: half a box beyond the outermost X, and the whisker ends.
  for iser := 0 to FSeriesCount - 1 do begin
    if not HasWhiskerData(iser) or not FSeriesStyles[iser].Visible then Continue;
    HasBars := True;   // category-style X: the same small X margin as bars
    hw := BarHalfWidth(iser);
    for i := 0 to High(FXData[iser]) do begin
      AddX(FXData[iser][i] - hw);
      AddX(FXData[iser][i] + hw);
      AddY1(FWLo[iser][i]);
      AddY1(FWHi[iser][i]);
    end;
  end;
  // every series still empty - nothing to fit, unless X and Y1 are both
  // fixed, when the empty axes are drawn (see the POLYGRAPH FEATURES note)
  if not HasX and not (FXFixed and FY1Fixed) then Exit;
  if not HasX then begin FXMin := 0; FXMax := 1; end;
  if not HasY1 then begin FYMin := 0; FYMax := 1; end;   // only Y2 series so far
  if not HasY2 then begin FY2Min := 0; FY2Max := 1; end;

  if HasBars then XMargin := (FXMax - FXMin) * BarXMarginFrac
  else XMargin := (FXMax - FXMin) * MarginFrac;
  YMargin := (FYMax - FYMin) * MarginFrac;
  if XMargin = 0 then XMargin := 1;   // guard a constant-X vector
  if YMargin = 0 then YMargin := 1;   // guard a constant-Y vector
  FXMin := FXMin - XMargin; FXMax := FXMax + XMargin;
  // all-non-negative bars stand on the axis itself, with no margin below
  if not (HasRealBars and (FYMin >= 0)) then FYMin := FYMin - YMargin;
  FYMax := FYMax + YMargin;
  if FYHeadroom > 0 then FYMax := FYMax + FYHeadroom * (FYMax - FYMin);
  YMargin := (FY2Max - FY2Min) * MarginFrac;
  if YMargin = 0 then YMargin := 1;
  FY2Min := FY2Min - YMargin; FY2Max := FY2Max + YMargin;

  // a fixed axis (SetXAxis and friends) replaces the fit outright
  if FXFixed then begin
    xv := MapX(FFixXMin); yv := MapX(FFixXMax);
    if not (IsNan(xv) or IsNan(yv)) then begin FXMin := xv; FXMax := yv; end;
  end;
  if FY1Fixed then begin
    xv := MapY(FFixY1Min, False); yv := MapY(FFixY1Max, False);
    if not (IsNan(xv) or IsNan(yv)) then begin FYMin := xv; FYMax := yv; end;
  end;
  if FY2Fixed then begin FY2Min := FFixY2Min; FY2Max := FFixY2Max; end;

  // EqualAspect: the same data units per pixel on X and Y1, by widening
  // whichever axis has the finer scale about its centre. Needs the plot
  // rectangle, so it takes effect from the first paint.
  if FEqualAspect and (FPlotPixW > 0) and (FPlotPixH > 0) and
     not (FXLog or FY1Log) then begin
    sx := (FXMax - FXMin) / FPlotPixW;
    sy := (FYMax - FYMin) / FPlotPixH;
    if sx > sy then begin
      c := 0.5 * (FYMin + FYMax); half := 0.5 * sx * FPlotPixH;
      FYMin := c - half; FYMax := c + half;
    end else begin
      c := 0.5 * (FXMin + FXMax); half := 0.5 * sy * FPlotPixW;
      FXMin := c - half; FXMax := c + half;
    end;
  end;

  OldXTicks := FXTicks; OldYTicks := FYTicks; OldY2Ticks := FY2Ticks;
  if FUseXTickLabels then FXTicks := Copy(FXTickLabelPos, 0, Length(FXTickLabelPos))
  else if FXLog then FXTicks := LogTicks(FXMin, FXMax)
  else if FXFixed and (FFixXInterval > 0) then
    FXTicks := IntervalTicks(FXMin, FXMax, FFixXInterval)
  else if FXAxisFormat in [pxfHMS, pxfMS] then FXTicks := ComputeTimeTicks(FXMin, FXMax, 8, 1)
  else if FXAxisFormat = pxfHM then FXTicks := ComputeTimeTicks(FXMin, FXMax, 8, 60)
  else FXTicks := ComputeTicks(FXMin, FXMax, 8);
  if FY1Log then FYTicks := LogTicks(FYMin, FYMax)
  else if FY1Fixed and (FFixY1Interval > 0) then
    FYTicks := IntervalTicks(FYMin, FYMax, FFixY1Interval)
  else FYTicks := ComputeTicks(FYMin, FYMax, 6);
  if FY2Fixed and (FFixY2Interval > 0) then
    FY2Ticks := IntervalTicks(FY2Min, FY2Max, FFixY2Interval)
  else FY2Ticks := ComputeTicks(FY2Min, FY2Max, 6);
  // the callers compare X and Y1 ticks themselves; Y2's are checked here
  // (and the other two again, for the calls that don't)
  if TicksChanged(OldXTicks, FXTicks) or TicksChanged(OldYTicks, FYTicks) or
     TicksChanged(OldY2Ticks, FY2Ticks) then InvalidateTextures;
  if FXFixed and FY1Fixed then FHasData := True;   // empty fixed axes are drawn
end;

// Clears every series (both SetData's and PlotXY's storage - the two
// share the same FXData/FYData, there's no separate pool per method) the
// first time either a real SetData or a real PlotXY call happens - i.e.
// while FUserDataStarted is still False, meaning only the constructor's
// own default-demo SetData call has ever run (see the constructor's own
// comment: it explicitly resets FUserDataStarted to False again right
// after that call, precisely so this trigger still fires for the first
// real caller). Called from the very top of both SetData and PlotXY, so
// whichever of the two a caller reaches for first, the constructor's
// placeholder data is discarded in one shot rather than partially - a
// SetData call for just series 0, say, would otherwise leave series 1's
// old placeholder data (or a previous real caller's data - see below)
// sitting there untouched, since SetData only ever touches the series
// indices it's actually given. Without this shared trigger, a caller
// mixing SetData (for some series) with PlotXY (for others) - the
// combination the whole point of PlotXY was to support (see the header
// comment) - would see PlotXY silently append its points onto the tail
// of whatever stale data (constructor placeholder or otherwise) already
// occupied that series index, instead of starting it from scratch.
procedure TVMPlot2D.EnsureUserDataStarted;
begin
  if FUserDataStarted then Exit;
  ClearSeries;
  FUserDataStarted := True;
end;

// Public: empties every series and resets the count, so the next SetData
// starts from nothing. The need surfaced in demos/JetVent, whose Replot
// passes a different number of series depending on the option chosen:
// going from two series to one left slot 1's old flow line on screen,
// because SetData's high-water-mark FSeriesCount (see its comment) is the
// right behaviour for mixing SetData with PlotXY but the wrong one for a
// wholesale re-plot. Also what EnsureUserDataStarted's first-call clear
// of the constructor's placeholder data now calls.
procedure TVMPlot2D.ClearSeries;
var
  iser: Integer;
begin
  for iser := 0 to VMPlotMaxSeries - 1 do begin
    SetLength(FXData[iser], 0);
    SetLength(FYData[iser], 0);
    SetLength(FWLo[iser], 0); SetLength(FWBoxLo[iser], 0);
    SetLength(FWBoxHi[iser], 0); SetLength(FWHi[iser], 0);
  end;
  FSeriesCount := 0;
  FHasData := False;
  FLinesAllocated := 0;   // NewLine starts again from series 0
  FSweepShift := 0;
  Invalidate;
end;

// Extracts X and up to VMPlotMaxSeries Y TVMobj vectors into plain Double
// arrays for the paint handler. Each of X/YSeries[i] may be either row
// (1,N) or column (N,1) shaped, per newVM's usual vector convention. X is
// shared across every series in this call (SetData's own contract - see
// PlotXY for the per-series-X alternative), so it's simply copied into
// each series' own FXData[iser] slot; internally, a series' X and Y
// values always live side by side, whichever of SetData/PlotXY put them
// there. FSeriesCount only ever grows here (never shrinks to
// Length(YSeries) if that's fewer than before) - the same "high water
// mark" convention PlotXY's own FSeriesCount update already uses -
// specifically so a SetData call that only touches, say, series 0 can't
// un-render a higher-numbered series PlotXY separately populated.
procedure TVMPlot2D.SetData(const X: TVMobj; const YSeries: array of TVMobj);

  function VecLen(const V: TVMobj): Integer;
  begin
    result := V.Rows * V.Cols;
  end;

  function VecAt(const V: TVMobj; idx: Integer): Double;
  begin
    if V.Rows = 1 then result := V[0, idx] else result := V[idx, 0];
  end;

var
  N, i, iser: Integer;
  XVals: TVMPlotSeriesData;
  // See TVMPlot3D.SetData's identical snapshot/compare (uVMPlot3D.pas) -
  // same rationale, mirrored here.
  OldXTicks, OldYTicks: TVMPlotDoubleArray;
begin
  assert((Length(YSeries) >= 1) and (Length(YSeries) <= VMPlotMaxSeries),
    s + 'SetData : between 1 and ' + IntToStr(VMPlotMaxSeries) + ' Y series required');
  EnsureUserDataStarted;
  N := VecLen(X);
  SetLength(XVals, N);
  for i := 0 to N - 1 do XVals[i] := VecAt(X, i);

  if Length(YSeries) > FSeriesCount then FSeriesCount := Length(YSeries);
  for iser := 0 to Length(YSeries) - 1 do begin
    assert(VecLen(YSeries[iser]) = N,
      s + 'SetData : every Y series must be the same length as X');
    FXData[iser] := Copy(XVals, 0, N);
    SetLength(FWLo[iser], 0); SetLength(FWBoxLo[iser], 0);    // no longer a whisker series' data
    SetLength(FWBoxHi[iser], 0); SetLength(FWHi[iser], 0);
    SetLength(FYData[iser], N);
    for i := 0 to N - 1 do FYData[iser][i] := VecAt(YSeries[iser], i);
  end;

  OldXTicks := FXTicks;
  OldYTicks := FYTicks;
  RecomputeBounds;

  FHasData := True;
  if TicksChanged(OldXTicks, FXTicks) or TicksChanged(OldYTicks, FYTicks) then
    InvalidateTextures;
  Invalidate;
end;

// Appends one (X,Y) point to PlotLine's own data - the incremental,
// point-at-a-time counterpart to SetData's all-at-once TVMobj vectors,
// e.g. for building a series up over time (streaming/interactive data)
// rather than from a pre-built vector. Unlike SetData, PlotLine's X isn't
// shared with any other series - each series has always stored its own
// FXData[iser] internally (see SetData above), so appending to just one
// series here needs no special-casing. If PlotLine is beyond the current
// FSeriesCount, this extends FSeriesCount to include it; any series in
// between that has never been touched by SetData/PlotXY simply renders
// as empty (no line, no markers) until it gets its own first call - the
// same "just works" behaviour RecomputeBounds/Paint/DrawMarkers already
// have for a zero-length series. Freely mixable with SetData (including
// on a different PlotLine than SetData's own series - see
// EnsureUserDataStarted for how the two share one "first real call"
// trigger) or with itself on the same PlotLine: a call here always
// appends to whatever's already there, regardless of which method put it
// there, except - via EnsureUserDataStarted - the very first real call
// this component has ever received.
procedure TVMPlot2D.SetSeriesData(Index: Integer; const X, Y: TVMobj);
var
  n, i: Integer;
  OldXTicks, OldYTicks: TVMPlotDoubleArray;
  XP, YP: PDouble;
begin
  assert((Index >= 0) and (Index < VMPlotMaxSeries),
    s + 'SetSeriesData : Index out of range');
  assert(((X.Rows = 1) or (X.Cols = 1)) and ((Y.Rows = 1) or (Y.Cols = 1)),
    s + 'SetSeriesData : X and Y must be vectors');
  n := X.Rows * X.Cols;
  assert(Y.Rows * Y.Cols = n, s + 'SetSeriesData : X and Y must be the same length');
  EnsureUserDataStarted;
  XP := X.DataPtr;
  YP := Y.DataPtr;
  SetLength(FXData[Index], n);
  SetLength(FYData[Index], n);
  for i := 0 to n - 1 do begin
    FXData[Index][i] := XP[i];
    FYData[Index][i] := YP[i];
  end;
  SetLength(FWLo[Index], 0); SetLength(FWBoxLo[Index], 0);
  SetLength(FWBoxHi[Index], 0); SetLength(FWHi[Index], 0);
  if Index + 1 > FSeriesCount then FSeriesCount := Index + 1;

  OldXTicks := FXTicks;
  OldYTicks := FYTicks;
  RecomputeBounds;

  FHasData := True;
  if TicksChanged(OldXTicks, FXTicks) or TicksChanged(OldYTicks, FYTicks) then
    InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.PlotXY(X, Y: Double; PlotLine: Integer);
var
  n: Integer;
  // See TVMPlot3D.SetData's identical snapshot/compare (uVMPlot3D.pas) -
  // matters even more here than for SetData: PlotXY is meant for
  // high-frequency streaming/interactive callers, exactly the case where
  // rebuilding every text texture on every single point would hurt most.
  OldXTicks, OldYTicks: TVMPlotDoubleArray;
begin
  assert((PlotLine >= 0) and (PlotLine < VMPlotMaxSeries),
    s + 'PlotXY : PlotLine out of range');
  EnsureUserDataStarted;

  n := Length(FXData[PlotLine]) + 1;
  SetLength(FXData[PlotLine], n);
  SetLength(FYData[PlotLine], n);
  FXData[PlotLine][n - 1] := X;
  FYData[PlotLine][n - 1] := Y;

  if PlotLine + 1 > FSeriesCount then FSeriesCount := PlotLine + 1;
  // a point at the end of a fixed X axis scrolls it (XScrollMode)
  if FXFixed and (FXScrollMode <> psmNone) then HandleScroll(X);

  OldXTicks := FXTicks;
  OldYTicks := FYTicks;
  RecomputeBounds;

  FHasData := True;
  if TicksChanged(OldXTicks, FXTicks) or TicksChanged(OldYTicks, FYTicks) then
    InvalidateTextures;
  Invalidate;
end;

// Border rectangle at the data bounds, plus X/Y=0 gridlines where those
// fall inside the plotted range. Ported unchanged from uplot2dmain.pas.
procedure TVMPlot2D.DrawAxes;
begin
  glColor3f(0.75, 0.75, 0.75);
  glBegin(GL_LINE_LOOP);
    glVertex2d(FXMin, FYMin);
    glVertex2d(FXMax, FYMin);
    glVertex2d(FXMax, FYMax);
    glVertex2d(FXMin, FYMax);
  glEnd;

  // a zero line that is carrying an axis (ZeroXAxis/ZeroY1Axis) is drawn
  // dark, as the axis it is; otherwise the usual grey gridline
  if (FYMin < 0) and (FYMax > 0) and not FY1Log then begin
    if FZeroXAxis then glColor3f(0.2, 0.2, 0.2) else glColor3f(0.55, 0.55, 0.55);
    glBegin(GL_LINES);
      glVertex2d(FXMin, 0); glVertex2d(FXMax, 0);
    glEnd;
  end;
  // not on a category axis (SetXTickLabels), where x = 0 is just the
  // first category and the line would cut through its bar
  if (FXMin < 0) and (FXMax > 0) and not FUseXTickLabels and not FXLog then begin
    if FZeroY1Axis then glColor3f(0.2, 0.2, 0.2) else glColor3f(0.55, 0.55, 0.55);
    glBegin(GL_LINES);
      glVertex2d(0, FYMin); glVertex2d(0, FYMax);
    glEnd;
  end;
end;

// Sets the current GL colour/width/stipple pattern for one series, per its
// TVMPlotSeriesStyle. Dash/dot are drawn via the fixed-function GL_LINE_
// STIPPLE mechanism (no equivalent exists for GL_LINE_STRIP any other way
// in OpenGL 1.x); solid disables stippling outright rather than using an
// all-ones pattern, since a stipple factor still subtly affects
// anti-aliased line rendering on some drivers.
//
// GL_LINE_SMOOTH + GL_LINE_STIPPLE together silently draw nothing at all on
// this codebase's tested Apple Silicon/macOS OpenGL implementation (legacy
// compatibility-profile GL) - confirmed by A/B testing: a dashed/dotted
// GL_LINE_STRIP renders correctly with GL_LINE_SMOOTH disabled and not at
// all with it enabled, while a solid (unstippled) strip is unaffected
// either way. Root cause not pinned down further than "this driver doesn't
// support the combination" - Paint enables GL_LINE_SMOOTH for the whole
// data-space pass (for solid lines' antialiasing), so a stippled series
// must locally disable it here, right alongside enabling the stipple
// itself, rather than leaving Paint's blanket setting in effect. The
// tradeoff (dash/dot lines render aliased/jagged, solid ones stay
// antialiased) is strictly better than a dash/dot series not rendering at
// all - see git history for the two real demos (Graphs/Plot2D,
// demos/Chebyshev/NormalIntegration) whose second, dashed series silently
// failed to draw before this fix.
procedure TVMPlot2D.ApplyLineStyle(const Style: TVMPlotSeriesStyle);
var
  Clr: TColor;
begin
  Clr := ColorToRGB(Style.LineColor);
  glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
  glLineWidth(Style.LineWidth);
  case Style.LineStyle of
    plsSolid: begin
      glDisable(GL_LINE_STIPPLE);
      glEnable(GL_LINE_SMOOTH);
    end;
    plsDash: begin
      glDisable(GL_LINE_SMOOTH);
      glEnable(GL_LINE_STIPPLE);
      // 16 px on, 16 px off: short enough that a legend swatch (SwatchW,
      // 40 px) shows dash-gap-dash - at the original factor 3 (24 on,
      // 24 off) a 26 px swatch never reached a gap and looked solid
      glLineStipple(2, $00FF);
    end;
    plsDot: begin
      glDisable(GL_LINE_SMOOTH);
      glEnable(GL_LINE_STIPPLE);
      glLineStipple(2, $1111);
    end;
    plsNone: ;  //caller skips the line strip entirely - see Paint/DrawLegend
  end;
end;

// Draws one marker glyph centered at (PX,PY) in the current (pixel-space)
// coordinate system - called once per data vertex from DrawMarkers below,
// and once per row from DrawLegend for the legend's marker glyphs, so PX/
// PY/MarkerSize are all already in pixels regardless of caller. Filled
// with FillColor (a series' LineColor - markers don't get a separate fill
// colour of their own), outlined in a fixed thin black line - "filled
// according to linecolor with a black boundary" is the whole visual
// contract, so neither colour is a per-marker property. Fill and outline
// are two separate glBegin/glEnd passes (GL_POLYGON/GL_TRIANGLE_FAN for
// the fill, GL_LINE_LOOP for the outline) rather than one, since a single
// filled primitive can't also carry a differently-coloured edge in
// OpenGL 1.x fixed-function rendering.
procedure TVMPlot2D.DrawMarker(PX, PY: Double; Shape: TVMPlotMarkerShape;
  MarkerSize: Single; FillColor: TColor);
const
  CircleSegments = 16;
var
  h: Double;
  i: Integer;
  ang: Double;
  Clr: TColor;
begin
  if Shape = pmsNone then Exit;
  h := MarkerSize / 2;
  Clr := ColorToRGB(FillColor);

  glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
  case Shape of
    pmsSquare: begin
      glBegin(GL_QUADS);
        glVertex2d(PX - h, PY - h);
        glVertex2d(PX + h, PY - h);
        glVertex2d(PX + h, PY + h);
        glVertex2d(PX - h, PY + h);
      glEnd;
    end;
    pmsDiamond: begin
      glBegin(GL_QUADS);
        glVertex2d(PX, PY - h);
        glVertex2d(PX + h, PY);
        glVertex2d(PX, PY + h);
        glVertex2d(PX - h, PY);
      glEnd;
    end;
    pmsCircle: begin
      glBegin(GL_TRIANGLE_FAN);
        glVertex2d(PX, PY);
        for i := 0 to CircleSegments do begin
          ang := 2 * Pi * i / CircleSegments;
          glVertex2d(PX + h * Cos(ang), PY + h * Sin(ang));
        end;
      glEnd;
    end;
  end;

  glColor3ub(0, 0, 0);
  glLineWidth(1.0);
  case Shape of
    pmsSquare: begin
      glBegin(GL_LINE_LOOP);
        glVertex2d(PX - h, PY - h);
        glVertex2d(PX + h, PY - h);
        glVertex2d(PX + h, PY + h);
        glVertex2d(PX - h, PY + h);
      glEnd;
    end;
    pmsDiamond: begin
      glBegin(GL_LINE_LOOP);
        glVertex2d(PX, PY - h);
        glVertex2d(PX + h, PY);
        glVertex2d(PX, PY + h);
        glVertex2d(PX - h, PY);
      glEnd;
    end;
    pmsCircle: begin
      glBegin(GL_LINE_LOOP);
        for i := 0 to CircleSegments - 1 do begin
          ang := 2 * Pi * i / CircleSegments;
          glVertex2d(PX + h * Cos(ang), PY + h * Sin(ang));
        end;
      glEnd;
    end;
  end;
end;

// Draws every series' markers (those with MarkerShape <> pmsNone), once
// per data vertex. Runs in pass 2 (pixel space, see Paint) rather than
// pass 1's data-space glOrtho, precisely so MarkerSize stays a constant
// pixel size regardless of the data-space zoom/aspect ratio - the same
// reason tick labels are pixel-space chrome rather than data-space text.
// PX/PY reuse the exact linear-map formula Paint's own tick-mark loop
// uses to go from a data value to a pixel position; unlike ticks, no
// FXMin/FXMax range check is needed here, since every data vertex is by
// construction within [FXMin,FXMax]x[FYMin,FYMax] (those bounds are
// computed FROM the data itself, padded outward - see SetData).
procedure TVMPlot2D.DrawMarkers(PlotLeft, PlotBottom, PlotW, PlotH: Integer);
var
  iser, i: Integer;
  PX, PY, YLo, YHi, xv, yv: Double;
  OnY2: Boolean;
begin
  for iser := 0 to FSeriesCount - 1 do begin
    if (FSeriesStyles[iser].MarkerShape = pmsNone) or not FSeriesStyles[iser].Visible or
       not (FSeriesStyles[iser].PlotType in [pstLine, pstStep]) then Continue;
    OnY2 := SeriesOnY2(iser);
    // against the series' own Y axis; a value beyond a fixed range sits
    // on the edge, as its line does (the caller's scissor box hides
    // points beyond a fixed X range)
    if SeriesOnY2(iser) then begin YLo := FY2Min; YHi := FY2Max; end
    else begin YLo := FYMin; YHi := FYMax; end;
    for i := 0 to High(FXData[iser]) do begin
      xv := MapX(FXData[iser][i]);
      yv := MapY(FYData[iser][i], OnY2);
      if IsNan(xv) or IsNan(yv) then Continue;       // a gap, or off a log axis
      if FClipData and ((yv < YLo) or (yv > YHi)) then Continue;
      PX := PlotLeft + (xv - FSweepShift - FXMin) / (FXMax - FXMin) * PlotW;
      PY := PlotBottom + (EnsureRange(yv, YLo, YHi) - YLo) / (YHi - YLo) * PlotH;
      DrawMarker(PX, PY, FSeriesStyles[iser].MarkerShape,
        FSeriesStyles[iser].MarkerSize, FSeriesStyles[iser].LineColor);
    end;
  end;
end;

// Renders S once via the LCL's font engine into a TBitmap, converts it to
// an RGBA buffer (black text, alpha = 255-luminance so the white
// background drops out under normal alpha blending), and uploads it as a
// GL texture. Ported unchanged from uplot2dmain.pas - see the TEXT
// RENDERING note there. Must run with a current GL context.
function TVMPlot2D.CreateTextTexture(const S: string; FontSize: Integer;
  Bold: Boolean; AColor: TColor = clBlack): TVMPlotTextTexture;
var
  Bmp: TBitmap;
  IntfImg: TLazIntfImage;
  x, y, W, H: Integer;
  c: TFPColor;
  lum: Byte;
  TexPixels: array of Byte;
  TC: TColor;
begin
  TC := ColorToRGB(AColor);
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
          TexPixels[(y * W + x) * 4 + 0] := TC and $FF;
          TexPixels[(y * W + x) * 4 + 1] := (TC shr 8) and $FF;
          TexPixels[(y * W + x) * 4 + 2] := (TC shr 16) and $FF;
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

// Builds every text texture the paint handler needs. Frees any previously
// built set first (FreeAllTextures) - unlike the original single-shot
// demo, Title/XAxisTitle/YAxisTitle and the data (hence tick labels) can
// change any number of times over this component's life.
procedure TVMPlot2D.BuildTextures;
var
  i: Integer;
begin
  FreeAllTextures;
  FTitleTex := CreateTextTexture(FTitle, 14, True);
  FXAxisTitleTex := CreateTextTexture(FXAxisTitle, 10, False);
  FYAxisTitleTex := CreateTextTexture(FYAxisTitle, 10, False);

  SetLength(FXTickTex, Length(FXTicks));
  for i := 0 to High(FXTicks) do
    if FUseXTickLabels and (i <= High(FXTickLabels)) then
      FXTickTex[i] := CreateTextTexture(FXTickLabels[i], 8, False)
    else
      FXTickTex[i] := CreateTextTexture(FormatXTick(FXTicks[i]), 8, False);

  SetLength(FYTickTex, Length(FYTicks));
  for i := 0 to High(FYTicks) do
    FYTickTex[i] := CreateTextTexture(FormatY1Tick(FYTicks[i]), 8, False);

  FY2AxisTitleTex := CreateTextTexture(FY2AxisTitle, 10, False);
  SetLength(FY2TickTex, Length(FY2Ticks));
  for i := 0 to High(FY2Ticks) do
    FY2TickTex[i] := CreateTextTexture(FormatTick(FY2Ticks[i]), 8, False);

  SetLength(FLegendTex, FSeriesCount);
  for i := 0 to FSeriesCount - 1 do
    if FSeriesStyles[i].Name <> '' then
      FLegendTex[i] := CreateTextTexture(FSeriesStyles[i].Name, 9, False);

  SetLength(FXBandTex, Length(FXBands));
  for i := 0 to High(FXBands) do
    if FXBands[i].Caption <> '' then
      FXBandTex[i] := CreateTextTexture(FXBands[i].Caption, 9, True);

  SetLength(FXMarkerTex, Length(FXMarkers));
  for i := 0 to High(FXMarkers) do
    if FXMarkers[i].Caption <> '' then
      FXMarkerTex[i] := CreateTextTexture(FXMarkers[i].Caption, 9, True);

  SetLength(FRefTex, Length(FRefLines));
  for i := 0 to High(FRefLines) do
    if FRefLines[i].Caption <> '' then
      FRefTex[i] := CreateTextTexture(FRefLines[i].Caption, 9, True);

  SetLength(FLabelTex, Length(FLabels));
  for i := 0 to High(FLabels) do
    if FLabels[i].Text <> '' then
      FLabelTex[i] := CreateTextTexture(FLabels[i].Text, 9, False, FLabels[i].Color);
end;

// Draws Tex as a textured quad anchored at (X,Y) in the current (pixel-
// space) coordinate system, optionally rotated AngleDeg counterclockwise
// about that anchor. Ported unchanged from uplot2dmain.pas.
procedure TVMPlot2D.DrawTextTexture(const Tex: TVMPlotTextTexture;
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

// Auto-sized legend panel anchored to the top right corner of the data
// plot rectangle (PlotLeft/PlotBottom/PlotW/PlotH, in the same pixel-space
// coordinates as pass 2's title/tick chrome, hence called from there - not
// pass 1, since the panel and its text are a fixed pixel size regardless
// of the data-space glOrtho zoom). One row per series whose Name is
// non-empty, each a short colour/width/stipple-matched line swatch (via
// ApplyLineStyle, the same routine the data-space line strips use) beside
// its CreateTextTexture-rendered label (built into FLegendTex by
// BuildTextures, alongside the title/tick textures). Series with a blank
// Name are skipped entirely - both from sizing and from the row layout -
// so the panel simply doesn't appear until at least one series has a
// Name set. Two passes over the same series list (swatches, then labels)
// rather than interleaving, since each needs a different GL_TEXTURE_2D
// enable state and toggling it per-row would be wasteful.
procedure TVMPlot2D.DrawLegend(PlotLeft, PlotBottom, PlotW, PlotH: Integer);
const
  PanelInset = 10;  // gap between the plot rectangle's edges and the panel
  Padding = 8;      // gap between the panel's border and its content
  SwatchW = 40;      // >= one dash period plus a dash (see ApplyLineStyle)
  SwatchGap = 6;
  RowGap = 4;
var
  i, RowCount, RowH, ContentW, BoxW, BoxH, X0, Y0, RowY: Integer;
  Clr: TColor;
begin
  if not FShowLegend then Exit;
  RowCount := 0;
  ContentW := 0;
  RowH := 0;
  for i := 0 to FSeriesCount - 1 do
    if InLegend(i) then begin
      Inc(RowCount);
      ContentW := Max(ContentW, SwatchW + SwatchGap + FLegendTex[i].W);
      RowH := Max(RowH, FLegendTex[i].H);
    end;
  if RowCount = 0 then Exit;

  BoxW := ContentW + Padding * 2;
  BoxH := RowCount * RowH + (RowCount - 1) * RowGap + Padding * 2;
  if FLegendCorner in [lcTopLeft, lcBottomLeft] then X0 := PlotLeft + PanelInset
  else X0 := PlotLeft + PlotW - BoxW - PanelInset;
  if FLegendCorner in [lcBottomRight, lcBottomLeft] then Y0 := PlotBottom + PanelInset
  else Y0 := PlotBottom + PlotH - BoxH - PanelInset - FBandBarH;   // below any band bars

  glDisable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 0.75);
  glBegin(GL_QUADS);
    glVertex2d(X0, Y0);
    glVertex2d(X0 + BoxW, Y0);
    glVertex2d(X0 + BoxW, Y0 + BoxH);
    glVertex2d(X0, Y0 + BoxH);
  glEnd;
  glColor3f(0.6, 0.6, 0.6);
  glBegin(GL_LINE_LOOP);
    glVertex2d(X0, Y0);
    glVertex2d(X0 + BoxW, Y0);
    glVertex2d(X0 + BoxW, Y0 + BoxH);
    glVertex2d(X0, Y0 + BoxH);
  glEnd;

  RowY := Y0 + BoxH - Padding;
  for i := 0 to FSeriesCount - 1 do begin
    if not InLegend(i) then Continue;
    RowY := RowY - RowH;
    if FSeriesStyles[i].PlotType = pstBar then begin
      // bar series: a small filled, outlined block instead of a line
      Clr := ColorToRGB(FSeriesStyles[i].LineColor);
      glDisable(GL_LINE_STIPPLE);
      glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
      glBegin(GL_QUADS);
        glVertex2d(X0 + Padding + 4, RowY + 2);
        glVertex2d(X0 + Padding + SwatchW - 4, RowY + 2);
        glVertex2d(X0 + Padding + SwatchW - 4, RowY + RowH - 2);
        glVertex2d(X0 + Padding + 4, RowY + RowH - 2);
      glEnd;
      glColor3ub(0, 0, 0);
      glLineWidth(1.0);
      glBegin(GL_LINE_LOOP);
        glVertex2d(X0 + Padding + 4, RowY + 2);
        glVertex2d(X0 + Padding + SwatchW - 4, RowY + 2);
        glVertex2d(X0 + Padding + SwatchW - 4, RowY + RowH - 2);
        glVertex2d(X0 + Padding + 4, RowY + RowH - 2);
      glEnd;
    end else if FSeriesStyles[i].PlotType = pstWhisker then begin
      // whisker series: a small box with whiskers above and below
      Clr := ColorToRGB(FSeriesStyles[i].LineColor);
      glDisable(GL_LINE_STIPPLE);
      glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
      glBegin(GL_QUADS);
        glVertex2d(X0 + Padding + 7, RowY + RowH * 0.3);
        glVertex2d(X0 + Padding + SwatchW - 7, RowY + RowH * 0.3);
        glVertex2d(X0 + Padding + SwatchW - 7, RowY + RowH * 0.7);
        glVertex2d(X0 + Padding + 7, RowY + RowH * 0.7);
      glEnd;
      glColor3ub(0, 0, 0);
      glLineWidth(1.0);
      glBegin(GL_LINE_LOOP);
        glVertex2d(X0 + Padding + 7, RowY + RowH * 0.3);
        glVertex2d(X0 + Padding + SwatchW - 7, RowY + RowH * 0.3);
        glVertex2d(X0 + Padding + SwatchW - 7, RowY + RowH * 0.7);
        glVertex2d(X0 + Padding + 7, RowY + RowH * 0.7);
      glEnd;
      glBegin(GL_LINES);
        glVertex2d(X0 + Padding + SwatchW / 2, RowY + 1);
        glVertex2d(X0 + Padding + SwatchW / 2, RowY + RowH * 0.3);
        glVertex2d(X0 + Padding + SwatchW / 2, RowY + RowH * 0.7);
        glVertex2d(X0 + Padding + SwatchW / 2, RowY + RowH - 1);
      glEnd;
    end else if FSeriesStyles[i].LineStyle <> plsNone then begin
      ApplyLineStyle(FSeriesStyles[i]);
      glBegin(GL_LINES);
        glVertex2d(X0 + Padding, RowY + RowH / 2);
        glVertex2d(X0 + Padding + SwatchW, RowY + RowH / 2);
      glEnd;
    end;
    RowY := RowY - RowGap;
  end;
  glDisable(GL_LINE_STIPPLE);

  // Marker glyphs, own pass: DrawMarker sets its own fill/outline colours
  // per call (not the stippled/width-varying state ApplyLineStyle just
  // set up for the line swatches above), so interleaving it into the
  // loop above would mean re-establishing ApplyLineStyle's state after
  // every marker. Capped to RowH-2 so an oversized MarkerSize can't blow
  // out the legend row.
  RowY := Y0 + BoxH - Padding;
  for i := 0 to FSeriesCount - 1 do begin
    if not InLegend(i) then Continue;
    RowY := RowY - RowH;
    if (FSeriesStyles[i].MarkerShape <> pmsNone) and
       (FSeriesStyles[i].PlotType in [pstLine, pstStep]) then
      DrawMarker(X0 + Padding + SwatchW / 2, RowY + RowH / 2,
        FSeriesStyles[i].MarkerShape, Min(FSeriesStyles[i].MarkerSize, RowH - 2),
        FSeriesStyles[i].LineColor);
    RowY := RowY - RowGap;
  end;

  glEnable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 1);
  RowY := Y0 + BoxH - Padding;
  for i := 0 to FSeriesCount - 1 do begin
    if not InLegend(i) then Continue;
    RowY := RowY - RowH;
    DrawTextTexture(FLegendTex[i], X0 + Padding + SwatchW + SwatchGap,
      RowY + RowH / 2, 0, 0, 0.5);
    RowY := RowY - RowGap;
  end;
  glDisable(GL_TEXTURE_2D);
end;

procedure TVMPlot2D.Paint;
begin
  if not MakeCurrent then Exit;
  if RenderScene then SwapBuffers;
end;

function TVMPlot2D.SaveToPNG(const FileName: string): Boolean;
var
  W, H, x, y, o: Integer;
  Buf: array of Byte;
  Img: TFPMemoryImage;
  Writer: TFPWriterPNG;
  c: TFPColor;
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
        o := ((H - 1 - y) * W + x) * 4;          // GL rows run bottom-up
        c.red := Buf[o] * 257;
        c.green := Buf[o + 1] * 257;
        c.blue := Buf[o + 2] * 257;
        c.alpha := alphaOpaque;
        Img.Colors[x, y] := c;
      end;
    Img.SaveToFile(FileName, Writer);
    result := True;
  finally
    Writer.Free;
    Img.Free;
  end;
  Invalidate;   // put the on-screen frame back in step
end;

// Everything Paint draws, without the final SwapBuffers - shared with
// SaveToPNG, which reads the result back from the back buffer instead.
// Needs a current GL context; False if there is nothing to draw on.
function TVMPlot2D.RenderScene: Boolean;
const
  // Fixed pixel margins reserved around the data-space plot rectangle for
  // the title/axis-titles/tick labels - independent of window size, so
  // labels stay a constant size regardless of how the control is resized.
  TopMargin = 34;
  BottomMargin = 55;
  MinLeftMargin = 65;
  MinRightMargin = 18;
var
  i, iser, W, H, PlotLeft, PlotBottom, PlotW, PlotH, LeftMargin, TickW: Integer;
  RightMargin, Tick2W, Pass: Integer;
  px, py, YLo, YHi, AxisX, AxisY: Double;
  ShowY2, ClampY, XOnZero, YOnZero: Boolean;
begin
  result := False;
  W := Width;
  H := Height;
  if (W = 0) or (H = 0) then Exit;
  ApplySwapInterval;

  if not FTexturesBuilt then begin
    BuildTextures;
    FTexturesBuilt := True;
  end;

  // the left margin grows with the widest Y tick label (e.g. 0.0012 on a
  // linear PSD), so the rotated Y axis title never runs into the labels:
  // tick marks 8 px, the labels, 4 px, the title's own height, 4 px
  TickW := 0;
  for i := 0 to High(FYTickTex) do TickW := Max(TickW, FYTickTex[i].W);
  LeftMargin := Max(MinLeftMargin, 8 + TickW + 4 + FYAxisTitleTex.H + 4);
  // and the right margin likewise once the second Y axis is in use
  ShowY2 := Y2AxisVisible;
  Tick2W := 0;
  RightMargin := MinRightMargin;
  if ShowY2 then begin
    for i := 0 to High(FY2TickTex) do Tick2W := Max(Tick2W, FY2TickTex[i].W);
    RightMargin := Max(MinLeftMargin, 8 + Tick2W + 4 + FY2AxisTitleTex.H + 4);
  end;
  PlotLeft := LeftMargin;
  PlotBottom := BottomMargin;
  PlotW := Max(W - LeftMargin - RightMargin, 1);
  PlotH := Max(H - TopMargin - BottomMargin, 1);
  // kept for the mouse and for pixel-space drawing; EqualAspect's fit
  // depends on the rectangle, so it is redone when that changes
  if (PlotW <> FPlotPixW) or (PlotH <> FPlotPixH) then begin
    FPlotPixW := PlotW; FPlotPixH := PlotH;
    if FEqualAspect and FHasData then begin
      RecomputeBounds;
      if not FTexturesBuilt then begin
        BuildTextures;
        FTexturesBuilt := True;
      end;
    end;
  end;
  FPlotL := PlotLeft; FPlotB := PlotBottom;

  glClearColor(1.0, 1.0, 1.0, 1.0);
  glViewport(0, 0, W, H);
  glClear(GL_COLOR_BUFFER_BIT);

  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

  if (FHasData or (FXFixed and FY1Fixed)) and (FXMax > FXMin) and (FYMax > FYMin) then begin
    // --- pass 1: data-space plot (border/gridlines/line-strips) ---
    glViewport(PlotLeft, PlotBottom, PlotW, PlotH);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity;
    glOrtho(FXMin, FXMax, FYMin, FYMax, -1, 1);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity;

    glEnable(GL_LINE_SMOOTH);
    glHint(GL_LINE_SMOOTH_HINT, GL_NICEST);

    DrawXBandTints; // under everything else
    DrawAxes;
    DrawBars;       // under the line series
    DrawWhiskers;

    // Line series: those on Y1 in the projection already set, then those
    // on Y2 (if any) in one fitted to the second axis. X is drawn less
    // FSweepShift (0 except under psmRepeat), and a Y beyond a fixed
    // range at the edge (see the POLYGRAPH FEATURES header note).
    for Pass := 0 to 1 do begin
      if Pass = 1 then begin
        glMatrixMode(GL_PROJECTION);
        glLoadIdentity;
        glOrtho(FXMin, FXMax, FY2Min, FY2Max, -1, 1);
        glMatrixMode(GL_MODELVIEW);
        YLo := FY2Min; YHi := FY2Max; ClampY := FY2Fixed and not FClipData;
      end else begin
        YLo := FYMin; YHi := FYMax; ClampY := FY1Fixed and not FClipData;
      end;
      DrawFills(Pass = 1);
      for iser := 0 to FSeriesCount - 1 do begin
        if not FSeriesStyles[iser].Visible or (FSeriesStyles[iser].LineStyle = plsNone) or
           not (FSeriesStyles[iser].PlotType in [pstLine, pstStep]) then Continue;
        // (a Y2 series keeps its own scale even with ShowY2Axis off)
        if SeriesOnY2(iser) <> (Pass = 1) then Continue;
        ApplyLineStyle(FSeriesStyles[iser]);
        DrawSeriesLine(iser, YLo, YHi, ClampY);
      end;
    end;
    glDisable(GL_LINE_STIPPLE);

    // --- pass 2: pixel-space chrome (title/axis titles/tick marks/labels) ---
    glViewport(0, 0, W, H);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity;
    glOrtho(0, W, 0, H, -1, 1);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity;
    glDisable(GL_LINE_SMOOTH);

    // where each axis' ticks and labels go: the plot's bottom and left
    // edges, or the zero lines under ZeroXAxis/ZeroY1Axis (when zero is
    // inside the range). SkipX/SkipY are the labels left out at the
    // crossing, as TPolygraf did.
    AxisY := PlotBottom;
    AxisX := PlotLeft;
    XOnZero := FZeroXAxis and (FYMin < 0) and (FYMax > 0) and not FY1Log;
    YOnZero := FZeroY1Axis and (FXMin < 0) and (FXMax > 0) and not FXLog;
    if XOnZero then AxisY := PlotBottom + (0 - FYMin) / (FYMax - FYMin) * PlotH;
    if YOnZero then AxisX := PlotLeft + (0 - FXMin) / (FXMax - FXMin) * PlotW;

    glEnable(GL_TEXTURE_2D);
    glColor4f(1, 1, 1, 1);
    if FTitle <> '' then
      DrawTextTexture(FTitleTex, W / 2, H - TopMargin / 2, 0, 0.5, 0.5);
    if (FXAxisTitle <> '') and FShowXAxis then
      DrawTextTexture(FXAxisTitleTex, PlotLeft + PlotW / 2, 12, 0, 0.5, 0);
    if (FYAxisTitle <> '') and FShowY1Axis then
      DrawTextTexture(FYAxisTitleTex, Max(2, PlotLeft - 8 - TickW - 4 - FYAxisTitleTex.H), PlotBottom + PlotH / 2, 90, 0.5, 1);
    if (FY2AxisTitle <> '') and ShowY2 then
      DrawTextTexture(FY2AxisTitleTex, PlotLeft + PlotW + 8 + Tick2W + 4, PlotBottom + PlotH / 2, 90, 0.5, 1);
    glDisable(GL_TEXTURE_2D);

    glColor3f(0.55, 0.55, 0.55);
    glBegin(GL_LINES);
      if FShowXAxis then
        for i := 0 to High(FXTicks) do begin
          if (FXTicks[i] < FXMin) or (FXTicks[i] > FXMax) then Continue;
          px := PlotLeft + (FXTicks[i] - FXMin) / (FXMax - FXMin) * PlotW;
          glVertex2d(px, AxisY); glVertex2d(px, AxisY - 5);
        end;
      if FShowY1Axis then
        for i := 0 to High(FYTicks) do begin
          if (FYTicks[i] < FYMin) or (FYTicks[i] > FYMax) then Continue;
          py := PlotBottom + (FYTicks[i] - FYMin) / (FYMax - FYMin) * PlotH;
          glVertex2d(AxisX, py); glVertex2d(AxisX - 5, py);
        end;
      if ShowY2 then begin
        glVertex2d(PlotLeft + PlotW, PlotBottom); glVertex2d(PlotLeft + PlotW, PlotBottom + PlotH);
        for i := 0 to High(FY2Ticks) do begin
          if (FY2Ticks[i] < FY2Min) or (FY2Ticks[i] > FY2Max) then Continue;
          py := PlotBottom + (FY2Ticks[i] - FY2Min) / (FY2Max - FY2Min) * PlotH;
          glVertex2d(PlotLeft + PlotW, py); glVertex2d(PlotLeft + PlotW + 5, py);
        end;
      end;
    glEnd;

    glEnable(GL_TEXTURE_2D);
    glColor4f(1, 1, 1, 1);
    if FShowXAxis then
      for i := 0 to High(FXTicks) do begin
        if (FXTicks[i] < FXMin) or (FXTicks[i] > FXMax) then Continue;
        if XOnZero and YOnZero and (FXTicks[i] = 0) then Continue;
        px := PlotLeft + (FXTicks[i] - FXMin) / (FXMax - FXMin) * PlotW;
        DrawTextTexture(FXTickTex[i], px, AxisY - 8, 0, 0.5, 1);
      end;
    if FShowY1Axis then
      for i := 0 to High(FYTicks) do begin
        if (FYTicks[i] < FYMin) or (FYTicks[i] > FYMax) then Continue;
        if YOnZero and XOnZero and (FYTicks[i] = 0) then Continue;
        py := PlotBottom + (FYTicks[i] - FYMin) / (FYMax - FYMin) * PlotH;
        DrawTextTexture(FYTickTex[i], AxisX - 8, py, 0, 1, 0.5);
      end;
    if ShowY2 then
      for i := 0 to High(FY2Ticks) do begin
        if (FY2Ticks[i] < FY2Min) or (FY2Ticks[i] > FY2Max) then Continue;
        if i > High(FY2TickTex) then Break;
        py := PlotBottom + (FY2Ticks[i] - FY2Min) / (FY2Max - FY2Min) * PlotH;
        DrawTextTexture(FY2TickTex[i], PlotLeft + PlotW + 8, py, 0, 0, 0.5);
      end;
    glDisable(GL_TEXTURE_2D);

    // Point markers, drawn on top of the gridlines/ticks/line strips
    // beneath them but before the legend panel, which stays topmost
    // (its own semi-transparent background would otherwise be drawn
    // under any marker near the top-right corner). Scissored to the plot
    // rectangle (and a marker's width round it): with a fitted axis every
    // point is inside anyway, with a fixed or scrolled one some are not.
    glEnable(GL_SCISSOR_TEST);
    glScissor(PlotLeft - 8, PlotBottom - 8, PlotW + 16, PlotH + 16);
    DrawMarkers(PlotLeft, PlotBottom, PlotW, PlotH);
    DrawPressures(PlotLeft, PlotBottom, PlotW, PlotH);
    glDisable(GL_SCISSOR_TEST);

    // labelled X bands' bars along the top edge, under the legend
    FBandBarH := DrawXBandBars(PlotLeft, PlotBottom, PlotW, PlotH);

    // labelled X markers: dashed lines up to the bars, captions under them
    DrawXMarkers(PlotLeft, PlotBottom, PlotW, PlotH, FBandBarH);

    // reference lines, labels and the cursor, cut off at the plot's edges
    glEnable(GL_SCISSOR_TEST);
    glScissor(PlotLeft, PlotBottom, PlotW + 1, PlotH + 1);
    DrawRefLines;
    DrawLabels;
    DrawCursor;
    glDisable(GL_SCISSOR_TEST);

    // Drawn last (on top of the border/gridlines/ticks/line strips already
    // painted, all of which are further from the top-right corner anyway).
    DrawLegend(PlotLeft, PlotBottom, PlotW, PlotH);
  end;
  result := True;
end;

// ---------------------------------------------------------------------
// Features taken from the demos - see the header note.
// ---------------------------------------------------------------------

// Data to drawing coordinates: the identity, or log10 on a log axis (NaN
// for a value it cannot show).
function TVMPlot2D.MapX(x: Double): Double;
begin
  if FXLog then begin
    if x > 0 then result := Log10(x) else result := NaN;
  end else
    result := x;
end;

function TVMPlot2D.MapY(y: Double; OnY2: Boolean): Double;
begin
  if FY1Log and not OnY2 then begin
    if y > 0 then result := Log10(y) else result := NaN;
  end else
    result := y;
end;

// Data to pixels in the plot rectangle of the last paint (GL's, Y up).
function TVMPlot2D.PixX(x: Double): Double;
begin
  result := FPlotL + (MapX(x) - FSweepShift - FXMin) / (FXMax - FXMin) * FPlotPixW;
end;

function TVMPlot2D.PixY(y: Double; OnY2: Boolean): Double;
begin
  if OnY2 then
    result := FPlotB + (y - FY2Min) / (FY2Max - FY2Min) * FPlotPixH
  else
    result := FPlotB + (MapY(y, False) - FYMin) / (FYMax - FYMin) * FPlotPixH;
end;

function TVMPlot2D.FormatY1Tick(v: Double): string;
begin
  if FY1Log then result := FormatTick(Power(10, v)) else result := FormatTick(v);
end;

function TVMPlot2D.InLegend(i: Integer): Boolean;
begin
  result := (FSeriesStyles[i].Name <> '') and FSeriesStyles[i].Visible and
    FSeriesStyles[i].ShowInLegend;
end;

// The rectangle of bar i of bar series iser, hw being its BarHalfWidth:
// from y = 0 over the full width (pbmOverlap), from the total of the bar
// series before it at the same index and of the same sign (pbmStacked), or
// from y = 0 in its own share of the width (pbmGrouped).
procedure TVMPlot2D.BarRect(iser, i: Integer; hw: Double; out X0, X1, Y0, Y1: Double);
var
  x, y, w: Double;
  k, nb, slot: Integer;
begin
  x := FXData[iser][i];
  y := FYData[iser][i];
  X0 := x - hw; X1 := x + hw;
  Y0 := 0;
  case FBarMode of
    pbmStacked: begin
      for k := 0 to iser - 1 do
        if (FSeriesStyles[k].PlotType = pstBar) and FSeriesStyles[k].Visible and
           (i <= High(FYData[k])) and not IsNan(FYData[k][i]) and
           ((FYData[k][i] >= 0) = (y >= 0)) then
          Y0 := Y0 + FYData[k][i];
    end;
    pbmGrouped: begin
      nb := 0; slot := 0;
      for k := 0 to FSeriesCount - 1 do
        if (FSeriesStyles[k].PlotType = pstBar) and FSeriesStyles[k].Visible and
           (Length(FXData[k]) > 0) then begin
          if k = iser then slot := nb;
          Inc(nb);
        end;
      w := 2 * hw / Max(nb, 1);
      X0 := x - hw + slot * w;
      X1 := X0 + w;
    end;
  end;
  Y1 := Y0 + y;
end;

// One line series in the projection already set: a joined strip broken at
// every NaN, separate segments (Segments), or a staircase (pstStep).
procedure TVMPlot2D.DrawSeriesLine(iser: Integer; YLo, YHi: Double; ClampY: Boolean);
var
  i: Integer;
  vx, vy, wx, wy, pvy: Double;
  Open, HavePrev, IsStep, OnY2: Boolean;
begin
  OnY2 := SeriesOnY2(iser);
  if FSeriesStyles[iser].Segments then begin
    glBegin(GL_LINES);
      i := 0;
      while i + 1 <= High(FXData[iser]) do begin
        vx := MapX(FXData[iser][i]) - FSweepShift;
        vy := MapY(FYData[iser][i], OnY2);
        wx := MapX(FXData[iser][i + 1]) - FSweepShift;
        wy := MapY(FYData[iser][i + 1], OnY2);
        if not (IsNan(vx) or IsNan(vy) or IsNan(wx) or IsNan(wy)) then begin
          if ClampY then begin
            vy := EnsureRange(vy, YLo, YHi);
            wy := EnsureRange(wy, YLo, YHi);
          end;
          glVertex2d(vx, vy);
          glVertex2d(wx, wy);
        end;
        Inc(i, 2);
      end;
    glEnd;
    Exit;
  end;
  IsStep := FSeriesStyles[iser].PlotType = pstStep;
  Open := False;
  HavePrev := False;
  pvy := 0;
  for i := 0 to High(FXData[iser]) do begin
    vx := MapX(FXData[iser][i]) - FSweepShift;
    vy := MapY(FYData[iser][i], OnY2);
    if IsNan(vx) or IsNan(vy) then begin     // a gap: the strip ends here
      if Open then glEnd;
      Open := False;
      HavePrev := False;
      Continue;
    end;
    if ClampY then vy := EnsureRange(vy, YLo, YHi);
    if not Open then begin
      glBegin(GL_LINE_STRIP);
      Open := True;
    end;
    if IsStep and HavePrev then glVertex2d(vx, pvy);
    glVertex2d(vx, vy);
    pvy := vy;
    HavePrev := True;
  end;
  if Open then glEnd;
end;

// AddFillBetween's bands on one Y axis, under the lines of that pass.
procedure TVMPlot2D.DrawFills(OnY2: Boolean);
var
  f, i, n: Integer;
  vx, ya, yb: Double;
  Clr: TColor;
  Open: Boolean;
begin
  glDisable(GL_LINE_STIPPLE);
  for f := 0 to High(FFills) do begin
    if SeriesOnY2(FFills[f].A) <> OnY2 then Continue;
    if not (FSeriesStyles[FFills[f].A].Visible and FSeriesStyles[FFills[f].B].Visible) then Continue;
    n := Min(Length(FXData[FFills[f].A]), Length(FYData[FFills[f].B]));
    Clr := ColorToRGB(FFills[f].Color);
    glColor4ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF,
      Round(255 * EnsureRange(FFills[f].Opacity, 0, 1)));
    Open := False;
    for i := 0 to n - 1 do begin
      vx := MapX(FXData[FFills[f].A][i]) - FSweepShift;
      ya := MapY(FYData[FFills[f].A][i], OnY2);
      yb := MapY(FYData[FFills[f].B][i], OnY2);
      if IsNan(vx) or IsNan(ya) or IsNan(yb) then begin
        if Open then glEnd;
        Open := False;
        Continue;
      end;
      if not Open then begin
        glBegin(GL_QUAD_STRIP);
        Open := True;
      end;
      glVertex2d(vx, ya);
      glVertex2d(vx, yb);
    end;
    if Open then glEnd;
  end;
end;

procedure TVMPlot2D.SetRefLineStyle(AStyle: TVMPlotLineStyle; AWidth: Single);
begin
  glLineWidth(AWidth);
  case AStyle of
    plsDash: begin glEnable(GL_LINE_STIPPLE); glLineStipple(2, $00FF); end;
    plsDot:  begin glEnable(GL_LINE_STIPPLE); glLineStipple(2, $1111); end;
  else
    glDisable(GL_LINE_STIPPLE);
  end;
end;

// Pass 2 (pixel space): the Y markers and segments, each with its caption
// on a white panel.
procedure TVMPlot2D.DrawRefLines;
const
  HeadLen = 11.0;
  HeadAng = 0.42;
  Pad = 2;
var
  i: Integer;
  R: TVMPlotRefLine;
  x0, y0, x1, y1, ang, tx, ty: Double;
  Clr: TColor;
  OnY2: Boolean;
begin
  for i := 0 to High(FRefLines) do begin
    R := FRefLines[i];
    OnY2 := R.Axis = pyaY2;
    if R.Kind = prkH then begin
      y0 := PixY(R.YA, OnY2);
      if IsNan(y0) or (y0 < FPlotB - 0.5) or (y0 > FPlotB + FPlotPixH + 0.5) then Continue;
      y1 := y0;
      x0 := FPlotL;
      x1 := FPlotL + FPlotPixW;
    end else begin
      x0 := PixX(R.XA); y0 := PixY(R.YA, OnY2);
      x1 := PixX(R.XB); y1 := PixY(R.YB, OnY2);
      if IsNan(x0) or IsNan(y0) or IsNan(x1) or IsNan(y1) then Continue;
    end;
    Clr := ColorToRGB(R.Color);
    glDisable(GL_TEXTURE_2D);
    glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
    SetRefLineStyle(R.Style, R.Width);
    glBegin(GL_LINES);
      glVertex2d(x0, y0); glVertex2d(x1, y1);
    glEnd;
    glDisable(GL_LINE_STIPPLE);
    if R.Arrow and (R.Kind = prkSeg) and ((x1 <> x0) or (y1 <> y0)) then begin
      ang := ArcTan2(y1 - y0, x1 - x0);
      glBegin(GL_TRIANGLES);
        glVertex2d(x1, y1);
        glVertex2d(x1 - HeadLen * Cos(ang - HeadAng), y1 - HeadLen * Sin(ang - HeadAng));
        glVertex2d(x1 - HeadLen * Cos(ang + HeadAng), y1 - HeadLen * Sin(ang + HeadAng));
      glEnd;
    end;
    if (i <= High(FRefTex)) and FRefTex[i].Built then begin
      if R.Kind = prkH then begin
        tx := x1 - FRefTex[i].W - 6;
        ty := y0 + 3;
      end else begin
        tx := 0.5 * (x0 + x1) + 6;
        ty := 0.5 * (y0 + y1) + 3;
      end;
      glColor4f(1, 1, 1, 0.85);
      glBegin(GL_QUADS);
        glVertex2d(tx - Pad, ty - Pad); glVertex2d(tx + FRefTex[i].W + Pad, ty - Pad);
        glVertex2d(tx + FRefTex[i].W + Pad, ty + FRefTex[i].H + Pad);
        glVertex2d(tx - Pad, ty + FRefTex[i].H + Pad);
      glEnd;
      glEnable(GL_TEXTURE_2D);
      glColor4f(1, 1, 1, 1);
      DrawTextTexture(FRefTex[i], tx, ty, 0, 0, 0);
      glDisable(GL_TEXTURE_2D);
    end;
  end;
end;

// Pass 2: AddLabel's text, 6 px off its point.
procedure TVMPlot2D.DrawLabels;
const
  Off = 6;
var
  i: Integer;
  px, py: Double;
begin
  if Length(FLabels) = 0 then Exit;
  glEnable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 1);
  for i := 0 to High(FLabels) do begin
    if (i > High(FLabelTex)) or not FLabelTex[i].Built then Continue;
    px := PixX(FLabels[i].X);
    py := PixY(FLabels[i].Y, FLabels[i].Axis = pyaY2);
    if IsNan(px) or IsNan(py) then Continue;
    if (px < FPlotL) or (px > FPlotL + FPlotPixW) or
       (py < FPlotB) or (py > FPlotB + FPlotPixH) then Continue;
    case FLabels[i].Align of
      plaRight:  DrawTextTexture(FLabelTex[i], px + Off, py, 0, 0, 0.5);
      plaLeft:   DrawTextTexture(FLabelTex[i], px - Off, py, 0, 1, 0.5);
      plaAbove:  DrawTextTexture(FLabelTex[i], px, py + Off, 0, 0.5, 0);
      plaBelow:  DrawTextTexture(FLabelTex[i], px, py - Off, 0, 0.5, 1);
    else
      DrawTextTexture(FLabelTex[i], px, py, 0, 0.5, 0.5);
    end;
  end;
  glDisable(GL_TEXTURE_2D);
end;

// Pass 2: the cursor line and, with ShowCursorValues, a dot on each line
// series at its value there and a readout beside the line. The readout's
// textures are kept until its text changes.
procedure TVMPlot2D.DrawCursor;
const
  Pad = 4;
var
  px, py, v, tx, ty: Double;
  iser, i, n, PW, PH: Integer;
  Key, XText: string;
  Lines: array of string;
  Clr: TColor;
begin
  if not FShowCursor then Exit;
  px := PixX(FCursorX);
  if IsNan(px) or (px < FPlotL - 0.5) or (px > FPlotL + FPlotPixW + 0.5) then Exit;
  Clr := ColorToRGB(FCursorColor);
  glDisable(GL_TEXTURE_2D);
  glDisable(GL_LINE_STIPPLE);
  glColor3ub(Clr and $FF, (Clr shr 8) and $FF, (Clr shr 16) and $FF);
  glLineWidth(1.0);
  glBegin(GL_LINES);
    glVertex2d(px, FPlotB); glVertex2d(px, FPlotB + FPlotPixH - FBandBarH);
  glEnd;
  if not FShowCursorValues then Exit;

  if FXAxisFormat = pxfNumber then XText := FloatToStrF(FCursorX, ffGeneral, 5, 0)
  else XText := FormatXTick(FCursorX);
  SetLength(Lines, 1);
  Lines[0] := 'x = ' + XText;
  n := 1;
  for iser := 0 to FSeriesCount - 1 do begin
    if not FSeriesStyles[iser].Visible then Continue;
    if not (FSeriesStyles[iser].PlotType in [pstLine, pstStep]) or
       FSeriesStyles[iser].Segments then Continue;
    if not ValueAt(iser, FCursorX, v) then Continue;
    py := PixY(v, SeriesOnY2(iser));
    if IsNan(py) then Continue;
    if (py >= FPlotB) and (py <= FPlotB + FPlotPixH) then
      DrawMarker(px, py, pmsCircle, 8, FSeriesStyles[iser].LineColor);
    if FSeriesStyles[iser].Name <> '' then begin
      SetLength(Lines, n + 1);
      Lines[n] := FSeriesStyles[iser].Name + ' = ' + FloatToStrF(v, ffGeneral, 5, 0);
      Inc(n);
    end;
  end;

  Key := '';
  for i := 0 to n - 1 do Key := Key + Lines[i] + #10;
  if Key <> FCursorKey then begin
    for i := 0 to High(FCursorTex) do FreeTextTexture(FCursorTex[i]);
    SetLength(FCursorTex, n);
    for i := 0 to n - 1 do FCursorTex[i] := CreateTextTexture(Lines[i], 9, i = 0);
    FCursorKey := Key;
  end;
  PW := 0; PH := 0;
  for i := 0 to High(FCursorTex) do begin
    PW := Max(PW, FCursorTex[i].W);
    PH := PH + FCursorTex[i].H;
  end;
  tx := px + 8;
  if tx + PW + Pad > FPlotL + FPlotPixW then tx := px - 8 - PW;
  ty := FPlotB + FPlotPixH - FBandBarH - 6;      // top of the panel
  glDisable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 0.88);
  glBegin(GL_QUADS);
    glVertex2d(tx - Pad, ty - PH - Pad); glVertex2d(tx + PW + Pad, ty - PH - Pad);
    glVertex2d(tx + PW + Pad, ty + Pad); glVertex2d(tx - Pad, ty + Pad);
  glEnd;
  glColor3f(0.6, 0.6, 0.6);
  glLineWidth(1.0);
  glBegin(GL_LINE_LOOP);
    glVertex2d(tx - Pad, ty - PH - Pad); glVertex2d(tx + PW + Pad, ty - PH - Pad);
    glVertex2d(tx + PW + Pad, ty + Pad); glVertex2d(tx - Pad, ty + Pad);
  glEnd;
  glEnable(GL_TEXTURE_2D);
  glColor4f(1, 1, 1, 1);
  for i := 0 to High(FCursorTex) do begin
    ty := ty - FCursorTex[i].H;
    DrawTextTexture(FCursorTex[i], tx, ty, 0, 0, 0);
  end;
  glDisable(GL_TEXTURE_2D);
end;

function TVMPlot2D.ValueAt(Index: Integer; X: Double; out Y: Double): Boolean;
var
  i: Integer;
  xa, xb, ya, yb: Double;
begin
  result := False;
  Y := 0;
  if (Index < 0) or (Index >= VMPlotMaxSeries) then Exit;
  if Length(FXData[Index]) = 1 then begin
    if FXData[Index][0] = X then begin Y := FYData[Index][0]; result := not IsNan(Y); end;
    Exit;
  end;
  for i := 0 to High(FXData[Index]) - 1 do begin
    xa := FXData[Index][i]; xb := FXData[Index][i + 1];
    if IsNan(xa) or IsNan(xb) then Continue;
    if ((X >= xa) and (X <= xb)) or ((X <= xa) and (X >= xb)) then begin
      ya := FYData[Index][i]; yb := FYData[Index][i + 1];
      if IsNan(ya) or IsNan(yb) then Continue;
      if FSeriesStyles[Index].PlotType = pstStep then Y := ya
      else if xb = xa then Y := ya
      else Y := ya + (X - xa) / (xb - xa) * (yb - ya);
      result := True;
      Exit;
    end;
  end;
end;

function TVMPlot2D.PixelToData(PX, PY: Integer; out X, Y: Double): Boolean;
var
  u, v: Double;
begin
  X := 0; Y := 0;
  result := False;
  if (FPlotPixW <= 0) or (FPlotPixH <= 0) then Exit;
  u := (PX - FPlotL) / FPlotPixW;
  v := ((Height - PY) - FPlotB) / FPlotPixH;    // the LCL counts Y downwards
  X := FXMin + u * (FXMax - FXMin) + FSweepShift;
  Y := FYMin + v * (FYMax - FYMin);
  if FXLog then X := Power(10, X);
  if FY1Log then Y := Power(10, Y);
  result := (u >= 0) and (u <= 1) and (v >= 0) and (v <= 1);
end;

procedure TVMPlot2D.DataToPixel(X, Y: Double; out PX, PY: Integer);
var
  gx, gy: Double;
begin
  PX := 0; PY := 0;
  if (FPlotPixW <= 0) or (FPlotPixH <= 0) then Exit;
  gx := PixX(X);
  gy := PixY(Y, False);
  if IsNan(gx) or IsNan(gy) then Exit;
  PX := Round(gx);
  PY := Height - Round(gy);
end;

function TVMPlot2D.BarAt(PX, PY: Integer; out ASeries, AIndex: Integer): Boolean;
var
  iser, i: Integer;
  X, Y, hw, x0, x1, y0, y1: Double;
begin
  result := False;
  ASeries := -1; AIndex := -1;
  if not PixelToData(PX, PY, X, Y) then Exit;
  for iser := FSeriesCount - 1 downto 0 do begin
    if (FSeriesStyles[iser].PlotType <> pstBar) or not FSeriesStyles[iser].Visible then Continue;
    hw := BarHalfWidth(iser);
    for i := 0 to High(FXData[iser]) do begin
      if IsNan(FYData[iser][i]) then Continue;
      BarRect(iser, i, hw, x0, x1, y0, y1);
      if (X >= x0) and (X <= x1) and (Y >= Min(y0, y1)) and (Y <= Max(y0, y1)) then begin
        ASeries := iser; AIndex := i;
        result := True;
        Exit;
      end;
    end;
  end;
end;

procedure TVMPlot2D.MouseDown(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
var
  dx, dy: Double;
begin
  inherited MouseDown(Button, Shift, X, Y);
  if not PixelToData(X, Y, dx, dy) then Exit;
  if FCursorMouse and (Button = mbLeft) then begin
    FDragCur := True;
    FShowCursor := True;
    SetCursorX(dx);
  end;
  if Assigned(FOnPlotClick) then FOnPlotClick(Self, dx, dy, Button, Shift);
end;

procedure TVMPlot2D.MouseMove(Shift: TShiftState; X, Y: Integer);
var
  dx, dy: Double;
  Inside: Boolean;
begin
  inherited MouseMove(Shift, X, Y);
  Inside := PixelToData(X, Y, dx, dy);
  if FDragCur and (FPlotPixW > 0) then begin
    // held at the edge when the mouse leaves the plot
    if FXLog then dx := EnsureRange(dx, Power(10, FXMin), Power(10, FXMax))
    else dx := EnsureRange(dx, FXMin + FSweepShift, FXMax + FSweepShift);
    SetCursorX(dx);
  end;
  if Inside and Assigned(FOnPlotMouseMove) then FOnPlotMouseMove(Self, dx, dy, Shift);
end;

procedure TVMPlot2D.MouseUp(Button: TMouseButton; Shift: TShiftState; X, Y: Integer);
begin
  inherited MouseUp(Button, Shift, X, Y);
  if Button = mbLeft then FDragCur := False;
end;

procedure TVMPlot2D.SetCursorX(AValue: Double);
begin
  if FCursorX = AValue then begin
    Invalidate;
    Exit;
  end;
  FCursorX := AValue;
  Invalidate;
  if Assigned(FOnCursorChange) then FOnCursorChange(Self);
end;

procedure TVMPlot2D.SetShowCursor(AValue: Boolean);
begin
  if FShowCursor = AValue then Exit;
  FShowCursor := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetShowCursorValues(AValue: Boolean);
begin
  if FShowCursorValues = AValue then Exit;
  FShowCursorValues := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetCursorColor(AValue: TColor);
begin
  if FCursorColor = AValue then Exit;
  FCursorColor := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetBarMode(AValue: TVMPlotBarMode);
begin
  if FBarMode = AValue then Exit;
  FBarMode := AValue;
  if FHasData then AxisChanged else Invalidate;
end;

procedure TVMPlot2D.SetShowLegend(AValue: Boolean);
begin
  if FShowLegend = AValue then Exit;
  FShowLegend := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetYHeadroom(AValue: Double);
begin
  if AValue < 0 then AValue := 0;
  if FYHeadroom = AValue then Exit;
  FYHeadroom := AValue;
  if FHasData then AxisChanged;
end;

procedure TVMPlot2D.SetClipData(AValue: Boolean);
begin
  if FClipData = AValue then Exit;
  FClipData := AValue;
  Invalidate;
end;

procedure TVMPlot2D.SetEqualAspect(AValue: Boolean);
begin
  if FEqualAspect = AValue then Exit;
  FEqualAspect := AValue;
  if FHasData then AxisChanged;
end;

procedure TVMPlot2D.SetXLog(AValue: Boolean);
begin
  if FXLog = AValue then Exit;
  FXLog := AValue;
  if FHasData then AxisChanged else InvalidateTextures;
end;

procedure TVMPlot2D.SetY1Log(AValue: Boolean);
begin
  if FY1Log = AValue then Exit;
  FY1Log := AValue;
  if FHasData then AxisChanged else InvalidateTextures;
end;

procedure TVMPlot2D.BeginUpdate;
begin
  Inc(FUpdateCount);
end;

procedure TVMPlot2D.EndUpdate;
begin
  if FUpdateCount > 0 then Dec(FUpdateCount);
  if (FUpdateCount = 0) and FBoundsDirty then begin
    FBoundsDirty := False;
    AxisChanged;
  end;
end;

procedure TVMPlot2D.ResetStyles;
var
  i: Integer;
  St: TVMPlotSeriesStyle;
begin
  FSeriesStyles.BeginUpdate;
  try
    for i := 0 to FSeriesStyles.Count - 1 do begin
      St := FSeriesStyles[i];
      St.FLineColor := VMPlotPaletteColor(i);
      St.FLineWidth := 2.0;
      St.FLineStyle := plsSolid;
      St.FMarkerShape := pmsNone;
      St.FMarkerSize := 6.0;
      St.FName := '';
      St.FPlotType := TVMPlotSeriesType(0);
      St.FBarWidth := 0.8;
      St.FSegments := False;
      St.FAxis := pyaY1;
      St.FVisible := True;
      St.FShowInLegend := True;
      SetLength(FBarColors[i], 0);
    end;
  finally
    FSeriesStyles.EndUpdate;
  end;
  InvalidateTextures;
  if FHasData then RecomputeBounds;
  Invalidate;
end;

procedure TVMPlot2D.Reset;
begin
  Inc(FUpdateCount);
  try
    ClearSeries;
    FUserDataStarted := True;       // the placeholder is gone for good
    SetLength(FXBands, 0);
    SetLength(FXMarkers, 0);
    SetLength(FRefLines, 0);
    SetLength(FLabels, 0);
    SetLength(FFills, 0);
    SetLength(FPressures, 0);
    FUseXTickLabels := False;
    SetLength(FXTickLabelPos, 0);
    SetLength(FXTickLabels, 0);
    FXFixed := False; FY1Fixed := False; FY2Fixed := False;
    FXAxisFormat := pxfNumber;
    FXScrollMode := psmNone;
    FZeroXAxis := False; FZeroY1Axis := False;
    FShowXAxis := True; FShowY1Axis := True; FShowY2Axis := True;
    FLegendCorner := lcTopRight;
    FShowLegend := True;
    FBarMode := pbmOverlap;
    FYHeadroom := 0;
    FIncX := False; FIncY1 := False;
    FClipData := False; FEqualAspect := False;
    FXLog := False; FY1Log := False;
    FShowCursor := False;
    FY2AxisTitle := '';
    ResetStyles;
  finally
    Dec(FUpdateCount);
  end;
  FBoundsDirty := False;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.AddYMarker(Y: Double; AColor: TColor; const ACaption: string = '';
  AStyle: TVMPlotLineStyle = plsDash; AWidth: Single = 1.5;
  AAxis: TVMPlotYAxis = pyaY1);
var
  n: Integer;
begin
  n := Length(FRefLines);
  SetLength(FRefLines, n + 1);
  FRefLines[n].Kind := prkH;
  FRefLines[n].XA := 0; FRefLines[n].XB := 0;
  FRefLines[n].YA := Y; FRefLines[n].YB := Y;
  FRefLines[n].Color := AColor;
  FRefLines[n].Style := AStyle;
  FRefLines[n].Width := AWidth;
  FRefLines[n].Axis := AAxis;
  FRefLines[n].Arrow := False;
  FRefLines[n].Caption := ACaption;
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.AddLine(X0, Y0, X1, Y1: Double; AColor: TColor;
  AStyle: TVMPlotLineStyle = plsSolid; AWidth: Single = 1.5;
  AArrow: Boolean = False; const ACaption: string = '';
  AAxis: TVMPlotYAxis = pyaY1);
var
  n: Integer;
begin
  n := Length(FRefLines);
  SetLength(FRefLines, n + 1);
  FRefLines[n].Kind := prkSeg;
  FRefLines[n].XA := X0; FRefLines[n].YA := Y0;
  FRefLines[n].XB := X1; FRefLines[n].YB := Y1;
  FRefLines[n].Color := AColor;
  FRefLines[n].Style := AStyle;
  FRefLines[n].Width := AWidth;
  FRefLines[n].Axis := AAxis;
  FRefLines[n].Arrow := AArrow;
  FRefLines[n].Caption := ACaption;
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

// Y markers and segments share one list: each Clear takes its own kind.
procedure TVMPlot2D.ClearYMarkers;
var
  i, k: Integer;
begin
  k := 0;
  for i := 0 to High(FRefLines) do
    if FRefLines[i].Kind <> prkH then begin
      FRefLines[k] := FRefLines[i];
      Inc(k);
    end;
  if k = Length(FRefLines) then Exit;
  SetLength(FRefLines, k);
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.ClearLines;
var
  i, k: Integer;
begin
  k := 0;
  for i := 0 to High(FRefLines) do
    if FRefLines[i].Kind <> prkSeg then begin
      FRefLines[k] := FRefLines[i];
      Inc(k);
    end;
  if k = Length(FRefLines) then Exit;
  SetLength(FRefLines, k);
  if FHasData then RecomputeBounds;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.AddXMarker(X: Double; AColor: TColor; const ACaption: string;
  AStyle: TVMPlotLineStyle; AWidth: Single = 1.5);
var
  n: Integer;
begin
  AddXMarker(X, AColor, ACaption);
  n := High(FXMarkers);
  FXMarkers[n].Styled := True;
  FXMarkers[n].Style := AStyle;
  FXMarkers[n].Width := AWidth;
end;

procedure TVMPlot2D.AddLabel(X, Y: Double; const AText: string; AColor: TColor = clBlack;
  AAlign: TVMPlotLabelAlign = plaRight; AAxis: TVMPlotYAxis = pyaY1);
var
  n: Integer;
begin
  n := Length(FLabels);
  SetLength(FLabels, n + 1);
  FLabels[n].X := X;
  FLabels[n].Y := Y;
  FLabels[n].Text := AText;
  FLabels[n].Color := AColor;
  FLabels[n].Align := AAlign;
  FLabels[n].Axis := AAxis;
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.ClearLabels;
begin
  if Length(FLabels) = 0 then Exit;
  SetLength(FLabels, 0);
  InvalidateTextures;
  Invalidate;
end;

procedure TVMPlot2D.AddFillBetween(A, B: Integer; AColor: TColor; AOpacity: Double = 0.25);
var
  n: Integer;
begin
  assert((A >= 0) and (A < VMPlotMaxSeries) and (B >= 0) and (B < VMPlotMaxSeries),
    s + 'AddFillBetween : series out of range');
  n := Length(FFills);
  SetLength(FFills, n + 1);
  FFills[n].A := A;
  FFills[n].B := B;
  FFills[n].Color := AColor;
  FFills[n].Opacity := AOpacity;
  Invalidate;
end;

procedure TVMPlot2D.ClearFills;
begin
  if Length(FFills) = 0 then Exit;
  SetLength(FFills, 0);
  Invalidate;
end;

procedure TVMPlot2D.IncludeX(AMin, AMax: Double);
begin
  FIncX := True;
  FIncXMin := AMin; FIncXMax := AMax;
  if FHasData then AxisChanged;
end;

procedure TVMPlot2D.IncludeY1(AMin, AMax: Double);
begin
  FIncY1 := True;
  FIncY1Min := AMin; FIncY1Max := AMax;
  if FHasData then AxisChanged;
end;

procedure TVMPlot2D.ClearInclude;
begin
  if not (FIncX or FIncY1) then Exit;
  FIncX := False; FIncY1 := False;
  if FHasData then AxisChanged;
end;

procedure TVMPlot2D.SetBarColors(Index: Integer; const Colors: array of TColor);
var
  i: Integer;
begin
  assert((Index >= 0) and (Index < VMPlotMaxSeries), s + 'SetBarColors : Index out of range');
  SetLength(FBarColors[Index], Length(Colors));
  for i := 0 to High(Colors) do FBarColors[Index][i] := Colors[i];
  Invalidate;
end;

procedure TVMPlot2D.SetHistogram(Index: Integer; const Data: TVMobj; Bins: Integer;
  AColor: TColor; const AName: string = ''; Density: Boolean = False);
var
  P: PDouble;
  i, b, n, Used: Integer;
  lo, hi, w: Double;
  C, H: TVMobj;
begin
  assert(Bins >= 1, s + 'SetHistogram : at least one bin');
  P := Data.DataPtr;
  n := Data.Rows * Data.Cols;
  Used := 0; lo := 0; hi := 0;
  for i := 0 to n - 1 do begin
    if IsNan(P[i]) then Continue;
    if Used = 0 then begin lo := P[i]; hi := P[i]; end
    else begin
      if P[i] < lo then lo := P[i];
      if P[i] > hi then hi := P[i];
    end;
    Inc(Used);
  end;
  assert(Used > 0, s + 'SetHistogram : no values');
  if hi = lo then hi := lo + 1;
  w := (hi - lo) / Bins;
  C := TVMobj.Create(1, Bins);
  H := TVMobj.Create(1, Bins);
  for b := 0 to Bins - 1 do C[0, b] := lo + (b + 0.5) * w;
  for i := 0 to n - 1 do begin
    if IsNan(P[i]) then Continue;
    b := Min(Bins - 1, Trunc((P[i] - lo) / w));
    H[0, b] := H[0, b] + 1;
  end;
  if Density then
    for b := 0 to Bins - 1 do H[0, b] := H[0, b] / (Used * w);
  SetSeriesBar(Index, AColor, AName, 1.0);
  SetSeriesData(Index, C, H);
end;

procedure TVMPlot2D.Resize;
begin
  inherited Resize;
  Invalidate;
end;

procedure Register;
begin
  {$I uvmplot2d_icon.lrs}
  RegisterComponents('newVM', [TVMPlot2D]);
end;

end.
