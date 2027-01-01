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

unit uMHMain;

{*******************************************************************************

     The mentalHealthUK demo's form. Three tabs:

       UK regions                the 12 ITL1 regions
       London LSOAs              4,994 LSOAs, borough outlines and names,
                                 the mental health trusts as discs (area =
                                 beds, colour = occupancy)
       Sources                   every dataset, its publisher and period

     Each map tab is a TChoroMapView with, on its right, the measure to
     colour by, the colour scale, a note on that measure, and a memo: the
     area clicked, a table of every area, the method and its caveats.
     Everything is created in code; the .lfm holds only the form.

     COLOUR SCALES: a sequential measure runs from the smallest to the
     largest value shown; an index (UK, England or London = 1) is a
     diverging scale centred on 1, blue below and red above. With more
     than 100 areas the scale runs between the 1st and 99th percentiles,
     so a few extreme LSOAs do not wash out the rest.

     COMMAND LINE: --snapshot=<prefix> saves each map coloured by several
     measures as <prefix>_<name>.png, prints both memos and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls, ComCtrls,
  uChoroMap, uMHData;

const
  PaneCount = 2;
  pnRegions = 0;
  pnLondon = 1;

type
  TPane = record
    Map: TChoroMapView;
    Side: TPanel;
    Measure: TComboBox;
    Legend: TPaintBox;
    Note: TLabel;
    Memo: TMemo;
    cbLabels, cbOutline, cbSymbols, cbLines: TCheckBox;
    Lo, Hi: Double;          // the colour scale's ends
    Info: TMeasureInfo;
    Index: Integer;          // the measure shown
  end;

  { TForm1 }

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormDestroy(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPages: TPageControl;
    FPane: array[0..PaneCount - 1] of TPane;
    FStatus: TStatusBar;
    FSources: TMemo;
    FShown: Boolean;
    FSnapshot: string;
    procedure BuildPane(P: Integer; Tab: TTabSheet);
    procedure MeasureChange(Sender: TObject);
    procedure LayerClick(Sender: TObject);
    procedure ResetClick(Sender: TObject);
    procedure SaveClick(Sender: TObject);
    procedure LegendPaint(Sender: TObject);
    procedure AreaSelected(Sender: TObject; Area: Integer);
    procedure ApplyMeasure(P: Integer);
    procedure ShowInfo(P: Integer);
    procedure RegionInfo(L: TStrings);
    procedure LondonInfo(L: TStrings);
    procedure FillSources;
    function Value(P, M, Area: Integer): Double;
    function AreaCountOf(P: Integer): Integer;
    function ColourOf(P: Integer; V: Double): TColor;
    procedure SnapshotException(Sender: TObject; E: Exception);
    procedure RunSnapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  // London's trusts: disc colour by occupancy over this range
  TrustOccLo = 85.0;
  TrustOccHi = 95.0;

// Format has no '+' flag
function Sg(V: Double; Width: Integer): string;
begin
  result := FormatFloat('+0.00;-0.00', V);
  result := StringOfChar(' ', Width - Length(result)) + result;
end;

function PaneOf(Sender: TObject): Integer;
begin
  result := (Sender as TComponent).Tag;
end;

function TForm1.AreaCountOf(P: Integer): Integer;
begin
  if P = pnRegions then result := RegCount else result := LsoaCount;
end;

function TForm1.Value(P, M, Area: Integer): Double;
begin
  if P = pnRegions then result := RegMeasure[M, Area] else result := LsoaMeasure[M, Area];
end;

function TForm1.ColourOf(P: Integer; V: Double): TColor;
var
  t: Double;
begin
  if IsNan(V) then Exit(clNone);
  with FPane[P] do begin
    if Hi > Lo then t := (V - Lo) / (Hi - Lo) else t := 0.5;
    if Info.Scale = msDiverging then result := Ramp(DivergeStops, t)
    else
      case Info.Scheme of
        0: result := Ramp(GreensStops, t);
        1: result := Ramp(BluesStops, t);
        2: result := Ramp(OrRdStops, t);
      else
        result := Ramp(PurplesStops, t);
      end;
  end;
end;

// ---- building the form ------------------------------------------------------------

procedure TForm1.FormCreate(Sender: TObject);
var
  Tab: TTabSheet;
  i: Integer;
  Sym: array of TChoroSymbol;
begin
  InitMHData;
  FSnapshot := Application.GetOptionValue('snapshot');
  if FSnapshot <> '' then Application.OnException := @SnapshotException;

  FStatus := TStatusBar.Create(Self);
  FStatus.Parent := Self;
  FStatus.SimplePanel := True;
  FStatus.SimpleText := 'Wheel zooms, drag pans, click selects an area.';

  FPages := TPageControl.Create(Self);
  FPages.Parent := Self;
  FPages.Align := alClient;

  Tab := FPages.AddTabSheet;
  Tab.Caption := 'UK regions';
  BuildPane(pnRegions, Tab);
  with FPane[pnRegions] do begin
    Map.SetGeometry(RegPtE, RegPtN, RegRingStart, RegRingFirst);
    Map.SetLabels(RegName);
    cbOutline.Visible := False;
    cbSymbols.Visible := False;
    cbLines.Visible := False;
    for i := 0 to RegMeasureCount - 1 do Measure.Items.Add(RegMeasureInfo[RegMeasureOrder[i]].Name);
    Measure.ItemIndex := 0;
  end;

  Tab := FPages.AddTabSheet;
  Tab.Caption := 'London LSOAs';
  BuildPane(pnLondon, Tab);
  with FPane[pnLondon] do begin
    Map.SetGeometry(LsoaPtE, LsoaPtN, LsoaRingStart, LsoaRingFirst);
    Map.SetOutline(BoroughPtE, BoroughPtN, BoroughRingStart);
    Map.SetPlaceLabels(BoroughLabelE, BoroughLabelN, BoroughName);
    Map.AreaLineAlpha := 0.45;
    SetLength(Sym, TrustCount);
    for i := 0 to TrustCount - 1 do begin
      Sym[i].E := TrustE[i];
      Sym[i].N := TrustN[i];
      Sym[i].RadiusPx := 3 + 0.62 * Sqrt(TrustBeds[i]);         // area in proportion to beds
      Sym[i].Colour := Ramp(OrRdStops, (100 * TrustOccupied[i] / TrustBeds[i] - TrustOccLo) / (TrustOccHi - TrustOccLo));
      Sym[i].Caption := Format('%s  %.0f beds, %.0f %%', [TrustName[i], TrustBeds[i], 100 * TrustOccupied[i] / TrustBeds[i]]);
    end;
    Map.SetSymbols(Sym);
    cbLabels.Caption := 'Names';
    cbOutline.Caption := 'Boroughs';
    cbLines.Caption := 'LSOA lines';
    cbLines.Checked := False;
    cbSymbols.Caption := 'Trusts';
    for i := 0 to LsoaMeasureCount - 1 do Measure.Items.Add(LsoaMeasureInfo[i].Name);
    Measure.ItemIndex := 0;
  end;

  Tab := FPages.AddTabSheet;
  Tab.Caption := 'Sources';
  FSources := TMemo.Create(Self);
  FSources.Parent := Tab;
  FSources.Align := alClient;
  FSources.ReadOnly := True;
  FSources.ScrollBars := ssAutoVertical;
  FSources.WordWrap := True;
  FillSources;

  for i := 0 to PaneCount - 1 do ApplyMeasure(i);
  FPages.ActivePageIndex := 0;
end;

procedure TForm1.FormDestroy(Sender: TObject);
begin
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if FShown then Exit;
  FShown := True;
  if FSnapshot <> '' then Application.QueueAsyncCall(@RunSnapshot, 0);
end;

procedure TForm1.BuildPane(P: Integer; Tab: TTabSheet);
var
  Row: TPanel;
  B: TButton;

  function Check(const ACaption: string): TCheckBox;
  begin
    result := TCheckBox.Create(Self);
    result.Parent := Row;
    result.Align := alLeft;
    result.BorderSpacing.Right := 12;
    result.Caption := ACaption;
    result.Checked := True;
    result.Tag := P;
    result.OnClick := @LayerClick;
  end;

begin
  with FPane[P] do begin
    Side := TPanel.Create(Self);
    Side.Parent := Tab;
    Side.Align := alRight;
    Side.Width := 560;
    Side.BevelOuter := bvNone;
    Side.BorderSpacing.Around := 4;

    Map := TChoroMapView.Create(Self);
    Map.Parent := Tab;
    Map.Align := alClient;
    Map.Tag := P;
    Map.OnSelect := @AreaSelected;

    // alTop controls stack in creation order when each is given a larger Top
    Measure := TComboBox.Create(Self);
    Measure.Parent := Side;
    Measure.Align := alTop;
    Measure.Top := 0;
    Measure.Style := csDropDownList;
    Measure.DropDownCount := 20;
    Measure.Tag := P;
    Measure.OnChange := @MeasureChange;

    Row := TPanel.Create(Self);
    Row.Parent := Side;
    Row.Align := alTop;
    Row.Top := 40;
    Row.Height := 30;
    Row.BevelOuter := bvNone;
    Row.BorderSpacing.Top := 4;
    cbLabels := Check('Names');
    cbOutline := Check('Outlines');
    cbSymbols := Check('Symbols');
    cbLines := Check('Lines');
    B := TButton.Create(Self);
    B.Parent := Row;
    B.Align := alRight;
    B.Width := 90;
    B.Caption := 'Save PNG';
    B.Tag := P;
    B.OnClick := @SaveClick;
    B := TButton.Create(Self);
    B.Parent := Row;
    B.Align := alRight;
    B.Width := 90;
    B.BorderSpacing.Right := 4;
    B.Caption := 'Whole map';
    B.Tag := P;
    B.OnClick := @ResetClick;

    Legend := TPaintBox.Create(Self);
    Legend.Parent := Side;
    Legend.Align := alTop;
    Legend.Top := 80;
    Legend.Height := 78;
    Legend.Tag := P;
    Legend.OnPaint := @LegendPaint;

    Note := TLabel.Create(Self);
    Note.Parent := Side;
    Note.Align := alTop;
    Note.Top := 170;
    Note.WordWrap := True;
    Note.AutoSize := True;
    Note.BorderSpacing.Bottom := 4;

    Memo := TMemo.Create(Self);
    Memo.Parent := Side;
    Memo.Align := alClient;
    Memo.ReadOnly := True;
    Memo.ScrollBars := ssAutoBoth;
    Memo.WordWrap := False;
    //'Monospace' is a fontconfig alias on Linux; macOS has no font of that
    //name and falls back to a proportional one, so the tables lose their columns
    Memo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
    Memo.Font.Size := 9;
  end;
end;

// ---- events ----------------------------------------------------------------------

procedure TForm1.MeasureChange(Sender: TObject);
begin
  ApplyMeasure(PaneOf(Sender));
end;

procedure TForm1.LayerClick(Sender: TObject);
begin
  with FPane[PaneOf(Sender)] do begin
    Map.ShowLabels := cbLabels.Checked;
    Map.ShowOutline := cbOutline.Checked;
    Map.ShowSymbols := cbSymbols.Checked;
    Map.ShowAreaLines := cbLines.Checked;
  end;
end;

procedure TForm1.ResetClick(Sender: TObject);
begin
  FPane[PaneOf(Sender)].Map.ResetView;
end;

procedure TForm1.SaveClick(Sender: TObject);
var
  Dlg: TSaveDialog;
begin
  Dlg := TSaveDialog.Create(Self);
  try
    Dlg.Filter := 'PNG image|*.png';
    Dlg.DefaultExt := 'png';
    Dlg.FileName := 'mentalHealthUK.png';
    if Dlg.Execute then
      if not FPane[PaneOf(Sender)].Map.SaveToPNG(Dlg.FileName) then ShowMessage('Could not save ' + Dlg.FileName);
  finally
    Dlg.Free;
  end;
end;

procedure TForm1.AreaSelected(Sender: TObject; Area: Integer);
var
  P: Integer;
begin
  P := PaneOf(Sender);
  ShowInfo(P);
  with FPane[P] do
    if Area < 0 then FStatus.SimpleText := 'Wheel zooms, drag pans, click selects an area.'
    else if P = pnRegions then
      FStatus.SimpleText := Format('%s: %s %s', [RegName[Area], FormatMeasure(Info, Value(P, Index, Area)), Info.Units])
    else
      FStatus.SimpleText := Format('%s (%s, %s ICB): %s %s', [LsoaName[Area], LsoaCode[Area], IcbName[LsoaIcb[Area]],
        FormatMeasure(Info, Value(P, Index, Area)), Info.Units]);
end;

// the measure's colour scale and each area's colour
procedure TForm1.ApplyMeasure(P: Integer);
var
  i, n, m: Integer;
  v, d: Double;
  C: array of TColor;
  Vals: array of Double;

  procedure Sort(L, R: Integer);
  var
    a, b: Integer;
    pv, t: Double;
  begin
    a := L; b := R;
    pv := Vals[(L + R) div 2];
    repeat
      while Vals[a] < pv do Inc(a);
      while Vals[b] > pv do Dec(b);
      if a <= b then begin
        t := Vals[a]; Vals[a] := Vals[b]; Vals[b] := t;
        Inc(a); Dec(b);
      end;
    until a > b;
    if L < b then Sort(L, b);
    if a < R then Sort(a, R);
  end;

begin
  with FPane[P] do begin
    if P = pnRegions then begin
      Index := RegMeasureOrder[Measure.ItemIndex];
      Info := RegMeasureInfo[Index];
    end
    else begin
      Index := Measure.ItemIndex;
      Info := LsoaMeasureInfo[Index];
    end;
    n := AreaCountOf(P);
    SetLength(Vals, n);
    m := 0;
    for i := 0 to n - 1 do begin
      v := Value(P, Index, i);
      if IsNan(v) then Continue;
      Vals[m] := v;
      Inc(m);
    end;
    if m > 1 then Sort(0, m - 1);
    if m = 0 then begin
      Lo := 0; Hi := 1;
    end
    else if m > 100 then begin                   // 1st to 99th percentile
      Lo := Vals[m div 100];
      Hi := Vals[m - 1 - m div 100];
    end
    else begin
      Lo := Vals[0];
      Hi := Vals[m - 1];
    end;
    if Info.Scale = msDiverging then begin       // centred on 1
      d := Max(0.05, Max(Hi - 1, 1 - Lo));
      Lo := 1 - d;
      Hi := 1 + d;
    end
    else if Hi - Lo < 1e-9 then begin            // every area the same
      Lo := Lo - 1;
      Hi := Hi + 1;
    end;
    SetLength(C, n);
    for i := 0 to n - 1 do C[i] := ColourOf(P, Value(P, Index, i));
    Map.SetColours(C);
    if m > 100 then Note.Caption := Info.Note + ' Colours run from the 1st to the 99th percentile.'
    else Note.Caption := Info.Note;
    Legend.Invalidate;
  end;
  ShowInfo(P);
end;

procedure TForm1.LegendPaint(Sender: TObject);
const
  BarX = 10;
  BarH = 18;
  Ticks = 5;
var
  P, x, k, BarW: Integer;
  cv: TCanvas;
  v: Double;
  lab: string;
begin
  P := PaneOf(Sender);
  with FPane[P] do begin
    cv := Legend.Canvas;
    cv.Brush.Color := clForm;
    cv.FillRect(0, 0, Legend.Width, Legend.Height);
    cv.Font.Color := clWindowText;
    cv.Brush.Style := bsClear;
    cv.TextOut(BarX, 2, Info.Units);
    BarW := Legend.Width - 2 * BarX - 120;
    for x := 0 to BarW - 1 do begin
      cv.Pen.Color := ColourOf(P, Lo + (Hi - Lo) * x / (BarW - 1));
      cv.Line(BarX + x, 24, BarX + x, 24 + BarH);
    end;
    cv.Pen.Color := clBlack;
    cv.Brush.Style := bsClear;
    cv.Rectangle(BarX, 24, BarX + BarW, 24 + BarH);
    for k := 0 to Ticks - 1 do begin
      v := Lo + (Hi - Lo) * k / (Ticks - 1);
      x := BarX + Round((BarW - 1) * k / (Ticks - 1));
      cv.Line(x, 24 + BarH, x, 24 + BarH + 4);
      lab := FormatMeasure(Info, v);
      cv.TextOut(EnsureRange(x - cv.TextWidth(lab) div 2, 0, Legend.Width - cv.TextWidth(lab)), 24 + BarH + 6, lab);
    end;
    // no data
    cv.Brush.Style := bsSolid;
    cv.Brush.Color := clNoData;
    cv.Rectangle(BarX + BarW + 24, 24, BarX + BarW + 48, 24 + BarH);
    cv.Brush.Style := bsClear;
    cv.TextOut(BarX + BarW + 54, 24 + (BarH - cv.TextHeight('n')) div 2, 'no data');
  end;
end;

// ---- the memos ---------------------------------------------------------------------

procedure TForm1.ShowInfo(P: Integer);
var
  L: TStringList;
begin
  L := TStringList.Create;
  try
    if P = pnRegions then RegionInfo(L) else LondonInfo(L);
    FPane[P].Memo.Lines.Assign(L);
    FPane[P].Memo.SelStart := 0;
  finally
    L.Free;
  end;
end;

procedure TForm1.RegionInfo(L: TStrings);
var
  i, j, s: Integer;
  ukNeedHead: Double;
begin
  s := FPane[pnRegions].Map.Selected;
  if s >= 0 then begin
    L.Add(UpperCase(RegName[s]) + '  (' + RegCode[s] + ')');
    L.Add(Format('  population (%s)              %s', [RegPopYear, FormatFloat('#,##0', RegPop[s])]));
    L.Add(Format('  mental health spend (%s)  GBP %s million', [RegSpendYear[s], FormatFloat('#,##0', RegSpend[s] / 1e6)]));
    L.Add(Format('    a head                         GBP %.0f   (UK %.0f)', [RegMeasure[rmSpendHead, s], UKSpend / UKPop]));
    L.Add(Format('    a need-weighted head           GBP %.0f', [RegMeasure[rmSpendNeedHead, s]]));
    L.Add(Format('  mental illness beds (%s)  %s', [RegBedsYear[s], FormatFloat('#,##0', RegBeds[s])]));
    L.Add(Format('    per 100,000                    %.1f   (UK %.1f)', [RegMeasure[rmBeds100k, s], UKBeds / UKPop * 1e5]));
    L.Add(Format('    occupied                       %.1f %%  (UK %.1f %%)', [RegMeasure[rmOccupancy, s], 100 * UKOccupied / UKBeds]));
    L.Add(Format('  need index, socio-economic       %.3f', [RegNeed[s]]));
    if not IsNan(RegNhsNeed[s]) then
      L.Add(Format('  need index, NHS England          %.3f  (England = 1)', [RegNhsNeed[s]]));
    L.Add(Format('  funding against need             %.2f', [RegMeasure[rmSpendVsNeed, s]]));
    L.Add(Format('  beds against need                %.2f', [RegMeasure[rmBedsVsNeed, s]]));
    L.Add('  factors (z-score against the 12 regions):');
    L.Add(Format('    unemployment                   %5.1f %%   (%s)', [RegUnemp[s], Sg(RegZ[s, 0], 5)]));
    L.Add(Format('    long-term sick, 16-64          %5.2f %%   (%s)', [RegLtSick[s], Sg(RegZ[s, 1], 5)]));
    L.Add(Format('    claimant rate                  %5.1f %%   (%s)', [RegClaim[s], Sg(RegZ[s, 2], 5)]));
    L.Add(Format('    household income a head    GBP %s   (%s)', [FormatFloat('#,##0', RegGdhi[s]), Sg(RegZ[s, 3], 5)]));
    L.Add(Format('    children in low income         %5.1f %%   (%s)', [RegChildPov[s], Sg(RegZ[s, 4], 5)]));
    L.Add(Format('  high anxiety %.1f %%;  suicide rate %.1f per 100,000', [RegAnxiety[s], RegSuicide[s]]));
    L.Add('');
  end;

  L.Add('FUNDING, BEDS, OCCUPANCY AND NEED BY REGION');
  L.Add('                          spend   beds per           need  spend /  beds /');
  L.Add('                         a head    100,000  occup.  index     need    need');
  for i := 0 to RegCount - 1 do
    L.Add(Format('%-24s %6.0f   %7.1f  %5.1f %%  %5.3f   %5.2f   %5.2f', [RegName[i], RegMeasure[rmSpendHead, i],
      RegMeasure[rmBeds100k, i], RegMeasure[rmOccupancy, i], RegNeed[i], RegMeasure[rmSpendVsNeed, i],
      RegMeasure[rmBedsVsNeed, i]]));
  ukNeedHead := UKSpend / UKPop;
  L.Add(Format('%-24s %6.0f   %7.1f  %5.1f %%  %5.3f   %5.2f   %5.2f', ['United Kingdom', ukNeedHead,
    UKBeds / UKPop * 1e5, 100 * UKOccupied / UKBeds, 1.0, 1.0, 1.0]));
  L.Add('');
  L.Add('THE FOUR NATIONS ARE NOT ON ONE DEFINITION');
  L.Add('  England   2025/26 outturn by ICB, shared out to the regions by where');
  L.Add('            each ICB''s residents live. Includes learning disability and');
  L.Add('            dementia. The 42 ICB rows total GBP ' + FormatFloat('0.00', EngSpendIcbRows / 1e9) + ' bn; the same file''s');
  L.Add('            front sheet gives "local spend" of GBP ' + FormatFloat('0.00', EngSpendFrontLocal / 1e9) + ' bn and GBP ' + FormatFloat('0.00', EngSpendFrontSpecialised / 1e9) + ' bn');
  L.Add('            of specialised commissioning. The file does not explain the');
  L.Add('            difference; the ICB rows may include delegated specialised');
  L.Add('            services.');
  L.Add('  Scotland  2024/25 NHS board net expenditure. No GP services or');
  L.Add('            prescribing, no learning disability.');
  L.Add('  Wales     2023-24 programme budget, "Mental health problems".');
  L.Add('  N Ireland a rounded 2024/25 BUDGET (about GBP 403 million), which');
  L.Add('            includes social care. No outturn is published. Its beds');
  L.Add('            leave out old-age psychiatry.');
  L.Add('  Beds are NHS providers'' only: independent-sector beds, which the NHS');
  L.Add('  also buys, are in none of the four counts. England''s count has ' + IntToStr(EngTrustCount));
  L.Add('  trusts and lacks South London and Maudsley NHS FT, which is not in');
  L.Add('  the returns (' + FormatFloat('0', SlamLastBeds) + ' beds when it last reported, in early 2015).');
  L.Add('');
  L.Add('THE SOCIO-ECONOMIC NEED INDEX');
  L.Add('  Five factors, each a z-score over the 12 regions, averaged with');
  L.Add('  equal weight (household income reversed), then put on NHS England''s');
  L.Add('  scale by a straight-line fit to its mental health need index for');
  L.Add('  the nine English regions:');
  L.Add(Format('      need = %.3f + %.3f x average z-score', [RegFitA, RegFitK]));
  L.Add(Format('  correlation over the nine English regions %.2f (9 points).', [RegFitR]));
  L.Add('  Divided by its population-weighted mean, so the UK is 1.');
  L.Add('  It is an illustration, not an allocation formula.');
  L.Add('');
  L.Add('  z-scores                  unemp lt sick  claim income  child   NHS need');
  for i := 0 to RegCount - 1 do begin
    L.Add(Format('  %-24s', [RegName[i]]));
    for j := 0 to RegFactorCount - 1 do L[L.Count - 1] := L[L.Count - 1] + ' ' + Sg(RegZ[i, j], 6);
    if IsNan(RegNhsNeed[i]) then L[L.Count - 1] := L[L.Count - 1] + '        -'
    else L[L.Count - 1] := L[L.Count - 1] + Format('    %5.3f', [RegNhsNeed[i]]);
  end;
  L.Add('');
  L.Add('  Funding (or beds) against need = the region''s share of the UK''s');
  L.Add('  spend (beds) over its share of population x need index.');
end;

procedure TForm1.LondonInfo(L: TStrings);
var
  i, j, k, s, b, t: Integer;
  Order: array[0..BoroughCount - 1] of Integer;
begin
  s := FPane[pnLondon].Map.Selected;
  if s >= 0 then begin
    k := LsoaIcb[s];
    L.Add(Format('%s   (%s)', [UpperCase(LsoaName[s]), LsoaCode[s]]));
    L.Add(Format('  borough %s;  %s ICB', [BoroughName[LsoaBorough[s]], IcbName[k]]));
    L.Add(Format('  residents (mid-2022)              %s', [FormatFloat('#,##0', LsoaPop[s])]));
    L.Add(Format('  registered with a GP (%s)  %s', [GpExtract, FormatFloat('#,##0', LsoaRegistered[s])]));
    L.Add(Format('  need index, modelled              %.3f  (London %.3f)', [LsoaModelNeed[s], LondonModelNeed]));
    L.Add(Format('  need index, through GP lists      %.3f  (London %.3f)', [LsoaNhsNeed[s], LondonNhsNeed]));
    L.Add(Format('  ICB spend a registered patient    GBP %.0f  (London %.0f)', [LsoaMeasure[lmSpendPatient, s], LondonSpendPatient]));
    L.Add(Format('  funding against need              %.2f', [LsoaMeasure[lmSpendVsNeed, s]]));
    L.Add('  Indices of Deprivation 2025 (London, England):');
    for j := 0 to IodCount - 1 do
      L.Add(Format('    %-26s %8.3f  (%.3f, %.3f)', [IodName[j], LsoaIod[s * IodCount + j], LondonIod[j], EnglandIod[j]]));
    L.Add('');
  end;

  // boroughs, highest modelled need first
  for b := 0 to BoroughCount - 1 do Order[b] := b;
  for i := 1 to BoroughCount - 1 do begin
    t := Order[i];
    j := i - 1;
    while (j >= 0) and (BoroughModelNeed[Order[j]] < BoroughModelNeed[t]) do begin
      Order[j + 1] := Order[j];
      Dec(j);
    end;
    Order[j + 1] := t;
  end;
  L.Add('NEED BY BOROUGH (population-weighted means of the LSOAs)');
  L.Add('                                           need     need, GP     IMD');
  L.Add('                        LSOAs  residents  modelled     lists    score');
  for i := 0 to BoroughCount - 1 do begin
    b := Order[i];
    L.Add(Format('  %-22s %4d  %9s    %5.3f     %5.3f    %5.1f', [BoroughName[b], BoroughLsoas[b],
      FormatFloat('#,##0', BoroughPop[b]), BoroughModelNeed[b], BoroughNhsNeed[b], BoroughImd[b]]));
  end;
  L.Add(Format('  %-22s %4d  %9s    %5.3f     %5.3f    %5.1f', ['London', LsoaCount, FormatFloat('#,##0', LondonPop),
    LondonModelNeed, LondonNhsNeed, LondonIod[0]]));
  L.Add('');
  L.Add('FUNDING AND NEED BY ICB (2025/26)');
  L.Add('                          spend  registered  GBP a    NHS need');
  L.Add('                       GBP mill.   patients  patient    index');
  for k := 0 to IcbCount - 1 do
    L.Add(Format('  %-21s %8.0f  %10s  %6.0f     %5.3f', [IcbName[k], IcbSpend[k] / 1e6,
      FormatFloat('#,##0', IcbRegistered[k]), IcbSpend[k] / IcbRegistered[k], IcbNhsNeed[k]]));
  L.Add(Format('  %-21s %8s  %10s  %6.0f     %5.3f', ['London', '', '', LondonSpendPatient, LondonNhsNeed]));
  L.Add('  Spend is published by ICB and no finer: an LSOA''s funding is its');
  L.Add('  ICB''s average. North West and North Central London merged in');
  L.Add('  April 2026.');
  L.Add('');
  L.Add('MENTAL ILLNESS BEDS BY TRUST (Oct 2025 - Sep 2026 average)');
  L.Add('                                          beds  occupied  ICB (2026)');
  for i := 0 to TrustCount - 1 do
    L.Add(Format('  %-38s %5.0f   %5.1f %%  %s', [Copy(TrustName[i], 1, 38), TrustBeds[i],
      100 * TrustOccupied[i] / TrustBeds[i], Icb26Name[TrustIcb26[i]]]));
  for k := 0 to Icb26Count - 1 do
    L.Add(Format('  %-38s %5.0f   %5.1f %%  %.1f per 100,000', [Icb26Name[k] + ' ICB', Icb26Beds[k],
      100 * Icb26Occupied[k] / Icb26Beds[k], Icb26Beds[k] / Icb26Pop[k] * 1e5]));
  L.Add('  South London and Maudsley NHS FT (Lambeth, Southwark, Lewisham,');
  L.Add('  Croydon) is NOT in these returns: it last reported in early 2015,');
  L.Add('  with ' + FormatFloat('0', SlamLastBeds) + ' beds. South East London''s beds are therefore well short.');
  L.Add('  A trust is drawn at its headquarters and counted under one ICB, but');
  L.Add('  its wards and patients are spread wider: East London, North East');
  L.Add('  London and Central and North West London also run services outside');
  L.Add('  London. Oxleas''s headquarters is just inside Kent; it is counted');
  L.Add('  under South East London, which it serves.');
  L.Add('');
  L.Add('WHAT IS PUBLISHED BY LSOA, AND WHAT IS NOT');
  L.Add('  By LSOA: population, the Indices of Deprivation, and how many');
  L.Add('  residents are registered with each GP practice.');
  L.Add('  By GP practice: NHS England''s mental health need index. The map');
  L.Add('  "through GP lists" gives each LSOA the mean index of the practices');
  L.Add('  its residents use, so neighbours sharing practices look alike.');
  L.Add('  By ICB: spend. By trust: beds and occupancy.');
  L.Add('');
  L.Add('THE MODELLED NEED INDEX');
  L.Add(Format('  NHS England''s index for %d London practices, regressed on six', [PracCount]));
  L.Add('  Indices of Deprivation 2025 domain scores of the LSOAs their');
  L.Add('  patients live in (patient-weighted), weighted by list size');
  L.Add('  (LeastSquares, newVMlapack):');
  L.Add(Format('    intercept                  %9.4f', [ModelCoef[0]]));
  for j := 0 to ModelDomainCount - 1 do
    L.Add(Format('    %-26s %9.4f', [IodName[ModelDomain[j]], ModelCoef[j + 1]]));
  L.Add(Format('  R-squared %.2f across practices. Applied to each LSOA''s own', [ModelR2]));
  L.Add('  scores. Health and disability is left out because it contains a');
  L.Add('  mental health indicator. Fitted on practice averages and applied');
  L.Add('  to single LSOAs, whose scores range more widely: the extremes are');
  L.Add('  extrapolation.');
end;

procedure TForm1.FillSources;
var
  i: Integer;
  L: TStringList;
begin
  L := TStringList.Create;
  try
    L.Add('SOURCES');
    L.Add('');
    L.Add('Every figure is compiled in from a published file by make_mh_data.py; nothing is estimated except where a measure is marked "modelled". Retrieved 31 December 2026.');
    L.Add('');
    for i := 0 to High(Sources) do begin
      L.Add(Format('%d. %s', [i + 1, Sources[i].Name]));
      L.Add('    ' + Sources[i].Publisher + '. ' + Sources[i].Period + '.');
      L.Add('    ' + Sources[i].Used);
      L.Add('    ' + Sources[i].Url);
      L.Add('');
    end;
    L.Add('WHAT TO KEEP IN MIND');
    L.Add('');
    L.Add('- Spend: the four nations publish on different definitions and for different years. Northern Ireland''s figure is a budget. Compare England''s regions with each other; treat the other three as indicative.');
    L.Add('- England''s regional figures are ICB and trust figures shared out, not published regional figures: an ICB''s spend follows where its residents live, and a trust''s beds follow the ICB that lists it.');
    L.Add('- Beds are NHS providers'' only. South London and Maudsley NHS FT is missing from England''s returns.');
    L.Add('- Occupancy in Northern Ireland counts escalation spaces as occupied.');
    L.Add('- Both need indices made here are illustrations of a method. NHS England''s own index is shown beside them.');
    L.Add('- In London only deprivation and population are published by LSOA. Need by LSOA is carried from GP practices or modelled; funding is the ICB''s average.');
    FSources.Lines.Assign(L);
  finally
    L.Free;
  end;
end;

// ---- --snapshot ---------------------------------------------------------------------

procedure TForm1.SnapshotException(Sender: TObject; E: Exception);
begin
  WriteLn(StdErr, 'error: ', E.ClassName, ': ', E.Message);
  Halt(2);
end;

procedure TForm1.RunSnapshot(Data: PtrInt);

  procedure Save(P, Item: Integer; const Suffix: string);
  var
    F: string;
  begin
    FPane[P].Measure.ItemIndex := Item;
    ApplyMeasure(P);
    Application.ProcessMessages;
    F := FSnapshot + '_' + Suffix + '.png';
    if FPane[P].Map.SaveToPNG(F) then WriteLn('saved ', F)
    else begin
      WriteLn(StdErr, 'could not save ', F);
      ExitCode := 1;
    end;
  end;

begin
  FPages.ActivePageIndex := pnRegions;
  Application.ProcessMessages;
  Save(pnRegions, 0, 'uk_spend');
  Save(pnRegions, 2, 'uk_spend_vs_need');
  Save(pnRegions, 3, 'uk_beds');
  Save(pnRegions, 5, 'uk_occupancy');
  Save(pnRegions, 6, 'uk_need');
  FPane[pnRegions].Map.Selected := 6;
  ShowInfo(pnRegions);
  Application.ProcessMessages;
  with GetFormImage do
    try
      SaveToFile(FSnapshot + '_uk_window.bmp');
    finally
      Free;
    end;
  WriteLn(FPane[pnRegions].Memo.Lines.Text);

  FPages.ActivePageIndex := pnLondon;
  Application.ProcessMessages;
  Save(pnLondon, lmModelNeed, 'london_model_need');
  Save(pnLondon, lmNhsNeed, 'london_nhs_need');
  Save(pnLondon, lmSpendPatient, 'london_spend');
  Save(pnLondon, lmSpendVsNeed, 'london_spend_vs_need');
  Save(pnLondon, lmIod0, 'london_imd');
  FPane[pnLondon].cbLines.Checked := True;
  FPane[pnLondon].Map.SetView(531000, 180500, 6);
  Save(pnLondon, lmModelNeed, 'london_zoom');
  FPane[pnLondon].cbLines.Checked := False;
  FPane[pnLondon].Map.ResetView;
  FPane[pnLondon].Measure.ItemIndex := lmModelNeed;
  ApplyMeasure(pnLondon);
  FPane[pnLondon].Map.Selected := FPane[pnLondon].Map.AreaAt(531000, 180500);
  ShowInfo(pnLondon);
  Application.ProcessMessages;
  with GetFormImage do
    try
      SaveToFile(FSnapshot + '_london_window.bmp');
    finally
      Free;
    end;
  WriteLn(FPane[pnLondon].Memo.Lines.Text);
  Application.Terminate;
end;

end.
