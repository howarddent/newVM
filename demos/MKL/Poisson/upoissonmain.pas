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

unit upoissonmain;

{*******************************************************************************

     Main form of the MKL/Poisson demo.

     The Poisson problem of demos/Chebyshev/2DChebBVP_FPC,

       u_xx + u_yy = 10 sin(8 x (y - 1))  on [-1,1] x [-1,1],  u = 0 on the edge,

     solved a second way - by newVMpoisson's Helmholtz2D, which is MKL's
     fast Poisson solver where MKL is present - and the two compared.

     At start-up the form
       - solves by Chebyshev collocation at N = 24 (what that demo does),
         48 and 64, and lists how far the first two are from the third.
         N = 64 is then the reference;
       - solves by finite differences on n x n grids, n = 16 .. 2048, and
         lists for each the solver's time and its largest difference from
         the reference over all its grid points (the reference being
         evaluated there by barycentric interpolation, which is exact for
         the polynomial a collocation solution is).

     What the list shows. Each doubling of n cuts the finite-difference
     difference 4-fold: second order, as it should be. Chebyshev gets
     there with far fewer unknowns (N = 24, 529 of them, is as good as
     n of several hundred) but each of its unknowns is dear - a dense
     (N-1)^2-square system - and it does not converge exponentially on
     this problem: the right-hand side is not zero at two of the corners
     where u is, which leaves weak corner singularities, and N = 24, 32,
     48 differ from N = 64 by 1e-5, 5e-7, 5e-8. So the reference is good
     to a few times 1e-8 at best, and the last row of the table (8e-7) is
     as far as this comparison can honestly be pushed. What the fast
     solver offers is size: four million points in a twentieth of a
     second, and (not shown here) Neumann and periodic edges for the
     asking.

     The surface is one of: the finite-difference solution on the chosen
     grid, the Chebyshev solution, or the difference between them. Grids
     finer than 128 are drawn at every (n/128)-th point. Rows are y and
     columns x throughout, so the plot's axes are as labelled.

     The numerics are in upoissonmodel.pas; uCheb.pas is shared with the
     Chebyshev demos (see Poisson.lpi's OtherUnitFiles).

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls,
  newVM, newVMpoisson, uVMPlot3D, uVMLightPad, hirestimer, upoissonmodel;

const
  ChebN = 24;        // the Chebyshev demo's own order
  MidN = 48;
  RefN = 64;         // the reference
  MaxDraw = 128;     // most intervals drawn each way

type

  { TfmMain }

  TfmMain = class(TForm)
    ControlPanel: TPanel;
    WireframeCheckBox: TCheckBox;
    ShowAxesCheckBox: TCheckBox;
    LevelCurvesCheckBox: TCheckBox;
    ResetViewButton: TButton;
    GridLabel: TLabel;
    GridCombo: TComboBox;
    ShowLabel: TLabel;
    ShowCombo: TComboBox;
    Memo1: TMemo;
    procedure FormCreate(Sender: TObject);
    procedure ResetViewButtonClick(Sender: TObject);
    procedure WireframeCheckBoxChange(Sender: TObject);
    procedure ShowAxesCheckBoxChange(Sender: TObject);
    procedure LevelCurvesCheckBoxChange(Sender: TObject);
    procedure SelectionChange(Sender: TObject);
  private
    FPlot: TVMPlot3D;
    FLightPad: TVMLightPad;
    FURef, FXRef: TVMobj;       // the reference Chebyshev solution and its points
    procedure LightPadChange(Sender: TObject);
    procedure Report;
    procedure ShowSurface;
  end;

var
  fmMain: TfmMain;

implementation

{$R *.lfm}

function SolverName: string;
begin
  if PoissonMKLInUse then Result := 'MKL Poisson solver'
  else Result := 'plain-Pascal solver (no MKL in this build)';
end;

function Ms(Us: Int64): string;
begin
  Result := Format('%8.2f', [Us/1000]);
end;

{ TfmMain }

procedure TfmMain.FormCreate(Sender: TObject);
var
  LightLabel: TLabel;
  n: Integer;
begin
  Memo1.Font.Name := {$IF DEFINED(WINDOWS)}'Consolas'{$ELSEIF DEFINED(DARWIN)}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  Memo1.Font.Size := 9;

  FPlot := TVMPlot3D.Create(Self);
  FPlot.Parent := Self;
  FPlot.Align := alClient;
  FPlot.XAxisTitle := 'x';
  FPlot.YAxisTitle := 'y';
  FPlot.ZAxisTitle := 'u';
  FPlot.XAxisMin := -1;
  FPlot.XAxisMax := 1;
  FPlot.YAxisMin := -1;
  FPlot.YAxisMax := 1;

  //the light pad, below the row of controls - as in the Chebyshev demo
  ControlPanel.Height := 130;
  LightLabel := TLabel.Create(Self);
  LightLabel.Parent := ControlPanel;
  LightLabel.Left := 12;
  LightLabel.Top := 44;
  LightLabel.Caption := 'Light (drag)';
  FLightPad := TVMLightPad.Create(Self);
  FLightPad.Parent := ControlPanel;
  FLightPad.Left := 110;
  FLightPad.Top := 40;
  FLightPad.OnChange := @LightPadChange;
  FPlot.LightX := FLightPad.LightX;
  FPlot.LightY := FLightPad.LightY;

  GridCombo.Items.Clear;
  n := 16;
  while n <= 2048 do begin
    GridCombo.Items.Add(Format('%d x %d', [n, n]));
    n := n*2;
  end;
  GridCombo.ItemIndex := 3;     // 128 x 128
  ShowCombo.ItemIndex := 0;

  Report;
  ShowSurface;
end;

procedure TfmMain.Report;
var
  U24, X24, U48, X48, Ufd, RefGrid: TVMobj;
  us24, us48, usRef, us: Int64;
  n, st: Integer;
  dCheb, dMid, d, prev: Double;
  line: string;
begin
  Memo1.Lines.BeginUpdate;
  try
    Memo1.Lines.Clear;
    Memo1.Lines.Add('u_xx + u_yy = 10 sin(8x(y-1))');
    Memo1.Lines.Add('on [-1,1] x [-1,1], u = 0 on the edge');
    Memo1.Lines.Add('');

    Profiler.Start;
    ChebSolve(ChebN, U24, X24);
    us24 := Profiler.Stop;
    Profiler.Start;
    ChebSolve(MidN, U48, X48);
    us48 := Profiler.Stop;
    Profiler.Start;
    ChebSolve(RefN, FURef, FXRef);
    usRef := Profiler.Stop;
    RefGrid := ChebOnGrid(FURef, FXRef, MaxDraw);
    dCheb := MaxDiff(ChebOnGrid(U24, X24, MaxDraw), RefGrid);
    dMid := MaxDiff(ChebOnGrid(U48, X48, MaxDraw), RefGrid);

    Memo1.Lines.Add('CHEBYSHEV COLLOCATION');
    Memo1.Lines.Add('(as demos/Chebyshev/2DChebBVP_FPC)');
    Memo1.Lines.Add('');
    Memo1.Lines.Add(Format('     N   unknowns  solve ms  diff from N = %d', [RefN]));
    Memo1.Lines.Add(Format('  %4d  %9d  %s  %.2e', [ChebN, Sqr(ChebN - 1), Ms(us24), dCheb]));
    Memo1.Lines.Add(Format('  %4d  %9d  %s  %.2e', [MidN, Sqr(MidN - 1), Ms(us48), dMid]));
    Memo1.Lines.Add(Format('  %4d  %9d  %s', [RefN, Sqr(RefN - 1), Ms(usRef)]));
    Memo1.Lines.Add('');
    //the Chebyshev demo's own check value: cos(pi/4) is a node when 4 divides N
    Memo1.Lines.Add('  u(0.7071, 0.7071):');
    Memo1.Lines.Add(Format('    %.10f  (N = %d)', [U24.Element[ChebN div 4, ChebN div 4], ChebN]));
    Memo1.Lines.Add(Format('    %.10f  (N = %d)', [FURef.Element[RefN div 4, RefN div 4], RefN]));
    Memo1.Lines.Add('');
    Memo1.Lines.Add('FINITE DIFFERENCES, Helmholtz2D');
    Memo1.Lines.Add('(' + SolverName + ')');
    Memo1.Lines.Add(Format('  difference from Chebyshev N = %d, largest', [RefN]));
    Memo1.Lines.Add('  over all grid points');
    Memo1.Lines.Add('');
    Memo1.Lines.Add('     n   unknowns  solve ms  max diff  ratio');
    prev := 0; d := 0;
    n := 16;
    while n <= 2048 do begin
      st := FDSolve(n, Ufd, us);
      d := MaxDiff(Ufd, ChebOnGrid(FURef, FXRef, n));
      line := Format('  %4d  %9d  %s  %.2e', [n, Sqr(n - 1), Ms(us), d]);
      if prev > 0 then line := line + Format('  %5.2f', [prev/d]);
      if st <> 0 then line := line + Format('  (status %d)', [st]);
      Memo1.Lines.Add(line);
      prev := d;
      n := n*2;
    end;
    Memo1.Lines.Add('');
    Memo1.Lines.Add('Each doubling of n divides the difference');
    Memo1.Lines.Add('by 4: second order. At that rate finite');
    Memo1.Lines.Add(Format('differences match Chebyshev N = %d (%.0e)', [ChebN, dCheb]));
    Memo1.Lines.Add(Format('at n of about %.0f.', [2048*Sqrt(d/dCheb)]));
    Memo1.Lines.Add('');
    Memo1.Lines.Add(Format('The reference is itself good only to about', []));
    Memo1.Lines.Add(Format('the N = %d row above (%.0e), so the last', [MidN, dMid]));
    Memo1.Lines.Add('row here is near the limit of the comparison.');
  finally
    Memo1.Lines.EndUpdate;
  end;
end;

procedure TfmMain.ShowSurface;
var
  n, st, stride, i: Integer;
  us: Int64;
  Ufd, Ucheb, Z: TVMobj;
begin
  n := 16 shl GridCombo.ItemIndex;
  stride := Max(1, n div MaxDraw);
  st := FDSolve(n, Ufd, us);
  Ufd := Thin(Ufd, stride);
  Ucheb := ChebOnGrid(FURef, FXRef, n div stride);
  case ShowCombo.ItemIndex of
    0: begin
         Z := Ufd;
         FPlot.Title := Format('Finite differences, %d x %d (%s): %.2f ms', [n, n, SolverName, us/1000]);
       end;
    1: begin
         Z := Ucheb;
         FPlot.Title := Format('Chebyshev collocation, N = %d', [RefN]);
       end;
  else
    begin
      Z := TVMobj.Create(Ufd.Rows, Ufd.Cols);
      for i := 0 to Ufd.Rows*Ufd.Cols - 1 do
        Z.DataPtr[i] := Ufd.DataPtr[i] - Ucheb.DataPtr[i];
      FPlot.Title := Format('Finite differences %d x %d minus Chebyshev: largest %.2e', [n, n, MaxDiff(Ufd, Ucheb)]);
    end;
  end;
  if st <> 0 then FPlot.Title := FPlot.Title + Format(' (status %d)', [st]);
  FPlot.SetData(Z);
end;

procedure TfmMain.SelectionChange(Sender: TObject);
begin
  if FPlot <> nil then ShowSurface;
end;

procedure TfmMain.LightPadChange(Sender: TObject);
begin
  FPlot.LightX := FLightPad.LightX;
  FPlot.LightY := FLightPad.LightY;
end;

procedure TfmMain.ResetViewButtonClick(Sender: TObject);
begin
  FPlot.ResetView;
end;

procedure TfmMain.WireframeCheckBoxChange(Sender: TObject);
begin
  FPlot.Wireframe := WireframeCheckBox.Checked;
end;

procedure TfmMain.ShowAxesCheckBoxChange(Sender: TObject);
begin
  FPlot.ShowAxes := ShowAxesCheckBox.Checked;
end;

procedure TfmMain.LevelCurvesCheckBoxChange(Sender: TObject);
begin
  FPlot.ShowLevelCurves := LevelCurvesCheckBox.Checked;
end;

end.
