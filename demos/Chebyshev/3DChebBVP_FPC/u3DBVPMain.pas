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

unit u3DBVPMain;

{*******************************************************************************

     Main form of the 3DChebBVP demo: demos/Chebyshev/2DChebBVP_FPC taken
     to three dimensions. Solves

       u_xx + u_yy + u_zz = f  in the cube [-1,1]^3,  u = 0 on its faces

     by Chebyshev collocation on an (N+1)^3 grid, and draws planes through
     the solution with TVMPlot3D.

     The numerics are in ucheb3dmodel.pas (the grid, the operator, the three
     solvers and the two problems - see its header) and the 3D
     interpolation, BaryLag3D, is in uCheb.pas beside BaryLag1D/2D.

     A solution in three dimensions cannot be drawn as one surface, so the
     display is a plane through it: x, y or z = constant, chosen with the
     Plane box and moved with the slider. Each plane is the collocation
     polynomial itself, evaluated by BaryLag3D at 65 x 65 points of the
     plane (a plane is a grid with one point along one axis), and drawn as
     a height field. The height scale is fixed to the range of the whole
     solution, so the surface does not rescale as the plane moves.

     The memo reports, for the chosen N: the grid; the fast solver's times
     and the residual of its solution in the collocation equations; the
     direct Kron + LinearSolve solve of the 2D demo where its matrix is
     small enough (N <= 16), with the difference between the two; the
     matrix-free solve (the Laplacian applied through DCT1_3D, GMRES with
     a finite-difference preconditioner), its iteration count and its
     difference from the fast one; and the
     accuracy - against the exact solution for the test problem (at the
     grid points, and through BaryLag3D at 33^3 points off them), against
     N = 64 for the charges. Below that, the same accuracy figure for a
     range of N: the error falls by a roughly constant factor per step in
     N, which is spectral convergence.

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls, ExtCtrls,
  ComCtrls, newVM, uVMPlot3D, uVMLightPad, uCheb, ucheb3dmodel;

const
  DispM = 64;        // a plane is drawn at (DispM+1) x (DispM+1) points
  CheckM = 32;       // accuracy is measured on a (CheckM+1)^3 uniform grid
  RefN = 64;         // the reference order for the problem with no known solution
  DirectMaxN = 16;   // largest N the dense Kron solve is run at

type

  { TfmMain }

  TfmMain = class(TForm)
    ControlPanel: TPanel;
    WireframeCheckBox: TCheckBox;
    ShowAxesCheckBox: TCheckBox;
    LevelCurvesCheckBox: TCheckBox;
    ResetViewButton: TButton;
    ProblemLabel: TLabel;
    ProblemCombo: TComboBox;
    OrderLabel: TLabel;
    OrderCombo: TComboBox;
    PlaneLabel: TLabel;
    PlaneCombo: TComboBox;
    PlaneBar: TTrackBar;
    Memo1: TMemo;
    procedure FormCreate(Sender: TObject);
    procedure ResetViewButtonClick(Sender: TObject);
    procedure WireframeCheckBoxChange(Sender: TObject);
    procedure ShowAxesCheckBoxChange(Sender: TObject);
    procedure LevelCurvesCheckBoxChange(Sender: TObject);
    procedure ProblemChange(Sender: TObject);
    procedure PlaneChange(Sender: TObject);
  private
    FPlot: TVMPlot3D;
    FLightPad: TVMLightPad;
    FU, FNodes: TVMobj;        // the current solution and its Chebyshev points
    FReady: Boolean;
    procedure LightPadChange(Sender: TObject);
    function Problem: TProblem;
    function Order: Integer;
    procedure SolveAndReport;
    procedure ShowPlane;
  end;

var
  fmMain: TfmMain;

implementation

{$R *.lfm}

const
  Orders: array[0..6] of Integer = (8, 12, 16, 20, 24, 32, 48);
  AxisName: array[0..2] of string = ('x', 'y', 'z');

function Ms(Us: Int64): string;
begin
  Result := Format('%.2f ms', [Us/1000]);
end;

{ TfmMain }

function TfmMain.Problem: TProblem;
begin
  if ProblemCombo.ItemIndex = 1 then Result := prKnown else Result := prCharges;
end;

function TfmMain.Order: Integer;
begin
  Result := Orders[OrderCombo.ItemIndex];
end;

procedure TfmMain.FormCreate(Sender: TObject);
var
  LightLabel: TLabel;
  i: Integer;
begin
  Memo1.Font.Name := {$IF DEFINED(WINDOWS)}'Consolas'{$ELSEIF DEFINED(DARWIN)}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  Memo1.Font.Size := 9;

  FPlot := TVMPlot3D.Create(Self);
  FPlot.Parent := Self;
  FPlot.Align := alClient;
  FPlot.ZAxisTitle := 'u';
  FPlot.XAxisMin := -1;
  FPlot.XAxisMax := 1;
  FPlot.YAxisMin := -1;
  FPlot.YAxisMax := 1;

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

  OrderCombo.Items.Clear;
  for i := 0 to High(Orders) do OrderCombo.Items.Add(IntToStr(Orders[i]));
  OrderCombo.ItemIndex := 4;                      // N = 24
  ProblemCombo.ItemIndex := 0;
  PlaneCombo.ItemIndex := 2;                      // z = constant
  PlaneBar.Position := Round((ChargeZ + 1)*DispM/2);   // through the positive charge

  FReady := True;
  SolveAndReport;
  ShowPlane;
end;

procedure TfmMain.SolveAndReport;
var
  P: TProblem;
  N, n1, i: Integer;
  setupUs, solveUs, asmUs, dirUs, dctSetUs, dctUs: Int64;
  Ud, Xd, Uc, Xc, Uref, Xref, Ut, Xt, RefGrid, Check: TVMobj;
  lo, hi, e, relRes: Double;
  its: Integer;
begin
  P := Problem;
  N := Order;
  n1 := N - 1;
  Screen.Cursor := crHourGlass;
  Memo1.Lines.BeginUpdate;
  try
    ChebSolve3D(P, N, FU, FNodes, setupUs, solveUs);
    Check := OnUniform(FU, FNodes, CheckM);

    //one height scale for every plane of this solution
    MinMax(Check, lo, hi);
    FPlot.ZAxisMin := lo - 0.05*(hi - lo);
    FPlot.ZAxisMax := hi + 0.05*(hi - lo);

    Memo1.Lines.Clear;
    Memo1.Lines.Add('u_xx + u_yy + u_zz = f in [-1,1]^3');
    Memo1.Lines.Add('u = 0 on the faces');
    if P = prKnown then begin
      Memo1.Lines.Add('f = -14 pi^2 u, with the solution');
      Memo1.Lines.Add('u = sin(pi x) sin(2 pi y) sin(3 pi z)');
    end else begin
      Memo1.Lines.Add('f = -rho: two Gaussian charges, + at');
      Memo1.Lines.Add(Format('(%.2f, %.2f, %.2f), - at the opposite', [ChargeX, ChargeY, ChargeZ]));
      Memo1.Lines.Add(Format('point, radius %.2f; earthed walls', [ChargeW]));
    end;
    Memo1.Lines.Add('');
    Memo1.Lines.Add(Format('N = %d: %d^3 = %d grid points,', [N, N + 1, (N + 1)*(N + 1)*(N + 1)]));
    Memo1.Lines.Add(Format('%d^3 = %d unknowns', [n1, n1*n1*n1]));
    Memo1.Lines.Add('');
    Memo1.Lines.Add('FAST SOLVER (eigenvectors, axis by axis)');
    Memo1.Lines.Add('  set up     ' + Ms(setupUs));
    Memo1.Lines.Add('  solve      ' + Ms(solveUs));
    Memo1.Lines.Add(Format('  residual   %.1e', [Residual3D(P, FU, FNodes)]));
    Memo1.Lines.Add('');
    Memo1.Lines.Add('DIRECT (Kron + LinearSolve, as in 2D)');
    if N <= DirectMaxN then begin
      ChebSolve3DDirect(P, N, Ud, Xd, asmUs, dirUs);
      Memo1.Lines.Add(Format('  matrix     %d x %d, %.0f MB', [n1*n1*n1, n1*n1*n1, 8.0*n1*n1*n1*n1*n1*n1/1048576]));
      Memo1.Lines.Add('  assemble   ' + Ms(asmUs));
      Memo1.Lines.Add('  solve      ' + Ms(dirUs));
      Memo1.Lines.Add(Format('  differs from the fast one by %.1e', [MaxDiff(FU, Ud)]));
    end else begin
      Memo1.Lines.Add(Format('  not run: the matrix would be %d', [n1*n1*n1]));
      Memo1.Lines.Add(Format('  square, %.1f GB', [8.0*n1*n1*n1*n1*n1*n1/1073741824]));
    end;
    Memo1.Lines.Add('');
    Memo1.Lines.Add('MATRIX-FREE (3-D DCT-I applies the');
    Memo1.Lines.Add('Laplacian; GMRES, finite-difference');
    Memo1.Lines.Add('preconditioner factorised by PARDISO)');
    ChebSolve3DDCT(P, N, Uc, Xc, dctSetUs, dctUs, its, relRes);
    Memo1.Lines.Add('  factorise  ' + Ms(dctSetUs));
    Memo1.Lines.Add(Format('  solve      %s, %d iterations', [Ms(dctUs), its]));
    Memo1.Lines.Add(Format('  residual   %.1e', [Residual3D(P, Uc, Xc)]));
    Memo1.Lines.Add(Format('  differs from the fast one by %.1e', [MaxDiff(FU, Uc)]));
    Memo1.Lines.Add('');
    Memo1.Lines.Add('ACCURACY');
    if P = prKnown then begin
      RefGrid := ExactOnUniform(CheckM);
      Memo1.Lines.Add(Format('  error at the grid points    %.1e', [MaxDiff(FU, ExactOnNodes(FNodes))]));
      Memo1.Lines.Add(Format('  error through BaryLag3D at', []));
      Memo1.Lines.Add(Format('  %d^3 points off the grid     %.1e', [CheckM + 1, MaxDiff(Check, RefGrid)]));
    end else begin
      ChebSolve3D(P, RefN, Uref, Xref, asmUs, dirUs);
      RefGrid := OnUniform(Uref, Xref, CheckM);
      Memo1.Lines.Add(Format('  differs from N = %d, at %d^3', [RefN, CheckM + 1]));
      Memo1.Lines.Add(Format('  points (BaryLag3D), by       %.1e', [MaxDiff(Check, RefGrid)]));
    end;
    Memo1.Lines.Add('');
    if P = prKnown then Memo1.Lines.Add('     N  unknowns   solve ms     error')
    else Memo1.Lines.Add(Format('     N  unknowns   solve ms   diff/N=%d', [RefN]));
    for i := 0 to High(Orders) do begin
      ChebSolve3D(P, Orders[i], Ut, Xt, asmUs, dirUs);
      e := MaxDiff(OnUniform(Ut, Xt, CheckM), RefGrid);
      Memo1.Lines.Add(Format('  %4d  %8d  %9.2f   %.1e', [Orders[i], (Orders[i] - 1)*(Orders[i] - 1)*(Orders[i] - 1), dirUs/1000, e]));
    end;
  finally
    Memo1.Lines.EndUpdate;
    Screen.Cursor := crDefault;
  end;
end;

procedure TfmMain.ShowPlane;
var
  Axis: Integer;
  PlanePos: Double;
begin
  Axis := PlaneCombo.ItemIndex;
  PlanePos := -1 + 2.0*PlaneBar.Position/DispM;
  case Axis of
    0: begin FPlot.XAxisTitle := 'y'; FPlot.YAxisTitle := 'z'; end;
    1: begin FPlot.XAxisTitle := 'x'; FPlot.YAxisTitle := 'z'; end;
  else
    begin FPlot.XAxisTitle := 'x'; FPlot.YAxisTitle := 'y'; end;
  end;
  FPlot.Title := Format('N = %d: u on the plane %s = %.3f', [Order, AxisName[Axis], PlanePos]);
  FPlot.SetData(Slice(FU, FNodes, Axis, PlanePos, DispM));
end;

procedure TfmMain.ProblemChange(Sender: TObject);
begin
  if not FReady then Exit;
  SolveAndReport;
  ShowPlane;
end;

procedure TfmMain.PlaneChange(Sender: TObject);
begin
  if not FReady then Exit;
  ShowPlane;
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
