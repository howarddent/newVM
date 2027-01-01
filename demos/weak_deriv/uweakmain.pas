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

unit uweakmain;

{*******************************************************************************

     Demo: the weak derivative of a discontinuous function, evaluated
     with a set of bump test functions.

     WEAK DERIVATIVE. v is the weak derivative of u on an interval when

         integral u phi' dx  =  - integral v phi dx

     for every test function phi: infinitely differentiable and zero
     near the ends. It is integration by parts with the boundary terms
     gone, and it needs no derivative of u. A rectangular pulse has no
     ordinary derivative at its two edges, but the left-hand side exists
     for it all the same.

     TEST FUNCTIONS. The bump of demos/BumpFunction,

         b(t) = exp(1 - 1/(1 - t^2))  for |t| < 1,  0 otherwise,

     shifted to a centre a, narrowed to a half-width h and scaled to
     unit area:

         phi_a(x) = b((x - a)/h) / (c h),      c = integral of b = 1.2069

     There is one for every grid point a whose bump fits in the domain.
     Testing u against phi_a gives one number,

         v_h(a) = - integral u(x) phi_a'(x) dx,

     which is the weak derivative averaged over a - h .. a + h with
     weight phi_a. As h -> 0 it tends to the weak derivative where that
     is an ordinary function.

     HOW IT IS COMPUTED. x is a uniform grid of 1601 points on -2 .. 2
     (step 0.0025). Row i of the matrix DPhi holds phi_a'(x_j) dx for the
     i-th centre, row i of Phi holds phi_a(x_j) dx, and with u as a
     column

         v_h = -MatMult(DPhi, u)          the weak derivative
         u_h =  MatMult(Phi, u)           u averaged the same way

     so each row is one test function and the product is the trapezium
     rule for all of them at once. (A bump and all its derivatives are 0
     at the ends of its support, where the trapezium rule's error terms
     live; an edge of the pulse on a grid point is given the mid value.)

     The rule's error at an edge of the pulse is of order dx^2/h^3
     (1e-4, 1e-3, 9e-3 at h = 0.4, 0.2, 0.1, on peaks of 2, 4 and 8), so
     a narrower test function needs a finer grid.

     SECOND WEAK DERIVATIVE (the third list). Integrating by parts
     twice puts both derivatives on the test function:

         v_h(a) = + integral u(x) phi_a''(x) dx

     and everything else is the same with b'' for b' and 1/h^2 for 1/h.
     The pulse gives phi'(a + 1/2) - phi'(a - 1/2), a doublet at each
     edge (the derivative of a delta function: area 0, first moment -1,
     size 1/h^2). The triangle, whose slope jumps by 1, -2 and 1, gives
     the test function's own shape at each corner with those areas: the
     delta functions the pulse gave at first order. The sine gives
     -pi^2 sin(pi x).

     OTHER TEST FUNCTIONS (the second list). b can instead be
       (1 - t^2)^4                    a polynomial: Gauss and
                                      Clenshaw-Curtis integrate it with
                                      a handful of nodes, where the bump,
                                      not analytic at -1 and 1, needs 80
       (1 - t^2)^4 (1 - 13 t^2/3)     the same with its second moment
                                      removed, so that where u is smooth
                                      v_h differs from u' by a multiple
                                      of h^4, not h^2. It has to go
                                      negative to do it (|t| > 0.48).
     Neither is infinitely differentiable at -1 and 1: three derivatives
     vanish there. A first weak derivative needs only b = 0 at the ends,
     for the integration by parts; a k-th needs k - 1 derivatives 0 too.

     OTHER QUADRATURE RULES, for comparison (the "Quadrature" list).
     With t = (x - a)/h the integral is over -1 .. 1 whatever a and h,

         v_h(a) = -(1/(c h)) integral u(a + h t) b'(t) dt,

     so one set of nodes t_k and weights w_k serves every test function:
       Gauss-Legendre    n nodes (GaussLegendre, Newton's method on the
                         Legendre polynomial)
       Clenshaw-Curtis   the n + 1 Chebyshev points cos(pi k/n) and
                         their weights, from TCheb in
                         ../Chebyshev/NormalIntegration/uCheb.pas
     u is sampled at a + h t_k (a matrix, one row a centre) and v_h is
     that matrix times the column -w_k b'(t_k)/(c h): again one MatMult.
     u has to be a formula for this: the points are not grid points.
     Both rules assume a smooth integrand, so across an edge of the
     pulse they are no better than 1/n. "Split at edges and corners"
     integrates each smooth piece separately (the rule mapped to the
     piece), which needs the edges' positions to be known.
     The memo gives every rule's largest error for each h, against the
     exact form for the pulse and against split Gauss-Legendre with 400
     nodes otherwise.

     WHAT IT SHOWS, for three half-widths h, h/2, h/4:
       Rectangular pulse  the weak derivative is not a function: it is
                          a delta function at the rising edge and minus
                          one at the falling edge. v_h is exactly
                          phi(a + 1/2) - phi(a - 1/2), a bump at each
                          edge of height 1/(c h) and area 1 whatever h
                          is. Halving h doubles the height.
       Triangular pulse   continuous with three corners; the weak
                          derivative is a step function, 1, -1 and 0,
                          and v_h is that with each step spread over 2h.
       Sine               smooth; v_h tends to pi cos(pi x), with an
                          error that falls as h^2.

     Top plot: u, u_h for the widest h, and every (2h/dx)-th test
     function of that width, drawn at a quarter of the plot's height.
     Bottom plot: v_h for the three widths, and the ordinary derivative
     where there is one. The memo gives the figures.

     COMMAND LINE: --func=<0..2>, --test=<0..2>, --order=<1|2>,
     --h=<0|1> (0.4 or 0.2),
     --quad=<0..2> (trapezium, Gauss, Clenshaw-Curtis), --nodes=<0..3>
     (20, 40, 80, 160), --split,
     --snapshot=<prefix> saves <prefix>_u.png and <prefix>_deriv.png,
     prints the memo and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, ExtCtrls, StdCtrls,
  newVM, uVMPlot2D, uCheb;

type
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
  private
    FPlotU, FPlotD: TVMPlot2D;
    FLeft, FRight: TPanel;
    FFunc, FTest, FOrder, FWidth, FQuad, FNodes: TComboBox;
    FSplit: TCheckBox;
    FMemo: TMemo;
    procedure ControlChange(Sender: TObject);
    procedure RightResize(Sender: TObject);
    procedure Replot;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  XMin = -2.0;
  Dx   = 0.0025;
  M    = 1601;                       { grid points, -2 .. 2 }
  NWidths = 3;
  WidthColour: array[0..NWidths - 1] of TColor = (clRed, clGreen, clBlue);
  FuncName: array[0..2] of string =
    ('Rectangular pulse', 'Triangular pulse', 'Sine');
  QuadName: array[0..2] of string =
    ('Trapezium rule on the grid', 'Gauss-Legendre', 'Clenshaw-Curtis (Chebyshev)');
  NodeChoice: array[0..3] of Integer = (20, 40, 80, 160);
  RefNodes = 400;
  { where u is not smooth }
  KinkCount: array[0..2] of Integer = (2, 3, 0);
  Kink: array[0..2, 0..2] of Double = ((-0.5, 0.5, 0), (-1, 0, 1), (0, 0, 0));

  TestName: array[0..2] of string =
    ('Bump  exp(1 - 1/(1 - t^2))', 'Polynomial  (1 - t^2)^4',
     'Fourth order  (1 - t^2)^4 (1 - 13 t^2/3)');
  { (1 - t^2)^4 (1 - k t^2) has no second moment when k = 13/3: the
    moments of (1 - t^2)^4 are 256/315 times 1, 1/11, 3/143 }
  PolyK = 13 / 3;

var
  TestKind: Integer = 0;             { which test function, see TestName }
  Order: Integer = 1;                { which weak derivative, 1 or 2 }
  BumpArea: Double;                  { c, the integral of b over -1 .. 1 }
  BumpIntegral: Double;              { c for the bump itself }

{ The test function's shape b on -1 .. 1 (0 outside), by TestKind }
function Bump(T: Double): Double;
var
  Q: Double;
begin
  if Abs(T) >= 1 then Exit(0);
  Q := (1 - T) * (1 + T);
  case TestKind of
    0: Result := Exp(1 - 1 / Q);
    1: Result := Sqr(Sqr(Q));
  else
    Result := Sqr(Sqr(Q)) * (1 - PolyK * T * T);
  end;
end;

{ and its derivative }
function BumpDeriv(T: Double): Double;
var
  Q: Double;
begin
  if Abs(T) >= 1 then Exit(0);
  Q := (1 - T) * (1 + T);
  case TestKind of
    0: Result := -2 * T / (Q * Q) * Exp(1 - 1 / Q);
    1: Result := -8 * T * Q * Q * Q;
  else
    Result := -8 * T * Q * Q * Q * (1 - PolyK * T * T)
      - 2 * PolyK * T * Sqr(Sqr(Q));
  end;
end;

{ and its second derivative }
function BumpDeriv2(T: Double): Double;
var
  Q, T2: Double;
begin
  if Abs(T) >= 1 then Exit(0);
  T2 := T * T;
  Q := (1 - T) * (1 + T);
  case TestKind of
    0: Result := (6 * T2 * T2 - 2) / Sqr(Sqr(Q)) * Exp(1 - 1 / Q);
    1: Result := -8 * Q * Q * Q + 48 * T2 * Q * Q;
  else
    Result := (-8 * Q * Q * Q + 48 * T2 * Q * Q) * (1 - PolyK * T2)
      + 32 * PolyK * T2 * Q * Q * Q - 2 * PolyK * Sqr(Sqr(Q));
  end;
end;

{ the derivative of b of the order being computed, and the one below it }
function BumpDerivK(T: Double): Double;
begin
  if Order = 1 then Result := BumpDeriv(T) else Result := BumpDeriv2(T);
end;

function BumpDerivBelow(T: Double): Double;
begin
  if Order = 1 then Result := Bump(T) else Result := BumpDeriv(T);
end;

{ (-1)^Order / (c h^Order): what multiplies integral u(a + h t) b^(k)(t) dt }
function Scale(H: Double): Double;
begin
  if Order = 1 then Result := -1 / (BumpArea * H)
  else Result := 1 / (BumpArea * H * H);
end;

function GridX(J: Integer): Double;
begin
  Result := XMin + J * Dx;
end;

{ the function being differentiated }
function U(Func: Integer; X: Double): Double;
begin
  case Func of
    0: if Abs(Abs(X) - 0.5) < 1e-12 then Result := 0.5    { on an edge }
       else if Abs(X) < 0.5 then Result := 1
       else Result := 0;
    1: if Abs(X) < 1 then Result := 1 - Abs(X)   { not Max(0, ..): Math.Max }
       else Result := 0;                         { would return a Single }
  else
    Result := Sin(Pi * X);
  end;
end;

{ its ordinary derivative of the order being computed, where it has one }
function DU(Func: Integer; X: Double): Double;
begin
  if Order = 2 then begin
    if Func = 2 then Result := -Pi * Pi * Sin(Pi * X) else Result := 0;
    Exit;
  end;
  case Func of
    0: Result := 0;
    1: if (X > -1) and (X < 0) then Result := 1
       else if (X > 0) and (X < 1) then Result := -1
       else Result := 0;
  else
    Result := Pi * Cos(Pi * X);
  end;
end;

{ distance from X to the nearest point where u is not smooth }
function KinkDistance(Func: Integer; X: Double): Double;
begin
  case Func of
    0: Result := Abs(Abs(X) - 0.5);
    1: Result := Min(Abs(X), Abs(Abs(X) - 1));
  else
    Result := 1e30;
  end;
end;

{ The test functions of half-width H: one a grid point, for every centre
  whose bump lies inside the domain. A is the row of centres; row i of
  Phi is phi_a(x_j) dx and of DPhi is phi_a'(x_j) dx, or phi_a''(x_j) dx
  for the second weak derivative. }
procedure TestFunctions(H: Double; out A, Phi, DPhi: TVMobj);
var
  NH, NA, I, J: Integer;
  T: Double;
begin
  NH := Round(H / Dx);               { grid steps in a half-width }
  NA := M - 2 * NH;
  A := TVMobj.Create(1, NA);
  A.linspace(XMin + NH * Dx, Dx);
  Phi := TVMobj.Create(NA, M);       { zero-filled }
  DPhi := TVMobj.Create(NA, M);
  for I := 0 to NA - 1 do
    for J := I + 1 to I + 2 * NH - 1 do begin     { inside the support }
      T := (J - I - NH) * Dx / H;
      Phi[I, J] := Bump(T) / (BumpArea * H) * Dx;
      DPhi[I, J] := BumpDerivK(T) * Abs(Scale(H)) / H * Dx;
    end;
end;

{ The N nodes and weights of Gauss-Legendre quadrature on -1 .. 1, as
  columns: Newton's method on P_N from the Chebyshev-point guess, P_N by
  the three-term recurrence. }
procedure GaussLegendre(N: Integer; out T, W: TVMobj);
var
  I, K, It: Integer;
  Z, P0, P1, P2, DP, Dz: Double;
begin
  T := TVMobj.Create(N, 1);
  W := TVMobj.Create(N, 1);
  for I := 0 to (N + 1) div 2 - 1 do begin
    Z := Cos(Pi * (I + 0.75) / (N + 0.5));
    DP := 1;
    for It := 1 to 100 do begin
      P1 := 1;
      P0 := 0;
      for K := 1 to N do begin
        P2 := P0;
        P0 := P1;
        P1 := ((2 * K - 1) * Z * P0 - (K - 1) * P2) / K;
      end;
      DP := N * (Z * P1 - P0) / (Z * Z - 1);
      Dz := P1 / DP;
      Z := Z - Dz;
      if Abs(Dz) < 1e-15 then Break;
    end;
    T[I, 0] := -Z;
    T[N - 1 - I, 0] := Z;
    W[I, 0] := 2 / ((1 - Z * Z) * DP * DP);
    W[N - 1 - I, 0] := W[I, 0];
  end;
end;

{ v_h at the centres A by a rule with nodes T and weights W on -1 .. 1.
  Not split: u sampled at a + h t_k, times the column -w b'(t)/(c h)
  (w b''(t)/(c h^2) for the second derivative).
  Split: each centre's -1 .. 1 is cut where u has an edge or corner and
  the rule is mapped to each piece; at a node on a piece's end
  (Clenshaw-Curtis has them) u is taken a hair inside the piece. }
function NodeDerivative(Func: Integer; H: Double; const A, T, W: TVMobj;
  Split: Boolean): TVMobj;
var
  NA, N, I, K, P, NCut, C: Integer;
  Samples, G: TVMobj;
  Cut: array[0..4] of Double;
  TK, Mid, Half, S, TT, UK: Double;
begin
  NA := A.Cols;
  N := T.Rows;
  if not Split then begin
    Samples := TVMobj.Create(NA, N);
    G := TVMobj.Create(N, 1);
    for K := 0 to N - 1 do
      G[K, 0] := W[K, 0] * BumpDerivK(T[K, 0]) * Scale(H);
    for I := 0 to NA - 1 do
      for K := 0 to N - 1 do
        Samples[I, K] := U(Func, A[0, I] + H * T[K, 0]);
    Exit(MatMult(Samples, G));
  end;
  Result := TVMobj.Create(NA, 1);
  for I := 0 to NA - 1 do begin
    NCut := 1;
    Cut[0] := -1;
    for C := 0 to KinkCount[Func] - 1 do begin
      TK := (Kink[Func, C] - A[0, I]) / H;
      if (TK > -1 + 1e-12) and (TK < 1 - 1e-12) then begin
        Cut[NCut] := TK;
        Inc(NCut);
      end;
    end;
    Cut[NCut] := 1;
    S := 0;
    for P := 0 to NCut - 1 do begin
      Mid := 0.5 * (Cut[P] + Cut[P + 1]);
      Half := 0.5 * (Cut[P + 1] - Cut[P]);
      for K := 0 to N - 1 do begin
        TT := Mid + Half * T[K, 0];
        if Abs(T[K, 0]) = 1 then                  { a node on the piece's end }
          UK := U(Func, A[0, I] + H * (Mid + Half * T[K, 0] * (1 - 1e-9)))
        else
          UK := U(Func, A[0, I] + H * TT);
        S := S + Half * W[K, 0] * BumpDerivK(TT) * UK;
      end;
    end;
    Result[I, 0] := S * Scale(H);
  end;
end;

{ largest |V - R| }
function MaxDiff(const V, R: TVMobj): Double;
var
  I: Integer;
begin
  Result := 0;
  for I := 0 to V.Rows - 1 do
    Result := Max(Result, Abs(V[I, 0] - R[I, 0]));
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  K: Integer;
  S: Double;
begin
  { c by the trapezium rule, which converges faster than any power of
    the step for a function like this }
  S := 0;
  for K := -9999 to 9999 do S := S + Bump(K / 10000);
  BumpIntegral := S / 10000;
  BumpArea := BumpIntegral;

  FLeft := TPanel.Create(Self);
  FLeft.Parent := Self;
  FLeft.Align := alLeft;
  FLeft.Width := 420;
  FLeft.BevelOuter := bvNone;
  FLeft.BorderSpacing.Around := 6;

  FFunc := TComboBox.Create(Self);
  FFunc.Parent := FLeft;
  FFunc.Align := alTop;
  FFunc.Style := csDropDownList;
  for K := 0 to High(FuncName) do FFunc.Items.Add(FuncName[K]);
  FFunc.ItemIndex := StrToIntDef(Application.GetOptionValue('func'), 0);

  FTest := TComboBox.Create(Self);
  FTest.Parent := FLeft;
  FTest.Align := alTop;
  FTest.Top := 50;
  FTest.BorderSpacing.Top := 6;
  FTest.Style := csDropDownList;
  for K := 0 to High(TestName) do FTest.Items.Add(TestName[K]);
  FTest.ItemIndex := StrToIntDef(Application.GetOptionValue('test'), 0);

  FOrder := TComboBox.Create(Self);
  FOrder.Parent := FLeft;
  FOrder.Align := alTop;
  FOrder.Top := 75;
  FOrder.BorderSpacing.Top := 6;
  FOrder.Style := csDropDownList;
  FOrder.Items.Add('First weak derivative');
  FOrder.Items.Add('Second weak derivative');
  FOrder.ItemIndex := StrToIntDef(Application.GetOptionValue('order'), 1) - 1;

  FWidth := TComboBox.Create(Self);
  FWidth.Parent := FLeft;
  FWidth.Align := alTop;
  FWidth.Top := 100;
  FWidth.BorderSpacing.Top := 6;
  FWidth.BorderSpacing.Bottom := 6;
  FWidth.Style := csDropDownList;
  FWidth.Items.Add('half-widths h = 0.4, 0.2, 0.1');
  FWidth.Items.Add('half-widths h = 0.2, 0.1, 0.05');
  FWidth.ItemIndex := StrToIntDef(Application.GetOptionValue('h'), 0);

  FQuad := TComboBox.Create(Self);
  FQuad.Parent := FLeft;
  FQuad.Align := alTop;
  FQuad.Top := 200;
  FQuad.Style := csDropDownList;
  for K := 0 to High(QuadName) do FQuad.Items.Add(QuadName[K]);
  FQuad.ItemIndex := StrToIntDef(Application.GetOptionValue('quad'), 0);

  FNodes := TComboBox.Create(Self);
  FNodes.Parent := FLeft;
  FNodes.Align := alTop;
  FNodes.Top := 300;
  FNodes.BorderSpacing.Top := 6;
  FNodes.Style := csDropDownList;
  for K := 0 to High(NodeChoice) do
    FNodes.Items.Add(Format('n = %d a test function (Gauss, Clenshaw-Curtis)',
      [NodeChoice[K]]));
  FNodes.ItemIndex := StrToIntDef(Application.GetOptionValue('nodes'), 1);

  FSplit := TCheckBox.Create(Self);
  FSplit.Parent := FLeft;
  FSplit.Align := alTop;
  FSplit.Top := 400;
  FSplit.BorderSpacing.Top := 4;
  FSplit.BorderSpacing.Bottom := 6;
  FSplit.Caption := 'Split at edges and corners (Gauss, Clenshaw-Curtis)';
  FSplit.Checked := Application.HasOption('split');

  FMemo := TMemo.Create(Self);
  FMemo.Parent := FLeft;
  FMemo.Align := alClient;
  FMemo.ReadOnly := True;
  FMemo.ScrollBars := ssAutoVertical;
  FMemo.Font.Name := {$IFDEF DARWIN}'Menlo'{$ELSE}'Monospace'{$ENDIF};
  FMemo.Font.Size := 9;

  FRight := TPanel.Create(Self);
  FRight.Parent := Self;
  FRight.Align := alClient;
  FRight.BevelOuter := bvNone;
  FPlotU := TVMPlot2D.Create(Self);
  FPlotU.Parent := FRight;
  FPlotU.Align := alTop;
  FPlotD := TVMPlot2D.Create(Self);
  FPlotD.Parent := FRight;
  FPlotD.Align := alClient;
  FRight.OnResize := @RightResize;

  Replot;
  FFunc.OnChange := @ControlChange;
  FWidth.OnChange := @ControlChange;
  FTest.OnChange := @ControlChange;
  FOrder.OnChange := @ControlChange;
  FQuad.OnChange := @ControlChange;
  FNodes.OnChange := @ControlChange;
  FSplit.OnChange := @ControlChange;
end;

procedure TForm1.RightResize(Sender: TObject);
begin
  FPlotU.Height := FRight.ClientHeight div 2;
end;

procedure TForm1.ControlChange(Sender: TObject);
begin
  Replot;
end;

procedure TForm1.Replot;
var
  Func, W, I, J, NA, NH, Series, Quad, NNodes, R: Integer;
  H, H0, Peak, PeakAt, Area, Moment, AreaL, AreaM, MaxErr, E, UMax, UMin: Double;
  X, UCol, A, Phi, DPhi, V, VTrap, VRef, UH, Tests, DExact: TVMobj;
  TG, WG, TR, WR: TVMobj;
  Cheb: TCheb;
  VRule: array[0..3] of TVMobj;
  L: TStrings;
  Mark: string;

  function Chosen(Rule: Integer): string;
  begin
    if Rule = R then Result := '  <- plotted' else Result := '';
  end;

begin
  Func := FFunc.ItemIndex;
  if FWidth.ItemIndex = 1 then H0 := 0.2 else H0 := 0.4;
  Quad := FQuad.ItemIndex;
  TestKind := FTest.ItemIndex;
  Order := FOrder.ItemIndex + 1;
  case TestKind of
    0: BumpArea := BumpIntegral;
    1: BumpArea := 256 / 315;
  else
    BumpArea := (256 / 315) * (20 / 33);
  end;
  NNodes := NodeChoice[FNodes.ItemIndex];
  { which of the five rules is plotted: 0 trapezium, 1 Gauss, 2 Gauss
    split, 3 Clenshaw-Curtis, 4 Clenshaw-Curtis split }
  if Quad = 0 then R := 0
  else R := 2 * Quad - 1 + Ord(FSplit.Checked);
  GaussLegendre(NNodes, TG, WG);
  GaussLegendre(RefNodes, TR, WR);
  Cheb := TCheb.Create(NNodes);

  X := TVMobj.Create(1, M);
  X.linspace(XMin, Dx);
  UCol := TVMobj.Create(M, 1);
  UMax := -1e30;
  UMin := 1e30;
  for J := 0 to M - 1 do begin
    UCol[J, 0] := U(Func, GridX(J));
    UMax := Max(UMax, UCol[J, 0]);
    UMin := Min(UMin, UCol[J, 0]);
  end;

  L := FMemo.Lines;
  L.BeginUpdate;
  L.Clear;
  L.Add(FuncName[Func] + ' on -2 .. 2');
  L.Add(Format('grid: %d points, step %.4f', [M, Dx]));
  L.Add('');
  L.Add('test function  phi_a(x) = b((x - a)/h)/(c h)');
  L.Add('  b(t) = ' + Copy(TestName[TestKind], Pos('  ', TestName[TestKind]) + 2, 99));
  L.Add(Format('  c = %.10f, the integral of b', [BumpArea]));
  case TestKind of
    1: L.Add('  three derivatives are 0 at the ends');
    2: begin
         L.Add('  no second moment: v_h - u'' goes as h^4');
         L.Add('  where u is smooth; negative for |t| > 0.48');
       end;
  end;
  if Order = 1 then begin
    L.Add('weak derivative at a:');
    L.Add('  v_h(a) = - integral u phi_a'' dx');
  end else begin
    L.Add('second weak derivative at a:');
    L.Add('  v_h(a) = + integral u phi_a'''' dx');
  end;
  L.Add('');
  case 10 * Order + Func of
    10: begin
          L.Add('The weak derivative is delta(x + 1/2)');
          L.Add('- delta(x - 1/2), not a function.');
          L.Add('Exactly, v_h(a) = phi(a + 1/2) - phi(a - 1/2):');
          L.Add('the test function''s own shape at each edge,');
          L.Add('height 1/(c h), area 1.');
        end;
    11: begin
          L.Add('The weak derivative is a step function:');
          L.Add('1 on -1 .. 0, -1 on 0 .. 1, 0 outside.');
          L.Add('"v_h - ordinary derivative" is over points');
          L.Add('more than h from a corner: it should be 0.');
        end;
    20: begin
          L.Add('The second weak derivative is delta''(x + 1/2)');
          L.Add('- delta''(x - 1/2): a doublet at each edge.');
          L.Add('Exactly, v_h(a) = phi''(a + 1/2) - phi''(a - 1/2):');
          L.Add('the test function''s derivative, size 1/h^2.');
          L.Add('Its area is 0 and its first moment about');
          L.Add('the edge is -1, as for delta''.');
        end;
    21: begin
          L.Add('The second weak derivative is delta(x + 1)');
          L.Add('- 2 delta(x) + delta(x - 1): the jumps in the');
          L.Add('slope. v_h is the test function''s shape at');
          L.Add('each corner, with areas 1, -2 and 1.');
        end;
  else
    L.Add('u is smooth: the weak derivative is the');
    if Order = 1 then
      L.Add('ordinary one, pi cos(pi x). v_h minus it')
    else
      L.Add('ordinary one, -pi^2 sin(pi x). v_h minus it');
    if TestKind = 2 then
      L.Add('should fall sixteenfold as h halves.')
    else
      L.Add('should fall fourfold as h halves.');
  end;

  FPlotU.ClearSeries;
  FPlotD.ClearSeries;
  FPlotU.Title := FuncName[Func] + ' u, and the test functions';
  FPlotU.XAxisTitle := 'x';
  FPlotU.YAxisTitle := 'u';
  Mark := QuadName[Quad];
  if Quad > 0 then begin
    Mark := Mark + Format(', n = %d', [NNodes]);
    if FSplit.Checked then Mark := Mark + ', split';
  end;
  if Order = 1 then FPlotD.Title := 'Weak derivative of u: ' + Mark
  else FPlotD.Title := 'Second weak derivative of u: ' + Mark;
  FPlotD.XAxisTitle := 'centre of the test function, a';
  FPlotD.YAxisTitle := 'v_h(a)';

  FPlotU.SetSeriesStyle(0, clBlack, 2.5, plsSolid, 'u(x)');
  FPlotU.SetSeriesData(0, X, UCol);

  Series := 0;
  H := H0;
  for W := 0 to NWidths - 1 do begin
    TestFunctions(H, A, Phi, DPhi);
    NA := A.Cols;
    NH := Round(H / Dx);
    if Order = 1 then VTrap := -MatMult(DPhi, UCol)
    else VTrap := MatMult(DPhi, UCol);
    UH := MatMult(Phi, UCol);
    VRule[0] := NodeDerivative(Func, H, A, TG, WG, False);
    VRule[1] := NodeDerivative(Func, H, A, TG, WG, True);
    VRule[2] := NodeDerivative(Func, H, A, Cheb.X, Cheb.Weights, False);
    VRule[3] := NodeDerivative(Func, H, A, Cheb.X, Cheb.Weights, True);
    { the reference: the exact form for the pulse, otherwise split
      Gauss-Legendre with many nodes }
    if Func = 0 then begin
      VRef := TVMobj.Create(NA, 1);
      for I := 0 to NA - 1 do
        VRef[I, 0] := (BumpDerivBelow((0.5 - A[0, I]) / H)
          - BumpDerivBelow((-0.5 - A[0, I]) / H)) * Scale(H);
    end else
      VRef := NodeDerivative(Func, H, A, TR, WR, True);
    if R = 0 then V := VTrap else V := VRule[R - 1];

    FPlotD.SetSeriesStyle(Series, WidthColour[W], 2.0, plsSolid,
      Format('h = %.3g', [H]));
    FPlotD.SetSeriesData(Series, A, V);
    Inc(Series);

    Peak := 0;
    PeakAt := 0;
    Area := 0;
    Moment := 0;
    AreaL := 0;
    AreaM := 0;
    MaxErr := 0;
    for I := 0 to NA - 1 do begin
      if Abs(V[I, 0]) > Abs(Peak) then begin
        Peak := V[I, 0];
        PeakAt := A[0, I];
      end;
      if A[0, I] < 0 then begin
        Area := Area + V[I, 0] * Dx;
        Moment := Moment + (A[0, I] + 0.5) * V[I, 0] * Dx;
      end;
      if A[0, I] < -0.5 then AreaL := AreaL + V[I, 0] * Dx
      else if A[0, I] < 0.5 then AreaM := AreaM + V[I, 0] * Dx;
      if (Func <> 0) and (KinkDistance(Func, A[0, I]) > H + 0.5 * Dx) then begin
        E := Abs(VRef[I, 0] - DU(Func, A[0, I]));
        if E > MaxErr then MaxErr := E;
      end;
    end;

    L.Add('');
    L.Add(Format('h = %.3g: %d test functions', [H, NA]));
    L.Add(Format('  largest v_h    %9.5f at a = %.4f', [Peak, PeakAt]));
    case 10 * Order + Func of
      10: begin
            L.Add(Format('  1/(c h)        %9.5f', [1 / (BumpArea * H)]));
            L.Add(Format('  area, a < 0    %9.6f  (delta: 1)', [Area]));
          end;
      20: begin
            L.Add(Format('  area, a < 0    %9.6f  (delta'': 0)', [Area]));
            L.Add(Format('  moment, a < 0  %9.6f  (delta'': -1)', [Moment]));
          end;
      21: begin
            L.Add(Format('  area, a < -1/2 %9.6f  (delta: 1)', [AreaL]));
            L.Add(Format('  area, |a| < 1/2 %8.6f  (-2 delta: -2)', [AreaM]));
          end;
    else
      L.Add(Format('  v_h - ordinary derivative %8.1e', [MaxErr]));
    end;
    L.Add('  largest quadrature error:');
    L.Add(Format('   trapezium, %3d points   %8.1e%s',
      [2 * NH + 1, MaxDiff(VTrap, VRef), Chosen(0)]));
    L.Add(Format('   Gauss, %3d              %8.1e%s',
      [NNodes, MaxDiff(VRule[0], VRef), Chosen(1)]));
    L.Add(Format('   Gauss, %3d, split       %8.1e%s',
      [NNodes, MaxDiff(VRule[1], VRef), Chosen(2)]));
    L.Add(Format('   Clenshaw-Curtis, %3d    %8.1e%s',
      [NNodes + 1, MaxDiff(VRule[2], VRef), Chosen(3)]));
    L.Add(Format('   Cl.-Curtis, %3d, split  %8.1e%s',
      [NNodes + 1, MaxDiff(VRule[3], VRef), Chosen(4)]));

    if W = 0 then begin
      FPlotU.SetSeriesStyle(1, clRed, 1.5, plsDash,
        Format('u averaged, h = %.3g', [H]));
      FPlotU.SetSeriesData(1, A, UH);
      { every (2 NH)-th test function: their supports just touch }
      Tests := TVMobj.Create(1, M);
      for J := 0 to M - 1 do
        Tests[0, J] := UMin + 0.25 * (UMax - UMin)
          * Bump(((J + NH) mod (2 * NH) - NH) * Dx / H);
      FPlotU.SetSeriesStyle(2, clBlue, 1.0, plsSolid,
        Format('test functions, h = %.3g (1 in %d, not to scale)',
        [H, 2 * NH]));
      FPlotU.SetSeriesData(2, X, Tests);
    end;
    H := H / 2;
  end;

  if (Func = 2) or ((Func = 1) and (Order = 1)) then begin
    DExact := TVMobj.Create(1, M);
    for J := 0 to M - 1 do DExact[0, J] := DU(Func, GridX(J));
    FPlotD.SetSeriesStyle(Series, clBlack, 1.5, plsDash, 'ordinary derivative');
    FPlotD.SetSeriesData(Series, X, DExact);
  end;
  L.EndUpdate;
  Cheb.Free;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  RightResize(nil);
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

procedure TForm1.Snapshot(Data: PtrInt);
var
  Prefix: string;

  procedure Save(Plot: TVMPlot2D; const Name: string);
  begin
    if Plot.SaveToPNG(Name) then
      WriteLn('saved ', Name)
    else begin
      WriteLn(StdErr, 'could not save ', Name);
      ExitCode := 1;
    end;
  end;

begin
  Application.ProcessMessages;   // let the plots get a first real paint
  Prefix := Application.GetOptionValue('snapshot');
  Save(FPlotU, Prefix + '_u.png');
  Save(FPlotD, Prefix + '_deriv.png');
  WriteLn(FMemo.Lines.Text);
  Application.Terminate;
end;

end.
