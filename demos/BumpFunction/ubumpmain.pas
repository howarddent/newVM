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

unit ubumpmain;

{*******************************************************************************

     Demo: the smooth bump function

         f(x) = exp(1 - 1/(1 - x^2))   for |x| < 1,   0 otherwise

     It is even, 1 at x = 0, 0 at x = -1 and 1, and every derivative
     exists everywhere: all of them tend to 0 at -1 and 1, so it joins
     the zero function there with no kink of any order.

     HOW IT IS DRAWN. Not from the formula at the plotting points, but
     from a Chebyshev interpolant accurate to rounding error:

       1. f is sampled at the N + 1 Chebyshev points x_j = cos(pi j/N)
          (newVM vector expressions; the two end values are 0).
       2. Its Chebyshev coefficients are DCT1(f)/N, the first and last
          halved. N doubles from 16 until every coefficient in the top
          half is below machine epsilon (2.2e-16) times the largest,
          so the polynomial through the samples is f to rounding error.
          f is smooth but not analytic at -1 and 1, so the coefficients
          fall like exp(-c sqrt(k)), not geometrically: they pass
          epsilon at k = 218 and N comes out at 512.
       3. The interpolant is evaluated wherever it is wanted by the
          barycentric formula, with the sums carried in Extended
          (BaryLagExt). The Double version (BaryLag1D in
          ../Chebyshev/NormalIntegration/uCheb.pas) is stable but its
          513 rounded terms leave about 20 eps; in Extended the largest
          error is 1.2 eps.

       4. The derivative is the series differentiated term by term
          (ChebDerivative: the coefficient recurrence on the series cut
          at k = 218, back to point values with DCT1), interpolated the
          same way. Differentiation multiplies rounding error by about
          k each term, so it is good to 6e-13, not to epsilon.

     Three plots:
       top           the interpolant and its derivative over -1.5 .. 1.5 (zeros joined on
                     outside -1 .. 1 with MergeLR), with 1 - x^2 and
                     cos(pi x/2) cut to 0 outside for comparison
       bottom left   interpolant minus f at 3999 points, in units of
                     machine epsilon, f worked in Extended
       bottom right  log10 of the even Chebyshev coefficients (the odd
                     ones are 0, f being even)

     newVM has no scalar-minus-vector operator, so 1 - v is
     AddScalar(-v, 1). Reciprocal never sees 0: -1 and 1 are left out of
     every vector the formula is applied to.

     COMMAND LINE: --snapshot=<file.png> saves the top plot there, the
     others to <file>_error.png and <file>_coeffs.png, prints the
     figures and exits.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, ExtCtrls,
  newVM, uVMPlot2D, uCheb;

type
  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
    procedure FormShow(Sender: TObject);
    procedure FormResize(Sender: TObject);
  private
    FPlot, FErrPlot, FCoefPlot: TVMPlot2D;
    FBottom: TPanel;
    FReport: string;
    procedure Snapshot(Data: PtrInt);
  end;

var
  Form1: TForm1;

implementation

{$R *.lfm}

const
  Step     = 0.005;
  NInside  = 399;     { -0.995 .. 0.995 }
  NOutside = 101;     { -1.5 .. -1, and 1 .. 1.5 }
  FineStep = 0.0005;
  NFine    = 3999;    { -0.9995 .. 0.9995 }
  MachEps  = 2.220446049250313e-16;

{ exp(1 - 1/(1 - x^2)) on points strictly inside (-1, 1) }
function BumpFormula(const X: TVMobj): TVMobj;
begin
  Result := Exp(AddScalar(-Reciprocal(AddScalar(-Sqr(X), 1)), 1));
end;

{ Y on the inside points, with zeros on each side }
function Padded(const Inside: TVMobj): TVMobj;
var
  Zeros: TVMobj;
begin
  Zeros := TVMobj.Create(1, NOutside);
  Result := MergeLR(MergeLR(Zeros, Inside), Zeros);
end;

{ The N + 1 Chebyshev points and f on them }
procedure Sample(N: Integer; out Nodes, Values: TVMobj);
var
  J, EndZero: TVMobj;
begin
  J := TVMobj.Create(1, N + 1);
  J.linspace(0, 1);
  Nodes := Cos((Pi / N) * J);                      { 1 .. -1 }
  EndZero := TVMobj.Create(1, 1);
  Values := MergeLR(MergeLR(EndZero,
    BumpFormula(SubMatrix(Nodes, 0, 1, 1, N - 1))), EndZero);
end;

{ Chebyshev coefficients of the interpolant through Values }
function ChebCoeffs(const Values: TVMobj): TVMobj;
var
  N: Integer;
begin
  N := Values.Cols - 1;
  Result := DCT1(Values) * (1 / N);
  Result[0, 0] := 0.5 * Result[0, 0];
  Result[0, N] := 0.5 * Result[0, N];
end;

{ Values at the N + 1 Chebyshev points of the derivative of the series
  with coefficients Coef, cut off after Degree (above it they are
  rounding error, which the recurrence would multiply by 2k and add up).
  Coefficients of the derivative by the recurrence
      c'[k-1] = c'[k+1] + 2 k c[k],   c'[0] halved,
  then back to point values with DCT1: it returns
  b[0] + (-1)^j b[N] + 2 sum b[k] cos(pi j k/N), so the interior
  coefficients go in halved. }
function ChebDerivative(const Coef: TVMobj; Degree: Integer): TVMobj;
var
  N, K: Integer;
  D, B: TVMobj;
begin
  N := Coef.Cols - 1;
  D := TVMobj.Create(1, N + 2);          { zero-filled; D[N], D[N+1] stay 0 }
  for K := Min(Degree, N) downto 1 do
    D[0, K - 1] := D[0, K + 1] + 2 * K * Coef[0, K];
  B := TVMobj.Create(1, N + 1);
  B[0, 0] := 0.5 * D[0, 0];
  for K := 1 to N - 1 do B[0, K] := 0.5 * D[0, K];
  Result := DCT1(B);
end;

{ Barycentric interpolation of (Nodes, Values), Chebyshev points of the
  second kind, at the points of GridX. The same formula as uCheb's
  BaryLag1D, but every difference, quotient and sum is carried in
  Extended. In Double the rounding of the N + 1 terms and of their two
  sums leaves about 20 eps at N = 512; in Extended it leaves less than
  the final rounding to Double. (Where Extended is Double - Win64,
  AArch64 - this is BaryLag1D again.) }
function BaryLagExt(const Nodes, Values, GridX: TVMobj): TVMobj;
var
  N, I, K, Hit: Integer;
  Numer, Denom, Diff, W, GX: Extended;
begin
  N := Nodes.Cols - 1;
  Result := TVMobj.Create(1, GridX.Cols);
  for K := 0 to GridX.Cols - 1 do begin
    GX := GridX[0, K];
    Numer := 0;
    Denom := 0;
    Hit := -1;
    for I := 0 to N do begin
      Diff := GX - Nodes[0, I];
      if Diff = 0 then begin
        Hit := I;
        Break;
      end;
      if Odd(I) then W := -1 / Diff else W := 1 / Diff;
      if (I = 0) or (I = N) then W := 0.5 * W;
      Numer := Numer + W * Values[0, I];
      Denom := Denom + W;
    end;
    if Hit >= 0 then
      Result[0, K] := Values[0, Hit]
    else
      Result[0, K] := Numer / Denom;
  end;
end;

{ Largest |P - f'| at the points of X, f' = -2x f/(1 - x^2)^2 in Extended }
function DerivError(const X, P: TVMobj): Double;
var
  K: Integer;
  Xe, Q: Extended;
begin
  Result := 0;
  for K := 0 to X.Cols - 1 do begin
    Xe := X[0, K];
    Q := (1 - Xe) * (1 + Xe);
    Result := Max(Result, Abs(P[0, K] - (-2 * Xe / (Q * Q)) * System.Exp(1 - 1 / Q)));
  end;
end;

{ (P - f)/eps at the points of X, f = exp(1 - 1/(1 - x^2)) worked in
  Extended so that the difference is P's error and not the formula's }
function ErrorInEps(const X, P: TVMobj): TVMobj;
var
  K: Integer;
  Xe, F: Extended;
begin
  Result := TVMobj.Create(1, X.Cols);
  for K := 0 to X.Cols - 1 do begin
    Xe := X[0, K];
    F := System.Exp(1 - 1 / ((1 - Xe) * (1 + Xe)));
    Result[0, K] := (P[0, K] - F) / MachEps;
  end;
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  N, K, Degree, NEven: Integer;
  Nodes, Values, Coef, X, Xi, Xf, Bump, Err, ErrD, KEven, LogC, DValues: TVMobj;
  CMax, Tail, MaxErr, MaxErrD, DErr, A: Double;
begin
  FPlot := TVMPlot2D.Create(Self);
  FPlot.Parent := Self;
  FPlot.Align := alTop;
  FBottom := TPanel.Create(Self);
  FBottom.Parent := Self;
  FBottom.Align := alClient;
  FBottom.BevelOuter := bvNone;
  FErrPlot := TVMPlot2D.Create(Self);
  FErrPlot.Parent := FBottom;
  FErrPlot.Align := alLeft;
  FCoefPlot := TVMPlot2D.Create(Self);
  FCoefPlot.Parent := FBottom;
  FCoefPlot.Align := alClient;

  { double N until the top half of the coefficients is rounding error }
  N := 8;
  repeat
    N := 2 * N;
    Sample(N, Nodes, Values);
    Coef := ChebCoeffs(Values);
    CMax := 0;
    for K := 0 to N do CMax := Max(CMax, Abs(Coef[0, K]));
    Tail := 0;
    for K := N div 2 to N do Tail := Max(Tail, Abs(Coef[0, K]));
  until (Tail <= MachEps * CMax) or (N >= 65536);
  Degree := N;
  while (Degree > 0) and (Abs(Coef[0, Degree]) <= MachEps * CMax) do Dec(Degree);

  { the interpolant on the plotting grid }
  X := TVMobj.Create(1, 2 * NOutside + NInside);
  X.linspace(-1.5, Step);
  Xi := TVMobj.Create(1, NInside);
  Xi.linspace(-1 + Step, Step);
  Bump := BaryLagExt(Nodes, Values, Xi);

  FPlot.ClearSeries;
  FPlot.Title := Format('Smooth bump function: Chebyshev interpolant on %d points',
    [N + 1]);
  FPlot.XAxisTitle := 'x';
  FPlot.YAxisTitle := 'f(x), f''(x)';
  FPlot.SetSeriesStyle(0, clRed, 2.5, plsSolid, 'exp(1 - 1/(1 - x^2))');
  FPlot.SetSeriesStyle(1, clPurple, 2.0, plsSolid, 'f''(x)');
  FPlot.SetSeriesStyle(2, clBlue, 1.5, plsDash, '1 - x^2');
  FPlot.SetSeriesStyle(3, clGreen, 1.5, plsDot, 'cos(pi x / 2)');
  DValues := ChebDerivative(Coef, Degree);
  FPlot.SetData(X, [Padded(Bump), Padded(BaryLagExt(Nodes, DValues, Xi)),
    Padded(AddScalar(-Sqr(Xi), 1)), Padded(Cos((Pi / 2) * Xi))]);

  { interpolant against the formula, in units of machine epsilon }
  Xf := TVMobj.Create(1, NFine);
  Xf.linspace(-1 + FineStep, FineStep);
  Err := ErrorInEps(Xf, BaryLagExt(Nodes, Values, Xf));
  ErrD := ErrorInEps(Xf, BaryLag1D(Nodes, Values, Xf));
  DErr := DerivError(Xf, BaryLagExt(Nodes, DValues, Xf));
  MaxErrD := 0;
  for K := 0 to NFine - 1 do MaxErrD := Max(MaxErrD, Abs(ErrD[0, K]));
  MaxErr := 0;
  for K := 0 to NFine - 1 do MaxErr := Max(MaxErr, Abs(Err[0, K]));

  FErrPlot.ClearSeries;
  FErrPlot.Title := Format('Interpolant - f (largest %.2f eps = %.1e)',
    [MaxErr, MaxErr * MachEps]);
  FErrPlot.XAxisTitle := 'x';
  FErrPlot.YAxisTitle := 'error / 2.2e-16';
  FErrPlot.SetSeriesStyle(0, clRed, 1.0, plsSolid);
  FErrPlot.SetData(Xf, [Err]);

  { even coefficients, log10 }
  NEven := N div 2 + 1;
  KEven := TVMobj.Create(1, NEven);
  KEven.linspace(0, 2);
  LogC := TVMobj.Create(1, NEven);
  for K := 0 to NEven - 1 do begin
    A := Abs(Coef[0, 2 * K]);
    if A < 1e-20 then A := 1e-20;
    LogC[0, K] := Log10(A);
  end;

  FCoefPlot.ClearSeries;
  FCoefPlot.Title := Format('Chebyshev coefficients (above eps up to k = %d)',
    [Degree]);
  FCoefPlot.XAxisTitle := 'k (even)';
  FCoefPlot.YAxisTitle := 'log10 |c_k|';
  FCoefPlot.SetSeriesStyle(0, clBlue, 1.0, plsNone, '', pmsCircle, 3.0);
  FCoefPlot.SetData(KEven, [LogC]);

  FReport := Format('N = %d (%d points); coefficients above eps up to k = %d;'
    + ' largest in the top half %.2e of the largest; largest |interpolant - f| at %d points'
    + ' = %.3e (%.2f eps); with the sums in Double %.2f eps;'
    + ' largest error in the derivative %.2e',
    [N, N + 1, Degree, Tail / CMax, NFine, MaxErr * MachEps, MaxErr, MaxErrD,
     DErr]);
  OnResize := @FormResize;
  FormResize(nil);
end;

procedure TForm1.FormResize(Sender: TObject);
begin
  FPlot.Height := ClientHeight div 2;
  FErrPlot.Width := ClientWidth div 2;
end;

procedure TForm1.FormShow(Sender: TObject);
begin
  if Application.HasOption('snapshot') then
    Application.QueueAsyncCall(@Snapshot, 0);
end;

procedure TForm1.Snapshot(Data: PtrInt);
var
  FileName, Base: string;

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
  FileName := Application.GetOptionValue('snapshot');
  Base := ChangeFileExt(FileName, '');
  Save(FPlot, FileName);
  Save(FErrPlot, Base + '_error.png');
  Save(FCoefPlot, Base + '_coeffs.png');
  WriteLn(FReport);
  Application.Terminate;
end;

end.
