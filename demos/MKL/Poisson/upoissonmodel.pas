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

unit upoissonmodel;

{*******************************************************************************

     The numerics of the MKL/Poisson demo, with no user interface in it.

     One problem, two methods:

       u_xx + u_yy = 10 sin(8 x (y - 1))  on [-1,1] x [-1,1],  u = 0 on the edge

     - the problem of demos/Chebyshev/2DChebBVP_FPC.

     ChebSolve is that demo's method, unchanged: Chebyshev collocation on
     an (N+1) x (N+1) grid, the (N-1)^2 x (N-1)^2 system assembled with
     Kron and solved with LinearSolve. A high-order run of it serves here
     as the reference.

     FDSolve is the same problem through newVMpoisson's Helmholtz2D (MKL's
     Poisson solver when MKL is there): second-order finite differences on
     a uniform n x n grid. Helmholtz2D solves -Laplacian(u) + Q u = f, so
     the right-hand side goes in with its sign changed and Q = 0.

     Every matrix here has ROWS FOR y AND COLUMNS FOR x, which is
     Helmholtz2D's layout. (The Chebyshev demo keeps x in the rows. The
     operator is the same either way; only where the right-hand side is
     sampled differs.)

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

interface

uses
  SysUtils, Math, newVM, newVMpoisson, uCheb, hirestimer;

{ the right-hand side of u_xx + u_yy = ... }
function Source(x, y: Double): Double;

{ Chebyshev collocation of order N. U is (N+1) x (N+1) at the Chebyshev
  points Nodes ((N+1) x 1, running from +1 down to -1), boundary included. }
procedure ChebSolve(N: Integer; out U, Nodes: TVMobj);

{ Finite differences on n x n equal intervals: U is (n+1) x (n+1), point
  (i, j) at x = -1 + 2 i/n, y = -1 + 2 j/n. Returns Helmholtz2D's result
  (0 = solved). SolveUs is the time in the solver alone, in microseconds,
  without the sampling of the right-hand side. }
function FDSolve(n: Integer; out U: TVMobj; out SolveUs: Int64): Integer;

{ the n+1 equally spaced points of [-1, 1], as a row }
function UniformPoints(n: Integer): TVMobj;

{ a Chebyshev solution evaluated on the uniform (n+1) x (n+1) grid, by
  barycentric interpolation - exact for the polynomial the collocation
  solution is }
function ChebOnGrid(const UCheb, Nodes: TVMobj; n: Integer): TVMobj;

{ largest |A - B| }
function MaxDiff(const A, B: TVMobj): Double;

{ every Stride-th row and column }
function Thin(const A: TVMobj; Stride: Integer): TVMobj;

implementation

function Source(x, y: Double): Double;
begin
  Result := 10*Sin(8*x*(y - 1));
end;

procedure ChebSolve(N: Integer; out U, Nodes: TVMobj);
var
  Cheb: TCheb;
  Nint, i, j: Integer;
  D2R, Ident, Laplace, Rhs, v, Uint: TVMobj;
begin
  Cheb := TCheb.Create(N);
  try
    Nint := N - 1;
    Nodes := CopyObj(Cheb.X);
    //u = 0 on the edge: only the interior values are unknown
    D2R := SubMatrix(Cheb.D2, 1, 1, Nint, Nint);
    Ident := TVMobj.Create(Nint, Nint);
    Ident.Id;
    Laplace := Kron(Ident, D2R) + Kron(D2R, Ident);
    Rhs := TVMobj.Create(Nint, Nint);
    for j := 0 to Nint - 1 do
      for i := 0 to Nint - 1 do
        Rhs.Element[j, i] := Source(Nodes.Element[i + 1, 0], Nodes.Element[j + 1, 0]);
    v := Reshape(Rhs, Nint*Nint, 1);
    LinearSolve(Laplace, v);
    Uint := Reshape(v, Nint, Nint);
    U := TVMobj.Create(N + 1, N + 1);
    for j := 0 to Nint - 1 do
      for i := 0 to Nint - 1 do
        U.Element[j + 1, i + 1] := Uint.Element[j, i];
  finally
    Cheb.Free;
  end;
end;

function FDSolve(n: Integer; out U: TVMobj; out SolveUs: Int64): Integer;
var
  F: TVMobj;
  i, j: Integer;
  h: Double;
  P: PDouble;
begin
  h := 2.0/n;
  F := TVMobj.Create(n + 1, n + 1);
  P := F.DataPtr;
  for j := 0 to n do
    for i := 0 to n do
      P[j*(n + 1) + i] := -Source(-1 + i*h, -1 + j*h);
  Profiler.Start;
  Result := Helmholtz2D(F, -1, 1, -1, 1, 0, 'DDDD', U);
  SolveUs := Profiler.Stop;
end;

function UniformPoints(n: Integer): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(1, n + 1);
  for i := 0 to n do Result.Element[0, i] := -1 + 2.0*i/n;
  Result.Element[0, n] := 1;
end;

function ChebOnGrid(const UCheb, Nodes: TVMobj; n: Integer): TVMobj;
var
  Pts: TVMobj;
begin
  Pts := UniformPoints(n);
  //rows are y in UCheb, and BaryLag2D's first axis is the rows
  Result := BaryLag2D(UCheb, Nodes, Nodes, Pts, Pts);
end;

function MaxDiff(const A, B: TVMobj): Double;
var
  i: Integer;
  PA, PB: PDouble;
begin
  Assert((A.Rows = B.Rows) and (A.Cols = B.Cols), 'MaxDiff : sizes differ');
  PA := A.DataPtr; PB := B.DataPtr;
  Result := 0;
  for i := 0 to A.Rows*A.Cols - 1 do
    Result := Max(Result, Abs(PA[i] - PB[i]));
end;

function Thin(const A: TVMobj; Stride: Integer): TVMobj;
var
  r, c, nr, nc: Integer;
begin
  if Stride <= 1 then Exit(CopyObj(A));
  nr := (A.Rows - 1) div Stride + 1;
  nc := (A.Cols - 1) div Stride + 1;
  Result := TVMobj.Create(nr, nc);
  for r := 0 to nr - 1 do
    for c := 0 to nc - 1 do
      Result.Element[r, c] := A.Element[r*Stride, c*Stride];
end;

end.
