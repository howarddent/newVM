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

unit newVMpoissonTests;

{*******************************************************************************

     FPCUnit tests for newVMpoisson.pas (Helmholtz2D, Helmholtz3D).

     Three kinds of check:

       EXACT. Second differences are exact for a quadratic, at interior
       points and through the ghost point of a Neumann face alike, so a
       quadratic u must come back to rounding on any grid, whatever the
       boundary conditions. This pins down the layout (rows are y, columns
       x), the sign of Neumann data and the handling of corners.

       CONVERGENCE. For a smooth u that is not a polynomial the error must
       fall about 4-fold when the grid is halved.

       AGREEMENT. MKL against the plain-Pascal solver on random right-hand
       sides and random boundary data, every combination of conditions.
       Random data is what exposed MKL's handling of Neumann corners and
       of odd periodic sizes (see newVMpoisson.pas); a smooth test problem
       hides both. Without MKL the two calls are the same solver and the
       test passes trivially.

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}   //else 1.0/n is a single-precision division: 1.0 is exact as a Single and n is an integer

interface

uses
  Classes, SysUtils, Math, fpcunit, testregistry,
  OneAPI, newVM, newVMSingle, newVMvsl, newVMpoisson;

type

  { TVMpoissonTests }

  TVMpoissonTests = class(TTestCase)
  private
    function Quad2DError(const BC: string; Q: Double; nx, ny: Integer): Double;
    function Smooth2DError(const BC: string; Q: Double; nx, ny: Integer): Double;
    function Quad3DError(const BC: string; Q: Double; nx, ny, nz: Integer): Double;
    procedure Raise_BadLetter;
    procedure Raise_HalfPeriodic;
    procedure Raise_WrongLength;
    procedure Raise_WrongBoundarySize;
    procedure Raise_TooSmall;
    procedure Raise_BadPlanes;
  protected
    procedure TearDown; override;
  published
    procedure TestQuadraticExact2D;
    procedure TestLayoutRowsAreY;
    procedure TestLaplace;
    procedure TestConvergence2D;
    procedure TestPeriodic2D;
    procedure TestPeriodicEndIgnored;
    procedure TestSingular;
    procedure TestNegativeQ;
    procedure TestHomogeneousOverload;
    procedure TestQuadraticExact3D;
    procedure TestConvergence3D;
    procedure TestSinglePrecision;
    procedure TestBodiesAgree2D;
    procedure TestBodiesAgree3D;
    procedure TestAsserts;
  end;

implementation

const
  AX = 0.5; BX = 2.0; AY = -1.0; BY = 0.25; AZ = 0.0; BZ = 0.8;

procedure TVMpoissonTests.TearDown;
begin
  PoissonUseLibraries := True;
end;

{ u = x^2 + x y - 2 y^2 + 3 x - y:  u_xx = 2, u_yy = -4, so -Laplacian(u) = 2 }
function UQ(x, y: Double): Double;  begin Result := x*x + x*y - 2*y*y + 3*x - y; end;
function UQx(x, y: Double): Double; begin Result := 2*x + y + 3; end;
function UQy(x, y: Double): Double; begin Result := x - 4*y - 1; end;

{ largest error of the solver against the quadratic. Neumann data is the outward derivative. }
function TVMpoissonTests.Quad2DError(const BC: string; Q: Double; nx, ny: Integer): Double;
var
  F, U, b0, b1, b2, b3: TVMobj;
  i, j, r: Integer;
  hx, hy, x, y: Double;
begin
  hx := (BX - AX)/nx; hy := (BY - AY)/ny;
  F := TVMobj.Create(ny + 1, nx + 1);
  b0 := TVMobj.Create(1, ny + 1); b1 := TVMobj.Create(1, ny + 1);
  b2 := TVMobj.Create(1, nx + 1); b3 := TVMobj.Create(1, nx + 1);
  for j := 0 to ny do
    for i := 0 to nx do F[j, i] := 2 + Q*UQ(AX + i*hx, AY + j*hy);
  for j := 0 to ny do begin
    y := AY + j*hy;
    if BC[1] = 'D' then b0[0, j] := UQ(AX, y) else b0[0, j] := -UQx(AX, y);
    if BC[2] = 'D' then b1[0, j] := UQ(BX, y) else b1[0, j] := UQx(BX, y);
  end;
  for i := 0 to nx do begin
    x := AX + i*hx;
    if BC[3] = 'D' then b2[0, i] := UQ(x, AY) else b2[0, i] := -UQy(x, AY);
    if BC[4] = 'D' then b3[0, i] := UQ(x, BY) else b3[0, i] := UQy(x, BY);
  end;
  r := Helmholtz2D(F, AX, BX, AY, BY, Q, BC, b0, b1, b2, b3, U);
  AssertEquals(BC + ': return', 0, r);
  AssertEquals(ny + 1, U.Rows);
  AssertEquals(nx + 1, U.Cols);
  Result := 0;
  for j := 0 to ny do
    for i := 0 to nx do Result := Max(Result, Abs(U[j, i] - UQ(AX + i*hx, AY + j*hy)));
end;

procedure TVMpoissonTests.TestQuadraticExact2D;
const
  Cases: array[0..8] of string = ('DDDD', 'NNNN', 'DNND', 'NDDN', 'DNDN', 'NNDD', 'DDNN', 'NDNN', 'NNND');
var
  k, lib: Integer;
  e: Double;
begin
  for lib := 0 to 1 do begin
    PoissonUseLibraries := lib = 0;
    for k := 0 to High(Cases) do begin
      e := Quad2DError(Cases[k], 1.5, 9, 6);
      AssertTrue(Format('%s, Q = 1.5 (libraries %d): error %.3g', [Cases[k], 1 - lib, e]), e < 1e-9);
      if Pos('D', Cases[k]) > 0 then begin       //with Q = 0 and no Dirichlet face there is no unique answer
        e := Quad2DError(Cases[k], 0, 8, 11);
        AssertTrue(Format('%s, Q = 0 (libraries %d): error %.3g', [Cases[k], 1 - lib, e]), e < 1e-9);
      end;
    end;
  end;
end;

procedure TVMpoissonTests.TestLayoutRowsAreY;
var
  F, U, bx0, bx1, by0, by1: TVMobj;
  i, j: Integer;
const nx = 6; ny = 3;
begin
  //u = y only: every row of U is constant along the row and the rows differ.
  //-u'' = 0 with u(0) = 0, u(3) = 3: u = y. Rows are y, so U[j, i] = j.
  F := TVMobj.Create(ny + 1, nx + 1);
  bx0 := TVMobj.Create(1, ny + 1); bx1 := TVMobj.Create(1, ny + 1);
  by0 := TVMobj.Create(1, nx + 1); by1 := TVMobj.Create(1, nx + 1);
  for j := 0 to ny do begin bx0[0, j] := j; bx1[0, j] := j; end;
  for i := 0 to nx do begin by0[0, i] := 0; by1[0, i] := ny; end;
  AssertEquals(0, Helmholtz2D(F, 0, 12, 0, 3, 0, 'DDDD', bx0, bx1, by0, by1, U));
  for j := 0 to ny do
    for i := 0 to nx do AssertEquals(j*1.0, U[j, i], 1e-10);
end;

procedure TVMpoissonTests.TestLaplace;
var
  F, U, b0, b1, b2, b3: TVMobj;
  i, j: Integer;
  hx, hy, x, y: Double;
const nx = 10; ny = 7;
begin
  //x^2 - y^2 is harmonic: zero right-hand side, the solution is all boundary data
  hx := (BX - AX)/nx; hy := (BY - AY)/ny;
  F := TVMobj.Create(ny + 1, nx + 1);
  b0 := TVMobj.Create(1, ny + 1); b1 := TVMobj.Create(1, ny + 1);
  b2 := TVMobj.Create(1, nx + 1); b3 := TVMobj.Create(1, nx + 1);
  for j := 0 to ny do begin y := AY + j*hy; b0[0, j] := AX*AX - y*y; b1[0, j] := BX*BX - y*y; end;
  for i := 0 to nx do begin x := AX + i*hx; b2[0, i] := x*x - AY*AY; b3[0, i] := x*x - BY*BY; end;
  AssertEquals(0, Helmholtz2D(F, AX, BX, AY, BY, 0, 'DDDD', b0, b1, b2, b3, U));
  for j := 0 to ny do
    for i := 0 to nx do AssertEquals(Sqr(AX + i*hx) - Sqr(AY + j*hy), U[j, i], 1e-10);
end;

{ u = exp(0.3 x) cos(0.7 y) + 0.2 x y: smooth, not a polynomial }
function US(x, y: Double): Double;  begin Result := Exp(0.3*x)*Cos(0.7*y) + 0.2*x*y; end;
function USx(x, y: Double): Double; begin Result := 0.3*Exp(0.3*x)*Cos(0.7*y) + 0.2*y; end;
function USy(x, y: Double): Double; begin Result := -0.7*Exp(0.3*x)*Sin(0.7*y) + 0.2*x; end;
function USLap(x, y: Double): Double; begin Result := (0.09 - 0.49)*Exp(0.3*x)*Cos(0.7*y); end;

function TVMpoissonTests.Smooth2DError(const BC: string; Q: Double; nx, ny: Integer): Double;
var
  F, U, b0, b1, b2, b3: TVMobj;
  i, j: Integer;
  hx, hy, x, y: Double;
begin
  hx := (BX - AX)/nx; hy := (BY - AY)/ny;
  F := TVMobj.Create(ny + 1, nx + 1);
  b0 := TVMobj.Create(1, ny + 1); b1 := TVMobj.Create(1, ny + 1);
  b2 := TVMobj.Create(1, nx + 1); b3 := TVMobj.Create(1, nx + 1);
  for j := 0 to ny do
    for i := 0 to nx do begin
      x := AX + i*hx; y := AY + j*hy;
      F[j, i] := -USLap(x, y) + Q*US(x, y);
    end;
  for j := 0 to ny do begin
    y := AY + j*hy;
    if BC[1] = 'D' then b0[0, j] := US(AX, y) else b0[0, j] := -USx(AX, y);
    if BC[2] = 'D' then b1[0, j] := US(BX, y) else b1[0, j] := USx(BX, y);
  end;
  for i := 0 to nx do begin
    x := AX + i*hx;
    if BC[3] = 'D' then b2[0, i] := US(x, AY) else b2[0, i] := -USy(x, AY);
    if BC[4] = 'D' then b3[0, i] := US(x, BY) else b3[0, i] := USy(x, BY);
  end;
  AssertEquals(0, Helmholtz2D(F, AX, BX, AY, BY, Q, BC, b0, b1, b2, b3, U));
  Result := 0;
  for j := 0 to ny do
    for i := 0 to nx do Result := Max(Result, Abs(U[j, i] - US(AX + i*hx, AY + j*hy)));
end;

procedure TVMpoissonTests.TestConvergence2D;
const
  Cases: array[0..3] of string = ('DDDD', 'NNNN', 'DNND', 'NDDN');
var
  k: Integer;
  e1, e2: Double;
begin
  for k := 0 to High(Cases) do begin
    e1 := Smooth2DError(Cases[k], 1.5, 16, 12);
    e2 := Smooth2DError(Cases[k], 1.5, 32, 24);
    AssertTrue(Format('%s: errors %.3g, %.3g', [Cases[k], e1, e2]), e2 < 1e-3);
    AssertTrue(Format('%s: halving the grid divides the error by %.2f', [Cases[k], e1/e2]), (e1/e2 > 3.6) and (e1/e2 < 4.4));
  end;
end;

procedure TVMpoissonTests.TestPeriodic2D;
var
  F, U, b0, b1, b2, b3: TVMobj;
  i, j, nx, ny, pass, lib: Integer;
  hx, hy, x, y, kx, e, lam, uex: Double;
begin
  //u = sin(kx (x - AX)) (y^2 + 1), periodic in x. The grid function sin(kx x) is an exact
  //eigenvector of the second difference, with eigenvalue lam, and y^2 + 1 is differenced
  //exactly, so f = lam u - 2 sin(..) + Q u reproduces u to rounding. Even and odd nx.
  for lib := 0 to 1 do
    for pass := 0 to 1 do begin
      PoissonUseLibraries := lib = 0;
      if pass = 0 then nx := 12 else nx := 9;
      ny := 7;
      hx := (BX - AX)/nx; hy := (BY - AY)/ny;
      kx := 2*Pi/(BX - AX);
      lam := (2 - 2*Cos(kx*hx))/(hx*hx);
      F := TVMobj.Create(ny + 1, nx + 1);
      b0 := TVMobj.Create(1, ny + 1); b1 := TVMobj.Create(1, ny + 1);
      b2 := TVMobj.Create(1, nx + 1); b3 := TVMobj.Create(1, nx + 1);
      for j := 0 to ny do
        for i := 0 to nx do begin
          x := AX + i*hx; y := AY + j*hy;
          F[j, i] := Sin(kx*(x - AX))*(lam*(y*y + 1) - 2 + 0.75*(y*y + 1));
        end;
      for i := 0 to nx do begin
        x := AX + i*hx;
        b2[0, i] := Sin(kx*(x - AX))*(AY*AY + 1);      //Dirichlet at Y0
        b3[0, i] := Sin(kx*(x - AX))*2*BY;             //Neumann at Y1: +du/dy
      end;
      AssertEquals(0, Helmholtz2D(F, AX, BX, AY, BY, 0.75, 'PPDN', b0, b1, b2, b3, U));
      e := 0;
      for j := 0 to ny do
        for i := 0 to nx do begin
          uex := Sin(kx*(i*hx))*(Sqr(AY + j*hy) + 1);
          e := Max(e, Abs(U[j, i] - uex));
        end;
      AssertTrue(Format('periodic in x, nx = %d (libraries %d): error %.3g', [nx, 1 - lib, e]), e < 1e-9);
      for j := 0 to ny do AssertEquals('the end repeats the start', U[j, 0], U[j, nx], 1e-12);
    end;
end;

procedure TVMpoissonTests.TestPeriodicEndIgnored;
var
  R: TVMRandom;
  F, F2, U1, U2: TVMobj;
  i, j: Integer;
const nx = 8; ny = 6;
begin
  //the last point of a periodic direction is a copy of the first: whatever F holds there is not read
  R := TVMRandom.Create(5);
  try
    F := R.Gaussian(ny + 1, nx + 1);
  finally
    R.Free;
  end;
  F2 := CopyObj(F);
  for j := 0 to ny do F2[j, nx] := 1000 + j;
  for i := 0 to nx do F2[ny, i] := -500 - i;
  AssertEquals(0, Helmholtz2D(F, 0, 1, 0, 1, 2.0, 'PPPP', U1));
  AssertEquals(0, Helmholtz2D(F2, 0, 1, 0, 1, 2.0, 'PPPP', U2));
  for j := 0 to ny do
    for i := 0 to nx do AssertEquals(U1[j, i], U2[j, i], 1e-11);
end;

procedure TVMpoissonTests.TestSingular;
var
  F, U, U2, Z1, Z2: TVMobj;
  i, j, lib: Integer;
  hx, hy, s, r, rmax: Double;
const nx = 10; ny = 8;
begin
  //Neumann all round and Q = 0: u is fixed only up to a constant. Returns 1, the zero-mean solution.
  hx := 1.0/nx; hy := 2.0/ny;
  F := TVMobj.Create(ny + 1, nx + 1);
  for j := 0 to ny do
    for i := 0 to nx do F[j, i] := Cos(Pi*i/nx)*Cos(2*Pi*j/ny);   //sums to zero with the half weights: solvable
  Z1 := TVMobj.Create(1, ny + 1); Z2 := TVMobj.Create(1, nx + 1);
  for lib := 0 to 1 do begin
    PoissonUseLibraries := lib = 0;
    AssertEquals(1, Helmholtz2D(F, 0, 1, 0, 2, 0, 'NNNN', Z1, Z1, Z2, Z2, U));
    s := 0;
    for j := 0 to ny do
      for i := 0 to nx do s := s + U[j, i];
    AssertEquals('zero mean', 0.0, s/((nx + 1)*(ny + 1)), 1e-10);
    //it does satisfy the equation
    rmax := 0;
    for j := 1 to ny - 1 do
      for i := 1 to nx - 1 do begin
        r := -(U[j, i - 1] - 2*U[j, i] + U[j, i + 1])/(hx*hx) - (U[j - 1, i] - 2*U[j, i] + U[j + 1, i])/(hy*hy) - F[j, i];
        rmax := Max(rmax, Abs(r));
      end;
    AssertTrue('residual ' + FloatToStr(rmax), rmax < 1e-9);
    if lib = 0 then U2 := CopyObj(U)
    else
      for j := 0 to ny do
        for i := 0 to nx do AssertEquals('both bodies', U2[j, i], U[j, i], 1e-10);
  end;
  //periodic all round is singular too
  AssertEquals(1, Helmholtz2D(F, 0, 1, 0, 2, 0, 'PPPP', U));
  //but not with a Dirichlet face, nor with Q > 0
  AssertEquals(0, Helmholtz2D(F, 0, 1, 0, 2, 0, 'NNND', U));
  AssertEquals(0, Helmholtz2D(F, 0, 1, 0, 2, 0.5, 'NNNN', U));
end;

procedure TVMpoissonTests.TestNegativeQ;
var
  F, U: TVMobj;
begin
  //a negative Q is solved and flagged
  F := TVMobj.Create(6, 8);
  F[2, 3] := 1;
  AssertEquals(2, Helmholtz2D(F, 0, 1, 0, 1, -1.0, 'DDDD', U));
  AssertTrue(U[2, 3] <> 0);
end;

procedure TVMpoissonTests.TestHomogeneousOverload;
var
  R: TVMRandom;
  F, U1, U2, Z1, Z2: TVMobj;
  i, j: Integer;
const nx = 7; ny = 5;
begin
  R := TVMRandom.Create(11);
  try
    F := R.Gaussian(ny + 1, nx + 1);
  finally
    R.Free;
  end;
  Z1 := TVMobj.Create(1, ny + 1); Z2 := TVMobj.Create(1, nx + 1);
  AssertEquals(0, Helmholtz2D(F, 0, 1, 0, 1, 1.0, 'DNND', U1));
  AssertEquals(0, Helmholtz2D(F, 0, 1, 0, 1, 1.0, 'DNND', Z1, Z1, Z2, Z2, U2));
  for j := 0 to ny do
    for i := 0 to nx do AssertEquals(U2[j, i], U1[j, i], 1e-12);
  for j := 0 to ny do AssertEquals('zero on the Dirichlet face', 0.0, U1[j, 0], 0);
end;

{ u = x^2 + y^2 - 2 z^2 + x y + y z - x:  -Laplacian(u) = -(2 + 2 - 4) = 0 }
function U3(x, y, z: Double): Double;  begin Result := x*x + y*y - 2*z*z + x*y + y*z - x; end;
function U3x(x, y, z: Double): Double; begin Result := 2*x + y - 1; end;
function U3y(x, y, z: Double): Double; begin Result := 2*y + x + z; end;
function U3z(x, y, z: Double): Double; begin Result := -4*z + y; end;

function TVMpoissonTests.Quad3DError(const BC: string; Q: Double; nx, ny, nz: Integer): Double;
var
  F, U: TVMobj;
  b: array[0..5] of TVMobj;
  i, j, k: Integer;
  hx, hy, hz, x, y, z: Double;
begin
  hx := (BX - AX)/nx; hy := (BY - AY)/ny; hz := (BZ - AZ)/nz;
  F := TVMobj.Create((nz + 1)*(ny + 1), nx + 1);
  for k := 0 to nz do
    for j := 0 to ny do
      for i := 0 to nx do F[k*(ny + 1) + j, i] := Q*U3(AX + i*hx, AY + j*hy, AZ + k*hz);
  b[0] := TVMobj.Create(nz + 1, ny + 1); b[1] := TVMobj.Create(nz + 1, ny + 1);
  b[2] := TVMobj.Create(nz + 1, nx + 1); b[3] := TVMobj.Create(nz + 1, nx + 1);
  b[4] := TVMobj.Create(ny + 1, nx + 1); b[5] := TVMobj.Create(ny + 1, nx + 1);
  for k := 0 to nz do
    for j := 0 to ny do begin
      y := AY + j*hy; z := AZ + k*hz;
      if BC[1] = 'D' then b[0][k, j] := U3(AX, y, z) else b[0][k, j] := -U3x(AX, y, z);
      if BC[2] = 'D' then b[1][k, j] := U3(BX, y, z) else b[1][k, j] := U3x(BX, y, z);
    end;
  for k := 0 to nz do
    for i := 0 to nx do begin
      x := AX + i*hx; z := AZ + k*hz;
      if BC[3] = 'D' then b[2][k, i] := U3(x, AY, z) else b[2][k, i] := -U3y(x, AY, z);
      if BC[4] = 'D' then b[3][k, i] := U3(x, BY, z) else b[3][k, i] := U3y(x, BY, z);
    end;
  for j := 0 to ny do
    for i := 0 to nx do begin
      x := AX + i*hx; y := AY + j*hy;
      if BC[5] = 'D' then b[4][j, i] := U3(x, y, AZ) else b[4][j, i] := -U3z(x, y, AZ);
      if BC[6] = 'D' then b[5][j, i] := U3(x, y, BZ) else b[5][j, i] := U3z(x, y, BZ);
    end;
  AssertEquals(BC + ': return', 0, Helmholtz3D(F, nz + 1, AX, BX, AY, BY, AZ, BZ, Q, BC, b[0], b[1], b[2], b[3], b[4], b[5], U));
  AssertEquals((nz + 1)*(ny + 1), U.Rows);
  AssertEquals(nx + 1, U.Cols);
  Result := 0;
  for k := 0 to nz do
    for j := 0 to ny do
      for i := 0 to nx do
        Result := Max(Result, Abs(U[k*(ny + 1) + j, i] - U3(AX + i*hx, AY + j*hy, AZ + k*hz)));
end;

procedure TVMpoissonTests.TestQuadraticExact3D;
const
  Cases: array[0..5] of string = ('DDDDDD', 'NNNNNN', 'DNNDND', 'NDDNDN', 'NNDDNN', 'DDNNNN');
var
  k, lib: Integer;
  e: Double;
begin
  for lib := 0 to 1 do begin
    PoissonUseLibraries := lib = 0;
    for k := 0 to High(Cases) do begin
      e := Quad3DError(Cases[k], 1.2, 6, 5, 4);
      AssertTrue(Format('%s, Q = 1.2 (libraries %d): error %.3g', [Cases[k], 1 - lib, e]), e < 1e-9);
    end;
    e := Quad3DError('DNNDND', 0, 5, 7, 6);
    AssertTrue(Format('Poisson, mixed (libraries %d): error %.3g', [1 - lib, e]), e < 1e-9);
  end;
end;

procedure TVMpoissonTests.TestConvergence3D;
  function Err(n: Integer): Double;
  var
    F, U: TVMobj;
    i, j, k: Integer;
    h: Double;
  begin
    //u = sin(pi x) sin(pi y) sin(pi z) on the unit cube, zero on the boundary: -Laplacian(u) = 3 pi^2 u
    h := 1.0/n;
    F := TVMobj.Create((n + 1)*(n + 1), n + 1);
    for k := 0 to n do
      for j := 0 to n do
        for i := 0 to n do F[k*(n + 1) + j, i] := 3*Pi*Pi*Sin(Pi*i*h)*Sin(Pi*j*h)*Sin(Pi*k*h);
    AssertEquals(0, Helmholtz3D(F, n + 1, 0, 1, 0, 1, 0, 1, 0, 'DDDDDD', U));
    Result := 0;
    for k := 0 to n do
      for j := 0 to n do
        for i := 0 to n do Result := Max(Result, Abs(U[k*(n + 1) + j, i] - Sin(Pi*i*h)*Sin(Pi*j*h)*Sin(Pi*k*h)));
  end;
var
  e1, e2: Double;
begin
  e1 := Err(8);
  e2 := Err(16);
  AssertTrue(Format('errors %.3g, %.3g', [e1, e2]), e2 < 5e-3);
  AssertTrue(Format('halving the grid divides the error by %.2f', [e1/e2]), (e1/e2 > 3.6) and (e1/e2 < 4.4));
end;

procedure TVMpoissonTests.TestSinglePrecision;
var
  F, U, b0, b1, b2, b3, F3, U3s: TVMobjS;
  i, j, k, lib: Integer;
  hx, hy, x, y, e: Double;
const nx = 9; ny = 6; n3 = 5;
begin
  hx := (BX - AX)/nx; hy := (BY - AY)/ny;
  F := TVMobjS.Create(ny + 1, nx + 1);
  b0 := TVMobjS.Create(1, ny + 1); b1 := TVMobjS.Create(1, ny + 1);
  b2 := TVMobjS.Create(1, nx + 1); b3 := TVMobjS.Create(1, nx + 1);
  for j := 0 to ny do
    for i := 0 to nx do F[j, i] := 2 + 1.5*UQ(AX + i*hx, AY + j*hy);
  for j := 0 to ny do begin
    y := AY + j*hy;
    b0[0, j] := UQ(AX, y);            //Dirichlet
    b1[0, j] := UQx(BX, y);           //Neumann, outward
  end;
  for i := 0 to nx do begin
    x := AX + i*hx;
    b2[0, i] := -UQy(x, AY);          //Neumann, outward
    b3[0, i] := UQ(x, BY);            //Dirichlet
  end;
  for lib := 0 to 1 do begin
    PoissonUseLibraries := lib = 0;
    AssertEquals(0, Helmholtz2D(F, AX, BX, AY, BY, 1.5, 'DNND', b0, b1, b2, b3, U));
    e := 0;
    for j := 0 to ny do
      for i := 0 to nx do e := Max(e, Abs(U[j, i] - UQ(AX + i*hx, AY + j*hy)));
    AssertTrue(Format('single 2D (libraries %d): error %.3g', [1 - lib, e]), e < 2e-3);
    //3D, zero boundary data: against the double-precision answer's own known form
    F3 := TVMobjS.Create((n3 + 1)*(n3 + 1), n3 + 1);
    for k := 0 to n3 do
      for j := 0 to n3 do
        for i := 0 to n3 do F3[k*(n3 + 1) + j, i] := Sin(Pi*i/n3)*Sin(Pi*j/n3)*Sin(Pi*k/n3);
    AssertEquals(0, Helmholtz3D(F3, n3 + 1, 0, 1, 0, 1, 0, 1, 0, 'DDDDDD', U3s));
    //that right-hand side is an eigenvector of the discrete operator: u = f / (3 lam), lam = (2 - 2 cos(pi/n))/h^2
    e := 0;
    for k := 0 to n3 do
      for j := 0 to n3 do
        for i := 0 to n3 do
          e := Max(e, Abs(U3s[k*(n3 + 1) + j, i] - F3[k*(n3 + 1) + j, i]/(3*(2 - 2*Cos(Pi/n3))*n3*n3)));
    AssertTrue(Format('single 3D (libraries %d): error %.3g', [1 - lib, e]), e < 1e-5);
  end;
end;

procedure TVMpoissonTests.TestBodiesAgree2D;
const
  Pairs: array[0..4] of string = ('DD', 'DN', 'ND', 'NN', 'PP');
  Sizes: array[0..3, 0..1] of Integer = ((7, 10), (8, 5), (6, 9), (12, 12));
var
  R: TVMRandom;
  F, U1, U2, b0, b1, b2, b3: TVMobj;
  a, b, sz, i, nx, ny, r1, r2: Integer;
  q, d: Double;
  BC: string;
begin
  R := TVMRandom.Create(42);
  try
    for a := 0 to 4 do
      for b := 0 to 4 do
        for sz := 0 to 3 do begin
          BC := Pairs[a] + Pairs[b];
          nx := Sizes[sz, 0]; ny := Sizes[sz, 1];
          if Odd(sz) then q := 0 else q := 1.3;
          F := R.Gaussian(ny + 1, nx + 1);
          b0 := R.Gaussian(1, ny + 1); b1 := R.Gaussian(1, ny + 1);
          b2 := R.Gaussian(1, nx + 1); b3 := R.Gaussian(1, nx + 1);
          //where two Dirichlet faces meet their data must agree
          b2[0, 0] := b0[0, 0]; b3[0, 0] := b0[0, ny]; b2[0, nx] := b1[0, 0]; b3[0, nx] := b1[0, ny];
          PoissonUseLibraries := True;
          r1 := Helmholtz2D(F, AX, BX, AY, BY, q, BC, b0, b1, b2, b3, U1);
          PoissonUseLibraries := False;
          r2 := Helmholtz2D(F, AX, BX, AY, BY, q, BC, b0, b1, b2, b3, U2);
          AssertEquals(BC + ': same return', r2, r1);
          d := 0;
          for i := 0 to (nx + 1)*(ny + 1) - 1 do d := Max(d, Abs(U1[i div (nx + 1), i mod (nx + 1)] - U2[i div (nx + 1), i mod (nx + 1)]));
          AssertTrue(Format('%s, %d x %d, Q = %.1f: the two bodies differ by %.3g', [BC, nx, ny, q, d]), d < 1e-9);
        end;
  finally
    R.Free;
  end;
end;

procedure TVMpoissonTests.TestBodiesAgree3D;
const
  Cases: array[0..11] of string = ('DDDDDD', 'NNNNNN', 'PPPPPP', 'NDDNPP', 'PPNNDN', 'DNNDND', 'DDPPDD', 'DDDDPP', 'PPDDNN', 'NNPPPP', 'DNPPND', 'PPNNPP');
  Sizes: array[0..2, 0..2] of Integer = ((5, 6, 4), (6, 5, 7), (4, 4, 6));
var
  R: TVMRandom;
  F, U1, U2: TVMobj;
  b: array[0..5] of TVMobj;
  c, sz, i, nx, ny, nz, r1, r2: Integer;
  q, d: Double;
begin
  R := TVMRandom.Create(4242);
  try
    for c := 0 to High(Cases) do
      for sz := 0 to 2 do begin
        nx := Sizes[sz, 0]; ny := Sizes[sz, 1]; nz := Sizes[sz, 2];
        if sz = 1 then q := 0 else q := 0.8;
        F := R.Gaussian((nz + 1)*(ny + 1), nx + 1);
        b[0] := R.Gaussian(nz + 1, ny + 1); b[1] := R.Gaussian(nz + 1, ny + 1);
        b[2] := R.Gaussian(nz + 1, nx + 1); b[3] := R.Gaussian(nz + 1, nx + 1);
        b[4] := R.Gaussian(ny + 1, nx + 1); b[5] := R.Gaussian(ny + 1, nx + 1);
        PoissonUseLibraries := True;
        r1 := Helmholtz3D(F, nz + 1, 0, 1, 0, 2, -1, 0.5, q, Cases[c], b[0], b[1], b[2], b[3], b[4], b[5], U1);
        PoissonUseLibraries := False;
        r2 := Helmholtz3D(F, nz + 1, 0, 1, 0, 2, -1, 0.5, q, Cases[c], b[0], b[1], b[2], b[3], b[4], b[5], U2);
        AssertEquals(Cases[c] + ': same return', r2, r1);
        d := 0;
        //Dirichlet data that disagrees along an edge is taken differently by the two; compare off the edges
        for i := 0 to U1.Rows*U1.Cols - 1 do
          if not (((i mod (nx + 1)) in [0, nx]) and (((i div (nx + 1)) mod (ny + 1)) in [0, ny]))
             and not (((i mod (nx + 1)) in [0, nx]) and (((i div (nx + 1)) div (ny + 1)) in [0, nz]))
             and not ((((i div (nx + 1)) mod (ny + 1)) in [0, ny]) and (((i div (nx + 1)) div (ny + 1)) in [0, nz])) then
            d := Max(d, Abs(U1[i div (nx + 1), i mod (nx + 1)] - U2[i div (nx + 1), i mod (nx + 1)]));
        AssertTrue(Format('%s, %d x %d x %d, Q = %.1f: the two bodies differ by %.3g', [Cases[c], nx, ny, nz, q, d]), d < 1e-9);
      end;
  finally
    R.Free;
  end;
end;

procedure TVMpoissonTests.Raise_BadLetter;
var U: TVMobj;
begin
  Helmholtz2D(TVMobj.Create(5, 5), 0, 1, 0, 1, 0, 'DDXD', U);
end;

procedure TVMpoissonTests.Raise_HalfPeriodic;
var U: TVMobj;
begin
  Helmholtz2D(TVMobj.Create(5, 5), 0, 1, 0, 1, 0, 'DPDD', U);
end;

procedure TVMpoissonTests.Raise_WrongLength;
var U: TVMobj;
begin
  Helmholtz2D(TVMobj.Create(5, 5), 0, 1, 0, 1, 0, 'DDDDDD', U);
end;

procedure TVMpoissonTests.Raise_WrongBoundarySize;
var U, B4, B5: TVMobj;
begin
  //6 columns: the Y faces need 6 values, not 5
  B5 := TVMobj.Create(1, 5); B4 := TVMobj.Create(1, 5);
  Helmholtz2D(TVMobj.Create(5, 6), 0, 1, 0, 1, 0, 'DDDD', B5, B5, B4, B4, U);
end;

procedure TVMpoissonTests.Raise_TooSmall;
var U: TVMobj;
begin
  Helmholtz2D(TVMobj.Create(2, 5), 0, 1, 0, 1, 0, 'DDDD', U);
end;

procedure TVMpoissonTests.Raise_BadPlanes;
var U: TVMobj;
begin
  //10 rows are not a whole number of 4 planes
  Helmholtz3D(TVMobj.Create(10, 5), 4, 0, 1, 0, 1, 0, 1, 0, 'DDDDDD', U);
end;

procedure TVMpoissonTests.TestAsserts;
begin
  AssertException(EAssertionFailed, @Raise_BadLetter);
  AssertException(EAssertionFailed, @Raise_HalfPeriodic);
  AssertException(EAssertionFailed, @Raise_WrongLength);
  AssertException(EAssertionFailed, @Raise_WrongBoundarySize);
  AssertException(EAssertionFailed, @Raise_TooSmall);
  AssertException(EAssertionFailed, @Raise_BadPlanes);
end;

initialization
  RegisterTest(TVMpoissonTests);

end.
