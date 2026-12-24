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

unit newVMsparseSolverTests;

{*******************************************************************************

     FPCUnit tests for newVMsparseSolvers.pas and for the methods added to
     newVMsparse's TPardisoFactor with it (SolveMulti, SolveTranspose,
     Inertia).

     Every answer is checked against something independent: the iterative
     solvers against PARDISO, sparse QR against the dense normal equations,
     the eigenvalue and singular value routines against newVMlapack's dense
     EigSym, EigSymGen and SVD, and vectors by putting them back into the
     equation they should satisfy. The MKL conjugate-gradient loop and the
     plain-Pascal one are run against each other.

     Without MKL's sparse solvers (PUREPASCAL) only the CG tests exist.

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

{$I newVMConfig.inc}
{$IFDEF HAVE_MKL}
  {$IFNDEF PUREPASCAL}
    {$DEFINE USE_MKL_SPARSE_SOLVERS}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, fpcunit, testregistry,
  OneAPI, newVM, newVMlapack, newVMsparse, newVMsparseSolvers;

type

  { TVMSparseSolverTests }

  TVMSparseSolverTests = class(TTestCase)
  private
    procedure Raise_CGWithILUT;
    procedure Raise_CGNotSquare;
    procedure Raise_CGWrongB;
    procedure Raise_CGNotConverged;
  {$IFDEF USE_MKL_SPARSE_SOLVERS}
    procedure Raise_GMRESNotConverged;
    procedure Raise_QRWide;
    procedure Raise_EigNotSymmetric;
    procedure Raise_EigKTooBig;
    procedure Raise_FeastSubspaceTooSmall;
  {$ENDIF}
  protected
    procedure TearDown; override;
  published
    procedure TestIsSymmetric;
    procedure TestCGAgainstDirect;
    procedure TestCGBodiesAgree;
    procedure TestCGPreconditioningHelps;
    procedure TestCGNotConverged;
    procedure TestCGZeroRightHandSide;
    procedure TestCGAsserts;
    procedure TestIterativeSolveChoosesMethod;
    procedure TestFGMRESHonoursTol;
    procedure TestPardisoSolveMulti;
  {$IFDEF HAVE_MKL}
    procedure TestPardisoSolveTranspose;
    procedure TestPardisoInertia;
  {$ENDIF}
  {$IFDEF USE_MKL_SPARSE_SOLVERS}
    procedure TestGMRESAgainstDirect;
    procedure TestGMRESILUTBeatsILU0;
    procedure TestGMRESNotConverged;
    procedure TestQRLeastSquares;
    procedure TestQRSquareAndRowVector;
    procedure TestEigSymLargestAndSmallest;
    procedure TestEigSymGen;
    procedure TestEigInterval;
    procedure TestEigIntervalGen;
    procedure TestSVD;
    procedure TestSolverAsserts;
  {$ENDIF}
  end;

implementation

type
  TTrip = record
    R, C: TIntegerArray;
    V: TDoubleArray;
    Count, Rows, Cols: Integer;
  end;

var
  Seed: Cardinal = 12345;

function Rnd: Double;       // repeatable, in (-1, 1)
begin
  Seed := Seed*1664525 + 1013904223;
  Result := (Seed shr 8)/8388608.0 - 1.0;
end;

procedure TInit(out T: TTrip; Rows, Cols: Integer);
begin
  T.Count := 0; T.Rows := Rows; T.Cols := Cols;
  SetLength(T.R, 16); SetLength(T.C, 16); SetLength(T.V, 16);
end;

procedure TAdd(var T: TTrip; r, c: Integer; v: Double);
begin
  if T.Count = Length(T.R) then begin
    SetLength(T.R, 2*T.Count); SetLength(T.C, 2*T.Count); SetLength(T.V, 2*T.Count);
  end;
  T.R[T.Count] := r; T.C[T.Count] := c; T.V[T.Count] := v;
  Inc(T.Count);
end;

function TSparse(var T: TTrip): TVMSparseMtx;
begin
  SetLength(T.R, T.Count); SetLength(T.C, T.Count); SetLength(T.V, T.Count);
  Result := TripletsToSparse(T.Rows, T.Cols, T.R, T.C, T.V);
end;

function TDense(const T: TTrip): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(T.Rows, T.Cols);
  for i := 0 to T.Rows*T.Cols - 1 do Result.DataPtr[i] := 0;
  for i := 0 to T.Count - 1 do Result[T.R[i], T.C[i]] := Result[T.R[i], T.C[i]] + T.V[i];
end;

{ the 5-point Laplacian on a g x g grid, times Scale[i] Scale[j] when Uneven
  (still symmetric positive definite, but with a diagonal that varies a lot);
  Wind adds a first difference in one direction and makes it unsymmetric }
function Grid(g: Integer; Uneven: Boolean; Wind: Double): TTrip;
var
  i, j, r: Integer;
  function Sc(k: Integer): Double;
  begin
    if Uneven then Result := 1 + 4*((k*7) mod 5) else Result := 1;
  end;
begin
  TInit(Result, g*g, g*g);
  for i := 0 to g - 1 do
    for j := 0 to g - 1 do begin
      r := i*g + j;
      if i > 0 then TAdd(Result, r, r - g, -1*Sc(r)*Sc(r - g));
      if j > 0 then TAdd(Result, r, r - 1, (-1 - Wind)*Sc(r)*Sc(r - 1));
      TAdd(Result, r, r, 4*Sc(r)*Sc(r));
      if j < g - 1 then TAdd(Result, r, r + 1, (-1 + Wind)*Sc(r)*Sc(r + 1));
      if i < g - 1 then TAdd(Result, r, r + g, -1*Sc(r)*Sc(r + g));
    end;
end;

{ a mass-like matrix on the same grid: symmetric positive definite, not diagonal }
function Mass(g: Integer): TTrip;
var
  i, j, r: Integer;
begin
  TInit(Result, g*g, g*g);
  for i := 0 to g - 1 do
    for j := 0 to g - 1 do begin
      r := i*g + j;
      if j > 0 then TAdd(Result, r, r - 1, 0.5);
      TAdd(Result, r, r, 2 + 0.1*(r mod 4));
      if j < g - 1 then TAdd(Result, r, r + 1, 0.5);
    end;
end;

{ Rows x Cols with a full diagonal band and a few random entries in each row }
function Tall(Rows, Cols: Integer): TTrip;
var
  r, k: Integer;
begin
  Seed := 777;
  TInit(Result, Rows, Cols);
  for r := 0 to Rows - 1 do begin
    TAdd(Result, r, r mod Cols, 3 + Rnd);
    for k := 1 to 3 do TAdd(Result, r, Trunc((Rnd + 1)*0.5*Cols) mod Cols, Rnd);
  end;
end;

function Rhs(n: Integer): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(n, 1);
  for i := 0 to n - 1 do Result.DataPtr[i] := Sin(0.37*i) + 0.2;
end;

function RelDiff(const X, Y: TVMobj): Double;
var
  i: Integer;
  d, s: Double;
begin
  d := 0; s := 0;
  for i := 0 to X.Rows*X.Cols - 1 do begin
    d := Max(d, Abs(X.DataPtr[i] - Y.DataPtr[i]));
    s := Max(s, Abs(Y.DataPtr[i]));
  end;
  if s > 0 then Result := d/s else Result := d;
end;

function Column(const M: TVMobj; c: Integer): TVMobj;
var
  r: Integer;
begin
  Result := TVMobj.Create(M.Rows, 1);
  for r := 0 to M.Rows - 1 do Result.DataPtr[r] := M[r, c];
end;

{ largest entry of A v - lambda B v (B the identity when HaveB is False) }
function EigResidual(const A, B: TVMSparseMtx; HaveB: Boolean; const V: TVMobj; c: Integer; Lambda: Double): Double;
var
  x, ax, bx: TVMobj;
  i: Integer;
begin
  x := Column(V, c);
  ax := SparseMatMult(A, x);
  if HaveB then bx := SparseMatMult(B, x) else bx := x;
  Result := 0;
  for i := 0 to x.Rows - 1 do Result := Max(Result, Abs(ax.DataPtr[i] - Lambda*bx.DataPtr[i]));
end;

procedure TVMSparseSolverTests.TearDown;
begin
  SparseSolversUseLibraries := True;
end;

procedure TVMSparseSolverTests.TestIsSymmetric;
var
  T: TTrip;
begin
  T := Grid(6, True, 0);
  AssertTrue('Laplacian', SparseIsSymmetric(TSparse(T)));
  T := Grid(6, False, 0.3);
  AssertFalse('with wind', SparseIsSymmetric(TSparse(T)));
  // an entry with no partner on the other side
  T := Grid(4, False, 0);
  TAdd(T, 0, 15, 0.5);
  AssertFalse('unpaired above', SparseIsSymmetric(TSparse(T)));
  T := Grid(4, False, 0);
  TAdd(T, 15, 0, 0.5);
  AssertFalse('unpaired below', SparseIsSymmetric(TSparse(T)));
  T := Tall(8, 5);
  AssertFalse('not square', SparseIsSymmetric(TSparse(T)));
end;

procedure TVMSparseSolverTests.TestCGAgainstDirect;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, x, ref: TVMobj;
  Info: TSparseSolveInfo;
  p: TSparsePrecond;
  lib: Integer;
begin
  T := Grid(20, True, 0);
  A := TSparse(T);
  b := Rhs(A.Rows);
  ref := PardisoSolve(A, b, True);
  for lib := 0 to 1 do begin
    SparseSolversUseLibraries := lib = 0;
    for p := spNone to spILU0 do begin
      x := CGSolve(A, b, Info, p, 5000, 1e-10);
      AssertTrue(Format('precond %d lib %d converged', [Ord(p), 1 - lib]), Info.Converged);
      AssertTrue(Format('precond %d lib %d: residual %.3g', [Ord(p), 1 - lib, Info.Residual]), Info.Residual < 1.01e-10);
      AssertTrue(Format('precond %d lib %d: differs from PARDISO by %.3g', [Ord(p), 1 - lib, RelDiff(x, ref)]),
        RelDiff(x, ref) < 1e-7);
      AssertEquals(A.Rows, x.Rows);
      AssertEquals(1, x.Cols);
    end;
  end;
  // the overload without Info, and a row-vector right-hand side
  x := CGSolve(A, b.Transpose, spILU0, 5000, 1e-10);
  AssertTrue(RelDiff(x, ref) < 1e-7);
end;

procedure TVMSparseSolverTests.TestCGBodiesAgree;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, x1, x2: TVMobj;
  I1, I2: TSparseSolveInfo;
  p: TSparsePrecond;
begin
  T := Grid(24, True, 0);
  A := TSparse(T);
  b := Rhs(A.Rows);
  for p := spNone to spILU0 do begin
    SparseSolversUseLibraries := True;
    x1 := CGSolve(A, b, I1, p, 5000, 1e-9);
    SparseSolversUseLibraries := False;
    x2 := CGSolve(A, b, I2, p, 5000, 1e-9);
    AssertTrue(I1.Converged and I2.Converged);
    // the same recurrence and the same stopping rule: the counts can differ
    // only through rounding near the threshold
    AssertTrue(Format('precond %d: %d and %d iterations', [Ord(p), I1.Iterations, I2.Iterations]),
      Abs(I1.Iterations - I2.Iterations) <= 1);
    AssertTrue(Format('precond %d: solutions differ by %.3g', [Ord(p), RelDiff(x1, x2)]), RelDiff(x1, x2) < 1e-6);
  end;
end;

procedure TVMSparseSolverTests.TestCGPreconditioningHelps;
var
  T: TTrip;
  A: TVMSparseMtx;
  b: TVMobj;
  I0, I1, I2: TSparseSolveInfo;
  lib: Integer;
begin
  T := Grid(30, True, 0);
  A := TSparse(T);
  b := Rhs(A.Rows);
  for lib := 0 to 1 do begin
    SparseSolversUseLibraries := lib = 0;
    CGSolve(A, b, I0, spNone, 20000, 1e-8);
    CGSolve(A, b, I1, spJacobi, 20000, 1e-8);
    CGSolve(A, b, I2, spILU0, 20000, 1e-8);
    AssertTrue(I0.Converged and I1.Converged and I2.Converged);
    AssertTrue(Format('none %d, Jacobi %d, ILU0 %d', [I0.Iterations, I1.Iterations, I2.Iterations]),
      (I1.Iterations < I0.Iterations) and (I2.Iterations < I1.Iterations));
  end;
end;

procedure TVMSparseSolverTests.Raise_CGNotConverged;
var
  T: TTrip;
  A: TVMSparseMtx;
begin
  T := Grid(20, True, 0);
  A := TSparse(T);
  CGSolve(A, Rhs(A.Rows), spNone, 3, 1e-12);
end;

procedure TVMSparseSolverTests.TestCGNotConverged;
var
  T: TTrip;
  A: TVMSparseMtx;
  Info: TSparseSolveInfo;
  lib: Integer;
begin
  T := Grid(20, True, 0);
  A := TSparse(T);
  for lib := 0 to 1 do begin
    SparseSolversUseLibraries := lib = 0;
    CGSolve(A, Rhs(A.Rows), Info, spNone, 3, 1e-12);
    AssertFalse(Info.Converged);
    AssertEquals(3, Info.Iterations);
    AssertTrue(Info.Residual > 1e-6);
    AssertException('the overload without Info raises', Exception, @Raise_CGNotConverged);
  end;
end;

procedure TVMSparseSolverTests.TestCGZeroRightHandSide;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, x: TVMobj;
  Info: TSparseSolveInfo;
  i, lib: Integer;
begin
  T := Grid(8, False, 0);
  A := TSparse(T);
  b := TVMobj.Create(A.Rows, 1);
  for i := 0 to A.Rows - 1 do b.DataPtr[i] := 0;
  for lib := 0 to 1 do begin
    SparseSolversUseLibraries := lib = 0;
    x := CGSolve(A, b, Info);
    AssertTrue(Info.Converged);
    AssertEquals(0, Info.Iterations);
    for i := 0 to A.Rows - 1 do AssertEquals(0.0, x.DataPtr[i], 0.0);
  end;
end;

procedure TVMSparseSolverTests.Raise_CGWithILUT;
var T: TTrip; A: TVMSparseMtx;
begin
  T := Grid(5, False, 0); A := TSparse(T);
  CGSolve(A, Rhs(25), spILUT);
end;

procedure TVMSparseSolverTests.Raise_CGNotSquare;
var T: TTrip; A: TVMSparseMtx;
begin
  T := Tall(8, 5); A := TSparse(T);
  CGSolve(A, Rhs(8));
end;

procedure TVMSparseSolverTests.Raise_CGWrongB;
var T: TTrip; A: TVMSparseMtx;
begin
  T := Grid(5, False, 0); A := TSparse(T);
  CGSolve(A, Rhs(24));
end;

procedure TVMSparseSolverTests.TestCGAsserts;
begin
  AssertException(EAssertionFailed, @Raise_CGWithILUT);
  AssertException(EAssertionFailed, @Raise_CGNotSquare);
  AssertException(EAssertionFailed, @Raise_CGWrongB);
end;

procedure TVMSparseSolverTests.TestIterativeSolveChoosesMethod;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, x: TVMobj;
  Method: string;
  i: Integer;
begin
  // symmetric: conjugate gradients
  T := Grid(15, True, 0);
  A := TSparse(T);
  b := Rhs(A.Rows);
  x := SparseIterativeSolve(A, b, Method);
  AssertEquals('CG', Method);
  AssertTrue(RelDiff(x, PardisoSolve(A, b, True)) < 1e-8);
  // symmetric but for rounding-sized differences, as a penalty-method matrix is
  T := Grid(15, True, 0);
  for i := 0 to T.Count - 1 do
    if T.C[i] > T.R[i] then T.V[i] := T.V[i]*(1 + 1e-8);
  A := TSparse(T);
  x := SparseIterativeSolve(A, b, Method);
  AssertEquals('CG', Method);
  AssertTrue(RelDiff(x, PardisoSolve(A, b, False)) < 1e-8);
  // not symmetric: GMRES
  T := Grid(15, True, 0.5);
  A := TSparse(T);
  x := SparseIterativeSolve(A, b, Method);
  AssertEquals('GMRES', Method);
  AssertTrue(RelDiff(x, PardisoSolve(A, b, False)) < 1e-8);
  // symmetric and indefinite: whichever method ends up answering (CG can
  // get there on a small matrix), the answer must be right
  T := Grid(6, False, 0);
  for i := 0 to 35 do TAdd(T, i, i, -3.3);
  A := TSparse(T);
  b := Rhs(A.Rows);
  x := SparseIterativeSolve(A, b, Method);
  AssertTrue((Method = 'CG') or (Method = 'GMRES'));
  AssertTrue(Format('indefinite: %.3g', [RelDiff(x, PardisoSolve(A, b, False))]), RelDiff(x, PardisoSolve(A, b, False)) < 1e-7);
  // the overload without Method
  T := Grid(8, False, 0);
  A := TSparse(T);
  b := Rhs(A.Rows);
  AssertTrue(RelDiff(SparseIterativeSolve(A, b), PardisoSolve(A, b, True)) < 1e-8);
end;

{ newVMsparse's FGMRESSolve ignored its Tol until 2026-12-24 (MKL body) }
procedure TVMSparseSolverTests.TestFGMRESHonoursTol;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, ref, loose, tight: TVMobj;
  dl, dt: Double;
begin
  T := Grid(30, True, 0.5);
  A := TSparse(T);
  b := Rhs(A.Rows);
  ref := PardisoSolve(A, b, False);
  loose := FGMRESSolve(A, b, True, 5000, 1e-3);
  tight := FGMRESSolve(A, b, True, 5000, 1e-11);
  dl := RelDiff(loose, ref); dt := RelDiff(tight, ref);
  AssertTrue(Format('tight %.3g', [dt]), dt < 1e-8);
  AssertTrue(Format('loose %.3g is no better than tight %.3g: Tol was not used', [dl, dt]), dl > 100*dt);
  AssertTrue(Format('loose %.3g', [dl]), dl < 1e-1);
end;

procedure TVMSparseSolverTests.TestPardisoSolveMulti;
const
  MTypes: array[0..2] of Integer = (11, 2, -2);
var
  T: TTrip;
  A: TVMSparseMtx;
  F: TPardisoFactor;
  B, X, x1: TVMobj;
  r, c, k: Integer;
begin
  T := Grid(12, True, 0);
  A := TSparse(T);
  B := TVMobj.Create(A.Rows, 3);
  for r := 0 to A.Rows - 1 do
    for c := 0 to 2 do B[r, c] := Sin(0.1*r*(c + 1)) + c;
  for k := 0 to High(MTypes) do begin
    F := TPardisoFactor.Create(A, MTypes[k]);
    try
      X := F.SolveMulti(B);
      AssertEquals(A.Rows, X.Rows);
      AssertEquals(3, X.Cols);
      for c := 0 to 2 do begin
        x1 := F.Solve(Column(B, c));
        AssertTrue(Format('mtype %d column %d: %.3g', [MTypes[k], c, RelDiff(Column(X, c), x1)]),
          RelDiff(Column(X, c), x1) < 1e-12);
      end;
      // B itself is not changed
      AssertEquals(Sin(0.1*5*2) + 1, B[5, 1], 0.0);
    finally
      F.Free;
    end;
  end;
end;

{$IFDEF HAVE_MKL}
procedure TVMSparseSolverTests.TestPardisoSolveTranspose;
var
  T, TT: TTrip;
  A, AT: TVMSparseMtx;
  F, FT: TPardisoFactor;
  b, x, ref, plain: TVMobj;
  i: Integer;
begin
  T := Grid(12, True, 0.4);
  TInit(TT, T.Rows, T.Cols);
  for i := 0 to T.Count - 1 do TAdd(TT, T.C[i], T.R[i], T.V[i]);
  A := TSparse(T); AT := TSparse(TT);
  b := Rhs(A.Rows);
  F := TPardisoFactor.Create(A, 11);
  FT := TPardisoFactor.Create(AT, 11);
  try
    ref := FT.Solve(b);
    x := F.SolveTranspose(b);
    AssertTrue(Format('transposed solve differs by %.3g', [RelDiff(x, ref)]), RelDiff(x, ref) < 1e-10);
    // the matrix is far from symmetric, so this would catch a solve that ignored the request
    plain := F.Solve(b);
    AssertTrue(RelDiff(plain, ref) > 1e-3);
    // and the ordinary solve still works afterwards
    AssertTrue(RelDiff(F.Solve(b), plain) < 1e-14);
  finally
    F.Free; FT.Free;
  end;
end;

procedure TVMSparseSolverTests.TestPardisoInertia;
var
  T: TTrip;
  A: TVMSparseMtx;
  F: TPardisoFactor;
  W, V: TVMobj;
  i, below, pos, neg, k: Integer;
  sigma: Double;
const
  Shifts: array[0..2] of Double = (0.9, 3.7, 6.05);
begin
  T := Grid(9, False, 0);
  AssertEquals(0, EigSym(TDense(T), W, V));
  for k := 0 to High(Shifts) do begin
    sigma := Shifts[k];
    T := Grid(9, False, 0);
    for i := 0 to 80 do TAdd(T, i, i, -sigma);
    A := TSparse(T);
    below := 0;
    for i := 0 to 80 do if W.DataPtr[i] < sigma then Inc(below);
    F := TPardisoFactor.Create(A, -2);
    try
      F.Inertia(pos, neg);
      AssertEquals(Format('eigenvalues below %.2f', [sigma]), below, neg);
      AssertEquals(81 - below, pos);
    finally
      F.Free;
    end;
  end;
end;
{$ENDIF}

{$IFDEF USE_MKL_SPARSE_SOLVERS}
procedure TVMSparseSolverTests.TestGMRESAgainstDirect;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, x, ref, old: TVMobj;
  Info: TSparseSolveInfo;
  p: TSparsePrecond;
begin
  T := Grid(20, True, 0.5);
  A := TSparse(T);
  b := Rhs(A.Rows);
  ref := PardisoSolve(A, b, False);
  for p := spNone to spILUT do begin
    x := GMRESSolve(A, b, Info, p, 5000, 1e-10);
    AssertTrue(Format('precond %d converged', [Ord(p)]), Info.Converged);
    AssertTrue(Format('precond %d: residual %.3g', [Ord(p), Info.Residual]), Info.Residual < 1.01e-10);
    AssertTrue(Format('precond %d: differs from PARDISO by %.3g', [Ord(p), RelDiff(x, ref)]), RelDiff(x, ref) < 1e-7);
    AssertTrue(Info.Iterations > 0);
  end;
  // newVMsparse's FGMRESSolve is the same iteration with ILU0
  old := FGMRESSolve(A, b, True, 5000, 1e-10);
  x := GMRESSolve(A, b.Transpose, spILU0, 5000, 1e-10);
  AssertTrue(Format('differs from FGMRESSolve by %.3g', [RelDiff(x, old)]), RelDiff(x, old) < 1e-8);
end;

procedure TVMSparseSolverTests.TestGMRESILUTBeatsILU0;
var
  T: TTrip;
  A: TVMSparseMtx;
  b: TVMobj;
  I0, I1, I2, I3: TSparseSolveInfo;
begin
  T := Grid(40, True, 0.5);
  A := TSparse(T);
  b := Rhs(A.Rows);
  GMRESSolve(A, b, I0, spNone, 20000, 1e-8);
  GMRESSolve(A, b, I1, spJacobi, 20000, 1e-8);
  GMRESSolve(A, b, I2, spILU0, 20000, 1e-8);
  GMRESSolve(A, b, I3, spILUT, 20000, 1e-8, 150, 1e-6, 20);
  AssertTrue(I0.Converged and I1.Converged and I2.Converged and I3.Converged);
  AssertTrue(Format('none %d, Jacobi %d, ILU0 %d, ILUT %d', [I0.Iterations, I1.Iterations, I2.Iterations, I3.Iterations]),
    (I1.Iterations < I0.Iterations) and (I2.Iterations < I1.Iterations) and (I3.Iterations < I2.Iterations));
end;

procedure TVMSparseSolverTests.Raise_GMRESNotConverged;
var T: TTrip; A: TVMSparseMtx;
begin
  T := Grid(20, True, 0.5); A := TSparse(T);
  GMRESSolve(A, Rhs(A.Rows), spNone, 3, 1e-12);
end;

procedure TVMSparseSolverTests.TestGMRESNotConverged;
var
  T: TTrip;
  A: TVMSparseMtx;
  Info: TSparseSolveInfo;
begin
  T := Grid(20, True, 0.5);
  A := TSparse(T);
  GMRESSolve(A, Rhs(A.Rows), Info, spNone, 3, 1e-12);
  AssertFalse(Info.Converged);
  AssertEquals(3, Info.Iterations);
  AssertTrue(Info.Residual > 1e-6);
  AssertTrue('the iterate is still an improvement on zero', Info.Residual < 1);
  AssertException(Exception, @Raise_GMRESNotConverged);
end;

procedure TVMSparseSolverTests.TestQRLeastSquares;
var
  T: TTrip;
  A: TVMSparseMtx;
  D, B, X, N, R, xt: TVMobj;
  r1, c: Integer;
begin
  T := Tall(60, 25);
  A := TSparse(T);
  D := TDense(T);
  B := TVMobj.Create(60, 2);
  for r1 := 0 to 59 do begin B[r1, 0] := Sin(0.3*r1); B[r1, 1] := Cos(0.11*r1*r1); end;
  X := SparseQRSolve(A, B);
  AssertEquals(25, X.Rows);
  AssertEquals(2, X.Cols);
  // the normal equations, densely
  N := MatMult(D.Transpose, D);
  R := MatMult(D.Transpose, B);
  AssertEquals(0, LinearSolve(N, R));
  AssertTrue(Format('differs from the normal equations by %.3g', [RelDiff(X, R)]), RelDiff(X, R) < 1e-9);
  // a right-hand side that A can reach exactly comes back exactly
  xt := TVMobj.Create(25, 1);
  for c := 0 to 24 do xt.DataPtr[c] := 1 + 0.5*c;
  X := SparseQRSolve(A, SparseMatMult(A, xt));
  AssertTrue(Format('consistent system: %.3g', [RelDiff(X, xt)]), RelDiff(X, xt) < 1e-11);
end;

procedure TVMSparseSolverTests.TestQRSquareAndRowVector;
var
  T: TTrip;
  A: TVMSparseMtx;
  b, x, ref: TVMobj;
begin
  T := Grid(10, True, 0.3);
  A := TSparse(T);
  b := Rhs(A.Rows);
  ref := PardisoSolve(A, b, False);
  x := SparseQRSolve(A, b);
  AssertTrue(Format('square: %.3g', [RelDiff(x, ref)]), RelDiff(x, ref) < 1e-10);
  x := SparseQRSolve(A, b.Transpose);
  AssertEquals(A.Rows, x.Rows);
  AssertEquals(1, x.Cols);
  AssertTrue(RelDiff(x, ref) < 1e-10);
end;

procedure TVMSparseSolverTests.Raise_QRWide;
var T: TTrip; A: TVMSparseMtx;
begin
  T := Tall(5, 8); A := TSparse(T);
  SparseQRSolve(A, Rhs(5));
end;

procedure TVMSparseSolverTests.TestEigSymLargestAndSmallest;
var
  T: TTrip;
  A: TVMSparseMtx;
  W, V, Vals, Vecs, G: TVMobj;
  n, k, i, j, pass: Integer;
  e: Double;
begin
  T := Grid(12, True, 0);
  A := TSparse(T);
  n := A.Rows;
  AssertEquals(0, EigSym(TDense(T), W, V));
  k := 6;
  for pass := 0 to 1 do begin
    SparseEigSym(A, k, pass = 0, Vals, Vecs);
    AssertEquals(k, Vals.Rows);
    AssertEquals(1, Vals.Cols);
    AssertEquals(n, Vecs.Rows);
    AssertEquals(k, Vecs.Cols);
    for i := 0 to k - 1 do begin
      if pass = 0 then e := W.DataPtr[n - k + i] else e := W.DataPtr[i];
      AssertTrue(Format('pass %d value %d: %.12g against %.12g', [pass, i, Vals.DataPtr[i], e]),
        Abs(Vals.DataPtr[i] - e) < 1e-9*Abs(W.DataPtr[n - 1]));
      e := EigResidual(A, A, False, Vecs, i, Vals.DataPtr[i]);
      AssertTrue(Format('pass %d vector %d: residual %.3g', [pass, i, e]), e < 1e-7*Abs(W.DataPtr[n - 1]));
    end;
    G := MatMult(Vecs.Transpose, Vecs);
    for i := 0 to k - 1 do
      for j := 0 to k - 1 do
        AssertEquals(Format('orthonormal %d %d', [i, j]), Ord(i = j)*1.0, G[i, j], 1e-8);
  end;
end;

procedure TVMSparseSolverTests.TestEigSymGen;
var
  TA, TM: TTrip;
  A, M: TVMSparseMtx;
  W, V, Vals, Vecs, G, MV: TVMobj;
  n, k, i, j, pass: Integer;
  e: Double;
begin
  TA := Grid(10, False, 0);
  TM := Mass(10);
  A := TSparse(TA); M := TSparse(TM);
  n := A.Rows;
  AssertEquals(0, EigSymGen(TDense(TA), TDense(TM), W, V));
  k := 5;
  for pass := 0 to 1 do begin
    SparseEigSymGen(A, M, k, pass = 0, Vals, Vecs);
    AssertEquals(k, Vals.Rows);
    for i := 0 to k - 1 do begin
      if pass = 0 then e := W.DataPtr[n - k + i] else e := W.DataPtr[i];
      AssertTrue(Format('pass %d value %d: %.12g against %.12g', [pass, i, Vals.DataPtr[i], e]),
        Abs(Vals.DataPtr[i] - e) < 1e-8);
      e := EigResidual(A, M, True, Vecs, i, Vals.DataPtr[i]);
      AssertTrue(Format('pass %d vector %d: residual %.3g', [pass, i, e]), e < 1e-7);
    end;
    MV := TVMobj.Create(n, k);
    for j := 0 to k - 1 do begin
      G := SparseMatMult(M, Column(Vecs, j));
      for i := 0 to n - 1 do MV[i, j] := G.DataPtr[i];
    end;
    G := MatMult(Vecs.Transpose, MV);
    for i := 0 to k - 1 do
      for j := 0 to k - 1 do
        AssertEquals(Format('M-orthonormal %d %d', [i, j]), Ord(i = j)*1.0, G[i, j], 1e-7);
  end;
end;

procedure TVMSparseSolverTests.TestEigInterval;
var
  T: TTrip;
  A: TVMSparseMtx;
  W, V, Vals, Vecs: TVMobj;
  n, i, first, expect, got: Integer;
  e: Double;
const
  Lo = 1.0; Hi = 2.2;
begin
  T := Grid(12, False, 0);
  A := TSparse(T);
  n := A.Rows;
  AssertEquals(0, EigSym(TDense(T), W, V));
  expect := 0; first := -1;
  for i := 0 to n - 1 do
    if (W.DataPtr[i] >= Lo) and (W.DataPtr[i] <= Hi) then begin
      if first < 0 then first := i;
      Inc(expect);
    end;
  AssertTrue('the test interval holds some eigenvalues, several of them repeated', expect > 5);
  got := SparseEigInterval(A, Lo, Hi, Vals, Vecs);
  AssertEquals(expect, got);
  AssertEquals(expect, Vals.Rows);
  AssertEquals(n, Vecs.Rows);
  AssertEquals(expect, Vecs.Cols);
  for i := 0 to got - 1 do begin
    AssertEquals(Format('value %d', [i]), W.DataPtr[first + i], Vals.DataPtr[i], 1e-9);
    e := EigResidual(A, A, False, Vecs, i, Vals.DataPtr[i]);
    AssertTrue(Format('vector %d: residual %.3g', [i, e]), e < 1e-8);
  end;
  // a subspace given by the caller, big enough
  AssertEquals(expect, SparseEigInterval(A, Lo, Hi, Vals, Vecs, 2*expect));
  // an interval with nothing in it (the spectrum lies inside (0, 8))
  AssertEquals(0, SparseEigInterval(A, 9, 10, Vals, Vecs));
end;

procedure TVMSparseSolverTests.Raise_FeastSubspaceTooSmall;
var T: TTrip; A: TVMSparseMtx; Vals, Vecs: TVMobj;
begin
  T := Grid(12, False, 0); A := TSparse(T);
  SparseEigInterval(A, 1.0, 2.2, Vals, Vecs, 3);
end;

procedure TVMSparseSolverTests.TestEigIntervalGen;
var
  TA, TM: TTrip;
  A, M: TVMSparseMtx;
  W, V, Vals, Vecs, G: TVMobj;
  n, i, j, r, first, expect, got: Integer;
  e: Double;
const
  Lo = 0.3; Hi = 0.9;
begin
  TA := Grid(10, False, 0);
  TM := Mass(10);
  A := TSparse(TA); M := TSparse(TM);
  n := A.Rows;
  AssertEquals(0, EigSymGen(TDense(TA), TDense(TM), W, V));
  expect := 0; first := -1;
  for i := 0 to n - 1 do
    if (W.DataPtr[i] >= Lo) and (W.DataPtr[i] <= Hi) then begin
      if first < 0 then first := i;
      Inc(expect);
    end;
  AssertTrue(expect > 3);
  got := SparseEigIntervalGen(A, M, Lo, Hi, Vals, Vecs);
  AssertEquals(expect, got);
  for i := 0 to got - 1 do begin
    AssertEquals(Format('value %d', [i]), W.DataPtr[first + i], Vals.DataPtr[i], 1e-9);
    e := EigResidual(A, M, True, Vecs, i, Vals.DataPtr[i]);
    AssertTrue(Format('vector %d: residual %.3g', [i, e]), e < 1e-8);
    G := SparseMatMult(M, Column(Vecs, i));
    for j := 0 to got - 1 do begin
      e := 0;
      for r := 0 to n - 1 do e := e + Vecs[r, j]*G.DataPtr[r];
      AssertEquals(Format('M-orthonormal %d %d', [i, j]), Ord(i = j)*1.0, e, 1e-8);
    end;
  end;
end;

procedure TVMSparseSolverTests.TestSVD;
var
  T: TTrip;
  A: TVMSparseMtx;
  D, Ud, Sd, VTd, S, U, V, G, av, x: TVMobj;
  k, i, j, r, pass, ns: Integer;
  e: Double;
begin
  T := Tall(40, 25);
  A := TSparse(T);
  D := TDense(T);
  AssertEquals(0, SVD(D, Ud, Sd, VTd));
  ns := 25;
  k := 4;
  for pass := 0 to 1 do begin
    SparseSVD(A, k, pass = 0, S, U, V);
    AssertEquals(k, S.Rows);
    AssertEquals(40, U.Rows); AssertEquals(k, U.Cols);
    AssertEquals(25, V.Rows); AssertEquals(k, V.Cols);
    for i := 0 to k - 1 do begin
      // S is descending; the dense one is too
      if pass = 0 then e := Sd.DataPtr[i] else e := Sd.DataPtr[ns - k + i];
      AssertTrue(Format('pass %d sigma %d: %.12g against %.12g', [pass, i, S.DataPtr[i], e]),
        Abs(S.DataPtr[i] - e) < 1e-8*Sd.DataPtr[0]);
      // A v = sigma u  and  A' u = sigma v
      x := Column(V, i);
      av := SparseMatMult(A, x);
      for r := 0 to 39 do AssertEquals('A v = sigma u', S.DataPtr[i]*U[r, i], av.DataPtr[r], 1e-9);
      av := MatMult(D.Transpose, Column(U, i));
      for r := 0 to 24 do AssertEquals('A'' u = sigma v', S.DataPtr[i]*V[r, i], av.DataPtr[r], 1e-6);
    end;
    G := MatMult(V.Transpose, V);
    for i := 0 to k - 1 do
      for j := 0 to k - 1 do AssertEquals('V orthonormal', Ord(i = j)*1.0, G[i, j], 1e-8);
    G := MatMult(U.Transpose, U);
    for i := 0 to k - 1 do
      for j := 0 to k - 1 do AssertEquals('U orthonormal', Ord(i = j)*1.0, G[i, j], 1e-6);
  end;
end;

procedure TVMSparseSolverTests.Raise_EigNotSymmetric;
var T: TTrip; A: TVMSparseMtx; Vals, Vecs: TVMobj;
begin
  T := Grid(6, False, 0.3); A := TSparse(T);
  SparseEigSym(A, 3, True, Vals, Vecs);
end;

procedure TVMSparseSolverTests.Raise_EigKTooBig;
var T: TTrip; A: TVMSparseMtx; Vals, Vecs: TVMobj;
begin
  T := Grid(3, False, 0); A := TSparse(T);
  SparseEigSym(A, 9, True, Vals, Vecs);
end;

procedure TVMSparseSolverTests.TestSolverAsserts;
begin
  AssertException(EAssertionFailed, @Raise_QRWide);
  AssertException(EAssertionFailed, @Raise_EigNotSymmetric);
  AssertException(EAssertionFailed, @Raise_EigKTooBig);
  AssertException(Exception, @Raise_FeastSubspaceTooSmall);
end;
{$ENDIF}

initialization
  RegisterTest(TVMSparseSolverTests);

end.
