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

unit newVMsparseSolvers;

{*******************************************************************************

     More sparse solvers over newVMsparse's TVMSparseMtx, after MKL's
     sparse solver chapter. newVMsparse itself has the direct solver
     (PARDISO) and FGMRES with ILU0; this unit adds

       CGSolve              conjugate gradients, for a symmetric positive
                            definite matrix (MKL's RCI dcg)
       GMRESSolve           FGMRES with a choice of preconditioner,
                            ILUT among them (dfgmres, dcsrilut), and a
                            report of what happened
       SparseQRSolve        least squares, rows >= columns (mkl_sparse_d_qr)
       SparseIterativeSolve CG if the matrix is symmetric, GMRES if not or
                            if CG fails: for callers that do not know
       SparseEigSym         a few of the largest or smallest eigenvalues
       SparseEigSymGen        of a symmetric matrix, or of A x = l M x
                            (mkl_sparse_d_ev, mkl_sparse_d_gv)
       SparseEigInterval    every eigenvalue in [EMin, EMax], by FEAST
       SparseEigIntervalGen   (dfeast_scsrev, dfeast_scsrgv)
       SparseSVD            a few of the largest or smallest singular
                            values and their vectors (mkl_sparse_d_svd)

     (TPardisoFactor's SolveMulti, SolveTranspose and Inertia, added at
     the same time, are in newVMsparse.pas with the class.)

     WHAT EXISTS WHERE

       USE_MKL_SPARSE_SOLVERS (MKL found, PUREPASCAL not set): all of it.
       Otherwise only CGSolve, in plain Pascal with the same stopping
       rule - conjugate gradients needs nothing but a matrix product, so
       there is no reason for it to wait on a library. The rest has no
       plain-Pascal body: the declarations are simply absent.
       SparseSolversUseLibraries = False makes the MKL build run the
       Pascal CG too, which is how the two are tested against each other.

     PRECONDITIONERS

       spNone
       spJacobi   divide by the diagonal
       spILU0     incomplete LU on A's own pattern
       spILUT     incomplete LU with a drop tolerance and a fill limit
                  (GMRESSolve only: its factors are not symmetric, which
                  conjugate gradients requires)
       For CG the preconditioner must be symmetric positive definite.
       Jacobi always is for an SPD matrix. ILU0 of a symmetric matrix is
       symmetric, and is positive definite for the usual diffusion-type
       (M-) matrices but not for every SPD matrix; if CG with spILU0
       breaks down or stalls, use spJacobi.

     STOPPING, AND WHAT INFO SAYS

       Both iterations stop when ||r|| <= Tol * ||r0||, r0 = b (the start
       is x = 0), or after MaxIter iterations. Info.Residual is the true
       ||b - A x|| / ||b||, worked out afterwards with one more product,
       not the solver's running estimate. The overloads without Info
       raise an exception when the iteration did not converge; those with
       Info return the last iterate and leave the judgement to the caller.

       (MKL's dcg is not left to decide when to stop. Its own test is on
       squared norms, and with a preconditioner it measures r'z, the
       residual in the preconditioner's norm, so the true residual can be
       several times Tol when it stops: found by experiment 2026-12-24.
       The test is made here instead, on r itself, at dcg's RCI_request 2,
       and the Pascal body makes the same one, so the two do the same
       number of iterations.)

     EIGENVALUES AND VECTORS COME BACK

       Values (k, 1), ascending. Vectors (n, k), one vector in each
       column, of unit length (M-length for the generalised problem). k
       can be less than asked for if the solver converged on fewer.
       SparseSVD: S (k, 1) descending, U (rows, k), V (cols, k), so that
       A = U diag(S) V' restricted to those k.

       The matrix must be symmetric. That is checked by an assert
       (SparseIsSymmetric), so only in a build with assertions; a
       non-symmetric matrix otherwise gives a wrong answer quietly, since
       MKL reads the upper triangle and believes it.

     Not here: complex and single-precision sparse matrices (TVMSparseMtx
     is double real), PARDISO's out-of-core and Schur-complement modes,
     the cluster solver, and CG for several right-hand sides at once.

*******************************************************************************}

{$mode delphi}{$H+}
{$MINFPCONSTPREC 64}
{$Align 8}
{$POINTERMATH ON}

{$I newVMConfig.inc}
{$IFDEF HAVE_MKL}
  {$IFNDEF PUREPASCAL}
    {$DEFINE USE_MKL_SPARSE_SOLVERS}
  {$ENDIF}
{$ENDIF}

{$IFDEF USE_MKL_SPARSE_SOLVERS}
  {$IFDEF LINUX}
    { MKL's eigensolvers call log10 from its threading layer, which does
      not itself pull in libm: a console program without this stops at
      start-up with "undefined symbol: log10". }
    {$LINKLIB m}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, OneAPI, newVM, newVMsparse;

type
  TSparsePrecond = (spNone, spJacobi, spILU0, spILUT);

  TSparseSolveInfo = record
    Iterations: Integer;
    Converged: Boolean;
    Residual: Double;      // ||b - A x|| / ||b||, computed after the solve
  end;

var
  { False makes the MKL build use the plain-Pascal CG, as
    PoissonUseLibraries does in newVMpoisson. }
  SparseSolversUseLibraries: Boolean = True;

{ True when every stored A[i, j] has a stored A[j, i] within Tol of it
  (relative to the larger of the two, or absolutely if both are tiny). }
function SparseIsSymmetric(const A: TVMSparseMtx; Tol: Double = 1e-12): Boolean;

{ A x = b, A symmetric positive definite. B (N,1) or (1,N); result (N,1). }
function CGSolve(const A: TVMSparseMtx; const B: TVMobj; out Info: TSparseSolveInfo;
  Precond: TSparsePrecond = spJacobi; MaxIter: Integer = 1000; Tol: Double = 1e-8): TVMobj; overload;
function CGSolve(const A: TVMSparseMtx; const B: TVMobj;
  Precond: TSparsePrecond = spJacobi; MaxIter: Integer = 1000; Tol: Double = 1e-8): TVMobj; overload;

{ A x = b by iteration, the method chosen here: conjugate gradients with
  ILU0 when A is symmetric to within 1e-6 (relative, entry by entry), and
  FGMRES with ILU0 when it is not, or when CG fails to converge or breaks
  down (ILU0 need not be positive definite for every SPD matrix). Raises
  an exception if neither converges. The symmetry test is loose on
  purpose: FEM4's penalty-method stiffness matrices are symmetric only to
  about 1e-7, and CG solves them to 1e-12 all the same. Method, when
  given, says what was used: 'CG' or 'GMRES'. }
function SparseIterativeSolve(const A: TVMSparseMtx; const B: TVMobj;
  Tol: Double = 1e-10; MaxIter: Integer = 5000): TVMobj; overload;
function SparseIterativeSolve(const A: TVMSparseMtx; const B: TVMobj; out Method: string;
  Tol: Double = 1e-10; MaxIter: Integer = 5000): TVMobj; overload;

{ True when this unit was compiled against MKL's sparse solvers }
function SparseSolversMKLInUse: Boolean;

{$IFDEF USE_MKL_SPARSE_SOLVERS}
{ A x = b, A square and otherwise general. ILUTTol and ILUTFill are used by
  spILUT only: entries smaller than ILUTTol times the row's norm are
  dropped, and at most ILUTFill extra entries are kept in each half-row. }
function GMRESSolve(const A: TVMSparseMtx; const B: TVMobj; out Info: TSparseSolveInfo;
  Precond: TSparsePrecond = spILU0; MaxIter: Integer = 500; Tol: Double = 1e-8;
  Restart: Integer = 150; ILUTTol: Double = 1e-6; ILUTFill: Integer = 10): TVMobj; overload;
function GMRESSolve(const A: TVMSparseMtx; const B: TVMobj;
  Precond: TSparsePrecond = spILU0; MaxIter: Integer = 500; Tol: Double = 1e-8;
  Restart: Integer = 150; ILUTTol: Double = 1e-6; ILUTFill: Integer = 10): TVMobj; overload;

{ The x that makes ||A x - b|| smallest, by a sparse QR factorisation. A is
  Rows x Cols with Rows >= Cols and full column rank. B is (Rows, k), one
  right-hand side in each column (or a (1, Rows) vector); the result is
  (Cols, k). A square A is solved exactly. }
function SparseQRSolve(const A: TVMSparseMtx; const B: TVMobj): TVMobj;

{ The K largest (Largest = True) or smallest eigenvalues of symmetric A. }
procedure SparseEigSym(const A: TVMSparseMtx; K: Integer; Largest: Boolean;
  out Values, Vectors: TVMobj; Tol: Double = 1e-10);
{ The same for A x = lambda M x, M symmetric positive definite. }
procedure SparseEigSymGen(const A, M: TVMSparseMtx; K: Integer; Largest: Boolean;
  out Values, Vectors: TVMobj; Tol: Double = 1e-10);

{ Every eigenvalue of symmetric A in [EMin, EMax]; the result is how many.
  With none, Values and Vectors are left unassigned. Subspace is FEAST's
  working size, which must exceed the number found (about 1.5 times is
  recommended); 0 lets the routine start at 32 and double until it fits. }
function SparseEigInterval(const A: TVMSparseMtx; EMin, EMax: Double;
  out Values, Vectors: TVMobj; Subspace: Integer = 0): Integer;
function SparseEigIntervalGen(const A, M: TVMSparseMtx; EMin, EMax: Double;
  out Values, Vectors: TVMobj; Subspace: Integer = 0): Integer;

{ The K largest or smallest singular values of A (any shape) with their
  vectors. A zero singular value has no left vector: its column of U is
  zero. }
procedure SparseSVD(const A: TVMSparseMtx; K: Integer; Largest: Boolean;
  out S, U, V: TVMobj; Tol: Double = 1e-10);
{$ENDIF}

implementation

type
  TDArr = array of Double;
  TIArr = array of Integer;

{ ------------------------------------------------------------------ plain Pascal }

procedure CSRMulP(const A: TVMSparseMtx; x, y: PDouble);
var
  r, k: Integer;
  rp, ci: PInteger;
  v: PDouble;
  acc: Double;
begin
  rp := A.RowPtrData; ci := A.ColIndData; v := A.ValuesData;
  for r := 0 to A.Rows - 1 do
  begin
    acc := 0;
    for k := rp[r] to rp[r+1] - 1 do acc := acc + v[k]*x[ci[k]];
    y[r] := acc;
  end;
end;

function DotP(n: Integer; x, y: PDouble): Double;
var
  i: Integer;
begin
  result := 0;
  for i := 0 to n - 1 do result := result + x[i]*y[i];
end;

{ position of the diagonal entry in each row; raises if a row has none }
procedure FindDiagonal(const A: TVMSparseMtx; const who: string; out D: TIArr);
var
  r, k: Integer;
  rp, ci: PInteger;
begin
  rp := A.RowPtrData; ci := A.ColIndData;
  SetLength(D, A.Rows);
  for r := 0 to A.Rows - 1 do
  begin
    D[r] := -1;
    for k := rp[r] to rp[r+1] - 1 do
      if ci[k] = r then begin D[r] := k; Break; end;
    if D[r] < 0 then
      raise Exception.Create(who + 'row ' + IntToStr(r) + ' of A has no stored diagonal entry');
  end;
end;

function SparseIsSymmetric(const A: TVMSparseMtx; Tol: Double): Boolean;
var
  r, k, c, lo, hi, mid: Integer;
  rp, ci: PInteger;
  v: PDouble;
  a1, a2: Double;
  found: Boolean;
begin
  result := False;
  if A.Rows <> A.Cols then Exit;
  rp := A.RowPtrData; ci := A.ColIndData; v := A.ValuesData;
  for r := 0 to A.Rows - 1 do
    for k := rp[r] to rp[r+1] - 1 do
    begin
      c := ci[k];
      if c <= r then Continue;                 // each pair once, from its upper member
      a1 := v[k];
      lo := rp[c]; hi := rp[c+1] - 1; found := False; a2 := 0;
      while lo <= hi do                        // rows are sorted by column
      begin
        mid := (lo + hi) div 2;
        if ci[mid] = r then begin found := True; a2 := v[mid]; Break; end
        else if ci[mid] < r then lo := mid + 1
        else hi := mid - 1;
      end;
      if not found then begin if a1 <> 0 then Exit; end
      else if Abs(a1 - a2) > Tol*Max(Max(Abs(a1), Abs(a2)), 1e-300) then Exit;
    end;
  // a stored entry below the diagonal with nothing above it
  for r := 0 to A.Rows - 1 do
    for k := rp[r] to rp[r+1] - 1 do
    begin
      c := ci[k];
      if (c >= r) or (v[k] = 0) then Continue;
      lo := rp[c]; hi := rp[c+1] - 1; found := False;
      while lo <= hi do
      begin
        mid := (lo + hi) div 2;
        if ci[mid] = r then begin found := True; Break; end
        else if ci[mid] < r then lo := mid + 1
        else hi := mid - 1;
      end;
      if not found then Exit;
    end;
  result := True;
end;

{ ILU(0) in place on a copy of A's values: L (unit diagonal) below, U on and
  above, on A's own pattern. Rows are sorted by column, so the update of
  row i by row k is a merge of two sorted lists. }
procedure ILU0P(const A: TVMSparseMtx; const D: TIArr; out LU: TDArr);
var
  i, kk, k, p, q, n: Integer;
  rp, ci: PInteger;
  f: Double;
begin
  n := A.Rows;
  rp := A.RowPtrData; ci := A.ColIndData;
  SetLength(LU, A.NonZeros);
  Move(A.ValuesData^, LU[0], A.NonZeros*SizeOf(Double));
  for i := 0 to n - 1 do
    for kk := rp[i] to D[i] - 1 do
    begin
      k := ci[kk];
      if LU[D[k]] = 0 then
        raise Exception.Create('ILU0 : zero pivot in row ' + IntToStr(k));
      f := LU[kk]/LU[D[k]];
      LU[kk] := f;
      p := kk + 1; q := D[k] + 1;
      while (p < rp[i+1]) and (q < rp[k+1]) do
        if ci[p] = ci[q] then begin LU[p] := LU[p] - f*LU[q]; Inc(p); Inc(q); end
        else if ci[p] < ci[q] then Inc(p)
        else Inc(q);
    end;
end;

procedure ILUApplyP(const A: TVMSparseMtx; const D: TIArr; const LU: TDArr; src, dst: PDouble);
var
  i, k, n: Integer;
  rp, ci: PInteger;
  acc: Double;
begin
  n := A.Rows;
  rp := A.RowPtrData; ci := A.ColIndData;
  for i := 0 to n - 1 do
  begin
    acc := src[i];
    for k := rp[i] to D[i] - 1 do acc := acc - LU[k]*dst[ci[k]];
    dst[i] := acc;
  end;
  for i := n - 1 downto 0 do
  begin
    acc := dst[i];
    for k := D[i] + 1 to rp[i+1] - 1 do acc := acc - LU[k]*dst[ci[k]];
    dst[i] := acc/LU[D[i]];
  end;
end;

function TrueResidual(const A: TVMSparseMtx; x, b: PDouble): Double;
var
  y: TDArr;
  i: Integer;
  rn, bn: Double;
begin
  SetLength(y, A.Rows);
  CSRMulP(A, x, @y[0]);
  rn := 0; bn := 0;
  for i := 0 to A.Rows - 1 do
  begin
    rn := rn + Sqr(b[i] - y[i]);
    bn := bn + Sqr(b[i]);
  end;
  if bn > 0 then result := Sqrt(rn/bn) else result := Sqrt(rn);
end;

function CGPascal(const A: TVMSparseMtx; b: PDouble; x: PDouble; Precond: TSparsePrecond;
  MaxIter: Integer; Tol: Double; out Iterations: Integer): Boolean;
const
  s = 'Function CGSolve : ';
var
  n, i: Integer;
  r, z, p, q, LU: TDArr;
  D: TIArr;
  v: PDouble;
  rz, rznew, r0, rr, pq, alpha, beta: Double;

  procedure Apply;
  var
    j: Integer;
  begin
    case Precond of
      spNone:   Move(r[0], z[0], n*SizeOf(Double));
      spJacobi: for j := 0 to n - 1 do z[j] := r[j]/v[D[j]];
      spILU0:   ILUApplyP(A, D, LU, @r[0], @z[0]);
    end;
  end;

begin
  n := A.Rows;
  v := A.ValuesData;
  SetLength(r, n); SetLength(z, n); SetLength(p, n); SetLength(q, n);
  if Precond <> spNone then FindDiagonal(A, s, D);
  if Precond = spILU0 then ILU0P(A, D, LU);
  if Precond = spJacobi then
    for i := 0 to n - 1 do
      if v[D[i]] = 0 then raise Exception.Create(s + 'zero on the diagonal in row ' + IntToStr(i));
  for i := 0 to n - 1 do begin x[i] := 0; r[i] := b[i]; end;
  r0 := DotP(n, @r[0], @r[0]);
  rr := r0;
  Apply;
  Move(z[0], p[0], n*SizeOf(Double));
  rz := DotP(n, @r[0], @z[0]);
  Iterations := 0;
  result := True;
  while rr > Tol*Tol*r0 do
  begin
    if Iterations >= MaxIter then begin result := False; Exit; end;
    CSRMulP(A, @p[0], @q[0]);
    pq := DotP(n, @p[0], @q[0]);
    if pq = 0 then raise Exception.Create(s + 'breakdown (p''Ap = 0): A is not positive definite');
    alpha := rz/pq;
    for i := 0 to n - 1 do
    begin
      x[i] := x[i] + alpha*p[i];
      r[i] := r[i] - alpha*q[i];
    end;
    Inc(Iterations);
    rr := DotP(n, @r[0], @r[0]);
    if rr <= Tol*Tol*r0 then Break;
    Apply;
    rznew := DotP(n, @r[0], @z[0]);
    if rz = 0 then raise Exception.Create(s + 'breakdown (r''z = 0)');
    beta := rznew/rz;
    rz := rznew;
    for i := 0 to n - 1 do p[i] := z[i] + beta*p[i];
  end;
end;

{ ------------------------------------------------------------------ MKL }

{$IFDEF USE_MKL_SPARSE_SOLVERS}
const
  SPARSE_INDEX_BASE_ONE = 1;
  SPARSE_MATRIX_TYPE_SYMMETRIC = 21;
  SPARSE_LAYOUT_COLUMN_MAJOR = 102;

  {$IFDEF WINDOWS}
var
  dcg_init: procedure(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble); cdecl;
  dcg_check: procedure(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble); cdecl;
  dcg: procedure(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble); cdecl;
  dcg_get: procedure(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble; itercount: PInteger); cdecl;
  dcsrilut: procedure(n: PInteger; a: PDouble; ia, ja: PInteger; alut: PDouble; ialut, jalut: PInteger; tol: PDouble; maxfil, ipar: PInteger; dpar: PDouble; ierr: PInteger); cdecl;
  mkl_sparse_ee_init: function(pm: PInteger): Integer; cdecl;
  mkl_sparse_d_ev: function(which: PAnsiChar; pm: PInteger; A: Pointer; descr: TMKLMatrixDescr; k0: Integer; k: PInteger; E, X, res: PDouble): Integer; cdecl;
  mkl_sparse_d_gv: function(which: PAnsiChar; pm: PInteger; A: Pointer; descrA: TMKLMatrixDescr; B: Pointer; descrB: TMKLMatrixDescr; k0: Integer; k: PInteger; E, X, res: PDouble): Integer; cdecl;
  mkl_sparse_d_svd: function(whichE, whichV: PAnsiChar; pm: PInteger; A: Pointer; descr: TMKLMatrixDescr; k0: Integer; k: PInteger; E, XL, XR, res: PDouble): Integer; cdecl;
  feastinit: procedure(fpm: PInteger); cdecl;
  dfeast_scsrev: procedure(uplo: PAnsiChar; n: PInteger; sa: PDouble; isa, jsa, fpm: PInteger; epsout: PDouble; loop: PInteger; emin, emax: PDouble; m0: PInteger; e, x: PDouble; m: PInteger; res: PDouble; info: PInteger); cdecl;
  dfeast_scsrgv: procedure(uplo: PAnsiChar; n: PInteger; sa: PDouble; isa, jsa: PInteger; sb: PDouble; isb, jsb, fpm: PInteger; epsout: PDouble; loop: PInteger; emin, emax: PDouble; m0: PInteger; e, x: PDouble; m: PInteger; res: PDouble; info: PInteger); cdecl;
  mkl_sparse_qr_reorder: function(A: Pointer; descr: TMKLMatrixDescr): Integer; cdecl;
  mkl_sparse_d_qr_factorize: function(A: Pointer; alt_values: PDouble): Integer; cdecl;
  mkl_sparse_d_qr_solve: function(operation: Integer; A: Pointer; alt_values: PDouble; layout, columns: Integer; x: PDouble; ldx: Integer; b: PDouble; ldb: Integer): Integer; cdecl;

procedure LoadSparseSolverFunctions;
begin
  @dcg_init := MKLProc('dcg_init');
  @dcg_check := MKLProc('dcg_check');
  @dcg := MKLProc('dcg');
  @dcg_get := MKLProc('dcg_get');
  @dcsrilut := MKLProc('dcsrilut');
  @mkl_sparse_ee_init := MKLProc('mkl_sparse_ee_init');
  @mkl_sparse_d_ev := MKLProc('mkl_sparse_d_ev');
  @mkl_sparse_d_gv := MKLProc('mkl_sparse_d_gv');
  @mkl_sparse_d_svd := MKLProc('mkl_sparse_d_svd');
  @feastinit := MKLProc('feastinit');
  @dfeast_scsrev := MKLProc('dfeast_scsrev');
  @dfeast_scsrgv := MKLProc('dfeast_scsrgv');
  @mkl_sparse_qr_reorder := MKLProc('mkl_sparse_qr_reorder');
  @mkl_sparse_d_qr_factorize := MKLProc('mkl_sparse_d_qr_factorize');
  @mkl_sparse_d_qr_solve := MKLProc('mkl_sparse_d_qr_solve');
end;
  {$ELSE}
procedure dcg_init(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble); cdecl; external;
procedure dcg_check(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble); cdecl; external;
procedure dcg(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble); cdecl; external;
procedure dcg_get(n: PInteger; x, b: PDouble; rci, ipar: PInteger; dpar, tmp: PDouble; itercount: PInteger); cdecl; external;
procedure dcsrilut(n: PInteger; a: PDouble; ia, ja: PInteger; alut: PDouble; ialut, jalut: PInteger; tol: PDouble; maxfil, ipar: PInteger; dpar: PDouble; ierr: PInteger); cdecl; external;
function mkl_sparse_ee_init(pm: PInteger): Integer; cdecl; external;
function mkl_sparse_d_ev(which: PAnsiChar; pm: PInteger; A: Pointer; descr: TMKLMatrixDescr; k0: Integer; k: PInteger; E, X, res: PDouble): Integer; cdecl; external;
function mkl_sparse_d_gv(which: PAnsiChar; pm: PInteger; A: Pointer; descrA: TMKLMatrixDescr; B: Pointer; descrB: TMKLMatrixDescr; k0: Integer; k: PInteger; E, X, res: PDouble): Integer; cdecl; external;
function mkl_sparse_d_svd(whichE, whichV: PAnsiChar; pm: PInteger; A: Pointer; descr: TMKLMatrixDescr; k0: Integer; k: PInteger; E, XL, XR, res: PDouble): Integer; cdecl; external;
procedure feastinit(fpm: PInteger); cdecl; external;
procedure dfeast_scsrev(uplo: PAnsiChar; n: PInteger; sa: PDouble; isa, jsa, fpm: PInteger; epsout: PDouble; loop: PInteger; emin, emax: PDouble; m0: PInteger; e, x: PDouble; m: PInteger; res: PDouble; info: PInteger); cdecl; external;
procedure dfeast_scsrgv(uplo: PAnsiChar; n: PInteger; sa: PDouble; isa, jsa: PInteger; sb: PDouble; isb, jsb, fpm: PInteger; epsout: PDouble; loop: PInteger; emin, emax: PDouble; m0: PInteger; e, x: PDouble; m: PInteger; res: PDouble; info: PInteger); cdecl; external;
function mkl_sparse_qr_reorder(A: Pointer; descr: TMKLMatrixDescr): Integer; cdecl; external;
function mkl_sparse_d_qr_factorize(A: Pointer; alt_values: PDouble): Integer; cdecl; external;
function mkl_sparse_d_qr_solve(operation: Integer; A: Pointer; alt_values: PDouble; layout, columns: Integer; x: PDouble; ldx: Integer; b: PDouble; ldb: Integer): Integer; cdecl; external;
  {$ENDIF}

function GeneralDescr: TMKLMatrixDescr;
begin
  result.mtype := SPARSE_MATRIX_TYPE_GENERAL; result.mode := 0; result.diag := 0;
end;

{ the full matrix is stored; MKL is told to read its upper triangle }
function SymmetricDescr: TMKLMatrixDescr;
begin
  result.mtype := SPARSE_MATRIX_TYPE_SYMMETRIC;
  result.mode := SPARSE_FILL_MODE_UPPER;
  result.diag := SPARSE_DIAG_NON_UNIT;
end;

function MakeHandle(const A: TVMSparseMtx; const who: string): Pointer;
var
  st: Integer;
begin
  result := nil;
  st := mkl_sparse_d_create_csr(@result, SPARSE_INDEX_BASE_ZERO, A.Rows, A.Cols,
    A.RowPtrData, A.RowPtrData + 1, A.ColIndData, A.ValuesData);
  if st <> SPARSE_STATUS_SUCCESS then
    raise Exception.Create(who + 'mkl_sparse_d_create_csr failed, status ' + IntToStr(st));
end;

{ 1-based copies of the pattern, for the Fortran-style interfaces }
procedure OneBased(const A: TVMSparseMtx; out ia, ja: TIArr);
var
  i: Integer;
  rp, ci: PInteger;
begin
  rp := A.RowPtrData; ci := A.ColIndData;
  SetLength(ia, A.Rows + 1);
  for i := 0 to A.Rows do ia[i] := rp[i] + 1;
  SetLength(ja, A.NonZeros);
  for i := 0 to A.NonZeros - 1 do ja[i] := ci[i] + 1;
end;

type
  { A preconditioner for the two RCI loops. For the incomplete
    factorisations there are two handles on the one packed L\U buffer, one
    for each triangular solve: both hints on a single handle followed by
    mkl_sparse_optimize crashes MKL (see FGMRESSolve in newVMsparse.pas). }
  TPrecondData = record
    Kind: TSparsePrecond;
    n: Integer;
    InvDiag, LU, Work: TDArr;
    IA, JA: TIArr;               // ILUT: the factors' own pattern, 1-based
    HL, HU: Pointer;
    DescrL, DescrU: TMKLMatrixDescr;
  end;

procedure PrecondFree(var P: TPrecondData);
begin
  if P.HL <> nil then mkl_sparse_destroy(P.HL);
  if P.HU <> nil then mkl_sparse_destroy(P.HU);
  P.HL := nil; P.HU := nil;
end;

procedure PrecondBuild(var P: TPrecondData; const A: TVMSparseMtx; Kind: TSparsePrecond;
  ILUTTol: Double; ILUTFill, Calls: Integer; const who: string);
var
  D, ia1, ja1: TIArr;
  i, n, ierr, st, len: Integer;
  ipar: array[0..127] of Integer;
  dpar: array[0..127] of Double;
  v: PDouble;
begin
  n := A.Rows;
  P.Kind := Kind; P.n := n; P.HL := nil; P.HU := nil;
  if Kind = spNone then Exit;
  FindDiagonal(A, who, D);
  v := A.ValuesData;
  if Kind = spJacobi then
  begin
    SetLength(P.InvDiag, n);
    for i := 0 to n - 1 do
    begin
      if v[D[i]] = 0 then raise Exception.Create(who + 'zero on the diagonal in row ' + IntToStr(i));
      P.InvDiag[i] := 1/v[D[i]];
    end;
    Exit;
  end;

  OneBased(A, ia1, ja1);
  FillChar(ipar, SizeOf(ipar), 0);
  FillChar(dpar, SizeOf(dpar), 0);
  ipar[1] := 6;                 // Fortran ipar(2): output unit, unused as ...
  ipar[5] := 0;                 // ipar(6): ... error messages and
  ipar[6] := 0;                 // ipar(7): warnings are off; ierr reports
  ipar[30] := 1;                // ipar(31): replace a tiny pivot and carry on
  ierr := 0;
  if Kind = spILU0 then
  begin
    dpar[30] := 1e-20;          // dpar(31): what counts as tiny
    dpar[31] := 1e-16;          // dpar(32): what replaces it
    SetLength(P.LU, A.NonZeros);
    dcsrilu0(@n, v, @ia1[0], @ja1[0], @P.LU[0], @ipar[0], @dpar[0], @ierr);
    if ierr <> 0 then
      raise Exception.Create(who + 'dcsrilu0 (ILU0 factorisation) failed, code ' + IntToStr(ierr));
    st := mkl_sparse_d_create_csr(@P.HL, SPARSE_INDEX_BASE_ZERO, n, n,
      A.RowPtrData, A.RowPtrData + 1, A.ColIndData, @P.LU[0]);
    if st = SPARSE_STATUS_SUCCESS then
      st := mkl_sparse_d_create_csr(@P.HU, SPARSE_INDEX_BASE_ZERO, n, n,
        A.RowPtrData, A.RowPtrData + 1, A.ColIndData, @P.LU[0]);
  end
  else
  begin
    assert(ILUTFill >= 1, who + 'ILUTFill must be at least 1');
    assert(ILUTTol >= 0, who + 'ILUTTol must not be negative');
    ILUTFill := Min(ILUTFill, Max(1, (n - 1) div 2));
    dpar[30] := 1e-5;           // dpar(31), as in MKL's own ILUT example
    len := (2*ILUTFill + 1)*n - ILUTFill*(ILUTFill + 1) + 1;
    SetLength(P.LU, len); SetLength(P.JA, len); SetLength(P.IA, n + 1);
    dcsrilut(@n, v, @ia1[0], @ja1[0], @P.LU[0], @P.IA[0], @P.JA[0], @ILUTTol, @ILUTFill,
      @ipar[0], @dpar[0], @ierr);
    if ierr <> 0 then
      raise Exception.Create(who + 'dcsrilut (ILUT factorisation) failed, code ' + IntToStr(ierr));
    st := mkl_sparse_d_create_csr(@P.HL, SPARSE_INDEX_BASE_ONE, n, n,
      @P.IA[0], @P.IA[1], @P.JA[0], @P.LU[0]);
    if st = SPARSE_STATUS_SUCCESS then
      st := mkl_sparse_d_create_csr(@P.HU, SPARSE_INDEX_BASE_ONE, n, n,
        @P.IA[0], @P.IA[1], @P.JA[0], @P.LU[0]);
  end;
  if st <> SPARSE_STATUS_SUCCESS then
  begin
    PrecondFree(P);
    raise Exception.Create(who + 'mkl_sparse_d_create_csr (preconditioner) failed, status ' + IntToStr(st));
  end;
  P.DescrL.mtype := SPARSE_MATRIX_TYPE_TRIANGULAR; P.DescrL.mode := SPARSE_FILL_MODE_LOWER; P.DescrL.diag := SPARSE_DIAG_UNIT;
  P.DescrU.mtype := SPARSE_MATRIX_TYPE_TRIANGULAR; P.DescrU.mode := SPARSE_FILL_MODE_UPPER; P.DescrU.diag := SPARSE_DIAG_NON_UNIT;
  mkl_sparse_set_sv_hint(P.HL, SPARSE_OPERATION_NON_TRANSPOSE, P.DescrL, Calls);
  mkl_sparse_optimize(P.HL);
  mkl_sparse_set_sv_hint(P.HU, SPARSE_OPERATION_NON_TRANSPOSE, P.DescrU, Calls);
  mkl_sparse_optimize(P.HU);
  SetLength(P.Work, n);
end;

procedure PrecondApply(var P: TPrecondData; src, dst: PDouble; const who: string);
var
  i, st: Integer;
begin
  case P.Kind of
    spNone:   Move(src^, dst^, P.n*SizeOf(Double));
    spJacobi: for i := 0 to P.n - 1 do dst[i] := src[i]*P.InvDiag[i];
  else
    st := mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, P.HL, P.DescrL, src, @P.Work[0]);
    if st = SPARSE_STATUS_SUCCESS then
      st := mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, P.HU, P.DescrU, @P.Work[0], dst);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(who + 'mkl_sparse_d_trsv failed, status ' + IntToStr(st));
  end;
end;

function CGMKL(const A: TVMSparseMtx; b, x: PDouble; Precond: TSparsePrecond;
  MaxIter: Integer; Tol: Double; out Iterations: Integer): Boolean;
const
  s = 'Function CGSolve : ';
var
  n, rci, st, i: Integer;
  ipar: array[0..127] of Integer;
  dpar: array[0..127] of Double;
  tmp: TDArr;
  H: Pointer;
  P: TPrecondData;
  dg: TMKLMatrixDescr;
  r0: Double;
begin
  n := A.Rows;
  SetLength(tmp, 4*n);
  for i := 0 to n - 1 do x[i] := 0;
  r0 := DotP(n, b, b);
  Iterations := 0;
  if r0 = 0 then Exit(True);
  PrecondBuild(P, A, Precond, 0, 1, MaxIter, s);
  H := nil;
  try
    H := MakeHandle(A, s);
    dg := GeneralDescr;
    mkl_sparse_set_mv_hint(H, SPARSE_OPERATION_NON_TRANSPOSE, dg, MaxIter);
    mkl_sparse_optimize(H);
    FillChar(ipar, SizeOf(ipar), 0);
    FillChar(dpar, SizeOf(dpar), 0);
    rci := 0;
    dcg_init(@n, x, b, @rci, @ipar[0], @dpar[0], @tmp[0]);
    if rci <> 0 then raise Exception.Create(s + 'dcg_init failed, code ' + IntToStr(rci));
    ipar[4] := MaxIter;               // Fortran ipar(5): iteration limit
    ipar[5] := 0;                     // ipar(6): no error messages on the console
    ipar[6] := 0;                     // ipar(7): no warnings either
    ipar[7] := 1;                     // ipar(8): stop at the iteration limit
    ipar[8] := 0;                     // ipar(9): not dcg's own residual test, because ...
    ipar[9] := 1;                     // ipar(10): ... the test is made here, at RCI_request 2
    ipar[10] := Ord(Precond <> spNone); // ipar(11): preconditioned
    dcg_check(@n, x, b, @rci, @ipar[0], @dpar[0], @tmp[0]);
    if (rci <> 0) and (rci <> -1001) and (rci <> -1010) and (rci <> -1011) then
      raise Exception.Create(s + 'dcg_check reported invalid parameters, code ' + IntToStr(rci));
    result := False;
    repeat
      dcg(@n, x, b, @rci, @ipar[0], @dpar[0], @tmp[0]);
      case rci of
        0: Break;                     // dcg's own stop: the iteration limit (it reports 0 for that, not -1)
        1: begin
             st := mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, H, dg, @tmp[0], 0.0, @tmp[n]);
             if st <> SPARSE_STATUS_SUCCESS then
               raise Exception.Create(s + 'mkl_sparse_d_mv failed, status ' + IntToStr(st));
           end;
        2: if DotP(n, @tmp[2*n], @tmp[2*n]) <= Tol*Tol*r0 then  // tmp's third column is the residual
           begin result := True; Break; end;
        3: PrecondApply(P, @tmp[2*n], @tmp[3*n], s);
        -1: Break;                    // iteration limit reached
        -2: raise Exception.Create(s + 'breakdown (p''Ap = 0): A is not positive definite');
      else
        raise Exception.Create(s + 'dcg failed, RCI_request = ' + IntToStr(rci));
      end;
    until False;
    Iterations := 0;
    dcg_get(@n, x, b, @rci, @ipar[0], @dpar[0], @tmp[0], @Iterations);
  finally
    if H <> nil then mkl_sparse_destroy(H);
    PrecondFree(P);
  end;
end;
{$ENDIF}

function SparseSolversMKLInUse: Boolean;
begin
  {$IFDEF USE_MKL_SPARSE_SOLVERS}
  result := SparseSolversUseLibraries;
  {$ELSE}
  result := False;
  {$ENDIF}
end;

function CGSolve(const A: TVMSparseMtx; const B: TVMobj; out Info: TSparseSolveInfo;
  Precond: TSparsePrecond; MaxIter: Integer; Tol: Double): TVMobj;
const
  s = 'Function CGSolve : ';
var
  n: Integer;
  bv: TDArr;
begin
  assert(A.Rows = A.Cols, s+'A must be square');
  assert(B.Rows*B.Cols = A.Rows, s+'B must be a vector of length A.Rows');
  assert(Precond <> spILUT, s+'ILUT is not symmetric and cannot precondition conjugate gradients');
  assert(MaxIter > 0, s+'MaxIter must be > 0');
  assert(Tol > 0, s+'Tol must be > 0');
  n := A.Rows;
  SetLength(bv, n);
  Move(B.DataPtr^, bv[0], n*SizeOf(Double));
  result := TVMobj.Create(n, 1);
  Info.Iterations := 0;
  {$IFDEF USE_MKL_SPARSE_SOLVERS}
  if SparseSolversUseLibraries then
    Info.Converged := CGMKL(A, @bv[0], result.DataPtr, Precond, MaxIter, Tol, Info.Iterations)
  else
  {$ENDIF}
    Info.Converged := CGPascal(A, @bv[0], result.DataPtr, Precond, MaxIter, Tol, Info.Iterations);
  Info.Residual := TrueResidual(A, result.DataPtr, @bv[0]);
end;

function CGSolve(const A: TVMSparseMtx; const B: TVMobj;
  Precond: TSparsePrecond; MaxIter: Integer; Tol: Double): TVMobj;
var
  Info: TSparseSolveInfo;
begin
  result := CGSolve(A, B, Info, Precond, MaxIter, Tol);
  if not Info.Converged then
    raise Exception.Create(Format('Function CGSolve : not converged after %d iterations (relative residual %.3g)',
      [Info.Iterations, Info.Residual]));
end;

function SparseIterativeSolve(const A: TVMSparseMtx; const B: TVMobj; out Method: string;
  Tol: Double; MaxIter: Integer): TVMobj;
var
  Info: TSparseSolveInfo;
begin
  if SparseIsSymmetric(A, 1e-6) then
  begin
    Method := 'CG';
    try
      result := CGSolve(A, B, Info, spILU0, MaxIter, Tol);
      if Info.Converged then Exit;
    except
      on Exception do ;       // a breakdown: GMRES below has the last word
    end;
  end;
  Method := 'GMRES';
  {$IFDEF USE_MKL_SPARSE_SOLVERS}
  result := GMRESSolve(A, B, spILU0, MaxIter, Tol);
  {$ELSE}
  result := FGMRESSolve(A, B, True, MaxIter, Tol);
  {$ENDIF}
end;

function SparseIterativeSolve(const A: TVMSparseMtx; const B: TVMobj;
  Tol: Double; MaxIter: Integer): TVMobj;
var
  Method: string;
begin
  result := SparseIterativeSolve(A, B, Method, Tol, MaxIter);
end;

{$IFDEF USE_MKL_SPARSE_SOLVERS}
function GMRESSolve(const A: TVMSparseMtx; const B: TVMobj; out Info: TSparseSolveInfo;
  Precond: TSparsePrecond; MaxIter: Integer; Tol: Double; Restart: Integer;
  ILUTTol: Double; ILUTFill: Integer): TVMobj;
const
  s = 'Function GMRESSolve : ';
var
  n, rci, st, i, tmpSize: Integer;
  ipar: array[0..127] of Integer;
  dpar: array[0..127] of Double;
  tmp, bv: TDArr;
  H: Pointer;
  P: TPrecondData;
  dg: TMKLMatrixDescr;
  x: PDouble;
begin
  assert(A.Rows = A.Cols, s+'A must be square');
  assert(B.Rows*B.Cols = A.Rows, s+'B must be a vector of length A.Rows');
  assert(MaxIter > 0, s+'MaxIter must be > 0');
  assert(Tol > 0, s+'Tol must be > 0');
  assert(Restart > 0, s+'Restart must be > 0');
  n := A.Rows;
  Restart := Min(Restart, n);
  SetLength(bv, n);
  Move(B.DataPtr^, bv[0], n*SizeOf(Double));
  result := TVMobj.Create(n, 1);
  x := result.DataPtr;
  for i := 0 to n - 1 do x[i] := 0;
  // MKL's documented size plus the margin FGMRESSolve in newVMsparse.pas uses
  tmpSize := (2*Restart + 1)*n + Restart*(Restart + 9) div 2 + 1 + 64*(n + Restart);
  SetLength(tmp, tmpSize);
  PrecondBuild(P, A, Precond, ILUTTol, ILUTFill, MaxIter, s);
  H := nil;
  try
    H := MakeHandle(A, s);
    dg := GeneralDescr;
    mkl_sparse_set_mv_hint(H, SPARSE_OPERATION_NON_TRANSPOSE, dg, MaxIter);
    mkl_sparse_optimize(H);
    FillChar(ipar, SizeOf(ipar), 0);
    FillChar(dpar, SizeOf(dpar), 0);
    rci := 0;
    dfgmres_init(@n, x, @bv[0], @rci, @ipar[0], @dpar[0], @tmp[0]);
    if rci <> 0 then raise Exception.Create(s + 'dfgmres_init failed, code ' + IntToStr(rci));
    ipar[4] := MaxIter;                 // Fortran ipar(5): iteration limit
    ipar[5] := 0;                       // ipar(6): no error messages on the console
    ipar[6] := 0;                       // ipar(7): no warnings
    ipar[7] := 1;                       // ipar(8): stop at the iteration limit
    ipar[8] := 1;                       // ipar(9): stop on the residual
    ipar[9] := 0;                       // ipar(10): no user-defined test
    ipar[10] := Ord(Precond <> spNone); // ipar(11): preconditioned
    ipar[11] := 1;                      // ipar(12): dfgmres checks for a zero vector itself
    ipar[14] := Restart;                // ipar(15): iterations before a restart
    dpar[0] := Tol;                     // dpar(1): relative tolerance
    dfgmres_check(@n, x, @bv[0], @rci, @ipar[0], @dpar[0], @tmp[0]);
    if (rci <> 0) and (rci <> -1001) and (rci <> -1010) and (rci <> -1011) then
      raise Exception.Create(s + 'dfgmres_check reported invalid parameters, code ' + IntToStr(rci));
    Info.Converged := False;
    rci := 0;
    repeat
      dfgmres(@n, x, @bv[0], @rci, @ipar[0], @dpar[0], @tmp[0]);
      case rci of
        0: begin Info.Converged := True; Break; end;
        1: begin
             st := mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, H, dg,
               @tmp[ipar[21]-1], 0.0, @tmp[ipar[22]-1]);
             if st <> SPARSE_STATUS_SUCCESS then
               raise Exception.Create(s + 'mkl_sparse_d_mv failed, status ' + IntToStr(st));
           end;
        3: PrecondApply(P, @tmp[ipar[21]-1], @tmp[ipar[22]-1], s);
        -1: Break;                      // iteration limit reached
      else
        raise Exception.Create(s + 'dfgmres failed, RCI_request = ' + IntToStr(rci));
      end;
    until False;
    ipar[12] := 0;                      // ipar(13): put the solution in x
    Info.Iterations := 0;
    dfgmres_get(@n, x, @bv[0], @rci, @ipar[0], @dpar[0], @tmp[0], @Info.Iterations);
  finally
    if H <> nil then mkl_sparse_destroy(H);
    PrecondFree(P);
  end;
  Move(B.DataPtr^, bv[0], n*SizeOf(Double));
  Info.Residual := TrueResidual(A, x, @bv[0]);
end;

function GMRESSolve(const A: TVMSparseMtx; const B: TVMobj;
  Precond: TSparsePrecond; MaxIter: Integer; Tol: Double; Restart: Integer;
  ILUTTol: Double; ILUTFill: Integer): TVMobj;
var
  Info: TSparseSolveInfo;
begin
  result := GMRESSolve(A, B, Info, Precond, MaxIter, Tol, Restart, ILUTTol, ILUTFill);
  if not Info.Converged then
    raise Exception.Create(Format('Function GMRESSolve : not converged after %d iterations (relative residual %.3g)',
      [Info.Iterations, Info.Residual]));
end;

function SparseQRSolve(const A: TVMSparseMtx; const B: TVMobj): TVMobj;
const
  s = 'Function SparseQRSolve : ';
var
  H: Pointer;
  st, m, n, k, c, r: Integer;
  bb, xx: TDArr;
  AsRow: Boolean;
begin
  m := A.Rows; n := A.Cols;
  assert(m >= n, s+'A must have at least as many rows as columns');
  AsRow := (B.Rows = 1) and (B.Cols = m) and (m <> 1);
  assert(AsRow or (B.Rows = m), s+'B must have A.Rows rows');
  if AsRow then k := 1 else k := B.Cols;
  result := TVMobj.Create(n, k);
  SetLength(bb, m); SetLength(xx, n);
  H := MakeHandle(A, s);
  try
    st := mkl_sparse_qr_reorder(H, GeneralDescr);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(s + 'mkl_sparse_qr_reorder failed, status ' + IntToStr(st));
    st := mkl_sparse_d_qr_factorize(H, nil);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(s + 'mkl_sparse_d_qr_factorize failed, status ' + IntToStr(st));
    // MKL takes one right-hand side at a time (status 6, not supported, for more)
    for c := 0 to k - 1 do
    begin
      if AsRow then Move(B.DataPtr^, bb[0], m*SizeOf(Double))
      else for r := 0 to m - 1 do bb[r] := B.DataPtr[r*k + c];
      st := mkl_sparse_d_qr_solve(SPARSE_OPERATION_NON_TRANSPOSE, H, nil, SPARSE_LAYOUT_COLUMN_MAJOR, 1,
        @xx[0], n, @bb[0], m);
      if st <> SPARSE_STATUS_SUCCESS then
        raise Exception.Create(s + 'mkl_sparse_d_qr_solve failed, status ' + IntToStr(st));
      for r := 0 to n - 1 do result.DataPtr[r*k + c] := xx[r];
    end;
  finally
    mkl_sparse_destroy(H);
  end;
end;

function DigitsFor(Tol: Double): Integer;
begin
  // the extended eigensolver's tolerance is 10^(-pm[1]+1)
  result := EnsureRange(Ceil(-Log10(Tol)) + 1, 1, 15);
end;

{ k eigenpairs as MKL returns them (vectors one after another, n numbers
  each) into Values (k,1) ascending and Vectors (n,k) }
procedure PackEigen(n, k: Integer; const E, X: TDArr; Descending: Boolean; out Values, Vectors: TVMobj);
var
  idx: TIArr;
  i, j, t: Integer;
begin
  SetLength(idx, k);
  for i := 0 to k - 1 do idx[i] := i;
  for i := 1 to k - 1 do                      // k is small: insertion sort
  begin
    t := idx[i]; j := i - 1;
    while (j >= 0) and ((E[idx[j]] > E[t]) xor Descending) and (E[idx[j]] <> E[t]) do
    begin
      idx[j+1] := idx[j]; Dec(j);
    end;
    idx[j+1] := t;
  end;
  Values := TVMobj.Create(k, 1);
  Vectors := TVMobj.Create(n, k);
  for j := 0 to k - 1 do
  begin
    Values.DataPtr[j] := E[idx[j]];
    for i := 0 to n - 1 do Vectors.DataPtr[i*k + j] := X[idx[j]*n + i];
  end;
end;

{ scales each column to unit length, or to v'Mv = 1: mkl_sparse_d_gv does
  not leave its vectors M-normalised (found by experiment 2026-12-24) }
procedure Normalise(var V: TVMobj; const M: TVMSparseMtx; Gen: Boolean);
var
  x, y: TDArr;
  i, j, n, k: Integer;
  nrm: Double;
begin
  n := V.Rows; k := V.Cols;
  SetLength(x, n); SetLength(y, n);
  for j := 0 to k - 1 do
  begin
    for i := 0 to n - 1 do x[i] := V.DataPtr[i*k + j];
    if Gen then
    begin
      CSRMulP(M, @x[0], @y[0]);
      nrm := DotP(n, @x[0], @y[0]);
    end
    else
      nrm := DotP(n, @x[0], @x[0]);
    if nrm > 0 then
    begin
      nrm := 1/Sqrt(nrm);
      for i := 0 to n - 1 do V.DataPtr[i*k + j] := x[i]*nrm;
    end;
  end;
end;

procedure EigKrylov(const A: TVMSparseMtx; const M: TVMSparseMtx; Gen: Boolean; K: Integer; Largest: Boolean;
  out Values, Vectors: TVMobj; Tol: Double; const s: string);
var
  HA, HB: Pointer;
  pm: array[0..127] of Integer;
  E, X, res: TDArr;
  st, found, n: Integer;
  which: AnsiChar;
begin
  n := A.Rows;
  assert(A.Rows = A.Cols, s+'A must be square');
  assert((K >= 1) and (K < n), s+'K must be at least 1 and less than the size of A');
  assert(Tol > 0, s+'Tol must be > 0');
  assert(SparseIsSymmetric(A), s+'A must be symmetric');
  if Gen then
  begin
    assert((M.Rows = n) and (M.Cols = n), s+'M must be the size of A');
    assert(SparseIsSymmetric(M), s+'M must be symmetric');
  end;
  SetLength(E, K); SetLength(X, K*n); SetLength(res, K);
  FillChar(pm, SizeOf(pm), 0);
  st := mkl_sparse_ee_init(@pm[0]);
  if st <> SPARSE_STATUS_SUCCESS then
    raise Exception.Create(s + 'mkl_sparse_ee_init failed, status ' + IntToStr(st));
  pm[1] := DigitsFor(Tol);      // tolerance 10^(-pm[1]+1); the default, 6, leaves vectors good to 1e-6 only
  pm[6] := 1;                   // compute the vectors as well
  if Largest then which := 'L' else which := 'S';
  HA := MakeHandle(A, s);
  HB := nil;
  try
    found := 0;
    if Gen then
    begin
      HB := MakeHandle(M, s);
      st := mkl_sparse_d_gv(@which, @pm[0], HA, SymmetricDescr, HB, SymmetricDescr, K, @found, @E[0], @X[0], @res[0]);
    end
    else
      st := mkl_sparse_d_ev(@which, @pm[0], HA, SymmetricDescr, K, @found, @E[0], @X[0], @res[0]);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(s + 'the eigensolver failed, status ' + IntToStr(st));
    if found < 1 then
      raise Exception.Create(s + 'no eigenvalue converged');
  finally
    mkl_sparse_destroy(HA);
    if HB <> nil then mkl_sparse_destroy(HB);
  end;
  PackEigen(n, Min(found, K), E, X, False, Values, Vectors);
  Normalise(Vectors, M, Gen);
end;

procedure SparseEigSym(const A: TVMSparseMtx; K: Integer; Largest: Boolean;
  out Values, Vectors: TVMobj; Tol: Double);
begin
  EigKrylov(A, A, False, K, Largest, Values, Vectors, Tol, 'Procedure SparseEigSym : ');
end;

procedure SparseEigSymGen(const A, M: TVMSparseMtx; K: Integer; Largest: Boolean;
  out Values, Vectors: TVMobj; Tol: Double);
begin
  EigKrylov(A, M, True, K, Largest, Values, Vectors, Tol, 'Procedure SparseEigSymGen : ');
end;

function EigFeast(const A: TVMSparseMtx; const M: TVMSparseMtx; Gen: Boolean; EMin, EMax: Double;
  out Values, Vectors: TVMobj; Subspace: Integer; const s: string): Integer;
var
  fpm: array[0..127] of Integer;
  ia, ja, ib, jb: TIArr;
  E, X, res: TDArr;
  n, m0, found, info, loop: Integer;
  eps: Double;
  uplo: AnsiChar;
  Auto: Boolean;
begin
  n := A.Rows;
  assert(A.Rows = A.Cols, s+'A must be square');
  assert(EMax > EMin, s+'EMax must be greater than EMin');
  assert(Subspace >= 0, s+'Subspace must not be negative');
  assert(SparseIsSymmetric(A), s+'A must be symmetric');
  if Gen then
  begin
    assert((M.Rows = n) and (M.Cols = n), s+'M must be the size of A');
    assert(SparseIsSymmetric(M), s+'M must be symmetric');
  end;
  OneBased(A, ia, ja);
  if Gen then OneBased(M, ib, jb);
  Auto := Subspace = 0;
  if Auto then m0 := Min(n, 32) else m0 := Min(n, Subspace);
  uplo := 'F';                       // the full matrix is stored
  repeat
    feastinit(@fpm[0]);
    fpm[0] := 0;                     // nothing on the console
    SetLength(E, m0); SetLength(X, m0*n); SetLength(res, m0);
    found := 0; info := 0; loop := 0; eps := 0;
    if Gen then
      dfeast_scsrgv(@uplo, @n, A.ValuesData, @ia[0], @ja[0], M.ValuesData, @ib[0], @jb[0], @fpm[0],
        @eps, @loop, @EMin, @EMax, @m0, @E[0], @X[0], @found, @res[0], @info)
    else
      dfeast_scsrev(@uplo, @n, A.ValuesData, @ia[0], @ja[0], @fpm[0],
        @eps, @loop, @EMin, @EMax, @m0, @E[0], @X[0], @found, @res[0], @info);
    if (info = 3) and (m0 < n) and Auto then    // subspace too small: try a bigger one
    begin
      m0 := Min(n, 2*m0);
      Continue;
    end;
    Break;
  until False;
  case info of
    0: ;
    1: Exit(0);                      // no eigenvalue in the interval
    2: raise Exception.Create(s + 'FEAST did not converge');
    3: raise Exception.Create(s + 'Subspace is too small for the eigenvalues in the interval');
  else
    raise Exception.Create(s + 'FEAST failed, info = ' + IntToStr(info));
  end;
  result := found;
  if found > 0 then
  begin
    PackEigen(n, found, E, X, False, Values, Vectors);
    Normalise(Vectors, M, Gen);
  end;
end;

function SparseEigInterval(const A: TVMSparseMtx; EMin, EMax: Double;
  out Values, Vectors: TVMobj; Subspace: Integer): Integer;
begin
  result := EigFeast(A, A, False, EMin, EMax, Values, Vectors, Subspace, 'Function SparseEigInterval : ');
end;

function SparseEigIntervalGen(const A, M: TVMSparseMtx; EMin, EMax: Double;
  out Values, Vectors: TVMobj; Subspace: Integer): Integer;
begin
  result := EigFeast(A, M, True, EMin, EMax, Values, Vectors, Subspace, 'Function SparseEigIntervalGen : ');
end;

procedure SparseSVD(const A: TVMSparseMtx; K: Integer; Largest: Boolean;
  out S, U, V: TVMobj; Tol: Double);
const
  w = 'Procedure SparseSVD : ';
var
  H: Pointer;
  pm: array[0..127] of Integer;
  E, XL, XR, res, y: TDArr;
  st, found, m, n, j, i: Integer;
  whichE, whichV: AnsiChar;
  col: TVMobj;
begin
  m := A.Rows; n := A.Cols;
  assert((K >= 1) and (K < Min(m, n)), w+'K must be at least 1 and less than both dimensions of A');
  assert(Tol > 0, w+'Tol must be > 0');
  SetLength(E, K); SetLength(XL, K*m); SetLength(XR, K*n); SetLength(res, K);
  FillChar(pm, SizeOf(pm), 0);
  st := mkl_sparse_ee_init(@pm[0]);
  if st <> SPARSE_STATUS_SUCCESS then
    raise Exception.Create(w + 'mkl_sparse_ee_init failed, status ' + IntToStr(st));
  pm[1] := DigitsFor(Tol);
  pm[6] := 1;
  if Largest then whichE := 'L' else whichE := 'S';
  whichV := 'R';                 // MKL computes one side only; the left vectors are A v / sigma below
  H := MakeHandle(A, w);
  try
    found := 0;
    st := mkl_sparse_d_svd(@whichE, @whichV, @pm[0], H, GeneralDescr, K, @found, @E[0], @XL[0], @XR[0], @res[0]);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(w + 'mkl_sparse_d_svd failed, status ' + IntToStr(st));
    if found < 1 then
      raise Exception.Create(w + 'no singular value converged');
  finally
    mkl_sparse_destroy(H);
  end;
  found := Min(found, K);
  PackEigen(n, found, E, XR, True, S, V);
  U := TVMobj.Create(m, found);
  SetLength(y, m);
  col := TVMobj.Create(n, 1);
  for j := 0 to found - 1 do
  begin
    for i := 0 to n - 1 do col.DataPtr[i] := V.DataPtr[i*found + j];
    CSRMulP(A, col.DataPtr, @y[0]);
    for i := 0 to m - 1 do
      if S.DataPtr[j] > 0 then U.DataPtr[i*found + j] := y[i]/S.DataPtr[j]
      else U.DataPtr[i*found + j] := 0;
  end;
end;
{$ENDIF}

{$IFDEF USE_MKL_SPARSE_SOLVERS}
  {$IFDEF WINDOWS}
initialization
  LoadSparseSolverFunctions;
  {$ENDIF}
{$ENDIF}

end.
