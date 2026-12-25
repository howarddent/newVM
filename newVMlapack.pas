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

unit newVMlapack;

{*******************************************************************************

     Dense linear algebra for the four TVMobj* types, beyond the LinearSolve/
     Invert/Det/EigDecompose family in each type's own unit: singular value
     decomposition and what follows from it, Cholesky, symmetric-indefinite,
     triangular, tridiagonal and band solves, least squares, QR, symmetric/
     Hermitian and general eigenproblems, Schur and Hessenberg forms, matrix
     norms and condition numbers.

     Backed by LAPACK through the LAPACKE C interface (MKL's, or Arm
     Performance Libraries'), with a plain-Pascal body for a machine with
     neither.

     CONVENTIONS
       - Every routine has four overloads, one per type (TVMobj, TVMobjS,
         TVMobjZ, TVMobjC); the name is the same and the argument type
         picks the overload. Where the real and complex cases have
         different names in LAPACK, they do here too: SymSolve/HermSolve,
         EigSym/EigHerm, EigValsSym/EigValsHerm, EigSymGen/EigHermGen.
       - Arguments are never modified (LAPACK works on copies).
       - Results that are real whatever the matrix type - singular values,
         eigenvalues of a Hermitian matrix, norms - come back in the
         matching real type (TVMobj for TVMobj/TVMobjZ, TVMobjS for
         TVMobjS/TVMobjC), vectors as n x 1 columns.
       - Factorisations and solves return LAPACK's info: 0 for success,
         j > 0 for the numerical failure each routine describes. They do
         not assert on it. Shape errors assert, as elsewhere in newVM.
       - Storage is row-major throughout, as in the rest of newVM.

     BACK ENDS
       USE_LAPACKE (HAVE_LAPACKE set by newvmconfigure, and
       NEWVM_NO_LAPACKE not defined): each routine is one or two LAPACKE
       calls. On Unix with MKL the entry points are link-time externals;
       on Windows, on Unix with ArmPL, and on a Mac with Accelerate's new
       LAPACK, they are procedural variables filled in when this unit
       starts (OneAPI's MKLProc / ArmPLProc, or AccelLAPACKE.pas's
       row-major shims over Accelerate's Fortran-interface routines).
       They are declared here, under lpk_* names, not in OneAPI.pas, so a
       program that does not use this unit does not depend on them.

       Otherwise: one plain-Pascal implementation in double-precision
       complex arithmetic, which all four types convert to and from (see
       the comment on the core below). It is correct and simple, not fast:
       Jacobi rotations for the SVD and the Hermitian eigenproblem,
       Householder reflections for QR and Hessenberg, a single-shift QR
       iteration for the complex Schur form. Differences from LAPACK:
         - Schur on the REAL types asserts: the real quasi-triangular form
           needs the double-shift QR iteration. The complex types work.
         - EigGen solves the standard problem for inv(B)*A, so B must be
           non-singular and every Beta is 1.
         - RCond is exact (from the inverse) where ?gecon estimates.
         - QR's R can have a negative or complex diagonal where LAPACK's
           has a real one; Q*R is the same matrix.
       Define NEWVM_NO_LAPACKE to force this path where LAPACKE exists,
       which is how it is tested.

*******************************************************************************}

{$mode delphi}{$H+}
{$Align 8}
{$POINTERMATH ON}

{$I newVMConfig.inc}
{$IFDEF HAVE_LAPACKE}
  {$IFNDEF NEWVM_NO_LAPACKE}
    {$DEFINE USE_LAPACKE}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, OneAPI, newVMI, newVM, newVMSingle, newVMComplex, newVMComplexSingle
  {$IFDEF HAVE_ACCELERATE_LAPACK}, AccelLAPACKE{$ENDIF};

{ Singular value decomposition, A = U * diag(S) * VT. S is a column of the
  min(m,n) singular values, largest first, in the matching real type. By
  default the thin form: U is m x k and VT is k x n, k = min(m,n). With
  Full, U is m x m and VT is n x n. VT is V's conjugate transpose, as
  LAPACK returns it. Returns LAPACK's info (0 = success). ?gesdd. }
function SVD(const A: TVMobj; out U: TVMobj; out S: TVMobj; out VT: TVMobj; Full: Boolean = False): Integer; overload;
function SVD(const A: TVMobjS; out U: TVMobjS; out S: TVMobjS; out VT: TVMobjS; Full: Boolean = False): Integer; overload;
function SVD(const A: TVMobjZ; out U: TVMobjZ; out S: TVMobj; out VT: TVMobjZ; Full: Boolean = False): Integer; overload;
function SVD(const A: TVMobjC; out U: TVMobjC; out S: TVMobjS; out VT: TVMobjC; Full: Boolean = False): Integer; overload;

{ The singular values alone, largest first. ?gesdd with jobz = 'N'. }
function SingularValues(const A: TVMobj): TVMobj; overload;
function SingularValues(const A: TVMobjS): TVMobjS; overload;
function SingularValues(const A: TVMobjZ): TVMobj; overload;
function SingularValues(const A: TVMobjC): TVMobjS; overload;

{ Moore-Penrose pseudo-inverse (n x m), from the SVD. Singular values at or
  below RCond*S[0] count as zero; RCond < 0 means max(m,n)*eps. }
function Pinv(const A: TVMobj; RCond: Double = -1): TVMobj; overload;
function Pinv(const A: TVMobjS; RCond: Single = -1): TVMobjS; overload;
function Pinv(const A: TVMobjZ; RCond: Double = -1): TVMobjZ; overload;
function Pinv(const A: TVMobjC; RCond: Single = -1): TVMobjC; overload;

{ Numerical rank: the number of singular values above Tol. Tol < 0 means
  max(m,n)*eps*S[0]. Unlike Pinv's RCond, Tol is an absolute size. }
function Rank(const A: TVMobj; Tol: Double = -1): Integer; overload;
function Rank(const A: TVMobjS; Tol: Single = -1): Integer; overload;
function Rank(const A: TVMobjZ; Tol: Double = -1): Integer; overload;
function Rank(const A: TVMobjC; Tol: Single = -1): Integer; overload;

{ 2-norm condition number, S[0]/S[k-1]; infinity for a singular matrix. }
function Cond(const A: TVMobj): Double; overload;
function Cond(const A: TVMobjS): Single; overload;
function Cond(const A: TVMobjZ): Double; overload;
function Cond(const A: TVMobjC): Single; overload;

{ Cholesky factor of a symmetric (Hermitian) positive-definite matrix:
  A = L * L^H, L lower triangular. Only A's lower triangle is read. Returns
  0, or j > 0 if the leading minor of order j is not positive definite, in
  which case L is not a usable factor. ?potrf. }
function Cholesky(const A: TVMobj; out L: TVMobj): Integer; overload;
function Cholesky(const A: TVMobjS; out L: TVMobjS): Integer; overload;
function Cholesky(const A: TVMobjZ; out L: TVMobjZ): Integer; overload;
function Cholesky(const A: TVMobjC; out L: TVMobjC): Integer; overload;

{ Solves A*X = B for symmetric (Hermitian) positive-definite A, through its
  Cholesky factor. A and B are left untouched. Returns as Cholesky.
  ?potrf + ?potrs. }
function CholeskySolve(const A, B: TVMobj; out X: TVMobj): Integer; overload;
function CholeskySolve(const A, B: TVMobjS; out X: TVMobjS): Integer; overload;
function CholeskySolve(const A, B: TVMobjZ; out X: TVMobjZ): Integer; overload;
function CholeskySolve(const A, B: TVMobjC; out X: TVMobjC): Integer; overload;

{ Solves A*X = B for a symmetric (SymSolve, real types) or Hermitian
  (HermSolve, complex types) matrix that need not be positive definite.
  Only A's lower triangle is read. Returns 0, or j > 0 if A is singular.
  ?sysv / ?hesv (Bunch-Kaufman). }
function SymSolve(const A, B: TVMobj; out X: TVMobj): Integer; overload;
function SymSolve(const A, B: TVMobjS; out X: TVMobjS): Integer; overload;
function HermSolve(const A, B: TVMobjZ; out X: TVMobjZ): Integer; overload;
function HermSolve(const A, B: TVMobjC; out X: TVMobjC): Integer; overload;

{ Solves a tridiagonal system. DL (sub-diagonal, n-1 elements), D
  (diagonal, n) and DU (super-diagonal, n-1) are vectors of either
  orientation; B has n rows. Returns 0, or j > 0 for a zero pivot. ?gtsv. }
function TridiagSolve(const DL, D, DU, B: TVMobj; out X: TVMobj): Integer; overload;
function TridiagSolve(const DL, D, DU, B: TVMobjS; out X: TVMobjS): Integer; overload;
function TridiagSolve(const DL, D, DU, B: TVMobjZ; out X: TVMobjZ): Integer; overload;
function TridiagSolve(const DL, D, DU, B: TVMobjC; out X: TVMobjC): Integer; overload;

{ Solves A*X = B for a band matrix with KL sub-diagonals and KU
  super-diagonals. A is passed as an ordinary n x n matrix; elements
  outside the band are not read. Returns 0, or j > 0 for a zero pivot.
  ?gbsv. }
function BandSolve(const A, B: TVMobj; KL, KU: Integer; out X: TVMobj): Integer; overload;
function BandSolve(const A, B: TVMobjS; KL, KU: Integer; out X: TVMobjS): Integer; overload;
function BandSolve(const A, B: TVMobjZ; KL, KU: Integer; out X: TVMobjZ): Integer; overload;
function BandSolve(const A, B: TVMobjC; KL, KU: Integer; out X: TVMobjC): Integer; overload;

{ Solves T*X = B for triangular T (upper if Upper, else lower; the other
  triangle is not read). With Trans the system is T^H * X = B (T^T for the
  real types). With UnitDiag the diagonal is taken as ones. Returns 0, or
  j > 0 if T[j,j] is zero. ?trtrs. }
function TriSolve(const T, B: TVMobj; Upper: Boolean; out X: TVMobj; Trans: Boolean = False; UnitDiag: Boolean = False): Integer; overload;
function TriSolve(const T, B: TVMobjS; Upper: Boolean; out X: TVMobjS; Trans: Boolean = False; UnitDiag: Boolean = False): Integer; overload;
function TriSolve(const T, B: TVMobjZ; Upper: Boolean; out X: TVMobjZ; Trans: Boolean = False; UnitDiag: Boolean = False): Integer; overload;
function TriSolve(const T, B: TVMobjC; Upper: Boolean; out X: TVMobjC; Trans: Boolean = False; UnitDiag: Boolean = False): Integer; overload;

{ Least squares for a full-rank A (m x n) and B (m x nrhs): X (n x nrhs)
  minimises |A*X - B| when m >= n, and is the minimum-norm solution of
  A*X = B when m < n. Returns 0, or j > 0 if A is rank deficient. ?gels. }
function LeastSquares(const A, B: TVMobj; out X: TVMobj): Integer; overload;
function LeastSquares(const A, B: TVMobjS; out X: TVMobjS): Integer; overload;
function LeastSquares(const A, B: TVMobjZ; out X: TVMobjZ): Integer; overload;
function LeastSquares(const A, B: TVMobjC; out X: TVMobjC): Integer; overload;

{ Minimum-norm least squares that tolerates rank deficiency, through the
  SVD. Singular values at or below RCond*S[0] count as zero (RCond < 0:
  machine precision); ARank returns how many were kept. ?gelsd. }
function LeastSquaresSVD(const A, B: TVMobj; out X: TVMobj; out ARank: Integer; RCond: Double = -1): Integer; overload;
function LeastSquaresSVD(const A, B: TVMobjS; out X: TVMobjS; out ARank: Integer; RCond: Single = -1): Integer; overload;
function LeastSquaresSVD(const A, B: TVMobjZ; out X: TVMobjZ; out ARank: Integer; RCond: Double = -1): Integer; overload;
function LeastSquaresSVD(const A, B: TVMobjC; out X: TVMobjC; out ARank: Integer; RCond: Single = -1): Integer; overload;

{ Thin QR factorisation, A (m x n) = Q * R: Q is m x k with orthonormal
  columns, R is k x n upper trapezoidal, k = min(m,n). ?geqrf + ?orgqr /
  ?ungqr. }
function QR(const A: TVMobj; out Q, R: TVMobj): Integer; overload;
function QR(const A: TVMobjS; out Q, R: TVMobjS): Integer; overload;
function QR(const A: TVMobjZ; out Q, R: TVMobjZ): Integer; overload;
function QR(const A: TVMobjC; out Q, R: TVMobjC): Integer; overload;

{ QR with column pivoting: A[:, P] = Q * R, the diagonal of R decreasing
  in size. P is an n x 1 index object: P[j,0] is the column of A that ends
  up as column j. ?geqp3. }
function QRPivot(const A: TVMobj; out Q, R: TVMobj; out P: TVMobjI): Integer; overload;
function QRPivot(const A: TVMobjS; out Q, R: TVMobjS; out P: TVMobjI): Integer; overload;
function QRPivot(const A: TVMobjZ; out Q, R: TVMobjZ; out P: TVMobjI): Integer; overload;
function QRPivot(const A: TVMobjC; out Q, R: TVMobjC; out P: TVMobjI): Integer; overload;

{ Eigenvalues and eigenvectors of a symmetric (EigSym, real types) or
  Hermitian (EigHerm, complex types) matrix. W is a column of the
  eigenvalues in ascending order, in the matching real type; the columns
  of V are the orthonormal eigenvectors. Only A's lower triangle is read.
  ?syevd / ?heevd. }
function EigSym(const A: TVMobj; out W: TVMobj; out V: TVMobj): Integer; overload;
function EigSym(const A: TVMobjS; out W: TVMobjS; out V: TVMobjS): Integer; overload;
function EigHerm(const A: TVMobjZ; out W: TVMobj; out V: TVMobjZ): Integer; overload;
function EigHerm(const A: TVMobjC; out W: TVMobjS; out V: TVMobjC): Integer; overload;

{ The eigenvalues alone, ascending. }
function EigValsSym(const A: TVMobj): TVMobj; overload;
function EigValsSym(const A: TVMobjS): TVMobjS; overload;
function EigValsHerm(const A: TVMobjZ): TVMobj; overload;
function EigValsHerm(const A: TVMobjC): TVMobjS; overload;

{ Generalised symmetric-definite problem A*x = lambda*B*x, B positive
  definite. W ascending; V normalised so that V^H * B * V = I. Lower
  triangles of A and B are read. Returns 0; j <= n if the eigen-iteration
  failed; n + j if B's leading minor of order j is not positive definite.
  ?sygvd / ?hegvd. }
function EigSymGen(const A, B: TVMobj; out W: TVMobj; out V: TVMobj): Integer; overload;
function EigSymGen(const A, B: TVMobjS; out W: TVMobjS; out V: TVMobjS): Integer; overload;
function EigHermGen(const A, B: TVMobjZ; out W: TVMobj; out V: TVMobjZ): Integer; overload;
function EigHermGen(const A, B: TVMobjC; out W: TVMobjS; out V: TVMobjC): Integer; overload;

{ Eigenvalues (W, n x 1) and right eigenvectors (columns of V, unit
  Euclidean norm) of a general COMPLEX square matrix. For a real matrix
  use EigDecompose (newVMComplex.pas) or EigDecomposeS. ?geev. }
function Eig(const A: TVMobjZ; out W, V: TVMobjZ): Integer; overload;
function Eig(const A: TVMobjC; out W, V: TVMobjC): Integer; overload;

{ Generalised problem A*x = lambda*B*x for general square A and B. The
  eigenvalues are Alpha[j]/Beta[j] (Beta[j] = 0 marks an infinite one);
  the columns of V are the right eigenvectors. All three outputs are the
  complex type of A's precision. ?ggev. }
function EigGen(const A, B: TVMobj; out Alpha, Beta, V: TVMobjZ): Integer; overload;
function EigGen(const A, B: TVMobjS; out Alpha, Beta, V: TVMobjC): Integer; overload;
function EigGen(const A, B: TVMobjZ; out Alpha, Beta, V: TVMobjZ): Integer; overload;
function EigGen(const A, B: TVMobjC; out Alpha, Beta, V: TVMobjC): Integer; overload;

{ Schur decomposition, A = Z * T * Z^H, Z orthogonal/unitary. For the
  complex types T is upper triangular; for the real types it is the real
  Schur form (upper quasi-triangular, a 2 x 2 diagonal block for each
  complex pair of eigenvalues). ?gees. }
function Schur(const A: TVMobj; out T, Z: TVMobj): Integer; overload;
function Schur(const A: TVMobjS; out T, Z: TVMobjS): Integer; overload;
function Schur(const A: TVMobjZ; out T, Z: TVMobjZ): Integer; overload;
function Schur(const A: TVMobjC; out T, Z: TVMobjC): Integer; overload;

{ Reduction to upper Hessenberg form, A = Q * H * Q^H. ?gehrd + ?orghr /
  ?unghr. }
function Hessenberg(const A: TVMobj; out H, Q: TVMobj): Integer; overload;
function Hessenberg(const A: TVMobjS; out H, Q: TVMobjS): Integer; overload;
function Hessenberg(const A: TVMobjZ; out H, Q: TVMobjZ): Integer; overload;
function Hessenberg(const A: TVMobjC; out H, Q: TVMobjC): Integer; overload;

{ Reciprocal condition number in the 1-norm, 1/(|A|_1 * |inv(A)|_1), from
  an LU factorisation; 0 for a singular matrix. ?getrf + ?gecon, which
  estimates it without forming the inverse. }
function RCond(const A: TVMobj): Double; overload;
function RCond(const A: TVMobjS): Single; overload;
function RCond(const A: TVMobjZ): Double; overload;
function RCond(const A: TVMobjC): Single; overload;

{ Matrix norms: Norm1 the largest column sum, NormInf the largest row sum,
  NormFro the Frobenius norm, NormMax the largest element in modulus (all
  of moduli for the complex types). The type units' own Norm/NormS/... are
  the Euclidean norm of a vector. ?lange. }
function Norm1(const A: TVMobj): Double; overload;
function NormInf(const A: TVMobj): Double; overload;
function NormFro(const A: TVMobj): Double; overload;
function NormMax(const A: TVMobj): Double; overload;
function Norm1(const A: TVMobjS): Single; overload;
function NormInf(const A: TVMobjS): Single; overload;
function NormFro(const A: TVMobjS): Single; overload;
function NormMax(const A: TVMobjS): Single; overload;
function Norm1(const A: TVMobjZ): Double; overload;
function NormInf(const A: TVMobjZ): Double; overload;
function NormFro(const A: TVMobjZ): Double; overload;
function NormMax(const A: TVMobjZ): Double; overload;
function Norm1(const A: TVMobjC): Single; overload;
function NormInf(const A: TVMobjC): Single; overload;
function NormFro(const A: TVMobjC): Single; overload;
function NormMax(const A: TVMobjC): Single; overload;

implementation

{$IFDEF USE_LAPACKE}
const
  LAPACK_ROW_MAJOR = 101;

{ LAPACKE entry points, LP64 (32-bit integers), under local lpk_* names. }
  {$IF DEFINED(UNIX) AND DEFINED(HAVE_MKL)}
function lpk_dgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PDouble; lda: Integer; s: PDouble; u: PDouble; ldu: Integer; vt: PDouble; ldvt: Integer): Integer; cdecl; external name 'LAPACKE_dgesdd';
function lpk_dpotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer): Integer; cdecl; external name 'LAPACKE_dpotrf';
function lpk_dpotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl; external name 'LAPACKE_dpotrs';
function lpk_dsysv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl; external name 'LAPACKE_dsysv';
function lpk_dgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PDouble; b: PDouble; ldb: Integer): Integer; cdecl; external name 'LAPACKE_dgtsv';
function lpk_dgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PDouble; ldab: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl; external name 'LAPACKE_dgbsv';
function lpk_dtrtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl; external name 'LAPACKE_dtrtrs';
function lpk_dgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl; external name 'LAPACKE_dgels';
function lpk_dgelsd(layout: Integer; m, n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; s: PDouble; rcond: Double; rank: PInteger): Integer; cdecl; external name 'LAPACKE_dgelsd';
function lpk_dgeqrf(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl; external name 'LAPACKE_dgeqrf';
function lpk_dorgqr(layout: Integer; m, n, k: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl; external name 'LAPACKE_dorgqr';
function lpk_dgeqp3(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; jpvt: PInteger; tau: PDouble): Integer; cdecl; external name 'LAPACKE_dgeqp3';
function lpk_dsyevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; w: PDouble): Integer; cdecl; external name 'LAPACKE_dsyevd';
function lpk_dsygvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; w: PDouble): Integer; cdecl; external name 'LAPACKE_dsygvd';
function lpk_dggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; alphar, alphai, beta: PDouble; vl: PDouble; ldvl: Integer; vr: PDouble; ldvr: Integer): Integer; cdecl; external name 'LAPACKE_dggev';
function lpk_dgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PDouble; lda: Integer; sdim: PInteger; wr, wi: PDouble; vs: PDouble; ldvs: Integer): Integer; cdecl; external name 'LAPACKE_dgees';
function lpk_dgehrd(layout: Integer; n, ilo, ihi: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl; external name 'LAPACKE_dgehrd';
function lpk_dorghr(layout: Integer; n, ilo, ihi: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl; external name 'LAPACKE_dorghr';
function lpk_dgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PDouble; lda: Integer; anorm: Double; rcond: PDouble): Integer; cdecl; external name 'LAPACKE_dgecon';
function lpk_dlange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PDouble; lda: Integer): Double; cdecl; external name 'LAPACKE_dlange';
function lpk_dgetrf(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; ipiv: PInteger): Integer; cdecl; external name 'LAPACKE_dgetrf';
function lpk_sgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PSingle; lda: Integer; s: PSingle; u: PSingle; ldu: Integer; vt: PSingle; ldvt: Integer): Integer; cdecl; external name 'LAPACKE_sgesdd';
function lpk_spotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer): Integer; cdecl; external name 'LAPACKE_spotrf';
function lpk_spotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl; external name 'LAPACKE_spotrs';
function lpk_ssysv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl; external name 'LAPACKE_ssysv';
function lpk_sgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PSingle; b: PSingle; ldb: Integer): Integer; cdecl; external name 'LAPACKE_sgtsv';
function lpk_sgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PSingle; ldab: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl; external name 'LAPACKE_sgbsv';
function lpk_strtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl; external name 'LAPACKE_strtrs';
function lpk_sgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl; external name 'LAPACKE_sgels';
function lpk_sgelsd(layout: Integer; m, n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; s: PSingle; rcond: Single; rank: PInteger): Integer; cdecl; external name 'LAPACKE_sgelsd';
function lpk_sgeqrf(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl; external name 'LAPACKE_sgeqrf';
function lpk_sorgqr(layout: Integer; m, n, k: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl; external name 'LAPACKE_sorgqr';
function lpk_sgeqp3(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; jpvt: PInteger; tau: PSingle): Integer; cdecl; external name 'LAPACKE_sgeqp3';
function lpk_ssyevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer; w: PSingle): Integer; cdecl; external name 'LAPACKE_ssyevd';
function lpk_ssygvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; w: PSingle): Integer; cdecl; external name 'LAPACKE_ssygvd';
function lpk_sggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; alphar, alphai, beta: PSingle; vl: PSingle; ldvl: Integer; vr: PSingle; ldvr: Integer): Integer; cdecl; external name 'LAPACKE_sggev';
function lpk_sgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PSingle; lda: Integer; sdim: PInteger; wr, wi: PSingle; vs: PSingle; ldvs: Integer): Integer; cdecl; external name 'LAPACKE_sgees';
function lpk_sgehrd(layout: Integer; n, ilo, ihi: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl; external name 'LAPACKE_sgehrd';
function lpk_sorghr(layout: Integer; n, ilo, ihi: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl; external name 'LAPACKE_sorghr';
function lpk_sgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PSingle; lda: Integer; anorm: Single; rcond: PSingle): Integer; cdecl; external name 'LAPACKE_sgecon';
function lpk_slange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PSingle; lda: Integer): Single; cdecl; external name 'LAPACKE_slange';
function lpk_sgetrf(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; ipiv: PInteger): Integer; cdecl; external name 'LAPACKE_sgetrf';
function lpk_zgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PComplex16; lda: Integer; s: PDouble; u: PComplex16; ldu: Integer; vt: PComplex16; ldvt: Integer): Integer; cdecl; external name 'LAPACKE_zgesdd';
function lpk_zpotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PComplex16; lda: Integer): Integer; cdecl; external name 'LAPACKE_zpotrf';
function lpk_zpotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer): Integer; cdecl; external name 'LAPACKE_zpotrs';
function lpk_zhesv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex16; lda: Integer; ipiv: PInteger; b: PComplex16; ldb: Integer): Integer; cdecl; external name 'LAPACKE_zhesv';
function lpk_zgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PComplex16; b: PComplex16; ldb: Integer): Integer; cdecl; external name 'LAPACKE_zgtsv';
function lpk_zgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PComplex16; ldab: Integer; ipiv: PInteger; b: PComplex16; ldb: Integer): Integer; cdecl; external name 'LAPACKE_zgbsv';
function lpk_ztrtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer): Integer; cdecl; external name 'LAPACKE_ztrtrs';
function lpk_zgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer): Integer; cdecl; external name 'LAPACKE_zgels';
function lpk_zgelsd(layout: Integer; m, n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer; s: PDouble; rcond: Double; rank: PInteger): Integer; cdecl; external name 'LAPACKE_zgelsd';
function lpk_zgeqrf(layout: Integer; m, n: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl; external name 'LAPACKE_zgeqrf';
function lpk_zungqr(layout: Integer; m, n, k: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl; external name 'LAPACKE_zungqr';
function lpk_zgeqp3(layout: Integer; m, n: Integer; a: PComplex16; lda: Integer; jpvt: PInteger; tau: PComplex16): Integer; cdecl; external name 'LAPACKE_zgeqp3';
function lpk_zheevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex16; lda: Integer; w: PDouble): Integer; cdecl; external name 'LAPACKE_zheevd';
function lpk_zgeev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex16; lda: Integer; w: PComplex16; vl: PComplex16; ldvl: Integer; vr: PComplex16; ldvr: Integer): Integer; cdecl; external name 'LAPACKE_zgeev';
function lpk_zhegvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer; w: PDouble): Integer; cdecl; external name 'LAPACKE_zhegvd';
function lpk_zggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer; alpha, beta: PComplex16; vl: PComplex16; ldvl: Integer; vr: PComplex16; ldvr: Integer): Integer; cdecl; external name 'LAPACKE_zggev';
function lpk_zgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PComplex16; lda: Integer; sdim: PInteger; w: PComplex16; vs: PComplex16; ldvs: Integer): Integer; cdecl; external name 'LAPACKE_zgees';
function lpk_zgehrd(layout: Integer; n, ilo, ihi: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl; external name 'LAPACKE_zgehrd';
function lpk_zunghr(layout: Integer; n, ilo, ihi: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl; external name 'LAPACKE_zunghr';
function lpk_zgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PComplex16; lda: Integer; anorm: Double; rcond: PDouble): Integer; cdecl; external name 'LAPACKE_zgecon';
function lpk_zlange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PComplex16; lda: Integer): Double; cdecl; external name 'LAPACKE_zlange';
function lpk_zgetrf(layout: Integer; m, n: Integer; a: PComplex16; lda: Integer; ipiv: PInteger): Integer; cdecl; external name 'LAPACKE_zgetrf';
function lpk_cgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PComplex8; lda: Integer; s: PSingle; u: PComplex8; ldu: Integer; vt: PComplex8; ldvt: Integer): Integer; cdecl; external name 'LAPACKE_cgesdd';
function lpk_cpotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PComplex8; lda: Integer): Integer; cdecl; external name 'LAPACKE_cpotrf';
function lpk_cpotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer): Integer; cdecl; external name 'LAPACKE_cpotrs';
function lpk_chesv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex8; lda: Integer; ipiv: PInteger; b: PComplex8; ldb: Integer): Integer; cdecl; external name 'LAPACKE_chesv';
function lpk_cgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PComplex8; b: PComplex8; ldb: Integer): Integer; cdecl; external name 'LAPACKE_cgtsv';
function lpk_cgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PComplex8; ldab: Integer; ipiv: PInteger; b: PComplex8; ldb: Integer): Integer; cdecl; external name 'LAPACKE_cgbsv';
function lpk_ctrtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer): Integer; cdecl; external name 'LAPACKE_ctrtrs';
function lpk_cgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer): Integer; cdecl; external name 'LAPACKE_cgels';
function lpk_cgelsd(layout: Integer; m, n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer; s: PSingle; rcond: Single; rank: PInteger): Integer; cdecl; external name 'LAPACKE_cgelsd';
function lpk_cgeqrf(layout: Integer; m, n: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl; external name 'LAPACKE_cgeqrf';
function lpk_cungqr(layout: Integer; m, n, k: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl; external name 'LAPACKE_cungqr';
function lpk_cgeqp3(layout: Integer; m, n: Integer; a: PComplex8; lda: Integer; jpvt: PInteger; tau: PComplex8): Integer; cdecl; external name 'LAPACKE_cgeqp3';
function lpk_cheevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex8; lda: Integer; w: PSingle): Integer; cdecl; external name 'LAPACKE_cheevd';
function lpk_cgeev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex8; lda: Integer; w: PComplex8; vl: PComplex8; ldvl: Integer; vr: PComplex8; ldvr: Integer): Integer; cdecl; external name 'LAPACKE_cgeev';
function lpk_chegvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer; w: PSingle): Integer; cdecl; external name 'LAPACKE_chegvd';
function lpk_cggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer; alpha, beta: PComplex8; vl: PComplex8; ldvl: Integer; vr: PComplex8; ldvr: Integer): Integer; cdecl; external name 'LAPACKE_cggev';
function lpk_cgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PComplex8; lda: Integer; sdim: PInteger; w: PComplex8; vs: PComplex8; ldvs: Integer): Integer; cdecl; external name 'LAPACKE_cgees';
function lpk_cgehrd(layout: Integer; n, ilo, ihi: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl; external name 'LAPACKE_cgehrd';
function lpk_cunghr(layout: Integer; n, ilo, ihi: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl; external name 'LAPACKE_cunghr';
function lpk_cgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PComplex8; lda: Integer; anorm: Single; rcond: PSingle): Integer; cdecl; external name 'LAPACKE_cgecon';
function lpk_clange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PComplex8; lda: Integer): Single; cdecl; external name 'LAPACKE_clange';
function lpk_cgetrf(layout: Integer; m, n: Integer; a: PComplex8; lda: Integer; ipiv: PInteger): Integer; cdecl; external name 'LAPACKE_cgetrf';
  {$ELSE}
var
  lpk_dgesdd : function(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PDouble; lda: Integer; s: PDouble; u: PDouble; ldu: Integer; vt: PDouble; ldvt: Integer): Integer; cdecl;
  lpk_dpotrf : function(layout: Integer; uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer): Integer; cdecl;
  lpk_dpotrs : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl;
  lpk_dsysv : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl;
  lpk_dgtsv : function(layout: Integer; n, nrhs: Integer; dl, d, du: PDouble; b: PDouble; ldb: Integer): Integer; cdecl;
  lpk_dgbsv : function(layout: Integer; n, kl, ku, nrhs: Integer; ab: PDouble; ldab: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl;
  lpk_dtrtrs : function(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl;
  lpk_dgels : function(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl;
  lpk_dgelsd : function(layout: Integer; m, n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; s: PDouble; rcond: Double; rank: PInteger): Integer; cdecl;
  lpk_dgeqrf : function(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
  lpk_dorgqr : function(layout: Integer; m, n, k: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
  lpk_dgeqp3 : function(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; jpvt: PInteger; tau: PDouble): Integer; cdecl;
  lpk_dsyevd : function(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; w: PDouble): Integer; cdecl;
  lpk_dsygvd : function(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; w: PDouble): Integer; cdecl;
  lpk_dggev : function(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; alphar, alphai, beta: PDouble; vl: PDouble; ldvl: Integer; vr: PDouble; ldvr: Integer): Integer; cdecl;
  lpk_dgees : function(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PDouble; lda: Integer; sdim: PInteger; wr, wi: PDouble; vs: PDouble; ldvs: Integer): Integer; cdecl;
  lpk_dgehrd : function(layout: Integer; n, ilo, ihi: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
  lpk_dorghr : function(layout: Integer; n, ilo, ihi: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
  lpk_dgecon : function(layout: Integer; norm: AnsiChar; n: Integer; a: PDouble; lda: Integer; anorm: Double; rcond: PDouble): Integer; cdecl;
  lpk_dlange : function(layout: Integer; norm: AnsiChar; m, n: Integer; a: PDouble; lda: Integer): Double; cdecl;
  lpk_dgetrf : function(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; ipiv: PInteger): Integer; cdecl;
  lpk_sgesdd : function(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PSingle; lda: Integer; s: PSingle; u: PSingle; ldu: Integer; vt: PSingle; ldvt: Integer): Integer; cdecl;
  lpk_spotrf : function(layout: Integer; uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer): Integer; cdecl;
  lpk_spotrs : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl;
  lpk_ssysv : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl;
  lpk_sgtsv : function(layout: Integer; n, nrhs: Integer; dl, d, du: PSingle; b: PSingle; ldb: Integer): Integer; cdecl;
  lpk_sgbsv : function(layout: Integer; n, kl, ku, nrhs: Integer; ab: PSingle; ldab: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl;
  lpk_strtrs : function(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl;
  lpk_sgels : function(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl;
  lpk_sgelsd : function(layout: Integer; m, n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; s: PSingle; rcond: Single; rank: PInteger): Integer; cdecl;
  lpk_sgeqrf : function(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
  lpk_sorgqr : function(layout: Integer; m, n, k: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
  lpk_sgeqp3 : function(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; jpvt: PInteger; tau: PSingle): Integer; cdecl;
  lpk_ssyevd : function(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer; w: PSingle): Integer; cdecl;
  lpk_ssygvd : function(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; w: PSingle): Integer; cdecl;
  lpk_sggev : function(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; alphar, alphai, beta: PSingle; vl: PSingle; ldvl: Integer; vr: PSingle; ldvr: Integer): Integer; cdecl;
  lpk_sgees : function(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PSingle; lda: Integer; sdim: PInteger; wr, wi: PSingle; vs: PSingle; ldvs: Integer): Integer; cdecl;
  lpk_sgehrd : function(layout: Integer; n, ilo, ihi: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
  lpk_sorghr : function(layout: Integer; n, ilo, ihi: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
  lpk_sgecon : function(layout: Integer; norm: AnsiChar; n: Integer; a: PSingle; lda: Integer; anorm: Single; rcond: PSingle): Integer; cdecl;
  lpk_slange : function(layout: Integer; norm: AnsiChar; m, n: Integer; a: PSingle; lda: Integer): Single; cdecl;
  lpk_sgetrf : function(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; ipiv: PInteger): Integer; cdecl;
  lpk_zgesdd : function(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PComplex16; lda: Integer; s: PDouble; u: PComplex16; ldu: Integer; vt: PComplex16; ldvt: Integer): Integer; cdecl;
  lpk_zpotrf : function(layout: Integer; uplo: AnsiChar; n: Integer; a: PComplex16; lda: Integer): Integer; cdecl;
  lpk_zpotrs : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer): Integer; cdecl;
  lpk_zhesv : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex16; lda: Integer; ipiv: PInteger; b: PComplex16; ldb: Integer): Integer; cdecl;
  lpk_zgtsv : function(layout: Integer; n, nrhs: Integer; dl, d, du: PComplex16; b: PComplex16; ldb: Integer): Integer; cdecl;
  lpk_zgbsv : function(layout: Integer; n, kl, ku, nrhs: Integer; ab: PComplex16; ldab: Integer; ipiv: PInteger; b: PComplex16; ldb: Integer): Integer; cdecl;
  lpk_ztrtrs : function(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer): Integer; cdecl;
  lpk_zgels : function(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer): Integer; cdecl;
  lpk_zgelsd : function(layout: Integer; m, n, nrhs: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer; s: PDouble; rcond: Double; rank: PInteger): Integer; cdecl;
  lpk_zgeqrf : function(layout: Integer; m, n: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl;
  lpk_zungqr : function(layout: Integer; m, n, k: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl;
  lpk_zgeqp3 : function(layout: Integer; m, n: Integer; a: PComplex16; lda: Integer; jpvt: PInteger; tau: PComplex16): Integer; cdecl;
  lpk_zheevd : function(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex16; lda: Integer; w: PDouble): Integer; cdecl;
  lpk_zgeev : function(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex16; lda: Integer; w: PComplex16; vl: PComplex16; ldvl: Integer; vr: PComplex16; ldvr: Integer): Integer; cdecl;
  lpk_zhegvd : function(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer; w: PDouble): Integer; cdecl;
  lpk_zggev : function(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex16; lda: Integer; b: PComplex16; ldb: Integer; alpha, beta: PComplex16; vl: PComplex16; ldvl: Integer; vr: PComplex16; ldvr: Integer): Integer; cdecl;
  lpk_zgees : function(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PComplex16; lda: Integer; sdim: PInteger; w: PComplex16; vs: PComplex16; ldvs: Integer): Integer; cdecl;
  lpk_zgehrd : function(layout: Integer; n, ilo, ihi: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl;
  lpk_zunghr : function(layout: Integer; n, ilo, ihi: Integer; a: PComplex16; lda: Integer; tau: PComplex16): Integer; cdecl;
  lpk_zgecon : function(layout: Integer; norm: AnsiChar; n: Integer; a: PComplex16; lda: Integer; anorm: Double; rcond: PDouble): Integer; cdecl;
  lpk_zlange : function(layout: Integer; norm: AnsiChar; m, n: Integer; a: PComplex16; lda: Integer): Double; cdecl;
  lpk_zgetrf : function(layout: Integer; m, n: Integer; a: PComplex16; lda: Integer; ipiv: PInteger): Integer; cdecl;
  lpk_cgesdd : function(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PComplex8; lda: Integer; s: PSingle; u: PComplex8; ldu: Integer; vt: PComplex8; ldvt: Integer): Integer; cdecl;
  lpk_cpotrf : function(layout: Integer; uplo: AnsiChar; n: Integer; a: PComplex8; lda: Integer): Integer; cdecl;
  lpk_cpotrs : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer): Integer; cdecl;
  lpk_chesv : function(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PComplex8; lda: Integer; ipiv: PInteger; b: PComplex8; ldb: Integer): Integer; cdecl;
  lpk_cgtsv : function(layout: Integer; n, nrhs: Integer; dl, d, du: PComplex8; b: PComplex8; ldb: Integer): Integer; cdecl;
  lpk_cgbsv : function(layout: Integer; n, kl, ku, nrhs: Integer; ab: PComplex8; ldab: Integer; ipiv: PInteger; b: PComplex8; ldb: Integer): Integer; cdecl;
  lpk_ctrtrs : function(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer): Integer; cdecl;
  lpk_cgels : function(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer): Integer; cdecl;
  lpk_cgelsd : function(layout: Integer; m, n, nrhs: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer; s: PSingle; rcond: Single; rank: PInteger): Integer; cdecl;
  lpk_cgeqrf : function(layout: Integer; m, n: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl;
  lpk_cungqr : function(layout: Integer; m, n, k: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl;
  lpk_cgeqp3 : function(layout: Integer; m, n: Integer; a: PComplex8; lda: Integer; jpvt: PInteger; tau: PComplex8): Integer; cdecl;
  lpk_cheevd : function(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex8; lda: Integer; w: PSingle): Integer; cdecl;
  lpk_cgeev : function(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex8; lda: Integer; w: PComplex8; vl: PComplex8; ldvl: Integer; vr: PComplex8; ldvr: Integer): Integer; cdecl;
  lpk_chegvd : function(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer; w: PSingle): Integer; cdecl;
  lpk_cggev : function(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PComplex8; lda: Integer; b: PComplex8; ldb: Integer; alpha, beta: PComplex8; vl: PComplex8; ldvl: Integer; vr: PComplex8; ldvr: Integer): Integer; cdecl;
  lpk_cgees : function(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PComplex8; lda: Integer; sdim: PInteger; w: PComplex8; vs: PComplex8; ldvs: Integer): Integer; cdecl;
  lpk_cgehrd : function(layout: Integer; n, ilo, ihi: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl;
  lpk_cunghr : function(layout: Integer; n, ilo, ihi: Integer; a: PComplex8; lda: Integer; tau: PComplex8): Integer; cdecl;
  lpk_cgecon : function(layout: Integer; norm: AnsiChar; n: Integer; a: PComplex8; lda: Integer; anorm: Single; rcond: PSingle): Integer; cdecl;
  lpk_clange : function(layout: Integer; norm: AnsiChar; m, n: Integer; a: PComplex8; lda: Integer): Single; cdecl;
  lpk_cgetrf : function(layout: Integer; m, n: Integer; a: PComplex8; lda: Integer; ipiv: PInteger): Integer; cdecl;

function LapProc(const FuncName: AnsiString): Pointer;
begin
  {$IF DEFINED(WINDOWS)}
  Result := MKLProc(FuncName);
  {$ELSEIF DEFINED(HAVE_ACCELERATE_LAPACK)}
  //a Mac: Accelerate's new LAPACK behind AccelLAPACKE.pas's row-major shims
  Result := AccelLapackeProc(FuncName);
  assert(Result <> nil, 'newVMlapack : no shim or Accelerate routine for "' + FuncName + '"');
  {$ELSE}
  Result := ArmPLProc(FuncName);
  {$ENDIF}
end;

procedure LoadLapackFunctions;
begin
  @lpk_dgesdd := LapProc('LAPACKE_dgesdd');
  @lpk_dpotrf := LapProc('LAPACKE_dpotrf');
  @lpk_dpotrs := LapProc('LAPACKE_dpotrs');
  @lpk_dsysv := LapProc('LAPACKE_dsysv');
  @lpk_dgtsv := LapProc('LAPACKE_dgtsv');
  @lpk_dgbsv := LapProc('LAPACKE_dgbsv');
  @lpk_dtrtrs := LapProc('LAPACKE_dtrtrs');
  @lpk_dgels := LapProc('LAPACKE_dgels');
  @lpk_dgelsd := LapProc('LAPACKE_dgelsd');
  @lpk_dgeqrf := LapProc('LAPACKE_dgeqrf');
  @lpk_dorgqr := LapProc('LAPACKE_dorgqr');
  @lpk_dgeqp3 := LapProc('LAPACKE_dgeqp3');
  @lpk_dsyevd := LapProc('LAPACKE_dsyevd');
  @lpk_dsygvd := LapProc('LAPACKE_dsygvd');
  @lpk_dggev := LapProc('LAPACKE_dggev');
  @lpk_dgees := LapProc('LAPACKE_dgees');
  @lpk_dgehrd := LapProc('LAPACKE_dgehrd');
  @lpk_dorghr := LapProc('LAPACKE_dorghr');
  @lpk_dgecon := LapProc('LAPACKE_dgecon');
  @lpk_dlange := LapProc('LAPACKE_dlange');
  @lpk_dgetrf := LapProc('LAPACKE_dgetrf');
  @lpk_sgesdd := LapProc('LAPACKE_sgesdd');
  @lpk_spotrf := LapProc('LAPACKE_spotrf');
  @lpk_spotrs := LapProc('LAPACKE_spotrs');
  @lpk_ssysv := LapProc('LAPACKE_ssysv');
  @lpk_sgtsv := LapProc('LAPACKE_sgtsv');
  @lpk_sgbsv := LapProc('LAPACKE_sgbsv');
  @lpk_strtrs := LapProc('LAPACKE_strtrs');
  @lpk_sgels := LapProc('LAPACKE_sgels');
  @lpk_sgelsd := LapProc('LAPACKE_sgelsd');
  @lpk_sgeqrf := LapProc('LAPACKE_sgeqrf');
  @lpk_sorgqr := LapProc('LAPACKE_sorgqr');
  @lpk_sgeqp3 := LapProc('LAPACKE_sgeqp3');
  @lpk_ssyevd := LapProc('LAPACKE_ssyevd');
  @lpk_ssygvd := LapProc('LAPACKE_ssygvd');
  @lpk_sggev := LapProc('LAPACKE_sggev');
  @lpk_sgees := LapProc('LAPACKE_sgees');
  @lpk_sgehrd := LapProc('LAPACKE_sgehrd');
  @lpk_sorghr := LapProc('LAPACKE_sorghr');
  @lpk_sgecon := LapProc('LAPACKE_sgecon');
  @lpk_slange := LapProc('LAPACKE_slange');
  @lpk_sgetrf := LapProc('LAPACKE_sgetrf');
  @lpk_zgesdd := LapProc('LAPACKE_zgesdd');
  @lpk_zpotrf := LapProc('LAPACKE_zpotrf');
  @lpk_zpotrs := LapProc('LAPACKE_zpotrs');
  @lpk_zhesv := LapProc('LAPACKE_zhesv');
  @lpk_zgtsv := LapProc('LAPACKE_zgtsv');
  @lpk_zgbsv := LapProc('LAPACKE_zgbsv');
  @lpk_ztrtrs := LapProc('LAPACKE_ztrtrs');
  @lpk_zgels := LapProc('LAPACKE_zgels');
  @lpk_zgelsd := LapProc('LAPACKE_zgelsd');
  @lpk_zgeqrf := LapProc('LAPACKE_zgeqrf');
  @lpk_zungqr := LapProc('LAPACKE_zungqr');
  @lpk_zgeqp3 := LapProc('LAPACKE_zgeqp3');
  @lpk_zheevd := LapProc('LAPACKE_zheevd');
  @lpk_zgeev := LapProc('LAPACKE_zgeev');
  @lpk_zhegvd := LapProc('LAPACKE_zhegvd');
  @lpk_zggev := LapProc('LAPACKE_zggev');
  @lpk_zgees := LapProc('LAPACKE_zgees');
  @lpk_zgehrd := LapProc('LAPACKE_zgehrd');
  @lpk_zunghr := LapProc('LAPACKE_zunghr');
  @lpk_zgecon := LapProc('LAPACKE_zgecon');
  @lpk_zlange := LapProc('LAPACKE_zlange');
  @lpk_zgetrf := LapProc('LAPACKE_zgetrf');
  @lpk_cgesdd := LapProc('LAPACKE_cgesdd');
  @lpk_cpotrf := LapProc('LAPACKE_cpotrf');
  @lpk_cpotrs := LapProc('LAPACKE_cpotrs');
  @lpk_chesv := LapProc('LAPACKE_chesv');
  @lpk_cgtsv := LapProc('LAPACKE_cgtsv');
  @lpk_cgbsv := LapProc('LAPACKE_cgbsv');
  @lpk_ctrtrs := LapProc('LAPACKE_ctrtrs');
  @lpk_cgels := LapProc('LAPACKE_cgels');
  @lpk_cgelsd := LapProc('LAPACKE_cgelsd');
  @lpk_cgeqrf := LapProc('LAPACKE_cgeqrf');
  @lpk_cungqr := LapProc('LAPACKE_cungqr');
  @lpk_cgeqp3 := LapProc('LAPACKE_cgeqp3');
  @lpk_cheevd := LapProc('LAPACKE_cheevd');
  @lpk_cgeev := LapProc('LAPACKE_cgeev');
  @lpk_chegvd := LapProc('LAPACKE_chegvd');
  @lpk_cggev := LapProc('LAPACKE_cggev');
  @lpk_cgees := LapProc('LAPACKE_cgees');
  @lpk_cgehrd := LapProc('LAPACKE_cgehrd');
  @lpk_cunghr := LapProc('LAPACKE_cunghr');
  @lpk_cgecon := LapProc('LAPACKE_cgecon');
  @lpk_clange := LapProc('LAPACKE_clange');
  @lpk_cgetrf := LapProc('LAPACKE_cgetrf');
end;
  {$ENDIF}
{$ELSE}
{ ---------------------------------------------------------------------------
  Plain-Pascal core, for a build without LAPACKE. One implementation, in
  double-precision complex arithmetic on a private row-major matrix (TZM);
  every public routine converts its arguments to that, runs the routine
  below, and converts the result back. Complex arithmetic on real data
  stays real, so the two real types get real answers from the same code,
  and the two single-precision types get theirs rounded from double. Slower
  than a routine per type, and simple enough to check.
  --------------------------------------------------------------------------- }
type
  TZM = record
    r, c : Integer;
    a : array of TComplex16;   //element (i,j) is a[i*c + j]
  end;
  TIntArr = array of Integer;
  TZArr = array of TComplex16;
  TDblArr = array of Double;

const
  cEps = 2.220446049250313e-16;

function zc(re, im: Double): TComplex16; inline;
begin
  Result.re := re; Result.im := im;
end;

function zadd(const x, y: TComplex16): TComplex16; inline;
begin
  Result.re := x.re + y.re; Result.im := x.im + y.im;
end;

function zsub(const x, y: TComplex16): TComplex16; inline;
begin
  Result.re := x.re - y.re; Result.im := x.im - y.im;
end;

function zmul(const x, y: TComplex16): TComplex16; inline;
begin
  Result.re := x.re*y.re - x.im*y.im;
  Result.im := x.re*y.im + x.im*y.re;
end;

{ conj(x)*y }
function zcmul(const x, y: TComplex16): TComplex16; inline;
begin
  Result.re := x.re*y.re + x.im*y.im;
  Result.im := x.re*y.im - x.im*y.re;
end;

function zscale(const x: TComplex16; k: Double): TComplex16; inline;
begin
  Result.re := x.re*k; Result.im := x.im*k;
end;

function zconj(const x: TComplex16): TComplex16; inline;
begin
  Result.re := x.re; Result.im := -x.im;
end;

function zneg(const x: TComplex16): TComplex16; inline;
begin
  Result.re := -x.re; Result.im := -x.im;
end;

function zabs(const x: TComplex16): Double; inline;
begin
  Result := Math.Hypot(x.re, x.im);
end;

function zabs2(const x: TComplex16): Double; inline;
begin
  Result := x.re*x.re + x.im*x.im;
end;

function ziszero(const x: TComplex16): Boolean; inline;
begin
  Result := (x.re = 0) and (x.im = 0);
end;

{ x/y, scaled to avoid overflow in |y|^2 (Smith) }
function zdiv(const x, y: TComplex16): TComplex16;
var
  t, d: Double;
begin
  if System.Abs(y.re) >= System.Abs(y.im) then begin
    t := y.im/y.re;
    d := y.re + y.im*t;
    Result.re := (x.re + x.im*t)/d;
    Result.im := (x.im - x.re*t)/d;
  end
  else begin
    t := y.re/y.im;
    d := y.re*t + y.im;
    Result.re := (x.re*t + x.im)/d;
    Result.im := (x.im*t - x.re)/d;
  end;
end;

function zsqrt(const x: TComplex16): TComplex16;
var
  m, t: Double;
begin
  if ziszero(x) then Exit(zc(0, 0));
  m := zabs(x);
  if x.re >= 0 then begin
    t := System.Sqrt((m + x.re)/2);
    Result := zc(t, x.im/(2*t));
  end
  else begin
    t := System.Sqrt((m - x.re)/2);
    if x.im >= 0 then Result := zc(x.im/(2*t), t)
    else Result := zc(-x.im/(2*t), -t);
  end;
end;

function ZMNew(r, c: Integer): TZM;
begin
  Result.r := r; Result.c := c;
  Result.a := nil;
  SetLength(Result.a, r*c);   //zero-filled
end;

function ZMCopy(const M: TZM): TZM;
begin
  Result.r := M.r; Result.c := M.c;
  Result.a := Copy(M.a, 0, Length(M.a));
end;

function ZMIdentity(n: Integer): TZM;
var
  i: Integer;
begin
  Result := ZMNew(n, n);
  for i := 0 to n-1 do Result.a[i*n + i].re := 1;
end;

{ conjugate transpose }
function ZMHerm(const M: TZM): TZM;
var
  i, j: Integer;
begin
  Result := ZMNew(M.c, M.r);
  for i := 0 to M.r-1 do
    for j := 0 to M.c-1 do
      Result.a[j*M.r + i] := zconj(M.a[i*M.c + j]);
end;

function ZMMul(const A, B: TZM): TZM;
var
  i, j, k: Integer;
  s, x: TComplex16;
begin
  Result := ZMNew(A.r, B.c);
  for i := 0 to A.r-1 do
    for k := 0 to A.c-1 do begin
      x := A.a[i*A.c + k];
      if ziszero(x) then Continue;
      for j := 0 to B.c-1 do begin
        s := zmul(x, B.a[k*B.c + j]);
        Result.a[i*B.c + j] := zadd(Result.a[i*B.c + j], s);
      end;
    end;
end;

function ZMNormFro(const M: TZM): Double;
var
  i: Integer;
begin
  Result := 0;
  for i := 0 to High(M.a) do Result := Result + zabs2(M.a[i]);
  Result := System.Sqrt(Result);
end;

{ largest column sum of moduli }
function ZMNorm1(const M: TZM): Double;
var
  i, j: Integer;
  s: Double;
begin
  Result := 0;
  for j := 0 to M.c-1 do begin
    s := 0;
    for i := 0 to M.r-1 do s := s + zabs(M.a[i*M.c + j]);
    if s > Result then Result := s;
  end;
end;

{ LU with partial pivoting, in place: unit lower L below the diagonal, U on
  and above it. piv[k] is the row swapped with row k (0-based). Returns 0,
  or k+1 for the first exactly-zero pivot (the factorisation still
  completes, as LAPACK's does). }
function ppLU(var M: TZM; out piv: TIntArr): Integer;
var
  n, i, j, k, p: Integer;
  big, v: Double;
  t, f: TComplex16;
begin
  n := M.r;
  Result := 0;
  SetLength(piv, n);
  for k := 0 to n-1 do begin
    p := k; big := zabs(M.a[k*n + k]);
    for i := k+1 to n-1 do begin
      v := zabs(M.a[i*n + k]);
      if v > big then begin big := v; p := i; end;
    end;
    piv[k] := p;
    if big = 0 then begin
      if Result = 0 then Result := k+1;
      Continue;
    end;
    if p <> k then
      for j := 0 to n-1 do begin
        t := M.a[k*n + j]; M.a[k*n + j] := M.a[p*n + j]; M.a[p*n + j] := t;
      end;
    for i := k+1 to n-1 do begin
      f := zdiv(M.a[i*n + k], M.a[k*n + k]);
      M.a[i*n + k] := f;
      if not ziszero(f) then
        for j := k+1 to n-1 do
          M.a[i*n + j] := zsub(M.a[i*n + j], zmul(f, M.a[k*n + j]));
    end;
  end;
end;

{ Solves A X = B in place in B, from ppLU's factors. }
procedure ppLUSolve(const LU: TZM; const piv: TIntArr; var B: TZM);
var
  n, nr, i, j, k: Integer;
  t, s: TComplex16;
begin
  n := LU.r; nr := B.c;
  for k := 0 to n-1 do
    if piv[k] <> k then
      for j := 0 to nr-1 do begin
        t := B.a[k*nr + j]; B.a[k*nr + j] := B.a[piv[k]*nr + j]; B.a[piv[k]*nr + j] := t;
      end;
  for j := 0 to nr-1 do begin
    for i := 1 to n-1 do begin
      s := B.a[i*nr + j];
      for k := 0 to i-1 do s := zsub(s, zmul(LU.a[i*n + k], B.a[k*nr + j]));
      B.a[i*nr + j] := s;
    end;
    for i := n-1 downto 0 do begin
      s := B.a[i*nr + j];
      for k := i+1 to n-1 do s := zsub(s, zmul(LU.a[i*n + k], B.a[k*nr + j]));
      B.a[i*nr + j] := zdiv(s, LU.a[i*n + i]);
    end;
  end;
end;

{ General solve A X = B; X returned in B. A is left untouched. }
function ppSolve(const A: TZM; var B: TZM): Integer;
var
  LU: TZM;
  piv: TIntArr;
begin
  LU := ZMCopy(A);
  Result := ppLU(LU, piv);
  if Result = 0 then ppLUSolve(LU, piv, B);
end;

{ Cholesky factor of a Hermitian positive-definite matrix, A = L L^H, from
  A's lower triangle. Returns 0, or j+1 if the leading minor of order j+1
  is not positive definite. }
function ppCholesky(const A: TZM; out L: TZM): Integer;
var
  n, i, j, k: Integer;
  d, rd: Double;
  s: TComplex16;
begin
  n := A.r;
  L := ZMNew(n, n);
  for j := 0 to n-1 do begin
    d := A.a[j*n + j].re;
    for k := 0 to j-1 do d := d - zabs2(L.a[j*n + k]);
    if not (d > 0) then Exit(j+1);
    rd := System.Sqrt(d);
    L.a[j*n + j] := zc(rd, 0);
    for i := j+1 to n-1 do begin
      s := A.a[i*n + j];
      for k := 0 to j-1 do s := zsub(s, zmul(L.a[i*n + k], zconj(L.a[j*n + k])));
      L.a[i*n + j] := zscale(s, 1/rd);
    end;
  end;
  Result := 0;
end;

{ Solves T X = B in place in B, T triangular. Only the stated triangle of T
  is read. Returns 0, or i+1 for a zero on the diagonal. }
function ppTriSolve(const T: TZM; Upper, UnitDiag: Boolean; var B: TZM): Integer;
var
  n, nr, i, j, k: Integer;
  s: TComplex16;
begin
  n := T.r; nr := B.c;
  if not UnitDiag then
    for i := 0 to n-1 do
      if ziszero(T.a[i*n + i]) then Exit(i+1);
  for j := 0 to nr-1 do
    if Upper then
      for i := n-1 downto 0 do begin
        s := B.a[i*nr + j];
        for k := i+1 to n-1 do s := zsub(s, zmul(T.a[i*n + k], B.a[k*nr + j]));
        if UnitDiag then B.a[i*nr + j] := s else B.a[i*nr + j] := zdiv(s, T.a[i*n + i]);
      end
    else
      for i := 0 to n-1 do begin
        s := B.a[i*nr + j];
        for k := 0 to i-1 do s := zsub(s, zmul(T.a[i*n + k], B.a[k*nr + j]));
        if UnitDiag then B.a[i*nr + j] := s else B.a[i*nr + j] := zdiv(s, T.a[i*n + i]);
      end;
  Result := 0;
end;

{ Tridiagonal solve by elimination with partial pivoting (LAPACK's ?gtsv
  scheme). dl and du have n-1 elements, d has n; all three are destroyed.
  Returns 0, or i+1 for a zero pivot. }
function ppTridiagSolve(var dl, d, du: array of TComplex16; var B: TZM): Integer;
var
  n, nr, i, j: Integer;
  mult, temp: TComplex16;
begin
  n := Length(d); nr := B.c;
  for i := 0 to n-2 do begin
    if zabs(d[i]) >= zabs(dl[i]) then begin
      if ziszero(d[i]) then Exit(i+1);
      mult := zdiv(dl[i], d[i]);
      d[i+1] := zsub(d[i+1], zmul(mult, du[i]));
      for j := 0 to nr-1 do
        B.a[(i+1)*nr + j] := zsub(B.a[(i+1)*nr + j], zmul(mult, B.a[i*nr + j]));
      if i < n-2 then dl[i] := zc(0, 0);
    end
    else begin
      //swap rows i and i+1; dl[i] then holds the second superdiagonal
      mult := zdiv(d[i], dl[i]);
      d[i] := dl[i];
      temp := d[i+1];
      d[i+1] := zsub(du[i], zmul(mult, temp));
      if i < n-2 then begin
        dl[i] := du[i+1];
        du[i+1] := zneg(zmul(mult, dl[i]));
      end;
      du[i] := temp;
      for j := 0 to nr-1 do begin
        temp := B.a[i*nr + j];
        B.a[i*nr + j] := B.a[(i+1)*nr + j];
        B.a[(i+1)*nr + j] := zsub(temp, zmul(mult, B.a[(i+1)*nr + j]));
      end;
    end;
  end;
  if ziszero(d[n-1]) then Exit(n);
  for j := 0 to nr-1 do begin
    B.a[(n-1)*nr + j] := zdiv(B.a[(n-1)*nr + j], d[n-1]);
    if n > 1 then
      B.a[(n-2)*nr + j] := zdiv(zsub(B.a[(n-2)*nr + j], zmul(du[n-2], B.a[(n-1)*nr + j])), d[n-2]);
    for i := n-3 downto 0 do
      B.a[i*nr + j] := zdiv(zsub(zsub(B.a[i*nr + j], zmul(du[i], B.a[(i+1)*nr + j])),
                                 zmul(dl[i], B.a[(i+2)*nr + j])), d[i]);
  end;
  Result := 0;
end;

{ Band solve on dense storage: elimination with partial pivoting that only
  visits the band (kl sub-, ku super-diagonals; pivoting widens the upper
  band to kl+ku). A is destroyed. Returns 0, or k+1 for a zero pivot. }
function ppBandSolve(var A: TZM; kl, ku: Integer; var B: TZM): Integer;
var
  n, nr, i, j, k, p, ilast, jlast: Integer;
  big, v: Double;
  t, f, s: TComplex16;
begin
  n := A.r; nr := B.c;
  //the caller's matrix may hold anything outside the band, and the row
  //exchanges below would bring it in
  for i := 0 to n-1 do
    for j := 0 to n-1 do
      if (i - j > kl) or (j - i > ku) then A.a[i*n + j] := zc(0, 0);
  for k := 0 to n-1 do begin
    ilast := Math.Min(n-1, k + kl);
    jlast := Math.Min(n-1, k + kl + ku);
    p := k; big := zabs(A.a[k*n + k]);
    for i := k+1 to ilast do begin
      v := zabs(A.a[i*n + k]);
      if v > big then begin big := v; p := i; end;
    end;
    if big = 0 then Exit(k+1);
    if p <> k then begin
      for j := k to jlast do begin
        t := A.a[k*n + j]; A.a[k*n + j] := A.a[p*n + j]; A.a[p*n + j] := t;
      end;
      for j := 0 to nr-1 do begin
        t := B.a[k*nr + j]; B.a[k*nr + j] := B.a[p*nr + j]; B.a[p*nr + j] := t;
      end;
    end;
    for i := k+1 to ilast do begin
      f := zdiv(A.a[i*n + k], A.a[k*n + k]);
      if ziszero(f) then Continue;
      for j := k+1 to jlast do
        A.a[i*n + j] := zsub(A.a[i*n + j], zmul(f, A.a[k*n + j]));
      for j := 0 to nr-1 do
        B.a[i*nr + j] := zsub(B.a[i*nr + j], zmul(f, B.a[k*nr + j]));
    end;
  end;
  for j := 0 to nr-1 do
    for i := n-1 downto 0 do begin
      s := B.a[i*nr + j];
      for k := i+1 to Math.Min(n-1, i + kl + ku) do
        s := zsub(s, zmul(A.a[i*n + k], B.a[k*nr + j]));
      B.a[i*nr + j] := zdiv(s, A.a[i*n + i]);
    end;
  Result := 0;
end;

{ Householder reflector for the vector x (length len, stride 1 in a work
  array): on return v holds the reflector vector, beta its scale, and
  alpha the value the first element is mapped to, so that
  (I - beta v v^H) x = (alpha, 0, ..., 0). beta = 0 if x is already zero. }
procedure ppHouse(const x: array of TComplex16; len: Integer; var v: array of TComplex16;
  out beta: Double; out alpha: TComplex16);
var
  i: Integer;
  nx, ax, vn: Double;
begin
  nx := 0;
  for i := 0 to len-1 do nx := nx + zabs2(x[i]);
  nx := System.Sqrt(nx);
  for i := 0 to len-1 do v[i] := x[i];
  if nx = 0 then begin
    beta := 0; alpha := zc(0, 0);
    Exit;
  end;
  ax := zabs(x[0]);
  if ax = 0 then alpha := zc(-nx, 0)
  else alpha := zscale(x[0], -nx/ax);       //-exp(i arg x0) |x|: no cancellation in v[0]
  v[0] := zsub(x[0], alpha);
  vn := 0;
  for i := 0 to len-1 do vn := vn + zabs2(v[i]);
  beta := 2/vn;
end;

{ Thin QR by Householder reflections: A (m x n) = Q R, Q m x k with
  orthonormal columns, R k x n upper trapezoidal, k = min(m,n). With
  Pivot, columns are exchanged so each step takes the remaining column of
  largest norm, and perm[j] is the original index of column j of A*P. }
procedure ppQR(const A: TZM; Pivot: Boolean; out Q, R: TZM; out perm: TIntArr);
var
  m, n, k, i, j, col, pj, len: Integer;
  W, VV: TZM;
  betas: TDblArr;
  x, v: array of TComplex16;
  alpha, s, t: TComplex16;
  beta, best, nrm: Double;
begin
  m := A.r; n := A.c; k := Math.Min(m, n);
  W := ZMCopy(A);
  VV := ZMNew(m, k);
  SetLength(betas, k);
  SetLength(perm, n);
  for j := 0 to n-1 do perm[j] := j;
  SetLength(x, m); SetLength(v, m);
  for j := 0 to k-1 do begin
    if Pivot then begin
      pj := j; best := -1;
      for col := j to n-1 do begin
        nrm := 0;
        for i := j to m-1 do nrm := nrm + zabs2(W.a[i*n + col]);
        if nrm > best then begin best := nrm; pj := col; end;
      end;
      if pj <> j then begin
        for i := 0 to m-1 do begin
          t := W.a[i*n + j]; W.a[i*n + j] := W.a[i*n + pj]; W.a[i*n + pj] := t;
        end;
        i := perm[j]; perm[j] := perm[pj]; perm[pj] := i;
      end;
    end;
    len := m - j;
    for i := 0 to len-1 do x[i] := W.a[(j+i)*n + j];
    ppHouse(x, len, v, beta, alpha);
    betas[j] := beta;
    for i := 0 to len-1 do VV.a[(j+i)*k + j] := v[i];
    if beta <> 0 then begin
      for col := j+1 to n-1 do begin
        s := zc(0, 0);
        for i := 0 to len-1 do s := zadd(s, zcmul(v[i], W.a[(j+i)*n + col]));
        s := zscale(s, beta);
        for i := 0 to len-1 do
          W.a[(j+i)*n + col] := zsub(W.a[(j+i)*n + col], zmul(s, v[i]));
      end;
      W.a[j*n + j] := alpha;
      for i := 1 to len-1 do W.a[(j+i)*n + j] := zc(0, 0);
    end;
  end;
  R := ZMNew(k, n);
  for i := 0 to k-1 do
    for j := i to n-1 do R.a[i*n + j] := W.a[i*n + j];
  //Q = H0 H1 ... H(k-1) applied to the first k columns of the identity
  Q := ZMNew(m, k);
  for i := 0 to k-1 do Q.a[i*k + i].re := 1;
  for j := k-1 downto 0 do begin
    if betas[j] = 0 then Continue;
    len := m - j;
    for col := 0 to k-1 do begin
      s := zc(0, 0);
      for i := 0 to len-1 do s := zadd(s, zcmul(VV.a[(j+i)*k + j], Q.a[(j+i)*k + col]));
      s := zscale(s, betas[j]);
      for i := 0 to len-1 do
        Q.a[(j+i)*k + col] := zsub(Q.a[(j+i)*k + col], zmul(s, VV.a[(j+i)*k + j]));
    end;
  end;
end;

{ Least squares for a full-rank A. m >= n: minimises |A X - B| through
  A = Q R. m < n: the minimum-norm solution through A^H = Q R. Returns 0,
  or i+1 if R has a zero on its diagonal (A is rank deficient). }
function ppLeastSquares(const A, B: TZM; out X: TZM): Integer;
var
  m, n: Integer;
  Q, R, Y: TZM;
  perm: TIntArr;
  i, j: Integer;
begin
  m := A.r; n := A.c;
  if m >= n then begin
    ppQR(A, False, Q, R, perm);
    Y := ZMMul(ZMHerm(Q), B);            //n x nrhs
    Result := ppTriSolve(R, True, False, Y);
    X := Y;
  end
  else begin
    ppQR(ZMHerm(A), False, Q, R, perm);  //Q n x m, R m x m
    Y := ZMCopy(B);
    Result := ppTriSolve(ZMHerm(R), False, False, Y);
    X := ZMMul(Q, Y);
  end;
  if Result <> 0 then begin
    X := ZMNew(n, B.c);
    for i := 0 to n-1 do
      for j := 0 to B.c-1 do X.a[i*B.c + j] := zc(0, 0);
  end;
end;

{ Fills columns First..Q.c-1 of Q with unit vectors orthogonal to columns
  0..First-1 (assumed orthonormal) and to each other: each is the
  coordinate vector with the largest part outside the span so far,
  orthogonalised twice by modified Gram-Schmidt. }
procedure ppCompleteBasis(var Q: TZM; First: Integer);
var
  m, nc, t, i, j, best, pass: Integer;
  res, bestres, nrm: Double;
  v: array of TComplex16;
  s: TComplex16;
begin
  m := Q.r; nc := Q.c;
  SetLength(v, m);
  for t := First to nc-1 do begin
    best := 0; bestres := -1;
    for i := 0 to m-1 do begin
      res := 1;
      for j := 0 to t-1 do res := res - zabs2(Q.a[i*nc + j]);
      if res > bestres then begin bestres := res; best := i; end;
    end;
    for i := 0 to m-1 do v[i] := zc(0, 0);
    v[best].re := 1;
    for pass := 1 to 2 do
      for j := 0 to t-1 do begin
        s := zc(0, 0);
        for i := 0 to m-1 do s := zadd(s, zcmul(Q.a[i*nc + j], v[i]));
        for i := 0 to m-1 do v[i] := zsub(v[i], zmul(s, Q.a[i*nc + j]));
      end;
    nrm := 0;
    for i := 0 to m-1 do nrm := nrm + zabs2(v[i]);
    nrm := System.Sqrt(nrm);
    for i := 0 to m-1 do Q.a[i*nc + t] := zscale(v[i], 1/nrm);
  end;
end;

{ Singular value decomposition by one-sided (Hestenes) Jacobi rotations,
  for m >= n: A = U diag(S) VH, S descending. Thin: U is m x n. Full: U is
  m x m. VH is n x n. Returns 0, or 1 if the sweeps did not converge. }
function ppSVDTall(const A: TZM; Full: Boolean; out U: TZM; out S: TDblArr; out VH: TZM): Integer;
const
  MaxSweeps = 80;
var
  m, n, p, q, i, j, sweep, rot, nu, ngood: Integer;
  W, V: TZM;
  alpha, beta, g, zeta, t, cs, sn: Double;
  gam, ph, x, y: TComplex16;
  sig: TDblArr;
  ord: TIntArr;
begin
  m := A.r; n := A.c;
  W := ZMCopy(A);
  V := ZMIdentity(n);
  Result := 1;
  for sweep := 1 to MaxSweeps do begin
    rot := 0;
    for p := 0 to n-2 do
      for q := p+1 to n-1 do begin
        alpha := 0; beta := 0; gam := zc(0, 0);
        for i := 0 to m-1 do begin
          x := W.a[i*n + p]; y := W.a[i*n + q];
          alpha := alpha + zabs2(x);
          beta := beta + zabs2(y);
          gam := zadd(gam, zcmul(x, y));
        end;
        g := zabs(gam);
        if (g = 0) or (g <= cEps*System.Sqrt(alpha*beta)) then Continue;
        Inc(rot);
        ph := zscale(gam, 1/g);                 //exp(i phi)
        zeta := (beta - alpha)/(2*g);
        if zeta >= 0 then t := 1/(zeta + System.Sqrt(1 + zeta*zeta))
        else t := -1/(-zeta + System.Sqrt(1 + zeta*zeta));
        cs := 1/System.Sqrt(1 + t*t);
        sn := cs*t;
        //col p := cs*col p - sn*conj(ph)*col q ;  col q := sn*ph*col p + cs*col q
        for i := 0 to m-1 do begin
          x := W.a[i*n + p]; y := W.a[i*n + q];
          W.a[i*n + p] := zsub(zscale(x, cs), zscale(zcmul(ph, y), sn));
          W.a[i*n + q] := zadd(zscale(zmul(ph, x), sn), zscale(y, cs));
        end;
        for i := 0 to n-1 do begin
          x := V.a[i*n + p]; y := V.a[i*n + q];
          V.a[i*n + p] := zsub(zscale(x, cs), zscale(zcmul(ph, y), sn));
          V.a[i*n + q] := zadd(zscale(zmul(ph, x), sn), zscale(y, cs));
        end;
      end;
    if rot = 0 then begin Result := 0; Break; end;
  end;
  //singular values are the column norms; sort them descending
  SetLength(sig, n); SetLength(ord, n);
  for j := 0 to n-1 do begin
    sig[j] := 0;
    for i := 0 to m-1 do sig[j] := sig[j] + zabs2(W.a[i*n + j]);
    sig[j] := System.Sqrt(sig[j]);
    ord[j] := j;
  end;
  for i := 1 to n-1 do begin
    j := i; p := ord[i];
    while (j > 0) and (sig[ord[j-1]] < sig[p]) do begin ord[j] := ord[j-1]; Dec(j); end;
    ord[j] := p;
  end;
  if Full then nu := m else nu := n;
  U := ZMNew(m, nu);
  VH := ZMNew(n, n);
  SetLength(S, n);
  ngood := 0;
  for j := 0 to n-1 do begin
    p := ord[j];
    S[j] := sig[p];
    if sig[p] > 0 then begin
      for i := 0 to m-1 do U.a[i*nu + j] := zscale(W.a[i*n + p], 1/sig[p]);
      ngood := j + 1;
    end;
    for i := 0 to n-1 do VH.a[j*n + i] := zconj(V.a[i*n + p]);
  end;
  //columns for zero singular values, and the extra m-n columns when Full
  if ngood < nu then ppCompleteBasis(U, ngood);
end;

function ppSVD(const A: TZM; Full: Boolean; out U: TZM; out S: TDblArr; out VH: TZM): Integer;
var
  U2, VH2: TZM;
begin
  if A.r >= A.c then
    Result := ppSVDTall(A, Full, U, S, VH)
  else begin
    //A^H = U2 S VH2  =>  A = VH2^H S U2^H
    Result := ppSVDTall(ZMHerm(A), Full, U2, S, VH2);
    U := ZMHerm(VH2);
    VH := ZMHerm(U2);
  end;
end;

{ Eigenvalues (ascending) and orthonormal eigenvectors (columns of V) of a
  Hermitian matrix, by cyclic two-sided Jacobi rotations. Only A's lower
  triangle is read. Returns 0, or 1 if the sweeps did not converge. }
function ppEigHerm(const A: TZM; out W: TDblArr; out V: TZM): Integer;
const
  MaxSweeps = 100;
var
  n, p, q, i, j, k, sweep, rot: Integer;
  H, VV: TZM;
  g, zeta, t, cs, sn, fro, app, aqq: Double;
  ph, x, y: TComplex16;
  ord: TIntArr;
begin
  n := A.r;
  H := ZMNew(n, n);
  for i := 0 to n-1 do begin
    H.a[i*n + i] := zc(A.a[i*n + i].re, 0);
    for j := 0 to i-1 do begin
      H.a[i*n + j] := A.a[i*n + j];
      H.a[j*n + i] := zconj(A.a[i*n + j]);
    end;
  end;
  VV := ZMIdentity(n);
  fro := ZMNormFro(H);
  Result := 1;
  for sweep := 1 to MaxSweeps do begin
    rot := 0;
    for p := 0 to n-2 do
      for q := p+1 to n-1 do begin
        g := zabs(H.a[p*n + q]);
        app := H.a[p*n + p].re; aqq := H.a[q*n + q].re;
        if (g = 0) or (g <= cEps*System.Sqrt(System.Abs(app*aqq))) or (g <= 1e-18*fro) then begin
          if g <> 0 then begin
            H.a[p*n + q] := zc(0, 0); H.a[q*n + p] := zc(0, 0);
          end;
          Continue;
        end;
        Inc(rot);
        ph := zscale(H.a[p*n + q], 1/g);
        zeta := (aqq - app)/(2*g);
        if zeta >= 0 then t := 1/(zeta + System.Sqrt(1 + zeta*zeta))
        else t := -1/(-zeta + System.Sqrt(1 + zeta*zeta));
        cs := 1/System.Sqrt(1 + t*t);
        sn := cs*t;
        //H := H J, the same column rotation ppSVDTall uses
        for k := 0 to n-1 do begin
          x := H.a[k*n + p]; y := H.a[k*n + q];
          H.a[k*n + p] := zsub(zscale(x, cs), zscale(zcmul(ph, y), sn));
          H.a[k*n + q] := zadd(zscale(zmul(ph, x), sn), zscale(y, cs));
        end;
        //H := J^H H:  row p := cs*row p - sn*ph*row q ;  row q := sn*conj(ph)*row p + cs*row q
        for k := 0 to n-1 do begin
          x := H.a[p*n + k]; y := H.a[q*n + k];
          H.a[p*n + k] := zsub(zscale(x, cs), zscale(zmul(ph, y), sn));
          H.a[q*n + k] := zadd(zscale(zcmul(ph, x), sn), zscale(y, cs));
        end;
        H.a[p*n + q] := zc(0, 0); H.a[q*n + p] := zc(0, 0);
        H.a[p*n + p].im := 0; H.a[q*n + q].im := 0;
        for k := 0 to n-1 do begin
          x := VV.a[k*n + p]; y := VV.a[k*n + q];
          VV.a[k*n + p] := zsub(zscale(x, cs), zscale(zcmul(ph, y), sn));
          VV.a[k*n + q] := zadd(zscale(zmul(ph, x), sn), zscale(y, cs));
        end;
      end;
    if rot = 0 then begin Result := 0; Break; end;
  end;
  SetLength(ord, n);
  for i := 0 to n-1 do ord[i] := i;
  for i := 1 to n-1 do begin
    j := i; p := ord[i];
    while (j > 0) and (H.a[ord[j-1]*n + ord[j-1]].re > H.a[p*n + p].re) do begin
      ord[j] := ord[j-1]; Dec(j);
    end;
    ord[j] := p;
  end;
  SetLength(W, n);
  V := ZMNew(n, n);
  for j := 0 to n-1 do begin
    p := ord[j];
    W[j] := H.a[p*n + p].re;
    for i := 0 to n-1 do V.a[i*n + j] := VV.a[i*n + p];
  end;
end;

{ Generalised Hermitian-definite problem A x = lambda B x, B positive
  definite: with B = L L^H it becomes the standard problem for
  inv(L) A inv(L)^H, and V = inv(L)^H Y, so that V^H B V = I. Returns 0;
  n+j if B's leading minor of order j is not positive definite (LAPACK's
  convention); or 1 if the eigen-iteration did not converge. }
function ppEigHermGen(const A, B: TZM; out W: TDblArr; out V: TZM): Integer;
var
  n, i, j: Integer;
  L, LH, AF, C, Y: TZM;
begin
  n := A.r;
  Result := ppCholesky(B, L);
  if Result <> 0 then begin
    Result := n + Result;
    SetLength(W, n); V := ZMNew(n, n);
    Exit;
  end;
  AF := ZMNew(n, n);                    //A in full, from its lower triangle
  for i := 0 to n-1 do begin
    AF.a[i*n + i] := zc(A.a[i*n + i].re, 0);
    for j := 0 to i-1 do begin
      AF.a[i*n + j] := A.a[i*n + j];
      AF.a[j*n + i] := zconj(A.a[i*n + j]);
    end;
  end;
  ppTriSolve(L, False, False, AF);      //inv(L) A
  C := ZMHerm(AF);                      //A inv(L)^H   (A Hermitian)
  ppTriSolve(L, False, False, C);       //inv(L) A inv(L)^H, as its conjugate transpose - itself
  Result := ppEigHerm(C, W, Y);
  LH := ZMHerm(L);
  ppTriSolve(LH, True, False, Y);
  V := Y;
end;

{ Reduction to upper Hessenberg form by Householder reflections:
  A = Q H Q^H, Q unitary. }
procedure ppHessenberg(const A: TZM; out H, Q: TZM);
var
  n, k, i, j, len: Integer;
  x, v: array of TComplex16;
  alpha, s: TComplex16;
  beta: Double;
begin
  n := A.r;
  H := ZMCopy(A);
  Q := ZMIdentity(n);
  SetLength(x, n); SetLength(v, n);
  for k := 0 to n-3 do begin
    len := n - k - 1;
    for i := 0 to len-1 do x[i] := H.a[(k+1+i)*n + k];
    ppHouse(x, len, v, beta, alpha);
    if beta = 0 then Continue;
    //H := P H, rows k+1..n-1
    for j := k to n-1 do begin
      s := zc(0, 0);
      for i := 0 to len-1 do s := zadd(s, zcmul(v[i], H.a[(k+1+i)*n + j]));
      s := zscale(s, beta);
      for i := 0 to len-1 do
        H.a[(k+1+i)*n + j] := zsub(H.a[(k+1+i)*n + j], zmul(s, v[i]));
    end;
    //H := H P and Q := Q P, columns k+1..n-1
    for i := 0 to n-1 do begin
      s := zc(0, 0);
      for j := 0 to len-1 do s := zadd(s, zmul(H.a[i*n + k+1+j], v[j]));
      s := zscale(s, beta);
      for j := 0 to len-1 do
        H.a[i*n + k+1+j] := zsub(H.a[i*n + k+1+j], zmul(s, zconj(v[j])));
      s := zc(0, 0);
      for j := 0 to len-1 do s := zadd(s, zmul(Q.a[i*n + k+1+j], v[j]));
      s := zscale(s, beta);
      for j := 0 to len-1 do
        Q.a[i*n + k+1+j] := zsub(Q.a[i*n + k+1+j], zmul(s, zconj(v[j])));
    end;
    H.a[(k+1)*n + k] := alpha;
    for i := 1 to len-1 do H.a[(k+1+i)*n + k] := zc(0, 0);
  end;
end;

{ Complex Schur form A = Z T Z^H, T upper triangular, Z unitary: Hessenberg
  reduction, then the shifted QR iteration with Wilkinson shifts, each step
  a row of Givens rotations. Returns 0, or i+1 if eigenvalue i did not
  converge. }
function ppSchur(const A: TZM; out T, Z: TZM): Integer;
const
  MaxIter = 300;
var
  n, ihi, l, k, i, j, iter: Integer;
  H: TZM;
  nrm, s, r: Double;
  mu, a11, a12, a21, a22, delta, disc, d1, d2, x, y, cg, sg, u, w: TComplex16;
  cc, ss: array of TComplex16;
begin
  n := A.r;
  ppHessenberg(A, H, Z);
  nrm := ZMNormFro(H);
  SetLength(cc, n); SetLength(ss, n);
  Result := 0;
  ihi := n - 1;
  iter := 0;
  while ihi > 0 do begin
    l := ihi;
    while l > 0 do begin
      s := zabs(H.a[(l-1)*n + l-1]) + zabs(H.a[l*n + l]);
      if s = 0 then s := nrm;
      if zabs(H.a[l*n + l-1]) <= cEps*s then Break;
      Dec(l);
    end;
    if l > 0 then H.a[l*n + l-1] := zc(0, 0);
    if l = ihi then begin
      Dec(ihi); iter := 0;
      Continue;
    end;
    Inc(iter);
    if iter > MaxIter then begin Result := ihi + 1; Break; end;
    //shift: the eigenvalue of the trailing 2x2 nearer its last diagonal element
    a11 := H.a[(ihi-1)*n + ihi-1]; a12 := H.a[(ihi-1)*n + ihi];
    a21 := H.a[ihi*n + ihi-1];     a22 := H.a[ihi*n + ihi];
    if (iter mod 10) = 0 then
      mu := zadd(a22, zc(zabs(a21), 0))        //exceptional shift, to break a cycle
    else begin
      delta := zscale(zsub(a11, a22), 0.5);
      disc := zsqrt(zadd(zmul(delta, delta), zmul(a12, a21)));
      d1 := zadd(delta, disc); d2 := zsub(delta, disc);
      if zabs(d2) > zabs(d1) then d1 := d2;
      if ziszero(d1) then mu := a22
      else mu := zsub(a22, zdiv(zmul(a12, a21), d1));
    end;
    for i := l to ihi do H.a[i*n + i] := zsub(H.a[i*n + i], mu);
    //H - mu I = Q R: rotate rows k, k+1 to zero the subdiagonal
    for k := l to ihi-1 do begin
      x := H.a[k*n + k]; y := H.a[(k+1)*n + k];
      r := System.Sqrt(zabs2(x) + zabs2(y));
      if r = 0 then begin cg := zc(1, 0); sg := zc(0, 0); end
      else begin cg := zscale(x, 1/r); sg := zscale(y, 1/r); end;
      cc[k] := cg; ss[k] := sg;
      for j := k to n-1 do begin
        u := H.a[k*n + j]; w := H.a[(k+1)*n + j];
        H.a[k*n + j] := zadd(zcmul(cg, u), zcmul(sg, w));
        H.a[(k+1)*n + j] := zsub(zmul(cg, w), zmul(sg, u));
      end;
    end;
    //R Q, and Z Q: rotate columns k, k+1
    for k := l to ihi-1 do begin
      cg := cc[k]; sg := ss[k];
      for i := 0 to Math.Min(k+1, ihi) do begin
        u := H.a[i*n + k]; w := H.a[i*n + k+1];
        H.a[i*n + k] := zadd(zmul(u, cg), zmul(w, sg));
        H.a[i*n + k+1] := zsub(zmul(w, zconj(cg)), zmul(u, zconj(sg)));
      end;
      for i := 0 to n-1 do begin
        u := Z.a[i*n + k]; w := Z.a[i*n + k+1];
        Z.a[i*n + k] := zadd(zmul(u, cg), zmul(w, sg));
        Z.a[i*n + k+1] := zsub(zmul(w, zconj(cg)), zmul(u, zconj(sg)));
      end;
    end;
    for i := l to ihi do H.a[i*n + i] := zadd(H.a[i*n + i], mu);
  end;
  for i := 1 to n-1 do
    for j := 0 to i-1 do H.a[i*n + j] := zc(0, 0);
  T := H;
end;

{ Eigenvalues and right eigenvectors (columns of V, unit Euclidean norm) of
  a general square matrix, from its Schur form: each eigenvector of T by
  back-substitution, then multiplied by Z. Returns ppSchur's result. }
function ppEigGeneral(const A: TZM; var W: array of TComplex16; out V: TZM): Integer;
var
  n, i, j, k: Integer;
  T, Z: TZM;
  x: array of TComplex16;
  s, den: TComplex16;
  small, nrm: Double;
begin
  n := A.r;
  Result := ppSchur(A, T, Z);
  V := ZMNew(n, n);
  small := cEps*ZMNormFro(T);
  if small = 0 then small := cEps;
  SetLength(x, n);
  for k := 0 to n-1 do begin
    W[k] := T.a[k*n + k];
    for i := 0 to n-1 do x[i] := zc(0, 0);
    x[k] := zc(1, 0);
    for i := k-1 downto 0 do begin
      s := zc(0, 0);
      for j := i+1 to k do s := zadd(s, zmul(T.a[i*n + j], x[j]));
      den := zsub(T.a[i*n + i], T.a[k*n + k]);
      if zabs(den) < small then den := zc(small, 0);   //repeated eigenvalue: perturb, as LAPACK's ?trevc does
      x[i] := zneg(zdiv(s, den));
    end;
    nrm := 0;
    for i := 0 to n-1 do begin
      s := zc(0, 0);
      for j := 0 to k do s := zadd(s, zmul(Z.a[i*n + j], x[j]));
      V.a[i*n + k] := s;
      nrm := nrm + zabs2(s);
    end;
    nrm := System.Sqrt(nrm);
    if nrm > 0 then
      for i := 0 to n-1 do V.a[i*n + k] := zscale(V.a[i*n + k], 1/nrm);
  end;
end;

{ Reciprocal condition number in the 1-norm, 1/(|A|_1 |inv(A)|_1), computed
  exactly from the inverse (LAPACK's ?gecon estimates it). 0 if singular. }
function ppRCond(const A: TZM): Double;
var
  n: Integer;
  LU, Inv: TZM;
  piv: TIntArr;
  an, ain: Double;
begin
  n := A.r;
  an := ZMNorm1(A);
  LU := ZMCopy(A);
  if (ppLU(LU, piv) <> 0) or (an = 0) then Exit(0);
  Inv := ZMIdentity(n);
  ppLUSolve(LU, piv, Inv);
  ain := ZMNorm1(Inv);
  if (ain = 0) or Math.IsInfinite(ain) or Math.IsNan(ain) then Exit(0);
  Result := 1/(an*ain);
end;

{ The full Hermitian matrix whose lower triangle is M's. }
function ZMFromLower(const M: TZM): TZM;
var
  n, i, j: Integer;
begin
  n := M.r;
  Result := ZMNew(n, n);
  for i := 0 to n-1 do begin
    Result.a[i*n + i] := zc(M.a[i*n + i].re, 0);
    for j := 0 to i-1 do begin
      Result.a[i*n + j] := M.a[i*n + j];
      Result.a[j*n + i] := zconj(M.a[i*n + j]);
    end;
  end;
end;

{ Minimum-norm least squares through the SVD: X = V inv(S) U^H B, with
  singular values at or below RCond*S[0] treated as zero (RCond < 0 means
  machine precision). ARank is the number kept. }
function ppLstsqSVD(const A, B: TZM; RCond: Double; out X: TZM; out ARank: Integer): Integer;
var
  U, VH, C: TZM;
  S: TDblArr;
  k, n, nr, i, j, l: Integer;
  tol: Double;
  t: TComplex16;
begin
  Result := ppSVD(A, False, U, S, VH);
  n := A.c; nr := B.c; k := Length(S);
  if RCond < 0 then tol := cEps*S[0] else tol := RCond*S[0];
  C := ZMMul(ZMHerm(U), B);              //k x nrhs
  X := ZMNew(n, nr);
  ARank := 0;
  for l := 0 to k-1 do
    if S[l] > tol then begin
      Inc(ARank);
      for j := 0 to nr-1 do begin
        t := zscale(C.a[l*nr + j], 1/S[l]);
        for i := 0 to n-1 do
          X.a[i*nr + j] := zadd(X.a[i*nr + j], zmul(zconj(VH.a[l*n + i]), t));
      end;
    end;
end;

function ZMNormInf(const M: TZM): Double;
var
  i, j: Integer;
  s: Double;
begin
  Result := 0;
  for i := 0 to M.r-1 do begin
    s := 0;
    for j := 0 to M.c-1 do s := s + zabs(M.a[i*M.c + j]);
    if s > Result then Result := s;
  end;
end;

function ZMNormMax(const M: TZM): Double;
var
  i: Integer;
  v: Double;
begin
  Result := 0;
  for i := 0 to High(M.a) do begin
    v := zabs(M.a[i]);
    if v > Result then Result := v;
  end;
end;

{ Conversions between the four TVMobj* types and TZM. The real types keep
  only the real part on the way back. }
function ToZM(const A: TVMobj): TZM; overload;
var
  i: Integer;
  p: PDouble;
begin
  Result := ZMNew(A.Rows, A.Cols);
  p := A.DataPtr;
  for i := 0 to High(Result.a) do Result.a[i].re := p[i];
end;

function ToZM(const A: TVMobjS): TZM; overload;
var
  i: Integer;
  p: PSingle;
begin
  Result := ZMNew(A.Rows, A.Cols);
  p := A.DataPtr;
  for i := 0 to High(Result.a) do Result.a[i].re := p[i];
end;

function ToZM(const A: TVMobjZ): TZM; overload;
var
  i: Integer;
  p: PComplex16;
begin
  Result := ZMNew(A.Rows, A.Cols);
  p := A.DataPtr;
  for i := 0 to High(Result.a) do Result.a[i] := p[i];
end;

function ToZM(const A: TVMobjC): TZM; overload;
var
  i: Integer;
  p: PComplex8;
begin
  Result := ZMNew(A.Rows, A.Cols);
  p := A.DataPtr;
  for i := 0 to High(Result.a) do begin
    Result.a[i].re := p[i].re; Result.a[i].im := p[i].im;
  end;
end;

procedure FromZM(const M: TZM; out A: TVMobj); overload;
var
  i: Integer;
  p: PDouble;
begin
  A := TVMobj.Create(M.r, M.c);
  p := A.DataPtr;
  for i := 0 to High(M.a) do p[i] := M.a[i].re;
end;

procedure FromZM(const M: TZM; out A: TVMobjS); overload;
var
  i: Integer;
  p: PSingle;
begin
  A := TVMobjS.Create(M.r, M.c);
  p := A.DataPtr;
  for i := 0 to High(M.a) do p[i] := M.a[i].re;
end;

procedure FromZM(const M: TZM; out A: TVMobjZ); overload;
var
  i: Integer;
  p: PComplex16;
begin
  A := TVMobjZ.Create(M.r, M.c);
  p := A.DataPtr;
  for i := 0 to High(M.a) do p[i] := M.a[i];
end;

procedure FromZM(const M: TZM; out A: TVMobjC); overload;
var
  i: Integer;
  p: PComplex8;
begin
  A := TVMobjC.Create(M.r, M.c);
  p := A.DataPtr;
  for i := 0 to High(M.a) do begin
    p[i].re := M.a[i].re; p[i].im := M.a[i].im;
  end;
end;

procedure FromDbl(const S: TDblArr; out A: TVMobj); overload;
var
  i: Integer;
begin
  A := TVMobj.Create(Length(S), 1);
  for i := 0 to High(S) do A.DataPtr[i] := S[i];
end;

procedure FromDbl(const S: TDblArr; out A: TVMobjS); overload;
var
  i: Integer;
begin
  A := TVMobjS.Create(Length(S), 1);
  for i := 0 to High(S) do A.DataPtr[i] := S[i];
end;

{ A vector object's elements (either orientation) as a TComplex16 array. }
function ToZArr(const M: TZM): TZArr;
begin
  Result := Copy(M.a, 0, Length(M.a));
end;

{$ENDIF}

function SVD(const A: TVMobj; out U: TVMobj; out S: TVMobj; out VT: TVMobj; Full: Boolean = False): Integer;
const
  msg = 'Routine SVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, nu, nvt : Integer;
  W : TVMobj;
  jobz : AnsiChar;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  if Full then begin nu := m; nvt := n; jobz := 'A'; end
  else begin nu := k; nvt := k; jobz := 'S'; end;
  U := TVMobj.Create(m, nu);
  VT := TVMobj.Create(nvt, n);
  S := TVMobj.Create(k, 1);
  W := CopyObj(A);
  Result := lpk_dgesdd(LAPACK_ROW_MAJOR, jobz, m, n, W.DataPtr, n, S.DataPtr, U.DataPtr, nu, VT.DataPtr, n);
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
begin
  Result := ppSVD(ToZM(A), Full, ZU, SS, ZV);
  FromZM(ZU, U);
  FromZM(ZV, VT);
  FromDbl(SS, S);
end;
{$ENDIF}

function SVD(const A: TVMobjS; out U: TVMobjS; out S: TVMobjS; out VT: TVMobjS; Full: Boolean = False): Integer;
const
  msg = 'Routine SVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, nu, nvt : Integer;
  W : TVMobjS;
  jobz : AnsiChar;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  if Full then begin nu := m; nvt := n; jobz := 'A'; end
  else begin nu := k; nvt := k; jobz := 'S'; end;
  U := TVMobjS.Create(m, nu);
  VT := TVMobjS.Create(nvt, n);
  S := TVMobjS.Create(k, 1);
  W := CopyObjS(A);
  Result := lpk_sgesdd(LAPACK_ROW_MAJOR, jobz, m, n, W.DataPtr, n, S.DataPtr, U.DataPtr, nu, VT.DataPtr, n);
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
begin
  Result := ppSVD(ToZM(A), Full, ZU, SS, ZV);
  FromZM(ZU, U);
  FromZM(ZV, VT);
  FromDbl(SS, S);
end;
{$ENDIF}

function SVD(const A: TVMobjZ; out U: TVMobjZ; out S: TVMobj; out VT: TVMobjZ; Full: Boolean = False): Integer;
const
  msg = 'Routine SVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, nu, nvt : Integer;
  W : TVMobjZ;
  jobz : AnsiChar;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  if Full then begin nu := m; nvt := n; jobz := 'A'; end
  else begin nu := k; nvt := k; jobz := 'S'; end;
  U := TVMobjZ.Create(m, nu);
  VT := TVMobjZ.Create(nvt, n);
  S := TVMobj.Create(k, 1);
  W := CopyObjZ(A);
  Result := lpk_zgesdd(LAPACK_ROW_MAJOR, jobz, m, n, W.DataPtr, n, S.DataPtr, U.DataPtr, nu, VT.DataPtr, n);
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
begin
  Result := ppSVD(ToZM(A), Full, ZU, SS, ZV);
  FromZM(ZU, U);
  FromZM(ZV, VT);
  FromDbl(SS, S);
end;
{$ENDIF}

function SVD(const A: TVMobjC; out U: TVMobjC; out S: TVMobjS; out VT: TVMobjC; Full: Boolean = False): Integer;
const
  msg = 'Routine SVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, nu, nvt : Integer;
  W : TVMobjC;
  jobz : AnsiChar;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  if Full then begin nu := m; nvt := n; jobz := 'A'; end
  else begin nu := k; nvt := k; jobz := 'S'; end;
  U := TVMobjC.Create(m, nu);
  VT := TVMobjC.Create(nvt, n);
  S := TVMobjS.Create(k, 1);
  W := CopyObjC(A);
  Result := lpk_cgesdd(LAPACK_ROW_MAJOR, jobz, m, n, W.DataPtr, n, S.DataPtr, U.DataPtr, nu, VT.DataPtr, n);
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
begin
  Result := ppSVD(ToZM(A), Full, ZU, SS, ZV);
  FromZM(ZU, U);
  FromZM(ZV, VT);
  FromDbl(SS, S);
end;
{$ENDIF}

function SingularValues(const A: TVMobj): TVMobj;
const
  msg = 'Routine SingularValues : ';
{$IFDEF USE_LAPACKE}
var
  m, n, info : Integer;
  W : TVMobj;
  dummy : array[0..0] of Double;
begin
  m := A.Rows; n := A.Cols;
  Result := TVMobj.Create(Math.Min(m, n), 1);
  W := CopyObj(A);
  //jobz = 'N': U and VT are not referenced
  info := lpk_dgesdd(LAPACK_ROW_MAJOR, 'N', m, n, W.DataPtr, n, Result.DataPtr, @dummy[0], m, @dummy[0], n);
  assert(info = 0, msg + 'LAPACKE_dgesdd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
  info : Integer;
begin
  info := ppSVD(ToZM(A), False, ZU, SS, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(SS, Result);
end;
{$ENDIF}

function SingularValues(const A: TVMobjS): TVMobjS;
const
  msg = 'Routine SingularValues : ';
{$IFDEF USE_LAPACKE}
var
  m, n, info : Integer;
  W : TVMobjS;
  dummy : array[0..0] of Single;
begin
  m := A.Rows; n := A.Cols;
  Result := TVMobjS.Create(Math.Min(m, n), 1);
  W := CopyObjS(A);
  //jobz = 'N': U and VT are not referenced
  info := lpk_sgesdd(LAPACK_ROW_MAJOR, 'N', m, n, W.DataPtr, n, Result.DataPtr, @dummy[0], m, @dummy[0], n);
  assert(info = 0, msg + 'LAPACKE_sgesdd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
  info : Integer;
begin
  info := ppSVD(ToZM(A), False, ZU, SS, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(SS, Result);
end;
{$ENDIF}

function SingularValues(const A: TVMobjZ): TVMobj;
const
  msg = 'Routine SingularValues : ';
{$IFDEF USE_LAPACKE}
var
  m, n, info : Integer;
  W : TVMobjZ;
  dummy : array[0..0] of TComplex16;
begin
  m := A.Rows; n := A.Cols;
  Result := TVMobj.Create(Math.Min(m, n), 1);
  W := CopyObjZ(A);
  //jobz = 'N': U and VT are not referenced
  info := lpk_zgesdd(LAPACK_ROW_MAJOR, 'N', m, n, W.DataPtr, n, Result.DataPtr, @dummy[0], m, @dummy[0], n);
  assert(info = 0, msg + 'LAPACKE_zgesdd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
  info : Integer;
begin
  info := ppSVD(ToZM(A), False, ZU, SS, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(SS, Result);
end;
{$ENDIF}

function SingularValues(const A: TVMobjC): TVMobjS;
const
  msg = 'Routine SingularValues : ';
{$IFDEF USE_LAPACKE}
var
  m, n, info : Integer;
  W : TVMobjC;
  dummy : array[0..0] of TComplex8;
begin
  m := A.Rows; n := A.Cols;
  Result := TVMobjS.Create(Math.Min(m, n), 1);
  W := CopyObjC(A);
  //jobz = 'N': U and VT are not referenced
  info := lpk_cgesdd(LAPACK_ROW_MAJOR, 'N', m, n, W.DataPtr, n, Result.DataPtr, @dummy[0], m, @dummy[0], n);
  assert(info = 0, msg + 'LAPACKE_cgesdd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZU, ZV : TZM;
  SS : TDblArr;
  info : Integer;
begin
  info := ppSVD(ToZM(A), False, ZU, SS, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(SS, Result);
end;
{$ENDIF}

function Pinv(const A: TVMobj; RCond: Double = -1): TVMobj;
const
  msg = 'Routine Pinv : ';
var
  m, n, k, i, j, l, info : Integer;
  U, VT : TVMobj;
  Sv : TVMobj;
  PU, PV, PR : PDouble;
  PS : PDouble;
  tol, inv : Double;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  info := SVD(A, U, Sv, VT);
  assert(info = 0, msg + 'the singular value decomposition failed, info = ' + IntToStr(info));
  PU := U.DataPtr; PV := VT.DataPtr; PS := Sv.DataPtr;
  if RCond < 0 then tol := Math.Max(m, n)*2.220446049250313e-16*PS[0]
  else tol := RCond*PS[0];
  Result := TVMobj.Create(n, m);
  PR := Result.DataPtr;
  //pinv(A) = V inv(S) U^H over the singular values above tol
  for l := 0 to k-1 do
    if PS[l] > tol then begin
      inv := 1/PS[l];
      for i := 0 to n-1 do
        for j := 0 to m-1 do begin
          PR[i*m + j] := PR[i*m + j] + PV[l*n + i]*PU[j*k + l]*inv;
        end;
    end;
end;

function Pinv(const A: TVMobjS; RCond: Single = -1): TVMobjS;
const
  msg = 'Routine Pinv : ';
var
  m, n, k, i, j, l, info : Integer;
  U, VT : TVMobjS;
  Sv : TVMobjS;
  PU, PV, PR : PSingle;
  PS : PSingle;
  tol, inv : Single;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  info := SVD(A, U, Sv, VT);
  assert(info = 0, msg + 'the singular value decomposition failed, info = ' + IntToStr(info));
  PU := U.DataPtr; PV := VT.DataPtr; PS := Sv.DataPtr;
  if RCond < 0 then tol := Math.Max(m, n)*1.1920929e-7*PS[0]
  else tol := RCond*PS[0];
  Result := TVMobjS.Create(n, m);
  PR := Result.DataPtr;
  //pinv(A) = V inv(S) U^H over the singular values above tol
  for l := 0 to k-1 do
    if PS[l] > tol then begin
      inv := 1/PS[l];
      for i := 0 to n-1 do
        for j := 0 to m-1 do begin
          PR[i*m + j] := PR[i*m + j] + PV[l*n + i]*PU[j*k + l]*inv;
        end;
    end;
end;

function Pinv(const A: TVMobjZ; RCond: Double = -1): TVMobjZ;
const
  msg = 'Routine Pinv : ';
var
  m, n, k, i, j, l, info : Integer;
  U, VT : TVMobjZ;
  Sv : TVMobj;
  PU, PV, PR : PComplex16;
  PS : PDouble;
  tol, inv : Double;
  x, y : TComplex16;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  info := SVD(A, U, Sv, VT);
  assert(info = 0, msg + 'the singular value decomposition failed, info = ' + IntToStr(info));
  PU := U.DataPtr; PV := VT.DataPtr; PS := Sv.DataPtr;
  if RCond < 0 then tol := Math.Max(m, n)*2.220446049250313e-16*PS[0]
  else tol := RCond*PS[0];
  Result := TVMobjZ.Create(n, m);
  PR := Result.DataPtr;
  //pinv(A) = V inv(S) U^H over the singular values above tol
  for l := 0 to k-1 do
    if PS[l] > tol then begin
      inv := 1/PS[l];
      for i := 0 to n-1 do
        for j := 0 to m-1 do begin
          x := PV[l*n + i]; y := PU[j*k + l];
          PR[i*m + j].re := PR[i*m + j].re + (x.re*y.re - x.im*y.im)*inv;
          PR[i*m + j].im := PR[i*m + j].im - (x.re*y.im + x.im*y.re)*inv;
        end;
    end;
end;

function Pinv(const A: TVMobjC; RCond: Single = -1): TVMobjC;
const
  msg = 'Routine Pinv : ';
var
  m, n, k, i, j, l, info : Integer;
  U, VT : TVMobjC;
  Sv : TVMobjS;
  PU, PV, PR : PComplex8;
  PS : PSingle;
  tol, inv : Single;
  x, y : TComplex8;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  info := SVD(A, U, Sv, VT);
  assert(info = 0, msg + 'the singular value decomposition failed, info = ' + IntToStr(info));
  PU := U.DataPtr; PV := VT.DataPtr; PS := Sv.DataPtr;
  if RCond < 0 then tol := Math.Max(m, n)*1.1920929e-7*PS[0]
  else tol := RCond*PS[0];
  Result := TVMobjC.Create(n, m);
  PR := Result.DataPtr;
  //pinv(A) = V inv(S) U^H over the singular values above tol
  for l := 0 to k-1 do
    if PS[l] > tol then begin
      inv := 1/PS[l];
      for i := 0 to n-1 do
        for j := 0 to m-1 do begin
          x := PV[l*n + i]; y := PU[j*k + l];
          PR[i*m + j].re := PR[i*m + j].re + (x.re*y.re - x.im*y.im)*inv;
          PR[i*m + j].im := PR[i*m + j].im - (x.re*y.im + x.im*y.re)*inv;
        end;
    end;
end;

function Rank(const A: TVMobj; Tol: Double = -1): Integer;
var
  Sv : TVMobj;
  PS : PDouble;
  i : Integer;
  t : Double;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if Tol < 0 then t := Math.Max(A.Rows, A.Cols)*2.220446049250313e-16*PS[0]
  else t := Tol;
  Result := 0;
  for i := 0 to Sv.Rows-1 do
    if PS[i] > t then Inc(Result);
end;

function Rank(const A: TVMobjS; Tol: Single = -1): Integer;
var
  Sv : TVMobjS;
  PS : PSingle;
  i : Integer;
  t : Single;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if Tol < 0 then t := Math.Max(A.Rows, A.Cols)*1.1920929e-7*PS[0]
  else t := Tol;
  Result := 0;
  for i := 0 to Sv.Rows-1 do
    if PS[i] > t then Inc(Result);
end;

function Rank(const A: TVMobjZ; Tol: Double = -1): Integer;
var
  Sv : TVMobj;
  PS : PDouble;
  i : Integer;
  t : Double;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if Tol < 0 then t := Math.Max(A.Rows, A.Cols)*2.220446049250313e-16*PS[0]
  else t := Tol;
  Result := 0;
  for i := 0 to Sv.Rows-1 do
    if PS[i] > t then Inc(Result);
end;

function Rank(const A: TVMobjC; Tol: Single = -1): Integer;
var
  Sv : TVMobjS;
  PS : PSingle;
  i : Integer;
  t : Single;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if Tol < 0 then t := Math.Max(A.Rows, A.Cols)*1.1920929e-7*PS[0]
  else t := Tol;
  Result := 0;
  for i := 0 to Sv.Rows-1 do
    if PS[i] > t then Inc(Result);
end;

function Cond(const A: TVMobj): Double;
var
  Sv : TVMobj;
  PS : PDouble;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if PS[Sv.Rows-1] = 0 then Result := Math.Infinity
  else Result := PS[0]/PS[Sv.Rows-1];
end;

function Cond(const A: TVMobjS): Single;
var
  Sv : TVMobjS;
  PS : PSingle;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if PS[Sv.Rows-1] = 0 then Result := Math.Infinity
  else Result := PS[0]/PS[Sv.Rows-1];
end;

function Cond(const A: TVMobjZ): Double;
var
  Sv : TVMobj;
  PS : PDouble;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if PS[Sv.Rows-1] = 0 then Result := Math.Infinity
  else Result := PS[0]/PS[Sv.Rows-1];
end;

function Cond(const A: TVMobjC): Single;
var
  Sv : TVMobjS;
  PS : PSingle;
begin
  Sv := SingularValues(A);
  PS := Sv.DataPtr;
  if PS[Sv.Rows-1] = 0 then Result := Math.Infinity
  else Result := PS[0]/PS[Sv.Rows-1];
end;

function Cholesky(const A: TVMobj; out L: TVMobj): Integer;
const
  msg = 'Routine Cholesky : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  P : PDouble;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  L := CopyObj(A);
  P := L.DataPtr;
  Result := lpk_dpotrf(LAPACK_ROW_MAJOR, 'L', n, P, n);
  for i := 0 to n-2 do
    for j := i+1 to n-1 do FillChar(P[i*n + j], SizeOf(Double), 0);
end;
{$ELSE}
var
  ZL : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppCholesky(ToZM(A), ZL);
  FromZM(ZL, L);
end;
{$ENDIF}

function Cholesky(const A: TVMobjS; out L: TVMobjS): Integer;
const
  msg = 'Routine Cholesky : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  P : PSingle;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  L := CopyObjS(A);
  P := L.DataPtr;
  Result := lpk_spotrf(LAPACK_ROW_MAJOR, 'L', n, P, n);
  for i := 0 to n-2 do
    for j := i+1 to n-1 do FillChar(P[i*n + j], SizeOf(Single), 0);
end;
{$ELSE}
var
  ZL : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppCholesky(ToZM(A), ZL);
  FromZM(ZL, L);
end;
{$ENDIF}

function Cholesky(const A: TVMobjZ; out L: TVMobjZ): Integer;
const
  msg = 'Routine Cholesky : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  P : PComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  L := CopyObjZ(A);
  P := L.DataPtr;
  Result := lpk_zpotrf(LAPACK_ROW_MAJOR, 'L', n, P, n);
  for i := 0 to n-2 do
    for j := i+1 to n-1 do FillChar(P[i*n + j], SizeOf(TComplex16), 0);
end;
{$ELSE}
var
  ZL : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppCholesky(ToZM(A), ZL);
  FromZM(ZL, L);
end;
{$ENDIF}

function Cholesky(const A: TVMobjC; out L: TVMobjC): Integer;
const
  msg = 'Routine Cholesky : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  P : PComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  L := CopyObjC(A);
  P := L.DataPtr;
  Result := lpk_cpotrf(LAPACK_ROW_MAJOR, 'L', n, P, n);
  for i := 0 to n-2 do
    for j := i+1 to n-1 do FillChar(P[i*n + j], SizeOf(TComplex8), 0);
end;
{$ELSE}
var
  ZL : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppCholesky(ToZM(A), ZL);
  FromZM(ZL, L);
end;
{$ENDIF}

function CholeskySolve(const A, B: TVMobj; out X: TVMobj): Integer;
const
  msg = 'Routine CholeskySolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobj;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObj(A);
  X := CopyObj(B);
  Result := lpk_dpotrf(LAPACK_ROW_MAJOR, 'L', n, W.DataPtr, n);
  if Result = 0 then
    Result := lpk_dpotrs(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZL, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppCholesky(ToZM(A), ZL);
  if Result = 0 then begin
    ppTriSolve(ZL, False, False, ZB);
    ppTriSolve(ZMHerm(ZL), True, False, ZB);
  end;
  FromZM(ZB, X);
end;
{$ENDIF}

function CholeskySolve(const A, B: TVMobjS; out X: TVMobjS): Integer;
const
  msg = 'Routine CholeskySolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobjS;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObjS(A);
  X := CopyObjS(B);
  Result := lpk_spotrf(LAPACK_ROW_MAJOR, 'L', n, W.DataPtr, n);
  if Result = 0 then
    Result := lpk_spotrs(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZL, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppCholesky(ToZM(A), ZL);
  if Result = 0 then begin
    ppTriSolve(ZL, False, False, ZB);
    ppTriSolve(ZMHerm(ZL), True, False, ZB);
  end;
  FromZM(ZB, X);
end;
{$ENDIF}

function CholeskySolve(const A, B: TVMobjZ; out X: TVMobjZ): Integer;
const
  msg = 'Routine CholeskySolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobjZ;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObjZ(A);
  X := CopyObjZ(B);
  Result := lpk_zpotrf(LAPACK_ROW_MAJOR, 'L', n, W.DataPtr, n);
  if Result = 0 then
    Result := lpk_zpotrs(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZL, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppCholesky(ToZM(A), ZL);
  if Result = 0 then begin
    ppTriSolve(ZL, False, False, ZB);
    ppTriSolve(ZMHerm(ZL), True, False, ZB);
  end;
  FromZM(ZB, X);
end;
{$ENDIF}

function CholeskySolve(const A, B: TVMobjC; out X: TVMobjC): Integer;
const
  msg = 'Routine CholeskySolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobjC;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObjC(A);
  X := CopyObjC(B);
  Result := lpk_cpotrf(LAPACK_ROW_MAJOR, 'L', n, W.DataPtr, n);
  if Result = 0 then
    Result := lpk_cpotrs(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZL, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppCholesky(ToZM(A), ZL);
  if Result = 0 then begin
    ppTriSolve(ZL, False, False, ZB);
    ppTriSolve(ZMHerm(ZL), True, False, ZB);
  end;
  FromZM(ZB, X);
end;
{$ENDIF}

function SymSolve(const A, B: TVMobj; out X: TVMobj): Integer;
const
  msg = 'Routine SymSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobj;
  ipiv : array of Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObj(A);
  X := CopyObj(B);
  SetLength(ipiv, n);
  Result := lpk_dsysv(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppSolve(ZMFromLower(ToZM(A)), ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function SymSolve(const A, B: TVMobjS; out X: TVMobjS): Integer;
const
  msg = 'Routine SymSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobjS;
  ipiv : array of Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObjS(A);
  X := CopyObjS(B);
  SetLength(ipiv, n);
  Result := lpk_ssysv(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppSolve(ZMFromLower(ToZM(A)), ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function HermSolve(const A, B: TVMobjZ; out X: TVMobjZ): Integer;
const
  msg = 'Routine HermSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobjZ;
  ipiv : array of Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObjZ(A);
  X := CopyObjZ(B);
  SetLength(ipiv, n);
  Result := lpk_zhesv(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppSolve(ZMFromLower(ToZM(A)), ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function HermSolve(const A, B: TVMobjC; out X: TVMobjC): Integer;
const
  msg = 'Routine HermSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  W : TVMobjC;
  ipiv : array of Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  W := CopyObjC(A);
  X := CopyObjC(B);
  SetLength(ipiv, n);
  Result := lpk_chesv(LAPACK_ROW_MAJOR, 'L', n, B.Cols, W.DataPtr, n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  ZB := ToZM(B);
  Result := ppSolve(ZMFromLower(ToZM(A)), ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TridiagSolve(const DL, D, DU, B: TVMobj; out X: TVMobj): Integer;
const
  msg = 'Routine TridiagSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  WL, WD, WU : TVMobj;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  WL := CopyObj(DL); WD := CopyObj(D); WU := CopyObj(DU);
  X := CopyObj(B);
  Result := lpk_dgtsv(LAPACK_ROW_MAJOR, n, B.Cols, WL.DataPtr, WD.DataPtr, WU.DataPtr, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZL, ZD, ZU : TZArr;
  ZB : TZM;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  ZL := ToZArr(ToZM(DL)); ZD := ToZArr(ToZM(D)); ZU := ToZArr(ToZM(DU));
  ZB := ToZM(B);
  Result := ppTridiagSolve(ZL, ZD, ZU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TridiagSolve(const DL, D, DU, B: TVMobjS; out X: TVMobjS): Integer;
const
  msg = 'Routine TridiagSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  WL, WD, WU : TVMobjS;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  WL := CopyObjS(DL); WD := CopyObjS(D); WU := CopyObjS(DU);
  X := CopyObjS(B);
  Result := lpk_sgtsv(LAPACK_ROW_MAJOR, n, B.Cols, WL.DataPtr, WD.DataPtr, WU.DataPtr, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZL, ZD, ZU : TZArr;
  ZB : TZM;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  ZL := ToZArr(ToZM(DL)); ZD := ToZArr(ToZM(D)); ZU := ToZArr(ToZM(DU));
  ZB := ToZM(B);
  Result := ppTridiagSolve(ZL, ZD, ZU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TridiagSolve(const DL, D, DU, B: TVMobjZ; out X: TVMobjZ): Integer;
const
  msg = 'Routine TridiagSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  WL, WD, WU : TVMobjZ;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  WL := CopyObjZ(DL); WD := CopyObjZ(D); WU := CopyObjZ(DU);
  X := CopyObjZ(B);
  Result := lpk_zgtsv(LAPACK_ROW_MAJOR, n, B.Cols, WL.DataPtr, WD.DataPtr, WU.DataPtr, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZL, ZD, ZU : TZArr;
  ZB : TZM;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  ZL := ToZArr(ToZM(DL)); ZD := ToZArr(ToZM(D)); ZU := ToZArr(ToZM(DU));
  ZB := ToZM(B);
  Result := ppTridiagSolve(ZL, ZD, ZU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TridiagSolve(const DL, D, DU, B: TVMobjC; out X: TVMobjC): Integer;
const
  msg = 'Routine TridiagSolve : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  WL, WD, WU : TVMobjC;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  WL := CopyObjC(DL); WD := CopyObjC(D); WU := CopyObjC(DU);
  X := CopyObjC(B);
  Result := lpk_cgtsv(LAPACK_ROW_MAJOR, n, B.Cols, WL.DataPtr, WD.DataPtr, WU.DataPtr, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZL, ZD, ZU : TZArr;
  ZB : TZM;
begin
  n := D.Rows*D.Cols;
  assert(n >= 2, msg + 'the system must be at least 2 x 2');
  assert((DL.Rows*DL.Cols = n-1) and (DU.Rows*DU.Cols = n-1), msg + 'DL and DU must have one element fewer than D');
  assert(B.Rows = n, msg + 'B must have as many rows as D has elements');
  ZL := ToZArr(ToZM(DL)); ZD := ToZArr(ToZM(D)); ZU := ToZArr(ToZM(DU));
  ZB := ToZM(B);
  Result := ppTridiagSolve(ZL, ZD, ZU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function BandSolve(const A, B: TVMobj; KL, KU: Integer; out X: TVMobj): Integer;
const
  msg = 'Routine BandSolve : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  AB : array of Double;
  ipiv : array of Integer;
  P : PDouble;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  //LAPACK band storage, row-major: band row KL+KU+i-j holds A[i,j]; the
  //first KL rows are workspace for the fill-in pivoting creates
  SetLength(AB, (2*KL + KU + 1)*n);
  P := A.DataPtr;
  for j := 0 to n-1 do
    for i := Math.Max(0, j - KU) to Math.Min(n-1, j + KL) do
      AB[(KL + KU + i - j)*n + j] := P[i*n + j];
  SetLength(ipiv, n);
  X := CopyObj(B);
  Result := lpk_dgbsv(LAPACK_ROW_MAJOR, n, KL, KU, B.Cols, @AB[0], n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZA, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  ZA := ToZM(A);
  ZB := ToZM(B);
  Result := ppBandSolve(ZA, KL, KU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function BandSolve(const A, B: TVMobjS; KL, KU: Integer; out X: TVMobjS): Integer;
const
  msg = 'Routine BandSolve : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  AB : array of Single;
  ipiv : array of Integer;
  P : PSingle;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  //LAPACK band storage, row-major: band row KL+KU+i-j holds A[i,j]; the
  //first KL rows are workspace for the fill-in pivoting creates
  SetLength(AB, (2*KL + KU + 1)*n);
  P := A.DataPtr;
  for j := 0 to n-1 do
    for i := Math.Max(0, j - KU) to Math.Min(n-1, j + KL) do
      AB[(KL + KU + i - j)*n + j] := P[i*n + j];
  SetLength(ipiv, n);
  X := CopyObjS(B);
  Result := lpk_sgbsv(LAPACK_ROW_MAJOR, n, KL, KU, B.Cols, @AB[0], n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZA, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  ZA := ToZM(A);
  ZB := ToZM(B);
  Result := ppBandSolve(ZA, KL, KU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function BandSolve(const A, B: TVMobjZ; KL, KU: Integer; out X: TVMobjZ): Integer;
const
  msg = 'Routine BandSolve : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  AB : array of TComplex16;
  ipiv : array of Integer;
  P : PComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  //LAPACK band storage, row-major: band row KL+KU+i-j holds A[i,j]; the
  //first KL rows are workspace for the fill-in pivoting creates
  SetLength(AB, (2*KL + KU + 1)*n);
  P := A.DataPtr;
  for j := 0 to n-1 do
    for i := Math.Max(0, j - KU) to Math.Min(n-1, j + KL) do
      AB[(KL + KU + i - j)*n + j] := P[i*n + j];
  SetLength(ipiv, n);
  X := CopyObjZ(B);
  Result := lpk_zgbsv(LAPACK_ROW_MAJOR, n, KL, KU, B.Cols, @AB[0], n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZA, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  ZA := ToZM(A);
  ZB := ToZM(B);
  Result := ppBandSolve(ZA, KL, KU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function BandSolve(const A, B: TVMobjC; KL, KU: Integer; out X: TVMobjC): Integer;
const
  msg = 'Routine BandSolve : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  AB : array of TComplex8;
  ipiv : array of Integer;
  P : PComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  //LAPACK band storage, row-major: band row KL+KU+i-j holds A[i,j]; the
  //first KL rows are workspace for the fill-in pivoting creates
  SetLength(AB, (2*KL + KU + 1)*n);
  P := A.DataPtr;
  for j := 0 to n-1 do
    for i := Math.Max(0, j - KU) to Math.Min(n-1, j + KL) do
      AB[(KL + KU + i - j)*n + j] := P[i*n + j];
  SetLength(ipiv, n);
  X := CopyObjC(B);
  Result := lpk_cgbsv(LAPACK_ROW_MAJOR, n, KL, KU, B.Cols, @AB[0], n, @ipiv[0], X.DataPtr, B.Cols);
end;
{$ELSE}
var
  n : Integer;
  ZA, ZB : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert(A.Rows = B.Rows, msg + 'Matrix A and B have incompatible dimensions');
  n := A.Rows;
  assert((KL >= 0) and (KU >= 0) and (KL < n) and (KU < n), msg + 'KL and KU must lie in 0..N-1');
  ZA := ToZM(A);
  ZB := ToZM(B);
  Result := ppBandSolve(ZA, KL, KU, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TriSolve(const T, B: TVMobj; Upper: Boolean; out X: TVMobj; Trans: Boolean = False; UnitDiag: Boolean = False): Integer;
const
  msg = 'Routine TriSolve : ';
{$IFDEF USE_LAPACKE}
var
  uplo, tr, dg : AnsiChar;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  if Upper then uplo := 'U' else uplo := 'L';
  if Trans then tr := 'T' else tr := 'N';
  if UnitDiag then dg := 'U' else dg := 'N';
  X := CopyObj(B);
  Result := lpk_dtrtrs(LAPACK_ROW_MAJOR, uplo, tr, dg, T.Rows, B.Cols, T.DataPtr, T.Rows, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  ZB := ToZM(B);
  if Trans then Result := ppTriSolve(ZMHerm(ToZM(T)), not Upper, UnitDiag, ZB)
  else Result := ppTriSolve(ToZM(T), Upper, UnitDiag, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TriSolve(const T, B: TVMobjS; Upper: Boolean; out X: TVMobjS; Trans: Boolean = False; UnitDiag: Boolean = False): Integer;
const
  msg = 'Routine TriSolve : ';
{$IFDEF USE_LAPACKE}
var
  uplo, tr, dg : AnsiChar;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  if Upper then uplo := 'U' else uplo := 'L';
  if Trans then tr := 'T' else tr := 'N';
  if UnitDiag then dg := 'U' else dg := 'N';
  X := CopyObjS(B);
  Result := lpk_strtrs(LAPACK_ROW_MAJOR, uplo, tr, dg, T.Rows, B.Cols, T.DataPtr, T.Rows, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  ZB := ToZM(B);
  if Trans then Result := ppTriSolve(ZMHerm(ToZM(T)), not Upper, UnitDiag, ZB)
  else Result := ppTriSolve(ToZM(T), Upper, UnitDiag, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TriSolve(const T, B: TVMobjZ; Upper: Boolean; out X: TVMobjZ; Trans: Boolean = False; UnitDiag: Boolean = False): Integer;
const
  msg = 'Routine TriSolve : ';
{$IFDEF USE_LAPACKE}
var
  uplo, tr, dg : AnsiChar;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  if Upper then uplo := 'U' else uplo := 'L';
  if Trans then tr := 'C' else tr := 'N';
  if UnitDiag then dg := 'U' else dg := 'N';
  X := CopyObjZ(B);
  Result := lpk_ztrtrs(LAPACK_ROW_MAJOR, uplo, tr, dg, T.Rows, B.Cols, T.DataPtr, T.Rows, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  ZB := ToZM(B);
  if Trans then Result := ppTriSolve(ZMHerm(ToZM(T)), not Upper, UnitDiag, ZB)
  else Result := ppTriSolve(ToZM(T), Upper, UnitDiag, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function TriSolve(const T, B: TVMobjC; Upper: Boolean; out X: TVMobjC; Trans: Boolean = False; UnitDiag: Boolean = False): Integer;
const
  msg = 'Routine TriSolve : ';
{$IFDEF USE_LAPACKE}
var
  uplo, tr, dg : AnsiChar;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  if Upper then uplo := 'U' else uplo := 'L';
  if Trans then tr := 'C' else tr := 'N';
  if UnitDiag then dg := 'U' else dg := 'N';
  X := CopyObjC(B);
  Result := lpk_ctrtrs(LAPACK_ROW_MAJOR, uplo, tr, dg, T.Rows, B.Cols, T.DataPtr, T.Rows, X.DataPtr, B.Cols);
end;
{$ELSE}
var
  ZB : TZM;
begin
  assert(T.Rows = T.Cols, msg + 'Matrix T must be square');
  assert(T.Rows = B.Rows, msg + 'Matrix T and B have incompatible dimensions');
  ZB := ToZM(B);
  if Trans then Result := ppTriSolve(ZMHerm(ToZM(T)), not Upper, UnitDiag, ZB)
  else Result := ppTriSolve(ToZM(T), Upper, UnitDiag, ZB);
  FromZM(ZB, X);
end;
{$ENDIF}

function LeastSquares(const A, B: TVMobj; out X: TVMobj): Integer;
const
  msg = 'Routine LeastSquares : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobj;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObj(A);
  //?gels wants B with max(m,n) rows; the solution comes back in the first n
  BB := TVMobj.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(Double));
  Result := lpk_dgels(LAPACK_ROW_MAJOR, 'N', m, n, nr, W.DataPtr, n, BB.DataPtr, nr);
  X := TVMobj.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(Double));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLeastSquares(ToZM(A), ToZM(B), ZX);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquares(const A, B: TVMobjS; out X: TVMobjS): Integer;
const
  msg = 'Routine LeastSquares : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobjS;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObjS(A);
  //?gels wants B with max(m,n) rows; the solution comes back in the first n
  BB := TVMobjS.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(Single));
  Result := lpk_sgels(LAPACK_ROW_MAJOR, 'N', m, n, nr, W.DataPtr, n, BB.DataPtr, nr);
  X := TVMobjS.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(Single));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLeastSquares(ToZM(A), ToZM(B), ZX);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquares(const A, B: TVMobjZ; out X: TVMobjZ): Integer;
const
  msg = 'Routine LeastSquares : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobjZ;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObjZ(A);
  //?gels wants B with max(m,n) rows; the solution comes back in the first n
  BB := TVMobjZ.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(TComplex16));
  Result := lpk_zgels(LAPACK_ROW_MAJOR, 'N', m, n, nr, W.DataPtr, n, BB.DataPtr, nr);
  X := TVMobjZ.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(TComplex16));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLeastSquares(ToZM(A), ToZM(B), ZX);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquares(const A, B: TVMobjC; out X: TVMobjC): Integer;
const
  msg = 'Routine LeastSquares : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobjC;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObjC(A);
  //?gels wants B with max(m,n) rows; the solution comes back in the first n
  BB := TVMobjC.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(TComplex8));
  Result := lpk_cgels(LAPACK_ROW_MAJOR, 'N', m, n, nr, W.DataPtr, n, BB.DataPtr, nr);
  X := TVMobjC.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(TComplex8));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLeastSquares(ToZM(A), ToZM(B), ZX);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquaresSVD(const A, B: TVMobj; out X: TVMobj; out ARank: Integer; RCond: Double = -1): Integer;
const
  msg = 'Routine LeastSquaresSVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobj;
  sv : array of Double;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObj(A);
  BB := TVMobj.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(Double));
  SetLength(sv, Math.Min(m, n));
  ARank := 0;
  Result := lpk_dgelsd(LAPACK_ROW_MAJOR, m, n, nr, W.DataPtr, n, BB.DataPtr, nr, @sv[0], RCond, @ARank);
  X := TVMobj.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(Double));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLstsqSVD(ToZM(A), ToZM(B), RCond, ZX, ARank);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquaresSVD(const A, B: TVMobjS; out X: TVMobjS; out ARank: Integer; RCond: Single = -1): Integer;
const
  msg = 'Routine LeastSquaresSVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobjS;
  sv : array of Single;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObjS(A);
  BB := TVMobjS.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(Single));
  SetLength(sv, Math.Min(m, n));
  ARank := 0;
  Result := lpk_sgelsd(LAPACK_ROW_MAJOR, m, n, nr, W.DataPtr, n, BB.DataPtr, nr, @sv[0], RCond, @ARank);
  X := TVMobjS.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(Single));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLstsqSVD(ToZM(A), ToZM(B), RCond, ZX, ARank);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquaresSVD(const A, B: TVMobjZ; out X: TVMobjZ; out ARank: Integer; RCond: Double = -1): Integer;
const
  msg = 'Routine LeastSquaresSVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobjZ;
  sv : array of Double;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObjZ(A);
  BB := TVMobjZ.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(TComplex16));
  SetLength(sv, Math.Min(m, n));
  ARank := 0;
  Result := lpk_zgelsd(LAPACK_ROW_MAJOR, m, n, nr, W.DataPtr, n, BB.DataPtr, nr, @sv[0], RCond, @ARank);
  X := TVMobjZ.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(TComplex16));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLstsqSVD(ToZM(A), ToZM(B), RCond, ZX, ARank);
  FromZM(ZX, X);
end;
{$ENDIF}

function LeastSquaresSVD(const A, B: TVMobjC; out X: TVMobjC; out ARank: Integer; RCond: Single = -1): Integer;
const
  msg = 'Routine LeastSquaresSVD : ';
{$IFDEF USE_LAPACKE}
var
  m, n, nr : Integer;
  W, BB : TVMobjC;
  sv : array of Single;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  m := A.Rows; n := A.Cols; nr := B.Cols;
  W := CopyObjC(A);
  BB := TVMobjC.Create(Math.Max(m, n), nr);
  Move(B.DataPtr^, BB.DataPtr^, m*nr*SizeOf(TComplex8));
  SetLength(sv, Math.Min(m, n));
  ARank := 0;
  Result := lpk_cgelsd(LAPACK_ROW_MAJOR, m, n, nr, W.DataPtr, n, BB.DataPtr, nr, @sv[0], RCond, @ARank);
  X := TVMobjC.Create(n, nr);
  Move(BB.DataPtr^, X.DataPtr^, n*nr*SizeOf(TComplex8));
end;
{$ELSE}
var
  ZX : TZM;
begin
  assert(A.Rows = B.Rows, msg + 'Matrix A and B must have the same number of rows');
  Result := ppLstsqSVD(ToZM(A), ToZM(B), RCond, ZX, ARank);
  FromZM(ZX, X);
end;
{$ENDIF}

function QR(const A: TVMobj; out Q, R: TVMobj): Integer;
const
  msg = 'Routine QR : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobj;
  tau : array of Double;
  PW, PQ, PR : PDouble;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObj(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  Result := lpk_dgeqrf(LAPACK_ROW_MAJOR, m, n, PW, n, @tau[0]);
  R := TVMobj.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  //the reflectors sit below the diagonal of W's first k columns
  Q := TVMobj.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_dorgqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
begin
  ppQR(ToZM(A), False, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  Result := 0;
end;
{$ENDIF}

function QR(const A: TVMobjS; out Q, R: TVMobjS): Integer;
const
  msg = 'Routine QR : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobjS;
  tau : array of Single;
  PW, PQ, PR : PSingle;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObjS(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  Result := lpk_sgeqrf(LAPACK_ROW_MAJOR, m, n, PW, n, @tau[0]);
  R := TVMobjS.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  //the reflectors sit below the diagonal of W's first k columns
  Q := TVMobjS.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_sorgqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
begin
  ppQR(ToZM(A), False, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  Result := 0;
end;
{$ENDIF}

function QR(const A: TVMobjZ; out Q, R: TVMobjZ): Integer;
const
  msg = 'Routine QR : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobjZ;
  tau : array of TComplex16;
  PW, PQ, PR : PComplex16;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObjZ(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  Result := lpk_zgeqrf(LAPACK_ROW_MAJOR, m, n, PW, n, @tau[0]);
  R := TVMobjZ.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  //the reflectors sit below the diagonal of W's first k columns
  Q := TVMobjZ.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_zungqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
begin
  ppQR(ToZM(A), False, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  Result := 0;
end;
{$ENDIF}

function QR(const A: TVMobjC; out Q, R: TVMobjC): Integer;
const
  msg = 'Routine QR : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobjC;
  tau : array of TComplex8;
  PW, PQ, PR : PComplex8;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObjC(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  Result := lpk_cgeqrf(LAPACK_ROW_MAJOR, m, n, PW, n, @tau[0]);
  R := TVMobjC.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  //the reflectors sit below the diagonal of W's first k columns
  Q := TVMobjC.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_cungqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
begin
  ppQR(ToZM(A), False, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  Result := 0;
end;
{$ENDIF}

function QRPivot(const A: TVMobj; out Q, R: TVMobj; out P: TVMobjI): Integer;
const
  msg = 'Routine QRPivot : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobj;
  tau : array of Double;
  jpvt : array of Integer;
  PW, PQ, PR : PDouble;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObj(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  SetLength(jpvt, n);       //all zero: every column is free to move
  Result := lpk_dgeqp3(LAPACK_ROW_MAJOR, m, n, PW, n, @jpvt[0], @tau[0]);
  R := TVMobj.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  Q := TVMobj.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_dorgqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
  P := TVMobjI.Create(n, 1);
  for j := 0 to n-1 do P[j, 0] := jpvt[j] - 1;   //LAPACK's are 1-based
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
  j : Integer;
begin
  ppQR(ToZM(A), True, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  P := TVMobjI.Create(A.Cols, 1);
  for j := 0 to A.Cols-1 do P[j, 0] := perm[j];
  Result := 0;
end;
{$ENDIF}

function QRPivot(const A: TVMobjS; out Q, R: TVMobjS; out P: TVMobjI): Integer;
const
  msg = 'Routine QRPivot : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobjS;
  tau : array of Single;
  jpvt : array of Integer;
  PW, PQ, PR : PSingle;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObjS(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  SetLength(jpvt, n);       //all zero: every column is free to move
  Result := lpk_sgeqp3(LAPACK_ROW_MAJOR, m, n, PW, n, @jpvt[0], @tau[0]);
  R := TVMobjS.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  Q := TVMobjS.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_sorgqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
  P := TVMobjI.Create(n, 1);
  for j := 0 to n-1 do P[j, 0] := jpvt[j] - 1;   //LAPACK's are 1-based
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
  j : Integer;
begin
  ppQR(ToZM(A), True, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  P := TVMobjI.Create(A.Cols, 1);
  for j := 0 to A.Cols-1 do P[j, 0] := perm[j];
  Result := 0;
end;
{$ENDIF}

function QRPivot(const A: TVMobjZ; out Q, R: TVMobjZ; out P: TVMobjI): Integer;
const
  msg = 'Routine QRPivot : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobjZ;
  tau : array of TComplex16;
  jpvt : array of Integer;
  PW, PQ, PR : PComplex16;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObjZ(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  SetLength(jpvt, n);       //all zero: every column is free to move
  Result := lpk_zgeqp3(LAPACK_ROW_MAJOR, m, n, PW, n, @jpvt[0], @tau[0]);
  R := TVMobjZ.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  Q := TVMobjZ.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_zungqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
  P := TVMobjI.Create(n, 1);
  for j := 0 to n-1 do P[j, 0] := jpvt[j] - 1;   //LAPACK's are 1-based
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
  j : Integer;
begin
  ppQR(ToZM(A), True, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  P := TVMobjI.Create(A.Cols, 1);
  for j := 0 to A.Cols-1 do P[j, 0] := perm[j];
  Result := 0;
end;
{$ENDIF}

function QRPivot(const A: TVMobjC; out Q, R: TVMobjC; out P: TVMobjI): Integer;
const
  msg = 'Routine QRPivot : ';
{$IFDEF USE_LAPACKE}
var
  m, n, k, i, j : Integer;
  W : TVMobjC;
  tau : array of TComplex8;
  jpvt : array of Integer;
  PW, PQ, PR : PComplex8;
begin
  m := A.Rows; n := A.Cols; k := Math.Min(m, n);
  W := CopyObjC(A);
  PW := W.DataPtr;
  SetLength(tau, k);
  SetLength(jpvt, n);       //all zero: every column is free to move
  Result := lpk_cgeqp3(LAPACK_ROW_MAJOR, m, n, PW, n, @jpvt[0], @tau[0]);
  R := TVMobjC.Create(k, n);
  PR := R.DataPtr;
  for i := 0 to k-1 do
    for j := i to n-1 do PR[i*n + j] := PW[i*n + j];
  Q := TVMobjC.Create(m, k);
  PQ := Q.DataPtr;
  for i := 0 to m-1 do
    for j := 0 to k-1 do PQ[i*k + j] := PW[i*n + j];
  if Result = 0 then
    Result := lpk_cungqr(LAPACK_ROW_MAJOR, m, k, k, PQ, k, @tau[0]);
  P := TVMobjI.Create(n, 1);
  for j := 0 to n-1 do P[j, 0] := jpvt[j] - 1;   //LAPACK's are 1-based
end;
{$ELSE}
var
  ZQ, ZR : TZM;
  perm : TIntArr;
  j : Integer;
begin
  ppQR(ToZM(A), True, ZQ, ZR, perm);
  FromZM(ZQ, Q);
  FromZM(ZR, R);
  P := TVMobjI.Create(A.Cols, 1);
  for j := 0 to A.Cols-1 do P[j, 0] := perm[j];
  Result := 0;
end;
{$ENDIF}

function EigSym(const A: TVMobj; out W: TVMobj; out V: TVMobj): Integer;
const
  msg = 'Routine EigSym : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  V := CopyObj(A);
  W := TVMobj.Create(n, 1);
  Result := lpk_dsyevd(LAPACK_ROW_MAJOR, 'V', 'L', n, V.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppEigHerm(ToZM(A), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigSym(const A: TVMobjS; out W: TVMobjS; out V: TVMobjS): Integer;
const
  msg = 'Routine EigSym : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  V := CopyObjS(A);
  W := TVMobjS.Create(n, 1);
  Result := lpk_ssyevd(LAPACK_ROW_MAJOR, 'V', 'L', n, V.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppEigHerm(ToZM(A), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigHerm(const A: TVMobjZ; out W: TVMobj; out V: TVMobjZ): Integer;
const
  msg = 'Routine EigHerm : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  V := CopyObjZ(A);
  W := TVMobj.Create(n, 1);
  Result := lpk_zheevd(LAPACK_ROW_MAJOR, 'V', 'L', n, V.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppEigHerm(ToZM(A), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigHerm(const A: TVMobjC; out W: TVMobjS; out V: TVMobjC): Integer;
const
  msg = 'Routine EigHerm : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  V := CopyObjC(A);
  W := TVMobjS.Create(n, 1);
  Result := lpk_cheevd(LAPACK_ROW_MAJOR, 'V', 'L', n, V.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppEigHerm(ToZM(A), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigValsSym(const A: TVMobj): TVMobj;
const
  msg = 'Routine EigValsSym : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  Wk : TVMobj;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  Wk := CopyObj(A);
  Result := TVMobj.Create(n, 1);
  info := lpk_dsyevd(LAPACK_ROW_MAJOR, 'N', 'L', n, Wk.DataPtr, n, Result.DataPtr);
  assert(info = 0, msg + 'LAPACKE_dsyevd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
  info : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  info := ppEigHerm(ToZM(A), WW, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(WW, Result);
end;
{$ENDIF}

function EigValsSym(const A: TVMobjS): TVMobjS;
const
  msg = 'Routine EigValsSym : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  Wk : TVMobjS;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  Wk := CopyObjS(A);
  Result := TVMobjS.Create(n, 1);
  info := lpk_ssyevd(LAPACK_ROW_MAJOR, 'N', 'L', n, Wk.DataPtr, n, Result.DataPtr);
  assert(info = 0, msg + 'LAPACKE_ssyevd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
  info : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  info := ppEigHerm(ToZM(A), WW, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(WW, Result);
end;
{$ENDIF}

function EigValsHerm(const A: TVMobjZ): TVMobj;
const
  msg = 'Routine EigValsHerm : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  Wk : TVMobjZ;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  Wk := CopyObjZ(A);
  Result := TVMobj.Create(n, 1);
  info := lpk_zheevd(LAPACK_ROW_MAJOR, 'N', 'L', n, Wk.DataPtr, n, Result.DataPtr);
  assert(info = 0, msg + 'LAPACKE_zheevd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
  info : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  info := ppEigHerm(ToZM(A), WW, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(WW, Result);
end;
{$ENDIF}

function EigValsHerm(const A: TVMobjC): TVMobjS;
const
  msg = 'Routine EigValsHerm : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  Wk : TVMobjC;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  Wk := CopyObjC(A);
  Result := TVMobjS.Create(n, 1);
  info := lpk_cheevd(LAPACK_ROW_MAJOR, 'N', 'L', n, Wk.DataPtr, n, Result.DataPtr);
  assert(info = 0, msg + 'LAPACKE_cheevd returned ' + IntToStr(info));
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
  info : Integer;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  info := ppEigHerm(ToZM(A), WW, ZV);
  assert(info = 0, msg + 'the Jacobi sweeps did not converge');
  FromDbl(WW, Result);
end;
{$ENDIF}

function EigSymGen(const A, B: TVMobj; out W: TVMobj; out V: TVMobj): Integer;
const
  msg = 'Routine EigSymGen : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  BB : TVMobj;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  V := CopyObj(A);
  BB := CopyObj(B);
  W := TVMobj.Create(n, 1);
  Result := lpk_dsygvd(LAPACK_ROW_MAJOR, 1, 'V', 'L', n, V.DataPtr, n, BB.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  Result := ppEigHermGen(ToZM(A), ToZM(B), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigSymGen(const A, B: TVMobjS; out W: TVMobjS; out V: TVMobjS): Integer;
const
  msg = 'Routine EigSymGen : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  BB : TVMobjS;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  V := CopyObjS(A);
  BB := CopyObjS(B);
  W := TVMobjS.Create(n, 1);
  Result := lpk_ssygvd(LAPACK_ROW_MAJOR, 1, 'V', 'L', n, V.DataPtr, n, BB.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  Result := ppEigHermGen(ToZM(A), ToZM(B), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigHermGen(const A, B: TVMobjZ; out W: TVMobj; out V: TVMobjZ): Integer;
const
  msg = 'Routine EigHermGen : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  BB : TVMobjZ;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  V := CopyObjZ(A);
  BB := CopyObjZ(B);
  W := TVMobj.Create(n, 1);
  Result := lpk_zhegvd(LAPACK_ROW_MAJOR, 1, 'V', 'L', n, V.DataPtr, n, BB.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  Result := ppEigHermGen(ToZM(A), ToZM(B), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function EigHermGen(const A, B: TVMobjC; out W: TVMobjS; out V: TVMobjC): Integer;
const
  msg = 'Routine EigHermGen : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  BB : TVMobjC;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  V := CopyObjC(A);
  BB := CopyObjC(B);
  W := TVMobjS.Create(n, 1);
  Result := lpk_chegvd(LAPACK_ROW_MAJOR, 1, 'V', 'L', n, V.DataPtr, n, BB.DataPtr, n, W.DataPtr);
end;
{$ELSE}
var
  ZV : TZM;
  WW : TDblArr;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  Result := ppEigHermGen(ToZM(A), ToZM(B), WW, ZV);
  FromZM(ZV, V);
  FromDbl(WW, W);
end;
{$ENDIF}

function Eig(const A: TVMobjZ; out W, V: TVMobjZ): Integer;
const
  msg = 'Routine Eig : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  Wk : TVMobjZ;
  dummy : array[0..0] of TComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  Wk := CopyObjZ(A);
  W := TVMobjZ.Create(n, 1);
  V := TVMobjZ.Create(n, n);
  Result := lpk_zgeev(LAPACK_ROW_MAJOR, 'N', 'V', n, Wk.DataPtr, n, W.DataPtr, @dummy[0], 1, V.DataPtr, n);
end;
{$ELSE}
var
  n : Integer;
  ZV, ZW : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  ZW := ZMNew(n, 1);
  Result := ppEigGeneral(ToZM(A), ZW.a, ZV);
  FromZM(ZW, W);
  FromZM(ZV, V);
end;
{$ENDIF}

function Eig(const A: TVMobjC; out W, V: TVMobjC): Integer;
const
  msg = 'Routine Eig : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  Wk : TVMobjC;
  dummy : array[0..0] of TComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  Wk := CopyObjC(A);
  W := TVMobjC.Create(n, 1);
  V := TVMobjC.Create(n, n);
  Result := lpk_cgeev(LAPACK_ROW_MAJOR, 'N', 'V', n, Wk.DataPtr, n, W.DataPtr, @dummy[0], 1, V.DataPtr, n);
end;
{$ELSE}
var
  n : Integer;
  ZV, ZW : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  ZW := ZMNew(n, 1);
  Result := ppEigGeneral(ToZM(A), ZW.a, ZV);
  FromZM(ZW, W);
  FromZM(ZV, V);
end;
{$ENDIF}

function EigGen(const A, B: TVMobj; out Alpha, Beta, V: TVMobjZ): Integer;
const
  msg = 'Routine EigGen : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  WA, WB : TVMobj;
  ar, ai, be, vr : array of Double;
  dummy : array[0..0] of Double;
  PA, PB, PV : PComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  WA := CopyObj(A); WB := CopyObj(B);
  SetLength(ar, n); SetLength(ai, n); SetLength(be, n); SetLength(vr, n*n);
  Result := lpk_dggev(LAPACK_ROW_MAJOR, 'N', 'V', n, WA.DataPtr, n, WB.DataPtr, n, @ar[0], @ai[0], @be[0],
    @dummy[0], 1, @vr[0], n);
  Alpha := TVMobjZ.Create(n, 1);
  Beta := TVMobjZ.Create(n, 1);
  V := TVMobjZ.Create(n, n);
  PA := Alpha.DataPtr; PB := Beta.DataPtr; PV := V.DataPtr;
  for j := 0 to n-1 do begin
    PA[j].re := ar[j]; PA[j].im := ai[j];
    PB[j].re := be[j]; PB[j].im := 0;
  end;
  //a complex pair occupies two real columns: real part, then imaginary part
  j := 0;
  while j < n do begin
    if (ai[j] = 0) or (j = n-1) then begin
      for i := 0 to n-1 do begin
        PV[i*n + j].re := vr[i*n + j]; PV[i*n + j].im := 0;
      end;
      Inc(j);
    end
    else begin
      for i := 0 to n-1 do begin
        PV[i*n + j].re := vr[i*n + j];     PV[i*n + j].im := vr[i*n + j + 1];
        PV[i*n + j + 1].re := vr[i*n + j]; PV[i*n + j + 1].im := -vr[i*n + j + 1];
      end;
      Inc(j, 2);
    end;
  end;
end;
{$ELSE}
var
  n, j : Integer;
  ZA, ZV, ZW, ZBeta : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  //no QZ iteration here: the standard problem for inv(B) A, so B must be
  //non-singular, and every Beta is 1
  ZA := ToZM(A);
  ZW := ZMNew(n, 1);
  ZBeta := ZMNew(n, 1);
  ZV := ZMNew(n, n);
  Result := ppSolve(ToZM(B), ZA);
  if Result = 0 then begin
    Result := ppEigGeneral(ZA, ZW.a, ZV);
    for j := 0 to n-1 do ZBeta.a[j].re := 1;
  end;
  FromZM(ZW, Alpha);
  FromZM(ZBeta, Beta);
  FromZM(ZV, V);
end;
{$ENDIF}

function EigGen(const A, B: TVMobjS; out Alpha, Beta, V: TVMobjC): Integer;
const
  msg = 'Routine EigGen : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  WA, WB : TVMobjS;
  ar, ai, be, vr : array of Single;
  dummy : array[0..0] of Single;
  PA, PB, PV : PComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  WA := CopyObjS(A); WB := CopyObjS(B);
  SetLength(ar, n); SetLength(ai, n); SetLength(be, n); SetLength(vr, n*n);
  Result := lpk_sggev(LAPACK_ROW_MAJOR, 'N', 'V', n, WA.DataPtr, n, WB.DataPtr, n, @ar[0], @ai[0], @be[0],
    @dummy[0], 1, @vr[0], n);
  Alpha := TVMobjC.Create(n, 1);
  Beta := TVMobjC.Create(n, 1);
  V := TVMobjC.Create(n, n);
  PA := Alpha.DataPtr; PB := Beta.DataPtr; PV := V.DataPtr;
  for j := 0 to n-1 do begin
    PA[j].re := ar[j]; PA[j].im := ai[j];
    PB[j].re := be[j]; PB[j].im := 0;
  end;
  //a complex pair occupies two real columns: real part, then imaginary part
  j := 0;
  while j < n do begin
    if (ai[j] = 0) or (j = n-1) then begin
      for i := 0 to n-1 do begin
        PV[i*n + j].re := vr[i*n + j]; PV[i*n + j].im := 0;
      end;
      Inc(j);
    end
    else begin
      for i := 0 to n-1 do begin
        PV[i*n + j].re := vr[i*n + j];     PV[i*n + j].im := vr[i*n + j + 1];
        PV[i*n + j + 1].re := vr[i*n + j]; PV[i*n + j + 1].im := -vr[i*n + j + 1];
      end;
      Inc(j, 2);
    end;
  end;
end;
{$ELSE}
var
  n, j : Integer;
  ZA, ZV, ZW, ZBeta : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  //no QZ iteration here: the standard problem for inv(B) A, so B must be
  //non-singular, and every Beta is 1
  ZA := ToZM(A);
  ZW := ZMNew(n, 1);
  ZBeta := ZMNew(n, 1);
  ZV := ZMNew(n, n);
  Result := ppSolve(ToZM(B), ZA);
  if Result = 0 then begin
    Result := ppEigGeneral(ZA, ZW.a, ZV);
    for j := 0 to n-1 do ZBeta.a[j].re := 1;
  end;
  FromZM(ZW, Alpha);
  FromZM(ZBeta, Beta);
  FromZM(ZV, V);
end;
{$ENDIF}

function EigGen(const A, B: TVMobjZ; out Alpha, Beta, V: TVMobjZ): Integer;
const
  msg = 'Routine EigGen : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  WA, WB : TVMobjZ;
  dummy : array[0..0] of TComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  WA := CopyObjZ(A); WB := CopyObjZ(B);
  Alpha := TVMobjZ.Create(n, 1);
  Beta := TVMobjZ.Create(n, 1);
  V := TVMobjZ.Create(n, n);
  Result := lpk_zggev(LAPACK_ROW_MAJOR, 'N', 'V', n, WA.DataPtr, n, WB.DataPtr, n, Alpha.DataPtr, Beta.DataPtr,
    @dummy[0], 1, V.DataPtr, n);
end;
{$ELSE}
var
  n, j : Integer;
  ZA, ZV, ZW, ZBeta : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  //no QZ iteration here: the standard problem for inv(B) A, so B must be
  //non-singular, and every Beta is 1
  ZA := ToZM(A);
  ZW := ZMNew(n, 1);
  ZBeta := ZMNew(n, 1);
  ZV := ZMNew(n, n);
  Result := ppSolve(ToZM(B), ZA);
  if Result = 0 then begin
    Result := ppEigGeneral(ZA, ZW.a, ZV);
    for j := 0 to n-1 do ZBeta.a[j].re := 1;
  end;
  FromZM(ZW, Alpha);
  FromZM(ZBeta, Beta);
  FromZM(ZV, V);
end;
{$ENDIF}

function EigGen(const A, B: TVMobjC; out Alpha, Beta, V: TVMobjC): Integer;
const
  msg = 'Routine EigGen : ';
{$IFDEF USE_LAPACKE}
var
  n : Integer;
  WA, WB : TVMobjC;
  dummy : array[0..0] of TComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  WA := CopyObjC(A); WB := CopyObjC(B);
  Alpha := TVMobjC.Create(n, 1);
  Beta := TVMobjC.Create(n, 1);
  V := TVMobjC.Create(n, n);
  Result := lpk_cggev(LAPACK_ROW_MAJOR, 'N', 'V', n, WA.DataPtr, n, WB.DataPtr, n, Alpha.DataPtr, Beta.DataPtr,
    @dummy[0], 1, V.DataPtr, n);
end;
{$ELSE}
var
  n, j : Integer;
  ZA, ZV, ZW, ZBeta : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  assert((B.Rows = A.Rows) and (B.Cols = A.Cols), msg + 'Matrix A and B must have the same dimensions');
  n := A.Rows;
  //no QZ iteration here: the standard problem for inv(B) A, so B must be
  //non-singular, and every Beta is 1
  ZA := ToZM(A);
  ZW := ZMNew(n, 1);
  ZBeta := ZMNew(n, 1);
  ZV := ZMNew(n, n);
  Result := ppSolve(ToZM(B), ZA);
  if Result = 0 then begin
    Result := ppEigGeneral(ZA, ZW.a, ZV);
    for j := 0 to n-1 do ZBeta.a[j].re := 1;
  end;
  FromZM(ZW, Alpha);
  FromZM(ZBeta, Beta);
  FromZM(ZV, V);
end;
{$ENDIF}

function Schur(const A: TVMobj; out T, Z: TVMobj): Integer;
const
  msg = 'Routine Schur : ';
{$IFDEF USE_LAPACKE}
var
  n, sdim : Integer;
  wr, wi : array of Double;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  T := CopyObj(A);
  Z := TVMobj.Create(n, n);
  sdim := 0;
  SetLength(wr, n); SetLength(wi, n);
  Result := lpk_dgees(LAPACK_ROW_MAJOR, 'V', 'N', nil, n, T.DataPtr, n, @sdim, @wr[0], @wi[0], Z.DataPtr, n);
end;
{$ELSE}
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  //the real Schur form (quasi-triangular T, real Z) needs the double-shift
  //QR iteration, which the plain-Pascal core does not have; the complex
  //types' Schur works without LAPACKE
  assert(False, msg + 'the real Schur form needs LAPACKE; promote A to complex and use the complex Schur');
  T := CopyObj(A);
  Z := CopyObj(A);
  Result := -1;
end;
{$ENDIF}

function Schur(const A: TVMobjS; out T, Z: TVMobjS): Integer;
const
  msg = 'Routine Schur : ';
{$IFDEF USE_LAPACKE}
var
  n, sdim : Integer;
  wr, wi : array of Single;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  T := CopyObjS(A);
  Z := TVMobjS.Create(n, n);
  sdim := 0;
  SetLength(wr, n); SetLength(wi, n);
  Result := lpk_sgees(LAPACK_ROW_MAJOR, 'V', 'N', nil, n, T.DataPtr, n, @sdim, @wr[0], @wi[0], Z.DataPtr, n);
end;
{$ELSE}
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  //the real Schur form (quasi-triangular T, real Z) needs the double-shift
  //QR iteration, which the plain-Pascal core does not have; the complex
  //types' Schur works without LAPACKE
  assert(False, msg + 'the real Schur form needs LAPACKE; promote A to complex and use the complex Schur');
  T := CopyObjS(A);
  Z := CopyObjS(A);
  Result := -1;
end;
{$ENDIF}

function Schur(const A: TVMobjZ; out T, Z: TVMobjZ): Integer;
const
  msg = 'Routine Schur : ';
{$IFDEF USE_LAPACKE}
var
  n, sdim : Integer;
  w : array of TComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  T := CopyObjZ(A);
  Z := TVMobjZ.Create(n, n);
  sdim := 0;
  SetLength(w, n);
  Result := lpk_zgees(LAPACK_ROW_MAJOR, 'V', 'N', nil, n, T.DataPtr, n, @sdim, @w[0], Z.DataPtr, n);
end;
{$ELSE}
var
  ZT, ZZ : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppSchur(ToZM(A), ZT, ZZ);
  FromZM(ZT, T);
  FromZM(ZZ, Z);
end;
{$ENDIF}

function Schur(const A: TVMobjC; out T, Z: TVMobjC): Integer;
const
  msg = 'Routine Schur : ';
{$IFDEF USE_LAPACKE}
var
  n, sdim : Integer;
  w : array of TComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  T := CopyObjC(A);
  Z := TVMobjC.Create(n, n);
  sdim := 0;
  SetLength(w, n);
  Result := lpk_cgees(LAPACK_ROW_MAJOR, 'V', 'N', nil, n, T.DataPtr, n, @sdim, @w[0], Z.DataPtr, n);
end;
{$ELSE}
var
  ZT, ZZ : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppSchur(ToZM(A), ZT, ZZ);
  FromZM(ZT, T);
  FromZM(ZZ, Z);
end;
{$ENDIF}

function Hessenberg(const A: TVMobj; out H, Q: TVMobj): Integer;
const
  msg = 'Routine Hessenberg : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  tau : array of Double;
  P : PDouble;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  H := CopyObj(A);
  P := H.DataPtr;
  SetLength(tau, Math.Max(1, n-1));
  Result := lpk_dgehrd(LAPACK_ROW_MAJOR, n, 1, n, P, n, @tau[0]);
  Q := CopyObj(H);
  if Result = 0 then
    Result := lpk_dorghr(LAPACK_ROW_MAJOR, n, 1, n, Q.DataPtr, n, @tau[0]);
  for i := 2 to n-1 do
    for j := 0 to i-2 do FillChar(P[i*n + j], SizeOf(Double), 0);
end;
{$ELSE}
var
  ZH, ZQ : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  ppHessenberg(ToZM(A), ZH, ZQ);
  FromZM(ZH, H);
  FromZM(ZQ, Q);
  Result := 0;
end;
{$ENDIF}

function Hessenberg(const A: TVMobjS; out H, Q: TVMobjS): Integer;
const
  msg = 'Routine Hessenberg : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  tau : array of Single;
  P : PSingle;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  H := CopyObjS(A);
  P := H.DataPtr;
  SetLength(tau, Math.Max(1, n-1));
  Result := lpk_sgehrd(LAPACK_ROW_MAJOR, n, 1, n, P, n, @tau[0]);
  Q := CopyObjS(H);
  if Result = 0 then
    Result := lpk_sorghr(LAPACK_ROW_MAJOR, n, 1, n, Q.DataPtr, n, @tau[0]);
  for i := 2 to n-1 do
    for j := 0 to i-2 do FillChar(P[i*n + j], SizeOf(Single), 0);
end;
{$ELSE}
var
  ZH, ZQ : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  ppHessenberg(ToZM(A), ZH, ZQ);
  FromZM(ZH, H);
  FromZM(ZQ, Q);
  Result := 0;
end;
{$ENDIF}

function Hessenberg(const A: TVMobjZ; out H, Q: TVMobjZ): Integer;
const
  msg = 'Routine Hessenberg : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  tau : array of TComplex16;
  P : PComplex16;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  H := CopyObjZ(A);
  P := H.DataPtr;
  SetLength(tau, Math.Max(1, n-1));
  Result := lpk_zgehrd(LAPACK_ROW_MAJOR, n, 1, n, P, n, @tau[0]);
  Q := CopyObjZ(H);
  if Result = 0 then
    Result := lpk_zunghr(LAPACK_ROW_MAJOR, n, 1, n, Q.DataPtr, n, @tau[0]);
  for i := 2 to n-1 do
    for j := 0 to i-2 do FillChar(P[i*n + j], SizeOf(TComplex16), 0);
end;
{$ELSE}
var
  ZH, ZQ : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  ppHessenberg(ToZM(A), ZH, ZQ);
  FromZM(ZH, H);
  FromZM(ZQ, Q);
  Result := 0;
end;
{$ENDIF}

function Hessenberg(const A: TVMobjC; out H, Q: TVMobjC): Integer;
const
  msg = 'Routine Hessenberg : ';
{$IFDEF USE_LAPACKE}
var
  n, i, j : Integer;
  tau : array of TComplex8;
  P : PComplex8;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  H := CopyObjC(A);
  P := H.DataPtr;
  SetLength(tau, Math.Max(1, n-1));
  Result := lpk_cgehrd(LAPACK_ROW_MAJOR, n, 1, n, P, n, @tau[0]);
  Q := CopyObjC(H);
  if Result = 0 then
    Result := lpk_cunghr(LAPACK_ROW_MAJOR, n, 1, n, Q.DataPtr, n, @tau[0]);
  for i := 2 to n-1 do
    for j := 0 to i-2 do FillChar(P[i*n + j], SizeOf(TComplex8), 0);
end;
{$ELSE}
var
  ZH, ZQ : TZM;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  ppHessenberg(ToZM(A), ZH, ZQ);
  FromZM(ZH, H);
  FromZM(ZQ, Q);
  Result := 0;
end;
{$ENDIF}

function RCond(const A: TVMobj): Double;
const
  msg = 'Routine RCond : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  W : TVMobj;
  ipiv : array of Integer;
  anorm, rc : Double;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  anorm := lpk_dlange(LAPACK_ROW_MAJOR, '1', n, n, A.DataPtr, n);
  W := CopyObj(A);
  SetLength(ipiv, n);
  info := lpk_dgetrf(LAPACK_ROW_MAJOR, n, n, W.DataPtr, n, @ipiv[0]);
  assert(info >= 0, msg + 'LAPACKE_dgetrf returned ' + IntToStr(info));
  if info > 0 then Exit(0);            //exactly singular
  rc := 0;
  info := lpk_dgecon(LAPACK_ROW_MAJOR, '1', n, W.DataPtr, n, anorm, @rc);
  assert(info = 0, msg + 'LAPACKE_dgecon returned ' + IntToStr(info));
  Result := rc;
end;
{$ELSE}
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppRCond(ToZM(A));
end;
{$ENDIF}

function RCond(const A: TVMobjS): Single;
const
  msg = 'Routine RCond : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  W : TVMobjS;
  ipiv : array of Integer;
  anorm, rc : Single;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  anorm := lpk_slange(LAPACK_ROW_MAJOR, '1', n, n, A.DataPtr, n);
  W := CopyObjS(A);
  SetLength(ipiv, n);
  info := lpk_sgetrf(LAPACK_ROW_MAJOR, n, n, W.DataPtr, n, @ipiv[0]);
  assert(info >= 0, msg + 'LAPACKE_sgetrf returned ' + IntToStr(info));
  if info > 0 then Exit(0);            //exactly singular
  rc := 0;
  info := lpk_sgecon(LAPACK_ROW_MAJOR, '1', n, W.DataPtr, n, anorm, @rc);
  assert(info = 0, msg + 'LAPACKE_sgecon returned ' + IntToStr(info));
  Result := rc;
end;
{$ELSE}
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppRCond(ToZM(A));
end;
{$ENDIF}

function RCond(const A: TVMobjZ): Double;
const
  msg = 'Routine RCond : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  W : TVMobjZ;
  ipiv : array of Integer;
  anorm, rc : Double;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  anorm := lpk_zlange(LAPACK_ROW_MAJOR, '1', n, n, A.DataPtr, n);
  W := CopyObjZ(A);
  SetLength(ipiv, n);
  info := lpk_zgetrf(LAPACK_ROW_MAJOR, n, n, W.DataPtr, n, @ipiv[0]);
  assert(info >= 0, msg + 'LAPACKE_zgetrf returned ' + IntToStr(info));
  if info > 0 then Exit(0);            //exactly singular
  rc := 0;
  info := lpk_zgecon(LAPACK_ROW_MAJOR, '1', n, W.DataPtr, n, anorm, @rc);
  assert(info = 0, msg + 'LAPACKE_zgecon returned ' + IntToStr(info));
  Result := rc;
end;
{$ELSE}
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppRCond(ToZM(A));
end;
{$ENDIF}

function RCond(const A: TVMobjC): Single;
const
  msg = 'Routine RCond : ';
{$IFDEF USE_LAPACKE}
var
  n, info : Integer;
  W : TVMobjC;
  ipiv : array of Integer;
  anorm, rc : Single;
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  n := A.Rows;
  anorm := lpk_clange(LAPACK_ROW_MAJOR, '1', n, n, A.DataPtr, n);
  W := CopyObjC(A);
  SetLength(ipiv, n);
  info := lpk_cgetrf(LAPACK_ROW_MAJOR, n, n, W.DataPtr, n, @ipiv[0]);
  assert(info >= 0, msg + 'LAPACKE_cgetrf returned ' + IntToStr(info));
  if info > 0 then Exit(0);            //exactly singular
  rc := 0;
  info := lpk_cgecon(LAPACK_ROW_MAJOR, '1', n, W.DataPtr, n, anorm, @rc);
  assert(info = 0, msg + 'LAPACKE_cgecon returned ' + IntToStr(info));
  Result := rc;
end;
{$ELSE}
begin
  assert(A.Rows = A.Cols, msg + 'Matrix A must be square');
  Result := ppRCond(ToZM(A));
end;
{$ENDIF}

function Norm1(const A: TVMobj): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_dlange(LAPACK_ROW_MAJOR, '1', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNorm1(ToZM(A));
  {$ENDIF}
end;

function NormInf(const A: TVMobj): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_dlange(LAPACK_ROW_MAJOR, 'I', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormInf(ToZM(A));
  {$ENDIF}
end;

function NormFro(const A: TVMobj): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_dlange(LAPACK_ROW_MAJOR, 'F', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormFro(ToZM(A));
  {$ENDIF}
end;

function NormMax(const A: TVMobj): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_dlange(LAPACK_ROW_MAJOR, 'M', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormMax(ToZM(A));
  {$ENDIF}
end;

function Norm1(const A: TVMobjS): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_slange(LAPACK_ROW_MAJOR, '1', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNorm1(ToZM(A));
  {$ENDIF}
end;

function NormInf(const A: TVMobjS): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_slange(LAPACK_ROW_MAJOR, 'I', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormInf(ToZM(A));
  {$ENDIF}
end;

function NormFro(const A: TVMobjS): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_slange(LAPACK_ROW_MAJOR, 'F', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormFro(ToZM(A));
  {$ENDIF}
end;

function NormMax(const A: TVMobjS): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_slange(LAPACK_ROW_MAJOR, 'M', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormMax(ToZM(A));
  {$ENDIF}
end;

function Norm1(const A: TVMobjZ): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_zlange(LAPACK_ROW_MAJOR, '1', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNorm1(ToZM(A));
  {$ENDIF}
end;

function NormInf(const A: TVMobjZ): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_zlange(LAPACK_ROW_MAJOR, 'I', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormInf(ToZM(A));
  {$ENDIF}
end;

function NormFro(const A: TVMobjZ): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_zlange(LAPACK_ROW_MAJOR, 'F', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormFro(ToZM(A));
  {$ENDIF}
end;

function NormMax(const A: TVMobjZ): Double;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_zlange(LAPACK_ROW_MAJOR, 'M', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormMax(ToZM(A));
  {$ENDIF}
end;

function Norm1(const A: TVMobjC): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_clange(LAPACK_ROW_MAJOR, '1', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNorm1(ToZM(A));
  {$ENDIF}
end;

function NormInf(const A: TVMobjC): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_clange(LAPACK_ROW_MAJOR, 'I', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormInf(ToZM(A));
  {$ENDIF}
end;

function NormFro(const A: TVMobjC): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_clange(LAPACK_ROW_MAJOR, 'F', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormFro(ToZM(A));
  {$ENDIF}
end;

function NormMax(const A: TVMobjC): Single;
begin
  {$IFDEF USE_LAPACKE}
  Result := lpk_clange(LAPACK_ROW_MAJOR, 'M', A.Rows, A.Cols, A.DataPtr, A.Cols);
  {$ELSE}
  Result := ZMNormMax(ToZM(A));
  {$ENDIF}
end;

{$IFDEF USE_LAPACKE}
  {$IF DEFINED(UNIX) AND DEFINED(HAVE_MKL)}
  {$ELSE}
initialization
  LoadLapackFunctions;
  {$ENDIF}
{$ENDIF}

end.
