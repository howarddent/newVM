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

unit AccelLAPACKE;

{ The LAPACKE C interface (row-major, workspace handled for the caller), in
  Pascal, over Apple Accelerate's new LAPACK - so that newVMlapack.pas and
  the four TVMobj* units run their library bodies on a Mac exactly as they
  do over MKL or ArmPL, with no change to any call site.

  Accelerate ships no LAPACKE. What it ships since macOS 13.3 is LAPACK
  3.9+ with the plain Fortran interface (column-major, every argument by
  pointer), exported as "<routine>$NEWLAPACK" (LP64) beside the legacy
  CLAPACK symbols ("dgesdd_"). The legacy ones are LAPACK 3.2-era and
  return REAL functions as double (the f2c convention); the $NEWLAPACK ones
  return float, take no hidden string lengths, and are what Apple's
  headers bind under ACCELERATE_NEW_LAPACK. Both points matter: see
  newvmconfigure.lpr's IsTwoLevelDylib for what the f2c convention did to
  ArmPL inside newVM.

  Each L_xxx below is reference LAPACKE's LAPACKE_xxx (+ _work) for both
  layouts: row-major arguments are converted to column-major copies (the
  same matrix, other storage order - not a transpose of the matrix, so
  uplo/trans keep their meaning), the workspace is queried (lwork = -1) and
  allocated, the Fortran routine is called, and outputs are converted back.
  Column-major callers are passed straight through. Two routines need no
  copy: ?lange and ?laset work on the row-major array as column-major A^T.
  The conversions are O(n^2) against the routines' O(n^3).

  No argument checking beyond what LAPACK itself does (its info < 0), as
  newVM validates shapes before every call. A failed allocation raises
  EOutOfMemory rather than returning LAPACKE's -1010.

  Routines are resolved at run time (LoadLibrary on the Accelerate
  framework, like cblas.pas), so a program built here still starts on a
  Mac older than 13.3; AccelLapackeProc then returns nil.

  This file is generated: the L_xxx bodies come from one template per
  routine family, expanded for s/d/c/z. When adding a routine, copy the
  nearest family's body by hand and add it to LoadAll/Loaded/Shim. }

{$mode objfpc}{$H+}

interface

{ The shim for LAPACKE routine Name ('LAPACKE_dgesdd'), with LAPACKE's own
  signature and cdecl, or nil if this file has none or Accelerate lacks the
  routine. }
function AccelLapackeProc(const Name: AnsiString): Pointer;

{ True when Accelerate's new LAPACK loaded (macOS 13.3+). }
function AccelLapackAvailable: Boolean;

implementation

uses
  SysUtils, Math, DynLibs;

type
  // Layout-identical to cblas/oneapi's TComplex8/TComplex16.
  TCplx8 = record re, im: Single; end;
  TCplx16 = record re, im: Double; end;
  PCplx8 = ^TCplx8;
  PCplx16 = ^TCplx16;

const
  ROW_MAJOR = 101;
  AcceleratePath = '/System/Library/Frameworks/Accelerate.framework/Accelerate';


var
  f_sgesv: procedure(n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_dgesv: procedure(n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_cgesv: procedure(n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_zgesv: procedure(n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_sgetrf: procedure(m, n, a, lda, ipiv, info: Pointer); cdecl;
  f_dgetrf: procedure(m, n, a, lda, ipiv, info: Pointer); cdecl;
  f_cgetrf: procedure(m, n, a, lda, ipiv, info: Pointer); cdecl;
  f_zgetrf: procedure(m, n, a, lda, ipiv, info: Pointer); cdecl;
  f_sgetri: procedure(n, a, lda, ipiv, work, lwork, info: Pointer); cdecl;
  f_dgetri: procedure(n, a, lda, ipiv, work, lwork, info: Pointer); cdecl;
  f_cgetri: procedure(n, a, lda, ipiv, work, lwork, info: Pointer); cdecl;
  f_zgetri: procedure(n, a, lda, ipiv, work, lwork, info: Pointer); cdecl;
  f_sgetrs: procedure(trans, n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_dgetrs: procedure(trans, n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_cgetrs: procedure(trans, n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_zgetrs: procedure(trans, n, nrhs, a, lda, ipiv, b, ldb, info: Pointer); cdecl;
  f_slaset: procedure(uplo, m, n, alpha, beta, a, lda: Pointer); cdecl;
  f_dlaset: procedure(uplo, m, n, alpha, beta, a, lda: Pointer); cdecl;
  f_claset: procedure(uplo, m, n, alpha, beta, a, lda: Pointer); cdecl;
  f_zlaset: procedure(uplo, m, n, alpha, beta, a, lda: Pointer); cdecl;
  f_spotrf: procedure(uplo, n, a, lda, info: Pointer); cdecl;
  f_dpotrf: procedure(uplo, n, a, lda, info: Pointer); cdecl;
  f_cpotrf: procedure(uplo, n, a, lda, info: Pointer); cdecl;
  f_zpotrf: procedure(uplo, n, a, lda, info: Pointer); cdecl;
  f_spotrs: procedure(uplo, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_dpotrs: procedure(uplo, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_cpotrs: procedure(uplo, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_zpotrs: procedure(uplo, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_ssysv: procedure(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info: Pointer); cdecl;
  f_dsysv: procedure(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info: Pointer); cdecl;
  f_chesv: procedure(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info: Pointer); cdecl;
  f_zhesv: procedure(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info: Pointer); cdecl;
  f_sgtsv: procedure(n, nrhs, dl, d, du, b, ldb, info: Pointer); cdecl;
  f_dgtsv: procedure(n, nrhs, dl, d, du, b, ldb, info: Pointer); cdecl;
  f_cgtsv: procedure(n, nrhs, dl, d, du, b, ldb, info: Pointer); cdecl;
  f_zgtsv: procedure(n, nrhs, dl, d, du, b, ldb, info: Pointer); cdecl;
  f_sgbsv: procedure(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info: Pointer); cdecl;
  f_dgbsv: procedure(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info: Pointer); cdecl;
  f_cgbsv: procedure(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info: Pointer); cdecl;
  f_zgbsv: procedure(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info: Pointer); cdecl;
  f_strtrs: procedure(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_dtrtrs: procedure(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_ctrtrs: procedure(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_ztrtrs: procedure(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info: Pointer); cdecl;
  f_dtrtri: procedure(uplo, diag, n, a, lda, info: Pointer); cdecl;
  f_sgels: procedure(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info: Pointer); cdecl;
  f_dgels: procedure(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info: Pointer); cdecl;
  f_cgels: procedure(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info: Pointer); cdecl;
  f_zgels: procedure(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info: Pointer); cdecl;
  f_sgelsd: procedure(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info: Pointer); cdecl;
  f_dgelsd: procedure(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info: Pointer); cdecl;
  f_cgelsd: procedure(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, iwork, info: Pointer); cdecl;
  f_zgelsd: procedure(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, iwork, info: Pointer); cdecl;
  f_sgeqrf: procedure(m, n, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_dgeqrf: procedure(m, n, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_cgeqrf: procedure(m, n, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_zgeqrf: procedure(m, n, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_sorgqr: procedure(m, n, k, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_dorgqr: procedure(m, n, k, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_cungqr: procedure(m, n, k, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_zungqr: procedure(m, n, k, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_sgehrd: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_dgehrd: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_cgehrd: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_zgehrd: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_sorghr: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_dorghr: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_cunghr: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_zunghr: procedure(n, ilo, ihi, a, lda, tau, work, lwork, info: Pointer); cdecl;
  f_sgeqp3: procedure(m, n, a, lda, jpvt, tau, work, lwork, info: Pointer); cdecl;
  f_dgeqp3: procedure(m, n, a, lda, jpvt, tau, work, lwork, info: Pointer); cdecl;
  f_cgeqp3: procedure(m, n, a, lda, jpvt, tau, work, lwork, rwork, info: Pointer); cdecl;
  f_zgeqp3: procedure(m, n, a, lda, jpvt, tau, work, lwork, rwork, info: Pointer); cdecl;
  f_dormqr: procedure(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info: Pointer); cdecl;
  f_dsyev: procedure(jobz, uplo, n, a, lda, w, work, lwork, info: Pointer); cdecl;
  f_ssyevd: procedure(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info: Pointer); cdecl;
  f_dsyevd: procedure(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info: Pointer); cdecl;
  f_cheevd: procedure(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info: Pointer); cdecl;
  f_zheevd: procedure(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info: Pointer); cdecl;
  f_ssygvd: procedure(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info: Pointer); cdecl;
  f_dsygvd: procedure(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info: Pointer); cdecl;
  f_chegvd: procedure(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info: Pointer); cdecl;
  f_zhegvd: procedure(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info: Pointer); cdecl;
  f_sgeev: procedure(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info: Pointer); cdecl;
  f_dgeev: procedure(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info: Pointer); cdecl;
  f_cgeev: procedure(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info: Pointer); cdecl;
  f_zgeev: procedure(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info: Pointer); cdecl;
  f_sggev: procedure(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info: Pointer); cdecl;
  f_dggev: procedure(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info: Pointer); cdecl;
  f_cggev: procedure(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info: Pointer); cdecl;
  f_zggev: procedure(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info: Pointer); cdecl;
  f_sgees: procedure(jobvs, sort, select, n, a, lda, sdim, wr, wi, vs, ldvs, work, lwork, bwork, info: Pointer); cdecl;
  f_dgees: procedure(jobvs, sort, select, n, a, lda, sdim, wr, wi, vs, ldvs, work, lwork, bwork, info: Pointer); cdecl;
  f_cgees: procedure(jobvs, sort, select, n, a, lda, sdim, w, vs, ldvs, work, lwork, rwork, bwork, info: Pointer); cdecl;
  f_zgees: procedure(jobvs, sort, select, n, a, lda, sdim, w, vs, ldvs, work, lwork, rwork, bwork, info: Pointer); cdecl;
  f_sgesdd: procedure(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info: Pointer); cdecl;
  f_dgesdd: procedure(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info: Pointer); cdecl;
  f_cgesdd: procedure(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info: Pointer); cdecl;
  f_zgesdd: procedure(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info: Pointer); cdecl;
  f_sgecon: procedure(norm, n, a, lda, anorm, rcond, work, iwork, info: Pointer); cdecl;
  f_dgecon: procedure(norm, n, a, lda, anorm, rcond, work, iwork, info: Pointer); cdecl;
  f_cgecon: procedure(norm, n, a, lda, anorm, rcond, work, rwork, info: Pointer); cdecl;
  f_zgecon: procedure(norm, n, a, lda, anorm, rcond, work, rwork, info: Pointer); cdecl;
  f_slange: function(norm, m, n, a, lda, work: Pointer): Single; cdecl;
  f_dlange: function(norm, m, n, a, lda, work: Pointer): Double; cdecl;
  f_clange: function(norm, m, n, a, lda, work: Pointer): Single; cdecl;
  f_zlange: function(norm, m, n, a, lda, work: Pointer): Double; cdecl;

var
  // Stands in for an array LAPACK will not reference (job = 'N', or a
  // zero-sized matrix), so no routine is ever handed nil.
  Dummy: array[0..7] of TCplx16;

{ Row-major Src (Rows x Cols, leading dimension LdSrc) into column-major
  Dst (leading dimension LdDst): the same matrix, other storage order. }
procedure RowToCol(Src: Pointer; Rows, Cols, LdSrc: Integer; Dst: Pointer; LdDst: Integer; ES: Integer);
var
  i, j: Integer;
begin
  case ES of
    4:  for i := 0 to Rows-1 do for j := 0 to Cols-1 do
          PLongWord(Dst)[SizeInt(j)*LdDst + i] := PLongWord(Src)[SizeInt(i)*LdSrc + j];
    8:  for i := 0 to Rows-1 do for j := 0 to Cols-1 do
          PQWord(Dst)[SizeInt(j)*LdDst + i] := PQWord(Src)[SizeInt(i)*LdSrc + j];
    16: for i := 0 to Rows-1 do for j := 0 to Cols-1 do
          PCplx16(Dst)[SizeInt(j)*LdDst + i] := PCplx16(Src)[SizeInt(i)*LdSrc + j];
  end;
end;

{ The reverse: column-major Src into row-major Dst. }
procedure ColToRow(Src: Pointer; Rows, Cols, LdSrc: Integer; Dst: Pointer; LdDst: Integer; ES: Integer);
var
  i, j: Integer;
begin
  case ES of
    4:  for j := 0 to Cols-1 do for i := 0 to Rows-1 do
          PLongWord(Dst)[SizeInt(i)*LdDst + j] := PLongWord(Src)[SizeInt(j)*LdSrc + i];
    8:  for j := 0 to Cols-1 do for i := 0 to Rows-1 do
          PQWord(Dst)[SizeInt(i)*LdDst + j] := PQWord(Src)[SizeInt(j)*LdSrc + i];
    16: for j := 0 to Cols-1 do for i := 0 to Rows-1 do
          PCplx16(Dst)[SizeInt(i)*LdDst + j] := PCplx16(Src)[SizeInt(j)*LdSrc + i];
  end;
end;

{ The array to hand LAPACK for caller's matrix A (Rows x Cols, leading
  dimension Lda), and its leading dimension in Ldt. Column-major: A itself.
  Row-major: a zeroed column-major copy (filled from A when CopyIn), which
  MatOut must release. }
function MatIn(Layout: Integer; A: Pointer; Rows, Cols, Lda, ES: Integer; out Ldt: Integer; CopyIn: Boolean): Pointer;
begin
  if Layout <> ROW_MAJOR then begin
    Ldt := Max(1, Lda);
    if A = nil then Result := @Dummy else Result := A;
    Exit;
  end;
  Ldt := Max(1, Rows);
  if (A = nil) or (Rows <= 0) or (Cols <= 0) then
    Exit(@Dummy);
  Result := AllocMem(SizeInt(Ldt)*Cols*ES);
  if CopyIn then
    RowToCol(A, Rows, Cols, Lda, Result, Ldt, ES);
end;

{ Ends what MatIn began: row-major, copy back into A when CopyOut, and
  release the copy. }
procedure MatOut(Layout: Integer; At, A: Pointer; Rows, Cols, Ldt, Lda, ES: Integer; CopyOut: Boolean);
begin
  if (Layout <> ROW_MAJOR) or (At = @Dummy) then
    Exit;
  if CopyOut then
    ColToRow(At, Rows, Cols, Ldt, A, Lda, ES);
  FreeMem(At);
end;

function WorkAlloc(Count, ES: Integer): Pointer;
begin
  Result := AllocMem(SizeInt(Max(1, Count))*ES);
end;

function SwapUpLo(C: AnsiChar): AnsiChar;
begin
  case C of
    'U', 'u': Result := 'L';
    'L', 'l': Result := 'U';
  else Result := C;
  end;
end;

function SwapNorm(C: AnsiChar): AnsiChar;
begin
  case C of
    '1', 'O', 'o': Result := 'I';
    'I', 'i': Result := '1';
  else Result := C;
  end;
end;

{ N when Job asks for the array (Want, either case), else 0. }
function JobDim(Job, Want: AnsiChar; N: Integer): Integer;
begin
  if UpCase(Job) = Want then Result := N else Result := 0;
end;

{ Columns of U and rows of VT for ?gesdd's jobz (see the gesdd template). }
procedure SvdDims(Jobz: AnsiChar; M, N: Integer; out UCols, VTRows: Integer);
begin
  case UpCase(Jobz) of
    'A': begin UCols := M; VTRows := N; end;
    'S': begin UCols := Min(M, N); VTRows := Min(M, N); end;
    'O': if M < N then begin UCols := M; VTRows := 0; end
         else begin UCols := 0; VTRows := N; end;
  else
    begin UCols := 0; VTRows := 0; end;
  end;
end;


function L_sgesv(layout: Integer; n, nrhs: Integer; a: PSingle; lda: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  f_sgesv(@n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dgesv(layout: Integer; n, nrhs: Integer; a: PDouble; lda: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_dgesv(@n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cgesv(layout: Integer; n, nrhs: Integer; a: PCplx8; lda: Integer; ipiv: PInteger; b: PCplx8; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_cgesv(@n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zgesv(layout: Integer; n, nrhs: Integer; a: PCplx16; lda: Integer; ipiv: PInteger; b: PCplx16; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  f_zgesv(@n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_sgetrf(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; ipiv: PInteger): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  f_sgetrf(@m, @n, at, @ldat, ipiv, @info);
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dgetrf(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; ipiv: PInteger): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  f_dgetrf(@m, @n, at, @ldat, ipiv, @info);
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cgetrf(layout: Integer; m, n: Integer; a: PCplx8; lda: Integer; ipiv: PInteger): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  f_cgetrf(@m, @n, at, @ldat, ipiv, @info);
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zgetrf(layout: Integer; m, n: Integer; a: PCplx16; lda: Integer; ipiv: PInteger): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  f_zgetrf(@m, @n, at, @ldat, ipiv, @info);
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  Result := info;
end;

function L_sgetri(layout: Integer; n: Integer; a: PSingle; lda: Integer; const ipiv: PInteger): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  lwork := -1;
  f_sgetri(@n, at, @ldat, ipiv, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgetri(@n, at, @ldat, ipiv, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dgetri(layout: Integer; n: Integer; a: PDouble; lda: Integer; const ipiv: PInteger): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_dgetri(@n, at, @ldat, ipiv, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgetri(@n, at, @ldat, ipiv, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cgetri(layout: Integer; n: Integer; a: PCplx8; lda: Integer; const ipiv: PInteger): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_cgetri(@n, at, @ldat, ipiv, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgetri(@n, at, @ldat, ipiv, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zgetri(layout: Integer; n: Integer; a: PCplx16; lda: Integer; const ipiv: PInteger): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  lwork := -1;
  f_zgetri(@n, at, @ldat, ipiv, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgetri(@n, at, @ldat, ipiv, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  Result := info;
end;

function L_sgetrs(layout: Integer; trans: AnsiChar; n, nrhs: Integer; const a: PSingle; lda: Integer; const ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  f_sgetrs(@trans, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 4, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dgetrs(layout: Integer; trans: AnsiChar; n, nrhs: Integer; const a: PDouble; lda: Integer; const ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_dgetrs(@trans, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cgetrs(layout: Integer; trans: AnsiChar; n, nrhs: Integer; const a: PCplx8; lda: Integer; const ipiv: PInteger; b: PCplx8; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_cgetrs(@trans, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zgetrs(layout: Integer; trans: AnsiChar; n, nrhs: Integer; const a: PCplx16; lda: Integer; const ipiv: PInteger; b: PCplx16; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  f_zgetrs(@trans, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 16, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_slaset(layout: Integer; uplo: AnsiChar; m, n: Integer; alpha, beta: Single; a: PSingle; lda: Integer): Integer; cdecl;
var u: AnsiChar;
begin
  if layout = ROW_MAJOR then begin
    u := SwapUpLo(uplo);
    f_slaset(@u, @n, @m, @alpha, @beta, a, @lda);
  end else
    f_slaset(@uplo, @m, @n, @alpha, @beta, a, @lda);
  Result := 0;
end;

function L_dlaset(layout: Integer; uplo: AnsiChar; m, n: Integer; alpha, beta: Double; a: PDouble; lda: Integer): Integer; cdecl;
var u: AnsiChar;
begin
  if layout = ROW_MAJOR then begin
    u := SwapUpLo(uplo);
    f_dlaset(@u, @n, @m, @alpha, @beta, a, @lda);
  end else
    f_dlaset(@uplo, @m, @n, @alpha, @beta, a, @lda);
  Result := 0;
end;

function L_claset(layout: Integer; uplo: AnsiChar; m, n: Integer; alpha, beta: TCplx8; a: PCplx8; lda: Integer): Integer; cdecl;
var u: AnsiChar;
begin
  if layout = ROW_MAJOR then begin
    u := SwapUpLo(uplo);
    f_claset(@u, @n, @m, @alpha, @beta, a, @lda);
  end else
    f_claset(@uplo, @m, @n, @alpha, @beta, a, @lda);
  Result := 0;
end;

function L_zlaset(layout: Integer; uplo: AnsiChar; m, n: Integer; alpha, beta: TCplx16; a: PCplx16; lda: Integer): Integer; cdecl;
var u: AnsiChar;
begin
  if layout = ROW_MAJOR then begin
    u := SwapUpLo(uplo);
    f_zlaset(@u, @n, @m, @alpha, @beta, a, @lda);
  end else
    f_zlaset(@uplo, @m, @n, @alpha, @beta, a, @lda);
  Result := 0;
end;

function L_spotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  f_spotrf(@uplo, @n, at, @ldat, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dpotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  f_dpotrf(@uplo, @n, at, @ldat, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cpotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PCplx8; lda: Integer): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  f_cpotrf(@uplo, @n, at, @ldat, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zpotrf(layout: Integer; uplo: AnsiChar; n: Integer; a: PCplx16; lda: Integer): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  f_zpotrf(@uplo, @n, at, @ldat, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  Result := info;
end;

function L_spotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  f_spotrs(@uplo, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 4, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dpotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_dpotrs(@uplo, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cpotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PCplx8; lda: Integer; b: PCplx8; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_cpotrs(@uplo, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zpotrs(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PCplx16; lda: Integer; b: PCplx16; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  f_zpotrs(@uplo, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 16, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_ssysv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  lwork := -1;
  f_ssysv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_ssysv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dsysv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  lwork := -1;
  f_dsysv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dsysv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_chesv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PCplx8; lda: Integer; ipiv: PInteger; b: PCplx8; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  lwork := -1;
  f_chesv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_chesv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zhesv(layout: Integer; uplo: AnsiChar; n, nrhs: Integer; a: PCplx16; lda: Integer; ipiv: PInteger; b: PCplx16; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  lwork := -1;
  f_zhesv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zhesv(@uplo, @n, @nrhs, at, @ldat, ipiv, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_sgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PSingle; b: PSingle; ldb: Integer): Integer; cdecl;
var bt: Pointer; ldbt, info: Integer;
begin
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  f_sgtsv(@n, @nrhs, dl, d, du, bt, @ldbt, @info);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PDouble; b: PDouble; ldb: Integer): Integer; cdecl;
var bt: Pointer; ldbt, info: Integer;
begin
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_dgtsv(@n, @nrhs, dl, d, du, bt, @ldbt, @info);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PCplx8; b: PCplx8; ldb: Integer): Integer; cdecl;
var bt: Pointer; ldbt, info: Integer;
begin
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_cgtsv(@n, @nrhs, dl, d, du, bt, @ldbt, @info);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zgtsv(layout: Integer; n, nrhs: Integer; dl, d, du: PCplx16; b: PCplx16; ldb: Integer): Integer; cdecl;
var bt: Pointer; ldbt, info: Integer;
begin
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  f_zgtsv(@n, @nrhs, dl, d, du, bt, @ldbt, @info);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_sgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PSingle; ldab: Integer; ipiv: PInteger; b: PSingle; ldb: Integer): Integer; cdecl;
var abt, bt: Pointer; ldabt, ldbt, info, nb: Integer;
begin
  nb := 2*kl + ku + 1;
  abt := MatIn(layout, ab, nb, n, ldab, 4, ldabt, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  f_sgbsv(@n, @kl, @ku, @nrhs, abt, @ldabt, ipiv, bt, @ldbt, @info);
  MatOut(layout, abt, ab, nb, n, ldabt, ldab, 4, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PDouble; ldab: Integer; ipiv: PInteger; b: PDouble; ldb: Integer): Integer; cdecl;
var abt, bt: Pointer; ldabt, ldbt, info, nb: Integer;
begin
  nb := 2*kl + ku + 1;
  abt := MatIn(layout, ab, nb, n, ldab, 8, ldabt, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_dgbsv(@n, @kl, @ku, @nrhs, abt, @ldabt, ipiv, bt, @ldbt, @info);
  MatOut(layout, abt, ab, nb, n, ldabt, ldab, 8, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PCplx8; ldab: Integer; ipiv: PInteger; b: PCplx8; ldb: Integer): Integer; cdecl;
var abt, bt: Pointer; ldabt, ldbt, info, nb: Integer;
begin
  nb := 2*kl + ku + 1;
  abt := MatIn(layout, ab, nb, n, ldab, 8, ldabt, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_cgbsv(@n, @kl, @ku, @nrhs, abt, @ldabt, ipiv, bt, @ldbt, @info);
  MatOut(layout, abt, ab, nb, n, ldabt, ldab, 8, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zgbsv(layout: Integer; n, kl, ku, nrhs: Integer; ab: PCplx16; ldab: Integer; ipiv: PInteger; b: PCplx16; ldb: Integer): Integer; cdecl;
var abt, bt: Pointer; ldabt, ldbt, info, nb: Integer;
begin
  nb := 2*kl + ku + 1;
  abt := MatIn(layout, ab, nb, n, ldab, 16, ldabt, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  f_zgbsv(@n, @kl, @ku, @nrhs, abt, @ldabt, ipiv, bt, @ldbt, @info);
  MatOut(layout, abt, ab, nb, n, ldabt, ldab, 16, True);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_strtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 4, ldbt, True);
  f_strtrs(@uplo, @trans, @diag, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 4, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dtrtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_dtrtrs(@uplo, @trans, @diag, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_ctrtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PCplx8; lda: Integer; b: PCplx8; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 8, ldbt, True);
  f_ctrtrs(@uplo, @trans, @diag, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_ztrtrs(layout: Integer; uplo, trans, diag: AnsiChar; n, nrhs: Integer; a: PCplx16; lda: Integer; b: PCplx16; ldb: Integer): Integer; cdecl;
var at, bt: Pointer; ldat, ldbt, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, nrhs, ldb, 16, ldbt, True);
  f_ztrtrs(@uplo, @trans, @diag, @n, @nrhs, at, @ldat, bt, @ldbt, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 16, False);
  MatOut(layout, bt, b, n, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_dtrtri(layout: Integer; uplo, diag: AnsiChar; n: Integer; a: PDouble; lda: Integer): Integer; cdecl;
var at: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  f_dtrtri(@uplo, @diag, @n, at, @ldat, @info);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_sgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info, mb: Integer; wq: Single;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 4, ldbt, True);
  lwork := -1;
  f_sgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info, mb: Integer; wq: Double;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 8, ldbt, True);
  lwork := -1;
  f_dgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PCplx8; lda: Integer; b: PCplx8; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info, mb: Integer; wq: TCplx8;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 8, ldbt, True);
  lwork := -1;
  f_cgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zgels(layout: Integer; trans: AnsiChar; m, n, nrhs: Integer; a: PCplx16; lda: Integer; b: PCplx16; ldb: Integer): Integer; cdecl;
var at, bt, work: Pointer; ldat, ldbt, lwork, info, mb: Integer; wq: TCplx16;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 16, ldbt, True);
  lwork := -1;
  f_zgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgels(@trans, @m, @n, @nrhs, at, @ldat, bt, @ldbt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_sgelsd(layout: Integer; m, n, nrhs: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; s: PSingle; rcond: Single; rank: PInteger): Integer; cdecl;
var at, bt, work, iwork: Pointer; ldat, ldbt, lwork, info, mb, iwq: Integer; wq: Single;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 4, ldbt, True);
  lwork := -1; iwq := 1;
  f_sgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, @wq, @lwork, @iwq, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    iwork := WorkAlloc(Max(1, iwq), 4);
    f_sgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, work, @lwork, iwork, @info);
    FreeMem(iwork); FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dgelsd(layout: Integer; m, n, nrhs: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; s: PDouble; rcond: Double; rank: PInteger): Integer; cdecl;
var at, bt, work, iwork: Pointer; ldat, ldbt, lwork, info, mb, iwq: Integer; wq: Double;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 8, ldbt, True);
  lwork := -1; iwq := 1;
  f_dgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, @wq, @lwork, @iwq, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    iwork := WorkAlloc(Max(1, iwq), 4);
    f_dgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, work, @lwork, iwork, @info);
    FreeMem(iwork); FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_cgelsd(layout: Integer; m, n, nrhs: Integer; a: PCplx8; lda: Integer; b: PCplx8; ldb: Integer; s: PSingle; rcond: Single; rank: PInteger): Integer; cdecl;
var at, bt, work, rwork, iwork: Pointer; ldat, ldbt, lwork, info, mb, iwq: Integer; wq: TCplx8; rwq: Single;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 8, ldbt, True);
  lwork := -1; iwq := 1; rwq := 1;
  f_cgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, @wq, @lwork, @rwq, @iwq, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    rwork := WorkAlloc(Max(1, Trunc(rwq)), 4);
    iwork := WorkAlloc(Max(1, iwq), 4);
    f_cgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, work, @lwork, rwork, iwork, @info);
    FreeMem(iwork); FreeMem(rwork); FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zgelsd(layout: Integer; m, n, nrhs: Integer; a: PCplx16; lda: Integer; b: PCplx16; ldb: Integer; s: PDouble; rcond: Double; rank: PInteger): Integer; cdecl;
var at, bt, work, rwork, iwork: Pointer; ldat, ldbt, lwork, info, mb, iwq: Integer; wq: TCplx16; rwq: Double;
begin
  mb := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, mb, nrhs, ldb, 16, ldbt, True);
  lwork := -1; iwq := 1; rwq := 1;
  f_zgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, @wq, @lwork, @rwq, @iwq, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    rwork := WorkAlloc(Max(1, Trunc(rwq)), 8);
    iwork := WorkAlloc(Max(1, iwq), 4);
    f_zgelsd(@m, @n, @nrhs, at, @ldat, bt, @ldbt, s, @rcond, rank, work, @lwork, rwork, iwork, @info);
    FreeMem(iwork); FreeMem(rwork); FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  MatOut(layout, bt, b, mb, nrhs, ldbt, ldb, 16, True);
  Result := info;
end;

function L_sgeqrf(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  lwork := -1;
  f_sgeqrf(@m, @n, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgeqrf(@m, @n, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dgeqrf(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  lwork := -1;
  f_dgeqrf(@m, @n, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgeqrf(@m, @n, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cgeqrf(layout: Integer; m, n: Integer; a: PCplx8; lda: Integer; tau: PCplx8): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  lwork := -1;
  f_cgeqrf(@m, @n, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgeqrf(@m, @n, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zgeqrf(layout: Integer; m, n: Integer; a: PCplx16; lda: Integer; tau: PCplx16): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  lwork := -1;
  f_zgeqrf(@m, @n, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgeqrf(@m, @n, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  Result := info;
end;

function L_sorgqr(layout: Integer; m, n, k: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  lwork := -1;
  f_sorgqr(@m, @n, @k, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sorgqr(@m, @n, @k, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dorgqr(layout: Integer; m, n, k: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  lwork := -1;
  f_dorgqr(@m, @n, @k, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dorgqr(@m, @n, @k, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cungqr(layout: Integer; m, n, k: Integer; a: PCplx8; lda: Integer; tau: PCplx8): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  lwork := -1;
  f_cungqr(@m, @n, @k, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cungqr(@m, @n, @k, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zungqr(layout: Integer; m, n, k: Integer; a: PCplx16; lda: Integer; tau: PCplx16): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  lwork := -1;
  f_zungqr(@m, @n, @k, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zungqr(@m, @n, @k, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  Result := info;
end;

function L_sgehrd(layout: Integer; n, ilo, ihi: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  lwork := -1;
  f_sgehrd(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgehrd(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dgehrd(layout: Integer; n, ilo, ihi: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_dgehrd(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgehrd(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cgehrd(layout: Integer; n, ilo, ihi: Integer; a: PCplx8; lda: Integer; tau: PCplx8): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_cgehrd(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgehrd(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zgehrd(layout: Integer; n, ilo, ihi: Integer; a: PCplx16; lda: Integer; tau: PCplx16): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  lwork := -1;
  f_zgehrd(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgehrd(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  Result := info;
end;

function L_sorghr(layout: Integer; n, ilo, ihi: Integer; a: PSingle; lda: Integer; tau: PSingle): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  lwork := -1;
  f_sorghr(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sorghr(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dorghr(layout: Integer; n, ilo, ihi: Integer; a: PDouble; lda: Integer; tau: PDouble): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_dorghr(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dorghr(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cunghr(layout: Integer; n, ilo, ihi: Integer; a: PCplx8; lda: Integer; tau: PCplx8): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_cunghr(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cunghr(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zunghr(layout: Integer; n, ilo, ihi: Integer; a: PCplx16; lda: Integer; tau: PCplx16): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  lwork := -1;
  f_zunghr(@n, @ilo, @ihi, at, @ldat, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zunghr(@n, @ilo, @ihi, at, @ldat, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  Result := info;
end;

function L_sgeqp3(layout: Integer; m, n: Integer; a: PSingle; lda: Integer; jpvt: PInteger; tau: PSingle): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Single;
begin
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  lwork := -1;
  f_sgeqp3(@m, @n, at, @ldat, jpvt, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgeqp3(@m, @n, at, @ldat, jpvt, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dgeqp3(layout: Integer; m, n: Integer; a: PDouble; lda: Integer; jpvt: PInteger; tau: PDouble): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  lwork := -1;
  f_dgeqp3(@m, @n, at, @ldat, jpvt, tau, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgeqp3(@m, @n, at, @ldat, jpvt, tau, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cgeqp3(layout: Integer; m, n: Integer; a: PCplx8; lda: Integer; jpvt: PInteger; tau: PCplx8): Integer; cdecl;
var at, work, rwork: Pointer; ldat, lwork, info: Integer; wq: TCplx8;
begin
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  rwork := WorkAlloc(Max(1, 2*n), 4);
  lwork := -1;
  f_cgeqp3(@m, @n, at, @ldat, jpvt, tau, @wq, @lwork, rwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgeqp3(@m, @n, at, @ldat, jpvt, tau, work, @lwork, rwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork);
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zgeqp3(layout: Integer; m, n: Integer; a: PCplx16; lda: Integer; jpvt: PInteger; tau: PCplx16): Integer; cdecl;
var at, work, rwork: Pointer; ldat, lwork, info: Integer; wq: TCplx16;
begin
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  rwork := WorkAlloc(Max(1, 2*n), 8);
  lwork := -1;
  f_zgeqp3(@m, @n, at, @ldat, jpvt, tau, @wq, @lwork, rwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgeqp3(@m, @n, at, @ldat, jpvt, tau, work, @lwork, rwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork);
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  Result := info;
end;

function L_dormqr(layout: Integer; side, trans: AnsiChar; m, n, k: Integer; const a: PDouble; lda: Integer; const tau: PDouble; c: PDouble; ldc: Integer): Integer; cdecl;
var at, ct, work: Pointer; ldat, ldct, lwork, info, ra: Integer; wq: Double;
begin
  if (side = 'L') or (side = 'l') then ra := m else ra := n;
  at := MatIn(layout, a, ra, k, lda, 8, ldat, True);
  ct := MatIn(layout, c, m, n, ldc, 8, ldct, True);
  lwork := -1;
  f_dormqr(@side, @trans, @m, @n, @k, at, @ldat, tau, ct, @ldct, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dormqr(@side, @trans, @m, @n, @k, at, @ldat, tau, ct, @ldct, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, ra, k, ldat, lda, 8, False);
  MatOut(layout, ct, c, m, n, ldct, ldc, 8, True);
  Result := info;
end;

function L_dsyev(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; w: PDouble): Integer; cdecl;
var at, work: Pointer; ldat, lwork, info: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1;
  f_dsyev(@jobz, @uplo, @n, at, @ldat, w, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dsyev(@jobz, @uplo, @n, at, @ldat, w, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_ssyevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer; w: PSingle): Integer; cdecl;
var at, work, iwork: Pointer; ldat, lwork, liwork, info, iwq: Integer; wq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  lwork := -1; liwork := -1;
  f_ssyevd(@jobz, @uplo, @n, at, @ldat, w, @wq, @lwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 4);
    iwork := WorkAlloc(liwork, 4);
    f_ssyevd(@jobz, @uplo, @n, at, @ldat, w, work, @lwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  Result := info;
end;

function L_dsyevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; w: PDouble): Integer; cdecl;
var at, work, iwork: Pointer; ldat, lwork, liwork, info, iwq: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1; liwork := -1;
  f_dsyevd(@jobz, @uplo, @n, at, @ldat, w, @wq, @lwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 8);
    iwork := WorkAlloc(liwork, 4);
    f_dsyevd(@jobz, @uplo, @n, at, @ldat, w, work, @lwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_cheevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PCplx8; lda: Integer; w: PSingle): Integer; cdecl;
var at, work, rwork, iwork: Pointer; ldat, lwork, lrwork, liwork, info, iwq: Integer; wq: TCplx8; rwq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  lwork := -1; lrwork := -1; liwork := -1;
  f_cheevd(@jobz, @uplo, @n, at, @ldat, w, @wq, @lwork, @rwq, @lrwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re)); lrwork := Max(1, Trunc(rwq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 8);
    rwork := WorkAlloc(lrwork, 4);
    iwork := WorkAlloc(liwork, 4);
    f_cheevd(@jobz, @uplo, @n, at, @ldat, w, work, @lwork, rwork, @lrwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(rwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  Result := info;
end;

function L_zheevd(layout: Integer; jobz, uplo: AnsiChar; n: Integer; a: PCplx16; lda: Integer; w: PDouble): Integer; cdecl;
var at, work, rwork, iwork: Pointer; ldat, lwork, lrwork, liwork, info, iwq: Integer; wq: TCplx16; rwq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  lwork := -1; lrwork := -1; liwork := -1;
  f_zheevd(@jobz, @uplo, @n, at, @ldat, w, @wq, @lwork, @rwq, @lrwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re)); lrwork := Max(1, Trunc(rwq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 16);
    rwork := WorkAlloc(lrwork, 8);
    iwork := WorkAlloc(liwork, 4);
    f_zheevd(@jobz, @uplo, @n, at, @ldat, w, work, @lwork, rwork, @lrwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(rwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  Result := info;
end;

function L_ssygvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; w: PSingle): Integer; cdecl;
var at, bt, work, iwork: Pointer; ldat, ldbt, lwork, liwork, info, iwq: Integer; wq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 4, ldbt, True);
  lwork := -1; liwork := -1;
  f_ssygvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, @wq, @lwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 4);
    iwork := WorkAlloc(liwork, 4);
    f_ssygvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, work, @lwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 4, True);
  Result := info;
end;

function L_dsygvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; w: PDouble): Integer; cdecl;
var at, bt, work, iwork: Pointer; ldat, ldbt, lwork, liwork, info, iwq: Integer; wq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 8, ldbt, True);
  lwork := -1; liwork := -1;
  f_dsygvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, @wq, @lwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 8);
    iwork := WorkAlloc(liwork, 4);
    f_dsygvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, work, @lwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 8, True);
  Result := info;
end;

function L_chegvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PCplx8; lda: Integer; b: PCplx8; ldb: Integer; w: PSingle): Integer; cdecl;
var at, bt, work, rwork, iwork: Pointer; ldat, ldbt, lwork, lrwork, liwork, info, iwq: Integer; wq: TCplx8; rwq: Single;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 8, ldbt, True);
  lwork := -1; lrwork := -1; liwork := -1;
  f_chegvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, @wq, @lwork, @rwq, @lrwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re)); lrwork := Max(1, Trunc(rwq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 8);
    rwork := WorkAlloc(lrwork, 4);
    iwork := WorkAlloc(liwork, 4);
    f_chegvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, work, @lwork, rwork, @lrwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(rwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 8, True);
  Result := info;
end;

function L_zhegvd(layout: Integer; itype: Integer; jobz, uplo: AnsiChar; n: Integer; a: PCplx16; lda: Integer; b: PCplx16; ldb: Integer; w: PDouble): Integer; cdecl;
var at, bt, work, rwork, iwork: Pointer; ldat, ldbt, lwork, lrwork, liwork, info, iwq: Integer; wq: TCplx16; rwq: Double;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 16, ldbt, True);
  lwork := -1; lrwork := -1; liwork := -1;
  f_zhegvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, @wq, @lwork, @rwq, @lrwork, @iwq, @liwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re)); lrwork := Max(1, Trunc(rwq)); liwork := Max(1, iwq);
    work := WorkAlloc(lwork, 16);
    rwork := WorkAlloc(lrwork, 8);
    iwork := WorkAlloc(liwork, 4);
    f_zhegvd(@itype, @jobz, @uplo, @n, at, @ldat, bt, @ldbt, w, work, @lwork, rwork, @lrwork, iwork, @liwork, @info);
    FreeMem(iwork); FreeMem(rwork); FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 16, True);
  Result := info;
end;

function L_sgeev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PSingle; lda: Integer; wr, wi: PSingle; vl: PSingle; ldvl: Integer; vr: PSingle; ldvr: Integer): Integer; cdecl;
var at, vlt, vrt, work: Pointer; ldat, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: Single;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 4, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 4, ldvrt, False);
  lwork := -1;
  f_sgeev(@jobvl, @jobvr, @n, at, @ldat, wr, wi, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgeev(@jobvl, @jobvr, @n, at, @ldat, wr, wi, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 4, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 4, True);
  Result := info;
end;

function L_dgeev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PDouble; lda: Integer; wr, wi: PDouble; vl: PDouble; ldvl: Integer; vr: PDouble; ldvr: Integer): Integer; cdecl;
var at, vlt, vrt, work: Pointer; ldat, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: Double;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 8, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 8, ldvrt, False);
  lwork := -1;
  f_dgeev(@jobvl, @jobvr, @n, at, @ldat, wr, wi, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgeev(@jobvl, @jobvr, @n, at, @ldat, wr, wi, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 8, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 8, True);
  Result := info;
end;

function L_cgeev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PCplx8; lda: Integer; w: PCplx8; vl: PCplx8; ldvl: Integer; vr: PCplx8; ldvr: Integer): Integer; cdecl;
var at, vlt, vrt, work, rwork: Pointer; ldat, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: TCplx8;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 8, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 8, ldvrt, False);
  rwork := WorkAlloc(Max(1, 2*n), 4);
  lwork := -1;
  f_cgeev(@jobvl, @jobvr, @n, at, @ldat, w, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, rwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgeev(@jobvl, @jobvr, @n, at, @ldat, w, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, rwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 8, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 8, True);
  Result := info;
end;

function L_zgeev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PCplx16; lda: Integer; w: PCplx16; vl: PCplx16; ldvl: Integer; vr: PCplx16; ldvr: Integer): Integer; cdecl;
var at, vlt, vrt, work, rwork: Pointer; ldat, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: TCplx16;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 16, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 16, ldvrt, False);
  rwork := WorkAlloc(Max(1, 2*n), 8);
  lwork := -1;
  f_zgeev(@jobvl, @jobvr, @n, at, @ldat, w, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, rwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgeev(@jobvl, @jobvr, @n, at, @ldat, w, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, rwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork);
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 16, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 16, True);
  Result := info;
end;

function L_sggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PSingle; lda: Integer; b: PSingle; ldb: Integer; alphar, alphai, beta: PSingle; vl: PSingle; ldvl: Integer; vr: PSingle; ldvr: Integer): Integer; cdecl;
var at, bt, vlt, vrt, work: Pointer; ldat, ldbt, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: Single;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 4, ldbt, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 4, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 4, ldvrt, False);
  lwork := -1;
  f_sggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alphar, alphai, beta, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alphar, alphai, beta, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 4, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 4, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 4, True);
  Result := info;
end;

function L_dggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PDouble; lda: Integer; b: PDouble; ldb: Integer; alphar, alphai, beta: PDouble; vl: PDouble; ldvl: Integer; vr: PDouble; ldvr: Integer): Integer; cdecl;
var at, bt, vlt, vrt, work: Pointer; ldat, ldbt, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: Double;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 8, ldbt, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 8, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 8, ldvrt, False);
  lwork := -1;
  f_dggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alphar, alphai, beta, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alphar, alphai, beta, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, @info);
    FreeMem(work);
  end;
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 8, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 8, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 8, True);
  Result := info;
end;

function L_cggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PCplx8; lda: Integer; b: PCplx8; ldb: Integer; alpha, beta: PCplx8; vl: PCplx8; ldvl: Integer; vr: PCplx8; ldvr: Integer): Integer; cdecl;
var at, bt, vlt, vrt, work, rwork: Pointer; ldat, ldbt, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: TCplx8;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 8, ldbt, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 8, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 8, ldvrt, False);
  rwork := WorkAlloc(Max(1, 8*n), 4);
  lwork := -1;
  f_cggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alpha, beta, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, rwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alpha, beta, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, rwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 8, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 8, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 8, True);
  Result := info;
end;

function L_zggev(layout: Integer; jobvl, jobvr: AnsiChar; n: Integer; a: PCplx16; lda: Integer; b: PCplx16; ldb: Integer; alpha, beta: PCplx16; vl: PCplx16; ldvl: Integer; vr: PCplx16; ldvr: Integer): Integer; cdecl;
var at, bt, vlt, vrt, work, rwork: Pointer; ldat, ldbt, ldvlt, ldvrt, lwork, info, nl, nr: Integer; wq: TCplx16;
begin
  nl := JobDim(jobvl, 'V', n); nr := JobDim(jobvr, 'V', n);
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  bt := MatIn(layout, b, n, n, ldb, 16, ldbt, True);
  vlt := MatIn(layout, vl, n, nl, ldvl, 16, ldvlt, False);
  vrt := MatIn(layout, vr, n, nr, ldvr, 16, ldvrt, False);
  rwork := WorkAlloc(Max(1, 8*n), 8);
  lwork := -1;
  f_zggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alpha, beta, vlt, @ldvlt, vrt, @ldvrt, @wq, @lwork, rwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zggev(@jobvl, @jobvr, @n, at, @ldat, bt, @ldbt, alpha, beta, vlt, @ldvlt, vrt, @ldvrt, work, @lwork, rwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork);
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  MatOut(layout, bt, b, n, n, ldbt, ldb, 16, True);
  MatOut(layout, vlt, vl, n, nl, ldvlt, ldvl, 16, True);
  MatOut(layout, vrt, vr, n, nr, ldvrt, ldvr, 16, True);
  Result := info;
end;

function L_sgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PSingle; lda: Integer; sdim: PInteger; wr, wi: PSingle; vs: PSingle; ldvs: Integer): Integer; cdecl;
var at, vst, work, bwork: Pointer; ldat, ldvst, lwork, info, nv: Integer; wq: Single;
begin
  nv := JobDim(jobvs, 'V', n);
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  vst := MatIn(layout, vs, n, nv, ldvs, 4, ldvst, False);
  bwork := WorkAlloc(Max(1, n), 4);
  lwork := -1;
  f_sgees(@jobvs, @sort, select, @n, at, @ldat, sdim, wr, wi, vst, @ldvst, @wq, @lwork, bwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgees(@jobvs, @sort, select, @n, at, @ldat, sdim, wr, wi, vst, @ldvst, work, @lwork, bwork, @info);
    FreeMem(work);
  end;
  FreeMem(bwork);
  MatOut(layout, at, a, n, n, ldat, lda, 4, True);
  MatOut(layout, vst, vs, n, nv, ldvst, ldvs, 4, True);
  Result := info;
end;

function L_dgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PDouble; lda: Integer; sdim: PInteger; wr, wi: PDouble; vs: PDouble; ldvs: Integer): Integer; cdecl;
var at, vst, work, bwork: Pointer; ldat, ldvst, lwork, info, nv: Integer; wq: Double;
begin
  nv := JobDim(jobvs, 'V', n);
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  vst := MatIn(layout, vs, n, nv, ldvs, 8, ldvst, False);
  bwork := WorkAlloc(Max(1, n), 4);
  lwork := -1;
  f_dgees(@jobvs, @sort, select, @n, at, @ldat, sdim, wr, wi, vst, @ldvst, @wq, @lwork, bwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgees(@jobvs, @sort, select, @n, at, @ldat, sdim, wr, wi, vst, @ldvst, work, @lwork, bwork, @info);
    FreeMem(work);
  end;
  FreeMem(bwork);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, vst, vs, n, nv, ldvst, ldvs, 8, True);
  Result := info;
end;

function L_cgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PCplx8; lda: Integer; sdim: PInteger; w: PCplx8; vs: PCplx8; ldvs: Integer): Integer; cdecl;
var at, vst, work, rwork, bwork: Pointer; ldat, ldvst, lwork, info, nv: Integer; wq: TCplx8;
begin
  nv := JobDim(jobvs, 'V', n);
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  vst := MatIn(layout, vs, n, nv, ldvs, 8, ldvst, False);
  rwork := WorkAlloc(Max(1, n), 4);
  bwork := WorkAlloc(Max(1, n), 4);
  lwork := -1;
  f_cgees(@jobvs, @sort, select, @n, at, @ldat, sdim, w, vst, @ldvst, @wq, @lwork, rwork, bwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgees(@jobvs, @sort, select, @n, at, @ldat, sdim, w, vst, @ldvst, work, @lwork, rwork, bwork, @info);
    FreeMem(work);
  end;
  FreeMem(bwork); FreeMem(rwork);
  MatOut(layout, at, a, n, n, ldat, lda, 8, True);
  MatOut(layout, vst, vs, n, nv, ldvst, ldvs, 8, True);
  Result := info;
end;

function L_zgees(layout: Integer; jobvs, sort: AnsiChar; select: Pointer; n: Integer; a: PCplx16; lda: Integer; sdim: PInteger; w: PCplx16; vs: PCplx16; ldvs: Integer): Integer; cdecl;
var at, vst, work, rwork, bwork: Pointer; ldat, ldvst, lwork, info, nv: Integer; wq: TCplx16;
begin
  nv := JobDim(jobvs, 'V', n);
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  vst := MatIn(layout, vs, n, nv, ldvs, 16, ldvst, False);
  rwork := WorkAlloc(Max(1, n), 8);
  bwork := WorkAlloc(Max(1, n), 4);
  lwork := -1;
  f_zgees(@jobvs, @sort, select, @n, at, @ldat, sdim, w, vst, @ldvst, @wq, @lwork, rwork, bwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgees(@jobvs, @sort, select, @n, at, @ldat, sdim, w, vst, @ldvst, work, @lwork, rwork, bwork, @info);
    FreeMem(work);
  end;
  FreeMem(bwork); FreeMem(rwork);
  MatOut(layout, at, a, n, n, ldat, lda, 16, True);
  MatOut(layout, vst, vs, n, nv, ldvst, ldvs, 16, True);
  Result := info;
end;

function L_sgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PSingle; lda: Integer; s: PSingle; u: PSingle; ldu: Integer; vt: PSingle; ldvt: Integer): Integer; cdecl;
var at, ut, vtt, work, iwork: Pointer; ldat, ldut, ldvtt, lwork, info, uc, vr: Integer; wq: Single;
begin
  SvdDims(jobz, m, n, uc, vr);
  at := MatIn(layout, a, m, n, lda, 4, ldat, True);
  ut := MatIn(layout, u, m, uc, ldu, 4, ldut, False);
  vtt := MatIn(layout, vt, vr, n, ldvt, 4, ldvtt, False);
  iwork := WorkAlloc(Max(1, 8*Min(m, n)), 4);
  lwork := -1;
  f_sgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, @wq, @lwork, iwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 4);
    f_sgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, work, @lwork, iwork, @info);
    FreeMem(work);
  end;
  FreeMem(iwork);
  MatOut(layout, at, a, m, n, ldat, lda, 4, True);
  MatOut(layout, ut, u, m, uc, ldut, ldu, 4, True);
  MatOut(layout, vtt, vt, vr, n, ldvtt, ldvt, 4, True);
  Result := info;
end;

function L_dgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PDouble; lda: Integer; s: PDouble; u: PDouble; ldu: Integer; vt: PDouble; ldvt: Integer): Integer; cdecl;
var at, ut, vtt, work, iwork: Pointer; ldat, ldut, ldvtt, lwork, info, uc, vr: Integer; wq: Double;
begin
  SvdDims(jobz, m, n, uc, vr);
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  ut := MatIn(layout, u, m, uc, ldu, 8, ldut, False);
  vtt := MatIn(layout, vt, vr, n, ldvt, 8, ldvtt, False);
  iwork := WorkAlloc(Max(1, 8*Min(m, n)), 4);
  lwork := -1;
  f_dgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, @wq, @lwork, iwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq));
    work := WorkAlloc(lwork, 8);
    f_dgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, work, @lwork, iwork, @info);
    FreeMem(work);
  end;
  FreeMem(iwork);
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  MatOut(layout, ut, u, m, uc, ldut, ldu, 8, True);
  MatOut(layout, vtt, vt, vr, n, ldvtt, ldvt, 8, True);
  Result := info;
end;

function L_cgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PCplx8; lda: Integer; s: PSingle; u: PCplx8; ldu: Integer; vt: PCplx8; ldvt: Integer): Integer; cdecl;
var at, ut, vtt, work, rwork, iwork: Pointer; ldat, ldut, ldvtt, lwork, info, uc, vr, mn, mx: Integer; wq: TCplx8;
begin
  SvdDims(jobz, m, n, uc, vr);
  mn := Min(m, n); mx := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 8, ldat, True);
  ut := MatIn(layout, u, m, uc, ldu, 8, ldut, False);
  vtt := MatIn(layout, vt, vr, n, ldvt, 8, ldvtt, False);
  iwork := WorkAlloc(Max(1, 8*mn), 4);
  //reference LAPACKE's rwork size for ?gesdd
  if (jobz = 'N') or (jobz = 'n') then
    rwork := WorkAlloc(Max(1, 7*mn), 4)
  else
    rwork := WorkAlloc(Max(1, mn*Max(5*mn + 7, 2*mx + 2*mn + 1)), 4);
  lwork := -1;
  f_cgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, @wq, @lwork, rwork, iwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 8);
    f_cgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, work, @lwork, rwork, iwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork); FreeMem(iwork);
  MatOut(layout, at, a, m, n, ldat, lda, 8, True);
  MatOut(layout, ut, u, m, uc, ldut, ldu, 8, True);
  MatOut(layout, vtt, vt, vr, n, ldvtt, ldvt, 8, True);
  Result := info;
end;

function L_zgesdd(layout: Integer; jobz: AnsiChar; m, n: Integer; a: PCplx16; lda: Integer; s: PDouble; u: PCplx16; ldu: Integer; vt: PCplx16; ldvt: Integer): Integer; cdecl;
var at, ut, vtt, work, rwork, iwork: Pointer; ldat, ldut, ldvtt, lwork, info, uc, vr, mn, mx: Integer; wq: TCplx16;
begin
  SvdDims(jobz, m, n, uc, vr);
  mn := Min(m, n); mx := Max(m, n);
  at := MatIn(layout, a, m, n, lda, 16, ldat, True);
  ut := MatIn(layout, u, m, uc, ldu, 16, ldut, False);
  vtt := MatIn(layout, vt, vr, n, ldvt, 16, ldvtt, False);
  iwork := WorkAlloc(Max(1, 8*mn), 4);
  //reference LAPACKE's rwork size for ?gesdd
  if (jobz = 'N') or (jobz = 'n') then
    rwork := WorkAlloc(Max(1, 7*mn), 8)
  else
    rwork := WorkAlloc(Max(1, mn*Max(5*mn + 7, 2*mx + 2*mn + 1)), 8);
  lwork := -1;
  f_zgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, @wq, @lwork, rwork, iwork, @info);
  if info = 0 then begin
    lwork := Max(1, Trunc(wq.re));
    work := WorkAlloc(lwork, 16);
    f_zgesdd(@jobz, @m, @n, at, @ldat, s, ut, @ldut, vtt, @ldvtt, work, @lwork, rwork, iwork, @info);
    FreeMem(work);
  end;
  FreeMem(rwork); FreeMem(iwork);
  MatOut(layout, at, a, m, n, ldat, lda, 16, True);
  MatOut(layout, ut, u, m, uc, ldut, ldu, 16, True);
  MatOut(layout, vtt, vt, vr, n, ldvtt, ldvt, 16, True);
  Result := info;
end;

function L_sgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PSingle; lda: Integer; anorm: Single; rcond: PSingle): Integer; cdecl;
var at, work, iwork: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 4, ldat, True);
  work := WorkAlloc(Max(1, 4*n), 4);
  iwork := WorkAlloc(Max(1, n), 4);
  f_sgecon(@norm, @n, at, @ldat, @anorm, rcond, work, iwork, @info);
  FreeMem(iwork); FreeMem(work);
  MatOut(layout, at, a, n, n, ldat, lda, 4, False);
  Result := info;
end;

function L_dgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PDouble; lda: Integer; anorm: Double; rcond: PDouble): Integer; cdecl;
var at, work, iwork: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  work := WorkAlloc(Max(1, 4*n), 8);
  iwork := WorkAlloc(Max(1, n), 4);
  f_dgecon(@norm, @n, at, @ldat, @anorm, rcond, work, iwork, @info);
  FreeMem(iwork); FreeMem(work);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  Result := info;
end;

function L_cgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PCplx8; lda: Integer; anorm: Single; rcond: PSingle): Integer; cdecl;
var at, work, rwork: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 8, ldat, True);
  work := WorkAlloc(Max(1, 2*n), 8);
  rwork := WorkAlloc(Max(1, 2*n), 4);
  f_cgecon(@norm, @n, at, @ldat, @anorm, rcond, work, rwork, @info);
  FreeMem(rwork); FreeMem(work);
  MatOut(layout, at, a, n, n, ldat, lda, 8, False);
  Result := info;
end;

function L_zgecon(layout: Integer; norm: AnsiChar; n: Integer; a: PCplx16; lda: Integer; anorm: Double; rcond: PDouble): Integer; cdecl;
var at, work, rwork: Pointer; ldat, info: Integer;
begin
  at := MatIn(layout, a, n, n, lda, 16, ldat, True);
  work := WorkAlloc(Max(1, 2*n), 16);
  rwork := WorkAlloc(Max(1, 2*n), 8);
  f_zgecon(@norm, @n, at, @ldat, @anorm, rcond, work, rwork, @info);
  FreeMem(rwork); FreeMem(work);
  MatOut(layout, at, a, n, n, ldat, lda, 16, False);
  Result := info;
end;

function L_slange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PSingle; lda: Integer): Single; cdecl;
var work: Pointer; nm: AnsiChar;
begin
  work := WorkAlloc(Max(1, Max(m, n)), 4);
  if layout = ROW_MAJOR then begin
    nm := SwapNorm(norm);
    Result := f_slange(@nm, @n, @m, a, @lda, work);
  end else
    Result := f_slange(@norm, @m, @n, a, @lda, work);
  FreeMem(work);
end;

function L_dlange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PDouble; lda: Integer): Double; cdecl;
var work: Pointer; nm: AnsiChar;
begin
  work := WorkAlloc(Max(1, Max(m, n)), 8);
  if layout = ROW_MAJOR then begin
    nm := SwapNorm(norm);
    Result := f_dlange(@nm, @n, @m, a, @lda, work);
  end else
    Result := f_dlange(@norm, @m, @n, a, @lda, work);
  FreeMem(work);
end;

function L_clange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PCplx8; lda: Integer): Single; cdecl;
var work: Pointer; nm: AnsiChar;
begin
  work := WorkAlloc(Max(1, Max(m, n)), 4);
  if layout = ROW_MAJOR then begin
    nm := SwapNorm(norm);
    Result := f_clange(@nm, @n, @m, a, @lda, work);
  end else
    Result := f_clange(@norm, @m, @n, a, @lda, work);
  FreeMem(work);
end;

function L_zlange(layout: Integer; norm: AnsiChar; m, n: Integer; a: PCplx16; lda: Integer): Double; cdecl;
var work: Pointer; nm: AnsiChar;
begin
  work := WorkAlloc(Max(1, Max(m, n)), 8);
  if layout = ROW_MAJOR then begin
    nm := SwapNorm(norm);
    Result := f_zlange(@nm, @n, @m, a, @lda, work);
  end else
    Result := f_zlange(@norm, @m, @n, a, @lda, work);
  FreeMem(work);
end;

procedure LoadAll(H: TLibHandle);
begin
  Pointer(f_cgbsv) := GetProcedureAddress(H, 'cgbsv$NEWLAPACK');
  Pointer(f_cgecon) := GetProcedureAddress(H, 'cgecon$NEWLAPACK');
  Pointer(f_cgees) := GetProcedureAddress(H, 'cgees$NEWLAPACK');
  Pointer(f_cgeev) := GetProcedureAddress(H, 'cgeev$NEWLAPACK');
  Pointer(f_cgehrd) := GetProcedureAddress(H, 'cgehrd$NEWLAPACK');
  Pointer(f_cgels) := GetProcedureAddress(H, 'cgels$NEWLAPACK');
  Pointer(f_cgelsd) := GetProcedureAddress(H, 'cgelsd$NEWLAPACK');
  Pointer(f_cgeqp3) := GetProcedureAddress(H, 'cgeqp3$NEWLAPACK');
  Pointer(f_cgeqrf) := GetProcedureAddress(H, 'cgeqrf$NEWLAPACK');
  Pointer(f_cgesdd) := GetProcedureAddress(H, 'cgesdd$NEWLAPACK');
  Pointer(f_cgesv) := GetProcedureAddress(H, 'cgesv$NEWLAPACK');
  Pointer(f_cgetrf) := GetProcedureAddress(H, 'cgetrf$NEWLAPACK');
  Pointer(f_cgetri) := GetProcedureAddress(H, 'cgetri$NEWLAPACK');
  Pointer(f_cgetrs) := GetProcedureAddress(H, 'cgetrs$NEWLAPACK');
  Pointer(f_cggev) := GetProcedureAddress(H, 'cggev$NEWLAPACK');
  Pointer(f_cgtsv) := GetProcedureAddress(H, 'cgtsv$NEWLAPACK');
  Pointer(f_cheevd) := GetProcedureAddress(H, 'cheevd$NEWLAPACK');
  Pointer(f_chegvd) := GetProcedureAddress(H, 'chegvd$NEWLAPACK');
  Pointer(f_chesv) := GetProcedureAddress(H, 'chesv$NEWLAPACK');
  Pointer(f_clange) := GetProcedureAddress(H, 'clange$NEWLAPACK');
  Pointer(f_claset) := GetProcedureAddress(H, 'claset$NEWLAPACK');
  Pointer(f_cpotrf) := GetProcedureAddress(H, 'cpotrf$NEWLAPACK');
  Pointer(f_cpotrs) := GetProcedureAddress(H, 'cpotrs$NEWLAPACK');
  Pointer(f_ctrtrs) := GetProcedureAddress(H, 'ctrtrs$NEWLAPACK');
  Pointer(f_cunghr) := GetProcedureAddress(H, 'cunghr$NEWLAPACK');
  Pointer(f_cungqr) := GetProcedureAddress(H, 'cungqr$NEWLAPACK');
  Pointer(f_dgbsv) := GetProcedureAddress(H, 'dgbsv$NEWLAPACK');
  Pointer(f_dgecon) := GetProcedureAddress(H, 'dgecon$NEWLAPACK');
  Pointer(f_dgees) := GetProcedureAddress(H, 'dgees$NEWLAPACK');
  Pointer(f_dgeev) := GetProcedureAddress(H, 'dgeev$NEWLAPACK');
  Pointer(f_dgehrd) := GetProcedureAddress(H, 'dgehrd$NEWLAPACK');
  Pointer(f_dgels) := GetProcedureAddress(H, 'dgels$NEWLAPACK');
  Pointer(f_dgelsd) := GetProcedureAddress(H, 'dgelsd$NEWLAPACK');
  Pointer(f_dgeqp3) := GetProcedureAddress(H, 'dgeqp3$NEWLAPACK');
  Pointer(f_dgeqrf) := GetProcedureAddress(H, 'dgeqrf$NEWLAPACK');
  Pointer(f_dgesdd) := GetProcedureAddress(H, 'dgesdd$NEWLAPACK');
  Pointer(f_dgesv) := GetProcedureAddress(H, 'dgesv$NEWLAPACK');
  Pointer(f_dgetrf) := GetProcedureAddress(H, 'dgetrf$NEWLAPACK');
  Pointer(f_dgetri) := GetProcedureAddress(H, 'dgetri$NEWLAPACK');
  Pointer(f_dgetrs) := GetProcedureAddress(H, 'dgetrs$NEWLAPACK');
  Pointer(f_dggev) := GetProcedureAddress(H, 'dggev$NEWLAPACK');
  Pointer(f_dgtsv) := GetProcedureAddress(H, 'dgtsv$NEWLAPACK');
  Pointer(f_dlange) := GetProcedureAddress(H, 'dlange$NEWLAPACK');
  Pointer(f_dlaset) := GetProcedureAddress(H, 'dlaset$NEWLAPACK');
  Pointer(f_dorghr) := GetProcedureAddress(H, 'dorghr$NEWLAPACK');
  Pointer(f_dorgqr) := GetProcedureAddress(H, 'dorgqr$NEWLAPACK');
  Pointer(f_dormqr) := GetProcedureAddress(H, 'dormqr$NEWLAPACK');
  Pointer(f_dpotrf) := GetProcedureAddress(H, 'dpotrf$NEWLAPACK');
  Pointer(f_dpotrs) := GetProcedureAddress(H, 'dpotrs$NEWLAPACK');
  Pointer(f_dsyev) := GetProcedureAddress(H, 'dsyev$NEWLAPACK');
  Pointer(f_dsyevd) := GetProcedureAddress(H, 'dsyevd$NEWLAPACK');
  Pointer(f_dsygvd) := GetProcedureAddress(H, 'dsygvd$NEWLAPACK');
  Pointer(f_dsysv) := GetProcedureAddress(H, 'dsysv$NEWLAPACK');
  Pointer(f_dtrtri) := GetProcedureAddress(H, 'dtrtri$NEWLAPACK');
  Pointer(f_dtrtrs) := GetProcedureAddress(H, 'dtrtrs$NEWLAPACK');
  Pointer(f_sgbsv) := GetProcedureAddress(H, 'sgbsv$NEWLAPACK');
  Pointer(f_sgecon) := GetProcedureAddress(H, 'sgecon$NEWLAPACK');
  Pointer(f_sgees) := GetProcedureAddress(H, 'sgees$NEWLAPACK');
  Pointer(f_sgeev) := GetProcedureAddress(H, 'sgeev$NEWLAPACK');
  Pointer(f_sgehrd) := GetProcedureAddress(H, 'sgehrd$NEWLAPACK');
  Pointer(f_sgels) := GetProcedureAddress(H, 'sgels$NEWLAPACK');
  Pointer(f_sgelsd) := GetProcedureAddress(H, 'sgelsd$NEWLAPACK');
  Pointer(f_sgeqp3) := GetProcedureAddress(H, 'sgeqp3$NEWLAPACK');
  Pointer(f_sgeqrf) := GetProcedureAddress(H, 'sgeqrf$NEWLAPACK');
  Pointer(f_sgesdd) := GetProcedureAddress(H, 'sgesdd$NEWLAPACK');
  Pointer(f_sgesv) := GetProcedureAddress(H, 'sgesv$NEWLAPACK');
  Pointer(f_sgetrf) := GetProcedureAddress(H, 'sgetrf$NEWLAPACK');
  Pointer(f_sgetri) := GetProcedureAddress(H, 'sgetri$NEWLAPACK');
  Pointer(f_sgetrs) := GetProcedureAddress(H, 'sgetrs$NEWLAPACK');
  Pointer(f_sggev) := GetProcedureAddress(H, 'sggev$NEWLAPACK');
  Pointer(f_sgtsv) := GetProcedureAddress(H, 'sgtsv$NEWLAPACK');
  Pointer(f_slange) := GetProcedureAddress(H, 'slange$NEWLAPACK');
  Pointer(f_slaset) := GetProcedureAddress(H, 'slaset$NEWLAPACK');
  Pointer(f_sorghr) := GetProcedureAddress(H, 'sorghr$NEWLAPACK');
  Pointer(f_sorgqr) := GetProcedureAddress(H, 'sorgqr$NEWLAPACK');
  Pointer(f_spotrf) := GetProcedureAddress(H, 'spotrf$NEWLAPACK');
  Pointer(f_spotrs) := GetProcedureAddress(H, 'spotrs$NEWLAPACK');
  Pointer(f_ssyevd) := GetProcedureAddress(H, 'ssyevd$NEWLAPACK');
  Pointer(f_ssygvd) := GetProcedureAddress(H, 'ssygvd$NEWLAPACK');
  Pointer(f_ssysv) := GetProcedureAddress(H, 'ssysv$NEWLAPACK');
  Pointer(f_strtrs) := GetProcedureAddress(H, 'strtrs$NEWLAPACK');
  Pointer(f_zgbsv) := GetProcedureAddress(H, 'zgbsv$NEWLAPACK');
  Pointer(f_zgecon) := GetProcedureAddress(H, 'zgecon$NEWLAPACK');
  Pointer(f_zgees) := GetProcedureAddress(H, 'zgees$NEWLAPACK');
  Pointer(f_zgeev) := GetProcedureAddress(H, 'zgeev$NEWLAPACK');
  Pointer(f_zgehrd) := GetProcedureAddress(H, 'zgehrd$NEWLAPACK');
  Pointer(f_zgels) := GetProcedureAddress(H, 'zgels$NEWLAPACK');
  Pointer(f_zgelsd) := GetProcedureAddress(H, 'zgelsd$NEWLAPACK');
  Pointer(f_zgeqp3) := GetProcedureAddress(H, 'zgeqp3$NEWLAPACK');
  Pointer(f_zgeqrf) := GetProcedureAddress(H, 'zgeqrf$NEWLAPACK');
  Pointer(f_zgesdd) := GetProcedureAddress(H, 'zgesdd$NEWLAPACK');
  Pointer(f_zgesv) := GetProcedureAddress(H, 'zgesv$NEWLAPACK');
  Pointer(f_zgetrf) := GetProcedureAddress(H, 'zgetrf$NEWLAPACK');
  Pointer(f_zgetri) := GetProcedureAddress(H, 'zgetri$NEWLAPACK');
  Pointer(f_zgetrs) := GetProcedureAddress(H, 'zgetrs$NEWLAPACK');
  Pointer(f_zggev) := GetProcedureAddress(H, 'zggev$NEWLAPACK');
  Pointer(f_zgtsv) := GetProcedureAddress(H, 'zgtsv$NEWLAPACK');
  Pointer(f_zheevd) := GetProcedureAddress(H, 'zheevd$NEWLAPACK');
  Pointer(f_zhegvd) := GetProcedureAddress(H, 'zhegvd$NEWLAPACK');
  Pointer(f_zhesv) := GetProcedureAddress(H, 'zhesv$NEWLAPACK');
  Pointer(f_zlange) := GetProcedureAddress(H, 'zlange$NEWLAPACK');
  Pointer(f_zlaset) := GetProcedureAddress(H, 'zlaset$NEWLAPACK');
  Pointer(f_zpotrf) := GetProcedureAddress(H, 'zpotrf$NEWLAPACK');
  Pointer(f_zpotrs) := GetProcedureAddress(H, 'zpotrs$NEWLAPACK');
  Pointer(f_ztrtrs) := GetProcedureAddress(H, 'ztrtrs$NEWLAPACK');
  Pointer(f_zunghr) := GetProcedureAddress(H, 'zunghr$NEWLAPACK');
  Pointer(f_zungqr) := GetProcedureAddress(H, 'zungqr$NEWLAPACK');
end;

function Loaded(const R: string): Boolean;
begin
  case R of
    'cgbsv': Result := Assigned(f_cgbsv);
    'cgecon': Result := Assigned(f_cgecon);
    'cgees': Result := Assigned(f_cgees);
    'cgeev': Result := Assigned(f_cgeev);
    'cgehrd': Result := Assigned(f_cgehrd);
    'cgels': Result := Assigned(f_cgels);
    'cgelsd': Result := Assigned(f_cgelsd);
    'cgeqp3': Result := Assigned(f_cgeqp3);
    'cgeqrf': Result := Assigned(f_cgeqrf);
    'cgesdd': Result := Assigned(f_cgesdd);
    'cgesv': Result := Assigned(f_cgesv);
    'cgetrf': Result := Assigned(f_cgetrf);
    'cgetri': Result := Assigned(f_cgetri);
    'cgetrs': Result := Assigned(f_cgetrs);
    'cggev': Result := Assigned(f_cggev);
    'cgtsv': Result := Assigned(f_cgtsv);
    'cheevd': Result := Assigned(f_cheevd);
    'chegvd': Result := Assigned(f_chegvd);
    'chesv': Result := Assigned(f_chesv);
    'clange': Result := Assigned(f_clange);
    'claset': Result := Assigned(f_claset);
    'cpotrf': Result := Assigned(f_cpotrf);
    'cpotrs': Result := Assigned(f_cpotrs);
    'ctrtrs': Result := Assigned(f_ctrtrs);
    'cunghr': Result := Assigned(f_cunghr);
    'cungqr': Result := Assigned(f_cungqr);
    'dgbsv': Result := Assigned(f_dgbsv);
    'dgecon': Result := Assigned(f_dgecon);
    'dgees': Result := Assigned(f_dgees);
    'dgeev': Result := Assigned(f_dgeev);
    'dgehrd': Result := Assigned(f_dgehrd);
    'dgels': Result := Assigned(f_dgels);
    'dgelsd': Result := Assigned(f_dgelsd);
    'dgeqp3': Result := Assigned(f_dgeqp3);
    'dgeqrf': Result := Assigned(f_dgeqrf);
    'dgesdd': Result := Assigned(f_dgesdd);
    'dgesv': Result := Assigned(f_dgesv);
    'dgetrf': Result := Assigned(f_dgetrf);
    'dgetri': Result := Assigned(f_dgetri);
    'dgetrs': Result := Assigned(f_dgetrs);
    'dggev': Result := Assigned(f_dggev);
    'dgtsv': Result := Assigned(f_dgtsv);
    'dlange': Result := Assigned(f_dlange);
    'dlaset': Result := Assigned(f_dlaset);
    'dorghr': Result := Assigned(f_dorghr);
    'dorgqr': Result := Assigned(f_dorgqr);
    'dormqr': Result := Assigned(f_dormqr);
    'dpotrf': Result := Assigned(f_dpotrf);
    'dpotrs': Result := Assigned(f_dpotrs);
    'dsyev': Result := Assigned(f_dsyev);
    'dsyevd': Result := Assigned(f_dsyevd);
    'dsygvd': Result := Assigned(f_dsygvd);
    'dsysv': Result := Assigned(f_dsysv);
    'dtrtri': Result := Assigned(f_dtrtri);
    'dtrtrs': Result := Assigned(f_dtrtrs);
    'sgbsv': Result := Assigned(f_sgbsv);
    'sgecon': Result := Assigned(f_sgecon);
    'sgees': Result := Assigned(f_sgees);
    'sgeev': Result := Assigned(f_sgeev);
    'sgehrd': Result := Assigned(f_sgehrd);
    'sgels': Result := Assigned(f_sgels);
    'sgelsd': Result := Assigned(f_sgelsd);
    'sgeqp3': Result := Assigned(f_sgeqp3);
    'sgeqrf': Result := Assigned(f_sgeqrf);
    'sgesdd': Result := Assigned(f_sgesdd);
    'sgesv': Result := Assigned(f_sgesv);
    'sgetrf': Result := Assigned(f_sgetrf);
    'sgetri': Result := Assigned(f_sgetri);
    'sgetrs': Result := Assigned(f_sgetrs);
    'sggev': Result := Assigned(f_sggev);
    'sgtsv': Result := Assigned(f_sgtsv);
    'slange': Result := Assigned(f_slange);
    'slaset': Result := Assigned(f_slaset);
    'sorghr': Result := Assigned(f_sorghr);
    'sorgqr': Result := Assigned(f_sorgqr);
    'spotrf': Result := Assigned(f_spotrf);
    'spotrs': Result := Assigned(f_spotrs);
    'ssyevd': Result := Assigned(f_ssyevd);
    'ssygvd': Result := Assigned(f_ssygvd);
    'ssysv': Result := Assigned(f_ssysv);
    'strtrs': Result := Assigned(f_strtrs);
    'zgbsv': Result := Assigned(f_zgbsv);
    'zgecon': Result := Assigned(f_zgecon);
    'zgees': Result := Assigned(f_zgees);
    'zgeev': Result := Assigned(f_zgeev);
    'zgehrd': Result := Assigned(f_zgehrd);
    'zgels': Result := Assigned(f_zgels);
    'zgelsd': Result := Assigned(f_zgelsd);
    'zgeqp3': Result := Assigned(f_zgeqp3);
    'zgeqrf': Result := Assigned(f_zgeqrf);
    'zgesdd': Result := Assigned(f_zgesdd);
    'zgesv': Result := Assigned(f_zgesv);
    'zgetrf': Result := Assigned(f_zgetrf);
    'zgetri': Result := Assigned(f_zgetri);
    'zgetrs': Result := Assigned(f_zgetrs);
    'zggev': Result := Assigned(f_zggev);
    'zgtsv': Result := Assigned(f_zgtsv);
    'zheevd': Result := Assigned(f_zheevd);
    'zhegvd': Result := Assigned(f_zhegvd);
    'zhesv': Result := Assigned(f_zhesv);
    'zlange': Result := Assigned(f_zlange);
    'zlaset': Result := Assigned(f_zlaset);
    'zpotrf': Result := Assigned(f_zpotrf);
    'zpotrs': Result := Assigned(f_zpotrs);
    'ztrtrs': Result := Assigned(f_ztrtrs);
    'zunghr': Result := Assigned(f_zunghr);
    'zungqr': Result := Assigned(f_zungqr);
  else Result := False;
  end;
end;

function Shim(const R: string): Pointer;
begin
  case R of
    'cgbsv': Result := @L_cgbsv;
    'cgecon': Result := @L_cgecon;
    'cgees': Result := @L_cgees;
    'cgeev': Result := @L_cgeev;
    'cgehrd': Result := @L_cgehrd;
    'cgels': Result := @L_cgels;
    'cgelsd': Result := @L_cgelsd;
    'cgeqp3': Result := @L_cgeqp3;
    'cgeqrf': Result := @L_cgeqrf;
    'cgesdd': Result := @L_cgesdd;
    'cgesv': Result := @L_cgesv;
    'cgetrf': Result := @L_cgetrf;
    'cgetri': Result := @L_cgetri;
    'cgetrs': Result := @L_cgetrs;
    'cggev': Result := @L_cggev;
    'cgtsv': Result := @L_cgtsv;
    'cheevd': Result := @L_cheevd;
    'chegvd': Result := @L_chegvd;
    'chesv': Result := @L_chesv;
    'clange': Result := @L_clange;
    'claset': Result := @L_claset;
    'cpotrf': Result := @L_cpotrf;
    'cpotrs': Result := @L_cpotrs;
    'ctrtrs': Result := @L_ctrtrs;
    'cunghr': Result := @L_cunghr;
    'cungqr': Result := @L_cungqr;
    'dgbsv': Result := @L_dgbsv;
    'dgecon': Result := @L_dgecon;
    'dgees': Result := @L_dgees;
    'dgeev': Result := @L_dgeev;
    'dgehrd': Result := @L_dgehrd;
    'dgels': Result := @L_dgels;
    'dgelsd': Result := @L_dgelsd;
    'dgeqp3': Result := @L_dgeqp3;
    'dgeqrf': Result := @L_dgeqrf;
    'dgesdd': Result := @L_dgesdd;
    'dgesv': Result := @L_dgesv;
    'dgetrf': Result := @L_dgetrf;
    'dgetri': Result := @L_dgetri;
    'dgetrs': Result := @L_dgetrs;
    'dggev': Result := @L_dggev;
    'dgtsv': Result := @L_dgtsv;
    'dlange': Result := @L_dlange;
    'dlaset': Result := @L_dlaset;
    'dorghr': Result := @L_dorghr;
    'dorgqr': Result := @L_dorgqr;
    'dormqr': Result := @L_dormqr;
    'dpotrf': Result := @L_dpotrf;
    'dpotrs': Result := @L_dpotrs;
    'dsyev': Result := @L_dsyev;
    'dsyevd': Result := @L_dsyevd;
    'dsygvd': Result := @L_dsygvd;
    'dsysv': Result := @L_dsysv;
    'dtrtri': Result := @L_dtrtri;
    'dtrtrs': Result := @L_dtrtrs;
    'sgbsv': Result := @L_sgbsv;
    'sgecon': Result := @L_sgecon;
    'sgees': Result := @L_sgees;
    'sgeev': Result := @L_sgeev;
    'sgehrd': Result := @L_sgehrd;
    'sgels': Result := @L_sgels;
    'sgelsd': Result := @L_sgelsd;
    'sgeqp3': Result := @L_sgeqp3;
    'sgeqrf': Result := @L_sgeqrf;
    'sgesdd': Result := @L_sgesdd;
    'sgesv': Result := @L_sgesv;
    'sgetrf': Result := @L_sgetrf;
    'sgetri': Result := @L_sgetri;
    'sgetrs': Result := @L_sgetrs;
    'sggev': Result := @L_sggev;
    'sgtsv': Result := @L_sgtsv;
    'slange': Result := @L_slange;
    'slaset': Result := @L_slaset;
    'sorghr': Result := @L_sorghr;
    'sorgqr': Result := @L_sorgqr;
    'spotrf': Result := @L_spotrf;
    'spotrs': Result := @L_spotrs;
    'ssyevd': Result := @L_ssyevd;
    'ssygvd': Result := @L_ssygvd;
    'ssysv': Result := @L_ssysv;
    'strtrs': Result := @L_strtrs;
    'zgbsv': Result := @L_zgbsv;
    'zgecon': Result := @L_zgecon;
    'zgees': Result := @L_zgees;
    'zgeev': Result := @L_zgeev;
    'zgehrd': Result := @L_zgehrd;
    'zgels': Result := @L_zgels;
    'zgelsd': Result := @L_zgelsd;
    'zgeqp3': Result := @L_zgeqp3;
    'zgeqrf': Result := @L_zgeqrf;
    'zgesdd': Result := @L_zgesdd;
    'zgesv': Result := @L_zgesv;
    'zgetrf': Result := @L_zgetrf;
    'zgetri': Result := @L_zgetri;
    'zgetrs': Result := @L_zgetrs;
    'zggev': Result := @L_zggev;
    'zgtsv': Result := @L_zgtsv;
    'zheevd': Result := @L_zheevd;
    'zhegvd': Result := @L_zhegvd;
    'zhesv': Result := @L_zhesv;
    'zlange': Result := @L_zlange;
    'zlaset': Result := @L_zlaset;
    'zpotrf': Result := @L_zpotrf;
    'zpotrs': Result := @L_zpotrs;
    'ztrtrs': Result := @L_ztrtrs;
    'zunghr': Result := @L_zunghr;
    'zungqr': Result := @L_zungqr;
  else Result := nil;
  end;
end;

var
  Handle: TLibHandle = NilHandle;
  Tried: Boolean = False;

procedure EnsureLoaded;
begin
  if Tried then Exit;
  Tried := True;
  {$IFDEF DARWIN}
  Handle := LoadLibrary(AcceleratePath);
  if Handle <> NilHandle then
    LoadAll(Handle);
  {$ENDIF}
end;

function AccelLapackAvailable: Boolean;
begin
  EnsureLoaded;
  Result := Loaded('dgesdd');
end;

function AccelLapackeProc(const Name: AnsiString): Pointer;
var
  R: string;
begin
  Result := nil;
  R := LowerCase(Name);
  if Copy(R, 1, 8) <> 'lapacke_' then Exit;
  Delete(R, 1, 8);
  EnsureLoaded;
  if Loaded(R) then
    Result := Shim(R);
end;

{$IFDEF DARWIN}
initialization
  { Accelerate's kernels expect C's FP environment, not FPC's AArch64 one
    with exception traps armed - the same reason AccelerateSparse.pas and
    MetalAPI.pas mask them (see AccelerateSparse.pas's initialization).
    LAPACK makes infinities and NaNs on purpose (?lamch, scaling, ?gecon's
    estimator). }
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide,
                    exOverflow, exUnderflow, exPrecision]);
{$ENDIF}
end.

