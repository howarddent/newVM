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

unit newVMsparse;

{*******************************************************************************

     Sparse double-precision real matrix object, leveraging Intel MKL's
     PARDISO (direct) and RCI ISS FGMRES (iterative) sparse solvers.

     Companion to newVM.pas (dense double real) - double-precision real
     only, deliberately not a fifth member of the newVM/newVMSingle/
     newVMComplex/newVMComplexSingle duplicated family (sparse solvers are
     an MKL-exclusive capability with no OpenBLAS/ArmPL/Accelerate
     equivalent, unlike the dense BLAS/LAPACK/VML routines those four units
     share). Written for the Delphi_OOFEM/FEM4 port (see that project's
     Source/ tree) but has no dependency on it - a general-purpose sparse
     type for this repo.

     TVMSparseMtx stores CSR (compressed sparse row), 0-based, matching
     newVM.pas's own row-major/0-based convention throughout - not MtxVec's
     CSC, since CSR is what PARDISO/RCI FGMRES want natively (no transpose
     step needed at the solver boundary). The only construction path is
     TripletsToSparse (bulk COO->CSR, duplicate (row,col) entries summed) -
     every sparse matrix this repo's FEM4 port builds is assembled that
     way, once per (re-)assembly, never incrementally.

     Two solver entry points:
       - PardisoSolve(A, B, SymmetricPosDef) - direct solve via MKL PARDISO.
         SymmetricPosDef=True uses mtype=2 (extracts/passes the upper
         triangle only, as PARDISO requires for symmetric types);
         SymmetricPosDef=False uses mtype=11 (general unsymmetric, full
         matrix). One-shot phase=13 (analysis+factorisation+solve combined)
         - simplicity over the performance of caching a factorisation
         across repeated solves against the same sparsity pattern.
       - FGMRESSolve(A, B, UseILU0, MaxIter, Tol) - MKL RCI ISS FGMRES,
         optionally ILU0-preconditioned (dcsrilu0), via the standard
         reverse-communication loop (dfgmres_init/dfgmres_check/dfgmres/
         dfgmres_get) driving mkl_dcsrgemv (RCI_request=1, matrix-vector
         product) and mkl_dcsrtrsv (RCI_request=3, apply the ILU0
         preconditioner via two triangular solves).
     Both raise a plain Exception on any MKL error/info code - the FEM4
     code this replaces never checked a return code from its own .Solve
     calls, so this is a small correctness improvement, not a behaviour
     change to preserve.

*******************************************************************************}

{$mode delphi}{$H+}

interface

{ Must precede the uses clause: HAVE_ACCELERATE_SPARSE decides whether
  AccelerateSparse is used at all, and a define introduced after the clause
  is parsed comes too late to affect it. }
{$I newVMConfig.inc}

uses
  Classes, SysUtils, Math, OneAPI, newVM
  {$IFDEF HAVE_ACCELERATE_SPARSE}, AccelerateSparse{$ENDIF};

type
  { Generic dynamic-array aliases - Dew MtxVec's Math387 unit declared
    TIntegerArray/TDoubleArray for its own triplet/BC-array plumbing, and
    CXS.FEMLAP.MtxVecExtra.pas declared TBooleanArray/PBooleanArray
    alongside its own (now-absorbed, see SetDiagonal below) SetDiagonal
    helper - all three typedef'd here so code ported from either
    convention needs no signature changes, even though these are just
    plain FPC dynamic arrays underneath. }
  TIntegerArray = array of Integer;
  TDoubleArray = array of Double;
{$IFDEF HAVE_ACCELERATE_SPARSE}
  { A matrix in the compressed-COLUMN form Accelerate's sparse solvers
    take, converted from TVMSparseMtx's CSR by ToCSC below. Held by value
    in TPardisoFactor because Accelerate's SparseMatrixStructure only
    POINTS at these three arrays - it never copies them - so they must
    outlive the factorisation that was built from them. }
  TAccelCSC = record
    ColStart: array of Int64;     //length Cols+1 (C long, 64-bit)
    RowIdx: array of LongInt;     //length NonZeros (C int, 32-bit)
    Values: array of Double;
  end;
{$ENDIF}
  TBooleanArray = array of Boolean;
  PBooleanArray = ^TBooleanArray;

  { TVMSparseMtx }

  TVMSparseMtx = record
  private
    FRowPtr: array of Integer;   //CSR row pointers, 0-based, length Rows+1
    FColInd: array of Integer;   //CSR column indices, 0-based, length NonZeros; sorted ascending within each row
    FValues: array of Double;    //CSR values, length NonZeros, parallel to FColInd
    FRows, FCols: Integer;
    function GetNonZeros: Integer;
  public
    property Rows: Integer read FRows;
    property Cols: Integer read FCols;
    property NonZeros: Integer read GetNonZeros;
    { The CSR arrays, read-only, for solvers in other units
      (newVMsparseSolvers): RowPtrData has Rows+1 entries, the other two
      NonZeros. Nil for a matrix with no stored entries. }
    function RowPtrData: PInteger;
    function ColIndData: PInteger;
    function ValuesData: PDouble;
  end;

{ Bulk COO (triplet) -> CSR constructor - the only way to build a
  TVMSparseMtx. Duplicate (RowIdx[i],ColIdx[i]) pairs have their Val[i]
  summed (matches how FEM4's TAssembly.Add emits one triplet per
  element-pair per element - the same global (i,j) legitimately
  accumulates contributions from multiple elements). }
function TripletsToSparse(Rows, Cols: Integer; const RowIdx, ColIdx: TIntegerArray; const Val: TDoubleArray): TVMSparseMtx;

{ Extracts A's diagonal into a dense (Rows,1) TVMobj - replaces MtxVec's
  A.Diag(diag, 0). Named SparseDiag (not Diag) to avoid colliding with
  newVM.pas's own Diag (dense column-vector -> diagonal-matrix - the
  opposite operation) now that this unit uses newVM. }
function SparseDiag(const A: TVMSparseMtx): TVMobj;

{ Overwrites A's diagonal in place with Diag's values - direct port of
  Delphi_OOFEM/FEM4's CXS.FEMLAP.MtxVecExtra.SetDiagonal, now walking CSR
  (FRowPtr/FColInd) instead of MtxVec's CSC (.ap/.ai). Used by the FEM4
  port's penalty-method Dirichlet BC imposition. }
procedure SetDiagonal(var A: TVMSparseMtx; const Diag: TVMobj);

{ New values for A's stored entries, its pattern unchanged: Val holds
  NonZeros numbers in A's own storage order - row by row, columns
  ascending within a row, the order TripletsToSparse sorts them into. For
  Newton iterations on a fixed pattern: build A once with TripletsToSparse,
  then refill it here and TPardisoFactor.Refactor it, instead of
  rebuilding the CSR arrays every iteration. A copy of A taken before
  keeps its old values (the values array is made unique first). }
procedure SetSparseValues(var A: TVMSparseMtx; const Val: TDoubleArray);

{ A+B, both same shape - replaces MtxVec's 3-arg sparse .Add(A,B,nzHint);
  no hint needed, CSR merge sizes itself. Used by transient/nonlinear FEM4
  solves to combine mass+stiffness into one effective system matrix every
  step. }
function SparseAdd(const A, B: TVMSparseMtx): TVMSparseMtx;

{ alpha*A + beta*B, both the same shape, on the union of their patterns
  (an entry whose sum happens to be zero is kept, so the result's pattern
  depends on the operands' patterns only - what TPardisoFactor.Refactor
  needs). Added for newVMode's sparse steppers: M/(gamma h) - J. }
function SparseCombine(alpha: Double; const A: TVMSparseMtx; beta: Double; const B: TVMSparseMtx): TVMSparseMtx;

{ The N x N identity. }
function SparseIdentity(N: Integer): TVMSparseMtx;

{ True when A and B have the same shape and the same stored entries. }
function SparseSamePattern(const A, B: TVMSparseMtx): Boolean;

{ Sparse matrix x dense vector product, A*X - via the Inspector-Executor
  Sparse BLAS (mkl_sparse_d_create_csr/mkl_sparse_d_mv), the same
  machinery FGMRESSolve's own RCI_request=1 step already uses internally.
  Replaces MtxVec's TSparseMtx.MulLeft(v, out b) - used by FEM4's
  transient solves to form b := MassMatrix*PreviousTemperature every
  step. X and the result are (N,1) or (1,N) vectors. }
function SparseMatMult(const A: TVMSparseMtx; const X: TVMobj): TVMobj;

{ Direct sparse solve via MKL PARDISO. B and the result are (N,1) or (1,N)
  vectors (single right-hand side - the only shape FEM4 ever calls with).
  SymmetricPosDef picks PARDISO's mtype (2 vs 11) - see header comment. }
function PardisoSolve(const A: TVMSparseMtx; const B: TVMobj; SymmetricPosDef: Boolean): TVMobj;

{ A PARDISO factorisation kept for repeated solves against the same matrix
  - time stepping with a fixed step, where PardisoSolve would refactorise
  every step. Create analyses and factorises (phases 11, 22), Solve runs
  phase 33 only, Free releases PARDISO's memory (phase -1). MType is
  PARDISO's: 11 real unsymmetric (the safe choice), 2 real symmetric
  positive definite or -2 real symmetric indefinite, the last two given
  the full matrix (the upper triangle is extracted here). The matrix
  arrays are copied, so A may change or go out of scope afterwards. }
type
  TPardisoFactor = class
  private
    FA: TVMSparseMtx;
    FMType, FN: Integer;
  {$IFDEF HAVE_MKL}
    pt: array[0..63] of Pointer;
    iparm: array[0..63] of Integer;
    FPerm: array of Integer;
    procedure Call(Phase: Integer; B, X: PDouble; NRHS: Integer; out Error: Integer);
  {$ELSE}
    { Accelerate's two-stage factorisation, the direct analogue of PARDISO's
      pt/iparm pair: FSym is phase 11's output and FNum phase 22's, kept
      alive together so Solve is phase 33 alone. FStore is the factor
      storage this unit allocates itself (the private entry points, unlike
      the inline public ones, do not allocate it) and must therefore free. }
    FSym: SparseOpaqueSymbolicFactorization;
    FNum: SparseOpaqueFactorization_Double;
    FStore: Pointer;
    FCSC: TAccelCSC;
  {$ENDIF}
  public
    constructor Create(const A: TVMSparseMtx; MType: Integer = 11);
    destructor Destroy; override;
    { B (N,1) or (1,N); the result is (N,1). B is not changed. }
    function Solve(const B: TVMobj): TVMobj;
    { New values on the same sparsity pattern (same Rows and stored
      entries as the matrix given to Create): numerical factorisation
      only (phase 22), reusing the analysis - for Newton iterations,
      where the pattern is fixed and the reordering would otherwise be
      repeated every time. }
    procedure Refactor(const A: TVMSparseMtx);
    { Several right-hand sides at once: B is (N, k), one in each column,
      and so is the result. With MKL one call to PARDISO; with Accelerate
      a loop over Solve. }
    function SolveMulti(const B: TVMobj): TVMobj;
  {$IFDEF HAVE_MKL}
    { Solves A' x = b with the factorisation of A (PARDISO's iparm(12)).
      MKL only. }
    function SolveTranspose(const B: TVMobj): TVMobj;
    { The numbers of positive and negative eigenvalues of A, which the
      symmetric indefinite factorisation (MType -2) counts as it goes
      (PARDISO's iparm(22), iparm(23)). MKL only. The number of
      eigenvalues below sigma is Negative for A - sigma I. }
    procedure Inertia(out Positive, Negative: Integer);
  {$ENDIF}
    property N: Integer read FN;
  end;

{ Iterative sparse solve via MKL RCI ISS FGMRES, optionally ILU0-
  preconditioned. Same B/result shape convention as PardisoSolve. }
function FGMRESSolve(const A: TVMSparseMtx; const B: TVMobj; UseILU0: Boolean = True; MaxIter: Integer = 500; Tol: Double = 1e-8; Restart: Integer = 150): TVMobj;

{ MKL's global OpenMP thread count - applies to every MKL routine
  (PARDISO, sparse BLAS, and the dense BLAS/LAPACK in newVM.pas alike).
  MKL defaults to one thread per physical core; NumThreads <= 0 restores
  that default. GetMKLThreads reports the current setting. While MKL's
  dynamic mode is on (its default), requests above the physical core count
  are capped to it - SetMKLThreads(24) on a 12-core/24-thread CPU still
  reports 12, since MKL deliberately avoids SMT siblings. }
procedure SetMKLThreads(NumThreads: Integer);
function GetMKLThreads: Integer;

implementation

{$IFDEF HAVE_MKL}
procedure SetMKLThreads(NumThreads: Integer);
begin
  if NumThreads < 0 then NumThreads := 0; //MKL treats 0 as "reset to default"
  MKL_Set_Num_Threads(NumThreads);
end;

function GetMKLThreads: Integer;
begin
  result := MKL_Get_Max_Threads;
end;
{$ELSE}
{ Accelerate has no global thread-count control to match MKL's: its sparse
  solvers pick their own parallelism internally, and the only documented
  lever is the VECLIB_MAXIMUM_THREADS environment variable, which is read
  once at load time and so cannot be changed by a call like this one. These
  two therefore keep the MKL names and the MKL contract as seen by a caller
  - set a value, read the same value back, 0 restores the default - but the
  setting is ADVISORY on this platform: it does not change how many threads
  Accelerate actually uses. Kept rather than removed because they are part
  of this unit's published interface and FEM4 calls them; a caller reading
  GetMKLThreads to size its own work would be misled on Darwin, so don't.
  The default reported is the physical core count, which is what MKL would
  report on the same machine. }
var
  GAccelThreads: Integer = 0;   //0 = default

{ FPC 3.2.4's System.CPUCount returns 1 on this Darwin/AArch64 build - the
  same wrong answer TThread.ProcessorCount gives on Linux (see the
  Defibrillation/HFJV notes in CLAUDE.md) - so the core count comes
  straight from libc's sysctlbyname, which is correct on every Mac. }
function sysctlbyname(name: PAnsiChar; oldp: Pointer; oldlenp: PNativeUInt;
  newp: Pointer; newlen: NativeUInt): LongInt; cdecl; external name 'sysctlbyname';

function AccelDefaultThreads: Integer;
var
  n: LongInt;
  len: NativeUInt;
begin
  n := 0; len := SizeOf(n);
  if (sysctlbyname('hw.physicalcpu', @n, @len, nil, 0) = 0) and (n > 0) then
    result := n
  else
    result := 1;
end;

procedure SetMKLThreads(NumThreads: Integer);
begin
  if NumThreads < 0 then NumThreads := 0;
  GAccelThreads := NumThreads;
end;

function GetMKLThreads: Integer;
begin
  if GAccelThreads > 0 then result := GAccelThreads
  else result := AccelDefaultThreads;
end;
{$ENDIF}

{ TVMSparseMtx }

function TVMSparseMtx.GetNonZeros: Integer;
begin
  result := Length(FValues);
end;

function TVMSparseMtx.RowPtrData: PInteger;
begin
  if Length(FRowPtr) = 0 then result := nil else result := @FRowPtr[0];
end;

function TVMSparseMtx.ColIndData: PInteger;
begin
  if Length(FColInd) = 0 then result := nil else result := @FColInd[0];
end;

function TVMSparseMtx.ValuesData: PDouble;
begin
  if Length(FValues) = 0 then result := nil else result := @FValues[0];
end;

function TripletsToSparse(Rows, Cols: Integer; const RowIdx, ColIdx: TIntegerArray; const Val: TDoubleArray): TVMSparseMtx;
const
  s = 'Function TripletsToSparse : ';
var
  nnzIn, i, r, c, j, dst: Integer;
  rowStart, rowStart2: array of Integer; //rowStart2 is a scratch cursor copy of rowStart
  tmpColInd: array of Integer;
  tmpValues: array of Double;
  v: Double;
begin
  nnzIn := Length(RowIdx);
  assert((Rows > 0) and (Cols > 0), s+'Rows and Cols must be > 0');
  assert(Length(ColIdx) = nnzIn, s+'ColIdx must be the same length as RowIdx');
  assert(Length(Val) = nnzIn, s+'Val must be the same length as RowIdx');

  //1. Count entries per row, turn into a CSR-shaped prefix-sum row pointer
  //   for the UNMERGED (duplicates kept) triplet layout.
  SetLength(rowStart, Rows+1);
  for i := 0 to nnzIn-1 do
  begin
    assert((RowIdx[i] >= 0) and (RowIdx[i] < Rows), s+'RowIdx out of range');
    assert((ColIdx[i] >= 0) and (ColIdx[i] < Cols), s+'ColIdx out of range');
    Inc(rowStart[RowIdx[i]+1]);
  end;
  for r := 1 to Rows do rowStart[r] := rowStart[r] + rowStart[r-1];

  //2. Scatter triplets into row-bucketed (unmerged) order.
  SetLength(tmpColInd, nnzIn);
  SetLength(tmpValues, nnzIn);
  SetLength(rowStart2, Rows);
  for r := 0 to Rows-1 do rowStart2[r] := rowStart[r];
  for i := 0 to nnzIn-1 do
  begin
    r := RowIdx[i];
    dst := rowStart2[r];
    tmpColInd[dst] := ColIdx[i];
    tmpValues[dst] := Val[i];
    rowStart2[r] := dst + 1;
  end;

  //3. Per row: insertion-sort by column (FEM stencils are narrow, so this
  //   is fine - no need for a general-purpose sort here), then merge
  //   adjacent equal columns by summing, writing straight into the result.
  result.FRows := Rows;
  result.FCols := Cols;
  SetLength(result.FRowPtr, Rows+1);
  SetLength(result.FColInd, nnzIn); //upper bound; trimmed below
  SetLength(result.FValues, nnzIn);
  dst := 0;
  result.FRowPtr[0] := 0;
  for r := 0 to Rows-1 do
  begin
    for i := rowStart[r]+1 to rowStart[r+1]-1 do
    begin
      c := tmpColInd[i];
      v := tmpValues[i];
      j := i-1;
      while (j >= rowStart[r]) and (tmpColInd[j] > c) do
      begin
        tmpColInd[j+1] := tmpColInd[j];
        tmpValues[j+1] := tmpValues[j];
        Dec(j);
      end;
      tmpColInd[j+1] := c;
      tmpValues[j+1] := v;
    end;

    i := rowStart[r];
    while i <= rowStart[r+1]-1 do
    begin
      c := tmpColInd[i];
      v := tmpValues[i];
      Inc(i);
      while (i <= rowStart[r+1]-1) and (tmpColInd[i] = c) do
      begin
        v := v + tmpValues[i];
        Inc(i);
      end;
      result.FColInd[dst] := c;
      result.FValues[dst] := v;
      Inc(dst);
    end;
    result.FRowPtr[r+1] := dst;
  end;
  SetLength(result.FColInd, dst);
  SetLength(result.FValues, dst);
end;

function SparseDiag(const A: TVMSparseMtx): TVMobj;
const
  s = 'Function SparseDiag : ';
var
  r, k: Integer;
begin
  assert(A.Rows = A.Cols, s+'A must be square');
  result := TVMobj.Create(A.Rows, 1);
  for r := 0 to A.Rows-1 do
    for k := A.FRowPtr[r] to A.FRowPtr[r+1]-1 do
      if A.FColInd[k] = r then
        result[r,0] := A.FValues[k];
end;

procedure SetDiagonal(var A: TVMSparseMtx; const Diag: TVMobj);
const
  s = 'Procedure SetDiagonal : ';
var
  r, k: Integer;
begin
  assert(Diag.Rows*Diag.Cols = A.Rows, s+'Diag''s length must equal A.Rows');
  for r := 0 to A.Rows-1 do
    for k := A.FRowPtr[r] to A.FRowPtr[r+1]-1 do
      if A.FColInd[k] = r then
        A.FValues[k] := Diag.DataPtr[r];
end;

procedure SetSparseValues(var A: TVMSparseMtx; const Val: TDoubleArray);
const
  s = 'Procedure SetSparseValues : ';
begin
  assert(Length(Val) = A.NonZeros, s+'Val must hold one value for each of A''s NonZeros stored entries');
  if Length(Val) = 0 then Exit;
  //SetLength to the same length makes FValues unique, so a record copied
  //from A before this call (sharing the array) keeps its values
  SetLength(A.FValues, Length(A.FValues));
  Move(Val[0], A.FValues[0], Length(Val)*SizeOf(Double));
end;

function SparseAdd(const A, B: TVMSparseMtx): TVMSparseMtx;
const
  s = 'Function SparseAdd : ';
var
  r, ka, kb, dst, maxNnz: Integer;
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s+'A and B must be the same shape');
  result.FRows := A.Rows;
  result.FCols := A.Cols;
  maxNnz := A.NonZeros + B.NonZeros;
  SetLength(result.FRowPtr, A.Rows+1);
  SetLength(result.FColInd, maxNnz);
  SetLength(result.FValues, maxNnz);
  dst := 0;
  result.FRowPtr[0] := 0;
  for r := 0 to A.Rows-1 do
  begin
    ka := A.FRowPtr[r];
    kb := B.FRowPtr[r];
    while (ka < A.FRowPtr[r+1]) or (kb < B.FRowPtr[r+1]) do
    begin
      if (kb >= B.FRowPtr[r+1]) or ((ka < A.FRowPtr[r+1]) and (A.FColInd[ka] < B.FColInd[kb])) then
      begin
        result.FColInd[dst] := A.FColInd[ka];
        result.FValues[dst] := A.FValues[ka];
        Inc(ka); Inc(dst);
      end
      else if (ka >= A.FRowPtr[r+1]) or ((kb < B.FRowPtr[r+1]) and (B.FColInd[kb] < A.FColInd[ka])) then
      begin
        result.FColInd[dst] := B.FColInd[kb];
        result.FValues[dst] := B.FValues[kb];
        Inc(kb); Inc(dst);
      end
      else
      begin
        result.FColInd[dst] := A.FColInd[ka];
        result.FValues[dst] := A.FValues[ka] + B.FValues[kb];
        Inc(ka); Inc(kb); Inc(dst);
      end;
    end;
    result.FRowPtr[r+1] := dst;
  end;
  SetLength(result.FColInd, dst);
  SetLength(result.FValues, dst);
end;

function SparseCombine(alpha: Double; const A: TVMSparseMtx; beta: Double; const B: TVMSparseMtx): TVMSparseMtx;
var
  SA, SB: TVMSparseMtx;
  i: Integer;
begin
  SA := A; SB := B;                      // headers; the value arrays are copied
  SA.FValues := Copy(A.FValues);
  SB.FValues := Copy(B.FValues);
  for i := 0 to High(SA.FValues) do SA.FValues[i] := alpha * SA.FValues[i];
  for i := 0 to High(SB.FValues) do SB.FValues[i] := beta * SB.FValues[i];
  result := SparseAdd(SA, SB);
end;

function SparseIdentity(N: Integer): TVMSparseMtx;
var
  i: Integer;
begin
  result.FRows := N;
  result.FCols := N;
  SetLength(result.FRowPtr, N+1);
  SetLength(result.FColInd, N);
  SetLength(result.FValues, N);
  for i := 0 to N-1 do
  begin
    result.FRowPtr[i] := i;
    result.FColInd[i] := i;
    result.FValues[i] := 1;
  end;
  result.FRowPtr[N] := N;
end;

function SparseSamePattern(const A, B: TVMSparseMtx): Boolean;
var
  i: Integer;
begin
  result := (A.Rows = B.Rows) and (A.Cols = B.Cols) and (A.NonZeros = B.NonZeros);
  if not result then Exit;
  for i := 0 to A.Rows do
    if A.FRowPtr[i] <> B.FRowPtr[i] then Exit(False);
  for i := 0 to A.NonZeros-1 do
    if A.FColInd[i] <> B.FColInd[i] then Exit(False);
end;

{ Filters A down to its upper triangle (col >= row), including the
  diagonal - what PARDISO's mtype=2 (symmetric positive definite) requires
  (only one triangle stored). Relies on each row's entries being
  column-sorted, an invariant TripletsToSparse and SparseAdd both
  maintain. }
function ExtractUpperCSR(const A: TVMSparseMtx): TVMSparseMtx;
var
  r, k, dst: Integer;
begin
  result.FRows := A.Rows;
  result.FCols := A.Cols;
  SetLength(result.FRowPtr, A.Rows+1);
  SetLength(result.FColInd, A.NonZeros);
  SetLength(result.FValues, A.NonZeros);
  dst := 0;
  result.FRowPtr[0] := 0;
  for r := 0 to A.Rows-1 do
  begin
    for k := A.FRowPtr[r] to A.FRowPtr[r+1]-1 do
      if A.FColInd[k] >= r then
      begin
        result.FColInd[dst] := A.FColInd[k];
        result.FValues[dst] := A.FValues[k];
        Inc(dst);
      end;
    result.FRowPtr[r+1] := dst;
  end;
  SetLength(result.FColInd, dst);
  SetLength(result.FValues, dst);
end;

{$IFNDEF HAVE_MKL}
{ CSR -> CSC, the one adaptation Accelerate's sparse API forces on this
  unit: SparseMatrixStructure is compressed-COLUMN (columnStarts/rowIndices)
  while TVMSparseMtx is compressed-row. A counting sort over the column
  indices, O(NonZeros), and since CSR walks rows in order the entries land
  in each column sorted ascending by row - which is the invariant
  Accelerate wants and the mirror of the one TripletsToSparse maintains.

  LowerOnly additionally drops everything above the diagonal, for the
  symmetric factorisations: Accelerate takes one triangle, exactly as
  PARDISO's mtype 2/-2 do, so this is the direct counterpart of
  ExtractUpperCSR above (lower rather than upper because the CSC of a
  symmetric matrix's lower triangle is what the Cholesky/LDLT path wants).

  columnStarts is Int64 (C long) while rowIndices is LongInt (C int) - the
  widths really are different, see AccelerateSparse.pas. }
function ToCSC(const A: TVMSparseMtx; LowerOnly: Boolean): TAccelCSC;
var
  i, r, c, k, nnz, dst: Integer;
  cursor: array of Integer;
begin
  SetLength(result.ColStart, A.Cols + 1);
  SetLength(cursor, A.Cols + 1);
  for i := 0 to A.Cols do begin result.ColStart[i] := 0; cursor[i] := 0; end;

  //Pass 1: count entries per column.
  nnz := 0;
  for r := 0 to A.Rows - 1 do
    for k := A.FRowPtr[r] to A.FRowPtr[r+1] - 1 do
    begin
      c := A.FColInd[k];
      if LowerOnly and (r < c) then Continue;   //keep the lower triangle
      Inc(cursor[c]);
      Inc(nnz);
    end;

  //Prefix sum into ColStart, with cursor left as a per-column write head.
  dst := 0;
  for c := 0 to A.Cols - 1 do
  begin
    result.ColStart[c] := dst;
    Inc(dst, cursor[c]);
    cursor[c] := result.ColStart[c];
  end;
  result.ColStart[A.Cols] := dst;

  //Pass 2: scatter. Rows are visited in ascending order, so each column's
  //row indices come out ascending with no sort.
  SetLength(result.RowIdx, nnz);
  SetLength(result.Values, nnz);
  for r := 0 to A.Rows - 1 do
    for k := A.FRowPtr[r] to A.FRowPtr[r+1] - 1 do
    begin
      c := A.FColInd[k];
      if LowerOnly and (r < c) then Continue;
      result.RowIdx[cursor[c]] := r;
      result.Values[cursor[c]] := A.FValues[k];
      Inc(cursor[c]);
    end;
end;

{ Refills an existing TAccelCSC from A's values, in the very arrays an
  Accelerate SparseMatrixStructure already points at - so a kept symbolic
  factorisation stays valid across it. A must have the pattern C was built
  from (TPardisoFactor.Refactor's own contract); the counting sort of
  ToCSC is repeated rather than cached, which for an unchanged pattern
  reproduces exactly the same ColStart/RowIdx, and the asserts check that
  as it goes rather than trusting the caller. O(NonZeros), negligible
  against the factorisation it feeds. }
procedure ToCSCValues(const A: TVMSparseMtx; LowerOnly: Boolean; var C: TAccelCSC);
const
  s = 'ToCSCValues : ';
var
  i, r, col, k, nnz: Integer;
  cursor: array of Integer;
begin
  assert(Length(C.ColStart) = A.Cols + 1, s+'A must have the pattern C was built from');
  SetLength(cursor, A.Cols);
  for i := 0 to A.Cols - 1 do cursor[i] := C.ColStart[i];

  nnz := 0;
  for r := 0 to A.Rows - 1 do
    for k := A.FRowPtr[r] to A.FRowPtr[r+1] - 1 do
    begin
      col := A.FColInd[k];
      if LowerOnly and (r < col) then Continue;   //keep the lower triangle
      assert((cursor[col] < C.ColStart[col+1]) and (C.RowIdx[cursor[col]] = r),
        s+'A must have the pattern C was built from');
      C.Values[cursor[col]] := A.FValues[k];
      Inc(cursor[col]);
      Inc(nnz);
    end;
  assert(nnz = Length(C.RowIdx), s+'A must have the pattern C was built from');
end;

{ Fills an Accelerate SparseMatrix_Double view onto an already-built
  TAccelCSC. The CSC arrays are referenced, not copied, so C must outlive
  every call that uses the returned record. }
function AccelMatrix(const C: TAccelCSC; Rows, Cols: Integer;
  Symmetric: Boolean): SparseMatrix_Double;
begin
  result.structure.rowCount := Rows;
  result.structure.columnCount := Cols;
  result.structure.columnStarts := @C.ColStart[0];
  result.structure.rowIndices := @C.RowIdx[0];
  result.structure.blockSize := 1;
  if Symmetric then
    result.structure.attributes := MakeAttributes(SparseSymmetric, SparseLowerTriangle)
  else
    result.structure.attributes := MakeAttributes(SparseOrdinary);
  result.data := @C.Values[0];
end;

{ A single (n,1) right-hand side or solution, as the DenseMatrix form
  _SparseSolveOpaque_Double takes. }
function AccelVector(P: PDouble; n: Integer): DenseMatrix_Double;
begin
  result.rowCount := n;
  result.columnCount := 1;
  result.columnStride := n;
  result.attributes := MakeAttributes(SparseOrdinary);
  result.data := P;
end;
{$ENDIF}

function SparseMatMult(const A: TVMSparseMtx; const X: TVMobj): TVMobj;
const
  s = 'Function SparseMatMult : ';
{$IFDEF HAVE_MKL}
var
  n, st: Integer;
  Ahandle: Pointer;
  descrGeneral: TMKLMatrixDescr;
begin
  assert(A.Cols = X.Rows*X.Cols, s+'X''s length must equal A.Cols');
  n := A.Rows;

  Ahandle := nil;
  st := mkl_sparse_d_create_csr(@Ahandle, SPARSE_INDEX_BASE_ZERO, A.Rows, A.Cols,
    @A.FRowPtr[0], @A.FRowPtr[1], @A.FColInd[0], @A.FValues[0]);
  if st <> SPARSE_STATUS_SUCCESS then
    raise Exception.Create(s + 'mkl_sparse_d_create_csr failed, status ' + IntToStr(st));
  descrGeneral.mtype := SPARSE_MATRIX_TYPE_GENERAL;
  descrGeneral.mode := 0;
  descrGeneral.diag := 0;

  //No mv hint/optimize here: the handle lives for exactly one call, and
  //the analysis would cost more than it saves. mkl_sparse_d_mv is still
  //OpenMP-threaded without it. X's and the result's buffers are passed
  //straight through - both are contiguous Double arrays of the right length.
  result := TVMobj.Create(n, 1);
  st := mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, Ahandle, descrGeneral,
    X.DataPtr, 0.0, result.DataPtr);
  mkl_sparse_destroy(Ahandle);
  if st <> SPARSE_STATUS_SUCCESS then
    raise Exception.Create(s + 'mkl_sparse_d_mv failed, status ' + IntToStr(st));
end;
{$ELSE}
{ Plain CSR sparse matrix-vector product. Accelerate's Sparse BLAS has
  SparseMultiply, but only as a C11 _Generic macro over by-value aggregate
  parameters - the same reason AccelerateSparse.pas binds the private
  _Sparse* entry points rather than the public inline layer - and a CSR
  SpMV is a dozen lines that need no binding at all. Row-major CSR means
  each row's entries are contiguous, so this is the natural loop order. }
var
  n, r, k: Integer;
  acc: Double;
  Xp, Rp: PDouble;
begin
  assert(A.Cols = X.Rows*X.Cols, s+'X''s length must equal A.Cols');
  n := A.Rows;
  result := TVMobj.Create(n, 1);
  Xp := X.DataPtr;
  Rp := result.DataPtr;
  for r := 0 to n - 1 do
  begin
    acc := 0.0;
    for k := A.FRowPtr[r] to A.FRowPtr[r+1] - 1 do
      acc := acc + A.FValues[k] * Xp[A.FColInd[k]];
    Rp[r] := acc;
  end;
end;
{$ENDIF}

{ Both PARDISO's own mtype=2/11 factorisation and the RCI FGMRES/dcsrilu0
  path (see FGMRESSolve below) require every row to carry an explicitly
  stored diagonal entry - a row that's structurally missing one (not
  merely a zero-valued one; genuinely absent from the CSR pattern) isn't
  a case either routine reports cleanly. dcsrilu0 raises a clear "no
  diagonal in CSR format" error for it (see newVMsparse.pas's own git
  history for the Ex16 bug this caught); PARDISO instead segfaults deep
  inside its own closed-source METIS reordering step with no useful
  diagnostic at all (the Ex35/ThermalEngine crash this check was added
  for - a 24822-row transient thermal matrix with at least one row never
  touched by any element's diagonal contribution). Checking up front is
  O(NonZeros) - negligible next to the O(N^1.5) or worse factorisation
  cost - and turns an opaque access violation into a specific row index. }
function FindMissingDiagonalRow(const A: TVMSparseMtx): Integer;
var
  r, k: Integer;
  found: Boolean;
begin
  result := -1;
  for r := 0 to A.Rows-1 do
  begin
    found := False;
    for k := A.FRowPtr[r] to A.FRowPtr[r+1]-1 do
      if A.FColInd[k] = r then
      begin
        found := True;
        Break;
      end;
    if not found then
    begin
      result := r;
      Exit;
    end;
  end;
end;

{$IFDEF HAVE_MKL}
function PardisoSolve(const A: TVMSparseMtx; const B: TVMobj; SymmetricPosDef: Boolean): TVMobj;
const
  s = 'Function PardisoSolve : ';
var
  Asolve: TVMSparseMtx;
  pt: array[0..63] of Pointer;
  iparm: array[0..63] of Integer;
  mtype, maxfct, mnum, phase, n, nrhs, msglvl, error, solveError: Integer;
  perm: array of Integer;
  Bcopy, X: TVMobj;
  badRow: Integer;
begin
  assert(A.Rows = A.Cols, s+'A must be square');
  assert(B.Rows*B.Cols = A.Rows, s+'B must be a vector of length A.Rows');

  badRow := FindMissingDiagonalRow(A);
  if badRow >= 0 then
    raise Exception.Create(s + 'row ' + IntToStr(badRow) + ' of A has no ' +
      'diagonal entry (structurally absent from the sparsity pattern, not ' +
      'merely zero-valued) - PARDISO cannot factorise this matrix. This ' +
      'usually means node ' + IntToStr(badRow) + ' was never touched by ' +
      'any element''s stiffness/mass contribution during assembly (a ' +
      'disconnected node, or an Assembly.Add call with the wrong node ' +
      'count for its element type).');

  if SymmetricPosDef then
  begin
    Asolve := ExtractUpperCSR(A);
    mtype := 2;
  end
  else
  begin
    Asolve := A;
    mtype := 11;
  end;

  FillChar(pt, SizeOf(pt), 0);
  FillChar(iparm, SizeOf(iparm), 0);
  pardisoinit(@pt[0], @mtype, @iparm[0]);
  iparm[34] := 1; //zero-based row/column indexing, matching this unit's CSR
  iparm[1] := 3;  //fill-in reordering: OpenMP-parallel nested dissection
                  //(pardisoinit's default, 2, is serial METIS - the
                  //analysis phase would otherwise run on one thread)
  //Two-level parallel factorisation - scales better than the classic
  //algorithm beyond ~8 OpenMP threads, but ONLY for the unsymmetric type.
  //With mtype=2 (real SPD) it does not merely fail to help, it pathologically
  //degrades: a 2-D Laplacian that factorises in 9 ms with this left at
  //pardisoinit's default still had not finished after 120 s at n=10,000 (and
  //newVMsparsetest's n=160,000 SPD case ran over 30 min without completing).
  //Isolated to this one flag - iparm[1] (reordering) makes no difference
  //either way, and mtype=11 with iparm[23]=1 is fine (144 ms at n=160,000).
  if not SymmetricPosDef then
    iparm[23] := 1;

  n := A.Rows;
  SetLength(perm, n);
  maxfct := 1; mnum := 1; nrhs := 1; msglvl := 0;
  Bcopy := CopyObj(B); //PARDISO may use b as working storage; never mutate the caller's B
  X := TVMobj.Create(n, 1);

  phase := 13; //analysis + numerical factorisation + solve, combined
  error := 0;
  pardiso(@pt[0], @maxfct, @mnum, @mtype, @phase, @n,
    @Asolve.FValues[0], @Asolve.FRowPtr[0], @Asolve.FColInd[0],
    @perm[0], @nrhs, @iparm[0], @msglvl, Bcopy.DataPtr, X.DataPtr, @error);
  solveError := error; //the release call below overwrites error, and would
                       //otherwise hide a failed solve as an all-zero X

  phase := -1; //release all internal PARDISO memory tied to pt, regardless of outcome
  pardiso(@pt[0], @maxfct, @mnum, @mtype, @phase, @n,
    @Asolve.FValues[0], @Asolve.FRowPtr[0], @Asolve.FColInd[0],
    @perm[0], @nrhs, @iparm[0], @msglvl, Bcopy.DataPtr, X.DataPtr, @error);

  if solveError <> 0 then
    raise Exception.Create(s + 'PARDISO reported error code ' + IntToStr(solveError));

  result := X;
end;

{ TPardisoFactor }

constructor TPardisoFactor.Create(const A: TVMSparseMtx; MType: Integer);
const
  s = 'TPardisoFactor.Create : ';
var
  badRow, err: Integer;
  dummy: Double;
begin
  inherited Create;
  assert(A.Rows = A.Cols, s+'A must be square');
  assert((MType = 11) or (MType = 2) or (MType = -2), s+'MType must be 11, 2 or -2');
  badRow := FindMissingDiagonalRow(A);
  if badRow >= 0 then
    raise Exception.Create(s + 'row ' + IntToStr(badRow) + ' of A has no ' +
      'stored diagonal entry - PARDISO cannot factorise this matrix.');
  FMType := MType;
  FN := A.Rows;
  if MType = 11 then
  begin
    //own copies, so the caller's arrays can't change under us
    FA.FRows := A.FRows; FA.FCols := A.FCols;
    FA.FRowPtr := Copy(A.FRowPtr);
    FA.FColInd := Copy(A.FColInd);
    FA.FValues := Copy(A.FValues);
  end
  else
    FA := ExtractUpperCSR(A); //fresh arrays already

  FillChar(pt, SizeOf(pt), 0);
  FillChar(iparm, SizeOf(iparm), 0);
  pardisoinit(@pt[0], @FMType, @iparm[0]);
  iparm[34] := 1; //zero-based indexing
  iparm[1] := 3;  //parallel nested dissection (see PardisoSolve)
  if MType = 11 then
    iparm[23] := 1 //two-level factorisation: unsymmetric only, see PardisoSolve
  else if MType = -2 then
  begin
    iparm[10] := 1; //symmetric scaling and weighted matching, recommended
    iparm[12] := 1; //for indefinite (saddle-point) systems
  end;
  SetLength(FPerm, FN);
  dummy := 0;
  Call(12, @dummy, @dummy, 1, err); //analysis + numerical factorisation
  if err <> 0 then
  begin
    Call(-1, @dummy, @dummy, 1, badRow);
    FN := 0;
    raise Exception.Create(s + 'PARDISO factorisation failed, error code ' + IntToStr(err));
  end;
end;

procedure TPardisoFactor.Call(Phase: Integer; B, X: PDouble; NRHS: Integer; out Error: Integer);
var
  maxfct, mnum, msglvl, n: Integer;
begin
  maxfct := 1; mnum := 1; msglvl := 0; n := FN;
  Error := 0;
  pardiso(@pt[0], @maxfct, @mnum, @FMType, @Phase, @n,
    @FA.FValues[0], @FA.FRowPtr[0], @FA.FColInd[0],
    @FPerm[0], @NRHS, @iparm[0], @msglvl, B, X, @Error);
end;

function TPardisoFactor.Solve(const B: TVMobj): TVMobj;
const
  s = 'TPardisoFactor.Solve : ';
var
  Bcopy: TVMobj;
  err: Integer;
begin
  assert(B.Rows*B.Cols = FN, s+'B must be a vector of length N');
  Bcopy := CopyObj(B);
  result := TVMobj.Create(FN, 1);
  Call(33, Bcopy.DataPtr, result.DataPtr, 1, err);
  if err <> 0 then
    raise Exception.Create(s + 'PARDISO reported error code ' + IntToStr(err));
end;

function TPardisoFactor.SolveMulti(const B: TVMobj): TVMobj;
const
  s = 'TPardisoFactor.SolveMulti : ';
var
  bb, xx: array of Double;
  r, c, k, err: Integer;
begin
  assert(B.Rows = FN, s+'B must have N rows');
  k := B.Cols;
  //PARDISO wants the right-hand sides one after another (column-major)
  SetLength(bb, FN*k); SetLength(xx, FN*k);
  for r := 0 to FN-1 do
    for c := 0 to k-1 do bb[c*FN + r] := B.DataPtr[r*k + c];
  Call(33, @bb[0], @xx[0], k, err);
  if err <> 0 then
    raise Exception.Create(s + 'PARDISO reported error code ' + IntToStr(err));
  result := TVMobj.Create(FN, k);
  for r := 0 to FN-1 do
    for c := 0 to k-1 do result.DataPtr[r*k + c] := xx[c*FN + r];
end;

function TPardisoFactor.SolveTranspose(const B: TVMobj): TVMobj;
const
  s = 'TPardisoFactor.SolveTranspose : ';
var
  Bcopy: TVMobj;
  err: Integer;
begin
  assert(B.Rows*B.Cols = FN, s+'B must be a vector of length N');
  Bcopy := CopyObj(B);
  result := TVMobj.Create(FN, 1);
  iparm[11] := 2; //Fortran iparm(12): solve with the transposed matrix
  try
    Call(33, Bcopy.DataPtr, result.DataPtr, 1, err);
  finally
    iparm[11] := 0;
  end;
  if err <> 0 then
    raise Exception.Create(s + 'PARDISO reported error code ' + IntToStr(err));
end;

procedure TPardisoFactor.Inertia(out Positive, Negative: Integer);
const
  s = 'TPardisoFactor.Inertia : ';
begin
  assert(FMType = -2, s+'only the symmetric indefinite factorisation (MType -2) counts eigenvalues');
  Positive := iparm[21]; //Fortran iparm(22)
  Negative := iparm[22]; //Fortran iparm(23)
end;

procedure TPardisoFactor.Refactor(const A: TVMSparseMtx);
const
  s = 'TPardisoFactor.Refactor : ';
var
  err: Integer;
  dummy: Double;
  U: TVMSparseMtx;
begin
  assert(A.Rows = FN, s+'A must have the size of the matrix given to Create');
  if FMType = 11 then
  begin
    assert(Length(A.FValues) = Length(FA.FValues), s+'A must have the same sparsity pattern');
    Move(A.FValues[0], FA.FValues[0], Length(A.FValues) * SizeOf(Double));
  end
  else
  begin
    U := ExtractUpperCSR(A);
    assert(Length(U.FValues) = Length(FA.FValues), s+'A must have the same sparsity pattern');
    Move(U.FValues[0], FA.FValues[0], Length(U.FValues) * SizeOf(Double));
  end;
  dummy := 0;
  Call(22, @dummy, @dummy, 1, err);
  if err <> 0 then
    raise Exception.Create(s + 'PARDISO factorisation failed, error code ' + IntToStr(err));
end;

destructor TPardisoFactor.Destroy;
var
  err: Integer;
  dummy: Double;
begin
  if FN > 0 then
  begin
    dummy := 0;
    Call(-1, @dummy, @dummy, 1, err);
  end;
  inherited Destroy;
end;

function FGMRESSolve(const A: TVMSparseMtx; const B: TVMobj; UseILU0: Boolean; MaxIter: Integer; Tol: Double; Restart: Integer): TVMobj;
const
  s = 'Function FGMRESSolve : ';
var
  n, tmpSize, i, st: Integer;
  ia1, ja1: array of Integer; //1-based CSR copies, for the legacy dcsrilu0 call only
  ipar: array[0..127] of Integer;
  dpar: array[0..127] of Double;
  tmp, bilu0, trvec, xvec, bvec: array of Double;
  RCI_request, itercount, ierr: Integer;
  Ahandle, ILU0handle, ILU0handleU: Pointer;
  descrGeneral, descrL, descrU: TMKLMatrixDescr;
  X: TVMobj;
begin
  assert(A.Rows = A.Cols, s+'A must be square');
  assert(B.Rows*B.Cols = A.Rows, s+'B must be a vector of length A.Rows');
  n := A.Rows;

  //Inspector-Executor handle for A itself, used for the RCI_request=1
  //matrix-vector product step below. rows_start/rows_end are two views
  //into the same 0-based FRowPtr array (rows_start[i]=FRowPtr[i],
  //rows_end[i]=FRowPtr[i+1]) - the standard "3-array CSR" compatibility
  //trick this API documents for exactly this case.
  Ahandle := nil;
  st := mkl_sparse_d_create_csr(@Ahandle, SPARSE_INDEX_BASE_ZERO, n, n,
    @A.FRowPtr[0], @A.FRowPtr[1], @A.FColInd[0], @A.FValues[0]);
  if st <> SPARSE_STATUS_SUCCESS then
    raise Exception.Create(s + 'mkl_sparse_d_create_csr(A) failed, status ' + IntToStr(st));
  descrGeneral.mtype := SPARSE_MATRIX_TYPE_GENERAL;
  descrGeneral.mode := 0;
  descrGeneral.diag := 0;
  //Inspector stage: A is multiplied roughly once per iteration, so let MKL
  //analyse it for that up front (measured ~3x faster mv at 12 threads on a
  //1e6-row Laplacian versus the unoptimised handle). Hint/optimize are
  //performance-only - a
  //non-success status (e.g. SPARSE_STATUS_NOT_SUPPORTED) leaves the handle
  //fully usable, just unoptimised, so neither status is checked.
  mkl_sparse_set_mv_hint(Ahandle, SPARSE_OPERATION_NON_TRANSPOSE, descrGeneral, MaxIter);
  mkl_sparse_optimize(Ahandle);

  if UseILU0 then
  begin
    //dcsrilu0 (legacy interface) still wants 1-based ia/ja.
    SetLength(ia1, n+1);
    for i := 0 to n do ia1[i] := A.FRowPtr[i] + 1;
    SetLength(ja1, Length(A.FColInd));
    for i := 0 to High(ja1) do ja1[i] := A.FColInd[i] + 1;
  end;

  assert(Restart > 0, s+'Restart must be > 0');
  Restart := Min(Restart, n);
  { MKL's documented minimum is (2*restart+1)*n + restart*(restart+9) div 2
    + 1. A generous fixed safety margin is added on top - cheap for
    FEM-scale problems, and closes off any risk from this formula being
    exactly-sized with zero slack against a documented minimum (a rare,
    non-deterministic heap-corruption crash was observed once during
    development with the exact minimum size, never reproduced again across
    dozens of reruns - consistent with a margin-dependent issue rather than
    a clear logic bug; not worth leaving zero headroom against). }
  tmpSize := (2*restart+1)*n + restart*(restart+9) div 2 + 1 + 64*(n+restart);
  SetLength(tmp, tmpSize);
  SetLength(xvec, n);
  SetLength(bvec, n);
  for i := 0 to n-1 do
  begin
    xvec[i] := 0.0;
    bvec[i] := B.DataPtr[i];
  end;

  FillChar(ipar, SizeOf(ipar), 0);
  FillChar(dpar, SizeOf(dpar), 0);
  RCI_request := 0;
  dfgmres_init(@n, @xvec[0], @bvec[0], @RCI_request, @ipar[0], @dpar[0], @tmp[0]);
  if RCI_request <> 0 then
    raise Exception.Create(s + 'dfgmres_init failed, code ' + IntToStr(RCI_request));

  ipar[4] := MaxIter;        //Fortran ipar(5): max iterations
  ipar[6] := 0;               //Fortran ipar(7): no console warnings - changing
                                //ipar(15) below after dfgmres_init always
                                //triggers a (benign) "incompatible values"
                                //warning, see dfgmres_check below. Genuine
                                //errors are still reported via RCI_request.
  ipar[8] := 1;               //Fortran ipar(9): stop when the residual is below
                                //Tol. NOT the default: until 2026-12-24 this
                                //line was missing, Tol was never looked at
                                //and the iteration ran on until dfgmres's
                                //zero-norm check (ipar(12)) stopped it at a
                                //residual near 1e-13 - right, but several
                                //times the work that was asked for.
  ipar[9] := 0;               //Fortran ipar(10): no user-defined stopping test
  ipar[10] := Ord(UseILU0);   //Fortran ipar(11): preconditioning on/off
  ipar[11] := 1;               //Fortran ipar(12): let dfgmres auto-check for a
                                //zero-norm current vector, rather than asking
                                //the caller to via RCI_request=4 - this MKL
                                //version's dfgmres_init does NOT default this
                                //to 1 itself (confirmed empirically: omitting
                                //this line produces an actual RCI_request=4).
  ipar[14] := restart;        //Fortran ipar(15): non-restarted iteration count
  dpar[0] := Tol;              //Fortran dpar(1): relative tolerance

  ILU0handle := nil;
  ILU0handleU := nil;
  if UseILU0 then
  begin
    SetLength(bilu0, Length(A.FValues));
    ierr := 0;
    dcsrilu0(@n, @A.FValues[0], @ia1[0], @ja1[0], @bilu0[0], @ipar[0], @dpar[0], @ierr);
    if ierr <> 0 then
      raise Exception.Create(s + 'dcsrilu0 (ILU0 factorisation) failed, code ' + IntToStr(ierr));
    SetLength(trvec, n);

    //TWO Inspector-Executor handles over the same packed L\U factor buffer -
    //one per triangular solve (L is implicitly unit-diagonal, U carries the
    //real factorised diagonal). Both describe identical CSR data; only the
    //descr each is optimised against differs.
    //
    //One shared handle would be the obvious choice (and was, originally), but
    //setting BOTH sv hints on a single handle and then calling
    //mkl_sparse_optimize segfaults inside MKL - reproduced deterministically
    //on MKL 2026.1 at every matrix size tried, from n=4 to n=20000. Isolated
    //to exactly that combination: one hint plus optimize is fine, and both
    //hints WITHOUT optimize is fine - so it is the optimize step acting on
    //two mutually contradictory triangular hints (lower/unit vs upper/
    //non-unit) for the same handle that breaks. Splitting the hints across
    //two handles keeps the inspector benefit below with no crash.
    st := mkl_sparse_d_create_csr(@ILU0handle, SPARSE_INDEX_BASE_ZERO, n, n,
      @A.FRowPtr[0], @A.FRowPtr[1], @A.FColInd[0], @bilu0[0]);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(s + 'mkl_sparse_d_create_csr(ILU0 L) failed, status ' + IntToStr(st));
    st := mkl_sparse_d_create_csr(@ILU0handleU, SPARSE_INDEX_BASE_ZERO, n, n,
      @A.FRowPtr[0], @A.FRowPtr[1], @A.FColInd[0], @bilu0[0]);
    if st <> SPARSE_STATUS_SUCCESS then
      raise Exception.Create(s + 'mkl_sparse_d_create_csr(ILU0 U) failed, status ' + IntToStr(st));
    descrL.mtype := SPARSE_MATRIX_TYPE_TRIANGULAR; descrL.mode := SPARSE_FILL_MODE_LOWER; descrL.diag := SPARSE_DIAG_UNIT;
    descrU.mtype := SPARSE_MATRIX_TYPE_TRIANGULAR; descrU.mode := SPARSE_FILL_MODE_UPPER; descrU.diag := SPARSE_DIAG_NON_UNIT;
    //Inspector stage for the two triangular solves. Measured on this
    //machine (MKL 2026.1, 1e6-row 5-point Laplacian): ~15% faster per
    //solve, but NOT parallel - 1 and 12 threads time the same, with or
    //without optimize. A triangular solve is inherently sequential and MKL
    //doesn't find enough level-scheduling parallelism in an FEM-style
    //pattern to use more threads. Same "status not checked" policy as
    //Ahandle's hint above.
    mkl_sparse_set_sv_hint(ILU0handle, SPARSE_OPERATION_NON_TRANSPOSE, descrL, MaxIter);
    mkl_sparse_optimize(ILU0handle);
    mkl_sparse_set_sv_hint(ILU0handleU, SPARSE_OPERATION_NON_TRANSPOSE, descrU, MaxIter);
    mkl_sparse_optimize(ILU0handleU);
  end;

  { dfgmres_init lays out tmp's work blocks (ipar(16..21) offsets) for its
    own default restart, min(150,n). When Restart differs, dfgmres_check
    recomputes those offsets for the new value (confirmed by dumping ipar
    before/after on MKL 2026.1) and reports -1001 ("warnings"). Intel
    documents -1001/-1010/-1011 as non-fatal (warnings and/or parameters
    corrected); only other negative codes (e.g. -1100) are real errors. }
  dfgmres_check(@n, @xvec[0], @bvec[0], @RCI_request, @ipar[0], @dpar[0], @tmp[0]);
  if (RCI_request <> 0) and (RCI_request <> -1001) and
     (RCI_request <> -1010) and (RCI_request <> -1011) then
    raise Exception.Create(s + 'dfgmres_check reported invalid parameters, code ' + IntToStr(RCI_request));

  RCI_request := 0;
  repeat
    dfgmres(@n, @xvec[0], @bvec[0], @RCI_request, @ipar[0], @dpar[0], @tmp[0]);
    case RCI_request of
      0: Break;
      1: begin
           st := mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, Ahandle, descrGeneral,
             @tmp[ipar[21]-1], 0.0, @tmp[ipar[22]-1]);
           if st <> SPARSE_STATUS_SUCCESS then
             raise Exception.Create(s + 'mkl_sparse_d_mv failed, status ' + IntToStr(st));
         end;
      3: begin
           if not UseILU0 then
             raise Exception.Create(s + 'solver requested preconditioning but UseILU0=False');
           st := mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, ILU0handle, descrL, @tmp[ipar[21]-1], @trvec[0]);
           if st <> SPARSE_STATUS_SUCCESS then
             raise Exception.Create(s + 'mkl_sparse_d_trsv(L) failed, status ' + IntToStr(st));
           st := mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, ILU0handleU, descrU, @trvec[0], @tmp[ipar[22]-1]);
           if st <> SPARSE_STATUS_SUCCESS then
             raise Exception.Create(s + 'mkl_sparse_d_trsv(U) failed, status ' + IntToStr(st));
         end;
      4: raise Exception.Create(s + 'unexpected user-defined residual-norm check request');
    else
      raise Exception.Create(s + 'FGMRES failed, RCI_request=' + IntToStr(RCI_request));
    end;
  until False;

  ipar[12] := 0; //Fortran ipar(13): 0 = copy the solution into x automatically
  itercount := 0;
  dfgmres_get(@n, @xvec[0], @bvec[0], @RCI_request, @ipar[0], @dpar[0], @tmp[0], @itercount);

  mkl_sparse_destroy(Ahandle);
  if ILU0handle <> nil then mkl_sparse_destroy(ILU0handle);
  if ILU0handleU <> nil then mkl_sparse_destroy(ILU0handleU);

  X := TVMobj.Create(n, 1);
  for i := 0 to n-1 do X.DataPtr[i] := xvec[i];
  result := X;
end;
{$ENDIF}

{ The Accelerate bodies, included only when they are actually the backend.
  Both halves of this condition matter: without the HAVE_ACCELERATE_SPARSE
  half the include fires on a machine that has no AccelerateSparse in its
  uses clause, and every identifier in it is undefined - which is exactly
  what an unconditional include did to the MKL build on the Linux box (50
  compile errors, caught only by building there). Without the NOT HAVE_MKL
  half, a machine with both would compile two bodies for every routine.
  MKL wins where both are present, matching the gate on the block above. }
{$IF DEFINED(HAVE_ACCELERATE_SPARSE) AND NOT DEFINED(HAVE_MKL)}
{$I newVMsparseAccel.inc}
{$ENDIF}

end.
