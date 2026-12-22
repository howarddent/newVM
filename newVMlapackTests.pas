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

unit newVMlapackTests;

{*******************************************************************************

     FPCUnit tests for newVMlapack.pas (dense linear algebra on the four
     TVMobj* types, through LAPACKE or its plain-Pascal core).

     One test per routine group and type; the suffix names the type
     (_D TVMobj, _S TVMobjS, _Z TVMobjZ, _C TVMobjC). Each checks the
     property that defines the result - U S VT = A, Q^H Q = I, A V =
     V diag(W), A X = B - not particular factors, since LAPACK and the
     plain-Pascal core are free to differ in signs, phases and ordering
     within what the mathematics allows. A few known values pin the
     scaling and ordering conventions (singular values descending,
     eigenvalues ascending, info codes).

     All checking is done in double-precision complex: ZZ() promotes any
     of the four types, and the helpers below work on TVMobjZ. Test
     matrices come from a small linear congruential generator, so every
     run and every back end sees the same data. Tolerances are 1e-11 for
     the double types and 1e-5 for the single ones, times a factor that
     reflects each problem's conditioning.

     The real types' Schur form exists only with LAPACKE; without it the
     test checks that the routine asserts.

     Registered here; run by newVMtest.lpr with the rest of the suite.

*******************************************************************************}

{$mode objfpc}{$H+}

{$I newVMConfig.inc}
{$IFDEF HAVE_LAPACKE}
  {$IFNDEF NEWVM_NO_LAPACKE}
    {$DEFINE USE_LAPACKE}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, fpcunit, testregistry,
  OneAPI, newVMI, newVM, newVMSingle, newVMComplex, newVMComplexSingle, newVMlapack;

type

  { TVMlapackTests }

  TVMlapackTests = class(TTestCase)
  private
    procedure Near(const What: string; const A, B: TVMobjZ; Tol: Double);
    procedure Raise_SchurReal_D;
    procedure Raise_SchurReal_S;
    procedure Raise_CholeskyNonSquare;
    procedure Raise_CholeskySolveRowMismatch;
    procedure Raise_TridiagLengthMismatch;
    procedure Raise_BandSolveBadBandwidth;
  published
    procedure TestSVD_D;
    procedure TestSVD_S;
    procedure TestSVD_Z;
    procedure TestSVD_C;
    procedure TestPinvRankCond_D;
    procedure TestPinvRankCond_S;
    procedure TestPinvRankCond_Z;
    procedure TestPinvRankCond_C;
    procedure TestCholesky_D;
    procedure TestCholesky_S;
    procedure TestCholesky_Z;
    procedure TestCholesky_C;
    procedure TestSymmetricIndefiniteSolve_D;
    procedure TestSymmetricIndefiniteSolve_S;
    procedure TestSymmetricIndefiniteSolve_Z;
    procedure TestSymmetricIndefiniteSolve_C;
    procedure TestTridiagSolve_D;
    procedure TestTridiagSolve_S;
    procedure TestTridiagSolve_Z;
    procedure TestTridiagSolve_C;
    procedure TestBandSolve_D;
    procedure TestBandSolve_S;
    procedure TestBandSolve_Z;
    procedure TestBandSolve_C;
    procedure TestTriSolve_D;
    procedure TestTriSolve_S;
    procedure TestTriSolve_Z;
    procedure TestTriSolve_C;
    procedure TestLeastSquares_D;
    procedure TestLeastSquares_S;
    procedure TestLeastSquares_Z;
    procedure TestLeastSquares_C;
    procedure TestQR_D;
    procedure TestQR_S;
    procedure TestQR_Z;
    procedure TestQR_C;
    procedure TestEigSymmetric_D;
    procedure TestEigSymmetric_S;
    procedure TestEigSymmetric_Z;
    procedure TestEigSymmetric_C;
    procedure TestEigGeneralised_D;
    procedure TestEigGeneralised_S;
    procedure TestEigGeneralised_Z;
    procedure TestEigGeneralised_C;
    procedure TestHessenberg_D;
    procedure TestHessenberg_S;
    procedure TestHessenberg_Z;
    procedure TestHessenberg_C;
    procedure TestConditionAndNorms_D;
    procedure TestConditionAndNorms_S;
    procedure TestConditionAndNorms_Z;
    procedure TestConditionAndNorms_C;
    procedure TestSchur_D;
    procedure TestSchur_S;
    procedure TestSchur_Z;
    procedure TestSchur_C;
    procedure TestEigComplex_Z;
    procedure TestEigComplex_C;
    procedure TestShapeAsserts;
  end;

implementation

const
  TolD = 1e-11;
  TolS = 1e-5;

{ --- helpers, all in double-precision complex --- }

{ m x n matrix of reproducible values in [-1,1]; Cx adds imaginary parts }
function GenZ(m, n, Seed: Integer; Cx: Boolean): TVMobjZ;
var
  i, j: Integer;
  state: QWord;
  function Next: Double;
  begin
    state := (state*6364136223846793005 + 1442695040888963407) and $FFFFFFFFFFFFFFFF;
    Result := ((state shr 11)/9007199254740992.0)*2 - 1;
  end;
var
  re, im: Double;
begin
  {$PUSH}{$Q-}{$R-}
  Result := TVMobjZ.Create(m, n);
  state := QWord(Seed)*2654435761 + 12345;
  for i := 0 to m-1 do
    for j := 0 to n-1 do begin
      re := Next;
      im := Next;                     //always drawn, so real and complex share real parts
      if not Cx then im := 0;
      Result[i, j] := Cplx(re, im);
    end;
  {$POP}
end;

{ r x c real-valued matrix from a row-major list }
function RowsZ(r, c: Integer; const V: array of Double): TVMobjZ;
var i: Integer;
begin
  Result := TVMobjZ.Create(r, c);
  for i := 0 to r*c-1 do Result[i div c, i mod c] := Cplx(V[i], 0);
end;

function MkZ(const M: TVMobjZ): TVMobjZ;
begin
  Result := CopyObjZ(M);
end;

function MkD(const M: TVMobjZ): TVMobj;
var i, j: Integer;
begin
  Result := TVMobj.Create(M.Rows, M.Cols);
  for i := 0 to M.Rows-1 do
    for j := 0 to M.Cols-1 do Result[i, j] := M[i, j].re;
end;

function MkS(const M: TVMobjZ): TVMobjS;
var i, j: Integer;
begin
  Result := TVMobjS.Create(M.Rows, M.Cols);
  for i := 0 to M.Rows-1 do
    for j := 0 to M.Cols-1 do Result[i, j] := M[i, j].re;
end;

function MkC(const M: TVMobjZ): TVMobjC;
var
  i, j: Integer;
  z: TComplex8;
begin
  Result := TVMobjC.Create(M.Rows, M.Cols);
  for i := 0 to M.Rows-1 do
    for j := 0 to M.Cols-1 do begin
      z.re := M[i, j].re; z.im := M[i, j].im;
      Result[i, j] := z;
    end;
end;

function ZZ(const A: TVMobjZ): TVMobjZ; overload;
begin
  Result := A;
end;

function ZZ(const A: TVMobj): TVMobjZ; overload;
var i, j: Integer;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[i, j] := Cplx(A[i, j], 0);
end;

function ZZ(const A: TVMobjS): TVMobjZ; overload;
var i, j: Integer;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[i, j] := Cplx(A[i, j], 0);
end;

function ZZ(const A: TVMobjC): TVMobjZ; overload;
var i, j: Integer;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[i, j] := Cplx(A[i, j].re, A[i, j].im);
end;

function MulZ(const A, B: TVMobjZ): TVMobjZ;
begin
  Result := MatMultZ(A, B);
end;

{ conjugate transpose }
function HermZ(const A: TVMobjZ): TVMobjZ;
var i, j: Integer;
begin
  Result := TVMobjZ.Create(A.Cols, A.Rows);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[j, i] := Cplx(A[i, j].re, -A[i, j].im);
end;

function ZeroZ(r, c: Integer): TVMobjZ;
begin
  Result := TVMobjZ.Create(r, c);
end;

function EyeZ(n: Integer): TVMobjZ;
var i: Integer;
begin
  Result := TVMobjZ.Create(n, n);
  for i := 0 to n-1 do Result[i, i] := Cplx(1, 0);
end;

{ r x c matrix with the vector V (either orientation) on its diagonal }
function DiagMat(const V: TVMobjZ; r, c: Integer): TVMobjZ;
var i: Integer;
begin
  Result := TVMobjZ.Create(r, c);
  for i := 0 to V.Rows*V.Cols-1 do
    if V.Cols = 1 then Result[i, i] := V[i, 0] else Result[i, i] := V[0, i];
end;

function VecEl(const V: TVMobjZ; i: Integer): TComplex16;
begin
  if V.Cols = 1 then Result := V[i, 0] else Result := V[0, i];
end;

function TridiagMat(const DL, D, DU: TVMobjZ): TVMobjZ;
var i, n: Integer;
begin
  n := D.Rows*D.Cols;
  Result := TVMobjZ.Create(n, n);
  for i := 0 to n-1 do Result[i, i] := VecEl(D, i);
  for i := 0 to n-2 do begin
    Result[i+1, i] := VecEl(DL, i);
    Result[i, i+1] := VecEl(DU, i);
  end;
end;

{ M with everything outside KL sub- and KU super-diagonals set to zero }
function BandOf(const M: TVMobjZ; KL, KU: Integer): TVMobjZ;
var i, j: Integer;
begin
  Result := TVMobjZ.Create(M.Rows, M.Cols);
  for i := 0 to M.Rows-1 do
    for j := 0 to M.Cols-1 do
      if (i - j <= KL) and (j - i <= KU) then Result[i, j] := M[i, j];
end;

function UnitDiagOf(const M: TVMobjZ): TVMobjZ;
var i: Integer;
begin
  Result := CopyObjZ(M);
  for i := 0 to M.Rows-1 do Result[i, i] := Cplx(1, 0);
end;

{ H's lower triangle and diagonal, with rubbish above: for routines that
  must read only the lower triangle }
function LowerPlusJunk(const H: TVMobjZ): TVMobjZ;
var i, j: Integer;
begin
  Result := CopyObjZ(H);
  for i := 0 to H.Rows-1 do
    for j := i+1 to H.Cols-1 do Result[i, j] := Cplx(99, -77);
end;

{ Hermitian positive definite: M^H M + n I }
function HPD(n, Seed: Integer; Cx: Boolean): TVMobjZ;
var
  M: TVMobjZ;
begin
  M := GenZ(n, n, Seed, Cx);
  Result := MulZ(HermZ(M), M) + EyeZ(n)*Cplx(n, 0);
end;

{ the columns of A in the order P gives }
function ColsOf(const A: TVMobjZ; const P: TVMobjI): TVMobjZ;
var i, j: Integer;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  for j := 0 to A.Cols-1 do
    for i := 0 to A.Rows-1 do Result[i, j] := A[i, P[j, 0]];
end;

function AbsZ(const M: TVMobjZ; i, j: Integer): Double;
begin
  Result := Math.Hypot(M[i, j].re, M[i, j].im);
end;

function NormCol(const M: TVMobjZ; j: Integer): Double;
var i: Integer;
begin
  Result := 0;
  for i := 0 to M.Rows-1 do Result := Result + Sqr(M[i, j].re) + Sqr(M[i, j].im);
  Result := Sqrt(Result);
end;

function ColSumNorm(const M: TVMobjZ): Double;
var
  i, j: Integer;
  s: Double;
begin
  Result := 0;
  for j := 0 to M.Cols-1 do begin
    s := 0;
    for i := 0 to M.Rows-1 do s := s + AbsZ(M, i, j);
    if s > Result then Result := s;
  end;
end;

{ Rc against the exact 1/(|A|_1 |inv(A)|_1) }
function RCondRatio(const A: TVMobjZ; Rc: Double): Double;
begin
  Result := Rc*ColSumNorm(A)*ColSumNorm(InvertZ(A));
end;

function MaxDiff(const A, B: TVMobjZ): Double;
var
  i, j: Integer;
  d: Double;
begin
  if (A.Rows <> B.Rows) or (A.Cols <> B.Cols) then Exit(Math.Infinity);
  Result := 0;
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do begin
      d := Math.Hypot(A[i, j].re - B[i, j].re, A[i, j].im - B[i, j].im);
      if IsNan(d) then Exit(Math.Infinity);
      if d > Result then Result := d;
    end;
end;

procedure TVMlapackTests.Near(const What: string; const A, B: TVMobjZ; Tol: Double);
var
  d: Double;
begin
  d := MaxDiff(A, B);
  AssertTrue(What + ': largest difference ' + FloatToStr(d) + ' exceeds ' + FloatToStr(Tol), d <= Tol);
end;

procedure TVMlapackTests.TestSVD_D;
var
  A, U, VT: TVMobj;
  S: TVMobj;
  i: Integer;
begin
  //tall, thin form
  A := MkD(GenZ(5, 3, 11, False));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(5, U.Rows); AssertEquals(3, U.Cols);
  AssertEquals(3, VT.Rows); AssertEquals(3, VT.Cols);
  AssertEquals(3, S.Rows); AssertEquals(1, S.Cols);
  Near('U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolD);
  Near('U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(3), TolD);
  Near('VT VT^H = I', MulZ(ZZ(VT), HermZ(ZZ(VT))), EyeZ(3), TolD);
  for i := 0 to 1 do AssertTrue('S descending', S[i, 0] >= S[i+1, 0]);
  AssertTrue('S non-negative', S[2, 0] >= 0);
  Near('A untouched', ZZ(A), ZZ(MkD(GenZ(5, 3, 11, False))), 0);
  //wide
  A := MkD(GenZ(3, 5, 12, False));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(3, U.Cols); AssertEquals(3, VT.Rows); AssertEquals(5, VT.Cols);
  Near('wide: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolD);
  //full
  A := MkD(GenZ(5, 3, 13, False));
  AssertEquals(0, SVD(A, U, S, VT, True));
  AssertEquals(5, U.Cols); AssertEquals(3, VT.Rows);
  Near('full: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 5, 3)), ZZ(VT)), ZZ(A), TolD);
  Near('full: U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(5), TolD);
  //known values: singular values of [[0,3],[4,0]] are 4 and 3
  A := MkD(RowsZ(2, 2, [0, 3, 4, 0]));
  S := SingularValues(A);
  AssertEquals(4.0, S[0, 0], TolD);
  AssertEquals(3.0, S[1, 0], TolD);
end;

procedure TVMlapackTests.TestSVD_S;
var
  A, U, VT: TVMobjS;
  S: TVMobjS;
  i: Integer;
begin
  //tall, thin form
  A := MkS(GenZ(5, 3, 11, False));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(5, U.Rows); AssertEquals(3, U.Cols);
  AssertEquals(3, VT.Rows); AssertEquals(3, VT.Cols);
  AssertEquals(3, S.Rows); AssertEquals(1, S.Cols);
  Near('U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolS);
  Near('U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(3), TolS);
  Near('VT VT^H = I', MulZ(ZZ(VT), HermZ(ZZ(VT))), EyeZ(3), TolS);
  for i := 0 to 1 do AssertTrue('S descending', S[i, 0] >= S[i+1, 0]);
  AssertTrue('S non-negative', S[2, 0] >= 0);
  Near('A untouched', ZZ(A), ZZ(MkS(GenZ(5, 3, 11, False))), 0);
  //wide
  A := MkS(GenZ(3, 5, 12, False));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(3, U.Cols); AssertEquals(3, VT.Rows); AssertEquals(5, VT.Cols);
  Near('wide: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolS);
  //full
  A := MkS(GenZ(5, 3, 13, False));
  AssertEquals(0, SVD(A, U, S, VT, True));
  AssertEquals(5, U.Cols); AssertEquals(3, VT.Rows);
  Near('full: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 5, 3)), ZZ(VT)), ZZ(A), TolS);
  Near('full: U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(5), TolS);
  //known values: singular values of [[0,3],[4,0]] are 4 and 3
  A := MkS(RowsZ(2, 2, [0, 3, 4, 0]));
  S := SingularValues(A);
  AssertEquals(4.0, S[0, 0], TolS);
  AssertEquals(3.0, S[1, 0], TolS);
end;

procedure TVMlapackTests.TestSVD_Z;
var
  A, U, VT: TVMobjZ;
  S: TVMobj;
  i: Integer;
begin
  //tall, thin form
  A := MkZ(GenZ(5, 3, 11, True));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(5, U.Rows); AssertEquals(3, U.Cols);
  AssertEquals(3, VT.Rows); AssertEquals(3, VT.Cols);
  AssertEquals(3, S.Rows); AssertEquals(1, S.Cols);
  Near('U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolD);
  Near('U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(3), TolD);
  Near('VT VT^H = I', MulZ(ZZ(VT), HermZ(ZZ(VT))), EyeZ(3), TolD);
  for i := 0 to 1 do AssertTrue('S descending', S[i, 0] >= S[i+1, 0]);
  AssertTrue('S non-negative', S[2, 0] >= 0);
  Near('A untouched', ZZ(A), ZZ(MkZ(GenZ(5, 3, 11, True))), 0);
  //wide
  A := MkZ(GenZ(3, 5, 12, True));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(3, U.Cols); AssertEquals(3, VT.Rows); AssertEquals(5, VT.Cols);
  Near('wide: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolD);
  //full
  A := MkZ(GenZ(5, 3, 13, True));
  AssertEquals(0, SVD(A, U, S, VT, True));
  AssertEquals(5, U.Cols); AssertEquals(3, VT.Rows);
  Near('full: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 5, 3)), ZZ(VT)), ZZ(A), TolD);
  Near('full: U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(5), TolD);
  //known values: singular values of [[0,3],[4,0]] are 4 and 3
  A := MkZ(RowsZ(2, 2, [0, 3, 4, 0]));
  S := SingularValues(A);
  AssertEquals(4.0, S[0, 0], TolD);
  AssertEquals(3.0, S[1, 0], TolD);
end;

procedure TVMlapackTests.TestSVD_C;
var
  A, U, VT: TVMobjC;
  S: TVMobjS;
  i: Integer;
begin
  //tall, thin form
  A := MkC(GenZ(5, 3, 11, True));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(5, U.Rows); AssertEquals(3, U.Cols);
  AssertEquals(3, VT.Rows); AssertEquals(3, VT.Cols);
  AssertEquals(3, S.Rows); AssertEquals(1, S.Cols);
  Near('U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolS);
  Near('U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(3), TolS);
  Near('VT VT^H = I', MulZ(ZZ(VT), HermZ(ZZ(VT))), EyeZ(3), TolS);
  for i := 0 to 1 do AssertTrue('S descending', S[i, 0] >= S[i+1, 0]);
  AssertTrue('S non-negative', S[2, 0] >= 0);
  Near('A untouched', ZZ(A), ZZ(MkC(GenZ(5, 3, 11, True))), 0);
  //wide
  A := MkC(GenZ(3, 5, 12, True));
  AssertEquals(0, SVD(A, U, S, VT));
  AssertEquals(3, U.Cols); AssertEquals(3, VT.Rows); AssertEquals(5, VT.Cols);
  Near('wide: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 3, 3)), ZZ(VT)), ZZ(A), TolS);
  //full
  A := MkC(GenZ(5, 3, 13, True));
  AssertEquals(0, SVD(A, U, S, VT, True));
  AssertEquals(5, U.Cols); AssertEquals(3, VT.Rows);
  Near('full: U S VT = A', MulZ(MulZ(ZZ(U), DiagMat(ZZ(S), 5, 3)), ZZ(VT)), ZZ(A), TolS);
  Near('full: U^H U = I', MulZ(HermZ(ZZ(U)), ZZ(U)), EyeZ(5), TolS);
  //known values: singular values of [[0,3],[4,0]] are 4 and 3
  A := MkC(RowsZ(2, 2, [0, 3, 4, 0]));
  S := SingularValues(A);
  AssertEquals(4.0, S[0, 0], TolS);
  AssertEquals(3.0, S[1, 0], TolS);
end;

procedure TVMlapackTests.TestPinvRankCond_D;
var
  A, P: TVMobj;
begin
  //rank 2 by construction: a 4 x 2 times a 2 x 3
  A := MkD(MulZ(GenZ(4, 2, 21, False), GenZ(2, 3, 22, False)));
  AssertEquals(2, Rank(A, TolD));
  P := Pinv(A, TolD);
  AssertEquals(3, P.Rows); AssertEquals(4, P.Cols);
  Near('A pinv(A) A = A', MulZ(MulZ(ZZ(A), ZZ(P)), ZZ(A)), ZZ(A), 10*TolD);
  Near('pinv(A) A pinv(A) = pinv(A)', MulZ(MulZ(ZZ(P), ZZ(A)), ZZ(P)), ZZ(P), 10*TolD);
  //full column rank: pinv is a left inverse
  A := MkD(GenZ(5, 3, 23, False));
  AssertEquals(3, Rank(A));
  Near('pinv(A) A = I', MulZ(ZZ(Pinv(A)), ZZ(A)), EyeZ(3), 10*TolD);
  //diag(4,2,1) has condition number 4
  A := MkD(RowsZ(3, 3, [4, 0, 0,  0, 1, 0,  0, 0, 2]));
  AssertEquals(4.0, Cond(A), 10*TolD);
end;

procedure TVMlapackTests.TestPinvRankCond_S;
var
  A, P: TVMobjS;
begin
  //rank 2 by construction: a 4 x 2 times a 2 x 3
  A := MkS(MulZ(GenZ(4, 2, 21, False), GenZ(2, 3, 22, False)));
  AssertEquals(2, Rank(A, TolS));
  P := Pinv(A, TolS);
  AssertEquals(3, P.Rows); AssertEquals(4, P.Cols);
  Near('A pinv(A) A = A', MulZ(MulZ(ZZ(A), ZZ(P)), ZZ(A)), ZZ(A), 10*TolS);
  Near('pinv(A) A pinv(A) = pinv(A)', MulZ(MulZ(ZZ(P), ZZ(A)), ZZ(P)), ZZ(P), 10*TolS);
  //full column rank: pinv is a left inverse
  A := MkS(GenZ(5, 3, 23, False));
  AssertEquals(3, Rank(A));
  Near('pinv(A) A = I', MulZ(ZZ(Pinv(A)), ZZ(A)), EyeZ(3), 10*TolS);
  //diag(4,2,1) has condition number 4
  A := MkS(RowsZ(3, 3, [4, 0, 0,  0, 1, 0,  0, 0, 2]));
  AssertEquals(4.0, Cond(A), 10*TolS);
end;

procedure TVMlapackTests.TestPinvRankCond_Z;
var
  A, P: TVMobjZ;
begin
  //rank 2 by construction: a 4 x 2 times a 2 x 3
  A := MkZ(MulZ(GenZ(4, 2, 21, True), GenZ(2, 3, 22, True)));
  AssertEquals(2, Rank(A, TolD));
  P := Pinv(A, TolD);
  AssertEquals(3, P.Rows); AssertEquals(4, P.Cols);
  Near('A pinv(A) A = A', MulZ(MulZ(ZZ(A), ZZ(P)), ZZ(A)), ZZ(A), 10*TolD);
  Near('pinv(A) A pinv(A) = pinv(A)', MulZ(MulZ(ZZ(P), ZZ(A)), ZZ(P)), ZZ(P), 10*TolD);
  //full column rank: pinv is a left inverse
  A := MkZ(GenZ(5, 3, 23, True));
  AssertEquals(3, Rank(A));
  Near('pinv(A) A = I', MulZ(ZZ(Pinv(A)), ZZ(A)), EyeZ(3), 10*TolD);
  //diag(4,2,1) has condition number 4
  A := MkZ(RowsZ(3, 3, [4, 0, 0,  0, 1, 0,  0, 0, 2]));
  AssertEquals(4.0, Cond(A), 10*TolD);
end;

procedure TVMlapackTests.TestPinvRankCond_C;
var
  A, P: TVMobjC;
begin
  //rank 2 by construction: a 4 x 2 times a 2 x 3
  A := MkC(MulZ(GenZ(4, 2, 21, True), GenZ(2, 3, 22, True)));
  AssertEquals(2, Rank(A, TolS));
  P := Pinv(A, TolS);
  AssertEquals(3, P.Rows); AssertEquals(4, P.Cols);
  Near('A pinv(A) A = A', MulZ(MulZ(ZZ(A), ZZ(P)), ZZ(A)), ZZ(A), 10*TolS);
  Near('pinv(A) A pinv(A) = pinv(A)', MulZ(MulZ(ZZ(P), ZZ(A)), ZZ(P)), ZZ(P), 10*TolS);
  //full column rank: pinv is a left inverse
  A := MkC(GenZ(5, 3, 23, True));
  AssertEquals(3, Rank(A));
  Near('pinv(A) A = I', MulZ(ZZ(Pinv(A)), ZZ(A)), EyeZ(3), 10*TolS);
  //diag(4,2,1) has condition number 4
  A := MkC(RowsZ(3, 3, [4, 0, 0,  0, 1, 0,  0, 0, 2]));
  AssertEquals(4.0, Cond(A), 10*TolS);
end;

procedure TVMlapackTests.TestCholesky_D;
var
  A, B, L, X: TVMobj;
  i, j: Integer;
begin
  A := MkD(HPD(4, 31, False));
  AssertEquals(0, Cholesky(A, L));
  for i := 0 to 2 do
    for j := i+1 to 3 do AssertEquals('L upper triangle is zero', 0.0, AbsZ(ZZ(L), i, j), 0);
  Near('L L^H = A', MulZ(ZZ(L), HermZ(ZZ(L))), ZZ(A), 10*TolD);
  B := MkD(GenZ(4, 2, 32, False));
  AssertEquals(0, CholeskySolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolD);
  //[[1,2],[2,1]] is not positive definite: the order-2 minor fails
  A := MkD(RowsZ(2, 2, [1, 2, 2, 1]));
  AssertEquals(2, Cholesky(A, L));
  AssertEquals(2, CholeskySolve(A, MkD(RowsZ(2, 1, [1, 1])), X));
end;

procedure TVMlapackTests.TestCholesky_S;
var
  A, B, L, X: TVMobjS;
  i, j: Integer;
begin
  A := MkS(HPD(4, 31, False));
  AssertEquals(0, Cholesky(A, L));
  for i := 0 to 2 do
    for j := i+1 to 3 do AssertEquals('L upper triangle is zero', 0.0, AbsZ(ZZ(L), i, j), 0);
  Near('L L^H = A', MulZ(ZZ(L), HermZ(ZZ(L))), ZZ(A), 10*TolS);
  B := MkS(GenZ(4, 2, 32, False));
  AssertEquals(0, CholeskySolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolS);
  //[[1,2],[2,1]] is not positive definite: the order-2 minor fails
  A := MkS(RowsZ(2, 2, [1, 2, 2, 1]));
  AssertEquals(2, Cholesky(A, L));
  AssertEquals(2, CholeskySolve(A, MkS(RowsZ(2, 1, [1, 1])), X));
end;

procedure TVMlapackTests.TestCholesky_Z;
var
  A, B, L, X: TVMobjZ;
  i, j: Integer;
begin
  A := MkZ(HPD(4, 31, True));
  AssertEquals(0, Cholesky(A, L));
  for i := 0 to 2 do
    for j := i+1 to 3 do AssertEquals('L upper triangle is zero', 0.0, AbsZ(ZZ(L), i, j), 0);
  Near('L L^H = A', MulZ(ZZ(L), HermZ(ZZ(L))), ZZ(A), 10*TolD);
  B := MkZ(GenZ(4, 2, 32, True));
  AssertEquals(0, CholeskySolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolD);
  //[[1,2],[2,1]] is not positive definite: the order-2 minor fails
  A := MkZ(RowsZ(2, 2, [1, 2, 2, 1]));
  AssertEquals(2, Cholesky(A, L));
  AssertEquals(2, CholeskySolve(A, MkZ(RowsZ(2, 1, [1, 1])), X));
end;

procedure TVMlapackTests.TestCholesky_C;
var
  A, B, L, X: TVMobjC;
  i, j: Integer;
begin
  A := MkC(HPD(4, 31, True));
  AssertEquals(0, Cholesky(A, L));
  for i := 0 to 2 do
    for j := i+1 to 3 do AssertEquals('L upper triangle is zero', 0.0, AbsZ(ZZ(L), i, j), 0);
  Near('L L^H = A', MulZ(ZZ(L), HermZ(ZZ(L))), ZZ(A), 10*TolS);
  B := MkC(GenZ(4, 2, 32, True));
  AssertEquals(0, CholeskySolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolS);
  //[[1,2],[2,1]] is not positive definite: the order-2 minor fails
  A := MkC(RowsZ(2, 2, [1, 2, 2, 1]));
  AssertEquals(2, Cholesky(A, L));
  AssertEquals(2, CholeskySolve(A, MkC(RowsZ(2, 1, [1, 1])), X));
end;

procedure TVMlapackTests.TestSymmetricIndefiniteSolve_D;
var
  A, B, X, G: TVMobj;
  M: TVMobjZ;
begin
  //Hermitian, not definite: M + M^H
  M := GenZ(5, 5, 41, False);
  A := MkD(M + HermZ(M));
  B := MkD(GenZ(5, 2, 42, False));
  AssertEquals(0, SymSolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolD);
  //only the lower triangle is read
  G := MkD(LowerPlusJunk(M + HermZ(M)));
  AssertEquals(0, SymSolve(G, B, X));
  Near('lower triangle only', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolD);
end;

procedure TVMlapackTests.TestSymmetricIndefiniteSolve_S;
var
  A, B, X, G: TVMobjS;
  M: TVMobjZ;
begin
  //Hermitian, not definite: M + M^H
  M := GenZ(5, 5, 41, False);
  A := MkS(M + HermZ(M));
  B := MkS(GenZ(5, 2, 42, False));
  AssertEquals(0, SymSolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolS);
  //only the lower triangle is read
  G := MkS(LowerPlusJunk(M + HermZ(M)));
  AssertEquals(0, SymSolve(G, B, X));
  Near('lower triangle only', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolS);
end;

procedure TVMlapackTests.TestSymmetricIndefiniteSolve_Z;
var
  A, B, X, G: TVMobjZ;
  M: TVMobjZ;
begin
  //Hermitian, not definite: M + M^H
  M := GenZ(5, 5, 41, True);
  A := MkZ(M + HermZ(M));
  B := MkZ(GenZ(5, 2, 42, True));
  AssertEquals(0, HermSolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolD);
  //only the lower triangle is read
  G := MkZ(LowerPlusJunk(M + HermZ(M)));
  AssertEquals(0, HermSolve(G, B, X));
  Near('lower triangle only', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolD);
end;

procedure TVMlapackTests.TestSymmetricIndefiniteSolve_C;
var
  A, B, X, G: TVMobjC;
  M: TVMobjZ;
begin
  //Hermitian, not definite: M + M^H
  M := GenZ(5, 5, 41, True);
  A := MkC(M + HermZ(M));
  B := MkC(GenZ(5, 2, 42, True));
  AssertEquals(0, HermSolve(A, B, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolS);
  //only the lower triangle is read
  G := MkC(LowerPlusJunk(M + HermZ(M)));
  AssertEquals(0, HermSolve(G, B, X));
  Near('lower triangle only', MulZ(ZZ(A), ZZ(X)), ZZ(B), 100*TolS);
end;

procedure TVMlapackTests.TestTridiagSolve_D;
var
  DL, D, DU, B, X: TVMobj;
  Full: TVMobjZ;
begin
  DL := MkD(GenZ(4, 1, 51, False));
  DU := MkD(GenZ(1, 4, 52, False));       //either orientation
  D := MkD(GenZ(5, 1, 53, False) + RowsZ(5, 1, [3, 3, 3, 3, 3]));
  B := MkD(GenZ(5, 2, 54, False));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('T X = B', MulZ(Full, ZZ(X)), ZZ(B), 10*TolD);
  //a tiny diagonal forces the row exchanges
  D := MkD(RowsZ(5, 1, [0.001, 0.002, -0.001, 0.003, 0.001]));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('pivoted: T X = B', MulZ(Full, ZZ(X)), ZZ(B), 1000*TolD);
  //singular: a zero row
  AssertTrue('singular reported', TridiagSolve(MkD(RowsZ(1, 1, [0])), MkD(RowsZ(2, 1, [1, 0])),
    MkD(RowsZ(1, 1, [1])), MkD(RowsZ(2, 1, [1, 1])), X) > 0);
end;

procedure TVMlapackTests.TestTridiagSolve_S;
var
  DL, D, DU, B, X: TVMobjS;
  Full: TVMobjZ;
begin
  DL := MkS(GenZ(4, 1, 51, False));
  DU := MkS(GenZ(1, 4, 52, False));       //either orientation
  D := MkS(GenZ(5, 1, 53, False) + RowsZ(5, 1, [3, 3, 3, 3, 3]));
  B := MkS(GenZ(5, 2, 54, False));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('T X = B', MulZ(Full, ZZ(X)), ZZ(B), 10*TolS);
  //a tiny diagonal forces the row exchanges
  D := MkS(RowsZ(5, 1, [0.001, 0.002, -0.001, 0.003, 0.001]));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('pivoted: T X = B', MulZ(Full, ZZ(X)), ZZ(B), 1000*TolS);
  //singular: a zero row
  AssertTrue('singular reported', TridiagSolve(MkS(RowsZ(1, 1, [0])), MkS(RowsZ(2, 1, [1, 0])),
    MkS(RowsZ(1, 1, [1])), MkS(RowsZ(2, 1, [1, 1])), X) > 0);
end;

procedure TVMlapackTests.TestTridiagSolve_Z;
var
  DL, D, DU, B, X: TVMobjZ;
  Full: TVMobjZ;
begin
  DL := MkZ(GenZ(4, 1, 51, True));
  DU := MkZ(GenZ(1, 4, 52, True));       //either orientation
  D := MkZ(GenZ(5, 1, 53, True) + RowsZ(5, 1, [3, 3, 3, 3, 3]));
  B := MkZ(GenZ(5, 2, 54, True));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('T X = B', MulZ(Full, ZZ(X)), ZZ(B), 10*TolD);
  //a tiny diagonal forces the row exchanges
  D := MkZ(RowsZ(5, 1, [0.001, 0.002, -0.001, 0.003, 0.001]));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('pivoted: T X = B', MulZ(Full, ZZ(X)), ZZ(B), 1000*TolD);
  //singular: a zero row
  AssertTrue('singular reported', TridiagSolve(MkZ(RowsZ(1, 1, [0])), MkZ(RowsZ(2, 1, [1, 0])),
    MkZ(RowsZ(1, 1, [1])), MkZ(RowsZ(2, 1, [1, 1])), X) > 0);
end;

procedure TVMlapackTests.TestTridiagSolve_C;
var
  DL, D, DU, B, X: TVMobjC;
  Full: TVMobjZ;
begin
  DL := MkC(GenZ(4, 1, 51, True));
  DU := MkC(GenZ(1, 4, 52, True));       //either orientation
  D := MkC(GenZ(5, 1, 53, True) + RowsZ(5, 1, [3, 3, 3, 3, 3]));
  B := MkC(GenZ(5, 2, 54, True));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('T X = B', MulZ(Full, ZZ(X)), ZZ(B), 10*TolS);
  //a tiny diagonal forces the row exchanges
  D := MkC(RowsZ(5, 1, [0.001, 0.002, -0.001, 0.003, 0.001]));
  AssertEquals(0, TridiagSolve(DL, D, DU, B, X));
  Full := TridiagMat(ZZ(DL), ZZ(D), ZZ(DU));
  Near('pivoted: T X = B', MulZ(Full, ZZ(X)), ZZ(B), 1000*TolS);
  //singular: a zero row
  AssertTrue('singular reported', TridiagSolve(MkC(RowsZ(1, 1, [0])), MkC(RowsZ(2, 1, [1, 0])),
    MkC(RowsZ(1, 1, [1])), MkC(RowsZ(2, 1, [1, 1])), X) > 0);
end;

procedure TVMlapackTests.TestBandSolve_D;
var
  A, G, B, X, X2: TVMobj;
  M: TVMobjZ;
begin
  //one sub-diagonal, two super-diagonals, strong diagonal
  M := BandOf(GenZ(6, 6, 61, False) + EyeZ(6)*Cplx(4, 0), 1, 2);
  A := MkD(M);
  B := MkD(GenZ(6, 2, 62, False));
  AssertEquals(0, BandSolve(A, B, 1, 2, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolD);
  //elements outside the band are not read
  G := MkD(GenZ(6, 6, 61, False) + EyeZ(6)*Cplx(4, 0));
  AssertEquals(0, BandSolve(G, B, 1, 2, X2));
  Near('outside the band ignored', ZZ(X2), ZZ(X), TolD);
  //weak diagonal: pivoting needed
  M := BandOf(GenZ(6, 6, 63, False), 2, 1);
  A := MkD(M);
  AssertEquals(0, BandSolve(A, B, 2, 1, X));
  Near('pivoted: A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 1000*TolD);
end;

procedure TVMlapackTests.TestBandSolve_S;
var
  A, G, B, X, X2: TVMobjS;
  M: TVMobjZ;
begin
  //one sub-diagonal, two super-diagonals, strong diagonal
  M := BandOf(GenZ(6, 6, 61, False) + EyeZ(6)*Cplx(4, 0), 1, 2);
  A := MkS(M);
  B := MkS(GenZ(6, 2, 62, False));
  AssertEquals(0, BandSolve(A, B, 1, 2, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolS);
  //elements outside the band are not read
  G := MkS(GenZ(6, 6, 61, False) + EyeZ(6)*Cplx(4, 0));
  AssertEquals(0, BandSolve(G, B, 1, 2, X2));
  Near('outside the band ignored', ZZ(X2), ZZ(X), TolS);
  //weak diagonal: pivoting needed
  M := BandOf(GenZ(6, 6, 63, False), 2, 1);
  A := MkS(M);
  AssertEquals(0, BandSolve(A, B, 2, 1, X));
  Near('pivoted: A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 1000*TolS);
end;

procedure TVMlapackTests.TestBandSolve_Z;
var
  A, G, B, X, X2: TVMobjZ;
  M: TVMobjZ;
begin
  //one sub-diagonal, two super-diagonals, strong diagonal
  M := BandOf(GenZ(6, 6, 61, True) + EyeZ(6)*Cplx(4, 0), 1, 2);
  A := MkZ(M);
  B := MkZ(GenZ(6, 2, 62, True));
  AssertEquals(0, BandSolve(A, B, 1, 2, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolD);
  //elements outside the band are not read
  G := MkZ(GenZ(6, 6, 61, True) + EyeZ(6)*Cplx(4, 0));
  AssertEquals(0, BandSolve(G, B, 1, 2, X2));
  Near('outside the band ignored', ZZ(X2), ZZ(X), TolD);
  //weak diagonal: pivoting needed
  M := BandOf(GenZ(6, 6, 63, True), 2, 1);
  A := MkZ(M);
  AssertEquals(0, BandSolve(A, B, 2, 1, X));
  Near('pivoted: A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 1000*TolD);
end;

procedure TVMlapackTests.TestBandSolve_C;
var
  A, G, B, X, X2: TVMobjC;
  M: TVMobjZ;
begin
  //one sub-diagonal, two super-diagonals, strong diagonal
  M := BandOf(GenZ(6, 6, 61, True) + EyeZ(6)*Cplx(4, 0), 1, 2);
  A := MkC(M);
  B := MkC(GenZ(6, 2, 62, True));
  AssertEquals(0, BandSolve(A, B, 1, 2, X));
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolS);
  //elements outside the band are not read
  G := MkC(GenZ(6, 6, 61, True) + EyeZ(6)*Cplx(4, 0));
  AssertEquals(0, BandSolve(G, B, 1, 2, X2));
  Near('outside the band ignored', ZZ(X2), ZZ(X), TolS);
  //weak diagonal: pivoting needed
  M := BandOf(GenZ(6, 6, 63, True), 2, 1);
  A := MkC(M);
  AssertEquals(0, BandSolve(A, B, 2, 1, X));
  Near('pivoted: A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 1000*TolS);
end;

procedure TVMlapackTests.TestTriSolve_D;
var
  T, B, X: TVMobj;
  M, U, L, L1: TVMobjZ;
begin
  M := GenZ(4, 4, 71, False) + EyeZ(4)*Cplx(3, 0);
  U := BandOf(M, 0, 3);
  L := BandOf(M, 3, 0);
  B := MkD(GenZ(4, 2, 72, False));
  T := MkD(M);                       //the full matrix: only the named triangle is read
  AssertEquals(0, TriSolve(T, B, True, X));
  Near('upper', MulZ(U, ZZ(X)), ZZ(B), 10*TolD);
  AssertEquals(0, TriSolve(T, B, False, X));
  Near('lower', MulZ(L, ZZ(X)), ZZ(B), 10*TolD);
  AssertEquals(0, TriSolve(T, B, True, X, True));
  Near('upper, conjugate transpose', MulZ(HermZ(U), ZZ(X)), ZZ(B), 10*TolD);
  AssertEquals(0, TriSolve(T, B, False, X, False, True));
  L1 := UnitDiagOf(L);
  Near('lower, unit diagonal', MulZ(L1, ZZ(X)), ZZ(B), 10*TolD);
  //a zero on the diagonal is reported, 1-based
  T := MkD(RowsZ(2, 2, [1, 2, 0, 0]));
  AssertEquals(2, TriSolve(T, MkD(RowsZ(2, 1, [1, 1])), True, X));
end;

procedure TVMlapackTests.TestTriSolve_S;
var
  T, B, X: TVMobjS;
  M, U, L, L1: TVMobjZ;
begin
  M := GenZ(4, 4, 71, False) + EyeZ(4)*Cplx(3, 0);
  U := BandOf(M, 0, 3);
  L := BandOf(M, 3, 0);
  B := MkS(GenZ(4, 2, 72, False));
  T := MkS(M);                       //the full matrix: only the named triangle is read
  AssertEquals(0, TriSolve(T, B, True, X));
  Near('upper', MulZ(U, ZZ(X)), ZZ(B), 10*TolS);
  AssertEquals(0, TriSolve(T, B, False, X));
  Near('lower', MulZ(L, ZZ(X)), ZZ(B), 10*TolS);
  AssertEquals(0, TriSolve(T, B, True, X, True));
  Near('upper, conjugate transpose', MulZ(HermZ(U), ZZ(X)), ZZ(B), 10*TolS);
  AssertEquals(0, TriSolve(T, B, False, X, False, True));
  L1 := UnitDiagOf(L);
  Near('lower, unit diagonal', MulZ(L1, ZZ(X)), ZZ(B), 10*TolS);
  //a zero on the diagonal is reported, 1-based
  T := MkS(RowsZ(2, 2, [1, 2, 0, 0]));
  AssertEquals(2, TriSolve(T, MkS(RowsZ(2, 1, [1, 1])), True, X));
end;

procedure TVMlapackTests.TestTriSolve_Z;
var
  T, B, X: TVMobjZ;
  M, U, L, L1: TVMobjZ;
begin
  M := GenZ(4, 4, 71, True) + EyeZ(4)*Cplx(3, 0);
  U := BandOf(M, 0, 3);
  L := BandOf(M, 3, 0);
  B := MkZ(GenZ(4, 2, 72, True));
  T := MkZ(M);                       //the full matrix: only the named triangle is read
  AssertEquals(0, TriSolve(T, B, True, X));
  Near('upper', MulZ(U, ZZ(X)), ZZ(B), 10*TolD);
  AssertEquals(0, TriSolve(T, B, False, X));
  Near('lower', MulZ(L, ZZ(X)), ZZ(B), 10*TolD);
  AssertEquals(0, TriSolve(T, B, True, X, True));
  Near('upper, conjugate transpose', MulZ(HermZ(U), ZZ(X)), ZZ(B), 10*TolD);
  AssertEquals(0, TriSolve(T, B, False, X, False, True));
  L1 := UnitDiagOf(L);
  Near('lower, unit diagonal', MulZ(L1, ZZ(X)), ZZ(B), 10*TolD);
  //a zero on the diagonal is reported, 1-based
  T := MkZ(RowsZ(2, 2, [1, 2, 0, 0]));
  AssertEquals(2, TriSolve(T, MkZ(RowsZ(2, 1, [1, 1])), True, X));
end;

procedure TVMlapackTests.TestTriSolve_C;
var
  T, B, X: TVMobjC;
  M, U, L, L1: TVMobjZ;
begin
  M := GenZ(4, 4, 71, True) + EyeZ(4)*Cplx(3, 0);
  U := BandOf(M, 0, 3);
  L := BandOf(M, 3, 0);
  B := MkC(GenZ(4, 2, 72, True));
  T := MkC(M);                       //the full matrix: only the named triangle is read
  AssertEquals(0, TriSolve(T, B, True, X));
  Near('upper', MulZ(U, ZZ(X)), ZZ(B), 10*TolS);
  AssertEquals(0, TriSolve(T, B, False, X));
  Near('lower', MulZ(L, ZZ(X)), ZZ(B), 10*TolS);
  AssertEquals(0, TriSolve(T, B, True, X, True));
  Near('upper, conjugate transpose', MulZ(HermZ(U), ZZ(X)), ZZ(B), 10*TolS);
  AssertEquals(0, TriSolve(T, B, False, X, False, True));
  L1 := UnitDiagOf(L);
  Near('lower, unit diagonal', MulZ(L1, ZZ(X)), ZZ(B), 10*TolS);
  //a zero on the diagonal is reported, 1-based
  T := MkC(RowsZ(2, 2, [1, 2, 0, 0]));
  AssertEquals(2, TriSolve(T, MkC(RowsZ(2, 1, [1, 1])), True, X));
end;

procedure TVMlapackTests.TestLeastSquares_D;
var
  A, B, X, X2: TVMobj;
  Rk: Integer;
begin
  //overdetermined: the residual is orthogonal to A's columns
  A := MkD(GenZ(6, 3, 81, False));
  B := MkD(GenZ(6, 2, 82, False));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(3, X.Rows); AssertEquals(2, X.Cols);
  Near('A^H (A X - B) = 0', MulZ(HermZ(ZZ(A)), MulZ(ZZ(A), ZZ(X)) - ZZ(B)), ZeroZ(3, 2), 10*TolD);
  //a consistent system is solved exactly
  B := MkD(MulZ(ZZ(A), GenZ(3, 1, 83, False)));
  AssertEquals(0, LeastSquares(A, B, X));
  Near('consistent', ZZ(X), ZZ(MkD(GenZ(3, 1, 83, False))), 10*TolD);
  //underdetermined: the minimum-norm solution, which is pinv(A) B
  A := MkD(GenZ(3, 5, 84, False));
  B := MkD(GenZ(3, 2, 85, False));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(5, X.Rows);
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolD);
  Near('minimum norm', ZZ(X), MulZ(ZZ(Pinv(A)), ZZ(B)), 10*TolD);
  //rank deficient, through the SVD
  A := MkD(MulZ(GenZ(5, 2, 86, False), GenZ(2, 4, 87, False)));
  B := MkD(GenZ(5, 1, 88, False));
  AssertEquals(0, LeastSquaresSVD(A, B, X, Rk, TolD));
  AssertEquals(2, Rk);
  Near('rank deficient = pinv(A) B', ZZ(X), MulZ(ZZ(Pinv(A, TolD)), ZZ(B)), 100*TolD);
  //full rank: the two routines agree
  A := MkD(GenZ(6, 3, 81, False));
  B := MkD(GenZ(6, 2, 82, False));
  LeastSquares(A, B, X);
  AssertEquals(0, LeastSquaresSVD(A, B, X2, Rk));
  AssertEquals(3, Rk);
  Near('QR and SVD agree', ZZ(X), ZZ(X2), 10*TolD);
end;

procedure TVMlapackTests.TestLeastSquares_S;
var
  A, B, X, X2: TVMobjS;
  Rk: Integer;
begin
  //overdetermined: the residual is orthogonal to A's columns
  A := MkS(GenZ(6, 3, 81, False));
  B := MkS(GenZ(6, 2, 82, False));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(3, X.Rows); AssertEquals(2, X.Cols);
  Near('A^H (A X - B) = 0', MulZ(HermZ(ZZ(A)), MulZ(ZZ(A), ZZ(X)) - ZZ(B)), ZeroZ(3, 2), 10*TolS);
  //a consistent system is solved exactly
  B := MkS(MulZ(ZZ(A), GenZ(3, 1, 83, False)));
  AssertEquals(0, LeastSquares(A, B, X));
  Near('consistent', ZZ(X), ZZ(MkS(GenZ(3, 1, 83, False))), 10*TolS);
  //underdetermined: the minimum-norm solution, which is pinv(A) B
  A := MkS(GenZ(3, 5, 84, False));
  B := MkS(GenZ(3, 2, 85, False));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(5, X.Rows);
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolS);
  Near('minimum norm', ZZ(X), MulZ(ZZ(Pinv(A)), ZZ(B)), 10*TolS);
  //rank deficient, through the SVD
  A := MkS(MulZ(GenZ(5, 2, 86, False), GenZ(2, 4, 87, False)));
  B := MkS(GenZ(5, 1, 88, False));
  AssertEquals(0, LeastSquaresSVD(A, B, X, Rk, TolS));
  AssertEquals(2, Rk);
  Near('rank deficient = pinv(A) B', ZZ(X), MulZ(ZZ(Pinv(A, TolS)), ZZ(B)), 100*TolS);
  //full rank: the two routines agree
  A := MkS(GenZ(6, 3, 81, False));
  B := MkS(GenZ(6, 2, 82, False));
  LeastSquares(A, B, X);
  AssertEquals(0, LeastSquaresSVD(A, B, X2, Rk));
  AssertEquals(3, Rk);
  Near('QR and SVD agree', ZZ(X), ZZ(X2), 10*TolS);
end;

procedure TVMlapackTests.TestLeastSquares_Z;
var
  A, B, X, X2: TVMobjZ;
  Rk: Integer;
begin
  //overdetermined: the residual is orthogonal to A's columns
  A := MkZ(GenZ(6, 3, 81, True));
  B := MkZ(GenZ(6, 2, 82, True));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(3, X.Rows); AssertEquals(2, X.Cols);
  Near('A^H (A X - B) = 0', MulZ(HermZ(ZZ(A)), MulZ(ZZ(A), ZZ(X)) - ZZ(B)), ZeroZ(3, 2), 10*TolD);
  //a consistent system is solved exactly
  B := MkZ(MulZ(ZZ(A), GenZ(3, 1, 83, True)));
  AssertEquals(0, LeastSquares(A, B, X));
  Near('consistent', ZZ(X), ZZ(MkZ(GenZ(3, 1, 83, True))), 10*TolD);
  //underdetermined: the minimum-norm solution, which is pinv(A) B
  A := MkZ(GenZ(3, 5, 84, True));
  B := MkZ(GenZ(3, 2, 85, True));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(5, X.Rows);
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolD);
  Near('minimum norm', ZZ(X), MulZ(ZZ(Pinv(A)), ZZ(B)), 10*TolD);
  //rank deficient, through the SVD
  A := MkZ(MulZ(GenZ(5, 2, 86, True), GenZ(2, 4, 87, True)));
  B := MkZ(GenZ(5, 1, 88, True));
  AssertEquals(0, LeastSquaresSVD(A, B, X, Rk, TolD));
  AssertEquals(2, Rk);
  Near('rank deficient = pinv(A) B', ZZ(X), MulZ(ZZ(Pinv(A, TolD)), ZZ(B)), 100*TolD);
  //full rank: the two routines agree
  A := MkZ(GenZ(6, 3, 81, True));
  B := MkZ(GenZ(6, 2, 82, True));
  LeastSquares(A, B, X);
  AssertEquals(0, LeastSquaresSVD(A, B, X2, Rk));
  AssertEquals(3, Rk);
  Near('QR and SVD agree', ZZ(X), ZZ(X2), 10*TolD);
end;

procedure TVMlapackTests.TestLeastSquares_C;
var
  A, B, X, X2: TVMobjC;
  Rk: Integer;
begin
  //overdetermined: the residual is orthogonal to A's columns
  A := MkC(GenZ(6, 3, 81, True));
  B := MkC(GenZ(6, 2, 82, True));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(3, X.Rows); AssertEquals(2, X.Cols);
  Near('A^H (A X - B) = 0', MulZ(HermZ(ZZ(A)), MulZ(ZZ(A), ZZ(X)) - ZZ(B)), ZeroZ(3, 2), 10*TolS);
  //a consistent system is solved exactly
  B := MkC(MulZ(ZZ(A), GenZ(3, 1, 83, True)));
  AssertEquals(0, LeastSquares(A, B, X));
  Near('consistent', ZZ(X), ZZ(MkC(GenZ(3, 1, 83, True))), 10*TolS);
  //underdetermined: the minimum-norm solution, which is pinv(A) B
  A := MkC(GenZ(3, 5, 84, True));
  B := MkC(GenZ(3, 2, 85, True));
  AssertEquals(0, LeastSquares(A, B, X));
  AssertEquals(5, X.Rows);
  Near('A X = B', MulZ(ZZ(A), ZZ(X)), ZZ(B), 10*TolS);
  Near('minimum norm', ZZ(X), MulZ(ZZ(Pinv(A)), ZZ(B)), 10*TolS);
  //rank deficient, through the SVD
  A := MkC(MulZ(GenZ(5, 2, 86, True), GenZ(2, 4, 87, True)));
  B := MkC(GenZ(5, 1, 88, True));
  AssertEquals(0, LeastSquaresSVD(A, B, X, Rk, TolS));
  AssertEquals(2, Rk);
  Near('rank deficient = pinv(A) B', ZZ(X), MulZ(ZZ(Pinv(A, TolS)), ZZ(B)), 100*TolS);
  //full rank: the two routines agree
  A := MkC(GenZ(6, 3, 81, True));
  B := MkC(GenZ(6, 2, 82, True));
  LeastSquares(A, B, X);
  AssertEquals(0, LeastSquaresSVD(A, B, X2, Rk));
  AssertEquals(3, Rk);
  Near('QR and SVD agree', ZZ(X), ZZ(X2), 10*TolS);
end;

procedure TVMlapackTests.TestQR_D;
var
  A, Q, R: TVMobj;
  P: TVMobjI;
  i, j: Integer;
  Seen: array[0..4] of Boolean;
begin
  A := MkD(GenZ(5, 3, 91, False));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(5, Q.Rows); AssertEquals(3, Q.Cols); AssertEquals(3, R.Rows); AssertEquals(3, R.Cols);
  Near('Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolD);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(3), 10*TolD);
  for i := 1 to 2 do
    for j := 0 to i-1 do AssertEquals('R below the diagonal', 0.0, AbsZ(ZZ(R), i, j), 0);
  //wide
  A := MkD(GenZ(3, 5, 92, False));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(3, Q.Cols); AssertEquals(5, R.Cols);
  Near('wide: Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolD);
  //pivoted: A[:,P] = Q R, with R's diagonal decreasing in size
  A := MkD(GenZ(5, 5, 93, False));
  AssertEquals(0, QRPivot(A, Q, R, P));
  AssertEquals(5, P.Rows); AssertEquals(1, P.Cols);
  for i := 0 to 4 do Seen[i] := False;
  for i := 0 to 4 do begin
    AssertTrue('P in range', (P[i, 0] >= 0) and (P[i, 0] <= 4));
    AssertFalse('P is a permutation', Seen[P[i, 0]]);
    Seen[P[i, 0]] := True;
  end;
  Near('A[:,P] = Q R', MulZ(ZZ(Q), ZZ(R)), ColsOf(ZZ(A), P), 10*TolD);
  for i := 0 to 3 do
    AssertTrue('|R[i,i]| decreasing', AbsZ(ZZ(R), i, i) >= AbsZ(ZZ(R), i+1, i+1) - TolD);
end;

procedure TVMlapackTests.TestQR_S;
var
  A, Q, R: TVMobjS;
  P: TVMobjI;
  i, j: Integer;
  Seen: array[0..4] of Boolean;
begin
  A := MkS(GenZ(5, 3, 91, False));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(5, Q.Rows); AssertEquals(3, Q.Cols); AssertEquals(3, R.Rows); AssertEquals(3, R.Cols);
  Near('Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolS);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(3), 10*TolS);
  for i := 1 to 2 do
    for j := 0 to i-1 do AssertEquals('R below the diagonal', 0.0, AbsZ(ZZ(R), i, j), 0);
  //wide
  A := MkS(GenZ(3, 5, 92, False));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(3, Q.Cols); AssertEquals(5, R.Cols);
  Near('wide: Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolS);
  //pivoted: A[:,P] = Q R, with R's diagonal decreasing in size
  A := MkS(GenZ(5, 5, 93, False));
  AssertEquals(0, QRPivot(A, Q, R, P));
  AssertEquals(5, P.Rows); AssertEquals(1, P.Cols);
  for i := 0 to 4 do Seen[i] := False;
  for i := 0 to 4 do begin
    AssertTrue('P in range', (P[i, 0] >= 0) and (P[i, 0] <= 4));
    AssertFalse('P is a permutation', Seen[P[i, 0]]);
    Seen[P[i, 0]] := True;
  end;
  Near('A[:,P] = Q R', MulZ(ZZ(Q), ZZ(R)), ColsOf(ZZ(A), P), 10*TolS);
  for i := 0 to 3 do
    AssertTrue('|R[i,i]| decreasing', AbsZ(ZZ(R), i, i) >= AbsZ(ZZ(R), i+1, i+1) - TolS);
end;

procedure TVMlapackTests.TestQR_Z;
var
  A, Q, R: TVMobjZ;
  P: TVMobjI;
  i, j: Integer;
  Seen: array[0..4] of Boolean;
begin
  A := MkZ(GenZ(5, 3, 91, True));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(5, Q.Rows); AssertEquals(3, Q.Cols); AssertEquals(3, R.Rows); AssertEquals(3, R.Cols);
  Near('Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolD);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(3), 10*TolD);
  for i := 1 to 2 do
    for j := 0 to i-1 do AssertEquals('R below the diagonal', 0.0, AbsZ(ZZ(R), i, j), 0);
  //wide
  A := MkZ(GenZ(3, 5, 92, True));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(3, Q.Cols); AssertEquals(5, R.Cols);
  Near('wide: Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolD);
  //pivoted: A[:,P] = Q R, with R's diagonal decreasing in size
  A := MkZ(GenZ(5, 5, 93, True));
  AssertEquals(0, QRPivot(A, Q, R, P));
  AssertEquals(5, P.Rows); AssertEquals(1, P.Cols);
  for i := 0 to 4 do Seen[i] := False;
  for i := 0 to 4 do begin
    AssertTrue('P in range', (P[i, 0] >= 0) and (P[i, 0] <= 4));
    AssertFalse('P is a permutation', Seen[P[i, 0]]);
    Seen[P[i, 0]] := True;
  end;
  Near('A[:,P] = Q R', MulZ(ZZ(Q), ZZ(R)), ColsOf(ZZ(A), P), 10*TolD);
  for i := 0 to 3 do
    AssertTrue('|R[i,i]| decreasing', AbsZ(ZZ(R), i, i) >= AbsZ(ZZ(R), i+1, i+1) - TolD);
end;

procedure TVMlapackTests.TestQR_C;
var
  A, Q, R: TVMobjC;
  P: TVMobjI;
  i, j: Integer;
  Seen: array[0..4] of Boolean;
begin
  A := MkC(GenZ(5, 3, 91, True));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(5, Q.Rows); AssertEquals(3, Q.Cols); AssertEquals(3, R.Rows); AssertEquals(3, R.Cols);
  Near('Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolS);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(3), 10*TolS);
  for i := 1 to 2 do
    for j := 0 to i-1 do AssertEquals('R below the diagonal', 0.0, AbsZ(ZZ(R), i, j), 0);
  //wide
  A := MkC(GenZ(3, 5, 92, True));
  AssertEquals(0, QR(A, Q, R));
  AssertEquals(3, Q.Cols); AssertEquals(5, R.Cols);
  Near('wide: Q R = A', MulZ(ZZ(Q), ZZ(R)), ZZ(A), 10*TolS);
  //pivoted: A[:,P] = Q R, with R's diagonal decreasing in size
  A := MkC(GenZ(5, 5, 93, True));
  AssertEquals(0, QRPivot(A, Q, R, P));
  AssertEquals(5, P.Rows); AssertEquals(1, P.Cols);
  for i := 0 to 4 do Seen[i] := False;
  for i := 0 to 4 do begin
    AssertTrue('P in range', (P[i, 0] >= 0) and (P[i, 0] <= 4));
    AssertFalse('P is a permutation', Seen[P[i, 0]]);
    Seen[P[i, 0]] := True;
  end;
  Near('A[:,P] = Q R', MulZ(ZZ(Q), ZZ(R)), ColsOf(ZZ(A), P), 10*TolS);
  for i := 0 to 3 do
    AssertTrue('|R[i,i]| decreasing', AbsZ(ZZ(R), i, i) >= AbsZ(ZZ(R), i+1, i+1) - TolS);
end;

procedure TVMlapackTests.TestEigSymmetric_D;
var
  A, B, V: TVMobj;
  W, W2: TVMobj;
  M: TVMobjZ;
  i: Integer;
begin
  M := GenZ(5, 5, 101, False);
  A := MkD(M + HermZ(M));
  AssertEquals(0, EigSym(A, W, V));
  AssertEquals(5, W.Rows); AssertEquals(1, W.Cols);
  Near('A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 5, 5)), 20*TolD);
  Near('V^H V = I', MulZ(HermZ(ZZ(V)), ZZ(V)), EyeZ(5), 10*TolD);
  for i := 0 to 3 do AssertTrue('W ascending', W[i, 0] <= W[i+1, 0]);
  W2 := EigValsSym(A);
  Near('values-only agrees', ZZ(W2), ZZ(W), 20*TolD);
  //only the lower triangle is read
  AssertEquals(0, EigSym(MkD(LowerPlusJunk(M + HermZ(M))), W2, V));
  Near('lower triangle only', ZZ(W2), ZZ(W), 20*TolD);
  //[[2,1],[1,2]] has eigenvalues 1 and 3
  AssertEquals(0, EigSym(MkD(RowsZ(2, 2, [2, 1, 1, 2])), W, V));
  AssertEquals(1.0, W[0, 0], TolD);
  AssertEquals(3.0, W[1, 0], TolD);
  //generalised: A v = lambda B v, with V^H B V = I
  B := MkD(HPD(5, 102, False));
  AssertEquals(0, EigSymGen(A, B, W, V));
  Near('A V = B V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(W), 5, 5)), 100*TolD);
  Near('V^H B V = I', MulZ(MulZ(HermZ(ZZ(V)), ZZ(B)), ZZ(V)), EyeZ(5), 100*TolD);
  for i := 0 to 3 do AssertTrue('generalised W ascending', W[i, 0] <= W[i+1, 0]);
  //B not positive definite: n + the order of the failing minor
  AssertEquals(4, EigSymGen(MkD(RowsZ(2, 2, [2, 1, 1, 2])), MkD(RowsZ(2, 2, [1, 2, 2, 1])), W, V));
end;

procedure TVMlapackTests.TestEigSymmetric_S;
var
  A, B, V: TVMobjS;
  W, W2: TVMobjS;
  M: TVMobjZ;
  i: Integer;
begin
  M := GenZ(5, 5, 101, False);
  A := MkS(M + HermZ(M));
  AssertEquals(0, EigSym(A, W, V));
  AssertEquals(5, W.Rows); AssertEquals(1, W.Cols);
  Near('A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 5, 5)), 20*TolS);
  Near('V^H V = I', MulZ(HermZ(ZZ(V)), ZZ(V)), EyeZ(5), 10*TolS);
  for i := 0 to 3 do AssertTrue('W ascending', W[i, 0] <= W[i+1, 0]);
  W2 := EigValsSym(A);
  Near('values-only agrees', ZZ(W2), ZZ(W), 20*TolS);
  //only the lower triangle is read
  AssertEquals(0, EigSym(MkS(LowerPlusJunk(M + HermZ(M))), W2, V));
  Near('lower triangle only', ZZ(W2), ZZ(W), 20*TolS);
  //[[2,1],[1,2]] has eigenvalues 1 and 3
  AssertEquals(0, EigSym(MkS(RowsZ(2, 2, [2, 1, 1, 2])), W, V));
  AssertEquals(1.0, W[0, 0], TolS);
  AssertEquals(3.0, W[1, 0], TolS);
  //generalised: A v = lambda B v, with V^H B V = I
  B := MkS(HPD(5, 102, False));
  AssertEquals(0, EigSymGen(A, B, W, V));
  Near('A V = B V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(W), 5, 5)), 100*TolS);
  Near('V^H B V = I', MulZ(MulZ(HermZ(ZZ(V)), ZZ(B)), ZZ(V)), EyeZ(5), 100*TolS);
  for i := 0 to 3 do AssertTrue('generalised W ascending', W[i, 0] <= W[i+1, 0]);
  //B not positive definite: n + the order of the failing minor
  AssertEquals(4, EigSymGen(MkS(RowsZ(2, 2, [2, 1, 1, 2])), MkS(RowsZ(2, 2, [1, 2, 2, 1])), W, V));
end;

procedure TVMlapackTests.TestEigSymmetric_Z;
var
  A, B, V: TVMobjZ;
  W, W2: TVMobj;
  M: TVMobjZ;
  i: Integer;
begin
  M := GenZ(5, 5, 101, True);
  A := MkZ(M + HermZ(M));
  AssertEquals(0, EigHerm(A, W, V));
  AssertEquals(5, W.Rows); AssertEquals(1, W.Cols);
  Near('A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 5, 5)), 20*TolD);
  Near('V^H V = I', MulZ(HermZ(ZZ(V)), ZZ(V)), EyeZ(5), 10*TolD);
  for i := 0 to 3 do AssertTrue('W ascending', W[i, 0] <= W[i+1, 0]);
  W2 := EigValsHerm(A);
  Near('values-only agrees', ZZ(W2), ZZ(W), 20*TolD);
  //only the lower triangle is read
  AssertEquals(0, EigHerm(MkZ(LowerPlusJunk(M + HermZ(M))), W2, V));
  Near('lower triangle only', ZZ(W2), ZZ(W), 20*TolD);
  //[[2,1],[1,2]] has eigenvalues 1 and 3
  AssertEquals(0, EigHerm(MkZ(RowsZ(2, 2, [2, 1, 1, 2])), W, V));
  AssertEquals(1.0, W[0, 0], TolD);
  AssertEquals(3.0, W[1, 0], TolD);
  //generalised: A v = lambda B v, with V^H B V = I
  B := MkZ(HPD(5, 102, True));
  AssertEquals(0, EigHermGen(A, B, W, V));
  Near('A V = B V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(W), 5, 5)), 100*TolD);
  Near('V^H B V = I', MulZ(MulZ(HermZ(ZZ(V)), ZZ(B)), ZZ(V)), EyeZ(5), 100*TolD);
  for i := 0 to 3 do AssertTrue('generalised W ascending', W[i, 0] <= W[i+1, 0]);
  //B not positive definite: n + the order of the failing minor
  AssertEquals(4, EigHermGen(MkZ(RowsZ(2, 2, [2, 1, 1, 2])), MkZ(RowsZ(2, 2, [1, 2, 2, 1])), W, V));
end;

procedure TVMlapackTests.TestEigSymmetric_C;
var
  A, B, V: TVMobjC;
  W, W2: TVMobjS;
  M: TVMobjZ;
  i: Integer;
begin
  M := GenZ(5, 5, 101, True);
  A := MkC(M + HermZ(M));
  AssertEquals(0, EigHerm(A, W, V));
  AssertEquals(5, W.Rows); AssertEquals(1, W.Cols);
  Near('A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 5, 5)), 20*TolS);
  Near('V^H V = I', MulZ(HermZ(ZZ(V)), ZZ(V)), EyeZ(5), 10*TolS);
  for i := 0 to 3 do AssertTrue('W ascending', W[i, 0] <= W[i+1, 0]);
  W2 := EigValsHerm(A);
  Near('values-only agrees', ZZ(W2), ZZ(W), 20*TolS);
  //only the lower triangle is read
  AssertEquals(0, EigHerm(MkC(LowerPlusJunk(M + HermZ(M))), W2, V));
  Near('lower triangle only', ZZ(W2), ZZ(W), 20*TolS);
  //[[2,1],[1,2]] has eigenvalues 1 and 3
  AssertEquals(0, EigHerm(MkC(RowsZ(2, 2, [2, 1, 1, 2])), W, V));
  AssertEquals(1.0, W[0, 0], TolS);
  AssertEquals(3.0, W[1, 0], TolS);
  //generalised: A v = lambda B v, with V^H B V = I
  B := MkC(HPD(5, 102, True));
  AssertEquals(0, EigHermGen(A, B, W, V));
  Near('A V = B V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(W), 5, 5)), 100*TolS);
  Near('V^H B V = I', MulZ(MulZ(HermZ(ZZ(V)), ZZ(B)), ZZ(V)), EyeZ(5), 100*TolS);
  for i := 0 to 3 do AssertTrue('generalised W ascending', W[i, 0] <= W[i+1, 0]);
  //B not positive definite: n + the order of the failing minor
  AssertEquals(4, EigHermGen(MkC(RowsZ(2, 2, [2, 1, 1, 2])), MkC(RowsZ(2, 2, [1, 2, 2, 1])), W, V));
end;

procedure TVMlapackTests.TestEigGeneralised_D;
var
  A, B: TVMobj;
  Alpha, Beta, V: TVMobjZ;
begin
  A := MkD(GenZ(4, 4, 111, False));
  B := MkD(GenZ(4, 4, 112, False) + EyeZ(4)*Cplx(3, 0));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  AssertEquals(4, Alpha.Rows); AssertEquals(1, Alpha.Cols); AssertEquals(4, V.Cols);
  //A V diag(Beta) = B V diag(Alpha)
  Near('A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 4, 4)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 4, 4)), 100*TolD);
  AssertTrue('eigenvectors are not zero', NormCol(ZZ(V), 0) > 0.1);
  //a rotation against the identity: eigenvalues +i and -i
  A := MkD(RowsZ(2, 2, [0, 1, -1, 0]));
  B := MkD(RowsZ(2, 2, [1, 0, 0, 1]));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  Near('rotation: A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 2, 2)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 2, 2)), 10*TolD);
  AssertEquals(1.0, AbsZ(ZZ(Alpha), 0, 0)/AbsZ(ZZ(Beta), 0, 0), 10*TolD);
  AssertEquals(0.0, ZZ(Alpha)[0, 0].re*ZZ(Beta)[0, 0].re + ZZ(Alpha)[0, 0].im*ZZ(Beta)[0, 0].im, 10*TolD);
end;

procedure TVMlapackTests.TestEigGeneralised_S;
var
  A, B: TVMobjS;
  Alpha, Beta, V: TVMobjC;
begin
  A := MkS(GenZ(4, 4, 111, False));
  B := MkS(GenZ(4, 4, 112, False) + EyeZ(4)*Cplx(3, 0));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  AssertEquals(4, Alpha.Rows); AssertEquals(1, Alpha.Cols); AssertEquals(4, V.Cols);
  //A V diag(Beta) = B V diag(Alpha)
  Near('A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 4, 4)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 4, 4)), 100*TolS);
  AssertTrue('eigenvectors are not zero', NormCol(ZZ(V), 0) > 0.1);
  //a rotation against the identity: eigenvalues +i and -i
  A := MkS(RowsZ(2, 2, [0, 1, -1, 0]));
  B := MkS(RowsZ(2, 2, [1, 0, 0, 1]));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  Near('rotation: A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 2, 2)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 2, 2)), 10*TolS);
  AssertEquals(1.0, AbsZ(ZZ(Alpha), 0, 0)/AbsZ(ZZ(Beta), 0, 0), 10*TolS);
  AssertEquals(0.0, ZZ(Alpha)[0, 0].re*ZZ(Beta)[0, 0].re + ZZ(Alpha)[0, 0].im*ZZ(Beta)[0, 0].im, 10*TolS);
end;

procedure TVMlapackTests.TestEigGeneralised_Z;
var
  A, B: TVMobjZ;
  Alpha, Beta, V: TVMobjZ;
begin
  A := MkZ(GenZ(4, 4, 111, True));
  B := MkZ(GenZ(4, 4, 112, True) + EyeZ(4)*Cplx(3, 0));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  AssertEquals(4, Alpha.Rows); AssertEquals(1, Alpha.Cols); AssertEquals(4, V.Cols);
  //A V diag(Beta) = B V diag(Alpha)
  Near('A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 4, 4)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 4, 4)), 100*TolD);
  AssertTrue('eigenvectors are not zero', NormCol(ZZ(V), 0) > 0.1);
  //a rotation against the identity: eigenvalues +i and -i
  A := MkZ(RowsZ(2, 2, [0, 1, -1, 0]));
  B := MkZ(RowsZ(2, 2, [1, 0, 0, 1]));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  Near('rotation: A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 2, 2)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 2, 2)), 10*TolD);
  AssertEquals(1.0, AbsZ(ZZ(Alpha), 0, 0)/AbsZ(ZZ(Beta), 0, 0), 10*TolD);
  AssertEquals(0.0, ZZ(Alpha)[0, 0].re*ZZ(Beta)[0, 0].re + ZZ(Alpha)[0, 0].im*ZZ(Beta)[0, 0].im, 10*TolD);
end;

procedure TVMlapackTests.TestEigGeneralised_C;
var
  A, B: TVMobjC;
  Alpha, Beta, V: TVMobjC;
begin
  A := MkC(GenZ(4, 4, 111, True));
  B := MkC(GenZ(4, 4, 112, True) + EyeZ(4)*Cplx(3, 0));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  AssertEquals(4, Alpha.Rows); AssertEquals(1, Alpha.Cols); AssertEquals(4, V.Cols);
  //A V diag(Beta) = B V diag(Alpha)
  Near('A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 4, 4)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 4, 4)), 100*TolS);
  AssertTrue('eigenvectors are not zero', NormCol(ZZ(V), 0) > 0.1);
  //a rotation against the identity: eigenvalues +i and -i
  A := MkC(RowsZ(2, 2, [0, 1, -1, 0]));
  B := MkC(RowsZ(2, 2, [1, 0, 0, 1]));
  AssertEquals(0, EigGen(A, B, Alpha, Beta, V));
  Near('rotation: A V Beta = B V Alpha', MulZ(MulZ(ZZ(A), ZZ(V)), DiagMat(ZZ(Beta), 2, 2)),
    MulZ(MulZ(ZZ(B), ZZ(V)), DiagMat(ZZ(Alpha), 2, 2)), 10*TolS);
  AssertEquals(1.0, AbsZ(ZZ(Alpha), 0, 0)/AbsZ(ZZ(Beta), 0, 0), 10*TolS);
  AssertEquals(0.0, ZZ(Alpha)[0, 0].re*ZZ(Beta)[0, 0].re + ZZ(Alpha)[0, 0].im*ZZ(Beta)[0, 0].im, 10*TolS);
end;

procedure TVMlapackTests.TestHessenberg_D;
var
  A, H, Q: TVMobj;
  i, j: Integer;
begin
  A := MkD(GenZ(5, 5, 121, False));
  AssertEquals(0, Hessenberg(A, H, Q));
  Near('Q H Q^H = A', MulZ(MulZ(ZZ(Q), ZZ(H)), HermZ(ZZ(Q))), ZZ(A), 10*TolD);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(5), 10*TolD);
  for i := 2 to 4 do
    for j := 0 to i-2 do AssertEquals('H below the sub-diagonal', 0.0, AbsZ(ZZ(H), i, j), 0);
end;

procedure TVMlapackTests.TestHessenberg_S;
var
  A, H, Q: TVMobjS;
  i, j: Integer;
begin
  A := MkS(GenZ(5, 5, 121, False));
  AssertEquals(0, Hessenberg(A, H, Q));
  Near('Q H Q^H = A', MulZ(MulZ(ZZ(Q), ZZ(H)), HermZ(ZZ(Q))), ZZ(A), 10*TolS);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(5), 10*TolS);
  for i := 2 to 4 do
    for j := 0 to i-2 do AssertEquals('H below the sub-diagonal', 0.0, AbsZ(ZZ(H), i, j), 0);
end;

procedure TVMlapackTests.TestHessenberg_Z;
var
  A, H, Q: TVMobjZ;
  i, j: Integer;
begin
  A := MkZ(GenZ(5, 5, 121, True));
  AssertEquals(0, Hessenberg(A, H, Q));
  Near('Q H Q^H = A', MulZ(MulZ(ZZ(Q), ZZ(H)), HermZ(ZZ(Q))), ZZ(A), 10*TolD);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(5), 10*TolD);
  for i := 2 to 4 do
    for j := 0 to i-2 do AssertEquals('H below the sub-diagonal', 0.0, AbsZ(ZZ(H), i, j), 0);
end;

procedure TVMlapackTests.TestHessenberg_C;
var
  A, H, Q: TVMobjC;
  i, j: Integer;
begin
  A := MkC(GenZ(5, 5, 121, True));
  AssertEquals(0, Hessenberg(A, H, Q));
  Near('Q H Q^H = A', MulZ(MulZ(ZZ(Q), ZZ(H)), HermZ(ZZ(Q))), ZZ(A), 10*TolS);
  Near('Q^H Q = I', MulZ(HermZ(ZZ(Q)), ZZ(Q)), EyeZ(5), 10*TolS);
  for i := 2 to 4 do
    for j := 0 to i-2 do AssertEquals('H below the sub-diagonal', 0.0, AbsZ(ZZ(H), i, j), 0);
end;

procedure TVMlapackTests.TestConditionAndNorms_D;
var
  A: TVMobj;
begin
  A := MkD(RowsZ(2, 2, [1, -2, 3, 4]));
  AssertEquals(6.0, Norm1(A), TolD);
  AssertEquals(7.0, NormInf(A), TolD);
  AssertEquals(Sqrt(30.0), NormFro(A), TolD);
  AssertEquals(4.0, NormMax(A), TolD);
  //not square: 1-norm is the largest column sum, infinity-norm the largest row sum
  A := MkD(RowsZ(2, 3, [1, -5, 2,  3, 1, -1]));
  AssertEquals(6.0, Norm1(A), TolD);
  AssertEquals(8.0, NormInf(A), TolD);
  //diag(4,2,1): |A|_1 = 4, |inv(A)|_1 = 1
  A := MkD(RowsZ(3, 3, [4, 0, 0,  0, 2, 0,  0, 0, 1]));
  AssertEquals(0.25, RCond(A), 10*TolD);
  A := MkD(RowsZ(2, 2, [1, 2, 2, 4]));
  AssertEquals('singular', 0.0, RCond(A), 0);
  //general: within the estimator's usual factor of the exact value
  A := MkD(GenZ(5, 5, 131, False));
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) < 3);
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) > 1/3);
end;

procedure TVMlapackTests.TestConditionAndNorms_S;
var
  A: TVMobjS;
begin
  A := MkS(RowsZ(2, 2, [1, -2, 3, 4]));
  AssertEquals(6.0, Norm1(A), TolS);
  AssertEquals(7.0, NormInf(A), TolS);
  AssertEquals(Sqrt(30.0), NormFro(A), TolS);
  AssertEquals(4.0, NormMax(A), TolS);
  //not square: 1-norm is the largest column sum, infinity-norm the largest row sum
  A := MkS(RowsZ(2, 3, [1, -5, 2,  3, 1, -1]));
  AssertEquals(6.0, Norm1(A), TolS);
  AssertEquals(8.0, NormInf(A), TolS);
  //diag(4,2,1): |A|_1 = 4, |inv(A)|_1 = 1
  A := MkS(RowsZ(3, 3, [4, 0, 0,  0, 2, 0,  0, 0, 1]));
  AssertEquals(0.25, RCond(A), 10*TolS);
  A := MkS(RowsZ(2, 2, [1, 2, 2, 4]));
  AssertEquals('singular', 0.0, RCond(A), 0);
  //general: within the estimator's usual factor of the exact value
  A := MkS(GenZ(5, 5, 131, False));
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) < 3);
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) > 1/3);
end;

procedure TVMlapackTests.TestConditionAndNorms_Z;
var
  A: TVMobjZ;
begin
  A := MkZ(RowsZ(2, 2, [1, -2, 3, 4]));
  AssertEquals(6.0, Norm1(A), TolD);
  AssertEquals(7.0, NormInf(A), TolD);
  AssertEquals(Sqrt(30.0), NormFro(A), TolD);
  AssertEquals(4.0, NormMax(A), TolD);
  //not square: 1-norm is the largest column sum, infinity-norm the largest row sum
  A := MkZ(RowsZ(2, 3, [1, -5, 2,  3, 1, -1]));
  AssertEquals(6.0, Norm1(A), TolD);
  AssertEquals(8.0, NormInf(A), TolD);
  //diag(4,2,1): |A|_1 = 4, |inv(A)|_1 = 1
  A := MkZ(RowsZ(3, 3, [4, 0, 0,  0, 2, 0,  0, 0, 1]));
  AssertEquals(0.25, RCond(A), 10*TolD);
  A := MkZ(RowsZ(2, 2, [1, 2, 2, 4]));
  AssertEquals('singular', 0.0, RCond(A), 0);
  //general: within the estimator's usual factor of the exact value
  A := MkZ(GenZ(5, 5, 131, True));
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) < 3);
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) > 1/3);
end;

procedure TVMlapackTests.TestConditionAndNorms_C;
var
  A: TVMobjC;
begin
  A := MkC(RowsZ(2, 2, [1, -2, 3, 4]));
  AssertEquals(6.0, Norm1(A), TolS);
  AssertEquals(7.0, NormInf(A), TolS);
  AssertEquals(Sqrt(30.0), NormFro(A), TolS);
  AssertEquals(4.0, NormMax(A), TolS);
  //not square: 1-norm is the largest column sum, infinity-norm the largest row sum
  A := MkC(RowsZ(2, 3, [1, -5, 2,  3, 1, -1]));
  AssertEquals(6.0, Norm1(A), TolS);
  AssertEquals(8.0, NormInf(A), TolS);
  //diag(4,2,1): |A|_1 = 4, |inv(A)|_1 = 1
  A := MkC(RowsZ(3, 3, [4, 0, 0,  0, 2, 0,  0, 0, 1]));
  AssertEquals(0.25, RCond(A), 10*TolS);
  A := MkC(RowsZ(2, 2, [1, 2, 2, 4]));
  AssertEquals('singular', 0.0, RCond(A), 0);
  //general: within the estimator's usual factor of the exact value
  A := MkC(GenZ(5, 5, 131, True));
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) < 3);
  AssertTrue('RCond near 1/(|A| |inv A|)', RCondRatio(ZZ(A), RCond(A)) > 1/3);
end;

procedure TVMlapackTests.Raise_SchurReal_D;
var
  A, T, Z: TVMobj;
begin
  A := MkD(GenZ(3, 3, 141, False));
  Schur(A, T, Z);
end;

procedure TVMlapackTests.TestSchur_D;
{$IFDEF USE_LAPACKE}
var
  A, T, Z: TVMobj;
  i, j: Integer;
begin
  A := MkD(GenZ(5, 5, 141, False));
  AssertEquals(0, Schur(A, T, Z));
  Near('Z T Z^H = A', MulZ(MulZ(ZZ(Z), ZZ(T)), HermZ(ZZ(Z))), ZZ(A), 20*TolD);
  Near('Z^H Z = I', MulZ(HermZ(ZZ(Z)), ZZ(Z)), EyeZ(5), 10*TolD);
  //real Schur form: zero below the sub-diagonal, and no two 2 x 2 blocks overlapping
  for i := 2 to 4 do
    for j := 0 to i-2 do AssertEquals('T below the sub-diagonal', 0.0, AbsZ(ZZ(T), i, j), 0);
  for i := 1 to 3 do
    AssertTrue('2 x 2 blocks do not overlap', (AbsZ(ZZ(T), i, i-1) = 0) or (AbsZ(ZZ(T), i+1, i) = 0));
end;
{$ELSE}
begin
  //the plain-Pascal core has no real Schur form: it must say so, not return rubbish
  AssertException(EAssertionFailed, @Raise_SchurReal_D);
end;
{$ENDIF}

procedure TVMlapackTests.Raise_SchurReal_S;
var
  A, T, Z: TVMobjS;
begin
  A := MkS(GenZ(3, 3, 141, False));
  Schur(A, T, Z);
end;

procedure TVMlapackTests.TestSchur_S;
{$IFDEF USE_LAPACKE}
var
  A, T, Z: TVMobjS;
  i, j: Integer;
begin
  A := MkS(GenZ(5, 5, 141, False));
  AssertEquals(0, Schur(A, T, Z));
  Near('Z T Z^H = A', MulZ(MulZ(ZZ(Z), ZZ(T)), HermZ(ZZ(Z))), ZZ(A), 20*TolS);
  Near('Z^H Z = I', MulZ(HermZ(ZZ(Z)), ZZ(Z)), EyeZ(5), 10*TolS);
  //real Schur form: zero below the sub-diagonal, and no two 2 x 2 blocks overlapping
  for i := 2 to 4 do
    for j := 0 to i-2 do AssertEquals('T below the sub-diagonal', 0.0, AbsZ(ZZ(T), i, j), 0);
  for i := 1 to 3 do
    AssertTrue('2 x 2 blocks do not overlap', (AbsZ(ZZ(T), i, i-1) = 0) or (AbsZ(ZZ(T), i+1, i) = 0));
end;
{$ELSE}
begin
  //the plain-Pascal core has no real Schur form: it must say so, not return rubbish
  AssertException(EAssertionFailed, @Raise_SchurReal_S);
end;
{$ENDIF}

procedure TVMlapackTests.TestSchur_Z;
var
  A, T, Z: TVMobjZ;
  i, j: Integer;
begin
  A := MkZ(GenZ(5, 5, 141, True));
  AssertEquals(0, Schur(A, T, Z));
  Near('Z T Z^H = A', MulZ(MulZ(ZZ(Z), ZZ(T)), HermZ(ZZ(Z))), ZZ(A), 20*TolD);
  Near('Z^H Z = I', MulZ(HermZ(ZZ(Z)), ZZ(Z)), EyeZ(5), 10*TolD);
  for i := 1 to 4 do
    for j := 0 to i-1 do AssertEquals('T below the diagonal', 0.0, AbsZ(ZZ(T), i, j), 0);
end;

procedure TVMlapackTests.TestSchur_C;
var
  A, T, Z: TVMobjC;
  i, j: Integer;
begin
  A := MkC(GenZ(5, 5, 141, True));
  AssertEquals(0, Schur(A, T, Z));
  Near('Z T Z^H = A', MulZ(MulZ(ZZ(Z), ZZ(T)), HermZ(ZZ(Z))), ZZ(A), 20*TolS);
  Near('Z^H Z = I', MulZ(HermZ(ZZ(Z)), ZZ(Z)), EyeZ(5), 10*TolS);
  for i := 1 to 4 do
    for j := 0 to i-1 do AssertEquals('T below the diagonal', 0.0, AbsZ(ZZ(T), i, j), 0);
end;

procedure TVMlapackTests.TestEigComplex_Z;
var
  A, W, V: TVMobjZ;
  j: Integer;
begin
  A := MkZ(GenZ(5, 5, 151, True));
  AssertEquals(0, Eig(A, W, V));
  AssertEquals(5, W.Rows); AssertEquals(1, W.Cols);
  Near('A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 5, 5)), 100*TolD);
  for j := 0 to 4 do AssertEquals('unit eigenvectors', 1.0, NormCol(ZZ(V), j), 10*TolD);
  //a rotation by a quarter turn: eigenvalues +i and -i
  A := MkZ(RowsZ(2, 2, [0, 1, -1, 0]));
  AssertEquals(0, Eig(A, W, V));
  AssertEquals(0.0, ZZ(W)[0, 0].re, 10*TolD);
  AssertEquals(1.0, System.Abs(ZZ(W)[0, 0].im), 10*TolD);
  AssertEquals(0.0, ZZ(W)[0, 0].im + ZZ(W)[1, 0].im, 10*TolD);
  //an upper triangular matrix with a repeated eigenvalue still gives an eigen-pair per column
  A := MkZ(RowsZ(3, 3, [2, 1, 0,  0, 2, 1,  0, 0, 5]));
  AssertEquals(0, Eig(A, W, V));
  Near('defective: A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 3, 3)), 100*TolD);
end;

procedure TVMlapackTests.TestEigComplex_C;
var
  A, W, V: TVMobjC;
  j: Integer;
begin
  A := MkC(GenZ(5, 5, 151, True));
  AssertEquals(0, Eig(A, W, V));
  AssertEquals(5, W.Rows); AssertEquals(1, W.Cols);
  Near('A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 5, 5)), 100*TolS);
  for j := 0 to 4 do AssertEquals('unit eigenvectors', 1.0, NormCol(ZZ(V), j), 10*TolS);
  //a rotation by a quarter turn: eigenvalues +i and -i
  A := MkC(RowsZ(2, 2, [0, 1, -1, 0]));
  AssertEquals(0, Eig(A, W, V));
  AssertEquals(0.0, ZZ(W)[0, 0].re, 10*TolS);
  AssertEquals(1.0, System.Abs(ZZ(W)[0, 0].im), 10*TolS);
  AssertEquals(0.0, ZZ(W)[0, 0].im + ZZ(W)[1, 0].im, 10*TolS);
  //an upper triangular matrix with a repeated eigenvalue still gives an eigen-pair per column
  A := MkC(RowsZ(3, 3, [2, 1, 0,  0, 2, 1,  0, 0, 5]));
  AssertEquals(0, Eig(A, W, V));
  Near('defective: A V = V diag(W)', MulZ(ZZ(A), ZZ(V)), MulZ(ZZ(V), DiagMat(ZZ(W), 3, 3)), 100*TolS);
end;

procedure TVMlapackTests.Raise_CholeskyNonSquare;
var L: TVMobj;
begin
  Cholesky(TVMobj.Create(2, 3), L);
end;

procedure TVMlapackTests.Raise_CholeskySolveRowMismatch;
var A, B, X: TVMobj;
begin
  A := TVMobj.Create(2, 2, [2, 0, 0, 2]);
  B := TVMobj.Create(3, 1);
  CholeskySolve(A, B, X);
end;

procedure TVMlapackTests.Raise_TridiagLengthMismatch;
var X: TVMobj;
begin
  TridiagSolve(TVMobj.Create(3, 1), TVMobj.Create(3, 1), TVMobj.Create(2, 1), TVMobj.Create(3, 1), X);
end;

procedure TVMlapackTests.Raise_BandSolveBadBandwidth;
var A, B, X: TVMobj;
begin
  A := TVMobj.Create(2, 2, [2, 0, 0, 2]);
  B := TVMobj.Create(2, 1);
  BandSolve(A, B, 2, 0, X);
end;

procedure TVMlapackTests.TestShapeAsserts;
begin
  AssertException(EAssertionFailed, @Raise_CholeskyNonSquare);
  AssertException(EAssertionFailed, @Raise_CholeskySolveRowMismatch);
  AssertException(EAssertionFailed, @Raise_TridiagLengthMismatch);
  AssertException(EAssertionFailed, @Raise_BandSolveBadBandwidth);
end;

initialization
  RegisterTest(TVMlapackTests);

end.
