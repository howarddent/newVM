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

unit newVMvmlTests;

{*******************************************************************************

     FPCUnit tests for newVMvml.pas (elementwise maths on the four TVMobj*
     types, through MKL's vector-maths library or its plain-Pascal bodies).

     One test per function. Each checks every type the function exists for
     against reference values computed outside this library (mpmath, 40
     digits). The single-precision references were computed from the
     inputs as rounded to single, so they test the function and not the
     rounding of its argument.

     Tolerances: 1e-12 for double and 1e-5 for single, scaled by the size
     of the reference once that exceeds 1. Four functions whose results
     run to very small values (Erfc, CdfNorm, ExpInt1, TGamma) are
     compared in relative terms instead, at 1e-11 and 1e-5; a single
     reference below 1e-30 is skipped, as it is not representable.

     Registered here; run by newVMtest.lpr with the rest of the suite.

*******************************************************************************}

{$mode objfpc}{$H+}

{$I newVMConfig.inc}

interface

uses
  Classes, SysUtils, Math, fpcunit, testregistry,
  OneAPI, newVM, newVMSingle, newVMComplex, newVMComplexSingle, newVMvml;

type

  { TVMvmlTests }

  TVMvmlTests = class(TTestCase)
  private
    procedure CheckD(const Name: string; const R: TVMobj; const Ref: array of Double; Rel: Boolean);
    procedure CheckS(const Name: string; const R: TVMobjS; const Ref: array of Double; Rel: Boolean);
    procedure CheckZ(const Name: string; const R: TVMobjZ; const Ref: array of Double);
    procedure CheckC(const Name: string; const R: TVMobjC; const Ref: array of Double);
    procedure Raise_HypotDimMismatch;
  published
    procedure TestArcSin;
    procedure TestArcCos;
    procedure TestArcTan;
    procedure TestCosh;
    procedure TestTanh;
    procedure TestArcSinh;
    procedure TestArcCosh;
    procedure TestArcTanh;
    procedure TestLog10;
    procedure TestLog2;
    procedure TestLog1p;
    procedure TestExpm1;
    procedure TestExp2;
    procedure TestExp10;
    procedure TestCbrt;
    procedure TestInvSqrt;
    procedure TestInvCbrt;
    procedure TestPow2o3;
    procedure TestPow3o2;
    procedure TestErf;
    procedure TestErfc;
    procedure TestErfInv;
    procedure TestErfcInv;
    procedure TestCdfNorm;
    procedure TestCdfNormInv;
    procedure TestLGamma;
    procedure TestTGamma;
    procedure TestExpInt1;
    procedure TestFloor;
    procedure TestCeil;
    procedure TestTrunc;
    procedure TestRound;
    procedure TestNearbyInt;
    procedure TestRint;
    procedure TestFrac;
    procedure TestCosPi;
    procedure TestSinPi;
    procedure TestTanPi;
    procedure TestCosD;
    procedure TestSinD;
    procedure TestTanD;
    procedure TestArcTan2;
    procedure TestHypot;
    procedure TestFMod;
    procedure TestRemainder;
    procedure TestFMax;
    procedure TestFMin;
    procedure TestCopySign;
    procedure TestFDim;
    procedure TestPowerElementwise;
    procedure TestPowerScalarExponent;
    procedure TestAbsRealAndComplex;
    procedure TestArg;
    procedure TestConjAndMulByConj;
    procedure TestCIS;
    procedure TestSinCos;
    procedure TestModf;
    procedure TestLinearFrac;
    procedure TestShapeKeptAndInputUntouched;
    procedure TestRoundTrips;
    procedure TestDimensionMismatchAsserts;
  end;

implementation

const
  DblTol = 1e-12;
  SngTol = 1e-5;
  DblRelTol = 1e-11;

{ Row vectors from a list of values. RowZ/RowC take (re, im) pairs. }
function RowD(const V: array of Double): TVMobj;
var i: Integer;
begin
  Result := TVMobj.Create(1, Length(V));
  for i := 0 to High(V) do Result[0, i] := V[i];
end;

function RowS(const V: array of Double): TVMobjS;
var i: Integer;
begin
  Result := TVMobjS.Create(1, Length(V));
  for i := 0 to High(V) do Result[0, i] := V[i];
end;

function RowZ(const V: array of Double): TVMobjZ;
var i: Integer;
begin
  Result := TVMobjZ.Create(1, Length(V) div 2);
  for i := 0 to Length(V) div 2 - 1 do Result[0, i] := Cplx(V[2*i], V[2*i+1]);
end;

function RowC(const V: array of Double): TVMobjC;
var
  i: Integer;
  z: TComplex8;
begin
  Result := TVMobjC.Create(1, Length(V) div 2);
  for i := 0 to Length(V) div 2 - 1 do begin
    z.re := V[2*i]; z.im := V[2*i+1];
    Result[0, i] := z;
  end;
end;

function Scale(Ref: Double): Double;
begin
  if System.Abs(Ref) > 1 then Result := System.Abs(Ref) else Result := 1;
end;

procedure TVMvmlTests.CheckD(const Name: string; const R: TVMobj; const Ref: array of Double; Rel: Boolean);
var i: Integer;
begin
  AssertEquals(Name + ' (double): rows', 1, R.Rows);
  AssertEquals(Name + ' (double): cols', Length(Ref), R.Cols);
  for i := 0 to High(Ref) do
    if Rel then
      AssertEquals(Name + ' (double) element ' + IntToStr(i), Ref[i], R[0, i], DblRelTol*System.Abs(Ref[i]))
    else
      AssertEquals(Name + ' (double) element ' + IntToStr(i), Ref[i], R[0, i], DblTol*Scale(Ref[i]));
end;

procedure TVMvmlTests.CheckS(const Name: string; const R: TVMobjS; const Ref: array of Double; Rel: Boolean);
var i: Integer;
begin
  AssertEquals(Name + ' (single): rows', 1, R.Rows);
  AssertEquals(Name + ' (single): cols', Length(Ref), R.Cols);
  for i := 0 to High(Ref) do
    if Rel then begin
      if System.Abs(Ref[i]) > 1e-30 then
        AssertEquals(Name + ' (single) element ' + IntToStr(i), Ref[i], R[0, i], SngTol*System.Abs(Ref[i]));
    end
    else
      AssertEquals(Name + ' (single) element ' + IntToStr(i), Ref[i], R[0, i], SngTol*Scale(Ref[i]));
end;

procedure TVMvmlTests.CheckZ(const Name: string; const R: TVMobjZ; const Ref: array of Double);
var i: Integer;
begin
  AssertEquals(Name + ' (complex double): cols', Length(Ref) div 2, R.Cols);
  for i := 0 to Length(Ref) div 2 - 1 do begin
    AssertEquals(Name + ' (complex double) re ' + IntToStr(i), Ref[2*i], R[0, i].re, DblTol*Scale(Ref[2*i]));
    AssertEquals(Name + ' (complex double) im ' + IntToStr(i), Ref[2*i+1], R[0, i].im, DblTol*Scale(Ref[2*i+1]));
  end;
end;

procedure TVMvmlTests.CheckC(const Name: string; const R: TVMobjC; const Ref: array of Double);
var i: Integer;
begin
  AssertEquals(Name + ' (complex single): cols', Length(Ref) div 2, R.Cols);
  for i := 0 to Length(Ref) div 2 - 1 do begin
    AssertEquals(Name + ' (complex single) re ' + IntToStr(i), Ref[2*i], R[0, i].re, SngTol*Scale(Ref[2*i]));
    AssertEquals(Name + ' (complex single) im ' + IntToStr(i), Ref[2*i+1], R[0, i].im, SngTol*Scale(Ref[2*i+1]));
  end;
end;

procedure TVMvmlTests.TestArcSin;
begin
  CheckD('ArcSin', ArcSin(RowD([-0.9, -0.3, 0, 0.5, 0.99])), [-1.1197695149986342, -0.3046926540153975, 0, 0.5235987755982989, 1.4292568534704693], False);
  CheckS('ArcSin', ArcSin(RowS([-0.9, -0.3, 0, 0.5, 0.99])), [-1.119769460301664, -0.3046926665119266, 0, 0.5235987755982989, 1.4292569210746653], False);
  CheckZ('ArcSin', ArcSin(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.4522784471511907, 0.5306375309525179,  -1.3148345186586525, 1.0063002971408963,  1.0634400235777521, -1.4693517443681852,  0.2457320061010797, -0.6703367429877897,  -0.11069455915999245, 1.199876150790622]);
  CheckC('ArcSin', ArcSin(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.4522784471511907, 0.5306375309525179,  -1.3148345093510057, 1.0063003003282087,  1.0634400235777521, -1.4693517443681852,  0.24573201728869237, -0.670336734663863,  -0.11069456080214231, 1.1998761509427764]);
end;

procedure TVMvmlTests.TestArcCos;
begin
  CheckD('ArcCos', ArcCos(RowD([-0.9, -0.3, 0, 0.5, 0.99])), [2.6905658417935308, 1.8754889808102941, 1.5707963267948966, 1.0471975511965979, 0.1415394733244273], False);
  CheckS('ArcCos', ArcCos(RowS([-0.9, -0.3, 0, 0.5, 0.99])), [2.6905657870965607, 1.8754889933068233, 1.5707963267948966, 1.0471975511965979, 0.14153940572023133], False);
  CheckZ('ArcCos', ArcCos(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [1.1185178796437059, -0.5306375309525179,  2.8856308454535493, -1.0063002971408963,  0.5073563032171445, 1.4693517443681852,  1.3250643206938169, 0.6703367429877897,  1.6814908859548892, -1.199876150790622]);
  CheckC('ArcCos', ArcCos(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [1.1185178796437059, -0.5306375309525179,  2.885630836145902, -1.0063003003282087,  0.5073563032171445, 1.4693517443681852,  1.3250643095062042, 0.670336734663863,  1.681490887597039, -1.1998761509427764]);
end;

procedure TVMvmlTests.TestArcTan;
begin
  CheckD('ArcTan', ArcTan(RowD([-10, -1, 0, 0.5, 3])), [-1.4711276743037347, -0.7853981633974483, 0, 0.4636476090008061, 1.2490457723982544], False);
  CheckS('ArcTan', ArcTan(RowS([-10, -1, 0, 0.5, 3])), [-1.4711276743037347, -0.7853981633974483, 0, 0.4636476090008061, 1.2490457723982544], False);
  CheckZ('ArcTan', ArcTan(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5535743588970452, 0.40235947810852507,  -0.995437397582047, 0.0908057007274659,  1.1780972450961724, -0.17328679513998632,  0.48003518120284394, -0.7016804321523099,  -1.4204581310948328, 0.7692088566784916]);
  CheckC('ArcTan', ArcTan(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5535743588970452, 0.40235947810852507,  -0.9954373985758627, 0.090805704216863,  1.1780972450961724, -0.17328679513998632,  0.48003518520315575, -0.7016804094838772,  -1.420458129117923, 0.7692088556982059]);
end;

procedure TVMvmlTests.TestCosh;
begin
  CheckD('Cosh', Cosh(RowD([-2, -0.5, 0, 1, 3])), [3.7621956910836314, 1.1276259652063807, 1, 1.5430806348152437, 10.067661995777765], False);
  CheckS('Cosh', Cosh(RowS([-2, -0.5, 0, 1, 3])), [3.7621956910836314, 1.1276259652063807, 1, 1.5430806348152437, 10.067661995777765], False);
  CheckZ('Cosh', Cosh(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.9895848833999199, 0.24982639750046154,  2.2473427428118016, -0.629245104609365,  2.0327230070196656, -3.0518977991518,  0.7995189955990348, -0.1961773591614612,  0.07215666780674598, -0.20083165315764243]);
  CheckC('Cosh', Cosh(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.9895848833999199, 0.24982639750046154,  2.2473427345245556, -0.6292451288586607,  2.0327230070196656, -3.0518977991518,  0.7995190064033962, -0.1961773644128162,  0.0721566678491903, -0.2008316561900629]);
end;

procedure TVMvmlTests.TestTanh;
begin
  CheckD('Tanh', Tanh(RowD([-2, -0.5, 0, 1, 3])), [-0.9640275800758169, -0.46211715726000974, 0, 0.7615941559557649, 0.9950547536867305], False);
  CheckS('Tanh', Tanh(RowS([-2, -0.5, 0, 1, 3])), [-0.9640275800758169, -0.46211715726000974, 0, 0.7615941559557649, 0.9950547536867305], False);
  CheckZ('Tanh', Tanh(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5640831412674985, 0.40389645531602575,  -0.9196619044128924, 0.05183536190635421,  1.0147936161466335, -0.03381282607989669,  0.4697051659675581, -0.72703718624352,  -4.509803342719126, 1.549409325507894]);
  CheckC('Tanh', Tanh(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5640831412674985, 0.40389645531602575,  -0.9196619055494578, 0.05183536377685388,  1.0147936161466335, -0.03381282607989669,  0.46970517341782725, -0.7270371625095902,  -4.509803292240975, 1.5494092838589626]);
end;

procedure TVMvmlTests.TestArcSinh;
begin
  CheckD('ArcSinh', ArcSinh(RowD([-5, -0.1, 0, 1, 10])), [-2.3124383412727525, -0.09983407889920756, 0, 0.881373587019543, 2.99822295029797], False);
  CheckS('ArcSinh', ArcSinh(RowS([-5, -0.1, 0, 1, 10])), [-2.3124383412727525, -0.09983408038192852, 0, 0.881373587019543, 2.99822295029797], False);
  CheckZ('ArcSinh', ArcSinh(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5306375309525179, 0.4522784471511907,  -1.2062459253315083, 0.1655799677837301,  1.5285709194809982, -0.42707858639247614,  0.38559098731817487, -0.7089034409655053,  -0.9829370179713877, 1.395847113661427]);
  CheckC('ArcSinh', ArcSinh(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5306375309525179, 0.4522784471511907,  -1.2062459262409615, 0.1655799742970979,  1.5285709194809982, -0.42707858639247614,  0.3855909964155603, -0.7089034234925614,  -0.9829370185564361, 1.3958471111646427]);
end;

procedure TVMvmlTests.TestArcCosh;
begin
  CheckD('ArcCosh', ArcCosh(RowD([1, 1.5, 2, 10])), [0, 0.9624236501192069, 1.3169578969248168, 2.993222846126381], False);
  CheckS('ArcCosh', ArcCosh(RowS([1, 1.5, 2, 10])), [0, 0.9624236501192069, 1.3169578969248168, 2.993222846126381], False);
  CheckZ('ArcCosh', ArcCosh(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5306375309525179, 1.1185178796437059,  1.0063002971408963, 2.8856308454535493,  1.4693517443681852, -0.5073563032171445,  0.6703367429877897, -1.3250643206938169,  1.199876150790622, 1.6814908859548892]);
  CheckC('ArcCosh', ArcCosh(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.5306375309525179, 1.1185178796437059,  1.0063003003282087, 2.885630836145902,  1.4693517443681852, -0.5073563032171445,  0.670336734663863, -1.3250643095062042,  1.1998761509427764, 1.681490887597039]);
end;

procedure TVMvmlTests.TestArcTanh;
begin
  CheckD('ArcTanh', ArcTanh(RowD([-0.9, -0.2, 0, 0.5, 0.99])), [-1.4722194895832204, -0.2027325540540822, 0, 0.5493061443340549, 2.6466524123622457], False);
  CheckS('ArcTanh', ArcTanh(RowS([-0.9, -0.2, 0, 0.5, 0.99])), [-1.4722193640997716, -0.20273255715849078, 0, 0.5493061443340549, 2.6466528915957985], False);
  CheckZ('ArcTanh', ArcTanh(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.40235947810852507, 0.5535743588970452,  -0.7314221074552661, 1.3603010396687738,  0.40235947810852507, -1.3389725222944935,  0.19988189602962927, -0.6396697661585148,  -0.06109248898202376, 0.9884471925562561]);
  CheckC('ArcTanh', ArcTanh(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.40235947810852507, 0.5535743588970452,  -0.7314221024780736, 1.3603010332537258,  0.40235947810852507, -1.3389725222944935,  0.19988190618507343, -0.6396697606901988,  -0.061092489879103255, 0.9884471927239346]);
end;

procedure TVMvmlTests.TestLog10;
begin
  CheckD('Log10', Log10(RowD([0.001, 0.5, 1, 7, 100000])), [-3, -0.3010299956639812, 0, 0.8450980400142568, 5], False);
  CheckS('Log10', Log10(RowS([0.001, 0.5, 1, 7, 100000])), [-2.9999999793721193, -0.3010299956639812, 0, 0.8450980400142568, 5], False);
  CheckZ('Log10', Log10(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [-0.1505149978319906, 0.34109408846046035,  0.18460792870507142, 1.278648551446835,  0.34948500216800943, -0.20135959813668658,  -0.11828600321853139, -0.5063459083693582,  0.179917741169944, 0.7397545759651869]);
  CheckC('Log10', Log10(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [-0.1505149978319906, 0.34109408846046035,  0.1846079293688142, 1.2786485481281211,  0.34948500216800943, -0.20135959813668658,  -0.11828600678900968, -0.5063458994431621,  0.17991774128298316, 0.7397545768129806]);
end;

procedure TVMvmlTests.TestLog2;
begin
  CheckD('Log2', Log2(RowD([0.001, 0.5, 1, 7, 100000])), [-9.965784284662087, -1, 0, 2.807354922057604, 16.609640474436812], False);
  CheckS('Log2', Log2(RowS([0.001, 0.5, 1, 7, 100000])), [-9.96578421613775, -1, 0, 2.807354922057604, 16.609640474436812], False);
end;

procedure TVMvmlTests.TestLog1p;
begin
  CheckD('Log1p', Log1p(RowD([-0.5, 1e-10, 0.001, 1, 10])), [-0.6931471805599453, 9.999999999500001e-11, 0.0009995003330835331, 0.6931471805599453, 2.3978952727983707], False);
  CheckS('Log1p', Log1p(RowS([-0.5, 1e-10, 0.001, 1, 10])), [-0.6931471805599453, 1.000000013301432e-10, 0.0009995003805335345, 0.6931471805599453, 2.3978952727983707], False);
end;

procedure TVMvmlTests.TestExpm1;
begin
  CheckD('Expm1', Expm1(RowD([-2, 1e-10, 0.001, 1, 5])), [-0.8646647167633873, 1.00000000005e-10, 0.0010005001667083417, 1.7182818284590453, 147.4131591025766], False);
  CheckS('Expm1', Expm1(RowS([-2, 1e-10, 0.001, 1, 5])), [-0.8646647167633873, 1.0000000134014319e-10, 0.0010005002142533142, 1.7182818284590453, 147.4131591025766], False);
end;

procedure TVMvmlTests.TestExp2;
begin
  CheckD('Exp2', Exp2(RowD([-3, 0, 0.5, 10])), [0.125, 1, 1.4142135623730951, 1024], False);
  CheckS('Exp2', Exp2(RowS([-3, 0, 0.5, 10])), [0.125, 1, 1.4142135623730951, 1024], False);
end;

procedure TVMvmlTests.TestExp10;
begin
  CheckD('Exp10', Exp10(RowD([-2, 0, 0.5, 3])), [0.01, 1, 3.1622776601683795, 1000], False);
  CheckS('Exp10', Exp10(RowS([-2, 0, 0.5, 3])), [0.01, 1, 3.1622776601683795, 1000], False);
end;

procedure TVMvmlTests.TestCbrt;
begin
  CheckD('Cbrt', Cbrt(RowD([-27, -0.001, 0, 2, 1000])), [-3, -0.1, 0, 1.2599210498948732, 10], False);
  CheckS('Cbrt', Cbrt(RowS([-27, -0.001, 0, 2, 1000])), [-3, -0.10000000158324836, 0, 1.2599210498948732, 10], False);
end;

procedure TVMvmlTests.TestInvSqrt;
begin
  CheckD('InvSqrt', InvSqrt(RowD([0.25, 1, 2, 100])), [2, 1, 0.7071067811865476, 0.1], False);
  CheckS('InvSqrt', InvSqrt(RowS([0.25, 1, 2, 100])), [2, 1, 0.7071067811865476, 0.1], False);
end;

procedure TVMvmlTests.TestInvCbrt;
begin
  CheckD('InvCbrt', InvCbrt(RowD([-8, 0.5, 1, 27])), [-0.5, 1.2599210498948732, 1, 0.3333333333333333], False);
  CheckS('InvCbrt', InvCbrt(RowS([-8, 0.5, 1, 27])), [-0.5, 1.2599210498948732, 1, 0.3333333333333333], False);
end;

procedure TVMvmlTests.TestPow2o3;
begin
  CheckD('Pow2o3', Pow2o3(RowD([0.5, 1, 8, 27])), [0.6299605249474366, 1, 4, 9], False);
  CheckS('Pow2o3', Pow2o3(RowS([0.5, 1, 8, 27])), [0.6299605249474366, 1, 4, 9], False);
end;

procedure TVMvmlTests.TestPow3o2;
begin
  CheckD('Pow3o2', Pow3o2(RowD([0, 0.25, 2, 9])), [0, 0.125, 2.8284271247461903, 27], False);
  CheckS('Pow3o2', Pow3o2(RowS([0, 0.25, 2, 9])), [0, 0.125, 2.8284271247461903, 27], False);
end;

procedure TVMvmlTests.TestErf;
begin
  CheckD('Erf', Erf(RowD([-3, -1, -0.1, 0, 0.5, 1.5, 2.5, 4])), [-0.9999779095030014, -0.8427007929497149, -0.1124629160182849, 0, 0.5204998778130465, 0.9661051464753108, 0.999593047982555, 0.9999999845827421], False);
  CheckS('Erf', Erf(RowS([-3, -1, -0.1, 0, 0.5, 1.5, 2.5, 4])), [-0.9999779095030014, -0.8427007929497149, -0.11246291768297051, 0, 0.5204998778130465, 0.9661051464753108, 0.999593047982555, 0.9999999845827421], False);
end;

procedure TVMvmlTests.TestErfc;
begin
  CheckD('Erfc', Erfc(RowD([-3, -1, 0, 0.5, 1.9, 2, 3, 6, 10])), [1.9999779095030015, 1.8427007929497148, 1, 0.4795001221869535, 0.0072095707647425325, 0.004677734981047266, 0.00002209049699858544, 2.1519736712498913e-17, 2.088487583762545e-45], True);
  CheckS('Erfc', Erfc(RowS([-3, -1, 0, 0.5, 1.9, 2, 3, 6, 10])), [1.9999779095030015, 1.8427007929497148, 1, 0.4795001221869535, 0.007209571492509087, 0.004677734981047266, 0.00002209049699858544, 2.1519736712498913e-17, 2.088487583762545e-45], True);
end;

procedure TVMvmlTests.TestErfInv;
begin
  CheckD('ErfInv', ErfInv(RowD([-0.99, -0.5, 1e-8, 0.3, 0.7, 0.9, 0.999999])), [-1.8213863677184494, -0.4769362762044699, 8.86226925452758e-9, 0.2724627147267543, 0.7328690779592167, 1.1630871536766743, 3.458910737275499], False);
  CheckS('ErfInv', ErfInv(RowS([-0.99, -0.5, 1e-8, 0.3, 0.7, 0.9, 0.999999])), [-1.8213866009002777, -0.4769362762044699, 8.862269200667396e-9, 0.2724627261055238, 0.7328690598827589, 1.1630870719457722, 3.45707472603595], False);
end;

procedure TVMvmlTests.TestErfcInv;
begin
  CheckD('ErfcInv', ErfcInv(RowD([1e-10, 0.01, 0.5, 1, 1.5, 1.99])), [4.572824967389486, 1.8213863677184496, 0.4769362762044699, 0, -0.4769362762044699, -1.8213863677184494], False);
  CheckS('ErfcInv', ErfcInv(RowS([1e-10, 0.01, 0.5, 1, 1.5, 1.99])), [4.57282496596228, 1.8213863731836466, 0.4769362762044699, 0, -0.4769362762044699, -1.8213866009002777], False);
end;

procedure TVMvmlTests.TestCdfNorm;
begin
  CheckD('CdfNorm', CdfNorm(RowD([-8, -3, -1, 0, 0.5, 2, 5])), [6.220960574271784e-16, 0.0013498980316300946, 0.15865525393145705, 0.5, 0.6914624612740131, 0.9772498680518208, 0.9999997133484281], True);
  CheckS('CdfNorm', CdfNorm(RowS([-8, -3, -1, 0, 0.5, 2, 5])), [6.220960574271784e-16, 0.0013498980316300946, 0.15865525393145705, 0.5, 0.6914624612740131, 0.9772498680518208, 0.9999997133484281], True);
end;

procedure TVMvmlTests.TestCdfNormInv;
begin
  CheckD('CdfNormInv', CdfNormInv(RowD([1e-9, 0.01, 0.3, 0.5, 0.9, 0.999])), [-5.9978070150076865, -2.326347874040841, -0.5244005127080408, 0, 1.2815515655446006, 3.090232306167813], False);
  CheckS('CdfNormInv', CdfNormInv(RowS([1e-9, 0.01, 0.3, 0.5, 0.9, 0.999])), [-5.9978070196016375, -2.3263478824273123, -0.5244004784222137, 0, 1.2815514296922788, 3.0902361298491052], False);
end;

procedure TVMvmlTests.TestLGamma;
begin
  CheckD('LGamma', LGamma(RowD([-2.5, -0.5, 0.1, 0.5, 1, 2, 3.7, 10, 100.5])), [-0.056243716497674054, 1.2655121234846454, 2.252712651734206, 0.5723649429247001, 0, 0, 1.428072326665388, 12.801827480081469, 361.4355404677776], False);
  CheckS('LGamma', LGamma(RowS([-2.5, -0.5, 0.1, 0.5, 1, 2, 3.7, 10, 100.5])), [-0.056243716497674054, 1.2655121234846454, 2.252712636201601, 0.5723649429247001, 0, 0, 1.428072382319606, 12.801827480081469, 361.4355404677776], False);
end;

procedure TVMvmlTests.TestTGamma;
begin
  CheckD('TGamma', TGamma(RowD([-2.5, -0.5, 0.1, 0.5, 1, 5, 3.7, 10.5, 20])), [-0.9453087204829419, -3.544907701811032, 9.51350769866873, 1.772453850905516, 1, 24, 4.170651783796604, 1133278.3889487856, 121645100408832000], True);
  CheckS('TGamma', TGamma(RowS([-2.5, -0.5, 0.1, 0.5, 1, 5, 3.7, 10.5, 20])), [-0.9453087204829419, -3.544907701811032, 9.513507550899174, 1.772453850905516, 1, 24, 4.1706520159109735, 1133278.3889487856, 121645100408832000], True);
end;

procedure TVMvmlTests.TestExpInt1;
begin
  CheckD('ExpInt1', ExpInt1(RowD([0.00001, 0.1, 0.5, 1, 1.5, 5, 20])), [10.935719800043696, 1.8229239584193906, 0.5597735947761608, 0.21938393439552029, 0.10001958240663265, 0.0011482955912753257, 9.835525290649882e-11], True);
  CheckS('ExpInt1', ExpInt1(RowS([0.00001, 0.1, 0.5, 1, 1.5, 5, 20])), [10.935719825305569, 1.8229239449362626, 0.5597735947761608, 0.21938393439552029, 0.10001958240663265, 0.0011482955912753257, 9.835525290649882e-11], True);
end;

procedure TVMvmlTests.TestFloor;
begin
  CheckD('Floor', Floor(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-3, -2, -2, -1, -1, 0, 0, 0, 1, 2, 2], False);
  CheckS('Floor', Floor(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-3, -2, -2, -1, -1, 0, 0, 0, 1, 2, 2], False);
end;

procedure TVMvmlTests.TestCeil;
begin
  CheckD('Ceil', Ceil(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -1, -1, 0, 0, 0, 1, 1, 2, 3, 3], False);
  CheckS('Ceil', Ceil(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -1, -1, 0, 0, 0, 1, 1, 2, 3, 3], False);
end;

procedure TVMvmlTests.TestTrunc;
begin
  CheckD('Trunc', Trunc(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -1, -1, 0, 0, 0, 0, 0, 1, 2, 2], False);
  CheckS('Trunc', Trunc(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -1, -1, 0, 0, 0, 0, 0, 1, 2, 2], False);
end;

procedure TVMvmlTests.TestRound;
begin
  CheckD('Round', Round(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-3, -2, -2, -1, 0, 0, 0, 1, 2, 3, 3], False);
  CheckS('Round', Round(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-3, -2, -2, -1, 0, 0, 0, 1, 2, 3, 3], False);
end;

procedure TVMvmlTests.TestNearbyInt;
begin
  CheckD('NearbyInt', NearbyInt(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -2, -2, 0, 0, 0, 0, 0, 2, 2, 3], False);
  CheckS('NearbyInt', NearbyInt(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -2, -2, 0, 0, 0, 0, 0, 2, 2, 3], False);
end;

procedure TVMvmlTests.TestRint;
begin
  CheckD('Rint', Rint(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -2, -2, 0, 0, 0, 0, 0, 2, 2, 3], False);
  CheckS('Rint', Rint(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-2, -2, -2, 0, 0, 0, 0, 0, 2, 2, 3], False);
end;

procedure TVMvmlTests.TestFrac;
begin
  CheckD('Frac', Frac(RowD([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-0.5, -0.7, -0.5, -0.5, -0.2, 0, 0.2, 0.5, 0.5, 0.5, 0.7000000000000002], False);
  CheckS('Frac', Frac(RowS([-2.5, -1.7, -1.5, -0.5, -0.2, 0, 0.2, 0.5, 1.5, 2.5, 2.7])), [-0.5, -0.7000000476837158, -0.5, -0.5, -0.20000000298023224, 0, 0.20000000298023224, 0.5, 0.5, 0.5, 0.7000000476837158], False);
end;

procedure TVMvmlTests.TestCosPi;
begin
  CheckD('CosPi', CosPi(RowD([-1.25, -0.5, 0, 0.25, 0.3, 1, 2.5])), [-0.7071067811865476, 0, 1, 0.7071067811865476, 0.5877852522924731, -1, 0], False);
  CheckS('CosPi', CosPi(RowS([-1.25, -0.5, 0, 0.25, 0.3, 1, 2.5])), [-0.7071067811865476, 0, 1, 0.7071067811865476, 0.5877852219942177, -1, 0], False);
end;

procedure TVMvmlTests.TestSinPi;
begin
  CheckD('SinPi', SinPi(RowD([-1.25, -0.5, 0, 0.25, 0.3, 1, 2.5])), [0.7071067811865476, -1, 0, 0.7071067811865476, 0.8090169943749475, 0, 1], False);
  CheckS('SinPi', SinPi(RowS([-1.25, -0.5, 0, 0.25, 0.3, 1, 2.5])), [0.7071067811865476, -1, 0, 0.7071067811865476, 0.8090170163879177, 0, 1], False);
end;

procedure TVMvmlTests.TestTanPi;
begin
  CheckD('TanPi', TanPi(RowD([-1.25, 0, 0.25, 0.3, 1, 2.2])), [-1, 0, 1, 1.3763819204711734, 0, 0.7265425280053618], False);
  CheckS('TanPi', TanPi(RowS([-1.25, 0, 0.25, 0.3, 1, 2.2])), [-1, 0, 1, 1.3763820288695117, 0, 0.7265427568837151], False);
end;

procedure TVMvmlTests.TestCosD;
begin
  CheckD('CosD', CosD(RowD([-390, -90, 0, 30, 45, 180, 720.5])), [0.8660254037844386, 0, 1, 0.8660254037844386, 0.7071067811865476, -1, 0.9999619230641713], False);
  CheckS('CosD', CosD(RowS([-390, -90, 0, 30, 45, 180, 720.5])), [0.8660254037844386, 0, 1, 0.8660254037844386, 0.7071067811865476, -1, 0.9999619230641713], False);
end;

procedure TVMvmlTests.TestSinD;
begin
  CheckD('SinD', SinD(RowD([-390, -90, 0, 30, 45, 180, 720.5])), [-0.5, -1, 0, 0.5, 0.7071067811865476, 0, 0.008726535498373935], False);
  CheckS('SinD', SinD(RowS([-390, -90, 0, 30, 45, 180, 720.5])), [-0.5, -1, 0, 0.5, 0.7071067811865476, 0, 0.008726535498373935], False);
end;

procedure TVMvmlTests.TestTanD;
begin
  CheckD('TanD', TanD(RowD([-30, 0, 45, 60, 200])), [-0.5773502691896257, 0, 1, 1.7320508075688772, 0.36397023426620234], False);
  CheckS('TanD', TanD(RowS([-30, 0, 45, 60, 200])), [-0.5773502691896257, 0, 1, 1.7320508075688772, 0.36397023426620234], False);
end;

procedure TVMvmlTests.TestArcTan2;
begin
  CheckD('ArcTan2', ArcTan2(RowD([1, 1, -1, -1, 0, 2]), RowD([1, -1, -1, 1, 1, 0.5])), [0.7853981633974483, 2.356194490192345, -2.356194490192345, -0.7853981633974483, 0, 1.3258176636680326], False);
  CheckS('ArcTan2', ArcTan2(RowS([1, 1, -1, -1, 0, 2]), RowS([1, -1, -1, 1, 1, 0.5])), [0.7853981633974483, 2.356194490192345, -2.356194490192345, -0.7853981633974483, 0, 1.3258176636680326], False);
end;

procedure TVMvmlTests.TestHypot;
begin
  CheckD('Hypot', Hypot(RowD([3, -5, 0, 0.001]), RowD([4, 12, 0, 1])), [5, 13, 0, 1.000000499999875], False);
  CheckS('Hypot', Hypot(RowS([3, -5, 0, 0.001]), RowS([4, 12, 0, 1])), [5, 13, 0, 1.0000004999999226], False);
end;

procedure TVMvmlTests.TestFMod;
begin
  CheckD('FMod', FMod(RowD([5.5, -5.5, 5.5, 7, 1]), RowD([2, 2, -2, 7, 3])), [1.5, -1.5, 1.5, 0, 1], False);
  CheckS('FMod', FMod(RowS([5.5, -5.5, 5.5, 7, 1]), RowS([2, 2, -2, 7, 3])), [1.5, -1.5, 1.5, 0, 1], False);
end;

procedure TVMvmlTests.TestRemainder;
begin
  CheckD('Remainder', Remainder(RowD([5.5, -5.5, 5, 7, 1]), RowD([2, 2, 2, 2, 3])), [-0.5, 0.5, 1, -1, 1], False);
  CheckS('Remainder', Remainder(RowS([5.5, -5.5, 5, 7, 1]), RowS([2, 2, 2, 2, 3])), [-0.5, 0.5, 1, -1, 1], False);
end;

procedure TVMvmlTests.TestFMax;
begin
  CheckD('FMax', FMax(RowD([1, -1, 3, 0.5]), RowD([2, -2, 3, -0.5])), [2, -1, 3, 0.5], False);
  CheckS('FMax', FMax(RowS([1, -1, 3, 0.5]), RowS([2, -2, 3, -0.5])), [2, -1, 3, 0.5], False);
end;

procedure TVMvmlTests.TestFMin;
begin
  CheckD('FMin', FMin(RowD([1, -1, 3, 0.5]), RowD([2, -2, 3, -0.5])), [1, -2, 3, -0.5], False);
  CheckS('FMin', FMin(RowS([1, -1, 3, 0.5]), RowS([2, -2, 3, -0.5])), [1, -2, 3, -0.5], False);
end;

procedure TVMvmlTests.TestCopySign;
begin
  CheckD('CopySign', CopySign(RowD([1.5, -1.5, -3, 2]), RowD([-2, 2, -1, 5])), [-1.5, 1.5, -3, 2], False);
  CheckS('CopySign', CopySign(RowS([1.5, -1.5, -3, 2]), RowS([-2, 2, -1, 5])), [-1.5, 1.5, -3, 2], False);
end;

procedure TVMvmlTests.TestFDim;
begin
  CheckD('FDim', FDim(RowD([5, 3, -1, 2]), RowD([3, 5, -4, 2])), [2, 0, 3, 0], False);
  CheckS('FDim', FDim(RowS([5, 3, -1, 2]), RowS([3, 5, -4, 2])), [2, 0, 3, 0], False);
end;

procedure TVMvmlTests.TestPowerElementwise;
begin
  CheckD('Power', Power(RowD([2, 9, -2, 0.5, 10, 1.7]), RowD([10, 0.5, 3, -2, 0, 2.3])), [1024, 3, -8, 4, 1, 3.388695291147646], False);
  CheckS('Power', Power(RowS([2, 9, -2, 0.5, 10, 1.7]), RowS([10, 0.5, 3, -2, 0, 2.3])), [1024, 3, -8, 4, 1, 3.388695424021555], False);
  CheckZ('Power', Power(RowZ([1, 1,  -2, 0.5,  0, 1,  0.3, -0.7]), RowZ([2, 0,  0.5, -1,  1, 1,  -1.5, 0.25])), [0, 2,  19.468425976574498, 17.242815447546572,  1.0219842503197987e-45, 0.2078795763507619,  -0.22101023176427276, 2.0016315737837385]);
  CheckC('Power', Power(RowC([1, 1,  -2, 0.5,  0, 1,  0.3, -0.7]), RowC([2, 0,  0.5, -1,  1, 1,  -1.5, 0.25])), [0, 2,  19.468425976574498, 17.242815447546572,  1.0219842503197987e-45, 0.2078795763507619,  -0.22101016752984773, 2.0016315954507946]);
end;

procedure TVMvmlTests.TestPowerScalarExponent;
var
  kc: TComplex8;
begin
  CheckD('Power', Power(RowD([0.5, 1, 4, 9, 2.2]), 2.5), [0.1767766952966369, 1, 32, 243, 7.178880135508603], False);
  CheckS('Power', Power(RowS([0.5, 1, 4, 9, 2.2]), Single(2.5)), [0.1767766952966369, 1, 32, 243, 7.1788805245036995], False);
  CheckZ('Power', Power(RowZ([1, 1,  -2, 0.5,  0, 1,  0.3, -0.7]), Cplx(0.5, 0.25)), [0.8670689929663432, 0.45068113070770477,  -0.04060556888134947, 0.6948018566736027,  0.4774610600698219, 0.4774610600698219,  0.9290893536948792, -0.7078283321725009]);
  kc.re := 0.5; kc.im := 0.25;
  CheckC('Power', Power(RowC([1, 1,  -2, 0.5,  0, 1,  0.3, -0.7]), kc), [0.8670689929663432, 0.45068113070770477,  -0.04060556888134947, 0.6948018566736027,  0.4774610600698219, 0.4774610600698219,  0.9290893509210256, -0.7078283179874485]);
  //a negative base with an integer exponent is allowed
  CheckD('Power', Power(RowD([-2, 3]), 3), [-8, 27], False);
end;

procedure TVMvmlTests.TestAbsRealAndComplex;
begin
  CheckD('Abs', Abs(RowD([-2.5, 0, 3])), [2.5, 0, 3], False);
  CheckS('Abs', Abs(RowS([-2.5, 0, 3])), [2.5, 0, 3], False);
  //the modulus of a complex object comes back as the matching real type
  CheckD('Abs', Abs(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.7071067811865476, 1.5297058540778354, 2.23606797749979, 0.7615773105863908, 1.5132745950421556], False);
  CheckS('Abs', Abs(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.7071067811865476, 1.529705856415722, 2.23606797749979, 0.7615773043252123, 1.5132745954360343], False);
end;

procedure TVMvmlTests.TestArg;
begin
  CheckD('Arg', Arg(RowZ([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.7853981633974483, 2.9441970937399127, -0.4636476090008061, -1.1659045405098132, 1.7033478590915707], False);
  CheckS('Arg', Arg(RowC([0.5, 0.5,  -1.5, 0.3,  2, -1,  0.3, -0.7,  -0.2, 1.5])), [0.7853981633974483, 2.9441970860982916, -0.4636476090008061, -1.1659045199564873, 1.7033478610436878], False);
  //the negative real axis has argument +pi
  CheckD('Arg', Arg(RowZ([-1, 0])), [Pi], False);
end;

procedure TVMvmlTests.TestConjAndMulByConj;
begin
  CheckZ('Conj', Conj(RowZ([1, 2,  -3, -4])), [1, -2,  -3, 4]);
  CheckC('Conj', Conj(RowC([1, 2,  -3, -4])), [1, -2,  -3, 4]);
  //(1+2i)*conj(3-i) = (1+2i)(3+i) = 1+7i;  (2i)*conj(2i) = 4
  CheckZ('MulByConj', MulByConj(RowZ([1, 2,  0, 2]), RowZ([3, -1,  0, 2])), [1, 7,  4, 0]);
  CheckC('MulByConj', MulByConj(RowC([1, 2,  0, 2]), RowC([3, -1,  0, 2])), [1, 7,  4, 0]);
end;

procedure TVMvmlTests.TestCIS;
begin
  CheckZ('CIS', CIS(RowD([-2, 0, 0.5, 3])), [-0.4161468365471424, -0.9092974268256817,  1, 0,  0.8775825618903728, 0.479425538604203,  -0.9899924966004454, 0.1411200080598672]);
  CheckC('CIS', CIS(RowS([-2, 0, 0.5, 3])), [-0.4161468365471424, -0.9092974268256817,  1, 0,  0.8775825618903728, 0.479425538604203,  -0.9899924966004454, 0.1411200080598672]);
end;

procedure TVMvmlTests.TestSinCos;
var
  S, C: TVMobj;
  Ss, Cs: TVMobjS;
begin
  SinCos(RowD([0, 0.5, -2]), S, C);
  CheckD('SinCos sin', S, [0, Sin(0.5), Sin(-2.0)], False);
  CheckD('SinCos cos', C, [1, Cos(0.5), Cos(-2.0)], False);
  SinCos(RowS([0, 0.5, -2]), Ss, Cs);
  CheckS('SinCos sin', Ss, [0, Sin(0.5), Sin(-2.0)], False);
  CheckS('SinCos cos', Cs, [1, Cos(0.5), Cos(-2.0)], False);
end;

procedure TVMvmlTests.TestModf;
var
  Ip, Fp: TVMobj;
  Is_, Fs: TVMobjS;
begin
  Modf(RowD([2.75, -2.75, 5, -0.25]), Ip, Fp);
  CheckD('Modf int', Ip, [2, -2, 5, 0], False);
  CheckD('Modf frac', Fp, [0.75, -0.75, 0, -0.25], False);
  Modf(RowS([2.75, -2.75, 5, -0.25]), Is_, Fs);
  CheckS('Modf int', Is_, [2, -2, 5, 0], False);
  CheckS('Modf frac', Fs, [0.75, -0.75, 0, -0.25], False);
end;

procedure TVMvmlTests.TestLinearFrac;
begin
  //(2a + 1)/(3b - 1)
  CheckD('LinearFrac', LinearFrac(RowD([1, 2, -0.5]), RowD([1, 3, 2]), 2, 1, 3, -1), [1.5, 0.625, 0], False);
  CheckS('LinearFrac', LinearFrac(RowS([1, 2, -0.5]), RowS([1, 3, 2]), 2, 1, 3, -1), [1.5, 0.625, 0], False);
end;

procedure TVMvmlTests.TestShapeKeptAndInputUntouched;
var
  A, R: TVMobj;
begin
  A := TVMobj.Create(2, 3, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]);
  R := ArcSin(A);
  AssertEquals(2, R.Rows);
  AssertEquals(3, R.Cols);
  AssertEquals(Math.ArcSin(0.6), R[1, 2], 1e-12);
  AssertEquals(0.6, A[1, 2], 1e-15);
end;

procedure TVMvmlTests.TestRoundTrips;
var
  A: TVMobj;
begin
  A := RowD([0.05, 0.3, 0.7, 0.95]);
  CheckD('ErfInv(Erf)', ErfInv(Erf(A)), [0.05, 0.3, 0.7, 0.95], False);
  CheckD('CdfNorm(CdfNormInv)', CdfNorm(CdfNormInv(A)), [0.05, 0.3, 0.7, 0.95], False);
  CheckD('Tanh(ArcTanh)', Tanh(ArcTanh(A)), [0.05, 0.3, 0.7, 0.95], False);
  CheckD('Exp(LGamma) = TGamma', Exp(LGamma(RowD([0.5, 3.7, 6]))), [Sqrt(Pi), 4.170651783796603, 120], False);
  CheckD('Cbrt^3', Power(Cbrt(RowD([-5, 0.3, 11])), 3), [-5, 0.3, 11], False);
end;

procedure TVMvmlTests.Raise_HypotDimMismatch;
begin
  Hypot(RowD([1, 2, 3]), RowD([1, 2]));
end;

procedure TVMvmlTests.TestDimensionMismatchAsserts;
begin
  AssertException(EAssertionFailed, @Raise_HypotDimMismatch);
end;

initialization
  RegisterTest(TVMvmlTests);

end.
