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

unit newVMvslTests;

{*******************************************************************************

     FPCUnit tests for newVMvsl.pas (random numbers, summary statistics,
     convolution and correlation, after MKL's VSL).

     Summary statistics: one 8 x 3 data set, with and without weights,
     against values computed by NumPy from the definitions the unit's
     header gives. _D tests TVMobj at 1e-12, _S tests TVMobjS at 2e-5.

     Random numbers: MKL's generator and the plain-Pascal one give
     different numbers, so nothing here is a fixed value. Each
     distribution's sample mean and variance over 200,000 draws is held
     to its theoretical value (the mean within 2% of a standard
     deviation, the variance within 5%: many standard errors at that
     size, so a pass is not luck, and a wrong parameter convention - a
     scale taken for a rate, say - fails by a wide margin). The seed is
     fixed, so a run is repeatable on either back end.

     Convolution and correlation: small cases by hand, and larger ones
     against the defining double sum computed here.

     RobustCovariance and Outliers exist only with MKL; without it the
     test checks that they assert.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, fpcunit, testregistry,
  OneAPI, newVMI, newVM, newVMSingle, newVMComplex, newVMComplexSingle, newVMvsl;

type

  { TVMvslTests }

  TVMvslTests = class(TTestCase)
  private
    procedure Row(const What: string; const Got: TVMobj; const Ref: array of Double; Tol: Double);
    procedure Moments(const What: string; const X: TVMobj; Mu, Variance_: Double);
    procedure Raise_VarianceOneObservation;
    procedure Raise_WeightsWrongLength;
    procedure Raise_QuantileOutOfRange;
    procedure Raise_ValidTooLarge;
    procedure Raise_RobustNoMKL;
    procedure Raise_OutliersNoMKL;
  published
    procedure TestMoments_D;
    procedure TestWeighted_D;
    procedure TestQuantiles_D;
    procedure TestCovCor_D;
    procedure TestRowVector_D;
    procedure TestMoments_S;
    procedure TestWeighted_S;
    procedure TestQuantiles_S;
    procedure TestCovCor_S;
    procedure TestRowVector_S;
    procedure TestStatisticsAsserts;
    procedure TestRandomRepeatable;
    procedure TestRandomGenerators;
    procedure TestContinuousDistributions;
    procedure TestCauchy;
    procedure TestDiscreteDistributions;
    procedure TestRanges;
    procedure TestGaussianMV;
    procedure TestConvVectors;
    procedure TestConvMatrices;
    procedure TestConvComplex;
    procedure TestConvLarge;
    procedure TestXCorr;
    procedure TestConvAsserts;
    procedure TestRobustAndOutliers;
  end;

implementation

function DataX: TVMobj;
begin
  Result := TVMobj.Create(8, 3, [1.5,10,-3, 2,8,0.5, 4,9,2, 7,3,-1, 11,4,6, 16,1,2.5, 22,2,-4, 3,6.5,1]);
end;

function DataW: TVMobj;
begin
  Result := TVMobj.Create(8, 1, [1, 2, 1, 3, 1, 0.5, 2, 1.5]);
end;

function ToS(const A: TVMobj): TVMobjS;
var i, j: Integer;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[i, j] := A[i, j];
end;

function ToD(const A: TVMobjS): TVMobj;
var i, j: Integer;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[i, j] := A[i, j];
end;

function IToD(const A: TVMobjI): TVMobj;
var i, j: Integer;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows-1 do
    for j := 0 to A.Cols-1 do Result[i, j] := A[i, j];
end;

function AsD(const A: TVMobj): TVMobj; overload;
begin
  Result := A;
end;

function AsD(const A: TVMobjS): TVMobj; overload;
begin
  Result := ToD(A);
end;

{ every element of Got against Ref, row-major; Tol is relative for values above 1 }
procedure TVMvslTests.Row(const What: string; const Got: TVMobj; const Ref: array of Double; Tol: Double);
var
  i: Integer;
  g, d: Double;
begin
  AssertEquals(What + ': number of elements', Length(Ref), Integer(Got.Rows*Got.Cols));
  for i := 0 to High(Ref) do begin
    g := Got[i div Got.Cols, i mod Got.Cols];
    d := Abs(g - Ref[i]);
    AssertTrue(Format('%s [%d]: got %.15g, expected %.15g', [What, i, g, Ref[i]]),
      (not IsNan(g)) and (d <= Tol*Max(1.0, Abs(Ref[i]))));
  end;
end;

{ the sample mean and variance of all the elements of X against theory }
procedure TVMvslTests.Moments(const What: string; const X: TVMobj; Mu, Variance_: Double);
var
  i, j, n: Integer;
  s, s2, m, v: Double;
begin
  n := X.Rows*X.Cols;
  s := 0;
  for i := 0 to X.Rows-1 do
    for j := 0 to X.Cols-1 do s := s + X[i, j];
  m := s/n;
  s2 := 0;
  for i := 0 to X.Rows-1 do
    for j := 0 to X.Cols-1 do s2 := s2 + Sqr(X[i, j] - m);
  v := s2/(n - 1);
  AssertTrue(Format('%s: mean %.6g, expected %.6g', [What, m, Mu]), Abs(m - Mu) <= 0.02*Sqrt(Variance_));
  AssertTrue(Format('%s: variance %.6g, expected %.6g', [What, v, Variance_]), Abs(v - Variance_) <= 0.05*Variance_);
end;

procedure TVMvslTests.TestMoments_D;
var
  A: TVMobj;
begin
  A := DataX;
  Row('Mean', AsD(Mean(A)), [8.3125, 5.4375, 0.5], 1e-12);
  Row('Variance', AsD(Variance(A)), [55.495535714285715, 11.53125, 10.214285714285714], 1e-12);
  Row('StdDev', AsD(StdDev(A)), [7.4495325836112505, 3.395769426801531, 3.1959796173138706], 1e-12);
  Row('Skewness', AsD(Skewness(A)), [0.6766617887691199, 0.04073845931419644, 0.15507901487993], 1e-12);
  Row('Kurtosis', AsD(Kurtosis(A)), [-1.2331813597826957, -1.8665315095732258, -1.2011987138735387], 1e-12);
  Row('CoefVariation', AsD(CoefVariation(A)), [0.896184370960752, 0.6245093198715459, 6.391959234627741], 1e-12);
  Row('Minimum', AsD(Minimum(A)), [1.5, 1.0, -4.0], 1e-12);
  Row('Maximum', AsD(Maximum(A)), [22.0, 10.0, 6.0], 1e-12);
  Row('Sum', AsD(Sum(A)), [66.5, 43.5, 4.0], 1e-12);
  Row('RawMoment 1', AsD(RawMoment(A, 1)), [8.3125, 5.4375, 0.5], 1e-12);
  Row('RawMoment 2', AsD(RawMoment(A, 2)), [117.65625, 39.65625, 9.1875], 1e-12);
  Row('RawMoment 3', AsD(RawMoment(A, 3)), [2065.046875, 326.953125, 18.59375], 1e-12);
  Row('RawMoment 4', AsD(RawMoment(A, 4)), [39649.0078125, 2849.5078125, 211.265625], 1e-12);
  Row('CentralMoment 2', AsD(CentralMoment(A, 2)), [55.495535714285715, 11.53125, 10.214285714285714], 1e-12);
  Row('CentralMoment 3', AsD(CentralMoment(A, 3)), [279.74267578125, 1.59521484375, 5.0625], 1e-12);
  Row('CentralMoment 4', AsD(CentralMoment(A, 4)), [5441.367630004883, 150.7169952392578, 187.671875], 1e-12);
end;

procedure TVMvslTests.TestWeighted_D;
var
  A, W: TVMobj;
begin
  A := DataX;
  W := DataW;
  Row('weighted Mean', AsD(Mean(A, W)), [8.166666666666666, 5.1875, -0.1875], 1e-12);
  Row('weighted Variance', AsD(Variance(A, W)), [59.596707818930035, 9.970679012345679, 8.760802469135802], 1e-12);
  Row('weighted StdDev', AsD(StdDev(A, W)), [7.7198904020024814, 3.1576382016224844, 2.959865278882774], 1e-12);
  Row('weighted Covariance', AsD(Covariance(A, W)), [59.596707818930035, -19.074074074074073, -8.160493827160494, -19.074074074074073, 9.970679012345679, 1.7453703703703705, -8.160493827160494, 1.7453703703703705, 8.760802469135802], 1e-12);
  Row('weighted Correlation', AsD(Correlation(A, W)), [1.0, -0.7824740842797048, -0.35713577922980483, -0.7824740842797048, 1.0000000000000002, 0.18674685099592508, -0.35713577922980483, 0.18674685099592508, 1.0000000000000002], 1e-12);
  //equal weights change nothing
  W := TVMobj.Create(8, 1, [2, 2, 2, 2, 2, 2, 2, 2]);
  Row('equal weights', AsD(Mean(A, W)), [8.3125, 5.4375, 0.5], 1e-12);
end;

procedure TVMvslTests.TestQuantiles_D;
var
  A, Q: TVMobj;
begin
  A := DataX;
  Q := Quantiles(A, TVMobj.Create(1, 6, [0, 0.1, 0.25, 0.5, 0.9, 1]));
  AssertEquals(6, Q.Rows);
  AssertEquals(3, Q.Cols);
  Row('Quantiles', AsD(Q), [1.5, 1.0, -4.0, 1.85, 1.7000000000000002, -3.3, 2.75, 2.75, -1.5, 5.5, 5.25, 0.75, 17.799999999999997, 9.3, 3.5499999999999994, 22.0, 10.0, 6.0], 1e-12);
  Row('Median', AsD(Median(A)), [5.5, 5.25, 0.75], 1e-12);
  Row('MedianAbsDev', AsD(MedianAbsDev(A)), [3.75, 3.0, 1.75], 1e-12);
  Row('MeanAbsDev', AsD(MeanAbsDev(A)), [6.015625, 2.9375, 2.375], 1e-12);
end;

procedure TVMvslTests.TestCovCor_D;
var
  A, C: TVMobj;
begin
  A := DataX;
  C := Covariance(A);
  AssertEquals(3, C.Rows);
  AssertEquals(3, C.Cols);
  Row('Covariance', AsD(C), [55.49553571428571, -21.441964285714285, -2.107142857142857, -21.441964285714285, 11.53125, -1.107142857142857, -2.107142857142857, -1.107142857142857, 10.214285714285714], 1e-12);
  Row('Correlation', AsD(Correlation(A)), [0.9999999999999999, -0.8476124952494429, -0.08850360382949164, -0.8476124952494429, 1.0, -0.10201439720061833, -0.08850360382949164, -0.10201439720061835, 0.9999999999999999], 1e-12);
end;

procedure TVMvslTests.TestRowVector_D;
var
  V: TVMobj;
begin
  //a row vector is one variable, as a column vector is
  V := TVMobj.Create(1, 5, [2, 4, 4, 5, 10]);
  AssertEquals(1, Mean(V).Cols);
  Row('Mean of a row', AsD(Mean(V)), [5.0], 1e-12);
  Row('Variance of a row', AsD(Variance(V)), [9.0], 1e-12);
  Row('Median of a row', AsD(Median(V)), [4.0], 1e-12);
  Row('Sum of a row', AsD(Sum(V)), [25.0], 1e-12);
  V := TVMobj.Create(5, 1, [2, 4, 4, 5, 10]);
  Row('Mean of a column', AsD(Mean(V)), [5.0], 1e-12);
  Row('Maximum of a column', AsD(Maximum(V)), [10.0], 1e-12);
end;

procedure TVMvslTests.TestMoments_S;
var
  A: TVMobjS;
begin
  A := ToS(DataX);
  Row('Mean', AsD(Mean(A)), [8.3125, 5.4375, 0.5], 2e-5);
  Row('Variance', AsD(Variance(A)), [55.495535714285715, 11.53125, 10.214285714285714], 2e-5);
  Row('StdDev', AsD(StdDev(A)), [7.4495325836112505, 3.395769426801531, 3.1959796173138706], 2e-5);
  Row('Skewness', AsD(Skewness(A)), [0.6766617887691199, 0.04073845931419644, 0.15507901487993], 2e-5);
  Row('Kurtosis', AsD(Kurtosis(A)), [-1.2331813597826957, -1.8665315095732258, -1.2011987138735387], 1e-4);
  Row('CoefVariation', AsD(CoefVariation(A)), [0.896184370960752, 0.6245093198715459, 6.391959234627741], 2e-5);
  Row('Minimum', AsD(Minimum(A)), [1.5, 1.0, -4.0], 2e-5);
  Row('Maximum', AsD(Maximum(A)), [22.0, 10.0, 6.0], 2e-5);
  Row('Sum', AsD(Sum(A)), [66.5, 43.5, 4.0], 2e-5);
  Row('RawMoment 1', AsD(RawMoment(A, 1)), [8.3125, 5.4375, 0.5], 2e-5);
  Row('RawMoment 2', AsD(RawMoment(A, 2)), [117.65625, 39.65625, 9.1875], 2e-5);
  Row('RawMoment 3', AsD(RawMoment(A, 3)), [2065.046875, 326.953125, 18.59375], 2e-5);
  Row('RawMoment 4', AsD(RawMoment(A, 4)), [39649.0078125, 2849.5078125, 211.265625], 2e-5);
  Row('CentralMoment 2', AsD(CentralMoment(A, 2)), [55.495535714285715, 11.53125, 10.214285714285714], 2e-5);
  Row('CentralMoment 3', AsD(CentralMoment(A, 3)), [279.74267578125, 1.59521484375, 5.0625], 1e-4);
  Row('CentralMoment 4', AsD(CentralMoment(A, 4)), [5441.367630004883, 150.7169952392578, 187.671875], 1e-4);
end;

procedure TVMvslTests.TestWeighted_S;
var
  A, W: TVMobjS;
begin
  A := ToS(DataX);
  W := ToS(DataW);
  Row('weighted Mean', AsD(Mean(A, W)), [8.166666666666666, 5.1875, -0.1875], 2e-5);
  Row('weighted Variance', AsD(Variance(A, W)), [59.596707818930035, 9.970679012345679, 8.760802469135802], 2e-5);
  Row('weighted StdDev', AsD(StdDev(A, W)), [7.7198904020024814, 3.1576382016224844, 2.959865278882774], 2e-5);
  Row('weighted Covariance', AsD(Covariance(A, W)), [59.596707818930035, -19.074074074074073, -8.160493827160494, -19.074074074074073, 9.970679012345679, 1.7453703703703705, -8.160493827160494, 1.7453703703703705, 8.760802469135802], 2e-5);
  Row('weighted Correlation', AsD(Correlation(A, W)), [1.0, -0.7824740842797048, -0.35713577922980483, -0.7824740842797048, 1.0000000000000002, 0.18674685099592508, -0.35713577922980483, 0.18674685099592508, 1.0000000000000002], 2e-5);
  //equal weights change nothing
  W := ToS(TVMobj.Create(8, 1, [2, 2, 2, 2, 2, 2, 2, 2]));
  Row('equal weights', AsD(Mean(A, W)), [8.3125, 5.4375, 0.5], 2e-5);
end;

procedure TVMvslTests.TestQuantiles_S;
var
  A, Q: TVMobjS;
begin
  A := ToS(DataX);
  Q := Quantiles(A, ToS(TVMobj.Create(1, 6, [0, 0.1, 0.25, 0.5, 0.9, 1])));
  AssertEquals(6, Q.Rows);
  AssertEquals(3, Q.Cols);
  Row('Quantiles', AsD(Q), [1.5, 1.0, -4.0, 1.85, 1.7000000000000002, -3.3, 2.75, 2.75, -1.5, 5.5, 5.25, 0.75, 17.799999999999997, 9.3, 3.5499999999999994, 22.0, 10.0, 6.0], 2e-5);
  Row('Median', AsD(Median(A)), [5.5, 5.25, 0.75], 2e-5);
  Row('MedianAbsDev', AsD(MedianAbsDev(A)), [3.75, 3.0, 1.75], 2e-5);
  Row('MeanAbsDev', AsD(MeanAbsDev(A)), [6.015625, 2.9375, 2.375], 2e-5);
end;

procedure TVMvslTests.TestCovCor_S;
var
  A, C: TVMobjS;
begin
  A := ToS(DataX);
  C := Covariance(A);
  AssertEquals(3, C.Rows);
  AssertEquals(3, C.Cols);
  Row('Covariance', AsD(C), [55.49553571428571, -21.441964285714285, -2.107142857142857, -21.441964285714285, 11.53125, -1.107142857142857, -2.107142857142857, -1.107142857142857, 10.214285714285714], 2e-5);
  Row('Correlation', AsD(Correlation(A)), [0.9999999999999999, -0.8476124952494429, -0.08850360382949164, -0.8476124952494429, 1.0, -0.10201439720061833, -0.08850360382949164, -0.10201439720061835, 0.9999999999999999], 2e-5);
end;

procedure TVMvslTests.TestRowVector_S;
var
  V: TVMobjS;
begin
  //a row vector is one variable, as a column vector is
  V := ToS(TVMobj.Create(1, 5, [2, 4, 4, 5, 10]));
  AssertEquals(1, Mean(V).Cols);
  Row('Mean of a row', AsD(Mean(V)), [5.0], 2e-5);
  Row('Variance of a row', AsD(Variance(V)), [9.0], 2e-5);
  Row('Median of a row', AsD(Median(V)), [4.0], 2e-5);
  Row('Sum of a row', AsD(Sum(V)), [25.0], 2e-5);
  V := ToS(TVMobj.Create(5, 1, [2, 4, 4, 5, 10]));
  Row('Mean of a column', AsD(Mean(V)), [5.0], 2e-5);
  Row('Maximum of a column', AsD(Maximum(V)), [10.0], 2e-5);
end;

procedure TVMvslTests.Raise_VarianceOneObservation;
begin
  Variance(TVMobj.Create(1, 1, [3]));
end;

procedure TVMvslTests.Raise_WeightsWrongLength;
begin
  Mean(DataX, TVMobj.Create(5, 1, [1, 1, 1, 1, 1]));
end;

procedure TVMvslTests.Raise_QuantileOutOfRange;
begin
  Quantiles(DataX, TVMobj.Create(1, 1, [1.5]));
end;

procedure TVMvslTests.TestStatisticsAsserts;
begin
  AssertException(EAssertionFailed, @Raise_VarianceOneObservation);
  AssertException(EAssertionFailed, @Raise_WeightsWrongLength);
  AssertException(EAssertionFailed, @Raise_QuantileOutOfRange);
end;

procedure TVMvslTests.TestRandomRepeatable;
var
  R1, R2: TVMRandom;
  A, B, C: TVMobj;
  i: Integer;
  Same: Boolean;
begin
  R1 := TVMRandom.Create(12345);
  R2 := TVMRandom.Create(12345);
  try
    A := R1.Gaussian(10, 10);
    B := R2.Gaussian(10, 10);
    for i := 0 to 99 do AssertEquals('same seed, same numbers', A[i div 10, i mod 10], B[i div 10, i mod 10], 0);
    //the stream moves on: a second draw is not the first again
    C := R1.Gaussian(10, 10);
    Same := True;
    for i := 0 to 99 do if C[i div 10, i mod 10] <> A[i div 10, i mod 10] then Same := False;
    AssertFalse('second draw differs from the first', Same);
    //Reseed starts it again
    R1.Reseed(12345);
    C := R1.Gaussian(10, 10);
    for i := 0 to 99 do AssertEquals('Reseed repeats the stream', A[i div 10, i mod 10], C[i div 10, i mod 10], 0);
    //another seed, other numbers
    R2.Reseed(54321);
    B := R2.Gaussian(10, 10);
    Same := True;
    for i := 0 to 99 do if B[i div 10, i mod 10] <> A[i div 10, i mod 10] then Same := False;
    AssertFalse('another seed gives other numbers', Same);
    AssertEquals(12345, Integer(R1.Seed));
  finally
    R1.Free;
    R2.Free;
  end;
end;

procedure TVMvslTests.TestRandomGenerators;
var
  G: TVMGenerator;
  R: TVMRandom;
  First: array[TVMGenerator] of Double;
  G2: TVMGenerator;
begin
  for G := Low(TVMGenerator) to High(TVMGenerator) do begin
    R := TVMRandom.Create(2026, G);
    try
      AssertTrue(R.Generator = G);
      First[G] := R.Uniform(1, 1)[0, 0];
      R.Reseed(2026);
      Moments('Uniform, generator ' + IntToStr(Ord(G)), R.Uniform(400, 500), 0.5, 1/12);
    finally
      R.Free;
    end;
  end;
  //no two generators start the same
  for G := Low(TVMGenerator) to High(TVMGenerator) do
    for G2 := Low(TVMGenerator) to High(TVMGenerator) do
      if G < G2 then AssertTrue('generators differ', First[G] <> First[G2]);
end;

procedure TVMvslTests.TestContinuousDistributions;
var
  R: TVMRandom;
begin
  R := TVMRandom.Create(20261222);
  try
  Moments('Uniform(2, 5)', R.Uniform(400, 500, 2, 5), 3.5, 0.75);
  Moments('UniformS(2, 5)', ToD(R.UniformS(400, 500, 2, 5)), 3.5, 0.75);
  Moments('Gaussian(1, 2)', R.Gaussian(400, 500, 1, 2), 1.0, 4.0);
  Moments('GaussianS(1, 2)', ToD(R.GaussianS(400, 500, 1, 2)), 1.0, 4.0);
  Moments('Exponential(3)', R.Exponential(400, 500, 3), 3.0, 9.0);
  Moments('ExponentialS(3)', ToD(R.ExponentialS(400, 500, 3)), 3.0, 9.0);
  Moments('Laplace(1, 2)', R.Laplace(400, 500, 1, 2), 1.0, 8.0);
  Moments('LaplaceS(1, 2)', ToD(R.LaplaceS(400, 500, 1, 2)), 1.0, 8.0);
  Moments('Weibull(2, 3)', R.Weibull(400, 500, 2, 3), 2.658680776358274, 1.9314165294229655);
  Moments('WeibullS(2, 3)', ToD(R.WeibullS(400, 500, 2, 3)), 2.658680776358274, 1.9314165294229655);
  Moments('Rayleigh(2)', R.Rayleigh(400, 500, 2), 2.5066282746310002, 1.7168146928204138);
  Moments('RayleighS(2)', ToD(R.RayleighS(400, 500, 2)), 2.5066282746310002, 1.7168146928204138);
  Moments('Lognormal(0.5, 0.4)', R.Lognormal(400, 500, 0.5, 0.4), 1.7860384307500734, 0.5534881011446781);
  Moments('LognormalS(0.5, 0.4)', ToD(R.LognormalS(400, 500, 0.5, 0.4)), 1.7860384307500734, 0.5534881011446781);
  Moments('Gumbel(1, 2)', R.Gumbel(400, 500, 1, 2), 2.1544313298030655, 6.579736267392906);
  Moments('GumbelS(1, 2)', ToD(R.GumbelS(400, 500, 1, 2)), 2.1544313298030655, 6.579736267392906);
  Moments('Gamma(2.5, 2)', R.Gamma(400, 500, 2.5, 2), 5.0, 10.0);
  Moments('GammaS(2.5, 2)', ToD(R.GammaS(400, 500, 2.5, 2)), 5.0, 10.0);
  Moments('Gamma(0.5, 1)', R.Gamma(400, 500, 0.5, 1), 0.5, 0.5);
  Moments('GammaS(0.5, 1)', ToD(R.GammaS(400, 500, 0.5, 1)), 0.5, 0.5);
  Moments('Beta(2, 3)', R.Beta(400, 500, 2, 3), 0.4, 0.04);
  Moments('BetaS(2, 3)', ToD(R.BetaS(400, 500, 2, 3)), 0.4, 0.04);
  Moments('ChiSquare(4)', R.ChiSquare(400, 500, 4), 4.0, 8.0);
  Moments('ChiSquareS(4)', ToD(R.ChiSquareS(400, 500, 4)), 4.0, 8.0);
  finally
    R.Free;
  end;
end;

procedure TVMvslTests.TestCauchy;
var
  R: TVMRandom;
  Q: TVMobj;
begin
  //no mean or variance to test: the median is Location and the quartiles Location -+ Scale
  R := TVMRandom.Create(99);
  try
    Q := Quantiles(R.Cauchy(60000, 1, 1, 2), TVMobj.Create(1, 3, [0.25, 0.5, 0.75]));
    AssertEquals(-1.0, Q[0, 0], 0.06);
    AssertEquals(1.0, Q[1, 0], 0.06);
    AssertEquals(3.0, Q[2, 0], 0.06);
    Q := Quantiles(ToD(R.CauchyS(60000, 1, 1, 2)), TVMobj.Create(1, 3, [0.25, 0.5, 0.75]));
    AssertEquals(-1.0, Q[0, 0], 0.06);
    AssertEquals(1.0, Q[1, 0], 0.06);
    AssertEquals(3.0, Q[2, 0], 0.06);
  finally
    R.Free;
  end;
end;

procedure TVMvslTests.TestDiscreteDistributions;
var
  R: TVMRandom;
begin
  R := TVMRandom.Create(31415926);
  try
  Moments('UniformInt(3, 8)', IToD(R.UniformInt(400, 500, 3, 8)), 5.5, 2.9166666666666665);
  Moments('Bernoulli(0.3)', IToD(R.Bernoulli(400, 500, 0.3)), 0.3, 0.21);
  Moments('Geometric(0.25)', IToD(R.Geometric(400, 500, 0.25)), 3.0, 12.0);
  Moments('Binomial(10, 0.3)', IToD(R.Binomial(400, 500, 10, 0.3)), 3.0, 2.1);
  Moments('Binomial(1000, 0.4)', IToD(R.Binomial(400, 500, 1000, 0.4)), 400.0, 240.0);
  Moments('Poisson(4)', IToD(R.Poisson(400, 500, 4)), 4.0, 4.0);
  Moments('Poisson(250)', IToD(R.Poisson(400, 500, 250)), 250.0, 250.0);
  Moments('NegBinomial(3.5, 0.4)', IToD(R.NegBinomial(400, 500, 3.5, 0.4)), 5.25, 13.125);
  Moments('Hypergeometric(50, 20, 10)', IToD(R.Hypergeometric(400, 500, 50, 20, 10)), 4.0, 1.9591836734693877);
  finally
    R.Free;
  end;
end;

procedure TVMvslTests.TestRanges;
var
  R: TVMRandom;
  U: TVMobj;
  K: TVMobjI;
  i, j, lo, hi: Integer;
  Seen: array[3..8] of Boolean;
begin
  R := TVMRandom.Create(7);
  try
    U := R.Uniform(200, 300, 2, 5);
    AssertEquals(200, U.Rows);
    AssertEquals(300, U.Cols);
    for i := 0 to 199 do
      for j := 0 to 299 do AssertTrue('Uniform in [Lo, Hi)', (U[i, j] >= 2) and (U[i, j] < 5));
    //both ends of an integer range are reached, and nothing outside it
    K := R.UniformInt(100, 100, 3, 8);
    lo := K[0, 0]; hi := lo;
    for i := 3 to 8 do Seen[i] := False;
    for i := 0 to 99 do
      for j := 0 to 99 do begin
        lo := Min(lo, K[i, j]); hi := Max(hi, K[i, j]);
        if (K[i, j] >= 3) and (K[i, j] <= 8) then Seen[K[i, j]] := True;
      end;
    AssertEquals(3, lo);
    AssertEquals(8, hi);
    for i := 3 to 8 do AssertTrue('every value occurs', Seen[i]);
    //the counting distributions stay within their support
    K := R.Binomial(100, 100, 10, 0.3);
    for i := 0 to 99 do
      for j := 0 to 99 do AssertTrue('Binomial in 0 .. Trials', (K[i, j] >= 0) and (K[i, j] <= 10));
    K := R.Hypergeometric(100, 100, 50, 20, 10);
    for i := 0 to 99 do
      for j := 0 to 99 do AssertTrue('Hypergeometric in 0 .. Draws', (K[i, j] >= 0) and (K[i, j] <= 10));
    K := R.Bernoulli(50, 50, 1.0);
    for i := 0 to 49 do
      for j := 0 to 49 do AssertEquals('Bernoulli(1) is always 1', 1, K[i, j]);
    U := R.Beta(100, 100, 0.5, 0.5);
    for i := 0 to 99 do
      for j := 0 to 99 do AssertTrue('Beta in (0, 1)', (U[i, j] > 0) and (U[i, j] < 1));
  finally
    R.Free;
  end;
end;

procedure TVMvslTests.TestGaussianMV;
var
  R: TVMRandom;
  Mu, Sg, X, M, C: TVMobj;
  XS: TVMobjS;
  i, j: Integer;
begin
  Mu := TVMobj.Create(1, 3, [1, -2, 0.5]);
  Sg := TVMobj.Create(3, 3, [4, 1.2, -0.6,   1.2, 1, 0.3,   -0.6, 0.3, 2.25]);
  R := TVMRandom.Create(4242);
  try
    X := R.GaussianMV(60000, Mu, Sg);
    AssertEquals(60000, X.Rows);
    AssertEquals(3, X.Cols);
    M := Mean(X);
    C := Covariance(X);
    for j := 0 to 2 do AssertEquals('mean', Mu[0, j], M[0, j], 0.04);
    for i := 0 to 2 do
      for j := 0 to 2 do AssertEquals('covariance', Sg[i, j], C[i, j], 0.08);
    XS := R.GaussianMVS(60000, ToS(Mu), ToS(Sg));
    M := Mean(ToD(XS));
    C := Covariance(ToD(XS));
    for j := 0 to 2 do AssertEquals('mean, single', Mu[0, j], M[0, j], 0.04);
    for i := 0 to 2 do
      for j := 0 to 2 do AssertEquals('covariance, single', Sg[i, j], C[i, j], 0.08);
  finally
    R.Free;
  end;
end;

procedure TVMvslTests.TestConvVectors;
var
  A, B, C: TVMobj;
  CS: TVMobjS;
begin
  A := TVMobj.Create(1, 4, [1, 2, 3, 4]);
  B := TVMobj.Create(1, 3, [1, 10, 100]);
  C := Conv(A, B);
  AssertEquals(1, C.Rows);
  Row('full', C, [1.0, 12.0, 123.0, 234.0, 340.0, 400.0], 1e-12);
  Row('same', Conv(A, B, cmSame), [12.0, 123.0, 234.0, 340.0], 1e-12);
  Row('valid', Conv(A, B, cmValid), [123.0, 234.0], 1e-12);
  //commutes
  Row('B * A', Conv(B, A), [1.0, 12.0, 123.0, 234.0, 340.0, 400.0], 1e-12);
  //an even-length B: 'same' starts at B's length div 2
  Row('same, even B', Conv(A, TVMobj.Create(1, 2, [1, 10]), cmSame), [12.0, 23.0, 34.0, 40.0], 1e-12);
  //the result lies as A does, whichever way B lies
  C := Conv(TVMobj.Create(4, 1, [1, 2, 3, 4]), B);
  AssertEquals(6, C.Rows);
  AssertEquals(1, C.Cols);
  Row('column A, row B', C, [1.0, 12.0, 123.0, 234.0, 340.0, 400.0], 1e-12);
  C := Conv(A, TVMobj.Create(3, 1, [1, 10, 100]));
  AssertEquals(1, C.Rows);
  AssertEquals(6, C.Cols);
  //a single element scales
  Row('scalar B', Conv(A, TVMobj.Create(1, 1, [3])), [3.0, 6.0, 9.0, 12.0], 1e-12);
  CS := Conv(ToS(A), ToS(B));
  Row('single', ToD(CS), [1.0, 12.0, 123.0, 234.0, 340.0, 400.0], 1e-6);
  Row('single, same', ToD(Conv(ToS(A), ToS(B), cmSame)), [12.0, 123.0, 234.0, 340.0], 1e-6);
end;

procedure TVMvslTests.TestConvMatrices;
var
  A, B, F, S, V, Ref: TVMobj;
  i, j, k, l: Integer;
begin
  A := TVMobj.Create(3, 4, [1, 2, 3, 4,  5, 6, 7, 8,  9, 10, 11, 12]);
  B := TVMobj.Create(2, 3, [1, 0, -1,  2, 0.5, 3]);
  Ref := TVMobj.Create(4, 6);
  for i := 0 to 2 do
    for j := 0 to 3 do
      for k := 0 to 1 do
        for l := 0 to 2 do Ref[i + k, j + l] := Ref[i + k, j + l] + A[i, j]*B[k, l];
  F := Conv(A, B);
  AssertEquals(4, F.Rows);
  AssertEquals(6, F.Cols);
  for i := 0 to 3 do
    for j := 0 to 5 do AssertEquals('full', Ref[i, j], F[i, j], 1e-12);
  S := Conv(A, B, cmSame);
  AssertEquals(3, S.Rows);
  AssertEquals(4, S.Cols);
  for i := 0 to 2 do
    for j := 0 to 3 do AssertEquals('same', Ref[i + 1, j + 1], S[i, j], 1e-12);
  V := Conv(A, B, cmValid);
  AssertEquals(2, V.Rows);
  AssertEquals(2, V.Cols);
  for i := 0 to 1 do
    for j := 0 to 1 do AssertEquals('valid', Ref[i + 1, j + 2], V[i, j], 1e-12);
  F := ToD(Conv(ToS(A), ToS(B)));
  for i := 0 to 3 do
    for j := 0 to 5 do AssertEquals('single', Ref[i, j], F[i, j], 1e-5);
end;

procedure TVMvslTests.TestConvComplex;
var
  A, B, C: TVMobjZ;
  AC, BC, CC: TVMobjC;
  i, j, k, l: Integer;
  Ref: array[0..2, 0..3] of TComplex16;
  z: TComplex8;
begin
  //(1+i, 2) * (i, 1-i) = (-1+i, 2+2i, 2-2i)
  A := TVMobjZ.Create(1, 2);
  A[0, 0] := Cplx(1, 1); A[0, 1] := Cplx(2, 0);
  B := TVMobjZ.Create(1, 2);
  B[0, 0] := Cplx(0, 1); B[0, 1] := Cplx(1, -1);
  C := Conv(A, B);
  AssertEquals(3, C.Cols);
  AssertEquals(-1.0, C[0, 0].re, 1e-12); AssertEquals(1.0, C[0, 0].im, 1e-12);
  AssertEquals(2.0, C[0, 1].re, 1e-12);  AssertEquals(2.0, C[0, 1].im, 1e-12);
  AssertEquals(2.0, C[0, 2].re, 1e-12);  AssertEquals(-2.0, C[0, 2].im, 1e-12);
  AC := TVMobjC.Create(1, 2); BC := TVMobjC.Create(1, 2);
  z.re := 1; z.im := 1; AC[0, 0] := z;  z.re := 2; z.im := 0; AC[0, 1] := z;
  z.re := 0; z.im := 1; BC[0, 0] := z;  z.re := 1; z.im := -1; BC[0, 1] := z;
  CC := Conv(AC, BC);
  AssertEquals(-1.0, CC[0, 0].re, 1e-6); AssertEquals(1.0, CC[0, 0].im, 1e-6);
  AssertEquals(2.0, CC[0, 2].re, 1e-6);  AssertEquals(-2.0, CC[0, 2].im, 1e-6);
  //2-D against the double sum
  A := TVMobjZ.Create(2, 3);
  B := TVMobjZ.Create(2, 2);
  for i := 0 to 1 do
    for j := 0 to 2 do A[i, j] := Cplx(i + 2*j + 1, j - i*0.5);
  for i := 0 to 1 do
    for j := 0 to 1 do B[i, j] := Cplx(1 - j, 2*i + j);
  for i := 0 to 2 do
    for j := 0 to 3 do Ref[i, j] := Cplx(0, 0);
  for i := 0 to 1 do
    for j := 0 to 2 do
      for k := 0 to 1 do
        for l := 0 to 1 do begin
          Ref[i + k, j + l].re := Ref[i + k, j + l].re + A[i, j].re*B[k, l].re - A[i, j].im*B[k, l].im;
          Ref[i + k, j + l].im := Ref[i + k, j + l].im + A[i, j].re*B[k, l].im + A[i, j].im*B[k, l].re;
        end;
  C := Conv(A, B);
  AssertEquals(3, C.Rows);
  AssertEquals(4, C.Cols);
  for i := 0 to 2 do
    for j := 0 to 3 do begin
      AssertEquals('2-D complex, re', Ref[i, j].re, C[i, j].re, 1e-12);
      AssertEquals('2-D complex, im', Ref[i, j].im, C[i, j].im, 1e-12);
    end;
end;

procedure TVMvslTests.TestConvLarge;
var
  R: TVMRandom;
  A, B, C, X: TVMobj;
  Ref: array of Double;
  i, j: Integer;
  d: Double;
begin
  //long enough that MKL takes its Fourier route
  R := TVMRandom.Create(1);
  try
    A := R.Gaussian(1, 3000);
    B := R.Gaussian(1, 400);
  finally
    R.Free;
  end;
  SetLength(Ref, 3399);
  for i := 0 to 2999 do
    for j := 0 to 399 do Ref[i + j] := Ref[i + j] + A[0, i]*B[0, j];
  C := Conv(A, B);
  AssertEquals(3399, C.Cols);
  d := 0;
  for i := 0 to 3398 do d := Max(d, Abs(C[0, i] - Ref[i]));
  AssertTrue('long convolution: largest error ' + FloatToStr(d), d < 1e-9);
  C := Conv(A, B, cmSame);
  AssertEquals(3000, C.Cols);
  d := 0;
  for i := 0 to 2999 do d := Max(d, Abs(C[0, i] - Ref[i + 200]));
  AssertTrue('long convolution, same: largest error ' + FloatToStr(d), d < 1e-9);
  //the lag-0 autocorrelation is the sum of squares
  X := XCorr(A, A);
  AssertEquals(5999, X.Cols);
  d := 0;
  for i := 0 to 2999 do d := d + Sqr(A[0, i]);
  AssertEquals('autocorrelation at lag 0', d, X[0, 2999], 1e-8);
  AssertEquals('autocorrelation is even', X[0, 2999 - 17], X[0, 2999 + 17], 1e-8);
end;

procedure TVMvslTests.TestXCorr;
var
  X: TVMobj;
  A, B, Z: TVMobjZ;
  AC, BC, ZC: TVMobjC;
  z8: TComplex8;
  i, j: Integer;
  Ref: array[0..5] of TComplex16;
begin
  //lags -2 .. 3: r[lag] = sum A[n+lag] B[n]
  X := XCorr(TVMobj.Create(1, 4, [1, 2, 3, 4]), TVMobj.Create(1, 3, [1, 10, 100]));
  Row('XCorr', X, [100.0, 210.0, 321.0, 432.0, 43.0, 4.0], 1e-12);
  X := XCorr(TVMobj.Create(4, 1, [1, 2, 3, 4]), TVMobj.Create(1, 3, [1, 10, 100]));
  AssertEquals(6, X.Rows);
  Row('XCorr, single', ToD(XCorr(ToS(TVMobj.Create(1, 4, [1, 2, 3, 4])), ToS(TVMobj.Create(1, 3, [1, 10, 100])))),
    [100.0, 210.0, 321.0, 432.0, 43.0, 4.0], 1e-6);
  //complex: the second argument is conjugated. (1+i, 2) against (i): (1+i)(-i) = 1-i, 2(-i) = -2i
  A := TVMobjZ.Create(1, 2);
  A[0, 0] := Cplx(1, 1); A[0, 1] := Cplx(2, 0);
  B := TVMobjZ.Create(1, 1);
  B[0, 0] := Cplx(0, 1);
  Z := XCorr(A, B);
  AssertEquals(2, Z.Cols);
  AssertEquals(1.0, Z[0, 0].re, 1e-12);  AssertEquals(-1.0, Z[0, 0].im, 1e-12);
  AssertEquals(0.0, Z[0, 1].re, 1e-12);  AssertEquals(-2.0, Z[0, 1].im, 1e-12);
  //a longer one against the defining sum
  A := TVMobjZ.Create(1, 4);
  B := TVMobjZ.Create(1, 3);
  for i := 0 to 3 do A[0, i] := Cplx(i + 1, 0.5*i - 1);
  for i := 0 to 2 do B[0, i] := Cplx(2 - i, i*i + 0.25);
  for i := 0 to 5 do Ref[i] := Cplx(0, 0);
  for i := 0 to 3 do
    for j := 0 to 2 do begin
      Ref[i - j + 2].re := Ref[i - j + 2].re + A[0, i].re*B[0, j].re + A[0, i].im*B[0, j].im;
      Ref[i - j + 2].im := Ref[i - j + 2].im + A[0, i].im*B[0, j].re - A[0, i].re*B[0, j].im;
    end;
  Z := XCorr(A, B);
  for i := 0 to 5 do begin
    AssertEquals('complex XCorr, re', Ref[i].re, Z[0, i].re, 1e-12);
    AssertEquals('complex XCorr, im', Ref[i].im, Z[0, i].im, 1e-12);
  end;
  AC := TVMobjC.Create(1, 4);
  BC := TVMobjC.Create(1, 3);
  for i := 0 to 3 do begin z8.re := A[0, i].re; z8.im := A[0, i].im; AC[0, i] := z8; end;
  for i := 0 to 2 do begin z8.re := B[0, i].re; z8.im := B[0, i].im; BC[0, i] := z8; end;
  ZC := XCorr(AC, BC);
  for i := 0 to 5 do begin
    AssertEquals('complex single XCorr, re', Ref[i].re, ZC[0, i].re, 1e-5);
    AssertEquals('complex single XCorr, im', Ref[i].im, ZC[0, i].im, 1e-5);
  end;
end;

procedure TVMvslTests.Raise_ValidTooLarge;
begin
  Conv(TVMobj.Create(1, 2, [1, 2]), TVMobj.Create(1, 3, [1, 2, 3]), cmValid);
end;

procedure TVMvslTests.TestConvAsserts;
begin
  AssertException(EAssertionFailed, @Raise_ValidTooLarge);
end;

procedure TVMvslTests.Raise_RobustNoMKL;
var
  M, C: TVMobj;
begin
  RobustCovariance(DataX, M, C);
end;

procedure TVMvslTests.Raise_OutliersNoMKL;
begin
  Outliers(DataX);
end;

procedure TVMvslTests.TestRobustAndOutliers;
var
  R: TVMRandom;
  X, RM, RC, C: TVMobj;
  Flag: TVMobjI;
  i, j, Planted, Others: Integer;
begin
  if not VSLInUse then begin
    AssertException(EAssertionFailed, @Raise_RobustNoMKL);
    AssertException(EAssertionFailed, @Raise_OutliersNoMKL);
    Exit;
  end;
  //300 standard normal observations of 3 variables, the first 12 moved far away
  R := TVMRandom.Create(555);
  try
    X := R.Gaussian(300, 3);
  finally
    R.Free;
  end;
  for i := 0 to 11 do
    for j := 0 to 2 do X[i, j] := X[i, j] + 15;
  Flag := Outliers(X);
  AssertEquals(300, Flag.Rows);
  AssertEquals(1, Flag.Cols);
  Planted := 0; Others := 0;
  for i := 0 to 299 do
    if Flag[i, 0] <> 0 then
      if i < 12 then Inc(Planted) else Inc(Others);
  AssertEquals('every planted outlier is flagged', 12, Planted);
  AssertTrue('hardly any of the rest are: ' + IntToStr(Others), Others <= 3);
  //the ordinary covariance is ruined by them; the robust one is not
  C := Covariance(X);
  AssertTrue('ordinary variance inflated', C[0, 0] > 5);
  AssertEquals('status', 0, RobustCovariance(X, RM, RC));
  AssertEquals(3, RC.Rows);
  for j := 0 to 2 do begin
    AssertEquals('robust mean near 0', 0.0, RM[0, j], 0.3);
    AssertEquals('robust variance near 1', 1.0, RC[j, j], 0.3);
  end;
end;

initialization
  RegisterTest(TVMvslTests);

end.
