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

unit newVMvsl;

{*******************************************************************************

     Statistical routines for the newVM types, after the three parts of
     MKL's Vector Statistics library (VSL): random numbers, summary
     statistics, and convolution and correlation.

     RANDOM NUMBERS - TVMRandom

       A TVMRandom is one random stream: Create(Seed, Generator), then ask
       it for matrices of draws, and Free it. Two streams with the same
       seed and generator give the same numbers. Continuous distributions
       return a TVMobj, or a TVMobjS from the method with the S suffix
       (Gaussian, GaussianS); discrete ones return a TVMobjI.

         Uniform Gaussian Exponential Laplace Weibull Cauchy Rayleigh
         Lognormal Gumbel Gamma Beta ChiSquare GaussianMV
         UniformInt Bernoulli Geometric Binomial Poisson NegBinomial
         Hypergeometric

       The parameters are the usual textbook ones, given on each method;
       where MKL's differ (its Rayleigh scale is Sigma*Sqrt(2), its Gumbel
       is the smallest-value form, its integer range excludes the top end)
       the method converts. The TVMobj types' own fillRandom is separate
       and unchanged.

     SUMMARY STATISTICS

       The columns of A are variables and its rows observations; a row
       vector counts as one variable. Results are (1, p) rows, p the number
       of variables.

         Mean Variance StdDev Skewness Kurtosis CoefVariation Minimum
         Maximum Sum RawMoment CentralMoment Median Quantiles MedianAbsDev
         MeanAbsDev Covariance Correlation   (TVMobj and TVMobjS)
         RobustCovariance Outliers            (TVMobj; MKL only)

       Mean, Variance, StdDev, Covariance and Correlation also take a
       vector of weights, one for each observation.

       The definitions are MKL's, found by experiment (2026-12-22) and
       reproduced by the plain-Pascal bodies:
         Variance, Covariance   divisor n-1; with weights, W - sum(w^2)/W
                                where W = sum(w)
         third, fourth central moments   divisor n (or W)
         Skewness               third central moment over Variance^1.5
         Kurtosis               fourth central moment over Variance^2,
                                less 3 (excess kurtosis: 0 for a normal)
         Quantiles              linear interpolation between order
                                statistics at (n-1)p: R's type 7, the
                                default in R and NumPy
         Sum with weights       sum(w x)
       newVMstats.pas has SampleMean, SampleQuantile and friends for one
       vector with NaN dropped; these do whole matrices and do not drop
       NaN.

     CONVOLUTION AND CORRELATION (all four types)

       Conv(A, B, Mode)   of two vectors, or of two matrices (2-D).
                          cmFull: everything; cmSame: the middle, the
                          size of A; cmValid: only where B lies wholly
                          inside A.
       XCorr(A, B)        cross-correlation of two vectors, na+nb-1
                          lags from -(nb-1) to na-1:
                          r[lag] = sum over n of A[n+lag] * conj(B[n]).

     Two bodies, chosen at compile time:

       USE_VSL (MKL found, and PUREPASCAL not set): MKL's generators,
       summary-statistics tasks and convolution tasks. The bindings are
       declared here, not in OneAPI.pas, as in newVMvml.pas, apart from
       the five OneAPI.pas already had. Every MKL call runs with the
       floating-point exceptions masked and the caller's mask put back
       after (see TVMRandom.Guard).

       Otherwise plain Pascal. The generator is xoshiro256**, whatever
       Generator was asked for, so the numbers differ from MKL's for the
       same seed - only the distributions agree. The samplers are exact,
       not approximations: polar method for the normal, Marsaglia and
       Tsang for the gamma, splitting on a beta variate for a large
       binomial and on a gamma variate for a large Poisson. Convolution is
       the direct double loop. RobustCovariance and Outliers assert.

*******************************************************************************}

{$mode delphi}{$H+}
{$Align 8}
{$POINTERMATH ON}

{$I newVMConfig.inc}
{$IFDEF HAVE_MKL}
  {$IFNDEF PUREPASCAL}
    {$DEFINE USE_VSL}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, OneAPI, newVMI, newVM, newVMSingle, newVMComplex,
  newVMComplexSingle, newVMlapack;

type
  { MKL's basic generators. Without MKL all of them are xoshiro256**. }
  TVMGenerator = (rgMT19937,      //Mersenne Twister: the usual choice
                  rgSFMT19937,    //SIMD-oriented Mersenne Twister
                  rgMCG59,        //59-bit multiplicative congruential
                  rgMRG32K3A,     //L'Ecuyer's combined multiple recursive
                  rgPhilox,       //Philox4x32-10, counter-based
                  rgARS5,         //AES-based, counter-based (needs AES-NI)
                  rgMCG31,        //31-bit multiplicative congruential
                  rgR250);        //generalised feedback shift register

  TVMConvMode = (cmFull, cmSame, cmValid);

  { TVMRandom }
  TVMRandom = class
  private
    FSeed: Cardinal;
    FGenerator: TVMGenerator;
    {$IFDEF USE_VSL}
    FStream: Pointer;
    FOldMask: TFPUExceptionMask;
    procedure Guard;
    procedure Unguard;
    {$ELSE}
    FState: array[0..3] of QWord;
    FHaveSpare: Boolean;
    FSpare: Double;
    function Next64: QWord;
    function NextU: Double;          //[0, 1)
    function NextUO: Double;         //(0, 1)
    function NextZ: Double;          //standard normal
    function NextLaplace: Double;
    function NextGamma(Shape: Double): Double;
    function NextBeta(A, B: Double): Double;
    function NextGeometric(P: Double): Integer;
    function NextBinomial(N: Integer; P: Double): Integer;
    function NextPoisson(Lambda: Double): Integer;
    function NextHypergeometric(Population, Marked, Draws: Integer): Integer;
    {$ENDIF}
    procedure Start;
    procedure Stop;
  public
    constructor Create(Seed: Cardinal = 777; Generator: TVMGenerator = rgMT19937);
    destructor Destroy; override;
    procedure Reseed(Seed: Cardinal);   //start the stream again from Seed
    property Seed: Cardinal read FSeed;
    property Generator: TVMGenerator read FGenerator;

    function Uniform(Rows, Cols: Integer; Lo: Double = 0; Hi: Double = 1): TVMobj;   //uniform on [Lo, Hi)
    function UniformS(Rows, Cols: Integer; Lo: Double = 0; Hi: Double = 1): TVMobjS;
    function Gaussian(Rows, Cols: Integer; Mean: Double = 0; Sigma: Double = 1): TVMobj;   //normal, mean Mean and standard deviation Sigma
    function GaussianS(Rows, Cols: Integer; Mean: Double = 0; Sigma: Double = 1): TVMobjS;
    function Exponential(Rows, Cols: Integer; Scale: Double = 1): TVMobj;   //exponential, mean Scale
    function ExponentialS(Rows, Cols: Integer; Scale: Double = 1): TVMobjS;
    function Laplace(Rows, Cols: Integer; Location: Double = 0; Scale: Double = 1): TVMobj;   //Laplace (double exponential), variance 2 Scale^2
    function LaplaceS(Rows, Cols: Integer; Location: Double = 0; Scale: Double = 1): TVMobjS;
    function Weibull(Rows, Cols: Integer; Shape: Double; Scale: Double = 1): TVMobj;   //Weibull
    function WeibullS(Rows, Cols: Integer; Shape: Double; Scale: Double = 1): TVMobjS;
    function Cauchy(Rows, Cols: Integer; Location: Double = 0; Scale: Double = 1): TVMobj;   //Cauchy: no mean or variance; Location is the median, Scale the half-width at half-height
    function CauchyS(Rows, Cols: Integer; Location: Double = 0; Scale: Double = 1): TVMobjS;
    function Rayleigh(Rows, Cols: Integer; Sigma: Double = 1): TVMobj;   //Rayleigh: the length of a 2-vector of independent N(0, Sigma^2) components
    function RayleighS(Rows, Cols: Integer; Sigma: Double = 1): TVMobjS;
    function Lognormal(Rows, Cols: Integer; Mu: Double = 0; Sigma: Double = 1): TVMobj;   //log-normal: Exp of a normal with mean Mu and standard deviation Sigma
    function LognormalS(Rows, Cols: Integer; Mu: Double = 0; Sigma: Double = 1): TVMobjS;
    function Gumbel(Rows, Cols: Integer; Location: Double = 0; Scale: Double = 1): TVMobj;   //Gumbel, the largest-value form: mean Location + 0.5772 Scale
    function GumbelS(Rows, Cols: Integer; Location: Double = 0; Scale: Double = 1): TVMobjS;
    function Gamma(Rows, Cols: Integer; Shape: Double; Scale: Double = 1): TVMobj;   //gamma, mean Shape*Scale
    function GammaS(Rows, Cols: Integer; Shape: Double; Scale: Double = 1): TVMobjS;
    function Beta(Rows, Cols: Integer; A, B: Double): TVMobj;   //beta on (0, 1), mean A/(A+B)
    function BetaS(Rows, Cols: Integer; A, B: Double): TVMobjS;
    function ChiSquare(Rows, Cols: Integer; DF: Integer): TVMobj;   //chi-squared with DF degrees of freedom
    function ChiSquareS(Rows, Cols: Integer; DF: Integer): TVMobjS;
    function UniformInt(Rows, Cols: Integer; Lo, Hi: Integer): TVMobjI;   //integers Lo .. Hi, both ends included, equally likely
    function Bernoulli(Rows, Cols: Integer; P: Double): TVMobjI;   //1 with probability P, else 0
    function Geometric(Rows, Cols: Integer; P: Double): TVMobjI;   //failures before the first success: 0, 1, 2, ...; mean (1-P)/P
    function Binomial(Rows, Cols: Integer; Trials: Integer; P: Double): TVMobjI;   //successes in Trials trials
    function Poisson(Rows, Cols: Integer; Lambda: Double): TVMobjI;   //Poisson, mean Lambda
    function NegBinomial(Rows, Cols: Integer; A, P: Double): TVMobjI;   //failures before the A-th success (A need not be whole); mean A(1-P)/P
    function Hypergeometric(Rows, Cols: Integer; Population, Marked, Draws: Integer): TVMobjI;   //marked items among Draws taken without replacement from Population, of which Marked are marked
    function GaussianMV(N: Integer; const Mean, Cov: TVMobj): TVMobj;   //N draws (rows) from a multivariate normal; Mean has p elements, Cov is p x p
    function GaussianMVS(N: Integer; const Mean, Cov: TVMobjS): TVMobjS;
  end;

{ --- summary statistics --- }

function Mean(const A: TVMobj): TVMobj; overload;   //column means
function Variance(const A: TVMobj): TVMobj; overload;   //variances, divisor n-1
function Skewness(const A: TVMobj): TVMobj; overload;   //skewness: third central moment (divisor n) over Variance^1.5
function Kurtosis(const A: TVMobj): TVMobj; overload;   //excess kurtosis: fourth central moment (divisor n) over Variance^2, less 3
function CoefVariation(const A: TVMobj): TVMobj; overload;   //standard deviation over mean
function Minimum(const A: TVMobj): TVMobj; overload;   //smallest value
function Maximum(const A: TVMobj): TVMobj; overload;   //largest value
function Sum(const A: TVMobj): TVMobj; overload;   //sums
function Mean(const A, W: TVMobj): TVMobj; overload;   //weighted: W has one non-negative weight for each observation
function Variance(const A, W: TVMobj): TVMobj; overload;   //weighted: W has one non-negative weight for each observation
function StdDev(const A: TVMobj): TVMobj; overload;
function StdDev(const A, W: TVMobj): TVMobj; overload;
function RawMoment(const A: TVMobj; K: Integer): TVMobj; overload;   //mean of x^K, K = 1 .. 4
function CentralMoment(const A: TVMobj; K: Integer): TVMobj; overload;   //K = 2: the variance (divisor n-1); K = 3, 4: divisor n
function Quantiles(const A, Probs: TVMobj): TVMobj; overload;   //row k holds the Probs[k] quantile of each column
function Median(const A: TVMobj): TVMobj; overload;
function MedianAbsDev(const A: TVMobj): TVMobj; overload;   //median of |x - median|
function MeanAbsDev(const A: TVMobj): TVMobj; overload;   //mean of |x - mean|
function Covariance(const A: TVMobj): TVMobj; overload;   //p x p, divisor n-1
function Covariance(const A, W: TVMobj): TVMobj; overload;
function Correlation(const A: TVMobj): TVMobj; overload;   //p x p, unit diagonal
function Correlation(const A, W: TVMobj): TVMobj; overload;
function Mean(const A: TVMobjS): TVMobjS; overload;
function Variance(const A: TVMobjS): TVMobjS; overload;
function Skewness(const A: TVMobjS): TVMobjS; overload;
function Kurtosis(const A: TVMobjS): TVMobjS; overload;
function CoefVariation(const A: TVMobjS): TVMobjS; overload;
function Minimum(const A: TVMobjS): TVMobjS; overload;
function Maximum(const A: TVMobjS): TVMobjS; overload;
function Sum(const A: TVMobjS): TVMobjS; overload;
function Mean(const A, W: TVMobjS): TVMobjS; overload;
function Variance(const A, W: TVMobjS): TVMobjS; overload;
function StdDev(const A: TVMobjS): TVMobjS; overload;
function StdDev(const A, W: TVMobjS): TVMobjS; overload;
function RawMoment(const A: TVMobjS; K: Integer): TVMobjS; overload;
function CentralMoment(const A: TVMobjS; K: Integer): TVMobjS; overload;
function Quantiles(const A, Probs: TVMobjS): TVMobjS; overload;
function Median(const A: TVMobjS): TVMobjS; overload;
function MedianAbsDev(const A: TVMobjS): TVMobjS; overload;
function MeanAbsDev(const A: TVMobjS): TVMobjS; overload;
function Covariance(const A: TVMobjS): TVMobjS; overload;
function Covariance(const A, W: TVMobjS): TVMobjS; overload;
function Correlation(const A: TVMobjS): TVMobjS; overload;
function Correlation(const A, W: TVMobjS): TVMobjS; overload;

{ A robust location and covariance (Maronna's translated-biweight
  S-estimator), which a few wild observations cannot drag away.
  Breakdown is the fraction of bad observations to withstand (at most
  0.5); RejectionProb the chance, in clean normal data, that an
  observation is given no weight at all. Returns MKL's status, 0 for
  success. MKL only. }
function RobustCovariance(const A: TVMobj; out RMean, RCov: TVMobj;
  Breakdown: Double = 0.5; RejectionProb: Double = 0.001): Integer;

{ Multivariate outliers by the BACON algorithm: (n, 1), 1 for each
  observation flagged and 0 for the rest. Alpha is the chance of flagging
  anything at all in clean normal data; MKL is given Alpha/n, the level
  for one observation, as the algorithm's authors recommend. MKL only. }
function Outliers(const A: TVMobj; Alpha: Double = 0.05): TVMobjI;

{ --- convolution and correlation --- }

function Conv(const A, B: TVMobj; Mode: TVMConvMode = cmFull): TVMobj; overload;
function XCorr(const A, B: TVMobj): TVMobj; overload;
function Conv(const A, B: TVMobjS; Mode: TVMConvMode = cmFull): TVMobjS; overload;
function XCorr(const A, B: TVMobjS): TVMobjS; overload;
function Conv(const A, B: TVMobjZ; Mode: TVMConvMode = cmFull): TVMobjZ; overload;
function XCorr(const A, B: TVMobjZ): TVMobjZ; overload;
function Conv(const A, B: TVMobjC; Mode: TVMConvMode = cmFull): TVMobjC; overload;
function XCorr(const A, B: TVMobjC): TVMobjC; overload;

{ True when this unit was compiled against MKL's VSL }
function VSLInUse: Boolean;

implementation

const
  VSL_RNG_METHOD_GAUSSIAN_ICDF  = 2;
  VSL_MATRIX_STORAGE_FULL       = 0;
  VSL_SS_MATRIX_STORAGE_COLS    = $00020000;   //observations in rows, variables in columns, row-major
  VSL_SS_MATRIX_STORAGE_FULL    = 0;
  VSL_SS_METHOD_FAST            = $00000001;
  VSL_SS_METHOD_TBS             = $00000008;
  VSL_SS_METHOD_BACON           = $00000020;
  VSL_SS_METHOD_BACON_MEDIAN_INIT = 2;
  VSL_SS_ED_KURTOSIS            = 14;
  VSL_SS_ED_SKEWNESS            = 15;
  VSL_SS_ED_MIN                 = 16;
  VSL_SS_ED_MAX                 = 17;
  VSL_SS_ED_VARIATION           = 18;
  VSL_SS_ED_SUM                 = 67;
  VSL_SS_ED_MDAD                = 76;
  VSL_SS_ED_MNAD                = 77;
  VSL_SS_MEAN                   = QWord($0000000000000001);
  VSL_SS_COV                    = QWord($0000000000001000);
  VSL_SS_COR                    = QWord($0000000000002000);
  VSL_SS_QUANTS                 = QWord($0000000000010000);
  VSL_SS_ROBUST_COV             = QWord($0000000000040000);
  VSL_SS_OUTLIERS               = QWord($0000000000080000);
  VSL_SS_MDAD                   = QWord($0000000200000000);
  VSL_SS_MNAD                   = QWord($0000000400000000);
  VSL_CONV_MODE_AUTO            = 0;
  { VSL_BRNG_xxx: the generator's number shifted left 20 }
  BRNG: array[TVMGenerator] of Integer = (8 shl 20, 13 shl 20, 4 shl 20, 3 shl 20, 16 shl 20, 15 shl 20, 1 shl 20, 2 shl 20);

type
  TSS = record
    Mean, R2, R3, R4, C2, C3, C4, Kurt, Skew, Vari, Mn, Mx, Sm: TVMobj;
  end;
  TSSS = record
    Mean, R2, R3, R4, C2, C3, C4, Kurt, Skew, Vari, Mn, Mx, Sm: TVMobjS;
  end;

{$IFDEF USE_VSL}
  {$IFDEF WINDOWS}
var
  vdRngUniform: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, b: Double): Integer; cdecl;
  vdRngExponential: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl;
  vdRngLaplace: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl;
  vdRngWeibull: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; alpha, a, beta: Double): Integer; cdecl;
  vdRngCauchy: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl;
  vdRngRayleigh: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl;
  vdRngLognormal: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, sigma, b, beta: Double): Integer; cdecl;
  vdRngGumbel: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl;
  vdRngGamma: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; alpha, a, beta: Double): Integer; cdecl;
  vdRngBeta: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; p, q, a, beta: Double): Integer; cdecl;
  vdRngChiSquare: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; v: Integer): Integer; cdecl;
  vdRngGaussianMV: function(method: Integer; stream: Pointer; n: Integer; r: PDouble; dimen, mstorage: Integer; a, t: PDouble): Integer; cdecl;
  vsRngUniform: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, b: Single): Integer; cdecl;
  vsRngExponential: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl;
  vsRngLaplace: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl;
  vsRngWeibull: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; alpha, a, beta: Single): Integer; cdecl;
  vsRngCauchy: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl;
  vsRngRayleigh: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl;
  vsRngLognormal: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, sigma, b, beta: Single): Integer; cdecl;
  vsRngGumbel: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl;
  vsRngGamma: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; alpha, a, beta: Single): Integer; cdecl;
  vsRngBeta: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; p, q, a, beta: Single): Integer; cdecl;
  vsRngChiSquare: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; v: Integer): Integer; cdecl;
  vsRngGaussianMV: function(method: Integer; stream: Pointer; n: Integer; r: PSingle; dimen, mstorage: Integer; a, t: PSingle): Integer; cdecl;
  viRngBernoulli: function(method: Integer; stream: Pointer; n: Integer; r: PInteger; p: Double): Integer; cdecl;
  viRngGeometric: function(method: Integer; stream: Pointer; n: Integer; r: PInteger; p: Double): Integer; cdecl;
  viRngBinomial: function(method: Integer; stream: Pointer; n: Integer; r: PInteger; ntrial: Integer; p: Double): Integer; cdecl;
  viRngHypergeometric: function(method: Integer; stream: Pointer; n: Integer; r: PInteger; l, s, m: Integer): Integer; cdecl;
  viRngPoisson: function(method: Integer; stream: Pointer; n: Integer; r: PInteger; lambda: Double): Integer; cdecl;
  viRngNegbinomial: function(method: Integer; stream: Pointer; n: Integer; r: PInteger; a, p: Double): Integer; cdecl;
  vsldSSNewTask: function(task: PPointer; p, n, storage: PInteger; x, w: PDouble; indices: PInteger): Integer; cdecl;
  vsldSSEditTask: function(task: Pointer; parameter: Integer; a: PDouble): Integer; cdecl;
  vsldSSEditMoments: function(task: Pointer; mean, r2, r3, r4, c2, c3, c4: PDouble): Integer; cdecl;
  vsldSSEditCovCor: function(task: Pointer; mean, cov: PDouble; covstorage: PInteger; cor: PDouble; corstorage: PInteger): Integer; cdecl;
  vsldSSEditQuantiles: function(task: Pointer; nq: PInteger; qorder, quants, orderstats: PDouble; osstorage: PInteger): Integer; cdecl;
  vsldSSCompute: function(task: Pointer; estimates: QWord; method: Integer): Integer; cdecl;
  vslsSSNewTask: function(task: PPointer; p, n, storage: PInteger; x, w: PSingle; indices: PInteger): Integer; cdecl;
  vslsSSEditTask: function(task: Pointer; parameter: Integer; a: PSingle): Integer; cdecl;
  vslsSSEditMoments: function(task: Pointer; mean, r2, r3, r4, c2, c3, c4: PSingle): Integer; cdecl;
  vslsSSEditCovCor: function(task: Pointer; mean, cov: PSingle; covstorage: PInteger; cor: PSingle; corstorage: PInteger): Integer; cdecl;
  vslsSSEditQuantiles: function(task: Pointer; nq: PInteger; qorder, quants, orderstats: PSingle; osstorage: PInteger): Integer; cdecl;
  vslsSSCompute: function(task: Pointer; estimates: QWord; method: Integer): Integer; cdecl;
  vsldSSEditOutliersDetection: function(task: Pointer; nparams: PInteger; params, w: PDouble): Integer; cdecl;
  vsldSSEditRobustCovariance: function(task: Pointer; rcovstorage, nparams: PInteger; params, rmean, rcov: PDouble): Integer; cdecl;
  vslSSDeleteTask: function(task: PPointer): Integer; cdecl;
  vsldConvNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vsldConvExec1D: function(task: Pointer; x: PDouble; xstride: Integer; y: PDouble; ystride: Integer; z: PDouble; zstride: Integer): Integer; cdecl;
  vsldCorrNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vsldCorrExec1D: function(task: Pointer; x: PDouble; xstride: Integer; y: PDouble; ystride: Integer; z: PDouble; zstride: Integer): Integer; cdecl;
  vsldConvNewTask: function(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl;
  vsldConvExec: function(task: Pointer; x: PDouble; xstride: PInteger; y: PDouble; ystride: PInteger; z: PDouble; zstride: PInteger): Integer; cdecl;
  vslsConvNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vslsConvExec1D: function(task: Pointer; x: PSingle; xstride: Integer; y: PSingle; ystride: Integer; z: PSingle; zstride: Integer): Integer; cdecl;
  vslsCorrNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vslsCorrExec1D: function(task: Pointer; x: PSingle; xstride: Integer; y: PSingle; ystride: Integer; z: PSingle; zstride: Integer): Integer; cdecl;
  vslsConvNewTask: function(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl;
  vslsConvExec: function(task: Pointer; x: PSingle; xstride: PInteger; y: PSingle; ystride: PInteger; z: PSingle; zstride: PInteger): Integer; cdecl;
  vslzConvNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vslzConvExec1D: function(task: Pointer; x: PComplex16; xstride: Integer; y: PComplex16; ystride: Integer; z: PComplex16; zstride: Integer): Integer; cdecl;
  vslzCorrNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vslzCorrExec1D: function(task: Pointer; x: PComplex16; xstride: Integer; y: PComplex16; ystride: Integer; z: PComplex16; zstride: Integer): Integer; cdecl;
  vslzConvNewTask: function(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl;
  vslzConvExec: function(task: Pointer; x: PComplex16; xstride: PInteger; y: PComplex16; ystride: PInteger; z: PComplex16; zstride: PInteger): Integer; cdecl;
  vslcConvNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vslcConvExec1D: function(task: Pointer; x: PComplex8; xstride: Integer; y: PComplex8; ystride: Integer; z: PComplex8; zstride: Integer): Integer; cdecl;
  vslcCorrNewTask1D: function(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl;
  vslcCorrExec1D: function(task: Pointer; x: PComplex8; xstride: Integer; y: PComplex8; ystride: Integer; z: PComplex8; zstride: Integer): Integer; cdecl;
  vslcConvNewTask: function(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl;
  vslcConvExec: function(task: Pointer; x: PComplex8; xstride: PInteger; y: PComplex8; ystride: PInteger; z: PComplex8; zstride: PInteger): Integer; cdecl;
  vslConvDeleteTask: function(task: PPointer): Integer; cdecl;
  vslCorrDeleteTask: function(task: PPointer): Integer; cdecl;

procedure LoadVSLFunctions;
begin
  @vdRngUniform := MKLProc('vdRngUniform');
  @vdRngExponential := MKLProc('vdRngExponential');
  @vdRngLaplace := MKLProc('vdRngLaplace');
  @vdRngWeibull := MKLProc('vdRngWeibull');
  @vdRngCauchy := MKLProc('vdRngCauchy');
  @vdRngRayleigh := MKLProc('vdRngRayleigh');
  @vdRngLognormal := MKLProc('vdRngLognormal');
  @vdRngGumbel := MKLProc('vdRngGumbel');
  @vdRngGamma := MKLProc('vdRngGamma');
  @vdRngBeta := MKLProc('vdRngBeta');
  @vdRngChiSquare := MKLProc('vdRngChiSquare');
  @vdRngGaussianMV := MKLProc('vdRngGaussianMV');
  @vsRngUniform := MKLProc('vsRngUniform');
  @vsRngExponential := MKLProc('vsRngExponential');
  @vsRngLaplace := MKLProc('vsRngLaplace');
  @vsRngWeibull := MKLProc('vsRngWeibull');
  @vsRngCauchy := MKLProc('vsRngCauchy');
  @vsRngRayleigh := MKLProc('vsRngRayleigh');
  @vsRngLognormal := MKLProc('vsRngLognormal');
  @vsRngGumbel := MKLProc('vsRngGumbel');
  @vsRngGamma := MKLProc('vsRngGamma');
  @vsRngBeta := MKLProc('vsRngBeta');
  @vsRngChiSquare := MKLProc('vsRngChiSquare');
  @vsRngGaussianMV := MKLProc('vsRngGaussianMV');
  @viRngBernoulli := MKLProc('viRngBernoulli');
  @viRngGeometric := MKLProc('viRngGeometric');
  @viRngBinomial := MKLProc('viRngBinomial');
  @viRngHypergeometric := MKLProc('viRngHypergeometric');
  @viRngPoisson := MKLProc('viRngPoisson');
  @viRngNegbinomial := MKLProc('viRngNegbinomial');
  @vsldSSNewTask := MKLProc('vsldSSNewTask');
  @vsldSSEditTask := MKLProc('vsldSSEditTask');
  @vsldSSEditMoments := MKLProc('vsldSSEditMoments');
  @vsldSSEditCovCor := MKLProc('vsldSSEditCovCor');
  @vsldSSEditQuantiles := MKLProc('vsldSSEditQuantiles');
  @vsldSSCompute := MKLProc('vsldSSCompute');
  @vslsSSNewTask := MKLProc('vslsSSNewTask');
  @vslsSSEditTask := MKLProc('vslsSSEditTask');
  @vslsSSEditMoments := MKLProc('vslsSSEditMoments');
  @vslsSSEditCovCor := MKLProc('vslsSSEditCovCor');
  @vslsSSEditQuantiles := MKLProc('vslsSSEditQuantiles');
  @vslsSSCompute := MKLProc('vslsSSCompute');
  @vsldSSEditOutliersDetection := MKLProc('vsldSSEditOutliersDetection');
  @vsldSSEditRobustCovariance := MKLProc('vsldSSEditRobustCovariance');
  @vslSSDeleteTask := MKLProc('vslSSDeleteTask');
  @vsldConvNewTask1D := MKLProc('vsldConvNewTask1D');
  @vsldConvExec1D := MKLProc('vsldConvExec1D');
  @vsldCorrNewTask1D := MKLProc('vsldCorrNewTask1D');
  @vsldCorrExec1D := MKLProc('vsldCorrExec1D');
  @vsldConvNewTask := MKLProc('vsldConvNewTask');
  @vsldConvExec := MKLProc('vsldConvExec');
  @vslsConvNewTask1D := MKLProc('vslsConvNewTask1D');
  @vslsConvExec1D := MKLProc('vslsConvExec1D');
  @vslsCorrNewTask1D := MKLProc('vslsCorrNewTask1D');
  @vslsCorrExec1D := MKLProc('vslsCorrExec1D');
  @vslsConvNewTask := MKLProc('vslsConvNewTask');
  @vslsConvExec := MKLProc('vslsConvExec');
  @vslzConvNewTask1D := MKLProc('vslzConvNewTask1D');
  @vslzConvExec1D := MKLProc('vslzConvExec1D');
  @vslzCorrNewTask1D := MKLProc('vslzCorrNewTask1D');
  @vslzCorrExec1D := MKLProc('vslzCorrExec1D');
  @vslzConvNewTask := MKLProc('vslzConvNewTask');
  @vslzConvExec := MKLProc('vslzConvExec');
  @vslcConvNewTask1D := MKLProc('vslcConvNewTask1D');
  @vslcConvExec1D := MKLProc('vslcConvExec1D');
  @vslcCorrNewTask1D := MKLProc('vslcCorrNewTask1D');
  @vslcCorrExec1D := MKLProc('vslcCorrExec1D');
  @vslcConvNewTask := MKLProc('vslcConvNewTask');
  @vslcConvExec := MKLProc('vslcConvExec');
  @vslConvDeleteTask := MKLProc('vslConvDeleteTask');
  @vslCorrDeleteTask := MKLProc('vslCorrDeleteTask');
end;
  {$ELSE}
function vdRngUniform(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, b: Double): Integer; cdecl; external;
function vdRngExponential(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl; external;
function vdRngLaplace(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl; external;
function vdRngWeibull(method: Integer; stream: Pointer; n: Integer; r: PDouble; alpha, a, beta: Double): Integer; cdecl; external;
function vdRngCauchy(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl; external;
function vdRngRayleigh(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl; external;
function vdRngLognormal(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, sigma, b, beta: Double): Integer; cdecl; external;
function vdRngGumbel(method: Integer; stream: Pointer; n: Integer; r: PDouble; a, beta: Double): Integer; cdecl; external;
function vdRngGamma(method: Integer; stream: Pointer; n: Integer; r: PDouble; alpha, a, beta: Double): Integer; cdecl; external;
function vdRngBeta(method: Integer; stream: Pointer; n: Integer; r: PDouble; p, q, a, beta: Double): Integer; cdecl; external;
function vdRngChiSquare(method: Integer; stream: Pointer; n: Integer; r: PDouble; v: Integer): Integer; cdecl; external;
function vdRngGaussianMV(method: Integer; stream: Pointer; n: Integer; r: PDouble; dimen, mstorage: Integer; a, t: PDouble): Integer; cdecl; external;
function vsRngUniform(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, b: Single): Integer; cdecl; external;
function vsRngExponential(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl; external;
function vsRngLaplace(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl; external;
function vsRngWeibull(method: Integer; stream: Pointer; n: Integer; r: PSingle; alpha, a, beta: Single): Integer; cdecl; external;
function vsRngCauchy(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl; external;
function vsRngRayleigh(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl; external;
function vsRngLognormal(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, sigma, b, beta: Single): Integer; cdecl; external;
function vsRngGumbel(method: Integer; stream: Pointer; n: Integer; r: PSingle; a, beta: Single): Integer; cdecl; external;
function vsRngGamma(method: Integer; stream: Pointer; n: Integer; r: PSingle; alpha, a, beta: Single): Integer; cdecl; external;
function vsRngBeta(method: Integer; stream: Pointer; n: Integer; r: PSingle; p, q, a, beta: Single): Integer; cdecl; external;
function vsRngChiSquare(method: Integer; stream: Pointer; n: Integer; r: PSingle; v: Integer): Integer; cdecl; external;
function vsRngGaussianMV(method: Integer; stream: Pointer; n: Integer; r: PSingle; dimen, mstorage: Integer; a, t: PSingle): Integer; cdecl; external;
function viRngBernoulli(method: Integer; stream: Pointer; n: Integer; r: PInteger; p: Double): Integer; cdecl; external;
function viRngGeometric(method: Integer; stream: Pointer; n: Integer; r: PInteger; p: Double): Integer; cdecl; external;
function viRngBinomial(method: Integer; stream: Pointer; n: Integer; r: PInteger; ntrial: Integer; p: Double): Integer; cdecl; external;
function viRngHypergeometric(method: Integer; stream: Pointer; n: Integer; r: PInteger; l, s, m: Integer): Integer; cdecl; external;
function viRngPoisson(method: Integer; stream: Pointer; n: Integer; r: PInteger; lambda: Double): Integer; cdecl; external;
function viRngNegbinomial(method: Integer; stream: Pointer; n: Integer; r: PInteger; a, p: Double): Integer; cdecl; external;
function vsldSSNewTask(task: PPointer; p, n, storage: PInteger; x, w: PDouble; indices: PInteger): Integer; cdecl; external;
function vsldSSEditTask(task: Pointer; parameter: Integer; a: PDouble): Integer; cdecl; external;
function vsldSSEditMoments(task: Pointer; mean, r2, r3, r4, c2, c3, c4: PDouble): Integer; cdecl; external;
function vsldSSEditCovCor(task: Pointer; mean, cov: PDouble; covstorage: PInteger; cor: PDouble; corstorage: PInteger): Integer; cdecl; external;
function vsldSSEditQuantiles(task: Pointer; nq: PInteger; qorder, quants, orderstats: PDouble; osstorage: PInteger): Integer; cdecl; external;
function vsldSSCompute(task: Pointer; estimates: QWord; method: Integer): Integer; cdecl; external;
function vslsSSNewTask(task: PPointer; p, n, storage: PInteger; x, w: PSingle; indices: PInteger): Integer; cdecl; external;
function vslsSSEditTask(task: Pointer; parameter: Integer; a: PSingle): Integer; cdecl; external;
function vslsSSEditMoments(task: Pointer; mean, r2, r3, r4, c2, c3, c4: PSingle): Integer; cdecl; external;
function vslsSSEditCovCor(task: Pointer; mean, cov: PSingle; covstorage: PInteger; cor: PSingle; corstorage: PInteger): Integer; cdecl; external;
function vslsSSEditQuantiles(task: Pointer; nq: PInteger; qorder, quants, orderstats: PSingle; osstorage: PInteger): Integer; cdecl; external;
function vslsSSCompute(task: Pointer; estimates: QWord; method: Integer): Integer; cdecl; external;
function vsldSSEditOutliersDetection(task: Pointer; nparams: PInteger; params, w: PDouble): Integer; cdecl; external;
function vsldSSEditRobustCovariance(task: Pointer; rcovstorage, nparams: PInteger; params, rmean, rcov: PDouble): Integer; cdecl; external;
function vslSSDeleteTask(task: PPointer): Integer; cdecl; external;
function vsldConvNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vsldConvExec1D(task: Pointer; x: PDouble; xstride: Integer; y: PDouble; ystride: Integer; z: PDouble; zstride: Integer): Integer; cdecl; external;
function vsldCorrNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vsldCorrExec1D(task: Pointer; x: PDouble; xstride: Integer; y: PDouble; ystride: Integer; z: PDouble; zstride: Integer): Integer; cdecl; external;
function vsldConvNewTask(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl; external;
function vsldConvExec(task: Pointer; x: PDouble; xstride: PInteger; y: PDouble; ystride: PInteger; z: PDouble; zstride: PInteger): Integer; cdecl; external;
function vslsConvNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vslsConvExec1D(task: Pointer; x: PSingle; xstride: Integer; y: PSingle; ystride: Integer; z: PSingle; zstride: Integer): Integer; cdecl; external;
function vslsCorrNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vslsCorrExec1D(task: Pointer; x: PSingle; xstride: Integer; y: PSingle; ystride: Integer; z: PSingle; zstride: Integer): Integer; cdecl; external;
function vslsConvNewTask(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl; external;
function vslsConvExec(task: Pointer; x: PSingle; xstride: PInteger; y: PSingle; ystride: PInteger; z: PSingle; zstride: PInteger): Integer; cdecl; external;
function vslzConvNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vslzConvExec1D(task: Pointer; x: PComplex16; xstride: Integer; y: PComplex16; ystride: Integer; z: PComplex16; zstride: Integer): Integer; cdecl; external;
function vslzCorrNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vslzCorrExec1D(task: Pointer; x: PComplex16; xstride: Integer; y: PComplex16; ystride: Integer; z: PComplex16; zstride: Integer): Integer; cdecl; external;
function vslzConvNewTask(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl; external;
function vslzConvExec(task: Pointer; x: PComplex16; xstride: PInteger; y: PComplex16; ystride: PInteger; z: PComplex16; zstride: PInteger): Integer; cdecl; external;
function vslcConvNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vslcConvExec1D(task: Pointer; x: PComplex8; xstride: Integer; y: PComplex8; ystride: Integer; z: PComplex8; zstride: Integer): Integer; cdecl; external;
function vslcCorrNewTask1D(task: PPointer; mode, xshape, yshape, zshape: Integer): Integer; cdecl; external;
function vslcCorrExec1D(task: Pointer; x: PComplex8; xstride: Integer; y: PComplex8; ystride: Integer; z: PComplex8; zstride: Integer): Integer; cdecl; external;
function vslcConvNewTask(task: PPointer; mode, dims: Integer; xshape, yshape, zshape: PInteger): Integer; cdecl; external;
function vslcConvExec(task: Pointer; x: PComplex8; xstride: PInteger; y: PComplex8; ystride: PInteger; z: PComplex8; zstride: PInteger): Integer; cdecl; external;
function vslConvDeleteTask(task: PPointer): Integer; cdecl; external;
function vslCorrDeleteTask(task: PPointer): Integer; cdecl; external;
  {$ENDIF}

{ As TVMRandom.Guard and Unguard, for the task-based routines }
procedure FPUGuard(out Old: TFPUExceptionMask);
begin
  Old := GetExceptionMask;
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
end;

procedure FPUUnguard(const Old: TFPUExceptionMask);
begin
  ClearExceptions(False);
  SetExceptionMask(Old);
end;

{ MKL's errors are negative, its warnings positive }
procedure Chk(St: Integer; const What: string);
begin
  assert(St >= 0, What + 'MKL status ' + IntToStr(St));
end;
{$ELSE}

function DblOf(const A: TVMobjS): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows*A.Cols - 1 do Result.DataPtr[i] := A.DataPtr[i];
end;

function SngOf(const A: TVMobj): TVMobjS;
var
  i: Integer;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows*A.Cols - 1 do Result.DataPtr[i] := A.DataPtr[i];
end;

procedure SortDoubles(var V: array of Double; L, R: Integer);
var
  i, j: Integer;
  p, t: Double;
begin
  while L < R do begin
    i := L; j := R;
    p := V[(L + R) div 2];
    repeat
      while V[i] < p do Inc(i);
      while V[j] > p do Dec(j);
      if i <= j then begin
        t := V[i]; V[i] := V[j]; V[j] := t;
        Inc(i); Dec(j);
      end;
    until i > j;
    //recurse into the smaller part, loop on the larger: the stack stays shallow
    if j - L < R - i then begin
      SortDoubles(V, L, j);
      L := i;
    end
    else begin
      SortDoubles(V, i, R);
      R := j;
    end;
  end;
end;

function SortedMedian(const V: array of Double; N: Integer): Double;
begin
  if Odd(N) then Result := V[N div 2] else Result := 0.5*(V[N div 2 - 1] + V[N div 2]);
end;
{$ENDIF}

function VSLInUse: Boolean;
begin
  Result := {$IFDEF USE_VSL}True{$ELSE}False{$ENDIF};
end;

{ ---------------------------------------------------------------- TVMRandom }

constructor TVMRandom.Create(Seed: Cardinal; Generator: TVMGenerator);
begin
  inherited Create;
  FSeed := Seed;
  FGenerator := Generator;
  Start;
end;

destructor TVMRandom.Destroy;
begin
  Stop;
  inherited Destroy;
end;

procedure TVMRandom.Reseed(Seed: Cardinal);
begin
  Stop;
  FSeed := Seed;
  Start;
end;

{$IFDEF USE_VSL}
procedure TVMRandom.Start;
begin
  FStream := nil;
  Chk(vslNewStream(@FStream, BRNG[FGenerator], FSeed), 'TVMRandom.Create : ');
end;

procedure TVMRandom.Stop;
begin
  if FStream <> nil then vslDeleteStream(@FStream);
  FStream := nil;
end;

{ MKL's samplers run with every floating-point exception masked, and the
  caller's mask is put back afterwards: two of them (binomial and Poisson
  with a large mean, seen 2026-12-22) otherwise stop with "Invalid
  floating point operation" under the mask FPC sets by default. }
procedure TVMRandom.Guard;
begin
  FOldMask := GetExceptionMask;
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
end;

procedure TVMRandom.Unguard;
begin
  ClearExceptions(False);
  SetExceptionMask(FOldMask);
end;
{$ELSE}
{$PUSH}{$Q-}{$R-}
procedure TVMRandom.Start;
var
  z, x: QWord;
  i: Integer;
begin
  //splitmix64 spreads the seed over the state; the generator's number is mixed in so that
  //two generators with one seed are still two streams
  x := QWord(FSeed) + (QWord(Ord(FGenerator)) shl 32);
  for i := 0 to 3 do begin
    x := x + QWord($9E3779B97F4A7C15);
    z := x;
    z := (z xor (z shr 30))*QWord($BF58476D1CE4E5B9);
    z := (z xor (z shr 27))*QWord($94D049BB133111EB);
    FState[i] := z xor (z shr 31);
  end;
  FHaveSpare := False;
end;

procedure TVMRandom.Stop;
begin
end;

function TVMRandom.Next64: QWord;
var
  t: QWord;
begin
  //xoshiro256** (Blackman and Vigna)
  Result := FState[1]*5;
  Result := ((Result shl 7) or (Result shr 57))*9;
  t := FState[1] shl 17;
  FState[2] := FState[2] xor FState[0];
  FState[3] := FState[3] xor FState[1];
  FState[1] := FState[1] xor FState[2];
  FState[0] := FState[0] xor FState[3];
  FState[2] := FState[2] xor t;
  FState[3] := (FState[3] shl 45) or (FState[3] shr 19);
end;
{$POP}

function TVMRandom.NextU: Double;
begin
  Result := (Next64 shr 11)*(1.0/9007199254740992.0);
end;

function TVMRandom.NextUO: Double;
begin
  Result := ((Next64 shr 12) + 0.5)*(1.0/4503599627370496.0);
end;

function TVMRandom.NextZ: Double;
var
  u, v, r2, f: Double;
begin
  if FHaveSpare then begin
    FHaveSpare := False;
    Exit(FSpare);
  end;
  repeat
    u := 2*NextU - 1;
    v := 2*NextU - 1;
    r2 := u*u + v*v;
  until (r2 > 0) and (r2 < 1);
  f := Sqrt(-2*Ln(r2)/r2);
  FSpare := v*f;
  FHaveSpare := True;
  Result := u*f;
end;

function TVMRandom.NextLaplace: Double;
var
  u: Double;
begin
  u := NextUO - 0.5;
  if u < 0 then Result := Ln(1 + 2*u) else Result := -Ln(1 - 2*u);
end;

function TVMRandom.NextGamma(Shape: Double): Double;
var
  d, c, z, v, u: Double;
begin
  //Marsaglia and Tsang (2000); a shape below 1 by their boost from Shape+1
  if Shape < 1 then
    Exit(NextGamma(Shape + 1)*Math.Power(NextUO, 1/Shape));
  d := Shape - 1/3;
  c := 1/Sqrt(9*d);
  repeat
    repeat
      z := NextZ;
      v := 1 + c*z;
    until v > 0;
    v := v*v*v;
    u := NextUO;
  until Ln(u) < 0.5*z*z + d - d*v + d*Ln(v);
  Result := d*v;
end;

function TVMRandom.NextBeta(A, B: Double): Double;
var
  x, y: Double;
begin
  x := NextGamma(A);
  y := NextGamma(B);
  Result := x/(x + y);
end;

function TVMRandom.NextGeometric(P: Double): Integer;
begin
  if P >= 1 then Exit(0);
  Result := Trunc(Ln(NextUO)/Ln(1 - P));
end;

function TVMRandom.NextBinomial(N: Integer; P: Double): Integer;
var
  a, b, i: Integer;
  x: Double;
begin
  //A large count is split on a beta variate, the a-th smallest of N uniforms: either all the
  //successes lie among the a-1 below it, or a of them are at or below it and the rest among
  //the b-1 above. Exact, and N at least halves each time. Then count the remainder directly.
  Result := 0;
  while N > 40 do begin
    a := 1 + N div 2;
    b := N + 1 - a;
    x := NextBeta(a, b);
    if x >= P then begin
      N := a - 1;
      P := P/x;
    end
    else begin
      Inc(Result, a);
      N := b - 1;
      P := (P - x)/(1 - x);
    end;
  end;
  for i := 1 to N do
    if NextU < P then Inc(Result);
end;

function TVMRandom.NextPoisson(Lambda: Double): Integer;
var
  m: Integer;
  x, L, p: Double;
begin
  //A large mean is split on a gamma variate, the time of the m-th event (Ahrens and Dieter):
  //if it falls inside the interval, m events are in and the rest of the interval is Poisson
  //again; if not, the events inside are binomial among the first m-1. Exact.
  Result := 0;
  while Lambda > 30 do begin
    m := Trunc(7*Lambda/8);
    x := NextGamma(m);
    if x < Lambda then begin
      Inc(Result, m);
      Lambda := Lambda - x;
    end
    else begin
      Inc(Result, NextBinomial(m - 1, Lambda/x));
      Exit;
    end;
  end;
  //Knuth's product of uniforms
  L := Exp(-Lambda);
  p := NextU;
  while p > L do begin
    Inc(Result);
    p := p*NextU;
  end;
end;

function TVMRandom.NextHypergeometric(Population, Marked, Draws: Integer): Integer;
var
  i: Integer;
begin
  //the draws themselves, one at a time
  Result := 0;
  for i := 1 to Draws do begin
    if NextU*Population < Marked then begin
      Inc(Result);
      Dec(Marked);
    end;
    Dec(Population);
  end;
end;
{$ENDIF}

function TVMRandom.Uniform(Rows, Cols: Integer; Lo: Double; Hi: Double): TVMobj;
const
  s = 'TVMRandom.Uniform : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Hi > Lo, s + 'Hi must exceed Lo');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngUniform(0, FStream, N, R, Lo, Hi), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Lo + (Hi - Lo)*NextU;
  {$ENDIF}
end;

function TVMRandom.UniformS(Rows, Cols: Integer; Lo: Double; Hi: Double): TVMobjS;
const
  s = 'TVMRandom.UniformS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Hi > Lo, s + 'Hi must exceed Lo');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngUniform(0, FStream, N, R, Lo, Hi), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Lo + (Hi - Lo)*NextU;
  {$ENDIF}
end;

function TVMRandom.Gaussian(Rows, Cols: Integer; Mean: Double; Sigma: Double): TVMobj;
const
  s = 'TVMRandom.Gaussian : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Sigma > 0, s + 'Sigma must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngGaussian(VSL_RNG_METHOD_GAUSSIAN_ICDF, FStream, N, R, Mean, Sigma), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Mean + Sigma*NextZ;
  {$ENDIF}
end;

function TVMRandom.GaussianS(Rows, Cols: Integer; Mean: Double; Sigma: Double): TVMobjS;
const
  s = 'TVMRandom.GaussianS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Sigma > 0, s + 'Sigma must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngGaussian(VSL_RNG_METHOD_GAUSSIAN_ICDF, FStream, N, R, Mean, Sigma), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Mean + Sigma*NextZ;
  {$ENDIF}
end;

function TVMRandom.Exponential(Rows, Cols: Integer; Scale: Double): TVMobj;
const
  s = 'TVMRandom.Exponential : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngExponential(0, FStream, N, R, 0, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := -Scale*Ln(NextUO);
  {$ENDIF}
end;

function TVMRandom.ExponentialS(Rows, Cols: Integer; Scale: Double): TVMobjS;
const
  s = 'TVMRandom.ExponentialS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngExponential(0, FStream, N, R, 0, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := -Scale*Ln(NextUO);
  {$ENDIF}
end;

function TVMRandom.Laplace(Rows, Cols: Integer; Location: Double; Scale: Double): TVMobj;
const
  s = 'TVMRandom.Laplace : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngLaplace(0, FStream, N, R, Location, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Location + Scale*NextLaplace;
  {$ENDIF}
end;

function TVMRandom.LaplaceS(Rows, Cols: Integer; Location: Double; Scale: Double): TVMobjS;
const
  s = 'TVMRandom.LaplaceS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngLaplace(0, FStream, N, R, Location, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Location + Scale*NextLaplace;
  {$ENDIF}
end;

function TVMRandom.Weibull(Rows, Cols: Integer; Shape: Double; Scale: Double): TVMobj;
const
  s = 'TVMRandom.Weibull : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert((Shape > 0) and (Scale > 0), s + 'Shape and Scale must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngWeibull(0, FStream, N, R, Shape, 0, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Scale*Math.Power(-Ln(NextUO), 1/Shape);
  {$ENDIF}
end;

function TVMRandom.WeibullS(Rows, Cols: Integer; Shape: Double; Scale: Double): TVMobjS;
const
  s = 'TVMRandom.WeibullS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert((Shape > 0) and (Scale > 0), s + 'Shape and Scale must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngWeibull(0, FStream, N, R, Shape, 0, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Scale*Math.Power(-Ln(NextUO), 1/Shape);
  {$ENDIF}
end;

function TVMRandom.Cauchy(Rows, Cols: Integer; Location: Double; Scale: Double): TVMobj;
const
  s = 'TVMRandom.Cauchy : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngCauchy(0, FStream, N, R, Location, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Location + Scale*Tan(Pi*(NextUO - 0.5));
  {$ENDIF}
end;

function TVMRandom.CauchyS(Rows, Cols: Integer; Location: Double; Scale: Double): TVMobjS;
const
  s = 'TVMRandom.CauchyS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngCauchy(0, FStream, N, R, Location, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Location + Scale*Tan(Pi*(NextUO - 0.5));
  {$ENDIF}
end;

function TVMRandom.Rayleigh(Rows, Cols: Integer; Sigma: Double): TVMobj;
const
  s = 'TVMRandom.Rayleigh : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Sigma > 0, s + 'Sigma must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngRayleigh(0, FStream, N, R, 0, Sigma*Sqrt(2.0)), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Sigma*Sqrt(-2*Ln(NextUO));
  {$ENDIF}
end;

function TVMRandom.RayleighS(Rows, Cols: Integer; Sigma: Double): TVMobjS;
const
  s = 'TVMRandom.RayleighS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Sigma > 0, s + 'Sigma must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngRayleigh(0, FStream, N, R, 0, Sigma*Sqrt(2.0)), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Sigma*Sqrt(-2*Ln(NextUO));
  {$ENDIF}
end;

function TVMRandom.Lognormal(Rows, Cols: Integer; Mu: Double; Sigma: Double): TVMobj;
const
  s = 'TVMRandom.Lognormal : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(Sigma > 0, s + 'Sigma must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngLognormal(0, FStream, N, R, Mu, Sigma, 0, 1), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Exp(Mu + Sigma*NextZ);
  {$ENDIF}
end;

function TVMRandom.LognormalS(Rows, Cols: Integer; Mu: Double; Sigma: Double): TVMobjS;
const
  s = 'TVMRandom.LognormalS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(Sigma > 0, s + 'Sigma must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngLognormal(0, FStream, N, R, Mu, Sigma, 0, 1), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Exp(Mu + Sigma*NextZ);
  {$ENDIF}
end;

function TVMRandom.Gumbel(Rows, Cols: Integer; Location: Double; Scale: Double): TVMobj;
const
  s = 'TVMRandom.Gumbel : ';
var
  i, N: Integer;
  R: PDouble;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngGumbel(0, FStream, N, R, -Location, Scale), s);
  Unguard;
  for i := 0 to N - 1 do R[i] := -R[i];
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Location - Scale*Ln(-Ln(NextUO));
  {$ENDIF}
end;

function TVMRandom.GumbelS(Rows, Cols: Integer; Location: Double; Scale: Double): TVMobjS;
const
  s = 'TVMRandom.GumbelS : ';
var
  i, N: Integer;
  R: PSingle;
begin
  assert(Scale > 0, s + 'Scale must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngGumbel(0, FStream, N, R, -Location, Scale), s);
  Unguard;
  for i := 0 to N - 1 do R[i] := -R[i];
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Location - Scale*Ln(-Ln(NextUO));
  {$ENDIF}
end;

function TVMRandom.Gamma(Rows, Cols: Integer; Shape: Double; Scale: Double): TVMobj;
const
  s = 'TVMRandom.Gamma : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert((Shape > 0) and (Scale > 0), s + 'Shape and Scale must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngGamma(0, FStream, N, R, Shape, 0, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Scale*NextGamma(Shape);
  {$ENDIF}
end;

function TVMRandom.GammaS(Rows, Cols: Integer; Shape: Double; Scale: Double): TVMobjS;
const
  s = 'TVMRandom.GammaS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert((Shape > 0) and (Scale > 0), s + 'Shape and Scale must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngGamma(0, FStream, N, R, Shape, 0, Scale), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Scale*NextGamma(Shape);
  {$ENDIF}
end;

function TVMRandom.Beta(Rows, Cols: Integer; A, B: Double): TVMobj;
const
  s = 'TVMRandom.Beta : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert((A > 0) and (B > 0), s + 'A and B must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngBeta(0, FStream, N, R, A, B, 0, 1), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextBeta(A, B);
  {$ENDIF}
end;

function TVMRandom.BetaS(Rows, Cols: Integer; A, B: Double): TVMobjS;
const
  s = 'TVMRandom.BetaS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert((A > 0) and (B > 0), s + 'A and B must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngBeta(0, FStream, N, R, A, B, 0, 1), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextBeta(A, B);
  {$ENDIF}
end;

function TVMRandom.ChiSquare(Rows, Cols: Integer; DF: Integer): TVMobj;
const
  s = 'TVMRandom.ChiSquare : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PDouble;
begin
  assert(DF > 0, s + 'DF must be positive');
  Result := TVMobj.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngChiSquare(0, FStream, N, R, DF), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := 2*NextGamma(0.5*DF);
  {$ENDIF}
end;

function TVMRandom.ChiSquareS(Rows, Cols: Integer; DF: Integer): TVMobjS;
const
  s = 'TVMRandom.ChiSquareS : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PSingle;
begin
  assert(DF > 0, s + 'DF must be positive');
  Result := TVMobjS.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngChiSquare(0, FStream, N, R, DF), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := 2*NextGamma(0.5*DF);
  {$ENDIF}
end;

function TVMRandom.UniformInt(Rows, Cols: Integer; Lo, Hi: Integer): TVMobjI;
const
  s = 'TVMRandom.UniformInt : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert((Hi >= Lo) and (Hi < MaxInt), s + 'need Lo <= Hi < MaxInt');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngUniform(0, FStream, N, R, Lo, Hi + 1), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Lo + Integer(Trunc(NextU*(Int64(Hi) - Lo + 1)));
  {$ENDIF}
end;

function TVMRandom.Bernoulli(Rows, Cols: Integer; P: Double): TVMobjI;
const
  s = 'TVMRandom.Bernoulli : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert((P >= 0) and (P <= 1), s + 'P must be in [0, 1]');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngBernoulli(0, FStream, N, R, P), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := Ord(NextU < P);
  {$ENDIF}
end;

function TVMRandom.Geometric(Rows, Cols: Integer; P: Double): TVMobjI;
const
  s = 'TVMRandom.Geometric : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert((P > 0) and (P <= 1), s + 'P must be in (0, 1]');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngGeometric(0, FStream, N, R, P), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextGeometric(P);
  {$ENDIF}
end;

function TVMRandom.Binomial(Rows, Cols: Integer; Trials: Integer; P: Double): TVMobjI;
const
  s = 'TVMRandom.Binomial : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert((Trials >= 0) and (P >= 0) and (P <= 1), s + 'need Trials >= 0 and P in [0, 1]');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngBinomial(0, FStream, N, R, Trials, P), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextBinomial(Trials, P);
  {$ENDIF}
end;

function TVMRandom.Poisson(Rows, Cols: Integer; Lambda: Double): TVMobjI;
const
  s = 'TVMRandom.Poisson : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert(Lambda > 0, s + 'Lambda must be positive');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngPoisson(0, FStream, N, R, Lambda), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextPoisson(Lambda);
  {$ENDIF}
end;

function TVMRandom.NegBinomial(Rows, Cols: Integer; A, P: Double): TVMobjI;
const
  s = 'TVMRandom.NegBinomial : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert((A > 0) and (P > 0) and (P < 1), s + 'need A > 0 and P in (0, 1)');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngNegbinomial(0, FStream, N, R, A, P), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextPoisson(NextGamma(A)*(1 - P)/P);
  {$ENDIF}
end;

function TVMRandom.Hypergeometric(Rows, Cols: Integer; Population, Marked, Draws: Integer): TVMobjI;
const
  s = 'TVMRandom.Hypergeometric : ';
var
  {$IFNDEF USE_VSL}i, {$ENDIF}N: Integer;
  R: PInteger;
begin
  assert((Population > 0) and (Marked >= 0) and (Marked <= Population) and (Draws >= 0) and (Draws <= Population), s + 'need 0 <= Marked, Draws <= Population');
  Result := TVMobjI.Create(Rows, Cols);
  N := Rows*Cols;
  R := Result.DataPtr;
  {$IFDEF USE_VSL}
  Guard;
  Chk(viRngHypergeometric(0, FStream, N, R, Population, Marked, Draws), s);
  Unguard;
  {$ELSE}
  for i := 0 to N - 1 do R[i] := NextHypergeometric(Population, Marked, Draws);
  {$ENDIF}
end;

function TVMRandom.GaussianMV(N: Integer; const Mean, Cov: TVMobj): TVMobj;
const
  s = 'TVMRandom.GaussianMV : ';
var
  p{$IFNDEF USE_VSL}, i, j, k{$ENDIF}: Integer;
  L: TVMobj;
  Info: Integer;
  {$IFNDEF USE_VSL}
  Z: array of Double;
  Acc: Double;
  {$ENDIF}
begin
  p := Mean.Rows*Mean.Cols;
  assert((Mean.Rows = 1) or (Mean.Cols = 1), s + 'Mean must be a vector');
  assert((Cov.Rows = p) and (Cov.Cols = p), s + 'Cov must be p x p for a Mean of p elements');
  Info := Cholesky(Cov, L);
  assert(Info = 0, s + 'Cov must be symmetric positive definite');
  Result := TVMobj.Create(N, p);
  {$IFDEF USE_VSL}
  Guard;
  Chk(vdRngGaussianMV(VSL_RNG_METHOD_GAUSSIAN_ICDF, FStream, N, Result.DataPtr, p, VSL_MATRIX_STORAGE_FULL, Mean.DataPtr, L.DataPtr), s);
  Unguard;
  {$ELSE}
  SetLength(Z, p);
  for i := 0 to N - 1 do begin
    for j := 0 to p - 1 do Z[j] := NextZ;
    for j := 0 to p - 1 do begin
      Acc := Mean.DataPtr[j];
      for k := 0 to j do Acc := Acc + L.DataPtr[j*p + k]*Z[k];
      Result.DataPtr[i*p + j] := Acc;
    end;
  end;
  {$ENDIF}
end;

function TVMRandom.GaussianMVS(N: Integer; const Mean, Cov: TVMobjS): TVMobjS;
const
  s = 'TVMRandom.GaussianMVS : ';
var
  p{$IFNDEF USE_VSL}, i, j, k{$ENDIF}: Integer;
  L: TVMobjS;
  Info: Integer;
  {$IFNDEF USE_VSL}
  Z: array of Double;
  Acc: Double;
  {$ENDIF}
begin
  p := Mean.Rows*Mean.Cols;
  assert((Mean.Rows = 1) or (Mean.Cols = 1), s + 'Mean must be a vector');
  assert((Cov.Rows = p) and (Cov.Cols = p), s + 'Cov must be p x p for a Mean of p elements');
  Info := Cholesky(Cov, L);
  assert(Info = 0, s + 'Cov must be symmetric positive definite');
  Result := TVMobjS.Create(N, p);
  {$IFDEF USE_VSL}
  Guard;
  Chk(vsRngGaussianMV(VSL_RNG_METHOD_GAUSSIAN_ICDF, FStream, N, Result.DataPtr, p, VSL_MATRIX_STORAGE_FULL, Mean.DataPtr, L.DataPtr), s);
  Unguard;
  {$ELSE}
  SetLength(Z, p);
  for i := 0 to N - 1 do begin
    for j := 0 to p - 1 do Z[j] := NextZ;
    for j := 0 to p - 1 do begin
      Acc := Mean.DataPtr[j];
      for k := 0 to j do Acc := Acc + L.DataPtr[j*p + k]*Z[k];
      Result.DataPtr[i*p + j] := Acc;
    end;
  end;
  {$ENDIF}
end;

{ ------------------------------------------------------- summary statistics }

procedure ShapeOf(const A: TVMobj; out N, P: Integer);
begin
  //a row vector is one variable observed Cols times, as a column vector is
  if A.Rows = 1 then begin N := A.Cols; P := 1; end
  else begin N := A.Rows; P := A.Cols; end;
end;

{ The moment-type estimates named in Mask, for each column of A. Every
  field of R is created; only those Mask asks for (and what they depend
  on) are filled. W = nil for no weights. }
procedure SSRun(const A: TVMobj; W: PDouble; Mask: QWord; out R: TSS);
const
  s = 'newVMvsl summary statistics : ';
var
  N, P, j: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
begin
  ShapeOf(A, N, P);
  R.Mean := TVMobj.Create(1, P); R.R2 := TVMobj.Create(1, P); R.R3 := TVMobj.Create(1, P); R.R4 := TVMobj.Create(1, P);
  R.C2 := TVMobj.Create(1, P); R.C3 := TVMobj.Create(1, P); R.C4 := TVMobj.Create(1, P);
  R.Kurt := TVMobj.Create(1, P); R.Skew := TVMobj.Create(1, P); R.Vari := TVMobj.Create(1, P);
  R.Mn := TVMobj.Create(1, P); R.Mx := TVMobj.Create(1, P); R.Sm := TVMobj.Create(1, P);
  //MKL updates the minimum and maximum it is given, so they start at the first observation
  for j := 0 to P - 1 do begin
    R.Mn.DataPtr[j] := A.DataPtr[j];
    R.Mx.DataPtr[j] := A.DataPtr[j];
  end;
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, W, nil), s);
  Chk(vsldSSEditMoments(Task, R.Mean.DataPtr, R.R2.DataPtr, R.R3.DataPtr, R.R4.DataPtr, R.C2.DataPtr, R.C3.DataPtr, R.C4.DataPtr), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_KURTOSIS, R.Kurt.DataPtr), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_SKEWNESS, R.Skew.DataPtr), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_VARIATION, R.Vari.DataPtr), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_MIN, R.Mn.DataPtr), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_MAX, R.Mx.DataPtr), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_SUM, R.Sm.DataPtr), s);
  Chk(vsldSSCompute(Task, Mask, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  k: Integer;
  sw, sw2, wk, x, d, m, s1, s2, s3, s4, c2, c3, c4, denom, lo, hi: Double;
begin
  ShapeOf(A, N, P);
  R.Mean := TVMobj.Create(1, P); R.R2 := TVMobj.Create(1, P); R.R3 := TVMobj.Create(1, P); R.R4 := TVMobj.Create(1, P);
  R.C2 := TVMobj.Create(1, P); R.C3 := TVMobj.Create(1, P); R.C4 := TVMobj.Create(1, P);
  R.Kurt := TVMobj.Create(1, P); R.Skew := TVMobj.Create(1, P); R.Vari := TVMobj.Create(1, P);
  R.Mn := TVMobj.Create(1, P); R.Mx := TVMobj.Create(1, P); R.Sm := TVMobj.Create(1, P);
  if Mask = 0 then Exit;
  for j := 0 to P - 1 do begin
    sw := 0; sw2 := 0; s1 := 0; s2 := 0; s3 := 0; s4 := 0;
    lo := A.DataPtr[j]; hi := lo;
    for k := 0 to N - 1 do begin
      if W = nil then wk := 1 else wk := W[k];
      x := A.DataPtr[k*P + j];
      sw := sw + wk; sw2 := sw2 + wk*wk;
      s1 := s1 + wk*x; s2 := s2 + wk*x*x; s3 := s3 + wk*x*x*x; s4 := s4 + wk*x*x*x*x;
      if x < lo then lo := x;
      if x > hi then hi := x;
    end;
    m := s1/sw;
    R.Mean.DataPtr[j] := m; R.R2.DataPtr[j] := s2/sw; R.R3.DataPtr[j] := s3/sw; R.R4.DataPtr[j] := s4/sw;
    R.Mn.DataPtr[j] := lo; R.Mx.DataPtr[j] := hi; R.Sm.DataPtr[j] := s1;
    //central moments about the mean in a second pass: the raw-moment formulae cancel badly
    c2 := 0; c3 := 0; c4 := 0;
    for k := 0 to N - 1 do begin
      if W = nil then wk := 1 else wk := W[k];
      d := A.DataPtr[k*P + j] - m;
      c2 := c2 + wk*d*d; c3 := c3 + wk*d*d*d; c4 := c4 + wk*d*d*d*d;
    end;
    //the variance has the unbiased divisor, the third and fourth moments the plain one: as MKL
    if W = nil then denom := N - 1 else denom := sw - sw2/sw;
    if denom > 0 then c2 := c2/denom else c2 := NaN;
    c3 := c3/sw; c4 := c4/sw;
    R.C2.DataPtr[j] := c2; R.C3.DataPtr[j] := c3; R.C4.DataPtr[j] := c4;
    if c2 > 0 then begin
      R.Skew.DataPtr[j] := c3/(c2*Sqrt(c2));
      R.Kurt.DataPtr[j] := c4/(c2*c2) - 3;
      R.Vari.DataPtr[j] := Sqrt(c2)/m;
    end
    else begin
      R.Skew.DataPtr[j] := NaN; R.Kurt.DataPtr[j] := NaN; R.Vari.DataPtr[j] := NaN;
    end;
  end;
end;
{$ENDIF}

procedure ShapeOfS(const A: TVMobjS; out N, P: Integer);
begin
  //a row vector is one variable observed Cols times, as a column vector is
  if A.Rows = 1 then begin N := A.Cols; P := 1; end
  else begin N := A.Rows; P := A.Cols; end;
end;

{ The moment-type estimates named in Mask, for each column of A. Every
  field of R is created; only those Mask asks for (and what they depend
  on) are filled. W = nil for no weights. }
procedure SSRunS(const A: TVMobjS; W: PSingle; Mask: QWord; out R: TSSS);
const
  s = 'newVMvsl summary statistics : ';
var
  N, P, j: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
begin
  ShapeOfS(A, N, P);
  R.Mean := TVMobjS.Create(1, P); R.R2 := TVMobjS.Create(1, P); R.R3 := TVMobjS.Create(1, P); R.R4 := TVMobjS.Create(1, P);
  R.C2 := TVMobjS.Create(1, P); R.C3 := TVMobjS.Create(1, P); R.C4 := TVMobjS.Create(1, P);
  R.Kurt := TVMobjS.Create(1, P); R.Skew := TVMobjS.Create(1, P); R.Vari := TVMobjS.Create(1, P);
  R.Mn := TVMobjS.Create(1, P); R.Mx := TVMobjS.Create(1, P); R.Sm := TVMobjS.Create(1, P);
  //MKL updates the minimum and maximum it is given, so they start at the first observation
  for j := 0 to P - 1 do begin
    R.Mn.DataPtr[j] := A.DataPtr[j];
    R.Mx.DataPtr[j] := A.DataPtr[j];
  end;
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslsSSNewTask(@Task, @P, @N, @St, A.DataPtr, W, nil), s);
  Chk(vslsSSEditMoments(Task, R.Mean.DataPtr, R.R2.DataPtr, R.R3.DataPtr, R.R4.DataPtr, R.C2.DataPtr, R.C3.DataPtr, R.C4.DataPtr), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_KURTOSIS, R.Kurt.DataPtr), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_SKEWNESS, R.Skew.DataPtr), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_VARIATION, R.Vari.DataPtr), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_MIN, R.Mn.DataPtr), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_MAX, R.Mx.DataPtr), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_SUM, R.Sm.DataPtr), s);
  Chk(vslsSSCompute(Task, Mask, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  Rd: TSS;
  Ad, Wd: TVMobj;
begin
  j := 0; P := 0;
  Ad := DblOf(A);
  if W = nil then
    SSRun(Ad, nil, Mask, Rd)
  else begin
    ShapeOf(Ad, N, P);
    Wd := TVMobj.Create(1, N);
    for j := 0 to N - 1 do Wd.DataPtr[j] := W[j];
    SSRun(Ad, Wd.DataPtr, Mask, Rd);
  end;
  R.Mean := SngOf(Rd.Mean); R.R2 := SngOf(Rd.R2); R.R3 := SngOf(Rd.R3); R.R4 := SngOf(Rd.R4);
  R.C2 := SngOf(Rd.C2); R.C3 := SngOf(Rd.C3); R.C4 := SngOf(Rd.C4);
  R.Kurt := SngOf(Rd.Kurt); R.Skew := SngOf(Rd.Skew); R.Vari := SngOf(Rd.Vari);
  R.Mn := SngOf(Rd.Mn); R.Mx := SngOf(Rd.Mx); R.Sm := SngOf(Rd.Sm);
end;
{$ENDIF}

function Mean(const A: TVMobj): TVMobj;
const
  s = 'Routine Mean : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  
  SSRun(A, nil, $1, R);
  Result := R.Mean;
end;

function Variance(const A: TVMobj): TVMobj;
const
  s = 'Routine Variance : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRun(A, nil, $13, R);
  Result := R.C2;
end;

function Skewness(const A: TVMobj): TVMobj;
const
  s = 'Routine Skewness : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRun(A, nil, $137, R);
  Result := R.Skew;
end;

function Kurtosis(const A: TVMobj): TVMobj;
const
  s = 'Routine Kurtosis : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRun(A, nil, $FF, R);
  Result := R.Kurt;
end;

function CoefVariation(const A: TVMobj): TVMobj;
const
  s = 'Routine CoefVariation : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRun(A, nil, $213, R);
  Result := R.Vari;
end;

function Minimum(const A: TVMobj): TVMobj;
const
  s = 'Routine Minimum : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  
  SSRun(A, nil, $400, R);
  Result := R.Mn;
end;

function Maximum(const A: TVMobj): TVMobj;
const
  s = 'Routine Maximum : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  
  SSRun(A, nil, $800, R);
  Result := R.Mx;
end;

function Sum(const A: TVMobj): TVMobj;
const
  s = 'Routine Sum : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  
  SSRun(A, nil, $2000000, R);
  Result := R.Sm;
end;

function Mean(const A, W: TVMobj): TVMobj;
const
  s = 'Routine Mean : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  SSRun(A, W.DataPtr, $1, R);
  Result := R.Mean;
end;

function Variance(const A, W: TVMobj): TVMobj;
const
  s = 'Routine Variance : ';
var
  N, P: Integer;
  R: TSS;
begin
  ShapeOf(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  SSRun(A, W.DataPtr, $13, R);
  Result := R.C2;
end;

function StdDev(const A: TVMobj): TVMobj;
var
  i: Integer;
begin
  Result := Variance(A);
  for i := 0 to Result.Cols - 1 do Result.DataPtr[i] := Sqrt(Result.DataPtr[i]);
end;

function StdDev(const A, W: TVMobj): TVMobj;
var
  i: Integer;
begin
  Result := Variance(A, W);
  for i := 0 to Result.Cols - 1 do Result.DataPtr[i] := Sqrt(Result.DataPtr[i]);
end;

function RawMoment(const A: TVMobj; K: Integer): TVMobj;
const
  s = 'Routine RawMoment : ';
var
  R: TSS;
begin
  assert((K >= 1) and (K <= 4), s + 'K must be 1 to 4');
  SSRun(A, nil, $F, R);
  case K of
    1: Result := R.Mean;
    2: Result := R.R2;
    3: Result := R.R3;
  else
    Result := R.R4;
  end;
end;

function CentralMoment(const A: TVMobj; K: Integer): TVMobj;
const
  s = 'Routine CentralMoment : ';
var
  N, P: Integer;
  R: TSS;
begin
  assert((K >= 2) and (K <= 4), s + 'K must be 2 to 4');
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRun(A, nil, $7F, R);
  case K of
    2: Result := R.C2;
    3: Result := R.C3;
  else
    Result := R.C4;
  end;
end;

function Quantiles(const A, Probs: TVMobj): TVMobj;
const
  s = 'Routine Quantiles : ';
var
  N, P, NQ, j, k: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
  Q: array of Double;
begin
  ShapeOf(A, N, P);
  NQ := Probs.Rows*Probs.Cols;
  for k := 0 to NQ - 1 do
    assert((Probs.DataPtr[k] >= 0) and (Probs.DataPtr[k] <= 1), s + 'each probability must be in [0, 1]');
  SetLength(Q, NQ*P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vsldSSEditQuantiles(Task, @NQ, Probs.DataPtr, @Q[0], nil, nil), s);
  Chk(vsldSSCompute(Task, VSL_SS_QUANTS, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
  Result := TVMobj.Create(NQ, P);
  for k := 0 to NQ - 1 do
    for j := 0 to P - 1 do Result.DataPtr[k*P + j] := Q[j*NQ + k];
end;
{$ELSE}
  Col: array of Double;
  h: Double;
  lo: Integer;
begin
  ShapeOf(A, N, P);
  NQ := Probs.Rows*Probs.Cols;
  for k := 0 to NQ - 1 do
    assert((Probs.DataPtr[k] >= 0) and (Probs.DataPtr[k] <= 1), s + 'each probability must be in [0, 1]');
  Result := TVMobj.Create(NQ, P);
  SetLength(Col, N);
  for j := 0 to P - 1 do begin
    for k := 0 to N - 1 do Col[k] := A.DataPtr[k*P + j];
    SortDoubles(Col, 0, N - 1);
    for k := 0 to NQ - 1 do begin
      h := (N - 1)*Probs.DataPtr[k];
      lo := Trunc(h);
      if lo >= N - 1 then
        Result.DataPtr[k*P + j] := Col[N - 1]
      else
        Result.DataPtr[k*P + j] := Col[lo] + (h - lo)*(Col[lo + 1] - Col[lo]);
    end;
  end;
end;
{$ENDIF}

function Median(const A: TVMobj): TVMobj;
var
  Half: TVMobj;
begin
  Half := TVMobj.Create(1, 1);
  Half.DataPtr[0] := 0.5;
  Result := Quantiles(A, Half);
end;

function MedianAbsDev(const A: TVMobj): TVMobj;
const
  s = 'Routine MedianAbsDev : ';
var
  N, P: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
begin
  ShapeOf(A, N, P);
  Result := TVMobj.Create(1, P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_MDAD, Result.DataPtr), s);
  Chk(vsldSSCompute(Task, VSL_SS_MDAD, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  j, k: Integer;
  Col: array of Double;
  c: Double;
begin
  ShapeOf(A, N, P);
  Result := TVMobj.Create(1, P);
  SetLength(Col, N);
  for j := 0 to P - 1 do begin
    for k := 0 to N - 1 do Col[k] := A.DataPtr[k*P + j];
    SortDoubles(Col, 0, N - 1);
    c := SortedMedian(Col, N);
    for k := 0 to N - 1 do Col[k] := Abs(Col[k] - c);
    SortDoubles(Col, 0, N - 1);
    Result.DataPtr[j] := SortedMedian(Col, N);
  end;
end;
{$ENDIF}

function MeanAbsDev(const A: TVMobj): TVMobj;
const
  s = 'Routine MeanAbsDev : ';
var
  N, P: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
begin
  ShapeOf(A, N, P);
  Result := TVMobj.Create(1, P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vsldSSEditTask(Task, VSL_SS_ED_MNAD, Result.DataPtr), s);
  Chk(vsldSSCompute(Task, VSL_SS_MNAD, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  j, k: Integer;
  Col: array of Double;
  c: Double;
begin
  ShapeOf(A, N, P);
  Result := TVMobj.Create(1, P);
  SetLength(Col, N);
  for j := 0 to P - 1 do begin
    for k := 0 to N - 1 do Col[k] := A.DataPtr[k*P + j];
    c := 0;
    for k := 0 to N - 1 do c := c + Col[k];
    c := c/N;
    Result.DataPtr[j] := 0;
    for k := 0 to N - 1 do Result.DataPtr[j] := Result.DataPtr[j] + Abs(Col[k] - c);
    Result.DataPtr[j] := Result.DataPtr[j]/N;
  end;
end;
{$ENDIF}

{ Cov and Cor together: one pass gives both, and each public function
  keeps the one it wants. W = nil for no weights. }
procedure CovCor(const A: TVMobj; W: PDouble; out Cov, Cor: TVMobj; const s: string);
var
  N, P, i: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St, Full: Integer;
  Mu: TVMobj;
begin
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  Mu := TVMobj.Create(1, P);
  Cov := TVMobj.Create(P, P);
  Cor := TVMobj.Create(P, P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Full := VSL_SS_MATRIX_STORAGE_FULL;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, W, nil), s);
  Chk(vsldSSEditCovCor(Task, Mu.DataPtr, Cov.DataPtr, @Full, Cor.DataPtr, @Full), s);
  Chk(vsldSSCompute(Task, VSL_SS_MEAN or VSL_SS_COV or VSL_SS_COR, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
  //MKL leaves the variances on the correlation matrix's diagonal
  for i := 0 to P - 1 do Cor.DataPtr[i*P + i] := 1;
end;
{$ELSE}
  j, k: Integer;
  Mu: array of Double;
  sw, sw2, wk, acc, denom: Double;
begin
  ShapeOf(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SetLength(Mu, P);
  sw := 0; sw2 := 0;
  for k := 0 to N - 1 do begin
    if W = nil then wk := 1 else wk := W[k];
    sw := sw + wk; sw2 := sw2 + wk*wk;
    for j := 0 to P - 1 do Mu[j] := Mu[j] + wk*A.DataPtr[k*P + j];
  end;
  for j := 0 to P - 1 do Mu[j] := Mu[j]/sw;
  if W = nil then denom := N - 1 else denom := sw - sw2/sw;
  Cov := TVMobj.Create(P, P);
  Cor := TVMobj.Create(P, P);
  for i := 0 to P - 1 do
    for j := i to P - 1 do begin
      acc := 0;
      for k := 0 to N - 1 do begin
        if W = nil then wk := 1 else wk := W[k];
        acc := acc + wk*(A.DataPtr[k*P + i] - Mu[i])*(A.DataPtr[k*P + j] - Mu[j]);
      end;
      Cov.DataPtr[i*P + j] := acc/denom;
      Cov.DataPtr[j*P + i] := acc/denom;
    end;
  for i := 0 to P - 1 do
    for j := 0 to P - 1 do
      if i = j then
        Cor.DataPtr[i*P + j] := 1
      else
        Cor.DataPtr[i*P + j] := Cov.DataPtr[i*P + j]/Sqrt(Cov.DataPtr[i*P + i]*Cov.DataPtr[j*P + j]);
end;
{$ENDIF}

function Covariance(const A: TVMobj): TVMobj;
var
  Cor: TVMobj;
begin
  CovCor(A, nil, Result, Cor, 'Routine Covariance : ');
end;

function Covariance(const A, W: TVMobj): TVMobj;
const
  s = 'Routine Covariance : ';
var
  N, P: Integer;
  Cor: TVMobj;
begin
  ShapeOf(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  CovCor(A, W.DataPtr, Result, Cor, s);
end;

function Correlation(const A: TVMobj): TVMobj;
var
  Cov: TVMobj;
begin
  CovCor(A, nil, Cov, Result, 'Routine Correlation : ');
end;

function Correlation(const A, W: TVMobj): TVMobj;
const
  s = 'Routine Correlation : ';
var
  N, P: Integer;
  Cov: TVMobj;
begin
  ShapeOf(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  CovCor(A, W.DataPtr, Cov, Result, s);
end;

function Mean(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Mean : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  
  SSRunS(A, nil, $1, R);
  Result := R.Mean;
end;

function Variance(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Variance : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRunS(A, nil, $13, R);
  Result := R.C2;
end;

function Skewness(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Skewness : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRunS(A, nil, $137, R);
  Result := R.Skew;
end;

function Kurtosis(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Kurtosis : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRunS(A, nil, $FF, R);
  Result := R.Kurt;
end;

function CoefVariation(const A: TVMobjS): TVMobjS;
const
  s = 'Routine CoefVariation : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRunS(A, nil, $213, R);
  Result := R.Vari;
end;

function Minimum(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Minimum : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  
  SSRunS(A, nil, $400, R);
  Result := R.Mn;
end;

function Maximum(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Maximum : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  
  SSRunS(A, nil, $800, R);
  Result := R.Mx;
end;

function Sum(const A: TVMobjS): TVMobjS;
const
  s = 'Routine Sum : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  
  SSRunS(A, nil, $2000000, R);
  Result := R.Sm;
end;

function Mean(const A, W: TVMobjS): TVMobjS;
const
  s = 'Routine Mean : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  SSRunS(A, W.DataPtr, $1, R);
  Result := R.Mean;
end;

function Variance(const A, W: TVMobjS): TVMobjS;
const
  s = 'Routine Variance : ';
var
  N, P: Integer;
  R: TSSS;
begin
  ShapeOfS(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  SSRunS(A, W.DataPtr, $13, R);
  Result := R.C2;
end;

function StdDev(const A: TVMobjS): TVMobjS;
var
  i: Integer;
begin
  Result := Variance(A);
  for i := 0 to Result.Cols - 1 do Result.DataPtr[i] := Sqrt(Result.DataPtr[i]);
end;

function StdDev(const A, W: TVMobjS): TVMobjS;
var
  i: Integer;
begin
  Result := Variance(A, W);
  for i := 0 to Result.Cols - 1 do Result.DataPtr[i] := Sqrt(Result.DataPtr[i]);
end;

function RawMoment(const A: TVMobjS; K: Integer): TVMobjS;
const
  s = 'Routine RawMoment : ';
var
  R: TSSS;
begin
  assert((K >= 1) and (K <= 4), s + 'K must be 1 to 4');
  SSRunS(A, nil, $F, R);
  case K of
    1: Result := R.Mean;
    2: Result := R.R2;
    3: Result := R.R3;
  else
    Result := R.R4;
  end;
end;

function CentralMoment(const A: TVMobjS; K: Integer): TVMobjS;
const
  s = 'Routine CentralMoment : ';
var
  N, P: Integer;
  R: TSSS;
begin
  assert((K >= 2) and (K <= 4), s + 'K must be 2 to 4');
  ShapeOfS(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  SSRunS(A, nil, $7F, R);
  case K of
    2: Result := R.C2;
    3: Result := R.C3;
  else
    Result := R.C4;
  end;
end;

function Quantiles(const A, Probs: TVMobjS): TVMobjS;
const
  s = 'Routine Quantiles : ';
var
  N, P, NQ, j, k: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
  Q: array of Single;
begin
  ShapeOfS(A, N, P);
  NQ := Probs.Rows*Probs.Cols;
  for k := 0 to NQ - 1 do
    assert((Probs.DataPtr[k] >= 0) and (Probs.DataPtr[k] <= 1), s + 'each probability must be in [0, 1]');
  SetLength(Q, NQ*P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslsSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vslsSSEditQuantiles(Task, @NQ, Probs.DataPtr, @Q[0], nil, nil), s);
  Chk(vslsSSCompute(Task, VSL_SS_QUANTS, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
  Result := TVMobjS.Create(NQ, P);
  for k := 0 to NQ - 1 do
    for j := 0 to P - 1 do Result.DataPtr[k*P + j] := Q[j*NQ + k];
end;
{$ELSE}
begin
  N := 0; P := 0; NQ := 0; j := 0; k := 0;
  if N + P + NQ + j + k = 0 then
    Result := SngOf(Quantiles(DblOf(A), DblOf(Probs)));
end;
{$ENDIF}

function Median(const A: TVMobjS): TVMobjS;
var
  Half: TVMobjS;
begin
  Half := TVMobjS.Create(1, 1);
  Half.DataPtr[0] := 0.5;
  Result := Quantiles(A, Half);
end;

function MedianAbsDev(const A: TVMobjS): TVMobjS;
const
  s = 'Routine MedianAbsDev : ';
var
  N, P: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
begin
  ShapeOfS(A, N, P);
  Result := TVMobjS.Create(1, P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslsSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_MDAD, Result.DataPtr), s);
  Chk(vslsSSCompute(Task, VSL_SS_MDAD, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
begin
  N := 0; P := 0;
  if N + P = 0 then
    Result := SngOf(MedianAbsDev(DblOf(A)));
end;
{$ENDIF}

function MeanAbsDev(const A: TVMobjS): TVMobjS;
const
  s = 'Routine MeanAbsDev : ';
var
  N, P: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St: Integer;
begin
  ShapeOfS(A, N, P);
  Result := TVMobjS.Create(1, P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslsSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vslsSSEditTask(Task, VSL_SS_ED_MNAD, Result.DataPtr), s);
  Chk(vslsSSCompute(Task, VSL_SS_MNAD, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
begin
  N := 0; P := 0;
  if N + P = 0 then
    Result := SngOf(MeanAbsDev(DblOf(A)));
end;
{$ENDIF}

{ Cov and Cor together: one pass gives both, and each public function
  keeps the one it wants. W = nil for no weights. }
procedure CovCorS(const A: TVMobjS; W: PSingle; out Cov, Cor: TVMobjS; const s: string);
var
  N, P, i: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  St, Full: Integer;
  Mu: TVMobjS;
begin
  ShapeOfS(A, N, P);
  assert(N >= 2, s + 'needs at least two observations');
  Mu := TVMobjS.Create(1, P);
  Cov := TVMobjS.Create(P, P);
  Cor := TVMobjS.Create(P, P);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Full := VSL_SS_MATRIX_STORAGE_FULL;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslsSSNewTask(@Task, @P, @N, @St, A.DataPtr, W, nil), s);
  Chk(vslsSSEditCovCor(Task, Mu.DataPtr, Cov.DataPtr, @Full, Cor.DataPtr, @Full), s);
  Chk(vslsSSCompute(Task, VSL_SS_MEAN or VSL_SS_COV or VSL_SS_COR, VSL_SS_METHOD_FAST), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
  //MKL leaves the variances on the correlation matrix's diagonal
  for i := 0 to P - 1 do Cor.DataPtr[i*P + i] := 1;
end;
{$ELSE}
  Ad, Wd, Cd, Rd: TVMobj;
begin
  N := 0; P := 0; i := 0;
  Ad := DblOf(A);
  if W = nil then
    CovCor(Ad, nil, Cd, Rd, s)
  else begin
    ShapeOf(Ad, N, P);
    Wd := TVMobj.Create(1, N);
    for i := 0 to N - 1 do Wd.DataPtr[i] := W[i];
    CovCor(Ad, Wd.DataPtr, Cd, Rd, s);
  end;
  Cov := SngOf(Cd);
  Cor := SngOf(Rd);
end;
{$ENDIF}

function Covariance(const A: TVMobjS): TVMobjS;
var
  Cor: TVMobjS;
begin
  CovCorS(A, nil, Result, Cor, 'Routine Covariance : ');
end;

function Covariance(const A, W: TVMobjS): TVMobjS;
const
  s = 'Routine Covariance : ';
var
  N, P: Integer;
  Cor: TVMobjS;
begin
  ShapeOfS(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  CovCorS(A, W.DataPtr, Result, Cor, s);
end;

function Correlation(const A: TVMobjS): TVMobjS;
var
  Cov: TVMobjS;
begin
  CovCorS(A, nil, Cov, Result, 'Routine Correlation : ');
end;

function Correlation(const A, W: TVMobjS): TVMobjS;
const
  s = 'Routine Correlation : ';
var
  N, P: Integer;
  Cov: TVMobjS;
begin
  ShapeOfS(A, N, P);
  assert(W.Rows*W.Cols = N, s + 'W must have one weight for each observation');
  CovCorS(A, W.DataPtr, Cov, Result, s);
end;

function RobustCovariance(const A: TVMobj; out RMean, RCov: TVMobj;
  Breakdown: Double; RejectionProb: Double): Integer;
const
  s = 'Routine RobustCovariance : ';
{$IFDEF USE_VSL}
var
  N, P, St, Full, NParams: Integer;
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  Params: array[0..3] of Double;
begin
  ShapeOf(A, N, P);
  assert(N > P, s + 'needs more observations than variables');
  assert((Breakdown > 0) and (Breakdown <= 0.5), s + 'Breakdown must be in (0, 0.5]');
  assert((RejectionProb > 0) and (RejectionProb < 1), s + 'RejectionProb must be in (0, 1)');
  RMean := TVMobj.Create(1, P);
  RCov := TVMobj.Create(P, P);
  Params[0] := Breakdown;
  Params[1] := RejectionProb;
  Params[2] := 1e-3;     //accuracy at which the iteration stops
  Params[3] := 50;       //and the most iterations it may take
  NParams := 4;
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Full := VSL_SS_MATRIX_STORAGE_FULL;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vsldSSEditRobustCovariance(Task, @Full, @NParams, @Params[0], RMean.DataPtr, RCov.DataPtr), s);
  Result := vsldSSCompute(Task, VSL_SS_ROBUST_COV, VSL_SS_METHOD_TBS);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
begin
  assert(False, s + 'needs MKL: there is no plain-Pascal body');
  RMean := TVMobj.Create(1, 1);
  RCov := TVMobj.Create(1, 1);
  Result := -1;
end;
{$ENDIF}

function Outliers(const A: TVMobj; Alpha: Double): TVMobjI;
const
  s = 'Routine Outliers : ';
{$IFDEF USE_VSL}
var
  N, P, St, NParams, i: Integer;
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  Params: array[0..2] of Double;
  W: array of Double;
begin
  ShapeOf(A, N, P);
  assert(N > P, s + 'needs more observations than variables');
  assert((Alpha > 0) and (Alpha < 1), s + 'Alpha must be in (0, 1)');
  Params[0] := VSL_SS_METHOD_BACON_MEDIAN_INIT;   //start from the observations nearest the medians
  Params[1] := Alpha/N;                            //the test's level for one observation, as BACON's authors recommend
  Params[2] := 0.005;                             //stop when the basic subset changes by less than this fraction
  NParams := 3;
  SetLength(W, N);
  St := VSL_SS_MATRIX_STORAGE_COLS;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldSSNewTask(@Task, @P, @N, @St, A.DataPtr, nil, nil), s);
  Chk(vsldSSEditOutliersDetection(Task, @NParams, @Params[0], @W[0]), s);
  Chk(vsldSSCompute(Task, VSL_SS_OUTLIERS, VSL_SS_METHOD_BACON), s);
  vslSSDeleteTask(@Task);
  FPUUnguard(OldMask);
  Result := TVMobjI.Create(N, 1);
  for i := 0 to N - 1 do Result.DataPtr[i] := Ord(W[i] = 0);   //MKL gives weight 0 to an outlier
end;
{$ELSE}
begin
  assert(False, s + 'needs MKL: there is no plain-Pascal body');
  Result := TVMobjI.Create(1, 1);
end;
{$ENDIF}

{ ------------------------------------------------ convolution and correlation }

{ The whole convolution: (ra+rb-1) x (ca+cb-1) }
function ConvFull_d(const A, B: TVMobj): TVMobj;
const
  s = 'Routine Conv : ';
var
  ra, ca, rb, cb, rz, cz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  xs, ys, zs: array[0..1] of Integer;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobj.Create(rz, cz);
  Task := nil;
  FPUGuard(OldMask);
  if ((ra = 1) and (rb = 1)) or ((ca = 1) and (cb = 1)) then begin
    Chk(vsldConvNewTask1D(@Task, VSL_CONV_MODE_AUTO, ra*ca, rb*cb, rz*cz), s);
    Chk(vsldConvExec1D(Task, A.DataPtr, 1, B.DataPtr, 1, Result.DataPtr, 1), s);
  end
  else begin
    //MKL's arrays run first index fastest; ours run column index fastest, so the shapes are (cols, rows)
    xs[0] := ca; xs[1] := ra; ys[0] := cb; ys[1] := rb; zs[0] := cz; zs[1] := rz;
    Chk(vsldConvNewTask(@Task, VSL_CONV_MODE_AUTO, 2, @xs[0], @ys[0], @zs[0]), s);
    //nil strides: unit steps. (An array of ones is not the same thing: it gave wrong answers.)
    Chk(vsldConvExec(Task, A.DataPtr, nil, B.DataPtr, nil, Result.DataPtr, nil), s);
  end;
  vslConvDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, k, l, zi: Integer;
  av, bv: Double;
  Z: PDouble;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobj.Create(rz, cz);
  Z := Result.DataPtr;
  for i := 0 to ra - 1 do
    for j := 0 to ca - 1 do begin
      av := A.DataPtr[i*ca + j];
      for k := 0 to rb - 1 do
        for l := 0 to cb - 1 do begin
          bv := B.DataPtr[k*cb + l];
          zi := (i + k)*cz + j + l;
          Z[zi] := Z[zi] + av*bv;
        end;
    end;
end;
{$ENDIF}

function Crop_d(const F: TVMobj; r0, c0, nr, nc: Integer): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(nr, nc);
  for i := 0 to nr - 1 do
    Move(F.DataPtr[(r0 + i)*F.Cols + c0], Result.DataPtr[i*nc], nc*SizeOf(Double));
end;

function Conv(const A, B: TVMobj; Mode: TVMConvMode): TVMobj;
const
  s = 'Routine Conv : ';
var
  Bv, F: TVMobj;
begin
  //two vectors convolve as vectors whichever way each lies; the result lies as A does
  if ((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1))
     and ((A.Rows = 1) <> (B.Rows = 1)) and (A.Rows*A.Cols > 1) and (B.Rows*B.Cols > 1) then begin
    Bv := TVMobj.Create(B.Cols, B.Rows);
    Move(B.DataPtr^, Bv.DataPtr^, B.Rows*B.Cols*SizeOf(Double));
  end
  else
    Bv := B;
  F := ConvFull_d(A, Bv);
  case Mode of
    cmFull: Result := F;
    cmSame: Result := Crop_d(F, Bv.Rows div 2, Bv.Cols div 2, A.Rows, A.Cols);
  else
    assert((A.Rows >= Bv.Rows) and (A.Cols >= Bv.Cols), s + 'cmValid needs B no larger than A in either direction');
    Result := Crop_d(F, Bv.Rows - 1, Bv.Cols - 1, A.Rows - Bv.Rows + 1, A.Cols - Bv.Cols + 1);
  end;
end;

function XCorr(const A, B: TVMobj): TVMobj;
const
  s = 'Routine XCorr : ';
var
  na, nb, nz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobj.Create(1, nz) else Result := TVMobj.Create(nz, 1);
  //MKL's z(k) = sum x(i) y(i+k), k from -(nx-1): x is B and y is A
  Task := nil;
  FPUGuard(OldMask);
  Chk(vsldCorrNewTask1D(@Task, VSL_CONV_MODE_AUTO, nb, na, nz), s);
  Chk(vsldCorrExec1D(Task, B.DataPtr, 1, A.DataPtr, 1, Result.DataPtr, 1), s);
  vslCorrDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, zi: Integer;
  av, bv: Double;
  Z: PDouble;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobj.Create(1, nz) else Result := TVMobj.Create(nz, 1);
  Z := Result.DataPtr;
  for i := 0 to na - 1 do begin
    av := A.DataPtr[i];
    for j := 0 to nb - 1 do begin
      bv := B.DataPtr[j];
      zi := i - j + nb - 1;
      Z[zi] := Z[zi] + av*bv;
    end;
  end;
end;
{$ENDIF}

{ The whole convolution: (ra+rb-1) x (ca+cb-1) }
function ConvFull_s(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine Conv : ';
var
  ra, ca, rb, cb, rz, cz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  xs, ys, zs: array[0..1] of Integer;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobjS.Create(rz, cz);
  Task := nil;
  FPUGuard(OldMask);
  if ((ra = 1) and (rb = 1)) or ((ca = 1) and (cb = 1)) then begin
    Chk(vslsConvNewTask1D(@Task, VSL_CONV_MODE_AUTO, ra*ca, rb*cb, rz*cz), s);
    Chk(vslsConvExec1D(Task, A.DataPtr, 1, B.DataPtr, 1, Result.DataPtr, 1), s);
  end
  else begin
    //MKL's arrays run first index fastest; ours run column index fastest, so the shapes are (cols, rows)
    xs[0] := ca; xs[1] := ra; ys[0] := cb; ys[1] := rb; zs[0] := cz; zs[1] := rz;
    Chk(vslsConvNewTask(@Task, VSL_CONV_MODE_AUTO, 2, @xs[0], @ys[0], @zs[0]), s);
    //nil strides: unit steps. (An array of ones is not the same thing: it gave wrong answers.)
    Chk(vslsConvExec(Task, A.DataPtr, nil, B.DataPtr, nil, Result.DataPtr, nil), s);
  end;
  vslConvDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, k, l, zi: Integer;
  av, bv: Single;
  Z: PSingle;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobjS.Create(rz, cz);
  Z := Result.DataPtr;
  for i := 0 to ra - 1 do
    for j := 0 to ca - 1 do begin
      av := A.DataPtr[i*ca + j];
      for k := 0 to rb - 1 do
        for l := 0 to cb - 1 do begin
          bv := B.DataPtr[k*cb + l];
          zi := (i + k)*cz + j + l;
          Z[zi] := Z[zi] + av*bv;
        end;
    end;
end;
{$ENDIF}

function Crop_s(const F: TVMobjS; r0, c0, nr, nc: Integer): TVMobjS;
var
  i: Integer;
begin
  Result := TVMobjS.Create(nr, nc);
  for i := 0 to nr - 1 do
    Move(F.DataPtr[(r0 + i)*F.Cols + c0], Result.DataPtr[i*nc], nc*SizeOf(Single));
end;

function Conv(const A, B: TVMobjS; Mode: TVMConvMode): TVMobjS;
const
  s = 'Routine Conv : ';
var
  Bv, F: TVMobjS;
begin
  //two vectors convolve as vectors whichever way each lies; the result lies as A does
  if ((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1))
     and ((A.Rows = 1) <> (B.Rows = 1)) and (A.Rows*A.Cols > 1) and (B.Rows*B.Cols > 1) then begin
    Bv := TVMobjS.Create(B.Cols, B.Rows);
    Move(B.DataPtr^, Bv.DataPtr^, B.Rows*B.Cols*SizeOf(Single));
  end
  else
    Bv := B;
  F := ConvFull_s(A, Bv);
  case Mode of
    cmFull: Result := F;
    cmSame: Result := Crop_s(F, Bv.Rows div 2, Bv.Cols div 2, A.Rows, A.Cols);
  else
    assert((A.Rows >= Bv.Rows) and (A.Cols >= Bv.Cols), s + 'cmValid needs B no larger than A in either direction');
    Result := Crop_s(F, Bv.Rows - 1, Bv.Cols - 1, A.Rows - Bv.Rows + 1, A.Cols - Bv.Cols + 1);
  end;
end;

function XCorr(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine XCorr : ';
var
  na, nb, nz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobjS.Create(1, nz) else Result := TVMobjS.Create(nz, 1);
  //MKL's z(k) = sum x(i) y(i+k), k from -(nx-1): x is B and y is A
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslsCorrNewTask1D(@Task, VSL_CONV_MODE_AUTO, nb, na, nz), s);
  Chk(vslsCorrExec1D(Task, B.DataPtr, 1, A.DataPtr, 1, Result.DataPtr, 1), s);
  vslCorrDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, zi: Integer;
  av, bv: Single;
  Z: PSingle;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobjS.Create(1, nz) else Result := TVMobjS.Create(nz, 1);
  Z := Result.DataPtr;
  for i := 0 to na - 1 do begin
    av := A.DataPtr[i];
    for j := 0 to nb - 1 do begin
      bv := B.DataPtr[j];
      zi := i - j + nb - 1;
      Z[zi] := Z[zi] + av*bv;
    end;
  end;
end;
{$ENDIF}

{ The whole convolution: (ra+rb-1) x (ca+cb-1) }
function ConvFull_z(const A, B: TVMobjZ): TVMobjZ;
const
  s = 'Routine Conv : ';
var
  ra, ca, rb, cb, rz, cz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  xs, ys, zs: array[0..1] of Integer;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobjZ.Create(rz, cz);
  Task := nil;
  FPUGuard(OldMask);
  if ((ra = 1) and (rb = 1)) or ((ca = 1) and (cb = 1)) then begin
    Chk(vslzConvNewTask1D(@Task, VSL_CONV_MODE_AUTO, ra*ca, rb*cb, rz*cz), s);
    Chk(vslzConvExec1D(Task, A.DataPtr, 1, B.DataPtr, 1, Result.DataPtr, 1), s);
  end
  else begin
    //MKL's arrays run first index fastest; ours run column index fastest, so the shapes are (cols, rows)
    xs[0] := ca; xs[1] := ra; ys[0] := cb; ys[1] := rb; zs[0] := cz; zs[1] := rz;
    Chk(vslzConvNewTask(@Task, VSL_CONV_MODE_AUTO, 2, @xs[0], @ys[0], @zs[0]), s);
    //nil strides: unit steps. (An array of ones is not the same thing: it gave wrong answers.)
    Chk(vslzConvExec(Task, A.DataPtr, nil, B.DataPtr, nil, Result.DataPtr, nil), s);
  end;
  vslConvDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, k, l, zi: Integer;
  av, bv: TComplex16;
  Z: PComplex16;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobjZ.Create(rz, cz);
  Z := Result.DataPtr;
  for i := 0 to ra - 1 do
    for j := 0 to ca - 1 do begin
      av := A.DataPtr[i*ca + j];
      for k := 0 to rb - 1 do
        for l := 0 to cb - 1 do begin
          bv := B.DataPtr[k*cb + l];
          zi := (i + k)*cz + j + l;
          Z[zi].re := Z[zi].re + av.re*bv.re - av.im*bv.im;
          Z[zi].im := Z[zi].im + av.re*bv.im + av.im*bv.re;
        end;
    end;
end;
{$ENDIF}

function Crop_z(const F: TVMobjZ; r0, c0, nr, nc: Integer): TVMobjZ;
var
  i: Integer;
begin
  Result := TVMobjZ.Create(nr, nc);
  for i := 0 to nr - 1 do
    Move(F.DataPtr[(r0 + i)*F.Cols + c0], Result.DataPtr[i*nc], nc*SizeOf(TComplex16));
end;

function Conv(const A, B: TVMobjZ; Mode: TVMConvMode): TVMobjZ;
const
  s = 'Routine Conv : ';
var
  Bv, F: TVMobjZ;
begin
  //two vectors convolve as vectors whichever way each lies; the result lies as A does
  if ((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1))
     and ((A.Rows = 1) <> (B.Rows = 1)) and (A.Rows*A.Cols > 1) and (B.Rows*B.Cols > 1) then begin
    Bv := TVMobjZ.Create(B.Cols, B.Rows);
    Move(B.DataPtr^, Bv.DataPtr^, B.Rows*B.Cols*SizeOf(TComplex16));
  end
  else
    Bv := B;
  F := ConvFull_z(A, Bv);
  case Mode of
    cmFull: Result := F;
    cmSame: Result := Crop_z(F, Bv.Rows div 2, Bv.Cols div 2, A.Rows, A.Cols);
  else
    assert((A.Rows >= Bv.Rows) and (A.Cols >= Bv.Cols), s + 'cmValid needs B no larger than A in either direction');
    Result := Crop_z(F, Bv.Rows - 1, Bv.Cols - 1, A.Rows - Bv.Rows + 1, A.Cols - Bv.Cols + 1);
  end;
end;

function XCorr(const A, B: TVMobjZ): TVMobjZ;
const
  s = 'Routine XCorr : ';
var
  na, nb, nz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  Bc: TVMobjZ;
  i: Integer;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobjZ.Create(1, nz) else Result := TVMobjZ.Create(nz, 1);
  //MKL's z(k) = sum x(i) y(i+k), k from -(nx-1): x is B and y is A
  //and MKL does not conjugate, so B is conjugated here first
  Bc := TVMobjZ.Create(B.Rows, B.Cols);
  for i := 0 to nb - 1 do begin
    Bc.DataPtr[i].re := B.DataPtr[i].re;
    Bc.DataPtr[i].im := -B.DataPtr[i].im;
  end;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslzCorrNewTask1D(@Task, VSL_CONV_MODE_AUTO, nb, na, nz), s);
  Chk(vslzCorrExec1D(Task, Bc.DataPtr, 1, A.DataPtr, 1, Result.DataPtr, 1), s);
  vslCorrDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, zi: Integer;
  av, bv: TComplex16;
  Z: PComplex16;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobjZ.Create(1, nz) else Result := TVMobjZ.Create(nz, 1);
  Z := Result.DataPtr;
  for i := 0 to na - 1 do begin
    av := A.DataPtr[i];
    for j := 0 to nb - 1 do begin
      bv := B.DataPtr[j];
      zi := i - j + nb - 1;
      Z[zi].re := Z[zi].re + av.re*bv.re + av.im*bv.im;
      Z[zi].im := Z[zi].im + av.im*bv.re - av.re*bv.im;
    end;
  end;
end;
{$ENDIF}

{ The whole convolution: (ra+rb-1) x (ca+cb-1) }
function ConvFull_c(const A, B: TVMobjC): TVMobjC;
const
  s = 'Routine Conv : ';
var
  ra, ca, rb, cb, rz, cz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  xs, ys, zs: array[0..1] of Integer;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobjC.Create(rz, cz);
  Task := nil;
  FPUGuard(OldMask);
  if ((ra = 1) and (rb = 1)) or ((ca = 1) and (cb = 1)) then begin
    Chk(vslcConvNewTask1D(@Task, VSL_CONV_MODE_AUTO, ra*ca, rb*cb, rz*cz), s);
    Chk(vslcConvExec1D(Task, A.DataPtr, 1, B.DataPtr, 1, Result.DataPtr, 1), s);
  end
  else begin
    //MKL's arrays run first index fastest; ours run column index fastest, so the shapes are (cols, rows)
    xs[0] := ca; xs[1] := ra; ys[0] := cb; ys[1] := rb; zs[0] := cz; zs[1] := rz;
    Chk(vslcConvNewTask(@Task, VSL_CONV_MODE_AUTO, 2, @xs[0], @ys[0], @zs[0]), s);
    //nil strides: unit steps. (An array of ones is not the same thing: it gave wrong answers.)
    Chk(vslcConvExec(Task, A.DataPtr, nil, B.DataPtr, nil, Result.DataPtr, nil), s);
  end;
  vslConvDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, k, l, zi: Integer;
  av, bv: TComplex8;
  Z: PComplex8;
begin
  ra := A.Rows; ca := A.Cols; rb := B.Rows; cb := B.Cols;
  rz := ra + rb - 1; cz := ca + cb - 1;
  Result := TVMobjC.Create(rz, cz);
  Z := Result.DataPtr;
  for i := 0 to ra - 1 do
    for j := 0 to ca - 1 do begin
      av := A.DataPtr[i*ca + j];
      for k := 0 to rb - 1 do
        for l := 0 to cb - 1 do begin
          bv := B.DataPtr[k*cb + l];
          zi := (i + k)*cz + j + l;
          Z[zi].re := Z[zi].re + av.re*bv.re - av.im*bv.im;
          Z[zi].im := Z[zi].im + av.re*bv.im + av.im*bv.re;
        end;
    end;
end;
{$ENDIF}

function Crop_c(const F: TVMobjC; r0, c0, nr, nc: Integer): TVMobjC;
var
  i: Integer;
begin
  Result := TVMobjC.Create(nr, nc);
  for i := 0 to nr - 1 do
    Move(F.DataPtr[(r0 + i)*F.Cols + c0], Result.DataPtr[i*nc], nc*SizeOf(TComplex8));
end;

function Conv(const A, B: TVMobjC; Mode: TVMConvMode): TVMobjC;
const
  s = 'Routine Conv : ';
var
  Bv, F: TVMobjC;
begin
  //two vectors convolve as vectors whichever way each lies; the result lies as A does
  if ((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1))
     and ((A.Rows = 1) <> (B.Rows = 1)) and (A.Rows*A.Cols > 1) and (B.Rows*B.Cols > 1) then begin
    Bv := TVMobjC.Create(B.Cols, B.Rows);
    Move(B.DataPtr^, Bv.DataPtr^, B.Rows*B.Cols*SizeOf(TComplex8));
  end
  else
    Bv := B;
  F := ConvFull_c(A, Bv);
  case Mode of
    cmFull: Result := F;
    cmSame: Result := Crop_c(F, Bv.Rows div 2, Bv.Cols div 2, A.Rows, A.Cols);
  else
    assert((A.Rows >= Bv.Rows) and (A.Cols >= Bv.Cols), s + 'cmValid needs B no larger than A in either direction');
    Result := Crop_c(F, Bv.Rows - 1, Bv.Cols - 1, A.Rows - Bv.Rows + 1, A.Cols - Bv.Cols + 1);
  end;
end;

function XCorr(const A, B: TVMobjC): TVMobjC;
const
  s = 'Routine XCorr : ';
var
  na, nb, nz: Integer;
{$IFDEF USE_VSL}
  Task: Pointer;
  OldMask: TFPUExceptionMask;
  Bc: TVMobjC;
  i: Integer;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobjC.Create(1, nz) else Result := TVMobjC.Create(nz, 1);
  //MKL's z(k) = sum x(i) y(i+k), k from -(nx-1): x is B and y is A
  //and MKL does not conjugate, so B is conjugated here first
  Bc := TVMobjC.Create(B.Rows, B.Cols);
  for i := 0 to nb - 1 do begin
    Bc.DataPtr[i].re := B.DataPtr[i].re;
    Bc.DataPtr[i].im := -B.DataPtr[i].im;
  end;
  Task := nil;
  FPUGuard(OldMask);
  Chk(vslcCorrNewTask1D(@Task, VSL_CONV_MODE_AUTO, nb, na, nz), s);
  Chk(vslcCorrExec1D(Task, Bc.DataPtr, 1, A.DataPtr, 1, Result.DataPtr, 1), s);
  vslCorrDeleteTask(@Task);
  FPUUnguard(OldMask);
end;
{$ELSE}
  i, j, zi: Integer;
  av, bv: TComplex8;
  Z: PComplex8;
begin
  assert(((A.Rows = 1) or (A.Cols = 1)) and ((B.Rows = 1) or (B.Cols = 1)), s + 'A and B must be vectors');
  na := A.Rows*A.Cols; nb := B.Rows*B.Cols; nz := na + nb - 1;
  if A.Rows = 1 then Result := TVMobjC.Create(1, nz) else Result := TVMobjC.Create(nz, 1);
  Z := Result.DataPtr;
  for i := 0 to na - 1 do begin
    av := A.DataPtr[i];
    for j := 0 to nb - 1 do begin
      bv := B.DataPtr[j];
      zi := i - j + nb - 1;
      Z[zi].re := Z[zi].re + av.re*bv.re + av.im*bv.im;
      Z[zi].im := Z[zi].im + av.im*bv.re - av.re*bv.im;
    end;
  end;
end;
{$ENDIF}

{$IFDEF USE_VSL}
  {$IFDEF WINDOWS}
initialization
  LoadVSLFunctions;
  {$ENDIF}
{$ENDIF}

end.
