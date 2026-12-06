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

unit newVMstats;

{*******************************************************************************

     newVMstats - statistical models over newVM's double-precision
     TVMobj and newVMData's TVMDataTable.

     MODELS
       FitLM     linear model (least squares, optional weights)
       FitGLM    generalised linear model: Gaussian, binomial, Poisson
                 or gamma family, identity/log/logit/inverse link, by
                 iteratively reweighted least squares
       FitGAM    generalised additive model: any mix of linear terms,
                 factors and penalised smooths s(x), smoothness chosen
                 automatically
       FitLoess  local regression smoother (one predictor), degree 0-2,
                 tricube weights, optional robustness iterations

     FitLM/FitGLM/FitGAM take a table and a formula,
         'y ~ x1 + group + s(x2) + s(x3, k=15)'
     where a categorical column becomes treatment-coded indicators
     (first level the reference), s() is a smooth (FitGAM only), '.'
     means every other column, and '- 1' or '+ 0' drops the intercept.
     'a:b' is the interaction of two or more columns (products of
     their design columns), and 'a*b' is short for 'a + b + a:b'.
     '^' is not supported.
     One of the columns of an interaction may be a smooth (FitGAM):
     's(x):g' with a factor g is a separate smooth of x for each level
     of g, each with its own smoothing parameter, and 's(x):z' with a
     continuous z is z times a smooth of x (a coefficient of z that
     varies with x). Every such smooth is centred, so the model wants
     the plain term beside it: 'g + s(x):g', 'z + s(x):z'. With s(x)
     itself in the model, as 's(x)*g' gives, the levels after the
     first get a smooth each, of the difference from s(x).
     A factor in an interaction is treatment-coded when the term
     without it is also in the model, and has a column for every
     level otherwise (R's rule), so 'g + g:x' is a slope for each
     group and 'g*x' a slope and its differences. Rows with a missing
     value in any variable used are dropped (TVMModel.NDropped). Each
     also has a matrix overload taking X (N,P) and Y (N,1).

     All three return a TVMModel: coefficients with standard errors
     and tests, fitted values, leverage, deviance, AIC and so on, plus
     Summary (an R-style printout), Residuals, CooksDistance and
     Predict. A GAM's smooths are read with SmoothCurve.

     HOW THE FITS ARE DONE
       One engine does all three. Each IRLS step is a Householder QR
       of sqrt(W) X - not the normal equations, so the conditioning is
       that of X rather than X'X. Where the build has LAPACK and BLAS
       (HAVE_LAPACKE and HAVE_BLAS) the QR is LAPACKE_dgeqrf/dormqr
       and the matrix products behind the leverages, covariance and
       standard errors are BLAS; everywhere else, or with
       StatsUseLibraries False, the same steps run in plain Pascal.
       The two agree to rounding; newVMstatsbench.lpr times them.
       A smooth s(x) is a cubic B-spline basis on K equally spaced
       knots with a second-difference penalty on the coefficients (a
       P-spline, Eilers & Marx 1996), constrained to sum to zero over
       the data so it is identifiable beside the intercept. The
       penalty enters as extra rows of the QR. The smoothing
       parameters are found by the generalised Fellner-Schall
       iteration (Wood & Fasiolo 2017), which maximises the restricted
       marginal likelihood, one update per IRLS step. Standard errors
       of a GAM are from the Bayesian covariance matrix. The tests of
       smooth terms are approximate (a Wald statistic on a
       rank-truncated inverse) and should be read as a guide.
       A smooth is held constant outside the range of the data it was
       fitted to.

     DIAGNOSTICS - the numbers behind the usual modelling plots:
     QQNormal/QQLine, Histogram, Residuals (response, Pearson,
     deviance, working, standardised), TVMModel.Leverage and
     CooksDistance. Drawing them is Graphs/uVMStatPlots.pas, kept
     apart so that this unit needs no LCL or OpenGL and can be used
     from a console program.

     TESTING A MODEL ON DATA IT HAS NOT SEEN: split the table with
     TVMDataTable.TrainTestSplit, fit to the training rows, and give
     the model and the test rows to EvaluateModel. The TVMEvaluation
     it returns has the errors of the predictions (bias, mean absolute
     and root mean square error, R-squared, deviance) and, for a 0/1
     outcome, the area under the ROC curve with its interval, the
     Brier score, the calibration intercept and slope, the
     Hosmer-Lemeshow table and test, and the 2 x 2 table with
     sensitivity, specificity, predictive values, precision, recall
     and F1 at a threshold, for each class and as macro and weighted
     averages.
     Summary prints one; EvaluationTable sets several side by side
     (training against test, or one model against another).

     ALSO: sample statistics (SampleMean .. SampleCor, NaN skipped) and
     the normal, t, chi-squared and F distributions.

     ERRORS: shape errors assert, as everywhere in newVM. Anything that
     depends on the data (a rank-deficient design, a response outside
     the family's range, a malformed formula) raises EVMStats.

*******************************************************************************}

{$mode Delphi}{$H+}
{$POINTERMATH ON}
{$I newVMConfig.inc}
{$IF DEFINED(HAVE_LAPACKE) AND DEFINED(HAVE_BLAS)}{$DEFINE STATS_LIB}{$ENDIF}

interface

uses
  Classes, SysUtils, Math, newVM, newVMI, newVMData;

type
  EVMStats = class(Exception);

  TVMFamily = (famGaussian, famBinomial, famPoisson, famGamma);
  { lnkDefault is identity, logit, log and log for the four families }
  TVMLink = (lnkDefault, lnkIdentity, lnkLog, lnkLogit, lnkInverse);
  TVMModelKind = (mkLM, mkGLM, mkGAM);
  TVMResidualType = (rtResponse, rtPearson, rtDeviance, rtWorking, rtStandardized);
  TVMTermKind = (tkIntercept, tkLinear, tkFactor, tkSmooth, tkInteraction);

  { One term of a fitted model: which coefficients are its own, and what
    is needed to rebuild its design columns for new data }
  TVMTerm = record
    Kind: TVMTermKind;
    Name: string;              //the variable; '(Intercept)' for the intercept
    FirstCol, NCols: Integer;  //its coefficients are FirstCol .. FirstCol+NCols-1
    Levels: TVMStringArray;    //factor: every level seen, reference included
    FirstLevel: Integer;       //factor: the first level that has a column (1 = treatment coding)
    Vars: TVMStringArray;      //interaction: its variables; the first varies fastest over the columns.
                               //smooth in an interaction: the other variables
    VarLevel: TVMIntArray;     //smooth in an interaction: per factor, the level this smooth is for
    ByName: string;            //smooth in an interaction: what multiplies it, e.g. 'gb'; else ''
    ByData: TVMobj;            //smooth in an interaction: that multiplier, (N,1)
    VarIsFactor: array of Boolean;        //interaction: per variable
    VarLevels: array of TVMStringArray;   //interaction: a factor's levels, as Levels
    VarFirstLevel: TVMIntArray;           //interaction: a factor's FirstLevel
    K: Integer;                //smooth: basis size before the constraint (NCols = K-1)
    XMin, XMax: Double;        //smooth: range of the data
    HouseV: TVector;           //smooth: Householder vector of the sum-to-zero constraint
    XData: TVMobj;             //smooth: the covariate, (N,1)
    Lambda: Double;            //smooth: smoothing parameter (on the scaled penalty)
    EDF: Double;               //smooth: effective degrees of freedom
    RefDF: Double;             //smooth: rank used for its test
    Stat, PValue: Double;      //smooth: chi-squared or F statistic and its p-value
  end;

  { TVMModel - a fitted LM, GLM or GAM }

  TVMModel = record
    Kind: TVMModelKind;
    Family: TVMFamily;
    Link: TVMLink;
    Formula, Response: string;
    N, P: Integer;             //observations used, coefficients
    NDropped: Integer;         //rows left out for a missing value
    HasIntercept: Boolean;
    Terms: array of TVMTerm;
    CoefNames: TVMStringArray;
    Coef, StdErr, Stat, PValue: TVMobj;   //(P,1); Stat is t or z
    Cov: TVMobj;               //(P,P) covariance of the coefficients
    Y, Weights: TVMobj;        //(N,1) response and prior weights
    Fitted, LinPred: TVMobj;   //(N,1) mean and linear predictor
    Leverage: TVMobj;          //(N,1) diagonal of the hat matrix
    EDF: Double;               //effective number of parameters (= P unless a GAM)
    DFResidual: Double;        //N - EDF
    Scale: Double;             //dispersion; the residual variance for Gaussian
    ScaleKnown: Boolean;       //binomial and Poisson: fixed at 1
    Deviance, NullDeviance: Double;
    RSquared, AdjRSquared: Double;  //Gaussian: R^2; otherwise deviance explained
    FStat, FPValue: Double;    //LM only: overall F test
    LogLik, AIC, BIC, GCV: Double;
    Iterations: Integer;
    Converged: Boolean;
  end;

  { TVMLoess - a fitted local regression }

  TVMLoess = record
    Span: Double;
    Degree, RobustIters, N: Integer;
    X, Y, Fitted, Residuals: TVMobj;  //(N,1), in the order given
    StdErr: TVMobj;            //(N,1) standard error of each fitted value
    RobustWeights: TVMobj;     //(N,1), all 1 without robustness iterations
    ENP: Double;               //equivalent number of parameters, trace of the smoother
    DFResidual: Double;        //N - 2 tr(L) + tr(L L')
    Sigma: Double;             //residual standard error
    SX, SY, SW: TVector;       //the data sorted by X, for Predict
  end;

{ ---- Models --------------------------------------------------------------- }

function FitLM(const T: TVMDataTable; const Formula: string;
  const WeightsCol: string = ''): TVMModel; overload;
function FitLM(const X, Y: TVMobj; Intercept: Boolean = True): TVMModel; overload;

function FitGLM(const T: TVMDataTable; const Formula: string; Family: TVMFamily;
  Link: TVMLink = lnkDefault; const WeightsCol: string = ''): TVMModel; overload;
function FitGLM(const X, Y: TVMobj; Family: TVMFamily; Link: TVMLink = lnkDefault;
  Intercept: Boolean = True): TVMModel; overload;

function FitGAM(const T: TVMDataTable; const Formula: string;
  Family: TVMFamily = famGaussian; Link: TVMLink = lnkDefault;
  const WeightsCol: string = ''): TVMModel; overload;
{ Every column of X as a smooth with K basis functions }
function FitGAM(const X, Y: TVMobj; K: Integer = 10; Family: TVMFamily = famGaussian;
  Link: TVMLink = lnkDefault): TVMModel; overload;

function FitLoess(const X, Y: TVMobj; Span: Double = 0.75; Degree: Integer = 2;
  RobustIters: Integer = 0): TVMLoess; overload;
function FitLoess(const T: TVMDataTable; const YName, XName: string;
  Span: Double = 0.75; Degree: Integer = 2; RobustIters: Integer = 0): TVMLoess; overload;

{ ---- Using a fitted model ------------------------------------------------- }

{ An R-style printout. The caller frees it. }
function Summary(const M: TVMModel): TStringList; overload;
function Summary(const L: TVMLoess): TStringList; overload;

{ (N,1). Standardised = deviance residual / sqrt(Scale (1 - leverage)). }
function Residuals(const M: TVMModel; Kind: TVMResidualType = rtResponse): TVMobj;
function CooksDistance(const M: TVMModel): TVMobj;

{ Predictions for the rows of T, (RowCount,1), on the response scale or
  that of the linear predictor. A row with a missing value, or a factor
  level the model never saw, gives NaN. SE is the standard error. }
function Predict(const M: TVMModel; const T: TVMDataTable;
  OnResponseScale: Boolean = True): TVMobj; overload;
function Predict(const M: TVMModel; const T: TVMDataTable; out SE: TVMobj;
  OnResponseScale: Boolean = True): TVMobj; overload;
{ For a model fitted with a matrix overload: X has the same columns }
function Predict(const M: TVMModel; const X: TVMobj;
  OnResponseScale: Boolean = True): TVMobj; overload;

function Predict(const L: TVMLoess; const X0: TVMobj): TVMobj; overload;
function Predict(const L: TVMLoess; const X0: TVMobj; out SE: TVMobj): TVMobj; overload;

{ Smooth terms of a GAM, numbered from 0 in formula order }
function SmoothCount(const M: TVMModel): Integer;
function SmoothName(const M: TVMModel; Index: Integer): string;    //its covariate
function SmoothLabel(const M: TVMModel; Index: Integer): string; overload;  //'s(x)' or 's(x):gb'
function SmoothLabel(const Trm: TVMTerm): string; overload;
function SmoothTerm(const M: TVMModel; Index: Integer): TVMTerm;
{ The smooth's estimated effect (centred on zero, on the scale of the
  linear predictor) at NPoints evenly spaced values across its data,
  with its standard error; all (NPoints,1) }
procedure SmoothCurve(const M: TVMModel; Index: Integer; NPoints: Integer;
  out X, Fit, SE: TVMobj);
{ The same at the values in XValues (any shape; Fit and SE are (n,1)),
  for instance at each observation. A value outside the data the smooth
  was fitted to gets the smooth's value at the nearer end. }
procedure SmoothAtValues(const M: TVMModel; Index: Integer; const XValues: TVMobj;
  out Fit, SE: TVMobj);
{ The smooth's effect at each observation plus the working residual,
  against the covariate - the points drawn on a partial-effect plot }
procedure SmoothPartialResiduals(const M: TVMModel; Index: Integer;
  out X, PartialResid: TVMobj);

{ ---- Testing a model on other data ---------------------------------------- }

type
  { How well a set of predictions matched what was observed }
  TVMEvaluation = record
    Family: TVMFamily;
    InSample: Boolean;         //the rows are the ones the model was fitted to
    N: Integer;                //rows used
    NDropped: Integer;         //rows left out: no prediction, or no observed value
    Observed, Predicted: TVMobj;   //(N,1), the rows used
    MeanObserved, MeanPredicted: Double;
    Bias: Double;              //mean of predicted - observed
    MAE, MSE, RMSE: Double;    //mean absolute, mean square and root mean square error
    RSquared: Double;          //1 - SSE / (sum of squares of Observed about its own mean)
    Correlation: Double;       //of Observed with Predicted
    Deviance: Double;          //the family's deviance of Observed about Predicted
    MeanDeviance: Double;      //Deviance / N; binomial: twice the log loss

    { What follows is filled for the binomial family with a 0/1 outcome
      (IsBinary), and is NaN or empty otherwise }
    IsBinary: Boolean;
    NEvents: Integer;          //observed 1s
    AUC: Double;               //area under the ROC curve
    AUCStdErr, AUCLower, AUCUpper: Double;   //Hanley & McNeil (1982); 95 % interval
    Brier: Double;             //mean (predicted - observed)^2, = MSE
    LogLoss: Double;           //-mean log-likelihood
    { Logistic regression of the outcome on the logit of the prediction:
      0 and 1 for a calibrated model. A slope under 1 says the
      predictions are too extreme - the mark of an overfitted model. }
    CalIntercept, CalSlope: Double;
    { Rows in CalGroups groups of equal size by predicted probability:
      the number in each, the mean prediction and the observed rate }
    CalGroups: Integer;
    CalN, CalPredicted, CalObserved: TVMobj;   //(CalGroups,1)
    { Hosmer-Lemeshow: chi-squared on CalGroups degrees of freedom for
      new data, CalGroups - 2 for the data the model was fitted to }
    HLStat, HLDF, HLPValue: Double;
    { Calling a prediction >= Threshold a 1 }
    Threshold: Double;
    TP, FP, TN, FN: Integer;
    Accuracy, Sensitivity, Specificity: Double;
    PPV, NPV: Double;          //positive and negative predictive value
    { Precision is PPV and Recall is Sensitivity under their other
      names; F1 is their harmonic mean, 2 TP / (2 TP + FP + FN) }
    Precision, Recall: Double;
    F1, BalancedAccuracy: Double;
    { The same three for class 0, taking a 0 as the thing to be found:
      Precision0 is NPV and Recall0 is Specificity }
    Precision0, Recall0, F10: Double;
    { The two classes' figures averaged, as scikit-learn's
      classification_report gives them: Macro is the plain mean of the
      two, Weighted weights each class by its number of rows (weighted
      recall is therefore the accuracy). A class's figure that cannot be
      worked out (nothing predicted in it) counts as 0 in the averages. }
    MacroPrecision, MacroRecall, MacroF1: Double;
    WeightedPrecision, WeightedRecall, WeightedF1: Double;
  end;

{ Predicted against Observed, both vectors of the same length; a row
  with NaN in either is left out. Family picks the deviance. For a
  binomial model Predicted is the probability of a 1. }
function EvaluatePredictions(const Observed, Predicted: TVMobj;
  Family: TVMFamily = famGaussian; Threshold: Double = 0.5;
  CalGroups: Integer = 10): TVMEvaluation;
{ M's predictions for the rows of Test against Test's own response
  column. Prior weights are not used. A two-level categorical response
  must have its levels in the order the model was fitted with, as the
  two halves of a TrainTestSplit do. }
function EvaluateModel(const M: TVMModel; const Test: TVMDataTable;
  Threshold: Double = 0.5; CalGroups: Integer = 10): TVMEvaluation; overload;
{ For a model fitted with a matrix overload: X as fitted, Y (N,1) }
function EvaluateModel(const M: TVMModel; const X, Y: TVMobj;
  Threshold: Double = 0.5; CalGroups: Integer = 10): TVMEvaluation; overload;
{ On the rows the model was fitted to - its apparent performance, which
  flatters it; set it beside the test rows' with EvaluationTable }
function EvaluateModel(const M: TVMModel; Threshold: Double = 0.5;
  CalGroups: Integer = 10): TVMEvaluation; overload;

{ A printout of one evaluation, and several side by side, a column each
  under Names. The caller frees them. }
function Summary(const E: TVMEvaluation): TStringList; overload;
function EvaluationTable(const Evals: array of TVMEvaluation;
  const Names: array of string): TStringList;

{ The threshold on Score at which sensitivity + specificity is greatest
  (Youden's index), calling a score >= threshold a 1. Choose it on the
  training rows and pass it to EvaluateModel for the test rows. }
function YoudenThreshold(const Score, Outcome: TVMobj): Double; overload;
function YoudenThreshold(const M: TVMModel): Double; overload;

{ ---- Diagnostic plot data ------------------------------------------------- }

{ Normal Q-Q: the sorted sample against standard normal quantiles at R's
  ppoints plotting positions; both (n,1), NaN skipped }
procedure QQNormal(const V: TVMobj; out Theoretical, Sample: TVMobj);
{ The line through the first and third quartiles of a Q-Q plot (R's qqline) }
procedure QQLine(const Theoretical, Sample: TVMobj; out Intercept, Slope: Double);
{ Counts in Bins equal bins over the range of V; Bins = 0 picks the
  number by the Freedman-Diaconis rule. Centres and Counts are (Bins,1). }
procedure Histogram(const V: TVMobj; Bins: Integer; out Centres, Counts: TVMobj;
  out BinWidth: Double);

{ Receiver operating characteristic of a score against a 0/1 outcome:
  the false and true positive rates as the threshold falls through
  every distinct score, from (0,0) to (1,1), and the area under the
  curve as the result. For a binomial model, ROCCurve(M, ...) uses its
  fitted probabilities. }
function ROCCurve(const Score, Outcome: TVMobj; out FPR, TPR: TVMobj): Double; overload;
function ROCCurve(const M: TVMModel; out FPR, TPR: TVMobj): Double; overload;

{ ---- Sample statistics (V any shape; NaN skipped) ------------------------- }

function SampleMean(const V: TVMobj): Double;
function SampleVariance(const V: TVMobj): Double;   //divisor n-1
function SampleStdDev(const V: TVMobj): Double;
function SampleMedian(const V: TVMobj): Double;
function SampleQuantile(const V: TVMobj; Prob: Double): Double;  //R's type 7
function SortValues(const V: TVMobj): TVMobj;       //(n,1) ascending, NaN dropped
{ Covariance and correlation matrices of the columns of A (N,P) -> (P,P) }
function SampleCov(const A: TVMobj): TVMobj;
function SampleCor(const A: TVMobj): TVMobj;

{ ---- Distributions -------------------------------------------------------- }

function LnGamma(X: Double): Double;
function GammaP(A, X: Double): Double;       //regularised lower incomplete gamma
function BetaInc(A, B, X: Double): Double;   //regularised incomplete beta I_x(a,b)
function NormalPDF(X: Double): Double;
function NormalCDF(X: Double): Double;
function NormalQuantile(Prob: Double): Double;
function StudentTCDF(T, DF: Double): Double;
function StudentTQuantile(Prob, DF: Double): Double;
function ChiSqCDF(X, DF: Double): Double;
function FDistCDF(F, DF1, DF2: Double): Double;
{ Upper tails, computed directly so small p-values keep their accuracy }
function StudentTTwoSidedP(T, DF: Double): Double;
function NormalTwoSidedP(Z: Double): Double;
function ChiSqUpperP(X, DF: Double): Double;
function FDistUpperP(F, DF1, DF2: Double): Double;

function FamilyName(Family: TVMFamily): string;
function LinkName(Link: TVMLink): string;

{ The fitting engine's dense linear algebra - the QR of the weighted
  design, the triangular inverse and the matrix products behind the
  leverages, covariance and standard errors, and the Cholesky and
  eigen-decomposition of the smooth-term tests - goes through LAPACK and
  BLAS where this build has both (HAVE_LAPACKE and HAVE_BLAS in
  newVMConfig.inc) and the program has called InitializeCBLAS. Set this
  False for the plain-Pascal routines, which every other build uses
  anyway. The two agree to rounding. StatsLibrariesInUse reports which
  a fit made now would use. }
var
  StatsUseLibraries: Boolean = True;
function StatsLibrariesInUse: Boolean;

implementation

{$IFDEF STATS_LIB}
uses
  cblas, OneAPI;
{$ENDIF}

const
  UnitName_ = 'newVMstats : ';
  LambdaMin = 1e-8;
  LambdaMax = 1e8;

type
  TFormulaTerm = record
    IsSmooth: Boolean;
    Name: string;              //the column; 'a:b' for an interaction
    K: Integer;
    Vars: TVMStringArray;      //the columns: one, or several for an interaction
    SVar: Integer;             //which of Vars is the smooth; -1 if none
  end;
  TFormulaTerms = array of TFormulaTerm;
  TFormulaPart = record
    Name: string;
    Smooth: Boolean;
    K: Integer;
  end;
  TFormulaParts = array of TFormulaPart;

  TPenBlock = record
    TermIdx: Integer;
    First, NCols, NRows, Rank: Integer;
    D: TVector;          //NRows x NCols, row-major: the penalty is |D beta|^2
    Lambda: Double;
  end;
  TPenBlocks = array of TPenBlock;

  TBoolArray = array of Boolean;

{ ---- small helpers -------------------------------------------------------- }

{ Math.Max and Math.Min pick their SINGLE overloads when one argument is a
  Double and the other a literal a Single holds exactly (0, 1, 3.5), and
  the result then carries seven digits. These cannot. }
function MaxD(A, B: Double): Double; inline;
begin
  if A > B then Result := A else Result := B;
end;

function MinD(A, B: Double): Double; inline;
begin
  if A < B then Result := A else Result := B;
end;

function VecLen(const V: TVMobj): Integer;
begin
  Result := V.Rows * V.Cols;
end;

function ToArray(const V: TVMobj): TVector;
var
  i, n: Integer;
  P: PDouble;
begin
  n := VecLen(V);
  SetLength(Result, n);
  if n = 0 then Exit;
  P := V.DataPtr;
  for i := 0 to n - 1 do Result[i] := P[i];
end;

function ToColumn(const A: TVector): TVMobj;
var
  i: Integer;
  P: PDouble;
begin
  Result := TVMobj.Create(Length(A), 1);
  P := Result.DataPtr;
  for i := 0 to High(A) do P[i] := A[i];
end;

{ The values of V without NaN, ascending }
function SortedClean(const V: TVMobj): TVector;
var
  Src: TVector;
  i, n: Integer;

  procedure QSort(L, R: Integer);
  var
    a, b: Integer;
    Piv, Tmp: Double;
  begin
    while L < R do begin
      a := L; b := R;
      Piv := Result[(L + R) div 2];
      repeat
        while Result[a] < Piv do Inc(a);
        while Result[b] > Piv do Dec(b);
        if a <= b then begin
          Tmp := Result[a]; Result[a] := Result[b]; Result[b] := Tmp;
          Inc(a); Dec(b);
        end;
      until a > b;
      if b - L < R - a then begin
        QSort(L, b);
        L := a;
      end else begin
        QSort(a, R);
        R := b;
      end;
    end;
  end;

begin
  Src := ToArray(V);
  SetLength(Result, Length(Src));
  n := 0;
  for i := 0 to High(Src) do
    if not IsNan(Src[i]) then begin
      Result[n] := Src[i];
      Inc(n);
    end;
  SetLength(Result, n);
  if n > 1 then QSort(0, n - 1);
end;

function QuantileSorted(const S: TVector; Prob: Double): Double;
var
  H: Double;
  Lo: Integer;
begin
  if Length(S) = 0 then Exit(NaN);
  H := (Length(S) - 1) * Prob;
  Lo := Trunc(H);
  if Lo >= High(S) then Exit(S[High(S)]);
  Result := S[Lo] + (H - Lo) * (S[Lo + 1] - S[Lo]);
end;

{ ---- distributions -------------------------------------------------------- }

function LnGamma(X: Double): Double;
const
  G = 7.0;
  C: array[0..8] of Double = (
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7);
var
  i: Integer;
  A, T: Double;
begin
  if X < 0.5 then
    //reflection
    Exit(Ln(Pi / Abs(System.Sin(Pi * X))) - LnGamma(1 - X));
  X := X - 1;
  A := C[0];
  T := X + G + 0.5;
  for i := 1 to 8 do A := A + C[i] / (X + i);
  Result := 0.5 * Ln(2 * Pi) + (X + 0.5) * Ln(T) - T + Ln(A);
end;

function GammaQ(A, X: Double): Double; forward;

function GammaP(A, X: Double): Double;
var
  Sum, Del, AP: Double;
  n: Integer;
begin
  if (X <= 0) or (A <= 0) then Exit(0);
  if X >= A + 1 then Exit(1 - GammaQ(A, X));
  AP := A;
  Del := 1 / A;
  Sum := Del;
  for n := 1 to 2000 do begin
    AP := AP + 1;
    Del := Del * X / AP;
    Sum := Sum + Del;
    if Abs(Del) < Abs(Sum) * 1e-16 then Break;
  end;
  Result := Sum * System.Exp(-X + A * Ln(X) - LnGamma(A));
end;

function GammaQ(A, X: Double): Double;
const
  FPMin = 1e-300;
var
  B, C, D, H, An, Del: Double;
  i: Integer;
begin
  if (X <= 0) or (A <= 0) then Exit(1);
  if X < A + 1 then Exit(1 - GammaP(A, X));
  //modified Lentz continued fraction
  B := X + 1 - A;
  C := 1 / FPMin;
  D := 1 / B;
  H := D;
  for i := 1 to 2000 do begin
    An := -i * (i - A);
    B := B + 2;
    D := An * D + B;
    if Abs(D) < FPMin then D := FPMin;
    C := B + An / C;
    if Abs(C) < FPMin then C := FPMin;
    D := 1 / D;
    Del := D * C;
    H := H * Del;
    if Abs(Del - 1) < 1e-16 then Break;
  end;
  Result := System.Exp(-X + A * Ln(X) - LnGamma(A)) * H;
end;

function BetaCF(A, B, X: Double): Double;
const
  FPMin = 1e-300;
var
  m: Integer;
  AA, C, D, Del, H, QAB, QAM, QAP: Double;
begin
  QAB := A + B;
  QAP := A + 1;
  QAM := A - 1;
  C := 1;
  D := 1 - QAB * X / QAP;
  if Abs(D) < FPMin then D := FPMin;
  D := 1 / D;
  H := D;
  for m := 1 to 5000 do begin
    AA := m * (B - m) * X / ((QAM + 2 * m) * (A + 2 * m));
    D := 1 + AA * D;
    if Abs(D) < FPMin then D := FPMin;
    C := 1 + AA / C;
    if Abs(C) < FPMin then C := FPMin;
    D := 1 / D;
    H := H * D * C;
    AA := -(A + m) * (QAB + m) * X / ((A + 2 * m) * (QAP + 2 * m));
    D := 1 + AA * D;
    if Abs(D) < FPMin then D := FPMin;
    C := 1 + AA / C;
    if Abs(C) < FPMin then C := FPMin;
    D := 1 / D;
    Del := D * C;
    H := H * Del;
    if Abs(Del - 1) < 1e-16 then Break;
  end;
  Result := H;
end;

function BetaInc(A, B, X: Double): Double;
var
  BT: Double;
begin
  if X <= 0 then Exit(0);
  if X >= 1 then Exit(1);
  BT := System.Exp(LnGamma(A + B) - LnGamma(A) - LnGamma(B) + A * Ln(X) + B * Ln(1 - X));
  if X < (A + 1) / (A + B + 2) then
    Result := BT * BetaCF(A, B, X) / A
  else
    Result := 1 - BT * BetaCF(B, A, 1 - X) / B;
end;

function NormalPDF(X: Double): Double;
begin
  Result := System.Exp(-0.5 * X * X) / System.Sqrt(2 * Pi);
end;

function NormalCDF(X: Double): Double;
begin
  if X < 0 then Result := 0.5 * GammaQ(0.5, 0.5 * X * X)
  else Result := 1 - 0.5 * GammaQ(0.5, 0.5 * X * X);
end;

function NormalTwoSidedP(Z: Double): Double;
begin
  if IsNan(Z) then Exit(NaN);
  Result := GammaQ(0.5, 0.5 * Z * Z);
end;

function NormalQuantile(Prob: Double): Double;
const
  A: array[0..5] of Double = (-3.969683028665376e+01, 2.209460984245205e+02,
    -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01,
    2.506628277459239e+00);
  B: array[0..4] of Double = (-5.447609879822406e+01, 1.615858368580409e+02,
    -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01);
  C: array[0..5] of Double = (-7.784894002430293e-03, -3.223964580411365e-01,
    -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00,
    2.938163982698783e+00);
  D: array[0..3] of Double = (7.784695709041462e-03, 3.224671290700398e-01,
    2.445134137142996e+00, 3.754408661907416e+00);
  PLow = 0.02425;
var
  Q, R, X, E, U: Double;
begin
  if IsNan(Prob) or (Prob < 0) or (Prob > 1) then Exit(NaN);
  if Prob = 0 then Exit(NegInfinity);
  if Prob = 1 then Exit(Infinity);
  //Acklam's rational approximation ...
  if Prob < PLow then begin
    Q := System.Sqrt(-2 * Ln(Prob));
    X := (((((C[0] * Q + C[1]) * Q + C[2]) * Q + C[3]) * Q + C[4]) * Q + C[5]) /
         ((((D[0] * Q + D[1]) * Q + D[2]) * Q + D[3]) * Q + 1);
  end else if Prob <= 1 - PLow then begin
    Q := Prob - 0.5;
    R := Q * Q;
    X := (((((A[0] * R + A[1]) * R + A[2]) * R + A[3]) * R + A[4]) * R + A[5]) * Q /
         (((((B[0] * R + B[1]) * R + B[2]) * R + B[3]) * R + B[4]) * R + 1);
  end else begin
    Q := System.Sqrt(-2 * Ln(1 - Prob));
    X := -(((((C[0] * Q + C[1]) * Q + C[2]) * Q + C[3]) * Q + C[4]) * Q + C[5]) /
          ((((D[0] * Q + D[1]) * Q + D[2]) * Q + D[3]) * Q + 1);
  end;
  //... then one Halley step against the exact CDF
  E := NormalCDF(X) - Prob;
  U := E * System.Sqrt(2 * Pi) * System.Exp(0.5 * X * X);
  Result := X - U / (1 + 0.5 * X * U);
end;

function StudentTTwoSidedP(T, DF: Double): Double;
begin
  if IsNan(T) or (DF <= 0) then Exit(NaN);
  Result := BetaInc(0.5 * DF, 0.5, DF / (DF + T * T));
end;

function StudentTCDF(T, DF: Double): Double;
var
  P2: Double;
begin
  P2 := 0.5 * StudentTTwoSidedP(T, DF);
  if T > 0 then Result := 1 - P2 else Result := P2;
end;

function StudentTQuantile(Prob, DF: Double): Double;
var
  Lo, Hi, Mid: Double;
  i: Integer;
begin
  if IsNan(Prob) or (Prob <= 0) or (Prob >= 1) or (DF <= 0) then Exit(NaN);
  if Prob = 0.5 then Exit(0);
  //bracket, then bisect; the CDF is monotonic
  Lo := -1; Hi := 1;
  while StudentTCDF(Lo, DF) > Prob do Lo := Lo * 2;
  while StudentTCDF(Hi, DF) < Prob do Hi := Hi * 2;
  for i := 1 to 200 do begin
    Mid := 0.5 * (Lo + Hi);
    if StudentTCDF(Mid, DF) < Prob then Lo := Mid else Hi := Mid;
    if Hi - Lo < 1e-14 * MaxD(1, Abs(Mid)) then Break;
  end;
  Result := 0.5 * (Lo + Hi);
end;

function ChiSqCDF(X, DF: Double): Double;
begin
  Result := GammaP(0.5 * DF, 0.5 * X);
end;

function ChiSqUpperP(X, DF: Double): Double;
begin
  if IsNan(X) or (DF <= 0) then Exit(NaN);
  Result := GammaQ(0.5 * DF, 0.5 * X);
end;

function FDistUpperP(F, DF1, DF2: Double): Double;
begin
  if IsNan(F) or (DF1 <= 0) or (DF2 <= 0) then Exit(NaN);
  if F <= 0 then Exit(1);
  Result := BetaInc(0.5 * DF2, 0.5 * DF1, DF2 / (DF2 + DF1 * F));
end;

function FDistCDF(F, DF1, DF2: Double): Double;
begin
  Result := 1 - FDistUpperP(F, DF1, DF2);
end;

{ ---- sample statistics ---------------------------------------------------- }

function SampleMean(const V: TVMobj): Double;
var
  A: TVector;
  i, n: Integer;
  S: Double;
begin
  A := ToArray(V);
  S := 0; n := 0;
  for i := 0 to High(A) do
    if not IsNan(A[i]) then begin
      S := S + A[i];
      Inc(n);
    end;
  if n = 0 then Result := NaN else Result := S / n;
end;

function SampleVariance(const V: TVMobj): Double;
var
  A: TVector;
  i, n: Integer;
  Mu, S: Double;
begin
  A := ToArray(V);
  Mu := SampleMean(V);
  S := 0; n := 0;
  for i := 0 to High(A) do
    if not IsNan(A[i]) then begin
      S := S + System.Sqr(A[i] - Mu);
      Inc(n);
    end;
  if n < 2 then Result := NaN else Result := S / (n - 1);
end;

function SampleStdDev(const V: TVMobj): Double;
begin
  Result := System.Sqrt(SampleVariance(V));
end;

function SampleQuantile(const V: TVMobj; Prob: Double): Double;
begin
  assert((Prob >= 0) and (Prob <= 1), UnitName_ + 'SampleQuantile : Prob must be in [0, 1]');
  Result := QuantileSorted(SortedClean(V), Prob);
end;

function SampleMedian(const V: TVMobj): Double;
begin
  Result := SampleQuantile(V, 0.5);
end;

function SortValues(const V: TVMobj): TVMobj;
var
  S: TVector;
begin
  S := SortedClean(V);
  if Length(S) = 0 then
    raise EVMStats.Create(UnitName_ + 'SortValues : no values that are not NaN');
  Result := ToColumn(S);
end;

function SampleCov(const A: TVMobj): TVMobj;
var
  n, p, i, j, k: Integer;
  Mu: TVector;
  AP, RP: PDouble;
  S: Double;
begin
  n := A.Rows; p := A.Cols;
  assert(n >= 2, UnitName_ + 'SampleCov : at least two rows are needed');
  AP := A.DataPtr;
  SetLength(Mu, p);
  for j := 0 to p - 1 do begin
    S := 0;
    for i := 0 to n - 1 do S := S + AP[i * p + j];
    Mu[j] := S / n;
  end;
  Result := TVMobj.Create(p, p);
  RP := Result.DataPtr;
  for j := 0 to p - 1 do
    for k := j to p - 1 do begin
      S := 0;
      for i := 0 to n - 1 do
        S := S + (AP[i * p + j] - Mu[j]) * (AP[i * p + k] - Mu[k]);
      RP[j * p + k] := S / (n - 1);
      RP[k * p + j] := S / (n - 1);
    end;
end;

function SampleCor(const A: TVMobj): TVMobj;
var
  p, j, k: Integer;
  RP: PDouble;
  SD: TVector;
begin
  Result := SampleCov(A);
  p := A.Cols;
  RP := Result.DataPtr;
  SetLength(SD, p);
  for j := 0 to p - 1 do SD[j] := System.Sqrt(RP[j * p + j]);
  for j := 0 to p - 1 do
    for k := 0 to p - 1 do
      RP[j * p + k] := RP[j * p + k] / (SD[j] * SD[k]);
end;

{ ---- diagnostic plot data ------------------------------------------------- }

procedure QQNormal(const V: TVMobj; out Theoretical, Sample: TVMobj);
var
  S: TVector;
  n, i: Integer;
  A: Double;
begin
  S := SortedClean(V);
  n := Length(S);
  if n = 0 then
    raise EVMStats.Create(UnitName_ + 'QQNormal : no values that are not NaN');
  if n <= 10 then A := 3 / 8 else A := 0.5;
  Theoretical := TVMobj.Create(n, 1);
  Sample := TVMobj.Create(n, 1);
  for i := 0 to n - 1 do begin
    Theoretical[i, 0] := NormalQuantile((i + 1 - A) / (n + 1 - 2 * A));
    Sample[i, 0] := S[i];
  end;
end;

procedure QQLine(const Theoretical, Sample: TVMobj; out Intercept, Slope: Double);
var
  Y1, Y3, X1, X3: Double;
begin
  Y1 := SampleQuantile(Sample, 0.25);
  Y3 := SampleQuantile(Sample, 0.75);
  X1 := NormalQuantile(0.25);
  X3 := NormalQuantile(0.75);
  Slope := (Y3 - Y1) / (X3 - X1);
  Intercept := Y1 - Slope * X1;
end;

procedure Histogram(const V: TVMobj; Bins: Integer; out Centres, Counts: TVMobj;
  out BinWidth: Double);
var
  S: TVector;
  n, i, b: Integer;
  Lo, Hi, IQR, H: Double;
begin
  S := SortedClean(V);
  n := Length(S);
  if n = 0 then
    raise EVMStats.Create(UnitName_ + 'Histogram : no values that are not NaN');
  Lo := S[0]; Hi := S[n - 1];
  if Hi <= Lo then begin
    Lo := Lo - 0.5;
    Hi := Hi + 0.5;
  end;
  if Bins <= 0 then begin
    IQR := QuantileSorted(S, 0.75) - QuantileSorted(S, 0.25);
    H := 2 * IQR / Power(n, 1 / 3);
    if H > 0 then Bins := Ceil((Hi - Lo) / H)
    else Bins := Ceil(Log2(n)) + 1;
    Bins := EnsureRange(Bins, 5, 100);
  end;
  BinWidth := (Hi - Lo) / Bins;
  Centres := TVMobj.Create(Bins, 1);
  Counts := TVMobj.Create(Bins, 1);
  for b := 0 to Bins - 1 do Centres[b, 0] := Lo + (b + 0.5) * BinWidth;
  for i := 0 to n - 1 do begin
    b := Trunc((S[i] - Lo) / BinWidth);
    if b >= Bins then b := Bins - 1;
    Counts[b, 0] := Counts[b, 0] + 1;
  end;
end;

function ROCCurve(const Score, Outcome: TVMobj; out FPR, TPR: TVMobj): Double;
var
  Sc, Oc, FX, TY: TVector;
  Idx: TVMIntArray;
  n, i, k, NPos, NNeg, TP, FP, NPts, Tmp: Integer;

  procedure SortDesc(L, R: Integer);
  var
    a, b: Integer;
    Piv: Double;
  begin
    while L < R do begin
      a := L; b := R;
      Piv := Sc[Idx[(L + R) div 2]];
      repeat
        while Sc[Idx[a]] > Piv do Inc(a);
        while Sc[Idx[b]] < Piv do Dec(b);
        if a <= b then begin
          Tmp := Idx[a]; Idx[a] := Idx[b]; Idx[b] := Tmp;
          Inc(a); Dec(b);
        end;
      until a > b;
      if b - L < R - a then begin
        SortDesc(L, b);
        L := a;
      end else begin
        SortDesc(a, R);
        R := b;
      end;
    end;
  end;

begin
  assert(VecLen(Score) = VecLen(Outcome), UnitName_ + 'ROCCurve : Score and Outcome must be the same length');
  Sc := ToArray(Score);
  Oc := ToArray(Outcome);
  n := Length(Sc);
  SetLength(Idx, n);
  NPos := 0;
  for i := 0 to n - 1 do begin
    if IsNan(Sc[i]) or IsNan(Oc[i]) then
      raise EVMStats.Create(UnitName_ + 'ROCCurve : the data have a missing value');
    Idx[i] := i;
    if Oc[i] > 0.5 then Inc(NPos);
  end;
  NNeg := n - NPos;
  if (NPos = 0) or (NNeg = 0) then
    raise EVMStats.Create(UnitName_ + 'ROCCurve : the outcome needs both 0s and 1s');
  SortDesc(0, n - 1);
  SetLength(FX, n + 1);
  SetLength(TY, n + 1);
  FX[0] := 0; TY[0] := 0;
  NPts := 1;
  TP := 0; FP := 0;
  Result := 0;
  k := 0;
  while k < n do begin
    //every observation tied at this score crosses the threshold together
    i := k;
    while (i < n) and (Sc[Idx[i]] = Sc[Idx[k]]) do begin
      if Oc[Idx[i]] > 0.5 then Inc(TP) else Inc(FP);
      Inc(i);
    end;
    k := i;
    FX[NPts] := FP / NNeg;
    TY[NPts] := TP / NPos;
    Result := Result + 0.5 * (FX[NPts] - FX[NPts - 1]) * (TY[NPts] + TY[NPts - 1]);
    Inc(NPts);
  end;
  SetLength(FX, NPts);
  SetLength(TY, NPts);
  FPR := ToColumn(FX);
  TPR := ToColumn(TY);
end;

function ROCCurve(const M: TVMModel; out FPR, TPR: TVMobj): Double;
begin
  if M.Family <> famBinomial then
    raise EVMStats.Create(UnitName_ + 'ROCCurve : the model is not binomial');
  Result := ROCCurve(M.Fitted, M.Y, FPR, TPR);
end;

{ ---- families and links --------------------------------------------------- }

function FamilyName(Family: TVMFamily): string;
begin
  case Family of
    famGaussian: Result := 'gaussian';
    famBinomial: Result := 'binomial';
    famPoisson: Result := 'poisson';
  else
    Result := 'Gamma';
  end;
end;

function LinkName(Link: TVMLink): string;
begin
  case Link of
    lnkIdentity: Result := 'identity';
    lnkLog: Result := 'log';
    lnkLogit: Result := 'logit';
    lnkInverse: Result := 'inverse';
  else
    Result := 'default';
  end;
end;

function ResolveLink(Family: TVMFamily; Link: TVMLink): TVMLink;
begin
  if Link <> lnkDefault then Exit(Link);
  case Family of
    famGaussian: Result := lnkIdentity;
    famBinomial: Result := lnkLogit;
  else
    Result := lnkLog;
  end;
end;

function LinkFun(Link: TVMLink; Mu: Double): Double; inline;
begin
  case Link of
    lnkLog: Result := Ln(Mu);
    lnkLogit: Result := Ln(Mu / (1 - Mu));
    lnkInverse: Result := 1 / Mu;
  else
    Result := Mu;
  end;
end;

function LinkInv(Link: TVMLink; Eta: Double): Double; inline;
const
  Eps = 2.220446049250313e-16;
begin
  case Link of
    lnkLog: Result := Max(System.Exp(Eta), Eps);
    lnkLogit:
      begin
        if Eta > 0 then Result := 1 / (1 + System.Exp(-Eta))
        else Result := System.Exp(Eta) / (1 + System.Exp(Eta));
        Result := EnsureRange(Result, Eps, 1 - Eps);
      end;
    lnkInverse: Result := 1 / Eta;
  else
    Result := Eta;
  end;
end;

{ d mu / d eta }
function MuEta(Link: TVMLink; Eta, Mu: Double): Double; inline;
const
  Eps = 2.220446049250313e-16;
begin
  case Link of
    lnkLog: Result := Max(Mu, Eps);
    lnkLogit: Result := Max(Mu * (1 - Mu), Eps);
    lnkInverse: Result := -1 / (Eta * Eta);
  else
    Result := 1;
  end;
end;

function VarFun(Family: TVMFamily; Mu: Double): Double; inline;
begin
  case Family of
    famBinomial: Result := Mu * (1 - Mu);
    famPoisson: Result := Mu;
    famGamma: Result := Mu * Mu;
  else
    Result := 1;
  end;
end;

function MuValid(Family: TVMFamily; Mu: Double): Boolean; inline;
begin
  if IsNan(Mu) or IsInfinite(Mu) then Exit(False);
  case Family of
    famBinomial: Result := (Mu > 0) and (Mu < 1);
    famPoisson, famGamma: Result := Mu > 0;
  else
    Result := True;
  end;
end;

{ One observation's contribution to the deviance }
function DevUnit(Family: TVMFamily; Y, Mu, W: Double): Double; inline;
var
  T: Double;
begin
  case Family of
    famBinomial:
      begin
        T := 0;
        if Y > 0 then T := T + Y * Ln(Y / Mu);
        if Y < 1 then T := T + (1 - Y) * Ln((1 - Y) / (1 - Mu));
        Result := 2 * W * T;
      end;
    famPoisson:
      begin
        T := -(Y - Mu);
        if Y > 0 then T := T + Y * Ln(Y / Mu);
        Result := 2 * W * T;
      end;
    famGamma:
      Result := 2 * W * (-Ln(Y / Mu) + (Y - Mu) / Mu);
  else
    Result := W * System.Sqr(Y - Mu);
  end;
  if Result < 0 then Result := 0;   //rounding
end;

{ ---- dense kernels -------------------------------------------------------- }

function StatsLibrariesInUse: Boolean;
begin
  {$IFDEF STATS_LIB}
  Result := StatsUseLibraries and Assigned(cblas_dgemm);
  {$ELSE}
  Result := False;
  {$ENDIF}
end;

{$IFDEF STATS_LIB}
procedure LibCheck(Info: Integer; const What: string);
begin
  if Info <> 0 then
    raise EVMStats.CreateFmt(UnitName_ + '%s failed with code %d', [What, Info]);
end;

{ QR by LAPACK of the M x P COLUMN-major matrix Ac (destroyed), M >= P:
  R gets the P x P triangle, row-major with zeros below, and B (M values)
  becomes Q'B. The role HouseQR plays, without LAPACKE's transposing a
  row-major matrix first. }
procedure ColQR(Ac: PDouble; M, P: Integer; B, R: PDouble);
var
  Tau: TVector;
  i, j: Integer;
begin
  SetLength(Tau, P);
  LibCheck(lapacke_dgeqrf(CblasColMajor, M, P, Ac, M, @Tau[0]), 'LAPACKE_dgeqrf');
  LibCheck(lapacke_dormqr(CblasColMajor, 'L', 'T', M, 1, P, Ac, M, @Tau[0], B, M), 'LAPACKE_dormqr');
  for i := 0 to P - 1 do begin
    for j := 0 to i - 1 do R[i * P + j] := 0;
    for j := i to P - 1 do R[i * P + j] := Ac[j * M + i];
  end;
end;
{$ENDIF}

{ Householder QR of the M x P row-major matrix A, in place: on return its
  upper triangle is R and the rest is zero; B (M values) becomes Q'B. }
procedure HouseQR(A: PDouble; M, P: Integer; B: PDouble);
var
  k, i, j, KMax: Integer;
  Nrm, Alpha, VV, S: Double;
  V, SJ: TVector;
  Row: PDouble;
begin
  SetLength(V, M);
  SetLength(SJ, P);
  KMax := Min(M - 1, P) - 1;
  for k := 0 to KMax do begin
    Nrm := 0;
    for i := k to M - 1 do Nrm := Nrm + System.Sqr(A[i * P + k]);
    Nrm := System.Sqrt(Nrm);
    if Nrm = 0 then Continue;
    if A[k * P + k] > 0 then Alpha := -Nrm else Alpha := Nrm;
    for i := k to M - 1 do V[i] := A[i * P + k];
    V[k] := V[k] - Alpha;
    VV := 0;
    for i := k to M - 1 do VV := VV + V[i] * V[i];
    for j := k + 1 to P - 1 do SJ[j] := 0;
    S := 0;
    for i := k to M - 1 do begin
      if V[i] = 0 then Continue;
      Row := A + i * P;
      for j := k + 1 to P - 1 do SJ[j] := SJ[j] + V[i] * Row[j];
      S := S + V[i] * B[i];
    end;
    for j := k + 1 to P - 1 do SJ[j] := 2 * SJ[j] / VV;
    S := 2 * S / VV;
    for i := k to M - 1 do begin
      if V[i] = 0 then Continue;
      Row := A + i * P;
      for j := k + 1 to P - 1 do Row[j] := Row[j] - SJ[j] * V[i];
      B[i] := B[i] - S * V[i];
    end;
    A[k * P + k] := Alpha;
    for i := k + 1 to M - 1 do A[i * P + k] := 0;
  end;
end;

{ Inverse of the upper triangular P x P matrix R }
procedure UpperInverse(const R: TVector; P: Integer; out RInv: TVector);
var
  i, j, k: Integer;
  S: Double;
begin
  {$IFDEF STATS_LIB}
  if StatsLibrariesInUse then begin
    RInv := Copy(R, 0, P * P);
    LibCheck(lapacke_dtrtri(CblasRowMajor, 'U', 'N', P, @RInv[0], P), 'LAPACKE_dtrtri');
    Exit;
  end;
  {$ENDIF}
  SetLength(RInv, P * P);
  for i := 0 to P * P - 1 do RInv[i] := 0;
  for j := 0 to P - 1 do begin
    RInv[j * P + j] := 1 / R[j * P + j];
    for i := j - 1 downto 0 do begin
      S := 0;
      for k := i + 1 to j do S := S + R[i * P + k] * RInv[k * P + j];
      RInv[i * P + j] := -S / R[i * P + i];
    end;
  end;
end;

{ Eigenvalues and vectors of the symmetric N x N matrix S (destroyed), by
  cyclic Jacobi rotations. Column j of EVec goes with EVal[j]. }
procedure JacobiEig(var S: TVector; N: Integer; out EVal, EVec: TVector);
var
  Sweep, p, q, k: Integer;
  Off, Theta, T, C, Sn, Tau, A, B: Double;
begin
  {$IFDEF STATS_LIB}
  if StatsLibrariesInUse then begin
    //dsyev leaves the vectors in S's place, a column to each eigenvalue
    SetLength(EVal, N);
    LibCheck(lapacke_dsyev(CblasRowMajor, 'V', 'U', N, @S[0], N, @EVal[0]), 'LAPACKE_dsyev');
    EVec := Copy(S, 0, N * N);
    Exit;
  end;
  {$ENDIF}
  SetLength(EVec, N * N);
  for k := 0 to N * N - 1 do EVec[k] := 0;
  for k := 0 to N - 1 do EVec[k * N + k] := 1;
  for Sweep := 1 to 60 do begin
    Off := 0;
    for p := 0 to N - 2 do
      for q := p + 1 to N - 1 do Off := Off + System.Sqr(S[p * N + q]);
    Tau := 0;
    for k := 0 to N - 1 do Tau := Tau + System.Sqr(S[k * N + k]);
    if Off <= 1e-30 * Tau then Break;
    for p := 0 to N - 2 do
      for q := p + 1 to N - 1 do begin
        if Abs(S[p * N + q]) < 1e-300 then Continue;
        Theta := (S[q * N + q] - S[p * N + p]) / (2 * S[p * N + q]);
        if Abs(Theta) > 1e100 then T := 0.5 / Theta     //Theta^2 would overflow
        else if Theta >= 0 then T := 1 / (Theta + System.Sqrt(1 + Theta * Theta))
        else T := -1 / (-Theta + System.Sqrt(1 + Theta * Theta));
        C := 1 / System.Sqrt(1 + T * T);
        Sn := T * C;
        Tau := Sn / (1 + C);
        A := S[p * N + q];
        S[p * N + p] := S[p * N + p] - T * A;
        S[q * N + q] := S[q * N + q] + T * A;
        S[p * N + q] := 0;
        S[q * N + p] := 0;
        for k := 0 to N - 1 do
          if (k <> p) and (k <> q) then begin
            A := S[k * N + p];
            B := S[k * N + q];
            S[k * N + p] := A - Sn * (B + Tau * A);
            S[p * N + k] := S[k * N + p];
            S[k * N + q] := B + Sn * (A - Tau * B);
            S[q * N + k] := S[k * N + q];
          end;
        for k := 0 to N - 1 do begin
          A := EVec[k * N + p];
          B := EVec[k * N + q];
          EVec[k * N + p] := A - Sn * (B + Tau * A);
          EVec[k * N + q] := B + Sn * (A - Tau * B);
        end;
      end;
  end;
  SetLength(EVal, N);
  for k := 0 to N - 1 do EVal[k] := S[k * N + k];
end;

{ ---- B-spline basis ------------------------------------------------------- }

{ The K cubic B-splines on equally spaced knots over [XMin, XMax] at X,
  which is held to that range }
procedure BSplineRow(X, XMin, XMax: Double; K: Integer; var B: TVector);
var
  H, U, T: Double;
  j, i: Integer;
begin
  for i := 0 to K - 1 do B[i] := 0;
  H := (XMax - XMin) / (K - 3);
  U := (EnsureRange(X, XMin, XMax) - XMin) / H;
  j := Trunc(U);
  if j > K - 4 then j := K - 4;
  if j < 0 then j := 0;
  T := U - j;
  B[j] := (1 - T) * (1 - T) * (1 - T) / 6;
  B[j + 1] := (3 * T * T * T - 6 * T * T + 4) / 6;
  B[j + 2] := (-3 * T * T * T + 3 * T * T + 3 * T + 1) / 6;
  B[j + 3] := T * T * T / 6;
end;

{ Applies the sum-to-zero constraint to one basis row: B (K values)
  times the Householder reflector of V, first column dropped, into
  Out (K-1 values) }
procedure ConstrainRow(const B, V: TVector; K: Integer; OutP: PDouble);
var
  j: Integer;
  S, VV: Double;
begin
  S := 0; VV := 0;
  for j := 0 to K - 1 do begin
    S := S + B[j] * V[j];
    VV := VV + V[j] * V[j];
  end;
  S := 2 * S / VV;
  for j := 1 to K - 1 do OutP[j - 1] := B[j] - S * V[j];
end;

{ ---- formula -------------------------------------------------------------- }

procedure ParseFormula(const Formula: string; out Response: string;
  out Terms: TFormulaTerms; out Intercept, AllOthers: Boolean);
var
  RHS, Tok, Inner, Arg: string;
  i, Depth, Start, PTilde, PC, NT: Integer;
  Sign: Char;

  procedure Bad(const Why: string);
  begin
    raise EVMStats.CreateFmt(UnitName_ + 'formula "%s" : %s', [Formula, Why]);
  end;

  { One column name, or s(column) / s(column, k=n) }
  function ParsePart(const Raw: string): TFormulaPart;
  var
    S: string;
    j: Integer;
  begin
    S := Trim(Raw);
    Result.K := 10;
    if (LowerCase(Copy(S, 1, 2)) = 's(') and (S[Length(S)] = ')') then begin
      Result.Smooth := True;
      Inner := Copy(S, 3, Length(S) - 3);
      PC := Pos(',', Inner);
      if PC > 0 then begin
        Arg := Trim(Copy(Inner, PC + 1, MaxInt));
        Inner := Copy(Inner, 1, PC - 1);
        j := Pos('=', Arg);
        if j > 0 then begin
          if LowerCase(Trim(Copy(Arg, 1, j - 1))) <> 'k' then
            Bad('the only option of s() is k');
          Arg := Trim(Copy(Arg, j + 1, MaxInt));
        end;
        if not TryStrToInt(Arg, Result.K) then Bad('k must be a whole number');
      end;
      Result.Name := Trim(Inner);
    end else begin
      if (Pos('(', S) > 0) or (Pos(')', S) > 0) then
        Bad('"' + S + '" is not a column name or s(name)');
      Result.Smooth := False;
      Result.Name := S;
    end;
    if Result.Name = '' then Bad('empty term');
  end;

  function SamePart(const A, B: TFormulaPart): Boolean;
  begin
    Result := (A.Smooth = B.Smooth) and SameText(A.Name, B.Name);
  end;

  { The term of the parts in V: a column, a smooth, or their interaction.
    Quiet: it came from expanding a '*', where meeting a term already in
    the formula is not a mistake }
  procedure AddProduct(const V: TFormulaParts; Quiet: Boolean);
  var
    j, a, b, Hits, NSmooth: Integer;
    T: TFormulaTerm;
    Other: TFormulaPart;
  begin
    NSmooth := 0;
    for a := 0 to High(V) do
      if V[a].Smooth then Inc(NSmooth);
    if NSmooth > 1 then Bad('an interaction can have only one smooth');
    T.IsSmooth := NSmooth = 1;
    T.K := 10;
    T.SVar := -1;
    T.Name := '';
    SetLength(T.Vars, Length(V));
    for a := 0 to High(V) do begin
      T.Vars[a] := V[a].Name;
      if a > 0 then T.Name := T.Name + ':';
      if V[a].Smooth then begin
        T.SVar := a;
        T.K := V[a].K;
        if Length(V) > 1 then T.Name := T.Name + 's(' + V[a].Name + ')'
        else T.Name := V[a].Name;
      end else
        T.Name := T.Name + V[a].Name;
    end;
    for j := 0 to NT - 1 do begin
      if Length(Terms[j].Vars) <> Length(V) then Continue;
      //the same parts in any order are the same term
      Hits := 0;
      for a := 0 to High(V) do
        for b := 0 to High(V) do begin
          Other.Name := Terms[j].Vars[b];
          Other.Smooth := b = Terms[j].SVar;
          if SamePart(Other, V[a]) then Inc(Hits);
        end;
      if Hits = Length(V) then begin
        if Quiet then Exit;
        Bad('"' + T.Name + '" appears twice');
      end;
      //a column cannot be both a linear term and a smooth
      if (Length(V) = 1) and SameText(Terms[j].Vars[0], V[0].Name) then
        Bad('"' + V[0].Name + '" appears twice');
    end;
    SetLength(Terms, NT + 1);
    Terms[NT] := T;
    Inc(NT);
  end;

  { 'a:s(b)' -> its parts }
  function SplitColons(const S: string): TFormulaParts;
  var
    j, q, From: Integer;
    Part: TFormulaPart;
  begin
    Result := nil;
    From := 1;
    for j := 1 to Length(S) + 1 do
      if (j > Length(S)) or (S[j] = ':') then begin
        if Trim(Copy(S, From, j - From)) = '' then Bad('empty term in an interaction');
        Part := ParsePart(Copy(S, From, j - From));
        for q := 0 to High(Result) do
          if SamePart(Result[q], Part) then
            Bad('"' + Part.Name + '" appears twice in an interaction');
        SetLength(Result, Length(Result) + 1);
        Result[High(Result)] := Part;
        From := j + 1;
      end;
  end;

  procedure AddTerm(const Raw: string; Neg: Boolean);
  var
    S: string;
    j, From, m, Mask, Size, Bits, a, b: Integer;
    Ops: array of TFormulaParts;
    V: TFormulaParts;
    Have: Boolean;
  begin
    S := Trim(Raw);
    if S = '' then Bad('empty term');
    if (S = '1') or (S = '0') then begin
      if (S = '1') = Neg then Intercept := False else Intercept := True;
      Exit;
    end;
    if Neg then Bad('only the intercept can be removed with "-"');
    if S = '.' then begin
      AllOthers := True;
      Exit;
    end;
    if Pos('^', S) > 0 then
      Bad('"^" is not supported; write the interactions out with ":" or "*"');
    //a*b*c: every product of one or more of the operands, lowest order first
    Ops := nil;
    From := 1;
    for j := 1 to Length(S) + 1 do
      if (j > Length(S)) or (S[j] = '*') then begin
        SetLength(Ops, Length(Ops) + 1);
        Ops[High(Ops)] := SplitColons(Copy(S, From, j - From));
        From := j + 1;
      end;
    m := Length(Ops);
    if m > 8 then Bad('too many "*" in one term');
    for Size := 1 to m do
      for Mask := 1 to (1 shl m) - 1 do begin
        Bits := 0;
        for a := 0 to m - 1 do
          if (Mask shr a) and 1 = 1 then Inc(Bits);
        if Bits <> Size then Continue;
        V := nil;
        for a := 0 to m - 1 do
          if (Mask shr a) and 1 = 1 then
            for b := 0 to High(Ops[a]) do begin
              //a part in two of the operands counts once
              Have := False;
              for j := 0 to High(V) do
                if SamePart(V[j], Ops[a][b]) then Have := True;
              if Have then Continue;
              SetLength(V, Length(V) + 1);
              V[High(V)] := Ops[a][b];
            end;
        AddProduct(V, m > 1);
      end;
  end;

begin
  Terms := nil;
  NT := 0;
  Intercept := True;
  AllOthers := False;
  PTilde := Pos('~', Formula);
  if PTilde = 0 then Bad('no "~"');
  Response := Trim(Copy(Formula, 1, PTilde - 1));
  if Response = '' then Bad('no response before "~"');
  RHS := Copy(Formula, PTilde + 1, MaxInt);
  if Trim(RHS) = '' then Bad('nothing after "~"');
  Depth := 0;
  Start := 1;
  Sign := '+';
  for i := 1 to Length(RHS) + 1 do begin
    if (i <= Length(RHS)) then begin
      if RHS[i] = '(' then Inc(Depth)
      else if RHS[i] = ')' then Dec(Depth);
      if Depth < 0 then Bad('unbalanced brackets');
    end;
    if (i > Length(RHS)) or ((Depth = 0) and ((RHS[i] = '+') or (RHS[i] = '-'))) then begin
      Tok := Copy(RHS, Start, i - Start);
      //a leading sign has nothing before it
      if not ((Trim(Tok) = '') and (Start = 1) and (i <= Length(RHS))) then
        AddTerm(Tok, Sign = '-');
      if i <= Length(RHS) then Sign := RHS[i];
      Start := i + 1;
    end;
  end;
  if Depth <> 0 then Bad('unbalanced brackets');
end;

{ ---- the fitting engine --------------------------------------------------- }

procedure CheckResponse(Family: TVMFamily; const Yv, Wv: TVector);
var
  i: Integer;
begin
  for i := 0 to High(Yv) do begin
    if IsNan(Yv[i]) or IsInfinite(Yv[i]) then
      raise EVMStats.Create(UnitName_ + 'the response has a value that is not finite');
    if IsNan(Wv[i]) or (Wv[i] < 0) then
      raise EVMStats.Create(UnitName_ + 'weights must not be negative');
    case Family of
      famBinomial:
        if (Yv[i] < 0) or (Yv[i] > 1) then
          raise EVMStats.Create(UnitName_ + 'a binomial response must lie in [0, 1]');
      famPoisson:
        if Yv[i] < 0 then
          raise EVMStats.Create(UnitName_ + 'a Poisson response must not be negative');
      famGamma:
        if Yv[i] <= 0 then
          raise EVMStats.Create(UnitName_ + 'a gamma response must be positive');
    end;
  end;
end;

function LogLikelihood(Family: TVMFamily; const Yv, Mu, Wv: TVector; Dev: Double): Double;
var
  i, n, NPos: Integer;
  S, A, M: Double;
begin
  n := Length(Yv);
  S := 0;
  case Family of
    famGaussian:
      begin
        NPos := 0;
        for i := 0 to n - 1 do
          if Wv[i] > 0 then begin
            S := S + Ln(Wv[i]);
            Inc(NPos);
          end;
        if Dev <= 0 then Result := Infinity      //a fit with no residual at all
        else Result := 0.5 * S - 0.5 * NPos * (Ln(2 * Pi * Dev / NPos) + 1);
      end;
    famBinomial:
      begin
        for i := 0 to n - 1 do begin
          M := Wv[i];
          if M <= 0 then Continue;
          S := S + LnGamma(M + 1) - LnGamma(M * Yv[i] + 1) - LnGamma(M * (1 - Yv[i]) + 1)
                 + M * Yv[i] * Ln(Mu[i]) + M * (1 - Yv[i]) * Ln(1 - Mu[i]);
        end;
        Result := S;
      end;
    famPoisson:
      begin
        for i := 0 to n - 1 do
          S := S + Wv[i] * (Yv[i] * Ln(Mu[i]) - Mu[i] - LnGamma(Yv[i] + 1));
        Result := S;
      end;
  else
    begin
      //gamma with shape 1/dispersion, dispersion = deviance / n as R has it
      A := n / Dev;
      for i := 0 to n - 1 do
        S := S + Wv[i] * (A * Ln(A / Mu[i]) + (A - 1) * Ln(Yv[i]) - A * Yv[i] / Mu[i] - LnGamma(A));
      Result := S;
    end;
  end;
end;

{ Fits the model whose design matrix is X, filling in M (whose Kind,
  Family, Link, Terms and CoefNames the caller has set). Pen holds the
  smooths' penalties; their Lambda is chosen here. }
procedure FitEngine(const X: TVMobj; const Yv, Wv: TVector; var Pen: TPenBlocks;
  var M: TVMModel);
var
  n, p, i, j, k, a, b, Iter, MaxIter, NPenRows, RowAt, Halve, t, ri, nc, RankUse: Integer;
  XP, CP: PDouble;
  Fam: TVMFamily;
  Lnk: TVMLink;
  GaussId, HaveR0, Valid, Done: Boolean;
  Eta, Mu, WA, Zb, R0, F0, Aug, BAug, R, RInv, Beta, BetaOld, WorkW, T0, G, GtG,
    EdfDiag, LamNew, BSb, TrVS, Blk, EVal, EVec, Hat, Ch, Bf, Tmp, AugC, Scr: TVector;
  UseLib, CholDone: Boolean;
  Gp, Vr, Wt, Sw, Dev, DevNull, PenSum, PDev, PDevOld, EdfTot, EdfOld, Pearson, Phi,
    S, RMax, MaxDL, Num, Mu0, SumW, SumWY, RSS, TSS, LL, NPar, Proj, Tst: Double;

  { The weighted least-squares problem at the current Eta and Mu, reduced
    by QR to the P x P triangle R0 and the vector F0 }
  procedure ReduceToR0;
  var
    i, j: Integer;
  begin
    for i := 0 to n - 1 do begin
      Gp := MuEta(Lnk, Eta[i], Mu[i]);
      Vr := VarFun(Fam, Mu[i]);
      Wt := Wv[i] * Gp * Gp / Vr;
      WorkW[i] := Wt;
      Sw := System.Sqrt(Wt);
      if UseLib then
        for j := 0 to p - 1 do WA[j * n + i] := Sw * XP[i * p + j]   //column-major for LAPACK
      else
        for j := 0 to p - 1 do WA[i * p + j] := Sw * XP[i * p + j];
      Zb[i] := Sw * (Eta[i] + (Yv[i] - Mu[i]) / Gp);
    end;
    {$IFDEF STATS_LIB}
    if UseLib then
      ColQR(@WA[0], n, p, @Zb[0], @R0[0])
    else
    {$ENDIF}
    begin
      HouseQR(@WA[0], n, p, @Zb[0]);
      for i := 0 to p - 1 do
        for j := 0 to p - 1 do R0[i * p + j] := WA[i * p + j];
    end;
    for i := 0 to p - 1 do F0[i] := Zb[i];
    HaveR0 := True;
  end;

  { R of the penalised problem: R0 with the penalties underneath as extra
    rows, at the current smoothing parameters; BAug becomes Q'[F0; 0] }
  procedure PenalisedR;
  var
    i, j, ri, t, RowAt: Integer;
    Sw: Double;
  begin
    for i := 0 to p * p - 1 do Aug[i] := R0[i];
    for i := p * p to High(Aug) do Aug[i] := 0;
    for i := 0 to p - 1 do BAug[i] := F0[i];
    for i := p to High(BAug) do BAug[i] := 0;
    RowAt := p;
    for t := 0 to High(Pen) do begin
      Sw := System.Sqrt(Pen[t].Lambda);
      for ri := 0 to Pen[t].NRows - 1 do
        for j := 0 to Pen[t].NCols - 1 do
          Aug[(RowAt + ri) * p + Pen[t].First + j] := Sw * Pen[t].D[ri * Pen[t].NCols + j];
      Inc(RowAt, Pen[t].NRows);
    end;
    {$IFDEF STATS_LIB}
    if UseLib and (NPenRows > 0) then begin
      SetLength(AugC, (p + NPenRows) * p);
      for i := 0 to p + NPenRows - 1 do
        for j := 0 to p - 1 do AugC[j * (p + NPenRows) + i] := Aug[i * p + j];
      ColQR(@AugC[0], p + NPenRows, p, @BAug[0], @R[0]);
      Exit;
    end;
    {$ENDIF}
    if NPenRows > 0 then HouseQR(@Aug[0], p + NPenRows, p, @BAug[0]);
    for i := 0 to p * p - 1 do R[i] := Aug[i];
  end;

begin
  n := X.Rows;
  p := X.Cols;
  XP := X.DataPtr;
  Fam := M.Family;
  Lnk := ResolveLink(Fam, M.Link);
  M.Link := Lnk;
  if (Fam = famBinomial) and not (Lnk in [lnkLogit, lnkLog]) then
    raise EVMStats.Create(UnitName_ + 'the binomial family takes the logit or log link');
  if n <= p then
    raise EVMStats.CreateFmt(UnitName_ + '%d observations are too few for %d coefficients', [n, p]);
  CheckResponse(Fam, Yv, Wv);
  GaussId := (Fam = famGaussian) and (Lnk = lnkIdentity);
  UseLib := StatsLibrariesInUse;
  M.ScaleKnown := Fam in [famBinomial, famPoisson];

  //starting values
  SetLength(Eta, n); SetLength(Mu, n);
  for i := 0 to n - 1 do begin
    case Fam of
      famBinomial: Mu[i] := (Wv[i] * Yv[i] + 0.5) / (Wv[i] + 1);
      famPoisson: Mu[i] := Yv[i] + 0.1;
    else
      Mu[i] := Yv[i];
    end;
    if (Lnk = lnkLog) and (Mu[i] <= 0) then
      raise EVMStats.Create(UnitName_ + 'the log link needs a positive response');
    if (Lnk = lnkInverse) and (Mu[i] = 0) then
      raise EVMStats.Create(UnitName_ + 'the inverse link needs a non-zero response');
    Eta[i] := LinkFun(Lnk, Mu[i]);
  end;

  NPenRows := 0;
  for t := 0 to High(Pen) do Inc(NPenRows, Pen[t].NRows);
  SetLength(WA, n * p); SetLength(Zb, n);
  SetLength(R0, p * p); SetLength(F0, p);
  SetLength(Aug, (p + NPenRows) * p); SetLength(BAug, p + NPenRows);
  SetLength(R, p * p);
  SetLength(Beta, p); SetLength(BetaOld, p);
  for j := 0 to p - 1 do BetaOld[j] := 0;
  SetLength(WorkW, n);
  SetLength(LamNew, Length(Pen)); SetLength(BSb, Length(Pen)); SetLength(TrVS, Length(Pen));
  RInv := nil;
  HaveR0 := False;
  PDevOld := Infinity;
  EdfOld := -1;
  EdfTot := p;
  Dev := 0;
  if Length(Pen) > 0 then MaxIter := 400 else MaxIter := 50;
  M.Converged := False;
  Iter := 0;
  repeat
    Inc(Iter);
    if not (GaussId and HaveR0) then ReduceToR0;
    PenalisedR;
    RMax := 0;
    for j := 0 to p - 1 do RMax := Max(RMax, Abs(R[j * p + j]));
    for j := 0 to p - 1 do
      if Abs(R[j * p + j]) <= 1e-11 * RMax then
        raise EVMStats.CreateFmt(UnitName_ + 'the design matrix is rank deficient: "%s" ' +
          'is a linear combination of the terms before it', [M.CoefNames[j]]);
    for i := p - 1 downto 0 do begin
      S := BAug[i];
      for j := i + 1 to p - 1 do S := S - R[i * p + j] * Beta[j];
      Beta[i] := S / R[i * p + i];
    end;

    //new linear predictor, halving the step if it leaves the family's range
    Halve := 0;
    repeat
      Valid := True;
      Dev := 0;
      {$IFDEF STATS_LIB}
      if UseLib then
        cblas_dgemv(CblasRowMajor, CblasNoTrans, n, p, 1, XP, p, @Beta[0], 1, 0, @Eta[0], 1);
      {$ENDIF}
      for i := 0 to n - 1 do begin
        if UseLib then S := Eta[i]
        else begin
          S := 0;
          for j := 0 to p - 1 do S := S + XP[i * p + j] * Beta[j];
        end;
        Eta[i] := S;
        Mu[i] := LinkInv(Lnk, S);
        if not MuValid(Fam, Mu[i]) then begin
          Valid := False;
          Break;
        end;
        Dev := Dev + DevUnit(Fam, Yv[i], Mu[i], Wv[i]);
      end;
      if Valid and not (IsNan(Dev) or IsInfinite(Dev)) then Break;
      Valid := False;
      for j := 0 to p - 1 do Beta[j] := 0.5 * (Beta[j] + BetaOld[j]);
      Inc(Halve);
    until Halve > 30;
    if not Valid then
      raise EVMStats.Create(UnitName_ + 'the fit diverged: no valid step could be found');

    PenSum := 0;
    for t := 0 to High(Pen) do begin
      S := 0;
      for ri := 0 to Pen[t].NRows - 1 do begin
        Proj := 0;
        for j := 0 to Pen[t].NCols - 1 do
          Proj := Proj + Pen[t].D[ri * Pen[t].NCols + j] * Beta[Pen[t].First + j];
        S := S + Proj * Proj;
      end;
      BSb[t] := S;
      PenSum := PenSum + Pen[t].Lambda * S;
    end;
    PDev := Dev + PenSum;

    //Fellner-Schall update of the smoothing parameters
    MaxDL := 0;
    if Length(Pen) > 0 then begin
      UpperInverse(R, p, RInv);
      //effective degrees of freedom: |R0 RInv|^2
      EdfTot := 0;
      {$IFDEF STATS_LIB}
      if UseLib then begin
        Scr := Copy(RInv, 0, p * p);
        cblas_dtrmm(CblasRowMajor, CblasLeft, CblasUpper, CblasNoTrans, CblasNonUnit, p, p, 1,
          @R0[0], p, @Scr[0], p);
        EdfTot := cblas_ddot(p * p, @Scr[0], 1, @Scr[0], 1);
      end else
      {$ENDIF}
      for i := 0 to p - 1 do
        for j := i to p - 1 do begin
          S := 0;
          for k := i to j do S := S + R0[i * p + k] * RInv[k * p + j];
          EdfTot := EdfTot + S * S;
        end;
      if M.ScaleKnown then Phi := 1
      else begin
        Pearson := 0;
        for i := 0 to n - 1 do
          Pearson := Pearson + Wv[i] * System.Sqr(Yv[i] - Mu[i]) / VarFun(Fam, Mu[i]);
        Phi := Pearson / Max(n - EdfTot, 1e-8);
      end;
      for t := 0 to High(Pen) do begin
        //tr(V S) = |D RInv[block rows]|^2
        S := 0;
        nc := Pen[t].NCols;
        {$IFDEF STATS_LIB}
        if UseLib then begin
          SetLength(Scr, Pen[t].NRows * p);
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Pen[t].NRows, p, nc, 1,
            @Pen[t].D[0], nc, @RInv[Pen[t].First * p], p, 0, @Scr[0], p);
          S := cblas_ddot(Pen[t].NRows * p, @Scr[0], 1, @Scr[0], 1);
        end else
        {$ENDIF}
        for ri := 0 to Pen[t].NRows - 1 do
          for j := 0 to p - 1 do begin
            Proj := 0;
            for k := 0 to nc - 1 do
              Proj := Proj + Pen[t].D[ri * nc + k] * RInv[(Pen[t].First + k) * p + j];
            S := S + Proj * Proj;
          end;
        TrVS[t] := S;
        Num := Pen[t].Rank - Pen[t].Lambda * S;
        if Num < 1e-10 then Num := 1e-10;
        if BSb[t] <= 1e-300 then LamNew[t] := LambdaMax
        else LamNew[t] := EnsureRange(Phi * Num / BSb[t], LambdaMin, LambdaMax);
        //no more than a factor of 100 a step
        LamNew[t] := EnsureRange(LamNew[t], Pen[t].Lambda / 100, Pen[t].Lambda * 100);
        MaxDL := Max(MaxDL, Abs(Ln(LamNew[t]) - Ln(Pen[t].Lambda)));
      end;
    end;

    Done := Abs(PDev - PDevOld) < 1e-9 * (Abs(PDev) + 0.1);
    if Length(Pen) > 0 then
      Done := (Done and (MaxDL < 1e-5)) or
              ((Abs(EdfTot - EdfOld) < 1e-7) and (Abs(PDev - PDevOld) < 1e-9 * (Abs(PDev) + 0.1)));
    if GaussId and (Length(Pen) = 0) then Done := True;
    if Done then begin
      M.Converged := True;
      Break;
    end;
    for t := 0 to High(Pen) do Pen[t].Lambda := LamNew[t];
    for j := 0 to p - 1 do BetaOld[j] := Beta[j];
    PDevOld := PDev;
    EdfOld := EdfTot;
  until Iter >= MaxIter;
  M.Iterations := Iter;
  //the weights in R0 are those of the step before the last; bring R to
  //the solution itself, so the standard errors are not one step behind
  if not GaussId then begin
    ReduceToR0;
    PenalisedR;
  end;

  //---- what the fit gives ----
  UpperInverse(R, p, RInv);
  //G = R0 RInv; F = RInv (G'G) R has the coefficients' degrees of freedom on its diagonal
  SetLength(G, p * p);
  SetLength(GtG, p * p);
  SetLength(T0, p * p);   //GtG R
  {$IFDEF STATS_LIB}
  if UseLib then begin
    for i := 0 to p * p - 1 do G[i] := RInv[i];
    cblas_dtrmm(CblasRowMajor, CblasLeft, CblasUpper, CblasNoTrans, CblasNonUnit, p, p, 1,
      @R0[0], p, @G[0], p);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, p, p, p, 1, @G[0], p, @G[0], p, 0,
      @GtG[0], p);
    for i := 0 to p * p - 1 do T0[i] := GtG[i];
    cblas_dtrmm(CblasRowMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, p, p, 1,
      @R[0], p, @T0[0], p);
  end else
  {$ENDIF}
  begin
    for i := 0 to p - 1 do
      for j := 0 to p - 1 do begin
        S := 0;
        if j >= i then
          for k := i to j do S := S + R0[i * p + k] * RInv[k * p + j];
        G[i * p + j] := S;
      end;
    for a := 0 to p - 1 do
      for b := 0 to p - 1 do begin
        S := 0;
        for k := 0 to p - 1 do S := S + G[k * p + a] * G[k * p + b];
        GtG[a * p + b] := S;
      end;
    for a := 0 to p - 1 do
      for b := 0 to p - 1 do begin
        S := 0;
        for k := 0 to b do S := S + GtG[a * p + k] * R[k * p + b];
        T0[a * p + b] := S;
      end;
  end;
  SetLength(EdfDiag, p);
  EdfTot := 0;
  for j := 0 to p - 1 do begin
    S := 0;
    for k := j to p - 1 do S := S + RInv[j * p + k] * T0[k * p + j];
    EdfDiag[j] := S;
    EdfTot := EdfTot + S;
  end;

  //leverage, with the working weights at the solution
  SetLength(Hat, n);
  Pearson := 0;
  {$IFDEF STATS_LIB}
  if UseLib then begin
    //X RInv for every row at once, in WA, which the QR has finished with
    Move(XP^, WA[0], SizeOf(Double) * n * p);
    cblas_dtrmm(CblasRowMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, n, p, 1,
      @RInv[0], p, @WA[0], p);
  end;
  {$ENDIF}
  for i := 0 to n - 1 do begin
    Gp := MuEta(Lnk, Eta[i], Mu[i]);
    Vr := VarFun(Fam, Mu[i]);
    Wt := Wv[i] * Gp * Gp / Vr;
    S := 0;
    {$IFDEF STATS_LIB}
    if UseLib then
      S := cblas_ddot(p, @WA[i * p], 1, @WA[i * p], 1)
    else
    {$ENDIF}
    for j := 0 to p - 1 do begin
      Proj := 0;
      for k := 0 to j do Proj := Proj + XP[i * p + k] * RInv[k * p + j];
      S := S + Proj * Proj;
    end;
    Hat[i] := Wt * S;
    Pearson := Pearson + Wv[i] * System.Sqr(Yv[i] - Mu[i]) / Vr;
  end;

  M.N := n;
  M.P := p;
  M.EDF := EdfTot;
  M.DFResidual := n - EdfTot;
  if M.ScaleKnown then Phi := 1
  else Phi := Pearson / Max(M.DFResidual, 1e-8);
  M.Scale := Phi;
  M.Deviance := Dev;

  M.Coef := ToColumn(Beta);
  M.Cov := TVMobj.Create(p, p);
  CP := M.Cov.DataPtr;
  {$IFDEF STATS_LIB}
  if UseLib then begin
    cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, p, p, Phi, @RInv[0], p, 0, CP, p);
    for a := 0 to p - 1 do
      for b := a + 1 to p - 1 do CP[b * p + a] := CP[a * p + b];
  end else
  {$ENDIF}
  for a := 0 to p - 1 do
    for b := a to p - 1 do begin
      S := 0;
      for k := b to p - 1 do S := S + RInv[a * p + k] * RInv[b * p + k];
      CP[a * p + b] := Phi * S;
      CP[b * p + a] := Phi * S;
    end;
  M.StdErr := TVMobj.Create(p, 1);
  M.Stat := TVMobj.Create(p, 1);
  M.PValue := TVMobj.Create(p, 1);
  for j := 0 to p - 1 do begin
    M.StdErr[j, 0] := System.Sqrt(MaxD(CP[j * p + j], 0));
    if M.StdErr[j, 0] = 0 then begin
      //a fit with no residual at all: nothing to test against
      M.Stat[j, 0] := NaN;
      M.PValue[j, 0] := NaN;
      Continue;
    end;
    M.Stat[j, 0] := Beta[j] / M.StdErr[j, 0];
    if M.ScaleKnown then M.PValue[j, 0] := NormalTwoSidedP(M.Stat[j, 0])
    else M.PValue[j, 0] := StudentTTwoSidedP(M.Stat[j, 0], M.DFResidual);
  end;
  M.Y := ToColumn(Yv);
  M.Weights := ToColumn(Wv);
  M.Fitted := ToColumn(Mu);
  M.LinPred := ToColumn(Eta);
  M.Leverage := ToColumn(Hat);

  //null deviance
  SumW := 0; SumWY := 0;
  for i := 0 to n - 1 do begin
    SumW := SumW + Wv[i];
    SumWY := SumWY + Wv[i] * Yv[i];
  end;
  if M.HasIntercept then Mu0 := SumWY / SumW else Mu0 := LinkInv(Lnk, 0);
  DevNull := 0;
  for i := 0 to n - 1 do DevNull := DevNull + DevUnit(Fam, Yv[i], Mu0, Wv[i]);
  M.NullDeviance := DevNull;
  if Fam = famGaussian then begin
    RSS := Dev;
    TSS := DevNull;
    if not M.HasIntercept then begin
      TSS := 0;
      for i := 0 to n - 1 do TSS := TSS + Wv[i] * Yv[i] * Yv[i];
    end;
    if TSS > 0 then M.RSquared := 1 - RSS / TSS else M.RSquared := NaN;
  end else if DevNull > 0 then
    M.RSquared := 1 - Dev / DevNull
  else
    M.RSquared := NaN;
  M.AdjRSquared := 1 - (1 - M.RSquared) * (n - Ord(M.HasIntercept)) / Max(M.DFResidual, 1e-8);
  M.FStat := NaN;
  M.FPValue := NaN;
  if (M.Kind = mkLM) and (p > Ord(M.HasIntercept)) and (Dev > 0) then begin
    if M.HasIntercept then TSS := DevNull
    else begin
      TSS := 0;
      for i := 0 to n - 1 do TSS := TSS + Wv[i] * Yv[i] * Yv[i];
    end;
    M.FStat := ((TSS - Dev) / (p - Ord(M.HasIntercept))) / (Dev / (n - p));
    M.FPValue := FDistUpperP(M.FStat, p - Ord(M.HasIntercept), n - p);
  end;
  LL := LogLikelihood(Fam, Yv, Mu, Wv, Dev);
  M.LogLik := LL;
  NPar := EdfTot + Ord(not M.ScaleKnown);
  M.AIC := -2 * LL + 2 * NPar;
  M.BIC := -2 * LL + Ln(n) * NPar;
  M.GCV := n * Dev / System.Sqr(Max(n - EdfTot, 1e-8));

  //the smooth terms
  for t := 0 to High(Pen) do begin
    k := Pen[t].TermIdx;
    nc := Pen[t].NCols;
    M.Terms[k].Lambda := Pen[t].Lambda;
    S := 0;
    for j := 0 to nc - 1 do S := S + EdfDiag[Pen[t].First + j];
    M.Terms[k].EDF := S;
    //Wald statistic, as mgcv forms it: in the space of the fitted function
    //f = Xj beta (through the Cholesky factor of Xj'Xj, so f's covariance
    //is Rj V Rj'), on the inverse of that covariance cut to rank round(EDF).
    //Cutting in the coefficients' own space would keep the wiggliest
    //directions and throw the trend away.
    SetLength(Ch, nc * nc);
    {$IFDEF STATS_LIB}
    if UseLib then begin
      //Xj'Xj straight from the term's columns of X, no copy
      cblas_dsyrk(CblasRowMajor, CblasLower, CblasTrans, nc, n, 1, XP + Pen[t].First, p, 0,
        @Ch[0], nc);
      for a := 0 to nc - 1 do
        for b := 0 to a - 1 do Ch[b * nc + a] := Ch[a * nc + b];
    end else
    {$ENDIF}
    for a := 0 to nc - 1 do
      for b := 0 to a do begin
        Proj := 0;
        for i := 0 to n - 1 do
          Proj := Proj + XP[i * p + Pen[t].First + a] * XP[i * p + Pen[t].First + b];
        Ch[a * nc + b] := Proj;
        Ch[b * nc + a] := Proj;
      end;
    Num := 0;                               //floor for a pivot of a nearly empty basis function
    for a := 0 to nc - 1 do Num := Max(Num, Ch[a * nc + a]);
    Num := 1e-12 * Num;
    CholDone := False;
    {$IFDEF STATS_LIB}
    if UseLib then begin
      //LAPACK's Cholesky, unless a pivot would need the floor below
      Scr := Copy(Ch, 0, nc * nc);
      if lapacke_dpotrf(CblasRowMajor, 'L', nc, @Scr[0], nc) = 0 then begin
        CholDone := True;
        for a := 0 to nc - 1 do
          if System.Sqr(Scr[a * nc + a]) <= Num then CholDone := False;
        if CholDone then Ch := Scr;
      end;
    end;
    {$ENDIF}
    if not CholDone then
    for a := 0 to nc - 1 do begin          //Cholesky: lower triangle becomes L
      for b := 0 to a do begin
        Proj := Ch[a * nc + b];
        for j := 0 to b - 1 do Proj := Proj - Ch[a * nc + j] * Ch[b * nc + j];
        if a = b then Ch[a * nc + a] := System.Sqrt(Max(Proj, Num))
        else Ch[a * nc + b] := Proj / Ch[b * nc + b];
      end;
    end;
    //Rj = L' is upper triangular: Rj[a,b] = Ch[b*nc+a] for b >= a
    SetLength(Bf, nc);
    for a := 0 to nc - 1 do begin
      Proj := 0;
      for b := a to nc - 1 do Proj := Proj + Ch[b * nc + a] * Beta[Pen[t].First + b];
      Bf[a] := Proj;
    end;
    SetLength(Tmp, nc * nc);               //Rj V
    for a := 0 to nc - 1 do
      for b := 0 to nc - 1 do begin
        Proj := 0;
        for j := a to nc - 1 do
          Proj := Proj + Ch[j * nc + a] * CP[(Pen[t].First + j) * p + Pen[t].First + b];
        Tmp[a * nc + b] := Proj;
      end;
    SetLength(Blk, nc * nc);               //(Rj V) Rj'
    for a := 0 to nc - 1 do
      for b := 0 to nc - 1 do begin
        Proj := 0;
        for j := b to nc - 1 do Proj := Proj + Tmp[a * nc + j] * Ch[j * nc + b];
        Blk[a * nc + b] := Proj;
      end;
    JacobiEig(Blk, nc, EVal, EVec);
    RankUse := EnsureRange(Round(S), 1, nc);
    M.Terms[k].RefDF := RankUse;
    Tst := 0;
    for ri := 1 to RankUse do begin
      //the largest remaining eigenvalue
      a := -1;
      for b := 0 to nc - 1 do
        if not IsNan(EVal[b]) and ((a < 0) or (EVal[b] > EVal[a])) then a := b;
      if (a < 0) or (EVal[a] <= 0) then Break;
      Proj := 0;
      for b := 0 to nc - 1 do Proj := Proj + EVec[b * nc + a] * Bf[b];
      Tst := Tst + Proj * Proj / EVal[a];
      EVal[a] := NaN;
    end;
    if M.ScaleKnown then begin
      M.Terms[k].Stat := Tst;
      M.Terms[k].PValue := ChiSqUpperP(Tst, RankUse);
    end else begin
      M.Terms[k].Stat := Tst / RankUse;
      M.Terms[k].PValue := FDistUpperP(Tst / RankUse, RankUse, M.DFResidual);
    end;
  end;
end;

{ ---- building the design from a table ------------------------------------- }

function FindLevel(const Levels: TVMStringArray; const S: string): Integer;
var
  i: Integer;
begin
  for i := 0 to High(Levels) do
    if Levels[i] = S then Exit(i);
  Result := -1;
end;

{ The design matrix of M's terms for the rows of T. Ok[r] is False where
  row r cannot be used (a missing value or an unknown factor level); its
  row of X is then left zero. }
procedure FillDesign(const M: TVMModel; const T: TVMDataTable; out X: TVMobj;
  out Ok: TBoolArray);
var
  n, r, ti, c, L, j, kv, nv, nc, Off, Stride: Integer;
  XP: PDouble;
  B: TVector;
  V: Double;
  Live: Boolean;
  Cs: array of Integer;
begin
  n := T.RowCount;
  if n = 0 then
    raise EVMStats.Create(UnitName_ + 'the table has no rows');
  X := TVMobj.Create(n, M.P);
  XP := X.DataPtr;
  SetLength(Ok, n);
  for r := 0 to n - 1 do Ok[r] := True;
  for ti := 0 to High(M.Terms) do begin
    if M.Terms[ti].Kind = tkIntercept then begin
      for r := 0 to n - 1 do XP[r * M.P + M.Terms[ti].FirstCol] := 1;
      Continue;
    end;
    if M.Terms[ti].Kind = tkInteraction then begin
      //the factors are indicators, so a row has at most one non-zero
      //column: the product of its continuous values
      nv := Length(M.Terms[ti].Vars);
      SetLength(Cs, nv);
      for kv := 0 to nv - 1 do begin
        Cs[kv] := T.ColIndex(M.Terms[ti].Vars[kv]);
        if Cs[kv] < 0 then
          raise EVMStats.CreateFmt(UnitName_ + 'the table has no column "%s"',
            [M.Terms[ti].Vars[kv]]);
        if (not M.Terms[ti].VarIsFactor[kv]) and (T.ColKind[Cs[kv]] <> ckContinuous) then
          raise EVMStats.CreateFmt(UnitName_ + 'column "%s" was continuous when the model ' +
            'was fitted', [M.Terms[ti].Vars[kv]]);
      end;
      for r := 0 to n - 1 do begin
        Off := 0;
        Stride := 1;
        V := 1;
        Live := True;
        for kv := 0 to nv - 1 do begin
          if T.IsMissing(r, Cs[kv]) then begin
            Ok[r] := False;
            Live := False;
            Break;
          end;
          if M.Terms[ti].VarIsFactor[kv] then begin
            L := FindLevel(M.Terms[ti].VarLevels[kv], T.Text(r, Cs[kv]));
            if L < 0 then begin
              Ok[r] := False;
              Live := False;
              Break;
            end;
            nc := Length(M.Terms[ti].VarLevels[kv]) - M.Terms[ti].VarFirstLevel[kv];
            if L < M.Terms[ti].VarFirstLevel[kv] then Live := False   //its reference level
            else Inc(Off, (L - M.Terms[ti].VarFirstLevel[kv]) * Stride);
            Stride := Stride * nc;
          end else
            V := V * T.Value[r, Cs[kv]];
        end;
        if Live then XP[r * M.P + M.Terms[ti].FirstCol + Off] := V;
      end;
      Continue;
    end;
    c := T.ColIndex(M.Terms[ti].Name);
    if c < 0 then
      raise EVMStats.CreateFmt(UnitName_ + 'the table has no column "%s"', [M.Terms[ti].Name]);
    case M.Terms[ti].Kind of
      tkLinear:
        begin
          if T.ColKind[c] <> ckContinuous then
            raise EVMStats.CreateFmt(UnitName_ + 'column "%s" was continuous when the model ' +
              'was fitted', [M.Terms[ti].Name]);
          for r := 0 to n - 1 do begin
            V := T.Value[r, c];
            if IsNan(V) then Ok[r] := False
            else XP[r * M.P + M.Terms[ti].FirstCol] := V;
          end;
        end;
      tkFactor:
        for r := 0 to n - 1 do begin
          if T.IsMissing(r, c) then begin
            Ok[r] := False;
            Continue;
          end;
          L := FindLevel(M.Terms[ti].Levels, T.Text(r, c));
          if L < 0 then Ok[r] := False
          else if L >= M.Terms[ti].FirstLevel then
            XP[r * M.P + M.Terms[ti].FirstCol + L - M.Terms[ti].FirstLevel] := 1;
        end;
      tkSmooth:
        begin
          if T.ColKind[c] <> ckContinuous then
            raise EVMStats.CreateFmt(UnitName_ + 'column "%s" was continuous when the model ' +
              'was fitted', [M.Terms[ti].Name]);
          SetLength(B, M.Terms[ti].K);
          for r := 0 to n - 1 do begin
            V := T.Value[r, c];
            if IsNan(V) then begin
              Ok[r] := False;
              Continue;
            end;
            BSplineRow(V, M.Terms[ti].XMin, M.Terms[ti].XMax, M.Terms[ti].K, B);
            ConstrainRow(B, M.Terms[ti].HouseV, M.Terms[ti].K,
              XP + r * M.P + M.Terms[ti].FirstCol);
            if Length(M.Terms[ti].Vars) = 0 then Continue;
            //in an interaction: times its factors' indicators and continuous values
            V := 1;
            for kv := 0 to High(M.Terms[ti].Vars) do begin
              nc := T.ColIndex(M.Terms[ti].Vars[kv]);
              if nc < 0 then
                raise EVMStats.CreateFmt(UnitName_ + 'the table has no column "%s"',
                  [M.Terms[ti].Vars[kv]]);
              if T.IsMissing(r, nc) then begin
                Ok[r] := False;
                Break;
              end;
              if M.Terms[ti].VarIsFactor[kv] then begin
                L := FindLevel(M.Terms[ti].VarLevels[kv], T.Text(r, nc));
                if L < 0 then begin
                  Ok[r] := False;
                  Break;
                end;
                if L <> M.Terms[ti].VarLevel[kv] then V := 0;
              end else
                V := V * T.Value[r, nc];
            end;
            for j := 0 to M.Terms[ti].NCols - 1 do
              XP[r * M.P + M.Terms[ti].FirstCol + j] := XP[r * M.P + M.Terms[ti].FirstCol + j] * V;
          end;
        end;
    end;
  end;
  //a row that cannot be used is left all zero
  for r := 0 to n - 1 do
    if not Ok[r] then
      for j := 0 to M.P - 1 do XP[r * M.P + j] := 0;
end;

function CountDistinct(const V: TVMobj): Integer;
var
  S: TVector;
  i: Integer;
begin
  S := SortedClean(V);
  Result := 0;
  for i := 0 to High(S) do
    if (i = 0) or (S[i] <> S[i - 1]) then Inc(Result);
end;

function FitTable(const T: TVMDataTable; const Formula: string; Kind: TVMModelKind;
  Family: TVMFamily; Link: TVMLink; const WeightsCol: string): TVMModel;
var
  FT: TFormulaTerms;
  Intercept, AllOthers, FullCodingUsed: Boolean;
  Used: TVMStringArray;
  TC: TVMDataTable;
  i, j, n, c, NT, P, L, NLev, kk, r, a, NCoef: Integer;
  Yv, Wv, B, Cm, V, TmpD: TVector;
  Pen: TPenBlocks;
  X: TVMobj;
  Ok: TBoolArray;
  XCol: TVMobj;
  Seen: TBoolArray;
  AllLev: TVMStringArray;
  Nrm, S, VV, TrX, TrS: Double;
  XP: PDouble;
  Delta: array[0..2] of Double;
  kv, nv, nc: Integer;
  Nm: string;
  Swap: TFormulaTerm;

  { The levels of categorical column Col that occur in the rows used }
  function SeenLevels(Col: Integer): TVMStringArray;
  var
    Every: TVMStringArray;
    Got: TBoolArray;
    q, Cnt: Integer;
  begin
    Every := TC.Levels(TC.ColName[Col]);
    SetLength(Got, Length(Every));
    for q := 0 to High(Got) do Got[q] := False;
    for q := 0 to n - 1 do Got[TC.Code[q, Col]] := True;
    SetLength(Result, Length(Every));
    Cnt := 0;
    for q := 0 to High(Every) do
      if Got[q] then begin
        Result[Cnt] := Every[q];
        Inc(Cnt);
      end;
    SetLength(Result, Cnt);
  end;

  { Is interaction Idx without its variable Skip also a term of the model? }
  function MarginPresent(Idx, Skip: Integer): Boolean;
  var
    q, u, w, Hits: Integer;
  begin
    Result := False;
    for q := 0 to High(FT) do begin
      if (q = Idx) or (FT[q].IsSmooth <> FT[Idx].IsSmooth) or
         (Length(FT[q].Vars) <> Length(FT[Idx].Vars) - 1) then Continue;
      Hits := 0;
      for u := 0 to High(FT[q].Vars) do
        for w := 0 to High(FT[Idx].Vars) do
          if (w <> Skip) and SameText(FT[q].Vars[u], FT[Idx].Vars[w]) and
             ((u = FT[q].SVar) = (w = FT[Idx].SVar)) then Inc(Hits);
      if Hits = Length(FT[q].Vars) then Exit(True);
    end;
  end;

  { Makes Result.Terms[NT] a smooth of column XName starting at coefficient
    P: its basis size, constraint and penalty. ByW, if given, is what
    multiplies the smooth in each row. }
  procedure BuildSmooth(const XName: string; KWant: Integer; const ByW: TVector);
  var
    r, j, a, kk: Integer;
    B, Cm, V, TmpD: TVector;
    XCol: TVMobj;
    Nrm, S, VV: Double;
    Delta: array[0..2] of Double;
  begin
    Result.Terms[NT].Kind := tkSmooth;
    XCol := TC.Numeric(XName);
    kk := Min(KWant, CountDistinct(XCol));
    if kk < 4 then
      raise EVMStats.CreateFmt(UnitName_ + 's(%s) : a smooth needs k >= 4 and at least 4 ' +
        'distinct values', [XName]);
    Result.Terms[NT].K := kk;
    Result.Terms[NT].NCols := kk - 1;
    Result.Terms[NT].XData := XCol;
    MaxMinValues(XCol, Result.Terms[NT].XMax, Result.Terms[NT].XMin);
    //column means of the basis over the data give the constraint
    SetLength(B, kk);
    SetLength(Cm, kk);
    for j := 0 to kk - 1 do Cm[j] := 0;
    for r := 0 to n - 1 do begin
      //in an interaction the smooth is centred over the rows it acts on
      if (ByW <> nil) and (ByW[r] = 0) then Continue;
      BSplineRow(XCol[r, 0], Result.Terms[NT].XMin, Result.Terms[NT].XMax, kk, B);
      for j := 0 to kk - 1 do Cm[j] := Cm[j] + B[j];
    end;
    Nrm := 0;
    for j := 0 to kk - 1 do begin
      Cm[j] := Cm[j] / n;
      Nrm := Nrm + Cm[j] * Cm[j];
    end;
    Nrm := System.Sqrt(Nrm);
    V := Copy(Cm, 0, kk);
    if V[0] >= 0 then V[0] := V[0] + Nrm else V[0] := V[0] - Nrm;
    Result.Terms[NT].HouseV := V;
    //second-difference penalty in the constrained coefficients
    SetLength(Pen, Length(Pen) + 1);
    a := High(Pen);
    Pen[a].TermIdx := NT;
    Pen[a].First := P;
    Pen[a].NCols := kk - 1;
    Pen[a].NRows := kk - 2;
    Pen[a].Rank := kk - 2;
    Pen[a].Lambda := 1;
    SetLength(Pen[a].D, (kk - 2) * (kk - 1));
    Delta[0] := 1; Delta[1] := -2; Delta[2] := 1;
    VV := 0;
    for j := 0 to kk - 1 do VV := VV + V[j] * V[j];
    SetLength(TmpD, kk);
    for r := 0 to kk - 3 do begin
      for j := 0 to kk - 1 do TmpD[j] := 0;
      for j := 0 to 2 do TmpD[r + j] := Delta[j];
      S := 0;
      for j := 0 to kk - 1 do S := S + TmpD[j] * V[j];
      S := 2 * S / VV;
      for j := 1 to kk - 1 do
        Pen[a].D[r * (kk - 1) + j - 1] := TmpD[j] - S * V[j];
    end;
  end;

  { 's(x):g:z': a smooth of x for each combination of its factors' levels,
    each times the continuous columns. Appends one term for each. }
  procedure SmoothInteraction(Idx: Integer);
  var
    nb, kv, q, r, c, Combo, Total, Rest, Lev, NLive: Integer;
    ByCol: TVMIntArray;
    ByVars: TVMStringArray;
    IsFac: array of Boolean;
    Levs: array of TVMStringArray;
    First, Pick: TVMIntArray;
    ByW: TVector;
    XName, Lbl: string;
  begin
    c := TC.Col(FT[Idx].Vars[FT[Idx].SVar]);
    XName := TC.ColName[c];
    if TC.ColKind[c] <> ckContinuous then
      raise EVMStats.CreateFmt(UnitName_ + 's(%s) : a smooth needs a continuous column', [XName]);
    nb := Length(FT[Idx].Vars) - 1;
    SetLength(ByCol, nb);
    SetLength(ByVars, nb);
    SetLength(IsFac, nb);
    SetLength(Levs, nb);
    SetLength(First, nb);
    SetLength(Pick, nb);
    Total := 1;
    q := 0;
    for kv := 0 to High(FT[Idx].Vars) do begin
      if kv = FT[Idx].SVar then Continue;
      ByCol[q] := TC.Col(FT[Idx].Vars[kv]);
      ByVars[q] := TC.ColName[ByCol[q]];
      IsFac[q] := TC.ColKind[ByCol[q]] = ckCategorical;
      First[q] := 0;
      if IsFac[q] then begin
        Levs[q] := SeenLevels(ByCol[q]);
        //the first level has no smooth of its own when the term without
        //this factor is in the model: the others are differences from it
        First[q] := Ord(MarginPresent(Idx, kv));
        if Length(Levs[q]) - First[q] = 0 then
          raise EVMStats.CreateFmt(UnitName_ + 'factor "%s" has only one level in the rows used',
            [ByVars[q]]);
        Total := Total * (Length(Levs[q]) - First[q]);
      end;
      Inc(q);
    end;
    SetLength(ByW, n);
    for Combo := 0 to Total - 1 do begin
      Rest := Combo;
      Lbl := '';
      for q := 0 to nb - 1 do begin
        if q > 0 then Lbl := Lbl + ':';
        Lbl := Lbl + ByVars[q];
        Pick[q] := -1;
        if IsFac[q] then begin
          Lev := Length(Levs[q]) - First[q];
          Pick[q] := First[q] + Rest mod Lev;
          Rest := Rest div Lev;
          Lbl := Lbl + Levs[q][Pick[q]];
        end;
      end;
      NLive := 0;
      for r := 0 to n - 1 do begin
        ByW[r] := 1;
        for q := 0 to nb - 1 do
          if IsFac[q] then begin
            if TC.Text(r, ByCol[q]) <> Levs[q][Pick[q]] then ByW[r] := 0;
          end else
            ByW[r] := ByW[r] * TC.Value[r, ByCol[q]];
        if ByW[r] <> 0 then Inc(NLive);
      end;
      if NLive = 0 then
        raise EVMStats.CreateFmt(UnitName_ + 's(%s):%s has no rows', [XName, Lbl]);
      if NT + 1 > Length(Result.Terms) then SetLength(Result.Terms, NT + 16);
      Result.Terms[NT] := Default(TVMTerm);
      Result.Terms[NT].FirstCol := P;
      Result.Terms[NT].Name := XName;
      Result.Terms[NT].Vars := Copy(ByVars, 0, nb);
      SetLength(Result.Terms[NT].VarIsFactor, nb);
      SetLength(Result.Terms[NT].VarLevels, nb);
      for q := 0 to nb - 1 do begin
        Result.Terms[NT].VarIsFactor[q] := IsFac[q];
        Result.Terms[NT].VarLevels[q] := Levs[q];
      end;
      Result.Terms[NT].VarFirstLevel := Copy(First, 0, nb);
      Result.Terms[NT].VarLevel := Copy(Pick, 0, nb);
      Result.Terms[NT].ByName := Lbl;
      Result.Terms[NT].ByData := ToColumn(ByW);
      BuildSmooth(XName, FT[Idx].K, ByW);
      Inc(P, Result.Terms[NT].NCols);
      Inc(NT);
    end;
  end;

begin
  Result := Default(TVMModel);
  Result.Kind := Kind;
  Result.Family := Family;
  Result.Link := Link;
  Result.Formula := Formula;
  ParseFormula(Formula, Result.Response, FT, Intercept, AllOthers);
  if not T.HasColumn(Result.Response) then
    raise EVMStats.CreateFmt(UnitName_ + 'the table has no column "%s"', [Result.Response]);
  if AllOthers then
    for i := 0 to T.ColCount - 1 do begin
      if SameText(T.ColName[i], Result.Response) or SameText(T.ColName[i], WeightsCol) then Continue;
      a := -1;
      for j := 0 to High(FT) do
        if (Length(FT[j].Vars) = 1) and SameText(FT[j].Name, T.ColName[i]) then a := j;
      if a >= 0 then Continue;
      SetLength(FT, Length(FT) + 1);
      FT[High(FT)].IsSmooth := False;
      FT[High(FT)].Name := T.ColName[i];
      FT[High(FT)].K := 10;
      SetLength(FT[High(FT)].Vars, 1);
      FT[High(FT)].Vars[0] := T.ColName[i];
      FT[High(FT)].SVar := -1;
    end;
  //lower-order terms first, otherwise in the order written
  for i := 1 to High(FT) do begin
    j := i;
    while (j > 0) and (Length(FT[j - 1].Vars) > Length(FT[j].Vars)) do begin
      Swap := FT[j]; FT[j] := FT[j - 1]; FT[j - 1] := Swap;
      Dec(j);
    end;
  end;
  SetLength(Used, 1);
  Used[0] := Result.Response;
  for i := 0 to High(FT) do begin
    if FT[i].IsSmooth and (Kind <> mkGAM) then
      raise EVMStats.Create(UnitName_ + 's() terms need FitGAM');
    for kv := 0 to High(FT[i].Vars) do begin
      if not T.HasColumn(FT[i].Vars[kv]) then
        raise EVMStats.CreateFmt(UnitName_ + 'the table has no column "%s"', [FT[i].Vars[kv]]);
      if SameText(FT[i].Vars[kv], Result.Response) then
        raise EVMStats.Create(UnitName_ + 'the response cannot also be a predictor');
      SetLength(Used, Length(Used) + 1);
      Used[High(Used)] := FT[i].Vars[kv];
    end;
  end;
  if WeightsCol <> '' then begin
    if not T.IsContinuous(WeightsCol) then
      raise EVMStats.Create(UnitName_ + 'the weights column must be continuous');
    SetLength(Used, Length(Used) + 1);
    Used[High(Used)] := WeightsCol;
  end;
  TC := T.CompleteCases(Used);
  n := TC.RowCount;
  Result.NDropped := T.RowCount - n;
  if n = 0 then
    raise EVMStats.Create(UnitName_ + 'no rows are complete in every variable of the model');

  //response and weights
  SetLength(Yv, n);
  SetLength(Wv, n);
  c := TC.Col(Result.Response);
  if TC.ColKind[c] = ckContinuous then
    for i := 0 to n - 1 do Yv[i] := TC.Value[i, c]
  else begin
    if (Family <> famBinomial) or (TC.LevelCount(Result.Response) <> 2) then
      raise EVMStats.CreateFmt(UnitName_ + 'response "%s" is categorical; only a two-level ' +
        'response with the binomial family can be', [Result.Response]);
    for i := 0 to n - 1 do Yv[i] := TC.Code[i, c];
  end;
  if WeightsCol <> '' then begin
    c := TC.Col(WeightsCol);
    for i := 0 to n - 1 do Wv[i] := TC.Value[i, c];
  end else
    for i := 0 to n - 1 do Wv[i] := 1;

  //the terms
  Result.HasIntercept := Intercept;
  NT := 0;
  P := 0;
  Pen := nil;
  FullCodingUsed := Intercept;
  SetLength(Result.Terms, Length(FT) + 1);
  if Intercept then begin
    Result.Terms[0] := Default(TVMTerm);
    Result.Terms[0].Kind := tkIntercept;
    Result.Terms[0].Name := '(Intercept)';
    Result.Terms[0].FirstCol := 0;
    Result.Terms[0].NCols := 1;
    NT := 1;
    P := 1;
  end;
  for i := 0 to High(FT) do begin
    if NT + 1 > Length(Result.Terms) then SetLength(Result.Terms, NT + 16);
    Result.Terms[NT] := Default(TVMTerm);
    Result.Terms[NT].FirstCol := P;
    if FT[i].IsSmooth and (Length(FT[i].Vars) > 1) then begin
      SmoothInteraction(i);
      Continue;
    end;
    if Length(FT[i].Vars) > 1 then begin
      Result.Terms[NT].Kind := tkInteraction;
      nv := Length(FT[i].Vars);
      SetLength(Result.Terms[NT].Vars, nv);
      SetLength(Result.Terms[NT].VarIsFactor, nv);
      SetLength(Result.Terms[NT].VarLevels, nv);
      SetLength(Result.Terms[NT].VarFirstLevel, nv);
      Result.Terms[NT].NCols := 1;
      Nm := '';
      for kv := 0 to nv - 1 do begin
        c := TC.Col(FT[i].Vars[kv]);
        Result.Terms[NT].Vars[kv] := TC.ColName[c];
        if kv > 0 then Nm := Nm + ':';
        Nm := Nm + TC.ColName[c];
        Result.Terms[NT].VarIsFactor[kv] := TC.ColKind[c] = ckCategorical;
        if not Result.Terms[NT].VarIsFactor[kv] then Continue;
        Result.Terms[NT].VarLevels[kv] := SeenLevels(c);
        //treatment coding only when the term without this factor is in the model
        Result.Terms[NT].VarFirstLevel[kv] := Ord(MarginPresent(i, kv));
        nc := Length(Result.Terms[NT].VarLevels[kv]) - Result.Terms[NT].VarFirstLevel[kv];
        if nc = 0 then
          raise EVMStats.CreateFmt(UnitName_ + 'factor "%s" has only one level in the rows used',
            [FT[i].Vars[kv]]);
        Result.Terms[NT].NCols := Result.Terms[NT].NCols * nc;
      end;
      Result.Terms[NT].Name := Nm;
      Inc(P, Result.Terms[NT].NCols);
      Inc(NT);
      Continue;
    end;
    Result.Terms[NT].Name := TC.ColName[TC.Col(FT[i].Name)];
    c := TC.Col(FT[i].Name);
    if TC.ColKind[c] = ckCategorical then begin
      if FT[i].IsSmooth then
        raise EVMStats.CreateFmt(UnitName_ + 's(%s) : a smooth needs a continuous column', [FT[i].Name]);
      Result.Terms[NT].Kind := tkFactor;
      //only the levels that occur in the rows used
      AllLev := TC.Levels(FT[i].Name);
      SetLength(Seen, Length(AllLev));
      for L := 0 to High(Seen) do Seen[L] := False;
      for r := 0 to n - 1 do Seen[TC.Code[r, c]] := True;
      NLev := 0;
      SetLength(Result.Terms[NT].Levels, Length(AllLev));
      for L := 0 to High(AllLev) do
        if Seen[L] then begin
          Result.Terms[NT].Levels[NLev] := AllLev[L];
          Inc(NLev);
        end;
      SetLength(Result.Terms[NT].Levels, NLev);
      if FullCodingUsed then Result.Terms[NT].FirstLevel := 1
      else begin
        Result.Terms[NT].FirstLevel := 0;
        FullCodingUsed := True;
      end;
      Result.Terms[NT].NCols := NLev - Result.Terms[NT].FirstLevel;
      if Result.Terms[NT].NCols = 0 then
        raise EVMStats.CreateFmt(UnitName_ + 'factor "%s" has only one level in the rows used',
          [FT[i].Name]);
    end
    else if FT[i].IsSmooth then begin
      BuildSmooth(FT[i].Name, FT[i].K, nil);
    end
    else begin
      Result.Terms[NT].Kind := tkLinear;
      Result.Terms[NT].NCols := 1;
    end;
    Inc(P, Result.Terms[NT].NCols);
    Inc(NT);
  end;
  SetLength(Result.Terms, NT);
  if P = 0 then
    raise EVMStats.Create(UnitName_ + 'the model has no terms');
  Result.P := P;

  //coefficient names
  SetLength(Result.CoefNames, P);
  NCoef := 0;
  for i := 0 to NT - 1 do
    case Result.Terms[i].Kind of
      tkIntercept, tkLinear:
        begin
          Result.CoefNames[NCoef] := Result.Terms[i].Name;
          Inc(NCoef);
        end;
      tkFactor:
        for L := Result.Terms[i].FirstLevel to High(Result.Terms[i].Levels) do begin
          Result.CoefNames[NCoef] := Result.Terms[i].Name + Result.Terms[i].Levels[L];
          Inc(NCoef);
        end;
      tkSmooth:
        for j := 1 to Result.Terms[i].NCols do begin
          Result.CoefNames[NCoef] := Format('%s.%d', [SmoothLabel(Result.Terms[i]), j]);
          Inc(NCoef);
        end;
      tkInteraction:
        for j := 0 to Result.Terms[i].NCols - 1 do begin
          a := j;
          Nm := '';
          for kv := 0 to High(Result.Terms[i].Vars) do begin
            if kv > 0 then Nm := Nm + ':';
            Nm := Nm + Result.Terms[i].Vars[kv];
            if Result.Terms[i].VarIsFactor[kv] then begin
              nc := Length(Result.Terms[i].VarLevels[kv]) - Result.Terms[i].VarFirstLevel[kv];
              Nm := Nm + Result.Terms[i].VarLevels[kv][Result.Terms[i].VarFirstLevel[kv] + a mod nc];
              a := a div nc;
            end;
          end;
          Result.CoefNames[NCoef] := Nm;
          Inc(NCoef);
        end;
    end;

  FillDesign(Result, TC, X, Ok);
  //each penalty scaled to the size of its block of X'X, so Lambda = 1 is a fair start
  XP := X.DataPtr;
  for a := 0 to High(Pen) do begin
    TrX := 0;
    for r := 0 to n - 1 do
      for j := 0 to Pen[a].NCols - 1 do
        TrX := TrX + System.Sqr(XP[r * P + Pen[a].First + j]);
    TrS := 0;
    for j := 0 to High(Pen[a].D) do TrS := TrS + System.Sqr(Pen[a].D[j]);
    S := System.Sqrt(TrX / TrS);
    for j := 0 to High(Pen[a].D) do Pen[a].D[j] := Pen[a].D[j] * S;
  end;
  FitEngine(X, Yv, Wv, Pen, Result);
end;

{ ---- public fitting functions --------------------------------------------- }

function FitLM(const T: TVMDataTable; const Formula: string;
  const WeightsCol: string): TVMModel;
begin
  Result := FitTable(T, Formula, mkLM, famGaussian, lnkIdentity, WeightsCol);
end;

function FitGLM(const T: TVMDataTable; const Formula: string; Family: TVMFamily;
  Link: TVMLink; const WeightsCol: string): TVMModel;
begin
  Result := FitTable(T, Formula, mkGLM, Family, Link, WeightsCol);
end;

function FitGAM(const T: TVMDataTable; const Formula: string; Family: TVMFamily;
  Link: TVMLink; const WeightsCol: string): TVMModel;
begin
  Result := FitTable(T, Formula, mkGAM, Family, Link, WeightsCol);
end;

{ A table x1 .. xP (and y, when Y is given) from matrix arguments }
function MatrixTable(const X: TVMobj; const Y: TVMobj; WithY: Boolean): TVMDataTable;
var
  j, i: Integer;
  ColV: TVector;
begin
  SetLength(ColV, X.Rows);
  for j := 0 to X.Cols - 1 do begin
    for i := 0 to X.Rows - 1 do ColV[i] := X[i, j];
    Result.AddContinuous('x' + IntToStr(j + 1), ColV);
  end;
  if WithY then begin
    assert(((Y.Rows = 1) or (Y.Cols = 1)) and (VecLen(Y) = X.Rows),
      UnitName_ + 'Y must be a vector with one element per row of X');
    Result.AddContinuous('y', ToArray(Y));
  end;
end;

function MatrixFormula(P: Integer; Intercept: Boolean; SmoothK: Integer): string;
var
  j: Integer;
begin
  Result := 'y ~ ';
  for j := 1 to P do begin
    if j > 1 then Result := Result + ' + ';
    if SmoothK > 0 then Result := Result + Format('s(x%d, k=%d)', [j, SmoothK])
    else Result := Result + 'x' + IntToStr(j);
  end;
  if not Intercept then Result := Result + ' - 1';
end;

function FitLM(const X, Y: TVMobj; Intercept: Boolean): TVMModel;
begin
  Result := FitLM(MatrixTable(X, Y, True), MatrixFormula(X.Cols, Intercept, 0), '');
end;

function FitGLM(const X, Y: TVMobj; Family: TVMFamily; Link: TVMLink;
  Intercept: Boolean): TVMModel;
begin
  Result := FitGLM(MatrixTable(X, Y, True), MatrixFormula(X.Cols, Intercept, 0), Family, Link, '');
end;

function FitGAM(const X, Y: TVMobj; K: Integer; Family: TVMFamily; Link: TVMLink): TVMModel;
begin
  assert(K >= 4, UnitName_ + 'FitGAM : K must be at least 4');
  Result := FitGAM(MatrixTable(X, Y, True), MatrixFormula(X.Cols, True, K), Family, Link, '');
end;

{ ---- residuals, influence, prediction ------------------------------------- }

function Residuals(const M: TVMModel; Kind: TVMResidualType): TVMobj;
var
  i: Integer;
  Yi, Mu, W, R, Dv: Double;
begin
  assert(M.N > 0, UnitName_ + 'Residuals : the model has not been fitted');
  Result := TVMobj.Create(M.N, 1);
  for i := 0 to M.N - 1 do begin
    Yi := M.Y[i, 0];
    Mu := M.Fitted[i, 0];
    W := M.Weights[i, 0];
    case Kind of
      rtResponse: R := Yi - Mu;
      rtPearson: R := (Yi - Mu) * System.Sqrt(W / VarFun(M.Family, Mu));
      rtWorking: R := (Yi - Mu) / MuEta(M.Link, M.LinPred[i, 0], Mu);
    else
      begin
        Dv := System.Sqrt(DevUnit(M.Family, Yi, Mu, W));
        if Yi < Mu then Dv := -Dv;
        R := Dv;
        if Kind = rtStandardized then
          R := R / System.Sqrt(M.Scale * Max(1 - M.Leverage[i, 0], 1e-12));
      end;
    end;
    Result[i, 0] := R;
  end;
end;

function CooksDistance(const M: TVMModel): TVMobj;
var
  i: Integer;
  H: Double;
  Pr: TVMobj;
begin
  Pr := Residuals(M, rtPearson);
  Result := TVMobj.Create(M.N, 1);
  for i := 0 to M.N - 1 do begin
    H := Min(M.Leverage[i, 0], 1 - 1e-12);
    Result[i, 0] := System.Sqr(Pr[i, 0]) * H / (M.Scale * M.EDF * System.Sqr(1 - H));
  end;
end;

function Predict(const M: TVMModel; const T: TVMDataTable; out SE: TVMobj;
  OnResponseScale: Boolean): TVMobj;
var
  X: TVMobj;
  Ok: TBoolArray;
  n, r, a, b, p: Integer;
  XP, CP, BP: PDouble;
  Eta, Vr, S, Mu: Double;
  XC: TVector;
begin
  assert(M.N > 0, UnitName_ + 'Predict : the model has not been fitted');
  XC := nil;
  FillDesign(M, T, X, Ok);
  n := T.RowCount;
  p := M.P;
  XP := X.DataPtr;
  CP := M.Cov.DataPtr;
  BP := M.Coef.DataPtr;
  Result := TVMobj.Create(n, 1);
  SE := TVMobj.Create(n, 1);
  {$IFDEF STATS_LIB}
  if StatsLibrariesInUse then begin
    SetLength(XC, n * p);    //X Cov; the variance of row r is its dot product with X's row
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, p, p, 1, XP, p, CP, p, 0, @XC[0], p);
  end;
  {$ENDIF}
  for r := 0 to n - 1 do begin
    if not Ok[r] then begin
      Result[r, 0] := NaN;
      SE[r, 0] := NaN;
      Continue;
    end;
    Eta := 0;
    for a := 0 to p - 1 do Eta := Eta + XP[r * p + a] * BP[a];
    Vr := 0;
    {$IFDEF STATS_LIB}
    if XC <> nil then
      Vr := cblas_ddot(p, @XC[r * p], 1, XP + r * p, 1)
    else
    {$ENDIF}
    for a := 0 to p - 1 do begin
      if XP[r * p + a] = 0 then Continue;
      S := 0;
      for b := 0 to p - 1 do S := S + CP[a * p + b] * XP[r * p + b];
      Vr := Vr + XP[r * p + a] * S;
    end;
    if OnResponseScale then begin
      Mu := LinkInv(M.Link, Eta);
      Result[r, 0] := Mu;
      SE[r, 0] := System.Sqrt(MaxD(Vr, 0)) * Abs(MuEta(M.Link, Eta, Mu));
    end else begin
      Result[r, 0] := Eta;
      SE[r, 0] := System.Sqrt(MaxD(Vr, 0));
    end;
  end;
end;

function Predict(const M: TVMModel; const T: TVMDataTable; OnResponseScale: Boolean): TVMobj;
var
  SE: TVMobj;
begin
  Result := Predict(M, T, SE, OnResponseScale);
end;

function Predict(const M: TVMModel; const X: TVMobj; OnResponseScale: Boolean): TVMobj;
var
  SE: TVMobj;
begin
  Result := Predict(M, MatrixTable(X, X, False), SE, OnResponseScale);
end;

{ ---- smooth terms --------------------------------------------------------- }

function SmoothTermIndex(const M: TVMModel; Index: Integer): Integer;
var
  i, k: Integer;
begin
  k := -1;
  for i := 0 to High(M.Terms) do
    if M.Terms[i].Kind = tkSmooth then begin
      Inc(k);
      if k = Index then Exit(i);
    end;
  raise EVMStats.CreateFmt(UnitName_ + 'the model has no smooth term %d', [Index]);
end;

function SmoothCount(const M: TVMModel): Integer;
var
  i: Integer;
begin
  Result := 0;
  for i := 0 to High(M.Terms) do
    if M.Terms[i].Kind = tkSmooth then Inc(Result);
end;

function SmoothName(const M: TVMModel; Index: Integer): string;
begin
  Result := M.Terms[SmoothTermIndex(M, Index)].Name;
end;

function SmoothLabel(const Trm: TVMTerm): string;
begin
  Result := 's(' + Trm.Name + ')';
  if Trm.ByName <> '' then Result := Result + ':' + Trm.ByName;
end;

function SmoothLabel(const M: TVMModel; Index: Integer): string;
begin
  Result := SmoothLabel(M.Terms[SmoothTermIndex(M, Index)]);
end;

function SmoothTerm(const M: TVMModel; Index: Integer): TVMTerm;
begin
  Result := M.Terms[SmoothTermIndex(M, Index)];
end;

{ The term's effect and its variance at one covariate value }
procedure SmoothAt(const M: TVMModel; const Trm: TVMTerm; XV: Double;
  var B, Bc: TVector; out Fit, Vr: Double);
var
  a, b2, nc, p: Integer;
  CP, BP: PDouble;
  S: Double;
begin
  nc := Trm.NCols;
  p := M.P;
  CP := M.Cov.DataPtr;
  BP := M.Coef.DataPtr;
  BSplineRow(XV, Trm.XMin, Trm.XMax, Trm.K, B);
  ConstrainRow(B, Trm.HouseV, Trm.K, @Bc[0]);
  Fit := 0;
  Vr := 0;
  for a := 0 to nc - 1 do begin
    Fit := Fit + Bc[a] * BP[Trm.FirstCol + a];
    S := 0;
    for b2 := 0 to nc - 1 do
      S := S + CP[(Trm.FirstCol + a) * p + Trm.FirstCol + b2] * Bc[b2];
    Vr := Vr + Bc[a] * S;
  end;
end;

procedure SmoothCurve(const M: TVMModel; Index: Integer; NPoints: Integer;
  out X, Fit, SE: TVMobj);
var
  Trm: TVMTerm;
  i: Integer;
  B, Bc: TVector;
  F, Vr, XV: Double;
begin
  assert(NPoints >= 2, UnitName_ + 'SmoothCurve : NPoints must be at least 2');
  Trm := M.Terms[SmoothTermIndex(M, Index)];
  SetLength(B, Trm.K);
  SetLength(Bc, Trm.NCols);
  X := TVMobj.Create(NPoints, 1);
  Fit := TVMobj.Create(NPoints, 1);
  SE := TVMobj.Create(NPoints, 1);
  for i := 0 to NPoints - 1 do begin
    XV := Trm.XMin + (Trm.XMax - Trm.XMin) * i / (NPoints - 1);
    SmoothAt(M, Trm, XV, B, Bc, F, Vr);
    X[i, 0] := XV;
    Fit[i, 0] := F;
    SE[i, 0] := System.Sqrt(MaxD(Vr, 0));
  end;
end;

procedure SmoothAtValues(const M: TVMModel; Index: Integer; const XValues: TVMobj;
  out Fit, SE: TVMobj);
var
  Trm: TVMTerm;
  i, n: Integer;
  B, Bc: TVector;
  F, Vr, XV: Double;
  XP: PDouble;
begin
  Trm := M.Terms[SmoothTermIndex(M, Index)];
  SetLength(B, Trm.K);
  SetLength(Bc, Trm.NCols);
  n := VecLen(XValues);
  XP := XValues.DataPtr;
  Fit := TVMobj.Create(n, 1);
  SE := TVMobj.Create(n, 1);
  for i := 0 to n - 1 do begin
    XV := XP[i];
    if IsNan(XV) then begin
      Fit[i, 0] := NaN;
      SE[i, 0] := NaN;
      Continue;
    end;
    XV := MinD(MaxD(XV, Trm.XMin), Trm.XMax);
    SmoothAt(M, Trm, XV, B, Bc, F, Vr);
    Fit[i, 0] := F;
    SE[i, 0] := System.Sqrt(MaxD(Vr, 0));
  end;
end;

{ In an interaction only the rows the smooth acts on are returned, and
  the residual is divided by what multiplies the smooth there }
procedure SmoothPartialResiduals(const M: TVMModel; Index: Integer;
  out X, PartialResid: TVMobj);
var
  Trm: TVMTerm;
  i, Cnt: Integer;
  B, Bc, XV, PV: TVector;
  F, Vr, By: Double;
  WR: TVMobj;
begin
  Trm := M.Terms[SmoothTermIndex(M, Index)];
  SetLength(B, Trm.K);
  SetLength(Bc, Trm.NCols);
  WR := Residuals(M, rtWorking);
  SetLength(XV, M.N);
  SetLength(PV, M.N);
  Cnt := 0;
  for i := 0 to M.N - 1 do begin
    By := 1;
    if Trm.ByName <> '' then By := Trm.ByData[i, 0];
    if By = 0 then Continue;
    SmoothAt(M, Trm, Trm.XData[i, 0], B, Bc, F, Vr);
    XV[Cnt] := Trm.XData[i, 0];
    PV[Cnt] := F + WR[i, 0] / By;
    Inc(Cnt);
  end;
  SetLength(XV, Cnt);
  SetLength(PV, Cnt);
  X := ToColumn(XV);
  PartialResid := ToColumn(PV);
end;

{ ---- summaries ------------------------------------------------------------ }

function PText(P: Double): string;
begin
  if IsNan(P) then Result := 'NA'
  else if P < 2e-16 then Result := '<2e-16'
  else Result := Format('%.4g', [P]);
end;

function Stars(P: Double): string;
begin
  if IsNan(P) then Result := ''
  else if P < 0.001 then Result := '***'
  else if P < 0.01 then Result := '**'
  else if P < 0.05 then Result := '*'
  else if P < 0.1 then Result := '.'
  else Result := '';
end;

function Summary(const M: TVMModel): TStringList;
var
  i, W, NPar: Integer;
  S: TVector;
  StatName: string;
  IsSmoothCoef: array of Boolean;
  j: Integer;
begin
  assert(M.N > 0, UnitName_ + 'Summary : the model has not been fitted');
  Result := TStringList.Create;
  case M.Kind of
    mkLM: Result.Add('Linear model');
    mkGLM: Result.Add('Generalised linear model');
  else
    Result.Add('Generalised additive model');
  end;
  Result.Add('Formula: ' + M.Formula);
  Result.Add(Format('Family: %s, link: %s', [FamilyName(M.Family), LinkName(M.Link)]));
  Result.Add('');
  S := SortedClean(Residuals(M, rtDeviance));
  if M.Kind = mkLM then Result.Add('Residuals:') else Result.Add('Deviance residuals:');
  Result.Add(Format('%10s %10s %10s %10s %10s', ['Min', '1Q', 'Median', '3Q', 'Max']));
  Result.Add(Format('%10.4g %10.4g %10.4g %10.4g %10.4g',
    [S[0], QuantileSorted(S, 0.25), QuantileSorted(S, 0.5), QuantileSorted(S, 0.75), S[High(S)]]));
  Result.Add('');
  SetLength(IsSmoothCoef, M.P);
  for i := 0 to M.P - 1 do IsSmoothCoef[i] := False;
  for i := 0 to High(M.Terms) do
    if M.Terms[i].Kind = tkSmooth then
      for j := 0 to M.Terms[i].NCols - 1 do IsSmoothCoef[M.Terms[i].FirstCol + j] := True;
  W := 12;
  for i := 0 to High(M.Terms) do
    if M.Terms[i].Kind = tkSmooth then W := Max(W, Length(SmoothLabel(M.Terms[i])) + 1);
  NPar := 0;
  for i := 0 to M.P - 1 do
    if not IsSmoothCoef[i] then begin
      W := Max(W, Length(M.CoefNames[i]) + 1);
      Inc(NPar);
    end;
  if M.ScaleKnown then StatName := 'z value' else StatName := 't value';
  if NPar > 0 then begin
    if M.Kind = mkGAM then Result.Add('Parametric coefficients:') else Result.Add('Coefficients:');
    Result.Add(Format('%-*s %12s %12s %9s %10s', [W, '', 'Estimate', 'Std. Error', StatName, 'Pr(>|.|)']));
    for i := 0 to M.P - 1 do
      if not IsSmoothCoef[i] then
        Result.Add(Format('%-*s %12.5g %12.5g %9.3f %10s %s', [W, M.CoefNames[i],
          M.Coef[i, 0], M.StdErr[i, 0], M.Stat[i, 0], PText(M.PValue[i, 0]),
          Stars(M.PValue[i, 0])]));
    Result.Add('');
  end;
  if SmoothCount(M) > 0 then begin
    Result.Add('Smooth terms (approximate significance):');
    if M.ScaleKnown then StatName := 'Chi.sq' else StatName := 'F';
    Result.Add(Format('%-*s %8s %7s %10s %10s %10s', [W, '', 'edf', 'Ref.df', StatName, 'p-value', 'lambda']));
    for i := 0 to High(M.Terms) do
      if M.Terms[i].Kind = tkSmooth then
        Result.Add(Format('%-*s %8.3f %7.0f %10.4g %10s %10.4g %s', [W, SmoothLabel(M.Terms[i]),
          M.Terms[i].EDF, M.Terms[i].RefDF, M.Terms[i].Stat, PText(M.Terms[i].PValue),
          M.Terms[i].Lambda, Stars(M.Terms[i].PValue)]));
    Result.Add('');
  end;
  Result.Add('Signif. codes:  *** 0.001  ** 0.01  * 0.05  . 0.1');
  Result.Add('');
  if M.Family = famGaussian then begin
    Result.Add(Format('Residual standard error: %.5g on %.5g degrees of freedom',
      [System.Sqrt(M.Scale), M.DFResidual]));
    Result.Add(Format('R-squared: %.4f,  adjusted R-squared: %.4f', [M.RSquared, M.AdjRSquared]));
    if not IsNan(M.FStat) then
      Result.Add(Format('F-statistic: %.5g on %d and %d DF,  p-value: %s',
        [M.FStat, M.P - Ord(M.HasIntercept), M.N - M.P, PText(M.FPValue)]));
  end else begin
    if M.ScaleKnown then Result.Add('Dispersion parameter taken to be 1')
    else Result.Add(Format('Dispersion parameter estimated as %.5g', [M.Scale]));
    Result.Add(Format('Null deviance:     %.5g on %d degrees of freedom',
      [M.NullDeviance, M.N - Ord(M.HasIntercept)]));
    Result.Add(Format('Residual deviance: %.5g on %.5g degrees of freedom', [M.Deviance, M.DFResidual]));
    Result.Add(Format('Deviance explained: %.1f%%', [100 * M.RSquared]));
  end;
  if M.Kind = mkGAM then
    Result.Add(Format('Effective degrees of freedom: %.3f,  GCV: %.5g', [M.EDF, M.GCV]));
  Result.Add(Format('AIC: %.5g,  BIC: %.5g,  log-likelihood: %.5g', [M.AIC, M.BIC, M.LogLik]));
  Result.Add(Format('Observations: %d', [M.N]));
  if M.NDropped > 0 then
    Result.Add(Format('(%d rows left out for missing values)', [M.NDropped]));
  if M.Kind <> mkLM then begin
    if M.Converged then Result.Add(Format('Converged in %d iterations', [M.Iterations]))
    else Result.Add(Format('NOT CONVERGED after %d iterations', [M.Iterations]));
  end;
end;

{ ---- testing a model on other data ---------------------------------------- }

function SafeDiv(A, B: Double): Double; inline;
begin
  if B = 0 then Result := NaN else Result := A / B;
end;

function NanZero(V: Double): Double; inline;
begin
  if IsNan(V) then Result := 0 else Result := V;
end;

{ Idx sorted so that Key[Idx[..]] ascends }
procedure SortIdxAsc(const Key: TVector; var Idx: TVMIntArray; L, R: Integer);
var
  a, b, Tmp: Integer;
  Piv: Double;
begin
  while L < R do begin
    a := L; b := R;
    Piv := Key[Idx[(L + R) div 2]];
    repeat
      while Key[Idx[a]] < Piv do Inc(a);
      while Key[Idx[b]] > Piv do Dec(b);
      if a <= b then begin
        Tmp := Idx[a]; Idx[a] := Idx[b]; Idx[b] := Tmp;
        Inc(a); Dec(b);
      end;
    until a > b;
    if b - L < R - a then begin
      SortIdxAsc(Key, Idx, L, b);
      L := a;
    end else begin
      SortIdxAsc(Key, Idx, a, R);
      R := b;
    end;
  end;
end;

function EvaluatePredictions(const Observed, Predicted: TVMobj; Family: TVMFamily;
  Threshold: Double; CalGroups: Integer): TVMEvaluation;
const
  Tiny = 1e-15;
var
  Ob, Pr, Lg: TVector;
  OP, PP: PDouble;
  n, i, g, G0, G1, NG, NPos, NNeg: Integer;
  SO, SP, SAbs, SSq, SOO, SPP, SOP, Dev, D, Mu, A, Q1, Q2, V, GO, GP, GN, Den: Double;
  DevOk: Boolean;
  Idx: TVMIntArray;
  FPR, TPR: TVMobj;
  Cal: TVMModel;
begin
  assert(VecLen(Observed) = VecLen(Predicted),
    UnitName_ + 'EvaluatePredictions : Observed and Predicted must be the same length');
  assert(CalGroups >= 2, UnitName_ + 'EvaluatePredictions : CalGroups must be at least 2');
  Result := Default(TVMEvaluation);
  Result.Family := Family;
  Result.Threshold := Threshold;
  OP := Observed.DataPtr;
  PP := Predicted.DataPtr;
  SetLength(Ob, VecLen(Observed));
  SetLength(Pr, Length(Ob));
  n := 0;
  for i := 0 to High(Ob) do
    if not (IsNan(OP[i]) or IsNan(PP[i])) then begin
      Ob[n] := OP[i];
      Pr[n] := PP[i];
      Inc(n);
    end;
  Result.NDropped := Length(Ob) - n;
  SetLength(Ob, n);
  SetLength(Pr, n);
  if n = 0 then
    raise EVMStats.Create(UnitName_ + 'EvaluatePredictions : no row has both an observed ' +
      'value and a prediction');
  Result.N := n;
  Result.Observed := ToColumn(Ob);
  Result.Predicted := ToColumn(Pr);

  SO := 0; SP := 0; SAbs := 0; SSq := 0;
  for i := 0 to n - 1 do begin
    SO := SO + Ob[i];
    SP := SP + Pr[i];
    SAbs := SAbs + Abs(Pr[i] - Ob[i]);
    SSq := SSq + System.Sqr(Pr[i] - Ob[i]);
  end;
  Result.MeanObserved := SO / n;
  Result.MeanPredicted := SP / n;
  Result.Bias := (SP - SO) / n;
  Result.MAE := SAbs / n;
  Result.MSE := SSq / n;
  Result.RMSE := System.Sqrt(Result.MSE);
  SOO := 0; SPP := 0; SOP := 0;
  for i := 0 to n - 1 do begin
    SOO := SOO + System.Sqr(Ob[i] - Result.MeanObserved);
    SPP := SPP + System.Sqr(Pr[i] - Result.MeanPredicted);
    SOP := SOP + (Ob[i] - Result.MeanObserved) * (Pr[i] - Result.MeanPredicted);
  end;
  Result.RSquared := NaN;
  if SOO > 0 then Result.RSquared := 1 - SSq / SOO;
  Result.Correlation := NaN;
  if (SOO > 0) and (SPP > 0) then Result.Correlation := SOP / System.Sqrt(SOO * SPP);

  //the deviance; NaN when an observation or a prediction is outside the family's range
  Dev := 0;
  DevOk := True;
  Result.IsBinary := Family = famBinomial;
  NPos := 0;
  for i := 0 to n - 1 do begin
    Mu := Pr[i];
    case Family of
      famBinomial:
        begin
          if (Ob[i] < 0) or (Ob[i] > 1) or (Mu < 0) or (Mu > 1) then DevOk := False;
          if (Ob[i] <> 0) and (Ob[i] <> 1) then Result.IsBinary := False;
          if Ob[i] = 1 then Inc(NPos);
          Mu := MinD(MaxD(Mu, Tiny), 1 - Tiny);
        end;
      famPoisson:
        if (Ob[i] < 0) or (Mu <= 0) then DevOk := False;
      famGamma:
        if (Ob[i] <= 0) or (Mu <= 0) then DevOk := False;
    end;
    if not DevOk then Break;
    Dev := Dev + DevUnit(Family, Ob[i], Mu, 1);
  end;
  if DevOk then begin
    Result.Deviance := Dev;
    Result.MeanDeviance := Dev / n;
  end else begin
    Result.Deviance := NaN;
    Result.MeanDeviance := NaN;
    Result.IsBinary := False;
  end;

  Result.AUC := NaN; Result.AUCStdErr := NaN; Result.AUCLower := NaN; Result.AUCUpper := NaN;
  Result.Brier := NaN; Result.LogLoss := NaN;
  Result.CalIntercept := NaN; Result.CalSlope := NaN;
  Result.HLStat := NaN; Result.HLDF := NaN; Result.HLPValue := NaN;
  Result.Accuracy := NaN; Result.Sensitivity := NaN; Result.Specificity := NaN;
  Result.PPV := NaN; Result.NPV := NaN; Result.Precision := NaN; Result.Recall := NaN;
  Result.F1 := NaN; Result.BalancedAccuracy := NaN;
  Result.Precision0 := NaN; Result.Recall0 := NaN; Result.F10 := NaN;
  Result.MacroPrecision := NaN; Result.MacroRecall := NaN; Result.MacroF1 := NaN;
  Result.WeightedPrecision := NaN; Result.WeightedRecall := NaN; Result.WeightedF1 := NaN;
  if not Result.IsBinary then Exit;

  NNeg := n - NPos;
  Result.NEvents := NPos;
  Result.Brier := Result.MSE;
  Result.LogLoss := Dev / (2 * n);

  if (NPos > 0) and (NNeg > 0) then begin
    A := ROCCurve(Result.Predicted, Result.Observed, FPR, TPR);
    Result.AUC := A;
    Q1 := A / (2 - A);
    Q2 := 2 * A * A / (1 + A);
    V := (A * (1 - A) + (NPos - 1) * (Q1 - A * A) + (NNeg - 1) * (Q2 - A * A)) / (1.0 * NPos * NNeg);
    Result.AUCStdErr := System.Sqrt(MaxD(V, 0));
    Result.AUCLower := MaxD(A - 1.959963984540054 * Result.AUCStdErr, 0);
    Result.AUCUpper := MinD(A + 1.959963984540054 * Result.AUCStdErr, 1);

    //calibration intercept and slope; left NaN where the regression cannot be fitted
    SetLength(Lg, n);
    for i := 0 to n - 1 do begin
      Mu := MinD(MaxD(Pr[i], Tiny), 1 - Tiny);
      Lg[i] := Ln(Mu / (1 - Mu));
    end;
    try
      Cal := FitGLM(ToColumn(Lg), Result.Observed, famBinomial);
      if Cal.Converged then begin
        Result.CalIntercept := Cal.Coef[0, 0];
        Result.CalSlope := Cal.Coef[1, 0];
      end;
    except
      on EVMStats do ;
    end;
  end;

  //groups of equal size by predicted probability
  NG := Min(CalGroups, n);
  Result.CalGroups := NG;
  Result.CalN := TVMobj.Create(NG, 1);
  Result.CalPredicted := TVMobj.Create(NG, 1);
  Result.CalObserved := TVMobj.Create(NG, 1);
  SetLength(Idx, n);
  for i := 0 to n - 1 do Idx[i] := i;
  SortIdxAsc(Pr, Idx, 0, n - 1);
  Result.HLStat := 0;
  for g := 0 to NG - 1 do begin
    G0 := (Int64(g) * n) div NG;
    G1 := (Int64(g + 1) * n) div NG - 1;
    GN := G1 - G0 + 1;
    GO := 0; GP := 0;
    for i := G0 to G1 do begin
      GO := GO + Ob[Idx[i]];
      GP := GP + Pr[Idx[i]];
    end;
    Result.CalN[g, 0] := GN;
    Result.CalPredicted[g, 0] := GP / GN;
    Result.CalObserved[g, 0] := GO / GN;
    Den := GP * (1 - GP / GN);
    if Den > 0 then Result.HLStat := Result.HLStat + System.Sqr(GO - GP) / Den
    else if GO <> GP then Result.HLStat := Infinity;
  end;
  Result.HLDF := NG;   //EvaluateModel takes 2 off for the fitted rows
  Result.HLPValue := ChiSqUpperP(Result.HLStat, Result.HLDF);

  for i := 0 to n - 1 do
    if Pr[i] >= Threshold then begin
      if Ob[i] = 1 then Inc(Result.TP) else Inc(Result.FP);
    end else begin
      if Ob[i] = 1 then Inc(Result.FN) else Inc(Result.TN);
    end;
  Result.Accuracy := (Result.TP + Result.TN) / n;
  Result.Sensitivity := SafeDiv(Result.TP, Result.TP + Result.FN);
  Result.Specificity := SafeDiv(Result.TN, Result.TN + Result.FP);
  Result.PPV := SafeDiv(Result.TP, Result.TP + Result.FP);
  Result.NPV := SafeDiv(Result.TN, Result.TN + Result.FN);
  Result.Precision := Result.PPV;
  Result.Recall := Result.Sensitivity;
  Result.F1 := SafeDiv(2 * Result.TP, 2 * Result.TP + Result.FP + Result.FN);
  Result.BalancedAccuracy := (Result.Sensitivity + Result.Specificity) / 2;
  Result.Precision0 := Result.NPV;
  Result.Recall0 := Result.Specificity;
  Result.F10 := SafeDiv(2 * Result.TN, 2 * Result.TN + Result.FN + Result.FP);
  A := NPos / n;   //class 1's share of the rows
  Result.MacroPrecision := (NanZero(Result.Precision) + NanZero(Result.Precision0)) / 2;
  Result.MacroRecall := (NanZero(Result.Recall) + NanZero(Result.Recall0)) / 2;
  Result.MacroF1 := (NanZero(Result.F1) + NanZero(Result.F10)) / 2;
  Result.WeightedPrecision := A * NanZero(Result.Precision) + (1 - A) * NanZero(Result.Precision0);
  Result.WeightedRecall := A * NanZero(Result.Recall) + (1 - A) * NanZero(Result.Recall0);
  Result.WeightedF1 := A * NanZero(Result.F1) + (1 - A) * NanZero(Result.F10);
end;

function EvaluateModel(const M: TVMModel; const Test: TVMDataTable; Threshold: Double;
  CalGroups: Integer): TVMEvaluation;
var
  Pred, Obs: TVMobj;
  c, r: Integer;
begin
  assert(M.N > 0, UnitName_ + 'EvaluateModel : the model has not been fitted');
  if not Test.HasColumn(M.Response) then
    raise EVMStats.CreateFmt(UnitName_ + 'EvaluateModel : the table has no column "%s"', [M.Response]);
  Pred := Predict(M, Test);
  c := Test.Col(M.Response);
  if Test.ColKind[c] = ckContinuous then Obs := Test.Numeric(M.Response)
  else begin
    if (M.Family <> famBinomial) or (Test.LevelCount(M.Response) <> 2) then
      raise EVMStats.CreateFmt(UnitName_ + 'EvaluateModel : response "%s" is categorical; only a ' +
        'two-level response with the binomial family can be', [M.Response]);
    Obs := TVMobj.Create(Test.RowCount, 1);
    for r := 0 to Test.RowCount - 1 do
      if Test.Code[r, c] < 0 then Obs[r, 0] := NaN else Obs[r, 0] := Test.Code[r, c];
  end;
  Result := EvaluatePredictions(Obs, Pred, M.Family, Threshold, CalGroups);
end;

function EvaluateModel(const M: TVMModel; const X, Y: TVMobj; Threshold: Double;
  CalGroups: Integer): TVMEvaluation;
begin
  assert(M.N > 0, UnitName_ + 'EvaluateModel : the model has not been fitted');
  assert(VecLen(Y) = X.Rows, UnitName_ + 'EvaluateModel : Y needs one element per row of X');
  Result := EvaluatePredictions(Y, Predict(M, X), M.Family, Threshold, CalGroups);
end;

function EvaluateModel(const M: TVMModel; Threshold: Double; CalGroups: Integer): TVMEvaluation;
begin
  assert(M.N > 0, UnitName_ + 'EvaluateModel : the model has not been fitted');
  Result := EvaluatePredictions(M.Y, M.Fitted, M.Family, Threshold, CalGroups);
  Result.InSample := True;
  if Result.IsBinary and (Result.CalGroups > 2) then begin
    Result.HLDF := Result.CalGroups - 2;
    Result.HLPValue := ChiSqUpperP(Result.HLStat, Result.HLDF);
  end;
end;

function YoudenThreshold(const Score, Outcome: TVMobj): Double;
var
  Sc, Oc: TVector;
  Idx: TVMIntArray;
  n, i, k, NPos, NNeg, TP, FP: Integer;
  J, Best: Double;
begin
  assert(VecLen(Score) = VecLen(Outcome), UnitName_ + 'YoudenThreshold : Score and Outcome must be the same length');
  Sc := ToArray(Score);
  Oc := ToArray(Outcome);
  n := Length(Sc);
  SetLength(Idx, n);
  NPos := 0;
  for i := 0 to n - 1 do begin
    if IsNan(Sc[i]) or IsNan(Oc[i]) then
      raise EVMStats.Create(UnitName_ + 'YoudenThreshold : the data have a missing value');
    Idx[i] := i;
    if Oc[i] > 0.5 then Inc(NPos);
  end;
  NNeg := n - NPos;
  if (NPos = 0) or (NNeg = 0) then
    raise EVMStats.Create(UnitName_ + 'YoudenThreshold : the outcome needs both 0s and 1s');
  SortIdxAsc(Sc, Idx, 0, n - 1);
  //down through the distinct scores, each in turn the lowest one called a 1
  TP := 0; FP := 0;
  Best := -1;
  Result := Sc[Idx[n - 1]];
  k := n - 1;
  while k >= 0 do begin
    i := k;
    while (i >= 0) and (Sc[Idx[i]] = Sc[Idx[k]]) do begin
      if Oc[Idx[i]] > 0.5 then Inc(TP) else Inc(FP);
      Dec(i);
    end;
    J := TP / NPos - FP / NNeg;
    if J > Best then begin
      Best := J;
      Result := Sc[Idx[k]];
    end;
    k := i;
  end;
end;

function YoudenThreshold(const M: TVMModel): Double;
begin
  if M.Family <> famBinomial then
    raise EVMStats.Create(UnitName_ + 'YoudenThreshold : the model is not binomial');
  Result := YoudenThreshold(M.Fitted, M.Y);
end;

function NumOrNA(const Fmt: string; V: Double): string;
begin
  if IsNan(V) then Result := 'NA' else Result := Format(Fmt, [V]);
end;

function Summary(const E: TVMEvaluation): TStringList;
var
  g: Integer;
begin
  assert(E.N > 0, UnitName_ + 'Summary : nothing has been evaluated');
  Result := TStringList.Create;
  if E.InSample then Result.Add(Format('Performance on the %d rows the model was fitted to', [E.N]))
  else Result.Add(Format('Performance on %d rows', [E.N]));
  if E.NDropped > 0 then
    Result.Add(Format('(%d rows left out: no prediction or no observed value)', [E.NDropped]));
  Result.Add(Format('Family: %s', [FamilyName(E.Family)]));
  Result.Add('');
  if E.IsBinary then begin
    Result.Add(Format('Observed rate        %8.4f   (%d of %d)', [E.MeanObserved, E.NEvents, E.N]));
    Result.Add(Format('Mean prediction      %8.4f', [E.MeanPredicted]));
    Result.Add(Format('ROC area             %8s   (95%% interval %s to %s)',
      [NumOrNA('%.4f', E.AUC), NumOrNA('%.4f', E.AUCLower), NumOrNA('%.4f', E.AUCUpper)]));
    Result.Add(Format('Brier score          %8.4f', [E.Brier]));
    Result.Add(Format('Log loss             %8.4f   (deviance %.5g)', [E.LogLoss, E.Deviance]));
    Result.Add(Format('Calibration          intercept %s, slope %s',
      [NumOrNA('%.3f', E.CalIntercept), NumOrNA('%.3f', E.CalSlope)]));
    Result.Add(Format('Hosmer-Lemeshow      chi-squared %.4g on %.0f df, p = %s',
      [E.HLStat, E.HLDF, PText(E.HLPValue)]));
    Result.Add('');
    Result.Add(Format('Calling a prediction of %.3g or more a 1:', [E.Threshold]));
    Result.Add(Format('%14s %12s %12s', ['', 'predicted 0', 'predicted 1']));
    Result.Add(Format('%14s %12d %12d', ['observed 0', E.TN, E.FP]));
    Result.Add(Format('%14s %12d %12d', ['observed 1', E.FN, E.TP]));
    Result.Add(Format('Accuracy %s,  sensitivity %s,  specificity %s',
      [NumOrNA('%.4f', E.Accuracy), NumOrNA('%.4f', E.Sensitivity), NumOrNA('%.4f', E.Specificity)]));
    Result.Add(Format('Positive predictive value %s,  negative %s',
      [NumOrNA('%.4f', E.PPV), NumOrNA('%.4f', E.NPV)]));
    Result.Add('');
    Result.Add(Format('%-14s %10s %10s %10s %8s', ['', 'precision', 'recall', 'F1', 'rows']));
    Result.Add(Format('%-14s %10s %10s %10s %8d', ['class 0', NumOrNA('%.4f', E.Precision0),
      NumOrNA('%.4f', E.Recall0), NumOrNA('%.4f', E.F10), E.N - E.NEvents]));
    Result.Add(Format('%-14s %10s %10s %10s %8d', ['class 1', NumOrNA('%.4f', E.Precision),
      NumOrNA('%.4f', E.Recall), NumOrNA('%.4f', E.F1), E.NEvents]));
    Result.Add(Format('%-14s %10.4f %10.4f %10.4f %8d', ['macro avg', E.MacroPrecision,
      E.MacroRecall, E.MacroF1, E.N]));
    Result.Add(Format('%-14s %10.4f %10.4f %10.4f %8d', ['weighted avg', E.WeightedPrecision,
      E.WeightedRecall, E.WeightedF1, E.N]));
    Result.Add('');
    Result.Add('By predicted probability, in groups of equal size:');
    Result.Add(Format('%6s %7s %11s %10s', ['group', 'n', 'predicted', 'observed']));
    for g := 0 to E.CalGroups - 1 do
      Result.Add(Format('%6d %7.0f %11.4f %10.4f',
        [g + 1, E.CalN[g, 0], E.CalPredicted[g, 0], E.CalObserved[g, 0]]));
  end else begin
    Result.Add(Format('Mean observed        %10.5g', [E.MeanObserved]));
    Result.Add(Format('Mean prediction      %10.5g', [E.MeanPredicted]));
    Result.Add(Format('Bias (pred - obs)    %10.5g', [E.Bias]));
    Result.Add(Format('Mean absolute error  %10.5g', [E.MAE]));
    Result.Add(Format('Root mean sq. error  %10.5g', [E.RMSE]));
    Result.Add(Format('R-squared            %10s', [NumOrNA('%.4f', E.RSquared)]));
    Result.Add(Format('Correlation          %10s', [NumOrNA('%.4f', E.Correlation)]));
    if E.Family <> famGaussian then
      Result.Add(Format('Deviance             %10s   (%s a row)',
        [NumOrNA('%.5g', E.Deviance), NumOrNA('%.5g', E.MeanDeviance)]));
  end;
end;

function EvaluationTable(const Evals: array of TVMEvaluation;
  const Names: array of string): TStringList;
const
  LW = 24;
var
  W, k: Integer;
  Binary: Boolean;

  procedure Row(const ALabel: string; Which: Integer; const Fmt: string);
  var
    q: Integer;
    Line: string;
    V: Double;
  begin
    Line := Format('%-*s', [LW, ALabel]);
    for q := 0 to High(Evals) do begin
      case Which of
        0: V := Evals[q].N;
        1: V := Evals[q].MeanObserved;
        2: V := Evals[q].MeanPredicted;
        3: V := Evals[q].AUC;
        4: V := Evals[q].AUCLower;
        5: V := Evals[q].AUCUpper;
        6: V := Evals[q].Brier;
        7: V := Evals[q].LogLoss;
        8: V := Evals[q].CalIntercept;
        9: V := Evals[q].CalSlope;
        10: V := Evals[q].HLPValue;
        11: V := Evals[q].Threshold;
        12: V := Evals[q].Accuracy;
        13: V := Evals[q].Sensitivity;
        14: V := Evals[q].Specificity;
        15: V := Evals[q].PPV;
        16: V := Evals[q].NPV;
        17: V := Evals[q].F1;
        18: V := Evals[q].Bias;
        19: V := Evals[q].MAE;
        20: V := Evals[q].RMSE;
        21: V := Evals[q].RSquared;
        22: V := Evals[q].Correlation;
        23: V := Evals[q].MeanDeviance;
        24: V := Evals[q].Precision;
        25: V := Evals[q].Recall;
        26: V := Evals[q].Precision0;
        27: V := Evals[q].Recall0;
        28: V := Evals[q].F10;
        29: V := Evals[q].MacroPrecision;
        30: V := Evals[q].MacroRecall;
        31: V := Evals[q].MacroF1;
        32: V := Evals[q].WeightedPrecision;
        33: V := Evals[q].WeightedRecall;
        34: V := Evals[q].WeightedF1;
      else V := NaN;
      end;
      Line := Line + Format(' %*s', [W, NumOrNA(Fmt, V)]);
    end;
    Result.Add(Line);
  end;

begin
  assert(Length(Evals) > 0, UnitName_ + 'EvaluationTable : nothing to tabulate');
  assert(Length(Names) = Length(Evals), UnitName_ + 'EvaluationTable : one name for each evaluation');
  Result := TStringList.Create;
  W := 10;
  Binary := True;
  for k := 0 to High(Evals) do begin
    assert(Evals[k].N > 0, UnitName_ + 'EvaluationTable : an evaluation is empty');
    W := Max(W, Length(Names[k]));
    Binary := Binary and Evals[k].IsBinary;
  end;
  Result.Add(Format('%-*s', [LW, '']));
  for k := 0 to High(Evals) do
    Result[0] := Result[0] + Format(' %*s', [W, Names[k]]);
  Row('Rows', 0, '%.0f');
  if Binary then begin
    Row('Observed rate', 1, '%.4f');
    Row('Mean prediction', 2, '%.4f');
    Row('ROC area', 3, '%.4f');
    Row('  95% from', 4, '%.4f');
    Row('  to', 5, '%.4f');
    Row('Brier score', 6, '%.4f');
    Row('Log loss', 7, '%.4f');
    Row('Calibration intercept', 8, '%.3f');
    Row('Calibration slope', 9, '%.3f');
    Row('Hosmer-Lemeshow p', 10, '%.3g');
    Row('Threshold', 11, '%.3g');
    Row('  accuracy', 12, '%.4f');
    Row('  sensitivity', 13, '%.4f');
    Row('  specificity', 14, '%.4f');
    Row('  pos. pred. value', 15, '%.4f');
    Row('  neg. pred. value', 16, '%.4f');
    Row('  class 1 precision', 24, '%.4f');
    Row('  class 1 recall', 25, '%.4f');
    Row('  class 1 F1', 17, '%.4f');
    Row('  class 0 precision', 26, '%.4f');
    Row('  class 0 recall', 27, '%.4f');
    Row('  class 0 F1', 28, '%.4f');
    Row('  macro precision', 29, '%.4f');
    Row('  macro recall', 30, '%.4f');
    Row('  macro F1', 31, '%.4f');
    Row('  weighted precision', 32, '%.4f');
    Row('  weighted recall', 33, '%.4f');
    Row('  weighted F1', 34, '%.4f');
  end else begin
    Row('Mean observed', 1, '%.5g');
    Row('Mean prediction', 2, '%.5g');
    Row('Bias (pred - obs)', 18, '%.5g');
    Row('Mean absolute error', 19, '%.5g');
    Row('Root mean sq. error', 20, '%.5g');
    Row('R-squared', 21, '%.4f');
    Row('Correlation', 22, '%.4f');
    Row('Deviance a row', 23, '%.5g');
  end;
end;

{ ---- loess ---------------------------------------------------------------- }

{ Local fit at X0 from the data sorted by X (SX, SY) with robustness
  weights RW. Fit is the fitted value, SumL2 the squared length of the
  smoother's row there, and LSelf the row's own weight on observation
  SelfIdx (pass -1 for a point that is not an observation). }
procedure LoessAt(const SX, SY, RW: TVector; Q, Degree: Integer; Span, X0: Double;
  SelfIdx: Integer; out Fit, SumL2, LSelf: Double);
var
  n, Lo, Hi, Mid, i, d, a, b, c, Piv: Integer;
  H, U, W, Up, T, MaxP, SumW, SumWY: Double;
  Mm: array[0..2, 0..3] of Double;
  Mom: array[0..4] of Double;
  Cf: array[0..2] of Double;
  Singular: Boolean;
  Wts: TVector;
begin
  n := Length(SX);
  //the Q nearest: start at the insertion point and grow towards the nearer side
  Lo := 0; Hi := n;
  while Lo < Hi do begin
    Mid := (Lo + Hi) div 2;
    if SX[Mid] < X0 then Lo := Mid + 1 else Hi := Mid;
  end;
  Hi := Lo - 1;   //window is Lo .. Hi, empty to begin with
  for i := 1 to Q do
    if Lo = 0 then Inc(Hi)
    else if Hi = n - 1 then Dec(Lo)
    else if X0 - SX[Lo - 1] <= SX[Hi + 1] - X0 then Dec(Lo)
    else Inc(Hi);
  H := Max(X0 - SX[Lo], SX[Hi] - X0);
  if Span > 1 then H := H * Span;
  if H <= 0 then H := 1;
  SetLength(Wts, Hi - Lo + 1);
  SumW := 0; SumWY := 0;
  for i := Lo to Hi do begin
    U := Abs(SX[i] - X0) / H;
    //a point at the edge of the window keeps a little weight when the
    //span is the whole data, so the fit cannot run out of points
    if U >= 1 then W := 0
    else begin
      T := 1 - U * U * U;
      W := T * T * T;
    end;
    W := W * RW[i];
    Wts[i - Lo] := W;
    SumW := SumW + W;
    SumWY := SumWY + W * SY[i];
  end;
  Fit := NaN; SumL2 := 0; LSelf := 0;
  if SumW <= 0 then begin
    //every weight is zero (robustness has discarded the lot): the plain mean
    Fit := 0;
    for i := Lo to Hi do Fit := Fit + SY[i];
    Fit := Fit / (Hi - Lo + 1);
    SumL2 := 1 / (Hi - Lo + 1);
    if (SelfIdx >= Lo) and (SelfIdx <= Hi) then LSelf := 1 / (Hi - Lo + 1);
    Exit;
  end;
  d := Degree;
  repeat
    //moments of the scaled distances
    for a := 0 to 2 * d do Mom[a] := 0;
    for i := Lo to Hi do begin
      W := Wts[i - Lo];
      if W = 0 then Continue;
      U := (SX[i] - X0) / H;
      Up := W;
      for a := 0 to 2 * d do begin
        Mom[a] := Mom[a] + Up;
        Up := Up * U;
      end;
    end;
    //solve Mm c = e1: c is the first row of the inverse
    for a := 0 to d do begin
      for b := 0 to d do Mm[a, b] := Mom[a + b];
      Mm[a, d + 1] := Ord(a = 0);
    end;
    Singular := False;
    for a := 0 to d do begin
      Piv := a;
      MaxP := Abs(Mm[a, a]);
      for b := a + 1 to d do
        if Abs(Mm[b, a]) > MaxP then begin
          MaxP := Abs(Mm[b, a]);
          Piv := b;
        end;
      if MaxP <= 1e-10 * Mom[0] then begin
        Singular := True;
        Break;
      end;
      if Piv <> a then
        for c := 0 to d + 1 do begin
          T := Mm[a, c]; Mm[a, c] := Mm[Piv, c]; Mm[Piv, c] := T;
        end;
      for b := a + 1 to d do begin
        T := Mm[b, a] / Mm[a, a];
        for c := a to d + 1 do Mm[b, c] := Mm[b, c] - T * Mm[a, c];
      end;
    end;
    if not Singular then begin
      for a := d downto 0 do begin
        T := Mm[a, d + 1];
        for b := a + 1 to d do T := T - Mm[a, b] * Cf[b];
        Cf[a] := T / Mm[a, a];
      end;
      Fit := 0; SumL2 := 0; LSelf := 0;
      for i := Lo to Hi do begin
        W := Wts[i - Lo];
        if W = 0 then Continue;
        U := (SX[i] - X0) / H;
        T := Cf[0];
        Up := U;
        for a := 1 to d do begin
          T := T + Cf[a] * Up;
          Up := Up * U;
        end;
        T := T * W;       //this observation's weight in the fitted value
        Fit := Fit + T * SY[i];
        SumL2 := SumL2 + T * T;
        if i = SelfIdx then LSelf := T;
      end;
      Exit;
    end;
    Dec(d);   //too few distinct points for this degree
  until d < 0;
  Fit := SumWY / SumW;
end;

procedure LoessPass(const SX, SY, RW: TVector; Q, Degree: Integer; Span: Double;
  out Fit, L2, LDiag: TVector);
var
  i, n: Integer;
begin
  n := Length(SX);
  SetLength(Fit, n); SetLength(L2, n); SetLength(LDiag, n);
  for i := 0 to n - 1 do
    LoessAt(SX, SY, RW, Q, Degree, Span, SX[i], i, Fit[i], L2[i], LDiag[i]);
end;

function LoessQ(N: Integer; Span: Double; Degree: Integer): Integer;
begin
  Result := Trunc(N * MinD(Span, 1) + 1e-9);
  Result := EnsureRange(Result, Min(N, Degree + 2), N);
end;

function FitLoess(const X, Y: TVMobj; Span: Double; Degree: Integer;
  RobustIters: Integer): TVMLoess;
var
  n, i, k, It, Q: Integer;
  XA, YA, SX, SY, RW, Fit, L2, LDiag, AbsR: TVector;
  Idx: TVMIntArray;
  Tmp: Integer;
  S6, U, RSS, TrL, TrLL: Double;
  AbsObj: TVMobj;

  procedure SortIdx(L, R: Integer);
  var
    a, b: Integer;
    Piv: Double;
  begin
    while L < R do begin
      a := L; b := R;
      Piv := XA[Idx[(L + R) div 2]];
      repeat
        while XA[Idx[a]] < Piv do Inc(a);
        while XA[Idx[b]] > Piv do Dec(b);
        if a <= b then begin
          Tmp := Idx[a]; Idx[a] := Idx[b]; Idx[b] := Tmp;
          Inc(a); Dec(b);
        end;
      until a > b;
      if b - L < R - a then begin
        SortIdx(L, b);
        L := a;
      end else begin
        SortIdx(a, R);
        R := b;
      end;
    end;
  end;

begin
  assert((X.Rows = 1) or (X.Cols = 1), UnitName_ + 'FitLoess : X must be a vector');
  assert((Y.Rows = 1) or (Y.Cols = 1), UnitName_ + 'FitLoess : Y must be a vector');
  assert(VecLen(X) = VecLen(Y), UnitName_ + 'FitLoess : X and Y must be the same length');
  assert((Degree >= 0) and (Degree <= 2), UnitName_ + 'FitLoess : Degree must be 0, 1 or 2');
  assert(Span > 0, UnitName_ + 'FitLoess : Span must be positive');
  assert(RobustIters >= 0, UnitName_ + 'FitLoess : RobustIters must not be negative');
  XA := ToArray(X);
  YA := ToArray(Y);
  n := Length(XA);
  for i := 0 to n - 1 do
    if IsNan(XA[i]) or IsNan(YA[i]) then
      raise EVMStats.Create(UnitName_ + 'FitLoess : the data have a missing value');
  if n < Degree + 2 then
    raise EVMStats.Create(UnitName_ + 'FitLoess : too few observations');
  SetLength(Idx, n);
  for i := 0 to n - 1 do Idx[i] := i;
  SortIdx(0, n - 1);
  SetLength(SX, n); SetLength(SY, n); SetLength(RW, n);
  for k := 0 to n - 1 do begin
    SX[k] := XA[Idx[k]];
    SY[k] := YA[Idx[k]];
    RW[k] := 1;
  end;
  Q := LoessQ(n, Span, Degree);
  LoessPass(SX, SY, RW, Q, Degree, Span, Fit, L2, LDiag);
  SetLength(AbsR, n);
  for It := 1 to RobustIters do begin
    for k := 0 to n - 1 do AbsR[k] := Abs(SY[k] - Fit[k]);
    AbsObj := ToColumn(AbsR);
    S6 := 6 * SampleMedian(AbsObj);
    if S6 <= 0 then Break;
    for k := 0 to n - 1 do begin
      U := AbsR[k] / S6;
      if U >= 1 then RW[k] := 0 else RW[k] := System.Sqr(1 - U * U);
    end;
    LoessPass(SX, SY, RW, Q, Degree, Span, Fit, L2, LDiag);
  end;

  Result := Default(TVMLoess);
  Result.Span := Span;
  Result.Degree := Degree;
  Result.RobustIters := RobustIters;
  Result.N := n;
  Result.SX := SX;
  Result.SY := SY;
  Result.SW := RW;
  RSS := 0; TrL := 0; TrLL := 0;
  for k := 0 to n - 1 do begin
    RSS := RSS + RW[k] * System.Sqr(SY[k] - Fit[k]);
    TrL := TrL + LDiag[k];
    TrLL := TrLL + L2[k];
  end;
  Result.ENP := TrL;
  Result.DFResidual := n - 2 * TrL + TrLL;
  if Result.DFResidual > 1e-8 then Result.Sigma := System.Sqrt(RSS / Result.DFResidual)
  else Result.Sigma := NaN;
  Result.X := TVMobj.Create(n, 1);
  Result.Y := TVMobj.Create(n, 1);
  Result.Fitted := TVMobj.Create(n, 1);
  Result.Residuals := TVMobj.Create(n, 1);
  Result.StdErr := TVMobj.Create(n, 1);
  Result.RobustWeights := TVMobj.Create(n, 1);
  for k := 0 to n - 1 do begin
    i := Idx[k];
    Result.X[i, 0] := SX[k];
    Result.Y[i, 0] := SY[k];
    Result.Fitted[i, 0] := Fit[k];
    Result.Residuals[i, 0] := SY[k] - Fit[k];
    Result.StdErr[i, 0] := Result.Sigma * System.Sqrt(L2[k]);
    Result.RobustWeights[i, 0] := RW[k];
  end;
end;

function FitLoess(const T: TVMDataTable; const YName, XName: string; Span: Double;
  Degree: Integer; RobustIters: Integer): TVMLoess;
var
  TC: TVMDataTable;
begin
  TC := T.CompleteCases([YName, XName]);
  if TC.RowCount = 0 then
    raise EVMStats.Create(UnitName_ + 'FitLoess : no complete rows');
  Result := FitLoess(TC.Numeric(XName), TC.Numeric(YName), Span, Degree, RobustIters);
end;

function Predict(const L: TVMLoess; const X0: TVMobj; out SE: TVMobj): TVMobj;
var
  XA: TVector;
  i, Q: Integer;
  Fit, L2, LSelf: Double;
begin
  assert(L.N > 0, UnitName_ + 'Predict : the loess has not been fitted');
  XA := ToArray(X0);
  Q := LoessQ(L.N, L.Span, L.Degree);
  Result := TVMobj.Create(X0.Rows, X0.Cols);
  SE := TVMobj.Create(X0.Rows, X0.Cols);
  for i := 0 to High(XA) do begin
    if IsNan(XA[i]) then begin
      Fit := NaN;
      L2 := NaN;
    end else
      LoessAt(L.SX, L.SY, L.SW, Q, L.Degree, L.Span, XA[i], -1, Fit, L2, LSelf);
    Result.DataPtr[i] := Fit;
    SE.DataPtr[i] := L.Sigma * System.Sqrt(L2);
  end;
end;

function Predict(const L: TVMLoess; const X0: TVMobj): TVMobj;
var
  SE: TVMobj;
begin
  Result := Predict(L, X0, SE);
end;

function Summary(const L: TVMLoess): TStringList;
begin
  assert(L.N > 0, UnitName_ + 'Summary : the loess has not been fitted');
  Result := TStringList.Create;
  Result.Add('Local regression (loess)');
  Result.Add(Format('Span: %.3g,  degree: %d,  robustness iterations: %d',
    [L.Span, L.Degree, L.RobustIters]));
  Result.Add(Format('Observations: %d', [L.N]));
  Result.Add(Format('Equivalent number of parameters: %.2f', [L.ENP]));
  Result.Add(Format('Residual standard error: %.5g on %.5g degrees of freedom',
    [L.Sigma, L.DFResidual]));
end;

end.
