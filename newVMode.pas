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

unit newVMode;

{*******************************************************************************

     Integration of systems of first-order ordinary differential equations

       dy/dt = f(t, y),        y an (N,1) TVMobj,

     gathering the steppers the demos had each written for themselves
     (demos/Benney's Kaps-Rentrop, Burgers' and FilmWRM's SSP-RK3,
     Benney2D's SBDF2, KdV_hybrid's and Benney_hybrid's RK4, Strang,
     Lawson and ETDRK4), with an adaptive explicit RK45 and a sparse
     Rosenbrock method added. Double precision only, like newVMstats.

     The right-hand side is a method: function(t; const y): TVMobj of
     object. It must return a NEW vector and leave y alone.

     ADAPTIVE (step size chosen from an error estimate; TODEOptions in,
     TODEStats out, the result a TODEStatus):

       RK45              Dormand & Prince's explicit 5(4) pair, the method
                         of MATLAB's ode45 and scipy's RK45. Seven stages,
                         the last reused as the next step's first. For
                         problems that are not stiff.
       Rosenbrock        the Kaps-Rentrop fourth-order Rosenbrock method
                         with Shampine's parameters (Numerical Recipes'
                         "stiff"): each step factorises I/(gamma h) - J
                         once and solves with it four times. For stiff
                         problems with a dense Jacobian, given
                         analytically or (Jac = nil) formed by forward
                         differences, N extra right-hand sides a step.
       RosenbrockSparse  the same method for M dy/dt = f(t, y) with a
                         sparse Jacobian and an optional sparse mass
                         matrix M: M/(gamma h) - J goes to a
                         TPardisoFactor, analysed once and refactorised
                         numerically each step while the Jacobian's
                         pattern holds. For finite-element models. Only
                         where newVMsparse exists (MKL, or Accelerate).

     The error test is, for every component,

       |error_i| <= AbsTol + RelTol max(|y_i|, |y_i at the new point|).

     Integrate in pieces by calling again with Options.FirstStep set to
     the last Stats.NextStep.

     FIXED STEP, EXPLICIT:

       RK4Step           the classical fourth-order Runge-Kutta step.
       SSPRK3Step        Shu & Osher's third-order strong-stability-
                         preserving step, for conservation laws.
       IntegrateFixed    either, over an interval in a given number of
                         steps.

     FIXED STEP, LINEAR PART TREATED SPECIALLY. The equation is split as
     dy/dt = L y + N(t, y) with L a constant matrix holding the stiff
     part. Each is a class made once for a step size, since the set-up
     (matrix exponentials or factorisations) depends on it; Step
     advances t and y. The constructor takes either the remainder N or,
     with FullRHS = True, the whole right-hand side f, from which it
     subtracts L y itself.

       TLawsonRK4        integrating-factor RK4: RK4 applied to
                         w = exp(-t L) y. Fourth order, no splitting
                         error. Needs exp(dt/2 L).
       TETDRK4           Cox & Matthews' exponential time differencing
                         RK4: N integrated against the exponential
                         exactly. Fourth order; exact when N is
                         constant. Needs exp and phi_1..3 of dt L.
       TStrangRK4        Strang splitting: half a step of exp(dt/2 L),
                         a full RK4 step of N, half a step of L again.
                         Second order.
       TSBDF2            semi-implicit second-order backward
                         differences: L implicit, N extrapolated,
                         (3/2 I - dt L) y+ = 2 y - y-/2 + dt (2 N - N-).
                         The first step is semi-implicit Euler. One LU,
                         reused every step.
       TSBDF2Sparse      the same for M dy/dt = L y + N with sparse L
                         and M, through TPardisoFactor.

     MatExp is Higham's scaling-and-squaring (13,13) Pade exponential
     with Al-Mohy & Higham's scaling; MatPhi gives exp(A) and
     phi_1 .. phi_k(A) from one exponential of a block matrix (see its
     comment).

     Which to use: RK45 unless the problem is stiff; Rosenbrock when it
     is and the system is small and dense; RosenbrockSparse for finite
     elements; Lawson or ETDRK4 when the stiffness is all in a constant
     linear term and the system is small enough to hold exp(L) (a few
     thousand unknowns); SBDF2 the same for larger or sparse systems, at
     second order.

     Errors: argument errors assert, as everywhere in newVM. A failed
     integration is a status, not an exception.

*******************************************************************************}

{$mode Delphi}{$H+}
{$I newVMConfig.inc}
{$IF DEFINED(HAVE_MKL) OR DEFINED(HAVE_ACCELERATE_SPARSE)}
  {$DEFINE ODE_SPARSE}
{$ENDIF}

interface

uses
  SysUtils, Math, newVM
  {$IFDEF ODE_SPARSE}, newVMsparse{$ENDIF};

type
  TODEStatus = (odeOK,            // reached the end time
                odeTooManySteps,  // Options.MaxSteps used up
                odeStepTooSmall,  // the step fell below Options.MinStep
                odeStopped);      // OnStep asked to stop

  TODEFunc = function(t: Double; const y: TVMobj): TVMobj of object;
  // dfdt (N,1): the partial derivative of f with respect to t (zeros for
  // an autonomous system); dfdy (N,N): the Jacobian
  TODEJacobian = procedure(t: Double; const y: TVMobj; out dfdt, dfdy: TVMobj) of object;
  // called after every accepted step
  TODEStepEvent = procedure(t: Double; const y: TVMobj; var Stop: Boolean) of object;
  {$IFDEF ODE_SPARSE}
  TODESparseJacobian = procedure(t: Double; const y: TVMobj; out dfdt: TVMobj;
    out dfdy: TVMSparseMtx) of object;
  {$ENDIF}

  TODEOptions = record
    RelTol, AbsTol: Double;
    FirstStep: Double;       // 0: chosen from the tolerances
    MinStep: Double;
    MaxStep: Double;         // 0: no limit
    MaxSteps: Integer;
    OnStep: TODEStepEvent;
  end;

  TODEStats = record
    Steps, Rejected: Integer;
    FuncEvals, JacEvals: Integer;
    Factorisations, Solves: Integer;
    LastStep, NextStep: Double;
  end;

  TODEFixedMethod = (ofmRK4, ofmSSPRK3);

  TVMobjArray = array of TVMobj;

// RelTol 1e-6, AbsTol 1e-9, 100000 steps, everything else 0
function ODEDefaults: TODEOptions;
function ODEOptions(RelTol, AbsTol: Double): TODEOptions;

{ ----- adaptive ----- }

function RK45(F: TODEFunc; var y: TVMobj; t0, t1: Double;
  const Options: TODEOptions; out Stats: TODEStats): TODEStatus;

function Rosenbrock(F: TODEFunc; Jac: TODEJacobian; var y: TVMobj; t0, t1: Double;
  const Options: TODEOptions; out Stats: TODEStats): TODEStatus;

{$IFDEF ODE_SPARSE}
// Mass: the sparse mass matrix M of M dy/dt = f, or NoMass for the
// identity. The Jacobian's pattern should not change from step to step
// (store the zeros): the analysis is redone whenever it does.
function RosenbrockSparse(F: TODEFunc; Jac: TODESparseJacobian; const Mass: TVMSparseMtx;
  var y: TVMobj; t0, t1: Double;
  const Options: TODEOptions; out Stats: TODEStats): TODEStatus;
function NoMass: TVMSparseMtx;
{$ENDIF}

// the Jacobian by forward differences, N right-hand sides; f0 = F(t, y)
function NumericalJacobian(F: TODEFunc; t: Double; const y, f0: TVMobj): TVMobj;

{ ----- fixed step, explicit ----- }

procedure RK4Step(F: TODEFunc; var t: Double; var y: TVMobj; h: Double);
procedure SSPRK3Step(F: TODEFunc; var t: Double; var y: TVMobj; h: Double);
procedure IntegrateFixed(F: TODEFunc; Method: TODEFixedMethod; var y: TVMobj;
  t0, t1: Double; NSteps: Integer);

{ ----- matrix functions ----- }

function MatExp(const A: TVMobj): TVMobj;
// [0] = exp(A), [k] = phi_k(A), k = 1 .. Count
function MatPhi(const A: TVMobj; Count: Integer): TVMobjArray;
// the 1-norm: the largest column sum of absolute values
function MatNorm1(const A: TVMobj): Double;

{ ----- fixed step, split linear part ----- }

type
  TODESplitStepper = class
  protected
    FL: TVMobj;
    FF: TODEFunc;
    FFull: Boolean;
    FDt: Double;
    FN: Integer;
    function Rem(t: Double; const y: TVMobj): TVMobj;
  public
    FuncEvals: Integer;
    // L (N,N); F the remainder N(t, y), or with FullRHS the whole f(t, y)
    constructor Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean = False); virtual;
    procedure Step(var t: Double; var y: TVMobj); virtual; abstract;
    procedure Advance(var t: Double; var y: TVMobj; NSteps: Integer);
    property Dt: Double read FDt;
  end;

  TLawsonRK4 = class(TODESplitStepper)
  private
    FE: TVMobj;                  // exp(dt/2 L)
  public
    constructor Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean = False); override;
    procedure Step(var t: Double; var y: TVMobj); override;
  end;

  TETDRK4 = class(TODESplitStepper)
  private
    FE, FE2, FQ, FF1, FF2, FF3: TVMobj;
  public
    constructor Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean = False); override;
    procedure Step(var t: Double; var y: TVMobj); override;
  end;

  TStrangRK4 = class(TODESplitStepper)
  private
    FE: TVMobj;
  public
    constructor Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean = False); override;
    procedure Step(var t: Double; var y: TVMobj); override;
  end;

  TSBDF2 = class(TODESplitStepper)
  private
    FA1, FA2: TVMobj;            // I - dt L and 3/2 I - dt L, factorised on first use
    FYPrev, FNPrev: TVMobj;
    FStarted: Boolean;
  public
    constructor Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean = False); override;
    procedure Step(var t: Double; var y: TVMobj); override;
    procedure Restart;           // forget the previous step (after changing y by hand)
  end;

  {$IFDEF ODE_SPARSE}
  TSBDF2Sparse = class
  private
    FL, FM: TVMSparseMtx;
    FHasMass, FFull, FStarted: Boolean;
    FF: TODEFunc;
    FDt: Double;
    FFac1, FFac2: TPardisoFactor;
    FYPrev, FNPrev: TVMobj;
    function Rem(t: Double; const y: TVMobj): TVMobj;
    function MassTimes(const v: TVMobj): TVMobj;
  public
    FuncEvals: Integer;
    // M dy/dt = L y + N(t, y); Mass = NoMass for M = I
    constructor Create(const L, Mass: TVMSparseMtx; F: TODEFunc; Dt: Double; FullRHS: Boolean = False);
    destructor Destroy; override;
    procedure Step(var t: Double; var y: TVMobj);
    procedure Advance(var t: Double; var y: TVMobj; NSteps: Integer);
    procedure Restart;
    property Dt: Double read FDt;
  end;
  {$ENDIF}

implementation

const
  // Kaps-Rentrop, Shampine's parameters (Numerical Recipes, "stiff")
  KRGam = 0.231;
  KRA21 = 2.0; KRA31 = 4.52470820736; KRA32 = 4.16352878860;
  KRC21 = -5.07167533877; KRC31 = 6.02015272865; KRC32 = 0.159750684673;
  KRC41 = -1.856343618677; KRC42 = -8.50538085819; KRC43 = -2.08407513602;
  KRB1 = 3.95750374663; KRB2 = 4.62489238836; KRB3 = 0.617477263873; KRB4 = 1.282612945268;
  KRE1 = -2.30215540292; KRE2 = -3.07363448539; KRE3 = 0.873280801802; KRE4 = 1.282612945268;
  KRC1X = KRGam; KRC2X = -0.396296677520e-01; KRC3X = 0.550778939579; KRC4X = -0.553509845700e-01;
  KRA2X = 0.462; KRA3X = 0.880208333333;
  KRSafety = 0.9; KRGrow = 1.5; KRShrink = 0.5; KRErrCon = 0.1296; KRMaxTry = 40;

function ODEDefaults: TODEOptions;
begin
  Result.RelTol := 1e-6;
  Result.AbsTol := 1e-9;
  Result.FirstStep := 0;
  Result.MinStep := 0;
  Result.MaxStep := 0;
  Result.MaxSteps := 100000;
  Result.OnStep := nil;
end;

function ODEOptions(RelTol, AbsTol: Double): TODEOptions;
begin
  Result := ODEDefaults;
  Result.RelTol := RelTol;
  Result.AbsTol := AbsTol;
end;

procedure ClearStats(out Stats: TODEStats);
begin
  Stats.Steps := 0; Stats.Rejected := 0;
  Stats.FuncEvals := 0; Stats.JacEvals := 0;
  Stats.Factorisations := 0; Stats.Solves := 0;
  Stats.LastStep := 0; Stats.NextStep := 0;
end;

procedure CheckArgs(const y: TVMobj; const Options: TODEOptions; const s: string);
begin
  assert(y.Cols = 1, s + 'y must be a column vector (N,1)');
  assert((Options.RelTol >= 0) and (Options.AbsTol >= 0) and (Options.RelTol + Options.AbsTol > 0),
    s + 'RelTol and AbsTol must be non-negative and not both zero');
end;

// the largest |e_i| / (AbsTol + RelTol max(|y0_i|, |y1_i|))
function ErrorNorm(const e, y0, y1: TVMobj; const Options: TODEOptions): Double;
var
  i: Integer;
  PE, P0, P1: PDouble;
  r: Double;
begin
  PE := e.DataPtr; P0 := y0.DataPtr; P1 := y1.DataPtr;
  Result := 0;
  for i := 0 to e.Rows - 1 do
  begin
    r := Abs(PE[i]) / (Options.AbsTol + Options.RelTol * Max(Abs(P0[i]), Abs(P1[i])));
    if IsNan(r) then Exit(Infinity);
    if r > Result then Result := r;
  end;
end;

// a first step from the tolerances (Hairer, Norsett & Wanner's d0/d1 rule)
function StartStep(const y, f0: TVMobj; t0, t1: Double; const Options: TODEOptions): Double;
var
  i: Integer;
  d0, d1, sc: Double;
begin
  if Options.FirstStep <> 0 then
    Result := Abs(Options.FirstStep)
  else
  begin
    d0 := 0; d1 := 0;
    for i := 0 to y.Rows - 1 do
    begin
      sc := Options.AbsTol + Options.RelTol * Abs(y.DataPtr[i]);
      d0 := Max(d0, Abs(y.DataPtr[i]) / sc);
      d1 := Max(d1, Abs(f0.DataPtr[i]) / sc);
    end;
    if (d0 < 1e-5) or (d1 < 1e-5) then Result := 1e-6
    else Result := 0.01 * d0 / d1;
  end;
  Result := Min(Result, Abs(t1 - t0));
  if Options.MaxStep > 0 then Result := Min(Result, Options.MaxStep);
  if t1 < t0 then Result := -Result;
end;

{ ----- RK45 ----- }

function RK45(F: TODEFunc; var y: TVMobj; t0, t1: Double;
  const Options: TODEOptions; out Stats: TODEStats): TODEStatus;
const
  s = 'RK45 : ';
  // Dormand & Prince 5(4)
  A21 = 1/5;
  A31 = 3/40;        A32 = 9/40;
  A41 = 44/45;       A42 = -56/15;      A43 = 32/9;
  A51 = 19372/6561;  A52 = -25360/2187; A53 = 64448/6561;  A54 = -212/729;
  A61 = 9017/3168;   A62 = -355/33;     A63 = 46732/5247;  A64 = 49/176;  A65 = -5103/18656;
  B1 = 35/384;       B3 = 500/1113;     B4 = 125/192;      B5 = -2187/6784;  B6 = 11/84;
  E1 = 71/57600;     E3 = -71/16695;    E4 = 71/1920;      E5 = -17253/339200;
  E6 = 22/525;       E7 = -1/40;
var
  t, h, err, fac: Double;
  k1, k2, k3, k4, k5, k6, k7, yn, e: TVMobj;
  Stop, Last: Boolean;
begin
  CheckArgs(y, Options, s);
  ClearStats(Stats);
  t := t0;
  if t1 = t0 then Exit(odeOK);
  k1 := F(t, y); Inc(Stats.FuncEvals);
  h := StartStep(y, k1, t0, t1, Options);
  while True do
  begin
    if Stats.Steps + Stats.Rejected >= Options.MaxSteps then
    begin
      Stats.NextStep := h;
      Exit(odeTooManySteps);
    end;
    Last := (t + h - t1) * (t1 - t0) >= 0;
    if Last then h := t1 - t;
    k2 := F(t + h / 5, y + (h * A21) * k1);
    k3 := F(t + 3 * h / 10, y + h * (A31 * k1 + A32 * k2));
    k4 := F(t + 4 * h / 5, y + h * (A41 * k1 + A42 * k2 + A43 * k3));
    k5 := F(t + 8 * h / 9, y + h * (A51 * k1 + A52 * k2 + A53 * k3 + A54 * k4));
    k6 := F(t + h, y + h * (A61 * k1 + A62 * k2 + A63 * k3 + A64 * k4 + A65 * k5));
    yn := y + h * (B1 * k1 + B3 * k3 + B4 * k4 + B5 * k5 + B6 * k6);
    k7 := F(t + h, yn);
    Inc(Stats.FuncEvals, 6);
    e := h * (E1 * k1 + E3 * k3 + E4 * k4 + E5 * k5 + E6 * k6 + E7 * k7);
    err := ErrorNorm(e, y, yn, Options);
    if err <= 1 then
    begin
      t := t + h;
      if Last then t := t1;
      y := yn;
      k1 := k7;                              // first same as last
      Inc(Stats.Steps);
      Stats.LastStep := h;
      if err > 0 then fac := Min(5.0, Max(0.2, 0.9 * Power(err, -0.2))) else fac := 5.0;
      h := h * fac;
      if (Options.MaxStep > 0) and (Abs(h) > Options.MaxStep) then h := Sign(h) * Options.MaxStep;
      Stats.NextStep := h;
      Stop := False;
      if Assigned(Options.OnStep) then Options.OnStep(t, y, Stop);
      if Stop then Exit(odeStopped);
      if Last then Exit(odeOK);
    end
    else
    begin
      Inc(Stats.Rejected);
      if IsInfinite(err) then fac := 0.2 else fac := Max(0.2, 0.9 * Power(err, -0.2));
      h := h * fac;
      Stats.NextStep := h;
      if (Abs(h) < Options.MinStep) or (t + h = t) then Exit(odeStepTooSmall);
    end;
  end;
end;

{ ----- Rosenbrock, dense ----- }

function NumericalJacobian(F: TODEFunc; t: Double; const y, f0: TVMobj): TVMobj;
var
  n, i, j: Integer;
  yp, fp: TVMobj;
  d, y0: Double;
begin
  n := y.Rows;
  Result := TVMobj.Create(n, n);
  yp := CopyObj(y);
  for j := 0 to n - 1 do
  begin
    y0 := yp.DataPtr[j];
    d := Sqrt(2.2e-16) * Max(Abs(y0), 1e-5);
    yp.DataPtr[j] := y0 + d;
    d := yp.DataPtr[j] - y0;                 // the step actually taken
    fp := F(t, yp);
    yp.DataPtr[j] := y0;
    for i := 0 to n - 1 do
      Result.DataPtr[i * n + j] := (fp.DataPtr[i] - f0.DataPtr[i]) / d;
  end;
end;

// what is left of a step once the stage solver is chosen: shared by the
// dense and the sparse method through these two kinds of call-back
type
  TKRSolver = class
    Stats: ^TODEStats;
    // set the matrix M/(gamma h) - J for step h
    procedure Prepare(h: Double); virtual; abstract;
    function Solve(const rhs: TVMobj): TVMobj; virtual; abstract;
    // M v (v itself without a mass matrix)
    function MassTimes(const v: TVMobj): TVMobj; virtual;
  end;

  TKRDense = class(TKRSolver)
    J, A: TVMobj;
    procedure Prepare(h: Double); override;
    function Solve(const rhs: TVMobj): TVMobj; override;
  end;

function TKRSolver.MassTimes(const v: TVMobj): TVMobj;
begin
  Result := v;
end;

procedure TKRDense.Prepare(h: Double);
var
  n, i: Integer;
  d: Double;
begin
  n := J.Rows;
  A := -J;
  d := 1 / (KRGam * h);
  for i := 0 to n - 1 do
    A.DataPtr[i * n + i] := A.DataPtr[i * n + i] + d;
  Inc(Stats^.Factorisations);
end;

function TKRDense.Solve(const rhs: TVMobj): TVMobj;
begin
  Result := CopyObj(rhs);
  LinearSolve(A, Result);          // factorises A the first time, then reuses it
  Inc(Stats^.Solves);
end;

type
  // sets the Jacobian (and dfdt) at (t, y) into the solver
  TKRJacobian = procedure(t: Double; const y, f0: TVMobj; out dfdt: TVMobj) of object;

function KapsRentrop(F: TODEFunc; SetJac: TKRJacobian; Solver: TKRSolver;
  var y: TVMobj; t0, t1: Double; const Options: TODEOptions; var Stats: TODEStats): TODEStatus;
var
  t, h, hnext, err: Double;
  f0, dfdt, g1, g2, g3, g4, yn, e, fs: TVMobj;
  jtry: Integer;
  Stop, Last, Done: Boolean;
begin
  t := t0;
  if t1 = t0 then Exit(odeOK);
  f0 := F(t, y); Inc(Stats.FuncEvals);
  h := StartStep(y, f0, t0, t1, Options);
  while True do
  begin
    if Stats.Steps >= Options.MaxSteps then
    begin
      Stats.NextStep := h;
      Exit(odeTooManySteps);
    end;
    SetJac(t, y, f0, dfdt); Inc(Stats.JacEvals);
    Done := False;
    Last := False;
    for jtry := 1 to KRMaxTry do
    begin
      Last := (t + h - t1) * (t1 - t0) >= 0;
      if Last then h := t1 - t;
      Solver.Prepare(h);
      g1 := Solver.Solve(f0 + (h * KRC1X) * dfdt);
      fs := F(t + KRA2X * h, y + KRA21 * g1);
      g2 := Solver.Solve(fs + (h * KRC2X) * dfdt + Solver.MassTimes((KRC21 / h) * g1));
      fs := F(t + KRA3X * h, y + KRA31 * g1 + KRA32 * g2);
      g3 := Solver.Solve(fs + (h * KRC3X) * dfdt
        + Solver.MassTimes((1 / h) * (KRC31 * g1 + KRC32 * g2)));
      g4 := Solver.Solve(fs + (h * KRC4X) * dfdt
        + Solver.MassTimes((1 / h) * (KRC41 * g1 + KRC42 * g2 + KRC43 * g3)));
      Inc(Stats.FuncEvals, 2);
      yn := y + KRB1 * g1 + KRB2 * g2 + KRB3 * g3 + KRB4 * g4;
      e := KRE1 * g1 + KRE2 * g2 + KRE3 * g3 + KRE4 * g4;
      err := ErrorNorm(e, y, yn, Options);
      if err <= 1 then
      begin
        Stats.LastStep := h;
        if err > KRErrCon then hnext := KRSafety * h * Power(err, -0.25)
        else hnext := KRGrow * h;
        Done := True;
        Break;
      end;
      Inc(Stats.Rejected);
      if IsInfinite(err) then hnext := KRShrink * h
      else hnext := KRSafety * h * Power(err, -1 / 3);
      if Abs(hnext) < KRShrink * Abs(h) then hnext := KRShrink * h;
      h := hnext;
      if (Abs(h) < Options.MinStep) or (t + h = t) then
      begin
        Stats.NextStep := h;
        Exit(odeStepTooSmall);
      end;
    end;
    if not Done then
    begin
      Stats.NextStep := h;
      Exit(odeStepTooSmall);
    end;
    t := t + h;
    if Last then t := t1;
    y := yn;
    Inc(Stats.Steps);
    h := hnext;
    if (Options.MaxStep > 0) and (Abs(h) > Options.MaxStep) then h := Sign(h) * Options.MaxStep;
    Stats.NextStep := h;
    Stop := False;
    if Assigned(Options.OnStep) then Options.OnStep(t, y, Stop);
    if Stop then Exit(odeStopped);
    if Last then Exit(odeOK);
    f0 := F(t, y); Inc(Stats.FuncEvals);
  end;
end;

type
  TKRDenseJac = class
    F: TODEFunc;
    Jac: TODEJacobian;
    Solver: TKRDense;
    Stats: ^TODEStats;
    procedure SetJac(t: Double; const y, f0: TVMobj; out dfdt: TVMobj);
  end;

procedure TKRDenseJac.SetJac(t: Double; const y, f0: TVMobj; out dfdt: TVMobj);
var
  d: Double;
begin
  if Assigned(Jac) then
    Jac(t, y, dfdt, Solver.J)
  else
  begin
    Solver.J := NumericalJacobian(F, t, y, f0);
    d := Sqrt(2.2e-16) * Max(Abs(t), 1e-5);
    dfdt := (1 / d) * (F(t + d, y) - f0);
    Inc(Stats^.FuncEvals, y.Rows + 1);
  end;
end;

function Rosenbrock(F: TODEFunc; Jac: TODEJacobian; var y: TVMobj; t0, t1: Double;
  const Options: TODEOptions; out Stats: TODEStats): TODEStatus;
const
  s = 'Rosenbrock : ';
var
  Solver: TKRDense;
  JJ: TKRDenseJac;
begin
  CheckArgs(y, Options, s);
  ClearStats(Stats);
  Solver := TKRDense.Create;
  JJ := TKRDenseJac.Create;
  try
    Solver.Stats := @Stats;
    JJ.F := F; JJ.Jac := Jac; JJ.Solver := Solver; JJ.Stats := @Stats;
    Result := KapsRentrop(F, JJ.SetJac, Solver, y, t0, t1, Options, Stats);
  finally
    JJ.Free;
    Solver.Free;
  end;
end;

{ ----- Rosenbrock, sparse ----- }

{$IFDEF ODE_SPARSE}
type
  TKRSparse = class(TKRSolver)
    J, M, A: TVMSparseMtx;
    HasMass: Boolean;
    Fac: TPardisoFactor;
    Jac: TODESparseJacobian;
    destructor Destroy; override;
    procedure Prepare(h: Double); override;
    function Solve(const rhs: TVMobj): TVMobj; override;
    function MassTimes(const v: TVMobj): TVMobj; override;
    procedure SetJac(t: Double; const y, f0: TVMobj; out dfdt: TVMobj);
  end;

destructor TKRSparse.Destroy;
begin
  Fac.Free;
  inherited Destroy;
end;

procedure TKRSparse.Prepare(h: Double);
var
  B: TVMSparseMtx;
begin
  B := SparseCombine(1 / (KRGam * h), M, -1, J);
  // the analysis is kept while the pattern holds
  if (Fac <> nil) and SparseSamePattern(A, B) then
    Fac.Refactor(B)
  else
  begin
    FreeAndNil(Fac);
    Fac := TPardisoFactor.Create(B, 11);
  end;
  A := B;
  Inc(Stats^.Factorisations);
end;

function TKRSparse.Solve(const rhs: TVMobj): TVMobj;
begin
  Result := Fac.Solve(rhs);
  Inc(Stats^.Solves);
end;

function TKRSparse.MassTimes(const v: TVMobj): TVMobj;
begin
  if HasMass then Result := SparseMatMult(M, v) else Result := v;
end;

procedure TKRSparse.SetJac(t: Double; const y, f0: TVMobj; out dfdt: TVMobj);
begin
  Jac(t, y, dfdt, J);
end;

function NoMass: TVMSparseMtx;
begin
  Result := Default(TVMSparseMtx);
end;

function RosenbrockSparse(F: TODEFunc; Jac: TODESparseJacobian; const Mass: TVMSparseMtx;
  var y: TVMobj; t0, t1: Double;
  const Options: TODEOptions; out Stats: TODEStats): TODEStatus;
const
  s = 'RosenbrockSparse : ';
var
  Solver: TKRSparse;
begin
  CheckArgs(y, Options, s);
  assert(Assigned(Jac), s + 'a Jacobian routine is required');
  assert((Mass.Rows = 0) or ((Mass.Rows = y.Rows) and (Mass.Cols = y.Rows)),
    s + 'Mass must be N x N');
  ClearStats(Stats);
  Solver := TKRSparse.Create;
  try
    Solver.Stats := @Stats;
    Solver.Jac := Jac;
    Solver.HasMass := Mass.Rows > 0;
    if Solver.HasMass then Solver.M := Mass else Solver.M := SparseIdentity(y.Rows);
    Result := KapsRentrop(F, Solver.SetJac, Solver, y, t0, t1, Options, Stats);
  finally
    Solver.Free;
  end;
end;
{$ENDIF}

{ ----- fixed step, explicit ----- }

procedure RK4Step(F: TODEFunc; var t: Double; var y: TVMobj; h: Double);
var
  a, b, c, d: TVMobj;
begin
  a := F(t, y);
  b := F(t + 0.5 * h, y + (0.5 * h) * a);
  c := F(t + 0.5 * h, y + (0.5 * h) * b);
  d := F(t + h, y + h * c);
  y := y + (h / 6) * (a + 2.0 * (b + c) + d);
  t := t + h;
end;

procedure SSPRK3Step(F: TODEFunc; var t: Double; var y: TVMobj; h: Double);
var
  y1, y2: TVMobj;
begin
  y1 := y + h * F(t, y);
  y2 := 0.75 * y + 0.25 * (y1 + h * F(t + h, y1));
  y := (1 / 3) * y + (2 / 3) * (y2 + h * F(t + 0.5 * h, y2));
  t := t + h;
end;

procedure IntegrateFixed(F: TODEFunc; Method: TODEFixedMethod; var y: TVMobj;
  t0, t1: Double; NSteps: Integer);
const
  s = 'IntegrateFixed : ';
var
  i: Integer;
  t, h: Double;
begin
  assert(NSteps > 0, s + 'NSteps must be positive');
  h := (t1 - t0) / NSteps;
  t := t0;
  for i := 1 to NSteps do
  begin
    case Method of
      ofmRK4: RK4Step(F, t, y, h);
      ofmSSPRK3: SSPRK3Step(F, t, y, h);
    end;
    t := t0 + i * h;                         // no accumulated rounding
  end;
end;

{ ----- matrix functions ----- }

function MatNorm1(const A: TVMobj): Double;
var
  i, j: Integer;
  s: Double;
  P: PDouble;
begin
  Result := 0; P := A.DataPtr;
  for j := 0 to A.Cols - 1 do
  begin
    s := 0;
    for i := 0 to A.Rows - 1 do s := s + Abs(P[i * A.Cols + j]);
    if s > Result then Result := s;
  end;
end;

function MatExp(const A: TVMobj): TVMobj;
{ Higham's scaling and squaring (SIAM J. Matrix Anal. Appl. 26, 2005):
  the (13,13) Pade approximant once the scaled matrix is small enough.
  The scaling comes from ||A^k||^(1/k), k = 4, 6, 8, not from ||A||
  (Al-Mohy & Higham 2009): for a non-normal matrix, such as a spectral
  differentiation matrix, that is fewer squarings, and every squaring
  costs accuracy. }
const
  s = 'MatExp : ';
  B: array[0..13] of Double = (64764752532480000.0, 32382376266240000.0,
    7771770303897600.0, 1187353796428800.0, 129060195264000.0, 10559470521600.0,
    670442572800.0, 33522128640.0, 1323241920.0, 40840800.0, 960960.0, 16380.0,
    182.0, 1.0);
var
  n, k, sq, i: Integer;
  c, d4, d6, d8: Double;
  Asc, A2, A4, A6, U, V, Eye, Num, Den: TVMobj;
begin
  assert(A.Rows = A.Cols, s + 'A must be square');
  n := A.Rows;
  A2 := MatMult(A, A); A4 := MatMult(A2, A2); A6 := MatMult(A4, A2);
  d4 := Power(MatNorm1(A4), 1 / 4); d6 := Power(MatNorm1(A6), 1 / 6);
  d8 := Power(MatNorm1(MatMult(A4, A4)), 1 / 8);
  c := Min(Max(d4, d6), Max(d6, d8));
  sq := 0;
  while c > 5.37 do begin c := 0.5 * c; Inc(sq); end;
  c := 1 / IntPower(2.0, sq);
  Asc := A * c;
  A2 := A2 * (c * c); A4 := A4 * (c * c * c * c); A6 := A6 * (c * c * c * c * c * c);
  Eye := TVMobj.Create(n, n);
  for i := 0 to n - 1 do Eye.DataPtr[i * n + i] := 1;
  U := MatMult(Asc, MatMult(A6, A6 * B[13] + A4 * B[11] + A2 * B[9])
    + A6 * B[7] + A4 * B[5] + A2 * B[3] + Eye * B[1]);
  V := MatMult(A6, A6 * B[12] + A4 * B[10] + A2 * B[8])
    + A6 * B[6] + A4 * B[4] + A2 * B[2] + Eye * B[0];
  Num := V + U; Den := V - U;
  LinearSolve(Den, Num);                     // Num := Den^-1 Num
  Result := Num;
  for k := 1 to sq do Result := MatMult(Result, Result);
end;

function MatPhi(const A: TVMobj; Count: Integer): TVMobjArray;
{ phi_1(z) = (e^z - 1)/z, phi_2 = (e^z - 1 - z)/z^2, ... cancel badly if
  formed from those formulas. Instead, for the block matrix

      W = [ A I 0 0 ]
          [ 0 0 I 0 ]
          [ 0 0 0 I ]
          [ 0 0 0 0 ]      (Count + 1 blocks each way)

  the first block row of exp(W) is exp(A), phi_1(A), phi_2(A), ... }
const
  s = 'MatPhi : ';
var
  n, big, i, k: Integer;
  W, R: TVMobj;
  WP: PDouble;
begin
  assert(A.Rows = A.Cols, s + 'A must be square');
  assert(Count >= 1, s + 'Count must be at least 1');
  n := A.Rows;
  big := (Count + 1) * n;
  W := TVMobj.Create(big, big);
  WP := W.DataPtr;
  for i := 0 to n - 1 do
  begin
    Move(A.DataPtr[i * n], WP[i * big], n * SizeOf(Double));
    for k := 0 to Count - 1 do
      WP[(k * n + i) * big + (k + 1) * n + i] := 1;
  end;
  R := MatExp(W);
  SetLength(Result, Count + 1);
  for k := 0 to Count do
    Result[k] := SubMatrix(R, 0, k * n, n, n);
end;

{ ----- split steppers ----- }

constructor TODESplitStepper.Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean);
const
  s = 'TODESplitStepper.Create : ';
begin
  inherited Create;
  assert(L.Rows = L.Cols, s + 'L must be square');
  assert(Dt <> 0, s + 'Dt must not be zero');
  FL := L; FF := F; FDt := Dt; FFull := FullRHS;
  FN := L.Rows;
end;

function TODESplitStepper.Rem(t: Double; const y: TVMobj): TVMobj;
begin
  Inc(FuncEvals);
  if not Assigned(FF) then
    Result := TVMobj.Create(FN, 1)
  else if FFull then
    Result := FF(t, y) - MatMult(FL, y)
  else
    Result := FF(t, y);
end;

procedure TODESplitStepper.Advance(var t: Double; var y: TVMobj; NSteps: Integer);
var
  i: Integer;
  t0: Double;
begin
  t0 := t;
  for i := 1 to NSteps do
  begin
    Step(t, y);
    t := t0 + i * FDt;
  end;
end;

constructor TLawsonRK4.Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean);
begin
  inherited Create(L, F, Dt, FullRHS);
  FE := MatExp(L * (0.5 * Dt));
end;

procedure TLawsonRK4.Step(var t: Double; var y: TVMobj);
var
  a, b, c, d, Ey: TVMobj;
  h: Double;
begin
  h := FDt;
  Ey := MatMult(FE, y);
  a := Rem(t, y);
  b := Rem(t + 0.5 * h, MatMult(FE, y + (0.5 * h) * a));
  c := Rem(t + 0.5 * h, Ey + (0.5 * h) * b);
  d := Rem(t + h, MatMult(FE, Ey + h * c));
  y := MatMult(FE, Ey + (h / 6) * MatMult(FE, a) + (h / 3) * (b + c)) + (h / 6) * d;
  t := t + h;
end;

constructor TETDRK4.Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean);
var
  P: TVMobjArray;
begin
  inherited Create(L, F, Dt, FullRHS);
  P := MatPhi(L * Dt, 3);
  FE := P[0];
  FF1 := (P[1] - 3.0 * P[2] + 4.0 * P[3]) * Dt;
  FF2 := (P[2] - 2.0 * P[3]) * (2 * Dt);        // the 2 of 2 f2 (Na + Nb)
  FF3 := (4.0 * P[3] - P[2]) * Dt;
  P := MatPhi(L * (0.5 * Dt), 1);
  FE2 := P[0];
  FQ := P[1] * (0.5 * Dt);
end;

procedure TETDRK4.Step(var t: Double; var y: TVMobj);
var
  Ny, Na, Nb, Nc, a, b, c, E2y: TVMobj;
  h: Double;
begin
  h := FDt;
  Ny := Rem(t, y);
  E2y := MatMult(FE2, y);
  a := E2y + MatMult(FQ, Ny);
  Na := Rem(t + 0.5 * h, a);
  b := E2y + MatMult(FQ, Na);
  Nb := Rem(t + 0.5 * h, b);
  c := MatMult(FE2, a) + MatMult(FQ, 2.0 * Nb - Ny);
  Nc := Rem(t + h, c);
  y := MatMult(FE, y) + MatMult(FF1, Ny) + MatMult(FF2, Na + Nb) + MatMult(FF3, Nc);
  t := t + h;
end;

constructor TStrangRK4.Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean);
begin
  inherited Create(L, F, Dt, FullRHS);
  FE := MatExp(L * (0.5 * Dt));
end;

procedure TStrangRK4.Step(var t: Double; var y: TVMobj);
var
  a, b, c, d, v: TVMobj;
  h: Double;
begin
  h := FDt;
  v := MatMult(FE, y);
  a := Rem(t, v);
  b := Rem(t + 0.5 * h, v + (0.5 * h) * a);
  c := Rem(t + 0.5 * h, v + (0.5 * h) * b);
  d := Rem(t + h, v + h * c);
  v := v + (h / 6) * (a + 2.0 * (b + c) + d);
  y := MatMult(FE, v);
  t := t + h;
end;

constructor TSBDF2.Create(const L: TVMobj; F: TODEFunc; Dt: Double; FullRHS: Boolean);
var
  i: Integer;
begin
  inherited Create(L, F, Dt, FullRHS);
  FA1 := L * (-Dt);
  FA2 := L * (-Dt);
  for i := 0 to FN - 1 do
  begin
    FA1.DataPtr[i * FN + i] := FA1.DataPtr[i * FN + i] + 1;
    FA2.DataPtr[i * FN + i] := FA2.DataPtr[i * FN + i] + 1.5;
  end;
end;

procedure TSBDF2.Restart;
begin
  FStarted := False;
end;

procedure TSBDF2.Step(var t: Double; var y: TVMobj);
var
  Ny, r: TVMobj;
begin
  Ny := Rem(t, y);
  if not FStarted then
  begin
    r := y + FDt * Ny;                       // semi-implicit Euler
    LinearSolve(FA1, r);
    FStarted := True;
  end
  else
  begin
    r := 2.0 * y - 0.5 * FYPrev + FDt * (2.0 * Ny - FNPrev);
    LinearSolve(FA2, r);                     // factorised once, then reused
  end;
  FYPrev := y; FNPrev := Ny;
  y := r;
  t := t + FDt;
end;

{$IFDEF ODE_SPARSE}
constructor TSBDF2Sparse.Create(const L, Mass: TVMSparseMtx; F: TODEFunc; Dt: Double; FullRHS: Boolean);
const
  s = 'TSBDF2Sparse.Create : ';
begin
  inherited Create;
  assert(L.Rows = L.Cols, s + 'L must be square');
  assert((Mass.Rows = 0) or ((Mass.Rows = L.Rows) and (Mass.Cols = L.Rows)), s + 'Mass must be N x N');
  assert(Dt <> 0, s + 'Dt must not be zero');
  FL := L; FF := F; FDt := Dt; FFull := FullRHS;
  FHasMass := Mass.Rows > 0;
  if FHasMass then FM := Mass else FM := SparseIdentity(L.Rows);
  FFac1 := TPardisoFactor.Create(SparseCombine(1, FM, -Dt, L), 11);
  FFac2 := TPardisoFactor.Create(SparseCombine(1.5, FM, -Dt, L), 11);
end;

destructor TSBDF2Sparse.Destroy;
begin
  FFac1.Free;
  FFac2.Free;
  inherited Destroy;
end;

function TSBDF2Sparse.Rem(t: Double; const y: TVMobj): TVMobj;
begin
  Inc(FuncEvals);
  if not Assigned(FF) then
    Result := TVMobj.Create(FL.Rows, 1)
  else if FFull then
    Result := FF(t, y) - SparseMatMult(FL, y)
  else
    Result := FF(t, y);
end;

function TSBDF2Sparse.MassTimes(const v: TVMobj): TVMobj;
begin
  if FHasMass then Result := SparseMatMult(FM, v) else Result := v;
end;

procedure TSBDF2Sparse.Restart;
begin
  FStarted := False;
end;

procedure TSBDF2Sparse.Step(var t: Double; var y: TVMobj);
var
  Ny, r: TVMobj;
begin
  Ny := Rem(t, y);
  if not FStarted then
  begin
    r := FFac1.Solve(MassTimes(y) + FDt * Ny);
    FStarted := True;
  end
  else
    r := FFac2.Solve(MassTimes(2.0 * y - 0.5 * FYPrev) + FDt * (2.0 * Ny - FNPrev));
  FYPrev := y; FNPrev := Ny;
  y := r;
  t := t + FDt;
end;

procedure TSBDF2Sparse.Advance(var t: Double; var y: TVMobj; NSteps: Integer);
var
  i: Integer;
  t0: Double;
begin
  t0 := t;
  for i := 1 to NSteps do
  begin
    Step(t, y);
    t := t0 + i * FDt;
  end;
end;
{$ENDIF}

end.
