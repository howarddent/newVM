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

unit uweaklapmodel;

{*******************************************************************************

     The two-dimensional weak Laplacian as a matrix, and a parallel plate
     capacitor solved with it.

     WEAK LAPLACIAN. For a test function phi, smooth and zero near the
     boundary, integrating by parts twice gives

         integral u (lap phi) dA  =  integral (lap u) phi dA,

     so the left-hand side is the Laplacian of u averaged with weight
     phi, and it needs no derivative of u. Poisson's equation
     lap u = -rho (epsilon_0 = 1) becomes, for every test function,

         integral u (lap phi) dA  +  integral rho phi dA  =  0.       (1)

     TEST FUNCTIONS. Products of the one-dimensional ones of
     demos/weak_deriv, one centred on every interior grid node (xa, ya):

         phi_a(x, y) = g(x - xa) g(y - ya),   g(s) = b(s/h)/(c h),

     with b the bump exp(1 - 1/(1 - t^2)), the polynomial (1 - t^2)^4,
     or (1 - t^2)^4 (1 - 13 t^2/3), which has no second moment. Then

         lap phi_a = g''(x - xa) g(y - ya) + g(x - xa) g''(y - ya).

     THE UNKNOWN. u at the nodes of a uniform N x N grid on the square
     -1 .. 1, joined up bilinearly (a hat function psi_j at each node).
     Each integral in (1) is then a product of one-dimensional ones:

         P[i, j]  = integral psi_j g_i dx         (Gauss, 20 a cell)
         D2[i, j] = integral psi_j g_i'' dx
                  = (g_i(x_j - dx) - 2 g_i(x_j) + g_i(x_j + dx))/dx

     (the second by parts: a hat's second derivative is three delta
     functions). With the unknowns numbered row by row,

         L = Kron(D2, P) + Kron(P, D2)

     is the weak Laplacian: row a of L times the node values is
     integral u (lap phi_a) dA. One Kron places a whole block.

     THE WALLS. The box is earthed, u = 0 on its walls, so only interior
     nodes are unknowns. A test function centred within h of a wall
     overlaps it. A harmonic function that is 0 on a flat wall continues
     through it as its own mirror image with the sign changed, so the
     test function is folded back instead: g_i(x) above is
     b((x - xi)/h) - b((-2 - x - xi)/h) - b((2 - x - xi)/h), over (c h).

     THE PLATES. Two plates at y = +d and -d, |x| <= w, held at +1 and
     -1. Their potential is known; the charge on them is not. The charge
     is a line density sigma(x) on each plate, sigma = sum sigma_k psi_k
     over the plate's nodes, and it is the rho of (1):

         integral rho phi_a dA = g(yp - ya) * sum_k P[ax, k] sigma_k.

     The unknowns are u at every interior node and sigma at every plate
     node; the equations are (1) for every interior node's test function
     and u = +-1 at every plate node. One dense LinearSolve. The total
     charge sum sigma_k dx on a plate, over the potential difference 2,
     is the capacitance per unit depth; the ideal value, with no
     fringing and no box, is the plate's width over the separation.

     WIDTH OF THE TEST FUNCTION. It has to be narrow. A grid mode
     cos(theta j) is seen by the test functions through
     sum_m b(m dx/h) cos(m theta), and once h is a few grid steps that
     sum passes through zero for some theta: those modes are invisible,
     L is nearly singular and the solution ripples. SymbolRatio returns
     the smallest value of the sum over its largest. It stays positive
     up to about h = 1.5 dx for the bump, 2.5 dx for the polynomial and
     3 dx for the fourth-order one.

     FOR COMPARISON, the same equations and unknowns with a different L:
       finite differences   the five-point Laplacian, the charge at the
                            plate node
       standard Galerkin    the hats themselves as test functions and
                            one integration by parts (SolveGalerkin):
                            what a finite element program does. Nine
                            nodes an equation, symmetric, and no
                            condition on any width.
       FEM4, sparse         the same elements from the FEM4 library,
                            assembled as triplets and solved by PARDISO
                            (uweaklapfem.pas).

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  SysUtils, Math, newVM;

const
  TestName: array[0..2] of string =
    ('Bump  exp(1 - 1/(1 - t^2))', 'Polynomial  (1 - t^2)^4',
     'Fourth order  (1 - t^2)^4 (1 - 13 t^2/3)');

type
  TCapacitor = record
    U: TVMobj;            { (N, N) potential, row = y index, walls included }
    SigmaTop, SigmaBot: TVMobj;   { (1, plate nodes) line charge density }
    PlateX: TVMobj;       { (1, plate nodes) x of the plate nodes }
    QTop, QBot: Double;   { total charge on each plate }
    Unknowns: Integer;
  end;

  { TWeakLaplace }
  TWeakLaplace = class
  private
    FN, FNi, FKind: Integer;
    FDx, FH, FArea: Double;
    FPhi, FD2, FP, FL: TVMobj;
    function Shape(T: Double): Double;
    function Folded(I: Integer; XPos: Double): Double;
    procedure Build1D;
  public
    { N nodes a side, test function Kind (see TestName) of half-width
      WidthInDx grid steps }
    constructor Create(N, Kind: Integer; WidthInDx: Double);
    function NodeX(J: Integer): Double;          { J = 0 .. N - 1 }
    { smallest over largest of the sampled test function's symbol }
    function SymbolRatio: Double;
    { largest |L f - lap f| over the largest |lap f|, for
      f = sin(pi (x + 1)) sin(pi (y + 1)/2), which is 0 on the walls }
    function OperatorCheck: Double;
    { the capacitor: plates at y = +-HalfSep, |x| <= HalfWidth }
    function Solve(HalfSep, HalfWidth: Double): TCapacitor;
    { the same by five-point finite differences }
    function SolveFD(HalfSep, HalfWidth: Double): TCapacitor;
    { the same by the standard Galerkin method: hats as test functions }
    { Lumped: the charge as a point charge a plate node, as a finite
      element program's reactions give it, not a line density of hats }
    function SolveGalerkin(HalfSep, HalfWidth: Double;
      Lumped: Boolean = False): TCapacitor;
    property N: Integer read FN;
    property Dx: Double read FDx;
    property HalfWidthH: Double read FH;
    property L: TVMobj read FL;       { (Ni^2, Ni^2), Ni = N - 2 }
    property P: TVMobj read FP;       { (Ni, Ni) }
    property D2: TVMobj read FD2;
    property Phi: TVMobj read FPhi;   { Phi[i, j] = g_i(x_j) }
  end;

implementation

const
  PolyK = 13 / 3;
  GaussN = 20;

var
  BumpIntegral: Double;
  GaussT, GaussW: array[0..GaussN - 1] of Double;

procedure InitGauss;
var
  I, K, It: Integer;
  Z, P0, P1, P2, DP, Dz: Double;
begin
  for I := 0 to (GaussN + 1) div 2 - 1 do begin
    Z := Cos(Pi * (I + 0.75) / (GaussN + 0.5));
    DP := 1;
    for It := 1 to 100 do begin
      P1 := 1;
      P0 := 0;
      for K := 1 to GaussN do begin
        P2 := P0;
        P0 := P1;
        P1 := ((2 * K - 1) * Z * P0 - (K - 1) * P2) / K;
      end;
      DP := GaussN * (Z * P1 - P0) / (Z * Z - 1);
      Dz := P1 / DP;
      Z := Z - Dz;
      if Abs(Dz) < 1e-15 then Break;
    end;
    GaussT[I] := -Z;
    GaussT[GaussN - 1 - I] := Z;
    GaussW[I] := 2 / ((1 - Z * Z) * DP * DP);
    GaussW[GaussN - 1 - I] := GaussW[I];
  end;
end;

procedure InitBumpIntegral;
var
  K: Integer;
  S, T: Double;
begin
  { the trapezium rule converges faster than any power for the bump }
  S := 0;
  for K := -9999 to 9999 do begin
    T := K / 10000;
    S := S + Exp(1 - 1 / ((1 - T) * (1 + T)));
  end;
  BumpIntegral := S / 10000;
end;

{ TWeakLaplace }

function TWeakLaplace.Shape(T: Double): Double;
var
  Q: Double;
begin
  if Abs(T) >= 1 then Exit(0);
  Q := (1 - T) * (1 + T);
  case FKind of
    0: Result := Exp(1 - 1 / Q);
    1: Result := Sqr(Sqr(Q));
  else
    Result := Sqr(Sqr(Q)) * (1 - PolyK * T * T);
  end;
end;

function TWeakLaplace.NodeX(J: Integer): Double;
begin
  Result := -1 + J * FDx;
end;

{ g_i at XPos: the test function of interior node I (0 .. Ni - 1), with
  its mirror images in the walls x = -1 and x = 1 taken off }
function TWeakLaplace.Folded(I: Integer; XPos: Double): Double;
var
  XC: Double;
begin
  XC := NodeX(I + 1);
  Result := (Shape((XPos - XC) / FH) - Shape((-2 - XPos - XC) / FH)
    - Shape((2 - XPos - XC) / FH)) / (FArea * FH);
end;

procedure TWeakLaplace.Build1D;
var
  I, J, Side, K: Integer;
  XJ, XQ, Frac, S: Double;
begin
  FPhi := TVMobj.Create(FNi, FNi);
  FD2 := TVMobj.Create(FNi, FNi);
  FP := TVMobj.Create(FNi, FNi);
  for I := 0 to FNi - 1 do
    for J := 0 to FNi - 1 do begin
      XJ := NodeX(J + 1);
      FPhi[I, J] := Folded(I, XJ);
      FD2[I, J] := (Folded(I, XJ - FDx) - 2 * Folded(I, XJ)
        + Folded(I, XJ + FDx)) / FDx;
      { integral of the hat at node J against g_i: the cell on each side }
      S := 0;
      for Side := 0 to 1 do
        for K := 0 to GaussN - 1 do begin
          Frac := 0.5 * (GaussT[K] + 1);            { 0 at the node, 1 away }
          if Side = 0 then XQ := XJ - Frac * FDx else XQ := XJ + Frac * FDx;
          S := S + GaussW[K] * (1 - Frac) * Folded(I, XQ);
        end;
      FP[I, J] := 0.5 * FDx * S;
    end;
end;

constructor TWeakLaplace.Create(N, Kind: Integer; WidthInDx: Double);
begin
  inherited Create;
  FN := N;
  FNi := N - 2;
  FKind := Kind;
  FDx := 2 / (N - 1);
  FH := WidthInDx * FDx;
  case Kind of
    0: FArea := BumpIntegral;
    1: FArea := 256 / 315;
  else
    FArea := (256 / 315) * (20 / 33);
  end;
  Build1D;
  FL := Kron(FD2, FP) + Kron(FP, FD2);
end;

function TWeakLaplace.SymbolRatio: Double;
var
  M, K, MMax: Integer;
  S, Lo, Hi, Theta: Double;
begin
  MMax := Trunc(FH / FDx) + 1;
  Lo := 1e300;
  Hi := -1e300;
  for K := 0 to 2000 do begin
    Theta := Pi * K / 2000;
    S := 0;
    for M := -MMax to MMax do
      S := S + Shape(M * FDx / FH) * Cos(M * Theta);
    if S < Lo then Lo := S;
    if S > Hi then Hi := S;
  end;
  Result := Lo / Hi;
end;

function TWeakLaplace.OperatorCheck: Double;
var
  F, LF: TVMobj;
  IY, IX: Integer;
  Lambda, E: Double;
begin
  F := TVMobj.Create(FNi * FNi, 1);
  for IY := 0 to FNi - 1 do
    for IX := 0 to FNi - 1 do
      F[IY * FNi + IX, 0] := Sin(Pi * (NodeX(IX + 1) + 1))
        * Sin(0.5 * Pi * (NodeX(IY + 1) + 1));
  Lambda := -1.25 * Pi * Pi;
  LF := MatMult(FL, F);
  Result := 0;
  for IX := 0 to FNi * FNi - 1 do begin
    E := Abs(LF[IX, 0] - Lambda * F[IX, 0]);
    if E > Result then Result := E;
  end;
  Result := Result / Abs(Lambda);
end;

{ Solve [L B; S 0] [u; sigma] = [0; V]: row a of L u + B sigma = 0 is
  equation (1) for test function a, and S picks out the plate nodes.
  B's column for the plate node (IY, IX) is BY[., IY] times BX[., IX]. }
function SolvePlates(Model: TWeakLaplace; const LMat, BY, BX: TVMobj;
  HalfSep, HalfWidth: Double): TCapacitor;
var
  Ni, NUnk, NP, NPX, K0, K1, PYTop, PYBot, M, IY, IX, K, Info: Integer;
  B, S, Zero, A, Rhs: TVMobj;
  PlateRow: array of Integer;
  PlateCol: array of Integer;
  PlateV: array of Double;
  Col: Double;
begin
  Ni := Model.N - 2;
  NUnk := Ni * Ni;
  { interior indices of the plate nodes }
  K0 := Round((1 - HalfWidth) / Model.Dx) - 1;
  K1 := Round((1 + HalfWidth) / Model.Dx) - 1;
  PYTop := Round((1 + HalfSep) / Model.Dx) - 1;
  PYBot := Round((1 - HalfSep) / Model.Dx) - 1;
  NPX := K1 - K0 + 1;
  NP := 2 * NPX;
  SetLength(PlateRow, NP);
  SetLength(PlateCol, NP);
  SetLength(PlateV, NP);
  for K := 0 to NPX - 1 do begin
    PlateRow[K] := PYTop;        PlateCol[K] := K0 + K;        PlateV[K] := 1;
    PlateRow[NPX + K] := PYBot;  PlateCol[NPX + K] := K0 + K;  PlateV[NPX + K] := -1;
  end;

  B := TVMobj.Create(NUnk, NP);
  S := TVMobj.Create(NP, NUnk);
  Zero := TVMobj.Create(NP, NP);
  Rhs := TVMobj.Create(NUnk + NP, 1);
  for M := 0 to NP - 1 do begin
    for IY := 0 to Ni - 1 do begin
      Col := BY[IY, PlateRow[M]];
      if Col = 0 then Continue;
      for IX := 0 to Ni - 1 do
        B[IY * Ni + IX, M] := Col * BX[IX, PlateCol[M]];
    end;
    S[M, PlateRow[M] * Ni + PlateCol[M]] := 1;
    Rhs[NUnk + M, 0] := PlateV[M];
  end;

  A := MergeUD(MergeLR(LMat, B), MergeLR(S, Zero));
  Info := LinearSolve(A, Rhs);
  if Info <> 0 then
    raise Exception.CreateFmt('the linear solve failed (info = %d)', [Info]);

  Result.Unknowns := NUnk + NP;
  Result.U := TVMobj.Create(Model.N, Model.N);        { walls stay 0 }
  for IY := 0 to Ni - 1 do
    for IX := 0 to Ni - 1 do
      Result.U[IY + 1, IX + 1] := Rhs[IY * Ni + IX, 0];
  Result.SigmaTop := TVMobj.Create(1, NPX);
  Result.SigmaBot := TVMobj.Create(1, NPX);
  Result.PlateX := TVMobj.Create(1, NPX);
  Result.QTop := 0;
  Result.QBot := 0;
  for K := 0 to NPX - 1 do begin
    Result.PlateX[0, K] := Model.NodeX(K0 + K + 1);
    Result.SigmaTop[0, K] := Rhs[NUnk + K, 0];
    Result.SigmaBot[0, K] := Rhs[NUnk + NPX + K, 0];
    Result.QTop := Result.QTop + Rhs[NUnk + K, 0] * Model.Dx;
    Result.QBot := Result.QBot + Rhs[NUnk + NPX + K, 0] * Model.Dx;
  end;
end;

function TWeakLaplace.Solve(HalfSep, HalfWidth: Double): TCapacitor;
begin
  Result := SolvePlates(Self, FL, FPhi, FP, HalfSep, HalfWidth);
end;

function TWeakLaplace.SolveFD(HalfSep, HalfWidth: Double): TCapacitor;
var
  T, Eye, BY: TVMobj;
  I: Integer;
begin
  T := TVMobj.Create(FNi, FNi);
  Eye := TVMobj.Create(FNi, FNi);
  BY := TVMobj.Create(FNi, FNi);
  for I := 0 to FNi - 1 do begin
    T[I, I] := -2 / (FDx * FDx);
    if I > 0 then T[I, I - 1] := 1 / (FDx * FDx);
    if I < FNi - 1 then T[I, I + 1] := 1 / (FDx * FDx);
    Eye[I, I] := 1;
    BY[I, I] := 1 / FDx;       { a line charge sigma is sigma/dx at its node }
  end;
  Result := SolvePlates(Self, Kron(T, Eye) + Kron(Eye, T), BY, Eye,
    HalfSep, HalfWidth);
end;

{ Standard Galerkin (bilinear finite elements): the test functions are
  the hats themselves, and one integration by parts, not two, leaves
  -integral grad u . grad psi_a dA. With the one-dimensional stiffness
  matrix K = tridiag(-1, 2, -1)/dx and mass matrix M = tridiag(1, 4, 1) dx/6
  that is -(Kron(K, M) + Kron(M, K)): nine nodes an equation, symmetric.
  The plate charge sum sigma_k psi_k against the hat at (ya, xa) is
  M[xa, k] when ya is the plate's row and 0 otherwise. No folding at the
  walls is needed: a hat at an interior node is 0 on them. }
function TWeakLaplace.SolveGalerkin(HalfSep, HalfWidth: Double;
  Lumped: Boolean): TCapacitor;
var
  Stiff, Mass, Eye: TVMobj;
  I: Integer;
begin
  Stiff := TVMobj.Create(FNi, FNi);
  Mass := TVMobj.Create(FNi, FNi);
  Eye := TVMobj.Create(FNi, FNi);
  for I := 0 to FNi - 1 do begin
    Stiff[I, I] := 2 / FDx;
    Mass[I, I] := 4 * FDx / 6;
    if I > 0 then begin
      Stiff[I, I - 1] := -1 / FDx;
      Mass[I, I - 1] := FDx / 6;
    end;
    if I < FNi - 1 then begin
      Stiff[I, I + 1] := -1 / FDx;
      Mass[I, I + 1] := FDx / 6;
    end;
    Eye[I, I] := 1;
  end;
  if Lumped then
    Result := SolvePlates(Self, -(Kron(Stiff, Mass) + Kron(Mass, Stiff)),
      Eye * FDx, Eye, HalfSep, HalfWidth)     { sigma dx = the node's charge }
  else
    Result := SolvePlates(Self, -(Kron(Stiff, Mass) + Kron(Mass, Stiff)),
      Eye, Mass, HalfSep, HalfWidth);
end;

initialization
  InitGauss;
  InitBumpIntegral;
end.
