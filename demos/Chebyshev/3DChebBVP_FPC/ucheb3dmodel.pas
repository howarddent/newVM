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

unit ucheb3dmodel;

{*******************************************************************************

     The numerics of the 3DChebBVP demo, with no user interface in it:
     the Chebyshev collocation of demos/Chebyshev/2DChebBVP_FPC taken to
     three dimensions.

       u_xx + u_yy + u_zz = f  in the cube [-1,1]^3,  u = 0 on its faces.

     GRID. The (N+1)^3 tensor product of the N+1 Chebyshev points TCheb
     gives. A function on it is one matrix of (N+1)^2 rows and N+1
     columns, element [i*(N+1) + j, k] at (x_i, y_j, z_k) - uCheb's 3D
     layout (see there), z fastest.

     OPERATOR. With D the 1D second-derivative matrix cut down to the
     N-1 interior points (the faces are known), the Laplacian of the
     (N-1)^3 unknowns is

       L = D (x) I (x) I  +  I (x) D (x) I  +  I (x) I (x) D

     - the 2D demo's kron(I,D) + kron(D,I) with one more factor.

     TWO SOLVERS.
       ChebSolve3DDirect assembles L with Kron and calls LinearSolve,
       exactly as the 2D demo does. L is (N-1)^3 square and dense, so
       this is for small N only: N = 16 is 3375 unknowns and 91 MB,
       N = 24 would be 12167 and 1.2 GB.
       ChebSolve3D never forms L. With D = V diag(lam) V^-1,
         L = (V(x)V(x)V) diag(lam_i + lam_j + lam_k) (V(x)V(x)V)^-1,
       so the solve is: transform f by V^-1 along each axis, divide by
       the sum of eigenvalues, transform back by V. That is O(N^4) work
       and nothing bigger than the grid is stored. D is not symmetric but
       its eigenvalues are real, negative and distinct; they come from
       newVMlapack's complex Eig and the imaginary parts (rounding) are
       dropped - EigImag reports how big they were.
     The demo runs both where it can and shows that they agree.

     TWO PROBLEMS.
       prKnown: f = -14 pi^2 u for u = sin(pi x) sin(2 pi y) sin(3 pi z),
       which vanishes on the faces - so the error is known exactly, and
       the three different wavenumbers would expose any mix-up of axes.
       prCharges: f = -rho, rho two Gaussian blobs of charge of opposite
       sign in a box with earthed walls; u is the electrostatic potential.

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

interface

uses
  SysUtils, Math, newVM, newVMComplex, newVMlapack, uCheb, hirestimer;

type
  TProblem = (prKnown, prCharges);

const
  //the two charges of prCharges: centres, and the blobs' radius
  ChargeX = 0.35; ChargeY = 0.25; ChargeZ = 0.30;
  ChargeW = 0.25;
  ChargeAmp = 50.0;

var
  EigImag: Double = 0;      // largest imaginary part dropped by the last ChebSolve3D

{ f, the right-hand side of Laplacian(u) = f }
function Source(P: TProblem; x, y, z: Double): Double;
{ the solution of prKnown }
function Exact(x, y, z: Double): Double;

{ Fast solver. U is the full grid, faces included (zero there); Nodes the
  N+1 Chebyshev points ((N+1) x 1, from +1 down to -1). Times in microseconds:
  building TCheb and the eigenvectors, then the solve itself. }
procedure ChebSolve3D(P: TProblem; N: Integer; out U, Nodes: TVMobj; out SetupUs, SolveUs: Int64);
{ The 2D demo's way: Kron and LinearSolve. Small N only. }
procedure ChebSolve3DDirect(P: TProblem; N: Integer; out U, Nodes: TVMobj; out AssembleUs, SolveUs: Int64);

{ largest |Laplacian(u) - f| over the interior points, the Laplacian
  taken with the collocation matrices - a check on the solve that needs
  no second solver }
function Residual3D(P: TProblem; const U, Nodes: TVMobj): Double;

{ the m+1 equally spaced points of [-1,1], as a row }
function UniformPoints(m: Integer): TVMobj;
{ U interpolated (BaryLag3D) onto the uniform (m+1)^3 grid }
function OnUniform(const U, Nodes: TVMobj; m: Integer): TVMobj;
{ the solution of prKnown on that grid }
function ExactOnUniform(m: Integer): TVMobj;
{ the solution of prKnown at the Chebyshev points }
function ExactOnNodes(const Nodes: TVMobj): TVMobj;

{ A plane through the solution, for drawing: Axis 0, 1, 2 is the plane
  x, y, z = Position, sampled at (m+1) x (m+1) equal steps. Columns run
  along the first of the two remaining axes and rows along the second
  (x = const: columns y, rows z; y = const: columns x, rows z;
  z = const: columns x, rows y). }
function Slice(const U, Nodes: TVMobj; Axis: Integer; Position: Double; m: Integer): TVMobj;

function MaxDiff(const A, B: TVMobj): Double;
procedure MinMax(const A: TVMobj; out Lo, Hi: Double);

implementation

function Exact(x, y, z: Double): Double;
begin
  Result := Sin(Pi*x)*Sin(2*Pi*y)*Sin(3*Pi*z);
end;

function Source(P: TProblem; x, y, z: Double): Double;
var
  r1, r2: Double;
begin
  if P = prKnown then
    Result := -14*Pi*Pi*Exact(x, y, z)
  else begin
    r1 := Sqr(x - ChargeX) + Sqr(y - ChargeY) + Sqr(z - ChargeZ);
    r2 := Sqr(x + ChargeX) + Sqr(y + ChargeY) + Sqr(z + ChargeZ);
    Result := -ChargeAmp*(Exp(-r1/Sqr(ChargeW)) - Exp(-r2/Sqr(ChargeW)));
  end;
end;

{ f at the interior points: (n*n) x n, n = N-1 }
function InteriorSource(P: TProblem; const Nodes: TVMobj; N: Integer): TVMobj;
var
  n1, i, j, k: Integer;
  Q: PDouble;
begin
  n1 := N - 1;
  Result := TVMobj.Create(n1*n1, n1);
  Q := Result.DataPtr;
  for i := 0 to n1 - 1 do
    for j := 0 to n1 - 1 do
      for k := 0 to n1 - 1 do
        Q[(i*n1 + j)*n1 + k] := Source(P, Nodes.Element[i + 1, 0], Nodes.Element[j + 1, 0], Nodes.Element[k + 1, 0]);
end;

{ interior values back onto the full grid, zero on the faces }
function Pad(const Uint: TVMobj; N: Integer): TVMobj;
var
  n1, np, i, j, k: Integer;
  S, D: PDouble;
begin
  n1 := N - 1; np := N + 1;
  Result := TVMobj.Create(np*np, np);
  S := Uint.DataPtr; D := Result.DataPtr;
  for i := 0 to n1 - 1 do
    for j := 0 to n1 - 1 do
      for k := 0 to n1 - 1 do
        D[((i + 1)*np + j + 1)*np + k + 1] := S[(i*n1 + j)*n1 + k];
end;

function Interior(const U: TVMobj; N: Integer): TVMobj;
var
  n1, np, i, j, k: Integer;
  S, D: PDouble;
begin
  n1 := N - 1; np := N + 1;
  Result := TVMobj.Create(n1*n1, n1);
  S := U.DataPtr; D := Result.DataPtr;
  for i := 0 to n1 - 1 do
    for j := 0 to n1 - 1 do
      for k := 0 to n1 - 1 do
        D[(i*n1 + j)*n1 + k] := S[((i + 1)*np + j + 1)*np + k + 1];
end;

function Identity(n: Integer): TVMobj;
begin
  Result := TVMobj.Create(n, n);
  Result.Id;
end;

procedure ChebSolve3D(P: TProblem; N: Integer; out U, Nodes: TVMobj; out SetupUs, SolveUs: Int64);
var
  Cheb: TCheb;
  n1, i, j, k: Integer;
  D2R, V, Vinv, F, G: TVMobj;
  Dz, Wz, Vz: TVMobjZ;
  lam: array of Double;
  Q: PDouble;
begin
  n1 := N - 1;
  Profiler.Start;
  Cheb := TCheb.Create(N);
  try
    Nodes := CopyObj(Cheb.X);
    D2R := SubMatrix(Cheb.D2, 1, 1, n1, n1);
  finally
    Cheb.Free;
  end;
  //D2R = V diag(lam) V^-1
  Dz := TVMobjZ.Create(n1, n1);
  for i := 0 to n1 - 1 do
    for j := 0 to n1 - 1 do
      Dz.Element[i, j] := Cplx(D2R.Element[i, j], 0);
  Assert(Eig(Dz, Wz, Vz) = 0, 'ChebSolve3D : the eigen-decomposition failed');
  V := TVMobj.Create(n1, n1);
  SetLength(lam, n1);
  EigImag := 0;
  for i := 0 to n1 - 1 do begin
    lam[i] := Wz.Element[i, 0].re;
    EigImag := Max(EigImag, Abs(Wz.Element[i, 0].im)/Abs(lam[i]));
    for j := 0 to n1 - 1 do begin
      V.Element[i, j] := Vz.Element[i, j].re;
      EigImag := Max(EigImag, Abs(Vz.Element[i, j].im));
    end;
  end;
  Vinv := Invert(V);
  SetupUs := Profiler.Stop;

  F := InteriorSource(P, Nodes, N);
  Profiler.Start;
  G := Tensor3Apply(Vinv, Vinv, Vinv, F);
  Q := G.DataPtr;
  for i := 0 to n1 - 1 do
    for j := 0 to n1 - 1 do
      for k := 0 to n1 - 1 do
        Q[(i*n1 + j)*n1 + k] := Q[(i*n1 + j)*n1 + k]/(lam[i] + lam[j] + lam[k]);
  G := Tensor3Apply(V, V, V, G);
  SolveUs := Profiler.Stop;
  U := Pad(G, N);
end;

procedure ChebSolve3DDirect(P: TProblem; N: Integer; out U, Nodes: TVMobj; out AssembleUs, SolveUs: Int64);
var
  Cheb: TCheb;
  n1: Integer;
  D2R, I1, I2, L, v: TVMobj;
begin
  n1 := N - 1;
  Cheb := TCheb.Create(N);
  try
    Nodes := CopyObj(Cheb.X);
    D2R := SubMatrix(Cheb.D2, 1, 1, n1, n1);
  finally
    Cheb.Free;
  end;
  Profiler.Start;
  I1 := Identity(n1);
  I2 := Identity(n1*n1);
  L := Kron(D2R, I2) + Kron(Kron(I1, D2R), I1) + Kron(I2, D2R);
  AssembleUs := Profiler.Stop;
  v := Reshape(InteriorSource(P, Nodes, N), n1*n1*n1, 1);
  Profiler.Start;
  LinearSolve(L, v);
  SolveUs := Profiler.Stop;
  U := Pad(Reshape(v, n1*n1, n1), N);
end;

function Residual3D(P: TProblem; const U, Nodes: TVMobj): Double;
var
  Cheb: TCheb;
  N, n1: Integer;
  D2R, I1, Ui, R: TVMobj;
begin
  N := Nodes.Rows - 1;
  n1 := N - 1;
  Cheb := TCheb.Create(N);
  try
    D2R := SubMatrix(Cheb.D2, 1, 1, n1, n1);
  finally
    Cheb.Free;
  end;
  I1 := Identity(n1);
  Ui := Interior(U, N);
  R := Tensor3Apply(D2R, I1, I1, Ui) + Tensor3Apply(I1, D2R, I1, Ui) + Tensor3Apply(I1, I1, D2R, Ui);
  Result := MaxDiff(R, InteriorSource(P, Nodes, N));
end;

function UniformPoints(m: Integer): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(1, m + 1);
  for i := 0 to m do Result.Element[0, i] := -1 + 2.0*i/m;
  Result.Element[0, m] := 1;
end;

function OnUniform(const U, Nodes: TVMobj; m: Integer): TVMobj;
var
  Pts: TVMobj;
begin
  Pts := UniformPoints(m);
  Result := BaryLag3D(U, Nodes, Nodes, Nodes, Pts, Pts, Pts);
end;

function ExactOn(const Pts: TVMobj): TVMobj;
var
  XX, YY, ZZ: TVMobj;
  i: Integer;
  PX, PY, PZ, PR: PDouble;
begin
  ChebGrid3D(Pts, Pts, Pts, XX, YY, ZZ);
  Result := TVMobj.Create(XX.Rows, XX.Cols);
  PX := XX.DataPtr; PY := YY.DataPtr; PZ := ZZ.DataPtr; PR := Result.DataPtr;
  for i := 0 to XX.Rows*XX.Cols - 1 do PR[i] := Exact(PX[i], PY[i], PZ[i]);
end;

function ExactOnUniform(m: Integer): TVMobj;
begin
  Result := ExactOn(UniformPoints(m));
end;

function ExactOnNodes(const Nodes: TVMobj): TVMobj;
begin
  Result := ExactOn(Nodes);
end;

function Slice(const U, Nodes: TVMobj; Axis: Integer; Position: Double; m: Integer): TVMobj;
var
  Pts, One, R: TVMobj;
begin
  Pts := UniformPoints(m);
  One := TVMobj.Create(1, 1);
  One.Element[0, 0] := Position;
  case Axis of
    0: R := BaryLag3D(U, Nodes, Nodes, Nodes, One, Pts, Pts);    // (1*(m+1)) x (m+1): rows y, columns z
    1: R := BaryLag3D(U, Nodes, Nodes, Nodes, Pts, One, Pts);    // ((m+1)*1) x (m+1): rows x, columns z
  else
    R := Reshape(BaryLag3D(U, Nodes, Nodes, Nodes, Pts, Pts, One), m + 1, m + 1);   // rows x, columns y
  end;
  //the earlier axis goes along the columns, which is the plot's x
  Result := R.Transpose;
end;

function MaxDiff(const A, B: TVMobj): Double;
var
  i: Integer;
  PA, PB: PDouble;
begin
  Assert((A.Rows = B.Rows) and (A.Cols = B.Cols), 'MaxDiff : sizes differ');
  PA := A.DataPtr; PB := B.DataPtr;
  Result := 0;
  for i := 0 to A.Rows*A.Cols - 1 do
    Result := Max(Result, Abs(PA[i] - PB[i]));
end;

procedure MinMax(const A: TVMobj; out Lo, Hi: Double);
var
  i: Integer;
  PA: PDouble;
begin
  PA := A.DataPtr;
  Lo := PA[0]; Hi := PA[0];
  for i := 1 to A.Rows*A.Cols - 1 do begin
    Lo := Min(Lo, PA[i]);
    Hi := Max(Hi, PA[i]);
  end;
end;

end.
