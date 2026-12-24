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

     A THIRD, MATRIX-FREE SOLVER: ChebSolve3DDCT. The Chebyshev points
     are cos(pi j/N), so a type-I DCT turns values at them into Chebyshev
     coefficients (and back), and in coefficient space a derivative is a
     two-term recurrence. ChebLaplacianDCT therefore applies the same
     collocation Laplacian with one DCT1_3D, three sweeps of the
     recurrence and one DCT1_3D back: O(N^3 log N), no matrix at all.
     The DCT does not INVERT the operator, though - the second derivative
     is not diagonal in Chebyshev coefficients as it is in Fourier ones -
     so the solve is an iteration: GMRES on L, preconditioned with the
     7-point finite-difference Laplacian H on the same (uneven) grid.
     H^-1 L has its eigenvalues between 1 and pi^2/4 whatever N is
     (Orszag 1980), so the iteration count barely grows with N. H is
     sparse; multiplied through by the cell volumes it is symmetric
     positive definite, and PARDISO factorises it once (TPardisoFactor).
     At the sizes here the eigenvector solver is far quicker - N^4 is
     still small - and this one is shown for the method: it is what
     carries over to problems the eigenvector trick cannot do (variable
     coefficients, a non-separable operator), where L is still cheap to
     apply but no longer diagonalises axis by axis.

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
  SysUtils, Math, newVM, newVMComplex, newVMlapack, newVMsparse, uCheb, hirestimer;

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

{ Matrix-free solver: GMRES on the Laplacian applied through DCT1_3D,
  preconditioned with the finite-difference Laplacian (see the header).
  SetupUs is assembling and factorising the preconditioner, SolveUs the
  iteration. It stops when the GMRES residual is below Tol times |f|, or
  after MaxIter steps; Iterations and RelRes report what it reached. }
procedure ChebSolve3DDCT(P: TProblem; N: Integer; out U, Nodes: TVMobj; out SetupUs, SolveUs: Int64;
  out Iterations: Integer; out RelRes: Double; Tol: Double = 1e-10; MaxIter: Integer = 60);
{ The collocation Laplacian of U (the full (N+1)^3 grid) at every grid
  point, by DCT1_3D and the derivative recurrence. }
function ChebLaplacianDCT(const U: TVMobj; N: Integer): TVMobj;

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

{ b := b + the second derivative of the Chebyshev series a, both N+1
  coefficients Stride apart. d1 is workspace. }
procedure AddSecondDerivative(a, b: PDouble; Stride, N: Integer; var c, d1: array of Double);
var
  k: Integer;
begin
  for k := 0 to N do c[k] := a[k*Stride];
  //c := c', twice: c'_N = 0, c'_(N-1) = 2N c_N, c'_k = c'_(k+2) + 2(k+1) c_(k+1), and half that for k = 0
  d1[N] := 0;
  d1[N - 1] := 2*N*c[N];
  for k := N - 2 downto 0 do d1[k] := d1[k + 2] + 2*(k + 1)*c[k + 1];
  d1[0] := 0.5*d1[0];
  c[N] := 0;
  c[N - 1] := 2*N*d1[N];
  for k := N - 2 downto 0 do c[k] := c[k + 2] + 2*(k + 1)*d1[k + 1];
  c[0] := 0.5*c[0];
  for k := 0 to N do b[k*Stride] := b[k*Stride] + c[k];
end;

function ChebLaplacianDCT(const U: TVMobj; N: Integer): TVMobj;
var
  np, i, j, k: Integer;
  A, B: TVMobj;
  PA, PB: PDouble;
  c, d1, fwd, back: array of Double;
begin
  np := N + 1;
  Assert(U.Rows*U.Cols = np*np*np, 'ChebLaplacianDCT : U must be the (N+1)^3 grid');
  //values -> Chebyshev coefficients: DCT1 / (N c_k), c_0 = c_N = 2, else 1
  SetLength(fwd, np); SetLength(back, np);
  for k := 0 to N do begin
    if (k = 0) or (k = N) then begin fwd[k] := 0.5/N; back[k] := 1; end
    else begin fwd[k] := 1.0/N; back[k] := 0.5; end;
  end;
  A := DCT1_3D(U, np, np, np);
  PA := A.DataPtr;
  for i := 0 to N do
    for j := 0 to N do
      for k := 0 to N do
        PA[(i*np + j)*np + k] := PA[(i*np + j)*np + k]*fwd[i]*fwd[j]*fwd[k];
  //the coefficients of u_xx + u_yy + u_zz
  B := TVMobj.Create(U.Rows, U.Cols);
  PB := B.DataPtr;
  SetLength(c, np); SetLength(d1, np);
  for i := 0 to N do
    for j := 0 to N do begin
      AddSecondDerivative(@PA[(i*np + j)*np], @PB[(i*np + j)*np], 1, N, c, d1);      // along z
      AddSecondDerivative(@PA[i*np*np + j], @PB[i*np*np + j], np, N, c, d1);          // along y (j is here the z index)
      AddSecondDerivative(@PA[i*np + j], @PB[i*np + j], np*np, N, c, d1);             // along x (i, j the y and z indices)
    end;
  //coefficients -> values: DCT1 of the coefficients, the inner ones halved
  for i := 0 to N do
    for j := 0 to N do
      for k := 0 to N do
        PB[(i*np + j)*np + k] := PB[(i*np + j)*np + k]*back[i]*back[j]*back[k];
  Result := DCT1_3D(B, np, np, np);
end;

{ The finite-difference Laplacian on the interior Chebyshev points, times
  minus the cell volumes W, which makes it symmetric positive definite.
  In one dimension, with h1 and h2 the gaps either side of a point,
    u'' ~ (2/(h1 + h2)) ((u_left - u)/h1 - (u - u_right)/h2),
  that is W1^-1 S with W1 = (h1 + h2)/2 and S symmetric. W is returned as
  well, since H z = r is then (-W H) z = -W r. }
function FDPreconditioner(const Nodes: TVMobj; N: Integer; out W: TDoubleArray): TVMSparseMtx;
var
  n1, i, j, k, m, row, cnt: Integer;
  w1, lo, hi: array of Double;      // per interior point: W1, 1/h to the previous point, 1/h to the next
  ri, ci: TIntegerArray;
  v: TDoubleArray;
  dg: Double;

  procedure Put(r, c: Integer; x: Double);
  begin
    ri[cnt] := r; ci[cnt] := c; v[cnt] := x; Inc(cnt);
  end;

begin
  n1 := N - 1;
  SetLength(w1, n1); SetLength(lo, n1); SetLength(hi, n1);
  for m := 0 to n1 - 1 do begin
    lo[m] := 1/Abs(Nodes.Element[m, 0] - Nodes.Element[m + 1, 0]);
    hi[m] := 1/Abs(Nodes.Element[m + 1, 0] - Nodes.Element[m + 2, 0]);
    w1[m] := 0.5*Abs(Nodes.Element[m, 0] - Nodes.Element[m + 2, 0]);
  end;
  SetLength(W, n1*n1*n1);
  SetLength(ri, 7*n1*n1*n1); SetLength(ci, 7*n1*n1*n1); SetLength(v, 7*n1*n1*n1);
  cnt := 0;
  for i := 0 to n1 - 1 do
    for j := 0 to n1 - 1 do
      for k := 0 to n1 - 1 do begin
        row := (i*n1 + j)*n1 + k;
        W[row] := w1[i]*w1[j]*w1[k];
        dg := (lo[i] + hi[i])*w1[j]*w1[k] + (lo[j] + hi[j])*w1[i]*w1[k] + (lo[k] + hi[k])*w1[i]*w1[j];
        Put(row, row, dg);
        if i > 0 then Put(row, row - n1*n1, -lo[i]*w1[j]*w1[k]);
        if i < n1 - 1 then Put(row, row + n1*n1, -hi[i]*w1[j]*w1[k]);
        if j > 0 then Put(row, row - n1, -lo[j]*w1[i]*w1[k]);
        if j < n1 - 1 then Put(row, row + n1, -hi[j]*w1[i]*w1[k]);
        if k > 0 then Put(row, row - 1, -lo[k]*w1[i]*w1[j]);
        if k < n1 - 1 then Put(row, row + 1, -hi[k]*w1[i]*w1[j]);
      end;
  SetLength(ri, cnt); SetLength(ci, cnt); SetLength(v, cnt);
  Result := TripletsToSparse(n1*n1*n1, n1*n1*n1, ri, ci, v);
end;

procedure ChebSolve3DDCT(P: TProblem; N: Integer; out U, Nodes: TVMobj; out SetupUs, SolveUs: Int64;
  out Iterations: Integer; out RelRes: Double; Tol: Double; MaxIter: Integer);
var
  Cheb: TCheb;
  n1, nn, i, j, k: Integer;
  W: TDoubleArray;
  Factor: TPardisoFactor;
  B, Z, Wv: TVMobj;
  V: array of TVMobj;               // the Krylov basis
  H: array of array of Double;      // the Hessenberg matrix, made triangular by the rotations as it grows
  cs, sn, g, y: array of Double;
  beta, t, hh: Double;
  PW, PV: PDouble;

  function Dot(const A1, A2: TVMobj): Double;
  var
    q: Integer;
    P1, P2: PDouble;
  begin
    P1 := A1.DataPtr; P2 := A2.DataPtr;
    Result := 0;
    for q := 0 to nn - 1 do Result := Result + P1[q]*P2[q];
  end;

  //H^-1 r, through the symmetric form
  function Precondition(const R: TVMobj): TVMobj;
  var
    q: Integer;
    T: TVMobj;
    PR, PT: PDouble;
  begin
    T := TVMobj.Create(nn, 1);
    PR := R.DataPtr; PT := T.DataPtr;
    for q := 0 to nn - 1 do PT[q] := -W[q]*PR[q];
    Result := Factor.Solve(T);
  end;

  //the Laplacian of the interior values X (zero on the faces), at the interior points
  function Laplacian(const X: TVMobj): TVMobj;
  begin
    Result := Reshape(Interior(ChebLaplacianDCT(Pad(X, N), N), N), nn, 1);
  end;

begin
  n1 := N - 1;
  nn := n1*n1*n1;
  Cheb := TCheb.Create(N);
  try
    Nodes := CopyObj(Cheb.X);
  finally
    Cheb.Free;
  end;
  Profiler.Start;
  Factor := TPardisoFactor.Create(FDPreconditioner(Nodes, N, W), 2);
  SetupUs := Profiler.Stop;
  try
    B := Reshape(InteriorSource(P, Nodes, N), nn, 1);
    Profiler.Start;
    //GMRES on L H^-1 y = f, u = H^-1 y: the residual it watches is that of L u = f itself
    SetLength(V, MaxIter + 1);
    SetLength(H, MaxIter + 1, MaxIter);
    SetLength(cs, MaxIter); SetLength(sn, MaxIter); SetLength(g, MaxIter + 1);
    beta := Sqrt(Dot(B, B));
    Iterations := 0;
    RelRes := 0;
    Z := TVMobj.Create(nn, 1);
    if beta > 0 then begin
      V[0] := B*(1/beta);
      g[0] := beta;
      for j := 0 to MaxIter - 1 do begin
        Wv := Laplacian(Precondition(V[j]));
        PW := Wv.DataPtr;
        for i := 0 to j do begin       // modified Gram-Schmidt
          hh := Dot(Wv, V[i]);
          H[i][j] := hh;
          PV := V[i].DataPtr;
          for k := 0 to nn - 1 do PW[k] := PW[k] - hh*PV[k];
        end;
        hh := Sqrt(Dot(Wv, Wv));
        H[j + 1][j] := hh;
        if hh > 0 then V[j + 1] := Wv*(1/hh);
        for i := 0 to j - 1 do begin   // the earlier rotations, on the new column
          t := cs[i]*H[i][j] + sn[i]*H[i + 1][j];
          H[i + 1][j] := -sn[i]*H[i][j] + cs[i]*H[i + 1][j];
          H[i][j] := t;
        end;
        t := Hypot(H[j][j], H[j + 1][j]);
        cs[j] := H[j][j]/t; sn[j] := H[j + 1][j]/t;
        H[j][j] := t; H[j + 1][j] := 0;
        g[j + 1] := -sn[j]*g[j];
        g[j] := cs[j]*g[j];
        Iterations := j + 1;
        RelRes := Abs(g[j + 1])/beta;
        if (RelRes < Tol) or (hh = 0) then Break;
      end;
      SetLength(y, Iterations);
      for i := Iterations - 1 downto 0 do begin
        t := g[i];
        for k := i + 1 to Iterations - 1 do t := t - H[i][k]*y[k];
        y[i] := t/H[i][i];
      end;
      PW := Z.DataPtr;
      for i := 0 to Iterations - 1 do begin
        PV := V[i].DataPtr;
        for k := 0 to nn - 1 do PW[k] := PW[k] + y[i]*PV[k];
      end;
      Z := Precondition(Z);
    end;
    SolveUs := Profiler.Stop;
  finally
    Factor.Free;
  end;
  U := Pad(Z, N);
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
