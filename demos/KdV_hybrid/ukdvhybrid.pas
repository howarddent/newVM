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

unit ukdvhybrid;

{*******************************************************************************

     Explicit-looking time stepping for demos/KdV's Chebyshev model of

         u_t + 6 u u_x + u_xxx = 0 .

     THE DIFFICULTY   On N + 1 Chebyshev points the third derivative's
     matrix M3 has eigenvalues up to ~0.04 N^6 / L^3 (1e7 at N = 128,
     L = 20), because the points crowd to within L pi^2/(2 N^2) of each
     other at the ends. An explicit step for the whole equation must be
     below 2.8e-7 there: twenty million steps to t = 5.5. demos/KdV
     therefore uses an implicit method (Kaps-Rentrop), which factorises a
     dense Jacobian every step.

     THE IDEA TRIED HERE   Split the equation. The stiff part is linear
     with a constant matrix, u_t = -M3 u, so over a step it is solved
     exactly by the matrix E = exp(-dt M3), worked out once: there is no
     step limit from it at all, and a step costs a matrix-vector product.
     What is left, u_t = -6 u u_x, is stepped explicitly (RK4), either

       - on the Chebyshev grid itself (M1 for u_x), or
       - on a uniform grid: the polynomial is evaluated at MU evenly
         spaced points (barycentric, exact), stepped there with a Fourier
         derivative (FFT) in the conservative form -3 (u^2)_x, and the
         result's trigonometric interpolant evaluated back at the
         Chebyshev points. Both transfers are matrices worked out once,
         and are folded into E, so the detour costs nothing extra in
         matrix products. The domain is treated as periodic on the
         uniform grid, which is harmless while u is ~0 at both ends.

     Two ways of putting the parts together:

       Strang    E(dt/2), a nonlinear step dt, E(dt/2): second order.
       Lawson    the integrating-factor form of RK4: v = exp(t M3) u is
                 stepped by RK4, so the linear part is exact and there
                 is no splitting error: fourth order. E(dt/2) is all it
                 needs.

     WHAT THE NONLINEAR PART'S LIMIT IS   6 u u_x on the Chebyshev grid
     is not stiff here: the solitons stay away from the crowded ends,
     where u ~ 0, so the limit is set by the spacing where they are
     (L pi/N, coarser than the uniform grid's). RK4 is stable to dt ~
     0.05 at N = 128 either way. The uniform grid would matter for a
     solution that is large at the ends.

     MATRIX EXPONENTIAL   scaling and squaring with the (13,13) Pade
     approximant (ExpM), on newVM's MatMult and LinearSolve.

     See kdvhybrideval.lpr for the comparison with Kaps-Rentrop.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  SysUtils, Math, oneapi, newVM, newVMComplex, ukdvmodel;

type
  TKdVMethod = (kmStrangCheb, kmStrangUniform, kmLawsonCheb, kmLawsonUniform);

  TKdVHybrid = class
  private
    FModel: TKdVModel;
    FMethod: TKdVMethod;
    FDt: Double;
    FMU: Integer;
    FE: TVMobj;            // exp(-dt/2 M3)
    FToU, FFromU: TVMobj;  // Chebyshev -> uniform, uniform -> Chebyshev
    FPE, FER: TVMobj;      // FToU FE and FE FFromU (Strang on the uniform grid)
    FK: array of Double;   // wavenumbers of the uniform grid
    function FCheb(const u: TVMobj): TVMobj;
    function FUni(const v: TVMobj): TVMobj;
    function FVia(const u: TVMobj): TVMobj;
    function RK4Cheb(const u: TVMobj): TVMobj;
    function RK4Uni(const v: TVMobj): TVMobj;
    function Lawson(const u: TVMobj; Uniform: Boolean): TVMobj;
  public
    MatVecs, FFTs: Integer;   // counted since Create
    SetupMs: Double;
    // MU, the uniform grid's size, must be odd; Dt is the step
    constructor Create(AModel: TKdVModel; AMethod: TKdVMethod; ADt: Double; AMU: Integer);
    procedure Step(var u: TVMobj);
    // NSteps steps
    procedure Advance(var u: TVMobj; NSteps: Integer);
    // the largest error of a Chebyshev -> uniform -> Chebyshev round trip of u
    function RoundTrip(const u: TVMobj): Double;
    property Dt: Double read FDt;
  end;

const
  KdVMethodName: array[TKdVMethod] of string = (
    'Strang, nonlinear step on the Chebyshev grid',
    'Strang, nonlinear step on a uniform grid',
    'Lawson RK4, Chebyshev grid',
    'Lawson RK4, nonlinear term on a uniform grid');

// exp(A) for a square matrix
function ExpM(const A: TVMobj): TVMobj;
// the largest eigenvalue's size, roughly: the 1-norm (largest column sum)
function Norm1(const A: TVMobj): Double;

implementation

function Norm1(const A: TVMobj): Double;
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

function ExpM(const A: TVMobj): TVMobj;
{ Higham's scaling and squaring (SIAM J. Matrix Anal. Appl. 26, 2005):
  the (13,13) Pade approximant once the 1-norm is below 5.37. A (6,6)
  approximant needs the norm below 0.5, so four more squarings, and each
  squaring of this very non-normal matrix loses digits: with it the
  steppers' error stalled near 1e-3 at N = 256. }
const
  B: array[0..13] of Double = (64764752532480000.0, 32382376266240000.0,
    7771770303897600.0, 1187353796428800.0, 129060195264000.0, 10559470521600.0,
    670442572800.0, 33522128640.0, 1323241920.0, 40840800.0, 960960.0, 16380.0,
    182.0, 1.0);
var
  n, k, sq, i: Integer;
  c, d4, d6, d8: Double;
  Asc, A2, A4, A6, U, V, Eye, Num, Den: TVMobj;
begin
  n := A.Rows;
  // the scaling from ||A^k||^(1/k), k = 4, 6, 8, not from ||A|| (Al-Mohy
  // and Higham 2009): for this non-normal matrix that is two squarings
  // fewer, and every squaring costs accuracy
  A2 := MatMult(A, A); A4 := MatMult(A2, A2); A6 := MatMult(A4, A2);
  d4 := Power(Norm1(A4), 1 / 4); d6 := Power(Norm1(A6), 1 / 6);
  d8 := Power(Norm1(MatMult(A4, A4)), 1 / 8);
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
  LinearSolve(Den, Num);       // Num := Den^-1 Num
  Result := Num;
  for k := 1 to sq do Result := MatMult(Result, Result);
end;

constructor TKdVHybrid.Create(AModel: TKdVModel; AMethod: TKdVMethod; ADt: Double; AMU: Integer);
var
  n, i, j: Integer;
  L, th, xe: Double;
  X: TVMobj;
  t0: QWord;
begin
  inherited Create;
  t0 := GetTickCount64;
  FModel := AModel; FMethod := AMethod; FDt := ADt;
  FE := ExpM(FModel.M3 * (-0.5 * ADt));
  if AMethod in [kmStrangUniform, kmLawsonUniform] then
  begin
    if not Odd(AMU) then Inc(AMU);
    FMU := AMU;
    n := FModel.Params.N - 1; L := FModel.Params.L;
    X := FModel.X;
    // uniform points x_i = -L + 2 L i / MU, i = 0 .. MU-1 (periodic)
    FToU := SubMatrix(FModel.InterpMatrix(FMU + 1), 0, 0, FMU, n);
    // trigonometric interpolation back: the Dirichlet kernel of an odd grid
    FFromU := TVMobj.Create(n, FMU);
    for i := 0 to n - 1 do
      for j := 0 to FMU - 1 do
      begin
        xe := -L + 2 * L * j / FMU;
        th := Pi * (X.DataPtr[i] - xe) / L;
        if Abs(Sin(0.5 * th)) < 1e-13 then
          FFromU.DataPtr[i * FMU + j] := 1
        else
          FFromU.DataPtr[i * FMU + j] := Sin(0.5 * FMU * th) / (FMU * Sin(0.5 * th));
      end;
    FPE := MatMult(FToU, FE);
    FER := MatMult(FE, FFromU);
    SetLength(FK, FMU div 2 + 1);
    for i := 0 to FMU div 2 do FK[i] := Pi * i / L;
  end;
  SetupMs := GetTickCount64 - t0;
end;

function TKdVHybrid.FCheb(const u: TVMobj): TVMobj;
begin
  Inc(MatVecs);
  Result := (u * MatMult(FModel.M1, u)) * (-6.0);
end;

function TKdVHybrid.FUni(const v: TVMobj): TVMobj;
// -3 (v^2)_x by FFT
var
  Z: TVMobjZ;
  P: PComplex16;
  k: Integer;
  re: Double;
begin
  Inc(FFTs, 2);
  Z := FFT_R2C(v * v);
  P := Z.DataPtr;
  for k := 0 to FMU div 2 do
  begin
    re := P[k].re;
    P[k].re := 3 * FK[k] * P[k].im;
    P[k].im := -3 * FK[k] * re;
  end;
  Result := FFT_C2R(Z, FMU);
end;

function TKdVHybrid.FVia(const u: TVMobj): TVMobj;
begin
  Inc(MatVecs, 2);
  Result := MatMult(FFromU, FUni(MatMult(FToU, u)));
end;

function TKdVHybrid.RK4Cheb(const u: TVMobj): TVMobj;
var
  a, b, c, d: TVMobj;
begin
  a := FCheb(u);
  b := FCheb(u + a * (0.5 * FDt));
  c := FCheb(u + b * (0.5 * FDt));
  d := FCheb(u + c * FDt);
  Result := u + (a + (b + c) * 2.0 + d) * (FDt / 6);
end;

function TKdVHybrid.RK4Uni(const v: TVMobj): TVMobj;
var
  a, b, c, d: TVMobj;
begin
  a := FUni(v);
  b := FUni(v + a * (0.5 * FDt));
  c := FUni(v + b * (0.5 * FDt));
  d := FUni(v + c * FDt);
  Result := v + (a + (b + c) * 2.0 + d) * (FDt / 6);
end;

function TKdVHybrid.Lawson(const u: TVMobj; Uniform: Boolean): TVMobj;
var
  a, b, c, d, Eu: TVMobj;

  function F(const w: TVMobj): TVMobj;
  begin
    if Uniform then Result := FVia(w) else Result := FCheb(w);
  end;

begin
  Inc(MatVecs, 5);
  Eu := MatMult(FE, u);
  a := F(u);
  b := F(MatMult(FE, u + a * (0.5 * FDt)));
  c := F(Eu + b * (0.5 * FDt));
  d := F(MatMult(FE, Eu + c * FDt));
  Result := MatMult(FE, Eu + MatMult(FE, a) * (FDt / 6) + (b + c) * (FDt / 3)) + d * (FDt / 6);
end;

procedure TKdVHybrid.Step(var u: TVMobj);
begin
  case FMethod of
    kmStrangCheb:
      begin
        Inc(MatVecs, 2);
        u := MatMult(FE, RK4Cheb(MatMult(FE, u)));
      end;
    kmStrangUniform:
      begin
        Inc(MatVecs, 2);
        u := MatMult(FER, RK4Uni(MatMult(FPE, u)));
      end;
    kmLawsonCheb: u := Lawson(u, False);
    kmLawsonUniform: u := Lawson(u, True);
  end;
end;

procedure TKdVHybrid.Advance(var u: TVMobj; NSteps: Integer);
var
  i: Integer;
begin
  for i := 1 to NSteps do Step(u);
end;

function TKdVHybrid.RoundTrip(const u: TVMobj): Double;
var
  r: TVMobj;
  i: Integer;
begin
  Result := 0;
  if FMU = 0 then Exit;
  r := MatMult(FFromU, MatMult(FToU, u));
  for i := 0 to u.Rows - 1 do
    Result := Max(Result, Abs(r.DataPtr[i] - u.DataPtr[i]));
end;

end.
