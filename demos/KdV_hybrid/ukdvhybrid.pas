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

     The stepping itself is newVMode's (2026-12-12): TStrangRK4 and
     TLawsonRK4 with L = -M3 and this unit's nonlinear term, RK4Step for
     the uniform-grid Strang scheme, MatExp for the exponential.

     See kdvhybrideval.lpr for the comparison with Kaps-Rentrop.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  SysUtils, Math, oneapi, newVM, newVMComplex, newVMode, ukdvmodel;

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
    FStepper: TODESplitStepper;   // newVMode's Strang or Lawson class
    // the nonlinear term, as newVMode's TODEFunc
    function FCheb(t: Double; const u: TVMobj): TVMobj;
    function FUni(t: Double; const v: TVMobj): TVMobj;
    function FVia(t: Double; const u: TVMobj): TVMobj;
  public
    MatVecs, FFTs: Integer;   // counted since Create
    SetupMs: Double;
    // MU, the uniform grid's size, must be odd; Dt is the step
    constructor Create(AModel: TKdVModel; AMethod: TKdVMethod; ADt: Double; AMU: Integer);
    destructor Destroy; override;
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

implementation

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
  if AMethod = kmStrangUniform then FE := MatExp(FModel.M3 * (-0.5 * ADt));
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
    if AMethod = kmStrangUniform then
    begin
      FPE := MatMult(FToU, FE);
      FER := MatMult(FE, FFromU);
    end;
    SetLength(FK, FMU div 2 + 1);
    for i := 0 to FMU div 2 do FK[i] := Pi * i / L;
  end;
  // the stiff linear part is L = -M3; newVMode does the stepping
  case AMethod of
    kmStrangCheb: FStepper := TStrangRK4.Create(FModel.M3 * (-1.0), @FCheb, ADt);
    kmLawsonCheb: FStepper := TLawsonRK4.Create(FModel.M3 * (-1.0), @FCheb, ADt);
    kmLawsonUniform: FStepper := TLawsonRK4.Create(FModel.M3 * (-1.0), @FVia, ADt);
  end;
  SetupMs := GetTickCount64 - t0;
end;

destructor TKdVHybrid.Destroy;
begin
  FStepper.Free;
  inherited Destroy;
end;

function TKdVHybrid.FCheb(t: Double; const u: TVMobj): TVMobj;
begin
  Inc(MatVecs);
  Result := (u * MatMult(FModel.M1, u)) * (-6.0);
end;

function TKdVHybrid.FUni(t: Double; const v: TVMobj): TVMobj;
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

function TKdVHybrid.FVia(t: Double; const u: TVMobj): TVMobj;
begin
  Inc(MatVecs, 2);
  Result := MatMult(FFromU, FUni(t, MatMult(FToU, u)));
end;

procedure TKdVHybrid.Step(var u: TVMobj);
var
  t: Double;
  v: TVMobj;
begin
  t := 0;                          // the equation has no explicit time
  case FMethod of
    kmStrangUniform:
      begin
        // the linear half steps carry the transfers: FPE, FER
        Inc(MatVecs, 2);
        v := MatMult(FPE, u);
        RK4Step(@FUni, t, v, FDt);
        u := MatMult(FER, v);
      end;
    kmStrangCheb:
      begin
        Inc(MatVecs, 2);
        FStepper.Step(t, u);
      end;
  else
    Inc(MatVecs, 5);
    FStepper.Step(t, u);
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
