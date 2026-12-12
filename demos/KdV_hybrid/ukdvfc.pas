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

unit ukdvfc;

{*******************************************************************************

     The KdV equation  u_t + 6 u u_x + u_xxx = 0  on an EQUISPACED grid
     by Fourier continuation (Bruno & Lyon, J. Comput. Phys. 229, 2010;
     the FC(Gram) form, as Amlani & Bruno 2016).

     FOURIER CONTINUATION   A function on N evenly spaced points of
     -L .. L is not periodic, so its Fourier series would ring. FC adds C
     more points beyond the right-hand end, on which the function is
     carried smoothly down to zero, and the same for the left-hand end
     running the other way; since the two tails occupy the same C points
     (the grid wraps round), their sum joins the right end to the left
     end smoothly. The N + C values are then periodic and an FFT
     differentiates them. Each tail depends only on the d points nearest
     its end: those d values are resolved into Gram polynomials
     (orthonormal on the d points, FCQ) and each polynomial's
     continuation was worked out once, in 80-digit arithmetic, as a
     table (FCA; prototype/fcgram.py). With d = 5 the function is
     matched to fifth order at the ends, so a first derivative is fourth
     order there and a third derivative second order - in the interior
     it is spectral. Here u ~ 0 at both ends, so the ends hardly matter.

     WHY   The grid is even, so the third derivative's largest eigenvalue
     is (pi/h)^3: 3e3 at N = 193 on -20 .. 20, against 1e8 for the
     Chebyshev grid that resolves the solitons as well. Explicit RK4 is
     then possible (dt < 2.8 (h/pi)^3, kmExplicit), and the matrix
     exponential for Lawson's method (kmLawson, see ukdvhybrid) needs
     far fewer squarings, so it keeps its accuracy.

     BOUNDARY CONDITIONS   u(-L) = u(L) = 0 and u_x(L) = 0, as demos/KdV.
     The last is imposed through the point next to the end:
     u[N-2] = u[N-3]/4 (the one-sided three-point formula with u[N-1] = 0).
     All three are needed: with u = 0 at the ends alone the operator has
     eigenvalues with real parts up to +600 (N = 257) and every run
     blows up; with the condition at the left end instead, the same.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  SysUtils, Math, oneapi, newVM, newVMComplex, ukdvmodel, ukdvhybrid;

type
  TKdVFCMethod = (kfExplicit, kfLawson);

  TKdVFC = class
  private
    FModel: TKdVModel;
    FN, FM: Integer;       // grid points; with the continuation
    FH, FL: Double;
    FDt: Double;
    FMethod: TKdVFCMethod;
    FX: TVMobj;
    FK: array of Double;
    FE: TVMobj;            // exp(-dt/2 D3), Lawson
    procedure BC(var u: TVMobj);
    function Spectrum(const u: TVMobj): TVMobjZ;
    function DerivOf(const Z: TVMobjZ; Order: Integer): TVMobj;
    function Full(const u: TVMobj): TVMobj;
    function NonLin(const u: TVMobj): TVMobj;
  public
    FFTs, MatVecs: Integer;
    SetupMs: Double;
    // N equispaced points on the model's -L .. L. For kfExplicit a Dt
    // above the stability limit is cut to it.
    constructor Create(AModel: TKdVModel; AN: Integer; AMethod: TKdVFCMethod; ADt: Double);
    function Initial: TVMobj;
    function Exact(t: Double): TVMobj;
    function Deriv(const u: TVMobj; Order: Integer): TVMobj;
    function MaxExplicitDt: Double;
    procedure Step(var u: TVMobj);
    property X: TVMobj read FX;
    property Dt: Double read FDt write FDt;
    property N: Integer read FN;
  end;

implementation

{$I fcgram.inc}

constructor TKdVFC.Create(AModel: TKdVModel; AN: Integer; AMethod: TKdVFCMethod; ADt: Double);
var
  i, j: Integer;
  t0: QWord;
  e, r, D3: TVMobj;
begin
  inherited Create;
  t0 := GetTickCount64;
  FModel := AModel; FN := AN; FMethod := AMethod;
  FL := AModel.Params.L;
  FH := 2 * FL / (FN - 1);
  FM := FN + FCC;
  FX := TVMobj.Create(FN, 1);
  for i := 0 to FN - 1 do FX.DataPtr[i] := -FL + i * FH;
  SetLength(FK, FM div 2 + 1);
  for i := 0 to FM div 2 do FK[i] := 2 * Pi * i / (FM * FH);
  FDt := ADt;
  if AMethod = kfExplicit then
    FDt := Min(ADt, MaxExplicitDt)
  else
  begin
    // the third derivative with the boundary conditions, as a matrix
    D3 := TVMobj.Create(FN, FN);
    for j := 0 to FN - 1 do
    begin
      e := TVMobj.Create(FN, 1);
      e.DataPtr[j] := 1;
      BC(e);
      r := Deriv(e, 3);
      r.DataPtr[0] := 0; r.DataPtr[FN - 1] := 0; r.DataPtr[FN - 2] := 0;
      for i := 0 to FN - 1 do D3.DataPtr[i * FN + j] := r.DataPtr[i];
    end;
    FE := ExpM(D3 * (-0.5 * FDt));
    FFTs := 0;
  end;
  SetupMs := GetTickCount64 - t0;
end;

function TKdVFC.MaxExplicitDt: Double;
begin
  Result := 0.9 * 2.8 * IntPower(FH / Pi, 3);
end;

procedure TKdVFC.BC(var u: TVMobj);
var
  P: PDouble;
begin
  P := u.DataPtr;
  P[0] := 0; P[FN - 1] := 0;
  P[FN - 2] := 0.25 * P[FN - 3];
end;

function TKdVFC.Spectrum(const u: TVMobj): TVMobjZ;
var
  Ext: TVMobj;
  P, Q: PDouble;
  cr, cl: array[0..FCd - 1] of Double;
  i, k, m: Integer;
  s: Double;
begin
  Ext := TVMobj.Create(FM, 1);
  P := u.DataPtr; Q := Ext.DataPtr;
  Move(P^, Q^, FN * SizeOf(Double));
  // Gram coefficients of the last d points, and of the first d reversed
  for k := 0 to FCd - 1 do
  begin
    cr[k] := 0; cl[k] := 0;
    for i := 0 to FCd - 1 do
    begin
      cr[k] := cr[k] + FCQ[i, k] * P[FN - FCd + i];
      cl[k] := cl[k] + FCQ[i, k] * P[FCd - 1 - i];
    end;
  end;
  for m := 0 to FCC - 1 do
  begin
    s := 0;
    for k := 0 to FCd - 1 do
      s := s + FCA[m, k] * cr[k] + FCA[FCC - 1 - m, k] * cl[k];
    Q[FN + m] := s;
  end;
  Inc(FFTs);
  Result := FFT_R2C(Ext);
end;

function TKdVFC.DerivOf(const Z: TVMobjZ; Order: Integer): TVMobj;
var
  W: TVMobjZ;
  P: PComplex16;
  k: Integer;
  re, f: Double;
  R: TVMobj;
begin
  W := CopyObjZ(Z);
  P := W.DataPtr;
  for k := 0 to FM div 2 do
  begin
    // (i k)^order: order 1 -> i k, order 3 -> -i k^3
    f := IntPower(FK[k], Order);
    if Order = 3 then f := -f;
    re := P[k].re;
    P[k].re := -f * P[k].im;
    P[k].im := f * re;
  end;
  Inc(FFTs);
  R := FFT_C2R(W, FM);
  Result := SubMatrix(R, 0, 0, FN, 1);
end;

function TKdVFC.Deriv(const u: TVMobj; Order: Integer): TVMobj;
begin
  Result := DerivOf(Spectrum(u), Order);
end;

function TKdVFC.Full(const u: TVMobj): TVMobj;
var
  v, d1, d3: TVMobj;
  Z: TVMobjZ;
  i: Integer;
begin
  v := CopyObj(u);
  BC(v);
  Z := Spectrum(v);
  d1 := DerivOf(Z, 1);
  d3 := DerivOf(Z, 3);
  Result := TVMobj.Create(FN, 1);
  for i := 1 to FN - 3 do
    Result.DataPtr[i] := -6 * v.DataPtr[i] * d1.DataPtr[i] - d3.DataPtr[i];
end;

function TKdVFC.NonLin(const u: TVMobj): TVMobj;
var
  v, d1: TVMobj;
  i: Integer;
begin
  v := CopyObj(u);
  BC(v);
  d1 := Deriv(v, 1);
  Result := TVMobj.Create(FN, 1);
  for i := 1 to FN - 3 do
    Result.DataPtr[i] := -6 * v.DataPtr[i] * d1.DataPtr[i];
end;

procedure TKdVFC.Step(var u: TVMobj);
var
  a, b, c, d, Eu: TVMobj;
begin
  if FMethod = kfExplicit then
  begin
    a := Full(u);
    b := Full(u + a * (0.5 * FDt));
    c := Full(u + b * (0.5 * FDt));
    d := Full(u + c * FDt);
    u := u + (a + (b + c) * 2.0 + d) * (FDt / 6);
  end
  else
  begin
    Inc(MatVecs, 5);
    Eu := MatMult(FE, u);
    a := NonLin(u);
    b := NonLin(MatMult(FE, u + a * (0.5 * FDt)));
    c := NonLin(Eu + b * (0.5 * FDt));
    d := NonLin(MatMult(FE, Eu + c * FDt));
    u := MatMult(FE, Eu + MatMult(FE, a) * (FDt / 6) + (b + c) * (FDt / 3)) + d * (FDt / 6);
  end;
  BC(u);
end;

function TKdVFC.Exact(t: Double): TVMobj;
var
  i: Integer;
begin
  Result := TVMobj.Create(FN, 1);
  for i := 0 to FN - 1 do
    Result.DataPtr[i] := FModel.ExactAt(FX.DataPtr[i], t);
end;

function TKdVFC.Initial: TVMobj;
begin
  Result := Exact(0);
end;

end.
