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

unit newVMvml;

{*******************************************************************************

     Elementwise maths for the four TVMobj* types, beyond the Sin/Cos/Tan/
     Sinh/Sqr/Sqrt/Reciprocal/Exp/Ln each type's own unit already has.

     Backed by MKL's vector-maths library (VML, the vd*/vs*/vz*/vc* entry
     points), with a plain-Pascal body for a machine without MKL.

     Every function takes TVMobj* arguments and returns a new object of the
     same dimensions; the arguments are left untouched. All are declared
     "overload", as the type units' own Sin/Cos/... are, so the Math and
     System functions of the same name stay reachable for plain numbers.

     WHICH TYPES
       All four (TVMobj, TVMobjS, TVMobjZ, TVMobjC):
         ArcSin ArcCos ArcTan Cosh Tanh ArcSinh ArcCosh ArcTanh Log10
         Power(A,B)  Power(A,k)  Abs
       Real only (TVMobj, TVMobjS) - VML has no complex version:
         Log2 Log1p Expm1 Exp2 Exp10 Cbrt InvSqrt InvCbrt Pow2o3 Pow3o2
         Erf Erfc ErfInv ErfcInv CdfNorm CdfNormInv LGamma TGamma ExpInt1
         Floor Ceil Trunc Round NearbyInt Rint Frac Modf
         CosPi SinPi TanPi CosD SinD TanD SinCos
         ArcTan2 Hypot FMod Remainder FMax FMin CopySign FDim LinearFrac
       Complex only (TVMobjZ, TVMobjC):
         Arg Conj MulByConj, and CIS (real in, complex out)

     Abs and Arg of a complex object return the matching REAL type
     (TVMobjZ -> TVMobj, TVMobjC -> TVMobjS). Complex results are principal
     values, as VML's are.

     NAMES follow Pascal's Math unit where it has the function (ArcSin, not
     Asin; Power, not Pow); the rest keep VML's name.

     NO DOMAIN CHECKS, as with the type units' Reciprocal: VML returns NaN
     or infinity for an argument outside a function's domain, while the
     plain-Pascal bodies may instead raise a floating-point exception.

     BACK ENDS
       USE_VML (MKL found, and PUREPASCAL not set): every function is one
       VML call. On Unix the entry points are link-time externals, resolved
       through OneAPI.pas's mkl_rt $Linklib; on Windows they are procedural
       variables filled in from OneAPI's MKLProc when this unit starts, the
       same arrangement OneAPI.pas uses for its own MKL bindings. They are
       declared here, not in OneAPI.pas, so a program that does not use
       this unit does not depend on these symbols being exported.

       Otherwise: plain loops over scalar functions. The single-precision
       and complex-single bodies compute in double and round the result.
       Erf/Erfc use a series below |x| = 2 and a continued fraction above;
       ErfInv/ErfcInv refine a starting estimate with Halley's method;
       LGamma/TGamma use the Lanczos approximation (g = 7, 9 terms);
       ExpInt1 uses its power series up to x = 1 and a continued fraction
       above. These agree with VML to about 1e-13 relative, not to the
       last bit. Accelerate's vForce is not used here.

*******************************************************************************}

{$mode delphi}{$H+}
{$Align 8}
{$POINTERMATH ON}

{$I newVMConfig.inc}
{$IFDEF HAVE_MKL}
  {$IFNDEF PUREPASCAL}
    {$DEFINE USE_VML}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, OneAPI, newVM, newVMSingle, newVMComplex, newVMComplexSingle;

{ Inverse trigonometric, hyperbolic and base-10 logarithm - all four types. }
function ArcSin(const A: TVMobj): TVMobj; overload;  //inverse sine
function ArcSin(const A: TVMobjS): TVMobjS; overload;
function ArcSin(const A: TVMobjZ): TVMobjZ; overload;
function ArcSin(const A: TVMobjC): TVMobjC; overload;
function ArcCos(const A: TVMobj): TVMobj; overload;  //inverse cosine
function ArcCos(const A: TVMobjS): TVMobjS; overload;
function ArcCos(const A: TVMobjZ): TVMobjZ; overload;
function ArcCos(const A: TVMobjC): TVMobjC; overload;
function ArcTan(const A: TVMobj): TVMobj; overload;  //inverse tangent
function ArcTan(const A: TVMobjS): TVMobjS; overload;
function ArcTan(const A: TVMobjZ): TVMobjZ; overload;
function ArcTan(const A: TVMobjC): TVMobjC; overload;
function Cosh(const A: TVMobj): TVMobj; overload;  //hyperbolic cosine
function Cosh(const A: TVMobjS): TVMobjS; overload;
function Cosh(const A: TVMobjZ): TVMobjZ; overload;
function Cosh(const A: TVMobjC): TVMobjC; overload;
function Tanh(const A: TVMobj): TVMobj; overload;  //hyperbolic tangent
function Tanh(const A: TVMobjS): TVMobjS; overload;
function Tanh(const A: TVMobjZ): TVMobjZ; overload;
function Tanh(const A: TVMobjC): TVMobjC; overload;
function ArcSinh(const A: TVMobj): TVMobj; overload;  //inverse hyperbolic sine
function ArcSinh(const A: TVMobjS): TVMobjS; overload;
function ArcSinh(const A: TVMobjZ): TVMobjZ; overload;
function ArcSinh(const A: TVMobjC): TVMobjC; overload;
function ArcCosh(const A: TVMobj): TVMobj; overload;  //inverse hyperbolic cosine
function ArcCosh(const A: TVMobjS): TVMobjS; overload;
function ArcCosh(const A: TVMobjZ): TVMobjZ; overload;
function ArcCosh(const A: TVMobjC): TVMobjC; overload;
function ArcTanh(const A: TVMobj): TVMobj; overload;  //inverse hyperbolic tangent
function ArcTanh(const A: TVMobjS): TVMobjS; overload;
function ArcTanh(const A: TVMobjZ): TVMobjZ; overload;
function ArcTanh(const A: TVMobjC): TVMobjC; overload;
function Log10(const A: TVMobj): TVMobj; overload;  //base-10 logarithm
function Log10(const A: TVMobjS): TVMobjS; overload;
function Log10(const A: TVMobjZ): TVMobjZ; overload;
function Log10(const A: TVMobjC): TVMobjC; overload;

{ Real only: logarithms and exponentials, roots, special functions,
  rounding, and trigonometric functions of pi*x and of degrees. }
function Log2(const A: TVMobj): TVMobj; overload;  //base-2 logarithm
function Log2(const A: TVMobjS): TVMobjS; overload;
function Log1p(const A: TVMobj): TVMobj; overload;  //ln(1+x), accurate for small x
function Log1p(const A: TVMobjS): TVMobjS; overload;
function Expm1(const A: TVMobj): TVMobj; overload;  //exp(x)-1, accurate for small x
function Expm1(const A: TVMobjS): TVMobjS; overload;
function Exp2(const A: TVMobj): TVMobj; overload;  //2^x
function Exp2(const A: TVMobjS): TVMobjS; overload;
function Exp10(const A: TVMobj): TVMobj; overload;  //10^x
function Exp10(const A: TVMobjS): TVMobjS; overload;
function Cbrt(const A: TVMobj): TVMobj; overload;  //cube root
function Cbrt(const A: TVMobjS): TVMobjS; overload;
function InvSqrt(const A: TVMobj): TVMobj; overload;  //1/sqrt(x)
function InvSqrt(const A: TVMobjS): TVMobjS; overload;
function InvCbrt(const A: TVMobj): TVMobj; overload;  //1/cbrt(x)
function InvCbrt(const A: TVMobjS): TVMobjS; overload;
function Pow2o3(const A: TVMobj): TVMobj; overload;  //x^(2/3)
function Pow2o3(const A: TVMobjS): TVMobjS; overload;
function Pow3o2(const A: TVMobj): TVMobj; overload;  //x^(3/2)
function Pow3o2(const A: TVMobjS): TVMobjS; overload;
function Erf(const A: TVMobj): TVMobj; overload;  //error function
function Erf(const A: TVMobjS): TVMobjS; overload;
function Erfc(const A: TVMobj): TVMobj; overload;  //complementary error function
function Erfc(const A: TVMobjS): TVMobjS; overload;
function ErfInv(const A: TVMobj): TVMobj; overload;  //inverse error function
function ErfInv(const A: TVMobjS): TVMobjS; overload;
function ErfcInv(const A: TVMobj): TVMobj; overload;  //inverse complementary error function
function ErfcInv(const A: TVMobjS): TVMobjS; overload;
function CdfNorm(const A: TVMobj): TVMobj; overload;  //standard normal cumulative distribution
function CdfNorm(const A: TVMobjS): TVMobjS; overload;
function CdfNormInv(const A: TVMobj): TVMobj; overload;  //inverse of the standard normal cumulative distribution
function CdfNormInv(const A: TVMobjS): TVMobjS; overload;
function LGamma(const A: TVMobj): TVMobj; overload;  //ln|gamma(x)|
function LGamma(const A: TVMobjS): TVMobjS; overload;
function TGamma(const A: TVMobj): TVMobj; overload;  //gamma function
function TGamma(const A: TVMobjS): TVMobjS; overload;
function ExpInt1(const A: TVMobj): TVMobj; overload;  //exponential integral E1(x), x > 0
function ExpInt1(const A: TVMobjS): TVMobjS; overload;
function Floor(const A: TVMobj): TVMobj; overload;  //round towards minus infinity
function Floor(const A: TVMobjS): TVMobjS; overload;
function Ceil(const A: TVMobj): TVMobj; overload;  //round towards plus infinity
function Ceil(const A: TVMobjS): TVMobjS; overload;
function Trunc(const A: TVMobj): TVMobj; overload;  //round towards zero
function Trunc(const A: TVMobjS): TVMobjS; overload;
function Round(const A: TVMobj): TVMobj; overload;  //round to nearest, halves away from zero
function Round(const A: TVMobjS): TVMobjS; overload;
function NearbyInt(const A: TVMobj): TVMobj; overload;  //round to nearest, halves to even
function NearbyInt(const A: TVMobjS): TVMobjS; overload;
function Rint(const A: TVMobj): TVMobj; overload;  //round to nearest, halves to even
function Rint(const A: TVMobjS): TVMobjS; overload;
function Frac(const A: TVMobj): TVMobj; overload;  //fractional part, x - Trunc(x)
function Frac(const A: TVMobjS): TVMobjS; overload;
function CosPi(const A: TVMobj): TVMobj; overload;  //cos(pi*x)
function CosPi(const A: TVMobjS): TVMobjS; overload;
function SinPi(const A: TVMobj): TVMobj; overload;  //sin(pi*x)
function SinPi(const A: TVMobjS): TVMobjS; overload;
function TanPi(const A: TVMobj): TVMobj; overload;  //tan(pi*x)
function TanPi(const A: TVMobjS): TVMobjS; overload;
function CosD(const A: TVMobj): TVMobj; overload;  //cosine of x in degrees
function CosD(const A: TVMobjS): TVMobjS; overload;
function SinD(const A: TVMobj): TVMobj; overload;  //sine of x in degrees
function SinD(const A: TVMobjS): TVMobjS; overload;
function TanD(const A: TVMobj): TVMobj; overload;  //tangent of x in degrees
function TanD(const A: TVMobjS): TVMobjS; overload;

{ Real only, two arguments of the same dimensions. }
function ArcTan2(const A, B: TVMobj): TVMobj; overload;  //four-quadrant inverse tangent of A/B (A is y, B is x)
function ArcTan2(const A, B: TVMobjS): TVMobjS; overload;
function Hypot(const A, B: TVMobj): TVMobj; overload;  //sqrt(A^2+B^2)
function Hypot(const A, B: TVMobjS): TVMobjS; overload;
function FMod(const A, B: TVMobj): TVMobj; overload;  //remainder of A/B with the sign of A (C fmod)
function FMod(const A, B: TVMobjS): TVMobjS; overload;
function Remainder(const A, B: TVMobj): TVMobj; overload;  //IEEE remainder of A/B (quotient rounded to nearest even)
function Remainder(const A, B: TVMobjS): TVMobjS; overload;
function FMax(const A, B: TVMobj): TVMobj; overload;  //larger of A and B
function FMax(const A, B: TVMobjS): TVMobjS; overload;
function FMin(const A, B: TVMobj): TVMobj; overload;  //smaller of A and B
function FMin(const A, B: TVMobjS): TVMobjS; overload;
function CopySign(const A, B: TVMobj): TVMobj; overload;  //magnitude of A with the sign of B
function CopySign(const A, B: TVMobjS): TVMobjS; overload;
function FDim(const A, B: TVMobj): TVMobj; overload;  //positive difference, max(A-B, 0)
function FDim(const A, B: TVMobjS): TVMobjS; overload;

{ Power(A,B) raises each element of A to the matching element of B;
  Power(A,K) raises every element to the one exponent K. A negative real
  base with a non-integer exponent gives NaN. }
function Power(const A, B: TVMobj): TVMobj; overload;
function Power(const A, B: TVMobjS): TVMobjS; overload;
function Power(const A, B: TVMobjZ): TVMobjZ; overload;
function Power(const A, B: TVMobjC): TVMobjC; overload;
function Power(const A: TVMobj; K: Double): TVMobj; overload;
function Power(const A: TVMobjS; K: Single): TVMobjS; overload;
function Power(const A: TVMobjZ; const K: TComplex16): TVMobjZ; overload;
function Power(const A: TVMobjC; const K: TComplex8): TVMobjC; overload;

{ Absolute value. For a complex object this is the modulus, returned as
  the matching real type. }
function Abs(const A: TVMobj): TVMobj; overload;
function Abs(const A: TVMobjS): TVMobjS; overload;
function Abs(const A: TVMobjZ): TVMobj; overload;
function Abs(const A: TVMobjC): TVMobjS; overload;

{ Complex only. Arg is the argument (phase) in (-pi, pi], as the matching
  real type; Conj the complex conjugate; MulByConj is A[i]*conj(B[i]);
  CIS takes a real object and returns cos(x) + i*sin(x). }
function Arg(const A: TVMobjZ): TVMobj; overload;
function Arg(const A: TVMobjC): TVMobjS; overload;
function Conj(const A: TVMobjZ): TVMobjZ; overload;
function Conj(const A: TVMobjC): TVMobjC; overload;
function MulByConj(const A, B: TVMobjZ): TVMobjZ; overload;
function MulByConj(const A, B: TVMobjC): TVMobjC; overload;
function CIS(const A: TVMobj): TVMobjZ; overload;
function CIS(const A: TVMobjS): TVMobjC; overload;

{ Real only, two results. SinCos returns sin and cos of A in one pass;
  Modf splits A into its integer part (rounded towards zero) and its
  fractional part, both with the sign of A. }
procedure SinCos(const A: TVMobj; out S, C: TVMobj); overload;
procedure SinCos(const A: TVMobjS; out S, C: TVMobjS); overload;
procedure Modf(const A: TVMobj; out IntPart, FracPart: TVMobj); overload;
procedure Modf(const A: TVMobjS; out IntPart, FracPart: TVMobjS); overload;

{ Real only. LinearFrac is (ScaleA*A[i] + ShiftA)/(ScaleB*B[i] + ShiftB). }
function LinearFrac(const A, B: TVMobj; ScaleA, ShiftA, ScaleB, ShiftB: Double): TVMobj; overload;
function LinearFrac(const A, B: TVMobjS; ScaleA, ShiftA, ScaleB, ShiftB: Single): TVMobjS; overload;

implementation

{$IFDEF USE_VML}
{ MKL VML entry points, default accuracy mode: (n, input(s), output). The
  complex Powx forms take their exponent by value, as a TComplex16/
  TComplex8 record - the convention OneAPI.pas's lapacke_zlaset uses. }
  {$IFDEF WINDOWS}
var
  vdAsin : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAsin : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAsin : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcAsin : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdAcos : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAcos : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAcos : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcAcos : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdAtan : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAtan : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAtan : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcAtan : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdCosh : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCosh : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzCosh : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcCosh : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdTanh : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsTanh : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzTanh : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcTanh : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdAsinh : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAsinh : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAsinh : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcAsinh : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdAcosh : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAcosh : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAcosh : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcAcosh : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdAtanh : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAtanh : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAtanh : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcAtanh : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdLog10 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsLog10 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzLog10 : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vcLog10 : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vdLog2 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsLog2 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdLog1p : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsLog1p : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdExpm1 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsExpm1 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdExp2 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsExp2 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdExp10 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsExp10 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdCbrt : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCbrt : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdInvSqrt : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsInvSqrt : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdInvCbrt : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsInvCbrt : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdPow2o3 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsPow2o3 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdPow3o2 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsPow3o2 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdErf : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsErf : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdErfc : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsErfc : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdErfInv : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsErfInv : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdErfcInv : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsErfcInv : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdCdfNorm : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCdfNorm : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdCdfNormInv : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCdfNormInv : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdLGamma : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsLGamma : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdTGamma : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsTGamma : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdExpInt1 : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsExpInt1 : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdFloor : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsFloor : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdCeil : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCeil : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdTrunc : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsTrunc : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdRound : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsRound : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdNearbyInt : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsNearbyInt : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdRint : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsRint : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdFrac : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsFrac : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdCospi : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCospi : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdSinpi : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsSinpi : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdTanpi : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsTanpi : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdCosd : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsCosd : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdSind : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsSind : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdTand : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsTand : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vdAtan2 : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsAtan2 : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdHypot : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsHypot : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdFmod : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsFmod : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdRemainder : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsRemainder : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdFmax : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsFmax : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdFmin : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsFmin : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdCopySign : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsCopySign : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdFdim : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsFdim : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vdPow : procedure(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl;
  vsPow : procedure(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl;
  vzPow : procedure(n: Integer; a: PComplex16; b: PComplex16; r: PComplex16); cdecl;
  vcPow : procedure(n: Integer; a: PComplex8; b: PComplex8; r: PComplex8); cdecl;
  vdPowx : procedure(n: Integer; a: PDouble; b: Double; r: PDouble); cdecl;
  vsPowx : procedure(n: Integer; a: PSingle; b: Single; r: PSingle); cdecl;
  vzPowx : procedure(n: Integer; a: PComplex16; b: TComplex16; r: PComplex16); cdecl;
  vcPowx : procedure(n: Integer; a: PComplex8; b: TComplex8; r: PComplex8); cdecl;
  vdAbs : procedure(n: Integer; a: PDouble; r: PDouble); cdecl;
  vsAbs : procedure(n: Integer; a: PSingle; r: PSingle); cdecl;
  vzAbs : procedure(n: Integer; a: PComplex16; r: PDouble); cdecl;
  vzArg : procedure(n: Integer; a: PComplex16; r: PDouble); cdecl;
  vzConj : procedure(n: Integer; a: PComplex16; r: PComplex16); cdecl;
  vzMulByConj : procedure(n: Integer; a: PComplex16; b: PComplex16; r: PComplex16); cdecl;
  vzCIS : procedure(n: Integer; a: PDouble; r: PComplex16); cdecl;
  vcAbs : procedure(n: Integer; a: PComplex8; r: PSingle); cdecl;
  vcArg : procedure(n: Integer; a: PComplex8; r: PSingle); cdecl;
  vcConj : procedure(n: Integer; a: PComplex8; r: PComplex8); cdecl;
  vcMulByConj : procedure(n: Integer; a: PComplex8; b: PComplex8; r: PComplex8); cdecl;
  vcCIS : procedure(n: Integer; a: PSingle; r: PComplex8); cdecl;
  vdSinCos : procedure(n: Integer; a: PDouble; r1: PDouble; r2: PDouble); cdecl;
  vdModf : procedure(n: Integer; a: PDouble; r1: PDouble; r2: PDouble); cdecl;
  vdLinearFrac : procedure(n: Integer; a: PDouble; b: PDouble; scalea, shifta, scaleb, shiftb: Double; r: PDouble); cdecl;
  vsSinCos : procedure(n: Integer; a: PSingle; r1: PSingle; r2: PSingle); cdecl;
  vsModf : procedure(n: Integer; a: PSingle; r1: PSingle; r2: PSingle); cdecl;
  vsLinearFrac : procedure(n: Integer; a: PSingle; b: PSingle; scalea, shifta, scaleb, shiftb: Single; r: PSingle); cdecl;

procedure LoadVMLFunctions;
begin
  @vdAsin := MKLProc('vdAsin');
  @vsAsin := MKLProc('vsAsin');
  @vzAsin := MKLProc('vzAsin');
  @vcAsin := MKLProc('vcAsin');
  @vdAcos := MKLProc('vdAcos');
  @vsAcos := MKLProc('vsAcos');
  @vzAcos := MKLProc('vzAcos');
  @vcAcos := MKLProc('vcAcos');
  @vdAtan := MKLProc('vdAtan');
  @vsAtan := MKLProc('vsAtan');
  @vzAtan := MKLProc('vzAtan');
  @vcAtan := MKLProc('vcAtan');
  @vdCosh := MKLProc('vdCosh');
  @vsCosh := MKLProc('vsCosh');
  @vzCosh := MKLProc('vzCosh');
  @vcCosh := MKLProc('vcCosh');
  @vdTanh := MKLProc('vdTanh');
  @vsTanh := MKLProc('vsTanh');
  @vzTanh := MKLProc('vzTanh');
  @vcTanh := MKLProc('vcTanh');
  @vdAsinh := MKLProc('vdAsinh');
  @vsAsinh := MKLProc('vsAsinh');
  @vzAsinh := MKLProc('vzAsinh');
  @vcAsinh := MKLProc('vcAsinh');
  @vdAcosh := MKLProc('vdAcosh');
  @vsAcosh := MKLProc('vsAcosh');
  @vzAcosh := MKLProc('vzAcosh');
  @vcAcosh := MKLProc('vcAcosh');
  @vdAtanh := MKLProc('vdAtanh');
  @vsAtanh := MKLProc('vsAtanh');
  @vzAtanh := MKLProc('vzAtanh');
  @vcAtanh := MKLProc('vcAtanh');
  @vdLog10 := MKLProc('vdLog10');
  @vsLog10 := MKLProc('vsLog10');
  @vzLog10 := MKLProc('vzLog10');
  @vcLog10 := MKLProc('vcLog10');
  @vdLog2 := MKLProc('vdLog2');
  @vsLog2 := MKLProc('vsLog2');
  @vdLog1p := MKLProc('vdLog1p');
  @vsLog1p := MKLProc('vsLog1p');
  @vdExpm1 := MKLProc('vdExpm1');
  @vsExpm1 := MKLProc('vsExpm1');
  @vdExp2 := MKLProc('vdExp2');
  @vsExp2 := MKLProc('vsExp2');
  @vdExp10 := MKLProc('vdExp10');
  @vsExp10 := MKLProc('vsExp10');
  @vdCbrt := MKLProc('vdCbrt');
  @vsCbrt := MKLProc('vsCbrt');
  @vdInvSqrt := MKLProc('vdInvSqrt');
  @vsInvSqrt := MKLProc('vsInvSqrt');
  @vdInvCbrt := MKLProc('vdInvCbrt');
  @vsInvCbrt := MKLProc('vsInvCbrt');
  @vdPow2o3 := MKLProc('vdPow2o3');
  @vsPow2o3 := MKLProc('vsPow2o3');
  @vdPow3o2 := MKLProc('vdPow3o2');
  @vsPow3o2 := MKLProc('vsPow3o2');
  @vdErf := MKLProc('vdErf');
  @vsErf := MKLProc('vsErf');
  @vdErfc := MKLProc('vdErfc');
  @vsErfc := MKLProc('vsErfc');
  @vdErfInv := MKLProc('vdErfInv');
  @vsErfInv := MKLProc('vsErfInv');
  @vdErfcInv := MKLProc('vdErfcInv');
  @vsErfcInv := MKLProc('vsErfcInv');
  @vdCdfNorm := MKLProc('vdCdfNorm');
  @vsCdfNorm := MKLProc('vsCdfNorm');
  @vdCdfNormInv := MKLProc('vdCdfNormInv');
  @vsCdfNormInv := MKLProc('vsCdfNormInv');
  @vdLGamma := MKLProc('vdLGamma');
  @vsLGamma := MKLProc('vsLGamma');
  @vdTGamma := MKLProc('vdTGamma');
  @vsTGamma := MKLProc('vsTGamma');
  @vdExpInt1 := MKLProc('vdExpInt1');
  @vsExpInt1 := MKLProc('vsExpInt1');
  @vdFloor := MKLProc('vdFloor');
  @vsFloor := MKLProc('vsFloor');
  @vdCeil := MKLProc('vdCeil');
  @vsCeil := MKLProc('vsCeil');
  @vdTrunc := MKLProc('vdTrunc');
  @vsTrunc := MKLProc('vsTrunc');
  @vdRound := MKLProc('vdRound');
  @vsRound := MKLProc('vsRound');
  @vdNearbyInt := MKLProc('vdNearbyInt');
  @vsNearbyInt := MKLProc('vsNearbyInt');
  @vdRint := MKLProc('vdRint');
  @vsRint := MKLProc('vsRint');
  @vdFrac := MKLProc('vdFrac');
  @vsFrac := MKLProc('vsFrac');
  @vdCospi := MKLProc('vdCospi');
  @vsCospi := MKLProc('vsCospi');
  @vdSinpi := MKLProc('vdSinpi');
  @vsSinpi := MKLProc('vsSinpi');
  @vdTanpi := MKLProc('vdTanpi');
  @vsTanpi := MKLProc('vsTanpi');
  @vdCosd := MKLProc('vdCosd');
  @vsCosd := MKLProc('vsCosd');
  @vdSind := MKLProc('vdSind');
  @vsSind := MKLProc('vsSind');
  @vdTand := MKLProc('vdTand');
  @vsTand := MKLProc('vsTand');
  @vdAtan2 := MKLProc('vdAtan2');
  @vsAtan2 := MKLProc('vsAtan2');
  @vdHypot := MKLProc('vdHypot');
  @vsHypot := MKLProc('vsHypot');
  @vdFmod := MKLProc('vdFmod');
  @vsFmod := MKLProc('vsFmod');
  @vdRemainder := MKLProc('vdRemainder');
  @vsRemainder := MKLProc('vsRemainder');
  @vdFmax := MKLProc('vdFmax');
  @vsFmax := MKLProc('vsFmax');
  @vdFmin := MKLProc('vdFmin');
  @vsFmin := MKLProc('vsFmin');
  @vdCopySign := MKLProc('vdCopySign');
  @vsCopySign := MKLProc('vsCopySign');
  @vdFdim := MKLProc('vdFdim');
  @vsFdim := MKLProc('vsFdim');
  @vdPow := MKLProc('vdPow');
  @vsPow := MKLProc('vsPow');
  @vzPow := MKLProc('vzPow');
  @vcPow := MKLProc('vcPow');
  @vdPowx := MKLProc('vdPowx');
  @vsPowx := MKLProc('vsPowx');
  @vzPowx := MKLProc('vzPowx');
  @vcPowx := MKLProc('vcPowx');
  @vdAbs := MKLProc('vdAbs');
  @vsAbs := MKLProc('vsAbs');
  @vzAbs := MKLProc('vzAbs');
  @vzArg := MKLProc('vzArg');
  @vzConj := MKLProc('vzConj');
  @vzMulByConj := MKLProc('vzMulByConj');
  @vzCIS := MKLProc('vzCIS');
  @vcAbs := MKLProc('vcAbs');
  @vcArg := MKLProc('vcArg');
  @vcConj := MKLProc('vcConj');
  @vcMulByConj := MKLProc('vcMulByConj');
  @vcCIS := MKLProc('vcCIS');
  @vdSinCos := MKLProc('vdSinCos');
  @vdModf := MKLProc('vdModf');
  @vdLinearFrac := MKLProc('vdLinearFrac');
  @vsSinCos := MKLProc('vsSinCos');
  @vsModf := MKLProc('vsModf');
  @vsLinearFrac := MKLProc('vsLinearFrac');
end;
  {$ELSE}
procedure vdAsin(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAsin(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAsin(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcAsin(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdAcos(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAcos(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAcos(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcAcos(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdAtan(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAtan(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAtan(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcAtan(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdCosh(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCosh(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzCosh(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcCosh(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdTanh(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsTanh(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzTanh(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcTanh(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdAsinh(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAsinh(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAsinh(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcAsinh(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdAcosh(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAcosh(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAcosh(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcAcosh(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdAtanh(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAtanh(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAtanh(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcAtanh(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdLog10(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsLog10(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzLog10(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vcLog10(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vdLog2(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsLog2(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdLog1p(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsLog1p(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdExpm1(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsExpm1(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdExp2(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsExp2(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdExp10(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsExp10(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdCbrt(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCbrt(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdInvSqrt(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsInvSqrt(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdInvCbrt(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsInvCbrt(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdPow2o3(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsPow2o3(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdPow3o2(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsPow3o2(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdErf(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsErf(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdErfc(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsErfc(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdErfInv(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsErfInv(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdErfcInv(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsErfcInv(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdCdfNorm(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCdfNorm(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdCdfNormInv(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCdfNormInv(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdLGamma(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsLGamma(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdTGamma(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsTGamma(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdExpInt1(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsExpInt1(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdFloor(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsFloor(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdCeil(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCeil(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdTrunc(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsTrunc(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdRound(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsRound(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdNearbyInt(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsNearbyInt(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdRint(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsRint(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdFrac(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsFrac(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdCospi(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCospi(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdSinpi(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsSinpi(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdTanpi(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsTanpi(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdCosd(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsCosd(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdSind(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsSind(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdTand(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsTand(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vdAtan2(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsAtan2(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdHypot(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsHypot(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdFmod(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsFmod(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdRemainder(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsRemainder(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdFmax(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsFmax(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdFmin(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsFmin(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdCopySign(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsCopySign(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdFdim(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsFdim(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vdPow(n: Integer; a: PDouble; b: PDouble; r: PDouble); cdecl; external;
procedure vsPow(n: Integer; a: PSingle; b: PSingle; r: PSingle); cdecl; external;
procedure vzPow(n: Integer; a: PComplex16; b: PComplex16; r: PComplex16); cdecl; external;
procedure vcPow(n: Integer; a: PComplex8; b: PComplex8; r: PComplex8); cdecl; external;
procedure vdPowx(n: Integer; a: PDouble; b: Double; r: PDouble); cdecl; external;
procedure vsPowx(n: Integer; a: PSingle; b: Single; r: PSingle); cdecl; external;
procedure vzPowx(n: Integer; a: PComplex16; b: TComplex16; r: PComplex16); cdecl; external;
procedure vcPowx(n: Integer; a: PComplex8; b: TComplex8; r: PComplex8); cdecl; external;
procedure vdAbs(n: Integer; a: PDouble; r: PDouble); cdecl; external;
procedure vsAbs(n: Integer; a: PSingle; r: PSingle); cdecl; external;
procedure vzAbs(n: Integer; a: PComplex16; r: PDouble); cdecl; external;
procedure vzArg(n: Integer; a: PComplex16; r: PDouble); cdecl; external;
procedure vzConj(n: Integer; a: PComplex16; r: PComplex16); cdecl; external;
procedure vzMulByConj(n: Integer; a: PComplex16; b: PComplex16; r: PComplex16); cdecl; external;
procedure vzCIS(n: Integer; a: PDouble; r: PComplex16); cdecl; external;
procedure vcAbs(n: Integer; a: PComplex8; r: PSingle); cdecl; external;
procedure vcArg(n: Integer; a: PComplex8; r: PSingle); cdecl; external;
procedure vcConj(n: Integer; a: PComplex8; r: PComplex8); cdecl; external;
procedure vcMulByConj(n: Integer; a: PComplex8; b: PComplex8; r: PComplex8); cdecl; external;
procedure vcCIS(n: Integer; a: PSingle; r: PComplex8); cdecl; external;
procedure vdSinCos(n: Integer; a: PDouble; r1: PDouble; r2: PDouble); cdecl; external;
procedure vdModf(n: Integer; a: PDouble; r1: PDouble; r2: PDouble); cdecl; external;
procedure vdLinearFrac(n: Integer; a: PDouble; b: PDouble; scalea, shifta, scaleb, shiftb: Double; r: PDouble); cdecl; external;
procedure vsSinCos(n: Integer; a: PSingle; r1: PSingle; r2: PSingle); cdecl; external;
procedure vsModf(n: Integer; a: PSingle; r1: PSingle; r2: PSingle); cdecl; external;
procedure vsLinearFrac(n: Integer; a: PSingle; b: PSingle; scalea, shifta, scaleb, shiftb: Single; r: PSingle); cdecl; external;
  {$ENDIF}
{$ELSE}
{ Plain-Pascal bodies, for a build without MKL's VML. The scalar functions
  work in Double; Map*/Map2* apply one to every element, the single and
  complex-single forms converting on the way in and out. }
type
  TFnD  = function(x: Double): Double;
  TFn2D = function(x, y: Double): Double;
  TFnZ  = function(const z: TComplex16): TComplex16;
  TFn2Z = function(const a, b: TComplex16): TComplex16;

const
  cLn2           = 0.693147180559945309417232121458;
  cLn10          = 2.30258509299404568401799145468;
  cSqrtPi        = 1.77245385090551602729816748334;
  cTwoOverSqrtPi = 1.12837916709551257389615890312;
  cSqrt2         = 1.41421356237309504880168872421;
  cEuler         = 0.577215664901532860606512090082;
  cHalfLn2Pi     = 0.918938533204672741780329736406;

function CtoZ(const a: TComplex8): TComplex16; inline;
begin
  Result.re := a.re; Result.im := a.im;
end;

function ZtoC(const a: TComplex16): TComplex8; inline;
begin
  Result.re := a.re; Result.im := a.im;
end;

procedure MapD(a, r: PDouble; n: Integer; f: TFnD);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := f(a[i]);
end;

procedure MapS(a, r: PSingle; n: Integer; f: TFnD);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := f(a[i]);
end;

procedure Map2D(a, b, r: PDouble; n: Integer; f: TFn2D);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := f(a[i], b[i]);
end;

procedure Map2S(a, b, r: PSingle; n: Integer; f: TFn2D);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := f(a[i], b[i]);
end;

procedure MapZ(a, r: PComplex16; n: Integer; f: TFnZ);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := f(a[i]);
end;

procedure MapC(a, r: PComplex8; n: Integer; f: TFnZ);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := ZtoC(f(CtoZ(a[i])));
end;

procedure Map2Z(a, b, r: PComplex16; n: Integer; f: TFn2Z);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := f(a[i], b[i]);
end;

procedure Map2C(a, b, r: PComplex8; n: Integer; f: TFn2Z);
var i: Integer;
begin
  for i := 0 to n-1 do r[i] := ZtoC(f(CtoZ(a[i]), CtoZ(b[i])));
end;

{ --- real scalar functions --- }

function ppArcSin(x: Double): Double;  begin Result := Math.ArcSin(x); end;
function ppArcCos(x: Double): Double;  begin Result := Math.ArcCos(x); end;
function ppArcTan(x: Double): Double;  begin Result := System.ArcTan(x); end;
function ppCosh(x: Double): Double;    begin Result := Math.Cosh(x); end;
function ppTanh(x: Double): Double;    begin Result := Math.Tanh(x); end;
function ppArcSinh(x: Double): Double; begin Result := Math.ArcSinh(x); end;
function ppArcCosh(x: Double): Double; begin Result := Math.ArcCosh(x); end;
function ppArcTanh(x: Double): Double; begin Result := Math.ArcTanh(x); end;
function ppLog10(x: Double): Double;   begin Result := System.Ln(x)/cLn10; end;
function ppLog2(x: Double): Double;    begin Result := System.Ln(x)/cLn2; end;
function ppExp2(x: Double): Double;    begin Result := System.Exp(x*cLn2); end;
function ppExp10(x: Double): Double;   begin Result := System.Exp(x*cLn10); end;
function ppInvSqrt(x: Double): Double; begin Result := 1/System.Sqrt(x); end;
function ppPow3o2(x: Double): Double;  begin Result := x*System.Sqrt(x); end;

{ ln(1+x) and exp(x)-1 without the cancellation the direct forms suffer
  for small x (Kahan's corrections). }
function ppLog1p(x: Double): Double;
var u: Double;
begin
  u := 1 + x;
  if u = 1 then Result := x
  else Result := System.Ln(u)*x/(u - 1);
end;

function ppExpm1(x: Double): Double;
var u: Double;
begin
  u := System.Exp(x);
  if u = 1 then Result := x
  else if u - 1 = -1 then Result := -1
  else Result := (u - 1)*x/System.Ln(u);
end;

function ppCbrt(x: Double): Double;
var a, r: Double;
begin
  if x = 0 then Exit(0);
  a := System.Abs(x);
  r := System.Exp(System.Ln(a)/3);
  r := r - (r*r*r - a)/(3*r*r);   //one Newton step takes exp/ln's result to full precision
  if x < 0 then Result := -r else Result := r;
end;

function ppInvCbrt(x: Double): Double; begin Result := 1/ppCbrt(x); end;

function ppPow2o3(x: Double): Double;
var r: Double;
begin
  r := ppCbrt(x);
  Result := r*r;
end;

function ppFloor(x: Double): Double;
begin
  Result := System.Int(x);
  if Result > x then Result := Result - 1;
end;

function ppCeil(x: Double): Double;
begin
  Result := System.Int(x);
  if Result < x then Result := Result + 1;
end;

function ppTrunc(x: Double): Double; begin Result := System.Int(x); end;
function ppFrac(x: Double): Double;  begin Result := x - System.Int(x); end;

{ nearest integer, halves away from zero }
function ppRound(x: Double): Double;
var d: Double;
begin
  Result := System.Int(x);
  d := x - Result;
  if d >= 0.5 then Result := Result + 1
  else if d <= -0.5 then Result := Result - 1;
end;

{ nearest integer, halves to even }
function ppRint(x: Double): Double;
var d: Double;
begin
  Result := System.Int(x);
  d := x - Result;
  if (d > 0.5) or ((d = 0.5) and (System.Frac(Result/2) <> 0)) then Result := Result + 1
  else if (d < -0.5) or ((d = -0.5) and (System.Frac(Result/2) <> 0)) then Result := Result - 1;
end;

function ppNearbyInt(x: Double): Double; begin Result := ppRint(x); end;

function ppFMod(x, y: Double): Double;
begin
  Result := x - y*System.Int(x/y);
end;

function ppRemainder(x, y: Double): Double;
begin
  Result := x - y*ppRint(x/y);
end;

function ppCosPi(x: Double): Double; begin Result := System.Cos(Pi*ppFMod(x, 2)); end;
function ppSinPi(x: Double): Double; begin Result := System.Sin(Pi*ppFMod(x, 2)); end;
function ppTanPi(x: Double): Double; begin Result := Math.Tan(Pi*ppFMod(x, 1)); end;
function ppCosD(x: Double): Double;  begin Result := System.Cos(Pi*ppFMod(x, 360)/180); end;
function ppSinD(x: Double): Double;  begin Result := System.Sin(Pi*ppFMod(x, 360)/180); end;
function ppTanD(x: Double): Double;  begin Result := Math.Tan(Pi*ppFMod(x, 180)/180); end;

function ppArcTan2(x, y: Double): Double; begin Result := Math.ArcTan2(x, y); end;
function ppHypot(x, y: Double): Double;   begin Result := Math.Hypot(x, y); end;
function ppFMax(x, y: Double): Double;    begin if x > y then Result := x else Result := y; end;
function ppFMin(x, y: Double): Double;    begin if x < y then Result := x else Result := y; end;
function ppFDim(x, y: Double): Double;    begin if x > y then Result := x - y else Result := 0; end;

function ppCopySign(x, y: Double): Double;
begin
  if y < 0 then Result := -System.Abs(x) else Result := System.Abs(x);
end;

function ppPower(x, y: Double): Double;
begin
  if x = 0 then begin
    if y > 0 then Result := 0
    else if y = 0 then Result := 1
    else Result := Math.Infinity;
  end
  else if (x < 0) and (System.Frac(y) <> 0) then Result := Math.NaN
  else Result := Math.Power(x, y);
end;

{ erf for |x| < 2:  2/sqrt(pi) * exp(-x^2) * sum 2^n x^(2n+1)/(1*3*...*(2n+1)).
  Every term has the sign of x, so nothing cancels. }
function ppErfSeries(x: Double): Double;
var
  sum, term: Double;
  n: Integer;
begin
  term := x; sum := x; n := 0;
  repeat
    Inc(n);
    term := term*2*x*x/(2*n + 1);
    sum := sum + term;
  until System.Abs(term) <= 1e-17*System.Abs(sum);
  Result := cTwoOverSqrtPi*System.Exp(-x*x)*sum;
end;

{ erfc for x >= 2:  exp(-x^2)/sqrt(pi) / (x + (1/2)/(x + (2/2)/(x + (3/2)/(x + ...)))),
  evaluated from a fixed depth back to the front. }
function ppErfcCF(x: Double): Double;
var
  k: Integer;
  f: Double;
begin
  f := x;
  for k := 120 downto 1 do f := x + (k/2)/f;
  Result := System.Exp(-x*x)/(cSqrtPi*f);
end;

function ppErf(x: Double): Double;
begin
  if System.Abs(x) < 2 then Result := ppErfSeries(x)
  else if x > 0 then Result := 1 - ppErfcCF(x)
  else Result := ppErfcCF(-x) - 1;
end;

function ppErfc(x: Double): Double;
begin
  if x >= 2 then Result := ppErfcCF(x)
  else if x <= -2 then Result := 2 - ppErfcCF(-x)
  else Result := 1 - ppErfSeries(x);
end;

{ Inverse of erfc on (0,2): a rational starting estimate, then three
  Halley steps on erfc(x) - p (Numerical Recipes' scheme). }
function ppErfcInv(q: Double): Double;
var
  p, t, x, err: Double;
  j: Integer;
begin
  if q >= 2 then Exit(Math.NegInfinity);
  if q <= 0 then Exit(Math.Infinity);
  if q < 1 then p := q else p := 2 - q;
  t := System.Sqrt(-2*System.Ln(p/2));
  x := -0.70711*((2.30753 + t*0.27061)/(1 + t*(0.99229 + t*0.04481)) - t);
  for j := 1 to 3 do begin
    err := ppErfc(x) - p;
    x := x + err/(cTwoOverSqrtPi*System.Exp(-x*x) - x*err);
  end;
  if q < 1 then Result := x else Result := -x;
end;

{ Inverse of erf. Near zero erfc's inverse would lose the small argument
  in 1-y, so there Halley's method runs on erf itself. }
function ppErfInv(y: Double): Double;
var
  x, err: Double;
  j: Integer;
begin
  if System.Abs(y) < 0.7 then begin
    x := y*cSqrtPi/2;
    for j := 1 to 6 do begin
      err := ppErf(x) - y;
      x := x - err/(cTwoOverSqrtPi*System.Exp(-x*x) + x*err);
    end;
    Result := x;
  end
  else if y > 0 then Result := ppErfcInv(1 - y)
  else Result := -ppErfcInv(1 + y);
end;

function ppCdfNorm(x: Double): Double;    begin Result := 0.5*ppErfc(-x/cSqrt2); end;
function ppCdfNormInv(p: Double): Double; begin Result := -cSqrt2*ppErfcInv(2*p); end;

{ Lanczos approximation, g = 7, 9 coefficients: ln(gamma(x)) for x >= 0.5. }
function ppLanczosLn(x: Double): Double;
const
  LG: array[0..8] of Double = (
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7);
var
  a, t: Double;
  i: Integer;
begin
  x := x - 1;
  a := LG[0];
  t := x + 7.5;
  for i := 1 to 8 do a := a + LG[i]/(x + i);
  Result := cHalfLn2Pi + (x + 0.5)*System.Ln(t) - t + System.Ln(a);
end;

function ppLGamma(x: Double): Double;
begin
  if x < 0.5 then
    Result := System.Ln(Pi/System.Abs(System.Sin(Pi*x))) - ppLanczosLn(1 - x)   //reflection
  else
    Result := ppLanczosLn(x);
end;

function ppTGamma(x: Double): Double;
var
  i: Integer;
begin
  if x < 0.5 then
    Result := Pi/(System.Sin(Pi*x)*ppTGamma(1 - x))                             //reflection
  else if (x <= 171) and (System.Frac(x) = 0) then begin
    Result := 1;                                                                 //exact factorial
    for i := 2 to System.Trunc(x) - 1 do Result := Result*i;
  end
  else
    Result := System.Exp(ppLanczosLn(x));
end;

{ E1(x), x > 0: the power series -gamma - ln(x) - sum (-x)^k/(k*k!) up to
  x = 1, and the continued fraction (modified Lentz) above. }
function ppExpInt1(x: Double): Double;
var
  sum, term, d, b, c, h, del, an: Double;
  k: Integer;
begin
  if x < 0 then Exit(Math.NaN);
  if x = 0 then Exit(Math.Infinity);
  if x <= 1 then begin
    sum := -cEuler - System.Ln(x);
    term := 1; k := 0;
    repeat
      Inc(k);
      term := -term*x/k;
      d := term/k;
      sum := sum - d;
    until System.Abs(d) <= 1e-17*System.Abs(sum);
    Result := sum;
  end
  else begin
    b := x + 1;
    c := 1e300;
    d := 1/b;
    h := d;
    for k := 1 to 300 do begin
      an := -1.0*k*k;
      b := b + 2;
      d := 1/(an*d + b);
      c := b + an/c;
      del := c*d;
      h := h*del;
      if System.Abs(del - 1) < 1e-16 then Break;
    end;
    Result := h*System.Exp(-x);
  end;
end;

{ --- complex scalar functions (principal values) --- }

function zC(re, im: Double): TComplex16; inline;
begin
  Result.re := re; Result.im := im;
end;

function zAdd(const a, b: TComplex16): TComplex16; inline;
begin
  Result.re := a.re + b.re; Result.im := a.im + b.im;
end;

function zSub(const a, b: TComplex16): TComplex16; inline;
begin
  Result.re := a.re - b.re; Result.im := a.im - b.im;
end;

function zMul(const a, b: TComplex16): TComplex16; inline;
begin
  Result.re := a.re*b.re - a.im*b.im;
  Result.im := a.re*b.im + a.im*b.re;
end;

function zSqrt(const a: TComplex16): TComplex16;
var m, t: Double;
begin
  if (a.re = 0) and (a.im = 0) then Exit(zC(0, 0));
  m := Math.Hypot(a.re, a.im);
  if a.re >= 0 then begin
    t := System.Sqrt((m + a.re)/2);
    Result := zC(t, a.im/(2*t));
  end
  else begin
    t := System.Sqrt((m - a.re)/2);
    if a.im >= 0 then Result := zC(a.im/(2*t), t)
    else Result := zC(-a.im/(2*t), -t);
  end;
end;

function zLn(const a: TComplex16): TComplex16;
begin
  Result := zC(System.Ln(Math.Hypot(a.re, a.im)), Math.ArcTan2(a.im, a.re));
end;

function zExp(const a: TComplex16): TComplex16;
var e: Double;
begin
  e := System.Exp(a.re);
  Result := zC(e*System.Cos(a.im), e*System.Sin(a.im));
end;

{ asin z = -i ln(iz + sqrt(1 - z^2)) }
function pzArcSin(const z: TComplex16): TComplex16;
var w: TComplex16;
begin
  w := zLn(zAdd(zC(-z.im, z.re), zSqrt(zSub(zC(1, 0), zMul(z, z)))));
  Result := zC(w.im, -w.re);
end;

function pzArcCos(const z: TComplex16): TComplex16;
var w: TComplex16;
begin
  w := pzArcSin(z);
  Result := zC(Pi/2 - w.re, -w.im);
end;

{ atan z = (i/2) (ln(1 - iz) - ln(1 + iz)) }
function pzArcTan(const z: TComplex16): TComplex16;
var d: TComplex16;
begin
  d := zSub(zLn(zC(1 + z.im, -z.re)), zLn(zC(1 - z.im, z.re)));
  Result := zC(-d.im/2, d.re/2);
end;

function pzCosh(const z: TComplex16): TComplex16;
begin
  Result := zC(Math.Cosh(z.re)*System.Cos(z.im), Math.Sinh(z.re)*System.Sin(z.im));
end;

function pzTanh(const z: TComplex16): TComplex16;
var den: Double;
begin
  den := Math.Cosh(2*z.re) + System.Cos(2*z.im);
  Result := zC(Math.Sinh(2*z.re)/den, System.Sin(2*z.im)/den);
end;

{ asinh z = ln(z + sqrt(z^2 + 1)) }
function pzArcSinh(const z: TComplex16): TComplex16;
begin
  Result := zLn(zAdd(z, zSqrt(zAdd(zMul(z, z), zC(1, 0)))));
end;

{ acosh z = ln(z + sqrt(z+1) sqrt(z-1)) }
function pzArcCosh(const z: TComplex16): TComplex16;
begin
  Result := zLn(zAdd(z, zMul(zSqrt(zAdd(z, zC(1, 0))), zSqrt(zSub(z, zC(1, 0))))));
end;

{ atanh z = (ln(1+z) - ln(1-z))/2 }
function pzArcTanh(const z: TComplex16): TComplex16;
var d: TComplex16;
begin
  d := zSub(zLn(zC(1 + z.re, z.im)), zLn(zC(1 - z.re, -z.im)));
  Result := zC(d.re/2, d.im/2);
end;

function pzLog10(const z: TComplex16): TComplex16;
var w: TComplex16;
begin
  w := zLn(z);
  Result := zC(w.re/cLn10, w.im/cLn10);
end;

{ a^b = exp(b ln a); 0^b is 0, except 0^0 = 1 }
function pzPower(const a, b: TComplex16): TComplex16;
begin
  if (a.re = 0) and (a.im = 0) then begin
    if (b.re = 0) and (b.im = 0) then Result := zC(1, 0) else Result := zC(0, 0);
  end
  else Result := zExp(zMul(b, zLn(a)));
end;
{$ENDIF}

function ArcSin(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAsin(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcSin);
  {$ENDIF}
end;

function ArcSin(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAsin(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcSin);
  {$ENDIF}
end;

function ArcSin(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAsin(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcSin);
  {$ENDIF}
end;

function ArcSin(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAsin(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcSin);
  {$ENDIF}
end;

function ArcCos(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAcos(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcCos);
  {$ENDIF}
end;

function ArcCos(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAcos(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcCos);
  {$ENDIF}
end;

function ArcCos(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAcos(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcCos);
  {$ENDIF}
end;

function ArcCos(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAcos(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcCos);
  {$ENDIF}
end;

function ArcTan(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAtan(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcTan);
  {$ENDIF}
end;

function ArcTan(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAtan(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcTan);
  {$ENDIF}
end;

function ArcTan(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAtan(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcTan);
  {$ENDIF}
end;

function ArcTan(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAtan(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcTan);
  {$ENDIF}
end;

function Cosh(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCosh);
  {$ENDIF}
end;

function Cosh(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCosh);
  {$ENDIF}
end;

function Cosh(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzCosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzCosh);
  {$ENDIF}
end;

function Cosh(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcCosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzCosh);
  {$ENDIF}
end;

function Tanh(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdTanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTanh);
  {$ENDIF}
end;

function Tanh(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsTanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTanh);
  {$ENDIF}
end;

function Tanh(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzTanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzTanh);
  {$ENDIF}
end;

function Tanh(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcTanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzTanh);
  {$ENDIF}
end;

function ArcSinh(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAsinh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcSinh);
  {$ENDIF}
end;

function ArcSinh(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAsinh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcSinh);
  {$ENDIF}
end;

function ArcSinh(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAsinh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcSinh);
  {$ENDIF}
end;

function ArcSinh(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAsinh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcSinh);
  {$ENDIF}
end;

function ArcCosh(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAcosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcCosh);
  {$ENDIF}
end;

function ArcCosh(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAcosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcCosh);
  {$ENDIF}
end;

function ArcCosh(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAcosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcCosh);
  {$ENDIF}
end;

function ArcCosh(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAcosh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcCosh);
  {$ENDIF}
end;

function ArcTanh(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAtanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcTanh);
  {$ENDIF}
end;

function ArcTanh(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAtanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcTanh);
  {$ENDIF}
end;

function ArcTanh(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAtanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcTanh);
  {$ENDIF}
end;

function ArcTanh(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAtanh(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzArcTanh);
  {$ENDIF}
end;

function Log10(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdLog10(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLog10);
  {$ENDIF}
end;

function Log10(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsLog10(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLog10);
  {$ENDIF}
end;

function Log10(const A: TVMobjZ): TVMobjZ;
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzLog10(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapZ(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzLog10);
  {$ENDIF}
end;

function Log10(const A: TVMobjC): TVMobjC;
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcLog10(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapC(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzLog10);
  {$ENDIF}
end;

function Log2(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdLog2(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLog2);
  {$ENDIF}
end;

function Log2(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsLog2(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLog2);
  {$ENDIF}
end;

function Log1p(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdLog1p(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLog1p);
  {$ENDIF}
end;

function Log1p(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsLog1p(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLog1p);
  {$ENDIF}
end;

function Expm1(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdExpm1(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExpm1);
  {$ENDIF}
end;

function Expm1(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsExpm1(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExpm1);
  {$ENDIF}
end;

function Exp2(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdExp2(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExp2);
  {$ENDIF}
end;

function Exp2(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsExp2(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExp2);
  {$ENDIF}
end;

function Exp10(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdExp10(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExp10);
  {$ENDIF}
end;

function Exp10(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsExp10(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExp10);
  {$ENDIF}
end;

function Cbrt(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCbrt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCbrt);
  {$ENDIF}
end;

function Cbrt(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCbrt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCbrt);
  {$ENDIF}
end;

function InvSqrt(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdInvSqrt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppInvSqrt);
  {$ENDIF}
end;

function InvSqrt(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsInvSqrt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppInvSqrt);
  {$ENDIF}
end;

function InvCbrt(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdInvCbrt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppInvCbrt);
  {$ENDIF}
end;

function InvCbrt(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsInvCbrt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppInvCbrt);
  {$ENDIF}
end;

function Pow2o3(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdPow2o3(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppPow2o3);
  {$ENDIF}
end;

function Pow2o3(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsPow2o3(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppPow2o3);
  {$ENDIF}
end;

function Pow3o2(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdPow3o2(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppPow3o2);
  {$ENDIF}
end;

function Pow3o2(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsPow3o2(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppPow3o2);
  {$ENDIF}
end;

function Erf(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdErf(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErf);
  {$ENDIF}
end;

function Erf(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsErf(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErf);
  {$ENDIF}
end;

function Erfc(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdErfc(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErfc);
  {$ENDIF}
end;

function Erfc(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsErfc(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErfc);
  {$ENDIF}
end;

function ErfInv(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdErfInv(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErfInv);
  {$ENDIF}
end;

function ErfInv(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsErfInv(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErfInv);
  {$ENDIF}
end;

function ErfcInv(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdErfcInv(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErfcInv);
  {$ENDIF}
end;

function ErfcInv(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsErfcInv(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppErfcInv);
  {$ENDIF}
end;

function CdfNorm(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCdfNorm(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCdfNorm);
  {$ENDIF}
end;

function CdfNorm(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCdfNorm(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCdfNorm);
  {$ENDIF}
end;

function CdfNormInv(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCdfNormInv(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCdfNormInv);
  {$ENDIF}
end;

function CdfNormInv(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCdfNormInv(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCdfNormInv);
  {$ENDIF}
end;

function LGamma(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdLGamma(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLGamma);
  {$ENDIF}
end;

function LGamma(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsLGamma(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppLGamma);
  {$ENDIF}
end;

function TGamma(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdTGamma(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTGamma);
  {$ENDIF}
end;

function TGamma(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsTGamma(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTGamma);
  {$ENDIF}
end;

function ExpInt1(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdExpInt1(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExpInt1);
  {$ENDIF}
end;

function ExpInt1(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsExpInt1(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppExpInt1);
  {$ENDIF}
end;

function Floor(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdFloor(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFloor);
  {$ENDIF}
end;

function Floor(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsFloor(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFloor);
  {$ENDIF}
end;

function Ceil(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCeil(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCeil);
  {$ENDIF}
end;

function Ceil(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCeil(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCeil);
  {$ENDIF}
end;

function Trunc(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdTrunc(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTrunc);
  {$ENDIF}
end;

function Trunc(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsTrunc(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTrunc);
  {$ENDIF}
end;

function Round(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdRound(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppRound);
  {$ENDIF}
end;

function Round(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsRound(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppRound);
  {$ENDIF}
end;

function NearbyInt(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdNearbyInt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppNearbyInt);
  {$ENDIF}
end;

function NearbyInt(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsNearbyInt(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppNearbyInt);
  {$ENDIF}
end;

function Rint(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdRint(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppRint);
  {$ENDIF}
end;

function Rint(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsRint(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppRint);
  {$ENDIF}
end;

function Frac(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdFrac(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFrac);
  {$ENDIF}
end;

function Frac(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsFrac(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFrac);
  {$ENDIF}
end;

function CosPi(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCospi(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCosPi);
  {$ENDIF}
end;

function CosPi(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCospi(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCosPi);
  {$ENDIF}
end;

function SinPi(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdSinpi(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppSinPi);
  {$ENDIF}
end;

function SinPi(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsSinpi(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppSinPi);
  {$ENDIF}
end;

function TanPi(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdTanpi(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTanPi);
  {$ENDIF}
end;

function TanPi(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsTanpi(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTanPi);
  {$ENDIF}
end;

function CosD(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCosd(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCosD);
  {$ENDIF}
end;

function CosD(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCosd(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCosD);
  {$ENDIF}
end;

function SinD(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdSind(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppSinD);
  {$ENDIF}
end;

function SinD(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsSind(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppSinD);
  {$ENDIF}
end;

function TanD(const A: TVMobj): TVMobj;
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdTand(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapD(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTanD);
  {$ENDIF}
end;

function TanD(const A: TVMobjS): TVMobjS;
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsTand(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  MapS(A.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppTanD);
  {$ENDIF}
end;

function ArcTan2(const A, B: TVMobj): TVMobj;
const
  s = 'Routine ArcTan2 : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAtan2(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcTan2);
  {$ENDIF}
end;

function ArcTan2(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine ArcTan2 : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAtan2(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppArcTan2);
  {$ENDIF}
end;

function Hypot(const A, B: TVMobj): TVMobj;
const
  s = 'Routine Hypot : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdHypot(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppHypot);
  {$ENDIF}
end;

function Hypot(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine Hypot : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsHypot(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppHypot);
  {$ENDIF}
end;

function FMod(const A, B: TVMobj): TVMobj;
const
  s = 'Routine FMod : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdFmod(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFMod);
  {$ENDIF}
end;

function FMod(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine FMod : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsFmod(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFMod);
  {$ENDIF}
end;

function Remainder(const A, B: TVMobj): TVMobj;
const
  s = 'Routine Remainder : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdRemainder(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppRemainder);
  {$ENDIF}
end;

function Remainder(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine Remainder : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsRemainder(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppRemainder);
  {$ENDIF}
end;

function FMax(const A, B: TVMobj): TVMobj;
const
  s = 'Routine FMax : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdFmax(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFMax);
  {$ENDIF}
end;

function FMax(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine FMax : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsFmax(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFMax);
  {$ENDIF}
end;

function FMin(const A, B: TVMobj): TVMobj;
const
  s = 'Routine FMin : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdFmin(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFMin);
  {$ENDIF}
end;

function FMin(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine FMin : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsFmin(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFMin);
  {$ENDIF}
end;

function CopySign(const A, B: TVMobj): TVMobj;
const
  s = 'Routine CopySign : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdCopySign(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCopySign);
  {$ENDIF}
end;

function CopySign(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine CopySign : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsCopySign(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppCopySign);
  {$ENDIF}
end;

function FDim(const A, B: TVMobj): TVMobj;
const
  s = 'Routine FDim : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdFdim(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFDim);
  {$ENDIF}
end;

function FDim(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine FDim : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsFdim(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppFDim);
  {$ENDIF}
end;

function Power(const A, B: TVMobj): TVMobj;
const
  s = 'Routine Power : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdPow(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2D(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppPower);
  {$ENDIF}
end;

function Power(const A, B: TVMobjS): TVMobjS;
const
  s = 'Routine Power : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsPow(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2S(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, ppPower);
  {$ENDIF}
end;

function Power(const A, B: TVMobjZ): TVMobjZ;
const
  s = 'Routine Power : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzPow(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2Z(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzPower);
  {$ENDIF}
end;

function Power(const A, B: TVMobjC): TVMobjC;
const
  s = 'Routine Power : ';
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcPow(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  Map2C(A.DataPtr, B.DataPtr, Result.DataPtr, A.Rows*A.Cols, pzPower);
  {$ENDIF}
end;

function Power(const A: TVMobj; K: Double): TVMobj;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdPowx(A.Rows*A.Cols, A.DataPtr, K, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := ppPower(A.DataPtr[i], K);
  {$ENDIF}
end;

function Power(const A: TVMobjS; K: Single): TVMobjS;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsPowx(A.Rows*A.Cols, A.DataPtr, K, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := ppPower(A.DataPtr[i], K);
  {$ENDIF}
end;

function Power(const A: TVMobjZ; const K: TComplex16): TVMobjZ;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzPowx(A.Rows*A.Cols, A.DataPtr, K, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := pzPower(A.DataPtr[i], K);
  {$ENDIF}
end;

function Power(const A: TVMobjC; const K: TComplex8): TVMobjC;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcPowx(A.Rows*A.Cols, A.DataPtr, K, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := ZtoC(pzPower(CtoZ(A.DataPtr[i]), CtoZ(K)));
  {$ENDIF}
end;

function Abs(const A: TVMobj): TVMobj;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdAbs(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := System.Abs(A.DataPtr[i]);
  {$ENDIF}
end;

function Abs(const A: TVMobjS): TVMobjS;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsAbs(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := System.Abs(A.DataPtr[i]);
  {$ENDIF}
end;

function Abs(const A: TVMobjZ): TVMobj;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzAbs(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := Math.Hypot(A.DataPtr[i].re, A.DataPtr[i].im);
  {$ENDIF}
end;

function Abs(const A: TVMobjC): TVMobjS;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcAbs(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := Math.Hypot(A.DataPtr[i].re, A.DataPtr[i].im);
  {$ENDIF}
end;

function Arg(const A: TVMobjZ): TVMobj;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzArg(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := Math.ArcTan2(A.DataPtr[i].im, A.DataPtr[i].re);
  {$ENDIF}
end;

function Arg(const A: TVMobjC): TVMobjS;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcArg(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do Result.DataPtr[i] := Math.ArcTan2(A.DataPtr[i].im, A.DataPtr[i].re);
  {$ENDIF}
end;

function Conj(const A: TVMobjZ): TVMobjZ;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzConj(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    Result.DataPtr[i].re := A.DataPtr[i].re;
    Result.DataPtr[i].im := -A.DataPtr[i].im;
  end;
  {$ENDIF}
end;

function Conj(const A: TVMobjC): TVMobjC;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcConj(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    Result.DataPtr[i].re := A.DataPtr[i].re;
    Result.DataPtr[i].im := -A.DataPtr[i].im;
  end;
  {$ENDIF}
end;

function MulByConj(const A, B: TVMobjZ): TVMobjZ;
const
  s = 'Routine MulByConj : ';
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzMulByConj(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    Result.DataPtr[i].re := A.DataPtr[i].re*B.DataPtr[i].re + A.DataPtr[i].im*B.DataPtr[i].im;
    Result.DataPtr[i].im := A.DataPtr[i].im*B.DataPtr[i].re - A.DataPtr[i].re*B.DataPtr[i].im;
  end;
  {$ENDIF}
end;

function MulByConj(const A, B: TVMobjC): TVMobjC;
const
  s = 'Routine MulByConj : ';
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcMulByConj(A.Rows*A.Cols, A.DataPtr, B.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    Result.DataPtr[i].re := A.DataPtr[i].re*B.DataPtr[i].re + A.DataPtr[i].im*B.DataPtr[i].im;
    Result.DataPtr[i].im := A.DataPtr[i].im*B.DataPtr[i].re - A.DataPtr[i].re*B.DataPtr[i].im;
  end;
  {$ENDIF}
end;

function CIS(const A: TVMobj): TVMobjZ;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjZ.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vzCIS(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    Result.DataPtr[i].re := System.Cos(A.DataPtr[i]);
    Result.DataPtr[i].im := System.Sin(A.DataPtr[i]);
  end;
  {$ENDIF}
end;

function CIS(const A: TVMobjS): TVMobjC;
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  Result := TVMobjC.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vcCIS(A.Rows*A.Cols, A.DataPtr, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    Result.DataPtr[i].re := System.Cos(A.DataPtr[i]);
    Result.DataPtr[i].im := System.Sin(A.DataPtr[i]);
  end;
  {$ENDIF}
end;

procedure SinCos(const A: TVMobj; out S, C: TVMobj);
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  S := TVMobj.Create(A.Rows, A.Cols);
  C := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdSinCos(A.Rows*A.Cols, A.DataPtr, S.DataPtr, C.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    S.DataPtr[i] := System.Sin(A.DataPtr[i]);
    C.DataPtr[i] := System.Cos(A.DataPtr[i]);
  end;
  {$ENDIF}
end;

procedure SinCos(const A: TVMobjS; out S, C: TVMobjS);
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  S := TVMobjS.Create(A.Rows, A.Cols);
  C := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsSinCos(A.Rows*A.Cols, A.DataPtr, S.DataPtr, C.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    S.DataPtr[i] := System.Sin(A.DataPtr[i]);
    C.DataPtr[i] := System.Cos(A.DataPtr[i]);
  end;
  {$ENDIF}
end;

procedure Modf(const A: TVMobj; out IntPart, FracPart: TVMobj);
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  IntPart := TVMobj.Create(A.Rows, A.Cols);
  FracPart := TVMobj.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vdModf(A.Rows*A.Cols, A.DataPtr, IntPart.DataPtr, FracPart.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    IntPart.DataPtr[i] := System.Int(A.DataPtr[i]);
    FracPart.DataPtr[i] := A.DataPtr[i] - IntPart.DataPtr[i];
  end;
  {$ENDIF}
end;

procedure Modf(const A: TVMobjS; out IntPart, FracPart: TVMobjS);
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  IntPart := TVMobjS.Create(A.Rows, A.Cols);
  FracPart := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsModf(A.Rows*A.Cols, A.DataPtr, IntPart.DataPtr, FracPart.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do begin
    IntPart.DataPtr[i] := System.Int(A.DataPtr[i]);
    FracPart.DataPtr[i] := A.DataPtr[i] - IntPart.DataPtr[i];
  end;
  {$ENDIF}
end;

{ The double form is always computed here, never by MKL's vdLinearFrac: that
  is only good to about 1.5e-11 relative (measured 2026-12-31 on MKL 2026.0
  to 2026.2, the same in HA, LA and EP modes and for every length), so
  (2*1 + 1)/(3*1 - 1) came back as 1.49999999997817. }
function LinearFrac(const A, B: TVMobj; ScaleA, ShiftA, ScaleB, ShiftB: Double): TVMobj;
const
  s = 'Routine LinearFrac : ';
var
  i : Integer;
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobj.Create(A.Rows, A.Cols);
  for i := 0 to A.Rows*A.Cols-1 do
    Result.DataPtr[i] := (ScaleA*A.DataPtr[i] + ShiftA)/(ScaleB*B.DataPtr[i] + ShiftB);
end;

function LinearFrac(const A, B: TVMobjS; ScaleA, ShiftA, ScaleB, ShiftB: Single): TVMobjS;
const
  s = 'Routine LinearFrac : ';
{$IFNDEF USE_VML}
var
  i : Integer;
{$ENDIF}
begin
  assert((A.Rows = B.Rows) and (A.Cols = B.Cols), s + 'Dimensions of A and B must be the same');
  Result := TVMobjS.Create(A.Rows, A.Cols);
  {$IFDEF USE_VML}
  vsLinearFrac(A.Rows*A.Cols, A.DataPtr, B.DataPtr, ScaleA, ShiftA, ScaleB, ShiftB, Result.DataPtr);
  {$ELSE}
  for i := 0 to A.Rows*A.Cols-1 do
    Result.DataPtr[i] := (ScaleA*A.DataPtr[i] + ShiftA)/(ScaleB*B.DataPtr[i] + ShiftB);
  {$ENDIF}
end;
{$IFDEF USE_VML}
  {$IFDEF WINDOWS}
initialization
  LoadVMLFunctions;
  {$ENDIF}
{$ENDIF}

end.
