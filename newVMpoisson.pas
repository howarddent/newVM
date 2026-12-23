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

unit newVMpoisson;

{*******************************************************************************

     Fast direct solvers for the Helmholtz equation

         -Laplacian(u) + Q u = f

     on a rectangle or a box with a uniform grid, after MKL's Poisson
     library (d_Helmholtz_2D, d_Helmholtz_3D and their single-precision
     twins). Q = 0 is Poisson's equation, and with f = 0 as well
     Laplace's. Q is one number, not a function of position.

     THE GRID AND WHERE IT LIVES

       2D: F is a (ny+1) x (nx+1) matrix, rows running along y and columns
       along x, F[r, c] = f(X0 + c*hx, Y0 + r*hy) with hx = (X1-X0)/nx. So
       the matrix is the picture of the domain with y downwards. The
       solution U comes back the same shape.

       3D: the box is held as in FFTN, last index fastest:
       ((nz+1)*(ny+1)) x (nx+1), value (k, j, i) at [k*(ny+1) + j, i].
       Planes = nz + 1 says how many z-planes the rows hold.

       At least 3 points in each direction.

     BOUNDARY CONDITIONS

       BC has one letter for each face, in the order X0, X1, Y0, Y1 (then
       Z0, Z1): 'D' Dirichlet (u given), 'N' Neumann (the outward normal
       derivative given), 'P' periodic (both ends of that direction, or
       neither). 'DDNP' is not allowed; 'DNPP' is.

       Each face's data is one value for every grid point of the face:
         BdX0, BdX1   ny+1 values (2D), or (nz+1) x (ny+1) (3D)
         BdY0, BdY1   nx+1 values (2D), or (nz+1) x (nx+1) (3D)
         BdZ0, BdZ1   (ny+1) x (nx+1)
       A periodic face's data is not looked at; pass anything. The
       overloads without boundary arguments take all of it as zero.

       NEUMANN DATA IS THE OUTWARD DERIVATIVE: +du/dx on the X1 face but
       -du/dx on the X0 face. (Found by experiment, 2026-12-23: with
       +du/dx on both the answer is simply wrong, with no warning.)

       Where two Dirichlet faces meet, their data should agree.

       What is read of F: every point where u is unknown. So F on a
       Dirichlet face is ignored, F on a Neumann face is used, and for a
       periodic direction the last point (the copy of the first) is
       ignored. U has the given values on Dirichlet faces and the first
       point's value again at the end of a periodic direction.

     WHAT COMES BACK

       0   solved
       1   the problem has no unique solution (Q = 0 and no Dirichlet
           face: any constant can be added). U is then the solution of
           smallest norm, f having been stripped of the part that has no
           solution at all.
       2   Q is negative: the equation may be singular or close to it and
           U should be checked.

     ACCURACY

       Second-order finite differences (the 5-point and 7-point stars),
       solved exactly: the error against the true solution falls 4-fold
       when the grid is halved. Neumann faces use the centred difference
       with a ghost point, also second order.

     TWO BODIES

       USE_MKL_POISSON (MKL found, PUREPASCAL not set) and
       PoissonUseLibraries True: MKL, which does it with fast transforms
       in about n log n operations for n grid points.

       MKL is not used as it comes. Three things were found by experiment
       (2026-12-23) and are dealt with in Solve, so that the answer is the
       standard scheme's whichever body runs:
         - Given Neumann data, MKL halves it where two Neumann faces meet
           (2D) and mixes neighbouring rows of it on the first plane (3D).
           The data is therefore folded into the right-hand side here, as
           the ghost point's 2 g/h, and MKL is given zeros.
         - MKL reads both ends of a periodic direction and goes wrong if
           they differ. The end is overwritten with the start first.
         - MKL is wrong, silently, when a periodic direction other than
           the last has an odd number of intervals, and refuses some small
           grids. Those are solved by the plain-Pascal body.
       For a problem with no unique solution both bodies make the
       right-hand side consistent and the solution zero-mean in the same
       way (SingularFix), so they agree there too.

       Otherwise plain Pascal, the same discrete equations solved by
       diagonalising the one-dimensional operator of each direction
       (newVMlapack's EigSym) - any mixture of boundary conditions, but
       n^(4/3) to n^(3/2) operations, so for modest grids. The two agree
       to rounding, which newVMpoissonTests checks on random data.

     Not here: MKL's solvers on the surface of a sphere (d_sph_p,
     d_sph_np).

*******************************************************************************}

{$mode delphi}{$H+}
{$MINFPCONSTPREC 64}
{$Align 8}
{$POINTERMATH ON}

{$I newVMConfig.inc}
{$IFDEF HAVE_MKL}
  {$IFNDEF PUREPASCAL}
    {$DEFINE USE_MKL_POISSON}
  {$ENDIF}
{$ENDIF}

interface

uses
  Classes, SysUtils, Math, OneAPI, newVM, newVMSingle, newVMlapack;

var
  { False makes the MKL build use the plain-Pascal solver too, as
    StatsUseLibraries does in newVMstats. }
  PoissonUseLibraries: Boolean = True;

function Helmholtz2D(const F: TVMobj; X0, X1, Y0, Y1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1: TVMobj; out U: TVMobj): Integer; overload;
function Helmholtz2D(const F: TVMobj; X0, X1, Y0, Y1, Q: Double; const BC: string;
  out U: TVMobj): Integer; overload;
function Helmholtz3D(const F: TVMobj; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1: TVMobj; out U: TVMobj): Integer; overload;
function Helmholtz3D(const F: TVMobj; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  out U: TVMobj): Integer; overload;

function Helmholtz2D(const F: TVMobjS; X0, X1, Y0, Y1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1: TVMobjS; out U: TVMobjS): Integer; overload;
function Helmholtz2D(const F: TVMobjS; X0, X1, Y0, Y1, Q: Double; const BC: string;
  out U: TVMobjS): Integer; overload;
function Helmholtz3D(const F: TVMobjS; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1: TVMobjS; out U: TVMobjS): Integer; overload;
function Helmholtz3D(const F: TVMobjS; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  out U: TVMobjS): Integer; overload;

{ True when this unit was compiled against MKL's Poisson library }
function PoissonMKLInUse: Boolean;

implementation

{$IFDEF USE_MKL_POISSON}
  {$IFDEF WINDOWS}
var
  d_init_helmholtz_2d: procedure(ax, bx, ay, by: PDouble; nx, ny: PInteger; BCtype: PAnsiChar; q: PDouble; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl;
  d_commit_helmholtz_2d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by: PDouble; xhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl;
  d_helmholtz_2d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by: PDouble; xhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl;
  d_init_helmholtz_3d: procedure(ax, bx, ay, by, az, bz: PDouble; nx, ny, nz: PInteger; BCtype: PAnsiChar; q: PDouble; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl;
  d_commit_helmholtz_3d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PDouble; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl;
  d_helmholtz_3d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PDouble; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl;
  s_init_helmholtz_2d: procedure(ax, bx, ay, by: PSingle; nx, ny: PInteger; BCtype: PAnsiChar; q: PSingle; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl;
  s_commit_helmholtz_2d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by: PSingle; xhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl;
  s_helmholtz_2d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by: PSingle; xhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl;
  s_init_helmholtz_3d: procedure(ax, bx, ay, by, az, bz: PSingle; nx, ny, nz: PInteger; BCtype: PAnsiChar; q: PSingle; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl;
  s_commit_helmholtz_3d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PSingle; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl;
  s_helmholtz_3d: procedure(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PSingle; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl;
  free_helmholtz_2d: procedure(xhandle: PPointer; ipar: PInteger; stat: PInteger); cdecl;
  free_helmholtz_3d: procedure(xhandle, yhandle: PPointer; ipar: PInteger; stat: PInteger); cdecl;

procedure LoadPoissonFunctions;
begin
  @d_init_helmholtz_2d := MKLProc('d_init_helmholtz_2d');
  @d_commit_helmholtz_2d := MKLProc('d_commit_helmholtz_2d');
  @d_helmholtz_2d := MKLProc('d_helmholtz_2d');
  @d_init_helmholtz_3d := MKLProc('d_init_helmholtz_3d');
  @d_commit_helmholtz_3d := MKLProc('d_commit_helmholtz_3d');
  @d_helmholtz_3d := MKLProc('d_helmholtz_3d');
  @s_init_helmholtz_2d := MKLProc('s_init_helmholtz_2d');
  @s_commit_helmholtz_2d := MKLProc('s_commit_helmholtz_2d');
  @s_helmholtz_2d := MKLProc('s_helmholtz_2d');
  @s_init_helmholtz_3d := MKLProc('s_init_helmholtz_3d');
  @s_commit_helmholtz_3d := MKLProc('s_commit_helmholtz_3d');
  @s_helmholtz_3d := MKLProc('s_helmholtz_3d');
  @free_helmholtz_2d := MKLProc('free_helmholtz_2d');
  @free_helmholtz_3d := MKLProc('free_helmholtz_3d');
end;
  {$ELSE}
procedure d_init_helmholtz_2d(ax, bx, ay, by: PDouble; nx, ny: PInteger; BCtype: PAnsiChar; q: PDouble; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl; external;
procedure d_commit_helmholtz_2d(f, bd_ax, bd_bx, bd_ay, bd_by: PDouble; xhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl; external;
procedure d_helmholtz_2d(f, bd_ax, bd_bx, bd_ay, bd_by: PDouble; xhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl; external;
procedure d_init_helmholtz_3d(ax, bx, ay, by, az, bz: PDouble; nx, ny, nz: PInteger; BCtype: PAnsiChar; q: PDouble; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl; external;
procedure d_commit_helmholtz_3d(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PDouble; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl; external;
procedure d_helmholtz_3d(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PDouble; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PDouble; stat: PInteger); cdecl; external;
procedure s_init_helmholtz_2d(ax, bx, ay, by: PSingle; nx, ny: PInteger; BCtype: PAnsiChar; q: PSingle; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl; external;
procedure s_commit_helmholtz_2d(f, bd_ax, bd_bx, bd_ay, bd_by: PSingle; xhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl; external;
procedure s_helmholtz_2d(f, bd_ax, bd_bx, bd_ay, bd_by: PSingle; xhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl; external;
procedure s_init_helmholtz_3d(ax, bx, ay, by, az, bz: PSingle; nx, ny, nz: PInteger; BCtype: PAnsiChar; q: PSingle; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl; external;
procedure s_commit_helmholtz_3d(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PSingle; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl; external;
procedure s_helmholtz_3d(f, bd_ax, bd_bx, bd_ay, bd_by, bd_az, bd_bz: PSingle; xhandle, yhandle: PPointer; ipar: PInteger; dpar: PSingle; stat: PInteger); cdecl; external;
procedure free_helmholtz_2d(xhandle: PPointer; ipar: PInteger; stat: PInteger); cdecl; external;
procedure free_helmholtz_3d(xhandle, yhandle: PPointer; ipar: PInteger; stat: PInteger); cdecl; external;
  {$ENDIF}
{$ENDIF}

function PoissonMKLInUse: Boolean;
begin
  Result := {$IFDEF USE_MKL_POISSON}True{$ELSE}False{$ENDIF};
end;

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


{ For a problem with no unique solution (Q = 0, no Dirichlet face). The
  equations can be satisfied only if the right-hand side sums to zero over
  the distinct grid points, a point on a Neumann face counting half for
  each such face it lies on; Consistent subtracts the constant that makes it
  so. ZeroMean then picks, of all the solutions, the one whose values at
  the distinct points sum to zero. Distinct: not the repeated end of a
  periodic direction. }
procedure SingularFix(const A: TVMobj; nd: Integer; const n: array of Integer; const bcs: AnsiString; Weighted: Boolean);
var
  np: array[0..2] of Integer;
  i, j, k, d: Integer;
  idx: array[0..2] of Integer;
  wsum, acc, w, m: Double;
  P: PDouble;
begin
  for d := 0 to 2 do if d < nd then np[d] := n[d] + 1 else np[d] := 1;
  P := A.DataPtr;
  wsum := 0; acc := 0;
  for k := 0 to np[2] - 1 do
    for j := 0 to np[1] - 1 do
      for i := 0 to np[0] - 1 do begin
        idx[0] := i; idx[1] := j; idx[2] := k;
        w := 1;
        for d := 0 to nd - 1 do
          if bcs[2*d + 1] = 'P' then begin
            if idx[d] = n[d] then w := 0;
          end
          else if Weighted and ((idx[d] = 0) or (idx[d] = n[d])) then w := w*0.5;
        wsum := wsum + w;
        acc := acc + w*P[(Int64(k)*np[1] + j)*np[0] + i];
      end;
  m := acc/wsum;
  for i := 0 to np[0]*np[1]*np[2] - 1 do P[i] := P[i] - m;
end;

{ For a problem with no unique solution (Q = 0, no Dirichlet face). The
  equations can be satisfied only if the right-hand side sums to zero over
  the distinct grid points, a point on a Neumann face counting half for
  each such face it lies on; ConsistentS subtracts the constant that makes it
  so. ZeroMeanS then picks, of all the solutions, the one whose values at
  the distinct points sum to zero. Distinct: not the repeated end of a
  periodic direction. }
procedure SingularFixS(const A: TVMobjS; nd: Integer; const n: array of Integer; const bcs: AnsiString; Weighted: Boolean);
var
  np: array[0..2] of Integer;
  i, j, k, d: Integer;
  idx: array[0..2] of Integer;
  wsum, acc, w, m: Double;
  P: PSingle;
begin
  for d := 0 to 2 do if d < nd then np[d] := n[d] + 1 else np[d] := 1;
  P := A.DataPtr;
  wsum := 0; acc := 0;
  for k := 0 to np[2] - 1 do
    for j := 0 to np[1] - 1 do
      for i := 0 to np[0] - 1 do begin
        idx[0] := i; idx[1] := j; idx[2] := k;
        w := 1;
        for d := 0 to nd - 1 do
          if bcs[2*d + 1] = 'P' then begin
            if idx[d] = n[d] then w := 0;
          end
          else if Weighted and ((idx[d] = 0) or (idx[d] = n[d])) then w := w*0.5;
        wsum := wsum + w;
        acc := acc + w*P[(Int64(k)*np[1] + j)*np[0] + i];
      end;
  m := acc/wsum;
  for i := 0 to np[0]*np[1]*np[2] - 1 do P[i] := P[i] - m;
end;

{ ------------------------------------------------------- the plain-Pascal solver }

type
  TDirection = record
    n: Integer;                 //intervals
    np: Integer;                //grid points, n + 1
    h: Double;
    lo, hi: AnsiChar;
    first, cnt: Integer;        //the unknown points: first..first+cnt-1
    w: array of Double;         //1/2 for an unknown on a Neumann face, else 1
    lam: array of Double;       //eigenvalues of the direction's operator
    V: TVMobj;                  //and its eigenvectors, in columns
  end;

{ The second-difference operator of one direction on its unknown points,
  scaled to be symmetric. A Neumann end's row is (2 u0 - 2 u1)/h^2 from the
  ghost point; halving that row (w = 1/2) makes the matrix symmetric, and
  W^(1/2) A W^(-1/2) is the symmetric matrix with the same eigenvalues. }
procedure SetupDirection(var D: TDirection; n: Integer; a, b: Double; lo, hi: AnsiChar; const s: string);
var
  A_, Wv: TVMobj;
  i, info: Integer;
  ih2: Double;
begin
  D.n := n; D.np := n + 1; D.lo := lo; D.hi := hi;
  D.h := (b - a)/n;
  if lo = 'P' then begin
    D.first := 0; D.cnt := n;
  end
  else begin
    D.first := Ord(lo = 'D');
    D.cnt := n + 1 - D.first - Ord(hi = 'D');
  end;
  SetLength(D.w, D.cnt);
  for i := 0 to D.cnt - 1 do D.w[i] := 1;
  if lo = 'N' then D.w[0] := 0.5;
  if hi = 'N' then D.w[D.cnt - 1] := 0.5;
  ih2 := 1/(D.h*D.h);
  A_ := TVMobj.Create(D.cnt, D.cnt);
  for i := 0 to D.cnt - 1 do begin
    A_.DataPtr[i*D.cnt + i] := 2*ih2;
    if i < D.cnt - 1 then begin
      A_.DataPtr[i*D.cnt + i + 1] := -ih2/Sqrt(D.w[i]*D.w[i + 1]);
      A_.DataPtr[(i + 1)*D.cnt + i] := A_.DataPtr[i*D.cnt + i + 1];
    end;
  end;
  if lo = 'P' then begin
    //the wrap-around neighbours (with two unknowns they are the same pair twice)
    A_.DataPtr[D.cnt - 1] := A_.DataPtr[D.cnt - 1] - ih2;
    A_.DataPtr[(D.cnt - 1)*D.cnt] := A_.DataPtr[(D.cnt - 1)*D.cnt] - ih2;
  end;
  info := EigSym(A_, Wv, D.V);
  assert(info = 0, s + 'eigen-decomposition failed');
  SetLength(D.lam, D.cnt);
  for i := 0 to D.cnt - 1 do D.lam[i] := Wv.DataPtr[i];
end;

procedure TrivialDirection(var D: TDirection);
begin
  D.n := 0; D.np := 1; D.h := 1; D.lo := 'X'; D.hi := 'X';
  D.first := 0; D.cnt := 1;
  SetLength(D.w, 1); D.w[0] := 1;
  SetLength(D.lam, 1); D.lam[0] := 0;
  D.V := TVMobj.Create(1, 1);
  D.V.DataPtr[0] := 1;
end;

{ B holds the unknowns, x fastest. Every line of it along direction d is
  replaced by V' line (Transposed) or V line. }
procedure ApplyAlong(var B: array of Double; const cnt: array of Integer; d: Integer; const V: TVMobj; Transposed: Boolean);
var
  stride, blk, total, b0, inner, base: Int64;
  n, k, m: Integer;
  x, y: array of Double;
  acc: Double;
begin
  n := cnt[d];
  if n = 1 then Exit;
  total := Int64(cnt[0])*cnt[1]*cnt[2];
  stride := 1;
  for k := 0 to d - 1 do stride := stride*cnt[k];
  blk := stride*n;
  SetLength(x, n);
  SetLength(y, n);
  b0 := 0;
  while b0 < total do begin
    for inner := 0 to stride - 1 do begin
      base := b0 + inner;
      for k := 0 to n - 1 do x[k] := B[base + k*stride];
      for m := 0 to n - 1 do begin
        acc := 0;
        if Transposed then
          for k := 0 to n - 1 do acc := acc + V.DataPtr[k*n + m]*x[k]
        else
          for k := 0 to n - 1 do acc := acc + V.DataPtr[m*n + k]*x[k];
        y[m] := acc;
      end;
      for k := 0 to n - 1 do B[base + k*stride] := y[k];
    end;
    b0 := b0 + blk;
  end;
end;

function PascalSolve(nd: Integer; const F: TVMobj; const n: array of Integer; const lo, hi: array of Double;
  Q: Double; const bcs: AnsiString; HaveBd: Boolean; const Bd: array of TVMobj; out U: TVMobj): Integer;
const
  s = 'newVMpoisson : ';
var
  Dir: array[0..2] of TDirection;
  cnt, g: array[0..2] of Integer;
  B: array of Double;
  d, side, o1, o2, i, j, k, i1, i2, idx, e: Integer;
  pos, stride: Int64;
  denom, scale, v, sc: Double;
  Singular: Boolean;
  c: AnsiChar;
begin
  for d := 0 to 2 do
    if d < nd then SetupDirection(Dir[d], n[d], lo[d], hi[d], bcs[2*d + 1], bcs[2*d + 2], s)
    else TrivialDirection(Dir[d]);
  for d := 0 to 2 do cnt[d] := Dir[d].cnt;
  SetLength(B, Int64(cnt[0])*cnt[1]*cnt[2]);
  //the right-hand side at the unknown points
  for k := 0 to cnt[2] - 1 do
    for j := 0 to cnt[1] - 1 do
      for i := 0 to cnt[0] - 1 do
        B[(Int64(k)*cnt[1] + j)*cnt[0] + i] :=
          F.DataPtr[(Int64(Dir[2].first + k)*Dir[1].np + Dir[1].first + j)*Dir[0].np + Dir[0].first + i];
  //what the boundary data adds to it: a known neighbour's value over h^2 (Dirichlet),
  //or the ghost point's 2 g/h (Neumann, g the outward derivative)
  if HaveBd then
    for d := 0 to nd - 1 do begin
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      stride := 1;
      for e := 0 to d - 1 do stride := stride*cnt[e];
      for side := 0 to 1 do begin
        c := bcs[2*d + side + 1];
        if c = 'P' then Continue;
        if side = 0 then idx := 0 else idx := cnt[d] - 1;
        for i2 := 0 to cnt[o2] - 1 do
          for i1 := 0 to cnt[o1] - 1 do begin
            v := Bd[2*d + side].DataPtr[Int64(Dir[o2].first + i2)*Dir[o1].np + Dir[o1].first + i1];
            g[d] := idx; g[o1] := i1; g[o2] := i2;
            pos := (Int64(g[2])*cnt[1] + g[1])*cnt[0] + g[0];
            if c = 'D' then B[pos] := B[pos] + v/(Dir[d].h*Dir[d].h)
            else B[pos] := B[pos] + 2*v/Dir[d].h;
          end;
      end;
    end;
  //into the eigenvector basis of every direction
  for k := 0 to cnt[2] - 1 do
    for j := 0 to cnt[1] - 1 do
      for i := 0 to cnt[0] - 1 do begin
        pos := (Int64(k)*cnt[1] + j)*cnt[0] + i;
        B[pos] := B[pos]*Sqrt(Dir[0].w[i]*Dir[1].w[j]*Dir[2].w[k]);
      end;
  for d := 0 to nd - 1 do ApplyAlong(B, cnt, d, Dir[d].V, True);
  //where the equation is diagonal
  scale := Abs(Q);
  for d := 0 to nd - 1 do
    for i := 0 to cnt[d] - 1 do
      if Abs(Dir[d].lam[i]) > scale then scale := Abs(Dir[d].lam[i]);
  Singular := False;
  for k := 0 to cnt[2] - 1 do
    for j := 0 to cnt[1] - 1 do
      for i := 0 to cnt[0] - 1 do begin
        pos := (Int64(k)*cnt[1] + j)*cnt[0] + i;
        denom := Dir[0].lam[i] + Dir[1].lam[j] + Dir[2].lam[k] + Q;
        if Abs(denom) <= 1e-10*scale then begin
          //no solution along this mode, or any amount of it: leave it out
          B[pos] := 0;
          Singular := True;
        end
        else B[pos] := B[pos]/denom;
      end;
  //and back
  for d := 0 to nd - 1 do ApplyAlong(B, cnt, d, Dir[d].V, False);
  U := TVMobj.Create(F.Rows, F.Cols);
  for k := 0 to cnt[2] - 1 do
    for j := 0 to cnt[1] - 1 do
      for i := 0 to cnt[0] - 1 do begin
        sc := 1/Sqrt(Dir[0].w[i]*Dir[1].w[j]*Dir[2].w[k]);
        U.DataPtr[(Int64(Dir[2].first + k)*Dir[1].np + Dir[1].first + j)*Dir[0].np + Dir[0].first + i] :=
          B[(Int64(k)*cnt[1] + j)*cnt[0] + i]*sc;
      end;
  //Dirichlet faces take their data (zero already, if there is none)
  if HaveBd then
    for d := 0 to nd - 1 do begin
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      for side := 0 to 1 do
        if bcs[2*d + side + 1] = 'D' then
          for i2 := 0 to Dir[o2].np - 1 do
            for i1 := 0 to Dir[o1].np - 1 do begin
              g[d] := side*Dir[d].n; g[o1] := i1; g[o2] := i2;
              U.DataPtr[(Int64(g[2])*Dir[1].np + g[1])*Dir[0].np + g[0]] :=
                Bd[2*d + side].DataPtr[Int64(i2)*Dir[o1].np + i1];
            end;
    end;
  //and the end of a periodic direction repeats its start
  for d := 0 to nd - 1 do
    if bcs[2*d + 1] = 'P' then begin
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      for i2 := 0 to Dir[o2].np - 1 do
        for i1 := 0 to Dir[o1].np - 1 do begin
          g[o1] := i1; g[o2] := i2;
          g[d] := 0;
          v := U.DataPtr[(Int64(g[2])*Dir[1].np + g[1])*Dir[0].np + g[0]];
          g[d] := Dir[d].n;
          U.DataPtr[(Int64(g[2])*Dir[1].np + g[1])*Dir[0].np + g[0]] := v;
        end;
    end;
  if Q < 0 then Result := 2
  else if Singular then begin
    SingularFix(U, nd, n, bcs, False);
    Result := 1;
  end
  else Result := 0;
end;

{ ------------------------------------------------------------------ the solvers }

{ MKL gives wrong answers, with no error, for a direction that is periodic
  over an odd number of intervals, unless it is the last direction (y in
  2D, z in 3D) - found by experiment, 2026-12-23, by comparison with the
  plain-Pascal solver on random data. Those go to the plain-Pascal solver,
  as does anything MKL refuses (it wants at least 4 intervals in a periodic
  direction, for one). }
function MKLCanDoIt(nd: Integer; const n: array of Integer; const bcs: AnsiString): Boolean;
var
  d: Integer;
begin
  Result := True;
  for d := 0 to nd - 1 do
    if (d < nd - 1) and (bcs[2*d + 1] = 'P') and Odd(n[d]) then Result := False;
end;


{ The common body. nd is 2 or 3; n, lo and hi are indexed x, y, z; Bd holds
  the faces in the order X0, X1, Y0, Y1, Z0, Z1, HaveBd False for zero data. }
function Solve(nd: Integer; const F: TVMobj; Planes: Integer; const lo, hi: array of Double; Q: Double;
  const BC: string; HaveBd: Boolean; const Bd: array of TVMobj; out U: TVMobj; const s: string): Integer;
var
  n: array[0..2] of Integer;
  bcs: AnsiString;
  d, fc, need: Integer;
{$IFDEF USE_MKL_POISSON}
  a, b: array[0..2] of Double;
  qq: Double;
  ipar: array[0..127] of Integer;
  dpar, zero: array of Double;
  bp: array[0..5] of PDouble;
  xh, yh: Pointer;
  st, st2, maxface, o1, o2, i1, i2: Integer;
  IsSingular: Boolean;
  np, g: array[0..2] of Integer;
  pos: Int64;
  hd: Double;
  Bcopy: array[0..5] of TVMobj;
  OldMask: TFPUExceptionMask;
{$ENDIF}
begin
  assert((nd = 2) or (nd = 3), s + 'internal: nd');
  assert(Length(BC) = 2*nd, s + 'BC must have ' + IntToStr(2*nd) + ' letters, one for each face');
  bcs := UpperCase(BC);
  for d := 1 to 2*nd do assert(bcs[d] in ['D', 'N', 'P'], s + 'each letter of BC must be D, N or P');
  for d := 0 to nd - 1 do
    assert((bcs[2*d + 1] = 'P') = (bcs[2*d + 2] = 'P'), s + 'a direction is periodic at both ends or neither');
  n[0] := F.Cols - 1;
  if nd = 2 then begin
    n[1] := F.Rows - 1; n[2] := 0;
  end
  else begin
    assert((Planes >= 1) and (F.Rows mod Planes = 0), s + 'F''s rows must be a whole number of Planes');
    n[2] := Planes - 1;
    n[1] := F.Rows div Planes - 1;
  end;
  for d := 0 to nd - 1 do begin
    assert(n[d] >= 2, s + 'needs at least 3 grid points in each direction');
    assert(hi[d] > lo[d], s + 'each upper limit must exceed its lower limit');
  end;
  //each face's data: one value for every grid point of the face (not looked at on a periodic face)
  if HaveBd then
    for fc := 0 to 2*nd - 1 do
      if bcs[fc + 1] <> 'P' then begin
        case fc div 2 of
          0: need := (n[1] + 1)*(n[2] + 1);
          1: need := (n[0] + 1)*(n[2] + 1);
        else
          need := (n[0] + 1)*(n[1] + 1);
        end;
        assert(Bd[fc].Rows*Bd[fc].Cols = need, s + 'boundary data ' + IntToStr(fc + 1) + ' must hold ' + IntToStr(need) + ' values, one for each grid point of its face');
      end;
{$IFDEF USE_MKL_POISSON}
  if PoissonUseLibraries and MKLCanDoIt(nd, n, bcs) then begin
  for d := 0 to 2 do begin a[d] := 0; b[d] := 1; end;
  for d := 0 to nd - 1 do begin a[d] := lo[d]; b[d] := hi[d]; end;
  qq := Q;
  U := CopyObj(F);                 //MKL solves in place
  maxface := (n[0] + 1)*(n[1] + 1);
  if (n[0] + 1)*(n[2] + 1) > maxface then maxface := (n[0] + 1)*(n[2] + 1);
  if (n[1] + 1)*(n[2] + 1) > maxface then maxface := (n[1] + 1)*(n[2] + 1);
  SetLength(zero, maxface);
  for fc := 0 to 5 do bp[fc] := @zero[0];
  np[0] := n[0] + 1; np[1] := n[1] + 1; np[2] := n[2] + 1;
  if HaveBd then
    for fc := 0 to 2*nd - 1 do begin
      d := fc div 2;
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      if bcs[fc + 1] = 'D' then begin
        //a copy, so that along a periodic direction its end can be made to repeat its start (see below)
        Bcopy[fc] := CopyObj(Bd[fc]);
        if (o1 < nd) and (bcs[2*o1 + 1] = 'P') then
          for i2 := 0 to np[o2] - 1 do Bcopy[fc].DataPtr[i2*np[o1] + n[o1]] := Bcopy[fc].DataPtr[i2*np[o1]];
        if (o2 < nd) and (bcs[2*o2 + 1] = 'P') then
          for i1 := 0 to np[o1] - 1 do Bcopy[fc].DataPtr[n[o2]*np[o1] + i1] := Bcopy[fc].DataPtr[i1];
        bp[fc] := Bcopy[fc].DataPtr;
      end
      else if bcs[fc + 1] = 'N' then begin
        //Neumann data goes into the right-hand side here, as the ghost point's 2 g/h, and MKL is
        //given zeros: handed the data itself, it halves it where two Neumann faces meet (2D) and
        //mixes neighbouring rows on the first plane (3D) - found by experiment, 2026-12-23
        hd := (hi[d] - lo[d])/n[d];
        for i2 := 0 to np[o2] - 1 do
          for i1 := 0 to np[o1] - 1 do begin
            g[d] := (fc mod 2)*n[d]; g[o1] := i1; g[o2] := i2;
            pos := (Int64(g[2])*np[1] + g[1])*np[0] + g[0];
            U.DataPtr[pos] := U.DataPtr[pos] + 2*Bd[fc].DataPtr[i2*np[o1] + i1]/hd;
          end;
      end;
    end;
  //MKL reads both ends of a periodic direction and expects them equal: the end is made a copy of the start
  for d := 0 to nd - 1 do
    if bcs[2*d + 1] = 'P' then begin
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      for i2 := 0 to np[o2] - 1 do
        for i1 := 0 to np[o1] - 1 do begin
          g[o1] := i1; g[o2] := i2;
          g[d] := 0;
          pos := (Int64(g[2])*np[1] + g[1])*np[0] + g[0];
          g[d] := n[d];
          U.DataPtr[(Int64(g[2])*np[1] + g[1])*np[0] + g[0]] := U.DataPtr[pos];
        end;
    end;
  IsSingular := (Q = 0) and (System.Pos('D', bcs) = 0);
  if IsSingular then SingularFix(U, nd, n, bcs, True);
  //MKL's documented size is 5*nx/2 + 7 in 2D and 5*(nx + ny)/2 + 9 in 3D; this is well over either
  SetLength(dpar, 8*(n[0] + n[1] + n[2]) + 128);
  FillChar(ipar, SizeOf(ipar), 0);
  xh := nil; yh := nil; st := 0; st2 := 0;
  OldMask := GetExceptionMask;
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  try
    if nd = 2 then begin
    d_init_helmholtz_2d(@a[0], @b[0], @a[1], @b[1], @n[0], @n[1], PAnsiChar(bcs), @qq, @ipar[0], @dpar[0], @st);
    if st >= 0 then begin
      ipar[1] := 0; ipar[2] := 0;      //no messages on the console: the status is returned instead
      d_commit_helmholtz_2d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], @xh, @ipar[0], @dpar[0], @st);
      if st >= 0 then
        d_helmholtz_2d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], @xh, @ipar[0], @dpar[0], @st);
      free_helmholtz_2d(@xh, @ipar[0], @st2);
    end;
    end
    else begin
    d_init_helmholtz_3d(@a[0], @b[0], @a[1], @b[1], @a[2], @b[2], @n[0], @n[1], @n[2], PAnsiChar(bcs), @qq, @ipar[0], @dpar[0], @st);
    if st >= 0 then begin
      ipar[1] := 0; ipar[2] := 0;
      d_commit_helmholtz_3d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], bp[4], bp[5], @xh, @yh, @ipar[0], @dpar[0], @st);
      if st >= 0 then
        d_helmholtz_3d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], bp[4], bp[5], @xh, @yh, @ipar[0], @dpar[0], @st);
      free_helmholtz_3d(@xh, @yh, @ipar[0], @st2);
    end;
    end;
  finally
    ClearExceptions(False);
    SetExceptionMask(OldMask);
  end;
  if st >= 0 then begin
    if IsSingular then SingularFix(U, nd, n, bcs, False);
    if Q < 0 then Result := 2
    else if IsSingular or (st <> 0) then Result := 1
    else Result := 0;
    Exit;
  end;
  //MKL refused it: the plain-Pascal solver takes any size
  end;
{$ENDIF}
  Result := PascalSolve(nd, F, n, lo, hi, Q, bcs, HaveBd, Bd, U);
end;

function Helmholtz2D(const F: TVMobj; X0, X1, Y0, Y1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1: TVMobj; out U: TVMobj): Integer;
begin
  Result := Solve(2, F, 1, [X0, Y0], [X1, Y1], Q, BC, True, [BdX0, BdX1, BdY0, BdY1], U, 'Routine Helmholtz2D : ');
end;

function Helmholtz2D(const F: TVMobj; X0, X1, Y0, Y1, Q: Double; const BC: string;
  out U: TVMobj): Integer;
begin
  Result := Solve(2, F, 1, [X0, Y0], [X1, Y1], Q, BC, False, [], U, 'Routine Helmholtz2D : ');
end;

function Helmholtz3D(const F: TVMobj; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1: TVMobj; out U: TVMobj): Integer;
begin
  Result := Solve(3, F, Planes, [X0, Y0, Z0], [X1, Y1, Z1], Q, BC, True, [BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1], U, 'Routine Helmholtz3D : ');
end;

function Helmholtz3D(const F: TVMobj; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  out U: TVMobj): Integer;
begin
  Result := Solve(3, F, Planes, [X0, Y0, Z0], [X1, Y1, Z1], Q, BC, False, [], U, 'Routine Helmholtz3D : ');
end;

{ The common body. nd is 2 or 3; n, lo and hi are indexed x, y, z; Bd holds
  the faces in the order X0, X1, Y0, Y1, Z0, Z1, HaveBd False for zero data. }
function SolveS(nd: Integer; const F: TVMobjS; Planes: Integer; const lo, hi: array of Double; Q: Double;
  const BC: string; HaveBd: Boolean; const Bd: array of TVMobjS; out U: TVMobjS; const s: string): Integer;
var
  n: array[0..2] of Integer;
  bcs: AnsiString;
  d, fc, need: Integer;
{$IFDEF USE_MKL_POISSON}
  a, b: array[0..2] of Single;
  qq: Single;
  ipar: array[0..127] of Integer;
  dpar, zero: array of Single;
  bp: array[0..5] of PSingle;
  xh, yh: Pointer;
  st, st2, maxface, o1, o2, i1, i2: Integer;
  IsSingular: Boolean;
  np, g: array[0..2] of Integer;
  pos: Int64;
  hd: Double;
  Bcopy: array[0..5] of TVMobjS;
  OldMask: TFPUExceptionMask;
{$ENDIF}
  Fd, Ud: TVMobj;
  Bdd: array[0..5] of TVMobj;
begin
  assert((nd = 2) or (nd = 3), s + 'internal: nd');
  assert(Length(BC) = 2*nd, s + 'BC must have ' + IntToStr(2*nd) + ' letters, one for each face');
  bcs := UpperCase(BC);
  for d := 1 to 2*nd do assert(bcs[d] in ['D', 'N', 'P'], s + 'each letter of BC must be D, N or P');
  for d := 0 to nd - 1 do
    assert((bcs[2*d + 1] = 'P') = (bcs[2*d + 2] = 'P'), s + 'a direction is periodic at both ends or neither');
  n[0] := F.Cols - 1;
  if nd = 2 then begin
    n[1] := F.Rows - 1; n[2] := 0;
  end
  else begin
    assert((Planes >= 1) and (F.Rows mod Planes = 0), s + 'F''s rows must be a whole number of Planes');
    n[2] := Planes - 1;
    n[1] := F.Rows div Planes - 1;
  end;
  for d := 0 to nd - 1 do begin
    assert(n[d] >= 2, s + 'needs at least 3 grid points in each direction');
    assert(hi[d] > lo[d], s + 'each upper limit must exceed its lower limit');
  end;
  //each face's data: one value for every grid point of the face (not looked at on a periodic face)
  if HaveBd then
    for fc := 0 to 2*nd - 1 do
      if bcs[fc + 1] <> 'P' then begin
        case fc div 2 of
          0: need := (n[1] + 1)*(n[2] + 1);
          1: need := (n[0] + 1)*(n[2] + 1);
        else
          need := (n[0] + 1)*(n[1] + 1);
        end;
        assert(Bd[fc].Rows*Bd[fc].Cols = need, s + 'boundary data ' + IntToStr(fc + 1) + ' must hold ' + IntToStr(need) + ' values, one for each grid point of its face');
      end;
{$IFDEF USE_MKL_POISSON}
  if PoissonUseLibraries and MKLCanDoIt(nd, n, bcs) then begin
  for d := 0 to 2 do begin a[d] := 0; b[d] := 1; end;
  for d := 0 to nd - 1 do begin a[d] := lo[d]; b[d] := hi[d]; end;
  qq := Q;
  U := CopyObjS(F);                 //MKL solves in place
  maxface := (n[0] + 1)*(n[1] + 1);
  if (n[0] + 1)*(n[2] + 1) > maxface then maxface := (n[0] + 1)*(n[2] + 1);
  if (n[1] + 1)*(n[2] + 1) > maxface then maxface := (n[1] + 1)*(n[2] + 1);
  SetLength(zero, maxface);
  for fc := 0 to 5 do bp[fc] := @zero[0];
  np[0] := n[0] + 1; np[1] := n[1] + 1; np[2] := n[2] + 1;
  if HaveBd then
    for fc := 0 to 2*nd - 1 do begin
      d := fc div 2;
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      if bcs[fc + 1] = 'D' then begin
        //a copy, so that along a periodic direction its end can be made to repeat its start (see below)
        Bcopy[fc] := CopyObjS(Bd[fc]);
        if (o1 < nd) and (bcs[2*o1 + 1] = 'P') then
          for i2 := 0 to np[o2] - 1 do Bcopy[fc].DataPtr[i2*np[o1] + n[o1]] := Bcopy[fc].DataPtr[i2*np[o1]];
        if (o2 < nd) and (bcs[2*o2 + 1] = 'P') then
          for i1 := 0 to np[o1] - 1 do Bcopy[fc].DataPtr[n[o2]*np[o1] + i1] := Bcopy[fc].DataPtr[i1];
        bp[fc] := Bcopy[fc].DataPtr;
      end
      else if bcs[fc + 1] = 'N' then begin
        //Neumann data goes into the right-hand side here, as the ghost point's 2 g/h, and MKL is
        //given zeros: handed the data itself, it halves it where two Neumann faces meet (2D) and
        //mixes neighbouring rows on the first plane (3D) - found by experiment, 2026-12-23
        hd := (hi[d] - lo[d])/n[d];
        for i2 := 0 to np[o2] - 1 do
          for i1 := 0 to np[o1] - 1 do begin
            g[d] := (fc mod 2)*n[d]; g[o1] := i1; g[o2] := i2;
            pos := (Int64(g[2])*np[1] + g[1])*np[0] + g[0];
            U.DataPtr[pos] := U.DataPtr[pos] + 2*Bd[fc].DataPtr[i2*np[o1] + i1]/hd;
          end;
      end;
    end;
  //MKL reads both ends of a periodic direction and expects them equal: the end is made a copy of the start
  for d := 0 to nd - 1 do
    if bcs[2*d + 1] = 'P' then begin
      case d of
        0: begin o1 := 1; o2 := 2; end;
        1: begin o1 := 0; o2 := 2; end;
      else
        begin o1 := 0; o2 := 1; end;
      end;
      for i2 := 0 to np[o2] - 1 do
        for i1 := 0 to np[o1] - 1 do begin
          g[o1] := i1; g[o2] := i2;
          g[d] := 0;
          pos := (Int64(g[2])*np[1] + g[1])*np[0] + g[0];
          g[d] := n[d];
          U.DataPtr[(Int64(g[2])*np[1] + g[1])*np[0] + g[0]] := U.DataPtr[pos];
        end;
    end;
  IsSingular := (Q = 0) and (System.Pos('D', bcs) = 0);
  if IsSingular then SingularFixS(U, nd, n, bcs, True);
  //MKL's documented size is 5*nx/2 + 7 in 2D and 5*(nx + ny)/2 + 9 in 3D; this is well over either
  SetLength(dpar, 8*(n[0] + n[1] + n[2]) + 128);
  FillChar(ipar, SizeOf(ipar), 0);
  xh := nil; yh := nil; st := 0; st2 := 0;
  OldMask := GetExceptionMask;
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  try
    if nd = 2 then begin
    s_init_helmholtz_2d(@a[0], @b[0], @a[1], @b[1], @n[0], @n[1], PAnsiChar(bcs), @qq, @ipar[0], @dpar[0], @st);
    if st >= 0 then begin
      ipar[1] := 0; ipar[2] := 0;      //no messages on the console: the status is returned instead
      s_commit_helmholtz_2d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], @xh, @ipar[0], @dpar[0], @st);
      if st >= 0 then
        s_helmholtz_2d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], @xh, @ipar[0], @dpar[0], @st);
      free_helmholtz_2d(@xh, @ipar[0], @st2);
    end;
    end
    else begin
    s_init_helmholtz_3d(@a[0], @b[0], @a[1], @b[1], @a[2], @b[2], @n[0], @n[1], @n[2], PAnsiChar(bcs), @qq, @ipar[0], @dpar[0], @st);
    if st >= 0 then begin
      ipar[1] := 0; ipar[2] := 0;
      s_commit_helmholtz_3d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], bp[4], bp[5], @xh, @yh, @ipar[0], @dpar[0], @st);
      if st >= 0 then
        s_helmholtz_3d(U.DataPtr, bp[0], bp[1], bp[2], bp[3], bp[4], bp[5], @xh, @yh, @ipar[0], @dpar[0], @st);
      free_helmholtz_3d(@xh, @yh, @ipar[0], @st2);
    end;
    end;
  finally
    ClearExceptions(False);
    SetExceptionMask(OldMask);
  end;
  if st >= 0 then begin
    if IsSingular then SingularFixS(U, nd, n, bcs, False);
    if Q < 0 then Result := 2
    else if IsSingular or (st <> 0) then Result := 1
    else Result := 0;
    Exit;
  end;
  //MKL refused it: the plain-Pascal solver takes any size
  end;
{$ENDIF}
  Fd := DblOf(F);
  if HaveBd then
    for fc := 0 to 2*nd - 1 do Bdd[fc] := DblOf(Bd[fc]);
  Result := PascalSolve(nd, Fd, n, lo, hi, Q, bcs, HaveBd, Bdd, Ud);
  U := SngOf(Ud);
end;

function Helmholtz2D(const F: TVMobjS; X0, X1, Y0, Y1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1: TVMobjS; out U: TVMobjS): Integer;
begin
  Result := SolveS(2, F, 1, [X0, Y0], [X1, Y1], Q, BC, True, [BdX0, BdX1, BdY0, BdY1], U, 'Routine Helmholtz2D : ');
end;

function Helmholtz2D(const F: TVMobjS; X0, X1, Y0, Y1, Q: Double; const BC: string;
  out U: TVMobjS): Integer;
begin
  Result := SolveS(2, F, 1, [X0, Y0], [X1, Y1], Q, BC, False, [], U, 'Routine Helmholtz2D : ');
end;

function Helmholtz3D(const F: TVMobjS; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1: TVMobjS; out U: TVMobjS): Integer;
begin
  Result := SolveS(3, F, Planes, [X0, Y0, Z0], [X1, Y1, Z1], Q, BC, True, [BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1], U, 'Routine Helmholtz3D : ');
end;

function Helmholtz3D(const F: TVMobjS; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double; const BC: string;
  out U: TVMobjS): Integer;
begin
  Result := SolveS(3, F, Planes, [X0, Y0, Z0], [X1, Y1, Z1], Q, BC, False, [], U, 'Routine Helmholtz3D : ');
end;

{$IFDEF USE_MKL_POISSON}
  {$IFDEF WINDOWS}
initialization
  LoadPoissonFunctions;
  {$ENDIF}
{$ENDIF}

end.
