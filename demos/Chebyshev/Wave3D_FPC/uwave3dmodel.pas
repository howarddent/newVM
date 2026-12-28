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

unit uwave3dmodel;

{*******************************************************************************

     The numerics of the Wave3D demo, with no user interface in it:
     ../Wave2D_FPC taken to three dimensions.

       u_tt = u_xx + u_yy + u_zz  in the cube [-1,1]^3,  u = 0 on its faces,
       starting from rest (u_t = 0) with a given shape.

     SPACE. The (N+1)^3 tensor grid of Chebyshev points, in uCheb's 3D
     layout: one matrix of (N+1)^2 rows and N+1 columns, element
     [i*(N+1) + j, k] at (x_i, y_j, z_k). The Laplacian is
     uCheb.ChebLaplacianDCT: one DCT1_3D to Chebyshev coefficients, the
     derivative recurrence twice along each axis, one DCT1_3D back. The 2D
     demo does this a row at a time with the 1D DCT1 - 4(N+1) transforms
     for each step and a transpose each way; here it is two transforms of
     the whole grid, whatever N is. No matrix is formed or stored.

     TIME. Leapfrog, as in 2D:
       u(t+dt) = 2 u(t) - u(t-dt) + dt^2 Laplacian(u(t)),
     at the interior points only - the faces are never touched, so they
     stay at zero. It is second-order in dt and stable while
     dt^2 * (largest eigenvalue of -Laplacian) < 4. That eigenvalue is
     about 0.047 N^4 for each axis, so the limit is dt < 5.3/N^2 (the
     Chebyshev points crowd together as 1/N^2 at the faces, and an
     explicit scheme has to resolve that). dt = 3/N^2 here, the 2D demo's
     value. The first step uses u(-dt) = u(0) + (dt^2/2) Laplacian(u(0)),
     which is what zero initial velocity means to second order; taking
     u(-dt) = u(0), as the 2D demo does, would be first-order.

     STARTING SHAPES.
       icPulse, icCentred, icTwoPulses: Gaussian pulses exp(-40 r^2). A
       pulse released from rest splits into an outgoing spherical shell
       (and, behind it, nothing - the sharp wake that only odd dimensions
       have, where the 2D demo's ripples leave a tail), which reflects off
       the six walls with its sign reversed.
       icMode: sin(pi x) sin(2 pi y) sin(3 pi z), a standing wave of the
       box. Its exact solution is that shape times cos(pi sqrt(14) t), so
       ModeError measures the whole scheme; the three different
       wavenumbers would expose any mix-up of axes.
     Every shape is zero on the faces (the pulses to within exp(-14), and
     set to zero there exactly).

     Slice gives a plane through the solution for drawing, the collocation
     polynomial evaluated by uCheb.BaryLag3D.

     wave3dcheck.lpr is the headless check of all this.

*******************************************************************************}

{$mode objfpc}{$H+}
{$MINFPCONSTPREC 64}

interface

uses
  SysUtils, Math, newVM, uCheb, hirestimer;

type
  TInitial3D = (icPulse, icCentred, icTwoPulses, icMode);

  { TWave3D }

  TWave3D = class
  private
    FN: Integer;
    FNodes: TVMobj;
    FU, FUold: TVMobj;
    FDt, FT: Double;
    FSteps: Integer;
    FInitial: TInitial3D;
  public
    { DtFactor scales the time step: dt = DtFactor * 3/N^2. }
    constructor Create(N: Integer; DtFactor: Double = 1);
    procedure Initialise(Initial: TInitial3D);
    { Count leapfrog steps; returns the microseconds they took. }
    function Step(Count: Integer = 1): Int64;
    { The plane x, y or z = Position (Axis 0, 1, 2) at (m+1) x (m+1) equal
      steps. Columns run along the first of the two remaining axes and
      rows along the second (x = const: columns y, rows z; y = const:
      columns x, rows z; z = const: columns x, rows y). }
    function Slice(Axis: Integer; Position: Double; m: Integer): TVMobj;
    { largest |u| on the grid }
    function MaxAbs: Double;
    { for icMode: largest |u - exact| on the grid at the present time }
    function ModeError: Double;
    property N: Integer read FN;
    property Nodes: TVMobj read FNodes;
    property U: TVMobj read FU;
    property Dt: Double read FDt;
    property T: Double read FT;
    property Steps: Integer read FSteps;
    property Initial: TInitial3D read FInitial;
  end;

function InitialShape(Initial: TInitial3D; x, y, z: Double): Double;

implementation

const
  PulseSharpness = 40.0;
  PulseOffset = 0.4;

function InitialShape(Initial: TInitial3D; x, y, z: Double): Double;
begin
  case Initial of
    icPulse:     Result := Exp(-PulseSharpness*(Sqr(x - PulseOffset) + Sqr(y) + Sqr(z)));
    icCentred:   Result := Exp(-PulseSharpness*(Sqr(x) + Sqr(y) + Sqr(z)));
    icTwoPulses: Result := Exp(-PulseSharpness*(Sqr(x - PulseOffset) + Sqr(y) + Sqr(z)))
                         + Exp(-PulseSharpness*(Sqr(x + PulseOffset) + Sqr(y) + Sqr(z)));
  else
    Result := Sin(Pi*x)*Sin(2*Pi*y)*Sin(3*Pi*z);
  end;
end;

{ TWave3D }

constructor TWave3D.Create(N: Integer; DtFactor: Double);
var
  Cheb: TCheb;
  rN: Double;
begin
  inherited Create;
  Assert(N >= 4, 'TWave3D.Create : N must be at least 4');
  FN := N;
  rN := N;
  FDt := DtFactor*3/(rN*rN);
  Cheb := TCheb.Create(N);
  try
    FNodes := CopyObj(Cheb.X);
  finally
    Cheb.Free;
  end;
  Initialise(icPulse);
end;

procedure TWave3D.Initialise(Initial: TInitial3D);
var
  np, i, j, k, q: Integer;
  L: TVMobj;
  PU, PO, PL: PDouble;
begin
  FInitial := Initial;
  FT := 0;
  FSteps := 0;
  np := FN + 1;
  FU := TVMobj.Create(np*np, np);        // zero, so the faces are
  PU := FU.DataPtr;
  for i := 1 to FN - 1 do
    for j := 1 to FN - 1 do
      for k := 1 to FN - 1 do
        PU[(i*np + j)*np + k] := InitialShape(Initial, FNodes.Element[i, 0], FNodes.Element[j, 0], FNodes.Element[k, 0]);
  //u(-dt) for a start from rest
  L := ChebLaplacianDCT(FU, FN);
  FUold := CopyObj(FU);
  PO := FUold.DataPtr; PL := L.DataPtr;
  for i := 1 to FN - 1 do
    for j := 1 to FN - 1 do
      for k := 1 to FN - 1 do begin
        q := (i*np + j)*np + k;
        PO[q] := PU[q] + 0.5*FDt*FDt*PL[q];
      end;
end;

function TWave3D.Step(Count: Integer): Int64;
var
  np, s, i, j, k, q: Integer;
  L, Swap: TVMobj;
  PU, PO, PL: PDouble;
  dt2: Double;
begin
  np := FN + 1;
  dt2 := FDt*FDt;
  Profiler.Start;
  for s := 1 to Count do begin
    L := ChebLaplacianDCT(FU, FN);
    PU := FU.DataPtr; PO := FUold.DataPtr; PL := L.DataPtr;
    //the new values go where the oldest were; the faces stay zero
    for i := 1 to FN - 1 do
      for j := 1 to FN - 1 do begin
        q := (i*np + j)*np;
        for k := 1 to FN - 1 do
          PO[q + k] := 2*PU[q + k] - PO[q + k] + dt2*PL[q + k];
      end;
    Swap := FU; FU := FUold; FUold := Swap;
    Inc(FSteps);
    FT := FSteps*FDt;
  end;
  Result := Profiler.Stop;
end;

function TWave3D.Slice(Axis: Integer; Position: Double; m: Integer): TVMobj;
var
  Pts, One, R: TVMobj;
  i: Integer;
begin
  Pts := TVMobj.Create(1, m + 1);
  for i := 0 to m do Pts.Element[0, i] := -1 + 2.0*i/m;
  Pts.Element[0, m] := 1;
  One := TVMobj.Create(1, 1);
  One.Element[0, 0] := Position;
  case Axis of
    0: R := BaryLag3D(FU, FNodes, FNodes, FNodes, One, Pts, Pts);    // rows y, columns z
    1: R := BaryLag3D(FU, FNodes, FNodes, FNodes, Pts, One, Pts);    // rows x, columns z
  else
    R := Reshape(BaryLag3D(FU, FNodes, FNodes, FNodes, Pts, Pts, One), m + 1, m + 1);   // rows x, columns y
  end;
  //the earlier axis goes along the columns, which is the plot's x
  Result := R.Transpose;
end;

function TWave3D.MaxAbs: Double;
var
  q: Integer;
  PU: PDouble;
begin
  PU := FU.DataPtr;
  Result := 0;
  for q := 0 to FU.Rows*FU.Cols - 1 do Result := Max(Result, Abs(PU[q]));
end;

function TWave3D.ModeError: Double;
var
  np, i, j, k: Integer;
  PU: PDouble;
  c: Double;
begin
  np := FN + 1;
  PU := FU.DataPtr;
  c := Cos(Pi*Sqrt(14.0)*FT);
  Result := 0;
  for i := 0 to FN do
    for j := 0 to FN do
      for k := 0 to FN do
        Result := Max(Result, Abs(PU[(i*np + j)*np + k]
          - c*InitialShape(icMode, FNodes.Element[i, 0], FNodes.Element[j, 0], FNodes.Element[k, 0])));
end;

end.
