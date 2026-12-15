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

program rfboardcheck;

{ Console checks of urfboardmodel.pas. Build:
  fpc -O2 -Fu../.. -Fi../.. -Fu"../../Delphi OOFEM/FEM4/Development/Source/*" -FUlib rfboardcheck.lpr }

{$mode delphi}

uses
  {$IFDEF UNIX}cthreads,{$ENDIF} SysUtils, Math, cblas, urfcoilmodel, urfboardmodel;

var
  P: TRFBoardParams;
  B: TRFBoard;
  G: TCPWGeom;
  C0, Z, Za, M, Ma, Area, H: Double;
  U, E, K, Ord: Integer;
  ZP: TCx;
begin
  InitializeCBLAS;
  SetExceptionMask([exInvalidOp, exDenormalized, exZeroDivide, exOverflow, exUnderflow, exPrecision]);
  { a coplanar line in air, thin copper: conformal mapping is exact }
  Writeln('Coplanar line in air, strip 2, gaps 1, ground to 20 mm, copper 2 um');
  for Ord := 4 to 8 do if not Odd(Ord) then begin
    G.XS := 1;  G.XG := 2;  G.XB := 20;  G.XD := 20;  G.Y0 := 0;  G.Y1 := 0.002;
    G.Thick := 1.6;  G.Back := False;  G.YB0 := -1.7;  G.YB1 := -1.6;
    G.XO := 400;  G.H0 := 0.004;
    C0 := SolveCPW(G, 1, Ord, U, E);
    Z := 1 / (299792458.0 * C0);
    Za := CoplanarZ0(1, 2, 20, 1);
    Writeln(Format('  order %d: %d elements, %d unknowns, Z0 %.3f ohm, mapping %.3f', [Ord, E, U, Z, Za]));
  end;
  P := DefaultBoard;
  for K := 0 to 2 do begin
    P := DefaultBoard;
    if K = 1 then P.Coil.Order := 8;
    if K = 2 then P.BackCopper := True;
    B := TRFBoard.Create(P);
    Writeln(Format('Board %d: order %d, back copper %s', [K, P.Coil.Order, BoolToStr(P.BackCopper, True)]));
    Writeln(Format('  line: Z0 %.2f ohm, eps eff %.3f, C %.2f pF/m, L %.1f nH/m, R %.3f ohm/m, G %.3e S/m; %d unknowns, %.0f ms',
      [B.Line.Z0, B.Line.EpsEff, B.Line.C * 1e12, B.Line.LPerM * 1e9, B.Line.RPerM, B.Line.GPerM, B.Line.Unknowns, B.Line.SolveMs]));
    Writeln(Format('  coil alone L %.3f nH R %.2f mOhm; image M %.3f nH; legs %.3f nH; total %.3f nH',
      [B.Coil.L * 1e9, B.Coil.Rac * 1e3, B.MImage * 1e9, B.LLegs * 1e9, B.LTotal * 1e9]));
    Writeln(Format('  R plane %.2f mOhm, legs %.2f, total %.2f; Q %.1f', [B.RPlane * 1e3, B.RLegs * 1e3, B.RTotal * 1e3, B.Q]));
    Writeln(Format('  C self %.4f pF (free, same formula %.4f; coil unit %.4f); self-res %.3f GHz',
      [B.CSelf * 1e12, B.CSelfFree * 1e12, B.Coil.Cearth * 1e12, B.Fsrf * 1e-9]));
    Writeln(Format('  strip %.2f mm: C %.3f pF, L %.3f nH; port resonance %.3f GHz; images %.0f ms',
      [B.StripLen, B.CLine * 1e12, B.LLine * 1e9, B.FRes * 1e-9, B.ImageMs]));
    ZP := B.PortZ(98e6);
    Writeln(Format('  Z port at 98 MHz: %.4f + j %.3f ohm; |S11| %.4f; tune %.2f pF',
      [ZP.Re, ZP.Im, CxAbs(B.Reflection(98e6)), B.TuneCap(98e6) * 1e12]));
    B.Free;
  end;
  { far from the plane the image is a dipole: M = -mu0 m^2 / (4 pi d^3) }
  Writeln('Image far away against two dipoles');
  for K := 0 to 1 do begin
    P := DefaultBoard;
    P.BoardSize := 200;
    P.Clearance := 20 + 20 * K;
    B := TRFBoard.Create(P);
    H := 2 * B.AxisHeight * 1e-3;
    Area := P.Coil.Turns * Pi * Sqr(B.Coil.MeanRad * 1e-3);
    M := B.MImage;
    Ma := -4e-7 * Pi * Sqr(Area) / (4 * Pi * H * H * H);
    Writeln(Format('  clearance %.0f mm: M %.5e nH, dipoles %.5e nH (effective area ratio %.4f)',
      [P.Clearance, M * 1e9, Ma * 1e9, Sqrt(M / Ma)]));
    B.Free;
  end;
end.
