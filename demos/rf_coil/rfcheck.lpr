program rfcheck;

{ Console checks of urfcoilmodel.pas (any argument adds the table of
  element orders and polygon sides). Build:
    fpc -O2 -Fu../.. -Fi../.. -Fu"../../Delphi OOFEM/FEM4/Development/Source/*"
      -FUlib rfcheck.lpr }

{$mode delphi}{$H+}
{$I ../../newVMConfig.inc}

uses
  {$IFDEF UNIX} cthreads, {$ENDIF}
  SysUtils, Math, cblas, newVM, urfcoilmodel;

procedure Show(const Name: string; const P: TRFCoilParams);
var
  C: TRFCoil;
begin
  C := TRFCoil.Create(P);
  try
    WriteLn(Format('%-22s n=%6d  L=%.4f nH (ext %.4f)  R=%.3f mOhm  S=%.3f  I=%.5f %.5f  Cf=%.4f Ce=%.4f pF  Q=%.1f  %.0f ms',
      [Name, C.Unknowns, C.L * 1e9, C.Lext * 1e9, C.Rac * 1e3, C.Squares,
       C.TurnCurrent[0], C.TurnCurrent[High(C.TurnCurrent)], C.Cfloat * 1e12,
       C.Cearth * 1e12, C.Q, C.MeshMs + C.SolveMs]));
  finally
    C.Free;
  end;
end;

var
  P, P2: TRFCoilParams;
  C, C2: TRFCoil;
  O, S, K: Integer;
  Rm, Aw, D, La, Lb: Double;
begin
  {$IFDEF HAVE_BLAS}
  InitializeCBLAS;
  {$ENDIF}
  WriteLn('--- default coil: order and sides');
  if ParamCount > 0 then
  for S := 0 to 2 do
    for O := 0 to 2 do begin
      P := DefaultCoil;
      P.Sides := 4 shl S;
      P.Order := 4 + 2 * O;
      Show(Format('sides %d order %d', [P.Sides, P.Order]), P);
    end;
  P := DefaultCoil;  P.EqualArea := False;
  Show('inscribed polygon 8', P);
  P.Sides := 16;
  Show('inscribed polygon 16', P);
  WriteLn('--- boundary distance');
  for K := 0 to 2 do begin
    P := DefaultCoil;
    P.OuterFactor := 100 * (1 shl K);
    Show(Format('outer x%d', [Round(P.OuterFactor)]), P);
  end;
  WriteLn('--- thin ring, a/R = 0.02');
  P := DefaultCoil;
  P.Turns := 1;  P.WireDia := 0.2;  P.InnerDia := 9.8;  P.Pitch := 1;
  C := TRFCoil.Create(P);
  Rm := 5e-3;  Aw := 0.1e-3;
  WriteLn(Format('L ext %.5f nH, formula %.5f; C %.5f pF, formula %.5f; squares %.3f, R/a %.3f',
    [C.Lext * 1e9, Mu0 * Rm * (Ln(8 * Rm / Aw) - 2) * 1e9, C.CMat[0][0] * 1e12,
     4 * Pi * Pi * Eps0 * Rm / Ln(8 * Rm / Aw) * 1e12, C.Squares, Rm / Aw]));
  C.Free;
  WriteLn('--- two thin rings 10 mm apart: mutual inductance');
  P.Turns := 2;  P.Pitch := 10;
  C := TRFCoil.Create(P);
  WriteLn(Format('M %.6f nH, Maxwell %.6f', [C.LMat[0][1] * 1e9,
    FilamentMutual(Rm, Rm, 10e-3) * 1e9]));
  C.Free;
  WriteLn('--- centre field of the default coil, uT/A, against filaments');
  P := DefaultCoil;
  C := TRFCoil.Create(P);
  D := 0;
  Rm := C.MeanRad * 1e-3;
  for K := 0 to P.Turns - 1 do
    D := D + 0.5 * Mu0 * Rm * Rm / Power(Rm * Rm + Sqr((K - 1.5) * P.Pitch * 1e-3), 1.5);
  WriteLn(Format('FEM %.2f, filaments %.2f', [C.BCentre * 1e6, D * 1e6]));
  WriteLn(Format('thin-wire L %.3f nH, Wheeler %.3f nH', [ThinWireInductance(P) * 1e9,
    WheelerInductance(P) * 1e9]));
  WriteLn('--- Wheeler''s incremental inductance rule: R = (Rs/mu0) dL/dn');
  La := C.Lext;
  P2 := P;
  P2.EqualArea := True;
  D := 0.004;
  P2.WireDia := P.WireDia - 2 * D;
  P2.InnerDia := P.InnerDia + 2 * D;
  C2 := TRFCoil.Create(P2);
  Lb := C2.Lext;
  WriteLn(Format('surface integral %.4f squares, rule %.4f squares',
    [C.Squares, (Lb - La) / (D * 1e-3) / Mu0]));
  C2.Free;
  C.Free;
end.
