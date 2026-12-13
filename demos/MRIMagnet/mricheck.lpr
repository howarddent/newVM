program mricheck;

{ Console checks of umrimodel.pas against the exact field. Build:
    fpc -O2 -Fu../.. -Fi../.. -Fu../Helmholtz
      -Fu"../../Delphi OOFEM/FEM4/Development/Source/*" -FUlib mricheck.lpr }

{$mode delphi}{$H+}
{$I ../../newVMConfig.inc}

uses
  {$IFDEF UNIX} cthreads, {$ENDIF}
  SysUtils, Math, cblas, newVM, umrimodel;

procedure Run(Shielded: Boolean; Thick: Double; Order, Layers: Integer; Outer: Double);
const
  PR: array[0..7] of Double = (0, 0.15, 0, 1.0, 0, 3.0, 2.0, 5.0);
  PZ: array[0..7] of Double = (0, 0.5, 1.0, 0, 3.0, 0, 2.0, 5.0);
var
  M: TMRIMagnet;
  I: Integer;
  BR, BZ, ER, EZ, E, D, Worst: Double;
  S: string;
begin
  M := TMRIMagnet.Create(0.6, 1.5, Thick, 3.0, Shielded, 2.0, Order, Layers, Outer);
  try
    Worst := 0;
    S := '';
    for I := 0 to High(PR) do begin
      M.FieldAt(PR[I], PZ[I], BR, BZ);
      M.ExactField(PR[I], PZ[I], ER, EZ);
      E := Hypot(BR - ER, BZ - EZ) / Hypot(ER, EZ);
      Worst := Max(Worst, E);
      S := S + Format(' %.1e', [E]);
    end;
    WriteLn(Format('shield %d thick %.3f order %2d layers %d outer %3.0f: %6d unknowns, %5.0f ms; centre exact %.6f T; rel err%s',
      [Ord(Shielded), Thick, Order, Layers, Outer, M.Unknowns,
       M.MeshMs + M.AssembleMs + M.SolveMs, M.ExactCentre, S]));
    Write('   0.5 mT reach along the axis / at 45 deg / across: ');
    for I := 0 to 2 do begin
      D := M.Reach(0.5e-3, I * Pi / 4);
      E := M.Reach(0.5e-3, I * Pi / 4, True);
      Write(Format('%.4f (exact %.4f)  ', [D, E]));
    end;
    WriteLn;
    WriteLn(Format('   moment %.4g A m2, ampere-turns %.4g, J %.4g A/mm2, peak %.3f T at r %.3f z %.3f, energy %.3f MJ',
      [M.Moment, M.AmpereTurns(0), M.Windings[0].J * 1e-6, M.PeakB, M.PeakR,
       M.PeakZ, M.Energy * 1e-6]));
  finally
    M.Free;
  end;
end;

var
  P: Integer;
begin
  {$IFDEF HAVE_BLAS} InitializeCBLAS; {$ENDIF}
  for P := 2 to 5 do Run(False, 0.05, 2 * P, 2, 30);
  Run(False, 0.05, 8, 0, 30);
  Run(False, 0.05, 8, 2, 60);
  Run(False, 0.025, 8, 2, 30);
  Run(False, 0.1, 8, 2, 30);
  for P := 3 to 5 do Run(True, 0.05, 2 * P, 2, 30);
end.
