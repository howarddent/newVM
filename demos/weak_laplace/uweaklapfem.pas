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

unit uweaklapfem;

{*******************************************************************************

     The capacitor of uweaklapmodel.pas solved with the FEM4 library
     (Delphi OOFEM/FEM4, units CXS.FEMLAP.*) and a sparse direct solve,
     as that library's own examples do it:

       - one TFace_Q4V1 (four-node quadrilateral, one unknown a node) a
         grid cell, its stiffness matrix from the element's Calc;
       - TAssembly.Add, the overload that eliminates the fixed nodes
         (walls 0, plates +-1) as it assembles, into row/column/value
         triplets;
       - TripletsToSparse, then PardisoSolve as symmetric positive
         definite (newVMsparse.pas).

     Bilinear quadrilaterals on a square grid are the hats of the
     standard Galerkin method, so the potential should be that method's.
     One difference: here the plate's potential is simply imposed at its
     nodes, and the charge comes afterwards as the reaction K u at each
     plate node (a point charge a node), where uweaklapmodel's
     SolveGalerkin carries the charge as an unknown line density of
     hats, whose end hats reach one cell beyond the plate. SolveGalerkin's
     Lumped option takes the charge the same way as here, for checking.

     Sigma returned is the node's charge over the grid step.

*******************************************************************************}

{$mode delphi}{$H+}

interface

uses
  SysUtils, newVM, newVMsparse, uweaklapmodel;

type
  TFemTimes = record
    AssembleMs, SolveMs: Double;
    Unknowns, NonZeros: Integer;
  end;

{ N nodes a side on -1 .. 1; plates at y = +-HalfSep, |x| <= HalfWidth }
function SolveFEM4(N: Integer; HalfSep, HalfWidth: Double;
  out Times: TFemTimes): TCapacitor;

implementation

uses
  hirestimer, CXS.FEMLAP.Assembly, CXS.FEMLAP.Face_Q4V1;

function SolveFEM4(N: Integer; HalfSep, HalfWidth: Double;
  out Times: TFemTimes): TCapacitor;
var
  Dx: Double;
  K0, K1, PYTop, PYBot, NPX, NNodes, MSize, Cnt, IX, IY, J, K, Id, Pass: Integer;
  IsFixed: TBooleanArray;
  Known: TDoubleArray;
  OldToNew, R1, C1: TIntegerArray;
  V1, UAll, React: TDoubleArray;
  NodeId: array[0..3] of Integer;
  Quad: TFace_Q4V1;
  Assembly: TAssembly;
  Ke, Fe, Fg, Ug: TVMobj;
  Kg: TVMSparseMtx;
  T0: Double;
  S: Double;

  procedure SetCell(CX, CY: Integer);
  const
    OX: array[0..3] of Integer = (0, 1, 1, 0);     { anticlockwise from }
    OY: array[0..3] of Integer = (0, 0, 1, 1);     { the lower left     }
  var
    Q: Integer;
  begin
    for Q := 0 to 3 do begin
      NodeId[Q] := (CY + OY[Q]) * N + CX + OX[Q];
      Quad.NodeId[Q] := NodeId[Q];
      Quad.CoordX[Q] := -1 + (CX + OX[Q]) * Dx;
      Quad.CoordY[Q] := -1 + (CY + OY[Q]) * Dx;
      Quad.CoordZ[Q] := 0;
    end;
    Quad.Calc;
  end;

begin
  Dx := 2 / (N - 1);
  NNodes := N * N;
  K0 := Round((1 - HalfWidth) / Dx);
  K1 := Round((1 + HalfWidth) / Dx);
  PYTop := Round((1 + HalfSep) / Dx);
  PYBot := Round((1 - HalfSep) / Dx);
  NPX := K1 - K0 + 1;

  SetLength(IsFixed, NNodes);
  SetLength(Known, NNodes);
  SetLength(OldToNew, NNodes);
  MSize := 0;
  for IY := 0 to N - 1 do
    for IX := 0 to N - 1 do begin
      Id := IY * N + IX;
      Known[Id] := 0;
      IsFixed[Id] := (IX = 0) or (IX = N - 1) or (IY = 0) or (IY = N - 1);
      if (IX >= K0) and (IX <= K1) then
        if IY = PYTop then begin
          IsFixed[Id] := True;
          Known[Id] := 1;
        end
        else if IY = PYBot then begin
          IsFixed[Id] := True;
          Known[Id] := -1;
        end;
      if IsFixed[Id] then
        OldToNew[Id] := -1
      else begin
        OldToNew[Id] := MSize;
        Inc(MSize);
      end;
    end;

  Quad := TFace_Q4V1.Create;
  Assembly := TAssembly.Create;
  try
    T0 := HighResTimer.MilliSeconds;
    SetLength(R1, (N - 1) * (N - 1) * 16);
    SetLength(C1, Length(R1));
    SetLength(V1, Length(R1));
    Fg := TVMobj.Create(MSize, 1);
    Cnt := 0;
    for IY := 0 to N - 2 do
      for IX := 0 to N - 2 do begin
        SetCell(IX, IY);
        Ke := Quad.K;
        Fe := Quad.b;
        Assembly.Add(Ke, Fe, Fg, R1, C1, V1, Cnt, 4, NodeId, MSize, IsFixed,
          Known, OldToNew);
      end;
    SetLength(R1, Cnt);
    SetLength(C1, Cnt);
    SetLength(V1, Cnt);
    Kg := TripletsToSparse(MSize, MSize, R1, C1, V1);
    Times.AssembleMs := HighResTimer.MilliSeconds - T0;
    Times.Unknowns := MSize;
    Times.NonZeros := Kg.NonZeros;

    T0 := HighResTimer.MilliSeconds;
    Ug := PardisoSolve(Kg, Fg, True);
    Times.SolveMs := HighResTimer.MilliSeconds - T0;

    SetLength(UAll, NNodes);
    for Id := 0 to NNodes - 1 do
      if IsFixed[Id] then UAll[Id] := Known[Id]
      else UAll[Id] := Ug[OldToNew[Id], 0];

    { the charge on each plate node: the reaction K u there, summed over
      the cells that touch the plate's row }
    SetLength(React, NNodes);
    for Pass := 0 to 1 do begin
      if Pass = 0 then K := PYTop else K := PYBot;
      for IY := K - 1 to K do
        for IX := K0 - 1 to K1 do begin
          SetCell(IX, IY);
          Ke := Quad.K;
          for J := 0 to 3 do
            if IsFixed[NodeId[J]] and (Known[NodeId[J]] <> 0) then begin
              S := 0;
              for Cnt := 0 to 3 do
                S := S + Ke[J, Cnt] * UAll[NodeId[Cnt]];
              React[NodeId[J]] := React[NodeId[J]] + S;
            end;
        end;
    end;
  finally
    Assembly.Free;
    Quad.Free;
  end;

  Result.Unknowns := MSize;
  Result.U := TVMobj.Create(N, N);
  for IY := 0 to N - 1 do
    for IX := 0 to N - 1 do
      Result.U[IY, IX] := UAll[IY * N + IX];
  Result.SigmaTop := TVMobj.Create(1, NPX);
  Result.SigmaBot := TVMobj.Create(1, NPX);
  Result.PlateX := TVMobj.Create(1, NPX);
  Result.QTop := 0;
  Result.QBot := 0;
  for K := 0 to NPX - 1 do begin
    Result.PlateX[0, K] := -1 + (K0 + K) * Dx;
    Result.SigmaTop[0, K] := React[PYTop * N + K0 + K] / Dx;
    Result.SigmaBot[0, K] := React[PYBot * N + K0 + K] / Dx;
    Result.QTop := Result.QTop + React[PYTop * N + K0 + K];
    Result.QBot := Result.QBot + React[PYBot * N + K0 + K];
  end;
end;

end.
