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

     TRIANGLES. With Triangles each cell is two TFace_T3V1 (three-node
     triangles) instead. On a square grid cut this way the assembled
     equations are exactly the five-point finite difference ones (the
     diagonal's two contributions cancel), so the potential and the
     charge should be uweaklapmodel's SolveFD.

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
{ Triangles: two TFace_T3V1 a cell, cut along the diagonal from its lower
  left to its upper right corner, in place of one TFace_Q4V1 }
function SolveFEM4(N: Integer; HalfSep, HalfWidth: Double;
  Triangles: Boolean; out Times: TFemTimes): TCapacitor;

implementation

uses
  hirestimer, CXS.FEMLAP.Assembly, CXS.FEMLAP.Element,
  CXS.FEMLAP.Face_Q4V1, CXS.FEMLAP.Face_T3V1;

function SolveFEM4(N: Integer; HalfSep, HalfWidth: Double;
  Triangles: Boolean; out Times: TFemTimes): TCapacitor;
var
  Dx: Double;
  K0, K1, PYTop, PYBot, NPX, NNodes, MSize, Cnt, IX, IY, J, K, Id, Pass: Integer;
  IsFixed: TBooleanArray;
  Known: TDoubleArray;
  OldToNew, R1, C1: TIntegerArray;
  V1, UAll, React: TDoubleArray;
  NodeId: array of Integer;
  Elem: TElement;
  NE, PerCell, T: Integer;
  Assembly: TAssembly;
  Ke, Fe, Fg, Ug: TVMobj;
  Kg: TVMSparseMtx;
  T0: Double;
  S: Double;

  { element Which of cell (CX, CY): the quadrilateral, or triangle 0
    (corners 0, 1, 2) or 1 (corners 0, 2, 3) }
  procedure SetCell(CX, CY, Which: Integer);
  const
    OX: array[0..3] of Integer = (0, 1, 1, 0);     { anticlockwise from }
    OY: array[0..3] of Integer = (0, 0, 1, 1);     { the lower left     }
  var
    Q, C: Integer;
  begin
    for Q := 0 to NE - 1 do begin
      if Triangles and (Q > 0) then C := Q + Which else C := Q;
      NodeId[Q] := (CY + OY[C]) * N + CX + OX[C];
      Elem.NodeId[Q] := NodeId[Q];
      Elem.CoordX[Q] := -1 + (CX + OX[C]) * Dx;
      Elem.CoordY[Q] := -1 + (CY + OY[C]) * Dx;
      Elem.CoordZ[Q] := 0;
    end;
    Elem.Calc;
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

  if Triangles then begin
    Elem := TFace_T3V1.Create;
    NE := 3;
    PerCell := 2;
  end
  else begin
    Elem := TFace_Q4V1.Create;
    NE := 4;
    PerCell := 1;
  end;
  SetLength(NodeId, NE);
  Assembly := TAssembly.Create;
  try
    T0 := HighResTimer.MilliSeconds;
    SetLength(R1, (N - 1) * (N - 1) * PerCell * NE * NE);
    SetLength(C1, Length(R1));
    SetLength(V1, Length(R1));
    Fg := TVMobj.Create(MSize, 1);
    Cnt := 0;
    for IY := 0 to N - 2 do
      for IX := 0 to N - 2 do
        for T := 0 to PerCell - 1 do begin
          SetCell(IX, IY, T);
          Ke := Elem.K;
          Fe := Elem.b;
          Assembly.Add(Ke, Fe, Fg, R1, C1, V1, Cnt, NE, NodeId, MSize, IsFixed,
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
        for IX := K0 - 1 to K1 do
          for T := 0 to PerCell - 1 do begin
            SetCell(IX, IY, T);
            Ke := Elem.K;
            for J := 0 to NE - 1 do
              if IsFixed[NodeId[J]] and (Known[NodeId[J]] <> 0) then begin
                S := 0;
                for Cnt := 0 to NE - 1 do
                  S := S + Ke[J, Cnt] * UAll[NodeId[Cnt]];
                React[NodeId[J]] := React[NodeId[J]] + S;
              end;
          end;
    end;
  finally
    Assembly.Free;
    Elem.Free;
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
