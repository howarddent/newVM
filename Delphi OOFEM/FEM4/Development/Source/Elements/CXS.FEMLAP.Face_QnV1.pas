unit CXS.FEMLAP.Face_QnV1;

// Spectral quadrangle face element: order P, (P+1)^2 nodes, 1 unknown
// per node.
//
// The nodes are the tensor product of the P+1 Gauss-Lobatto-Legendre
// points in xi and in eta, and the integrals are done by Gauss-Lobatto
// quadrature on those same points. So the mass matrix is diagonal, and
// the stiffness matrix is exact for a rectangle or parallelogram (for
// any other quadrangle it has the quadrature's error, which falls
// spectrally with P).
//
// Local node a = j * (P+1) + i, i along xi and j along eta:
//
//                 eta
//                 |
//   P(P+1) *------|------* (P+1)^2 - 1        corner 3 ... corner 2
//          |      |      |
//          |      +--------> xi
//          |             |
//        0 *-------------* P                  corner 0 ... corner 1
//
// The geometry is the straight-sided quadrangle through the four corner
// nodes (bilinear map); only their coordinates are used by Calc.
// SetCorners sets them and places every other node, so that CoordX/Y
// can then be read to build a mesh. Order 1 is the 4-node quadrangle
// with its mass lumped.
//
// A coefficient that varies over the element (an axisymmetric problem's
// powers of r, say) is given at the nodes: SetNodeConductivity before
// Calc multiplies Conductivity by those values, one per node, in the
// quadrature (the element is reused across a mesh, so set it for every
// element or ClearNodeConductivity). SetSourceOnFace has an overload
// taking the source at the nodes in the same way.
//
// As with the other elements: set the nodes, call Calc, then add any
// sources, and read K, M and b. The default order is DefaultOrder; set
// Order (or use CreateOrder) to change it, before setting any node.

{$mode delphi}{$H+}

interface

uses SysUtils, newVM,
  CXS.FEMLAP.Exceptions,
  CXS.FEMLAP.Node, CXS.FEMLAP.Element_Face, CXS.FEMLAP.Edge_B2V1;

const
  DefaultOrder = 6;

type
  TArrayOfDouble = array of Double;

type TFace_QnV1 = class(TElement_Face)
  private
    FOrder : Integer;
    FN1 : Integer;                     // nodes a side, P + 1
    FXi, FW : TArrayOfDouble;          // reference points and weights
    FD : array of TArrayOfDouble;      // FD[q][i] = d(phi_i)/d(xi) at xi_q
    FDetJ : TArrayOfDouble;            // Jacobian determinant at each node
    FNodeCond : TArrayOfDouble;        // conductivity factor at each node
    FVarCond : Boolean;
    function GetDeriv(q, i : Integer) : Double;
    procedure SetOrder(const Value : Integer);
    procedure SetReference;
    procedure SetDiffusionTerm;
    procedure SetTransientTerm;
    function GetXi(Index : Integer) : Double;
    function GetWeight(Index : Integer) : Double;
    // d(x,y)/d(xi,eta) of the bilinear map at (xi, eta)
    procedure MapDeriv(xi, eta : Double; out xxi, xeta, yxi, yeta : Double);
  public
    constructor Create; override;
    constructor CreateOrder(AOrder : Integer);
    destructor Destroy; override;

    procedure CalcGeoProperties; override;
    procedure Calc; override;
    procedure ReCalcD; override;
    procedure Integrate; override;

    (*
    Description:
      Set the four corners (anticlockwise) and place every node.
    *)
    procedure SetCorners(x0, y0, x1, y1, x2, y2, x3, y3 : Double);

    (*
    Description:
      Local index of corner c (0..3, anticlockwise from xi = eta = -1).
    *)
    function CornerNode(c : Integer) : Integer;

    (*
    Description:
      Local index of node i (0..Order) along edge EIndex: 0 eta = -1,
      1 xi = 1, 2 eta = 1, 3 xi = -1, each in the anticlockwise sense.
    *)
    function EdgeNode(EIndex, i : Integer) : Integer;

    (*
    Description:
      Set source on node.
    *)
    procedure SetSourceOnNode(NIndex : Integer; vn: Double);

    (*
    Description:
      Set source on edge - flux ve per unit length, as the other face
      elements do.
    *)
    procedure SetSourceOnEdge(EIndex : Integer; ve: Double);

    (*
    Description:
      Set source on face - generation, vf per unit area.
    *)
    procedure SetSourceOnFace(vf : Double); overload;

    (*
    Description:
      Set source on face - generation given at each node (NbNodes values).
    *)
    procedure SetSourceOnFace(const vf : array of Double); overload;

    (*
    Description:
      A factor on Conductivity at each node (NbNodes values), for the
      next Calc and until cleared.
    *)
    procedure SetNodeConductivity(const Values : array of Double);
    procedure ClearNodeConductivity;

    property Order : Integer read FOrder write SetOrder;
    // the Gauss-Lobatto-Legendre points on -1 .. 1 and their weights
    property Xi[Index : Integer] : Double read GetXi;
    property Weight[Index : Integer] : Double read GetWeight;
    // d(phi_i)/d(xi) at xi_q: the one-dimensional differentiation matrix
    property Deriv[q, i : Integer] : Double read GetDeriv;

end;

implementation

{ TFace_QnV1 }

// Legendre P_n and its derivative
procedure Legendre(n : Integer; x : Double; out p, dp : Double);
var
  k : Integer;
  p0, p1 : Double;
begin
  p0 := 1;
  p := x;
  for k := 2 to n do
  begin
    p1 := ((2 * k - 1) * x * p - (k - 1) * p0) / k;
    p0 := p;
    p := p1;
  end;
  if Abs(x) = 1 then
    dp := x * n * (n + 1) / 2
  else
    dp := n * (p0 - x * p) / (1 - x * x);
end;

constructor TFace_QnV1.Create;
var
  i : Integer;
begin

  inherited;

  FNbEdges := 4;
  SetLength(FEdges, FNbEdges);
  for i := 0 to FNbEdges - 1 do
    FEdges[i] := TEdge_B2V1.Create;

  Thickness := 1;

  FOrder := 0;
  SetOrder(DefaultOrder);

end;

constructor TFace_QnV1.CreateOrder(AOrder : Integer);
begin
  Create;
  SetOrder(AOrder);
end;

destructor TFace_QnV1.Destroy;
var
  i : Integer;
begin

  for i := 0 to FNbEdges - 1 do
    FEdges[i].Free;

  inherited;

end;

procedure TFace_QnV1.SetOrder(const Value : Integer);
var
  e : ELibException;
begin

  if Value = FOrder then Exit;

  if (Value < 1) or (Value > 30) then
  begin
    e := ELibException.Create('Error: Order out of bounds [1 - 30].');
    e.Error := erIndexOutOfBounds;
    Raise e;
  end;

  FOrder := Value;
  FN1 := FOrder + 1;
  FNbNodes := FN1 * FN1;

  SetLength(FNodeIds, FNbNodes);
  SetLength(FNodes, FNbNodes);
  SetLength(FDetJ, FNbNodes);
  SetLength(FNodeCond, FNbNodes);
  FVarCond := False;

  Fb := TVMobj.Create(FNbNodes, 1);
  FM := TVMobj.Create(FNbNodes, FNbNodes);
  FK := TVMobj.Create(FNbNodes, FNbNodes);
  FJ := TVMobj.Create(2, 2);

  SetReference;

end;

procedure TFace_QnV1.SetReference;
var
  i, j, it : Integer;
  x, p, dp, d2, s : Double;
  pn : TArrayOfDouble;
begin

  SetLength(FXi, FN1);
  SetLength(FW, FN1);
  SetLength(pn, FN1);

  // The points: the ends and the zeros of P_n', by Newton from the
  // Chebyshev points (P_n'' from Legendre's equation)
  FXi[0] := -1;
  FXi[FOrder] := 1;
  for i := 1 to FOrder - 1 do
  begin
    x := -Cos(Pi * i / FOrder);
    for it := 1 to 60 do
    begin
      Legendre(FOrder, x, p, dp);
      d2 := (2 * x * dp - FOrder * (FOrder + 1) * p) / (1 - x * x);
      s := dp / d2;
      x := x - s;
      if Abs(s) < 1E-15 then Break;
    end;
    FXi[i] := x;
  end;

  for i := 0 to FOrder do
  begin
    Legendre(FOrder, FXi[i], p, dp);
    pn[i] := p;
    FW[i] := 2 / (FOrder * (FOrder + 1) * p * p);
  end;

  // Differentiation matrix
  SetLength(FD, FN1);
  for i := 0 to FOrder do
  begin
    SetLength(FD[i], FN1);
    for j := 0 to FOrder do
      if i <> j then
        FD[i][j] := pn[i] / (pn[j] * (FXi[i] - FXi[j]))
      else
        FD[i][j] := 0;
  end;
  FD[0][0] := -FOrder * (FOrder + 1) / 4;
  FD[FOrder][FOrder] := FOrder * (FOrder + 1) / 4;

end;

function TFace_QnV1.GetXi(Index : Integer) : Double;
begin
  Result := FXi[Index];
end;

function TFace_QnV1.GetDeriv(q, i : Integer) : Double;
begin
  Result := FD[q][i];
end;

procedure TFace_QnV1.SetNodeConductivity(const Values : array of Double);
var
  i : Integer;
  e : ELibException;
begin
  if Length(Values) <> FNbNodes then
  begin
    e := ELibException.Create('Error: ' + IntToStr(FNbNodes) + ' node values are needed.');
    e.Error := erIndexOutOfBounds;
    Raise e;
  end;
  for i := 0 to FNbNodes - 1 do
    FNodeCond[i] := Values[i];
  FVarCond := True;
end;

procedure TFace_QnV1.ClearNodeConductivity;
begin
  FVarCond := False;
end;

function TFace_QnV1.GetWeight(Index : Integer) : Double;
begin
  Result := FW[Index];
end;

function TFace_QnV1.CornerNode(c : Integer) : Integer;
begin
  case c of
    0: Result := 0;
    1: Result := FOrder;
    2: Result := FNbNodes - 1;
  else
    Result := FOrder * FN1;
  end;
end;

function TFace_QnV1.EdgeNode(EIndex, i : Integer) : Integer;
begin
  case EIndex of
    0: Result := i;
    1: Result := i * FN1 + FOrder;
    2: Result := FOrder * FN1 + FOrder - i;
  else
    Result := (FOrder - i) * FN1;
  end;
end;

procedure TFace_QnV1.MapDeriv(xi, eta : Double; out xxi, xeta, yxi, yeta : Double);
var
  c0, c1, c2, c3 : Integer;
begin
  c0 := CornerNode(0);  c1 := CornerNode(1);
  c2 := CornerNode(2);  c3 := CornerNode(3);
  xxi := 0.25 * ((1 - eta) * (FNodes[c1].x - FNodes[c0].x) + (1 + eta) * (FNodes[c2].x - FNodes[c3].x));
  yxi := 0.25 * ((1 - eta) * (FNodes[c1].y - FNodes[c0].y) + (1 + eta) * (FNodes[c2].y - FNodes[c3].y));
  xeta := 0.25 * ((1 - xi) * (FNodes[c3].x - FNodes[c0].x) + (1 + xi) * (FNodes[c2].x - FNodes[c1].x));
  yeta := 0.25 * ((1 - xi) * (FNodes[c3].y - FNodes[c0].y) + (1 + xi) * (FNodes[c2].y - FNodes[c1].y));
end;

procedure TFace_QnV1.SetCorners(x0, y0, x1, y1, x2, y2, x3, y3 : Double);
var
  i, j, a : Integer;
  n0, n1, n2, n3 : Double;
begin
  for j := 0 to FOrder do
    for i := 0 to FOrder do
    begin
      a := j * FN1 + i;
      n0 := 0.25 * (1 - FXi[i]) * (1 - FXi[j]);
      n1 := 0.25 * (1 + FXi[i]) * (1 - FXi[j]);
      n2 := 0.25 * (1 + FXi[i]) * (1 + FXi[j]);
      n3 := 0.25 * (1 - FXi[i]) * (1 + FXi[j]);
      FNodes[a].x := n0 * x0 + n1 * x1 + n2 * x2 + n3 * x3;
      FNodes[a].y := n0 * y0 + n1 * y1 + n2 * y2 + n3 * y3;
      FNodes[a].z := 0;
    end;
end;

procedure TFace_QnV1.CalcGeoProperties;
var
  i, j : Integer;
  xxi, xeta, yxi, yeta : Double;
begin

  // Edges, between the corners

  for i := 0 to FNbEdges - 1 do
  begin
    FEdges[i].NodeId[0] := CornerNode(i);
    FEdges[i].NodeId[1] := CornerNode((i + 1) mod 4);
    for j := 0 to FEdges[i].NbNodes - 1 do
      FEdges[i].Node[j] := FNodes[FEdges[i].NodeId[j]];
    FEdges[i].CalcGeoProperties;
    FEdges[i].Integrate;
  end;

  // Jacobian determinant at the nodes, and the area

  FArea := 0;
  for j := 0 to FOrder do
    for i := 0 to FOrder do
    begin
      MapDeriv(FXi[i], FXi[j], xxi, xeta, yxi, yeta);
      FDetJ[j * FN1 + i] := xxi * yeta - xeta * yxi;
      FArea := FArea + FW[i] * FW[j] * FDetJ[j * FN1 + i];
    end;

  MapDeriv(0, 0, xxi, xeta, yxi, yeta);
  FJ[0, 0] := xxi;   FJ[0, 1] := yxi;
  FJ[1, 0] := xeta;  FJ[1, 1] := yeta;

end;

procedure TFace_QnV1.Calc;
begin

  inherited;

  // Calculate geometrical properties
  CalcGeoProperties;

  // Diffusion term
  SetDiffusionTerm;

  // Transient term
  if FTransient then SetTransientTerm;

end;

procedure TFace_QnV1.Integrate;
begin
  inherited;

end;

procedure TFace_QnV1.ReCalcD;
begin
  inherited;

end;

procedure TFace_QnV1.SetDiffusionTerm;
var
  qi, qj, i, m, n, cnt : Integer;
  xxi, xeta, yxi, yeta, det, wq, g11, g12, g22, s : Double;
  node : array of Integer;
  axi, aeta : TArrayOfDouble;
  pK : PDouble;
begin

  FK := TVMobj.Create(FNbNodes, FNbNodes);
  pK := FK.DataPtr;

  SetLength(node, 2 * FOrder + 1);
  SetLength(axi, 2 * FOrder + 1);
  SetLength(aeta, 2 * FOrder + 1);

  for qj := 0 to FOrder do
    for qi := 0 to FOrder do
    begin

      MapDeriv(FXi[qi], FXi[qj], xxi, xeta, yxi, yeta);
      det := xxi * yeta - xeta * yxi;
      wq := FW[qi] * FW[qj] * FThickness * FConductivity / det;
      if FVarCond then wq := wq * FNodeCond[qj * FN1 + qi];

      // grad(phi_a) . grad(phi_b) det = g11 a_xi b_xi
      //   + g12 (a_xi b_eta + a_eta b_xi) + g22 a_eta b_eta
      g11 := wq * (yeta * yeta + xeta * xeta);
      g12 := -wq * (yxi * yeta + xxi * xeta);
      g22 := wq * (yxi * yxi + xxi * xxi);

      // The nodes whose function has a gradient at this point: those
      // in its row and in its column
      cnt := 0;
      for i := 0 to FOrder do
      begin
        node[cnt] := qj * FN1 + i;
        axi[cnt] := FD[qi][i];
        if i = qi then aeta[cnt] := FD[qj][qj] else aeta[cnt] := 0;
        Inc(cnt);
      end;
      for i := 0 to FOrder do
        if i <> qj then
        begin
          node[cnt] := i * FN1 + qi;
          axi[cnt] := 0;
          aeta[cnt] := FD[qj][i];
          Inc(cnt);
        end;

      for m := 0 to cnt - 1 do
        for n := 0 to cnt - 1 do
        begin
          s := g11 * axi[m] * axi[n] + g12 * (axi[m] * aeta[n] + aeta[m] * axi[n])
            + g22 * aeta[m] * aeta[n];
          PDouble(PByte(pK) + (node[m] * FNbNodes + node[n]) * SizeOf(Double))^ :=
            PDouble(PByte(pK) + (node[m] * FNbNodes + node[n]) * SizeOf(Double))^ + s;
        end;

    end;

end;

procedure TFace_QnV1.SetTransientTerm;
var
  i, j, a : Integer;
begin

  // Diagonal: the quadrature points are the nodes

  FM := TVMobj.Create(FNbNodes, FNbNodes);

  for j := 0 to FOrder do
    for i := 0 to FOrder do
    begin
      a := j * FN1 + i;
      FM[a, a] := FW[i] * FW[j] * FDetJ[a] * FThickness * FSpecificHeat * FDensity;
    end;

end;

procedure TFace_QnV1.SetSourceOnNode(NIndex: Integer; vn: Double);
var
  e : ELibException;
begin

  if (NIndex < 0) or (NIndex > FNbNodes-1) then
  begin
    e := ELibException.Create('Error: Index out of bounds [0 - ' + IntToStr(FNbNodes-1) + '].');
    e.Error := erIndexOutOfBounds;
    Raise e;
  end;

  Fb[NIndex,0] := Fb[NIndex,0] + vn;

end;

procedure TFace_QnV1.SetSourceOnEdge(EIndex: Integer; ve: Double);
var
  i, a : Integer;
  e : ELibException;
begin

  if (EIndex < 0) or (EIndex > FNbEdges-1) then
  begin
    e := ELibException.Create('Error: Index out of bounds [0 - ' + IntToStr(FNbEdges-1) + '].');
    e.Error := erIndexOutOfBounds;
    Raise e;
  end;

  for i := 0 to FOrder do
  begin
    a := EdgeNode(EIndex, i);
    Fb[a,0] := Fb[a,0] + ve * FEdges[EIndex].Length * 0.5 * FW[i];
  end;

end;

procedure TFace_QnV1.SetSourceOnFace(vf : Double);
var
  i, j, a : Integer;
begin

  for j := 0 to FOrder do
    for i := 0 to FOrder do
    begin
      a := j * FN1 + i;
      Fb[a,0] := Fb[a,0] + vf * FW[i] * FW[j] * FDetJ[a];
    end;

end;

procedure TFace_QnV1.SetSourceOnFace(const vf : array of Double);
var
  i, j, a : Integer;
  e : ELibException;
begin

  if Length(vf) <> FNbNodes then
  begin
    e := ELibException.Create('Error: ' + IntToStr(FNbNodes) + ' node values are needed.');
    e.Error := erIndexOutOfBounds;
    Raise e;
  end;

  for j := 0 to FOrder do
    for i := 0 to FOrder do
    begin
      a := j * FN1 + i;
      Fb[a,0] := Fb[a,0] + vf[a] * FW[i] * FW[j] * FDetJ[a];
    end;

end;

end.
