program newVMstatsbench;

{ Times newVMstats' fits with its dense linear algebra in plain Pascal and
  then through LAPACK/BLAS (StatsUseLibraries), on synthetic problems
  large enough for the difference to show, and checks that the two give
  the same answer. Build with plain fpc, like the other benchmarks:

      fpc -O2 -Fu. -Fi. newVMstatsbench.lpr

  Without HAVE_LAPACKE and HAVE_BLAS in newVMConfig.inc there is only the
  Pascal column. --quick runs each problem at a tenth of the size. }

{$mode objfpc}{$H+}

uses
  {$IFDEF UNIX}cthreads,{$ENDIF}
  Classes, SysUtils, Math, cblas, newVM, newVMI, newVMData, newVMstats;

var
  Seed: QWord = 88172645463325252;
  Scale: Double = 1;

function Uni: Double;      //xorshift64, in (0, 1)
begin
  Seed := Seed xor (Seed shl 13);
  Seed := Seed xor (Seed shr 7);
  Seed := Seed xor (Seed shl 17);
  Result := ((Seed shr 11) + 0.5) / 9007199254740992.0;
end;

function Gauss: Double;
begin
  Result := Sqrt(-2 * Ln(Uni)) * Cos(2 * Pi * Uni);
end;

type
  TFit = function: TVMModel;

var
  GX, GY: TVMobj;
  GT: TVMDataTable;
  GFormula: string;
  GFamily: TVMFamily;

{ N x P standard normal predictors and a response with the given family }
procedure MakeMatrix(N, P: Integer; Family: TVMFamily);
var
  i, j: Integer;
  Eta: Double;
begin
  GX := TVMobj.Create(N, P);
  GY := TVMobj.Create(N, 1);
  GFamily := Family;
  for i := 0 to N - 1 do begin
    Eta := 0.3;
    for j := 0 to P - 1 do begin
      GX[i, j] := Gauss;
      Eta := Eta + GX[i, j] * Cos(j + 1.0) / Sqrt(P);
    end;
    if Family = famBinomial then GY[i, 0] := Ord(Uni < 1 / (1 + Exp(-Eta)))
    else GY[i, 0] := Eta + Gauss;
  end;
end;

{ A table of NS covariates on (0, 1) and a response that is a different
  smooth function of each }
procedure MakeTable(N, NS, K: Integer; Family: TVMFamily);
var
  i, j: Integer;
  Cols: array of array of Double;
  Y: array of Double;
  Eta: Double;
begin
  GT := Default(TVMDataTable);
  GFamily := Family;
  SetLength(Cols, NS, N);
  SetLength(Y, N);
  for i := 0 to N - 1 do begin
    Eta := 0;
    for j := 0 to NS - 1 do begin
      Cols[j][i] := Uni;
      Eta := Eta + Sin((j + 1) * Pi * Cols[j][i]) / (1 + j mod 3);
    end;
    if Family = famBinomial then Y[i] := Ord(Uni < 1 / (1 + Exp(-Eta)))
    else Y[i] := Eta + 0.5 * Gauss;
  end;
  GFormula := 'y ~';
  for j := 0 to NS - 1 do begin
    GT.AddContinuous('x' + IntToStr(j + 1), Cols[j]);
    if j > 0 then GFormula := GFormula + ' +';
    GFormula := GFormula + Format(' s(x%d, k=%d)', [j + 1, K]);
  end;
  GT.AddContinuous('y', Y);
end;

function FitMatrixLM: TVMModel;  begin Result := FitLM(GX, GY); end;
function FitMatrixGLM: TVMModel; begin Result := FitGLM(GX, GY, GFamily); end;
function FitTableGAM: TVMModel;  begin Result := FitGAM(GT, GFormula, GFamily); end;

function MaxRelDiff(const A, B: TVMobj): Double;
var
  i: Integer;
  Big: Double;
begin
  Result := 0;
  Big := 0;
  for i := 0 to A.Rows - 1 do
    if Abs(A[i, 0]) > Big then Big := Abs(A[i, 0]);
  for i := 0 to A.Rows - 1 do
    if Abs(A[i, 0] - B[i, 0]) / Big > Result then Result := Abs(A[i, 0] - B[i, 0]) / Big;
end;

procedure Run(const Title: string; Fit: TFit; WithPredict: Boolean);
var
  M: array[Boolean] of TVMModel;
  Ms, MsP: array[Boolean] of QWord;
  Lib: Boolean;
  T0: QWord;
  P, SE: array[Boolean] of TVMobj;
begin
  for Lib := False to True do begin
    Ms[Lib] := 0;
    MsP[Lib] := 0;
    if Lib and not StatsLibrariesInUse then Continue;
    StatsUseLibraries := Lib;
    T0 := GetTickCount64;
    M[Lib] := Fit();
    Ms[Lib] := GetTickCount64 - T0;
    if WithPredict then begin
      T0 := GetTickCount64;
      P[Lib] := Predict(M[Lib], GT, SE[Lib]);
      MsP[Lib] := GetTickCount64 - T0;
    end;
    StatsUseLibraries := True;
  end;
  Write(Format('%-34s %7d %4d %5d %9.2f', [Title, M[False].N, M[False].P, M[False].Iterations,
    Ms[False] / 1000]));
  if StatsLibrariesInUse then
    WriteLn(Format(' %9.2f %7.1f %10.1e %10.1e', [Ms[True] / 1000, Ms[False] / Max(Ms[True], QWord(1)),
      MaxRelDiff(M[False].Coef, M[True].Coef), MaxRelDiff(M[False].StdErr, M[True].StdErr)]))
  else
    WriteLn;
  if WithPredict then begin
    Write(Format('%-34s %7d %4d %5s %9.2f', ['  Predict with standard errors', M[False].N, M[False].P,
      '', MsP[False] / 1000]));
    if StatsLibrariesInUse then
      WriteLn(Format(' %9.2f %7.1f %10s %10.1e', [MsP[True] / 1000, MsP[False] / Max(MsP[True], QWord(1)),
        '', MaxRelDiff(SE[False], SE[True])]))
    else
      WriteLn;
  end;
end;

function Sz(N: Integer): Integer;
begin
  Result := Round(N * Scale);
end;

begin
  InitializeCBLAS;
  if ParamStr(1) = '--quick' then Scale := 0.1;
  if StatsLibrariesInUse then WriteLn('LAPACK and BLAS available: timing both')
  else WriteLn('No LAPACK/BLAS in this build: plain Pascal only');
  WriteLn;
  WriteLn(Format('%-34s %7s %4s %5s %9s %9s %7s %10s %10s', ['', 'rows', 'coef', 'iter',
    'Pascal s', 'library s', 'faster', 'coef diff', 'se diff']));

  MakeMatrix(Sz(200000), 50, famGaussian);
  Run('Linear model', @FitMatrixLM, False);
  MakeMatrix(Sz(200000), 200, famGaussian);
  Run('Linear model, 200 predictors', @FitMatrixLM, False);
  MakeMatrix(Sz(100000), 50, famBinomial);
  Run('Logistic regression', @FitMatrixGLM, False);
  MakeTable(Sz(50000), 4, 20, famGaussian);
  Run('Gaussian GAM, 4 smooths', @FitTableGAM, True);
  MakeTable(Sz(50000), 4, 20, famBinomial);
  Run('Binomial GAM, 4 smooths', @FitTableGAM, False);
  MakeTable(Sz(20000), 8, 30, famGaussian);
  Run('Gaussian GAM, 8 smooths of k=30', @FitTableGAM, True);
  MakeTable(Sz(20000), 8, 30, famBinomial);
  Run('Binomial GAM, 8 smooths of k=30', @FitTableGAM, False);
end.
