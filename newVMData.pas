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

unit newVMData;

{*******************************************************************************

     newVMData - a data table for newVM: named columns of equal length,
     each either CONTINUOUS (Double, NaN = missing) or CATEGORICAL
     (an integer code per row into the column's own list of level
     labels, -1 = missing), held together in one object and loadable
     from a CSV file. It is the data-frame companion to newVMstats.pas,
     whose model-fitting routines take a table and a formula.

     TVMDataTable is a record wrapping dynamic arrays, like TVMobj, so
     the same caveat applies: plain assignment aliases the columns. Use
     Clone for an independent copy. A table declared as a local needs
     no constructor - with no columns it is simply empty.

     COLUMNS OUT: Numeric(Name) gives a continuous column as an (N,1)
     TVMobj, Codes(Name) a categorical one as an (N,1) TVMobjI, so
     everything in newVM.pas/newVMI.pas applies to them directly.
     DesignMatrix builds a regression design matrix with treatment
     (dummy) coding of the categorical columns.

     CSV: RFC 4180 - quoted fields, doubled quotes, delimiters and line
     breaks inside quotes, CRLF or LF, an optional UTF-8 byte-order
     mark. The delimiter is detected from the first line (comma,
     semicolon or tab) unless given. A column is CONTINUOUS when every
     non-missing cell parses as a number (decimal point, not comma),
     CATEGORICAL otherwise, with its levels sorted. Missing cells are
     empty or one of NA, N/A, NaN, null (any case). A column of integer
     codes therefore loads as continuous - call AsCategorical on it.

     TRAINING AND TEST SETS: TrainTestSplit shares the rows out at
     random into two tables, two thirds and one third unless told
     otherwise, a different split on every call unless given a seed.
     newVMstats' EvaluateModel then measures a model fitted to the
     first on the second.

     ERRORS: a bad index or a shape mismatch is a programmer error and
     asserts, as everywhere in newVM. Anything that depends on the data
     or the file - a missing file, a ragged CSV row, an unknown column
     name, a missing value where none is allowed - raises EVMData,
     since asserts compile out of a build without IncludeAssertionCode.

*******************************************************************************}

{$mode Delphi}{$H+}

interface

uses
  Classes, SysUtils, Math, newVM, newVMI;

type
  EVMData = class(Exception);

  TVMColumnKind = (ckContinuous, ckCategorical);

  TVMStringArray = array of string;
  TVMIntArray = array of Integer;

  TVMDataColumn = record
    Name: string;
    Kind: TVMColumnKind;
    Values: TVector;          //continuous: one per row, NaN = missing
    Codes: TVMIntArray;       //categorical: index into Levels, -1 = missing
    Levels: TVMStringArray;   //categorical: the level labels
  end;

  { TVMDataTable }

  TVMDataTable = record
    private
      FCols: array of TVMDataColumn;
      function GetRowCount: Integer;
      function GetColCount: Integer;
      function GetColName(Col: Integer): string;
      function GetColKind(Col: Integer): TVMColumnKind;
      function GetValue(Row, Col: Integer): Double;
      procedure SetValue(Row, Col: Integer; AValue: Double);
      function GetCode(Row, Col: Integer): Integer;
      function TakeRows(const Idx: TVMIntArray): TVMDataTable;
      procedure CheckNewColumn(const AName: string; Count: Integer);
    public
      { Loading and saving. Delimiter #0 means detect it. Without a
        header row the columns are named V1, V2, ... }
      class function LoadCSV(const FileName: string; Delimiter: Char = #0;
        HasHeader: Boolean = True): TVMDataTable; static;
      class function FromCSVText(const Text: string; Delimiter: Char = #0;
        HasHeader: Boolean = True): TVMDataTable; static;
      procedure SaveCSV(const FileName: string; Delimiter: Char = ',');
      function ToCSVText(Delimiter: Char = ','): string;

      { Shape and lookup. ColIndex is -1 for an unknown name; Col raises. }
      property RowCount: Integer read GetRowCount;
      property ColCount: Integer read GetColCount;
      property ColName[Col: Integer]: string read GetColName;
      property ColKind[Col: Integer]: TVMColumnKind read GetColKind;
      function ColIndex(const AName: string): Integer;
      function Col(const AName: string): Integer;
      function HasColumn(const AName: string): Boolean;
      function IsContinuous(const AName: string): Boolean;
      function IsCategorical(const AName: string): Boolean;

      { Cells. Value is a continuous cell (NaN = missing), Code a
        categorical one (-1 = missing); Text is either as a string. }
      property Value[Row, Col: Integer]: Double read GetValue write SetValue;
      property Code[Row, Col: Integer]: Integer read GetCode;
      function Text(Row, Col: Integer): string;
      function IsMissing(Row, Col: Integer): Boolean;
      function MissingCount(const AName: string): Integer;

      { Whole columns }
      function Numeric(const AName: string): TVMobj;       //(N,1)
      function Codes(const AName: string): TVMobjI;        //(N,1), -1 = missing
      function Levels(const AName: string): TVMStringArray;
      function LevelCount(const AName: string): Integer;
      function LevelIndex(const AName, ALevel: string): Integer;  //-1 if absent
      function Labels(const AName: string): TVMStringArray;   //one label per row, '' = missing

      { Adding, changing and removing columns }
      procedure AddContinuous(const AName: string; const V: TVMobj); overload;
      procedure AddContinuous(const AName: string; const V: array of Double); overload;
      procedure AddCategorical(const AName: string; const ALabels: array of string); overload;
      procedure AddCategorical(const AName: string; const ACodes: TVMobjI;
        const ALevels: array of string); overload;
      procedure DropColumn(const AName: string);
      procedure RenameColumn(const AName, NewName: string);
      { A continuous column becomes categorical, one level per distinct
        value, sorted numerically }
      procedure AsCategorical(const AName: string);
      { A categorical column whose every level is a number becomes continuous }
      procedure AsContinuous(const AName: string);
      { Makes RefLevel the first level - the reference in treatment coding }
      procedure Relevel(const AName, RefLevel: string);

      { Rows. A mask is a TVMobjI of RowCount elements, non-zero = keep,
        as newVM's Find returns. }
      function Clone: TVMDataTable;
      function SelectRows(const Mask: TVMobjI): TVMDataTable;
      function RowsWhere(const AName, ALevel: string): TVMobjI;
      function CompleteCases: TVMDataTable; overload;
      function CompleteCases(const Names: array of string): TVMDataTable; overload;
      function SortBy(const AName: string; Ascending: Boolean = True): TVMDataTable;

      { Training and test sets: the rows are shared out at random,
        TrainFraction of them (two thirds unless given) to Train and
        the rest to Test, each keeping the table's row order. With
        Seed = 0 the split is a new one on every call; any other Seed
        gives the same split every time, on every platform. StratifyBy
        names a column - typically the outcome - whose every value is
        then shared out in the same proportion, so that both sets have
        the same mix of it (missing values count as a value).
        TrainTestMask is the same split as a mask, 1 = training row,
        for SelectRows. Needs at least two rows. }
      procedure TrainTestSplit(out Train, Test: TVMDataTable;
        TrainFraction: Double = 2 / 3; Seed: Cardinal = 0;
        const StratifyBy: string = '');
      function TrainTestMask(TrainFraction: Double = 2 / 3; Seed: Cardinal = 0;
        const StratifyBy: string = ''): TVMobjI;

      { Regression design matrix from the named columns. Continuous
        columns go in as they are. A categorical column with L levels
        gives L-1 indicator columns (its first level is the reference),
        or all L for the first one when there is no intercept. Raises
        EVMData on a missing value. }
      function DesignMatrix(const Names: array of string; Intercept: Boolean;
        out ColNames: TVMStringArray): TVMobj;

      { A printable description of every column. The caller frees it. }
      function Summary: TStringList;
      function Head(MaxRows: Integer = 10): TStringList;
  end;

{ True for an empty cell or NA, N/A, NaN, null in any case }
function IsMissingToken(const S: string): Boolean;

implementation

const
  UnitName_ = 'newVMData : ';

var
  FS: TFormatSettings;   //invariant: '.' decimal point, no thousands separator

function IsMissingToken(const S: string): Boolean;
var
  U: string;
begin
  U := UpperCase(Trim(S));
  Result := (U = '') or (U = 'NA') or (U = 'N/A') or (U = 'NAN') or (U = 'NULL');
end;

function ParseNumber(const S: string; out V: Double): Boolean;
var
  T: string;
begin
  T := Trim(S);
  Result := (T <> '') and TryStrToFloat(T, V, FS) and not IsNan(V);
end;

function NumText(V: Double): string;
begin
  if IsNan(V) then Result := 'NA'
  else Result := FloatToStr(V, FS);
end;

{ Sorts Idx so that Key[Idx[..]] ascends; a stable merge sort, NaN last }
procedure SortIndex(const Key: TVector; var Idx: TVMIntArray);
var
  Tmp: TVMIntArray;

  function Less(A, B: Integer): Boolean;
  begin
    if IsNan(Key[A]) then Result := False
    else if IsNan(Key[B]) then Result := True
    else Result := Key[A] < Key[B];
  end;

  procedure MSort(Lo, Hi: Integer);
  var
    Mid, i, j, k: Integer;
  begin
    if Hi - Lo < 1 then Exit;
    Mid := (Lo + Hi) div 2;
    MSort(Lo, Mid);
    MSort(Mid + 1, Hi);
    i := Lo; j := Mid + 1; k := Lo;
    while (i <= Mid) and (j <= Hi) do begin
      if Less(Idx[j], Idx[i]) then begin Tmp[k] := Idx[j]; Inc(j); end
      else begin Tmp[k] := Idx[i]; Inc(i); end;
      Inc(k);
    end;
    while i <= Mid do begin Tmp[k] := Idx[i]; Inc(i); Inc(k); end;
    while j <= Hi do begin Tmp[k] := Idx[j]; Inc(j); Inc(k); end;
    for k := Lo to Hi do Idx[k] := Tmp[k];
  end;

begin
  SetLength(Tmp, Length(Idx));
  MSort(0, High(Idx));
end;

{ Type 7 quantile (R's default) of an ascending array with no NaN }
function SortedQuantile(const S: TVector; P: Double): Double;
var
  H: Double;
  Lo: Integer;
begin
  if Length(S) = 0 then Exit(NaN);
  H := (Length(S) - 1) * P;
  Lo := Trunc(H);
  if Lo >= High(S) then Exit(S[High(S)]);
  Result := S[Lo] + (H - Lo) * (S[Lo + 1] - S[Lo]);
end;

{ ---- CSV reading ---------------------------------------------------------- }

type
  TCSVRow = TVMStringArray;
  TCSVRows = array of TCSVRow;

function DetectDelimiter(const Text: string): Char;
var
  i, NComma, NSemi, NTab: Integer;
  InQ: Boolean;
begin
  NComma := 0; NSemi := 0; NTab := 0;
  InQ := False;
  for i := 1 to Length(Text) do begin
    if Text[i] = '"' then InQ := not InQ
    else if not InQ then
      case Text[i] of
        ',': Inc(NComma);
        ';': Inc(NSemi);
        #9: Inc(NTab);
        #10, #13: Break;
      end;
  end;
  if (NTab > NComma) and (NTab >= NSemi) then Result := #9
  else if NSemi > NComma then Result := ';'
  else Result := ',';
end;

function ParseCSV(const Text: string; Delim: Char): TCSVRows;
var
  Pos, Len, NRows, NFields: Integer;
  Row: TCSVRow;
  Field: string;
  Ch: Char;
  InQ, AnyInRow: Boolean;

  procedure EndField;
  begin
    if NFields = Length(Row) then SetLength(Row, NFields * 2 + 8);
    Row[NFields] := Field;
    Inc(NFields);
    Field := '';
  end;

  procedure EndRow;
  begin
    EndField;
    //a line with nothing on it at all is skipped
    if AnyInRow or (NFields > 1) then begin
      if NRows = Length(Result) then SetLength(Result, NRows * 2 + 64);
      Result[NRows] := Copy(Row, 0, NFields);
      Inc(NRows);
    end;
    NFields := 0;
    AnyInRow := False;
  end;

begin
  Result := nil;
  Row := nil;
  NRows := 0; NFields := 0;
  Field := '';
  InQ := False; AnyInRow := False;
  Len := Length(Text);
  Pos := 1;
  //UTF-8 byte-order mark
  if (Len >= 3) and (Text[1] = #$EF) and (Text[2] = #$BB) and (Text[3] = #$BF) then
    Pos := 4;
  while Pos <= Len do begin
    Ch := Text[Pos];
    if InQ then begin
      if Ch = '"' then begin
        if (Pos < Len) and (Text[Pos + 1] = '"') then begin
          Field := Field + '"';
          Inc(Pos);
        end else
          InQ := False;
      end else
        Field := Field + Ch;
    end
    else if Ch = '"' then begin
      InQ := True;
      AnyInRow := True;
    end
    else if Ch = Delim then begin
      AnyInRow := True;
      EndField;
    end
    else if (Ch = #10) or (Ch = #13) then begin
      if (Ch = #13) and (Pos < Len) and (Text[Pos + 1] = #10) then Inc(Pos);
      EndRow;
    end
    else begin
      AnyInRow := True;
      Field := Field + Ch;
    end;
    Inc(Pos);
  end;
  if InQ then
    raise EVMData.Create(UnitName_ + 'CSV ends inside a quoted field');
  if AnyInRow or (NFields > 0) then EndRow;
  SetLength(Result, NRows);
end;

{ Builds a categorical column's sorted levels and codes from row labels;
  '' and missing tokens become code -1 when TreatMissing is set }
procedure EncodeLabels(const ALabels: array of string; TreatMissing: Boolean;
  out ACodes: TVMIntArray; out ALevels: TVMStringArray);
var
  SL: TStringList;
  i: Integer;
  T: string;
begin
  SL := TStringList.Create;
  try
    SL.CaseSensitive := True;
    SL.Sorted := True;
    SL.Duplicates := dupIgnore;
    for i := 0 to High(ALabels) do begin
      T := Trim(ALabels[i]);
      if TreatMissing and IsMissingToken(T) then Continue;
      SL.Add(T);
    end;
    SetLength(ALevels, SL.Count);
    for i := 0 to SL.Count - 1 do ALevels[i] := SL[i];
    SetLength(ACodes, Length(ALabels));
    for i := 0 to High(ALabels) do begin
      T := Trim(ALabels[i]);
      if TreatMissing and IsMissingToken(T) then ACodes[i] := -1
      else ACodes[i] := SL.IndexOf(T);
    end;
  finally
    SL.Free;
  end;
end;

{ ---- TVMDataTable --------------------------------------------------------- }

function TVMDataTable.GetColCount: Integer;
begin
  Result := Length(FCols);
end;

function TVMDataTable.GetRowCount: Integer;
begin
  if Length(FCols) = 0 then Result := 0
  else if FCols[0].Kind = ckContinuous then Result := Length(FCols[0].Values)
  else Result := Length(FCols[0].Codes);
end;

function TVMDataTable.GetColName(Col: Integer): string;
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'ColName : column out of range');
  Result := FCols[Col].Name;
end;

function TVMDataTable.GetColKind(Col: Integer): TVMColumnKind;
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'ColKind : column out of range');
  Result := FCols[Col].Kind;
end;

function TVMDataTable.ColIndex(const AName: string): Integer;
var
  i: Integer;
begin
  for i := 0 to High(FCols) do
    if FCols[i].Name = AName then Exit(i);
  //a second pass ignoring case, so 'Age' finds 'age' when there is no exact match
  for i := 0 to High(FCols) do
    if SameText(FCols[i].Name, AName) then Exit(i);
  Result := -1;
end;

function TVMDataTable.Col(const AName: string): Integer;
begin
  Result := ColIndex(AName);
  if Result < 0 then
    raise EVMData.CreateFmt(UnitName_ + 'no column named "%s"', [AName]);
end;

function TVMDataTable.HasColumn(const AName: string): Boolean;
begin
  Result := ColIndex(AName) >= 0;
end;

function TVMDataTable.IsContinuous(const AName: string): Boolean;
begin
  Result := FCols[Col(AName)].Kind = ckContinuous;
end;

function TVMDataTable.IsCategorical(const AName: string): Boolean;
begin
  Result := FCols[Col(AName)].Kind = ckCategorical;
end;

function TVMDataTable.GetValue(Row, Col: Integer): Double;
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'Value : column out of range');
  assert((Row >= 0) and (Row < RowCount), UnitName_ + 'Value : row out of range');
  assert(FCols[Col].Kind = ckContinuous, UnitName_ + 'Value : column is categorical');
  Result := FCols[Col].Values[Row];
end;

procedure TVMDataTable.SetValue(Row, Col: Integer; AValue: Double);
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'Value : column out of range');
  assert((Row >= 0) and (Row < RowCount), UnitName_ + 'Value : row out of range');
  assert(FCols[Col].Kind = ckContinuous, UnitName_ + 'Value : column is categorical');
  FCols[Col].Values[Row] := AValue;
end;

function TVMDataTable.GetCode(Row, Col: Integer): Integer;
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'Code : column out of range');
  assert((Row >= 0) and (Row < RowCount), UnitName_ + 'Code : row out of range');
  assert(FCols[Col].Kind = ckCategorical, UnitName_ + 'Code : column is continuous');
  Result := FCols[Col].Codes[Row];
end;

function TVMDataTable.Text(Row, Col: Integer): string;
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'Text : column out of range');
  assert((Row >= 0) and (Row < RowCount), UnitName_ + 'Text : row out of range');
  if FCols[Col].Kind = ckContinuous then
    Result := NumText(FCols[Col].Values[Row])
  else if FCols[Col].Codes[Row] < 0 then
    Result := 'NA'
  else
    Result := FCols[Col].Levels[FCols[Col].Codes[Row]];
end;

function TVMDataTable.IsMissing(Row, Col: Integer): Boolean;
begin
  assert((Col >= 0) and (Col < ColCount), UnitName_ + 'IsMissing : column out of range');
  assert((Row >= 0) and (Row < RowCount), UnitName_ + 'IsMissing : row out of range');
  if FCols[Col].Kind = ckContinuous then
    Result := IsNan(FCols[Col].Values[Row])
  else
    Result := FCols[Col].Codes[Row] < 0;
end;

function TVMDataTable.MissingCount(const AName: string): Integer;
var
  c, r: Integer;
begin
  c := Col(AName);
  Result := 0;
  for r := 0 to RowCount - 1 do
    if IsMissing(r, c) then Inc(Result);
end;

function TVMDataTable.Numeric(const AName: string): TVMobj;
var
  c, r: Integer;
begin
  c := Col(AName);
  if FCols[c].Kind <> ckContinuous then
    raise EVMData.CreateFmt(UnitName_ + 'column "%s" is categorical, not continuous', [AName]);
  if RowCount = 0 then
    raise EVMData.Create(UnitName_ + 'the table has no rows');
  Result := TVMobj.Create(RowCount, 1);
  for r := 0 to RowCount - 1 do Result[r, 0] := FCols[c].Values[r];
end;

function TVMDataTable.Codes(const AName: string): TVMobjI;
var
  c, r: Integer;
begin
  c := Col(AName);
  if FCols[c].Kind <> ckCategorical then
    raise EVMData.CreateFmt(UnitName_ + 'column "%s" is continuous, not categorical', [AName]);
  if RowCount = 0 then
    raise EVMData.Create(UnitName_ + 'the table has no rows');
  Result := TVMobjI.Create(RowCount, 1);
  for r := 0 to RowCount - 1 do Result[r, 0] := FCols[c].Codes[r];
end;

function TVMDataTable.Levels(const AName: string): TVMStringArray;
var
  c: Integer;
begin
  c := Col(AName);
  if FCols[c].Kind <> ckCategorical then
    raise EVMData.CreateFmt(UnitName_ + 'column "%s" is continuous, not categorical', [AName]);
  Result := Copy(FCols[c].Levels, 0, Length(FCols[c].Levels));
end;

function TVMDataTable.LevelCount(const AName: string): Integer;
begin
  Result := Length(Levels(AName));
end;

function TVMDataTable.LevelIndex(const AName, ALevel: string): Integer;
var
  c, i: Integer;
begin
  c := Col(AName);
  Result := -1;
  if FCols[c].Kind <> ckCategorical then Exit;
  for i := 0 to High(FCols[c].Levels) do
    if FCols[c].Levels[i] = ALevel then Exit(i);
end;

function TVMDataTable.Labels(const AName: string): TVMStringArray;
var
  c, r: Integer;
begin
  c := Col(AName);
  SetLength(Result, RowCount);
  for r := 0 to RowCount - 1 do
    if IsMissing(r, c) then Result[r] := '' else Result[r] := Text(r, c);
end;

procedure TVMDataTable.CheckNewColumn(const AName: string; Count: Integer);
var
  i: Integer;
begin
  if Trim(AName) = '' then
    raise EVMData.Create(UnitName_ + 'a column needs a name');
  for i := 0 to High(FCols) do
    if FCols[i].Name = AName then
      raise EVMData.CreateFmt(UnitName_ + 'there is already a column named "%s"', [AName]);
  if (ColCount > 0) and (Count <> RowCount) then
    raise EVMData.CreateFmt(UnitName_ + 'column "%s" has %d values but the table has %d rows',
      [AName, Count, RowCount]);
end;

procedure TVMDataTable.AddContinuous(const AName: string; const V: array of Double);
var
  n, i: Integer;
begin
  CheckNewColumn(AName, Length(V));
  n := Length(FCols);
  SetLength(FCols, n + 1);
  FCols[n].Name := AName;
  FCols[n].Kind := ckContinuous;
  SetLength(FCols[n].Values, Length(V));
  for i := 0 to High(V) do FCols[n].Values[i] := V[i];
  FCols[n].Codes := nil;
  FCols[n].Levels := nil;
end;

procedure TVMDataTable.AddContinuous(const AName: string; const V: TVMobj);
var
  Tmp: TVector;
  i, n: Integer;
begin
  assert((V.Rows = 1) or (V.Cols = 1), UnitName_ + 'AddContinuous : V must be a vector');
  n := V.Rows * V.Cols;
  SetLength(Tmp, n);
  for i := 0 to n - 1 do
    if V.Rows = 1 then Tmp[i] := V[0, i] else Tmp[i] := V[i, 0];
  AddContinuous(AName, Tmp);
end;

procedure TVMDataTable.AddCategorical(const AName: string; const ALabels: array of string);
var
  n: Integer;
begin
  CheckNewColumn(AName, Length(ALabels));
  n := Length(FCols);
  SetLength(FCols, n + 1);
  FCols[n].Name := AName;
  FCols[n].Kind := ckCategorical;
  FCols[n].Values := nil;
  EncodeLabels(ALabels, True, FCols[n].Codes, FCols[n].Levels);
end;

procedure TVMDataTable.AddCategorical(const AName: string; const ACodes: TVMobjI;
  const ALevels: array of string);
var
  n, i, Count, c: Integer;
begin
  assert((ACodes.Rows = 1) or (ACodes.Cols = 1), UnitName_ + 'AddCategorical : ACodes must be a vector');
  Count := ACodes.Rows * ACodes.Cols;
  CheckNewColumn(AName, Count);
  n := Length(FCols);
  SetLength(FCols, n + 1);
  FCols[n].Name := AName;
  FCols[n].Kind := ckCategorical;
  FCols[n].Values := nil;
  SetLength(FCols[n].Levels, Length(ALevels));
  for i := 0 to High(ALevels) do FCols[n].Levels[i] := ALevels[i];
  SetLength(FCols[n].Codes, Count);
  for i := 0 to Count - 1 do begin
    if ACodes.Rows = 1 then c := ACodes[0, i] else c := ACodes[i, 0];
    assert(c < Length(ALevels), UnitName_ + 'AddCategorical : code beyond the last level');
    if c < 0 then c := -1;
    FCols[n].Codes[i] := c;
  end;
end;

procedure TVMDataTable.DropColumn(const AName: string);
var
  c, i: Integer;
begin
  c := Col(AName);
  for i := c to High(FCols) - 1 do FCols[i] := FCols[i + 1];
  SetLength(FCols, Length(FCols) - 1);
end;

procedure TVMDataTable.RenameColumn(const AName, NewName: string);
var
  c: Integer;
begin
  c := Col(AName);
  if (ColIndex(NewName) >= 0) and (ColIndex(NewName) <> c) then
    raise EVMData.CreateFmt(UnitName_ + 'there is already a column named "%s"', [NewName]);
  FCols[c].Name := NewName;
end;

procedure TVMDataTable.AsCategorical(const AName: string);
var
  c, r, n, NLev, k: Integer;
  Idx: TVMIntArray;
  NewCodes: TVMIntArray;
  NewLevels: TVMStringArray;
  Last: Double;
begin
  c := Col(AName);
  if FCols[c].Kind = ckCategorical then Exit;
  n := RowCount;
  SetLength(Idx, n);
  for r := 0 to n - 1 do Idx[r] := r;
  SortIndex(FCols[c].Values, Idx);
  SetLength(NewCodes, n);
  NewLevels := nil;
  NLev := 0;
  Last := 0;
  for k := 0 to n - 1 do begin
    r := Idx[k];
    if IsNan(FCols[c].Values[r]) then begin
      NewCodes[r] := -1;
      Continue;
    end;
    if (NLev = 0) or (FCols[c].Values[r] <> Last) then begin
      Last := FCols[c].Values[r];
      SetLength(NewLevels, NLev + 1);
      NewLevels[NLev] := NumText(Last);
      Inc(NLev);
    end;
    NewCodes[r] := NLev - 1;
  end;
  FCols[c].Kind := ckCategorical;
  FCols[c].Values := nil;
  FCols[c].Codes := NewCodes;
  FCols[c].Levels := NewLevels;
end;

procedure TVMDataTable.AsContinuous(const AName: string);
var
  c, r, i: Integer;
  LevVal: TVector;
  NewVals: TVector;
begin
  c := Col(AName);
  if FCols[c].Kind = ckContinuous then Exit;
  SetLength(LevVal, Length(FCols[c].Levels));
  for i := 0 to High(LevVal) do
    if not ParseNumber(FCols[c].Levels[i], LevVal[i]) then
      raise EVMData.CreateFmt(UnitName_ + 'column "%s" : level "%s" is not a number',
        [AName, FCols[c].Levels[i]]);
  SetLength(NewVals, RowCount);
  for r := 0 to RowCount - 1 do
    if FCols[c].Codes[r] < 0 then NewVals[r] := NaN
    else NewVals[r] := LevVal[FCols[c].Codes[r]];
  FCols[c].Kind := ckContinuous;
  FCols[c].Values := NewVals;
  FCols[c].Codes := nil;
  FCols[c].Levels := nil;
end;

procedure TVMDataTable.Relevel(const AName, RefLevel: string);
var
  c, k, i, r: Integer;
  NewLevels: TVMStringArray;
  NewCodes: TVMIntArray;
begin
  c := Col(AName);
  k := LevelIndex(AName, RefLevel);
  if k < 0 then
    raise EVMData.CreateFmt(UnitName_ + 'column "%s" has no level "%s"', [AName, RefLevel]);
  if k = 0 then Exit;
  //new arrays, so a table this one was assigned from keeps its own order
  SetLength(NewLevels, Length(FCols[c].Levels));
  NewLevels[0] := FCols[c].Levels[k];
  for i := 0 to k - 1 do NewLevels[i + 1] := FCols[c].Levels[i];
  for i := k + 1 to High(NewLevels) do NewLevels[i] := FCols[c].Levels[i];
  SetLength(NewCodes, RowCount);
  for r := 0 to RowCount - 1 do
    if FCols[c].Codes[r] = k then NewCodes[r] := 0
    else if (FCols[c].Codes[r] >= 0) and (FCols[c].Codes[r] < k) then
      NewCodes[r] := FCols[c].Codes[r] + 1
    else NewCodes[r] := FCols[c].Codes[r];
  FCols[c].Levels := NewLevels;
  FCols[c].Codes := NewCodes;
end;

function TVMDataTable.TakeRows(const Idx: TVMIntArray): TVMDataTable;
var
  c, k: Integer;
begin
  SetLength(Result.FCols, Length(FCols));
  for c := 0 to High(FCols) do begin
    Result.FCols[c].Name := FCols[c].Name;
    Result.FCols[c].Kind := FCols[c].Kind;
    Result.FCols[c].Levels := Copy(FCols[c].Levels, 0, Length(FCols[c].Levels));
    Result.FCols[c].Values := nil;
    Result.FCols[c].Codes := nil;
    if FCols[c].Kind = ckContinuous then begin
      SetLength(Result.FCols[c].Values, Length(Idx));
      for k := 0 to High(Idx) do Result.FCols[c].Values[k] := FCols[c].Values[Idx[k]];
    end else begin
      SetLength(Result.FCols[c].Codes, Length(Idx));
      for k := 0 to High(Idx) do Result.FCols[c].Codes[k] := FCols[c].Codes[Idx[k]];
    end;
  end;
end;

function TVMDataTable.Clone: TVMDataTable;
var
  Idx: TVMIntArray;
  r: Integer;
begin
  SetLength(Idx, RowCount);
  for r := 0 to High(Idx) do Idx[r] := r;
  Result := TakeRows(Idx);
end;

function TVMDataTable.SelectRows(const Mask: TVMobjI): TVMDataTable;
var
  Idx: TVMIntArray;
  r, n: Integer;
  P: PInteger;
begin
  assert(Mask.Rows * Mask.Cols = RowCount, UnitName_ + 'SelectRows : the mask needs one element per row');
  SetLength(Idx, RowCount);
  n := 0;
  P := Mask.DataPtr;
  for r := 0 to RowCount - 1 do
    if P[r] <> 0 then begin
      Idx[n] := r;
      Inc(n);
    end;
  SetLength(Idx, n);
  Result := TakeRows(Idx);
end;

function TVMDataTable.RowsWhere(const AName, ALevel: string): TVMobjI;
var
  c, k, r: Integer;
begin
  c := Col(AName);
  k := LevelIndex(AName, ALevel);
  if k < 0 then
    raise EVMData.CreateFmt(UnitName_ + 'column "%s" has no level "%s"', [AName, ALevel]);
  Result := TVMobjI.Create(RowCount, 1);
  for r := 0 to RowCount - 1 do
    if FCols[c].Codes[r] = k then Result[r, 0] := 1;
end;

function TVMDataTable.CompleteCases(const Names: array of string): TVMDataTable;
var
  Cs: TVMIntArray;
  Idx: TVMIntArray;
  i, r, n: Integer;
  Ok: Boolean;
begin
  SetLength(Cs, Length(Names));
  for i := 0 to High(Names) do Cs[i] := Col(Names[i]);
  SetLength(Idx, RowCount);
  n := 0;
  for r := 0 to RowCount - 1 do begin
    Ok := True;
    for i := 0 to High(Cs) do
      if IsMissing(r, Cs[i]) then begin
        Ok := False;
        Break;
      end;
    if Ok then begin
      Idx[n] := r;
      Inc(n);
    end;
  end;
  SetLength(Idx, n);
  Result := TakeRows(Idx);
end;

function TVMDataTable.CompleteCases: TVMDataTable;
var
  Names: TVMStringArray;
  i: Integer;
begin
  SetLength(Names, ColCount);
  for i := 0 to ColCount - 1 do Names[i] := FCols[i].Name;
  Result := CompleteCases(Names);
end;

function TVMDataTable.SortBy(const AName: string; Ascending: Boolean): TVMDataTable;
var
  c, r, n: Integer;
  Idx, Rev: TVMIntArray;
  Key: TVector;
begin
  c := Col(AName);
  n := RowCount;
  SetLength(Idx, n);
  SetLength(Key, n);
  for r := 0 to n - 1 do begin
    Idx[r] := r;
    if FCols[c].Kind = ckContinuous then Key[r] := FCols[c].Values[r]
    else if FCols[c].Codes[r] < 0 then Key[r] := NaN
    else Key[r] := FCols[c].Codes[r];
  end;
  SortIndex(Key, Idx);
  if not Ascending then begin
    SetLength(Rev, n);
    for r := 0 to n - 1 do Rev[r] := Idx[n - 1 - r];
    Idx := Rev;
  end;
  Result := TakeRows(Idx);
end;

{ The generator behind TrainTestSplit: Knuth's 64-bit linear congruential
  one, its own so that a seeded split is the same on every platform and
  does not disturb, or depend on, the program's RandSeed. Unseeded splits
  share one stream, started from the clock on first use. }
var
  SplitStream: QWord = 0;
  SplitStreamStarted: Boolean = False;

{$PUSH}{$Q-}{$R-}
function SplitNext(var State: QWord; N: Integer): Integer;   //uniform on 0 .. N-1
begin
  State := State * QWord(6364136223846793005) + QWord(1442695040888963407);
  Result := Integer((State shr 33) mod QWord(N));
end;

procedure SplitSeed(out State: QWord; Seed: Cardinal);
var
  i: Integer;
begin
  State := QWord(Seed) * QWord($9E3779B97F4A7C15) + 1;
  for i := 1 to 4 do SplitNext(State, 2);
end;
{$POP}

function TVMDataTable.TrainTestMask(TrainFraction: Double; Seed: Cardinal;
  const StratifyBy: string): TVMobjI;
var
  n, r, g0, g1, k, j, Tmp, Done, Want, Take, c: Integer;
  Idx: TVMIntArray;
  Key: TVector;
  State: QWord;
  P: PInteger;

  function SameKey(A, B: Double): Boolean;
  begin
    //a comparison with NaN traps
    if IsNan(A) or IsNan(B) then Result := IsNan(A) and IsNan(B)
    else Result := A = B;
  end;

begin
  assert((TrainFraction > 0) and (TrainFraction < 1),
    UnitName_ + 'TrainTestMask : TrainFraction must be between 0 and 1');
  n := RowCount;
  if n < 2 then
    raise EVMData.Create(UnitName_ + 'a training and a test set need at least two rows');
  if Seed <> 0 then SplitSeed(State, Seed)
  else begin
    if not SplitStreamStarted then begin
      SplitStream := QWord(GetTickCount64) xor (QWord(Trunc(Frac(Now) * 8.64e10)) shl 20)
        xor (QWord(GetProcessID) shl 44);
      for k := 1 to 4 do SplitNext(SplitStream, 2);
      SplitStreamStarted := True;
    end;
    State := SplitStream;
  end;

  SetLength(Idx, n);
  SetLength(Key, n);
  for r := 0 to n - 1 do begin
    Idx[r] := r;
    Key[r] := 0;
  end;
  if StratifyBy <> '' then begin
    c := Col(StratifyBy);
    for r := 0 to n - 1 do
      if FCols[c].Kind = ckContinuous then Key[r] := FCols[c].Values[r]
      else if FCols[c].Codes[r] < 0 then Key[r] := NaN
      else Key[r] := FCols[c].Codes[r];
    SortIndex(Key, Idx);   //each value's rows together
  end;

  Result := TVMobjI.Create(n, 1);
  P := Result.DataPtr;
  Done := 0;
  g0 := 0;
  while g0 < n do begin
    g1 := g0;
    while (g1 + 1 < n) and SameKey(Key[Idx[g1 + 1]], Key[Idx[g0]]) do Inc(g1);
    //the running total is kept at TrainFraction of the rows so far, so the
    //whole comes out right and no group is more than a row from its share
    Want := Round(TrainFraction * (g1 + 1));
    if g1 = n - 1 then Want := EnsureRange(Want, 1, n - 1);
    Take := EnsureRange(Want - Done, 0, g1 - g0 + 1);
    //the first Take of a shuffle of this group
    for k := 0 to Take - 1 do begin
      j := g0 + k + SplitNext(State, g1 - g0 + 1 - k);
      Tmp := Idx[g0 + k]; Idx[g0 + k] := Idx[j]; Idx[j] := Tmp;
      P[Idx[g0 + k]] := 1;
    end;
    Inc(Done, Take);
    g0 := g1 + 1;
  end;
  if Seed = 0 then SplitStream := State;
end;

procedure TVMDataTable.TrainTestSplit(out Train, Test: TVMDataTable;
  TrainFraction: Double; Seed: Cardinal; const StratifyBy: string);
var
  Mask: TVMobjI;
  ITrain, ITest: TVMIntArray;
  r, n, a, b: Integer;
  P: PInteger;
begin
  Mask := TrainTestMask(TrainFraction, Seed, StratifyBy);
  n := RowCount;
  P := Mask.DataPtr;
  SetLength(ITrain, n);
  SetLength(ITest, n);
  a := 0; b := 0;
  for r := 0 to n - 1 do
    if P[r] <> 0 then begin
      ITrain[a] := r; Inc(a);
    end else begin
      ITest[b] := r; Inc(b);
    end;
  SetLength(ITrain, a);
  SetLength(ITest, b);
  Train := TakeRows(ITrain);
  Test := TakeRows(ITest);
end;

function TVMDataTable.DesignMatrix(const Names: array of string; Intercept: Boolean;
  out ColNames: TVMStringArray): TVMobj;
var
  Cs: TVMIntArray;
  i, r, c, P, j, L, First, FirstFactor: Integer;
begin
  if RowCount = 0 then
    raise EVMData.Create(UnitName_ + 'the table has no rows');
  SetLength(Cs, Length(Names));
  P := Ord(Intercept);
  FirstFactor := -1;
  for i := 0 to High(Names) do begin
    c := Col(Names[i]);
    Cs[i] := c;
    for r := 0 to RowCount - 1 do
      if IsMissing(r, c) then
        raise EVMData.CreateFmt(UnitName_ + 'column "%s" has a missing value in row %d; ' +
          'use CompleteCases first', [Names[i], r + 1]);
    if FCols[c].Kind = ckContinuous then Inc(P)
    else begin
      if (not Intercept) and (FirstFactor < 0) then begin
        FirstFactor := i;
        Inc(P, Length(FCols[c].Levels));
      end else
        Inc(P, Length(FCols[c].Levels) - 1);
    end;
  end;
  if P = 0 then
    raise EVMData.Create(UnitName_ + 'the design matrix would have no columns');
  Result := TVMobj.Create(RowCount, P);
  SetLength(ColNames, P);
  j := 0;
  if Intercept then begin
    ColNames[0] := '(Intercept)';
    for r := 0 to RowCount - 1 do Result[r, 0] := 1;
    j := 1;
  end;
  for i := 0 to High(Cs) do begin
    c := Cs[i];
    if FCols[c].Kind = ckContinuous then begin
      ColNames[j] := FCols[c].Name;
      for r := 0 to RowCount - 1 do Result[r, j] := FCols[c].Values[r];
      Inc(j);
    end else begin
      if i = FirstFactor then First := 0 else First := 1;
      for L := First to High(FCols[c].Levels) do begin
        ColNames[j] := FCols[c].Name + FCols[c].Levels[L];
        for r := 0 to RowCount - 1 do
          if FCols[c].Codes[r] = L then Result[r, j] := 1;
        Inc(j);
      end;
    end;
  end;
end;

function TVMDataTable.Summary: TStringList;
var
  c, r, n, NMiss, L, Shown: Integer;
  S: TVector;
  Idx: TVMIntArray;
  Counts: TVMIntArray;
  Sum: Double;
  Line: string;
begin
  Result := TStringList.Create;
  Result.Add(Format('%d rows, %d columns', [RowCount, ColCount]));
  for c := 0 to ColCount - 1 do begin
    NMiss := 0;
    if FCols[c].Kind = ckContinuous then begin
      SetLength(Idx, RowCount);
      for r := 0 to RowCount - 1 do Idx[r] := r;
      SortIndex(FCols[c].Values, Idx);
      SetLength(S, RowCount);
      n := 0;
      Sum := 0;
      for r := 0 to RowCount - 1 do
        if IsNan(FCols[c].Values[Idx[r]]) then Inc(NMiss)
        else begin
          S[n] := FCols[c].Values[Idx[r]];
          Sum := Sum + S[n];
          Inc(n);
        end;
      SetLength(S, n);
      Line := Format('%-16s continuous   n %d', [FCols[c].Name, n]);
      if NMiss > 0 then Line := Line + Format(', missing %d', [NMiss]);
      Result.Add(Line);
      if n > 0 then
        Result.Add(Format('    min %.5g   1st qu. %.5g   median %.5g   mean %.5g   3rd qu. %.5g   max %.5g',
          [S[0], SortedQuantile(S, 0.25), SortedQuantile(S, 0.5), Sum / n,
           SortedQuantile(S, 0.75), S[n - 1]], FS));
    end else begin
      SetLength(Counts, Length(FCols[c].Levels));
      for L := 0 to High(Counts) do Counts[L] := 0;
      for r := 0 to RowCount - 1 do
        if FCols[c].Codes[r] < 0 then Inc(NMiss)
        else Inc(Counts[FCols[c].Codes[r]]);
      Line := Format('%-16s categorical  %d levels', [FCols[c].Name, Length(Counts)]);
      if NMiss > 0 then Line := Line + Format(', missing %d', [NMiss]);
      Result.Add(Line);
      Line := '   ';
      Shown := Min(Length(Counts), 8);
      for L := 0 to Shown - 1 do
        Line := Line + Format(' %s: %d  ', [FCols[c].Levels[L], Counts[L]]);
      if Shown < Length(Counts) then
        Line := Line + Format('... (%d more)', [Length(Counts) - Shown]);
      Result.Add(Line);
    end;
  end;
end;

function TVMDataTable.Head(MaxRows: Integer): TStringList;
var
  r, c: Integer;
  Line: string;
begin
  Result := TStringList.Create;
  Line := '';
  for c := 0 to ColCount - 1 do Line := Line + Format('%12s ', [FCols[c].Name]);
  Result.Add(Line);
  for r := 0 to Min(MaxRows, RowCount) - 1 do begin
    Line := '';
    for c := 0 to ColCount - 1 do
      if FCols[c].Kind = ckContinuous then
        Line := Line + Format('%12.5g ', [FCols[c].Values[r]], FS)
      else
        Line := Line + Format('%12s ', [Text(r, c)]);
    Result.Add(Line);
  end;
end;

{ ---- CSV in and out ------------------------------------------------------- }

class function TVMDataTable.FromCSVText(const Text: string; Delimiter: Char;
  HasHeader: Boolean): TVMDataTable;
var
  Rows: TCSVRows;
  NCol, NRow, First, c, r: Integer;
  Cells: TVMStringArray;
  AllNum: Boolean;
  V: Double;
  Nm: string;
begin
  if Delimiter = #0 then Delimiter := DetectDelimiter(Text);
  Rows := ParseCSV(Text, Delimiter);
  if Length(Rows) = 0 then
    raise EVMData.Create(UnitName_ + 'the CSV is empty');
  NCol := Length(Rows[0]);
  if HasHeader then First := 1 else First := 0;
  NRow := Length(Rows) - First;
  for r := First to High(Rows) do
    if Length(Rows[r]) > NCol then
      raise EVMData.CreateFmt(UnitName_ + 'CSV record %d has %d fields but the first has %d',
        [r + 1, Length(Rows[r]), NCol]);
  SetLength(Result.FCols, NCol);
  SetLength(Cells, NRow);
  for c := 0 to NCol - 1 do begin
    if HasHeader then Nm := Trim(Rows[0][c]) else Nm := '';
    if Nm = '' then Nm := 'V' + IntToStr(c + 1);
    for r := 0 to c - 1 do
      if Result.FCols[r].Name = Nm then
        raise EVMData.CreateFmt(UnitName_ + 'the CSV has two columns named "%s"', [Nm]);
    Result.FCols[c].Name := Nm;
    //a short record is padded with missing cells
    AllNum := True;
    for r := 0 to NRow - 1 do begin
      if c < Length(Rows[r + First]) then Cells[r] := Rows[r + First][c]
      else Cells[r] := '';
      if AllNum and (not IsMissingToken(Cells[r])) and (not ParseNumber(Cells[r], V)) then
        AllNum := False;
    end;
    Result.FCols[c].Values := nil;
    Result.FCols[c].Codes := nil;
    Result.FCols[c].Levels := nil;
    if AllNum then begin
      Result.FCols[c].Kind := ckContinuous;
      SetLength(Result.FCols[c].Values, NRow);
      for r := 0 to NRow - 1 do
        if IsMissingToken(Cells[r]) or not ParseNumber(Cells[r], V) then
          Result.FCols[c].Values[r] := NaN
        else
          Result.FCols[c].Values[r] := V;
    end else begin
      Result.FCols[c].Kind := ckCategorical;
      EncodeLabels(Cells, True, Result.FCols[c].Codes, Result.FCols[c].Levels);
    end;
  end;
end;

class function TVMDataTable.LoadCSV(const FileName: string; Delimiter: Char;
  HasHeader: Boolean): TVMDataTable;
var
  Stream: TFileStream;
  Text: string;
begin
  if not FileExists(FileName) then
    raise EVMData.CreateFmt(UnitName_ + 'file not found: %s', [FileName]);
  Stream := TFileStream.Create(FileName, fmOpenRead or fmShareDenyWrite);
  try
    SetLength(Text, Stream.Size);
    if Stream.Size > 0 then Stream.ReadBuffer(Text[1], Stream.Size);
  finally
    Stream.Free;
  end;
  Result := FromCSVText(Text, Delimiter, HasHeader);
end;

function TVMDataTable.ToCSVText(Delimiter: Char): string;
var
  SB: TStringBuilder;
  r, c: Integer;

  function Quoted(const S: string): string;
  begin
    if (Pos(Delimiter, S) > 0) or (Pos('"', S) > 0) or (Pos(#10, S) > 0) or
       (Pos(#13, S) > 0) or ((S <> '') and ((S[1] = ' ') or (S[Length(S)] = ' '))) then
      Result := '"' + StringReplace(S, '"', '""', [rfReplaceAll]) + '"'
    else
      Result := S;
  end;

begin
  SB := TStringBuilder.Create;
  try
    for c := 0 to ColCount - 1 do begin
      if c > 0 then SB.Append(Delimiter);
      SB.Append(Quoted(FCols[c].Name));
    end;
    SB.Append(LineEnding);
    for r := 0 to RowCount - 1 do begin
      for c := 0 to ColCount - 1 do begin
        if c > 0 then SB.Append(Delimiter);
        SB.Append(Quoted(Text(r, c)));
      end;
      SB.Append(LineEnding);
    end;
    Result := SB.ToString;
  finally
    SB.Free;
  end;
end;

procedure TVMDataTable.SaveCSV(const FileName: string; Delimiter: Char);
var
  Stream: TFileStream;
  Text: string;
begin
  Text := ToCSVText(Delimiter);
  Stream := TFileStream.Create(FileName, fmCreate);
  try
    if Text <> '' then Stream.WriteBuffer(Text[1], Length(Text));
  finally
    Stream.Free;
  end;
end;

initialization
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  FS.ThousandSeparator := #0;

end.
