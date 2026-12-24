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

program newVMtest;

{*******************************************************************************

     FPCUnit console test runner for the newVM* matrix/vector library.

     The actual test cases live in newVMTests.pas (one TTestCase per
     TVMobj/TVMobjS/TVMobjZ/TVMobjC type, registered there via RegisterTest),
     newVMvmlTests.pas (newVMvml.pas), newVMlapackTests.pas
     (newVMlapack.pas), newVMvslTests.pas (newVMvsl.pas),
     newVMpoissonTests.pas (newVMpoisson.pas) and, where newVMsparse
     exists, newVMsparseSolverTests.pas (newVMsparseSolvers.pas), each of
     which registers its own test case.
     This program just runs everything in GetTestRegistry through a plain-text
     results writer and sets the process exit code to non-zero on any
     failure or error, so it can be used as a real pass/fail gate rather than
     an eyeballed demo.

*******************************************************************************}

{$mode objfpc}{$H+}
{$APPTYPE CONSOLE}
{$I newVMConfig.inc}

uses
  {$IFDEF UNIX}
  cthreads,
  {$ENDIF}
  Classes, SysUtils, fpcunit, testregistry, fpcunitreport, plaintestreport,
  newVMTests, newVMvmlTests, newVMlapackTests, newVMvslTests,
  newVMpoissonTests,
  {$IF DEFINED(HAVE_MKL) OR DEFINED(HAVE_ACCELERATE_SPARSE)}newVMsparseSolverTests,{$ENDIF}
  cblas;

var
  ResultsWriter: TCustomResultsWriter;
  TestResult: TTestResult;
begin
  {$IFDEF HAVE_BLAS}
  InitializeCblas;
  {$ENDIF}
  ResultsWriter := TPlainResultsWriter.Create(nil);
  TestResult := TTestResult.Create;
  try
    TestResult.AddListener(ResultsWriter);
    GetTestRegistry.Run(TestResult);
    ResultsWriter.WriteResult(TestResult);
    if (TestResult.NumberOfErrors <> 0) or (TestResult.NumberOfFailures <> 0) then
      ExitCode := 1;
  finally
    TestResult.Free;
    ResultsWriter.Free;
  end;
end.
