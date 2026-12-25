{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later

  Shared by cblas.pas (runtime: CBLASLib and, through cblas, oneapi.pas's
  ArmPL LAPACKE loader) and newvmconfigure.lpr (build-time detection), so
  the two can never disagree about which library file "ArmPL" means. The
  configurator can't simply `uses cblas` - cblas.pas includes the very
  newVMConfig.inc the configurator writes. Needs SysUtils in the including
  unit's uses clause.

  Linux: the bare soname, resolved by the dynamic linker as before
  (ArmPL's lib directory registered via ld.so.conf.d - see cblas.pas).

  Darwin: ArmPL's installer registers nothing with dyld, and its dylibs'
  install name is @rpath/libarmpl_lp64.dylib, so a bare name only works
  with DYLD_LIBRARY_PATH set. Tried in order:
    1. $ARMPL_LIBRARIES/libarmpl_lp64.dylib - the variable ArmPL's own
       armpl_env_vars.sh exports, so a non-default --install_dir works
       once that script is sourced;
    2. the newest /opt/arm/armpl_*/lib/libarmpl_lp64.dylib - the
       installer's default location (verified with 26.07, installed as
       /opt/arm/armpl_26.07_flang-22);
    3. the bare name, for DYLD_LIBRARY_PATH or anything else dlopen finds.
  The library has no dependencies beyond libSystem and libc++ (otool -L),
  so loading it by absolute path needs no rpath set-up.
}

function ArmPLLibraryPath: string;
{$IFDEF DARWIN}
const
  LibName = 'libarmpl_lp64.dylib';
  ArmRoot = '/opt/arm/';
var
  Env, Best: string;
  SR: TSearchRec;
begin
  Env := GetEnvironmentVariable('ARMPL_LIBRARIES');
  if (Env <> '') and FileExists(IncludeTrailingPathDelimiter(Env) + LibName) then
    Exit(IncludeTrailingPathDelimiter(Env) + LibName);

  // Directory names are armpl_<YY.MM>_<compiler>, so the lexically
  // greatest is the newest release.
  Best := '';
  if FindFirst(ArmRoot + 'armpl_*', faDirectory, SR) = 0 then
  begin
    repeat
      if ((SR.Attr and faDirectory) <> 0) and (SR.Name > Best) and
         FileExists(ArmRoot + SR.Name + '/lib/' + LibName) then
        Best := SR.Name;
    until FindNext(SR) <> 0;
    FindClose(SR);
  end;
  if Best <> '' then
    Exit(ArmRoot + Best + '/lib/' + LibName);

  Result := LibName;
end;
{$ELSE}
begin
  Result := 'libarmpl_lp64.so';
end;
{$ENDIF}
