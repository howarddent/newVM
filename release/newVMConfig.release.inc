// newVMConfig.inc for redistributable builds. release/package-macos.sh copies
// it over newVMConfig.inc in its staging copy of the sources, never in the
// working tree. (The same file as anaesthesia-sims' release config.)
//
// A normal newVMConfig.inc describes the build machine's libraries: FFTW from
// MacPorts or Homebrew, Accelerate's newer LAPACK, MKL and IPP elsewhere. A
// program built with it may not start, or may lose routines, on a machine
// without them. Here no HAVE_* backend is defined, so every newVM routine
// runs its plain-Pascal body (PUREPASCAL, PUREPASCAL_BLAS) and the program
// needs nothing beyond the operating system. The platform defines come from
// FPC's own macros, so one file serves every target and CPU.
{$IFDEF WINDOWS}{$DEFINE PLATFORM_WINDOWS}{$ENDIF}
{$IFDEF DARWIN}{$DEFINE PLATFORM_DARWIN}{$ENDIF}
{$IFDEF LINUX}{$DEFINE PLATFORM_LINUX}{$ENDIF}
{$IFDEF CPUX86_64}{$DEFINE PLATFORM_X86_64}{$ENDIF}
{$IFDEF CPUAARCH64}{$DEFINE PLATFORM_AARCH64}{$ENDIF}
{$DEFINE PUREPASCAL}
{$DEFINE PUREPASCAL_BLAS}
