# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A Free Pascal / Lazarus library (`newVM`) providing matrix/vector objects that
wrap Intel MKL (BLAS/LAPACK/VSL) and Intel IPP for linear algebra. It is
explicitly inspired by the Dew MtxVec library for FPC, but — unlike Dew —
does not distinguish matrix and vector types: a vector is just an (N,1) or
(1,N) matrix. There are four parallel "flavors" of the same object model for
real/complex × double/single precision (see Architecture below), plus
`newVMData.pas` and `newVMstats.pas` (a data table of continuous and
categorical columns, and statistical models over it - LM, GLM, GAM,
loess), `newVMode.pas` (ODE integration), `newVMvml.pas` (elementwise
maths: inverse trig, hyperbolics, erf, gamma, rounding, ...) and
`newVMlapack.pas` (SVD, Cholesky, QR, least squares, symmetric and general
eigenproblems, Schur, band/tridiagonal/triangular solves) over all four
types, `newVMvsl.pas` (random-number streams, summary statistics,
convolution and correlation), `newVMpoisson.pas` (Poisson/Helmholtz
solvers on 2-D and 3-D rectangular grids), and five
further non-duplicated companion units: `newVMI.pas`, providing an integer
array/matrix type for index operations (pivot vectors, index lists) on the
other four; `newPolymath.pas`, a polynomial type with a least-squares
`Fit` over `TVMobj` vectors; `newVMsparse.pas`, providing a sparse double-real matrix type
with MKL's PARDISO and RCI FGMRES solvers over it (and `newVMsparseSolvers.pas`,
adding conjugate gradients, ILUT-preconditioned GMRES, sparse QR, and
sparse eigenvalue and singular value solvers); and two GPU-resident
single-precision types, `newVMCL.pas` (OpenCL + clFFT) and `newVMMetal.pas`
(Metal + MetalPerformanceShadersGraph). The last three are each gated on a
config define and are simply absent on a machine without their backend.

Despite the name, the accelerated backends are no longer Intel-only:
`cblas.pas` will bind Arm Performance Libraries or Apple's Accelerate in
place of OpenBLAS where those are what a machine actually has — see the
`newVMConfig.inc` section for how that's detected and what it changes.

There is no README and no CI, but there is a real automated test suite:
`newVMTests.pas` (FPCUnit `TTestCase`s, one per `TVMobj*` type), with
`newVMvmlTests.pas`, `newVMlapackTests.pas`, `newVMvslTests.pas`,
`newVMpoissonTests.pas` and `newVMsparseSolverTests.pas` for those five units, plus
`newVMtest.lpr`, which now builds as a plain-text FPCUnit console runner
rather than an eyeballed demo — see the `newVMTests.pas and newVMtest.lpr`
section below.

## Build

Building requires:
- Lazarus + FPC (this repo was built against Lazarus at `~/Lazarus`; `lazbuild`
  needs `--lazarusdir=<path>` and a working `fpc`/`ppcx64` on `PATH`).
- Intel oneAPI MKL runtime (`libmkl_rt.so`) and IPP runtime (`libippcore.so`,
  `libippvm.so`, `libipps.so`) discoverable at link/run time — these are
  `dlopen`'d at runtime, not statically linked, so they must also be on
  `LD_LIBRARY_PATH` (or equivalent) when *running* the built binary, not just
  when compiling.
- OpenBLAS (`libopenblas`) — `cblas.pas` binds against it directly for the
  `CBLAS_ORDER`/`CBLAS_TRANSPOSE`/etc. enum types and some declarations, even
  though the actual matrix math at runtime comes from MKL.

Build the test program:
```
lazbuild --lazarusdir=/home/howard/Lazarus newVMtest.lpi
```
Compiled output goes to `lib/x86_64-linux/` (units) and `newVMtest` (binary),
per the `UnitOutputDirectory` in the `.lpi`.

Run it:
```
./newVMtest
```
This runs the full FPCUnit suite (`newVMTests.pas`) via a plain-text console
runner and exits non-zero if any test fails or errors — no CLI args are
handled.

There is no headless `fpc`-only build path documented here — always build via
`lazbuild` and the `.lpi`, since that's what encodes the search paths and
compiler options (assertions are force-enabled via
`IncludeAssertionCode=True`, which several routines rely on for argument
validation — see below).

### Building on Windows

The same `.lpi`/units also target Windows (confirmed compiling on Windows
11 with a real Lazarus/FPC install; see "Cross-platform library binding"
below for the runtime-loading approach this required):

- MKL and IPP move from Unix `{$Linklib 'foo.so'}` directives, resolved at
  link time, to runtime `LoadLibrary`/`GetProcedureAddress` binding on
  Windows — see "Cross-platform library binding" below for why a static
  Windows `external 'somedll.dll'` declaration doesn't work for either
  library. No source changes are needed to retarget; just build the
  `.lpi` with a Windows-targeting FPC/Lazarus install.
- Required at runtime, discoverable via `PATH` (or copied next to the
  built `.exe`): an Intel oneAPI MKL runtime DLL (recent installs ship a
  *versioned* dispatcher, e.g. `mkl_rt.2.dll` or `mkl_rt.3.dll`, not a
  plain `mkl_rt.dll` — see below), IPP's `ippcore.dll`/`ippvm.dll`/
  `ipps.dll`, and OpenBLAS's `openblas.dll` (`cblas.pas` already had
  `{$IFDEF WINDOWS} CBLASLib = 'openblas.dll'` before this Windows support
  was added). None of these ship on `PATH` by default with a oneAPI
  install — you must add the relevant `oneAPI\mkl\<version>\bin` and
  `oneAPI\<version>\bin` (IPP) directories to `PATH` yourself, or copy the
  DLLs next to `newVMtest.exe`.
- `newVMtest.lpr` gained `{$APPTYPE CONSOLE}` so it builds as a console
  subsystem executable on Windows (a no-op on Unix targets); it already
  guarded `cthreads` behind `{$IFDEF UNIX}` (not available/needed on
  Windows, where the RTL doesn't need it for thread support).

### Packaging a demo for macOS (`release/package-macos.sh`)

`release/package-macos.sh [--name "<Display Name>"] [--version x.y]
<path/to/Project.lpi>` makes a signed, notarised, universal (arm64 +
x86_64, macOS 11+) `.app` in a drag-to-Applications `.dmg` at
`release/out/<Project>-<version>.dmg`. First used 2027-01-02 for
mentalHealthUK (whose data is compiled in, so the app is the whole
program). It stages a clean copy (git archive of HEAD, or
`--working-tree`), builds with `release/newVMConfig.release.inc` (no backend
libraries, every routine on its plain-Pascal body, so the app needs only
macOS; the same file as anaesthesia-sims' release config), refuses a binary
linking anything outside `/System/Library` and `/usr/lib`, lipos, bundles,
signs (hardened runtime, secure timestamp), notarises and staples the app,
then does the same for the `.dmg`, and checks both with `spctl`. The script's
header has every step and option. Things learned making the first one:

- **`NSPrincipalClass` must be `TCocoaApplication`** (or absent), not
  `NSApplication`: the LCL's Cocoa interface needs its own subclass. With
  `NSApplication` the bundle dies at launch with `-[NSApplication
  lclSetLCLMainLoop:]: unrecognized selector`, which Finder/`open` report
  only as error -10810. The bare executable works either way (no
  Info.plist), which hides it until the bundle is tried.
- **An unsigned bundle will not launch on Apple Silicon** either (also
  -10810): the linker signs each slice, but the bundle needs its own
  signature. The script always signs; `--no-notarize` for a quick local build.
- **Certificates**: only a **Developer ID Application** certificate can be
  notarised; an "Apple Development" one cannot. It must belong to the paid
  team, not the Apple ID's free "Personal Team" (Xcode's Manage Certificates
  fails, vaguely, on the wrong team), and its **private key** must be in the
  login keychain of the signing Mac - a certificate imported without its key
  appears in Keychain Access but not in `security find-identity -v`. Either
  Xcode -> Settings -> Accounts -> Manage Certificates -> + -> Developer ID
  Application, or a CSR uploaded at developer.apple.com (if generated with
  openssl, `security import` needs the key as traditional `BEGIN RSA PRIVATE
  KEY`, not PKCS#8).
- **Notary credentials**: `xcrun notarytool store-credentials <profile>
  --apple-id ... --team-id ...` with an app-specific password from
  appleid.apple.com, **run in Terminal.app itself** - through a
  non-interactive shell its password prompt reads nothing and Apple answers
  401. The script's default profile name is `mhuk-notary`.
- newVM still asks for optional libraries by bare name at run time (FFTW,
  ArmPL); with the release config nothing depends on finding them, and under
  the hardened runtime an unsigned one found on the target would simply not
  load.

## Architecture

### The four parallel unit families

The same object model is duplicated four times, once per real/complex ×
double/single combination — there is no shared generic base:

| Unit | Element type | Object type | MKL prefix |
|---|---|---|---|
| `newVM.pas` | `Double` | `TVMobj` | `d` (e.g. `cblas_dgemm`) |
| `newVMSingle.pas` | `Single` | `TVMobjS` | `s` |
| `newVMComplex.pas` | `TComplex16` (double re/im) | `TVMobjZ` | `z` |
| `newVMComplexSingle.pas` | `TComplex8` (single re/im) | `TVMobjC` | `c` |

When fixing a bug or adding an operation in one of these, check whether the
same fix is needed in the sibling units — they are hand-copied, not
generated, so they drift independently unless kept in sync deliberately.

Complex units `uses` their same-precision real sibling (`newVMComplex`
depends on `newVM`, `newVMComplexSingle` depends on `newVMSingle`) to support
real→complex promotion (`RealToComplex`) and part extraction
(`GetRealPart`/`GetImagPart`/`SplitComplex`).

`newVMI.pas` is a fifth unit but deliberately *not* a fifth member of this
duplicated family — see "`newVMI.pas` (integer index array/matrix)" below.

### Core object shape (`TVMobj` and siblings)

Each is a Pascal `record` (not a `class`) wrapping a dynamic array (`fData`)
plus `frows`/`fcols`. Elements are stored **row-major**, 0-based, and
addressed via the default indexed property `Element[r,c]`, backed by
`calcoffset(r,c,cols) = r*cols+c` — the standard row-major formula, and the
same one `writeMatrix` and the complex-unit `fillRandom`/copy tricks use
directly via `i*cols+j`. (Historical note: `calcoffset` originally took only
`(r,c)` and computed `(r*(c-1))+r-1`, which algebraically reduces to
`r*c-1` — a function of the *product* r*c, not position, so e.g. `[1,3]`
and `[3,1]` silently aliased the same storage slot in any matrix with more
than one row and column, and `[0,anything]` produced a negative index. It
only ever happened to work for row/column vectors. Fixed to take `cols` as
a third argument and use the standard formula; nothing in the library
itself depended on the old behavior, since every internal routine already
bypassed the property and read `FData` directly.)

Because these are records, not classes, **value semantics apply**: assigning
one `TVMobj` to another copies the record header but `fData` is a dynamic
array, so plain assignment aliases the underlying buffer. Use `CopyObj`
(`CopyObjZ`/etc. in the other units) when an independent copy is required —
several routines (e.g. `EigDecompose`) do this deliberately because the
underlying LAPACK call overwrites its input matrix in place.

All bounds/shape checks are done via `assert(...)` with a descriptive
message, not exceptions — they only fire because the `.lpi` enables
`IncludeAssertionCode`. Follow this pattern (guard clause + `assert`, with a
unit-local `const s = 'Routine Name : '` prefix on the message) rather than
introducing exception-based validation.

`DataPtr` (on `TVMobj`/`TVMobjS`, since 2026-10-15 on `TVMobjZ`,
returning `PComplex16`, and since 2026-12-22 on `TVMobjC`, returning
`PComplex8`) and the equivalent raw-pointer access on
the other records exist specifically so sibling units can hand a raw buffer
pointer straight into an MKL call without needing friend/private access —
this is the established pattern for cross-unit interop; use it rather than
exposing more internal fields. All four types expose public read-only
`Rows`/`Cols` properties (the complex units gained theirs alongside the
`calcoffset` fix below, for parity with the real units and so external code
— including the test suite — can query dimensions without reaching into
private fields).

### Operator overloads

Each of the four units declares `+`, `-` (binary and unary), `*`, and `/`
for its `TVMobj*` type as **`class operator` members of the record**
(e.g. `class operator +(const A, B: TVMobj): TVMobj;` inside `TVMobj`,
implemented as `class operator TVMobj.+(const A, B: TVMobj): TVMobj;`).
This is required, not stylistic: all four units compile under `{$mode
Delphi}`, and Delphi mode only recognises operator overloading declared
as `class operator` inside the type — the free-standing "`operator + (a,
b: T): T;`" form declared at unit scope (as seen in plenty of `{$mode
ObjFPC}` code elsewhere, e.g. `components/tachart/tageometry.pas` in the
Lazarus source tree) is an ObjFPC/FPC-mode-only extension and gets
rejected under Delphi mode with a parser error that reads "IMPLEMENTATION
expected but OPERATOR found" (because the parser doesn't treat `operator`
as a declaration keyword there at all under this mode). Like a normal
function, the implementation body uses the implicit `Result` variable —
there is no named custom result identifier in FPC's operator syntax,
class or global. Declaration (inside the record) and implementation
(qualified `TypeName.symbol`) signatures must match exactly.

The two complex units' *mixed* real/complex operators (e.g. `TVMobjZ +
TVMobj`) are declared as `class operator` members of the complex type
(`TVMobjZ`/`TVMobjC`), never the real type — Delphi's rule is that a
`class operator` must be a member of one of its operand types, and since
only the complex unit `uses` the real sibling unit, `TVMobjZ`/`TVMobjC`
is the only one of the two records that can see both types at the point
of declaration.

What backs each operator, and why:
- `+`/`-` are element-wise, via `cblas_?axpy` (`Y := alpha*X + Y`, with
  alpha = ±1) applied on top of a `CopyObj`-produced scratch buffer, not a
  hand-rolled loop.
- unary `-` negates via `cblas_?scal` (real units) or `cblas_?dscal`/
  `cblas_?sscal` (complex units — MKL's "scale a complex vector by a real
  scalar" routine, used here with -1).
- `*` between two same-type `TVMobj*` is **element-wise** multiplication
  (the Hadamard product), via `mulObj`/`MulObjS`/`MulObjZ`/`MulObjC` (MKL
  VML's `vdMul`/`vsMul`/`vzMul`/`vcMul`) — **not** matrix multiplication.
  Use the separate `MatMult`/`MatMultS`/`MatMultZ`/`MatMultC` function
  (`cblas_?gemm`) explicitly for a real matrix product.
  `newVMTests.pas`'s own `AssertTrue(A * B = mulObj(A, B))` (and the
  `S`/`Z`/`C` analogues) is the operator's actual, tested contract, and
  `Graphs/Plot2D`'s `YSin := Envelope * Sin(3 * X);` (two same-shaped row
  vectors — dimensionally impossible as a matrix product) already relies
  on it being element-wise. Getting this backwards compiles and runs
  fine, just on the wrong values: see
  `demos/Chebyshev/NormalIntegration/uCheb.pas`'s git history, where
  `FD2 := FD * FD` (intended as `D` composed with itself) silently
  computed the element-wise square of `D`'s entries instead, and the bug
  only surfaced once a second demo actually solved against `D2`.
- `*`/`/` against a scalar scale every element via `cblas_?scal`. The real
  units' `/` uses IPP's `ippsDivC_64f_I`/`ippsDivC_32f_I` directly (division
  by a constant is a native IPP primitive); the complex units' `/` instead
  computes the scalar reciprocal in Pascal and calls `cblas_?scal`, since
  BLAS has no "divide vector by scalar" routine. The complex units accept
  *either* their native complex scalar (`TComplex16`/`TComplex8`, via
  `cblas_zscal`/`cblas_cscal`) *or* a plain real scalar (`Double`/`Single`,
  via `cblas_zdscal`/`cblas_csscal`) for `*` and `/` — two overloads
  distinguished by the scalar's type, so both `Z * Cplx(1,2)` and `Z * 2.0`
  work without an explicit cast.
- `newVMComplex.pas`/`newVMComplexSingle.pas` additionally overload `+`,
  `-`, `*` for mixed complex/real operands (`TVMobjZ` with `TVMobj`,
  `TVMobjC` with `TVMobjS`, both operand orders) — these can only live in
  the complex units since only they `uses` the real sibling unit. `+`/`-`
  promote the real operand via `RealToComplex`/`RealToComplexS` and
  delegate to the same-type complex operator, same rationale as the
  real units. Mixed-type `*` does **not** follow that pattern, though,
  and does not match the same-type `*` above either: `TVMobjZ * TVMobj`
  and `TVMobj * TVMobjZ` (and the `C`/`S` analogues) call
  `MatMultZ`/`MatMultC` directly — a genuine matrix product — while
  same-type `Z * Z` is element-wise. This split is deliberately exercised
  by `newVMTests.pas`'s `TestEigDecomposeSatisfiesEigenEquation`, which
  computes `Av := A * vcol` (real eigenvector matrix times complex
  eigenvector) to verify the defining equation `A*v = lambda*v` — a real
  matrix-vector product is exactly what's needed there. Whether this
  same-type-vs-mixed-type inconsistency is intentional isn't documented
  anywhere in the source; treat it as the current, tested behaviour
  rather than assuming consistency with the same-type operator.

### `Kron`/`KronS`/`KronZ`/`KronC` (Kronecker product)

Each of the four `TVMobj*` units declares a Kronecker-product function
following the `Invert`/`InvertS`/`InvertZ`/`InvertC` per-unit naming
convention: `Kron(const A, B: TVMobj): TVMobj` in `newVM.pas`, `KronS` in
`newVMSingle.pas`, `KronZ` in `newVMComplex.pas`, `KronC` in
`newVMComplexSingle.pas`. For A (m,n) and B (p,q), returns an (m*p, n*q)
result whose (i,j) block (each p×q) is `A[i,j]*B`.

No BLAS/LAPACK routine computes a Kronecker product directly, so each
block is placed via `cblas_?axpy` (`Y := alpha*X + Y`) called once per
source row of B — a block's rows aren't contiguous in the result's
row-major layout, so the single whole-buffer axpy trick `+`/`-` use
doesn't apply here. The result buffer starts zero-filled (from `Create`),
so `alpha = A[i,j]` directly deposits the scaled row with nothing to add
onto. Real units pass alpha by value (`cblas_daxpy`/`cblas_saxpy`);
complex units pass alpha by pointer to a local `TComplex16`/`TComplex8`
holding `A[i,j]` (`cblas_zaxpy`/`cblas_caxpy`), per the CBLAS complex
scalar convention noted in "CBLAS/LAPACKE calling convention gotchas"
below. Unlike `MatMult`, no dimension-compatibility assert is needed —
Kronecker product is defined for any A/B shapes.

### `Diag`/`DiagS`/`DiagZ`/`DiagC` and `Norm`/`NormS`/`NormZ`/`NormC`

Two more single-argument, per-unit functions following the same
`Invert`/`Kron` suffix naming convention (base name in `newVM.pas`, `S`/
`Z`/`C` suffixes elsewhere) rather than `overload` — unlike `Sin`/`Find`,
these aren't a shared elementwise-function family visible together under
one name in `newVMTests.pas`, they're one-argument transforms like
`Invert`.

- `Diag` turns a column vector A (n,1) into an (n,n) diagonal matrix with
  A's elements on the leading diagonal (asserts `A.Cols = 1`). No loop
  needed: diagonal element i sits at flat row-major offset `i*n+i =
  i*(n+1)`, so this is a single `cblas_?copy(n, A, 1, result, n+1)` —
  copying the source at stride 1 into the zero-filled result (from
  `Create`) at stride `(n+1)` deposits exactly the diagonal entries and
  nothing else.
- `Norm` computes the Euclidean (L2) norm of a vector A (`Rows=1` or
  `Cols=1`, same vector-only assert convention as the DCT/DST functions
  above), via `cblas_?nrm2`. The complex units' `NormZ`/`NormC` use
  `cblas_dznrm2`/`cblas_scnrm2` — CBLAS's complex-vector norm functions,
  which correctly return a real-valued `Double`/`Single` (not a complex
  number), since a Euclidean norm is always a non-negative real.
- Both `cblas_?copy` and `cblas_?nrm2` were already declared and
  cross-platform bound in `cblas.pas` (unconditionally, not gated by
  `{$IFDEF UNIX}`/`{$IFDEF WINDOWS}` the way `OneAPI.pas`'s MKL/IPP
  bindings are — see "Cross-platform library binding" below) before this
  addition, so no new external bindings were needed for either function.

### `Trace`/`TraceS`/`TraceZ`/`TraceC`

Sum of a square matrix's leading-diagonal elements (asserts `A.Rows =
A.Cols`), same suffix naming convention as `Diag`/`Norm` above. No
BLAS/LAPACK/IPP routine computes a trace directly, and IPP's `ippsSum`
only sums a *contiguous* buffer — extracting the diagonal into one first
via `cblas_?copy` (the trick `Diag` uses, in reverse) would cost an
allocation for no benefit over just summing in a loop directly - so, like
`Find`/`Gather` and `newVMI.pas`'s `Id`/`Transpose`, this is a plain loop
over `A[i,i]`. The complex units' `TraceZ`/`TraceC` return
`TComplex16`/`TComplex8` (unlike `Norm`'s always-real result, a complex
matrix's trace is generally complex, not real) accumulated by summing
`.re`/`.im` separately.

### `Det`/`DetS`/`DetZ`/`DetC` (determinant)

Determinant of a square matrix (asserts `A.Cols = A.Rows`), same suffix
naming convention as `Invert`/`Diag`/`Norm`/`Trace`. Computed via
`LAPACKE_?getrf` — the same LU factorisation (`A = P*L*U`, partial
pivoting) `Invert` already uses for `?getri` — run on a `CopyObj*`
scratch buffer so `A` itself is left untouched:

- `det(A) = det(P) * det(L) * det(U)`. `det(L) = 1` (unit lower
  triangular, never stored). `det(U)` is the product of the diagonal
  entries `getrf` leaves in the scratch buffer (L\U combined storage puts
  U, including its diagonal, in the upper triangle). `det(P) = -1` per
  row actually interchanged — checked via `ipiv[i] <> i+1`, using
  `getrf`'s pivot-array convention (1-based, matching Fortran LAPACK, even
  though the surrounding call is the row-major LAPACKE C interface).
- Unlike `Invert`, there's **no `info = 0` assert**: `Invert` must reject
  a singular matrix because the follow-up `?getri` call would fail on
  one, but `Det` has no such follow-up call, and a singular matrix has a
  perfectly well-defined determinant (zero). `getrf` reports singularity
  via `info > 0` without failing the factorisation itself, and the
  singular row's diagonal entry in the scratch buffer comes out exactly
  0, so the running product naturally lands on the correct answer with no
  special-casing (see `TestDetSingularIsZero`). The only assert is
  `info >= 0`, which only fires on an illegal-argument LAPACKE call —
  something this codebase's own dimension checks should already prevent.
- The complex units' `DetZ`/`DetC` accumulate the running product as
  `TComplex16`/`TComplex8` by hand (`result := Cplx(re*d.re - im*d.im,
  re*d.im + im*d.re)` per diagonal entry `d`), since no complex-multiply
  helper exists for raw `TComplex16`/`TComplex8` values outside the
  `TVMobjZ`/`TVMobjC` operator overloads (which operate on whole
  matrices, not two loose scalars).

### `FlipUD`/`FlipUDS`/`FlipUDZ`/`FlipUDC` and `FlipLR`/`FlipLRS`/`FlipLRZ`/`FlipLRC`

Two more single-argument, per-unit functions following the `Diag`/`Norm`/
`Trace`/`Det` suffix naming convention. Both return a new object of the
same shape as `A`; neither has a dimension assert, since row/column
reversal is defined for any shape.

- `FlipUD` reverses the order of `A`'s rows (row 0 swaps with row
  `Rows-1`, etc). No BLAS/LAPACK/IPP primitive reverses whole rows as a
  block - IPP's `ippsFlip` (see `FlipLR` below) reverses individual
  elements, not row-sized chunks, and a block's source/dest rows aren't
  related by a single fixed stride the way `Diag`'s diagonal is - so this
  copies each source row to its mirrored destination row via
  `cblas_?copy`, one call per row, the same "no block primitive -> loop of
  per-row BLAS calls" idiom `Kron` uses.
- `FlipLR` reverses the order of elements *within* each row. Unlike
  `FlipUD`, IPP has an exact primitive for this: `ippsFlip_64f`/`_32f`/
  `_64fc`/`_32fc` reverses a vector's element order into a (possibly
  different) destination buffer, so this calls it once per row with
  `len=Cols`. These four `ippsFlip_*` bindings were newly added to
  `OneAPI.pas` for this (both the Unix `external` declarations and the
  Windows procedural-type/`LoadIPPFunctions` bindings - see "Cross-platform
  library binding" below) since nothing before `FlipLR` needed them; no
  other new bindings were required. The complex variants take
  `PComplex16`/`PComplex8` in place of IPP's own `Ipp64fc`/`Ipp32fc`
  pointer types - bit-identical layout, the same interop trick used
  throughout (see `TComplex16`/`TComplex8` in "External bindings" below).

### `MergeUD`/`MergeUDS`/`MergeUDZ`/`MergeUDC` and `MergeLR`/`MergeLRS`/`MergeLRZ`/`MergeLRC`

Two-argument, per-unit functions, same suffix convention as `Kron`. `A`
and `B` are combined into one larger result; unlike `Kron`, dimensions
*do* have to agree along the non-merged axis, so each asserts that.

- `MergeUD(A, B)` stacks `A` above `B` into an `(A.Rows+B.Rows, Cols)`
  result (asserts `A.Cols = B.Cols`). Row-major storage makes this
  trivial: `A`'s rows and `B`'s rows are each already one contiguous
  block in memory, so the whole operation is just two whole-buffer
  `cblas_?copy` calls - `A`'s buffer straight into the start of the
  result, `B`'s straight after - no per-row loop needed, unlike every
  other multi-row routine in this file (`Kron`, `FlipUD`, `MergeLR`).
- `MergeLR(A, B)` places `A` to the left of `B` into an `(Rows,
  A.Cols+B.Cols)` result (asserts `A.Rows = B.Rows`). Here a source row's
  data is *not* contiguous with the next row's in the merged result
  (each result row is `A`'s row immediately followed by `B`'s row), so
  this copies both halves of each row separately via `cblas_?copy` - two
  calls per row, the same "no block primitive -> loop of per-row BLAS
  calls" idiom `Kron`/`FlipUD` use.
- No new external bindings needed for either - both are built entirely on
  `cblas_?copy`, already cross-platform bound (see `Diag`/`Norm` above for
  why that means zero Windows-specific work).

### `Reshape`/`ReshapeS`/`ReshapeZ`/`ReshapeC` and `Repmat`/`RepmatS`/`RepmatZ`/`RepmatC`

Two more per-unit functions, same suffix convention as `Diag`/`Kron`.

- `Reshape(A, NewRows, NewCols)` reinterprets `A`'s `Rows*Cols` elements as
  a `(NewRows,NewCols)` matrix (asserts `NewRows*NewCols = A.Rows*A.Cols`).
  `NewRows`/`NewCols` are typed as each unit's own `TDim`/`TDimS`/`TDimZ`/
  `TDimC` (matching what `Create` itself takes), not a plain `Integer`.
  Row-major storage means the flat element order never changes, only how
  it's carved into rows, so this is a single whole-buffer `cblas_?copy`
  into a differently-shaped result - the same "reinterpret the contiguous
  buffer" trick half of `MergeUD` already uses.
- `Repmat(A, RowReps, ColReps)` tiles `A` into a `(A.Rows*RowReps,
  A.Cols*ColReps)` result, `RowReps` copies down and `ColReps` copies
  across (asserts `RowReps > 0` and `ColReps > 0`). No BLAS/LAPACK/IPP
  primitive tiles a block, and unlike `Reshape` a tile's rows aren't
  contiguous with the next tile's, so this copies each source row into
  every `(row-tile, col-tile)` destination slot via `cblas_?copy` - the
  same "no block primitive -> loop of per-row BLAS calls" idiom
  `Kron`/`MergeLR` use, just with an extra nesting level for the two tile
  axes.
- No new external bindings needed for either - both are built entirely on
  `cblas_?copy`, same rationale as `MergeUD`/`MergeLR` above.

### `AddScalar`/`AddScalarS`/`AddScalarZ`/`AddScalarC` and `SubMatrix`/`SubMatrixS`/`SubMatrixZ`/`SubMatrixC`

Two more per-unit functions, same suffix convention as `Diag`/`Kron`.
Originally written as demo-local helpers in
`demos/Chebyshev/ChebBVP_FPC/uBVPMain.pas` (and `AddScalar` duplicated
again in `demos/Chebyshev/NormalIntegration/uNormMain.pas`), first
promoted into `newVM.pas` alone once a second demo needed the same logic,
then extended to the other three units on request even though no
complex/single-precision caller exists yet - both demos now call the
`newVM.pas` versions instead of their own copies.

- `AddScalar(A, K)`/`AddScalarS`/etc add the scalar `K` to every element
  of `A`, returning a new same-shape result (no dimension assert - valid
  for any shape). There's no `'+'`/scalar operator overload to fall back
  on (only `'*'`/`'/'` accept a plain scalar - see "OPERATOR OVERLOADS" in
  each unit's own header comment), so these are the named-function
  equivalent, via IPP's `ippsAddC_64f_I`/`_32f_I`/`_64fc_I`/`_32fc_I`
  (in-place add-a-constant) on a `CopyObj*` scratch buffer - the same
  idiom the `'*'`/`k` and `'/'`/`k` scalar operators already use
  (`ippsDivC_64f_I`/`_32f_I` for `'/'`). `ippsAddC_64f_I`/`_32f_I` were
  already bound in `OneAPI.pas` before this addition (alongside
  `ippsSubC_64f_I`/`ippsMulC_64f_I_L`), just never called from
  `newVM.pas`/`newVMSingle.pas` themselves; `ippsAddC_64fc_I`/`_32fc_I`
  (the complex analogues) are genuinely new bindings, added for this - see
  "Cross-platform library binding" below for the by-value-complex-struct
  detail that made those two worth extra care. The complex units'
  `AddScalarZ`/`AddScalarC` follow the same two-overload convention as
  their `'*'`/`'/'` operators: a native `TComplex16`/`TComplex8` constant,
  or a plain `Double`/`Single` treated as a real scalar - promoted via
  `Cplx`/`Cplx8` to add only to each element's real part, leaving
  imaginary parts untouched (`AddScalarZ(A, K: Double)` is a one-line
  wrapper around `AddScalarZ(A, Cplx(K, 0))`), rather than a third IPP
  binding of its own.
- `SubMatrix(A, R0, C0, RCount, CCount)`/`SubMatrixS`/etc extract the
  `(RCount,CCount)` submatrix of `A` starting at `(R0,C0)` (asserts the
  requested block stays within `A`'s bounds; `RCount`/`CCount > 0` is
  enforced by `Create` itself, so no separate check is needed for that).
  No loop needed despite the submatrix's rows not being contiguous in
  `A`'s buffer: `LAPACKE_dlacpy`/`_slacpy`/`_zlacpy`/`_clacpy` take
  independent `lda`/`ldb` (leading dimension) parameters for their source
  and destination, so pointing at `A`'s data offset by `R0*A.Cols+C0` with
  `lda=A.Cols` (`A`'s own row stride, not `CCount`) does the strided copy
  in a single call - the same "differing leading dimensions do the
  strided work" trick `CopyObj`'s own whole-matrix copy (`lda=ldb=A.Cols`)
  is simply a degenerate case of. All four `lacpy` variants were already
  bound (Unix and Windows alike) before this addition - `CopyObjS`/`Z`/`C`
  already used them for their own whole-matrix copies - so `SubMatrixS`/
  `Z`/`C` needed no new binding work at all, unlike `AddScalarZ`/`C`.

### Elementwise math functions

Each unit also declares plain (non-operator) functions `Sin`, `Cos`, `Tan`,
`Sinh`, `Sqr`, `Sqrt`, `Exp`, `Ln` — each takes a `TVMobj*` and returns a
new one of the same dimensions with the function applied to every element.
Backed by MKL VML's plain `vd*`/`vs*`/`vc*`/`vz*` entry points (declared in
`OneAPI.pas` right after the pre-existing `vmd*` block — deliberately a
*different* function family, see the comment there: the `vmd*`/`vms*`/
`vmc*`/`vmz*` names take an extra trailing VML-mode argument that those
existing bindings don't pass, so don't extend that block by analogy;
extend the `vd*`/`vs*`/`vc*`/`vz*` block instead).

These are declared `overload` in every unit, which is load-bearing, not
decorative: without it, each unit's `Sin`/`Cos`/etc. would simply *hide*
`System`/`Math`'s versions (and each other's, across units) rather than
extending them, since plain identifier redeclaration in Pascal shadows by
default. `overload` is what lets `newVMTests.pas` — which `uses` all four
`TVMobj*` units together — call `Sin(dblA)`, `Sin(sngA)`, `Sin(cplA)`,
`Sin(cplsA)` and have each resolve to the right unit's version purely by
argument type, with the plain-numeric `Sin` still reachable too.

Complex `Sqrt`/`Ln` return principal-branch values (standard for MKL VML);
there's no attempt to unwrap branch cuts.

**`Reciprocal`** (added 2026-12-10, all four units, `overload` like the
rest) is the elementwise `1/A[i]`.
- Real units: MKL VML's `vdInv`/`vsInv`, new bindings in `oneapi.pas`
  (Unix `external`, and the Windows type/var/loader).
- Complex units: VML has no `vzInv`/`vcInv`, so they call the existing
  `vzDiv`/`vcDiv` on a vector of ones.
- Under `PUREPASCAL` all four are a plain loop. That includes a Mac on
  Accelerate: no vForce reciprocal is bound, and nothing was tested there.
- There is no check for zero elements. `vdInv` returns infinity; the
  plain loop raises FPC's divide-by-zero exception unless it is masked.
- Tests: `TestElementwiseReciprocal` in each of the four host test
  cases. 389/389 with all libraries and with `PUREPASCAL` forced on.
- `demos/BumpFunction` uses it. `demos/Resonance` still writes
  `Exp(-0.5 * Ln(D))`, which is a power, not a reciprocal.

### FFT/DCT/DST functions (`fftw3.pas`)

`fftw3.pas` is a runtime (`dlopen`-based) binding to FFTW3, double
precision (`libfftw3`, `fftw_` prefix) and single precision (`libfftw3f`,
`fftwf_` prefix) — see "External bindings" below for why it loads at
runtime via `LoadLibrary`/`GetProcedureAddress` (mirroring `cblas.pas`)
rather than link-time `external`. It self-initializes both libraries from
its own `initialization` section (`InitializeFFTW3`), so no explicit
init call is needed anywhere else, unlike `InitializeCBLAS`.

Each of the four `newVM*` units adds functions built on top of it,
vector-only (`A.Rows=1` or `A.Cols=1`; asserts otherwise) and never
mutating their input (every FFTW plan is created with
`FFTW_PRESERVE_INPUT`, matching this library's general non-mutating
convention):

- `newVM.pas`/`newVMSingle.pas` (real): `DCT1`..`DCT4` and `DST1`..`DST4`,
  one per r2r transform kind (FFTW's `REDFT00/10/01/11` and
  `RODFT00/10/01/11` respectively). These are **unnormalized**, matching
  FFTW's own convention - e.g. `DCT1(DCT1(x)) = x * 2*(N-1)` (DCT-I is
  self-inverse up to that scale); `DCT2`/`DCT3` are each other's inverse
  up to `2*N`; `DCT4`/`DST4` are each self-inverse up to `2*N`; `DST1` is
  self-inverse up to `2*(N+1)`. Get the scale factor wrong and a
  round-trip test will fail by orders of magnitude, not silently drift -
  see `newVMTests.pas`'s `TestDCT*RoundTrip`/`TestDST*RoundTrip` for the
  exact factor per kind, empirically verified there.
- `newVMComplex.pas`/`newVMComplexSingle.pas` (complex): `FFT_R2C`
  (real vector of length N -> FFTW's packed half-spectrum, length
  `N div 2 + 1`, exploiting conjugate symmetry), `FFT_C2R` (the inverse -
  takes the target real length `N` explicitly, since the half-spectrum's
  own length doesn't disambiguate even vs odd `N`), and `FFT`/`IFFT`
  (complex-to-complex, forward/inverse). Unlike the raw DCT/DST functions
  above, these **are normalized** (`FFT_C2R` and `IFFT` divide by `N`), so
  `FFT_C2R(FFT_R2C(x), N) = x` and `IFFT(FFT(x)) = x` hold directly - no
  manual rescaling needed at call sites.
- Marked `overload` throughout, same reason as `Sin`/`Cos`/etc: all four
  units' versions of these names are visible together in
  `newVMTests.pas`, and would otherwise just hide each other.
- **2D** (added 2026-12-22), same two units: `FFT2`/`IFFT2` (complex
  matrix -> complex matrix) and `FFT2_R2C`/`FFT2_C2R(A, Cols)` (real
  Rows x Cols <-> FFTW's half-spectrum, Rows x `(Cols div 2 + 1)` - the
  *column* dimension is the halved one). Both directions at once, zero
  frequency at `[0, 0]`, row-major as FFTW's own 2D layout, so no
  transposing. Normalized like the 1D ones (`IFFT2` and `FFT2_C2R` divide
  by Rows*Cols). A 1 x N or N x 1 matrix gives the 1D transform. Plans come
  from `fftw3.pas`'s `CachedPlan2DD`/`CachedPlan2DF`, in the same cache
  (keyed on both dimensions). **One trap, handled in `FFT2_C2R`:** FFTW
  cannot preserve the input of a multi-dimensional c2r - its planner
  returns nil if asked to - so that plan is built without
  `FFTW_PRESERVE_INPUT` and run on a copy of the spectrum; the caller's
  matrix is untouched, and a test checks it. Without `HAVE_FFTW` the
  fallback is the 1D direct DFT along rows then columns,
  O(R C (R + C)). Tests: 8 per precision in `TVMobjZTests`/`TVMobjCTests`
  (NumPy `fft2`/`rfft2` values, rows-then-columns equivalence, round
  trips for even and odd sizes); 577/577 on the P620 with FFTW and with
  `HAVE_FFTW` forced off (scratch copy of the sources with the define
  commented out - an include file is found beside its source first, so
  `-Fi` alone cannot override `newVMConfig.inc`). Not included: 2D
  transforms on the GPU types.
- **N-D** (added 2026-12-22), same two units: `FFTN(A, Dims)`,
  `IFFTN(A, Dims)`, `FFTN_R2C(A, Dims)`, `FFTN_C2R(A, Dims)`. The types
  are matrices, so **an N-D array is a matrix read through `Dims`**:
  row-major, last index fastest (FFTW's own layout). `Dims = [D0, D1, D2]`
  puts element (i, j, k) at flat position `(i*D1 + j)*D2 + k`, i.e.
  `[i*D1 + j, k]` of a `(D0*D1) x D2` matrix. `FFTN`/`IFFTN` accept any
  shape holding the right number of elements and return the same shape.
  `FFTN_R2C` returns `(D0*..*Dn-1) x (Dn div 2 + 1)` - halved along the
  **last** dimension - and `FFTN_C2R` takes that and returns
  `(D0*..*Dn-1) x Dn`; note that is the shape whatever shape the real
  input had. Unlike `FFT_C2R`/`FFT2_C2R`, `FFTN_C2R` takes the full real
  `Dims`, not just the last size. Normalized like the others. The product
  of all but the last dimension must be below `MaxDim` (2,097,152), since
  it is a row count: 1024 x 1024 x anything fits, 2048 x 1024 x anything
  does not. Plans: `CachedPlanNDD`/`CachedPlanNDF`, same cache, keyed on
  the whole of `Dims`; c2r runs on a copy, as in 2D. Fallback: the 1D
  direct DFT down every line of every dimension. With one or two sizes
  the results equal the 1D and 2D functions' (tested). Tests: 7 per
  precision (NumPy `fftn`/`rfftn` values, 3-D and 4-D round trips, even
  and odd last dimension); 609/609 with FFTW and with `HAVE_FFTW` forced
  off. Not included: transforms over chosen axes only, N-D DCT/DST, N-D
  `FFTShift`.
- **2D DCT/DST** (added 2026-12-22), `newVM.pas`/`newVMSingle.pas`:
  `DCT1_2D` .. `DCT4_2D` and `DST1_2D` .. `DST4_2D` - the 1D transform
  along every row and then every column, the same kind both ways. The
  `_2D` suffix (not `DCT2...` as `FFT2`) because `DCT2` already means the
  type-II transform. **Unnormalized** like the 1D ones, so the scale
  factors multiply: `DCT3_2D(DCT2_2D(x)) = x * 4*Rows*Cols`,
  `DCT1_2D(DCT1_2D(x)) = x * 4*(Rows-1)*(Cols-1)`,
  `DST1_2D` twice `x * 4*(Rows+1)*(Cols+1)`. `DCT1_2D` asserts below
  2 x 2. Plans are `fftw_plan_r2r_2d` through `CachedPlan2DD/F` (which
  took a `Kind` parameter for this); the fallback is `PPr2rTransform`
  along rows then columns. Values agree with SciPy's `dctn`/`dstn`.
- **`DCT1_3D(A, Nx, Ny, Nz)`** (added 2026-12-24), `newVM.pas`/
  `newVMSingle.pas`: the type-I DCT along all three axes of an
  Nx x Ny x Nz grid held row-major with z fastest (any shape with that
  many elements, usually (Nx*Ny) x Nz - `FFTN`'s layout); the result has
  A's shape. **Unnormalized**: twice returns `x * 8*(Nx-1)*(Ny-1)*(Nz-1)`.
  Asserts on a size below 2 or a wrong element count. One FFTW plan,
  `fftw_plan_r2r` (newly bound in `fftw3.pas`) through
  `CachedPlanNDD/F`, which now take a `Kind` and accept `ftR2R` (the
  same kind along every dimension); the fallback is `PPr2rTransform`
  along z, y, x and gives the same values. Only the type-I 3-D transform
  is exposed - it is the one that goes between values at Chebyshev
  points and Chebyshev coefficients (see `demos/Chebyshev/3DChebBVP_FPC`);
  the other seven kinds would be one-line wrappers on the same plan
  call. Tests: 2 in each of `TVMobjTests`/`TVMobjSTests` (equals the 1D
  `DCT1` axis by axis, round trip, argument untouched, any shape; wrong
  size asserts); full suite 651/651.
- **`FFTShift` / `IFFTShift`** (added 2026-12-22), all four types, each in
  its own type's unit: rotate rows and columns so the zero-frequency
  element moves from `[0, 0]` to `[Rows div 2, Cols div 2]`, and back.
  NumPy's `fftshift`/`ifftshift`; the two differ when a dimension is odd.
  A vector is rotated along its length. Meant for a whole spectrum: the
  half-spectrum from `FFT_R2C`/`FFT2_R2C` has no negative column
  frequencies to bring round. Tests for both additions: 7 in each of
  `TVMobjTests`/`TVMobjSTests`, 2 in each of `TVMobjZTests`/
  `TVMobjCTests`; 595/595 on the P620 with FFTW and with `HAVE_FFTW`
  forced off.
- **Plans are cached, not rebuilt per call.** Every FFT/IFFT/R2C/C2R/
  DCT/DST wrapper in all four units gets its plan from `fftw3.pas`'s
  `CachedPlanD`/`CachedPlanF`: built the first time a (transform, length,
  r2r kind, buffer alignment class) combination is seen, then only
  executed - so a new plan is made exactly when e.g. a spectrum display's
  epoch size changes. One lock per FFTW *library* (not per unit) guards
  lookup and planning, since the planner isn't thread-safe and
  `newVM.pas`/`newVMComplex.pas` share libfftw3; executing a cached plan
  needs no lock. Plans are keyed on `fftw_alignment_of` of the caller's
  buffers rather than built with `FFTW_UNALIGNED` - measured: UNALIGNED
  disables FFTW's SIMD kernels and executes 2-3x slower, far more than
  the few us an ESTIMATE re-plan costs. (`newVM.pas`'s DCT/DST had an
  earlier unit-local cache using UNALIGNED; it was replaced by this.)
  Cached plans are out-of-place only - never call them with the same
  buffer as input and output.

Ported the original raw-FFTW3 spectral-differentiation demo
(`/home/howard/projects/Lazarus/fftw3`) to `DCT1` for
`demos/SpectralDiff/` - see the "`demos/`" section below.

### `newvmconfigure.lpr`/`newVMConfig.inc` (platform/library detection, PUREPASCAL fallback)

Every `newVM*.pas` unit's `{$IFDEF UNIX}{$Linklib 'mkl_rt.so'}...{$ENDIF}`
block (and `OneAPI.pas`'s own `mkl_rt.so`/`ippcore.so`/`ippvm.so`/`ipps.so`
ones) previously assumed MKL/IPP/OpenBLAS were simply present, unconditionally,
on any machine that would ever build this project - true on this dev machine,
but not guaranteed elsewhere (a different architecture, a machine without the
Intel oneAPI runtime installed, etc). `{$IFDEF}`/`{$Linklib}` are resolved at
*compile* time, but "is `libmkl_rt.so` actually installed on this machine" is
a fact about the *build* machine - not something the compiler can know on its
own. `newvmconfigure.lpr` bridges that gap:

- It's a small standalone console program (only `uses SysUtils, DynLibs` -
  deliberately no dependency on `cblas.pas`/`OneAPI.pas`/`fftw3.pas`/
  `newVM*.pas` themselves, since it has to build and run on a machine that
  might have *none* of MKL/IPP/OpenBLAS/FFTW installed) - build it once with
  a plain `fpc newvmconfigure.lpr` (no `lazbuild`/`.lpi` needed, unlike the
  rest of this project - see its own header comment for why), then run
  `./newvmconfigure` from the repo root before building `newVMtest.lpi` (or
  after installing/removing any of these libraries on this machine).
- OS and CPU architecture detection is free at compile time via FPC's own
  built-in macros (`WINDOWS`/`LINUX`/`DARWIN`, `CPUX86_64`/`CPUAARCH64`/
  `CPUARM`/`CPUI386`) - the tool just relays them into `PLATFORM_*` defines
  so the generated file documents what it was generated for. Library
  presence is genuinely runtime-only, so it's probed via `LoadLibrary`
  (`DynLibs`) - try to `dlopen` each candidate name, unload again
  immediately if it succeeds - the exact same technique `cblas.pas` already
  uses for OpenBLAS (`TryInitializeCBLAS`/`LoadAddresses`) and `fftw3.pas`
  uses for FFTW, just run once ahead of the real build rather than every
  time the built program starts. IPP requires all three of
  `ippcore`/`ippvm`/`ipps` to be found; FFTW requires both the double
  (`libfftw3`) and single (`libfftw3f`) libraries.
- The result is written to `newVMConfig.inc`: `{$DEFINE HAVE_OPENBLAS}`/
  `HAVE_MKL`/`HAVE_IPP`/`HAVE_FFTW` per library actually found, plus
  `PLATFORM_*` defines, plus a derived `{$DEFINE PUREPASCAL}` set whenever
  *any* of OpenBLAS/MKL/IPP (all three of which the "core" linear algebra of
  all four `TVMobj*` units genuinely calls into - `cblas_*`, `LAPACKE_*`/
  `vd*`/`vsl*`, and `ipps*` respectively) is missing. FFTW absence does
  *not* set `PUREPASCAL` - it drives its own, separate `HAVE_FFTW`-gated
  fallback for DCT/DST/FFT instead (a direct O(N²) evaluation - see "FFT/
  DCT/DST fallback" below), independent of whether OpenBLAS/MKL/IPP are
  present. The generated file uses `//` line comments throughout, never
  a `{ ... }` block comment - Pascal block comments don't nest, so a
  generated (or hand-written) comment that happens to mention a real
  `{$IFDEF ...}` directive by name inside a `{ }` block truncates the
  comment at its first `}` and feeds the rest of the sentence to the
  compiler as code; hit and fixed (in both `newvmconfigure.lpr`'s own
  comment-writing code and in `newVM.pas`'s hand-written header comment
  introducing its `{$I newVMConfig.inc}`) while building this.
- `newVMConfig.inc` is a per-machine build artifact in spirit (regenerate
  it after moving to a different machine or changing what's installed) but
  is currently committed with this dev machine's detected values (all four
  libraries present) as a working default, so a fresh checkout still builds
  out of the box without remembering to run `newvmconfigure` first; the
  binary `newvmconfigure`/`newvmconfigure.exe` itself is `.gitignore`d,
  same as `newVMtest`/`newVMtest.exe`.
- `OneAPI.pas` and `newVM.pas` both `{$I newVMConfig.inc}` near their top
  and additionally gate their pre-existing `{$IFDEF UNIX}{$Linklib ...}`
  blocks on `HAVE_MKL`/`HAVE_IPP` (`OneAPI.pas` for its own MKL/IPP
  `$Linklib`s; `newVM.pas` for its separate `mkl_rt.so`+`pthread`+`m`+`dl`
  preload block - see "External bindings" above for why that one exists).
  Harmless/unchanged on this machine, where both are always found true;
  necessary groundwork for a machine where they aren't.

`newVM.pas` (double-precision real) is the **reference implementation** of
the resulting `PUREPASCAL` fallback - every routine that would otherwise
call into `cblas`/`OneAPI` now has a second, plain-Pascal-only body,
individually `{$IFDEF PUREPASCAL}`-guarded right next to the
library-backed one, so both stay visible side by side rather than one
replacing the other:

- `LinearSolve`/`Invert`/`Det` (the three routines LAPACKE's `dgetrf`
  backed) share a hand-written `PurePascalLU`/`PurePascalLUSolve` pair -
  in-place LU decomposition with partial pivoting, deliberately matching
  `LAPACKE_dgetrf`'s own storage convention (unit lower-triangular `L`
  below the diagonal, `U` on/above it, both packed into one buffer) and
  its 1-based `ipiv` convention, so `Det`'s sign-from-pivots logic
  (`ipiv[i] <> i+1`) and `LinearSolve`'s `A.fIpiv`/`A.LU` caching contract
  work unchanged regardless of which body actually ran. `Invert`'s
  fallback solves `A*X=I` against an identity right-hand side via the same
  two routines, rather than porting LAPACKE's dedicated `dgetri` algorithm.
  A singular matrix surfaces as an exactly-zero pivot (matching
  `LAPACKE_dgetrf`'s `info>0` case) that `Det` multiplies through to a
  correct zero result with no special-casing, same as the library-backed
  version; `LinearSolve`'s fallback has no illegal-argument path to report
  (unlike `LAPACKE_dgesv`), so it always returns 0.
- `fillRandom` has no VSL to call, so it generates via a fixed-seed
  Box-Muller transform over FPC's own `Random()` instead of
  `vdRngGaussian` - reseeding `RandSeed` to the same constant (777) on
  every call preserves the tested contract (`TestFillRandomDeterministic`
  et al: two same-sized `fillRandom` calls produce bit-identical data, via
  `=`) even though the specific values differ from `vdRngGaussian`'s own.
- Every other routine (`MatMult`, `Kron`, `Diag`, `Norm`, `Trace` -
  already a plain loop either way -, `FlipUD`/`FlipLR`,
  `MergeUD`/`MergeLR`, `Reshape`, `Repmat`, `AddScalar`, `SubMatrix`, `Id`,
  `linspace`, `Transpose`, `CopyObj`, all six operators, `mulObj`, and the
  elementwise `Sin`/`Cos`/`Tan`/`Sinh`/`Sqr`/`Sqrt`/`Exp`/`Ln` family) is a
  direct triple/double/single loop or a `Move` in place of the
  `cblas_?copy`/`LAPACKE_?lacpy` call it replaces - no LU dependency
  needed. The elementwise functions call `System.Sin`/`Math.Tan`/etc
  explicitly (rather than bare `Sin`/`Tan`) purely for readability at the
  call site; Pascal's overload resolution already picks the scalar
  `Double` version correctly either way, since the enclosing function's
  own parameter type is `TVMobj`, not `Double` - no actual ambiguity.
- **Verified**, not just written to compile: with `PUREPASCAL` forced on
  in `newVMConfig.inc` (independent of what's actually installed - MKL/IPP/
  OpenBLAS stay linked for the *other* three `TVMobj*` units regardless),
  all 59 of `TVMobjTests`' own tests pass unchanged - the same known-value
  and round-trip checks (`TestMatMultKnownValues`,
  `TestLinearSolveReusesFactorization`, `TestInvertRecoversIdentity`,
  `TestDetKnownValues`/`TestDetSingularIsZero`, `TestKronKnownValues`,
  etc) that already exercise the library-backed path, now exercising the
  plain-Pascal one instead. The full 256-test suite (all five `TVMobj*`/
  `TVMobjI` type test cases together) passes both with `PUREPASCAL` forced
  on and back in its normal (all-libraries-found) state.
- DCT/DST (`r2rTransform` and the 8 `DCT1`..`DST4` functions built on it)
  *do* have a fallback, gated on `{$IFDEF HAVE_FFTW}` rather than
  `PUREPASCAL` - FFTW availability is a separate concern from BLAS/LAPACK/
  IPP, so this uses its own independent define (see `newvmconfigure.lpr`'s
  own header comment and the `newVMConfig.inc` section above). `PPr2rTransform`
  evaluates each of the 8 kinds via its exact FFTW-documented unnormalized
  trigonometric-sum formula directly (e.g. DCT-II: `Y[k] = 2*sum_j
  X[j]*cos(pi*(j+0.5)*k/N)`) - a direct O(N²) summation, not a ported fast
  transform: DCT/DST have no radix-2-simple fast algorithm the way a plain
  complex FFT does (see `newVMComplex.pas`'s own FFT fallback below), and
  this is a fallback path where O(N²) correctness/simplicity is an
  acceptable trade against speed, same rationale as `MatMult`'s own plain
  triple-loop `PUREPASCAL` body above. Verified against the *exact* same
  scale-factor contracts `newVMTests.pas`'s round-trip tests already check
  (e.g. `DCT1(DCT1(x)) = x*2*(N-1)`), run with `HAVE_FFTW` forced off.

The same treatment has since been rolled out to all three sibling units -
`newVM.pas` was the proof-of-concept, not the final scope:

- **`newVMSingle.pas`** (single-precision real) mirrors `newVM.pas`
  routine-for-routine, `Single`-typed throughout (`PurePascalLUS`/
  `PurePascalLUSolveS`, the same fixed-seed-777 Box-Muller `fillRandom`,
  etc) - there's no real conceptual difference from the double-precision
  version, just the element type and the `cblas_s*`/`lapacke_s*`/`vs*`/
  `ippsAddC_32f_I`/etc calls it replaces.
- **`newVMComplex.pas`** (double-precision complex, `TVMobjZ`/
  `TComplex16`) and **`newVMComplexSingle.pas`** (single-precision
  complex, `TVMobjC`/`TComplex8`) needed genuinely new work, not just a
  type-swapped copy: a small block of complex-arithmetic helpers
  (`CAddZ`/`CSubZ`/`CMulZ`/`CDivZ`/`CAbsSqZ` and the `C`-suffixed
  single-precision analogues - plain functions over `TComplex16`/
  `TComplex8`, since those record types have no operator overloads of
  their own outside `TVMobjZ`/`TVMobjC`'s whole-matrix operators)
  underpins everything else in both units:
  - `PurePascalLUZ`/`PurePascalLUC` use `CAbsSqZ`/`CAbsSqC` (magnitude
    *squared*, monotonic in `|z|` so pivot-comparison order is unaffected,
    and cheaper than an actual `Sqrt`) in place of `Abs()` for pivot
    selection, and complex multiply/subtract/divide (`CDivZ`/`CDivC` -
    the standard `a*conj(b)/|b|^2` formula, self-contained rather than
    calling the unit's own later `ReciprocalZ`/`ReciprocalC`, since the LU
    routines have to come before `LinearSolveZ`/`InvertZ`/`DetZ`, well
    before those functions' own position further down each file) in place
    of real division for the elimination step - otherwise an exact
    structural match for `PurePascalLU`/`PurePascalLUSolve`.
  - The elementwise complex transcendentals have no VML equivalent to
    fall back from directly (`vzSin`/`vzCos`/etc take a complex buffer
    in one call; there's no "give me the scalar formula" primitive), so
    each got its own closed-form principal-branch implementation:
    `Exp(a+bi) = e^a(cos b + i sin b)`, `Ln(a+bi) = ln|z| + i*atan2(b,a)`,
    `Sin(a+bi) = sin(a)cosh(b) + i cos(a)sinh(b)`,
    `Cos(a+bi) = cos(a)cosh(b) - i sin(a)sinh(b)`,
    `Sinh(a+bi) = sinh(a)cos(b) + i cosh(a)sin(b)`,
    `Tan(z) = Sin(z)/Cos(z)` (via `CDivZ`, no separate closed form), and
    `Sqrt` via the standard `r=|z|, re=sqrt((r+a)/2),
    im=sign(b)*sqrt((r-a)/2)` principal-square-root construction. `Sqr`
    needed no new formula either way - both the library-backed body
    (`vzMul(A,A,...)`, since MKL VM has no `vzSqr`) and the PUREPASCAL one
    (`CMulZ(A[i],A[i])` in a loop) were already "multiply A by itself".
  - `RealToComplex`/`GetRealPart`/`GetImagPart` (and their `S`-suffixed
    single-precision analogues) - previously a `cblas_?copy` with a
    stride-2 source/destination exploiting `TComplex16`/`TComplex8`'s
    "two contiguous reals" layout - become a plain per-element loop
    reading/writing `.re`/`.im` directly; `SplitComplex`/`SplitComplexS`
    needed no change at all, since they're just a two-line wrapper calling
    the other two.
  - The **mixed** real/complex operators (`TVMobjZ + TVMobj`, `TVMobjZ *
    TVMobj`, etc, and the `C`/`TVMobjS` analogues) needed **no changes** -
    they already delegate to `RealToComplex`/`RealToComplexS` plus either
    the same-type operator or `MatMultZ`/`MatMultC`, so once those have
    PUREPASCAL bodies the mixed operators inherit correctness for free.
  - `EigDecompose`/`EigDecomposeS` (`LAPACKE_dgeev`/`sgeev`) *do* now have a
    `PUREPASCAL` fallback (`PurePascalEigHqr2`/`PurePascalEigHqr2S`), ported
    from a general real-matrix eigenvalue/eigenvector algorithm the user
    supplied in a local `LMath` directory (`LMath/ULineAlgebra/ubalance.pas`,
    `uelmhes.pas`, `ueltran.pas`, `uhqr2.pas`, `ubalbak.pas`) - itself a
    Pascal translation of the classic EISPACK Balance/Elmhes/Eltran/Hqr2/
    Balbak pipeline, the same algorithm family LAPACK's `dgeev` descends
    from. Ported close to line-for-line - including `Hqr2`'s own
    goto-heavy control flow ("a crude translation, many gotos kept" per
    LMath's own comment on it) rather than risk a bug restructuring 400
    lines of QR-iteration into structured control flow - onto local
    1-based-usable scratch arrays (index 0 unused, matching LMath's own
    `Lb=1` convention) that only the outer wrapper converts to/from newVM's
    usual 0-based row-major buffers. `Hqr2`'s own eigenvectors are
    documented unnormalised, unlike `LAPACKE_dgeev`'s unit-Euclidean-norm
    ones, so the wrapper normalises each eigenvector (or a
    complex-conjugate pair's two columns together) before returning, on
    the packed real/imaginary column-pair form both paths share - keeping
    `EigDecompose`'s own unpacking loop identical and correct either way.
  - `FFT_R2C`/`FFT_C2R`/`FFT`/`IFFT` also now have a fallback, gated on
    `HAVE_FFTW` like `newVM.pas`'s DCT/DST above rather than `PUREPASCAL`.
    `PPDirectDFT`/`PPDirectDFTS` evaluate a direct O(N²) DFT - deliberately
    *not* a ported radix-2 fast FFT (e.g. LMath's own `uRegression/ufft.pas`,
    which only handles power-of-two lengths): a direct summation is simpler
    and works for *any* N, matching FFTW's own generality, which matters
    since these functions accept arbitrary vector lengths. `FFT`/`IFFT` call
    it directly; `FFT_R2C` computes only the `N div 2 + 1` needed
    half-spectrum bins; `FFT_C2R` expands the half-spectrum to the full
    N-point spectrum via conjugate symmetry (`X[N-k] = conj(X[k])`, the same
    assumption FFTW's own C2R transform makes) before inverse-transforming.
    One real bug surfaced and fixed while verifying this: `FFT_C2R`'s first
    draft passed the same buffer as both input and output to the direct-DFT
    routine, so later output indices silently corrupted input the loop's
    earlier iterations still needed - caught immediately by
    `TestFFTR2CC2RRoundTrip` failing (`expected: <2> but was: <-1>`) the
    first time this ran with `HAVE_FFTW` forced off; fixed by using a
    separate output array.
- **Verified** the same way as `newVM.pas`: with `PUREPASCAL` forced on for
  all four units simultaneously, the full test suite (262 tests as of this
  writing, across `TVMobjTests`/`TVMobjSTests`/`TVMobjZTests`/`TVMobjCTests`/
  `TVMobjITests` - including `TestEigDecomposeSatisfiesEigenEquation`, which
  under this config now exercises `PurePascalEigHqr2` itself, not
  `LAPACKE_dgeev`, since `EigDecompose` gained its own `PUREPASCAL` branch -
  see above) passes with 0 errors/0 failures, and again passes unchanged
  back in the normal (all-libraries-found) state. Because `HAVE_FFTW` is
  now an independent define from `PUREPASCAL` (see the DCT/DST/FFT fallback
  notes above), all **four** combinations of the two were exercised, not
  just "both on" and "both off": `PUREPASCAL` off/`HAVE_FFTW` off (FFTW
  missing only), `PUREPASCAL` on/`HAVE_FFTW` on (BLAS/LAPACK/IPP missing
  only), and the two uniform states - all 262/262 in every combination.


#### The define set, as it stands now

`newVMConfig.inc` has grown well past the original
`HAVE_OPENBLAS`/`HAVE_MKL`/`HAVE_IPP`/`HAVE_FFTW` + `PUREPASCAL` set
described above, in two directions: more BLAS/LAPACK backends (so a Mac
or an Arm machine with no Intel libraries can still run accelerated
bodies rather than dropping wholesale to plain Pascal), and the two GPU
backends. `newvmconfigure.lpr` probes per-platform candidate name lists
(Windows `.dll` / Darwin `.dylib` + framework paths / Unix `.so`), and
leaves a list empty rather than guessing where a naming convention hasn't
been confirmed against a real install — which is why, for example,
`HAVE_ARMPL` simply never fires on Windows.

Detected directly:

| Define | Means |
|---|---|
| `HAVE_OPENBLAS` | OpenBLAS found |
| `HAVE_ACCELERATE` | Apple Accelerate/vecLib found (Darwin only) |
| `HAVE_ARMPL` | Arm Performance Libraries (`libarmpl_lp64`) found |
| `HAVE_MKL` | MKL found |
| `HAVE_IPP` | all three of ippcore/ippvm/ipps found |
| `HAVE_FFTW` | both double and single FFTW found |
| `HAVE_OPENCL` | OpenCL **and** clFFT both found — gates `newVMCL.pas` |
| `HAVE_METAL` | Metal **and** MPSGraph found **and** AArch64 — gates `newVMMetal.pas` |
| `HAVE_ACCELERATE_LAPACK` | Accelerate's new LAPACK (`$NEWLAPACK` symbols, macOS 13.3+) — `AccelLAPACKE.pas` supplies `LAPACKE_*` over it |

Derived from those:

- **`HAVE_BLAS`** — any of OpenBLAS / Accelerate / ArmPL.
- **`HAVE_LAPACKE`** — a `LAPACKE_*` implementation from MKL, ArmPL
  (which exports a standard `LAPACKE_*` ABI alongside its `cblas_*`
  one), or Accelerate's new LAPACK through `AccelLAPACKE.pas`. Deliberately **narrower than `PUREPASCAL`**: it gates only
  `LinearSolve`/`Invert`/`Det`/`Id`/`EigDecompose` — the routines that call
  `LAPACKE_*` and nothing else — so ArmPL alone can take those off the
  plain-Pascal path while the VML/VSL/IPP-dependent routines
  (`Sin`/`Cos`/…, `fillRandom`, `linspace`/`AddScalar`/`FlipLR`/…) stay on
  their fallback, ArmPL providing no equivalent under matching names.
- **`PUREPASCAL`** — unchanged in meaning: set when *any* of
  OpenBLAS/MKL/IPP is missing.
- **`PUREPASCAL_BLAS`** — a finer-grained sibling, for the subset of
  `newVM.pas` whose library-backed body calls **only** `cblas_*` (no
  LAPACKE/ipps/vd*/vsl*): `MatMult`, `Kron`, `Diag`, `Norm`, `FlipUD`,
  `MergeUD`/`MergeLR`, `Reshape`, `Repmat`, and the `+`/`-`/unary-`-`/
  scalar-`*` operators. Those run their real accelerated body whenever
  *any* CBLAS-compatible backend is present, even on a machine that sets
  `PUREPASCAL` for everything else.

Both `PUREPASCAL` defines follow the same convention as the original: left
**undefined** when a backend is found, never defined to False.

`HAVE_METAL` is explicitly narrowed to AArch64 in the tool rather than
inferred from the frameworks alone — Intel Macs carry both frameworks too,
so their presence isn't itself an Apple Silicon signal.

**Two non-Intel backends now sit behind `cblas.pas`**, which is no longer
just the `h2pas` OpenBLAS binding the "External bindings" section
describes:

- **ArmPL** is wired in through the `CBLASLib` constant, *preferred over*
  OpenBLAS when both are present, and additionally supplies `LAPACKE_*`
  through `OneAPI.pas`'s own `LoadArmPLLAPACKEFunctions` (a
  `GetArmPLHandle`/`ArmPLProc` loader mirroring the MKL one). ArmPL spells
  those symbols `LAPACKE_*` exactly, so unlike the MKL loader the casing
  needs no special handling. When ArmPL is absent these vars are simply
  never assigned and stay nil, which is safe because `HAVE_LAPACKE` gates
  every call site.
  - **On macOS ArmPL is located but refused** (2026-12-25). ArmPL does
    ship for Apple Silicon (26.07: free, installs to
    `/opt/arm/armpl_26.07_flang-22/lib`, exports every `cblas_*` and
    `LAPACKE_*` newVM calls). `ArmPLLocate.inc` (shared by `cblas.pas` and
    `newvmconfigure.lpr`) finds it via `$ARMPL_LIBRARIES`, then the newest
    `/opt/arm/armpl_*`, then the bare name. But its dylib is
    **flat-namespace** (no `MH_TWOLEVEL`), so its calls to its own Fortran
    symbols (`snrm2_`, `slange_`, `dgesdd_`, ...) bind to the first loaded
    image exporting them - Accelerate, which every newVM program on a Mac
    links (`AccelerateSparse.pas`, Metal). Inside newVM "ArmPL" therefore
    runs Accelerate's code, and Accelerate's legacy Fortran ABI returns
    REAL functions as double: with it forced on, 634/638, `NormS`/`NormC`
    and the `_S`/`_C` lange norms returning 0. A ten-line program is
    correct alone and returns 0 once `{$linkframework Accelerate}` is
    added. `newvmconfigure`'s `IsTwoLevelDylib` reads the Mach-O header
    and leaves `HAVE_ARMPL` off for a flat-namespace build (printing a
    NOTE), so a future two-level ArmPL is picked up with no change here.
    Relinking `libarmpl_lp64.a` two-level would fix it but needs a Flang
    runtime the package does not ship. LAPACK on a Mac comes from
    Accelerate's own new LAPACK instead - see "`AccelLAPACKE.pas`" below.
- **Accelerate** is selected as `CBLASLib` on Darwin only when OpenBLAS
  *isn't* present (it defers to OpenBLAS, unlike ArmPL which wins). Two
  awkward details it forces, both handled at the `newVM.pas` call site
  rather than hidden in the binding:
  - Accelerate exposes **classic Fortran LAPACK only** — column-major,
    pointer arguments, trailing underscore (`dgetrf_`/`dgetri_`/
    `dgetrs_`), with no row-major `LAPACKE_*` C wrapper anywhere in the
    macOS SDK. `LinearSolve`/`Invert`/`Det` call these three directly from
    a nested `HAVE_ACCELERATE` guard *inside* their `PUREPASCAL` branch,
    doing the row-major/column-major adaptation themselves; the
    declarations stay a literal, unadapted mirror of the Fortran
    signatures. They're loaded via their own `LoadLibrary` call,
    independent of whatever `CBLASLib` resolved to, so they can't silently
    depend on OpenBLAS having been chosen for the plain CBLAS symbols.
  - **vForce and vDSP stand in for MKL VML and IPP**: `vvsin`/`vvcos`/
    `vvtan`/`vvsinh`/`vvsqrt`/`vvexp`/`vvlog` cover the elementwise
    transcendentals, and `vDSP_vsqD`/`vmulD`/`vrampD`/`vrvrsD`/`vsaddD`/
    `vsdivD` cover `Sqr`/`mulObj` plus the IPP-only routines
    (`linspace`/`FlipLR`/`AddScalar`/the `/` operator). Their calling
    conventions differ from each other *and* from MKL's, so they're worth
    checking against the header before extending: **vForce** takes output
    pointer first, then input, then a **pointer** to the count (the
    reverse of MKL's `vd*(n, x, y)`, with `n` by reference); **vDSP**
    takes everything **by value**, including 8-byte strides and counts.
    One asymmetry: `vDSP_vrvrsD` reverses a single array **in place** (no
    separate src/dst the way `ippsFlip_64f` has), so `FlipLR`'s Accelerate
    body copies the row into the result first and reverses it there.


### `newVMI.pas` (integer index array/matrix)

`newVMI.pas` provides `TVMobjI`, an integer-valued companion to the four
`TVMobj*` types above, for index operations (pivot vectors, index lists)
rather than linear algebra. It mirrors as much of the "core object shape"
(see above) as MKL/IPP's integer support allows - `create`, `Element[r,c]`
(via its own `calcoffsetI`), `writeMatrix`, `DataPtr`, `Rows`/`Cols`,
`fillRandom`, `Id`, `Transpose`, `CopyObjI`, `linspace` - plus `Gather`
(see below), which has no analogue in the other four units - but is
*deliberately not* a fifth member of the four-way duplicated family above:
there is no `MatMult`/`LinearSolve`/`Invert`, no operator overloads, and no
elementwise VML functions, since BLAS/LAPACK/VML have no integer datatype
to back them with.

Where the underlying library has no integer entry point, the method falls
back to a plain Pascal loop instead of an MKL/IPP call, unlike the other
four units' equivalents:
- `Id` and `Transpose` are plain loops - there is no `LAPACKE_?laset` or
  `MKL_?imatcopy` for integers (only s/d/c/z exist for the latter).
- `fillRandom(loBound, hiBound: Integer)` - unlike the other units'
  no-argument `fillRandom` (always fixed-seed continuous N(0,1)), integers
  have no such continuous fill, so this takes explicit bounds and generates
  fixed-seed (777) uniform integers in `[loBound, hiBound)` via MKL VSL's
  `viRngUniform` - the integer analogue of `vdRngGaussian`/`vsRngGaussian`.
- `linspace(Start, increment: Integer)` - integer arithmetic sequence via
  IPP's `ippsVectorSlope_32s`, the integer sibling of
  `ippsVectorSlope_64f`/`_32f` used by `newVM.pas`/`newVMSingle.pas`.
- `CopyObjI` - via IPP's `ippsCopy_32s`, the integer sibling of
  `ippsCopy_64f`.

**Gotcha, confirmed against the real `ipps.h`:** unlike
`ippsVectorSlope_64f`/`_32f` (whose `offset`/`slope` match the output
type), `ippsVectorSlope_32s`'s `offset`/`slope` parameters are `Ipp64f`
(**Double**), not `Ipp32s` - only the destination buffer is `Ipp32s`
(`PInteger`). Declaring them as `Integer` compiles fine but silently
corrupts the result (observed: asking for `linspace(10, 2)` produced
`46241` instead of `10` in element 0) rather than raising any error,
because it's a calling-convention/register-class mismatch, not a type
error the compiler can catch. If a future integer-typed IPP/MKL binding
misbehaves the same way (right value shape, wrong values), check the real
header for this pattern before assuming the bug is somewhere else.

`newVMI.pas` also declares `TVMCompareOp` (`cmpEQ`/`cmpLT`/`cmpLE`/
`cmpGT`/`cmpGE`) here rather than duplicating it in each real unit, since
two same-named enums declared in units used together (as `newVMTests.pas`
does — `uses ... newVM, newVMSingle, ... newVMI`) would collide. See
"`Find`/`Gather` (element search)" below for what uses it.

### `Find`/`Gather` (element search)

`newVM.pas`/`newVMSingle.pas` each declare `Find(const A: TVMobj*; Op:
TVMCompareOp; Value: Double/Single): TVMobjI` (marked `overload`, same
reason as `Sin`/`Cos`/etc above — both units' versions are visible
together in `newVMTests.pas`). It compares every element of A against
Value using Op and returns a same-shape `TVMobjI` with 1 where the
criterion holds, 0 elsewhere. No IPP/MKL primitive produces a comparison
mask — IPP's `ippsThreshold*` family clips values in place, it doesn't
emit a 0/1 mask — so this is a plain element loop, same rationale as this
unit's own `Id`/`Transpose` loop fallbacks. Both real units `uses newVMI`
for `TVMobjI`/`TVMCompareOp` (no cycle: `newVMI.pas` doesn't depend on
either real unit).

`Gather(const A: TVMobjI): TVMobjI`, in `newVMI.pas` itself, is the
complement — typically fed `Find`'s output, it returns a 1-row `TVMobjI`
containing the row-major linear index (`calcoffsetI` convention) of every
non-zero element of A, in ascending order. Also a plain loop (no MKL/IPP
compaction primitive exists either). It lives here rather than in the
real units since it operates purely on `TVMobjI`. Asserts if A has no
non-zero elements, since `TVMobjI.Create` disallows a zero-length result
— there is no "empty index list" representation in this type.

### `newPolymath.pas` (`TPolynomial`, and least-squares fitting over `TVMobj`)

`newPolymath.pas` is a polynomial type - `TPolynomial`, a record holding
`P(x) = a0 + a1*x + ... + an*x^n` as a dynamic array of `Double`
coefficients, `FCoeff[i] = ai`, with arithmetic/calculus/division
operators and methods on it (see its own header comment). It was written
as a Delphi unit ("Modern Delphi Polynomial Mathematics Library") and
brought into this repo to gain one thing from newVM: a least-squares fit
to data held in a `TVMobj` vector. Two consequences of that origin are
worth knowing before touching it:

- **It is `{$mode delphi}` but was never compiled by FPC before `Fit`
  was added**, and three things had to change to get it through:
  `System.SysUtils`/`System.Math`/`System.Generics.Collections` become
  the plain FPC unit names (FPC has no default unit-scope mapping
  without `-FN`); the record helper's `DivideBy` has to be called as
  `Self.DivideBy` from inside the record's own `Modulus` method (FPC
  doesn't search helpers for a bare identifier there); and the unit is
  named `newPolymath` to match its filename, as every other unit here
  does, so a case-sensitive filesystem can find it.
- **FPC does not hand a record-returning function a fresh, zeroed
  `Result`.** `Result` is the caller's destination variable (or a reused
  temporary) by hidden reference, so `SetLength(Result.FCoeff, N)` keeps
  whatever coefficients were already there. Every routine that
  accumulated into, or only partly filled, its result (`Add`,
  `Subtract`, `Multiply`, `Shift`, `Reverse`) silently relied on zeros
  and had to be changed to build into a local array and assign it to
  `Result.FCoeff` at the end - which as a side effect makes `P := P * Q`
  safe when `Result` aliases an operand. Found, not reasoned out: a
  probe program showed `P*Q` with stale low-order terms and `DivideBy`
  looping forever on a `Shift` result with garbage in it, and the FPCUnit
  runner hung in the first `DivideBy` test. The remaining "function
  result variable of a managed type does not seem to be initialized"
  warnings on `Zero`/`One`/`Negative`/scalar `Multiply`/`Integral` are
  benign - those assign every element after `SetLength`, in place, with
  the same index on both sides.

**`TPolynomial.Fit(const X, Y: TVMobj; Degree: Integer): TPolynomial`**
(a static class function, alongside `Zero`/`One`) fits a polynomial of
the given degree to the `N` points `(X[i], Y[i])` in the least-squares
sense. `X` and `Y` are vectors - row `(1,N)` or column `(N,1)`, same
vector-only convention as `DCT1`/`Norm` - of equal length, and
`0 <= Degree <= N-1`: at `N-1` the fit is exact interpolation (for
distinct `X`), at 0 it is the mean of `Y`. Neither input is modified.
Argument errors raise `EArgumentException`/`EArgumentOutOfRangeException`
rather than `assert`, following this unit's own exception-based
convention rather than newVM's assert one; a rank-deficient design
matrix raises `EMathError`.

- **Library-backed (`HAVE_LAPACKE`)**: `LAPACKE_dgels` on the
  `N x (Degree+1)` row-major Vandermonde matrix `[1, x, x^2, ..., x^d]` -
  a QR factorisation of the design matrix itself, far better conditioned
  than the normal equations (condition number of `V` rather than
  `V'V`). `dgels` wants the right-hand side sized `max(N, d+1) = N` and
  overwrites both array arguments, so `Fit` works on copies (checked by
  `TestFitLeavesInputsUntouched`); the solution comes back in the first
  `d+1` entries. `lapacke_dgels` is a new binding, added to all five
  places in `OneAPI.pas` (Unix MKL `external`, the Unix-no-MKL/ArmPL
  type+var+loader, the Windows type+var+loader) - the "22 LAPACKE_*
  entry points" the ArmPL comments count is now 23. Gated on
  `HAVE_LAPACKE` (not `PUREPASCAL`) because it needs real LAPACK and
  nothing else, same as `LinearSolve`/`Invert`/`Det`.
- **Fallback (no `HAVE_LAPACKE`)**: the normal equations, ported from
  LMath's `PolFit` (`LMath/uRegression/upolfit.pas`): the
  `(d+1)x(d+1)` matrix of power sums `V[i,j] = sum x^(i+j)` is Hankel,
  so only its first row (`x^0..x^d`) and last column (`x^(d+1)..x^(2d)`)
  are accumulated and the rest copied along the anti-diagonals, exactly
  as LMath does, with `B[i] = sum x^i*y` on the right. Solved with
  newVM's own `LinearSolve` in place of LMath's `LinEq`, so it routes to
  whichever LU this machine has (Accelerate's `dgetrf_`, or
  `PurePascalLU`) and the unit carries no linear algebra of its own.
  There is deliberately no Accelerate `dgels_` branch: on a Mac without
  MKL the fallback already gets a real LU via `LinearSolve`, and the
  normal equations are adequate at the modest degrees a fit to `N`
  points sensibly uses.
- **Weighted overload `Fit(X, Y, W, Degree)`** minimises
  `sum W[i]*(P(X[i])-Y[i])^2`. `W` is a vector of plain non-negative
  weights, one per point (either vector shape, like `X`/`Y`); a zero
  weight drops its point, a negative one raises `EArgumentException`.
  This is weights, **not** the standard deviations LMath's `WPolFit`
  takes (it forms `w = 1/S^2` itself). Both overloads call one private
  `FitImpl` taking `W` plus a `Weighted` flag, so the two backends
  aren't duplicated. (Not a `PDouble`-or-nil parameter, which was the
  first attempt: `PDouble` names System's type in the interface but
  cblas's own `Pdouble` alias in the implementation, where the LAPACKE
  units are `uses`d, and FPC rejects the method header as not matching
  any declaration - a trap for any record method here whose signature
  mentions `PDouble`.) On the `dgels` path row `i` of the
  design matrix and of `Y` are scaled by `sqrt(W[i])`, turning the
  weighted problem into an ordinary one; on the normal-equations path
  every power sum and right-hand-side term carries `W[i]`, exactly as
  `WPolFit` does.
- **Residual-returning overloads** `Fit(X, Y, Degree, out Residuals)`
  and `Fit(X, Y, W, Degree, out Residuals)` return the same polynomial
  plus `Y[i] - P(X[i])` as a `TVMobj` in `Y`'s shape (X's and Y's may
  differ - one a row, one a column - so they are indexed flat). The
  residuals are raw differences, not weight-scaled, so a point given
  weight 0 still shows its distance from the curve. They are thin
  wrappers: the matching fit, then the public `Residuals(X, Y)` method,
  which works on any polynomial. An intercept fit's unweighted residuals
  sum to zero, which `TestFitResidualsKnownValuesSumToZero` checks.
- **Standard-error overloads** `Fit(X, Y, Degree, out Residuals, out
  StdError)` and the weighted twin add the standard error of the
  regression - the residual standard error `s = sqrt(SSR/(N-(d+1)))`,
  one number for the fit, **not** per-coefficient standard errors
  (those would need the covariance matrix, i.e. LMath's `V`, which
  isn't computed). Weighted: `sqrt(sum w*r^2 / (N+ - (d+1)))` with `N+`
  the points of positive weight, R's `lm` convention of dropping
  zero-weight observations from both the sum and the degrees of
  freedom. At zero degrees of freedom (the interpolating `Degree=N-1`
  fit) it returns `NaN` rather than raising, so the full-degree fit
  stays usable; callers test it with `IsNan`. Computed by a private
  `StdErrorOf` over the residuals, after the residual-returning overload.
- **`Evaluate(const X: TVMobj): TVMobj`** is the vector form of the
  scalar `Evaluate(X: Double)` (both marked `overload`): Horner's method
  on every element of `X`, returning a `TVMobj` of the same shape - any
  shape, not only vectors, since it's elementwise - so a `Fit` can be
  evaluated on a whole plotting grid in one call. A plain loop, like
  `Trace`/`Find` in newVM: there is no BLAS/VML polynomial primitive, and
  vectorising each Horner step as a whole-buffer axpy would cost one
  pass over `X` per coefficient for nothing. No backend gating needed.
- `Fit` returns through `TPolynomial.Create`, so trailing coefficients
  within `DefaultTolerance` (1e-12) of zero are trimmed like any other
  polynomial here - a fit that comes back of lower degree than asked
  for simply had a negligible leading coefficient.
- **Tests**: `TPolynomialTests` in `newVMTests.pas` - a few checks of
  the pre-existing arithmetic (`+`, `*`, `Evaluate`, `Derivative`,
  `DivideBy`/`Modulus`, since none of it had run under FPC before),
  then `Fit` against known values rather than hard-coded solver output:
  an exact quadratic recovered from 5 points, a degree-`N-1` cubic that
  interpolates all 4 points, a degree-1 line checked against the
  closed-form slope/intercept (`Sxy/Sxx`), degree 0 as the mean, the
  same quadratic from column vectors, inputs left untouched, the
  four argument-error paths, the weighted overload (a common weight
  reproduces the unweighted fit, a zero weight drops a point to a
  closed-form 9/7 line, degree 0 is the weighted mean, negative/miscounted
  weights raise), the residual-returning overloads (zero residuals on an
  exact fit with Y a column and X a row, the known -0.1/0.8/-1.3/0.6 line
  residuals summing to zero, a dropped point's raw -13/7 residual under
  weights), the standard-error overloads (`sqrt(1.35)` for the line,
  0 for the exact quadratic, `NaN` for the interpolating fit, `sqrt(2/7)`
  weighted with a zero-weight point dropped), and the `TVMobj` `Evaluate` overload (agrees
  with the scalar one elementwise, keeps a 2x3 shape, zero polynomial). Verified both ways: 321/321 with
  `HAVE_LAPACKE` on, and again with it forced off in `newVMConfig.inc`
  so `Fit` ran the LMath-derived normal-equations path through
  `PurePascalLU`. One gotcha for repeating that: force `HAVE_LAPACKE`
  off **and** `PUREPASCAL` on together. `PurePascalLU`/`PurePascalLUSolve`
  are only compiled under `PUREPASCAL`, but `LinearSolve`/`Invert`/`Det`
  call them under `{$IFNDEF HAVE_LAPACKE}` (minus the Accelerate case),
  so "no LAPACKE, not PUREPASCAL" fails to compile with "Identifier not
  found PurePascalLU". The configure tool can never emit that pair (no
  MKL/ArmPL always sets `PUREPASCAL` too), so it only bites a hand edit.

### `newVMData.pas` (`TVMDataTable`) and `newVMstats.pas` (statistical models)

Added 2026-12-06. Two more companion units, double precision only, with
no backend gating of their own: they call nothing but `newVM.pas`'s
public interface, so they build wherever it does.

**`newVMData.pas`** - `TVMDataTable`, a data-frame: named columns of equal
length, each **continuous** (`Double`, `NaN` = missing) or **categorical**
(an integer code per row into the column's own level labels, -1 =
missing). A record over dynamic arrays like `TVMobj`, so assignment
aliases; `Clone` copies. It has no plain fields (the row count is the
first column's length), so a local needs no constructor.

- `LoadCSV`/`FromCSVText`: RFC 4180 (quotes, doubled quotes, delimiters
  and line breaks in quotes, CRLF, UTF-8 BOM). The delimiter is detected
  from the first line (comma, semicolon, tab). A column is continuous
  when every non-missing cell parses as a number, else categorical with
  **sorted** levels. Missing: empty, `NA`, `N/A`, `NaN`, `null`. A column
  of integer codes loads as continuous - call `AsCategorical` on it.
- Out: `Numeric(name)` is an `(N,1)` `TVMobj`, `Codes(name)` an `(N,1)`
  `TVMobjI`. Rows: `SelectRows(mask)` takes what `Find` returns;
  `CompleteCases`, `SortBy`, `RowsWhere`. `DesignMatrix` does treatment
  coding. `Relevel` sets the reference level.
- **Training and test sets** (added 2026-12-06):
  `TrainTestSplit(out Train, Test, TrainFraction = 2/3, Seed = 0,
  StratifyBy = '')` shares the rows out at random, each set keeping the
  table's row order; `TrainTestMask` is the same split as a mask (1 =
  training) for `SelectRows`.
  - **Seed 0 is a new split on every call** (the user asked for this):
    one unit-wide stream, started from the clock and process id on first
    use. Any other seed repeats its split, on every platform. The
    generator is the unit's own (Knuth's 64-bit LCG), so it neither
    reads nor disturbs `RandSeed`.
  - `StratifyBy` names a column (categorical, or a continuous one's
    distinct values; missing is a value). Each value's rows are shared
    out in the same proportion. The running total is held at
    `TrainFraction` of the rows so far, so the whole is right and no
    group is more than a row from its share.
  - Neither set is ever empty. A comparison with NaN traps in FPC, so
    the group test checks `IsNan` first.
- Errors: index/shape errors assert; anything that depends on the data or
  the file raises `EVMData`.

**`newVMstats.pas`** - `FitLM`, `FitGLM` (Gaussian, binomial, Poisson,
gamma; identity/log/logit/inverse), `FitGAM` and `FitLoess`. The first
three take a table and a formula, `'y ~ x + group + s(z) + s(w, k=15)'`
(`.` = every other column, `- 1` drops the intercept; column names may
contain spaces but not `+ - : * ^`), or matrices, and
return one record type, `TVMModel`. `Summary`, `Residuals`,
`CooksDistance`, `Predict`, `SmoothCurve`, `ROCCurve`; also sample
statistics (`SampleMean` .. `SampleCor`, so named because `Math.Mean`
would hide a `Mean` here depending on `uses` order), `QQNormal`,
`Histogram`, and the normal/t/chi-squared/F distributions.

- **Interactions** (added 2026-12-06): `a:b` is the product of two or
  more columns' design columns (`tkInteraction`), and `a*b` expands to
  `a + b + a:b`, for any number of operands. Terms are fitted lowest
  order first, otherwise as written. A factor in an interaction is
  treatment-coded when the term without it is in the model and gets a
  column for every level otherwise (R's rule): `g*x` gives a slope and
  its differences, `g + g:x` a slope for each group. Coefficients are
  named `gb:x`; the first variable varies fastest. No `^`. `y ~ a:b`
  alone, or a factor combination with no rows, is rank deficient and
  raises, where R would drop a column.
- **Smooths in interactions** (same day, `FitGAM`): one part of an
  interaction may be `s()`. `s(x):g` is a smooth of x for each level of
  factor g (mgcv's `by=`), and `s(x):z` is z times a smooth of x.
  - Each is its own `tkSmooth` term with its own penalty, `Lambda`,
    edf and test, so `SmoothCurve`, `PlotSmooth` and `Summary` treat
    it like any smooth. `Vars`/`VarLevel`/`ByData` hold what multiplies
    it; `SmoothLabel` gives `s(x):gb` (`SmoothName` is still `x`).
  - Every one is centred over the rows it acts on, so the plain term
    must be beside it: `g + s(x):g`, `z + s(x):z`. That differs from
    mgcv, which leaves a continuous-`by` smooth uncentred.
  - The factor rule is the same as above with `s(x)` as the margin:
    `s(x)*g` is `s(x) + g + s(x):g`, where only the levels after the
    first get a smooth, of the difference from `s(x)`.
  - All levels share knots over x's whole range. Only one smooth in an
    interaction (no tensor products).
  - Partial residuals for such a smooth are its own rows only, with the
    residual divided by the multiplier.
  - On the A&E data, `s(Respiratory Rate):Conscious Level` gives
    deviance 4360.5, AIC 4400.4 (GAM 4401.1), edf 20.0, ROC area 0.749.
- **Testing a model on other rows** (added 2026-12-06):
  `EvaluateModel(M, Test, Threshold = 0.5, CalGroups = 10)` predicts the
  rows of `Test` and compares them with its response column, returning a
  `TVMEvaluation`. Overloads: `(M, X, Y)` for a matrix-fitted model,
  `(M)` for the rows it was fitted to (`InSample`), and
  `EvaluatePredictions(Observed, Predicted, Family, ...)` underneath.
  - Every family: bias (predicted - observed), MAE, MSE, RMSE,
    R-squared about the evaluated rows' own mean, correlation, and the
    family's deviance (NaN when a value is outside its range).
  - Binomial with a 0/1 outcome (`IsBinary`): ROC area with Hanley &
    McNeil's standard error and 95 % interval, Brier score, log loss,
    calibration intercept and slope (a logistic regression of the
    outcome on the logit of the prediction, both fitted together, by
    `FitGLM`), `CalGroups` equal-size groups by predicted probability
    with the Hosmer-Lemeshow statistic, and the 2 x 2 table with
    accuracy, sensitivity, specificity, PPV, NPV, precision, recall and
    F1 at `Threshold` (prediction >= threshold is a 1). `Precision` and
    `Recall` are PPV and sensitivity under their other names.
    `Precision0`/`Recall0`/`F10` are the same for class 0 (NPV and
    specificity), and `Macro...`/`Weighted...` average the two classes
    as scikit-learn's `classification_report` does (an undefined class
    figure counts as 0). Default thresholds differ: scikit-learn's
    `predict` cuts at 0.5, and its weighted averages sit near 0.7 on the
    A&E data where class 1 alone gives about 0.5-0.6.
  - Hosmer-Lemeshow degrees of freedom are the number of groups for new
    data and two fewer for the fitted rows.
  - Rows with no prediction (a missing value, an unseen factor level) or
    no observed value are left out and counted in `NDropped`. Prior
    weights are not used.
  - `Summary(E)` prints one; `EvaluationTable(Evals, Names)` sets
    several side by side. `YoudenThreshold(M)` or `(Score, Outcome)` is
    the cut with the greatest sensitivity + specificity; choose it on
    the training rows.
  - A two-level categorical response is read as its codes, so the test
    table's levels must be in the model's order, as the halves of one
    split are.
- **`SmoothAtValues(M, Index, XValues, out Fit, SE)`** (added
  2026-12-06 for `demos/a&e cutpoints`): a smooth and its standard error
  at given x values, e.g. at each observation, where `SmoothCurve` only
  does an even grid. Values outside the fitted range take the end value.
- **One engine** (`FitEngine`) does LM, GLM and GAM. Each IRLS step is a
  Householder QR of `sqrt(W) X`. The n x p problem is reduced to the
  p x p `R0`, and the penalties go underneath as extra rows for a
  second, small QR.
- **LAPACK/BLAS path** (added 2026-12-06, `STATS_LIB` = `HAVE_LAPACKE`
  and `HAVE_BLAS`; run-time switch `StatsUseLibraries`, default True;
  `StatsLibrariesInUse` also needs `InitializeCBLAS` to have been
  called). Every step keeps its plain-Pascal body beside it, which other
  builds (a Mac on Accelerate) use.
  - QR: `LAPACKE_dgeqrf` + `dormqr` (`ColQR`). The weighted design is
    filled **column-major** for it, so LAPACKE has no n x p transpose to
    make.
  - `dtrtri` for the inverse of R; `dtrmm`/`dgemm`/`dsyrk`/`dgemv`/
    `ddot` for the edf, tr(V S), covariance, leverages (X RInv in one
    `dtrmm`), the linear predictor and `Predict`'s standard errors.
  - Smooth tests: `dsyrk` on the term's columns of X in place, `dpotrf`
    (falling back to the Pascal Cholesky when a pivot needs its floor)
    and `dsyev` in place of Jacobi.
  - Five new LAPACKE bindings in `oneapi.pas`, in all five places:
    `dgeqrf`, `dormqr`, `dtrtri`, `dpotrf`, `dsyev` (28 now).
  - **Timings** (`newVMstatsbench.lpr`, plain `fpc -O2 -Fu. -Fi.`; P620
    with the Threadripper PRO 5995WX, 64 cores, fitted by 2026-12-10,
    boost on, `performance` governor; MKL LAPACK + OpenBLAS, 64 threads
    each; Pascal s / library s, second of two runs that agreed within a
    few per cent):
    LM 200,000 x 51: 1.57 / 0.45. LM 200,000 x 201: 23.2 / 1.61.
    Logistic 100,000 x 51: 1.84 / 0.41. Gaussian GAM 50,000 rows, 77
    coefficients: 0.95 / 0.13. Binomial GAM, same: 3.35 / 0.42.
    Gaussian GAM 20,000 rows, 233 coefficients: 3.19 / 0.19. Binomial
    GAM, same: 12.1 / 0.51. `Predict` with standard errors, 20,000 x
    233: 2.84 / 0.04. The two paths' coefficients and standard errors
    agree to 4e-14.
  - **Earlier timings** (2026-12-06, "P620, 32 threads"; the processor
    and settings then were not recorded): 1.75 / 0.47, 24.3 / 1.79,
    2.02 / 0.41, 1.01 / 0.15, 3.65 / 0.44, binomial GAM 233
    coefficients 12.7 / 0.49, `Predict` 3.20 / 0.05. So the Pascal path
    is 4-14 % faster now and the library path much the same: these
    problems are too small for 64 cores. The A&E GAM went from 220 to
    114 ms with the library path (not re-timed).
  - Loess, the distributions and the sample statistics are unchanged.
- **`Math.Max`/`Min` return a Single** when one argument is a Double and
  the other a literal a Single holds exactly (`Max(x, 0)`, `Min(s, 1)`).
  Found here: `Sqrt(Max(Vr, 0))` had left `Predict`'s and `SmoothCurve`'s
  standard errors with seven digits, and `Min(Span, 1)` could change a
  loess window by a point. `MaxD`/`MinD` replace them.
- **A fit with no residual at all** (deviance exactly 0, which the
  library QR produces where the Pascal one left 1e-30): standard errors
  0, `Stat` and `PValue` NaN, log-likelihood +Infinity.
- **Smooths** are P-splines: cubic B-splines on K equally spaced knots, a
  second-difference penalty, and a sum-to-zero constraint absorbed with
  a Householder reflector (`HouseV`, kept in the term for prediction).
  A smooth is constant outside its data's range.
- **Smoothing parameters** by the generalised Fellner-Schall update
  (Wood & Fasiolo 2017), one per IRLS step: `lambda <- phi (rank -
  lambda tr(V S)) / (b'Sb)`. It maximises REML. Each penalty is first
  scaled to its block of X'X, so the reported `Lambda` is on that scale.
- **Checked** against independent numpy/scipy code (scratch, not in the
  repo): LM, weighted LM, logistic and Poisson coefficients and standard
  errors to 1e-11; loess (direct, and robust) to 3e-11; the Gaussian
  GAM's two smoothing parameters and edf against a Nelder-Mead
  maximisation of the REML criterion to 7 digits.
- **The standard errors were one IRLS step behind** at first (4e-6 out
  in a test against binary-row data): R held the weights of the step
  before convergence. `FitEngine` now refactorises at the solution.
- **The smooth-term test** is a Wald statistic on the covariance of the
  fitted function `Xj b` (through the Cholesky factor of `Xj'Xj`), its
  inverse cut to rank `round(edf)`. Cutting in coefficient space instead
  kept the wiggly directions and dropped the trend: respiratory rate in
  the A&E data came out at p = 0.63 beside z = 12 in the logistic model.
  It is approximate, and simpler than mgcv's.
- `JacobiEig` needs `Theta^2` guarded: FPC traps the overflow.
- **Loess** is one predictor, fitted directly at each point (no kd-tree
  interpolation, so it matches R's `surface = "direct"`), degree 0-2,
  tricube, optional bisquare robustness iterations. `ENP` is tr(L) and
  `Sigma` uses R's one-delta, `n - 2 tr(L) + tr(LL')`.
- FPC trap met in the tests: `0.625 / 5.25` is folded in **single**
  precision, since both literals are exact singles (1.5e-8 out). Write
  such a constant as a ratio of integers.

**`Graphs/uVMStatPlots.pas`** draws the modelling plots on a `TVMPlot2D`:
residuals vs fitted, normal Q-Q, scale-location, residuals vs leverage,
Cook's distance, residual histogram, observed vs fitted, a GAM smooth
with its band, loess with its band, ROC, and for evaluations
`PlotROCCompare` (several ROC curves on one plot) and `PlotCalibration`
(observed rate against mean prediction by group). It is apart from `newVMstats`
so the statistics need neither the LCL nor OpenGL. For it, `TVMPlot2D`
gained **`SetSeriesData(Index, X, Y)`**: one series' own X and Y in bulk,
leaving the others alone (`SetData` shares one X; `PlotXY` refits the
bounds per point).

**Tests**: `TVMDataTests` (14) and `TVMStatsTests` (41) in
`newVMTests.pas`, every expected value a closed form or an identity
(group means, a 2x2 table's log odds ratio and its standard error, a
polynomial a local fit must reproduce, leverages summing to the edf).
385/385 with all libraries (one test fits with both paths and
compares them). The split and evaluation tests (seven, added later on
2026-12-06) use closed forms and the score equations: in sample, a
logistic fit's mean prediction is the observed rate and its calibration
intercept and slope are 0 and 1. Before those seven, also 377/377 with `PUREPASCAL` forced on
(newVMstats still on its library path, since `HAVE_LAPACKE` and
`HAVE_BLAS` stay defined), and with `PUREPASCAL` on and `HAVE_LAPACKE`
off together, where newVMstats has no library path compiled in and its
fits run wholly in Pascal (2026-12-06).

### `newVMode.pas` (ODE integration)

Added 2026-12-12. Steppers for `dy/dt = f(t, y)` on `(N,1)` `TVMobj`
columns, gathered from the demos, plus RK45 and a sparse Rosenbrock
method. Double precision, `{$mode
Delphi}`; the unit's header says which to use when. The right-hand side
is a method, `function(t; const y): TVMobj of object`, returning a new
vector (in an objfpc unit pass it with `@`).

- **Adaptive** (`TODEOptions` in: `RelTol`, `AbsTol`, `FirstStep`,
  `MinStep`, `MaxStep`, `MaxSteps`, `OnStep`; `TODEStats` out; result a
  `TODEStatus`). Error test per component: `|e| <= AbsTol + RelTol
  max(|y|, |y new|)`. To integrate in pieces set `FirstStep` to the
  last `Stats.NextStep`.
  - `RK45`: Dormand-Prince 5(4), first-same-as-last.
  - `Rosenbrock(F, Jac, ...)`: Kaps-Rentrop with Shampine's parameters,
    dense; `Jac = nil` uses forward differences (and for df/dt).
  - `RosenbrockSparse(F, Jac, Mass, ...)`: the same for
    `M dy/dt = f` with a sparse Jacobian and optional sparse mass
    matrix (`NoMass` for the identity). `M/(gamma h) - J` goes to a
    `TPardisoFactor`; `Refactor` while the pattern is unchanged
    (checked), a new analysis otherwise. The dense and sparse methods
    share one step routine (`KapsRentrop`) through a small solver class.
- **Fixed step, explicit**: `RK4Step`, `SSPRK3Step`, `IntegrateFixed`.
- **Fixed step, `dy/dt = L y + N(t, y)`** (classes made for one dt;
  `Step`, `Advance`; the constructor takes N, or the whole f with
  `FullRHS = True`): `TLawsonRK4`, `TETDRK4`, `TStrangRK4`, `TSBDF2`
  (first step semi-implicit Euler), and `TSBDF2Sparse` (sparse L and
  mass matrix, two `TPardisoFactor`s).
- **On a two-dimensional field** (added 2026-12-12): the state is a
  matrix U (Ny, Nx) and the linear part is `Ly U + U Lx'` (flattened:
  `Kron(Ly, I) + Kron(I, Lx)`), so nothing of size (Nx Ny)^2 is formed.
  `Create(Lx, Ly, F, Dt, FullRHS)`; F takes and returns the field.
  - `TLawsonRK4Tensor`, `TStrangRK4Tensor`: `exp(h L) U =
    exp(h Ly) U exp(h Lx)'`, two small `MatExp`s. Sound for any Lx, Ly.
  - `TETDRK4Tensor`, `TSBDF2Tensor`: phi functions and inverses of L do
    not factorise, so these work in the eigenvectors of Lx and Ly
    (`EigDecompose`, complex), where L multiplies by
    `lambda_y(i) + lambda_x(j)`. `EigCondition` is the larger 1-norm
    condition number of the two eigenvector matrices; rounding error
    grows with it, so not for Chebyshev differentiation matrices.
    The unit now uses `newVMComplex`.
  - `RK45` takes a state of any shape (the column assert is gone for
    it; `Rosenbrock` keeps it). `RK4Step`/`SSPRK3Step` always did.
  - **Symbol, modes, transforms, variable step** (same day, for
    `Benney2D`): the eigen classes also take
    `CreateSymbol(Lx, Ly, Symbol, ...)`, L being any function
    `Symbol(lx, ly)` of the two eigenvalues (a mixed d4/dx2dy2 term);
    `CreateModes(Vx, Wx, Vy, Wy, Symbol, ...)`, the eigenvectors and
    eigenvalues given; and `CreateTransforms(Nx, Ny, Wx, Wy, Symbol,
    ToModes, FromModes, ...)`, the caller's own transforms (FFTs; the
    mode array may be a half spectrum). `SetSymbol` changes it later.
    `TSBDF2Tensor` has `Start`, `Trial(h, out Err)` and `Accept` for a
    step chosen from the error estimate (the gap to a quadratic
    through three levels, x 2/11; -1 for the first two steps); its
    history is kept in mode space with the right-hand side as given,
    so a new symbol or step costs nothing. `Step` keeps its own
    history: after changing U by hand call `Restart`.
  - **Trial is one loop over the modes.** Written with `TVMobjZ`
    operators (a dozen 67 kB temporaries a step) it took 2 ms a step
    on a 65 x 65 mode array, more than the right-hand side.
  - Tests (4 more, 416/416): the mixed symbol against the dense
    Kronecker operator, `CreateModes` against `Create`, transforms
    with `SetSymbol` (exact decay), the variable step's second order.
  - Tests (4 more, 412/412): each tensor class against its dense
    counterpart on the flattened field with a cubic remainder, to
    1e-12 (symmetric) and 1e-11 (unsymmetric, complex eigenvalues),
    also with `FullRHS`. Not tried on a demo.
- **`MatExp`, `MatPhi`, `MatNorm1`**: the matrix exponential (Higham's
  (13,13) Pade, Al-Mohy & Higham's scaling) and exp plus phi_1..k from
  one exponential of a block matrix.
- **Sparse parts** are compiled only where `newVMsparse` exists
  (`ODE_SPARSE`).
- **`newVMsparse.pas` gained** `SparseCombine(alpha, A, beta, B)`
  (union pattern, zeros that cancel kept), `SparseIdentity(N)` and
  `SparseSamePattern(A, B)` for it.
- **Tests**: `TVMODETests` (27; 23 without the sparse ones) in
  `newVMTests.pas`: orders of accuracy (RK4 16-fold, SSP-RK3 8-fold,
  Lawson and ETDRK4 16-fold, Strang and SBDF2 4-fold a halving) and
  closed forms (oscillator, a stiff 2 x 2 system, a forced equation,
  Bernoulli equations, the discrete heat equation's eigenmodes with and
  without a mass matrix; Lawson exact with no remainder, ETDRK4 exact
  for constant forcing; `MatPhi` against the scalar formulas).
  408/408 with all libraries. Not run with `PUREPASCAL` forced.
- **Demos converted** (2026-12-12): `Benney`, `KdV`, `KdV_hybrid` and
  `Benney_hybrid` call this unit, and `demos/Benney/ukapsrentrop.pas`
  is deleted (mentions of it and of `OdeInt`, `ExpM` and
  `ukdvhybrid`'s own stepping elsewhere in these notes are history).
  - `OdeInt(y, t0, t1, eps, h, hmin, D, J, Step, h, Floor)` became
    `Rosenbrock` with `RelTol = eps`, `AbsTol = eps x Floor`,
    `FirstStep = h`, and `h := Stats.NextStep` after. The old error
    scale also had `|h dy/dt|` in it, so step counts differ a little:
    KdV's default run 360 steps, 3.6e-5 (was 362, 3.8e-5); Benney at
    Re 3 222 steps, same final h; BenneyHybrid Kaps-Rentrop 1248
    steps, same 1.3e-5.
  - `ukdvhybrid`: `TStrangRK4`/`TLawsonRK4` with L = -M3; the
    uniform-grid Strang scheme keeps its folded transfers and uses
    `RK4Step`. `ukdvfc`, `ukdvkte`: `RK4Step`, `TLawsonRK4`.
    `ubenneygrid`: `RK4Step`, `TLawsonRK4` and `TETDRK4` with
    `FullRHS`. Every fixed-step result is unchanged to the digits
    printed.
  - **`odeOK` is the first value of `TODEStatus`**, so a thread that
    dies of an exception leaves its status field reading "done". That
    hid an assertion in the hybrid window's method 3 until its 0 steps
    were noticed.
  - `Benney2D` was converted later the same day (see its section).
    Not converted: `FilmWRM` (SBDF2 on three coupled fields, a 3 x 3
    block a mode), `Burgers` and the film-plane model (SSP-RK3 on
    plain arrays, threaded).
- **`demos/Benney/ukapsrentrop.pas` had a mistyped constant**, found
  by comparing with this unit: `C31 = 6.0201572865` for Numerical
  Recipes' `6.02015272865`. The method lost its order, so tight
  tolerances took far more steps and failed (`TooManySteps`): on the
  van der Pol equation at tolerance 1e-8 the error was 0.13, and 4.7e-9
  once corrected. This is why Kaps-Rentrop failed at 1e-7 in the
  `KdV_hybrid` and `Benney_hybrid` comparisons; their Kaps-Rentrop
  timings (in `out/`, and in the notes below) predate the correction
  and were not re-run. At the demos' own tolerances little changes:
  KdV's default run 3.8e-5 against 3.9e-5, same 362 steps.

### `newVMvml.pas` (elementwise maths beyond the type units' own)

Added 2026-12-22. One unit holding the elementwise functions MKL's
vector-maths library has and the four type units did not: the type units
keep `Sin`/`Cos`/`Tan`/`Sinh`/`Sqr`/`Sqrt`/`Reciprocal`/`Exp`/`Ln`, and
everything else is here. A program adds `newVMvml` to its `uses` to get
them. All are `overload`, so `Math`'s and `System`'s scalar functions of
the same name stay reachable.

- **All four types**: `ArcSin ArcCos ArcTan Cosh Tanh ArcSinh ArcCosh
  ArcTanh Log10`, `Power(A,B)` (elementwise exponent), `Power(A,k)`
  (one exponent; a `TComplex16`/`TComplex8` for the complex types), `Abs`.
- **Real only** (`TVMobj`, `TVMobjS`; VML has no complex form): `Log2
  Log1p Expm1 Exp2 Exp10 Cbrt InvSqrt InvCbrt Pow2o3 Pow3o2`, `Erf Erfc
  ErfInv ErfcInv CdfNorm CdfNormInv LGamma TGamma ExpInt1`, `Floor Ceil
  Trunc Round NearbyInt Rint Frac Modf`, `CosPi SinPi TanPi CosD SinD
  TanD SinCos`, `ArcTan2 Hypot FMod Remainder FMax FMin CopySign FDim
  LinearFrac`.
- **Complex only**: `Arg`, `Conj`, `MulByConj`, and `CIS` (real in,
  complex out). `Abs` and `Arg` of a complex object return the matching
  **real** type.
- **Names** follow Pascal's `Math` unit where it has the function
  (`ArcSin` not `Asin`, `Power` not `Pow`); the rest keep VML's.
  `Round` is halves away from zero (VML's `Round`), unlike
  `System.Round`; `Rint`/`NearbyInt` are halves to even.
- **No domain checks**, as with `Reciprocal`.
- **Bindings live in the unit, not in `OneAPI.pas`** (142 `vd*/vs*/vz*/vc*`
  entry points). On Unix they are link-time externals; on Windows they
  are procedural variables loaded at unit start through `OneAPI.MKLProc`,
  which moved to `OneAPI`'s interface for this. Kept out of
  `LoadMKLFunctions` so that a program not using this unit cannot fail at
  start-up on a symbol an older MKL lacks. In `{$mode delphi}` the loader
  must write `@vdAsin := MKLProc('vdAsin')`: `Pointer(vdAsin) := ...`,
  the form `OneAPI.pas` uses, is read there as a call and does not compile.
- **Fallback** (`USE_VML` undefined: no MKL, or `PUREPASCAL`): plain loops
  over scalar functions, the single types computing in double. Erf/Erfc
  by series below |x| = 2 and continued fraction above; the inverses by
  Halley's method; LGamma/TGamma by Lanczos (g = 7); ExpInt1 by series up
  to 1 and continued fraction above. About 1e-13 relative against VML.
  Accelerate's vForce is not used.
- **Tests**: `newVMvmlTests.pas`, `TVMvmlTests`, 61 tests, one per
  function, every type it exists for, against mpmath values at 40
  digits. Pass with VML and with `PUREPASCAL` forced.
- `TVMobjCL`/`TVMobjMTL` have none of these.

### `newVMlapack.pas` (dense linear algebra beyond LinearSolve/Invert/Det/EigDecompose)

Added 2026-12-22. LAPACK routines for all four types, by overload on the
argument type (no `S`/`Z`/`C` suffixes, unlike `MatMultZ` etc.). Where
LAPACK names the real and complex cases differently, so does this unit.
Arguments are never modified. Real-valued results (singular values,
Hermitian eigenvalues, norms) come back in the matching real type, vectors
as n x 1 columns. Factorisations and solves **return LAPACK's `info`**
and do not assert on it; shape errors assert.

| Routine | LAPACK | Notes |
|---|---|---|
| `SVD(A, U, S, VT, Full=False)`, `SingularValues` | `?gesdd` | thin by default; S descending; VT is V^H |
| `Pinv(A, RCond=-1)`, `Rank(A, Tol=-1)`, `Cond` | via the SVD | `RCond` is relative, `Tol` absolute |
| `Cholesky(A, L)`, `CholeskySolve` | `?potrf`, `?potrs` | lower L; reads A's lower triangle |
| `SymSolve` / `HermSolve` | `?sysv` / `?hesv` | indefinite; lower triangle |
| `TridiagSolve(DL, D, DU, B, X)` | `?gtsv` | vectors of either orientation |
| `BandSolve(A, B, KL, KU, X)` | `?gbsv` | A is an ordinary n x n matrix; the band is packed inside |
| `TriSolve(T, B, Upper, X, Trans, UnitDiag)` | `?trtrs` | |
| `LeastSquares`, `LeastSquaresSVD` | `?gels`, `?gelsd` | the second tolerates rank deficiency |
| `QR(A, Q, R)`, `QRPivot(A, Q, R, P)` | `?geqrf`+`?orgqr`/`?ungqr`, `?geqp3` | thin; P is a 0-based `TVMobjI` |
| `EigSym`/`EigHerm`, `EigValsSym`/`EigValsHerm` | `?syevd`/`?heevd` | W ascending |
| `EigSymGen`/`EigHermGen` | `?sygvd`/`?hegvd` | A x = lambda B x |
| `Eig(A, W, V)` | `zgeev`/`cgeev` | **complex types only**; real matrices keep `EigDecompose`/`EigDecomposeS` |
| `EigGen(A, B, Alpha, Beta, V)` | `?ggev` | outputs are the complex type of A's precision |
| `Schur(A, T, Z)`, `Hessenberg(A, H, Q)` | `?gees`, `?gehrd`+`?orghr`/`?unghr` | real types get the real (quasi-triangular) Schur form |
| `RCond`, `Norm1`, `NormInf`, `NormFro`, `NormMax` | `?gecon`, `?lange` | |

- **Bindings** (86) are declared in the unit under `lpk_*` names with
  `external name 'LAPACKE_...'`, so they cannot clash with `OneAPI.pas`'s
  `lapacke_*`. Unix + MKL: link-time externals. Windows, and Unix with
  ArmPL: procedural variables loaded at unit start through
  `OneAPI.MKLProc`/`ArmPLProc` (both now in `OneAPI`'s interface).
- **Gate**: `USE_LAPACKE` = `HAVE_LAPACKE` and not `NEWVM_NO_LAPACKE`.
  Deliberately not tied to `PUREPASCAL`, which is set on an ArmPL machine
  that does have LAPACKE.
- **Fallback**: one plain-Pascal core in double-precision complex (`TZM`),
  which all four types convert to and from. Jacobi for the SVD and the
  Hermitian eigenproblem, Householder for QR and Hessenberg, single-shift
  QR for the complex Schur form. Differences from LAPACK:
  - `Schur` on the **real** types asserts (needs the double-shift
    iteration); the complex types work.
  - `EigGen` solves the standard problem for inv(B)·A: B must be
    non-singular, every Beta is 1.
  - `RCond` is exact, not an estimate.
  - QR's R can have a negative or complex diagonal.
  A Mac ran this until 2026-12-25; it now has `USE_LAPACKE` through
  `AccelLAPACKE.pas` (Accelerate's new LAPACK), see below.
- **Trap hit**: the fallback band solve first read whatever the caller
  had outside the band, because row exchanges bring those columns in. It
  now zeroes outside the band first; `TestBandSolve_*` covers it.
- `TVMobjC` gained a public `DataPtr` (as `TVMobjZ` has) for this unit
  and `newVMvml`.
- **Tests**: `newVMlapackTests.pas`, `TVMlapackTests`, 59 tests (one per
  routine group and type). They check defining properties (U S VT = A,
  Q^H Q = I, A V = V diag(W), A X = B), not particular factors, plus a
  few known values for ordering and `info` conventions. Pass with
  LAPACKE and with `NEWVM_NO_LAPACKE`.
- **Verified 2026-12-22 on the P620**: full suite 536/536 through
  `lazbuild`; 536/536 again built with `fpc -dPUREPASCAL
  -dNEWVM_NO_LAPACKE`; and both units' tests with the Windows-style
  runtime-loading branch forced on Linux (scratch copies, all 228 symbols
  resolved by name). Not run on Windows or the Pi; macOS since
  2026-12-25 (through `AccelLAPACKE.pas`, see below).
- When forcing a define from the `fpc` command line, use a fresh `-FU`
  directory: FPC does not notice that a `.ppu` was built with different
  defines, and silently reuses it.
- Not included: packed and RFP storage, expert drivers with refinement
  (`?gesvx`), mixed precision (`dsgesv`), LQ/RQ, Sylvester (`?trsyl`),
  generalised SVD, complex-symmetric solves.

### `AccelLAPACKE.pas` (LAPACKE on a Mac, over Accelerate's new LAPACK)

Added 2026-12-25. Accelerate has no LAPACKE, so before this a Mac ran
`newVMlapack`'s plain-Pascal core and `LinearSolveZ`/`C` and
`EigDecompose` on their fallbacks. Since macOS 13.3 Accelerate also ships
LAPACK 3.9+ through the plain Fortran interface (column-major, every
argument by pointer, no hidden string lengths, REAL functions returning
float), exported as `<routine>$NEWLAPACK`. These are not the legacy
`dgesdd_` symbols, which are LAPACK 3.2-era with the f2c ABI.

- **What it is**: the 107 `LAPACKE_*` routines newVM calls (newVMlapack's
  86 plus oneapi's 28, with 7 in both), written in Pascal with LAPACKE's
  signatures. Each one does what reference LAPACKE's `_work` does: copies
  row-major arguments to column-major (the same matrix in the other
  storage order, so `uplo`/`trans` keep their meaning), queries and
  allocates workspace, calls the Fortran routine, and copies the outputs
  back. Column-major callers go straight through. `?lange` and `?laset`
  need no copy (they treat the row-major array as column-major A^T,
  swapping `'1'`/`'I'` and `'U'`/`'L'`).
- **Hook-up**: `AccelLapackeProc('LAPACKE_x')` returns the shim.
  `newVMlapack`'s `LapProc` and oneapi's `LoadUnixLAPACKEFunctions`
  (renamed from `LoadArmPLLAPACKEFunctions`; `UnixLapackeProc` picks the
  source) fetch them by name, as they do from ArmPL. No call site changed.
  `newvmconfigure` probes five `$NEWLAPACK` symbols and sets
  `HAVE_ACCELERATE_LAPACK`, which implies `HAVE_LAPACKE`.
- **Loaded at run time** from the framework, like `cblas.pas`, so a binary
  still starts on a Mac older than 13.3. FP exceptions are masked in its
  `initialization` (LAPACK makes infinities on purpose).
- **Generated**: one template per routine family expanded for s/d/c/z. The
  generator is not in the repo; to add a routine, copy the nearest
  family's body and add it to `LoadAll`, `Loaded` and `Shim`.
- **Verified** on an M4 Max, macOS 26.6: full suite 638/638 with
  `HAVE_LAPACKE` on (newVMlapack's 59 tests on the library path, real
  `Schur` included, which asserts on the fallback); all 33 demos build.
  `newVMbench` at N = 1000 against the previous Accelerate build:
  `LinearSolveZ` 1507 to 16 ms, `LinearSolveC` 2848 to 9 ms, `InvertZ`
  102 to 40 ms, `InvertC` 68 to 20 ms; `EigDecompose` (N = 100) 5.6 to
  3.2 ms with the residual 1e-12 down to 6e-14.
- **`Invert` and `Det` call LAPACKE column-major on a Mac**
  (`NoCopyLayout` in each type unit): on A's row-major buffer that is A^T,
  and inv(A^T) = inv(A)^T, det(A^T) = det(A), so no copies - the trick the
  old legacy-`dgetri_` path used. Through the row-major shim real `Invert`
  had slowed from 10.8 to 14.6 ms (double) and 5.0 to 8.0 ms (single); with
  `NoCopyLayout` it is 10.9-11.9 and 5.4-5.7 ms, and `InvertZ`/`C` 36 and
  17 ms (N = 1000, two runs). Measured alone, 1000 x 1000 best of 7:
  legacy no-copy 9.3 ms, new LAPACK no-copy 10.3 ms, shim row-major
  13.1 ms - the copies, not the library, cost the time. Other platforms
  keep row-major (MKL and ArmPL with this not measured).
- **`LinearSolve` (all four types) does the same on a Mac**: `getrf`
  column-major on A's buffer (= A^T) and `getrs` with `'T'`, since
  (A^T)^T x = b. A's buffer and `fIpiv` then cache the LU of A^T - nothing
  but `LinearSolve` reads them, as with the legacy Accelerate body. An
  n x 1 B is the same buffer in both layouts, so the usual solve copies
  nothing; a wider B is put column-major for the call and back. N = 1000,
  three runs, against the row-major shim and the old legacy path: double
  3.7-4.1 ms (8.0, 8.1), single 1.9-2.0 ms (4.1, 2.2), complex double
  13.7-14.2 ms (15.9, 1507), complex single 7.5-8.1 ms (8.5, 2848).
  `TestLinearSolveMultiRHS` (one per type, 642 tests now) covers the wide
  B and reuse of the factorisation with an unsymmetric A; the other
  `LinearSolve` tests have one column only. Swapping the `'T'` for `'N'`
  fails it, along with the one-column tests and five ODE tests.
- `LinearSolveZ`/`C`'s "Accelerate `zgetrs_` crash bug" notes are about the
  legacy symbols; `zgetrs$NEWLAPACK` through the shim passes the tests.

### `newVMvsl.pas` (random numbers, summary statistics, convolution and correlation)

Added 2026-12-22, after the three parts of MKL's Vector Statistics library
(VSL). A program adds `newVMvsl` to its `uses`.

**Random numbers.** `TVMRandom.Create(Seed = 777, Generator = rgMT19937)`
is one stream; the same seed and generator repeat the same numbers, and
`Reseed` starts it again. Each method takes `(Rows, Cols, parameters)`.
Continuous ones return a `TVMobj`, or a `TVMobjS` from the method with an
`S` suffix (`Gaussian` / `GaussianS`); discrete ones a `TVMobjI`.

| Continuous | Discrete |
|---|---|
| `Uniform(Lo, Hi)`, `Gaussian(Mean, Sigma)`, `Exponential(Scale)`, `Laplace(Location, Scale)`, `Weibull(Shape, Scale)`, `Cauchy(Location, Scale)`, `Rayleigh(Sigma)`, `Lognormal(Mu, Sigma)`, `Gumbel(Location, Scale)`, `Gamma(Shape, Scale)`, `Beta(A, B)`, `ChiSquare(DF)`, `GaussianMV(N, Mean, Cov)` | `UniformInt(Lo, Hi)`, `Bernoulli(P)`, `Geometric(P)`, `Binomial(Trials, P)`, `Poisson(Lambda)`, `NegBinomial(A, P)`, `Hypergeometric(Population, Marked, Draws)` |

Parameters are the textbook ones, not always MKL's; the method converts:
- `Rayleigh(Sigma)`: MKL's scale is `Sigma*Sqrt(2)`.
- `Gumbel` is the **largest**-value form (mean Location + 0.5772 Scale);
  MKL's is the smallest-value form, so the draws are negated.
- `UniformInt(Lo, Hi)` **includes Hi**; MKL's range stops short of it.
- `Geometric` and `NegBinomial` count failures (from 0), not trials.
- `GaussianMV` takes the covariance itself and factors it with
  `newVMlapack.Cholesky`; it asserts if that fails.

The type units' own `fillRandom` is separate and unchanged.

**Summary statistics.** Columns of A are variables, rows observations; a
row vector counts as one variable. Results are (1, p). `TVMobj` and
`TVMobjS` overloads: `Mean`, `Variance`, `StdDev`, `Skewness`,
`Kurtosis`, `CoefVariation`, `Minimum`, `Maximum`, `Sum`,
`RawMoment(A, K)`, `CentralMoment(A, K)`, `Median`,
`Quantiles(A, Probs)` (row k = the Probs[k] quantile of each column),
`MedianAbsDev`, `MeanAbsDev`, `Covariance`, `Correlation` (both p x p).
`Mean`, `Variance`, `StdDev`, `Covariance` and `Correlation` also take
weights, `(A, W)`, one per observation. `TVMobj` only, and **MKL only**
(they assert without it): `RobustCovariance(A, RMean, RCov, Breakdown,
RejectionProb)` (translated-biweight S-estimator) and `Outliers(A, Alpha)`
(BACON; 1 = flagged).

The definitions are MKL's, **found by experiment against NumPy on
2026-12-22**, and the plain-Pascal bodies reproduce them:
- `Variance`/`Covariance`: divisor n-1; weighted, `W - sum(w^2)/W`.
- Third and fourth central moments: divisor n. So `CentralMoment(A, 2)`
  and `CentralMoment(A, 3)` use different divisors.
- `Skewness` = c3 / Variance^1.5 and `Kurtosis` = c4 / Variance^2 - 3
  (excess), with that n-1 variance: neither matches SciPy's default
  (all divisors n) exactly for small n.
- `Quantiles`: R's type 7, the default in R and NumPy.
- These do **not** drop NaN. `newVMstats.pas`'s `SampleMean`,
  `SampleQuantile` etc. do, for one vector.

**Convolution and correlation**, all four types, by overload:
`Conv(A, B, Mode = cmFull)` for two vectors (either orientation; the
result lies as A does) or two matrices (2-D); `cmSame` is the middle, the
size of A, starting at B's size `div 2` (MATLAB's 'same'); `cmValid` only
where B lies wholly inside A. `XCorr(A, B)` is the full cross-correlation
of two vectors, lags -(nb-1) .. na-1, `r[lag] = sum A[n+lag]*conj(B[n])`
(NumPy's `correlate(a, b, 'full')`).

Things worth knowing:
- **Gate**: `USE_VSL` = `HAVE_MKL` and not `PUREPASCAL`. Bindings (71)
  are declared in the unit, apart from the five `OneAPI.pas` already had;
  Windows loads them by name through `MKLProc`, as `newVMvml.pas` does.
- **Without MKL the random numbers are different numbers.** The
  fallback generator is xoshiro256** whatever `Generator` says, so a seed
  does not reproduce an MKL run - only the distributions agree. Its
  samplers are exact (polar normal, Marsaglia-Tsang gamma, beta-splitting
  for a large binomial, gamma-splitting for a large Poisson).
- **MKL quirks met while writing it, all handled in the unit:**
  - Summary Statistics wants `VSL_SS_MATRIX_STORAGE_COLS` for our
    row-major observations-in-rows layout; `..._ROWS` gives nonsense.
  - It *updates* the min and max arrays it is handed, so they are
    initialised from the first observation; and it leaves variances on
    the diagonal of the correlation matrix (set to 1 here).
  - `viRngBinomial` and `viRngPoisson` with a large mean raise "Invalid
    floating point operation" under FPC's default exception mask on
    Linux. Every MKL call in this unit therefore runs with all FP
    exceptions masked and the caller's mask restored after.
  - Multi-dimensional `vsl?ConvExec` must be given **nil** strides; an
    array of ones is accepted and returns wrong answers. Shapes go in as
    (cols, rows).
  - `vslz/cCorrExec1D` does not conjugate; `XCorr` conjugates B first.
  - The TBS parameters are breakdown point, rejection probability,
    accuracy, iteration limit; BACON is given `Alpha/n`.
- **Tests**: `newVMvslTests.pas`, `TVMvslTests`, 25 tests. Statistics
  against NumPy values (1e-12 double, 2e-5 single). Distributions cannot
  be fixed values (two generators), so each one's sample mean and variance
  over 200,000 draws is held to theory - tight enough that a scale taken
  for a rate fails. Convolutions against the defining sum.
- **Verified 2026-12-22 on the P620**: the unit's tests with MKL and with
  `-dPUREPASCAL`; the full suite 561/561 through `lazbuild` and again
  with `fpc -dPUREPASCAL -dNEWVM_NO_LAPACKE`; and the Windows-style
  loading branch forced on Linux (scratch copy, all 71 symbols resolved).
  **Not run on Windows, macOS or the Pi.**
- Not included: quasi-random sequences (Sobol, Niederreiter), skip-ahead
  and leapfrog, saving a stream, the remaining distributions (von Mises
  etc.), partial/streaming summary statistics, missing-value imputation,
  pooled and group covariance, sorting, and N-D correlation.

### `newVMpoisson.pas` (Poisson / Helmholtz solvers on a rectangular grid)

Wraps MKL's Poisson library (Cartesian solvers). A program adds
`newVMpoisson` to its `uses`. Double (`TVMobj`) and single (`TVMobjS`).

```pascal
function Helmholtz2D(const F: TVMobj; X0, X1, Y0, Y1, Q: Double; const BC: string;
  const BdX0, BdX1, BdY0, BdY1: TVMobj; out U: TVMobj): Integer;
function Helmholtz2D(const F: TVMobj; X0, X1, Y0, Y1, Q: Double; const BC: string;
  out U: TVMobj): Integer;                       // zero boundary data
function Helmholtz3D(const F: TVMobj; Planes: Integer; X0, X1, Y0, Y1, Z0, Z1, Q: Double;
  const BC: string; const BdX0, BdX1, BdY0, BdY1, BdZ0, BdZ1: TVMobj; out U: TVMobj): Integer;
function Helmholtz3D(... no boundary matrices ...): Integer;
var PoissonUseLibraries: Boolean = True;         // False: plain-Pascal body in an MKL build
function PoissonMKLInUse: Boolean;
```

- **Equation**: `-Laplacian(u) + Q u = f`. `Q = 0` is Poisson (and
  `F` all zero is Laplace).
- **Grid**: values at the grid points, ends included. 2-D: `F` and `U`
  are (ny+1) x (nx+1), **rows are y, columns are x**. 3-D: ((nz+1)(ny+1))
  x (nx+1) with `Planes = nz+1` - the same "matrix read through its
  dimensions" layout as `FFTN`, x fastest. At least 2 intervals each way.
- **`BC`**: one letter per face in the order X0, X1, Y0, Y1 (, Z0, Z1):
  `D` value given, `N` normal derivative given, `P` periodic (both
  letters of that direction). Boundary matrices: X faces are 1 x (ny+1)
  in 2-D and (nz+1) x (ny+1) in 3-D; Y faces 1 x (nx+1) / (nz+1) x (nx+1);
  Z faces (ny+1) x (nx+1). A periodic face's matrix is not read (pass
  anything, e.g. an empty `TVMobj`).
- **Neumann data is the OUTWARD normal derivative**: `-du/dx` at X0,
  `+du/dx` at X1. That is MKL's convention; the other sign gives a wrong
  answer with no error.
- **Periodic**: the last point of a periodic direction is the first one
  again. Whatever `F` holds there is ignored, and `U` repeats the start.
- **Returns** 0 solved; 1 the problem has no unique solution (`Q = 0`
  and no Dirichlet face) - `F` is made consistent by subtracting a
  constant and the solution whose values sum to zero is returned; 2
  `Q < 0` - solved, but the operator may be singular or indefinite.
  Bad sizes or `BC` strings assert.
- **Accuracy**: the standard 5-point (7-point) scheme, second order.
  Neumann faces use a ghost point, so a quadratic `u` is reproduced to
  rounding under any mix of conditions.
- **Gate**: `USE_MKL_POISSON` = `HAVE_MKL` and not `PUREPASCAL`. 14
  bindings (`d_/s_init_helmholtz_2d/3d`, `_commit_`, the solve,
  `free_helmholtz_2d/3d`); MKL exports them in lower case.
- **Fallback** (`PascalSolve`, always compiled): per direction, the
  eigenvectors of the 1-D second-difference matrix (`EigSym` from
  `newVMlapack`), then transform, divide by the summed eigenvalues + Q,
  transform back. Same scheme, so it agrees with MKL to rounding. It is
  O(n^3) per direction where MKL is n log n: measured on the P620,
  1024 x 1024 takes 15 ms with MKL and 14 s without; 128^3 takes 23 ms
  and 4.5 s.
- **MKL is not used as it comes.** Found by experiment 2026-12-23
  (`mkl_rt` from `/opt/intel/oneapi/mkl/latest`), by comparing against the fallback on random
  data - a smooth test problem hides all three:
  - Given Neumann data, MKL halves it at a node where two Neumann faces
    meet (2-D), and in 3-D puts part of the X- and Y-face data of plane
    k on plane 0. So the data is folded into the right-hand side here
    (`2 g / h` at the face nodes) and MKL is always given zero Neumann
    data.
  - MKL reads both ends of a periodic direction in `F` and in Dirichlet
    data and goes wrong when they differ. `Solve` copies the start over
    the end first (on its own copies; the caller's matrices are untouched).
  - With an **odd number of intervals in a periodic direction that is
    not the last one** (x in 2-D; x or y in 3-D) MKL returns a wrong
    answer with status 0. Those problems, and any MKL refuses (it wants
    4 or more intervals in a periodic direction), go to the fallback.
    `MKLCanDoIt` holds the rule.
  - MKL's own warnings are silenced (`ipar[1] = ipar[2] = 0`) and FP
    exceptions are masked round its calls.
- **Test-writing trap** met here: in FPC `1.0/n` with integer `n` is a
  single-precision division, because 1.0 is exact as a Single. The test
  unit sets `{$MINFPCONSTPREC 64}`; so does the solver unit.
- **Tests**: `newVMpoissonTests.pas`, `TVMpoissonTests`, 15 tests.
  Quadratic solutions reproduced exactly under 9 mixes of D/N in 2-D and
  6 in 3-D; 4-fold error drop on halving the grid; periodic (even and odd
  sizes); singular problems; and both bodies against each other on random
  data for all 25 2-D combinations x 4 sizes and 12 3-D combinations x 3
  sizes. Each exactness test runs with `PoissonUseLibraries` both ways.
- **Verified 2026-12-23 on the P620**: the full suite 624/624 through
  `lazbuild` and again with `fpc -dPUREPASCAL -dNEWVM_NO_LAPACKE`; the
  Windows-style loading branch forced on Linux (scratch copy, all 14
  symbols resolved, 15/15).
  **Not run on Windows, macOS or the Pi.**
- **Demo**: `demos/MKL/Poisson/` (`Poisson.lpi`). The problem of
  `demos/Chebyshev/2DChebBVP_FPC` (`u_xx+u_yy = 10 sin(8x(y-1))`, u = 0
  on the edge of [-1,1]^2) solved by `Helmholtz2D` on n = 16..2048 and
  compared with Chebyshev collocation (N = 24, 48, and 64 as reference),
  in a table and as a surface (either solution, or their difference).
  `upoissonmodel.pas` holds the numerics; `uCheb.pas` is shared from
  `demos/Chebyshev/NormalIntegration`. Measured 2026-12-23 on the P620:
  the difference falls 4.00-fold per doubling down to 8e-7 at n = 2048
  (51 ms); n of about 590 matches N = 24 (1e-5). Chebyshev is **not**
  exponentially convergent on this problem (the source is non-zero at two
  corners where u = 0: N = 24, 32, 48 differ from 64 by 1e-5, 5e-7,
  5e-8), which is what limits the comparison. `.gitignore` has a
  `demos/MKL/` block like `demos/Chebyshev/`'s. The demo keeps rows = y,
  columns = x; the Chebyshev demo has x in the rows.
- Not included: the spherical solvers (`d_sph_p`, `d_sph_np`),
  non-uniform meshes, variable coefficients. Boundary conditions are per
  face, not per point.

### `demos/Chebyshev/3DChebBVP_FPC` and uCheb's 3D routines

The 2D Chebyshev Poisson demo taken to three dimensions (2026-12-23):
`u_xx+u_yy+u_zz = f` in [-1,1]^3, u = 0 on the faces.

- **Layout of a 3D grid function**: one matrix, (nx*ny) x nz, value at
  (x_i, y_j, z_k) in element `[i*ny + j, k]` - row-major, z fastest, the
  same as `FFTN` with `Dims = [nx, ny, nz]`.
- **Added to `demos/Chebyshev/NormalIntegration/uCheb.pas`** (the shared
  unit; nothing existing changed): `BaryMatrix(Nodes, Pts)` (the 1D
  interpolation matrix, unit rows where a point is a node),
  `Tensor3Apply(A, B, C, F)` ((A (x) B (x) C) F without forming the
  Kronecker product), `BaryLag3D(F, XN, YN, ZN, XF, YF, ZF)` (= the
  three `BaryMatrix`es through `Tensor3Apply`; a plane is a grid with
  one point on one axis) and `ChebGrid3D` (coordinate arrays).
- **`ucheb3dmodel.pas`**: `ChebSolve3DDirect` is the 2D demo's way,
  `Kron(D,I2) + Kron(Kron(I,D),I) + Kron(I2,D)` and `LinearSolve` -
  dense (N-1)^3 square, so N <= 16 only (N = 16: 87 MB, 0.5 s; N = 24
  would be 1.1 GB). `ChebSolve3D` diagonalises the 1D operator instead
  (`D = V diag(lam) V^-1`; transform by `V^-1` on each axis, divide by
  `lam_i+lam_j+lam_k`, transform back): O(N^4), 13 ms at N = 48. D is
  not symmetric and newVM has no real non-symmetric eigen-solver, so it
  goes through the complex `Eig` and the (zero) imaginary parts are
  dropped; `EigImag` records their size.
- **Problems**: a known solution `sin(pi x) sin(2 pi y) sin(3 pi z)`
  (different wavenumber per axis, so an axis mix-up shows), and two
  opposite Gaussian charges in an earthed box.
- **Display**: planes x, y or z = constant through the solution (combo +
  slider), each evaluated by `BaryLag3D` at 65 x 65 points and drawn
  with `TVMPlot3D`, the Z range fixed to the whole solution's.
- **Measured on the P620**: direct and fast solvers agree to 2e-14
  (N = 8, 12, 16); known-solution error 9e-4, 8e-9, 2e-14 at N = 16, 24,
  32 (spectral); charges differ from N = 64 by 1e-5 at N = 24 and 3e-8
  at N = 32. Console checks only, plus two screenshots of the form - there
  is no FPCUnit test for these routines.
- **Matrix-free solver, `ChebSolve3DDCT`** (added 2026-12-24). A DCT
  does not solve this problem directly: the second derivative is not
  diagonal in Chebyshev coefficients, so there is no transform - divide -
  transform back as with an FFT on a uniform grid. What `DCT1_3D` does
  give is the operator for O(N^3 log N): `ChebLaplacianDCT` (in
  `uCheb.pas` since 2026-12-26, shared with Wave3D) goes to
  coefficients (DCT / (N c_k)), applies the derivative recurrence twice
  along each axis, and comes back - the same collocation Laplacian as
  the `D2` matrices, no matrix stored. The solve is then GMRES (a small
  one in the unit, right-preconditioned, no restart) with the 7-point
  finite-difference Laplacian on the same Chebyshev grid as
  preconditioner; scaled by the cell volumes that is symmetric positive
  definite, and `TPardisoFactor` (MType 2) factorises it once. So the
  demo now needs `newVMsparse`. Measured (P620, Tol 1e-10): 5 to 15
  iterations at every N from 8 to 96, not growing with N; agrees with the
  eigenvector solver to 1e-10 or better. **It is much slower than the
  eigenvector solver at these sizes** - N = 48: 327 ms to factorise and
  160 ms to iterate against 3 + 10 ms; N = 64: 0.99 s + 0.50 s against
  5 + 24 ms; N = 96: 10.5 s + 2.2 s (7 GB, nearly all PARDISO's) against
  15 + 89 ms. Its place is problems the eigenvector trick cannot do
  (variable coefficients, non-separable operators), where applying L
  stays cheap. The demo's memo reports it beside the other two.

### `demos/Chebyshev/Wave3D_FPC` (3D wave equation through `DCT1_3D`)

`Wave2D_FPC` taken to three dimensions (2026-12-26): `u_tt = u_xx+u_yy+u_zz`
in [-1,1]^3, u = 0 on the faces, from rest.

- **`uwave3dmodel.pas`**, `TWave3D`: leapfrog in time, the Laplacian by
  `uCheb.ChebLaplacianDCT` - two `DCT1_3D` calls on the whole grid a
  step, where the 2D demo does 4(N+1) 1D `DCT1`s. Interior points only
  are updated, so the faces stay exactly zero. `dt = 3/N^2` (the limit
  is 5.3/N^2: the largest eigenvalue of -Laplacian is about 0.047 N^4 an
  axis). The first step uses `u(-dt) = u(0) + (dt^2/2) Lap u(0)`, the
  second-order form of "starts from rest" (the 2D demo's `u(-dt) = u(0)`
  is first-order).
- **Starting shapes**: a Gaussian pulse off centre, one at the centre,
  two pulses, and the standing wave `sin(pi x) sin(2 pi y) sin(3 pi z)`,
  whose exact solution (times `cos(pi sqrt(14) t)`) gives `ModeError`.
- **Form** (`uWave3DMain`): a plane x, y or z = constant through the
  solution (combo + slider, movable while it runs), drawn by `TVMPlot3D`
  from `BaryLag3D` at 65 x 65 points; N = 16/24/32/48; steps per frame;
  Run/Stop/Reset. "Fixed height scale" pins Z to -1..1 (ticked
  automatically for the standing wave, which a per-frame fit would
  freeze). The form has been built and started but **not looked at** -
  no screenshot tool works under this machine's Wayland session.
- **`wave3dcheck.lpr`** (headless, in the demo's directory; build line in
  its header) - all pass on the P620: standing-wave error at t = 1 is
  6.7e-3, 1.3e-3, 4.2e-4, 8.3e-5 at N = 16, 24, 32, 48, falling 4.0-fold
  when dt is halved, and at N = 48 equal to the leapfrog's predicted phase
  error `w^3 dt^2 t/24`; a pulse stays bounded over 4000 steps at
  3/N^2 and blows up at 6/N^2; the centred pulse keeps the cube's
  symmetry to 6e-16. A step takes 0.14, 0.7, 1.4, 6.8 ms at N = 16, 24,
  32, 48; a slice 0.1-0.2 ms.

### `newVMsparse.pas` (sparse double-real matrix and MKL sparse solvers)

`newVMsparse.pas` provides `TVMSparseMtx`, a sparse double-precision real
matrix, plus a direct (PARDISO) and an iterative (RCI ISS FGMRES) sparse
solver over it. Like `newVMI.pas` it's a companion to the four-way family
rather than a member of it, but for a different reason: `newVMI.pas` is
excluded because BLAS/LAPACK/VML have no integer datatype, whereas this
unit needs a **sparse** solver, which the dense BLAS/LAPACK/VML backends
the other units share do not provide. It has **two** backends, and which
one a machine gets is decided by `newVMConfig.inc`:

- **MKL** (`HAVE_MKL`) — PARDISO and RCI ISS FGMRES, the original and
  still the only backend on Linux/Windows.
- **Accelerate** (`HAVE_ACCELERATE_SPARSE`, Darwin) — added 2026-11-07,
  because Intel ships neither MKL nor IPP for AArch64 and the whole unit
  therefore failed to compile on Apple Silicon. See the "Accelerate
  sparse back end" subsection below.

Three things to know before touching this file:

- Every routine that calls into MKL is gated `{$IFDEF HAVE_MKL}` with the
  Accelerate body in the `{$ELSE}`, the same side-by-side convention the
  four `TVMobj*` units use for `PUREPASCAL` — except that the Accelerate
  bodies live in their own include file, `newVMsparseAccel.inc`, pulled in
  at the end of the implementation, since together they run to several
  hundred lines and would otherwise bury the MKL ones.
- `newVMTests.pas`'s four gates are now
  `{$IF DEFINED(HAVE_MKL) OR DEFINED(HAVE_ACCELERATE_SPARSE)}`, so
  `TVMSparseTests` runs on either backend.
- **There is still no `PUREPASCAL` fallback**, and deliberately so. Don't
  add `{$IFDEF PUREPASCAL}` bodies here by analogy with the dense units: a
  hand-rolled sparse *direct* solver is a different order of undertaking
  from `PurePascalLU`. Both backends are real libraries; on a machine with
  neither, the unit simply doesn't exist.

Written for the `Delphi OOFEM/FEM4` port (most of that tree's `Examples/`
`uses` it), but it has no dependency on it — it's a general-purpose
sparse type for this repo.

**Storage.** CSR (compressed sparse row), **0-based**, matching
`newVM.pas`'s own row-major/0-based convention — deliberately *not*
MtxVec's CSC, since CSR is what PARDISO and RCI FGMRES want natively and
there's no transpose step at the solver boundary. The record's three
parallel private arrays are `FRowPtr` (length `Rows+1`), `FColInd` and
`FValues` (both length `NonZeros`), with public read-only `Rows`/`Cols`/
`NonZeros` properties. Each row's entries are **sorted ascending by
column index** — an invariant `TripletsToSparse` and `SparseAdd` both
maintain and `ExtractUpperCSR` relies on; preserve it in anything new.
Like `TVMobj`, this is a record wrapping dynamic arrays, so the same
value-semantics caveat applies (plain assignment aliases the buffers),
but note there is **no `CopyObj` equivalent** for it — `PardisoSolve`'s
non-symmetric path deliberately aliases (`Asolve := A`) because it only
ever reads from it.

The unit also declares `TIntegerArray`/`TDoubleArray`/`TBooleanArray`/
`PBooleanArray` — plain FPC dynamic-array aliases, typedef'd here purely
so code ported from MtxVec's `Math387` or FEM4's
`CXS.FEMLAP.MtxVecExtra.pas` needs no signature changes.

**Construction.** `TripletsToSparse(Rows, Cols, RowIdx, ColIdx, Val)` is
the *only* way to build a `TVMSparseMtx` — a bulk COO→CSR conversion,
with duplicate `(row,col)` pairs **summed**. Summing isn't incidental: it
is exactly how FEM assembly works, where the same global `(i,j)`
legitimately accumulates a contribution from every element touching it.
There is no incremental/insert-one-entry path, because every sparse
matrix this repo builds is assembled in bulk once per (re-)assembly. The
implementation is a counting sort into row buckets, then per row an
insertion sort by column followed by a merge of adjacent equal columns —
insertion sort is a deliberate choice, not an oversight, since FEM
stencils are narrow enough that a general-purpose sort would buy nothing.

**Operations** (all plain Pascal loops over the CSR arrays unless noted):

- `SparseDiag(A)` extracts the diagonal into a dense `(Rows,1)` `TVMobj`.
  Named `SparseDiag`, **not** `Diag`, to avoid colliding with
  `newVM.pas`'s own `Diag` — which is the *opposite* operation (dense
  column vector → diagonal matrix) — now that this unit `uses newVM`.
- `SetDiagonal(var A, Diag)` overwrites `A`'s diagonal in place from a
  dense vector; a direct port of FEM4's
  `CXS.FEMLAP.MtxVecExtra.SetDiagonal`, walking CSR rather than MtxVec's
  CSC. Used by the FEM4 port's penalty-method Dirichlet BC imposition.
  Only overwrites diagonal entries that are already structurally present
  — it cannot introduce one (see the missing-diagonal note below).
- `SetSparseValues(var A, Val)` (added 2026-12-25) replaces all of `A`'s
  stored values, pattern unchanged; `Val` has `NonZeros` entries in A's
  storage order (row by row, columns ascending - `TripletsToSparse`'s
  order). For Newton iterations on a fixed pattern: build A once, then
  refill it and `TPardisoFactor.Refactor` it rather than calling
  `TripletsToSparse` every iteration. `TripletsToSparse` insertion-sorts
  each row, so on triplets in arbitrary column order it costs
  O(row length^2) a row: anaesthesia-sims' LeftVentricle (order-2 hexes,
  rows of a few hundred) spent 11 of 19.8 s a beat there; sorting its
  pattern once brought that to 2.7 s, and refilling with this to 0.2 s
  (8.6 s a beat). It makes the values array unique first, so a copy of A
  taken before keeps its values (`TestSetSparseValues` checks this; it
  fails without that line).
- `SparseAdd(A, B)` is a standard two-cursor CSR row merge. Replaces
  MtxVec's 3-argument sparse `.Add(A, B, nzHint)`; no non-zero hint is
  needed since the merge sizes itself (allocate `A.NonZeros+B.NonZeros`
  as an upper bound, `SetLength` down to the true count at the end — the
  same trim-at-the-end pattern `TripletsToSparse` and `ExtractUpperCSR`
  use). Used by transient/nonlinear FEM4 solves to combine mass and
  stiffness into one effective system matrix each step.
- `SparseMatMult(A, X)` is sparse-matrix × dense-vector, via the
  Inspector-Executor Sparse BLAS (`mkl_sparse_d_create_csr` +
  `mkl_sparse_d_mv`) — the same machinery `FGMRESSolve`'s own
  `RCI_request=1` step uses internally. Replaces MtxVec's
  `TSparseMtx.MulLeft`.

**`PardisoSolve(A, B, SymmetricPosDef)`** — direct solve, single
right-hand side (`B` and the result are `(N,1)` or `(1,N)`; a single RHS
is the only shape FEM4 ever calls with).

- `SymmetricPosDef=True` selects PARDISO `mtype=2` and passes the **upper
  triangle only** (`ExtractUpperCSR`), as PARDISO requires for symmetric
  types; `False` selects `mtype=11` (general unsymmetric) and passes the
  full matrix.
- `iparm[34] := 1` after `pardisoinit`, selecting zero-based indexing to
  match this unit's CSR.
- One-shot `phase=13` (analysis + numerical factorisation + solve
  combined), then **always** a second call with `phase=-1` to release
  PARDISO's internal memory tied to `pt`, regardless of outcome, before
  the error code is examined. Nothing caches a factorisation across
  repeated solves against the same sparsity pattern — simplicity over
  speed, a deliberate trade worth revisiting only if profiling says so.
- `B` is `CopyObj`'d first, since PARDISO may use `b` as working storage
  and the caller's `B` must never be mutated.

**`FGMRESSolve(A, B, UseILU0 = True, MaxIter = 500, Tol = 1e-8)`** — MKL
RCI ISS FGMRES, optionally ILU0-preconditioned, driven by the standard
reverse-communication loop (`dfgmres_init` → `dfgmres_check` →
`dfgmres` → `dfgmres_get`), dispatching on `RCI_request`: `1` is a
matrix-vector product (`mkl_sparse_d_mv`), `3` applies the
preconditioner as two triangular solves (`mkl_sparse_d_trsv` against `L`
then `U`). Several non-obvious details, all of which took a debugging
pass to establish:

- **`ipar`/`dpar` are Fortran-indexed in the docs, 0-based here** — MKL's
  `ipar(5)` is `ipar[4]`, `dpar(1)` is `dpar[0]`, and so on; every
  assignment in the source carries its Fortran index as a comment. Keep
  that up if more are added, since an off-by-one here misconfigures the
  solver silently rather than erroring.
- **`ipar[11] := 1` (Fortran `ipar(12)`) must be set explicitly.** This
  MKL version's `dfgmres_init` does *not* default it to 1, confirmed
  empirically: omit the line and the loop is handed an actual
  `RCI_request=4` (user-defined residual-norm check), which this
  implementation deliberately treats as an error rather than
  implementing.
- **`dcsrilu0` is the legacy interface and wants 1-based `ia`/`ja`**, so
  `FGMRESSolve` builds 1-based copies of `FRowPtr`/`FColInd` *solely* for
  that one call; everything else in the unit stays 0-based.
- The ILU0 factors come back packed into a single `L\U` buffer sharing
  `A`'s own sparsity pattern, so one Inspector-Executor handle covers
  both triangular solves — the two are distinguished by descriptor alone
  (`L`: lower + `SPARSE_DIAG_UNIT`; `U`: upper + `SPARSE_DIAG_NON_UNIT`).
- `restart := Min(150, n)`. The `tmp` workspace is MKL's documented
  minimum **plus a generous fixed margin** (`64*(n+restart)`). The margin
  is there because a rare, non-deterministic heap-corruption crash was
  observed once at exactly the documented minimum and never reproduced
  across dozens of reruns — consistent with a margin-dependent issue
  rather than a clear logic bug. It's cheap at FEM scale; don't trim it
  back to the exact formula.

**The missing-diagonal check** (`FindMissingDiagonalRow`, run by
`PardisoSolve`) is the most valuable thing in this unit to know about.
Both PARDISO's factorisation and the `dcsrilu0` path require every row to
carry an **explicitly stored** diagonal entry — a row structurally absent
from the sparsity pattern, not merely one holding a zero value. Neither
routine reports that cleanly: `dcsrilu0` at least raises a "no diagonal
in CSR format" error (this caught the Ex16 bug), but PARDISO **segfaults
deep inside its own closed-source METIS reordering step with no useful
diagnostic at all** (the Ex35/ThermalEngine crash this check was added
for — a 24822-row transient thermal matrix with at least one row never
touched by any element's diagonal contribution). The up-front scan is
`O(NonZeros)`, negligible against an `O(N^1.5)`-or-worse factorisation,
and converts an opaque access violation into a named row index plus the
likely assembly cause. If a sparse solve ever crashes with no Pascal
stack, suspect this class of problem first.

**Error handling deviates from the repo's `assert` convention, on
purpose.** Shape/argument validation still uses the usual guard-clause
`assert` with a unit-local `const s = 'Function Name : '` prefix, as
everywhere else. But any non-zero MKL status or `info` code raises a
plain `Exception` carrying the raw code, because those are runtime
library failures rather than programmer errors, and `assert`s compile out
under a build without `IncludeAssertionCode`. (The FEM4 code this
replaces never checked a return code from its own `.Solve` calls at all,
so this is a small correctness improvement, not a behaviour change to
preserve.)

**Bindings** live in `OneAPI.pas`, declared only in the `HAVE_MKL` branch
(both the Unix `external` declarations and the Windows procedural-type/
`LoadMKLFunctions` bindings — see "Cross-platform library binding"
below): `pardisoinit`/`pardiso`, `dfgmres_init`/`dfgmres_check`/
`dfgmres`/`dfgmres_get`, `dcsrilu0`, and the Inspector-Executor quartet
`mkl_sparse_d_create_csr`/`mkl_sparse_d_mv`/`mkl_sparse_d_trsv`/
`mkl_sparse_destroy`, plus the `TMKLMatrixDescr` record and the
`SPARSE_*` enum-value constants. Four gotchas worth carrying forward:

- **The legacy 3-array-CSR routines are not usable.** `mkl_dcsrgemv`/
  `mkl_dcsrtrsv` (which this unit originally tried) are **not exported
  under their plain names** by this MKL version — confirmed via
  `dumpbin`, which shows only `mkl_internal_dcsrgemv`/
  `mkl_cspblas_internal_*`, both explicitly internal. Intel moved the
  functionality to the Inspector-Executor Sparse BLAS API, which *is*
  still exported. Don't reintroduce the legacy names.
- **The "3-array CSR" compatibility trick**: the Inspector-Executor API
  wants separate `rows_start`/`rows_end` arrays, satisfied here by
  passing two overlapping views into the same `FRowPtr`
  (`@FRowPtr[0]` and `@FRowPtr[1]`) — the standard approach this API
  documents for exactly this case, no extra allocation needed.
- `TMKLMatrixDescr` (three packed 32-bit C enums) is passed **by value**,
  the same by-value-record convention `lapacke_zlaset`/`claset` already
  use — see "External bindings" below for why that's safe under `cdecl`
  on Windows x64. `sparse_matrix_t` is an opaque MKL-owned handle, just
  `Pointer` here.
- All `MKL_INT` parameters are plain 32-bit `Integer`, matching the LP64
  interface every other binding in the file already assumes.

**Tests**: `TVMSparseTests` in `newVMTests.pas` (8 tests) — duplicate
merging in `TripletsToSparse`, `SparseDiag`, `SetDiagonal`, `SparseAdd`,
`PardisoSolve` in both symmetric and general modes, and `FGMRESSolve`
with and without the ILU0 preconditioner.

#### Accelerate sparse back end (`AccelerateSparse.pas`, `newVMsparseAccel.inc`)

Added 2026-11-07 so `newVMsparse.pas` builds on Apple Silicon. Apple's
Sparse Solve API is a genuine PARDISO equivalent for the direct half —
supernodal, multithreaded, fill-reducing-ordered, and honestly **double
precision**, which matters because the obvious-looking alternative, Metal,
is not: Apple GPUs have no fp64 at all (which is why `newVMMetal.pas` is
built on `newVMSingle`), and a sparse supernodal factorisation is the
wrong shape for a GPU anyway. The mapping is close to one-for-one:

| PARDISO | Accelerate |
|---|---|
| `mtype 2` (real SPD) | `SparseFactorizationCholesky` |
| `mtype -2` (real symmetric indefinite) | `SparseFactorizationLDLT` |
| `mtype 11` (real unsymmetric) | `SparseFactorizationLU` |
| phase 11 / 22 / 33 / -1 | symbolic / numeric factor, solve, destroy |

Five things that cost real debugging time, in the order they bite:

- **The public C API is unusable from Pascal; the private one is fine.**
  `SparseFactor`/`SparseSolve`/`SparseCleanup` in `<Sparse/Solve.h>` are
  C11 `_Generic` macros over inline wrappers taking their matrix arguments
  **by value** — neither a macro nor a by-value aggregate parameter is
  something an `external` declaration can name. Those wrappers all resolve
  to exported `_Sparse*` entry points that take pointers instead, and
  those are what `AccelerateSparse.pas` binds. They are versioned
  `API_AVAILABLE` symbols, not an implementation detail.
- **`SparseAttributes_t` is four bytes, not two.** Its sixteen used bits
  suggest a `Word`, but the `unsigned int _reserved: 11` member gives the
  whole bitfield unit `int`'s 4-byte alignment. At two bytes every field
  after `attributes` lands two bytes early in three different structures.
  `SparseOpaqueSymbolicFactorization` also opens with a `status` field
  that's easy to miss. Both were found by printing `sizeof`/`offsetof`
  from C, which is the only reliable way to do this — and the unit now
  carries `SizeOf` assertions in its `initialization` so a future SDK
  change stops the build rather than corrupting memory silently.
- **The private factor entry points do not allocate.** The inline public
  wrapper `malloc`s `factorStorage` (`symbolicFactor.factorSize_Double`)
  and `workspace` (`workspaceSize_Double`) before calling
  `_SparseNumericFactor*`; passing `nil` for either crashes inside the
  library. The workspace is scratch and freed as soon as factorisation
  returns, the factor storage must live exactly as long as the
  factorisation. `SparseSolve` separately needs
  `solveWorkspaceRequiredStatic + nrhs*solveWorkspaceRequiredPerRHS`.
  (Expect a startling workspace size — 16 MB for a 3x3 Cholesky. That is
  genuinely what Accelerate asks for; C reports the same.)
- **The FPU-exception trap, for the third time in this repo.** With the
  layout correct and storage allocated, both factorisations returned
  status 0 and the crash moved to `_SparseSolveOpaque_Double` as a bare
  `EAccessViolation` — which reads exactly like a remaining layout or
  lifetime bug and sent one whole debugging pass chasing offsets. It
  isn't: FPC's default AArch64 FPCR leaves FP exception trapping armed,
  and Accelerate's kernels, like Apple's AGX driver (`MetalAPI.pas`) and
  MKL's complex LAPACKE solve before them, never expected that. The
  giveaway was that the identical private-API sequence on identical data
  ran correctly from clang-compiled C. `AccelerateSparse.pas`'s
  `initialization` now calls `SetExceptionMask` once. **Check this first**
  whenever a native numerical library crashes inside its own float code.
- **Accelerate is CSC, `TVMSparseMtx` is CSR.** `ToCSC` (in
  `newVMsparseAccel.inc`) is an O(NonZeros) counting sort; because CSR
  walks rows in ascending order the entries land sorted by row within each
  column for free. Its `LowerOnly` flag extracts the lower triangle for
  the symmetric factorisations, the mirror of `ExtractUpperCSR`'s job on
  the MKL path. The CSC arrays are **referenced, not copied**, by
  Accelerate's `SparseMatrixStructure`, which is why `TPardisoFactor`
  holds its `TAccelCSC` as a field rather than a local.

**`TPardisoFactor.Refactor` reuses the symbolic factorisation** (fixed
2026-11-25; first built and run on a Mac the same day, which `d4cc513`'s
message said was still outstanding). It was written releasing both
factorisations and re-running all of `Create`'s steps, so it was correct
but saved nothing over constructing a new `TPardisoFactor` — while the
MKL body it mirrors has always done phase 22 alone. The ordering, the
symbolic factorisation and the factor storage all depend on the pattern
only (`factorSize_Double` comes from `Sym`), so all three are kept and
only `_SparseDestroyOpaqueNumeric_Double` + `AccelNumeric` (phase 22,
split out of `AccelFactor` for this) run per call. **The CSC must be
refilled in place**, by `ToCSCValues` in `newVMsparse.pas` rather than a
fresh `ToCSC`: `FSym` and the `SparseMatrixStructure` refer to those very
arrays, so reassigning `FCSC` would leave both pointing at arrays the
refcount had freed — the same "referenced, not copied" fact as the bullet
above, one step further on. `ToCSCValues` repeats the counting sort
(which reproduces the same `ColStart`/`RowIdx` for an unchanged pattern)
and asserts the pattern matches as it goes. A failed numeric
factorisation leaves `FStore` nil, the state a failed `Create` leaves, so
`Destroy` can't double-release. Measured on `lvrun --beats=1 --profile`
(M4 Max, 644 nodes, 429 steps, 3.23 Newton iterations a step): the solver
went from **25.9 s to 2.4 s** and the beat from 29.5 s to 7.7 s, with
every reported figure identical. Nothing else moves — `hfjvcheck` builds
a `TPardisoFactor` per frequency and never calls `Refactor`, and came out
at 52.5 s against 52.8 s before.

**`FGMRESSolve` is hand-written here, and the direct solve is not.**
Accelerate does ship `_SparseCGSolve`/`_SparseGMRESSolve`, but they are
unusable from this unit for two independent reasons: their preconditioner
set is None/User/Diagonal/DiagScaling with **no ILU(0)**, and the operator
and user preconditioner are passed as Objective-C **blocks**, which FPC
cannot construct in Delphi mode. So `newVMsparseAccel.inc` implements
right-preconditioned GMRES(m) with Givens rotations plus an ILU(0) on CSR
(IKJ ordering, factors packed into one `L\U` buffer sharing A's pattern,
the same packing `dcsrilu0` produces). Right- rather than left-
preconditioning is load-bearing: it makes the Arnoldi least-squares
residual equal to the *true* residual, so the stopping test needs no extra
matrix-vector product and means the same thing as MKL's `dfgmres`, whose
tolerance is relative to the **initial** residual. This does not
contradict the "don't hand-roll a sparse solver here" rule above — that
rule is about the direct solver, which is precisely what is *not*
hand-rolled.

**`SetMKLThreads`/`GetMKLThreads` are advisory on this backend.**
Accelerate exposes no runtime global thread control (`VECLIB_MAXIMUM_THREADS`
is read once at load time), so they keep the MKL names and the
set-it/read-it-back contract — `newVMsparsetest` checks exactly that — but
do not change how many threads Accelerate actually uses. The reported
default is the physical core count from libc's `sysctlbyname`, because
FPC 3.2.4's `System.CPUCount` returns **1** on this Darwin/AArch64 build,
the same wrong answer `TThread.ProcessorCount` gives on Linux.

**Detection**: `newvmconfigure.lpr` probes the five `_Sparse*` symbols
this backend binds, not just the framework — Accelerate is on every Mac,
but `SparseFactorizationLU` and its entry points only exist from **macOS
15.5** (Cholesky and LDLT go back to 10.13), so a framework-presence check
would pass on an older machine that then has no unsymmetric solve.

**`pivotTolerance` and `zeroTolerance` are NOT "0 means library default".**
This is the single nastiest trap in the whole backend, because getting it
wrong fails *silently*. `pivotTolerance` is threshold partial pivoting's
threshold (clamped to [0,0.5]); at **0 the factorisation accepts any pivot,
including an exact zero**, and returns a factorisation full of infinities
with status `SparseStatusOK`. The right values are Accelerate's own -
`pivotTolerance` 0.01, `zeroTolerance` 2.2204460492503131e-20 - read out
of the live `_SparseDefaultNumericFactorOptions_Double` rather than
guessed. A 2x2 `[[0,1],[1,0]]`, nonsingular but needing one row
interchange, solved to `NaN` until this was fixed; `newVMsparsetest`'s
`ZeroDiagonalPivot` is the regression test, and it is the only case in
that file that needs to pivot at all - which is why the first round of
testing (a 3x3 and a 2-D Laplacian, both strongly diagonally dominant)
passed and the bug escaped. What caught it was FEM4's **HFJV**, whose
`uDescriptor.FactorFrequency` deliberately adds an **explicit zero
diagonal entry to every row** of its frequency-domain block system (so
that a sparse direct solver has a diagonal slot everywhere) - i.e.
precisely the case where pivoting is not optional. It surfaced as `NaN`
impedances in `hfjvcheck` rather than as any error.

**Verified** on an M4 Max, macOS 26.6: `newVMsparsetest`'s 28 checks all
pass — `PardisoSolve` SPD and unsymmetric at residual ~3e-16 on the
160,000-unknown case (49 ms and 205 ms), `FGMRESSolve` with ILU(0) at
6.7e-11 and without at 1.6e-9 — and the full `newVMtest` suite is 329/329
with `TVMSparseTests`' 10 tests now running on this backend. Beyond the
unit tests, FEM4's **HFJV** example builds and runs against this backend:
`hfjvcheck`'s whole verification suite passes (tank sloshing, lumped
thorax impedances, harmonics against time stepping, the FEM diaphragm,
viscoelastic contents and bowel gas), and `hfjvrun` completes both the
box and the gmsh torso abdomen. The solve tests assert the
**residual** `A*X - B ≈ 0` row by row rather than hard-coded `X` values,
since a known-value expectation rounded to fixed digits would be fragile
where the residual is the actual contract.

### `newVMsparseSolvers.pas` (CG, preconditioned GMRES, sparse QR, sparse eigenvalues and SVD)

Added 2026-12-24. `newVMsparse.pas` has the direct solver and FGMRES with
ILU0; this unit adds the rest of MKL's sparse solver chapter that a real
double `TVMSparseMtx` can use. It is a separate unit, not more of
`newVMsparse.pas`, so that nothing here can break the Accelerate build of
that file, which cannot be compiled on the Linux box.

| Routine | MKL underneath | What it does |
|---|---|---|
| `CGSolve` | RCI `dcg` | A x = b, A symmetric positive definite |
| `GMRESSolve` | `dfgmres`, `dcsrilu0`, `dcsrilut` | A x = b, A square, with a choice of preconditioner |
| `SparseIterativeSolve` | the two above | CG if A is symmetric, GMRES if not or if CG fails |
| `SparseQRSolve` | `mkl_sparse_qr_reorder` / `_d_qr_factorize` / `_d_qr_solve` | least squares, rows >= columns |
| `SparseEigSym`, `SparseEigSymGen` | `mkl_sparse_d_ev`, `mkl_sparse_d_gv` | K largest or smallest eigenpairs of symmetric A, or of A x = l M x |
| `SparseEigInterval`, `SparseEigIntervalGen` | FEAST `dfeast_scsrev`, `dfeast_scsrgv` | every eigenpair in [EMin, EMax] |
| `SparseSVD` | `mkl_sparse_d_svd` | K largest or smallest singular triplets |
| `SparseIsSymmetric` | plain Pascal | the symmetry check the eigen routines assert |

and three methods on `TPardisoFactor` in `newVMsparse.pas`:
`SolveMulti` (B is (N, k), one PARDISO call with nrhs = k; a loop over
`Solve` in the Accelerate include), and, MKL only, `SolveTranspose`
(iparm(12) = 2, reset afterwards) and `Inertia` (iparm(22), iparm(23)
after an `MType -2` factorisation: the number of eigenvalues below sigma
is `Negative` for A - sigma I).

`TVMSparseMtx` gained `RowPtrData`, `ColIndData` and `ValuesData`,
read-only pointers to its CSR arrays, because the record's fields are
private to `newVMsparse.pas` and this unit has to hand them to MKL.

- **Gate.** `USE_MKL_SPARSE_SOLVERS` = `HAVE_MKL` and not `PUREPASCAL`.
  Without it only `CGSolve` and `SparseIsSymmetric` exist: CG needs
  nothing but a matrix product, so it has a plain-Pascal body (with
  Jacobi and a Pascal ILU0); the others have no fallback and their
  declarations are absent. `SparseSolversUseLibraries := False` makes the
  MKL build run the Pascal CG. The unit still needs `newVMsparse`, so it
  exists where that does (MKL or Accelerate).
- **Preconditioners.** `TSparsePrecond = (spNone, spJacobi, spILU0,
  spILUT)`. ILUT is for `GMRESSolve` only (asserted): its factors are not
  symmetric. ILU0 of a symmetric matrix is symmetric, but positive
  definite only for diffusion-type (M-) matrices; the unit header says to
  fall back to Jacobi if CG with ILU0 stalls. The incomplete factors are
  applied as two `mkl_sparse_d_trsv` calls through **two** handles on the
  one packed buffer, for the reason given under `FGMRESSolve`. ILUT's
  factors come back in their own 1-based CSR, so those handles are made
  with `SPARSE_INDEX_BASE_ONE`.
- **Stopping and `TSparseSolveInfo`.** Both iterations start from x = 0
  and stop when ||r|| <= Tol ||b|| or at `MaxIter`. `Info.Residual` is
  the true ||b - A x|| / ||b||, computed afterwards with one more
  product. The overloads without `Info` raise when not converged; those
  with it return the last iterate.
- **Bindings** are in the unit itself (15 symbols), `external` on Unix
  and procedural variables filled from `MKLProc` on Windows, as in
  `newVMpoisson.pas`. `dfgmres*`, `dcsrilu0` and the Inspector-Executor
  calls are `OneAPI.pas`'s.

Found by experiment on MKL 2026.1 (2026-12-24), all dealt with in the
unit:

- **`dcg`'s own stopping test is not on the residual norm.** It compares
  squared norms, and with a preconditioner it measures r'z, so it stopped
  with a true residual of 4.8e-5 at a tolerance of 1e-5 (Jacobi) and
  3.4e-5 (ILU0). The test is therefore made by the caller at
  `RCI_request = 2` (`ipar(9) = 0`, `ipar(10) = 1`), on the residual
  in the third column of `tmp`. With that the MKL loop and the Pascal
  one do exactly the same number of iterations.
- **`dcg` reports `RCI_request = 0` at the iteration limit**, not -1, so
  "returned 0" does not mean converged. `Converged` is set only by the
  caller's own test.
- **`mkl_sparse_d_ev`'s default tolerance leaves vectors good to about
  1e-6** (`pm[1] = 6`). The `Tol` argument (default 1e-10) sets
  `pm[1] = ceil(-log10(Tol)) + 1`.
- **`mkl_sparse_d_gv` does not return M-normalised vectors** (v'Mv was
  1.18 in the test). Every routine normalises its vectors itself, to
  unit length or to v'Mv = 1.
- **`mkl_sparse_d_svd` fills only one of XL and XR** (the other is left
  untouched). The right vectors are asked for and U is computed as
  A v / sigma.
- **Sparse QR takes one right-hand side at a time** (status 6, not
  supported, for two, in either layout) **and refuses rows < columns**
  (also 6). `SparseQRSolve` factorises once and loops over the columns
  of B; a wide matrix is an assert.
- **A console program needs libm linked** (`{$LINKLIB m}` in the unit,
  Linux): MKL's threading layer calls `log10` from the eigensolvers and
  does not pull libm in itself, so without it the program stops at
  start-up with "undefined symbol: log10".
- Eigenvectors come back one after another, n numbers each (the rows of
  a k x n row-major matrix), eigenvalues ascending. The unit returns
  `Values` (k, 1) ascending and `Vectors` (n, k), one vector a column;
  `SparseSVD` returns S descending.

Measured on the p620 (64 threads) with the 5-point Laplacian, n = 90,000,
Tol 1e-8: PARDISO 152 ms; CG 594 iterations in 250 ms unpreconditioned
and 197 iterations in 298 ms with ILU0 (the Pascal body 413 ms and
303 ms); GMRES 204 iterations in 1077 ms with ILU0 and 56 in 509 ms with
ILUT (fill 10); sparse QR 286 ms; six smallest eigenvalues 5.2 s and six
largest 6.1 s at Tol 1e-10; FEAST 26 eigenvalues in 4.1 s. The
eigensolvers are slow on this matrix because its ends of the spectrum
are tightly clustered.

**`SparseIterativeSolve(A, B, [out Method,] Tol = 1e-10, MaxIter = 5000)`**
(added 2026-12-24, exists on every back end) picks the method for a
caller that does not know its matrix: conjugate gradients with ILU0 when
A is symmetric to within 1e-6, FGMRES with ILU0 when it is not or when CG
does not converge or breaks down (`GMRESSolve` with MKL, `newVMsparse`'s
`FGMRESSolve` otherwise). FEM4's `TStructuralEngine` and
`TThermalEngine` call it for `soGMRES` in place of `FGMRESSolve(A, b)`.
The symmetry test is loose because FEM4's penalty-method stiffness
matrices are symmetric only to about 1e-7 (they fail the test at 1e-8),
and CG still solves them to 1e-12.

What was measured to get there, on the three headless arch examples
(`ArchEx1`-`3`, 924 to 1078 unknowns, the only console users of
`soGMRES`), so that nobody tries the alternatives again:

- **ILUT is worse than ILU0 on these penalty-method systems**: 284
  iterations against 82 at Tol 1e-12 (fill 10), still 148 against 74 at
  1e-8 with fill 40. On the plain Laplacian it is the other way round
  (56 against 204). ILU0 is therefore what `SparseIterativeSolve` uses.
- CG with ILU0 and GMRES with ILU0 take the same 82 iterations and about
  8 ms; the old `FGMRESSolve` call took 45 ms (next item). The arch
  programs' reports are unchanged to every printed digit. The gain is a
  few tens of milliseconds a solve at this size.
- **`FGMRESSolve` (MKL body) never used its `Tol`.** `ipar(9)`, the
  residual stopping test, is off by default and was not set, so the
  iteration ran until dfgmres's zero-norm check stopped it near 1e-13:
  the answers at Tol 1e-3, 1e-6 and 1e-9 were identical to the last
  bit. Fixed 2026-12-24 (`ipar[8] := 1`), so `FGMRESSolve` now stops at
  Tol (default 1e-8) as the Accelerate body always did - which means its
  results are now accurate to about 1e-8 rather than 1e-13 unless a
  smaller Tol is passed. `TestFGMRESHonoursTol` pins it.
- **PARDISO solved all three arch systems correctly** in 2-3 ms, as SPD
  and as general (2e-14 from the iterative answer). The comments in
  `Ex42/Unit42.pas` and `uArchEx1.pas` say PARDISO returns all zeros for
  this framework's penalty-method systems; that was not reproduced on
  these three, and Ex42 itself (a form, about 8600 unknowns) was not run.
  The examples were left on `soGMRES`.
- **`SolveMulti` was tried in `demos/rf_coil/urfcoilmodel.pas`** (one
  right-hand side for each turn) **and in HFJV's `SolveFrequencyN`, and
  taken out again**: identical results, but no faster - rf_coil's
  `rfcheck` went from 513/769 ms to 526/843 ms (mesh plus solve, 48,326
  and 85,436 unknowns) and `hfjvcheck` from 11.9 s to 12.2 s. The
  factorisation dominates, a handful of extra forward and back solves
  cost little, and the copy to and from PARDISO's column-major layout
  cost about as much as was saved.

**Tests**: `TVMSparseSolverTests` in `newVMsparseSolverTests.pas` (23;
12 without MKL's sparse solvers), added to `newVMtest.lpr` under the
same gate as `TVMSparseTests`. Iterative solvers are checked against
PARDISO, sparse QR against the dense normal equations, eigenvalues and
singular values against `newVMlapack`'s dense `EigSym`, `EigSymGen` and
`SVD`, and vectors by substitution. Run with MKL, with
`-dPUREPASCAL`, and with the Windows-style loader forced on Linux (15
symbols resolved). **Not run**: Windows itself, and the Accelerate build
- the `SolveMulti` body in `newVMsparseAccel.inc` was compiled and
tested on Linux in place of the MKL one, but that include as a whole has
not been built on a Mac since the change.

Not here: complex and single-precision sparse matrices, PARDISO's
out-of-core and Schur-complement modes, the cluster solver, and CG for
several right-hand sides (`dcgmrhs`).

### Moved to `anaesthesia-sims`

On 2026-11-19 the anaesthesia and clinical projects moved, with their git
history, to their own repository,
https://github.com/howarddent/anaesthesia-sims (checked out at
`~/anaesthesia-sims` on the P620), which has newVM as a submodule:
`Anaesthetics/PK-PD` and `PK-PD_FPC`; `demos/JetVent`, `JetFlow`,
`O2Entrainment`, `BioSpectra` and `GlassSpine`; and the FEM4 examples
`HFJV`, `Defibrillation`, `ThermEx1` and `ThermSlab` (with ThermEx1's
`thermex1.*` files from `Examples/Data`). On 2026-11-24 the FEM4 examples
`LeftVentricle` and `Aorta`, first committed here that day (d02cff7),
followed them. Their notes are in that
repository's `CLAUDE.md`. Mentions of them below and in code comments
here are history. A change to newVM that they use (the plot components,
`newVMsparse.pas`, FEM4's `TThermalEngine`) should be rebuilt there too: bump the submodule, and build.

### GPU backends: `newVMCL.pas`/`OpenCLAPI.pas` and `newVMMetal.pas`/`MetalAPI.pas`

Two further companion units put a `TVMobj`-shaped type on the GPU, both
**single precision**, both GPU-resident: `TVMobjCL` (`newVMCL.pas`, via
OpenCL + AMD's clFFT) and `TVMobjMTL` (`newVMMetal.pas`, via Apple's Metal
+ MetalPerformanceShadersGraph). They are **parallel, not layered** —
`newVMMetal.pas` was added without touching `newVMCL.pas`, because OpenCL
is deprecated on Apple platforms and was never found on the Darwin/AArch64
dev machine, while Metal is that machine's real, always-present GPU API.
Each is gated end to end on its own config define (`HAVE_OPENCL`,
`HAVE_METAL`) — `uses` clause, unit, test class, `RegisterTest` call — so
a machine without that backend never references the unit at all.

Both follow `TVMobjS`'s object shape as closely as a GPU-buffer-backed
type can: `Create(r,c)` (plus a `Create(r,c,Values)` convenience overload
for test fixtures), default `Element[r,c]`, read-only `Rows`/`Cols`,
`fillRandom`/`Id`/`linspace`/`Transpose`/`writeMatrix`, the same
`+`/`-`/`*`/`/`/`=` class operators with the **same contract** (`*`
between two GPU objects is **elementwise** — use `MatMultCL`/`MatMultMTL`
explicitly for a real matrix product, exactly as everywhere else in this
repo), and a `CopyObjCL`/`CopyObjMTL` matching `CopyObj`'s "genuinely
independent copy" contract. `MaxDimCL`/`MaxDimMTL` track `newVM.pas`'s own
`MaxDim` (currently 2097152), raised in step across every unit.

**Scope is deliberately narrower than the four host units.** In: the
object shape above, the four arithmetic operators, elementwise
`Sin`/`Cos`/`Tan`/`Sinh`/`Sqr`/`Sqrt`/`Exp`/`Ln`, a matrix multiply, and
`FFT`/`IFFT`. Explicitly **out**: `LinearSolve*`/`Invert*` (there is no
GPU LAPACK to build on, and a numerically robust from-scratch GPU LU is a
separate undertaking), and `Kron`/`Diag`/`Trace`/`Det`/`Flip*`/`Merge*`/
`Reshape`/`Repmat`/`AddScalar`/`SubMatrix`/`DCT`/`DST` (straightforward in
principle, simply not needed yet). The motivating use case for both is
GPU-accelerated spectrum work for the `SDR_Radio` project, which needs FFT
and elementwise/matrix arithmetic and nothing else. `MatMultCL`/
`MatMultMTL` are **naive, non-tiled** kernels (one work-item per output
element, a plain dot-product loop over K) — an intentional v1 choice, not
an oversight.

**Managed records — the one structural difference from every other
`TVMobj*` type.** The host types get value semantics for free: `fData` is
an FPC dynamic array, already reference-counted by the language. A
`cl_mem` or `mtl_buffer` is just an opaque pointer with *explicit*
reference counting, so a plain record holding one would alias on
assignment like `TVMobjS` but **nothing would ever release the GPU
buffer**, records having no destructor. Both units therefore use
`{$modeswitch AdvancedRecords}` and implement
`Initialize`/`Finalize`/`AddRef`/`Copy` class operators over a shared
`FRefCount: PInteger`. Two things to know before touching them:

- **`Copy` is not optional.** FPC does *not* fall back to a bitwise copy
  plus `AddRef` for plain `:=` when a `Copy` operator exists — confirmed
  empirically: removing `Copy` and keeping only `AddRef` produces a
  use-after-free within the first few thousand iterations of a stress
  loop.
- **`Copy` must release `Dst`'s OLD reference before overwriting it.**
  Its first version only ever added a reference to `Src`, so a reassigned
  variable (e.g. a loop body's `B := A * 2.0;`) leaked one GPU buffer and
  one refcount cell per iteration — found via a 20,000-iteration stress
  test (process memory climbed by hundreds of MB and never came back)
  and fixed, guarded against self-assignment so reassigning a variable to
  itself can't transiently hit refcount zero and free a live buffer. The
  identical bug was found and fixed separately in both units (see commits
  `0c65878` and `1e51cc6`). The Pascal-side `FRefCount` is a single-level
  scheme over a *single* GPU-level ownership (acquired once at `Create`,
  released once at zero) — there is never a matching
  `clRetainMemObject`/Metal retain call. The practical upshot: neither
  type needs a manual `Free`/`Release` anywhere.

**Where the two diverge, and why it isn't a mechanical port:**

- **`Element[r,c]` is slow by design in `TVMobjCL`, but not in
  `TVMobjMTL`.** Each OpenCL access is its own blocking
  `clEnqueueReadBuffer`/`WriteBuffer` round trip — fine for tests and
  debug inspection (all this repo's test convention needs), never for a
  hot per-element loop. Apple Silicon's unified memory means
  `MTLBufferContents` is a raw CPU-visible pointer into the very memory
  the GPU uses, so `TVMobjMTL`'s `Element`/`fillRandom`/`ToDeviceMTL`/
  `ToHost` are plain `Move`/pointer operations and that caveat does not
  apply.
- **Bulk transfer is the real bridge.** `ToDevice`/`ToHost` (OpenCL) and
  `ToDeviceMTL`/`ToHost` (Metal) move a whole buffer in one transfer, to
  and from `TVMobjS` — genuinely new relative to the host types, which
  never needed one.
- **One naming collision worth remembering**: the Metal upload function
  is `ToDeviceMTL`, not `ToDevice`, because `ToDevice(const A: TVMobjS)`
  already exists returning `TVMobjCL` and the two would differ only in
  *return* type, which Pascal cannot overload on. Everything else
  (`Sin`/`Cos`/…/`FFT`/`IFFT`/`ToHost`) reuses the same names as plain
  `overload`s, disambiguated by argument type exactly as the five host
  families already do.
- **FFT is simpler on Metal.** clFFT only supports an in-place transform
  (`CLFFT_INPLACE`), so `TVMobjCL`'s `FFT`/`IFFT` must `CopyObjCL` first
  and transform the copy; MPSGraph takes separate input/output tensors,
  so the Metal versions allocate a fresh result and dispatch straight
  into it.

**FFT layout and scaling (identical across both, and a real trap).**
Neither GPU type has a complex sibling the way `newVM.pas` can hand off
to `newVMComplex.pas`, so complex data — input *and* output — is a GPU
object of `Cols = 2*N` floats, consecutive pairs being `(re,im)`. That is
exactly clFFT's `CLFFT_COMPLEX_INTERLEAVED` and
`MPSDataTypeComplexFloat32`'s own native layout, so no packing step
exists on either side, and it matches what an SDR IQ epoch already looks
like. **Neither needs a manual `/N`**: the forward transform is unscaled,
and both clFFT's backward plan and MPSGraph's
`MPSGraphFFTScalingModeSize` already apply `1/N`, so `IFFT(FFT(x)) = x`
directly. This is the **opposite** of the FFTW convention the rest of this
codebase's FFT/DCT/DST code uses (see "FFT/DCT/DST functions" above),
which never auto-normalises either direction. An earlier `IFFT` added its
own extra `/N` on that FFTW-shaped assumption; every round-trip mismatch
was off by exactly a factor of N, and it was only caught once the
round-trip test was strengthened to check *every* element rather than one
that happened to be 0. If either unit ever grows an FFTW-backed DCT/DST,
that scaling convention does not carry over.

**clFFT plan caching** (`GFFTPlanCache`/`GetFFTPlan` in `newVMCL.pas`):
plans are baked once per distinct N and reused, not baked and destroyed
per call. Baking is a genuinely expensive driver-side operation (roughly
1–4 ms even warm on this repo's test hardware, against tens of
microseconds for the transform itself), so replanning every call made a
single GPU FFT dozens to hundreds of times slower than the equivalent
host FFTW call. This was diagnosed by `newVMCLfft8192bench.lpr` and fixed
in commit `e982929` — see the "Benchmarks" section below and
`perf/newVMCUDAvsCLFFTperformance.rtf`.

**`OpenCLReady`/`OpenCLLastError`**: the OpenCL context, queue and kernel
program are built once, lazily, by the first `TVMobjCL.Create`.
`OpenCLReady` reports whether that succeeded and `OpenCLLastError` says
why it didn't, so calling code (a status bar, say) can explain a CPU
fallback rather than silently taking one — the same "probe once, degrade
gracefully" pattern the `HAVE_*` defines establish at config time, just
at runtime.

#### `OpenCLAPI.pas`

Hand-curated **runtime (`LoadLibrary`) bindings** for OpenCL core and
clFFT — only the subset `newVMCL.pas` calls, not a wholesale header
translation. Plays the role for `newVMCL.pas` that `OneAPI.pas` plays for
the host units. Three findings from the standalone probe that preceded it
(an AMD Radeon PRO W6600, device `gfx1032`), all worth not rediscovering:

- **Static linkage fails here even though the DLL is present.**
  `OpenCL.dll` lives in `C:\Windows\System32` (put there by the GPU
  driver), so a plain `external 'OpenCL.dll'` *should* work. It doesn't:
  a probe with static `external` declarations failed at **process
  startup** with `STATUS_DLL_NOT_FOUND` (0xC0000135), even with
  `clFFT.dll` beside the exe — while the same probe rewritten to use
  `LoadLibrary`/`GetProcedureAddress` loaded and ran both libraries
  correctly, including a full compute-kernel round trip and a real clFFT
  transform. Root cause not pinned down (plausibly a Windows loader quirk
  in resolving transitive MSVCP140/VCRUNTIME140/`api-ms-win-crt-*`
  dependencies at static-import time); dynamic loading is already this
  codebase's established answer for exactly this class of problem.
- **`clfftInitSetupData` is not exported** by this machine's clFFT build
  (confirmed via `dumpbin /exports` — genuinely absent, not a naming
  mismatch), and calling through the resulting nil pointer crashed the
  probe. It only fills in cosmetic version/debug fields anyway, and
  `clfftSetup(nil)` is documented to work without it — so this binding
  doesn't declare it at all.
- **`clFFT` isn't on a standard search path**, so `LoadclFFT` tries the
  bare name first (for a future deployment that puts it on `PATH` or
  beside the exe) then falls back to known-good build/install locations —
  the same pattern `uSDRplay.pas` uses for `sdrplay_api.dll`. On Unix the
  fallback is a *name* rather than a path (`libclFFT.so.2`), since a real
  Linux dev machine had only the newer SONAME with no `.so.0` symlink.
- **Device choice: a vendor driver beats Mesa's rusticl** (2026-11-17,
  `InitializeOpenCLContext`). Among GPUs the most compute units wins, but
  a GPU on any platform whose name isn't `rusticl` beats one on rusticl
  whatever the counts (`clGetPlatformInfo`, bound for this). rusticl is
  still used when it is the only platform with a GPU. Why: on the P620's
  Radeon Pro W6600 with AMD's ROCm OpenCL installed beside Mesa, the same
  card appears on both platforms with different counts (rusticl 28, ROCm
  14), and rusticl's cost per kernel launch is several times ROCm's - see
  `demos/GlassSpine`'s P620 notes. ROCm needs the user in the `render`
  group (`/dev/kfd`); without it the AMD platform lists no device and
  rusticl is used. `OCL_ICD_VENDORS=<dir holding one .icd>` forces one
  platform for a test. The suite passes on ROCm.

#### `MetalAPI.pas`

Hand-curated **Objective-C bindings** for Metal and
MetalPerformanceShadersGraph. Unlike `OpenCLAPI.pas` these are **link-time
`linkframework` directives, not dynamic loading** — both frameworks are
always present at a fixed, versionless location on every real Mac, so
there is no "might not be installed" case; and more fundamentally you
*cannot* `dlopen` a framework and `GetProcedureAddress` your way to ObjC
classes, since class lookup and message dispatch go through the
Objective-C runtime, which needs the real Mach-O image loaded and
registered.

- **Mode**: `{$mode objfpc}` + `{$modeswitch objectivec1}`, not this
  codebase's usual `mode Delphi` — FPC's objc class/protocol syntax is
  ObjFPC-only. The *public interface* exposes only plain types
  (`mtl_buffer = Pointer`, the same opaque-handle convention
  `OpenCLAPI.pas` uses for `cl_mem`), never a raw `objcclass`, so
  `newVMMetal.pas` stays in `mode Delphi` + `AdvancedRecords` exactly like
  `newVMCL.pas` and no caller needs `objectivec1`.
- **Reference counting is manual MRC, not ARC** — confirmed against
  `objcbase.pp`, where `retain`/`release` are ordinary `message`-dispatched
  methods. Cocoa's Fundamental Rule applies: `new…`/`alloc`/`copy…`
  return a +1 reference this code owns; every other factory/accessor
  returns an autoreleased object it must *not* release. Every dispatch/FFT
  call wraps its transient objects in a fresh `NSAutoreleasePool`, since
  there is no pool on the thread by default and these run once per SDR
  epoch tick.
- **The FPU-exception driver crash.** A plain FPC console program that
  does nothing but call `MTLCreateSystemDefaultDevice()` crashes
  deterministically with `EXC_BAD_INSTRUCTION` deep inside Apple's AGX
  driver — while the identical call from clang-compiled Objective-C on
  the same machine works. Cause: FPC's default AArch64 FPCR leaves
  floating-point exception trapping armed in a way clang-generated code
  does not, and the driver's float code never expected a caller with traps
  enabled. **This is the same class of bug this repo already hit once**
  (see git history: "Fix Windows EInvalidOp crash from MKL LAPACKE complex
  solve calls"). Fix: `Math.SetExceptionMask` masking every FPU exception
  *before* the first Metal/MPSGraph call of the process, done once from
  `InitializeMetalContext`. If a GPU/native library ever crashes
  inexplicably inside its own float code, check this first.
- **DWARF3 breaks this unit.** FPC 3.2.4's DWARF3 generator hits a real
  internal compiler error (`200609171`) on this unit's `objcclass`/
  `objcprotocol` declarations, specifically when combined with `-gl` —
  reproduced standalone (`-gw3` alone fine, `-gl` alone fine, together ICE
  every time; `{$DEBUGINFO OFF}` does *not* suppress it). **That is why
  `newVMtest.lpi`'s `DebugInfoType` is `dsDwarf2`, not the Lazarus default
  `dsDwarf3`** — it costs nothing but a debug-format choice. If someone
  switches the project back to DWARF3 and `MetalAPI.pas` suddenly won't
  compile, this is the reason.
- **MPSGraph FFT layout/scaling** was confirmed against a real 16-point
  FFT of a pure bin-2 cosine (magnitude-8.0 peaks at bins 2 and 14,
  matching `newVMCL.pas`'s own `TestFFTKnownValues` exactly) plus a full
  round trip, before the unit was written — see the shared FFT notes
  above.


### External bindings

- `cblas.pas` — machine-generated (`h2pas`) BLAS declarations, originally
  bound against OpenBLAS, providing `CBLAS_ORDER`, `CBLAS_TRANSPOSE`, etc.
  and base `cblas_*` function pointers/types. It now also selects Arm
  Performance Libraries or Apple Accelerate as the CBLAS backend where
  those are what's present, and hand-adds Accelerate's Fortran LAPACK
  (`dgetrf_`/`dgetri_`/`dgetrs_`) and its vForce/vDSP stand-ins for MKL
  VML and IPP — see "The define set, as it stands now" under
  `newVMConfig.inc` above for the selection rules and the calling
  conventions, which differ from MKL's.
- `OneAPI.pas` — hand-written bindings for LAPACKE (`lapacke_*`), Intel VML
  (`vmd*`), Intel IPP (`ipps*`), MKL memory management (`MKL_malloc` etc.),
  and MKL's VSL RNG (`vslNewStream`/`vdRngGaussian`/`vsRngGaussian`), plus the
  `TComplex16`/`TComplex8` record layouts (must stay bit-identical to
  `MKL_Complex16`/`MKL_Complex8` — two contiguous IEEE-754 floats — since
  several routines reinterpret a complex buffer as a flat real array via
  pointer casts, e.g. `fillRandom` and `RealToComplex`/`GetRealPart`).
  It additionally carries the sparse-solver bindings (PARDISO, RCI ISS
  FGMRES, `dcsrilu0`, and the Inspector-Executor Sparse BLAS quartet) plus
  `TMKLMatrixDescr` and the `SPARSE_*` constants — all declared only in
  the `HAVE_MKL` branch, since `newVMsparse.pas` is their sole caller and
  requires MKL unconditionally; see the `newVMsparse.pas` section above.
- `fftw3.pas` — see the dedicated "FFT/DCT/DST functions" section above.
  Like `cblas.pas`, it resolves its library at runtime via
  `LoadLibrary`/`GetProcedureAddress` rather than a link-time `external`:
  on this development machine, double-precision `libfftw3` only exists as
  a static `.a` (from a manual source build), while single-precision
  `libfftw3f` is only installed as a versioned runtime `.so.3` (via the
  distro's apt package, no `-dev` package, so no unversioned symlink) -
  dynamic loading against the exact versioned name works regardless of
  which of those a given machine happens to have.
- All four `newVM*` units declare `{$Linklib 'mkl_rt.so'}` plus `pthread`,
  `m`, and `dl`, guarded by `{$IFDEF UNIX}` — the comment in each file
  header explains why: `mkl_rt.so` `dlopen`s `libmkl_core.so` at runtime,
  which expects `libm`/`pthread`/`dl` already resolved in the process's
  global symbol table, or you get `symbol lookup error: ... undefined
  symbol: log10`-style failures. Don't remove these linklib directives
  even though nothing in the unit calls into them directly. This is purely
  a Unix/ELF dynamic-linker quirk — Windows PE imports are resolved per-DLL
  independently, so nothing analogous is needed (or emitted) there; see
  "Cross-platform library binding" below.

### Cross-platform library binding (`{$IFDEF UNIX}`/`{$IFDEF WINDOWS}` in `OneAPI.pas`)

`OneAPI.pas` targets Linux and Windows from the same source. On Unix,
every MKL- and IPP-backed routine keeps its original plain
`cdecl;external;` declaration (inside one big `{$IFDEF UNIX}` block),
resolved at link time via the `{$Linklib}` block — completely unchanged
from how the unit always worked.

On Windows, a static `external 'somedll.dll'` declaration turned out not
to be viable for *either* library, for related but distinct reasons — so
both are handled the same way: every MKL- and IPP-backed routine is
declared as a `var` of a matching procedural type (inside one big
`{$IFDEF WINDOWS}` block) instead of an `external` function, and resolved
at runtime via `LoadLibrary`/`GetProcedureAddress` (from `DynLibs`) in the
unit's `initialization` section. This mirrors the pattern `cblas.pas`
already uses for OpenBLAS (`LoadAddresses`/`TryInitializeCBLAS`), and
means call sites elsewhere (`newVM.pas` etc.) are unaffected either way —
calling a procedural variable uses the same syntax as calling a plain
external function.

- **MKL** (`lapacke_*`, `vmd*`/`vd*`/`vs*`/`vc*`/`vz*`, `MKL_malloc`
  et al., `MKL_*imatcopy`, `vslNewStream`/`vdRngGaussian`/`vsRngGaussian`)
  was originally assumed to ship one fixed-name merged runtime-dispatch
  DLL on Windows the way `mkl_rt.so` is fixed on Linux — **this turned out
  to be wrong**: real Intel oneAPI installs (confirmed on this machine for
  2025.3 and 2026.0/2026.1) ship a *versioned* dispatcher DLL
  (`mkl_rt.2.dll`, `mkl_rt.3.dll`, ...) with no unversioned `mkl_rt.dll`
  compatibility copy, and the version suffix increments across oneAPI
  releases. A hard-coded `external 'mkl_rt.dll'` therefore fails at
  runtime with "DLL not found" on every real install. `LoadMKLFunctions`
  resolves this by trying a fixed list of candidate names
  (`MKLCandidateLibs`: unversioned `mkl_rt.dll` first, then
  `mkl_rt.1.dll` through `mkl_rt.10.dll`) via `LoadLibrary`, caching
  whichever one is found (`GetMKLHandle`), then resolving every MKL
  symbol from that one handle via `MKLProc`. If a future oneAPI release
  bumps the suffix past 10, extend `MKLCandidateLibs`.
- **IPP** (`ippsCos_64f_A50`, `ippsVectorSlope_64f`/`_32f`, `ippsCopy_64f`,
  `ippsFlip_64f`/`_32f`/`_64fc`/`_32fc`, `ippsMulC_64f`/`_I_L`,
  `ippsAddC_64f_I`/`_32f_I`/`_64fc_I`/`_32fc_I`, `ippsSubC_64f_I`,
  `ippsDivC_64f_I`/`_32f_I`, `ippsSqr_64f_I`, `ippsExp_64f_I`, `ippInit`,
  `ippMalloc`, `ippFree`) is split across three separate DLLs even on
  Windows (`ippcore.dll`/`ippvm.dll`/`ipps.dll`, mirroring the Linux
  `libippcore.so`/`libippvm.so`/`libipps.so` triplet), and which DLL
  actually exports a given symbol is not reliably documented and can vary
  by IPP version (several of these are declared in `ipps.h` but actually
  resolve from `ippvm.dll`). `LoadIPPFunctions` resolves each one at
  runtime by trying `ipps.dll`, then `ippvm.dll`, then `ippcore.dll` via
  `IPPProc`, asserting if none of the three export it.
  `ippsAddC_64fc_I`/`ippsAddC_32fc_I` (added for `AddScalarZ`/`AddScalarC`
  - see `Diag`/`Norm` above) take their constant `val` **by value** as a
  `TComplex16`/`TComplex8` record, matching Intel IPP's own C signature
  (`IppStatus ippsAddC_64fc_I(Ipp64fc val, Ipp64fc* pSrcDst, int len)`) -
  the same by-value-record convention `lapacke_zlaset`/`lapacke_claset`
  already use for their `alpha`/`beta` parameters. Before wiring this into
  `newVMComplex.pas`/`newVMComplexSingle.pas`, a standalone scratch
  program (outside the project tree) called the real, linked
  `ippvm.dll`/`ipps.dll` on the development machine directly and
  round-tripped known complex values correctly - confirming FPC's `cdecl`
  on Windows x64 passes >8-byte structs "by value" via the same invisible-
  reference convention the DLL's own C compiler targets, rather than just
  assuming it from the `lapacke_zlaset` precedent alone.
- Both loaders are called from `OneAPI`'s `initialization` section
  (Windows-only), so nothing in `newVMtest.lpr` or elsewhere needs to call
  them explicitly.
- If `LoadMKLFunctions`'s or `LoadIPPFunctions`'s assert fires for a given
  symbol on Windows: for MKL, it means none of `MKLCandidateLibs` was
  found on `PATH` at all (check the oneAPI `mkl/<version>/bin` directory
  is actually on `PATH`, and consider whether the installed version's
  suffix exceeds the hard-coded range); for IPP, it means none of the
  three DLLs export that exact symbol name (check the installed IPP
  version's actual DLL layout, e.g. via `dumpbin /exports`, and extend
  `IPPProc`'s search list if needed).

### CBLAS/LAPACKE calling convention gotchas (complex units)

When touching `newVMComplex.pas`/`newVMComplexSingle.pas`:
- `cblas_zgemm`/`cblas_cgemm` take `alpha`/`beta` **by pointer**
  (`@alpha`/`@beta`), per the CBLAS C convention for complex scalars — unlike
  the real `dgemm`/`sgemm`, which take them by value.
- `lapacke_zlaset`/`lapacke_claset` take alpha/beta **by value** as complex
  scalars, matching the LAPACKE C signature.
- MKL's VSL has no complex Gaussian generator, so `fillRandom` on the complex
  types reinterprets the complex buffer as a real array of twice the length
  and calls the real generator once (valid only because the complex record
  layout is exactly two contiguous reals).

### Row-major matrix layout throughout

Every LAPACKE/CBLAS call passes `CBlasRowMajor` explicitly — this codebase
consistently uses row-major storage, unlike Fortran-native
column-major LAPACK. Keep new routines consistent with this.

### `newVMTests.pas` and `newVMtest.lpr`

`newVMTests.pas` is the real automated test suite, using FPCUnit
(`fpcunit`/`testregistry` — the `TestRegistry` unit already pulled into
every `newVM*` unit's `uses` clause turned out to be exactly this
framework). One `TTestCase` per type — `TVMobjTests`, `TVMobjSTests`,
`TVMobjZTests`, `TVMobjCTests`, `TVMobjITests`, plus three conditionally
compiled ones (`TVMobjCLTests`, `TVMobjMTLTests`, `TVMSparseTests`, all
described below) — each registered via `RegisterTest` in the unit's
`initialization` section. Coverage per
`TVMobj`/`TVMobjS`/`TVMobjZ`/`TVMobjC` type: construction and
dimension-validation asserts, `Element[r,c]` get/set (including
out-of-range and non-square addressing), `writeMatrix`, `fillRandom`
(exploits the hard-coded seed — see below), `Id`, `DataPtr` (real types),
`CopyObj*` independence, `MatMult*`, `LinearSolve*`, `Invert*` (verified
via `A*Invert(A) ≈ Identity`, and that `A` itself is left untouched),
`Kron*` (a small known-value 2×2⊗2×2 case, checked block-by-block),
`Diag*` (known-value column-vector-to-diagonal-matrix check, plus the
non-column-vector assertion path), `Norm*` (a classic 3-4-5 known value,
complex-valued via two purely-real/purely-imaginary components so
`|3|²+|4i|²=25`), `Trace*` (a known-value 3×3 case, plus the non-square
assertion path — the complex types' cases check both `.re` and `.im` of
the summed diagonal), `Det*` (a known-value 2×2 case checked against
`ad-bc`, plus a deliberately-singular 2×2 case verifying the determinant
comes out exactly 0 with no special-casing, and the non-square assertion
path), `FlipUD*`/`FlipLR*` (a known-value non-square 2×3 case each,
checked element-by-element), `MergeUD*`/`MergeLR*` (a known-value case
each checked element-by-element plus the result's `Rows`/`Cols`, and the
column/row-mismatch assertion path respectively), `Reshape*` (a known-value
2×3 -> 3×2 case verifying the row-major element order is preserved, plus
the element-count-mismatch assertion path) and `Repmat*` (a known-value
1×2 tiled 2×2 case, plus the non-positive-repetition assertion path),
every operator overload including the assertion paths, the elementwise VML
functions, and
`DCT1`..`DCT4`/`DST1`..`DST4` (each verified as a self-inverse or
mutual-inverse round trip at the exact FFTW scale factor for that kind -
see the "FFT/DCT/DST functions" architecture section above), `AddScalar*`
(a known-value case, plus confirming `A` itself is left untouched - the
two complex types additionally cover the plain-`Double`/`Single`
overload, verifying it only shifts the real part) and `SubMatrix*` (a
known-value 3×3→2×2 case, plus the out-of-bounds assertion path). The two
real types (`TVMobjTests`/`TVMobjSTests`) additionally
cover `Find` (known-value checks against each `TVMCompareOp`). The two
complex types additionally cover
`RealToComplex*`/`GetRealPart*`/`GetImagPart*`/`SplitComplex*`,
`EigDecompose*` (verified via the defining equation `A*v = lambda*v`, not
hard-coded eigenvectors, since LAPACK doesn't guarantee a particular
sign/normalisation), the mixed real/complex operators, and
`FFT_R2C`/`FFT_C2R`/`FFT`/`IFFT` (round-trip and a known-value DC-component
check). `TVMobjITests` covers the narrower subset that actually applies to
`TVMobjI` (see "`newVMI.pas`" above) — construction, `Element[r,c]`,
`writeMatrix`, `fillRandom` (both determinism and bounds), `Id`, `DataPtr`,
`CopyObjI`, `Transpose`, `linspace`, `Gather` (including the
no-non-zero-elements assertion path) — with no operator/MatMult/
LinearSolve/Invert/VML coverage, since `TVMobjI` has no such members.

**Three test cases are conditionally compiled** rather than always
present, each gated on its config define across all four of its `uses`
entry, class declaration, implementation, and `RegisterTest` call — so on
a machine without that backend the suite never references the unit at
all, and simply reports a smaller test count. This is the same "probe once
at config time, degrade gracefully" contract `PUREPASCAL`/`HAVE_FFTW`
already establish, chosen deliberately over registering tests that would
need their own runtime skip-or-pass-vacuously logic.

`TVMobjCLTests` (`HAVE_OPENCL`) and `TVMobjMTLTests` (`HAVE_METAL`) are
the GPU pair, covering the same core-object-shape subset as
`TVMobjSTests` — construction including the `Create(r,c,Values)` overload,
`Element` get/set, `writeMatrix`, `fillRandom`, `Id`, `CopyObjCL`/
`CopyObjMTL`, `Transpose`, `linspace`, every operator overload, the
elementwise functions, `MatMultCL`/`MatMultMTL` — plus the two things
only a GPU type has: the `ToDevice`/`ToHost` bridge to `TVMobjS`, and
`FFT`/`IFFT`. No `LinearSolve`/`Invert`/`Kron`/`Diag`/`Det`/`Flip*`/etc,
since neither unit implements them (see the GPU backends section above).

`TVMSparseTests` (`HAVE_MKL`) is gated for a different reason than the two
above — not an optional accelerator, but the fact that PARDISO/RCI FGMRES
have no fallback of any kind (see the `newVMsparse.pas` section). Its 8
tests cover `TripletsToSparse`'s duplicate merging,
`SparseDiag`, `SetDiagonal`, `SparseAdd`, `PardisoSolve` in both
symmetric-positive-definite and general modes, and `FGMRESSolve` with and
without the ILU0 preconditioner. Unlike most known-value tests elsewhere
in this suite, the four solve tests assert the **residual** `A*X - B ≈ 0`
row by row rather than comparing `X` against hard-coded expected values,
which would be fragile at any fixed number of digits.

One reusable trick worth knowing: `fillRandom` seeds a fresh VSL stream
with a hard-coded constant (777) on every call, so two same-sized
`fillRandom` calls produce bit-identical data — several tests exploit this
via the `=` operator (e.g. `TestFillRandomDeterministic`) instead of
needing a real "are these matrices approximately equal" helper.

`newVMtest.lpr` is now a thin FPCUnit console runner (based on the
`simpletestrunner` pattern: `TPlainResultsWriter` + `TTestResult` over
`GetTestRegistry`) — it just runs everything `newVMTests.pas` registered,
prints a plain-text pass/fail report, and sets a non-zero exit code on any
failure or error, so `./newVMtest` is a real CI-style gate. It no longer
does the old eyeballed demo (real→complex promotion, identity fill, timed
matmult/solve/eigendecompose) or handles any CLI args (including the old
`-h`/`--help`); `hirestimer.pas` is consequently unused by the current
project files, though it still exists in the repo as a general-purpose
`THighResTimer` if timing is needed again.

Building this suite surfaced two real, pre-existing bugs, both fixed as
part of adding the tests (not just worked around):
- `calcoffset` — see the "Core object shape" section above.
- `LinearSolve`/`LinearSolveS`/`LinearSolveZ`/`LinearSolveC` all asserted
  `A.Rows = B.cols` instead of `A.Rows = B.Rows` before checking the solve.
  Since `B.cols` is actually the LAPACKE `nrhs` (number of independent
  right-hand-side vectors, unconstrained relative to `A.Rows`), this
  incorrectly rejected the common single-RHS case (`B` as an Nx1 column)
  for any N other than 1. Undetected before because the old demo always
  passed a square `B`.

Note: `newVMtest.lpi` lists `newvmconvert.pas` (unit `newVMConvert`) as a
project file, but that file does not currently exist in the repo — check
before assuming it's present when the `.lpi` is the source of truth for
project membership.

### Benchmarks (`newVMbench.lpr`, `newVMCLbench.lpr`, `newVMCLfft8192bench.lpr`)

Three standalone timing programs, separate from the correctness suite.
All three build with **plain `fpc`, no `lazbuild`/`.lpi`** — the same
approach `newvmconfigure.lpr` uses, since none needs an LCL/GUI
dependency:

```
fpc -Fu. -Fi. newVMbench.lpr
```

- **`newVMbench.lpr`** — host only, all four `TVMobj*` types. Times
  `MatMult`/`LinearSolve`/`Invert` at N = 10/100/1000, plus `FFT`/`IFFT`
  (complex double and single, round-tripped and checked against the
  original) and `EigDecompose`/`EigDecomposeS` (checked via `A*v =
  lambda*v` for every eigenpair, the same verification
  `TestEigDecomposeSatisfiesEigenEquation` uses). `EigDecompose` gets its
  own shorter `NsEig` list (10/50/100, no 1000): `PurePascalEigHqr2` is
  the same asymptotic O(N³) as LU-based `Invert` but with a materially
  larger constant, so N=1000 under `PUREPASCAL` risks dwarfing every other
  row for little insight.
- **`newVMCLbench.lpr`** — host versus GPU, on the only two operations
  both sides implement: complex `FFT`/`IFFT` and real matrix multiply.
  Host is `TVMobjS`/`TVMobjC`, GPU is `TVMobjCL`. N runs 1024 → 16384 by
  doublings, same input data on both sides, and every row reports a
  correctness residual alongside the two timings so a suspiciously fast
  GPU number can be told apart from a genuinely fast one. Builds and runs
  without `HAVE_OPENCL`, printing a notice and leaving the GPU columns
  blank.
- **`newVMCLfft8192bench.lpr`** — a follow-up narrowed to N=8192 but with
  much finer timing: it separates each side's very *first* `FFT`/`IFFT`
  call from the average/min/max of 100 repeats.

Two measurement subtleties documented in the programs themselves, both
worth knowing before reading or extending a results table:

- **`PUREPASCAL` versus library-backed is a compile-time choice, not a
  runtime switch**, so getting both numbers means building `newVMbench`
  **twice** against two different `newVMConfig.inc` contents and running
  the two binaries separately. `PrintBackend` reports which defines the
  binary was actually built with, so a table assembled from two runs stays
  self-documenting. Note also that FFT/IFFT's backend is driven by
  `HAVE_FFTW`, *independently* of `PUREPASCAL` — so the common
  "`PUREPASCAL` forced on, FFTW still detected" build still times FFTW for
  the FFT rows while everything else runs its plain-Pascal body.
- **The GPU MatMult timing deliberately includes one readback.**
  `MatMultCL` enqueues its kernel and returns without waiting (OpenCL
  queues are asynchronous), so timing it alone would measure enqueue cost,
  not execution. `newVMCLbench` therefore wraps `MatMultCL` *together
  with* the following `ToHost` — whose `clEnqueueReadBuffer` is blocking
  and, on `newVMCL.pas`'s single in-order queue, cannot complete before
  the kernel does. That is the only way to observe real kernel time from
  outside the unit, and a real caller pays for the readback anyway.
  `FFT`/`IFFT` need no such wrapping, since they already `clFinish` before
  returning.

`newVMCLfft8192bench` earned its keep: `newVMCLbench`'s GPU FFT numbers
were flat at ~190–380 ms across *every* N from 1024 to 16384 — not
scaling with N the way an O(N log N) transform must. The repeat-versus-
first-call split confirmed the cost was per-call clFFT plan baking rather
than the transform, which is what motivated `newVMCL.pas`'s plan cache
(commit `e982929`). Measurements live in
`perf/newVMCUDAvsCLFFTperformance.rtf`.

**`newVMbench` on the P620's 5995WX** (2026-12-10, all libraries, one
call each, N = 1000, ms; MatMult / LinearSolve / Invert): double real
8.67 / 9.92 / 25.4; single real 5.25 / 3.95 / 15.5; double complex
20.6 / 15.1 / 63.9; single complex 15.0 / 6.90 / 32.3. The double
MatMult is about 230 GFLOP/s, so OpenBLAS (kernel `Zen`, 64 threads) and
MKL (64 threads) both run their threaded AVX2 paths on this chip. The
N = 10 and 100 rows are mostly first-call start-up. No figures from the
earlier processor exist for this program.

One asymmetry to expect in `newVMbench`'s complex results, which is
correct rather than a bug: `LinearSolveZ`/`LinearSolveC` have **no
Accelerate branch at all** — Apple's `zgetrs_`/`cgetrs_` crash with an
access violation whenever a factored pivot has an exactly-zero imaginary
part — so both always run their `PurePascalLU*` path in *either* build,
and their two timings should come out essentially identical.


### `hirestimer.pas`

Platform-specific high-resolution timer (`THighResTimer`), using
`clock_gettime(CLOCK_MONOTONIC, ...)` on Unix, plus a `TProfiler`
convenience wrapper (`Profiler.Start`/`Profiler.Stop`, both global
singletons instantiated in the unit's `initialization` section). No
longer referenced by `newVMtest.lpr` (now an FPCUnit console runner that
doesn't time anything), but used by `demos/SpectralDiff` to time the
spectral-differentiation call, and by all three benchmark programs (see
"Benchmarks" above) — specifically so neither the demos nor the benches
need an external timing package (e.g. EpikTimer/`etpackage`) as a
dependency.

### `demos/`

Each subdirectory is a standalone Lazarus GUI project (own `.lpi`/`.lpr`/
form unit/`.lfm`) demonstrating `newVM` capabilities, built against the
top-level units in place via `OtherUnitFiles=../..` in its `.lpi` (no
copying) - build with `lazbuild --lazarusdir=<path> demos/<Name>/<Name>.lpi`
same as the main project. Both require the `TAChartLazarusPkg` and `LCL`
packages. Compiled binaries and each demo's own `lib/` output are
`.gitignore`d via a pattern scoped to `demos/*/` (see the top of
`.gitignore`), not hardcoded per demo.

- **`FunctionPlot`** — plots `y = f(x)` over the real line via a
  `TChart`/`TLineSeries`, computed with `TVMobj.linspace` plus the
  elementwise `Exp`/`Sin`/`Sqr`/`*` functions from `newVM.pas`. Default
  function is `y = exp(-0.1*x^2) * sin(3*x)`, 1000 points over `[-10,10]`.
- **`Resonance`** — resonance and damping of the standard second-order
  system `H(s) = wn^2/(s^2 + 2 zeta wn s + wn^2)`, on two `TVMPlot2D`s
  stacked in a panel: the impulse response `h(t)` above and the
  magnitude response `|H(jw)|` below, one curve per damping ratio
  ticked in a check group (0.05 .. 2.0, eight choices, coloured the same
  on both plots), with spin edits for the natural frequency `fn` (Hz)
  and the number of periods of `fn` to show. Each response is a
  one-line newVM vector expression: the three impulse-response cases
  (under-, critically and over-damped) with elementwise `Exp`/`Sin` and
  the operators, e.g. `K * (Exp((-z*wn) * T) * Sin(wd * T))`; the
  magnitude as `Exp(-0.5 * Ln(D))` for `D^(-1/2)` since newVM has no
  elementwise reciprocal, with `AddScalar(-Sqr(R), 1)` for `1 - r^2`
  since there's no scalar-minus-vector operator either. The memo gives
  per ratio the textbook figures - `Q = 1/(2 zeta)`, the 2 % settling
  time, the damped frequency, and for `zeta < 1/sqrt 2` the peak gain
  and resonant frequency. Calls `ClearSeries` before each `SetData`
  for the same reason `JetVent` does (a varying number of series).
  Verified by screenshot: `zeta = 0.1` peaks at 5.03 near `fn`, matching
  `1/(2 zeta sqrt(1 - zeta^2))`.
- **`BumpFunction`** (added 2026-12-10) — the smooth bump function
  `exp(1 - 1/(1 - x^2))` (0 outside -1 .. 1) on a `TVMPlot2D` over
  -1.5 .. 1.5, with `1 - x^2` and `cos(pi x/2)` cut to 0 outside -1 .. 1
  for comparison. The inside points are newVM vector expressions
  (`Exp(AddScalar(-Reciprocal(D), 1))`); the zeros either side are joined
  on with `MergeLR`. The form is created in code. `--snapshot=<file.png>`
  saves the plots (`_error`, `_coeffs`), prints the figures and exits.
  - **Drawn from a Chebyshev interpolant** since the same day, at the
    user's request ("to machine double accuracy"): f sampled at
    `cos(pi j/N)`, coefficients by `DCT1`, N doubled from 16 until the
    largest coefficient in the top half is below eps times the largest
    (N = 512; they pass eps at k = 218, falling like exp(-c sqrt k) as f
    is not analytic at -1 and 1), then the barycentric formula. Lower
    plots: the error in eps at 3999 points against f worked in Extended,
    and log10 of the even coefficients.
  - **Double barycentric sums leave about 20 eps at N = 512** (uCheb's
    `BaryLag1D`; 14 eps at 256, 196 at 65536): rounding of the terms and
    sums, not truncation. The demo's `BaryLagExt` carries them in
    Extended and gets 1.2 eps. Extended is Double on Win64 and AArch64,
    so there it is no better.
  - **First derivative on the top plot** (2026-12-11): `ChebDerivative`,
    the coefficient recurrence `c'[k-1] = c'[k+1] + 2k c[k]` on the
    series cut at k = 218, back to point values with `DCT1` (interior
    coefficients halved), then `BaryLagExt`. Largest error 5.6e-13
    against the formula in Extended: the recurrence multiplies rounding
    error by 2k. Peaks at +-2.17 near x = -+0.76.
  - A stopping rule on the *sum* of the top coefficients never passes:
    the rounding floor (~1e-17 each) grows with N. **Trap hit**: `V.Create(1, N)` on a `TVMobj`
  variable leaves its data nil (the first call into MKL then fails);
  write `V := TVMobj.Create(1, N)`.
- **`weak_deriv`** (added 2026-12-11; project `WeakDeriv`,
  `uweakmain.pas`; the folder name is the user's) — the weak derivative
  of a rectangular pulse, a triangular pulse or a sine on -2 .. 2,
  evaluated with a set of bump test functions
  `phi_a(x) = b((x - a)/h)/(c h)`, b the bump of `BumpFunction`,
  c = 1.2069003224 its integral. The unit's header has the definitions.
  - **How**: a uniform grid of 1601 points. Row i of a matrix `DPhi` is
    `phi_a'(x_j) dx` for the i-th centre (every grid point whose bump
    fits in the domain), so `v_h = -MatMult(DPhi, u)` is the trapezium
    rule for all the test functions at once; `MatMult(Phi, u)` is u
    averaged the same way. Three half-widths, h, h/2, h/4 (h = 0.4 or
    0.2).
  - **Plots**: u, its average and every (2h/dx)-th test function above;
    v_h for the three widths, with the ordinary derivative where there
    is one, below. The memo has the figures.
  - **Results**: the pulse gives a bump at each edge of height 1/(c h)
    (2.07, 4.14, 8.28) and area 1.000000, the delta functions; against
    the exact `phi(a + 1/2) - phi(a - 1/2)` the error is 1e-4, 1e-3,
    9e-3, of order dx^2/h^3 (the edge is on a grid point and given the
    value 1/2). The triangle gives the step function to 1e-13
    more than h from a corner (reference rule). The sine's error is 0.38, 0.097, 0.024:
    fourfold a halving.
  - **Gauss-Legendre and Clenshaw-Curtis** (same day, a "Quadrature"
    list, n = 20/40/80/160 a test function, and "Split at edges and
    corners"). In t = (x - a)/h every test function is on -1 .. 1, so
    one set of nodes and weights serves all: u sampled at a + h t_k (a
    matrix) times the column -w b'(t)/(c h). Gauss nodes by Newton
    (`GaussLegendre`); Clenshaw-Curtis from `TCheb` in
    `../Chebyshev/NormalIntegration/uCheb.pas`. Split maps the rule to
    each smooth piece (`Kink` holds the positions).
  - **The memo lists all five rules' largest error for each h**, against
    the exact form for the pulse and split Gauss with 400 nodes
    otherwise. At h = 0.1, n = 80 (trapezium 81 points):
    - pulse: trapezium 9e-3, Gauss 0.21, Clenshaw-Curtis 0.22, split
      1.5e-10 and 6.5e-10;
    - triangle: 1.8e-4, 2.1e-4, 2.1e-4, split 1.2e-10 and 5.2e-10;
    - sine (n = 40): trapezium 1.6e-5, Gauss 2.8e-6, Clenshaw-Curtis
      5.2e-8.
    Across an edge the two rules go as 1/n and are worse than the
    trapezium rule, whose edges are on grid points.
  - **`Math.Max(0, 1 - Abs(X))` returned a Single again** (the triangle;
    see newVMstats): it put 1e-8 into every rule. Written as an `if`.
    And `for N in [40, 400]` is a set of byte: 400 became 144.
  - **Test function choice** (same day, second list, `--test=<0..2>`;
    `Bump`/`BumpDeriv` switch on the unit variable `TestKind`): the
    bump, `(1 - t^2)^4` (c = 256/315), and `(1 - t^2)^4 (1 - 13 t^2/3)`,
    which has no second moment (c = 256/315 x 20/33; negative for
    |t| > 0.48). Neither polynomial is infinitely differentiable at the
    ends; a first weak derivative needs only b = 0 there. Results:
    - Gauss and Clenshaw-Curtis with 20 nodes are at rounding error
      (1e-14) for both, on the sine and, split, on the pulse; the bump
      needs 80 for 1e-10.
    - v_h - u' on the sine at h = 0.4, 0.2, 0.1: bump 0.38, 0.097,
      0.024; polynomial 0.22, 0.056, 0.014; fourth order 4.9e-3,
      3.1e-4, 2.0e-5 (sixteenfold a halving).
    - On the pulse each gives its own shape at the edges, the fourth
      order one with negative side lobes; peaks 1/(c h).
  - **Second weak derivative** (2026-12-11, third list, `--order=<1|2>`;
    unit variable `Order`, `BumpDeriv2`, `Scale` = (-1)^k/(c h^k)):
    `v_h = +integral u phi_a'' dx`, everything else the same.
    - Pulse: `phi'(a + 1/2) - phi'(a - 1/2)`, a doublet at each edge,
      size 1/h^2 (bump: 11.2, 45.0, 179.5 at h = 0.4, 0.2, 0.1); area
      0.000000 and first moment about the edge -1.000000, as delta'.
    - Triangle: the test function's shape at each corner, areas
      1.000000, -2.000000, 1 (the slope's jumps).
    - Sine: v_h + pi^2 sin(pi x) is 1.2, 0.30, 0.077 with the bump and
      1.5e-2, 9.8e-4, 6.2e-5 with the fourth-order polynomial.
    - Quadrature is harder: at h = 0.1 the trapezium rule's error on
      the pulse is 1.9 (in 180), split Gauss with 80 nodes 2.8e-6 for
      the bump and 1.9e-12 for the fourth-order polynomial.
  - `--func=<0..2>`, `--h=<0|1>`, `--quad=<0..2>`, `--nodes=<0..3>`,
    `--split`, `--snapshot=<prefix>` (`_u.png`, `_deriv.png`, prints the
    memo). Build with `--ws=gtk2`.
- **`weak_laplace`** (added 2026-12-11; project `WeakLaplace`;
  `uweaklapmodel.pas` the numerics, whose header has the derivation,
  `uweaklapmain.pas` the form) — the two-dimensional weak Laplacian as a
  matrix, and a parallel plate capacitor in an earthed box solved with
  it, the equipotentials on a `TVMPlot2D`.
  - **Operator**: test functions are products `g(x - xa) g(y - ya)` of
    `weak_deriv`'s three, one a node; u is joined up bilinearly (hats).
    1-D matrices `P = integral psi_j g_i` (Gauss, 20 a cell) and
    `D2 = integral psi_j g_i''`, which by parts is the second difference
    of g_i at node j over dx. `L = Kron(D2, P) + Kron(P, D2)`.
  - **Walls** (u = 0): a test function overlapping a wall is folded back
    with its sign changed (a harmonic function continues through a flat
    earthed wall as minus its mirror image), so every interior node has
    an equation.
  - **Plates**: potential +-1 known, charge unknown. The line charge
    density is hats along each plate, `sum sigma_k psi_k`, and enters as
    `g(yp - ya) P[ax, k]`. Unknowns u and sigma, one dense
    `LinearSolve` of `[L B; S 0]`, built with `MergeLR`/`MergeUD`.
    **Point charges at the plate nodes gave the wrong total** (5.5 to
    9.5 against 8.47): a narrow test function samples them unevenly.
  - **The test function must be narrow.** The sampled symbol
    `sum_m b(m dx/h) cos(m theta)` goes negative once h passes about
    1.5 grid steps for the bump, 2.5 for the polynomial, 3 for the
    fourth-order one; then some grid modes are invisible, L is nearly
    singular and the contours ripple (visibly at bump, h = 3 dx). The
    memo gives the ratio (`SymbolRatio`) and warns below 0.02.
    A first version used weak_deriv's trapezium rule on the grid, which
    with so few points does not annihilate constants; the hat trial
    functions fixed that.
  - **Results** (61 x 61, plates at y = +-0.2, |x| <= 0.5, polynomial,
    h = 2 dx): charge 8.4838 against 8.4689 by five-point finite
    differences on the same equations; capacitance 4.24 a unit depth
    (ideal width/separation 2.5; the rest is fringing, the outer faces
    and the box); largest |u - u_fd| 0.019, at the plate ends. Every
    test function and width gives a charge within 0.25 % of the finite
    difference one. 81 x 81: 8.4432 against 8.4289, L built in 0.75 s,
    6323 unknowns solved in 0.84 s, about 1.5 GB. Matches a numpy
    prototype (scratch).
  - **Operator check** on `sin(pi(x+1)) sin(pi(y+1)/2)`: 8e-4 of the
    largest value at the default, but 2.6 % for the polynomial at
    1.5 dx and 53 % for the fourth-order one at 1.25 dx: the joined-up
    u has its curvature at the nodes and a narrow test function samples
    it unevenly.
  - **`TVMPlot2D` gained `Series[i].Segments`** for this (default
    False): the points drawn as separate lines, one a consecutive pair
    (`GL_LINES`), for contour pieces that come in no order. The IDE
    needs rebuilding to show it in the Object Inspector.
  - **Electric field lines** (same day, a check box, on by default;
    `--nofield`): `FieldLine` follows E = -grad u (midpoint rule, a
    quarter of a grid step) from eleven points on each face of the top
    plate to the bottom plate or a wall, with an arrowhead half way.
    The gradient is the bilinear interpolant's in the point's own cell
    (`FieldAt`): node differences taken through a plate would mix its
    two sides. The lines from the walls to the bottom plate are the
    outer-face lines' images in y = 0, u being odd in y.
  - **Standard Galerkin for comparison** (2026-12-11,
    `SolveGalerkin`; a fifth list, `--show=<0..2>`, picks whose
    equipotentials the centre plot draws: weak, Galerkin, finite
    differences). Hats as test functions and one integration by parts:
    `-(Kron(K, M) + Kron(M, K))`, K = tridiag(-1, 2, -1)/dx, M =
    tridiag(1, 4, 1) dx/6; the plate charge enters as M along the
    plate's row. Same `SolvePlates`. The memo and the two right-hand
    plots carry all three.
    - Nodes an equation: weak 25 (h up to 2 dx; 49 at 3 dx), Galerkin
      9, finite differences 5. The count ignores entries below 1e-12
      of the row's largest: a test function ending exactly on a node
      leaves rounding dust there.
    - Charge at 41 / 61 / 81 nodes: weak 8.5715 / 8.4838 / 8.4403,
      Galerkin 8.5826 / 8.4922 / 8.4470, finite differences 8.5504 /
      8.4689 / 8.4289. All fall about linearly in dx, towards about 8.31
      (the finite-difference figures extrapolated), so all three are
      first order here and finite differences are nearest.
    - u at 61: Galerkin - finite differences 0.027, weak - Galerkin
      0.008, at the plate ends.
    - The dense solve times (276 / 541 / 412 ms at 61) say nothing
      about the stencils; a sparse solver's would.
  - **FEM4 with a sparse solve** (2026-12-11, `uweaklapfem.pas`,
    `SolveFEM4`; fourth `--show` choice, a fourth memo column and plot
    series). One `TFace_Q4V1` a grid cell, `TAssembly.Add` (the overload
    that eliminates fixed nodes: walls 0, plates +-1), `TripletsToSparse`,
    `PardisoSolve(.., True)`. The `.lpi` reaches the FEM4 source
    folders (`../../Delphi OOFEM/FEM4/Development/Source/...`).
    - **Charge**: the reaction K u at each plate node (the cells
      touching the plate recomputed after the solve), so a point charge
      a node. `SolveGalerkin(.., Lumped = True)` takes the charge the
      same way, densely: its u agrees with FEM4's to 1.4e-12 and the
      charge to every digit (8.4001 at 61). The hat-density Galerkin
      gives 8.4922, its end hats reaching a cell beyond the plate.
    - **Timing at 61 x 61**: PARDISO 7.5 ms for 3,419 unknowns (29,691
      non-zeros) against 270-520 ms for the dense solves. Assembly
      73 ms, about 18 us a cell: the element's `Calc` allocates
      several `TVMobj`s.
    - **Finer grids** (cached for each separation): 121 / 241 / 481
      give charge 8.3558 / 8.3337 / 8.3226, assembly 0.30 / 1.1 /
      4.1 s, solve 25 / 77 / 307 ms (228,959 unknowns). Extrapolated to
      a grid step of 0: 8.311. So at 61 the errors are FEM4 +1.1 %,
      finite differences +1.9 %, weak +2.1 %, hat Galerkin +2.2 %.
    - **heaptrc is off in this `.lpi`** since then: with it the
      assembly took five times as long (363 ms at 61, 20 s at 481).
      Start-up is about 8 s for the 481 grid.
  - **Show the elements / nodes** (2026-12-11, two check boxes, off by
    default; `--elements`, `--nodes`): the grid's cell edges in light
    grey under everything (series 0, `Segments`) and its nodes as 3 px
    markers on top (series 6). One grid serves all four methods; the
    cells are FEM4's and Galerkin's elements.
  - **Triangular elements** (2026-12-11, a sixth list, `--elem=<0|1>`;
    `SolveFEM4(.., Triangles, ..)`): two `TFace_T3V1` a cell, cut from
    its lower left to its upper right corner, through the base class
    `TElement`. On a square grid they assemble to the five-point finite
    difference equations exactly: u agrees with `SolveFD` to 9e-15
    and the charge is 8.4689 at 61 (8.3893 / 8.3502 / 8.3308 at 121 /
    241 / 481, the same limit 8.311). The triangle's `Calc` takes 3 us
    against the quadrilateral's 18, so the 481 grid assembles in 1.5 s
    against 4.1 s. **The triplet arrays are sized
    cells x elements a cell x nodes^2**: at the quadrilateral's 16 a
    cell the triangles' 18 overran the heap (a crash in the RTL's
    memory manager, and a hang in the GUI). "Show the elements" draws the
    diagonals. The finer-grid table is cached for each separation and
    element type.
  - **gmsh unstructured mesh** (2026-12-11, third `--elem` choice,
    `--elem=2`; `uweaklapgmsh.pas`, class `TGmshCapacitor`). Needs
    `gmsh` on the PATH (4.12.1 here); without it the memo says so and
    quadrilaterals are used.
    - **Mesh**: a `.geo` written to the temporary folder (deleted
      after): the box, the plates as lines embedded in the surface
      (`Curve{5, 6} In Surface{1}`), sizes from two Distance/Threshold
      fields - dx/16 at the four plate ends, dx/2 along the plates,
      3 dx half a unit away, dx the chosen grid's step. Run by
      `Sto_ShellExecute`, read by `TGmsh` in `MshFileVersion = 1`.
      Physical curves 1 (walls), 2 (top plate), 3 (bottom plate) give
      the fixed nodes from the line elements.
    - **Solve**: `TFace_T3V1`, `TAssembly` with elimination,
      `PardisoSolve`. Charge = reactions; sigma = reaction over the
      half-lengths of the plate edges at the node.
    - **Drawing**: contours triangle by triangle (`ContourMesh`); field
      lines from the triangles' own constant gradients, found through a
      bin search (`Locate`; the unit variable `CurMesh` switches
      `FieldAt`), so they bend at element edges where the mesh is
      coarse; "Show the elements"/"nodes" draw the mesh. The centre
      line plot and the differences use the solution interpolated at
      the grid's nodes (`SampleGrid`).
    - **Results** (default plates, dx = 1/30): 3,212 nodes, 6,342
      triangles, 2,986 unknowns, charge 8.3331 - 0.27 % above the
      limit 8.311, against 1.1 % (quadrilaterals) and 1.9 %
      (triangles) on the square grid with 3,419 unknowns. Meshing
      179 ms, assembly 22 ms, solve 7 ms. Sizes halved: 11,836
      unknowns 8.3193; 47,312 8.3143; in a console run 188,946 8.3128
      and 755,538 8.3120 (meshing 38 s, solve 1.3 s).
    - The finer-mesh table (two halvings) is cached for each
      separation, element type and grid.
  - **Spectral elements** (2026-12-12, `--elem=3` even mesh, `--elem=4`
    graded; `--order=<0..4>` for order 2, 4, 6, 8, 10;
    `uweaklapsem.pas`, class `TSpectralCapacitor`, whose header has the
    method). **The default element choice since the same day.** The
    element is FEM4's `TFace_QnV1` (below) through `TAssembly.Add`.
    - **Element**: a rectangle with (P+1)^2 Gauss-Lobatto-Legendre
      nodes and quadrature on them. 1-D stiffness `K1 = D' diag(w) D`
      (exact), mass `diag(w)`. A rectangle's entries are
      `(hy/hx) K1[i,k] w_j` (same j) plus `(hx/hy) w_i K1[j,l]` (same
      i). Fixed nodes eliminated, `TripletsToSparse`, `PardisoSolve`;
      charge = reactions.
    - **`CXS.FEMLAP.Face_QnV1.pas`, `TFace_QnV1`** (added to FEM4's
      `Source/Elements` 2026-12-12): a quadrangle of order P (1-30,
      `DefaultOrder` 6; `CreateOrder(P)` or `Order :=`), one unknown a
      node, local node `j (P+1) + i`. Geometry is the straight-sided
      quadrangle through the four corner nodes; `SetCorners` places
      every node. `Calc` gives a dense K (and a diagonal M when
      `Transient`); `SetSourceOnFace/Edge/Node`, `CornerNode`,
      `EdgeNode`, `Xi[]`, `Weight[]`. Checked on a skewed quadrangle,
      order 7: rows of K sum to 1e-14, K times a linear function is
      1e-14 at interior nodes, K symmetric, area exact.
    - **Cost of going through the library**: the dense element matrix
      stores the rectangle's zeros (2.2 M non-zeros at order 6 against
      0.53 M), and `TAssembly.Add` reads it entry by entry. Order 6
      graded: assembly 156 ms, solve 84 ms (25 and 68 ms with the
      demo's first, hand-assembled version); order 10 graded 2.4 s
      (0.47 s). Same charges to 1e-6. The memo's table of ten solves
      makes the demo take about 6 s to start.
    - **Mesh**: lines x = const, y = const about 0.25 apart, the plates
      on element edges. Graded: lines at h 0.15^k (k = 1 .. layers)
      either side of each plate end in x and y; layers = the order, 8
      at most. **12 layers at 0.15 (elements of 1e-10) lose the charge's
      fourth digit to rounding**; 0.3 with 12 is fine.
    - **Charge** at the default plates, order 2 / 4 / 6 / 8 / 10:
      even mesh 8.5999 / 8.3891 / 8.3475 / 8.3323 / 8.3250 (207 to
      6,159 unknowns); graded 8.3418 / 8.31185 / 8.311502 / 8.311497 /
      8.311495 (927 to 158,799 unknowns). **So the
      charge is 8.31150**, where the grids and gmsh meshes extrapolated
      to 8.311. The even mesh gains little from the order: the 1/sqrt
      singularity at the plate ends.
    - The equipotentials, field lines and differences use the solution
      evaluated at the grid's nodes (`SampleGrid`, barycentric). The
      charge density leaves out nodes within 0.004 of the ends. "Show
      the elements"/"nodes" draw the mesh lines and the nodes. The memo
      has the charge against order for both meshes, cached for each
      separation.
    - FPC: a nested procedure cannot use the outer routine's locals as
      `for` counters ("illegal counter variable").
  - The form keeps the contour plot's x and y scales about equal by
    setting the right panel's width (`FormResize`).
  - `--grid=<0..2>`, `--test=<0..2>`, `--width=<0..4>`, `--sep=<0..2>`,
    `--snapshot=<prefix>` (`_potential.png`, `_centre.png`,
    `_charge.png`, prints the memo). Build with `--ws=gtk2`.
- **`Helmholtz`** (added 2026-12-11; `uhelmmodel.pas` the numerics,
  whose header has the derivation, `uhelmmain.pas` the form) — the
  magnetic field of a pair of coaxial coils, 100 turns and 50 mm mean
  diameter each, by FEM4 finite elements on a gmsh unstructured mesh,
  solved by PARDISO. Needs `gmsh` on the PATH. Controls: separation
  (5-100 mm, a button sets the Helmholtz 25 mm), current, the tolerance
  that defines "uniform" (5, 1, 0.1, 0.01 %), mesh fineness, winding
  cross-section (1, 2, 4 mm square).
  - **Equation**: axisymmetric, unknown `u = A/r` (A the azimuthal
    vector potential), so `div(r^3 grad u) = -mu0 J r^2` in the (r, z)
    half-plane, `B_z = 2u + r u_r`, `B_r = -r u_z`. u tends to B_z/2 on
    the axis and is smooth there, where the flux function r A goes as
    r^2 and linear elements do badly. Each element is a `TFace_T3V1`
    with `Conductivity` = the triangle's mean r^3 and
    `SetSourceOnFace(mu0 J x mean r^2)` in the windings. The axis needs
    no condition.
  - **Domain** r <= 250 mm, |z| <= 250 mm; the outer boundary carries a
    point dipole's u, `mu0 m/(4 pi rho^3)`.
  - **Mesh**: each winding a square surface of its own (physical
    surfaces 2, 3; air 1; outer curves 10). Size winding/4 at the
    windings and radius/40 between the coils, times the fineness (2, 1,
    0.5, 0.25), growing to 25 mm x fineness. **With the far size fixed
    at 42 mm the centre field stuck 1.2 % low at every fineness**; the
    far size has to scale too.
  - **Field**: B in each triangle at its corners, area-averaged at the
    nodes, linear between. Solved once for one ampere-turn; current and
    tolerance don't re-solve.
  - **Exact field** for comparison: filament loops in elliptic
    integrals (`LoopField`, AGM), 4 x 4 Gauss points a winding
    (`ExactField`); 60 x 60 filaments for the largest field
    (`ExactMax`).
  - **Uniform region**: `|B - B(centre)|/|B(centre)|` (vector
    difference) on a 161 x 321 grid over r <= 25, |z| <= 25 mm; the
    points under the tolerance connected to the centre. Length on the
    axis, diameter, section area and volume are given, and its edge is
    drawn in red on the section.
  - **Results** (25 mm apart, 1 A, 2 mm winding, fine mesh: 20,877
    nodes, 41,428 triangles; mesh 0.6 s, assembly 0.14 s, solve 0.07 s):
    - centre 3.5950 mT against 3.5963 exact (-0.037 %; coarse -0.65 %,
      normal -0.15 %, very fine -0.009 %); thin-coil formula 3.5967;
    - uniform to 1 %: 15.94 mm long, 18.75 mm across, 263 mm2, 3.49 cm3
      (exact the same to the grid step); to 0.1 %: 8.75 x 10.63 mm,
      0.635 cm3; to 0.01 % (very fine mesh): 4.69 x 5.94 mm;
    - largest field 19.74 mT exact, on a winding's inner face (37.3 for
      a 1 mm winding, 10.9 for 4 mm). **The finite elements give 18.1,
      8 % low** (14.3 coarse, 19.0 very fine): node averages where the
      field changes fast. The memo gives both.
    - 40 mm apart: centre 2.393 mT, axis maximum 2.904 at z = +-18 mm.
  - **200 mm coils** (2026-12-11, a first combo, `--coil=<0|1>`): 500
    turns, 200 mm mean diameter, windings 20, 30 or 40 mm square;
    choosing them sets the separation to 100 mm and the current to
    6.7 A. `CoilRadius`, `Turns`, `ViewZ`, `ViewR` are unit variables
    set by `SetCoil`. The memo gives each coil's wire section, current
    density, resistance and power (65 % copper fill, 20 C).
    - 6.7 A, 100 mm apart: centre 30.10 / 30.08 / 30.05 mT exact for
      the 20 / 30 / 40 mm winding (FEM 0.04-0.08 % low); 466 / 207 /
      117 W a coil at 12.9 / 5.7 / 3.2 A/mm2; largest field 76 / 56 /
      46 mT (FEM 1-3 % low).
    - Uniform to 0.01 %: 18.8 / 16.3 / 12.5 mm long and 26 / 29 / 35 mm
      across (exact), about 8 cm3 in each case. A thick square winding
      at separation = radius is no longer the best spacing: the region
      shortens along the axis and widens.
  - Lines of force are contours of r A at levels that a uniform field of
    the centre's strength would put at equal steps of r.
  - **Spectral elements** (2026-12-12, a "method" combo, `--method=<0..4>`:
    0 the gmsh triangles, 1-4 `TFace_QnV1` of order 4, 6, 8, 10;
    **default order 6**; `uhelmsem.pas`, class `THelmholtzSEM`, whose
    header has the method). `THelmBase` in `uhelmmodel.pas` now holds
    the results and the exact field; `THelmholtz` (triangles) and
    `THelmholtzSEM` descend from it.
    - **Element changes for it** (`TFace_QnV1`): `SetNodeConductivity`
      (a factor on `Conductivity` at each node, here r^3; stays set
      until `ClearNodeConductivity`), `SetSourceOnFace` with a value a
      node (mu0 J r^2), and `Deriv[q, i]`, the differentiation matrix.
    - **Mesh**: rectangles on lines r = const, z = const; each winding
      one element; elements double in size away from the windings, to
      Radius/4 at most inside the coils. No gmsh. 286 elements for the
      50 mm coils. A winding wider than Radius/8 (the 200 mm coils')
      gets one extra line 0.15 of its width either side of each edge:
      without it the 30 mm winding's error over the centre region
      stuck at 6e-5 to 8e-5 from order 8 up. More layers change
      nothing.
    - **Field**: the element's polynomial differentiated exactly
      (`FieldAt`); node values average the elements at the node.
    - **"Compare the methods"** button (`--compare`): all eight solves
      on the present coils, in the memo. Error = |B - B_exact| over
      the centre's exact field (12 x 12 Gauss points a winding), at the
      centre and the largest over r, |z| <= 0.6 a; time = mesh +
      assembly + solve. 50 mm coils, 25 mm apart, 2 mm winding:

      | Method | unknowns | ms | centre | largest |
      |---|---|---|---|---|
      | triangles, coarse | 1,407 | 100 | 6.5e-3 | 8.9e-3 |
      | normal | 5,339 | 243 | 1.5e-3 | 2.4e-3 |
      | fine | 20,792 | 757 | 3.7e-4 | 7.8e-4 |
      | very fine | 82,187 | 3,202 | 9.3e-5 | 1.4e-4 |
      | spectral 4 | 4,524 | 25 | 2.6e-4 | 3.0e-4 |
      | spectral 6 | 10,218 | 96 | 2.8e-6 | 6.6e-6 |
      | spectral 8 | 18,200 | 265 | 1.7e-8 | 1.4e-7 |
      | spectral 10 | 28,470 | 522 | 1.3e-8 | 1.6e-8 |

      Triangles: the error falls fourfold for four times the unknowns
      (second order), and most of the time is gmsh. Order 4 is a little more
      accurate than the fine triangles in 1/30 of the time; order 6 is
      20 to 30 times more accurate than the very fine mesh in 1/30 of
      the time.
    - **The floor is the outer boundary**: its dipole value limits the
      centre to about 1e-8. With the exact u there
      (`Create(..., ExactBoundary = True)`, not in the form) order 10
      gives 7e-11 at the centre and 3e-9 over the region.
    - **Largest field**: 19.77 mT against the grid search's 19.74
      (+0.15 % at every order from 4, so the search is the less exact);
      triangles 18.1.
    - **200 mm coils**, order 6 / 8 / 10, largest error: 20 mm winding
      3.8e-6 / 6.6e-8 / 1.0e-8; 30 mm 2.6e-5 / 2.3e-6 / 7.8e-8; 40 mm
      3.9e-5 / 4.2e-6 / 4.6e-7. Fine triangles 0.7e-3 to 1.4e-3.
    - **A 0.01 % tolerance needs order 8 or more** on the 200 mm coils:
      at order 6 the 30 mm winding's uniform region came out 27.5 mm
      across against 28.75.
    - The memo's centre field now has six decimals and uses the 12 x 12
      exact field. `ExactField` and the new `ExactU` take the number of
      Gauss points (`GaussRule`). FPC: a local `Name` in a form method
      is a duplicate identifier.
  - FPC traps: public fields `Bz`/`Br` beside locals `BZ`/`BR` ("illegal
    qualifier"), so `BzN`/`BrN`; a parameter `Caption` or `Checked` in a
    form method is a duplicate identifier.
  - `--coil=<0|1>`, `--sep=<mm>`, `--current=<A>`, `--tol=<0..3>`,
    `--method=<0..4>`, `--compare`, `--mesh=<0..3>`, `--winding=<0..2>`, `--noflux`, `--elements`, `--nodes`,
    `--snapshot=<prefix>` (`_field.png`, `_axis.png`, `_uniform.png`,
    prints the memo). Build with `--ws=gtk2`.
- **`MRIMagnet`** (added 2026-12-13; `umrimodel.pas` the numerics,
  whose header has the method, `umriview.pas` the OpenGL picture,
  `umrimain.pas` the form, `mricheck.lpr` console checks with the build
  line in its header) — the stray field of a 3 T whole-body MRI magnet
  (bore 0.6 m, length 1.5 m) by `TFace_QnV1` spectral elements, and the
  surface outside which the field is below 0.5 mT (or 0.9 mT).
  - **Magnet as modelled** (the question gave only bore, length and
    field): one winding of rectangular section, inner radius 0.30 m,
    thickness 25 / 50 / 100 mm, uniform current density scaled to 3 T
    at the centre. "Active shielding" adds a second winding of the same
    length at twice the radius with the opposite current that cancels
    the dipole moment. Real magnets have several coils and end shield
    coils; none of that is modelled.
  - **Multi-coil shielded magnet** (2026-12-13, third choice of the
    "Magnet" list, which replaced the shielding tick box;
    `--magnet=<0..2>`, `--shield` is 1; `TMRIMagnet.MultiCoil`). Eight
    main coils (inner radius 0.50 m) and two shield coils (0.95 m,
    reverse current), one current density, inside |z| <= 0.70 m: a
    1.5 m cryostat with a 0.9 m warm bore, the 0.6 m patient bore
    being what a gradient/body coil tube leaves. A plausible layout,
    not a maker's.
    - **Design**: `design_magnet.py` writes `mricoils.inc` (3 minutes;
      numpy, scipy). For given coil positions and widths a Newton
      solve finds the five thicknesses and the current density that
      give 3 T, no z^2, z^4, z^6 terms on the axis, no dipole and no
      octupole moment; an outer least-squares search over positions
      and widths from 150 random starts reduces z^8 .. z^12.
    - **One least-squares search over everything, and differential
      evolution, both failed**: 30-50 ppm left, or no convergence.
      Without the octupole condition the 0.5 mT surface was 5.21 m
      along the axis by 4.15 m across.
    - **Result**: 153 A/mm2 (just over the 150 asked for), 6.42
      MA-turns main and -1.85 shield, largest field 6.71 T in the end
      coils, 11.3 MJ; uniform to 19.8 ppm peak to peak over a 40 cm
      sphere (the axis terms alone suggested 15); 0.5 mT at 3.74 m
      along the axis and 3.21 m across, 0.9 mT at 3.43 / 2.96. Makers
      quote roughly 2.5-3 m across by 4.5-5 m along for 3 T (from
      memory, not checked).
    - Order 8: 89,648 unknowns, 1.1 s, 0.5 mT distances to 0.1 mm of
      the exact ones; order 6 5 mm; uniformity needs order 8 (order 6
      gives 20.0 ppm for 19.8).
    - `TMRIMagnet.Create` now takes any list of coils (`R1, R2, Z1, Z2,
      J`); `Solenoid` and `MultiCoil` are class functions over it. The
      mesh puts every coil face on a line and grades from each.
      `Uniformity(Diameter)` is the ppm figure. The solenoids' results
      are unchanged.
    - Picture: main coils copper and whole, shield coils blue and cut
      with the cryostat; the field map is drawn with a polygon offset
      so the magnet's own cut faces, in the same planes, show.
  - **Method**: `Helmholtz`'s equation and unknown (u = A/r), a
    tensor mesh of rectangles doubling away from the winding's faces
    (cap bore/4 inside), domain 30 m, the dipole's u on the boundary
    (0 when shielded). It uses `LoopField`/`GaussRule` from
    `../Helmholtz/uhelmmodel.pas` for the exact field.
  - **Accuracy** (50 mm winding, against filaments in elliptic
    integrals): order 8, no extra layers, 24,856 unknowns, 0.35 s:
    field to 1.4e-4 at worst (mid plane, 3 m), 2e-9 in the bore; the
    0.5 mT distances to 0.6 mm. Order 6: 12 mm. Order 10: 5.5e-6.
    Layers at the winding's corners change nothing. Default order 8.
  - **Results**, 0.5 mT from the centre, along the axis / across it:
    unshielded 8.08 / 6.34 m (25 mm winding 7.85 / 6.16; 100 mm 8.53 /
    6.70); shielded 3.23 / 2.38 m. 0.9 mT: 6.65 / 5.20 and 2.90 / 2.07.
    Unshielded: 3.90 MA-turns, 52 A/mm2, 1.67 MJ, moment 1.30 MA m2.
    Shielded: 5.05 and -1.37 MA-turns, 2.16 MJ.
  - **Picture** (`TMRIView`, a `TOpenGLControl`, display lists): the
    winding and a cut cryostat shell; translucent surfaces at the
    safety level, 3 mT and 30 mT (the curve from marching squares on
    log10 |B| over a 240 x 480 grid, turned about the axis); a quarter
    cut away with the field coloured on the two cut faces; lines of
    force; a floor (default 1 m below the axis) coloured by the field
    with the levels as lines and a 1 m grid; a 1.8 m figure just
    outside the surface. Drag turns, wheel zooms.
    - Translucent order: far faces outermost first, then near faces
      innermost first, depth writes off. The surface quads are wound
      from the field's gradient so culling can tell the two.
    - **Solids are lit one-sided**: with two-sided lighting a quad
      strip wound the other way has its normal reversed and goes dark.
    - The figure stands at the largest reach over its own height: the
      surface is widest at the axis's height, not on the floor.
  - Second tab: log10 of the field against distance, along and across
    the axis, with the exact field as markers.
  - `--magnet=<0..2>`, `--thick=<0..2>`, `--order=<0..3>`, `--level=<0|1>`,
    `--depth=<m>`, `--nofloor`, `--nocut`, `--snapshot=<prefix>`
    (`_3d`, `_above`, `_side`, `_magnet`, `_distance` `.png`,
    `_window.bmp`, prints the memo). `out/` holds the three magnets'
    pictures and figures (ignored by git). Build with `--ws=gtk2`.
- **`rf_coil`** (added 2026-12-15; project `RFCoil`; `urfcoilmodel.pas`
  the numerics, whose header has the method, `urfcoilview.pas` the OpenGL
  picture, `urfcoilmain.pas` the form, `rfcheck.lpr` console checks with
  the build line in its header) — a small air-cored VHF coil (default 4
  turns of 20 SWG, 0.914 mm, on a 4 mm inner diameter, gap one wire
  diameter, for 88-108 MHz) by `TFace_QnV1` spectral elements: inductance,
  resistance, self-capacitance, self-resonance and Q, with the coil and
  its lines of force in 3-D. Controls: wire gauge/diameter, inner
  diameter, turns (1-12), gap between turns, frequency, element order.
  - **Model**: N coaxial rings of round wire, axisymmetric. At 98 MHz the
    skin depth is 6.7 um (wire radius / 68), so the wire is a perfect
    conductor for the field (no flux inside) and the loss comes from the
    surface current and Rs = sqrt(pi f mu0 rho). Not modelled: the legs,
    the helix's pitch (its length is used for R), board, enamel,
    radiation.
  - **Magnetic**: u = A/r as `Helmholtz`, psi = r^2 u constant on each
    turn. One solve a turn (psi = 1 on it), one `TPardisoFactor`.
    `G[i,j]` = the energy integral, from the reactions at the turn's
    nodes weighted by 1/r^2 plus `4 integral r^-3` over the wire's section
    (left by the change of variable psi -> u; closed form for a polygon,
    `-2 sum dz/(r1 r2)`). `L = 2 pi mu0 sum(G^-1)`. Surface current
    `K = (1/(mu0 r)) dpsi/dn` from the element's own derivative;
    `R = Rs integral K^2 2 pi r ds / I^2`; internal inductance R/omega.
  - **Electric**: weight r on the same mesh, the capacitance matrix from
    the reactions. Self-capacitance = stored energy with each turn's
    share of the voltage equal to its share of the flux, coil floating
    (no net charge) or one end earthed. One turn has none here.
  - **Mesh**: tensor lines doubling away from the coil to 200 coil sizes;
    each wire in a box of 4 x Sides (8) elements holding an O-grid of two
    layers. So the mesh is unstructured: nodes are numbered by corner,
    edge (sorted keys) and interior, and the unit assembles the triplets
    itself from `Elem.K` (several right-hand sides; zeros skipped). The
    wire is a polygon of 32 sides of the circle's area: an inscribed one
    converges more slowly (32.46 against 32.40 nH at 32 sides).
  - **Default coil at 98 MHz**: L 32.53 nH (thin-wire rings 35.6, Wheeler
    39.9: at VHF the current is on the inside of the turns), R 78.1 mOhm
    (skin effect alone 55.9, proximity x 1.40; d.c. 1.63), Q 256,
    self-capacitance 0.110 pF floating / 0.206 one end earthed,
    self-resonance 2.66 / 1.94 GHz, tuning capacitance 100.4 / 81.0 /
    66.7 pF at 88 / 98 / 108 MHz. 48,326 unknowns, 0.65 s.
  - **Checks** (`rfcheck`): order 4-8 and 16-64 sides change L by 3e-4
    and R by 1e-3; a thin ring (a/R 0.02) against mu0 R (ln(8R/a) - 2) to
    6e-4 and its capacitance to 3e-3; two rings' mutual inductance
    against Maxwell to 3e-3; six thin turns 946.01 nH against 946.09;
    Wheeler's incremental-inductance rule (dL/dn from two solves) 30.09
    squares against the surface integral's 30.03; net current round each
    turn 1.0003; boundary at 100/200/400 sizes moves the earthed
    capacitance 0.2 %.
  - **The current density has a weak singularity at every polygon
    corner** (spikes in a node-by-node plot); the second tab plots the
    mean over each side.
  - **Picture**: the helix as a tube (legs for show), lines of constant
    flux function at equal steps in a chosen number of half planes
    (marching squares element by element on a 10 x 10 sub-grid, so no
    point location), each segment oriented along B (larger flux on its
    right) with an arrowhead where it crosses the mid plane; optionally
    the elements' edges.
  - "Sweep the gap" tabulates L, R, Q, self-capacitance and tuning
    capacitance for gaps of 0.1 to 4 wire diameters (`--sweep`).
  - FPC: a local `Q` beside the public field `Q` took the field's
    assignment ("got Double expected LongInt").
  - `--dia`, `--wire`, `--turns`, `--gap`, `--freq`, `--order`,
    `--mesh`, `--sweep`, `--snapshot=<prefix>` (`_3d`, `_side`, `_end`,
    `_current` `.png`, `_window.bmp`, prints the memo). Build with
    `--ws=gtk2`.
  - **On a board, from an SMA connector** (2026-12-15; project `RFBoard`:
    `urfboardmodel.pas`, whose header has the method, `urfboardview.pas`,
    `urfboardmain.pas`, console checks `rfboardcheck.lpr`). The coil lies
    over the middle of a 40 x 40 mm copper-clad board (FR4 1.6 mm, 4.4,
    35 um; top copper only unless "Copper underneath"), axis along the
    strip, lowest wire 2 mm above the copper. An SMA on the edge feeds a
    2 mm strip with a 1 mm gap in the copper either side, to the first
    leg; the second leg is soldered to the ground copper. All of those
    are controls; the layout is my reading of the request.
    - **Three 2-D spectral element problems joined by images and circuit
      theory**, not a 3-D field solution (`TFace_QnV1` is 2-D): the coil
      in free space (`TRFCoil`); the strip's cross-section (`SolveCPW`,
      rectangles graded to the copper's edges, half the section, box at
      5 board widths: C with and without the board give Z0 and the
      effective permittivity; copper loss by Wheeler's rule from two
      solves with every face moved 4 % of the thickness; dielectric loss
      from dC/d eps); and the ground copper as a perfect conductor, by
      images of the coil's own computed fields.
    - **Images**: a coil with its axis along the plane has an image of
      the same sense. Its flux through the turns (`FieldAt` over each
      turn's disc) lowers L; the loss is Rs integral (2 H_t)^2 over the
      board; the capacitance matrix becomes C (I - A)^-1, A[i,j] the mean
      over turn i's mirror ring of turn j's unit potential. The coil's
      current distribution is taken as unchanged. Legs: straight wires
      and their images, closed formulas.
    - `TRFCoil` gained `Locate`, `Interp`, `FieldAt` and `TurnPhi` for it.
    - **Results** (98 MHz): L 33.85 nH (free 32.53, image -0.39, legs
      +1.71), R 82.9 mOhm (coil 78.1, ground copper 0.33, legs 4.4),
      Q 252, self-capacitance 0.261 pF (0.206 free), self-resonance
      1.69 GHz. Strip: 75.7 ohm (not 50; a 0.268 mm gap would be),
      effective permittivity 2.38, 16.3 mm = 1.11 pF, 6.36 nH, 3 degrees.
      With copper underneath 56.2 ohm. At the connector: 0.125 + j 25.2
      ohm (40.9 nH, Q 202), |S11| 0.996, 64.5 pF tunes it at 98 MHz
      (80.2 / 52.9 at 88 / 108); first resonance of the whole 723 MHz.
    - **Checks**: the line in air with 2 um copper 120.29 ohm at orders
      4-8 against conformal mapping's 120.83 (the copper's thickness and
      the box); the image at 20 and 40 mm clearance follows 1/d^3 and is
      that of dipoles of 0.91 of the turns' area (the wire keeps flux
      out); the capacitance formula with the free matrix reproduces
      `Cearth`; order 8 changes nothing to four digits.
    - **Picture**: `TRFBoardView` descends from `TRFCoilView` (its
      `Build...` methods are virtual now, with a `BuildExtra` list for lit
      solids): board, copper with the strip's gaps, SMA, solder, and
      lines of force of coil plus image traced in 3-D from points inside
      the coil (`TRFBoard.FieldLines`). Second tab: log |Z| against
      frequency at the connector and for the coil alone.
    - **Third tab, a Smith chart** (`DrawSmith`, on a `TPaintBox`'s
      canvas; `SaveSmith` draws the same on a bitmap, `_smith.png`): S11
      at the connector from 50 to 150 MHz, as the board is and with the
      capacitor across the connector that tunes it at the chosen
      frequency. Untuned it runs just inside the rim, |S11| 0.9969 at
      151.5 degrees to 0.9957 at 103.4.
    - **Tuning and matching capacitors** (same day; `TRFBoard.NetGamma`,
      `MatchAt`): Ct across the connector and Cs in series from the
      source, both lossless, as spin edits; "Match at the frequency"
      (on by default) sets them, editing one unticks it; `--ct`, `--cs`.
      A capacitor across the connector alone tunes the coil but leaves
      5.09 kohm (|S11| 0.98). Matched at 98 MHz: 61.25 pF and 3.234 pF,
      return loss 45 dB (limited by the edits' decimals), below -10 dB
      over 316 kHz, loaded Q 103. The Smith chart shows the three
      cases; a fourth tab plots |S11| in dB from 50 to 150 MHz
      (`_s11.png`).
    - **Capacitor loss** (same day; `TRFBoard.CapQ`, a "Capacitors' Q"
      spin edit, default 500, 0 = lossless, `--capq`): each capacitor
      has a series resistance of its reactance / Q, the same Q at every
      frequency. `MatchAt` iterates to allow for it; `PowerShares`
      gives where the power goes. Matched at 98 MHz, Q 500 / 100 /
      lossless: 60.67 + 3.840 pF, 58.94 + 5.669, 61.25 + 3.234; power
      in the coil, legs and strip 71 / 33 / 100 % (27 / 61 % in the
      capacitor across); -10 dB width 445 / 960 / 316 kHz; loaded Q
      73 / 34 / 103.
    - **A statement placed before the control it used was created
      gave an access violation at start-up** that the build did not
      show; `gdb -batch -ex run -ex bt` named the line.
    - `--clear`, `--strip`, `--slot`, `--board`, `--thick`, `--eps`,
      `--back`, `--find50`, `--snapshot=<prefix>` (`_3d`, `_top`, `_side`,
      `_close`, `_impedance` `.png`, `_window.bmp`).
- **`Benney`** (added 2026-10-15) — the 1-D Benney equation for a
  liquid film on an inclined plane, ported from the user's Delphi/MtxVec
  project `~/Benney/prjkapstest` (`ukapsmain.pas` plus
  `RemiPropModel/kaps_Rentrop.PAS`), drawn as a waterfall on a
  `TVMPlotStack`, one ribbon per output time with the newest in front.
  There are three units:
  - **`ukapsrentrop.pas`**: the Numerical Recipes Kaps-Rentrop stiff
    integrator on `(N,1)` `TVMobj` columns. Each try builds
    `(1/(gam h)) I - J` fresh. The first `LinearSolve` factorises it and
    the other three stages reuse the cached LU (`dgetrs`). Changes from
    the original:
    - `OdeInt` returns `Stiff`'s failure. The original ignored it.
    - It returns `HNext`, so a run split into output intervals keeps
      its step size between them.
    - There is no per-step `ConcatHorz` result matrix.
    - Stopping goes through an `OnStep` callback rather than global
      `Abandon`/`progress` variables.
  - **`ubenneymodel.pas`**: the right-hand side and the central-difference
    Jacobian (2N right-hand sides per Jacobian). Spectral derivatives use
    `FFT_R2C` × a precomputed `(ik)^order` `TVMobjZ` × `FFT_C2R`, with the
    Nyquist factor 0. That is exact against the original's
    real-part-of-full-IFFT, whose odd-order Nyquist term is purely
    imaginary.
  - **`ubenneymain.pas`**: a `TThread` runs the integration and
    `Synchronize`s each profile into the stack as it's reached. There are
    spin edits for Re/We/eps/inclination/run time/slices (defaults are the
    original's constants), plus Stop, Replay (the original's "Plot") and a
    "Plot h − h0" check box (on by default, since the waves are a few per
    cent of h). `--snapshot=<prefix>` runs, saves `<prefix>.bmp`, prints
    the memo and exits.

  **Wavenumbers since 2026-10-15 are `2πn/L`**, L = 200 (true d/dx), at
  the user's request (`TBenneyParams.ScaleByLength`, default True). This
  is a different problem from the original's. The 0.2 bump now sharpens
  into a solitary wave travelling from x = −85 to about −48 by t = 30.
  **At the original's Re = 5 it blows up**: the step size collapses at
  t ≈ 3.5. scipy Radau at rtol 1e-6 blows up at the same time at N = 512
  and N = 1024, with h passing 100, so it is the Benney equation's own
  finite-time blow-up at strong instability, not a numerical fault. So
  the Re default is now 3, still above the 2.56 threshold. At Re 3 the
  run is 227 steps, final h 0.9801..1.1478, against scipy's max 1.147.
  A failed run now says so in the memo (`FLastFlag`): `ThreadDone` used
  to add the message and then `WriteInfo` cleared it straight away. The
  notes below describe the original's scaling, kept as
  `ScaleByLength := False`. **Original scaling:** the wavenumbers are
  integers, `0..N/2-1, -N/2..-1`, with no `2π/L`. That treats the domain as 2π long. It is
  kept deliberately: in scipy, the physically scaled version blows up (the
  step size collapses at t ≈ 4), while the integer version gives the
  travelling, slowly growing long wave. Verified against scipy Radau at
  rtol 1e-6: the final h is 0.9558..1.0777 with the crest at x = 90.2,
  against 0.9557..1.0774 at 90.2. A first comparison at BDF rtol 1e-3
  disagreed, but it was the scipy run at that loose tolerance that was
  wrong. The run takes 192 steps and about 16 s (heaptrc on), with no
  leaks.
  - **Solitary waves** (same date, `TBenneyModel.SolitaryWave`; "start:
    Solitary wave", or `--start=solitary`, plus `--re=<value>`). The
    unknowns are `[H; c; q]` on the run's grid. The equations are
    `F(H) − cH − q = 0` (the travelling wave integrated once), `H'(0) = 0`
    (pins the crest-side point at x = 0) and `q = 1/3 − c` (flat film far
    away). Newton uses a central-difference Jacobian and `LinearSolve`,
    with step halving.
    - **Why continuation**: the flat film solves those equations at every
      c, so plain Newton slides onto it. Every attempt that held the mean
      or the speed fixed found near-flat waves. Instead the height
      `A = H(0) − 1` is fixed and Re is an unknown. The search starts
      from A = 0.02 (a sech² guess), steps A by ×1.12 with secant
      prediction until Re brackets the run's Re, interpolates, and does a
      final solve at that Re.
    - **The family**: height → 0 and width → ∞ at Re_c = 2.56; 0.0056 at
      Re 3 (speed 1.0035, rippled, width 21); 0.105 at Re 5 (speed
      1.069). It was not found past Re ≈ 5.64 (height 0.154), and the
      memo says so outside that range. Matches a scipy prototype, where
      each wave run forward kept its shape to 1e-5 over 20 time units.
    - **The 0.2 starting bump** sits above every wave in the family,
      which fits Re 5 blowing up from it while a 0.05 bump does not.
    - **The Re 3 bump run** settles to a ~0.05 domain-filling wave train,
      not a solitary wave: the flat film is unstable and the periodic
      domain recirculates.
    - **Starting from the wave**, the integration tracks
      `Shift(H, c t)` (a spectral phase shift) to 2.4e-6 at Re 3 and
      4.7e-3 at Re 5 over t = 30. The memo reports `max |h − H(x − c t)|`.
    - **Start position**: the wave is solved with its crest at x = 0,
      then shifted (`Shift`) to start one width (at least 15) in from the
      left boundary, x = -85 at Re 4-5, so it can cross most of the
      domain (`--time=<t>` sets the run time for snapshots). Over
      t = 150, Re 3 tracks the exact wave to 0.0032 and Re 4 to 0.076
      (height 0.038, so visibly disturbed). **Re 5 blows up at t = 72**:
      the wave itself grows from 0.105 to 0.37 at x = -7, past the
      family's 0.154 maximum, and the step size collapses - the same
      finite-time blow-up as the 0.2 bump, so the Re 5 wave is unstable
      once the growing film disturbances reach it.
    - **Domain length** (same date): a "length" spin edit sets L, default
      400 (x on -200 .. 200; `--length=<L>`), with the original's grid
      spacing kept, N = 2.56 L (1024 points). The Gaussian bump sits 15
      in from the left boundary (-Ax + 15, was a fixed -85). The
      Jacobian is dense, so a step costs several times the L = 200 one:
      the Re 3 solitary wave to t = 300 takes 268 steps and 100 s
      (heaptrc on), crossing from x = -179 to 117 and tracking the exact
      wave to 0.0041 - the same wave as on L = 200, as it should be.
    - **Overlay**: it is drawn on every fifth slice
      (`TVMPlotStack.SetSliceOverlay`, a white 1 px line drawn with its
      slice). On every slice it hid the ribbons.
    - **FPC gotcha hit again**: a local `J` (the Jacobian) next to a loop
      counter `j` is a duplicate identifier; it is now `Jac`.
  - **`TVMPlotStack` changes made for this demo** (same date):
    - **`AxisStyle`**: `sasBox` (the new default) draws gridded,
      translucent floor, back wall and side wall planes, like `TVMPlot3D`'s
      `pasBox`, via `DrawAxisBox`. `sasCentred` is the old corner lines.
      The planes are drawn **before** the ribbons, because the component
      paints back to front with no depth test.
    - **Which side the planes go on**: the stack is orthographic and
      painted oldest first. So the floor and side wall go on the side of
      the **true** camera direction (`CameraDir`), which is the far side
      as the viewer perceives it. The back wall is always at the oldest
      end.
    - **Box-mode labels** run along the box's outer edges. The value
      title sits horizontally above the value scale, because a rotated
      title beside it was cut off at the window edge.
    - **`FadeWithAge`** defaults to False: every slice is drawn at full
      colour, so the earliest profiles stay readable. True restores the
      old dimming with `Age`.
    - Benney now sets `MaxSeries` to exactly the slice count. It used
      `1.25×` only to keep t = 0 from fading out.
    - **`Perspective`** (default True, same day): a real perspective
      camera replaced the plain `glOrtho` view, in which the far end of a
      deep stack looked *wider* than the near end. It's a narrow 20°
      `gluPerspective` (`PerspectiveFovY`) at distance
      `FZoom / tan(10°)`, so `FZoom` is still the half-height at the
      centre and the wheel zoom is unchanged. `WorldToScreen` has a
      matching perspective branch. `DefaultZoom` went from 6 to 7.5 so
      the larger near end fits.
    - **The geometry had to be made honest first.** The old orthographic
      camera (yaw 30, pitch −25) was truly *below and behind* the stack.
      The oldest-first draw order made the mirrored image read as seen
      from above and in front. So depth is now `AgeToZ`, with the newest
      slice at **+Z**, and the default camera is mirrored to yaw −30,
      pitch +25. That leaves the orthographic picture identical, and
      perspective then foreshortens the right end. Mouse drag signs were
      flipped to feel the same. The box planes now go on the side away
      from the camera.
    - **`NewestAtBack`** (default False then; True since 2026-10-19,
      see below) and **`ZAxisScale`** (default
      1), same day. True keeps the first graph at the front and puts each
      later one a step further back: `AddGraph` appends with `Age` =
      count held, so index order still runs front to back and `Paint`'s
      back-to-front loop is unchanged. When `MaxSeries` are held, the
      stack scrolls forward by one. `Animate`'s ageing is skipped.
      Changing the mode clears the stack. Depth-axis labels are
      `Age × ZAxisScale`, so Benney's read in time (`ZAxisTitle :=
      'time'`, scale `dt`). Benney sets `NewestAtBack := True`, so t = 0
      sits nearest the viewer.
    - **Default colours** are now azure → amber → red
      (`LowColor`/`MidColor`/`HighColor`). They were dark blue → mauve →
      red. `DrawSlice` cubes the colour fraction, so most values sit near
      `LowColor`, and dark blue on the black background was nearly
      invisible. No program overrides the defaults.
    - The PlotStack and SpectrumDemo programs pick up these defaults too.
      Both still build.
    - **Benney's look is the component default** (2026-10-19, at the
      user's request): `NewestAtBack` now defaults to True, and the
      constructor's demo data is `DefaultMaxSeries` (40) profiles of a
      sech² hump travelling left to right and growing, with a small
      ripple ahead of it, filling the whole depth as Benney's slices do
      (`MaxSeries` = slice count). SpectrumDemo, a live waterfall, sets
      `NewestAtBack := False` explicitly; PlotStack takes the new
      default. The IDE was rebuilt (`lazbuild --build-ide=`, Windows) so
      the Form Designer shows it.
- **`Benney2D`** (added 2026-10-15) — the 2-D Benney equation for a
  water film falling down an inclined plate, in physical units (mm, s),
  on a Fourier (down the slope, periodic) x Chebyshev (across the plate)
  tensor grid. Shown as an animated `TVMPlot3D` surface of h - hN in um,
  next to a `TVMPlotStack` waterfall of the centre line; Replay and a
  slider go back through the frames. `ubenney2dmodel.pas` holds the
  physics and numerics (its header has the equations and every
  decision), `ubenney2dmain.pas` the form, and `check2d.lpr` the console
  checks (plain `fpc -O2 -Fu../.. -Fi../.. check2d.lpr`). Things worth
  knowing:
  - **The Benney equation can't do a 1 mm water film.** The request was
    1 mm on a 30 cm plate. Checked with scipy BDF in 1-D, 20 % above
    onset: 1 mm (Re 57, 1 deg), 0.5 mm and 0.3 mm (Re 9.4) all blow up
    in finite time, while 0.2 mm on 11.2 deg (Re 5.1) and 0.14 mm are
    stable. Even 1 mm at 0.92 deg, 1 % above onset, blows up from a
    0.05 mm bump. The cause is the long-wave assumption: the
    inertia/surface-tension balance sets a ~2.5 mm length at 1 mm. So the
    default is 0.2 mm at 11.2 deg (1.2 x onset; 1.5 x already blows
    up), 300 x 300 mm, and the memo warns above Re 5.5 or 1.4 x onset.
    A 1 mm film needs a weighted-residual (Kapitza-Shkadov /
    Ruyer-Quil-Manneville) model - since built as `demos/FilmWRM`, below; the user chose the 0.2 mm Benney film for this demo.
    Re is the flow rate over nu, g s hN^3/(3 nu^2), with onset at
    (5/6) cot theta. A surface-velocity Re against that onset is off by
    3/2 (a slip made and corrected while planning this).
  - **Equation**: h_t + div q = 0, q_x = A H^3 + (I H^6 - G H^3) H_x +
    S H^3 (lap H)_x, q_y = -G H^3 H_y + S H^3 (lap H)_y in H = h/hN.
    Inertia acts downslope only. Side walls: no flux, h_y = h_yyy = 0.
  - **Grid**: x by `FFT_R2C`/`FFT_C2R` row by row; y by the Chebyshev
    matrix (Trefethen's `cheb`) in one `MatMult`. A field is a
    (Ny+1, Nx) `TVMobj` with row j the x-line at y_j.
  - **Time stepping is semi-implicit BDF2 (SBDF2), not Kaps-Rentrop**: a
    dense Jacobian for ~8000 unknowns is out of the question. The
    linearised operator is implicit, solved per x-Fourier mode with an
    (Ny+1)^2 complex system (`LinearSolveZ`, LU cached), with the wall
    conditions as replaced rows (0, Ny: D1; 1, Ny-1: D3). Checked in
    numpy first: no spurious unstable modes. The step size is adaptive
    (variable-step SBDF2, predictor error estimate). It only grows past
    1.5 x and only shrinks on rejection, because each change costs a
    refactorisation of every mode: hysteresis at 1..1.25 refactorised
    231 times in 20 s and that was most of the run time. Surface tension
    and gravity are implicit with factor beta = 1.5, raised as max H^3
    nears it: beta = 1 blew up a 0.2 bump (SBDF2 needs H^3 < 4/3 beta).
  - **Rough initial noise blows up**: gridpoint noise has an enormous
    Chebyshev D4. The noise is a sum of low cos modes that already meet
    the wall conditions.
  - **Threads**: each right-hand side runs three phases, x half on a
    worker (`TDerivWorker`), y half on the calling thread. Three things
    had to be fixed before threading paid:
    - sleeping-thread hand-offs cost ~115 us each, as much as the work,
      so both sides now spin up to 2 ms on a flag before sleeping on the
      event;
    - MKL's and OpenBLAS's own thread pools fought the worker, so both
      are set to one thread (`MKL_Set_Num_Threads(1)`, and
      `openblas_set_num_threads` looked up through `CBLASLib`;
      process-wide). Pinned to two cores the y half went from 3.0 s to
      0.26 s;
    - timing needs `clock_gettime`, since `GetTickCount64`'s
      milliseconds summed microsecond phases into nonsense.
    The halves are unequal (x ~4x y), so the gain is the y half: the
    right-hand sides take 1.19 s threaded against 1.42 s serial
    (pinned, 20 s of film). This is an i7-14650HX with performance
    (CPUs 0-15) and efficiency (16-23) cores, and unpinned timings vary
    up to 2x with where the threads land. Compare with
    `taskset -c 2,4`. Threaded and serial give identical films.
  - **Checks**: one mode's growth rate 3.709 /s against linear theory
    3.702; the 0.2 bump's max H 1.0928/1.0631 at t = 10/20 s against
    the numpy prototype's 1.093/1.062; no leaks (heaptrc). The default
    120 s run takes about 27 s (heaptrc on) and ends with waves of a few
    um with curved fronts across the plate.
  - **Display**: the Chebyshev rows go onto 101 uniform rows by
    barycentric interpolation (`UniformRows`), since `TVMPlot3D` assumes
    an even grid. The surface keeps the plate's proportions (at the
    user's request): x and y to scale (`EqualAspect`, a 600 x 300 plate
    draws 2 : 1), and heights at a fixed vertical exaggeration, "height
    x" (default 5000, `--exag`; `ZExaggeration` = exaggeration/1000,
    since heights are um and x, y mm). The box is +-1/10 of the plate's
    longer side at that scale (6 um for 300 mm at 5000 x), the same for
    every frame, and taller features poke out of it. Before that each
    frame was scaled to its own largest departure, which hid how the
    waves grew; and before that a scale fixed by the 40 um starting
    bump left the later 5 um waves flat. The x axis is 0 .. Lx - dx,
    the grid's real extent. `--length`/`--width` set the plate.
  - **Excitation at x = 0** (same date): an optional source in H_t,
    a c cos(2 pi t/T) g(x). g is a 5 mm Gaussian line source across the
    plate with unit integral, and c = 3A is the linear wave speed. In
    the kinematic limit a narrow source launches thickness (1/c) int s
    dx, so a is the launched amplitude (the form takes um) and the
    wavelength is c T. It is treated explicitly, like the nonlinear
    terms: the source's modes are computed once and scaled by the cosine
    in `NHat`, which now takes t. It is zero-mean in time. The controls
    are a third row (check box, period, amplitude, and a label with the
    wavelength against the fastest-growing one), plus a "Flat film"
    start. Checked (`check2d`, flat film, 1 um, T = 1 s, t = 3 s): the
    centre line between x = 20 and 200 mm is 0.0052 hN high against
    0.005 (the 4 % is the linear growth on the way), with crossings
    74.5 mm apart against c T = 76.2. **The domain is periodic**, so the
    train comes back through the source after Lx/c (3.9 s). At T = 1 s,
    300 mm holds 3.94 wavelengths, so each lap adds nearly in phase and
    the train builds up (to about 6 um by 20 s from a 1 um source).
    Options `--excite`, `--period`, `--amp`, `--start=<0..3>`.
  - **Absorbing zone** (same date, "absorbing zone" check box, length
    and peak rate, `--absorb`): -sigma(x) (H - 1) in H_t. sigma is a
    sin^2 bell, default 10/s over 75 mm, ending 15 mm short of x = Lx
    so it stays clear of the source at x = 0 = Lx. It relaxes the film
    to flat, so waves leave the domain and x = 0 acts as an inlet. The
    smooth bell avoids the reflection a step would cause. A linear wave
    keeps exp(-rate length/(2c)) = 0.73 % at the defaults. It is
    explicit (sigma varies with x, so it can't join the per-mode
    implicit operator; sigma dt ~0.1-0.5). Checked (`check2d`, the
    forced train at t = 15 s): without the zone the centre line upstream
    reaches 0.0235 hN as the train laps the domain; with it, 0.0054
    (the 0.005 launched plus growth), and 0.00002 gets through between
    the zone and the source. That is 0.4 %, against the 0.73 % estimate.
  - **Transverse modulation of the excitation** (2026-10-16,
    "transverse (%)" and "half-waves", `--mod`/`--modn`): the source is
    multiplied by 1 + m cos(n pi (y + W/2)/W). That has zero slope and
    third derivative at both walls, so it meets the wall conditions, and
    its plate average is unchanged. Default 10 %, n = 2. The absorbing
    zone's controls moved to a fourth row. Why it was added: the user
    noted the forced waves showed no transverse instability. From a
    flat film a y-uniform source keeps the film y-uniform to rounding
    error, so nothing transverse can grow. Checked (`check2d`, m = 0.2,
    n = 2, t = 3 s): the wave is 0.00630 hN at the wall and 0.00418 on
    the centre line, ratio 1.505 against (1 + m)/(1 - m) = 1.5.
  - **What the transverse part does here** (300 s runs, T = 0.7 s,
    1 um, no absorber; scratch programs, not in the repo):
    - With broadband noise (0.1 %) the departure from the y-mean grew
      from ~0.1 % to the size of the 2-D wave (~3 %) by ~340 s.
    - With only the modulation it stays at the forced ~10 % of the 2-D
      wave for n = 1 and 2, growing slightly late on (16 % at 300 s for
      n = 2). It decays for n = 4, 6 and 8.
    That is linear theory, growth (I - G) kx^2 - G ky^2 - S k^4: 0.034
    at n = 0, 0.031 at n = 1, 0.021 at n = 2, and negative from n = 4
    (-0.021, -0.091, -0.193).
    So at 1.2 x onset the forced 2-D train shows no secondary transverse
    instability. The noise case's 3-D field is oblique waves at other
    kx growing beside the train. The fast break-up of 2-D waves in
    experiments (Re 20-70, ~1 m plates) is beyond the Benney equation.
  - **Cosine series in y and `newVMode`'s `TSBDF2Tensor`**
    (2026-12-12; the notes above on the Chebyshev grid, the per-mode
    `LinearSolveZ` systems and their refactorisations are history).
    - y is on Ny+1 equally spaced points, the film a cosine series:
      every mode meets h_y = h_yyy = 0, so the walls need no rows. Three
      matrices do the y derivatives: `FD1`, `FD2` (cosine series) and
      `FD1s` (a sine series, for Qy).
    - L is a multiplication on Fourier x cosine modes by
      `-3A i kx + I kx^2 - beta G (kx^2+ky^2) - beta S (kx^2+ky^2)^2`
      (`Symbol`). The stepper gets it through `CreateTransforms` with
      the model's own transforms (row FFTs, then a matrix product in y)
      and steps H itself with the whole right-hand side (`FullF`, which
      holds the excitation and absorbing zone). `Advance` keeps the
      accept/reject rule; a raised beta is one `SetSymbol`.
    - **The last Fourier mode and the last cosine mode must be removed**
      (`DropLastModes`, in both transforms). Their first derivative is
      zero on the grid, so the right-hand side does not damp them, the
      explicit remainder cancels L's damping and they grow: the top
      cosine mode went from 1e-11 to 1e-5 hN in 60 s and seeded waves
      (a trough of 0.037 hN at 60 s against 0.003).
    - **Same film as before**: bump run, min/max H - 1 at 120 s, old /
      new: tol 1e-5 -0.0026, 0.0192 / -0.0024, 0.0191; 256 x 128
      -0.0024, 0.0193 / the same; tol 1e-4 (the default) -0.0102,
      0.0387 / -0.0100, 0.0377 - at 1e-4 neither is converged by
      120 s, the flat film being unstable. `check2d`'s figures agree
      to three digits (growth 3.7086 against theory 3.7024; modulation
      ratio 1.505).
    - **Timing** (`check2d`, 20 s of film, serial): 2.8 s against 4.7 s,
      2885 steps against 2887. Window, 120 s of film: stepping 12.5 s
      of which right-hand sides 8.5 s (before: 20 s in all).
    - The step still grows only when the error is under a fifth of
      Tol. Growing from 1.1x (free now) took 15 % fewer steps and gave
      a less accurate film at the same Tol.
    - **A snapshot run with the display asleep takes about 1 s a
      frame** (120 s for this demo, 43 s for KdV): the GL swap waits.
      Not the model.
  - `--snapshot=<prefix>` (saves the window as BMP, prints the memo),
    `--time`, `--film`, `--angle`, `--serial`.
  - **`newVMComplex.pas` gained `TVMobjZ.DataPtr: PComplex16`**, mirroring
    `TVMobj.DataPtr`, for this demo's per-row copies: `Element[]` would
    be millions of asserted calls per simulated second. The full suite
    still passes (327/327).
- **`FilmWRM`** (added 2026-10-16) — the 1 mm water film that
  `Benney2D` can't do, by the **weighted-residual model** of Ruyer-Quil
  & Manneville (2000), in its 3-D form (Scheid, Ruyer-Quil & Manneville
  2006). The form is `Benney2D`'s with the model swapped
  (`ufilmwrmmain.pas/.lfm`). The model is `ufilmwrmmodel.pas`, whose
  header has the equations and every decision. The console checks are
  `checkwrm.lpr`, built with plain `fpc -O2 -Fu../.. -Fi../..` and
  calling `InitializeCBLAS`. Things worth knowing:
  - **Model**: h, and the flow rates q (down the slope) and p (across),
    each with its own equation. That is the "simplified" first-order
    model: drag -5/2 nu q/h^2, inertia 9/7 q (Q.grad h)/h^2 - 8/7
    (Q.grad) q/h - 9/7 q div Q/h, and 5/6 of gravity, hydrostatic
    pressure and surface tension. The 3-D inertia terms are the 1-D
    9/7, 17/7 pair in rotation-covariant form. The second-order
    streamwise viscous terms are left out. The onset is exactly
    Re_c = (5/6) cot theta, checked in numpy.
  - **Defaults**: 1 mm on 2 deg, 300 x 300 mm: Re 114, 4.8 x onset,
    fastest wave 69 mm, growth 1.1 /s, speed 246 mm/s. On 1 deg
    (1.2 x onset) the waves grow too slowly to see on 300 mm. At
    0.2 mm on 11.2 deg it gives 53.7 mm and 0.036 /s, against Benney's
    53.4 mm and 0.037 /s.
  - **Grid**: x is Fourier. y uses cosine series for h and q and a sine
    series for p, on Ny+1 equally spaced points: the side walls are
    free-slip mirrors. That is exact for this model and builds in
    p = 0 and h_y = h_yyy = 0. Every derivative is a multiplier on the
    modes. The y transforms are one `MatMult` with the (Ny+1)^2 cosine
    or sine matrix, the complex modes read as a real array twice as
    wide (dgemm instead of zgemm).
  - **Stepping**: SBDF2 as in Benney2D, but the linearised operator is
    3 x 3 per (kx, n) mode. So the ~8000 inverses are redone whenever
    the step changes, with no step-change hysteresis. The error is
    relative to the largest departure from flat: an absolute one in hN
    let a 1e-6 test mode take 0.4 s steps and damped it. The default
    Tol is 1e-4, which puts an oblique mode's growth 0.6 % low
    (1e-3: 3 %, 1e-5: 0.2 %). The step stores F and N = F - L E, and
    N is recomputed only when beta changes.
  - **De-aliasing is required.** The model blew up in the numpy
    prototype at 256 points once the step was small enough not to damp
    the aliasing numerically (a first "converged" 256-point run at
    dt 2e-3 was that damping). At 512 and 1024 points, and at half the
    step, it converged. With the 2/3 rule applied to the right-hand
    side and to the state (`Filter`), 256 points match them: crests
    1.44 and troughs 0.39 hN at t = 4.5 s. After about 6 s the
    individual waves differ between resolutions, since the waves
    interact chaotically; their size doesn't.
  - **`cmem`** in `FilmWRM.lpr`: every step makes dozens of ~130 kB
    mode arrays. The RTL heap gives each one an mmap, and the page
    faults cost as much as the arithmetic: 1 s of film took 3.6 s
    against 2.6 s with cmem, with system time 1.35 s against 0.14 s.
    For that reason the `.lpi` has no heaptrc. Leaks were checked
    with a heaptrc build of `checkwrm`: none.
  - **Threads**: 11 syntheses and 3 analyses per right-hand side, split
    between the calling thread and a worker (`TFilmWorker`, a copy of
    Benney2D's spin-then-sleep `TDerivWorker`). Results are identical
    to serial.
  - **Checks** (`checkwrm`):
    - an oblique mode (kx = 4 waves, n = 2) grows at 1.054 against
      linear theory's 1.061;
    - a y-uniform 1-D bump gives 0.391 .. 1.438 hN at 4.5 s, against
      the numpy prototype's 0.394 .. 1.446;
    - p stays ~1e-13 for a y-uniform film, and mass is conserved;
    - the modulated source gives a wall/centre ratio of 1.43. Benney2D
      gave 1.5 = (1 + m)/(1 - m); here the transverse flow p spreads
      the modulation;
    - the source launches about half its nominal amplitude at
      T = 0.3 s, because a mass source also drives the model's second,
      strongly damped wave. The form's wavelength label uses the
      dispersion relation (`ForcedK`), not 3u T.
  - **A run** (default start: bump plus 0.1 % noise, threaded,
    unpinned). 20 s of film took 9.3 min: 93882 steps (2305
    rejected), with the step down to 1.8e-4 s at the end. By then the
    film was 0.16 .. 1.88 hN, q reached 3.3 qN and |p| 1.0 qN: a
    disordered 3-D field of humps, with one large 2-D front. The
    thin troughs make the explicit part of the drag stiff
    (2.5 nu/h^2 ~ 100 /s at 0.16 mm), which is what holds the step
    down. The default run time is therefore 10 s.
  - FPC gotchas hit: a method parameter `x` or local `P` beside
    properties `X`/`P` is a duplicate identifier; `pp` and `PP`, or
    `m` and `M`, are the same identifier; a field `FN` and a local
    `Fn` collide too. A `for v in [0.1, 0.3, 1.0]` loop over real
    constants compiled but crashed on its third pass, so use a typed
    constant array.
  - **OpenFOAM inclined-plane case** (2026-10-18, the "case" list,
    `--case=1`): the conditions of OpenFOAM's `inclinedPlaneFilm`
    tutorial: a 141 um film enters a 64 x 64 mm plate on 30 deg over a
    10 um precursor film, flows round an 8 mm cylinder, and has 1 m/s of
    air over it. It is the same weighted-residual model on finite volumes,
    in `ufilmplanemodel.pas` (`TFilmPlaneModel`; its header has the
    equations and the deliberate differences from OpenFOAM's
    `kinematicThinFilm`).
    - **Why not the spectral model**: it is periodic in x and linearised
      about a flat film, so it can't hold an inlet, an obstacle or a
      front where h falls 14-fold.
    - **Grid and stepping**: staggered (h at cell centres, q and p on
      faces) on the half plate y >= 0, mirrored about y = 0. Explicit
      SSP-RK3, with the step held at ~2e-5 s by the drag in the
      draining precursor.
    - **Threads** (`TPlanePool`): each step is twelve phases: three per
      right-hand side (the h ghost cells; Phi, gradients and div Q; the
      fluxes) plus the stage update. Each phase is split by rows. A phase
      reads only what earlier phases wrote, so any thread count gives
      byte-identical frames (checked at 1, 2, 4 and 8 threads, and
      against the ParaView run). Hand-offs spin, then sleep, like
      `TFilmWorker`.
      - The default is min(8, CPUs). On the i7-14650HX, 0.2 s of the
        default grid takes 15.5 s on one thread and 2.1-2.3 s on eight;
        16 gains little.
      - The full 2.5 s in the GUI takes 61 s, against 427 s serial.
      - FilmWRM's threads check box switches it (unticked: one thread);
        `filmplane --threads=<n>`.
      - **FPC 3.2.2's `TThread.ProcessorCount` is always 1 on Linux**, so
        the CPU count comes from glibc's `sysconf(_SC_NPROCESSORS_ONLN)`.
    - **`FilmWRM.lpi` builds at `-O3`** (added for this case). At
      Lazarus's default `-O1` the stepping takes 1.7 times as long. An
      `{$OPTIMIZATION LEVEL3}` in the unit does nothing; only the
      project's level counts.
    - **Display**: the surface is h itself in um, with the cylinder a
      post up to the box top. Plain arrays and loops, since everything
      is a stencil; only the frames are `TVMobj`.
    - **`demos/InclinedPlane/filmplane.lpr`** is now a thin driver for
      the same unit that writes the ParaView VTK frames used in
      `~/OpenFOAM-cases/inclinedPlane`. Its frames are byte-identical to
      those from before the move. Build:
      `fpc -O3 -Fu../.. -Fi../.. -Fu../FilmWRM filmplane.lpr`.
    - **GPU stepping, `filmplane --gpu`** (2026-10-19, **not yet run on
      a GPU**): `ufilmplanecl.pas`, `TFilmPlaneCL`, a subclass that keeps
      the state on the GPU through OpenCL (`OpenCLAPI.pas`, gated on
      `HAVE_OPENCL`). Each step is the twelve phases as twelve kernels,
      plus an h-range reduction whose few numbers are the only read-back
      per step; h, q and p come back when `AdvanceTo` returns. The
      kernels copy the CPU expressions operation for operation in double
      precision with `FP_CONTRACT OFF`, with the CPU's folded constants
      passed in as values, so the frames should be bit-identical to the
      CPU's - the check to run first. For this, `TFilmPlaneModel`'s
      fields became `protected` and `AdvanceTo`/`HRange` `virtual`.
      Without OpenCL or `cl_khr_fp64` it says why and steps on the CPU.
      The Windows laptop's only GPU, an Intel Iris Xe, has no FP64, so
      only that fallback has been checked (frames byte-identical to a
      plain CPU run); it is waiting for the P620. Expected 10-30x on a
      discrete GPU, not measured.
- **`KdV`** (added 2026-10-19) — two solitons of different heights,
  launched at the same time with the taller behind, passing through each
  other under the Korteweg-de Vries equation `u_t + 6 u u_x + u_xxx = 0`,
  shown as a `TVMPlotStack` waterfall like `Benney` (t = 0 in front).
  `ukdvmodel.pas` (its header has the derivation), `ukdvmain.pas/.lfm`;
  the integrator is `../Benney/ukapsrentrop.pas`, reached through
  `OtherUnitFiles`, not copied. Things worth knowing:
  - **One low-order Chebyshev polynomial over the whole domain**, at the
    user's request, with barycentric interpolation throughout. The
    boundary conditions u(-L) = u(L) = u_x(L) = 0 (u_x = 0 at the right
    end, where it makes the energy flux dissipative) are **built into the
    basis**, u = (1-x)^2 (1+x) q(x), with q the degree N-2 polynomial on
    the N-1 interior points. Replacing collocation rows instead, the usual
    trick, gave spurious eigenvalues with real parts of 1e7..1e10 in a
    numpy prototype, and the run blew up at once. With the basis every
    eigenvalue has a negative real part (checked to N = 256).
  - **Barycentric**: the interior points are the zeros of U_(N-1), with
    weights (-1)^j sin^2(pi j/N), so no products of differences are
    needed. They give q's differentiation matrix, u's derivatives by the
    product rule (matrices M1, M3), and the display, which is the same
    s q evaluated on 401 uniform points (`InterpMatrix`, one `MatMult`
    per slice).
  - **How low an order**: KdV is scale invariant, so only the domain's
    length in soliton widths matters. With heights 2 and 0.5 on
    -20 .. 20 through the collision to t = 5.5, the largest error against
    the exact solution is 0.004 at N = 128 (the default), 3e-4 at
    N = 160, and 0.74 at N = 96; N = 64 and below fail. N = 384 on
    -40 .. 40 gives 2e-5.
  - **Exact solution**: the initial condition is Hirota's two-soliton
    solution at t = 0, which also gives the exact answer at every slice
    (a white overlay on every fifth, and the memo's max error). Its xi
    are not both crest positions: the soliton on the right sits at
    xi - ln(A)/ki, so the right-hand one's entered position is moved back
    by that for the formula. The first run put the shorter soliton 2.2
    ahead of where it was asked for, and the memo's phase-shift check
    caught it. The memo now checks both crests against free motion plus
    the predicted shifts (+1.10 and -2.20 at the defaults; both exact) and
    the mass 2(k1 + k2) (5.9997 against 6).
  - **Time stepping**: Kaps-Rentrop with the analytic Jacobian,
    tolerance 1e-4, about 230 steps and under 1 s. **`OdeInt` gained
    `ScaleFloor`** (default 1e-30, the old `Tiny`, so Benney is
    unchanged), which is added to the error scale. KdV passes the taller
    soliton's height: on the flat u ~ 0 background a purely relative test
    asks for accuracy on nothing.
  - FPC gotchas hit again: a local `Fx` beside the field `FX` is a
    duplicate identifier, and `U_{N-1}` inside a `{ }` header comment
    opens a nested comment. `--snapshot=<prefix>` and `--n=<N>` work as
    in Benney (on Windows the snapshot's GL area is blank).
  - **Mapped grid by default** (2026-12-12): `TKdVParams.Alpha`, the
    Kosloff & Tal-Ezer mapping x = L asin(alpha xi)/asin(alpha), with
    an `alpha` box on the form (default 0.999, `--alpha`; 0 is the
    plain Chebyshev grid, whose results are unchanged). The model's
    matrices and `InterpMatrix` follow it. The tolerance went from
    1e-4 to 1e-5, since the space error no longer dominates. Default
    run: error 3.9e-5 against 0.0042 before, 362 steps against 236.
    Anything else that fills a `TKdVParams` must set `Alpha`
    (`KdV_hybrid` sets 0 and maps through its own `ukdvkte`).
- **`KdV_hybrid`** (added 2026-12-12) — split time stepping for `KdV`'s
  Chebyshev model, tried as an alternative to the implicit Kaps-Rentrop.
  `ukdvhybrid.pas` (`TKdVHybrid`; its header has the method) and the
  console comparison `kdvhybrideval.lpr` (build line in its header;
  `--n`, `--l`, `--t`, `--mu`). The window is `KdVHybrid.lpi`
  (`ukdvhybridmain.pas`, a copy of `KdV`'s form): a method list (the
  four split schemes, Kaps-Rentrop, Fourier continuation, or the
  mapped Chebyshev grid, `--method=<0..9>`, default 1) and
  the step `dt` (`--dt`, default 0.0025), both created in code;
  `--snapshot=<prefix>`. A step that is too large is reported as
  unstable. It uses `KdV`'s `TKdVModel`,
  which gained `M1`/`M3` properties for it. Results in `out/`.
  - **Method**: the stiff linear part `u_t = -M3 u` is advanced exactly
    by `E = exp(-dt/2 M3)`, worked out once (`ExpM`); the nonlinear part
    `-6 u u_x` by explicit RK4, on the Chebyshev grid (M1) or on a
    uniform grid of 2N+1 points (barycentric there, FFT derivative,
    trigonometric interpolation back; both transfers folded into E).
    Combined by Strang splitting (second order) or as Lawson's
    integrating-factor RK4 (fourth order, no splitting error).
  - **Step limit**: explicit RK4 on the whole equation needs dt < 3e-7
    at N = 128 (2e7 steps). With the linear part exact, RK4 is stable to
    about dt = 0.05; accuracy asks for 0.0025-0.005.
  - **The uniform grid is not what removes the limit.** The nonlinear
    term is not stiff on the Chebyshev grid: u is ~0 where the points
    crowd. The two grids give the same error to three digits. The
    uniform grid's gain is cost: FFTs in place of M1 products.
  - **Against Kaps-Rentrop** (error at t = 5.5, run ms, MKL 64 threads):
    N = 192: Lawson dt 0.0025 1.2e-5 in 400 ms, Kaps-Rentrop 3.5e-5 in
    319 ms. N = 512, L = 40: Strang on the uniform grid 5.5e-4 in 780 ms
    and 5.3e-5 in 1541 ms; Kaps-Rentrop 4.3e-4 in 1376 ms and 3.5e-5 in
    2455 ms. So about level at N <= 256 and 1.5-2 times faster at 512
    (a step is O(N^2) against O(N^3)).
  - **Accuracy floor**: E carries rounding error from the squarings
    (the matrix is very non-normal) and is applied thousands of times.
    Lawson stalls at 2e-6 (N = 256), 9e-5 (384), 1.3e-4 (512);
    Kaps-Rentrop reaches 3.6e-7 at 512. `ExpM` is Higham's (13,13) Pade
    with Al-Mohy and Higham's scaling: a (6,6) Pade stalled at 1e-3.
  - At N = 128 every method sits on the space error, 2.5e-3.
  - FPC: `As` is a reserved word.
  - **Banded finite-difference Jacobian, tried in numpy only**
    (2026-12-12, `prototype/fd.py`, `wm.py`, `tm.py`; they import
    `proto.py`): spectral right-hand side, implicit solve with a
    finite-difference matrix on the Chebyshev points. Not ported.
    - Only the four-point stencil biased towards +x (nodes i-2 .. i+1,
      node 0 at x = +L) is usable: eigenvalues of
      (I + c F3)^-1 (I + c M3) within 0.93 .. 3.5 at N = 128 and 256.
      Centred and oppositely biased stencils give 1e4 and far more.
    - As the Jacobian of a W-method (ROS2) it is unstable at every dt
      and scaling tried.
    - As a GMRES preconditioner for the exact implicit step it
      converges, but in 60-140 iterations a solve. One Kaps-Rentrop
      step (4 solves, to 1e-4) against the dense LU: 29 / 3 ms at
      N = 256, 35 / 10 at 512, 50 / 25 at 1024, 129 / 90 at 2048.
  - **Fourier continuation** (2026-12-12, Bruno & Lyon's FC(Gram);
    `ukdvfc.pas`, `TKdVFC`, whose header has the method; console
    `kdvfceval.lpr`; window methods 5 and 6, on N+1 equispaced points).
    - **Tables**: `fcgram.inc` (d = 5 matching points, C = 27
      continuation points), written by `prototype/fcgram.py` with
      mpmath at 80 digits (24 s). `prototype/fc.py` checks it on
      exp(x) sin 5x: first derivative fourth order (5.6e-8 at 513
      points), third derivative second order at the ends, stalling at
      0.2. Here u ~ 0 at the ends, so that does not show.
    - **Boundary conditions**: u = 0 at both ends and u_x(L) = 0 as
      `u[N-2] = u[N-3]/4`. With u = 0 alone, or the slope condition at
      the left end, the third-derivative matrix has eigenvalues with
      real parts up to +600 and every run blows up
      (`prototype/fceig.py`).
    - **Step**: the largest eigenvalue is (pi/h)^3 (3e3 at 193 points,
      against 1e8 for Chebyshev N = 192), so explicit RK4 works at
      dt = 0.9 x 2.8 (h/pi)^3 (method 5); method 6 is Lawson with
      `ExpM` of the continuation's third-derivative matrix.
    - **Results** (error at t = 5.5, run ms; `out/eval_fc.txt`):
      explicit, 129 points 4.6e-4 in 75; 161 1.8e-5 in 214; 193 6.5e-7
      in 284; 257 2.0e-7 in 1238 (dt ~ h^3). Lawson, 193 points:
      dt 0.0025 1.2e-5 in 298, dt 0.00125 9.3e-7 in 542; 257 points
      5.1e-7 in 894, with no floor from the exponential. Chebyshev
      Kaps-Rentrop at N = 192: 3.5e-5 in 319, 2.9e-6 in 623. So about
      twice as fast for the same error, with fewer points.
  - **Kosloff & Tal-Ezer mapping** (2026-12-12; `ukdvkte.pas`,
    `TKdVKTE`, whose header has the formulas; console `kdvkteeval.lpr`;
    window methods 7-9 and an `alpha` box, `--alpha`, default 0.999).
    x = L asin(alpha xi)/asin(alpha) on the Chebyshev xi; still one
    polynomial in xi with `KdV`'s boundary basis; x derivatives by the
    chain rule from the first three xi derivatives. alpha = 0 is the
    plain Chebyshev grid.
    - **Largest eigenvalue** of the third derivative at N = 128:
      9.9e6 unmapped, 8.9e4 at alpha 0.99, 5.4e3 at 0.999, 1.4e3 at
      0.9999. Every eigenvalue keeps its stable sign.
    - **The larger gain is in space.** The points move from the ends
      to the middle. Error at t = 5.5, any stepper taken to its floor:
      N = 96: 0.74 unmapped, 2.8e-3 / 1.2e-3 / 5.9e-4 at alpha 0.99 /
      0.999 / 0.9999. N = 128: 2.5e-3, then 3.5e-5 / 1.2e-5 / 1.0e-5.
      N = 160: 3.1e-5 (the exponential's floor), then 1.2e-6 / 3.1e-7 /
      2.6e-7. No loss of accuracy seen up to 0.9999 (u ~ 0 at the ends).
    - **Steppers** (`out/eval_kte.txt`, run ms): Kaps-Rentrop on the
      mapped grid is the quickest: N = 128, alpha 0.999, 3.5e-5 in 115
      and 1.5e-5 in 215, against the unmapped N = 192's 3.5e-5 in 246.
      Explicit RK4 at alpha 0.9999: N = 128 1.0e-5 in 218 (3167
      steps), N = 160 2.6e-7 in 707. Lawson no longer stalls on the
      mapped grid: N = 160, dt 0.00125, 7.2e-7 in 531.
    - Kaps-Rentrop at tolerance 1e-7 fails (too many steps in
      `OdeInt`) on every grid, mapped or not.
- **`Benney_hybrid`** (added 2026-12-12) — `Benney`'s 1-D equation on
  a **non-periodic** domain (h = 1, h_x = 0 at both ends), with the
  two methods that did best for KdV: the Kosloff & Tal-Ezer mapped
  Chebyshev grid and Fourier continuation. `ubenneygrid.pas`
  (`TBenneyGrid`, `TBenneyWave`; its header has the formulas), console
  `benneyeval.lpr` (build line in its header; results in
  `out/eval.txt`), window `BenneyHybrid.lpi` (`ubenneyhybridmain.pas`,
  every control made in code). numpy prototypes in `prototype/`.
  - **Grids**: unknown v = h - 1. Chebyshev: v = (1 - xi^2)^2 q(xi) on
    the N - 1 interior points, mapped or not (the chain rule to the
    fourth derivative). Fourier continuation: N + 1 even points,
    `KdV_hybrid`'s `fcgram.inc`, end values `v[1] = v[2]/4`,
    `v[N-1] = v[N-2]/4`. Each grid is four matrices `M[1..4]`, so the
    right-hand side, analytic Jacobian and steppers (Kaps-Rentrop,
    explicit RK4, Lawson RK4 through `ukdvhybrid.ExpM`) are shared.
  - **Test**: `Benney`'s solitary wave at Re 4 (height 0.038, speed
    1.0243), from x = -60 on -100 .. 100 to t = 30, against the wave
    moved on by c t (`TBenneyWave`: found on the periodic grid,
    evaluated by its Fourier series).
  - **Largest eigenvalue** of the linearised operator: Chebyshev
    N = 128 2.4e4, 192 6.1e5, 256 6.1e6; mapped N = 256 1.1e4
    (alpha 0.99), 148 (0.999); continuation 4.1 / 8.5 / 21.9 at 257 /
    385 / 513 points. On an even grid the equation is hardly stiff.
  - **Space error** (any stepper at its floor): Chebyshev N = 128
    3.2e-2, 192 1.0e-2; mapped 0.999 N = 256 9.0e-4, 384 1.0e-5;
    continuation 257 8.1e-4, 385 7.4e-6, 513 4.5e-7.
  - **Time** (ms, to the space error; MKL 64 threads): continuation
    513 points: explicit RK4 1182 steps 579, Lawson dt 0.2 153,
    Kaps-Rentrop tol 1e-6 4331. Mapped N = 384: Lawson dt 0.2 291,
    Kaps-Rentrop 2376, explicit 50,000. So Lawson on either grid is
    10-30 times quicker than the implicit step, and continuation with
    plain explicit RK4 already beats it.
  - **alpha too near 1 is unstable**: 0.9999 at N = 256 gives the
    operator an eigenvalue of +1.8 (the mapping's singularity is too
    close to resolve); stable again at N = 384. 0.999 is the default.
  - Kaps-Rentrop cannot go past tolerance 1e-8 usefully, and needs the
    run cut into parts (`OdeInt` allows 1000 steps a call).
  - **Window**: Re, start (solitary wave with the exact overlay and
    error, or `Benney`'s Gaussian bump), half length, N, alpha, grid,
    stepper, dt. Defaults: mapped grid, N = 384, Lawson, dt 0.1, t = 60:
    error 1.3e-5 in 1.5 s; Kaps-Rentrop the same in 7 s; continuation
    513 points explicit 3.3e-5 in 1.3 s; plain Chebyshev N = 192 0.018.
    `--grid=<0..2>`, `--stepper=<0..3>`, `--n`, `--alpha`, `--dt`,
    `--start=<0|1>`, `--re`, `--amp`, `--ax`, `--time`,
    `--snapshot=<prefix>`. Build with `--ws=gtk2`.
  - **ETDRK4** (2026-12-12, Cox & Matthews; `PrepareETD`/`StepETD`,
    window stepper 3, console `benneyetd.lpr`, `out/etd*.txt`). The
    phi functions come from one exponential of the block matrix
    `[A I 0 0; 0 0 I 0; 0 0 0 I; 0 0 0 0]` (`PhiFunctions`), whose
    first block row is e^A, phi_1, phi_2, phi_3; no contour integral.
    - **Solitary wave** (time error against dt = 0.0125 on the same
      grid, Lawson / ETDRK4): continuation 513 points, dt 0.4 4.1e-7 /
      1.4e-5, dt 0.1 2.2e-9 / 5.0e-8; mapped N = 384, dt 0.4 3.0e-6 /
      1.4e-5. Both fourth order; Lawson 5-30 times smaller on the
      resolved grids. The wave is nearly a translation, which the
      linear part (it holds -v_x) carries exactly, so in Lawson's
      variable the nonlinear term hardly changes over a step.
    - **0.2 bump at Re 3** (`--re=3 --amp=0.2`): about level, within a
      factor of 4 either way (513 points, dt 0.2: 1.7e-4 / 6.5e-5;
      dt 0.1: 4.4e-6 / 5.9e-6).
    - **Cost**: a step is 10 matrix products against Lawson's 5 + 4,
      about 10 % slower; set-up 1-2 s against 0.1 s (the exponential
      of a 4n matrix).
    - No rounding floor seen in either down to 1e-9.
  - FPC: a local `m` beside the public field `M` is a duplicate
    identifier; a form field cannot be a `for` counter.
- **`Burgers`** (added 2026-10-19) — shock formation in the inviscid
  Burgers equation `u_t + (u^2/2)_x = 0` on a periodic domain, by finite
  volumes, as a `TVMPlotStack` waterfall like `KdV` (t = 0 in front).
  `uburgersmodel.pas` (its header has the scheme), `uburgersmain.pas/.lfm`.
  The user asked for the finite-volume scheme only. A Chebyshev method
  like `KdV`'s works only up to the breaking time t* = -1/min u0', and
  viscous Burgers with a Cole-Hopf check needs N far beyond low order for
  a thin shock. Things worth knowing:
  - **Scheme**: MUSCL reconstruction with no limiter (first-order
    Godunov), minmod or MC (the default), and the exact Godunov flux
    `max(f(max(uL,0)), f(min(uR,0)))`, valid for convex `f = u^2/2`,
    whose transonic rarefaction gives 0, so no entropy fix is needed.
    SSP-RK3 at CFL 0.5, two periodic ghost cells each side. Plain arrays
    and loops; only the slices become `TVMobj`. It is explicit and fast
    (a few hundred steps, ~15 ms), so there's no thread: Run computes
    every slice, then a timer adds them to the stack one by one.
  - **Exact solution: the Hopf-Lax formula**, `u = (x - y*)/t` with
    `y*` minimising `U0(y) + (x - y)^2/(2t)`. It is the entropy solution
    at every t, shocks included (the equal-area rule), with no shock
    tracking. U0 is the mean times x plus a tabulated periodic
    remainder. The minimum is sampled over `[x - umax t, x - umin t]`,
    then polished by Newton on the characteristic `y + t u0(y) = x`,
    kept within one sample.
  - **Initial conditions**: `-a sin x` (a stationary shock at 0, t* = 1),
    `a(1/2 - sin x)` (a moving shock), a Gaussian hump (one right-going
    shock, decaying) and an N-wave `2ax exp(-x^2)` (two shocks moving
    apart). The run time defaults per case, scaled by 1/a.
  - **Checks**, all at the defaults (400 cells, MC):
    - every shock is in the exact solution's cell;
    - mass is conserved to all printed digits;
    - the energy lost at the shock matches the exact solution's
      (sine: 0.62269 against 0.62267);
    - the sine's L1 error is 9e-5 at t = 3.
    For the Gaussian, the L1 error at 200/400/800 cells is
    0.087/0.042/0.026 first-order, 0.021/0.014/0.0045 minmod and
    0.017/0.012/0.0035 MC. That is roughly first order, the most any
    scheme gets once there is a shock.
  - FPC gotchas hit again: a local `fp` beside the field `FP`, and
    `F_{i+1/2}` in a `{ }` comment. `--snapshot=<prefix>`, `--ic=<0..3>`,
    `--cells=<N>`, `--limiter=<0..2>`.
- **`newsSpeak`** — fetches the day's Channel 4 News headlines and reads
  the top five aloud, with a live spectrum of the speech on a
  `TVMPlotSpectrum` (the SDR analyser's front-on display) as each one
  plays. The feed is the RSS at `https://www.channel4.com/news/feed`
  (the one Channel 4's own pages advertise in a `<link
  rel="alternate">`; `/news/rss` is a 404), fetched with `TFPHTTPClient`
  over `opensslsockets` exactly as `CanterburyRain` does - including that
  demo's OpenSSL 3 DLL-name fix, repeated in this unit's
  `initialization`, so the two DLLs must sit beside the exe (ignored by
  `demos/*/*.dll`). Parsed with the RTL's `DOM`/`XMLRead`, not scraped:
  each `<item>`'s title, description (CDATA with the odd tag, stripped)
  and `pubDate`; "top five" is the feed's newest five, it carries no
  ranking. Reading is timer-driven on the main thread, no worker: each
  headline is `Synthesize`d through `TVMSpeech` - Zira, the female
  voice, picked by name since voice order isn't guaranteed, in the
  `ssCalm` style - (silently, into a
  `TVMobj`; the sequence being an introduction - "News headlines from
  Channel 4 News on" plus the date and time as words, `SpokenDateTime`
  giving ordinal day, spoken year and a twelve-hour clock because digits
  read as a jumble - then each headline verbatim followed by the feed's
  summary of the story, no spoken numbering, and the sign-off "These
  are the top five headlines today on Channel 4 News"; full stops
  appended where missing), then
  `Speak`'d in SAPI's asynchronous mode, and a 30 ms
  timer FFTs a 1024-sample Hamming-windowed slice of the synthesised
  waveform at the current playback position - wall-clock time since
  `Speak`, which tracks SAPI's output closely enough since the waveform
  IS what SAPI plays - and pushes it with `AddGraph`, the component's
  0.4 s fade giving persistence. Each frame is relative dB (0 at its own
  peak, floored at -60, with the DC bin pinned to 0) and resampled onto a
  fixed 400-bin 0-4 kHz grid, so the display's auto-fit Y range stays
  still while the spectrum moves. When elapsed time passes the
  waveform's duration plus 0.3 s the next headline starts; Stop purges
  SAPI. Verified live: five headlines fetched and read, the formants
  moving syllable by syllable. A first version stacked one PSD per
  headline on a `TVMPlotStack`, replaced at the user's request.
  The spectrum is shown bare: `ShowAxes` and `ShowCursor` off and no title.
  **On Linux** (2026-10-11) it runs on `TVMSpeech`'s eSpeak back end.
  With no Zira, it picks the first `... - female` voice, eSpeak's
  English (Great Britain) `+f3`. Its `initialization` now applies the
  Unix half of the OpenSSL 3 fix as well (`'.3'` first in
  `DLLVersions`, as in `uWeatherData`), without which Fetch fails under
  FPC 3.2.2 on Ubuntu 24.04. The status line also checks for an empty
  voice list instead of indexing it: on Linux, before this back end
  existed, indexing it raised "List index (0) out of bounds" at
  start-up.
  **`TVMPlotSpectrum` gained `ShowCursor`** (default True, so SDR_Radio
  is unchanged) for this: off, it drops the tuning cursor, its band, the
  small value label hanging from the top edge and the big "MHz" corner
  readout - four separate draw sites in `Paint`, and the label one was
  missed first time round - none of which mean anything for a speech
  spectrum. FPC gotchas: a class field can't be a `for`-loop
  counter, a `DOMString` node-name comparison needs a `UnicodeString(...)`
  cast, and a local named `Text` inside a form method collides with the
  inherited property.
- **`healthKent`** (added 2026-11-12) — Kent and Medway (the NHS Kent
  and Medway ICB area: 12 Kent districts plus Medway, 1,107 LSOAs) on an
  OpenGL map, `uKentMap.TKentMapView`, modelled on CanterburyRain's county
  map. Fill by population density (ONS mid-2024 LSOA estimates over ONS
  Standard Area Measurement land area, log purples) or by an English
  Indices of Deprivation 2025 national decile (IMD or any of its seven
  domains, RdBu, decile 1 red). Check boxes for district and LSOA
  outlines, built-up areas over 50,000, motorways, trunk roads, primary A
  roads, railways (OSM), the population barycentre and the geographic
  centre. Wheel zooms, drag pans, a click selects an LSOA. A memo gives the
  selected LSOA, totals, the centres as grid references and lat/lon, and a
  table by district; a Sources tab is a glossary of every dataset and term
  (`uKentData`'s `Sources`/`Glossary` tables). Things worth knowing:
  - **All data compiled in** (`kentdata.inc`, 2.7 MB) by
    `make_kent_data.py`, whose header has every download URL and query;
    the raw files were in `~/data/healthKent-src/`. Boundaries are
    Douglas-Peucker simplified (12 m; routes 20 m).
  - **LSOA boundaries are BFE (to low water)**: ONS's BFC/BGC LSOA layers
    need a token, and the open BSC one is 200 m generalised. So the land
    mask is stencil bit `$80` from the coastline-clipped district (LAD
    2024 BFC) rings, each LSOA uses bit `$01` and fills where the stencil
    is `$81`; roads and LSOA outlines are drawn only where `$80` is set.
    That keeps the Thames/Medway/Swale mudflats sea-coloured and stops
    routes at the area's edge without any clipping in Python.
  - **Towns are ONS built-up areas (2022)**, populations summed from the
    mid-2024 LSOA estimates via the LSOA21 -> BUA22 best-fit lookup,
    positions the population-weighted mean of LSOA label points; GeoNames
    is not used (the user asked for the latest government figures).
  - **Barycentre** = population-weighted mean of LSOA label points, by
    `MatMult` of a (1, N) population row with the (N, 2) [E N] matrix:
    TQ 87980 58078 (51.2908N 0.6946E), in Maidstone 011D between
    Maidstone and Sittingbourne, 7.1 km NNW of the geographic centre
    (TQ 90195 51369). ONS's LSOA population-weighted centroids aren't on
    its open service. `BNGToWGS84` is the inverse of `bng.py`'s transform
    and round-trips it to 1e-6 deg.
  - FPC gotcha hit again: locals `X` and `x` collide (case-insensitive).
  - **Expected heart attack and stroke admissions** (2026-11-12, third
    fill; the combo box switches between per km2 a year, log YlOrRd, and
    the risk-factor ratio against England at the same age and sex,
    diverging). `make_cvd_data.py` writes `cvddata.inc` from downloads in
    `~/data/healthKent-src/cvd/` (its header has every URL); uKentData does
    the arithmetic so the relative risks (`CvdRR...`) stay editable.
    events = sum over 36 age-sex bands of pop x I x M:
    - I: England's 2024-25 HES emergency admissions for MI (I21-I22) and
      stroke (I61-I64), the same codes as OHID's Local Health indicators.
      HES gives age only for episodes and sex only overall, so the age
      profile is the episodes' and the sex split is the same at every age.
    - M: product of (1 + p(RR-1))/(1 + pbar(RR-1)) over smoking, obesity
      and QOF diabetes, hypertension, CKD 3-5 and AF, times ethnicity (Census 2021
      South Asian/Black shares) and residual deprivation, each over
      England's average. The RRs are assumed round values (smoking 2,
      obesity 1.2, diabetes 2, hypertension 1.6, CKD 1.4, AF 1.5, South Asian 1.4,
      Black 0.75, deprivation 1.3 between deciles 1 and 10).
    - QOF prevalence: Poisson fit across all England's practices of
      register ~ exp(beta z) sum_b n_b r_b (z = patients' mean IMD score),
      then each practice's O/E is shared out to LSOAs by its patients there
      (April 2025 lists). **One age curve for both sexes**: separate male
      and female curves came out with women's diabetes above men's, since
      practices' sex ratios barely vary. **The age bands are collinear
      across practices** (hypertension 135/1000 at age 0-4 before), so log r
      has a second-difference penalty (`SMOOTH` 0.01) and HYP/AF start at 18.
    - Smoking: Fingertips APS 2023-25 by LSOA IMD 2025 decile (18.6 % most
      deprived to 4.7 % least), England's 2025 age and sex gradients, then
      each district's APS shrunk towards the model (log prior SD 0.15:
      district CIs are about +-4 points).
    - **Obesity** (added the same day, `CvdRRObesity` 1.2): Fingertips 93881,
      Active Lives 2024/25 (BMI 30+ from adjusted self-report), the same
      recipe as smoking (`calibrate` in the script does both): England by
      LSOA deprivation decile - IMD 2019's deciles, the only ones published,
      applied to IMD 2025's - age and sex, then each district's survey value
      shrunk in. RR 1.2 is the effect **beyond** the diabetes and hypertension
      obesity causes, which the model already counts: ERFC (Lancet 2011)
      gives 1.44 for obese adjusted for age, sex and smoking, 1.13 also for
      BP, diabetes and cholesterol. Kent 28.4 % against England 26.6 %.
      Admissions 5,868 -> 5,887; MSOA r unchanged at 0.70.
    - Computed lazily (`NeedCvd`): MatMult needs CBLAS, which the `.lpr`
      initialises after the units do - in `initialization` it crashed.
      Pop (N x 36) `*` `Exp`(summed log multipliers), `MatMult` with the
      rate column; each component's effect drops its log term.
    - **Results** (with obesity): 5,887 admissions a year against 5,977
      from age and sex alone (ratio 0.985); 0.08-49 per km2, ratios 0.73-1.70 (east Sheppey,
      Thanet, Romney Marsh high; west Kent low). Against OHID's observed
      MSOA ratios (2016/17-20/21, 219 MSOAs) r = 0.70, IMD alone 0.68, but
      observed Kent is 0.88: the model ranks better than it levels.
    - **Heart attack and stroke barycentre** (same day, check box, purple
      marker): `CvdBarycentre`, the barycentre weighted by expected
      admissions; `PopulationBarycentre` now shares `WeightedBarycentre`
      with it. TQ 90831 57402, 2.9 km ESE of the population one: 2.4 km of
      that is age and sex alone (the memo separates them), the risk factors
      add 0.8 km ENE (before obesity: TQ 90732 57380, 0.7 km). With both shown, each label goes on the side away from
      the other marker (23 px apart at full view). The side panel overflowed
      with the extra check box: the memo went from 240 to 200 px, colour
      bars to 150 px, the key's lines to 16 px.
  - **North, East and West Kent** (2026-11-12, an "Areas" check group;
    all three = Kent and Medway; `--areas=north,east` etc.). Whole
    districts, following the acute trusts' catchments (uKentData's
    `AreaDistricts`): North = Dartford, Gravesham, Medway, Swale; East =
    Ashford, Canterbury, Dover, Folkestone and Hythe, Thanet; West =
    Maidstone, Sevenoaks, Tonbridge and Malling, Tunbridge Wells. Not the
    NHS's four HCPs, which split Sevenoaks (Swanley) and pair Swale with
    Medway; LSOA-level HCP membership isn't compiled in. Unchosen LSOAs
    are grey, the chosen districts outlined heavier, and the view fits
    them (`TKentMapView.SetAreas`). Every memo total, district table,
    decile share and admissions figure is for the choice (the MSOA check
    stays whole-area). A "by area" table puts each area, the combination
    and Kent and Medway side by side, with each one's two barycentres and
    geographic centre (`GeographicCentre` now takes a district mask). With
    more than one area chosen the map shows each area's own centres as
    smaller markers labelled with its name (`SetAreaCentre`) beside the
    combination's. North 686,716 (admissions ratio 1.03), East 677,906
    (0.99, 23 % aged 65+), West 567,062 (0.92, IMD score 15.3 against
    23.6-24.1). FPC trap hit: setting `rgColour.ItemIndex` in `FormCreate`
    fires its OnClick and so `ShowInfo`, which then ran before the area
    masks existed (an access violation with any `--colour` but 0), so
    `ApplyAreas` runs first; and a local `Inc` array hides `System.Inc`.
  - **Road corridors** (2026-11-12, in the admissions memo): expected
    admissions, share, population share and ratio north of the A2/M2,
    between it and the M20, and south of the M20, split by area
    (`uKentData.LsoaCorridor`, by LSOA label point). A2/M2 is the trunk
    route (A2 trunk + M2, not the old A2 through the Medway towns). Each
    road is the median northing of its OSM points in 500 m easting bins,
    interpolated and held level past its ends, so Thanet, Deal and Sandwich
    count as north of the A2 and Dover as north of the M20; the memo gives
    those end effects. Kent and Medway: 51.1 % / 13.8 % / 35.2 %.
  - **Drive times and isochrones** (2026-11-12, at the user's request
    after asking whether vascular/stroke/PCI should sit in Ashford or
    Canterbury). `make_drive_data.py` writes `drivedata.inc` (~160 kB)
    from an Overpass download of every drivable OSM road in the box,
    motorway to residential (`~/data/healthKent-src/roads/drive_roads.json`,
    90 MB, query in the script's header): a directed graph (one-way,
    roundabouts, motorways), free-flow car speeds by class capped by mph
    tags, points joining at 20 km/h at the nearest non-trunk node of the
    largest strongly connected component (without that, 3 LSOAs snapped
    onto an island and were unreachable), scipy Dijkstra on the reversed
    graph per hospital. Seven acute hospitals (approximate positions), plus
    "nearer of William Harvey and K&C" and "nearest of all" - nine
    "domains". Isochrones (15/30/45/60) are contourpy contours of the same
    times on a 500 m grid, 3x3-smoothed over road-near cells only and
    masked off Kent's land (district rings, even-odd) and >1.5 km from a
    road. Before that masking, contours ran offshore and along the coast.
    Some coast-following lines are real: Ramsgate and the Romney Marsh
    coast sit on the 30-minute line to WHH-or-K&C.
    - Map: a fifth fill, `kcmDrive` (10-minute bands, RdYlGn reversed),
      the domain in the combo box, which also sets the isochrones; layers
      "Isochrones" (magenta, half hours heavier - dashed lines read as
      railways) and "Hospitals" (red squares, chosen larger). Each level's
      longest line is labelled. The side panel was compacted to fit: fill
      choices in two columns, layers in three with short captions.
    - Memo: every domain's admissions-weighted mean, 90th percentile and
      shares within 15/30/45 and over 60 minutes, the chosen one by
      district; a selected LSOA lists its time to every hospital.
      East Kent, WHH 30.6 min mean against K&C 26.1; Thanet 50.9 against
      29.8. A second section (`WhhKchSummary`) always covers the whole
      of Kent and Medway, whatever areas are chosen: William Harvey against
      Kent and Canterbury as a single county centre - overall (mean, median,
      90th percentile, shares within 30/45/60, longest, admission-hours),
      by area and by district sorted by the difference. Whole county: WHH
      34.6 min mean against 37.0, 0.4 % against 6.1 % over an hour (West
      Kent 21.6 % to K&C). `--drive=<n>` picks the domain; snapshot adds
      `_drive`/`_drive_whh_kch`.
    - **Speed scenarios** (same day, a "Drive speeds" radio group,
      `--speeds=<0..2>`). `drivedata.inc` (now ~470 kB) holds every domain's
      times and isochrones three times over, `LsoaDriveMinutes(i, Domain,
      Scenario)`:
      - **free-flow car**, as above;
      - **weekday morning peak**: free-flow times a factor by road group
        (motorway, trunk, A/B, minor, residential) and urban or rural
        (`PEAK`). An edge is urban if its speed tag is 30 mph or less and
        rural if 40 or more; an untagged edge takes the density of the
        nearest LSOA label point (urban from 1500/km2). The A/B factors
        (0.61 urban, 0.88 rural) were tuned to put the length-weighted
        peak speeds at DfT's local A road figures (16.6 and 32.4 mph here).
        The other groups' factors are assumed;
      - **blue light**: 1.25 x free-flow, capped at 113 km/h on motorways
        and dual carriageways and 100 elsewhere. The 1.25 is a round
        value from published ambulance studies (London, a rural pilot;
        see Sources), not measured in Kent.
      The memo's domain table and district table follow the chosen
      scenario; `WhhKchSummary` gives all three overall, then areas and
      districts for the chosen one; a selected LSOA shows all three.
      Whole county, mean minutes WHH against K&C: free-flow 34.6 / 37.0,
      peak 41.9 / 45.3, blue light 29.6 / 30.9; share over an hour
      0.4 / 6.1 %, 9.7 / 19.0 %, 0 / 0.7 %. East Kent: 30.6 / 26.1,
      37.3 / 32.9, 25.2 / 21.0. So traffic keeps the ranking and widens
      both gaps; blue light narrows them. Snapshot adds
      `_drive_whh_kch_peak`/`_blue`.
    - **North and East Kent only** (same day, end of `WhhKchSummary`,
      whatever areas are chosen): the same per-scenario rows over the
      4,222 admissions outside West Kent, plus each scenario's share
      quicker to either site. K&C wins narrowly: 31.7 / 33.3 min free-flow,
      39.0 / 40.4 peak, 26.3 / 28.3 blue light, 52-53 % of admissions
      quicker to K&C.
    - **Best single site** (same day, a tenth domain `DriveBestDomain`,
      after `DriveNearestDomain`; code that meant "the last domain" by
      `DriveDomainCount - 1` now names `DriveNearestDomain`). For each
      scenario `make_drive_data.py` runs a forward Dijkstra from every
      LSOA's join node (~4 min a scenario, ~15 min for the whole script)
      and takes the node in Kent's land with the lowest admissions-weighted
      mean time (motorway and trunk nodes excluded, as for joining). The
      weights come from `healthKent --events=<file.csv>` (written by the
      `.lpr` before the form is created), so the script now takes that
      file as a second argument:
      `./healthKent --events=~/data/healthKent-src/cvd/lsoa_events.csv`, then
      `python3 make_drive_data.py <roads.json> <events.csv>`. It writes
      `BestSiteE/N/Mean` per scenario and the domain's times and
      isochrones. All three scenarios pick the same point: TQ 78696
      57925 (51.2924N 0.5615E), by the A249 at Detling between M20 J7 and
      M2 J5. Mean 26.8 / 32.5 / 22.6 min (free-flow / peak / blue light)
      against Maidstone Hospital 30.5 / 37.2 / 25.6, WHH 34.6 / 41.9 / 29.6
      and K&C 37.0 / 45.3 / 30.9; nobody over an hour free-flow (6.5 % at
      peak). East Kent pays: 38.2 min free-flow against 26.1 to K&C. Map:
      a green star (larger when chosen) under the Hospitals layer; its
      label goes above it, since the population barycentre's label runs
      through it. (It used to be ringed by dark green contours of the
      sites within 2 and 5 min of the best mean, `BestZone*`; removed
      2026-11-13 at the user's request.)
      Memo: `BestSiteSummary`, after `WhhKchSummary`; a selected LSOA
      shows its time to the site too. Legend key rows are now 14 px
      (`KeyPitch`) to fit its line. Snapshot adds `_drive_best`.
    - **Weight by MI + stroke, MI or STEMI** (same day, a "Weight by" combo
      beside Drive speeds, `--weighting=<0..2>`; `uKentData.SetCvdEventKind`,
      then `TKentMapView.EventKindChanged`). Everything weighted by
      admissions follows the choice: the admissions fill (its per-km2 scale
      shrinks with the kind, `CvdDensityLoOf/HiOf`), the barycentre and its
      label, the drive-time memo and the best single site. `ComputeCvd` does
      all three at once with a (36, 3) rate matrix (`CvdEvAll`/`CvdAgeAll`/
      `CvdEffAll`), and the MSOA check always uses MI + stroke, since OHID's
      observed ratios are for the two together. Same risk-factor multipliers
      for all three kinds.
      - **STEMI share from HES's 4-character diagnoses** (`make_cvd_data.py`
        now reads `DIAG_4_01` too): I21.0-I21.3 STEMI, I21.4 NSTEMI, with
        I21.9 and I22 given the same share. The episodes' STEMI odds by age
        (under 35 and 85+ pooled) times a female odds ratio from episodes by
        sex (0.785), scaled so England's share matches emergency admissions
        (27,159 STEMI, 45,835 NSTEMI: 37.2 %; episodes give 28 %, as NSTEMI
        has more episodes per admission). Within the model both sexes have
        the same age profile, as HES gives age only overall. `CvdStemiShare`:
        men 0.49 at 35-39 down to 0.33 at 75+, women 0.43 down to 0.28.
      - **Drive data**: `--events` now writes `events,mi,stemi`, and
        `make_drive_data.py` finds the best site for each (`KINDS`) in the
        same Dijkstra pass. There are 12 stored domains: the best site for
        kind k is `DriveBestDomain + k`. The user picks from
        `DriveChoiceCount` (10), and `LsoaDriveMinutes`/`DriveDataDomain`
        map `DriveBestDomain` to the chosen kind's. `BestSiteE/N/Mean` are
        `[kind * DriveScenarioCount + scenario]` (`BestSiteIndex`).
      - **Results**: Kent and Medway 5,887 MI + stroke, 2,602 MI and 965
        STEMI admissions a year. **Nothing moves**: all three kinds pick the
        same best site in every scenario (free-flow means 26.8 / 26.7 /
        26.6 min). WHH against K&C, whole county, is 34.6 / 37.0 for all
        three; North and East Kent is 33.3 / 31.7 for MI + stroke and MI,
        33.3 / 31.8 for STEMI. The barycentre moves 0.3 km west (STEMI TQ
        90558 57572). STEMI's younger, more male profile changes the weights
        too little. The memo's best-site section adds a table by kind.
        Snapshot adds `_drive_best_stemi` and `_cvd_stemi`.
    - **Median lines are angled since 2026-11-14** (at the user's request),
      so the four quadrants hold a quarter each; the paragraph below
      describes the plain north-south / east-west version, which the memo
      still gives for comparison (`CvdMedianQuadrants(Inc, 0, 90, ...)`).
      `CvdMedianLines` now returns the crossing, two bearings (degrees
      clockwise from north) and the shares. It scans a perpendicular pair
      turned by th in 0.05 degree steps outwards from 0 for the first sign
      change of NE - NW (one must exist: a quarter turn swaps them), then
      tries each line +-0.5 degrees in 0.01 steps for the smallest largest
      departure from 25 %. Other pairs quarter the admissions too; this
      rule is my choice. Kent and Medway, MI + stroke: turned 7.9 degrees
      clockwise, exactly perpendicular, crossing TQ 83065 62269, quadrants
      25.02 / 25.01 / 24.99 / 24.98 %. North and East Kent: within 0.1
      point (from the map; line 1 about 015). The map draws the lines
      through the crossing and puts each label on its quadrant's bisector.
    - **Median lines** (2026-11-13, layer "Median lines", `--medians`, off by
      default): a north-south line at the weighted median easting and an
      east-west one at the weighted median northing of the chosen kind's
      expected admissions, over the chosen areas
      (`uKentData.CvdMedianLines`, by LSOA label point). Each line sits
      halfway between the two neighbouring LSOAs whose split comes nearest
      to half, so no LSOA lies on it and each side is exactly what the memo
      says. The map labels each quadrant with its share; the memo gives
      the lines, the crossing and the shares. Two medians halve each
      direction but don't make equal quarters. Kent and Medway, MI +
      stroke: easting 581807, northing 161037 (crossing TQ 81807 61037,
      9.7 km WNW of the admissions barycentre); NW 27.1 / NE 22.9 / SW 22.9
      / SE 27.1 %, so admissions lie along a NW-SE diagonal (Medway and
      Dartford against Ashford, Folkestone and the east coast). North and
      East Kent: NW 32.9 / NE 17.0 / SW 17.1 / SE 32.9 %. The extra check
      box row came out of the memo (200 to 164 px); the legend went to
      290 px for the extra key row. Snapshot adds `_medians` and
      `_medians_north_east`.
    - **999 ambulance** (2026-11-13, a check box under Drive speeds,
      `--ambulance`): asked as "what part of the total is response time
      against the drive, and is the WHH/K&C difference significant next to
      it". With it ticked, every time is 999 call to hospital door:
      SECAmb's mean Category 2 response plus an assumed on-scene time
      plus the modelled drive (`uKentData.SetAmbulance`;
      `LsoaDriveMinutes` adds `AmbulanceMinutes`, `LsoaTransportMinutes`
      is the plain drive). The thresholds, fill bands and isochrone
      labels move up by 60 min (`TimeShift`); the isochrones themselves
      are the same lines. Constants in `uKentData`, all from NHS
      England's Ambulance Quality Indicators CSVs (RYD = SECAmb):
      Category 2 mean 27.8 min (A30/A10, Nov 2025 - Oct 2026; England
      30.5), 90th centile 56, monthly means 22.5-32.5, handover 18.9 (not
      added: it is after the door); confirmed strokes, 999 call to
      hospital arrival, mean 93.0, 90th 139.7, 5,621 patients (AmbCO K1m,
      Jul 2025 - Jun 2026). AQI has no on-scene time; 33 min is the North
      East study's median, with SSNAP's national medians 27-32. Refresh
      them by hand when the AQI files move on. The memo section
      `AmbulanceSummary` (shown ticked or not) answers the question on
      blue lights: response + on scene are 67 % of a ~90-minute call to
      door; WHH/K&C differ by 1.3 min county-wide (1.4 % of the total)
      and 2.0 for North and East Kent, against a 10-min swing between
      SECAmb's best and worst months and 28 min between mean and 90th-
      centile response; but by district from -17.6 (Thanet) to +15.1
      (Ashford); and the farther unit costs ~254 ambulance-hours a year
      in round trips. The stroke check (27.8 + 33 + 18.4 min to the
      nearest HASU: Darent Valley, Maidstone, William Harvey) gives 79.2
      against SECAmb's 93.0. The constants cancel in every comparison
      between hospitals, so nothing else in the memo changes. Snapshot
      adds `_drive_whh_kch_ambulance`.
      - **Stroke only, by district** (same day, at the user's request):
        `AmbulanceSummary` is now weighted by expected strokes (MI +
        stroke less MI) whatever "Weight by" says, and adds a district
        table. A district's mean difference is "significant" at 10 min
        or more (the swing between SECAmb's best and worst monthly
        means), "borderline" from 5, judged on the value as printed to
        0.1 min; a column gives the share of its strokes where the sites
        differ by 10+. Blue light, 3,284 strokes a year: significant
        Thanet -17.6 and Canterbury -15.9 (K&C quicker), Ashford +15.1,
        Tunbridge Wells +10.6 and Folkestone and Hythe +10.0 (WHH
        quicker); borderline Dover -7.3, Maidstone +9.9, Tonbridge and
        Malling +8.9, Sevenoaks +8.7. The 10-minute line is my choice,
        not a clinical threshold.
    - **Nearer of QEQM and K&C, nearer of WHH and QEQM** (2026-11-18, two
      drive-time choices after "Nearer of William Harvey and Kent and
      Canterbury": `DriveQeqmKchDomain` 8, `DriveWhhQeqmDomain` 9). The fill,
      isochrones and memo use the time to the nearer of the pair, and the pair
      are drawn as the chosen hospitals. Choosing either adds a memo section
      (`PairSummary(L, HA, HB)`): by district, mean minutes to each, to the
      nearer, and the share of admissions nearer the first. `make_drive_data.py`
      was rerun for each; every other domain's times came out identical. The
      choices after them moved up two: `--drive=10` is now the nearest of all
      and `--drive=11` the best single site. Free-flow, whole county, mean
      minutes:

      | Pair | first | second | nearer | nearer the first |
      |---|---|---|---|---|
      | QEQM / K&C | 50.8 | 37.0 | 34.7 | 12.5 % |
      | WHH / QEQM | 34.6 | 50.8 | 29.2 | 80.5 % |

      (WHH / K&C gives 30.0.) Thanet is wholly nearer QEQM and Dover 43 %
      against K&C; against WHH, Canterbury goes 31.5 % and Dover 39 % to WHH.
      Snapshot adds `_drive_qeqm_kch` and `_drive_whh_qeqm` and prints both
      sections.
  - **Population quadrants** (2026-11-18, layer "Pop. quarters",
    `--quarters`): Kent and Medway in four quadrants, each with the existing
    hospital inside it that serves it best.
    - **The lines** (`uKentData.PopQuarters`, computed once, whole ICB
      whatever areas are chosen; mid-2024 population by LSOA label point).
      First, two lines that each halve the population, turned until all four
      quarters are within 0.2 points of 25 %. Many pairs do that; the one kept
      is nearest due north-south and east-west (angles searched in 0.25 deg
      steps over +-20 deg, least sum of squares): 1.50 deg off north-south and
      -5.75 off east-west. Then, at the user's request, the east-west line is
      moved 3.6 km south at the same angle so it passes through the population
      barycentre (TQ 87980 58078). The quadrants are then unequal: NW 27.6,
      NE 28.6, SW 22.4, SE 21.4 %, crossing at TQ 78586 59024 by Maidstone.
      `EqualCN` keeps the equal-quarters offset.
    - **The hospital** (`QuarterHospital`): among the hospitals inside the
      quadrant, the lowest mean drive time from its LSOAs, weighted by expected
      admissions (the chosen kind), in every speed scenario. If the scenarios
      disagree it takes the lowest sum and the memo says so; with no hospital
      inside, the best of all seven. They agree in all four. MI + stroke,
      free-flow / peak / blue light, minutes:
      - NW Darent Valley 14.9 / 18.4 / 12.1 (Medway 17.6);
      - NE Kent and Canterbury 26.7 / 33.8 / 21.9 (QEQM 30.2);
      - SW Maidstone 19.0 / 24.3 / 15.4 (Tunbridge Wells 19.9, close);
      - SE William Harvey 20.5 / 25.0 / 17.3, the only hospital inside.
    - **The four together**: each quadrant to its own hospital 20.8 / 26.1 /
      17.1 min, to the nearest of the four 18.1 / 22.8 / 14.7, to the nearest
      of all seven 13.0 / 16.6 / 10.6.
    - **Before the move** (equal quarters): NW Darent Valley, SW Maidstone,
      SE William Harvey, NE QEQM (the only hospital inside then; 35 % over an
      hour at peak); each to its own 21.8 / 27.3 / 17.9, nearest of the four
      17.1 / 21.5 / 14.0. Moving the line puts K&C in the NE, and that
      quadrant's mean falls 3.5 min.
    - **Map**: the two lines (brown), each quadrant's share and hospital near
      its corner, and a ring round each chosen hospital. Memo section
      "POPULATION QUADRANTS AND THEIR HOSPITALS" at the top while the layer is
      on. Snapshot adds `_quarters` and prints the section.
  - **East Kent with two or three A&Es** (2026-11-21, memo section after
    the WHH/K&C one, `EastKentSitesSummary`; always the whole trust). East Kent
    Hospitals' catchment population, OHID's April 2026 trust catchments
    (emergency admissions, catchment year 2024, 663,004), is shared between
    William Harvey and QEQM, then with a third A&E at Kent and Canterbury.
    Each LSOA goes to the quickest site by plain drive, in all three speed
    scenarios; the district table is for the chosen speeds.
    - **Data**: `make_catchment_data.py <...-Emergency.csv>` writes
      `catchmentdata.inc`. It takes OHID's Table 4, the trust's catchment by
      MSOA, converted from the 550 MB-unpacked ODS with soffice (the command
      is in its header). Each MSOA is shared between its LSOAs by population,
      matched by name, and the whole is scaled to the published total (the
      MSOAs sum 2.7 % short). 698 people live outside Kent and Medway; they
      are counted at William Harvey.
    - **Results** (free-flow / peak / blue light): two A&Es, WHH 383k / 386k /
      381k and QEQM 280k / 277k / 282k. Three A&Es, WHH 250k / 252k / 244k,
      QEQM 177k / 179k / 177k and K&C 236k / 232k / 242k. The mean drive falls
      from 17.6 to 13.9 min (peak 22.2 to 17.6). Canterbury district at peak
      goes from 32.1 to 16.0 min and Swale (Faversham) from 33.9 to 25.0;
      Thanet, Ashford and Folkestone don't change.
    - **Cross-check**: an England-wide version of the split on a separate OSM
      graph (`~/data/dgh-split`, MSOA centroids, free-flow) gives 250k / 184k
      / 229k.
  - **Physical map** (2026-11-17, fill "Physical (relief, rivers)",
    `--colour=4`; "Nothing" is now 5): shaded relief with rivers, main
    roads and railways. `make_physical_data.py <physical dir> <src dir>`
    writes `physicaldata.inc` (2.75 MB, read by the new unit `uKentRelief`) from files in
    `~/data/healthKent-src/physical/`. The script's header has the URLs.
    - **Height**: OS Terrain 50 (OGL; the GB ASCII-grid zip, 162 MB, no
      key, TQ and TR tiles). It is a ground model, so buildings and trees
      are left out. It is averaged onto a 1010 x 660 grid of 100 m cells
      over the districts' box (plus 1 km), stored as `SmallInt`
      decimetres, south row first.
    - **Rivers**: OSM `waterway=river|canal`, 1,137 lines. Ten named
      rivers are `RiverMain` and drawn heavier: the Medway, Thames, Great
      Stour, Stour, Rother, Darent, Beult, Eden and Teise.
    - **Shading**: `ReliefImage` gives each cell a height tint (green at
      0 m, through yellow, to brown at 250 m) times a hillshade lit from
      the north-west at 45 deg, with heights exaggerated 5x. A flat cell
      keeps its tint.
    - **Drawing**: the map uploads the shading once as a GL texture (RGB,
      `GL_LINEAR`) and draws it where the land stencil is set. LSOAs
      outside the chosen areas get a translucent grey wash instead of a
      solid fill. Rivers are a new "Rivers" layer, drawn under the
      railways and roads in RGB(60, 160, 230). That blue is lighter than
      the motorways', which was too close to it.
    - **Layers**: choosing Physical ticks rivers, the main roads, rail,
      towns and districts, and unticks the centres, hospitals,
      isochrones, median lines and LSOA outlines. The form saves the
      layers first (`FPreLayers`) and `RestoreLayers` puts them back on
      leaving Physical.
    - **Memo**: a "PHYSICAL MAP" section with the highest cell, 248 m at
      TQ 43550 56350 (Betsom's Hill, 251 m). It also gives the
      population- and admissions-weighted mean heights of the chosen
      areas' LSOA label points (49 / 49 m), and the admissions' share by
      height band. That is 14.6 % under 10 m, 48.3 % at 10-50 m and
      2.4 % at 150 m or more. A selected LSOA shows its label point's
      height.
    - **Snapshot**: adds `_physical`, `_physical_large_towns`,
      `_physical_zoom` (Medway gap and Maidstone, 3x) and
      `_physical_window.bmp`, and prints the section.
      Every other snapshot map is pixel-identical to before.
  - **Towns of 10,000-50,000** (2026-11-17, layer "Towns 10-50,000",
    ticked by the physical map, off otherwise). They are the same ONS
    built-up areas as the towns over 50,000, made the same way by
    `make_kent_data.py` (`SMALL_TOWN_MIN`). They go in separate
    `SmallTown*` arrays, so the `Town*` arrays and everything built on
    them (`NearestTown`, the memo's town lines) are unchanged; rerunning
    the script only added those arrays to `kentdata.inc`.
    - **The 23 towns** run from Ramsgate (42,777) to Kings Hill (10,057).
      The names are ONS's: Larkfield is the Aylesford/East Malling built-up
      area, and Herne is listed apart from Herne Bay.
    - **Drawing**: a smaller dot and an 8-point plain label, cut at the
      first comma (so "Longfield, New Ash Green and Hartley" shows as
      "Longfield").
    - **Label placement**: the larger towns' labels stay where they were.
      Each smaller one goes right of its dot, or left when that overlaps
      the labels already placed or the window edge less. The smaller
      labels are drawn first, so the larger ones stay readable.
      Northfleet, a few hundred metres from Gravesend, still crowds it at
      full view.
    - **Memo**: the towns table lists them after the larger towns.
  - **East Sussex as context** (2026-12-04, layer "East Sussex", on by
    default, `--nosussex` hides it): the ceremonial county (East Sussex's
    five districts plus Brighton and Hove) drawn plain grey beside Kent, its
    district outlines lighter than Kent's, and its 11 built-up areas over
    10,000 as filled outlines with names. Over 50,000 (Brighton and Hove,
    Eastbourne, Hastings) they follow the "Towns 50,000+" layer, the rest
    "Towns 10-50,000". A caption says it is not in the figures.
    - **It is in no statistic**: its arrays (`Sussex*`, from
      `sussexdata.inc`) are read only by the map, there are no Sussex LSOAs,
      and a click there selects nothing. Checked: the snapshot memo is
      byte-identical with and without it (apart from the image paths).
    - **Data**: `make_sussex_data.py <dir>` (its header has the queries; the
      downloads are in `~/data/eastsussex-src/` on the P620): LAD December
      2024 BFC, BUA 2022 boundaries (`BUA_2022_GB`), and town populations
      summed from the mid-2024 LSOA estimates as for Kent. Nomis's `latest`
      is now mid-2025, so the query asks for `date=latestMINUS1`. A label
      goes at ONS's BUA label point.
    - **Drawing**: stencil bit `$40`, even-odd as Kent's districts, for the
      county and then for the towns. Roads stay clipped to Kent (bit `$80`),
      and the relief stops at Kent's box. Each town label goes beside its
      outline (right, left, above or below), on the side that overlaps the
      labels already placed, the other outlines and the window edge least.
    - **View**: while the layer is on, the whole-area view (all areas, or
      none) fits Kent and East Sussex together, so Kent draws smaller. A
      choice of areas still fits only its districts. Ticking or unticking
      the layer resets the view.
  - **A memo a tab** (2026-12-20; the memo under the map is gone, and
    "the memo" in the notes above now means these). `ShowInfo` fills seven
    memos created in code (`FTabMemo`), on tabs between Map and Sources:
    Selected area; Areas and districts (totals, by area, centres, by
    district, towns, the physical map's section); NHS funding; Admissions
    (with the road corridors); Drive times; Hospital sites (the pair
    sections, WHH against K&C, East Kent's A&Es, best single site,
    population quadrants); Ambulance (with the variation section).
    `DriveSummary` no longer calls the site and ambulance sections.
    `FInfo` holds all the text for `--snapshot`, which prints it as
    before. A click on the map puts the LSOA's name, population, IMD
    decile and admissions in the status line.
  - **NHS funding need** (2026-12-20, memo section `FundingSummary`, after
    the district table; a 26th Sources entry). NHS England's 2025/26
    allocation spreadsheet J, summed over the ICB's 183 practices by the
    district the spreadsheet gives each (LAD21): practices, registered
    patients, core services weighted population, need index (weighted over
    registered, England 1), target allocation and target a head; rows for
    the chosen districts, the three areas, Kent and Medway and England.
    - **Data**: `make_funding_data.py <J...xlsx>` writes `fundingdata.inc`
      (13 numbers a column). It reads the workbook with the standard
      library (no openpyxl on the P620). The file is in
      `~/data/healthKent-src/funding/`.
    - **Budget a head**: `uKentData.FundIcbBudgetBn` (4.7, the ICB's own
      stated 2025/26 budget, set by hand) shared out by weighted
      population. A rough total, not money known to be spent in a place.
    - **Results**: East Kent 722,869 registered, 754,506 weighted, index
      1.044, target GBP 1,846 a head, 37.4 % of the weighted population,
      about GBP 2,430 a head of the budget (Kent and Medway 0.990, 1,751,
      2,308; North 0.985; West 0.927). Thanet 1.190, Tunbridge Wells 0.912.
    - A head is a registered patient; lists (2.04 M) are larger than the
      mid-2024 residents (1.93 M). The target leaves out GP contracts and
      specialised services.
  - `--snapshot=<prefix>` saves density/IMD/health/admissions (per km2 and
    ratio)/zoomed maps and the window, prints the memo and exits;
    `--colour=<0..5>`, `--domain=<0..7>`, `--cvd=<0|1>`, `--areas=<list>`,
    `--drive=<0..11>`, `--speeds=<0..2>`, `--weighting=<0..2>`, `--medians`, `--quarters`,
    `--ambulance`, `--nosussex`.
- **`AandE`** (added 2026-12-06) — `newVMData`/`newVMstats`/
  `uVMStatPlots` on a table of 4,002 A&E patients: a logistic regression
  and a GAM of death on sex, conscious level, respiratory rate, heart
  rate and blood pressure. Everything is created in code (`uaemain.pas`;
  the `.lfm` holds only the form). Left: model choice, the summary memo.
  Right, three tabs of `TVMPlot2D`s: the four diagnostics; the ROC curve
  and each smooth; calibration, Cook's distance and residual histogram.
  - **The data are in the repository** since 2026-12-08,
    and since 2026-12-18 in `data/a_and_e_data.csv` at the top of the
    tree (moved from `demos/AandE/`; 81 kB; the user confirmed they are
    anonymous). All four A&E demos read that copy, found from the exe as
    `../../data/a_and_e_data.csv`, then `~/data/stats data/a_and_e_data.csv`,
    or `--data=<file>`, or Open.
    `Patient ID` is mostly `***` (an Excel column too narrow) and unused.
    The file spells it `Resiratory Rate`; the demo renames the column.
  - **Outcome 1 is death** (confirmed by the user; the file doesn't
    say). Every patient with a blood pressure of 0 has it, and its rate
    rises from 21 % at conscious level 4 to 60 % at level 1.
  - Two heart rates (609, 809) are slips; a check box, on by default,
    leaves out rates over 300. With them in, the heart rate smooth's
    knots span a range with no patients and it shrinks to a line.
  - **Results** (4,000 rows): logistic deviance 4455.0, AIC 4471.0, ROC
    area 0.737; GAM deviance 4372.5, AIC 4401.1, edf 14.3, ROC area
    0.747, fitted in about 0.2 s. Respiratory rate (edf 3.7) and blood
    pressure (edf 3.8) are clearly non-linear: risk rises with
    respiratory rate up to about 40 and with blood pressure falling
    below about 120. Heart rate and sex add nothing in either model.
  - **Interaction model** (same day, a third choice between the two):
    `Conscious Level*Respiratory Rate` in the logistic regression.
    Deviance 4442.9, AIC 4464.9, ROC area 0.738; against the plain
    model 12.05 on 3 df, p = 0.007. It was the readable one of the two
    pairs out of ten with p < 0.01 (the other is respiratory rate x
    heart rate, p = 0.002), so the p is not strong evidence. The odds
    ratio per 10 breaths/min is 2.15 (1.87 to 2.47) at level 4 against
    1.55-1.62 at levels 1-3. The memo gives these (`AddInteractionInfo`,
    through `M.Cov`) and the second tab plots the fitted probability
    against respiratory rate, a line a level (`PlotInteraction`, by
    `Predict` on a made-up table).
  - `--snapshot=<prefix>` saves every plot of the three models and the
    window, prints the summaries and exits; `--model=<0..2>` (0
    logistic, 1 interaction, 2 GAM, the default).
    Build with `--ws=gtk2`.
- **`AandETest`** (added 2026-12-06) — the A&E data shared out into a
  training and a test set (`TrainTestSplit`), AandE's three models
  fitted to the training rows and tested on the rest (`EvaluateModel`).
  `uaetestmain.pas`; everything is created in code. The data file is
  found as in `AandE`.
  - **A new random split at every start and at "New split".** The demo
    draws the seed itself (`Randomize`, `Random`) and shows it, so
    `--seed=<n>` or the seed box brings a split back. Changing the
    share (2/3, 1/2, 3/4, 4/5), the stratify box or the threshold
    re-does the same seed's split.
  - The split is stratified by `Outcome` by default.
  - The threshold is 0.5 or, by default, Youden's from the training
    rows (never chosen on the test rows).
  - Memo: the split; the three models on the test rows
    (`EvaluationTable`); the chosen model, training against test; its
    full test report; the model's summary.
  - Plots: the chosen model's training and test ROC; its calibration by
    tenths; the three models' test ROC; sensitivity and specificity on
    the test rows against the threshold, the one in use marked.
  - "Repeat 50 splits" fits and tests on 50 fresh splits (seed 0) and
    gives the mean, SD and range of each model's test figures, about
    8 s.
  - **Results**, seed 1234 (2,667 / 1,333 rows): test ROC area 0.730
    logistic, 0.731 interaction, 0.734 GAM, against 0.739 / 0.741 /
    0.753 on the training rows; the GAM's test calibration slope 0.87.
    Over 20 splits the test ROC area's SD is about 0.012, larger than
    the differences between the models.
  - `--snapshot=<prefix>`, `--model=<0..2>`, `--repeats=<n>`. Build with
    `--ws=gtk2`.
- **`a&e cutpoints`** (added 2026-12-06; project `AandECutpoints`,
  `uaecutmain.pas`; the folder name is the user's, so quote the path) —
  bin cutpoints for conscious level, respiratory rate and blood pressure
  in the A&E data: a port of the user's R function `calcbins(response,
  explan, df = 5)`, which used the `gam` package. The unit's header has
  the algorithm. The method is O'Brien's: O'Brien SM, *Cutpoint
  selection for categorizing a continuous predictor*, Biometrics
  2004;60(2):504-509, doi:10.1111/j.0006-341X.2004.00196.x, PMID
  15180677 (found 2026-12-10 from the abstract; full text not read). `CalcBins` is in `uaebins.pas` beside it (no form, so
  `a&e score` uses it too), not in newVMstats.
  - **Algorithm**: rows sorted by x; `Outcome ~ s(x)` binomial;
    `dstar[i+1] = (mu[i+1] - mu[i])^2 / v[i]`, `d = dstar^(1/3)`; the
    number of bins is `(1/6)^(1/3) sum d`; a new bin starts each time
    the running share of `sum d` passes `j / k`.
  - **Kept from the R code**: the row at which a bin starts is in
    neither bin's size nor mean (the memo prints R's figures and, beside
    them, every row counted); the step in mu is on the probability scale
    and the variance on the logit scale.
  - **Differs from R**: gam's `s(x, 5)` has a fixed 5 df, newVMstats
    picks the smoothness by REML (edf 4.6 and 4.4 here); gam's `$var`
    is the variance of the smooth's non-linear part, here it is the
    whole centred smooth's (`SmoothAtValues`), or with "the whole linear
    predictor" `Predict`'s. So the bin counts will not match R's
    exactly. **Not compared with R**: R is not installed on the P620.
  - **Two bins at one start**: a jump in mu big enough to pass two
    thresholds starts two bins on consecutive rows, leaving an empty one
    in R's printout. The demo merges them (`Cuts`).
  - **Results** (all 4,002 rows, k = 10, the smooth's variance):
    conscious level 2 bins, cut at 4 (levels 1-3 together, 49.8 % died,
    against 21.0 % at level 4); respiratory rate 9 bins, cut at 16, 20,
    22, 25, 27, 30, 35, 48; blood pressure 12 bins, cut at 64, 76, 85,
    93, 99, 106, 112, 121, 137, 165, 192. With the linear predictor's
    variance: 2, 8 (16, 21, 24, 27, 30, 35, 50) and 11 bins.
  - **Binomial variance** (2026-12-10, third "Variance of" choice,
    `--var=2`, `TBinVariance` in `uaebins.pas`; `a&e score` still uses
    the smooth's): v = mu(1 - mu), on the probability scale with the
    step. The bin count (1/6)^(1/3) sum d is the bias-variance optimum
    for a step function - a bin's squared bias f'^2 h^2/12 against its
    mean's variance sigma^2/(N g h) - with sigma^2 = Var(y | x), so this
    is the v the formula is derived for; the smooth's variance falls as
    1/N and depends on the smoothing, which inflates the counts. Results:
    conscious level 1 bin (k = 0.63), respiratory rate 4 (cut at 21, 38,
    86), blood pressure 4 (76, 108, 188). Two caveats: the derivation
    assumes a smooth curve over many distinct x, so a predictor with a
    few levels (conscious level's one jump of 0.26 between 3 and 4 is a
    single d) gets too little weight; and the walk can leave a near-empty
    bin in a sparse tail (respiratory rate >= 86: 2 rows). The guards
    below deal with both.
  - **Guards** (2026-12-10, `CalcBins(..., MaxLevels, MinRows)`, both off
    at 0 in the unit; in both apps a "Guards: min rows" check box, on by
    default, and a spin edit; `--guards=0`, `--minrows=<n>`). A predictor
    with at most `DefaultMaxLevels` (8) values keeps one bin a level, the
    walk set aside; then any bin under `MinRows` (default 40) is merged
    into the neighbour with the nearer death rate (the only one at an
    end), smallest first. `Starts`/`RSize`/`RMean` stay the walk's, as R
    prints them; `Cuts`/`Size`/`Deaths` are after the guards, and
    `LevelsKept`/`Merged` say what happened. With them on, conscious
    level is 4 bins (its levels) under every variance; respiratory rate
    loses its tail bin (>= 48 with the smooth's variance, 8 bins; >= 86
    with the binomial, 3 bins: 21, 38); blood pressure is unchanged (12
    and 4). Guards off reproduces the figures above.
  - `--snapshot=<prefix>`, `--k=<basis size>`, `--var=<0|1|2>`. Build with
    `--ws=gtk2`.
- **`a&e score`** (added 2026-12-06; project `AandEScore`;
  `uaescore.pas` the arithmetic, `uaescoremain.pas` the form) — a points
  score for the risk of death from the `a&e cutpoints` bins, tested on
  rows held back. It reaches `uaebins.pas` through `OtherUnitFiles`
  (`../a&amp;e cutpoints` in the `.lpi`).
  - **How**: `DeriveBins` (CalcBins per predictor); `DerivePoints`, a
    logistic regression on the three sets of bins as factors, each bin's
    log odds against its predictor's lowest-risk bin divided by the size
    of a point (default 0.35, odds x 1.42) and rounded; `ScoreOf`;
    `ScoreRisk`, `Outcome ~ Score`. Adjacent bins with the same points
    print as one band.
  - **The score** (all 4,002 rows, 0-11): conscious level 1-3: 3;
    respiratory rate under 20: 0, 20-21: 1, 22-24: 2, 25-29: 3, 30-47:
    4, 48+: 2; blood pressure 121+: 0, 106-120: 1, 85-105: 2, 64-84: 3,
    under 64: 4. logit(risk) = -2.210 + 0.353 score. Bands: 0-2 12.8 %
    died, 3-5 31.8 %, 6+ 57.6 %. ROC area 0.739 (unrounded 0.743, GAM
    with smooths 0.747).
  - **100 splits** (`--seed=1000`; bins, points and risk equation all
    from the training rows, 24 s): test ROC area 0.735 (SD 0.012)
    against 0.742 on the training rows, 0.738 unrounded, 0.744 GAM,
    0.736 logistic with the predictors linear; calibration slope 0.96,
    Brier 0.188.
  - **Doubtful points**: 48+ breaths scoring 2 rests on 36 patients;
    low respiratory rates get no band of their own; scores 0 and 1 are
    not in order (10.3 %, 8.9 %).
  - **Bin variance** (2026-12-10, "Bins: variance of" combo, `--var=<0|1|2>`,
    default the smooth's as before; `DeriveBins` takes a `TBinVariance`):
    the same three choices as `a&e cutpoints`. A predictor left as one
    bin is now dropped from the bin GLM (a one-level factor raised
    "factor CLbin has only one level") and scores 0. With the binomial
    variance (seed 1, 100 splits): conscious level drops out, respiratory
    rate 2-4 and blood pressure 3-5 bins, test ROC area 0.664 against
    0.733 with the smooth's (GAM 0.742, linear logistic 0.735), Brier
    0.203 against 0.188. On all rows the 2-row respiratory rate >= 86 bin
    (no deaths) has log odds near -15, so the other bins score 38-42 and
    the scale runs 0-46. The binomial count is right for the step
    function the formula assumes; it loses here because a 3-to-4 jump in
    conscious level counts as one small term and the tail bin is fitted
    from 2 rows. Those figures are with the guards off (`--guards=0`).
  - **With the guards** (on by default, as `a&e cutpoints`; seed 1, 100
    splits, test rows): smooth's variance ROC 0.737, Brier 0.187, score
    0-14; binomial ROC 0.726, Brier 0.189, calibration slope 0.99, score
    0-12 with only 2-3 respiratory rate and 3-4 blood pressure bins. GAM
    0.742, linear logistic 0.735. So the binomial bins, guarded, cost
    about 0.01 of ROC area for a much simpler score.
  - `--snapshot=<prefix>` (runs the splits first), `--point=<log odds>`,
    `--repeats=<n>`, `--seed=<n>` (without it the splits are new each
    time). Build with `--ws=gtk2`.
- **`Metabolic`** (added 2026-12-07) — VO2, VCO2, respiratory quotient and
  metabolic rate (Weir) of a ventilated patient from the anaesthetic
  monitor, and the alveolar PCO2 rise to expect in apnoea, as text and on
  a `TVMPlot2D`. `uMetabolic.pas` is the calculation (plain Doubles, no
  LCL; its header gives every formula and constant); `uMetabolicMain.pas`
  builds the spin edits in code. Things worth knowing:
  - Alveolar ventilation is (VT - VD) x rate with VD = 2.2 mL/kg of the
    lesser of actual and predicted (Devine) body weight, plus apparatus
    dead space; it is converted BTPS to STPD dry.
  - VO2 uses the Haldane (inert gas) transformation on inspired and
    end-tidal O2, so it fails as the inert fraction goes to zero: below
    5 % inert gas VO2 is assumed from VCO2 at RQ 0.8 and marked as such.
    A half-percent rounding of each O2 reading moves VO2 by about 30 %
    (shown as a range), which is the method's real limit.
  - End-tidal CO2 is taken as alveolar partial pressure (dry fraction =
    P / (Pb - 6.27 kPa)). That is an assumption about the monitor.
  - Apnoea: P0 + venous step (1 - exp(-t/20 s)) + r t, with the step
    VCO2 / (3.0 L/min/m2 x BSA x 50 mL/L/kPa) and r = VCO2 /
    (6.75 mL/kg/kPa x weight). The constants are chosen to give the
    published 0.4 kPa/min; they are not fitted to data.
  - Defaults (male, 50 y, 75 kg, 175 cm, 6 L/min at 12, O2 50/44 %,
    EtCO2 5 kPa): VA 4.14 L/min, VCO2 180, VO2 230, RQ 0.78, 1593
    kcal/day, apnoea 5.95 kPa at 1 min and 7.41 at 5.
  - `--snapshot=<prefix>` saves `<prefix>.png` and `.txt` and exits;
    `--sex= --age= --weight= --height= --mv= --rr= --vdapp= --fio2=
    --eto2= --etco2= --fico2= --pb= --apnoea= --temp= --anaes=` set the
    starting values.
  - Core temperature and anaesthesia (added 2026-12-18) scale the
    Mifflin and Harris-Benedict predictions only, shown as "Expected"
    lines under the plain ones: Q10 2.3 (about 8 % per degree C, no
    shivering) and 1 - reduction/100 (20 % by default, 0 if awake).
    Both figures are round textbook values, not looked up or fitted.
    VO2, VCO2 and the apnoea curve do not change: the ventilator's
    volumes stay BTPS at 37 C.
- **`newPoly`** — least-squares polynomial fitting with
  `newPolymath.pas`'s `TPolynomial.Fit` (see its own section above),
  shown on two `TVMPlot2D` components stacked in one form, the fit above
  and the residuals underneath. A radio group picks degree 1, 2 or 3; a
  fixed "true" polynomial of that degree (`TruePoly` - `1 + 2x`, then
  `- 1.5x^2`, then `+ 0.8x^3`, each extending the last) is sampled at 50
  evenly spaced x in [-3, 3], N(0, sigma) noise from a spin edit is
  added, and a polynomial of the same degree is fitted back with the
  `Fit(X, Y, Degree, out Residuals, out StdError)` overload, so the
  residual plot and the standard error come from the one call. Upper
  plot: noisy points as circles (`plsNone` + `pmsCircle`), true curve
  dashed blue, fit solid red - all three on the same 50-point grid, a
  cubic being smooth enough at that spacing that one `SetData` call
  carries them (`SetData` needs one shared `X`). Lower plot: residuals
  as circles against a dotted zero line. A memo lists true and fitted
  coefficients and `s` against the generating sigma - with the right
  degree `s` lands near sigma. "New data" redraws the noise with
  `Math.RandG`, deliberately not `TVMobj.fillRandom`, whose fixed 777
  seed would return the identical noise every click. Both plots are
  created in code inside a client-aligned panel (fit plot `alTop` at
  three fifths of the height, kept there by the panel's `OnResize`,
  residual plot `alClient`), the same pattern as `Graphs/Plot2D`.
  Requires `LazOpenGLContext` and `LCL`, with `OtherUnitFiles=
  ../..;../../Graphs` for `uVMPlot2D`. One `.lfm` gotcha hit while
  writing it: a hand-written `ChildSizing.ShrinkHorizontal =
  crsScaleChildsToFit` on the `TRadioGroup` is not a valid enum name and
  fails at form load with "Error reading rgDegree.ChildSizing..." -
  caught only by screenshotting the running demo, not by the build;
  `AutoFill` alone lays the buttons out fine.
- **`SpectralDiff`** — Chebyshev spectral differentiation of
  `f(x) = exp(x)*sin(5x)` (the example function, from Trefethen's
  *Spectral Methods in MATLAB*) via `DCT1` (newVM.pas's FFTW-backed
  DCT-I), recoded from the original raw-FFTW3 demo at
  `/home/howard/projects/Lazarus/fftw3` (`unit1.pas`/`project1.lpr`) so it
  goes through `TVMobj`/`DCT1` instead of calling
  `fftw_plan_r2r_1d`/`fftw_execute_r2r` directly. Samples `f` at the `N+1`
  Chebyshev points `x_i = cos(pi*i/N)` (`N=32`), transforms to Chebyshev
  coefficient space via `DCT1`, differentiates the coefficient series via
  the recursion from Boyd's *Chebyshev and Fourier Spectral Methods*
  (`Recurr`, ported verbatim from the original demo's `recurr`), then
  transforms back via `DCT1` again (each `DCT1` call is unnormalized -
  see "FFT/DCT/DST functions" above - so the result is scaled by
  `Logical_N = 2*N`, divided back out explicitly). Plots the spectral
  derivative against the exact derivative plus their difference; the
  error plot typically shows ~1e-13 to 1e-14 (double-precision noise),
  demonstrating spectral accuracy. Times the whole differentiation
  `NumRuns=5` times from scratch and reports the average over all but the
  first run (which pays FFTW's one-time internal setup cost and would
  otherwise skew a single-shot timing).

- **`CanterburyRain`** — the weather over the last 12 complete calendar
  months at a chosen place in the UK or Ireland (Canterbury at every
  start; `--location=<name>` overrides), on two tabs of a `TPageControl`,
  each a `TVMPlot2D` over a table (memo), with a **location panel** on the
  right: an alphabetical `csDropDownList` of the 246 places in the UK and
  Ireland with a population over 50,000, the chosen place's population
  and coordinates, and under them `uUKMap.TUKMapView` - a small
  `TOpenGLControl` outline map (coast and land border of the UK, Ireland
  and the Isle of Man, equirectangular with longitude scaled by
  cos 54.5 deg, fitted with equal x/y scale) with every place as a grey
  dot and the chosen one as a red dot; clicking within 10 px of a dot
  chooses that place too. Either way the weather is re-fetched for the
  new place's coordinates (`GetWeatherSummary(Name, Lat, Lon, ...)`; one
  cache file per place, `weather_cache_<place>.json`). The place and
  outline tables are compiled in (`uPlaces.pas` includes `ukplaces.inc`
  and `ukoutline.inc`), generated by `make_location_data.py` from
  GeoNames `cities15000` (CC-BY 4.0; feature code PPLX - "section of a
  populated place", e.g. Putney or South Dublin - left out; London
  boroughs GeoNames lists as places in their own right stay in;
  Canterbury is there on its own figure, 55,087) and Natural Earth 1:50m
  admin-0 countries (public domain, 26 rings, 1290 points, unsimplified);
  rerun the script on fresh downloads to update them. The map has the
  same `RenderScene`/`SaveToPNG` split as `TVMPlot2D`.
  **County rainfall map** (third tab, `uCountyMap.TCountyMapView` +
  `uCountyRain`): the 218 UK "counties and unitary authorities" (ONS
  December 2024 BUC boundaries, OGL - there is no official UK-wide
  ceremonial-county layer) coloured by rainfall over the latest 12
  published months, from the **Met Office**, not Open-Meteo: HadUK-Grid
  12 km monthly grids, downloaded from the Hadley Centre's provisional
  pages (`hadleyserver.metoffice.gov.uk/hadobs/hadukgrid/data/<yyyy>/
  rainfall_hadukgrid_uk_12km_mon_<yyyymm>.nc`, ~190 kB each, no login -
  the CEDA archive now needs one) when the tab is first opened, cached
  under `GetAppConfigDir/hadukgrid` (months older than four re-used,
  newer ones re-fetched since provisional data can be revised). A radio
  group switches between the 12-month total (ColorBrewer YlGnBu,
  data-driven range in 100 mm steps) and the anomaly against each
  county's own 1991-2020 average for the same calendar months (% of
  average; white at 100 %, blues wetter, browns drier, symmetric range in
  10 % steps); a `TPaintBox` colour bar beside it uses the same
  `CountyColour`. Clicking a county shows its figures; the selected
  place's county is outlined and the place is a red dot (places now carry
  BNG `East`/`North`, computed by `bng.py` - Helmert + Airy transverse
  Mercator, within 3 m of the ONS label points); a memo ranks all
  counties by the current mode. While this tab is showing, the location panel's
  town map is hidden (`UpdateRightPanel`, from `pcMain.OnChange`) and an
  alphabetical county drop-down shown in its place, kept in step with
  clicks on the county map and with the town selection (a town selects
  its county; one in Ireland clears it). Data pipeline: `make_county_data.py`
  (needs `libnetcdf` via ctypes) writes `countydata.inc` - boundaries in
  BNG, the HadUK-Grid cells whose centres fall in each county (48 small
  areas, e.g. London boroughs, have none and use the cell nearest their
  ONS label point, flagged `*`), each county's 1991-2020 monthly averages
  from the Met Office's open ArcGIS layer
  `Monthly_Precipitation_Observations_1991_2020_12km` (1707 cells,
  matching the netCDF land cells exactly), and Ireland/Man in BNG as grey
  context. At run time the grids are read through **`libnetcdf`, bound
  dynamically** (`dynlibs`; netCDF-4 is HDF5 underneath, no hand
  parsing) - without it the tab says so. Filling concave counties with
  holes: per county, triangle fans of every ring into the **stencil
  buffer with `GL_INVERT`** (even-odd rule), then one bounding-box quad
  where the stencil is set, zeroing it again (`StencilBits := 8` in the
  constructor). Check: the UK 1991-2020 annual mean from the cells is
  1161 mm against the Met Office's published ~1163 mm. Expect the Met
  Office county figure and the Open-Meteo point series on the other tabs
  to differ (Kent 656 mm, 90 % of average, vs the Canterbury ERA5 point
  697 mm, 103 %): different datasets, an area against a point.
  **Rainfall**: monthly totals as bars
  (`pstBar`), the 1991-2020 average for each calendar month as a red line
  with markers, and the 1991-2020 mean of all months as a dotted line;
  the table lists each month against its average (and any missing days),
  the 12-month total against the annual average and the month to date.
  **Temperature**: one box-and-whisker per month (`pstWhisker`) - box from
  the mean daily minimum to the mean daily maximum, whiskers to the
  lowest daily minimum and highest daily maximum - with the mean daily
  max (red) and min (blue) as trend lines with markers through the box
  ends and the 1991-2020 mean daily max/min for the same months as dashed
  lines; legend top-left (`LegendCorner`), where the winter highs leave
  room. Its table gives mean max/min, highest/lowest, the 1991-2020
  max/min and the month's mean-temperature anomaly ((max+min)/2 against
  the same for its average), plus the 12-month mean anomaly. The bar,
  whisker, category-label, legend-corner and `SaveToPNG` features were
  all added to the component for this demo - see its section below.
  **The data is downloaded on every run** (`uWeatherData.pas`), from
  Open-Meteo's free, keyless historical weather API
  (`archive-api.open-meteo.com`, ERA5/ERA5-Land reanalysis) - one request
  from 1 Jan 1991 to today for `precipitation_sum`, `temperature_2m_max`
  and `temperature_2m_min` (~13k days, ~360 kB, about a second) gives both
  the recent months and the normals, so they are consistent; OpenWeather
  was the suggested source but its history/statistics endpoints need a
  paid key. These are model grid values, not station readings (the
  tables say so; the grid's extremes in particular are damped). The
  fetch starts from `OnShow` via `QueueAsyncCall`, so the window appears
  first; "Fetch again" repeats it; every good download is cached as raw
  JSON under `GetAppConfigDir` (`canterbury_weather_cache.json` - renamed
  from the rain-only version's file so an old cache can never be taken
  for a complete one) and used, with an OFFLINE status line, if a later
  download fails. "Save chart..." saves the visible tab's chart as a
  PNG. Command line: `--snapshot=<file.png>` fetches, saves the rainfall
  chart there and the temperature chart to `<file>_temperature.png`
  (switching to each tab first - a never-shown tab's GL control has no
  context), prints the status and both tables, and exits; in that mode
  `Application.OnException` reports and `Halt`s instead of showing the
  LCL's modal Abort/OK dialog, which otherwise hangs an unattended run.
  `--offline` skips the download to exercise the cache path; snapshot
  mode also writes `<file>_map.png` and `<file>_window.bmp` (the whole
  form via `GetFormImage`, a layout check - under GTK2 it even includes
  the GL areas). Things worth knowing:
  - **`lazbuild` does not notice a change to an `.lfm` alone**: the form
    resource is only rebuilt when its unit recompiles, so after editing
    just the `.lfm`, touch the `.pas` (or build with `-B`) - otherwise
    the old layout ships silently.
  - **FPC 3.2.2 + OpenSSL 3**: `opensslsockets`/`openssl.pas` in 3.2.2
    only try library suffixes up to `.1.1`, so on a system with only
    OpenSSL 3 (Ubuntu 24.04) every HTTPS request fails with "Could not
    initialize OpenSSL library". `openssl.DLLVersions` is a writable
    typed constant; `uWeatherData`'s initialization shifts it down and
    puts `.3` first (and second on macOS, where `openssl.pas` copies entry
    2 over entry 1). Needed by anything here that does HTTPS with FPC
    3.2.2. The same failure appears on Windows ("cannot open SSL
    library" at run time) because the unit only knows the OpenSSL
    1.0/1.1 DLL names, so `PreferOpenSSL3` there puts
    `libcrypto-3-x64.dll`/`libssl-3-x64.dll` into the first-tried
    `DLLUtilName`/`DLLSSLName` slots (writable typed constants) with the
    1.1 names left as fallback. The DLLs themselves are not in the repo
    (`demos/*/*.dll` is ignored): copy a pair beside the exe - Git for
    Windows ships them in `mingw64\bin` - or put them on PATH.
    Likewise the county map's netCDF reader: on Windows it looks for
    `netcdf.dll`, which `winget install Unidata.NetCDF` puts in
    `C:\Program Files\netCDF <version>\bin` together with its own
    dependencies (`hdf5.dll`, `hdf5_hl.dll`, `zlib1.dll`, `libcurl.dll`;
    the MSVC runtimes there are normally already on the system) - copy
    those five beside the exe, since that bin directory is not on PATH.
  - **FPC's `Format` has no `+` flag**: `'%+8.1f'` raises "Invalid
    argument index in format" at run time (it compiles). The signed
    anomalies go through a small `Signed()` helper instead.
  - **Build with `--ws=gtk2`**: this Lazarus's `lazbuild` now defaults to
    the GTK3 widgetset, under which `TOpenGLControl` draws nothing at all
    (the chart came out pure white, title and axes included) - every
    demo binary from before was GTK2. Under a Wayland session a GTK3
    build also opens as a native Wayland window. `lazbuild
    --lazarusdir=<path> --ws=gtk2 demos/CanterburyRain/CanterburyRain.lpi`.

- **`HealthSpend`** — identifiable public expenditure on health per head
  in the 12 UK regions (ITL1: nine English regions, Wales, Scotland,
  Northern Ireland), plain or weighted by regional GDP. One window, no
  tabs (so both GL controls always have a context): on the left
  `uRegionMap.TRegionMapView` - the regions filled with the colour of the
  current measure, a `TPaintBox` colour bar beside it and the selected
  region's figures for all five years in a memo beneath (click a region to
  select it; South East at start); on the right a `TVMPlot2D` bar chart of
  the regions, highest first, with the UK (dashed red) and England
  (dotted) figures as lines, over a memo ranking the regions on the
  current measure with the other measure's rank beside it. Along the top:
  a radio group for the measure, a financial-year drop-down (2021-22 to
  2025-26, opening on 2024-25) and Save chart / Save map buttons. Unlike
  `CanterburyRain` nothing is downloaded: every figure and boundary is
  compiled in (`healthdata.inc`, `regiondata.inc`). `README.md` in the
  folder has the sources and how to regenerate the includes. Requires
  `LazOpenGLContext` and `LCL`.
  - **The two measures** (`uHealthData.TMeasure`): `mPerHead` is the
    published GBP per head; `mGDP` - the reading taken of "weight by
    regional GDP" - is that figure as a percentage of the region's GDP per
    head, i.e. what is spent on health in the region against what the
    region produces. It reverses the ranking: in 2024-25 London is top per
    head (4,195 against a UK 3,488) and bottom on GDP (5.81 %), the North
    East third per head and top on GDP (12.37 %); the South East is last
    or next to last on both. A financial year is paired with the calendar
    year it starts in (2024-25 with GDP 2024). Regional GDP for 2025 is
    not out, so `GDPYear[4] = 0` and asking for the GDP measure in 2025-26
    falls back to 2024-25 with a note in the status label
    (`MeasureAvailable`). The UK row uses "UK less Extra-Regio" GDP per
    head so it is on the regions' footing.
  - **Data**: HM Treasury *Country and Regional Analysis 2026* (November
    2026) Table A.15 column "7. Health" (per head) and Table A.11 (GBP
    million); ONS *Regional gross domestic product: all ITL regions*
    (September 2026) Tables 5-7; ONS ITL1 (January 2025) BUC boundaries
    fetched from the Open Geography ArcGIS service in BNG (`outSR=27700`),
    with Ireland/Man copied from `CanterburyRain`'s `countydata.inc`. All
    OGL. `make_data.pl` writes both includes - **Perl, not Python**, since
    the Windows machine this was written on has no working Python and Git
    for Windows ships perl with `JSON::PP`; the `.xlsx` sheets were dumped
    to TSV with a throwaway perl script over the unzipped workbook XML
    (not kept - the README gives the TSV layout the generator expects).
    The script also simplifies the boundaries (Douglas-Peucker 300 m,
    islands under 3 km2 dropped; 36,000 points to 12,440, Scotland's 495
    rings to 75).
  - **`uRegionMap.pas`** is `CanterburyRain`'s `uCountyMap.pas` cut down:
    same stencil-buffer even-odd fill (`StencilBits := 8`), same
    `RenderScene`/`SaveToPNG` split, one sequential YlGnBu ramp
    (`RegionColour`), no place dot, plus `RegionAt` for the click.
  - **Bars in the map's colours**: `TVMPlot2D` has one colour per series,
    so each region is its own bar series (0..11), zero everywhere except
    at its own position - a zero bar lies on the axis and is invisible -
    with unnamed series staying out of the legend; the UK and England
    lines are series 12 and 13 (14 of the 16 slots). `ClearSeries`, then
    `SetData`, then `SetSeriesBar` per series on every redraw, since the
    colours follow the values. The selected region's tick label is in
    square brackets (the component cannot highlight one bar).
  - **`--snapshot=<file.png>`** saves, for both measures, the chart
    (`<file>.png`, `<file>_gdp.png`) and map (`..._map.png`), writes both
    tables and the region memo to `<file>.txt` and standard output, saves
    the window as `<file>_window.bmp` (on Windows the GL areas come out
    blank in it - a layout check only) and exits; `--year=` and
    `--region=` set the start. The `WriteLn`s are inside `try`/`except`
    and the `.txt` is always written, in case the program is ever built
    as a GUI-subsystem executable with no standard output. Checked
    against the source tables by eye from that output.
  - **County view** (added afterwards; "Areas: Counties (England)" radio
    group, `--counties`, `--county=`): the Treasury's CRA has nothing
    below the 12 regions, so - the user's choice of three options - this
    view shows a different figure, NHS England's 2025/26 allocations to
    the 42 integrated care boards per registered head (`uICBData.pas`,
    `icbdata.inc`): core + specialised + primary medical + other primary
    care + running costs, spread over the 153 English counties and
    unitary authorities. A county takes its ICB's figure; the ten
    divided between ICBs take the mean weighted by residents (district
    populations, a split district shared by LSOA count from the ONS
    LSOA-ICB-LAD lookup). The GDP measure divides by the county's own GDP
    per head (ONS local authority GDP 2024, summed over districts) -
    workplace GDP over resident population, so central London is tiny
    (Westminster 0.46 %). Not comparable with the regional view (budget
    not outturn, NHS England commissioning only, registered not
    resident): England 2,510 against the CRA's 3,665. Scotland, Wales and
    Northern Ireland are grey. `make_county_data.pl` writes `icbdata.inc`
    and `countygeo.inc` (the latter copied out of `CanterburyRain`'s
    `countydata.inc`). `TRegionMapView` now takes either boundary set
    through a `TMapGeometry` record of pointers into the constant arrays
    (`Geometry := mgRegions / mgCounties`; same extent for both, regions
    outlined over the counties). The 153-bar chart cannot give each bar
    its own series (16 slots), so bars are sorted into 12 colour-class
    series, the selected county is a red bar series of its own named in
    the legend, and ticks are ranks. Perl gotcha in the generator: a
    helper `sub q` is shadowed by the `q()` quote operator - `q($x)`
    compiles and returns the literal text `$x`.
  - **Core / specialised / primary care** (county view only, the "Show"
    drop-down, `uICBData.TAllocPart`): core = core services total + the
    running cost allowance, specialised = specialised services, primary =
    primary medical care + pharmacy/ophthalmic/dental; England 1,961 +
    249 + 300 = 2,510 GBP per head. "Total (by service)" is a stacked bar
    chart: `TVMPlot2D` draws every bar from y = 0 in series order, so a
    stack is three overlapping series - total first, then core +
    specialised, then core - with three more in stronger colours for the
    selected county alone. A single part uses the colour-binned chart.
    Three things learnt: (1) series styles outlive `ClearSeries` - a slot
    that was a bar series or had a name keeps both, which drew the UK
    average as full-height red bars after a visit to the county view, so
    `ResetSeries` puts every slot back to an unnamed line before each
    chart; (2) the legend sits inside the plot area and there is no way to
    set the Y range, so an unnamed series with `plsNone` and no marker at
    1.2-1.4 x the tallest bar makes headroom for it; (3) the workbook's
    England total for other primary care includes 61 GBP million held by
    NHS England's regional teams (rows coded Y56..Y63, not Q..), so the
    England figures are the sum of the 42 ICBs (160,241 GBP million, not
    160,302). A local variable named `Top` in a form method is a
    duplicate identifier (the form's own `Top`).

### `Graphs/`

**Every OpenGL view descends from `TVMGLControl` (`Graphs/uVMGLControl.pas`),
not `TOpenGLControl`** (2026-12-25): the five `TVMPlot*` controls and the
demos' `TCountyMapView`, `TUKMapView`, `TKentMapView`, `TMRIView`,
`TRFCoilView`. Do the same for any new one. It works round a leak in the
LCL's Cocoa widgetset: a paint message without a DC goes `PaintHandler` ->
`BeginPaint` -> `GetDC`, which for an OpenGL view creates a new
`TCocoaContext` (plus default brush and region, ~230 bytes), and Cocoa's
`EndPaint` (the base one, returning 1) never calls `ReleaseDC`. One leak
per repaint, so rotating a plot by dragging left thousands of blocks in
heaptrc's exit dump (reported on `3DChebBVP`). `TVMGLControl.WMPaint`
takes the DC itself with `GetDC`, passes it down so `BeginPaint` is
skipped, and frees it with `ReleaseDC`; GL rendering never uses that DC.
Found by symbolising heaptrc's traces with `atos` (the slide from a
function address the program printed); a scripted session on
`3DChebBVP` went from 71 unfreed blocks to the 2 size-0 ones every newVM
program shows. Cocoa only; other widgetsets call straight through.
`healthKent.lpi` gained `../../Graphs` on its unit path for it, and the
package lists the unit.

Two standalone Lazarus GUI projects (same shape as `demos/` - own
`.lpi`/`.lpr`/form unit/`.lfm`, built against the top-level units in place
via `OtherUnitFiles=../..`) demonstrating OpenGL-rendered 2D/3D graphs of
real (`TVMobj`) vectors and matrices, as opposed to `demos/FunctionPlot`'s
`TAChart`-based 2D line plot. Build with `lazbuild --lazarusdir=<path>
Graphs/<Name>/<Name>.lpi`, same as `demos/`. Both require the
`LazOpenGLContext` package (not `TAChartLazarusPkg`) and `LCL`, and both
`uses ... GL, ... OpenGLContext` (`Plot3D` additionally `uses GLU` for
`gluPerspective`) - FPC's own bundled OpenGL 1.x bindings plus the LCL's
`TOpenGLControl`, which creates/manages the GL context the same way
`TChart` manages its own drawing surface. `lib/` output is covered by the
top-level `.gitignore`'s unscoped `lib/` pattern; the extensionless Linux
binaries (`Graphs/Plot2D/Plot2D`, `Graphs/Plot3D/Plot3D`) needed their own
`Graphs/*/[A-Za-z]*` rule, mirroring the one `demos/*/` already has (the
unscoped `*.exe` rule alone only catches Windows builds).

`Plot2D`'s rendering logic no longer lives in the demo itself - it's a
standalone, reusable component (`uVMPlot2D.pas`, top level of `Graphs/`,
alongside `OpenGLAdapter.pas`) that any form can drop in; see the dedicated
`Graphs/uVMPlot2D.pas` section below. `Plot3D` has not been componentised
the same way and still keeps its rendering code directly in its form unit.

`OpenGLAdapter.pas` (top level of `Graphs/`, not part of either project) is
**not used by either demo** and can't currently be built into anything:
despite the filename, it's actually `GLS.OpenGLAdapter.pas` from the
GLScene engine, and it `uses` six further GLScene units (`Stage.Defines.inc`,
`Stage.OpenGLTokens`, `Stage.Strings`, `Stage.Logger`,
`Stage.VectorGeometry`, `Stage.VectorTypes`) that aren't present anywhere
in this repo, plus Delphi-only namespaced units (`Winapi.OpenGL`,
`Winapi.Windows`) that don't exist in Free Pascal at all - pulling in the
rest of GLScene just to compile this one adapter file would be a large,
fragile undertaking for no benefit over the units FPC/Lazarus already
ship. Both demos use FPC's native `GL`/`GLU` units and the LCL's
`TOpenGLControl` instead (confirmed present in this Lazarus install:
`fpc/3.2.2/units/x86_64-win64/opengl/{gl,glu}.ppu`,
`lazarus/components/opengl/`) - the standard, well-supported path for
OpenGL in Lazarus, requiring no GLScene dependency at all. Leave
`OpenGLAdapter.pas` alone rather than trying to wire it in.

- **`Plot2D`** — demonstrates `uVMPlot2D.pas`'s `TVMPlot2D` component (see
  the dedicated section below) with four plots, each a `TVMPlot2D`
  created and `Parent`ed in code (the form's `.lfm` holds no controls at
  all): **lines** on the top half - `y = exp(-0.1*x^2) * sin(3*x)` (same
  base function as `demos/FunctionPlot`) solid red and its cosine-phase
  sibling dashed blue; **bars** bottom left - a histogram of 2000 N(0,1)
  samples (`Math.RandG`) in 24 bins over [-4, 4] via `SetSeriesBar` +
  `SetData` on the bin centres, with the expected count per bin
  (`N * binwidth * pdf(x)`) as a red curve added point by point with
  `PlotXY` on its own 200-point grid, so the plot shows both ways of
  getting data in; **whiskers** bottom right - a box plot of 8 groups of
  40 samples with drifting centre and growing spread (box = quartiles by
  linear interpolation, R type 7; whiskers = min/max; medians as a line
  with diamond markers via `SetData`, then `SetWhiskerData` for series 1;
  groups labelled with `SetXTickLabels`; legend `lcBottomLeft`, the only
  clear corner). `RandSeed` is fixed, so every run draws the same
  samples. **Polygraph** top right (the lines plot is now top left): an
  invented anaesthetic record using the TPolygraf features - heart rate
  (a `NewLine`/`NewPoint` line) and `PlotPressure` symbols every five
  minutes on a left axis fixed at 0 to 200, end-tidal sevoflurane and CO2
  on a second axis (`pyaY2`, `SetY2Axis(0, 10, 2)`), time in seconds
  shown as h:min on an X axis fixed at 30 minutes. 40 minutes are drawn
  at start-up, so the record has already passed the end of the axis, and
  a `TTimer` then adds 20 s of record every 250 ms; a radio group under
  the plot sets `XScrollMode` (lengthen, next page, sweep again).
  `FormResize` gives each plot a quarter of the form. `--snapshot=<prefix>`
  saves `<prefix>_lines/_bars/_whiskers/_polygraph.png` via `SaveToPNG`
  and exits (the timer does not run then); `--scroll=0|1|2` picks the
  scroll mode at the start.
### `Graphs/uVMPlot2D.pas` (`TVMPlot2D` component)

A reusable `TOpenGLControl`-descended LCL component - not tied to the
`Plot2D` demo - that plots up to `VMPlotMaxSeries` (16 - raised from 10 for `demos/JetVent`, whose six
cannulae x calculated/measured make 12; the ten-colour default palette
wraps with `i mod 10` for slots 10..15, so a caller with that many
series should style them explicitly, as JetVent does) series, each its
own `x`/`y` pair, generalising what used to be `Plot2D`'s single-series,
hand-rolled-per-form OpenGL code (see git history of `uplot2dmain.pas`
for the original version this was lifted from) into something any form
in this repo (or a future one) can drop in and reuse. Like the rest of
`Graphs/`, it requires the `LazOpenGLContext` package and `uses GL,
OpenGLContext`. Internally, `FXData`/`FYData` are both
`array[0..VMPlotMaxSeries-1] of TVMPlotSeriesData` - i.e. every series
has always stored its own `X` array, even though `SetData` (below) makes
those all identical copies of one shared `X` for callers who don't need
per-series grids.

- **Data, bulk**: `procedure SetData(const X: TVMobj; const YSeries:
  array of TVMobj)` - a single call takes `X` plus an open array of 1..10
  `Y` vectors (asserted; `TVMPlot2D.SetData` rejects 0 or >10), all
  sharing that one `X`. Each vector may be row `(1,N)` or column `(N,1)`
  shaped, per newVM's usual convention. `TVMobj` is a record, not a
  class, so it can't be a published/streamable property (Delphi/Lazarus
  property streaming only supports simple types, sets, classes, and
  interfaces) - data assignment is necessarily a method call, not
  something editable in the Object Inspector. Replaces every series
  passed in wholesale - `FXData[iser] := Copy(XVals, 0, N)` (its own copy
  of `X`, not a shared reference) and a fresh `FYData[iser]`, discarding
  whatever was there before, marking `FUserDataStarted` (see `PlotXY`).
- **`ClearSeries`** empties every series and resets the count. Needed
  because `SetData` deliberately never shrinks the series count (a
  high-water mark, so a `SetData` for series 0 can't un-render a series
  `PlotXY` filled) - correct for mixing the two, wrong for a caller that
  re-plots a varying number of series wholesale: `demos/JetVent` going
  from two series to one left slot 1's old flow line on screen until
  `Replot` called this first. `EnsureUserDataStarted`'s first-call clear
  of the placeholder data is the same routine.
- **Data, incremental**: `procedure PlotXY(X, Y: Double; PlotLine:
  Integer)` appends one `(X,Y)` point to series `PlotLine`, extending it
  by one - for building a series up over time (streaming/interactive
  data) rather than from a pre-built `TVMobj` vector. Since every series
  already stores its own `X` internally, appending to one `PlotLine`
  never touches any other series, and different series can have
  completely different point counts and grids - e.g. a coarse discrete
  series and a fine interpolated one plotted together, which `SetData`
  alone can't do (its `X` is shared across the whole call). The one
  wrinkle: a fresh component's series 0/1 already hold the constructor's
  own placeholder demo data (see "Default demo data" below) - without
  special-casing that, a caller's first-ever `PlotXY` call on a new
  component would silently append onto the tail of that demo data rather
  than starting the caller's own series from scratch. `FUserDataStarted`
  (`False` only until a real caller's first `SetData`/`PlotXY` call - the
  constructor's own default-demo `SetData` call explicitly resets it to
  `False` again immediately after, since that call doesn't count) is the
  fix: `PlotXY`'s first real invocation clears every series before
  appending its own point, exactly once.
- Both recompute the combined bounding box (every series' `X` and `Y`
  alike) plus tick positions from scratch on every call - factored into
  the shared private `RecomputeBounds` - so the auto-fit `glOrtho`
  projection and axis labels always cover whichever series are currently
  plotted, whichever of the two methods populated them. Fine for
  interactive/streaming `PlotXY` use at a reasonable point rate, but each
  call is `O(total points across every series)`, not optimised for very
  high-frequency appends against an already-large series.
- **Per-series style**: `LineColor`/`LineWidth`/`LineStyle`
  (`plsSolid`/`plsDash`/`plsDot`/`plsNone`, drawn via `GL_LINE_STIPPLE` -
  the only way to get non-solid `GL_LINE_STRIP` rendering in fixed-function
  OpenGL 1.x; `plsSolid` explicitly disables stippling rather than using an
  all-ones pattern, since a stipple factor can still subtly affect
  anti-aliased line rendering on some drivers; `plsNone` skips the line
  strip entirely, both in `Paint` and in `DrawLegend`'s swatch) plus
  `MarkerShape`/`MarkerSize` (see below) live on `TVMPlotSeriesStyle`
  (a `TCollectionItem`), collected in the published `Series:
  TVMPlotSeriesStyles` property (a `TOwnedCollection`) - editable per-slot
  in the Object Inspector at design time regardless of whether data has
  been assigned yet. The constructor pre-populates all 10 slots with a
  fixed "tab10"-style categorical default palette
  (`DefaultPaletteR`/`G`/`B`), so multiple series are already
  distinguishable even if the caller never touches styling. For runtime
  code, `procedure SetSeriesStyle(Index: Integer; AColor: TColor;
  ALineWidth: Single; AStyle: TVMPlotLineStyle; const AName: string = '';
  AMarkerShape: TVMPlotMarkerShape = pmsNone; AMarkerSize: Single = 6.0)`
  is a one-call convenience wrapper over setting the `TVMPlotSeriesStyle`
  properties individually - the two marker parameters are trailing/
  optional specifically so every pre-existing call site (across all the
  demos) keeps compiling unchanged. `TVMPlotSeriesStyles.Update` (the
  standard `TCollection`/`TOwnedCollection` change-notification hook)
  calls back into the owning `TVMPlot2D.Invalidate` whenever any series
  property changes, so edits - whether from the Object Inspector or from
  `SetSeriesStyle` - repaint immediately without the caller needing to
  call `Invalidate` themselves.
- **Point markers**: `MarkerShape` (`pmsNone`/`pmsSquare`/`pmsDiamond`/
  `pmsCircle`, default `pmsNone` - markers are strictly opt-in, so no
  existing series' appearance changes) and `MarkerSize` (pixels, constant
  regardless of the data-space zoom/aspect ratio, the same convention
  `LineWidth`'s `glLineWidth` already uses) draw a glyph at every data
  vertex, filled with the series' own `LineColor` and outlined in a fixed
  thin black line - `DrawMarker` draws one glyph (two `glBegin`/`glEnd`
  passes, fill then outline, since a single filled OpenGL 1.x primitive
  can't carry a differently-coloured edge), `DrawMarkers` calls it once
  per vertex for every series with a shape set. Markers are independent
  of `LineStyle`: a series can show a line, markers, or both together;
  `LineStyle=plsNone` with a `MarkerShape` set gives a points-only series
  (e.g. a discrete/collocation series plotted point-by-point, as distinct
  from a smooth interpolated one drawn as a line) - the original
  motivating case (`demos/Chebyshev/ChebBVP_FPC`'s raw N+1-point
  collocation solution `V`, currently *not* plotted at all - see that
  demo's own header comment) still can't combine with the fine
  interpolated curve in one `SetData` call even with markers available,
  since `SetData` requires one shared `X` across every series and `V`
  lives on a different, coarser grid than the interpolated curve's
  display grid. Drawn in pass 2 (pixel space), not pass 1's data-space
  `glOrtho`, precisely so `MarkerSize` stays a constant pixel size - the
  same reason tick labels are pixel-space chrome rather than data-space
  text; `DrawMarkers`' `PX`/`PY` reuse the exact linear-map formula
  `Paint`'s own tick-mark loop already uses to go from a data value to a
  pixel position. `DrawLegend` draws a matching marker glyph (capped to
  the row height) beside each named series' line swatch, in its own pass
  after the swatches (`DrawMarker` sets its own colours per call, so
  interleaving it into the swatch loop would mean re-establishing
  `ApplyLineStyle`'s state after every marker).
- **Titles**: `Title`/`XAxisTitle`/`YAxisTitle` are plain published
  `string` properties (unlike series data, ordinary types stream and
  edit fine).
- **Text rendering, layout, and everything else** (the GL-texture-cached
  title/axis-title/tick-label approach, the two-pass data-space-then-
  pixel-space paint handler, `ComputeTicks`/`NiceNum` for "nice"
  round-number tick values) is unchanged from the original single-series
  `Plot2D` demo code - see the TEXT RENDERING/LAYOUT notes in
  `uVMPlot2D.pas`'s header comment for the full rationale, not repeated
  here. Two things *did* need to change versus that original one-shot-demo
  code, since a reusable component can have its data/titles changed
  arbitrarily many times over its life rather than being set once in
  `FormCreate`: text textures are rebuilt (`BuildTextures`, called lazily
  from `Paint`) whenever `InvalidateTextures` marks them stale (on any
  `SetData` or title-property change), and the old GL textures are
  explicitly deleted first (`FreeAllTextures`, called from both
  `BuildTextures` and `Destroy`) rather than only ever allocated once, to
  avoid leaking a texture per change over the component's lifetime.
- Overrides `Paint` (not `OnPaint`) and `Resize` directly rather than
  wiring the `.lfm`-based `OnPaint`/`OnResize` event pattern the original
  demo used, since a genuinely reusable component shouldn't require its
  *user* to hook up paint/resize events by hand for it to work - it just
  needs `Parent`/`Align` set and `SetData` called. `RegisterComponents`
  is wired up via a `Register` procedure, picked up by the `newVMGraphs`
  design-time package (see below) for IDE component-palette installation;
  it also still works exactly as `Plot2D`'s demo form uses it, with no
  package involved at all - `TVMPlot2D.Create(Owner)` plus `Parent :=
  SomeForm` in code.
- One naming gotcha hit while writing this: a local variable in
  `CreateTextTexture` was originally named `RGBA` (matching the original
  demo code's variable name for its pixel buffer), which collides with
  `TCustomOpenGLControl`'s own inherited `RGBA` property - FPC treats this
  as a hard "duplicate identifier" compile error inside a method of a
  descendant class, not a shadowing warning, because inherited class
  members are in scope alongside locals there. Renamed to `TexPixels`.
  Worth checking for if a future edit reintroduces a local/field named
  after any `TCustomOpenGLControl` property (`RGBA`, `AlphaBits`,
  `DepthBits`, etc.).
- **Bar series** (added for `demos/CanterburyRain`): `TVMPlotSeriesStyle.
  PlotType` (`pstLine`, the default - nothing existing changes - or
  `pstBar`) and `BarWidth` (fraction of the series' smallest X spacing,
  default 0.8, clamped 0.05..1), plus the `SetSeriesBar(Index, Color,
  Name, BarWidth)` convenience. `DrawBars` runs in pass 1 right after
  `DrawAxes`, before any line strip, so lines and markers sit on top:
  one filled `GL_QUADS` per point from y = 0 in the series' `LineColor`,
  then a 1 px black `GL_LINE_LOOP` outline. `BarHalfWidth` finds the
  smallest X spacing pairwise for up to 2000 points (so unsorted X works)
  and by consecutive differences beyond. `RecomputeBounds` widens X by
  half a bar each side and always includes y = 0 for a bar series; when
  every value is >= 0 the Y axis starts exactly at 0 (no margin below)
  and the X margin drops to 2%. Bar series are skipped by the line-strip
  loop, `DrawMarkers` and the legend's line/marker swatches - the legend
  draws a small filled, outlined block instead. Several bar series simply
  overlap in series order (no grouping). Because `PlotType`/`BarWidth`
  affect the bounds, `TVMPlotSeriesStyles.Update` now also calls
  `RecomputeBounds` when there is data.
- **Whisker series**: `SetWhiskerData(Index, X, Lo, BoxLo, BoxHi, Hi)`
  stores the four values per point in `FWLo`/`FWBoxLo`/`FWBoxHi`/`FWHi`
  (`FYData` gets the box midpoints) and sets the series' `PlotType` to
  `pstWhisker` (through the field, so the style collection's `Update`
  does not refit the bounds before the data is in). `DrawWhiskers` runs
  after `DrawBars`, before the line strips: a `LineColor` box from BoxLo
  to BoxHi, `BarWidth` x the smallest X spacing wide, black outline,
  1.5 px black whiskers to Lo and Hi with caps half the box width.
  `RecomputeBounds` covers Lo..Hi and half a box beyond the outer X but,
  unlike bars, does not force y = 0. `SetData` only ever fills series
  0..n-1 and now clears the whisker arrays of any series it overwrites,
  so the whisker series goes after the line series; line-only paths
  (line strips, `DrawMarkers`, legend markers) test `PlotType = pstLine`,
  and the legend draws a small box with whiskers for it.
- **Dash length and legend swatch**: `plsDash` is `glLineStipple(2, $00FF)`
  - 16 px on, 16 px off - and the legend's line swatch (`SwatchW`) is
  40 px. It was factor 3 (24 on, 24 off) with a 26 px swatch, which never
  reached a gap, so every dashed series looked solid in the legend.
  Changed for the temperature tab's dashed 1991-2020 lines; it shortens
  the dashes in every demo's dashed series and widens every legend
  slightly.
- **`LegendCorner`** (`lcTopRight` default, `lcTopLeft`, `lcBottomRight`,
  `lcBottomLeft`): which corner of the plot rectangle the legend panel
  sits in, for when the data crowds the default one.
- **Category X labels**: `SetXTickLabels(Positions, Labels)` replaces the
  automatic numeric X ticks with the given labelled positions (copied
  into `FXTicks` by `RecomputeBounds`, labels used by `BuildTextures`)
  until `ClearXTickLabels`; while set, `DrawAxes` also skips the x = 0
  gridline, which on a category axis would cut through the first bar.
- **Labelled X bands** (added 2026-10-11 for BioSpectra's EEG bands):
  `AddXBand(X0, X1, Color, Caption)` / `ClearXBands`. Each band draws a
  faint tint (alpha 40/255) across the full plot height in pass 1, before
  `DrawAxes`, so it sits under the gridlines and data. It also draws a solid
  bar (alpha 220) along the top edge in pass 2, in pixel space so its
  height is constant, with `Caption` in bold, centred, and dropped when the
  bar is too narrow. Bands are clipped to the visible X range and don't
  move the bounds. A top-corner legend moves down by the bar height
  (`FBandBarH`). Text is black, as every label here, so light colours
  read best. A local named `Top` in a method of this class is a
  duplicate identifier, like `RGBA`.
- **Labelled X markers** (added 2026-10-13 for BioSpectra's SEF95):
  `AddXMarker(X, Color, Caption)` / `ClearXMarkers`. Each marker is a
  1.5 px dashed vertical line (stipple `$0F0F`, finer than `plsDash`) from
  the X axis up to the band bars. Its bold caption sits just under the bars
  on a white panel. `DrawXMarkers` draws them in pass 2, after
  `DrawXBandBars` (it needs the bar height) and before the legend. The
  caption goes on the side of the line away from a top-right legend, which
  otherwise covered it at SEF95 = 23 Hz, and switches sides at the plot
  edge. Markers outside the visible X range aren't drawn and don't move
  the bounds. BioSpectra computes SEF95 (`SpectralEdge`) over 0.5-30 Hz of
  the linear PSD, interpolating within the crossing bin, and marks it on
  the EEG tab's spectrum and the anaesthesia tab's spectrum.
- **Left margin grows with the Y tick labels** (same date): it is
  `Max(65, 8 + widest Y tick label + 4 + Y title height + 4)`, with the
  rotated Y title placed just left of the labels. With the old fixed
  65 px, a linear PSD's `0.0012`-style ticks ran into the Y axis title.
  Plots with narrow ticks are unchanged.
- **`SaveToPNG(FileName)`**: `Paint` is now `MakeCurrent` + `RenderScene`
  (everything it used to draw) + `SwapBuffers`; `SaveToPNG` calls
  `RenderScene` and reads the back buffer with `glReadPixels` before any
  swap (rows flipped, written with `FPWritePNG`), so it does not depend on
  the window being visible or on the desktop allowing screen capture.
  Needs a GL context, i.e. the control shown at least once.
- **Polygraph features** (added for anaesthesia-sims'
  `Anaesthetics/PKPD_RLS`, reproducing the Delphi `TPolygraf` component;
  all opt-in, nothing existing changes): a second Y axis on the right
  (`TVMPlotSeriesStyle.Axis = pyaY2`, `Y2AxisTitle`; drawn only when a
  series or `SetY2Axis` uses it, in a second line pass with its own
  projection); fixed ranges `SetXAxis/SetY1Axis/SetY2Axis(Min, Max,
  Interval)` with `AutoXAxis/AutoY1Axis/AutoY2Axis` to go back, lines
  clamped to a fixed Y range as TPolygraf does; `XAxisFormat` (`pxfHMS`,
  `pxfHM`, `pxfMS`, ... with X in seconds); `XScrollMode` for `PlotXY`/
  `NewPoint` running past a fixed X axis (`psmInfinite` lengthens it,
  `psmFinite` moves on a page, `psmRepeat` starts the sweep again);
  `ZeroXAxis`/`ZeroY1Axis` (tick labels on the zero lines) and
  `ShowXAxis`/`ShowY1Axis`/`ShowY2Axis`; TPolygraf's own calls
  `NewLine`/`NewPoint`/`DeleteLine`/`ResetXAxis`; and `PlotPressure`
  (systolic v, diastolic ^, mean x, pulse dot, CVP circled x, optional
  dotted guide line) with `ClearPressures`. Checked by screenshot from
  PKPD_RLS's `--snapshot` and from the Plot2D demo's fourth plot, in all
  three scroll modes; the pressure symbols move with the lines when the
  axis pages or sweeps.
- **Features taken from the demos** (added 2026-12-22, after a survey of
  every program using the component in this repository and
  anaesthesia-sims; all opt-in, the existing demos draw as before and
  were not rewritten to use them). `VMPlotMaxSeries` is now 32.
  - `Reset` (data, bands, markers, lines, labels, fills, tick labels,
    pressures, styles, axes; titles stay) and `ResetStyles`: styles
    outlive `ClearSeries`.
  - `Series[i].Visible` (hidden and out of the fit), `ShowInLegend`,
    and `ShowLegend`.
  - Reference lines without a series slot: `AddYMarker(Y, ..)`,
    `AddLine(X0, Y0, X1, Y1, .., Arrow)`, and an `AddXMarker` overload
    with a line style and width. Y markers and lines count in the fit;
    X markers do not. `AddLabel(X, Y, Text, Colour, Align)`.
    `AddFillBetween(A, B, Colour, Opacity)` shades between two series.
  - Range: `YHeadroom` (fraction added above, for the legend),
    `IncludeX`/`IncludeY1`, `ClipData` (cut off at a fixed Y axis in
    place of held on it), `EqualAspect` (same scale on X and Y1; needs
    the plot rectangle, so it takes effect at the first paint).
  - `XLog`/`Y1Log`: line series, markers, bands, reference lines and
    labels; values <= 0 left out. Bars, whiskers, pressure symbols and
    Y2 are not transformed. `FXMin`.. hold log10 values then
    (`MapX`/`MapY` do the mapping).
  - NaN in X or Y breaks a line and is left out of the fit and markers.
    Before this a NaN went into the bounds.
  - `pstStep` (staircase). Bars: `SetBarColors` (a colour a bar),
    `BarMode` `pbmStacked`/`pbmGrouped`, `SetHistogram`. All bar
    rectangles come from `BarRect`.
  - Cursor: `ShowCursor`, `CursorX`, `ShowCursorValues` (a dot on each
    line series and a readout), `CursorMouse` (drag), `OnCursorChange`.
    Mouse: `OnPlotClick`, `OnPlotMouseMove`, `PixelToData`,
    `DataToPixel`, `BarAt`, `ValueAt`.
  - `BeginUpdate`/`EndUpdate` put off the refit during many `PlotXY`s.
    `VMPlotPaletteColor`, `VMPlotBlendColor`.
  - **A plot holding only bars was not fitted** in the first version
    (the "nothing to fit" exit came before the bar loop); found from
    the demo's pictures.
  - Not done: linked X axes or a container for several plots, contours,
    decimation, a Y tick-label hook, saving a plot that has never been
    shown.
  - Checked by `Graphs/Plot2D`'s second tab (eight plots, `--snapshot`
    saves `_f1`..`_f8.png`), all viewed; the first tab's four and
    HealthSpend's county chart unchanged by eye. The 20 newVM projects
    using the component rebuild (Windows). Mouse dragging and clicking
    were not tried by hand. The anaesthesia-sims projects build against
    their submodule copy and were not rebuilt. IDE rebuilt on Windows
    (`lazbuild --build-ide=`) and it starts.
- **Default demo data**: the constructor populates the same
  `exp(-0.1x^2).{sin(3x),cos(3x)}` example `Plot2D`'s demo form builds in
  `FormCreate`, calling `SetData`/`SetSeriesStyle` itself, so a
  freshly-dropped component already shows a representative plot rather
  than a blank white rectangle - both in the Form Designer at design time
  and at runtime before any real `SetData` call (a caller's own `SetData`,
  as the demo's `FormCreate` still does, simply replaces it). Built via a
  plain per-element loop and scalar `Math.Sin`/`Cos`/`Exp`, **not** the
  demo's own `linspace`/elementwise-VML/operator-overload version (which
  calls into MKL/IPP) - see "Design-time rendering" below for why.
- **Design-time rendering** (applies to `TVMPlot3D` too, see below): two
  separate problems surfaced when first testing "drop the component in the
  IDE and see the default plot live", both found by comparing why
  `TVMPlot3D` (which never calls MKL/IPP for its default data - see its
  own section below) behaved differently from `TVMPlot2D` (which
  originally did):
  1. Calling into MKL/IPP (`linspace`, elementwise VML `Exp`/`Sin`/`Cos`,
     the `cblas`-backed operator overloads) from a constructor that also
     runs *inside the Lazarus IDE's own process* - true for any
     `RunAndDesignTime` package's components, since they're statically
     linked into the IDE binary (see `newvmgraphs.lpk` below) - crashed
     the IDE with an access violation the moment a `TVMPlot2D` was dropped
     from the palette, even though the exact same MKL calls work fine in
     the standalone `Plot2D.exe` demo. Root cause not pinned down further
     (never got past "MKL/IPP calls are unsafe from inside this
     particular host process"); the fix was to stop making those calls in
     the constructor at all, converging on the same MKL/IPP-free
     plain-loop approach `TVMPlot3D.BuildDefaultDemoMatrix` already used
     (for an unrelated reason) - not just a workaround, since it's a
     strictly simpler/safer implementation with identical numeric output.
  2. Separately, `TCustomOpenGLControl` (`LazOpenGLContext`,
     `openglcontext.pas`) deliberately skips real GL rendering under
     `csDesigning` unless `ocoRenderAtDesignTime` is set in its `Options`
     property (`TCustomOpenGLControl.IsOpenGLRenderAllowed`) - without
     this, `TVMPlot3D` dropped onto a form with no crash, `SetData`
     completed and `FHasData` was `True`, yet the Form Designer still
     showed nothing (confirmed via testing: it *did* render correctly at
     runtime, and resizing/reselecting the design-time control made no
     difference - ruling out a simple missed-repaint theory). Fixed by
     setting `Options := Options + [ocoRenderAtDesignTime];` early in each
     component's constructor.
  Both fixes are required together for the Form Designer preview to work
  at all; either alone leaves one of the two components broken (crash, or
  silently blank).
- **Palette icon**: a 24x24 PNG (`Graphs/TVMPlot2D.png` - a small red
  decaying-sine curve over grey axes) compiled to a Lazarus resource
  include via `lazres` (`C:\Lazarus\tools\lazres.exe` on this machine):
  `lazres uvmplot2d_icon.lrs "TVMPlot2D.png=TVMPlot2D"` - the explicit
  `=TVMPlot2D` resource name (matching the class name exactly, `T`
  included) is required since `lazres`'s default (derived from the input
  filename) would otherwise be case-sensitive-fragile. The generated
  `uvmplot2d_icon.lrs` is a *text* `LazarusResources.Add('TVMPlot2D',
  'PNG', [...])` call (not a compiled binary resource), pulled in via
  `{$I uvmplot2d_icon.lrs}` right before `RegisterComponents` inside
  `Register` - this exact pattern (name/placement) was confirmed against
  Lazarus's own bundled `components/anchordocking/anchordockpanel.pas`
  before writing it here. Requires `LResources` in the `uses` clause (the
  global `LazarusResources.Add` the generated file calls into) - omitted
  at first, which fails to compile with "Identifier not found
  'LazarusResources'". The source `.png` is kept in the repo alongside the
  generated `.lrs` so the icon can be regenerated/edited later without
  needing to reverse-engineer the resource file.

### `Graphs/uVMSpeech.pas` (`TVMSpeech` text-to-speech component)

A non-visual `TComponent` (not a control) wrapping Windows SAPI 5, in
the `newVMGraphs` package alongside the plot components, with the
synthesised audio exposed as a newVM `TVMobj` - the point being that
speech produced by the OS engine can then be plotted, transformed and
analysed with the rest of the library. `Speak(Text)` says the text
through the default device, blocking or with `Async` (SAPI's own
asynchronous flag, no thread of ours); `Stop` purges; `Synthesize(Text)`
renders silently to an `SpMemoryStream` and decodes it into
`Waveform` (a `(1, N)` `TVMobj` in [-1, 1]) with `SampleRate`;
`SaveToWav` writes that out; `Voices`/`Voice`/`Rate`/`Volume` are SAPI's
own. Things worth knowing:

- **Late-bound COM**, via `ComObj`'s `CreateOleObject` and Variant
  dispatch on `SAPI.SpVoice`/`SpMemoryStream`/`SpAudioFormat` - no
  imported type library, so no 100 KB `sapi_tlb.pas` and no dependence
  on the type library being registered. Two FPC gotchas: `Type` is a
  reserved word, so the dispatch property is spelt `Fmt.&Type`; and a
  `{$IFDEF` mentioned inside a `{ }` comment opens a nested comment
  level and breaks the parse (the same trap `newvmconfigure.lpr`'s
  comment-writing hit).
- **Capturing audio**: set `AudioOutputStream` to a memory stream with
  a 16 kHz 16-bit mono `Format`, `Speak` synchronously, then `GetData`
  returns raw PCM as a Variant byte array (no WAV header - the format
  lives in the stream's `Format` object), read through `VarArrayLock`
  as little-endian `SmallInt`s. Then put `AudioOutputStream` back to
  the saved default so a later `Speak` is audible. **The desktop
  voices (David, Zira) render at 22050 Hz regardless of the requested
  16 kHz** - seen on the first run - so the rate is read back from the
  stream's `Format` after rendering, never assumed.
- The constructor skips SAPI under `csDesigning`, so the component can
  sit on a form in the IDE without COM being touched at design time.
  Targets other than Windows and Linux (i.e. macOS) compile with every
  method stubbed to raise `EVMSpeech`, so a cross-platform project still
  builds - see the Linux back end below. The intended next step
  is a formant-synthesis engine as a second back end, which is where
  newVM's own resonator/FFT machinery comes in (see the Resonance demo).
- **Prosody presets (`Style`)**: SAPI parses XML in the text under the
  `SVSFIsXML` flag (8), and understands both W3C SSML and its own older
  tag set - which are **not equally effective** on the desktop voices.
  Measured on David by pitch-tracking the rendered audio
  (autocorrelation over voiced frames, in the probe that drove this):
  SSML `<prosody pitch="-30%">` moved him from 98 to only 85 Hz, while
  SAPI's `<pitch absmiddle="-10">` reached 78 and `+10` 118 - the full
  range. So `WrapSSML` uses SAPI's native `<rate absspeed>`, `<pitch
  absmiddle>` (both -10..10), `<volume level>` (0..100) and `<silence
  msec>` tags, and the SSML attempt was replaced. `Style` wraps the text
  before `Speak`/`Synthesize`, inserting silences at sentence and clause
  punctuation: `ssPlain` (nothing), `ssNewsreader` (rate -1, 250/120 ms),
  `ssCalm` (rate -2, pitch -3, volume 80, 450/200 ms) and `ssHAL` (rate
  -4, pitch -8, volume 70, 800/350 ms, each sentence's last clause nested
  two pitch steps lower for a gentle fall). Measured on the "I'm sorry,
  Dave" lines: Plain 9.2 s at 95 Hz, HAL 16.8 s at 74 Hz - slow, low and
  unhurried, as intended, though still David's timbre: a deeper, smoother
  voice needs the signal-processing stage (pitch flattening, formant
  shift) that `Waveform` exists for, the intended next step. `ssCustom`
  uses the five `Prosody*`/`Break*Ms` properties as set; `SSMLFor(Text)`
  returns what the engine would receive, for inspection. Text is
  XML-escaped first, so an `&` in a headline can't break the parse.
- **Linux back end: eSpeak NG + PulseAudio** (added 2026-10-11),
  behind the same interface, under `{$IFDEF LINUX}`. `libespeak-ng.so.1`
  (synthesis) and `libpulse-simple.so.0` (playback) are both bound at
  run time with `LoadLibrary`, like `fftw3.pas`, so the unit builds
  without them and only raises `EVMSpeech` when speech is asked for.
  Both ship with desktop Ubuntu: `libespeak-ng1` comes in with
  speech-dispatcher, and pulse-simple also talks to PipeWire's pulse
  server. Things worth knowing:
  - **Synthesis** uses `AUDIO_OUTPUT_SYNCHRONOUS`: `espeak_Synth` passes
    16-bit mono PCM at 22050 Hz to a callback on the calling thread and
    returns when the text is done, so `Synthesize` fills `Waveform`
    directly, with no device and no temporary file. eSpeak isn't
    thread-safe and is only ever called from the caller's thread.
  - **`Speak`** renders the same way, then plays through
    `pa_simple_write` in ~46 ms chunks: on the calling thread when
    blocking, or on a `TThread` when `Async` (the demo `.lpr`s already
    include `cthreads`). `Stop` terminates the thread, which flushes
    rather than drains. Measured: a blocking `Speak` returns once the
    audio has finished, an async one in 6 ms, and `Stop` cuts it off in
    0.1 s.
  - **`Voices`** lists English voices first, with English (Great
    Britain) at index 0. Each English voice is followed by a `... -
    female` entry, eSpeak's `+f3` variant passed to
    `espeak_SetVoiceByName`, which measured 214 Hz against the male
    104 Hz. Every other language comes after, 139 entries in all.
    eSpeak is a formant synthesiser, so all of them sound clearly
    synthetic, but its formants are very clean in a spectrum.
  - **Rate/Volume**: words per minute = `175 * 3^(Rate/10)`, SAPI's
    documented 1/3x..3x span, clamped to eSpeak's 80..450. Volume
    0..100 goes straight onto eSpeak's 0..200 scale, where 100 is
    normal.
  - **Prosody, measured the same way as SAPI's.** eSpeak's SSML
    `<prosody pitch>` also delivers only about half of what it asks
    (-20 % gave -10 %). Its `PITCH` parameter covers the full range
    (0..100, 50 = the voice's own: 10 -> 72 Hz, 30 -> 84, 50 -> 101,
    70 -> 124, 90 -> 153). So the style's overall pitch, rate and
    volume are set as **parameters** before synthesis: pitch is
    50 + 3 per SAPI step, putting -10 near SAPI's 78 Hz. The SSML
    (`WrapSSML`'s Linux output) carries only `<break time>` pauses and
    ssHAL's falling final clause (`<prosody pitch="-8%">`). As with
    SAPI's absolute tags, a style other than ssPlain overrides
    `Rate`/`Volume`. eSpeak's `RANGE` parameter (intonation swing) is
    also set per style: 40 for ssCalm, 20 for ssHAL. SAPI has no
    equivalent. Set the voice before the parameters, because
    `espeak_SetVoiceByName` resets pitch and range to the voice's own.
    Measured on one sentence: plain 104 Hz with a 23 Hz 10-90 %
    spread, ssCalm 93 Hz/17, ssHAL 74 Hz/9 at about 60 % of the RMS
    and 1.7x the duration - close to Rain's ~72 Hz, almost stressless
    reading.
  - Two FPC points hit while writing it: a `{$ELSEIF}` needs its block
    opened with `{$IF DEFINED(X)}`, not `{$IFDEF X}`, which fails with
    "ENDIF without IF(N)DEF"; and a local named `Name` inside a
    `TComponent` method is a duplicate identifier, the same trap as
    `TVMPlot2D`'s `RGBA`.
- **`demos/Speech`** exercises it: a memo of text, voice/rate/volume
  controls, a Style combo (the info label's hint shows the generated
  markup), Speak/Stop, and Synthesize, which plots the whole utterance
  on one `TVMPlot2D` and its Hamming-windowed PSD to 5 kHz on another
  (the BioSpectra recipe), with Play and Save WAV. Verified on screen:
  7.4 s of "The quick brown fox..." at 22050 Hz, the syllable bursts in
  the trace and the pitch-harmonic comb under the formant humps in the
  spectrum.

### `Graphs/newvmgraphs.lpk` (`newVMGraphs` design-time package)

The Lazarus package that gets `TVMPlot2D`, `TVMPlot3D`, `TVMPlotStack` and `TVMSpeech` into the IDE's
component palette, following the same two-file shape every Lazarus
package uses (compare `lazopenglcontext.lpk`/`.pas` in the Lazarus source
tree itself, under `components/opengl/`): `newvmgraphs.lpk` is the
package's XML definition (`Type=RunAndDesignTime`, `RequiredPkgs`:
`LazOpenGLContext` and `LCL`, `OtherUnitFiles=..` so it can find
`newVM.pas` and its sibling units one level up in the repo root, plus
`GL`/`GLU` for `TVMPlot3D` - see the `uVMPlot3D.pas` section above for why
those need no extra `RequiredPkgs` entry of their own); `newvmgraphs.pas`
is the small auto-generated-style registration unit (`uses uVMPlot2D,
uVMPlot3D, LazarusPackageIntf`, calling `RegisterUnit`/`RegisterPackage`
once per component) - **do not hand-edit this file**, the same "Do not
edit!" comment Lazarus itself puts at the top of every package unit
applies here too; when `TVMPlot3D` was added, both the `.lpk`'s `<Files>`
list and this unit's `uses`/`RegisterUnit` calls needed the same
one-line-per-component addition as `TVMPlot2D`'s existing entries - if
`Graphs/` grows further components later, follow that same pattern rather
than editing this unit's `uses` clause by hand outside the IDE's package
editor.

Only `<Files>` entries are actual component units - the package's own
`newvmgraphs.pas` is *not* listed there (it's implicit: a package's main
source file is always `<PackageName lowercased>.pas`, matching the
`<Name>` in the `.lpk`), which was confirmed against several of Lazarus's
own bundled packages (`lazopenglcontext.lpk`, `components/sdf/sdflaz.lpk`)
before writing this one - a `.lpk` that also lists its own main unit under
`<Files>` would double-compile it.

Installing this **rebuilds the Lazarus IDE binary itself** (packages
marked `RunAndDesignTime` get statically linked into the IDE executable,
not `dlopen`'d at runtime) - a real, if routine and reversible, change to
the local Lazarus install, done here via:
```
lazbuild --lazarusdir=<path> --add-package-link Graphs/newvmgraphs.lpk
lazbuild --lazarusdir=<path> --add-package newVMGraphs --build-ide=
```
(equivalently: open `Graphs/newvmgraphs.lpk` in the IDE's Package Editor
and use Install). **Rebuild with `--ws=gtk2`** (`lazbuild --lazarusdir=<path> --ws=gtk2
--build-ide=`, last done 2026-10-08 for the bar/whisker additions): this
`lazbuild` now defaults to GTK3, and the IDE has always been GTK2 - a GTK3
IDE would also hit the GTK3 `TOpenGLControl` problem (see
`demos/CanterburyRain`). The IDE only picks up component changes when it
is rebuilt; until then new published properties (`PlotType`, `BarWidth`,
`LegendCorner`) are missing from its Object Inspector even though every
program compiles the component from source. Once the package link and install-list entry already
exist (as they do after the first install), picking up a *newly added*
component - as when `TVMPlot3D` joined `TVMPlot2D` here - only needs the
second `--build-ide=` line rerun, not `--add-package-link`/`--add-package`
again. `--build-ide=` backs up the previous IDE binary to `lazarus.old`
before relinking - Lazarus's own safety net if a rebuilt IDE somehow fails
to start, not something this repo manages. After installing, both
components appear in the component palette under the "newVM" tab
(`RegisterComponents('newVM', [TVMPlot2D])` in `uVMPlot2D.pas`,
`RegisterComponents('newVM', [TVMPlot3D])` in `uVMPlot3D.pas`) and can be
dropped onto any form's `.lfm` directly, in addition to the
always-available `TVMPlotN.Create(Owner)` code path both demos use.
- **`Plot3D`** — demonstrates `uVMPlot3D.pas`'s `TVMPlot3D` component (see
  the dedicated section below) with the same `z = sin(r)/r`, `r =
  sqrt(x^2+y^2)` "sinc ripple" surface as before, over a 51x51 grid, built
  as a real `TVMobj` matrix (`TForm1.BuildDemoMatrix`, `r=0`'s removable
  singularity still handled explicitly). As with `Plot2D`, the form's
  `.lfm` no longer contains a `TOpenGLControl` at all - `TVMPlot3D` is
  created and `Parent`ed to the form in code (`FormCreate`, which also
  sets `Title`/`XAxisTitle`/`YAxisTitle`/`ZAxisTitle` before `SetData`),
  and the `WireframeCheckBox`/`ShowAxesCheckBox`/`LevelCurvesCheckBox`/
  `ResetViewButton` controls (still declared in the `.lfm`, since they're
  ordinary `TCheckBox`/`TButton` chrome outside the plot itself) just
  forward to the component's `Wireframe`/`ShowAxes`/`ShowLevelCurves`
  properties and `ResetView` method instead of reading/writing form-level
  fields directly.

### `Graphs/uVMPlot3D.pas` (`TVMPlot3D` component)

A reusable `TOpenGLControl`-descended LCL component - not tied to the
`Plot3D` demo, added to the `newVMGraphs` design-time package (see above)
alongside `TVMPlot2D` - that renders a real `TVMobj` matrix as a lit,
Gouraud-shaded height-field surface. Lifted out of the original
single-form `Plot3D` demo code the same way `TVMPlot2D` was lifted out of
`Plot2D`'s (see git history of `uplot3dmain.pas` for the pre-extraction
version); requires `LazOpenGLContext` and `uses GL, GLU, OpenGLContext`
(`GLU` only for `gluPerspective` - like `GL`, it's an FPC-bundled unit,
not part of the `LazOpenGLContext` Lazarus package, so no extra
`RequiredPkgs` entry was needed for it).

- **Data**: `procedure SetData(const M: TVMobj)` - takes any real `TVMobj`
  matrix (no shape assert - unlike `TVMPlot2D`'s vectors-only contract,
  a height field is defined for any `Rows`x`Cols`, degenerate 1-row/1-col
  cases included). Named `SetData` for parity with `TVMPlot2D`'s entry
  point, though the underlying rescale-and-centre logic (`WorldSize`/
  `ZScale` constants, per-vertex normal via `ComputeNormal`, per-vertex
  colour via the 4-stop `HeightToColor` gradient) is ported unchanged
  from the demo's original `BuildSurface` - see that function's own
  comments for why it rescales any matrix to the same on-screen scale
  regardless of actual magnitude or dimensions.
- **Interactive camera, self-contained**: unlike `TVMPlot2D` (a static
  orthographic view needing no interaction) a 3D height field is far less
  legible without being able to orbit it, so - unlike the original demo,
  which wired `OpenGLControl1`'s `OnMouseDown`/`OnMouseMove`/`OnMouseUp`/
  `OnMouseWheel` events by hand in the form - `TVMPlot3D` overrides
  `MouseDown`/`MouseMove`/`MouseUp`/`DoMouseWheel` directly so the camera
  works with zero wiring: drag rotates (yaw/pitch, pitch clamped to
  ±179° via `EnsureRange` - see below for why this isn't the tighter ±89°
  a first glance might expect), wheel zooms (`FDistance`, clamped to
  `[3,40]`). `ResetView` (a public method) restores the tuned default
  framing (`DefaultYaw=20, DefaultPitch=-45, DefaultDistance=16`);
  there's no published `Yaw`/`Pitch`/`Distance` property, since those are
  live interactive camera state driven by mouse input, not meaningful
  design-time configuration - `ResetView` is the supported way to reset
  them programmatically.

  Getting the camera to actually show the *top* of the height field,
  correctly lit, took several screenshotted iterations and two real wrong
  turns worth recording so they aren't retried. The underlying fact that
  resolves all of them: the camera's own WORLD-space position, given the
  `glTranslatef(0,0,-FDistance); glRotatef(FPitch,1,0,0);
  glRotatef(FYaw,0,1,0)` transform `Paint` applies to the *scene* (not the
  camera - so it has to be un-transformed to find where the camera itself
  actually sits), works out to `(-D*cos(pitch)*sin(yaw), D*sin(pitch),
  D*cos(pitch)*cos(yaw))`. With the original `FYaw=35, FPitch=45`, that Z
  component is negative - the camera is genuinely *below* the surface
  (whose own Z only spans roughly ±1.25), not just apparently so from a
  bad viewing angle.
  - First wrong turn: shrinking yaw towards 0 (tried at `FYaw=20`,
    `FPitch` still `45`) only reduces the Value/Z axis's on-screen
    horizontal drift (`WorldToScreen`'s sign for that direction is
    `-cos(yaw)*sin(pitch)`) - it doesn't flip which vertical direction
    Value points, and it doesn't fix the camera-Z sign either. A
    more-vertical *downward* line is easy to mistake for an upward one at
    a glance, which is what made this look like a fix at the time.
  - Second wrong turn: pushing `FYaw` on to `-160` instead (keeping
    `FPitch=45`) does correctly flip Value's vertical sign and gives a
    well-proportioned view - but `cos(pitch)*cos(yaw)` is still negative
    at that combination, so the camera is *still* below the surface. Two
    lighting-side attempts to paper over this - `GL_LIGHT_MODEL_TWO_SIDE`
    (relying on GL's winding-based front/back test to auto-flip the
    normal for back-facing triangles) and then `FPitch=135` (a further
    +90, on the theory that it flips the same sign `FPitch=-45` would
    have) - both fell short: the two-sided-lighting flip isn't guaranteed
    to agree with `ComputeNormal`'s own sign convention, so it didn't
    reliably fix the reported "lit from underneath" symptom; and
    `sin(135)=sin(45)` exactly (a supplementary-angle identity), so that
    pitch change left Value's direction completely unchanged and instead
    flipped *Row's* (which depends on `cos(pitch)`) from up to down -
    worse, not better, and *still* doesn't touch the camera-Z sign either.

  The fix that actually works, arrived at by solving `cos(pitch)*cos(yaw)
  > 0` (camera above the surface) simultaneously with `cos(pitch) > 0`
  (Row points up) and `-cos(yaw)*sin(pitch) > 0` (Value points up):
  `FYaw=20, FPitch=-45`. Because this needs `FPitch` well past the
  original ±89° drag clamp, that clamp is widened to ±179° (`MouseMove`) -
  avoiding only the exact poles at ±180°, where this simple sequential-
  Euler-angle camera would degenerate into gimbal lock. `Paint` also now
  positions the light in EYE space (i.e. specifies it before the camera
  rotate/translate calls run, while `GL_MODELVIEW` is still identity)
  rather than in the same scene-fixed space as the geometry - a "headlamp"
  that shines from the viewer's own position, so whatever face is actually
  visible is - by construction, regardless of which side of the mesh that
  turns out to be - the one facing the light. `GL_LIGHT_MODEL_TWO_SIDE`
  is kept as a second line of defence alongside it. The headlamp's
  direction is deliberately offset up and to one side
  (`lightPos=(0.5,-0.6,0.65,0)`) rather than aimed straight down the view
  axis (`(0,0,1,0)`, tried first): a light aimed exactly along the view
  direction lights every visible triangle almost head-on, which is
  technically correct but reads as flat and dim, since there's no `N.L`
  falloff left to create the light/dark contrast that makes a
  Gouraud-shaded surface read as three-dimensional. `Paint` also raises
  `GL_LIGHT_MODEL_AMBIENT` from GL's own default `(0.2,0.2,0.2,1)` to
  `(0.35,0.35,0.35,1)` - purely a brightness floor for whatever the
  angled directional light doesn't reach, independent of the
  directionality fix above. `lightPos[1]` (Y) is negative despite that
  being meant to place the light "above" the viewer - confirmed
  empirically rather than derived, since reasoning through eye-space sign
  conventions for this light kept not matching what actually rendered: a
  positive Y showed the surface's actual peak (which `HeightToColor`
  should render as the most saturated red) dark/muted while a lower
  side-slope lit up instead - the signature of light hitting the
  underside of the slopes - and only flipping the sign to negative, then
  re-screenshotting to confirm the peak became the brightest point as
  expected, actually fixed it.
- **Published toggles**: `Wireframe: Boolean` (drives
  `glPolygonMode(GL_FRONT_AND_BACK, GL_LINE/GL_FILL)` - previously the
  paint handler read an external `WireframeCheckBox.Checked` directly,
  which only worked because the demo happened to have exactly that
  checkbox; a reusable component needs its own field, with a host
  `TCheckBox`'s `OnChange` forwarding into it instead, same as `Plot3D`'s
  demo now does) and `ShowAxes: Boolean` (default `True`, matching the
  original always-on behaviour) toggling the X/Y/Z axis lines
  (`DrawAxisLines`) plus their tick marks/labels and axis titles
  (`DrawAxisLabels`) - the main `Title` stays visible either way, since it
  isn't part of the axis gizmo. A third toggle, `ShowLevelCurves: Boolean`
  (default `False`), draws contour ("level curve") lines on the surface at
  each of the same "nice" Z values already labelled on the Value axis
  (`FZTicks`) - see `DrawLevelCurves` below. Skipped entirely in wireframe
  mode (`if (not FWireframe) and FShowLevelCurves` in `Paint`), since a
  contour line has no independent visual meaning against a mesh that
  already shows every grid edge.
- **Proportions: `EqualAspect` and `ZExaggeration`** (added 2026-10-15
  for `demos/Benney2D`; public, not published). By default the surface
  fills a square `WorldSize` box whatever the data's x and y ranges, and
  the Z range fills the fixed `ZScale` height. `EqualAspect` draws x and
  y in proportion to `XAxisMax - XAxisMin` and `YAxisMax - YAxisMin`
  (both must be set), the longer one `WorldSize`. `ZExaggeration > 0`
  fixes the height scale: a Z value of 1 is drawn that many times as
  tall as 1 unit of x, so it is the vertical exaggeration when Z shares
  x's units and includes any unit conversion otherwise. The box then
  spans `ZAxisMin..ZAxisMax` at that scale. Setting either redraws the
  last data (`FLastData`).
  - **Implementation**: the world half-extents are fields (`FHX`, `FHY`,
    `FHZ`, set in `SetData`). They replace the `WorldSize`/`ZScale`
    constants in every drawing, tick, label and level-curve formula, so
    x and y positions use their own extent; the box planes already
    followed `FHX`/`FHY`/`FHZ`.
  - **Checked unchanged at the defaults**: BioSpectra's 3-D snapshots,
    old component against new, differ in at most 11 pixels in about a
    million, by 1-2 colour levels (floating-point rounding). The one
    exception is the synthetic-signal image `eegbi1`, which differs
    between two runs of the old build too (random phases). Plot3D,
    2DChebBVP and Wave2D still build.
- **`AxisStyle`** (`pasBox`, the default since 11 Oct 2026, or
  `pasCentred`): how the axes are drawn when `ShowAxes` is on.
  `pasCentred` is the original gizmo - three coloured lines through the
  origin with tick points on them, kept as an option.
  `pasBox` is the conventional plot box: three translucent gridded
  planes, a floor and two walls meeting at the back corner, with grid
  lines at every tick and the scales along their outer edges
  (`DrawAxisBox`, plus a `pasBox` branch in `DrawAxisLabels`). Which two
  walls are the back ones, and whether the floor is below or above, is
  decided every frame from the camera's world position
  (`CameraWorldPos`, the inverse of `Paint`'s camera transform): each
  plane goes on the side the camera is *not* on, so as the surface is
  dragged round a wall that would come in front of it swaps to the
  opposite side. The chosen sides are kept in `FBoxSX/SY/SZ` for the
  label pass. The planes sit 6 % beyond the surface's extent (`BoxPad`)
  so an edge never lies on a grid line, and are drawn with depth writes
  off so the surface always shows through them. Label placement: X
  ticks along the floor's front edge, Y ticks along the floor edge at
  the foot of the x-wall (the far side - the near side put them under
  the surface's front corner, seen on the first screenshot), Z ticks up
  the x-wall's front vertical edge. The `Plot3D` demo has an "Axis Box"
  check box (on by default) to compare the two styles.
- **`DrawLevelCurves`**: per-tick, per-quad marching-triangles contour
  extraction - for each `FZTicks[i]` strictly between `FZMin`/`FZMax`
  (converted to the same world-space Z the surface itself is drawn in, via
  the `((tick-FZMin)/zRange - 0.5)*ZScale` formula used throughout this
  unit), every grid quad is split into its two existing triangles
  (matching the `GL_TRIANGLE_STRIP` winding `Paint` already draws) and each
  triangle's three edges are tested for a sign change in `Z - level`
  (`TryEdge`); exactly two edges of a triangle can cross a given level (a
  triangle can't cross a plane on all three edges), so `ContourTriangle`
  collects up to two linearly-interpolated crossing points and emits them
  as one `GL_LINES` segment. No BLAS/LAPACK/IPP/GL primitive does contour
  extraction, so - like `Find`/`Gather` in the main library - this is a
  plain nested loop. Drawn unlit (`glDisable(GL_LIGHTING)`, dark grey,
  `glLineWidth(1.5)`) directly on top of the already-drawn filled surface;
  to avoid z-fighting between the contour lines and the coplanar filled
  triangles, `Paint` enables `GL_POLYGON_OFFSET_FILL`/`glPolygonOffset(1.0,
  1.0)` around the filled-surface draw call whenever `FShowLevelCurves` is
  set (pushing the filled polygons back very slightly in depth), then
  disables it before calling `DrawLevelCurves`.
- **Title/axis titles and axis scales**: `Title`/`XAxisTitle`/
  `YAxisTitle`/`ZAxisTitle` are published string properties (each setter
  calls `InvalidateTextures` + `Invalidate`, mirroring `TVMPlot2D`'s
  `Title`/`XAxisTitle`/`YAxisTitle`), plus full-span axis lines with a
  point marker and "nice"-rounded value label at each tick
  (`ComputeTicks`/`NiceNum`, ported the same as `TVMPlot2D`'s). Since
  `SetData` only ever sees a plain `Rows x Cols` matrix - not whatever
  domain, if any, the caller sampled it over - the X/Y ticks are labelled
  by column/row index (the one thing always knowable about an arbitrary
  matrix) and the Z ticks by `M`'s actual value range (`FZMin`/`FZMax`,
  persisted as fields precisely so the tick/label code can use them after
  `SetData` returns).
- **Text rendering** reuses `TVMPlot2D`'s texture-based technique (each
  title/tick-label string rendered once via the LCL font engine to a
  `TVMPlotTextTexture`, with the same `Built`-flag/`FreeAllTextures`/
  `InvalidateTextures` lifecycle and the same termination-safe
  `destructor Destroy` guard - `if HandleAllocated and MakeCurrent then
  FreeAllTextures`, see `TVMPlot2D.Destroy`'s comment for why) - with one
  deliberate difference: `TVMPlot2D`'s plot background is white, so its
  `CreateTextTexture` bakes in always-black text, but this control's
  background is dark (`glClearColor 0.12,0.12,0.16`), so black text there
  would be nearly invisible - `CreateTextTexture` here takes an explicit
  `TR,TG,TB` colour parameter instead, and `BuildTextures` uses yellow for
  `Title` and light grey for the axis titles/tick labels.
- **`WorldToScreen`**: unlike `TVMPlot2D`'s fixed pixel-space label
  positions, this control's axes rotate with the mouse-driven camera, so
  tick/title screen positions must be recomputed every frame.
  `WorldToScreen` projects a 3D world point to screen pixel coordinates by
  replaying - in plain Pascal, not via a GL matrix query - the exact
  camera transform `Paint` sets up on the GL matrix stack
  (`glTranslatef(0,0,-FDistance); glRotatef(FPitch,1,0,0);
  glRotatef(FYaw,0,1,0)`, then `gluPerspective`), by hand: deliberate,
  over calling `gluProject` to read the GL matrices back out, since GLU's
  exact FPC signature isn't available to check locally (only a compiled
  `glu.ppu`, no bundled `.pas` source) and this camera transform is simple
  enough to duplicate directly with no ambiguity about what it computes.
  `Paint` therefore does *not* switch to a pixel-space `glOrtho`/
  `glViewport` before computing label positions - `DrawAxisLabels` runs
  and calls `WorldToScreen` for every tick/title while the 3D camera
  transform is still the active `GL_MODELVIEW`/`GL_PROJECTION` state, and
  only the final `glOrtho(0,Width,0,Height,...)`/`glViewport` switch (for
  actually drawing the resulting 2D label quads) happens afterward.
- `Paint` unconditionally clears/lights the scene and draws the axis
  gizmo (if `ShowAxes`) even before any `SetData` call (`FHasData` only
  gates the actual surface `GL_TRIANGLE_STRIP` draw), so a freshly-dropped
  component with no data yet still renders a sane, non-blank dark-grey
  viewport rather than nothing.
- `Resize` is overridden the same way as `TVMPlot2D`'s (`inherited
  Resize; Invalidate;`), since `AutoResizeViewport` is left at its default
  `False` and the viewport is instead recomputed by hand from `Width`/
  `Height` at the top of every `Paint` call.
- **Default demo data**: the constructor calls a new `BuildDefaultDemoMatrix`
  method (the same 51x51 `z = sin(r)/r` "sinc ripple" surface as the
  `Plot3D` demo's own `TForm1.BuildDemoMatrix`) and feeds it straight into
  `SetData`, plus sets the same `Title`/axis titles - same rationale and
  same "harmless to overwrite, a caller's own `SetData` just replaces it"
  caveat as `TVMPlot2D`'s default data (see that unit's section above).
  Built entirely from a plain nested loop and scalar `Math.Sin`/`Sqrt` -
  no MKL/IPP calls at all (`TVMobj.Create`/`Element[r,c]` are themselves
  plain dynamic-array operations) - which is exactly why this component
  never hit the MKL-in-the-IDE-process access violation `TVMPlot2D`'s
  original (elementwise-VML) default-data version did; see that unit's
  "Design-time rendering" note for the full story, including the separate
  `ocoRenderAtDesignTime` fix this component also needed (confirmed by
  testing: without it, this component dropped into the Form Designer
  without crashing and `FHasData` genuinely was `True`, yet nothing
  rendered - and it stayed blank even after resizing/reselecting the
  control, which is what pointed at `TCustomOpenGLControl` suppressing GL
  rendering under `csDesigning` rather than a missed-repaint).
- **Palette icon**: same `lazres`-compiled, `{$I}`-included-in-`Register`
  approach as `TVMPlot2D`'s (see that unit's section above for the full
  mechanism) - `Graphs/TVMPlot3D.png`, a small rotated-square "mesh"
  glyph (a bilinear-subdivided diamond, blue-to-red gradient fill echoing
  `HeightToColor`'s own palette) compiled via `lazres uvmplot3d_icon.lrs
  "TVMPlot3D.png=TVMPlot3D"` into `uvmplot3d_icon.lrs`, pulled in via
  `{$I uvmplot3d_icon.lrs}` in `Register`. Also needed `LResources` added
  to this unit's `uses` clause.

### `backup/`

Contains earlier revisions of `newVM.pas`/`newVMComplex.pas` and an older
test project. Treat as historical reference only, not live code — the
current top-level `.pas` files are the ones actually built by `newVMtest.lpi`.

### `LMath/`

A third-party pure-Pascal numerical library (algorithms, integrals, line
algebra, math/stat, non-linear equations, optimisation, plotting, random
numbers, regression), vendored into the repo whole. None of `newVM.pas`/
`newVMSingle.pas`/`newVMComplex.pas`/`newVMComplexSingle.pas` actually
`uses` any `LMath` unit at build time - it's a reference source, not a
dependency: `PurePascalEigHqr2`/`PurePascalEigHqr2S` (see `newVMComplex.pas`/
`newVMComplexSingle.pas`'s own `EigDecompose`/`EigDecomposeS` sections
above) were ported from `LMath/ULineAlgebra/{ubalance,uelmhes,ueltran,uhqr2,
ubalbak}.pas` onto newVM's own 0-based `TVMobj`/`TVMobjZ` types and Double/
Single element types, not linked against directly - the precision-agnostic
`Float` type those units compile with (`{$IFDEF SINGLEREAL}`-selected,
resolved once per compiled program) can't otherwise coexist with newVM's
own four-way real/complex × double/single split, which needs both
precisions live in the same program at once (`newVMTests.pas` `uses` all
four `TVMobj*` units together). The rest of `LMath/` (FFT, statistics,
regression, plotting, etc) is unused - vendored for reference/future use,
not because anything in this repo currently calls into it.
