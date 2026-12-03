# Fixed x64 complex EVD and GEMM

261203Cl 追加. The Release AVX2 and AVX512 parents (`Crystallography.Native.avx2.dll`, `.avx512.dll`) statically link `win-x64/zgeev-s.lib`: OpenBLAS 0.3.34 with its reference LAPACK, HASWELL kernels, LP64, one internal thread. The generic and ARM64 parents do not contain it; they use Eigen and expose the same GEMM ABI. Redistribution notices are in `licenses/zgeev`.

## What uses it

- **Complex EVD.** `EfComplexEvd::compute` (`EigenFuncs.cpp`) is the single switch: effective N >= `EfZgeevMinDim` (320) goes to ZGEEV through `zwork`/`zsolve` (`FixedBlas/adapter.c`), anything smaller to Eigen. The general complex EVD entry points (`_EigenSolver`, `_CBEDSolver_Eigen`, `_CBEDSolver_Eigen2` and the checked ones) all pass through it; EVDs inside other native routines (`DressedTail.cpp`, the small cluster blocks of `_CBEDSolverHermitian`) call Eigen directly. `zsolve` returns 0 success, 1 nonfinite input, 2 no convergence, 3 nonfinite eigenvalues or eigenvectors, 5 invalid arguments, 6 allocation or admission failure. The argument check at entry returns 5 before anything is written; every failure after it leaves quiet NaN in the outputs.
- **Checked complex GEMM.** `_CGemmChecked` / `_ZGemmChecked` (ABI below). `Gemm.cpp` exports them. Each parent compiles the same `FixedBlas/GemmChecked.cpp` translation unit; generic and ARM64 use the Eigen implementation.
- `Crystallography.Native.vcxproj` defines `RECIPRO_ZGEEV` and links the archive for Release|x64 AVX2 and AVX512 only.

## Work memory

- Each EVD that ZGEEV solves and each GEMM that multiplies in the fixed kernels (m, n, k > 0 and alpha != 0) borrows one 16 MiB slot (`SLOT_BYTES` in `FixedBlas/lease.h`). EVDs below the switch, the generic and ARM64 parents, and pure scaling (alpha = 0 or k = 0) borrow nothing. At most min(CPUs in the process affinity mask, 32) slots exist; further callers wait. A successful empty affinity mask uses the system active count capped at 32. A failed query or an empty fallback count gives one.
- **Keep `SLOT_BYTES` equal to OpenBLAS `BUFFER_SIZE`** (x86_64 default `32 << 22`; `-DBUFFERSIZE=n` gives `32 << n`). This is a design invariant of this integration: the kernels size their packing blocks from `BUFFER_SIZE`, so a slot smaller than `BUFFER_SIZE` can be overrun for some shapes, and a larger one only wastes commit.
- 261203Cl: the shipped HASWELL C and Z panels use P/Q/R 256/256/7920 and 192/192/5248 at 16 MiB. Their aligned packed A+B sizes fit in the lease. ZTRMM uses the Z packing parameters. If adding DGEMM, check its separate fixed R and upstream memory.c warning before extending the closure. Test the R-1 and R+1 shapes again after a blocking change.
- 261203Cl: one atomic idle pointer is shared across callers. A return publishes its slot only if this pointer is empty. Surplus slots are released before the admission count is decremented, including while other calls are active. The hot slot costs 16 MiB at rest after first use; 32 simultaneous leases commit at most 512 MiB for slots. Explicit unload releases the final slot.
- Load one parent per process. This is a memory condition, not a correctness one: each loaded parent owns an independent pool, so a second parent adds commit (and can make an allocation fail) but does not mix results. `NativeWrapper` keeps the first parent it resolves. In the shipped layout every `NativeWrapper` in the process (other AssemblyLoadContexts included) resolves the same absolute path and therefore gets the same module. A second parent appears only in diagnostic hosts that force another flavor (`CRYSTALLOGRAPHY_NATIVE_FLAVOR`) for a new AssemblyLoadContext, or that load a parent directly.

## Changing it

261203Cl: the parent builds the C/Fortran adapter and lease in FixedBlas for Release x64 AVX2/AVX512. Every parent compiles FixedBlas/GemmChecked.cpp as precise C++ without LTO. The archive holds only numerical objects and divdc3.c.obj. Changes to checking or return policy take effect at the next parent build. Changing FixedBlas/slot_config.h requires rebuilding the archive; the linker rejects a size mismatch.

Rebuild only with the dedicated workflow in the parent repository, `.github/workflows/build-zgeev-x64.yml` ("Build fixed HASWELL EVD and GEMM archive", manual dispatch). It takes clang-cl from VS 18 and flang from the pinned conda packages (`recipe/conda-lock.json`), with both versions asserted by `recipe/build.py`, builds twice in clean directories, requires the two archives to be byte-identical, runs `recipe/smoke.c`, and checks both the checked-in archive and the rebuilt one against `win-x64/SHA256SUMS`. The artifact is uploaded even when a step fails. The same job runs the real Job Object OOM/retry test and the partial-return test (four live slots, two with one caller active, one at rest, zero after explicit detach).

The dedicated GitHub job [47119232707](https://github.com/seto77/ReciPro/actions/runs/47119232707) rebuilt this archive from source in two directories. Both builds and the checked-in archive matched SHA-256 `b1d8709fbe150a22eda11ce669bb4ed3a6ae68a739cea70c1a4a05433115d6f0` (261203Cl).

Checklist for a new OpenBLAS or compiler version:

1. Update the pins. In the workflow: the tarball URL (the `Invoke-WebRequest` line, `…/refs/tags/v0.3.34`) and, for a new Visual Studio major version, `runs-on` and the `vswhere -version [18.0,19.0)` range. In `recipe/build.py`: the tarball hash, the unpacked directory name (`OpenBLAS-0.3.34`), the compiler versions, and the compiler-rt directory `lib/clang/22` (LLVM major version). Then `recipe/conda-lock.json`, and if needed `recipe/source.patch`, `recipe/cmake-options.txt`, `recipe/members.txt` (member order).
2. Keep `SLOT_BYTES` equal to `BUFFER_SIZE` (see above).
3. Run the workflow. The last comparison fails because the archive changed; download the artifact anyway.
4. Check in `win-x64/zgeev-s.lib`, `win-x64/SHA256SUMS` (the only place the hash is written) and `recipe/members.sha256`. Update `licenses/zgeev` and `THIRD-PARTY-NOTICES.md` if versions or upstream notices changed. Run the workflow again; it must pass.
5. Build all four parents. Run the xUnit tests `NativeFixedKernelTests` and `NativeNumericChecksTests` against the three x64 parents (`CRYSTALLOGRAPHY_NATIVE_FLAVOR` = `generic`, `avx2`, `avx512`; the test project is x64 only), and `ReciPro.exe --smoke` for each x64 flavor: `numericSelfTest=True`, and the detail line must say `EVD320 zgeev` for AVX2 and AVX512 (`eigen` for generic). The self-test fails if an AVX2/AVX512 parent silently falls back to Eigen. The ARM64 parent is covered only by the same self-test in the ARM64 smoke of the release workflow.
6. Run `NativeFixedKernelTests` once more for AVX2 and AVX512 with the process restricted to two CPUs: `cmd /c "start /wait /b /affinity 3 dotnet test <test project> -c Release -p:Platform=x64 --no-build --filter FullyQualifiedName~NativeFixedKernelTests --logger console;verbosity=detailed"` (works from cmd.exe and PowerShell). The slot limit is then 2, so two of the four concurrent EVDs must wait for a slot. This is the only test of the waiting path: with four or more CPUs nobody waits. The test output says whether the waiting path was exercised.
7. If kernels or compilers changed materially, re-measure the switch `EfZgeevMinDim` (and move the self-test size and the 319/320/321 xUnit sizes with it).

## GEMM ABI

```c
int _CGemmChecked(int opA, int opB, int m, int n, int k,
    float alphaReal, float alphaImag, const void* A, int lda, int64_t aCount,
    const void* B, int ldb, int64_t bCount, float betaReal, float betaImag,
    void* C, int ldc, int64_t cCount);
// _ZGemmChecked has the same signature with double scalar components.
```

C := alpha op(A) op(B) + beta C. C ABI, x64/ARM64, column major, interleaved real/imag pairs of the indicated precision.

- **Operations.** Codes 0, 1, 2 mean N, T, C (conjugate transpose). Physical shapes are (m,k)/(k,m) for A, (k,n)/(n,k) for B, and (m,n) for C.
- **Sizes.** Counts and leading dimensions are in complex elements. Sizes and counts are nonnegative and each ld >= max(1, stored rows). Storage must reach the last active element, (cols - 1) * ld + rows; the actual allocations must match the declared capacities.
- **Pointers.** Natural alignment. The output span must not overlap either used input span, gaps included. A and B may alias each other.
- **Limits.** Address wrap, spans greater than PTRDIFF_MAX bytes, and spans greater than INT32_MAX/2 complex elements are rejected. The last limit keeps twice an element index representable in LP64 kernel integer expressions.
- **What is read.** With m=0 or n=0, valid shapes return success without dereferencing any buffer. With k=0 or alpha=0, A and B are not read. With beta=0, old C is not read. Only active rows are scanned or written; padding is preserved.
- **Status.** 0 success, 1 nonfinite scalar or consumed input, 8 nonfinite product output, 5 invalid arguments, 6 allocation or admission failure. Status 5 leaves every buffer untouched. On 1, 8 or 6 all active real and imaginary output components become quiet NaN.
- **Memory.** The caller owns all buffers. A nonempty product borrows one slot from the same pool as EVD through the single BLAS call; empty-product scaling uses no slot. Same-thread reentry returns 6 without waiting. The managed interface never needs a nested EVD/GEMM call.
