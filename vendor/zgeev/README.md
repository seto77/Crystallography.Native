# Fixed x64 complex EVD and GEMM

261203Cl 追加. Release AVX2 and AVX512 parents statically link win-x64/zgeev-s.lib (HASWELL, LP64, one internal thread). One parent per process. The generic and ARM64 parents use Eigen and expose the same GEMM ABI. Redistribution notices are in licenses/zgeev. Rebuild the fixed input only with the dedicated workflow.

```c
int _CGemmChecked(int opA, int opB, int m, int n, int k,
    float alphaReal, float alphaImag, const void* A, int lda, int64_t aCount,
    const void* B, int ldb, int64_t bCount, float betaReal, float betaImag,
    void* C, int ldc, int64_t cCount);
// _ZGemmChecked has the same signature with double scalar components.
```

C ABI, x64/ARM64, column major. Interleaved real/imag pairs of the indicated precision. Counts and leading dimensions use complex elements. Operation codes 0, 1, 2 mean N, T, C (conjugate transpose). C := alpha op(A) op(B) + beta C. Physical shapes are (m,k)/(k,m), (k,n)/(n,k), and (m,n). Require nonnegative sizes and counts and each ld >= max(1, stored rows). Require storage through the last active element, natural alignment and no overlap of the output span with either used input span, including gaps. A and B may alias each other. Actual allocations must match the declared capacities. Address wrap, spans greater than PTRDIFF_MAX in bytes, and spans greater than INT32_MAX/2 complex elements are rejected. The last limit keeps twice an element index representable in LP64 kernel integer expressions.

With m=0 or n=0, valid shapes return success without dereferencing any buffer. With k=0 or alpha=0, A/B are not read. With beta=0, old C is not read. Empty-product scaling uses no packing slot. Only active rows are scanned or written; padding is preserved. Status 0 means success, 1 nonfinite scalar or consumed input, 8 nonfinite product output, 5 invalid arguments, 6 allocation/admission failure. Status 5 leaves every buffer untouched. On 1, 8 or 6 all active real and imaginary output components become quiet NaN. The caller owns all buffers. A nonempty product borrows one slot from the same pool as EVD through the single BLAS call; same-thread reentry returns 6 without waiting. No nested EVD/GEMM call is required by the managed interface.
