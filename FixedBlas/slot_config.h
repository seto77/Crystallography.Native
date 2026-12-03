/* 261203Cl 追加: HASWELL common_x86_64.h uses 32UL << BUFFERSIZE. */
#define RECIPRO_BLAS_BUFFER_EXPONENT 19
#define RECIPRO_BLAS_STRING_INNER(x) #x
#define RECIPRO_BLAS_STRING(x) RECIPRO_BLAS_STRING_INNER(x)
/* Reject a stale archive when the parent's lease size is changed. */
#pragma detect_mismatch("ReciproBlasBufferExponent", RECIPRO_BLAS_STRING(RECIPRO_BLAS_BUFFER_EXPONENT))
