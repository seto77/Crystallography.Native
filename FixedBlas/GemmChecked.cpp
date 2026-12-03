// 261203Cl 追加: Counted column-major complex GEMM, shared by all CPU flavors.
#include <algorithm>
#include <bit>
#include <complex>
#include <cstdint>
#include <limits>
#include <new>
#include <type_traits>
#if defined(RECIPRO_ZGEEV) && !defined(RECIPRO_FIXED_GEMM)
#define RECIPRO_FIXED_GEMM // 261203Cl 追加: fixed HASWELL kernel in optimized Release parents.
#endif
#ifndef RECIPRO_FIXED_GEMM
#ifndef EIGEN_DONT_PARALLELIZE
#define EIGEN_DONT_PARALLELIZE
#endif
#include "Eigen/Dense"
#else
extern "C" int recipro_blas_product(int single, char opA, char opB, int m, int n, int k,
    const void* alpha, const void* a, int lda, const void* b, int ldb, const void* beta, void* c, int ldc);
#endif

namespace recipro_gemm_detail { // 261203Cl 追加: stable COFF symbol names across checkout directories.
// 261203Cl 追加: Check the exponent bits even when the parent uses fast floating-point code.
template<class T> bool allFinite(const std::complex<T>* matrix, int rows, int cols, int ld) {
    using Bits = std::conditional_t<sizeof(T) == 4, uint32_t, uint64_t>;
    constexpr Bits exponent = std::bit_cast<Bits>(std::numeric_limits<T>::infinity());
    unsigned bad = 0;
    for (int j = 0; j < cols; ++j) {
        const T* column = reinterpret_cast<const T*>(matrix + size_t(j) * ld);
        for (size_t i = 0; i < size_t(rows) * 2; ++i)
            bad |= (std::bit_cast<Bits>(column[i]) & exponent) == exponent;
    }
    return bad == 0;
}

// 261203Cl 追加: Lengths count complex elements including any leading-dimension gaps.
template<class T> int checkedProduct(int opA, int opB, int m, int n, int k, T ar, T ai,
    const std::complex<T>* a, int lda, int64_t ac, const std::complex<T>* b, int ldb, int64_t bc,
    T br, T bi, std::complex<T>* c, int ldc, int64_t cc) {
    using Z = std::complex<T>;
    if (opA < 0 || opA > 2 || opB < 0 || opB > 2 || m < 0 || n < 0 || k < 0
        || ac < 0 || bc < 0 || cc < 0) return 5;
    const int ra = opA ? k : m, ca = opA ? m : k;
    const int rb = opB ? n : k, cb = opB ? k : n;
    if (lda < (std::max)(1,ra) || ldb < (std::max)(1,rb) || ldc < (std::max)(1,m)) return 5;
    if (m == 0 || n == 0) return 0;

    const auto span = [](const Z* ptr, int rows, int cols, int ld, int64_t count, uintptr_t& end) {
        const uint64_t elements = uint64_t(cols - 1) * ld + rows;
        const uintptr_t start = reinterpret_cast<uintptr_t>(ptr);
        if (!ptr || start % alignof(Z) || elements > uint64_t(count) || elements > uint64_t(INT32_MAX) / 2 ||
            elements > uint64_t(PTRDIFF_MAX) / sizeof(Z) || elements > (UINTPTR_MAX - start) / sizeof(Z)) return false;
        end = start + uintptr_t(elements) * sizeof(Z);
        return true;
    };
    uintptr_t ce = 0, ae = 0, be = 0;
    if (!span(c,m,n,ldc,cc,ce)) return 5;
    const Z alpha(ar,ai), beta(br,bi);
    // Validate potential read/write overlap before writing even a failure sentinel.
    const bool multiply = k > 0 && (alpha != Z(0) || !allFinite(&alpha,1,1,1));
    if (multiply) {
        if (!span(a,ra,ca,lda,ac,ae) || !span(b,rb,cb,ldb,bc,be)) return 5;
        const uintptr_t cs = reinterpret_cast<uintptr_t>(c);
        if ((reinterpret_cast<uintptr_t>(a) < ce && cs < ae) ||
            (reinterpret_cast<uintptr_t>(b) < ce && cs < be)) return 5;
    }
    int status = 0;
    if (!allFinite(&alpha,1,1,1) || !allFinite(&beta,1,1,1)
        || (multiply && (!allFinite(a,ra,ca,lda) || !allFinite(b,rb,cb,ldb)))
        || (beta != Z(0) && !allFinite(c,m,n,ldc))) status = 1;
    else if (!multiply) {
        for (int j = 0; j < n; ++j) for (int i = 0; i < m; ++i) {
            auto& out = c[size_t(j) * ldc + i];
            if (beta == Z(0)) out = Z(0);
            else if (beta != Z(1)) out *= beta;
        }
    } else {
#ifdef RECIPRO_FIXED_GEMM
        static constexpr char ops[] = "NTC";
        status = recipro_blas_product(sizeof(T) == 4,ops[opA],ops[opB],m,n,k,
            &alpha,a,lda,b,ldb,&beta,c,ldc);
#else
        try {
            using Matrix = Eigen::Matrix<Z,Eigen::Dynamic,Eigen::Dynamic,Eigen::ColMajor>;
            using In = Eigen::Map<const Matrix,0,Eigen::OuterStride<>>;
            const In left(a,ra,ca,Eigen::OuterStride<>(lda)), right(b,rb,cb,Eigen::OuterStride<>(ldb));
            Eigen::Map<Matrix,0,Eigen::OuterStride<>> dest(c,m,n,Eigen::OuterStride<>(ldc));
            if (beta == Z(0)) dest.setZero(); else if (beta != Z(1)) dest *= beta;
            const auto product = [&](const auto& x) {
                if (opB == 0) dest.noalias() += alpha * (x * right);
                else if (opB == 1) dest.noalias() += alpha * (x * right.transpose());
                else dest.noalias() += alpha * (x * right.adjoint());
            };
            if (opA == 0) product(left); else if (opA == 1) product(left.transpose()); else product(left.adjoint());
        } catch (const std::bad_alloc&) { status = 6; }
#endif
    }
    if (!status && !allFinite(c,m,n,ldc)) status = 8;
    if (status != 0) {
        const T nan = std::numeric_limits<T>::quiet_NaN();
        for (int j = 0; j < n; ++j) std::fill_n(c + size_t(j)*ldc,m,Z(nan,nan));
    }
    return status;
}
} // namespace
// 261203Cl 追加: Fixed archive entry points, or the Eigen implementation in a baseline parent.
extern "C" int recipro_cgemm_checked(int oa,int ob,int m,int n,int k,float ar,float ai,
    const std::complex<float>* a,int lda,int64_t ac,const std::complex<float>* b,int ldb,int64_t bc,
    float br,float bi,std::complex<float>* c,int ldc,int64_t cc) {
    return recipro_gemm_detail::checkedProduct(oa,ob,m,n,k,ar,ai,a,lda,ac,b,ldb,bc,br,bi,c,ldc,cc);
}
// 261203Cl 追加
extern "C" int recipro_zgemm_checked(int oa,int ob,int m,int n,int k,double ar,double ai,
    const std::complex<double>* a,int lda,int64_t ac,const std::complex<double>* b,int ldb,int64_t bc,
    double br,double bi,std::complex<double>* c,int ldc,int64_t cc) {
    return recipro_gemm_detail::checkedProduct(oa,ob,m,n,k,ar,ai,a,lda,ac,b,ldb,bc,br,bi,c,ldc,cc);
}
