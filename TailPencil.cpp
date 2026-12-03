// 261203Cl 追加: G_n V = G_0 V diag(mu), V^H G_0 V = I (column major).
// Inputs and vectors have n*n complex elements. mu has n real elements. Outputs are disjoint from inputs.
// 261203Cl: status follows EigenFuncsStatus. 4 includes a non-positive metric. Failures poison both outputs except for invalid arguments (5).
#define EIGEN_DONT_PARALLELIZE
#include "Eigen/Dense"
#include "Eigen/Eigenvalues"
#include <complex>
#include <limits>
#include <new>
extern "C" __declspec(dllexport) int _CbedTailPencilChecked(int n, const std::complex<double>* metric,
    const std::complex<double>* moment, double* mu, std::complex<double>* v)
{
    using namespace Eigen;
    if (n < 1 || size_t(n) > size_t(PTRDIFF_MAX) / sizeof(std::complex<double>) / size_t(n)
        || !metric || !moment || !mu || !v) return 5;
    Map<const MatrixXcd> g(metric,n,n), h(moment,n,n);
    Map<VectorXd> values(mu,n);
    Map<MatrixXcd> vectors(v,n,n);
    int status = 0;
    try {
        if (!g.allFinite() || !h.allFinite()) status = 1;
        else {
            LLT<MatrixXcd> chol(g);
            if (chol.info() != Success) status = 4;
            else {
                MatrixXcd left = chol.matrixL().solve(h);
                MatrixXcd reduced = chol.matrixL().solve(left.adjoint());
                // 261203Cl: Hermitian part of L^-1 h L^-H, including input roundoff.
                reduced = ((reduced + reduced.adjoint()) * 0.5).eval();
                SelfAdjointEigenSolver<MatrixXcd> eig(reduced);
                if (eig.info() != Success) status = 2;
                else {
                    values = eig.eigenvalues();
                    vectors = chol.matrixU().solve(eig.eigenvectors());
                    if (!values.allFinite() || !vectors.allFinite()) status = 3;
                }
            }
        }
    } catch (const std::bad_alloc&) { status = 6; }
    catch (...) { status = 9; }
    if (status) {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        values.setConstant(nan); vectors.setConstant(std::complex<double>(nan,nan));
    }
    return status;
}
