// EigenFuncs.cpp : DLL アプリケーション用にエクスポートされる関数を定義します。
//

#include "stdafx.h"

/*----------------*/
/* EigenFuncs.cpp */
/*----------------*/
// EigenFuncs.cpp : DLL アプリケーション用にエクスポートされる関数を定義します。
//

#define EIGEN_NO_DEBUG // コード内のassertを無効化．
#define EIGEN_DONT_PARALLELIZE // 並列を無効化．
#define EIGEN_UNROLLING_LIMIT 200 // 260415Cl 追加 デフォルト110から増やしミニ行列演算のループ展開を促進
#define EIGENFUNCS_EXPORTS

//#include <complex>
#include <stdio.h>
#include <string.h>
#include <vector>
#include <bit> // 261106Ch: /fp:fast 下でも有効な非有限値判定
#include <cstdint> // 261106Ch
#include <atomic> // 261118Cl: atomic_signal_fence (判定の読み出しの順序)
#include "math.h"

#include <../Eigen/Core>
#include <../Eigen/Dense>
#include <../Eigen/Geometry>
#include <../Eigen/LU>
#include <../Eigen/Eigenvalues>
// #include <../unsupported/Eigen/MatrixFunctions> // 261106Ch: upstream renamed this tree.
#include <../contrib/Eigen/MatrixFunctions> // 261106Ch: pinned current Eigen snapshot.

#include "EigenFuncs.h"
#include "NumericBits.h" // 261118Cl 追加 (codex2 第 6 回): 判定は fast-math と LTO を切った別の翻訳単位で
#include "BlochWaveIntegral.h" // 261106Ch: 弱吸収・近縮退の厚さ積分

using namespace Eigen;
using namespace std;

const std::complex<double> two_pi_i = complex<double>(0, 2 * 3.141592653589793238462643383279);
//const size_t sizeComplex = sizeof(complex<double>);

#define Mat MatrixXcd
//縦ベクトル
#define Vec VectorXcd
//横ベクトル
#define VecR RowVectorXcd


// 261106Ch 追加: bounded factorization avoids extra overflow/underflow and
// large independent trig range-reduction errors. Bit tests survive /fp:fast.
static bool TryBuildEbsdModalPhases(int count, const dcomplex* values, double thickness, dcomplex* modal)
{
    if (count == 0) return false;
    const double origin = values[0].real();
    for (int j = 0; j < count; ++j)
    {
        const auto exponent = two_pi_i * dcomplex(values[j].real() - origin, values[j].imag()) * thickness;
        const auto realBits = bit_cast<uint64_t>(exponent.real()) & UINT64_C(0x7ff0000000000000);
        const auto imagBits = bit_cast<uint64_t>(exponent.imag()) & UINT64_C(0x7ff0000000000000);
        if (realBits == UINT64_C(0x7ff0000000000000) || imagBits == UINT64_C(0x7ff0000000000000)
            || !(abs(exponent.real()) <= 350) || !(abs(exponent.imag()) <= 1000))
            return false;
        modal[j] = exp(exponent);
    }
    return true;
}

// ===================== 261118Cl 追加 (codex2 の単位 6・7 の第 1 段: 数値の失敗を C# へ・clamp の前の生の値) =====================
// 判定はすべて「メモリから volatile の整数として読んだビット」で行う。/fp:fast (clang-cl は -ffast-math = NaN・∞ は無いと仮定) の下では、
// 値のビットを bit_cast で調べる式も NaN・∞ の判定と見抜かれて定数に畳まれる (2026-11-18 に実測: NaN の入力と +∞ の出力を Ok と返した)。
// volatile の整数の読み出しは中身を仮定できないので畳まれない。名前は DressedTail.cpp の無名名前空間と重ならないようにする
namespace
{
	// constexpr uint64_t EfExpMask = ..., EfMantMask = ..., EfAbsMask = ...; inline const volatile uint64_t* EfBits(const void* p) {...} // 261118Cl 変更前 (判定は NumericBits.cpp へ)
	// n 個の double がすべて有限か (null は有限とみなす)
	// 261118Cl 変更 (codex2 第 6 回): volatile の uint64_t で double を読む形は C++ の規格では保証されない (型の別名参照・atomic_signal_fence の効く範囲)。
	//   判定は NumericBits.cpp (Precise・LTO なし・memcpy) へ移した。変更前:
	//   if (!p) return true; std::atomic_signal_fence(std::memory_order_seq_cst); const auto q = EfBits(p);
	//   for (size_t i = 0; i < n; ++i) if ((q[i] & EfExpMask) == EfExpMask) return false; return true;
	inline bool EfAllFinite(const double* p, size_t n) { return NbAllFinite(p, n); }
	// Eigen の密な複素行列・ベクトル (連続の領域) がすべて有限か
	template <class Derived> inline bool EfAllFiniteM(const PlainObjectBase<Derived>& m) { return EfAllFinite(reinterpret_cast<const double*>(m.data()), (size_t)m.size() * 2); }
	inline void EfFillNaN(double* p, size_t n) { if (!p) return; const double q = bit_cast<double>(UINT64_C(0x7ff8000000000000)); for (size_t i = 0; i < n; ++i) p[i] = q; }
	inline void EfDiag(double* diag, int diagLength, int index, double value) { if (diag && index >= 0 && index < diagLength) diag[index] = value; }
	// 旧の EBSD の export の丸め max(0.0, sum) の意味を、メモリの上のビットで当てる。11-13 版の DLL (3 版とも) の実測: NaN・負・−0・−∞ は +0、正・+∞ はそのまま
	// (/fp:fast の下では max の NaN の扱いが機械語の順序で決まるので、共通の本体へ移した後も同じ意味になるよう明示する)
	// 261118Cl 変更 (codex2 第 6 回): NumericBits.cpp の NbLegacyClamp へ移した (変更前は volatile の uint64_t で読み書きしていた)
	inline void EfLegacyClampInPlace(double* p, int n) { NbLegacyClamp(p, n); }
	// U の対角 (LU のピボット) が厳密に 0 (±0) か非有限なら false。比 min|u_ii|/max|u_ii| を返す (判定には使わず記録だけ)
	inline bool EfPivotsOk(const PartialPivLU<Mat>& lu, double& ratio)
	{
		const auto& d = lu.matrixLU();
		double mn = INFINITY, mx = 0;
		for (Index i = 0; i < d.rows(); ++i)
		{
			// 261118Cl 変更 (codex2 第 6 回): 判定は NumericBits.cpp の NbPivotUsable (変更前は volatile の uint64_t で実部・虚部を読んでいた)
			if (!NbPivotUsable(reinterpret_cast<const double*>(&d(i, i)))) { ratio = 0; return false; } // 複素数 = 実部と虚部の double の組 (std::complex の配置の保証)
			const double a = abs(d(i, i)); mn = a < mn ? a : mn; mx = a > mx ? a : mx;
		}
		ratio = d.rows() == 0 ? 1.0 : (mx > 0 ? mn / mx : 0.0);
		return true;
	}
}

// 261118Cl 追加 (単位 7 の第 1 段): _EBSDSolver・_EBSDSolverWithTDS の本体。旧の 2 つの本体をそのまま 1 つの template へ移し、
// 最後の max(0.0, sum) だけを外して生の和を intensity・tdsIntensity へ書く。旧の export はこの後に EfLegacyClamp を当て、
// 生値の export (_EBSDSolverRaw・_EBSDSolverWithTDSRaw) はそのまま返す。式の中身 (S・CUC・λ・等間隔の累積・IntegrateBlochExponential) は旧と同じ
template <bool WithTds>
static void EbsdSolverCore(int bLen, int nAtoms, int tLen, double eigenValues[], double eigenVectors[], double alpha[], double phaseNG[], double sigma[],
	double muBack[], double tdsCoeff, double thicknesses[], double intensity[], double tdsIntensity[])
{
	if (tLen == 0) return; // 261106Ch: 空出力ポインタに算術を行わない
	if constexpr (!WithTds) { if (nAtoms == 0) { fill(intensity, intensity + tLen, 0.0); return; } } // 261106Ch: 局所源なし (旧 _EBSDSolver と同じ)
	auto vals = Map<Vec>((dcomplex*)eigenValues, bLen);
	auto C = Map<Mat>((dcomplex*)eigenVectors, bLen, bLen);
	auto a = Map<Vec>((dcomplex*)alpha, bLen);
	auto P = Map<Mat>((dcomplex*)phaseNG, nAtoms, bLen);

	// --- 弾性: S = Bᵀ diag(σ) conj(B) (S_jj' = Σ_n σ_n B_nj conj(B_nj')、260922Cl の修正の形) ---
	Mat S; // 261106Ch: nAtoms=0 は既存ABIで局所源なしを表す
	if (nAtoms > 0)
	{
		Mat B(nAtoms, bLen);
		B.noalias() = P * C * a.asDiagonal();
		Mat sigB(nAtoms, bLen);
		for (int n = 0; n < nAtoms; ++n)
			sigB.row(n).noalias() = sigma[n] * B.row(n);
		S.resize(bLen, bLen);
		S.noalias() = sigB.transpose() * B.conjugate();
	}

	// --- TDS: Mᵀ = tdsCoeff × α_j × [(C†UC)ᵀ]_jj' × conj(α_j') (260922Cl の修正の形) ---
	Mat CUC;
	if constexpr (WithTds)
	{
		auto U = Map<Mat>((dcomplex*)muBack, bLen, bLen);
		CUC.resize(bLen, bLen);
		CUC.noalias() = C.transpose() * U.transpose() * C.conjugate();
		for (int j = 0; j < bLen; ++j)
			for (int jp = 0; jp < bLen; ++jp)
				CUC(j, jp) *= tdsCoeff * a[j] * conj(a[jp]);
	}

	// λ_{jj'} = 2πi(γ_j - conj(γ_j'))
	Mat lam(bLen, bLen);
	for (int j = 0; j < bLen; ++j)
		for (int jp = 0; jp < bLen; ++jp)
			lam(j, jp) = two_pi_i * (vals[j] - conj(vals[jp]));

	// 等間隔判定 (260922Cl: 全点で t_k = (k+1)·t_0 を確認する)
	bool isUniform = tLen >= 2;
	for (int t = 1; isUniform && t < tLen; ++t)
		isUniform = abs(thicknesses[t] - (t + 1) * thicknesses[0]) <= 1e-9 * (t + 1) * abs(thicknesses[0]);

	if (isUniform && tLen > 1)
	{
		double dt = thicknesses[0];
		Mat expStep(bLen, bLen);
		for (int j = 0; j < bLen; ++j)
		{
			expStep(j, j) = exp(lam(j, j) * dt);
			for (int jp = j + 1; jp < bLen; ++jp)
			{
				auto v = exp(lam(j, jp) * dt);
				expStep(j, jp) = v;
				expStep(jp, j) = conj(v);
			}
		}
		Mat expAccum = expStep;
		for (int t = 0; t < tLen; ++t)
		{
			double thick = thicknesses[t];
			double sumSReal = 0, sumMReal = 0;
			for (int j = 0; j < bLen; ++j)
			{
				auto l = lam(j, j);
				dcomplex F = IntegrateBlochExponential(l, thick, expAccum(j, j)); // 261106Ch
				if (nAtoms > 0) sumSReal += (S(j, j) * F).real(); // 261106Ch
				if constexpr (WithTds) sumMReal += (CUC(j, j) * F).real();
			}
			for (int j = 0; j < bLen; ++j)
				for (int jp = j + 1; jp < bLen; ++jp)
				{
					auto l = lam(j, jp);
					dcomplex F = IntegrateBlochExponential(l, thick, expAccum(j, jp)); // 261106Ch
					if (nAtoms > 0) sumSReal += 2.0 * (S(j, jp) * F).real(); // 261106Ch
					if constexpr (WithTds) sumMReal += 2.0 * (CUC(j, jp) * F).real();
				}
			intensity[t] = sumSReal; // 261118Cl: 生の和 (旧は max(0.0, sumSReal))
			if constexpr (WithTds) tdsIntensity[t] = sumMReal;
			if (t < tLen - 1)
				expAccum.array() *= expStep.array();
		}
	}
	else
	{
		vector<dcomplex> modal(bLen); // 261106Ch: 非等間隔深さの指数を O(N) 回へ。関数内バッファのみ
		for (int t = 0; t < tLen; ++t)
		{
			double thick = thicknesses[t];
			const bool factored = TryBuildEbsdModalPhases(bLen, vals.data(), thick, modal.data()); // 261106Ch
			double sumSReal = 0, sumMReal = 0;
			for (int j = 0; j < bLen; ++j)
			{
				auto l = lam(j, j);
				dcomplex F = IntegrateBlochExponential(l, thick, factored ? modal[j] * conj(modal[j]) : exp(l * thick)); // 261106Ch
				if (nAtoms > 0) sumSReal += (S(j, j) * F).real(); // 261106Ch
				if constexpr (WithTds) sumMReal += (CUC(j, j) * F).real();
			}
			for (int j = 0; j < bLen; ++j)
				for (int jp = j + 1; jp < bLen; ++jp)
				{
					auto l = lam(j, jp);
					dcomplex F = IntegrateBlochExponential(l, thick, factored ? modal[j] * conj(modal[jp]) : exp(l * thick)); // 261106Ch
					if (nAtoms > 0) sumSReal += 2.0 * (S(j, jp) * F).real(); // 261106Ch
					if constexpr (WithTds) sumMReal += 2.0 * (CUC(j, jp) * F).real();
				}
			intensity[t] = sumSReal; // 261118Cl: 生の和
			if constexpr (WithTds) tdsIntensity[t] = sumMReal;
		}
	}
}

// 261203Cl 追加: 複素の一般の固有値分解 (Eigen の ComplexEigenSolver) の共通の入口。次元が 256 の倍数のときだけ、Schur の作業行列 T を
//   (dim+1)×dim のバッファの上の dim 行 (列の間隔 dim+1) に置いて解く (同梱の Eigen の in-place の Ref 版。T はそのバッファの中で更新される)。
//   列の間隔 dim×16 B が 4,096 B の倍数だと QR の反復の読み書きがキャッシュの同じ組に集まり、両隣の次元の 3.2〜3.4 倍かかっていた
//   (Si768 の QR 2,614 → 629 ms。作者 12-03 の決定、codex2 zgeev 第 3 回 .project-guidance/reports/codex2_261203_zgeev/report_z3.md)。
//   数学の次元・入力・固有対は同じ (差は丸めの誤差の範囲)。失敗 (未収束) のときは λ・V を quiet NaN で埋める (旧の生の入口は未初期化の値を写していた)
#ifdef RECIPRO_ZGEEV
extern "C" int zwork(int n);
extern "C" int zsolve(int n,const dcomplex* a,dcomplex* w,dcomplex* v,
    dcomplex* scratch,dcomplex* work,int len,double* rw);
// static constexpr int EfZgeevMinDim = 384; // 261203Cl 追加: 実効の次元で分岐する (261203Cl 変更前)
static constexpr int EfZgeevMinDim = 320; // 261203Cl 変更: 384 → 320 (作者の回答 12-03 22:0x)。report_z10.md ④ で N 320〜383 の全条件 (Si・Au、外1/4/32、AVX2・AVX512) の
//   ZGEEV / Eigen は 0.340〜0.849 (15 % 以上の差)。288 は最悪 0.939、240・256 は勝ち負けが割れたので下げない。測ったのは 1 台 (Ryzen 9 9950X)
//   根拠 (report_z6.md §2、AVX512 の親・同じ入口): Si384 は Eigen 124.0 → 固定核 85.3 ms、外 32 並列は 1,082 → 416 ms。
//   261203Cl: N=240～384 の Si・Au、外1/4/32の同一親比較は report_z10.md を参照。256 では Eigen の列間隔対策を有効にした。
//   261203Cl 変更前: 384 未満はこの固定物 (F-s) では測っていない。下げるなら N = 240〜352 を測ってから (貸出の 1 枚の確保が小さな N の多数並列で割に合うかも見る)。
//   動かすときは、自己検査の nBig (Crystallography の NativeWrapper.NumericSelfTest.cs 項目 8) と xUnit NativeFixedKernelTests の境目の 3 点 (いまは 319・320・321) も一緒に動かす。
#endif
struct EfComplexEvd
{
    int status = EF_OK; // 261203Cl 追加: 固定核の状態を全入口へ返す
    int backend = 0; // 261203Cl 追加: この計算に使った実装 (0 = Eigen、1 = 同梱の ZGEEV が成功)。_EigenSolverChecked が diag[4] に返す
	ComputationInfo info = Success;
	VectorXcd values;
	MatrixXcd vectors;
	// forceNoConv = 試験専用 (EF_TEST_FORCE_NOCONV、収束しない場合の対照)。in-place の Ref 版は構築と同時に解くので、この場合だけは従来の形で解く
	void compute(int dim, const dcomplex* a, bool forceNoConv = false)
	{
#ifdef RECIPRO_ZGEEV
        if (dim >= EfZgeevMinDim && !forceNoConv) { // 261203Cl 追加
            values.resize(dim); vectors.resize(dim,dim);
            int len = zwork(dim);
            if (len > 0) {
                MatrixXcd scratch(dim,dim); VectorXcd work(len); VectorXd rw(2 * Eigen::Index(dim));
                status = zsolve(dim,a,values.data(),vectors.data(),scratch.data(),work.data(),len,rw.data());
                if (status == EF_OK) backend = 1; // 261203Cl 追加
            } else status = EF_FAIL_ARGS;
            if (status != EF_OK) {
                info = NumericalIssue;
                EfFillNaN(reinterpret_cast<double*>(values.data()),2ULL*dim);
                EfFillNaN(reinterpret_cast<double*>(vectors.data()),2ULL*dim*dim);
            }
            return;
        }
#endif
		if (dim % 256 == 0 && !forceNoConv)
		{
			MatrixXcd buffer(dim + 1, dim);
			auto t = buffer.topRows(dim);
			t = Map<const MatrixXcd>(a, dim, dim);
			ComplexEigenSolver<Ref<MatrixXcd>> solver(t, true);
			Take(dim, solver);
			return;
		}
		ComplexEigenSolver<MatrixXcd> solver;
		if (forceNoConv) solver.setMaxIterations(0);
		solver.compute(Map<const MatrixXcd>(a, dim, dim));
		Take(dim, solver);
	}
private:
	template <class Solver> void Take(int dim, const Solver& solver)
	{
		info = solver.info();
		if (info == Success) { values = solver.eigenvalues(); vectors = solver.eigenvectors(); return; } // NoConvergence では固有値・固有ベクトルは未初期化のまま
		const double q = bit_cast<double>(UINT64_C(0x7ff8000000000000));
		values = VectorXcd::Constant(dim, dcomplex(q, q));
		vectors = MatrixXcd::Constant(dim, dim, dcomplex(q, q));
	}
};

// 261118Cl 追加 (単位 6): 検査つきの EVD・LU の共通の段。A (dim×dim) の有限性 → EVD の info → λ・V の有限性。失敗の状態を返す (成功なら EF_OK)
// static int EfCheckedEvd(int dim, const double* mat, int flags, ComplexEigenSolver<Mat>& solver) // 261203Cl 変更前 (6 行: setMaxIterations → compute(Map) → info → 有限性)
// 261203Cl 変更: EVD は EfComplexEvd で (次元が 256 の倍数なら Schur の作業行列の列の間隔を広げる)
static int EfCheckedEvd(int dim, const double* mat, int flags, EfComplexEvd& solver)
{
	if (!EfAllFinite(mat, (size_t)dim * dim * 2)) return EF_FAIL_NONFINITE_INPUT;
	solver.compute(dim, (const dcomplex*)mat, (flags & EF_TEST_FORCE_NOCONV) != 0); // 試験専用の旗: 収束しない場合の対照
	if (solver.status != EF_OK) return solver.status; // 261203Cl 追加
	if (solver.info != Success) return EF_FAIL_EVD_NOCONV;
	if (!EfAllFiniteM(solver.values) || !EfAllFiniteM(solver.vectors)) return EF_FAIL_NONFINITE_EIGEN;
	return EF_OK;
}

// 261118Cl 追加: ‖AV − VΛ‖_F / (‖A‖_F ‖V‖_F) (検証の旗のときだけ、O(N³))
// static double EfEvdResidual(int dim, const double* mat, const ComplexEigenSolver<Mat>& solver) // 261203Cl 変更前 (V = solver.eigenvectors()、Λ = solver.eigenvalues())
static double EfEvdResidual(int dim, const double* mat, const EfComplexEvd& solver) // 261203Cl 変更
{
	auto A = Map<Mat>((dcomplex*)mat, dim, dim);
	const auto& V = solver.vectors;
	const double den = A.norm() * V.norm();
	return den > 0 ? (A * V - V * solver.values.asDiagonal()).norm() / den : 0.0;
}

extern "C" {
	//行列c0~c3をr0~r3の割合でブレンドする
	EIGEN_FUNCS_API void _Blend(int dim, double c0[], double c1[], double c2[], double c3[], double r0, double r1, double r2, double r3, double result[])
	{
		auto _c0 = Map<VectorXd>(c0, dim);
		auto _c1 = Map<VectorXd>(c1, dim);
		auto _c2 = Map<VectorXd>(c2, dim);
		auto _c3 = Map<VectorXd>(c3, dim);
		Map<VectorXd>(result, dim).noalias() = r0 * _c0 + r1 * _c1 + r2 * _c2 + r3 * _c3;
	}

	//行列c0~c3をr0~r3の割合でブレンドし、自己共役を得る
	EIGEN_FUNCS_API void _BlendAndConjugate(int dim, double c0[], double c1[], double c2[], double c3[], double r0, double r1, double r2, double r3, double result[])
	{
		auto _c0 = Map<Vec>((dcomplex*)c0, dim);
		auto _c1 = Map<Vec>((dcomplex*)c1, dim);
		auto _c2 = Map<Vec>((dcomplex*)c2, dim);
		auto _c3 = Map<Vec>((dcomplex*)c3, dim);
		Map<Vec>((dcomplex*)result, dim).noalias() = r0 * _c0.conjugate() + r1 * _c1.conjugate() + r2 * _c2.conjugate() + r3 * _c3.conjugate();

	}

	//STEMの非弾性散乱電子強度の計算用の特殊関数
	EIGEN_FUNCS_API void _BlendAdJointMul_Mul_Mul(int dim, double c0[], double c1[], double c2[], double c3[], double r0, double r1, double r2, double r3, double mat2[], double mat3[], double result[])
	{
		auto _c0 = Map<Mat>((dcomplex*)c0, dim, dim);
		auto _c1 = Map<Mat>((dcomplex*)c1, dim, dim);
		auto _c2 = Map<Mat>((dcomplex*)c2, dim, dim);
		auto _c3 = Map<Mat>((dcomplex*)c3, dim, dim);
		auto _m2 = Map<Mat>((dcomplex*)mat2, dim, dim);
		auto _m3 = Map<Mat>((dcomplex*)mat3, dim, dim);
		Map<Mat>((dcomplex*)result, dim, dim).noalias() = (r0 * _c0 + r1 * _c1 + r2 * _c2 + r3 * _c3).adjoint() * _m2 * _m3;
	}

	//STEMの非弾性散乱電子強度の計算用の特殊関数
	EIGEN_FUNCS_API void _AdJointMul_Mul_Mul(int dim, double mat1[], double mat2[], double mat3[], double result[])
	{
		auto _mat1 = Map<Mat>((dcomplex*)mat1, dim, dim);
		auto _mat2 = Map<Mat>((dcomplex*)mat2, dim, dim);
		auto _mat3 = Map<Mat>((dcomplex*)mat3, dim, dim);
		Map<Mat>((dcomplex*)result, dim, dim).noalias() = _mat1.adjoint() * _mat2 * _mat3;
	}

	//STEM用の特殊関数. 透過係数を求める
	EIGEN_FUNCS_API void _GenerateTC1(int dim, double thickness, double _kg_z[], double _val[], double _vec[], double _tc_k[])
	{
		auto val = (dcomplex*)_val;

		Vec exp_kgz = Vec(dim);
		Vec exp_val = Vec(dim);

		for (int i = 0; i < dim; ++i)
		{
			exp_kgz[i] = exp(two_pi_i * thickness * _kg_z[i]);
			exp_val[i] = exp(two_pi_i * thickness * val[i]);
		}
		auto m = Map<Mat>((dcomplex*)_vec, dim, dim);
		Map<Vec>((dcomplex*)_tc_k, dim).noalias() = exp_kgz.asDiagonal() * m * exp_val;
	}

	//STEM用の特殊関数. 透過係数を求める (260610Cl 追加: _GenerateTC1 の改良版)
	// 旧 _GenerateTC1 は呼び出しごとに Eigen Vec を2本 heap 確保し、exp_kgz.asDiagonal()*m*exp_val の
	// 左結合評価で一時行列が生じ得た。thread_local workspace 再利用 + a⊙(M·b) の評価順に変更 (数学的に同一、丸めのみ僅差)
	EIGEN_FUNCS_API void _GenerateTC1B(int dim, double thickness, double _kg_z[], double _val[], double _vec[], double _tc_k[])
	{
		static thread_local std::vector<dcomplex> work;
		if ((int)work.size() < dim)
			work.resize(dim);

		auto val = (dcomplex*)_val;
		for (int i = 0; i < dim; ++i)
			work[i] = exp(two_pi_i * thickness * val[i]);

		auto tc = (dcomplex*)_tc_k;
		Map<Vec>(tc, dim).noalias() = Map<Mat>((dcomplex*)_vec, dim, dim) * Map<Vec>(work.data(), dim);
		for (int i = 0; i < dim; ++i)
			tc[i] *= exp(two_pi_i * thickness * _kg_z[i]);
	}

	//STEMの非弾性散乱を q 単位で一括計算 (260610Cl 追加)
	// W = Uq(dim×dim) × TC_sub(dim×entryCount) を列タイル GEMM で計算し、エントリ e ごとに
	//   tmp = Σ_m r4[4e+m]·dot(conj(tcAll列 n4[4e+m]), W列e)   (Eigen の dot は第1引数を共役する)
	// を取り、sumD[d] += tmp·lenzAll[e·lDim+d] まで native 内で完結する。
	// 旧経路 (_BlendAndConjugate + _RowVec_SqMat_ColVec をエントリごとに P/Invoke 2回) と
	// 総和順序の入れ替えのみで数学的に等価。GEMV (メモリバウンド) の列挙を GEMM (高計算強度) に置き換える。
	EIGEN_FUNCS_API void _STEM_InelasticQ(int dim, int lDim, int entryCount,
		double _Uq[], double _tcAll[], int kIndices[], int n4[], double r4[], double _lenzAll[], double _sumD[])
	{
		// constexpr int TILE = 64; // 261210Cl 変更前
		// 261210Cl 変更 (作者の指示「高速化の道を」、codex2 第 15・16 回): 列の区画の幅を基底の本数 dim で二段に、呼び出しごとに決める。
		//  区画ごとに Eigen の行列積を呼び直し、そのたびに Uq (dim×dim) を詰め直す。BetheBench の実測 (Si [001]、div 132、80 スライス、InelasticQ の秒、
		//  Ryzen 9 9950X・32 スレッド。.project-guidance/reports/codex2_261209_reference/results_261209.md (ab)・(ac)):
		//   本数   幅 64   幅 1024 (または 512)
		//   205    19.1    29.1 (512)
		//   273    44.6    49.5
		//   305    50.5    56.2 (512)
		//   357    98.5    55.4
		//   385   116.6    65.1
		//   437   138.0    86.2
		//  切替は本数で決まり、HOLZ の両側かどうかには依らない。305 と 357 の間で幅 64 が急に遅くなる (N² の比を超える)。
		//  理由は未確定: スレッドを 8 本 (L3 の取り分 4 倍) にすると 357 本の差は 1.78 倍 → 1.39 倍に縮むので、L3 の奪い合いは一部の説明にとどまる。
		//  Eigen の kc の分割 (この機械で 208) は 305 本でも 357 本でも同じ回数なので説明にならない。しきい値 336 は未測定の帯の中に置いた値。
		//  環境変数 RECIPRO_STEM_TILE (正の整数) で幅を固定できる (計測用、プロセスの初めに一度だけ読む)。確保は min(幅, entryCount) 列。数値は幅に依らず丸めの範囲で同じ
		static const int tileEnv = [] { const char* s = std::getenv("RECIPRO_STEM_TILE"); int v = s ? std::atoi(s) : 0; return v > 0 ? v : 0; }();
		// const int tileWidth = tileEnv > 0 ? tileEnv : (dim >= 336 ? 1024 : 64); // 261211Cl 変更前
		// 261211Cl 変更: 境目を 336 → 324。幅 64 は AVX-512 の DLL で本数 325 から上がずっと遅い (1 スレッド 113〜131 → 75〜90 GFLOP/s、323 と 325 の間で段差)。
		//  幅 1024・256 には段差が無い。製品の経路 (Si [001]、div 132、32 スレッド、InelasticQ の秒): 329 本 幅 64 28.1〜28.5 → 幅 1024 16.9〜17.7、
		//  305 本 13.3〜13.5 → 12.4〜13.2、297 本 16.4 → 14.7、Au 305 本 6.3 → 7.2 (324 本未満は勝ち負けが混ざるので 64 のまま)。
		//  AVX2 の DLL には段差が無く、幅はほとんど効かない (329 本 23〜24 s・433 本 39〜42 s)。
		//  記録 .project-guidance/reports/codex2_261209_reference/results_261209.md (ap)、走査は tools/BetheBench の gemmscan
		const int tileWidth = tileEnv > 0 ? tileEnv : (dim >= 324 ? 1024 : 64);
		const int TILE = entryCount < tileWidth ? (entryCount > 0 ? entryCount : 1) : tileWidth;
		static thread_local std::vector<dcomplex> tcTile, wTile;
		// if ((int)tcTile.size() < dim * TILE) // 261210Cl 変更前
		if (tcTile.size() < (size_t)dim * TILE) // 261210Cl 変更: 大きい幅で int の積があふれないように
		{
			tcTile.resize((size_t)dim * TILE);
			wTile.resize((size_t)dim * TILE);
		}

		auto U = Map<Mat>((dcomplex*)_Uq, dim, dim);
		auto tcAll = (dcomplex*)_tcAll;
		auto lenzAll = (dcomplex*)_lenzAll;
		auto sumD = (dcomplex*)_sumD;

		for (int e0 = 0; e0 < entryCount; e0 += TILE)
		{
			const int cols = entryCount - e0 < TILE ? entryCount - e0 : TILE;
			for (int c = 0; c < cols; ++c)//対象 k 列を連続バッファへ pack (コスト O(dim·cols) ≪ GEMM O(dim²·cols))
				memcpy(tcTile.data() + (size_t)c * dim, tcAll + (size_t)kIndices[e0 + c] * dim, sizeof(dcomplex) * dim);

			Map<Mat> TC(tcTile.data(), dim, cols);
			Map<Mat> W(wTile.data(), dim, cols);
			W.noalias() = U * TC;

			for (int c = 0; c < cols; ++c)
			{
				const int e = e0 + c;
				auto w = W.col(c);
				dcomplex tmp(0, 0);
				for (int m = 0; m < 4; ++m)
				{
					auto tcn = Map<Vec>(tcAll + (size_t)n4[e * 4 + m] * dim, dim);
					tmp += r4[e * 4 + m] * tcn.dot(w);//dot = Σ conj(tc_n)·w
				}
				for (int d = 0; d < lDim; ++d)
					sumD[d] += tmp * lenzAll[(size_t)e * lDim + d];
			}
		}
	}

	//STEM用の特殊関数. 透過係数を求める
	EIGEN_FUNCS_API void _GenerateTC2(int dim, double thickness, double _kg_z[], double _val[], double _vec[], double _tc_k[], double _tc_kq[])
	{
		auto val = (dcomplex*)_val;

		Vec exp_kgz = Vec(dim);
		Vec exp_val = Vec(dim);

		for (int i = 0; i < dim; ++i)
		{
			exp_kgz[i] = exp(two_pi_i * thickness * _kg_z[i]);
			exp_val[i] = exp(two_pi_i * thickness * val[i]);
		}
		auto m = Map<Mat>((dcomplex*)_vec, dim, dim);
		auto res = exp_kgz.asDiagonal() * m * exp_val;

		Map<Vec>((dcomplex*)_tc_k, dim).noalias() = res;
		Map<Vec>((dcomplex*)_tc_kq, dim).noalias() = res.conjugate();
	}

	//横ベクトル×正方行列×縦ベクトルの掛算. STEMの非弾性散乱を求めるときに使用
	EIGEN_FUNCS_API void _RowVec_SqMat_ColVec(int dim, double rowVec[], double sqMat[], double colVec[], double _result[])
	{
		auto rV = Map<VecR>((dcomplex*)rowVec, dim);
		auto m = Map<Mat>((dcomplex*)sqMat, dim, dim);
		auto cV = Map<Vec>((dcomplex*)colVec, dim);
		Map<Mat>((dcomplex*)_result, 1, 1).noalias() = rV * m * cV;
	}

	//横ベクトル×正方行列×縦ベクトルの掛算. STEMの非弾性散乱を求めるときに使用
	EIGEN_FUNCS_API void _SqMat_ColVec(int dim, double sqMat[], double colVec[], double _result[])
	{
		auto m = Map<Mat>((dcomplex*)sqMat, dim, dim);
		auto cV = Map<Vec>((dcomplex*)colVec, dim);
		Map<Vec>((dcomplex*)_result, dim).noalias() = m * cV;
	}

	EIGEN_FUNCS_API void _STEM_INEL1(int dim, double rowVec[], int n[], double r[], double sqMat[], double colVec[], double _result[])
	{
		auto rV1 = Map<VecR>((dcomplex*)(rowVec + n[0] * dim * 2), dim);
		auto rV2 = Map<VecR>((dcomplex*)(rowVec + n[1] * dim * 2), dim);
		auto rV3 = Map<VecR>((dcomplex*)(rowVec + n[2] * dim * 2), dim);
		auto rV4 = Map<VecR>((dcomplex*)(rowVec + n[3] * dim * 2), dim);
		auto m = Map<Mat>((dcomplex*)sqMat, dim, dim);
		auto cV = Map<Vec>((dcomplex*)colVec, dim);
		// 260602Cl 修正: 従来は blend に共役が無く、managed の BlendAndConjugate (各 c を共役してブレンド) + RowVec_SqMat_ColVec
		// 経路と数値不一致だった。r は実数なので conj(Σ r_k rV_k) = Σ r_k conj(rV_k)。各行ベクトルを共役してブレンドし、
		// _BlendAndConjugate (= r0*c0.conjugate()+…) と同形にする。これで 2 つの P/Invoke を 1 つに融合できる。
		// Map<Mat>((dcomplex*)_result, 1, 1).noalias() = (r[0] * rV1 + r[1] * rV2 + r[2] * rV3 + r[3] * rV4) * m * cV; // 260602Cl 変更前 (共役なし)
		Map<Mat>((dcomplex*)_result, 1, 1).noalias() = (r[0] * rV1.conjugate() + r[1] * rV2.conjugate() + r[2] * rV3.conjugate() + r[3] * rV4.conjugate()) * m * cV;
	}

	//複素非対称行列のmat1とmat2の要素ごとの掛算(アダマール積)を取る
	EIGEN_FUNCS_API void _PointwiseMultiply(int dim, double mat1[], double mat2[], double result[])
	{
		auto m1 = Map<Mat>((dcomplex*)mat1, dim, dim);
		auto m2 = Map<Mat>((dcomplex*)mat2, dim, dim);
		Map<Mat>((dcomplex*)result, dim, dim).noalias() = m1.cwiseProduct(m2);
	}

	//複素行列のmat1を共役転値して、mat2に掛ける
	EIGEN_FUNCS_API void _AdjointAndMultiply(int dim, double mat1[], double mat2[], double result[])
	{
		auto m1 = Map<Mat>((dcomplex*)mat1, dim, dim);
		auto m2 = Map<Mat>((dcomplex*)mat2, dim, dim);
		Map<Mat>((dcomplex*)result, dim, dim).noalias() = m1.adjoint() * m2;
	}

	//複素行列同士の乗算を求める
	EIGEN_FUNCS_API void _MultiplyMM(int dim, double mat1[], double mat2[], double result[])
	{
		auto m1 = Map<Mat>((dcomplex*)mat1, dim, dim);
		auto m2 = Map<Mat>((dcomplex*)mat2, dim, dim);
		Map<Mat>((dcomplex*)result, dim, dim).noalias() = m1 * m2;
	}

	//複素行列同士の乗算を求める
	EIGEN_FUNCS_API void _MultiplyMMM(int dim, double mat1[], double mat2[], double mat3[], double result[])
	{
		auto m1 = Map<Mat>((dcomplex*)mat1, dim, dim);
		auto m2 = Map<Mat>((dcomplex*)mat2, dim, dim);
		auto m3 = Map<Mat>((dcomplex*)mat3, dim, dim);
		Map<Mat>((dcomplex*)result, dim, dim).noalias() = m1 * m2 * m3;
	}

	//実数行列同士の乗算を求める
	EIGEN_FUNCS_API void _MultiplyMM_Real(int dim, double mat1[], double mat2[], double result[])
	{
		auto m1 = Map<MatrixXd>((double*)mat1, dim, dim);
		auto m2 = Map<MatrixXd>((double*)mat2, dim, dim);
		Map<MatrixXd>((double*)result, dim, dim).noalias() = m1 * m2;
	}

	//複素行列と複素ベクトルの乗算を求める
	EIGEN_FUNCS_API void _MultiplyMV(int dim, double mat[], double vec[], double result[])
	{
		auto m = Map<Mat>((dcomplex*)mat, dim, dim);
		auto v = Map<Vec>((dcomplex*)vec, dim);
		Map<Vec>((dcomplex*)result, dim).noalias() = m * v;
	}

	//複素ベクトル同士の乗算を求める
	EIGEN_FUNCS_API void _MultiplyVV(int dim, double vec1[], double vec2[], double result[])
	{
		auto v1 = Map<VecR>((dcomplex*)vec1, dim);
		auto v2 = Map<Vec>((dcomplex*)vec2, dim);
		Map<Mat>((dcomplex*)result, 1, 1).noalias() = v1 * v2;
	}

	//複素数と複素ベクトルの乗算を求める
	EIGEN_FUNCS_API void _MultiplySV(int dim, double real, double imag, double vec[], double result[])
	{
		auto s = dcomplex(real, imag);
		auto v = Map<Vec>((dcomplex*)vec, dim);
		Map<Vec>((dcomplex*)result, dim).noalias() = s * v;
	}

	//ベクトル同士の加算を求める. 実数と複素数の両方いける
	EIGEN_FUNCS_API void _AddVV(int dim, double vec1[], double vec2[], double result[])
	{
		auto v1 = Map<VectorXd>(vec1, dim);
		auto v2 = Map<VectorXd>(vec2, dim);
		Map<VectorXd>(result, dim).noalias() = v1 + v2;
	}

	//複素ベクトル同士の要素ごとの除算を求める
	EIGEN_FUNCS_API void _DivideVV(int dim, double vec1[], double vec2[], double result[])
	{
		auto v1 = Map<Vec>((dcomplex*)vec1, dim);
		auto v2 = Map<Vec>((dcomplex*)vec2, dim);

		auto res = (dcomplex*)result;

		for (int i = 0; i < dim; i++)
			res[i] = v1[i] / v2[i];
	}

	//複素ベクトル同士の減算を求める. 実数と複素数の両方いける
	EIGEN_FUNCS_API void _SubtractVV(int dim, double vec1[], double vec2[], double result[])
	{
		auto v1 = Map<VectorXd>(vec1, dim);
		auto v2 = Map<VectorXd>(vec2, dim);
		Map<VectorXd>(result, dim).noalias() = v1 - v2;
	}

	//複素非対称行列の逆行列を求める
	EIGEN_FUNCS_API void _Inverse(int dim, double mat[], double inverse[])
	{
		Map<Mat>((dcomplex*)inverse, dim, dim).noalias() = Map<Mat>((dcomplex*)mat, dim, dim).inverse();
	}

	//PartialPivLuSolve
	EIGEN_FUNCS_API void _PartialPivLuSolve(int dim, double mat[], double vec[], double result[])
	{
		auto m = Map<Mat>((dcomplex*)mat, dim, dim);
		auto v = Map<Vec>((dcomplex*)vec, dim);
		Map<Vec>((dcomplex*)result, dim).noalias() = m.partialPivLu().solve(v);
	}

	//複素非対称行列の固有値、固有ベクトルを求める
	EIGEN_FUNCS_API void _EigenSolver(int dim, double mat[], double eigenValues[], double eigenVectors[])
	try {
		// ComplexEigenSolver<Mat> solver(Map<Mat>((dcomplex*)mat, dim, dim)); // 261203Cl 変更前
		EfComplexEvd solver; solver.compute(dim, (const dcomplex*)mat); // 261203Cl 変更: 256 の倍数の次元の遅さの対処 (EfComplexEvd)
		Map<Vec>((dcomplex*)eigenValues, dim).noalias() = solver.values;
		Map<Mat>((dcomplex*)eigenVectors, dim, dim).noalias() = solver.vectors;
	} catch (const std::bad_alloc&) { /* 261203Cl 変更: legacy の失敗出力 */ EfFillNaN(eigenValues,2ULL*dim); EfFillNaN(eigenVectors,2ULL*dim*dim); }

	//複素非対称行列の行列指数を求める
	EIGEN_FUNCS_API void _MatrixExponential(int dim, double mat[], double results[])
	{
		Map<Mat>((dcomplex*)results, dim, dim).noalias() = Map<MatrixXcd>((dcomplex*)mat, dim, dim).exp();
		//memcpy(results, Map<MatrixXcd>((dcomplex*)mat, dim, dim).exp().eval().data(), sizeComplex * dim * dim);//上の書き方でいいのか、未検証
	}

	//CBEDソルバー
	EIGEN_FUNCS_API void _CBEDSolver_Eigen(int dim, double potential[], double psi0[], int tDim, double thickness[], double result[])
	try {
		// ComplexEigenSolver<Mat> solver(Map<Mat>((dcomplex*)potential, dim, dim)); // 261203Cl 変更前 (3 行。values = solver.eigenvalues()、V = solver.eigenvectors())
		// auto values = solver.eigenvalues();
		// Mat vectors = solver.eigenvectors() * solver.eigenvectors().partialPivLu().solve(Map<Vec>((dcomplex*)psi0, dim)).asDiagonal();
		EfComplexEvd solver; solver.compute(dim, (const dcomplex*)potential); // 261203Cl 変更: 256 の倍数の次元の遅さの対処 (EfComplexEvd)
        if (solver.status != EF_OK) {
            EfFillNaN(result,2ULL*dim*tDim);
            return;
        }
		const auto& values = solver.values;
		Mat vectors = solver.vectors * solver.vectors.partialPivLu().solve(Map<Vec>((dcomplex*)psi0, dim)).asDiagonal();

		Mat gamma = Mat(dim, tDim);
		for (int t = 0; t < tDim; ++t)
		{
			const auto coeff2 = two_pi_i * thickness[t];
			for (int g = 0; g < dim; ++g)
				gamma(g, t) = exp(values[g] * coeff2);
		}

		Map<Mat>((dcomplex*)result, dim, tDim).noalias() = vectors * gamma;
	} catch (const std::bad_alloc&) { /* 261203Cl 変更: legacy の失敗出力 */ EfFillNaN(result,2ULL*dim*tDim); }

	//CBEDソルバー. 固有値、固有ベクトル、αも返す
	EIGEN_FUNCS_API void _CBEDSolver_Eigen2(int dim, double potential[], double psi0[], int tDim, double thickness[], double Values[], double Vectors[], double Alphas[], double Tg[])
	try {
		auto vals = Map<Vec>((dcomplex*)Values, dim);
		auto vecs = Map<Mat>((dcomplex*)Vectors, dim, dim);
		auto alphas = Map<Vec>((dcomplex*)Alphas, dim);
		auto tg = Map<Mat>((dcomplex*)Tg, dim, tDim);

		// ComplexEigenSolver<Mat> solver(Map<Mat>((dcomplex*)potential, dim, dim)); // 261203Cl 変更前 (3 行)
		// vals.noalias() = solver.eigenvalues();
		// vecs.noalias() = solver.eigenvectors();
		EfComplexEvd solver; solver.compute(dim, (const dcomplex*)potential); // 261203Cl 変更: 256 の倍数の次元の遅さの対処 (EfComplexEvd)
        if (solver.status != EF_OK) {
            EfFillNaN(Values,2ULL*dim); EfFillNaN(Vectors,2ULL*dim*dim);
            EfFillNaN(Alphas,2ULL*dim); EfFillNaN(Tg,2ULL*dim*tDim);
            return;
        }
		vals.noalias() = solver.values;
		vecs.noalias() = solver.vectors;
		alphas.noalias() = vecs.partialPivLu().solve(Map<Vec>((dcomplex*)psi0, dim));
		Vec gamma_alpha = Vec(dim);
		for (int t = 0; t < tDim; ++t)
		{
			const auto coeff2 = two_pi_i * thickness[t];
			for (int g = 0; g < dim; ++g)
				gamma_alpha[g] = exp(vals[g] * coeff2) * alphas[g];
			tg.col(t).noalias() = vecs * gamma_alpha;
		}
	} catch (const std::bad_alloc&) { /* 261203Cl 変更: legacy の失敗出力 */ EfFillNaN(Values,2ULL*dim); EfFillNaN(Vectors,2ULL*dim*dim); EfFillNaN(Alphas,2ULL*dim); EfFillNaN(Tg,2ULL*dim*tDim); }

	// 260704Cl 追加: Hermitian化 + 吸収摂動 CBED ソルバー (ReciPro_BetheMethod高速化提案.md §8 Phase H0 検証用)
	// 260829Cl 変更: managed getEigenMatrix の P 除算が列割り M = B̃D_P⁻¹ から行割り A = D_P⁻¹B̃ へ修正されたのに追随し、
	//   √P 変換の向きを反転 (At の si/sj、ψ0 側の ×√P、出力側の ÷√P の 3 箇所)。対称化後の S = D_P^{-1/2}B̃D_P^{-1/2}
	//   自体は両規約で同一なので、H/H'/摂動機構は無変更。
	// 入力は現行 getEigenMatrix の出力そのまま A = D_P⁻¹·(M+D_Q) (column-major, 行割り, 非Hermitian) と対角 P (>0 必須, 呼び出し側で保証)。
	// 対称化 Ã(i,j) = A(i,j)·√(P_i/P_j) は H + iH' (H, H' とも厳密に Hermitian; U(-g)=conj(U(g)) による) に分解でき、
	// SelfAdjointEigenSolver(H) の実固有値 γ_j とユニタリ W に吸収 H' を摂動として載せる。
	// ψ(t) = D_P^{-1/2} W diag(exp(2πiλ_j t)) α,  α = W^H D_P^{+1/2} ψ0 (W ユニタリのため LU 不要)。
	// perturb: 0 = 摂動なし (吸収完全無視, 比較用)
	//          1 = 対角 1 次摂動 λ_j = γ_j + i·w_j^H H' w_j (準縮退で破綻し得る)
	//          2 = 準縮退クラスター摂動: E = W^H H' W を作り、ペア条件 clusterTol·|E_jk| > γ_k−γ_j (結合強度 vs gap)
	//              を満たす固有値区間をクラスター化し、クラスター内 m×m 行列 diag(γ_C) + i·E_C を厳密対角化
	//              (縮退摂動論の標準処方)。W_C ← W_C·V_C, α_C ← V_C⁻¹·α_C で固有対も更新 (V_C は非ユニタリになり得る)
	//          3 = 2 に加えクラスタ外ペアの固有ベクトル 1 次補正 + 固有値 2 次補正 (RS 摂動論):
	//              U = blockdiag(V_C) + C, C_kj = (iE)_kj/(γ_j−γ_k) (別クラスタペアのみ)、
	//              λ_j −= Σ_k |E_jk|²/(γ_j−γ_k) (単独列のみ, 実シフト)。V = W·U, α = U⁻¹ W^H D^{-1/2}ψ0 (U は N×N LU 1本)。
	//              残差誤差は (|E|/gap) の 1 次 → 2 次に落ちる
	// stats (perturb>=2 のとき書き込み, nullptr 可): [0] = クラスター化後の残差危険度 max |E_jk|/gap (クラスタ外ペア),
	//              [1] = m>1 クラスター数, [2] = 最大クラスターサイズ
	// 出力契約は _CBEDSolver_Eigen と同一 (result = dim×tDim column-major)。
	EIGEN_FUNCS_API void _CBEDSolverHermitian(int dim, double potential[], double p[], double psi0[], int tDim, double thickness[], double result[], int perturb, double clusterTol, double stats[])
	{
		auto A = Map<Mat>((dcomplex*)potential, dim, dim);
		VectorXd sq(dim);
		for (int i = 0; i < dim; ++i)
			sq[i] = sqrt(p[i]);

		Mat At(dim, dim);
		for (int j = 0; j < dim; ++j)
		{
			const double sj = sq[j];
			for (int i = 0; i < dim; ++i)
				At(i, j) = A(i, j) * (sq[i] / sj); // 260829Cl 変更: 行割り入力 A に対し Ã = D^{+1/2}AD^{-1/2}。変更前: A(i, j) * (sj / sq[i])
		}

		Mat H = (At + At.adjoint()) * 0.5;
		SelfAdjointEigenSolver<Mat> solver(H);
		const auto& gamma = solver.eigenvalues(); // 実固有値 (昇順)
		Mat W = solver.eigenvectors();            // ユニタリ (クラスター処理で列を更新するためコピー)

		// α = W^H D_P^{+1/2} ψ0 (クラスター処理前の W で計算し、後段で α_C ← V_C⁻¹ α_C を適用)
		Vec dpsi0(dim);
		for (int i = 0; i < dim; ++i)
			dpsi0[i] = ((dcomplex*)psi0)[i] * sq[i]; // 260829Cl 変更: 行割り規約では ×√P。変更前: / sq[i]
		Vec alpha;
		alpha.noalias() = W.adjoint() * dpsi0;

		Vec lambda(dim);
		if (perturb == 0)
			for (int j = 0; j < dim; ++j)
				lambda[j] = gamma[j];
		else
		{
			Mat Habs = (At - At.adjoint()) * dcomplex(0, -0.5); // H' (Hermitian, 吸収)
			Mat T;
			T.noalias() = Habs * W; // O(N³) GEMM
			if (perturb == 1)
			{
				for (int j = 0; j < dim; ++j)
					lambda[j] = dcomplex(gamma[j], W.col(j).dot(T.col(j)).real()); // E_jj (Hermitian 二次形式なので実)
			}
			else
			{
				Mat E;
				E.noalias() = W.adjoint() * T; // E = W^H H' W (Hermitian)。O(N³) GEMM もう1本 (EVD 比では小)
				for (int j = 0; j < dim; ++j)
					lambda[j] = dcomplex(gamma[j], E(j, j).real());

				// ペア条件による区間併合: clusterTol·|E_jk| > gap なら [j,k] を同一クラスタへ (γ はソート済み)
				std::vector<int> reach(dim);
				for (int j = 0; j < dim; ++j)
					reach[j] = j;
				for (int j = 0; j < dim; ++j)
					for (int k = j + 1; k < dim; ++k)
						if (clusterTol * abs(E(j, k)) > gamma[k] - gamma[j] && k > reach[j])
							reach[j] = k;

				std::vector<int> clusterOf(dim);
				Mat U = Mat::Identity(dim, dim); // 基底 W 上の合成変換 (クラスタ回転 + ベクトル1次補正)
				bool hasU = false;
				int nClusters = 0, maxCluster = 1;
				int s = 0;
				while (s < dim)
				{
					int t2 = reach[s];
					for (int q = s; q <= t2; ++q) // 推移閉包 (区間の連鎖拡張)
						t2 = max(t2, reach[q]);
					const int m = t2 - s + 1;
					for (int q = s; q <= t2; ++q)
						clusterOf[q] = s;
					if (m > 1)
					{
						++nClusters;
						maxCluster = max(maxCluster, m);
						hasU = true;
						// クラスター内 m×m: B = diag(γ_C) + i·E_C を厳密対角化
						Mat B = dcomplex(0, 1) * E.block(s, s, m, m);
						for (int k = 0; k < m; ++k)
							B(k, k) += gamma[s + k];
						ComplexEigenSolver<Mat> cs(B);
						lambda.segment(s, m) = cs.eigenvalues();
						U.block(s, s, m, m) = cs.eigenvectors();
					}
					s = t2 + 1;
				}

				if (perturb >= 3)
				{   // クラスタ外ペアの RS 摂動: 固有ベクトル 1 次 C_kj = (iE)_kj/(γ_j−γ_k)、単独列の固有値 2 次 (実シフト)
					for (int j = 0; j < dim; ++j)
					{
						double shift2 = 0;
						for (int k = 0; k < dim; ++k)
							if (clusterOf[k] != clusterOf[j])
							{
								const double dg = gamma[j] - gamma[k];
								U(k, j) += dcomplex(0, 1) * E(k, j) / dg;
								shift2 -= (E(j, k) * E(k, j)).real() / dg; // = −|E_jk|²/dg (E は Hermitian)
							}
						if (clusterOf[j] == j && (j + 1 >= dim || clusterOf[j + 1] != j)) // 単独列のみ (クラスタ列の外部 2 次は高次扱いで省略)
							lambda[j] += shift2;
					}
					hasU = true;
				}

				if (hasU)
				{
					alpha = U.partialPivLu().solve(alpha.eval()); // α = U⁻¹ (W^H D^{-1/2} ψ0)
					W = (W * U).eval();                           // V = W·U
				}

				if (stats != nullptr)
				{
					double resid = 0; // クラスター化されずに残ったペアの max |E_jk|/gap = 1次近似の危険度
					for (int j = 0; j < dim; ++j)
						for (int k = j + 1; k < dim; ++k)
							if (clusterOf[j] != clusterOf[k])
								resid = max(resid, abs(E(j, k)) / (gamma[k] - gamma[j]));
					stats[0] = resid;
					stats[1] = nClusters;
					stats[2] = maxCluster;
				}
			}
		}

		auto res = Map<Mat>((dcomplex*)result, dim, tDim);
		Vec ga(dim);
		for (int t = 0; t < tDim; ++t)
		{
			const auto coeff = two_pi_i * thickness[t];
			for (int j = 0; j < dim; ++j)
				ga[j] = exp(lambda[j] * coeff) * alpha[j];
			res.col(t).noalias() = W * ga;
			for (int g = 0; g < dim; ++g)
				res(g, t) /= sq[g]; // ψ = D_P^{-1/2}·(W·ga)。260829Cl 変更 (行割り規約)。変更前: *= sq[g]
		}
	}

	//CBEDソルバー
	EIGEN_FUNCS_API void _CBEDSolver_MtxExp(int dim, double potential[], double psi0[], int tDim, double tStart, double tStep, double result[])
	{
		auto res = Map<Mat>((dcomplex*)result, dim, tDim);
		Mat matExp = (two_pi_i * tStart * Map<Mat>((dcomplex*)potential, dim, dim)).exp().eval();
		Vec vec = matExp * Map<Vec>((dcomplex*)psi0, dim);
		res.col(0).noalias() = vec;
		if (tStep == 0)
			return;

		if (tStart != tStep)
			matExp = (two_pi_i * tStep * Map<Mat>((dcomplex*)potential, dim, dim)).exp().eval();
		for (int t = 1; t < tDim; ++t)
		{
			vec = matExp * vec;
			res.col(t).noalias() = vec;
		}
	}

	// EBSD強度計算ソルバー
	EIGEN_FUNCS_API void _EBSDSolver(
		int bLen, int nAtoms, int tLen,
		double eigenValues[],
		double eigenVectors[],
		double alpha[],
		double phaseNG[],
		double sigma[],
		double thicknesses[],
		double intensity[])
	{
		// 261118Cl 変更 (単位 7 の第 1 段): 本体を EbsdSolverCore<false> へ移した (式は同じ)。最後の丸め max(0.0, sum) は、旧の意味
		//   (NaN・負・−0・−∞ → +0、11-13 版の実測) をメモリの上のビットで当てる EfLegacyClampInPlace に替えた。生の和は _EBSDSolverRaw が返す
		EbsdSolverCore<false>(bLen, nAtoms, tLen, eigenValues, eigenVectors, alpha, phaseNG, sigma, nullptr, 0.0, thicknesses, intensity, nullptr);
		EfLegacyClampInPlace(intensity, tLen);
	}

	// 260316Cl 追加
	// EBSD強度 + TDS バックグラウンド一括計算ソルバー
	EIGEN_FUNCS_API void _EBSDSolverWithTDS(
		int bLen, int nAtoms, int tLen,
		double eigenValues[],
		double eigenVectors[],
		double alpha[],
		double phaseNG[],
		double sigma[],
		double muBack[],
		double tdsCoeff,
		double thicknesses[],
		double intensity[],
		double tdsIntensity[])
	{
		// 261118Cl 変更 (単位 7 の第 1 段): 本体を EbsdSolverCore<true> へ移した (式は同じ)。丸めは EfLegacyClampInPlace (旧の意味をビットで)。生の和は _EBSDSolverWithTDSRaw が返す
		EbsdSolverCore<true>(bLen, nAtoms, tLen, eigenValues, eigenVectors, alpha, phaseNG, sigma, muBack, tdsCoeff, thicknesses, intensity, tdsIntensity);
		EfLegacyClampInPlace(intensity, tLen); EfLegacyClampInPlace(tdsIntensity, tLen);
	}


	// ===================== 261118Cl 追加 (codex2 の単位 6・7 の第 1 段) =====================
	// どれも既存の export を変えずに足すだけ。managed は _NumericChecksAbiVersion と各 export の有無を確かめてから呼ぶ。
	// 失敗のとき (EF_FAIL_NONFINITE_OUTPUT を除く) は出力を quiet NaN で埋める (前の方向の解やごみがもっともらしい値として残らないように)。
	// diag は null 可。書くのは diagLength 個まで: [0] = LU のピボットの比 min|u_ii|/max|u_ii|、[1] = rcond (EF_VERIFY_RCOND)、
	// [2] = EVD の残差 ‖AV−VΛ‖_F/(‖A‖_F‖V‖_F) (EF_VERIFY_RESIDUAL)、[3] = 境界の残差 ‖Vα−ψ₀‖/‖ψ₀‖ (EF_VERIFY_RESIDUAL)、
	// [4] = 261203Cl 追加: EVD に使った実装 (0 = Eigen、1 = 同梱の ZGEEV)。_EigenSolverChecked が成功のときだけ、旗に依らず書く
	//       (配布する親が黙って Eigen に戻っていないかを自己検査が確かめる。managed は長さ 5 以上の diag を渡したときだけ受け取る)

	EIGEN_FUNCS_API int _NumericChecksAbiVersion() { return 1; }

	EIGEN_FUNCS_API int _EigenSolverChecked(int dim, double mat[], double eigenValues[], double eigenVectors[], int flags, double diag[], int diagLength)
	{
		if (dim <= 0 || !mat || !eigenValues || !eigenVectors) return EF_FAIL_ARGS;
		const size_t nVal = (size_t)dim * 2, nVec = (size_t)dim * dim * 2;
		try
		{
			// ComplexEigenSolver<Mat> solver; // 261203Cl 変更前 (λ・V は solver.eigenvalues()・eigenvectors() から)
			EfComplexEvd solver; // 261203Cl 変更: 256 の倍数の次元の遅さの対処
			const int st = EfCheckedEvd(dim, mat, flags, solver);
			if (st != EF_OK) { EfFillNaN(eigenValues, nVal); EfFillNaN(eigenVectors, nVec); return st; }
			Map<Vec>((dcomplex*)eigenValues, dim).noalias() = solver.values;
			Map<Mat>((dcomplex*)eigenVectors, dim, dim).noalias() = solver.vectors;
			if (flags & EF_VERIFY_RESIDUAL) EfDiag(diag, diagLength, 2, EfEvdResidual(dim, mat, solver));
			EfDiag(diag, diagLength, 4, solver.backend); // 261203Cl 追加
			return EF_OK;
		}
		catch (const std::bad_alloc&) { EfFillNaN(eigenValues, nVal); EfFillNaN(eigenVectors, nVec); return EF_FAIL_OOM; }
		catch (...) { EfFillNaN(eigenValues, nVal); EfFillNaN(eigenVectors, nVec); return EF_FAIL_UNKNOWN; }
	}

	EIGEN_FUNCS_API int _InverseChecked(int dim, double mat[], double inverse[], int flags, double diag[], int diagLength)
	{
		if (dim <= 0 || !mat || !inverse) return EF_FAIL_ARGS;
		const size_t n = (size_t)dim * dim * 2;
		try
		{
			if (!EfAllFinite(mat, n)) { EfFillNaN(inverse, n); return EF_FAIL_NONFINITE_INPUT; }
			PartialPivLU<Mat> lu(Map<Mat>((dcomplex*)mat, dim, dim)); // 同梱の Eigen の PartialPivLU::info() は常に Success なので、ピボットを自分で見る
			double ratio;
			if (!EfPivotsOk(lu, ratio)) { EfFillNaN(inverse, n); EfDiag(diag, diagLength, 0, 0.0); return EF_FAIL_SINGULAR; }
			EfDiag(diag, diagLength, 0, ratio);
			Map<Mat>((dcomplex*)inverse, dim, dim).noalias() = lu.inverse();
			if (!EfAllFinite(inverse, n)) { EfFillNaN(inverse, n); return EF_FAIL_NONFINITE_SOLVE; }
			if (flags & EF_VERIFY_RCOND) EfDiag(diag, diagLength, 1, lu.rcond());
			return EF_OK;
		}
		catch (const std::bad_alloc&) { EfFillNaN(inverse, n); return EF_FAIL_OOM; }
		catch (...) { EfFillNaN(inverse, n); return EF_FAIL_UNKNOWN; }
	}

	EIGEN_FUNCS_API int _PartialPivLuSolveChecked(int dim, double mat[], double vec[], double result[], int flags, double diag[], int diagLength)
	{
		if (dim <= 0 || !mat || !vec || !result) return EF_FAIL_ARGS;
		const size_t nv = (size_t)dim * 2;
		try
		{
			if (!EfAllFinite(mat, (size_t)dim * dim * 2) || !EfAllFinite(vec, nv)) { EfFillNaN(result, nv); return EF_FAIL_NONFINITE_INPUT; }
			auto m = Map<Mat>((dcomplex*)mat, dim, dim);
			auto v = Map<Vec>((dcomplex*)vec, dim);
			PartialPivLU<Mat> lu(m);
			double ratio;
			if (!EfPivotsOk(lu, ratio)) { EfFillNaN(result, nv); EfDiag(diag, diagLength, 0, 0.0); return EF_FAIL_SINGULAR; }
			EfDiag(diag, diagLength, 0, ratio);
			auto r = Map<Vec>((dcomplex*)result, dim);
			r.noalias() = lu.solve(v);
			if (!EfAllFinite(result, nv)) { EfFillNaN(result, nv); return EF_FAIL_NONFINITE_SOLVE; }
			if (flags & EF_VERIFY_RCOND) EfDiag(diag, diagLength, 1, lu.rcond());
			if (flags & EF_VERIFY_RESIDUAL) { const double nv0 = v.norm(); EfDiag(diag, diagLength, 3, nv0 > 0 ? (m * r - v).norm() / nv0 : 0.0); }
			return EF_OK;
		}
		catch (const std::bad_alloc&) { EfFillNaN(result, nv); return EF_FAIL_OOM; }
		catch (...) { EfFillNaN(result, nv); return EF_FAIL_UNKNOWN; }
	}

	// CBED/STEM の伝播 (_CBEDSolver_Eigen と同じ量)。EVD → V の LU (ピボット) → α → result = V diag(α) Γ。result の非有限は EF_FAIL_NONFINITE_OUTPUT (計算した値は残す)
	EIGEN_FUNCS_API int _CBEDSolver_EigenChecked(int dim, double potential[], double psi0[], int tDim, double thickness[], double result[], int flags, double diag[], int diagLength)
	{
		if (dim <= 0 || tDim < 0 || !potential || !psi0 || (tDim > 0 && (!thickness || !result))) return EF_FAIL_ARGS;
		const size_t nOut = (size_t)dim * tDim * 2;
		try
		{
			if (!EfAllFinite(psi0, (size_t)dim * 2) || !EfAllFinite(thickness, (size_t)tDim)) { EfFillNaN(result, nOut); return EF_FAIL_NONFINITE_INPUT; }
			// ComplexEigenSolver<Mat> solver; // 261203Cl 変更前 (λ・V は solver.eigenvalues()・eigenvectors() から)
			EfComplexEvd solver; // 261203Cl 変更: 256 の倍数の次元の遅さの対処
			int st = EfCheckedEvd(dim, potential, flags, solver);
			if (st != EF_OK) { EfFillNaN(result, nOut); return st; }
			const auto& values = solver.values;
			const auto& V = solver.vectors;
			PartialPivLU<Mat> lu(V);
			double ratio;
			if (!EfPivotsOk(lu, ratio)) { EfFillNaN(result, nOut); EfDiag(diag, diagLength, 0, 0.0); return EF_FAIL_SINGULAR; }
			EfDiag(diag, diagLength, 0, ratio);
			auto p0 = Map<Vec>((dcomplex*)psi0, dim);
			Vec alpha = lu.solve(p0);
			if (!EfAllFiniteM(alpha)) { EfFillNaN(result, nOut); return EF_FAIL_NONFINITE_SOLVE; }
			if (flags & EF_VERIFY_RCOND) EfDiag(diag, diagLength, 1, lu.rcond());
			if (flags & EF_VERIFY_RESIDUAL)
			{
				EfDiag(diag, diagLength, 2, EfEvdResidual(dim, potential, solver));
				const double n0 = p0.norm(); EfDiag(diag, diagLength, 3, n0 > 0 ? (V * alpha - p0).norm() / n0 : 0.0);
			}
			if (tDim == 0) return EF_OK;
			Mat vectors = V * alpha.asDiagonal();
			Mat gamma = Mat(dim, tDim);
			for (int t = 0; t < tDim; ++t)
			{
				const auto coeff2 = two_pi_i * thickness[t];
				for (int g = 0; g < dim; ++g)
					gamma(g, t) = exp(values[g] * coeff2);
			}
			Map<Mat>((dcomplex*)result, dim, tDim).noalias() = vectors * gamma;
			return EfAllFinite(result, nOut) ? EF_OK : EF_FAIL_NONFINITE_OUTPUT;
		}
		catch (const std::bad_alloc&) { EfFillNaN(result, nOut); return EF_FAIL_OOM; }
		catch (...) { EfFillNaN(result, nOut); return EF_FAIL_UNKNOWN; }
	}

	// _CBEDSolver_Eigen2 と同じ量 (λ・V・α・Tg) を検査つきで。失敗 (NONFINITE_OUTPUT を除く) では 4 つの出力を NaN で埋める
	EIGEN_FUNCS_API int _CBEDSolver_Eigen2Checked(int dim, double potential[], double psi0[], int tDim, double thickness[], double Values[], double Vectors[], double Alphas[], double Tg[], int flags, double diag[], int diagLength)
	{
		if (dim <= 0 || tDim < 0 || !potential || !psi0 || !Values || !Vectors || !Alphas || (tDim > 0 && (!thickness || !Tg))) return EF_FAIL_ARGS;
		const size_t nv = (size_t)dim * 2, nm = (size_t)dim * dim * 2, nOut = (size_t)dim * tDim * 2;
		auto fail = [&](int st) { EfFillNaN(Values, nv); EfFillNaN(Vectors, nm); EfFillNaN(Alphas, nv); EfFillNaN(Tg, nOut); return st; };
		try
		{
			if (!EfAllFinite(psi0, nv) || !EfAllFinite(thickness, (size_t)tDim)) return fail(EF_FAIL_NONFINITE_INPUT);
			// ComplexEigenSolver<Mat> solver; // 261203Cl 変更前 (λ・V は solver.eigenvalues()・eigenvectors() から)
			EfComplexEvd solver; // 261203Cl 変更: 256 の倍数の次元の遅さの対処
			int st = EfCheckedEvd(dim, potential, flags, solver);
			if (st != EF_OK) return fail(st);
			auto vals = Map<Vec>((dcomplex*)Values, dim);
			auto vecs = Map<Mat>((dcomplex*)Vectors, dim, dim);
			auto alphas = Map<Vec>((dcomplex*)Alphas, dim);
			// PartialPivLU<Mat> lu(solver.eigenvectors()); // 261203Cl 変更前
			PartialPivLU<Mat> lu(solver.vectors);
			double ratio;
			if (!EfPivotsOk(lu, ratio)) { EfDiag(diag, diagLength, 0, 0.0); return fail(EF_FAIL_SINGULAR); }
			EfDiag(diag, diagLength, 0, ratio);
			auto p0 = Map<Vec>((dcomplex*)psi0, dim);
			Vec alpha = lu.solve(p0);
			if (!EfAllFiniteM(alpha)) return fail(EF_FAIL_NONFINITE_SOLVE);
			if (flags & EF_VERIFY_RCOND) EfDiag(diag, diagLength, 1, lu.rcond());
			if (flags & EF_VERIFY_RESIDUAL)
			{
				EfDiag(diag, diagLength, 2, EfEvdResidual(dim, potential, solver));
				// const double n0 = p0.norm(); EfDiag(diag, diagLength, 3, n0 > 0 ? (solver.eigenvectors() * alpha - p0).norm() / n0 : 0.0); // 261203Cl 変更前
				const double n0 = p0.norm(); EfDiag(diag, diagLength, 3, n0 > 0 ? (solver.vectors * alpha - p0).norm() / n0 : 0.0);
			}
			// vals.noalias() = solver.eigenvalues(); // 261203Cl 変更前 (2 行)
			// vecs.noalias() = solver.eigenvectors();
			vals.noalias() = solver.values;
			vecs.noalias() = solver.vectors;
			alphas.noalias() = alpha;
			if (tDim == 0) return EF_OK;
			auto tg = Map<Mat>((dcomplex*)Tg, dim, tDim);
			Vec gamma_alpha = Vec(dim);
			for (int t = 0; t < tDim; ++t)
			{
				const auto coeff2 = two_pi_i * thickness[t];
				for (int g = 0; g < dim; ++g)
					gamma_alpha[g] = exp(vals[g] * coeff2) * alphas[g];
				tg.col(t).noalias() = vecs * gamma_alpha;
			}
			return EfAllFinite(Tg, nOut) ? EF_OK : EF_FAIL_NONFINITE_OUTPUT;
		}
		catch (const std::bad_alloc&) { return fail(EF_FAIL_OOM); }
		catch (...) { return fail(EF_FAIL_UNKNOWN); }
	}

	// 生値の EBSD (clamp しない)。値の検査はしない (managed が源ごとに集計・判定する)。状態は引数・メモリ・例外だけ
	EIGEN_FUNCS_API int _EBSDSolverRaw(int bLen, int nAtoms, int tLen, double eigenValues[], double eigenVectors[], double alpha[], double phaseNG[], double sigma[], double thicknesses[], double intensity[])
	{
		if (bLen < 0 || nAtoms < 0 || tLen < 0 || (tLen > 0 && (!intensity || !thicknesses))) return EF_FAIL_ARGS;
		if (tLen > 0 && nAtoms > 0 && (bLen == 0 || !eigenValues || !eigenVectors || !alpha || !phaseNG || !sigma)) return EF_FAIL_ARGS;
		try { EbsdSolverCore<false>(bLen, nAtoms, tLen, eigenValues, eigenVectors, alpha, phaseNG, sigma, nullptr, 0.0, thicknesses, intensity, nullptr); return EF_OK; }
		catch (const std::bad_alloc&) { return EF_FAIL_OOM; }
		catch (...) { return EF_FAIL_UNKNOWN; }
	}

	EIGEN_FUNCS_API int _EBSDSolverWithTDSRaw(int bLen, int nAtoms, int tLen, double eigenValues[], double eigenVectors[], double alpha[], double phaseNG[], double sigma[], double muBack[], double tdsCoeff, double thicknesses[], double intensity[], double tdsIntensity[])
	{
		if (bLen < 0 || nAtoms < 0 || tLen < 0 || (tLen > 0 && (!intensity || !tdsIntensity || !thicknesses))) return EF_FAIL_ARGS;
		if (tLen > 0 && (bLen == 0 || !eigenValues || !eigenVectors || !alpha || !muBack || (nAtoms > 0 && (!phaseNG || !sigma)))) return EF_FAIL_ARGS;
		try { EbsdSolverCore<true>(bLen, nAtoms, tLen, eigenValues, eigenVectors, alpha, phaseNG, sigma, muBack, tdsCoeff, thicknesses, intensity, tdsIntensity); return EF_OK; }
		catch (const std::bad_alloc&) { return EF_FAIL_OOM; }
		catch (...) { return EF_FAIL_UNKNOWN; }
	}

} // extern "C"
