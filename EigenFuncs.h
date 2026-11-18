/*--------------*/
/* EigenFuncs.h */
/*--------------*/
#pragma once

extern "C" {
#ifdef EIGENFUNCS_EXPORTS
#define EIGEN_FUNCS_API __declspec(dllexport)
#else
#define EIGEN_FUNCS_API __declspec(dllimport)
#endif
	//EIGEN_FUNCS_API void _InverseMat_FullPivLU(int dim, float a[], float ans[]);
	EIGEN_FUNCS_API void _Blend(int dim, double c0[], double c1[], double c2[], double c3[], double r0, double r1, double r2, double r3, double result[]);
	EIGEN_FUNCS_API void _BlendAndConjugate(int dim, double c0[], double c1[], double c2[], double c3[], double r0, double r1, double r2, double r3, double result[]);

	EIGEN_FUNCS_API void _AdJointMul_Mul_Mul(int dim, double U[], double mat1[], double mat2[], double mat3[]);
	EIGEN_FUNCS_API void _BlendAdJointMul_Mul_Mul(int dim, double c0[], double c1[], double c2[], double c3[], double r0, double r1, double r2, double r3, double mat2[], double mat3[], double result[]);

	EIGEN_FUNCS_API void _PointwiseMultiply(int dim, double mat1[], double mat2[], double result[]);
	EIGEN_FUNCS_API void _AdjointAndMultiply(int dim, double mat1[], double mat2[], double result[]);

	EIGEN_FUNCS_API void _MultiplyMM(int dim, double mat1[], double mat2[], double result[]);
	EIGEN_FUNCS_API void _MultiplyMMM(int dim, double mat1[], double mat2[], double mat3[], double result[]);
	EIGEN_FUNCS_API void _MultiplyMV(int dim, double mat[], double vec[], double result[]);
	EIGEN_FUNCS_API void _MultiplyVV(int dim, double vec1[], double vec2[], double result[]);
	EIGEN_FUNCS_API void _MultiplySV(int dim, double real, double imag, double vec[], double result[]);

	EIGEN_FUNCS_API void _DivideVV(int dim, double vec1[], double vec2[], double result[]);

	EIGEN_FUNCS_API void _AddVV(int dim, double vec1[], double vec2[], double result[]);
	EIGEN_FUNCS_API void _SubtractVV(int dim, double vec1[], double vec2[], double result[]);


	EIGEN_FUNCS_API void _Inverse(int dim, double mat[], double inverse[]);
	EIGEN_FUNCS_API void _Inverse_Real(int dim, double mat[], double inverse[]);

	EIGEN_FUNCS_API void _EigenSolver(int dim, double mat[], double eigenValues[], double eigenVectors[]);
	EIGEN_FUNCS_API void _MatrixExponential(int dim, double mat[], double results[]);
	EIGEN_FUNCS_API void _CBEDSolver_Eigen(int gDim, double _potential[], double _phi0[], int tDim, double thickness[], double result[]);
	EIGEN_FUNCS_API void _CBEDSolver_Eigen2(int dim, double potential[], double psi0[], int tDim, double thickness[], double Values[], double Vectors[], double Alphas[], double Tg[]);
	EIGEN_FUNCS_API void _CBEDSolver_MatExp(int gDim, double _potential[], double _phi0[], int tDim, double tStart, double tStep, double result[]);
	EIGEN_FUNCS_API void _CBEDSolverHermitian(int dim, double potential[], double p[], double psi0[], int tDim, double thickness[], double result[], int perturb, double clusterTol, double stats[]); // 260704Cl 追加 (提案書§8 Phase H0)

	EIGEN_FUNCS_API void _PartialPivLuSolve(int dim, double mat[], double vec[], double result[]);

	EIGEN_FUNCS_API void _GenerateTC1(int dim, double thickness, double _kg_z[], double _val[], double _vec[], double _tc_k[]);
	// 260610Cl 追加: _GenerateTC1 の改良版 (thread_local workspace + a⊙(M·b) 評価順)
	EIGEN_FUNCS_API void _GenerateTC1B(int dim, double thickness, double _kg_z[], double _val[], double _vec[], double _tc_k[]);
	// 260610Cl 追加: STEM 非弾性の q 単位一括計算 (W=Uq×TC_sub の列タイル GEMM → エントリごとに 4 dot → sumD 累積)
	EIGEN_FUNCS_API void _STEM_InelasticQ(int dim, int lDim, int entryCount, double Uq[], double tcAll[], int kIndices[], int n4[], double r4[], double lenzAll[], double sumD[]);
	EIGEN_FUNCS_API void _GenerateTC2(int dim, double thickness, double _kg_z[], double _val[], double _vec[], double _tc_k[], double _tc_kq[]);
	EIGEN_FUNCS_API void _RowVec_SqMat_ColVec(int dim, double rowVec[], double sqMat[], double colVec[], double _result[]);
	EIGEN_FUNCS_API void _SqMat_ColVec(int dim, double sqMat[], double colVec[], double _result[]);

	EIGEN_FUNCS_API void _STEM_INEL1(int dim, double rowVec[], int n[], double r[], double sqMat[], double colVec[], double _result[]);

	EIGEN_FUNCS_API void _EBSDSolver(int bLen, int nAtoms, int tLen,
		double eigenValues[],    // bLen個の complex (= 2*bLen double)
		double eigenVectors[],   // bLen*bLen個の complex (column-major)
		double alpha[],          // bLen個の complex
		double phaseNG[],        // nAtoms*bLen個の complex (row: atom, col: beam)
		double sigma[],          // nAtoms個の double
		double thicknesses[],    // tLen個の double
		double intensity[]       // tLen個の double (出力)
	);

	// 260316Cl 追加
	EIGEN_FUNCS_API void _EBSDSolverWithTDS(int bLen, int nAtoms, int tLen,
		double eigenValues[],    // bLen個の complex (= 2*bLen double)
		double eigenVectors[],   // bLen*bLen個の complex (column-major)
		double alpha[],          // bLen個の complex
		double phaseNG[],        // nAtoms*bLen個の complex (row: atom, col: beam)
		double sigma[],          // nAtoms個の double
		double muBack[],         // bLen*bLen個の complex (TDS 後方散乱行列)
		double tdsCoeff,         // 2π/k_vac
		double thicknesses[],    // tLen個の double
		double intensity[],      // tLen個の double (弾性信号出力)
		double tdsIntensity[]    // tLen個の double (TDS出力)
	);

	// ===================== 261118Cl 追加 (codex2 の単位 6・7 の第 1 段) =====================
	// 状態の番号 (5・6・9 は DressedTail.h の DT_FAIL_ARGS・OOM・UNKNOWN と同じ値)
	enum EigenFuncsStatus
	{
		EF_OK = 0,
		EF_FAIL_NONFINITE_INPUT = 1,  // 入力 (A・ψ₀・厚さ) に非有限
		EF_FAIL_EVD_NOCONV = 2,       // ComplexEigenSolver の info() が Success でない (未収束)
		EF_FAIL_NONFINITE_EIGEN = 3,  // λ・V に非有限
		EF_FAIL_SINGULAR = 4,         // LU のピボットが厳密に 0 か非有限
		EF_FAIL_ARGS = 5,             // 引数の不正
		EF_FAIL_OOM = 6,              // メモリの確保の失敗
		EF_FAIL_NONFINITE_SOLVE = 7,  // α・逆行列に非有限
		EF_FAIL_NONFINITE_OUTPUT = 8, // 最終の振幅に非有限 (計算した値は残す)
		EF_FAIL_UNKNOWN = 9           // その他の例外
	};
	// 旗 (flags)
	enum EigenFuncsFlags
	{
		EF_VERIFY_RCOND = 1,          // diag[1] = rcond (O(N²))
		EF_VERIFY_RESIDUAL = 2,       // diag[2] = EVD の残差、diag[3] = 境界の残差 (O(N³)、検証モードだけ)
		EF_TEST_FORCE_NOCONV = 4      // 試験専用: setMaxIterations(0) で未収束を起こす
	};
	EIGEN_FUNCS_API int _NumericChecksAbiVersion();
	EIGEN_FUNCS_API int _EigenSolverChecked(int dim, double mat[], double eigenValues[], double eigenVectors[], int flags, double diag[], int diagLength);
	EIGEN_FUNCS_API int _InverseChecked(int dim, double mat[], double inverse[], int flags, double diag[], int diagLength);
	EIGEN_FUNCS_API int _PartialPivLuSolveChecked(int dim, double mat[], double vec[], double result[], int flags, double diag[], int diagLength);
	EIGEN_FUNCS_API int _CBEDSolver_EigenChecked(int dim, double potential[], double psi0[], int tDim, double thickness[], double result[], int flags, double diag[], int diagLength);
	EIGEN_FUNCS_API int _CBEDSolver_Eigen2Checked(int dim, double potential[], double psi0[], int tDim, double thickness[], double Values[], double Vectors[], double Alphas[], double Tg[], int flags, double diag[], int diagLength);
	EIGEN_FUNCS_API int _EBSDSolverRaw(int bLen, int nAtoms, int tLen, double eigenValues[], double eigenVectors[], double alpha[], double phaseNG[], double sigma[], double thicknesses[], double intensity[]);
	EIGEN_FUNCS_API int _EBSDSolverWithTDSRaw(int bLen, int nAtoms, int tLen, double eigenValues[], double eigenVectors[], double alpha[], double phaseNG[], double sigma[], double muBack[], double tdsCoeff, double thicknesses[], double intensity[], double tdsIntensity[]);
} // extern "C"