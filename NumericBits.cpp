/*-----------------*/
/* NumericBits.cpp */
/*-----------------*/
// 261118Cl 新規作成 (codex2 第 6 回): NumericBits.h の判定。⚠ vcxproj でこのファイルだけ FloatingPointModel=Precise・WholeProgramOptimization=false (理由は NumericBits.h)
#include <cstdint>
#include <cstring>
#include "NumericBits.h"

namespace
{
	constexpr uint64_t ExpMask = UINT64_C(0x7ff0000000000000), MantMask = UINT64_C(0x000fffffffffffff), AbsMask = UINT64_C(0x7fffffffffffffff);
	inline uint64_t Bits(double x) { uint64_t u; std::memcpy(&u, &x, sizeof u); return u; }
}

bool NbAllFinite(const double* p, size_t n)
{
	if (!p) return true;
	for (size_t i = 0; i < n; ++i)
		if ((Bits(p[i]) & ExpMask) == ExpMask) return false;
	return true;
}

bool NbPivotUsable(const double* reIm)
{
	const uint64_t re = Bits(reIm[0]), im = Bits(reIm[1]);
	if ((re & ExpMask) == ExpMask || (im & ExpMask) == ExpMask) return false; // 非有限
	return ((re | im) & AbsMask) != 0; // 両方が ±0 なら使えない
}

void NbLegacyClamp(double* p, int n)
{
	for (int i = 0; i < n; ++i)
	{
		const uint64_t u = Bits(p[i]);
		const bool nan = (u & ExpMask) == ExpMask && (u & MantMask) != 0;
		if (nan || (u >> 63) != 0) p[i] = 0.0; // +0.0
	}
}
