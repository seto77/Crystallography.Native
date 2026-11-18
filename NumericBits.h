/*---------------*/
/* NumericBits.h */
/*---------------*/
// 261118Cl 新規作成 (codex2 第 6 回): 有限性・ピボットの判定と、旧の EBSD の丸めを、fast-math と LTO を切った別の翻訳単位 (NumericBits.cpp) で行う。
//   本体 (EigenFuncs.cpp) は /fp:fast (clang-cl では -ffast-math = NaN・∞ は無いと仮定) なので、同じ翻訳単位でビットを調べても判定が畳まれる
//   (2026-11-18 に実測: NaN の入力と +∞ の出力を有限と判定した)。NumericBits.cpp は vcxproj で FloatingPointModel=Precise・WholeProgramOptimization=false にし、
//   値は memcpy で整数へ移して調べる (型の別名参照をしない)。LTO を切るので、呼び出し側へ畳み込まれることもない
#pragma once
#include <cstddef>

// n 個の double がすべて有限か (null は有限とみなす)
bool NbAllFinite(const double* p, size_t n);
// 複素数 1 つ (実部・虚部の double の組) が LU のピボットとして使えるか (両成分が有限で、両方が ±0 ではない)
bool NbPivotUsable(const double* reIm);
// 旧の EBSD の丸め max(0.0, sum) の意味 (11-13 版の DLL の実測: NaN・負・−0・−∞ → +0、正・+∞ はそのまま) を n 個に当てる
void NbLegacyClamp(double* p, int n);
