// 261203Cl 追加: Export the two counted C entry points from the one parent chosen by NativeWrapper.
// The fixed archive supplies the same symbols for both optimized x64 variants.
#pragma comment(linker, "/export:_CGemmChecked=recipro_cgemm_checked")
#pragma comment(linker, "/export:_ZGemmChecked=recipro_zgemm_checked")
#ifndef RECIPRO_ZGEEV
#define EIGEN_DONT_PARALLELIZE
#include "vendor/zgeev/recipe/GemmChecked.cpp"
#endif
