// 261203Cl 追加: Export the two counted C entry points from the one parent chosen by NativeWrapper.
// The fixed archive supplies the same symbols for both optimized x64 variants. (261203Cl 変更前)
// 261203Cl 変更: FixedBlas/GemmChecked.cpp implements both aliases in each parent (generic/ARM64 included; the archive no longer has them).
#pragma comment(linker, "/export:_CGemmChecked=recipro_cgemm_checked")
#pragma comment(linker, "/export:_ZGemmChecked=recipro_zgemm_checked")
// 261203Cl 変更前: generic/ARM64 built the implementation here; optimized parents found it in the archive.
// #ifndef RECIPRO_ZGEEV
// #define EIGEN_DONT_PARALLELIZE
// #include "vendor/zgeev/recipe/GemmChecked.cpp"
// #endif
