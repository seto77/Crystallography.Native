@echo off
setlocal
set "FIXED=%~f1"
rem 261203Cl: capture the source path before changing directory.
set "BOUNDARY=%~dp0..\..\..\FixedBlas"
set "POOL_SMOKE_SOURCE=%~dp0lease-pool-smoke.c"
set "LEASE_SMOKE_SOURCE=%~dp0lease-smoke.c"
set "SMOKE_SOURCE=%~dp0smoke.c"
if not exist "%~2" mkdir "%~2" || exit /b 1
pushd "%~2" || exit /b 1
rem 261203Cl: use the same C boundary, character widths, CRT and precise checked GEMM as the parent.
clang-cl /nologo /O2 /MT /TC /DLLVM_FORTRAN /DF_STATIC /fp:precise /clang:-fno-lto /c "%BOUNDARY%\adapter.c" /Foadapter.obj || exit /b 1
clang-cl /nologo /O2 /MT /EHsc /std:c++20 /arch:AVX2 /DRECIPRO_FIXED_GEMM /fp:precise /clang:-fno-lto /c "%BOUNDARY%\GemmChecked.cpp" /FoGemmChecked.obj || exit /b 1
clang-cl /nologo /O2 /std:c11 /MT "%SMOKE_SOURCE%" adapter.obj GemmChecked.obj "%FIXED%" /Festatic-smoke.exe /link /threads:4 /nodefaultlib:flang_rt.runtime.static.lib /nodefaultlib:clang_rt.builtins-x86_64.lib || exit /b 1
static-smoke.exe || exit /b 1
rem 261203Cl: run the quota test before a lease has been initialized in its process.
clang-cl /nologo /O2 /std:c11 /MT /fp:precise /I"%BOUNDARY%" "%LEASE_SMOKE_SOURCE%" adapter.obj GemmChecked.obj "%FIXED%" /Felease-smoke.exe /link /threads:4 /nodefaultlib:flang_rt.runtime.static.lib /nodefaultlib:clang_rt.builtins-x86_64.lib || exit /b 1
lease-smoke.exe || exit /b 1
rem 261203Cl: test one free pointer while there is still an active borrower.
clang-cl /nologo /O2 /std:c11 /MT /I"%BOUNDARY%" "%POOL_SMOKE_SOURCE%" "%FIXED%" /Fepool-smoke.exe /link /threads:4 /nodefaultlib:flang_rt.runtime.static.lib /nodefaultlib:clang_rt.builtins-x86_64.lib || exit /b 1
pool-smoke.exe || exit /b 1
dumpbin /imports static-smoke.exe > smoke-imports.txt || exit /b 1
popd
