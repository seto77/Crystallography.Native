@echo off
setlocal
set "FIXED=%~f1"
rem 261203Cl: capture the source path before changing directory.
set "SMOKE_SOURCE=%~dp0smoke.c"
if not exist "%~2" mkdir "%~2" || exit /b 1
pushd "%~2" || exit /b 1
clang-cl /nologo /O2 /std:c11 /MT "%SMOKE_SOURCE%" "%FIXED%" /Festatic-smoke.exe /link /threads:4 /nodefaultlib:flang_rt.runtime.static.lib /nodefaultlib:clang_rt.builtins-x86_64.lib || exit /b 1
static-smoke.exe || exit /b 1
dumpbin /imports static-smoke.exe > smoke-imports.txt || exit /b 1
popd
