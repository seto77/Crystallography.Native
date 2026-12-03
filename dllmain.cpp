// dllmain.cpp : DLL アプリケーションのエントリ ポイントを定義します。
#include "stdafx.h"

// 261203Cl: Forward explicit detach to the single selected parent pool.
#ifdef RECIPRO_ZGEEV
extern "C" BOOL WINAPI zgeev_notify(HINSTANCE,DWORD,LPVOID);
#endif
BOOL APIENTRY DllMain(HMODULE hModule,
	DWORD  ul_reason_for_call,
	LPVOID lpReserved
)
{
	#ifdef RECIPRO_ZGEEV
	zgeev_notify(hModule, ul_reason_for_call, lpReserved);
#endif
	switch (ul_reason_for_call)
	{
	case DLL_PROCESS_ATTACH:
	case DLL_THREAD_ATTACH:
	case DLL_THREAD_DETACH:
	case DLL_PROCESS_DETACH:
		break;
	}
	return TRUE;
}