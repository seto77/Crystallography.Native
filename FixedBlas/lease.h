/* 261203Cl: Parent-owned admission for fixed HASWELL EVD and GEMM. */
#include <windows.h>
#include <stdint.h>
#include "slot_config.h"
// 261203Cl 変更前: #define SLOT_BYTES ((SIZE_T)128 * 1024 * 1024)
#define SLOT_BYTES ((SIZE_T)32 << RECIPRO_BLAS_BUFFER_EXPONENT)
#define SLOT_LIMIT 32
typedef struct { void *buffer; int busy; int status; } BlasLease;
static LONG lease_key = -1;
// 261203Cl 追加
static BlasLease *get_lease(void) {
    LONG key = InterlockedCompareExchange(&lease_key,0,0);
    return key < 0 ? NULL : (BlasLease *)TlsGetValue((DWORD)key);
}
static INIT_ONCE initialize_once = INIT_ONCE_STATIC_INIT;
static SRWLOCK lock = SRWLOCK_INIT;
static CONDITION_VARIABLE capacity = CONDITION_VARIABLE_INIT;
static unsigned in_use, limit;
// 261203Cl 変更前: void *idle_slots[SLOT_LIMIT]; unsigned idle_count;
static void * volatile idle_slot;
// 261203Cl 追加
BOOL WINAPI zgeev_notify(HINSTANCE module, DWORD reason, LPVOID reserved) {
    if (reason == DLL_PROCESS_DETACH && !reserved) {
        void *slot = InterlockedExchangePointer(&idle_slot, NULL);
        if (slot) VirtualFree(slot, 0, MEM_RELEASE);
        if (lease_key >= 0) TlsFree((DWORD)lease_key);
    }
    return TRUE;
}
extern void blas_set_parameter(void);

#ifdef ZGEEV_DIAGNOSTIC
static volatile LONG peak_slots, held_slots, pause_after_commit, allocation_failures, reject_next, peak_waiters, waiters;
// 261203Cl 追加
__declspec(dllexport) LONG study_stat(int key) {
    switch (key) {
    case 0: return peak_slots; case 1: return held_slots; case 2: return allocation_failures;
    case 3: return limit; case 4: return peak_waiters; default: return -1;
    }
}
// 261203Cl 追加
__declspec(dllexport) void study_pause(int flag) { InterlockedExchange(&pause_after_commit,flag); }
// 261203Cl 追加
__declspec(dllexport) void study_reject(void) { InterlockedExchange(&reject_next,1); }
#endif

// 261203Cl 追加
static BOOL CALLBACK initialize(PINIT_ONCE once, PVOID arg, PVOID *context) {
    DWORD_PTR process_mask, system_mask;
    DWORD key = TlsAlloc();
    if (key == TLS_OUT_OF_INDEXES) return FALSE;
    InterlockedExchange(&lease_key,(LONG)key);
    // 261203Cl 変更前: limit = 1; change it only on success with a nonempty mask.
    unsigned count = 0;
    if (GetProcessAffinityMask(GetCurrentProcess(), &process_mask, &system_mask)) {
        if (!process_mask) count = GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
        for (; process_mask; process_mask &= process_mask - 1) ++count;
    }
    limit = count ? (count < SLOT_LIMIT ? count : SLOT_LIMIT) : 1;
    /* The stock allocator initializes these packing parameters on its first call. */
    blas_set_parameter();
    return TRUE;
}

// 261203Cl 追加
static void return_capacity(void *slot) {
    // 261203Cl 変更前: idle_slots[idle_count++] = slot; --in_use; (under the pool lock).
    // Publish at most one return. A caller can claim it while other leases are active.
    if (slot && InterlockedCompareExchangePointer(&idle_slot, slot, NULL))
        VirtualFree(slot, 0, MEM_RELEASE);
    // The returning caller counts toward the limit until its surplus commit is gone.
    AcquireSRWLockExclusive(&lock);
    --in_use;
    WakeConditionVariable(&capacity);
    ReleaseSRWLockExclusive(&lock);
}

// 261203Cl 追加
static int begin_lease(BlasLease *lease) {
    if (get_lease()) return 6;  /* A same-thread reentry must not wait on itself. */
    if (!InitOnceExecuteOnce(&initialize_once, initialize, NULL, NULL)) return 6;
    AcquireSRWLockExclusive(&lock);
    while (in_use >= limit) {
#ifdef ZGEEV_DIAGNOSTIC
        if (++waiters > peak_waiters) peak_waiters = waiters;
#endif
        BOOL woke = SleepConditionVariableSRW(&capacity, &lock, INFINITE, 0);
#ifdef ZGEEV_DIAGNOSTIC
        --waiters;
#endif
        if (!woke) { ReleaseSRWLockExclusive(&lock); return 6; }
    }
    // 261203Cl 変更前: if (idle_count) lease->buffer = idle_slots[--idle_count];
    lease->buffer = InterlockedExchangePointer(&idle_slot, NULL);
    ++in_use;
#ifdef ZGEEV_DIAGNOSTIC
    if ((LONG)in_use > peak_slots) peak_slots = in_use;
#endif
    ReleaseSRWLockExclusive(&lock);
#ifdef ZGEEV_DIAGNOSTIC
    if (InterlockedExchange(&reject_next,0)) {
        return_capacity(lease->buffer);
        InterlockedIncrement(&allocation_failures);
        return 6;
    }
#endif
    if (!lease->buffer)
        lease->buffer = VirtualAlloc(NULL, SLOT_BYTES, MEM_RESERVE | MEM_COMMIT, PAGE_READWRITE);
    if (!lease->buffer) {
#ifdef ZGEEV_DIAGNOSTIC
        InterlockedIncrement(&allocation_failures);
#endif
        return_capacity(NULL);
        return 6;
    }
    if (!TlsSetValue((DWORD)lease_key,lease)) {
        return_capacity(lease->buffer);
        return 6;
    }
#ifdef ZGEEV_DIAGNOSTIC
    InterlockedIncrement(&held_slots);
    while (InterlockedCompareExchange(&pause_after_commit,0,0)) Sleep(1);
#endif
    return 0;
}

// 261203Cl 追加
static void end_lease(BlasLease *lease) {
    TlsSetValue((DWORD)lease_key,NULL);
#ifdef ZGEEV_DIAGNOSTIC
    InterlockedDecrement(&held_slots);
#endif
    return_capacity(lease->buffer);
}

/* The six linked Level 2/3 interfaces check NULL before using the address. */
// 261203Cl 追加
void *blas_memory_alloc(int kind) {
    BlasLease *lease = get_lease();
    if (!lease) return NULL;
    if (lease->busy || lease->status || (kind != 0 && kind != 1)) {
        lease->status = 6;
        return NULL;
    }
    lease->busy = 1;
    return lease->buffer;
}
// 261203Cl 追加
void blas_memory_free(void *p) {
    BlasLease *lease = get_lease();
    if (lease && lease->busy && lease->buffer == p) lease->busy = 0;
    else if (lease) lease->status = 6;
}

/* The LAPACK caller sets INFO before XERBLA and returns after the call. */
// 261203Cl 追加
int xerbla_(const char *name, const int *argument, size_t length) {
    BlasLease *lease = get_lease();
    if (lease && !lease->status) lease->status = 5;
    return 0;
}
