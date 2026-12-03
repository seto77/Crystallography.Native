/* 261203Cl 追加: run the actual parent pool in a test executable. */
#include <stdio.h>
#include "lease.h"

enum { Workers = 4 };
typedef struct {
    HANDLE ready, release;
    void *slot;
    int status;
} Worker;

// 261203Cl 追加: keep an actual lease active until the test returns this worker.
static DWORD WINAPI hold_lease(void *arg) {
    Worker *worker = arg;
    BlasLease lease = {0};
    worker->status = begin_lease(&lease);
    worker->slot = lease.buffer;
    SetEvent(worker->ready);
    if (worker->status) return 1;
    if (WaitForSingleObject(worker->release, 30000) != WAIT_OBJECT_0) return 2;
    end_lease(&lease);
    return 0;
}

// 261203Cl 追加: check commit at the four known allocation bases during and after a burst.
int main(void) {
    Worker workers[Workers] = {0};
    HANDLE threads[Workers], ready[Workers];
    if (!InitOnceExecuteOnce(&initialize_once, initialize, NULL, NULL)) return 1;
    /* Exercise four leases even on a two-core CI runner. This executable owns its pool. */
    limit = Workers;
    for (int i = 0; i < Workers; ++i) {
        ready[i] = workers[i].ready = CreateEventW(NULL, TRUE, FALSE, NULL);
        workers[i].release = CreateEventW(NULL, TRUE, FALSE, NULL);
        if (!ready[i] || !workers[i].release) return 2;
        threads[i] = CreateThread(NULL, 0, hold_lease, &workers[i], 0, NULL);
        if (!threads[i]) return 3;
    }
    if (WaitForMultipleObjects(Workers, ready, TRUE, 30000) != WAIT_OBJECT_0) return 4;
    for (int i = 0; i < Workers; ++i) if (workers[i].status) return 5;
    const int expected[] = {Workers, 2, 1, 0};
    for (int stage = 0; stage < 4; ++stage) {
        if (stage == 1) {
            for (int i = 1; i < Workers; ++i) SetEvent(workers[i].release);
            if (WaitForMultipleObjects(Workers - 1, threads + 1, TRUE, 30000) != WAIT_OBJECT_0) return 6;
        } else if (stage == 2) {
            SetEvent(workers[0].release);
            if (WaitForSingleObject(threads[0], 30000) != WAIT_OBJECT_0) return 7;
        } else if (stage == 3) {
            zgeev_notify(NULL, DLL_PROCESS_DETACH, NULL);
        }
        int committed = 0;
        for (int i = 0; i < Workers; ++i) {
            MEMORY_BASIC_INFORMATION region;
            if (!VirtualQuery(workers[i].slot, &region, sizeof(region))) return 8;
            if (region.AllocationBase == workers[i].slot && region.State == MEM_COMMIT &&
                region.RegionSize >= SLOT_BYTES) ++committed;
        }
        if (committed != expected[stage]) return 9 + stage;
    }
    for (int i = 0; i < Workers; ++i) {
        CloseHandle(threads[i]); CloseHandle(ready[i]); CloseHandle(workers[i].release);
    }
    puts("Committed pool slots: 4 active, 2 with one active, 1 at rest, 0 after detach.");
    return 0;
}
