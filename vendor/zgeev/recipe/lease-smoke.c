/* 261203Cl 追加: fresh process for the real commit limit and the single idle slot. */
#include <windows.h>
#include <psapi.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include "slot_config.h"

extern int recipro_zgemm_checked(int,int,int,int,int,double,double,const void*,int,int64_t,
    const void*,int,int64_t,double,double,void*,int,int64_t);

// 261203Cl 追加: test admission, NaN poisoning, retry and idle reuse under a Windows job.
int main(void) {
    const SIZE_T slot = (SIZE_T)32 << RECIPRO_BLAS_BUFFER_EXPONENT;
    HANDLE job = CreateJobObjectW(NULL, NULL);
    if (!job || !AssignProcessToJobObject(job, GetCurrentProcess())) return 1;
    const double a[2] = {2, 3}, b[2] = {4, 5};
    double c[4] = {1, 1, 9, 7};
    const DWORD flags = JOB_OBJECT_LIMIT_PROCESS_MEMORY;
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limit = {0};
    limit.BasicLimitInformation.LimitFlags = flags;
    for (int i = 0; i < 3; ++i) {
        PROCESS_MEMORY_COUNTERS_EX mem = {0};
        if (!GetProcessMemoryInfo(GetCurrentProcess(), (PROCESS_MEMORY_COUNTERS*)&mem, sizeof(mem))) return 2;
        /* A fresh 16 MiB slot exceeds the first quota. Grant a slot for retry.
           Under the small final quota a retained idle slot can be used again. */
        limit.ProcessMemoryLimit = mem.PrivateUsage + (i == 1 ? slot : 0) + (SIZE_T)2 * 1024 * 1024;
        if (!SetInformationJobObject(job, JobObjectExtendedLimitInformation, &limit, sizeof(limit))) return 3;
        int status = recipro_zgemm_checked(2,0,1,1,1,1,0,a,1,1,b,1,1,0,0,c,2,2);
        if (c[2] != 9 || c[3] != 7) return 4;
        if (i == 0) {
            if (status != 6 || !isnan(c[0]) || !isnan(c[1])) return 5;
        } else if (status || c[0] != 23 || c[1] != -2) return 6;
    }
    CloseHandle(job);
    puts("Real job quota: status 6, NaN, same-process retry and final idle-slot reuse passed.");
    return 0;
}
