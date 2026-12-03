#include <stdint.h>
#include <string.h>
#include <stddef.h>
#include <limits.h>
#include "lease.h"
/* Interleaved complex double, column-major. 261203Cl: LLVM flang's trailing character widths
   are size_t. The v0.3.34 C translation of ZGEEV has no trailing widths. */
typedef struct {double re, im;} z;
#if defined(GNU_FORTRAN) || defined(LLVM_FORTRAN)
#define WIDTHS ,size_t,size_t
#define CHAR_ARGS ,(size_t)1,(size_t)1
#else
#define WIDTHS
#define CHAR_ARGS
#endif
extern void zgeev_(const char *,const char *,const int *,z *,const int *,z *,z *,
    const int *,z *,const int *,z *,const int *,double *,int * WIDTHS);
#if defined(F_STATIC)
#define API
#else
#define API __declspec(dllexport)
#endif
// 261203Cl 追加
static int finite_array(const z *v,size_t count) {
    const unsigned char *p=(const unsigned char *)v;
    for(size_t i=0;i<count*2;i++) {
        uint64_t b; memcpy(&b,p+8*i,8);
        if ((b&UINT64_C(0x7ff0000000000000))==UINT64_C(0x7ff0000000000000)) return 0;
    }
    return 1;
}
// 261203Cl 追加
static void poison(z *v,size_t count) {
    uint64_t bits=UINT64_C(0x7ff8000000000000);
    for(size_t i=0;i<count*2;i++) memcpy((unsigned char *)v+8*i,&bits,8);
}
// 261203Cl 追加
static void solve(int n,z *a,z *w,z *v,z *work,int len,double *rw,int *info) {
    z unused={0,0}; int one=1;
    zgeev_("N","V",&n,a,&n,w,&unused,&one,v,&n,work,&len,rw,info CHAR_ARGS);
}
// 261203Cl 追加
API int zwork(int n) {
    if(n<1 || n>INT_MAX/2) return 0;
    z a={0,0},w={0,0},v={0,0},query={0,0}; double rw=0; int info=0;
    solve(n,&a,&w,&v,&query,-1,&rw,&info);
    return info==0 && query.re>=2.0*n && query.re<=INT_MAX ? (int)query.re:0;
}
/* A/W/V/scratch/work/rwork are disjoint, sizes N*N/N/N*N/N*N/LWORK/2*N.
   Callers own each worker's buffers. The private packing slot is owned by this DLL. */
// 261203Cl 追加
API int zsolve(int n,const z *a,z *w,z *v,z *scratch,z *work,int len,double *rw) {
    if(n<=0 || n>INT_MAX/2 || (size_t)n>SIZE_MAX/sizeof(z)/(size_t)n ||
       !a || !w || !v || !scratch || !work || !rw || len<2*n) return 5;
    size_t count=(size_t)n*n;
    int st=0, info=0;
    if(!finite_array(a,count)) st=1;
    else {
        BlasLease lease = {0};
        /* Complex Level 2 strides and alignment: bound all vectors in the fixed slot. */
        st = (size_t)n > (SLOT_BYTES - 65536) / 64 ? 6 : begin_lease(&lease);
        if (st == 0) {
            memcpy(scratch,a,count*sizeof(z));
            solve(n,scratch,w,v,work,len,rw,&info);
            st = lease.status;
            end_lease(&lease);
            if (!st && info < 0) st=5;
            if (!st && info > 0) st=2;
            if (!st && (!finite_array(w,n) || !finite_array(v,count))) st=3;
        }
    }
    if(st) { poison(w,n); poison(v,count); }
    return st;
}

// 261203Cl 追加: Only called after the checked wrapper validates dimensions, spans and inputs.
extern void cgemm_(const char*,const char*,const int*,const int*,const int*,const void*,const void*,const int*,
    const void*,const int*,const void*,void*,const int*);
extern void zgemm_(const char*,const char*,const int*,const int*,const int*,const void*,const void*,const int*,
    const void*,const int*,const void*,void*,const int*);
// 261203Cl 追加
int recipro_blas_product(int single,char opA,char opB,int m,int n,int k,const void* alpha,
    const void* a,int lda,const void* b,int ldb,const void* beta,void* c,int ldc) {
    BlasLease lease = {0};
    int status = begin_lease(&lease);
    if (status) return status;
    if (single) cgemm_(&opA,&opB,&m,&n,&k,alpha,a,&lda,b,&ldb,beta,c,&ldc);
    else zgemm_(&opA,&opB,&m,&n,&k,alpha,a,&lda,b,&ldb,beta,c,&ldc);
    status = lease.status;
    end_lease(&lease);
    return status;
}
