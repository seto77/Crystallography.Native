#include <math.h>
#include <stdio.h>
#include <stdlib.h>
typedef struct { double re, im; } Z;
enum { N = 384 };
extern int zwork(int);
extern int zsolve(int, const Z *, Z *, Z *, Z *, Z *, int, double *);
static Z a[N*N], v[N*N], scratch[N*N], w[N];
static double rw[2*N];
// 261203Cl 追加: Link and test both private checked GEMM symbols along with ZGEEV.
#include <stdint.h>
extern int recipro_cgemm_checked(int,int,int,int,int,float,float,const void*,int,int64_t,const void*,int,int64_t,float,float,void*,int,int64_t);
extern int recipro_zgemm_checked(int,int,int,int,int,double,double,const void*,int,int64_t,const void*,int,int64_t,double,double,void*,int,int64_t);
int main(void) {
    for (int i = 0; i < N; ++i) {
        a[i+N*i] = (Z){0.01*i, 0.0001*(i%7)};
        if (i) {
            a[i+N*(i-1)] = (Z){0.003, 0.0006};
            a[i-1+N*i] = (Z){0.002, -0.0006};
        }
    }
    int len = zwork(N);
    if (len < 2*N) return 1;
    Z *work = calloc((size_t)len, sizeof(*work));
    if (!work || zsolve(N, a, w, v, scratch, work, len, rw)) return 2;
    double rr = 0, vv = 0;
    for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) {
        Z y = v[i+N*j];
        double re = -w[j].re*y.re + w[j].im*y.im;
        double im = -w[j].re*y.im - w[j].im*y.re;
        for (int k = i?i-1:0; k <= i+1 && k < N; ++k) {
            Z b = a[i+N*k], x = v[k+N*j];
            re += b.re*x.re - b.im*x.im;
            im += b.re*x.im + b.im*x.re;
        }
        rr += re*re + im*im; vv += y.re*y.re + y.im*y.im;
    }
    if (!(vv > 0 && sqrt(rr/vv) < 1e-10)) return 3;
    a[0].im = NAN;
    if (zsolve(N,a,w,v,scratch,work,len,rw) != 1) return 4;
    for (int i = 0; i < N; ++i) if (!isnan(w[i].re) || !isnan(w[i].im)) return 5;
    for (int i = 0; i < N*N; ++i) if (!isnan(v[i].re) || !isnan(v[i].im)) return 6;
    float af[2]={2,3}, bf[2]={4,5}, cf[2]={0,0};
    double ad[2]={2,3}, bd[2]={4,5}, cd[2]={0,0};
    if (recipro_cgemm_checked(2,0,1,1,1,1,0,af,1,1,bf,1,1,0,0,cf,1,1) || cf[0]!=23 || cf[1]!=-2) return 7;
    if (recipro_zgemm_checked(2,0,1,1,1,1,0,ad,1,1,bd,1,1,0,0,cd,1,1) || cd[0]!=23 || cd[1]!=-2) return 8;
    free(work);
    printf("N=%d residual %.4g, invalid input status 1 and all outputs NaN\n", N,sqrt(rr/vv));
    return 0;
}
