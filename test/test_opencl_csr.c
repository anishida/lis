/* GPU correctness and transfer-reuse regression. Exit 77 = no FP64 GPU. */
/* setenv, unsetenv and strdup under -std=c11. */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
#include "../src/matvec/lis_matvec_opencl.h"
#include "../src/matvec/lis_opencl_multigpu.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef LIS_SA_COARSE
/* The native smoothed-aggregation cycle, as the reference for the device. */
#undef lis_malloc
#undef lis_free
#define lis_malloc(n,tag) malloc(n)
#define lis_free(p) free(p)
#include "../src/precon/lis_mfamg_sa.h"
#include "../src/precon/lis_mfamg_sa.inc"
#undef lis_malloc
#undef lis_free
#endif

static int matches(const double *y, const double *expected, int n)
{
    int i;
    for (i = 0; i < n; ++i) {
        if (!(fabs(y[i] - expected[i]) <= 1e-12)) {
            fprintf(stderr, "row %d: got %.17g, expected %.17g\n",
                    i, y[i], expected[i]);
            return 0;
        }
    }
    return 1;
}

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #expr); goto done; \
} } while (0)

/* Non-power-of-two length forces multiple reduction passes. No vector
 * transfer between copy, scale, AXPY, DOT and NRM2.
 */
static int test_device_blas(lis_opencl_state *s)
{
    enum { N = 513 };
    double x[N], y[N], want = 0.0, result, paired, extreme[2];
    cl_mem dx = NULL, dy = NULL;
    cl_int err;
    int i, ok = 0, mode, previous=s->spmv_policy;
    for (i = 0; i < N; ++i) {
        x[i] = (double)(i % 19 - 9);
        want += x[i] * x[i];
    }
    dx = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE | CL_MEM_COPY_HOST_PTR,
                                sizeof(x), x, &err);
    if (err != CL_SUCCESS || !dx) goto done;
    dy = s->cl.clCreateBuffer(s->context, CL_MEM_READ_WRITE, sizeof(y), NULL, &err);
    if (err != CL_SUCCESS || !dy) goto done;

    if (!lis_opencl_vec_copy(s, N, dx, dy) ||
        !lis_opencl_vec_scale(s, N, -2.0, dy) ||
        !lis_opencl_vec_axpy(s, N, 3.0, dx, dy) ||
        !lis_opencl_vec_dot(s, N, dx, dy, &result) ||
        !(fabs(result - want) <= 1e-10) ||
        !lis_opencl_vec_nrm2(s, N, dy, &result) ||
        !(fabs(result - sqrt(want)) <= 1e-10) ||
        !lis_opencl_vec_dot_norm(s,N,dx,dy,&paired,&result) ||
        !(fabs(paired-want)<=1e-10) || !(fabs(result-sqrt(want))<=1e-10))
        goto done;
    if (s->cl.clEnqueueReadBuffer(s->queue, dy, CL_TRUE, 0, sizeof(y),
                                y, 0, NULL, NULL) != CL_SUCCESS ||
        !matches(y, x, N)) goto done;

    /* Chain resident CSR (last uploaded matrix: diag(5,6)) and DOT. */
    extreme[0] = 2.0; extreme[1] = 3.0;
    if (s->cl.clEnqueueWriteBuffer(s->queue, dx, CL_TRUE, 0, sizeof(extreme),
                                  extreme, 0, NULL, NULL) != CL_SUCCESS ||
        !lis_opencl_spmv_device(s, 2, dx, dy) ||
        !lis_opencl_vec_dot(s, 2, dy, dy, &result) ||
        !(fabs(result - 424.0) <= 1e-12) ||
        lis_opencl_spmv_device(s, 2, dx, dx)) goto done;
    for(mode=0;mode<3;++mode) {
        const double aq[]={10.0,18.0};
        size_t calls=s->spmv_scalar_calls;
        s->spmv_policy=mode;
        if(mode==1) {
            if(lis_opencl_cg_spmv_dot(s,2,dx,dy,&result) ||
               s->spmv_scalar_calls!=calls) goto done;
        } else if(!lis_opencl_cg_spmv_dot(s,2,dx,dy,&result) ||
                  s->spmv_scalar_calls!=calls+1 ||
                  !(fabs(result-74.0)<=1e-12) ||
                  s->cl.clEnqueueReadBuffer(s->queue,dy,CL_TRUE,0,sizeof(aq),y,0,NULL,NULL)!=CL_SUCCESS ||
                  !matches(y,aq,2)) goto done;
    }
    s->spmv_policy=previous;
    puts("PASS: scalar and auto short-row fused SpMV/DOT; group excluded");
    {
        int chosen=-1;
        size_t scalar=s->spmv_scalar_calls,group=s->spmv_group_calls;
        s->spmv_policy=2;
        if(!lis_opencl_cg_spmv_tune(s,2,dx,dy,1,&chosen) ||
           chosen<0 || chosen>3 || s->spmv_policy!=2 ||
           s->spmv_scalar_calls!=scalar || s->spmv_group_calls!=group) goto done;
        if(s->tune_cached) {
            int again=-1;
            if(!lis_opencl_cg_spmv_tune(s,2,dx,dy,1,&again) || again!=chosen ||
               s->spmv_scalar_calls!=scalar || s->spmv_group_calls!=group) goto done;
        }
        if(!lis_opencl_spmv_tune_probe(s,2,dx,dy,chosen,&result) ||
           !(fabs(result-74.0)<=1e-12)) goto done;
        s->spmv_policy=previous;
        puts("PASS: measured SpMV tuning probes and counter isolation");
    }

    /* Scale-safe norm: direct squaring would overflow or underflow. */
    extreme[0] = 3e200; extreme[1] = -4e200;
    if (s->cl.clEnqueueWriteBuffer(s->queue, dx, CL_TRUE, 0, sizeof(extreme),
                                  extreme, 0, NULL, NULL) != CL_SUCCESS ||
        !lis_opencl_vec_nrm2(s, 2, dx, &result) ||
        !(fabs(result / 5e200 - 1.0) <= 1e-12)) goto done;
    extreme[0] = 3e-200; extreme[1] = 4e-200;
    if (s->cl.clEnqueueWriteBuffer(s->queue, dx, CL_TRUE, 0, sizeof(extreme),
                                  extreme, 0, NULL, NULL) != CL_SUCCESS ||
        !lis_opencl_vec_nrm2(s, 2, dx, &result) ||
        !(fabs(result / 5e-200 - 1.0) <= 1e-12)) goto done;
    /* DOT remains finite while NRM2 must not square the large input. */
    extreme[0]=3e200; extreme[1]=-4e200;
    if(s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,sizeof(extreme),extreme,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    extreme[0]=3e-200; extreme[1]=-4e-200;
    if(s->cl.clEnqueueWriteBuffer(s->queue,dy,CL_TRUE,0,sizeof(extreme),extreme,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_vec_dot_norm(s,2,dx,dy,&paired,&result) ||
       !(fabs(paired-25.0)<=1e-12) || !(fabs(result/5e200-1.0)<=1e-12) ||
       !lis_opencl_vec_dot_norm(s,2,dy,dx,&paired,&result) ||
       !(fabs(paired-25.0)<=1e-12) || !(fabs(result/5e-200-1.0)<=1e-12)) goto done;
    if(!lis_opencl_vec_dot_norm(s,0,NULL,NULL,&paired,&result) || paired!=0 || result!=0) goto done;
    if (!lis_opencl_vec_dot(s, 0, NULL, NULL, &result) || result != 0.0 ||
        !lis_opencl_vec_nrm2(s, 0, NULL, &result) || result != 0.0 ||
        !lis_opencl_vec_scale(s, 0, 1.0, NULL) ||
        lis_opencl_vec_axpy(s, -1, 1.0, dx, dy)) goto done;
    ok = 1;
done:
    s->spmv_policy=previous;
    if (s->queue) s->cl.clFinish(s->queue);
    if (dy) s->cl.clReleaseMemObject(dy);
    if (dx) s->cl.clReleaseMemObject(dx);
    if (!ok) fprintf(stderr, "FAIL: native FP64 device BLAS\n");
    return ok;
}

/* Exercise the scaled kernel directly, regardless of the CG opt-in.
 * Include multi-pass, tails, overflow, tiny values and hypot special values. */
static int test_scaled_dot_norm(lis_opencl_state *s)
{
    enum { N=513 };
    const int lengths[]={1,2,127,128,129,255,256,257,N};
    double x[N],y[N],dot,norm,old_dot,old_norm;
    cl_mem dx=NULL,dy=NULL;
    cl_int err;
    int i,k,j,n,ok=0;
    size_t before=s->dot_norm_scaled_calls;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(x),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    dy=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(y),NULL,&err);
    if(err!=CL_SUCCESS || !dy) goto done;
    for(k=0;k<8;++k) {
        for(i=0;i<N;++i) {
            y[i]=0.0;
            switch(k) {
            case 0: x[i]=0.0; break;
            case 1: x[i]=(double)(i%19-9); y[i]=x[i]; break;
            case 2: x[i]=(i%2?-4.0:3.0)*1e300; y[i]=1e-300; break;
            case 3: x[i]=(i%2?-4.0:3.0)*1e-300; y[i]=1e300; break;
            case 4: x[i]=i%2?1e300:1e-300; y[i]=1e-300; break;
            case 5: x[i]=DBL_MAX; break;
            case 6: x[i]=i==0?NAN:1.0; break;
            default: x[i]=i==0?NAN:(i==1?INFINITY:1.0); break;
            }
        }
        CHECK(s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,sizeof(x),x,0,NULL,NULL)==CL_SUCCESS);
        CHECK(s->cl.clEnqueueWriteBuffer(s->queue,dy,CL_TRUE,0,sizeof(y),y,0,NULL,NULL)==CL_SUCCESS);
        for(j=0;j<(int)(sizeof(lengths)/sizeof(lengths[0]));++j) {
            long double ref=0.0L, ref_dot=0.0L;
            n=lengths[j];
            for(i=0;i<n;++i) { ref=hypotl(ref,(long double)x[i]); ref_dot+=(long double)x[i]*y[i]; }
            CHECK(lis_opencl_vec_dot_norm_scaled(s,n,dx,dy,&dot,&norm));
            CHECK(lis_opencl_vec_dot_norm(s,n,dx,dy,&old_dot,&old_norm));
            if(isnan(ref)) { CHECK(isnan(norm)); CHECK(isnan(old_norm)); }
            else if(isinf(ref) || ref>(long double)DBL_MAX) {
                CHECK(isinf(norm) && norm>0); CHECK(isinf(old_norm) && old_norm>0);
            } else if(ref==0) { CHECK(norm==0); CHECK(old_norm==0); }
            else {
                CHECK(isfinite(norm) && fabsl((long double)norm/ref-1.0L)<=1e-12L);
                CHECK(isfinite(old_norm) && fabsl((long double)old_norm/ref-1.0L)<=1e-12L);
            }
            if(k<6) {
                CHECK(isfinite(dot) && fabsl((long double)dot-ref_dot)<=1e-12L*(1.0L+fabsl(ref_dot)));
                CHECK(isfinite(old_dot) && fabsl((long double)old_dot-ref_dot)<=1e-12L*(1.0L+fabsl(ref_dot)));
            }
        }
    }
    CHECK(s->dot_norm_scaled_calls-before==8*sizeof(lengths)/sizeof(lengths[0]));
    CHECK(lis_opencl_vec_dot_norm_scaled(s,0,NULL,NULL,&dot,&norm) && dot==0 && norm==0);
    CHECK(!lis_opencl_vec_dot_norm_scaled(s,-1,dx,dy,&dot,&norm));
    CHECK(!lis_opencl_vec_dot_norm_scaled(s,1,dx,dy,&dot,&dot));
    ok=1;
    printf("PASS: scaled DOT/NRM2 (72 cases, zero length and invalid arguments)\n");
done:
    if(s->queue) s->cl.clFinish(s->queue);
    if(dy) s->cl.clReleaseMemObject(dy);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* FP64 DOT/NRM2 uses a two-entry tree below 32768 entries and a 32-entry
 * kernel from there. Cover block tails, several passes, several
 * work-group widths and values that naive squaring cannot handle. */
static int test_wide_reduction(lis_opencl_state *s)
{
    enum { N=131073, KINDS=11 };
    const int lengths[]={1,31,33,4097,8193,32767,32768,32769,N};
    const int nl=(int)(sizeof(lengths)/sizeof(lengths[0]));
    double *x=NULL,*y=NULL,dot,norm;
    cl_mem dx=NULL,dy=NULL;
    cl_int err;
    size_t widths[3],saved=0,saved_wide=0;
    int i,j,k,w,n,ok=0;
    x=malloc(N*sizeof(*x)); y=malloc(N*sizeof(*y));
    if(!x || !y) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,N*sizeof(*x),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    dy=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,N*sizeof(*y),NULL,&err);
    if(err!=CL_SUCCESS || !dy) goto done;
    CHECK(lis_opencl_vec_nrm2(s,1,dx,&norm)); /* initialize the reduction */
    saved=s->reduction_local;
    saved_wide=s->reduction_wide_local;
    CHECK(saved>0 && saved_wide>0);
    widths[0]=saved; widths[1]=saved<2?saved:2; widths[2]=saved<16?saved:16;
    for(k=0;k<KINDS;++k) {
        for(j=0;j<nl;++j) {
            long double ref=0.0L,ref_dot=0.0L,ref_abs=0.0L;
            n=lengths[j];
            for(i=0;i<N;++i) {
                double v=(double)(i%23-11)+0.25;
                y[i]=(double)(i%7-3);
                switch(k) {
                case 0: x[i]=v; break;
                case 1: x[i]=v*1e300; break;
                case 2: x[i]=v*1e-300; break;
                case 3: x[i]=v*1e-310; break;                /* subnormal */
                case 4: x[i]=v*(i%3==0?1e200:i%3==1?1e-200:1.0); break;
                case 5: x[i]=i==n-1?1e307:v; break;         /* large tail */
                case 6: x[i]=0.0; break;
                case 7: x[i]=DBL_MAX; break;
                case 8: x[i]=i==n-1?NAN:v; break;
                case 9: x[i]=i==n/2?INFINITY:v; break;
                default: x[i]=i==0?NAN:i==n-1?INFINITY:v; break;
                }
            }
            for(i=0;i<n;++i) {
                ref=hypotl(ref,(long double)x[i]);
                if(k==0) { ref_dot+=(long double)x[i]*y[i]; ref_abs+=fabsl((long double)x[i]*y[i]); }
            }
            CHECK(s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,n*sizeof(*x),x,0,NULL,NULL)==CL_SUCCESS);
            CHECK(s->cl.clEnqueueWriteBuffer(s->queue,dy,CL_TRUE,0,n*sizeof(*y),y,0,NULL,NULL)==CL_SUCCESS);
            for(w=0;w<3;++w) {
                s->reduction_local=widths[w];
                s->reduction_wide_local=widths[w]<saved_wide?widths[w]:saved_wide;
                CHECK(lis_opencl_vec_nrm2(s,n,dx,&norm));
                /* Inf with NaN may give either; it must not look finite. */
                if(k==10) CHECK(!isfinite(norm));
                else if(isnan(ref)) CHECK(isnan(norm));
                else if(isinf(ref) || ref>(long double)DBL_MAX) CHECK(isinf(norm) && norm>0);
                else if(ref==0) CHECK(norm==0);
                else CHECK(isfinite(norm) && fabsl((long double)norm/ref-1.0L)<=1e-11L);
                if(k==0) {
                    CHECK(lis_opencl_vec_dot(s,n,dx,dy,&dot));
                    CHECK(isfinite(dot) && fabsl((long double)dot-ref_dot)<=1e-12L*(1.0L+ref_abs));
                }
            }
            s->reduction_local=saved;
            s->reduction_wide_local=saved_wide;
        }
    }
    ok=1;
    puts("PASS: wide FP64 DOT/NRM2 reductions, tails, passes, widths and extreme values");
done:
    if(saved) s->reduction_local=saved;
    if(saved_wide) s->reduction_wide_local=saved_wide;
    if(s->queue) s->cl.clFinish(s->queue);
    if(dy) s->cl.clReleaseMemObject(dy);
    if(dx) s->cl.clReleaseMemObject(dx);
    free(y); free(x);
    if(!ok) fprintf(stderr,"FAIL: wide FP64 reductions\n");
    return ok;
}

/* Distinct right/left operands, non-power-of-two length and multiple
 * reduction passes. Compare both modes against independent CPU CSR. */
static int test_bicg_spmv_dots(lis_opencl_state *s)
{
    enum { N=513, NNZ=2*N };
    int ptr[N+1],idx[NNZ],i,j,mode,omega,ok=0,previous=s->spmv_policy;
    double val[NNZ],x[N],left[N],want[N],got[N],dot=0,square=0,a,b;
    cl_mem dl=NULL;
    cl_int err;
    size_t before;
    for(i=0;i<N;++i) {
        ptr[i]=2*i;idx[2*i]=i;idx[2*i+1]=(i+1)%N;
        val[2*i]=2;val[2*i+1]=-1;
        x[i]=(double)(i%11-5);left[i]=(double)(i%7-3);
    }
    ptr[N]=NNZ;
    for(i=0;i<N;++i) {
        want[i]=0;
        for(j=ptr[i];j<ptr[i+1];++j) want[i]+=val[j]*x[idx[j]];
        dot+=left[i]*want[i];square+=want[i]*want[i];
    }
    s->spmv_policy=0;
    if(!lis_opencl_csr_spmv_cached(s,N,NNZ,ptr,idx,val,x,got) || !matches(got,want,N)) goto done;
    dl=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,sizeof(left),left,&err);
    if(err!=CL_SUCCESS || !dl) goto done;
    for(mode=0;mode<3;++mode) {
        s->spmv_policy=mode;
        for(omega=0;omega<2;++omega) {
            before=s->bicg_spmv_dots_calls;
            a=123;b=456;
            if(mode==1) {
                if(lis_opencl_bicg_spmv_dots(s,N,omega,s->buffers[3],dl,s->buffers[4],&a,&b) ||
                   a!=123 || b!=456 || s->bicg_spmv_dots_calls!=before) goto done;
            } else {
                size_t scalar=s->spmv_scalar_calls;
                if(!lis_opencl_bicg_spmv_dots(s,N,omega,s->buffers[3],dl,s->buffers[4],&a,&b) ||
                   a!=dot || b!=(omega?square:0) || s->bicg_spmv_dots_calls!=before+1 ||
                   s->spmv_scalar_calls!=scalar+1 ||
                   s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
                   !matches(got,want,N)) goto done;
            }
        }
    }
    before=s->bicg_spmv_dots_calls;a=123;b=456;
    if(lis_opencl_bicg_spmv_dots(s,N,2,s->buffers[3],dl,s->buffers[4],&a,&b) ||
       lis_opencl_bicg_spmv_dots(s,N,0,s->buffers[3],s->buffers[4],s->buffers[4],&a,&b) ||
       lis_opencl_bicg_spmv_dots(s,N,1,s->buffers[3],dl,s->buffers[4],&a,&a) ||
       a!=123 || b!=456 || s->bicg_spmv_dots_calls!=before) goto done;
    puts("PASS: BiCGSTAB fused SpMV/DOT alpha and omega, tail and group exclusion");
    ok=1;
done:
    s->spmv_policy=previous;
    if(dl) s->cl.clReleaseMemObject(dl);
    return ok;
}

/* A failed GPU trial is transactional, including its reported metadata. */
/* One group, tail, multi-pass, and overflow-safe norms after AXPY. */
static int test_axpy_norm(lis_opencl_state *s)
{
    enum { N=513 };
    const int lengths[]={1,127,128,129,255,256,257,513};
    double x[N],y[N],ref[N],got[N],norm,want,scale;
    cl_mem dx=NULL,dy=NULL;
    cl_int err;
    int i,j,k,ok=0,n;
    size_t before=s->axpy_norm_calls;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(x),NULL,&err);
    CHECK(err==CL_SUCCESS && dx);
    dy=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(y),NULL,&err);
    CHECK(err==CL_SUCCESS && dy);
    for(k=0;k<3;++k) {
        scale=k==0?1.0:k==1?1e200:1e-200;
        for(i=0;i<N;++i) { x[i]=(i%7-3)*scale; y[i]=(i%11-5)*scale; }
        CHECK(s->cl.clEnqueueWriteBuffer(s->queue,dx,CL_TRUE,0,sizeof(x),x,0,NULL,NULL)==CL_SUCCESS);
        for(j=0;j<(int)(sizeof(lengths)/sizeof(lengths[0]));++j) {
            n=lengths[j]; want=0;
            for(i=0;i<n;++i) { ref[i]=y[i]-0.5*x[i]; want=hypot(want,ref[i]); }
            CHECK(s->cl.clEnqueueWriteBuffer(s->queue,dy,CL_TRUE,0,sizeof(y),y,0,NULL,NULL)==CL_SUCCESS);
            CHECK(lis_opencl_vec_axpy_norm(s,n,-0.5,dx,dy,&norm));
            CHECK(isfinite(norm) && fabs(norm/want-1.0)<1e-12);
            CHECK(s->cl.clEnqueueReadBuffer(s->queue,dy,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)==CL_SUCCESS);
            for(i=0;i<n;++i) CHECK(fabs((got[i]-ref[i])/scale)<1e-12);
            for(i=n;i<N;++i) CHECK(got[i]==y[i]);
        }
    }
    CHECK(!lis_opencl_vec_axpy_norm(s,N,1,dx,dx,&norm));
    CHECK(!lis_opencl_vec_axpy_norm(s,-1,1,dx,dy,&norm));
    CHECK(!lis_opencl_vec_axpy_norm(s,N,NAN,dx,dy,&norm));
    CHECK(lis_opencl_vec_axpy_norm(s,0,1,NULL,NULL,&norm) && norm==0);
    CHECK(s->axpy_norm_calls-before==24);
    puts("PASS: fused AXPY/NRM2 stable norm, tail and invalid arguments (24 cases)");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    if(dx) s->cl.clReleaseMemObject(dx);
    if(dy) s->cl.clReleaseMemObject(dy);
    return ok;
}

/* Dense overlapping basis vectors, exact binary fractions, all tail
 * widths and the maximum supported basis size. Compare independent CPU
 * sum and the original sequence of device AXPYs. */
/* Test the exact projection identity using explicitly defined C and ZU.
 * C=e0,e1 and ZU=(0.5,0,1),(0,2,-1).
 */
static int test_recycle_project(lis_opencl_state *s)
{
    enum { N=3,K=2 };
    double ch[K][N]={{1,0,0},{0,1,0}};
    double zh[K][N]={{0.5,0,1},{0,2,-1}};
    double xh[N]={1,2,3},rh[N]={2,-3,4};
    const double want_x[N]={2,-4,8},want_r[N]={0,0,4};
    cl_mem c[K]={0},zu[K]={0},bad[K]={0},x=NULL,r=NULL;
    cl_int err;
    int i,ok=0;
    for(i=0;i<K;++i) {
        c[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
            sizeof(ch[i]),ch[i],&err);
        CHECK(err==CL_SUCCESS && c[i]);
        zu[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
            sizeof(zh[i]),zh[i],&err);
        CHECK(err==CL_SUCCESS && zu[i]);
    }
    x=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(xh),xh,&err);
    CHECK(err==CL_SUCCESS && x);
    r=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(rh),rh,&err);
    CHECK(err==CL_SUCCESS && r);
    CHECK(lis_opencl_recycle_project(s,N,0,NULL,NULL,x,r));
    bad[0]=c[0];bad[1]=r;
    CHECK(!lis_opencl_recycle_project(s,N,K,bad,zu,x,r));
    CHECK(!lis_opencl_recycle_project(s,N,K,c,zu,x,x));
    CHECK(!lis_opencl_recycle_project(s,N,N+1,c,zu,x,r));
    CHECK(lis_opencl_recycle_project(s,N,K,c,zu,x,r));
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,sizeof(xh),xh,0,NULL,NULL)==CL_SUCCESS);
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,r,CL_TRUE,0,sizeof(rh),rh,0,NULL,NULL)==CL_SUCCESS);
    CHECK(matches(xh,want_x,N) && matches(rh,want_r,N));
    /* Reapplying an already-orthogonal projection must be idempotent. */
    CHECK(lis_opencl_recycle_project(s,N,K,c,zu,x,r));
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,sizeof(xh),xh,0,NULL,NULL)==CL_SUCCESS);
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,r,CL_TRUE,0,sizeof(rh),rh,0,NULL,NULL)==CL_SUCCESS);
    CHECK(matches(xh,want_x,N) && matches(rh,want_r,N));
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    if(x) s->cl.clReleaseMemObject(x);
    if(r) s->cl.clReleaseMemObject(r);
    for(i=0;i<K;++i) {
        if(c[i]) s->cl.clReleaseMemObject(c[i]);
        if(zu[i]) s->cl.clReleaseMemObject(zu[i]);
    }
    return ok;
}

/* Non-axis orthonormal C. For A=diag(2,4,0.5), w=A*z,
 * reconstruct the Arnoldi column and check A*(z-ZU*B)=w_projected.
 * This catches wrong signs and lost recycle coefficients independently
 * of the device implementation.
 */
static int test_recycle_arnoldi(lis_opencl_state *s)
{
    enum { N=3,K=2 };
    double ch[K][N]={{0.6,0.8,0},{0,0,1}};
    double zh[K][N]={{0.3,0.2,0},{0,0,2}};
    double wh[N]={7,1,-2},xh[N]={3.5,0.25,-4};
    const double original[N]={7,1,-2},diag[N]={2,4,0.5};
    const double want_w[N]={4,-3,0},want_x[N]={2,-0.75,0};
    double b[K]={123,456},badgamma[K]={1,NAN},recon;
    cl_mem c[K]={0},zu[K]={0},bad[K]={0},w=NULL,x=NULL;
    cl_int err;
    int i,j,ok=0;
    for(i=0;i<K;++i) {
        c[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
            sizeof(ch[i]),ch[i],&err);
        CHECK(err==CL_SUCCESS && c[i]);
        zu[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
            sizeof(zh[i]),zh[i],&err);
        CHECK(err==CL_SUCCESS && zu[i]);
    }
    w=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(wh),wh,&err);
    CHECK(err==CL_SUCCESS && w);
    x=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(xh),xh,&err);
    CHECK(err==CL_SUCCESS && x);
    CHECK(lis_opencl_recycle_arnoldi(s,N,0,NULL,w,NULL));
    bad[0]=c[0];bad[1]=c[0];
    CHECK(!lis_opencl_recycle_arnoldi(s,N,K,bad,w,b));
    bad[1]=w;
    CHECK(!lis_opencl_recycle_arnoldi(s,N,K,bad,w,b));
    CHECK(!lis_opencl_recycle_arnoldi(s,N,N+1,c,w,b));
    CHECK(b[0]==123 && b[1]==456);
    CHECK(lis_opencl_recycle_arnoldi(s,N,K,c,w,b));
    CHECK(fabs(b[0]-5.0)<=1e-12 && fabs(b[1]+2.0)<=1e-12);
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,w,CL_TRUE,0,sizeof(wh),wh,0,NULL,NULL)==CL_SUCCESS);
    CHECK(matches(wh,want_w,N));
    CHECK(!lis_opencl_recycle_correct(s,N,K,zu,badgamma,x));
    bad[0]=zu[0];bad[1]=x;
    CHECK(!lis_opencl_recycle_correct(s,N,K,bad,b,x));
    CHECK(lis_opencl_recycle_correct(s,N,K,zu,b,x));
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,sizeof(xh),xh,0,NULL,NULL)==CL_SUCCESS);
    CHECK(matches(xh,want_x,N));
    for(i=0;i<N;++i) {
        recon=wh[i];
        for(j=0;j<K;++j) recon+=ch[j][i]*b[j];
        CHECK(fabs(recon-original[i])<=1e-12);
        CHECK(fabs(diag[i]*xh[i]-wh[i])<=1e-12);
    }
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    if(w) s->cl.clReleaseMemObject(w);
    if(x) s->cl.clReleaseMemObject(x);
    for(i=0;i<K;++i) {
        if(c[i]) s->cl.clReleaseMemObject(c[i]);
        if(zu[i]) s->cl.clReleaseMemObject(zu[i]);
    }
    return ok;
}

/* Exercise a full augmented trial with a fixed solution-space seed.
 * The original initial guess and result metadata must survive a rejected
 * rank-deficient seed or iteration budget. Changing values under the
 * same CSR pattern must rebuild the image space before using it.
 */
static int test_recycle_trial(lis_opencl_state *s)
{
    enum { N=3,NNZ=7 };
    const int ptr[]={0,2,5,7},idx[]={0,1,0,1,2,1,2};
    const double val[2][NNZ]={{4,-2,1,4,-1,-1,3},{6,-1,1,5,-2,-1,4}};
    const double exact[2][N]={{1,2,3},{2,-1,3}};
    const double initial[N]={0.25,-0.5,0.75},seed0[N]={1,1,0};
    const double badseed[N]={NAN,0,0};
    const double *seed[]={seed0,seed0},*invalid[]={badseed};
    double x[N],b[N],r[N],diag[N],residual,bnorm;
    int i,j,variant,iter;
    for(variant=0;variant<2;++variant) {
        bnorm=0;
        for(i=0;i<N;++i) {
            b[i]=r[i]=0;
            for(j=ptr[i];j<ptr[i+1];++j) {
                b[i]+=val[variant][j]*exact[variant][idx[j]];
                r[i]-=val[variant][j]*initial[idx[j]];
                if(idx[j]==i) diag[i]=1.0/val[variant][j];
            }
            r[i]+=b[i];bnorm=hypot(bnorm,b[i]);
        }
        memcpy(x,initial,sizeof(x));iter=-1;residual=99;
        if(!lis_opencl_gmres_trial_recycled(s,N,NNZ,ptr,idx,val[variant],b,r,
              variant?diag:NULL,x,1.0/bnorm,1e-12,2,3,&iter,&residual,1,seed) ||
           iter!=2 || !(residual<=1e-12) || !matches(x,exact[variant],N)) return 0;
        memcpy(x,initial,sizeof(x));iter=-1;residual=99;
        if(lis_opencl_gmres_trial_recycled(s,N,NNZ,ptr,idx,val[variant],b,r,
              NULL,x,1.0/bnorm,1e-12,20,3,&iter,&residual,2,seed) ||
           memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99) return 0;
        if(lis_opencl_gmres_trial_recycled(s,N,NNZ,ptr,idx,val[variant],b,r,
              NULL,x,1.0/bnorm,1e-12,20,3,&iter,&residual,1,invalid) ||
           memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99) return 0;
        if(lis_opencl_gmres_trial_recycled(s,N,NNZ,ptr,idx,val[variant],b,r,
              NULL,x,1.0/bnorm,1e-12,1,3,&iter,&residual,1,seed) ||
           memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99) return 0;
    }
    /* RHS whose correction lies entirely in the recycle space. */
    memcpy(x,initial,sizeof(x));iter=-1;residual=99;bnorm=0;
    for(i=0;i<N;++i) {
        b[i]=r[i]=0;
        for(j=ptr[i];j<ptr[i+1];++j) {
            b[i]+=val[0][j]*(initial[idx[j]]+2.0*seed0[idx[j]]);
            r[i]+=val[0][j]*2.0*seed0[idx[j]];
        }
        bnorm=hypot(bnorm,b[i]);
    }
    if(!lis_opencl_gmres_trial_recycled(s,N,NNZ,ptr,idx,val[0],b,r,
        NULL,x,1.0/bnorm,1e-12,2,3,&iter,&residual,1,seed) ||
       iter!=0 || !(residual<=1e-12)) return 0;
    for(i=0;i<N;++i) if(!(fabs(x[i]-initial[i]-2.0*seed0[i])<=1e-12)) return 0;
    puts("PASS: fixed-recycle augmented OpenCL trial, changed values and transactional rejection");
    return 1;
}

/* Explicit flexible-space pencil: C=e0, V=(e1,e2),
 * ZU=e0/2, Z=(1,2,3). With the given column of A*Z, G must
 * contain the C coupling and raw (not Givens-rotated) Hessenberg.
 * F includes C^T Z and V^T Z, not an identity shortcut.
 */
static int test_recycle_pencil(lis_opencl_state *s)
{
    enum { N=3 };
    double host[5][N]={{1,0,0},{0.5,0,0},{0,1,0},{0,0,1},{1,2,3}};
    const double hr[]={4,5},bc[]={6};
    const double wantg[]={1,0,0,6,4,5},wantf[]={0.5,0,0,1,2,3};
    double G[6],F[6],bad[]={NAN};
    cl_mem buf[5]={0},rc[1],rzu[1],v[2],z[1];
    cl_int err;
    int i,ok=0;
    for(i=0;i<5;++i) {
        buf[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
            sizeof(host[i]),host[i],&err);
        CHECK(err==CL_SUCCESS && buf[i]);
    }
    rc[0]=buf[0];rzu[0]=buf[1];v[0]=buf[2];v[1]=buf[3];z[0]=buf[4];
    CHECK(!lis_opencl_recycle_pencil(s,N,1,1,rc,rzu,v,z,hr,2,bad,1,G,F));
    CHECK(!lis_opencl_recycle_pencil(s,N,1,1,rc,rzu,v,z,hr,1,bc,1,G,F));
    CHECK(lis_opencl_recycle_pencil(s,N,1,1,rc,rzu,v,z,hr,2,bc,1,G,F));
    CHECK(matches(G,wantg,6) && matches(F,wantf,6));
    CHECK(lis_opencl_recycle_pencil(s,N,0,1,NULL,NULL,v,z,hr,2,NULL,0,G,F));
    CHECK(matches(G,hr,2) && fabs(F[0]-2)<=1e-12 && fabs(F[1]-3)<=1e-12);
    ok=1;
done:
    for(i=0;i<5;++i) if(buf[i]) s->cl.clReleaseMemObject(buf[i]);
    return ok;
}

/* Stub coefficient selector isolates the GPU restart/update mechanics.
 * The bounded LIS harmonic selector is independently tested in the
 * linked native executable; this test deliberately chooses a fixed
 * coefficient column so the standalone OpenCL test needs no LIS library.
 */
static int test_recycle_choose_first(int p,int q,const double *G,const double *F,
    int wanted,double *coef)
{
    int i;
    if(q!=p+1 || wanted!=1 || !G || !F) return -1;
    for(i=0;i<p;++i) coef[i]=i==0?1.0:0.0;
    return 1;
}

static int test_recycle_dynamic(lis_opencl_state *s)
{
    enum { N=4 };
    const int ptr[]={0,1,2,3,4},idx[]={0,1,2,3};
    const double a[]={1,2,3,4},b[]={1,1,1,1},initial[]={0,0,0,0};
    double x[N],residual,true_norm=0;
    const double want[]={1,0.5,1.0/3,0.25};
    int i,it,updates,accepted;
    memcpy(x,initial,sizeof(x));it=-1;updates=-1;residual=99;
    accepted=lis_opencl_gmres_trial_recycle_impl(s,N,N,ptr,idx,a,b,b,NULL,x,0.5,1e-12,
        150,3,&it,&residual,0,NULL,1,test_recycle_choose_first,&updates);
    if(!accepted || updates<1 || it<=3 || !(residual<=1e-12)) {
        fprintf(stderr,"FAIL: dynamic recycle trial accepted=%d iterations=%d updates=%d residual=%.17g\n",
            accepted,it,updates,residual);
        return 0;
    }
    /* For this diagonal problem ||b||=2.  Relative residual 1e-12
     * guarantees |x_i-x_i*| <= 2e-12/a_i, not 1e-12 uniformly.
     * Check both the independently recomputed residual and this bound. */
    for(i=0;i<N;++i) {
        true_norm=hypot(true_norm,b[i]-a[i]*x[i]);
        if(!(fabs(x[i]-want[i])<=2e-12/a[i]+16*DBL_EPSILON*fabs(want[i]))) {
            fprintf(stderr,"FAIL: dynamic recycle component %d actual=%.17g expected=%.17g\n",
                i,x[i],want[i]);
            return 0;
        }
    }
    if(!isfinite(true_norm) || true_norm*0.5>1e-12) return 0;
    memcpy(x,initial,sizeof(x));it=-1;updates=-1;residual=99;
    if(lis_opencl_gmres_trial_recycle_impl(s,N,N,ptr,idx,a,b,b,NULL,x,0.5,1e-12,
        1,3,&it,&residual,0,NULL,1,test_recycle_choose_first,&updates) ||
        memcmp(x,initial,sizeof(x)) || it!=-1 || updates!=-1 || residual!=99) return 0;
    puts("PASS: dynamic recycle construction at restart and transactional rollback");
    return 1;
}

/* Deterministically exercise resize ownership without depending on which
 * Ritz values a particular eigensolver chooses on this small problem. */
static int resize_selection,resize_bad_first,resize_calls;
static int test_recycle_resize_select(int p,int q,const double *G,const double *F,
    int wanted,double *coef)
{
    int i,j,count=resize_selection;
    if(q!=p+1 || !G || !F || count>wanted || count>p)return -1;
    ++resize_calls;
    for(j=0;j<count;++j)for(i=0;i<p;++i)
        coef[i+j*p]=i==((resize_bad_first && resize_calls==1)?0:j)?1.:0.;
    return count;
}

static int test_recycle_resize(lis_opencl_state *s)
{
    enum { N=12,K=2 };
    int ptr[N+1],idx[N],phase,i,j,k,it,old=1;
    double a[N],b[N],x[N],z[K][N],c[K][N],first[N]={1.},resid,norm,dot;
    double *zu[]={z[0],z[1]},*images[]={c[0],c[1]};
    const double *seed[]={first,NULL};
    lis_opencl_recycle_export snap={0};
    for(i=0;i<N;++i){ptr[i]=idx[i]=i;a[i]=1.+.125*i;b[i]=1.;}
    ptr[N]=N;
    snap.capacity=K;snap.zu=zu;snap.c=images;
    for(phase=0;phase<3;++phase) {
        resize_selection=phase==1?1:2;resize_bad_first=phase==2;resize_calls=0;
        memset(x,0,sizeof(x));it=-1;resid=99.;
        if(!lis_opencl_gmres_trial_recycle_export(s,N,N,ptr,idx,a,b,b,NULL,x,
            1./sqrt((double)N),1e-12,150,4,&it,&resid,old,seed,K,
            test_recycle_resize_select,NULL,&snap) ||
            snap.count!=resize_selection || snap.updates<1 || resize_calls<1 ||
            (phase==2 && snap.rejects<1) || !isfinite(resid) || resid>1e-12)return 0;
        norm=0.;
        for(i=0;i<N;++i)norm=hypot(norm,b[i]-a[i]*x[i]);
        if(norm/sqrt((double)N)>1e-12)return 0;
        for(j=0;j<snap.count;++j) {
            for(i=0;i<N;++i)if(!isfinite(z[j][i]) || fabs(a[i]*z[j][i]-c[j][i])>1e-8)return 0;
            for(k=0;k<=j;++k) {
                dot=0.;for(i=0;i<N;++i)dot+=c[j][i]*c[k][i];
                if(!isfinite(dot) || fabs(dot-(j==k?1.:0.))>1e-8)return 0;
            }
        }
        old=snap.count;seed[0]=z[0];seed[1]=z[1];
    }
    /* A rejected seed must leave both the old basis and the output intact. */
    { double before_z[K][N],before_c[K][N],before_x[N];
      const double *bad[]={z[0],z[0]};
      memcpy(before_z,z,sizeof(z));memcpy(before_c,c,sizeof(c));
      memset(x,0,sizeof(x));memcpy(before_x,x,sizeof(x));it=-1;resid=99.;
      if(lis_opencl_gmres_trial_recycle_export(s,N,N,ptr,idx,a,b,b,NULL,x,
          1./sqrt((double)N),1e-12,150,4,&it,&resid,2,bad,K,
          test_recycle_resize_select,NULL,&snap) ||
          memcmp(before_z,z,sizeof(z)) || memcmp(before_c,c,sizeof(c)) ||
          memcmp(before_x,x,sizeof(x)) || it!=-1 || resid!=99.)return 0;
    }
    puts("PASS: recycle growth 1->2, shrink 2->1, rejected candidate and recovery");
    return 1;
}

static int test_gmres_update(lis_opencl_state *s)
{
    enum { N=513, K=128 };
    cl_mem z[K]={0},x=NULL,y=NULL,bad[K];
    double basis[N],initial[N],expected[N],got[N],ref[N],a[K];
    const int counts[]={1,2,3,4,5,7,128};
    int i,j,k,c,ok=0;
    cl_int err;
    size_t before;
    for(i=0;i<N;++i) initial[i]=(i%13-6)*0.125;
    for(j=0;j<K;++j) {
        a[j]=(j%9-4)*0.25;
        for(i=0;i<N;++i) basis[i]=((i+3*j)%17-8)*0.125;
        z[j]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,sizeof(basis),basis,&err);
        CHECK(err==CL_SUCCESS && z[j]);
    }
    x=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(initial),NULL,&err);
    CHECK(err==CL_SUCCESS && x);
    y=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(initial),NULL,&err);
    CHECK(err==CL_SUCCESS && y);
    for(c=0;c<(int)(sizeof(counts)/sizeof(counts[0]));++c) {
        k=counts[c]; memcpy(expected,initial,sizeof(initial));
        CHECK(s->cl.clEnqueueWriteBuffer(s->queue,x,CL_TRUE,0,sizeof(initial),initial,0,NULL,NULL)==CL_SUCCESS);
        CHECK(s->cl.clEnqueueWriteBuffer(s->queue,y,CL_TRUE,0,sizeof(initial),initial,0,NULL,NULL)==CL_SUCCESS);
        for(j=0;j<k;++j) {
            CHECK(lis_opencl_vec_axpy(s,N,a[j],z[j],y));
            for(i=0;i<N;++i) expected[i]+=a[j]*(((i+3*j)%17-8)*0.125);
        }
        before=s->gmres_update_launches;
        CHECK(lis_opencl_gmres_update(s,N,k,z,a,x));
        CHECK(s->gmres_update_launches-before==((size_t)k+3)/4);
        CHECK(s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)==CL_SUCCESS);
        CHECK(s->cl.clEnqueueReadBuffer(s->queue,y,CL_TRUE,0,sizeof(ref),ref,0,NULL,NULL)==CL_SUCCESS);
        CHECK(matches(got,expected,N) && matches(got,ref,N));
    }
    before=s->gmres_update_launches;
    memcpy(bad,z,sizeof(bad)); bad[K-1]=x;
    CHECK(!lis_opencl_gmres_update(s,N,K,bad,a,x));
    bad[K-1]=NULL;
    CHECK(!lis_opencl_gmres_update(s,N,K,bad,a,x));
    a[K-1]=NAN;
    CHECK(!lis_opencl_gmres_update(s,N,K,z,a,x));
    CHECK(!lis_opencl_gmres_update(s,N,0,z,a,x));
    CHECK(!lis_opencl_gmres_update(s,N,129,z,a,x));
    CHECK(!lis_opencl_gmres_update(s,0,1,z,a,x));
    CHECK(!lis_opencl_gmres_update(s,N,1,NULL,a,x));
    CHECK(!lis_opencl_gmres_update(s,N,1,z,NULL,x));
    CHECK(s->gmres_update_launches==before);
    CHECK(s->cl.clEnqueueReadBuffer(s->queue,x,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)==CL_SUCCESS);
    CHECK(matches(got,expected,N));
    puts("PASS: batched GMRES solution update, CPU and AXPY comparison, tails and invalid arguments");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    if(x) s->cl.clReleaseMemObject(x);
    if(y) s->cl.clReleaseMemObject(y);
    for(j=0;j<K;++j) if(z[j]) s->cl.clReleaseMemObject(z[j]);
    return ok;
}

/* Orthogonal disjoint two-entry basis, near-dependent input, tail,
 * multiple batches, and scaled norms. Also exercise restarted GMRES. */
static int test_cgs2(lis_opencl_state *s)
{
    enum { N=513, K=128, M=33 };
    cl_mem v[K]={0},w=NULL;
    double basis[N],input[N],got[N],h[K],norm,scale,want,orth;
    double val[3*M],rhs[M],x[M],diag[M],residual;
    int ptr[M+1],idx[3*M],nnz=0,iter;
    int counts[]={1,4,7,128}, i,j,k,c,mode,ok=0;
    cl_int err;
    size_t before=s->cgs2_reads,update_before,norm_before;
    for(k=0;k<K;++k) {
        memset(basis,0,sizeof(basis)); basis[2*k]=0.6; basis[2*k+1]=0.8;
        v[k]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,sizeof(basis),basis,&err);
        CHECK(err==CL_SUCCESS && v[k]);
    }
    w=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(input),NULL,&err);
    CHECK(err==CL_SUCCESS && w);
    for(mode=0;mode<3;++mode) {
        scale=mode==0?1.0:mode==1?1e200:1e-200;
        for(c=0;c<4;++c) {
            k=counts[c]; memset(input,0,sizeof(input));
            for(j=0;j<k;++j) {
                double a=(j%7+1)*scale;
                input[2*j]=0.6*a; input[2*j+1]=0.8*a;
            }
            input[N-1]=1e-8*scale;
            CHECK(s->cl.clEnqueueWriteBuffer(s->queue,w,CL_TRUE,0,sizeof(input),input,0,NULL,NULL)==CL_SUCCESS);
            CHECK(lis_opencl_cgs2(s,N,k,v,w,h,&norm));
            CHECK(isfinite(norm) && fabs(norm/(1e-8*scale)-1)<1e-10);
            CHECK(s->cl.clEnqueueReadBuffer(s->queue,w,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)==CL_SUCCESS);
            for(j=0;j<k;++j) {
                CHECK(fabs(h[j]/scale-(j%7+1))<1e-12);
                orth=0.6*(got[2*j]/norm)+0.8*(got[2*j+1]/norm);
                CHECK(fabs(orth)<1e-12);
            }
            for(i=0;i<N;++i) {
                double reconstructed=got[i]/scale;
                if(i<2*k) reconstructed+=(i%2?0.8:0.6)*(h[i/2]/scale);
                CHECK(fabs(reconstructed-input[i]/scale)<1e-12);
            }
        }
    }
    { const char *device=getenv("LIS_OPENCL_GMRES_DEVICE_CGS2");
      CHECK(s->cgs2_reads-before==(device && !strcmp(device,"1")?12:24)); }
    /* Both coefficient passes must reject a nonfinite projection, without publishing h. */
    memset(input,0,sizeof(input));input[0]=INFINITY;h[0]=123.0;
    CHECK(s->cl.clEnqueueWriteBuffer(s->queue,w,CL_TRUE,0,sizeof(input),input,0,NULL,NULL)==CL_SUCCESS);
    CHECK(!lis_opencl_cgs2(s,N,1,v,w,h,&norm) && h[0]==123.0);
    CHECK(!lis_opencl_cgs2(s,N,0,v,w,h,&norm));
    CHECK(!lis_opencl_cgs2(s,N,129,v,w,h,&norm));
    CHECK(!lis_opencl_cgs2(s,N,1,v,v[0],h,&norm));
    CHECK(!lis_opencl_cgs2(s,N,1,NULL,w,h,&norm));
    /* Strictly diagonally dominant nonsymmetric tridiagonal system. */
    want=0;
    for(i=0;i<M;++i) {
        ptr[i]=nnz; rhs[i]=0; x[i]=0; diag[i]=1.0/(4.0+0.01*i);
        if(i>0) { idx[nnz]=i-1; val[nnz++]=-1.5; rhs[i]-=1.5; }
        idx[nnz]=i; val[nnz++]=4.0+0.01*i; rhs[i]+=4.0+0.01*i;
        if(i+1<M) { idx[nnz]=i+1; val[nnz++]=-0.5; rhs[i]-=0.5; }
        want=hypot(want,rhs[i]);
    }
    ptr[M]=nnz;
    before=s->cgs2_reads;
    update_before=s->gmres_update_launches;norm_before=s->gmres_reused_norm_reads;
    CHECK(lis_opencl_gmres_trial(s,M,nnz,ptr,idx,val,rhs,rhs,diag,x,1/want,1e-10,200,8,&iter,&residual));
    CHECK(iter>8 && residual<=1e-10);
    for(i=0;i<M;++i) CHECK(fabs(x[i]-1.0)<1e-8);
    { const char *opt=getenv("LIS_OPENCL_GMRES_CGS2");
      CHECK((s->cgs2_reads>before)==(opt && !strcmp(opt,"1"))); }
    { const char *opt=getenv("LIS_OPENCL_GMRES_BATCH_UPDATE");
      size_t expected=(size_t)(iter/8)*2+((size_t)(iter%8)+3)/4;
      CHECK(s->gmres_update_launches-update_before==(opt && !strcmp(opt,"1")?expected:0)); }
    { const char *opt=getenv("LIS_OPENCL_GMRES_REUSE_NORM");
      CHECK((s->gmres_reused_norm_reads>norm_before)==(opt && !strcmp(opt,"1")));
      CHECK(s->gmres_reused_norm_reads-norm_before<(size_t)iter); }
    puts("PASS: GMRES batched solution update solver path and restart counter");
    /* Six decades in the diagonal; nonsymmetric upper bidiagonal,
     * without preconditioning, so the scale separation is retained. */
    nnz=0; want=0;
    for(i=0;i<M;++i) {
        double d=pow(10.0,-6.0*i/(M-1));
        ptr[i]=nnz; rhs[i]=d; x[i]=0;
        idx[nnz]=i; val[nnz++]=d;
        if(i+1<M) { idx[nnz]=i+1; val[nnz++]=-0.01*d; rhs[i]-=0.01*d; }
        want=hypot(want,rhs[i]);
    }
    ptr[M]=nnz;
    CHECK(lis_opencl_gmres_trial(s,M,nnz,ptr,idx,val,rhs,rhs,NULL,x,1/want,1e-10,100,M,&iter,&residual));
    CHECK(iter>3 && residual<=1e-10);
    for(i=0;i<M;++i) CHECK(fabs(x[i]-1.0)<1e-3);
    puts("PASS: CGS2 batched projections, orthogonality, reconstruction, scaled near-dependence and nonsymmetric restart");
    puts("PASS: CGS2 six-decade nonsymmetric system (independent CPU certification)");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    if(w) s->cl.clReleaseMemObject(w);
    for(k=0;k<K;++k) if(v[k]) s->cl.clReleaseMemObject(v[k]);
    return ok;
}

static int test_resident_krylov(lis_opencl_state *s)
{
    const int ptr[] = {0, 2, 5, 7};
    const int idx[] = {0, 1, 0, 1, 2, 1, 2};
    const double spd[] = {4, -1, -1, 4, -1, -1, 3};
    const double nonsym[] = {4, -2, 1, 4, -1, -1, 3};
    const double b[] = {2, 4, 7}, b2[] = {0, 6, 7}, exact[] = {1, 2, 3};
    const double initial[] = {0.5, 0.5, 0.5};
    const double r0[] = {0.5, 3, 6}, r2[] = {-1, 4, 6};
    const double diag[] = {0.25, 0.25, 1.0/3.0};
    const double bad_diag[] = {0.25, -0.25, 1.0/3.0};
    double x[3], residual, bnrm;
    int iter, method, pc;
    const char *fusion=getenv("LIS_OPENCL_BICGSTAB_FUSED_RHO");
    const int fused=fusion && !strcmp(fusion,"1");
    const char *spmv=getenv("LIS_OPENCL_BICGSTAB_FUSED_SPMV");
    const int spmv_fused=spmv && !strcmp(spmv,"1") && s->spmv_policy!=1 && s->spmv_policy!=3;
    const char *jacobi=getenv("LIS_OPENCL_BICGSTAB_FUSED_JACOBI");
    const int jacobi_fused=jacobi && !strcmp(jacobi,"1");
    for (method=0;method<2;++method) {
        const double *a=method?nonsym:spd, *rhs=method?b2:b;
        const double *r=method?r2:r0;
        bnrm=1.0/hypot(hypot(rhs[0],rhs[1]),rhs[2]);
        for (pc=0;pc<2;++pc) {
            const double *d=pc?diag:NULL;
            size_t before=s->dot_norm_scaled_calls;
            memcpy(x,initial,sizeof(x));
            iter=-1; residual=99;
            if (lis_opencl_krylov_trial(s,method,3,7,ptr,idx,a,rhs,r,d,
                   x,bnrm,1e-12,1,&iter,&residual) ||
                memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99)
                return 0;
            if(method && s->dot_norm_scaled_calls!=before) return 0;
            size_t spmv_before=s->bicg_spmv_dots_calls;
            size_t jacobi_before=s->bicg_jacobi_calls;
            if (!lis_opencl_krylov_trial(s,method,3,7,ptr,idx,a,rhs,r,d,
                   x,bnrm,1e-12,20,&iter,&residual) ||
                iter<1 || iter>20 || !(residual<=1e-12) ||
                !matches(x,exact,3)) return 0;
            if(s->bicg_jacobi_calls-jacobi_before!=(size_t)(method && pc && jacobi_fused?2*iter:0)) return 0;
            if(method && (spmv_fused?
                   (s->bicg_spmv_dots_calls-spmv_before!=(size_t)(2*iter-1) &&
                    s->bicg_spmv_dots_calls-spmv_before!=(size_t)(2*iter)):
                   s->bicg_spmv_dots_calls!=spmv_before)) return 0;
            if(method && (iter<2 || (fused?
                   (s->dot_norm_scaled_calls-before!=(size_t)(iter-1) &&
                    s->dot_norm_scaled_calls-before!=(size_t)iter):
                   s->dot_norm_scaled_calls!=before))) return 0;
        }
    }
    /* Early alpha-step convergence must not enter the omega step or the
     * fused reduction, even when the optional BiCGSTAB path is enabled. */
    {
        const int ip[]={0,1,2,3}, ii[]={0,1,2};
        const double ia[]={1,1,1}, ib[]={1,2,3};
        const double id[]={1,1,1};
        size_t jacobi_before=s->bicg_jacobi_calls;
        size_t before=s->dot_norm_scaled_calls, spmv_before=s->bicg_spmv_dots_calls;
        memset(x,0,sizeof(x)); iter=-1; residual=99;
        if(!lis_opencl_krylov_trial(s,1,3,3,ip,ii,ia,ib,ib,NULL,x,
                1.0/hypot(hypot(1,2),3),1e-12,20,&iter,&residual) ||
           iter!=1 || residual!=0 || !matches(x,ib,3) ||
           s->dot_norm_scaled_calls!=before ||
           s->bicg_spmv_dots_calls-spmv_before!=(size_t)spmv_fused ||
           s->bicg_jacobi_calls!=jacobi_before) return 0;
        memset(x,0,sizeof(x)); iter=-1; residual=99;
        if(!lis_opencl_krylov_trial(s,1,3,3,ip,ii,ia,ib,ib,id,x,
                1.0/hypot(hypot(1,2),3),1e-12,20,&iter,&residual) ||
           iter!=1 || residual!=0 || !matches(x,ib,3) ||
           s->bicg_jacobi_calls-jacobi_before!=(size_t)(jacobi_fused?2:0)) return 0;
    }
    printf("PASS: BiCGSTAB RHO/NRM2 fusion %s, early convergence and rollback\n",
           fused?"ON":"OFF");
    printf("PASS: BiCGSTAB fused SpMV/DOT solver path %s, early convergence\n",spmv_fused?"ON":"OFF");
    printf("PASS: BiCGSTAB fused Jacobi solver path %s, identity exclusion and early convergence\n",jacobi_fused?"ON":"OFF");
    /* Restarted GMRES: force one incomplete cycle and then converge. */
    for (pc=0;pc<2;++pc) {
        const double *d=pc?diag:NULL;
        bnrm=1.0/hypot(b2[1],b2[2]);
        memcpy(x,initial,sizeof(x)); iter=-1; residual=99;
        if (lis_opencl_gmres_trial(s,3,7,ptr,idx,nonsym,b2,r2,d,x,
                bnrm,1e-12,1,2,&iter,&residual) ||
            memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99) return 0;
        {
            const char *opt=getenv("LIS_OPENCL_GMRES_FUSED_NORM");
            size_t before=s->axpy_norm_calls;
            if (!lis_opencl_gmres_trial(s,3,7,ptr,idx,nonsym,b2,r2,d,x,
                    bnrm,1e-12,100,2,&iter,&residual) ||
                iter<=2 || !(residual<=1e-12) || !matches(x,exact,3) ||
                s->axpy_norm_calls-before!=(size_t)(opt && !strcmp(opt,"1")?iter:0)) return 0;
        }
    }
    memcpy(x,initial,sizeof(x));
    iter=-1; residual=99;
    if (lis_opencl_krylov_trial(s,0,3,7,ptr,idx,spd,b,r0,bad_diag,
            x,1,1e-12,20,&iter,&residual) ||
        memcmp(x,initial,sizeof(x)) || iter!=-1 || residual!=99)
        return 0;
    return 1;
}

/* A level-scheduled LU solve, with and without row/column permutations
 * and equilibration. Compare against an independent serial reference. */
static cl_int CL_API_CALL test_reject_command(cl_uint,cl_command_queue *,
    lis_cl_command_buffer,cl_uint,const cl_event *,cl_event *);

static int test_ilu_levels(lis_opencl_state *s)
{
    int lc[]={0,1,2}, uc[]={2,1,0};
    int l1[]={0},l2[]={0,1},u0[]={1,2},u1[]={2};
    int *li[]={NULL,l1,l2},*ui[]={u0,u1,NULL};
    double l1v[]={0.5},l2v[]={-0.125,0.25},u0v[]={1,-2},u1v[]={0.5};
    const float fl[]={0.5f,-0.125f,0.25f},fu[]={1,-2,0.5f};
    uint16_t h1[]={0x4000},h2[]={0xa400,0x2800},h3[]={0x3800,0xbc00},h4[]={0x4400};
    uint16_t *hl[]={NULL,h1,h2},*hu[]={h3,h4,NULL};
    const int16_t sl[]={0,-2,3},su[]={1,-3,0};
    double *lv[]={NULL,l1v,l2v},*uv[]={u0v,u1v,NULL};
    double d[]={0.25,0.5,1.0/3.0};
    int perm[]={2,0,1}, colperm[]={1,2,0};
    double rs[]={2,3,4}, cs[]={0.5,2,1.5};
    double b[]={3,-1,2}, b2[]={6,-2,4},ref[3],ref2[3],tmp[3],got[3];
    cl_mem db=NULL,dx=NULL,db2=NULL,dx2=NULL;
    cl_int err;
    int mode,packed,cmdmode,batchmode,i,j,k,ok=0,recorded=0;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                            sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    db2=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b2),b2,&err);
    if(err!=CL_SUCCESS || !db2) goto done;
    dx2=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b2),NULL,&err);
    if(err!=CL_SUCCESS || !dx2) goto done;
    for(batchmode=0;batchmode<2;++batchmode) for(cmdmode=0;cmdmode<2-batchmode;++cmdmode)
    for(mode=0;mode<2;++mode) for(packed=0;packed<3;++packed) {
        for(i=0;i<3;++i) tmp[i]=mode?rs[i]*b[perm[i]]:b[i];
        for(i=0;i<3;++i)
            for(j=0;j<lc[i];++j) tmp[i]-=lv[i][j]*tmp[li[i][j]];
        for(i=2;i>=0;--i) {
            for(j=0;j<uc[i];++j) tmp[i]-=uv[i][j]*tmp[ui[i][j]];
            tmp[i]*=d[i];
        }
        for(i=0;i<3;++i) {
            k=mode?colperm[i]:i;
            ref[mode?perm[k]:i]=tmp[i]*(mode?cs[k]:1);
        }
        for(i=0;i<3;++i) ref2[i]=2*ref[i];
        if(!lis_opencl_ilu_setup_packed(s,3,lc,li,packed?NULL:lv,uc,ui,packed?NULL:uv,d,
                 mode?perm:NULL,mode?colperm:NULL,mode?rs:NULL,mode?cs:NULL,
                 packed==1?fl:NULL,packed==1?fu:NULL,packed==2?hl:NULL,packed==2?hu:NULL,
                 packed==2?sl:NULL,packed==2?su:NULL) ||
           s->ilu.tri[0].mode!=packed || s->ilu.tri[1].mode!=packed ||
           s->ilu.tri[0].coeff_bytes!=(size_t)3*(packed==2?2:packed==1?4:8) ||
           s->ilu.tri[1].coeff_bytes!=(size_t)3*(packed==2?2:packed==1?4:8)) goto done;
        s->ilu.cmd_policy=cmdmode;
        if(batchmode) {
            lis_opencl_ilu_batch_prepare(s);
            if(!s->ilu.tri[0].batch_local || !s->ilu.tri[1].batch_local) goto done;
        } else {
            /* Environment must not alter this direct/command test. */
            s->ilu.tri[0].batch_local=s->ilu.tri[1].batch_local=0;
        }
        if(!lis_opencl_ilu_apply(s,3,db,dx) ||
           lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1 ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),
                                       got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,3)) goto done;
        if(s->ilu.cmd_replays ? (s->ilu.direct_applies || s->ilu.direct_level_launches) :
           (s->ilu.direct_applies!=1 || s->ilu.direct_level_launches!=(batchmode?0u:6u))) goto done;
        if(s->ilu.direct_batch_launches!=(batchmode?2u:0u) ||
           s->ilu.direct_batched_levels!=(batchmode?6u:0u)) goto done;
        if(cmdmode) {
            if(!lis_opencl_ilu_apply(s,3,db2,dx2) ||
               lis_cl_command_event(&s->cl,&s->ilu.cmd_event,1)!=1 ||
               s->cl.clEnqueueReadBuffer(s->queue,dx2,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
               !matches(got,ref2,3)) goto done;
            if(s->ilu.cmd_records) {
                ++recorded;
                if(s->ilu.cmd_records!=1 || s->ilu.cmd_replays!=2 ||
                   s->ilu.cmd_kernels!=(size_t)(6+2*mode) || s->ilu.cmd_fallbacks ||
                   !!s->ilu.cmd_in!=!!mode) goto done;
                s->ilu.cmd_api.enqueue=test_reject_command;
                if(!lis_opencl_ilu_apply(s,3,db,dx) || s->ilu.cmd ||
                   s->ilu.cmd_fallbacks!=1 || s->ilu.cmd_replays!=2 ||
                   s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
                   !matches(got,ref,3)) goto done;
            } else if(s->ilu.cmd_fallbacks!=1 || s->ilu.cmd_replays) goto done;
        } else if(s->ilu.cmd_records || s->ilu.cmd_replays || s->ilu.cmd_fallbacks) goto done;
        lis_opencl_ilu_destroy(s);
    }
    puts("PASS: ILU batched triangular levels, FP64/packed factors and permutation");
    if(recorded) printf("PASS: actual ILU command-buffer replay in %d/6 factor configurations\\n",recorded);
    else puts("SKIP: ILU command-buffer 1.0 unavailable; direct fallback verified");
    /* Nonfinite packed values, missing paired factor and invalid row scaling. */
    h1[0]=0x7c00;
    if(lis_opencl_ilu_setup_packed(s,3,lc,li,NULL,uc,ui,NULL,d,NULL,NULL,NULL,NULL,
         NULL,NULL,hl,hu,sl,su)) goto done;
    if(lis_opencl_ilu_setup_packed(s,3,lc,li,NULL,uc,ui,NULL,d,NULL,NULL,NULL,NULL,
         fl,NULL,NULL,NULL,NULL,NULL)) goto done;
    /* Reject an invalid lower dependency before any launch. */
    l1[0]=1;
    if(lis_opencl_ilu_setup(s,3,lc,li,lv,uc,ui,uv,d,NULL,NULL,NULL,NULL))
        goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_ilu_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    if(db2) s->cl.clReleaseMemObject(db2);
    if(dx2) s->cl.clReleaseMemObject(dx2);
    return ok;
}

/* Two interleaved chains with a nontrivial level width and a batch tail.
 * Exactly 65 levels per factor: four launches rather than 130. */
static int test_ilu_batch_tail(lis_opencl_state *s)
{
    enum { N=130 };
    int lc[N],uc[N],li0[N],ui0[N],*li[N],*ui[N],i,ok=0;
    double lv0[N],uv0[N],*lv[N],*uv[N],d[N],b[N],ref[N],got[N];
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    for(i=0;i<N;++i) {
        lc[i]=i>=2; uc[i]=i<N-2; li0[i]=i-2; ui0[i]=i+2;
        li[i]=&li0[i];ui[i]=&ui0[i];lv[i]=&lv0[i];uv[i]=&uv0[i];
        lv0[i]=0.125;uv0[i]=-0.25;d[i]=0.5;b[i]=1+(i%7);ref[i]=b[i];
    }
    for(i=2;i<N;++i) ref[i]-=lv0[i]*ref[i-2];
    for(i=N-1;i>=0;--i) { if(uc[i]) ref[i]-=uv0[i]*ref[i+2];ref[i]*=d[i]; }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    if(!lis_opencl_ilu_setup(s,N,lc,li,lv,uc,ui,uv,d,NULL,NULL,NULL,NULL)) goto done;
    s->ilu.cmd_policy=0;s->ilu.batch_hybrid=0;
    lis_opencl_ilu_batch_prepare(s);
    s->ilu.tri[0].batch_hybrid=s->ilu.tri[1].batch_hybrid=0;
    if(s->ilu.tri[0].levels!=65 || s->ilu.tri[1].levels!=65 ||
       s->ilu.tri[0].batch_local<2 || s->ilu.tri[1].batch_local<2 ||
       !lis_opencl_ilu_apply(s,N,db,dx) ||
       s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,ref,N) || s->ilu.direct_batch_launches!=4 ||
       s->ilu.direct_batched_levels!=130 || s->ilu.direct_level_launches) goto done;
    /* Hybrid mode keeps the single tail level on the ordinary path. */
    s->ilu.tri[0].batch_hybrid=s->ilu.tri[1].batch_hybrid=1;
    if(!lis_opencl_ilu_apply(s,N,db,dx) ||
       s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,ref,N) || s->ilu.direct_batch_launches!=6 ||
       s->ilu.direct_batched_levels!=258 || s->ilu.direct_level_launches!=2) goto done;
    s->ilu.tri[0].batch_hybrid=s->ilu.tri[1].batch_hybrid=0;
    /* Force only the upper factor onto the portable direct path. */
    s->ilu.tri[1].batch_local=0;
    if(!lis_opencl_ilu_apply(s,N,db,dx) ||
       s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,ref,N) || s->ilu.direct_batch_launches!=8 ||
       s->ilu.direct_batched_levels!=323 || s->ilu.direct_level_launches!=67) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_ilu_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    if(ok) puts("PASS: ILU batched level chunk boundary and mixed direct fallback");
    return ok;
}

/* Dense triangular chains exercise multi-lane dot products, packed
 * storage and the last batch. Also verify measured selection preserves
 * the original RHS and excludes probes from the production counters. */
static int test_ilu_cooperative(lis_opencl_state *s)
{
    enum { N=12, NZ=N*(N-1)/2 };
    int lc[N],uc[N],li0[N][N],ui0[N][N],*li[N],*ui[N],i,j,mode,k,ok=0;
    double lv0[N][N],uv0[N][N],*lv[N],*uv[N],d[N],b[N],ref[N],got[N];
    uint16_t hl0[N][N],hu0[N][N],*hl[N],*hu[N];
    float fl[NZ],fu[NZ];
    int16_t scale[N]={0};
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    for(i=0,k=0;i<N;++i) {
        lc[i]=i;uc[i]=N-i-1;li[i]=li0[i];ui[i]=ui0[i];lv[i]=lv0[i];uv[i]=uv0[i];
        hl[i]=hl0[i];hu[i]=hu0[i];d[i]=0.5;b[i]=1+i%5;ref[i]=b[i];
        for(j=0;j<lc[i];++j) { li[i][j]=j;lv[i][j]=0.125;hl[i][j]=0x3000;fl[k++]=0.125f; }
    }
    for(i=0,k=0;i<N;++i)
        for(j=0;j<uc[i];++j) { ui[i][j]=i+j+1;uv[i][j]=-0.125;hu[i][j]=0xb000;fu[k++]=-0.125f; }
    for(i=0;i<N;++i) for(j=0;j<lc[i];++j) ref[i]-=lv[i][j]*ref[li[i][j]];
    for(i=N-1;i>=0;--i) { for(j=0;j<uc[i];++j) ref[i]-=uv[i][j]*ref[ui[i][j]];ref[i]*=d[i]; }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(mode=0;mode<3;++mode) {
        if(!lis_opencl_ilu_setup_packed(s,N,lc,li,mode?NULL:lv,uc,ui,mode?NULL:uv,d,
           NULL,NULL,NULL,NULL,mode==1?fl:NULL,mode==1?fu:NULL,
           mode==2?hl:NULL,mode==2?hu:NULL,mode==2?scale:NULL,mode==2?scale:NULL)) goto done;
        s->ilu.cmd_policy=0;s->ilu.batch_auto=0;s->ilu.batch_hybrid=0;
        lis_opencl_ilu_batch_prepare(s);
        if(!s->ilu.tri[0].batch_local || !s->ilu.tri[1].batch_local ||
           !lis_opencl_ilu_cooperative_prepare(s) ||
           !lis_opencl_ilu_apply(s,N,db,dx) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,N) || s->ilu.cooperative_launches!=2) goto done;
        for(i=0;i<2;++i) {
            s->ilu.full_local[i]=s->ilu.tri[i].batch_local;
            s->ilu.hybrid_local[i]=s->ilu.tri[i].batch_local;
        }
        if(!lis_opencl_ilu_has_cooperative(&s->ilu,N)) goto done;
        lis_opencl_ilu_select_mode(&s->ilu,2);
        if(s->ilu.cooperative_enabled) goto done;
        lis_opencl_ilu_select_mode(&s->ilu,3);
        if(!s->ilu.cooperative_enabled) goto done;
        s->ilu.batch_auto=1;s->ilu.batch_decided=0;
        if(!lis_opencl_ilu_apply(s,N,db,dx) || !s->ilu.batch_decided || s->ilu.direct_applies!=2 ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,N) ||
           s->cl.clEnqueueReadBuffer(s->queue,db,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,b,N)) goto done;
        lis_opencl_ilu_destroy(s);
    }
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_ilu_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    if(ok) puts("PASS: cooperative ILU FP64/FP32/FP16 and measured dispatch counter isolation");
    return ok;
}

/* A scalar two-level V-cycle with an independently computed reference.
 * The terminal solve intentionally uses the host callback. */
static int test_amg_coarse(void *ctx,const double *b,double *x)
{
    x[0]=b[0] / *(const double *)ctx;
    return 1;
}

static int test_amg_cycle(lis_opencl_state *s)
{
    const int ptr[]={0,1,2},idx[]={0,1},aggregate[]={0,0};
    const double val[]={2,3},diag[]={2,3},prolong[]={1,1};
    double b[]={2,6},coarse=5,ref[2],got[2],correction;
    int pivot=0;
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    int i,mode,ok=0;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    v.nlevels=2;v.smooth_steps=1;v.context=&coarse;v.coarse=test_amg_coarse;
    v.level[0].n=2;v.level[0].nc=1;v.level[0].nnz=2;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].diagonal=diag;v.level[0].aggregate=aggregate;
    v.level[0].prolong=prolong;v.level[0].omega=0.6;
    v.level[1].n=1;
    for(i=0;i<2;++i) ref[i]=0.6*b[i]/diag[i];
    correction=(b[0]-val[0]*ref[0]+b[1]-val[1]*ref[1])/coarse;
    for(i=0;i<2;++i) {
        ref[i]+=correction;
        ref[i]+=0.6*(b[i]-val[i]*ref[i])/diag[i];
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                            sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(mode=0;mode<2;++mode) {
        if(mode==0 && policy && !strcmp(policy,"gpu")) continue;
        v.coarse_lu=mode?&coarse:NULL;v.coarse_pivots=mode?&pivot:NULL;
        if(!lis_opencl_amg_setup(s,&v) || !lis_opencl_amg_apply(s,2,db,dx) ||
           !lis_opencl_amg_coarse_ok(s) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,2)) goto done;
        if(!s->amg.cmd_replays &&
           (s->amg.restrict_fused_calls!=(size_t)!!s->amg.restrict_fused ||
            s->amg.restrict_direct_calls!=(size_t)!s->amg.restrict_fused)) goto done;
        if(mode && (!policy || strcmp(policy,"cpu"))) {
            if(s->amg.coarse_gpu_calls!=1 || s->amg.coarse_cpu_calls ||
               s->amg.coarse_rhs || s->amg.coarse_x) goto done;
        } else if(s->amg.coarse_cpu_calls!=1 || s->amg.coarse_gpu_calls) goto done;
        lis_opencl_amg_destroy(s);
    }
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Smoothed aggregation: one device cycle against the native one, for scalar
 * and 3x3 node blocks, every smoother degree and both storage forms. */
static int test_amg_smoothed(lis_opencl_state *s)
{
    enum { M=13 };
    const int nodes=M*M*M;
    const double *basis[3];
    char *old=getenv("LIS_OPENCL_MFAMG_STORAGE");
    lis_mfamg_sa *h=NULL;
    double *data=NULL,*b,*ref,*got,*val;
    int *ints=NULL,*ptr,*idx,*node,bs,degree,fp32,mapped,i,j,k,c,d,ok=0;
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    if(old) old=strdup(old);
    data=malloc((size_t)nodes*3*(6+9)*sizeof(double));ints=malloc(((size_t)nodes*3*11+1)*sizeof(int));
    if(!data || !ints) goto done;
    b=data;ref=b+3*nodes;got=ref+3*nodes;val=got+4*3*nodes;ptr=ints;idx=ptr+3*nodes+1;node=idx+27*nodes;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)nodes*3*sizeof(double),NULL,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)nodes*3*sizeof(double),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(bs=1;bs<=3;bs+=2) {
        int n=nodes*bs,nnz=0;
        for(k=0;k<M;++k) for(j=0;j<M;++j) for(i=0;i<M;++i) for(c=0;c<bs;++c) {
            int node=(k*M+j)*M+i,at[7]={k?node-M*M:-1,j?node-M:-1,i?node-1:-1,node,
                i<M-1?node+1:-1,j<M-1?node+M:-1,k<M-1?node+M*M:-1};
            ptr[node*bs+c]=nnz;
            for(d=0;d<7;++d) if(at[d]>=0) {
                if(d!=3) { idx[nnz]=at[d]*bs+c;val[nnz++]=-1.-(node%3==at[d]%3)*.5; }
                else { int q;for(q=0;q<bs;++q) { idx[nnz]=node*bs+q;val[nnz++]=q==c?9.1:.05; } }
            }
        }
        ptr[n]=nnz;
        for(c=0;c<bs;++c) {
            double *mode=got+(size_t)(1+c)*3*nodes;
            for(i=0;i<n;++i) mode[i]=i%bs==c;
            basis[c]=mode;
        }
        for(i=0;i<n;++i) b[i]=(double)((i*29)%23-11)/7.;
        /* mapped: some unknowns form nodes of their own, so slots stay empty */
        for(i=0;i<n;++i) node[i]=i%7==0?-1:i/bs;
        for(mapped=0;mapped<(bs>1?2:1);++mapped)
        for(degree=1;degree<=LIS_MFAMG_SA_MAX_DEGREE;++degree) {
            const char *why=NULL;
            lis_opencl_mfamg_view v={0};
            h=lis_mfamg_sa_create(n,ptr,idx,val,bs,mapped?node:NULL,bs,basis,degree,&why);
            CHECK(h && h->nlevels>1 && !h->pos==!mapped);
            lis_mfamg_sa_apply(h,b,ref);
            v.sa=h;
            if(!mapped) {
            CHECK(lis_sa_matches_csr(&h->level[0].A,n,ptr,idx,val));
            val[nnz/2]+=1;CHECK(!lis_sa_matches_csr(&h->level[0].A,n,ptr,idx,val));val[nnz/2]-=1;
            CHECK(!lis_sa_matches_csr(&h->level[0].A,n-1,ptr,idx,val));
            { /* a dropped entry must be noticed too */
                int extra=0;
                while(extra<n && h->level[0].A.val[extra]!=0) ++extra;
                if(bs>1 && extra<n) {
                    h->level[0].A.val[extra]=1;
                    CHECK(!lis_sa_matches_csr(&h->level[0].A,n,ptr,idx,val));
                    h->level[0].A.val[extra]=0;
                }
            }
            }
            for(fp32=0;fp32<2;++fp32) {
                double worst=0,top=0;
                CHECK(!setenv("LIS_OPENCL_MFAMG_STORAGE",fp32?"fp32":"fp64",1));
                CHECK(lis_opencl_amg_setup(s,&v));
                CHECK(s->amg.sa_level[0].A.fp32==fp32);
                CHECK(s->cl.clEnqueueWriteBuffer(s->queue,db,CL_TRUE,0,(size_t)n*sizeof(double),b,0,NULL,NULL)==CL_SUCCESS);
                CHECK(lis_opencl_amg_apply(s,n,db,dx) && lis_opencl_amg_coarse_ok(s));
                CHECK(!lis_opencl_amg_apply(s,n-1,db,dx) && !lis_opencl_amg_apply(s,n,db,db));
                CHECK(s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,(size_t)n*sizeof(double),got,0,NULL,NULL)==CL_SUCCESS);
                for(i=0;i<n;++i) {
                    if(fabs(ref[i])>top) top=fabs(ref[i]);
                    if(!(fabs(got[i]-ref[i])<=worst)) worst=fabs(got[i]-ref[i]);
                }
                CHECK(top>0 && worst<=(fp32?1e-5:1e-11)*top);
                lis_opencl_amg_destroy(s);
            }
            lis_mfamg_sa_free(h);h=NULL;
        }
    }
    puts("PASS: MFAMG smoothed aggregation on the device against the native cycle");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    lis_mfamg_sa_free(h);
    if(old) setenv("LIS_OPENCL_MFAMG_STORAGE",old,1); else unsetenv("LIS_OPENCL_MFAMG_STORAGE");
    free(old);free(data);free(ints);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* One V-cycle with SELL levels against the scalar CSR levels. Rows have
 * different lengths; padding is present and one matrix is out of binary32. */
static int test_amg_sell_levels(lis_opencl_state *s)
{
    enum { N=1500, NC=60 };
    static int ptr[N+1],idx[N*9],agg[N];
    static double val[N*9],d[N],p[N],b[N],ref[N],got[N],lu[NC*NC];
    static int pivots[NC];
    static const char *const spmv[]={"scalar","sell","sell","sell"};
    static const char *const storage[]={"fp64","fp64","fp32","fp32"};
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    char *old_spmv=getenv("LIS_OPENCL_MFAMG_SPMV"),*old_storage=getenv("LIS_OPENCL_MFAMG_STORAGE");
    const char *fr=getenv("LIS_OPENCL_MFAMG_FUSED_RESTRICT"),*fs=getenv("LIS_OPENCL_MFAMG_FUSED_SMOOTH");
    int i,e,mode,nnz=0,ok=0,fused=(fr && !strcmp(fr,"1")) || (fs && !strcmp(fs,"1"));
    if(old_spmv) old_spmv=strdup(old_spmv);
    if(old_storage) old_storage=strdup(old_storage);
    for(i=0;i<N;++i) {
        int len=6+(i*7)%4;
        ptr[i]=nnz;
        for(e=0;e<len;++e,++nnz) {
            idx[nnz]=e?(i+e*e*13)%N:i;
            val[nnz]=e?-(1.0+(double)((i+e)%5))/3.0:20.0+i%3;
        }
        d[i]=20.0+i%3;agg[i]=i*NC/N;p[i]=0.2;b[i]=(double)(i%19-9)/7.0;
    }
    ptr[N]=nnz;
    for(i=0;i<NC;++i) { lu[i*NC+i]=3.0+i%2;pivots[i]=i; }
    v.nlevels=2;v.smooth_steps=2;v.coarse_lu=lu;v.coarse_pivots=pivots;v.context=lu;v.coarse=test_amg_coarse;
    v.level[0].n=N;v.level[0].nc=NC;v.level[0].nnz=nnz;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].diagonal=d;v.level[0].aggregate=agg;v.level[0].prolong=p;v.level[0].omega=0.6;
    v.level[1].n=NC;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(mode=0;mode<4;++mode) {
        double worst=0.,top=0.;
        CHECK(!setenv("LIS_OPENCL_MFAMG_SPMV",spmv[mode],1));
        CHECK(!setenv("LIS_OPENCL_MFAMG_STORAGE",storage[mode],1));
        if(mode==3) { /* exceeds binary32: FP64 values must be kept */
            for(i=0;i<nnz;++i) val[i]*=1e200;
            for(i=0;i<N;++i) { d[i]*=1e200;p[i]*=1e-100; }
        }
        CHECK(lis_opencl_amg_setup(s,&v));
        CHECK(!s->amg.level[0].sell_c==!mode);
        CHECK(s->amg.level[0].sell_fp32==(mode==2));
        CHECK(!mode || fused || !s->amg.level[0].ptr);
        CHECK(lis_opencl_amg_apply(s,N,db,dx) && lis_opencl_amg_coarse_ok(s));
        CHECK(fused || !mode || s->amg.sell_calls>0);
        CHECK(s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)==CL_SUCCESS);
        lis_opencl_amg_destroy(s);
        if(!mode) { memcpy(ref,got,sizeof(ref));continue; }
        for(i=0;i<N;++i) {
            CHECK(isfinite(got[i]));
            if(fabs(ref[i])>top) top=fabs(ref[i]);
            if(fabs(got[i]-ref[i])>worst) worst=fabs(got[i]-ref[i]);
        }
        if(mode<3) CHECK(worst<=(mode==2?1e-6:1e-13)*top);
    }
    puts("PASS: MFAMG SELL levels, binary32 coefficients and range fallback");
    ok=1;
done:
    lis_opencl_amg_destroy(s);
    if(old_spmv) setenv("LIS_OPENCL_MFAMG_SPMV",old_spmv,1); else unsetenv("LIS_OPENCL_MFAMG_SPMV");
    if(old_storage) setenv("LIS_OPENCL_MFAMG_STORAGE",old_storage,1); else unsetenv("LIS_OPENCL_MFAMG_STORAGE");
    free(old_spmv);free(old_storage);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* CPU reference for a deliberately nonsymmetric three-level cycle. */
static void test_smooth_cpu(const lis_opencl_mfamg_level_view *l,
                            const double *b,double *x,int steps,int initial)
{
    double next[5],sum;
    int i,j,k;
    for(k=0;k<steps;++k) {
        for(i=0;i<l->n;++i) {
            double d=l->diagonal_half?lis_opencl_half_value(l->diagonal_half[i]):l->diagonal[i];
            if(initial && !k) next[i]=l->omega*b[i]/d;
            else {
                sum=0;
                for(j=l->ptr[i];j<l->ptr[i+1];++j) sum+=l->val[j]*x[l->idx[j]];
                next[i]=x[i]+l->omega*(b[i]-sum)/d;
            }
        }
        memcpy(x,next,(size_t)l->n*sizeof(double));
    }
}
static void test_smooth_cycle_cpu(const lis_opencl_mfamg_view *v,int level,
                                 const double *b,double *x)
{
    const lis_opencl_mfamg_level_view *l=&v->level[level];
    double bc[5]={0},xc[5]={0},sum;
    int i,j;
    if(level==v->nlevels-1) { x[0]=b[0]/v->coarse_lu[0];return; }
    test_smooth_cpu(l,b,x,v->smooth_steps,1);
    for(i=0;i<l->n;++i) {
        sum=0;
        for(j=l->ptr[i];j<l->ptr[i+1];++j) sum+=l->val[j]*x[l->idx[j]];
        bc[l->aggregate[i]]+=l->prolong[i]*(b[i]-sum);
    }
    test_smooth_cycle_cpu(v,level+1,bc,xc);
    for(i=0;i<l->n;++i) x[i]+=l->prolong[i]*xc[l->aggregate[i]];
    test_smooth_cpu(l,b,x,v->smooth_steps,0);
}
static int test_amg_fused_smooth(lis_opencl_state *s)
{
    const int ptr[]={0,2,4,7,9,11},idx[]={0,2,1,4,0,2,3,1,3,2,4};
    const int agg[]={2,0,2,0,2},ptr1[]={0,2,4,6},idx1[]={0,1,1,2,0,2},agg1[]={0,0,0};
    const double val[]={4,-1,3,2,-2,5,1,-1,4,2,3},d[]={4,3,5,4,3},p[]={1,-0.5,2,0.5,-1};
    const double val1[]={3,-1,4,1,-2,5},d1[]={3,4,5},p1[]={1,0.5,1};
    const uint16_t dh[]={0x4400,0x4200,0x4500,0x4400,0x4200},dh1[]={0x4200,0x4400,0x4500};
    double b[]={2,6,-3,1,7},lu=5,ref[5],got[5],direct[5];
    int pivot=0,steps,packed,mode,rep,ok=0;
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL,root_ax,mid_x,mid_ax;
    cl_int err;
    v.nlevels=3;v.coarse_lu=&lu;v.coarse_pivots=&pivot;v.context=&lu;v.coarse=test_amg_coarse;
    v.level[0].n=5;v.level[0].nc=3;v.level[0].nnz=11;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].aggregate=agg;v.level[0].prolong=p;v.level[0].omega=0.6;
    v.level[1].n=3;v.level[1].nc=1;v.level[1].nnz=6;
    v.level[1].ptr=ptr1;v.level[1].idx=idx1;v.level[1].val=val1;
    v.level[1].aggregate=agg1;v.level[1].prolong=p1;v.level[1].omega=0.7;
    v.level[2].n=1;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(packed=0;packed<2;++packed) for(steps=1;steps<=3;++steps) {
        v.smooth_steps=steps;
        v.level[0].diagonal=packed?NULL:d;v.level[0].diagonal_half=packed?dh:NULL;
        v.level[1].diagonal=packed?NULL:d1;v.level[1].diagonal_half=packed?dh1:NULL;
        test_smooth_cycle_cpu(&v,0,b,ref);
        /* mode 0: baseline; 1: fused; 2: command policy excludes fusion. */
        for(mode=0;mode<3;++mode) {
            size_t per=(size_t)(2*steps-1+2*((steps-1)/2+steps/2));
            if(!lis_opencl_amg_setup(s,&v)) goto done;
            if(mode && !s->amg.smooth_fused) {
                s->amg.smooth_fused=lis_opencl_optional_kernel(s,"lis_amg_smooth_spmv",&err);
                if(err!=CL_SUCCESS || !s->amg.smooth_fused) goto done;
            }
            s->amg.cmd_policy=mode!=1;
            root_ax=s->amg.level[0].ax;mid_x=s->amg.level[1].x;mid_ax=s->amg.level[1].ax;
            for(rep=0;rep<2;++rep) {
                if(!lis_opencl_amg_apply_direct(s,5,db,dx) || !lis_opencl_amg_coarse_ok(s) ||
                   s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
                   !matches(got,ref,5) || s->amg.level[0].ax!=root_ax || s->amg.level[0].x ||
                   s->amg.smooth_fused_calls!=(mode==1?per*(size_t)(rep+1):0)) goto done;
                if(mode==0) memcpy(direct,got,sizeof(got));
                else if(!matches(got,direct,5)) goto done;
                if(mode==1 && rep==0) {
                    if(s->amg.level[1].x!=mid_ax || s->amg.level[1].ax!=mid_x) goto done;
                } else if(s->amg.level[1].x!=mid_x || s->amg.level[1].ax!=mid_ax) goto done;
            }
            lis_opencl_amg_destroy(s);
        }
    }
    puts("PASS: MFAMG fused Jacobi smoothing, 1-3 steps, packed diagonal, repeated cycles and stable root");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Exercise off-diagonal CSR rows, noncontiguous aggregates, an empty
 * restriction row and both coefficient formats against a CPU reference. */
static int test_amg_fused_restrict(lis_opencl_state *s)
{
    const int ptr[]={0,2,4,7,9,11},idx[]={0,2,1,4,0,2,3,1,3,2,4};
    const int agg[]={2,0,2,0,2},piv[]={0,1,2};
    const double val[]={4,-1,3,2,-2,5,1,-1,4,2,3};
    const double d[]={4,3,5,4,3},p[]={1,-0.5,2,0.5,-1};
    const uint16_t ph[]={0x3c00,0xb800,0x4000,0x3800,0xbc00};
    const double lu[]={1,0,0,0,1,0,0,0,1};
    double b[]={2,6,-3,1,7},x[]={-1,2,3,-4,0.5},ref[3]={0},got[3],ax;
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    cl_kernel saved=NULL;
    cl_int err;
    int i,j,packed,ok=0;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    /* The existing CPU-coarse integration test covers that policy. */
    if(policy && !strcmp(policy,"cpu")) return 1;
    v.nlevels=2;v.smooth_steps=1;v.coarse_lu=lu;v.coarse_pivots=piv;
    v.level[0].n=5;v.level[0].nc=3;v.level[0].nnz=11;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].aggregate=agg;v.level[0].diagonal=d;
    v.level[0].omega=0.6;v.level[1].n=3;
    for(i=0;i<5;++i) {
        ax=0;
        for(j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*x[idx[j]];
        ref[agg[i]]+=p[i]*(b[i]-ax);
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(x),x,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(packed=0;packed<2;++packed) {
        v.level[0].prolong=packed?NULL:p;v.level[0].prolong_half=packed?ph:NULL;
        if(!lis_opencl_amg_setup(s,&v) || !s->amg.level[0].restrict_rank_one) goto done;
        /* Force both implementations regardless of the user option. */
        if(!s->amg.restrict_fused) {
            s->amg.restrict_fused=lis_opencl_optional_kernel(s,"lis_amg_restrict_spmv",&err);
            if(err!=CL_SUCCESS || !s->amg.restrict_fused) goto done;
        }
        if(!lis_opencl_amg_restrict_apply(s,&s->amg.level[0],db,dx,s->amg.level[1].rhs) ||
           s->amg.restrict_fused_calls!=1 || s->amg.restrict_direct_calls ||
           s->cl.clEnqueueReadBuffer(s->queue,s->amg.level[1].rhs,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,3)) goto done;
        saved=s->amg.restrict_fused;s->amg.restrict_fused=NULL;
        i=lis_opencl_amg_restrict_apply(s,&s->amg.level[0],db,dx,s->amg.level[1].rhs);
        s->amg.restrict_fused=saved;saved=NULL;
        if(!i || s->amg.restrict_direct_calls!=1 || s->amg.restrict_fused_calls!=1 ||
           s->cl.clEnqueueReadBuffer(s->queue,s->amg.level[1].rhs,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,3)) goto done;
        lis_opencl_amg_destroy(s);
    }
    puts("PASS: MFAMG fused SpMV/restriction, FP64/packed and direct comparison");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Explicit fused-kernel checks independent of Krylov convergence. */
static int test_fused_updates(lis_opencl_state *s)
{
    double p[]={1,2,-3},q[]={4,-5,6},x[]={2,3,4},r[]={5,6,7};
    const double ex[]={4,7,-2},er[]={-3,16,-5};
    double got[3],tmp[3];
    cl_mem v[4]={0};
    double *host[]={p,q,x,r};
    cl_int err;
    int i,ok=0;
    for(i=0;i<4;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                                  sizeof(p),host[i],&err);
        if(err!=CL_SUCCESS || !v[i]) goto done;
    }
    if(!lis_opencl_vec_pair(s,3,2,v[0],v[1],v[2],v[3]) ||
       s->cl.clEnqueueReadBuffer(s->queue,v[2],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,ex,3) ||
       s->cl.clEnqueueReadBuffer(s->queue,v[3],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,er,3)) goto done;
    if(!lis_opencl_bicg_direction(s,3,2,1,v[3],v[1],v[0]) ||
       s->cl.clEnqueueReadBuffer(s->queue,v[0],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    /* p = r + 2*(p-q) */
    for(i=0;i<3;++i) tmp[i]=er[i]+2*(p[i]-q[i]);
    if(!matches(got,tmp,3) || !lis_opencl_vec_xpay(s,3,-1,v[3],v[2]) ||
       s->cl.clEnqueueReadBuffer(s->queue,v[2],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS)
        goto done;
    for(i=0;i<3;++i) tmp[i]=er[i]-ex[i];
    if(!matches(got,tmp,3) || lis_opencl_vec_pair(s,3,2,v[0],v[1],v[2],v[2]))
        goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    for(i=0;i<4;++i) if(v[i]) s->cl.clReleaseMemObject(v[i]);
    return ok;
}

/* Independent CPU reference for both direction modes, including negative
 * reciprocal diagonals and an odd vector length. */
static int test_bicg_jacobi(lis_opencl_state *s)
{
    enum { N=513 };
    double r[N],q[N],p[N],d[N],z[N],ref[N],got[N];
    double *host[]={r,q,p,d,z};
    cl_mem v[5]={0};
    cl_int err;
    int i,mode,ok=0;
    size_t before=s->bicg_jacobi_calls;
    for(i=0;i<N;++i) {
        r[i]=(i%13-6)*0.25;q[i]=(i%7-3)*0.5;
        p[i]=NAN;d[i]=(i%2?-1:1)*0.125;z[i]=NAN;
    }
    for(i=0;i<5;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                                  sizeof(r),host[i],&err);
        if(err!=CL_SUCCESS || !v[i]) goto done;
    }
    for(mode=1;mode>=0;--mode) {
        for(i=0;i<N;++i) ref[i]=mode?r[i]:r[i]+0.5*(p[i]-0.25*q[i]);
        if(!lis_opencl_bicg_direction_jacobi(s,N,mode,0.5,0.25,v[0],v[1],v[2],v[3],v[4]) ||
           s->cl.clEnqueueReadBuffer(s->queue,v[2],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,N)) goto done;
        memcpy(p,ref,sizeof(p));
        for(i=0;i<N;++i) ref[i]*=d[i];
        if(s->cl.clEnqueueReadBuffer(s->queue,v[4],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,N)) goto done;
    }
    if(lis_opencl_bicg_direction_jacobi(s,N,0,1,1,v[0],v[1],v[2],v[3],v[2]) ||
       lis_opencl_bicg_direction_jacobi(s,N,2,1,1,v[0],v[1],v[2],v[3],v[4]) ||
       lis_opencl_bicg_direction_jacobi(s,N,0,NAN,1,v[0],v[1],v[2],v[3],v[4]) ||
       !lis_opencl_bicg_direction_jacobi(s,0,1,0,1,NULL,NULL,NULL,NULL,NULL) ||
       s->bicg_jacobi_calls-before!=2) goto done;
    puts("PASS: BiCGSTAB direction/Jacobi first and recurrent updates, tail and invalid arguments");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    for(i=0;i<5;++i) if(v[i]) s->cl.clReleaseMemObject(v[i]);
    return ok;
}

/* Long, empty and short rows exercise the same work-group barriers.
 * Force scalar/group/auto without changing process environment. */
static int test_spmv_group(lis_opencl_state *s)
{
    enum { N=4, NP=513, NNZ=NP+2 };
    int ptr[]={0,NP,NP,NP+1,NNZ};
    int idx[NNZ];
    double val[NNZ],x[NP],ref[N],y[N];
    int i,j,mode,ok=0,previous=s->spmv_policy;
    size_t scalar=s->spmv_scalar_calls,group=s->spmv_group_calls;
    for(i=0;i<NP;++i) {
        idx[i]=i;val[i]=(double)(i%7-3);x[i]=(double)(i%13-6);
    }
    idx[NP]=0;val[NP]=2;
    idx[NP+1]=NP-1;val[NP+1]=-3;
    for(i=0;i<N;++i) {
        ref[i]=0;
        for(j=ptr[i];j<ptr[i+1];++j) ref[i]+=val[j]*x[idx[j]];
    }
    if(!lis_opencl_spmv_group_init(s)) {
        puts("SKIP: cooperative SpMV needs at least two work-items per group");
        return 1;
    }
    for(mode=0;mode<3;++mode) {
        s->spmv_policy=mode;
        if(!lis_opencl_csr_spmv_local(s,N,NP,NNZ,ptr,idx,val,x,y) ||
           !matches(y,ref,N)) goto done;
    }
    if(s->spmv_scalar_calls!=scalar+1 || s->spmv_group_calls!=group+2) goto done;
    ok=1;
done:
    s->spmv_policy=previous;
    return ok;
}

/* Empty and long rows, tail groups, and a matrix change of equal dimensions. */
static int test_spmv_vector(lis_opencl_state *s)
{
    enum { N=7, NP=513, NNZ=553 };
    int ptr[]={0,0,8,16,24,32,40,NNZ},idx[NNZ],i,j,previous=s->spmv_policy,ok=0;
    double val[NNZ],x[NP],ref[N],y[N];
    size_t calls=s->spmv_vector_calls;
    for(i=0;i<NP;++i) x[i]=(double)(i%13-6);
    for(i=0;i<NNZ;++i) { idx[i]=i%NP;val[i]=(double)(i%7-3); }
    for(i=0;i<N;++i) {
        ref[i]=0;for(j=ptr[i];j<ptr[i+1];++j) ref[i]+=val[j]*x[idx[j]];
    }
    s->spmv_policy=3;
    if(!lis_opencl_csr_spmv_local(s,N,NP,NNZ,ptr,idx,val,x,y) || !matches(y,ref,N)) goto done;
    if(s->spmv_vector_local>=2 && (s->spmv_vector_calls!=calls+1 || s->spmv_vector_lanes<2)) goto done;
    calls=s->spmv_vector_calls;
    for(i=1;i<N;++i) ptr[i]=i-1;
    for(i=0;i<N;++i) {
        ref[i]=0;for(j=ptr[i];j<ptr[i+1];++j) ref[i]+=val[j]*x[idx[j]];
    }
    if(!lis_opencl_csr_spmv_local(s,N,NP,NNZ,ptr,idx,val,x,y) || !matches(y,ref,N) ||
       s->spmv_vector_calls!=calls) goto done;
    ok=1;
done:
    s->spmv_policy=previous;
    if(ok) puts("PASS: CSR-vector SpMV irregular rows and tail");
    return ok;
}

static int test_paired_dot(lis_opencl_state *s)
{
    enum { N=513 };
    double x[N],y[N],z[N],a=0,b=0,got1=99,got2=99;
    cl_mem v[3]={0};
    double *host[]={x,y,z};
    cl_int err;
    int i,ok=0;
    size_t calls=s->dot_pair_calls;
    for(i=0;i<N;++i) {
        x[i]=i%13-6;y[i]=i%7-3;z[i]=i%11-5;
        a+=x[i]*y[i];b+=x[i]*z[i];
    }
    for(i=0;i<3;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                                  sizeof(x),host[i],&err);
        if(err!=CL_SUCCESS || !v[i]) goto done;
    }
    if(!lis_opencl_vec_dot_pair(s,N,v[0],v[1],v[2],&got1,&got2) ||
       got1!=a || got2!=b || s->dot_pair_calls!=calls+1) goto done;
    if(lis_opencl_vec_dot_pair(s,N,v[0],v[1],v[2],&got1,&got1) ||
       got1!=a || !lis_opencl_vec_dot_pair(s,0,NULL,NULL,NULL,&got1,&got2) ||
       got1!=0 || got2!=0) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    for(i=0;i<3;++i) if(v[i]) s->cl.clReleaseMemObject(v[i]);
    return ok;
}

/* Compare portable and optional subgroup paths on a multi-pass,
 * non-multiple-of-width input. Unsupported compiler is not a GPU error. */
static int test_subgroup_reductions(lis_opencl_state *s)
{
    enum { N=1027 };
    double x[N],y[N],z[N],a=0,b=0,c=0,d,e,f,g,h;
    cl_mem v[3]={0};
    double *host[]={x,y,z};
    cl_int err;
    int i,mode,ok=0,previous=s->subgroup_policy,available;
    size_t dots,pairs,fallbacks;
    for(i=0;i<N;++i) {
        x[i]=i%13-6;y[i]=i%7-3;z[i]=i%11-5;
        a+=x[i]*y[i];b+=x[i]*z[i];c+=x[i]*x[i];
    }
    for(i=0;i<3;++i) {
        v[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,
                                  sizeof(x),host[i],&err);
        if(err!=CL_SUCCESS || !v[i]) goto done;
    }
    for(mode=0;mode<2;++mode) {
        s->subgroup_policy=mode;
        dots=s->subgroup_dot_calls;pairs=s->subgroup_pair_calls;
        available=mode && lis_opencl_subgroup_init(s);
        if(!lis_opencl_vec_dot(s,N,v[0],v[1],&d) || d!=a ||
           !lis_opencl_vec_dot_pair(s,N,v[0],v[1],v[2],&e,&f) || e!=a || f!=b ||
           !lis_opencl_vec_nrm2(s,N,v[0],&g) || fabs(g-sqrt(c))>1e-10 ||
           !lis_opencl_vec_dot(s,1,v[0],v[1],&h) || h!=x[0]*y[0]) goto done;
        if(available) {
            if(s->subgroup_dot_calls!=dots+2 || s->subgroup_pair_calls!=pairs+1) goto done;
            puts("PASS: actual subgroup DOT and paired DOT");
        } else if(s->subgroup_dot_calls!=dots || s->subgroup_pair_calls!=pairs) goto done;
    }
    /* Force a recoverable optional-kernel failure after initialization:
     * missing kernel is rejected before touching scratch or user output. */
    if(available) {
        cl_kernel saved=s->subgroup_dot;
        s->subgroup_dot=NULL;
        s->cl.clReleaseKernel(saved);
        fallbacks=s->subgroup_fallbacks;
        if(!lis_opencl_vec_dot(s,N,v[0],v[1],&d) || d!=a ||
           s->subgroup_fallbacks!=fallbacks+1 || s->subgroup_dot_local) goto done;
        puts("PASS: subgroup failure retried using portable reduction");
    } else puts("SKIP: optional subgroup compiler unavailable; portable DOT verified");
    ok=1;
done:
    s->subgroup_policy=previous;
    if(s->queue) s->cl.clFinish(s->queue);
    for(i=0;i<3;++i) if(v[i]) s->cl.clReleaseMemObject(v[i]);
    return ok;
}

static int test_amg_multicoarse(void *ctx,const double *b,double *x)
{
    const double *a=ctx;
    double det=a[0]*a[3]-a[1]*a[2];
    x[0]=(a[3]*b[0]-a[1]*b[1])/det;
    x[1]=(a[0]*b[1]-a[2]*b[0])/det;
    return 1;
}

/* Native multivector layout (one aggregate, rank two), packed P and D.
 * Compare the complete V-cycle with independently computed dense transfer. */
static int test_amg_multivector(lis_opencl_state *s)
{
    const int ptr[]={0,1,2,3,4},idx[]={0,1,2,3},agg[]={0,0,0,0};
    const int rank[]={2},offset[]={0,2};
    int pp[]={0,2,4,6,8};
    const double val[]={2,4,2,4},p[]={1,0,0,1,1,0.5,-0.5,1};
    const uint16_t ph[]={0x3c00,0,0,0x3c00,0x3c00,0x3800,0xb800,0x3c00};
    const uint16_t dh[]={0x4000,0x4400,0x4000,0x4400};
    double b[]={2,1,-1,3},ref[4],got[4],cb[2]={0},cx[2],coarse[4]={0},lu[4];
    const int piv[]={0,1};
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    int i,j,k,ok=0;
    v.nlevels=2;v.smooth_steps=1;v.context=coarse;v.coarse=test_amg_multicoarse;
    v.level[0].n=4;v.level[0].nc=2;v.level[0].nnz=4;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].aggregate=agg;v.level[0].aggregate_count=1;
    v.level[0].aggregate_rank=rank;v.level[0].aggregate_offset=offset;
    v.level[0].prolong_row_ptr=pp;v.level[0].prolong_half=ph;
    v.level[0].diagonal_half=dh;v.level[0].omega=0.5;v.level[1].n=2;
    for(i=0;i<4;++i) {
        ref[i]=0.5*b[i]/val[i];
        for(j=0;j<2;++j) {
            cb[j]+=p[2*i+j]*(b[i]-val[i]*ref[i]);
            for(k=0;k<2;++k) coarse[2*j+k]+=p[2*i+j]*val[i]*p[2*i+k];
        }
    }
    test_amg_multicoarse(coarse,cb,cx);
    memcpy(lu,coarse,sizeof(lu));
    lu[2]/=lu[0];lu[3]-=lu[2]*lu[1];
    v.coarse_lu=lu;v.coarse_pivots=piv;
    for(i=0;i<4;++i) {
        for(j=0;j<2;++j) ref[i]+=p[2*i+j]*cx[j];
        ref[i]+=0.5*(b[i]-val[i]*ref[i])/val[i];
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    if(!lis_opencl_amg_setup(s,&v) ||
       s->amg.level[0].coeff_bytes!=20*sizeof(uint16_t) ||
       !s->amg.level[0].diag_packed || !s->amg.level[0].prolong_packed ||
       s->amg.level[0].restrict_rank_one ||
       !lis_opencl_amg_apply(s,4,db,dx) || s->amg.restrict_fused_calls ||
       s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,ref,4)) goto done;
    lis_opencl_amg_destroy(s);
    pp[2]=3; /* malformed row rank must be rejected */
    if(lis_opencl_amg_setup(s,&v)) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Block-Jacobi uses the native pivoted factors, a singular-block scalar
 * fallback and a shortened last block. Compare two smoothing passes
 * to independently computed block inverse corrections. */
static int test_amg_block(lis_opencl_state *s)
{
    const int ptr[]={0,2,4,5,6,7},idx[]={0,1,0,1,2,3,4};
    const int agg[]={0,0,0,0,0};
    const double val[]={1,2,2,6,3,4,5},diag[]={1,6,3,4,5};
    const double prolong[]={1,1,1,1,1},coarse=26;
    const uint16_t dh[]={0x3c00,0x4600,0x4200,0x4400,0x4500};
    /* First block [1,2;2,6]: pivot row 1, factor [2,6;0.5,-1].
     * Second block deliberately invalid. Third block has width 1. */
    const double lu[]={2,6,0.5,-1,0,0,0,0,5,0,0,0};
    const uint16_t lh[]={0x4000,0x4600,0x3800,0xbc00,0,0,0,0,0x4500,0,0,0};
    int piv[]={1,1,0,1,0,0},coarse_pivot=0;
    const int valid[]={1,0,1};
    double b[]={3,4,6,8,10},ref[5]={0},got[5],res[5],correction[5];
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    int mode,pass,i,j,ok=0;
    v.nlevels=2;v.smooth_steps=1;v.context=(void *)&coarse;v.coarse=test_amg_coarse;
    v.coarse_lu=&coarse;v.coarse_pivots=&coarse_pivot;
    v.level[0].n=5;v.level[0].nc=1;v.level[0].nnz=7;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].aggregate=agg;v.level[0].prolong=prolong;
    v.level[0].diagonal=diag;v.level[0].omega=0.5;v.level[1].n=1;
    v.level[0].block_size=2;v.level[0].block_count=3;
    v.level[0].block_pivots=piv;v.level[0].block_valid=valid;
    /* Reference applies the block smoother directly twice, bypassing
     * the coarse cycle to isolate the block kernel's initial/update modes. */
    for(pass=0;pass<2;++pass) {
        for(i=0;i<5;++i) {
            res[i]=b[i];
            for(j=ptr[i];j<ptr[i+1];++j) res[i]-=val[j]*ref[idx[j]];
        }
        correction[0]=(6*res[0]-2*res[1])/2;
        correction[1]=(-2*res[0]+res[1])/2;
        for(i=2;i<5;++i) correction[i]=res[i]/diag[i];
        for(i=0;i<5;++i) ref[i]+=0.5*correction[i];
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    for(mode=0;mode<4;++mode) {
        v.level[0].block_lu=(mode&1)?NULL:lu;
        v.level[0].block_lu_half=(mode&1)?lh:NULL;
        v.level[0].diagonal=(mode&2)?NULL:diag;
        v.level[0].diagonal_half=(mode&2)?dh:NULL;
        if(!lis_opencl_amg_setup(s,&v) ||
           s->amg.level[0].coeff_bytes!=10*sizeof(double)+5*((mode&2)?sizeof(uint16_t):sizeof(double))+12*((mode&1)?sizeof(uint16_t):sizeof(double)) ||
           !lis_opencl_amg_smooth(s,&s->amg.level[0],db,dx,1) ||
           !lis_opencl_amg_smooth(s,&s->amg.level[0],db,dx,0) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,5)) goto done;
        lis_opencl_amg_destroy(s);
    }
    piv[0]=2;
    if(lis_opencl_amg_setup(s,&v)) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Explicit terminal LU test, independent of the V-cycle. Includes row
 * swaps, the maximum supported size, singular selection and sticky error. */
static int test_amg_dense_terminal(lis_opencl_state *s)
{
    enum { N=64 };
    double lu[N*N]={0},b[N],expected[N],got[N],saved;
    int piv[N],i,j,ok=0;
    lis_opencl_mfamg_view v={0};
    lis_opencl_amg_level *l=&s->amg.level[0];
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    cl_int err;
    if(policy && !strcmp(policy,"cpu")) return 1;
    /* L=I, upper triangular U with one superdiagonal; P swaps rows 0,1. */
    for(i=0;i<N;++i) {
        lu[i*N+i]=2;
        if(i+1<N) lu[i*N+i+1]=1;
        expected[i]=(double)(i%7-3);
        piv[i]=i;
    }
    piv[0]=1;
    for(i=0;i<N;++i) {
        b[i]=0;
        for(j=i;j<N;++j) b[i]+=lu[i*N+j]*expected[j];
    }
    saved=b[0];b[0]=b[1];b[1]=saved;
    v.coarse_lu=lu;v.coarse_pivots=piv;
    s->amg.nlevels=1;l->n=N;
    l->rhs=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !l->rhs) goto done;
    l->x=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !l->x ||
       !lis_opencl_amg_coarse_setup(s,&v,N) ||
       !lis_opencl_amg_coarse_apply(s,l) || !lis_opencl_amg_coarse_ok(s) ||
       s->cl.clEnqueueReadBuffer(s->queue,l->x,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,expected,N)) goto done;
    saved=b[0];b[0]=INFINITY;
    if(s->cl.clEnqueueWriteBuffer(s->queue,l->rhs,CL_TRUE,0,sizeof(b),b,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_amg_coarse_apply(s,l) || lis_opencl_amg_coarse_ok(s)) goto done;
    b[0]=saved;
    if(s->cl.clEnqueueWriteBuffer(s->queue,l->rhs,CL_TRUE,0,sizeof(b),b,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_amg_coarse_apply(s,l) || lis_opencl_amg_coarse_ok(s)) goto done;
    lis_opencl_amg_destroy(s);
    lu[0]=0; /* no native callback: singular factor must not use GPU LU */
    if(lis_opencl_amg_coarse_setup(s,&v,N)) goto done;
    lu[0]=2;piv[0]=N;
    if(lis_opencl_amg_coarse_setup(s,&v,N)) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    return ok;
}

/* Sparse terminal: three native Jacobi passes, no dense terminal factors. */
static int test_amg_sparse_terminal(lis_opencl_state *s)
{
    const int ptr[]={0,1,2,3,4},idx[]={0,1,2,3},agg[]={0,0,1,1};
    const int cp[]={0,1,2},ci[]={0,1};
    const double val[]={2,3,4,5},p[]={1,1,1,1},cv[]={5,9};
    double b[]={2,6,12,20},ref[4],cb[2]={0},cx[2]={0},got[4];
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    cl_int err;
    int i,k,ok=0;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    if(policy && !strcmp(policy,"cpu")) return 1;
    v.nlevels=2;v.smooth_steps=1;v.sparse_passes=3;
    v.level[0].n=4;v.level[0].nc=2;v.level[0].nnz=4;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].diagonal=val;v.level[0].aggregate=agg;v.level[0].prolong=p;v.level[0].omega=0.5;
    v.level[1].n=2;v.level[1].nnz=2;v.level[1].ptr=cp;v.level[1].idx=ci;
    v.level[1].val=cv;v.level[1].diagonal=cv;v.level[1].omega=0.5;
    for(i=0;i<4;++i) {
        ref[i]=0.5*b[i]/val[i];cb[agg[i]]+=b[i]-val[i]*ref[i];
    }
    for(k=0;k<3;++k) for(i=0;i<2;++i) cx[i]+=0.5*(cb[i]-cv[i]*cx[i])/cv[i];
    for(i=0;i<4;++i) {
        ref[i]+=cx[agg[i]];ref[i]+=0.5*(b[i]-val[i]*ref[i])/val[i];
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx) goto done;
    if(!lis_opencl_amg_setup(s,&v) || !lis_opencl_amg_apply(s,4,db,dx) ||
       s->amg.sparse_calls!=1 || s->amg.coarse_gpu_calls || s->amg.coarse_cpu_calls ||
       s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,ref,4)) goto done;
    lis_opencl_amg_destroy(s);
    v.sparse_passes=33;
    if(lis_opencl_amg_setup(s,&v)) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Nonsymmetric arrowhead: noncontiguous core, paired and scalar leaves.
 * Certify against original CSR; then deliberately corrupt that operator. */
static int test_amg_star_terminal(lis_opencl_state *s)
{
    const int ptr[]={0,3,7,10,12},idx[]={0,1,2,0,1,2,3,0,1,2,1,3};
    double val[]={4,2,1,1,7,2,-1,2,-1,3,3,5};
    const int cr[]={1},lr[]={0,2,3},partner[]={1,0,-1},piv[]={0};
    const double di[]={0.3,0.4,0.2},dc[]={-0.1,-0.2,0},f[]={1,2,-1},g[]={2,-1,3},lu[]={8.5};
    double b[]={11,17,9,26},expected[]={1,2,3,4},got[4];
    lis_opencl_mfamg_view v={0};
    cl_mem db=NULL,dx=NULL;
    lis_opencl_amg_level *a=&s->amg.level[0];
    cl_int err;
    int ok=0;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    if(policy && !strcmp(policy,"cpu")) return 1;
    v.star_core=1;v.star_leaves=3;v.star_core_rows=cr;v.star_leaf_rows=lr;
    v.star_partner=partner;v.star_d_inv=di;v.star_d_cross=dc;v.star_f=f;v.star_g=g;
    v.coarse_lu=lu;v.coarse_pivots=piv;
    v.nlevels=1;v.smooth_steps=1;
    v.level[0].n=4;v.level[0].nnz=12;v.level[0].ptr=ptr;
    v.level[0].idx=idx;v.level[0].val=val;
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(b),b,&err);
    if(err!=CL_SUCCESS || !db) goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b),NULL,&err);
    if(err!=CL_SUCCESS || !dx ||
       !lis_opencl_amg_setup(s,&v) || !lis_opencl_amg_apply(s,4,db,dx) ||
       !lis_opencl_amg_coarse_ok(s) || s->amg.star_calls!=1 ||
       s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
       !matches(got,expected,4)) goto done;
    val[0]=40;
    if(s->cl.clEnqueueWriteBuffer(s->queue,a->val,CL_TRUE,0,sizeof(val),val,0,NULL,NULL)!=CL_SUCCESS ||
       !lis_opencl_amg_apply(s,4,db,dx) || lis_opencl_amg_coarse_ok(s)) goto done;
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    if(db) s->cl.clReleaseMemObject(db);
    if(dx) s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Policy-only host test: fake extension functions validate the sync chain
 * and event transitions without requiring an installed OpenCL runtime. */
static int test_cmd_records,test_cmd_releases,test_cmd_waits;
static cl_int test_cmd_status;
static cl_int CL_API_CALL test_record_ndrange(lis_cl_command_buffer cmd,
    cl_command_queue q,const cl_properties *props,cl_kernel k,cl_uint dim,
    const size_t *offset,const size_t *global,const size_t *local,cl_uint count,
    const lis_cl_sync_point *wait,lis_cl_sync_point *point,lis_cl_mutable_command *mut)
{
    (void)local;
    if(!cmd || q || props || !k || dim!=1 || offset || !global || *global!=8 ||
       !point || mut || count!=(test_cmd_records?1u:0u) ||
       (test_cmd_records?(!wait || *wait!=(lis_cl_sync_point)test_cmd_records):wait!=NULL))
        return CL_INVALID_VALUE;
    *point=(lis_cl_sync_point)++test_cmd_records;
    return CL_SUCCESS;
}

static cl_int CL_API_CALL test_cmd_get_event(cl_event ev,cl_event_info info,
    size_t size,void *out,size_t *ret)
{
    if(!ev || info!=CL_EVENT_COMMAND_EXECUTION_STATUS || size!=sizeof(cl_int) || !out)
        return CL_INVALID_VALUE;
    *(cl_int *)out=test_cmd_status;
    if(ret) *ret=sizeof(cl_int);
    return CL_SUCCESS;
}

static cl_int CL_API_CALL test_cmd_release_event(cl_event ev)
{
    if(!ev) return CL_INVALID_EVENT;
    ++test_cmd_releases;return CL_SUCCESS;
}

static cl_int CL_API_CALL test_cmd_wait_event(cl_uint count,const cl_event *ev)
{
    if(count!=1 || !ev || !*ev) return CL_INVALID_VALUE;
    ++test_cmd_waits;test_cmd_status=CL_COMPLETE;return CL_SUCCESS;
}

/* Host-only integration probe for the shared CSR uploader. Track distinct
 * event and mapping lifetimes, rather than only counting releases. */
enum {
    UP_OK, UP_NO_ENTRY, UP_ALLOC_FAIL, UP_MAP_FAIL, UP_UNMAP_FAIL,
    UP_UNMAP_REJECTED, UP_UNMAP_NO_EVENT, UP_COPY_FAIL, UP_COPY_NO_EVENT,
    UP_FLUSH_FAIL, UP_WAIT_READY, UP_WAIT_COPY, UP_STATUS_READY, UP_STATUS_COPY,
    UP_WRITE_FAIL
};
static double upload_stage[4],upload_dst[4],upload_shadow[4];
static int upload_ready_token,upload_copy_token;
static size_t upload_capacity;
static cl_mem upload_mapped;
static int upload_fault,upload_allocs,upload_frees,upload_writes,upload_maps;
static int upload_unmaps,upload_recoveries,upload_flushes,upload_finishes;
static int upload_events,upload_released,upload_waited,upload_bad;

static int upload_event_bit(cl_event ev)
{
    return ev==(cl_event)&upload_ready_token?1:ev==(cl_event)&upload_copy_token?2:0;
}
static cl_mem CL_API_CALL upload_alloc(cl_context c,cl_mem_flags f,size_t n,void *p,cl_int *err)
{
    (void)c;
    ++upload_allocs;
    *err=CL_OUT_OF_RESOURCES;
    if(upload_fault==UP_ALLOC_FAIL)return NULL;
    if(!n || n>sizeof(upload_stage) || upload_capacity || p ||
       f!=(CL_MEM_ALLOC_HOST_PTR|CL_MEM_READ_ONLY)) {
        upload_bad=1;return NULL;
    }
    upload_capacity=n;
    *err=CL_SUCCESS;
    return (cl_mem)upload_stage;
}
static cl_int CL_API_CALL upload_free(cl_mem m)
{
    if(m!=(cl_mem)upload_stage || !upload_capacity || upload_mapped==m) {
        upload_bad=1;return CL_INVALID_MEM_OBJECT;
    }
    ++upload_frees;upload_capacity=0;
    return CL_SUCCESS;
}
static void *CL_API_CALL upload_map(cl_command_queue q,cl_mem m,cl_bool block,
    cl_map_flags flags,size_t off,size_t n,cl_uint count,const cl_event *wait,
    cl_event *ev,cl_int *err)
{
    (void)q;
    ++upload_maps;
    *err=CL_MAP_FAILURE;
    if(upload_fault==UP_MAP_FAIL)return NULL;
    if(upload_mapped || !block || flags!=CL_MAP_WRITE_INVALIDATE_REGION ||
       off || !n || count || wait || ev ||
       (m==(cl_mem)upload_stage?n>upload_capacity:
        m!=(cl_mem)upload_dst || n>sizeof(upload_dst))) {
        upload_bad=1;return NULL;
    }
    upload_mapped=m;*err=CL_SUCCESS;
    return (void *)m;
}
static cl_int CL_API_CALL upload_unmap(cl_command_queue q,cl_mem m,void *p,
    cl_uint count,const cl_event *wait,cl_event *ev)
{
    (void)q;
    ++upload_unmaps;
    if(!ev)++upload_recoveries;
    if(!upload_mapped || m!=upload_mapped || p!=(void *)m || count || wait) {
        upload_bad=1;return CL_INVALID_VALUE;
    }
    if(upload_fault==UP_UNMAP_REJECTED || (upload_fault==UP_UNMAP_FAIL && ev))
        return CL_OUT_OF_RESOURCES;
    upload_mapped=NULL;
    if(ev && upload_fault!=UP_UNMAP_NO_EVENT) {
        *ev=(cl_event)&upload_ready_token;upload_events|=1;
    }
    return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_copy(cl_command_queue q,cl_mem src,cl_mem dst,
    size_t a,size_t b,size_t n,cl_uint count,const cl_event *wait,cl_event *ev)
{
    (void)q;
    if(upload_mapped || src!=(cl_mem)upload_stage || dst!=(cl_mem)upload_dst ||
       a || b || !n || n>upload_capacity || count!=1 ||
       !wait || upload_event_bit(*wait)!=1 || !(upload_events&1) ||
       (upload_released&1) || !ev) {
        upload_bad=1;return CL_INVALID_VALUE;
    }
    if(upload_fault==UP_COPY_FAIL)return CL_OUT_OF_RESOURCES;
    memcpy((void *)dst,(void *)src,n);
    if(upload_fault!=UP_COPY_NO_EVENT) {
        *ev=(cl_event)&upload_copy_token;upload_events|=2;
    }
    return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_write(cl_command_queue q,cl_mem dst,cl_bool block,
    size_t off,size_t n,const void *src,cl_uint count,const cl_event *wait,cl_event *ev)
{
    (void)q;
    ++upload_writes;
    if(upload_mapped || dst!=(cl_mem)upload_dst || !block || off ||
       !n || n>sizeof(upload_dst) || !src || count || wait || ev) {
        upload_bad=1;return CL_INVALID_VALUE;
    }
    if(upload_fault==UP_WRITE_FAIL)return CL_OUT_OF_RESOURCES;
    memcpy((void *)dst,src,n);
    return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_flush(cl_command_queue q)
{
    (void)q;
    ++upload_flushes;
    return upload_fault==UP_FLUSH_FAIL?CL_OUT_OF_RESOURCES:CL_SUCCESS;
}
static cl_int CL_API_CALL upload_finish(cl_command_queue q)
{
    (void)q;
    ++upload_finishes;return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_queue_release(cl_command_queue q)
{
    (void)q;return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_wait(cl_uint n,const cl_event *ev)
{
    int bit=ev?upload_event_bit(*ev):0;
    if(n!=1 || !bit || !(upload_events&bit) || (upload_released&bit)) {
        upload_bad=1;return CL_INVALID_EVENT;
    }
    if((bit==1 && upload_fault==UP_WAIT_READY) ||
       (bit==2 && upload_fault==UP_WAIT_COPY))
        return CL_EXEC_STATUS_ERROR_FOR_EVENTS_IN_WAIT_LIST;
    upload_waited|=bit;
    return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_status(cl_event ev,cl_event_info info,
    size_t size,void *out,size_t *ret)
{
    int bit=upload_event_bit(ev);
    if(!bit || !(upload_waited&bit) || (upload_released&bit) ||
       info!=CL_EVENT_COMMAND_EXECUTION_STATUS || size!=sizeof(cl_int) || !out) {
        upload_bad=1;return CL_INVALID_VALUE;
    }
    *(cl_int *)out=((bit==1 && upload_fault==UP_STATUS_READY) ||
                   (bit==2 && upload_fault==UP_STATUS_COPY))?-1:CL_COMPLETE;
    if(ret)*ret=sizeof(cl_int);
    return CL_SUCCESS;
}
static cl_int CL_API_CALL upload_release(cl_event ev)
{
    int bit=upload_event_bit(ev);
    if(!bit || !(upload_events&bit) || (upload_released&bit)) {
        upload_bad=1;return CL_INVALID_EVENT;
    }
    upload_released|=bit;
    return CL_SUCCESS;
}
static void upload_setup(lis_opencl_state *s,int mode,int fault)
{
    memset(s,0,sizeof(*s));
    memset(upload_shadow,0,sizeof(upload_shadow));
    memset(upload_dst,0,sizeof(upload_dst));
    upload_fault=fault;upload_capacity=0;upload_mapped=NULL;
    upload_allocs=upload_frees=upload_writes=upload_maps=0;
    upload_unmaps=upload_recoveries=upload_flushes=upload_finishes=0;
    upload_events=upload_released=upload_waited=upload_bad=0;
    s->csr_upload_mode=mode;
    /* Non-NULL identity token for mock teardown, never a real OpenCL queue. */
    s->queue=(cl_command_queue)s;
    s->sizes[2]=sizeof(double);
    s->buffers[2]=(cl_mem)upload_dst;
    s->shadow[2]=(unsigned char *)upload_shadow;
    s->cl.clCreateBuffer=upload_alloc;
    s->cl.clReleaseMemObject=upload_free;
    s->cl.clEnqueueMapBuffer=fault==UP_NO_ENTRY?NULL:upload_map;
    s->cl.clEnqueueUnmapMemObject=upload_unmap;
    s->cl.clEnqueueCopyBuffer=upload_copy;
    s->cl.clEnqueueWriteBuffer=upload_write;
    s->cl.clFlush=upload_flush;
    s->cl.clFinish=upload_finish;
    s->cl.clReleaseCommandQueue=upload_queue_release;
    s->cl.clWaitForEvents=upload_wait;
    s->cl.clGetEventInfo=upload_status;
    s->cl.clReleaseEvent=upload_release;
}

/* Preserve the one-allocation memory bound on a rejected growth, and do
 * not repeatedly allocate/map for the same or a larger rejected size.
 * A smaller request can still succeed, and remains usable after a larger
 * request is routed directly to the blocking-write fallback. */
static int test_upload_staging_rejections(void)
{
    const double input[]={42.,43.,44.,45.};
    const size_t rejected=2*sizeof(double);
    for(int scenario=0;scenario<3;++scenario) {
        lis_opencl_state s;
        int allocs,frees,maps;
        /* Allocation failure on growth, map failure on growth, and map
         * failure while reusing an existing staging allocation. */
        upload_setup(&s,LIS_CL_CSR_UPLOAD_STAGE,UP_OK);
        if(scenario==2)s.sizes[2]=rejected;
        if(!lis_opencl_upload_matrix(&s,2,input) || upload_allocs!=1 ||
           upload_maps!=1 || s.csr_staging_rejected_bytes)return 0;
        upload_events=upload_released=upload_waited=0;
        s.sizes[2]=rejected;s.valid[2]=0;
        upload_fault=scenario==0?UP_ALLOC_FAIL:UP_MAP_FAIL;
        allocs=scenario==2?1:2;
        frees=scenario==1?2:1;
        maps=scenario==0?1:2;
        if(!lis_opencl_upload_matrix(&s,2,input+1) || !s.valid[2] ||
           s.disabled || s.csr_staging || s.csr_staging_capacity ||
           s.csr_staging_rejected_bytes!=rejected || upload_allocs!=allocs ||
           upload_frees!=frees || upload_maps!=maps || upload_writes!=1 ||
           memcmp(upload_dst,input+1,rejected) ||
           memcmp(upload_shadow,input+1,rejected) || upload_bad)return 0;

        /* Even if the driver recovers, the same and larger sizes must
         * use write without extra allocation or map attempts. */
        upload_fault=UP_OK;
        if(!lis_opencl_upload_matrix(&s,2,input) || upload_writes!=2 ||
           upload_allocs!=allocs || upload_maps!=maps)return 0;
        s.sizes[2]=sizeof(input);s.valid[2]=0;
        if(!lis_opencl_upload_matrix(&s,2,input) || upload_writes!=3 ||
           upload_allocs!=allocs || upload_maps!=maps ||
           memcmp(upload_dst,input,sizeof(input)))return 0;

        s.sizes[2]=sizeof(double);s.valid[2]=0;
        if(!lis_opencl_upload_matrix(&s,2,input+2) || upload_writes!=3 ||
           upload_allocs!=allocs+1 || upload_maps!=maps+1 ||
           s.csr_staging_capacity!=sizeof(double) ||
           upload_dst[0]!=input[2] || upload_shadow[0]!=input[2] ||
           upload_released!=3 || upload_bad)return 0;
        s.sizes[2]=rejected;s.valid[2]=0;
        if(!lis_opencl_upload_matrix(&s,2,input+1) || upload_writes!=4 ||
           upload_allocs!=allocs+1 || upload_maps!=maps+1 ||
           upload_frees!=frees || s.csr_staging_capacity!=sizeof(double) ||
           s.csr_staging_rejected_bytes!=rejected || s.matrix_uploads!=6 ||
           memcmp(upload_dst,input+1,rejected) ||
           memcmp(upload_shadow,input+1,rejected))return 0;
        /* The mock borrows destination/shadow arrays; teardown owns staging. */
        s.buffers[2]=NULL;s.shadow[2]=NULL;
        lis_opencl_state_destroy(&s);
        if(upload_frees!=frees+1 || upload_capacity || upload_bad ||
           s.csr_staging || s.csr_staging_capacity ||
           s.csr_staging_rejected_bytes)return 0;
    }
    return 1;
}

static int test_upload_modes(void)
{
    lis_opencl_state s;
    const double input[]={42.,43.,44.,45.};
    double row_shadow=0;
    if(lis_opencl_csr_upload_policy(NULL)!=LIS_CL_CSR_UPLOAD_WRITE ||
       lis_opencl_csr_upload_policy("")!=LIS_CL_CSR_UPLOAD_WRITE ||
       lis_opencl_csr_upload_policy("garbage")!=LIS_CL_CSR_UPLOAD_WRITE ||
       lis_opencl_csr_upload_policy("write")!=LIS_CL_CSR_UPLOAD_WRITE ||
       lis_opencl_csr_upload_policy("map")!=LIS_CL_CSR_UPLOAD_MAP ||
       lis_opencl_csr_upload_policy("stage")!=LIS_CL_CSR_UPLOAD_STAGE)return 0;
    for(int mode=LIS_CL_CSR_UPLOAD_WRITE;mode<=LIS_CL_CSR_UPLOAD_STAGE;++mode) {
        int stage=mode==LIS_CL_CSR_UPLOAD_STAGE;
        for(int fault=UP_OK;fault<=UP_WRITE_FAIL;++fault) {
            int success,write,late,expect_events;
            /* A blocking write has no map, unmap, copy or wait failure. */
            if(mode==LIS_CL_CSR_UPLOAD_WRITE && fault!=UP_OK && fault!=UP_WRITE_FAIL)continue;
            if(mode!=LIS_CL_CSR_UPLOAD_WRITE && fault==UP_WRITE_FAIL)continue;
            /* Allocation and copy failures only apply to staging. */
            if(!stage && (fault==UP_ALLOC_FAIL || fault==UP_COPY_FAIL ||
                fault==UP_COPY_NO_EVENT || fault==UP_WAIT_COPY || fault==UP_STATUS_COPY))continue;
            upload_setup(&s,mode,fault);
            /* Start with a valid old snapshot, and require invalidation on a failure. */
            s.valid[2]=1;
            late=fault>=UP_UNMAP_FAIL && fault<=UP_STATUS_COPY;
            success=!late && fault!=UP_WRITE_FAIL;
            write=mode==LIS_CL_CSR_UPLOAD_WRITE || fault==UP_NO_ENTRY ||
                  fault==UP_ALLOC_FAIL || fault==UP_MAP_FAIL;
            expect_events=write || fault==UP_UNMAP_FAIL || fault==UP_UNMAP_REJECTED ||
                          fault==UP_UNMAP_NO_EVENT?0:
                          stage && fault!=UP_COPY_FAIL && fault!=UP_COPY_NO_EVENT?3:1;
            if(lis_opencl_upload_matrix(&s,2,input)!=success ||
               s.valid[2]!=success || s.matrix_uploads!=(size_t)success ||
               s.disabled!=late || upload_writes!=write ||
               upload_events!=expect_events || upload_released!=expect_events ||
               upload_finishes!=late || upload_bad)return 0;
            if(success && (upload_shadow[0]!=input[0] || upload_dst[0]!=input[0]))return 0;
            if(s.csr_staging_rejected_bytes!=
               (stage && (fault==UP_ALLOC_FAIL || fault==UP_MAP_FAIL)?sizeof(double):0))return 0;
            if(fault==UP_UNMAP_FAIL &&
               (upload_unmaps!=2 || upload_recoveries!=1 || upload_mapped))return 0;
            if(fault==UP_UNMAP_NO_EVENT && (upload_unmaps!=1 || upload_recoveries))return 0;
            if(late && lis_opencl_upload_matrix(&s,2,input))return 0;
            if(fault==UP_UNMAP_REJECTED) {
                if(upload_unmaps!=2 || upload_recoveries!=1 ||
                   !upload_mapped || s.csr_mapped_ptr!=(void *)upload_mapped ||
                   s.csr_mapped_buffer!=upload_mapped)return 0;
                /* Simulate the runtime recovering at the real teardown
                 * retry. The destination and shadow are borrowed test
                 * arrays and must not be released by the destructor. */
                upload_fault=UP_OK;
                s.buffers[2]=NULL;s.shadow[2]=NULL;
                lis_opencl_state_destroy(&s);
                if(upload_unmaps!=3 || upload_recoveries!=2 ||
                   upload_finishes!=2 || upload_mapped || s.csr_mapped_ptr ||
                   upload_capacity || upload_bad || upload_frees!=stage)return 0;
                continue;
            }else if(fault!=UP_UNMAP_FAIL && upload_recoveries)return 0;
            if(upload_mapped || s.csr_mapped_ptr || upload_bad)return 0;
            lis_opencl_csr_staging_release(&s);
            if(upload_capacity || upload_bad ||
               upload_frees!=upload_allocs-(fault==UP_ALLOC_FAIL))return 0;
        }
    }
    /* A valid identical snapshot skips the upload; changed values reuse the
     * staging buffer, then a larger transfer grows it exactly once. */
    upload_setup(&s,LIS_CL_CSR_UPLOAD_STAGE,UP_OK);
    if(!lis_opencl_upload_matrix(&s,2,input) || !lis_opencl_upload_matrix(&s,2,input) ||
       s.matrix_uploads!=1 || upload_allocs!=1 || upload_maps!=1)return 0;
    upload_events=upload_released=upload_waited=0;
    if(!lis_opencl_upload_matrix(&s,2,input+1) || s.matrix_uploads!=2 ||
       upload_allocs!=1 || upload_maps!=2 || upload_dst[0]!=input[1])return 0;
    upload_events=upload_released=upload_waited=0;
    s.sizes[2]=sizeof(input);s.valid[2]=0;
    if(!lis_opencl_upload_matrix(&s,2,input) || s.matrix_uploads!=3 ||
       upload_allocs!=2 || upload_frees!=1 ||
       memcmp(upload_dst,input,sizeof(input)) || memcmp(upload_shadow,input,sizeof(input)))return 0;
    upload_events=upload_released=upload_waited=0;
    s.sizes[0]=sizeof(row_shadow);s.buffers[0]=(cl_mem)upload_dst;
    s.shadow[0]=(unsigned char *)&row_shadow;
    s.staged_structure_valid=1;s.spmv_vector_rows=1;
    if(!lis_opencl_upload_matrix(&s,0,input+1) || s.matrix_uploads!=4 ||
       upload_allocs!=2 || upload_frees!=1 || row_shadow!=input[1] ||
       s.staged_structure_valid || s.spmv_vector_rows)return 0;
    lis_opencl_csr_staging_release(&s);
    if(upload_frees!=2 || upload_capacity || upload_bad)return 0;
    /* The default mode cannot revive a disabled device, even for an
     * identical snapshot. With a healthy state, write is unchanged. */
    upload_setup(&s,LIS_CL_CSR_UPLOAD_WRITE,UP_OK);
    if(!lis_opencl_upload_matrix(&s,2,input) || upload_writes!=1 ||
       !s.valid[2] || s.matrix_uploads!=1)return 0;
    s.disabled=1;
    if(lis_opencl_upload_matrix(&s,2,input) ||
       lis_opencl_upload_matrix(&s,2,input+1) || upload_writes!=1 ||
       upload_maps || upload_allocs || s.matrix_uploads!=1 ||
       !s.valid[2] || upload_shadow[0]!=input[0] ||
       upload_dst[0]!=input[0] || upload_bad)return 0;
    if(!test_upload_staging_rejections())return 0;
    puts("PASS: CSR upload policy, write guard, snapshot reuse, staging growth/rejection, events and recovery");
    return 1;
}

static int nd_count;
static size_t nd_limit;
static struct { size_t offset,global,local; int event; } nd_log[4];
static cl_int CL_API_CALL test_ndrange_driver(cl_command_queue q,cl_kernel k,
    cl_uint dim,const size_t *offset,const size_t *global,const size_t *local,
    cl_uint count,const cl_event *wait,cl_event *event)
{
    (void)q;(void)k;(void)count;(void)wait;
    if(nd_count>=4 || dim!=1 || !global) return CL_INVALID_VALUE;
    if(local && nd_limit && *local>nd_limit) return CL_INVALID_WORK_GROUP_SIZE;
    nd_log[nd_count].offset=offset?*offset:0;
    nd_log[nd_count].global=*global;
    nd_log[nd_count].local=local?*local:0;
    nd_log[nd_count].event=event!=NULL;
    ++nd_count;
    return CL_SUCCESS;
}

#define ND_IS(i,o,g,l,e) (nd_log[i].offset==(o) && nd_log[i].global==(g) && \
                          nd_log[i].local==(l) && nd_log[i].event==(e))
static int test_ndrange_grouping(void)
{
    size_t prime=146347,exact=256,small=255,given=17;
    cl_event event;
    if(lis_cl_parse_local_size(NULL)!=64 || lis_cl_parse_local_size("")!=64 ||
       lis_cl_parse_local_size("0")!=0 || lis_cl_parse_local_size("128")!=128 ||
       lis_cl_parse_local_size("x")!=64 || lis_cl_parse_local_size("1000")!=64)
        return 0;
    /* The next lis_cl_load() installs the real driver entry again. */
    lis_cl_ndrange_driver=test_ndrange_driver;
    lis_cl_local_size=64;
    nd_count=0;nd_limit=0;
    if(lis_cl_ndrange(NULL,NULL,1,NULL,&prime,NULL,0,NULL,&event) || nd_count!=2 ||
       !ND_IS(0,0,146304,64,0) || !ND_IS(1,146304,43,43,1)) return 0;
    nd_count=0;
    if(lis_cl_ndrange(NULL,NULL,1,NULL,&exact,NULL,0,NULL,&event) || nd_count!=1 ||
       !ND_IS(0,0,256,64,1)) return 0;
    nd_count=0;
    if(lis_cl_ndrange(NULL,NULL,1,NULL,&small,NULL,0,NULL,NULL) || nd_count!=1 ||
       !ND_IS(0,0,255,0,0)) return 0;
    nd_count=0;
    if(lis_cl_ndrange(NULL,NULL,1,NULL,&prime,&given,0,NULL,NULL) || nd_count!=1 ||
       !ND_IS(0,0,146347,17,0)) return 0;
    nd_count=0;nd_limit=32;
    if(lis_cl_ndrange(NULL,NULL,1,NULL,&prime,NULL,0,NULL,NULL) || nd_count!=1 ||
       !ND_IS(0,0,146347,0,0)) return 0;
    nd_count=0;nd_limit=0;lis_cl_local_size=0;
    if(lis_cl_ndrange(NULL,NULL,1,NULL,&prime,NULL,0,NULL,NULL) || nd_count!=1 ||
       !ND_IS(0,0,146347,0,0)) return 0;
    puts("PASS: kernel launches without a work-group size");
    return 1;
}
#undef ND_IS

static int test_ilu_arg_calls;
static cl_int CL_API_CALL test_ilu_set_arg(cl_kernel k,cl_uint index,size_t bytes,const void *arg)
{
    if(!k || index>9 || !bytes || !arg) return CL_INVALID_VALUE;
    ++test_ilu_arg_calls;
    return CL_SUCCESS;
}

static int test_ilu_direct_calls;
static cl_int CL_API_CALL test_ilu_direct_enqueue(cl_command_queue q,cl_kernel k,
    cl_uint dim,const size_t *offset,const size_t *global,const size_t *local,
    cl_uint count,const cl_event *wait,cl_event *event)
{
    if(!q || !k || dim!=1 || offset || !global || *global!=8 || local ||
       count || wait || event) return CL_INVALID_VALUE;
    ++test_ilu_direct_calls;
    return CL_SUCCESS;
}

/* Fake two lower and two upper levels of eight work-items.
 * No runtime calls except the mock recording and argument functions.
 * In-place staging must not enqueue a separate initial copy. */
static int optional_builds,optional_releases;
static cl_program CL_API_CALL test_optional_source(cl_context ctx,cl_uint n,
    const char **src,const size_t *len,cl_int *err)
{
    (void)len;
    if(!ctx || n!=1 || !src || !strstr(src[0],"#ifdef LIS_OPENCL_OPTIONAL_KERNELS")) {
        *err=CL_INVALID_VALUE;return NULL;
    }
    *err=CL_SUCCESS;return (cl_program)(uintptr_t)2;
}
static cl_int CL_API_CALL test_optional_build(cl_program p,cl_uint n,const cl_device_id *d,
    const char *options,void (CL_CALLBACK *cb)(cl_program,void *),void *data)
{
    (void)p;(void)n;(void)d;(void)cb;(void)data;
    ++optional_builds;
    return options && strstr(options,"-DLIS_OPENCL_OPTIONAL_KERNELS=1")?
        CL_BUILD_PROGRAM_FAILURE:CL_INVALID_BUILD_OPTIONS;
}
static cl_int CL_API_CALL test_optional_release(cl_program p)
{
    if(p!=(cl_program)(uintptr_t)2) return CL_INVALID_PROGRAM;
    ++optional_releases;return CL_SUCCESS;
}
static int test_optional_failure(void)
{
    lis_opencl_state s={0};
    cl_kernel k=NULL;
    size_t local=0;
    s.context=(cl_context)(uintptr_t)1;s.device=(cl_device_id)(uintptr_t)1;
    s.program=(cl_program)(uintptr_t)1;s.c_version=120;
    s.cl.clCreateProgramWithSource=test_optional_source;
    s.cl.clBuildProgram=test_optional_build;
    s.cl.clReleaseProgram=test_optional_release;
    optional_builds=optional_releases=0;
    if(lis_opencl_optional_prepare(&s,&k,"lis_cg_spmv_dot",&local,128,1,10,1) ||
       lis_opencl_optional_prepare(&s,&k,"lis_cg_spmv_dot",&local,128,1,10,1)) return 0;
    return !k && !local && !s.optional_program && s.optional_checked &&
        !s.disabled && s.program==(cl_program)(uintptr_t)1 &&
        optional_builds==1 && optional_releases==1;
}

/* Inject both a missing loader and a successful loader with no eligible
 * device. Never fabricate a dynamic-library handle for dlclose/FreeLibrary. */
static int discovery_loads,discovery_selects,discovery_load_ok;
static long discovery_ordinal;
static int test_discovery_load(lis_cl_api *api)
{
    (void)api;
    ++discovery_loads;
    return discovery_load_ok;
}
static lis_opencl_device test_discovery_select(const lis_cl_api *api,long requested)
{
    lis_opencl_device none={0};
    (void)api;
    ++discovery_selects;
    discovery_ordinal=requested;
    return none;
}
/* Exercise the exact version query path with both legacy and modern ICDs. */
static const char *version_text;
static cl_version version_numeric;
static cl_int version_numeric_rc;
static int version_numeric_calls;
static cl_int CL_API_CALL test_version_info(cl_device_id d,cl_device_info key,
    size_t bytes,void *out,size_t *actual)
{
    size_t n;
    (void)d;
    if(key==CL_DEVICE_NUMERIC_VERSION) {
        ++version_numeric_calls;
        if(version_numeric_rc!=CL_SUCCESS) return version_numeric_rc;
        if(bytes<sizeof(version_numeric) || !out) return CL_INVALID_VALUE;
        memcpy(out,&version_numeric,sizeof(version_numeric));
        if(actual) *actual=sizeof(version_numeric);
        return CL_SUCCESS;
    }
    if(key!=CL_DEVICE_VERSION || !version_text) return CL_INVALID_VALUE;
    n=strlen(version_text)+1;
    if(actual) *actual=n;
    if(out) {
        if(bytes<n) return CL_INVALID_VALUE;
        memcpy(out,version_text,n);
    }
    return CL_SUCCESS;
}
static int test_api_version_reports(void)
{
    lis_cl_api cl={0};
    cl.clGetDeviceInfo=test_version_info;
    version_numeric_rc=CL_SUCCESS;
    version_numeric_calls=0;
    version_text="OpenCL 2.0 AMD-APP (3686.0)";
    version_numeric=3686;
    if(lis_opencl_api_version(&cl,NULL)!=200) return 0;
    version_text="OpenCL 2.0 AMD-APP (3652.0)";
    version_numeric=3652;
    if(lis_opencl_api_version(&cl,NULL)!=200) return 0;
    version_text="OpenCL 1.2 legacy";
    version_numeric=CL_MAKE_VERSION(3,0,0);
    if(lis_opencl_api_version(&cl,NULL)!=120 || version_numeric_calls) return 0;
    version_text="OpenCL 3.0 modern";
    if(lis_opencl_api_version(&cl,NULL)!=300 || version_numeric_calls!=1) return 0;
    version_numeric=3686;
    if(lis_opencl_api_version(&cl,NULL)!=300) return 0;
    version_numeric=CL_MAKE_VERSION(3,1,0);
    if(lis_opencl_api_version(&cl,NULL)!=300) return 0;
    version_numeric_rc=CL_INVALID_VALUE;
    if(lis_opencl_api_version(&cl,NULL)!=300) return 0;
    version_text=NULL;
    if(lis_opencl_api_version(&cl,NULL)!=0) return 0;
    version_numeric_rc=CL_SUCCESS;
    if(lis_opencl_api_version(&cl,NULL)!=310) return 0;
    version_numeric=3652;
    return lis_opencl_api_version(&cl,NULL)==0;
}

static int test_discovery_failure(void)
{
    lis_opencl_state s={0},other={0};
    int ok=0;
    int upload_policy=lis_opencl_csr_upload_policy(getenv("LIS_OPENCL_CSR_UPLOAD"));
    discovery_loads=discovery_selects=discovery_load_ok=0;
    if(lis_opencl_state_init_ordinal_impl(&s,-2,test_discovery_load,test_discovery_select) ||
       !s.disabled || s.cl.handle || discovery_loads!=1 || discovery_selects!=0 ||
       s.csr_upload_mode!=upload_policy) goto done;
    discovery_load_ok=1;
    if(lis_opencl_state_init_ordinal_impl(&s,-2,test_discovery_load,test_discovery_select) ||
       lis_opencl_state_init(&s) || discovery_loads!=1 || discovery_selects!=0) goto done;
    /* An independent device state is not poisoned by the first failure. */
    if(lis_opencl_state_init_ordinal_impl(&other,3,test_discovery_load,test_discovery_select) ||
       !other.disabled || other.cl.handle || discovery_loads!=2 || discovery_selects!=1 ||
       discovery_ordinal!=3 || other.csr_upload_mode!=upload_policy) goto done;
    if(lis_opencl_state_init_ordinal_impl(&other,3,test_discovery_load,test_discovery_select) ||
       discovery_loads!=2 || discovery_selects!=1) goto done;
    lis_opencl_state_destroy(&s);
    if(s.disabled || lis_opencl_state_init_ordinal_impl(&s,0,test_discovery_load,test_discovery_select) ||
       !s.disabled || discovery_loads!=3 || discovery_selects!=2 || discovery_ordinal!=0) goto done;
    ok=1;
done:
    lis_opencl_state_destroy(&other);
    lis_opencl_state_destroy(&s);
    return ok;
}

static int optional_args_fail,optional_enqueue_fail,optional_enqueues;
static cl_int CL_API_CALL test_optional_arg(cl_kernel k,cl_uint i,size_t n,const void *a)
{
    (void)k;(void)i;(void)n;(void)a;
    return optional_args_fail?CL_INVALID_ARG_VALUE:CL_SUCCESS;
}
static cl_int CL_API_CALL test_optional_enqueue(cl_command_queue q,cl_kernel k,cl_uint dim,
    const size_t *offset,const size_t *global,const size_t *local,cl_uint count,
    const cl_event *wait,cl_event *event)
{
    (void)q;(void)k;(void)dim;(void)offset;(void)global;(void)local;
    (void)count;(void)wait;(void)event;
    ++optional_enqueues;
    return optional_enqueue_fail?CL_OUT_OF_RESOURCES:CL_SUCCESS;
}
static int test_optional_enqueue_boundary(void)
{
    lis_opencl_state s={0};
    cl_mem v[6];int i;
    for(i=0;i<6;++i) v[i]=(cl_mem)(uintptr_t)(i+1);
    s.context=(cl_context)(uintptr_t)1;s.queue=(cl_command_queue)(uintptr_t)1;
    s.program=(cl_program)(uintptr_t)1;s.kernel=(cl_kernel)(uintptr_t)1;
    s.cg_pair_jacobi=(cl_kernel)(uintptr_t)2;
    s.cl.clSetKernelArg=test_optional_arg;s.cl.clEnqueueNDRangeKernel=test_optional_enqueue;
    optional_args_fail=1;optional_enqueue_fail=0;optional_enqueues=0;
    if(lis_opencl_cg_pair_jacobi(&s,1,1,v[0],v[1],v[2],v[3],v[4],v[5]) ||
       optional_enqueues || !lis_opencl_optional_fallback(&s,"mock")) return 0;
    optional_args_fail=0;optional_enqueue_fail=1;
    if(lis_opencl_cg_pair_jacobi(&s,1,1,v[0],v[1],v[2],v[3],v[4],v[5]) ||
       optional_enqueues!=1 || lis_opencl_optional_fallback(&s,"mock")) return 0;
    optional_args_fail=1;
    if(lis_opencl_cg_pair_jacobi(&s,1,1,v[0],v[1],v[2],v[3],v[4],v[5]) ||
       optional_enqueues!=1 || !lis_opencl_optional_fallback(&s,"mock")) return 0;
    return 1;
}

static int test_ilu_record_policy(void)
{
    lis_opencl_state s={0};
    int offsets[]={0,8,16},i;
    cl_mem m=(cl_mem)(uintptr_t)1;
    test_cmd_records=test_ilu_arg_calls=0;
    s.ilu.ready=1;s.ilu.n=16;
    s.ilu.level=(cl_kernel)(uintptr_t)1;s.ilu.diag=m;
    for(i=0;i<2;++i) {
        s.ilu.tri[i].levels=2;s.ilu.tri[i].offset=offsets;
        s.ilu.tri[i].ptr=s.ilu.tri[i].idx=s.ilu.tri[i].val=m;
        s.ilu.tri[i].order=s.ilu.tri[i].scale=m;
    }
    s.ilu.cmd=(lis_cl_command_buffer)(uintptr_t)1;
    s.ilu.cmd_recording=1;s.ilu.cmd_api.ndrange=test_record_ndrange;
    s.cl.clSetKernelArg=test_ilu_set_arg;
    if(!lis_opencl_ilu_apply_direct(&s,16,m,m) ||
       test_cmd_records!=4 || s.ilu.cmd_kernels!=4 ||
       s.ilu.cmd_last!=4 || test_ilu_arg_calls!=22 ||
       s.ilu.direct_applies || s.ilu.direct_level_launches) return 0;
    s.ilu.cmd_recording=0;
    s.queue=(cl_command_queue)(uintptr_t)1;
    s.cl.clEnqueueNDRangeKernel=test_ilu_direct_enqueue;
    test_ilu_direct_calls=0;
    if(!lis_opencl_ilu_apply_direct(&s,16,m,m) ||
       !lis_opencl_ilu_apply_direct(&s,16,m,m) ||
       test_ilu_direct_calls!=8 || s.ilu.direct_applies!=2 ||
       s.ilu.direct_level_launches!=8 || s.ilu.cmd_kernels!=4) return 0;
    return 1;
}

/* No GPU required: verify explicit single-group dispatch and chunk ends. */
static int test_ilu_batch_first,test_ilu_batch_end,test_ilu_batch_calls;
static cl_int CL_API_CALL test_ilu_batch_arg(cl_kernel k,cl_uint index,size_t bytes,const void *arg)
{
    if(!k || index>11 || !bytes || !arg) return CL_INVALID_VALUE;
    if(index==0 || index==10) {
        if(bytes!=sizeof(cl_int)) return CL_INVALID_VALUE;
        if(index==0) test_ilu_batch_first=*(const cl_int *)arg;
        else test_ilu_batch_end=*(const cl_int *)arg;
    }
    return CL_SUCCESS;
}
static cl_int CL_API_CALL test_ilu_batch_enqueue(cl_command_queue q,cl_kernel k,
    cl_uint dim,const size_t *offset,const size_t *global,const size_t *local,
    cl_uint count,const cl_event *wait,cl_event *event)
{
    int tail=test_ilu_batch_calls%2;
    if(!q || !k || dim!=1 || offset || !global || !local || *global!=8 || *local!=8 ||
       count || wait || event || test_ilu_batch_first!=(tail?64:0) ||
       test_ilu_batch_end!=(tail?65:64)) return CL_INVALID_VALUE;
    ++test_ilu_batch_calls;
    return CL_SUCCESS;
}
static int test_ilu_hybrid_plan(void)
{
    lis_opencl_tri t={0};
    int offsets[]={0,1,3,20,24,27,28,44,45};
    size_t local=0;
    t.offset=offsets;t.levels=8;t.batch_local=8;
    if(lis_opencl_ilu_batch_end(&t,0,&local)!=2 || local!=2 ||
       lis_opencl_ilu_batch_end(&t,2,&local)!=2 ||
       lis_opencl_ilu_batch_end(&t,3,&local)!=6 || local!=4 ||
       lis_opencl_ilu_batch_end(&t,6,&local)!=6 ||
       lis_opencl_ilu_batch_end(&t,7,&local)!=7) return 0;
    return 1;
}

static int test_ilu_adaptive_modes(void)
{
    lis_opencl_ilu p={0};
    int offsets[]={0,2,4,12,16,20};
    int k;
    p.cooperative=(cl_kernel)(uintptr_t)1;p.cooperative_local=8;
    for(k=0;k<2;++k) {
        p.tri[k].offset=offsets;p.tri[k].levels=5;
        p.tri[k].batch_offset=(cl_mem)(uintptr_t)1;
        p.tri[k].coeff_bytes=20*8*sizeof(double);
        p.hybrid_local[k]=4;p.full_local[k]=8;
    }
    if(!lis_opencl_ilu_has_cooperative(&p,20)) return 0;
    for(k=0;k<4;++k) {
        lis_opencl_ilu_select_mode(&p,k);
        if(p.cooperative_enabled!=(k==3) || p.tri[0].batch_hybrid!=(k>=2) ||
           p.tri[0].batch_local!=(size_t)(k==0?0:k==1?8:4)) return 0;
    }
    p.cooperative_local=1;
    if(lis_opencl_ilu_has_cooperative(&p,20)) return 0;
    p.cooperative_local=8;p.tri[0].coeff_bytes=p.tri[1].coeff_bytes=20*sizeof(double);
    if(lis_opencl_ilu_has_cooperative(&p,20)) return 0;
    return lis_opencl_ilu_cpu_choice(1,2.1) && !lis_opencl_ilu_cpu_choice(1,2) &&
        !lis_opencl_ilu_cpu_choice(0,3) && !lis_opencl_ilu_cpu_choice(NAN,3) &&
        !lis_opencl_ilu_cpu_choice(1,INFINITY) && lis_opencl_tune_key_mode("structure")==2 &&
        lis_opencl_tune_key_mode("1")==1 && !lis_opencl_tune_key_mode("0") && !lis_opencl_tune_key_mode(NULL);
}

static int test_ilu_batch_dispatch(void)
{
    lis_opencl_state s={0};
    int offsets[66],i,k;
    cl_mem m=(cl_mem)(uintptr_t)1;
    s.ilu.ready=1;s.ilu.n=520;s.queue=(cl_command_queue)(uintptr_t)1;
    s.ilu.level=s.ilu.batch=(cl_kernel)(uintptr_t)1;s.ilu.diag=m;
    for(i=0;i<66;++i) offsets[i]=8*i;
    for(k=0;k<2;++k) {
        lis_opencl_tri *t=&s.ilu.tri[k];
        t->levels=65;t->offset=offsets;t->batch_local=8;t->batch_offset=m;
        t->ptr=t->idx=t->val=t->order=t->scale=m;
    }
    s.cl.clSetKernelArg=test_ilu_batch_arg;
    s.cl.clEnqueueNDRangeKernel=test_ilu_batch_enqueue;
    test_ilu_batch_calls=0;
    if(!lis_opencl_ilu_apply_direct(&s,520,m,m) || test_ilu_batch_calls!=4 ||
       s.ilu.direct_batch_launches!=4 || s.ilu.direct_batched_levels!=130 ||
       s.ilu.direct_applies!=1 || s.ilu.direct_level_launches) return 0;
    /* Command-buffer policy takes precedence even with batch resources. */
    s.ilu.cmd_policy=1;s.cl.clSetKernelArg=test_ilu_set_arg;
    s.cl.clEnqueueNDRangeKernel=test_ilu_direct_enqueue;
    test_ilu_direct_calls=0;
    if(!lis_opencl_ilu_apply_direct(&s,520,m,m) || test_ilu_direct_calls!=130 ||
       s.ilu.direct_level_launches!=130 || s.ilu.direct_batch_launches!=4 ||
       s.ilu.direct_applies!=2) return 0;
    return 1;
}

static int test_command_policy(void)
{
    lis_opencl_state s={0};
    size_t global=8;
    cl_kernel k=(cl_kernel)(uintptr_t)1;
    test_cmd_records=test_cmd_releases=test_cmd_waits=0;
    s.amg.cmd=(lis_cl_command_buffer)(uintptr_t)1;
    s.amg.cmd_recording=1;s.amg.cmd_api.ndrange=test_record_ndrange;
    if(lis_opencl_amg_enqueue(&s,k,&global,NULL)!=CL_SUCCESS ||
       lis_opencl_amg_enqueue(&s,k,&global,NULL)!=CL_SUCCESS ||
       lis_opencl_amg_enqueue(&s,k,&global,NULL)!=CL_SUCCESS ||
       test_cmd_records!=3 || s.amg.cmd_kernels!=3 || s.amg.cmd_last!=3) return 0;
    s.amg.cmd_event=(cl_event)(uintptr_t)1;
    s.cl.clGetEventInfo=test_cmd_get_event;s.cl.clReleaseEvent=test_cmd_release_event;
    s.cl.clWaitForEvents=test_cmd_wait_event;
    test_cmd_status=CL_RUNNING;
    if(lis_opencl_amg_event(&s,0)!=2 || test_cmd_releases || test_cmd_waits) return 0;
    test_cmd_status=-1;
    if(lis_opencl_amg_event(&s,0)!=0 || test_cmd_releases) return 0;
    test_cmd_status=CL_SUBMITTED;
    if(lis_opencl_amg_event(&s,1)!=1 || test_cmd_waits!=1 || test_cmd_releases!=1 ||
       s.amg.cmd_event) return 0;
    if(lis_opencl_amg_event(&s,0)!=1 || test_cmd_releases!=1) return 0;
    return 1;
}

/* Inject a rejected replay without submitting any work. The original
 * device vectors must still be usable by the ordinary queue path. */
static cl_int CL_API_CALL test_reject_command(cl_uint n,cl_command_queue *q,
    lis_cl_command_buffer cmd,cl_uint ne,const cl_event *wait,cl_event *event)
{
    (void)n;(void)q;(void)cmd;(void)ne;(void)wait;
    if(event) *event=NULL;
    return CL_INVALID_OPERATION;
}

static int test_amg_command_buffer(lis_opencl_state *s)
{
    const int ptr[]={0,1,2},idx[]={0,1},agg[]={0,0},pivot[]={0};
    const double val[]={2,3},prolong[]={1,1},lu[]={5};
    double b[2][2]={{2,6},{-4,9}},ref[2],got[2],corr;
    lis_opencl_mfamg_view v={0};
    cl_mem db[2]={NULL,NULL},dx[2]={NULL,NULL};
    cl_int err;
    int i,j,ok=0;
    const char *policy=getenv("LIS_OPENCL_MFAMG_COARSE");
    if(policy && !strcmp(policy,"cpu")) return 1;
    v.nlevels=2;v.smooth_steps=1;v.coarse_lu=lu;v.coarse_pivots=pivot;
    v.level[0].n=2;v.level[0].nc=1;v.level[0].nnz=2;
    v.level[0].ptr=ptr;v.level[0].idx=idx;v.level[0].val=val;
    v.level[0].diagonal=val;v.level[0].aggregate=agg;v.level[0].prolong=prolong;
    v.level[0].omega=0.6;v.level[1].n=1;
    if(!lis_opencl_amg_setup(s,&v)) goto done;
    s->amg.cmd_policy=1;
    for(i=0;i<2;++i) {
        db[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                                   sizeof(b[i]),b[i],&err);
        if(err!=CL_SUCCESS || !db[i]) goto done;
        dx[i]=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(b[i]),NULL,&err);
        if(err!=CL_SUCCESS || !dx[i]) goto done;
    }
    for(i=0;i<3;++i) {
        j=i%2;
        ref[0]=0.6*b[j][0]/val[0];ref[1]=0.6*b[j][1]/val[1];
        corr=(b[j][0]-val[0]*ref[0]+b[j][1]-val[1]*ref[1])/lu[0];
        ref[0]+=corr;ref[1]+=corr;
        ref[0]+=0.6*(b[j][0]-val[0]*ref[0])/val[0];
        ref[1]+=0.6*(b[j][1]-val[1]*ref[1])/val[1];
        if(i==2 && s->amg.cmd) s->amg.cmd_api.enqueue=test_reject_command;
        if(!lis_opencl_amg_apply(s,2,db[j],dx[j]) ||
           !lis_opencl_amg_coarse_ok(s) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx[j],CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,2)) goto done;
        if(i<2 && s->amg.cmd_records &&
           (s->amg.cmd_records!=1 || s->amg.cmd_replays!=(size_t)(i+1) ||
            s->amg.cmd_kernels!=7 || s->amg.cmd_fallbacks)) goto done;
    }
    if(s->amg.coarse_gpu_calls!=3 || s->amg.coarse_cpu_calls ||
       s->amg.cmd_fallbacks!=1 || s->amg.cmd) goto done;
    if(s->amg.cmd_records) {
        if(s->amg.cmd_replays!=2) goto done;
        puts("PASS: actual MFAMG command-buffer replay and injected enqueue fallback");
    } else puts("SKIP: command-buffer 1.0 unavailable; direct MFAMG fallback verified");
    ok=1;
done:
    if(s->queue) s->cl.clFinish(s->queue);
    lis_opencl_amg_destroy(s);
    for(i=0;i<2;++i) {
        if(db[i]) s->cl.clReleaseMemObject(db[i]);
        if(dx[i]) s->cl.clReleaseMemObject(dx[i]);
    }
    return ok;
}

static cl_uint mock_auto_cu,mock_auto_mhz;
static cl_device_info mock_auto_fail;
static cl_int CL_API_CALL test_auto_weight_info(cl_device_id dev,cl_device_info key,
    size_t bytes,void *out,size_t *actual)
{
    cl_uint v;
    if(!dev || key==mock_auto_fail || bytes<sizeof(v) || !out)return CL_INVALID_VALUE;
    if(key==CL_DEVICE_MAX_COMPUTE_UNITS)v=mock_auto_cu;
    else if(key==CL_DEVICE_MAX_CLOCK_FREQUENCY)v=mock_auto_mhz;
    else return CL_INVALID_VALUE;
    memcpy(out,&v,sizeof(v));if(actual)*actual=sizeof(v);
    return CL_SUCCESS;
}

static int test_recycle_multi(lis_opencl_state *s)
{
    enum { N=4 };
    const int ptr[]={0,1,2,3,4},idx[]={0,1,2,3};
    const double a[]={1,2,3,4},b[]={1,1,1,1},initial[]={0,0,0,0};
    const double want[]={1,0.5,1.0/3,0.25};
    double x[N],zc[N]={99,99,99,99},cc[N]={99,99,99,99};
    double *zp[]={zc},*cp[]={cc},res;
    lis_opencl_multi multi={0};
    lis_opencl_multi_adapter adapter={0};
    lis_opencl_recycle_export snap={0};
    lis_cl_api cl={0};
    int i,it,updates,have_two=0,ok=0;
    adapter.multi=&multi;adapter.n=N;adapter.nnz=N;adapter.ptr=ptr;
    adapter.idx=idx;adapter.val=a;adapter.selection="0,999999999";
    snap.capacity=1;snap.zu=zp;snap.c=cp;
    snap.op.ctx=&adapter;snap.op.multiply=lis_opencl_multi_multiply;
    memcpy(x,initial,sizeof(x));it=-1;updates=-1;res=99;
    if(lis_opencl_gmres_trial_recycle_export(s,N,N,ptr,idx,a,b,b,NULL,x,0.5,1e-12,
        150,3,&it,&res,0,NULL,1,test_recycle_choose_first,&updates,&snap) ||
       memcmp(x,initial,sizeof(x)) || it!=-1 || updates!=-1 || res!=99 || snap.count!=0)goto done;
    for(i=0;i<N;++i)if(zc[i]!=99 || cc[i]!=99)goto done;
    lis_opencl_multi_destroy(&multi);
    if(lis_cl_load(&cl)) {
        have_two=lis_opencl_select_gpu_ordinal(&cl,1).device!=NULL;
        lis_cl_unload(&cl);
    }
    if(!have_two) {
        puts("SKIP: FP64 multi-device recycle success needs a second eligible device");
        ok=1;goto done;
    }
    adapter.selection="0,1";
    if(!lis_opencl_gmres_trial_recycle_export(s,N,N,ptr,idx,a,b,b,NULL,x,0.5,1e-12,
        150,3,&it,&res,0,NULL,1,test_recycle_choose_first,&updates,&snap) ||
       updates<1 || it<=3 || res>1e-12 || snap.count!=1 || multi.count!=2)goto done;
    for(i=0;i<N;++i)if(!(fabs(x[i]-want[i])<=2e-12/a[i]+16*DBL_EPSILON*fabs(want[i])))goto done;
    puts("PASS: actual multi-device FP64 augmented recycle trial");
    ok=1;
done:
    lis_opencl_multi_adapter_drop(&adapter);lis_opencl_multi_destroy(&multi);
    return ok;
}


static int test_multi_policy(void)
{
    long ord[LIS_OPENCL_MULTI_LIMIT];
    int n,c,k,lo,hi;
    {
        lis_opencl_state mock={0};
        mock.device=(cl_device_id)(uintptr_t)1;
        mock.cl.clGetDeviceInfo=test_auto_weight_info;
        mock_auto_cu=64;mock_auto_mhz=1500;mock_auto_fail=0;
        if(lis_opencl_multi_auto_weight(&mock)!=96000u)return 0;
        mock_auto_cu=UINT_MAX;mock_auto_mhz=UINT_MAX;
        if(lis_opencl_multi_auto_weight(&mock)!=1000000u)return 0;
        mock_auto_fail=CL_DEVICE_MAX_CLOCK_FREQUENCY;
        if(lis_opencl_multi_auto_weight(&mock))return 0;
        mock_auto_fail=0;mock_auto_cu=0;
        if(lis_opencl_multi_auto_weight(&mock))return 0;
    }
    if(lis_opencl_multi_parse("0,2,1",ord)!=3 || ord[0]!=0 || ord[1]!=2 || ord[2]!=1 ||
       lis_opencl_multi_parse("0,0",ord) || lis_opencl_multi_parse("0,",ord) ||
       lis_opencl_multi_parse("-1,2",ord) || lis_opencl_multi_parse("0",ord)) return 0;
    for(n=2;n<128;++n) for(c=2;c<=n && c<=16;++c) {
        lo=0;
        for(k=0;k<c;++k) {
            hi=lis_opencl_multi_boundary(n,c,k+1);
            if(lis_opencl_multi_boundary(n,c,k)!=lo || hi<=lo ||
               hi-lo<n/c || hi-lo>n/c+1) return 0;
            lo=hi;
        }
        if(lo!=n) return 0;
    }
    {
        const int ptr[]={0,0,0,1,1},idx[]={2};
        const double val[]={1},x[]={1,2,3,4};
        double y[]={-99,-99,-99,-99};
        lis_opencl_multi p={0};
        if(lis_opencl_multi_spmv(&p,4,1,ptr,idx,val,x,y,"0,1") ||
           p.disabled || p.device || p.count ||
           y[0]!=-99 || y[1]!=-99 || y[2]!=-99 || y[3]!=-99) return 0;
    }
    {
        const int ptr[]={0,1,2,10,11,12,20};
        const int huge[]={0,1,INT_MAX-1,INT_MAX};
        const int empty[]={0,0,0,1,1};
        unsigned w[2];int b[3];
        if(!lis_opencl_partition_weights("1,1",2,w) ||
           !lis_opencl_partition_nnz(6,20,ptr,2,w,b) || b[0]!=0 || b[1]!=3 || b[2]!=6 ||
           !lis_opencl_partition_weights("3,1",2,w) ||
           !lis_opencl_partition_nnz(6,20,ptr,2,w,b) || b[1]!=5 ||
           !lis_opencl_partition_weights("1000000,1000000",2,w) ||
           !lis_opencl_partition_nnz(3,INT_MAX,huge,2,w,b) ||
           b[1]<1 || b[1]>2 ||
           lis_opencl_partition_nnz(4,1,empty,2,w,b) ||
           lis_opencl_partition_weights("0,1",2,w) ||
           lis_opencl_partition_weights("1,2,3",2,w) ||
           lis_opencl_partition_weights("1,1000001",2,w) ||
           lis_opencl_partition_weights("1,",2,w) ||
           lis_opencl_partition_weights("1, 2",2,w) ||
           lis_opencl_partition_weights("+1,2",2,w) ||
           lis_opencl_partition_weights("1,2",0,w) ||
           lis_opencl_partition_weights("1,2",17,w) ||
           lis_opencl_partition_weights("1,2",2,NULL) ||
           lis_opencl_partition_nnz(6,20,NULL,2,w,b))return 0;
        /* Tie at 5 nonzeros chooses the lower row boundary (4 vs 6). */
        {const int tie[]={0,4,6,10};unsigned eq[]={1,1};
         if(!lis_opencl_partition_nnz(3,10,tie,2,eq,b) || b[1]!=1)return 0;}
        puts("PASS: shared FP64/FP32 weighted nonzero partition policy");
    }
    return lis_opencl_multi_boundary(INT_MAX,16,16)==INT_MAX;
}

/* Pure host regression at the real multi-device publication boundary. */
static int test_multi_publish(void)
{
    lis_opencl_state device[2]={{0}};
    lis_opencl_multi p={0};
    const int bounds[]={0,2,3};
    double a[]={1.,-0.},b[]={3.},y[]={-99.,-99.,-99.};
    const double bad[]={NAN,INFINITY,-INFINITY};
    size_t i;
    p.count=2;p.device=device;
    device[0].result=a;device[0].sizes[4]=sizeof(a);
    device[1].result=b;device[1].sizes[4]=sizeof(b);
    for(i=0;i<sizeof(bad)/sizeof(bad[0]);++i) {
        b[0]=bad[i];
        if(lis_opencl_multi_publish(&p,bounds,y) ||
           y[0]!=-99. || y[1]!=-99. || y[2]!=-99.)return 0;
    }
    b[0]=3.;a[0]=NAN;
    if(lis_opencl_multi_publish(&p,bounds,y) ||
       y[0]!=-99. || y[1]!=-99. || y[2]!=-99.)return 0;
    a[0]=1.;
    return lis_opencl_multi_publish(&p,bounds,y) &&
        y[0]==1. && y[1]==0. && signbit(y[1]) && y[2]==3.;
}

static int test_multi_runtime(int require_two)
{
    const int ptr[]={0,2,4,6,8,10},idx[]={0,4,1,3,2,0,3,1,4,2};
    double val[]={4,-1,3,2,2,-1,5,1,6,-3};
    double x[]={1,2,3,4,5},y[]={-99,-99,-99,-99,-99},ref[5];
    lis_opencl_multi p={0};
    lis_cl_api cl={0};
    int i,j,have_two=0,ok=0;
    for(i=0;i<5;++i) {
        ref[i]=0;
        for(j=ptr[i];j<ptr[i+1];++j) ref[i]+=val[j]*x[idx[j]];
    }
    if(lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,x,y,"0,999999999") ||
       !p.disabled) goto done;
    for(i=0;i<5;++i) if(y[i]!=-99) goto done;
    lis_opencl_multi_destroy(&p);
    if(lis_cl_load(&cl)) {
        have_two=lis_opencl_select_gpu_ordinal(&cl,1).device!=NULL;
        lis_cl_unload(&cl);
    }
    if(!have_two) {
        puts("SKIP: second compatible device absent; multi-device failure leaves output unchanged");
        ok=!require_two;goto done;
    }
    { const int empty_slice[]={0,0,0,10,10,10};
      if(lis_opencl_multi_spmv(&p,5,10,empty_slice,idx,val,x,y,"0,1") ||
         p.disabled || p.device || p.count)goto done;
      for(i=0;i<5;++i)if(y[i]!=-99)goto done;
    }
    if(!lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,x,y,"0,1") || !matches(y,ref,5)) goto done;
    if(!lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,x,y,"0,1") || !matches(y,ref,5) ||
       p.device[0].matrix_uploads!=3 || p.device[1].matrix_uploads!=3) goto done;
    if(getenv("LIS_OPENCL_FP64_MULTI_WEIGHTS") &&
       !strcmp(getenv("LIS_OPENCL_FP64_MULTI_WEIGHTS"),"3,1")){
        if(!p.weighted || p.weights[0]!=3 || p.weights[1]!=1 ||
           p.device[0].sizes[4]!=4*sizeof(double) ||
           p.device[1].sizes[4]!=sizeof(double))goto done;
        puts("PASS: actual weighted two-device FP64 CSR split 8/2 nnz");
    }
    puts("PASS: actual two-device CSR row partition and matrix reuse");
    /* A finite matrix and input can still overflow on the last slice.
     * Both separate and aliased output must remain untouched. */
    {
        double alias[5];
        const double sentinel[]={-99.,-99.,-99.,-99.,-99.};
        memcpy(alias,x,sizeof(alias));
        if(!lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,alias,alias,"0,1") ||
           !matches(alias,ref,5))goto done;
        val[8]=DBL_MAX;
        memcpy(y,sentinel,sizeof(y));
        if(lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,x,y,"0,1") ||
           !p.disabled || p.device || p.count || memcmp(y,sentinel,sizeof(y)))goto done;
        if(lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,x,y,"0,1") ||
           memcmp(y,sentinel,sizeof(y)))goto done;
        lis_opencl_multi_destroy(&p);
        memcpy(alias,x,sizeof(alias));
        if(lis_opencl_multi_spmv(&p,5,10,ptr,idx,val,alias,alias,"0,1") ||
           !p.disabled || p.device || p.count || memcmp(alias,x,sizeof(alias)))goto done;
    }
    puts("PASS: FP64 multi-device nonfinite output rejected atomically (including alias)");
    ok=1;
done:
    lis_opencl_multi_destroy(&p);
    return ok;
}

/* Deterministic host-time accounting, including disabled and invalid clocks. */
static int test_profile_accounting(void)
{
    lis_opencl_profile p={0};
    lis_opencl_profile_add(&p,LIS_CL_PROF_TRIAL,1,3);
    if(p.seconds[LIS_CL_PROF_TRIAL]!=0 || p.invalid[LIS_CL_PROF_TRIAL]) return 0;
    if(lis_opencl_profile_now(&p)!=-1.0) return 0;
    p.enabled=1;
    lis_opencl_profile_add(&p,LIS_CL_PROF_TRIAL,1,3);
    lis_opencl_profile_add(&p,LIS_CL_PROF_TRIAL,4,4.5);
    lis_opencl_profile_add(&p,LIS_CL_PROF_TUNE,4,4.25);
    lis_opencl_profile_add(&p,LIS_CL_PROF_CONTEXT,3,2);
    lis_opencl_profile_add(&p,LIS_CL_PROF_CERTIFY,-1,2);
    lis_opencl_profile_add(&p,LIS_CL_PROF_BUFFERS,NAN,2);
    return p.seconds[LIS_CL_PROF_TRIAL]==2.5 && p.seconds[LIS_CL_PROF_TUNE]==0.25 &&
        !p.invalid[LIS_CL_PROF_TRIAL] && p.invalid[LIS_CL_PROF_CONTEXT] &&
        p.invalid[LIS_CL_PROF_CERTIFY] && p.invalid[LIS_CL_PROF_BUFFERS];
}

#ifdef LIS_CL_CONTEXT_CACHE
static int mock_cache_context_releases,mock_cache_program_releases,mock_cache_mem_releases;
static cl_int CL_API_CALL mock_cache_release_mem(cl_mem m)
{ if(m) ++mock_cache_mem_releases;return CL_SUCCESS; }
static cl_int CL_API_CALL mock_cache_release_context(cl_context c)
{ if(c) ++mock_cache_context_releases;return CL_SUCCESS; }
static cl_int CL_API_CALL mock_cache_release_program(cl_program p)
{ if(p) ++mock_cache_program_releases;return CL_SUCCESS; }
static int mock_recycle_releases;
static cl_int CL_API_CALL mock_recycle_release(cl_mem m)
{ if(m)++mock_recycle_releases;return CL_SUCCESS; }
static int test_recycle_idle_budget(void)
{
    lis_opencl_state a={0},b={0};int ok=0;
    lis_opencl_cache_clear();mock_recycle_releases=0;
    a.context=(cl_context)(uintptr_t)1;a.program=(cl_program)(uintptr_t)2;
    a.device=(cl_device_id)(uintptr_t)3;a.api_version=a.c_version=120;
    a.cl.clReleaseContext=mock_cache_release_context;
    a.cl.clReleaseProgram=mock_cache_release_program;
    a.cl.clReleaseMemObject=mock_recycle_release;
    a.profile.accepted=1;
    a.recycle.n=4;a.recycle.count=1;a.recycle.companion=1;
    a.recycle.bytes=4;a.recycle.key=malloc(4);
    if(!a.recycle.key)goto done;
    a.recycle.c[0]=(cl_mem)(uintptr_t)4;a.recycle.z[0]=(cl_mem)(uintptr_t)5;
    a.recycle.w[0]=(cl_mem)(uintptr_t)6;
    lis_opencl_cache_put_impl(&a,1,0);
    if(a.recycle.key || lis_opencl_idle.recycle.count!=1 || mock_recycle_releases)goto done;
    b.device=a.device;b.api_version=b.c_version=120;
    if(!lis_opencl_cache_take_impl(&b,1) || !b.recycle.key || lis_opencl_idle.recycle.key)goto done;
    b.profile.accepted=1;
    /* Simulate an oversized accounting value, not an actual allocation. */
    b.recycle.bytes=128u*1024u*1024u;
    lis_opencl_cache_put_impl(&b,1,0);
    if(b.recycle.key || lis_opencl_idle.recycle.key || mock_recycle_releases!=3)goto done;
    ok=1;
done:
    a.profile.accepted=b.profile.accepted=0;
    lis_opencl_state_destroy(&a);lis_opencl_state_destroy(&b);lis_opencl_cache_clear();
    return ok;
}
/* Exact decision ownership, rejection, and the shared idle payload cap.
 * Accounted sizes are synthetic; no large allocation or device required. */
static int test_precon_decision_idle(void)
{
    int pass,ok=1;
    for(pass=0;pass<7;++pass){
        lis_opencl_state a={0},b={0};unsigned char *key;
        lis_opencl_cache_clear();
        a.context=(cl_context)(uintptr_t)1;a.program=(cl_program)(uintptr_t)2;
        a.device=(cl_device_id)(uintptr_t)3;a.api_version=a.c_version=120;
        a.cl.clReleaseContext=mock_cache_release_context;
        a.cl.clReleaseProgram=mock_cache_release_program;
        a.profile.accepted=1;
        key=malloc(8);if(!key){a.profile.accepted=0;lis_opencl_state_destroy(&a);return 0;}
        memset(key,42,8);a.precon_choice.key=key;a.precon_choice.bytes=8;
        a.precon_choice.ready=a.precon_choice.certified=1;a.precon_choice.iterations=3;
        if(pass==1)a.precon_choice.certified=0;
        if(pass==2)a.isai_cache.bytes=128u*1024u*1024u-4;
        if(pass==3)a.precon_choice.age=8;
        if(pass==4)a.precon_choice.bytes=LIS_OPENCL_PRECON_KEY_MAX+1u;
        if(pass==6){a.tune_cached=1;for(int i=0;i<3;++i){
            a.shadow[i]=malloc(4);if(!a.shadow[i]){ok=0;break;}
            a.valid[i]=1;a.sizes[i]=4;
        }a.isai_cache.bytes=128u*1024u*1024u-16;}
        if(ok){
            lis_opencl_cache_put_policy(&a,1,pass==6?1:0,pass==5?"tns":"tns-cache");
            if(a.precon_choice.key || !lis_opencl_idle.context ||
               (!!lis_opencl_idle.precon_choice.key!=(pass==0)))ok=0;
            if(pass==6 && !lis_opencl_idle.tune.valid)ok=0;
            b.device=a.device;b.api_version=b.c_version=120;
            if(!lis_opencl_cache_take_impl(&b,1) || lis_opencl_idle.precon_choice.key ||
               (!!b.precon_choice.key!=(pass==0)))ok=0;
            if(pass==0 && (b.precon_choice.key!=key || b.precon_choice.key[0]!=42))ok=0;
        }
        a.profile.accepted=b.profile.accepted=0;
        lis_opencl_state_destroy(&a);lis_opencl_state_destroy(&b);lis_opencl_cache_clear();
        if(!ok)return 0;
    }
    return 1;
}
static int test_context_cache(void)
{
    lis_opencl_state a={0},b={0},c={0};
    int i,ok=0;
    lis_opencl_cache_clear();
    mock_cache_context_releases=mock_cache_program_releases=mock_cache_mem_releases=0;
    a.context=(cl_context)(uintptr_t)1;a.program=(cl_program)(uintptr_t)2;
    a.optional_program=(cl_program)(uintptr_t)3;a.device=(cl_device_id)(uintptr_t)4;
    a.api_version=200;a.c_version=200;
    a.cl.clReleaseContext=mock_cache_release_context;a.cl.clReleaseProgram=mock_cache_release_program;
    a.cl.clReleaseMemObject=mock_cache_release_mem;
    a.tune_cached=1;a.tune_cached_mode=3;a.tune_cached_fused=1;
    for(i=0;i<3;++i) {
        a.shadow[i]=malloc(4);if(!a.shadow[i]) goto done;
        memset(a.shadow[i],i,4);a.sizes[i]=4;a.valid[i]=1;
    }
    lis_opencl_cache_put_impl(&a,1,1);
    if(!a.context || lis_opencl_idle.context) goto done; /* rejected never stored */
    /* A rejected trial cannot publish even a pre-existing SELL cache. */
    a.sell_cache.bytes=64;
    for(i=0;i<4;++i)a.sell_cache.buffers[i]=(cl_mem)(uintptr_t)(10+i);
    a.sell_cache.key[0]=malloc(4);
    if(!a.sell_cache.key[0])goto done;
    lis_opencl_cache_put_impl(&a,1,1);
    if(!a.sell_cache.key[0] || lis_opencl_idle.context)goto done;
    a.profile.accepted=1;
    if(!lis_opencl_cache_lock())goto done;
    lis_opencl_cache_put_impl(&a,1,1);
    lis_opencl_cache_unlock();
    if(!a.context || !a.sell_cache.key[0] || lis_opencl_idle.context || mock_cache_mem_releases)goto done;
    lis_opencl_cache_put_impl(&a,1,1);
    if(a.context || a.program || a.shadow[0] || !lis_opencl_idle.context) goto done;
    b.device=(cl_device_id)(uintptr_t)5;b.api_version=200;b.c_version=200;
    if(lis_opencl_cache_take_impl(&b,1) || !lis_opencl_idle.context ||
       !lis_opencl_idle.sell.key[0]) goto done; /* foreign device cannot take SELL */
    b.device=a.device;b.api_version=300;b.c_version=200;
    if(lis_opencl_cache_take_impl(&b,1) || !lis_opencl_idle.context) goto done;
    b.api_version=200;
    if(!lis_opencl_cache_lock())goto done;
    i=lis_opencl_cache_take_impl(&b,1);
    lis_opencl_cache_unlock();
    if(i || b.context || !lis_opencl_idle.context || mock_cache_mem_releases)goto done;
    if(!lis_opencl_cache_take_impl(&b,1) || !b.context || !b.optional_program || lis_opencl_idle.context) goto done;
    if(a.sell_cache.key[0] || a.sell_cache.buffers[0] || !b.sell_cache.key[0] ||
       b.sell_cache.bytes!=64 || mock_cache_mem_releases)goto done;
    /* Synthetic accounting only: SELL must be dropped, not the existing
     * exact tuning snapshot, when the combined idle budget is exceeded. */
    b.sell_cache.bytes=128u*1024u*1024u;
    for(i=0;i<3;++i) {
        b.shadow[i]=malloc(4);if(!b.shadow[i]) goto done;
        memset(b.shadow[i],i,4);b.sizes[i]=4;b.valid[i]=1;
    }
    if(!lis_opencl_tune_snapshot_match(&b,1,1) || lis_opencl_tune_snapshot_match(&b,0,1)) goto done;
    b.shadow[1][0]^=1;
    if(lis_opencl_tune_snapshot_match(&b,1,1)) goto done;
    b.shadow[1][0]^=1;b.subgroup_policy=1;
    if(lis_opencl_tune_snapshot_match(&b,1,1)) goto done;
    b.subgroup_policy=0;
    if(!lis_opencl_tune_snapshot_match(&b,1,1)) goto done;
    b.shadow[2][0]^=1;
    if(lis_opencl_tune_snapshot_match(&b,1,1) || lis_opencl_tune_snapshot_match(&b,1,2)) goto done;
    b.profile.accepted=1;b.tune_cached=1;b.tune_cached_mode=3;b.tune_cached_fused=1;
    lis_opencl_cache_put_impl(&b,1,2);
    if(b.shadow[0] || b.shadow[1] || !b.shadow[2] || lis_opencl_idle.tune.shadow[2]) goto done;
    c.device=b.device;c.api_version=b.api_version;c.c_version=b.c_version;
    if(!lis_opencl_cache_take_impl(&c,1) || c.sell_cache.bytes || c.sell_cache.key[0] ||
       mock_cache_mem_releases!=4) goto done;
    for(i=0;i<3;++i) {
        c.shadow[i]=malloc(4);if(!c.shadow[i]) goto done;
        memset(c.shadow[i],i,4);c.sizes[i]=4;c.valid[i]=1;
    }
    c.shadow[2][0]^=2;
    if(!lis_opencl_tune_snapshot_match(&c,1,2) || lis_opencl_tune_snapshot_match(&c,1,1) ||
       lis_opencl_tune_snapshot_match(&c,0,2)) goto done;
    c.shadow[0][0]^=1;
    if(lis_opencl_tune_snapshot_match(&c,1,2)) goto done;
    c.shadow[0][0]^=1;c.sizes[2]=8;
    if(lis_opencl_tune_snapshot_match(&c,1,2)) goto done;
    c.sizes[2]=4;c.subgroup_policy=1;
    if(lis_opencl_tune_snapshot_match(&c,1,2)) goto done;
    /* Exact SELL choice key is disjoint from legacy tuning modes;
     * wrong device/runtime or unaccepted attempt cannot publish it. */
    c.subgroup_policy=0;c.spmv_policy=5;c.sell_tune_done=c.sell_tune_valid=1;
    c.sell_tune_mode=4;c.sell_tune_c=16;c.sell_tune_sigma=64;
    c.sell_tune_explicit=1;c.sell_tune_requested_c=16;c.sell_tune_requested_sigma=64;
    c.sell_tune_uploads=c.matrix_uploads;c.profile.accepted=0;
    lis_opencl_cache_put_impl(&c,1,3);
    if(!c.context || lis_opencl_idle.context)goto done;
    c.profile.accepted=1;
    lis_opencl_cache_put_impl(&c,1,3);
    if(c.context || !lis_opencl_idle.tune.valid || lis_opencl_idle.tune.key_mode!=3 ||
       lis_opencl_idle.tune.mode!=4 || lis_opencl_idle.tune.sell_c!=16 ||
       lis_opencl_idle.tune.sell_sigma!=64 || !lis_opencl_idle.tune.shadow[2])goto done;
    b.device=(cl_device_id)(uintptr_t)5;b.api_version=c.api_version;b.c_version=c.c_version;
    if(lis_opencl_cache_take_impl(&b,1) || !lis_opencl_idle.context)goto done;
    b.device=c.device;b.api_version=c.api_version+1;
    if(lis_opencl_cache_take_impl(&b,1) || !lis_opencl_idle.context)goto done;
    lis_opencl_cache_clear();
    if(mock_cache_context_releases!=1 || mock_cache_program_releases!=2 || mock_cache_mem_releases!=4) goto done;
    ok=1;
done:
    /* The mock never manufactures a dynamic-library handle. */
    a.profile.accepted=b.profile.accepted=c.profile.accepted=0;
    lis_opencl_state_destroy(&a);lis_opencl_state_destroy(&b);lis_opencl_state_destroy(&c);lis_opencl_cache_clear();
    return ok;
}

/* Synthetic accounting: no large allocation or OpenCL runtime required.
 * Both inverse types share the idle budget with tuning and SELL. */
static int test_idle_cache_budget(void)
{
    const size_t mib=1024u*1024u;
    int mode;
    for(mode=0;mode<3;++mode){
        lis_opencl_state s={0};
        lis_opencl_isai_cache *inverse=mode==1?&s.fsai_cache:&s.isai_cache;
        lis_opencl_isai_cache *retained=mode==1?&lis_opencl_idle.fsai:&lis_opencl_idle.isai;
        int i,ok=0;
        lis_opencl_cache_clear();
        mock_cache_context_releases=mock_cache_program_releases=mock_cache_mem_releases=0;
        s.context=(cl_context)(uintptr_t)1;s.program=(cl_program)(uintptr_t)2;
        s.cl.clReleaseContext=mock_cache_release_context;
        s.cl.clReleaseProgram=mock_cache_release_program;
        s.cl.clReleaseMemObject=mock_cache_release_mem;
        s.profile.accepted=1;s.tune_cached=1;
        for(i=0;i<3;++i){
            s.shadow[i]=malloc(4);if(!s.shadow[i])goto done;
            memset(s.shadow[i],i,4);s.sizes[i]=4;s.valid[i]=1;
        }
        inverse->key=malloc(4);s.sell_cache.key[0]=malloc(4);s.recycle.key=malloc(4);
        if(!inverse->key || !s.sell_cache.key[0] || !s.recycle.key)goto done;
        s.recycle.n=4;s.recycle.count=1;
        s.recycle.bytes=mode==0?64*mib-8*sizeof(double):mode==2?SIZE_MAX:32;
        s.recycle.c[0]=(cl_mem)(uintptr_t)12;s.recycle.z[0]=(cl_mem)(uintptr_t)13;
        inverse->bytes=mode==2?SIZE_MAX:32;
        inverse->payload[0]=64*mib-32;
        inverse->csr[0][0]=(cl_mem)(uintptr_t)10;
        /* In mode one SELL would exactly fit without the adaptive decision key. */
        s.sell_cache.bytes=mode==1?64*mib-32-8*sizeof(double)-12:64*mib;
        s.sell_cache.buffers[0]=(cl_mem)(uintptr_t)11;
        s.precon_choice.key=malloc(8);if(!s.precon_choice.key)goto done;
        s.precon_choice.bytes=8;s.precon_choice.ready=s.precon_choice.certified=1;
        s.precon_choice.iterations=3;
        lis_opencl_cache_put_policy(&s,1,1,"multi-cache");
        if(s.context || !lis_opencl_idle.context ||
           lis_opencl_idle.tune.valid!=(mode!=0) ||
           (!!lis_opencl_idle.precon_choice.key!=(mode!=0)) ||
           mock_cache_mem_releases!=(mode==2?3:1))goto done;
        if(mode==2){
            /* Overflow-sized inverse and recycle are discarded; SELL still fits. */
            if(retained->key || retained->bytes || lis_opencl_idle.recycle.key ||
               !lis_opencl_idle.sell.key[0])goto done;
        }else{
            /* Mode zero exhausts the budget with inverse and basis vectors.
             * Mode one retains tuning and the decision key, evicting SELL. */
            if(!retained->key || retained->bytes!=32 ||
               retained->payload[0]!=64*mib-32 || !lis_opencl_idle.recycle.key ||
               lis_opencl_idle.recycle.count!=1 ||
               lis_opencl_idle.sell.key[0] || lis_opencl_idle.sell.bytes)goto done;
        }
        lis_opencl_cache_clear();
        if(mock_cache_mem_releases!=4 || mock_cache_context_releases!=1 ||
           mock_cache_program_releases!=1)goto done;
        ok=1;
done:
        s.profile.accepted=0;
        lis_opencl_state_destroy(&s);
        lis_opencl_cache_clear();
        if(!ok)return 0;
    }
    return 1;
}

#endif

static cl_int CL_API_CALL failed_spmv_event_status(cl_event event,cl_event_info key,
    size_t bytes,void *value,size_t *written)
{
    (void)event;
    if(key!=CL_EVENT_COMMAND_EXECUTION_STATUS || bytes!=sizeof(cl_int) || !value)
        return CL_INVALID_VALUE;
    *(cl_int *)value=-1;
    if(written)*written=sizeof(cl_int);
    return CL_SUCCESS;
}

/* Deterministic irregular CSR, exact-byte cache checks across two dimensions,
 * and independent CPU accumulation. Values and products are binary fractions. */
static int test_irregular_csr(void)
{
    enum { N=1021, M=257, MAX_NNZ=N*13 };
    int *ptr=NULL,*idx=NULL,*p2=NULL,*i2=NULL;
    double *val=NULL,*x=NULL,*y=NULL,*v2=NULL;
    lis_opencl_state s={0};
    uint32_t rng=UINT32_C(0x519c3f21);
    int i,j,nz=0,nz2=0,pass,ok=0;
    ptr=malloc((N+1)*sizeof(*ptr));idx=malloc(MAX_NNZ*sizeof(*idx));
    val=malloc(MAX_NNZ*sizeof(*val));x=malloc(N*sizeof(*x));y=malloc(N*sizeof(*y));
    p2=malloc((M+1)*sizeof(*p2));i2=malloc(M*sizeof(*i2));v2=malloc(M*sizeof(*v2));
    if(!ptr||!idx||!val||!x||!y||!p2||!i2||!v2)goto done;
    for(i=0;i<N;++i){
        int width;
        rng=rng*UINT32_C(1664525)+UINT32_C(1013904223);
        width=(int)((rng>>16)%14);ptr[i]=nz;
        x[i]=(double)(i%31-15)/8.0;
        for(j=0;j<width;++j){
            rng=rng*UINT32_C(1664525)+UINT32_C(1013904223);
            idx[nz]=(int)(rng%N);val[nz++]=(double)((int)((rng>>20)%37)-18)/16.0;
        }
    }
    ptr[N]=nz;
    for(i=0;i<M;++i){p2[i]=nz2;i2[nz2]=i;v2[nz2++]=2.0;}
    p2[M]=nz2;
    for(pass=0;pass<4;++pass){
        if(pass==1)x[0]+=1.0;
        if(pass==2){idx[0]=(idx[0]+1)%N;val[0]+=0.5;}
        if(pass==3){
            if(!lis_opencl_csr_spmv_cached(&s,M,nz2,p2,i2,v2,x,y))goto done;
            for(i=0;i<M;++i)if(y[i]!=2.0*x[i])goto done;
        }
        if(!lis_opencl_csr_spmv_cached(&s,N,nz,ptr,idx,val,x,y))goto done;
        for(i=0;i<N;++i){
            double want=0;
            for(j=ptr[i];j<ptr[i+1];++j)want+=val[j]*x[idx[j]];
            if(y[i]!=want)goto done;
        }
        if(s.matrix_uploads!=(size_t)(pass==0||pass==1?3:pass==2?5:11))goto done;
    }
    ok=1;
done:
    lis_opencl_state_destroy(&s);
    free(ptr);free(idx);free(val);free(x);free(y);free(p2);free(i2);free(v2);
    return ok;
}

/* A lower-level upload is not a host-staged CSR validation certificate.
 * Do not launch a kernel for invalid columns even if exact bytes match. */
static int test_staged_validation(void)
{
    lis_opencl_state s={0};
    int ptr[]={0,1,2},idx[]={0,1},invalid[]={0,2};
    double val[]={2,3},x[]={4,5},y[]={-1,-1};
    int ok=0;
    if(!lis_opencl_csr_spmv_cached(&s,2,2,ptr,idx,val,x,y) ||
       !s.staged_structure_valid || y[0]!=8 || y[1]!=15)goto done;
    if(!lis_opencl_upload_matrix(&s,1,invalid) || s.staged_structure_valid)goto done;
    y[0]=-1;y[1]=-1;
    if(lis_opencl_csr_spmv_cached(&s,2,2,ptr,invalid,val,x,y) ||
       y[0]!=-1 || y[1]!=-1 || s.disabled)goto done;
    if(!lis_opencl_csr_spmv_cached(&s,2,2,ptr,idx,val,x,y) ||
       !s.staged_structure_valid || y[0]!=8 || y[1]!=15)goto done;
    ok=1;
done:
    lis_opencl_state_destroy(&s);
    return ok;
}

static clReleaseEvent_t *real_release;
static int release_calls;
static cl_int CL_API_CALL failed_event_release(cl_event event)
{
    ++release_calls;
    if(release_calls==1 && real_release(event)!=CL_SUCCESS)return CL_INVALID_EVENT;
    return CL_INVALID_EVENT;
}

static int test_spmv_sell(lis_opencl_state *s)
{
    enum { N=257, NP=N+2, MAXNNZ=256*12 };
    int ptr[N+1],idx[MAXNNZ],i,j,nnz=0,pass,ok=0;
    int previous=s->spmv_policy, old_c=s->sell_c, old_sigma=s->sell_sigma;
    size_t calls=s->sell_calls,builds=s->sell_builds,falls=s->sell_fallbacks;
    size_t scalar=s->spmv_scalar_calls,refreshes=s->sell_refreshes;
    cl_mem mirror[4]={0};
    int *map=NULL;
    double val[MAXNNZ],x[NP],ref[N],y[N];
    for(i=0;i<NP;++i) x[i]=(double)(i%11-5);
    for(i=0;i<N;++i) {
        ptr[i]=nnz;
        for(j=0;j<4*(i%4);++j) {
            idx[nnz]=(i+j*17+2)%NP;
            val[nnz]=(double)(j%7-3)*0.125;
            ++nnz;
        }
    }
    ptr[N]=nnz;
    s->spmv_policy=4;s->sell_c=32;s->sell_sigma=256;
    lis_opencl_sell_invalidate(s);
    /* New vector and unchanged values reuse the mirror. Numeric-only
     * changes write the existing values buffer; structural changes repack. */
    for(pass=0;pass<8;++pass) {
        if(pass==1) x[0]+=1;
        if(pass==2) val[0]+=1;
        if(pass==3) val[0]=0;
        if(pass==5) idx[1]=NP-1;
        if(pass==6) ++ptr[2]; /* shift one stored entry to preceding row */
        if(pass==7) val[nnz-1]-=2;
        for(i=0;i<N;++i) {
            ref[i]=0;
            for(j=ptr[i];j<ptr[i+1];++j) ref[i]+=val[j]*x[idx[j]];
        }
        if(!lis_opencl_csr_spmv_local(s,N,NP,nnz,ptr,idx,val,x,y) ||
           !matches(y,ref,N) || s->sell_calls!=calls+(size_t)pass+1 ||
           s->sell_builds!=builds+(size_t)(pass>=6?3:pass>=5?2:1) ||
           s->sell_refreshes!=refreshes+(size_t)(pass>=7?3:pass>=3?2:pass>=2?1:0) ||
           s->sell_fallbacks!=falls || s->spmv_scalar_calls!=scalar || s->sell_values_dirty)
            goto done;
        if(pass==0 || pass==5 || pass==6) {
            memcpy(mirror,s->sell_buffers,sizeof(mirror));
            map=s->sell_csr_to_slot;
        } else {
            if(map!=s->sell_csr_to_slot) goto done;
            for(j=0;j<4;++j) if(mirror[j]!=s->sell_buffers[j]) goto done;
        }
    }
    /* The row lengths differ inside some slices after the shift above, so
     * there is padding. Poison every padding value on the device: the kernel
     * must not read one. */
    {
        size_t k,slots=(size_t)s->sell_slots;
        double *poison=slots>(size_t)nnz?malloc(slots*sizeof(double)):NULL;
        int good;
        if(!poison) goto done;
        for(k=0;k<slots;++k) poison[k]=NAN;
        for(j=0;j<nnz;++j)
            poison[s->sell_csr_to_slot[j]]=s->sell_host_values[s->sell_csr_to_slot[j]];
        good=s->cl.clEnqueueWriteBuffer(s->queue,s->sell_buffers[3],CL_TRUE,0,
                 slots*sizeof(double),poison,0,NULL,NULL)==CL_SUCCESS &&
             lis_opencl_csr_spmv_local(s,N,NP,nnz,ptr,idx,val,x,y) && matches(y,ref,N) &&
             s->sell_calls==calls+9 &&
             s->cl.clEnqueueWriteBuffer(s->queue,s->sell_buffers[3],CL_TRUE,0,
                 slots*sizeof(double),s->sell_host_values,0,NULL,NULL)==CL_SUCCESS;
        free(poison);
        if(!good) goto done;
    }
    /* One long row and many empty rows must exceed the padding cap.
     * Two calls must both use scalar CSR, without a new SELL build. */
    nnz=64;
    for(i=0;i<N;++i) { ptr[i]=0;ref[i]=0; }
    ptr[N]=nnz;
    for(j=0;j<nnz;++j) ref[N-1]+=val[j]*x[idx[j]];
    for(pass=0;pass<2;++pass)
        if(!lis_opencl_csr_spmv_local(s,N,NP,nnz,ptr,idx,val,x,y) ||
           !matches(y,ref,N) || s->sell_calls!=calls+9 ||
           s->sell_builds!=builds+3 || s->sell_refreshes!=refreshes+3 ||
           s->sell_fallbacks!=falls+(size_t)pass+1 ||
           s->spmv_scalar_calls!=scalar+(size_t)pass+1)
            goto done;
    puts("PASS: actual SELL SpMV, numeric-only refresh, structural rebuild and padding fallback");
    ok=1;
done:
    lis_opencl_sell_invalidate(s);
    s->spmv_policy=previous;s->sell_c=old_c;s->sell_sigma=old_sigma;
    return ok;
}

static int test_sell_host_refresh(void)
{
    enum { N=258, NP=N+2, MAXNNZ=N*12 };
    int ptr[N+1],col[MAXNNZ],nnz=0,c,sigma,i,j,pass,slot,ok=0;
    double value[MAXNNZ],x[NP],reference[N],actual[N];
    lis_sell m={0}, fresh={0};
    for(i=0;i<NP;++i) x[i]=(i%13-6)*0.25;
    for(i=0;i<N;++i) {
        ptr[i]=nnz;
        for(j=0;j<4*(i%4);++j) {
            col[nnz]=(i+j*17+2)%NP;
            value[nnz]=(j%7-3)*0.125;
            ++nnz;
        }
    }
    ptr[N]=nnz;
    for(c=16;c<=64;c*=2) for(sigma=128;sigma<=512;sigma*=2) {
        if(!lis_sell_pack(&m,N,nnz,ptr,col,value,c,sigma)) goto done;
        if(m.nnz!=nnz) goto done;
        for(pass=0;pass<6;++pass) {
            for(j=0;j<nnz;++j) value[j]=(j+pass)%5?((j%17)-8)*0.25*(pass+1):-0.0;
            lis_sell_refresh_values(nnz,m.csr_to_sell,value,m.value);
            if(!lis_sell_pack(&fresh,N,nnz,ptr,col,value,c,sigma)) goto done;
            if(m.slots!=fresh.slots || m.nslices!=fresh.nslices ||
               memcmp(m.offset,fresh.offset,((size_t)m.nslices+1)*sizeof(int)) ||
               memcmp(m.row,fresh.row,(size_t)N*sizeof(int)) ||
               memcmp(m.col,fresh.col,(size_t)m.slots*sizeof(int)) ||
               memcmp(m.csr_to_sell,fresh.csr_to_sell,(size_t)nnz*sizeof(int)) ||
               memcmp(m.value,fresh.value,(size_t)m.slots*sizeof(double))) goto done;
            for(j=0;j<nnz;++j) {
                slot=m.csr_to_sell[j];
                if(slot<0 || slot>=m.slots || m.col[slot]!=col[j]) goto done;
            }
            for(i=0;i<m.slots;++i)
                if(m.col[i]<0 && (m.value[i]!=0.0 || signbit(m.value[i]))) goto done;
            for(i=0;i<N;++i) {
                reference[i]=0;actual[i]=NAN;
                for(j=ptr[i];j<ptr[i+1];++j) reference[i]+=value[j]*x[col[j]];
            }
            for(i=0;i<N;++i) {
                double sum=0;
                size_t k=(size_t)m.offset[i/c]+(size_t)(i%c);
                for(;k<(size_t)m.offset[i/c+1];k+=(size_t)c) {
                    if(m.col[k]<0) break;
                    sum+=m.value[k]*x[m.col[k]];
                }
                actual[m.row[i]]=sum;
            }
            for(i=0;i<N;++i) if(actual[i]!=reference[i]) goto done;
            lis_sell_free(&fresh);
        }
        lis_sell_free(&m);
    }
    /* Badly padded and malformed input must leave no owned allocations. */
    for(i=0;i<N;++i) ptr[i]=0;
    ptr[N]=64;
    if(lis_sell_pack(&m,N,64,ptr,col,value,32,256) ||
       m.offset || m.row || m.col || m.value || m.csr_to_sell) goto done;
    ptr[0]=1;
    if(lis_sell_pack(&m,N,64,ptr,col,value,32,256)) goto done;
    /* the size bound: one entry per row, refused below its estimate */
    for(i=0;i<=N;++i) ptr[i]=i;
    if(lis_sell_pack_bounded(&m,N,N,ptr,col,value,32,256,1024) || m.offset || m.value ||
       !lis_sell_pack_bounded(&m,N,N,ptr,col,value,32,256,LIS_SELL_DEFAULT_BYTES))
        goto done;
    {
        const uint64_t mib=1024*1024,gib=1024*mib;
        if(lis_opencl_sell_limit_bytes(NULL,0)!=128*mib ||
           lis_opencl_sell_limit_bytes(NULL,256*mib)!=128*mib ||
           /* 21.9M slots, 283k rows on a 2000 MiB device: host plus device */
           lis_opencl_sell_limit_bytes(NULL,2000*mib)<UINT64_C(21861504)*24+UINT64_C(21718350)*4+UINT64_C(282576)*16 ||
           lis_opencl_sell_limit_bytes("",8*gib)!=4*gib ||
           lis_opencl_sell_limit_bytes("3",8*gib)!=3*mib ||
           lis_opencl_sell_limit_bytes("3x",8*gib)!=4*gib ||
           lis_opencl_sell_limit_bytes("0",8*gib)!=4*gib ||
           lis_opencl_sell_limit_bytes("-5",8*gib)!=4*gib) goto done;
    }
    ok=1;
done:
    lis_sell_free(&fresh);lis_sell_free(&m);
    return ok;
}

/* Exercise tail RHS lanes, empty rows and failure before publication. */
static int test_spmm_staged(void)
{
    enum { N=7, MAXK=32, NNZ=11 };
    const int ptr[]={0,2,2,3,5,8,8,11};
    const int idx[]={0,6,2,0,3,1,4,5,0,3,6};
    const double val[]={2,-1,4,.5,-2,3,-.25,1,2,-1,3};
    const int widths[]={2,3,5,8,32};
    double x[N*MAXK],y[N*MAXK],ref[N*MAXK],before[N*MAXK];
    lis_opencl_state s={0};
    int i,j,k,t,q,ok=0;
    for(t=0;t<5;++t){
        k=widths[t];
        for(i=0;i<N*k;++i)x[i]=(i%13-6)*.125;
        for(i=0;i<N;++i)for(j=0;j<k;++j){
            double sum=0.;
            for(q=ptr[i];q<ptr[i+1];++q)sum+=val[q]*x[idx[q]*k+j];
            ref[i*k+j]=sum;
        }
        if(!lis_opencl_csr_spmm_staged(&s,N,NNZ,k,ptr,idx,val,x,y) ||
           !matches(y,ref,N*k) || s.matrix_uploads!=3)goto done;
        memcpy(before,x,(size_t)N*k*sizeof(double));
        if(lis_opencl_csr_spmm_staged(&s,N,NNZ,k,ptr,idx,val,x,x) ||
           s.disabled || memcmp(before,x,(size_t)N*k*sizeof(double)))goto done;
    }
    /* Ineligible widths and nonfinite input must not disable the device. */
    memcpy(before,y,(size_t)N*k*sizeof(double));
    if(lis_opencl_csr_spmm_staged(&s,N,NNZ,1,ptr,idx,val,x,y) ||
       lis_opencl_csr_spmm_staged(&s,N,NNZ,33,ptr,idx,val,x,y) || s.disabled ||
       memcmp(before,y,(size_t)N*k*sizeof(double)))goto done;
    { double saved=x[0];x[0]=NAN;
      if(lis_opencl_csr_spmm_staged(&s,N,NNZ,k,ptr,idx,val,x,y) ||
         s.disabled || memcmp(before,y,(size_t)N*k*sizeof(double)))goto done;
      x[0]=saved;
    }
    { double saved=x[0];x[0]=INFINITY;
      if(lis_opencl_csr_spmm_staged(&s,N,NNZ,k,ptr,idx,val,x,y) ||
         s.disabled || memcmp(before,y,(size_t)N*k*sizeof(double)))goto done;
      x[0]=saved;
    }
    /* Deliberately exceed the payload cap. No input arrays of that size
     * are needed: admission must precede all CSR or block dereferences. */
    if(lis_opencl_csr_spmm_staged(&s,100000000,100000000,k,ptr,idx,val,x,y) ||
       s.disabled || memcmp(before,y,(size_t)N*k*sizeof(double)))goto done;
    if(!lis_opencl_csr_spmm_staged(&s,N,NNZ,k,ptr,idx,val,x,y) ||
       !matches(y,ref,N*k))goto done;
    /* A failed completion event must not publish the staged output.
     * Use a sentinel distinct from the correct result, not a previous solve. */
    memset(y,0xa5,(size_t)N*k*sizeof(double));
    memcpy(before,y,(size_t)N*k*sizeof(double));
    s.cl.clGetEventInfo=failed_spmv_event_status;
    if(lis_opencl_csr_spmm_staged(&s,N,NNZ,k,ptr,idx,val,x,y) ||
       !s.disabled || memcmp(before,y,(size_t)N*k*sizeof(double)))goto done;
    puts("PASS: staged CSR SpMM widths 2/3/5/8/32, empty rows and event rollback");
    ok=1;
done:
    lis_opencl_state_destroy(&s);return ok;
}

/* Inject a single allocation failure while keeping the real context alive. */
static clCreateBuffer_t *test_real_create_buffer;
static int test_buffer_calls,test_buffer_fail_at;
static cl_mem CL_API_CALL test_fail_create_buffer(cl_context context,cl_mem_flags flags,
    size_t bytes,void *host,cl_int *err)
{
    if(++test_buffer_calls==test_buffer_fail_at) {
        if(err)*err=CL_MEM_OBJECT_ALLOCATION_FAILURE;
        return NULL;
    }
    return test_real_create_buffer(context,flags,bytes,host,err);
}

static int test_tns_polynomial(lis_opencl_state *s)
{
    enum { N=5 };
    int lc[N],uc[N],li0[N][N],ui0[N][N],*li[N],*ui[N],i,j,k,degree,upper,step,ok=0;
    double lv0[N][N],uv0[N][N],*lv[N],*uv[N],d[N],rhs[N],ref[N],old[N],next[N],got[N];
    cl_mem db=NULL,dx=NULL;cl_int err;int rejected;
    {double exact[2]={.1,.2},approx[2]={.1,.2};
     if(!lis_opencl_adaptive_tns_choice(10.,4.,8.,64,exact,approx) ||
        lis_opencl_adaptive_tns_choice(10.,9.,0.,64,exact,approx) ||
        lis_opencl_adaptive_tns_choice(10.,4.,500.,64,exact,approx) ||
        lis_opencl_adaptive_tns_choice(10.,4.,0.,7,exact,approx))goto done;
     approx[1]=.5;
     if(lis_opencl_adaptive_tns_choice(10.,4.,0.,64,exact,approx))goto done;
     approx[1]=NAN;
     if(lis_opencl_adaptive_tns_choice(10.,4.,0.,64,exact,approx))goto done;}
    puts("PASS: adaptive TNS decision timing, setup cost, quality and nonfinite guards");
    if(!lis_opencl_adaptive_short_guard(0.,1e-8) ||
       !lis_opencl_adaptive_short_guard(5e-10,1e-8) ||
       lis_opencl_adaptive_short_guard(2e-9,1e-8) ||
       lis_opencl_adaptive_short_guard(-1.,1e-8) ||
       lis_opencl_adaptive_short_guard(NAN,1e-8) ||
       lis_opencl_adaptive_short_guard(0.,NAN) ||
       lis_opencl_adaptive_short_guard(0.,0.) ||
       lis_opencl_adaptive_short_guard(0.,2.))goto done;
    puts("PASS: adaptive short guard finite conservative tolerance");
    for(i=0;i<N;++i){
        lc[i]=i;uc[i]=N-i-1;li[i]=li0[i];ui[i]=ui0[i];lv[i]=lv0[i];uv[i]=uv0[i];
        d[i]=.25+.04*i;rhs[i]=1.+.2*i;
        for(j=0;j<lc[i];++j){li[i][j]=j;lv[i][j]=.03*(i+j+1);}
        for(j=0;j<uc[i];++j){ui[i][j]=i+j+1;uv[i][j]=-.04*(i+j+1);}
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!db || err!=CL_SUCCESS)goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!dx || err!=CL_SUCCESS)goto done;
    for(degree=0;degree<=16;degree+=(degree==N-1?16-(N-1):1)){
        memcpy(ref,rhs,sizeof(ref));
        for(upper=0;upper<2;++upper){
            for(i=0;i<N;++i)old[i]=upper?d[i]*ref[i]:ref[i];
            for(step=0;step<degree;++step){
                for(i=0;i<N;++i){
                    double v=ref[i];
                    for(j=0;j<(upper?uc[i]:lc[i]);++j)
                        v-=(upper?uv[i][j]:lv[i][j])*old[upper?ui[i][j]:li[i][j]];
                    next[i]=upper?d[i]*v:v;
                }
                memcpy(old,next,sizeof(old));
            }
            memcpy(ref,old,sizeof(ref));
        }
        if(!lis_opencl_ilu_setup(s,N,lc,li,lv,uc,ui,uv,d,NULL,NULL,NULL,NULL) ||
           lis_opencl_tns_prepare(s,17))goto done;
        if(degree==0) {
            test_real_create_buffer=s->cl.clCreateBuffer;
            test_buffer_calls=0;test_buffer_fail_at=2;
            s->cl.clCreateBuffer=test_fail_create_buffer;
            rejected=!lis_opencl_tns_prepare(s,degree);
            s->cl.clCreateBuffer=test_real_create_buffer;
            if(!rejected || test_buffer_calls!=2 || !s->ilu.ready || s->ilu.tns_enabled ||
               s->ilu.tns_kernel || s->ilu.tns_tmp[0] || s->ilu.tns_tmp[1] || s->ilu.tns_tmp[2])goto done;
        }
        if(!lis_opencl_tns_prepare(s,degree) || lis_opencl_tns_prepare(s,degree))goto done;
        for(k=0;k<2;++k){
            cl_mem out=k?db:dx;
            if(s->cl.clEnqueueWriteBuffer(s->queue,db,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
               !lis_opencl_ilu_apply(s,N,db,out) ||
               s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
               !matches(got,ref,N))goto done;
        }
        if(s->ilu.tns_applies!=2 || s->ilu.tns_launches!=(size_t)4*(degree+1) ||
           s->ilu.direct_applies || s->ilu.direct_level_launches)goto done;
        if(degree>=N-1){
            memcpy(old,rhs,sizeof(old));
            for(i=0;i<N;++i)for(j=0;j<lc[i];++j)old[i]-=lv[i][j]*old[li[i][j]];
            for(i=N-1;i>=0;--i){for(j=0;j<uc[i];++j)old[i]-=uv[i][j]*old[ui[i][j]];old[i]*=d[i];}
            if(!matches(got,old,N))goto done;
        }
        printf("TNS degree=%d polynomial and alias PASS\n",degree);
        lis_opencl_ilu_destroy(s);
    }
    ok=1;
done:
    lis_opencl_ilu_destroy(s);
    if(db)s->cl.clReleaseMemObject(db);
    if(dx)s->cl.clReleaseMemObject(dx);
    return ok;
}


/* Inject allocation failure on the second factor buffer; retry on the
 * same live device context without relying on outer setup cleanup. */
static clCreateBuffer_t *test_isai_real_create_buffer;
static int test_isai_buffer_calls;
static cl_mem CL_API_CALL test_isai_fail_create_buffer(cl_context context,cl_mem_flags flags,
    size_t bytes,void *host,cl_int *err)
{
    if(++test_isai_buffer_calls==2) {
        if(err)*err=CL_MEM_OBJECT_ALLOCATION_FAILURE;
        return NULL;
    }
    return test_isai_real_create_buffer(context,flags,bytes,host,err);
}
/* Detached pilot cleanup must not release or mutate the active factor. */
static unsigned int detached_mem_releases,detached_kernel_releases;
static int detached_bad_release;
static cl_int CL_API_CALL detached_release_mem(cl_mem mem)
{
    if(mem!=(cl_mem)(uintptr_t)2)detached_bad_release=1;
    ++detached_mem_releases;return CL_SUCCESS;
}
static cl_int CL_API_CALL detached_release_kernel(cl_kernel kernel)
{
    if(kernel!=(cl_kernel)(uintptr_t)3)detached_bad_release=1;
    ++detached_kernel_releases;return CL_SUCCESS;
}
static int test_detached_ilu_cleanup(void)
{
    lis_opencl_state state={0};
    lis_opencl_ilu alternate={0};
    unsigned char before[sizeof(state.ilu)],empty[sizeof(alternate)]={0};
    detached_mem_releases=detached_kernel_releases=0;detached_bad_release=0;
    state.cl.clReleaseMemObject=detached_release_mem;
    state.cl.clReleaseKernel=detached_release_kernel;
    state.ilu.ready=1;state.ilu.n=5;state.ilu.diag=(cl_mem)(uintptr_t)1;
    memcpy(before,&state.ilu,sizeof(before));
    alternate.diag=(cl_mem)(uintptr_t)2;
    alternate.level=(cl_kernel)(uintptr_t)3;
    alternate.tri[0].offset=malloc(sizeof(*alternate.tri[0].offset));
    if(!alternate.tri[0].offset)return 0;
    lis_opencl_ilu_destroy_owned(&state,&alternate);
    lis_opencl_ilu_destroy_owned(&state,&alternate);
    return !detached_bad_release && detached_mem_releases==1 && detached_kernel_releases==1 &&
        !memcmp(before,&state.ilu,sizeof(before)) && !memcmp(empty,&alternate,sizeof(empty));
}

static int test_isai_setup_retry(lis_opencl_state *s)
{
    enum { N=5 };
    int lc[N],uc[N],li0[N][N],ui0[N][N],*li[N],*ui[N],i,j,ok=0,rejected;
    double lv0[N][N],uv0[N][N],*lv[N],*uv[N],d[N];
    double rhs[N],ref[N],got[N];cl_mem db=NULL,dx=NULL;cl_int err;
    for(i=0;i<N;++i){
        lc[i]=i;uc[i]=N-i-1;li[i]=li0[i];ui[i]=ui0[i];lv[i]=lv0[i];uv[i]=uv0[i];
        d[i]=.25+.04*i;rhs[i]=ref[i]=1.+i;
        for(j=0;j<i;++j){li[i][j]=j;lv[i][j]=.05*(j+1);}
        for(j=0;j<uc[i];++j){ui[i][j]=i+j+1;uv[i][j]=.08*(j+1);}
    }
    lis_opencl_ilu_destroy(s);
    test_isai_real_create_buffer=s->cl.clCreateBuffer;
    test_isai_buffer_calls=0;
    s->cl.clCreateBuffer=test_isai_fail_create_buffer;
    rejected=!lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d);
    s->cl.clCreateBuffer=test_isai_real_create_buffer;
    if(!rejected || test_isai_buffer_calls<2 || s->ilu.isai_enabled || s->ilu.isai_kernel)goto done;
    for(i=0;i<2;++i){
        if(s->ilu.isai_tmp[i])goto done;
        for(j=0;j<3;++j)if(s->ilu.isai_csr[i][j])goto done;
    }
    if(!lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
       lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d))goto done;
    puts("PASS: ISAI partial allocation rollback and retry");
    lis_opencl_ilu_destroy(s);
    /* The upstream standalone guard still rejects a ready exact factor,
     * but an explicitly requested adaptive candidate owns separate buffers. */
    if(lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
       !lis_opencl_ilu_setup(s,N,lc,li,lv,uc,ui,uv,d,NULL,NULL,NULL,NULL))goto done;
    {
        cl_mem exact_l=s->ilu.tri[0].ptr,exact_u=s->ilu.tri[1].ptr,diag=s->ilu.diag;
        /* Command-buffer policy must exclude adaptive preparation, even
         * when the driver cannot record a command buffer. The ordinary
         * command-buffer-disabled test exercises the positive path below. */
        if(s->ilu.cmd_policy){
            if(lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
               lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
               !s->ilu.ready || s->ilu.isai_enabled || s->ilu.isai_kernel ||
               s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u ||
               s->ilu.diag!=diag)goto done;
            puts("PASS: adaptive ISAI excluded by command-buffer policy without changing exact schedule");
            ok=1;goto done;
        }
        /* Reject a partially allocated candidate, then use the exact
         * device factor and compare with independent triangular solves. */
        test_isai_real_create_buffer=s->cl.clCreateBuffer;
        test_isai_buffer_calls=0;s->cl.clCreateBuffer=test_isai_fail_create_buffer;
        rejected=!lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d);
        s->cl.clCreateBuffer=test_isai_real_create_buffer;
        if(!rejected || test_isai_buffer_calls<2 || !s->ilu.ready || s->ilu.isai_enabled ||
           s->ilu.isai_kernel || s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u ||
           s->ilu.diag!=diag)goto done;
        for(i=0;i<N;++i)for(j=0;j<lc[i];++j)ref[i]-=lv[i][j]*ref[li[i][j]];
        for(i=N-1;i>=0;--i){for(j=0;j<uc[i];++j)ref[i]-=uv[i][j]*ref[ui[i][j]];ref[i]*=d[i];}
        db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,sizeof(rhs),rhs,&err);
        if(err!=CL_SUCCESS || !db)goto done;
        dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(got),NULL,&err);
        if(err!=CL_SUCCESS || !dx || !lis_opencl_ilu_apply(s,N,db,dx) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,N))goto done;
        puts("PASS: rejected ISAI candidate preserves actual exact ILU application");
        if(lis_native_isai_prepare(s,N,lc,li,lv,uc,ui,uv,d) ||
           !lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
           lis_native_isai_prepare_candidate(s,N,lc,li,lv,uc,ui,uv,d) ||
           !s->ilu.ready || !s->ilu.isai_enabled ||
           s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u || s->ilu.diag!=diag ||
           !lis_opencl_adaptive_isai_drop(s) || s->ilu.isai_enabled || !s->ilu.ready ||
           s->ilu.tri[0].ptr!=exact_l || s->ilu.tri[1].ptr!=exact_u || s->ilu.diag!=diag)goto done;
    }
    puts("PASS: explicit adaptive ISAI candidate preserves exact schedule and rejects repeated preparation");
    ok=1;
done:
    lis_opencl_ilu_destroy(s);
    if(db)s->cl.clReleaseMemObject(db);
    if(dx)s->cl.clReleaseMemObject(dx);
    return ok;
}

/* Host-only check of the actual bounded row builder, including full
 * inverse, cap=1, noncanonical native order and invalid triangular input. */
static int test_isai_rows(void)
{
    enum { N=6 };
    int counts[N],idx[N][N],*indices[N],ptr[N+1],col[N*N];
    double val[N][N],*values[N],d[N],out[N*N],a[N][N],inv[N][N];
    uint64_t visits;
    int upper,cap,i,j,k,q;
    for(upper=0;upper<2;++upper){
        memset(a,0,sizeof(a));
        for(i=0;i<N;++i){
            d[i]=.25+i*.025;indices[i]=idx[i];values[i]=val[i];counts[i]=0;
            a[i][i]=upper?1./d[i]:1.;
            for(j=N-1;j>=0;--j)if(upper?j>i:j<i){
                k=counts[i]++;idx[i][k]=j;val[i][k]=.02*(1+i+j);a[i][j]=val[i][k];
            }
        }
        for(cap=1;cap<=N;cap+=N-1){
            if(!lis_native_isai_rows(N,upper,cap,0.,counts,indices,values,d,ptr,col,out,&visits) ||
               !visits || visits>LIS_NATIVE_ISAI_WORK || ptr[0] || ptr[N]>N*cap)return 0;
            memset(inv,0,sizeof(inv));
            for(i=0;i<N;++i){
                if(ptr[i+1]<=ptr[i] || ptr[i+1]-ptr[i]>cap)return 0;
                for(q=ptr[i];q<ptr[i+1];++q){
                    j=col[q];
                    if(j<0 || j>=N || (q>ptr[i] && col[q-1]>=j) || !isfinite(out[q]))return 0;
                    inv[i][j]=out[q];
                }
                if(cap==1 && inv[i][i]!=(upper?d[i]:1.))return 0;
            }
            if(cap==N)for(i=0;i<N;++i)for(j=0;j<N;++j){
                double sum=0.;
                for(k=0;k<N;++k)sum+=inv[i][k]*a[k][j];
                if(fabs(sum-(i==j?1.:0.))>1e-12)return 0;
            }
        }
        i=upper?0:N-1;idx[i][0]=i;
        if(lis_native_isai_rows(N,upper,N,0.,counts,indices,values,d,ptr,col,out,&visits))return 0;
    }
    puts("PASS: native ISAI host inverse rows, cap and rejection");
    return 1;
}

static int test_fsai_factor(lis_opencl_state *s)
{
    enum { N=5,NNZ=N*N };
    int p[N+1],j[NNZ],gp[N+1],gj[NNZ],i,k,t,u,cap,ok=0;
    double a[NNZ],gv[NNZ],rhs[N],ref[N],tmp[N],got[N],q;
    uint64_t work;
    cl_mem db=NULL,dx=NULL;cl_int err;
    for(i=0;i<N;++i){
        p[i]=i*N;rhs[i]=1.+.2*i;
        for(k=0;k<N;++k){
            j[i*N+k]=k;
            a[i*N+k]=i==k?3.+.1*i:.2/(1.+abs(i-k));
        }
    }
    p[N]=NNZ;
    { /* Charge must reject an over-budget CSR before reading its entries. */
      int huge[]={0,INT_MAX/2};
      if(lis_opencl_fsai_build(1,huge[1],huge,j,a,1,gp,gj,gv,&work))goto done;
      work=LIS_NATIVE_FSAI_WORK;
      if(lis_native_fsai_charge(&work,1) || work!=LIS_NATIVE_FSAI_WORK)goto done;
    }
    db=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!db || err!=CL_SUCCESS)goto done;
    dx=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!dx || err!=CL_SUCCESS)goto done;
    for(cap=1;cap<=N;cap+=2){
        if(!lis_opencl_fsai_build(N,NNZ,p,j,a,cap,gp,gj,gv,&work) || work>LIS_NATIVE_FSAI_WORK)goto done;
        for(i=0;i<N;++i){
            if(gp[i+1]-gp[i]!=(i+1<cap?i+1:cap) || gj[gp[i+1]-1]!=i)goto done;
            q=0.;
            for(t=gp[i];t<gp[i+1];++t)for(u=gp[i];u<gp[i+1];++u)
                q+=gv[t]*a[gj[t]*N+gj[u]]*gv[u];
            if(!isfinite(q) || fabs(q-1.)>1e-12)goto done;
            if(cap==1 && fabs(gv[gp[i]]-1./sqrt(a[i*N+i]))>1e-12)goto done;
            tmp[i]=0.;
            for(t=gp[i];t<gp[i+1];++t)tmp[i]+=gv[t]*rhs[gj[t]];
        }
        memset(ref,0,sizeof(ref));
        for(i=0;i<N;++i)for(t=gp[i];t<gp[i+1];++t)ref[gj[t]]+=gv[t]*tmp[i];
        if(!lis_opencl_fsai_setup(s,N,NNZ,p,j,a,cap))goto done;
        for(k=0;k<2;++k){
            cl_mem out=k?db:dx;
            if(s->cl.clEnqueueWriteBuffer(s->queue,db,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
               !lis_opencl_fsai_apply(s,N,db,out) ||
               s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
               !matches(got,ref,N))goto done;
        }
        if(cap==N)for(i=0;i<N;++i){
            q=0.;for(k=0;k<N;++k)q+=a[i*N+k]*got[k];
            if(!isfinite(q) || fabs(q-rhs[i])>1e-12)goto done;
        }
        if(s->fsai.applies!=2 || s->fsai.launches!=4)goto done;
        printf("FSAI cap=%d normalization product and alias PASS\n",cap);
        lis_opencl_fsai_destroy(s);
    }
    /* Deliberately change the strongest neighbor; frozen rows retain
     * the previous pattern, recompute normalization from new values. */
    {
        int fptr[N+1],fidx[NNZ],actual;
        double fval[NNZ];uint64_t spent;
        if(!lis_opencl_fsai_build_parallel(N,NNZ,p,j,a,2,gp,gj,gv,&work,1,&actual))goto done;
        a[4*N]=a[4]=.5;
        if(!lis_opencl_fsai_build_pattern(N,NNZ,p,j,a,2,fptr,fidx,fval,&spent,1,&actual,gp,gj,gp[N],0) ||
           memcmp(gp,fptr,sizeof(gp)) || memcmp(gj,fidx,(size_t)gp[N]*sizeof(int)))goto done;
        for(i=0;i<N;++i){
            q=0.;
            for(t=fptr[i];t<fptr[i+1];++t)for(u=fptr[i];u<fptr[i+1];++u)
                q+=fval[t]*a[fidx[t]*N+fidx[u]]*fval[u];
            if(fabs(q-1.)>1e-12 || !isfinite(q))goto done;
        }
        puts("FSAI frozen changed-value row normalization PASS");
        a[4*N]=a[4]=.2/(1.+4);
    }
    /* Reversed CSR rows must yield the same factor application without
     * modifying the source arrays; duplicates still fail after sorting. */
    {
        int uj[NNZ],before_j[NNZ];
        double ua[NNZ],before_a[NNZ],sorted_result[N];
        for(i=0;i<N;++i)for(k=0;k<N;++k) {
            uj[i*N+k]=j[i*N+N-1-k];ua[i*N+k]=a[i*N+N-1-k];
        }
        memcpy(before_j,uj,sizeof(uj));memcpy(before_a,ua,sizeof(ua));
        if(!lis_opencl_fsai_setup(s,N,NNZ,p,j,a,3) ||
           s->cl.clEnqueueWriteBuffer(s->queue,db,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
           !lis_opencl_fsai_apply(s,N,db,dx) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(sorted_result),sorted_result,0,NULL,NULL)!=CL_SUCCESS)goto done;
        lis_opencl_fsai_destroy(s);
        if(!lis_opencl_fsai_setup(s,N,NNZ,p,uj,ua,3) ||
           s->cl.clEnqueueWriteBuffer(s->queue,db,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
           !lis_opencl_fsai_apply(s,N,db,dx) ||
           s->cl.clEnqueueReadBuffer(s->queue,dx,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,sorted_result,N) || memcmp(uj,before_j,sizeof(uj)) ||
           memcmp(ua,before_a,sizeof(ua)))goto done;
        lis_opencl_fsai_destroy(s);
        uj[0]=uj[2];
        if(lis_opencl_fsai_setup(s,N,NNZ,p,uj,ua,3) || s->fsai.ready)goto done;
        puts("PASS: FSAI private CSR sorting, unchanged input and duplicate rejection");
    }
    j[1]=j[0];
    if(lis_opencl_fsai_setup(s,N,NNZ,p,j,a,3) || s->fsai.ready)goto done;
    j[1]=1;
    a[1]+=.125;
    if(lis_opencl_fsai_setup(s,N,NNZ,p,j,a,3) || s->fsai.ready)goto done;
    a[N]=a[1]=10.;
    if(lis_opencl_fsai_setup(s,N,NNZ,p,j,a,N) || s->fsai.ready)goto done;
    a[1]=a[N]=.1;
    test_real_create_buffer=s->cl.clCreateBuffer;
    test_buffer_calls=0;test_buffer_fail_at=2;
    s->cl.clCreateBuffer=test_fail_create_buffer;
    k=lis_opencl_fsai_setup(s,N,NNZ,p,j,a,3);
    s->cl.clCreateBuffer=test_real_create_buffer;
    if(k || test_buffer_calls<2 || s->fsai.ready || s->fsai.kernel || s->fsai.tmp)goto done;
    for(i=0;i<2;++i)for(k=0;k<3;++k)if(s->fsai.csr[i][k])goto done;
    if(!lis_opencl_fsai_setup(s,N,NNZ,p,j,a,3))goto done;
    puts("FSAI asymmetric, local non-SPD, work budget and allocation retry PASS");
    ok=1;
done:
    lis_opencl_fsai_destroy(s);
    if(db)s->cl.clReleaseMemObject(db);
    if(dx)s->cl.clReleaseMemObject(dx);
    return ok;
}

/* No runtime required: zero, tiny and large reference results, cancellation,
 * nonfinite values, and an overflowing difference must fail closed. */
static int test_sell_tune_evidence(void)
{
    const double scales[]={DBL_TRUE_MIN,1e-300,1e-12,1.,1e11,1e300,DBL_MAX};
    double ref[3],got[3];size_t j;
    for(j=0;j<sizeof(scales)/sizeof(scales[0]);++j){
        ref[0]=scales[j];ref[1]=-scales[j];ref[2]=0.;
        memcpy(got,ref,sizeof(ref));
        if(lis_opencl_sell_tune_evidence(3,ref,NULL)!=1 ||
           lis_opencl_sell_tune_evidence(3,ref,got)!=1)return 0;
        got[0]=0.;
        if(lis_opencl_sell_tune_evidence(3,ref,got)!=0)return 0;
        got[0]=-ref[0];
        if(lis_opencl_sell_tune_evidence(3,ref,got)!=0)return 0;
    }
    ref[0]=1e11;ref[1]=-1e11;ref[2]=0.;memcpy(got,ref,sizeof(ref));
    got[2]=1e-5;
    if(lis_opencl_sell_tune_evidence(3,ref,got)!=1)return 0;
    got[2]=1.;
    if(lis_opencl_sell_tune_evidence(3,ref,got)!=0)return 0;
    got[2]=NAN;
    if(lis_opencl_sell_tune_evidence(3,ref,got)!=0)return 0;
    ref[2]=INFINITY;
    if(lis_opencl_sell_tune_evidence(3,ref,got)!=-1)return 0;
    memset(ref,0,sizeof(ref));memset(got,0,sizeof(got));
    return lis_opencl_sell_tune_evidence(3,ref,NULL)==0 &&
           lis_opencl_sell_tune_evidence(3,ref,got)==0;
}
static int test_sell_tune_retry_policy(void)
{
    lis_opencl_state s={0};unsigned int i;
    for(i=1;i<=LIS_FP64_SELL_TUNE_MAX_ATTEMPTS;++i){
        s.sell_tune_attempts=i;s.sell_tune_mode=4;
        s.sell_tune_c=16;s.sell_tune_sigma=64;s.sell_tune_valid=1;
        lis_opencl_sell_tune_no_evidence(&s);
        if(s.sell_tune_mode || s.sell_tune_c || s.sell_tune_sigma || s.sell_tune_valid ||
           s.sell_tune_done!=(i==LIS_FP64_SELL_TUNE_MAX_ATTEMPTS))return 0;
    }
    memset(&s,0,sizeof(s));
    /* Both double comparison vectors must fit within 16 MiB. No device
     * callbacks or allocations are required for rejecting oversized work. */
    return lis_opencl_sell_tune(&s,1048577,NULL,NULL) && s.sell_tune_done &&
        !s.sell_tune_valid && !s.sell_tune_mode && !s.sell_tune_attempts && !s.sell_tune_runs;
}
static int test_spmv_sell_tune(void)
{
    enum {N=256,MAXNNZ=N*3};
    lis_opencl_state s={0};
    int ptr[N+1],idx[MAXNNZ],i,j,nnz=0,pass,ok=0;
    double a[MAXNNZ],x[N],y[N],ref[N];
    for(i=0;i<N;++i){
        ptr[i]=nnz;x[i]=(double)(i%11-5);
        idx[nnz]=i;a[nnz++]=4.;
        idx[nnz]=(i+1)%N;a[nnz++]=-1.;
        if(i%2){idx[nnz]=(i+N-1)%N;a[nnz++]=-2.;}
    }
    ptr[N]=nnz;
    for(pass=0;pass<5;++pass){
        if(pass==1)x[0]+=2.;
        if(pass==2)a[0]+=1.;
        if(pass==3)idx[1]=2;
        if(pass==4)x[1]-=1.;
        if(!lis_opencl_csr_spmv_cached(&s,N,nnz,ptr,idx,a,x,y))goto done;
        for(i=0;i<N;++i){
            ref[i]=0.;for(j=ptr[i];j<ptr[i+1];++j)ref[i]+=a[j]*x[idx[j]];
        }
        if(!matches(y,ref,N) || s.spmv_policy!=5 || !s.sell_tune_done ||
           s.sell_tune_runs!=(size_t)(pass>=3?3:pass>=2?2:1) ||
           s.sell_tune_uploads!=s.matrix_uploads || s.sell_cache_hits ||
           s.spmv_scalar_calls+s.spmv_group_calls+s.spmv_vector_calls+s.sell_calls!=(size_t)pass+1)goto done;
    }
    if(!s.sell_tune_candidates)goto done;
    /* Exact powers of two keep the independent reference reproducible. */
    for(pass=0;pass<3;++pass){
        const double scale=pass==0?0.:pass==1?0x1p-40:0x1p40;
        lis_opencl_state_destroy(&s);memset(&s,0,sizeof(s));
        for(i=0;i<N;++i)x[i]=scale*(i%11-5);
        if(!lis_opencl_csr_spmv_cached(&s,N,nnz,ptr,idx,a,x,y))goto done;
        for(i=0;i<N;++i){
            ref[i]=0.;for(j=ptr[i];j<ptr[i+1];++j)ref[i]+=a[j]*x[idx[j]];
            if(!isfinite(y[i]) || y[i]!=ref[i])goto done;
        }
        if(s.sell_tune_runs!=1)goto done;
        if(pass==0){
            if(s.sell_tune_done || s.sell_tune_valid || s.sell_tune_candidates || s.sell_tune_mode)goto done;
            for(i=0;i<N;++i)x[i]=(double)(i%11-5);
            if(!lis_opencl_csr_spmv_cached(&s,N,nnz,ptr,idx,a,x,y) ||
               !s.sell_tune_done || !s.sell_tune_valid || s.sell_tune_runs!=2)goto done;
            for(i=0;i<N;++i){
                ref[i]=0.;for(j=ptr[i];j<ptr[i+1];++j)ref[i]+=a[j]*x[idx[j]];
            }
            if(!matches(y,ref,N))goto done;
            lis_opencl_state_destroy(&s);memset(&s,0,sizeof(s));
            memset(x,0,sizeof(x));
            for(j=0;j<5;++j){
                if(!lis_opencl_csr_spmv_cached(&s,N,nnz,ptr,idx,a,x,y) ||
                   s.sell_tune_runs!=(size_t)(j<3?j+1:3) || s.sell_tune_valid || s.sell_tune_mode)goto done;
                for(i=0;i<N;++i)if(y[i]!=0.)goto done;
            }
            if(!s.sell_tune_done)goto done;
            a[0]+=1.;
            for(i=0;i<N;++i)x[i]=(double)(i%11-5);
            if(!lis_opencl_csr_spmv_cached(&s,N,nnz,ptr,idx,a,x,y) ||
               !s.sell_tune_done || !s.sell_tune_valid || s.sell_tune_attempts!=1 || s.sell_tune_runs!=4)goto done;
            for(i=0;i<N;++i){
                ref[i]=0.;for(j=ptr[i];j<ptr[i+1];++j)ref[i]+=a[j]*x[idx[j]];
            }
            if(!matches(y,ref,N))goto done;
            puts("PASS: FP64 SELL tune retries zero baseline and bounds repeated misses");
        }else if(!s.sell_tune_done || !s.sell_tune_valid || !s.sell_tune_candidates)goto done;
    }
    puts("PASS: actual FP64 SELL tuning at zero, tiny and large scales");
    puts("PASS: measured FP64 CSR/SELL tuning, exact output, reuse and mutation invalidation");ok=1;
done:
    lis_opencl_state_destroy(&s);
    return ok;
}

static int test_block_cg_checkpoint(void)
{
    double h[4]={.75*.75,0.,0.,.75*.75},bn[2]={1.,1.};
    /* A first candidate can certify at tol; a miss waits for half tol
     * unless this is the last step. Never treat a Gram test as a certificate. */
    if(lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,0)!=1 ||
       lis_opencl_block_cg_checkpoint(2,h,bn,1.,1,0)!=0 ||
       lis_opencl_block_cg_checkpoint(2,h,bn,1.,1,1)!=1)return 0;
    h[0]=h[3]=.25;
    if(lis_opencl_block_cg_checkpoint(2,h,bn,1.,1,0)!=1)return 0;
    h[0]=4.;
    if(lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,0)!=0 ||
       lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,1)!=1)return 0;
    h[0]=-1.;
    if(lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,1)!=-1)return 0;
    h[0]=NAN;
    if(lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,1)!=-1)return 0;
    h[0]=0.;bn[0]=INFINITY;
    if(lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,1)!=-1)return 0;
    bn[0]=0.;
    return lis_opencl_block_cg_checkpoint(2,h,bn,1.,0,0)==1 &&
        lis_opencl_block_cg_checkpoint(2,h,bn,NAN,0,1)==-1;
}
static int test_resident_block_primitives(lis_opencl_state *s)
{
    enum { N=259, KMAX=8 };
    double u[N*KMAX],v[N*KMAX],coeff[KMAX*KMAX],actual[N*KMAX],want[N*KMAX];
    double gram[KMAX*KMAX],ref[KMAX*KMAX];
    const int widths[]={2,3,8};
    cl_mem du=NULL,dv=NULL,dc=NULL,dout=NULL;
    cl_event event=NULL;
    cl_int err,status;
    size_t bytes,cbytes;
    int i,j,a,b,k,wi,ok=0;
    for(wi=0;wi<3;++wi) {
        k=widths[wi];bytes=(size_t)N*k*sizeof(double);cbytes=(size_t)k*k*sizeof(double);
        for(i=0;i<N*k;++i){u[i]=(i%13-6)*.125;v[i]=(i%11-5)*.25;}
        for(i=0;i<k*k;++i)coeff[i]=(i%7-3)*.125;
        du=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,bytes,u,&err);
        if(!du || err!=CL_SUCCESS)goto done;
        dv=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,bytes,v,&err);
        if(!dv || err!=CL_SUCCESS)goto done;
        dc=s->cl.clCreateBuffer(s->context,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,cbytes,coeff,&err);
        if(!dc || err!=CL_SUCCESS)goto done;
        dout=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,bytes,NULL,&err);
        if(!dout || err!=CL_SUCCESS)goto done;
        for(a=0;a<k;++a)for(b=0;b<k;++b) {
            double sum=0.;
            for(i=0;i<N;++i)sum+=u[i*k+a]*v[i*k+b];
            ref[a*k+b]=sum;
        }
        if(!lis_opencl_block_gram(s,N,k,du,dv,gram) || !matches(gram,ref,k*k))goto done;
        if(lis_opencl_block_gram(s,N,0,du,dv,gram) ||
           lis_opencl_block_axpy(s,N,k,1.,dv,du,dc,du,&event) || event)goto done;
        /* Separate output then in-place update using immutable U. */
        if(!lis_opencl_block_axpy(s,N,k,1.,dv,du,dc,dout,&event))goto done;
        if(s->cl.clReleaseEvent(event)!=CL_SUCCESS)goto done;
        event=NULL;
        if(!lis_opencl_block_axpy(s,N,k,-.5,dout,du,dc,dout,&event))goto done;
        for(i=0;i<N;++i)for(j=0;j<k;++j) {
            double sum=0.;
            for(a=0;a<k;++a)sum+=u[i*k+a]*coeff[a*k+j];
            want[i*k+j]=v[i*k+j]+.5*sum;
        }
        for(a=0;a<k;++a)for(b=0;b<k;++b) {
            double sum=0.;
            for(i=0;i<N;++i)sum+=u[i*k+a]*want[i*k+b];
            ref[a*k+b]=sum;
        }
        if(!lis_opencl_block_gram(s,N,k,du,dout,gram) || !matches(gram,ref,k*k) ||
           s->cl.clEnqueueReadBuffer(s->queue,dout,CL_TRUE,0,bytes,actual,1,&event,NULL)!=CL_SUCCESS ||
           s->cl.clGetEventInfo(event,CL_EVENT_COMMAND_EXECUTION_STATUS,sizeof(status),&status,NULL)!=CL_SUCCESS ||
           status!=CL_COMPLETE || !matches(actual,want,N*k))goto done;
        if(s->cl.clReleaseEvent(event)!=CL_SUCCESS)goto done;
        event=NULL;
        /* Nonfinite reduction must leave the caller's Gram untouched. */
        actual[0]=NAN;
        if(s->cl.clEnqueueWriteBuffer(s->queue,dout,CL_TRUE,0,bytes,actual,0,NULL,NULL)!=CL_SUCCESS)goto done;
        for(i=0;i<k*k;++i)gram[i]=99.;
        if(lis_opencl_block_gram(s,N,k,du,dout,gram))goto done;
        for(i=0;i<k*k;++i)if(gram[i]!=99.)goto done;
        s->cl.clReleaseMemObject(du);du=NULL;
        s->cl.clReleaseMemObject(dv);dv=NULL;
        s->cl.clReleaseMemObject(dc);dc=NULL;
        s->cl.clReleaseMemObject(dout);dout=NULL;
        printf("PASS: resident block primitives rows=%d rhs=%d\n",N,k);
    }
    ok=1;
done:
    if(event)s->cl.clReleaseEvent(event);
    if(du)s->cl.clReleaseMemObject(du);
    if(dv)s->cl.clReleaseMemObject(dv);
    if(dc)s->cl.clReleaseMemObject(dc);
    if(dout)s->cl.clReleaseMemObject(dout);
    return ok;
}

static int test_block_sell(void)
{
    enum {N=131,MAXNNZ=N*3,KMAX=32};
    lis_opencl_state s={0};
    int ptr[N+1],idx[MAXNNZ],i,j,q,k,pass,nnz=0,ok=0;
    const int widths[]={3,6,8,2,32,6,6};
    double a[MAXNNZ],x[N*KMAX],y[N*KMAX],ref[N*KMAX];
    cl_mem mirror[4]={0};
    for(i=0;i<N;++i){
        ptr[i]=nnz;
        idx[nnz]=i;a[nnz++]=4.;
        idx[nnz]=(i+1)%N;a[nnz++]=-1.;
        if(i%2){idx[nnz]=(i+N-1)%N;a[nnz++]=-.5;}
    }
    ptr[N]=nnz;
    for(pass=0;pass<7;++pass){
        k=widths[pass];
        if(pass==2)a[0]+=1.;
        if(pass==3)idx[1]=2;
        if(pass==5){nnz=64;for(i=0;i<N;++i)ptr[i]=0;ptr[N]=nnz;}
        for(i=0;i<N*k;++i)x[i]=(i%13-6)*.125+pass*.25;
        for(i=0;i<N;++i)for(q=0;q<k;++q){
            double v=0.;
            for(j=ptr[i];j<ptr[i+1];++j)v+=a[j]*x[(size_t)idx[j]*k+q];
            ref[(size_t)i*k+q]=v;
        }
        if(!lis_opencl_csr_spmm_staged(&s,N,nnz,k,ptr,idx,a,x,y) ||
           !matches(y,ref,N*k) || !s.block_sell_allowed || s.spmv_policy!=4 ||
           s.block_sell_calls!=(size_t)(pass<5?pass+1:5) ||
           s.sell_builds!=(size_t)(pass<3?1:2) ||
           s.sell_refreshes!=(size_t)(pass>=2) ||
           s.block_sell_fallbacks!=(size_t)(pass>=5?pass-4:0) ||
           s.sell_calls || s.sell_values_dirty)goto done;
        if(pass==0 || pass==3)memcpy(mirror,s.sell_buffers,sizeof(mirror));
        else if(pass<5)for(j=0;j<4;++j)if(mirror[j]!=s.sell_buffers[j])goto done;
        if(pass>=5 && s.sell_buffers[3])goto done;
    }
    lis_opencl_block_sell_budget(&s,UINT64_C(128)*1024*1024+1);
    if(s.block_sell_allowed)goto done;
    puts("PASS: actual Block SELL SpMM rhs=2,3,6,8,32 tail, refresh, rebuild and padding fallback");
    ok=1;

done:
    lis_opencl_state_destroy(&s);return ok;
}


/* Inject failures only at the SELL preparation boundary, after valid CSR
 * buffers have been uploaded. Real CSR kernels must still produce the
 * reference result, and partial mirrors must not survive the failure. */
static clCreateBuffer_t *sell_real_create;
static int sell_create_count,sell_fail_at;
static cl_mem CL_API_CALL sell_fail_create(cl_context ctx,cl_mem_flags flags,
                                           size_t bytes,void *host,cl_int *err)
{
    if(++sell_create_count==sell_fail_at) {
        if(err)*err=CL_MEM_OBJECT_ALLOCATION_FAILURE;
        return NULL;
    }
    return sell_real_create(ctx,flags,bytes,host,err);
}
static int sell_write_count;
static cl_int CL_API_CALL sell_fail_write(cl_command_queue q,cl_mem b,cl_bool blocking,
    size_t off,size_t bytes,const void *p,cl_uint n,const cl_event *wait,cl_event *event)
{
    (void)q;(void)b;(void)blocking;(void)off;(void)bytes;
    (void)p;(void)n;(void)wait;(void)event;
    ++sell_write_count;
    return CL_OUT_OF_RESOURCES;
}
static int sell_mirror_empty(const lis_opencl_state *s)
{
    return !s->sell_buffers[0] && !s->sell_buffers[1] &&
           !s->sell_buffers[2] && !s->sell_buffers[3] &&
           !s->sell_csr_to_slot && !s->sell_host_values &&
           !s->sell_slots && !s->sell_values_dirty && !s->sell_cache.bytes;
}
static int test_sell_faults(lis_opencl_state *s)
{
    enum { N=32 };
    int ptr[N+1],idx[N],i,fail,ok=0;
    int previous=s->spmv_policy,old_c=s->sell_c,old_sigma=s->sell_sigma;
    int accepted=s->profile.accepted,allowed=s->cache_allowed;
    double val[N],x[N],ref[N],y[N];
    size_t builds,refreshes,calls,falls,scalar,hits;
    clCreateBuffer_t *create=s->cl.clCreateBuffer;
    clEnqueueWriteBuffer_t *write=s->cl.clEnqueueWriteBuffer;
    for(i=0;i<N;++i) {
        ptr[i]=idx[i]=i;val[i]=2.;x[i]=(double)(i+1);ref[i]=val[i]*x[i];
    }
    ptr[N]=N;
    s->spmv_policy=0;
    if(!lis_opencl_csr_spmv_local(s,N,N,N,ptr,idx,val,x,y) ||
       !matches(y,ref,N))goto done;
    s->spmv_policy=4;s->sell_c=32;s->sell_sigma=256;
    s->cache_allowed=1;
    if(!lis_opencl_sell_cache_requested(s))goto done;
    for(fail=1;fail<=4;++fail) {
        lis_opencl_sell_invalidate(s);
        builds=s->sell_builds;calls=s->sell_calls;falls=s->sell_fallbacks;
        scalar=s->spmv_scalar_calls;
        sell_real_create=create;sell_create_count=0;sell_fail_at=fail;
        s->cl.clCreateBuffer=sell_fail_create;
        i=lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]);
        s->cl.clCreateBuffer=create;
        if(!i || sell_create_count!=fail || !sell_mirror_empty(s) ||
           s->sell_builds!=builds || s->sell_calls!=calls ||
           s->sell_fallbacks!=falls+1 || s->spmv_scalar_calls!=scalar+1 ||
           s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizeof(y),
                     y,0,NULL,NULL)!=CL_SUCCESS || !matches(y,ref,N))goto done;
        /* A second call must not repeat the rejected allocation. */
        s->cl.clCreateBuffer=sell_fail_create;
        i=lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]);
        s->cl.clCreateBuffer=create;
        if(!i || sell_create_count!=fail || s->sell_fallbacks!=falls+2 ||
           s->spmv_scalar_calls!=scalar+2)goto done;
    }
    lis_opencl_sell_invalidate(s);
    if(!lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]) ||
       s->cl.clFinish(s->queue)!=CL_SUCCESS)goto done;
    /* Simulate an accepted, synchronized solve at the real publication
     * boundary. Retain the mirror separately from solve-local resources. */
    s->profile.accepted=1;
    lis_opencl_sell_cache_publish(s,1);
    if(!s->sell_cache.bytes)goto done;
    lis_opencl_sell_invalidate(s);
    for(i=0;i<N;++i){val[i]=3.;ref[i]=val[i]*x[i];}
    if(!lis_opencl_upload_matrix(s,2,val))goto done;
    calls=s->sell_calls;builds=s->sell_builds;refreshes=s->sell_refreshes;
    falls=s->sell_fallbacks;scalar=s->spmv_scalar_calls;hits=s->sell_cache_hits;
    sell_write_count=0;s->cl.clEnqueueWriteBuffer=sell_fail_write;
    i=lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]);
    s->cl.clEnqueueWriteBuffer=write;
    if(!i || sell_write_count!=1 || !sell_mirror_empty(s) ||
       s->sell_cache_hits!=hits+1 || s->sell_calls!=calls ||
       s->sell_builds!=builds || s->sell_refreshes!=refreshes ||
       s->sell_fallbacks!=falls+1 || s->spmv_scalar_calls!=scalar+1 ||
       s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizeof(y),
                  y,0,NULL,NULL)!=CL_SUCCESS || !matches(y,ref,N))goto done;
    lis_opencl_sell_cache_publish(s,1);
    if(!sell_mirror_empty(s))goto done;
    /* New attempt can rebuild and return correct changed values. */
    lis_opencl_sell_invalidate(s);
    if(!lis_opencl_spmv_device(s,N,s->buffers[3],s->buffers[4]) ||
       s->sell_builds!=builds+1 || s->sell_calls!=calls+1 ||
       s->cl.clEnqueueReadBuffer(s->queue,s->buffers[4],CL_TRUE,0,sizeof(y),
                  y,0,NULL,NULL)!=CL_SUCCESS || !matches(y,ref,N))goto done;
    puts("PASS: SELL four allocation failures and cached refresh-write rollback");
    ok=1;
done:
    s->cl.clCreateBuffer=create;s->cl.clEnqueueWriteBuffer=write;
    lis_opencl_sell_invalidate(s);
    lis_opencl_sell_cache_release(&s->cl,&s->sell_cache);
    s->profile.accepted=accepted;s->cache_allowed=allowed;
    s->spmv_policy=previous;s->sell_c=old_c;s->sell_sigma=old_sigma;
    return ok;
}



/* Direct device coefficient witness, independent of the full solver.
 * Unsorted duplicate factor entries are intentional. The host builder
 * supplies a restricted pattern; device results must match its FP64
 * coefficients, and a deliberately narrow pattern must be rejected. */
static int test_isai_device_refresh(lis_opencl_state *s)
{
    enum { N=4,CAP=4 };
    int lower[]={0,1,3,2},upper[]={2,3,1,0};
    int a0[]={0,1},a1[]={1,0,1},a2[]={0,2};
    int b0[]={3,1},b1[]={3,2,3},b2[]={3};
    double l0[]={-.2,.0},l1[]={.12,-.3,.04},l2[]={-.21,.17};
    double u0[]={.31,-.2},u1[]={-.1,.23,.05},u2[]={.19};
    int *li[]={NULL,a0,a1,a2},*ui[]={b0,b1,b2,NULL};
    double *lv[]={NULL,l0,l1,l2},*uv[]={u0,u1,u2,NULL};
    double d[]={.5,.75,.625,.8},ref[N*CAP],got[N*CAP];
    int mp[N+1],mj[N*CAP],dp[]={0,1,2,3,4},dj[]={0,1,2,3};
    uint64_t work,spent;cl_mem ptr=NULL,idx=NULL,out=NULL;
    int ok=0,k;
    for(k=0;k<2;++k) {
        const int *counts=k?upper:lower;
        int *const *indices=k?ui:li;double *const *values=k?uv:lv;
        if(!lis_native_isai_rows(N,k,CAP,0.,counts,indices,values,d,mp,mj,ref,&work))goto done;
        ptr=lis_opencl_const_buffer(s,sizeof(mp),mp);
        idx=lis_opencl_const_buffer(s,(size_t)mp[N]*sizeof(int),mj);
        if(!ptr || !idx || !lis_native_isai_device_factor(s,N,k,CAP,mp[N],1e-12,counts,indices,values,d,
           ptr,idx,LIS_NATIVE_ISAI_BYTES,&spent,&out) || !spent || spent>LIS_NATIVE_ISAI_WORK ||
           s->cl.clEnqueueReadBuffer(s->queue,out,CL_TRUE,0,(size_t)mp[N]*sizeof(double),got,0,NULL,NULL)!=CL_SUCCESS ||
           !matches(got,ref,mp[N]))goto done;
        s->cl.clReleaseMemObject(out);out=NULL;
        s->cl.clReleaseMemObject(ptr);ptr=NULL;s->cl.clReleaseMemObject(idx);idx=NULL;
        ptr=lis_opencl_const_buffer(s,sizeof(dp),dp);idx=lis_opencl_const_buffer(s,sizeof(dj),dj);
        if(!ptr || !idx || lis_native_isai_device_factor(s,N,k,CAP,N,.01,counts,indices,values,d,
           ptr,idx,LIS_NATIVE_ISAI_BYTES,&spent,&out) || out || !spent || s->disabled)goto done;
        s->cl.clReleaseMemObject(ptr);ptr=NULL;s->cl.clReleaseMemObject(idx);idx=NULL;
    }
    ok=1;
done:
    if(out)s->cl.clReleaseMemObject(out);
    if(ptr)s->cl.clReleaseMemObject(ptr);
    if(idx)s->cl.clReleaseMemObject(idx);
    return ok;
}
static int test_parilut_sparse(lis_opencl_state *s)
{
    enum {N=1024,NNZ=N*3,MAX=N*4};
    const int jp[]={0,1,2,0,1,3,0,2,3,1,2,3};
    const double av[]={1.,-.12,.15,.11,1.,-.13,-.14,1.,.12,.17,-.16,1.};
    int *p=NULL,*j=NULL,*op=NULL,*oj=NULL,*p2=NULL,*j2=NULL;
    double *a=NULL,*ov=NULL,*v2=NULL;
    int i,q,k,c,b,ok=0,nz,nz2;uint64_t work,work2;double defect,defect2,worst=0.;
    p=malloc((N+1)*sizeof(int));j=malloc(NNZ*sizeof(int));a=malloc(NNZ*sizeof(double));
    op=malloc((N+1)*sizeof(int));oj=malloc(MAX*sizeof(int));ov=malloc(MAX*sizeof(double));
    p2=malloc((N+1)*sizeof(int));j2=malloc(MAX*sizeof(int));v2=malloc(MAX*sizeof(double));
    if(!p||!j||!a||!op||!oj||!ov||!p2||!j2||!v2)goto done;
    for(i=0;i<N;++i){
        p[i]=3*i;b=i/4*4;
        for(q=0;q<3;++q){j[3*i+q]=b+jp[(i%4)*3+q];a[3*i+q]=av[(i%4)*3+q];}
    }
    p[N]=NNZ;
    for(i=0;i<MAX;++i)ov[i]=123.;
    if(lis_opencl_parilut_sparse(s,N,NNZ,p,j,a,3,2,16,1,1e-12,1e-10,1e-10,
          NNZ,op,oj,ov,&nz,&work,&defect) || nz)goto done;
    for(i=0;i<MAX;++i)if(ov[i]!=123.)goto done;
    if(!lis_opencl_parilut_sparse(s,N,NNZ,p,j,a,3,2,16,1,1e-12,1e-10,1e-10,
          MAX,op,oj,ov,&nz,&work,&defect) ||
       !lis_opencl_parilut_sparse(s,N,NNZ,p,j,a,3,2,16,1,1e-12,1e-10,1e-10,
          MAX,p2,j2,v2,&nz2,&work2,&defect2) ||
       nz!=nz2 || nz<=NNZ || work!=work2 || work>LIS_NATIVE_ISAI_WORK ||
       memcmp(op,p2,(N+1)*sizeof(int)) || memcmp(oj,j2,(size_t)nz*sizeof(int)) ||
       !matches(ov,v2,nz))goto done;
    /* Independently check full A-LU in each four-row diagonal block.
     * Reject every coefficient outside its block (not merely restricted
     * pattern defect), and compare deterministic repeated construction. */
    for(b=0;b<N;b+=4){
        double A[16]={0},L[16]={0},U[16]={0};
        for(i=0;i<4;++i){
            L[i*4+i]=1.;
            for(q=p[b+i];q<p[b+i+1];++q)A[i*4+j[q]-b]=a[q];
            for(q=op[b+i];q<op[b+i+1];++q){
                c=oj[q]-b;if(c<0||c>=4)goto done;
                if(c<i)L[i*4+c]=ov[q];else U[i*4+c]=ov[q];
            }
        }
        for(i=0;i<4;++i)for(c=0;c<4;++c){
            double sum=0.;for(k=0;k<4;++k)sum+=L[i*4+k]*U[k*4+c];
            if(!isfinite(sum))goto done;
            worst=fmax(worst,fabs(A[i*4+c]-sum));
        }
    }
    if(worst>1e-10 || !isfinite(defect) || defect>1e-10)goto done;
    printf("PARILUT sparse rows=%d original=%d selected=%d full_defect=%.17g charged=%llu PASS\n",
        N,NNZ,nz,worst,(unsigned long long)work);
    puts("PARILUT sparse deterministic repeat and capacity rejection PASS");ok=1;
done:
    free(p);free(j);free(a);free(op);free(oj);free(ov);free(p2);free(j2);free(v2);return ok;
}
static int test_parilu0_numeric(lis_opencl_state *s)
{
    enum { N=6,NNZ=N*N };
    int p[N+1],j[NNZ],i,k,t;
    double a[NNZ],out[NNZ],lu[NNZ],defect;
    uint64_t work;
    for(i=0;i<N;++i){
        p[i]=i*N;
        for(k=0;k<N;++k){
            j[i*N+k]=k;
            a[i*N+k]=i==k?1.:.04*sin((i+1.)*(k+2.));
            out[i*N+k]=123.;
        }
    }
    p[N]=NNZ;
    if(lis_opencl_parilu0_numeric(s,N,NNZ,p,j,a,1,1e-10,0.,out,&work,&defect))return 0;
    for(i=0;i<NNZ;++i)if(out[i]!=123.)return 0;
    if(!lis_opencl_parilu0_numeric(s,N,NNZ,p,j,a,32,1e-10,1e-12,out,&work,&defect) ||
       work>LIS_NATIVE_ISAI_WORK || !isfinite(defect) || defect>1e-12)return 0;
    /* Independent serial Doolittle factorization on the full pattern. */
    memcpy(lu,a,sizeof(a));
    for(k=0;k<N;++k)for(i=k+1;i<N;++i){
        lu[i*N+k]/=lu[k*N+k];
        for(t=k+1;t<N;++t)lu[i*N+t]-=lu[i*N+k]*lu[k*N+t];
    }
    if(!matches(out,lu,NNZ))return 0;
    printf("PARILU0 dense factor coefficients=%d defect=%.17g charged=%llu PASS\n",
        NNZ,defect,(unsigned long long)work);
    for(i=0;i<NNZ;++i)out[i]=123.;
    j[1]=j[0];
    if(lis_opencl_parilu0_numeric(s,N,NNZ,p,j,a,32,1e-10,1e-12,out,&work,&defect))return 0;
    j[1]=1;a[0]=0.;
    if(lis_opencl_parilu0_numeric(s,N,NNZ,p,j,a,32,1e-10,1e-12,out,&work,&defect))return 0;
    for(i=0;i<NNZ;++i)if(out[i]!=123.)return 0;
    puts("PARILU0 invalid pattern, pivot and insufficient sweep rejection PASS");
    /* Valid initial pivots, but row 1 loses its pivot during the actual
     * device sweep. Its earlier off-diagonal entry was already written.
     * The status check must reject the entire buffer, not publish a prefix. */
    {
        const int sp[]={0,2,4},sj[]={0,1,0,1};
        const double sa[]={1.,1.,1.,1.};
        double rejected[]={123.,123.,123.,123.};
        if(lis_opencl_parilu0_numeric(s,2,4,sp,sj,sa,2,1e-10,1.,rejected,&work,&defect) || !work)return 0;
        for(i=0;i<4;++i)if(rejected[i]!=123.)return 0;
    }
    puts("PARILU0 device partial sweep rejection preserves output PASS");
    return 1;
}
/* Independent block action witness: r=B*x, where B is the
 * diagonal block part of a matrix with nonzero off-block couplings. */
static int test_block_jacobi(lis_opencl_state *s)
{
    enum {N=12,NNZ=N*N};
    int p[N+1],j[NNZ],i,k,bs,alias,ok=0;
    double a[NNZ],rhs[N],want[N],got[N];
    cl_mem in=NULL,out=NULL;cl_int err;
    in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!in || err!=CL_SUCCESS)goto done;
    out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!out || err!=CL_SUCCESS)goto done;
    for(bs=3;bs<=6;bs+=3){
        for(i=0;i<N;++i){
            p[i]=i*N;want[i]=sin(.3*(i+1));
            for(k=0;k<N;++k){
                j[i*N+k]=k;
                a[i*N+k]=i==k?4.+.125*i:i/bs==k/bs?-.25/(1.+abs(i-k)):.01/(1.+abs(i-k));
            }
        }
        p[N]=NNZ;
        for(i=0;i<N;++i){
            rhs[i]=0.;
            for(k=i-i%bs;k<i-i%bs+bs;++k)rhs[i]+=a[i*N+k]*want[k];
        }
        if(!lis_opencl_block_jacobi_setup(s,N,NNZ,p,j,a,bs) ||
           s->fsai.nnz!=N*(bs+1)/2)goto done;
        for(alias=0;alias<2;++alias){
            cl_mem dst=alias?in:out;
            if(s->cl.clEnqueueWriteBuffer(s->queue,in,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
               !lis_opencl_fsai_apply(s,N,in,dst) ||
               s->cl.clEnqueueReadBuffer(s->queue,dst,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
               !matches(got,want,N))goto done;
        }
        if(s->fsai.applies!=2 || s->fsai.launches!=4)goto done;
        lis_opencl_fsai_destroy(s);
        printf("BLOCK_JACOBI dof=%d inverse action and alias PASS\n",bs);
    }
    if(lis_opencl_block_jacobi_setup(s,N,NNZ,p,j,a,4) || s->fsai.ready)goto done;
    a[1]+=.125;
    if(lis_opencl_block_jacobi_setup(s,N,NNZ,p,j,a,3) || s->fsai.ready)goto done;
    a[1]=a[N]=10.;
    if(lis_opencl_block_jacobi_setup(s,N,NNZ,p,j,a,6) || s->fsai.ready)goto done;
    puts("BLOCK_JACOBI invalid size, asymmetric and local non-SPD rejection PASS");
    ok=1;
done:
    lis_opencl_fsai_destroy(s);
    if(in)s->cl.clReleaseMemObject(in);
    if(out)s->cl.clReleaseMemObject(out);
    return ok;
}
/* Independent dense product only on tiny manufactured test matrices.
 * Check retained entries of L*U, exact chain, dropped fill on a cycle,
 * alias, rejection, and transactional host action. */
static int test_block_ilu0_host(void)
{
    enum {MAX=24};
    int bs,cycle,n,i,j,k,bi,bj,nb=4,nz,ok=0,p[MAX+1],idx[MAX*MAX];
    double a[MAX*MAX],A[MAX][MAX],L[MAX][MAX],U[MAX][MAX],M[MAX][MAX];
    double rhs[MAX],want[MAX],got[MAX],alias[MAX],saved[MAX];
    lis_opencl_block_ilu0 f={0},rejected={0};
    for(bs=3;bs<=6;bs+=3)for(cycle=0;cycle<2;++cycle){
        double outside=0.;
        n=nb*bs;nz=0;
        memset(A,0,sizeof(A));memset(L,0,sizeof(L));memset(U,0,sizeof(U));
        for(i=0;i<n;++i){
            bi=i/bs;p[i]=nz;want[i]=sin(.27*(i+1))+.1;
            for(j=0;j<n;++j){
                double v;
                bj=j/bs;
                if(bi==bj){
                    v=i==j?3.+.1*(i%bs):.05*(1+i%bs)-.03*(j%bs);
                    if(bi==0 && i==0 && j==0)v=.125;
                    if(bi==0 && i==1 && j==0)v=2.;
                    if(bi==0 && i==0 && j==1)v=1.;
                }else if(abs(bi-bj)==1 || (cycle && abs(bi-bj)==nb-1)){
                    v=(bi<bj?.04:-.025)*(1.+.1*(i%bs)+.03*(j%bs));
                    if(i%bs==0 && j%bs==bs-1)v=0.; /* incomplete scalar block */
                }else continue;
                if(v!=0.){idx[nz]=j;a[nz++]=v;A[i][j]=v;}
            }
        }
        p[n]=nz;
        if(!lis_opencl_block_ilu0_build(&f,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK) ||
           f.nnzb!=(cycle?12:10) || f.swaps<1 || !f.work ||
           (!!f.dropped)!=cycle)goto done;
        for(bi=0;bi<nb;++bi){
            for(i=0;i<bs;++i)L[bi*bs+i][bi*bs+i]=1.;
            for(k=f.p[bi];k<f.p[bi+1];++k){
                bj=f.j[k];
                if((k>f.p[bi] && bj<=f.j[k-1]) || bj<0 || bj>=nb)goto done;
                for(i=0;i<bs;++i)for(j=0;j<bs;++j){
                    if(bj<bi)L[bi*bs+i][bj*bs+j]=f.v[(size_t)k*bs*bs+i*bs+j];
                    else U[bi*bs+i][bj*bs+j]=f.v[(size_t)k*bs*bs+i*bs+j];
                }
            }
        }
        for(i=0;i<n;++i){
            rhs[i]=0.;
            for(j=0;j<n;++j){
                double v=0.;
                for(k=0;k<n;++k)v+=L[i][k]*U[k][j];
                M[i][j]=v;
                bi=i/bs;bj=j/bs;
                if(bi==bj || abs(bi-bj)==1 || (cycle && abs(bi-bj)==nb-1)){
                    if(!isfinite(v) || fabs(v-A[i][j])>1e-10*fmax(1.,fabs(A[i][j])))goto done;
                }else{
                    if(!isfinite(v))goto done;
                    outside=fmax(outside,fabs(v));
                }
                rhs[i]+=(cycle?M[i][j]:A[i][j])*want[j];
            }
        }
        if((cycle && !(outside>1e-8)) || (!cycle && outside>1e-12))goto done;
        memcpy(alias,rhs,(size_t)n*sizeof(double));
        memcpy(saved,rhs,(size_t)n*sizeof(double));
        if(!lis_opencl_block_ilu0_apply_host(&f,rhs,got) || !matches(got,want,n) ||
           memcmp(saved,rhs,(size_t)n*sizeof(double)) ||
           !lis_opencl_block_ilu0_apply_host(&f,alias,alias) || !matches(alias,want,n))goto done;
        for(i=0;i<n;++i)got[i]=99.;
        rhs[n-1]=NAN;
        if(lis_opencl_block_ilu0_apply_host(&f,rhs,got))goto done;
        for(i=0;i<n;++i)if(got[i]!=99.)goto done;
        if(lis_opencl_block_ilu0_build(&f,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK))goto done;
        if(lis_opencl_block_ilu0_build(&rejected,n,nz,p,idx,a,bs,1) || rejected.p)goto done;
        printf("BLOCK_ILU0_HOST dof=%d cycle=%d blocks=%d nnzb=%d dropped=%llu work=%llu outside=%.17g PASS\n",
            bs,cycle,f.blocks,f.nnzb,(unsigned long long)f.dropped,(unsigned long long)f.work,outside);
        lis_opencl_block_ilu0_free(&f);
        /* Reject noncanonical, nonfinite, zero and ill-conditioned
         * leading diagonal blocks, leaving the output unpublished. */
        i=idx[1];idx[1]=idx[0];
        if(lis_opencl_block_ilu0_build(&rejected,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK) || rejected.p)goto done;
        idx[1]=i;
        {double v=a[0];a[0]=NAN;
         if(lis_opencl_block_ilu0_build(&rejected,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK) || rejected.p)goto done;
         a[0]=v;}
        for(i=0;i<bs;++i)for(k=p[i];k<p[i+1];++k)if(idx[k]<bs)a[k]=0.;
        if(lis_opencl_block_ilu0_build(&rejected,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK) || rejected.p)goto done;
        for(i=0;i<bs;++i)for(k=p[i];k<p[i+1];++k)if(idx[k]==i)a[k]=i==0?1e-10:1.;
        if(lis_opencl_block_ilu0_build(&rejected,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK) || rejected.p)goto done;
    }
    puts("PASS: sparse block ILU0 host exact-chain, dropped-fill, alias, work and numeric rejection");
    ok=1;
done:
    lis_opencl_block_ilu0_free(&f);lis_opencl_block_ilu0_free(&rejected);return ok;
}

/* Independent host action compared with actual OpenCL levels on a
 * diamond (width two) and a chain (width one), including alias. */
static int test_block_ilu0_device(lis_opencl_state *s)
{
    enum {MAX=24};
    int bs,shape,n,i,j,k,bi,bj,nz,p[MAX+1],idx[MAX*MAX],ok=0,alias;
    int order[4],offset[5],levels,width;
    double a[MAX*MAX],rhs[MAX],want[MAX],got[MAX],copy[MAX];
    lis_opencl_block_ilu0 f={0};
    lis_opencl_block_ilu0_device d={0};
    cl_mem in=NULL,out=NULL;cl_int err;
    for(bs=3;bs<=6;bs+=3)for(shape=0;shape<2;++shape){
        n=4*bs;nz=0;
        for(i=0;i<n;++i){
            p[i]=nz;bi=i/bs;rhs[i]=sin(.32*(i+1))-.1;
            for(j=0;j<n;++j){
                double v;bj=j/bs;
                if(bi==bj){
                    v=i==j?3.+.15*(i%bs):.05*(1+i%bs)-.03*(j%bs);
                    if(bi==0 && i==0 && j==0)v=.125;
                    if(bi==0 && i==1 && j==0)v=2.;
                    if(bi==0 && i==0 && j==1)v=1.;
                }else if(shape?((bi==0 && (bj==1 || bj==2)) ||
                   (bj==0 && (bi==1 || bi==2)) ||
                   (bi==3 && (bj==1 || bj==2)) || (bj==3 && (bi==1 || bi==2))):
                   abs(bi-bj)==1){
                    v=(bi<bj?.04:-.025)*(1.+.1*(i%bs)+.03*(j%bs));
                    if(i%bs==0 && j%bs==bs-1)v=0.;
                }else continue;
                if(v!=0.){idx[nz]=j;a[nz++]=v;}
            }
        }
        p[n]=nz;
        if(!lis_opencl_block_ilu0_build(&f,n,nz,p,idx,a,bs,LIS_OPENCL_BLOCK_ILU0_WORK) ||
           !lis_opencl_block_ilu0_apply_host(&f,rhs,want) || f.swaps<1 ||
           lis_opencl_block_ilu0_schedule(&f,0,1,order,offset,&levels,&width) ||
           !lis_opencl_block_ilu0_device_setup(s,&f,&d))goto done;
        if(d.levels[0]!=(shape?3:4) || d.levels[1]!=(shape?3:4) ||
           d.width[0]!=(shape?2:1) || d.width[1]!=(shape?2:1))goto done;
        in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)n*sizeof(double),NULL,&err);
        if(!in || err!=CL_SUCCESS)goto done;
        out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,(size_t)n*sizeof(double),NULL,&err);
        if(!out || err!=CL_SUCCESS)goto done;
        if(lis_opencl_block_ilu0_device_apply(s,&d,n-1,in,out) || d.applies || d.launches)goto done;
        for(alias=0;alias<2;++alias){
            cl_mem dst=alias?in:out;
            if(s->cl.clEnqueueWriteBuffer(s->queue,in,CL_TRUE,0,(size_t)n*sizeof(double),rhs,0,NULL,NULL)!=CL_SUCCESS ||
               !lis_opencl_block_ilu0_device_apply(s,&d,n,in,dst) ||
               s->cl.clEnqueueReadBuffer(s->queue,dst,CL_TRUE,0,(size_t)n*sizeof(double),got,0,NULL,NULL)!=CL_SUCCESS ||
               !matches(got,want,n) || d.applies!=(size_t)(alias+1) ||
               d.launches!=(size_t)(alias+1)*(d.levels[0]+d.levels[1]))goto done;
            if(!alias && (s->cl.clEnqueueReadBuffer(s->queue,in,CL_TRUE,0,(size_t)n*sizeof(double),copy,0,NULL,NULL)!=CL_SUCCESS ||
               memcmp(copy,rhs,(size_t)n*sizeof(double))))goto done;
        }
        printf("BLOCK_ILU0_DEVICE dof=%d shape=%d levels=%d/%d width=%d/%d applications=%zu launches=%zu PASS\n",
            bs,shape,d.levels[0],d.levels[1],d.width[0],d.width[1],d.applies,d.launches);
        s->cl.clReleaseMemObject(in);in=NULL;s->cl.clReleaseMemObject(out);out=NULL;
        lis_opencl_block_ilu0_device_free(s,&d);lis_opencl_block_ilu0_free(&f);
        if(d.kernel || d.p || d.offset[0] || d.applies || d.launches)goto done;
    }
    ok=1;
done:
    if(in)s->cl.clReleaseMemObject(in);
    if(out)s->cl.clReleaseMemObject(out);
    lis_opencl_block_ilu0_device_free(s,&d);lis_opencl_block_ilu0_free(&f);return ok;
}

static int test_block_lu(lis_opencl_state *s)
{
    enum {N=12,NNZ=N*N};
    int p[N+1],j[NNZ],i,k,bs,alias,ok=0;
    double a[NNZ],rhs[N],want[N],got[N],b[6][6]={{0}},inv[6][6];
    cl_mem in=NULL,out=NULL;cl_int err;
    in=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!in || err!=CL_SUCCESS)goto done;
    out=s->cl.clCreateBuffer(s->context,CL_MEM_READ_WRITE,sizeof(rhs),NULL,&err);
    if(!out || err!=CL_SUCCESS)goto done;
    for(bs=3;bs<=6;bs+=3){
        int swaps=0;
        for(i=0;i<N;++i){
            p[i]=i*N;want[i]=sin(.3*(i+1));
            for(k=0;k<N;++k){
                j[i*N+k]=k;
                a[i*N+k]=i==k?3.:i/bs==k/bs?-.1/(1.+abs(i-k)):.02;
            }
        }
        p[N]=NNZ;
        for(i=0;i<N;i+=bs){
            a[i*N+i]=.125;a[(i+1)*N+i]=2.;a[i*N+i+1]=1.;
        }
        for(i=0;i<N;++i){
            rhs[i]=0.;
            for(k=i-i%bs;k<i-i%bs+bs;++k)rhs[i]+=a[i*N+k]*want[k];
        }
        for(i=0;i<bs;++i)for(k=0;k<bs;++k)b[i][k]=a[i*N+k];
        if(!lis_opencl_block_lu_inverse(bs,b,inv,&swaps) || swaps<1)goto done;
        if(!lis_opencl_block_lu_setup(s,N,NNZ,p,j,a,bs) || s->fsai.nnz!=N*bs ||
           !s->fsai.single_stage || s->fsai.csr[1][0] || s->fsai.csr[1][1] || s->fsai.csr[1][2])goto done;
        for(alias=0;alias<2;++alias){
            cl_mem dst=alias?in:out;
            if(s->cl.clEnqueueWriteBuffer(s->queue,in,CL_TRUE,0,sizeof(rhs),rhs,0,NULL,NULL)!=CL_SUCCESS ||
               !lis_opencl_fsai_apply(s,N,in,dst) ||
               s->cl.clEnqueueReadBuffer(s->queue,dst,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
               !matches(got,want,N) || s->fsai.applies!=(size_t)(alias+1) ||
               s->fsai.launches!=(size_t)(alias+1))goto done;
            if(!alias && (s->cl.clEnqueueReadBuffer(s->queue,in,CL_TRUE,0,sizeof(got),got,0,NULL,NULL)!=CL_SUCCESS ||
                          memcmp(got,rhs,sizeof(rhs))))goto done;
        }
        if(s->fsai.applies!=2 || s->fsai.launches!=2)goto done;
        lis_opencl_fsai_destroy(s);
        if(s->fsai.single_stage || s->fsai.ready)goto done;
        printf("BLOCK_LU_SINGLE_SPMV dof=%d disjoint=1 alias=1 PASS\n",bs);
        for(k=0;k<bs;++k)a[N+k]=a[k];
        if(lis_opencl_block_lu_setup(s,N,NNZ,p,j,a,bs) || s->fsai.ready)goto done;
        memset(b,0,sizeof(b));for(i=0;i<bs;++i)b[i][i]=1.;
        b[0][0]=1e-10;swaps=0;
        if(lis_opencl_block_lu_inverse(bs,b,inv,&swaps))goto done;
        printf("BLOCK_LU dof=%d pivot action alias singular and ill-conditioned rejection PASS\n",bs);
    }
    ok=1;
done:
    lis_opencl_fsai_destroy(s);
    if(in)s->cl.clReleaseMemObject(in);
    if(out)s->cl.clReleaseMemObject(out);
    return ok;
}
static int test_fsai_parallel(void)
{
#ifdef _OPENMP
    enum { N=257,W=17,MAX=N*W,CAP=8 };
    int *p=NULL,*j=NULL,*g0=NULL,*g1=NULL,*p0=NULL,*p1=NULL,i,k,nz=0,cap,threads,actual,ok=0;
    double *a=NULL,*v0=NULL,*v1=NULL;
    uint64_t w0,w1;
    p=malloc((N+1)*sizeof(int));j=malloc(MAX*sizeof(int));a=malloc(MAX*sizeof(double));
    p0=malloc((N+1)*sizeof(int));p1=malloc((N+1)*sizeof(int));
    g0=malloc(N*CAP*sizeof(int));g1=malloc(N*CAP*sizeof(int));
    v0=malloc(N*CAP*sizeof(double));v1=malloc(N*CAP*sizeof(double));
    if(!p||!j||!a||!p0||!p1||!g0||!g1||!v0||!v1)goto done;
    for(i=0;i<N;++i){
        p[i]=nz;
        for(k=i>8?i-8:0;k<N && k<=i+8;++k){
            if(k!=i && (i+k)%5==0)continue;
            j[nz]=k;a[nz++]=k==i?8.+.01*i:-.25/(1.+abs(i-k));
        }
    }
    p[N]=nz;
    for(cap=1;cap<=CAP;cap=cap==1?3:cap==3?8:9){
        if(!lis_opencl_fsai_build_parallel(N,nz,p,j,a,cap,p0,g0,v0,&w0,1,&actual) || actual!=1)goto done;
        for(threads=2;threads<=4;threads+=2){
            if(!lis_opencl_fsai_build_parallel(N,nz,p,j,a,cap,p1,g1,v1,&w1,threads,&actual) ||
               actual!=threads || w0!=w1 || memcmp(p0,p1,(N+1)*sizeof(int)) ||
               memcmp(g0,g1,(size_t)p0[N]*sizeof(int)) ||
               memcmp(v0,v1,(size_t)p0[N]*sizeof(double)))goto done;
            printf("FSAI parallel cap=%d threads=%d coefficients=%d work=%llu bitwise PASS\n",
                cap,actual,p0[N],(unsigned long long)w1);
        }
    }
    a[1]+=.125;
    if(lis_opencl_fsai_build_parallel(N,nz,p,j,a,3,p1,g1,v1,&w1,4,&actual))goto done;
    a[1]-=.125;
    if(lis_opencl_fsai_build_parallel(N,nz,p,j,a,3,p1,g1,v1,&w1,17,&actual))goto done;
    ok=1;
done:
    free(p);free(j);free(a);free(p0);free(p1);free(g0);free(g1);free(v0);free(v1);return ok;
#else
    return 0;
#endif
}
int main(int argc, char **argv)
{
    int ptr[] = {0, 2, 2, 4, 5};
    int idx[] = {0, 2, 1, 3, 3};
    double val[] = {2, -1, 3, 4, -2};
    double x[] = {1, 2, 3, 4};
    double y[] = {99, 99, 99, 99};
    const double first[] = {-1, 0, 22, -8};
    const double changed_x[] = {3, 0, 22, -8};
    const double changed_val[] = {9, 0, 22, -8};
    const double changed_idx[] = {10, 0, 22, -8};
    const double changed_ptr[] = {12, -2, 22, -8};
    const int ptr2[] = {0, 1, 2};
    const int idx2[] = {0, 1};
    const double val2[] = {5, 6}, x2[] = {2, 3}, exp2[] = {10, 18};
    lis_opencl_state s = {0};
    lis_opencl_device selected;
    cl_context context;
    cl_kernel kernel;
    cl_mem buffers[5];
    int rc = 1;

    CHECK(test_ndrange_grouping());
    CHECK(test_upload_modes());
    if(argc==2 && !strcmp(argv[1],"--upload-test"))return 0;
    CHECK(!lis_opencl_csr_spmv_cached(&s, 0, 0, ptr, idx, val, x, y));
    CHECK(y[0] == 99);
    /* Pure policy tests, including the exact auto threshold. */
    {
        lis_opencl_state policy={0};
        policy.sizes[1]=127*sizeof(cl_int);
        CHECK(!lis_opencl_spmv_wants_group(&policy,2));
        policy.spmv_policy=2;
        CHECK(!lis_opencl_spmv_wants_group(&policy,2));
        policy.sizes[1]=128*sizeof(cl_int);
        CHECK(lis_opencl_spmv_wants_group(&policy,2));
        policy.spmv_policy=0;
        CHECK(!lis_opencl_spmv_wants_group(&policy,2));
        policy.spmv_policy=1;
        CHECK(lis_opencl_spmv_wants_group(&policy,2));
        CHECK(!lis_opencl_spmv_wants_group(&policy,0));
        CHECK(!lis_opencl_spmv_wants_group(NULL,2));
        {
            int irregular[]={0,0,1,9,17,25,153};
            CHECK(lis_opencl_spmv_vector_width(irregular,6,128)==8);
            CHECK(lis_opencl_spmv_vector_width(irregular,6,4)==4);
            policy.spmv_policy=3;
            CHECK(!lis_opencl_spmv_allows_fusion(&policy,6));
        }
        puts("PASS: adaptive SpMV policy boundaries");
        {
            double t[4]={1.0,0.5,0.8,-1};
            CHECK(lis_opencl_spmv_tune_choice(t,2)==1);
            t[1]=0.79;
            CHECK(lis_opencl_spmv_tune_choice(t,2)==2);
            t[1]=NAN;t[0]=0.2;
            CHECK(lis_opencl_spmv_tune_choice(t,2)==0);
            t[2]=-1;
            CHECK(lis_opencl_spmv_tune_choice(t,2)==2);
            t[2]=0.8;t[3]=0.1;
            CHECK(lis_opencl_spmv_tune_choice(t,2)==3);
            CHECK(lis_opencl_spmv_tune_median(3,1,2)==2);
            CHECK(lis_opencl_spmv_tune_median(3,2,1)==2);
            CHECK(lis_opencl_spmv_tune_median(0,2,1)<0);
            puts("PASS: measured SpMV tuning selection");
        }
    }
    /* Allocation arithmetic must also work on 32-bit hosts. Exercise the
     * actual size_t boundary without allocating large arrays. */
    {
        size_t bytes=123, item=sizeof(cl_device_id);
        uintmax_t limit=SIZE_MAX/item;
        CHECK(lis_opencl_size_mul(0,item,&bytes) && bytes==0);
        CHECK(lis_opencl_size_mul(1,item,&bytes) && bytes==item);
        CHECK(lis_opencl_size_mul(limit,item,&bytes) && bytes==(size_t)limit*item);
        if(limit<UINTMAX_MAX) {
            bytes=123;
            CHECK(!lis_opencl_size_mul(limit+1,item,&bytes) && bytes==123);
        }
        CHECK(lis_opencl_size_mul(SIZE_MAX,1,&bytes) && bytes==SIZE_MAX);
        bytes=123;
        CHECK(!lis_opencl_size_mul(SIZE_MAX,2,&bytes) && bytes==123);
        CHECK(lis_opencl_size_mul(UINTMAX_MAX,0,&bytes) && bytes==0);
        CHECK(!lis_opencl_size_mul(1,item,NULL));
        if((uintmax_t)UINT32_MAX<=limit)
            CHECK(lis_opencl_size_mul(UINT32_MAX,item,&bytes) && bytes==(size_t)UINT32_MAX*item);
        else
            CHECK(!lis_opencl_size_mul(UINT32_MAX,item,&bytes));
        puts("PASS: checked OpenCL allocation sizes");
    }
    /* Version policy regressions run even without a GPU. */
    {
        cl_bool little;
        uint32_t v=1;
        CHECK(lis_opencl_host_layout(&little));
        CHECK(little==(*(const unsigned char *)&v==1?CL_TRUE:CL_FALSE));
    }
    CHECK(lis_opencl_language_bit(3, 1) == LIS_CL_C31);
    CHECK(lis_opencl_language_bit(3, 0) == LIS_CL_C30);
    CHECK(lis_opencl_language_bit(2, 0) == LIS_CL_C20);
    CHECK(lis_opencl_language_bit(1, 2) == LIS_CL_C12);
    CHECK(lis_opencl_language_bit(2, 2) == 0);
    CHECK(lis_opencl_choose_language(LIS_CL_C31 | LIS_CL_C30 | LIS_CL_C12, 120) == 310);
    CHECK(lis_opencl_choose_language(LIS_CL_C30 | LIS_CL_C12, 120) == 300);
    CHECK(lis_opencl_choose_language(LIS_CL_C20 | LIS_CL_C12, 120) == 200);
    CHECK(lis_opencl_choose_language(LIS_CL_C12, 120) == 120);
    CHECK(lis_opencl_choose_language(LIS_CL_C30 | LIS_CL_C12, 310) == 0);
    CHECK(lis_opencl_choose_language(LIS_CL_C20 | LIS_CL_C12, 300) == 0);
    CHECK(lis_opencl_choose_language(0, 120) == 0);
    CHECK(strcmp(lis_opencl_build_option(310), "-cl-std=CL3.1") == 0);
    CHECK(strcmp(lis_opencl_build_option(300), "-cl-std=CL3.0") == 0);
    CHECK(strcmp(lis_opencl_build_option(200), "-cl-std=CL2.0") == 0);
    CHECK(strcmp(lis_opencl_build_option(120), "-cl-std=CL1.2") == 0);
    CHECK(lis_opencl_build_option(312) == NULL);
    CHECK(lis_opencl_half_value(0x3c00)==1.0);
    CHECK(lis_opencl_half_value(0xb800)==-0.5);
    CHECK(lis_opencl_half_value(1)==ldexp(1.0,-24));
    CHECK(signbit(lis_opencl_half_value(0x8000)));
    CHECK(isinf(lis_opencl_half_value(0x7c00)));
    CHECK(isnan(lis_opencl_half_value(0x7e00)));
    CHECK(lis_opencl_trial_budget(1000,NULL)==256);
    CHECK(lis_opencl_trial_deadline(NULL,10)==0);
    CHECK(lis_opencl_trial_deadline("0",10)==0);
    CHECK(lis_opencl_trial_deadline("2.5",10)==12.5);
    CHECK(lis_opencl_trial_deadline("-1",10)<0);
    CHECK(lis_opencl_trial_deadline("nan",10)<0);
    CHECK(lis_opencl_trial_deadline("2s",10)<0);
    CHECK(lis_opencl_trial_deadline("1",-1)<0);
    CHECK(!lis_opencl_trial_expired(0));
    CHECK(lis_opencl_trial_budget(12,NULL)==12);
    CHECK(lis_opencl_trial_budget(1000,"0")==1000);
    CHECK(lis_opencl_trial_budget(1000,"001")==1);
    CHECK(lis_opencl_trial_budget(12,"1000")==12);
    CHECK(lis_opencl_trial_budget(1000,"2147483647")==1000);
    CHECK(!lis_opencl_trial_budget(1000,"2147483648"));
    CHECK(!lis_opencl_trial_budget(1000,"999999999999999999999"));
    CHECK(!lis_opencl_trial_budget(1000,""));
    CHECK(!lis_opencl_trial_budget(1000,"-1"));
    CHECK(!lis_opencl_trial_budget(1000," 1"));
    CHECK(!lis_opencl_trial_budget(1000,"1x"));
    CHECK(!lis_opencl_trial_budget(0,NULL));
    CHECK(!lis_opencl_trial_budget(INT_MAX,NULL));
    CHECK(test_sell_tune_retry_policy());
    puts("PASS: FP64 SELL bounded retry policy and scratch limit");
    CHECK(test_sell_tune_evidence());
    puts("PASS: FP64 SELL tuning scale, cancellation, zero and nonfinite evidence");
    CHECK(test_sell_host_refresh());
    puts("PASS: host SELL numeric refresh equals fresh packing (54 updates)");
    CHECK(test_isai_rows());
    CHECK(test_detached_ilu_cleanup());
    puts("PASS: detached ILU ownership and idempotent cleanup");
    CHECK(test_block_ilu0_host());
#ifdef _OPENMP
    CHECK(test_fsai_parallel());
#endif
    CHECK(test_command_policy());
    CHECK(test_multi_policy());
    CHECK(test_multi_publish());
    puts("PASS: FP64 multi-device publication rejects nonfinite slices (host)");
    CHECK(!lis_opencl_generic_allowed(0,0,NULL,0,0));
    CHECK(!lis_opencl_generic_allowed(0,0,"1",1,0));
    CHECK(!lis_opencl_generic_allowed(1,0,NULL,0,0));
    CHECK(!lis_opencl_generic_allowed(1,0,"invalid",0,0));
    CHECK(lis_opencl_generic_allowed(1,0,"1",0,0));
    CHECK(lis_opencl_generic_allowed(1,0,NULL,1,0));
    CHECK(!lis_opencl_generic_allowed(1,1,"1",1,0));
    CHECK(lis_opencl_generic_allowed(0,0,NULL,0,1));
    CHECK(!lis_opencl_generic_allowed(1,1,"1",1,1));
    puts("PASS: generic SpMV opt-in, scope and CPU-only priority");
    CHECK(lis_opencl_device_better(200,200,16,200,200,1));
    CHECK(!lis_opencl_device_better(200,200,1,200,200,16));
    CHECK(!lis_opencl_device_better(200,200,16,200,200,16));
    CHECK(!lis_opencl_device_better(200,200,64,300,300,1));
    CHECK(lis_opencl_device_better(120,300,1,120,200,64));
    CHECK(lis_opencl_device_better(120,120,1,120,120,0));
    CHECK(!lis_opencl_device_better(120,120,0,120,120,1));
    puts("PASS: capability-first device ranking and CU tie-break");
    CHECK(lis_opencl_mpi_recycle_workspace_ok(4,6,12,8,3));
    CHECK(lis_opencl_mpi_recycle_workspace_ok(2,6,12,8,3));
    CHECK(!lis_opencl_mpi_recycle_workspace_ok(4,3,12,8,3));
    CHECK(!lis_opencl_mpi_recycle_workspace_ok(4,6,12,8,8));
    CHECK(!lis_opencl_mpi_recycle_workspace_ok(INT_MAX,INT_MAX,INT_MAX,128,127));
    puts("PASS: MPI recycle payload bound includes ghosts and detached candidates");
    CHECK(test_profile_accounting());
#ifdef LIS_CL_CONTEXT_CACHE
    CHECK(test_context_cache());
    CHECK(test_idle_cache_budget());
    CHECK(test_recycle_idle_budget());
    CHECK(test_precon_decision_idle());
    {
        unsigned char dst[5]={9,9,9,9,9},src[5]={1,2,3,4,5};
        size_t used=0;
        CHECK(lis_opencl_precon_key_append(NULL,&used,LIS_OPENCL_PRECON_KEY_MAX,src,4));
        CHECK(used==4);used=0;
        CHECK(lis_opencl_precon_key_append(dst,&used,4,src,3));
        CHECK(!lis_opencl_precon_key_append(dst,&used,4,src,2));
        CHECK(used==3 && dst[3]==9 && dst[4]==9);
        CHECK(!lis_opencl_precon_key_append(dst,&used,4,NULL,1));
        CHECK(lis_opencl_precon_key_append(dst,&used,4,src+3,1));
        CHECK(used==4 && !memcmp(dst,src,4) && dst[4]==9);
    }
    puts("PASS: adaptive key serialization bounded by actual allocation");
    puts("PASS: adaptive decision cache ownership and combined payload limit (mock)");
    puts("PASS: exclusive recycle cache ownership and idle budget eviction (mock)");
    puts("PASS: exclusive context ownership and exact/structural tuning cache invalidation (mock)");
#endif
    puts("PASS: optional host phase profiling accounting");
    CHECK(test_api_version_reports());
    puts("PASS: OpenCL API version reports (legacy and modern ICDs)");
    CHECK(test_discovery_failure());
    puts("PASS: failed OpenCL discovery cached only within its state (mock)");
    CHECK(test_optional_failure());
    CHECK(test_optional_enqueue_boundary());
    puts("PASS: optional enqueue fallback boundary (mock)");
    puts("PASS: optional program build failure isolated (mock)");
    CHECK(test_ilu_record_policy());
    CHECK(test_ilu_adaptive_modes());
    puts("PASS: four-way ILU eligibility, mode isolation and CPU proxy policy");
    CHECK(test_ilu_hybrid_plan());
    puts("PASS: hybrid ILU narrow/wide segmentation");
    CHECK(test_ilu_batch_dispatch());
    puts("PASS: ILU batch dispatch and command-buffer priority (mock)");
    puts("PASS: OpenCL language selection policy and binary16 decoding");
    puts("PASS: command-buffer sync chain and event policy (mock)");
    CHECK(test_block_cg_checkpoint());
    puts("PASS: block CG physical checkpoint policy");
    if (argc == 2 && !strcmp(argv[1], "--policy-only")) { rc = 0; goto done; }
    if(argc==2 && !strcmp(argv[1],"--multi-only")) {
        CHECK(test_multi_runtime(1));rc=0;goto done;
    }

    if (!lis_cl_load(&s.cl)) {
        CHECK(!lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
        CHECK(s.disabled && !s.cl.handle && y[0] == 99);
        puts("SKIP: OpenCL runtime unavailable; CPU fallback contract checked");
        rc = 77;
        goto done;
    }
    selected = lis_opencl_select_gpu(&s.cl);
    if (!selected.device) {
        CHECK(!lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
        CHECK(s.disabled && !s.cl.handle && y[0] == 99);
        puts("SKIP: no compatible GPU; CPU fallback contract checked");
        rc = 77;
        goto done;
    }
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(s.api_version == selected.api_version);
    CHECK(s.c_version == selected.c_version);
    if(argc==2 && !strcmp(argv[1],"--resident-block-primitives")) {
        CHECK(test_resident_block_primitives(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--block-sell-only")) {
        CHECK(test_block_sell());rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--spmm-only")) {
        CHECK(test_spmm_staged());rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--block-ilu0-device")) {
        CHECK(test_block_ilu0_device(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--block-lu-only")) {
        CHECK(test_block_lu(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--block-jacobi-only")) {
        CHECK(test_block_jacobi(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--parilut-sparse")) {
        CHECK(test_parilut_sparse(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--parilu0-only")) {
        CHECK(test_parilu0_numeric(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--isai-refresh-only")) {
        CHECK(test_isai_device_refresh(&s));
        puts("PASS: device ISAI refresh coefficients and defect rejection");
        rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--isai-retry-only")) {
        CHECK(test_isai_setup_retry(&s));
        puts("PASS: ISAI allocation rollback and retry");rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--tns-only")) {
        CHECK(test_tns_polynomial(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--fsai-only")) {
        CHECK(test_fsai_factor(&s));rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--sell-tune-only")) {
        CHECK(test_spmv_sell_tune());rc=0;goto done;
    }
    if(argc==2 && !strcmp(argv[1],"--sell-faults")) {
        CHECK(test_sell_faults(&s));rc=0;goto done;
    }
    if(argc==2 && (!strcmp(argv[1],"--sell-only") || !strcmp(argv[1],"--sell"))) {
        CHECK(test_spmv_sell(&s));rc=0;goto done;
    }
    printf("OpenCL runtime %d.%d, kernel language %s\n",
           s.api_version / 100, (s.api_version % 100) / 10,
           lis_opencl_build_option(s.c_version));
    CHECK(matches(y, first, 4));
    CHECK(s.matrix_uploads == 3);
    context = s.context;
    kernel = s.kernel;
    memcpy(buffers, s.buffers, sizeof(buffers));

    /* Same matrix, new vector: no CSR uploads and no resource recreation. */
    x[0] = 3;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_x, 4));
    CHECK(s.matrix_uploads == 3);
    CHECK(s.context == context && s.kernel == kernel);
    CHECK(memcmp(buffers, s.buffers, sizeof(buffers)) == 0);

    /* In-place changes must invalidate exactly the modified CSR buffer. */
    val[0] = 4;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_val, 4));
    CHECK(s.matrix_uploads == 4);
    idx[1] = 1;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_idx, 4));
    CHECK(s.matrix_uploads == 5);
    ptr[1] = 1;
    CHECK(lis_opencl_csr_spmv_cached(&s, 4, 5, ptr, idx, val, x, y));
    CHECK(matches(y, changed_ptr, 4));
    CHECK(s.matrix_uploads == 6);

    /* Different matrix sizes keep the context/program but resize buffers. */
    CHECK(lis_opencl_csr_spmv_cached(&s, 2, 2, ptr2, idx2, val2, x2, y));
    CHECK(matches(y, exp2, 2));
    CHECK(s.matrix_uploads == 9);
    CHECK(s.context == context && s.kernel == kernel);
    CHECK(s.sizes[0] == 3 * sizeof(cl_int));
    CHECK(s.sizes[4] == 2 * sizeof(cl_double));

    /* Invalid input cannot corrupt the caller's output or cached state. */
    CHECK(!lis_opencl_csr_spmv_cached(&s, 2, 2, NULL, idx2, val2, x2, y));
    CHECK(matches(y, exp2, 2));
    CHECK(s.matrix_uploads == 9);
    CHECK(test_device_blas(&s));
    CHECK(test_scaled_dot_norm(&s));
    CHECK(test_wide_reduction(&s));
    CHECK(test_axpy_norm(&s));
    CHECK(test_resident_krylov(&s));
    CHECK(test_ilu_levels(&s));
    CHECK(test_isai_setup_retry(&s));
    CHECK(test_ilu_batch_tail(&s));
    { const char *opt=getenv("LIS_OPENCL_ILU_COOPERATIVE");
      if(opt && !strcmp(opt,"1")) CHECK(test_ilu_cooperative(&s)); }
    CHECK(test_amg_cycle(&s));
    CHECK(test_amg_sell_levels(&s));
    CHECK(test_amg_smoothed(&s));
    CHECK(test_amg_fused_restrict(&s));
    CHECK(test_amg_fused_smooth(&s));
    CHECK(test_amg_multivector(&s));
    CHECK(test_amg_block(&s));
    CHECK(test_amg_dense_terminal(&s));
    CHECK(test_amg_sparse_terminal(&s));
    CHECK(test_amg_star_terminal(&s));
    CHECK(test_amg_command_buffer(&s));
    CHECK(test_multi_runtime(0));
    CHECK(test_paired_dot(&s));
    CHECK(test_subgroup_reductions(&s));
    CHECK(test_spmv_group(&s));
    CHECK(test_spmv_vector(&s));
    CHECK(test_fused_updates(&s));
    CHECK(test_bicg_jacobi(&s));
    /* Local row count differs from ghost-extended input length. */
    {
        const int lp[]={0,2,4}, li[]={0,2,1,3};
        const double lv[]={2,-1,3,4}, lx[]={1,2,3,4}, expected[]={-1,22};
        CHECK(lis_opencl_csr_spmv_local(&s,2,4,4,lp,li,lv,lx,y));
        CHECK(matches(y,expected,2));
        CHECK(!lis_opencl_csr_spmv_local(&s,2,3,4,lp,li,lv,lx,y));
        CHECK(matches(y,expected,2));
    }
    CHECK(test_bicg_spmv_dots(&s));
    CHECK(test_recycle_project(&s));
    CHECK(test_recycle_arnoldi(&s));
    CHECK(test_recycle_trial(&s));
    CHECK(test_recycle_pencil(&s));
    CHECK(lis_opencl_recycle_workspace_ok(4,4,3,1));
    CHECK(!lis_opencl_recycle_workspace_ok(INT_MAX,INT_MAX,LIS_OPENCL_GMRES_LIMIT,LIS_OPENCL_GMRES_LIMIT-1));
    CHECK(!lis_opencl_recycle_workspace_ok(4,4,3,3));
    CHECK(test_recycle_dynamic(&s));
    CHECK(test_recycle_resize(&s));
    CHECK(test_recycle_multi(&s));
    CHECK(test_gmres_update(&s));
    CHECK(test_cgs2(&s));
    CHECK(test_spmv_sell(&s));
    { double before[4];size_t uploads=s.matrix_uploads;
      memcpy(before,y,sizeof(y));
      s.cl.clGetEventInfo=failed_spmv_event_status;
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(!memcmp(before,y,sizeof(y)) && s.disabled && !s.cl.handle);
      CHECK(s.matrix_uploads>=uploads);
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(!memcmp(before,y,sizeof(y)));
      puts("PASS: failed staged SpMV event leaves output unchanged");
    }
    lis_opencl_state_destroy(&s);
    CHECK(lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
    { double before[4];memcpy(before,y,sizeof(y));
      real_release=s.cl.clReleaseEvent;release_calls=0;
      s.cl.clReleaseEvent=failed_event_release;
      CHECK(!lis_opencl_csr_spmv_cached(&s,4,5,ptr,idx,val,x,y));
      CHECK(release_calls==1 && s.disabled && !memcmp(before,y,sizeof(y)));
    }
    CHECK(test_irregular_csr());
    CHECK(test_staged_validation());
    puts("PASS: irregular 1021-row CSR, dimension changes and event release failure");
    rc = 0;
    puts("PASS: OpenCL CSR SpMV, matrix transfer reuse and native FP64 BLAS");
done:
    lis_opencl_state_destroy(&s);
    return rc;
}
