#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lislib.h"
#include "lis_solver_options.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* The experimental factorization is deliberately real-only. */
#if defined(_COMPLEX) || defined(USE_COMPLEX)
int main(int argc,char **argv)
{
    (void)argc; (void)argv;
    fprintf(stderr,"testilutp: SKIP (complex LIS build)\n");
    return 77;
}
#else

/* Nonsymmetric, nonsingular matrix with a zero (0,0) diagonal:
   column pivoting is required for an unregularized exact ILUT factor. */
#define N 4
static const LIS_SCALAR a[N][N] = {
    {0.0, 4.0, 1.0, 0.0},
    {3.0, 0.0,-1.0, 0.0},
    {0.0, 2.0, 0.0, 5.0},
    {1.0, 0.0, 2.0, 1.0}
};
static const LIS_SCALAR truth[N] = {1.25,-0.5,2.0,0.75};


/* FP32 factor-storage reference for the existing native ILUTP factor.
 * This intentionally keeps D, scaling and arithmetic in double.
 * The test copies a complete independent snapshot (including pivot maps);
 * production memory savings require integrating this storage lifecycle
 * into LIS, which is deliberately outside this reference patch. */
typedef struct {
    LIS_INT n,*lp,*up,*li,*ui,*perm,*col;
    float *lv,*uv;
    double *diag,*row_scale,*col_scale,*work;
} ilutp_fp32_ref;
static void fp32_ref_free(ilutp_fp32_ref *f){
    free(f->lp);free(f->up);free(f->li);free(f->ui);
    free(f->perm);free(f->col);free(f->lv);free(f->uv);
    free(f->diag);free(f->row_scale);free(f->col_scale);free(f->work);
    memset(f,0,sizeof(*f));
}
static int fp32_copy_rows(LIS_MATRIX_ILU a,LIS_INT n,LIS_INT **ptr,
                           LIS_INT **idx,float **val,int lower){
    size_t i,k,total=0;
    *ptr=(LIS_INT*)calloc((size_t)n+1,sizeof(**ptr));
    if(!*ptr)return 1;
    for(i=0;i<(size_t)n;i++){
        /* This reference is bounded to at most 32 test rows. */
        if(a->nnz[i]<0 || a->nnz[i]>=n)return 1;
        total+=(size_t)a->nnz[i];
        (*ptr)[i+1]=(LIS_INT)total;
    }
    *idx=(LIS_INT*)malloc((total?total:1)*sizeof(**idx));
    *val=(float*)malloc((total?total:1)*sizeof(**val));
    if(!*idx || !*val)return 1;
    total=0;
    for(i=0;i<(size_t)n;i++)for(k=0;k<(size_t)a->nnz[i];k++){
        LIS_INT j=a->index[i][k];
        double d=(double)a->value[i][k];
        float v;
        if(j<0 || j>=n || (lower?j>=(LIS_INT)i:j<=(LIS_INT)i) ||
           !isfinite(d) || fabs(d)>FLT_MAX)return 1;
        v=(float)d;
        if(!isfinite((double)v) || (d!=0 && v==0))return 1;
        (*idx)[total]=j;(*val)[total++]=v;
    }
    return 0;
}
static int fp32_ref_pack(LIS_PRECON pc,LIS_INT n,ilutp_fp32_ref *f){
    LIS_INT i;
    if(n<=0 || n>32 || !pc || !pc->L || !pc->U || !pc->D ||
       !pc->ilut_perm || !pc->ilutp_colperm || !pc->ilut_row_scale)return 1;
    f->n=n;
    if(fp32_copy_rows(pc->L,n,&f->lp,&f->li,&f->lv,1) ||
       fp32_copy_rows(pc->U,n,&f->up,&f->ui,&f->uv,0))goto fail;
    f->perm=malloc((size_t)n*sizeof(*f->perm));
    f->col=malloc((size_t)n*sizeof(*f->col));
    f->diag=malloc((size_t)n*sizeof(*f->diag));
    f->row_scale=malloc((size_t)n*sizeof(*f->row_scale));
    f->col_scale=malloc((size_t)n*sizeof(*f->col_scale));
    f->work=malloc((size_t)n*sizeof(*f->work));
    if(!f->perm || !f->col || !f->diag || !f->row_scale ||
       !f->col_scale || !f->work)goto fail;
    for(i=0;i<n;i++){
        f->perm[i]=pc->ilut_perm[i];f->col[i]=pc->ilutp_colperm[i];
        f->diag[i]=(double)pc->D->value[i];
        f->row_scale[i]=(double)pc->ilut_row_scale[i];
        f->col_scale[i]=pc->ilut_col_scale?(double)pc->ilut_col_scale[i]:1.0;
        if(f->perm[i]<0 || f->perm[i]>=n || f->col[i]<0 || f->col[i]>=n ||
           !isfinite(f->diag[i]) || f->diag[i]==0 ||
           !isfinite(f->row_scale[i]) || f->row_scale[i]==0 ||
           !isfinite(f->col_scale[i]) || f->col_scale[i]==0)goto fail;
    }
    return 0;
fail:
    fp32_ref_free(f);
    return 1;
}
static int fp32_ref_apply(ilutp_fp32_ref *f,LIS_VECTOR b,LIS_VECTOR x,int adj){
    LIS_INT i,j,k,n=f->n;
    double *w=f->work,v;
    for(i=0;i<n;i++){
        j=adj?f->col[i]:i;
        w[i]=(double)b->value[f->perm[j]]*(adj?f->col_scale[j]:f->row_scale[i]);
    }
    if(!adj){
        for(i=0;i<n;i++){
            v=w[i];
            for(k=f->lp[i];k<f->lp[i+1];k++)v-=(double)f->lv[k]*w[f->li[k]];
            w[i]=v;
        }
        for(i=n;i-->0;){
            v=w[i];
            for(k=f->up[i];k<f->up[i+1];k++)v-=(double)f->uv[k]*w[f->ui[k]];
            w[i]=f->diag[i]*v;
        }
    }else{
        for(i=0;i<n;i++){
            w[i]*=f->diag[i];
            for(k=f->up[i];k<f->up[i+1];k++)w[f->ui[k]]-=(double)f->uv[k]*w[i];
        }
        for(i=n;i-->0;)
            for(k=f->lp[i];k<f->lp[i+1];k++)w[f->li[k]]-=(double)f->lv[k]*w[i];
    }
    for(i=0;i<n;i++){
        j=adj?i:f->col[i];
        v=w[i]*(adj?f->row_scale[i]:f->col_scale[j]);
        if(!isfinite(v))return 1;
        x->value[f->perm[j]]=(LIS_SCALAR)v;
    }
    return 0;
}
static int check_fp32_snapshot(LIS_SOLVER solver,LIS_PRECON pc,
                               LIS_VECTOR b,LIS_VECTOR bt,int exact_case){
    ilutp_fp32_ref f={0};
    LIS_VECTOR native=NULL,packed=NULL;
    LIS_PRECON saved=solver->precon;
    LIS_INT i,err,n=b->n;
    double dn,nn,v;
    size_t coefficients;
    int adj,failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(fp32_ref_pack(pc,n,&f) ||
       lis_vector_duplicate(solver->A,&native) ||
       lis_vector_duplicate(solver->A,&packed))goto done;
    solver->precon=pc;
    for(adj=0;adj<2;adj++){
        LIS_VECTOR input=adj?bt:b;
        err=adj?lis_psolveh_ilut_csr(solver,input,native):
                lis_psolve_ilut_csr(solver,input,native);
        if(err || fp32_ref_apply(&f,input,packed,adj))goto done;
        dn=nn=0;
        for(i=0;i<n;i++){
            v=(double)packed->value[i];
            if(!isfinite(v) || !isfinite((double)native->value[i]))goto done;
            dn=hypot(dn,v-(double)native->value[i]);
            nn=hypot(nn,(double)native->value[i]);
            if(exact_case && fabs(v-(double)truth[i])>2e-6)goto done;
        }
        /* The native incomplete factor is the oracle, not the exact
         * solution of A. Compare relative 2-norm defects. */
        if(!isfinite(dn) || !isfinite(nn) || dn>2e-6*fmax(nn,1e-30))goto done;
    }
    coefficients=(size_t)f.lp[n]+(size_t)f.up[n];
    if(!coefficients || sizeof(float)>=sizeof(double))goto done;
    printf("FP32 snapshot (%d rows): L/U coefficient payload %zu vs %zu bytes; native factors retained\n",
           (int)n,coefficients*sizeof(float),coefficients*sizeof(double));
    failed=0;
done:
    solver->precon=saved;
    if(packed)lis_vector_destroy(packed);
    if(native)lis_vector_destroy(native);
    fp32_ref_free(&f);
    if(failed)fprintf(stderr,"FP32 ILUTP factor snapshot failed\n");
    return failed;
}

static int run_one(LIS_INT rcm, LIS_INT scale, LIS_INT equil, LIS_INT full, LIS_INT mode)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL, bt=NULL, x=NULL;
    LIS_INT err,i,j;
    LIS_REAL diff;
    int failed=1,swaps=0;
    char options[512];

    err=lis_matrix_create(LIS_COMM_WORLD,&A);if(err)goto cleanup;
    err=lis_matrix_set_size(A,0,N);if(err)goto cleanup;
    for(i=0;i<N;i++)
        for(j=0;j<N;j++)
            if(a[i][j]!=0.0)
            {
                err=lis_matrix_set_value(LIS_INS_VALUE,i,j,a[i][j],A);
                if(err)goto cleanup;
            }
    err=lis_matrix_set_type(A,LIS_MATRIX_CSR);if(err)goto cleanup;
    err=lis_matrix_assemble(A);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&b);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&bt);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&x);if(err)goto cleanup;
    for(i=0;i<N;i++)
    {
        b->value[i]=bt->value[i]=0.0;
        for(j=0;j<N;j++)
        {
            b->value[i]+=a[i][j]*truth[j];
            bt->value[i]+=a[j][i]*truth[j];
        }
    }

    err=lis_solver_create(&solver);if(err)goto cleanup;
    solver->A=A;
    snprintf(options,sizeof(options),
        "-i fgmres -p ilut -ilutp %d -ilutp_threshold 1 "
        "-ilut_rcm %d -ilut_row_scale %d -ilut_equil %d "
        "-ilutp_full %d -ilutp_full_limit %d "
        "-ilut_drop 0 -ilut_rate 100 "
        "-ilu_pivot_tol 0 -scale none -omp_num_threads 1",
        (int)mode,(int)rcm,(int)scale,(int)equil,(int)full,full ? 2000 : 0);
    err=lis_solver_set_option(options,solver);if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);if(err){pc=NULL;goto cleanup;}
    if(!pc->ilutp_colperm || !pc->ilut_perm || !pc->D)
        goto cleanup;
    #if !defined(USE_MPI)
    if(mode==1 && !full && (!pc->bptr || pc->L->factor_blocks!=1))goto cleanup;
    #endif
    if(equil && !pc->ilut_col_scale)goto cleanup;
    if(!equil && pc->ilut_col_scale)goto cleanup;
    if(!rcm && !scale)
        for(i=0;i<N;i++)
            if(pc->ilutp_colperm[i]!=i) swaps++;
    if(!rcm && !scale && !swaps)
        goto cleanup;
    if(!rcm && !scale && pc->ilutp_swap_count<=0)
        goto cleanup;

    if(mode==1) {
        LIS_INT ln=0,un=0;
        for(i=0;i<N;i++){ln+=pc->L->nnz[i];un+=pc->U->nnz[i];}
        if((ln>0)!=(pc->L->chunk!=NULL) || (un>0)!=(pc->U->chunk!=NULL))
            goto cleanup;
    }
    if(mode==2)
    {
        if(pc->L->chunk || pc->U->chunk)goto cleanup;
        if(!pc->ilutp_fp32_l || !pc->ilutp_fp32_u)goto cleanup;
        for(i=0;i<N;i++)
            if(pc->L->value[i] || pc->U->value[i])goto cleanup;
    }
    else if(pc->ilutp_fp32_l || pc->ilutp_fp32_u)goto cleanup;

    solver->precon=pc;
    err=lis_psolve_ilut_csr(solver,b,x);if(err)goto cleanup;
    for(i=0;i<N;i++)
    {
        diff=fabs(x->value[i]-truth[i]);
        if(!isfinite((double)diff) || diff>(mode==2?2e-6:1e-9))
        {
            fprintf(stderr,
                "ILUTP forward mismatch rcm=%d scale=%d equil=%d full=%d i=%d diff=%g\n",
                (int)rcm,(int)scale,(int)equil,(int)full,(int)i,(double)diff);
            goto cleanup;
        }
    }

    err=lis_psolveh_ilut_csr(solver,bt,x);if(err)goto cleanup;
    for(i=0;i<N;i++)
    {
        diff=fabs(x->value[i]-truth[i]);
        if(!isfinite((double)diff) || diff>(mode==2?2e-6:1e-9))
        {
            fprintf(stderr,
                "ILUTP adjoint mismatch rcm=%d scale=%d equil=%d full=%d i=%d diff=%g\n",
                (int)rcm,(int)scale,(int)equil,(int)full,(int)i,(double)diff);
            goto cleanup;
        }
    }
    /* The reference snapshot copies retained FP64 rows; mode 2 frees them. */
    if(mode==1 && check_fp32_snapshot(solver,pc,b,bt,1))goto cleanup;
#ifdef _OPENMP
    if(!rcm && !scale)
    {
        /* The number of threads may change after factor construction.
         * Applying a serial ILUTP via an OpenMP-partitioned triangular
         * solve must fail explicitly rather than silently corrupting x. */
        omp_set_num_threads(2);
        err=lis_psolve_ilut_csr(solver,b,x);
        omp_set_num_threads(1);
        if(pc->bptr) {
            if(err!=LIS_SUCCESS)goto cleanup;
            for(i=0;i<N;i++) if(!(fabs(x->value[i]-truth[i])<=1e-9))goto cleanup;
            omp_set_num_threads(2);
            err=lis_psolveh_ilut_csr(solver,bt,x);
            omp_set_num_threads(1);
            if(err)goto cleanup;
            for(i=0;i<N;i++) if(!(fabs(x->value[i]-truth[i])<=1e-9))goto cleanup;
        } else if(err!=LIS_ERR_NOT_IMPLEMENTED)goto cleanup;
        err=LIS_SUCCESS;
    }
#endif
    failed=0;

cleanup:
    if(failed)
        fprintf(stderr,"ILUTP test failed (rcm=%d scale=%d equil=%d full=%d err=%d)\n",
            (int)rcm,(int)scale,(int)equil,(int)full,(int)err);
    if(solver)solver->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(bt)lis_vector_destroy(bt);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return failed;
}


/* A larger nonsymmetric CSR system exercises incomplete fill dropping and
 * different diagonal pivot strengths.  No perfect preconditioner is assumed. */
#define REG_N 32
static LIS_INT make_sparse_matrix(LIS_MATRIX *out,int weak_first)
{
    LIS_INT i,err;
    *out=NULL;
    err=lis_matrix_create(LIS_COMM_WORLD,out);if(err)return err;
    err=lis_matrix_set_size(*out,0,REG_N);if(err)return err;
    for(i=0;i<REG_N;i++)
    {
        LIS_SCALAR diag=(LIS_SCALAR)(4.0+0.03*(double)i);
        if(i==0 && weak_first)diag=(LIS_SCALAR)1e-8;
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,diag,*out);
        if(err)return err;
        if(i>0)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-0.65,*out);
            if(err)return err;
        }
        if(i+1<REG_N)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i+1,0.7,*out);
            if(err)return err;
        }
        if(i+4<REG_N)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i+4,0.25,*out);
            if(err)return err;
        }
        if(i>=5)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i-5,-0.15,*out);
            if(err)return err;
        }
        if(i%4==0 && i+10<REG_N)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i+10,0.38,*out);
            if(err)return err;
        }
    }
    err=lis_matrix_set_type(*out,LIS_MATRIX_CSR);
    if(err)return err;
    return lis_matrix_assemble(*out);
}

static int close_scalar(LIS_SCALAR x,LIS_SCALAR y)
{
    LIS_REAL scale=fabs(x)+fabs(y)+(LIS_REAL)1.0;
    return fabs(x-y)<=(LIS_REAL)2e-13*scale;
}

/* Exact tau=0 deliberately delegates to legacy ILUT. Tiny positive
 * tau exercises the new kernel. For tau>0, compare numerical L/U entries
 * by column with dropping disabled and unlimited fill: legacy sorts
 * retained coefficients in ascending magnitude, native ILUTP in descending
 * magnitude. Truncated factors are NOT required to be continuous at zero.
 * Check the underlying elimination separately from this policy difference. */
static int check_tau_zero(int rcm,int scale,int equil,double tau)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER base=NULL,pivot=NULL;
    LIS_PRECON pbase=NULL,ppivot=NULL;
    LIS_INT err,i,k,j;
    char options[512];
    int failed=1;

    err=make_sparse_matrix(&A,0);if(err)goto cleanup;
    err=lis_solver_create(&base);if(err)goto cleanup;
    err=lis_solver_create(&pivot);if(err)goto cleanup;
    base->A=pivot->A=A;
    snprintf(options,sizeof(options),
        "-p ilut -ilut_rcm %d -ilut_row_scale %d -ilut_equil %d "
        "-ilut_drop %.17g -ilut_rate %.17g "
        "-ilu_pivot_tol 1e-9 -scale none -omp_num_threads 1",
        rcm,scale,equil,tau>0 ? 0.0 : 0.02,tau>0 ? 100.0 : 1.1);
    err=lis_solver_set_option(options,base);if(err)goto cleanup;
    err=lis_solver_set_option(options,pivot);if(err)goto cleanup;
    snprintf(options,sizeof(options),"-ilutp 1 -ilutp_threshold %.17g",tau);
    err=lis_solver_set_option(options,pivot);if(err)goto cleanup;
    err=lis_precon_create(base,&pbase);if(err){pbase=NULL;goto cleanup;}
    err=lis_precon_create(pivot,&ppivot);if(err){ppivot=NULL;goto cleanup;}
    if(!ppivot->ilutp_colperm)goto cleanup;

    for(i=0;i<REG_N;i++)
    {
        if(ppivot->ilutp_colperm[i]!=i ||
           pbase->L->nnz[i]!=ppivot->L->nnz[i] ||
           pbase->U->nnz[i]!=ppivot->U->nnz[i] ||
           !close_scalar(pbase->D->value[i],ppivot->D->value[i]))
        {
            fprintf(stderr,"TAU_PARITY tau=%.17g row=%d perm=%d L=%d/%d U=%d/%d D=%.17g/%.17g\\n",
                    tau,(int)i,(int)ppivot->ilutp_colperm[i],
                    (int)pbase->L->nnz[i],(int)ppivot->L->nnz[i],
                    (int)pbase->U->nnz[i],(int)ppivot->U->nnz[i],
                    (double)pbase->D->value[i],(double)ppivot->D->value[i]);
            goto cleanup;
        }
        for(k=0;k<pbase->L->nnz[i];k++)
        {
            int match=0;
            for(j=0;j<ppivot->L->nnz[i];j++)
            {
                if(pbase->L->index[i][k]==ppivot->L->index[i][j])
                {
                    if(!close_scalar(pbase->L->value[i][k],
                                     ppivot->L->value[i][j]))goto cleanup;
                    if(tau==0.0 && k!=j)goto cleanup;
                    match=1;
                    break;
                }
            }
            if(!match)goto cleanup;
        }
        for(k=0;k<pbase->U->nnz[i];k++)
        {
            int match=0;
            for(j=0;j<ppivot->U->nnz[i];j++)
            {
                if(pbase->U->index[i][k]==ppivot->U->index[i][j])
                {
                    if(!close_scalar(pbase->U->value[i][k],
                                     ppivot->U->value[i][j]))goto cleanup;
                    if(tau==0.0 && k!=j)goto cleanup;
                    match=1;
                    break;
                }
            }
            if(!match)goto cleanup;
        }
    }
#if !defined(USE_MPI)
    /* tau=0, incomplete fill uses the legacy ILUT allocator. Check its
     * numerical row ownership and exact row-major FP32 conversion. */
    if(tau==0.0 && sizeof(LIS_SCALAR)==8)
    {
        size_t lp=0,up=0;
        lis_precon_destroy(ppivot);ppivot=NULL;
        err=lis_solver_set_option("-ilutp 2",pivot);if(err)goto cleanup;
        err=lis_precon_create(pivot,&ppivot);
        if(err){ppivot=NULL;goto cleanup;}
        if(!ppivot->ilutp_fp32_l || !ppivot->ilutp_fp32_u)goto cleanup;
        for(i=0;i<REG_N;i++)
        {
            if(ppivot->L->value[i] || ppivot->U->value[i] ||
               ppivot->L->nnz[i]!=pbase->L->nnz[i] ||
               ppivot->U->nnz[i]!=pbase->U->nnz[i])goto cleanup;
            for(k=0;k<pbase->L->nnz[i];k++)
                if(ppivot->L->index[i][k]!=pbase->L->index[i][k] ||
                   ppivot->ilutp_fp32_l[lp++]!=(float)pbase->L->value[i][k])
                    goto cleanup;
            for(k=0;k<pbase->U->nnz[i];k++)
                if(ppivot->U->index[i][k]!=pbase->U->index[i][k] ||
                   ppivot->ilutp_fp32_u[up++]!=(float)pbase->U->value[i][k])
                    goto cleanup;
        }
    }
#endif
    failed=0;
cleanup:
    if(failed)fprintf(stderr,
        "ILUTP zero/near-zero factor parity failed (tau=%.17g rcm=%d scale=%d equil=%d err=%d)\\n",
        tau,rcm,scale,equil,(int)err);
    if(ppivot)lis_precon_destroy(ppivot);
    if(pbase)lis_precon_destroy(pbase);
    if(pivot)lis_solver_destroy(pivot);
    if(base)lis_solver_destroy(base);
    if(A)lis_matrix_destroy(A);
    return failed;
}

static int solution_close(LIS_VECTOR x,LIS_VECTOR truth)
{
    LIS_INT i;
    for(i=0;i<REG_N;i++)
        if(!isfinite((double)x->value[i]) ||
           fabs(x->value[i]-truth->value[i])>1e-6)
            return 0;
    return 1;
}

/* True FGMRES solve, limited L/U fill, tau in (0,1), automatic sequence
 * reuse and option-change invalidation (not just direct psolve). */
/* Exercise the actual compressed factor in the public sequence solve,
 * including numeric storage ownership and cache invalidation on a mode
 * change. The FP64 oracle uses the same incomplete pivoted factor. */
#if !defined(USE_MPI)
static int check_native_fp32(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL,reference=NULL,work=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT i,k,step,mode,status,err;
    LIS_UNSIGNED_INT sg,vg,old_sg,old_vg;
    LIS_REAL bn,rn;
    size_t count=0;
    int adj,failed=1;
    double diff,refnorm;
    if(sizeof(LIS_SCALAR)!=8)return 0;
    if(make_sparse_matrix(&A,1) || lis_solver_create(&solver) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_vector_duplicate(A,&truth) || lis_vector_duplicate(A,&reference) ||
       lis_vector_duplicate(A,&work))goto done;
    for(i=0;i<REG_N;i++)truth->value[i]=(LIS_SCALAR)(0.75+0.01*i);
    if(lis_matvec(A,truth,b) ||
       lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 "
           "-ilut_rcm 1 -ilut_row_scale 1 -ilut_equil 1 -ilut_drop 0.02 "
           "-ilut_rate 1.1 -ilu_pivot_tol 1e-9 -scale none "
           "-omp_num_threads 1 -restart 24 -maxiter 300 -tol 1e-10",solver) ||
       lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO))goto done;
    for(mode=1;mode<=2;mode++)
    {
        if(lis_solver_set_option(mode==1?"-ilutp 1":"-ilutp 2",solver) ||
           lis_vector_set_all(0,x) || lis_solve_sequence(A,b,x,solver) ||
           lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
           lis_matvec(A,x,work) || lis_vector_axpy(-1.0,b,work) ||
           lis_vector_nrm2(b,&bn) || lis_vector_nrm2(work,&rn) ||
           !(bn>0) || !isfinite((double)rn) || rn/bn>1e-9)goto done;
        pc=solver->sequence_precon;
        if(!pc || !pc->L || !pc->U)goto done;
        if(mode==1)
        {
            if(pc->ilutp_fp32_l || pc->ilutp_fp32_u)goto done;
            continue;
        }
        if(!pc->ilutp_fp32_l || !pc->ilutp_fp32_u)goto done;
        for(i=0;i<REG_N;i++)
        {
            count+=(size_t)pc->L->nnz[i]+(size_t)pc->U->nnz[i];
            if(pc->L->value[i] || pc->U->value[i])goto done;
        }
    }
    if(!count)goto done;
    /* Both SAFE and FROZEN_PATTERN must rebuild the compressed factor
     * after numeric edits rather than write into released FP64 rows. */
    for(step=0;step<2;step++)
    {
        if(lis_solver_set_sequence_precon_refresh_policy(solver,
            step?LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN:
                 LIS_SEQUENCE_PRECON_REFRESH_SAFE) ||
           lis_matrix_get_generation(A,&old_sg,&old_vg))goto done;
        for(k=A->ptr[10];k<A->ptr[11];k++)
            if(A->index[k]==10){A->value[k]*=1.15;break;}
        if(k==A->ptr[11] || lis_matrix_mark_values_changed(A) ||
           lis_matrix_get_generation(A,&sg,&vg) ||
           sg!=old_sg || vg==old_vg)goto done;
        /* A direct frozen update must refuse without destroying the
         * borrowed cached factor; the sequence manager owns teardown. */
        if(step && (lis_precon_update_ilut_frozen(solver,pc)!=LIS_ERR_NOT_IMPLEMENTED ||
           !pc->ilutp_fp32_l || !pc->ilutp_fp32_u ||
           solver->sequence_precon!=pc))goto done;
        if(lis_matvec(A,truth,b) || lis_vector_set_all(0,x) ||
           lis_solve_sequence(A,b,x,solver) ||
           lis_solver_get_status(solver,&status) || status!=LIS_SUCCESS ||
           lis_matvec(A,x,work) || lis_vector_axpy(-1.0,b,work) ||
           lis_vector_nrm2(b,&bn) || lis_vector_nrm2(work,&rn) ||
           !(bn>0) || !isfinite((double)rn) || rn/bn>1e-9)goto done;
        pc=solver->sequence_precon;
        if(!pc || !pc->ilutp_fp32_l || !pc->ilutp_fp32_u ||
           solver->sequence_precon_value_generation!=vg ||
           solver->sequence_precon_structure_generation!=sg)goto done;
        for(i=0;i<REG_N;i++)
            if(pc->L->value[i] || pc->U->value[i])goto done;
    }
    puts("NATIVE_ILUTP_FP32 numeric refresh SAFE/FROZEN_PATTERN PASS");

    /* Nonfinite physical output is diagnosed by the ordered apply,
     * including the inverse permutation and output scaling. */
    {
        LIS_SCALAR saved=b->value[0];
        LIS_PRECON saved_pc=solver->precon;
        b->value[0]=(LIS_SCALAR)NAN;
        solver->precon=pc;
        err=lis_psolve_ilut_csr(solver,b,x);
        b->value[0]=saved;
        solver->precon=saved_pc;
        if(err!=LIS_BREAKDOWN)goto done;
        puts("NATIVE_ILUTP_FP32 nonfinite output rejected PASS");
    }

    /* Compare both native action paths with separately rebuilt factors. */
    for(adj=0;adj<2;adj++)
    {
        LIS_PRECON full=NULL;
        if(lis_solver_set_option("-ilutp 1",solver))goto done;
        /* Setting the text option must not be used to keep a borrowed
         * preconditioner alive: reset and construct each action fresh. */
        if(lis_solver_reset_sequence(solver) ||
           lis_solver_set_matrix(A,solver))goto done;
        err=lis_precon_create(solver,&full);
        if(err)goto done;
        solver->precon=full;
        err=adj?lis_psolveh_ilut_csr(solver,b,reference):
                lis_psolve_ilut_csr(solver,b,reference);
        solver->precon=NULL;
        lis_precon_destroy(full);
        if(err || lis_solver_set_option("-ilutp 2",solver))goto done;
        err=lis_precon_create(solver,&full);
        if(err)goto done;
        solver->precon=full;
        err=adj?lis_psolveh_ilut_csr(solver,b,x):
                lis_psolve_ilut_csr(solver,b,x);
        solver->precon=NULL;
        lis_precon_destroy(full);
        if(err)goto done;
        diff=refnorm=0;
        for(i=0;i<REG_N;i++)
        {
            diff=hypot(diff,(double)(x->value[i]-reference->value[i]));
            refnorm=hypot(refnorm,(double)reference->value[i]);
        }
        /* Allow binary32 rounding amplified by these small factors;
         * this is a fixture tolerance, not a general error bound. */
        if(!isfinite(diff) || !isfinite(refnorm) ||
           diff>2e-6*fmax(refnorm,1e-30))goto done;
    }
    printf("NATIVE_ILUTP_FP32 PASS: %zu coefficients, %zu instead of %zu bytes\n",
           count,count*sizeof(float),count*sizeof(LIS_SCALAR));
    failed=0;
done:
    if(failed)fprintf(stderr,"NATIVE_ILUTP_FP32 FAIL\n");
    if(solver)lis_solver_destroy(solver);
    if(work)lis_vector_destroy(work);
    if(reference)lis_vector_destroy(reference);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return failed;
}

/* A full 2x2 triangular factor with an exactly controlled off-diagonal:
 * no scaling, no dropping, and diagonal-preferred pivoting. */
static int check_fp32_range_and_guards(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT err,k,trial;
    int failed=1;
    const double values[]={1e-46,1e40};
    const char *rejected[]={
        "-p ilut -ilut_ras_overlap 1",
        "-p ilut -adds true",
        "-p hybrid",
        "-p mfamg_ilutp",
        "-p ilut -ilutp_symbolic 1"
    };
    const char *base="-i fgmres -p ilut -ilutp 2 -ilutp_threshold 0 "
        "-ilutp_full 1 -ilutp_full_limit 32 -ilut_drop 0 "
        "-ilu_pivot_tol 0 -scale none -omp_num_threads 1";
    if(sizeof(LIS_SCALAR)!=8)return 0;
    for(trial=0;trial<2;trial++)
    {
        if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
           lis_matrix_set_size(A,0,2) ||
           lis_matrix_set_value(LIS_INS_VALUE,0,0,1.0,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,1,1,1.0,A) ||
           lis_matrix_set_value(LIS_INS_VALUE,0,1,values[trial],A) ||
           lis_matrix_set_type(A,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(A) || lis_solver_create(&solver) ||
           lis_solver_set_option((char*)base,solver) ||
           lis_solver_set_matrix(A,solver))goto done;
        err=lis_precon_create(solver,&pc);
        if(err)pc=NULL; /* factory frees partial state */
        if(trial==0)
        {
            if(err || !pc || !pc->ilutp_fp32_u ||
               pc->U->nnz[0]!=1 || pc->ilutp_fp32_u[0]!=0.0f)
                goto done;
            lis_precon_destroy(pc);pc=NULL;
#ifdef LIS_TEST_OOM
            /* The packed L and U allocations are the last two tracked
             * allocations in this non-symbolic setup. Test each failure,
             * including cleanup of L when allocating U fails. */
            {
                size_t baseline=lis_test_oom_live(),calls,target;
                lis_test_oom_begin(0);
                err=lis_precon_create(solver,&pc);
                lis_test_oom_end();
                calls=lis_test_oom_calls();
                if(err){pc=NULL;goto done;}
                lis_precon_destroy(pc);pc=NULL;
                if(calls<2 || lis_test_oom_live()!=baseline)goto done;
                for(target=calls-1;target<=calls;target++)
                {
                    lis_test_oom_begin(target);
                    err=lis_precon_create(solver,&pc);
                    lis_test_oom_end();
                    if(err)pc=NULL;
                    if(err!=LIS_OUT_OF_MEMORY ||
                       lis_test_oom_calls()!=target ||
                       lis_test_oom_live()!=baseline)goto done;
                }
                puts("NATIVE_ILUTP_FP32 allocation failure cleanup PASS");
            }
#endif
            for(k=0;k<(LIS_INT)(sizeof(rejected)/sizeof(rejected[0]));k++)
            {
                if(lis_solver_set_option_replace((char*)base,solver) ||
                   lis_solver_set_option((char*)rejected[k],solver) ||
                   lis_solver_set_matrix(A,solver))goto done;
                err=lis_precon_create(solver,&pc);
                if(err)pc=NULL;
                if(err!=LIS_ERR_NOT_IMPLEMENTED)goto done;
            }
        }
        else if(err!=LIS_BREAKDOWN)goto done;
        lis_solver_destroy(solver);solver=NULL;
        lis_matrix_destroy(A);A=NULL;
    }
    puts("NATIVE_ILUTP_FP32 underflow/overflow and unsupported options PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"NATIVE_ILUTP_FP32 range/guard FAIL\n");
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(A)lis_matrix_destroy(A);
    return failed;
}
/* Exact dyadic dense fixture: all pivots are 8 and all intermediate
 * operations are exactly representable. Compare the direct symbolic
 * buffers to the actual existing non-symbolic FP64-then-pack path.
 * This is a layout test, not a general numerical equivalence claim. */
static int check_direct_symbolic_layout(void)
{
    enum { NR=5 };
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON legacy=NULL,direct=NULL;
    LIS_INT i,j,k,f;
    size_t pos;
    LIS_SCALAR l[NR][NR]={{0}},u[NR][NR]={{0}};
    int failed=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8 ||
       sizeof(float)!=4 || FLT_RADIX!=2 || FLT_MANT_DIG!=24 ||
       FLT_MAX_EXP!=128)return 0;
    for(i=0;i<NR;i++){
        l[i][i]=1.0;u[i][i]=8.0;
        for(j=0;j<i;j++)l[i][j]=(i*NR+j+1)/32.0;
        for(j=i+1;j<NR;j++)u[i][j]=(i*NR+j+1)/16.0;
    }
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,NR))goto done;
    for(i=0;i<NR;i++)for(j=0;j<NR;j++){
        LIS_SCALAR v=0;
        for(k=0;k<NR;k++)v+=l[i][k]*u[k][j];
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,v,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(A) || lis_solver_create(&s) ||
       lis_solver_set_option("-i fgmres -p ilut -ilutp 2 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 100 -ilutp_symbolic 0 -ilutp_md 0 -ilutp_reuse 0 -scale none -omp_num_threads 1",s) ||
       lis_solver_set_matrix(A,s))goto done;
    if(lis_precon_create(s,&legacy))goto done;
    if(lis_solver_set_option("-ilutp_symbolic 1",s) ||
       lis_precon_create(s,&direct))goto done;
    if(!legacy || !direct || legacy->ilutp_symbolic_factor ||
       !direct->ilutp_symbolic_factor || !direct->ilutp_symbolic_valid ||
       !legacy->ilutp_fp32_l || !legacy->ilutp_fp32_u ||
       !direct->ilutp_fp32_l || !direct->ilutp_fp32_u)goto done;
    for(i=0;i<NR;i++){
        if(legacy->ilut_perm[i]!=i || direct->ilut_perm[i]!=i ||
           legacy->ilutp_colperm[i]!=i || direct->ilutp_colperm[i]!=i ||
           legacy->D->value[i]!=0.125 || direct->D->value[i]!=0.125)
            goto done;
    }
    for(f=0;f<2;f++){
        LIS_MATRIX_ILU a=f?legacy->U:legacy->L,b=f?direct->U:direct->L;
        const float *av=f?legacy->ilutp_fp32_u:legacy->ilutp_fp32_l;
        const float *bv=f?direct->ilutp_fp32_u:direct->ilutp_fp32_l;
        pos=0;
        for(i=0;i<NR;i++){
            LIS_INT len=f?NR-i-1:i;
            if(a->nnz[i]!=len || b->nnz[i]!=len ||
               a->value[i] || b->value[i])goto done;
            for(k=0;k<len;k++){
                float expect;
                j=f?i+1+k:k;
                expect=(float)(f?u[i][j]:l[i][j]);
                if(a->index[i][k]!=j || b->index[i][k]!=j ||
                   memcmp(av+pos,bv+pos,sizeof(float)) ||
                   memcmp(bv+pos,&expect,sizeof(float)))goto done;
                pos++;
            }
        }
        if(pos!=NR*(NR-1)/2)goto done;
    }
    puts("DIRECT_SYMBOLIC_FP32 multirow legacy pack byte equivalence PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"DIRECT_SYMBOLIC_FP32 multirow layout FAIL\n");
    if(legacy)lis_precon_destroy(legacy);
    if(direct)lis_precon_destroy(direct);
    if(s)lis_solver_destroy(s);
    if(A)lis_matrix_destroy(A);
    return failed;
}
#endif

static int check_fgmres_sequence(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR truth=NULL,b=NULL,x=NULL;
    LIS_PRECON first=NULL;
    LIS_INT i,err,status;
    int failed=1;

    err=make_sparse_matrix(&A,1);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&truth);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&b);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&x);if(err)goto cleanup;
    for(i=0;i<REG_N;i++)
        truth->value[i]=(LIS_SCALAR)(0.75+0.01*(double)i);
    err=lis_matvec(A,truth,b);if(err)goto cleanup;

    err=lis_solver_create(&solver);if(err)goto cleanup;
    err=lis_solver_set_option(
        "-i fgmres -restart 24 -maxiter 300 -tol 1e-10 "
        "-p ilut -ilutp 1 -ilutp_threshold 0.5 "
        "-ilut_rcm 1 -ilut_row_scale 1 "
        "-ilut_drop 0.02 -ilut_rate 1.1 "
        "-ilu_pivot_tol 1e-9 -scale none -omp_num_threads 1",
        solver);
    if(err)goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve(A,b,x,solver);if(err)goto cleanup;
    err=lis_solver_get_status(solver,&status);if(err || status!=LIS_SUCCESS)
        goto cleanup;
    if(!solution_close(x,truth))goto cleanup;

    err=lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO);
    if(err)goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
    if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
       solver->sequence_precon==NULL ||
       solver->sequence_precon->ilutp_colperm==NULL)
        goto cleanup;
    first=solver->sequence_precon;
    /* Arbitrary RHS for both actions on an actual incomplete factor. */
    if(check_fp32_snapshot(solver,first,b,b,0))goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
    if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
       solver->sequence_precon!=first)
        goto cleanup;

    err=lis_solver_set_option("-ilutp_threshold 0.25",solver);if(err)goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
    if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
       solver->sequence_precon==NULL ||
       fabs(solver->sequence_precon_ilutp_threshold-0.25)>1e-12)
        goto cleanup;

    /* An Equil toggle changes the numerical factor and its column
       weights; even an unchanged sparsity pattern must invalidate it. */
    err=lis_solver_set_option("-ilut_equil 1",solver);if(err)goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
    if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
       solver->sequence_precon==NULL ||
       solver->sequence_precon->ilutp_colperm==NULL ||
       solver->sequence_precon->ilut_col_scale==NULL ||
       solver->sequence_precon_ilut_equil!=1)
        goto cleanup;

    err=lis_solver_set_option("-ilut_equil 0",solver);if(err)goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
    if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
       solver->sequence_precon==NULL ||
       solver->sequence_precon->ilutp_colperm==NULL ||
       solver->sequence_precon->ilut_col_scale!=NULL ||
       solver->sequence_precon_ilut_equil!=0)
        goto cleanup;

    /*
     * Fixed matrix graph, new numerical values, frozen-pattern policy:
     * ILUTP must reject the incompatible in-place frozen refactorization,
     * and the sequence manager must fall back to a fresh pivoted build.
     */
    err=lis_solver_set_sequence_precon_refresh_policy(
        solver,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN);
    if(err)goto cleanup;
    {
        LIS_INT k,found=0;
        for(k=A->ptr[10];k<A->ptr[11];k++)
            if(A->index[k]==10)
            {
                A->value[k] *= (LIS_SCALAR)1.15;
                found=1;
                break;
            }
        if(!found)goto cleanup;
    }
    err=lis_matrix_mark_values_changed(A);if(err)goto cleanup;
    err=lis_matvec(A,truth,b);if(err)goto cleanup;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);if(err)goto cleanup;
    err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
    if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
       solver->sequence_precon==NULL ||
       solver->sequence_precon->ilutp_colperm==NULL)
        goto cleanup;

    failed=0;
cleanup:
    if(failed)fprintf(stderr,
        "ILUTP FGMRES/sequence failed (err=%d status=%d)\n",
        (int)err,(int)(solver?solver->retcode:-1));
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(truth)lis_vector_destroy(truth);
    if(A)lis_matrix_destroy(A);
    return failed;
}

/* tau>0 must exercise the new elimination kernel even when no
 * permutation is needed. Retain an explicit structural CSR zero to
 * cover the zero-multiplier / zero-fill short-circuit. */
static int check_no_swap_kernel(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR truth=NULL,b=NULL,x=NULL;
    LIS_INT err=0,i,k;
    int failed=1,found=0;

    err=make_sparse_matrix(&A,0);if(err)goto cleanup;
    for(k=A->ptr[10];k<A->ptr[11];k++)
        if(A->index[k]==9)
        {
            A->value[k]=0.0; /* deliberate stored CSR zero */
            found=1;
            break;
        }
    if(!found)goto cleanup;
    err=lis_vector_duplicate(A,&truth);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&b);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&x);if(err)goto cleanup;
    for(i=0;i<REG_N;i++)truth->value[i]=(LIS_SCALAR)(1.0+0.02*i);
    err=lis_matvec(A,truth,b);if(err)goto cleanup;
    err=lis_solver_create(&solver);if(err)goto cleanup;
    solver->A=A;
    err=lis_solver_set_option(
        "-p ilut -ilutp 1 -ilutp_threshold 1e-6 "
        "-ilut_rcm 0 -ilut_row_scale 0 "
        "-ilut_drop 0 -ilut_rate 100 -ilu_pivot_tol 0 "
        "-scale none -omp_num_threads 1",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);if(err){pc=NULL;goto cleanup;}
    if(!pc->ilutp_colperm)goto cleanup;
    for(i=0;i<REG_N;i++)
        if(pc->ilutp_colperm[i]!=i)goto cleanup;
    solver->precon=pc;
    err=lis_psolve_ilut_csr(solver,b,x);if(err)goto cleanup;
    if(!solution_close(x,truth))goto cleanup;
    failed=0;
cleanup:
    if(failed)fprintf(stderr,
        "ILUTP nonswapping positive-tau kernel failed err=%d\n",(int)err);
    if(solver)solver->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(truth)lis_vector_destroy(truth);
    if(A)lis_matrix_destroy(A);
    return failed;
}

/* The option-profile replacement helpers must distinguish identical
 * profiles from changed preconditioner options, and must release the
 * sequence preconditioner only for a changed profile. */
static int check_option_replace(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR truth=NULL,b=NULL,x=NULL;
    LIS_PRECON saved=NULL;
    LIS_INT err=0,i,changed=LIS_FALSE;
    int failed=1,step=0;
    char options[512];
    const int rcms[]={0,1,1,1};
    const double taus[]={0.5,0.5,0.25,0.25};
    const int limits[]={0,0,0,5000};

    err=make_sparse_matrix(&A,0);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&truth);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&b);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&x);if(err)goto cleanup;
    for(i=0;i<REG_N;i++)truth->value[i]=1.0+0.01*(double)i;
    err=lis_matvec(A,truth,b);if(err)goto cleanup;
    err=lis_solver_create(&solver);if(err)goto cleanup;
    err=lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO);
    if(err)goto cleanup;

    for(step=0;step<4;step++)
    {
        snprintf(options,sizeof(options),
            "-i fgmres -restart 24 -maxiter 300 -tol 1e-10 "
            "-p ilut -ilutp 1 -ilutp_threshold %.16g "
            "-ilut_rcm %d -ilut_row_scale 1 "
            "-ilutp_full_limit %d -ilut_drop 0.02 -ilut_rate 1.1 "
            "-ilu_pivot_tol 1e-9 -scale none -omp_num_threads 1",
            taus[step],rcms[step],limits[step]);
        if(step==0)
        {
            err=lis_solver_set_option_replace(options,solver);
            if(err)goto cleanup;
        }
        else
        {
            changed=LIS_FALSE;
            err=lis_solver_set_option_replace_if_changed(options,solver,&changed);
            if(err || changed!=LIS_TRUE || solver->sequence_precon!=NULL)
                goto cleanup;
        }
        if(solver->ilut_rcm!=rcms[step] ||
           solver->ilut_row_scale!=1 ||
           fabs(solver->ilutp_threshold-taus[step])>1e-12 ||
           solver->ilutp_full_limit!=limits[step])
            goto cleanup;
        err=lis_vector_set_all(0.0,x);if(err)goto cleanup;
        err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
        if(solver->retcode!=LIS_SUCCESS || !solution_close(x,truth) ||
           solver->sequence_precon==NULL)goto cleanup;
        saved=solver->sequence_precon;

        /* Same profile must be a no-op, including factor identity. */
        changed=LIS_TRUE;
        err=lis_solver_set_option_replace_if_changed(options,solver,&changed);
        if(err || changed!=LIS_FALSE || solver->sequence_precon!=saved)
            goto cleanup;
    }
    /* The same replace/sequence lifecycle also applies to legacy ILUT.
     * Changing only the pre-existing RCM or row-scale options must
     * invalidate the old factors; identical profiles must reuse them. */
    {
        const int legacy_rcm[]={0,1,1};
        const int legacy_scale[]={0,0,1};
        for(step=0;step<3;step++)
        {
            snprintf(options,sizeof(options),
                "-i fgmres -restart 24 -maxiter 300 -tol 1e-10 "
                "-p ilut -ilutp 0 -ilut_rcm %d -ilut_row_scale %d "
                "-ilut_drop 0.02 -ilut_rate 1.1 -ilu_pivot_tol 1e-9 "
                "-scale none -omp_num_threads 1",
                legacy_rcm[step],legacy_scale[step]);
            changed=LIS_FALSE;
            err=lis_solver_set_option_replace_if_changed(
                options,solver,&changed);
            if(err || changed!=LIS_TRUE || solver->sequence_precon!=NULL)
                goto cleanup;
            if(solver->ilutp_enabled!=0 ||
               solver->ilut_rcm!=legacy_rcm[step] ||
               solver->ilut_row_scale!=legacy_scale[step])
                goto cleanup;
            err=lis_vector_set_all(0.0,x);if(err)goto cleanup;
            err=lis_solve_sequence(A,b,x,solver);if(err)goto cleanup;
            if(solver->retcode!=LIS_SUCCESS ||
               !solution_close(x,truth) ||
               solver->sequence_precon==NULL)goto cleanup;
            saved=solver->sequence_precon;
            changed=LIS_TRUE;
            err=lis_solver_set_option_replace_if_changed(
                options,solver,&changed);
            if(err || changed!=LIS_FALSE ||
               solver->sequence_precon!=saved)goto cleanup;
        }
    }
    failed=0;
cleanup:
    if(failed)fprintf(stderr,
        "ILUTP option_replace lifecycle failed step=%d err=%d changed=%d\n",
        step,(int)err,(int)changed);
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(truth)lis_vector_destroy(truth);
    if(A)lis_matrix_destroy(A);
    return failed;
}

/* Hybrid must preserve an opt-in ILUTP policy in its inner ILUT
 * preconditioner. The ordinary Hybrid/USER default remains untouched. */
/* Equil is defined for assembled CSR, not matrix-free USER matrices.
 * Hybrid must fail closed before attempting any nested factorization. */
static LIS_INT hybrid_equil_user_matvec(
    void *user_data, const LIS_SCALAR *x, LIS_SCALAR *y)
{
    LIS_INT i;
    (void)user_data;
    for(i=0;i<REG_N;i++)y[i]=x[i];
    return LIS_SUCCESS;
}
static int check_hybrid_equil_user_rejection(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT err=0;
    int failed=1;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);if(err)goto cleanup;
    err=lis_matrix_set_size(A,0,REG_N);if(err)goto cleanup;
    err=lis_matrix_set_user(A,NULL,hybrid_equil_user_matvec,NULL);
    if(err || A->matrix_type!=LIS_MATRIX_USER)goto cleanup;
    err=lis_solver_create(&solver);if(err)goto cleanup;
    solver->A=A;
    err=lis_solver_set_option(
        "-i fgmres -p hybrid -hybrid_i gmres -hybrid_p ilut "
        "-hybrid_maxiter 3 -ilutp 0 -ilut_equil 1 "
        "-scale none -omp_num_threads 1",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err!=LIS_ERR_NOT_IMPLEMENTED)goto cleanup;
    pc=NULL;
    err=lis_solver_set_option("-hybrid_p none",solver);if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err!=LIS_ERR_ILL_ARG)goto cleanup;
    pc=NULL;
    failed=0;
cleanup:
    if(failed)fprintf(stderr,"Hybrid Equil USER guard failed err=%d\n",(int)err);
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(A)lis_matrix_destroy(A);
    return failed;
}

static int check_hybrid_ilutp(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL,inner=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR truth=NULL,b=NULL,x=NULL;
    LIS_INT err=0,i;
    int failed=1;

    err=make_sparse_matrix(&A,0);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&truth);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&b);if(err)goto cleanup;
    err=lis_vector_duplicate(A,&x);if(err)goto cleanup;
    for(i=0;i<REG_N;i++)truth->value[i]=(LIS_SCALAR)(1.1+0.02*i);
    err=lis_matvec(A,truth,b);if(err)goto cleanup;
    err=lis_solver_create(&solver);if(err)goto cleanup;
    solver->A=A;
    err=lis_solver_set_option(
        "-i fgmres -p hybrid -hybrid_i gmres -hybrid_p ilut "
        "-hybrid_maxiter 40 -hybrid_restart 20 -hybrid_tol 1e-12 "
        "-ilutp 1 -ilutp_full 1 -ilutp_threshold 0.1 "
        "-ilutp_full_limit 5000 -ilut_rcm 1 -ilut_row_scale 1 "
        "-ilut_equil 1 "
        "-ilut_drop 0.02 -ilut_rate 1.1 -ilu_pivot_tol 0 "
        "-scale none -omp_num_threads 1",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);if(err){pc=NULL;goto cleanup;}
    inner=pc->solver;
    if(!inner || !inner->precon ||
       !inner->ilutp_enabled || !inner->ilutp_full ||
       !inner->ilut_rcm || !inner->ilut_row_scale ||
       !inner->ilut_equil || !inner->precon->ilut_col_scale ||
       fabs(inner->ilutp_threshold-0.1)>1e-12 ||
       inner->ilutp_full_limit!=5000 ||
       !inner->precon->ilutp_colperm)
        goto cleanup;
    solver->precon=pc;
    err=lis_psolve_hybrid(solver,b,x);
    if(err || !solution_close(x,truth))goto cleanup;

    solver->precon=NULL;
    lis_precon_destroy(pc);pc=NULL;

    /* Half-storage policy must propagate to inner ILUTP and fail closed. */
    err=lis_solver_set_precon_half(solver,LIS_PRECON_HALF_ON);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err!=LIS_ERR_NOT_IMPLEMENTED)goto cleanup;
    pc=NULL; /* LIS destroyed the failed nested object */
    err=lis_solver_set_precon_half(solver,LIS_PRECON_HALF_OFF);
    if(err)goto cleanup;

    /* Equil by itself must also reach the inner ILUT even if
     * ILUTP is disabled.  The outer solver must remain unaffected. */
    err=lis_solver_set_option("-ilutp 0 -ilutp_full 0",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);if(err){pc=NULL;goto cleanup;}
    inner=pc->solver;
    if(!inner || !inner->precon || inner->ilutp_enabled ||
       !inner->ilut_equil || !inner->precon->ilut_col_scale ||
       inner->precon->ilutp_colperm)
        goto cleanup;
    solver->precon=pc;
    err=lis_psolve_hybrid(solver,b,x);
    if(err || !solution_close(x,truth))goto cleanup;
    solver->precon=NULL;
    lis_precon_destroy(pc);pc=NULL;

    /* Equil-only with a non-ILUT nested preconditioner must reject
     * rather than silently ignore requested scaling. */
    err=lis_solver_set_option("-hybrid_p none",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err!=LIS_ERR_ILL_ARG)goto cleanup;
    pc=NULL;

    /* An ILUTP request with a different Hybrid inner preconditioner
     * must fail instead of silently ignoring the option. */
    err=lis_solver_set_option("-hybrid_p none",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err!=LIS_ERR_ILL_ARG)goto cleanup;
    pc=NULL;
    failed=0;
cleanup:
    if(failed)fprintf(stderr,"ILUTP Hybrid inner-LU failed err=%d\n",(int)err);
    if(solver)solver->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(truth)lis_vector_destroy(truth);
    if(A)lis_matrix_destroy(A);
    return failed;
}

/* Half storage is a legacy ILUT optimization: opt-in ILUTP must not
 * silently compress factors or fall back to a different algorithm. */
static int check_ilutp_half_guard(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT err=0;
    int failed=1;
    err=make_sparse_matrix(&A,0);if(err)goto cleanup;
    err=lis_solver_create(&solver);if(err)goto cleanup;
    solver->A=A;
    err=lis_solver_set_option(
        "-p ilut -ilutp 1 -ilutp_threshold 0.5 "
        "-scale none -omp_num_threads 1",solver);
    if(err)goto cleanup;
    err=lis_solver_set_precon_half(solver,LIS_PRECON_HALF_ON);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err!=LIS_ERR_NOT_IMPLEMENTED)
        goto cleanup;
    pc=NULL; /* failed preconditioner already destroyed by LIS */
    err=lis_solver_set_option("-ilutp 0",solver);
    if(err)goto cleanup;
    err=lis_precon_create(solver,&pc);
    if(err){pc=NULL;goto cleanup;}
    if(pc->L==NULL || pc->U==NULL || pc->D==NULL)goto cleanup;
    failed=0;
cleanup:
    if(failed)fprintf(stderr,"ILUTP half-precision guard failed err=%d\n",
                      (int)err);
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(A)lis_matrix_destroy(A);
    return failed;
}

/* Complete-fill mode is an in-library alternative to incomplete LU;
 * verify Ax and A^T x, a deliberately weak ILUTP control, and the
 * explicit factor-memory budget without relying on external solvers. */
static int check_full_fill(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR truth=NULL,b=NULL,bt=NULL,x=NULL,r=NULL;
    LIS_INT e,i,nnzl=0,nnzu=0;
    double weak=0.0,bnorm=0.0,rnorm=0.0,maxerr=0.0;
    LIS_INT weak_nnz=0;
    int failed=1;

    e=make_sparse_matrix(&A,0);if(e)goto done;
    e=lis_vector_duplicate(A,&truth);if(e)goto done;
    e=lis_vector_duplicate(A,&b);if(e)goto done;
    e=lis_vector_duplicate(A,&bt);if(e)goto done;
    e=lis_vector_duplicate(A,&x);if(e)goto done;
    e=lis_vector_duplicate(A,&r);if(e)goto done;
    for(i=0;i<REG_N;i++)truth->value[i]=1.0+0.3*sin((double)i*0.13);
    e=lis_matvec(A,truth,b);if(e)goto done;
    e=lis_matvech(A,truth,bt);if(e)goto done;
    e=lis_vector_nrm2(b,&bnorm);if(e || !(bnorm>0))goto done;
    e=lis_solver_create(&solver);if(e)goto done;
    solver->A=A;
    e=lis_solver_set_option(
        "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 1 "
        "-ilut_drop 0.5 -ilut_rate 0.2 -ilu_pivot_tol 0 "
        "-scale none -omp_num_threads 1",solver);if(e)goto done;
    /* Incomplete control has the same pivot policy but tiny fill. */
    e=lis_precon_create(solver,&pc);if(e){pc=NULL;goto done;}
    solver->precon=pc;
    e=lis_psolve_ilut_csr(solver,b,x);if(e)goto done;
    e=lis_matvec(A,x,r);if(e)goto done;
    e=lis_vector_axpy(-1.0,b,r);if(e)goto done;
    e=lis_vector_nrm2(r,&rnorm);if(e)goto done;
    weak=(double)rnorm/(double)bnorm;
    if(!isfinite(weak) || weak<0.0)goto done;
    for(i=0;i<REG_N;i++)weak_nnz+=pc->L->nnz[i]+pc->U->nnz[i];
    solver->precon=NULL;
    lis_precon_destroy(pc);pc=NULL;

    e=lis_solver_set_option("-ilutp_full 1 -ilutp_full_limit 1",solver);
    if(e)goto done;
    e=lis_precon_create(solver,&pc);
    if(e!=LIS_OUT_OF_MEMORY)goto done;
    pc=NULL; /* create destroys failed partial factors */
    e=lis_solver_set_option("-ilutp_full_limit 5000",solver);if(e)goto done;
    e=lis_precon_create(solver,&pc);if(e){pc=NULL;goto done;}
    if(!solver->ilutp_full || pc->ilutp_colperm==NULL)goto done;
    for(i=0;i<REG_N;i++){nnzl+=pc->L->nnz[i];nnzu+=pc->U->nnz[i];}
    if(nnzl+nnzu<=weak_nnz || nnzl+nnzu>5000)goto done;
    solver->precon=pc;
    e=lis_psolve_ilut_csr(solver,b,x);if(e)goto done;
    for(i=0;i<REG_N;i++) {
        double d=fabs(x->value[i]-truth->value[i]);
        if(d>maxerr)maxerr=d;
    }
    if(maxerr>1e-10)goto done;
    /* Check Ax=b while x is still the forward solve result. */
    e=lis_matvec(A,x,r);if(e)goto done;
    e=lis_vector_axpy(-1.0,b,r);if(e)goto done;
    e=lis_vector_nrm2(r,&rnorm);if(e)goto done;
    if((double)rnorm/(double)bnorm>1e-11)goto done;
    e=lis_psolveh_ilut_csr(solver,bt,x);if(e)goto done;
    for(i=0;i<REG_N;i++) {
        double d=fabs(x->value[i]-truth->value[i]);
        if(d>maxerr)maxerr=d;
    }
    if(maxerr>1e-10)goto done;
    /* Transpose solve has its own physical A^T x = bt check. */
    e=lis_matvech(A,x,r);if(e)goto done;
    e=lis_vector_axpy(-1.0,bt,r);if(e)goto done;
    {
        LIS_REAL btnorm,transnorm;
        e=lis_vector_nrm2(bt,&btnorm);if(e || !(btnorm>0.0))goto done;
        e=lis_vector_nrm2(r,&transnorm);if(e)goto done;
        if((double)transnorm/(double)btnorm>1e-11)goto done;
    }
    printf("\nILUTP_FULL n=%d weak_relres=%.9g full_relres=%.9g "
           "maxerr=%.9g weak_nnz=%d factor_nnz=%d\n",(int)REG_N,
           weak,(double)rnorm/(double)bnorm,maxerr,
           (int)weak_nnz,(int)(nnzl+nnzu));
    failed=0;
done:
    if(failed)fprintf(stderr,"ILUTP_FULL FAIL err=%d weak=%g fullmaxerr=%g\n",
                       (int)e,weak,maxerr);
    if(solver)solver->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    if(r)lis_vector_destroy(r);
    if(x)lis_vector_destroy(x);
    if(bt)lis_vector_destroy(bt);
    if(b)lis_vector_destroy(b);
    if(truth)lis_vector_destroy(truth);
    if(A)lis_matrix_destroy(A);
    return failed;
}


/* A nonzero original diagonal may become a zero Schur pivot after
 * incomplete elimination. Reject that factor explicitly (no fallback),
 * rather than producing an invalid inverse diagonal. */
static int check_singular_pivot_rejection(void)
{
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON precon=NULL;
    LIS_INT err,i,j;
    int failed=1;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);if(err)goto done;
    err=lis_matrix_set_size(A,0,2);if(err)goto done;
    for(i=0;i<2;i++)
        for(j=0;j<2;j++)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,j,1.0,A);
            if(err)goto done;
        }
    err=lis_matrix_set_type(A,LIS_MATRIX_CSR);if(err)goto done;
    err=lis_matrix_assemble(A);if(err)goto done;
    err=lis_solver_create(&solver);if(err)goto done;
    err=lis_solver_set_option(
       "-i fgmres -p ilut -scale none -ilutp 1 -ilutp_threshold 0.5 "
       "-ilut_drop 0 -ilut_rate 8 -ilut_rcm 0 -ilut_equil 0 "
       "-ilu_pivot_tol 0",solver);
    if(err)goto done;
    solver->A=A;
    err=lis_precon_create(solver,&precon);
    if(err!=LIS_BREAKDOWN)
    {
        fprintf(stderr,"ILUTP singular pivot expected breakdown, got %d\n",(int)err);
        if(err==LIS_SUCCESS)lis_precon_destroy(precon);
        precon=NULL;
        goto done;
    }
    precon=NULL; /* failing factory already destroyed its preconditioner */
    printf("ILUTP_SINGULAR_ZERO_PIVOT_REJECTED PASS\n");
    failed=0;
done:
    if(precon)lis_precon_destroy(precon);
    if(solver)lis_solver_destroy(solver);
    if(A)lis_matrix_destroy(A);
    return failed;
}


#if !defined(USE_MPI)
/* Compare both RAS architectures and the compact export against dense
 * independent domain solves. Exercise both -ilut_ras_view 0 and 1. */
static int same_factor_rows(const LIS_ILU_CSR_EXPORT *a,const LIS_ILU_CSR_EXPORT *b)
{
    size_t n=(size_t)a->n,nnz=(size_t)a->nnz;
    return a->n==b->n && a->nnz==b->nnz &&
        !memcmp(a->ptr,b->ptr,(n+1)*sizeof(*a->ptr)) &&
        !memcmp(a->index,b->index,nnz*sizeof(*a->index)) &&
        !memcmp(a->value,b->value,nnz*sizeof(*a->value));
}
static int same_domain_factors(const LIS_ILUTP_BLOCK_EXPORT *a,
    const LIS_ILUTP_BLOCK_EXPORT *b)
{
    size_t n=(size_t)a->n;
    return a->n==b->n && a->factor_epoch!=b->factor_epoch &&
        !memcmp(a->global,b->global,n*sizeof(*a->global)) &&
        !memcmp(a->row_perm,b->row_perm,n*sizeof(*a->row_perm)) &&
        !memcmp(a->col_perm,b->col_perm,n*sizeof(*a->col_perm)) &&
        !memcmp(a->diag,b->diag,n*sizeof(*a->diag)) &&
        !memcmp(a->row_scale,b->row_scale,n*sizeof(*a->row_scale)) &&
        !memcmp(a->col_scale,b->col_scale,n*sizeof(*a->col_scale)) &&
        same_factor_rows(&a->L,&b->L) && same_factor_rows(&a->U,&b->U);
}
static int check_ras_domain_export(int view,int scaled,int full)
{
    enum { M=9 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,adj=NULL,unit=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_ILUTP_BLOCK_EXPORT v={0},reference[3]={{0}};
    LIS_ILUTP_DISJOINT_EXPORT block_factor={0};
    LIS_INT *ptr=NULL,*ind=NULL;
    LIS_SCALAR *val=NULL;
    double mat[M][M],dense[M][M+1],work[M],expected[M],packed[M],tmp;
    LIS_INT i,j,k,d,t,nz=0,pos=0,g,q,overlap,pivot;
    int fail=1,expect_direct=view && !scaled;
    uint64_t previous_epoch=0,epoch=0;
    char options[512];
#ifdef _OPENMP
    int old_threads=omp_get_max_threads(),old_dynamic=omp_get_dynamic();
    omp_set_dynamic(0);
#endif
    if(sizeof(LIS_SCALAR)!=sizeof(double)) { fail=0; goto done; }
    for(i=0;i<M;i++) for(j=0;j<M;j++) {
        mat[i][j]=(i==j)?(i==0?0.0:8.0+0.1*i):
            (i==j+1 || j==i+1 ? -0.5-0.1*(i+j):0.0);
    }
    mat[0][1]=3.0; mat[1][0]=2.0;
    for(i=0;i<M;i++) for(j=0;j<M;j++) if(mat[i][j]!=0.0) nz++;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,M) ||
       lis_matrix_malloc_csr(M,nz,&ptr,&ind,&val)) goto done;
    ptr[0]=0;
    for(i=0;i<M;i++) {
        for(j=0;j<M;j++) if(mat[i][j]!=0.0) {
            ind[pos]=j;val[pos++]=(LIS_SCALAR)mat[i][j];
        }
        ptr[i+1]=pos;
    }
    if(lis_matrix_set_csr(nz,ptr,ind,val,A)) goto done;
    ptr=NULL;ind=NULL;val=NULL;
    if(lis_matrix_assemble(A) || lis_vector_duplicate(A,&b) ||
       lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&adj) ||
       lis_vector_duplicate(A,&unit)) goto done;
    for(i=0;i<M;i++) b->value[i]=(LIS_SCALAR)(1.0+0.2*i);

    for(overlap=0;overlap<=2;overlap++) {
        if(lis_solver_create(&solver) || lis_solver_set_matrix(A,solver)) goto done;
        snprintf(options,sizeof(options),
            "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 1 "
            "-ilutp_full %d -ilutp_full_limit 10000 -ilut_rcm %d "
            "-ilut_row_scale %d -ilut_equil %d -scale none "
            "-ilut_ras_domains 3 -ilut_ras_overlap %d -ilut_schur 0 "
            "-ilut_ras_view %d -ilut_drop 0.01 -ilut_rate 2",
            full,scaled,scaled,scaled,(int)overlap,view);
        if(lis_solver_set_option(options,solver)) goto done;
#ifdef _OPENMP
        omp_set_num_threads(3);
#endif
        if(lis_precon_create(solver,&pc)) goto done;
        solver->precon=pc;
        if(lis_psolve_ilut_ras(solver,b,x)) goto done;
        for(i=0;i<M;i++) expected[i]=packed[i]=NAN;
        epoch=0;
        for(d=0;d<3;d++) {
            if(lis_ilutp_ras_export_domain(solver,d,&v) ||
               v.n<1 || v.n>M || v.direct!=expect_direct || v.overlap!=overlap ||
               !v.factor_epoch || v.factor_epoch==previous_epoch ||
               (d && v.factor_epoch!=epoch)) goto done;
            epoch=v.factor_epoch;
            {
                int reach[M]={0},old[M],depth,expected_count=0;
                for(i=v.core_begin;i<v.core_end;i++) reach[i]=1;
                for(depth=0;depth<overlap;depth++) {
                    memcpy(old,reach,sizeof(reach));
                    for(i=0;i<M;i++) if(old[i])
                        for(j=0;j<M;j++) if(mat[i][j]!=0.0) reach[j]=1;
                }
                for(i=0;i<M;i++) if(reach[i]) {
                    if(expected_count>=v.n || v.global[expected_count]!=i) goto done;
                    expected_count++;
                }
                if(expected_count!=v.n) goto done;
            }
            for(i=0;i<v.n;i++) {
                for(j=0;j<v.n;j++) dense[i][j]=mat[v.global[i]][v.global[j]];
                dense[i][v.n]=(double)b->value[v.global[i]];
                work[i]=(double)b->value[v.global[v.row_perm[i]]]*v.row_scale[i];
            }
            /* Exact dense comparison only in full-fill mode. */
            if(full) {
            for(k=0;k<v.n;k++) {
                pivot=k;
                for(i=k+1;i<v.n;i++) if(fabs(dense[i][k])>fabs(dense[pivot][k])) pivot=i;
                if(fabs(dense[pivot][k])<1e-14) goto done;
                for(j=k;j<=v.n;j++) {
                    tmp=dense[k][j];dense[k][j]=dense[pivot][j];dense[pivot][j]=tmp;
                }
                for(i=k+1;i<v.n;i++) {
                    tmp=dense[i][k]/dense[k][k];
                    for(j=k+1;j<=v.n;j++) dense[i][j]-=tmp*dense[k][j];
                    dense[i][k]=0.0;
                }
            }
            for(i=v.n;i-->0;) {
                for(j=i+1;j<v.n;j++) dense[i][v.n]-=dense[i][j]*dense[j][v.n];
                dense[i][v.n]/=dense[i][i];
                g=v.global[i];
                if(g>=v.core_begin && g<v.core_end) expected[g]=dense[i][v.n];
            }
            }
            /* Packed triangular action in the precise exported order. */
            for(i=0;i<v.n;i++) for(t=v.L.ptr[i];t<v.L.ptr[i+1];t++)
                work[i]-=v.L.value[t]*work[v.L.index[t]];
            for(i=v.n;i-->0;) {
                for(t=v.U.ptr[i];t<v.U.ptr[i+1];t++)
                    work[i]-=v.U.value[t]*work[v.U.index[t]];
                work[i]*=v.diag[i];
            }
            for(i=0;i<v.n;i++) {
                q=v.col_perm[i];g=v.global[v.row_perm[q]];
                if(g>=v.core_begin && g<v.core_end) packed[g]=work[i]*v.col_scale[q];
            }
            if(expect_direct && !full) { reference[d]=v; memset(&v,0,sizeof(v)); }
            lis_ilutp_ras_export_destroy(&v);
        }
        for(i=0;i<M;i++)
            if(!isfinite(packed[i]) || !isfinite((double)x->value[i]) ||
               (full && (!isfinite(expected[i]) || fabs(expected[i]-(double)x->value[i])>1e-10)) ||
               fabs(packed[i]-(double)x->value[i])>1e-12)
                goto done;
        if(expect_direct && overlap==0) {
            if(lis_ilutp_ras_export_disjoint(solver,&block_factor) ||
               block_factor.n!=M || block_factor.factor_epoch!=epoch)goto done;
            for(i=0;i<M;i++)
                work[i]=(double)b->value[block_factor.perm[i]]*block_factor.row_scale[i];
            for(i=0;i<M;i++)for(j=0;j<block_factor.L->nnz[i];j++)
                work[i]-=block_factor.L->value[i][j]*work[block_factor.L->index[i][j]];
            for(i=M;i-->0;) {
                for(j=0;j<block_factor.U->nnz[i];j++)
                    work[i]-=block_factor.U->value[i][j]*work[block_factor.U->index[i][j]];
                work[i]*=block_factor.diag[i];
            }
            for(i=0;i<M;i++) {
                q=block_factor.colperm[i];
                g=block_factor.perm[q];
                if(fabs(work[i]*block_factor.col_scale[q]-(double)x->value[g])>1e-12)
                    goto done;
            }
            lis_ilutp_ras_export_disjoint_destroy(&block_factor);
        } else if(lis_ilutp_ras_export_disjoint(solver,&block_factor)!=LIS_ERR_NOT_IMPLEMENTED)
            goto done;
        if(expect_direct) {
            /* Explicit transpose of the actual forward action, not an
             * independently repeated implementation of the adjoint kernel. */
            if(lis_psolveh_dispatch(solver,b,adj)) goto done;
            for(j=0;j<M;j++) {
                tmp=0;
                for(i=0;i<M;i++) unit->value[i]=(LIS_SCALAR)(i==j);
                if(lis_psolve_dispatch(solver,unit,x)) goto done;
                for(i=0;i<M;i++) tmp+=(double)x->value[i]*(double)b->value[i];
                if(fabs(tmp-(double)adj->value[j])>1e-12*(1+fabs(tmp))) goto done;
            }
            if(lis_vector_copy(b,unit) || lis_psolveh_dispatch(solver,unit,unit)) goto done;
            for(i=0;i<M;i++) if(unit->value[i]!=adj->value[i]) goto done;
        } else if(lis_psolveh_ilut_ras(solver,b,adj)!=LIS_ERR_NOT_IMPLEMENTED) goto done;
        if(expect_direct && !full) {
            /* Rebuild on the exact same matrix with the legacy architecture.
             * A new factor epoch is required even if every byte agrees. */
            solver->precon=NULL;
            lis_precon_destroy(pc);pc=NULL;
            if(lis_solver_set_option("-ilut_ras_view 0",solver) ||
               lis_precon_create(solver,&pc)) goto done;
            solver->precon=pc;
            for(d=0;d<3;d++) {
                if(lis_ilutp_ras_export_domain(solver,d,&v) || v.direct ||
                   !same_domain_factors(&v,&reference[d])) goto done;
                lis_ilutp_ras_export_destroy(&reference[d]);
                lis_ilutp_ras_export_destroy(&v);
            }
        }
        previous_epoch=epoch;
        /* Marking a different generation must prevent stale snapshot export. */
        A->value_generation++;
        if(lis_ilutp_ras_export_domain(solver,0,&v)!=LIS_ERR_ILL_ARG || v.n)
            goto done;
        solver->precon=NULL;
        lis_precon_destroy(pc);pc=NULL;
        lis_solver_destroy(solver);solver=NULL;
    }
    fail=0;
done:
    lis_ilutp_ras_export_destroy(&v);
    for(d=0;d<3;d++) lis_ilutp_ras_export_destroy(&reference[d]);
    lis_ilutp_ras_export_disjoint_destroy(&block_factor);
    if(solver) solver->precon=NULL;
    if(pc) lis_precon_destroy(pc);
    if(solver) lis_solver_destroy(solver);
    if(unit) lis_vector_destroy(unit);
    if(adj) lis_vector_destroy(adj);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    lis_free(ptr);lis_free(ind);lis_free(val);
#ifdef _OPENMP
    omp_set_num_threads(old_threads);omp_set_dynamic(old_dynamic);
#endif
    printf("ILUTP RAS domain snapshot direct=%d %s\n",expect_direct,fail?"FAIL":"PASS");
    return fail;
}
static int check_many_direct_domains(void)
{
    enum { ROWS=67,DOMAINS=32 };
    LIS_MATRIX A=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_ILUTP_BLOCK_EXPORT v={0};
    LIS_INT i,d,overlap,rc;
    int fail=1;
    char opt[256];
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,ROWS))
        goto done;
    for(i=0;i<ROWS;i++) {
        /* RCO->CSR preserves insertion order; direct view needs sorted rows. */
        if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,A))goto done;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,4.0,A))goto done;
        if(i+1<ROWS && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.5,A))goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_vector_set_all(1.0,b)) goto done;
    for(overlap=0;overlap<=2;overlap++) {
        if(lis_solver_create(&s) || lis_solver_set_matrix(A,s)) goto done;
        snprintf(opt,sizeof(opt),"-i fgmres -p ilut -scale none -ilutp 1 "
            "-ilutp_full 1 -ilutp_threshold 1 -ilut_ras_domains %d "
            "-ilut_ras_overlap %d -ilut_ras_view 1",DOMAINS,(int)overlap);
        if(lis_solver_set_option(opt,s))goto done;
        rc=lis_precon_create(s,&pc);
        if(rc){fprintf(stderr,"32-domain setup overlap=%d rc=%d\n",(int)overlap,(int)rc);goto done;}
        s->precon=pc;
        for(d=0;d<DOMAINS;d++) {
            LIS_INT start=d*ROWS/DOMAINS,end=(d+1)*ROWS/DOMAINS;
            LIS_INT lo=start>overlap?start-overlap:0;
            LIS_INT hi=end+overlap<ROWS?end+overlap:ROWS;
            if(lis_ilutp_ras_export_domain(s,d,&v) || !v.direct ||
               v.domains!=DOMAINS || v.core_begin!=start || v.core_end!=end ||
               v.n!=hi-lo) goto done;
            for(i=0;i<v.n;i++) if(v.global[i]!=lo+i)goto done;
            lis_ilutp_ras_export_destroy(&v);
        }
        if(lis_psolve_dispatch(s,b,x) || lis_psolveh_dispatch(s,b,x))goto done;
        s->precon=NULL;lis_precon_destroy(pc);pc=NULL;
        if(lis_solver_set_option("-ilut_ras_view 0",s))goto done;
        rc=lis_precon_create(s,&pc);
        if(rc!=LIS_ERR_NOT_IMPLEMENTED || pc)goto done;
        lis_solver_destroy(s);s=NULL;
    }
    fail=0;
done:
    lis_ilutp_ras_export_destroy(&v);
    if(s)s->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);
    if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);
    printf("32 direct RAS domains with overlap 0..2 %s\n",fail?"FAIL":"PASS");
    return fail;
}

#endif

int main(int argc,char **argv)
{
    int failed=0;
    LIS_INT err;
    LIS_SOLVER solver=NULL;
    LIS_INT rcm,scale,equil;
    err=lis_initialize(&argc,&argv);if(err)return 1;
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    /* Full-fill mode is independently tested with Equil and with RCM. */
    for(rcm=0;rcm<=1;rcm++)
        for(scale=0;scale<=1;scale++)
            for(equil=0;equil<=1;equil++)
            {
                failed|=run_one(rcm,scale,equil,0,1);
                failed|=run_one(rcm,scale,equil,1,1);
#if !defined(USE_MPI)
                if(sizeof(LIS_SCALAR)==8)
                {
                    failed|=run_one(rcm,scale,equil,0,2);
                    failed|=run_one(rcm,scale,equil,1,2);
                }
#endif
                failed|=check_tau_zero(rcm,scale,equil,0.0);
                failed|=check_tau_zero(rcm,scale,equil,1e-300);
            }
    failed|=check_fgmres_sequence();
#if !defined(USE_MPI)
    failed|=check_native_fp32();
    failed|=check_fp32_range_and_guards();
    failed|=check_direct_symbolic_layout();
    failed|=check_ras_domain_export(0,0,1);
    failed|=check_ras_domain_export(1,0,1);
    failed|=check_ras_domain_export(1,1,1);
    failed|=check_ras_domain_export(0,0,0);
    failed|=check_ras_domain_export(1,0,0);
    failed|=check_many_direct_domains();
#endif
    failed|=check_no_swap_kernel();
    failed|=check_option_replace();
    failed|=check_hybrid_ilutp();
    failed|=check_hybrid_equil_user_rejection();
    failed|=check_ilutp_half_guard();
    failed|=check_full_fill();
    failed|=check_singular_pivot_rejection();
    err=lis_solver_create(&solver);
    if(err)failed=1;
    else
    {
        if(fabs(solver->ilutp_threshold-0.5)>1e-12 || solver->ilutp_full ||
           solver->ilut_equil)failed=1;
        if(lis_solver_set_option("-p ilut -ilutp 1 -ilutp_threshold 0.5",
                                  solver)!=LIS_SUCCESS ||
           !solver->ilutp_enabled ||
           fabs(solver->ilutp_threshold-0.5)>1e-12 ||
           lis_solver_set_option("-ilutp_threshold 2.0",solver)==LIS_SUCCESS ||
           lis_solver_set_option("-ilutp_full_limit nope",solver)==LIS_SUCCESS ||
           lis_solver_set_option("-ilutp_full 2",solver)==LIS_SUCCESS ||
           lis_solver_set_option("-ilut_equil 2",solver)==LIS_SUCCESS)
            failed=1;
        lis_solver_destroy(solver);
    }
    lis_finalize();
    if(!failed)printf("\ntestilutp: PASS\n");
    return failed;
}

#endif /* real-double only */
