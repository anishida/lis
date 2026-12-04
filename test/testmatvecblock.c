#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif

#include "lislib.h"
#include <math.h>
#include <stdio.h>

#define BLOCK_NVECS 3
#define BLOCK_FACTOR ((LIS_REAL)2.0)

typedef struct
{
        LIS_INT n;

        LIS_INT scalar_matvec_calls;
        LIS_INT scalar_matvech_calls;

        LIS_INT block_matvec_calls;
        LIS_INT block_matvech_calls;

        LIS_INT fail_block_matvec;
        LIS_INT fail_block_matvech;
} USER_BLOCK_CTX;


static void scalar_set_real(
        LIS_SCALAR *x,
        LIS_REAL value)
{
#if defined(_COMPLEX) && !defined(HAVE_COMPLEX_H)
        (*x)[0] = value;
        (*x)[1] = (LIS_REAL)0.0;
#else
        *x = (LIS_SCALAR)value;
#endif
}


static void scalar_scale_real(
        LIS_SCALAR *dst,
        const LIS_SCALAR *src,
        LIS_REAL factor)
{
#if defined(_COMPLEX) && !defined(HAVE_COMPLEX_H)
        (*dst)[0] = factor * (*src)[0];
        (*dst)[1] = factor * (*src)[1];
#else
        *dst = (LIS_SCALAR)(factor * (*src));
#endif
}


static int scalar_equal(
        const LIS_SCALAR *a,
        const LIS_SCALAR *b)
{
#if defined(_COMPLEX) && !defined(HAVE_COMPLEX_H)
        return
                (*a)[0] == (*b)[0] &&
                (*a)[1] == (*b)[1];
#else
        return *a == *b;
#endif
}


static void reset_counts(
        USER_BLOCK_CTX *ctx)
{
        ctx->scalar_matvec_calls = 0;
        ctx->scalar_matvech_calls = 0;

        ctx->block_matvec_calls = 0;
        ctx->block_matvech_calls = 0;
}


static LIS_INT user_matvec(
        void *user_data,
        const LIS_SCALAR *x,
        LIS_SCALAR *y)
{
        USER_BLOCK_CTX *ctx;
        LIS_INT i;

        ctx = (USER_BLOCK_CTX *)user_data;

        ctx->scalar_matvec_calls++;

        for(i=0;i<ctx->n;i++)
        {
                scalar_scale_real(
                        &y[i],
                        &x[i],
                        BLOCK_FACTOR);
        }

        return LIS_SUCCESS;
}


static LIS_INT user_matvech(
        void *user_data,
        const LIS_SCALAR *x,
        LIS_SCALAR *y)
{
        USER_BLOCK_CTX *ctx;
        LIS_INT i;

        ctx = (USER_BLOCK_CTX *)user_data;

        ctx->scalar_matvech_calls++;

        for(i=0;i<ctx->n;i++)
        {
                scalar_scale_real(
                        &y[i],
                        &x[i],
                        BLOCK_FACTOR);
        }

        return LIS_SUCCESS;
}


static LIS_INT user_matvec_block(
        void *user_data,
        LIS_INT nvec,
        LIS_VECTOR X[],
        LIS_VECTOR Y[])
{
        USER_BLOCK_CTX *ctx;
        LIS_INT i,j;

        ctx = (USER_BLOCK_CTX *)user_data;

        ctx->block_matvec_calls++;

        if( ctx->fail_block_matvec )
        {
                return LIS_ERR_ILL_ARG;
        }

        for(j=0;j<nvec;j++)
        {
                for(i=0;i<ctx->n;i++)
                {
                        scalar_scale_real(
                                &Y[j]->value[i],
                                &X[j]->value[i],
                                BLOCK_FACTOR);
                }
        }

        return LIS_SUCCESS;
}


static LIS_INT user_matvech_block(
        void *user_data,
        LIS_INT nvec,
        LIS_VECTOR X[],
        LIS_VECTOR Y[])
{
        USER_BLOCK_CTX *ctx;
        LIS_INT i,j;

        ctx = (USER_BLOCK_CTX *)user_data;

        ctx->block_matvech_calls++;

        if( ctx->fail_block_matvech )
        {
                return LIS_ERR_ILL_ARG;
        }

        for(j=0;j<nvec;j++)
        {
                for(i=0;i<ctx->n;i++)
                {
                        scalar_scale_real(
                                &Y[j]->value[i],
                                &X[j]->value[i],
                                BLOCK_FACTOR);
                }
        }

        return LIS_SUCCESS;
}


static void fill_vectors(
        LIS_VECTOR X[],
        LIS_VECTOR Y[],
        LIS_INT nvec,
        LIS_INT n)
{
        LIS_INT i,j;

        for(j=0;j<nvec;j++)
        {
                for(i=0;i<n;i++)
                {
                        scalar_set_real(
                                &X[j]->value[i],
                                (LIS_REAL)(
                                        10*(j+1) +
                                        (i+1)));

                        scalar_set_real(
                                &Y[j]->value[i],
                                (LIS_REAL)-1.0);
                }
        }
}


static int check_values(
        LIS_VECTOR X[],
        LIS_VECTOR Y[],
        LIS_INT nvec,
        LIS_INT n)
{
        LIS_INT i,j;
        LIS_SCALAR expected;

        for(j=0;j<nvec;j++)
        {
                for(i=0;i<n;i++)
                {
                        scalar_scale_real(
                                &expected,
                                &X[j]->value[i],
                                BLOCK_FACTOR);

                        if( !scalar_equal(
                                &expected,
                                &Y[j]->value[i]) )
                        {
                                fprintf(
                                        stderr,
                                        "wrong block result: "
                                        "vec=%d row=%d\n",
                                        (int)j,
                                        (int)i);

                                return 1;
                        }
                }
        }

        return 0;
}



#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int check_block_cg(void)
{
    LIS_MATRIX a=NULL;
    LIS_VECTOR b[3]={NULL,NULL,NULL},x[3]={NULL,NULL,NULL};
    LIS_VECTOR truth[3]={NULL,NULL,NULL},w=NULL;
    LIS_VECTOR aliases[3];
    LIS_INT i,j,k,trial,err=0,steps,scalar[3],count;
    LIS_REAL rel[3],bn,rn;
    int failed=1;
    const LIS_REAL tol=1e-10;
    if(sizeof(LIS_SCALAR)!=8)return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,40))goto done;
    for(i=0;i<40;i++)
    {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,2.4+0.01*i,a))goto done;
        if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,a))goto done;
        if(i<39 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-1.0,a))goto done;
    }
    if(lis_matrix_set_type(a,LIS_MATRIX_CSR) || lis_matrix_assemble(a) ||
       lis_vector_duplicate(a,&w))goto done;
    for(j=0;j<3;j++)
        if(lis_vector_duplicate(a,&b[j]) || lis_vector_duplicate(a,&x[j]) ||
           lis_vector_duplicate(a,&truth[j]))goto done;
    for(trial=0;trial<5;trial++)
    {
        count=trial==4?1:3;
        for(j=0;j<count;j++)
        {
            for(i=0;i<40;i++)
                truth[j]->value[i]=sin(0.13*i+0.2)+cos((j+1)*0.17*i);
            if(trial==1 && j>0 && lis_vector_copy(truth[0],truth[j]))goto done;
            if(trial==2 && j==0 && lis_vector_set_all(0,truth[j]))goto done;
            if(lis_matvec(a,truth[j],b[j]) ||
               lis_vector_set_all(trial==2?0.25:0,x[j]))goto done;
            if(trial==3 && j==0 && lis_vector_copy(truth[j],x[j]))goto done;
        }
        err=lis_solve_block_cg(a,count,b,x,100,tol,&steps,scalar,rel);
        if(err || (trial==0 && steps<1) ||
           ((trial==1 || trial==3 || trial==4) && steps!=0))goto done;
        for(j=0;j<count;j++)
        {
            if(lis_matvec(a,x[j],w) || lis_vector_axpy(-1.0,b[j],w) ||
               lis_vector_nrm2(b[j],&bn) || lis_vector_nrm2(w,&rn))goto done;
            rn=bn>0?rn/bn:rn;
            if(!isfinite((double)rn) || rn>tol || fabs(rel[j]-rn)>1e-13 ||
               scalar[j]<0 || steps+scalar[j]>100)goto done;
            if((trial==1 || trial==4) && scalar[j]==0)goto done;
        }
        printf("NATIVE_BLOCK_CG case=%d block_steps=%d scalar_steps=%d/%d/%d PASS\n",
               (int)trial,(int)steps,(int)scalar[0],
               count>1?(int)scalar[1]:0,count>1?(int)scalar[2]:0);
    }
    /* Reject aliasing before touching the supplied solutions. */
    aliases[0]=b[0];aliases[1]=x[1];aliases[2]=x[2];
    if(lis_solve_block_cg(a,3,b,aliases,100,tol,&steps,scalar,rel)!=LIS_ERR_ILL_ARG)
        goto done;
    aliases[0]=x[0];aliases[1]=x[0];
    if(lis_solve_block_cg(a,2,b,aliases,100,tol,&steps,scalar,rel)!=LIS_ERR_ILL_ARG ||
       lis_solve_block_cg(a,0,b,x,100,tol,&steps,scalar,rel)!=LIS_ERR_ILL_ARG ||
       lis_solve_block_cg(a,1,b,x,100,NAN,&steps,scalar,rel)!=LIS_ERR_ILL_ARG)
        goto done;
    for(j=0;j<3;j++)if(lis_vector_set_all(0,x[j]))goto done;
    if(lis_solve_block_cg(a,3,b,x,0,tol,&steps,scalar,rel)!=LIS_MAXITER ||
       steps!=0 || scalar[0] || scalar[1] || scalar[2])goto done;
    if(lis_solve_block_cg(a,3,b,x,1,tol,&steps,scalar,rel)!=LIS_MAXITER ||
       steps>1 || steps+scalar[0]>1 || steps+scalar[1]>1 || steps+scalar[2]>1)
        goto done;
#ifdef LIS_TEST_OOM
    /* Every vector allocation can fail; all partial work is owned by
     * the call and must be released before returning. */
    {
        size_t baseline,calls,target;
        for(j=0;j<3;j++)if(lis_vector_set_all(0,x[j]))goto done;
        baseline=lis_test_oom_live();
        lis_test_oom_begin(0);
        err=lis_solve_block_cg(a,3,b,x,100,tol,&steps,scalar,rel);
        lis_test_oom_end();
        calls=lis_test_oom_calls();
        if(err || calls<18 || lis_test_oom_live()!=baseline)goto done;
        for(target=1;target<=calls;target++)
        {
            for(j=0;j<3;j++)if(lis_vector_set_all(0,x[j]))goto done;
            lis_test_oom_begin(target);
            err=lis_solve_block_cg(a,3,b,x,100,tol,&steps,scalar,rel);
            lis_test_oom_end();
            if(err!=LIS_OUT_OF_MEMORY || lis_test_oom_live()!=baseline)goto done;
        }
        printf("NATIVE_BLOCK_CG OOM cleanup PASS (%zu sites)\n",calls);
    }
#endif
    /* A=-I is outside the SPD contract and has negative curvature. */
    for(i=0;i<40;i++)
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
            a->value[k]=a->index[k]==i?-1.0:0.0;
    if(lis_matrix_mark_values_changed(a) || lis_vector_set_all(0,x[0]) ||
       lis_solve_block_cg(a,1,b,x,100,tol,&steps,scalar,rel)!=LIS_BREAKDOWN)
        goto done;
    /* A nonzero tiny RHS must not pass a zero-budget residual check. */
    if(lis_vector_set_all(0,b[0]) || lis_vector_set_all(0,x[0]))goto done;
    b[0]->value[0]=1e-200;
    if(lis_solve_block_cg(a,1,b,x,0,tol,&steps,scalar,rel)!=LIS_MAXITER ||
       steps || scalar[0] || fabs(rel[0]-1.0)>1e-14)goto done;
    puts("NATIVE_BLOCK_CG tiny residual certificate PASS");
    /* Restore SPD A=I and exercise the recurrence itself. A Gram
     * product of this RHS underflows; this must fail closed. */
    for(i=0;i<40;i++)
        for(k=a->ptr[i];k<a->ptr[i+1];k++)
            a->value[k]=a->index[k]==i?1.0:0.0;
    b[0]->value[0]=1e-170;
    if(lis_matrix_mark_values_changed(a) ||
       lis_solve_block_cg(a,1,b,x,10,tol,&steps,scalar,rel)!=LIS_BREAKDOWN ||
       steps || scalar[0] || fabs(rel[0]-1.0)>1e-14)goto done;
    puts("NATIVE_BLOCK_CG Gram underflow fails closed PASS");
    puts("NATIVE_BLOCK_CG independent, dependent, zero RHS, warm start, budget and guards PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"NATIVE_BLOCK_CG FAIL err=%d\n",(int)err);
    if(w)lis_vector_destroy(w);
    for(j=0;j<3;j++)
    {
        if(truth[j])lis_vector_destroy(truth[j]);
        if(x[j])lis_vector_destroy(x[j]);
        if(b[j])lis_vector_destroy(b[j]);
    }
    if(a)lis_matrix_destroy(a);
    return failed;
}
#endif


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
typedef struct { LIS_INT calls,fail_at; } BFG_TEST_CTX;
static LIS_INT variable_precon(LIS_INT direction,LIS_VECTOR v,LIS_VECTOR z,void *data)
{
    BFG_TEST_CTX *ctx=(BFG_TEST_CTX*)data;
    LIS_INT i;
    if(direction!=ctx->calls)return LIS_ERR_ILL_ARG;
    ctx->calls++;
    if(direction==ctx->fail_at)return LIS_ERR_FILE_IO;
    for(i=0;i<v->n;i++)
        z->value[i]=v->value[i]/(2.0+0.03*i+0.25*(direction%3));
    return LIS_SUCCESS;
}

static int check_block_fgmres(void)
{
    LIS_MATRIX a=NULL;
    LIS_VECTOR b[3]={NULL,NULL,NULL},x[3]={NULL,NULL,NULL},truth=NULL,w=NULL;
    LIS_VECTOR alias[3];
    LIS_INT i,j,k,trial,count,steps,batches,err=0;
    LIS_REAL rel[3],bn,rn;
    BFG_TEST_CTX ctx;
    int failed=1;
    const LIS_REAL tol=1e-10;
    if(sizeof(LIS_SCALAR)!=8)return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,40))goto done;
    for(i=0;i<40;i++)
    {
        if(lis_matrix_set_value(LIS_INS_VALUE,i,i,3.0+0.01*i,a))goto done;
        if(i>0 && lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.2,a))goto done;
        if(i<39 && lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.5,a))goto done;
    }
    if(lis_matrix_set_type(a,LIS_MATRIX_CSR) || lis_matrix_assemble(a) ||
       lis_vector_duplicate(a,&truth) || lis_vector_duplicate(a,&w))goto done;
    for(j=0;j<3;j++)
        if(lis_vector_duplicate(a,&b[j]) || lis_vector_duplicate(a,&x[j]))goto done;
    for(trial=0;trial<5;trial++)
    {
        count=trial==4?1:3;
        for(j=0;j<count;j++)
        {
            for(i=0;i<40;i++)
                truth->value[i]=sin(0.13*i+0.2)+cos((j+1)*0.17*i);
            if(trial==2 && j==0 && lis_vector_set_all(0,truth))goto done;
            if(lis_matvec(a,truth,b[j]) ||
               lis_vector_set_all(trial==2?0.25:0,x[j]))goto done;
            if(trial==1 && j>0 && lis_vector_copy(b[0],b[j]))goto done;
            if(trial==3 && j==0 && lis_vector_copy(truth,x[j]))goto done;
        }
        ctx.calls=0;ctx.fail_at=-1;
        err=lis_solve_block_fgmres(a,count,b,x,160,12,tol,
            trial==0?NULL:variable_precon,&ctx,&steps,&batches,rel);
        if(err || steps<1 || steps>160 || batches<1 || batches>steps ||
           (trial==0 && batches>=steps) ||
           (trial!=0 && ctx.calls!=steps))goto done;
        for(j=0;j<count;j++)
        {
            if(lis_matvec(a,x[j],w) || lis_vector_axpy(-1.0,b[j],w) ||
               lis_vector_nrm2(b[j],&bn) || lis_vector_nrm2(w,&rn))goto done;
            rn=bn>0?rn/bn:rn;
            if(!isfinite((double)rn) || rn>tol || fabs(rel[j]-rn)>1e-13)
                goto done;
        }
        printf("NATIVE_BLOCK_FGMRES case=%d directions=%d batches=%d PASS\n",
               (int)trial,(int)steps,(int)batches);
    }
    alias[0]=b[0];alias[1]=x[1];
    if(lis_solve_block_fgmres(a,2,b,alias,100,12,tol,NULL,NULL,
        &steps,&batches,rel)!=LIS_ERR_ILL_ARG ||
       lis_solve_block_fgmres(a,3,b,x,100,2,tol,NULL,NULL,
        &steps,&batches,rel)!=LIS_ERR_ILL_ARG)goto done;
    for(j=0;j<3;j++)if(lis_vector_set_all(0,x[j]))goto done;
    if(lis_solve_block_fgmres(a,3,b,x,0,12,tol,NULL,NULL,
        &steps,&batches,rel)!=LIS_MAXITER || steps || batches)goto done;
    if(lis_solve_block_fgmres(a,3,b,x,1,12,tol,NULL,NULL,
        &steps,&batches,rel)!=LIS_MAXITER || steps!=1 || batches!=1)goto done;
    for(j=0;j<3;j++)if(lis_vector_set_all(0,x[j]))goto done;
    ctx.calls=0;ctx.fail_at=1;
    err=lis_solve_block_fgmres(a,3,b,x,100,12,tol,variable_precon,&ctx,
        &steps,&batches,rel);
    if(err!=LIS_ERR_FILE_IO || ctx.calls!=2 || steps || batches)goto done;
#ifdef LIS_TEST_OOM
    {
        size_t baseline,calls,target;
        baseline=lis_test_oom_live();
        lis_test_oom_begin(0);
        err=lis_solve_block_fgmres(a,3,b,x,160,12,tol,NULL,NULL,
            &steps,&batches,rel);
        lis_test_oom_end();
        calls=lis_test_oom_calls();
        if(err || calls<60 || lis_test_oom_live()!=baseline)goto done;
        for(target=1;target<=calls;target++)
        {
            for(j=0;j<3;j++)if(lis_vector_set_all(0,x[j]))goto done;
            lis_test_oom_begin(target);
            err=lis_solve_block_fgmres(a,3,b,x,160,12,tol,NULL,NULL,
                &steps,&batches,rel);
            lis_test_oom_end();
            if(err!=LIS_OUT_OF_MEMORY || lis_test_oom_live()!=baseline)goto done;
        }
        printf("NATIVE_BLOCK_FGMRES OOM cleanup PASS (%zu sites)\n",calls);
    }
#endif
    /* Rank-zero projected operator must not claim convergence. */
    for(i=0;i<40;i++)
        for(k=a->ptr[i];k<a->ptr[i+1];k++)a->value[k]=0;
    if(lis_matrix_mark_values_changed(a) || lis_vector_set_all(0,x[0]) ||
       lis_solve_block_fgmres(a,1,b,x,12,12,tol,NULL,NULL,
           &steps,&batches,rel)!=LIS_BREAKDOWN)goto done;
    /* A nonzero tiny RHS must not pass a zero-budget residual check. */
    if(lis_vector_set_all(0,b[0]) || lis_vector_set_all(0,x[0]))goto done;
    b[0]->value[0]=1e-200;
    if(lis_solve_block_fgmres(a,1,b,x,0,12,tol,NULL,NULL,
        &steps,&batches,rel)!=LIS_MAXITER || steps || batches ||
        fabs(rel[0]-1.0)>1e-14)goto done;
    puts("NATIVE_BLOCK_FGMRES tiny residual certificate PASS");
    puts("NATIVE_BLOCK_FGMRES flexible, deflation, warm start, budget, callback error and guards PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"NATIVE_BLOCK_FGMRES FAIL err=%d\n",(int)err);
    if(w)lis_vector_destroy(w);
    if(truth)lis_vector_destroy(truth);
    for(j=0;j<3;j++)
    {
        if(x[j])lis_vector_destroy(x[j]);
        if(b[j])lis_vector_destroy(b[j]);
    }
    if(a)lis_matrix_destroy(a);
    return failed;
}
#endif

int main(int argc, char *argv[])
{
        LIS_MATRIX A;
        LIS_VECTOR X[BLOCK_NVECS];
        LIS_VECTOR Y[BLOCK_NVECS];

        USER_BLOCK_CTX ctx;

        LIS_INT err;
        LIS_INT i;
        LIS_INT is,ie;
        LIS_INT global_n;

        LIS_INT local_fail;
        LIS_INT global_fail;

        A = NULL;

        for(i=0;i<BLOCK_NVECS;i++)
        {
                X[i] = NULL;
                Y[i] = NULL;
        }

        ctx.n = 0;

        ctx.scalar_matvec_calls = 0;
        ctx.scalar_matvech_calls = 0;

        ctx.block_matvec_calls = 0;
        ctx.block_matvech_calls = 0;

        ctx.fail_block_matvec = 0;
        ctx.fail_block_matvech = 0;

        local_fail = 0;
        global_fail = 0;

        lis_initialize(&argc,&argv);
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
        local_fail |= check_block_cg();
#endif
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
        local_fail |= check_block_fgmres();
#endif


        /*
         * Create a simple USER operator:
         *
         *     A = 2 I
         *
         * Scalar and block callbacks implement the same operator.
         */
        err = lis_matrix_create(
                LIS_COMM_WORLD,
                &A);

        if( err )
        {
                fprintf(stderr,
                        "matrix create failed: %d\n",
                        (int)err);

                local_fail = 1;
                goto cleanup;
        }

        global_n = 4;

        if( A->nprocs > global_n )
        {
                global_n = A->nprocs;
        }

        err = lis_matrix_set_size(
                A,
                0,
                global_n);

        if( err )
        {
                fprintf(stderr,
                        "matrix size failed: %d\n",
                        (int)err);

                local_fail = 1;
                goto cleanup;
        }

        err = lis_matrix_get_range(
                A,
                &is,
                &ie);

        if( err )
        {
                fprintf(stderr,
                        "matrix range failed: %d\n",
                        (int)err);

                local_fail = 1;
                goto cleanup;
        }

        ctx.n = ie-is;

        err = lis_matrix_set_user(
                A,
                &ctx,
                user_matvec,
                user_matvech);

        if( err )
        {
                fprintf(stderr,
                        "set USER matrix failed: %d\n",
                        (int)err);

                local_fail = 1;
                goto cleanup;
        }


        for(i=0;i<BLOCK_NVECS;i++)
        {
                err = lis_vector_duplicate(
                        A,
                        &X[i]);

                if( err )
                {
                        fprintf(stderr,
                                "X duplicate failed: %d\n",
                                (int)err);

                        local_fail = 1;
                        goto cleanup;
                }

                err = lis_vector_duplicate(
                        A,
                        &Y[i]);

                if( err )
                {
                        fprintf(stderr,
                                "Y duplicate failed: %d\n",
                                (int)err);

                        local_fail = 1;
                        goto cleanup;
                }
        }


        /*
         * nvec == 0 must be a no-op.
         */
        err = lis_matvec_block(
                A,
                0,
                NULL,
                NULL);

        if( err!=LIS_SUCCESS )
        {
                fprintf(stderr,
                        "zero-length block failed: %d\n",
                        (int)err);

                local_fail = 1;
        }


        /*
         * No native block callback yet:
         * lis_matvec_block() must fall back to nvec scalar calls.
         */
        fill_vectors(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n);

        reset_counts(&ctx);

        err = lis_matvec_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        if( err!=LIS_SUCCESS )
        {
                fprintf(stderr,
                        "scalar matvec fallback failed: %d\n",
                        (int)err);

                local_fail = 1;
        }

        if( ctx.scalar_matvec_calls!=BLOCK_NVECS ||
            ctx.block_matvec_calls!=0 )
        {
                fprintf(
                        stderr,
                        "wrong matvec fallback dispatch: "
                        "scalar=%d block=%d\n",
                        (int)ctx.scalar_matvec_calls,
                        (int)ctx.block_matvec_calls);

                local_fail = 1;
        }

        if( check_values(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n) )
        {
                local_fail = 1;
        }


        /*
         * Same fallback contract for matvech.
         */
        fill_vectors(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n);

        reset_counts(&ctx);

        err = lis_matvech_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        if( err!=LIS_SUCCESS )
        {
                fprintf(stderr,
                        "scalar matvech fallback failed: %d\n",
                        (int)err);

                local_fail = 1;
        }

        if( ctx.scalar_matvech_calls!=BLOCK_NVECS ||
            ctx.block_matvech_calls!=0 )
        {
                fprintf(
                        stderr,
                        "wrong matvech fallback dispatch: "
                        "scalar=%d block=%d\n",
                        (int)ctx.scalar_matvech_calls,
                        (int)ctx.block_matvech_calls);

                local_fail = 1;
        }

        if( check_values(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n) )
        {
                local_fail = 1;
        }


        /*
         * Install native block callbacks.
         */
        err = lis_matrix_set_user_matvec_block(
                A,
                user_matvec_block,
                user_matvech_block);

        if( err )
        {
                fprintf(stderr,
                        "block callback setter failed: %d\n",
                        (int)err);

                local_fail = 1;
                goto cleanup;
        }


        /*
         * Native matvec must invoke one callback for the entire block.
         */
        fill_vectors(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n);

        reset_counts(&ctx);

        err = lis_matvec_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        if( err!=LIS_SUCCESS )
        {
                fprintf(stderr,
                        "native block matvec failed: %d\n",
                        (int)err);

                local_fail = 1;
        }

        if( ctx.block_matvec_calls!=1 ||
            ctx.scalar_matvec_calls!=0 )
        {
                fprintf(
                        stderr,
                        "wrong native matvec dispatch: "
                        "block=%d scalar=%d\n",
                        (int)ctx.block_matvec_calls,
                        (int)ctx.scalar_matvec_calls);

                local_fail = 1;
        }

        if( check_values(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n) )
        {
                local_fail = 1;
        }


        /*
         * Native matvech has the same one-call contract.
         */
        fill_vectors(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n);

        reset_counts(&ctx);

        err = lis_matvech_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        if( err!=LIS_SUCCESS )
        {
                fprintf(stderr,
                        "native block matvech failed: %d\n",
                        (int)err);

                local_fail = 1;
        }

        if( ctx.block_matvech_calls!=1 ||
            ctx.scalar_matvech_calls!=0 )
        {
                fprintf(
                        stderr,
                        "wrong native matvech dispatch: "
                        "block=%d scalar=%d\n",
                        (int)ctx.block_matvech_calls,
                        (int)ctx.scalar_matvech_calls);

                local_fail = 1;
        }

        if( check_values(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n) )
        {
                local_fail = 1;
        }


        /*
         * nvec == 1 still uses the native block callback.
         */
        fill_vectors(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n);

        reset_counts(&ctx);

        err = lis_matvec_block(
                A,
                1,
                X,
                Y);

        if( err!=LIS_SUCCESS )
        {
                fprintf(stderr,
                        "single-vector native block failed: %d\n",
                        (int)err);

                local_fail = 1;
        }

        if( ctx.block_matvec_calls!=1 ||
            ctx.scalar_matvec_calls!=0 )
        {
                fprintf(
                        stderr,
                        "nvec=1 did not use native block callback\n");

                local_fail = 1;
        }

        if( check_values(
                X,
                Y,
                1,
                ctx.n) )
        {
                local_fail = 1;
        }


        /*
         * Callback error must propagate unchanged.
         */
        reset_counts(&ctx);
        ctx.fail_block_matvec = 1;

        err = lis_matvec_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        ctx.fail_block_matvec = 0;

        if( err!=LIS_ERR_ILL_ARG ||
            ctx.block_matvec_calls!=1 )
        {
                fprintf(
                        stderr,
                        "matvec callback error was not propagated: "
                        "err=%d calls=%d\n",
                        (int)err,
                        (int)ctx.block_matvec_calls);

                local_fail = 1;
        }


        reset_counts(&ctx);
        ctx.fail_block_matvech = 1;

        err = lis_matvech_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        ctx.fail_block_matvech = 0;

        if( err!=LIS_ERR_ILL_ARG ||
            ctx.block_matvech_calls!=1 )
        {
                fprintf(
                        stderr,
                        "matvech callback error was not propagated: "
                        "err=%d calls=%d\n",
                        (int)err,
                        (int)ctx.block_matvech_calls);

                local_fail = 1;
        }


        /*
         * Clearing native callbacks restores scalar fallback.
         */
        err = lis_matrix_set_user_matvec_block(
                A,
                NULL,
                NULL);

        if( err )
        {
                fprintf(stderr,
                        "clearing block callbacks failed: %d\n",
                        (int)err);

                local_fail = 1;
                goto cleanup;
        }

        fill_vectors(
                X,
                Y,
                BLOCK_NVECS,
                ctx.n);

        reset_counts(&ctx);

        err = lis_matvec_block(
                A,
                BLOCK_NVECS,
                X,
                Y);

        if( err!=LIS_SUCCESS ||
            ctx.scalar_matvec_calls!=BLOCK_NVECS ||
            ctx.block_matvec_calls!=0 )
        {
                fprintf(
                        stderr,
                        "scalar fallback was not restored: "
                        "err=%d scalar=%d block=%d\n",
                        (int)err,
                        (int)ctx.scalar_matvec_calls,
                        (int)ctx.block_matvec_calls);

                local_fail = 1;
        }


        /*
         * Negative block length is invalid.
         */
        err = lis_matvec_block(
                A,
                -1,
                X,
                Y);

        if( err!=LIS_ERR_ILL_ARG )
        {
                fprintf(
                        stderr,
                        "negative nvec was not rejected: %d\n",
                        (int)err);

                local_fail = 1;
        }


cleanup:

#ifdef USE_MPI
        {
                int lf;
                int gf;

                lf = (int)local_fail;
                gf = 0;

                MPI_Allreduce(
                        &lf,
                        &gf,
                        1,
                        MPI_INT,
                        MPI_MAX,
                        LIS_COMM_WORLD);

                global_fail = (LIS_INT)gf;
        }
#else
        global_fail = local_fail;
#endif

        if( A==NULL || A->my_rank==0 )
        {
                printf(
                        "LIS_MATVEC_BLOCK %s\n",
                        global_fail ? "FAILED" : "PASSED");
        }

        for(i=0;i<BLOCK_NVECS;i++)
        {
                if( Y[i] ) lis_vector_destroy(Y[i]);
                if( X[i] ) lis_vector_destroy(X[i]);
        }

        if( A ) lis_matrix_destroy(A);

        lis_finalize();

        return global_fail ? 1 : 0;
}
