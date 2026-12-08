#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif

#include <stdio.h>
#include <math.h>

#ifdef _COMPLEX
#include <complex.h>
#endif

#include "lislib.h"


#ifndef _COMPLEX

static int
check_real_projected_eigensystem(void)
{
    static const LIS_SCALAR original[9] = {
        4.0, 1.0, 0.0,
        1.0, 3.0, 1.0,
        0.0, 1.0, 2.0
    };

    LIS_SCALAR a[9] = {
        4.0, 1.0, 0.0,
        1.0, 3.0, 1.0,
        0.0, 1.0, 2.0
    };

    LIS_SCALAR eval[3];
    LIS_SCALAR evec[9];

    LIS_INT err;
    LIS_INT niter;

    LIS_REAL error;
    LIS_REAL trace;
    LIS_REAL residual2;
    LIS_REAL residual;
    LIS_REAL norm2;
    LIS_REAL norm;
    LIS_REAL dot;

    LIS_INT i,j,k,p,q;

    niter = 0;
    error = 0.0;

    err = lis_eigen_projected_solve(
        3,
        a,
        eval,
        evec,
        &niter,
        &error);

    if( err!=LIS_SUCCESS )
    {
        printf(
            "FAIL: projected solve returned %d\n",
            (int)err);

        return 1;
    }

    if( niter<=0 || niter>50 )
    {
        printf(
            "FAIL: invalid Jacobi sweep count %d\n",
            (int)niter);

        return 1;
    }

    if( !isfinite((double)error) )
    {
        printf(
            "FAIL: non-finite projected error\n");

        return 1;
    }

    trace = 0.0;

    for(k=0;k<3;k++)
    {
        if( !isfinite((double)eval[k]) )
        {
            printf(
                "FAIL: non-finite eigenvalue %d\n",
                (int)k);

            return 1;
        }

        trace += eval[k];

        norm2 = 0.0;

        for(i=0;i<3;i++)
        {
            norm2 +=
                evec[i*3+k] *
                evec[i*3+k];
        }

        norm = sqrt(norm2);

        if( !isfinite((double)norm) ||
            fabs(norm-1.0)>1.0e-10 )
        {
            printf(
                "FAIL: eigenvector %d norm %.17e\n",
                (int)k,
                (double)norm);

            return 1;
        }

        residual2 = 0.0;

        for(i=0;i<3;i++)
        {
            LIS_SCALAR value;

            value = 0.0;

            for(j=0;j<3;j++)
            {
                value +=
                    original[i*3+j] *
                    evec[j*3+k];
            }

            value -=
                eval[k] *
                evec[i*3+k];

            residual2 += value*value;
        }

        residual = sqrt(residual2);

        if( !isfinite((double)residual) ||
            residual>1.0e-10 )
        {
            printf(
                "FAIL: Ritz residual %d %.17e\n",
                (int)k,
                (double)residual);

            return 1;
        }
    }

    if( fabs(trace-9.0)>1.0e-10 )
    {
        printf(
            "FAIL: eigenvalue trace %.17e\n",
            (double)trace);

        return 1;
    }

    for(p=0;p<3;p++)
    {
        for(q=0;q<3;q++)
        {
            dot = 0.0;

            for(i=0;i<3;i++)
            {
                dot +=
                    evec[i*3+p] *
                    evec[i*3+q];
            }

            if( p==q )
            {
                dot -= 1.0;
            }

            if( fabs(dot)>1.0e-10 )
            {
                printf(
                    "FAIL: eigenvector orthogonality (%d,%d) %.17e\n",
                    (int)p,
                    (int)q,
                    (double)dot);

                return 1;
            }
        }
    }

    return 0;
}

#else

static int
check_complex_projected_eigensystem(void)
{
    LIS_SCALAR a[4];
    LIS_SCALAR eval[2];
    LIS_SCALAR evec[4];

    LIS_INT err;
    LIS_INT niter;

    LIS_REAL error;

    a[0] = 2.0;
    a[1] = 1.0;
    a[2] = 1.0;
    a[3] = 3.0;

    niter = 0;
    error = 0.0;

    err = lis_eigen_projected_solve(
        2,
        a,
        eval,
        evec,
        &niter,
        &error);

    if( err!=LIS_SUCCESS )
    {
        printf(
            "FAIL: complex projected solve returned %d\n",
            (int)err);

        return 1;
    }

    return 0;
}


#ifdef _COMPLEX

static LIS_REAL
general_complex_test_norm(
    LIS_INT n,
    const LIS_SCALAR *x)
{
    LIS_INT i;
    LIS_REAL sum;

    sum = 0.0;

    for(i=0;i<n;i++)
    {
        LIS_REAL v;

        v = cabs(x[i]);
        sum += v*v;
    }

    return sqrt(sum);
}


static int
check_complex_general_case(
    const char *label,
    LIS_INT n,
    const LIS_SCALAR *input)
{
    LIS_INT i,j,k;
    LIS_INT err;
    LIS_INT niter;

    LIS_REAL solver_error;
    LIS_REAL max_residual;
    LIS_REAL trace_error;

    LIS_SCALAR trace_original;
    LIS_SCALAR trace_eval;

    LIS_SCALAR *a;
    LIS_SCALAR *original;
    LIS_SCALAR *eval;
    LIS_SCALAR *evec;
    LIS_SCALAR *residual;

    a = NULL;
    original = NULL;
    eval = NULL;
    evec = NULL;
    residual = NULL;

    a =
        (LIS_SCALAR *)malloc(
            (size_t)n*n*sizeof(LIS_SCALAR));

    original =
        (LIS_SCALAR *)malloc(
            (size_t)n*n*sizeof(LIS_SCALAR));

    eval =
        (LIS_SCALAR *)malloc(
            (size_t)n*sizeof(LIS_SCALAR));

    evec =
        (LIS_SCALAR *)malloc(
            (size_t)n*n*sizeof(LIS_SCALAR));

    residual =
        (LIS_SCALAR *)malloc(
            (size_t)n*sizeof(LIS_SCALAR));

    if( a==NULL ||
        original==NULL ||
        eval==NULL ||
        evec==NULL ||
        residual==NULL )
    {
        free(residual);
        free(evec);
        free(eval);
        free(original);
        free(a);

        printf(
            "FAIL: %s allocation\n",
            label);

        return 1;
    }

    for(i=0;i<n*n;i++)
    {
        a[i] = input[i];
        original[i] = input[i];
    }

    niter = 0;
    solver_error = 0.0;

    err =
        lis_eigen_general_complex_solve(
            n,
            a,
            eval,
            evec,
            &niter,
            &solver_error);

    if( err!=LIS_SUCCESS )
    {
        printf(
            "FAIL: %s general complex solve returned %d\n",
            label,
            (int)err);

        free(residual);
        free(evec);
        free(eval);
        free(original);
        free(a);

        return 1;
    }

    if( niter<0 ||
        niter>20000 ||
        !isfinite((double)solver_error) ||
        solver_error>1.0e-8 )
    {
        printf(
            "FAIL: %s convergence niter=%d error=%.17e\n",
            label,
            (int)niter,
            (double)solver_error);

        free(residual);
        free(evec);
        free(eval);
        free(original);
        free(a);

        return 1;
    }

    trace_original = 0.0;
    trace_eval = 0.0;
    max_residual = 0.0;

    for(i=0;i<n;i++)
    {
        trace_original +=
            original[i+i*n];

        trace_eval +=
            eval[i];
    }

    trace_error =
        cabs(
            trace_original
            -trace_eval);

    if( trace_error>1.0e-8 )
    {
        printf(
            "FAIL: %s trace error %.17e\n",
            label,
            (double)trace_error);

        free(residual);
        free(evec);
        free(eval);
        free(original);
        free(a);

        return 1;
    }

    for(k=0;k<n;k++)
    {
        LIS_REAL nr;
        LIS_REAL nv;
        LIS_REAL scale;

        for(i=0;i<n;i++)
        {
            residual[i] =
                -eval[k]
                *evec[i+k*n];

            for(j=0;j<n;j++)
            {
                residual[i] +=
                    original[i+j*n]
                    *evec[j+k*n];
            }
        }

        nr =
            general_complex_test_norm(
                n,
                residual);

        nv =
            general_complex_test_norm(
                n,
                &evec[k*n]);

        scale =
            (
                1.0
                +cabs(eval[k])
            )*nv;

        if( scale<1.0 )
            scale = 1.0;

        nr /= scale;

        if( nr>max_residual )
            max_residual = nr;
    }

    if( max_residual>1.0e-8 )
    {
        printf(
            "FAIL: %s eigenpair residual %.17e\n",
            label,
            (double)max_residual);

        free(residual);
        free(evec);
        free(eval);
        free(original);
        free(a);

        return 1;
    }

    printf(
        "PASS: general complex eigensystem %s "
        "n=%d iter=%d error=%.6e "
        "residual=%.6e trace=%.6e\n",
        label,
        (int)n,
        (int)niter,
        (double)solver_error,
        (double)max_residual,
        (double)trace_error);

    free(residual);
    free(evec);
    free(eval);
    free(original);
    free(a);

    return 0;
}


static int
check_complex_general_eigensystem(void)
{
    static const LIS_SCALAR dense4[16] = {
         4.0 + 0.5*I,
         1.0 - 1.0*I,
         0.0 + 2.0*I,
        -1.0 + 0.5*I,

         2.0 + 0.2*I,
        -1.0 + 1.5*I,
         3.0 - 0.7*I,
         0.5 + 0.4*I,

        -0.5 + 1.0*I,
         1.5 + 0.3*I,
         2.0 - 2.0*I,
         4.0 + 0.6*I,

         1.0 - 0.8*I,
        -2.0 + 0.9*I,
         0.7 + 1.1*I,
         3.0 + 0.2*I
    };

    static const LIS_SCALAR clustered[16] = {
         1.0 + 0.2*I,
         0.0,
         0.0,
         0.0,

         0.7 - 0.3*I,
         1.00001 + 0.20002*I,
         0.0,
         0.0,

        -0.4 + 0.8*I,
         0.5 + 0.1*I,
         2.0 - 0.5*I,
         0.0,

         0.2 - 0.6*I,
        -0.3 + 0.7*I,
         0.9 + 0.4*I,
         3.0 + 0.1*I
    };

    int failed;

    failed = 0;

    failed |=
        check_complex_general_case(
            "dense-4x4",
            4,
            dense4);

    failed |=
        check_complex_general_case(
            "clustered-nonnormal-4x4",
            4,
            clustered);

    return failed;
}

#endif

#endif



#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#define LOB_TEST_N 24
#define LOB_TEST_K 3

typedef struct { LIS_INT calls,fail; } LOB_TEST_CONTEXT;
static LIS_INT lob_test_precon(LIS_INT iter,LIS_INT mode,LIS_VECTOR r,
                              LIS_VECTOR w,void *data)
{
    LOB_TEST_CONTEXT *ctx=(LOB_TEST_CONTEXT*)data;
    LIS_INT i;
    (void)iter;(void)mode;
    ctx->calls++;
    if(ctx->fail)return LIS_ERR_FILE_IO;
    for(i=0;i<r->n;i++)w->value[i]=r->value[i]/(1.0+0.07*i);
    return LIS_SUCCESS;
}

/* Congruence of an analytic tridiagonal operator with a nonidentity
 * mass matrix. A = sqrt(B) T sqrt(B), so generalized eigenvalues
 * are exactly the known eigenvalues of T. */
static LIS_INT lob_test_matrices(LIS_MATRIX *a,LIS_MATRIX *b,LIS_REAL shift)
{
    LIS_INT i,err;
    double m,next;
    err=lis_matrix_create(LIS_COMM_WORLD,a);if(err)return err;
    err=lis_matrix_create(LIS_COMM_WORLD,b);if(err)return err;
    err=lis_matrix_set_size(*a,0,LOB_TEST_N);if(err)return err;
    err=lis_matrix_set_size(*b,0,LOB_TEST_N);if(err)return err;
    for(i=0;i<LOB_TEST_N;i++)
    {
        m=1.0+0.07*i;
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,m,*b);if(err)return err;
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,(2.0-shift)*m,*a);if(err)return err;
        if(i+1<LOB_TEST_N)
        {
            next=-sqrt(m*(1.0+0.07*(i+1)));
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i+1,next,*a);if(err)return err;
            err=lis_matrix_set_value(LIS_INS_VALUE,i+1,i,next,*a);if(err)return err;
        }
    }
    err=lis_matrix_set_type(*a,LIS_MATRIX_CSR);if(err)return err;
    err=lis_matrix_set_type(*b,LIS_MATRIX_CSR);if(err)return err;
    err=lis_matrix_assemble(*a);if(err)return err;
    return lis_matrix_assemble(*b);
}

static void lob_test_initial(LIS_VECTOR x[])
{
    LIS_INT i,j;
    for(j=0;j<LOB_TEST_K;j++)
        for(i=0;i<LOB_TEST_N;i++)
            x[j]->value[i]=sin(0.17*(i+1)*(j+1))+0.2*cos(0.31*i+0.23*j);
}

static int check_native_lobpcg(void)
{
    LIS_MATRIX a=NULL,b=NULL;
    LIS_VECTOR x[LOB_TEST_K]={0},ax=NULL,bx=NULL,r=NULL,alias[LOB_TEST_K];
    LIS_INT i,j,t,k,iter,err=0;
    LIS_SCALAR eval[LOB_TEST_K],dot;
    LIS_REAL rel[LOB_TEST_K],physical[LOB_TEST_K],rn,xn,an,bn,rowsum,shift,expected,cert;
    LIS_REAL axn,bxn;
    const double pi=acos(-1.0),tol=1e-10;
    LOB_TEST_CONTEXT ctx;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=8)return 0;
    for(t=0;t<2;t++)
    {
        shift=t?2.0-2.0*cos(pi/(LOB_TEST_N+1)):0.0;
        if(lob_test_matrices(&a,&b,shift) ||
           lis_vector_duplicate(a,&ax) ||
           lis_vector_duplicate(b,&bx) || lis_vector_duplicate(a,&r))goto done;
        for(j=0;j<LOB_TEST_K;j++)if(lis_vector_duplicate(a,&x[j]))goto done;
        lob_test_initial(x);
        ctx.calls=0;ctx.fail=0;
        err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,300,tol,
            t?lob_test_precon:NULL,&ctx,eval,rel,&iter);
        if(err || iter<=0 || iter>300 || (t && ctx.calls==0))goto done;
        an=bn=0;
        for(i=0;i<a->n;i++)
        {
            rowsum=0;
            for(k=a->ptr[i];k<a->ptr[i+1];k++)rowsum+=fabs(a->value[k]);
            if(rowsum>an)an=rowsum;
            rowsum=0;
            for(k=b->ptr[i];k<b->ptr[i+1];k++)rowsum+=fabs(b->value[k]);
            if(rowsum>bn)bn=rowsum;
        }
        for(j=0;j<LOB_TEST_K;j++)
        {
            expected=2.0-2.0*cos((j+1)*pi/(LOB_TEST_N+1))-shift;
            if(!isfinite((double)eval[j]) || fabs(eval[j]-expected)>1e-8 ||
               lis_matvec(a,x[j],ax) || lis_matvec(b,x[j],bx) ||
               lis_vector_copy(ax,r) || lis_vector_axpy(-eval[j],bx,r) ||
               lis_vector_nrm2(r,&rn) || lis_vector_nrm2(x[j],&xn))goto done;
            cert=rn/((an+fabs(eval[j])*bn)*xn);
            if(!isfinite((double)cert) || cert>tol || fabs(rel[j]-cert)>1e-13)
                goto done;
            for(i=0;i<LOB_TEST_K;i++)
            {
                if(lis_vector_dot(x[i],bx,&dot) ||
                   fabs(dot-(i==j?1.0:0.0))>1e-9)goto done;
            }
            printf("NATIVE_LOBPCG case=%d mode=%d lambda=%.12g residual=%.3e iter=%d PASS\n",
                   (int)t,(int)j,(double)eval[j],(double)rel[j],(int)iter);
        }
        /* An already converged block needs no improvement steps. */
        err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,0,tol,NULL,NULL,eval,rel,&iter);
        if(err || iter)goto done;
        if(t==0)
        {
            /* Exact and partial overlap of result arrays is invalid. */
            {
                LIS_REAL overlap[2*LOB_TEST_K];
                if(lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,tol,1e-8,
                    NULL,NULL,eval,rel,rel,&iter)!=LIS_ERR_ILL_ARG ||
                   lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,tol,1e-8,
                    NULL,NULL,eval,overlap,overlap+1,&iter)!=LIS_ERR_ILL_ARG ||
                   lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,tol,1e-8,
                    NULL,NULL,(LIS_SCALAR*)overlap,overlap+1,physical,&iter)!=LIS_ERR_ILL_ARG)
                    goto done;
            }
            /* The normwise tolerance alone is deliberately loose. The
             * physical gate must independently prevent a false success. */
            lob_test_initial(x);
            err=lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,1.0,1e-14,
                NULL,NULL,eval,rel,physical,&iter);
            if(err!=LIS_MAXITER || iter)goto done;
            for(j=0;j<LOB_TEST_K;j++)
            {
                if(lis_matvec(a,x[j],ax) || lis_matvec(b,x[j],bx) ||
                   lis_vector_nrm2(ax,&axn) || lis_vector_nrm2(bx,&bxn) ||
                   lis_vector_copy(ax,r) || lis_vector_axpy(-eval[j],bx,r) ||
                   lis_vector_nrm2(r,&rn))goto done;
                cert=rn/(axn+fabs(eval[j])*bxn);
                if(rel[j]>1.0 || !isfinite((double)physical[j]) ||
                   fabs(physical[j]-cert)>1e-13)goto done;
            }
            if(lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,1.0,-1.0,
                NULL,NULL,eval,rel,physical,&iter)!=LIS_ERR_ILL_ARG)goto done;
            if(lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,1.0,NAN,
                NULL,NULL,eval,rel,physical,&iter)!=LIS_ERR_ILL_ARG)goto done;
            lob_test_initial(x);
            err=lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,300,tol,1e-8,
                NULL,NULL,eval,rel,physical,&iter);
            if(err || iter<=0)goto done;
            for(j=0;j<LOB_TEST_K;j++)
                if(rel[j]>tol || physical[j]>1e-8)goto done;
            puts("NATIVE_LOBPCG dual residual certificate PASS");
            lob_test_initial(x);
            err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,0,tol,NULL,NULL,eval,rel,&iter);
            if(err!=LIS_MAXITER || iter)goto done;
            ctx.calls=0;ctx.fail=1;
            err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,10,tol,lob_test_precon,&ctx,
                                  eval,rel,&iter);
            if(err!=LIS_ERR_FILE_IO || ctx.calls!=1 || iter)goto done;
            alias[0]=x[0];alias[1]=x[0];alias[2]=x[2];
            if(lis_gesolve_lobpcg(a,b,LOB_TEST_K,alias,10,tol,NULL,NULL,
                eval,rel,&iter)!=LIS_ERR_ILL_ARG)goto done;
            if(lis_vector_copy(x[0],x[1]))goto done;
            err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,10,tol,NULL,NULL,eval,rel,&iter);
            if(err!=LIS_BREAKDOWN)goto done;
#ifdef LIS_TEST_OOM
            {
                size_t baseline,calls,target;
                lob_test_initial(x);
                baseline=lis_test_oom_live();
                lis_test_oom_begin(0);
                err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,0,tol,NULL,NULL,eval,rel,&iter);
                lis_test_oom_end();
                calls=lis_test_oom_calls();
                if(err!=LIS_MAXITER || calls<60 || lis_test_oom_live()!=baseline)goto done;
                for(target=1;target<=calls;target++)
                {
                    lob_test_initial(x);
                    lis_test_oom_begin(target);
                    err=lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,0,tol,NULL,NULL,eval,rel,&iter);
                    lis_test_oom_end();
                    if(err!=LIS_OUT_OF_MEMORY || lis_test_oom_live()!=baseline)goto done;
                }
                printf("NATIVE_LOBPCG OOM cleanup PASS (%zu sites)\n",calls);
            }
#endif
            /* Scaling A must not turn a nonconverged initial Ritz block
             * into a zero residual through squared-norm underflow. */
            for(i=0;i<a->nnz;i++)a->value[i]*=1e-200;
            if(lis_matrix_mark_values_changed(a))goto done;
            lob_test_initial(x);
            err=lis_gesolve_lobpcg_ex(a,b,LOB_TEST_K,x,0,tol,1e-8,
                NULL,NULL,eval,rel,physical,&iter);
            if(err!=LIS_MAXITER || iter)goto done;
            if(!(rel[0]>tol) || !(physical[0]>1e-8))goto done;
            puts("NATIVE_LOBPCG tiny operator residual certificate PASS");
            /* Negative definite mass violates the B-inner product. */
            for(i=0;i<b->nnz;i++)b->value[i]*=-1;
            if(lis_matrix_mark_values_changed(b))goto done;
            lob_test_initial(x);
            if(lis_gesolve_lobpcg(a,b,LOB_TEST_K,x,10,tol,NULL,NULL,
                eval,rel,&iter)!=LIS_BREAKDOWN)goto done;
        }
        for(j=0;j<LOB_TEST_K;j++){lis_vector_destroy(x[j]);x[j]=NULL;}
        lis_vector_destroy(r);r=NULL;
        lis_vector_destroy(bx);bx=NULL;
        lis_vector_destroy(ax);ax=NULL;
        lis_matrix_destroy(b);b=NULL;
        lis_matrix_destroy(a);a=NULL;
    }
    puts("NATIVE_LOBPCG generalized modes, zero mode, B orthogonality, callback, rank and budget PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"NATIVE_LOBPCG FAIL err=%d\n",(int)err);
    for(j=0;j<LOB_TEST_K;j++)if(x[j])lis_vector_destroy(x[j]);
    if(r)lis_vector_destroy(r);
    if(bx)lis_vector_destroy(bx);
    if(ax)lis_vector_destroy(ax);
    if(b)lis_matrix_destroy(b);
    if(a)lis_matrix_destroy(a);
    return failed;
}
#endif

int
main(int argc, char **argv)
{
    LIS_INT err;
    int failed;

    failed = 0;

    err = lis_initialize(
        &argc,
        &argv);

    if( err )
    {
        return (int)err;
    }

#ifndef _COMPLEX

    failed =
        check_real_projected_eigensystem();

#else

    failed =
        check_complex_projected_eigensystem();

    if( !failed )
    {
        failed =
            check_complex_general_eigensystem();
    }

#endif

    #if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    failed |= check_native_lobpcg();
    #endif

    lis_finalize();

    if( failed )
    {
        return 1;
    }

#ifndef _COMPLEX

    printf(
        "PASS: common projected eigensystem solve\n");

#else

    printf(
        "PASS: common projected eigensystem complex path\n");

#endif

    return 0;
}
