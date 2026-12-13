#include "lis.h"
#include "lis_precon.h"
#include "lis_vector.h"
#include "lis_esolver.h"
#include <math.h>
#include <stdio.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _COMPLEX
#include <complex.h>
#endif

typedef struct
{
    LIS_INT which;
} USER_CTX;

static const double amat[9] = {
     4.0,-1.0, 0.0,
    -1.0, 4.0,-1.0,
     0.0,-1.0, 3.0
};
static const double bmat[9] = {
     1.0,0.0,0.0,
     0.0,2.0,0.0,
     0.0,0.0,1.0
};

static LIS_REAL scalar_abs(LIS_SCALAR value)
{
#ifdef _COMPLEX
    return (LIS_REAL)cabs(value);
#else
    return (LIS_REAL)fabs((double)value);
#endif
}

static int near_scalar(LIS_SCALAR value,LIS_SCALAR expected)
{
    return scalar_abs(value-expected)<(LIS_REAL)1.0e-12;
}

static LIS_INT user_row(void *user_data,LIS_INT row,LIS_INT *nnz,
                        LIS_INT *cols,LIS_SCALAR *vals)
{
    USER_CTX *ctx=(USER_CTX *)user_data;
    const double *m=ctx->which ? bmat : amat;
    LIS_INT j,count=0;

    if(!nnz || row<0 || row>=3) return LIS_ERR_ILL_ARG;
    for(j=0;j<3;j++) if(m[3*row+j]!=0.0) count++;
    if(!cols && !vals){ *nnz=count; return LIS_SUCCESS; }
    if(!cols || !vals || *nnz<count) return LIS_ERR_ILL_ARG;
    count=0;
    for(j=0;j<3;j++) if(m[3*row+j]!=0.0){
        cols[count]=j;
        vals[count]=(LIS_SCALAR)m[3*row+j];
        count++;
    }
    *nnz=count;
    return LIS_SUCCESS;
}

static LIS_INT make_user(USER_CTX *ctx,LIS_MATRIX *A)
{
    LIS_INT err;
    err=lis_matrix_create(LIS_COMM_WORLD,A); if(err) return err;
    err=lis_matrix_set_size(*A,0,3); if(err) return err;
    err=lis_matrix_set_user(*A,ctx,NULL,NULL); if(err) return err;
    err=lis_matrix_set_user_row(*A,user_row); if(err) return err;
    return lis_matrix_set_user_row_thread_safe(*A,LIS_TRUE);
}

static int run_solver(LIS_MATRIX C,const char *precon)
{
    LIS_VECTOR truth=NULL,b=NULL,x=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT err,status;
    LIS_REAL nrm;
    char options[128];
    int rc=1;

    err=lis_vector_duplicate(C,&truth); if(err) goto done;
    err=lis_vector_duplicate(C,&b); if(err) goto done;
    err=lis_vector_duplicate(C,&x); if(err) goto done;
    truth->value[0]=(LIS_SCALAR)1.0;
    truth->value[1]=(LIS_SCALAR)2.0;
    truth->value[2]=(LIS_SCALAR)3.0;
    err=lis_matvec(C,truth,b); if(err) goto done;
    lis_vector_set_all((LIS_SCALAR)0.0,x);

    err=lis_solver_create(&solver); if(err) goto done;
    snprintf(options,sizeof(options),
             "-i gmres -p %s -restart 10 -tol 1e-11 -maxiter 100 -scale none",
             precon);
    err=lis_solver_set_option(options,solver); if(err) goto done;
    err=lis_solve(C,b,x,solver); if(err) goto done;
    err=lis_solver_get_status(solver,&status); if(err || status!=LIS_SUCCESS) goto done;
    lis_vector_axpy((LIS_SCALAR)-1.0,truth,x);
    err=lis_vector_nrm2(x,&nrm); if(err || nrm>(LIS_REAL)1.0e-8) goto done;
    rc=0;

done:
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(truth) lis_vector_destroy(truth);
    return rc;
}

static int check_cancellation_structure(LIS_MATRIX A,LIS_MATRIX B)
{
    LIS_MATRIX C=NULL;
    LIS_PRECON_ROW_SOURCE row;
    LIS_INT err,k,found=0;
    int rc=1;

    err=lis_matrix_create_operator(
        (LIS_SCALAR)1.0,A,(LIS_SCALAR)-2.0,B,&C);
    if(err) goto done;

    err=lis_precon_row_source_init(C,&row); if(err) goto done;
    err=lis_precon_row_source_get(&row,1);
    if(err || row.nnz!=3){ lis_precon_row_source_destroy(&row); goto done; }

    for(k=0;k<row.nnz;k++)
    {
        if(row.index[k]==1)
        {
            if(!near_scalar(row.value[k],(LIS_SCALAR)0.0))
            {
                lis_precon_row_source_destroy(&row);
                goto done;
            }
            found=1;
        }
    }
    lis_precon_row_source_destroy(&row);
    if(!found) goto done;

    rc=0;
done:
    if(C) lis_matrix_destroy(C);
    return rc;
}

#ifdef _COMPLEX
static int check_complex_operator(LIS_MATRIX A,LIS_MATRIX B)
{
    const LIS_SCALAR alpha=(LIS_SCALAR)(1.0+0.5*I);
    const LIS_SCALAR beta=(LIS_SCALAR)(-0.25+0.125*I);
    LIS_MATRIX C=NULL;
    LIS_PRECON_ROW_SOURCE row;
    LIS_INT err;
    int rc=1;

    err=lis_matrix_create_operator(alpha,A,beta,B,&C);
    if(err) goto done;

    err=lis_precon_row_source_init(C,&row); if(err) goto done;
    err=lis_precon_row_source_get(&row,1);
    if(err || row.nnz!=3){ lis_precon_row_source_destroy(&row); goto done; }

    if(row.index[0]!=0 ||
       !near_scalar(row.value[0],(LIS_SCALAR)(-1.0-0.5*I)) ||
       row.index[1]!=1 ||
       !near_scalar(row.value[1],(LIS_SCALAR)(3.5+2.25*I)) ||
       row.index[2]!=2 ||
       !near_scalar(row.value[2],(LIS_SCALAR)(-1.0-0.5*I)))
    {
        lis_precon_row_source_destroy(&row);
        goto done;
    }
    lis_precon_row_source_destroy(&row);

    if(run_solver(C,"ilu")) goto done;
    if(run_solver(C,"ilut")) goto done;
    if(run_solver(C,"iluc")) goto done;

    rc=0;
done:
    if(C) lis_matrix_destroy(C);
    return rc;
}
#endif


static LIS_INT build_csr_path_matrix(
    LIS_INT variant,
    LIS_MATRIX *A)
{
    LIS_INT *ptr=NULL,*index=NULL;
    LIS_SCALAR *value=NULL;
    LIS_INT err;

    err=lis_matrix_create(LIS_COMM_WORLD,A);
    if(err) return err;
    err=lis_matrix_set_size(*A,0,4);
    if(err) return err;

    if(variant==0)
    {
        err=lis_matrix_malloc_csr(4,10,&ptr,&index,&value);
        if(err) return err;
        ptr[0]=0; ptr[1]=2; ptr[2]=5; ptr[3]=8; ptr[4]=10;
        index[0]=0; value[0]=(LIS_SCALAR)4.0;
        index[1]=1; value[1]=(LIS_SCALAR)-1.0;
        index[2]=0; value[2]=(LIS_SCALAR)-1.0;
        index[3]=1; value[3]=(LIS_SCALAR)4.0;
        index[4]=2; value[4]=(LIS_SCALAR)-1.0;
        index[5]=1; value[5]=(LIS_SCALAR)-1.0;
        index[6]=2; value[6]=(LIS_SCALAR)4.0;
        index[7]=3; value[7]=(LIS_SCALAR)-1.0;
        index[8]=2; value[8]=(LIS_SCALAR)-1.0;
        index[9]=3; value[9]=(LIS_SCALAR)3.0;
        err=lis_matrix_set_csr(10,ptr,index,value,*A);
        if(err) return err;
        return lis_matrix_assemble(*A);
    }

    err=lis_matrix_malloc_csr(4,8,&ptr,&index,&value);
    if(err) return err;
    ptr[0]=0; ptr[1]=1; ptr[2]=3; ptr[3]=6; ptr[4]=8;
    index[0]=0; value[0]=(LIS_SCALAR)1.0;
    index[1]=0; value[1]=(LIS_SCALAR)0.25;
    index[2]=1; value[2]=(LIS_SCALAR)1.0;
    index[3]=1; value[3]=(LIS_SCALAR)0.25;
    index[4]=2; value[4]=(LIS_SCALAR)1.0;
    index[5]=3; value[5]=(LIS_SCALAR)0.25;
    index[6]=2; value[6]=(LIS_SCALAR)0.25;
    index[7]=3; value[7]=(LIS_SCALAR)1.0;
    err=lis_matrix_set_csr(8,ptr,index,value,*A);
    if(err) return err;
    return lis_matrix_assemble(*A);
}

static LIS_INT build_same_pattern_b(LIS_MATRIX source,LIS_MATRIX *B)
{
    LIS_INT err,i;
    err=lis_matrix_duplicate(source,B);
    if(err) return err;
    lis_matrix_set_type(*B,LIS_MATRIX_CSR);
    err=lis_matrix_convert(source,*B);
    if(err) return err;
    for(i=0;i<(*B)->nnz;i++)
        (*B)->value[i]=(LIS_SCALAR)0.125*source->value[i];
    return LIS_SUCCESS;
}

static int try_rebuild_precon(LIS_MATRIX op,const char *name)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON precon=NULL;
    LIS_INT err;
    char options[128];
    int rc=1;

    err=lis_solver_create(&solver); if(err) goto done;
    snprintf(options,sizeof(options),"-i gmres -p %s -scale none",name);
    err=lis_solver_set_option(options,solver); if(err) goto done;
    err=lis_esolver_rebuild_precon(op,solver,&precon);
    if(err || precon==NULL) goto done;
    rc=0;

done:
    if(precon)
    {
        if(solver && solver->precon==precon) solver->precon=NULL;
        lis_precon_destroy(precon);
    }
    if(solver) lis_solver_destroy(solver);
    return rc;
}

static int check_csr_operator_paths(LIS_INT different_pattern)
{
    LIS_MATRIX A=NULL,B=NULL,C=NULL;
    LIS_INT err;
    int rc=1;

    err=build_csr_path_matrix(0,&A); if(err) goto done;
    if(different_pattern)
        err=build_csr_path_matrix(1,&B);
    else
        err=build_same_pattern_b(A,&B);
    if(err) goto done;

    err=lis_matrix_create_operator(
        (LIS_SCALAR)1.0,A,(LIS_SCALAR)-0.25,B,&C);
    if(err) goto done;

    if(try_rebuild_precon(C,"ilu")) goto done;
    if(try_rebuild_precon(C,"ilut")) goto done;
    if(try_rebuild_precon(C,"iluc")) goto done;

    rc=0;
done:
    if(C) lis_matrix_destroy(C);
    if(B) lis_matrix_destroy(B);
    if(A) lis_matrix_destroy(A);
    return rc;
}


#if defined(_OPENMP) && !defined(USE_MPI)
/* Independent dense level-of-fill reference for irregular block boundaries.
 * A star plus a path produces genuine symbolic fill within nontrivial blocks. */
static int check_iluk_local_workspace(int bs)
{
    enum { N=11, INF=100 };
    static const int teams[]={1,2,3,4,8,12};
    LIS_MATRIX A=NULL,B=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    int pattern[N][N],level[N][N],seen[N];
    int i,j,k,q,t,fill,block,is,ie,count,actual,rc=1;
    int old_threads=omp_get_max_threads(),old_dynamic=omp_get_dynamic();

    omp_set_dynamic(0);
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,N*bs)) goto done;
    for(i=0;i<N;i++) for(j=0;j<N;j++) {
        pattern[i][j]=(i==j || i==0 || j==0 ||
                       i==j+1 || j==i+1 ||
                       (i%3==0 && j%3==0));
        if(pattern[i][j]) for(q=0;q<bs;q++)
            if(lis_matrix_set_value(LIS_INS_VALUE,i*bs+q,j*bs+q,
                                  (LIS_SCALAR)(i==j?32.0:-1.0),A)) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A)) goto done;
    if(bs>1 && (lis_matrix_duplicate(A,&B) ||
                lis_matrix_set_blocksize(B,bs,bs,NULL,NULL) ||
                lis_matrix_set_type(B,LIS_MATRIX_BSR) ||
                lis_matrix_convert(A,B))) goto done;
    if(lis_solver_create(&solver) ||
       lis_solver_set_matrix(B?B:A,solver) ||
       lis_solver_set_option(bs==1?"-i gmres -p ilu -scale none":
           "-i gmres -p ilu -scale none -storage bsr -storage_block 2",solver))
        goto done;

    for(t=0;t<(int)(sizeof(teams)/sizeof(teams[0]));t++) {
        omp_set_num_threads(teams[t]);
        actual=0;
        #pragma omp parallel
        {
            #pragma omp single
            actual=omp_get_num_threads();
        }
        /* Reference the requested logical partition, not a short team. */
        if(actual!=teams[t]) {
            if(t==0) goto done;
            printf("SKIP requested team=%d actual=%d\n",teams[t],actual);
            continue;
        }
        for(fill=0;fill<=2;fill++) {
            solver->options[LIS_OPTIONS_FILL]=fill;
            if((bs==1?lis_precon_psd_create(solver,&pc):lis_precon_create(solver,&pc)) ||
               !pc || !pc->L || !pc->U)
                goto done;
            for(i=0;i<N;i++) for(j=0;j<N;j++) level[i][j]=INF;
            for(block=0;block<actual;block++) {
                /* Independent quotient/remainder partition, not LIS_GET_ISIE. */
                is=block*(N/actual)+(block<N%actual?block:N%actual);
                ie=is+N/actual+(block<N%actual);
                for(i=is;i<ie;i++) for(j=is;j<ie;j++)
                    if(pattern[i][j]) level[i][j]=0;
                for(i=is;i<ie;i++)
                    for(k=is;k<i;k++) if(level[i][k]<=fill)
                        for(j=k+1;j<ie;j++) if(j!=i && level[k][j]<=fill) {
                            int cand=level[i][k]+level[k][j]+1;
                            if(cand<level[i][j]) level[i][j]=cand;
                        }
                for(i=is;i<ie;i++) {
                    int which;
                    for(which=0;which<2;which++) {
                        LIS_MATRIX_ILU f=which?pc->U:pc->L;
                        count=0;
                        for(j=0;j<N;j++) seen[j]=0;
                        for(j=0;j<f->nnz[i];j++) {
                            LIS_INT col=f->index[i][j];
                            if(col<is || col>=ie || seen[col] ||
                               (which?col<=i:col>=i) || level[i][col]>fill)
                                goto done;
                            seen[col]=1;
                        }
                        for(j=is;j<ie;j++)
                            if((which?j>i:j<i) && level[i][j]<=fill) {
                                if(!seen[j]) goto done;
                                count++;
                            }
                        if(count!=f->nnz[i]) goto done;
                    }
                }
            }
            lis_precon_destroy(pc); pc=NULL;
        }
    }
    rc=0;
done:
    if(pc) lis_precon_destroy(pc);
    if(solver) lis_solver_destroy(solver);
    if(B) lis_matrix_destroy(B);
    if(A) lis_matrix_destroy(A);
    omp_set_num_threads(old_threads);
    omp_set_dynamic(old_dynamic);
    printf("ILU(k) local workspace symbolic reference bs=%d %s\n",bs,rc?"FAIL":"PASS");
    return rc;
}
/* ILUC stores L by columns and U by rows. Full retained factors should
 * agree with independent dense elimination on each diagonal block. */
static int check_iluc_local_workspace(void)
{
    enum { N=11 };
    static const int teams[]={1,2,3,4,8,12};
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    double m[N][N],v,expected;
    int i,j,k,t,block,is,ie,actual,rc=1;
    int old_threads=omp_get_max_threads(),old_dynamic=omp_get_dynamic();

    omp_set_dynamic(0);
    for(t=0;t<(int)(sizeof(teams)/sizeof(teams[0]));t++) {
        omp_set_num_threads(teams[t]);
        actual=0;
        #pragma omp parallel
        {
            #pragma omp single
            actual=omp_get_num_threads();
        }
        if(actual!=teams[t]) {
            if(t==0) goto done;
            printf("SKIP requested team=%d actual=%d\n",teams[t],actual);
            continue;
        }
        if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
           lis_matrix_set_size(A,0,N)) goto done;
        for(i=0;i<N;i++) for(j=0;j<N;j++) {
            v=i==j?32.0:
                (i==0 || j==0 || i==j+1 || j==i+1 ||
                 (i%3==0 && j%3==0) ? -0.25-0.01*(2*i+j):0.0);
            m[i][j]=v;
            if(v!=0.0 &&
               lis_matrix_set_value(LIS_INS_VALUE,i,j,(LIS_SCALAR)v,A)) goto done;
        }
        if(lis_matrix_set_type(A,LIS_MATRIX_CSR) ||
           lis_matrix_assemble(A) || lis_solver_create(&solver) ||
           lis_solver_set_matrix(A,solver) ||
           lis_solver_set_option("-i gmres -p iluc -iluc_drop 0 -iluc_rate 100 -scale none",solver) ||
           lis_precon_create(solver,&pc) || !pc || !pc->L || !pc->U || !pc->D)
            goto done;
        for(block=0;block<actual;block++) {
            is=block*(N/actual)+(block<N%actual?block:N%actual);
            ie=is+N/actual+(block<N%actual);
            for(k=is;k<ie;k++)
                for(i=k+1;i<ie;i++) {
                    m[i][k]/=m[k][k];
                    for(j=k+1;j<ie;j++) m[i][j]-=m[i][k]*m[k][j];
                }
            for(i=is;i<ie;i++) {
                if(!near_scalar(pc->D->value[i],(LIS_SCALAR)(1.0/m[i][i])))
                    goto done;
                for(k=0;k<2;k++) {
                    LIS_MATRIX_ILU f=k?pc->U:pc->L;
                    LIS_SCALAR got[N]={0};
                    int seen[N]={0};
                    for(j=0;j<f->nnz[i];j++) {
                        LIS_INT col=f->index[i][j];
                        if(col<=i || col>=ie || seen[col]) goto done;
                        seen[col]=1;
                        got[col]=f->value[i][j];
                    }
                    for(j=i+1;j<ie;j++) {
                        expected=k?m[i][j]:m[j][i];
                        if(!near_scalar(got[j],(LIS_SCALAR)expected)) goto done;
                    }
                }
            }
        }
        lis_precon_destroy(pc); pc=NULL;
        lis_solver_destroy(solver); solver=NULL;
        lis_matrix_destroy(A); A=NULL;
    }
    rc=0;
done:
    if(pc) lis_precon_destroy(pc);
    if(solver) lis_solver_destroy(solver);
    if(A) lis_matrix_destroy(A);
    omp_set_num_threads(old_threads);
    omp_set_dynamic(old_dynamic);
    printf("ILUC local workspace dense reference %s\n",rc?"FAIL":"PASS");
    return rc;
}

/* The factor partition is independent of the actual worker team. */
static int check_worker_count_apply(LIS_MATRIX A,const char *method)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,y=NULL;
    LIS_INT i,err;
    int adj,rc=1,actual=0;
    int old_threads=omp_get_max_threads(),old_dynamic=omp_get_dynamic();
    char opt[96];
    omp_set_dynamic(0);
    omp_set_num_threads(2);
    #pragma omp parallel
    {
        #pragma omp single
        actual=omp_get_num_threads();
    }
    if(actual!=2) { puts("SKIP two-worker apply reference"); rc=0; goto done; }
    if(lis_solver_create(&solver) || lis_solver_set_matrix(A,solver) ||
       lis_vector_duplicate(A,&b) || lis_vector_duplicate(A,&x) ||
       lis_vector_duplicate(A,&y)) goto done;
    snprintf(opt,sizeof(opt),"-i gmres -p %s -scale none",method);
    if(lis_solver_set_option(opt,solver) || lis_precon_create(solver,&pc)) goto done;
    solver->precon=pc;
    for(i=0;i<b->n;i++) b->value[i]=(LIS_SCALAR)(i+1);
    for(adj=0;adj<2;adj++) {
        omp_set_num_threads(2);
        err=adj?lis_psolveh(solver,b,x):lis_psolve(solver,b,x);
        if(err) goto done;
        omp_set_num_threads(1);
        err=adj?lis_psolveh(solver,b,y):lis_psolve(solver,b,y);
        if(err) goto done;
        for(i=0;i<b->n;i++) if(!near_scalar(x->value[i],y->value[i])) goto done;
    }
    rc=0;
done:
    if(solver) solver->precon=NULL;
    if(pc) lis_precon_destroy(pc);
    if(solver) lis_solver_destroy(solver);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(y) lis_vector_destroy(y);
    omp_set_num_threads(old_threads);
    omp_set_dynamic(old_dynamic);
    return rc;
}

#ifdef USE_QUAD_PRECISION
/* Native CSR, uneven blocks with nontrivial dependencies inside each.
 * More workers than setup splits those dependencies in the old QUAD
 * kernel. Compare both hi and lo components to the same-factor action. */
static int check_quad_worker_count_apply(const char *method)
{
    enum { ROWS=11 };
    static const int teams[]={1,3,4};
    LIS_MATRIX A=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR b=NULL,x=NULL,y=NULL;
    LIS_INT i,j,err;
    int adj,t,rc=1;
    int old_threads=omp_get_max_threads(),old_dynamic=omp_get_dynamic();
    char opt[128];
    omp_set_dynamic(0);
    omp_set_num_threads(2);
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_matrix_set_size(A,0,ROWS)) goto done;
    for(i=0;i<ROWS;i++) for(j=0;j<ROWS;j++) {
        if(i!=j && i!=j+1 && j!=i+1 && j!=i+2) continue;
        if(lis_matrix_set_value(LIS_INS_VALUE,i,j,
            (LIS_SCALAR)(i==j?4.5:-0.125*(1+(i+2*j)%5)),A)) goto done;
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A) ||
       lis_solver_create(&solver) || lis_solver_set_matrix(A,solver) ||
       lis_vector_duplicateex(LIS_PRECISION_QUAD,A,&b) ||
       lis_vector_duplicateex(LIS_PRECISION_QUAD,A,&x) ||
       lis_vector_duplicateex(LIS_PRECISION_QUAD,A,&y)) goto done;
    snprintf(opt,sizeof(opt),"-i gmres -p %s -scale none",method);
    if(lis_solver_set_option(opt,solver) || lis_precon_create(solver,&pc) ||
       !pc || !pc->L || pc->L->factor_blocks!=2) goto done;
    solver->precon=pc;
    for(i=0;i<ROWS;i++) {
        b->value[i]=(LIS_SCALAR)(1.0+0.125*i);
        b->value_lo[i]=(LIS_SCALAR)ldexp((double)(i+1),-60);
    }
    for(adj=0;adj<2;adj++) {
        omp_set_num_threads(2);
        err=adj?lis_psolveh(solver,b,x):lis_psolve(solver,b,x);
        if(err) goto done;
        for(t=0;t<(int)(sizeof(teams)/sizeof(teams[0]));t++) {
            omp_set_num_threads(teams[t]);
            err=adj?lis_psolveh(solver,b,y):lis_psolve(solver,b,y);
            if(err) goto done;
            for(i=0;i<ROWS;i++)
                if(!isfinite((double)y->value[i]) ||
                   !isfinite((double)y->value_lo[i]) ||
                   x->value[i]!=y->value[i] || x->value_lo[i]!=y->value_lo[i])
                    goto done;
        }
    }
    rc=0;
done:
    if(solver) solver->precon=NULL;
    if(pc) lis_precon_destroy(pc);
    if(solver) lis_solver_destroy(solver);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(y) lis_vector_destroy(y);
    if(A) lis_matrix_destroy(A);
    omp_set_num_threads(old_threads);
    omp_set_dynamic(old_dynamic);
    printf("QUAD logical blocks %s (setup=2, apply=1/3/4, forward/adjoint) %s\n",
           method,rc?"FAIL":"PASS");
    return rc;
}
#endif

/* Run the same setup with two requested workers, then inside a
 * serialized nested region. Compare every coefficient and apply result. */
static int check_short_omp_team(LIS_MATRIX A,const char *method)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL,ref=NULL;
    LIS_VECTOR b=NULL,x=NULL,y=NULL;
    LIS_INT err=LIS_SUCCESS,i,j,k;
    int adj,rc=1;
    int old_threads=omp_get_max_threads(),old_dynamic=omp_get_dynamic();
    int old_nested=omp_get_nested();
    char opt[96];
    omp_set_dynamic(0);
    omp_set_nested(0);
    omp_set_num_threads(2);
    if(lis_solver_create(&solver) || lis_vector_duplicate(A,&b) ||
       lis_vector_duplicate(A,&x) || lis_vector_duplicate(A,&y)) goto done;
    snprintf(opt,sizeof(opt),"-i gmres -p %s -scale none",method);
    if(lis_solver_set_matrix(A,solver) || lis_solver_set_option(opt,solver) ||
       lis_precon_create(solver,&ref) || !ref) goto done;
    #pragma omp parallel num_threads(2)
    {
        #pragma omp single
        {
            omp_set_num_threads(2);
            err=lis_precon_create(solver,&pc);
        }
    }
    if(err || !pc || !pc->L || !pc->U || !pc->D ||
       pc->L->factor_blocks!=2 || pc->U->factor_blocks!=2) goto done;
    for(i=0;i<A->n;i++) {
        if(!near_scalar(pc->D->value[i],ref->D->value[i])) goto done;
        b->value[i]=(LIS_SCALAR)(i+1);
        for(k=0;k<2;k++) {
            LIS_MATRIX_ILU a=k?pc->U:pc->L, f=k?ref->U:ref->L;
            if(a->nnz[i]!=f->nnz[i]) goto done;
            for(j=0;j<a->nnz[i];j++)
                if(a->index[i][j]!=f->index[i][j] ||
                   !near_scalar(a->value[i][j],f->value[i][j])) goto done;
        }
    }
    for(adj=0;adj<2;adj++) {
        solver->precon=ref;
        err=adj?lis_psolveh(solver,b,x):lis_psolve(solver,b,x);
        if(err) goto done;
        solver->precon=pc;
        err=adj?lis_psolveh(solver,b,y):lis_psolve(solver,b,y);
        if(err) goto done;
        for(i=0;i<A->n;i++) if(!near_scalar(x->value[i],y->value[i])) goto done;
    }
    rc=0;
done:
    if(solver) solver->precon=NULL;
    if(pc) lis_precon_destroy(pc);
    if(ref) lis_precon_destroy(ref);
    if(solver) lis_solver_destroy(solver);
    if(b) lis_vector_destroy(b);
    if(x) lis_vector_destroy(x);
    if(y) lis_vector_destroy(y);
    omp_set_nested(old_nested);
    omp_set_num_threads(old_threads);
    omp_set_dynamic(old_dynamic);
    printf("Logical setup with serialized nested team %s %s\n",method,rc?"FAIL":"PASS");
    return rc;
}

#endif

int main(int argc,char **argv)
{
    USER_CTX actx={0},bctx={1};
    LIS_MATRIX A=NULL,B=NULL,C=NULL;
    LIS_PRECON_ROW_SOURCE row;
    LIS_INT err;
    int rc=1;

    err=lis_initialize(&argc,&argv); if(err) return 1;
    err=make_user(&actx,&A); if(err) goto done;
    err=make_user(&bctx,&B); if(err) goto done;
    err=lis_matrix_create_operator((LIS_SCALAR)1.0,A,(LIS_SCALAR)-0.25,B,&C);
    if(err) goto done;

    err=lis_precon_row_source_init(C,&row); if(err) goto done;
    err=lis_precon_row_source_get(&row,1);
    if(err || row.nnz!=3) { lis_precon_row_source_destroy(&row); goto done; }
    lis_precon_row_source_destroy(&row);

    if(run_solver(C,"ilu")) goto done;
    if(run_solver(C,"ilut")) goto done;
    if(run_solver(C,"iluc")) goto done;

    if(check_cancellation_structure(A,B)) goto done;

#ifdef _COMPLEX
    if(check_complex_operator(A,B)) goto done;
#endif

    if(check_csr_operator_paths(0)) goto done;
    if(check_csr_operator_paths(1)) goto done;
#if defined(_OPENMP) && !defined(USE_MPI)
    if(check_iluk_local_workspace(1) || check_iluk_local_workspace(2) ||
       check_iluc_local_workspace() || check_short_omp_team(C,"ilu") ||
       check_short_omp_team(C,"iluc") || check_worker_count_apply(C,"ilu") ||
       check_worker_count_apply(C,"iluc")) goto done;
#ifdef USE_QUAD_PRECISION
    if(check_quad_worker_count_apply("ilu") || check_quad_worker_count_apply("iluc")) goto done;
#endif
#endif

    printf("LIS_OPERATOR_ROW_PRECON PASSED\n");
    rc=0;

done:
    if(C) lis_matrix_destroy(C);
    if(B) lis_matrix_destroy(B);
    if(A) lis_matrix_destroy(A);
    lis_finalize();
    return rc;
}
