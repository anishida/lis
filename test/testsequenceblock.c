/* lis_solve_sequence_block(): several right-hand sides for one matrix. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "lis.h"
#include "lis_precon.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE)
int main(void) { puts("SKIP: needs a serial real FP64 build");return 77; }
#else
#define CHECK(e) do { if(!(e)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#e);goto done; } } while(0)
enum { M=14,N=3*M*M*M,MOST=18 };

/* Three fields on a cube, coupled at every node. springs joins node pairs far
 * more stiffly, which gives the smoother its zone. */
static LIS_MATRIX cube(double springs,double shift)
{
    LIS_MATRIX A=NULL;
    const int step[3]={M*M,M,1};
    int i,j,k,d,p;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) || lis_matrix_set_size(A,0,N)) goto fail;
    for(i=0;i<M;++i) for(j=0;j<M;++j) for(k=0;k<M;++k) {
        const int at[3]={i,j,k},a=(i*M+j)*M+k;
        for(p=0;p<3;++p) {
            if(lis_matrix_set_value(LIS_ADD_VALUE,3*a+p,3*a+p,(i?0.:2.)+.3+shift,A) ||
               lis_matrix_set_value(LIS_ADD_VALUE,3*a+p,3*a+(p+1)%3,-.1,A) ||
               lis_matrix_set_value(LIS_ADD_VALUE,3*a+(p+1)%3,3*a+p,-.1,A)) goto fail;
            for(d=0;d<3;++d) if(at[d]+1<M) {
                const int r=3*a+p,c=3*(a+step[d])+p;
                double v=1+.4*((p+d)%3);
                if(springs>0 && d==2 && k==M/2 && p==2 && (i+j)%3) v=springs;
                if(lis_matrix_set_value(LIS_ADD_VALUE,r,r,v,A) || lis_matrix_set_value(LIS_ADD_VALUE,c,c,v,A) ||
                   lis_matrix_set_value(LIS_ADD_VALUE,r,c,-v,A) || lis_matrix_set_value(LIS_ADD_VALUE,c,r,-v,A)) goto fail;
            }
        }
    }
    if(lis_matrix_set_type(A,LIS_MATRIX_CSR) || lis_matrix_assemble(A)) goto fail;
    return A;
fail:
    if(A)lis_matrix_destroy(A);
    return NULL;
}

typedef struct { LIS_MATRIX A;LIS_SOLVER s;LIS_VECTOR b[MOST],x[MOST],z[3],r; } problem;
static void problem_free(problem *q)
{
    int i;
    if(q->s)lis_solver_destroy(q->s);
    for(i=0;i<MOST;++i) { if(q->b[i])lis_vector_destroy(q->b[i]);if(q->x[i])lis_vector_destroy(q->x[i]); }
    for(i=0;i<3;++i) if(q->z[i])lis_vector_destroy(q->z[i]);
    if(q->r)lis_vector_destroy(q->r);
    if(q->A)lis_matrix_destroy(q->A);
}
static int problem_new(problem *q,double springs,double shift,const char *more)
{
    static const problem none;
    int i,j;
    *q=none;
    if(!(q->A=cube(springs,shift)) || lis_vector_duplicate(q->A,&q->r)) return 0;
    for(i=0;i<3;++i) {
        if(lis_vector_duplicate(q->A,&q->z[i])) return 0;
        for(j=0;j<N;++j) q->z[i]->value[j]=j%3==i;
    }
    for(i=0;i<MOST;++i) {
        if(lis_vector_duplicate(q->A,&q->b[i]) || lis_vector_duplicate(q->A,&q->x[i]) ||
           lis_vector_set_all(0,q->x[i])) return 0;
        for(j=0;j<N;++j) q->b[i]->value[j]=sin((i+1)*(j%97)*.1)+(j%3==i%3);
    }
    return !lis_solver_create(&q->s) && !lis_solver_set_option("-i cg -p mfamg -mfamg_block_size 3 "
        "-mfamg_smoothed_aggregation 2 -tol 1e-9 -maxiter 200 -conv_cond nrm2_b",q->s) &&
        (!more || !lis_solver_set_option((char *)more,q->s)) &&
        ((more && strstr(more,"ilut")) || !lis_solver_set_near_nullspace(q->s,3,q->z));
}
/* Solves k systems and compares the reported residuals with their own ones. */
static int solve(problem *q,int k,int limit,const char *name)
{
    LIS_INT iter,status;
    LIS_REAL rel[MOST],rn,bn;
    int i;
    CHECK(!lis_solve_sequence_block(q->A,k,q->b,q->x,q->s,&iter,rel));
    CHECK(!lis_solver_get_status(q->s,&status));
    printf("%s: %d systems, %d iterations, status %d\n",name,k,(int)iter,(int)status);
    CHECK(status==LIS_SUCCESS && iter<=limit);
    for(i=0;i<k;++i) {
        CHECK(!lis_matvec(q->A,q->x[i],q->r) && !lis_vector_xpay(q->b[i],-1.,q->r));
        CHECK(!lis_vector_nrm2(q->r,&rn) && !lis_vector_nrm2(q->b[i],&bn));
        if(bn>0) rn/=bn;
        if(!(rn<=1.0001e-9 && fabs(rn-rel[i])<=1e-12)) fprintf(stderr,"column %s k=%d i=%d actual=%.16g reported=%.16g\n",name,k,i,(double)rn,(double)rel[i]);
        CHECK(rn<=1.0001e-9 && fabs(rn-rel[i])<=1e-12);
    }
    return 1;
done:
    return 0;
}

static int solves(const char *more,double springs)
{
    problem q;
    LIS_INT iter;
    int i,k,ok=0,single;
    CHECK(problem_new(&q,springs,0,more));
    CHECK(solve(&q,1,60,"single"));
    single=q.s->iter;
    for(k=2;k<=MOST;k+=k<5?1:k<9?2:5) {
        for(i=0;i<k;++i) lis_vector_set_all(0,q.x[i]);
        CHECK(solve(&q,k,single+4,"independent"));
    }
    CHECK(solve(&q,5,more && strstr(more,"ilut")?1:0,"solved before"));
    /* equal, zero, dependent and differently scaled right-hand sides, and a bad start */
    CHECK(!lis_vector_copy(q.b[0],q.b[1]) && !lis_vector_set_all(0,q.b[2]));
    CHECK(!lis_vector_copy(q.b[0],q.b[3]) && !lis_vector_axpy(-2.,q.b[4],q.b[3]));
    CHECK(!lis_vector_scale(1e12,q.b[4]) && !lis_vector_scale(1e-12,q.b[5]));
    for(i=0;i<7;++i) CHECK(!lis_vector_set_all(i==6?1e6:0,q.x[i]));
    CHECK(solve(&q,7,2*single+4,"dependent"));
    /* new values in the same matrix */
    for(i=0;i<q.A->nnz;++i) q.A->value[i]*=3;
    CHECK(!lis_matrix_mark_values_changed(q.A));
    CHECK(solve(&q,7,2*single+4,"new values"));
    /* limit and arguments */
    CHECK(!lis_solver_set_option("-maxiter 2",q.s));
    for(i=0;i<3;++i) lis_vector_set_all(0,q.x[i]);
    { LIS_REAL rel[3];LIS_INT status;
      CHECK(!lis_solve_sequence_block(q.A,3,q.b,q.x,q.s,&iter,rel));
      CHECK(!lis_solver_get_status(q.s,&status) && status==LIS_MAXITER && rel[0]>1e-9 && rel[2]==0);
      CHECK(lis_solve_sequence_block(q.A,3,q.b,q.b,q.s,&iter,rel)==LIS_ERR_ILL_ARG);
      CHECK(lis_solve_sequence_block(q.A,0,q.b,q.x,q.s,&iter,rel)==LIS_ERR_ILL_ARG); }
    ok=1;
done:
    problem_free(&q);
    return ok;
}

#ifndef _LONG__LONG
/* The cycle for several vectors does what the cycle for one does. */
static int cycles(const char *more,double springs,double tol)
{
    static const int width[]={2,4,8,12,16};
    problem q,ref={0};
    double *in=NULL,*out=NULL;
    void *block=NULL;
    int i,j,k,ok=0;
    CHECK(problem_new(&q,springs,0,more) && solve(&q,1,60,"cycle"));
    if(!more && springs==1e4)
        CHECK(problem_new(&ref,springs,0,"-mfamg_sa_fp32 0") && solve(&ref,1,60,"FP64 reference"));
    in=malloc(16*N*sizeof(double));out=malloc(16*N*sizeof(double));
    CHECK(in && out);
    for(k=0;k<5;++k) {
        const int w=width[k];
        CHECK(!lis_precon_mfamg_block_create(q.s->sequence_precon,N,w,&block));
        for(i=0;i<N;++i) for(j=0;j<w;++j) in[i*w+j]=j?q.b[j]->value[i]*pow(10,j%5*4-8):0;
        lis_precon_mfamg_block_apply(block,in,out);
        for(j=0;j<w;++j) {
            double gap=0,size=0;
            for(i=0;i<N;++i) q.r->value[i]=in[i*w+j];
            q.s->precon=q.s->sequence_precon;
            CHECK(!lis_psolve(q.s,q.r,q.x[0]));
            for(i=0;i<N;++i) { gap=fmax(gap,fabs(out[i*w+j]-q.x[0]->value[i]));size=fmax(size,fabs(q.x[0]->value[i])); }
            CHECK(gap<=tol*size);
        }
        if(!more && springs==1e4) {
            CHECK(lis_precon_mfamg_block_upgrade(&block)==LIS_SUCCESS);
            lis_precon_mfamg_block_apply(block,in,out);
            for(j=0;j<w;++j) {
                double gap=0,size=0;
                for(i=0;i<N;++i) ref.r->value[i]=in[i*w+j];
                ref.s->precon=ref.s->sequence_precon;
                CHECK(!lis_psolve(ref.s,ref.r,ref.x[0]));
                for(i=0;i<N;++i) {
                    CHECK(isfinite(out[i*w+j]));
                    gap=fmax(gap,fabs(out[i*w+j]-ref.x[0]->value[i]));
                    size=fmax(size,fabs(ref.x[0]->value[i]));
                }
                CHECK(gap<=1e-9*size);
            }
            CHECK(lis_precon_mfamg_block_upgrade(&block)==LIS_ERR_NOT_IMPLEMENTED);
        } else CHECK(lis_precon_mfamg_block_upgrade(&block)==LIS_ERR_NOT_IMPLEMENTED);
        lis_precon_mfamg_block_free(block);block=NULL;
    }
    CHECK(lis_precon_mfamg_block_create(q.s->sequence_precon,N,3,&block)==LIS_ERR_NOT_IMPLEMENTED);
    ok=1;
done:
    lis_precon_mfamg_block_free(block);free(in);free(out);
    problem_free(&q);problem_free(&ref);
    return ok;
}
/* Extreme load magnitudes and a one-column tail must keep the block
 * RHS-relative target. Check in normalized coordinates independently. */
static int extreme_loads(void)
{
    problem q;
    LIS_INT iter,status;
    LIS_REAL rel[MOST],rn,bn;
    double scale[MOST];
    int i,j,k,ok=0;
    CHECK(problem_new(&q,0,0,NULL));
    for(i=0;i<17;++i) {
        scale[i]=i%3==0?1e-200:i%3==1?1e200:1.;
        CHECK(!lis_vector_scale(scale[i],q.b[i]));
    }
    CHECK(!lis_solve_sequence_block(q.A,17,q.b,q.x,q.s,&iter,rel));
    CHECK(!lis_solver_get_status(q.s,&status) && status==LIS_SUCCESS);
    for(i=0;i<17;++i) {
        double r2=0,b2=0;
        for(j=0;j<N;++j) {
            double b=q.b[i]->value[j]/scale[i],r=b;
            for(k=q.A->ptr[j];k<q.A->ptr[j+1];++k)
                r-=q.A->value[k]*(q.x[i]->value[q.A->index[k]]/scale[i]);
            r2+=r*r;b2+=b*b;
        }
        rn=sqrt(r2);bn=sqrt(b2);
        CHECK(isfinite(rel[i]) && rn/bn<=1.0001e-9 && fabs(rn/bn-rel[i])<=1e-12);
    }
    printf("extreme loads: 17 systems, %d iterations\n",(int)iter);
    ok=1;
done:
    problem_free(&q);
    return ok;
}
static int invalid_columns(void)
{
    problem q;
    LIS_VECTOR alias=NULL,shortvec=NULL,trial[2];
    LIS_INT iter,status,i;
    LIS_REAL rel[2],worst;
    int ok=0;
    CHECK(problem_new(&q,0,0,NULL));
    q.b[0]->value[0]=NAN;
    for(i=0;i<2;++i) rel[i]=-123;
    CHECK(!lis_solve_sequence_block(q.A,2,q.b,q.x,q.s,&iter,rel));
    CHECK(!lis_solver_get_status(q.s,&status) && status==LIS_BREAKDOWN && iter==0);
    CHECK(!lis_solver_get_residualnorm(q.s,&worst) && !isfinite(worst));
    CHECK(!isfinite(rel[0]) && !isfinite(rel[1]) && q.x[0]->value[0]==0 && q.x[1]->value[0]==0);
    q.b[0]->value[0]=1;
    CHECK(!lis_vector_duplicate(q.A,&alias) && !lis_vector_set_external(alias,q.b[1]->value));
    trial[0]=alias;trial[1]=q.x[1];
    CHECK(lis_solve_sequence_block(q.A,2,q.b,trial,q.s,&iter,rel)==LIS_ERR_ILL_ARG);
    CHECK(!lis_vector_create(LIS_COMM_WORLD,&shortvec) && !lis_vector_set_size(shortvec,0,N-1));
    trial[0]=shortvec;
    CHECK(lis_solve_sequence_block(q.A,2,q.b,trial,q.s,&iter,rel)==LIS_ERR_ILL_ARG);
    ok=1;
done:
    if(alias)lis_vector_destroy(alias);
    if(shortvec)lis_vector_destroy(shortvec);
    problem_free(&q);
    return ok;
}
#ifdef _OPENMP
static int reduced_team(void)
{
    problem q;
    LIS_INT iter,status,err=0;
    LIS_REAL rel[4],rn,bn;
    int i,ok=0,nested=omp_get_nested();
    CHECK(problem_new(&q,0,0,NULL));
    /* Nested parallel regions are serialized, although the configured
     * number of workers (and allocated partial sums) is larger. */
    omp_set_nested(0);
#pragma omp parallel num_threads(2)
    {
#pragma omp single
        err=lis_solve_sequence_block(q.A,4,q.b,q.x,q.s,&iter,rel);
    }
    omp_set_nested(nested);
    CHECK(!err && !lis_solver_get_status(q.s,&status) && status==LIS_SUCCESS && iter<=60);
    /* Certify outside the nested region: this check must not share the
     * potentially restricted team of the implementation under test. */
    for(i=0;i<4;++i) {
        CHECK(!lis_matvec(q.A,q.x[i],q.r) && !lis_vector_xpay(q.b[i],-1.,q.r));
        CHECK(!lis_vector_nrm2(q.r,&rn) && !lis_vector_nrm2(q.b[i],&bn));
        CHECK(rn/bn<=1.0001e-9 && fabs(rn/bn-rel[i])<=1e-12);
    }
    printf("reduced actual OpenMP team: 4 systems, %d iterations\n",(int)iter);
    ok=1;
done:
    problem_free(&q);
    return ok;
}
#endif
static int indefinite(void)
{
    problem q;
    LIS_INT iter,status=0;
    LIS_REAL rel[4];
    int ok=0,err;
    CHECK(problem_new(&q,0,-1.1,NULL));
    err=lis_solve_sequence_block(q.A,4,q.b,q.x,q.s,&iter,rel);
    lis_solver_get_status(q.s,&status);
    printf("indefinite: error %d status %d\n",err,(int)status);
    CHECK(err || status==LIS_BREAKDOWN || status==LIS_MAXITER);
    ok=1;
done:
    problem_free(&q);
    return ok;
}
#endif

int main(int argc,char **argv)
{
    int ok;
    if(lis_initialize(&argc,&argv)) return 1;
    ok=solves("-i gmres -p ilut",0);        /* one after another */
#ifndef _LONG__LONG
    ok&=solves(NULL,0) & solves("-mfamg_sa_fp32 0 -mfamg_smoothed_aggregation 3",0) & solves(NULL,1e4);
    ok&=cycles("-mfamg_sa_fp32 0",0,1e-12) & cycles("-mfamg_sa_fp32 1",0,2e-5) &
        cycles("-mfamg_sa_fp32 0",1e4,1e-9);
    ok&=cycles(NULL,1e4,2e-3);
    ok&=indefinite() & extreme_loads() & invalid_columns();
#ifdef _OPENMP
    if(omp_get_max_threads()>1) ok&=reduced_team();
#endif
#endif
    lis_finalize();
    puts(ok?"PASS: block sequence solve":"FAIL: block sequence solve");
    return !ok;
}
#endif
