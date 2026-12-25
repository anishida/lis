/* Reproduction of the variable-coefficient diffusion case in issue #330.
 * Writes only deterministic quantities (not timings) to a binary stream.
 * Compare files from separate executions with different OpenMP team sizes. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "lis_matrix.h"
#include "lis_system.h"
#include "lis_solver_options.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#define CHECK(expr) do { if(!(expr)) { fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#expr); return 1; } } while(0)
static double coefficient(double x,double y)
{
    return 1.0+0.9*sin(9.424777960769379715*x)*cos(6.283185307179586477*y);
}
int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,u=NULL,v=NULL,at=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT *ptr,*idx,n,i,j,k=0,iter,status;
    LIS_SCALAR *values,red[6];
    LIS_REAL reported;
    double h,kw,ke,ks,kn,time;
    long double rr=0,bb=0;
    int side;
    FILE *f;
    char options[256];
    int rc=lis_initialize(&argc,&argv);
    if(rc) { fprintf(stderr,"initialize status=%d\n",rc); return 2; }
    if(argc>=2 && !strcmp(argv[1],"--init-only")) { lis_finalize(); return 0; }
    if(argc>=2 && !strcmp(argv[1],"--option-only"))
    {
        LIS_INT changed=LIS_TRUE, block=lis_omp_block_size, method;
        CHECK(!lis_solver_create(&solver));
        CHECK(!lis_solver_set_option("-i cg",solver));
        method=solver->options[LIS_OPTIONS_SOLVER];
        CHECK(lis_solver_set_option("-i bicg -omp_block_size 127",solver)==LIS_ERR_ILL_ARG);
        CHECK(solver->options[LIS_OPTIONS_SOLVER]==method);
        CHECK(lis_solver_set_option("-omp_block_size",solver)==LIS_ERR_ILL_ARG);
        CHECK(lis_solver_set_option("-OMP_BLOCK_SIZE 0",solver)==LIS_ERR_ILL_ARG);
        CHECK(lis_solver_set_option_replace("-omp_block_size 1",solver)==LIS_ERR_ILL_ARG);
        CHECK(lis_solver_set_option_replace_if_changed("-omp_block_size 1",solver,&changed)==LIS_ERR_ILL_ARG);
        CHECK(changed==LIS_FALSE && solver->options[LIS_OPTIONS_SOLVER]==method);
        CHECK(lis_omp_block_size==block);
        CHECK(!lis_solver_set_optionC(solver));
        CHECK(lis_omp_block_size==block);
        lis_solver_destroy(solver); lis_finalize();
        return 0;
    }
    CHECK(argc>=5);
    side=atoi(argv[2]); CHECK(side>=2 && side<=1000);
    n=(LIS_INT)side*side; h=1.0/(side+1);
    CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A));
    CHECK(!lis_matrix_set_size(A,0,n));
    CHECK(!lis_matrix_malloc_csr(n,5*n,&ptr,&idx,&values));
    for(j=0;j<side;j++) for(i=0;i<side;i++)
    {
        LIS_INT r=j*side+i;
        kw=coefficient((i+.5)*h,(j+1)*h); ke=coefficient((i+1.5)*h,(j+1)*h);
        ks=coefficient((i+1)*h,(j+.5)*h); kn=coefficient((i+1)*h,(j+1.5)*h);
        ptr[r]=k;
        if(j>0) { idx[k]=r-side; values[k++]=-ks; }
        if(i>0) { idx[k]=r-1; values[k++]=-kw; }
        idx[k]=r; values[k++]=kw+ke+ks+kn;
        if(i+1<side) { idx[k]=r+1; values[k++]=-ke; }
        if(j+1<side) { idx[k]=r+side; values[k++]=-kn; }
    }
    ptr[n]=k;
    CHECK(!lis_matrix_set_csr(k,ptr,idx,values,A)); CHECK(!lis_matrix_assemble(A));
    CHECK(!lis_vector_duplicate(A,&b)); CHECK(!lis_vector_duplicate(A,&x));
    CHECK(!lis_vector_duplicate(A,&u)); CHECK(!lis_vector_duplicate(A,&v));
    CHECK(!lis_vector_duplicate(A,&at));
    for(i=0;i<n;i++)
    {
        b->value[i]=1.0+sin(.37*i); u->value[i]=sin(.11*i);
        v->value[i]=cos(.05*i)+.001*i;
    }
    CHECK(!lis_vector_dot(u,v,&red[0])); CHECK(!lis_vector_nhdot(u,v,&red[1]));
    CHECK(!lis_vector_nrm2(u,&red[2])); CHECK(!lis_vector_nrm1(u,&red[3]));
    CHECK(!lis_vector_nrmi(u,&red[4])); CHECK(!lis_vector_sum(u,&red[5]));
    {
        long double dot=0,nrm2=0,nrm1=0,nrmi=0,sum=0,mag;
        for(i=0;i<n;i++)
        {
            mag=fabsl(u->value[i]); dot+=(long double)u->value[i]*v->value[i];
            nrm2+=mag*mag; nrm1+=mag; if(mag>nrmi) nrmi=mag; sum+=u->value[i];
        }
        CHECK(fabsl(red[0]-dot)<1e-10L*(1+fabsl(dot)));
        CHECK(fabsl(red[1]-dot)<1e-10L*(1+fabsl(dot)));
        CHECK(fabsl(red[2]-sqrtl(nrm2))<1e-10L*(1+sqrtl(nrm2)));
        CHECK(fabsl(red[3]-nrm1)<1e-10L*(1+nrm1));
        CHECK(fabsl(red[4]-nrmi)<1e-15L*(1+nrmi));
        CHECK(fabsl(red[5]-sum)<1e-10L*(1+fabsl(sum)));
    }
    CHECK(!lis_matvech(A,u,at));
    if(lis_omp_block_size>0)
    {
        LIS_MATRIX split=NULL;
        LIS_VECTOR product=NULL;
        CHECK(!lis_matrix_duplicate(A,&split)); CHECK(!lis_matrix_copy(A,split));
        CHECK(!lis_matrix_split(split)); CHECK(split->is_splited);
        CHECK(!lis_vector_duplicate(A,&product));
        CHECK(!lis_matvech(split,u,product));
        for(i=0;i<n;i++) CHECK(fabs(product->value[i]-at->value[i])<1e-12);
        /* Make the split representation observably different from the saved
         * CSR. A fallback reading the latter would now fail this check. */
        for(i=0;i<n;i++) split->D->value[i]+=1.0;
        CHECK(!lis_matvech(split,u,product));
        for(i=0;i<n;i++) CHECK(fabs(product->value[i]-at->value[i]-u->value[i])<1e-12);
        lis_vector_destroy(product); lis_matrix_destroy(split);
    }
    if(getenv("LIS_TEST_EIGEN_UNSUPPORTED"))
    {
        LIS_ESOLVER esolver=NULL;
        LIS_SCALAR eigenvalue=0;
        CHECK(!lis_esolver_create(&esolver));
        CHECK(lis_esolve(A,x,&eigenvalue,esolver)==LIS_ERR_NOT_IMPLEMENTED);
        CHECK(!lis_esolver_get_status(esolver,&status)); CHECK(status==LIS_ERR_NOT_IMPLEMENTED);
        CHECK(lis_gesolve(A,A,x,&eigenvalue,esolver)==LIS_ERR_NOT_IMPLEMENTED);
        CHECK(!lis_esolver_destroy(esolver));
        lis_vector_destroy(at); lis_vector_destroy(v); lis_vector_destroy(u);
        lis_vector_destroy(x); lis_vector_destroy(b); lis_matrix_destroy(A); lis_finalize();
        return 0;
    }
    CHECK(!lis_vector_set_all(0,x)); CHECK(!lis_solver_create(&solver));
    CHECK(snprintf(options,sizeof options,"-i %s -p %s -tol 1e-10 -maxiter 3000 -restart 80 -scale none -print none",argv[3],argv[4])<(int)sizeof options);
    CHECK(!lis_solver_set_option(options,solver)); CHECK(!lis_solver_set_optionC(solver));
    rc=lis_solve(A,b,x,solver);
    CHECK(!lis_solver_get_status(solver,&status)); CHECK(!lis_solver_get_iter(solver,&iter));
    CHECK(!lis_solver_get_residualnorm(solver,&reported)); CHECK(!lis_solver_get_time(solver,&time));
    /* Original CSR may be split by preconditioning: use the analytic stencil. */
    for(j=0;j<side;j++) for(i=0;i<side;i++)
    {
        LIS_INT r=j*side+i;
        long double z, rhs=1.0+sin(.37*r);
        kw=coefficient((i+.5)*h,(j+1)*h); ke=coefficient((i+1.5)*h,(j+1)*h);
        ks=coefficient((i+1)*h,(j+.5)*h); kn=coefficient((i+1)*h,(j+1.5)*h);
        z=rhs-(long double)(kw+ke+ks+kn)*x->value[r];
        if(j>0) z+=(long double)ks*x->value[r-side];
        if(i>0) z+=(long double)kw*x->value[r-1];
        if(i+1<side) z+=(long double)ke*x->value[r+1];
        if(j+1<side) z+=(long double)kn*x->value[r+side];
        rr+=z*z; bb+=rhs*rhs;
    }
    printf("%s %s n=%lld rc=%lld status=%lld iter=%lld residual=%.17g physical=%.17g time=%.9g\n",argv[3],argv[4],(long long)n,(long long)rc,(long long)status,(long long)iter,(double)reported,(double)sqrtl(rr/bb),time);
    if(getenv("LIS_TEST_UNSUPPORTED"))
    {
        CHECK(rc==LIS_ERR_NOT_IMPLEMENTED && status==LIS_ERR_NOT_IMPLEMENTED);
        lis_solver_destroy(solver); lis_vector_destroy(at); lis_vector_destroy(v); lis_vector_destroy(u);
        lis_vector_destroy(x); lis_vector_destroy(b); lis_matrix_destroy(A); lis_finalize();
        return 0;
    }
    CHECK(rc==LIS_SUCCESS && status==LIS_SUCCESS && isfinite(reported) && sqrtl(rr/bb)<1e-8);
    f=fopen(argv[1],"wb"); CHECK(f);
    CHECK(fwrite(red,sizeof(red[0]),6,f)==6);
    CHECK(fwrite(at->value,sizeof(LIS_SCALAR),(size_t)n,f)==(size_t)n);
    CHECK(fwrite(&iter,sizeof iter,1,f)==1); CHECK(fwrite(&reported,sizeof reported,1,f)==1);
    CHECK(fwrite(x->value,sizeof(LIS_SCALAR),(size_t)n,f)==(size_t)n); CHECK(!fclose(f));
    lis_solver_destroy(solver); lis_vector_destroy(at); lis_vector_destroy(v); lis_vector_destroy(u);
    lis_vector_destroy(x); lis_vector_destroy(b); lis_matrix_destroy(A); lis_finalize();
    return 0;
}
