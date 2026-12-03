/* Optional reference drivers for FEA applications.
 * Not installed API; not part of the default regression suite.
 * Redistribution follows the LIS BSD license.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif
#include "lis.h"
#include "lis_precon.h"
#include "lis_esolver.h"
#include "lis_matrix_graph.h"
#include "lis_nullspace_candidates.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <float.h>
#include <limits.h>

#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define NP 240
#define NQ 6
#define N (NP+NQ)
#define NB 2
static LIS_INT qd[NQ]={4,41,82,131,187,224};
static LIS_INT bp[NB+1]={0,2,6};
static LIS_INT phys[NP], full2phys[N], internal[N];

static void make_map(void){
    LIS_INT i,k=0;
    for(i=0;i<N;i++) {internal[i]=0;full2phys[i]=-1;}
    for(i=0;i<NQ;i++)internal[qd[i]]=1;
    for(i=0;i<N;i++)if(!internal[i]){
        phys[k]=i;full2phys[i]=k++;}
}

static LIS_INT put(LIS_MATRIX a,LIS_INT i,LIS_INT j,double v){
    return lis_matrix_set_value(LIS_INS_VALUE,i,j,(LIS_SCALAR)v,a);
}

static LIS_INT build_matrix(LIS_MATRIX *a,double diagonal_shift){
    LIS_INT i,j,k,err;
    err=lis_matrix_create(LIS_COMM_WORLD,a);if(err)return err;
    err=lis_matrix_set_size(*a,0,N);if(err)return err;
    for(i=0;i<N;i++){
        err=put(*a,i,i,5.2+diagonal_shift);if(err)return err;
    }
    /* 1-D algebraic elasticity surrogate with three contact partitions. */
    for(i=0;i<NP-1;i++){
        double w=(i==79 || i==159)?-0.32:-0.75;
        err=put(*a,phys[i],phys[i+1],w);if(err)return err;
        err=put(*a,phys[i+1],phys[i],w);if(err)return err;
    }
    /* Two independent local blocks with different sizes. */
    for(k=0;k<NB;k++)for(i=bp[k];i<bp[k+1];i++)
        for(j=bp[k];j<bp[k+1];j++)if(i!=j){
            err=put(*a,qd[i],qd[j],-0.11);if(err)return err;
        }
    for(i=0;i<NQ;i++){
        /* Coupling is symmetric, but block metadata makes no such assumption. */
        LIS_INT p=(13*i+21)%NP;
        err=put(*a,qd[i],phys[p],-0.13);if(err)return err;
        err=put(*a,phys[p],qd[i],-0.13);if(err)return err;
        err=put(*a,qd[i],phys[(p+3)%NP],-0.07);if(err)return err;
        err=put(*a,phys[(p+3)%NP],qd[i],-0.07);if(err)return err;
    }
    err=lis_matrix_set_type(*a,LIS_MATRIX_CSR);if(err)return err;
    return lis_matrix_assemble(*a);
}

/* Application-side adaptive reuse. The input/output iterate is scratch
 * until certified; the test-only fault flag corrupts the first successful
 * iterate to exercise the independently recomputed residual path. */
enum retry_reason { RETRY_NONE, RETRY_SOLVER, RETRY_RESIDUAL, RETRY_BUDGET };
static LIS_INT adaptive_mfamg_step(LIS_MATRIX a,LIS_VECTOR b,LIS_VECTOR x,
                                  LIS_VECTOR work,LIS_SOLVER solver,
                                  LIS_INT iteration_budget,
                                  int inject_bad_first,int *retried){
    LIS_INT err,status,it,attempt,last=LIS_FAILS;
    LIS_REAL bn,rn;
    *retried=RETRY_NONE;
    err=lis_vector_nrm2(b,&bn);if(err)return err;
    if(!isfinite((double)bn))return LIS_ERR_ILL_ARG;
    for(attempt=0;attempt<2;attempt++){
        int reason=RETRY_SOLVER;
        err=lis_vector_set_all((LIS_SCALAR)0,x);if(err)return err;
        err=lis_solve_sequence(a,b,x,solver);
        last=err;
        if(!err){
            err=lis_solver_get_status(solver,&status);if(err)return err;
            last=status;
            if(status==LIS_SUCCESS){
                err=lis_solver_get_iter(solver,&it);if(err)return err;
                if(!attempt && inject_bad_first){
                    err=lis_vector_set_all((LIS_SCALAR)0,x);if(err)return err;
                }
                err=lis_matvec(a,x,work);if(err)return err;
                err=lis_vector_axpy((LIS_SCALAR)-1,b,work);if(err)return err;
                err=lis_vector_nrm2(work,&rn);if(err)return err;
                if(!isfinite((double)rn) || rn>1e-8*(bn>0?bn:1)){
                    reason=RETRY_RESIDUAL;last=LIS_FAILS;
                }else if(!attempt && it>iteration_budget){
                    reason=RETRY_BUDGET;last=LIS_FAILS;
                }else return LIS_SUCCESS;
            }
        }
        if(attempt)return last;
        err=lis_solver_reset_sequence(solver);if(err)return err;
        *retried=reason;
    }
    return last;
}
/* Small connected spring chain: isolate reuse from the separate
 * experimental sparse-terminal policy. The 246-row mixed-block fixture
 * remains in the deflation and block-CG examples. */
static LIS_INT build_adaptive_matrix(LIS_MATRIX *a){
    LIS_INT i,err;
    err=lis_matrix_create(LIS_COMM_WORLD,a);if(err)return err;
    err=lis_matrix_set_size(*a,0,32);if(err)return err;
    for(i=0;i<32;i++){
        err=put(*a,i,i,2.0);if(err)return err;
        if(i>0){err=put(*a,i,i-1,-1.0);if(err)return err;}
        if(i<31){err=put(*a,i,i+1,-1.0);if(err)return err;}
    }
    err=lis_matrix_set_type(*a,LIS_MATRIX_CSR);if(err)return err;
    return lis_matrix_assemble(*a);
}

static int check_adaptive_mfamg_reference(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL,work=NULL,z=NULL;
    LIS_SOLVER solver=NULL;
    LIS_INT i,k,step,age;
    const LIS_INT expected_age[]={0,1,2,0};
    int retried=RETRY_NONE,failed=1;
    char options[]="-i fgmres -p mfamg -scale none -print none "
                   "-maxiter 150 -restart 30 -tol 1e-10";
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(build_adaptive_matrix(&a) ||
       lis_vector_duplicate(a,&b) || lis_vector_duplicate(a,&x) ||
       lis_vector_duplicate(a,&truth) || lis_vector_duplicate(a,&work) ||
       lis_vector_duplicate(a,&z) || lis_solver_create(&solver) ||
       lis_vector_set_all((LIS_SCALAR)1,z) ||
       lis_solver_set_option(options,solver) ||
       lis_solver_set_amg_coarse_basis(solver,1,&z) ||
       lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_MANUAL) ||
       lis_solver_set_sequence_precon_max_age(solver,2))goto done;
    for(step=0;step<4;step++){
        if(step){
            /* Internal CSR test fixture: mark the edit explicitly. */
            for(i=0;i<a->n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)a->value[k]+=(LIS_SCALAR)0.03;
            if(lis_matrix_mark_values_changed(a))goto done;
        }
        for(i=0;i<a->n;i++)truth->value[i]=(LIS_SCALAR)(1.0+sin(0.13*i+step));
        if(lis_matvec(a,truth,b) ||
           adaptive_mfamg_step(a,b,x,work,solver,150,0,&retried) ||
           retried!=RETRY_NONE ||
           lis_solver_get_sequence_precon_age(solver,&age) ||
           age!=expected_age[step]){
            fprintf(stderr,"Adaptive MFAMG step %d: retry=%d (expected age %d)\n",
                    (int)step,retried,(int)expected_age[step]);
            goto done;
        }
        printf("Adaptive MFAMG step %d: age=%d retry=%d\n",(int)step,(int)age,retried);
    }
    /* Force the iteration-budget path, then separately corrupt a first
     * iterate to force the true-residual rejection path. */
    if(adaptive_mfamg_step(a,b,x,work,solver,0,0,&retried) ||
       retried!=RETRY_BUDGET ||
       lis_solver_get_sequence_precon_age(solver,&age) || age!=0)goto done;
    if(adaptive_mfamg_step(a,b,x,work,solver,150,1,&retried) ||
       retried!=RETRY_RESIDUAL ||
       lis_solver_get_sequence_precon_age(solver,&age) || age!=0)goto done;
    puts("Adaptive MFAMG sequence reference: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"Adaptive MFAMG sequence reference: FAIL\n");
    if(solver)lis_solver_destroy(solver);
    if(z)lis_vector_destroy(z);
    if(work)lis_vector_destroy(work);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(a)lis_matrix_destroy(a);
    return failed;
}

/* Balanced rank-one SPD coarse correction:
 * Q = z (z^T A z)^{-1} z^T,
 * B = (I-Q A) D^{-1} (I-A Q) + Q.
 * The application supplies z; a nonpositive coarse energy is rejected.
 * This is distinct from the existing flexible near-nullspace correction:
 * B is symmetric positive definite for SPD A,D and suitable for CG.
 * Work arrays are owned by the caller; no mutation of A or z. */
static LIS_INT balanced_deflation(LIS_MATRIX a,LIS_VECTOR z,LIS_VECTOR az,
                                 LIS_VECTOR dinv,LIS_VECTOR b,LIS_VECTOR x){
    LIS_INT i,err;
    LIS_SCALAR e,alpha,beta;
    err=lis_vector_dot(z,az,&e);if(err)return err;
    if(!isfinite((double)e) || !(e>0))return LIS_ERR_ILL_ARG;
    err=lis_vector_dot(z,b,&alpha);if(err)return err;
    alpha/=e;
    for(i=0;i<a->n;i++){
        if(!(dinv->value[i]>0) || !isfinite((double)dinv->value[i]))
            return LIS_ERR_ILL_ARG;
        x->value[i]=dinv->value[i]*(b->value[i]-alpha*az->value[i]);
    }
    err=lis_vector_dot(az,x,&beta);if(err)return err;
    beta/=e;
    for(i=0;i<a->n;i++){
        x->value[i]+=(alpha-beta)*z->value[i];
        if(!isfinite((double)x->value[i]))return LIS_FAILS;
    }
    return LIS_SUCCESS;
}
static int check_balanced_deflation(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR z=NULL,az=NULL,d=NULL,b=NULL,c=NULL,x=NULL,y=NULL;
    LIS_INT i,k,step;
    LIS_SCALAR lhs,rhs,energy;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(build_matrix(&a,0.0) ||
       lis_vector_duplicate(a,&z) || lis_vector_duplicate(a,&az) ||
       lis_vector_duplicate(a,&d) || lis_vector_duplicate(a,&b) ||
       lis_vector_duplicate(a,&c) || lis_vector_duplicate(a,&x) ||
       lis_vector_duplicate(a,&y))goto done;
    for(i=0;i<a->n;i++){
        z->value[i]=(LIS_SCALAR)(1.0+0.1*sin(i));
        b->value[i]=(LIS_SCALAR)cos(0.13*i);
        c->value[i]=(LIS_SCALAR)sin(0.17*i);
    }
    for(step=0;step<2;step++){
        if(step){
            for(i=0;i<a->n;i++)for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)a->value[k]+=(LIS_SCALAR)0.4;
            if(lis_matrix_mark_values_changed(a))goto done;
        }
        for(i=0;i<a->n;i++){
            double diag=0;
            for(k=a->ptr[i];k<a->ptr[i+1];k++)
                if(a->index[k]==i)diag+=(double)a->value[k];
            if(!(diag>0))goto done;
            d->value[i]=(LIS_SCALAR)(1.0/diag);
        }
        if(lis_matvec(a,z,az) ||
           balanced_deflation(a,z,az,d,az,x))goto done;
        for(i=0;i<a->n;i++)
            if(fabs((double)(x->value[i]-z->value[i]))>1e-10)goto done;
        if(balanced_deflation(a,z,az,d,b,x) ||
           balanced_deflation(a,z,az,d,c,y) ||
           lis_vector_dot(b,y,&lhs) || lis_vector_dot(c,x,&rhs) ||
           lis_vector_dot(b,x,&energy))goto done;
        if(!isfinite((double)lhs) || !isfinite((double)rhs) ||
           fabs((double)(lhs-rhs))>1e-10*(1+fabs((double)lhs)) ||
           !isfinite((double)energy) || !(energy>0))goto done;
    }
    if(lis_vector_set_all((LIS_SCALAR)0,az) ||
       balanced_deflation(a,z,az,d,b,x)!=LIS_ERR_ILL_ARG)goto done;
    puts("Balanced deflation reference: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"Balanced deflation reference: FAIL\n");
    if(y)lis_vector_destroy(y);
    if(x)lis_vector_destroy(x);
    if(c)lis_vector_destroy(c);
    if(b)lis_vector_destroy(b);
    if(d)lis_vector_destroy(d);
    if(az)lis_vector_destroy(az);
    if(z)lis_vector_destroy(z);
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Solve a symmetric positive 2x2 Gram system for two right-hand sides.
 * Reject rank loss rather than divide by a nearly zero pivot. */
static int block2_solve(const double h[4],const double g[4],double t[4]){
    double scale=fmax(fabs(h[0]),fabs(h[3])),a,b,d,p;
    int j;
    if(!(scale>0) || !isfinite(scale))return 1;
    a=h[0]/scale;b=0.5*(h[1]/scale+h[2]/scale);d=h[3]/scale;
    if(!(a>64*DBL_EPSILON))return 1;
    p=d-b*(b/a);
    if(!(p>64*DBL_EPSILON) || !isfinite(p))return 1;
    for(j=0;j<2;j++){
        t[2+j]=(g[2+j]/scale-(b/a)*(g[j]/scale))/p;
        t[j]=(g[j]/scale-b*t[2+j])/a;
        if(!isfinite(t[j]) || !isfinite(t[2+j]))return 1;
    }
    return 0;
}
static LIS_INT block2_gram(LIS_VECTOR a[2],LIS_VECTOR b[2],double g[4]){
    LIS_INT i,j,err;
    LIS_SCALAR v;
    for(i=0;i<2;i++)for(j=0;j<2;j++){
        err=lis_vector_dot(a[i],b[j],&v);if(err)return err;
        g[2*i+j]=(double)v;
        if(!isfinite(g[2*i+j]))return LIS_FAILS;
    }
    return LIS_SUCCESS;
}
/* Two-RHS unpreconditioned block CG reference for SPD systems. Rank loss
 * (including dependent RHS or one early converged column) falls back to
 * independent native CG solves. Success requires true residual checks. */
static LIS_INT block2_cg(LIS_MATRIX a,LIS_VECTOR b[2],LIS_VECTOR x[2],
                         LIS_INT limit,double tol,int *fallback,LIS_INT *block_steps){
    LIS_VECTOR r[2]={NULL,NULL},p[2]={NULL,NULL},q[2]={NULL,NULL};
    LIS_SOLVER scalar=NULL;
    LIS_INT i,j,k,step,err=LIS_SUCCESS,status;
    double g[4],next[4],h[4],alpha[4],beta[4],v0,v1;
    LIS_REAL bn[2],rn;
    *fallback=0;*block_steps=0;
    if(limit<=0 || limit>INT_MAX/2 || !isfinite(tol) || tol<=0)return LIS_ERR_ILL_ARG;
    for(j=0;j<2;j++){
        if((err=lis_vector_duplicate(a,&r[j])) ||
           (err=lis_vector_duplicate(a,&p[j])) ||
           (err=lis_vector_duplicate(a,&q[j])) ||
           (err=lis_vector_set_all((LIS_SCALAR)0,x[j])) ||
           (err=lis_vector_copy(b[j],r[j])) ||
           (err=lis_vector_copy(r[j],p[j])) ||
           (err=lis_vector_nrm2(b[j],&bn[j])))goto done;
    }
    if(!isfinite((double)bn[0]) || !isfinite((double)bn[1])){err=LIS_ERR_ILL_ARG;goto done;}
    if((err=block2_gram(r,r,g)))goto done;
    for(step=0;step<limit;step++){
        if(sqrt(fmax(0,g[0]))<=tol*(bn[0]>0?bn[0]:1) &&
           sqrt(fmax(0,g[3]))<=tol*(bn[1]>0?bn[1]:1))break;
        if((err=lis_matvec_block(a,2,p,q)) ||
           (err=block2_gram(p,q,h)))goto done;
        if(block2_solve(h,g,alpha)){*fallback=1;break;}
        ++*block_steps;
        for(i=0;i<a->n;i++)for(j=0;j<2;j++){
            x[j]->value[i]+=p[0]->value[i]*alpha[j]+p[1]->value[i]*alpha[2+j];
            r[j]->value[i]-=q[0]->value[i]*alpha[j]+q[1]->value[i]*alpha[2+j];
        }
        if((err=block2_gram(r,r,next)))goto done;
        if(sqrt(fmax(0,next[0]))<=tol*(bn[0]>0?bn[0]:1) &&
           sqrt(fmax(0,next[3]))<=tol*(bn[1]>0?bn[1]:1))break;
        if(block2_solve(g,next,beta)){*fallback=1;break;}
        for(i=0;i<a->n;i++){
            v0=(double)p[0]->value[i];v1=(double)p[1]->value[i];
            p[0]->value[i]=r[0]->value[i]+v0*beta[0]+v1*beta[2];
            p[1]->value[i]=r[1]->value[i]+v0*beta[1]+v1*beta[3];
        }
        memcpy(g,next,sizeof(g));
    }
    /* Always certify against the original matrix before success. */
    for(j=0;j<2;j++){
        if((err=lis_matvec(a,x[j],q[j])) ||
           (err=lis_vector_axpy((LIS_SCALAR)-1,b[j],q[j])) ||
           (err=lis_vector_nrm2(q[j],&rn)))goto done;
        if(!isfinite((double)rn) || rn>tol*(bn[j]>0?bn[j]:1))*fallback=1;
    }
    if(*fallback){
        char opts[128];
        if(snprintf(opts,sizeof(opts),"-i cg -p none -scale none -print none "
           "-maxiter %d -tol %.17g",(int)(2*limit),tol)>=(int)sizeof(opts)){
            err=LIS_ERR_ILL_ARG;goto done;
        }
        if((err=lis_solver_create(&scalar)) ||
           (err=lis_solver_set_option(opts,scalar)))goto done;
        for(k=0;k<2;k++){
            if((err=lis_vector_set_all((LIS_SCALAR)0,x[k])) ||
               (err=lis_solve(a,b[k],x[k],scalar)) ||
               (err=lis_solver_get_status(scalar,&status)))goto done;
            if(status!=LIS_SUCCESS){err=LIS_FAILS;goto done;}
        }
    }
    for(j=0;j<2;j++){
        if((err=lis_matvec(a,x[j],q[j])) ||
           (err=lis_vector_axpy((LIS_SCALAR)-1,b[j],q[j])) ||
           (err=lis_vector_nrm2(q[j],&rn)))goto done;
        if(!isfinite((double)rn) || rn>2*tol*(bn[j]>0?bn[j]:1)){
            err=LIS_FAILS;goto done;
        }
    }
done:
    if(scalar)lis_solver_destroy(scalar);
    for(j=0;j<2;j++){
        if(q[j])lis_vector_destroy(q[j]);
        if(p[j])lis_vector_destroy(p[j]);
        if(r[j])lis_vector_destroy(r[j]);
    }
    return err;
}
static int check_block2_cg(void){
    LIS_MATRIX a=NULL;
    LIS_VECTOR b[2]={NULL,NULL},x[2]={NULL,NULL},truth[2]={NULL,NULL};
    LIS_INT i,j,trial,block_steps;
    int fallback,failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(build_matrix(&a,0.0))goto done;
    for(j=0;j<2;j++)
        if(lis_vector_duplicate(a,&b[j]) || lis_vector_duplicate(a,&x[j]) ||
           lis_vector_duplicate(a,&truth[j]))goto done;
    for(trial=0;trial<2;trial++){
        for(i=0;i<a->n;i++){
            truth[0]->value[i]=(LIS_SCALAR)sin(0.13*i+0.1);
            truth[1]->value[i]=trial?2*truth[0]->value[i]:
                (LIS_SCALAR)cos(0.17*i);
        }
        if(lis_matvec_block(a,2,truth,b) ||
           block2_cg(a,b,x,100,1e-10,&fallback,&block_steps) ||
           (trial ? (!fallback || block_steps!=0) : block_steps==0))goto done;
        for(j=0;j<2;j++)for(i=0;i<a->n;i++)
            if(!isfinite((double)x[j]->value[i]) ||
               fabs((double)(x[j]->value[i]-truth[j]->value[i]))>1e-8)goto done;
    }
    puts("Two-RHS block CG reference and dependent RHS fallback: PASS");
    failed=0;
done:
    if(failed)fprintf(stderr,"Two-RHS block CG reference: FAIL\n");
    for(j=0;j<2;j++){
        if(truth[j])lis_vector_destroy(truth[j]);
        if(x[j])lis_vector_destroy(x[j]);
        if(b[j])lis_vector_destroy(b[j]);
    }
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Single-vector locally optimal preconditioned CG (LOBPCG block size 1),
 * standard symmetric eigenproblem only. The projected solve is LIS's
 * existing dense symmetric helper; MFAMG is the fixed preconditioner.
 * This is a reference driver, not a new public eigensolver or generalized
 * mass-metric/block implementation. */
static LIS_INT lopcg_orthogonalize(LIS_VECTOR v,LIS_VECTOR q[3],LIS_INT n){
    LIS_INT i,pass,err;
    LIS_SCALAR dot;
    LIS_REAL norm,original;
    err=lis_vector_nrm2(v,&original);if(err)return err;
    if(!isfinite((double)original) || !(original>0))return LIS_BREAKDOWN;
    for(pass=0;pass<2;pass++)for(i=0;i<n;i++){
        err=lis_vector_dot(q[i],v,&dot);if(err)return err;
        err=lis_vector_axpy(-dot,q[i],v);if(err)return err;
    }
    err=lis_vector_nrm2(v,&norm);if(err)return err;
    if(!isfinite((double)norm) || norm<=1e-12*original)return LIS_BREAKDOWN;
    return lis_vector_scale((LIS_SCALAR)(1.0/norm),v);
}
static int check_lopcg_mfamg(void){
    enum { NN=32 };
    LIS_MATRIX a=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON pc=NULL;
    LIS_VECTOR q[3]={NULL,NULL,NULL},aq[3]={NULL,NULL,NULL},r=NULL,z=NULL;
    LIS_INT i,j,k,m,step,err,nsweep,best;
    LIS_SCALAR lambda,dot,projected[9],eval[3],coeff[9];
    LIS_REAL rn,projected_error;
    double expected=2.0-2.0*cos(acos(-1.0)/(NN+1));
    int failed=1,have_p=0;
    char options[]="-i fgmres -p mfamg -scale none -print none";
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,NN))goto done;
    for(i=0;i<NN;i++){
        if(put(a,i,i,2.0))goto done;
        if(i>0 && put(a,i,i-1,-1.0))goto done;
        if(i+1<NN && put(a,i,i+1,-1.0))goto done;
    }
    if(lis_matrix_set_type(a,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(a) || lis_solver_create(&solver) ||
       lis_solver_set_option(options,solver) ||
       lis_solver_set_matrix(a,solver) ||
       lis_vector_duplicate(a,&r) || lis_vector_duplicate(a,&z))goto done;
    for(i=0;i<3;i++)
        if(lis_vector_duplicate(a,&q[i]) || lis_vector_duplicate(a,&aq[i]))goto done;
    if(lis_vector_set_all((LIS_SCALAR)1,z) ||
       lis_solver_set_amg_coarse_basis(solver,1,&z) ||
       lis_solver_set_matrix(a,solver))goto done;
    /* The basis setter resets borrowed solve references. */
    solver->precision=LIS_PRECISION_DOUBLE;
    err=lis_precon_create(solver,&pc);if(err){pc=NULL;goto done;}
    solver->precon=pc;
    for(i=0;i<NN;i++)q[0]->value[i]=(LIS_SCALAR)(1.0+0.1*sin(i+0.3));
    if(lopcg_orthogonalize(q[0],q,0))goto done;
    for(step=0;step<150;step++){
        if(lis_matvec(a,q[0],aq[0]) ||
           lis_vector_dot(q[0],aq[0],&lambda) ||
           lis_vector_copy(aq[0],r) ||
           lis_vector_axpy(-lambda,q[0],r) ||
           lis_vector_nrm2(r,&rn))goto done;
        if(!isfinite((double)lambda) || !isfinite((double)rn))goto done;
        if(rn<=1e-9){
            if(fabs((double)lambda-expected)>1e-8)goto done;
            printf("LOPCG + MFAMG: PASS, lambda %.12g residual %.3e steps %d\n",
                   (double)lambda,(double)rn,(int)step);
            failed=0;goto done;
        }
        if(lis_psolve(solver,r,q[1]) || lopcg_orthogonalize(q[1],q,1))goto done;
        m=2;
        if(have_p){
            err=lopcg_orthogonalize(q[2],q,2);
            if(!err)m=3;
            else if(err!=LIS_BREAKDOWN)goto done;
        }
        for(i=1;i<m;i++)if(lis_matvec(a,q[i],aq[i]))goto done;
        for(i=0;i<m;i++)for(j=i;j<m;j++){
            if(lis_vector_dot(q[i],aq[j],&dot))goto done;
            projected[i*m+j]=projected[j*m+i]=dot;
        }
        nsweep=0;projected_error=0;
        if(lis_eigen_projected_solve(m,projected,eval,coeff,&nsweep,
                                     &projected_error))goto done;
        best=0;
        for(i=0;i<m;i++){
            if(!isfinite((double)eval[i]))goto done;
            if(eval[i]<eval[best])best=i;
        }
        for(i=0;i<NN;i++){
            dot=0;
            for(k=1;k<m;k++)dot+=coeff[k*m+best]*q[k]->value[i];
            q[0]->value[i]=coeff[best]*q[0]->value[i]+dot;
            q[2]->value[i]=dot;
        }
        have_p=1;
        if(lopcg_orthogonalize(q[0],q,0))goto done;
    }
done:
    if(failed)fprintf(stderr,"LOPCG + MFAMG reference: FAIL\n");
    if(solver)solver->precon=NULL;
    if(pc)lis_precon_destroy(pc);
    if(solver)lis_solver_destroy(solver);
    for(i=0;i<3;i++){
        if(aq[i])lis_vector_destroy(aq[i]);
        if(q[i])lis_vector_destroy(q[i]);
    }
    if(z)lis_vector_destroy(z);
    if(r)lis_vector_destroy(r);
    if(a)lis_matrix_destroy(a);
    return failed;
}


/* Algebraic diagnostic example. The application supplies a candidate
 * (here scalar translation), not an inferred rigid-body basis. A component
 * count or zero diagonal is not a rank estimate. Exact modes are certified
 * with A*q, and a zero row is reported independently. */
static int check_fea_singularity_diagnostics(void){
    enum { NN=5 };
    LIS_MATRIX a=NULL;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR z=NULL,q=NULL,aq=NULL;
    LIS_INT labels[NN],components,i,k,dim,zero_rows=0;
    LIS_COMPONENT_NULLSPACE_DIAGNOSTICS diag;
    LIS_REAL norm;
    double row_sum,max_row=0.0;
    int failed=1;
    if(sizeof(LIS_SCALAR)!=sizeof(double))return 0;
    if(lis_matrix_create(LIS_COMM_WORLD,&a) ||
       lis_matrix_set_size(a,0,NN))goto done;
    /* A free spring, an anchored spring and an isolated DOF. */
    if(put(a,0,0,1.0) || put(a,0,1,-1.0) ||
       put(a,1,0,-1.0) || put(a,1,1,1.0) ||
       put(a,2,2,2.0) || put(a,2,3,-1.0) ||
       put(a,3,2,-1.0) || put(a,3,3,1.0) ||
       put(a,4,4,0.0) ||
       lis_matrix_set_type(a,LIS_MATRIX_CSR) ||
       lis_matrix_assemble(a))goto done;
    for(i=0;i<NN;i++){
        row_sum=0;
        for(k=a->ptr[i];k<a->ptr[i+1];k++){
            if(!isfinite((double)a->value[k]))goto done;
            row_sum+=fabs((double)a->value[k]);
        }
        if(row_sum==0.0){
            printf("FEA diagnostic: zero algebraic row %d\n",(int)i);
            zero_rows++;
            if(i!=4)goto done;
        }
        max_row=fmax(max_row,row_sum);
    }
    if(zero_rows!=1 || !(max_row>0) ||
       lis_matrix_connected_components(a,(LIS_REAL)0,labels,&components) ||
       components!=3 || labels[0]!=labels[1] || labels[2]!=labels[3] ||
       labels[0]==labels[2] || labels[4]==labels[0] || labels[4]==labels[2])
        goto done;
    if(lis_solver_create(&solver) || lis_vector_duplicate(a,&z) ||
       lis_vector_duplicate(a,&q) || lis_vector_duplicate(a,&aq) ||
       lis_vector_set_all((LIS_SCALAR)1,z) ||
       lis_solver_classify_component_nullspace_candidates(a,solver,1,&z,
          (LIS_REAL)0,(LIS_REAL)max_row,(LIS_REAL)1e-12,(LIS_REAL)1e-8,
          LIS_NULLSPACE_CANDIDATE_BIND_LEFT,&diag) ||
       diag.component_count!=3 || diag.localized_candidate_count!=3 ||
       diag.classifier.exact_count!=2 ||
       lis_solver_get_nullspace_dim(solver,&dim) || dim!=2)goto done;
    for(i=0;i<dim;i++){
        if(lis_solver_copy_nullspace_vector(solver,i,q) ||
           lis_matvec(a,q,aq) || lis_vector_nrm2(aq,&norm) ||
           !isfinite((double)norm) || norm>1e-11)goto done;
    }
    printf("FEA diagnostics: %d components, %d zero row, %d certified candidate modes\n",
           (int)components,zero_rows,(int)dim);
    failed=0;
done:
    if(failed)fprintf(stderr,"FEA singularity diagnostics: FAIL\n");
    if(solver)lis_solver_destroy(solver);
    if(aq)lis_vector_destroy(aq);
    if(q)lis_vector_destroy(q);
    if(z)lis_vector_destroy(z);
    if(a)lis_matrix_destroy(a);
    return failed;
}

#endif
int main(int argc,char **argv){
    int failed=0;
    if(lis_initialize(&argc,&argv))return 1;
#if defined(USE_MPI) || defined(USE_COMPLEX) || defined(_COMPLEX)
    puts("FEA iterative reference: SKIP (MPI / complex)");
    failed=77;
#else
    if(sizeof(LIS_SCALAR)!=sizeof(double)){
        puts("FEA iterative reference: SKIP (non-double scalar)");
        failed=77;
    }else{
        make_map();
        failed|=check_adaptive_mfamg_reference();
        failed|=check_balanced_deflation();
        failed|=check_block2_cg();
        failed|=check_lopcg_mfamg();
        failed|=check_fea_singularity_diagnostics();
    }
#endif
    lis_finalize();
    return failed;
}
