/* Application-side FEA workflows. Manufactured discrete models, not a
 * general mesh assembler, production Newton solver or time integrator. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TRY(e) do { rc=(e); if(rc) {fprintf(stderr,"%s: %lld\n",#e,(long long)rc);goto done;} } while(0)
#include "fea_rbm.h"
#include "../fea_vector_amg/fea_q1.h"
#include "lis_precon.h"
enum policy { FRESH, NUMERIC, STRUCTURAL, RECYCLE, ADAPTIVE, FIXED, BLOCK, PORTFOLIO };
enum model { THERMAL, NEWMARK, NEWTON, CONTACT, LOADS, STRUCT_NEWTON, GROUPED, ELASTIC_ADAPTIVE, ELASTIC_ROBUST, BLOCK_LOADS, AUTO_NATIVE };
struct profile {
    const char *name,*operator_name,*method,*pc,*reuse;
    enum model model;
    enum policy policy;
};
static const struct profile profiles[]={
    {"thermal-transient","K+M/dt","fgmres","jacobi","numeric",THERMAL,NUMERIC},
    {"dynamic-newmark","K+a0*M+a1*C","fgmres","jacobi","numeric",NEWMARK,NUMERIC},
    {"nonlinear-inexact","K+diag(3*u^2)","fgmres","jacobi","numeric",NEWTON,NUMERIC},
    {"contact-adaptive","active-set tangent","fgmres","jacobi","structural",CONTACT,STRUCTURAL},
    {"multi-load-recycle","fixed K","fgcrodr","jacobi","recycle",LOADS,RECYCLE},
    {"nonlinear-structural","staged spring tangent","fgmres","jacobi","structural",STRUCT_NEWTON,STRUCTURAL},
    {"elasticity-grouped","Q1 elasticity K","fgmres","grouped MFAMG","fixed",GROUPED,FIXED},
    {"elasticity-adaptive","Q1 K + variable foundation","fgmres","mfamg","adaptive",ELASTIC_ADAPTIVE,ADAPTIVE},
    {"elasticity-robust","congruence-scaled Q1 K","cg","jacobi + Ruiz","fresh",ELASTIC_ROBUST,FRESH},
    {"multi-load-block","fixed K","block PCG","jacobi","block",BLOCK_LOADS,BLOCK},
    {"fea-auto-native","row-scaled K","fgmres","Ruiz or fallback","portfolio",AUTO_NATIVE,PORTFOLIO}
};
struct session {LIS_SOLVER solver; LIS_STRUCTURAL_REUSE structural; enum policy policy; int recycle;};
struct report {LIS_INT iterations,attempts,rebuilds,action,recycle_dim,reserved,scalar_steps,precon_age,recycle_before,recycle_action; double residual,wall;};
static double norm(const double *x,LIS_INT n)
{
    double s=0;LIS_INT i;for(i=0;i<n;i++)s=hypot(s,x[i]);return s;
}
static double krow(const double *u,LIS_INT n,LIS_INT i)
{
    return 3*u[i]-(i?u[i-1]:0)-(i+1<n?u[i+1]:0);
}
static double mass(LIS_INT i){return 1+0.1*(i%5);}
static double damping(LIS_INT i){return 0.1+0.01*(i%3);}
static double gap(const double *u,LIS_INT n){return u[0]-u[n-1]-0.2;}
/* Assemble strictly sorted CSR. Contact adds an edge between the
 * nonadjacent first and last equations only while active. */
static LIS_INT matrix(LIS_INT n,int kind,const double *u,int active,LIS_MATRIX *out)
{
    LIS_MATRIX A=NULL;LIS_INT i,k=0,rc,nnz=(kind==0?3*n-2+2*active:n);
    LIS_INT *ptr=NULL,*idx=NULL;LIS_SCALAR *v=NULL;
    *out=NULL;
    TRY(lis_matrix_create(LIS_COMM_WORLD,&A));TRY(lis_matrix_set_size(A,0,n));
    TRY(lis_matrix_malloc_csr(n,nnz,&ptr,&idx,&v));
    for(i=0;i<n;i++){
        ptr[i]=k;
        if(kind==0){
            if(active&&i==n-1){idx[k]=0;v[k++]=-10;}
            if(i){idx[k]=i-1;v[k++]=-1;}
            idx[k]=i;v[k++]=3+(u?3*u[i]*u[i]:0)+((active&&(i==0||i==n-1))?10:0);
            if(i+1<n){idx[k]=i+1;v[k++]=-1;}
            if(active&&i==0){idx[k]=n-1;v[k++]=-10;}
        }else{idx[k]=i;v[k++]=kind==1?mass(i):damping(i);}
    }
    ptr[n]=k;if(k!=nnz){rc=LIS_ERR_ILL_ARG;goto done;}
    TRY(lis_matrix_set_csr(nnz,ptr,idx,v,A));ptr=NULL;idx=NULL;v=NULL;
    TRY(lis_matrix_assemble(A));A->is_sorted=LIS_TRUE;
    *out=A;A=NULL;
done:
    if(A)lis_matrix_destroy(A);
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(v)lis_free(v);
    return rc;
}
static void session_close(struct session *s)
{
    if(s->structural)lis_structural_reuse_destroy(s->structural);
    else if(s->solver)lis_solver_destroy(s->solver);
    memset(s,0,sizeof(*s));
}
static LIS_INT session_open(struct session *s,const struct profile *p,enum policy policy,LIS_INT n,int maxiter)
{
    LIS_INT rc;char options[256];
    s->policy=policy;s->recycle=p->model==LOADS;
    if(policy==STRUCTURAL){
        TRY(lis_structural_reuse_create(2,3*n,&s->structural));
        TRY(lis_structural_reuse_get_solver(s->structural,&s->solver));
    }else TRY(lis_solver_create(&s->solver));
    snprintf(options,sizeof(options),"-i %s -p %s -scale none -restart 30 -maxiter %d -tol 1e-12",p->method,p->model==GROUPED?"mfamg":p->pc,maxiter);
    TRY(lis_solver_set_option(options,s->solver));
    TRY(lis_solver_set_sequence_policy(s->solver,LIS_SEQUENCE_POLICY_AUTO));
    if(policy==NUMERIC)TRY(lis_solver_set_sequence_precon_refresh_policy(s->solver,LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC));
    if(p->model==LOADS)TRY(lis_solver_set_fgcrodr_recycle(s->solver,6,0.9,0.35));
    if(p->model==ELASTIC_ADAPTIVE){
        TRY(lis_solver_set_option("-mfamg_fine_agg_factor 3",s->solver));
        if(policy==ADAPTIVE)TRY(lis_solver_set_sequence_mfamg_adaptive(s->solver,2,80));
    }
done:
    return rc;
}
/* Independent evaluation against the current physical CSR; do not
 * trust recursive residuals or solver success alone. */
static double physical(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
{
    LIS_INT i,k;double rn=0,bn=0;
    for(i=0;i<A->n;i++){
        long double z=b->value[i];
        if(!isfinite((double)x->value[i])||!isfinite((double)b->value[i]))return HUGE_VAL;
        for(k=A->ptr[i];k<A->ptr[i+1];k++)z-=(long double)A->value[k]*x->value[A->index[k]];
        rn=hypot(rn,(double)z);bn=hypot(bn,(double)b->value[i]);
    }
    return bn>0?rn/bn:rn;
}
static LIS_INT solve(struct session *s,LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,double tol,struct report *r)
{
    LIS_INT rc,status,action=-1;LIS_REAL rel;LIS_SEQUENCE_DIAGNOSTICS d;
    char option[80];double start=lis_wtime();
    memset(r,0,sizeof(*r));r->action=-1;
    snprintf(option,sizeof(option),"-tol %.17g",tol);
    TRY(lis_solver_set_option(option,s->solver));
    if(s->policy==FRESH)TRY(lis_solver_reset_sequence(s->solver));
    if(s->recycle)TRY(lis_solver_get_fgcrodr_recycle(s->solver,&r->recycle_before,NULL,NULL,NULL));
    TRY(lis_vector_set_all(0,x));
    if(s->structural)TRY(lis_structural_reuse_solve(s->structural,A,b,x,&action,&rel));
    else TRY(lis_solve_sequence(A,b,x,s->solver));
    TRY(lis_solver_get_status(s->solver,&status));
    if(status!=LIS_SUCCESS){rc=status;goto done;}
    TRY(lis_solver_get_iter(s->solver,&r->iterations));
    TRY(lis_solver_get_sequence_diagnostics(s->solver,&d));
    r->attempts=d.attempts;r->rebuilds=d.precon_rebuilds;r->action=action;
    TRY(lis_solver_get_sequence_precon_age(s->solver,&r->precon_age));
    if(s->recycle)TRY(lis_solver_get_fgcrodr_recycle(s->solver,&r->recycle_dim,&r->recycle_action,NULL,NULL));
    r->residual=physical(A,b,x);r->wall=lis_wtime()-start;
    if(!isfinite(r->residual)||r->residual>tol*1.01){rc=LIS_MAXITER;goto done;}
done:
    return rc;
}
static void header(void)
{
    puts("profile,step,outer,nnz,action,iterations,attempts,rebuilds,recycle_dim,reserved_iterations,scalar_steps,precon_age,recycle_before,recycle_action,linear_tol,linear_residual,state_error,equilibrium,wall_s");
}
static void row(const struct profile *p,int step,int outer,LIS_MATRIX A,const struct report *r,double tol,double error,double equilibrium)
{
    printf("%s,%d,%d,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%.12g,%.12g,%.12g,%.12g,%.9g\n",
        p->name,step,outer,(long long)A->nnz,(long long)r->action,(long long)r->iterations,
        (long long)r->attempts,(long long)r->rebuilds,(long long)r->recycle_dim,
        (long long)r->reserved,(long long)r->scalar_steps,(long long)r->precon_age,
        (long long)r->recycle_before,(long long)r->recycle_action,tol,r->residual,error,equilibrium,r->wall);
}
static double exact(LIS_INT i,double t,int dynamic)
{
    double q=0.1+0.05*cos(0.13*i),v=0.2+0.1*sin(0.17*i);
    return q+v*t+(dynamic?0.5*(0.1+0.02*cos(0.19*i))*t*t:0);
}
/* A second, nonpolynomial manufactured trajectory for order studies.
 * The same discrete time integrator is exercised on refined grids. */
static void time_reference(LIS_INT i,double t,int dynamic,int refinement,double *u,double *v,double *a)
{
    if(refinement){
        double w=1.3,amp=0.1+0.03*cos(0.13*i),base=0.2+0.02*sin(0.17*i);
        *u=base+amp*sin(w*t+0.2);*v=w*amp*cos(w*t+0.2);*a=-w*w*amp*sin(w*t+0.2);
    }else{
        double acc=dynamic?0.1+0.02*cos(0.19*i):0;
        *u=exact(i,t,dynamic);*v=0.2+0.1*sin(0.17*i)+t*acc;*a=acc;
    }
}
/* Vary dt across four steps; verify the actual discrete equilibrium
 * and the analytic linear/quadratic manufactured state independently. */
static LIS_INT time_demo_impl(const struct profile *p,LIS_INT n,enum policy policy,int maxiter,int refinement,double *final_error)
{
    LIS_MATRIX terms[3]={NULL,NULL,NULL},A=NULL;
    LIS_CSR_AFFINE plan=NULL;LIS_VECTOR b=NULL,x=NULL;
    struct session s={0};struct report rep;
    double *mem=NULL,*u,*v,*a,*ref,*force,*eq,*err,t=0,dt,a0,a1,old,vel,acc,st;
    LIS_SCALAR coeff[3];LIS_INT rc,i,k;int step,dynamic=p->model==NEWMARK;
    mem=calloc((size_t)7*n,sizeof(double));if(!mem)return LIS_OUT_OF_MEMORY;
    u=mem;v=u+n;a=v+n;ref=a+n;force=ref+n;eq=force+n;err=eq+n;
    TRY(matrix(n,0,NULL,0,&terms[0]));TRY(matrix(n,1,NULL,0,&terms[1]));
    TRY(matrix(n,2,NULL,0,&terms[2]));
    for(i=0;i<n;i++)time_reference(i,0,dynamic,refinement,&u[i],&v[i],&a[i]);
    TRY(session_open(&s,p,policy,n,maxiter));if(!refinement)header();
    for(step=0;step<(refinement?refinement:4);step++){
        st=lis_wtime();dt=refinement?(step%2?1.2:0.8)/refinement:0.12+0.03*step;t+=dt;
        a0=dynamic?4/(dt*dt):1/dt;a1=dynamic?2/dt:0;
        coeff[0]=1;coeff[1]=a0;coeff[2]=a1;
        if(!step){
            TRY(lis_csr_affine_create(3,terms,coeff,3*n,&plan,&A));
            TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));
        }else TRY(lis_csr_affine_update(plan,coeff));
        for(i=0;i<n;i++)time_reference(i,t,dynamic,refinement,&ref[i],&vel,&acc);
        for(i=0;i<n;i++){
            double uref;time_reference(i,t,dynamic,refinement,&uref,&vel,&acc);
            force[i]=krow(ref,n,i)+(dynamic?mass(i)*acc+damping(i)*vel:mass(i)*vel);
            b->value[i]=force[i]+mass(i)*(a0*u[i]+(dynamic?4*v[i]/dt+a[i]:0))+
                (dynamic?damping(i)*(a1*u[i]+v[i]):0);
        }
        TRY(solve(&s,A,b,x,1e-12,&rep));rep.wall=lis_wtime()-st;
        for(i=0;i<n;i++){
            old=u[i];u[i]=x->value[i];
            if(dynamic){acc=a0*(u[i]-old)-4*v[i]/dt-a[i];v[i]+=0.5*dt*(a[i]+acc);a[i]=acc;}
            else v[i]=(u[i]-old)/dt;
            err[i]=u[i]-ref[i];
        }
        for(i=0;i<n;i++)eq[i]=krow(u,n,i)+mass(i)*(dynamic?a[i]:v[i])+
            (dynamic?damping(i)*v[i]:0)-force[i];
        double e=norm(err,n)/fmax(1,norm(ref,n)),f=norm(eq,n)/fmax(1,norm(force,n));
        if(final_error)*final_error=e;
        /* Check the integrated velocity and acceleration independently
         * of the discrete equilibrium and displacement certificate. */
        for(i=0;i<n;i++){
            double uref;time_reference(i,t,dynamic,refinement,&uref,&ref[i],&acc);
            err[i]=v[i]-ref[i];
        }
        e=fmax(e,norm(err,n)/fmax(1,norm(ref,n)));
        if(dynamic){
            for(i=0;i<n;i++){double uref;time_reference(i,t,dynamic,refinement,&uref,&vel,&ref[i]);err[i]=a[i]-ref[i];}
            e=fmax(e,norm(err,n)/fmax(1,norm(ref,n)));
        }
        if(!isfinite(e)||!isfinite(f)||e>(refinement?0.1:1e-8)||f>1e-8){rc=LIS_MAXITER;goto done;}
        if(!refinement)row(p,step,0,A,&rep,1e-12,e,f);
    }
done:
    session_close(&s);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    lis_csr_affine_destroy(plan);for(k=0;k<3;k++)if(terms[k])lis_matrix_destroy(terms[k]);
    free(mem);return rc;
}
static LIS_INT time_demo(const struct profile *p,LIS_INT n,enum policy policy,int maxiter)
{
    return time_demo_impl(p,n,policy,maxiter,0,NULL);
}
static void internal(const double *u,LIS_INT n,int contact,double *f)
{
    LIS_INT i;double g=contact==1?10*fmax(0,gap(u,n)):contact==2?10*(u[0]-u[n-1]):0;
    for(i=0;i<n;i++)f[i]=krow(u,n,i)+u[i]*u[i]*u[i];
    f[0]+=g;f[n-1]-=g;
}
static void residual(const double *u,LIS_INT n,int contact,const double *load,double *f)
{
    LIS_INT i;internal(u,n,contact,f);for(i=0;i<n;i++)f[i]-=load[i];
}
/* The nonlinear residual and tangent are evaluated from the model,
 * not manufactured as A*x. This is a small semismooth contact example
 * and safeguarded Newton example, not a general FE contact algorithm. */
static LIS_INT nonlinear_demo(const struct profile *p,LIS_INT n,enum policy policy,int maxiter)
{
    LIS_MATRIX A=NULL,previous=NULL;LIS_VECTOR b=NULL,x=NULL;
    struct session s={0};struct report rep;
    double *mem=NULL,*u,*ref,*load,*f,*trial,*tf,*err,nr,old_nr,eta,lambda,den,st,e,eq;
    LIS_INT rc,i,k;int step,it,ls,active,mode,changing=p->model!=NEWTON,contact=p->model==CONTACT;
    mem=calloc((size_t)7*n,sizeof(double));if(!mem)return LIS_OUT_OF_MEMORY;
    u=mem;ref=u+n;load=ref+n;f=load+n;trial=f+n;tf=trial+n;err=tf+n;
    TRY(session_open(&s,p,policy,n,maxiter));header();
    for(step=0;step<4;step++){
        for(i=0;i<n;i++)ref[i]=0.15+0.08*sin(0.21*i)+0.05*step;
        if(contact){ref[0]=step%2?0.8:0.1;ref[n-1]=0.1;}
        mode=contact?1:(changing&&step%2?2:0);
        internal(ref,n,mode,load);den=fmax(1,norm(load,n));
        old_nr=0;
        for(it=0;it<25;it++){
            residual(u,n,mode,load,f);nr=norm(f,n);
            if(nr/den<=1e-10)break;
            st=lis_wtime();active=mode==2||(mode==1&&gap(u,n)>0);
            if(changing||!A){
                if(A){previous=A;A=NULL;}
                TRY(matrix(n,0,u,active,&A));
                if(!b){TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));}
            }else{
                for(i=0;i<n;i++)for(k=A->ptr[i];k<A->ptr[i+1];k++)
                    if(A->index[k]==i)A->value[k]=3+3*u[i]*u[i];
                TRY(lis_matrix_mark_values_changed(A));
            }
            /* Safeguarded forcing rule inspired by inexact Newton;
             * not an implementation of PETSc's Eisenstat-Walker rule. */
            eta=changing?1e-11:(old_nr>0?fmin(0.25,fmax(1e-11,0.8*pow(nr/old_nr,1.5))):0.2);
            if(nr/den<1e-7)eta=fmin(eta,1e-4);
            for(i=0;i<n;i++)b->value[i]=-f[i];
            TRY(solve(&s,A,b,x,eta,&rep));
            if(previous){lis_matrix_destroy(previous);previous=NULL;}
            lambda=1;
            for(ls=0;ls<16;ls++,lambda*=0.5){
                for(i=0;i<n;i++)trial[i]=u[i]+lambda*x->value[i];
                residual(trial,n,mode,load,tf);
                if(norm(tf,n)<=(1-1e-4*lambda)*nr)break;
            }
            if(ls==16){rc=LIS_MAXITER;goto done;}
            memcpy(u,trial,(size_t)n*sizeof(double));old_nr=nr;
            for(i=0;i<n;i++)err[i]=u[i]-ref[i];
            e=norm(err,n)/fmax(1,norm(ref,n));eq=norm(tf,n)/den;
            rep.wall=lis_wtime()-st;
            row(p,step,it,A,&rep,eta,e,eq);
        }
        residual(u,n,mode,load,f);
        for(i=0;i<n;i++)err[i]=u[i]-ref[i];
        if(norm(f,n)/den>1e-10||norm(err,n)/fmax(1,norm(ref,n))>1e-8){rc=LIS_MAXITER;goto done;}
        fprintf(stderr,"FEA_STEP %s %d equilibrium=%.12g active=%d PASS\n",p->name,step,norm(f,n)/den,mode==2||(mode==1&&gap(u,n)>0));
    }
done:
    session_close(&s);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(A)lis_matrix_destroy(A);
    if(previous)lis_matrix_destroy(previous);
    free(mem);return rc;
}
static LIS_INT loads_demo(const struct profile *p,LIS_INT n,enum policy policy,int maxiter)
{
    LIS_MATRIX A=NULL;LIS_VECTOR b=NULL,x=NULL;struct session s={0};struct report rep;
    double *u=NULL,*err,e;LIS_INT rc,i;int step;
    u=calloc((size_t)2*n,sizeof(double));if(!u)return LIS_OUT_OF_MEMORY;err=u+n;
    TRY(matrix(n,0,NULL,0,&A));TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));
    TRY(session_open(&s,p,policy,n,maxiter));header();
    for(step=0;step<4;step++){
        for(i=0;i<n;i++)u[i]=sin(0.13*i)+0.2*cos(0.07*i)+0.04*step*sin(0.17*i);
        for(i=0;i<n;i++)b->value[i]=krow(u,n,i);
        TRY(solve(&s,A,b,x,1e-12,&rep));
        for(i=0;i<n;i++)err[i]=x->value[i]-u[i];
        e=norm(err,n)/fmax(1,norm(u,n));
        if(e>1e-8||!isfinite(e)){rc=LIS_MAXITER;goto done;}
        row(p,step,0,A,&rep,1e-12,e,rep.residual);
    }
done:
    session_close(&s);if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);if(A)lis_matrix_destroy(A);
    free(u);return rc;
}
#include "fea_advanced_elasticity.h"
#include "fea_advanced_portfolio.h"

static int integer(const char *s,int min,int max,int *v)
{
    char *end;long z;errno=0;z=strtol(s,&end,10);
    if(errno||end==s||*end||z<min||z>max)return 0;
    *v=(int)z;return 1;
}
int main(int argc,char **argv)
{
    size_t i;const struct profile *p=NULL;int n=64,maxiter=300,dim=2,side=8,j,ac=1,size_set=0,geometry_set=0;LIS_INT rc;
    enum policy policy;char *av[]={argv[0],NULL},**args=av;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 77;
    if(argc==2&&(!strcmp(argv[1],"--list")||!strcmp(argv[1],"--describe"))){
        for(i=0;i<sizeof(profiles)/sizeof(profiles[0]);i++){
            p=&profiles[i];
            if(!strcmp(argv[1],"--list"))puts(p->name);
            else printf("%s operator=%s solver=%s preconditioner=%s reuse=%s\n",p->name,p->operator_name,p->method,p->pc,p->reuse);
        }
        return 0;
    }
    if(argc<2)goto usage;
    for(i=0;i<sizeof(profiles)/sizeof(profiles[0]);i++)if(!strcmp(argv[1],profiles[i].name))p=&profiles[i];
    if(!p)goto usage;
    policy=p->policy;
    for(j=2;j<argc;j+=2){
        if(j+1>=argc)goto usage;
        if(!strcmp(argv[j],"--size")){if(!integer(argv[j+1],16,4096,&n))goto usage;size_set=1;}
        else if(!strcmp(argv[j],"--dim")){if(!integer(argv[j+1],2,3,&dim))goto usage;geometry_set=1;}
        else if(!strcmp(argv[j],"--side")){if(!integer(argv[j+1],4,20,&side))goto usage;geometry_set=1;}
        else if(!strcmp(argv[j],"--maxiter")){if(!integer(argv[j+1],1,10000,&maxiter))goto usage;}
        else if(!strcmp(argv[j],"--reuse")){
            if(!strcmp(argv[j+1],"fresh"))policy=FRESH;
            else if(!strcmp(argv[j+1],p->reuse))policy=p->policy;
            else goto usage;
        }else goto usage;
    }
    if((p->model==GROUPED||p->model==ELASTIC_ADAPTIVE||p->model==ELASTIC_ROBUST)?size_set:geometry_set)goto usage;
    if(p->model==AUTO_NATIVE&&policy!=PORTFOLIO)goto usage;
    if(lis_initialize(&ac,&args))return 2;
    if(p->model==THERMAL||p->model==NEWMARK)rc=time_demo(p,n,policy,maxiter);
    else if(p->model==NEWTON||p->model==CONTACT||p->model==STRUCT_NEWTON)rc=nonlinear_demo(p,n,policy,maxiter);
    else if(p->model==GROUPED||p->model==ELASTIC_ADAPTIVE||p->model==ELASTIC_ROBUST)
        rc=elasticity_demo(p,dim,side,policy,maxiter);
    else if(p->model==BLOCK_LOADS)rc=block_demo(p,n,policy,maxiter);
    else if(p->model==AUTO_NATIVE)rc=portfolio_demo(p,n,maxiter);
    else rc=loads_demo(p,n,policy,maxiter);
    if(lis_finalize())return 2;
    return rc==LIS_SUCCESS?0:(rc==LIS_MAXITER||rc==LIS_BREAKDOWN)?10:2;
usage:
    fprintf(stderr,"usage: %s --list|--describe|PROFILE [--size 16..4096 | --dim 2|3 --side 4..20] [--maxiter N] [--reuse fresh|PROFILE_DEFAULT]\n",argv[0]);
    return 2;
}
#else
int main(void){return 77;}
#endif
