/* Independent application-side multiphysics workflows. Small discrete
 * fixtures, explicit field maps, no inference of physical fields. */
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
#include "../fea_vector_amg/fea_q1.h"
#define TRY(e) do{rc=(e);if(rc){fprintf(stderr,"%s: %lld\n",#e,(long long)rc);goto done;}}while(0)
enum model{THERMO,INCOMP,MIXED,CONTACT,HARMONIC,MODAL,BUCKLING,ADJOINT};
struct profile{const char *name,*variant,*alternative;enum model model;};
static const struct profile profiles[]={
    {"thermomechanical-block","split","monolithic",THERMO},
    {"incompressible-elasticity","dense","lower",INCOMP},
    {"mixed-pressure-displacement","lower","dense",MIXED},
    {"contact-kkt","dense","lower",CONTACT},
    {"harmonic-real","ilutp","numeric",HARMONIC},
    {"modal-shift-invert","retained","fresh",MODAL},
    {"buckling-inner","fresh","",BUCKLING},
    {"sensitivity-adjoint","fresh","",ADJOINT}
};
struct config{const struct profile *p;const char *variant;int n,side,maxiter;};
struct report{long long iterations,solves;double linear;};
struct linear{LIS_SOLVER s;LIS_VECTOR b,x;LIS_MATRIX A;};
typedef int (*row_fn)(int,LIS_INT *,LIS_SCALAR *,void *);
static double norm(const double *x,int n){double z=0;int i;for(i=0;i<n;i++)z=hypot(z,x[i]);return z;}
static double error(const double *x,const double *ref,int n){
    double d=0;int i;for(i=0;i<n;i++)d=hypot(d,x[i]-ref[i]);return d/fmax(1,norm(ref,n));
}
static double dot(const double *x,const double *y,int n){long double z=0;int i;for(i=0;i<n;i++)z+=(long double)x[i]*y[i];return (double)z;}
static void action(LIS_MATRIX A,const double *x,double *b){
    int i,k;for(i=0;i<A->n;i++){long double z=0;for(k=A->ptr[i];k<A->ptr[i+1];k++)z+=(long double)A->value[k]*x[A->index[k]];b[i]=(double)z;}
}
static double residual(LIS_MATRIX A,const double *b,const double *x){
    int i,k;double rn=0,bn=norm(b,A->n);
    for(i=0;i<A->n;i++){
        long double z=b[i];for(k=A->ptr[i];k<A->ptr[i+1];k++)z-=(long double)A->value[k]*x[A->index[k]];
        rn=hypot(rn,(double)z);
    }
    return bn>0?rn/bn:rn;
}
static LIS_INT make(int n,int cap,row_fn fn,void *ctx,LIS_MATRIX *out){
    LIS_MATRIX A=NULL;LIS_INT rc,*ptr=NULL,*idx=NULL,*cols=NULL;
    LIS_SCALAR *v=NULL,*values=NULL;int i,j,k=0,len;
    *out=NULL;
    TRY(lis_matrix_create(LIS_COMM_WORLD,&A));TRY(lis_matrix_set_size(A,0,n));
    TRY(lis_matrix_malloc_csr(n,cap,&ptr,&idx,&v));
    cols=malloc((size_t)n*sizeof(*cols));values=malloc((size_t)n*sizeof(*values));
    if(!cols||!values){rc=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<n;i++){
        ptr[i]=k;len=fn(i,cols,values,ctx);
        if(len<0||len>n||len>cap-k){rc=LIS_ERR_ILL_ARG;goto done;}
        for(j=0;j<len;j++){
            if(cols[j]<0||cols[j]>=n||(j&&cols[j-1]>=cols[j])||!isfinite((double)values[j])){
                rc=LIS_ERR_ILL_ARG;goto done;
            }
            idx[k]=cols[j];v[k++]=values[j];
        }
    }
    ptr[n]=k;TRY(lis_matrix_set_csr(k,ptr,idx,v,A));ptr=NULL;idx=NULL;v=NULL;
    TRY(lis_matrix_assemble(A));A->is_sorted=LIS_TRUE;*out=A;A=NULL;
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(v)lis_free(v);
    if(A)lis_matrix_destroy(A);
    free(cols);free(values);return rc;
}
struct chain_ctx{int n,scaled;double diag,lower,upper,parameter;};
static double scale(int i){return 1+0.05*(i%5);}
static double deriv(int i){return 0.3+0.02*(i%7);}
static int chain_row(int i,LIS_INT *j,LIS_SCALAR *v,void *arg){
    struct chain_ctx *c=arg;int k=0,t;double d=c->scaled?scale(i):1;
    if(i&&c->lower!=0){j[k]=i-1;v[k++]=c->lower*d*(c->scaled?scale(i-1):1);}
    j[k]=i;v[k++]=(c->diag+c->parameter*deriv(i))*d*d;
    if(i+1<c->n&&c->upper!=0){j[k]=i+1;v[k++]=c->upper*d*(c->scaled?scale(i+1):1);}
    /* d, lower and upper are explicit model coefficients. */
    t=k;return t;
}
static LIS_INT chain(int n,int scaled,double diag,double lower,double upper,double parameter,LIS_MATRIX *A){
    struct chain_ctx c={n,scaled,diag,lower,upper,parameter};
    return make(n,3*n,chain_row,&c,A);
}
static double chain_action(const double *x,int i,int n,double diag,double lo,double hi,int scaled){
    double d=scaled?scale(i):1;
    return d*(diag*d*x[i]+(i?lo*(scaled?scale(i-1):1)*x[i-1]:0)+
        (i+1<n?hi*(scaled?scale(i+1):1)*x[i+1]:0));
}
static void lin_close(struct linear *l){
    if(l->s)lis_solver_destroy(l->s);
    if(l->x)lis_vector_destroy(l->x);
    if(l->b)lis_vector_destroy(l->b);
    memset(l,0,sizeof(*l));
}
static LIS_INT lin_open(struct linear *l,LIS_MATRIX A,const char *opts,int maxiter,int numeric,int one_thread){
    LIS_INT rc;char options[256];l->A=A;
    TRY(lis_vector_duplicate(A,&l->b));TRY(lis_vector_duplicate(A,&l->x));
    TRY(lis_solver_create(&l->s));
    snprintf(options,sizeof(options),"%s -scale none -restart 30 -maxiter %d -tol 1e-12",opts,maxiter);
    TRY(lis_solver_set_option(options,l->s));
    TRY(lis_solver_set_sequence_policy(l->s,LIS_SEQUENCE_POLICY_AUTO));
    if(numeric)TRY(lis_solver_set_sequence_precon_refresh_policy(l->s,LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC));
    if(one_thread)TRY(lis_solver_set_num_threads(l->s,1));
done:
    return rc;
}
static LIS_INT lin_solve(struct linear *l,const double *b,double *x,int fresh,struct report *rep){
    LIS_INT rc,status,it;int i;double rr;
    if(fresh)TRY(lis_solver_reset_sequence(l->s));
    for(i=0;i<l->A->n;i++)l->b->value[i]=b[i];
    TRY(lis_vector_set_all(0,l->x));
    TRY(lis_solve_sequence(l->A,l->b,l->x,l->s));
    TRY(lis_solver_get_status(l->s,&status));if(status!=LIS_SUCCESS){rc=status;goto done;}
    TRY(lis_solver_get_iter(l->s,&it));rep->iterations+=it;rep->solves++;
    for(i=0;i<l->A->n;i++){x[i]=l->x->value[i];if(!isfinite(x[i])){rc=LIS_BREAKDOWN;goto done;}}
    rr=residual(l->A,b,x);
    if(!isfinite(rr)||rr>1e-9){rc=LIS_MAXITER;goto done;}
    rep->linear=fmax(rep->linear,rr);
done:
    return rc;
}
static LIS_INT once(LIS_MATRIX A,const double *b,double *x,const char *opts,int maxiter,struct report *rep){
    struct linear l={0};LIS_INT rc;
    TRY(lin_open(&l,A,opts,maxiter,0,0));TRY(lin_solve(&l,b,x,1,rep));
done:
    lin_close(&l);return rc;
}
static void header(void){
    puts("profile,variant,step,n,nnz,iterations,linear_solves,linear_residual,state_error,equilibrium,field0_residual,field1_residual,quantity,reference,active_constraints,outer_iterations,wall_s");
}
static LIS_INT emit(const struct config *c,int step,int n,int nnz,const struct report *r,
                   double e,double eq,double f0,double f1,double q,double ref,int active,int outer,double wall){
    if(!isfinite(e)||!isfinite(eq)||!isfinite(f0)||!isfinite(f1)||!isfinite(q)||!isfinite(ref)||
       e>1e-7||eq>1e-8||f0>1e-8||f1>1e-8||!isfinite(r->linear)||r->linear>1e-9)return LIS_MAXITER;
    printf("%s,%s,%d,%d,%d,%lld,%lld,%.12g,%.12g,%.12g,%.12g,%.12g,%.17g,%.17g,%d,%d,%.9g\n",
        c->p->name,c->variant,step,n,nnz,r->iterations,r->solves,r->linear,e,eq,f0,f1,q,ref,active,outer,wall);
    return LIS_SUCCESS;
}
#include "fea_multiphysics_blocks.h"
#include "fea_multiphysics_spectral.h"
static int integer(const char *s,int lo,int hi,int *out){
    char *end;long v;errno=0;v=strtol(s,&end,10);if(errno||end==s||*end||v<lo||v>hi)return 0;*out=(int)v;return 1;
}
int main(int argc,char **argv){
    struct config c={NULL,NULL,64,8,1000};size_t i;int j,ac=1,size_set=0,side_set=0;LIS_INT rc;
    char *av[]={argv[0],NULL},**args=av;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 77;
    if(argc==2&&(!strcmp(argv[1],"--list")||!strcmp(argv[1],"--describe"))){
        for(i=0;i<sizeof(profiles)/sizeof(profiles[0]);i++){
            if(!strcmp(argv[1],"--list"))puts(profiles[i].name);
            else printf("%s default=%s alternative=%s%s\n",profiles[i].name,profiles[i].variant,profiles[i].alternative,profiles[i].model==HARMONIC?",near-resonance":"");
        }
        return 0;
    }
    if(argc<2)goto usage;
    for(i=0;i<sizeof(profiles)/sizeof(profiles[0]);i++)if(!strcmp(argv[1],profiles[i].name))c.p=&profiles[i];
    if(!c.p)goto usage;
    c.variant=c.p->variant;
    for(j=2;j<argc;j+=2){
        if(j+1>=argc)goto usage;
        if(!strcmp(argv[j],"--size")){if(!integer(argv[j+1],16,256,&c.n))goto usage;size_set=1;}
        else if(!strcmp(argv[j],"--side")){if(!integer(argv[j+1],4,16,&c.side))goto usage;side_set=1;}
        else if(!strcmp(argv[j],"--maxiter")){if(!integer(argv[j+1],1,10000,&c.maxiter))goto usage;}
        else if(!strcmp(argv[j],"--variant")){
            if(strcmp(argv[j+1],c.p->variant)&&(!*c.p->alternative||strcmp(argv[j+1],c.p->alternative))&&
               !(c.p->model==HARMONIC&&!strcmp(argv[j+1],"near-resonance")))goto usage;
            c.variant=argv[j+1];
        }else goto usage;
    }
    if((c.p->model==INCOMP||c.p->model==MIXED)?size_set:side_set)goto usage;
    if(lis_initialize(&ac,&args))return 2;
    if(c.p->model==THERMO)rc=thermo(&c);
    else if(c.p->model==INCOMP||c.p->model==MIXED)rc=mixed(&c);
    else if(c.p->model==CONTACT)rc=contact(&c);
    else if(c.p->model==HARMONIC)rc=harmonic(&c);
    else if(c.p->model==MODAL)rc=modal(&c);
    else if(c.p->model==BUCKLING)rc=buckling(&c);
    else rc=adjoint(&c);
    lis_finalize();
    return rc==LIS_SUCCESS?0:(rc==LIS_MAXITER||rc==LIS_BREAKDOWN)?10:2;
usage:
    fprintf(stderr,"usage: %s --list|--describe|PROFILE [--size 16..256 | --side 4..16] [--variant NAME] [--maxiter N]\n",argv[0]);
    return 2;
}
#else
int main(void){return 77;}
#endif
