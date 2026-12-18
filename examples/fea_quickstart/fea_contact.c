/* Explicit contact snapshot sequence, real-double int32, little endian.
 * No contact law or FE assembly: solves caller-provided A,b pairs. */
#ifndef _WIN32
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#endif
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <math.h>
#include <limits.h>
#ifdef _WIN32
#include <io.h>
#define contact_dup _dup
#define contact_dup2 _dup2
#define contact_close _close
#define contact_fdopen _fdopen
#else
#include <unistd.h>
#define contact_dup dup
#define contact_dup2 dup2
#define contact_close close
#define contact_fdopen fdopen
#endif
#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TRY(e) do {rc=(e);if(rc)goto done;}while(0)
#define TOL 1e-8
#if (defined(__linux__) || (defined(_WIN64) && defined(__MINGW32__))) && defined(_OPENMP) && (defined(__GNUC__) || defined(__clang__)) && !defined(_LONG__DOUBLE) && !defined(_LONG__LONG) && !defined(LIS_ENABLE_OPENCL)
#define CONTACT_BOUNDED_ENABLED 1
#include "lislib.h"
#endif
static const char *names[]={"contact-symbolic","contact-symbolic-reuse","contact-symbolic-adaptive","contact-robust","contact-low-memory","contact-bounded-low-memory"};
enum { COLD, REUSE, ADAPTIVE, ROBUST, LOW, BOUNDED, PROFILE_COUNT };
static int number(const char *s,int min,int max,int *out){char *end;long v;errno=0;v=strtol(s,&end,10);if(errno||end==s||*end||v<min||v>max)return 0;*out=(int)v;return 1;}
static int read_exact(FILE *f,void *p,size_t z,size_t n){return fread(p,z,n,f)==n;}
static LIS_INT load(const char *path,LIS_MATRIX *out){
    FILE *f=fopen(path,"rb");LIS_MATRIX a=NULL;LIS_INT rc=LIS_ERR_FILE_IO,*ptr=NULL,*idx=NULL;LIS_SCALAR *v=NULL;int32_t h[2];int i,k;long bytes;uint64_t expected;
    *out=NULL;if(!f)return rc;
    if(!read_exact(f,h,4,2)||h[0]<=0||h[0]==INT32_MAX||h[1]<=0||h[1]>INT32_MAX/2)goto done;
    /* Reject truncated/oversized files before allocating from their header. */
    expected=8+4*((uint64_t)h[0]+1)+12*(uint64_t)h[1];
    if(expected>LONG_MAX||fseek(f,0,SEEK_END)||(bytes=ftell(f))<0||(uint64_t)bytes!=expected||fseek(f,8,SEEK_SET))goto done;
    TRY(lis_matrix_create(LIS_COMM_WORLD,&a));TRY(lis_matrix_set_size(a,0,h[0]));TRY(lis_matrix_malloc_csr(h[0],h[1],&ptr,&idx,&v));
    rc=LIS_ERR_FILE_IO;
    if(!read_exact(f,ptr,4,(size_t)h[0]+1)||!read_exact(f,idx,4,h[1])||!read_exact(f,v,8,h[1])||fgetc(f)!=EOF||ferror(f))goto done;
    rc=LIS_ERR_ILL_ARG;
    if(ptr[0]!=0||ptr[h[0]]!=h[1])goto done;
    for(i=0;i<h[0];i++){
        if(ptr[i]<0||ptr[i+1]<ptr[i]||ptr[i+1]>h[1])goto done;
        for(k=ptr[i];k<ptr[i+1];k++)if(idx[k]<0||idx[k]>=h[0]||(k>ptr[i]&&idx[k-1]>=idx[k])||!isfinite((double)v[k]))goto done;
    }
    TRY(lis_matrix_set_csr(h[1],ptr,idx,v,a));ptr=NULL;idx=NULL;v=NULL;
    TRY(lis_matrix_assemble(a));a->is_sorted=LIS_TRUE;*out=a;a=NULL;
done:
    if(ptr)lis_free(ptr);
    if(idx)lis_free(idx);
    if(v)lis_free(v);
    if(a)lis_matrix_destroy(a);
    fclose(f);return rc;
}
static LIS_INT load_rhs(const char *path,LIS_VECTOR b){FILE *f=fopen(path,"rb");int i;LIS_INT rc=LIS_ERR_FILE_IO;if(!f)return rc;if(read_exact(f,b->value,8,b->n)&&fgetc(f)==EOF&&!ferror(f)){rc=LIS_SUCCESS;for(i=0;i<b->n;i++)if(!isfinite((double)b->value[i])){rc=LIS_ERR_ILL_ARG;break;}}fclose(f);return rc;}
static int same_pattern(LIS_MATRIX a,LIS_MATRIX b){return a&&a->n==b->n&&a->nnz==b->nnz&&!memcmp(a->ptr,b->ptr,((size_t)a->n+1)*sizeof(*a->ptr))&&!memcmp(a->index,b->index,(size_t)a->nnz*sizeof(*a->index));}
static int symmetric_pattern(LIS_MATRIX a){int i,k,j,lo,hi,m,diag;for(i=0;i<a->n;i++){diag=0;for(k=a->ptr[i];k<a->ptr[i+1];k++){j=a->index[k];if(j==i){diag=1;continue;}lo=a->ptr[j];hi=a->ptr[j+1];while(lo<hi){m=lo+(hi-lo)/2;if(a->index[m]<i)lo=m+1;else hi=m;}if(lo==a->ptr[j+1]||a->index[lo]!=i)return 0;}if(!diag)return 0;}return 1;}
static double residual(LIS_MATRIX a,LIS_VECTOR b,LIS_VECTOR x){int i,k;long double rr=0,bb=0,r;for(i=0;i<a->n;i++){if(!isfinite((double)x->value[i]))return INFINITY;r=b->value[i];for(k=a->ptr[i];k<a->ptr[i+1];k++)r-=(long double)a->value[k]*x->value[a->index[k]];rr=hypotl(rr,r);bb=hypotl(bb,b->value[i]);}return (double)(bb>0?rr/bb:rr);}
typedef struct {
    uint64_t slots,budget;
    const char *drop_l,*drop_u;
} BOUNDED_REPORT;

#ifdef CONTACT_BOUNDED_ENABLED
/* This standalone CLI owns the process environment. Never call this policy
 * from a library service with concurrent solvers; the kernel env controls
 * are experimental and process-wide. Set them at quiescent points only. */
static int contact_setenv(const char *name,const char *value)
{
#if defined(_WIN64) && defined(__MINGW32__)
    char assignment[128];
    int len=snprintf(assignment,sizeof(assignment),"%s=%s",name,value);
    if(len<0||(size_t)len>=sizeof(assignment)||_putenv(assignment))return 1;
    const char *check=getenv(name);
    return !check||strcmp(check,value);
#else
    return setenv(name,value,1);
#endif
}
static LIS_INT bounded_env(uint64_t budget,int threads,const char *dl,const char *du)
{
    char cap[32],nth[8];
    snprintf(cap,sizeof(cap),"%llu",(unsigned long long)budget);
    snprintf(nth,sizeof(nth),"%d",threads);
    /* All names and values are valid; treat failure to install the
       process environment as terminal allocation/resource failure. */
    if(contact_setenv("ILUTP_EXPERIMENTAL_BUDGET",cap)||
       contact_setenv("ILUTP_EXPERIMENTAL_CONSISTENT_DROP","1")||
       contact_setenv("ILUTP_EXPERIMENTAL_FAST","7")||
       contact_setenv("ILUTP_EXPERIMENTAL_THREADS",nth)||
       contact_setenv("LIS184_DIRECT_CSR","1")||
       contact_setenv("LIS184_ARENA_TARGET","65536")||
       contact_setenv("LIS185_DROP_L",dl)||contact_setenv("LIS185_DROP_U",du)||
       contact_setenv("LIS185_STORE_L","0")||
       contact_setenv("LIS186_LAZY_GMRES","1")||contact_setenv("LIS183_LAZY_FGMRES","0"))
        return LIS_OUT_OF_MEMORY;
    return LIS_SUCCESS;
}

/* Explicit symmetric permutation and diagonal congruence:
 * P = D (Q^T A Q) D, g = D Q^T b, x = Q D y.
 * A stays immutable for independent physical certification. */
static LIS_INT bounded_prepare(LIS_MATRIX a,LIS_VECTOR b,LIS_MATRIX *p,LIS_VECTOR *g,
    LIS_INT *perm,LIS_INT *inv,LIS_SCALAR *d)
{
    LIS_INT rc=LIS_SUCCESS,i,k,old;
    uint64_t order_limit=(uint64_t)6*a->nnz;
    if(a->n>262144||!symmetric_pattern(a))return LIS_ERR_NOT_IMPLEMENTED;
    TRY(lis_ilut_order_select_internal(a,perm,order_limit));
    for(i=0;i<a->n;i++)inv[i]=-1;
    for(i=0;i<a->n;i++){
        old=perm[i];
        if(old<0||old>=a->n||inv[old]!=-1){rc=LIS_BREAKDOWN;goto done;}
        inv[old]=i;
        for(k=a->ptr[old];k<a->ptr[old+1]&&a->index[k]!=old;k++);
        if(k==a->ptr[old+1]||a->value[k]==0){rc=LIS_ERR_NOT_IMPLEMENTED;goto done;}
        d[i]=1.0/sqrt(fabs(a->value[k]));
        if(!isfinite(d[i])||d[i]<=0){rc=LIS_ERR_ILL_ARG;goto done;}
    }
    TRY(lis_matrix_create(LIS_COMM_WORLD,p));
    TRY(lis_matrix_set_size(*p,0,a->n));
    TRY(lis_matrix_set_type(*p,LIS_MATRIX_CSR));
    TRY(lis_ilut_permute_internal(a,*p,perm,inv,d,d));
    (*p)->is_sorted=LIS_TRUE;
    TRY(lis_vector_duplicate(*p,g));
    for(i=0;i<a->n;i++){
        (*g)->value[i]=d[i]*b->value[perm[i]];
        if(!isfinite((*g)->value[i])){rc=LIS_ERR_ILL_ARG;goto done;}
    }
done:return rc;
}

/* Native bounded ILUTP, fixed linear factors and lazy restarted GMRES.
 * No global complete LU or silent unbounded fallback. Status and physical
 * residual must both pass; factors are destroyed before another candidate. */
static LIS_INT bounded_attempt(LIS_MATRIX p,LIS_VECTOR g,LIS_VECTOR y,
    uint64_t budget,int threads,const char *dl,const char *du,int maxiter,
    LIS_INT *it,uint64_t *slots,int *invariant_failed)
{
    LIS_SOLVER s=NULL;
    LIS_PRECON pc=NULL;
    LIS_INT rc=LIS_SUCCESS,status=-1;
    char opts[512];
    *it=0;*slots=0;*invariant_failed=0;
    TRY(bounded_env(budget,threads,dl,du));
    TRY(lis_solver_create(&s));
    snprintf(opts,sizeof(opts),"-i gmres -p ilut -ilutp 1 -ilutp_full 0 "
        "-ilutp_symbolic 0 -ilutp_reuse 0 -ilutp_threshold 1e-12 "
        "-ilut_drop 1e-4 -ilut_rate 4000 -ilu_pivot_tol 1e-8 "
        "-ilut_rcm 0 -ilut_row_scale 0 -ilut_equil 0 -scale none "
        "-restart 80 -maxiter %d -tol 1e-10 -print none",maxiter);
    TRY(lis_solver_set_option(opts,s));
    TRY(lis_solver_set_num_threads(s,1));
    TRY(lis_vector_set_all(0,y));
    s->A=p;
    TRY(lis_precon_create(s,&pc));
    if(!pc->L||!pc->U||!pc->D||pc->ilutp_swap_count){rc=LIS_ERR_NOT_IMPLEMENTED;goto done;}
    *slots=(uint64_t)p->n;
    for(LIS_INT i=0;i<p->n;i++)*slots+=(uint64_t)pc->L->nnz[i]+pc->U->nnz[i];
    if(*slots>budget){
        fprintf(stderr,"bounded FEA retained-slot invariant failed\n");
        *slots=0;*invariant_failed=1;rc=LIS_BREAKDOWN;goto done;
    }
    rc=lis_solve_kernel(p,g,y,s,pc);
    if(lis_solver_get_status(s,&status)||lis_solver_get_iter(s,it)){rc=LIS_ERR_ILL_ARG;goto done;}
    if(!rc&&status)rc=status;
done:
    if(s){s->precon=NULL;lis_solver_destroy(s);}
    if(pc)lis_precon_destroy(pc);
    return rc;
}
#endif

static LIS_INT bounded_solve(LIS_MATRIX a,LIS_VECTOR b,LIS_VECTOR x,int limit,int maxiter,
    int threads,LIS_INT *it,LIS_INT *attempts,LIS_INT *rebuilds,double *rel,BOUNDED_REPORT *report)
{
    *it=*attempts=*rebuilds=0;
    *rel=INFINITY;
    *report=(BOUNDED_REPORT){0,0,"",""};
#ifndef CONTACT_BOUNDED_ENABLED
    (void)a;(void)b;(void)x;(void)limit;(void)maxiter;(void)threads;
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    /* Fixed finite schedule, independent of file names or contact IDs.
       The first attempt favors lower fill; the others target the available
       budget. A budget rejection never enlarges the slot limit. */
    static const char *policies[][2]={{"0.001","0.003"},{"0.0006","0.0006"},
        {"0.001","0.001"},{"0.000697137","0.000697137"}};
    LIS_MATRIX p=NULL;
    LIS_VECTOR g=NULL,y=NULL;
    LIS_INT *perm=NULL,*inv=NULL,rc=LIS_SUCCESS,nit;
    LIS_SCALAR *d=NULL;
    uint64_t budget=(uint64_t)3*a->nnz;
    int k;
    if(budget>(uint64_t)limit)budget=(uint64_t)limit;
    report->budget=budget;report->slots=0;report->drop_l=report->drop_u="";
    if(budget<(uint64_t)a->n)return LIS_ERR_ILUTP_BUDGET;
    if(a->n>262144||!symmetric_pattern(a))return LIS_ERR_NOT_IMPLEMENTED;
    perm=malloc((size_t)a->n*sizeof(*perm));
    inv=malloc((size_t)a->n*sizeof(*inv));
    d=malloc((size_t)a->n*sizeof(*d));
    if(!perm||!inv||!d){rc=LIS_OUT_OF_MEMORY;goto done;}
    TRY(bounded_prepare(a,b,&p,&g,perm,inv,d));
    TRY(lis_vector_duplicate(p,&y));
    /* main establishes the one-thread caller scope before any solver
       calls. This policy is a standalone CLI, not a library entry point. */
    for(k=0;k<4;k++){
        int invariant_failed=0,stage_max=k==0&&maxiter>80?80:maxiter;
        report->drop_l=policies[k][0];report->drop_u=policies[k][1];
        (*attempts)++;
        rc=bounded_attempt(p,g,y,budget,threads,report->drop_l,report->drop_u,
            stage_max,&nit,&report->slots,&invariant_failed);
        *it+=nit;
        if(invariant_failed){*rel=INFINITY;break;}
        if(report->slots)(*rebuilds)++;
        *rel=INFINITY;
        if(rc==LIS_SUCCESS||rc==LIS_MAXITER||rc==LIS_BREAKDOWN){
            if(report->slots){
                for(LIS_INT i=0;i<a->n;i++)x->value[perm[i]]=d[i]*y->value[i];
                *rel=residual(a,b,x);
            }
            if(rc==LIS_SUCCESS&&isfinite(*rel)&&*rel<=TOL)break;
            if(rc==LIS_SUCCESS)rc=LIS_MAXITER;
        }
        /* Only retry numerical rejection or the second candidate's
           explicit slot-limit rejection with tighter uniform dropping.
           Actual allocation failures are terminal on every attempt. */
        if(rc==LIS_ERR_ILUTP_BUDGET){if(k==1)continue;break;}
        if(rc!=LIS_MAXITER&&rc!=LIS_BREAKDOWN)break;
    }
done:
    if(y)lis_vector_destroy(y);
    if(g)lis_vector_destroy(g);
    if(p)lis_matrix_destroy(p);
    free(perm);free(inv);free(d);
    return rc;
#endif
}

static LIS_INT configure(LIS_SOLVER *s,int mode,int limit,int maxiter,int pivot){char opts[512];LIS_INT rc;const char *base=pivot?"-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0.5":mode==LOW?"-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.005 -ilut_rate 8 -ilu_pivot_tol 1e-9 -ilut_rcm 1 -ilut_row_scale 1":"-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1";
    TRY(lis_solver_create(s));snprintf(opts,sizeof(opts),"%s -ilutp_full_limit %d -scale none -restart 60 -maxiter %d -tol 1e-8 -print none",base,limit,maxiter);
    TRY(lis_solver_set_option(opts,*s));TRY(lis_solver_set_num_threads(*s,1));TRY(lis_solver_set_sequence_policy(*s,LIS_SEQUENCE_POLICY_AUTO));
    if(mode==REUSE)TRY(lis_solver_set_sequence_precon_refresh_policy(*s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    if(mode==ADAPTIVE){TRY(lis_solver_set_sequence_precon_refresh_policy(*s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));TRY(lis_solver_set_sequence_precon_max_age(*s,2));}
done:return rc;}
static int numerical(LIS_INT rc){return rc==LIS_MAXITER||rc==LIS_BREAKDOWN;}
static LIS_INT attempt(LIS_SOLVER s,LIS_MATRIX a,LIS_VECTOR b,LIS_VECTOR x,LIS_INT *it,LIS_INT *age,LIS_INT *attempts,LIS_INT *rebuilds,double *rel){LIS_INT rc,status;LIS_SEQUENCE_DIAGNOSTICS d;
    TRY(lis_vector_set_all(0,x));rc=lis_solve_sequence(a,b,x,s);
    if(rc&&!numerical(rc))goto done;
    if(lis_solver_get_status(s,&status)||lis_solver_get_iter(s,it)||lis_solver_get_sequence_diagnostics(s,&d)||lis_solver_get_sequence_precon_age(s,age)){rc=LIS_ERR_ILL_ARG;goto done;}
    *attempts+=d.attempts;*rebuilds+=d.precon_rebuilds;*rel=residual(a,b,x);
    if(!rc&&status)rc=status;
    if(!rc&&(!isfinite(*rel)||*rel>TOL))rc=LIS_MAXITER;
done:return rc;}
static int run(FILE *csv,int mode,int limit,int maxiter,int threads,int argc,char **argv){
    LIS_MATRIX a=NULL,next=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER s=NULL,pivot=NULL;LIS_INT rc=LIS_SUCCESS,it,age,attempts,rebuilds,first,total_it;int step,eligible=0,failed=0,stage,matched;const char *change;double st,rel;
    unsigned long session=0;LIS_UNSIGNED_INT structure_gen,value_gen,factor_gen;int factor_valid;
    BOUNDED_REPORT bounded={0,0,"",""};
    if(fprintf(csv,"profile,step,n,nnz,change,stage,api_status,iterations,attempts,rebuilds,precon_age,relative_residual,solve_s,certified,session_id,matrix_value_generation,factor_value_generation,symbolic_valid")<0)return 2;
    if(mode==BOUNDED&&fprintf(csv,",factor_slots,slot_budget,drop_l,drop_u")<0)return 2;
    if(fputc('\n',csv)==EOF)return 2;
    for(step=0;step<argc/2;step++){
        TRY(load(argv[2*step],&next));
        matched=same_pattern(a,next);
        change=!a?"initial":!matched?"structure":!memcmp(a->value,next->value,(size_t)a->nnz*sizeof(*a->value))?"rhs":"values";
        if((mode==REUSE||mode==ADAPTIVE)&&matched){
            if(strcmp(change,"rhs")){TRY(lis_matrix_mark_values_changed(a));memcpy(a->value,next->value,(size_t)a->nnz*sizeof(*a->value));change="values";}
            lis_matrix_destroy(next);next=NULL;
        }else{
            if(s){lis_solver_destroy(s);s=NULL;}
            if(a)lis_matrix_destroy(a);
            a=next;next=NULL;session++;eligible=mode==LOW?0:symmetric_pattern(a);
            if(mode!=LOW&&mode!=ROBUST&&mode!=BOUNDED&&!eligible){rc=LIS_ERR_ILL_ARG;goto done;}
            if(mode!=BOUNDED&&(mode!=ROBUST||eligible))TRY(configure(&s,mode,limit,mode==ROBUST&&maxiter>1?maxiter/2:maxiter,0));
        }
        TRY(lis_vector_duplicate(a,&b));TRY(lis_vector_duplicate(a,&x));TRY(load_rhs(argv[2*step+1],b));
        st=lis_wtime();it=age=attempts=rebuilds=total_it=0;rel=INFINITY;stage=mode==BOUNDED?3:mode==LOW?2:0;
        if(mode==BOUNDED)first=bounded_solve(a,b,x,limit,maxiter,threads,&it,&attempts,&rebuilds,&rel,&bounded);
        else if(s)first=attempt(s,a,b,x,&it,&age,&attempts,&rebuilds,&rel);else first=LIS_BREAKDOWN;
        total_it=it;rc=first;
        if(mode==ROBUST&&numerical(first)&&(!eligible||maxiter>1)){
            int remaining=eligible?maxiter-maxiter/2:maxiter;stage=1;it=0;age=0;
            if(s){lis_solver_destroy(s);s=NULL;}
            TRY(configure(&pivot,ROBUST,limit,remaining,1));
            rc=attempt(pivot,a,b,x,&it,&age,&attempts,&rebuilds,&rel);total_it+=it;
            lis_solver_destroy(pivot);pivot=NULL;
        }
        /* Application diagnostics, not a native factor-build counter. The
         * sequence snapshot generation distinguishes stale factors from a
         * current factorization, even when retry rebuilds is zero. Read-only
         * access to current LIS internals, as in other FEA examples. */
        structure_gen=value_gen=factor_gen=0;factor_valid=0;
        if(lis_matrix_get_generation(a,&structure_gen,&value_gen)){rc=LIS_ERR_ILL_ARG;goto done;}
        if(s&&s->sequence_precon&&s->sequence_precon_matrix==a){
            factor_gen=s->sequence_precon_value_generation;
            factor_valid=s->sequence_precon->ilutp_symbolic_valid;
        }
        if(fprintf(csv,"%s,%d,%d,%d,%s,%d,%d,%d,%d,%d,%d,%.17g,%.9g,%d,%lu,%llu,%llu,%d",names[mode],step,(int)a->n,(int)a->nnz,change,stage,(int)rc,(int)total_it,(int)attempts,(int)rebuilds,(int)age,rel,lis_wtime()-st,rc==LIS_SUCCESS,session,(unsigned long long)value_gen,(unsigned long long)factor_gen,factor_valid)<0||
           (mode==BOUNDED&&fprintf(csv,",%llu,%llu,%s,%s",(unsigned long long)bounded.slots,(unsigned long long)bounded.budget,bounded.drop_l,bounded.drop_u)<0)||
           fputc('\n',csv)==EOF||fflush(csv)){
            rc=LIS_ERR_FILE_IO;goto done;
        }
        if(rc&&!numerical(rc))goto done;
        if(rc){failed=1;if(s){lis_solver_destroy(s);s=NULL;}}
        lis_vector_destroy(x);x=NULL;lis_vector_destroy(b);b=NULL;
        /* Stop the sequence on a failed solve: no accepted Newton state. */
        if(failed)break;
    }
done:
    if(s)lis_solver_destroy(s);
    if(pivot)lis_solver_destroy(pivot);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(a)lis_matrix_destroy(a);
    if(next)lis_matrix_destroy(next);
    if(rc)fprintf(stderr,"contact solve/input status %d\n",(int)rc);
    return rc==LIS_SUCCESS&&!failed?0:numerical(rc)||failed?10:2;
}
int main(int argc,char **argv){int mode,i=2,limit=60000000,maxiter=100,threads=4,ac=1,rc;uint32_t one=1;char *av[]={argv[0],NULL},**args=av;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8||*(unsigned char*)&one!=1)return 77;
    if(argc==2&&!strcmp(argv[1],"--status-codes")){
        printf("LIS_SUCCESS=%d\nLIS_OUT_OF_MEMORY=%d\nLIS_MAXITER=%d\nLIS_ERR_NOT_IMPLEMENTED=%d\nLIS_ERR_ILUTP_BUDGET=%d\n",
            LIS_SUCCESS,LIS_OUT_OF_MEMORY,LIS_MAXITER,LIS_ERR_NOT_IMPLEMENTED,LIS_ERR_ILUTP_BUDGET);
        return 0;
    }
    if(argc==2&&!strcmp(argv[1],"--list")){for(mode=0;mode<PROFILE_COUNT;mode++)puts(names[mode]);return 0;}
    if(argc<4)goto usage;
    for(mode=0;mode<PROFILE_COUNT;mode++)if(!strcmp(argv[1],names[mode]))break;
    if(mode==PROFILE_COUNT)goto usage;
    if(mode==BOUNDED){
#ifndef CONTACT_BOUNDED_ENABLED
        return 77;
#endif
        maxiter=300;
    }
    while(i+1<argc&&!strncmp(argv[i],"--",2)){
        if(!strcmp(argv[i],"--fill-limit")){if(!number(argv[i+1],1,INT_MAX,&limit))goto usage;}
        else if(!strcmp(argv[i],"--maxiter")){if(!number(argv[i+1],1,10000,&maxiter))goto usage;}
        else if(mode==BOUNDED&&!strcmp(argv[i],"--setup-threads")){if(!number(argv[i+1],2,8,&threads))goto usage;}
        else goto usage;
        i+=2;
    }
    if(argc-i<2||(argc-i)%2)goto usage;
#ifdef CONTACT_BOUNDED_ENABLED
    if(mode==BOUNDED){
        /* Example compile flags need not match the linked LIS library. */
        if(!lis_ilutp_bounded_profile_supported_internal()){
            fprintf(stderr,"contact-bounded-low-memory is unsupported by the linked LIS build\n");
            return 77;
        }
        if(omp_get_thread_limit()<threads){
            fprintf(stderr,"contact-bounded-low-memory requires %d setup workers; OMP_THREAD_LIMIT permits %d\n",threads,omp_get_thread_limit());
            return 77;
        }
        /* CLI owns the process and runs one selected profile. */
        omp_set_num_threads(1);omp_set_dynamic(0);
    }
#endif
    /* Keep machine-readable stdout separate from LIS's printf diagnostics,
     * including during initialize/finalize. CLI owns its file descriptors. */
    {int fd;FILE *csv;
    if(fflush(stdout)||(fd=contact_dup(1))<0){perror("contact CSV dup");return 2;}
    csv=contact_fdopen(fd,"w");if(!csv){contact_close(fd);perror("contact CSV fdopen");return 2;}
    if(contact_dup2(2,1)<0){fclose(csv);perror("contact diagnostics redirect");return 2;}
    if(lis_initialize(&ac,&args)){fclose(csv);return 2;}
    rc=run(csv,mode,limit,maxiter,threads,argc-i,argv+i);
    if(lis_finalize())rc=2;
    if(fclose(csv))rc=2;
    return rc;}
usage:fprintf(stderr,"usage: %s PROFILE [--fill-limit N] [--maxiter N] [--setup-threads N (bounded profile)] A.csr b.rhs [A.csr b.rhs ...]\n",argv[0]);return 2;}
#else
int main(void){return 77;}
#endif
