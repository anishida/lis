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
static const char *names[]={"contact-symbolic","contact-symbolic-reuse","contact-symbolic-adaptive","contact-robust","contact-low-memory"};
enum { COLD, REUSE, ADAPTIVE, ROBUST, LOW };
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
static int run(FILE *csv,int mode,int limit,int maxiter,int argc,char **argv){
    LIS_MATRIX a=NULL,next=NULL;LIS_VECTOR b=NULL,x=NULL;LIS_SOLVER s=NULL,pivot=NULL;LIS_INT rc=LIS_SUCCESS,it,age,attempts,rebuilds,first,total_it;int step,eligible=0,failed=0,stage,matched;const char *change;double st,rel;
    unsigned long session=0;LIS_UNSIGNED_INT structure_gen,value_gen,factor_gen;int factor_valid;
    if(fprintf(csv,"profile,step,n,nnz,change,stage,api_status,iterations,attempts,rebuilds,precon_age,relative_residual,solve_s,certified,session_id,matrix_value_generation,factor_value_generation,symbolic_valid\n")<0)return 2;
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
            if(mode!=LOW&&mode!=ROBUST&&!eligible){rc=LIS_ERR_ILL_ARG;goto done;}
            if(mode!=ROBUST||eligible)TRY(configure(&s,mode,limit,mode==ROBUST&&maxiter>1?maxiter/2:maxiter,0));
        }
        TRY(lis_vector_duplicate(a,&b));TRY(lis_vector_duplicate(a,&x));TRY(load_rhs(argv[2*step+1],b));
        st=lis_wtime();it=age=attempts=rebuilds=total_it=0;rel=INFINITY;stage=mode==LOW?2:0;
        if(s)first=attempt(s,a,b,x,&it,&age,&attempts,&rebuilds,&rel);else first=LIS_BREAKDOWN;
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
        if(fprintf(csv,"%s,%d,%d,%d,%s,%d,%d,%d,%d,%d,%d,%.17g,%.9g,%d,%lu,%llu,%llu,%d\n",names[mode],step,(int)a->n,(int)a->nnz,change,stage,(int)rc,(int)total_it,(int)attempts,(int)rebuilds,(int)age,rel,lis_wtime()-st,rc==LIS_SUCCESS,session,(unsigned long long)value_gen,(unsigned long long)factor_gen,factor_valid)<0||fflush(csv)){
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
int main(int argc,char **argv){int mode,i=2,limit=60000000,maxiter=100,ac=1,rc;uint32_t one=1;char *av[]={argv[0],NULL},**args=av;
    if(sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8||*(unsigned char*)&one!=1)return 77;
    if(argc==2&&!strcmp(argv[1],"--list")){for(mode=0;mode<5;mode++)puts(names[mode]);return 0;}
    if(argc<4)goto usage;
    for(mode=0;mode<5;mode++)if(!strcmp(argv[1],names[mode]))break;
    if(mode==5)goto usage;
    while(i+1<argc&&!strncmp(argv[i],"--",2)){
        if(!strcmp(argv[i],"--fill-limit")){if(!number(argv[i+1],1,INT_MAX,&limit))goto usage;}
        else if(!strcmp(argv[i],"--maxiter")){if(!number(argv[i+1],1,10000,&maxiter))goto usage;}
        else goto usage;
        i+=2;
    }
    if(argc-i<2||(argc-i)%2)goto usage;
    /* Keep machine-readable stdout separate from LIS's printf diagnostics,
     * including during initialize/finalize. CLI owns its file descriptors. */
    {int fd;FILE *csv;
    if(fflush(stdout)||(fd=contact_dup(1))<0){perror("contact CSV dup");return 2;}
    csv=contact_fdopen(fd,"w");if(!csv){contact_close(fd);perror("contact CSV fdopen");return 2;}
    if(contact_dup2(2,1)<0){fclose(csv);perror("contact diagnostics redirect");return 2;}
    if(lis_initialize(&ac,&args)){fclose(csv);return 2;}
    rc=run(csv,mode,limit,maxiter,argc-i,argv+i);
    if(lis_finalize())rc=2;
    if(fclose(csv))rc=2;
    return rc;}
usage:fprintf(stderr,"usage: %s PROFILE [--fill-limit N] [--maxiter N] A.csr b.rhs [A.csr b.rhs ...]\n",argv[0]);return 2;}
#else
int main(void){return 77;}
#endif
