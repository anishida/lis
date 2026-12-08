/* Optional application-side demos for separately developed native APIs.
 * Each FEA_NEXT_* macro is opt-in: the matching native LIS API must exist.
 * No implicit dependency on an experimental library or FE package. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#if defined(FEA_NEXT_SPLIT)
#include "lis_matrix_split_view.h"
#endif
#if defined(FEA_NEXT_GROUPED)
#include "lis_precon.h"
#endif

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
 (defined(FEA_NEXT_SPLIT) || defined(FEA_NEXT_STRUCTURAL) || \
  defined(FEA_NEXT_AFFINE) || defined(FEA_NEXT_RUIZ) || \
  defined(FEA_NEXT_FALLBACK) || defined(FEA_NEXT_GROUPED))
#define NEXT_ENABLED 1
#define TOL 1e-8
#define TRY(e) do { rc=(e); if(rc!=LIS_SUCCESS){ \
    fprintf(stderr,"%s: LIS error %lld\n",#e,(long long)rc);goto done;} } while(0)
struct workspace { LIS_VECTOR b,x,truth,r; };
static void destroy_work(struct workspace *w)
{
    if(w->r)lis_vector_destroy(w->r);
    if(w->truth)lis_vector_destroy(w->truth);
    if(w->x)lis_vector_destroy(w->x);
    if(w->b)lis_vector_destroy(w->b);
}
static LIS_INT make_work(LIS_MATRIX A,struct workspace *w)
{
    LIS_INT rc;
    if((rc=lis_vector_duplicate(A,&w->b)) ||
       (rc=lis_vector_duplicate(A,&w->x)) ||
       (rc=lis_vector_duplicate(A,&w->truth)) ||
       (rc=lis_vector_duplicate(A,&w->r)))return rc;
    return lis_vector_set_all(0,w->x);
}
static LIS_INT manufacture(LIS_MATRIX A,struct workspace *w,LIS_INT step)
{
    LIS_INT i;
    for(i=0;i<A->n;i++)w->truth->value[i]=1.0+0.25*sin(0.13*(i%97)+0.01*step);
    return lis_matvec(A,w->truth,w->b);
}
/* A manufactured RHS is not an FE equilibrium certificate. */
static LIS_INT certify(LIS_MATRIX A,struct workspace *w,const char *name,
    LIS_INT step,LIS_INT action,LIS_INT iterations,double wall)
{
    LIS_REAL bn,rn,tn,en;
    LIS_INT rc;
    if((rc=lis_matvec(A,w->x,w->r)) ||
       (rc=lis_vector_axpy(-1,w->b,w->r)) ||
       (rc=lis_vector_nrm2(w->r,&rn)) ||
       (rc=lis_vector_nrm2(w->b,&bn)) ||
       (rc=lis_vector_copy(w->x,w->r)) ||
       (rc=lis_vector_axpy(-1,w->truth,w->r)) ||
       (rc=lis_vector_nrm2(w->r,&en)) ||
       (rc=lis_vector_nrm2(w->truth,&tn)))return rc;
    if(!isfinite((double)bn)||!isfinite((double)rn)||
       !isfinite((double)en)||!isfinite((double)tn)||tn<=0 ||
       (bn>0?rn/bn:rn)>TOL)return LIS_MAXITER;
    printf("%s,%lld,%lld,%lld,%lld,%.17g,%.17g,%.9g,1\n",
           name,(long long)step,(long long)A->nnz,(long long)action,
           (long long)iterations,(double)(bn>0?rn/bn:rn),(double)(en/tn),wall);
    return LIS_SUCCESS;
}
static void print_header(void)
{
    puts("profile,step,nnz,action,iterations,physical_residual,forward_error,wall_s,certified");
}
#if defined(FEA_NEXT_STRUCTURAL) || defined(FEA_NEXT_AFFINE) || defined(FEA_NEXT_FALLBACK) || defined(FEA_NEXT_GROUPED)
static int positive(const char *s,LIS_INT *v)
{
    char *end;long a;
    errno=0;a=strtol(s,&end,10);
    if(errno||end==s||*end||a<=0||a>INT_MAX)return 0;
    *v=(LIS_INT)a;return 1;
}
#endif
#if defined(FEA_NEXT_AFFINE) || defined(FEA_NEXT_GROUPED)
static int number(const char *s,double *v)
{
    char *end;
    errno=0;*v=strtod(s,&end);
    return !errno&&end!=s&&!*end&&isfinite(*v);
}
#endif
#if defined(FEA_NEXT_STRUCTURAL) || defined(FEA_NEXT_AFFINE) || defined(FEA_NEXT_RUIZ) || defined(FEA_NEXT_FALLBACK) || defined(FEA_NEXT_GROUPED)
struct entry {LIS_INT j; LIS_SCALAR v;};
static int cmp_entry(const void *a,const void *b)
{
    LIS_INT x=((const struct entry*)a)->j,y=((const struct entry*)b)->j;
    return (x>y)-(x<y);
}
static LIS_INT load_csr(char *path,LIS_MATRIX *out)
{
    LIS_MATRIX A=NULL;struct entry *work=NULL;
    LIS_INT i,j,k,len,maxrow=0,rc,changed=0;
    *out=NULL;
    rc=lis_matrix_create(LIS_COMM_WORLD,&A);if(rc)goto done;
    rc=lis_input_matrix(A,path);if(rc)goto done;
    rc=LIS_ERR_ILL_ARG;
    if(A->matrix_type!=LIS_MATRIX_CSR||A->n<=0||A->n!=A->gn||
       A->nnz<=0||!A->ptr||!A->index||!A->value||A->ptr[0]!=0||
       A->ptr[A->n]!=A->nnz||A->is_scaled||A->is_splited)goto done;
    for(i=0;i<A->n;i++){
        if(A->ptr[i]<0||A->ptr[i]>A->ptr[i+1]||A->ptr[i+1]>A->nnz)goto done;
        len=A->ptr[i+1]-A->ptr[i];if(len>maxrow)maxrow=len;
        for(k=A->ptr[i];k<A->ptr[i+1];k++)
            if(A->index[k]<0||A->index[k]>=A->n||!isfinite((double)A->value[k]))goto done;
    }
    if((size_t)maxrow>SIZE_MAX/sizeof(*work)){rc=LIS_OUT_OF_MEMORY;goto done;}
    work=malloc((size_t)maxrow*sizeof(*work));if(!work){rc=LIS_OUT_OF_MEMORY;goto done;}
    for(i=0;i<A->n;i++){
        len=A->ptr[i+1]-A->ptr[i];
        for(j=0;j<len;j++){
            k=A->ptr[i]+j;work[j].j=A->index[k];work[j].v=A->value[k];
        }
        qsort(work,(size_t)len,sizeof(*work),cmp_entry);
        for(j=1;j<len;j++)if(work[j-1].j==work[j].j)goto done;
        for(j=0;j<len;j++){
            k=A->ptr[i]+j;if(A->index[k]!=work[j].j)changed=1;
            A->index[k]=work[j].j;A->value[k]=work[j].v;
        }
    }
    rc=changed?lis_matrix_mark_structure_changed(A):LIS_SUCCESS;if(rc)goto done;
    A->is_sorted=LIS_TRUE;*out=A;A=NULL;
done:
    free(work);if(A)lis_matrix_destroy(A);return rc;
}
#endif
#if defined(FEA_NEXT_SPLIT) || defined(FEA_NEXT_AFFINE) || defined(FEA_NEXT_STRUCTURAL) || defined(FEA_NEXT_GROUPED)
static LIS_INT checked_status(LIS_SOLVER s,LIS_INT *iterations)
{
    LIS_INT rc,status;
    rc=lis_solver_get_status(s,&status);if(rc)return rc;
    if(status!=LIS_SUCCESS)return status;
    return lis_solver_get_iter(s,iterations);
}
#endif
#ifdef FEA_NEXT_SPLIT
/* Real64 arrays in application-owned split lower-column storage.
 * The layout is explicit, not inferred from FE package numbering. */
static LIS_INT split_demo(void)
{
    int64_t ptr[]={1,3,4,4},index[]={2,3,3};
    double diag[]={5,6,7},lower[]={-1,0.2,-0.5},upper[]={-0.8,0.3,-0.4};
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;
    LIS_MATRIX_SPLIT_TRIANGULAR_TOPOLOGY t=NULL;
    struct workspace w={0};LIS_INT step,it,rc;double start;
    TRY(lis_matrix_create_split_triangular_topology_i64(3,3,ptr,index,1,&t));
    TRY(lis_matrix_create_split_triangular_csr_real64(LIS_COMM_WORLD,t,diag,lower,upper,&A));
    TRY(make_work(A,&w));print_header();
    for(step=0;step<3;step++){
        start=lis_wtime();
        if(step){diag[1]+=0.25;TRY(lis_matrix_split_triangular_csr_set_values_real64(t,diag,lower,upper,A));}
        TRY(manufacture(A,&w,step));TRY(lis_vector_set_all(0,w.x));
        TRY(lis_solver_create(&s));
        TRY(lis_solver_set_option("-i fgmres -p jacobi -scale none -tol 1e-11",s));
        TRY(lis_solve(A,w.b,w.x,s));TRY(checked_status(s,&it));
        TRY(certify(A,&w,"split-import",step,step?1:0,it,lis_wtime()-start));
        lis_solver_destroy(s);s=NULL;
    }
done:
    if(s)lis_solver_destroy(s);
    destroy_work(&w);if(A)lis_matrix_destroy(A);
    if(t)lis_matrix_split_triangular_topology_destroy(t);
    return rc;
}
#endif
#ifdef FEA_NEXT_STRUCTURAL
static LIS_INT structural_demo(int argc,char **argv)
{
    LIS_MATRIX A=NULL,previous=NULL;
    LIS_STRUCTURAL_REUSE session=NULL;LIS_SOLVER s=NULL;
    struct workspace w={0};LIS_INT rc,it,action,limit,step;
    LIS_REAL rel;double start;
    if(argc<5||!positive(argv[2],&limit))return LIS_ERR_ILL_ARG;
    TRY(lis_structural_reuse_create(2,limit,&session));
    TRY(lis_structural_reuse_get_solver(session,&s));
    TRY(lis_solver_set_option("-i fgmres -p jacobi -scale none -tol 1e-11 -maxiter 1000",s));
    print_header();
    for(step=0;step<argc-3;step++){
        TRY(load_csr(argv[step+3],&A));
        if(!step)TRY(make_work(A,&w));
        else if(A->n!=previous->n){rc=LIS_ERR_ILL_ARG;goto done;}
        TRY(manufacture(A,&w,step));
        start=lis_wtime();
        TRY(lis_structural_reuse_solve(session,A,w.b,w.x,&action,&rel));
        TRY(checked_status(s,&it));
        if(!isfinite((double)rel)||rel>TOL){rc=LIS_MAXITER;goto done;}
        TRY(certify(A,&w,"sequence-structural",step,action,it,lis_wtime()-start));
        if(previous)lis_matrix_destroy(previous);
        previous=A;A=NULL;
    }
done:
    if(session)lis_structural_reuse_destroy(session);
    destroy_work(&w);if(A)lis_matrix_destroy(A);if(previous)lis_matrix_destroy(previous);
    return rc;
}
#endif
#ifdef FEA_NEXT_AFFINE
static LIS_INT affine_demo(int argc,char **argv)
{
    LIS_MATRIX terms[3]={NULL,NULL,NULL},A=NULL;
    LIS_CSR_AFFINE plan=NULL;LIS_SOLVER s=NULL;
    LIS_SCALAR alpha[3];struct workspace w={0};
    LIS_INT k,step,rc,it,limit;double v,start;
    if(argc<9||(argc-6)%3||!positive(argv[2],&limit))return LIS_ERR_ILL_ARG;
    for(k=0;k<3;k++)TRY(load_csr(argv[3+k],&terms[k]));
    print_header();
    for(step=0;step<(argc-6)/3;step++){
        for(k=0;k<3;k++){
            if(!number(argv[6+3*step+k],&v)){rc=LIS_ERR_ILL_ARG;goto done;}
            alpha[k]=v;
        }
        start=lis_wtime();
        if(!step){
            TRY(lis_csr_affine_create(3,terms,alpha,limit,&plan,&A));
            TRY(make_work(A,&w));TRY(lis_solver_create(&s));
            TRY(lis_solver_set_option("-i fgmres -p jacobi -scale none -tol 1e-11 -maxiter 1000",s));
            TRY(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
            TRY(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC));
        }else TRY(lis_csr_affine_update(plan,alpha));
        TRY(manufacture(A,&w,step));TRY(lis_solve_sequence(A,w.b,w.x,s));
        TRY(checked_status(s,&it));
        TRY(certify(A,&w,"parametric-csr",step,step?1:0,it,lis_wtime()-start));
    }
done:
    if(s)lis_solver_destroy(s);
    destroy_work(&w);lis_csr_affine_destroy(plan);
    for(k=0;k<3;k++)if(terms[k])lis_matrix_destroy(terms[k]);
    return rc;
}
#endif
#ifdef FEA_NEXT_RUIZ
static LIS_INT ruiz_demo(char *path,int spd)
{
    LIS_MATRIX A=NULL;struct workspace w={0};
    LIS_RUIZ_REPORT report;LIS_INT rc;double start;
    TRY(load_csr(path,&A));TRY(make_work(A,&w));TRY(manufacture(A,&w,0));print_header();
    start=lis_wtime();
    TRY(lis_solve_ruiz(A,w.b,w.x,spd,80,0.01,TOL,
        spd?"-i cg -p jacobi -tol 1e-12 -maxiter 1000":
            "-i fgmres -p jacobi -tol 1e-12 -maxiter 1000",&report));
    fprintf(stderr,"Ruiz sweeps=%lld norm_ratio=%.9g backward_error=%.9g\n",
        (long long)report.sweeps,(double)report.norm_ratio,(double)report.backward_error);
    TRY(certify(A,&w,spd?"ruiz-spd":"ruiz-general",0,report.sweeps,
        report.iterations,lis_wtime()-start));
done:
    destroy_work(&w);if(A)lis_matrix_destroy(A);return rc;
}
#endif
#ifdef FEA_NEXT_FALLBACK
static LIS_INT fallback_demo(char *path,LIS_INT budget,LIS_INT first)
{
    LIS_MATRIX A=NULL;struct workspace w={0};LIS_INT rc,k,it=0;double start;
    LIS_FALLBACK_REPORT report;
    LIS_FALLBACK_STAGE stages[]={
        {"-i fgmres -p jacobi -tol 1e-11 -restart 30",first},
        {"-i fgmres -p ilut -ilutp 1 -ilut_drop 0.02 -ilut_rate 2 -tol 1e-11",100},
        {"-i fgmres -p ilut -ilutp 1 -ilut_drop 0.001 -ilut_rate 4 -tol 1e-11",300}
    };
    TRY(load_csr(path,&A));TRY(make_work(A,&w));TRY(manufacture(A,&w,0));print_header();
    start=lis_wtime();
    rc=lis_solve_fallback(A,w.b,w.x,3,stages,budget,TOL,&report);
    for(k=0;k<report.attempts;k++){
        fprintf(stderr,"fallback attempt=%lld budget=%lld iterations=%lld status=%lld physical=%.9g\n",
            (long long)k,(long long)report.attempt[k].budget,
            (long long)report.attempt[k].iterations,(long long)report.attempt[k].solver_status,
            (double)report.attempt[k].physical_residual);
        if(report.attempt[k].iterations>=0 &&
           report.attempt[k].iterations<=INT_MAX-it)it+=report.attempt[k].iterations;
    }
    if(rc)goto done;
    TRY(certify(A,&w,"fallback-native",0,report.accepted_stage,it,lis_wtime()-start));
done:
    destroy_work(&w);if(A)lis_matrix_destroy(A);return rc;
}
#endif
#ifdef FEA_NEXT_GROUPED
/* Explicit row-wise group + interpolation basis input, not inferred DOFs.
 * Header: n groups modes, then one group ID and modes values per equation. */
static LIS_INT grouped_demo(char *path,char *map)
{
    LIS_MATRIX A=NULL;LIS_SOLVER s=NULL;LIS_PRECON pc=NULL;
    LIS_VECTOR basis[8]={NULL};struct workspace w={0};
    LIS_INT rc,n,groups,modes=0,i,k,it,*id=NULL,g;FILE *f=NULL;
    char token[128],*end;long v;double a,start;
    TRY(load_csr(path,&A));
    f=fopen(map,"r");if(!f){rc=LIS_ERR_FILE_IO;goto done;}
    rc=LIS_ERR_ILL_ARG;
    if(fscanf(f,"%127s",token)!=1||!positive(token,&n)||n!=A->n||
       fscanf(f,"%127s",token)!=1||!positive(token,&groups)||groups>n||
       fscanf(f,"%127s",token)!=1||!positive(token,&modes)||modes<2||modes>8)goto done;
    id=malloc((size_t)n*sizeof(*id));if(!id){rc=LIS_OUT_OF_MEMORY;goto done;}
    for(k=0;k<modes;k++)TRY(lis_vector_duplicate(A,&basis[k]));
    for(i=0;i<n;i++){
        rc=LIS_ERR_ILL_ARG;
        if(fscanf(f,"%127s",token)!=1)goto done;
        errno=0;v=strtol(token,&end,10);
        if(errno||end==token||*end||v<0||v>=groups)goto done;
        g=(LIS_INT)v;id[i]=g;
        for(k=0;k<modes;k++){
            if(fscanf(f,"%127s",token)!=1||!number(token,&a))goto done;
            basis[k]->value[i]=a;
        }
    }
    if(fscanf(f,"%127s",token)==1||ferror(f)){rc=LIS_ERR_ILL_ARG;goto done;}
    TRY(make_work(A,&w));TRY(manufacture(A,&w,0));print_header();
    start=lis_wtime();
    TRY(lis_solver_create(&s));
    TRY(lis_solver_set_option("-i fgmres -p mfamg -scale none -tol 1e-11 -maxiter 1000",s));
    TRY(lis_solver_set_amg_coarse_basis(s,modes,basis));
    TRY(lis_solver_set_matrix(A,s));
    TRY(lis_precon_create_mfamg_grouped(s,groups,id,2,&pc));
    s->precon=pc;
    TRY(lis_solve_kernel(A,w.b,w.x,s,pc));TRY(checked_status(s,&it));
    TRY(certify(A,&w,"vector-amg-grouped",0,0,it,lis_wtime()-start));
done:
    if(f)fclose(f);
    free(id);
    if(s){s->precon=NULL;lis_solver_destroy(s);}
    if(pc)lis_precon_destroy(pc);
    for(k=0;k<8;k++)if(basis[k])lis_vector_destroy(basis[k]);
    destroy_work(&w);if(A)lis_matrix_destroy(A);return rc;
}
#endif
#endif /* NEXT_ENABLED */

static void list_profiles(void)
{
#ifdef NEXT_ENABLED
#ifdef FEA_NEXT_SPLIT
    puts("split-import");
#endif
#ifdef FEA_NEXT_STRUCTURAL
    puts("sequence-structural");
#endif
#ifdef FEA_NEXT_AFFINE
    puts("parametric-csr");
#endif
#ifdef FEA_NEXT_RUIZ
    puts("ruiz-general");puts("ruiz-spd");
#endif
#ifdef FEA_NEXT_FALLBACK
    puts("fallback-native");
#endif
#ifdef FEA_NEXT_GROUPED
    puts("vector-amg-grouped");
#endif
#endif
}
int main(int argc,char **argv)
{
    if(argc==2&&!strcmp(argv[1],"--list")){
        if(sizeof(LIS_INT)==4&&sizeof(LIS_SCALAR)==8)list_profiles();
        return 0;
    }
#ifdef NEXT_ENABLED
    if(argc>1&&sizeof(LIS_INT)==4&&sizeof(LIS_SCALAR)==8){
        int ac=1;char *av[]={argv[0],NULL},**args=av;
        LIS_INT rc=LIS_ERR_ILL_ARG;
        if(lis_initialize(&ac,&args))return 2;
#ifdef FEA_NEXT_SPLIT
        if(argc==2&&!strcmp(argv[1],"split-import"))rc=split_demo();else
#endif
#ifdef FEA_NEXT_STRUCTURAL
        if(!strcmp(argv[1],"sequence-structural"))rc=structural_demo(argc,argv);else
#endif
#ifdef FEA_NEXT_AFFINE
        if(!strcmp(argv[1],"parametric-csr"))rc=affine_demo(argc,argv);else
#endif
#ifdef FEA_NEXT_RUIZ
        if(argc==3&&(!strcmp(argv[1],"ruiz-general")||!strcmp(argv[1],"ruiz-spd")))
            rc=ruiz_demo(argv[2],!strcmp(argv[1],"ruiz-spd"));else
#endif
#ifdef FEA_NEXT_FALLBACK
        if(argc==5&&!strcmp(argv[1],"fallback-native")){
            LIS_INT budget,first;
            if(positive(argv[3],&budget)&&positive(argv[4],&first))
                rc=fallback_demo(argv[2],budget,first);
        }else
#endif
#ifdef FEA_NEXT_GROUPED
        if(argc==4&&!strcmp(argv[1],"vector-amg-grouped"))rc=grouped_demo(argv[2],argv[3]);else
#endif
        {fprintf(stderr,"unknown or unavailable profile; see --list and README\n");}
        if(lis_finalize())return 2;
        return rc==LIS_SUCCESS?0:(rc==LIS_BREAKDOWN||rc==LIS_MAXITER)?10:2;
    }
#endif
    fprintf(stderr,"No enabled compatible experimental profile; see --list and README\n");
    return 2;
}
