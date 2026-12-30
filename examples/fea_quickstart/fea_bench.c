/* Optional real-double serial FEA benchmark and profiles.
 * Uses installed LIS API only; follows the LIS BSD license.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "lis_solver_options.h"
#include "fea_rbm.h"
#include <stdio.h>
#include <string.h>
#include <inttypes.h>
#include <errno.h>
#include <ctype.h>
#include <limits.h>
#include <stdlib.h>

#if !defined(USE_MPI) && !defined(USE_COMPLEX) && !defined(_COMPLEX)
#define TOL 1e-8
#define TRY(expr) do { rc=(expr); if(rc!=LIS_SUCCESS) { \
    fprintf(stderr,"%s: LIS error %lld\n",#expr,(long long)rc); goto done; } } while(0)

enum { COLD, MFAMG_ADAPTIVE, SEQUENCE_SAFE, SEQUENCE_JACOBI, SEQUENCE_LU, SEQUENCE_LU_ADAPTIVE };
struct profile { const char *name, *options; int basis, balanced, sequence; };
#define FEA_SPD_JACOBI "-i cg -p jacobi"
#define FEA_SPD_SSOR "-i cg -p ssor"
#define FEA_SEQUENCE_JACOBI "-i fgmres -p jacobi"
#define FEA_SEQUENCE_RECYCLE "-i fgcrodr -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.02 -ilut_rate 2 -restart 30"
static const struct profile profiles[]={
    {"spd", FEA_SPD_JACOBI, 0,0,0},
    {"general", "-i fgmres -p jacobi", 0,0,0},
    {"ilutp", "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.02 -ilut_rate 2", 0,0,0},
    {"ilutp-light", "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.05 -ilut_rate 1", 0,0,0},
    {"ilutp-strong", "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.001 -ilut_rate 4", 0,0,0},
    {"ilutp-max", "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.0001 -ilut_rate 8", 0,0,0},
    {"elasticity", "-i fgmres -p mfamg -mfamg_fine_agg_factor 2", 1,0,0},
    {"balanced", "-i cg -p jacobi", 1,1,0},
    {"sequence", "-i fgmres -p mfamg -mfamg_fine_agg_factor 2", 1,0,1},
    {"contact-penalty", "-i fgmres -p mfamg_ilutp -mfamg_fine_agg_factor 2 -ilutp_threshold 0.5", 1,0,0},
    {"spd-ssor", FEA_SPD_SSOR, 0,0,COLD},
    {"spd-amg", "-i fgmres -p mfamg", 0,0,COLD},
    {"symmetric-indefinite", "-i minres -p none", 0,0,COLD},
    {"indefinite-robust", "-i fgmres -p ilut -ilutp 1 -ilutp_threshold 0.5 -ilut_drop 0.001 -ilut_rate 4", 0,0,COLD},
    {"general-low-memory", "-i bicgstab -p jacobi", 0,0,COLD},
    {"general-fp32", "-i fgmres -p ilut -ilutp 2 -ilutp_threshold 0.5 -ilut_drop 0.02 -ilut_rate 2", 0,0,COLD},
    {"sequence-jacobi", FEA_SEQUENCE_JACOBI, 0,0,SEQUENCE_JACOBI},
    {"sequence-recycle", FEA_SEQUENCE_RECYCLE, 0,0,SEQUENCE_SAFE},
    {"contrast-robust", FEA_SEQUENCE_RECYCLE, 0,0,COLD},
    {"dynamic-implicit", FEA_SPD_SSOR, 0,0,COLD},
    {"dynamic-implicit-jacobi", FEA_SPD_JACOBI, 0,0,COLD},
    {"dynamic-implicit-sequence", FEA_SEQUENCE_JACOBI, 0,0,SEQUENCE_JACOBI},
    {"sequence-amg", "-i fgmres -p mfamg", 0,0,MFAMG_ADAPTIVE},
    {"sequence-symbolic", "-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1 -ilutp_full_limit 10000000", 0,0,SEQUENCE_LU},
    {"sequence-symbolic-adaptive", "-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1 -ilutp_full_limit 10000000", 0,0,SEQUENCE_LU_ADAPTIVE},
    {"saddle-point", "-i fgmres -p kkt -kkt_triangular 1", 0,0,COLD},
    {"saddle-point-small", "-i fgmres -p kkt -kkt_triangular 2", 0,0,COLD},
    {"saddle-point-amg", NULL, 1,0,COLD},
    {"saddle-point-amg-sequence", NULL, 1,0,SEQUENCE_SAFE},
    /* NULL option text is resolved by the native opt-in FEA policy. */
    {"sequence-mfamg-recycle", NULL, 1,0,SEQUENCE_SAFE},
    {"contact-camfamg", NULL, 1,0,SEQUENCE_SAFE}
};

/* Geometry file: dimension node_count, then dim coordinates followed by
 * dim zero-based equation numbers (-1 = eliminated). No duplicate DOFs.
 * fscanf token widths and explicit conversion reject out-of-range values. */
static int token(FILE *f,char s[128]) { return fscanf(f,"%127s",s)==1; }
static int integer(FILE *f,int64_t *v){
    char s[128],*e; intmax_t a;
    if(!token(f,s))return 0;
    errno=0; a=strtoimax(s,&e,10);
    if(errno || *e || a<INT64_MIN || a>INT64_MAX)return 0;
    *v=(int64_t)a;return 1;
}
static int real_number(FILE *f,double *v){
    char s[128],*e;
    if(!token(f,s))return 0;
    errno=0; *v=strtod(s,&e);
    return !errno && !*e && isfinite(*v);
}
static int read_basis(const char *path,size_t n,double **q,size_t *rank){
    FILE *f=fopen(path,"r"); int64_t d,nn; size_t slots,i;
    double *xyz=NULL; int64_t *rows=NULL; char extra[128]; int rc=1;
    if(!f)return 1;
    if(!integer(f,&d)||!integer(f,&nn)||(d!=2&&d!=3)||nn<=0||
       (uint64_t)nn>SIZE_MAX/(size_t)d)goto done;
    slots=(size_t)nn*(size_t)d;
    if(slots>SIZE_MAX/sizeof(*xyz)||slots>SIZE_MAX/sizeof(*rows))goto done;
    xyz=malloc(slots*sizeof(*xyz)); rows=malloc(slots*sizeof(*rows));
    if(!xyz||!rows)goto done;
    for(i=0;i<slots;i+=(size_t)d){
        size_t j;
        for(j=0;j<(size_t)d;j++)if(!real_number(f,xyz+i+j))goto done;
        for(j=0;j<(size_t)d;j++)if(!integer(f,rows+i+j))goto done;
    }
    if(token(f,extra)||ferror(f))goto done;
    rc=fea_rbm_build(n,(size_t)nn,(int)d,xyz,rows,q,rank);
done:
    fclose(f);free(xyz);free(rows);return rc;
}

/* Contact labels are explicit, zero-based and in equation order.
 * No topology is inferred from the sparse matrix or geometry map. */
static int read_partition(const char *path,LIS_INT n,LIS_INT **out)
{
    FILE *f;
    LIS_INT *labels=NULL,i,value,digit;
    int c,rc=1;
    *out=NULL;
    if(!path || n<=0 || (uintmax_t)n>SIZE_MAX/sizeof(*labels))return 1;
    f=fopen(path,"r");
    if(!f)return 1;
    labels=malloc((size_t)n*sizeof(*labels));
    if(!labels)goto done;
    c=fgetc(f);
    for(i=0;i<n;i++){
        while(c!=EOF && isspace((unsigned char)c))c=fgetc(f);
        if(c<'0' || c>'9')goto done;
        value=0;
        do {
            digit=(LIS_INT)(c-'0');
            /* Check before multiplying, including on int64 builds. */
            if(value>(n-1)/10 ||
               (value==(n-1)/10 && digit>(n-1)%10))goto done;
            value=10*value+digit;
            c=fgetc(f);
        } while(c>='0' && c<='9');
        if(c!=EOF && !isspace((unsigned char)c))goto done;
        labels[i]=value;
    }
    while(c!=EOF && isspace((unsigned char)c))c=fgetc(f);
    if(c!=EOF || ferror(f))goto done;
    *out=labels;labels=NULL;rc=0;
done:
    free(labels);fclose(f);return rc;
}

static int contact_profile(const struct profile *p)
{
    return !strcmp(p->name,"contact-camfamg");
}

static int kkt_amg_profile(const struct profile *p)
{
    return !strcmp(p->name,"saddle-point-amg") ||
           !strcmp(p->name,"saddle-point-amg-sequence");
}

/* Matrix Market input need not arrive in sorted CSR order. Symbolic
 * ordering requires strictly increasing column indices. Canonicalize
 * only the driver's owned input, before setup or any reuse snapshot.
 * Duplicate entries are rejected (not silently dropped or changed). */
struct csr_entry { LIS_INT col; LIS_SCALAR value; };
static int csr_entry_cmp(const void *a,const void *b)
{
    LIS_INT i=((const struct csr_entry*)a)->col,j=((const struct csr_entry*)b)->col;
    return (i>j)-(i<j);
}
static LIS_INT prepare_symbolic_csr(LIS_MATRIX a)
{
    LIS_INT i,k,j,len,maxrow=0,rc=LIS_SUCCESS;
    struct csr_entry *work=NULL;
    if(!a || a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited ||
       a->n<=0 || a->nnz<=0 || !a->ptr || !a->index || !a->value ||
       a->ptr[0]!=0 || a->ptr[a->n]!=a->nnz)return LIS_ERR_ILL_ARG;
    for(i=0;i<a->n;i++){
        int sorted=1;
        if(a->ptr[i]<0 || a->ptr[i+1]<a->ptr[i] || a->ptr[i+1]>a->nnz)
            return LIS_ERR_ILL_ARG;
        for(k=a->ptr[i];k<a->ptr[i+1];k++){
            if(a->index[k]<0 || a->index[k]>=a->n || !isfinite((double)a->value[k]))
                return LIS_ERR_ILL_ARG;
            if(k>a->ptr[i] && a->index[k-1]>=a->index[k])sorted=0;
        }
        len=a->ptr[i+1]-a->ptr[i];
        if(!sorted && len>maxrow)maxrow=len;
    }
    if(maxrow){
        if((uintmax_t)maxrow>SIZE_MAX/sizeof(*work))return LIS_OUT_OF_MEMORY;
        work=malloc((size_t)maxrow*sizeof(*work));
        if(!work)return LIS_OUT_OF_MEMORY;
    }
    for(i=0;i<a->n;i++){
        int sorted=1;
        for(k=a->ptr[i]+1;k<a->ptr[i+1];k++)
            if(a->index[k-1]>=a->index[k]){sorted=0;break;}
        if(sorted)continue;
        len=a->ptr[i+1]-a->ptr[i];
        for(j=0;j<len;j++){
            k=a->ptr[i]+j;work[j].col=a->index[k];work[j].value=a->value[k];
        }
        qsort(work,(size_t)len,sizeof(*work),csr_entry_cmp);
        for(j=1;j<len;j++)if(work[j-1].col==work[j].col){
            fprintf(stderr,"symbolic profile requires duplicate-free CSR (row %lld)\n",(long long)i);
            rc=LIS_ERR_ILL_ARG;goto done;
        }
        for(j=0;j<len;j++){
            k=a->ptr[i]+j;a->index[k]=work[j].col;a->value[k]=work[j].value;
        }
    }
    /* Notify LIS of physical CSR ordering changes before first solve. */
    if(maxrow)rc=lis_matrix_mark_structure_changed(a);
    if(!rc)a->is_sorted=LIS_TRUE;
done:
    free(work);
    return rc;
}

static int benchmark(const char *path,const struct profile *p,const char *geo,
                     const char *partition){
    LIS_MATRIX A=NULL; LIS_SOLVER solver=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL,res=NULL,modes[FEA_RBM_MAX]={NULL};
    LIS_INT n=0,local=0,nnz=0,i,j,rc=LIS_SUCCESS,status=-1,it=-1;
    int step,steps=p->sequence?3:1;
    LIS_REAL bn=0,rn=0,tn=0,en=0;
    double *q=NULL, start,wall=0,total=0,itime=0,ptime=0,setup=0,apply=0;
    size_t rank=0,k; int success=0, exit_code=1, split_profile=!strncmp(p->name,"saddle-point",12); char options[512];
    int64_t split=0;
    LIS_INT *labels=NULL;
    const char *base_options=p->options;
    LIS_FEA_PROFILE_INPUT input={0};
    LIS_FEA_PROFILE_DECISION decision;
    LIS_FEA_PROFILE_INPUT_V5 input_v5={0};
    LIS_FEA_PROFILE_DECISION_V5 decision_v5;
    const int kkt_amg=kkt_amg_profile(p);
    const char *basis_geo=kkt_amg?partition:geo;
    int written;
    if(sizeof(LIS_SCALAR)!=sizeof(double)){
        fprintf(stderr,"real-double build required\n");return 2;
    }
    if(p->basis && !basis_geo){
        fprintf(stderr,"profile %s requires a geometry map\n",p->name);return 2;
    }
    if(!kkt_amg && contact_profile(p)!=!!partition){
        fprintf(stderr,"contact-camfamg requires geometry and partition labels; other profiles do not accept labels\n");return 2;
    }
    if(split_profile){
        char *end;intmax_t v;
        if(!geo){fprintf(stderr,"KKT profile requires primal equation count\n");return 2;}
        errno=0;v=strtoimax(geo,&end,10);
        if(errno||end==geo||*end||v<=0||v>INT64_MAX)return 2;
        split=(int64_t)v;
    }else if(!p->basis && geo){fprintf(stderr,"unexpected profile argument\n");return 2;}
    TRY(lis_matrix_create(LIS_COMM_WORLD,&A));
    TRY(lis_input_matrix(A,(char*)path));
    TRY(lis_matrix_get_size(A,&local,&n));
    TRY(lis_matrix_get_nnz(A,&nnz));
    if(n<=0||local!=n||(uintmax_t)n>SIZE_MAX){
        fprintf(stderr,"nonempty serial matrix required\n");goto done;
    }
    if(split_profile && split>=n){exit_code=2;goto done;}
    if(p->sequence==SEQUENCE_LU || p->sequence==SEQUENCE_LU_ADAPTIVE)
        TRY(prepare_symbolic_csr(A));
    TRY(lis_vector_duplicate(A,&b));TRY(lis_vector_duplicate(A,&x));
    TRY(lis_vector_duplicate(A,&truth));TRY(lis_vector_duplicate(A,&res));
    /* Nonconstant deterministic manufactured solution. */
    for(i=0;i<n;i++)
        TRY(lis_vector_set_value(LIS_INS_VALUE,i,1.0+0.25*sin((double)(i%97)),truth));
    TRY(lis_matvec(A,truth,b));
    TRY(lis_vector_nrm2(b,&bn));TRY(lis_vector_nrm2(truth,&tn));
    if(!isfinite((double)bn)||bn<=0||!isfinite((double)tn)||tn<=0){
        fprintf(stderr,"invalid or zero manufactured RHS\n");goto done;
    }
    TRY(lis_vector_set_all(0,x));
    TRY(lis_solver_create(&solver));
    if(kkt_amg){
        /* Here the fifth argument is a geometry map of primal rows only;
         * the multiplier basis entries are zero-padded below. */
        if(read_basis(basis_geo,(size_t)split,&q,&rank)||!rank){
            fprintf(stderr,"invalid or rank-zero primal geometry basis\n");exit_code=2;goto done;
        }
        input_v5.struct_size=sizeof(input_v5);
        input_v5.common.struct_size=sizeof(input_v5.common);
        input_v5.common.requested=LIS_FEA_PROFILE_AUTO_V5;
        input_v5.common.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
        /* Use the conservative full numeric refresh, as contact may change. */
        input_v5.common.contact=LIS_FEA_CONTACT_FRICTIONLESS;
        input_v5.common.n=n;input_v5.common.basis_count=(LIS_INT)rank;
        input_v5.common.cpu_serial_fp64_csr=
            A->status==LIS_MATRIX_CSR && A->matrix_type==LIS_MATRIX_CSR &&
            !A->is_scaled && !A->is_splited && !A->csr_external &&
            A->is_destroy && A->ptr && A->index && A->value;
        input_v5.kkt_primal=(LIS_INT)split;input_v5.kkt_compatible=1;
        /* The geometry may use arbitrary equation order: scalar aggregation
         * is safe without inventing consecutive vector blocks or node labels. */
        input_v5.kkt_block_size=1;
        TRY(lis_fea_select_profile_v5(&input_v5,&decision_v5));
        if(decision_v5.profile!=LIS_FEA_PROFILE_KKT_AMG){
            fprintf(stderr,"native KKT profile unavailable: %s\n",decision_v5.reason);
            exit_code=2;goto done;
        }
        base_options=decision_v5.options;
    }
    else if(!base_options){
        /* Explicit selection of one of these two documented profiles is
         * the caller's assertion of the analysis class and PSD tangent.
         * The Matrix Market header is not a PSD certificate. */
        if(read_basis(geo,(size_t)n,&q,&rank)||!rank){
            fprintf(stderr,"invalid or rank-zero geometry basis\n");exit_code=2;goto done;
        }
        if(partition && read_partition(partition,n,&labels)){
            fprintf(stderr,"invalid contact partition labels\n");exit_code=2;goto done;
        }
        input.struct_size=sizeof(input);
        input.requested=LIS_FEA_PROFILE_AUTO_V2;
        input.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
        input.contact=partition?LIS_FEA_CONTACT_FRICTIONLESS:LIS_FEA_CONTACT_NONE;
        input.n=n;
        input.basis_count=(LIS_INT)rank;
        input.partition_count=labels?n:0;
        input.symmetric_psd=1;
        /* Matrix Market input assembles the owned CSR before returning.
         * Check the actual assembled state, not just the requested type.
         * main() has already required LIS_OPENCL=0 before initialization. */
        input.cpu_serial_fp64_csr=
            A->status==LIS_MATRIX_CSR && A->matrix_type==LIS_MATRIX_CSR &&
            !A->is_scaled && !A->is_splited && !A->csr_external &&
            A->is_destroy && A->ptr && A->index && A->value;
        TRY(lis_fea_select_profile(&input,&decision));
        if(!decision.options){
            fprintf(stderr,"native FEA profile unavailable: %s\n",decision.reason);
            exit_code=2;goto done;
        }
        base_options=decision.options;
    }
    written=snprintf(options,sizeof(options),"%s%s -tol 1e-8 -maxiter 1000",
                     base_options,p->options?" -scale none":"");
    if(written<0 || (size_t)written>=sizeof(options)){
        fprintf(stderr,"profile %s: option text exceeds buffer or formatting failed\n",p->name);
        goto done;
    }
    if(split_profile && !kkt_amg){
        size_t len=(size_t)written;
        written=snprintf(options+len,sizeof(options)-len," -kkt_primal %" PRId64,split);
        if(written<0 || (size_t)written>=sizeof(options)-len){
            fprintf(stderr,"profile %s: KKT option text exceeds buffer or formatting failed\n",p->name);
            goto done;
        }
    }
    TRY(lis_solver_set_option(options,solver));
    if(p->basis){
        if(!q && (read_basis(basis_geo,(size_t)(kkt_amg?split:n),&q,&rank)||!rank)){
            fprintf(stderr,"invalid or rank-zero geometry basis\n");goto done;
        }
        for(k=0;k<rank;k++){
            TRY(lis_vector_duplicate(A,&modes[k]));
            for(i=0;i<n;i++)
                TRY(lis_vector_set_value(LIS_INS_VALUE,i,kkt_amg && i>=split?0.0:
                    q[k*(size_t)(kkt_amg?split:n)+(size_t)i],modes[k]));
        }
        if(p->balanced){
            TRY(lis_solver_set_near_nullspace(solver,(LIS_INT)rank,modes));
            TRY(lis_solver_set_near_nullspace_balanced(solver,LIS_TRUE));
        }else TRY(lis_solver_set_amg_coarse_basis(solver,(LIS_INT)rank,modes));
        /* Native setters own copies. */
        free(q);q=NULL;
        for(k=0;k<rank;k++){lis_vector_destroy(modes[k]);modes[k]=NULL;}
    }
    if(labels)TRY(lis_solver_set_mfamg_contact_partition(solver,n,labels));
    /* MFAMG requires an explicit interpolation basis even for scalar
       diffusion. Use the algebraic constant, not invented geometry. */
    if(!strcmp(p->name,"spd-amg") || !strcmp(p->name,"sequence-amg")){
        TRY(lis_vector_duplicate(A,&modes[0]));
        TRY(lis_vector_set_all(1,modes[0]));
        TRY(lis_solver_set_amg_coarse_basis(solver,1,modes));
        lis_vector_destroy(modes[0]);modes[0]=NULL;rank=1;
    }
    if(p->sequence){
        TRY(lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO));
        if(p->sequence==MFAMG_ADAPTIVE)
            TRY(lis_solver_set_sequence_mfamg_adaptive(solver,2,40));
        else if(p->sequence==SEQUENCE_JACOBI)
            TRY(lis_solver_set_sequence_precon_refresh_policy(solver,LIS_SEQUENCE_PRECON_REFRESH_JACOBI_NUMERIC));
        else if(p->sequence==SEQUENCE_LU)
            TRY(lis_solver_set_sequence_precon_refresh_policy(solver,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
        else if(p->sequence==SEQUENCE_LU_ADAPTIVE){
            TRY(lis_solver_set_sequence_precon_refresh_policy(solver,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
            TRY(lis_solver_set_sequence_precon_max_age(solver,3));
        }
    }
    for(step=0;step<steps;step++){
    if(step){
        /* Generic fixed-pattern numerical sequence, not a Newton history.
           Existing diagonal coefficients are changed in owned CSR storage. */
        if(A->matrix_type!=LIS_MATRIX_CSR || A->is_scaled || A->is_splited)goto done;
        for(i=0;i<n;i++)for(j=A->ptr[i];j<A->ptr[i+1];j++)
            if(A->index[j]==i)A->value[j]*=1.0001+0.0001*((i+step)%7);
        TRY(lis_matrix_mark_values_changed(A));
        for(i=0;i<n;i++)
            TRY(lis_vector_set_value(LIS_INS_VALUE,i,1.0+0.25*sin((double)(i%97)+0.01*step),truth));
        TRY(lis_matvec(A,truth,b));TRY(lis_vector_nrm2(b,&bn));TRY(lis_vector_nrm2(truth,&tn));
        if(!isfinite((double)bn)||bn<=0||!isfinite((double)tn)||tn<=0)goto done;
    }
    start=lis_wtime();
    rc=p->sequence?lis_solve_sequence(A,b,x,solver):lis_solve(A,b,x,solver);
    wall=lis_wtime()-start;
    if(rc!=LIS_SUCCESS){
        fprintf(stderr,"profile %s step %d: solve API return %lld\n",p->name,step,(long long)rc);
        if(rc==LIS_MAXITER || rc==LIS_BREAKDOWN) exit_code=10;
        goto done;
    }
    TRY(lis_solver_get_status(solver,&status));
    if(status!=LIS_SUCCESS && status!=LIS_MAXITER && status!=LIS_BREAKDOWN){
        fprintf(stderr,"fatal solver status %lld\n",(long long)status);goto done;
    }
    TRY(lis_solver_get_iter(solver,&it));
    TRY(lis_solver_get_timeex(solver,&total,&itime,&ptime,&setup,&apply));
    TRY(lis_matvec(A,x,res));TRY(lis_vector_axpy(-1,b,res));
    TRY(lis_vector_nrm2(res,&rn));
    TRY(lis_vector_copy(x,res));TRY(lis_vector_axpy(-1,truth,res));
    TRY(lis_vector_nrm2(res,&en));
    success=status==LIS_SUCCESS && isfinite((double)rn) && rn/bn<=TOL
        && isfinite((double)en);
    exit_code=success?0:10;
    /* One process/profile/matrix. Forward error is informational only;
       for singular matrices it need not be small despite a good residual. */
    if(step==0)puts("profile,n,nnz,rank,status,iterations,wall_s,lis_s,iteration_s,precon_s,setup_s,apply_s,relative_residual,relative_forward_error,certified");
    printf("%s,%lld,%lld,%zu,%lld,%lld,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.17g,%.17g,%d\n",
           p->name,(long long)n,(long long)nnz,rank,(long long)status,(long long)it,
           wall,total,itime,ptime,setup,apply,(double)(rn/bn),(double)(en/tn),success);
    if(!success)goto done;
    if(step+1<steps)exit_code=1;
    }
done:
    if(solver)lis_solver_destroy(solver);
    for(k=0;k<FEA_RBM_MAX;k++)if(modes[k])lis_vector_destroy(modes[k]);
    free(q);free(labels);
    if(res)lis_vector_destroy(res);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return exit_code;
}

int main(int argc,char **argv){
    size_t j; int rc,lisargc=1;
    char *args[]={argv[0],NULL},**lisargv=args;
    if(argc==2 && !strcmp(argv[1],"--list")){
        for(j=0;j<sizeof(profiles)/sizeof(profiles[0]);j++)
            printf("%s\t%s%s\n",profiles[j].name,
                   profiles[j].options?profiles[j].options:"[native FEA selector]",
                   kkt_amg_profile(&profiles[j])?" [primal_count] [primal_geometry]":
                   contact_profile(&profiles[j])?" [geometry] [partition]":
                   profiles[j].basis?" [geometry]":!strncmp(profiles[j].name,"saddle-point",12)?" [primal_count]":"");
        return 0;
    }
    if(argc<3||argc>5){
        fprintf(stderr,"usage: %s matrix.mtx profile [geometry.txt|primal_count] [partition.txt|primal_geometry.txt]\nprofiles:",argv[0]);
        for(j=0;j<sizeof(profiles)/sizeof(profiles[0]);j++)
            fprintf(stderr," %s",profiles[j].name);
        fputc('\n',stderr);return 2;
    }
    for(j=0;j<sizeof(profiles)/sizeof(profiles[0]);j++)
        if(strcmp(argv[2],profiles[j].name)==0)break;
    if(j==sizeof(profiles)/sizeof(profiles[0])){
        fprintf(stderr,"unknown profile\n");return 2;
    }
    if(!profiles[j].options){
        const char *opencl=getenv("LIS_OPENCL");
        /* Reject before LIS initialization, independent of GPU support. */
        if(!opencl || strcmp(opencl,"0")){
            fprintf(stderr,"native FEA profile unavailable: %s (set LIS_OPENCL=0 explicitly)\n",
                    LIS_FEA_REASON_BACKEND_OR_LAYOUT);
            return 2;
        }
    }
    if(lis_initialize(&lisargc,&lisargv)!=LIS_SUCCESS)return 2;
    rc=benchmark(argv[1],&profiles[j],argc>=4?argv[3]:NULL,argc==5?argv[4]:NULL);
    if(lis_finalize()!=LIS_SUCCESS)return 2;
    return rc;
}
#else
int main(void){fprintf(stderr,"FEA quickstart requires real serial LIS\n");return 2;}
#endif
