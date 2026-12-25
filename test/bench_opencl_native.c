/* Minimal dependency-free benchmark for exported CalculiX/LIS matrices.
 * Separate processes are used for CPU and GPU to avoid warmed context bias.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>
#include <ctype.h>
#include <errno.h>


/* Explicit equation-ordered Matrix Market interpolation basis, never a
 * nullspace constraint. Rectangular real general only; no inferred transpose,
 * duplicate coordinate sums or implicit rigid-body construction. */
#define BENCH_BASIS_MAX 16
#define BENCH_BASIS_ENTRIES_MAX 16000000

static int basis_token(FILE *f,char token[128])
{
    int c,len=0;
    do {
        c=fgetc(f);
        if(c=='%') {
            do c=fgetc(f); while(c!=EOF && c!='\n');
        }
    } while(c!=EOF && isspace((unsigned char)c));
    if(c==EOF) return ferror(f)?-1:0;
    do {
        if(len==127) return -1;
        token[len++]=(char)c;
        c=fgetc(f);
    } while(c!=EOF && !isspace((unsigned char)c));
    token[len]='\0';
    return ferror(f)?-1:1;
}

static int basis_integer(FILE *f,long long *v)
{
    char token[128],*end;
    if(basis_token(f,token)!=1) return 0;
    errno=0;*v=strtoll(token,&end,10);
    return !errno && end!=token && !*end;
}

static int basis_real(FILE *f,double *v)
{
    char token[128],*end;
    if(basis_token(f,token)!=1) return 0;
    *v=strtod(token,&end);
    return end!=token && !*end && isfinite(*v);
}

static int set_file_basis(LIS_MATRIX A,LIS_SOLVER solver,const char *path)
{
    FILE *f=NULL;
    LIS_VECTOR modes[BENCH_BASIS_MAX]={0};
    unsigned char *seen=NULL;
    char line[256],type[32],extra[2],token[128];
    long long rows,cols,entries,e,row,col;
    int coordinate,k,ok=0;
    size_t count,pos;
    double value,norm;
    LIS_INT i;
    f=fopen(path,"r");
    if(!f || !fgets(line,sizeof(line),f) || !strchr(line,'\n'))
        goto done;
    {
        char banner[32],object[32],field[32],symmetry[32];
        if(sscanf(line,"%31s %31s %31s %31s %31s %1s",
            banner,object,type,field,symmetry,extra)!=5 ||
            strcmp(banner,"%%MatrixMarket") || strcmp(object,"matrix") ||
            strcmp(field,"real") || strcmp(symmetry,"general")) goto done;
    }
    coordinate=!strcmp(type,"coordinate");
    if(!coordinate && strcmp(type,"array")) goto done;
    if(!basis_integer(f,&rows) || !basis_integer(f,&cols) ||
       rows!=A->n || rows<=0 || cols<1 || cols>BENCH_BASIS_MAX ||
       cols>rows || rows>BENCH_BASIS_ENTRIES_MAX/cols) goto done;
    count=(size_t)rows*(size_t)cols;
    entries=(long long)count;
    if(coordinate) {
        if(!basis_integer(f,&entries) || entries<1 ||
           entries>(long long)count) goto done;
        seen=calloc(count,1);
        if(!seen) goto done;
    }
    for(k=0;k<cols;++k)
        if(lis_vector_duplicate(A,&modes[k]) || lis_vector_set_all(0,modes[k])) goto done;
    for(e=0;e<entries;++e) {
        if(coordinate) {
            if(!basis_integer(f,&row) || !basis_integer(f,&col) ||
               row<1 || row>rows || col<1 || col>cols) goto done;
            pos=(size_t)(col-1)*(size_t)rows+(size_t)(row-1);
            if(seen[pos]) goto done;
            seen[pos]=1;
        } else {
            row=e%rows+1;col=e/rows+1; /* Matrix Market column-major */
        }
        if(!basis_real(f,&value)) goto done;
        modes[col-1]->value[row-1]=value;
    }
    if(basis_token(f,token)!=0) goto done;
    for(k=0;k<cols;++k) {
        norm=0;
        for(i=0;i<A->n;++i) norm=hypot(norm,(double)modes[k]->value[i]);
        if(!isfinite(norm) || norm<=0) goto done;
        fprintf(stderr,"LIS benchmark: MFAMG basis column=%d norm=%.17g\n",k+1,norm);
    }
    if(lis_solver_set_amg_coarse_basis(solver,(LIS_INT)cols,modes)) goto done;
    fprintf(stderr,"LIS benchmark: MFAMG interpolation basis=file rows=%lld modes=%lld format=%s\n",
        rows,cols,type);
    ok=1;
done:
    for(k=0;k<BENCH_BASIS_MAX;++k) if(modes[k]) lis_vector_destroy(modes[k]);
    free(seen);
    if(f) fclose(f);
    if(!ok) fprintf(stderr,"invalid LIS_OPENCL_BENCH_MFAMG_BASIS_FILE or basis setup failed\n");
    return ok;
}

int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL,csr=NULL;
    LIS_VECTOR b=NULL,x=NULL,basis=NULL;
    LIS_SOLVER solver=NULL;
    LIS_REAL residual=0;
    LIS_INT i,j,iter=0,status=LIS_SUCCESS,call_status;
    LIS_INT *ptr=NULL,*idx=NULL,n,nnz;
    double *val=NULL,*rhs=NULL,*baseval=NULL;
    double elapsed,begin,time,itime,ptime,pc,pi,tol=1e-10;
    double bnorm=0,actual=0;
    char options[512],*end;
    int rc=1,repeat,repeats=1,maxiter=10000,restart=40,recycle_k=0,option_len;
    int fine_factor=0,deep_merge=0,smooth_steps=1,is_mfamg,composite,profile_gpu=0;
    const char *ilutp_profile=getenv("LIS_OPENCL_BENCH_ILUTP_PROFILE");
    const char *ras_option=getenv("LIS_OPENCL_BENCH_RAS_DOMAINS");
    const char *ras_overlap_option=getenv("LIS_OPENCL_BENCH_RAS_OVERLAP");
    const char *ras_schur_option=getenv("LIS_OPENCL_BENCH_RAS_SCHUR");
    int ras_domains=0,ras_overlap=0,ras_schur=0;
    const char *basis_file=getenv("LIS_OPENCL_BENCH_MFAMG_BASIS_FILE");
    const char *basis_mode=getenv("LIS_OPENCL_BENCH_MFAMG_BASIS");
    const char *fine_option=getenv("LIS_OPENCL_BENCH_MFAMG_FINE_AGG_FACTOR");
    const char *deep_option=getenv("LIS_OPENCL_BENCH_MFAMG_DEEP_MERGE");
    const char *smooth_option=getenv("LIS_OPENCL_BENCH_MFAMG_SMOOTH_STEPS");
    const char *recycle_option=getenv("LIS_OPENCL_BENCH_RECYCLE_K");
    const char *restart_option=getenv("LIS_OPENCL_BENCH_RESTART");
    const char *limit=getenv("LIS_OPENCL_BENCH_MAXITER");
    const char *enabled=getenv("LIS_OPENCL"),*reuse=getenv("LIS_OPENCL_BENCH_REUSE_REPEATS");
    const char *update=getenv("LIS_OPENCL_BENCH_UPDATE_VALUES");
    int update_values=0;
    if(limit) {
        long niter=strtol(limit,&end,10);
        if(end==limit || *end || niter<1 || niter>1000000) {
            fprintf(stderr,"invalid LIS_OPENCL_BENCH_MAXITER\n");return 2;
        }
        maxiter=(int)niter;
    }
    if(restart_option) {
        long nr=strtol(restart_option,&end,10);
        /* Bound to the current resident FP64 GMRES capacity. */
        if(end==restart_option || *end || nr<1 || nr>128) {
            fprintf(stderr,"invalid LIS_OPENCL_BENCH_RESTART\n");return 2;
        }
        restart=(int)nr;
    }
    if(reuse) {
        long nrep=strtol(reuse,&end,10);
        if(end==reuse || *end || nrep<1 || nrep>1000) return 2;
        repeats=(int)nrep;
    }
    if(argc<5 || argc>6) {
        fprintf(stderr,"usage: %s matrix.mtx rhs.mtx|known cg|bicgstab|gmres|fgmres|fgcrodr none|jacobi|ilu|ilut|mfamg|mfamg_ilutp [tol]\n",argv[0]);
        return 2;
    }
    if(update && strcmp(update,"0")) {
        if(strcmp(update,"1") || repeats<2 || strcmp(argv[2],"known")) {
            fprintf(stderr,"LIS_OPENCL_BENCH_UPDATE_VALUES=1 requires known RHS and at least two repeats\n");
            return 2;
        }
        update_values=1;
    }
    composite=!strcmp(argv[4],"mfamg_ilutp");
    is_mfamg=composite || !strcmp(argv[4],"mfamg");
    /* A composite device trial additionally requires explicit opt-in. */
    if(composite || ilutp_profile) {
        const char *isai=getenv("LIS_OPENCL_ILU_NATIVE_ISAI");
        const char *precision=getenv("LIS_OPENCL_PRECISION");
        const char *adaptive=getenv("LIS_OPENCL_ADAPTIVE");
        const char *cmd=getenv("LIS_OPENCL_COMMAND_BUFFER");
        const char *compose=getenv("LIS_OPENCL_MFAMG_COMPOSITE_ISAI");
        const char *recycle_composite=getenv("LIS_OPENCL_RECYCLE_MFAMG_ISAI");
        int composite_flexible=composite && !strcmp(argv[3],"fgcrodr") &&
            recycle_composite && !strcmp(recycle_composite,"1");
        profile_gpu=(!composite || (compose && !strcmp(compose,"1"))) && enabled && !strcmp(enabled,"1") &&
            isai && !strcmp(isai,"1") && precision && !strcmp(precision,"fp64") &&
            adaptive && !strcmp(adaptive,"0") && (!cmd || !strcmp(cmd,"0")) &&
            !getenv("LIS_OPENCL_DEVICES") && !getenv("LIS_OPENCL_PRECON_AUTO") &&
            !getenv("LIS_OPENCL_PARILUT_FILL") && !getenv("LIS_OPENCL_FSAI_CAP") &&
            !getenv("LIS_OPENCL_ILU_TNS_DEGREE");
        if(!ilutp_profile || strcmp(ilutp_profile,"1") ||
           (!composite && strcmp(argv[4],"ilut")) ||
           !enabled || (strcmp(enabled,"0") && !profile_gpu) ||
           (strcmp(argv[3],"fgmres") && !composite_flexible)) {
            fprintf(stderr,"ILUTP benchmark profile requires LIS_OPENCL=0 or explicit FP64 native ISAI (composite requires opt-in) (no adaptive/command buffer/alternative precon), FGMRES or explicit composite FGCRO-DR, ilut or mfamg_ilutp, and profile=1\n");return 2;
        }
    }
    if(ras_option) {
        long nd=strtol(ras_option,&end,10);
        if(end==ras_option || *end || nd<2 || nd>16 ||
           !enabled || (strcmp(enabled,"0") && !(profile_gpu && composite)) || !ilutp_profile ||
           strcmp(ilutp_profile,"1") || strcmp(argv[3],"fgmres") ||
           (!composite && strcmp(argv[4],"ilut"))) {
            fprintf(stderr,"RAS benchmark requires CPU or explicit partition composite OpenCL FGMRES, ILUTP profile and 2..16 domains\n");
            return 2;
        }
        ras_domains=(int)nd;
    }
    /* Benchmark-only negative controls: allow requesting an unsupported
     * resident profile so CI can prove that the real solver declines it. */
    if(ras_overlap_option || ras_schur_option) {
        if(!ras_domains ||
           (ras_overlap_option && strcmp(ras_overlap_option,"0") &&
            strcmp(ras_overlap_option,"1") && strcmp(ras_overlap_option,"2")) ||
           (ras_schur_option && strcmp(ras_schur_option,"0") &&
            strcmp(ras_schur_option,"1"))) return 2;
        if(ras_overlap_option) ras_overlap=atoi(ras_overlap_option);
        if(ras_schur_option) ras_schur=atoi(ras_schur_option);
    }
    if(basis_file || basis_mode || fine_option || deep_option || smooth_option) {
        if(!is_mfamg || (basis_file && (!*basis_file || basis_mode)) ||
           (basis_mode && strcmp(basis_mode,"constant"))) {
            fprintf(stderr,"invalid MFAMG benchmark basis configuration\n");return 2;
        }
        if(fine_option) {
            if(strcmp(fine_option,"0") && strcmp(fine_option,"2") &&
               strcmp(fine_option,"3") && strcmp(fine_option,"4")) {
                fprintf(stderr,"invalid LIS_OPENCL_BENCH_MFAMG_FINE_AGG_FACTOR\n");return 2;
            }
            fine_factor=atoi(fine_option);
        }
        if(deep_option) {
            if(strcmp(deep_option,"0") && strcmp(deep_option,"1")) {
                fprintf(stderr,"invalid LIS_OPENCL_BENCH_MFAMG_DEEP_MERGE\n");return 2;
            }
            deep_merge=atoi(deep_option);
        }
        if(smooth_option) {
            if(strcmp(smooth_option,"1") && strcmp(smooth_option,"2") && strcmp(smooth_option,"3")) {
                fprintf(stderr,"invalid LIS_OPENCL_BENCH_MFAMG_SMOOTH_STEPS\n");return 2;
            }
            smooth_steps=atoi(smooth_option);
        }
    }
    if(recycle_option) {
        long nk=strtol(recycle_option,&end,10);
        /* Explicit intra-solve recycling only, with room for new directions. */
        if(strcmp(argv[3],"fgcrodr") || end==recycle_option || *end || nk<1 || nk>=restart) {
            fprintf(stderr,"invalid LIS_OPENCL_BENCH_RECYCLE_K\n");return 2;
        }
        recycle_k=(int)nk;
    }
    if(argc==6) {
        tol=strtod(argv[5],&end);
        if(*end || !isfinite(tol) || tol<=0) return 2;
    }
    if(lis_initialize(&argc,&argv)) return 1;
    if(lis_matrix_create(LIS_COMM_WORLD,&A) ||
       lis_vector_create(LIS_COMM_WORLD,&b) ||
       lis_vector_create(LIS_COMM_WORLD,&x) || lis_input(A,b,x,argv[1])) goto done;
    if(A->nprocs!=1) { fprintf(stderr,"benchmark currently requires one rank\n"); goto done; }
    if(A->matrix_type!=LIS_MATRIX_CSR) {
        if(lis_matrix_duplicate(A,&csr) || lis_matrix_set_type(csr,LIS_MATRIX_CSR) ||
           lis_matrix_convert(A,csr)) goto done;
        lis_matrix_destroy(A); A=csr; csr=NULL;
    }
    if(A->is_splited || A->n!=A->np || !A->ptr || !A->index || !A->value ||
       A->n<=0 || A->nnz<=0) goto done;
    lis_vector_destroy(b);b=NULL;
    lis_vector_destroy(x);x=NULL;
    if(lis_vector_duplicate(A,&x)) goto done;
    if(!strcmp(argv[2],"known")) {
        if(lis_vector_duplicate(A,&b)) goto done;
        for(i=0;i<A->n;++i) {
            double sum=0;
            for(j=A->ptr[i];j<A->ptr[i+1];++j) sum+=A->value[j];
            b->value[i]=sum; /* exact x=ones, computed on CPU */
        }
    } else {
        if(lis_vector_create(LIS_COMM_WORLD,&b) || lis_input_vector(b,argv[2])) goto done;
    }
    if(b->n!=A->n) goto done;
    /* Preserve the original operator and RHS outside the timed interval.
     * Solver-side storage conversion or scaling must not alter the reference. */
    n=A->n;nnz=A->nnz;
    if(ras_domains>n) { rc=2; goto done; }
    if(recycle_k && recycle_k>=n) {
        fprintf(stderr,"invalid LIS_OPENCL_BENCH_RECYCLE_K for matrix dimension\n");rc=2;goto done;
    }
    if((uintmax_t)n>=SIZE_MAX/sizeof(*ptr) || (uintmax_t)n>SIZE_MAX/sizeof(*rhs) ||
       (uintmax_t)nnz>SIZE_MAX/sizeof(*idx) || (uintmax_t)nnz>SIZE_MAX/sizeof(*val) ||
       A->ptr[0]!=0 || A->ptr[n]!=nnz) goto done;
    for(i=0;i<n;++i)
        if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] || A->ptr[i+1]>nnz || !isfinite(b->value[i])) goto done;
    for(j=0;j<nnz;++j)
        if(A->index[j]<0 || A->index[j]>=n || !isfinite(A->value[j])) goto done;
    ptr=malloc(((size_t)n+1)*sizeof(*ptr));idx=malloc((size_t)nnz*sizeof(*idx));
    val=malloc((size_t)nnz*sizeof(*val));rhs=malloc((size_t)n*sizeof(*rhs));
    if(!ptr || !idx || !val || !rhs) goto done;
    memcpy(ptr,A->ptr,((size_t)n+1)*sizeof(*ptr));
    memcpy(idx,A->index,(size_t)nnz*sizeof(*idx));
    for(j=0;j<nnz;++j) val[j]=(double)A->value[j];
    if(update_values) {
        baseval=malloc((size_t)nnz*sizeof(*baseval));
        if(!baseval)goto done;
        memcpy(baseval,val,(size_t)nnz*sizeof(*baseval));
    }
    for(i=0;i<n;++i) { rhs[i]=(double)b->value[i];bnorm=hypot(bnorm,rhs[i]); }
    if(!isfinite(bnorm)) goto done;
    option_len=snprintf(options,sizeof(options),"-i %s -p %s -scale none -print none "
        "-maxiter_noimp 0 -maxiter %d -restart %d -tol %.17g",
        argv[3],argv[4],maxiter,restart,tol);
    if(option_len<0 || option_len>=(int)sizeof(options)) goto done;
    if(recycle_k) {
        int added=snprintf(options+option_len,sizeof(options)-(size_t)option_len,
            " -fgcrodr_k %d -fgcrodr_intra 1",recycle_k);
        if(added<0 || added>=(int)(sizeof(options)-(size_t)option_len)) goto done;
        option_len+=added;
        fprintf(stderr,"LIS benchmark: FGCRO-DR restart=%d recycle_k=%d intra=1\n",restart,recycle_k);
    }
    if(fine_option || deep_option) {
        int added=snprintf(options+option_len,sizeof(options)-(size_t)option_len,
            " -mfamg_fine_agg_factor %d -mfamg_deep_sibling_merge %d",fine_factor,deep_merge);
        if(added<0 || added>=(int)(sizeof(options)-(size_t)option_len)) goto done;
        option_len+=added;
        fprintf(stderr,"LIS benchmark: MFAMG fine_agg_factor=%d deep_merge=%d\n",fine_factor,deep_merge);
    }
    if(smooth_option) {
        int added=snprintf(options+option_len,sizeof(options)-(size_t)option_len,
            " -mfamg_vcycle_smooth_steps %d",smooth_steps);
        if(added<0 || added>=(int)(sizeof(options)-(size_t)option_len)) goto done;
        option_len+=added;
        fprintf(stderr,"LIS benchmark: MFAMG vcycle_smooth_steps=%d per_side\n",smooth_steps);
    }
    if(ilutp_profile) {
        int added=snprintf(options+option_len,sizeof(options)-(size_t)option_len,
            " -ilutp 1 -ilutp_threshold 0.5 -ilut_equil 1 -ilut_rcm 1 -ilut_drop 0.005 -ilut_rate 8");
        if(added<0 || added>=(int)(sizeof(options)-(size_t)option_len)) goto done;
        option_len+=added;
        fprintf(stderr,"LIS benchmark: native ILUTP %s profile threshold=0.5 equil=1 rcm=1 drop=0.005 rate=8 composite=%d\n",
            profile_gpu?"OpenCL ISAI requested":"CPU",composite);
    }
    if(ras_domains) {
        int added=snprintf(options+option_len,sizeof(options)-(size_t)option_len,
            " -ilut_ras_overlap %d -ilut_ras_domains %d -ilut_schur %d",ras_overlap,ras_domains,ras_schur);
        if(added<0 || added>=(int)(sizeof(options)-(size_t)option_len)) goto done;
        option_len+=added;
        fprintf(stderr,"LIS benchmark: %s ILUTP partition domains=%d overlap=%d schur=%d\n",profile_gpu?"OpenCL":"CPU",ras_domains,ras_overlap,ras_schur);
    }
    for(repeat=0;repeat<repeats;++repeat) {
    rc=1;actual=0;residual=0;iter=0;status=LIS_SUCCESS;
    if(repeat) {
        if(A->matrix_type!=LIS_MATRIX_CSR || A->is_splited || A->n!=n || A->nnz!=nnz ||
           b->n!=n || !A->ptr || !A->index || !A->value ||
           memcmp(A->ptr,ptr,((size_t)n+1)*sizeof(*ptr)) ||
           memcmp(A->index,idx,(size_t)nnz*sizeof(*idx))) goto done;
        for(j=0;j<nnz;++j) if((double)A->value[j]!=val[j]) goto done;
        for(i=0;i<n;++i) if((double)b->value[i]!=rhs[i]) goto done;
        if(update_values) {
            /* Alternate A and D*A*D, preserving CSR structure, symmetry
             * and positive definiteness when present. Recompute known RHS
             * and independent residual reference outside the solve timer. */
            bnorm=0;
            for(i=0;i<n;++i) {
                double di=(repeat&1)?1.01+0.01*(double)(i%3):1.0;
                double sum=0;
                for(j=ptr[i];j<ptr[i+1];++j) {
                    double dj=(repeat&1)?1.01+0.01*(double)(idx[j]%3):1.0;
                    A->value[j]=baseval[j]*(di*dj);
                    val[j]=(double)A->value[j];
                    if(!isfinite(val[j]))goto done;
                    sum+=val[j];
                }
                b->value[i]=sum;rhs[i]=(double)b->value[i];
                if(!isfinite(rhs[i]))goto done;
                bnorm=hypot(bnorm,rhs[i]);
            }
            if(!isfinite(bnorm))goto done;
        }
    }
    if(lis_vector_set_all(0,x) || lis_solver_create(&solver) ||
       lis_solver_set_option(options,solver)) goto done;
    if(is_mfamg) {
        /* Interpolation basis only; no nullspace projection or constraint. */
        if(basis_file) {
            if(!set_file_basis(A,solver,basis_file)) {rc=2;goto done;}
        } else {
            if(!basis_mode || strcmp(basis_mode,"constant")) {
                fprintf(stderr,"MFAMG benchmark requires explicit constant or Matrix Market file basis\n");
                rc=2;goto done;
            }
            if(lis_vector_duplicate(A,&basis) || lis_vector_set_all(1.0,basis) ||
               lis_solver_set_amg_coarse_basis(solver,1,&basis)) goto done;
            lis_vector_destroy(basis);basis=NULL;
            fprintf(stderr,"LIS benchmark: MFAMG interpolation basis=constant\n");
        }
    }
    begin=lis_wtime();
    call_status=lis_solve(A,b,x,solver);
    elapsed=lis_wtime()-begin;
    /* lis_solve may return success while solver->retcode is non-success. */
    if(lis_solver_get_status(solver,&status) || lis_solver_get_iter(solver,&iter) ||
       lis_solver_get_residualnorm(solver,&residual) ||
       lis_solver_get_timeex(solver,&time,&itime,&ptime,&pc,&pi)) goto done;
    if(call_status!=LIS_SUCCESS) status=call_status;
    for(i=0;i<n;++i) {
        double ax=0;
        if(!isfinite(x->value[i])) { actual=NAN;break; }
        for(j=ptr[i];j<ptr[i+1];++j) ax+=val[j]*(double)x->value[idx[j]];
        if(!isfinite(ax)) { actual=NAN;break; }
        actual=hypot(actual,rhs[i]-ax);
    }
    actual=bnorm>0?actual/bnorm:actual;
    puts("requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s,lis_s,iteration_s,precon_s");
    printf("%s,%s,%s,%lld,%lld,%lld,%lld,%.17g,%.17g,%.9g,%.9g,%.9g,%.9g\n",
           enabled&&(!strcmp(enabled,"1")||!strcmp(enabled,"auto"))?"opencl":"cpu",argv[3],argv[4],
           (long long)n,(long long)nnz,(long long)status,(long long)iter,
           (double)residual,actual,elapsed,time,itime,ptime);
    rc=(status!=LIS_SUCCESS || !isfinite((double)residual) || residual<0 || residual>tol ||
        !isfinite(actual) || actual>tol);
    fflush(stdout);
    if(rc) goto done;
    lis_solver_destroy(solver);solver=NULL;
    }
done:
    free(ptr);free(idx);free(val);free(rhs);free(baseval);
    if(basis) lis_vector_destroy(basis);
    if(solver) lis_solver_destroy(solver);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(csr) lis_matrix_destroy(csr);
    if(A) lis_matrix_destroy(A);
    lis_finalize();
    return rc;
}
