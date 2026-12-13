/*
 * Regression for opt-in serial MFAMG + pivoted ILUTP residual composition.
 * Covers actual lis_solve, repeated application, and missing near-nullspace.
 * This synthetic matrix is not an end-to-end contact simulation.
 */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include <math.h>
#include <stdio.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "lis.h"
#include "lis_precon.h"
#include "../src/precon/lis_ilut_ras_export.h"

static LIS_INT
make_matrix(LIS_MATRIX *A,LIS_INT n)
{
    LIS_INT err,i,is,ie;
    err=lis_matrix_create(LIS_COMM_WORLD,A);
    if(err) return err;
    err=lis_matrix_set_size(*A,0,n);
    if(err) return err;
    err=lis_matrix_get_range(*A,&is,&ie);
    if(err) return err;
    for(i=is;i<ie;i++)
    {
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,4.0,*A);
        if(err) return err;
        if(i>0)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-0.5,*A);
            if(err) return err;
        }
        if(i<n-1)
        {
            err=lis_matrix_set_value(LIS_INS_VALUE,i,i+1,1.0,*A);
            if(err) return err;
        }
    }
    err=lis_matrix_set_type(*A,LIS_MATRIX_CSR);
    if(err) return err;
    return lis_matrix_assemble(*A);
}

static int
solve_profile(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR exact,LIS_VECTOR x,
              int composite)
{
    LIS_SOLVER solver=NULL;
    LIS_VECTOR modes[1];
    LIS_INT err,i;
    double max_error=0.0;
    int failed=0;
    modes[0]=exact;
    err=lis_solver_create(&solver);
    if(err) return 1;
    err=lis_solver_set_option(
        composite ?
        "-i fgmres -p mfamg_ilutp -scale none "
        "-ilutp_threshold 0.5 -ilut_equil 1 "
        "-ilut_drop 0.005 -ilut_rate 8 "
        "-mfamg_block_size 1 -restart 16 -maxiter 160 "
        "-tol 1e-9 -print none" :
        "-i fgmres -p mfamg -scale none "
        "-mfamg_block_size 1 -restart 16 -maxiter 160 "
        "-tol 1e-9 -print none",
        solver);
    if(err) { failed=1; goto cleanup; }
    err=lis_solver_set_near_nullspace(solver,1,modes);
    if(err) { failed=1; goto cleanup; }

    for(i=0;i<2;i++)
    {
        LIS_INT j;
        lis_vector_set_all(0.0,x);
        err=lis_solve(A,b,x,solver);
        if(err || solver->retcode!=LIS_SUCCESS)
        {
            fprintf(stderr,"%s solve #%d failed err=%d status=%d\n",
                composite?"MFAMG_ILUTP":"MFAMG",(int)i,
                (int)err,(int)solver->retcode);
            failed=1;
            goto cleanup;
        }
        max_error=0.0;
        for(j=0;j<x->n;j++)
        {
            double e=fabs((double)(x->value[j]-exact->value[j]));
            if(!isfinite(e)) { failed=1; goto cleanup; }
            if(e>max_error) max_error=e;
        }
        if(max_error>1e-6)
        {
            fprintf(stderr,"%s max exact solution error=%e\n",
                composite?"MFAMG_ILUTP":"MFAMG",max_error);
            failed=1;
            goto cleanup;
        }
    }
cleanup:
    if(solver!=NULL) lis_solver_destroy(solver);
    return failed;
}

static int
reject_missing_modes(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x)
{
    LIS_SOLVER solver=NULL;
    LIS_INT err;
    int failed=0;
    if(lis_solver_create(&solver)) return 1;
    err=lis_solver_set_option(
        "-i fgmres -p mfamg_ilutp -scale none "
        "-maxiter 20 -tol 1e-8 -print none",solver);
    if(err) { failed=1; goto cleanup; }
    lis_vector_set_all(0.0,x);
    err=lis_solve(A,b,x,solver);
    if(err==LIS_SUCCESS)
    {
        fprintf(stderr,"MFAMG_ILUTP unexpectedly accepted missing modes\n");
        failed=1;
    }
cleanup:
    lis_solver_destroy(solver);
    return failed;
}


/* Verify that all newly-owned state is initially NULL. */
static int test_zero_init(void)
{
    struct LIS_PRECON_STRUCT p;
    memset(&p,0xa5,sizeof(p));
    if(lis_precon_init(&p) || p.user_data!=NULL)
    {
        fprintf(stderr,"composite pointer not cleared by lis_precon_init\n");
        return 1;
    }
    return 0;
}

/* Check setup rejection while leaving the original matrix unmodified. */
static int reject_setup(LIS_MATRIX A,LIS_VECTOR exact,const char *label,
                        int adds,int bad_scale,int hybrid,int bad_threads,int extra)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON precon=NULL;
    LIS_VECTOR modes[1];
    LIS_INT err;
    int failed=0;
#ifdef _OPENMP
    int old_threads=omp_get_max_threads();
    if(bad_threads) omp_set_num_threads(2);
#else
    if(bad_threads) return 0;
#endif
    modes[0]=exact;
    err=lis_solver_create(&solver);
    if(err) { failed=1; goto done; }
    err=lis_solver_set_option(hybrid ?
        "-i fgmres -p hybrid -hybrid_i gmres -hybrid_p mfamg_ilutp "
        "-scale none -print none" :
        "-i fgmres -p mfamg_ilutp -scale none -print none",solver);
    if(err) { failed=1; goto done; }
    err=lis_solver_set_near_nullspace(solver,1,modes);
    if(err) { failed=1; goto done; }
    err=lis_solver_set_matrix(A,solver);
    if(err) { failed=1; goto done; }
    if(adds) solver->options[LIS_OPTIONS_ADDS]=LIS_TRUE;
    if(bad_scale) solver->options[LIS_OPTIONS_SCALE]=LIS_SCALE_JACOBI;
    if(extra==1) solver->ilutp_threshold=0.0;
    if(extra==2) solver->ilut_ras_domains=4; /* domains without RAS */
    if(extra==3) solver->ilut_schur=1;
    if(extra==4)
    {
        solver->ilut_ras_overlap=1;
        solver->ilut_ras_domains=A->n+1; /* invalid domain count */
    }
    err=lis_precon_create(solver,&precon);
    if(err==LIS_SUCCESS)
    {
        fprintf(stderr,"%s unexpectedly accepted\n",label);
        failed=1;
        lis_precon_destroy(precon);
    }
    /* A failed lis_precon_create has already destroyed *precon. */
    precon=NULL;
done:
    if(solver) lis_solver_destroy(solver);
#ifdef _OPENMP
    if(bad_threads) omp_set_num_threads(old_threads);
#endif
    return failed;
}

/* Six setup/apply/teardown cycles, each with an in-place (b==x) apply. */
static int test_owned_lifecycle(LIS_MATRIX A,LIS_VECTOR b,
                                LIS_VECTOR exact,LIS_VECTOR x)
{
    LIS_VECTOR reference=NULL,modes[1];
    int failed=0,k;
    LIS_INT err,j;
    modes[0]=exact;
    if(lis_vector_duplicate(A,&reference)) return 1;
    for(k=0;k<6;k++)
    {
        LIS_SOLVER solver=NULL;
        LIS_PRECON precon=NULL;
        void *opaque=&err;
        err=lis_solver_create(&solver);
        if(err) { failed=1; goto finish_iteration; }
        err=lis_solver_set_option(
            "-i fgmres -p mfamg_ilutp -scale none "
            "-ilutp_threshold 0.5 -ilut_equil 1 -print none",solver);
        if(err) { failed=1; goto finish_iteration; }
        err=lis_solver_set_near_nullspace(solver,1,modes);
        if(err) { failed=1; goto finish_iteration; }
        err=lis_solver_set_matrix(A,solver);
        if(err) { failed=1; goto finish_iteration; }
        err=lis_precon_create(solver,&precon);
        if(err)
        {
            precon=NULL; /* factory already freed failed preconditioner */
            failed=1;
            goto finish_iteration;
        }
        solver->precon=precon;
        /* The built-in owns user_data. Public USERDEF accessors must fail
         * without overwriting or exposing the composite state pointer. */
        err=lis_precon_set_user_data(precon,NULL);
        if(err!=LIS_ERR_NOT_IMPLEMENTED)
        {
            fprintf(stderr,"composite user_data setter not rejected\n");
            failed=1;
            goto finish_iteration;
        }
        err=lis_precon_get_user_data(precon,&opaque);
        if(err!=LIS_ERR_NOT_IMPLEMENTED || opaque!=&err)
        {
            fprintf(stderr,"composite user_data getter not rejected\n");
            failed=1;
            goto finish_iteration;
        }
        err=lis_psolve(solver,b,reference);
        if(err) { failed=1; goto finish_iteration; }
        err=lis_vector_copy(b,x);
        if(err) { failed=1; goto finish_iteration; }
        err=lis_psolve(solver,x,x);
        if(err) { failed=1; goto finish_iteration; }
        for(j=0;j<x->n;j++)
        {
            double d=fabs((double)(x->value[j]-reference->value[j]));
            if(!isfinite(d) || d>1e-10)
            {
                fprintf(stderr,"in-place apply differs from ordinary apply\n");
                failed=1;
                break;
            }
        }
finish_iteration:
        if(precon)
        {
            lis_precon_destroy(precon);
            if(solver) solver->precon=NULL;
        }
        if(solver) lis_solver_destroy(solver);
        if(failed) break;
    }
    lis_vector_destroy(reference);
    return failed;
}


/*
 * A contact/Newton application may mutate matrix values in place. Its
 * recorded numerical generation must invalidate both prebuilt factors.
 * Marking a mutation (without actually altering values) is sufficient.
 */
static int test_stale_matrix_rejection(LIS_MATRIX A,LIS_VECTOR b,
                                       LIS_VECTOR exact,LIS_VECTOR x)
{
    LIS_SOLVER solver=NULL;
    LIS_PRECON precon=NULL;
    LIS_VECTOR modes[1];
    LIS_INT err;
    int failed=0;
    modes[0]=exact;
    err=lis_solver_create(&solver);
    if(err) return 1;
    err=lis_solver_set_option(
        "-i fgmres -p mfamg_ilutp -scale none "
        "-ilutp_threshold 0.5 -print none",solver);
    if(err) { failed=1; goto done; }
    err=lis_solver_set_near_nullspace(solver,1,modes);
    if(err) { failed=1; goto done; }
    err=lis_solver_set_matrix(A,solver);
    if(err) { failed=1; goto done; }
    err=lis_precon_create(solver,&precon);
    if(err)
    {
        precon=NULL;
        failed=1;
        goto done;
    }
    solver->precon=precon;
    err=lis_psolve(solver,b,x);
    if(err) { failed=1; goto done; }

    err=lis_matrix_mark_values_changed(A);
    if(err) { failed=1; goto done; }
    err=lis_psolve(solver,b,x);
    if(err==LIS_SUCCESS)
    {
        fprintf(stderr,"stale matrix generation was not rejected\n");
        failed=1;
    }
done:
    if(precon)
    {
        lis_precon_destroy(precon);
        solver->precon=NULL;
    }
    lis_solver_destroy(solver);
    return failed;
}


#ifdef _OPENMP
/*
 * The global ILUTP mode deliberately rejects multiple threads. An explicit
 * RAS overlap instead partitions the ILUTP factors across OpenMP workers.
 * Run actual two/four-worker teams, original-system residual checks and
 * repeated solves to verify stable numerical results and state teardown.
 */
static int check_parallel_ras(LIS_MATRIX A,LIS_VECTOR b,
                              LIS_VECTOR exact,LIS_VECTOR x)
{
    struct {
        int threads,overlap,full,schur;
    } cases[]={{1,0,0,0},{1,1,0,0},{2,0,0,0},{2,1,0,0},{4,1,0,0},{4,2,1,0},{2,1,0,1},{4,1,0,1}};
    const int original_threads=omp_get_max_threads();
    const int original_dynamic=omp_get_dynamic();
    LIS_VECTOR first=NULL,residual=NULL,two_thread_reference=NULL,modes[1];
    LIS_REAL bnorm,rnorm;
    int failed=0,c,k;
    LIS_INT err,j;
    modes[0]=exact;
    omp_set_dynamic(0);
    err=lis_vector_duplicate(A,&first);
    if(err) { failed=1; goto cleanup; }
    err=lis_vector_duplicate(A,&residual);
    if(err) { failed=1; goto cleanup; }
    err=lis_vector_duplicate(A,&two_thread_reference);
    if(err) { failed=1; goto cleanup; }
    err=lis_vector_nrm2(b,&bnorm);
    if(err || !(bnorm>0.0)) { failed=1; goto cleanup; }

    for(c=0;c<(int)(sizeof(cases)/sizeof(cases[0]));c++)
    {
        LIS_SOLVER solver=NULL;
        int workers=cases[c].threads,actual_workers=0;
        char options[512];
        omp_set_num_threads(workers);
#pragma omp parallel num_threads(workers) reduction(+:actual_workers)
        {
            actual_workers++;
        }
        if(actual_workers!=workers)
        {
            fprintf(stderr,"OpenMP runtime gave %d instead of %d threads\n",
                    actual_workers,workers);
            failed=1;
            break;
        }
        if(snprintf(options,sizeof(options),
            "-i fgmres -p mfamg_ilutp -scale none -print none "
            "-mfamg_block_size 1 -restart 16 -maxiter 160 -tol 1e-9 "
            "-ilutp_threshold 0.5 -ilut_equil 1 "
            "-ilut_rcm 1 -ilut_row_scale 1 "
            "-ilut_drop 0.005 -ilut_rate 8 "
            "-ilut_ras_domains 4 -ilut_ras_overlap %d "
            "-ilutp_full %d -ilutp_full_limit 1024 -ilut_schur %d",
            cases[c].overlap,cases[c].full,cases[c].schur)>=(int)sizeof(options))
        {
            failed=1;
            break;
        }
        err=lis_solver_create(&solver);
        if(err) { failed=1; break; }
        err=lis_solver_set_option(options,solver);
        if(err) { failed=1; goto case_cleanup; }
        err=lis_solver_set_near_nullspace(solver,1,modes);
        if(err) { failed=1; goto case_cleanup; }

        for(k=0;k<2;k++)
        {
            double max_error=0.0,max_repeat=0.0;
            err=lis_vector_set_all(0.0,x);
            if(err) { failed=1; goto case_cleanup; }
            err=lis_solve(A,b,x,solver);
            if(err || solver->retcode!=LIS_SUCCESS)
            {
                fprintf(stderr,
                   "MFAMG_ILUTP_RAS threads=%d overlap=%d full=%d solve=%d "
                   "error=%d status=%d\n",workers,cases[c].overlap,
                   cases[c].full,k,(int)err,(int)solver->retcode);
                failed=1;
                goto case_cleanup;
            }
            err=lis_matvec(A,x,residual);
            if(err) { failed=1; goto case_cleanup; }
            err=lis_vector_axpy((LIS_SCALAR)-1.0,b,residual);
            if(err) { failed=1; goto case_cleanup; }
            err=lis_vector_nrm2(residual,&rnorm);
            if(err) { failed=1; goto case_cleanup; }
            for(j=0;j<x->n;j++)
            {
                double d=fabs((double)(x->value[j]-exact->value[j]));
                if(d>max_error) max_error=d;
                if(k)
                {
                    d=fabs((double)(x->value[j]-first->value[j]));
                    if(d>max_repeat) max_repeat=d;
                }
            }
            if(!isfinite((double)rnorm) || rnorm/bnorm>1e-8 ||
               !isfinite(max_error) || max_error>1e-6 ||
               !isfinite(max_repeat) || max_repeat>1e-9)
            {
                fprintf(stderr,"RAS numerical check failed: threads=%d "
                       "overlap=%d full=%d relres=%e xerr=%e repeat=%e\n",
                       workers,cases[c].overlap,cases[c].full,
                       (double)(rnorm/bnorm),max_error,max_repeat);
                failed=1;
                goto case_cleanup;
            }
            if(!k)
            {
                err=lis_vector_copy(x,first);
                if(err) { failed=1; goto case_cleanup; }
            }
            if(k && cases[c].overlap==1 && !cases[c].full && !cases[c].schur)
            {
                if(workers==2)
                {
                    /* Same operator and four RAS domains: remember its
                     * result for an exact cross-thread comparison. */
                    err=lis_vector_copy(x,two_thread_reference);
                    if(err) { failed=1; goto case_cleanup; }
                }
                else if(workers==4)
                {
                    if(memcmp(x->value,two_thread_reference->value,
                              (size_t)x->n*sizeof(*x->value))!=0)
                    {
                        fprintf(stderr,
                            "RAS solutions differ bitwise: 2 vs 4 workers "
                            "with overlap=1 and four domains\n");
                        failed=1;
                        goto case_cleanup;
                    }
                    printf("MFAMG_ILUTP_RAS_BITWISE threads=2_vs_4 "
                           "overlap=1 domains=4 PASS\n");
                }
            }
        }
        printf("MFAMG_ILUTP_RAS threads=%d overlap=%d full=%d "
               "physical_relres=%.9e DETERMINISTIC PASS\n",
               workers,cases[c].overlap,cases[c].full,
               (double)(rnorm/bnorm));
case_cleanup:
        lis_solver_destroy(solver);
        if(failed) break;
    }

cleanup:
    if(two_thread_reference) lis_vector_destroy(two_thread_reference);
    if(residual) lis_vector_destroy(residual);
    if(first) lis_vector_destroy(first);
    omp_set_num_threads(original_threads);
    omp_set_dynamic(original_dynamic);
    return failed;
}
#endif

/* The Schur correction acts inside the ILUTP child, not on the
 * outer solution. Check both residual and exact solution with explicit
 * RAS, then verify sequence reuse and invalidation on option change. */
static int check_composite_schur(LIS_MATRIX A,LIS_VECTOR b,
                                 LIS_VECTOR exact,LIS_VECTOR x)
{
    LIS_SOLVER s=NULL;
    LIS_VECTOR r=NULL;
    LIS_PRECON kept=NULL;
    LIS_REAL nr,nb;
    LIS_INT i,pass,status;
    int failed=1;
    if(lis_solver_create(&s) || lis_vector_duplicate(A,&r) ||
       lis_solver_set_option("-i fgmres -p mfamg_ilutp -scale none "
          "-ilut_ras_overlap 1 -ilut_ras_domains 4 -ilutp_threshold 0.5 "
          "-ilut_schur 1 -maxiter 160 -restart 16 -tol 1e-9 -print none",s) ||
       lis_solver_set_amg_coarse_basis(s,1,&exact) ||
       lis_vector_nrm2(b,&nb) || !(nb>0))goto done;
    for(pass=0;pass<3;pass++)
    {
        if(pass==2)
        {
            if(lis_solver_set_option("-ilut_schur 0",s))goto done;
            kept=NULL;
        }
        if(lis_vector_set_all((LIS_SCALAR)0,x) ||
           lis_solve_sequence(A,b,x,s) ||
           lis_solver_get_status(s,&status) || status!=LIS_SUCCESS ||
           !s->sequence_precon ||
           (kept && s->sequence_precon!=kept) ||
           s->sequence_precon_ilut_schur!=s->ilut_schur ||
           lis_matvec(A,x,r) || lis_vector_axpy((LIS_SCALAR)-1,b,r) ||
           lis_vector_nrm2(r,&nr) || !(nr/nb<1e-8))goto done;
        for(i=0;i<x->n;i++)
            if(!(fabs((double)(x->value[i]-exact->value[i]))<1e-6))
                goto done;
        kept=s->sequence_precon;
    }
    failed=0;
done:
    if(s)lis_solver_destroy(s);
    if(r)lis_vector_destroy(r);
    printf("MFAMG_ILUTP_RAS_SCHUR %s\n",failed?"FAILED":"PASSED");
    return failed;
}


#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
static int check_partition_export(LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR exact,LIS_VECTOR x)
{
    LIS_ILUT_RAS_EXPORT p={0},q={0};
    LIS_SOLVER s=NULL,c=NULL;
    LIS_PRECON pc=NULL,cp=NULL;
    LIS_VECTOR v=NULL,ref=NULL;
    LIS_INT i,k,case_id;
    int failed=1;
    if(sizeof(LIS_INT)!=sizeof(int) || sizeof(LIS_SCALAR)!=sizeof(double)) return 0;
    if(lis_vector_duplicate(A,&v) || lis_vector_duplicate(A,&ref)) goto done;
    for(case_id=0;case_id<3;case_id++) {
        char opts[512];
        int domains=case_id==0?3:4,overlap=case_id==2?1:0;
        snprintf(opts,sizeof(opts),"-i fgmres -p ilut -scale none -print none "
                 "-ilutp 1 -ilutp_threshold 0.5 -ilut_rcm 1 -ilut_equil 1 "
                 "-ilut_drop 0.005 -ilut_rate 8 -ilut_ras_overlap %d -ilut_ras_domains %d",overlap,domains);
        if(lis_solver_create(&s) || lis_solver_set_option(opts,s) ||
           lis_solver_set_matrix(A,s)) goto done;
        if(lis_precon_create(s,&pc)) {pc=NULL;goto done;}
        s->precon=pc;
        if(overlap) {
            if(lis_ilut_ras_export(s,&p) || p.n) goto done;
        } else {
            if(!lis_ilut_ras_export(s,&p) || p.n!=A->n || p.domains!=domains ||
               lis_ilut_ras_export(s,&p)) goto done;
            for(k=0;k<3;k++) {
                for(i=0;i<A->n;i++) v->value[i]=sin(.37*(i+1)*(k+1))+.1*k;
                if(lis_psolve(s,v,ref) || !lis_ilut_ras_export_apply(&p,v->value,x->value)) goto done;
                for(i=0;i<A->n;i++)
                    if(!isfinite(x->value[i]) || fabs(x->value[i]-ref->value[i])>1e-12*(1+fabs(ref->value[i]))) goto done;
                if(!lis_ilut_ras_export_apply(&p,v->value,v->value)) goto done;
                for(i=0;i<A->n;i++)
                    if(fabs(v->value[i]-ref->value[i])>1e-12*(1+fabs(ref->value[i]))) goto done;
            }
        }
        lis_ilut_ras_export_destroy(&p);
        lis_precon_destroy(pc);pc=NULL;s->precon=NULL;lis_solver_destroy(s);s=NULL;
    }
    if(lis_solver_create(&c) ||
       lis_solver_set_option("-i fgmres -p mfamg_ilutp -scale none -print none "
           "-ilutp_threshold 0.5 -ilut_rcm 1 -ilut_equil 1 "
           "-ilut_drop 0.005 -ilut_rate 8 -ilut_ras_overlap 0 -ilut_ras_domains 3",c) ||
       lis_solver_set_amg_coarse_basis(c,1,&exact) || lis_solver_set_matrix(A,c)) goto done;
    if(lis_precon_create(c,&cp)) {cp=NULL;goto done;}
    c->precon=cp;
    if(!lis_mfamg_ilutp_ras_export(c,&q) || q.n!=A->n || q.domains!=3 ||
       !lis_ilut_ras_export_apply(&q,b->value,x->value)) goto done;
    if(lis_matrix_mark_values_changed(A)) goto done;
    lis_ilut_ras_export_destroy(&q);
    if(lis_mfamg_ilutp_ras_export(c,&q) || q.n) goto done;
    failed=0;
done:
    lis_ilut_ras_export_destroy(&p);lis_ilut_ras_export_destroy(&q);
    if(pc) {lis_precon_destroy(pc);s->precon=NULL;}
    if(cp) {lis_precon_destroy(cp);c->precon=NULL;}
    if(s) lis_solver_destroy(s);
    if(c) lis_solver_destroy(c);
    if(v) lis_vector_destroy(v);
    if(ref) lis_vector_destroy(ref);
    printf("MFAMG_ILUTP_PARTITION_EXPORT %s\n",failed?"FAILED":"PASS");
    return failed;
}
#endif

int main(int argc,char **argv)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,exact=NULL,x=NULL;
    LIS_INT err;
    int failed=0;
    int parallel_ras=(argc==2 && strcmp(argv[1],"--parallel-ras")==0);
#ifdef _OPENMP
    int old_threads=omp_get_max_threads();
#endif
    err=lis_initialize(&argc,&argv);
    if(err) return 1;
#ifdef _OPENMP
    /* Global native ILUTP has a serial pivot-sequence restriction. */
    omp_set_num_threads(1);
#endif

    err=make_matrix(&A,32);
    if(err) { failed=1; goto cleanup; }
    if(lis_vector_duplicate(A,&b) ||
       lis_vector_duplicate(A,&exact) ||
       lis_vector_duplicate(A,&x))
    {
        failed=1;
        goto cleanup;
    }
    lis_vector_set_all(1.0,exact);
    err=lis_matvec(A,exact,b);
    if(err) { failed=1; goto cleanup; }

    if(parallel_ras)
    {
#ifdef _OPENMP
        if(A->nprocs==1)
            failed|=check_parallel_ras(A,b,exact,x);
        else
            fprintf(stderr,"MFAMG_ILUTP_RAS SKIP: multi-rank test\n");
#else
        fprintf(stderr,"MFAMG_ILUTP_RAS requires an OpenMP build\n");
        failed=1;
#endif
        goto cleanup;
    }

    failed|=test_zero_init();
    if(!failed && A->nprocs!=1)
    {
        failed|=reject_setup(A,exact,"multi-rank matrix",0,0,0,0,0);
        if(!failed) printf("MFAMG_ILUTP multi-rank rejection PASSED\n");
        goto cleanup;
    }
#ifdef _COMPLEX
    if(!failed) failed|=reject_setup(A,exact,"complex scalar build",0,0,0,0,0);
    if(!failed) printf("MFAMG_ILUTP complex scalar rejection PASSED\n");
    goto cleanup;
#endif
    if(!failed) failed|=solve_profile(A,b,exact,x,1);
    if(!failed) failed|=solve_profile(A,b,exact,x,0);
    if(!failed) failed|=test_owned_lifecycle(A,b,exact,x);
    if(!failed) failed|=reject_missing_modes(A,b,x);
    if(!failed) failed|=reject_setup(A,exact,"Additive Schwarz",1,0,0,0,0);
    if(!failed) failed|=reject_setup(A,exact,"non-none scaling",0,1,0,0,0);
    if(!failed) failed|=reject_setup(A,exact,"Hybrid nesting",0,0,1,0,0);
    if(!failed) failed|=reject_setup(A,exact,"legacy ILUT threshold zero",0,0,0,0,1);
    if(!failed) failed|=reject_setup(A,exact,"RAS domains without overlap",0,0,0,0,2);
    if(!failed) failed|=reject_setup(A,exact,"invalid RAS domains",0,0,0,0,4);
    if(!failed) failed|=reject_setup(A,exact,"ILUT Schur without RAS",0,0,0,0,3);
    if(!failed) failed|=check_composite_schur(A,b,exact,x);
#ifdef _OPENMP
    if(!failed) failed|=reject_setup(A,exact,"multiple OpenMP threads",0,0,0,1,0);
#endif
    if(!failed) failed|=test_stale_matrix_rejection(A,b,exact,x);
#if defined(LIS_ENABLE_OPENCL) && !defined(USE_MPI) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
    if(!failed) failed|=check_partition_export(A,b,exact,x);
#endif
    if(!failed) printf("MFAMG_ILUTP serial and rejection regressions PASSED\n");

cleanup:
    if(x) lis_vector_destroy(x);
    if(exact) lis_vector_destroy(exact);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
#ifdef _OPENMP
    omp_set_num_threads(old_threads);
#endif
    lis_finalize();
    return failed?1:0;
}
