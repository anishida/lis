#include "lis.h"
#include "lis_solver_options.h"
#include "lis_solver_capabilities.h"
#include <stdio.h>
#include <math.h>
#include <string.h>

static void test_monitor(
    struct LIS_SOLVER_STRUCT *solver,
    LIS_INT iter,
    LIS_REAL residual,
    LIS_REAL tolerance,
    LIS_INT residual_kind,
    void *user_data)
{
    (void)solver; (void)iter; (void)residual; (void)tolerance;
    (void)residual_kind; (void)user_data;
}

static LIS_INT test_convergence(
    struct LIS_SOLVER_STRUCT *solver,
    LIS_INT iter,
    LIS_REAL residual,
    LIS_REAL tolerance,
    LIS_INT residual_kind,
    void *user_data)
{
    (void)solver; (void)iter; (void)residual; (void)tolerance;
    (void)residual_kind; (void)user_data;
    return LIS_FALSE;
}

static int build_diagonal_problem(
    LIS_MATRIX *A,
    LIS_VECTOR *b,
    LIS_VECTOR *x)
{
    LIS_INT err,i;

    *A = NULL;
    *b = NULL;
    *x = NULL;

    err = lis_matrix_create(LIS_COMM_WORLD,A);
    if(err) return 1;
    err = lis_matrix_set_size(*A,0,4);
    if(err) return 1;

    for(i=0;i<4;i++)
    {
        err = lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)(2.0+i),*A);
        if(err) return 1;
    }

    err = lis_matrix_set_type(*A,LIS_MATRIX_CSR);
    if(err) return 1;
    err = lis_matrix_assemble(*A);
    if(err) return 1;

    err = lis_vector_duplicate(*A,b);
    if(err) return 1;
    err = lis_vector_duplicate(*A,x);
    if(err) return 1;
    err = lis_vector_set_all((LIS_SCALAR)1.0,*b);
    if(err) return 1;
    err = lis_vector_set_all((LIS_SCALAR)0.0,*x);
    if(err) return 1;

    return 0;
}

static int check_report_snapshot(
    LIS_SOLVER solver,LIS_INT expected_status,const char *stage)
{
    LIS_SOLVE_REPORT snapshot;
    LIS_REAL residual;
    LIS_INT status,iter,iter_double,iter_quad;
    double time,itime,ptime,p_c_time,p_i_time;
    LIS_INT err;

    err=lis_solver_get_report(solver,&snapshot);
    if(err) return 1;
    if(lis_solver_get_status(solver,&status) ||
       lis_solver_get_iterex(solver,&iter,&iter_double,&iter_quad) ||
       lis_solver_get_residualnorm(solver,&residual) ||
       lis_solver_get_timeex(solver,&time,&itime,&ptime,&p_c_time,&p_i_time))
        return 1;
    if(snapshot.status!=expected_status || snapshot.status!=status ||
       snapshot.iterations!=iter ||
       snapshot.iterations_double!=iter_double ||
       snapshot.iterations_quad!=iter_quad ||
       snapshot.residual_norm!=residual ||
       snapshot.time!=time || snapshot.iteration_time!=itime ||
       snapshot.preconditioner_time!=ptime ||
       snapshot.preconditioner_create_time!=p_c_time ||
       snapshot.preconditioner_iteration_time!=p_i_time)
    {
        fprintf(stderr,"report snapshot mismatch: %s\n",stage);
        return 1;
    }
    return 0;
}

/* Isolate the typed API from legacy text-option parsing for leak checks.
 * The full regression is still run separately without suppressing failures.
 */
static int test_typed_api_isolated(int argc,char **argv)
{
    LIS_SOLVER solver=NULL;
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_REAL tol;
    LIS_INT maxiter,err;
    int failed=0;

    argc=1; /* --typed-only is a test harness flag, not a LIS option. */
    err=lis_initialize(&argc,&argv);
    if(err) return 1;
    err=lis_solver_create(&solver);
    if(err){failed=1;goto done;}
    if(check_report_snapshot(solver,LIS_SUCCESS,"typed-only-before-solve"))
        failed=1;
    if(lis_solver_set_tolerance(solver,(LIS_REAL)1.0e-8) ||
       lis_solver_set_maxiter(solver,15))
        failed=1;
    if(lis_solver_set_tolerance(solver,(LIS_REAL)0.0) ||
       lis_solver_set_maxiter(solver,0) ||
       lis_solver_get_tolerance(solver,&tol) ||
       lis_solver_get_maxiter(solver,&maxiter) ||
       tol!=(LIS_REAL)0.0 || maxiter!=0)
        failed=1;
    if(lis_solver_set_tolerance(solver,(LIS_REAL)NAN)==LIS_SUCCESS ||
       lis_solver_set_tolerance(solver,(LIS_REAL)INFINITY)==LIS_SUCCESS ||
       lis_solver_set_maxiter(solver,-1)==LIS_SUCCESS ||
       lis_solver_get_tolerance(solver,&tol) ||
       lis_solver_get_maxiter(solver,&maxiter) ||
       tol!=(LIS_REAL)0.0 || maxiter!=0)
        failed=1;
    if(!failed && build_diagonal_problem(&A,&b,&x))
        failed=1;
    if(!failed)
    {
        solver->options[LIS_OPTIONS_SOLVER]=0;
        err=lis_solve(A,b,x,solver);
        if(err==LIS_SUCCESS ||
           check_report_snapshot(solver,err,"typed-only-after-failure"))
            failed=1;
    }
done:
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(solver)lis_solver_destroy(solver);
    lis_finalize();
    printf("SOLVER_TYPED_API_ISOLATED %s\n",failed?"FAILED":"PASSED");
    return failed;
}


/*
 * GCRO-DR options have dedicated solver fields, outside the normal option
 * arrays.  Replacing a complete profile must copy all of them, detect
 * changes to any one, restore omitted defaults and avoid invalidating
 * reusable state for an equivalent effective profile.
 */
static int check_gcrodr_profile_settings(void)
{
    LIS_SOLVER s=NULL,defaults=NULL;
    LIS_INT err,changed;
    int failed=0;

    err=lis_solver_create(&s);
    if(err) return 1;
    err=lis_solver_create(&defaults);
    if(err)
    {
        lis_solver_destroy(s);
        return 1;
    }

    err=lis_solver_set_option_replace(
        "-i gcrodr -p none -gcrodr_keep 5 "
        "-gcrodr_keep_quality 0.82 -gcrodr_reject_quality 0.22",s);
    if(err || s->recycle_target_dim!=5 ||
       s->recycle_keep_threshold!=(LIS_REAL)0.82 ||
       s->recycle_reject_threshold!=(LIS_REAL)0.22)
    {
        fprintf(stderr,"GCRO-DR profile fields not copied\n");
        failed=1; goto done;
    }

    /* Effective profile equality must not clear an existing recycle. */
    s->recycle_valid=LIS_TRUE;
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-gcrodr_reject_quality 0.22 -p none -gcrodr_keep 5 "
        "-gcrodr_keep_quality 0.82 -i gcrodr",s,&changed);
    if(err || changed!=LIS_FALSE || s->recycle_valid!=LIS_TRUE)
    {
        fprintf(stderr,"equivalent GCRO-DR profile invalidated recycle\n");
        failed=1; goto done;
    }

    /* Change only the number of vectors. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i gcrodr -p none -gcrodr_keep 6 "
        "-gcrodr_keep_quality 0.82 -gcrodr_reject_quality 0.22",s,&changed);
    if(err || changed!=LIS_TRUE || s->recycle_valid!=LIS_FALSE ||
       s->recycle_target_dim!=6)
    {
        fprintf(stderr,"GCRO-DR keep-only profile change not detected\n");
        failed=1; goto done;
    }

    /* Change only the keep-quality policy. */
    s->recycle_valid=LIS_TRUE;
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i gcrodr -p none -gcrodr_keep 6 "
        "-gcrodr_keep_quality 0.75 -gcrodr_reject_quality 0.22",s,&changed);
    if(err || changed!=LIS_TRUE || s->recycle_valid!=LIS_FALSE ||
       s->recycle_keep_threshold!=(LIS_REAL)0.75)
    {
        fprintf(stderr,"GCRO-DR keep-quality-only profile change not detected\n");
        failed=1; goto done;
    }

    /* Change only the reject-quality policy. */
    s->recycle_valid=LIS_TRUE;
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i gcrodr -p none -gcrodr_keep 6 "
        "-gcrodr_keep_quality 0.75 -gcrodr_reject_quality 0.10",s,&changed);
    if(err || changed!=LIS_TRUE || s->recycle_valid!=LIS_FALSE ||
       s->recycle_reject_threshold!=(LIS_REAL)0.10)
    {
        fprintf(stderr,"GCRO-DR reject-quality-only profile change not detected\n");
        failed=1; goto done;
    }

    /* Parse failure must leave the active profile and recycle intact. */
    s->recycle_valid=LIS_TRUE;
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i gcrodr -p none -gcrodr_keep 9 "
        "-gcrodr_keep_quality 1.7 -gcrodr_reject_quality 0.10",s,&changed);
    if(err==LIS_SUCCESS || changed!=LIS_FALSE ||
       s->recycle_valid!=LIS_TRUE || s->recycle_target_dim!=6 ||
       s->recycle_keep_threshold!=(LIS_REAL)0.75 ||
       s->recycle_reject_threshold!=(LIS_REAL)0.10)
    {
        fprintf(stderr,"invalid GCRO-DR profile changed active settings\n");
        failed=1; goto done;
    }

    /* Compare omitted options with a genuinely fresh solver, so a change
     * in documented defaults does not make this regression obsolete. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed("-i gcrodr -p none",s,&changed);
    if(err || changed!=LIS_TRUE || s->recycle_valid!=LIS_FALSE ||
       s->recycle_target_dim!=defaults->recycle_target_dim ||
       s->recycle_keep_threshold!=defaults->recycle_keep_threshold ||
       s->recycle_reject_threshold!=defaults->recycle_reject_threshold)
    {
        fprintf(stderr,"GCRO-DR omitted defaults not restored\n");
        failed=1; goto done;
    }

    s->recycle_valid=LIS_TRUE;
    changed=-1;
    err=lis_solver_set_option_replace_if_changed("-p none -i gcrodr",s,&changed);
    if(err || changed!=LIS_FALSE || s->recycle_valid!=LIS_TRUE)
    {
        fprintf(stderr,"GCRO-DR default profile unexpectedly invalidated\n");
        failed=1;
    }

done:
    lis_solver_destroy(defaults);
    lis_solver_destroy(s);
    printf("GCRODR_OPTION_PROFILE %s\n",failed?"FAILED":"PASSED");
    return failed;
}

/*
 * FGCRO-DR's private state owns W/Z/C.  Full profile replacements must
 * compare and copy only k, keep/reject thresholds and update policy.
 * Tests also cover default-vs-explicit-default equality and parse atomicity.
 */
static int check_fgcrodr_profile_settings(void)
{
    LIS_SOLVER s=NULL,defaults=NULL;
    LIS_INT err,changed,k,update,dk,du;
    LIS_REAL keep,reject,dkeep,dreject;
    void *saved_state=NULL;
    int failed=0;

    err=lis_solver_create(&s);
    if(err) return 1;
    err=lis_solver_create(&defaults);
    if(err) { lis_solver_destroy(s); return 1; }

    err=lis_solver_get_fgcrodr_recycle_config(
        defaults,&dk,&dkeep,&dreject,&du);
    if(err) { failed=1; goto done; }

    err=lis_solver_set_option_replace(
        "-i fgcrodr -p none -fgcrodr_k 3 -fgcrodr_keep 0.83 "
        "-fgcrodr_reject 0.23 -fgcrodr_update false",s);
    if(err) { failed=1; goto done; }
    err=lis_solver_get_fgcrodr_recycle_config(
        s,&k,&keep,&reject,&update);
    if(err || k!=3 || fabs((double)(keep-(LIS_REAL)0.83))>1.0e-12 ||
       fabs((double)(reject-(LIS_REAL)0.23))>1.0e-12 ||
       update!=LIS_FALSE || !s->fgcrodr_state)
    {
        fprintf(stderr,"FGCRO-DR profile fields not copied\n");
        failed=1; goto done;
    }
    saved_state=s->fgcrodr_state;

    /* Reordering a complete but identical profile must be a no-op. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-fgcrodr_update false -fgcrodr_reject 0.23 "
        "-p none -fgcrodr_k 3 -fgcrodr_keep 0.83 -i fgcrodr",
        s,&changed);
    if(err || changed!=LIS_FALSE || s->fgcrodr_state!=saved_state)
    {
        fprintf(stderr,"FGCRO-DR equivalent profile was not a no-op\n");
        failed=1; goto done;
    }

    /* Each of the four private configuration fields must be detected. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -p none -fgcrodr_k 6 -fgcrodr_keep 0.83 "
        "-fgcrodr_reject 0.23 -fgcrodr_update false",s,&changed);
    if(err || changed!=LIS_TRUE || s->fgcrodr_state!=saved_state)
    {
        fprintf(stderr,"FGCRO-DR k-only change missed\n");
        failed=1; goto done;
    }

    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -p none -fgcrodr_k 6 -fgcrodr_keep 0.74 "
        "-fgcrodr_reject 0.23 -fgcrodr_update false",s,&changed);
    if(err || changed!=LIS_TRUE)
    {
        fprintf(stderr,"FGCRO-DR keep-only change missed\n");
        failed=1; goto done;
    }

    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -p none -fgcrodr_k 6 -fgcrodr_keep 0.74 "
        "-fgcrodr_reject 0.19 -fgcrodr_update false",s,&changed);
    if(err || changed!=LIS_TRUE)
    {
        fprintf(stderr,"FGCRO-DR reject-only change missed\n");
        failed=1; goto done;
    }

    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -p none -fgcrodr_k 6 -fgcrodr_keep 0.74 "
        "-fgcrodr_reject 0.19 -fgcrodr_update true",s,&changed);
    if(err || changed!=LIS_TRUE)
    {
        fprintf(stderr,"FGCRO-DR update-only change missed\n");
        failed=1; goto done;
    }

    /* The active state must survive a rejected, freshly parsed profile. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -fgcrodr_k 8 -fgcrodr_keep 1.7",s,&changed);
    if(err==LIS_SUCCESS || changed!=LIS_FALSE ||
       s->fgcrodr_state!=saved_state)
    {
        fprintf(stderr,"Invalid FGCRO-DR profile was installed\n");
        failed=1; goto done;
    }
    err=lis_solver_get_fgcrodr_recycle_config(
        s,&k,&keep,&reject,&update);
    if(err || k!=6 ||
       fabs((double)(keep-(LIS_REAL)0.74))>1.0e-12 ||
       fabs((double)(reject-(LIS_REAL)0.19))>1.0e-12 ||
       update!=LIS_TRUE)
    {
        fprintf(stderr,"Invalid FGCRO-DR profile modified configuration\n");
        failed=1; goto done;
    }

    /* NaN must not enter a profile: exact equality assumes finite settings. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -fgcrodr_keep nan",s,&changed);
    if(err==LIS_SUCCESS || changed!=LIS_FALSE)
    {
        fprintf(stderr,"NaN FGCRO-DR keep was accepted\n");
        failed=1; goto done;
    }

    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgcrodr -fgcrodr_reject nan",s,&changed);
    if(err==LIS_SUCCESS || changed!=LIS_FALSE)
    {
        fprintf(stderr,"NaN FGCRO-DR reject was accepted\n");
        failed=1; goto done;
    }

    /* Empty FGCRO-DR configuration must restore actual defaults. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed("-i fgcrodr -p none",s,&changed);
    if(err || changed!=LIS_TRUE || s->fgcrodr_state!=saved_state)
    {
        fprintf(stderr,"FGCRO-DR defaults not restored by profile\n");
        failed=1; goto done;
    }
    err=lis_solver_get_fgcrodr_recycle_config(
        s,&k,&keep,&reject,&update);
    if(err || k!=dk || keep!=dkeep || reject!=dreject || update!=du)
    {
        fprintf(stderr,"FGCRO-DR default values mismatch\n");
        failed=1; goto done;
    }

    /* Explicit defaults equal a solver with no private state allocated. */
    changed=-1;
    err=lis_solver_set_option_replace_if_changed("-p none -i fgcrodr",s,&changed);
    if(err || changed!=LIS_FALSE)
    {
        fprintf(stderr,"FGCRO-DR equal default profile reported changed\n");
        failed=1;
    }

done:
    if(defaults) lis_solver_destroy(defaults);
    if(s) lis_solver_destroy(s);
    printf("FGCRODR_OPTION_PROFILE %s\n",failed?"FAILED":"PASSED");
    return failed;
}

static int check_ilut_ras_profile(void)
{
    LIS_SOLVER s=NULL,defaults=NULL;
    LIS_INT changed,err;
    int failed=1;
    if(lis_solver_create(&s) || lis_solver_create(&defaults)) goto done;
    if(lis_solver_set_option_replace(
        "-i fgmres -p ilut -ilut_ras_overlap 1 -ilut_ras_domains 3 -ilut_schur 0",s) ||
       s->ilut_ras_overlap!=1 || s->ilut_ras_domains!=3 || s->ilut_schur!=0)
        goto done;
    s->recycle_valid=LIS_TRUE;
    changed=-1;
    if(lis_solver_set_option_replace_if_changed(
        "-ilut_schur 0 -ilut_ras_domains 3 -ilut_ras_overlap 1 -p ilut -i fgmres",s,&changed) ||
       changed!=LIS_FALSE || s->recycle_valid!=LIS_TRUE)
        goto done;
    if(lis_solver_set_option_replace_if_changed(
        "-i fgmres -p ilut -ilut_ras_overlap 2 -ilut_ras_domains 3 -ilut_schur 0",s,&changed) ||
       changed!=LIS_TRUE || s->ilut_ras_overlap!=2 || s->recycle_valid!=LIS_FALSE)
        goto done;
    s->recycle_valid=LIS_TRUE;
    if(lis_solver_set_option_replace_if_changed(
        "-i fgmres -p ilut -ilut_ras_overlap 2 -ilut_ras_domains 4 -ilut_schur 0",s,&changed) ||
       changed!=LIS_TRUE || s->ilut_ras_domains!=4 || s->recycle_valid!=LIS_FALSE)
        goto done;
    s->recycle_valid=LIS_TRUE;
    if(lis_solver_set_option_replace_if_changed(
        "-i fgmres -p ilut -ilut_ras_overlap 2 -ilut_ras_domains 4 -ilut_schur 1",s,&changed) ||
       changed!=LIS_TRUE || s->ilut_schur!=1 || s->recycle_valid!=LIS_FALSE)
        goto done;
    s->recycle_valid=LIS_TRUE;
    changed=-1;
    err=lis_solver_set_option_replace_if_changed(
        "-i fgmres -p ilut -ilut_ras_overlap 3",s,&changed);
    if(err==LIS_SUCCESS || changed!=LIS_FALSE || s->recycle_valid!=LIS_TRUE ||
       s->ilut_ras_overlap!=2 || s->ilut_ras_domains!=4 || s->ilut_schur!=1)
        goto done;
    if(lis_solver_set_option_replace_if_changed("-i fgmres -p ilut",s,&changed) ||
       changed!=LIS_TRUE || s->ilut_ras_overlap!=defaults->ilut_ras_overlap ||
       s->ilut_ras_domains!=defaults->ilut_ras_domains ||
       s->ilut_schur!=defaults->ilut_schur || s->recycle_valid!=LIS_FALSE)
        goto done;
    failed=0;
done:
    if(defaults) lis_solver_destroy(defaults);
    if(s) lis_solver_destroy(s);
    printf("ILUT_RAS_OPTION_PROFILE %s\n",failed?"FAILED":"PASSED");
    return failed;
}

/* The last value ends at the final byte of the parser's 1024-byte
 * buffer. Exercise both ordinary EOF and the exact supported boundary. */
static int check_option_text_eof(void)
{
    LIS_SOLVER solver=NULL;
    LIS_INT maxiter,err;
    char text[1024];
    const char suffix[]="-maxiter 37";
    const char normal[]="-maxiter 19";
    char short_text[sizeof(normal)];
    int failed=1;

    if(lis_solver_create(&solver))return 1;
    memcpy(short_text,normal,sizeof(normal));
    err=lis_solver_set_option(short_text,solver);
    if(err || lis_solver_get_maxiter(solver,&maxiter) || maxiter!=19)
        goto done;
    memset(text,' ',sizeof(text));
    memcpy(text+sizeof(text)-sizeof(suffix),suffix,sizeof(suffix));
    err=lis_solver_set_option(text,solver);
    if(err || lis_solver_get_maxiter(solver,&maxiter) || maxiter!=37)
        goto done;
    failed=0;
done:
    lis_solver_destroy(solver);
    printf("OPTION_TEXT_EOF %s\n",failed?"FAILED":"PASSED");
    return failed;
}

/* The selector is opt-in and does not infer a physical contact model. */
static int check_fea_profile_selection(void)
{
    LIS_FEA_PROFILE_INPUT in={0};
    LIS_FEA_PROFILE_DECISION out;
    LIS_SOLVER solver=NULL;
    LIS_VECTOR q[2]={NULL,NULL};
    int failed=1;

#define FEA_CHECK(expr) do { if(!(expr)) { \
    fprintf(stderr,"FEA profile selection failure at line %d: %s\n", \
            __LINE__,#expr); goto done; } } while(0)
    in.struct_size=sizeof(in);
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS);
    FEA_CHECK(out.profile==LIS_FEA_PROFILE_KEEP && out.options==NULL &&
              strcmp(out.reason,LIS_FEA_REASON_OFF)==0);
    in.requested=LIS_FEA_PROFILE_AUTO_V2;
    in.explicit_options=1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_EXPLICIT_OPTIONS)==0);
    in.explicit_options=0;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_ANALYSIS)==0);
    in.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_CONTACT_CLASS)==0);
    in.contact=LIS_FEA_CONTACT_OTHER;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_CONTACT_CLASS)==0);
    in.contact=LIS_FEA_CONTACT_NONE;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_OPERATOR_CLASS)==0);
    in.symmetric_psd=1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_BACKEND_OR_LAYOUT)==0);
    in.cpu_serial_fp64_csr=1;
    in.n=128;
    in.basis_count=2;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS);
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || \
    defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    FEA_CHECK(out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_BUILD)==0);
#else
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)
    {
        FEA_CHECK(out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_BUILD)==0);
    }
    else
    {
        LIS_INT method,precon,changed,issues,equal,policy,j,k,labels[128];
        LIS_INT recycle_k,update;
        LIS_REAL keep,reject;
        FEA_CHECK(out.profile==LIS_FEA_PROFILE_MFAMG && out.options!=NULL);
        FEA_CHECK(lis_solver_create(&solver)==LIS_SUCCESS);
        FEA_CHECK(lis_solver_set_option_replace(out.options,solver)==LIS_SUCCESS);
        FEA_CHECK(lis_solver_get_solver(solver,&method)==LIS_SUCCESS &&
                  method==LIS_SOLVER_FGCRODR);
        FEA_CHECK(lis_solver_get_precon(solver,&precon)==LIS_SUCCESS &&
                  precon==LIS_PRECON_TYPE_MFAMG);
        FEA_CHECK(solver->options[LIS_OPTIONS_RESTART]==48 &&
                  solver->mfamg_fine_agg_factor==4 &&
                  solver->mfamg_block_size==1 &&
                  solver->mfamg_vcycle_smooth_steps==1 &&
                  solver->mfamg_contact_aware==0);
        FEA_CHECK(lis_solver_set_option_replace_if_changed(
                  out.options,solver,&changed)==LIS_SUCCESS &&
                  changed==LIS_FALSE);
        FEA_CHECK(lis_solver_get_fgcrodr_recycle_config(
                  solver,&recycle_k,&keep,&reject,&update)==LIS_SUCCESS &&
                  recycle_k==8);
        /* Configuration markers with two disjoint supports. These are not
         * a numerical solve or a certificate for any physical tangent. */
        for(k=0;k<2;k++)
        {
            FEA_CHECK(lis_vector_create(LIS_COMM_WORLD,&q[k])==LIS_SUCCESS);
            FEA_CHECK(lis_vector_set_size(q[k],0,128)==LIS_SUCCESS);
            for(j=0;j<128;j++)
                q[k]->value[j]=(LIS_SCALAR)(j/64==k ? 1.0 : 0.0);
        }
        FEA_CHECK(lis_solver_set_nullspace(solver,1,&q[1])==LIS_SUCCESS);
        FEA_CHECK(lis_solver_set_left_nullspace(solver,1,&q[1])==LIS_SUCCESS);
        FEA_CHECK(lis_solver_set_near_nullspace(solver,1,q)==LIS_SUCCESS);
        FEA_CHECK(lis_solver_set_amg_coarse_basis(solver,2,q)==LIS_SUCCESS);
        FEA_CHECK(lis_solver_set_rhs_compatibility_policy(
                  solver,LIS_RHS_POLICY_PROJECT)==LIS_SUCCESS);
        in.contact=LIS_FEA_CONTACT_FRICTIONLESS;
        /* Potential contact without active springs still needs partitions. */
        FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                  out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_CONTACT_PARTITION)==0);
        in.partition_count=in.n-1;
        FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                  out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_CONTACT_PARTITION)==0);
        in.partition_count=in.n;
        for(j=0;j<128;j++) labels[j]=j/64;
        FEA_CHECK(lis_solver_set_mfamg_contact_partition(
                  solver,in.partition_count,labels)==LIS_SUCCESS);
        FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                  out.profile==LIS_FEA_PROFILE_CA_MFAMG && out.options!=NULL);
        FEA_CHECK(lis_solver_set_option_replace_if_changed(
                  out.options,solver,&changed)==LIS_SUCCESS &&
                  changed==LIS_TRUE &&
                  solver->mfamg_fine_agg_factor==3 &&
                  solver->mfamg_contact_aware==1);
        FEA_CHECK(solver->nullspace_dim==1 &&
                  solver->left_nullspace_dim==1 &&
                  solver->near_nullspace_dim==1 &&
                  solver->amg_coarse_basis_dim==2);
        FEA_CHECK(lis_solver_compare_mfamg_contact_partition(
                  solver,in.n,labels,&equal)==LIS_SUCCESS && equal==LIS_TRUE);
        FEA_CHECK(lis_solver_get_rhs_compatibility_policy(solver,&policy)==
                  LIS_SUCCESS && policy==LIS_RHS_POLICY_PROJECT);
        FEA_CHECK(lis_solver_check_nullspace_configuration(solver,&issues)==
                  LIS_SUCCESS && issues==0);
        /* AUTO_V3 differs only with six modes. */
        for(k=0;k<4;k++)
        {
            LIS_FEA_PROFILE_DECISION v2;
            in.contact=k<2?LIS_FEA_CONTACT_NONE:LIS_FEA_CONTACT_FRICTIONLESS;
            in.partition_count=in.n;
            in.basis_count=k&1?5:6;
            in.requested=LIS_FEA_PROFILE_AUTO_V2;
            FEA_CHECK(lis_fea_select_profile(&in,&v2)==LIS_SUCCESS &&
                      v2.profile!=LIS_FEA_PROFILE_MFAMG_SA);
            in.requested=LIS_FEA_PROFILE_AUTO_V3;
            FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                      strcmp(out.reason,v2.reason)==0);
            if(k&1) FEA_CHECK(out.profile==v2.profile && out.options==v2.options);
            else FEA_CHECK(v2.profile==(k?LIS_FEA_PROFILE_CA_MFAMG:LIS_FEA_PROFILE_MFAMG) &&
                           out.profile==LIS_FEA_PROFILE_MFAMG_SA);
            if(!(k&1)) FEA_CHECK(lis_solver_set_option_replace(out.options,solver)==
                      LIS_SUCCESS && solver->mfamg_smoothed_aggregation==2 &&
                      solver->mfamg_block_size==3 && solver->mfamg_contact_aware==0);
        }
        /* AUTO_V4: the same candidates, tolerance relative to b, up to 16
         * modes, and the local refresh for a solid without contact. */
        for(k=0;k<10;k++)
        {
            static const LIS_INT basis[5]={5,6,7,16,17};
            LIS_FEA_PROFILE_DECISION v3;
            int sa=k%5>0 && k%5<4;
            in.contact=k<5?LIS_FEA_CONTACT_NONE:LIS_FEA_CONTACT_FRICTIONLESS;
            in.partition_count=in.n;
            in.basis_count=basis[k%5];
            in.requested=LIS_FEA_PROFILE_AUTO_V3;
            FEA_CHECK(lis_fea_select_profile(&in,&v3)==LIS_SUCCESS);
            in.requested=LIS_FEA_PROFILE_AUTO_V4;
            FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                      strcmp(out.reason,v3.reason)==0 &&
                      (out.profile==LIS_FEA_PROFILE_MFAMG_SA)==sa &&
                      (sa || out.profile==v3.profile));
            FEA_CHECK(lis_solver_set_option_replace(out.options,solver)==LIS_SUCCESS &&
                      solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B &&
                      solver->mfamg_sa_refresh==(sa && k<5?2:1));
            FEA_CHECK(!strncmp(out.options,v3.options,strlen(v3.options)) || (sa && k%5!=1));
            FEA_CHECK(lis_solver_set_option_replace(v3.options,solver)==LIS_SUCCESS &&
                      solver->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_R &&
                      solver->mfamg_sa_refresh==1);
        }
        /* A linear analysis gets the same candidates. */
        for(k=0;k<16;k++)
        {
            LIS_FEA_PROFILE_DECISION nonlinear;
            in.requested=LIS_FEA_PROFILE_AUTO_V2+k/4;
            in.contact=k&1?LIS_FEA_CONTACT_FRICTIONLESS:LIS_FEA_CONTACT_NONE;
            in.basis_count=k&2?6:5;
            FEA_CHECK(lis_fea_select_profile(&in,&nonlinear)==LIS_SUCCESS);
            in.analysis=LIS_FEA_ANALYSIS_LINEAR_STRUCTURE;
            FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                      out.profile==nonlinear.profile && out.options==nonlinear.options &&
                      strcmp(out.reason,k&1?LIS_FEA_REASON_FRICTIONLESS_CONTACT:
                             LIS_FEA_REASON_LINEAR_NO_CONTACT)==0);
            in.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
        }
        in.symmetric_psd=0;
        FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                  out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_OPERATOR_CLASS)==0);
        in.symmetric_psd=1;
        in.requested=LIS_FEA_PROFILE_AUTO_V2;
        in.contact=LIS_FEA_CONTACT_NONE;
        in.partition_count=0;
        in.basis_count=0;
        FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                  out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_AMG_BASIS)==0);
        in.n=47;
        FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
                  out.options==NULL && strcmp(out.reason,LIS_FEA_REASON_DIMENSION)==0);
    }
#endif
    /* Error output is unchanged, and KEEP never supplies solver options. */
    out.profile=-77;
    out.reason="sentinel";
    out.options="sentinel";
    in.requested=LIS_FEA_PROFILE_AUTO_V6+1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77);
    in.requested=-1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77 && strcmp(out.reason,"sentinel")==0 &&
              strcmp(out.options,"sentinel")==0);
    FEA_CHECK(lis_fea_select_profile(NULL,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77);
    FEA_CHECK(lis_fea_select_profile(&in,NULL)==LIS_ERR_ILL_ARG);
    in.requested=LIS_FEA_PROFILE_AUTO_V2;
    in.n=-1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77);
    in.n=128;
    in.partition_count=129;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77);
    /* All fields are validated even when the policy is OFF. */
    memset(&in,0,sizeof(in));
    in.struct_size=sizeof(in);
#define FEA_INVALID(field,value) do { \
    in.field=(value); \
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG && \
              out.profile==-77 && strcmp(out.reason,"sentinel")==0 && \
              strcmp(out.options,"sentinel")==0); \
    in.field=0; } while(0)
    FEA_INVALID(analysis,-1);
    FEA_INVALID(analysis,LIS_FEA_ANALYSIS_LINEAR_STRUCTURE+1);
    FEA_INVALID(contact,-1);
    FEA_INVALID(contact,LIS_FEA_CONTACT_FRICTION+1);
    FEA_INVALID(explicit_options,2);
    FEA_INVALID(symmetric_psd,2);
    FEA_INVALID(cpu_serial_fp64_csr,2);
    FEA_INVALID(basis_count,-1);
    FEA_INVALID(partition_count,-1);
    FEA_INVALID(basis_count,1);
#undef FEA_INVALID
    in.struct_size=0;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77 && strcmp(out.reason,"sentinel")==0 &&
              strcmp(out.options,"sentinel")==0);
    in.struct_size=sizeof(in)-1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77 && strcmp(out.reason,"sentinel")==0 &&
              strcmp(out.options,"sentinel")==0);
    in.struct_size=sizeof(in)+1;
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_ERR_ILL_ARG &&
              out.profile==-77 && strcmp(out.reason,"sentinel")==0 &&
              strcmp(out.options,"sentinel")==0);
    in.struct_size=sizeof(in);
    FEA_CHECK(lis_fea_select_profile(&in,&out)==LIS_SUCCESS &&
              out.profile==LIS_FEA_PROFILE_KEEP && out.options==NULL &&
              strcmp(out.reason,LIS_FEA_REASON_OFF)==0);
    failed=0;
done:
    if(solver) lis_solver_destroy(solver);
    if(q[0]) lis_vector_destroy(q[0]);
    if(q[1]) lis_vector_destroy(q[1]);
#undef FEA_CHECK
    return failed;
}

#define CHECK(e) do { if(!(e)) { failures++; \
    fprintf(stderr,"%d: %s\n",__LINE__,#e); } } while(0)
/* Options stored outside options[]/params[] must survive a replacement. */
static int check_replaced_extra_options(void)
{
    int failures=0;
    static const char text[]="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 "
        "-ilutp_symbolic 1 -ilutp_md 2 -ilutp_reuse 1";
    static const char *const single[]={"-ilutp_symbolic 1","-ilutp_md 2","-ilutp_reuse 1",
        "-mfamg_terminal_spai 1","-mfamg_sa_refresh 0","-mfamg_sa_fp32 1","-projected_maxiter 7",
        "-sequence_residual_restarts 2","-sequence_backward_error 1e-14"};
    LIS_SOLVER s=NULL;
    LIS_INT changed;
    size_t i;
    if(lis_solver_create(&s))return 1;
    CHECK(!lis_solver_set_option_replace(text,s));
    CHECK(s->ilutp_symbolic==1 && s->ilutp_md==2 && s->ilutp_reuse==1);
    CHECK(!lis_solver_set_option_replace_if_changed(text,s,&changed) && !changed);
    CHECK(!lis_solver_set_option_replace("-mfamg_terminal_spai 1",s));
    CHECK(s->mfamg_terminal_spai==1 && s->ilutp_symbolic==0);
    for(i=0;i<sizeof(single)/sizeof(single[0]);i++)
    {
        CHECK(!lis_solver_set_option_replace("",s));
        CHECK(!lis_solver_set_option_replace_if_changed(single[i],s,&changed) && changed);
        CHECK(!lis_solver_set_option_replace_if_changed(single[i],s,&changed) && !changed);
    }
    lis_solver_destroy(s);
    return failures!=0;
}
#undef CHECK

/* AUTO_V6: FGMRES for the unsymmetric tangent of contact with friction. */
static int check_fea_profile_friction(void)
{
    LIS_FEA_PROFILE_INPUT in={0};
    LIS_FEA_PROFILE_INPUT_V5 in5={0};
    LIS_FEA_PROFILE_DECISION old,out;
    LIS_FEA_PROFILE_DECISION_V5 out5;
    LIS_SOLVER s=NULL;
    LIS_INT changed;
    int k,failed=1;
#define V6_CHECK(e) do { if(!(e)){fprintf(stderr,"FEA V6 failure line %d: %s\n",__LINE__,#e);goto done;} } while(0)
    in.struct_size=sizeof(in);in.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
    in.n=100;in.basis_count=6;in.cpu_serial_fp64_csr=1;
    /* the other classes decide as with AUTO_V4 */
    for(k=0;k<16;k++){
        in.contact=k&3;in.symmetric_psd=k>>2&1;in.basis_count=k&8?6:5;
        in.requested=LIS_FEA_PROFILE_AUTO_V4;
        V6_CHECK(!lis_fea_select_profile(&in,&old));
        in.requested=LIS_FEA_PROFILE_AUTO_V6;
        V6_CHECK(!lis_fea_select_profile(&in,&out) && out.profile==old.profile &&
                 out.options==old.options && !strcmp(out.reason,old.reason));
    }
    in.contact=LIS_FEA_CONTACT_FRICTION;in.symmetric_psd=0;in.basis_count=6;
    for(in.requested=LIS_FEA_PROFILE_AUTO_V2;in.requested<LIS_FEA_PROFILE_AUTO_V6;in.requested++)
        V6_CHECK(!lis_fea_select_profile(&in,&out) && !out.options &&
                 !strcmp(out.reason,LIS_FEA_REASON_CONTACT_CLASS));
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    V6_CHECK(!lis_fea_select_profile(&in,&out) && !out.options && !strcmp(out.reason,LIS_FEA_REASON_BUILD));
#else
    V6_CHECK(!lis_fea_select_profile(&in,&out) && out.profile==LIS_FEA_PROFILE_MFAMG_SA_FGMRES &&
             !strcmp(out.reason,LIS_FEA_REASON_FRICTION_CONTACT));
    V6_CHECK(!lis_solver_create(&s) &&
             !lis_solver_set_option_replace_if_changed(out.options,s,&changed) && changed);
    V6_CHECK(s->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_FGMRES && s->options[LIS_OPTIONS_RESTART]==60 &&
             s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_MFAMG && s->mfamg_smoothed_aggregation==2 &&
             s->mfamg_block_size==3 && s->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B);
    in5.struct_size=sizeof(in5);in5.common=in;
    V6_CHECK(!lis_fea_select_profile_v5(&in5,&out5) && out5.profile==out.profile && !strcmp(out5.options,out.options));
    in.symmetric_psd=1;
    V6_CHECK(!lis_fea_select_profile(&in,&out) && out.profile==LIS_FEA_PROFILE_MFAMG_SA &&
             !strcmp(out.reason,LIS_FEA_REASON_FRICTION_CONTACT) && strstr(out.options,"-i cg "));
    in.symmetric_psd=0;in.basis_count=5;
    V6_CHECK(!lis_fea_select_profile(&in,&out) && !out.options && !strcmp(out.reason,LIS_FEA_REASON_AMG_BASIS));
#endif
    failed=0;
done:
#undef V6_CHECK
    (void)in5;(void)out5;(void)changed;
    if(s)lis_solver_destroy(s);
    return failed;
}

/* V5 is a separately sized ABI and must not silently apply CG to KKT. */
static int check_fea_profile_v5(void)
{
    LIS_FEA_PROFILE_INPUT_V5 in={0};
    LIS_FEA_PROFILE_DECISION_V5 out;
    LIS_FEA_PROFILE_DECISION legacy;
    LIS_SOLVER s=NULL;
    LIS_INT changed;
    int failed=1;
#define V5_CHECK(e) do { if(!(e)){fprintf(stderr,"FEA V5 failure line %d: %s\n",__LINE__,#e);goto done;} } while(0)
    in.struct_size=sizeof(in);in.common.struct_size=sizeof(in.common);
    in.common.requested=LIS_FEA_PROFILE_AUTO_V5;
    in.common.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
    in.common.contact=LIS_FEA_CONTACT_NONE;
    in.common.n=100;in.common.basis_count=6;in.common.cpu_serial_fp64_csr=1;
    in.common.symmetric_psd=1;
    V5_CHECK(!lis_fea_select_profile(&in.common,&legacy));
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==legacy.profile);
    V5_CHECK(legacy.options?strcmp(legacy.options,out.options)==0:!out.options[0]);
    in.kkt_primal=90;in.common.symmetric_psd=0;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==LIS_FEA_PROFILE_KEEP &&
             !strcmp(out.reason,LIS_FEA_REASON_KKT_OPERATOR) && !out.options[0]);
    in.kkt_compatible=1;in.kkt_block_size=3;in.kkt_max_nnz=12345;
    in.common.contact=LIS_FEA_CONTACT_OTHER;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==LIS_FEA_PROFILE_KEEP &&
             !strcmp(out.reason,LIS_FEA_REASON_CONTACT_CLASS));
    in.common.contact=LIS_FEA_CONTACT_FRICTIONLESS;
    in.common.explicit_options=1;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==LIS_FEA_PROFILE_KEEP &&
             !strcmp(out.reason,LIS_FEA_REASON_EXPLICIT_OPTIONS));
    in.common.explicit_options=0;
    in.common.cpu_serial_fp64_csr=0;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==LIS_FEA_PROFILE_KEEP &&
             !strcmp(out.reason,LIS_FEA_REASON_BACKEND_OR_LAYOUT));
    in.common.cpu_serial_fp64_csr=1;
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX) || defined(_LONG__DOUBLE) || defined(_LONG__LONG)
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==LIS_FEA_PROFILE_KEEP &&
             !strcmp(out.reason,LIS_FEA_REASON_BUILD));
#else
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && out.profile==LIS_FEA_PROFILE_KKT_AMG);
    V5_CHECK(!lis_solver_create(&s));
    V5_CHECK(!lis_solver_set_option_replace_if_changed(out.options,s,&changed) && changed);
    V5_CHECK(s->options[LIS_OPTIONS_SOLVER]==LIS_SOLVER_FGMRES &&
             s->options[LIS_OPTIONS_PRECON]==LIS_PRECON_TYPE_KKT &&
             s->options[LIS_OPTIONS_CONV_COND]==LIS_CONV_COND_NRM2_B &&
             s->kkt_primal==90 && s->kkt_triangular==3 && s->kkt_max_nnz==12345 &&
             s->mfamg_sa_refresh==1 && s->mfamg_block_size==3);
    in.common.analysis=LIS_FEA_ANALYSIS_LINEAR_STRUCTURE;
    { LIS_FEA_PROFILE_DECISION_V5 linear;
      V5_CHECK(!lis_fea_select_profile_v5(&in,&linear) && linear.profile==out.profile &&
               !strcmp(linear.options,out.options)); }
    in.common.analysis=LIS_FEA_ANALYSIS_NONLINEAR_STRUCTURE;
    V5_CHECK(!lis_solver_set_option_replace_if_changed(out.options,s,&changed) && !changed);
    in.kkt_max_nnz=23456;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) &&
             !lis_solver_set_option_replace_if_changed(out.options,s,&changed) &&
             changed && s->kkt_max_nnz==23456);
    in.common.contact=LIS_FEA_CONTACT_NONE;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) &&
             !lis_solver_set_option_replace(out.options,s) && s->mfamg_sa_refresh==2);
    V5_CHECK(!lis_solver_set_option_replace("-i cg -p none",s) && s->kkt_max_nnz==0);
    in.common.basis_count=17;
    V5_CHECK(!lis_fea_select_profile_v5(&in,&out) && !out.options[0] &&
             !strcmp(out.reason,LIS_FEA_REASON_AMG_BASIS));
#endif
    out.profile=-77;
    in.kkt_primal=in.common.n;
    V5_CHECK(lis_fea_select_profile_v5(&in,&out)==LIS_ERR_ILL_ARG && out.profile==-77);
    in.kkt_primal=90;in.struct_size=0;
    V5_CHECK(lis_fea_select_profile_v5(&in,&out)==LIS_ERR_ILL_ARG && out.profile==-77);
    failed=0;
done:
    if(s)lis_solver_destroy(s);
    printf("FEA_PROFILE_V5 %s\n",failed?"FAILED":"PASSED");
    return failed;
#undef V5_CHECK
}

int main(int argc, char **argv)
{
    if(argc>1 && strcmp(argv[1],"--typed-only")==0)
        return test_typed_api_isolated(argc,argv);

    LIS_SOLVER solver = NULL;
    LIS_SOLVER failing_solver = NULL;
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL;
    LIS_VECTOR x = NULL;
    LIS_VECTOR q = NULL;
    LIS_VECTOR basis[1];
    LIS_PRECON saved_precon = NULL;
    LIS_SOLVE_REPORT report;
    LIS_REAL tolerance,residual;
    LIS_INT err,method,precon,policy,age,threads,half_mode,status,changed;
    LIS_INT maxiter,iter,iter_double,iter_quad;
    double time,itime,ptime,p_c_time,p_i_time;
    int monitor_cookie = 11;
    int convergence_cookie = 22;
    int failed = 0;

    err = lis_initialize(&argc,&argv);
    if(err) return 1;

    if(check_option_text_eof()) { lis_finalize(); return 1; }

    err = lis_solver_create(&solver);
    if(err) { lis_finalize(); return 1; }

    /* Report is a getter snapshot, including before the first solve. */
    if(check_report_snapshot(solver,LIS_SUCCESS,"before-first-solve"))
        failed=1;
    if(lis_solver_get_report(NULL,&report)==LIS_SUCCESS ||
       lis_solver_get_report(solver,NULL)==LIS_SUCCESS)
        failed=1;

    err = lis_solver_set_sequence_policy(solver,LIS_SEQUENCE_POLICY_AUTO);
    if(err) failed = 1;
    err = lis_solver_set_sequence_precon_max_age(solver,3);
    if(err) failed = 1;
    err = lis_solver_set_num_threads(solver,1);
    if(err) failed = 1;
    err = lis_solver_set_precon_half(solver,LIS_PRECON_HALF_ON);
    if(err) failed = 1;

    if(!failed)
        err = lis_solver_set_option_replace(
            "-i fgmres -p ilu -maxiter 77 -restart 12 -tol 1e-7",solver);
    if(err) failed = 1;

    lis_solver_get_solver(solver,&method);
    lis_solver_get_precon(solver,&precon);
    if(method!=LIS_SOLVER_FGMRES || precon!=LIS_PRECON_TYPE_ILU ||
       solver->options[LIS_OPTIONS_MAXITER]!=77 ||
       solver->options[LIS_OPTIONS_RESTART]!=12)
    {
        fprintf(stderr,"first replacement mismatch\n");
        failed = 1;
    }

    /*
     * Build real persistent sequence/preconditioner state before installing
     * application-owned callback/nullspace objects.  The basis used below is
     * intentionally only a preservation marker; it is not a nullspace of this
     * diagonal regression matrix and therefore must not alter this solve.
     */
    if(!failed) failed |= build_diagonal_problem(&A,&b,&x);
    if(!failed)
    {
        err=lis_solver_create(&failing_solver);
        if(err) failed=1;
    }
    if(!failed)
    {
        /* Force a rejected solver type through the normal solve path.
         * The report must describe the failed attempt, not imply success. */
        failing_solver->options[LIS_OPTIONS_SOLVER]=0;
        err=lis_solve(A,b,x,failing_solver);
        if(err==LIS_SUCCESS ||
           check_report_snapshot(failing_solver,err,"after-failed-solve"))
        {
            fprintf(stderr,"failed-solve report mismatch\n");
            failed=1;
        }
        lis_solver_destroy(failing_solver);
        failing_solver=NULL;
    }
    if(!failed)
    {
        err = lis_solve_sequence(A,b,x,solver);
        if(err) failed = 1;
    }
    if(!failed)
    {
        err = lis_solver_get_status(solver,&status);
        if(err || status!=LIS_SUCCESS || solver->sequence_precon==NULL)
        {
            fprintf(stderr,
                "failed to create persistent sequence state: err=%d status=%d precon=%p\n",
                (int)err,(int)status,(void *)solver->sequence_precon);
            failed = 1;
        }
    }

    /* The compact report must match the existing individual diagnostics. */
    if(!failed)
    {
        err = lis_solver_get_report(solver,&report);
        if(err) failed = 1;
    }
    if(!failed)
    {
        lis_solver_get_status(solver,&status);
        lis_solver_get_iterex(solver,&iter,&iter_double,&iter_quad);
        lis_solver_get_residualnorm(solver,&residual);
        lis_solver_get_timeex(
            solver,&time,&itime,&ptime,&p_c_time,&p_i_time);

        if(report.status!=status ||
           report.iterations!=iter ||
           report.iterations_double!=iter_double ||
           report.iterations_quad!=iter_quad ||
           report.residual_norm!=residual ||
           report.time!=time ||
           report.iteration_time!=itime ||
           report.preconditioner_time!=ptime ||
           report.preconditioner_create_time!=p_c_time ||
           report.preconditioner_iteration_time!=p_i_time)
        {
            fprintf(stderr,"compact solve report mismatch\n");
            failed = 1;
        }
    }

    /*
     * Reapplying an equivalent complete profile must be a no-op.
     * Use a different textual ordering to verify comparison of the
     * parsed effective profile rather than the original string.
     */
    if(!failed)
    {
        saved_precon = solver->sequence_precon;
        solver->recycle_valid = LIS_TRUE;
        changed = -1;

        err = lis_solver_set_option_replace_if_changed(
            "-p ilu -restart 12 -tol 1e-7 -maxiter 77 -i fgmres",
            solver,
            &changed);

        if(err || changed!=LIS_FALSE ||
           solver->sequence_precon!=saved_precon ||
           solver->recycle_valid!=LIS_TRUE)
        {
            fprintf(stderr,
                "equivalent replacement invalidated reusable state\n");
            failed = 1;
        }
    }

    /* Typed solve-time controls must preserve reusable solver state. */
    if(!failed)
    {
        err = lis_solver_get_tolerance(solver,&tolerance);
        if(err || tolerance!=(LIS_REAL)1.0e-7)
            failed = 1;
        err = lis_solver_get_maxiter(solver,&maxiter);
        if(err || maxiter!=77)
            failed = 1;

        err = lis_solver_set_tolerance(solver,(LIS_REAL)2.0e-7);
        if(err) failed = 1;
        err = lis_solver_set_maxiter(solver,88);
        if(err) failed = 1;

        lis_solver_get_tolerance(solver,&tolerance);
        lis_solver_get_maxiter(solver,&maxiter);
        if(tolerance!=(LIS_REAL)2.0e-7 || maxiter!=88 ||
           solver->sequence_precon!=saved_precon ||
           solver->recycle_valid!=LIS_TRUE)
        {
            fprintf(stderr,
                "typed solve-time update mismatch or reusable state lost\n");
            failed = 1;
        }
    }

    /* Zero retains LIS option semantics; neither setter destroys state. */
    if(!failed)
    {
        err=lis_solver_set_tolerance(solver,(LIS_REAL)0.0);
        if(err) failed=1;
        err=lis_solver_set_maxiter(solver,0);
        if(err) failed=1;
        lis_solver_get_tolerance(solver,&tolerance);
        lis_solver_get_maxiter(solver,&maxiter);
        if(tolerance!=(LIS_REAL)0.0 || maxiter!=0 ||
           solver->sequence_precon!=saved_precon ||
           solver->recycle_valid!=LIS_TRUE)
            failed=1;
        err=lis_solver_set_tolerance(solver,(LIS_REAL)2.0e-7);
        if(err) failed=1;
        err=lis_solver_set_maxiter(solver,88);
        if(err) failed=1;
    }

    /* Invalid typed updates must leave the active values unchanged. */
    if(!failed)
    {
        err = lis_solver_set_tolerance(solver,(LIS_REAL)-1.0);
        if(err==LIS_SUCCESS) failed = 1;
        err = lis_solver_set_tolerance(solver,(LIS_REAL)NAN);
        if(err==LIS_SUCCESS) failed = 1;
        err = lis_solver_set_tolerance(solver,(LIS_REAL)INFINITY);
        if(err==LIS_SUCCESS) failed = 1;
        err = lis_solver_set_tolerance(solver,(LIS_REAL)-INFINITY);
        if(err==LIS_SUCCESS) failed = 1;
        err = lis_solver_set_maxiter(solver,-1);
        if(err==LIS_SUCCESS) failed = 1;

        lis_solver_get_tolerance(solver,&tolerance);
        lis_solver_get_maxiter(solver,&maxiter);
        if(tolerance!=(LIS_REAL)2.0e-7 || maxiter!=88)
        {
            fprintf(stderr,"failed typed update changed active values\n");
            failed = 1;
        }
    }

    /* Install application-owned state only after the sequence solve. */
    if(!failed) err = lis_solver_set_monitor(solver,test_monitor,&monitor_cookie);
    if(err) failed = 1;
    if(!failed) err = lis_solver_set_convergence(solver,test_convergence,&convergence_cookie);
    if(err) failed = 1;

    if(!failed) err = lis_vector_create(LIS_COMM_WORLD,&q);
    if(err) failed = 1;
    if(!failed) err = lis_vector_set_size(q,0,4);
    if(err) failed = 1;
    if(!failed) err = lis_vector_set_all((LIS_SCALAR)0.5,q);
    if(err) failed = 1;
    basis[0] = q;

    if(!failed) err = lis_solver_set_nullspace(solver,1,basis);
    if(err) failed = 1;
    if(!failed) err = lis_solver_set_left_nullspace(solver,1,basis);
    if(err) failed = 1;
    if(!failed) err = lis_solver_set_near_nullspace(solver,1,basis);
    if(err) failed = 1;

    /* Also mark generic GCRO-DR recycle validity stale. */
    solver->recycle_valid = LIS_TRUE;

    if(!failed)
        err = lis_solver_set_option_replace("-i cg -p none",solver);
    if(err) failed = 1;

    lis_solver_get_solver(solver,&method);
    lis_solver_get_precon(solver,&precon);
    lis_solver_get_sequence_policy(solver,&policy);
    lis_solver_get_sequence_precon_max_age(solver,&age);
    lis_solver_get_num_threads(solver,&threads);
    lis_solver_get_precon_half(solver,&half_mode);

    if(method!=LIS_SOLVER_CG || precon!=LIS_PRECON_TYPE_NONE ||
       solver->options[LIS_OPTIONS_MAXITER]!=1000 ||
       solver->options[LIS_OPTIONS_RESTART]!=40 ||
       policy!=LIS_SEQUENCE_POLICY_AUTO || age!=3 || threads!=1 ||
       half_mode!=LIS_PRECON_HALF_ON)
    {
        fprintf(stderr,
            "default restoration/application policy mismatch: method=%d precon=%d maxiter=%d restart=%d policy=%d age=%d threads=%d half=%d\n",
            (int)method,(int)precon,
            (int)solver->options[LIS_OPTIONS_MAXITER],
            (int)solver->options[LIS_OPTIONS_RESTART],
            (int)policy,(int)age,(int)threads,(int)half_mode);
        failed = 1;
    }

    if(solver->monitor!=test_monitor || solver->monitor_data!=&monitor_cookie ||
       solver->convergence!=test_convergence ||
       solver->convergence_data!=&convergence_cookie ||
       solver->nullspace_dim!=1 || solver->nullspace==NULL ||
       solver->left_nullspace_dim!=1 || solver->left_nullspace==NULL ||
       solver->near_nullspace_dim!=1 || solver->near_nullspace==NULL ||
       solver->sequence_precon!=NULL || solver->precon!=NULL ||
       solver->sequence_precon_age!=0 || solver->recycle_valid!=LIS_FALSE)
    {
        fprintf(stderr,
            "application-state preservation or sequence-state invalidation mismatch\n");
        failed = 1;
    }

    /* Invalid replacement must leave the installed profile and app state unchanged. */
    err = lis_solver_set_option_replace(
        "-i this_solver_does_not_exist",solver);
    if(err==LIS_SUCCESS)
    {
        fprintf(stderr,"invalid replacement unexpectedly succeeded\n");
        failed = 1;
    }

    lis_solver_get_solver(solver,&method);
    lis_solver_get_precon(solver,&precon);
    lis_solver_get_sequence_policy(solver,&policy);
    lis_solver_get_num_threads(solver,&threads);
    lis_solver_get_precon_half(solver,&half_mode);
    if(method!=LIS_SOLVER_CG || precon!=LIS_PRECON_TYPE_NONE ||
       solver->options[LIS_OPTIONS_MAXITER]!=1000 ||
       solver->monitor!=test_monitor || solver->nullspace_dim!=1 ||
       solver->left_nullspace_dim!=1 || solver->near_nullspace_dim!=1 ||
       policy!=LIS_SEQUENCE_POLICY_AUTO || threads!=1 ||
       half_mode!=LIS_PRECON_HALF_ON)
    {
        fprintf(stderr,"failed replacement modified active solver/application state\n");
        failed = 1;
    }

    /* A genuinely different effective profile must report a change. */
    if(!failed)
    {
        changed = -1;
        err = lis_solver_set_option_replace_if_changed(
            "-i cg -p none -maxiter 123",
            solver,
            &changed);

        if(err || changed!=LIS_TRUE ||
           solver->options[LIS_OPTIONS_MAXITER]!=123)
        {
            fprintf(stderr,
                "changed replacement was not reported correctly\n");
            failed = 1;
        }
    }

    /*
     * MFAMG block size is a parsed scalar, not an options[] element.
     * A scalar-only profile change must be detected and installed.
     */
    if(!failed)
    {
        changed = -1;
        err = lis_solver_set_option_replace_if_changed(
            "-i cg -p none -maxiter 123 -mfamg_block_size 3",
            solver,
            &changed);

        if(err || changed!=LIS_TRUE || solver->mfamg_block_size!=3)
        {
            fprintf(stderr,"MFAMG scalar-only profile change was lost\n");
            failed = 1;
        }
    }

    /* Equivalent options in a different order must not cause a reset. */
    if(!failed)
    {
        changed = -1;
        err = lis_solver_set_option_replace_if_changed(
            "-mfamg_block_size 3 -maxiter 123 -p none -i cg",
            solver,
            &changed);

        if(err || changed!=LIS_FALSE || solver->mfamg_block_size!=3)
        {
            fprintf(stderr,"equivalent MFAMG block profile caused a change\n");
            failed = 1;
        }
    }

    /* Omission in a full replacement restores the default block size. */
    if(!failed)
    {
        err = lis_solver_set_option_replace(
            "-i cg -p none -maxiter 123",solver);
        if(err || solver->mfamg_block_size!=1)
        {
            fprintf(stderr,"MFAMG block-size default was not restored\n");
            failed = 1;
        }
    }

    /* Invalid input must report no completed change. */
    if(!failed)
    {
        changed = -1;
        err = lis_solver_set_option_replace_if_changed(
            "-i this_solver_still_does_not_exist",
            solver,
            &changed);

        if(err==LIS_SUCCESS || changed!=LIS_FALSE ||
           solver->options[LIS_OPTIONS_MAXITER]!=123)
        {
            fprintf(stderr,
                "invalid conditional replacement changed active profile\n");
            failed = 1;
        }
    }

    /* Isolated GCRO-DR profile regression, independent of the solve above. */
    failed |= check_gcrodr_profile_settings();

    failed |= check_fgcrodr_profile_settings();
    failed |= check_ilut_ras_profile();
    failed |= check_replaced_extra_options();
    failed |= check_fea_profile_selection();
    failed |= check_fea_profile_v5();
    failed |= check_fea_profile_friction();

    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    if(q) lis_vector_destroy(q);
    if(failing_solver) lis_solver_destroy(failing_solver);
    lis_solver_destroy(solver);
    lis_finalize();

    if(failed)
    {
        fprintf(stderr,"SOLVER_OPTION_REPLACE FAILED\n");
        return 1;
    }

    printf("SOLVER_OPTION_REPLACE PASSED\n");
    return 0;
}
