#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif

#include "lis.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include "lis_precon.h"
#include "lis_solver.h"

#include <stdio.h>
#include <math.h>
#include <string.h>

static int create_count = 0;
static int destroy_count = 0;

static LIS_INT
sequence_create(LIS_SOLVER solver, LIS_PRECON precon)
{
	(void)solver;
	(void)precon;

	create_count++;
	return LIS_SUCCESS;
}

static LIS_INT
sequence_psolve(LIS_SOLVER solver, LIS_VECTOR b, LIS_VECTOR x)
{
	(void)solver;
	return lis_vector_copy(b,x);
}

static LIS_INT
sequence_destroy(LIS_PRECON precon)
{
	(void)precon;

	destroy_count++;
	return LIS_SUCCESS;
}

static LIS_INT
create_matrix(LIS_SCALAR diagonal, LIS_MATRIX *A)
{
	LIS_INT err;
	LIS_INT i,is,ie;

	err = lis_matrix_create(LIS_COMM_WORLD,A);
	if( err ) return err;

	err = lis_matrix_set_size(*A,0,2);
	if( err ) return err;

	err = lis_matrix_get_range(*A,&is,&ie);
	if( err ) return err;

	for(i=is;i<ie;i++)
	{
		err = lis_matrix_set_value(
			LIS_INS_VALUE,
			i,i,
			diagonal,
			*A);
		if( err ) return err;
	}

	err = lis_matrix_set_type(*A,LIS_MATRIX_CSR);
	if( err ) return err;

	return lis_matrix_assemble(*A);
}

static int
check_counts(
	int creates,
	int destroys,
	const char *label)
{
	if( create_count!=creates ||
	    destroy_count!=destroys )
	{
		fprintf(
			stderr,
			"%s: create/destroy=%d/%d expected=%d/%d\n",
			label,
			create_count,
			destroy_count,
			creates,
			destroys);
		return 1;
	}

	return 0;
}

/* Standard AUTO regression for native symbolic ILUTP. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#define AUTO_CHECK(c) do { if(!(c)) { fprintf(stderr,"adaptive ILUTP failure at %d: %s\n",__LINE__,#c); goto done; } } while(0)
#define AUTO_OK(c) AUTO_CHECK((c)==LIS_SUCCESS)
static int check_adaptive_ilutp(void)
{
    LIS_MATRIX a=NULL;
    LIS_VECTOR b=NULL,x=NULL,t=NULL,r=NULL;
    LIS_SOLVER s=NULL;
    LIS_PRECON factor=NULL;
    LIS_SEQUENCE_DIAGNOSTICS diag;
    LIS_UNSIGNED_INT generation=0;
    LIS_SCALAR saved[46];
    LIS_INT i,k,step,status,rc;
    int failed=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
    AUTO_OK(lis_matrix_create(LIS_COMM_WORLD,&a));
    AUTO_OK(lis_matrix_set_size(a,0,16));
    for(i=0;i<16;i++) {
        if(i)AUTO_OK(lis_matrix_set_value(LIS_INS_VALUE,i,i-1,-1.0,a));
        AUTO_OK(lis_matrix_set_value(LIS_INS_VALUE,i,i,6.0+i*0.1,a));
        if(i<15)AUTO_OK(lis_matrix_set_value(LIS_INS_VALUE,i,i+1,-0.5,a));
    }
    AUTO_OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));AUTO_OK(lis_matrix_assemble(a));
    AUTO_CHECK(a->nnz==46);
    AUTO_OK(lis_vector_duplicate(a,&b));AUTO_OK(lis_vector_duplicate(a,&x));
    AUTO_OK(lis_vector_duplicate(a,&t));AUTO_OK(lis_vector_duplicate(a,&r));
    for(i=0;i<16;i++)t->value[i]=0.5+i*0.13;
    AUTO_OK(lis_solver_create(&s));
    AUTO_OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 1 -restart 20 -print none",s));
    AUTO_OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
    AUTO_OK(lis_solver_set_sequence_precon_max_age(s,1));
    for(step=0;step<4;step++) {
        LIS_REAL rn,bn;
        if(step==2) {
            /* Reapplying the limit cannot make an old factor young again. */
            AUTO_OK(lis_solver_set_sequence_precon_max_age(s,1));
            AUTO_CHECK(s->sequence_precon_age==1);
        }
        if(step) {
            for(k=0;k<a->nnz;k++)a->value[k]*=step<3?1.01:(1.0+0.15*(k%5));
            AUTO_OK(lis_matrix_mark_values_changed(a));
        }
        AUTO_OK(lis_matvec(a,t,b));AUTO_OK(lis_vector_set_all(0,x));
        AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));
        AUTO_OK(lis_solver_get_sequence_diagnostics(s,&diag));
        AUTO_CHECK(status==LIS_SUCCESS && diag.true_residual_valid && diag.true_relative_residual<=1e-12);
        AUTO_CHECK(s->sequence_precon && s->sequence_precon->ilutp_reuse && s->sequence_precon->ilutp_symbolic_valid);
        if(step==0){factor=s->sequence_precon;generation=a->value_generation;}
        else AUTO_CHECK(s->sequence_precon==factor);
        AUTO_CHECK(s->sequence_precon_age==(step==1?1:0));
        AUTO_CHECK(s->sequence_precon_value_generation==(step==1?generation:a->value_generation));
        AUTO_CHECK(diag.attempts==(step==3?2:1) && diag.retries==(step==3?1:0));
        AUTO_OK(lis_matvec(a,x,r));AUTO_OK(lis_vector_axpy(-1,b,r));
        AUTO_OK(lis_vector_nrm2(b,&bn));AUTO_OK(lis_vector_nrm2(r,&rn));
        AUTO_CHECK(bn>0 && isfinite((double)rn) && rn/bn<1e-12);
    }
    /* Reject invalid tolerances without touching the retained factors. */
    s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]=NAN;
    AUTO_CHECK(lis_solve_sequence(a,b,x,s)==LIS_ERR_ILL_ARG && s->sequence_precon==factor);
    s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]=1e-12;
    AUTO_OK(lis_solver_set_option("-i cg",s));
    AUTO_CHECK(lis_solve_sequence(a,b,x,s)==LIS_ERR_NOT_IMPLEMENTED && s->sequence_precon==factor);
    AUTO_OK(lis_solver_set_option("-i fgmres",s));
    /* A policy switch to eager refresh must not retain stale coefficients. */
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    for(k=0;k<a->nnz;k++)a->value[k]*=1.02;
    AUTO_OK(lis_matrix_mark_values_changed(a));AUTO_OK(lis_matvec(a,t,b));AUTO_OK(lis_vector_set_all(0,x));
    AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));
    AUTO_CHECK(status==LIS_SUCCESS && s->sequence_precon_value_generation==a->value_generation && s->sequence_precon_age==0);
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
    /* Policy change retires the cache. Establish valid factors before
     * forcing a zero-pivot refresh, rather than only testing fresh setup. */
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_sequence(a,b,x,s));
    AUTO_OK(lis_solver_get_status(s,&status));AUTO_CHECK(status==LIS_SUCCESS&&s->sequence_precon);
    /* Failure in stale solve and zero-pivot refresh must retire invalid factors. */
    for(k=0;k<a->nnz;k++){saved[k]=a->value[k];a->value[k]=0;}
    AUTO_OK(lis_matrix_mark_values_changed(a));AUTO_OK(lis_vector_set_all(1,b));AUTO_OK(lis_vector_set_all(0,x));
    rc=lis_solve_sequence(a,b,x,s);AUTO_OK(lis_solver_get_status(s,&status));
    AUTO_CHECK((rc!=LIS_SUCCESS || status!=LIS_SUCCESS) && !s->sequence_precon && !s->precon);
    for(k=0;k<a->nnz;k++)a->value[k]=saved[k];
    AUTO_OK(lis_matrix_mark_values_changed(a));AUTO_OK(lis_matvec(a,t,b));AUTO_OK(lis_vector_set_all(0,x));
    AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));
    AUTO_CHECK(status==LIS_SUCCESS && s->sequence_precon && s->sequence_precon->ilutp_symbolic_valid);
    AUTO_OK(lis_vector_set_all(0,b));AUTO_OK(lis_vector_set_all(0,x));
    AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));
    AUTO_OK(lis_solver_get_sequence_diagnostics(s,&diag));
    AUTO_CHECK(status==LIS_SUCCESS && diag.true_residual_valid && diag.true_relative_residual==0);
    puts("ADAPTIVE_SYMBOLIC_ILUTP PASSED");failed=0;
done:
    if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);if(r)lis_vector_destroy(r);
    if(a)lis_matrix_destroy(a);
    return failed;
}
/* A stale identity factor for a diagonal spectrum spanning three decades
 * converges without a pilot, but makes little progress between 4 and 8.
 * Compare against the unbounded kernel to detect a missing stop callback. */
static int check_adaptive_ilutp_pilot(void)
{
    const LIS_INT n=24;
    const char *options="-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none -tol 1e-10 -maxiter 40 -restart 32 -print mem";
    LIS_MATRIX a=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL;
    LIS_SOLVER s=NULL,ref=NULL;
    LIS_SEQUENCE_DIAGNOSTICS diag;
    LIS_PRECON factor=NULL;
    LIS_INT i,status,iter;
    LIS_REAL r4,r8,bn,rn;
    int failed=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
    AUTO_OK(lis_matrix_create(LIS_COMM_WORLD,&a));
    AUTO_OK(lis_matrix_set_size(a,0,n));
    for(i=0;i<n;i++)AUTO_OK(lis_matrix_set_value(LIS_INS_VALUE,i,i,1.0,a));
    AUTO_OK(lis_matrix_set_type(a,LIS_MATRIX_CSR));AUTO_OK(lis_matrix_assemble(a));
    AUTO_OK(lis_vector_duplicate(a,&b));AUTO_OK(lis_vector_duplicate(a,&x));AUTO_OK(lis_vector_duplicate(a,&r));
    AUTO_OK(lis_vector_set_all(1,b));AUTO_OK(lis_vector_set_all(0,x));
    AUTO_OK(lis_solver_create(&s));AUTO_OK(lis_solver_set_option((char*)options,s));
    AUTO_OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
    AUTO_OK(lis_solver_set_sequence_precon_max_age(s,3));
    AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));AUTO_CHECK(status==LIS_SUCCESS);
    factor=s->sequence_precon;AUTO_CHECK(factor&&factor->ilutp_reuse);
    /* Independent reference owns its own identity factor. */
    AUTO_OK(lis_solver_create(&ref));AUTO_OK(lis_solver_set_option((char*)options,ref));
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_sequence(a,b,x,ref));
    AUTO_OK(lis_solver_get_status(ref,&status));AUTO_CHECK(status==LIS_SUCCESS&&ref->sequence_precon);
    for(i=0;i<n;i++)a->value[a->ptr[i]]=pow(1000.0,(double)i/(n-1));
    AUTO_OK(lis_matrix_mark_values_changed(a));
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_kernel(a,b,x,ref,ref->sequence_precon));
    AUTO_OK(lis_solver_get_status(ref,&status));AUTO_OK(lis_solver_get_iter(ref,&iter));
    AUTO_CHECK(status==LIS_SUCCESS&&iter>8&&iter<=40);
    r4=ref->rhistory[4];r8=ref->rhistory[8];
    AUTO_CHECK(isfinite((double)r4)&&isfinite((double)r8)&&r4>0&&r8>0.25*r4);
    printf("PILOT_REFERENCE iter=%d r4=%.12g r8=%.12g ratio=%.12g\n",(int)iter,(double)r4,(double)r8,(double)(r8/r4));
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_sequence(a,b,x,s));
    AUTO_OK(lis_solver_get_status(s,&status));AUTO_OK(lis_solver_get_sequence_diagnostics(s,&diag));
    AUTO_CHECK(status==LIS_SUCCESS&&diag.attempts==2&&diag.retries==1&&diag.first_retcode==LIS_MAXITER);
    AUTO_CHECK(s->sequence_precon==factor&&s->sequence_precon_age==0&&s->sequence_precon_value_generation==a->value_generation);
    AUTO_OK(lis_matvec(a,x,r));AUTO_OK(lis_vector_axpy(-1,b,r));AUTO_OK(lis_vector_nrm2(b,&bn));AUTO_OK(lis_vector_nrm2(r,&rn));
    AUTO_CHECK(bn>0&&rn/bn<1e-10);
    puts("ADAPTIVE_ILUTP_PILOT_STOP PASSED");
    /* Multiple right-hand sides at the same changed generation consume age.
     * Switching either policy must not carry the old age or factors over. */
    for(i=0;i<n;i++)a->value[a->ptr[i]]*=1.01;
    AUTO_OK(lis_matrix_mark_values_changed(a));
    for(i=1;i<=2;i++) {
        AUTO_OK(lis_vector_set_all(i,b));AUTO_OK(lis_vector_set_all(0,x));
        AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));
        AUTO_CHECK(status==LIS_SUCCESS&&s->sequence_precon==factor&&s->sequence_precon_age==i);
    }
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
    AUTO_CHECK(s->sequence_precon==factor&&s->sequence_precon_age==2);
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    AUTO_CHECK(!s->sequence_precon&&!s->precon&&s->sequence_precon_age==0);
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_sequence(a,b,x,s));
    AUTO_OK(lis_solver_get_status(s,&status));AUTO_CHECK(status==LIS_SUCCESS&&s->sequence_precon);
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_ADAPTIVE_ILUTP));
    AUTO_CHECK(!s->sequence_precon&&!s->precon&&s->sequence_precon_age==0);
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_sequence(a,b,x,s));
    AUTO_OK(lis_solver_get_status(s,&status));AUTO_CHECK(status==LIS_SUCCESS&&s->sequence_precon);
    for(i=0;i<n;i++)a->value[a->ptr[i]]*=1.01;
    AUTO_OK(lis_matrix_mark_values_changed(a));AUTO_OK(lis_vector_set_all(0,x));
    AUTO_OK(lis_solve_sequence(a,b,x,s));AUTO_OK(lis_solver_get_status(s,&status));
    AUTO_CHECK(status==LIS_SUCCESS&&s->sequence_precon_age==1);
    AUTO_OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    AUTO_CHECK(s->sequence_precon&&s->sequence_precon_age==1);
    AUTO_OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_MANUAL));
    AUTO_CHECK(!s->sequence_precon&&!s->precon&&s->sequence_precon_age==0);
    AUTO_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    AUTO_OK(lis_vector_set_all(0,x));AUTO_OK(lis_solve_sequence(a,b,x,s));
    AUTO_OK(lis_solver_get_status(s,&status));AUTO_CHECK(status==LIS_SUCCESS&&s->sequence_precon&&s->sequence_precon_age==0);
    puts("ADAPTIVE_ILUTP_POLICY_TRANSITIONS PASSED");failed=0;
done:
    if(ref)lis_solver_destroy(ref);if(s)lis_solver_destroy(s);
    if(b)lis_vector_destroy(b);if(x)lis_vector_destroy(x);if(r)lis_vector_destroy(r);if(a)lis_matrix_destroy(a);
    return failed;
}

#undef AUTO_OK
#undef AUTO_CHECK
#else
static int check_adaptive_ilutp_pilot(void) { return 0; }
static int check_adaptive_ilutp(void)
{
    /* The policy is rejected at solve time on unsupported builds. */
    return 0;
}
#endif

/* Reuse the standalone integration regression in the standard suite. */
#define LIS_ND_EMBEDDED_TEST
#include "test_native_nd_solver.c"
#undef LIS_ND_EMBEDDED_TEST

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static LIS_INT structural_fixture(int coupled,LIS_MATRIX *A)
{
    LIS_INT i,j,err;
    err=lis_matrix_create(LIS_COMM_WORLD,A);if(err)return err;
    err=lis_matrix_set_size(*A,0,4);if(err)return err;
    for(i=0;i<4;i++)for(j=0;j<4;j++)
    {
        if(i!=j && (!coupled || (i-j!=1 && j-i!=1)))continue;
        err=lis_matrix_set_value(LIS_INS_VALUE,i,j,i==j?4.0+i:-1.0,*A);
        if(err)return err;
    }
    err=lis_matrix_set_type(*A,LIS_MATRIX_CSR);if(err)return err;
    return lis_matrix_assemble(*A);
}

static int check_structural_reuse(void)
{
    LIS_STRUCTURAL_REUSE s=NULL;
    LIS_MATRIX A=NULL,B=NULL;
    LIS_VECTOR b=NULL,x=NULL,r=NULL,truth=NULL;
    LIS_SOLVER solver=NULL;
    LIS_PRECON old=NULL;
    LIS_INT action,i,status,trial,err,precision;
    LIS_SCALAR *storage;
    LIS_REAL rel,rn,bn;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define SR_CHECK(e) do{if(!(e)){fprintf(stderr,"structural reuse line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    SR_CHECK(!structural_fixture(0,&A) && !structural_fixture(1,&B));
    SR_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
             !lis_vector_duplicate(A,&r) && !lis_vector_duplicate(A,&truth));
    for(i=0;i<4;i++)truth->value[i]=1.0+i;
    for(trial=0;trial<2;trial++)
    {
        SR_CHECK(!lis_structural_reuse_create(1,32,&s));
        SR_CHECK(!lis_structural_reuse_get_solver(s,&solver));
        /* Native full ILUTP without symbolic factors requires one thread. */
        SR_CHECK(!lis_solver_set_option(trial?
            "-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -scale none -tol 1e-10 -maxiter 1 -restart 10":
            "-i fgmres -p jacobi -scale none -tol 1e-10 -maxiter 30 -restart 10",solver));
        SR_CHECK(!lis_matvec(A,truth,b) && !lis_vector_set_all(0,x));
#ifdef _OPENMP
        if(trial && omp_get_max_threads()>1)
        {
            SR_CHECK(lis_structural_reuse_solve(s,A,b,x,&action,&rel)==LIS_ERR_NOT_IMPLEMENTED);
            SR_CHECK(!solver->sequence_precon);
            for(i=0;i<4;i++)SR_CHECK(x->value[i]==0);
        }
#endif
        if(trial)SR_CHECK(!lis_solver_set_num_threads(solver,1));
        SR_CHECK(!lis_structural_reuse_solve(s,A,b,x,&action,&rel));
        SR_CHECK(action==LIS_STRUCTURAL_REUSE_REBUILT && rel<=1e-10);
        SR_CHECK(!lis_solver_get_status(solver,&status) && status==LIS_SUCCESS);
        old=solver->sequence_precon;
        SR_CHECK(old!=NULL);
        SR_CHECK(!lis_matvec(B,truth,b) && !lis_vector_set_all(0,x));
        SR_CHECK(!lis_structural_reuse_solve(s,B,b,x,&action,&rel));
        SR_CHECK(action==(trial?LIS_STRUCTURAL_REUSE_RETRIED:LIS_STRUCTURAL_REUSE_RETAINED));
        if(!trial)SR_CHECK(solver->sequence_precon==old && solver->sequence_diag_precon_rebuilds==0);
        SR_CHECK(!lis_solver_get_status(solver,&status) && status==LIS_SUCCESS && rel<=1e-10);
        SR_CHECK(!lis_matvec(B,x,r) && !lis_vector_axpy(-1,b,r) &&
                 !lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn/bn<=1e-10);
        if(!trial)
        {
            SR_CHECK(!lis_structural_reuse_solve(s,B,b,x,&action,&rel));
            SR_CHECK(action==LIS_STRUCTURAL_REUSE_REBUILT && rel<=1e-10);
        }
        lis_structural_reuse_destroy(s);s=NULL;
    }
    SR_CHECK(!lis_structural_reuse_create(1,32,&s));
    SR_CHECK(!lis_structural_reuse_get_solver(s,&solver));
    SR_CHECK(!lis_matvec(A,truth,b) && !lis_vector_set_all(99,x));
    storage=x->value;x->value=b->value+1;
    err=lis_structural_reuse_solve(s,A,b,x,&action,&rel);
    x->value=storage;
    SR_CHECK(err==LIS_ERR_ILL_ARG && !solver->sequence_precon);
    storage=x->value;x->value=(LIS_SCALAR *)A->ptr;
    err=lis_structural_reuse_solve(s,A,b,x,&action,&rel);
    x->value=storage;
    SR_CHECK(err==LIS_ERR_ILL_ARG && !solver->sequence_precon);
    storage=b->value;b->value=A->value;
    err=lis_structural_reuse_solve(s,A,b,x,&action,&rel);
    b->value=storage;
    SR_CHECK(err==LIS_ERR_ILL_ARG && !solver->sequence_precon);
    precision=x->precision;x->precision=LIS_PRECISION_QUAD;
    err=lis_structural_reuse_solve(s,A,b,x,&action,&rel);
    x->precision=precision;
    SR_CHECK(err==LIS_ERR_ILL_ARG && !solver->sequence_precon);
    precision=b->precision;b->precision=LIS_PRECISION_QUAD;
    err=lis_structural_reuse_solve(s,A,b,x,&action,&rel);
    b->precision=precision;
    SR_CHECK(err==LIS_ERR_ILL_ARG && !solver->sequence_precon);
    for(i=0;i<4;i++)SR_CHECK(x->value[i]==99);
    SR_CHECK(!lis_vector_set_all(0,b) && !lis_vector_set_all(0,x));
    SR_CHECK(!lis_structural_reuse_solve(s,A,b,x,&action,&rel));
    SR_CHECK(!lis_solver_get_status(solver,&status) && status==LIS_SUCCESS && rel==0);
    for(i=0;i<4;i++)SR_CHECK(x->value[i]==0 && b->value[i]==0);
    lis_structural_reuse_destroy(s);s=NULL;
    puts("STRUCTURAL_REUSE_GUARDS vector overlap, precision and zero RHS PASS");
    SR_CHECK(!lis_structural_reuse_create(1,4,&s));
    SR_CHECK(lis_structural_reuse_solve(s,B,b,x,&action,&rel)==LIS_OUT_OF_MEMORY);
    puts("STRUCTURAL_REUSE retained, age rebuild, numerical retry and entry cap: PASS");
    fail=0;
done:
    if(s)lis_structural_reuse_destroy(s);
    if(truth)lis_vector_destroy(truth);
    if(r)lis_vector_destroy(r);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(B)lis_matrix_destroy(B);
    if(A)lis_matrix_destroy(A);
    return fail;
#undef SR_CHECK
}
#else
static int check_structural_reuse(void){return 0;}
#endif

/* Every solver must meet the requested RHS-relative tolerance or be refused
 * by the setter, never by the solve. */
static int check_eisenstat_walker_solvers(void)
{
    static const char *names[] = {"cg","bicgstab","tfqmr","gmres","jacobi",
        "gs","sor","fgmres","minres","gcrodr","fgcrodr"};
    static const int rhs_norm[] = {1,1,0,1,0,0,0,1,0,1,1};
    LIS_SOLVER s = NULL;
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL, x = NULL, r = NULL;
    LIS_REAL rn, bn;
    LIS_INT status;
    double eta;
    char text[128];
    int i, failed = 1;
#define EW_CHECK(c) do { if (!(c)) { fprintf(stderr,"EW solver %s failure at %d: %s\n",names[i],__LINE__,#c); goto done; } } while (0)
    for (i = 0; i < (int)(sizeof(names)/sizeof(names[0])); i++) {
        EW_CHECK(!create_matrix(4.0,&A));
        EW_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
                 !lis_vector_duplicate(A,&r));
        EW_CHECK(!lis_vector_set_all(3.0,b) && !lis_vector_set_all(7.0,x));
        EW_CHECK(!lis_solver_create(&s));
        sprintf(text,"-i %s -p none -maxiter 200",names[i]);
        EW_CHECK(!lis_solver_set_option(text,s));
        EW_CHECK(!lis_solver_set_eisenstat_walker(s,1,0,0,1e-8,1e-3,&eta));
        EW_CHECK(!lis_solve_sequence(A,b,x,s));
        EW_CHECK(!lis_solver_get_status(s,&status) && status == LIS_SUCCESS);
        EW_CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.0,r));
        EW_CHECK(!lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn));
        EW_CHECK((double)rn <= eta*(1+1e-10)*(double)bn);
        /* A warm start needs a real NRM2_B test. */
        EW_CHECK(!lis_solver_set_option("-initx_zeros false -tol 1e-5",s));
        eta = -1;
        EW_CHECK(lis_solver_set_eisenstat_walker(s,1,0,0,1e-8,1e-3,&eta) ==
                 (rhs_norm[i] ? LIS_SUCCESS : LIS_ERR_NOT_IMPLEMENTED));
        if (!rhs_norm[i])
            EW_CHECK(eta == -1 && s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN] == 1e-5);
        lis_solver_destroy(s); s = NULL;
        lis_vector_destroy(r); r = NULL;
        lis_vector_destroy(x); x = NULL;
        lis_vector_destroy(b); b = NULL;
        lis_matrix_destroy(A); A = NULL;
    }
    failed = 0;
done:
    if (s) lis_solver_destroy(s);
    if (r) lis_vector_destroy(r);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    return failed;
#undef EW_CHECK
}

/* A new tolerance alone must keep the setup of built-in PCs. A mark left in
 * the cached object shows whether it survived; an address could be reused. */
static int check_eisenstat_walker_reuse(void)
{
    static const char *pcs[] = {"jacobi","ilut","mfamg","hybrid"};
    static const int kept[] = {1,1,1,0};
    LIS_SOLVER s = NULL;
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL, x = NULL, one = NULL;
    LIS_INT n = 512, is, ie, row, status;
    double eta, eta2;
    char text[128];
    int i, failed = 1;
#define EW_CHECK(c) do { if (!(c)) { fprintf(stderr,"EW reuse %s failure at %d: %s\n",pcs[i],__LINE__,#c); goto done; } } while (0)
    i = 0;
    EW_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,n));
    EW_CHECK(!lis_matrix_get_range(A,&is,&ie));
    for (row = is; row < ie; row++) {
        EW_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row,2.1,A));
        if (row > 0) EW_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row-1,-1.0,A));
        if (row < n-1) EW_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row+1,-1.0,A));
    }
    EW_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    EW_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
             !lis_vector_duplicate(A,&one));
    EW_CHECK(!lis_vector_set_all(1.0,b) && !lis_vector_set_all(1.0,one));
    for (i = 0; i < (int)(sizeof(pcs)/sizeof(pcs[0])); i++) {
        EW_CHECK(!lis_solver_create(&s));
        sprintf(text,"-i fgmres -p %s -maxiter 1000",pcs[i]);
        EW_CHECK(!lis_solver_set_option(text,s));
        EW_CHECK(!lis_solver_set_near_nullspace(s,1,&one));
        EW_CHECK(!lis_solver_set_eisenstat_walker(s,1,0,0,1e-8,0.1,&eta));
        EW_CHECK(!lis_solve_sequence(A,b,x,s));
        EW_CHECK(!lis_solver_get_status(s,&status) && status == LIS_SUCCESS);
        EW_CHECK(s->sequence_precon != NULL);
        s->sequence_precon->user_data = &eta; /* unused by built-in PCs */
        EW_CHECK(!lis_solver_set_eisenstat_walker(s,0.1,1,eta,1e-8,0.1,&eta2));
        EW_CHECK(eta2 < eta);
        EW_CHECK(!lis_solve_sequence(A,b,x,s));
        EW_CHECK(!lis_solver_get_status(s,&status) && status == LIS_SUCCESS);
        EW_CHECK((double)s->resid <= eta2);
        EW_CHECK((s->sequence_precon->user_data == &eta) == kept[i]);
        s->sequence_precon->user_data = NULL;
        lis_solver_destroy(s); s = NULL;
    }
    failed = 0;
done:
    if (s) lis_solver_destroy(s);
    if (one) lis_vector_destroy(one);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    return failed;
#undef EW_CHECK
}

/* -conv_cond nrm2_b in the GMRES family: the same result as NRM2_R from zero,
 * the target relative to b from a warm start, also across restarts and with a
 * recycled space, and no work for a guess that is good enough. */
/* A retry of lis_solve_sequence keeps the residual the caller asked for. The
 * iteration limit ends the first attempt early; reducing the residual again by
 * the whole tolerance would not fit into the limit of the retry. */
static int check_retry_target(void)
{
    static const char *names[] = {"cg","bicgstab","fgmres -restart 60","gcrodr -restart 60"};
    static const char *precons[] = {"jacobi","none","ssor","sainv -sainv_drop 0.5"};
    LIS_SOLVER s = NULL;
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL, x = NULL, r = NULL, e = NULL;
    LIS_REAL rn, bn, resid, begin;
    LIS_INT n = 400, is, ie, row, status, full, limit, iter;
    char text[160];
    int i = 0, warm = 0, p = 0, failed = 1;
#define RT_CHECK(c) do { if (!(c)) { fprintf(stderr,"retry %s -p %s warm=%d failure at %d: %s\n",names[i],precons[p],warm,__LINE__,#c); goto done; } } while (0)
    RT_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,n));
    RT_CHECK(!lis_matrix_get_range(A,&is,&ie));
    for (row = is; row < ie; row++) {
        RT_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row,2.05,A));
        if (row > 0) RT_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row-1,-1.0,A));
        if (row < n-1) RT_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row+1,-1.0,A));
    }
    RT_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    RT_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
             !lis_vector_duplicate(A,&r) && !lis_vector_duplicate(A,&e));
    for (row = is; row < ie; row++)
        RT_CHECK(!lis_vector_set_value(LIS_INS_VALUE,row,1.0+(row*7)%5,e));
    RT_CHECK(!lis_matvec(A,e,b) && !lis_vector_nrm2(b,&bn));
    for (p = 0; p < 4; p++) for (i = 0; i < (int)(sizeof(names)/sizeof(names[0])); i++) for (warm = 0; warm < 2; warm++) {
        RT_CHECK(!lis_solver_create(&s));
        sprintf(text,"-i %s -p %s -tol 1e-6 -maxiter 5000",names[i],precons[p]);
        RT_CHECK(!lis_solver_set_option(text,s));
        RT_CHECK(!lis_vector_set_all(0.0,x) && !lis_solve_sequence(A,b,x,s));
        RT_CHECK(!lis_solver_get_status(s,&status) && status == LIS_SUCCESS);
        RT_CHECK(!lis_solver_get_iter(s,&full) && s->sequence_diag_attempts == 1);
        /* GCRO-DR recycles from the first solve and needs a lower limit. */
        limit = i == 3 ? full/2 : 3*full/4;
        s->options[LIS_OPTIONS_MAXITER] = limit;
        RT_CHECK(!lis_vector_copy(e,x) && !lis_vector_scale(warm ? 0.5 : 0.0,x));
        begin = warm ? 0.5*bn : bn;
        RT_CHECK(!lis_solve_sequence(A,b,x,s));
        RT_CHECK(!lis_solver_get_status(s,&status) && !lis_solver_get_iter(s,&iter));
        RT_CHECK(!lis_solver_get_residualnorm(s,&resid));
        RT_CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.0,r) && !lis_vector_nrm2(r,&rn));
        printf("retry %s -p %s warm=%d: iterations %d, limit %d, retry %d, status %d, residual %.2e\n",names[i],precons[p],warm,
               (int)full,(int)limit,(int)iter,(int)status,(double)(rn/begin));
        RT_CHECK(s->sequence_diag_first_retcode == LIS_MAXITER && s->sequence_diag_attempts > 1);
        RT_CHECK(status == LIS_SUCCESS && (double)rn <= 1e-6*(1+1e-10)*(double)begin);
        /* A retry must report the original caller-relative norm, not the
         * new start norm or (for a warm start) the larger RHS norm. */
        RT_CHECK(fabs((double)resid-(double)rn/(double)begin) <= 1e-9);
        RT_CHECK((double)s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN] == 1e-6);
        if(i==0 && warm && sizeof(LIS_REAL)==sizeof(double) && sizeof(LIS_SCALAR)==sizeof(double)) {
            /* Force both attempts to exhaust their iteration limit. A
             * failure must not report the last attempt's residual scale. */
            s->options[LIS_OPTIONS_MAXITER]=1;
            RT_CHECK(!lis_vector_copy(e,x) && !lis_vector_scale(0.5,x));
            RT_CHECK(!lis_solve_sequence(A,b,x,s));
            RT_CHECK(!lis_solver_get_status(s,&status) && status==LIS_MAXITER &&
                     s->sequence_diag_attempts>1);
            RT_CHECK(!lis_solver_get_residualnorm(s,&resid));
            RT_CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.0,r) && !lis_vector_nrm2(r,&rn));
            printf("exhausted retry: resid %.12e original %.12e\n",(double)resid,(double)(rn/begin));
            RT_CHECK((double)rn>1e-6*(double)begin);
            RT_CHECK(fabs((double)resid-(double)rn/(double)begin)<=1e-9);
            RT_CHECK((double)s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]==1e-6 &&
                     s->options[LIS_OPTIONS_MAXITER]==1);
        }
        if(i==0 && warm && sizeof(LIS_REAL)==sizeof(double) && sizeof(LIS_SCALAR)==sizeof(double)) {
            /* The RHS-relative norm alone can be below tolerance even
             * before a solve from this excellent initial guess. */
            LIS_REAL r0;
            s->options[LIS_OPTIONS_MAXITER]=1;
            RT_CHECK(!lis_vector_copy(e,x) && !lis_vector_scale(1.0-1e-7,x));
            RT_CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.0,r) && !lis_vector_nrm2(r,&r0));
            RT_CHECK(!lis_solve_sequence(A,b,x,s) && !lis_solver_get_status(s,&status));
            RT_CHECK(!lis_solver_get_residualnorm(s,&resid));
            RT_CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.0,r) && !lis_vector_nrm2(r,&rn));
            printf("near-exact start: %s status %d original %.12e RHS %.12e reported %.12e\n",
                   precons[p],(int)status,(double)(rn/r0),(double)(rn/bn),(double)resid);
            RT_CHECK(r0>0 && rn/bn<1e-6 && rn/r0>1e-6);
            RT_CHECK(status==LIS_MAXITER || status==LIS_BREAKDOWN);
            RT_CHECK(fabs((double)resid-(double)(rn/r0))<=1e-9);
        }
        lis_solver_destroy(s); s = NULL;
    }
    failed = 0;
done:
    if (s) lis_solver_destroy(s);
    if (e) lis_vector_destroy(e);
    if (r) lis_vector_destroy(r);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    return failed;
#undef RT_CHECK
}

static int check_rhs_relative_krylov(void)
{
    static const char *names[] = {"gmres","fgmres","gcrodr","fgcrodr",
        "fgcrodr -fgcrodr_k 3 -fgcrodr_intra 1"};
    LIS_SOLVER s = NULL;
    LIS_MATRIX A = NULL;
    LIS_VECTOR b = NULL, x = NULL, r = NULL, e = NULL;
    LIS_REAL rn, bn, resid;
    LIS_INT n = 400, is, ie, row, status, iter[4];
    char text[160];
    int i = 0, k, failed = 1;
#define RB_CHECK(c) do { if (!(c)) { fprintf(stderr,"nrm2_b %s failure at %d: %s\n",names[i],__LINE__,#c); goto done; } } while (0)
    RB_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,n));
    RB_CHECK(!lis_matrix_get_range(A,&is,&ie));
    for (row = is; row < ie; row++) {
        RB_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row,2.05,A));
        if (row > 0) RB_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row-1,-1.02,A));
        if (row < n-1) RB_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,row,row+1,-1.0,A));
    }
    RB_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
    RB_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
             !lis_vector_duplicate(A,&r) && !lis_vector_duplicate(A,&e));
    for (row = is; row < ie; row++)
        RB_CHECK(!lis_vector_set_value(LIS_INS_VALUE,row,1.0+(row*7)%5,e));
    RB_CHECK(!lis_matvec(A,e,b) && !lis_vector_nrm2(b,&bn));
    for (i = 0; i < (int)(sizeof(names)/sizeof(names[0])); i++) {
        for (k = 0; k < 4; k++) {
            /* 0: NRM2_R from zero, 1: NRM2_B from zero, 2: warm, 3: solved */
            RB_CHECK(!lis_solver_create(&s));
            sprintf(text,"-i %s -p jacobi -restart 20 -tol 1e-6 -maxiter 5000 -conv_cond %s -initx_zeros %s",
                    names[i],k ? "nrm2_b" : "nrm2_r",k < 2 ? "true" : "false");
            RB_CHECK(!lis_solver_set_option(text,s));
            if (strstr(names[i],"fgcrodr"))
                RB_CHECK(!lis_solver_set_option("-fgcrodr_projected_relative 1",s));
            for (row = is; row < ie; row++) {
                double v = 1.0+(row*7)%5;
                if (k == 2) v *= 1.0+1e-3*((row*3)%7);
                if (k == 3) v *= 1.0+1e-9*((row*3)%7);
                RB_CHECK(!lis_vector_set_value(LIS_INS_VALUE,row,v,x));
            }
            RB_CHECK(!lis_solve(A,b,x,s));
            RB_CHECK(!lis_solver_get_status(s,&status) && status == LIS_SUCCESS);
            RB_CHECK(!lis_solver_get_iter(s,&iter[k]) && !lis_solver_get_residualnorm(s,&resid));
            RB_CHECK(!lis_matvec(A,x,r) && !lis_vector_xpay(b,-1.0,r) && !lis_vector_nrm2(r,&rn));
            RB_CHECK((double)rn <= 1e-6*(1+1e-10)*(double)bn);
            RB_CHECK(fabs((double)resid-(double)rn/(double)bn) <= 1e-9);
            lis_solver_destroy(s); s = NULL;
        }
        printf("nrm2_b %s: iterations %d %d %d %d\n",names[i],(int)iter[0],(int)iter[1],(int)iter[2],(int)iter[3]);
        RB_CHECK(iter[1] == iter[0] && 4*iter[2] < 3*iter[0] && iter[3] <= 1);
        RB_CHECK(!lis_solver_create(&s));
        sprintf(text,"-i %s -p jacobi -conv_cond nrm1_b",names[i]);
        RB_CHECK(!lis_solver_set_option(text,s) && lis_solve(A,b,x,s) == LIS_ERR_ILL_ARG);
        lis_solver_destroy(s); s = NULL;
    }
    failed = 0;
done:
    if (s) lis_solver_destroy(s);
    if (e) lis_vector_destroy(e);
    if (r) lis_vector_destroy(r);
    if (x) lis_vector_destroy(x);
    if (b) lis_vector_destroy(b);
    if (A) lis_matrix_destroy(A);
    return failed;
#undef RB_CHECK
}

static int check_eisenstat_walker(void)
{
    LIS_SOLVER s = NULL;
    LIS_MATRIX A = NULL;
    LIS_VECTOR rhs = NULL, x = NULL;
    double eta = -1;
    int failed = 1;
#define EW_CHECK(c) do { if (!(c)) { fprintf(stderr,"EW failure at %d: %s\n",__LINE__,#c); goto done; } } while (0)
#define EW(f,p,e) lis_solver_set_eisenstat_walker(s,f,p,e,1e-8,0.5,&eta)
    EW_CHECK(lis_solver_create(&s) == LIS_SUCCESS);
    EW_CHECK(!EW(10,0,0) && eta == 0.5);
    EW_CHECK(s->options[LIS_OPTIONS_CONV_COND] == LIS_CONV_COND_NRM2_B);
    EW_CHECK(!EW(1,10,eta) && fabs(eta-0.225) < 1e-15);
    EW_CHECK(!EW(0.1,1,eta) && fabs(eta-0.009) < 1e-15);
    EW_CHECK(!EW(1e-30,0.1,eta) && eta == 1e-8);
    EW_CHECK(!EW(1e300,1e-300,eta) && eta == 0.5);
    EW_CHECK(!EW(1,2,0.1) && fabs(eta-0.225) < 1e-15);
    EW_CHECK(EW(NAN,0,0) == LIS_ERR_ILL_ARG);
    EW_CHECK(EW(0,1,0.1) == LIS_ERR_ILL_ARG);
    EW_CHECK(EW(1,0,0.1) == LIS_ERR_ILL_ARG);
    EW_CHECK(EW(1,1,0) == LIS_ERR_ILL_ARG);
    EW_CHECK(EW(1,INFINITY,0.1) == LIS_ERR_ILL_ARG);
    EW_CHECK(lis_solver_set_eisenstat_walker(s,1,0,0,0.5,0.1,&eta) == LIS_ERR_ILL_ARG);
    EW_CHECK(lis_solver_set_eisenstat_walker(s,1,0,0,0.1,1,&eta) == LIS_ERR_ILL_ARG);
    EW_CHECK(lis_solver_set_eisenstat_walker(s,1,0,0,0.1,0.5,NULL) == LIS_ERR_ILL_ARG);
    EW_CHECK(fabs(eta-0.225) < 1e-15 && s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN] == eta);
    EW_CHECK(!EW(1,0,0) && eta == 0.5);
    /* 2I x = 1. Warm start at 0.4 has RHS-relative error 0.2.
     * Accept it with eta=0.5 but solve with a tighter forcing term. */
    EW_CHECK(!create_matrix(2.0,&A));
    EW_CHECK(!lis_vector_duplicate(A,&rhs) && !lis_vector_duplicate(A,&x));
    EW_CHECK(!lis_vector_set_all(1.0,rhs) && !lis_vector_set_all(0.4,x));
    EW_CHECK(!lis_solver_set_option("-i cg -p none -initx_zeros false",s));
    EW_CHECK(!EW(1,0,0));
    EW_CHECK(!lis_solve_sequence(A,rhs,x,s) && s->retcode == LIS_SUCCESS);
    EW_CHECK(fabs((double)s->resid-0.2) < 1e-10);
    EW_CHECK(!EW(0.1,1,eta));
    EW_CHECK(eta == 0.225);
    EW_CHECK(!EW(0.01,0.1,eta));
    EW_CHECK(!lis_solve_sequence(A,rhs,x,s) && s->retcode == LIS_SUCCESS);
    EW_CHECK((double)s->resid < 1e-10);
    failed = 0;
done:
    if (s) lis_solver_destroy(s);
    if (x) lis_vector_destroy(x);
    if (rhs) lis_vector_destroy(rhs);
    if (A) lis_matrix_destroy(A);
    return failed;
#undef EW
#undef EW_CHECK
}

int main(int argc, char **argv)
{
	LIS_MATRIX A0 = NULL;
	LIS_MATRIX A1 = NULL;
	LIS_SOLVER solver = NULL;
	LIS_SOLVER legacy_solver = NULL;
	LIS_SOLVER sequence_solver = NULL;
	LIS_PRECON sequence_precon0 = NULL;
	void *sequence_work0 = NULL;
	LIS_VECTOR b = NULL;
	LIS_VECTOR x = NULL;
	LIS_PRECON p0 = NULL;
	LIS_PRECON p1 = NULL;
	LIS_INT err;
	LIS_INT policy;
	int failed = 0;

	err = lis_initialize(&argc,&argv);
	if( err ) return 1;

	err = lis_precon_register_ex(
		"seqs4",
		sequence_create,
		sequence_psolve,
		sequence_psolve,
		sequence_destroy);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = create_matrix((LIS_SCALAR)2.0,&A0);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = create_matrix((LIS_SCALAR)3.0,&A1);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_solver_create(&solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	/*
	 * Sequence policy is persistent solver configuration.
	 * AUTO is behavior-neutral until automatic sequence
	 * decisions are implemented by the solver.
	 */
	err = lis_solver_get_sequence_policy(
	        solver,&policy);
	if( err ||
	        policy!=LIS_SEQUENCE_POLICY_MANUAL )
	{
	        fprintf(
	                stderr,
	                "POLICY_DEFAULT failed: err=%d policy=%d\n",
	                (int)err,(int)policy);
	        failed = 1;
	        goto cleanup;
	}

	err = lis_solver_set_sequence_policy(
	        solver,LIS_SEQUENCE_POLICY_AUTO);
	if( err )
	{
	        fprintf(
	                stderr,
	                "POLICY_SET_AUTO failed: err=%d\n",
	                (int)err);
	        failed = 1;
	        goto cleanup;
	}

	err = lis_solver_get_sequence_policy(
	        solver,&policy);
	if( err ||
	        policy!=LIS_SEQUENCE_POLICY_AUTO )
	{
	        fprintf(
	                stderr,
	                "POLICY_GET_AUTO failed: err=%d policy=%d\n",
	                (int)err,(int)policy);
	        failed = 1;
	        goto cleanup;
	}

	err = lis_solver_reset_sequence(solver);
	if( err )
	{
	        fprintf(
	                stderr,
	                "POLICY_RESET failed: err=%d\n",
	                (int)err);
	        failed = 1;
	        goto cleanup;
	}

	err = lis_solver_get_sequence_policy(
	        solver,&policy);
	if( err ||
	        policy!=LIS_SEQUENCE_POLICY_AUTO )
	{
	        fprintf(
	                stderr,
	                "POLICY_RESET_PRESERVE failed: err=%d policy=%d\n",
	                (int)err,(int)policy);
	        failed = 1;
	        goto cleanup;
	}

	err = lis_solver_set_sequence_policy(
	        solver,LIS_SEQUENCE_POLICY_MANUAL);
	if( err )
	{
	        fprintf(
	                stderr,
	                "POLICY_SET_MANUAL failed: err=%d\n",
	                (int)err);
	        failed = 1;
	        goto cleanup;
	}

	err = lis_solver_set_option(
		"-i gmres -p seqs4 "
		"-scale none -print none "
		"-restart 2 -maxiter 20 "
		"-maxiter_noimp 0 -tol 1e-12",
		solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	/* BUILD */
	err = lis_solver_sequence_prepare_precon(
		A0,solver,&p0);
	if( err || p0==NULL )
	{
		fprintf(stderr,"BUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(1,0,"BUILD");
	if( failed ) goto cleanup;

	/* REUSE */
	err = lis_solver_sequence_prepare_precon(
		A0,solver,&p1);
	if( err || p1!=p0 )
	{
		fprintf(stderr,"REUSE failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(1,0,"REUSE");
	if( failed ) goto cleanup;

	/*
	 * Configuration change must invalidate the persistent
	 * preconditioner even when matrix generations are unchanged.
	 */
	err = lis_solver_set_option(
		"-ilu_fill 1",
		solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_solver_sequence_prepare_precon(
		A0,solver,&p1);
	if( err || p1==NULL )
	{
		fprintf(stderr,"CONFIG_REBUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(2,1,"CONFIG_REBUILD");
	if( failed ) goto cleanup;

	/* Numerical generation change -> REBUILD. */
	err = lis_matrix_mark_values_changed(A0);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_solver_sequence_prepare_precon(
		A0,solver,&p1);
	if( err || p1==NULL )
	{
		fprintf(stderr,"VALUE_REBUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(3,2,"VALUE_REBUILD");
	if( failed ) goto cleanup;

	/* Structural generation change -> REBUILD. */
	err = lis_matrix_mark_structure_changed(A0);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_solver_sequence_prepare_precon(
		A0,solver,&p1);
	if( err || p1==NULL )
	{
		fprintf(stderr,"STRUCTURE_REBUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(
		4,3,"STRUCTURE_REBUILD");
	if( failed ) goto cleanup;

	/*
	 * Different matrix object with compatible generations
	 * must also force a rebuild.
	 */
	err = lis_solver_sequence_prepare_precon(
		A1,solver,&p1);
	if( err || p1==NULL )
	{
		fprintf(stderr,"MATRIX_REBUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(5,4,"MATRIX_REBUILD");
	if( failed ) goto cleanup;

	/* Explicit reset. */
	err = lis_solver_sequence_precon_destroy(solver);
	if( err )
	{
		fprintf(stderr,"RESET failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(5,5,"RESET");
	if( failed ) goto cleanup;

	if( solver->sequence_precon!=NULL ||
	    solver->precon!=NULL )
	{
		fprintf(
			stderr,
			"RESET left live preconditioner state\n");
		failed = 1;
		goto cleanup;
	}

	/*
	 * Final BUILD is intentionally left alive.
	 * lis_solver_destroy() must release it.
	 */
	err = lis_solver_sequence_prepare_precon(
		A1,solver,&p1);
	if( err || p1==NULL )
	{
		fprintf(stderr,"FINAL_BUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(6,5,"FINAL_BUILD");
	if( failed ) goto cleanup;

	lis_solver_destroy(solver);
	solver = NULL;

	failed |= check_counts(
		6,6,"SOLVER_DESTROY");

	/*
	 * Legacy lis_solve() still owns a temporary preconditioner.
	 * It must destroy it and leave solver->precon clear.
	 */
	err = lis_solver_create(&legacy_solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_solver_set_option(
		"-i gmres -p seqs4 "
		"-scale none -print none "
		"-restart 2 -maxiter 20 "
		"-maxiter_noimp 0 -tol 1e-12",
		legacy_solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_vector_duplicate(A0,&b);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_vector_duplicate(A0,&x);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	lis_vector_set_all((LIS_SCALAR)1.0,b);
	lis_vector_set_all((LIS_SCALAR)0.0,x);

	err = lis_solve(A0,b,x,legacy_solver);
	if( err )
	{
		fprintf(stderr,"LEGACY_SOLVE failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(7,7,"LEGACY_SOLVE");
	if( failed ) goto cleanup;

	if( legacy_solver->precon!=NULL )
	{
		fprintf(stderr,
			"legacy lis_solve left dangling preconditioner\n");
		failed = 1;
		goto cleanup;
	}

	printf("LEGACY_SOLVE PASSED\n");

	/* ---------------------------------------------------- */
	/* S5 public sequence-solve API                         */
	/* ---------------------------------------------------- */

	err = lis_solver_create(&sequence_solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_solver_set_option(
		"-i gmres -p seqs4 "
		"-scale none -print none "
		"-restart 2 -maxiter 20 "
		"-maxiter_noimp 0 -tol 1e-12",
		sequence_solver);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	/* First solve -> BUILD. */
	lis_vector_set_all((LIS_SCALAR)1.0,b);
	lis_vector_set_all((LIS_SCALAR)0.0,x);

	err = lis_solve_sequence(
		A0,b,x,sequence_solver);
	if( err )
	{
		fprintf(stderr,"SEQUENCE_SOLVE_0 failed\n");
		failed = 1;
		goto cleanup;
	}

	if( sequence_solver->retcode!=LIS_SUCCESS )
	{
		fprintf(
			stderr,
			"SEQUENCE_SOLVE_0 iterative status=%d\n",
			(int)sequence_solver->retcode);
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(8,7,"SEQUENCE_SOLVE_0");
	if( failed ) goto cleanup;

	if( sequence_solver->sequence_precon==NULL ||
	    sequence_solver->work==NULL )
	{
		fprintf(
			stderr,
			"SEQUENCE_SOLVE_0 did not retain reusable state\n");
		failed = 1;
		goto cleanup;
	}

	sequence_precon0 = sequence_solver->sequence_precon;
	sequence_work0 = (void *)sequence_solver->work;

	/* Second solve -> REUSE preconditioner and workspace. */
	lis_vector_set_all((LIS_SCALAR)2.0,b);
	lis_vector_set_all((LIS_SCALAR)0.0,x);

	err = lis_solve_sequence(
		A0,b,x,sequence_solver);
	if( err )
	{
		fprintf(stderr,"SEQUENCE_SOLVE_1 failed\n");
		failed = 1;
		goto cleanup;
	}

	if( sequence_solver->retcode!=LIS_SUCCESS )
	{
		fprintf(
			stderr,
			"SEQUENCE_SOLVE_1 iterative status=%d\n",
			(int)sequence_solver->retcode);
		failed = 1;
		goto cleanup;
	}

	if( sequence_solver->sequence_precon!=sequence_precon0 )
	{
		fprintf(stderr,"SEQUENCE_SOLVE_1 rebuilt preconditioner\n");
		failed = 1;
		goto cleanup;
	}

	if( (void *)sequence_solver->work!=sequence_work0 )
	{
		fprintf(stderr,"SEQUENCE_SOLVE_1 rebuilt workspace\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(8,7,"SEQUENCE_SOLVE_1");
	if( failed ) goto cleanup;

	/* Matrix value generation change -> REBUILD. */
	err = lis_matrix_mark_values_changed(A0);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	lis_vector_set_all((LIS_SCALAR)3.0,b);
	lis_vector_set_all((LIS_SCALAR)0.0,x);

	err = lis_solve_sequence(
		A0,b,x,sequence_solver);
	if( err )
	{
		fprintf(stderr,"SEQUENCE_SOLVE_REBUILD failed\n");
		failed = 1;
		goto cleanup;
	}

	if( sequence_solver->retcode!=LIS_SUCCESS )
	{
		fprintf(
			stderr,
			"SEQUENCE_SOLVE_REBUILD iterative status=%d\n",
			(int)sequence_solver->retcode);
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(
		9,8,"SEQUENCE_SOLVE_REBUILD");
	if( failed ) goto cleanup;

	if( sequence_solver->sequence_precon==NULL )
	{
		fprintf(stderr,"SEQUENCE_SOLVE_REBUILD lost preconditioner\n");
		failed = 1;
		goto cleanup;
	}

	/* Explicit sequence reset. */
	err = lis_solver_reset_sequence(sequence_solver);
	if( err )
	{
		fprintf(stderr,"SEQUENCE_RESET failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(9,9,"SEQUENCE_RESET");
	if( failed ) goto cleanup;

	if( sequence_solver->sequence_precon!=NULL ||
	    sequence_solver->precon!=NULL ||
	    sequence_solver->work!=NULL ||
	    sequence_solver->rhistory!=NULL ||
	    sequence_solver->A!=NULL ||
	    sequence_solver->b!=NULL ||
	    sequence_solver->x!=NULL ||
	    sequence_solver->xx!=NULL )
	{
		fprintf(
			stderr,
			"SEQUENCE_RESET left persistent/transient state\n");
		failed = 1;
		goto cleanup;
	}

	/* Reset must be idempotent. */
	err = lis_solver_reset_sequence(sequence_solver);
	if( err )
	{
		fprintf(stderr,"SEQUENCE_RESET_2 failed\n");
		failed = 1;
		goto cleanup;
	}

	failed |= check_counts(9,9,"SEQUENCE_RESET_2");
	if( failed ) goto cleanup;


    /*
     * A value-generation change with a PSD-capable built-in
     * preconditioner must perform a numeric update without replacing
     * the persistent preconditioner object.
     */
    {
        LIS_PRECON update_precon0;
        LIS_UNSIGNED_INT structure0;
        LIS_UNSIGNED_INT value0;
        LIS_UNSIGNED_INT structure1;
        LIS_UNSIGNED_INT value1;
        LIS_SEQUENCE_DIAGNOSTICS diag;
        void *user_data;
        int user_sentinel;

        user_sentinel = 12345;
        user_data = NULL;

        err = lis_solver_set_option(
                "-i gmres -p ilu -ilu_fill 0 "
                "-scale none -print none "
                "-restart 4 -maxiter 50 "
                "-maxiter_noimp 0 -tol 1e-12 "
                "-initx_zeros true",
                sequence_solver);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE option setup failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        lis_vector_set_all((LIS_SCALAR)1.0,b);
        lis_vector_set_all((LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
                A0,b,x,sequence_solver);
        if( err!=LIS_SUCCESS ||
            sequence_solver->retcode!=LIS_SUCCESS )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE first solve failed "
                    "api=%d status=%d\n",
                    (int)err,
                    (int)sequence_solver->retcode);
            failed = 1;
            goto cleanup;
        }

        update_precon0 =
                sequence_solver->sequence_precon;

        if( update_precon0==NULL )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE no persistent "
                    "preconditioner after first solve\n");
            failed = 1;
            goto cleanup;
        }

        err = lis_matrix_get_generation(
                A0,&structure0,&value0);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE generation query 0 "
                    "failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        /*
         * Mark the outer preconditioner object so an accidental
         * destroy/create cycle cannot masquerade as pointer reuse.
         */
        err = lis_precon_set_user_data(
                update_precon0,
                (void *)&user_sentinel);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE user-data setup "
                    "failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        err = lis_matrix_mark_values_changed(A0);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE mark-values "
                    "failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        err = lis_matrix_get_generation(
                A0,&structure1,&value1);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE generation query 1 "
                    "failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        if( structure1!=structure0 ||
            value1!=value0+1 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE bad generation "
                    "before=%llu/%llu after=%llu/%llu\n",
                    (unsigned long long)structure0,
                    (unsigned long long)value0,
                    (unsigned long long)structure1,
                    (unsigned long long)value1);
            failed = 1;
            goto cleanup;
        }

        lis_vector_set_all((LIS_SCALAR)2.0,b);
        lis_vector_set_all((LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
                A0,b,x,sequence_solver);
        if( err!=LIS_SUCCESS ||
            sequence_solver->retcode!=LIS_SUCCESS )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE second solve failed "
                    "api=%d status=%d\n",
                    (int)err,
                    (int)sequence_solver->retcode);
            failed = 1;
            goto cleanup;
        }

        if( sequence_solver->sequence_precon!=
            update_precon0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE replaced "
                    "persistent preconditioner\n");
            failed = 1;
            goto cleanup;
        }

        err = lis_precon_get_user_data(
                sequence_solver->sequence_precon,
                &user_data);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE user-data query "
                    "failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        if( user_data!=(void *)&user_sentinel )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE preconditioner "
                    "identity marker was lost\n");
            failed = 1;
            goto cleanup;
        }

        if( sequence_solver->
                sequence_precon_structure_generation!=
                    structure1 ||
            sequence_solver->
                sequence_precon_value_generation!=
                    value1 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE cached generation "
                    "is stale\n");
            failed = 1;
            goto cleanup;
        }

        err = lis_solver_get_sequence_diagnostics(
                sequence_solver,&diag);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE diagnostics "
                    "failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }

        if( diag.precon_rebuilds!=0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE unexpected recovery "
                    "rebuilds=%d\n",
                    (int)diag.precon_rebuilds);
            failed = 1;
            goto cleanup;
        }

        printf(
                "SEQUENCE_VALUE_UPDATE PASSED "
                "generation=%llu/%llu->%llu/%llu "
                "precon_preserved=1 rebuilds=%d\n",
                (unsigned long long)structure0,
                (unsigned long long)value0,
                (unsigned long long)structure1,
                (unsigned long long)value1,
                (int)diag.precon_rebuilds);

        err = lis_solver_reset_sequence(
                sequence_solver);
        if( err )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_VALUE_UPDATE reset failed: %d\n",
                    (int)err);
            failed = 1;
            goto cleanup;
        }
    }

    printf("LIS_SEQUENCE_VALUE_UPDATE_S10 PASSED\n");

    /*
     * A nonzero sequence preconditioner max age permits bounded
     * numerical reuse across value-generation changes.
     */
    {
        LIS_SOLVER age_solver;
        LIS_PRECON age_precon;
        LIS_UNSIGNED_INT sg0,vg0;
        LIS_UNSIGNED_INT sg1,vg1;
        LIS_INT configured_age;

        age_solver = NULL;
        age_precon = NULL;

        err = lis_solver_create(&age_solver);
        if( err )
        {
            failed = 1;
            goto cleanup;
        }

        err = lis_solver_set_option(
                "-i gmres -p ilu -ilu_fill 0 "
                "-scale none -print none "
                "-restart 4 -maxiter 50 "
                "-maxiter_noimp 0 -tol 1e-12 "
                "-initx_zeros true",
                age_solver);
        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        /*
         * Newly created solvers must preserve legacy eager
         * preconditioner updates until max-age reuse is enabled.
         */
        configured_age = -1;

        err = lis_solver_get_sequence_precon_max_age(
                age_solver,&configured_age);

        if( err ||
            configured_age!=0 ||
            age_solver->sequence_precon_age!=0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_MAX_AGE "
                    "default initialization failed "
                    "max_age=%d age=%d err=%d\n",
                    (int)configured_age,
                    (int)age_solver->sequence_precon_age,
                    (int)err);

            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        err = lis_solver_set_sequence_precon_max_age(
                age_solver,2);
        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        configured_age = -1;

        err = lis_solver_get_sequence_precon_max_age(
                age_solver,&configured_age);
        if( err || configured_age!=2 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_MAX_AGE config failed "
                    "value=%d err=%d\n",
                    (int)configured_age,
                    (int)err);
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        lis_vector_set_all((LIS_SCALAR)1.0,b);
        lis_vector_set_all((LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
                A0,b,x,age_solver);

        if( err!=LIS_SUCCESS ||
            age_solver->retcode!=LIS_SUCCESS )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        age_precon = age_solver->sequence_precon;

        err = lis_matrix_get_generation(
                A0,&sg0,&vg0);

        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        if( age_solver->sequence_precon_age!=0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_MAX_AGE initial age=%d\n",
                    (int)age_solver->sequence_precon_age);
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        /* First changed generation: reuse stale preconditioner. */
        err = lis_matrix_mark_values_changed(A0);
        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        lis_vector_set_all((LIS_SCALAR)2.0,b);
        lis_vector_set_all((LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
                A0,b,x,age_solver);

        if( err!=LIS_SUCCESS ||
            age_solver->retcode!=LIS_SUCCESS ||
            age_solver->sequence_precon!=age_precon ||
            age_solver->sequence_precon_age!=1 ||
            age_solver->sequence_precon_value_generation!=vg0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_MAX_AGE reuse1 failed "
                    "age=%d factor_gen=%llu expected=%llu\n",
                    (int)age_solver->sequence_precon_age,
                    (unsigned long long)
                        age_solver->sequence_precon_value_generation,
                    (unsigned long long)vg0);
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        configured_age = -1;

        err = lis_solver_get_sequence_precon_age(
            age_solver,&configured_age);

        if( err || configured_age!=1 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_AGE manual query failed "
                    "value=%d err=%d\n",
                    (int)configured_age,
                    (int)err);
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        printf(
            "SEQUENCE_PRECON_AGE_MANUAL PASSED age=%d\n",
            (int)configured_age);

        /* Second changed generation: one more bounded stale reuse. */
        err = lis_matrix_mark_values_changed(A0);
        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        lis_vector_set_all((LIS_SCALAR)3.0,b);
        lis_vector_set_all((LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
                A0,b,x,age_solver);

        if( err!=LIS_SUCCESS ||
            age_solver->retcode!=LIS_SUCCESS ||
            age_solver->sequence_precon!=age_precon ||
            age_solver->sequence_precon_age!=2 ||
            age_solver->sequence_precon_value_generation!=vg0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_MAX_AGE reuse2 failed "
                    "age=%d factor_gen=%llu expected=%llu\n",
                    (int)age_solver->sequence_precon_age,
                    (unsigned long long)
                        age_solver->sequence_precon_value_generation,
                    (unsigned long long)vg0);
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        /*
         * Third changed generation: max age reached, so perform
         * the PSD numeric update and refresh the generation snapshot.
         */
        err = lis_matrix_mark_values_changed(A0);
        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        err = lis_matrix_get_generation(
                A0,&sg1,&vg1);

        if( err )
        {
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        lis_vector_set_all((LIS_SCALAR)4.0,b);
        lis_vector_set_all((LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
                A0,b,x,age_solver);

        if( err!=LIS_SUCCESS ||
            age_solver->retcode!=LIS_SUCCESS ||
            age_solver->sequence_precon!=age_precon ||
            age_solver->sequence_precon_age!=0 ||
            age_solver->sequence_precon_value_generation!=vg1 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_MAX_AGE refresh failed "
                    "age=%d factor_gen=%llu current=%llu\n",
                    (int)age_solver->sequence_precon_age,
                    (unsigned long long)
                        age_solver->sequence_precon_value_generation,
                    (unsigned long long)vg1);
            failed = 1;
            lis_solver_destroy(age_solver);
            goto cleanup;
        }

        printf(
                "SEQUENCE_PRECON_MAX_AGE PASSED "
                "max_age=2 generation=%llu->%llu "
                "age_sequence=1,2,0 precon_preserved=1\n",
                (unsigned long long)vg0,
                (unsigned long long)vg1);

        lis_solver_destroy(age_solver);
    }

    printf("LIS_SEQUENCE_PRECON_MAX_AGE_S11 PASSED\n");




	/*
	 * The sequence solve operator and the matrix used to build the
	 * persistent preconditioner may be distinct.
	 *
	 * Preconditioner generation tracking must follow precon_A, while
	 * Krylov, residual certification, and solver state continue to use A.
	 */
	{
		LIS_SOLVER split_solver;
		LIS_PRECON split_precon;
		LIS_UNSIGNED_INT psg0,pvg0;
		LIS_UNSIGNED_INT psg1,pvg1;

		split_solver = NULL;
		split_precon = NULL;

		err = lis_solver_create(&split_solver);
		if( err )
		{
			failed = 1;
			goto cleanup;
		}

		err = lis_solver_set_option(
			"-i gmres -p ilu -ilu_fill 0 "
			"-scale none -print none "
			"-restart 4 -maxiter 50 "
			"-maxiter_noimp 0 -tol 1e-12 "
			"-initx_zeros true",
			split_solver);
		if( err )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"option setup failed: %d\n",
				(int)err);
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		err = lis_matrix_get_generation(
			A1,&psg0,&pvg0);
		if( err )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"initial generation query failed: %d\n",
				(int)err);
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		lis_vector_set_all((LIS_SCALAR)1.0,b);
		lis_vector_set_all((LIS_SCALAR)0.0,x);

		err = lis_solve_sequence_with_precon_matrix(
			A0,A1,b,x,split_solver);

		if( err!=LIS_SUCCESS ||
		    split_solver->retcode!=LIS_SUCCESS )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"first solve failed api=%d status=%d\n",
				(int)err,
				(int)split_solver->retcode);
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		if( split_solver->sequence_precon==NULL ||
		    split_solver->sequence_precon_matrix!=A1 ||
		    split_solver->A!=A0 )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"wrong solve/preconditioner ownership\n");
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		if( split_solver->
				sequence_precon_structure_generation!=psg0 ||
		    split_solver->
				sequence_precon_value_generation!=pvg0 )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"initial preconditioner generation mismatch\n");
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		split_precon =
			split_solver->sequence_precon;

		/*
		 * Changing only the solve-operator value generation must
		 * not invalidate the preconditioner matrix snapshot.
		 */
		err = lis_matrix_mark_values_changed(A0);
		if( err )
		{
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		lis_vector_set_all((LIS_SCALAR)2.0,b);
		lis_vector_set_all((LIS_SCALAR)0.0,x);

		err = lis_solve_sequence_with_precon_matrix(
			A0,A1,b,x,split_solver);

		if( err!=LIS_SUCCESS ||
		    split_solver->retcode!=LIS_SUCCESS ||
		    split_solver->sequence_precon!=split_precon ||
		    split_solver->sequence_precon_matrix!=A1 ||
		    split_solver->
				sequence_precon_structure_generation!=psg0 ||
		    split_solver->
				sequence_precon_value_generation!=pvg0 )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"solve-A generation incorrectly "
				"invalidated preconditioner state\n");
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		/*
		 * Changing precon_A must be observed by the persistent
		 * preconditioner lifecycle.  With the default max age of
		 * zero, a PSD-capable ILU performs an eager numeric update.
		 */
		err = lis_matrix_mark_values_changed(A1);
		if( err )
		{
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		err = lis_matrix_get_generation(
			A1,&psg1,&pvg1);
		if( err )
		{
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		if( psg1!=psg0 || pvg1!=pvg0+1 )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"unexpected preconditioner generation "
				"%llu/%llu -> %llu/%llu\n",
				(unsigned long long)psg0,
				(unsigned long long)pvg0,
				(unsigned long long)psg1,
				(unsigned long long)pvg1);
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		lis_vector_set_all((LIS_SCALAR)3.0,b);
		lis_vector_set_all((LIS_SCALAR)0.0,x);

		err = lis_solve_sequence_with_precon_matrix(
			A0,A1,b,x,split_solver);

		if( err!=LIS_SUCCESS ||
		    split_solver->retcode!=LIS_SUCCESS )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"preconditioner update solve failed "
				"api=%d status=%d\n",
				(int)err,
				(int)split_solver->retcode);
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		if( split_solver->sequence_precon!=split_precon ||
		    split_solver->sequence_precon_matrix!=A1 ||
		    split_solver->A!=A0 ||
		    split_solver->
				sequence_precon_structure_generation!=psg1 ||
		    split_solver->
				sequence_precon_value_generation!=pvg1 )
		{
			fprintf(
				stderr,
				"SEQUENCE_SEPARATE_PRECON "
				"preconditioner update ownership/generation "
				"failed\n");
			failed = 1;
			lis_solver_destroy(split_solver);
			goto cleanup;
		}

		printf(
			"SEQUENCE_SEPARATE_PRECON PASSED "
			"solve_matrix_distinct=1 "
			"precon_generation=%llu->%llu "
			"precon_preserved=1\n",
			(unsigned long long)pvg0,
			(unsigned long long)pvg1);

		lis_solver_destroy(split_solver);
	}

	printf("LIS_SEQUENCE_SEPARATE_PRECON_MATRIX PASSED\n");

	printf("LIS_SEQUENCE_SOLVE_S5 PASSED\n");


    /*
     * AUTO policy owns the numerical refresh decision.  A configured
     * max age remains available for manual policy but must not permit
     * stale numerical reuse while AUTO is active.
     */
    {
        LIS_SOLVER auto_solver = NULL;
        LIS_PRECON auto_precon = NULL;
        LIS_UNSIGNED_INT auto_sg0 = 0;
        LIS_UNSIGNED_INT auto_vg0 = 0;
        LIS_UNSIGNED_INT auto_sg1 = 0;
        LIS_UNSIGNED_INT auto_vg1 = 0;
        LIS_INT auto_max_age = -1;
        LIS_INT auto_policy = -1;

        err = lis_solver_create(&auto_solver);
        if( err )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO create failed: %d\n",
                (int)err);
            failed = 1;
            goto cleanup;
        }

        err = lis_solver_set_option(
            "-i gmres -p ilu -ilu_fill 0 "
            "-scale none -print none "
            "-restart 4 -maxiter 50 "
            "-maxiter_noimp 0 -tol 1e-12 "
            "-initx_zeros true",
            auto_solver);
        if( err )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO option failed: %d\n",
                (int)err);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        err = lis_solver_set_sequence_precon_max_age(
            auto_solver,2);
        if( err )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO max-age failed: %d\n",
                (int)err);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        err = lis_solver_set_sequence_policy(
            auto_solver,
            LIS_SEQUENCE_POLICY_AUTO);
        if( err )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO policy failed: %d\n",
                (int)err);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        err = lis_solver_get_sequence_precon_max_age(
            auto_solver,
            &auto_max_age);
        if( err || auto_max_age!=2 )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO max-age config "
                "lost: err=%d value=%d\n",
                (int)err,
                (int)auto_max_age);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        err = lis_solver_get_sequence_policy(
            auto_solver,
            &auto_policy);
        if( err ||
            auto_policy!=LIS_SEQUENCE_POLICY_AUTO )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO query failed: "
                "err=%d policy=%d\n",
                (int)err,
                (int)auto_policy);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        lis_vector_set_all(
            (LIS_SCALAR)1.0,b);
        lis_vector_set_all(
            (LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
            A0,b,x,auto_solver);

        if( err!=LIS_SUCCESS ||
            auto_solver->retcode!=LIS_SUCCESS ||
            auto_solver->sequence_precon==NULL )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO initial solve "
                "failed api=%d status=%d\n",
                (int)err,
                (int)auto_solver->retcode);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        auto_precon =
            auto_solver->sequence_precon;

        err = lis_matrix_get_generation(
            A0,
            &auto_sg0,
            &auto_vg0);

        if( err )
        {
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        err = lis_matrix_mark_values_changed(A0);

        if( err )
        {
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        err = lis_matrix_get_generation(
            A0,
            &auto_sg1,
            &auto_vg1);

        if( err ||
            auto_sg1!=auto_sg0 ||
            auto_vg1==auto_vg0 )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO generation "
                "transition failed\n");
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        lis_vector_set_all(
            (LIS_SCALAR)2.0,b);
        lis_vector_set_all(
            (LIS_SCALAR)0.0,x);

        err = lis_solve_sequence(
            A0,b,x,auto_solver);

        if( err!=LIS_SUCCESS ||
            auto_solver->retcode!=LIS_SUCCESS )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO changed solve "
                "failed api=%d status=%d\n",
                (int)err,
                (int)auto_solver->retcode);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        if( auto_solver->sequence_precon!=
                auto_precon ||
            auto_solver->sequence_precon_age!=0 ||
            auto_solver->
                sequence_precon_structure_generation!=
                    auto_sg1 ||
            auto_solver->
                sequence_precon_value_generation!=
                    auto_vg1 )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO refresh failed "
                "age=%d factor_gen=%llu/%llu "
                "matrix_gen=%llu/%llu same_precon=%d\n",
                (int)auto_solver->sequence_precon_age,
                (unsigned long long)
                    auto_solver->
                        sequence_precon_structure_generation,
                (unsigned long long)
                    auto_solver->
                        sequence_precon_value_generation,
                (unsigned long long)auto_sg1,
                (unsigned long long)auto_vg1,
                auto_solver->sequence_precon==
                    auto_precon);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        auto_max_age = -1;

        err = lis_solver_get_sequence_precon_max_age(
            auto_solver,
            &auto_max_age);

        if( err || auto_max_age!=2 )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO changed "
                "max-age configuration\n");
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        auto_policy = -1;

        err = lis_solver_get_sequence_policy(
            auto_solver,
            &auto_policy);

        if( err ||
            auto_policy!=LIS_SEQUENCE_POLICY_AUTO )
        {
            fprintf(
                stderr,
                "SEQUENCE_POLICY_AUTO changed policy\n");
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        auto_policy = -1;

        err = lis_solver_get_sequence_precon_age(
            auto_solver,
            &auto_policy);

        if( err || auto_policy!=0 )
        {
            fprintf(
                    stderr,
                    "SEQUENCE_PRECON_AGE auto query failed "
                    "value=%d err=%d\n",
                    (int)auto_policy,
                    (int)err);
            failed = 1;
            lis_solver_destroy(auto_solver);
            goto cleanup;
        }

        printf(
            "SEQUENCE_PRECON_AGE_AUTO PASSED age=%d\n",
            (int)auto_policy);

        printf(
            "SEQUENCE_POLICY_AUTO_PRECON PASSED "
            "max_age=%d age=%d generation=%llu->%llu "
            "precon_preserved=1\n",
            (int)auto_max_age,
            (int)auto_policy,
            (unsigned long long)auto_vg0,
            (unsigned long long)auto_vg1);

        lis_solver_destroy(auto_solver);
    }

    printf("LIS_SEQUENCE_POLICY_AUTO_A3 PASSED\n");

cleanup:

	if( sequence_solver )
	{
		lis_solver_destroy(sequence_solver);
		sequence_solver = NULL;
	}

	if( x )
	{
		lis_vector_destroy(x);
		x = NULL;
	}

	if( b )
	{
		lis_vector_destroy(b);
		b = NULL;
	}

	if( legacy_solver )
	{
		lis_solver_destroy(legacy_solver);
		legacy_solver = NULL;
	}

	if( solver )
	{
		lis_solver_destroy(solver);
		solver = NULL;
	}

	if( A1 ) lis_matrix_destroy(A1);
	if( A0 ) lis_matrix_destroy(A0);

	printf(
		"LIS_SEQUENCE_PRECON_S4_S5 %s "
		"create=%d destroy=%d\n",
		failed ? "FAILED" : "PASSED",
		create_count,
		destroy_count);

	failed |= check_eisenstat_walker();
	failed |= check_eisenstat_walker_solvers();
	failed |= check_rhs_relative_krylov();
	failed |= check_retry_target();
	failed |= check_eisenstat_walker_reuse();
	failed |= check_adaptive_ilutp();
	failed |= check_adaptive_ilutp_pilot();
	failed |= check_native_nd_solver();
	failed |= check_structural_reuse();
	lis_finalize();

	return failed ? 1 : 0;
}
