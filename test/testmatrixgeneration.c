#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <stdio.h>
#include "lis.h"
#include <math.h>

static int check_generation(
	LIS_MATRIX A,
	LIS_UNSIGNED_INT expected_structure,
	LIS_UNSIGNED_INT expected_value,
	const char *label)
{
	LIS_UNSIGNED_INT sg = 0;
	LIS_UNSIGNED_INT vg = 0;
	LIS_INT err;

	err = lis_matrix_get_generation(A,&sg,&vg);
	if( err )
	{
		fprintf(stderr,"%s: get_generation failed: %d\n",
		        label,(int)err);
		return 1;
	}

	if( sg!=expected_structure || vg!=expected_value )
	{
		fprintf(
			stderr,
			"%s: expected=(%llu,%llu) actual=(%llu,%llu)\n",
			label,
			(unsigned long long)expected_structure,
			(unsigned long long)expected_value,
			(unsigned long long)sg,
			(unsigned long long)vg);
		return 1;
	}

	printf(
		"%s structure=%llu values=%llu\n",
		label,
		(unsigned long long)sg,
		(unsigned long long)vg);

	return 0;
}


/*
 * Incremental RCO assembly regression.
 *
 * Unique entries force row-capacity growth.  Repeated ADD updates
 * then exercise duplicate lookup without extending the structure.
 */
static int
check_incremental_add_assembly(void)
{
    enum
    {
        GLOBAL_N = 256,
        WIDTH = 64,
        REPEATS = 4
    };

    LIS_MATRIX A;

    LIS_VECTOR x;
    LIS_VECTOR y;

    LIS_INT err;
    LIS_INT i;
    LIS_INT j;
    LIS_INT pass;
    LIS_INT row;
    LIS_INT col;

    LIS_REAL ynorm;
    LIS_REAL expected_row;
    LIS_REAL expected_norm;
    LIS_REAL relerr;


    A = NULL;
    x = NULL;
    y = NULL;

    ynorm = 0.0;


    err =
        lis_matrix_create(
            LIS_COMM_WORLD,
            &A);

    if( err )
        goto fail;


    err =
        lis_matrix_set_size(
            A,
            0,
            GLOBAL_N);

    if( err )
        goto fail;


    for(i=0;i<A->n;i++)
    {
        row =
            A->is
            +
            i;

        for(j=0;j<WIDTH;j++)
        {
            col =
                (
                    row
                    +
                    j
                )
                %
                GLOBAL_N;

            err =
                lis_matrix_set_value(
                    LIS_ADD_VALUE,
                    row,
                    col,
                    (LIS_SCALAR)1.0,
                    A);

            if( err )
                goto fail;
        }
    }


    for(pass=0;pass<REPEATS;pass++)
    {
        for(i=0;i<A->n;i++)
        {
            row =
                A->is
                +
                i;

            for(j=0;j<WIDTH;j++)
            {
                col =
                    (
                        row
                        +
                        j
                    )
                    %
                    GLOBAL_N;

                err =
                    lis_matrix_set_value(
                        LIS_ADD_VALUE,
                        row,
                        col,
                        (LIS_SCALAR)0.25,
                        A);

                if( err )
                    goto fail;
            }
        }
    }


    err =
        lis_matrix_assemble(
            A);

    if( err )
        goto fail;


    err =
        lis_vector_duplicate(
            A,
            &x);

    if( err )
        goto fail;


    err =
        lis_vector_duplicate(
            A,
            &y);

    if( err )
        goto fail;


    lis_vector_set_all(
        (LIS_SCALAR)1.0,
        x);


    err =
        lis_matvec(
            A,
            x,
            y);

    if( err )
        goto fail;


    err =
        lis_vector_nrm2(
            y,
            &ynorm);

    if( err )
        goto fail;


    expected_row =
        (LIS_REAL)WIDTH
        *
        (
            1.0
            +
            0.25
            *
            (LIS_REAL)REPEATS
        );

    expected_norm =
        expected_row
        *
        sqrt(
            (double)GLOBAL_N);


    relerr =
        fabs(
            (double)(
                ynorm
                -
                expected_norm))
        /
        (
            1.0
            +
            fabs(
                (double)expected_norm)
        );


    if( relerr>1.0e-12 )
    {
        fprintf(
            stderr,
            "incremental ADD assembly mismatch: "
            "norm=% .17e expected=% .17e rel=% .3e\n",
            (double)ynorm,
            (double)expected_norm,
            (double)relerr);

        goto fail;
    }


    if(y)
        lis_vector_destroy(y);

    if(x)
        lis_vector_destroy(x);

    if(A)
        lis_matrix_destroy(A);


    printf(
        "LIS_INCREMENTAL_ADD_ASSEMBLY PASSED "
        "n=%d width=%d repeats=%d rel=% .3e\n",
        GLOBAL_N,
        WIDTH,
        REPEATS,
        (double)relerr);

    return 0;


fail:

    if(y)
        lis_vector_destroy(y);

    if(x)
        lis_vector_destroy(x);

    if(A)
        lis_matrix_destroy(A);

    return 1;
}


/* Native union is deliberately restricted to real-double serial int32 CSR. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#define UNION_CHECK(c) do { if(!(c)) { fprintf(stderr,"CSR union failure at %d: %s\n",__LINE__,#c); goto done; } } while(0)
#define UNION_OK(c) UNION_CHECK((c)==LIS_SUCCESS)
static LIS_INT make_union_matrix(LIS_INT mode,LIS_MATRIX *a)
{
    const LIS_INT rows[2][5]={{0,2,4,5,6},{0,1,3,5,6}};
    const LIS_INT cols[2][6]={{0,1,0,1,2,3},{0,1,2,1,2,3}};
    const LIS_SCALAR vals[2][6]={{4,.3,.2,5,6,7},{4,5,.3,.2,6,7}};
    LIS_INT *p=NULL,*j=NULL,err,i,pattern=mode==1;
    LIS_SCALAR *v=NULL;
    if((err=lis_matrix_create(LIS_COMM_WORLD,a)) ||
       (err=lis_matrix_set_size(*a,0,4)))return err;
    if((err=lis_matrix_malloc_csr(4,6,&p,&j,&v)))return err;
    for(i=0;i<5;i++)p[i]=rows[pattern][i];
    for(i=0;i<6;i++){j[i]=cols[pattern][i];v[i]=vals[pattern][i]*(mode==2?1.125:1.0);}
    err=lis_matrix_set_csr(6,p,j,v,*a);
    if(err){lis_free(p);lis_free(j);lis_free(v);return err;}
    return lis_matrix_assemble(*a);
}
static int check_csr_union(void)
{
    LIS_MATRIX a=NULL,b=NULL,c=NULL,u=NULL,next=NULL,ext=NULL;
    LIS_SOLVER s=NULL;
    LIS_VECTOR rhs=NULL,x=NULL,t=NULL,r=NULL;
    LIS_UNSIGNED_INT sg,vg;
    LIS_INT added=-1,st,i,step;
    LIS_PRECON factor=NULL;
    LIS_SCALAR saved[8];
    int failed=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8) {
        UNION_CHECK(lis_matrix_csr_union_step(NULL,NULL,1,&next,&added)==LIS_ERR_NOT_IMPLEMENTED);
        UNION_CHECK(!next && !added);return 0;
    }
    UNION_OK(make_union_matrix(0,&a));UNION_OK(make_union_matrix(1,&b));UNION_OK(make_union_matrix(2,&c));
    UNION_OK(lis_matrix_csr_union_step(NULL,a,20,&u,&added));
    UNION_CHECK(u && added==6 && u->nnz==6 && u->is_sorted && u->value!=a->value);
    UNION_OK(lis_matrix_get_generation(u,&sg,&vg));
    UNION_CHECK(lis_matrix_csr_union_step(u,b,6,&next,&added)==LIS_OUT_OF_MEMORY && !next && !added);
    UNION_CHECK(!check_generation(u,sg,vg,"UNION_CAP_UNCHANGED"));
    for(i=0;i<6;i++)UNION_CHECK(u->value[i]==a->value[i]);
    UNION_OK(lis_matrix_csr_union_step(u,b,20,&next,&added));
    UNION_CHECK(next && added==2 && u->nnz==6 && next->nnz==8);
    UNION_CHECK(!check_generation(u,sg,vg,"UNION_GROWTH_OLD_UNCHANGED"));
    lis_matrix_destroy(u);u=next;next=NULL;
    UNION_OK(lis_matrix_get_generation(u,&sg,&vg));
    for(i=0;i<8;i++)saved[i]=u->value[i];
    UNION_CHECK(lis_matrix_csr_union_step(u,u,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    UNION_CHECK(lis_matrix_csr_union_step(u,c,20,NULL,&added)==LIS_ERR_ILL_ARG);
    /* Partially overlapping external input, not just identical base pointers. */
    UNION_OK(lis_matrix_create(LIS_COMM_WORLD,&ext));UNION_OK(lis_matrix_set_size(ext,0,4));
    UNION_OK(lis_matrix_set_csr_external(6,c->ptr,c->index,u->value+1,ext));UNION_OK(lis_matrix_assemble(ext));
    UNION_CHECK(lis_matrix_csr_union_step(u,ext,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    UNION_CHECK(lis_matrix_csr_union_step(ext,b,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    lis_matrix_destroy(ext);ext=NULL;
    /* The guard must not change any values or generation on invalid input. */
    c->value[0]=NAN;
    UNION_CHECK(lis_matrix_csr_union_step(u,c,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    c->value[0]=4.5;
    c->index[1]=0;
    UNION_CHECK(lis_matrix_csr_union_step(u,c,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    c->index[1]=1;
    u->is_scaled=LIS_TRUE;
    UNION_CHECK(lis_matrix_csr_union_step(u,c,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    u->is_scaled=LIS_FALSE;
    u->value_generation=(LIS_UNSIGNED_INT)-1;
    UNION_CHECK(lis_matrix_csr_union_step(u,c,20,&next,&added)==LIS_ERR_ILL_ARG && !next && !added);
    u->value_generation=vg;
    UNION_CHECK(!check_generation(u,sg,vg,"UNION_INVALID_UNCHANGED"));
    for(i=0;i<8;i++)UNION_CHECK(u->value[i]==saved[i]);
    UNION_OK(lis_solver_create(&s));
    UNION_OK(lis_solver_set_option("-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -ilutp_full_limit 10000 -ilutp_symbolic 1 -ilutp_md 1 -ilutp_reuse 1 -scale none -tol 1e-12 -maxiter 40 -print none",s));
    UNION_OK(lis_solver_set_sequence_policy(s,LIS_SEQUENCE_POLICY_AUTO));
    UNION_OK(lis_solver_set_sequence_precon_refresh_policy(s,LIS_SEQUENCE_PRECON_REFRESH_FROZEN_PATTERN));
    UNION_OK(lis_vector_duplicate(u,&rhs));UNION_OK(lis_vector_duplicate(u,&x));
    UNION_OK(lis_vector_duplicate(u,&t));UNION_OK(lis_vector_duplicate(u,&r));
    for(i=0;i<4;i++)t->value[i]=0.5+i;
    for(step=0;step<2;step++) {
        LIS_MATRIX current=step?c:b;
        LIS_REAL bn,rn;
        if(step) {
            UNION_OK(lis_matrix_csr_union_step(u,current,20,&next,&added));
            UNION_CHECK(!next && !added && u->nnz==8);
            UNION_CHECK(!check_generation(u,sg,vg+1,"UNION_SUBSET"));
            /* Former contact pair absent from c must be explicitly zero. */
            UNION_CHECK(u->value[4]==0.0 && u->value[5]==0.0);
        }
        UNION_OK(lis_matvec(current,t,rhs));UNION_OK(lis_vector_set_all(0,x));
        UNION_OK(lis_solve_sequence(u,rhs,x,s));UNION_OK(lis_solver_get_status(s,&st));
        UNION_CHECK(st==LIS_SUCCESS && s->sequence_precon && s->sequence_precon->ilutp_reuse);
        if(step)UNION_CHECK(s->sequence_precon==factor);else factor=s->sequence_precon;
        UNION_CHECK(s->sequence_precon_value_generation==u->value_generation);
        UNION_OK(lis_matvec(current,x,r));UNION_OK(lis_vector_axpy(-1,rhs,r));
        UNION_OK(lis_vector_nrm2(rhs,&bn));UNION_OK(lis_vector_nrm2(r,&rn));
        UNION_CHECK(bn>0 && isfinite((double)rn) && rn/bn<1e-12);
    }
    puts("CSR_UNION PASSED");failed=0;
done:
    if(s)lis_solver_destroy(s);
    if(rhs)lis_vector_destroy(rhs);if(x)lis_vector_destroy(x);
    if(t)lis_vector_destroy(t);if(r)lis_vector_destroy(r);
    if(ext)lis_matrix_destroy(ext);if(a)lis_matrix_destroy(a);
    if(b)lis_matrix_destroy(b);if(c)lis_matrix_destroy(c);
    if(u)lis_matrix_destroy(u);if(next)lis_matrix_destroy(next);
    return failed;
}
#undef UNION_OK
#undef UNION_CHECK
#else
static int check_csr_union(void)
{
    LIS_MATRIX replacement=NULL;
    LIS_INT added=-1;
    return lis_matrix_csr_union_step(NULL,NULL,1,&replacement,&added)!=LIS_ERR_NOT_IMPLEMENTED || replacement!=NULL || added!=0;
}
#endif

int main(int argc, char **argv)
{
	LIS_MATRIX A = NULL;
	LIS_MATRIX B = NULL;
	LIS_UNSIGNED_INT g = 0;
	LIS_INT err;
	int failed = 0;

	err = lis_initialize(&argc,&argv);
	if( err ) return 1;

	err = lis_matrix_create(LIS_COMM_WORLD,&A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	failed |= check_generation(A,0,0,"INITIAL");

	err = lis_matrix_mark_values_changed(A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}
	failed |= check_generation(A,0,1,"VALUES1");

	err = lis_matrix_mark_values_changed(A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}
	failed |= check_generation(A,0,2,"VALUES2");

	err = lis_matrix_mark_structure_changed(A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}
	failed |= check_generation(A,1,3,"STRUCTURE1");

	err = lis_matrix_set_size(A,0,2);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_matrix_set_value(
		LIS_INS_VALUE,0,0,(LIS_SCALAR)2.0,A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_matrix_set_value(
		LIS_INS_VALUE,1,1,(LIS_SCALAR)3.0,A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	err = lis_matrix_assemble(A);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	failed |= check_generation(A,1,3,"AFTER_ASSEMBLY");

	err = lis_matrix_duplicate(A,&B);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	failed |= check_generation(B,0,0,"DUPLICATE_INITIAL");

	err = lis_matrix_mark_values_changed(B);
	if( err )
	{
		failed = 1;
		goto cleanup;
	}

	failed |= check_generation(B,0,1,"DUPLICATE_CHANGED");
	failed |= check_generation(A,1,3,"ORIGINAL_UNCHANGED");

	err = lis_matrix_get_generation(A,&g,NULL);
	if( err || g!=1 )
	{
		fprintf(stderr,"structure-only generation query failed\n");
		failed = 1;
	}

	g = 0;

	err = lis_matrix_get_generation(A,NULL,&g);
	if( err || g!=3 )
	{
		fprintf(stderr,"value-only generation query failed\n");
		failed = 1;
	}

	err = lis_matrix_get_generation(A,NULL,NULL);
	if( err!=LIS_ERR_ILL_ARG )
	{
		fprintf(
			stderr,
			"NULL output test: expected=%d actual=%d\n",
			(int)LIS_ERR_ILL_ARG,
			(int)err);
		failed = 1;
	}

cleanup:

	if( B ) lis_matrix_destroy(B);
	if( A ) lis_matrix_destroy(A);

	printf(
		"LIS_MATRIX_GENERATION_S1 %s\n",
		failed ? "FAILED" : "PASSED");

	failed |=
	    check_incremental_add_assembly();

	failed |= check_csr_union();
	lis_finalize();

	return failed ? 1 : 0;
}
