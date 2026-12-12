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
#include <float.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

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

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int check_csr_affine(void)
{
    LIS_MATRIX operands[3]={NULL,NULL,NULL},A=NULL,rejected=NULL;
    LIS_CSR_AFFINE p=NULL,invalid=NULL;
    LIS_VECTOR x=NULL,y=NULL,ref=NULL,tmp=NULL;
    LIS_SCALAR coeff[3]={1,2,-0.5},saved[8],old;
    LIS_INT *ptr=NULL,*index=NULL,i,k,step,oldcol;
    LIS_SCALAR *value=NULL;
    LIS_UNSIGNED_INT sg,vg,sg1,vg1;
    LIS_REAL norm;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define AFFINE_CHECK(e) do{if(!(e)){fprintf(stderr,"affine CSR line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    for(k=0;k<3;k++)AFFINE_CHECK(!make_union_matrix(k,&operands[k]));
    AFFINE_CHECK(lis_csr_affine_create(3,operands,coeff,7,&invalid,&rejected)==LIS_OUT_OF_MEMORY && !invalid && !rejected);
    AFFINE_CHECK(!lis_csr_affine_create(3,operands,coeff,8,&p,&A));
    AFFINE_CHECK(A && A->nnz==8 && A->is_sorted);
    ptr=A->ptr;index=A->index;value=A->value;
    AFFINE_CHECK(!lis_matrix_get_generation(A,&sg,&vg));
    AFFINE_CHECK(!lis_vector_duplicate(A,&x) && !lis_vector_duplicate(A,&y) &&
                 !lis_vector_duplicate(A,&ref) && !lis_vector_duplicate(A,&tmp));
    for(i=0;i<4;i++)x->value[i]=i+1.0;
    for(step=0;step<4;step++)
    {
        if(step==1){coeff[0]=0;coeff[1]=-2;coeff[2]=3;}
        if(step==2){coeff[0]=coeff[1]=coeff[2]=0;}
        if(step==3){
            coeff[0]=1;coeff[1]=2;coeff[2]=1;
            operands[1]->value[0]+=0.5;
            AFFINE_CHECK(!lis_matrix_mark_values_changed(operands[1]));
        }
        if(step)AFFINE_CHECK(!lis_csr_affine_update(p,coeff));
        AFFINE_CHECK(A->ptr==ptr && A->index==index && A->value==value && A->nnz==8);
        AFFINE_CHECK(!lis_matrix_get_generation(A,&sg1,&vg1) && sg1==sg && vg1==vg+(LIS_UNSIGNED_INT)step);
        AFFINE_CHECK(!lis_vector_set_all(0,ref));
        for(k=0;k<3;k++){
            AFFINE_CHECK(!lis_matvec(operands[k],x,tmp));
            AFFINE_CHECK(!lis_vector_axpy(coeff[k],tmp,ref));
        }
        AFFINE_CHECK(!lis_matvec(A,x,y) && !lis_vector_axpy(-1,ref,y));
        AFFINE_CHECK(!lis_vector_nrm2(y,&norm) && norm<1e-12);
    }
    for(i=0;i<8;i++)saved[i]=value[i];
    coeff[0]=DBL_MAX;
    AFFINE_CHECK(lis_csr_affine_update(p,coeff)==LIS_ERR_ILL_ARG);
    coeff[0]=NAN;
    AFFINE_CHECK(lis_csr_affine_update(p,coeff)==LIS_ERR_ILL_ARG);
    coeff[0]=1;
    old=operands[1]->value[0];operands[1]->value[0]=INFINITY;
    AFFINE_CHECK(lis_csr_affine_update(p,coeff)==LIS_ERR_ILL_ARG);
    operands[1]->value[0]=old;
    /* Sorted, in-range edit at a previously diagonal-only row. */
    oldcol=operands[1]->index[0];operands[1]->index[0]=1;
    AFFINE_CHECK(lis_csr_affine_update(p,coeff)==LIS_ERR_ILL_ARG);
    operands[1]->index[0]=oldcol;
    AFFINE_CHECK(!lis_matrix_mark_structure_changed(operands[2]));
    AFFINE_CHECK(lis_csr_affine_update(p,coeff)==LIS_ERR_ILL_ARG);
    AFFINE_CHECK(!lis_matrix_get_generation(A,&sg,&vg) && sg==sg1 && vg==vg1);
    for(i=0;i<8;i++)AFFINE_CHECK(value[i]==saved[i]);
    puts("CSR_AFFINE union, parameter updates, zero coefficients, generation and failure atomicity: PASS");
    fail=0;
done:
    if(tmp)lis_vector_destroy(tmp);
    if(ref)lis_vector_destroy(ref);
    if(y)lis_vector_destroy(y);
    if(x)lis_vector_destroy(x);
    lis_csr_affine_destroy(p);
    lis_csr_affine_destroy(invalid);
    for(k=0;k<3;k++)if(operands[k])lis_matrix_destroy(operands[k]);
    return fail;
#undef AFFINE_CHECK
}
/* Two ordered contributions at the production scatter threshold. */
/* Two distinct patterns with shared and interleaved union entries.
 * Each source exceeds or meets the production parallel scatter threshold. */
static int check_csr_affine_large(void)
{
    const LIS_INT n=32768;
    LIS_MATRIX B=NULL,D=NULL,A=NULL,C=NULL,operands[2];
    LIS_CSR_AFFINE p=NULL,q=NULL;
    LIS_INT i,k,basecol,*ptr=NULL,*index=NULL;
    LIS_SCALAR *v=NULL,coef[2]={2,3};
    LIS_SCALAR expect[4];
    int fail=1;
#ifdef _OPENMP
    int threads=omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8){fail=0;goto done;}
    if(lis_matrix_create(LIS_COMM_WORLD,&B)||lis_matrix_set_size(B,0,n)||
       lis_matrix_malloc_csr(n,2*n,&ptr,&index,&v))goto done;
    for(i=0;i<n;i++)
    {
        basecol=4*(i/4);
        ptr[i]=2*i;index[2*i]=basecol;index[2*i+1]=basecol+2;
        v[2*i]=1+(i%7);v[2*i+1]=2+(i%11);
    }
    ptr[n]=2*n;
    if(lis_matrix_set_csr(2*n,ptr,index,v,B))goto done;
    ptr=NULL;index=NULL;v=NULL;
    if(lis_matrix_assemble(B))goto done;
    B->is_sorted=LIS_TRUE;
    if(lis_matrix_create(LIS_COMM_WORLD,&D)||lis_matrix_set_size(D,0,n)||
       lis_matrix_malloc_csr(n,3*n,&ptr,&index,&v))goto done;
    for(i=0;i<n;i++)
    {
        basecol=4*(i/4);
        ptr[i]=3*i;index[3*i]=basecol+1;index[3*i+1]=basecol+2;index[3*i+2]=basecol+3;
        v[3*i]=3+(i%13);v[3*i+1]=4+(i%17);v[3*i+2]=5+(i%19);
    }
    ptr[n]=3*n;
    if(lis_matrix_set_csr(3*n,ptr,index,v,D))goto done;
    ptr=NULL;index=NULL;v=NULL;
    if(lis_matrix_assemble(D))goto done;
    D->is_sorted=LIS_TRUE;operands[0]=B;operands[1]=D;
    if(lis_csr_affine_create(2,operands,coef,4*n,&p,&A))goto done;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    if(lis_csr_affine_create(2,operands,coef,4*n,&q,&C))goto done;
    if(A->nnz!=4*n || C->nnz!=4*n ||
       memcmp(A->ptr,C->ptr,((size_t)n+1)*sizeof(*A->ptr)) ||
       memcmp(A->index,C->index,(size_t)4*n*sizeof(*A->index)) ||
       memcmp(A->value,C->value,(size_t)4*n*sizeof(*A->value)))goto done;
    /* Refresh both plans with changed source values and signed weights. */
    for(i=0;i<2*n;i++)B->value[i]+=1;
    for(i=0;i<3*n;i++)D->value[i]-=2;
    if(lis_matrix_mark_values_changed(B)||lis_matrix_mark_values_changed(D))goto done;
    coef[0]=-2;coef[1]=7;
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    if(lis_csr_affine_update(p,coef))goto done;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    if(lis_csr_affine_update(q,coef) ||
       memcmp(A->value,C->value,(size_t)4*n*sizeof(*A->value)))goto done;
    if(C->ptr[n]!=4*n)goto done;
    for(i=0;i<n;i++)
    {
        basecol=4*(i/4);
        expect[0]=-2*B->value[2*i];
        expect[1]=7*D->value[3*i];
        expect[2]=-2*B->value[2*i+1]+7*D->value[3*i+1];
        expect[3]=7*D->value[3*i+2];
        if(C->ptr[i]!=4*i)goto done;
        for(k=0;k<4;k++)
            if(C->index[4*i+k]!=basecol+k || C->value[4*i+k]!=expect[k])goto done;
    }
    puts("CSR_AFFINE_LARGE distinct interleaved patterns serial/parallel equivalence PASS");fail=0;
done:
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    lis_csr_affine_destroy(p);lis_csr_affine_destroy(q);
    if(B)lis_matrix_destroy(B);if(D)lis_matrix_destroy(D);
    lis_free(ptr);lis_free(index);lis_free(v);
    return fail;
}

#else
static int check_csr_affine_large(void){return 0;}
static int check_csr_affine(void)
{
    LIS_CSR_AFFINE p=NULL;LIS_MATRIX A=NULL;
    return lis_csr_affine_create(0,NULL,NULL,1,&p,&A)!=LIS_ERR_NOT_IMPLEMENTED || p || A;
}
#endif

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static LIS_INT ruiz_fixture(int mode,LIS_MATRIX *A)
{
    const double vals[2][4]={{1e-12,0,0,1e12},{4e-8,1e-2,2e-2,3e4}};
    LIS_INT i,j,err;
    err=lis_matrix_create(LIS_COMM_WORLD,A);if(err)return err;
    err=lis_matrix_set_size(*A,0,2);if(err)return err;
    for(i=0;i<2;i++)for(j=0;j<2;j++)
    {
        if(!mode&&i!=j)continue;
        err=lis_matrix_set_value(LIS_INS_VALUE,i,j,vals[mode][2*i+j],*A);
        if(err)return err;
    }
    err=lis_matrix_set_type(*A,LIS_MATRIX_CSR);if(err)return err;
    return lis_matrix_assemble(*A);
}
static int check_ruiz(void)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL;
    LIS_RUIZ_REPORT report;
    LIS_SCALAR saved[4],rhs[2];
    LIS_UNSIGNED_INT sg,vg,sg1,vg1;
    LIS_INT mode,i,err;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define RUIZ_CHECK(e) do{if(!(e)){fprintf(stderr,"Ruiz line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    for(mode=0;mode<2;mode++)
    {
        RUIZ_CHECK(!ruiz_fixture(mode,&A));
        RUIZ_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
                   !lis_vector_duplicate(A,&truth));
        truth->value[0]=2;truth->value[1]=-3;
        RUIZ_CHECK(!lis_matvec(A,truth,b));
        for(i=0;i<A->nnz;i++)saved[i]=A->value[i];
        for(i=0;i<2;i++)rhs[i]=b->value[i];
        RUIZ_CHECK(!lis_matrix_get_generation(A,&sg,&vg));
        RUIZ_CHECK(!lis_vector_set_all(99,x));
        err=lis_solve_ruiz(A,b,x,!mode,80,0.01,1e-10,
            mode?"-i fgmres -p none -tol 1e-13 -maxiter 30 -restart 10":
                 "-i cg -p jacobi -tol 1e-13 -maxiter 30",&report);
        RUIZ_CHECK(!err && report.sweeps>0 && report.norm_ratio<=1.01 &&
                   report.physical_residual<=1e-10 && report.backward_error<=1e-10);
        RUIZ_CHECK(fabs((double)x->value[0]-2)<1e-6 && fabs((double)x->value[1]+3)<1e-8);
        RUIZ_CHECK(!lis_matrix_get_generation(A,&sg1,&vg1) && sg==sg1 && vg==vg1);
        for(i=0;i<A->nnz;i++)RUIZ_CHECK(A->value[i]==saved[i]);
        for(i=0;i<2;i++)RUIZ_CHECK(b->value[i]==rhs[i]);
        RUIZ_CHECK(!lis_vector_set_all(99,x));
        RUIZ_CHECK(lis_solve_ruiz(A,b,x,!mode,80,0.01,1e-10,
                  "-i fgmres -scale jacobi",&report)==LIS_ERR_NOT_IMPLEMENTED);
        RUIZ_CHECK(x->value[0]==99 && x->value[1]==99);
        if(mode)
        {
            RUIZ_CHECK(lis_solve_ruiz(A,b,x,0,80,0.01,1e-14,
                       "-i fgmres -p none -tol 1e-14 -maxiter 1 -restart 10",&report)!=LIS_SUCCESS);
            RUIZ_CHECK(x->value[0]==99 && x->value[1]==99);
        }
        lis_vector_destroy(truth);truth=NULL;
        lis_vector_destroy(x);x=NULL;
        lis_vector_destroy(b);b=NULL;
        lis_matrix_destroy(A);A=NULL;
    }
    /* Native GMRES and FGMRES can stop at MAXITER while the independent
     * physical certificate already meets a looser requested tolerance. */
    RUIZ_CHECK(!make_union_matrix(0,&A));
    RUIZ_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
               !lis_vector_duplicate(A,&truth));
    for(i=0;i<A->n;i++)truth->value[i]=i+1;
    RUIZ_CHECK(!lis_matvec(A,truth,b));
    for(mode=0;mode<2;mode++)
    {
        const char *opt=mode?"-i fgmres -p none -tol 1e-15 -maxiter 1 -restart 10":
                            "-i gmres -p none -tol 1e-15 -maxiter 1 -restart 10";
        RUIZ_CHECK(!lis_vector_set_all(99,x));
        RUIZ_CHECK(!lis_solve_ruiz(A,b,x,0,1,0.01,0.99,(char *)opt,&report));
        RUIZ_CHECK(report.solver_status==LIS_MAXITER && isfinite(report.physical_residual) &&
                   report.physical_residual<=0.99 && report.physical_residual>1e-15);
        RUIZ_CHECK(!lis_vector_set_all(99,x));
        RUIZ_CHECK(lis_solve_ruiz(A,b,x,0,1,0.01,1e-15,(char *)opt,&report)==LIS_MAXITER);
        RUIZ_CHECK(isfinite(report.physical_residual) && report.physical_residual>1e-15);
        for(i=0;i<A->n;i++)RUIZ_CHECK(x->value[i]==99);
    }
    puts("RUIZ_SCALING symmetric, general, physical certification and failure atomicity: PASS");
    fail=0;
done:
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return fail;
#undef RUIZ_CHECK
}
/* Range and validation boundaries, including a consistent singular system.
 * All rejected cases must leave the published approximation unchanged. */
static int check_ruiz_edges(void)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_SCALAR *saved_x=NULL;
    LIS_RUIZ_REPORT report;
    LIS_INT i,j,mode,err;
    int fail=1;
    const double vals[3][4]={{1e-100,1e-10,1e-10,1e100},
                             {1e300,1e-300,1e-300,1e300},
                             {2,0,0,0}};
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define EDGE_CHECK(e) do{if(!(e)){fprintf(stderr,"Ruiz edge line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    for(mode=0;mode<3;mode++)
    {
        EDGE_CHECK(!lis_matrix_create(LIS_COMM_WORLD,&A) && !lis_matrix_set_size(A,0,2));
        for(i=0;i<2;i++)for(j=0;j<2;j++)
            if(vals[mode][2*i+j]!=0)
                EDGE_CHECK(!lis_matrix_set_value(LIS_INS_VALUE,i,j,vals[mode][2*i+j],A));
        EDGE_CHECK(!lis_matrix_set_type(A,LIS_MATRIX_CSR) && !lis_matrix_assemble(A));
        EDGE_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x));
        b->value[0]=vals[mode][0]+vals[mode][1];
        b->value[1]=vals[mode][2]+vals[mode][3];
        EDGE_CHECK(!lis_vector_set_all(99,x));
        err=lis_solve_ruiz(A,b,x,1,80,0.01,1e-10,
                "-i fgmres -p none -tol 1e-13 -maxiter 30 -restart 10",&report);
        if(mode==1)
        {
            EDGE_CHECK(err==LIS_BREAKDOWN && x->value[0]==99 && x->value[1]==99);
            EDGE_CHECK(A->value[1]==1e-300);
        }
        else
        {
            EDGE_CHECK(!err && isfinite(report.physical_residual) && report.physical_residual<=1e-10);
            if(mode==2)EDGE_CHECK(fabs(x->value[0]-1)<1e-8);
        }
        EDGE_CHECK(!lis_vector_set_all(99,x));
        if(mode==2)
        {
            b->value[1]=1;
            EDGE_CHECK(lis_solve_ruiz(A,b,x,0,4,0.01,1e-12,
               "-i fgmres -p none -tol 1e-14 -maxiter 4 -restart 4",&report)!=LIS_SUCCESS);
            EDGE_CHECK(x->value[0]==99 && x->value[1]==99);
        }
        b->value[0]=INFINITY;
        EDGE_CHECK(lis_solve_ruiz(A,b,x,0,4,0.01,1e-10,NULL,&report)==LIS_ERR_ILL_ARG);
        b->value[0]=1;
        saved_x=x->value;
        x->value=b->value+1;
        err=lis_solve_ruiz(A,b,x,0,4,0.01,1e-10,NULL,&report);
        x->value=saved_x;saved_x=NULL;
        EDGE_CHECK(err==LIS_ERR_ILL_ARG);
        saved_x=x->value;x->value=(LIS_SCALAR *)A->ptr;
        err=lis_solve_ruiz(A,b,x,0,4,0.01,1e-10,NULL,&report);
        x->value=saved_x;saved_x=NULL;
        EDGE_CHECK(err==LIS_ERR_ILL_ARG && x->value[0]==99 && x->value[1]==99);
        lis_vector_destroy(x);x=NULL;
        lis_vector_destroy(b);b=NULL;
        lis_matrix_destroy(A);A=NULL;
    }
    puts("RUIZ_EDGE extreme scales, underflow, zero rows and alias rejection PASS");
    fail=0;
done:
    if(saved_x && x)x->value=saved_x;
    if(x)lis_vector_destroy(x);if(b)lis_vector_destroy(b);if(A)lis_matrix_destroy(A);
    return fail;
#undef EDGE_CHECK
}
#else
static int check_ruiz_edges(void){return 0;}
static int check_ruiz(void){return lis_solve_ruiz(NULL,NULL,NULL,0,1,0.1,1e-8,NULL,NULL)!=LIS_ERR_NOT_IMPLEMENTED;}
#endif

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
static int check_native_fallback(void)
{
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,truth=NULL,r=NULL;
    LIS_FALLBACK_REPORT report;
    LIS_FALLBACK_STAGE stages[3]={
        {"-i fgmres -p none -tol 1e-13 -restart 10",1},
        {"-i fgmres -p ilut -ilutp 1 -ilutp_full 1 -ilutp_threshold 0 -tol 1e-13 -restart 10",12},
        {"-i fgmres -p jacobi -tol 1e-13 -restart 10",20}
    };
    LIS_UNSIGNED_INT sg,vg,sg1,vg1;
    LIS_SCALAR saved[6],rhs[4];
    LIS_INT i,err,precision;
    LIS_SCALAR *storage;
    LIS_REAL rn,bn;
    int fail=1;
    if(sizeof(LIS_INT)!=4 || sizeof(LIS_SCALAR)!=8)return 0;
#define FB_CHECK(e) do{if(!(e)){fprintf(stderr,"native fallback line %d: %s\n",__LINE__,#e);goto done;}}while(0)
    FB_CHECK(!make_union_matrix(0,&A));
    FB_CHECK(!lis_vector_duplicate(A,&b) && !lis_vector_duplicate(A,&x) &&
             !lis_vector_duplicate(A,&truth) && !lis_vector_duplicate(A,&r));
    for(i=0;i<4;i++)truth->value[i]=i+1.0;
    FB_CHECK(!lis_matvec(A,truth,b));
    for(i=0;i<6;i++)saved[i]=A->value[i];
    for(i=0;i<4;i++)rhs[i]=b->value[i];
    FB_CHECK(!lis_matrix_get_generation(A,&sg,&vg));
    FB_CHECK(!lis_vector_set_all(99,x));
    /* Reject partially overlapping vector storage, matrix aliases and
     * nondefault precision before reserving any attempt. Restore fields
     * before assertions so even the failure path owns the correct storage. */
    storage=x->value;x->value=b->value+1;
    err=lis_solve_fallback(A,b,x,3,stages,13,1e-10,&report);
    x->value=storage;
    FB_CHECK(err==LIS_ERR_ILL_ARG && report.attempts==0);
    storage=x->value;x->value=(LIS_SCALAR *)A->index;
    err=lis_solve_fallback(A,b,x,3,stages,13,1e-10,&report);
    x->value=storage;
    FB_CHECK(err==LIS_ERR_ILL_ARG && report.attempts==0);
    storage=b->value;b->value=A->value;
    err=lis_solve_fallback(A,b,x,3,stages,13,1e-10,&report);
    b->value=storage;
    FB_CHECK(err==LIS_ERR_ILL_ARG && report.attempts==0);
    precision=x->precision;x->precision=LIS_PRECISION_QUAD;
    err=lis_solve_fallback(A,b,x,3,stages,13,1e-10,&report);
    x->precision=precision;
    FB_CHECK(err==LIS_ERR_ILL_ARG && report.attempts==0);
    precision=b->precision;b->precision=LIS_PRECISION_QUAD;
    err=lis_solve_fallback(A,b,x,3,stages,13,1e-10,&report);
    b->precision=precision;
    FB_CHECK(err==LIS_ERR_ILL_ARG && report.attempts==0);
    for(i=0;i<4;i++)FB_CHECK(x->value[i]==99 && b->value[i]==rhs[i]);
    for(i=0;i<6;i++)FB_CHECK(A->value[i]==saved[i]);
    FB_CHECK(!lis_solve_fallback(A,b,x,3,stages,13,1e-10,&report));
    FB_CHECK(report.attempts==2 && report.accepted_stage==1 && report.reserved_iterations==13);
    FB_CHECK(report.attempt[0].budget==1 && report.attempt[0].physical_residual>1e-10);
    FB_CHECK(report.attempt[1].budget==12 && report.attempt[1].physical_residual<=1e-10);
    FB_CHECK(!lis_matvec(A,x,r) && !lis_vector_axpy(-1,b,r) &&
             !lis_vector_nrm2(r,&rn) && !lis_vector_nrm2(b,&bn) && rn/bn<=1e-10);
    FB_CHECK(!lis_vector_set_all(99,x));
    FB_CHECK(lis_solve_fallback(A,b,x,3,stages,1,1e-10,&report)!=LIS_SUCCESS);
    FB_CHECK(report.attempts==1 && report.accepted_stage==-1 && report.reserved_iterations==1);
    for(i=0;i<4;i++)FB_CHECK(x->value[i]==99);
    /* Invalid later stage is rejected before any expensive attempt. */
    stages[2].options="-i fgmres -p jacobi -scale jacobi";
    FB_CHECK(lis_solve_fallback(A,b,x,3,stages,33,1e-10,&report)==LIS_ERR_NOT_IMPLEMENTED);
    FB_CHECK(report.attempts==0 && report.accepted_stage==-1);
    for(i=0;i<4;i++)FB_CHECK(x->value[i]==99);
    stages[2].options="-i fgmres -p jacobi -tol 1e-13";
    /* Test successful first stage and no unnecessary subsequent solve. */
    FB_CHECK(!lis_solve_fallback(A,b,x,2,stages+1,32,1e-10,&report));
    FB_CHECK(report.attempts==1 && report.accepted_stage==0 && report.reserved_iterations==12);
    FB_CHECK(!lis_matrix_get_generation(A,&sg1,&vg1) && sg==sg1 && vg==vg1);
    for(i=0;i<6;i++)FB_CHECK(A->value[i]==saved[i]);
    for(i=0;i<4;i++)FB_CHECK(b->value[i]==rhs[i]);
    {
        double in[4],out[4]={99,99,99,99},bad[4]={1,NAN,3,4};
        for(i=0;i<4;i++)in[i]=(double)rhs[i];
        FB_CHECK(lis_solve_fallback_real64(A,in,out,4,3,stages,1,1e-10,&report)!=LIS_SUCCESS);
        for(i=0;i<4;i++)FB_CHECK(out[i]==99);
        FB_CHECK(!lis_solve_fallback_real64(A,in,in,4,3,stages,13,1e-10,&report));
        FB_CHECK(report.accepted_stage==1 && report.attempts==2);
        for(i=0;i<4;i++)FB_CHECK(fabs(in[i]-(double)(i+1))<1e-8);
        FB_CHECK(lis_solve_fallback_real64(A,bad,out,4,3,stages,13,1e-10,&report)==LIS_ERR_ILL_ARG);
        for(i=0;i<4;i++)FB_CHECK(out[i]==99);
        FB_CHECK(lis_solve_fallback_real64(A,in,(double *)A->value,4,3,stages,13,1e-10,&report)==LIS_ERR_ILL_ARG);
        FB_CHECK(!lis_matrix_get_generation(A,&sg1,&vg1) && sg==sg1 && vg==vg1);
        for(i=0;i<6;i++)FB_CHECK(A->value[i]==saved[i]);
    }
    FB_CHECK(!lis_vector_set_all(0,b) && !lis_vector_set_all(99,x));
    FB_CHECK(!lis_solve_fallback(A,b,x,1,stages,1,1e-10,&report));
    FB_CHECK(report.attempts==1 && report.accepted_stage==0 && report.attempt[0].physical_residual==0);
    for(i=0;i<4;i++)FB_CHECK(x->value[i]==0 && b->value[i]==0);
    puts("FALLBACK_GUARDS vector overlap, precision and zero RHS PASS");
    puts("NATIVE_FALLBACK numerical retry, budget, early stop and physical certificate: PASS");
    fail=0;
done:
    if(r)lis_vector_destroy(r);
    if(truth)lis_vector_destroy(truth);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    return fail;
#undef FB_CHECK
}
#else
static int check_native_fallback(void)
{
    return lis_solve_fallback(NULL,NULL,NULL,0,NULL,1,1e-8,NULL)!=LIS_ERR_NOT_IMPLEMENTED;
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
	failed |= check_csr_affine();
	failed |= check_csr_affine_large();
	failed |= check_ruiz();
	failed |= check_ruiz_edges();
	failed |= check_native_fallback();
	lis_finalize();

	return failed ? 1 : 0;
}
