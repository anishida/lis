#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#elif defined(HAVE_CONFIG_WIN_H)
#include "lis_config_win.h"
#endif

#include <math.h>
#ifdef _COMPLEX
#include <complex.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "lislib.h"

#define TEST_N 8
#define MATCH_TOL ((LIS_REAL)1.0e-11)

/*
 * Internal MFAMG regression hook.
 * This is intentionally not part of the public LIS API.
 */
extern LIS_INT
lis_precon_mfamg_dense_coarse_solve_for_test(
    LIS_INT n,
    const LIS_SCALAR *matrix,
    const LIS_SCALAR *rhs,
    LIS_SCALAR *x,
    LIS_INT *nullity);

extern LIS_INT
lis_precon_mfamg_dense_coarse_correction_for_test(
    LIS_INT n,
    const LIS_SCALAR *matrix,
    const LIS_SCALAR *rhs,
    LIS_SCALAR *x);




LIS_INT
lis_precon_mfamg_build_serial_coarse_for_test(
    LIS_MATRIX A,
    LIS_INT nc,
    LIS_INT aggregate_count,
    LIS_INT *aggregate,
    LIS_INT *aggregate_rank,
    LIS_INT *aggregate_offset,
    LIS_INT *prolong_row_ptr,
    LIS_SCALAR *prolong,
    LIS_INT multivector,
    LIS_MATRIX *coarse_A);


static LIS_SCALAR
galerkin_product(
    LIS_SCALAR pi,
    LIS_SCALAR aij,
    LIS_SCALAR pj)
{
#ifdef _COMPLEX
    return conj(pi) * aij * pj;
#else
    return pi * aij * pj;
#endif
}


static LIS_REAL
scalar_abs(
    LIS_SCALAR value)
{
#ifdef _COMPLEX
    return (LIS_REAL)cabs(value);
#else
    return (LIS_REAL)fabs(value);
#endif
}


static int
scalar_matches(
    LIS_SCALAR a,
    LIS_SCALAR b)
{
    LIS_REAL diff;
    LIS_REAL scale;

    diff =
        scalar_abs(
            a-b);

    scale =
        (LIS_REAL)1.0
        +
        scalar_abs(a)
        +
        scalar_abs(b);

    return
        diff
        <=
        MATCH_TOL
        *
        scale;
}


static LIS_INT
create_test_csr(
    LIS_MATRIX *A)
{
    LIS_INT i;
    LIS_INT err;

    if(A==NULL)
        return LIS_ERR_ILL_ARG;

    *A = NULL;

    err =
        lis_matrix_create(
            LIS_COMM_WORLD,
            A);

    if(err)
        return err;

    err =
        lis_matrix_set_size(
            *A,
            0,
            TEST_N);

    if(err)
        goto fail;

    /*
     * Deliberately nonsymmetric sparse matrix.
     * The test is for P^H A P, not only for an SPD special case.
     */
    for(i=0;i<TEST_N;i++)
    {
        err =
            lis_matrix_set_value(
                LIS_INS_VALUE,
                i,
                i,
                (LIS_SCALAR)
                (
                    4.0
                    +
                    0.25*(double)i
                ),
                *A);

        if(err)
            goto fail;

        if(i+1<TEST_N)
        {
            err =
                lis_matrix_set_value(
                    LIS_INS_VALUE,
                    i,
                    i+1,
                    (LIS_SCALAR)
                    (
                        -1.0
                        -
                        0.05*(double)i
                    ),
                    *A);

            if(err)
                goto fail;
        }

        if(i>0)
        {
            err =
                lis_matrix_set_value(
                    LIS_INS_VALUE,
                    i,
                    i-1,
                    (LIS_SCALAR)
                    (
                        -0.55
                        -
                        0.03*(double)i
                    ),
                    *A);

            if(err)
                goto fail;
        }

        if(i+2<TEST_N && (i%2)==0)
        {
            err =
                lis_matrix_set_value(
                    LIS_INS_VALUE,
                    i,
                    i+2,
                    (LIS_SCALAR)
                    (
                        0.15
                        +
                        0.02*(double)i
                    ),
                    *A);

            if(err)
                goto fail;
        }
    }

    err =
        lis_matrix_assemble(
            *A);

    if(err)
        goto fail;

    if(
        (*A)->nprocs!=1
        ||
        (*A)->matrix_type!=LIS_MATRIX_CSR
        ||
        (*A)->n!=TEST_N
        ||
        (*A)->gn!=TEST_N)
    {
        err =
            LIS_ERR_ILL_ARG;

        goto fail;
    }

    return LIS_SUCCESS;

fail:

    if(*A)
    {
        lis_matrix_destroy(
            *A);

        *A = NULL;
    }

    return err;
}


static LIS_INT
build_reference(
    LIS_MATRIX A,
    LIS_INT nc,
    LIS_INT aggregate_count,
    const LIS_INT *aggregate,
    const LIS_INT *aggregate_rank,
    const LIS_INT *aggregate_offset,
    const LIS_INT *prolong_row_ptr,
    const LIS_SCALAR *prolong,
    LIS_INT multivector,
    LIS_SCALAR *dense)
{
    LIS_INT i;
    LIS_INT p;
    LIS_INT j;
    LIS_INT ai;
    LIS_INT aj;
    LIS_INT qi;
    LIS_INT qj;
    LIS_INT ri;
    LIS_INT rj;
    LIS_INT ci;
    LIS_INT cj;
    LIS_INT row_i;
    LIS_INT row_j;

    LIS_SCALAR pi;
    LIS_SCALAR pj;

    if(
        A==NULL
        ||
        dense==NULL
        ||
        aggregate==NULL
        ||
        prolong==NULL
        ||
        nc<=0
        ||
        A->nprocs!=1
        ||
        A->matrix_type!=LIS_MATRIX_CSR
        ||
        A->n<=0)
    {
        return LIS_ERR_ILL_ARG;
    }

    if(
        multivector
        &&
        (
            aggregate_count<=0
            ||
            aggregate_rank==NULL
            ||
            aggregate_offset==NULL
            ||
            prolong_row_ptr==NULL
        ))
    {
        return LIS_ERR_ILL_ARG;
    }

    memset(
        dense,
        0,
        (size_t)nc
        *
        (size_t)nc
        *
        sizeof(LIS_SCALAR));

    for(i=0;i<A->n;i++)
    {
        ai =
            aggregate[i];

        if(
            ai<0
            ||
            (
                multivector
                ?
                ai>=aggregate_count
                :
                ai>=nc
            ))
        {
            return LIS_ERR_ILL_ARG;
        }

        if(multivector)
        {
            ri =
                aggregate_rank[ai];

            row_i =
                prolong_row_ptr[i];

            if(
                ri<0
                ||
                row_i<0
                ||
                prolong_row_ptr[i+1]-row_i!=ri)
            {
                return LIS_ERR_ILL_ARG;
            }
        }
        else
        {
            ri = 1;
            row_i = i;
        }

        for(
            p=A->ptr[i];
            p<A->ptr[i+1];
            p++)
        {
            j =
                A->index[p];

            if(j<0 || j>=A->n)
                return LIS_ERR_ILL_ARG;

            aj =
                aggregate[j];

            if(
                aj<0
                ||
                (
                    multivector
                    ?
                    aj>=aggregate_count
                    :
                    aj>=nc
                ))
            {
                return LIS_ERR_ILL_ARG;
            }

            if(multivector)
            {
                rj =
                    aggregate_rank[aj];

                row_j =
                    prolong_row_ptr[j];

                if(
                    rj<0
                    ||
                    row_j<0
                    ||
                    prolong_row_ptr[j+1]-row_j!=rj)
                {
                    return LIS_ERR_ILL_ARG;
                }
            }
            else
            {
                rj = 1;
                row_j = j;
            }

            for(qi=0;qi<ri;qi++)
            {
                if(multivector)
                {
                    ci =
                        aggregate_offset[ai]
                        +
                        qi;

                    pi =
                        prolong[
                            row_i
                            +
                            qi];
                }
                else
                {
                    ci = ai;
                    pi = prolong[i];
                }

                if(ci<0 || ci>=nc)
                    return LIS_ERR_ILL_ARG;

                for(qj=0;qj<rj;qj++)
                {
                    if(multivector)
                    {
                        cj =
                            aggregate_offset[aj]
                            +
                            qj;

                        pj =
                            prolong[
                                row_j
                                +
                                qj];
                    }
                    else
                    {
                        cj = aj;
                        pj = prolong[j];
                    }

                    if(cj<0 || cj>=nc)
                        return LIS_ERR_ILL_ARG;

                    dense[
                        (size_t)ci
                        *
                        (size_t)nc
                        +
                        (size_t)cj]
                        +=
                        galerkin_product(
                            pi,
                            A->value[p],
                            pj);
                }
            }
        }
    }

    return LIS_SUCCESS;
}


static int
compare_coarse_matrix(
    const char *name,
    LIS_MATRIX A,
    LIS_INT nc,
    const LIS_SCALAR *reference)
{
    LIS_INT i;
    LIS_INT j;
    LIS_INT p;
    LIS_INT expected_nnz;
    LIS_INT actual_nnz;
    LIS_INT previous_col;

    unsigned char *seen;

    int failed;

    if(
        name==NULL
        ||
        A==NULL
        ||
        reference==NULL
        ||
        nc<=0)
    {
        return 1;
    }

    if(
        A->matrix_type!=LIS_MATRIX_CSR
        ||
        A->nprocs!=1
        ||
        A->n!=nc
        ||
        A->gn!=nc
        ||
        A->ptr==NULL
        ||
        A->index==NULL
        ||
        A->value==NULL)
    {
        fprintf(
            stderr,
            "%s: invalid coarse CSR layout\n",
            name);

        return 1;
    }

    seen =
        (unsigned char *)calloc(
            (size_t)nc*(size_t)nc,
            sizeof(unsigned char));

    if(seen==NULL)
    {
        fprintf(
            stderr,
            "%s: comparison allocation failed\n",
            name);

        return 1;
    }

    failed = 0;
    expected_nnz = 0;

    for(i=0;i<nc;i++)
    {
        for(j=0;j<nc;j++)
        {
            if(
                reference[
                    (size_t)i
                    *
                    (size_t)nc
                    +
                    (size_t)j]
                !=
                (LIS_SCALAR)0.0)
            {
                expected_nnz++;
            }
        }
    }

    actual_nnz =
        A->ptr[nc];

    if(actual_nnz!=expected_nnz)
    {
        fprintf(
            stderr,
            "%s: nnz mismatch: got=%d expected=%d\n",
            name,
            (int)actual_nnz,
            (int)expected_nnz);

        failed = 1;
    }

    for(i=0;i<nc;i++)
    {
        previous_col = -1;

        if(
            A->ptr[i]<0
            ||
            A->ptr[i+1]<A->ptr[i]
            ||
            A->ptr[i+1]>actual_nnz)
        {
            fprintf(
                stderr,
                "%s: invalid CSR row pointer at row %d\n",
                name,
                (int)i);

            failed = 1;
            continue;
        }

        for(
            p=A->ptr[i];
            p<A->ptr[i+1];
            p++)
        {
            j =
                A->index[p];

            if(j<0 || j>=nc)
            {
                fprintf(
                    stderr,
                    "%s: invalid column %d at row %d\n",
                    name,
                    (int)j,
                    (int)i);

                failed = 1;
                continue;
            }

            if(j<=previous_col)
            {
                fprintf(
                    stderr,
                    "%s: coarse CSR columns are not strictly increasing at row %d\n",
                    name,
                    (int)i);

                failed = 1;
            }

            previous_col = j;

            if(
                reference[
                    (size_t)i
                    *
                    (size_t)nc
                    +
                    (size_t)j]
                ==
                (LIS_SCALAR)0.0)
            {
                fprintf(
                    stderr,
                    "%s: unexpected explicit zero/non-reference entry at (%d,%d)\n",
                    name,
                    (int)i,
                    (int)j);

                failed = 1;
            }
            else if(
                !scalar_matches(
                    A->value[p],
                    reference[
                        (size_t)i
                        *
                        (size_t)nc
                        +
                        (size_t)j]))
            {
                fprintf(
                    stderr,
                    "%s: value mismatch at (%d,%d): diff=%e\n",
                    name,
                    (int)i,
                    (int)j,
                    (double)scalar_abs(
                        A->value[p]
                        -
                        reference[
                            (size_t)i
                            *
                            (size_t)nc
                            +
                            (size_t)j]));

                failed = 1;
            }

            seen[
                (size_t)i
                *
                (size_t)nc
                +
                (size_t)j]
                = 1;
        }
    }

    for(i=0;i<nc;i++)
    {
        for(j=0;j<nc;j++)
        {
            if(
                reference[
                    (size_t)i
                    *
                    (size_t)nc
                    +
                    (size_t)j]
                !=
                (LIS_SCALAR)0.0
                &&
                !seen[
                    (size_t)i
                    *
                    (size_t)nc
                    +
                    (size_t)j])
            {
                fprintf(
                    stderr,
                    "%s: missing coarse entry at (%d,%d)\n",
                    name,
                    (int)i,
                    (int)j);

                failed = 1;
            }
        }
    }

    free(
        seen);

    return failed;
}


static int
check_scalar_galerkin(
    LIS_MATRIX A)
{
    LIS_MATRIX Ac;

    LIS_INT aggregate[TEST_N] =
    {
        0,0,
        1,1,
        2,2,
        3,3
    };

    LIS_SCALAR prolong[TEST_N] =
    {
        (LIS_SCALAR)1.00,
        (LIS_SCALAR)0.75,
        (LIS_SCALAR)1.10,
        (LIS_SCALAR)0.90,
        (LIS_SCALAR)0.80,
        (LIS_SCALAR)1.20,
        (LIS_SCALAR)0.95,
        (LIS_SCALAR)1.05
    };

    LIS_SCALAR reference[4*4];

    LIS_INT err;

    int failed;

    Ac = NULL;
    failed = 0;

    err =
        build_reference(
            A,
            4,
            4,
            aggregate,
            NULL,
            NULL,
            NULL,
            prolong,
            LIS_FALSE,
            reference);

    if(err)
    {
        fprintf(
            stderr,
            "scalar reference build failed rc=%d\n",
            (int)err);

        return 1;
    }

    err =
        lis_precon_mfamg_build_serial_coarse_for_test(
            A,
            4,
            4,
            aggregate,
            NULL,
            NULL,
            NULL,
            prolong,
            LIS_FALSE,
            &Ac);

    if(err || Ac==NULL)
    {
        fprintf(
            stderr,
            "scalar sparse Galerkin build failed rc=%d\n",
            (int)err);

        failed = 1;
        goto cleanup;
    }

    failed =
        compare_coarse_matrix(
            "scalar Galerkin",
            Ac,
            4,
            reference);

cleanup:

    if(Ac)
    {
        lis_matrix_destroy(
            Ac);
    }

    if(!failed)
    {
        printf(
            "MFAMG SPARSE GALERKIN SCALAR TEST PASSED\n");
    }

    return failed;
}


static LIS_INT
build_multivector_prolongation(
    const LIS_INT *aggregate,
    const LIS_INT *aggregate_rank,
    LIS_INT *row_ptr,
    LIS_SCALAR *prolong,
    LIS_INT capacity,
    LIS_INT *used)
{
    LIS_INT i;
    LIS_INT q;
    LIS_INT a;
    LIS_INT rank;
    LIS_INT pos;

    if(
        aggregate==NULL
        ||
        aggregate_rank==NULL
        ||
        row_ptr==NULL
        ||
        prolong==NULL
        ||
        used==NULL
        ||
        capacity<=0)
    {
        return LIS_ERR_ILL_ARG;
    }

    pos = 0;
    row_ptr[0] = 0;

    for(i=0;i<TEST_N;i++)
    {
        a =
            aggregate[i];

        if(a<0 || a>=4)
            return LIS_ERR_ILL_ARG;

        rank =
            aggregate_rank[a];

        if(rank<0)
            return LIS_ERR_ILL_ARG;

        if(pos>capacity-rank)
            return LIS_OUT_OF_MEMORY;

        for(q=0;q<rank;q++)
        {
            prolong[pos++] =
                (LIS_SCALAR)
                (
                    0.30
                    +
                    0.07*(double)(i+1)
                    +
                    0.11*(double)(q+1)
                );
        }

        row_ptr[i+1] =
            pos;
    }

    *used =
        pos;

    return LIS_SUCCESS;
}


static int
check_multivector_galerkin(
    LIS_MATRIX A)
{
    LIS_MATRIX Ac;

    LIS_INT aggregate[TEST_N] =
    {
        0,0,
        1,1,
        2,2,
        3,3
    };

    LIS_INT aggregate_rank[4] =
    {
        1,
        2,
        3,
        2
    };

    LIS_INT aggregate_offset[5] =
    {
        0,
        1,
        3,
        6,
        8
    };

    LIS_INT row_ptr[TEST_N+1];

    LIS_SCALAR prolong[32];
    LIS_SCALAR reference[8*8];

    LIS_INT used;
    LIS_INT err;

    int failed;

    Ac = NULL;
    used = 0;
    failed = 0;

    err =
        build_multivector_prolongation(
            aggregate,
            aggregate_rank,
            row_ptr,
            prolong,
            32,
            &used);

    if(err)
    {
        fprintf(
            stderr,
            "multivector prolongation setup failed rc=%d\n",
            (int)err);

        return 1;
    }

    if(used<=0)
    {
        fprintf(
            stderr,
            "multivector prolongation setup produced no entries\n");

        return 1;
    }

    err =
        build_reference(
            A,
            8,
            4,
            aggregate,
            aggregate_rank,
            aggregate_offset,
            row_ptr,
            prolong,
            LIS_TRUE,
            reference);

    if(err)
    {
        fprintf(
            stderr,
            "multivector reference build failed rc=%d\n",
            (int)err);

        return 1;
    }

    err =
        lis_precon_mfamg_build_serial_coarse_for_test(
            A,
            8,
            4,
            aggregate,
            aggregate_rank,
            aggregate_offset,
            row_ptr,
            prolong,
            LIS_TRUE,
            &Ac);

    if(err || Ac==NULL)
    {
        fprintf(
            stderr,
            "multivector sparse Galerkin build failed rc=%d\n",
            (int)err);

        failed = 1;
        goto cleanup;
    }

    failed =
        compare_coarse_matrix(
            "multivector Galerkin",
            Ac,
            8,
            reference);

cleanup:

    if(Ac)
    {
        lis_matrix_destroy(
            Ac);
    }

    if(!failed)
    {
        printf(
            "MFAMG SPARSE GALERKIN MULTIVECTOR TEST PASSED\n");
    }

    return failed;
}


static int
check_zero_rank_multivector_galerkin(
    LIS_MATRIX A)
{
    LIS_MATRIX Ac;

    LIS_INT aggregate[TEST_N] =
    {
        0,0,
        1,1,
        2,2,
        3,3
    };

    LIS_INT aggregate_rank[4] =
    {
        1,
        2,
        0,
        2
    };

    LIS_INT aggregate_offset[5] =
    {
        0,
        1,
        3,
        3,
        5
    };

    LIS_INT row_ptr[TEST_N+1];
    LIS_SCALAR prolong[24];
    LIS_SCALAR reference[5*5];

    LIS_INT used;
    LIS_INT err;
    int failed;

    Ac = NULL;
    used = 0;
    failed = 0;

    err =
        build_multivector_prolongation(
            aggregate,
            aggregate_rank,
            row_ptr,
            prolong,
            24,
            &used);

    if(err)
    {
        fprintf(stderr,"zero-rank prolongation setup failed rc=%d\n",(int)err);
        return 1;
    }

    err =
        build_reference(
            A,5,4,aggregate,aggregate_rank,aggregate_offset,row_ptr,
            prolong,LIS_TRUE,reference);

    if(err)
    {
        fprintf(stderr,"zero-rank reference build failed rc=%d\n",(int)err);
        return 1;
    }

    err =
        lis_precon_mfamg_build_serial_coarse_for_test(
            A,5,4,aggregate,aggregate_rank,aggregate_offset,row_ptr,
            prolong,LIS_TRUE,&Ac);

    if(err || Ac==NULL)
    {
        fprintf(stderr,"zero-rank sparse Galerkin build failed rc=%d\n",(int)err);
        failed = 1;
        goto cleanup;
    }

    failed =
        compare_coarse_matrix(
            "zero-rank multivector Galerkin",Ac,5,reference);

cleanup:

    if(Ac)
        lis_matrix_destroy(Ac);

    if(!failed)
        printf("MFAMG SPARSE GALERKIN ZERO-RANK TEST PASSED\n");

    return failed;
}


static int
check_invalid_multivector_metadata(
    LIS_MATRIX A)
{
    LIS_MATRIX Ac;

    LIS_INT aggregate[TEST_N] =
    {
        0,0,
        1,1,
        2,2,
        3,3
    };

    LIS_INT aggregate_rank[4] =
    {
        1,
        2,
        3,
        2
    };

    /*
     * Deliberately inconsistent:
     * offset[2]-offset[1] == 3, but rank[1] == 2.
     */
    LIS_INT aggregate_offset[5] =
    {
        0,
        1,
        4,
        7,
        9
    };

    LIS_INT row_ptr[TEST_N+1];
    LIS_SCALAR prolong[32];

    LIS_INT used;
    LIS_INT err;

    Ac = NULL;
    used = 0;

    err =
        build_multivector_prolongation(
            aggregate,
            aggregate_rank,
            row_ptr,
            prolong,
            32,
            &used);

    if(err)
    {
        fprintf(
            stderr,
            "invalid metadata test setup failed rc=%d\n",
            (int)err);

        return 1;
    }

    err =
        lis_precon_mfamg_build_serial_coarse_for_test(
            A,
            9,
            4,
            aggregate,
            aggregate_rank,
            aggregate_offset,
            row_ptr,
            prolong,
            LIS_TRUE,
            &Ac);

    if(Ac)
    {
        lis_matrix_destroy(
            Ac);

        Ac = NULL;
    }

    if(err==LIS_SUCCESS)
    {
        fprintf(
            stderr,
            "invalid multivector metadata was accepted\n");

        return 1;
    }

    printf(
        "MFAMG SPARSE GALERKIN INVALID METADATA TEST PASSED\n");

    return 0;
}


static LIS_REAL
dense_max_relative_residual(
    LIS_INT n,
    const LIS_SCALAR *matrix,
    const LIS_SCALAR *rhs,
    const LIS_SCALAR *x)
{
    LIS_INT i;
    LIS_INT j;

    LIS_REAL maximum;
    LIS_REAL scale;
    LIS_REAL value;

    LIS_SCALAR ax;


    maximum =
        0.0;

    scale =
        0.0;


    for(i=0;i<n;i++)
    {
        ax =
            0.0;

        for(j=0;j<n;j++)
        {
            ax +=
                matrix[i*n+j]
                *
                x[j];
        }

        value =
            fabs(
                rhs[i]
                -
                ax);

        if(value>maximum)
            maximum = value;

        value =
            fabs(
                rhs[i]);

        if(value>scale)
            scale = value;
    }


    if(scale==0.0)
        return maximum;


    return
        maximum
        /
        scale;
}



static int
check_dense_coarse_pivot_robustness(void)
{
    LIS_INT err;
    LIS_INT nullity;

    LIS_REAL relres;

    LIS_SCALAR x[3];

    LIS_SCALAR full_A[4] =
    {
        4.0, 1.0,
        1.0, 3.0
    };

    LIS_SCALAR full_b[2] =
    {
        1.0,
        2.0
    };

    LIS_SCALAR singular_A[4] =
    {
        1.0, 1.0,
        2.0, 2.0
    };

    LIS_SCALAR singular_b[2] =
    {
        3.0,
        6.0
    };

    LIS_SCALAR incompatible_b[2] =
    {
        3.0,
        7.0
    };

    LIS_SCALAR near_A[4] =
    {
        1.0, 1.0,
        1.0, 1.0 + 1.0e-14
    };

    LIS_SCALAR near_b[2] =
    {
        2.0,
        2.0
    };

    LIS_SCALAR resolved_A[4] =
    {
        1.0, 1.0,
        1.0, 1.0 + 1.0e-8
    };

    LIS_SCALAR resolved_b[2] =
    {
        2.0,
        2.0 + 1.0e-8
    };

    LIS_SCALAR pivot_A[9] =
    {
        0.0, 1.0, 1.0,
        2.0, 1.0, 3.0,
        4.0, 2.0, 6.0
    };

    LIS_SCALAR pivot_b[3] =
    {
        2.0,
        4.0,
        8.0
    };

    /*
     * Rank-one system whose first variable is free while the
     * first row still carries an independent later-column
     * equation.  A rank-revealing singular solve must retain
     * that equation instead of consuming the row as a null
     * pivot.
     */
    LIS_SCALAR deferred_A[4] =
    {
        0.0, 1.0,
        0.0, 0.0
    };

    LIS_SCALAR deferred_b[2] =
    {
        2.0,
        0.0
    };


    LIS_SCALAR scaled_A[4];
    LIS_SCALAR scaled_b[2];

    LIS_REAL scales[2] =
    {
        1.0e-100,
        1.0e100
    };

    LIS_INT s;
    LIS_INT i;


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            2,
            full_A,
            full_b,
            x,
            &nullity);

    relres =
        dense_max_relative_residual(
            2,
            full_A,
            full_b,
            x);

    printf(
        "COARSE_PIVOT_FULL rc=%d nullity=%d relres=%.12e\n",
        (int)err,
        (int)nullity,
        (double)relres);

    if(
        err!=LIS_SUCCESS
        ||
        nullity!=0
        ||
        relres>1.0e-12)
    {
        return 1;
    }


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            2,
            singular_A,
            singular_b,
            x,
            &nullity);

    relres =
        dense_max_relative_residual(
            2,
            singular_A,
            singular_b,
            x);

    printf(
        "COARSE_PIVOT_EXACT rc=%d nullity=%d relres=%.12e\n",
        (int)err,
        (int)nullity,
        (double)relres);

    if(
        err!=LIS_SUCCESS
        ||
        nullity!=1
        ||
        relres>1.0e-12)
    {
        return 1;
    }


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            2,
            singular_A,
            incompatible_b,
            x,
            &nullity);

    printf(
        "COARSE_PIVOT_INCOMPATIBLE rc=%d expected=%d nullity=%d\n",
        (int)err,
        (int)LIS_BREAKDOWN,
        (int)nullity);

    if(
        err!=LIS_BREAKDOWN
        ||
        nullity!=1)
    {
        return 1;
    }


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            2,
            near_A,
            near_b,
            x,
            &nullity);

    relres =
        dense_max_relative_residual(
            2,
            near_A,
            near_b,
            x);

    printf(
        "COARSE_PIVOT_NEAR rc=%d nullity=%d relres=%.12e\n",
        (int)err,
        (int)nullity,
        (double)relres);

    if(
        err!=LIS_SUCCESS
        ||
        nullity!=1
        ||
        relres>1.0e-12)
    {
        return 1;
    }


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            2,
            resolved_A,
            resolved_b,
            x,
            &nullity);

    relres =
        dense_max_relative_residual(
            2,
            resolved_A,
            resolved_b,
            x);

    printf(
        "COARSE_PIVOT_RESOLVED rc=%d nullity=%d relres=%.12e\n",
        (int)err,
        (int)nullity,
        (double)relres);

    if(
        err!=LIS_SUCCESS
        ||
        nullity!=0
        ||
        relres>1.0e-10)
    {
        return 1;
    }


    for(s=0;s<2;s++)
    {
        for(i=0;i<4;i++)
        {
            scaled_A[i] =
                scales[s]
                *
                near_A[i];
        }

        for(i=0;i<2;i++)
        {
            scaled_b[i] =
                scales[s]
                *
                near_b[i];
        }


        memset(
            x,
            0,
            sizeof(x));

        nullity =
            -1;

        err =
            lis_precon_mfamg_dense_coarse_solve_for_test(
                2,
                scaled_A,
                scaled_b,
                x,
                &nullity);

        relres =
            dense_max_relative_residual(
                2,
                scaled_A,
                scaled_b,
                x);

        printf(
            "COARSE_PIVOT_SCALE scale=%.1e rc=%d nullity=%d relres=%.12e\n",
            (double)scales[s],
            (int)err,
            (int)nullity,
            (double)relres);

        if(
            err!=LIS_SUCCESS
            ||
            nullity!=1
            ||
            relres>1.0e-12)
        {
            return 1;
        }
    }


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            3,
            pivot_A,
            pivot_b,
            x,
            &nullity);

    relres =
        dense_max_relative_residual(
            3,
            pivot_A,
            pivot_b,
            x);

    printf(
        "COARSE_PIVOT_PERMUTED rc=%d nullity=%d relres=%.12e\n",
        (int)err,
        (int)nullity,
        (double)relres);

    if(
        err!=LIS_SUCCESS
        ||
        nullity!=1
        ||
        relres>1.0e-12)
    {
        return 1;
    }


    memset(
        x,
        0,
        sizeof(x));

    nullity =
        -1;

    err =
        lis_precon_mfamg_dense_coarse_solve_for_test(
            2,
            deferred_A,
            deferred_b,
            x,
            &nullity);

    relres =
        dense_max_relative_residual(
            2,
            deferred_A,
            deferred_b,
            x);

    printf(
        "COARSE_PIVOT_DEFERRED rc=%d nullity=%d relres=%.12e x=%.12e,%.12e\n",
        (int)err,
        (int)nullity,
        (double)relres,
        (double)x[0],
        (double)x[1]);

    if(
        err!=LIS_SUCCESS
        ||
        nullity!=1
        ||
        relres>1.0e-12)
    {
        return 1;
    }


    printf(
        "MFAMG COARSE PIVOT ROBUSTNESS TEST PASSED\n");


    return 0;
}



static int
check_exact_cancellation(void)
{
    LIS_MATRIX A;
    LIS_MATRIX Ac;
    LIS_INT aggregate[2] = {0,0};
    LIS_SCALAR prolong[2] = {(LIS_SCALAR)1.0,(LIS_SCALAR)-1.0};
    LIS_SCALAR reference[1];
    LIS_INT i;
    LIS_INT j;
    LIS_INT err;
    int failed;

    A = NULL;
    Ac = NULL;
    err = LIS_SUCCESS;
    failed = 0;

    err = lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto cleanup;
    err = lis_matrix_set_size(A,0,2);
    if(err) goto cleanup;

    for(i=0;i<2;i++)
    {
        for(j=0;j<2;j++)
        {
            err = lis_matrix_set_value(
                LIS_INS_VALUE,i,j,(LIS_SCALAR)1.0,A);
            if(err) goto cleanup;
        }
    }

    err = lis_matrix_assemble(A);
    if(err) goto cleanup;

    err = build_reference(
        A,1,1,aggregate,NULL,NULL,NULL,prolong,LIS_FALSE,reference);
    if(err) goto cleanup;

    if(reference[0]!=(LIS_SCALAR)0.0)
    {
        fprintf(stderr,"cancellation reference is not exactly zero\n");
        failed = 1;
        goto cleanup;
    }

    err = lis_precon_mfamg_build_serial_coarse_for_test(
        A,1,1,aggregate,NULL,NULL,NULL,prolong,LIS_FALSE,&Ac);

    /*
     * Preserve the previous dense MFAMG behavior: if exact
     * cancellation removes every coarse entry, construction
     * reports LIS_BREAKDOWN rather than creating an empty CSR.
     */
    if(err!=LIS_BREAKDOWN || Ac!=NULL)
    {
        fprintf(
            stderr,
            "exact cancellation expected LIS_BREAKDOWN, got rc=%d Ac=%p\n",
            (int)err,
            (void *)Ac);

        failed = 1;
        goto cleanup;
    }

    /*
     * LIS_BREAKDOWN is the expected result for this regression.
     * Clear it so the common cleanup path reports success.
     */
    err = LIS_SUCCESS;

cleanup:

    if(Ac) lis_matrix_destroy(Ac);
    if(A) lis_matrix_destroy(A);

    if(err && !failed)
    {
        fprintf(stderr,"cancellation test failed rc=%d\n",(int)err);
        failed = 1;
    }

    if(!failed)
        printf("MFAMG SPARSE GALERKIN CANCELLATION TEST PASSED\n");

    return failed;
}


static int
check_relaxed_singular_coarse_correction(void)
{
    LIS_SCALAR matrix[4] =
    {
        (LIS_SCALAR)1.0,
        (LIS_SCALAR)1.0,
        (LIS_SCALAR)1.0,
        (LIS_SCALAR)1.0
    };

    LIS_SCALAR rhs[2] =
    {
        (LIS_SCALAR)1.0,
        (LIS_SCALAR)0.0
    };

    LIS_SCALAR x[2] =
    {
        (LIS_SCALAR)0.0,
        (LIS_SCALAR)0.0
    };

    LIS_SCALAR retained;

    LIS_REAL retained_error;
    LIS_REAL incompatible_residual;
    LIS_REAL x0_mag;
    LIS_REAL x1_mag;

    LIS_INT err;


    err =
        lis_precon_mfamg_dense_coarse_correction_for_test(
            2,
            matrix,
            rhs,
            x);


    retained =
        x[0]
        +
        x[1];

    retained_error =
        scalar_abs(
            retained
            -
            (LIS_SCALAR)1.0);

    incompatible_residual =
        scalar_abs(
            retained
            -
            rhs[1]);

    x0_mag =
        scalar_abs(
            x[0]);

    x1_mag =
        scalar_abs(
            x[1]);


    printf(
        "COARSE_VCYCLE_RELAXED rc=%d retained_error=%.12e incompatible_residual=%.12e xmag=%.12e,%.12e\n",
        (int)err,
        (double)retained_error,
        (double)incompatible_residual,
        (double)x0_mag,
        (double)x1_mag);


    if(
        err!=LIS_SUCCESS
        ||
        retained_error>1.0e-12
        ||
        incompatible_residual<5.0e-1
        ||
        x0_mag!=x0_mag
        ||
        x1_mag!=x1_mag
        ||
        x0_mag>LIS_SCALAR_MAX
        ||
        x1_mag>LIS_SCALAR_MAX)
    {
        return 1;
    }


    printf(
        "MFAMG RELAXED SINGULAR COARSE CORRECTION TEST PASSED\n");


    return 0;
}



/* An exact arrowhead terminal correction must reproduce a manufactured
 * solution, including nonsymmetric core/leaf couplings.  This also
 * exercises an exact isolated 2x2 leaf block.
 */
extern LIS_INT
lis_precon_mfamg_star_schur_for_test(
    LIS_MATRIX A,
    const LIS_INT *aggregate,
    LIS_INT nag,
    LIS_INT core_limit,
    LIS_VECTOR b,
    LIS_VECTOR x,
    LIS_INT *used,
    LIS_INT *core_size);

static int
check_star_schur_terminal(void)
{
#ifndef _COMPLEX
    enum { STAR_N = 40 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL,ax=NULL;
    LIS_INT aggregate[STAR_N];
    LIS_INT i,j,err,used,core_size;
    LIS_REAL maxerr=0.0,errval;
    int failed=0;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,STAR_N);
    if(err) goto fail;
    for(i=0;i<STAR_N;i++)
    {
        aggregate[i]=(i<4) ? 0 : i-3;
        err=lis_matrix_set_value(LIS_INS_VALUE,i,i,
                                  (LIS_SCALAR)(i<4 ? 30.0 : 2.5+0.01*i),A);
        if(err) goto fail;
        if(i<4)
        {
            for(j=0;j<4;j++)
            {
                if(i==j) continue;
                err=lis_matrix_set_value(LIS_INS_VALUE,i,j,
                                         (LIS_SCALAR)-0.2,A);
                if(err) goto fail;
            }
        }
        else
        {
            j=i%4;
            err=lis_matrix_set_value(LIS_INS_VALUE,i,j,
                                     (LIS_SCALAR)-0.10,A);
            if(err) goto fail;
            err=lis_matrix_set_value(LIS_INS_VALUE,j,i,
                                     (LIS_SCALAR)-0.12,A);
            if(err) goto fail;
        }
    }
    /* One off-core edge: the detector must promote at least one end. */
    err=lis_matrix_set_value(LIS_INS_VALUE,4,5,(LIS_SCALAR)-0.01,A);
    if(err) goto fail;
    err=lis_matrix_set_value(LIS_INS_VALUE,5,4,(LIS_SCALAR)-0.02,A);
    if(err) goto fail;
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&exact);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&ax);
    if(err) goto fail;
    for(i=0;i<STAR_N;i++)
        exact->value[i]=(LIS_SCALAR)(1.0+0.001*i);
    err=lis_matvec(A,exact,b);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)0,x);
    if(err) goto fail;

    used=-1; core_size=-1;
    err=lis_precon_mfamg_star_schur_for_test(
        A,aggregate,STAR_N-3,3,b,x,&used,&core_size);
    if(err || used!=LIS_FALSE || core_size!=0)
    {
        fprintf(stderr,"star-Schur should refuse an undersized core limit\n");
        failed=1; goto cleanup;
    }

#ifdef LIS_TEST_OOM
    /*
     * Exercise every allocation-failure point in the real Schur setup.
     * The public test hook owns and releases its temporary solver.
     * The second iteration after the last injected failure must succeed.
     */
    {
        size_t base_live=lis_test_oom_live();
        size_t fail_at,allocation_calls;
        int completed=0;
        for(fail_at=1;fail_at<=64;fail_at++)
        {
            used=-1; core_size=-1;
            lis_test_oom_begin(fail_at);
            err=lis_precon_mfamg_star_schur_for_test(
                A,aggregate,STAR_N-3,8,b,x,&used,&core_size);
            allocation_calls=lis_test_oom_calls();
            lis_test_oom_end();
            if(lis_test_oom_live()!=base_live)
            {
                fprintf(stderr,
                    "star-Schur leaked memory at OOM allocation %u\n",
                    (unsigned)fail_at);
                failed=1; goto cleanup;
            }
            if(allocation_calls<fail_at)
            {
                if(err!=LIS_SUCCESS || used!=LIS_TRUE ||
                   core_size!=4)
                {
                    fprintf(stderr,
                        "star-Schur OOM completed with invalid result\n");
                    failed=1; goto cleanup;
                }
                completed=1;
                break;
            }
            if(err!=LIS_OUT_OF_MEMORY || used!=LIS_FALSE ||
               core_size!=0)
            {
                fprintf(stderr,
                    "star-Schur OOM failure not propagated at %u, rc=%d\n",
                    (unsigned)fail_at,(int)err);
                failed=1; goto cleanup;
            }
        }
        if(!completed)
        {
            fprintf(stderr,
                "star-Schur OOM sweep exceeded 64 allocations\n");
            failed=1; goto cleanup;
        }
    }
#endif

    used=-1; core_size=-1;
    err=lis_precon_mfamg_star_schur_for_test(
        A,aggregate,STAR_N-3,8,b,x,&used,&core_size);
    if(err || used!=LIS_TRUE || core_size!=4)
    {
        fprintf(stderr,
                "star-Schur selection failed: rc=%d used=%d core=%d\n",
                (int)err,(int)used,(int)core_size);
        failed=1; goto cleanup;
    }
    err=lis_matvec(A,x,ax);
    if(err) goto fail;
    for(i=0;i<STAR_N;i++)
    {
        errval=fabs((double)(ax->value[i]-b->value[i]))/
               (1.0+fabs((double)b->value[i]));
        if(errval>maxerr) maxerr=errval;
        errval=fabs((double)(x->value[i]-exact->value[i]));
        if(errval>maxerr) maxerr=errval;
    }
    if(maxerr>1.0e-10)
    {
        fprintf(stderr,"star-Schur exact correction mismatch: %.12e\n",
                (double)maxerr);
        failed=1;
    }

cleanup:
    if(ax)lis_vector_destroy(ax);
    if(exact)lis_vector_destroy(exact);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(!failed) printf("MFAMG STAR SCHUR TERMINAL TEST PASSED\n");
    return failed;
fail:
    fprintf(stderr,"star-Schur regression setup failed rc=%d\n",(int)err);
    failed=1;
    goto cleanup;
#else
    printf("MFAMG STAR SCHUR TERMINAL TEST SKIPPED (complex)\n");
    return 0;
#endif
}


/*
 * Regression at the scale of the observed contact coarse matrix:
 * 2339 rows, a 96-row core and 2243 diagonal leaves.
 */
static int
check_star_schur_large(void)
{
#ifndef _COMPLEX
    enum { N=2339, C=96 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL,ax=NULL;
    LIS_INT *ag=NULL;
    LIS_INT i,j,used,core_size,err=LIS_SUCCESS;
    LIS_REAL worst=0.0,e;
    int failed=0;

    ag=(LIS_INT *)malloc((size_t)N*sizeof(LIS_INT));
    if(ag==NULL) { failed=1; goto done; }
    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,N);
    if(err) goto fail;
    for(i=0;i<N;i++)
    {
        ag[i]=(i<C)?0:i-C+1;
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)(i<C?4.0:2.0),A);
        if(err) goto fail;
        if(i<C && i+1<C)
        {
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i+1,(LIS_SCALAR)-0.1,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i+1,i,(LIS_SCALAR)-0.1,A);
            if(err) goto fail;
        }
        if(i>=C)
        {
            j=(i-C)%C;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,j,(LIS_SCALAR)-0.05,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,j,i,(LIS_SCALAR)-0.05,A);
            if(err) goto fail;
        }
    }
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&exact);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&ax);
    if(err) goto fail;
    for(i=0;i<N;i++)
        exact->value[i]=(LIS_SCALAR)(1.0+(i%7)*0.03125);
    err=lis_matvec(A,exact,b);
    if(err) goto fail;
    err=lis_precon_mfamg_star_schur_for_test(
        A,ag,N-C+1,384,b,x,&used,&core_size);
    if(err || !used || core_size!=C)
    {
        fprintf(stderr,
            "large star-Schur selection failed rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1; goto done;
    }
    err=lis_matvec(A,x,ax);
    if(err) goto fail;
    for(i=0;i<N;i++)
    {
        e=fabs((double)(ax->value[i]-b->value[i]))/
          (1.0+fabs((double)b->value[i]));
        if(e>worst) worst=e;
        e=fabs((double)(x->value[i]-exact->value[i]));
        if(e>worst) worst=e;
    }
    if(worst>1.0e-10)
    {
        fprintf(stderr,"large star-Schur error %.12e\n",(double)worst);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,"large star-Schur setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(ax)lis_vector_destroy(ax);
    if(exact)lis_vector_destroy(exact);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(ag)free(ag);
    if(!failed)printf("MFAMG STAR SCHUR LARGE TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}


/* Singular Schur complements must be rejected at setup, not silently
 * used as an exact terminal correction.
 */
static int
check_star_schur_singular(void)
{
#ifndef _COMPLEX
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT aggregate[6]={0,0,1,2,3,4};
    LIS_INT used=-1,core_size=-1,err=LIS_SUCCESS;
    LIS_INT i;
    int failed=0;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,6);
    if(err) goto fail;
    for(i=0;i<6;i++)
    {
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)1.0,A);
        if(err) goto fail;
    }
    /*
     * H=I, D=I. F(0,0)=G(0,0)=1 gives S(0,0)=0.
     * The second core row stays independent.
     */
    err=lis_matrix_set_value(
        LIS_INS_VALUE,0,2,(LIS_SCALAR)1.0,A);
    if(err) goto fail;
    err=lis_matrix_set_value(
        LIS_INS_VALUE,2,0,(LIS_SCALAR)1.0,A);
    if(err) goto fail;
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)1.0,b);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);
    if(err) goto fail;
    err=lis_precon_mfamg_star_schur_for_test(
        A,aggregate,5,4,b,x,&used,&core_size);
    if(err!=LIS_SUCCESS || used!=LIS_FALSE || core_size!=0)
    {
        fprintf(stderr,
            "star-Schur did not reject singular core: rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,"star-Schur singular setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    if(!failed) printf("MFAMG STAR SCHUR SINGULAR TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}


/* Row-order adversary: hub is the final row, not the first leaf.
 * Degree-aware selection needs exactly one promotion, not 37.
 */
static int
check_star_schur_high_index_hub(void)
{
#ifndef _COMPLEX
    enum { N=40, HUB=39 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    LIS_INT ag[N],i,err=LIS_SUCCESS,used=-1,core_size=-1;
    LIS_REAL worst=0.0,e;
    int failed=0;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,N);
    if(err) goto fail;
    for(i=0;i<N;i++)
    {
        ag[i]=i<2?0:i-1;
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)10.0,A);
        if(err) goto fail;
        if(i>=2 && i<HUB)
        {
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,HUB,(LIS_SCALAR)-0.3,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,HUB,i,(LIS_SCALAR)-0.2,A);
            if(err) goto fail;
        }
    }
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&exact);
    if(err) goto fail;
    for(i=0;i<N;i++)exact->value[i]=(LIS_SCALAR)(1.0+i*0.003);
    err=lis_matvec(A,exact,b);
    if(err) goto fail;

    err=lis_precon_mfamg_star_schur_for_test(
        A,ag,N-1,6,b,x,&used,&core_size);
    if(err || used!=LIS_TRUE || core_size!=3)
    {
        fprintf(stderr,
            "high-index hub rejected: rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1; goto done;
    }
    for(i=0;i<N;i++)
    {
        e=fabs((double)(x->value[i]-exact->value[i]));
        if(e>worst)worst=e;
    }
    if(worst>1.0e-10)
    {
        fprintf(stderr,"high-index hub error %.12e\n",(double)worst);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,"high-index hub setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(exact)lis_vector_destroy(exact);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(!failed)printf("MFAMG STAR SCHUR HIGH-INDEX HUB TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}

/* Scale invariant pivot criterion: S=O(1e-20) is nonsingular. */
static int
check_star_schur_tiny_scale(void)
{
#ifndef _COMPLEX
    enum { N=6 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL;
    LIS_INT ag[N]={0,0,1,2,3,4};
    LIS_INT i,err=LIS_SUCCESS,used=-1,core_size=-1;
    LIS_REAL worst=0.0,e;
    const LIS_SCALAR scale=(LIS_SCALAR)1.0e-20;
    int failed=0;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,N);
    if(err) goto fail;
    for(i=0;i<N;i++)
    {
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)4.0*scale,A);
        if(err) goto fail;
        if(i>=2)
        {
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i%2,(LIS_SCALAR)-0.2*scale,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i%2,i,(LIS_SCALAR)-0.3*scale,A);
            if(err) goto fail;
        }
    }
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&exact);
    if(err) goto fail;
    for(i=0;i<N;i++)exact->value[i]=(LIS_SCALAR)(1.0+0.125*i);
    err=lis_matvec(A,exact,b);
    if(err) goto fail;
    err=lis_precon_mfamg_star_schur_for_test(
        A,ag,5,4,b,x,&used,&core_size);
    if(err || used!=LIS_TRUE || core_size!=2)
    {
        fprintf(stderr,
            "tiny-scale Schur rejected: rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1; goto done;
    }
    for(i=0;i<N;i++)
    {
        e=fabs((double)(x->value[i]-exact->value[i]));
        if(e>worst)worst=e;
    }
    if(worst>1.0e-10)
    {
        fprintf(stderr,"tiny-scale Schur error %.12e\n",(double)worst);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,"tiny-scale Schur setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(exact)lis_vector_destroy(exact);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(!failed)printf("MFAMG STAR SCHUR TINY-SCALE TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}


/*
 * Reproduce the CAP=2, AGG_TARGET=96 contact graph dimensions:
 *
 *   N=3960, core=96, 1118 scalar leaves, 1373 independent 2x2 leaves.
 *
 * Preserve asymmetric F/G and asymmetric off-diagonal D block entries.
 * The initial core must suffice: promoting one vertex per pair would
 * exceed core_limit=384, so this is a block-Schur-specific regression.
 */
static int
check_star_schur_pairs_contact_shape(void)
{
#ifndef _COMPLEX
    enum { N=3960, C=96, SINGLE=1118, PAIRS=1373 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL,ax=NULL;
    LIS_INT *ag=NULL;
    LIS_INT i,j,k,used=-1,core_size=-1,err=LIS_SUCCESS;
    LIS_REAL worst=0.0,e;
    int failed=0;

    ag=(LIS_INT *)malloc((size_t)N*sizeof(LIS_INT));
    if(ag==NULL) { failed=1; goto done; }
    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,N);
    if(err) goto fail;
    for(i=0;i<N;i++)
    {
        ag[i]=(i<C)?0:i-C+1;
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,
            (LIS_SCALAR)(i<C?30.0:3.0+0.005*(i%11)),A);
        if(err) goto fail;
        if(i<C && i+1<C)
        {
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i+1,(LIS_SCALAR)-0.035,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i+1,i,(LIS_SCALAR)-0.041,A);
            if(err) goto fail;
        }
        if(i>=C)
        {
            j=(i-C)%C;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,j,(LIS_SCALAR)-0.072,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,j,i,(LIS_SCALAR)-0.067,A);
            if(err) goto fail;
            j=(j+3)%C;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,j,(LIS_SCALAR)-0.019,A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,j,i,(LIS_SCALAR)-0.021,A);
            if(err) goto fail;
        }
    }
    for(k=0;k<PAIRS;k++)
    {
        i=C+SINGLE+2*k;
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i+1,(LIS_SCALAR)-0.23,A);
        if(err) goto fail;
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i+1,i,(LIS_SCALAR)-0.17,A);
        if(err) goto fail;
    }
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&exact);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&ax);
    if(err) goto fail;
    for(i=0;i<N;i++)
        exact->value[i]=(LIS_SCALAR)(1.0+(i%13)*0.021);
    err=lis_matvec(A,exact,b);
    if(err) goto fail;

    err=lis_precon_mfamg_star_schur_for_test(
        A,ag,N-C+1,384,b,x,&used,&core_size);
    if(err || used!=LIS_TRUE || core_size!=C)
    {
        fprintf(stderr,
            "3960-row 1x1/2x2 block-Schur rejected rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1; goto done;
    }
    err=lis_matvec(A,x,ax);
    if(err) goto fail;
    for(i=0;i<N;i++)
    {
        e=fabs((double)(ax->value[i]-b->value[i]))/
          (1.0+fabs((double)b->value[i]));
        if(e>worst) worst=e;
        e=fabs((double)(x->value[i]-exact->value[i]));
        if(e>worst) worst=e;
    }
    if(worst>1.0e-10)
    {
        fprintf(stderr,
            "3960-row 1x1/2x2 block-Schur error %.12e\n",
            (double)worst);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,
        "3960-row block-Schur test setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(ax)lis_vector_destroy(ax);
    if(exact)lis_vector_destroy(exact);
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(ag)free(ag);
    if(!failed)
        printf("MFAMG STAR SCHUR 3960-ROW PAIRS TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}

/* A singular 2x2 outside block must reject the Schur path. */
static int
check_star_schur_singular_pair(void)
{
#ifndef _COMPLEX
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT ag[6]={0,0,1,2,3,4};
    LIS_INT used=-1,core_size=-1,err=LIS_SUCCESS,i;
    int failed=0;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,6);
    if(err) goto fail;
    for(i=0;i<6;i++)
    {
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)2.0,A);
        if(err) goto fail;
    }
    /* det([2,2;2,2])=0. */
    err=lis_matrix_set_value(
        LIS_INS_VALUE,2,3,(LIS_SCALAR)2.0,A);
    if(err) goto fail;
    err=lis_matrix_set_value(
        LIS_INS_VALUE,3,2,(LIS_SCALAR)2.0,A);
    if(err) goto fail;
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)1.0,b);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);
    if(err) goto fail;
    err=lis_precon_mfamg_star_schur_for_test(
        A,ag,5,4,b,x,&used,&core_size);
    if(err!=LIS_SUCCESS || used!=LIS_FALSE || core_size!=0)
    {
        fprintf(stderr,
            "singular 2x2 leaf was accepted rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,
        "singular 2x2 test setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(!failed)printf("MFAMG STAR SCHUR SINGULAR PAIR TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}

/* A degree-two outside vertex is not an isolated 2x2 block. */
static int
check_star_schur_nonmatching(void)
{
#ifndef _COMPLEX
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL;
    LIS_INT ag[7]={0,0,1,2,3,4,5};
    LIS_INT used=-1,core_size=-1,err=LIS_SUCCESS,i;
    int failed=0;

    err=lis_matrix_create(LIS_COMM_WORLD,&A);
    if(err) goto fail;
    err=lis_matrix_set_size(A,0,7);
    if(err) goto fail;
    for(i=0;i<7;i++)
    {
        err=lis_matrix_set_value(
            LIS_INS_VALUE,i,i,(LIS_SCALAR)8.0,A);
        if(err) goto fail;
    }
    err=lis_matrix_set_value(
        LIS_INS_VALUE,2,3,(LIS_SCALAR)-0.1,A);
    if(err) goto fail;
    err=lis_matrix_set_value(
        LIS_INS_VALUE,3,4,(LIS_SCALAR)-0.2,A);
    if(err) goto fail;
    err=lis_matrix_assemble(A);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&b);
    if(err) goto fail;
    err=lis_vector_duplicate(A,&x);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)1.0,b);
    if(err) goto fail;
    err=lis_vector_set_all((LIS_SCALAR)0.0,x);
    if(err) goto fail;
    err=lis_precon_mfamg_star_schur_for_test(
        A,ag,6,2,b,x,&used,&core_size);
    if(err!=LIS_SUCCESS || used!=LIS_FALSE || core_size!=0)
    {
        fprintf(stderr,
            "nonmatching outside graph incorrectly accepted rc=%d used=%d core=%d\n",
            (int)err,(int)used,(int)core_size);
        failed=1;
    }
    goto done;
fail:
    fprintf(stderr,
        "nonmatching outside test setup failed rc=%d\n",(int)err);
    failed=1;
done:
    if(x)lis_vector_destroy(x);
    if(b)lis_vector_destroy(b);
    if(A)lis_matrix_destroy(A);
    if(!failed)printf("MFAMG STAR SCHUR NONMATCHING TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}


/*
 * An almost singular 2x2 outside block must be rejected by the relative
 * determinant safeguard, not just when its determinant is exactly zero.
 * Also exercise a well-conditioned pair and a one-way (upper triangular)
 * pair with no reverse structural entry.
 */
static int
check_star_schur_pair_conditioning(void)
{
#ifndef _COMPLEX
    enum { N=8 };
    const LIS_INT ag[N]={0,0,1,2,3,4,5,6};
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL,ax=NULL;
    LIS_INT phase,i,j,err=LIS_SUCCESS,used=-1,core_size=-1;
    LIS_REAL worst,e;
    int failed=0;

    for(phase=0;phase<3;phase++)
    {
        A=NULL; b=NULL; x=NULL; exact=NULL; ax=NULL;
        err=lis_matrix_create(LIS_COMM_WORLD,&A);
        if(err) goto fail;
        err=lis_matrix_set_size(A,0,N);
        if(err) goto fail;
        for(i=0;i<N;i++)
        {
            LIS_REAL diagonal=(i<2) ? 9.0 :
                (i==2 ? 1.0 :
                (i==3 ? (phase==0 ? 1.0+1.0e-14 : 1.001) :
                          4.0+0.1*i));
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i,(LIS_SCALAR)diagonal,A);
            if(err) goto fail;
            if(i>=2)
            {
                j=i%2;
                err=lis_matrix_set_value(
                    LIS_INS_VALUE,i,j,(LIS_SCALAR)-0.003,A);
                if(err) goto fail;
                err=lis_matrix_set_value(
                    LIS_INS_VALUE,j,i,(LIS_SCALAR)0.002,A);
                if(err) goto fail;
            }
        }
        err=lis_matrix_set_value(
            LIS_INS_VALUE,2,3,
            (LIS_SCALAR)(phase==2 ? 0.27 : 1.0),A);
        if(err) goto fail;
        if(phase!=2)
        {
            err=lis_matrix_set_value(
                LIS_INS_VALUE,3,2,(LIS_SCALAR)1.0,A);
            if(err) goto fail;
        }
        err=lis_matrix_assemble(A);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&b);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&x);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&exact);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&ax);
        if(err) goto fail;
        for(i=0;i<N;i++)
            exact->value[i]=(LIS_SCALAR)(0.5+0.125*i);
        err=lis_matvec(A,exact,b);
        if(err) goto fail;
        err=lis_vector_set_all((LIS_SCALAR)0.0,x);
        if(err) goto fail;
        used=-1; core_size=-1;
        err=lis_precon_mfamg_star_schur_for_test(
            A,ag,N-1,4,b,x,&used,&core_size);

        if(phase==0)
        {
            if(err!=LIS_SUCCESS || used!=LIS_FALSE || core_size!=0)
            {
                fprintf(stderr,
                    "near-singular 2x2 Schur block accepted: rc=%d used=%d core=%d\n",
                    (int)err,(int)used,(int)core_size);
                failed=1;
            }
        }
        else
        {
            if(err!=LIS_SUCCESS || used!=LIS_TRUE || core_size!=2)
            {
                fprintf(stderr,
                    "valid 2x2 Schur block rejected phase=%d rc=%d used=%d\n",
                    (int)phase,(int)err,(int)used);
                failed=1;
            }
            else
            {
                err=lis_matvec(A,x,ax);
                if(err) goto fail;
                worst=0.0;
                for(i=0;i<N;i++)
                {
                    e=fabs((double)(ax->value[i]-b->value[i]))/
                        (1.0+fabs((double)b->value[i]));
                    if(e>worst) worst=e;
                    e=fabs((double)(x->value[i]-exact->value[i]));
                    if(e>worst) worst=e;
                }
                if(!isfinite((double)worst) || worst>1.0e-9)
                {
                    fprintf(stderr,
                        "conditioned/directed Schur pair error phase=%d %.12e\n",
                        (int)phase,(double)worst);
                    failed=1;
                }
            }
        }
        lis_vector_destroy(ax); ax=NULL;
        lis_vector_destroy(exact); exact=NULL;
        lis_vector_destroy(x); x=NULL;
        lis_vector_destroy(b); b=NULL;
        lis_matrix_destroy(A); A=NULL;
        if(failed) break;
    }
    goto done;
fail:
    fprintf(stderr,"star-Schur 2x2 conditioning setup error %d\n",(int)err);
    failed=1;
done:
    if(ax) lis_vector_destroy(ax);
    if(exact) lis_vector_destroy(exact);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    if(!failed)
        printf("MFAMG STAR SCHUR CONDITIONED/DIRECTED PAIRS TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}

/*
 * The 8192-row eligibility bound and the 64 MiB dense-workspace limit
 * must refuse the Schur path *before* allocating F/G and dense Schur.
 * The input is a cheap diagonal CSR matrix; no 64 MiB workspace is needed.
 */
static int
check_star_schur_size_and_budget_guards(void)
{
#ifndef _COMPLEX
    LIS_MATRIX A=NULL;
    LIS_INT *ag=NULL;
    LIS_INT phase,n,c,nag,i,err=LIS_SUCCESS,used,core_size;
    int failed=0;

    for(phase=0;phase<2;phase++)
    {
        /* phase 0: row-count rejection; phase 1: dense-budget rejection. */
        n=(phase==0) ? 8193 : 8192;
        c=(phase==0) ? 2 : 650;
        nag=n-c+1;
        ag=(LIS_INT *)malloc((size_t)n*sizeof(LIS_INT));
        if(ag==NULL) { failed=1; goto done; }
        err=lis_matrix_create(LIS_COMM_WORLD,&A);
        if(err) goto fail;
        err=lis_matrix_set_size(A,0,n);
        if(err) goto fail;
        for(i=0;i<n;i++)
        {
            ag[i]=(i<c) ? 0 : i-c+1;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i,(LIS_SCALAR)2.0,A);
            if(err) goto fail;
        }
        err=lis_matrix_assemble(A);
        if(err) goto fail;

        used=-1; core_size=-1;
        /* NULL vectors are intentional: an ineligible setup must not solve. */
        err=lis_precon_mfamg_star_schur_for_test(
            A,ag,nag,(phase==0 ? 4 : 700),
            NULL,NULL,&used,&core_size);
        if(err!=LIS_SUCCESS || used!=LIS_FALSE || core_size!=0)
        {
            fprintf(stderr,
                "star-Schur eligibility guard %d failed rc=%d used=%d core=%d\n",
                (int)phase,(int)err,(int)used,(int)core_size);
            failed=1;
        }
        lis_matrix_destroy(A); A=NULL;
        free(ag); ag=NULL;
        if(failed) break;
    }
    goto done;
fail:
    fprintf(stderr,"star-Schur eligibility matrix setup failed %d\n",
            (int)err);
    failed=1;
done:
    if(A) lis_matrix_destroy(A);
    if(ag) free(ag);
    if(!failed) printf("MFAMG STAR SCHUR ELIGIBILITY GUARDS TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}

/*
 * Rebuild the same matching-shaped CSR graph with different matrix values,
 * and use two distinct manufactured right-hand sides for each matrix.
 * The hook reconstructs and tears down the Schur factors on each call.
 * This tests fresh setup, NOT persistent MFAMG preconditioner reuse.
 */
static int
check_star_schur_recreated_matrix_and_rhs(void)
{
#ifndef _COMPLEX
    enum { N=24, C=4 };
    LIS_MATRIX A=NULL;
    LIS_VECTOR b=NULL,x=NULL,exact=NULL,ax=NULL;
    LIS_INT ag[N],matrix_case,rhs_case,i,j,err=LIS_SUCCESS;
    LIS_INT used=-1,core_size=-1;
    LIS_REAL worst,e,scale;
    int failed=0;

    for(matrix_case=0;matrix_case<2;matrix_case++)
    {
        A=NULL; b=NULL; x=NULL; exact=NULL; ax=NULL;
        err=lis_matrix_create(LIS_COMM_WORLD,&A);
        if(err) goto fail;
        err=lis_matrix_set_size(A,0,N);
        if(err) goto fail;
        for(i=0;i<N;i++)
        {
            ag[i]=(i<C) ? 0 : i-C+1;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i,
                (LIS_SCALAR)(i<C ? 12.0+matrix_case :
                                     3.5+0.03*i+0.25*matrix_case),A);
            if(err) goto fail;
            if(i>=C)
            {
                j=(i-C)%C;
                err=lis_matrix_set_value(
                    LIS_INS_VALUE,i,j,
                    (LIS_SCALAR)(-0.13-0.02*matrix_case),A);
                if(err) goto fail;
                err=lis_matrix_set_value(
                    LIS_INS_VALUE,j,i,
                    (LIS_SCALAR)(-0.08+0.01*matrix_case),A);
                if(err) goto fail;
            }
        }
        /* Two independent nonsymmetric off-core pairs. */
        for(i=C;i<C+4;i+=2)
        {
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i,i+1,
                (LIS_SCALAR)(-0.21-0.01*matrix_case),A);
            if(err) goto fail;
            err=lis_matrix_set_value(
                LIS_INS_VALUE,i+1,i,(LIS_SCALAR)-0.07,A);
            if(err) goto fail;
        }
        err=lis_matrix_assemble(A);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&b);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&x);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&exact);
        if(err) goto fail;
        err=lis_vector_duplicate(A,&ax);
        if(err) goto fail;

        for(rhs_case=0;rhs_case<2;rhs_case++)
        {
            for(i=0;i<N;i++)
                exact->value[i]=(LIS_SCALAR)(
                    rhs_case==0 ? (1.0+0.025*i) :
                                  (0.125*(i%7)-0.3));
            err=lis_matvec(A,exact,b);
            if(err) goto fail;
            err=lis_vector_set_all((LIS_SCALAR)0.0,x);
            if(err) goto fail;
            used=-1; core_size=-1;
            err=lis_precon_mfamg_star_schur_for_test(
                A,ag,N-C+1,8,b,x,&used,&core_size);
            if(err!=LIS_SUCCESS || used!=LIS_TRUE || core_size!=C)
            {
                fprintf(stderr,
                    "star-Schur fresh setup rejected matrix=%d rhs=%d rc=%d used=%d\n",
                    (int)matrix_case,(int)rhs_case,(int)err,(int)used);
                failed=1; goto done;
            }
            err=lis_matvec(A,x,ax);
            if(err) goto fail;
            worst=0.0;
            for(i=0;i<N;i++)
            {
                scale=1.0+fabs((double)b->value[i]);
                e=fabs((double)(ax->value[i]-b->value[i]))/scale;
                if(e>worst) worst=e;
                e=fabs((double)(x->value[i]-exact->value[i]));
                if(e>worst) worst=e;
            }
            if(!isfinite((double)worst) || worst>1.0e-10)
            {
                fprintf(stderr,
                    "star-Schur fresh setup error matrix=%d rhs=%d %.12e\n",
                    (int)matrix_case,(int)rhs_case,(double)worst);
                failed=1; goto done;
            }
        }
        lis_vector_destroy(ax); ax=NULL;
        lis_vector_destroy(exact); exact=NULL;
        lis_vector_destroy(x); x=NULL;
        lis_vector_destroy(b); b=NULL;
        lis_matrix_destroy(A); A=NULL;
    }
    goto done;
fail:
    fprintf(stderr,"star-Schur fresh setup construction failed %d\n",
            (int)err);
    failed=1;
done:
    if(ax) lis_vector_destroy(ax);
    if(exact) lis_vector_destroy(exact);
    if(x) lis_vector_destroy(x);
    if(b) lis_vector_destroy(b);
    if(A) lis_matrix_destroy(A);
    if(!failed) printf("MFAMG STAR SCHUR RECREATED MATRIX/RHS TEST PASSED\n");
    return failed;
#else
    return 0;
#endif
}


#ifdef LIS_TEST_OOM
/* Cover the two new coalesced scratch allocations in addition to the
 * surrounding builder. The output must never be published on failure. */
static int check_sparse_galerkin_workspace_oom(LIS_MATRIX A)
{
    LIS_INT agg[TEST_N],i,rc;
    LIS_SCALAR prolong[TEST_N];
    LIS_MATRIX coarse=NULL;
    size_t base=lis_test_oom_live(),fail_at;
    for(i=0;i<TEST_N;i++) {
        agg[i]=i/2;
        prolong[i]=(LIS_SCALAR)1.0;
    }
    /* The test wrapper first allocates cols/vals. Calls 3 and 4 are
     * the coalesced integer and scalar workspaces, respectively. */
    for(fail_at=3;fail_at<=4;fail_at++) {
        lis_test_oom_begin(fail_at);
        rc=lis_precon_mfamg_build_serial_coarse_for_test(
            A,TEST_N/2,TEST_N/2,agg,NULL,NULL,NULL,prolong,0,&coarse);
        lis_test_oom_end();
        if(rc!=LIS_OUT_OF_MEMORY || coarse || lis_test_oom_live()!=base) {
            if(coarse)lis_matrix_destroy(coarse);
            fprintf(stderr,"MFAMG Galerkin workspace OOM at %zu FAIL\n",fail_at);
            return 1;
        }
    }
    rc=lis_precon_mfamg_build_serial_coarse_for_test(
        A,TEST_N/2,TEST_N/2,agg,NULL,NULL,NULL,prolong,0,&coarse);
    if(rc || !coarse) return 1;
    lis_matrix_destroy(coarse);
    if(lis_test_oom_live()!=base) return 1;
    puts("MFAMG Galerkin workspace OOM and retry PASS");
    return 0;
}
#endif

static int
run_serial(void)
{
    LIS_MATRIX A;

    LIS_INT err;

    int failed;

    A = NULL;
    failed = 0;

    err =
        create_test_csr(
            &A);

    if(err)
    {
        fprintf(
            stderr,
            "MFAMG sparse Galerkin matrix setup failed rc=%d\n",
            (int)err);

        return 1;
    }

    failed |=
        check_scalar_galerkin(
            A);
#ifdef LIS_TEST_OOM
    failed |= check_sparse_galerkin_workspace_oom(A);
#endif

    failed |=
        check_multivector_galerkin(
            A);

    failed |=
        check_zero_rank_multivector_galerkin(
            A);

    failed |=
        check_invalid_multivector_metadata(
            A);

    failed |=
        check_dense_coarse_pivot_robustness();

    failed |=
        check_relaxed_singular_coarse_correction();

    failed |=
        check_exact_cancellation();

    failed |= check_star_schur_terminal();
    failed |= check_star_schur_large();
    failed |= check_star_schur_singular();
    failed |= check_star_schur_high_index_hub();
    failed |= check_star_schur_tiny_scale();
    failed |= check_star_schur_pairs_contact_shape();
    failed |= check_star_schur_singular_pair();
    failed |= check_star_schur_nonmatching();
    failed |= check_star_schur_pair_conditioning();
    failed |= check_star_schur_size_and_budget_guards();
    failed |= check_star_schur_recreated_matrix_and_rhs();

    lis_matrix_destroy(
        A);

    if(failed)
    {
        fprintf(
            stderr,
            "MFAMG SPARSE GALERKIN TEST FAILED\n");
    }
    else
    {
        printf(
            "MFAMG SPARSE GALERKIN TEST PASSED\n");
    }

    return failed;
}


int
main(
    int argc,
    char *argv[])
{
    LIS_INT err;

    int rank;
    int nprocs;
    int failed;

    setvbuf(
        stdout,
        NULL,
        _IONBF,
        0);

    setvbuf(
        stderr,
        NULL,
        _IONBF,
        0);

    err =
        lis_initialize(
            &argc,
            &argv);

    if(err)
        return 1;

#ifdef USE_MPI
    MPI_Comm_rank(
        LIS_COMM_WORLD,
        &rank);

    MPI_Comm_size(
        LIS_COMM_WORLD,
        &nprocs);
#else
    rank = 0;
    nprocs = 1;
#endif

    failed = 0;

    if(nprocs==1)
    {
        failed =
            run_serial();
    }
    else if(rank==0)
    {
        /*
         * The production helper under test is intentionally serial-only.
         * Distributed Galerkin behavior is covered by testmfamg.
         */
        printf(
            "MFAMG SPARSE GALERKIN TEST SKIPPED: serial-only regression\n");
    }

    lis_finalize();

    return
        failed
        ?
        1
        :
        0;
}
