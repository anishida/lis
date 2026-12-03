/* Copyright (C) 2005 The Scalable Software Infrastructure Project.
 *
 * Near-nullspace coarse-space support.
 */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <math.h>
#include <float.h>
#include <stdint.h>
#include "lis_solver_capabilities.h"

#include "lislib.h"


static LIS_INT
lis_solver_near_nullspace_matrix_compatible(
    LIS_VECTOR v,
    LIS_MATRIX A)
{
    LIS_INT i;

#ifdef USE_MPI
    LIS_INT mpi_err;
    LIS_INT comm_result;
#endif


    if(
        v==NULL
        ||
        A==NULL)
    {
        return LIS_FALSE;
    }


    if(
        v->gn!=A->gn
        ||
        v->n!=A->n
        ||
        v->np!=A->np
        ||
        v->pad!=A->pad
        ||
        v->origin!=A->origin
        ||
        v->my_rank!=A->my_rank
        ||
        v->nprocs!=A->nprocs
        ||
        v->is!=A->is
        ||
        v->ie!=A->ie)
    {
        return LIS_FALSE;
    }


#ifdef USE_MPI

    mpi_err = MPI_Comm_compare(
        v->comm,
        A->comm,
        &comm_result);


    if(
        mpi_err!=MPI_SUCCESS
        ||
        (
            comm_result!=MPI_IDENT
            &&
            comm_result!=MPI_CONGRUENT
        ))
    {
        return LIS_FALSE;
    }


    if(
        v->ranges==NULL
        ||
        A->ranges==NULL)
    {
        if(v->ranges!=A->ranges)
            return LIS_FALSE;
    }
    else
    {
        for(i=0;i<=A->nprocs;i++)
        {
            if(v->ranges[i]!=A->ranges[i])
                return LIS_FALSE;
        }
    }

#else

    (void)i;

    if(v->comm!=A->comm)
        return LIS_FALSE;

#endif


    return LIS_TRUE;
}


static void
lis_solver_near_nullspace_coarse_free(
    LIS_NEAR_NULLSPACE_COARSE coarse)
{
    LIS_INT i;


    if(coarse==NULL)
        return;


    if(coarse->Z)
    {
        for(i=0;i<coarse->dim;i++)
        {
            if(coarse->Z[i])
                lis_vector_destroy(coarse->Z[i]);
        }

        lis_free(coarse->Z);
    }


    if(coarse->AZ)
    {
        for(i=0;i<coarse->dim;i++)
        {
            if(coarse->AZ[i])
                lis_vector_destroy(coarse->AZ[i]);
        }

        lis_free(coarse->AZ);
    }


    if(coarse->work)
        lis_vector_destroy(coarse->work);


    if(coarse->E)
        lis_free(coarse->E);

    if(coarse->LU)
        lis_free(coarse->LU);

    if(coarse->pivots)
        lis_free(coarse->pivots);

    if(coarse->rhs)
        lis_free(coarse->rhs);

    if(coarse->coeff)
        lis_free(coarse->coeff);


    lis_free(coarse);
}


LIS_INT
lis_solver_near_nullspace_coarse_destroy(
    LIS_SOLVER solver)
{
    if(solver==NULL)
        return LIS_ERR_ILL_ARG;


    lis_solver_near_nullspace_coarse_free(
        solver->near_nullspace_coarse);


    solver->near_nullspace_coarse = NULL;


    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_near_nullspace_factor"
static LIS_INT
lis_solver_near_nullspace_factor(
    LIS_INT n,
    LIS_SCALAR *lu,
    LIS_INT *pivots)
{
    LIS_INT i,j,k,p;

    LIS_SCALAR temp;

    LIS_REAL mag;
    LIS_REAL best;


    for(i=0;i<n*n;i++)
    {
        mag = fabs(lu[i]);

        if(
            mag!=mag
            ||
            mag>LIS_SCALAR_MAX)
        {
            LIS_SETERR(
                LIS_BREAKDOWN,
                "near-nullspace coarse matrix contains non-finite values\n");

            return LIS_BREAKDOWN;
        }
    }


    for(k=0;k<n;k++)
    {
        p = k;

        best =
            fabs(lu[k*n+k]);


        for(i=k+1;i<n;i++)
        {
            mag =
                fabs(lu[i*n+k]);

            if(mag>best)
            {
                best = mag;
                p = i;
            }
        }


        /*
         * No absolute near-zero threshold is used here.
         *
         * A near-nullspace coarse operator may legitimately
         * have a very small absolute scale. Only an exact
         * zero or non-finite pivot is rejected.
         */
        if(
            best==0.0
            ||
            best!=best
            ||
            best>LIS_SCALAR_MAX)
        {
            LIS_SETERR(
                LIS_BREAKDOWN,
                "near-nullspace coarse matrix is singular\n");

            return LIS_BREAKDOWN;
        }


        pivots[k] = p;


        if(p!=k)
        {
            for(j=0;j<n;j++)
            {
                temp =
                    lu[k*n+j];

                lu[k*n+j] =
                    lu[p*n+j];

                lu[p*n+j] =
                    temp;
            }
        }


        for(i=k+1;i<n;i++)
        {
            lu[i*n+k] /=
                lu[k*n+k];


            for(j=k+1;j<n;j++)
            {
                lu[i*n+j] -=
                    lu[i*n+k]
                    *
                    lu[k*n+j];
            }
        }
    }


    return LIS_SUCCESS;
}


/* The balanced mode uses a symmetric positive coarse operator.
 * Normalized basis vectors permit an operator-scale roundoff floor
 * in addition to relative coarse pivots. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#undef __FUNC__
#define __FUNC__ "lis_balanced_coarse_factor"
static LIS_INT lis_balanced_coarse_factor(LIS_INT n,LIS_SCALAR *e,LIS_SCALAR *l,
                                           double operator_scale,LIS_INT rows)
{
    LIS_INT i,j,k;
    double d,scale=0.0,a,b,tol,roundoff;
    if(!(operator_scale>0) || !isfinite(operator_scale) || rows<=0)goto fail;
    roundoff=16.0*DBL_EPSILON*sqrt((double)rows);
    for(i=0;i<n;i++)
        for(j=0;j<n;j++)
        {
            a=(double)e[(size_t)i*n+j];
            if(!isfinite(a))goto fail;
            if(fabs(a)>scale)scale=fabs(a);
        }
    if(!(scale>0))goto fail;
    tol=64.0*DBL_EPSILON*(double)n;
    for(i=0;i<n;i++)
        for(j=0;j<=i;j++)
        {
            a=(double)e[(size_t)i*n+j];
            b=(double)e[(size_t)j*n+i];
            /* E may be tiny due to cancellation in AZ. Scale the
             * symmetry check by A, not by the cancelled coarse energy. */
            if(fabs(a/operator_scale-b/operator_scale)>roundoff)goto fail;
            d=0.5*a+0.5*b;
            for(k=0;k<j;k++)
                d-=l[(size_t)i*n+k]*l[(size_t)j*n+k];
            if(i==j)
            {
                if(!isfinite(d) || !(d/scale>tol) ||
                   !(d/operator_scale>roundoff))goto fail;
                l[(size_t)i*n+j]=sqrt(d);
            }
            else
            {
                d/=l[(size_t)j*n+j];
                if(!isfinite(d))goto fail;
                l[(size_t)i*n+j]=d;
            }
        }
    return LIS_SUCCESS;
fail:
    LIS_SETERR(LIS_BREAKDOWN,"balanced coarse matrix is nonsymmetric, nonpositive or numerically rank deficient\n");
    return LIS_BREAKDOWN;
}

static LIS_INT lis_balanced_coarse_solve(LIS_NEAR_NULLSPACE_COARSE c,
                                        const LIS_SCALAR *rhs,LIS_SCALAR *x)
{
    LIS_INT i,j,n=c->dim;
    for(i=0;i<n;i++)
    {
        x[i]=rhs[i];
        for(j=0;j<i;j++)x[i]-=c->LU[(size_t)i*n+j]*x[j];
        x[i]/=c->LU[(size_t)i*n+i];
        if(!isfinite((double)x[i]))return LIS_BREAKDOWN;
    }
    for(i=n;i-->0;)
    {
        for(j=i+1;j<n;j++)x[i]-=c->LU[(size_t)j*n+i]*x[j];
        x[i]/=c->LU[(size_t)i*n+i];
        if(!isfinite((double)x[i]))return LIS_BREAKDOWN;
    }
    return LIS_SUCCESS;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_solver_near_nullspace_coarse_solve"
LIS_INT
lis_solver_near_nullspace_coarse_solve(
    LIS_SOLVER solver,
    const LIS_SCALAR *rhs,
    LIS_SCALAR *x)
{
    LIS_NEAR_NULLSPACE_COARSE coarse;

    LIS_INT i,j,k,p,n;

    LIS_SCALAR temp;

    LIS_REAL mag;


    if(
        solver==NULL
        ||
        rhs==NULL
        ||
        x==NULL)
    {
        return LIS_ERR_ILL_ARG;
    }


    coarse =
        solver->near_nullspace_coarse;


    if(
        coarse==NULL
        ||
        !coarse->ready)
    {
        return LIS_ERR_ILL_ARG;
    }


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(coarse->balanced)return lis_balanced_coarse_solve(coarse,rhs,x);
#endif

    n =
        coarse->dim;


    for(i=0;i<n;i++)
        x[i] = rhs[i];


    /*
     * Apply the row permutations generated by
     * partial pivoting during factorization.
     */
    for(k=0;k<n;k++)
    {
        p =
            coarse->pivots[k];

        if(p!=k)
        {
            temp = x[k];
            x[k] = x[p];
            x[p] = temp;
        }
    }


    /*
     * Forward substitution with unit diagonal L.
     */
    for(i=0;i<n;i++)
    {
        for(j=0;j<i;j++)
        {
            x[i] -=
                coarse->LU[i*n+j]
                *
                x[j];
        }
    }


    /*
     * Back substitution with U.
     */
    for(i=n-1;i>=0;i--)
    {
        for(j=i+1;j<n;j++)
        {
            x[i] -=
                coarse->LU[i*n+j]
                *
                x[j];
        }


        x[i] /=
            coarse->LU[i*n+i];


        mag =
            fabs(x[i]);

        if(
            mag!=mag
            ||
            mag>LIS_SCALAR_MAX)
        {
            LIS_SETERR(
                LIS_BREAKDOWN,
                "near-nullspace coarse solve became non-finite\n");

            return LIS_BREAKDOWN;
        }
    }


    return LIS_SUCCESS;
}



#undef __FUNC__
#define __FUNC__ "lis_solver_near_nullspace_apply"
LIS_INT
lis_solver_near_nullspace_apply(
    LIS_SOLVER solver,
    LIS_VECTOR b,
    LIS_VECTOR x,
    LIS_PSOLVE_XXX psolve)
{
    LIS_NEAR_NULLSPACE_COARSE coarse;

    LIS_INT i,l,k,n,err;

    LIS_SCALAR sum;


    if(
        solver==NULL
        ||
        b==NULL
        ||
        x==NULL
        ||
        psolve==NULL)
    {
        return LIS_ERR_ILL_ARG;
    }


    coarse =
        solver->near_nullspace_coarse;


    if(
        coarse==NULL
        ||
        !coarse->ready
        ||
        coarse->work==NULL
        ||
        coarse->rhs==NULL
        ||
        coarse->coeff==NULL)
    {
        return LIS_ERR_ILL_ARG;
    }


    if(solver->A==NULL)
        return LIS_ERR_ILL_ARG;

    if(coarse->balanced)
    {
        LIS_UNSIGNED_INT sg,vg;
        if(!solver->precon || solver->precon->precon_type!=LIS_PRECON_TYPE_JACOBI ||
           !solver->precon->D || solver->precon->D->n!=solver->A->n ||
           b->n!=solver->A->n || x->n!=solver->A->n ||
           b->precision!=LIS_PRECISION_DEFAULT || x->precision!=LIS_PRECISION_DEFAULT ||
           coarse->matrix!=solver->A ||
           lis_matrix_get_generation(solver->A,&sg,&vg) ||
           sg!=coarse->structure_generation || vg!=coarse->value_generation)
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,"balanced coarse state is stale or incompatible\n");
            return LIS_ERR_ILL_ARG;
        }
    }

    k =
        coarse->dim;

    n =
        solver->A->n;


#ifdef _OPENMP
#pragma omp parallel for private(l,sum)
#endif
    for(i=0;i<k;i++)
    {
        sum = 0.0;

        for(l=0;l<n;l++)
        {
            sum +=
                conj(coarse->Z[i]->value[l])
                *
                b->value[l];
        }

        coarse->rhs[i] =
            sum;
    }


#ifdef USE_MPI

    MPI_Allreduce(
        coarse->rhs,
        coarse->coeff,
        (int)k,
        LIS_MPI_SCALAR,
        MPI_SUM,
        solver->A->comm);

#else

    for(i=0;i<k;i++)
    {
        coarse->coeff[i] =
            coarse->rhs[i];
    }

#endif


    err =
        lis_solver_near_nullspace_coarse_solve(
            solver,
            coarse->coeff,
            coarse->rhs);

    if(err)
        return err;


    err =
        lis_vector_copy(
            b,
            coarse->work);

    if(err)
        return err;


    for(i=0;i<k;i++)
    {
        err =
            lis_vector_axpy(
                -coarse->rhs[i],
                coarse->AZ[i],
                coarse->work);

        if(err)
            return err;
    }


    /*
     * Apply the already-resolved raw preconditioner.
     * Do not call lis_psolve() here.
     */
    err =
        psolve(
            solver,
            coarse->work,
            x);

    if(err)
        return err;


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(coarse->balanced)
    {
        /* x = D^-1 (I-AQ)b. Form Z^T A x using stored AZ and
         * subtract Q A x, retaining the original Qb coefficients. */
        for(i=0;i<k;i++)
        {
            err=lis_vector_dot(coarse->AZ[i],x,&coarse->coeff[i]);
            if(err)return err;
        }
        err=lis_balanced_coarse_solve(coarse,coarse->coeff,coarse->coeff);
        if(err)return err;
        for(i=0;i<k;i++)coarse->rhs[i]-=coarse->coeff[i];
    }
#endif
    for(i=0;i<k;i++)
    {
        err =
            lis_vector_axpy(
                coarse->rhs[i],
                coarse->Z[i],
                x);

        if(err)
            return err;
    }


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(coarse->balanced)
        for(i=0;i<n;i++)
            if(!isfinite((double)x->value[i]))return LIS_BREAKDOWN;
#endif
    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_near_nullspace_coarse_setup"
LIS_INT
lis_solver_near_nullspace_coarse_setup(
    LIS_SOLVER solver,
    LIS_MATRIX A,
    LIS_INT scale)
{
    LIS_NEAR_NULLSPACE_COARSE coarse;

    LIS_INT i,j,l,k,n,err;

    LIS_SCALAR sum;


    if(
        solver==NULL
        ||
        A==NULL)
    {
        return LIS_ERR_ILL_ARG;
    }


    /*
     * A changed system always invalidates AZ and E.
     * Never cache these by matrix pointer: callers may
     * modify an existing matrix in place between solves.
     */
    lis_solver_near_nullspace_coarse_destroy(
        solver);


    k =
        solver->near_nullspace_dim;


    if(solver->near_nullspace_balanced)
    {
        LIS_INT issues;
        err=lis_solver_check_nullspace_configuration(solver,&issues);
        if(err)return err;
        if(issues || A->matrix_type!=LIS_MATRIX_CSR ||
           A->status<=LIS_MATRIX_ASSEMBLING || A->is_scaled || A->is_splited ||
           A->nprocs!=1 || scale!=LIS_SCALE_NONE)
        {
            LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"balanced correction requires unscaled assembled serial CSR, CG/FGMRES, Jacobi and a basis\n");
            return LIS_ERR_NOT_IMPLEMENTED;
        }
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
        /* Positive actual Jacobi storage is required even for manual stale
         * reuse. Full SPD of the physical operator is a caller contract. */
        if(!solver->precon || solver->precon->precon_type!=LIS_PRECON_TYPE_JACOBI ||
           !solver->precon->D || solver->precon->D->n!=A->n)
            return LIS_ERR_ILL_ARG;
        for(i=0;i<A->n;i++)
        {
            if(!isfinite((double)solver->precon->D->value[i]) ||
               !(solver->precon->D->value[i]>0))
            {
                LIS_SETERR1(LIS_BREAKDOWN,"balanced Jacobi inverse diagonal invalid at row %D\n",i);
                return LIS_BREAKDOWN;
            }
        }
#endif
    }
    if(k==0)
        return LIS_SUCCESS;

    /* Dense coarse indexing uses LIS_INT, including in the MPI path. */
    if((size_t)k>SIZE_MAX/sizeof(LIS_VECTOR) ||
       (size_t)k>SIZE_MAX/sizeof(LIS_INT) ||
       (size_t)k>SIZE_MAX/sizeof(LIS_SCALAR)/(size_t)k ||
       (uint64_t)k>(uint64_t)(sizeof(LIS_INT)==4?INT32_MAX:INT64_MAX)/(uint64_t)k)
        return LIS_OUT_OF_MEMORY;


    if(
        solver->near_nullspace==NULL)
    {
        return LIS_ERR_ILL_ARG;
    }


    /*
     * Stage 7B supports ordinary double-precision
     * coarse state. Quad/switch integration is handled
     * separately rather than silently truncating data.
     */
    if(
        solver->precision!=LIS_PRECISION_DOUBLE)
    {
        LIS_SETERR(
            LIS_ERR_NOT_IMPLEMENTED,
            "near-nullspace coarse setup currently requires double precision\n");

        return LIS_ERR_NOT_IMPLEMENTED;
    }


    if(
        scale!=LIS_SCALE_NONE
        &&
        scale!=LIS_SCALE_JACOBI
        &&
        scale!=LIS_SCALE_SYMM_DIAG)
    {
        return LIS_ERR_ILL_ARG;
    }


    for(i=0;i<k;i++)
    {
        if(
            !lis_solver_near_nullspace_matrix_compatible(
                solver->near_nullspace[i],
                A))
        {
            LIS_SETERR(
                LIS_ERR_ILL_ARG,
                "near-nullspace basis is incompatible with the effective operator\n");

            return LIS_ERR_ILL_ARG;
        }
    }


    if(
        scale==LIS_SCALE_SYMM_DIAG
        &&
        solver->d==NULL)
    {
        LIS_SETERR(
            LIS_ERR_ILL_ARG,
            "symmetric near-nullspace transformation requires scaling vector\n");

        return LIS_ERR_ILL_ARG;
    }


    coarse =
        (LIS_NEAR_NULLSPACE_COARSE)
        lis_malloc(
            sizeof(struct LIS_NEAR_NULLSPACE_COARSE_STRUCT),
            "lis_solver_near_nullspace_coarse_setup::coarse");


    if(coarse==NULL)
    {
        LIS_SETERR_MEM(
            sizeof(struct LIS_NEAR_NULLSPACE_COARSE_STRUCT));

        return LIS_OUT_OF_MEMORY;
    }


    coarse->dim = k;
    coarse->Z = NULL;
    coarse->AZ = NULL;
    coarse->E = NULL;
    coarse->LU = NULL;
    coarse->pivots = NULL;
    coarse->work = NULL;
    coarse->rhs = NULL;
    coarse->coeff = NULL;
    coarse->ready = LIS_FALSE;
    coarse->balanced = solver->near_nullspace_balanced;
    coarse->matrix = A;
    coarse->structure_generation = coarse->value_generation = 0;
    if(coarse->balanced)
    {
        err=lis_matrix_get_generation(A,&coarse->structure_generation,&coarse->value_generation);
        if(err)goto fail;
    }


    coarse->Z =
        (LIS_VECTOR *)
        lis_malloc(
            k*sizeof(LIS_VECTOR),
            "lis_solver_near_nullspace_coarse_setup::Z");


    if(coarse->Z)
    {
        for(i=0;i<k;i++)
            coarse->Z[i] = NULL;
    }


    coarse->AZ =
        (LIS_VECTOR *)
        lis_malloc(
            k*sizeof(LIS_VECTOR),
            "lis_solver_near_nullspace_coarse_setup::AZ");


    if(coarse->AZ)
    {
        for(i=0;i<k;i++)
            coarse->AZ[i] = NULL;
    }


    coarse->E =
        (LIS_SCALAR *)
        lis_malloc(
            k*k*sizeof(LIS_SCALAR),
            "lis_solver_near_nullspace_coarse_setup::E");


    coarse->LU =
        (LIS_SCALAR *)
        lis_malloc(
            k*k*sizeof(LIS_SCALAR),
            "lis_solver_near_nullspace_coarse_setup::LU");


    coarse->pivots =
        (LIS_INT *)
        lis_malloc(
            k*sizeof(LIS_INT),
            "lis_solver_near_nullspace_coarse_setup::pivots");


    coarse->rhs =
        (LIS_SCALAR *)
        lis_malloc(
            k*sizeof(LIS_SCALAR),
            "lis_solver_near_nullspace_coarse_setup::rhs");


    coarse->coeff =
        (LIS_SCALAR *)
        lis_malloc(
            k*sizeof(LIS_SCALAR),
            "lis_solver_near_nullspace_coarse_setup::coeff");


    if(
        coarse->Z==NULL
        ||
        coarse->AZ==NULL
        ||
        coarse->E==NULL
        ||
        coarse->LU==NULL
        ||
        coarse->pivots==NULL
        ||
        coarse->rhs==NULL
        ||
        coarse->coeff==NULL)
    {
        lis_solver_near_nullspace_coarse_free(
            coarse);

        return LIS_OUT_OF_MEMORY;
    }


    err =
        lis_vector_duplicate(
            A,
            &coarse->work);

    if(err)
        goto fail;


    n =
        A->n;


    for(i=0;i<k;i++)
    {
        err = lis_vector_duplicate(
            A,
            &coarse->Z[i]);

        if(err)
            goto fail;


        err = lis_vector_duplicate(
            A,
            &coarse->AZ[i]);

        if(err)
            goto fail;


        if(scale==LIS_SCALE_SYMM_DIAG)
        {
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for(l=0;l<n;l++)
            {
                /*
                 * For D*A*D:
                 *
                 *     x = D*y
                 *
                 * so a physical near-null vector z is
                 * represented in Krylov coordinates as
                 *
                 *     z_eff = D^-1 z.
                 */
                coarse->Z[i]->value[l] =
                    solver->near_nullspace[i]->value[l]
                    /
                    solver->d->value[l];
            }
        }
        else
        {
            err = lis_vector_copy(
                solver->near_nullspace[i],
                coarse->Z[i]);

            if(err)
                goto fail;
        }

#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
        if(coarse->balanced)
        {
            double norm=0.0;
            for(l=0;l<n;l++)norm=hypot(norm,(double)coarse->Z[i]->value[l]);
            if(!(norm>0.0) || !isfinite(norm))
            {
                err=LIS_BREAKDOWN;goto fail;
            }
            for(l=0;l<n;l++)coarse->Z[i]->value[l]/=norm;
        }
#endif
    }


    /*
     * Apply the effective operator to the complete near-nullspace basis.
     *
     * lis_matvec_block() preserves the scalar fallback for ordinary
     * matrix formats while allowing USER matrices to process the basis
     * in one native block callback.
     */
    err =
        lis_matvec_block(
            A,
            k,
            coarse->Z,
            coarse->AZ);

    if(err)
        goto fail;


    /*
     * Form the entire local block
     *
     *     E_local = Z^H * A * Z
     *
     * before any MPI communication.
     */
#ifdef _OPENMP
#pragma omp parallel for private(j,l,sum)
#endif
    for(i=0;i<k;i++)
    {
        for(j=0;j<k;j++)
        {
            sum = 0.0;


            for(l=0;l<n;l++)
            {
                sum +=
                    conj(coarse->Z[i]->value[l])
                    *
                    coarse->AZ[j]->value[l];
            }


            coarse->E[i*k+j] =
                sum;
        }
    }


#ifdef USE_MPI

    /*
     * One global synchronization for the whole
     * k-by-k coarse matrix, instead of k*k separate
     * lis_vector_dot() reductions.
     */
    MPI_Allreduce(
        coarse->E,
        coarse->LU,
        (int)(k*k),
        LIS_MPI_SCALAR,
        MPI_SUM,
        A->comm);


    for(i=0;i<k*k;i++)
    {
        coarse->E[i] =
            coarse->LU[i];
    }

#else

    for(i=0;i<k*k;i++)
    {
        coarse->LU[i] =
            coarse->E[i];
    }

#endif


    /*
     * In MPI builds LU currently contains the global E.
     * In serial builds it was copied directly above.
     */
#ifdef USE_MPI
    for(i=0;i<k*k;i++)
    {
        coarse->LU[i] =
            coarse->E[i];
    }
#endif


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
    if(coarse->balanced)
    {
        double operator_scale=0.0,row;
        LIS_INT entry;
        /* The maximum absolute CSR row sum bounds the physical
         * operator scale (also for duplicate stored entries). */
        for(i=0;i<n;i++)
        {
            row=0.0;
            for(entry=A->ptr[i];entry<A->ptr[i+1];entry++)
                row+=fabs(A->value[entry]);
            if(!isfinite(row))
            {
                LIS_SETERR(LIS_BREAKDOWN,"nonfinite balanced operator row norm\n");
                err=LIS_BREAKDOWN;goto fail;
            }
            if(row>operator_scale)operator_scale=row;
        }
        err=lis_balanced_coarse_factor(k,coarse->E,coarse->LU,operator_scale,n);
    }
    else
#endif
        err=lis_solver_near_nullspace_factor(k,coarse->LU,coarse->pivots);


    if(err)
        goto fail;


    coarse->ready =
        LIS_TRUE;


    solver->near_nullspace_coarse =
        coarse;


    return LIS_SUCCESS;


fail:

    lis_solver_near_nullspace_coarse_free(
        coarse);


    solver->near_nullspace_coarse =
        NULL;


    return err;
}
