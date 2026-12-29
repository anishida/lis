/* Copyright (C) 2005 The Scalable Software Infrastructure Project.
 *
 * Generic exact/near-nullspace candidate classification.
 */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <float.h>
#include <math.h>
#include <string.h>
#include <stdint.h>

#include "lislib.h"
#include "lis_nullspace_candidates.h"


static LIS_INT
lis_solver_candidate_vector_compatible(
    LIS_MATRIX A,
    LIS_VECTOR v)
{
    if(A==NULL || v==NULL)
        return LIS_FALSE;

    if(v->label!=LIS_LABEL_VECTOR)
        return LIS_FALSE;

    if(v->gn!=A->gn ||
       v->n!=A->n ||
       v->np!=A->np ||
       v->pad!=A->pad ||
       v->origin!=A->origin ||
       v->my_rank!=A->my_rank ||
       v->nprocs!=A->nprocs ||
       v->is!=A->is ||
       v->ie!=A->ie)
        return LIS_FALSE;

    return LIS_TRUE;
}


static void
lis_solver_candidate_destroy_array(
    LIS_VECTOR *vectors,
    LIS_INT count)
{
    LIS_INT i;

    if(vectors==NULL)
        return;

    for(i=0;i<count;i++)
    {
        if(vectors[i])
            lis_vector_destroy(vectors[i]);
    }

    lis_free(vectors);
}


static LIS_INT
lis_solver_candidate_append_copy(
    LIS_MATRIX A,
    LIS_VECTOR source,
    LIS_VECTOR *vectors,
    LIS_INT *count)
{
    LIS_VECTOR v;
    LIS_INT err;

    if(A==NULL || source==NULL || vectors==NULL || count==NULL)
        return LIS_ERR_ILL_ARG;

    v = NULL;

    err = lis_vector_duplicate(A,&v);
    if(err)
        return err;

    err = lis_vector_copy(source,v);
    if(err)
    {
        lis_vector_destroy(v);
        return err;
    }

    vectors[*count] = v;
    (*count)++;

    return LIS_SUCCESS;
}


static LIS_INT
lis_solver_candidate_orthogonalize(
    LIS_VECTOR vector,
    LIS_VECTOR basis[],
    LIS_INT rank,
    LIS_REAL *norm0,
    LIS_REAL *norm)
{
    LIS_INT i,pass,err;
    LIS_SCALAR alpha;

    err = lis_vector_nrm2(vector,norm0);
    if(err)
        return err;

    if(!isfinite((double)(*norm0)) || *norm0<=0.0)
    {
        *norm = 0.0;
        return LIS_SUCCESS;
    }

    for(pass=0;pass<2;pass++)
    {
        for(i=0;i<rank;i++)
        {
            err = lis_vector_dot(basis[i],vector,&alpha);
            if(err)
                return err;

            err = lis_vector_axpy(-alpha,basis[i],vector);
            if(err)
                return err;
        }
    }

    err = lis_vector_nrm2(vector,norm);
    if(err)
        return err;

    return LIS_SUCCESS;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_candidate_jacobi_pair"
static LIS_INT
lis_solver_candidate_jacobi_pair(
    LIS_VECTOR left_basis,
    LIS_VECTOR right_basis,
    LIS_VECTOR left_image,
    LIS_VECTOR right_image,
    LIS_VECTOR tmp_basis,
    LIS_VECTOR tmp_image,
    LIS_INT *changed)
{
    LIS_REAL alpha,beta,gabs,threshold;
    LIS_REAL zeta,t,c,s;
    LIS_SCALAR gamma,phase;
    LIS_INT err;

    err = lis_vector_nrm2(left_image,&alpha);
    if(err)
        return err;

    err = lis_vector_nrm2(right_image,&beta);
    if(err)
        return err;

    alpha *= alpha;
    beta *= beta;

    err = lis_vector_dot(left_image,right_image,&gamma);
    if(err)
        return err;

    gabs = (LIS_REAL)fabs(gamma);

    if(!isfinite((double)alpha) ||
       !isfinite((double)beta) ||
       !isfinite((double)gabs))
    {
        LIS_SETERR(
            LIS_BREAKDOWN,
            "nullspace candidate Jacobi state became non-finite\n");
        return LIS_BREAKDOWN;
    }

    if(alpha<=DBL_MIN || beta<=DBL_MIN || gabs<=DBL_MIN)
        return LIS_SUCCESS;

    threshold =
        (LIS_REAL)DBL_EPSILON
        *
        sqrt(alpha*beta);

    if(gabs<=threshold)
        return LIS_SUCCESS;

    /*
     * Rotate the right column by a unit phase so that the cross term
     * becomes real and nonnegative.  The following Jacobi rotation is
     * then the same stable real two-column update used by one-sided SVD.
     */
    phase = conj(gamma)/(LIS_SCALAR)gabs;

    err = lis_vector_scale(phase,right_basis);
    if(err)
        return err;

    err = lis_vector_scale(phase,right_image);
    if(err)
        return err;

    zeta =
        (beta-alpha)
        /
        ((LIS_REAL)2.0*gabs);

    t =
        copysign((LIS_REAL)1.0,zeta)
        /
        (fabs(zeta)+hypot((LIS_REAL)1.0,zeta));

    c =
        (LIS_REAL)1.0
        /
        sqrt((LIS_REAL)1.0+t*t);

    s = c*t;

    err = lis_vector_copy(left_basis,tmp_basis);
    if(err)
        return err;

    err = lis_vector_copy(left_image,tmp_image);
    if(err)
        return err;

    err = lis_vector_scale((LIS_SCALAR)c,left_basis);
    if(err)
        return err;

    err = lis_vector_axpy((LIS_SCALAR)(-s),right_basis,left_basis);
    if(err)
        return err;

    err = lis_vector_scale((LIS_SCALAR)c,right_basis);
    if(err)
        return err;

    err = lis_vector_axpy((LIS_SCALAR)s,tmp_basis,right_basis);
    if(err)
        return err;

    err = lis_vector_scale((LIS_SCALAR)c,left_image);
    if(err)
        return err;

    err = lis_vector_axpy((LIS_SCALAR)(-s),right_image,left_image);
    if(err)
        return err;

    err = lis_vector_scale((LIS_SCALAR)c,right_image);
    if(err)
        return err;

    err = lis_vector_axpy((LIS_SCALAR)s,tmp_image,right_image);
    if(err)
        return err;

    *changed = LIS_TRUE;

    return LIS_SUCCESS;
}


static LIS_INT
lis_solver_candidate_group_seen(
    const LIS_INT groups[],
    LIS_INT index)
{
    LIS_INT i;
    LIS_INT group;

    if(groups==NULL)
        return index>0 ? LIS_TRUE : LIS_FALSE;

    group = groups[index];

    for(i=0;i<index;i++)
    {
        if(groups[i]==group)
            return LIS_TRUE;
    }

    return LIS_FALSE;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_classify_nullspace_candidates"
LIS_INT
lis_solver_classify_nullspace_candidates(
    LIS_MATRIX A,
    LIS_SOLVER solver,
    LIS_INT nvec,
    LIS_VECTOR candidates[],
    const LIS_INT groups[],
    LIS_REAL operator_scale,
    LIS_REAL exact_tolerance,
    LIS_REAL near_tolerance,
    LIS_INT flags,
    LIS_NULLSPACE_CANDIDATE_DIAGNOSTICS *diagnostics)
{
    const LIS_REAL dependence_tol = (LIS_REAL)1.0e-12;
    const LIS_INT max_sweeps = 64;

    LIS_VECTOR *basis = NULL;
    LIS_VECTOR *image = NULL;
    LIS_VECTOR *exact = NULL;
    LIS_VECTOR *near = NULL;
    LIS_VECTOR *left = NULL;
    LIS_VECTOR tmp_basis = NULL;
    LIS_VECTOR tmp_image = NULL;
    LIS_VECTOR left_image = NULL;

    LIS_INT exact_count = 0;
    LIS_INT near_count = 0;
    LIS_INT left_count = 0;
    LIS_INT independent_count = 0;
    LIS_INT i,j,k,rank,sweep,changed,err;
    LIS_INT group;

    LIS_REAL norm0,norm,defect;
    LIS_REAL max_exact_defect = 0.0;
    LIS_REAL max_near_defect = 0.0;

    if(diagnostics)
        memset(diagnostics,0,sizeof(*diagnostics));

    if(A==NULL || solver==NULL || nvec<0)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid nullspace candidate arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    if(nvec==0)
    {
        err = lis_solver_clear_nullspace(solver);
        if(err)
            return err;

        err = lis_solver_clear_near_nullspace(solver);
        if(err)
            return err;

        err = lis_solver_clear_left_nullspace(solver);
        if(err)
            return err;

        return LIS_SUCCESS;
    }

    if(candidates==NULL ||
       !isfinite((double)operator_scale) ||
       operator_scale<=0.0 ||
       !isfinite((double)exact_tolerance) ||
       exact_tolerance<0.0 ||
       !isfinite((double)near_tolerance) ||
       near_tolerance<exact_tolerance)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid nullspace candidate configuration\n");
        return LIS_ERR_ILL_ARG;
    }

    for(i=0;i<nvec;i++)
    {
        if(!lis_solver_candidate_vector_compatible(A,candidates[i]))
        {
            LIS_SETERR(LIS_ERR_ILL_ARG,"nullspace candidate layout is incompatible with matrix\n");
            return LIS_ERR_ILL_ARG;
        }
    }

    if((uintmax_t)nvec>SIZE_MAX/sizeof(LIS_VECTOR))
        return LIS_OUT_OF_MEMORY;

    basis = (LIS_VECTOR *)lis_malloc(
        (size_t)nvec*sizeof(LIS_VECTOR),
        "lis_solver_classify_nullspace_candidates::basis");
    if(basis) memset(basis,0,(size_t)nvec*sizeof(LIS_VECTOR));
    image = (LIS_VECTOR *)lis_malloc(
        nvec*sizeof(LIS_VECTOR),
        "lis_solver_classify_nullspace_candidates::image");
    if(image) memset(image,0,(size_t)nvec*sizeof(LIS_VECTOR));
    exact = (LIS_VECTOR *)lis_malloc(
        nvec*sizeof(LIS_VECTOR),
        "lis_solver_classify_nullspace_candidates::exact");
    if(exact) memset(exact,0,(size_t)nvec*sizeof(LIS_VECTOR));
    near = (LIS_VECTOR *)lis_malloc(
        nvec*sizeof(LIS_VECTOR),
        "lis_solver_classify_nullspace_candidates::near");
    if(near) memset(near,0,(size_t)nvec*sizeof(LIS_VECTOR));
    left = (LIS_VECTOR *)lis_malloc(
        nvec*sizeof(LIS_VECTOR),
        "lis_solver_classify_nullspace_candidates::left");
    if(left) memset(left,0,(size_t)nvec*sizeof(LIS_VECTOR));

    if(basis==NULL || image==NULL || exact==NULL || near==NULL || left==NULL)
    {
        err = LIS_OUT_OF_MEMORY;
        goto cleanup;
    }

    err = lis_vector_duplicate(A,&tmp_basis);
    if(err)
        goto cleanup;

    err = lis_vector_duplicate(A,&tmp_image);
    if(err)
        goto cleanup;

    for(i=0;i<nvec;i++)
    {
        if(lis_solver_candidate_group_seen(groups,i))
            continue;

        group = groups ? groups[i] : 0;
        rank = 0;

        for(j=0;j<nvec;j++)
        {
            if(groups && groups[j]!=group)
                continue;

            if(!groups && i!=0)
                continue;

            err = lis_vector_duplicate(A,&basis[rank]);
            if(err)
                goto cleanup;

            err = lis_vector_copy(candidates[j],basis[rank]);
            if(err)
                goto cleanup;

            err = lis_solver_candidate_orthogonalize(
                basis[rank],basis,rank,&norm0,&norm);
            if(err)
                goto cleanup;

            if(!isfinite((double)norm0) ||
               norm0<=0.0 ||
               !isfinite((double)norm) ||
               norm<=dependence_tol*norm0)
            {
                lis_vector_destroy(basis[rank]);
                basis[rank] = NULL;
                continue;
            }

            err = lis_vector_scale(
                (LIS_SCALAR)((LIS_REAL)1.0/norm),
                basis[rank]);
            if(err)
                goto cleanup;

            err = lis_vector_duplicate(A,&image[rank]);
            if(err)
                goto cleanup;

            rank++;
        }

        independent_count += rank;

        if(rank<=0)
            continue;

        err = lis_matvec_block(A,rank,basis,image);
        if(err)
            goto cleanup;

        for(j=0;j<rank;j++)
        {
            err = lis_vector_scale(
                (LIS_SCALAR)((LIS_REAL)1.0/operator_scale),
                image[j]);
            if(err)
                goto cleanup;
        }

        for(sweep=0;sweep<max_sweeps;sweep++)
        {
            changed = LIS_FALSE;

            for(j=0;j<rank;j++)
            {
                for(k=j+1;k<rank;k++)
                {
                    err = lis_solver_candidate_jacobi_pair(
                        basis[j],basis[k],image[j],image[k],
                        tmp_basis,tmp_image,&changed);
                    if(err)
                        goto cleanup;
                }
            }

            if(!changed)
                break;
        }

        for(j=0;j<rank;j++)
        {
            LIS_INT is_exact;

            err = lis_vector_nrm2(image[j],&defect);
            if(err)
                goto cleanup;

            if(!isfinite((double)defect))
            {
                err = LIS_BREAKDOWN;
                LIS_SETERR(LIS_BREAKDOWN,"nullspace candidate defect is non-finite\n");
                goto cleanup;
            }

            is_exact = defect<=exact_tolerance;

            if(is_exact)
            {
                err = lis_solver_candidate_append_copy(
                    A,basis[j],exact,&exact_count);
                if(err)
                    goto cleanup;

                if(defect>max_exact_defect)
                    max_exact_defect = defect;
            }

            if((flags & LIS_NULLSPACE_CANDIDATE_BIND_NEAR) &&
               defect<=near_tolerance &&
               (is_exact==LIS_FALSE ||
                (flags & LIS_NULLSPACE_CANDIDATE_NEAR_INCLUDE_EXACT)))
            {
                err = lis_solver_candidate_append_copy(
                    A,basis[j],near,&near_count);
                if(err)
                    goto cleanup;

                if(defect>max_near_defect)
                    max_near_defect = defect;
            }
        }

        for(j=0;j<rank;j++)
        {
            if(basis[j])
            {
                lis_vector_destroy(basis[j]);
                basis[j] = NULL;
            }

            if(image[j])
            {
                lis_vector_destroy(image[j]);
                image[j] = NULL;
            }
        }
    }

    /*
     * Left and right nullspaces are independent for nonsymmetric
     * operators. Keep every right-exact vector selected above. When a
     * left basis is requested, classify the same application candidates
     * against A^H into separate storage instead of shrinking the right
     * basis. Applications with distinct physical left candidates can call
     * this routine separately for the adjoint-side candidate set.
     */
    if((flags & LIS_NULLSPACE_CANDIDATE_BIND_LEFT) && exact_count>0)
    {
        err = lis_vector_duplicate(A,&left_image);
        if(err)
            goto cleanup;

        for(i=0;i<exact_count;i++)
        {
            err = lis_matvech(A,exact[i],left_image);
            if(err)
                goto cleanup;

            err = lis_vector_nrm2(left_image,&defect);
            if(err)
                goto cleanup;

            defect /= operator_scale;

            if(isfinite((double)defect) && defect<=exact_tolerance)
            {
                err = lis_solver_candidate_append_copy(
                    A,exact[i],left,&left_count);
                if(err)
                    goto cleanup;
            }
        }
    }

    if(exact_count>0)
        err = lis_solver_set_nullspace(solver,exact_count,exact);
    else
        err = lis_solver_clear_nullspace(solver);

    if(err)
        goto cleanup;

    if(flags & LIS_NULLSPACE_CANDIDATE_BIND_NEAR)
    {
        if(near_count>0)
            err = lis_solver_set_near_nullspace(solver,near_count,near);
        else
            err = lis_solver_clear_near_nullspace(solver);
    }
    else
    {
        err = lis_solver_clear_near_nullspace(solver);
    }

    if(err)
        goto cleanup;

    if(flags & LIS_NULLSPACE_CANDIDATE_BIND_LEFT)
    {
        if(left_count>0)
            err = lis_solver_set_left_nullspace(solver,left_count,left);
        else
            err = lis_solver_clear_left_nullspace(solver);
    }
    else
    {
        err = lis_solver_clear_left_nullspace(solver);
    }

    if(err)
        goto cleanup;

    if(diagnostics)
    {
        diagnostics->input_count = nvec;
        diagnostics->independent_count = independent_count;
        diagnostics->exact_count = exact_count;
        diagnostics->near_count = near_count;
        diagnostics->left_exact_count = left_count;
        diagnostics->operator_scale = operator_scale;
        diagnostics->max_exact_defect = max_exact_defect;
        diagnostics->max_near_defect = max_near_defect;
    }

    err = LIS_SUCCESS;

cleanup:

    if(tmp_basis)
        lis_vector_destroy(tmp_basis);
    if(tmp_image)
        lis_vector_destroy(tmp_image);
    if(left_image)
        lis_vector_destroy(left_image);

    if(basis)
    {
        for(i=0;i<nvec;i++)
        {
            if(basis[i])
                lis_vector_destroy(basis[i]);
        }
        lis_free(basis);
    }

    if(image)
    {
        for(i=0;i<nvec;i++)
        {
            if(image[i])
                lis_vector_destroy(image[i]);
        }
        lis_free(image);
    }

    lis_solver_candidate_destroy_array(exact,nvec);
    lis_solver_candidate_destroy_array(near,nvec);
    lis_solver_candidate_destroy_array(left,nvec);

    return err;
}


#undef __FUNC__
#define __FUNC__ "lis_solver_prepare_amg_coarse_basis"
static LIS_INT lis_prepare_amg_candidates(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR candidates[],
    const LIS_INT groups[],LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics,size_t diagnostics_size,
    int require_full_rank,LIS_VECTOR **staged)
{
    LIS_AMG_BASIS_DIAGNOSTICS d;
    LIS_VECTOR *basis=NULL,v=NULL;
    LIS_INT i,j,group,capacity,err=LIS_SUCCESS;
    LIS_REAL norm0,norm,invnorm;

    if(A==NULL || solver==NULL || nvec<=0 || candidates==NULL ||
       A->gn<=0 || !isfinite((double)relative_tolerance) ||
       relative_tolerance<=0.0 || relative_tolerance>=1.0)
        return LIS_ERR_ILL_ARG;
    if(A->nprocs!=1 || A->n!=A->gn)
        return LIS_ERR_NOT_IMPLEMENTED;
    for(i=0;i<nvec;i++)
        if(!lis_solver_candidate_vector_compatible(A,candidates[i]) ||
           candidates[i]->precision!=LIS_PRECISION_DEFAULT ||
           candidates[i]->value==NULL)
            return LIS_ERR_ILL_ARG;

    if(diagnostics && diagnostics_size<LIS_AMG_BASIS_DIAGNOSTICS_V1_SIZE)
        return LIS_ERR_ILL_ARG;
    memset(&d,0,sizeof(d));
    d.struct_size=(uint32_t)sizeof(d);
    d.version=LIS_AMG_BASIS_DIAGNOSTICS_VERSION;
    d.input_count=nvec;
    capacity=nvec<A->gn?nvec:A->gn;
    if((size_t)capacity>((size_t)-1)/sizeof(*basis))
        return LIS_OUT_OF_MEMORY;
    basis=(LIS_VECTOR *)lis_malloc((size_t)capacity*sizeof(*basis),
                                   "lis_solver_prepare_amg_coarse_basis::basis");
    if(basis==NULL) return LIS_OUT_OF_MEMORY;

    for(i=0;i<nvec;i++)
    {
        if(lis_solver_candidate_group_seen(groups,i))
            continue;
        group=groups?groups[i]:0;
        d.group_count++;
        for(j=0;j<nvec;j++)
        {
            if(groups && groups[j]!=group) continue;
            if(!groups && i!=0) continue;
            err=lis_vector_duplicate(A,&v);
            if(err) goto done;
            err=lis_vector_copy(candidates[j],v);
            if(err) goto done;
            err=lis_solver_candidate_orthogonalize(
                v,basis,d.accepted_count,&norm0,&norm);
            if(err) goto done;
            if(!isfinite((double)norm0) || !isfinite((double)norm))
            {
                err=LIS_ERR_ILL_ARG;
                goto done;
            }
            if(norm0<=0.0)
                d.zero_count++;
            else if(d.accepted_count==capacity || norm/norm0<=relative_tolerance)
                d.dependent_count++;
            else
            {
                invnorm=(LIS_REAL)1.0/norm;
                if(!isfinite((double)invnorm) || invnorm<=0.0)
                {
                    err=LIS_BREAKDOWN;
                    goto done;
                }
                err=lis_vector_scale((LIS_SCALAR)invnorm,v);
                if(err) goto done;
                basis[d.accepted_count++]=v;
                v=NULL;
            }
            if(v)
            {
                lis_vector_destroy(v);
                v=NULL;
            }
        }
    }

    /* Appending a snapshot must never drop an existing mode or reset
     * the sequence when the additional column is redundant. */
    if(require_full_rank && d.accepted_count!=nvec)goto done;
    if(d.accepted_count==0)
    {
        if(diagnostics) memcpy(diagnostics,&d,diagnostics_size<sizeof(d)?diagnostics_size:sizeof(d));
        err=LIS_BREAKDOWN;
        goto done;
    }
    if(staged){
        *staged=basis;
        return LIS_SUCCESS;
    }
    err=lis_solver_set_amg_coarse_basis(solver,d.accepted_count,basis);
    if(!err && diagnostics) memcpy(diagnostics,&d,diagnostics_size<sizeof(d)?diagnostics_size:sizeof(d));
done:
    if(v) lis_vector_destroy(v);
    lis_solver_candidate_destroy_array(basis,d.accepted_count);
    return err;
}

LIS_INT lis_solver_prepare_amg_coarse_basis_ex(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR candidates[],
    const LIS_INT groups[],LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics,size_t diagnostics_size)
{
    return lis_prepare_amg_candidates(A,solver,nvec,candidates,groups,
        relative_tolerance,diagnostics,diagnostics_size,0,NULL);
}

LIS_INT lis_solver_prepare_amg_coarse_basis(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_INT nvec,LIS_VECTOR candidates[],
    const LIS_INT groups[],LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    return lis_solver_prepare_amg_coarse_basis_ex(A,solver,nvec,candidates,
        groups,relative_tolerance,diagnostics,LIS_AMG_BASIS_DIAGNOSTICS_V1_SIZE);
}

/* Form a reproducible tangent frame using the coordinate axis least
 * aligned with the normal. Scale before normalizing to avoid overflow. */
static int lis_amg_shell_frame(const double *normal,double *n,double *u,double *v)
{
    int i,k=0;
    double scale=0,norm;
    for(i=0;i<3;i++){
        if(!isfinite(normal[i]))return 0;
        scale=fmax(scale,(fabs)(normal[i]));
        if((fabs)(normal[i])<(fabs)(normal[k]))k=i;
    }
    if(!scale)return 0;
    for(i=0;i<3;i++)n[i]=normal[i]/scale;
    norm=hypot(hypot(n[0],n[1]),n[2]);
    for(i=0;i<3;i++)n[i]/=norm;
    for(i=0;i<3;i++)u[i]=(i==k)-n[k]*n[i];
    norm=hypot(hypot(u[0],u[1]),u[2]);
    for(i=0;i<3;i++)u[i]/=norm;
    for(i=0;i<3;i++)v[i]=n[(i+1)%3]*u[(i+2)%3]-n[(i+2)%3]*u[(i+1)%3];
    return 1;
}

#undef __FUNC__
#define __FUNC__ "lis_prepare_elastic_basis"
static LIS_INT lis_prepare_elastic_basis(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,
    const double *reference_xyz,const double *normal,LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    LIS_VECTOR modes[9]={NULL};
    double n[3]={0},u[3]={0},v[3]={0};
    LIS_INT count=normal?9:6;
    double origin[3]={0,0,0},r[3];
    LIS_INT i,k,err=LIS_ERR_ILL_ARG;
    int32_t axis;
    int64_t node;
    size_t off;

    if(!A || !solver || A->label!=LIS_LABEL_MATRIX ||
       A->n<=0 || node_count<=0 || !xyz || !equation_node || !dof_class ||
       (uint64_t)node_count>SIZE_MAX/(3*sizeof(double)) ||
       !isfinite((double)relative_tolerance) ||
       relative_tolerance<=0 || relative_tolerance>=1)
        return LIS_ERR_ILL_ARG;
    if(A->nprocs!=1 || A->n!=A->gn)return LIS_ERR_NOT_IMPLEMENTED;
    if(reference_xyz)
        for(k=0;k<3;k++)
        {
            if(!isfinite(reference_xyz[k]))return LIS_ERR_ILL_ARG;
            origin[k]=reference_xyz[k];
        }

    if(normal && !lis_amg_shell_frame(normal,n,u,v))return LIS_ERR_ILL_ARG;
    /* Validate mapping and all referenced coordinates before allocation. */
    for(i=0;i<A->n;i++)
    {
        axis=dof_class[i];
        if(axis==LIS_AMG_DOF_EXCLUDED)continue;
        node=equation_node[i];
        if(axis<0 || axis>(normal?LIS_AMG_DOF_TZ:LIS_AMG_DOF_RZ) || node<0 || node>=node_count)
            return LIS_ERR_ILL_ARG;
        off=3*(size_t)node;
        for(k=0;k<3;k++)
            if(!isfinite(xyz[off+k]) || !isfinite(xyz[off+k]-origin[k]))
                return LIS_ERR_ILL_ARG;
    }
    for(k=0;k<count;k++)
    {
        err=lis_vector_duplicate(A,&modes[k]);
        if(err)goto done;
        err=lis_vector_set_all((LIS_SCALAR)0,modes[k]);
        if(err)goto done;
    }
    for(i=0;i<A->n;i++)
    {
        axis=dof_class[i];
        if(axis==LIS_AMG_DOF_EXCLUDED)continue;
        if(axis>=LIS_AMG_DOF_RX)
        {
            modes[axis]->value[i]=(LIS_SCALAR)1;
            continue;
        }
        modes[axis]->value[i]=(LIS_SCALAR)1;
        off=3*(size_t)equation_node[i];
        for(k=0;k<3;k++)r[k]=xyz[off+k]-origin[k];
        /* u = omega x r: rows correspond to TX, TY, TZ. */
        switch(axis)
        {
        case LIS_AMG_DOF_TX:
            modes[LIS_AMG_DOF_RY]->value[i]=(LIS_SCALAR)r[2];
            modes[LIS_AMG_DOF_RZ]->value[i]=(LIS_SCALAR)-r[1];
            break;
        case LIS_AMG_DOF_TY:
            modes[LIS_AMG_DOF_RX]->value[i]=(LIS_SCALAR)-r[2];
            modes[LIS_AMG_DOF_RZ]->value[i]=(LIS_SCALAR)r[0];
            break;
        case LIS_AMG_DOF_TZ:
            modes[LIS_AMG_DOF_RX]->value[i]=(LIS_SCALAR)r[1];
            modes[LIS_AMG_DOF_RY]->value[i]=(LIS_SCALAR)-r[0];
            break;
        }
        if(normal){
            double x=0,y=0,z=0,bend[3];
            for(k=0;k<3;k++){
                x+=u[k]*r[k];y+=v[k]*r[k];z+=n[k]*r[k];
            }
            /* w*n - z*grad(w) for w=x*x/2, y*y/2, x*y. */
            bend[0]=x*(0.5*x*n[axis]-z*u[axis]);
            bend[1]=y*(0.5*y*n[axis]-z*v[axis]);
            bend[2]=x*y*n[axis]-z*(y*u[axis]+x*v[axis]);
            for(k=0;k<3;k++){
                if(!isfinite(bend[k])){err=LIS_ERR_ILL_ARG;goto done;}
                modes[6+k]->value[i]=(LIS_SCALAR)bend[k];
            }
        }
    }
    err=lis_solver_prepare_amg_coarse_basis(A,solver,count,modes,NULL,
        relative_tolerance,diagnostics);
    if(!err && !normal && node_count<=INT32_MAX)
    {
        /* The same mapping tells smoothed-aggregation MFAMG which equations
         * belong together, also where constraints removed some of them. */
        LIS_INT *node_map=(LIS_INT *)lis_malloc((size_t)A->n*sizeof(LIS_INT),
            "lis_solver_prepare_amg_rigid_body_basis::node_map");
        if(!node_map)err=LIS_OUT_OF_MEMORY;
        else
        {
            for(i=0;i<A->n;i++)
                node_map[i]=dof_class[i]==LIS_AMG_DOF_EXCLUDED?-1:(LIS_INT)equation_node[i];
            err=lis_solver_set_mfamg_node_map(solver,A->n,node_map);
            lis_free(node_map);
        }
    }
done:
    for(k=0;k<count;k++)if(modes[k])lis_vector_destroy(modes[k]);
    return err;
}

LIS_INT lis_solver_prepare_amg_rigid_body_basis(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,
    const double *reference_xyz,LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    return lis_prepare_elastic_basis(A,solver,node_count,xyz,equation_node,dof_class,
                                     reference_xyz,NULL,relative_tolerance,diagnostics);
}

LIS_INT lis_solver_prepare_amg_shell_basis(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,
    const double *reference_xyz,const double *normal,LIS_REAL relative_tolerance,
    LIS_AMG_BASIS_DIAGNOSTICS *diagnostics)
{
    if(!normal)return LIS_ERR_ILL_ARG;
    return lis_prepare_elastic_basis(A,solver,node_count,xyz,equation_node,dof_class,
                                     reference_xyz,normal,relative_tolerance,diagnostics);
}

#undef __FUNC__
#define __FUNC__ "lis_solver_enrich_mfamg_basis"
LIS_INT lis_solver_enrich_mfamg_basis(
    LIS_MATRIX A,LIS_SOLVER solver,LIS_VECTOR correction,
    LIS_INT iteration_budget,LIS_INT max_modes,LIS_REAL relative_tolerance)
{
    LIS_VECTOR candidates[16],*basis;
    LIS_UNSIGNED_INT structure,values;
    LIS_INT i,dim,err;

    if(!A || !solver || !correction || iteration_budget<1 ||
       max_modes<1 || max_modes>16 || !isfinite((double)relative_tolerance) ||
       relative_tolerance<=0 || relative_tolerance>=1 ||
       solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->mfamg_smoothed_aggregation<=0)
        return LIS_ERR_ILL_ARG;
    dim=lis_solver_amg_basis_dim(solver);
    if(dim<=0)return LIS_ERR_ILL_ARG;
    if(dim>=max_modes || solver->retcode!=LIS_SUCCESS ||
       solver->iter<=iteration_budget)return LIS_SUCCESS;

    /* Only learn from the just-completed sequence solve. A stale or
     * uncertified result must not influence the next hierarchy. */
    if(solver->A!=A || solver->xx!=correction ||
       solver->sequence_precon_matrix!=A)return LIS_ERR_ILL_ARG;
    err=lis_matrix_get_generation(A,&structure,&values);
    if(err)return err;
    if(structure!=solver->sequence_precon_structure_generation)return LIS_ERR_ILL_ARG;
    if(!solver->sequence_true_residual_valid)return LIS_SUCCESS;
    /* Compare with the matrix solved. The hierarchy may be older when a
     * reuse policy kept it. */
    if(values!=solver->sequence_solved_value_generation)return LIS_ERR_ILL_ARG;
    if(!isfinite((double)solver->sequence_true_relative_residual) ||
       !isfinite((double)solver->tol) || solver->tol<=0 ||
       solver->sequence_true_relative_residual>solver->tol)return LIS_SUCCESS;

    basis=lis_solver_amg_basis_vectors(solver);
    for(i=0;i<dim;i++)candidates[i]=basis[i];
    candidates[dim]=correction;
    return lis_prepare_amg_candidates(A,solver,dim+1,candidates,NULL,
        relative_tolerance,NULL,0,1,NULL);
}

/* Methods whose sequence solve is certified and that use MFAMG as it is. */
static int lis_mfamg_trial_solver(LIS_INT method)
{
    return method==LIS_SOLVER_CG || method==LIS_SOLVER_GMRES ||
        method==LIS_SOLVER_FGMRES || method==LIS_SOLVER_GCRODR ||
        method==LIS_SOLVER_FGCRODR;
}

/* Retire what depends on the basis: the hierarchy and recycled directions. */
static LIS_INT lis_mfamg_trial_retire(LIS_SOLVER s)
{
    LIS_INT err=lis_solver_sequence_precon_destroy(s),e;
    e=lis_gcrodr_clear_recycle(s);if(!err)err=e;
    e=lis_fgcrodr_clear_recycle(s);if(!err)err=e;
    return err;
}

static int lis_mfamg_trial_certified(LIS_SOLVER s)
{
    return s->retcode==LIS_SUCCESS && s->sequence_true_residual_valid &&
        isfinite((double)s->sequence_true_relative_residual) &&
        s->sequence_true_relative_residual<=(LIS_REAL)s->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN];
}

#undef __FUNC__
#define __FUNC__ "lis_solve_sequence_mfamg_trial"
LIS_INT lis_solve_sequence_mfamg_trial(
    LIS_MATRIX A,LIS_VECTOR b,LIS_VECTOR x,LIS_SOLVER solver,
    LIS_VECTOR snapshot,LIS_REAL relative_tolerance,LIS_INT iteration_limit,
    double seconds_limit,LIS_INT *outcome)
{
    LIS_VECTOR candidates[16],*old,*trial=NULL,initial=NULL;
    LIS_INT i,dim,err,cleanup,status;
    double start,elapsed;

    if(!A || !solver || !outcome || !snapshot || !x || !b || b==x ||
       !lis_solver_candidate_vector_compatible(A,x) ||
       !lis_solver_candidate_vector_compatible(A,b) ||
       !x->value || !b->value || x->precision!=LIS_PRECISION_DEFAULT ||
       b->precision!=LIS_PRECISION_DEFAULT || iteration_limit<0 ||
       !isfinite(seconds_limit) || seconds_limit<0 ||
       !lis_mfamg_trial_solver(solver->options[LIS_OPTIONS_SOLVER]) ||
       solver->options[LIS_OPTIONS_PRECON]!=LIS_PRECON_TYPE_MFAMG ||
       solver->options[LIS_OPTIONS_SCALE]!=LIS_SCALE_NONE ||
       solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT ||
       solver->mfamg_smoothed_aggregation<=0 || solver->setup ||
       solver->monitor || solver->convergence || solver->nullspace_dim ||
       solver->left_nullspace_dim ||
       !isfinite((double)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]) ||
       (LIS_REAL)solver->params[LIS_PARAMS_RESID-LIS_OPTIONS_LEN]<=0)
        return LIS_ERR_ILL_ARG;
    dim=solver->amg_coarse_basis_dim;
    if(dim<1 || dim>=16)return LIS_ERR_ILL_ARG;
    old=solver->amg_coarse_basis;
    for(i=0;i<dim;i++)candidates[i]=old[i];
    candidates[dim]=snapshot;
    *outcome=LIS_MFAMG_TRIAL_SKIPPED;
    start=lis_wtime();
    err=lis_prepare_amg_candidates(A,solver,dim+1,candidates,NULL,
        relative_tolerance,NULL,0,1,&trial);
    if(err)return err;
    if(!trial)goto original;

    /* Own both bases until the trial is decided. Rollback never allocates
     * replacement columns, even after a failed hierarchy build. */
    err=lis_vector_duplicate(A,&initial);
    if(!err)err=lis_vector_copy(x,initial);
    if(!err)err=lis_mfamg_trial_retire(solver);
    if(err)goto done;
    solver->amg_coarse_basis=trial;
    solver->amg_coarse_basis_dim=dim+1;
    err=lis_solve_sequence(A,b,x,solver);
    elapsed=lis_wtime()-start;
    status=err?err:solver->retcode;
    if(!err && lis_mfamg_trial_certified(solver) &&
       (!iteration_limit || solver->iter<=iteration_limit) &&
       (!seconds_limit || (elapsed>=0 && elapsed<=seconds_limit))){
        *outcome=LIS_MFAMG_TRIAL_ACCEPTED;
        lis_solver_candidate_destroy_array(old,dim);
        trial=NULL;
        goto done;
    }

    /* Preserve solve diagnostics when only the cost limit was exceeded. */
    cleanup=lis_mfamg_trial_retire(solver);
    solver->amg_coarse_basis=old;
    solver->amg_coarse_basis_dim=dim;
    *outcome=LIS_MFAMG_TRIAL_RESTORED;
    if(cleanup){if(!err)err=cleanup;goto done;}
    if(!err && lis_mfamg_trial_certified(solver))goto done;
    if(status!=LIS_SUCCESS && status!=LIS_MAXITER && status!=LIS_BREAKDOWN)
        goto done;
    err=lis_vector_copy(initial,x);
    if(err)goto done;
    *outcome=LIS_MFAMG_TRIAL_RETRIED;
original:
    err=lis_solve_sequence(A,b,x,solver);
    if(!err && solver->retcode==LIS_SUCCESS && !lis_mfamg_trial_certified(solver)){
        solver->retcode=LIS_BREAKDOWN;
        solver->sequence_diag_final_retcode=LIS_BREAKDOWN;
    }
done:
    if(initial)lis_vector_destroy(initial);
    lis_solver_candidate_destroy_array(trial,dim+1);
    return err;
}
