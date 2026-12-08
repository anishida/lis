/* Generic solver/preconditioner capability queries. */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include "lislib.h"
#include "lis_solver_capabilities.h"

#undef __FUNC__
#define __FUNC__ "lis_solver_get_effective_preconditioner"
LIS_INT
lis_solver_get_effective_preconditioner(
    LIS_SOLVER solver,
    LIS_INT *precon_type,
    LIS_INT *nested)
{
    LIS_INT outer;
    LIS_INT inner;

    if(solver==NULL || precon_type==NULL || nested==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid effective preconditioner query\n");
        return LIS_ERR_ILL_ARG;
    }

    outer = solver->options[LIS_OPTIONS_PRECON];
    if(outer!=LIS_PRECON_TYPE_HYBRID)
    {
        *precon_type = outer;
        *nested = LIS_FALSE;
        return LIS_SUCCESS;
    }

    inner = solver->options[LIS_OPTIONS_PPRECON];
    if(inner==LIS_PRECON_TYPE_HYBRID)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "recursive Hybrid preconditioner composition is not supported\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    if(inner==LIS_PRECON_TYPE_KKT)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"KKT Schur is not supported inside Hybrid");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    /* Hybrid has no independent composite option scope. Match its
     * constructor rather than advertising an unusable leaf. */
    if(inner==LIS_PRECON_TYPE_MFAMG_ILUTP)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "MFAMG_ILUTP is not supported inside Hybrid\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    *precon_type = inner;
    *nested = LIS_TRUE;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_get_effective_capabilities"
LIS_INT
lis_solver_get_effective_capabilities(
    LIS_SOLVER solver,
    LIS_INT *capabilities)
{
    LIS_INT nsolver;
    LIS_INT precon_type;
    LIS_INT nested;
    LIS_INT caps;
    LIS_INT err;

    if(solver==NULL || capabilities==NULL)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid solver capability query\n");
        return LIS_ERR_ILL_ARG;
    }

    nsolver = solver->options[LIS_OPTIONS_SOLVER];
    err = lis_solver_get_effective_preconditioner(
        solver,&precon_type,&nested);
    if(err) return err;

    caps = 0;

    if(nsolver==LIS_SOLVER_FGMRES ||
       nsolver==LIS_SOLVER_FGCRODR)
    {
        caps |= LIS_SOLVER_CAP_FLEXIBLE_PRECON;
    }

    if(nsolver==LIS_SOLVER_GCRODR ||
       nsolver==LIS_SOLVER_FGCRODR)
    {
        caps |= LIS_SOLVER_CAP_RECYCLING;
    }

    /* MFAMG_ILUTP owns an MFAMG child and requires the same
     * caller-supplied near-nullspace basis as standalone MFAMG. */
    if(precon_type==LIS_PRECON_TYPE_MFAMG ||
       precon_type==LIS_PRECON_TYPE_MFAMG_ILUTP)
    {
        caps |= LIS_SOLVER_CAP_NEAR_NULLSPACE;
    }

    if(nested)
    {
        caps |= LIS_SOLVER_CAP_NESTED_PRECON;
    }

    *capabilities = caps;
    return LIS_SUCCESS;
}

/*
 * Configuration-only nullspace preflight, mirroring the compatibility
 * conditions consumed by lis_solve_kernel().  Do not silently change the
 * requested algorithm or discard any application nullspace vectors.
 */
#undef __FUNC__
#define __FUNC__ "lis_solver_check_nullspace_configuration"
LIS_INT
lis_solver_check_nullspace_configuration(
    LIS_SOLVER solver,
    LIS_INT *issues)
{
    LIS_INT nsolver,precon_type,scale,precision,flags=0;

    if(solver==NULL || issues==NULL)
        return LIS_ERR_ILL_ARG;

    nsolver=solver->options[LIS_OPTIONS_SOLVER];
    precon_type=solver->options[LIS_OPTIONS_PRECON];
    scale=solver->options[LIS_OPTIONS_SCALE];
    precision=solver->options[LIS_OPTIONS_PRECISION];

    if(solver->nullspace_dim>0)
    {
        if(nsolver!=LIS_SOLVER_GMRES &&
           nsolver!=LIS_SOLVER_FGMRES &&
           nsolver!=LIS_SOLVER_GCRODR &&
           nsolver!=LIS_SOLVER_FGCRODR)
            flags |= LIS_NULLSPACE_CONFIG_EXACT_SOLVER;
        if(scale!=LIS_SCALE_NONE)
            flags |= LIS_NULLSPACE_CONFIG_EXACT_SCALE;
        if(precision!=LIS_PRECISION_DEFAULT)
            flags |= LIS_NULLSPACE_CONFIG_EXACT_PRECISION;
    }

    if(solver->near_nullspace_balanced)
    {
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
        flags |= LIS_NULLSPACE_CONFIG_NEAR_COMBINATION;
#else
        if(sizeof(LIS_SCALAR)!=8 || solver->near_nullspace_dim<=0 ||
           solver->nullspace_dim || solver->left_nullspace_dim ||
           (nsolver!=LIS_SOLVER_CG && nsolver!=LIS_SOLVER_FGMRES) ||
           precon_type!=LIS_PRECON_TYPE_JACOBI || scale!=LIS_SCALE_NONE ||
           solver->options[LIS_OPTIONS_ADDS] ||
           solver->precon_half_mode!=LIS_PRECON_HALF_OFF)
            flags |= LIS_NULLSPACE_CONFIG_NEAR_COMBINATION;
#endif
        if(precision!=LIS_PRECISION_DOUBLE)
            flags |= LIS_NULLSPACE_CONFIG_NEAR_PRECISION;
    }
    else if(solver->near_nullspace_dim>0 ||
       (solver->amg_coarse_basis_dim>0 &&
        (precon_type==LIS_PRECON_TYPE_MFAMG ||
         precon_type==LIS_PRECON_TYPE_MFAMG_ILUTP ||
         (precon_type==LIS_PRECON_TYPE_HYBRID &&
          solver->options[LIS_OPTIONS_PPRECON]==LIS_PRECON_TYPE_MFAMG))))
    {
        if(nsolver!=LIS_SOLVER_FGMRES &&
           nsolver!=LIS_SOLVER_FGCRODR &&
           precon_type!=LIS_PRECON_TYPE_MFAMG)
            flags |= LIS_NULLSPACE_CONFIG_NEAR_COMBINATION;
        if(precision!=LIS_PRECISION_DOUBLE)
            flags |= LIS_NULLSPACE_CONFIG_NEAR_PRECISION;
    }

    *issues=flags;
    return LIS_SUCCESS;
}

/* Read-only application queries; never expose solver-owned storage. */
LIS_INT lis_solver_get_near_nullspace_dim(LIS_SOLVER solver,LIS_INT *dim)
{
    if(solver==NULL || dim==NULL) return LIS_ERR_ILL_ARG;
    *dim=solver->near_nullspace_dim;
    return LIS_SUCCESS;
}

LIS_INT lis_solver_get_mfamg_contact_configuration(
    LIS_SOLVER solver,LIS_INT *enabled,LIS_INT *nlocal)
{
    if(solver==NULL || enabled==NULL || nlocal==NULL)
        return LIS_ERR_ILL_ARG;
    *enabled=solver->mfamg_contact_aware;
    *nlocal=solver->mfamg_contact_partition_n;
    return LIS_SUCCESS;
}

LIS_INT lis_solver_compare_mfamg_contact_partition(
    LIS_SOLVER solver,LIS_INT nlocal,const LIS_INT *partition,LIS_INT *equal)
{
    LIS_INT i;
    if(solver==NULL || equal==NULL || nlocal<0 ||
       (nlocal>0 && partition==NULL) ||
       (nlocal==0 && partition!=NULL))
        return LIS_ERR_ILL_ARG;
    *equal=LIS_FALSE;
    if(nlocal!=solver->mfamg_contact_partition_n)
        return LIS_SUCCESS;
    if(nlocal>0 && solver->mfamg_contact_partition==NULL)
        return LIS_ERR_ILL_ARG;
    for(i=0;i<nlocal;i++)
        if(partition[i]!=solver->mfamg_contact_partition[i])
            return LIS_SUCCESS;
    *equal=LIS_TRUE;
    return LIS_SUCCESS;
}
