/* Rigid body modes by part, and their classification as nullspace. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "lislib.h"
#include "lis_nullspace_candidates.h"

/* Numbers of the parts in the order of the first equation; -1: none. */
static LIS_INT lis_rb_number(LIS_INT n,const LIS_INT *part,const int32_t *dof,LIS_INT *number,LIS_INT limit,LIS_INT *count)
{
    LIS_INT seen[LIS_RIGID_BODY_MAX_PARTS],i,k;
    *count=0;
    for(i=0;i<n;i++)
    {
        number[i]=-1;
        if(dof[i]==LIS_AMG_DOF_EXCLUDED || (part && part[i]<0))continue;
        for(k=0;k<*count && part && seen[k]!=part[i];k++);
        if(k==*count)
        {
            if(k==limit)return LIS_ERR_NOT_IMPLEMENTED;
            seen[k]=part?part[i]:0;
            ++*count;
        }
        number[i]=part?k:0;
    }
    return LIS_SUCCESS;
}

/* Two passes of modified Gram-Schmidt against the count modes before v. 1: independent. */
static LIS_INT lis_rb_orthonormalize(LIS_VECTOR *before,LIS_INT count,LIS_VECTOR v,int *independent)
{
    LIS_REAL first,norm;
    LIS_SCALAR dot;
    LIS_INT err,j;
    int pass;
    *independent=0;
    err=lis_vector_nrm2(v,&first);
    if(err || first==0)return err;
    if(!isfinite((double)first))return LIS_ERR_ILL_ARG;
    for(pass=0;pass<2;pass++)for(j=0;j<count;j++)
    {
        err=lis_vector_dot(before[j],v,&dot);
        if(!err)err=lis_vector_axpy(-dot,before[j],v);
        if(err)return err;
    }
    err=lis_vector_nrm2(v,&norm);
    if(err)return err;
    if(!(norm>(LIS_REAL)1e-10*first))return LIS_SUCCESS;
    *independent=1;
    return lis_vector_scale((LIS_SCALAR)(1/norm),v);
}

#undef __FUNC__
#define __FUNC__ "lis_rigid_body_modes"
LIS_INT lis_rigid_body_modes(
    LIS_MATRIX A,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,const LIS_INT *part,
    LIS_INT max_modes,LIS_VECTOR modes[],LIS_INT group[],LIS_INT *mode_count)
{
    LIS_INT *number=NULL,n,parts,p,i,start,total=0,err;
    int k,mode,independent;
    if(mode_count)*mode_count=0;
    if(!A || A->label!=LIS_LABEL_MATRIX || A->n<1 || node_count<1 ||
       (uint64_t)node_count>SIZE_MAX/(3*sizeof(double)) || !xyz || !equation_node || !dof_class ||
       !modes || !mode_count || max_modes<1)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid rigid body arguments\n");
        return LIS_ERR_ILL_ARG;
    }
    if(A->nprocs!=1 || A->n!=A->gn)return LIS_ERR_NOT_IMPLEMENTED;
    n=A->n;
    for(i=0;i<max_modes;i++)modes[i]=NULL;
    for(i=0;i<n;i++)
    {
        if(dof_class[i]==LIS_AMG_DOF_EXCLUDED || (part && part[i]<0))continue;
        if(dof_class[i]<LIS_AMG_DOF_TX || dof_class[i]>LIS_AMG_DOF_RZ || equation_node[i]<0 || equation_node[i]>=node_count)
            return LIS_ERR_ILL_ARG;
        for(k=0;k<3;k++)if(!isfinite(xyz[3*(size_t)equation_node[i]+k]))return LIS_ERR_ILL_ARG;
    }
    number=(LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"lis_rigid_body_modes::number");
    if(!number)return LIS_OUT_OF_MEMORY;
    err=lis_rb_number(n,part,dof_class,number,LIS_RIGID_BODY_MAX_PARTS,&parts);
    for(p=0;p<parts && !err;p++)
    {
        double center[3]={0,0,0},size=0;
        LIS_INT count=0;
        for(i=0;i<n;i++)if(number[i]==p)
        {
            for(k=0;k<3;k++)center[k]+=xyz[3*(size_t)equation_node[i]+k];
            count++;
        }
        for(k=0;k<3;k++)center[k]/=(double)count;
        for(i=0;i<n;i++)if(number[i]==p)
            for(k=0;k<3;k++)size=fmax(size,fabs(xyz[3*(size_t)equation_node[i]+k]-center[k]));
        if(!isfinite(size)){err=LIS_ERR_ILL_ARG;break;}
        if(!(size>0))size=1;
        start=total;
        for(mode=0;mode<6 && !err;mode++)
        {
            LIS_VECTOR v=NULL;
            err=lis_vector_duplicate(A,&v);
            if(!err)err=lis_vector_set_all((LIS_SCALAR)0,v);
            for(i=0;i<n && !err;i++)
            {
                const int axis=(int)dof_class[i],a=mode-3;
                const double *r;
                if(number[i]!=p)continue;
                r=xyz+3*(size_t)equation_node[i];
                if(mode<3)v->value[i]=axis==mode;
                else if(axis>=LIS_AMG_DOF_RX)v->value[i]=axis==mode ? (LIS_SCALAR)(1/size) : (LIS_SCALAR)0;
                else if(axis==(a+1)%3)v->value[i]=(LIS_SCALAR)(-(r[(a+2)%3]-center[(a+2)%3])/size);
                else if(axis==(a+2)%3)v->value[i]=(LIS_SCALAR)((r[(a+1)%3]-center[(a+1)%3])/size);
            }
            independent=0;
            if(!err)err=lis_rb_orthonormalize(modes+start,total-start,v,&independent);
            if(!err && independent && total==max_modes)err=LIS_ERR_ILL_ARG;
            if(!err && independent)
            {
                if(group)group[total]=p;
                modes[total++]=v;
            }
            else if(v)lis_vector_destroy(v);
        }
    }
    lis_free(number);
    if(err)
    {
        for(i=0;i<total;i++){lis_vector_destroy(modes[i]);modes[i]=NULL;}
        LIS_SETERR(err,"rigid body modes: too many parts or modes, or invalid geometry\n");
        return err;
    }
    *mode_count=total;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_solver_bind_rigid_body_nullspace"
LIS_INT lis_solver_bind_rigid_body_nullspace(
    LIS_MATRIX A,LIS_SOLVER solver,int64_t node_count,const double *xyz,
    const int64_t *equation_node,const int32_t *dof_class,const LIS_INT *part,
    LIS_REAL exact_tolerance,LIS_REAL near_tolerance,LIS_REAL rhs_tolerance,LIS_INT flags,
    LIS_RIGID_BODY_DIAGNOSTICS *diagnostics)
{
    LIS_VECTOR *modes=NULL;
    LIS_INT group[6*LIS_RIGID_BODY_MAX_PARTS],count=0,i,err;
    LIS_RIGID_BODY_DIAGNOSTICS d;
    if(diagnostics)memset(diagnostics,0,sizeof(*diagnostics));
    if(!A || !solver || !isfinite((double)rhs_tolerance) || !(rhs_tolerance>=0))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid rigid body arguments\n");
        return LIS_ERR_ILL_ARG;
    }
    memset(&d,0,sizeof(d));
    err=lis_matrix_get_inf_norm(A,&d.operator_norm);
    if(err)return err;
    if(!isfinite((double)d.operator_norm) || !(d.operator_norm>0))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"the matrix is zero or not finite\n");
        return LIS_ERR_ILL_ARG;
    }
    modes=(LIS_VECTOR *)lis_malloc(6*LIS_RIGID_BODY_MAX_PARTS*sizeof(*modes),"lis_solver_bind_rigid_body_nullspace::modes");
    if(!modes)return LIS_OUT_OF_MEMORY;
    err=lis_rigid_body_modes(A,node_count,xyz,equation_node,dof_class,part,
                             6*LIS_RIGID_BODY_MAX_PARTS,modes,group,&count);
    if(!err && !count)
    {
        err=lis_solver_clear_nullspace(solver);
        if(!err)err=lis_solver_clear_near_nullspace(solver);
        if(!err)err=lis_solver_clear_left_nullspace(solver);
    }
    else if(!err && part)
    {
        /* All together: a motion of several parts can be free although none of them is. */
        err=lis_solver_classify_nullspace_candidates(A,solver,count,modes,NULL,d.operator_norm,
                exact_tolerance,near_tolerance,flags,&d.classifier);
        d.part_count=count?group[count-1]+1:0;
        d.candidate_count=count;
    }
    else if(!err)
    {
        LIS_COMPONENT_NULLSPACE_DIAGNOSTICS c;
        memset(&c,0,sizeof(c));
        err=lis_solver_classify_component_nullspace_candidates(A,solver,count,modes,(LIS_REAL)0,d.operator_norm,
                exact_tolerance,near_tolerance,flags,&c);
        d.part_count=c.component_count;
        d.candidate_count=c.localized_candidate_count;
        d.classifier=c.classifier;
    }
    for(i=0;i<count;i++)lis_vector_destroy(modes[i]);
    lis_free(modes);
    if(!err)err=lis_solver_set_rhs_compatibility_tolerance(solver,rhs_tolerance);
    if(!err)err=lis_solver_set_rhs_compatibility_policy(solver,
        d.classifier.left_exact_count>0 ? LIS_RHS_POLICY_PROJECT : LIS_RHS_POLICY_ASSUME_COMPATIBLE);
    if(!err && diagnostics)*diagnostics=d;
    return err;
}
