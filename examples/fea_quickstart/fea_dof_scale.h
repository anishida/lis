/* Optional DOF-class diagonal preconditioning helper, LIS BSD license.
 * No LIS dependency. C99. */
#ifndef FEA_DOF_SCALE_H
#define FEA_DOF_SCALE_H
#include <stddef.h>
#include <math.h>

#define FEA_DOF_MAX_CLASSES 16

/* Compute a fixed positive inverse diagonal for SPD systems. Each
 * class gets the reciprocal of its maximum positive diagonal entry.
 * class_id is supplied by the FE application, not inferred from rows.
 * Typical classes: translations, rotations, or separate physical fields.
 * Empty classes are permitted. Returns 1 for invalid/unrepresentable
 * inputs; output is unchanged on failure. Arrays may not overlap.
 * invdiag corresponds to D^2 in D A D y = D b, x = D y. */
static inline int fea_dof_inverse_diagonal(size_t n,size_t nclass,
    const unsigned char *class_id,const double *diagonal,double *invdiag)
{
    size_t i;
    double max_diag[FEA_DOF_MAX_CLASSES]={0};
    double inv[FEA_DOF_MAX_CLASSES]={0};
    if(!n || !nclass || nclass>FEA_DOF_MAX_CLASSES ||
       !class_id || !diagonal || !invdiag)return 1;
    for(i=0;i<n;i++){
        unsigned char k=class_id[i];
        double d=diagonal[i];
        if(k>=nclass || !isfinite(d) || !(d>0))return 1;
        if(d>max_diag[k])max_diag[k]=d;
    }
    for(i=0;i<nclass;i++){
        if(max_diag[i]==0)continue;
        inv[i]=1.0/max_diag[i];
        if(!isfinite(inv[i]) || !(inv[i]>0))return 1;
    }
    for(i=0;i<n;i++)invdiag[i]=inv[class_id[i]];
    return 0;
}
#endif
