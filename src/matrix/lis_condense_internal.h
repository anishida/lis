/* Shared by the condensation core, its LIS layer and lis_gesolve_buckling_condensed(). */
#ifndef LIS_CONDENSE_INTERNAL_H
#define LIS_CONDENSE_INTERNAL_H
#include "lis_condense_lis.h"
const lis_sc_plan *lis_sc_plan_internal(const lis_sc_lis_session *session);
void lis_sc_blocks_internal(const lis_sc_plan *plan,lis_sc_blocks *blocks,double *pivot_tolerance);
/* w vectors stored by row; z has w*lis_sc_internal_dofs(plan) entries. */
lis_sc_status lis_sc_block_forward_internal(const lis_sc_plan *plan,int w,const double *r,double *z,double *g);
lis_sc_status lis_sc_block_backward_internal(const lis_sc_plan *plan,int w,const double *u,double *z,double *x);
#endif
