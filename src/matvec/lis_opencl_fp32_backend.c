/* Copyright (C) 2005 The Scalable Software Infrastructure Project. All rights reserved.

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions are met:
   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.
   3. Neither the name of the project nor the names of its contributors 
      may be used to endorse or promote products derived from this software 
      without specific prior written permission.

   THIS SOFTWARE IS PROVIDED BY THE SCALABLE SOFTWARE INFRASTRUCTURE PROJECT
   ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE SCALABLE SOFTWARE INFRASTRUCTURE
   PROJECT BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
   OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
   POSSIBILITY OF SUCH DAMAGE.
*/

#ifdef HAVE_CONFIG_H
	#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
	#include "lis_config_win.h"
#endif
#endif

#include <stdio.h>
#include <stdlib.h>
#ifdef HAVE_MALLOC_H
        #include <malloc.h>
#endif
#include <string.h>
#include <math.h>
#include <stdint.h> /* SIZE_MAX */
#include <limits.h> /* INT_MAX, LLONG_MAX */
#ifdef USE_SSE2
	#include <emmintrin.h>
#endif
#ifdef _OPENMP
	#include <omp.h>
#endif
#ifdef USE_MPI
	#include <mpi.h>
#endif
#include "lislib.h"

#if defined(LIS_ENABLE_OPENCL) && \
    !defined(_COMPLEX) && !defined(USE_COMPLEX) && \
    !defined(_LONG__DOUBLE) && !defined(_LONG__LONG)
#include "lis_opencl_fp32_bridge.h"
#include "lis_opencl_fp32_backend.h"
void lis_opencl_fp32_finalize_cache(void) { lis_fp32_cache_clear(); }
#ifdef USE_MPI
#include "lis_opencl_fp32_mpi.h"
int lis_opencl_fp32_mpi_recycle_dispatch(LIS_SOLVER solver,int mode,int fixed,const double *diagonal,
    int budget,int target,int old,const double *const *seed,const double *const *seedw,
    double **w,double **z,double **c,int *count,int *updates,int *rejects,int *iterations,double *residual)
{
    lis_fp32_mpi_export snap={0};
    snap.target=target;snap.old=old;snap.fixed=fixed;snap.seed=seed;snap.seedw=seedw;
    snap.w=w;snap.z=z;snap.c=c;snap.count=count;snap.updates=updates;snap.rejects=rejects;
    return lis_opencl_fp32_mpi_trial_ex(solver,fixed?2:3,mode,diagonal,budget,iterations,residual,&snap);
}
int lis_opencl_fp32_mpi_dispatch(LIS_SOLVER solver,int method,int mode,const double *diagonal,
    int budget,int *iterations,double *residual)
{
    return lis_opencl_fp32_mpi_trial(solver,method,mode,diagonal,budget,iterations,residual);
}
#else
int lis_opencl_fp32_serial_recycle_dispatch(LIS_SOLVER solver,int mode,int fixed,const double *diagonal,
    int budget,int target,int old,const double *const *seed,const double *const *seedw,
    double **w,double **z,double **c,int *count,int *updates,int *rejects,int *iterations,double *residual)
{
    LIS_MATRIX A=solver->A;
    extern int lis_opencl_harmonic_select(int,int,const double *,const double *,int,double *);
    return lis_opencl_fp32_recycle_certified(mode,fixed,A->n,A->nnz,A->ptr,A->index,A->value,
        solver->b->value,diagonal,solver->x->value,solver->bnrm,solver->tol,budget,
        solver->options[LIS_OPTIONS_RESTART],target,old,seed,seedw,w,z,c,count,updates,rejects,
        iterations,residual,lis_opencl_harmonic_select);
}

int lis_opencl_fp32_serial_dispatch(LIS_SOLVER solver,int method,int precision,const double *diagonal,
    int budget,int *iterations,double *residual)
{
    LIS_MATRIX A=solver->A;
    int precon=solver->options[LIS_OPTIONS_PRECON];
    int ilu=method!=0 && (precon==LIS_PRECON_TYPE_ILU || precon==LIS_PRECON_TYPE_ILUT);
    int amg=method==3 && precon==LIS_PRECON_TYPE_MFAMG,accepted;
    LIS_ILUTP_DISJOINT_EXPORT v={0};
    lis_opencl_fp32_ilu ip={0};lis_opencl_fp32_amg ap={0};lis_opencl_mfamg_view view;
    extern int lis_opencl_mfamg_export(LIS_SOLVER,lis_opencl_mfamg_view *);
    if(precision<1 || precision>2)return 0;
    if(ilu) {
        LIS_PRECON pc=solver->precon;
        if(pc && pc->ilut_ras) {
            if(!solver->ilut_ras_view || getenv("LIS_OPENCL_DEVICES") ||
               lis_ilutp_ras_export_disjoint(solver,&v))return 0;
            ip.n=v.n;ip.count[0]=v.L->nnz;ip.count[1]=v.U->nnz;
            ip.index[0]=v.L->index;ip.index[1]=v.U->index;
            ip.value[0]=v.L->value;ip.value[1]=v.U->value;
            ip.diagonal=v.diag;ip.perm=v.perm;ip.colperm=v.colperm;
            ip.row_scale=v.row_scale;ip.col_scale=v.col_scale;
            if(lis_opencl_verbose())
                fprintf(stderr,"LIS OpenCL: direct RAS FP32 factor snapshot domains=%d epoch=%llu\n",
                    (int)v.domains,(unsigned long long)v.factor_epoch);
        } else {
#ifdef _OPENMP
        if(omp_get_max_threads()!=1)return 0;
#endif
        if(!pc->L || !pc->U || !pc->D || pc->L->n!=A->n || pc->U->n!=A->n || pc->D->n!=A->n ||
           pc->L->bs!=1 || pc->U->bs!=1 || pc->ilut_ras || (pc->bptr && pc->L->factor_blocks!=1) || pc->half || pc->ilut_apply_active ||
           solver->ilut_schur || (pc->ilutp_symbolic_factor && !pc->ilutp_symbolic_valid) ||
           (!!pc->ilutp_fp32_l!=!!pc->ilutp_fp32_u) || (pc->ilutp_fp32_l && !pc->ilut_perm)) return 0;
        ip.n=A->n;ip.count[0]=pc->L->nnz;ip.count[1]=pc->U->nnz;
        ip.index[0]=pc->L->index;ip.index[1]=pc->U->index;
        ip.value[0]=pc->L->value;ip.value[1]=pc->U->value;
        ip.diagonal=pc->D->value;ip.perm=pc->ilut_perm;ip.colperm=pc->ilutp_colperm;
        ip.row_scale=pc->ilut_row_scale;ip.col_scale=pc->ilut_col_scale;
        ip.packed[0]=pc->ilutp_fp32_l;ip.packed[1]=pc->ilutp_fp32_u;
        }
    }
    if(amg) {
        if(!lis_opencl_mfamg_export(solver,&view) || view.sa)return 0;
        ap.view=&view;
    }

    accepted=lis_opencl_fp32_certified_trial_ex(precision,method,
        A->n,A->nnz,A->ptr,A->index,A->value,solver->b->value,diagonal,solver->x->value,
        solver->bnrm,solver->tol,budget,solver->options[LIS_OPTIONS_RESTART],iterations,residual,
        ilu?(void *)&ip:amg?(void *)&ap:NULL,ilu?lis_fp32_ilu_setup:amg?lis_fp32_amg_setup:NULL,
        ilu?lis_fp32_ilu_apply:amg?lis_fp32_amg_apply:NULL,ilu?lis_fp32_ilu_drop:amg?lis_fp32_amg_drop:NULL);
    lis_ilutp_ras_export_disjoint_destroy(&v);
    return accepted;
}

#endif
#endif
