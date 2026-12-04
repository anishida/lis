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
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <string.h>
#include <stdarg.h>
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

/***************************************
 * Conjugate Gradient Method           *
 ***************************************
 x(0)=(1,...,1)^T 
 x(0)=x(0)/||x(0)||_2
 ***************************************
 for k=0,1,...
   mu=<x(k),x(k)>/<x(k),A*x(k)>
   r=x(k)-mu*A*x(k)
   w=M^-1*r
   use Rayleigh-Ritz method for I-mu*A on span {w,x(k),x(k-1)}
   x(k+1)=Ritz vector correspoinding to the smallest Ritz value
 ***************************************/

#define NWORK 6
#undef __FUNC__
#define __FUNC__ "lis_ecg_check_params"
LIS_INT lis_ecg_check_params(LIS_ESOLVER esolver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_ecg_malloc_work"
LIS_INT lis_ecg_malloc_work(LIS_ESOLVER esolver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;

	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_ecg_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( esolver->eprecision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(esolver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,esolver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	esolver->worklen = worklen;
	esolver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_ecg"
LIS_INT lis_ecg(LIS_ESOLVER esolver)
{
  LIS_Comm comm;  
  LIS_INT err;
  LIS_MATRIX A;
  LIS_VECTOR x;
  LIS_SCALAR lambda;
  LIS_INT emaxiter;
  LIS_REAL tol;
  LIS_INT iter,iter3,output;
  LIS_REAL nrm2,resid,resid3,cert_resid;
  LIS_SCALAR oshift,ishift;
  LIS_VECTOR r,w,p,Aw,Ax,Ap;
  LIS_SCALAR *A3,*B3,*W3,*v3,*A3v3,*B3v3,*z3,*q3,*B3z3,mu3;
  LIS_SOLVER solver = NULL;
  LIS_PRECON precon = NULL;
  double time,itime,ptime,p_c_time,p_i_time;
  LIS_INT nsol,precon_type;
  char solvername[128],preconname[128];

  LIS_DEBUG_FUNC_IN;

  comm = LIS_COMM_WORLD;

  A = esolver->A;
  x = esolver->x;
  if (esolver->options[LIS_EOPTIONS_INITGUESS_ONES] ) 
    {
      lis_vector_set_all(1.0,x);
    }

  emaxiter = esolver->options[LIS_EOPTIONS_MAXITER];
  tol = esolver->params[LIS_EPARAMS_RESID - LIS_EOPTIONS_LEN]; 
  output = esolver->options[LIS_EOPTIONS_OUTPUT];
#ifdef _COMPLEX
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN] + esolver->params[LIS_EPARAMS_SHIFT_IM - LIS_EOPTIONS_LEN] * _Complex_I;
#else
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN];
#endif	
  ishift = esolver->ishift;

  if ( esolver->ishift != 0.0 ) oshift = ishift;
  if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, oshift);

  if( output )
    {
#ifdef _COMPLEX
      lis_printf(comm,"shift                 : (%e, %e)\n", (double)creal(oshift), (double)cimag(oshift));
#else  
      lis_printf(comm,"shift                 : %e\n", oshift);
#endif
    }

  A3 = (LIS_SCALAR *)lis_malloc(3*3*sizeof(LIS_SCALAR), "lis_ecg::A3");
  B3 = (LIS_SCALAR *)lis_malloc(3*3*sizeof(LIS_SCALAR), "lis_ecg::B3");
  W3 = (LIS_SCALAR *)lis_malloc(3*3*sizeof(LIS_SCALAR), "lis_ecg::W3");
  v3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_ecg::v3");
  z3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_ecg::z3");
  q3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_ecg::q3");
  A3v3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_ecg::A3v3");
  B3v3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_ecg::B3v3");
  B3z3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_ecg::B3z3");

  r = esolver->work[0];
  w = esolver->work[1];
  p = esolver->work[2];
  Ax = esolver->work[3];
  Aw = esolver->work[4];
  Ap = esolver->work[5];
      
  ptime = 0;
  iter = 0;
  if(!A3 || !B3 || !W3 || !v3 || !z3 || !q3 || !A3v3 || !B3v3 || !B3z3)
    { err = LIS_ERR_OUT_OF_MEMORY; goto callback_failure; }

  lis_vector_nrm2(x,&nrm2);
  if( !lis_esolver_is_valid_norm(nrm2) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid Conjugate Gradient initial vector norm\n");
      esolver->retcode = LIS_BREAKDOWN;
      if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
      lis_free(A3); lis_free(B3); lis_free(W3);
      lis_free(v3); lis_free(z3); lis_free(q3);
      lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lis_vector_scale(1.0/nrm2,x);
  err = lis_matvec(A,x,Ax);
  if(err) goto callback_failure;

  err = lis_solver_create(&solver);
  if(err) goto callback_failure;
  err = lis_solver_set_option("-i cg -p none",solver);
  if(err) goto callback_failure;
  err = lis_solver_set_optionC(solver);
  if(err) goto callback_failure;
  lis_solver_get_solver(solver, &nsol);
  lis_solver_get_precon(solver, &precon_type);
  lis_solver_get_solvername(nsol, solvername);
  lis_solver_get_preconname(precon_type, preconname);

  if( output )
    {
      lis_printf(comm,"linear solver         : %s\n", solvername);
      lis_printf(comm,"preconditioner        : %s\n", preconname);
    }

  /* p=A^-1*x */
  err = lis_solve(A,x,p,solver);
  if(!err)
    {
      lis_solver_get_status(solver,&err);
      /* Preserve the legacy numerical-status policy for built-in operators. */
      if(lis_callback_scope_status()) err=lis_callback_scope_status();
      else if( A->matrix_type!=LIS_MATRIX_USER && A->matrix_type!=LIS_MATRIX_OPERATOR &&
          solver->options[LIS_OPTIONS_PRECON]<LIS_PRECON_TYPE_USERDEF &&
          (err==LIS_MAXITER || err==LIS_BREAKDOWN) ) err = LIS_SUCCESS;
    }
  if(err) goto callback_failure;
  lis_vector_copy(x,Ap);

  err = lis_precon_create(solver,&precon);
  if(err) { precon = NULL; goto callback_failure; }
  solver->precon = precon;

  iter=0;
  while (iter<emaxiter)
    {
      iter=iter+1;

      /* mu=<x,x>/<x,A*x>, where mu=1/lambda */
      lis_vector_dot(x,Ax,&lambda);
      if( !lis_esolver_is_valid_denominator(lambda) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Gradient Rayleigh denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }

      /* r=x-mu*A*x */
      lis_vector_axpyz(-1.0/lambda,Ax,x,r); 
      lis_vector_nrm2(r,&nrm2);
 
      /* convergence check */
      resid = nrm2;

      if (resid<tol)
        {
          /*
           * Certify the candidate against the original, unshifted
           * eigenproblem. Aw and w are scratch here and are overwritten
           * before they are needed by the next iteration.
           */
          if ( oshift != 0.0 )
            lis_matrix_shift_diagonal(A, -oshift);

          err = lis_esolver_standard_residual(
                  A, x, lambda + oshift,
                  Aw, w, &cert_resid);

          if ( oshift != 0.0 )
            lis_matrix_shift_diagonal(A, oshift);

          if(err) goto callback_failure;

          resid = cert_resid;
        }
      if( output )
	{
	  if( output & LIS_EPRINT_MEM ) esolver->rhistory[iter] = resid;
	  if( output & LIS_EPRINT_OUT ) lis_print_rhistory(comm,iter,resid);
	}
      if (resid<tol) break;  

      /* w=M^-1*r */
      time = lis_wtime();
      err = lis_psolve(solver,r,w);
      ptime += lis_wtime() - time;
      if(err) goto callback_failure;
      lis_vector_nrm2(w,&nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Gradient preconditioned vector norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lis_vector_scale(1.0/nrm2,w);
      err = lis_matvec(A,w,Aw);
      if(err) goto callback_failure;

      /* Rayleigh-Ritz method for I-mu*A on span {w,x(k),x(k-1)} */

      /* solve eigenproblem A_3*x=lambda*B_3*x, 
         where A_3 and B_3 are matrices of size 3*3 */
      lis_vector_dot(w,Aw,&A3[0]);
      lis_vector_dot(x,Aw,&A3[3]);
      lis_vector_dot(p,Aw,&A3[6]);
      /* (w,A*x)=(x,A*w), where A is symmetric */
      A3[1]=A3[3];
      lis_vector_dot(x,Ax,&A3[4]);
      lis_vector_dot(p,Ax,&A3[7]);
      A3[2]=A3[6];
      A3[5]=A3[7];
      lis_vector_dot(p,Ap,&A3[8]);

      lis_vector_dot(w,w,&B3[0]);
      lis_vector_dot(x,w,&B3[3]);
      lis_vector_dot(p,w,&B3[6]);
      B3[1]=B3[3];
      lis_vector_dot(x,x,&B3[4]);
      lis_vector_dot(p,x,&B3[7]);
      B3[2]=B3[6];
      B3[5]=B3[7];
      lis_vector_dot(p,p,&B3[8]);

      /* compute eigenvector v_3 of size 3 using inverse iteration */
      lis_array_set_all(3,1.0,v3);
      iter3=0;
      while (iter3<emaxiter)
	{
	  iter3=iter3+1;
	  lis_array_nrm2(3,v3,&nrm2);
	  if( !lis_esolver_is_valid_norm(nrm2) )
	    {
	      LIS_SETERR(LIS_BREAKDOWN,
	              "invalid Conjugate Gradient local Ritz vector norm\n");
	      esolver->retcode = LIS_BREAKDOWN;
	      lis_precon_destroy(precon);
	      lis_solver_destroy(solver);
	      if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
	      lis_free(A3); lis_free(B3); lis_free(W3);
	      lis_free(v3); lis_free(z3); lis_free(q3);
	      lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
	      LIS_DEBUG_FUNC_OUT;
	      return LIS_BREAKDOWN;
	    }
	  lis_array_scale(3,1.0/nrm2,v3);
	  lis_array_matvec(3,B3,v3,B3v3,LIS_INS_VALUE);
	  lis_array_solve(3,A3,B3v3,z3,W3);
	  lis_array_dot(3,B3v3,z3,&mu3);
	  lis_array_axpyz(3,-mu3,B3v3,z3,q3);
	  lis_array_nrm2(3,q3,&resid3); 
	  if (resid3<tol) break;   
	  lis_array_copy(3,z3,v3);
	}

      /* update x and p */
      lis_vector_scale(v3[0],w);  
      lis_vector_axpy(v3[2],p,w);
      lis_vector_xpay(w,v3[1],x);
      lis_vector_copy(w,p);

      /* update A*x and A*p */      
      lis_vector_scale(v3[0],Aw);  
      lis_vector_axpy(v3[2],Ap,Aw);
      lis_vector_xpay(Aw,v3[1],Ax);
      lis_vector_copy(Aw,Ap);
      
      /* compute Ritz vector x corresponding to the smallest Ritz value */
      lis_vector_nrm2(x,&nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Gradient Ritz vector norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lis_vector_scale(1.0/nrm2,x);
      lis_vector_scale(1.0/nrm2,Ax);      
      
      lis_vector_nrm2(p,&nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Gradient search direction norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lis_vector_scale(1.0/nrm2,p);
      lis_vector_scale(1.0/nrm2,Ap);
      
    }


  esolver->iter[0]    = iter;
  esolver->resid[0]   = resid;
  esolver->evalue[0]  = lambda + oshift;

  lis_solver_get_timeex(solver,&time,&itime,&ptime,&p_c_time,&p_i_time);
  esolver->ptime = ptime;
  esolver->itime = solver->itime;
  esolver->p_c_time = solver->p_c_time;
  esolver->p_i_time = solver->p_i_time;

  lis_precon_destroy(precon);
  lis_solver_destroy(solver);

  if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);

  lis_free(A3);
  lis_free(B3);
  lis_free(W3);
  lis_free(v3);
  lis_free(z3);
  lis_free(q3);
  lis_free(A3v3);
  lis_free(B3v3);
  lis_free(B3z3);

  if (resid<tol) 
    {
      esolver->retcode = LIS_SUCCESS;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_SUCCESS;
    }
  else
    {
      esolver->retcode = LIS_MAXITER;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_MAXITER;
    }
callback_failure:
  esolver->retcode = err;
  esolver->iter[0] = iter>0 ? iter-1 : 0;
  esolver->resid[0] = NAN;
  esolver->evalue[0] = (LIS_SCALAR)NAN;
  esolver->ptime = ptime;
  if(precon) lis_precon_destroy(precon);
  if(solver) lis_solver_destroy(solver);
  if( oshift != 0.0 ) lis_matrix_shift_diagonal(A,-oshift);
  lis_free(A3); lis_free(B3); lis_free(W3);
  lis_free(v3); lis_free(z3); lis_free(q3);
  lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
  LIS_DEBUG_FUNC_OUT;
  return err;
}

/*****************************************
 * Generalized Conjugate Gradient Method *
 *****************************************
 x(0)=(1,...,1)^T 
 x(0)=x(0)/||x(0)||_2
 *****************************************
 for k=0,1,...
   mu=<B*x(k),B*x(k)>/<B*x(k),A*x(k)>
   r=B*x(k)-mu*A*x(k)
   w=M^-1*r
   use Rayleigh-Ritz method for B-mu*A on span {w,x(k),x(k-1)}
   x(k+1)=Ritz vector correspoinding to the smallest Ritz value
*******************************************/

#undef NWORK
#define NWORK 9
#undef __FUNC__
#define __FUNC__ "lis_egcg_check_params"
LIS_INT lis_egcg_check_params(LIS_ESOLVER esolver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_egcg_malloc_work"
LIS_INT lis_egcg_malloc_work(LIS_ESOLVER esolver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;

	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_egcg_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( esolver->eprecision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(esolver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,esolver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	esolver->worklen = worklen;
	esolver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_egcg"
LIS_INT lis_egcg(LIS_ESOLVER esolver)
{
  LIS_Comm comm;  
  LIS_INT err;
  LIS_MATRIX A,B;
  LIS_VECTOR x;
  LIS_SCALAR lambda;
  LIS_INT emaxiter;
  LIS_REAL tol;
  LIS_INT iter,iter3,output;
  LIS_REAL nrm2,resid,resid3,cert_resid;
  LIS_SCALAR oshift,ishift;
  LIS_VECTOR r,w,p,Aw,Ax,Ap,Bw,Bx,Bp;
  LIS_SCALAR BxBx,*A3,*B3,*W3,*v3,*A3v3,*B3v3,*z3,*q3,*B3z3,mu3;
  LIS_SOLVER solver = NULL;
  LIS_PRECON precon = NULL;
  double time,itime,ptime,p_c_time,p_i_time;
  LIS_INT nsol,precon_type;
  char solvername[128],preconname[128];

  LIS_DEBUG_FUNC_IN;

  comm = LIS_COMM_WORLD;

  A = esolver->A;
  B = esolver->B;
  x = esolver->x;
  if (esolver->options[LIS_EOPTIONS_INITGUESS_ONES] ) 
    {
      lis_vector_set_all(1.0,x);
    }

  emaxiter = esolver->options[LIS_EOPTIONS_MAXITER];
  tol = esolver->params[LIS_EPARAMS_RESID - LIS_EOPTIONS_LEN]; 
  output  = esolver->options[LIS_EOPTIONS_OUTPUT];
#ifdef _COMPLEX
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN] + esolver->params[LIS_EPARAMS_SHIFT_IM - LIS_EOPTIONS_LEN] * _Complex_I;
#else
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN];
#endif	
  ishift = esolver->ishift;

  if ( esolver->ishift != 0.0 ) oshift = ishift;
  if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, oshift);

  if( output )
    {
#ifdef _COMPLEX
      lis_printf(comm,"shift                 : (%e, %e)\n", (double)creal(oshift), (double)cimag(oshift));
#else  
      lis_printf(comm,"shift                 : %e\n", (double)oshift);
#endif
    }

  A3 = (LIS_SCALAR *)lis_malloc(3*3*sizeof(LIS_SCALAR), "lis_egcg::A3");
  B3 = (LIS_SCALAR *)lis_malloc(3*3*sizeof(LIS_SCALAR), "lis_egcg::B3");
  W3 = (LIS_SCALAR *)lis_malloc(3*3*sizeof(LIS_SCALAR), "lis_egcg::W3");
  v3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_egcg::v3");
  z3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_egcg::z3");
  q3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_egcg::q3");
  A3v3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_egcg::A3v3");
  B3v3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_egcg::B3v3");
  B3z3 = (LIS_SCALAR *)lis_malloc(3*sizeof(LIS_SCALAR), "lis_egcg::B3z3");

  r = esolver->work[0];
  w = esolver->work[1];
  p = esolver->work[2];
  Ax = esolver->work[3];
  Aw = esolver->work[4];
  Ap = esolver->work[5];
  Bx = esolver->work[6];
  Bw = esolver->work[7];
  Bp = esolver->work[8];
      
  ptime = 0;
  iter = 0;
  if(!A3 || !B3 || !W3 || !v3 || !z3 || !q3 || !A3v3 || !B3v3 || !B3z3)
    { err = LIS_ERR_OUT_OF_MEMORY; goto callback_failure; }

  lis_vector_nrm2(x,&nrm2);
  if( !lis_esolver_is_valid_norm(nrm2) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid generalized Conjugate Gradient initial vector norm\n");
      esolver->retcode = LIS_BREAKDOWN;
      if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
      lis_free(A3); lis_free(B3); lis_free(W3);
      lis_free(v3); lis_free(z3); lis_free(q3);
      lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lis_vector_scale(1.0/nrm2,x);
  err = lis_matvec(A,x,Ax);
  if(err) goto callback_failure;
  err = lis_matvec(B,x,Bx);
  if(err) goto callback_failure;

  err = lis_solver_create(&solver);
  if(err) goto callback_failure;
  err = lis_solver_set_option("-i cg -p none",solver);
  if(err) goto callback_failure;
  err = lis_solver_set_optionC(solver);
  if(err) goto callback_failure;
  lis_solver_get_solver(solver, &nsol);
  lis_solver_get_precon(solver, &precon_type);
  lis_solver_get_solvername(nsol, solvername);
  lis_solver_get_preconname(precon_type, preconname);

  if( output )
    {
      lis_printf(comm,"linear solver         : %s\n", solvername);
      lis_printf(comm,"preconditioner        : %s\n", preconname);
    }

  /* p=A^-1*x */
  err = lis_solve(A,x,p,solver);
  if(!err)
    {
      lis_solver_get_status(solver,&err);
      /* Preserve the legacy numerical-status policy for built-in operators. */
      if(lis_callback_scope_status()) err=lis_callback_scope_status();
      else if( A->matrix_type!=LIS_MATRIX_USER && A->matrix_type!=LIS_MATRIX_OPERATOR &&
          solver->options[LIS_OPTIONS_PRECON]<LIS_PRECON_TYPE_USERDEF &&
          (err==LIS_MAXITER || err==LIS_BREAKDOWN) ) err = LIS_SUCCESS;
    }
  if(err) goto callback_failure;
  lis_vector_copy(x,Ap);
  err = lis_matvec(B,p,Bp);
  if(err) goto callback_failure;

  /* create preconditioner */
  err = lis_precon_create(solver,&precon);
  if(err) { precon = NULL; goto callback_failure; }
  solver->precon = precon;

  iter=0;
  while (iter<emaxiter)
    {
      iter=iter+1;

      /* mu=<B*x,B*x>/<B*x,A*x>, where mu=1/lambda */
      lis_vector_dot(Ax,Bx,&lambda);
      lis_vector_dot(Bx,Bx,&BxBx);
      if( !lis_esolver_is_valid_denominator(BxBx) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Gradient metric denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lambda = lambda / BxBx;
      if( !lis_esolver_is_valid_denominator(lambda) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Gradient Rayleigh denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }

      /* r=B*x-mu*A*x */
      lis_vector_axpyz(-1.0/lambda,Ax,Bx,r); 
      lis_vector_nrm2(r,&nrm2);
 
      /* convergence check */
      resid = nrm2;

      if (resid<tol)
        {
          /*
           * Restore the physical generalized problem for certification,
           * then reapply the shift if the candidate is rejected.
           */
          if ( oshift != 0.0 )
            lis_matrix_shift_matrix(A, B, -oshift);

          err = lis_esolver_generalized_residual(
                  A, B, x, lambda + oshift,
                  Aw, Bw, w, &cert_resid);

          if ( oshift != 0.0 )
            lis_matrix_shift_matrix(A, B, oshift);

          if(err) goto callback_failure;

          resid = cert_resid;
        }
      if( output )
	{
	  if( output & LIS_EPRINT_MEM ) esolver->rhistory[iter] = resid;
	  if( output & LIS_EPRINT_OUT ) lis_print_rhistory(comm,iter,resid);
	}
      if (resid<tol) break;  

      /* w=M^-1*r */
      time = lis_wtime();
      err = lis_psolve(solver,r,w);
      ptime += lis_wtime() - time;
      if(err) goto callback_failure;
      lis_vector_nrm2(w,&nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Gradient preconditioned vector norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lis_vector_scale(1.0/nrm2,w);
      err = lis_matvec(A,w,Aw);
      if(err) goto callback_failure;
      err = lis_matvec(B,w,Bw);
      if(err) goto callback_failure;

      /* Rayleigh-Ritz method for B-mu*A on span {w,x(k),x(k-1)} */

      /* solve eigenproblem A_3*x=lambda*B_3*x, 
         where A_3 and B_3 are matrices of size 3*3 */
      lis_vector_dot(w,Aw,&A3[0]);
      lis_vector_dot(x,Aw,&A3[3]);
      lis_vector_dot(p,Aw,&A3[6]);
      /* (w,A*x)=(x,A*w) */
      A3[1]=A3[3];
      lis_vector_dot(x,Ax,&A3[4]);
      lis_vector_dot(p,Ax,&A3[7]);
      A3[2]=A3[6];
      A3[5]=A3[7];
      lis_vector_dot(p,Ap,&A3[8]);

      lis_vector_dot(w,Bw,&B3[0]);
      lis_vector_dot(x,Bw,&B3[3]);
      lis_vector_dot(p,Bw,&B3[6]);
      B3[1]=B3[3];
      lis_vector_dot(x,Bx,&B3[4]);
      lis_vector_dot(p,Bx,&B3[7]);
      B3[2]=B3[6];
      B3[5]=B3[7];
      lis_vector_dot(p,Bp,&B3[8]);
      
      /* compute eigenvector v_3 of size 3 using 
	 generalized inverse iteration */
      lis_array_set_all(3,1.0,v3);
      iter3=0;
      while (iter3<emaxiter)
	{
	  iter3=iter3+1;
	  lis_array_nrm2(3,v3,&nrm2); 
	  if( !lis_esolver_is_valid_norm(nrm2) )
	    {
	      LIS_SETERR(LIS_BREAKDOWN,
	              "invalid generalized Conjugate Gradient local Ritz vector norm\n");
	      esolver->retcode = LIS_BREAKDOWN;
	      lis_precon_destroy(precon);
	      lis_solver_destroy(solver);
	      if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
	      lis_free(A3); lis_free(B3); lis_free(W3);
	      lis_free(v3); lis_free(z3); lis_free(q3);
	      lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
	      LIS_DEBUG_FUNC_OUT;
	      return LIS_BREAKDOWN;
	    }
	  lis_array_scale(3,1.0/nrm2,v3);
	  lis_array_matvec(3,B3,v3,B3v3,LIS_INS_VALUE);
	  lis_array_solve(3,A3,B3v3,z3,W3);
	  lis_array_dot(3,B3v3,z3,&mu3);
	  lis_array_axpyz(3,-mu3,B3v3,z3,q3);
	  lis_array_nrm2(3,q3,&resid3); 
	  if (resid3<tol) break;   
	  lis_array_copy(3,z3,v3);
	}

      /* update B*x and B*p */
      lis_vector_scale(v3[0],Bw);  
      lis_vector_axpy(v3[2],Bp,Bw);
      lis_vector_xpay(Bw,v3[1],Bx);
      lis_vector_copy(Bw,Bp);

      /* update A*x and A*p */      
      lis_vector_scale(v3[0],Aw);  
      lis_vector_axpy(v3[2],Ap,Aw);
      lis_vector_xpay(Aw,v3[1],Ax);
      lis_vector_copy(Aw,Ap);
      
      /* compute Ritz vector x corresponding to the smallest Ritz value */
      lis_vector_nrm2(x,&nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Gradient Ritz vector norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lis_vector_scale(1.0/nrm2,x);
      lis_vector_scale(1.0/nrm2,Ax);
      lis_vector_scale(1.0/nrm2,Bx);      
      
      lis_vector_nrm2(p,&nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Gradient search direction norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);
          lis_free(A3); lis_free(B3); lis_free(W3);
          lis_free(v3); lis_free(z3); lis_free(q3);
          lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lis_vector_scale(1.0/nrm2,p);
      lis_vector_scale(1.0/nrm2,Ap);
      lis_vector_scale(1.0/nrm2,Bp);      
      
    }


  esolver->iter[0]    = iter;
  esolver->resid[0]   = resid;
  esolver->evalue[0]  = lambda + oshift;

  lis_solver_get_timeex(solver,&time,&itime,&ptime,&p_c_time,&p_i_time);
  esolver->ptime = ptime;
  esolver->itime = solver->itime;
  esolver->p_c_time = solver->p_c_time;
  esolver->p_i_time = solver->p_i_time;

  lis_precon_destroy(precon);
  lis_solver_destroy(solver);

  if ( oshift != 0.0 ) lis_matrix_shift_matrix(A, B, -oshift);

  lis_free(A3);
  lis_free(B3);
  lis_free(W3);
  lis_free(v3);
  lis_free(z3);
  lis_free(q3);
  lis_free(A3v3);
  lis_free(B3v3);
  lis_free(B3z3);

  if (resid<tol) 
    {
      esolver->retcode = LIS_SUCCESS;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_SUCCESS;
    }
  else
    {
      esolver->retcode = LIS_MAXITER;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_MAXITER;
    }
callback_failure:
  esolver->retcode = err;
  esolver->iter[0] = iter>0 ? iter-1 : 0;
  esolver->resid[0] = NAN;
  esolver->evalue[0] = (LIS_SCALAR)NAN;
  esolver->ptime = ptime;
  if(precon) lis_precon_destroy(precon);
  if(solver) lis_solver_destroy(solver);
  if( oshift != 0.0 ) lis_matrix_shift_matrix(A,B,-oshift);
  lis_free(A3); lis_free(B3); lis_free(W3);
  lis_free(v3); lis_free(z3); lis_free(q3);
  lis_free(A3v3); lis_free(B3v3); lis_free(B3z3);
  LIS_DEBUG_FUNC_OUT;
  return err;
}

/***************************************
 * Conjugate Residual Method           *
 ***************************************
 x(0)=(1,...,1)^T 
 x(0)=x(0)/||x(0)||_2
 ***************************************
 lambda=<A*x(0),x(0)>/<x(0),x(0)> 
 r=lambda*x(0)-A*x(0)
 p=r
 for k=0,1,...
   alpha=(<r,A*p>-lambda*<r,p>) 
        /(<A*p,A*p>-2*lambda*<A*p,p>+lambda^2*<p,p>)
   x(k+1)=x(k)+alpha*p 
   lambda=<A*x(k+1),x(k+1)>/<x(k+1),x(k+1)>
   r=lambda*x(k+1)-A*x(k+1) 
   w=M^-1*r
   beta=-[<A*w,A*p>-lambda*(<A*w,p>+<A*p,w>)+lambda^2*<w,p>] 
        /[<A*p,A*p>-2*lambda*<A*p,p>+lambda^2*<p,p>] 
   p=w+beta*p
   A*p=A*w+beta*A*p
   convergence check
******************************************/

#undef NWORK
#define NWORK 6
#undef __FUNC__
#define __FUNC__ "lis_ecr_check_params"
LIS_INT lis_ecr_check_params(LIS_ESOLVER esolver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
 
#undef __FUNC__
#define __FUNC__ "lis_ecr_malloc_work"
LIS_INT lis_ecr_malloc_work(LIS_ESOLVER esolver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;

	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_ecr_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( esolver->eprecision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(esolver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,esolver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	esolver->worklen = worklen;
	esolver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_ecr"
LIS_INT lis_ecr(LIS_ESOLVER esolver)
{
  LIS_Comm comm;  
  LIS_INT err;
  LIS_MATRIX A;
  LIS_VECTOR x;
  LIS_SCALAR lambda;
  LIS_INT emaxiter;
  LIS_REAL tol;
  LIS_INT iter,output;
  LIS_REAL nrm2,resid,cert_resid;
  LIS_SCALAR oshift,ishift;
  LIS_VECTOR r,p,w,Ax,Ap,Aw;
  LIS_SCALAR alpha,beta,denom;
  LIS_SCALAR rAp,rp,ApAp,pAp,pp,AwAp,pAw,wAp,wp;
  LIS_SOLVER solver = NULL;
  LIS_PRECON precon = NULL;
  double time,itime,ptime,p_c_time,p_i_time;
  LIS_INT nsol,precon_type;
  char solvername[128],preconname[128];

  LIS_DEBUG_FUNC_IN;

  comm = LIS_COMM_WORLD;
  
  A = esolver->A;
  x = esolver->x;
  if (esolver->options[LIS_EOPTIONS_INITGUESS_ONES] ) 
    {
      lis_vector_set_all(1.0,x);
    }

  emaxiter = esolver->options[LIS_EOPTIONS_MAXITER];
  tol = esolver->params[LIS_EPARAMS_RESID - LIS_EOPTIONS_LEN]; 
  output  = esolver->options[LIS_EOPTIONS_OUTPUT];
#ifdef _COMPLEX
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN] + esolver->params[LIS_EPARAMS_SHIFT_IM - LIS_EOPTIONS_LEN] * _Complex_I;
#else
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN];
#endif	
  ishift = esolver->ishift;

  if ( esolver->ishift != 0.0 ) oshift = ishift;
  if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, oshift);

  if( output )
    {
#ifdef _COMPLEX
      lis_printf(comm,"shift                 : (%e, %e)\n", (double)creal(oshift), (double)cimag(oshift));
#else  
      lis_printf(comm,"shift                 : %e\n", (double)oshift);
#endif
    }

  r = esolver->work[0];
  p = esolver->work[1];
  w = esolver->work[2];  
  Ax = esolver->work[3];
  Ap = esolver->work[4];
  Aw = esolver->work[5];

  ptime = 0;
  iter = 0;

  lis_vector_nrm2(x,&nrm2);
  if( !lis_esolver_is_valid_norm(nrm2) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid Conjugate Residual initial vector norm\n");
      esolver->retcode = LIS_BREAKDOWN;
      if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lis_vector_scale(1.0/nrm2,x);
  err = lis_matvec(A,x,Ax);
  if(err) goto callback_failure;
  lis_vector_set_all(0.0,p);
  lis_vector_set_all(0.0,Ap);
  
  err = lis_solver_create(&solver);
  if(err) goto callback_failure;
  err = lis_solver_set_option("-i bicg -p none",solver);
  if(err) goto callback_failure;
  err = lis_solver_set_optionC(solver);
  if(err) goto callback_failure;
  lis_solver_get_solver(solver, &nsol);
  lis_solver_get_precon(solver, &precon_type);
  lis_solver_get_solvername(nsol, solvername);
  lis_solver_get_preconname(precon_type, preconname);

  if( output )
    {
      lis_printf(comm,"linear solver         : %s\n", solvername);
      lis_printf(comm,"preconditioner        : %s\n", preconname);
    }

  /* setup solver for preconditioning */
  err = lis_solve_setup(A,solver);
  /* Setup may return API success while residual certification records a
   * callback failure in the inner solver status. Do not consume its output. */
  if(!err)
    {
      lis_solver_get_status(solver,&err);
      /* Preserve the legacy numerical-status policy for built-in operators. */
      if(lis_callback_scope_status()) err=lis_callback_scope_status();
      else if( A->matrix_type!=LIS_MATRIX_USER && A->matrix_type!=LIS_MATRIX_OPERATOR &&
          solver->options[LIS_OPTIONS_PRECON]<LIS_PRECON_TYPE_USERDEF &&
          (err==LIS_MAXITER || err==LIS_BREAKDOWN) ) err = LIS_SUCCESS;
    }
  if(err) goto callback_failure;

  /* create preconditioner */
  err = lis_precon_create(solver,&precon);
  if(err) { precon = NULL; goto callback_failure; }
  solver->precon = precon;

  /* lambda=<A*x,x>/<x,x> */
  lis_vector_dot(x,Ax,&lambda); 
  
  /* r=lambda*x-A*x */
  lis_vector_axpyz(-lambda,x,Ax,r);
  lis_vector_scale(-1.0,r);

  lis_vector_copy(r,p);
  err = lis_matvec(A,p,Ap);
  if(err) goto callback_failure;

  iter=0;
  while (iter<emaxiter)
    {
      iter = iter + 1;

      /* alpha=(<r,A*p>-lambda*<r,p>) 
              /(<A*p,A*p>-2*lambda*<A*p,p>+lambda^2*<p,p>) */
      lis_vector_dot(r,Ap,&rAp);
      lis_vector_dot(r,p,&rp);
      lis_vector_dot(Ap,Ap,&ApAp);
      lis_vector_dot(p,Ap,&pAp); 
      lis_vector_dot(p,p,&pp);
      denom = ApAp - 2.0 * lambda * pAp + lambda * lambda * pp;
      if( !lis_esolver_is_valid_denominator(denom) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Residual alpha denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      alpha = (rAp - lambda * rp) / denom;

      /* x=x+alpha*p */
      lis_vector_axpy(alpha,p,x);

      /* lambda=<A*x,x>/<x,x> */
      err = lis_matvec(A,x,Ax);
      if(err) goto callback_failure;
      lis_vector_dot(x,Ax,&lambda);
      lis_vector_nrm2(x, &nrm2);
      if( !lis_esolver_is_valid_norm(nrm2) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Residual Rayleigh vector norm\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lambda = lambda / (nrm2 * nrm2);
      if( !lis_esolver_is_finite_scalar(lambda) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "non-finite Conjugate Residual Ritz value\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }

      /* r=lambda*x-A*x */
      lis_vector_axpyz(-lambda,x,Ax,r); 
      lis_vector_scale(-1.0,r);

      /* w=M^-1*r */
      time = lis_wtime();
      err = lis_psolve(solver,r,w);
      ptime += lis_wtime() - time;
      if(err) goto callback_failure;
      err = lis_matvec(A,w,Aw);
      if(err) goto callback_failure;

      /* beta=-[<A*w,A*p>-lambda*(<A*w,p>+<A*p.w>)+lambda^2*<w,p>] 
              /[<A*p,A*p>-2*lambda*<A*p,p>+lambda^2*<p,p>] */
      lis_vector_dot(Aw,Ap,&AwAp);
      lis_vector_dot(p,Aw,&pAw);
      lis_vector_dot(w,Ap,&wAp);      
      lis_vector_dot(w,p,&wp);
      denom = ApAp - 2.0 * lambda * pAp + lambda * lambda * pp;
      if( !lis_esolver_is_valid_denominator(denom) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Residual beta denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      beta = - (AwAp - lambda * (pAw + wAp) + lambda * lambda * wp) / denom;

      /* p=w+beta*p */
      lis_vector_xpay(w,beta,p);

      /* A*p=A*w+beta*A*p */
      lis_vector_xpay(Aw,beta,Ap);

      /* convergence check */
      lis_vector_nrm2(r,&nrm2);
      if( !lis_esolver_is_valid_denominator(lambda) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid Conjugate Residual residual denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      resid = nrm2 / fabs(lambda);

      if (resid<tol)
        {
          /*
           * Aw and w are scratch at the convergence boundary.
           */
          if ( oshift != 0.0 )
            lis_matrix_shift_diagonal(A, -oshift);

          err = lis_esolver_standard_residual(
                  A, x, lambda + oshift,
                  Aw, w, &cert_resid);

          if ( oshift != 0.0 )
            lis_matrix_shift_diagonal(A, oshift);

          if(err) goto callback_failure;

          resid = cert_resid;
        }
      if( !isfinite((double)resid) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "non-finite Conjugate Residual residual\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }

      if( output )
	{
	  if( output & LIS_EPRINT_MEM ) esolver->rhistory[iter] = resid;
	  if( output & LIS_EPRINT_OUT ) lis_print_rhistory(comm,iter,resid);
	}

      if (resid<tol) break;  
      
    }


  esolver->iter[0]    = iter;
  esolver->resid[0]   = resid;
  esolver->evalue[0]  = lambda + oshift;
  lis_vector_nrm2(x, &nrm2);
  if( !lis_esolver_is_valid_norm(nrm2) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid Conjugate Residual final vector norm\n");
      esolver->retcode = LIS_BREAKDOWN;
      if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lis_vector_scale(1.0/nrm2, x);

  lis_solver_get_timeex(solver,&time,&itime,&ptime,&p_c_time,&p_i_time);
  esolver->ptime = ptime;
  esolver->itime = solver->itime;
  esolver->p_c_time = solver->p_c_time;
  esolver->p_i_time = solver->p_i_time;

  lis_precon_destroy(precon);
  lis_solver_destroy(solver);

  if ( oshift != 0.0 ) lis_matrix_shift_diagonal(A, -oshift);  

  if (resid<tol) 
    {
      esolver->retcode = LIS_SUCCESS;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_SUCCESS;
    }
  else
    {
      esolver->retcode = LIS_MAXITER;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_MAXITER;
    }
callback_failure:
  esolver->retcode = err;
  esolver->iter[0] = iter>0 ? iter-1 : 0;
  esolver->resid[0] = NAN;
  esolver->evalue[0] = (LIS_SCALAR)NAN;
  esolver->ptime = ptime;
  if(precon) lis_precon_destroy(precon);
  if(solver) lis_solver_destroy(solver);
  if( oshift != 0.0 ) lis_matrix_shift_diagonal(A,-oshift);
  LIS_DEBUG_FUNC_OUT;
  return err;
}

/*****************************************
 * Generalized Conjugate Residual Method *
 *****************************************
 x(0)=(1,...,1)^T 
 x(0)=x(0)/||x(0)||_2
 *****************************************
 lambda=<A*x(0),B*x(0)>/<B*x(0),B*x(0)> 
 r=lambda*B*x(0)-A*x(0)
 p=r
 for k=0,1,...
   alpha=(<r,A*p>-lambda*<r,B*p>) 
        /(<A*p,A*p>-2*lambda*<A*p,B*p>+lambda^2*<B*p,B*p>)
   x(k+1)=x(k)+alpha*p 
   lambda=<A*x(k+1),B*x(k+1)>/<B*x(k+1),B*x(k+1)>
   r=lambda*B*x(k+1)-A*x(k+1) 
   w=M^-1*r
   beta=-[<A*w,A*p>-lambda*(<A*w,B*p>+<A*p,B*w>)+lambda^2*<B*w,B*p>] 
        /[<A*p,A*p>-2*lambda*<A*p,B*p>+lambda^2*<B*p,B*p>] 
   p=w+beta*p
   A*p=A*w+beta*A*p
   convergence check
******************************************/

#undef NWORK
#define NWORK 9
#undef __FUNC__
#define __FUNC__ "lis_egcr_check_params"
LIS_INT lis_egcr_check_params(LIS_ESOLVER esolver)
{
	LIS_DEBUG_FUNC_IN;
	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
 
#undef __FUNC__
#define __FUNC__ "lis_egcr_malloc_work"
LIS_INT lis_egcr_malloc_work(LIS_ESOLVER esolver)
{
	LIS_VECTOR *work;
	LIS_INT	i,j,worklen,err;

	LIS_DEBUG_FUNC_IN;

	worklen = NWORK;

	work    = (LIS_VECTOR *)lis_malloc( worklen*sizeof(LIS_VECTOR),"lis_egcr_malloc_work::work" );
	if( work==NULL )
	{
		LIS_SETERR_MEM(worklen*sizeof(LIS_VECTOR));
		return LIS_ERR_OUT_OF_MEMORY;
	}
	if( esolver->eprecision==LIS_PRECISION_DEFAULT )
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicate(esolver->A,&work[i]);
			if( err ) break;
		}
	}
	else
	{
		for(i=0;i<worklen;i++)
		{
			err = lis_vector_duplicateex(LIS_PRECISION_QUAD,esolver->A,&work[i]);
			if( err ) break;
		}
	}
	if( i<worklen )
	{
		for(j=0;j<i;j++) lis_vector_destroy(work[j]);
		lis_free(work);
		return err;
	}
	esolver->worklen = worklen;
	esolver->work    = work;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_egcr"
LIS_INT lis_egcr(LIS_ESOLVER esolver)
{
  LIS_Comm comm;  
  LIS_INT err;
  LIS_MATRIX A,B,Aop;
  LIS_VECTOR x;
  LIS_SCALAR lambda;
  LIS_INT emaxiter;
  LIS_REAL tol;
  LIS_INT iter,output;
  LIS_REAL nrm2,resid,cert_resid;
  LIS_SCALAR oshift,ishift;
  LIS_VECTOR r,p,w,Ax,Ap,Aw,Bx,Bp,Bw;
  LIS_SCALAR alpha,beta,denom;
  LIS_SCALAR rAp,rBp,rp,BxBx,ApAp,ApBp,BpBp,AwAp,AwBp,ApBw,BwBp;
  LIS_SOLVER solver = NULL;
  LIS_PRECON precon = NULL;
  double time,itime,ptime,p_c_time,p_i_time;
  LIS_INT nsol,precon_type;
  char solvername[128],preconname[128];

  LIS_DEBUG_FUNC_IN;

  comm = LIS_COMM_WORLD;
  
  A = esolver->A;
  B = esolver->B;  
  x = esolver->x;
  Aop = NULL;
  if (esolver->options[LIS_EOPTIONS_INITGUESS_ONES] ) 
    {
      lis_vector_set_all(1.0,x);
    }

  emaxiter = esolver->options[LIS_EOPTIONS_MAXITER];
  tol = esolver->params[LIS_EPARAMS_RESID - LIS_EOPTIONS_LEN]; 
  output  = esolver->options[LIS_EOPTIONS_OUTPUT];
#ifdef _COMPLEX
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN] + esolver->params[LIS_EPARAMS_SHIFT_IM - LIS_EOPTIONS_LEN] * _Complex_I;
#else
  oshift = esolver->params[LIS_EPARAMS_SHIFT - LIS_EOPTIONS_LEN];
#endif	
  ishift = esolver->ishift;

  if ( esolver->ishift != 0.0 ) oshift = ishift;
  if ( oshift != 0.0 )
    {
      err = lis_matrix_create_operator(1.0, esolver->A,
                                       -oshift, B, &Aop);
      if( err ) return err;
      A = Aop;
    }

  if( output )
    {
#ifdef _COMPLEX
      lis_printf(comm,"shift                 : (%e, %e)\n", (double)creal(oshift), (double)cimag(oshift));
#else  
      lis_printf(comm,"shift                 : %e\n", (double)oshift);
#endif
    }

  r = esolver->work[0];
  p = esolver->work[1];
  w = esolver->work[2];  
  Ax = esolver->work[3];
  Ap = esolver->work[4];
  Aw = esolver->work[5];
  Bx = esolver->work[6];
  Bp = esolver->work[7];
  Bw = esolver->work[8];

  ptime = 0;
  iter = 0;

  lis_vector_nrm2(x,&nrm2);
  if( !lis_esolver_is_valid_norm(nrm2) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid generalized Conjugate Residual initial vector norm\n");
      esolver->retcode = LIS_BREAKDOWN;
      if( Aop ) lis_matrix_destroy(Aop);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lis_vector_scale(1.0/nrm2,x);
  err = lis_matvec(A,x,Ax);
  if(err) goto callback_failure;
  err = lis_matvec(B,x,Bx);
  if(err) goto callback_failure;
  
  err = lis_solver_create(&solver);
  if(err) goto callback_failure;
  err = lis_solver_set_option("-i bicg -p none",solver);
  if(err) goto callback_failure;
  err = lis_solver_set_optionC(solver);
  if(err) goto callback_failure;
  lis_solver_get_solver(solver, &nsol);
  lis_solver_get_precon(solver, &precon_type);
  lis_solver_get_solvername(nsol, solvername);
  lis_solver_get_preconname(precon_type, preconname);

  if( output )
    {
      lis_printf(comm,"linear solver         : %s\n", solvername);
      lis_printf(comm,"preconditioner        : %s\n", preconname);
    }

  /* setup solver for preconditioning */
  err = lis_solve_setup(A,solver);
  /* Setup may return API success while residual certification records a
   * callback failure in the inner solver status. Do not consume its output. */
  if(!err)
    {
      lis_solver_get_status(solver,&err);
      /* Preserve the legacy numerical-status policy for built-in operators. */
      if(lis_callback_scope_status()) err=lis_callback_scope_status();
      else if( A->matrix_type!=LIS_MATRIX_USER && A->matrix_type!=LIS_MATRIX_OPERATOR &&
          solver->options[LIS_OPTIONS_PRECON]<LIS_PRECON_TYPE_USERDEF &&
          (err==LIS_MAXITER || err==LIS_BREAKDOWN) ) err = LIS_SUCCESS;
    }
  if(err) goto callback_failure;

  /* create preconditioner */
  err = lis_precon_create(solver,&precon);
  if(err) { precon = NULL; goto callback_failure; }
  solver->precon = precon;

  /* lambda=<A*x,B*x>/<B*x,B*x> */
  lis_vector_dot(Ax,Bx,&lambda);
  lis_vector_dot(Bx,Bx,&BxBx);
  if( !lis_esolver_is_valid_denominator(BxBx) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid generalized Conjugate Residual metric denominator\n");
      esolver->retcode = LIS_BREAKDOWN;
      lis_precon_destroy(precon);
      lis_solver_destroy(solver);
      if( Aop ) lis_matrix_destroy(Aop);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lambda = lambda / BxBx;
  if( !lis_esolver_is_finite_scalar(lambda) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "non-finite generalized Conjugate Residual Ritz value\n");
      esolver->retcode = LIS_BREAKDOWN;
      lis_precon_destroy(precon);
      lis_solver_destroy(solver);
      if( Aop ) lis_matrix_destroy(Aop);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  
  /* r=lambda*B*x-A*x */
  lis_vector_axpyz(-lambda,Bx,Ax,r);
  lis_vector_scale(-1.0,r);

  lis_vector_copy(r,p);
  err = lis_matvec(A,p,Ap);
  if(err) goto callback_failure;
  err = lis_matvec(B,p,Bp);
  if(err) goto callback_failure;

  iter=0;
  while (iter<emaxiter)
    {
      iter = iter + 1;

      /* alpha=(<r,A*p>-lambda*<r,B*p>) 
              /(<A*p,A*p>-2*lambda*<A*p,B*p>+lambda^2*<Bp,Bp>) */
      lis_vector_dot(r,Ap,&rAp);
      lis_vector_dot(r,Bp,&rBp);
      lis_vector_dot(Ap,Ap,&ApAp);
      lis_vector_dot(Ap,Bp,&ApBp); 
      lis_vector_dot(Bp,Bp,&BpBp);
      denom = ApAp - 2.0 * lambda * ApBp + lambda * lambda * BpBp;
      if( !lis_esolver_is_valid_denominator(denom) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Residual alpha denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if( Aop ) lis_matrix_destroy(Aop);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      alpha = (rAp - lambda * rBp) / denom;

      /* x=x+alpha*p */
      lis_vector_axpy(alpha,p,x);

      /* lambda=<A*x,B*x>/<B*x,B*x> */
      err = lis_matvec(A,x,Ax);
      if(err) goto callback_failure;
      err = lis_matvec(B,x,Bx);
      if(err) goto callback_failure;
      lis_vector_dot(Ax,Bx,&lambda);
      lis_vector_dot(Bx,Bx,&BxBx);
      if( !lis_esolver_is_valid_denominator(BxBx) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Residual metric denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if( Aop ) lis_matrix_destroy(Aop);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      lambda = lambda / BxBx;
      if( !lis_esolver_is_finite_scalar(lambda) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "non-finite generalized Conjugate Residual Ritz value\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if( Aop ) lis_matrix_destroy(Aop);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }

      /* r=lambdaB**x-A*x */
      lis_vector_axpyz(-lambda,Bx,Ax,r); 
      lis_vector_scale(-1.0,r);

      /* w=M^-1*r */
      time = lis_wtime();
      err = lis_psolve(solver,r,w);
      ptime += lis_wtime() - time;
      if(err) goto callback_failure;
      err = lis_matvec(A,w,Aw);
      if(err) goto callback_failure;
      err = lis_matvec(B,w,Bw);
      if(err) goto callback_failure;

      /* beta=-[<A*w,A*p>-lambda*(<A*w,B*p>+<A*p,B*w>)+lambda^2*<B*w,B*p>] 
              /[<A*p,A*p>-2*lambda*<A*p,B*p>+lambda^2*<B*p,B*p>] */
      lis_vector_dot(Aw,Ap,&AwAp);
      lis_vector_dot(Aw,Bp,&AwBp);
      lis_vector_dot(Ap,Bw,&ApBw);      
      lis_vector_dot(Bw,Bp,&BwBp);
      denom = ApAp - 2.0 * lambda * ApBp + lambda * lambda * BpBp;
      if( !lis_esolver_is_valid_denominator(denom) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Residual beta denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if( Aop ) lis_matrix_destroy(Aop);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      beta = - (AwAp - lambda * (AwBp + ApBw) + lambda * lambda * BwBp) / denom;

      /* p=w+beta*p */
      lis_vector_xpay(w,beta,p);

      /* A*p=A*w+beta*A*p */
      lis_vector_xpay(Aw,beta,Ap);

      /* B*p=B*w+beta*B*p */
      lis_vector_xpay(Bw,beta,Bp);

      /* convergence check */
      lis_vector_nrm2(r,&nrm2);
      if( !lis_esolver_is_valid_denominator(lambda) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "invalid generalized Conjugate Residual residual denominator\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if( Aop ) lis_matrix_destroy(Aop);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }
      resid = nrm2 / fabs(lambda);

      if (resid<tol)
        {
          /*
           * esolver->A is the physical matrix. Aw, Bw and w are scratch
           * at the convergence boundary.
           */
          err = lis_esolver_generalized_residual(
                  esolver->A, B, x, lambda + oshift,
                  Aw, Bw, w, &cert_resid);

          if(err) goto callback_failure;

          resid = cert_resid;
        }
      if( !isfinite((double)resid) )
        {
          LIS_SETERR(LIS_BREAKDOWN,
                  "non-finite generalized Conjugate Residual residual\n");
          esolver->retcode = LIS_BREAKDOWN;
          lis_precon_destroy(precon);
          lis_solver_destroy(solver);
          if( Aop ) lis_matrix_destroy(Aop);
          LIS_DEBUG_FUNC_OUT;
          return LIS_BREAKDOWN;
        }

      if( output )
	{
	  if( output & LIS_EPRINT_MEM ) esolver->rhistory[iter] = resid;
	  if( output & LIS_EPRINT_OUT ) lis_print_rhistory(comm,iter,resid);
	}

      if (resid<tol) break;  
      
    }


  esolver->iter[0]    = iter;
  esolver->resid[0]   = resid;
  esolver->evalue[0]  = lambda + oshift;
  lis_vector_nrm2(x, &nrm2);
  if( !lis_esolver_is_valid_norm(nrm2) )
    {
      LIS_SETERR(LIS_BREAKDOWN,
              "invalid generalized Conjugate Residual final vector norm\n");
      esolver->retcode = LIS_BREAKDOWN;
      if( Aop ) lis_matrix_destroy(Aop);
      LIS_DEBUG_FUNC_OUT;
      return LIS_BREAKDOWN;
    }
  lis_vector_scale(1.0/nrm2, x);

  lis_solver_get_timeex(solver,&time,&itime,&ptime,&p_c_time,&p_i_time);
  esolver->ptime = ptime;
  esolver->itime = solver->itime;
  esolver->p_c_time = solver->p_c_time;
  esolver->p_i_time = solver->p_i_time;

  lis_precon_destroy(precon);
  lis_solver_destroy(solver);

  if( Aop ) lis_matrix_destroy(Aop);

  if (resid<tol) 
    {
      esolver->retcode = LIS_SUCCESS;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_SUCCESS;
    }
  else
    {
      esolver->retcode = LIS_MAXITER;
      LIS_DEBUG_FUNC_OUT;      
      return LIS_MAXITER;
    }
callback_failure:
  esolver->retcode = err;
  esolver->iter[0] = iter>0 ? iter-1 : 0;
  esolver->resid[0] = NAN;
  esolver->evalue[0] = (LIS_SCALAR)NAN;
  esolver->ptime = ptime;
  if(precon) lis_precon_destroy(precon);
  if(solver) lis_solver_destroy(solver);
  if( Aop ) lis_matrix_destroy(Aop);
  LIS_DEBUG_FUNC_OUT;
  return err;
}


/* B-orthogonal locally optimal block iteration for the smallest
 * algebraic generalized eigenvalues. No scalar dispatch changes. */
#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
#define LOB_K LIS_LOBPCG_MAX_MODES
#define LOB_N (3*LOB_K)

/* Scaled sum of squares preserves tiny operator and residual norms. */
static LIS_INT lis_lob_norm2(LIS_VECTOR v,LIS_REAL *norm)
{
    LIS_INT i;
    double scale=0.0,ssq=1.0,a,q;
    for(i=0;i<v->n;i++)
    {
        a=fabs(v->value[i]);
        if(!isfinite(a))return LIS_BREAKDOWN;
        if(a==0)continue;
        if(a>scale){q=scale/a;ssq=1.0+ssq*q*q;scale=a;}
        else{q=a/scale;ssq+=q*q;}
    }
    *norm=scale*sqrt(ssq);
    return isfinite((double)*norm)?LIS_SUCCESS:LIS_BREAKDOWN;
}


static LIS_INT lis_lob_matrix_norm(LIS_MATRIX a,LIS_REAL *norm)
{
    LIS_INT i,j;
    double row;
    *norm=0;
    if(!a->ptr || !a->index || !a->value || a->nnz<0 ||
       a->ptr[0]!=0 || a->ptr[a->n]!=a->nnz)return LIS_ERR_ILL_ARG;
    for(i=0;i<a->n;i++)
    {
        if(a->ptr[i]<0 || a->ptr[i+1]<a->ptr[i] ||
           a->ptr[i+1]>a->nnz)return LIS_ERR_ILL_ARG;
        row=0;
        for(j=a->ptr[i];j<a->ptr[i+1];j++)
        {
            if(a->index[j]<0 || a->index[j]>=a->n)return LIS_ERR_ILL_ARG;
            row+=fabs(a->value[j]);
        }
        if(!isfinite(row))return LIS_BREAKDOWN;
        if(row>*norm)*norm=row;
    }
    return LIS_SUCCESS;
}

static LIS_INT lis_lob_vector_ok(LIS_MATRIX a,LIS_VECTOR v)
{
    return v && v->label==LIS_LABEL_VECTOR && v->value &&
        v->precision==LIS_PRECISION_DEFAULT && !v->is_scaled &&
        v->n==a->n && v->gn==a->gn && v->np==a->np &&
        v->pad==a->pad && v->is==a->is && v->ie==a->ie &&
        v->nprocs==1 && v->comm==a->comm;
}

/* Append one candidate after twice B-MGS. BQ is kept in step with Q.
 * The initial Euclidean normalization avoids scale-dependent rejection
 * of very small residual or previous-direction vectors. */
static LIS_INT lis_lob_append(LIS_MATRIX b,LIS_VECTOR w,
    LIS_VECTOR q[],LIS_VECTOR bq[],LIS_INT *rank)
{
    LIS_INT i,j,pass,err,t=*rank;
    LIS_REAL norm,bnorm;
    LIS_SCALAR initial,energy,dot;
    if(t>=b->n)return LIS_SUCCESS;
    if(t>=LOB_N)return LIS_ERR_ILL_ARG;
    err=lis_lob_norm2(w,&norm);if(err)return err;
    if(!isfinite((double)norm))return LIS_BREAKDOWN;
    if(norm==0)return LIS_SUCCESS;
    for(j=0;j<w->n;j++)q[t]->value[j]=w->value[j]/norm;
    err=lis_matvec(b,q[t],bq[t]);if(err)return err;
    err=lis_vector_dot(q[t],bq[t],&initial);if(err)return err;
    if(!isfinite((double)initial) || !(initial>0))return LIS_BREAKDOWN;
    for(pass=0;pass<2;pass++)
    {
        for(i=0;i<t;i++)
        {
            err=lis_vector_dot(q[i],bq[t],&dot);if(err)return err;
            if(!isfinite((double)dot))return LIS_BREAKDOWN;
            err=lis_vector_axpy(-dot,q[i],q[t]);if(err)return err;
            err=lis_vector_axpy(-dot,bq[i],bq[t]);if(err)return err;
        }
        /* Recompute Bq rather than accumulating cancellation error. */
        err=lis_matvec(b,q[t],bq[t]);if(err)return err;
    }
    err=lis_vector_dot(q[t],bq[t],&energy);if(err)return err;
    if(!isfinite((double)energy) || energy<0)return LIS_BREAKDOWN;
    if(energy==0 || sqrt(energy)/sqrt(initial)<=128*DBL_EPSILON)
        return LIS_SUCCESS;
    bnorm=sqrt(energy);
    for(j=0;j<w->n;j++)
    {
        q[t]->value[j]/=bnorm;
        bq[t]->value[j]/=bnorm;
        if(!isfinite((double)q[t]->value[j]) ||
           !isfinite((double)bq[t]->value[j]))return LIS_BREAKDOWN;
    }
    for(i=0;i<=t;i++)
    {
        err=lis_vector_dot(q[i],bq[t],&dot);if(err)return err;
        if(!isfinite((double)dot) || fabs(dot-(i==t?1.0:0.0))>1e-10)
            return LIS_BREAKDOWN;
    }
    (*rank)++;
    return LIS_SUCCESS;
}

/* Solve the symmetric Ritz problem in a B-orthonormal trial basis.
 * The native dense helper has an absolute floor in its tolerance;
 * normalize the projected matrix to preserve tiny operator scales. */
static LIS_INT lis_lob_ritz(LIS_MATRIX a,LIS_INT k,LIS_INT rank,
    LIS_VECTOR q[],LIS_VECTOR aq[],LIS_VECTOR x[],LIS_VECTOR p[])
{
    LIS_SCALAR h[LOB_N*LOB_N],eval[LOB_N],evec[LOB_N*LOB_N],v;
    LIS_INT i,j,t,order[LOB_N],sweeps,err;
    LIS_REAL scale=0,error;
    err=lis_matvec_block(a,rank,q,aq);if(err)return err;
    err=lis_eigen_block_gram(rank,q,rank,aq,h);if(err)return err;
    for(i=0;i<rank*rank;i++)
    {
        if(!isfinite((double)h[i]))return LIS_BREAKDOWN;
        if(fabs(h[i])>scale)scale=fabs(h[i]);
    }
    if(scale>0)
    {
        for(i=0;i<rank;i++)
            for(j=0;j<=i;j++)
            {
                /* A is symmetric by the API contract. Cancellation in
                 * Q^T A Q can amplify the relative skew far beyond epsilon;
                 * enforce symmetry rather than reject valid small Ritz values.
                 * This is not a test of the full operator's symmetry. */
                v=0.5*(h[i*rank+j]/scale)+0.5*(h[j*rank+i]/scale);
                h[i*rank+j]=h[j*rank+i]=v;
            }
        err=lis_eigen_projected_solve(rank,h,eval,evec,&sweeps,&error);
        if(err)return err;
        if(!isfinite((double)error) || error>1e-10)return LIS_BREAKDOWN;
    }
    else
    {
        memset(evec,0,sizeof(evec));
        for(i=0;i<rank;i++){eval[i]=0;evec[i*rank+i]=1;}
    }
    for(i=0;i<rank;i++)
    {
        if(!isfinite((double)eval[i]))return LIS_BREAKDOWN;
        order[i]=i;
    }
    for(i=1;i<rank;i++)
    {
        t=order[i];j=i;
        while(j>0 && eval[order[j-1]]>eval[t])
        {order[j]=order[j-1];j--;}
        order[j]=t;
    }
    /* P_new contains the non-X part of the Ritz update, preserving
     * the previous search directions for the next local optimum. */
    for(j=0;j<k;j++)
    {
        err=lis_vector_set_all(0,x[j]);if(err)return err;
        err=lis_vector_set_all(0,p[j]);if(err)return err;
        for(i=0;i<rank;i++)
        {
            v=evec[i*rank+order[j]];
            err=lis_vector_axpy(v,q[i],x[j]);if(err)return err;
            if(i>=k){err=lis_vector_axpy(v,q[i],p[j]);if(err)return err;}
        }
    }
    return LIS_SUCCESS;
}

/* Independently compute Rayleigh quotients and physical residuals.
 * A symmetric CSR row-sum norm gives a scale for rigid-body modes
 * without dividing by the eigenvalue. */
static LIS_INT lis_lob_certify(LIS_MATRIX a,LIS_MATRIX b,LIS_INT k,
    LIS_VECTOR x[],LIS_VECTOR ax[],LIS_VECTOR bx[],LIS_VECTOR r[],
    LIS_REAL an,LIS_REAL bn,LIS_SCALAR eval[],LIS_REAL rel[],
    LIS_REAL tol,LIS_REAL physical_tol,LIS_REAL physical[],
    LIS_INT *converged)
{
    LIS_INT i,j,err;
    LIS_SCALAR u,v;
    LIS_REAL rn,xn,scale,axn,bxn,denom;
    *converged=1;
    err=lis_matvec_block(a,k,x,ax);if(err)return err;
    err=lis_matvec_block(b,k,x,bx);if(err)return err;
    for(j=0;j<k;j++)
    {
        for(i=0;i<=j;i++)
        {
            err=lis_vector_dot(x[i],bx[j],&v);if(err)return err;
            if(!isfinite((double)v) || fabs(v-(i==j?1.0:0.0))>1e-9)
                return LIS_BREAKDOWN;
        }
        err=lis_vector_dot(x[j],ax[j],&u);if(err)return err;
        eval[j]=u/v;
        if(!isfinite((double)eval[j]))return LIS_BREAKDOWN;
        err=lis_lob_norm2(ax[j],&axn);if(err)return err;
        err=lis_lob_norm2(bx[j],&bxn);if(err)return err;
        denom=axn+fabs(eval[j])*bxn;
        if(!isfinite((double)denom))return LIS_BREAKDOWN;
        err=lis_vector_copy(ax[j],r[j]);if(err)return err;
        err=lis_vector_axpy(-eval[j],bx[j],r[j]);if(err)return err;
        err=lis_lob_norm2(r[j],&rn);if(err)return err;
        err=lis_lob_norm2(x[j],&xn);if(err)return err;
        scale=an+fabs(eval[j])*bn;
        if(!isfinite((double)scale) || !isfinite((double)rn) ||
           !isfinite((double)xn) || !(xn>0))return LIS_BREAKDOWN;
        rel[j]=scale>0?(rn/xn)/scale:rn;
        if(!isfinite((double)rel[j]))return LIS_BREAKDOWN;
        physical[j]=denom>0?rn/denom:rn;
        if(!isfinite((double)physical[j]))return LIS_BREAKDOWN;
        if(rel[j]>tol || (physical_tol>0 && physical[j]>physical_tol))
            *converged=0;
    }
    return LIS_SUCCESS;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_gesolve_lobpcg_ex"
LIS_INT lis_gesolve_lobpcg_ex(LIS_MATRIX a,LIS_MATRIX b,LIS_INT k,
    LIS_VECTOR x[],LIS_INT maxiter,LIS_REAL tol,LIS_REAL physical_tol,
    LIS_LOBPCG_PRECON precon,void *user_data,LIS_SCALAR eigenvalues[],
    LIS_REAL residuals[],LIS_REAL physical[],LIS_INT *iterations)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)a;(void)b;(void)k;(void)x;(void)maxiter;(void)tol;
    (void)precon;(void)user_data;(void)eigenvalues;(void)residuals;(void)iterations;
    (void)physical_tol;(void)physical;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"LOBPCG requires a non-MPI real build\n");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_VECTOR q[LOB_N]={0},bq[LOB_N]={0},aq[LOB_N]={0};
    LIS_VECTOR r[LOB_K]={0},p[LOB_K]={0},w=NULL;
    LIS_INT i,j,rank,err,conv,cap;
    LIS_REAL an,bn;
    size_t bytes;
    uintptr_t xi,xj;
    if(!a || !b || !x || !eigenvalues || !residuals || !physical || !iterations ||
       k<1 || k>LOB_K || maxiter<0 || !isfinite((double)tol) || !(tol>0) ||
       !isfinite((double)physical_tol) || physical_tol<0)
        return LIS_ERR_ILL_ARG;
    if(sizeof(LIS_SCALAR)!=8 || a->nprocs!=1 || b->nprocs!=1 ||
       a->matrix_type!=LIS_MATRIX_CSR || b->matrix_type!=LIS_MATRIX_CSR ||
       a->is_scaled || b->is_scaled || a->is_splited || b->is_splited)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(a->label!=LIS_LABEL_MATRIX || b->label!=LIS_LABEL_MATRIX ||
       a->status<=LIS_MATRIX_ASSEMBLING || b->status<=LIS_MATRIX_ASSEMBLING ||
       a->n<k || a->n!=a->gn || b->n!=a->n || b->gn!=a->gn ||
       a->np!=b->np || a->pad!=b->pad || a->is!=b->is ||
       a->ie!=b->ie || a->comm!=b->comm ||
       (size_t)a->n>SIZE_MAX/sizeof(LIS_SCALAR))
        return LIS_ERR_ILL_ARG;
    /* All three output arrays have double elements in this build.
     * Reject even partial overlaps before publishing any result. */
    bytes=(size_t)k*sizeof(LIS_SCALAR);
    {
        uintptr_t outputs[3]={(uintptr_t)eigenvalues,(uintptr_t)residuals,
                              (uintptr_t)physical};
        for(i=0;i<3;i++)
            for(j=0;j<i;j++)
                if((outputs[i]>=outputs[j]?outputs[i]-outputs[j]:
                    outputs[j]-outputs[i])<bytes)return LIS_ERR_ILL_ARG;
    }
    bytes=(size_t)a->n*sizeof(LIS_SCALAR);
    for(i=0;i<k;i++)if(!lis_lob_vector_ok(a,x[i]))return LIS_ERR_ILL_ARG;
    for(i=0;i<k;i++)
        for(j=0;j<i;j++)
        {
            xi=(uintptr_t)x[i]->value;xj=(uintptr_t)x[j]->value;
            if((xi>=xj?xi-xj:xj-xi)<bytes)return LIS_ERR_ILL_ARG;
        }
    *iterations=0;
    for(i=0;i<k;i++){eigenvalues[i]=NAN;residuals[i]=physical[i]=HUGE_VAL;}
    err=lis_lob_matrix_norm(a,&an);if(err)return err;
    err=lis_lob_matrix_norm(b,&bn);if(err)return err;
    if(!(bn>0))return LIS_BREAKDOWN;
    cap=3*k;if(cap>a->n)cap=a->n;
    for(i=0;i<cap;i++)
    {
        err=lis_vector_duplicate(a,&q[i]);if(err)goto done;
        err=lis_vector_duplicate(b,&bq[i]);if(err)goto done;
        err=lis_vector_duplicate(a,&aq[i]);if(err)goto done;
    }
    for(i=0;i<k;i++)
    {
        err=lis_vector_duplicate(a,&r[i]);if(err)goto done;
        err=lis_vector_duplicate(a,&p[i]);if(err)goto done;
    }
    err=lis_vector_duplicate(a,&w);if(err)goto done;
    rank=0;
    for(i=0;i<k;i++)
    {err=lis_lob_append(b,x[i],q,bq,&rank);if(err)goto done;}
    if(rank!=k){err=LIS_BREAKDOWN;goto done;}
    /* Initial Rayleigh-Ritz within the input block, not counted as
     * an improvement iteration. Then expand by residuals and P. */
    err=lis_lob_ritz(a,k,rank,q,aq,x,p);if(err)goto done;
    while(1)
    {
        err=lis_lob_certify(a,b,k,x,aq,bq,r,an,bn,eigenvalues,
                            residuals,tol,physical_tol,physical,&conv);
        if(err)goto done;
        if(conv){err=LIS_SUCCESS;goto done;}
        if(*iterations==maxiter){err=LIS_MAXITER;goto done;}
        rank=0;
        for(i=0;i<k;i++)
        {err=lis_lob_append(b,x[i],q,bq,&rank);if(err)goto done;}
        if(rank!=k){err=LIS_BREAKDOWN;goto done;}
        for(i=0;i<k && rank<cap;i++)
        {
            if(residuals[i]<=tol && (physical_tol==0 || physical[i]<=physical_tol))
                continue;
            if(precon)
            {
                err=lis_vector_set_all(0,w);if(err)goto done;
                LIS_CALLBACK_INVOKE(err,precon(*iterations,i,r[i],w,user_data));
            }
            else err=lis_vector_copy(r[i],w);
            if(err)goto done;
            err=lis_lob_append(b,w,q,bq,&rank);if(err)goto done;
        }
        for(i=0;i<k && rank<cap;i++)
        {err=lis_lob_append(b,p[i],q,bq,&rank);if(err)goto done;}
        if(rank==k){err=LIS_BREAKDOWN;goto done;}
        err=lis_lob_ritz(a,k,rank,q,aq,x,p);if(err)goto done;
        (*iterations)++;
    }
done:
    if(w)lis_vector_destroy(w);
    for(i=0;i<LOB_N;i++)
    {
        if(aq[i])lis_vector_destroy(aq[i]);
        if(bq[i])lis_vector_destroy(bq[i]);
        if(q[i])lis_vector_destroy(q[i]);
    }
    for(i=0;i<LOB_K;i++)
    {
        if(p[i])lis_vector_destroy(p[i]);
        if(r[i])lis_vector_destroy(r[i]);
    }
    return err;
#endif
}

#undef __FUNC__
#define __FUNC__ "lis_gesolve_lobpcg"
LIS_INT lis_gesolve_lobpcg(LIS_MATRIX a,LIS_MATRIX b,LIS_INT k,
    LIS_VECTOR x[],LIS_INT maxiter,LIS_REAL tol,LIS_LOBPCG_PRECON precon,
    void *user_data,LIS_SCALAR eigenvalues[],LIS_REAL residuals[],
    LIS_INT *iterations)
{
    LIS_REAL physical[LIS_LOBPCG_MAX_MODES];
    return lis_gesolve_lobpcg_ex(a,b,k,x,maxiter,tol,0,precon,user_data,
                                eigenvalues,residuals,physical,iterations);
}
