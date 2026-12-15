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

/*
 * Author: Caio Souza (Tecgraf/PUC-Rio)
 *
 * The ideas of the overlap and of the restricted application come from:
 *   [1] Z. Chen, H. Liu, B. Yang, "Parallel Triangular Solvers on GPU", arXiv:1606.00541 [cs.MS], 2016
 *   [2] H. Wu, Z. Li, J. Shi, F. Yu, B. Zhang, "MP-RAS: A Multi-Parallel Restricted Additive Schwarz Preconditioner
 *       for Cardiac Electrophysiology Simulation", Applied Sciences 16 (2026) 3956, doi:10.3390/app16083956
 */

#ifdef HAVE_CONFIG_H
	#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
	#include "lis_config_win.h"
#endif
#endif

#include <string.h>
#include <stdint.h>
#include <limits.h>
#include "lislib.h"

/************************************************
 * lis_precon_create_ilutblk
 * lis_precon_create_ilutras
 * lis_psolve_ilutblk
 * lis_psolveh_ilutblk
 ************************************************/

#define LIS_ILUTBLK_CHUNK 262144

struct LIS_ILUTBLK_STRUCT
{
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_SCALAR *diag,tol,*rs,*cs;
	LIS_INT *cp,*cg,*export_perm;
	LIS_REAL tau;
	LIS_REAL pivot_tol;
	LIS_INT n,nprocs,nmax,lfil;
	LIS_INT bad;
	LIS_INT *perm,*pos,*bptr,*bpos;
	LIS_ILU_ARENA_CURSOR *la,*ua;
	LIS_SCALAR *w,*wn;
	LIS_INT *jbuf,*iw;
};

static LIS_INT lis_ilutblk_bfs(
	LIS_MATRIX A,
	LIS_INT is,
	LIS_INT ie,
	LIS_INT v0,
	LIS_INT vis,
	LIS_INT *mark,
	LIS_INT *ord,
	LIS_INT from)
{
	LIS_INT j,v,w,head,tail;

	head = from;
	tail = from;
	ord[tail++] = v0;
	mark[v0]    = vis;
	while( head<tail )
	{
		v = ord[head++];
		for(j=A->ptr[v];j<A->ptr[v+1];j++)
		{
			w = A->index[j];
			if( w>=is && w<ie && mark[w]!=vis )
			{
				mark[w]     = vis;
				ord[tail++] = w;
			}
		}
	}
	return tail-from;
}

static LIS_INT lis_ilutblk_order(LIS_MATRIX A, LIS_INT nprocs, LIS_INT *perm, LIS_INT *pos, int reorder)
{
	LIS_INT i,n,p,is,ie,k,v,cnt,t;
	LIS_INT *mark;

	n = A->n;
	for(i=0;i<n;i++) perm[i] = i;
	mark = NULL;
	if( reorder && nprocs>1 && n>=2*nprocs )
	{
		mark = (LIS_INT *)lis_malloc((size_t)n*sizeof(LIS_INT),"lis_ilutblk_order::mark");
		if( mark==NULL ) return LIS_OUT_OF_MEMORY;
	}
	if( mark!=NULL )
	{
		memset(mark,0,n*sizeof(LIS_INT));
		#ifdef _OPENMP
		#pragma omp parallel for schedule(dynamic,1) private(is,ie,i,k,v,cnt,t)
		#endif
		for(p=0;p<nprocs;p++)
		{
			LIS_GET_OMP_BLOCK(p,nprocs,n,is,ie);
			if( ie-is<2 ) continue;
			cnt = lis_ilutblk_bfs(A,is,ie,is,1,mark,perm,is);
			v   = perm[is+cnt-1];
			k   = is;
			i   = is;
			while( 1 )
			{
				k += lis_ilutblk_bfs(A,is,ie,v,2,mark,perm,k);
				if( k>=ie ) break;
				while( mark[i]==2 ) i++;
				v = i;
			}
			for(i=0;i<(ie-is)/2;i++)
			{
				t = perm[is+i];
				perm[is+i] = perm[ie-1-i];
				perm[ie-1-i] = t;
			}
		}
		lis_free(mark);
	}
	#ifdef _OPENMP
	#pragma omp parallel for
	#endif
	for(i=0;i<n;i++) pos[perm[i]] = i;
	return LIS_SUCCESS;
}

/* Explicit RCM from Caio's updated #314: symmetric local graph.
 * Do not silently substitute identity on allocation failure. */
static LIS_INT lis_ilutblk_order_explicit(LIS_MATRIX A, LIS_INT nprocs, LIS_INT *perm, LIS_INT *pos)
{
	LIS_INT i,n,p,err=LIS_SUCCESS;
	const size_t imax=sizeof(LIS_INT)==4 ? (size_t)INT32_MAX : (size_t)INT64_MAX;

	n = A->n;
	for(i=0;i<n;i++) perm[i] = i;
	if( n>1 )
	{
		#ifdef _OPENMP
		#pragma omp parallel for schedule(dynamic,1) reduction(max:err)
		#endif
		for(p=0;p<nprocs;p++)
		{
			LIS_INT i,j,k,v,w,s,is,ie,nl,head,tail,ne;
			LIS_INT *deg,*gp,*cur,*q,*seen,*edge;

			LIS_GET_OMP_BLOCK(p,nprocs,n,is,ie);
			nl   = ie-is;
			if(nl<2) continue;
			if((size_t)nl>(SIZE_MAX/sizeof(LIS_INT)-2)/5 ||
			   (size_t)(A->ptr[ie]-A->ptr[is])>imax/2) { err=LIS_ERR_ILL_ARG; continue; }
			deg  = (LIS_INT *)lis_malloc((5*(size_t)nl+2)*sizeof(LIS_INT),"lis_ilutblk_order::deg");
			if( deg==NULL ) { err=LIS_OUT_OF_MEMORY; continue; }
			gp   = deg+nl;
			cur  = gp+nl+1;
			q    = cur+nl;
			seen = q+nl;
			memset(deg,0,nl*sizeof(LIS_INT));
			memset(seen,0,nl*sizeof(LIS_INT));
			for(i=is;i<ie;i++)
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				k = A->index[j];
				if( k>=is && k<ie && k!=i ) { deg[i-is]++; deg[k-is]++; }
			}
			gp[0] = 0;
			for(i=0;i<nl;i++) { gp[i+1] = gp[i]+deg[i]; cur[i] = gp[i]; }
			ne   = gp[nl];
			if((size_t)ne>SIZE_MAX/sizeof(LIS_INT)-1) { lis_free(deg); err=LIS_OUT_OF_MEMORY; continue; }
			edge = (LIS_INT *)lis_malloc(((size_t)ne+1)*sizeof(LIS_INT),"lis_ilutblk_order::edge");
			if( edge==NULL ) { lis_free(deg); err=LIS_OUT_OF_MEMORY; continue; }
			for(i=is;i<ie;i++)
			for(j=A->ptr[i];j<A->ptr[i+1];j++)
			{
				k = A->index[j];
				if( k>=is && k<ie && k!=i ) { edge[cur[i-is]++] = k-is; edge[cur[k-is]++] = i-is; }
			}
			for(i=0;i<nl;i++)
			for(j=gp[i]+1;j<gp[i+1];j++)
			{
				v = edge[j];
				for(k=j;k>gp[i] && (deg[edge[k-1]]>deg[v] || (deg[edge[k-1]]==deg[v] && edge[k-1]>v));k--) edge[k] = edge[k-1];
				edge[k] = v;
			}
			head = tail = 0;
			while( tail<nl )
			{
				s = -1;
				for(i=0;i<nl;i++) if( !seen[i] && (s<0 || deg[i]<deg[s]) ) s = i;
				q[tail++] = s;
				seen[s]   = 1;
				while( head<tail )
				{
					v = q[head++];
					for(j=gp[v];j<gp[v+1];j++)
					{
						w = edge[j];
						if( !seen[w] ) { seen[w] = 1; q[tail++] = w; }
					}
				}
			}
			for(i=0;i<nl;i++) perm[is+i] = is+q[nl-1-i];
			lis_free2(2,deg,edge);
		}
	}
	#ifdef _OPENMP
	#pragma omp parallel for
	#endif
	for(i=0;i<n;i++) pos[perm[i]] = i;
	return err;
}

static LIS_INT lis_ilutblk_find(LIS_INT *index, LIS_INT n, LIS_INT c)
{
	LIS_INT l,r,m;

	l = 0;
	r = n-1;
	while( l<=r )
	{
		m = (l+r)/2;
		if( index[m]==c ) return m;
		if( index[m]<c ) l = m+1;
		else             r = m-1;
	}
	return -1;
}

static LIS_INT lis_ilutblk_ring(
	LIS_MATRIX A,
	LIS_INT *perm,
	LIS_INT *pos,
	LIS_INT is,
	LIS_INT ie,
	LIS_REAL budget,
	LIS_INT **ring)
{
	LIS_INT i,j,jj,g,n,np,nu,keep;
	LIS_INT *rc,*rp;
	LIS_SCALAR *rw;

	n  = A->n;
	np = 0;
	for(i=is;i<ie;i++)
	{
		g = perm[i];
		for(j=A->ptr[g];j<A->ptr[g+1];j++)
		{
			jj = A->index[j];
			if( jj<n && (pos[jj]<is || pos[jj]>=ie) ) np++;
		}
	}
	rc = (LIS_INT *)lis_malloc((np+1)*sizeof(LIS_INT),"lis_ilutblk_ring::rc");
	rw = (LIS_SCALAR *)lis_malloc((np+1)*sizeof(LIS_SCALAR),"lis_ilutblk_ring::rw");
	rp = (LIS_INT *)lis_malloc((np+1)*sizeof(LIS_INT),"lis_ilutblk_ring::rp");
	if( rc==NULL || rw==NULL || rp==NULL )
	{
		lis_free2(3,rc,rw,rp);
		return -1;
	}
	np = 0;
	for(i=is;i<ie;i++)
	{
		g = perm[i];
		for(j=A->ptr[g];j<A->ptr[g+1];j++)
		{
			jj = A->index[j];
			if( jj<n && (pos[jj]<is || pos[jj]>=ie) )
			{
				rc[np] = pos[jj];
				rw[np] = fabs(A->value[j]);
				np++;
			}
		}
	}
	lis_sort_id(0,np-1,rc,rw);
	nu = 0;
	for(j=0;j<np;j++)
	{
		if( nu>0 && rc[nu-1]==rc[j] )
		{
			rw[nu-1] += rw[j];
		}
		else
		{
			rc[nu] = rc[j];
			rw[nu] = rw[j];
			nu++;
		}
	}

	keep = (LIS_INT)((double)budget*(ie-is));
	if( keep<nu )
	{
		for(j=0;j<nu;j++) rp[j] = j;
		lis_sort_di(0,nu-1,rw,rp);
		lis_sort_i(nu-keep,nu-1,rp);
		for(j=0;j<keep;j++) rp[j] = rc[rp[nu-keep+j]];
		for(j=0;j<keep;j++) rc[j] = rp[j];
	}
	else
	{
		keep = nu;
	}
	lis_free2(2,rw,rp);
	*ring = rc;
	return keep;
}

static LIS_INT lis_ilutblk_factor(struct LIS_ILUTBLK_STRUCT *f, LIS_INT p)
{
	LIS_INT err;
	LIS_INT j,k,l,g,is,ie,ro,nl,col,len,lenu,lenl,jpos,jrow,upos,unz;
	LIS_INT n,lfil,nmax,*perm,*pos,*E,*uidx,*tj,*ti,*cp,*inv;
	LIS_SCALAR t,tol,fact,lxu,*tw,*twn,*diag,*urow;
	LIS_REAL tnorm,tolnorm,row_scale,rt,pivot_tol;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;

	A         = f->A;
	L         = f->L;
	U         = f->U;
	n         = f->n;
	lfil      = f->lfil;
	nmax      = f->nmax;
	tol       = f->tol;
	pivot_tol = f->pivot_tol;
	perm      = f->perm;
	pos       = f->pos;
	diag      = f->diag;
	LIS_GET_OMP_BLOCK(p,f->nprocs,n,is,ie);
	ro  = f->bptr[p];
	nl  = f->bptr[p+1]-ro;
	E   = f->bpos ? &f->bpos[ro] : NULL;
	tw  = &f->w[(size_t)p*((size_t)nmax+1)];
	twn = &f->wn[(size_t)p*nmax];
	tj  = &f->jbuf[(size_t)p*nmax];
	ti  = &f->iw[(size_t)p*nmax];
	cp  = f->cp ? &f->cp[2*(size_t)p*nmax] : NULL;
	inv = cp ? cp+nmax : NULL;

	for(l=0;l<nl;l++) ti[l] = -1;
	if(cp) for(l=0;l<nl;l++) cp[l]=inv[l]=l;

	for(l=0;l<nl;l++)
	{
		g = perm[E ? E[l] : is+l];
		tnorm = 0;
		row_scale = 0.0;
		k = 0;

		lenu = 0;
		lenl = 0;
		tj[l] = l;
		tw[l] = 0;
		ti[l] = l;

		for(j=A->ptr[g];j<A->ptr[g+1];j++)
		{
			col = A->index[j];
			t = A->value[j];
			if(f->rs) t *= f->rs[is+l];
			if(f->cs && col<n) t *= f->cs[pos[col]];
			rt = fabs(t);
			if( rt>row_scale ) row_scale = rt;
			if( col>=n ) continue;
			col = pos[col];
			if( E )
			{
				col = lis_ilutblk_find(E,nl,col);
				if( col<0 ) continue;
			}
			else
			{
				if( col<is || col>=ie ) continue;
				col -= is;
			}
			if(cp) col=inv[col];
			/* Match V4's in-block duplicate policy before touching scratch. */
			if( col!=l && ti[col]!=-1 ) return LIS_ERR_ILL_ARG;
			tnorm += rt;
			k++;
			if( col < l )
			{
				tj[lenl] = col;
				ti[col] = lenl;
				tw[lenl] = t;
				lenl++;
			}
			else if( col == l )
			{
				tw[l] = t;
			}
			else
			{
				lenu++;
				jpos = l + lenu;
				tj[jpos] = col;
				ti[col] = jpos;
				tw[jpos] = t;
			}
		}
		tnorm   = k ? tnorm / (double)k : 0.0;
		tolnorm = tol * tnorm;

		j = -1;
		len = 0;

		while( ++j < lenl )
		{
			jrow = tj[j];
			jpos = j;
			for(k=j+1;k<lenl;k++)
			{
				if( tj[k]<jrow )
				{
					jrow = tj[k];
					jpos = k;
				}
			}
			if( jpos!=j )
			{
				col = tj[j];
				tj[j] = tj[jpos];
				tj[jpos] = col;
				ti[jrow] = j;
				ti[col] = jpos;
				t = tw[j];
				tw[j] = tw[jpos];
				tw[jpos] = t;
			}
			fact = tw[j] * diag[ro+jrow];
			tw[j] = fact;
			ti[jrow] = -1;

			unz  = U->nnz[ro+jrow];
			uidx = U->index[ro+jrow];
			urow = U->value[ro+jrow];
			for(k=0;k<unz;k++)
			{
				col = uidx[k]-ro;
				if(cp) col=inv[col];
				jpos = ti[col];
				lxu = -fact * urow[k];

				if( fabs(lxu) < tolnorm && jpos==-1 ) continue;
				if( col >= l )
				{
					if( jpos == -1 )
					{
						lenu++;
						upos = l + lenu;
						tj[upos] = col;
						ti[col] = upos;
						tw[upos] = lxu;
					}
					else
					{
						tw[jpos] += lxu;
					}
				}
				else
				{
					if( jpos == -1 )
					{
						tj[lenl] = col;
						ti[col] = lenl;
						tw[lenl] = lxu;
						lenl++;
					}
					else
					{
						tw[jpos] += lxu;
					}
				}
			}
		}

		ti[l] = -1;
		for(j=0;j<lenu;j++)
		{
			ti[ tj[l+j+1] ] = -1;
		}

		if( cp )
		{
			jpos = l;
			rt   = fabs(tw[l]);
			for(j=l+1;j<=l+lenu;j++)
			{
				if( fabs(tw[j])>rt )
				{
					rt   = fabs(tw[j]);
					jpos = j;
				}
			}
			if( jpos>l && fabs(tw[l])<f->tau*rt )
			{
				col = tj[jpos];
				t = tw[l];
				tw[l] = tw[jpos];
				tw[jpos] = t;
				jrow = cp[l];
				cp[l] = cp[col];
				cp[col] = jrow;
				inv[cp[l]] = l;
				inv[cp[col]] = col;
			}
		}
		if( pivot_tol>0.0 )
		{
			tw[l] = lis_precon_regularize_ilu_pivot(tw[l],row_scale,pivot_tol);
		}
		diag[ro+l] = 1.0 / tw[l];
		rt = fabs(diag[ro+l]);
		if( !(rt>0.0) || !isfinite((double)rt) || !isfinite((double)fabs(tw[l])) )
		{
			#ifdef _OPENMP
			#pragma omp critical(lis_ilutblk_bad)
			#endif
			if( f->bad<0 || g<f->bad ) f->bad = g;
			return LIS_BREAKDOWN;
		}

		len = _min(lfil,lenl);
		for(j=0;j<lenl;j++)
		{
			twn[j] = -fabs(tw[j]);
			ti[j] = j;
		}
		lis_sort_di(0,lenl-1,twn,ti);
		lis_sort_i(0,len-1,ti);
		err = lis_matrix_ilu_arena_row(L,&f->la[p],ro+l,len);
		if( err ) return err;
		for(j=0;j<len;j++)
		{
			jpos = ti[j];
			L->index[ro+l][j] = ro + tj[jpos];
			L->value[ro+l][j] = tw[jpos];
		}
		for(j=0;j<lenl;j++) ti[j] = -1;

		len = _min(lfil,lenu);
		for(j=0;j<lenu;j++)
		{
			twn[j] = -fabs(tw[l+j+1]);
			ti[j] = l+j+1;
		}
		lis_sort_di(0,lenu-1,twn,ti);
		lis_sort_i(0,len-1,ti);
		err = lis_matrix_ilu_arena_row(U,&f->ua[p],ro+l,len);
		if( err ) return err;
		for(j=0;j<len;j++)
		{
			jpos = ti[j];
			U->index[ro+l][j] = ro + (cp ? cp[tj[jpos]] : tj[jpos]);
			U->value[ro+l][j] = tw[jpos];
		}
		for(j=0;j<lenu;j++) ti[j] = -1;
	}
	if(cp) {
		for(l=0;l<nl;l++) {
			for(j=0;j<U->nnz[ro+l];j++) U->index[ro+l][j]=ro+inv[U->index[ro+l][j]-ro];
			f->cg[ro+l]=is+cp[l];
		}
	}
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilutblk"
LIS_INT lis_precon_create_ilutblk(LIS_SOLVER solver, LIS_PRECON precon, LIS_REAL budget)
{
	LIS_INT	err;
	LIS_INT	i,j,k,p,g,is,ie,nl,nprocs,nmax,ntot,n,lfil,csz;
	LIS_SCALAR m;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L=NULL,U=NULL;
	LIS_VECTOR D=NULL,temp=NULL;
	LIS_INT *bptr=NULL,*bpos=NULL,*rptr=NULL,*rindex=NULL,*fill=NULL,**ring=NULL,*perm=NULL;
	struct LIS_ILUTBLK_STRUCT f;
	size_t work_stride,work_bytes;
	double requested_fill;
	int advanced;
	LIS_REAL mx,weight;

	LIS_DEBUG_FUNC_IN;

	memset(&f,0,sizeof(f));
	A      = solver->A;
	n      = A->n;
	f.A    = A;
	f.n    = n;
	advanced = budget==0.0 && (solver->ilut_rcm || solver->ilut_row_scale || solver->ilut_equil || solver->ilutp_enabled);
	f.tau = solver->ilutp_threshold;
	if(advanced && (n<=0 || !A->ptr || !A->index || !A->value ||
	   A->ptr[0]!=0 || A->ptr[n]!=A->nnz)) return LIS_ERR_ILL_ARG;
	if(advanced) for(i=0;i<n;i++) {
		if(A->ptr[i]<0 || A->ptr[i]>A->ptr[i+1] || A->ptr[i+1]>A->nnz) return LIS_ERR_ILL_ARG;
		for(j=A->ptr[i];j<A->ptr[i+1];j++)
			if(A->index[j]<0 || A->index[j]>=n || !isfinite((double)fabs(A->value[j]))) return LIS_ERR_ILL_ARG;
	}
	f.tol  = solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
	f.pivot_tol = solver->params[LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];
	err = lis_precon_check_ilu_pivot_tol(A,f.pivot_tol);
	if( err ) return err;
	m      = solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
	/* Keep #314's original truncation of the average before scaling. */
	#ifdef _OPENMP
	requested_fill = n ? floor((double)A->nnz/(2.0*n))*(double)m : 0.0;
	#else
	/* Serial legacy ILUT rounds after multiplication, as in updated #314. */
	requested_fill = n ? ((double)A->nnz/(2.0*n))*(double)m : 0.0;
	#endif
	if( !isfinite(requested_fill) || requested_fill<0.0 ) return LIS_ERR_ILL_ARG;
	/* At most n entries can be retained; avoid out-of-range conversion. */
	lfil = requested_fill>=(double)n ? n : (LIS_INT)requested_fill;
	#ifdef _OPENMP
		nprocs = lis_omp_blocks(n,omp_get_max_threads());
	#else
		nprocs = 1;
	#endif
	if(nprocs<1 || nprocs>INT_MAX/2) return LIS_ERR_ILL_ARG;
	f.nprocs = nprocs;
	f.bad    = -1;
	f.lfil   = lfil;

	if(n<0 || (size_t)n>SIZE_MAX/(2*sizeof(LIS_INT))) return LIS_OUT_OF_MEMORY;
	perm = (LIS_INT *)lis_malloc(2*(size_t)n*sizeof(LIS_INT),"lis_precon_create_ilutblk::perm");
	if( perm==NULL )
	{
		LIS_SETERR_MEM(2*n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	f.perm = perm;
	f.pos  = &perm[n];
	/* Preserve the natural factor ordering of ordinary ILUT unless RCM
	 * is explicitly requested. RAS retains its local overlap ordering. */
	if(advanced && solver->ilut_rcm)
		err=lis_ilutblk_order_explicit(A,nprocs,f.perm,f.pos);
	else
		err=lis_ilutblk_order(A,nprocs,f.perm,f.pos,budget>0.0);
	if( err ) goto fail;

	if(advanced) {
		f.rs=(LIS_SCALAR *)lis_malloc((size_t)n*sizeof(*f.rs),"ILUT block row scales");
		f.export_perm=(LIS_INT *)lis_malloc((size_t)n*sizeof(*f.export_perm),"ILUT block export permutation");
		if(solver->ilut_equil) f.cs=(LIS_SCALAR *)lis_malloc((size_t)n*sizeof(*f.cs),"ILUT block column scales");
		if(!f.rs || !f.export_perm || (solver->ilut_equil && !f.cs)) { err=LIS_OUT_OF_MEMORY; goto fail; }
		memcpy(f.export_perm,perm,(size_t)n*sizeof(*perm));
		for(i=0;i<n;i++) {
			mx=0.0;
			for(j=A->ptr[perm[i]];j<A->ptr[perm[i]+1];j++) mx=_max(mx,fabs(A->value[j]));
			weight=(mx>0.0 && (solver->ilut_row_scale || solver->ilut_equil)) ? 1.0/mx : 1.0;
			f.rs[i]=isfinite((double)weight) && weight>0.0 ? weight : 1.0;
			if(f.cs) f.cs[i]=0.0;
		}
		if(f.cs) {
			for(i=0;i<n;i++) for(j=A->ptr[perm[i]];j<A->ptr[perm[i]+1];j++) {
				k=f.pos[A->index[j]];
				mx=fabs(f.rs[i]*A->value[j]);
				if(!isfinite((double)mx)) { err=LIS_ERR_ILL_ARG; goto fail; }
				f.cs[k]=_max((LIS_REAL)f.cs[k],mx);
			}
			for(i=0;i<n;i++) {
				weight=(LIS_REAL)f.cs[i]>0.0 ? 1.0/(LIS_REAL)f.cs[i] : 1.0;
				f.cs[i]=isfinite((double)weight) && weight>0.0 ? weight : 1.0;
			}
		}
	}

	bptr = (LIS_INT *)lis_malloc((nprocs+1)*sizeof(LIS_INT),"lis_precon_create_ilutblk::bptr");
	if( bptr==NULL )
	{
		LIS_SETERR_MEM((nprocs+1)*sizeof(LIS_INT));
		err=LIS_OUT_OF_MEMORY;
		goto fail;
	}
	f.bptr = bptr;

	ring = NULL;
	for(p=0;p<nprocs;p++) bptr[p+1] = 0;
	if( budget>0.0 )
	{
		ring = (LIS_INT **)lis_malloc(nprocs*sizeof(LIS_INT *),"lis_precon_create_ilutblk::ring");
		if( ring==NULL )
		{
			LIS_SETERR_MEM(nprocs*sizeof(LIS_INT *));
			err=LIS_OUT_OF_MEMORY;
			goto fail;
		}
		err = LIS_SUCCESS;
		#ifdef _OPENMP
		#pragma omp parallel for schedule(dynamic,1) private(is,ie) reduction(max:err)
		#endif
		for(p=0;p<nprocs;p++)
		{
			LIS_GET_OMP_BLOCK(p,nprocs,n,is,ie);
			bptr[p+1] = lis_ilutblk_ring(A,f.perm,f.pos,is,ie,budget,&ring[p]);
			if( bptr[p+1]<0 )
			{
				bptr[p+1] = 0;
				ring[p]   = NULL;
				err = LIS_OUT_OF_MEMORY;
			}
		}
		if( err )
		{
			LIS_SETERR_MEM(n*sizeof(LIS_INT));
			goto fail;
		}
	}

	bptr[0] = 0;
	nmax    = 0;
	for(p=0;p<nprocs;p++)
	{
		LIS_GET_OMP_BLOCK(p,nprocs,n,is,ie);
		nl        = ie-is+bptr[p+1];
		nmax      = _max(nmax,nl);
		bptr[p+1] = bptr[p]+nl;
	}
	ntot = bptr[nprocs];
	f.nmax = nmax;

	bpos   = NULL;
	rptr   = NULL;
	rindex = NULL;
	if( ring )
	{
		bpos   = (LIS_INT *)lis_malloc(ntot*sizeof(LIS_INT),"lis_precon_create_ilutblk::bindex");
		rptr   = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_precon_create_ilutblk::rptr");
		rindex = (LIS_INT *)lis_malloc(ntot*sizeof(LIS_INT),"lis_precon_create_ilutblk::rindex");
		fill   = (LIS_INT *)lis_malloc((n+1)*sizeof(LIS_INT),"lis_precon_create_ilutblk::fill");
		if( bpos==NULL || rptr==NULL || rindex==NULL || fill==NULL )
		{
			LIS_SETERR_MEM(ntot*sizeof(LIS_INT));
			err=LIS_OUT_OF_MEMORY;
			goto fail;
		}
		for(p=0;p<nprocs;p++)
		{
			LIS_GET_OMP_BLOCK(p,nprocs,n,is,ie);
			nl = bptr[p+1]-bptr[p]-(ie-is);
			k  = bptr[p];
			for(j=0;j<nl && ring[p][j]<is;j++) bpos[k++] = ring[p][j];
			for(i=is;i<ie;i++) bpos[k++] = i;
			for(;j<nl;j++) bpos[k++] = ring[p][j];
			lis_free(ring[p]);
		}
		lis_free(ring);
		ring=NULL;
		for(i=0;i<=n;i++) rptr[i] = 0;
		for(i=0;i<ntot;i++) rptr[f.perm[bpos[i]]+1]++;
		for(i=0;i<n;i++) rptr[i+1] += rptr[i];
		for(i=0;i<n;i++) fill[i] = rptr[i]+1;
		for(p=0;p<nprocs;p++)
		{
			LIS_GET_OMP_BLOCK(p,nprocs,n,is,ie);
			for(i=bptr[p];i<bptr[p+1];i++)
			{
				g = f.perm[bpos[i]];
				if( bpos[i]>=is && bpos[i]<ie ) rindex[rptr[g]] = i;
				else                            rindex[fill[g]++] = i;
			}
		}
		lis_free(fill);
		fill=NULL;
	}
	f.bpos = bpos;

	L = NULL;
	U = NULL;
	err = lis_matrix_ilu_create(ntot,1,&L);
	if( err ) goto fail;
	err = lis_matrix_ilu_create(ntot,1,&U);
	if( err ) goto fail;
	err = lis_matrix_ilu_setCR(L);
	if( err ) goto fail;
	err = lis_matrix_ilu_setCR(U);
	if( err ) goto fail;
	err = lis_vector_create(A->comm,&D);
	if( err ) goto fail;
	err = lis_vector_set_size(D,ntot,0);
	if( err ) goto fail;
	f.L    = L;
	f.U    = U;
	f.diag = D->value;
	#ifdef USE_QUAD_PRECISION
	if( solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT )
		err = lis_vector_createex(LIS_PRECISION_QUAD,A->comm,&temp);
	else
	#endif
	err = lis_vector_create(A->comm,&temp);
	if( err ) goto fail;
	err = lis_vector_set_size(temp,ntot,0);
	if( err ) goto fail;

	f.la=(LIS_ILU_ARENA_CURSOR *)lis_malloc(2*(size_t)nprocs*sizeof(*f.la),
		"lis_precon_create_ilutblk::arena");
	if( f.la==NULL ) { err=LIS_OUT_OF_MEMORY; goto fail; }
	f.ua=&f.la[nprocs];
	memset(f.la,0,2*(size_t)nprocs*sizeof(*f.la));
	csz=n ? (LIS_INT)_min((double)LIS_ILUTBLK_CHUNK,((double)A->nnz/n)*nmax/16.0) : 0;
	csz=_max(4096,csz);
	for(p=0;p<2*nprocs;p++) {
		f.la[p].target=(size_t)csz;
		f.la[p].deferred=1;
	}

	/* Check scratch sizing before multiplication; cursors handle long rows. */
	if((size_t)nmax>(SIZE_MAX-sizeof(LIS_SCALAR))/(2*(sizeof(LIS_SCALAR)+sizeof(LIS_INT)))) {
		err=LIS_OUT_OF_MEMORY; goto fail;
	}
	work_stride=sizeof(LIS_SCALAR)+2*(size_t)nmax*(sizeof(LIS_SCALAR)+sizeof(LIS_INT));
	if((size_t)nprocs>SIZE_MAX/work_stride) { err=LIS_OUT_OF_MEMORY; goto fail; }
	work_bytes=(size_t)nprocs*work_stride;
	f.w=(LIS_SCALAR *)lis_malloc(work_bytes,"lis_precon_create_ilutblk::w");
	if(f.w==NULL) { LIS_SETERR_MEM(work_bytes); err=LIS_OUT_OF_MEMORY; goto fail; }
	f.wn   = f.w + (size_t)nprocs*((size_t)nmax+1);
	f.jbuf = (LIS_INT *)(f.wn + (size_t)nprocs*nmax);
	f.iw   = f.jbuf + (size_t)nprocs*nmax;
	if(advanced && solver->ilutp_enabled) {
		if((size_t)nmax>SIZE_MAX/(2*sizeof(LIS_INT))/(size_t)nprocs) { err=LIS_OUT_OF_MEMORY; goto fail; }
		f.cp=(LIS_INT *)lis_malloc(2*(size_t)nprocs*nmax*sizeof(*f.cp),"ILUT block pivot scratch");
		f.cg=(LIS_INT *)lis_malloc((size_t)n*sizeof(*f.cg),"ILUT block column permutation");
		if(!f.cp || !f.cg) { err=LIS_OUT_OF_MEMORY; goto fail; }
	}

	err = LIS_SUCCESS;
	#ifdef _OPENMP
	#pragma omp parallel for schedule(dynamic,1)
	#endif
	for(p=0;p<nprocs;p++)
	{
		LIS_INT e = lis_ilutblk_factor(&f,p);
		if( e )
		{
			#ifdef _OPENMP
			#pragma omp critical(lis_ilutblk_err)
			#endif
			if( err==LIS_SUCCESS || e==LIS_BREAKDOWN ) err = e;
		}
	}
	lis_free(f.w);
	f.w=NULL;
	lis_free(f.cp);
	f.cp=NULL;
	for(p=0;p<2*nprocs;p++) lis_matrix_ilu_arena_finish(&f.la[p]);
	lis_free(f.la);
	f.la=NULL;
	if( err ) {
		if( err==LIS_BREAKDOWN ) {
			LIS_SETERR1(LIS_BREAKDOWN,"ILUT: zero or non-finite pivot at row %D (0-based)\n",f.bad);
		} else if( err==LIS_ERR_ILL_ARG ) {
			LIS_SETERR(LIS_ERR_ILL_ARG,"ILUT: duplicate in-block off-diagonal entry or invalid factor row\n");
		}
		goto fail;
	}

	L->factor_blocks=nprocs;
	U->factor_blocks=nprocs;

	if( bpos )
	{
		for(i=0;i<ntot;i++) bpos[i] = f.perm[bpos[i]];
		lis_free(perm);
		precon->bindex = bpos;
	}
	else
	{
		precon->bindex = perm;
	}
	precon->ilut_perm=f.export_perm;
	precon->ilut_row_scale=f.rs;
	precon->ilut_col_scale=f.cs;
	precon->ilutp_colperm=f.cg;
	precon->nprocs=nprocs;
	precon->ilutp_swap_count=0;
	for(i=0;f.cg && i<n;i++) if(f.cg[i]!=i) precon->ilutp_swap_count++;
	precon->bptr   = bptr;
	precon->rptr   = rptr;
	precon->rindex = rindex;
	precon->temp   = temp;
	precon->L = L;
	precon->U = U;
	precon->D = D;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;

fail:
	if(f.la) {
		for(p=0;p<2*nprocs;p++) lis_matrix_ilu_arena_finish(&f.la[p]);
		lis_free(f.la);
	}
	lis_free(f.w);
	lis_free2(5,f.cp,f.cg,f.export_perm,f.rs,f.cs);
	if(ring) {
		for(p=0;p<nprocs;p++) lis_free(ring[p]);
		lis_free(ring);
	}
	lis_free(fill);
	lis_free2(5,perm,bptr,bpos,rptr,rindex);
	lis_matrix_ilu_destroy(L);
	lis_matrix_ilu_destroy(U);
	lis_vector_destroy(D);
	lis_vector_destroy(temp);
	return err;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilutras"
LIS_INT lis_precon_create_ilutras(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_INT	err;
	LIS_REAL budget;
	LIS_MATRIX A,B;

	LIS_DEBUG_FUNC_IN;

	budget = solver->params[LIS_PARAMS_ILUTRAS_BUDGET-LIS_OPTIONS_LEN];
	budget = _min(0.5,_max(0.05,budget));

	switch( solver->A->matrix_type )
	{
	case LIS_MATRIX_CSR:
		err = lis_precon_create_ilutblk(solver,precon,budget);
		break;
	default:
		A = solver->A;
		err = lis_matrix_duplicate(A,&B);
		if( err ) return err;
		lis_matrix_set_type(B,LIS_MATRIX_CSR);
		err = lis_matrix_convert(A,B);
		if( err ) { lis_matrix_destroy(B); return err; }
		solver->A = B;
		err = lis_precon_create_ilutblk(solver,precon,budget);
		lis_matrix_destroy(B);
		solver->A = A;
		break;
	}

	LIS_DEBUG_FUNC_OUT;
	return err;
}

#undef __FUNC__
#define __FUNC__ "lis_psolve_ilutblk"
LIS_INT lis_psolve_ilutblk(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
	LIS_INT i,j,jj,n;
	LIS_INT nprocs,p;
	LIS_INT *bptr,*bindex,*rptr,*rindex,*ri,*cg;
	LIS_SCALAR t,*b,*x,*y,*diag,*rv,*rs,*cs;
	LIS_MATRIX_ILU L,U;
	LIS_PRECON precon;
	LIS_QUAD_DECLAR;
	#ifdef USE_QUAD_PRECISION
		LIS_SCALAR *bsl,*xl,*yl;
	#endif

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L      = precon->L;
	U      = precon->U;
	bptr   = precon->bptr;
	bindex = precon->bindex;
	rs=precon->ilut_row_scale;
	cs=precon->ilut_col_scale;
	cg=precon->ilutp_colperm;
	rptr   = precon->rptr;
	rindex = precon->rindex;
	diag   = precon->D->value;
	y = precon->temp->value;
	b = B->value;
	x = X->value;
	n = solver->A->n;
	/* Apply the partition stored by setup, not the current team size. */
	nprocs = L->factor_blocks;
	if(nprocs<1 || U->factor_blocks!=nprocs) return LIS_ERR_ILL_ARG;

	#ifdef USE_QUAD_PRECISION
		if( B->precision!=LIS_PRECISION_DEFAULT )
		{
			bsl = B->value_lo;
			xl  = X->value_lo;
			yl  = precon->temp->value_lo;
			#ifndef USE_SSE2
				#pragma omp parallel private(i,j,jj,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
			#else
				#pragma omp parallel private(i,j,jj,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
			#endif
			{
				#pragma omp for schedule(static,1)
				for(p=0;p<nprocs;p++)
				{
					for(i=bptr[p];i<bptr[p+1];i++)
					{
						y[i]  = b[bindex[i]];
						yl[i] = bsl[bindex[i]];
						for(j=0;j<L->nnz[i];j++)
						{
							jj = L->index[i][j];
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(y[i],yl[i],y[i],yl[i],y[jj],yl[jj],-L->value[i][j]);
							#else
								LIS_QUAD_FMAD_SSE2(y[i],yl[i],y[i],yl[i],y[jj],yl[jj],-L->value[i][j]);
							#endif
						}
					}
					for(i=bptr[p+1]-1;i>=bptr[p];i--)
					{
						for(j=0;j<U->nnz[i];j++)
						{
							jj = U->index[i][j];
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(y[i],yl[i],y[i],yl[i],y[jj],yl[jj],-U->value[i][j]);
							#else
								LIS_QUAD_FMAD_SSE2(y[i],yl[i],y[i],yl[i],y[jj],yl[jj],-U->value[i][j]);
							#endif
						}
						#ifndef USE_SSE2
							LIS_QUAD_MULD(y[i],yl[i],y[i],yl[i],diag[i]);
						#else
							LIS_QUAD_MULD_SSE2(y[i],yl[i],y[i],yl[i],diag[i]);
						#endif
						if( rptr==NULL )
						{
							x[bindex[i]]  = y[i];
							xl[bindex[i]] = yl[i];
						}
					}
				}
				if( rptr!=NULL )
				{
					#pragma omp for
					for(i=0;i<n;i++)
					{
						x[i]  = y[rindex[rptr[i]]];
						xl[i] = yl[rindex[rptr[i]]];
					}
				}
			}
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
	#endif

	#ifdef _OPENMP
	#pragma omp parallel private(i,j,jj,t,ri,rv)
	#endif
	{
		#ifdef _OPENMP
		#pragma omp for schedule(static,1)
		#endif
		for(p=0;p<nprocs;p++)
		{
			for(i=bptr[p];i<bptr[p+1];i++)
			{
				t  = b[bindex[i]] * (rs ? rs[i] : 1.0);
				ri = L->index[i];
				rv = L->value[i];
				for(j=0,jj=L->nnz[i];j<jj;j++)
				{
					t -= rv[j] * y[ri[j]];
				}
				y[i] = t;
			}
			for(i=bptr[p+1]-1;i>=bptr[p];i--)
			{
				t  = y[i];
				ri = U->index[i];
				rv = U->value[i];
				for(j=0,jj=U->nnz[i];j<jj;j++)
				{
					t -= rv[j] * y[ri[j]];
				}
				y[i] = diag[i] * t;
				if( rptr==NULL ) {
					jj=cg ? cg[i] : i;
					x[bindex[jj]]=y[i]*(cs ? cs[jj] : 1.0);
				}
			}
		}
		if( rptr!=NULL )
		{
			#ifdef _OPENMP
			#pragma omp for
			#endif
			for(i=0;i<n;i++)
			{
				x[i] = y[rindex[rptr[i]]];
			}
		}
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_psolveh_ilutblk"
LIS_INT lis_psolveh_ilutblk(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
	LIS_INT i,j,jj,n;
	LIS_INT nprocs,p;
	LIS_INT *bptr,*bindex,*rptr,*rindex,*ri,*cg;
	LIS_SCALAR t,*b,*x,*y,*diag,*rv,*rs,*cs;
	LIS_MATRIX_ILU L,U;
	LIS_PRECON precon;
	LIS_QUAD_DECLAR;
	#ifdef USE_QUAD_PRECISION
		LIS_SCALAR *bsl,*xl,*yl;
	#endif

	LIS_DEBUG_FUNC_IN;

	precon = solver->precon;
	L      = precon->L;
	U      = precon->U;
	bptr   = precon->bptr;
	bindex = precon->bindex;
	rs=precon->ilut_row_scale;
	cs=precon->ilut_col_scale;
	cg=precon->ilutp_colperm;
	rptr   = precon->rptr;
	rindex = precon->rindex;
	diag   = precon->D->value;
	y = precon->temp->value;
	b = B->value;
	x = X->value;
	n = solver->A->n;
	/* Apply the partition stored by setup, not the current team size. */
	nprocs = L->factor_blocks;
	if(nprocs<1 || U->factor_blocks!=nprocs) return LIS_ERR_ILL_ARG;

	#ifdef USE_QUAD_PRECISION
		if( B->precision!=LIS_PRECISION_DEFAULT )
		{
			bsl = B->value_lo;
			xl  = X->value_lo;
			yl  = precon->temp->value_lo;
			#ifndef USE_SSE2
				#pragma omp parallel private(i,j,jj,p1,p2,tq,bhi,blo,chi,clo,sh,sl,th,tl,eh,el)
			#else
				#pragma omp parallel private(i,j,jj,bh,ch,sh,wh,th,bl,cl,sl,wl,tl,p1,p2,t0,t1,t2,eh)
			#endif
			{
				#pragma omp for schedule(static,1)
				for(p=0;p<nprocs;p++)
				{
					for(i=bptr[p];i<bptr[p+1];i++)
					{
						jj = bindex[i];
						if( rptr==NULL || rindex[rptr[jj]]==i )
						{
							y[i]  = b[jj];
							yl[i] = bsl[jj];
						}
						else
						{
							y[i]  = 0.0;
							yl[i] = 0.0;
						}
					}
					for(i=bptr[p];i<bptr[p+1];i++)
					{
						#ifndef USE_SSE2
							LIS_QUAD_MULD(y[i],yl[i],y[i],yl[i],conj(diag[i]));
						#else
							LIS_QUAD_MULD_SSE2(y[i],yl[i],y[i],yl[i],conj(diag[i]));
						#endif
						for(j=0;j<U->nnz[i];j++)
						{
							jj = U->index[i][j];
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(y[jj],yl[jj],y[jj],yl[jj],y[i],yl[i],-conj(U->value[i][j]));
							#else
								LIS_QUAD_FMAD_SSE2(y[jj],yl[jj],y[jj],yl[jj],y[i],yl[i],-conj(U->value[i][j]));
							#endif
						}
					}
					for(i=bptr[p+1]-1;i>=bptr[p];i--)
					{
						if( rptr==NULL )
						{
							x[bindex[i]]  = y[i];
							xl[bindex[i]] = yl[i];
						}
						for(j=0;j<L->nnz[i];j++)
						{
							jj = L->index[i][j];
							#ifndef USE_SSE2
								LIS_QUAD_FMAD(y[jj],yl[jj],y[jj],yl[jj],y[i],yl[i],-conj(L->value[i][j]));
							#else
								LIS_QUAD_FMAD_SSE2(y[jj],yl[jj],y[jj],yl[jj],y[i],yl[i],-conj(L->value[i][j]));
							#endif
						}
					}
				}
				if( rptr!=NULL )
				{
					#pragma omp for
					for(i=0;i<n;i++)
					{
						x[i]  = 0.0;
						xl[i] = 0.0;
						for(j=rptr[i];j<rptr[i+1];j++)
						{
							jj = rindex[j];
							#ifndef USE_SSE2
								LIS_QUAD_ADD(x[i],xl[i],x[i],xl[i],y[jj],yl[jj]);
							#else
								LIS_QUAD_ADD_SSE2(x[i],xl[i],x[i],xl[i],y[jj],yl[jj]);
							#endif
						}
					}
				}
			}
			LIS_DEBUG_FUNC_OUT;
			return LIS_SUCCESS;
		}
	#endif

	#ifdef _OPENMP
	#pragma omp parallel private(i,j,jj,t,ri,rv)
	#endif
	{
		#ifdef _OPENMP
		#pragma omp for schedule(static,1)
		#endif
		for(p=0;p<nprocs;p++)
		{
			for(i=bptr[p];i<bptr[p+1];i++)
			{
				jj = cg ? cg[i] : i;
				if(rptr==NULL) y[i]=b[bindex[jj]]*(cs ? cs[jj] : 1.0);
				else { jj=bindex[i]; y[i]=rindex[rptr[jj]]==i ? b[jj] : 0.0; }
			}
			for(i=bptr[p];i<bptr[p+1];i++)
			{
				t  = conj(diag[i])*y[i];
				y[i] = t;
				ri = U->index[i];
				rv = U->value[i];
				for(j=0,jj=U->nnz[i];j<jj;j++)
				{
					y[ri[j]] -= conj(rv[j]) * t;
				}
			}
			for(i=bptr[p+1]-1;i>=bptr[p];i--)
			{
				t  = y[i];
				if( rptr==NULL ) x[bindex[i]] = t*(rs ? rs[i] : 1.0);
				ri = L->index[i];
				rv = L->value[i];
				for(j=0,jj=L->nnz[i];j<jj;j++)
				{
					y[ri[j]] -= conj(rv[j]) * t;
				}
			}
		}
		if( rptr!=NULL )
		{
			#ifdef _OPENMP
			#pragma omp for
			#endif
			for(i=0;i<n;i++)
			{
				t = 0.0;
				for(j=rptr[i];j<rptr[i+1];j++)
				{
					t += y[rindex[j]];
				}
				x[i] = t;
			}
		}
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
