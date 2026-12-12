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
 */

#ifdef HAVE_CONFIG_H
	#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
	#include "lis_config_win.h"
#endif
#endif

#include <string.h>
#include "lislib.h"

/************************************************
 * lis_precon_create_ilutblk
 * lis_psolve_ilutblk
 * lis_psolveh_ilutblk
 ************************************************/

#define LIS_ILUTBLK_CHUNK 262144
#define LIS_ILUTBLK_HDR 16

struct LIS_ILUTBLK_ARENA
{
	void *head,*tail;
	LIS_SCALAR *cv;
	LIS_INT *ci;
	LIS_INT used,csz;
};

struct LIS_ILUTBLK_STRUCT
{
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_SCALAR *diag,tol,*rs,*cs;
	LIS_REAL pivot_tol,tau;
	LIS_INT n,nprocs,nmax,lfil;
	LIS_INT bad;
	LIS_INT *perm,*pos,*bptr,*cp,*cg;
	struct LIS_ILUTBLK_ARENA *la,*ua;
	LIS_SCALAR *w,*wn;
	LIS_INT *jbuf,*iw;
};

#undef __FUNC__
#define __FUNC__ "lis_ilutblk_row"
static LIS_INT lis_ilutblk_row(struct LIS_ILUTBLK_ARENA *a, LIS_INT len, LIS_INT **index, LIS_SCALAR **value)
{
	char *c;

	if( len<=0 )
	{
		*index = NULL;
		*value = NULL;
		return LIS_SUCCESS;
	}
	if( a->cv==NULL || a->used+len>a->csz )
	{
		c = (char *)lis_malloc(LIS_ILUTBLK_HDR+a->csz*(sizeof(LIS_SCALAR)+sizeof(LIS_INT)),"lis_ilutblk_row::chunk");
		if( c==NULL )
		{
			LIS_SETERR_MEM(LIS_ILUTBLK_HDR+a->csz*(sizeof(LIS_SCALAR)+sizeof(LIS_INT)));
			return LIS_OUT_OF_MEMORY;
		}
		*(void **)c = a->head;
		if( a->head==NULL ) a->tail = c;
		a->head = c;
		a->cv   = (LIS_SCALAR *)(c+LIS_ILUTBLK_HDR);
		a->ci   = (LIS_INT *)(c+LIS_ILUTBLK_HDR+a->csz*sizeof(LIS_SCALAR));
		a->used = 0;
	}
	*index = a->ci + a->used;
	*value = a->cv + a->used;
	a->used += len;
	return LIS_SUCCESS;
}

static void lis_ilutblk_attach(struct LIS_ILUTBLK_ARENA *a, LIS_INT na, LIS_MATRIX_ILU F)
{
	LIS_INT p;

	for(p=0;p<na;p++)
	{
		if( a[p].head==NULL ) continue;
		*(void **)a[p].tail = F->chunk;
		F->chunk = a[p].head;
	}
}

static void lis_ilutblk_order(LIS_MATRIX A, LIS_INT nprocs, LIS_INT rcm, LIS_INT *perm, LIS_INT *pos)
{
	LIS_INT i,n,p;

	n = A->n;
	for(i=0;i<n;i++) perm[i] = i;
	if( rcm )
	{
		#ifdef _OPENMP
		#pragma omp parallel for schedule(dynamic,1)
		#endif
		for(p=0;p<nprocs;p++)
		{
			LIS_INT i,j,k,v,w,s,is,ie,nl,head,tail,ne;
			LIS_INT *deg,*gp,*cur,*q,*seen,*edge;

			LIS_GET_ISIE(p,nprocs,n,is,ie);
			nl   = ie-is;
			deg  = (LIS_INT *)lis_malloc((5*nl+2)*sizeof(LIS_INT),"lis_ilutblk_order::deg");
			if( deg==NULL ) continue;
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
			edge = (LIS_INT *)lis_malloc((ne+1)*sizeof(LIS_INT),"lis_ilutblk_order::edge");
			if( edge==NULL ) { lis_free(deg); continue; }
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
}

static LIS_INT lis_ilutblk_factor(struct LIS_ILUTBLK_STRUCT *f, LIS_INT p)
{
	LIS_INT err;
	LIS_INT j,k,l,g,is,ie,ro,nl,col,len,lenu,lenl,jpos,jrow,upos,unz;
	LIS_INT n,lfil,nmax,*perm,*pos,*uidx,*tj,*ti,*cp,*inv;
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
	LIS_GET_ISIE(p,f->nprocs,n,is,ie);
	ro  = f->bptr[p];
	nl  = f->bptr[p+1]-ro;
	tw  = &f->w[p*(nmax+1)];
	twn = &f->wn[p*nmax];
	tj  = &f->jbuf[p*nmax];
	ti  = &f->iw[p*nmax];
	cp  = f->cp ? &f->cp[2*p*nmax] : NULL;
	inv = cp ? cp+nmax : NULL;

	for(l=0;l<nl;l++) ti[l] = -1;
	if( cp ) for(l=0;l<nl;l++) cp[l] = inv[l] = l;

	for(l=0;l<nl;l++)
	{
		g = perm[is+l];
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
			t   = A->value[j];
			if( f->rs ) t *= f->rs[is+l];
			if( f->cs && col<n ) t *= f->cs[pos[col]];
			rt = fabs(t);
			if( rt>row_scale ) row_scale = rt;
			if( col>=n ) continue;
			col = pos[col];
			if( col<is || col>=ie ) continue;
			col -= is;
			if( cp ) col = inv[col];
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
		tnorm   = tnorm / (double)k;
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
				if( cp ) col = inv[col];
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
		L->nnz[ro+l] = len;
		err = lis_ilutblk_row(&f->la[p],len,&L->index[ro+l],&L->value[ro+l]);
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
		U->nnz[ro+l] = len;
		err = lis_ilutblk_row(&f->ua[p],len,&U->index[ro+l],&U->value[ro+l]);
		if( err ) return err;
		for(j=0;j<len;j++)
		{
			jpos = ti[j];
			U->index[ro+l][j] = ro + (cp ? cp[tj[jpos]] : tj[jpos]);
			U->value[ro+l][j] = tw[jpos];
		}
		for(j=0;j<lenu;j++) ti[j] = -1;
	}
	if( cp )
	{
		for(l=0;l<nl;l++)
		{
			for(j=0;j<U->nnz[ro+l];j++) U->index[ro+l][j] = ro + inv[U->index[ro+l][j]-ro];
			f->cg[ro+l] = is+cp[l];
		}
	}
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_precon_create_ilutblk"
LIS_INT lis_precon_create_ilutblk(LIS_SOLVER solver, LIS_PRECON precon)
{
	LIS_INT	err;
	LIS_INT	i,j,k,p,is,ie,nl,nprocs,nmax,n,lfil,csz;
	LIS_SCALAR m;
	LIS_REAL mx;
	LIS_MATRIX A;
	LIS_MATRIX_ILU L,U;
	LIS_VECTOR D,temp;
	LIS_INT *bptr,*perm;
	struct LIS_ILUTBLK_STRUCT f;

	LIS_DEBUG_FUNC_IN;

	A      = solver->A;
	n      = A->n;
	f.A    = A;
	f.n    = n;
	f.tol  = solver->params[LIS_PARAMS_DROP-LIS_OPTIONS_LEN];
	f.pivot_tol = solver->params[LIS_PARAMS_ILU_PIVOT_TOL-LIS_OPTIONS_LEN];
	err = lis_precon_check_ilu_pivot_tol(A,f.pivot_tol);
	if( err ) return err;
	m      = solver->params[LIS_PARAMS_RATE-LIS_OPTIONS_LEN];
	#ifdef _OPENMP
		lfil   = (LIS_INT)((double)A->nnz/(2.0*n))*m;
		nprocs = omp_get_max_threads();
	#else
		lfil   = (LIS_INT)(((double)A->nnz/(2.0*n))*m);
		nprocs = 1;
	#endif
	f.nprocs = nprocs;
	f.bad    = -1;
	f.lfil   = lfil;
	f.tau    = solver->ilutp_threshold;
	f.cp     = NULL;
	f.cg     = NULL;
	perm = (LIS_INT *)lis_malloc(2*n*sizeof(LIS_INT),"lis_precon_create_ilutblk::perm");
	if( perm==NULL )
	{
		LIS_SETERR_MEM(2*n*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	f.perm = perm;
	f.pos  = &perm[n];
	lis_ilutblk_order(A,nprocs,solver->ilut_rcm,f.perm,f.pos);

	f.rs = NULL;
	f.cs = NULL;
	if( solver->ilut_rcm || solver->ilut_row_scale || solver->ilut_equil || solver->ilutp_enabled )
	{
		f.rs = (LIS_SCALAR *)lis_malloc(n*sizeof(LIS_SCALAR),"lis_precon_create_ilutblk::rs");
		if( solver->ilut_equil )
			f.cs = (LIS_SCALAR *)lis_malloc(n*sizeof(LIS_SCALAR),"lis_precon_create_ilutblk::cs");
		if( f.rs==NULL || (solver->ilut_equil && f.cs==NULL) )
		{
			LIS_SETERR_MEM(2*n*sizeof(LIS_SCALAR));
			lis_free2(2,f.rs,f.cs);
			return LIS_OUT_OF_MEMORY;
		}
		for(i=0;i<n;i++)
		{
			mx = 0.0;
			for(j=A->ptr[f.perm[i]];j<A->ptr[f.perm[i]+1];j++) mx = _max(mx,fabs(A->value[j]));
			f.rs[i] = mx>0.0 && (solver->ilut_row_scale || solver->ilut_equil) ? 1.0/mx : 1.0;
			if( f.cs ) f.cs[i] = 0.0;
		}
		if( f.cs )
		{
			for(i=0;i<n;i++)
			for(j=A->ptr[f.perm[i]];j<A->ptr[f.perm[i]+1];j++)
			{
				if( A->index[j]<n )
				{
					k = f.pos[A->index[j]];
					f.cs[k] = _max((LIS_REAL)f.cs[k],fabs(f.rs[i]*A->value[j]));
				}
			}
			for(i=0;i<n;i++) f.cs[i] = (LIS_REAL)f.cs[i]>0.0 ? 1.0/f.cs[i] : 1.0;
		}
		precon->ilut_row_scale = f.rs;
		precon->ilut_col_scale = f.cs;
	}

	bptr = (LIS_INT *)lis_malloc((nprocs+1)*sizeof(LIS_INT),"lis_precon_create_ilutblk::bptr");
	if( bptr==NULL )
	{
		LIS_SETERR_MEM((nprocs+1)*sizeof(LIS_INT));
		return LIS_OUT_OF_MEMORY;
	}
	f.bptr = bptr;

	bptr[0] = 0;
	nmax    = 0;
	for(p=0;p<nprocs;p++)
	{
		LIS_GET_ISIE(p,nprocs,n,is,ie);
		nl        = ie-is;
		nmax      = _max(nmax,nl);
		bptr[p+1] = bptr[p]+nl;
	}
	f.nmax = nmax;

	L = NULL;
	U = NULL;
	err = lis_matrix_ilu_create(n,1,&L);
	if( err ) return err;
	err = lis_matrix_ilu_create(n,1,&U);
	if( err ) return err;
	err = lis_matrix_ilu_setCR(L);
	if( err ) return err;
	err = lis_matrix_ilu_setCR(U);
	if( err ) return err;
	err = lis_vector_create(A->comm,&D);
	if( err ) return err;
	err = lis_vector_set_size(D,n,0);
	if( err ) return err;
	f.L    = L;
	f.U    = U;
	f.diag = D->value;
	#ifdef USE_QUAD_PRECISION
	if( solver->options[LIS_OPTIONS_PRECISION]!=LIS_PRECISION_DEFAULT )
		err = lis_vector_createex(LIS_PRECISION_QUAD,A->comm,&temp);
	else
	#endif
	err = lis_vector_create(A->comm,&temp);
	if( err ) return err;
	err = lis_vector_set_size(temp,n,0);
	if( err ) return err;

	f.la =
		(struct LIS_ILUTBLK_ARENA *)lis_malloc(
			2*nprocs*sizeof(struct LIS_ILUTBLK_ARENA),
			"lis_precon_create_ilutblk::arena");
	if( f.la==NULL )
	{
		LIS_SETERR_MEM(2*nprocs*sizeof(struct LIS_ILUTBLK_ARENA));
		return LIS_OUT_OF_MEMORY;
	}
	f.ua = &f.la[nprocs];
	memset(f.la,0,2*nprocs*sizeof(struct LIS_ILUTBLK_ARENA));
	csz = (LIS_INT)(((double)A->nnz/n)*nmax/16.0);
	csz = _max(4096,_min(LIS_ILUTBLK_CHUNK,csz));
	csz = _max(csz,lfil+1);
	for(p=0;p<2*nprocs;p++) f.la[p].csz = csz;

	f.w =
		(LIS_SCALAR *)lis_malloc(
			nprocs*((2*nmax+1)*sizeof(LIS_SCALAR)+(2+2*solver->ilutp_enabled)*nmax*sizeof(LIS_INT)),
			"lis_precon_create_ilutblk::w");
	if( f.w==NULL )
	{
		LIS_SETERR_MEM(
			nprocs*((2*nmax+1)*sizeof(LIS_SCALAR)+(2+2*solver->ilutp_enabled)*nmax*sizeof(LIS_INT)));
		return LIS_OUT_OF_MEMORY;
	}
	f.wn   = f.w + nprocs*(nmax+1);
	f.jbuf = (LIS_INT *)(f.wn + nprocs*nmax);
	f.iw   = f.jbuf + nprocs*nmax;
	if( solver->ilutp_enabled )
	{
		f.cp = f.iw + nprocs*nmax;
		f.cg = (LIS_INT *)lis_malloc(n*sizeof(LIS_INT),"lis_precon_create_ilutblk::cg");
		if( f.cg==NULL )
		{
			LIS_SETERR_MEM(n*sizeof(LIS_INT));
			return LIS_OUT_OF_MEMORY;
		}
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

	lis_ilutblk_attach(f.la,nprocs,L);
	lis_ilutblk_attach(f.ua,nprocs,U);
	lis_free(f.la);
	if( err )
	{
		if( err==LIS_BREAKDOWN )
		{
			LIS_SETERR1(LIS_BREAKDOWN,"ILUT: zero or non-finite pivot at row %D (0-based)\n",f.bad);
		}
		else
		{
			LIS_SETERR(LIS_ERR_OUT_OF_MEMORY,"ILUT: out of memory while factorizing the blocks\n");
		}
		lis_matrix_ilu_destroy(L);
		lis_matrix_ilu_destroy(U);
		lis_vector_destroy(D);
		lis_vector_destroy(temp);
		lis_free2(3,perm,bptr,f.cg);
		return err;
	}

	precon->ilut_perm = perm;
	precon->bptr   = bptr;
	precon->temp   = temp;
	precon->ilutp_colperm = f.cg;
	precon->nprocs = nprocs;
	precon->ilutp_swap_count = 0;
	for(i=0;i<n && f.cg;i++) if( f.cg[i]!=i ) precon->ilutp_swap_count++;
	precon->L = L;
	precon->U = U;
	precon->D = D;

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_psolve_ilutblk"
LIS_INT lis_psolve_ilutblk(LIS_SOLVER solver, LIS_VECTOR B, LIS_VECTOR X)
{
	LIS_INT i,j,jj;
	LIS_INT nprocs,p;
	LIS_INT *bptr,*bindex,*ri,*cg;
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
	bindex = precon->ilut_perm;
	rs     = precon->ilut_row_scale;
	cg     = precon->ilutp_colperm;
	cs     = precon->ilut_col_scale;
	diag   = precon->D->value;
	y = precon->temp->value;
	b = B->value;
	x = X->value;
	nprocs = precon->nprocs;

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
						x[bindex[i]]  = y[i];
						xl[bindex[i]] = yl[i];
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
				jj = cg ? cg[i] : i;
				x[bindex[jj]] = y[i] * (cs ? cs[jj] : 1.0);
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
	LIS_INT i,j,jj;
	LIS_INT nprocs,p;
	LIS_INT *bptr,*bindex,*ri,*cg;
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
	bindex = precon->ilut_perm;
	rs     = precon->ilut_row_scale;
	cg     = precon->ilutp_colperm;
	cs     = precon->ilut_col_scale;
	diag   = precon->D->value;
	y = precon->temp->value;
	b = B->value;
	x = X->value;
	nprocs = precon->nprocs;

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
						x[bindex[i]]  = y[i];
						xl[bindex[i]] = yl[i];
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
				y[i] = b[bindex[jj]] * (cs ? cs[jj] : 1.0);
			}
			for(i=bptr[p];i<bptr[p+1];i++)
			{
				t  = conj(diag[i]*y[i]);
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
				x[bindex[i]] = t * (rs ? rs[i] : 1.0);
				ri = L->index[i];
				rv = L->value[i];
				for(j=0,jj=L->nnz[i];j<jj;j++)
				{
					y[ri[j]] -= conj(rv[j]) * t;
				}
			}
		}
	}

	LIS_DEBUG_FUNC_OUT;
	return LIS_SUCCESS;
}
