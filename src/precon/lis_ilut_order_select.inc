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

/* A forest has a fill-free ordering: repeatedly remove leaves and
 * isolated vertices. Use the output array as the queue. A graph with a
 * cycle may leave a nonempty core; in that case discard the candidate.
 * Allocation failure is not fatal because this is an optional shortcut. */
static int lis_ilut_nd_forest(LIS_MATRIX A, LIS_INT *perm)
{
    const LIS_INT n = A->n;
    LIS_INT *degree;
    LIS_INT i, k, v, u, head=0, tail=0;

    if((size_t)n>SIZE_MAX/sizeof(*degree)) return 0;
    degree=malloc((size_t)n*sizeof(*degree));
    if(!degree) return 0;
    for(i=0; i<n; i++) {
        degree[i]=0;
        for(k=A->ptr[i]; k<A->ptr[i+1]; k++)
            if(A->index[k]!=i) degree[i]++;
        if(degree[i]<=1) perm[tail++]=i;
    }
    while(head<tail) {
        v=perm[head++];
        degree[v]=-1;
        for(k=A->ptr[v]; k<A->ptr[v+1]; k++) {
            u=A->index[k];
            if(degree[u]>0 && --degree[u]==1) perm[tail++]=u;
        }
    }
    free(degree);
    return head==n;
}

/* Native ND is a candidate, not an unconditional replacement for MD.
 * Try the existing exact MD ordering with a strictly smaller fill cap.
 * Its OOM status can mean either a cap rejection or workspace allocation
 * failure. In either case keep an already valid ND candidate. If ND cannot
 * fit, try MD at the user's original cap. Propagate unsupported input and
 * other hard errors. No numerical factor rows are allocated here. */
static LIS_INT lis_ilut_nd_select(LIS_MATRIX A, LIS_INT *perm, uint64_t limit)
{
    const LIS_INT n = A->n;
    LIS_INT *md_perm = NULL;
    LIS_INT i, k, err;
    int groups, nd_err;
    uint64_t predicted, input_offdiag;

    if(sizeof(LIS_INT)!=sizeof(int) || n>=INT_MAX || A->nnz>INT_MAX)
        return LIS_ERR_NOT_IMPLEMENTED;
    if(n<=0 || A->nnz<0 || !perm) return LIS_ERR_ILL_ARG;
    nd_err=nd_validate((int)n,(int)A->nnz,(const int *)A->ptr,
        (const int *)A->index);
    if(nd_err==3) return LIS_ERR_NOT_IMPLEMENTED;
    if(nd_err) return LIS_ERR_ILL_ARG;

    /* No ordering can use fewer off-diagonal entries than the input. */
    input_offdiag = (uint64_t)A->nnz;
    for(i=0; i<n; i++)
        for(k=A->ptr[i]; k<A->ptr[i+1]; k++)
            if(A->index[k]==i) input_offdiag--;
    if(input_offdiag>limit) return LIS_OUT_OF_MEMORY;
    if(input_offdiag/2<(uint64_t)n && lis_ilut_nd_forest(A,perm))
        return LIS_SUCCESS;

    /* Detect a perfect natural elimination order, including band graphs.
     * Stop as soon as the original off-diagonal count is exceeded. */
    for(i=0; i<n; i++) perm[i]=i;
    nd_err=native_nd_count((int)n,(const int *)A->ptr,
        (const int *)A->index,(const int *)perm,input_offdiag,&predicted);
    if(!nd_err) return LIS_SUCCESS;
    if(nd_err!=1) return LIS_ERR_ILL_ARG;

    nd_err = native_nd_compressed_impl((int)n, (int)A->nnz,
        (const int *)A->ptr, (const int *)A->index, (int *)perm,
        NULL, &groups, 1);
    if(!nd_err)
        nd_err = native_nd_count((int)n, (const int *)A->ptr,
            (const int *)A->index, (const int *)perm, limit, &predicted);
    if(nd_err==1) return lis_ilut_min_degree(A, perm, limit);
    if(nd_err==3) return LIS_ERR_NOT_IMPLEMENTED;
    if(nd_err) return LIS_ERR_ILL_ARG;
    if(predicted<=input_offdiag) return LIS_SUCCESS;

    /* Preserve ND on ties. The count is even and is at least two here. */
    if((size_t)n>SIZE_MAX/sizeof(*md_perm)) return LIS_SUCCESS;
    md_perm = malloc((size_t)n*sizeof(*md_perm));
    if(!md_perm) return LIS_SUCCESS;
    err = lis_ilut_min_degree(A, md_perm, predicted-2);
    if(err==LIS_SUCCESS)
        memcpy(perm, md_perm, (size_t)n*sizeof(*perm));
    else if(err==LIS_OUT_OF_MEMORY)
        err = LIS_SUCCESS;
    free(md_perm);
    return err;
}
