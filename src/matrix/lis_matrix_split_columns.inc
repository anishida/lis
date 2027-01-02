/* One index width of lis_split_triangular_from_columns; see lis_matrix_split_columns.c. */
void SC_NAME(lis_split_triangular_columns_free)(SC_OUT *out)
{
    if(!out)return;
    lis_free(out->ptr);lis_free(out->index);
    lis_free(out->diag);lis_free(out->lower);lis_free(out->upper);
    memset(out,0,sizeof(*out));
}

LIS_INT SC_NAME(lis_split_triangular_from_columns)(SC_INDEX n,const double diag[],const SC_INDEX ptr[],
    const SC_INDEX index[],const double values[],SC_INDEX origin,SC_OUT *out)
{
    /* row, col, val: entries above the diagonal by row. end[i] is the end of row i once
     * they are filled, and so the start of row i+1. */
    SC_INDEX *end=NULL,*col=NULL,i,j,k,u,m=0,nnz;
    double *val=NULL;
    int pass;
    LIS_INT err=LIS_OUT_OF_MEMORY;

    if(out)memset(out,0,sizeof(*out));
    if(!out || n<1 || (uint64_t)n>=SIZE_MAX/sizeof(double)-2 || !ptr || (origin!=0 && origin!=1) || ptr[0]!=origin || ptr[n]<origin)goto invalid;
    nnz=ptr[n]-origin;
    if((nnz && (!index || !values)) ||
       (uint64_t)nnz>=SIZE_MAX/sizeof(double)-2)goto invalid;
    for(j=0;j<n;j++)
    {
        if(ptr[j+1]<ptr[j] || ptr[j+1]>ptr[n])goto invalid;
        for(k=ptr[j]-origin;k<ptr[j+1]-origin;k++)
            if(index[k]<origin || index[k]-origin>=n || (k>ptr[j]-origin && index[k]<index[k-1]))goto invalid;
    }
    end=(SC_INDEX *)lis_malloc(((size_t)n+2)*sizeof(*end),"lis_split_triangular_from_columns::end");
    col=(SC_INDEX *)lis_malloc(((size_t)nnz+1)*sizeof(*col),"lis_split_triangular_from_columns::col");
    val=(double *)lis_malloc(((size_t)nnz+1)*sizeof(*val),"lis_split_triangular_from_columns::val");
    out->ptr=(SC_INDEX *)lis_malloc(((size_t)n+1)*sizeof(*out->ptr),"lis_split_triangular_from_columns::ptr");
    out->diag=(double *)lis_malloc((size_t)n*sizeof(double),"lis_split_triangular_from_columns::diag");
    if(!end || !col || !val || !out->ptr || !out->diag)goto fail;

    memset(end,0,((size_t)n+2)*sizeof(*end));
    for(j=0;j<n;j++)
    {
        out->diag[j]=diag?diag[j]:0.0;
        for(k=ptr[j]-origin;k<ptr[j+1]-origin;k++)if(index[k]-origin<j)end[index[k]-origin+2]++;
    }
    for(i=0;i<n;i++)end[(size_t)i+2]+=end[(size_t)i+1];
    for(j=0;j<n;j++)for(k=ptr[j]-origin;k<ptr[j+1]-origin;k++)
    {
        i=index[k]-origin;
        if(i<j){u=end[i+1]++;col[u]=j;val[u]=values[k];}   /* ascending columns */
        else if(i==j)out->diag[j]+=values[k];
    }

    /* Merge column j below the diagonal with row j right of it: count, then fill. */
    for(pass=0;pass<2;pass++)
    {
        if(pass)
        {
            out->index=(SC_INDEX *)lis_malloc(((size_t)m+1)*sizeof(*out->index),"lis_split_triangular_from_columns::index");
            out->lower=(double *)lis_malloc(((size_t)m+1)*sizeof(double),"lis_split_triangular_from_columns::lower");
            out->upper=(double *)lis_malloc(((size_t)m+1)*sizeof(double),"lis_split_triangular_from_columns::upper");
            if(!out->index || !out->lower || !out->upper)goto fail;
        }
        m=0;
        for(j=0;j<n;j++)
        {
            const SC_INDEX kend=ptr[j+1]-origin,uend=end[j+1];
            out->ptr[j]=m+origin;
            for(k=ptr[j]-origin;k<kend && index[k]-origin<=j;k++);
            u=end[j];
            while(k<kend || u<uend)
            {
                const SC_INDEX row=k<kend && (u==uend || index[k]-origin<=col[u]) ? index[k]-origin : col[u];
                double low=0,up=0;
                for(;k<kend && index[k]-origin==row;k++)low+=values[k];
                for(;u<uend && col[u]==row;u++)up+=val[u];
                if(pass){out->index[m]=row+origin;out->lower[m]=low;out->upper[m]=up;}
                m++;
            }
        }
        out->ptr[n]=m+origin;
    }
    out->n=n;out->nnz=m;
    lis_free(end);lis_free(col);lis_free(val);
    return LIS_SUCCESS;
invalid:
    err=LIS_ERR_ILL_ARG;
    LIS_SETERR(err,"invalid matrix columns\n");
fail:
    lis_free(end);lis_free(col);lis_free(val);
    SC_NAME(lis_split_triangular_columns_free)(out);
    return err;
}
