/* Generic graph queries derived from matrix entries. */

#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif

#include <math.h>
#ifdef _COMPLEX
#include <complex.h>
#endif
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "lislib.h"
#include "lis_precon.h"
#include "lis_matrix_graph.h"

typedef struct
{
    LIS_INT col;
    LIS_SCALAR value;
} LIS_MATRIX_GRAPH_ENTRY;

static int
lis_matrix_graph_entry_compare(
    const void *a,
    const void *b)
{
    const LIS_MATRIX_GRAPH_ENTRY *ea;
    const LIS_MATRIX_GRAPH_ENTRY *eb;

    ea = (const LIS_MATRIX_GRAPH_ENTRY *)a;
    eb = (const LIS_MATRIX_GRAPH_ENTRY *)b;
    if(ea->col<eb->col) return -1;
    if(ea->col>eb->col) return 1;
    return 0;
}

static LIS_REAL
lis_matrix_graph_scalar_abs(
    LIS_SCALAR value)
{
#ifdef _COMPLEX
    return (LIS_REAL)cabs(value);
#else
    return (LIS_REAL)fabs(value);
#endif
}

static LIS_INT
lis_matrix_graph_find(
    LIS_INT *parent,
    LIS_INT x)
{
    LIS_INT root;
    LIS_INT next;

    root = x;
    while(parent[root]!=root) root = parent[root];

    while(parent[x]!=x)
    {
        next = parent[x];
        parent[x] = root;
        x = next;
    }

    return root;
}

static void
lis_matrix_graph_union(
    LIS_INT *parent,
    LIS_INT *rank,
    LIS_INT a,
    LIS_INT b)
{
    LIS_INT ra;
    LIS_INT rb;

    ra = lis_matrix_graph_find(parent,a);
    rb = lis_matrix_graph_find(parent,b);
    if(ra==rb) return;

    if(rank[ra]<rank[rb]) parent[ra] = rb;
    else if(rank[ra]>rank[rb]) parent[rb] = ra;
    else
    {
        parent[rb] = ra;
        rank[ra]++;
    }
}

/* Nodes with an order-independent hash of their neighbours, itself included. */
typedef struct { uint64_t h1,h2; LIS_INT count,node; } LIS_NODE_KEY;
typedef struct { LIS_INT label,row; } LIS_NODE_LABEL;

static int lis_node_key_compare(const void *ap,const void *bp)
{
    const LIS_NODE_KEY *a=(const LIS_NODE_KEY *)ap,*b=(const LIS_NODE_KEY *)bp;
    if(a->count!=b->count) return a->count<b->count?-1:1;
    if(a->h1!=b->h1) return a->h1<b->h1?-1:1;
    if(a->h2!=b->h2) return a->h2<b->h2?-1:1;
    return (a->node>b->node)-(a->node<b->node);
}
static int lis_node_label_compare(const void *ap,const void *bp)
{
    const LIS_NODE_LABEL *a=(const LIS_NODE_LABEL *)ap,*b=(const LIS_NODE_LABEL *)bp;
    if(a->label!=b->label) return a->label<b->label?-1:1;
    return (a->row>b->row)-(a->row<b->row);
}
static uint64_t lis_node_mix(uint64_t x)
{
    x+=UINT64_C(0x9e3779b97f4a7c15);
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
/* Packs the nodes of every set, in order, into groups of at most size unknowns.
 * set[k] holds the first node of the set of node k; open and fill are work arrays.
 * Returns the number of groups, and the group of every node in out if not NULL. */
static LIS_INT lis_node_pack(LIS_INT nn,const LIS_INT *set,const LIS_INT *len,LIS_INT size,
                             LIS_INT *open,LIS_INT *fill,LIS_INT *out)
{
    LIS_INT k,groups=0;
    for(k=0;k<nn;k++)
    {
        LIS_INT s=set[k];
        if(s==k || fill[s]+len[k]>size) { open[s]=groups++;fill[s]=0; }
        fill[s]+=len[k];
        if(out) out[k]=open[s];
    }
    return groups;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_find_node_groups"
LIS_INT
lis_matrix_find_node_groups(
    LIS_MATRIX A,
    LIS_INT block,
    const LIS_INT *node,
    LIS_INT max_size,
    LIS_INT *group,
    LIS_INT *size)
{
    LIS_INT n,nn=0,i,j,k,q,err=LIS_SUCCESS,largest=0,best;
    LIS_INT *work=NULL,*id,*start,*rows,*mark,*set,*len,*total,*open,*fill,*out;
    LIS_NODE_KEY *key=NULL;
    LIS_NODE_LABEL *label=NULL;

    LIS_DEBUG_FUNC_IN;

    if(A==NULL || group==NULL || size==NULL || max_size<1 || (node==NULL && block<1))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid node group arguments\n");
        return LIS_ERR_ILL_ARG;
    }
    err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
    if(err) return err;
    if(A->nprocs!=1 || A->n!=A->gn || A->matrix_type!=LIS_MATRIX_CSR || A->is_splited)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"node groups require a serial, unsplit CSR matrix\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }
    n = A->n;
    if(node==NULL && n%block)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"block does not divide the matrix size\n");
        return LIS_ERR_ILL_ARG;
    }
    if(n==0)
    {
        *size = 1;
        return LIS_SUCCESS;
    }
    if((size_t)n>((size_t)-1)/(11*sizeof(LIS_NODE_KEY))) return LIS_OUT_OF_MEMORY;
    work = (LIS_INT *)lis_malloc((10*(size_t)n+1)*sizeof(LIS_INT),"lis_matrix_find_node_groups::work");
    key = (LIS_NODE_KEY *)lis_malloc((size_t)n*sizeof(*key),"lis_matrix_find_node_groups::key");
    if(node) label = (LIS_NODE_LABEL *)lis_malloc((size_t)n*sizeof(*label),"lis_matrix_find_node_groups::label");
    if(work==NULL || key==NULL || (node && label==NULL)) { err=LIS_OUT_OF_MEMORY;goto done; }
    id=work;rows=id+n;mark=rows+n;set=mark+n;len=set+n;total=len+n;
    open=total+n;fill=open+n;out=fill+n;start=out+n; /* start: n+1 */

    /* Nodes 0,1,... by first appearance. mark: first row of the label of row i. */
    if(node)
    {
        for(i=0;i<n;i++) { label[i].label=node[i];label[i].row=i; }
        qsort(label,(size_t)n,sizeof(*label),lis_node_label_compare);
        for(i=0;i<n;i++)
            mark[label[i].row]=i && label[i].label>=0 && label[i].label==label[i-1].label
                ?mark[label[i-1].row]:label[i].row;
    }
    else for(i=0;i<n;i++) mark[i]=i-i%block;
    for(i=0;i<n;i++)
    {
        if(mark[i]==i) { len[nn]=0;id[i]=nn++; }
        else id[i]=id[mark[i]];
        if(++len[id[i]]>largest) largest=len[id[i]];
    }
    for(start[0]=0,k=0;k<nn;k++) { start[k+1]=start[k]+len[k];fill[k]=start[k]; }
    for(i=0;i<n;i++) rows[fill[id[i]]++]=i;

    /* Neighbours of every node, itself included. */
    for(k=0;k<nn;k++) mark[k]=-1;
    for(k=0;k<nn;k++)
    {
        uint64_t h=lis_node_mix((uint64_t)k);
        key[k].node=k;key[k].count=1;key[k].h1=h;key[k].h2=lis_node_mix(h);mark[k]=k;
        for(q=start[k];q<start[k+1];q++) for(j=A->ptr[rows[q]];j<A->ptr[rows[q]+1];j++)
        {
            LIS_INT c=A->index[j];
            if(c<0 || c>=n) { err=LIS_ERR_ILL_ARG;goto done; }
            c=id[c];
            if(mark[c]==k) continue;
            mark[c]=k;key[k].count++;
            h=lis_node_mix((uint64_t)c);key[k].h1+=h;key[k].h2+=lis_node_mix(h);
        }
        set[k]=k;total[k]=len[k];
    }
    /* Equal hashes are compared entry by entry with the first node of the run. */
    qsort(key,(size_t)nn,sizeof(*key),lis_node_key_compare);
    for(k=0;k<nn;k++) mark[k]=-1;
    for(i=0;i<nn;i=j)
    {
        LIS_INT first=key[i].node;
        for(j=i+1;j<nn && key[j].count==key[i].count && key[j].h1==key[i].h1 && key[j].h2==key[i].h2;j++);
        if(j==i+1) continue;
        mark[first]=first;
        for(q=start[first];q<start[first+1];q++)
            for(k=A->ptr[rows[q]];k<A->ptr[rows[q]+1];k++) mark[id[A->index[k]]]=first;
        for(k=i+1;k<j;k++)
        {
            LIS_INT other=key[k].node,p,same=mark[other]==first;
            for(q=start[other];q<start[other+1] && same;q++)
                for(p=A->ptr[rows[q]];p<A->ptr[rows[q]+1] && same;p++)
                    same=mark[id[A->index[p]]]==first;
            if(same) { set[other]=first;total[first]+=len[other]; }
        }
    }
    /* The largest size of a set that needs little padding. */
    best=largest;
    if(max_size>n) max_size=n;
    for(i=0;i<n;i++) mark[i]=0;      /* mark[s-1]: a set has s unknowns */
    for(k=0;k<nn;k++) if(set[k]==k) mark[total[k]-1]=1;
    for(i=max_size;i>largest;i--)
    {
        double slots;
        if(!mark[i-1]) continue;
        slots=(double)lis_node_pack(nn,set,len,i,open,fill,NULL)*(double)i;
        if(slots<=1.1*(double)n) { best=i;break; }
    }
    if(best==largest) for(k=0;k<nn;k++) out[k]=k;
    else (void)lis_node_pack(nn,set,len,best,open,fill,out);
    for(i=0;i<n;i++) group[i]=out[id[i]];
    *size=best;
done:
    if(work) lis_free(work);
    if(key) lis_free(key);
    if(label) lis_free(label);
    if(err)
    {
        LIS_SETERR(err,"node groups could not be determined\n");
        return err;
    }
    LIS_DEBUG_FUNC_OUT;
    return LIS_SUCCESS;
}

#undef __FUNC__
#define __FUNC__ "lis_matrix_connected_components"
LIS_INT
lis_matrix_connected_components(
    LIS_MATRIX A,
    LIS_REAL drop_tolerance,
    LIS_INT *labels,
    LIS_INT *component_count)
{
    LIS_MATRIX C;
    LIS_MATRIX active;
    LIS_PRECON_ROW_SOURCE row;
    LIS_MATRIX_GRAPH_ENTRY *entries;
    LIS_INT entry_capacity;
    LIS_INT *parent;
    LIS_INT *rank;
    LIS_INT *root_label;
    LIS_INT i,k,j,root,count,err;
    LIS_INT row_source_ready;

    LIS_DEBUG_FUNC_IN;

    if(A==NULL || labels==NULL || component_count==NULL ||
       !(drop_tolerance>=(LIS_REAL)0.0))
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"invalid matrix connected-components arguments\n");
        return LIS_ERR_ILL_ARG;
    }

    err = lis_matrix_check(A,LIS_MATRIX_CHECK_ALL);
    if(err) return err;

    if(A->nprocs!=1 || A->n!=A->gn)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "distributed matrix connected components are not implemented\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    if(A->n==0)
    {
        *component_count = 0;
        return LIS_SUCCESS;
    }

    if(A->matrix_type==LIS_MATRIX_OPERATOR)
    {
        LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,
            "matrix connected components require explicit or row-backed matrix entries\n");
        return LIS_ERR_NOT_IMPLEMENTED;
    }

    C = NULL;
    active = A;
    if(A->matrix_type!=LIS_MATRIX_CSR && A->matrix_type!=LIS_MATRIX_USER)
    {
        err = lis_matrix_duplicate(A,&C);
        if(err) return err;
        err = lis_matrix_set_type(C,LIS_MATRIX_CSR);
        if(!err) err = lis_matrix_convert(A,C);
        if(err)
        {
            lis_matrix_destroy(C);
            return err;
        }
        active = C;
    }

    parent = NULL;
    rank = NULL;
    root_label = NULL;
    entries = NULL;
    entry_capacity = 0;
    row_source_ready = LIS_FALSE;

    parent = (LIS_INT *)lis_malloc(active->n*sizeof(LIS_INT),
        "lis_matrix_connected_components::parent");
    rank = (LIS_INT *)lis_malloc(active->n*sizeof(LIS_INT),
        "lis_matrix_connected_components::rank");
    root_label = (LIS_INT *)lis_malloc(active->n*sizeof(LIS_INT),
        "lis_matrix_connected_components::root_label");
    if(parent==NULL || rank==NULL || root_label==NULL)
    {
        err = LIS_ERR_OUT_OF_MEMORY;
        LIS_SETERR_MEM(3*active->n*sizeof(LIS_INT));
        goto cleanup;
    }

    for(i=0;i<active->n;i++)
    {
        parent[i] = i;
        rank[i] = 0;
        root_label[i] = -1;
    }

    err = lis_precon_row_source_init(active,&row);
    if(err) goto cleanup;
    row_source_ready = LIS_TRUE;

    for(i=0;i<active->n;i++)
    {
        err = lis_precon_row_source_get(&row,i);
        if(err) goto cleanup;

        /* Ascending without duplicates, as assembled by most codes: no copy.
         * Nearly all neighbours are in the component already. */
        for(k=1;k<row.nnz && row.index[k-1]<row.index[k];k++) ;
        if(k>=row.nnz && (row.nnz<=0 ||
           (row.index[0]>=0 && row.index[row.nnz-1]<active->n)))
        {
            root = lis_matrix_graph_find(parent,i);
            for(k=0;k<row.nnz;k++)
            {
                if(parent[row.index[k]]==root ||
                   !(lis_matrix_graph_scalar_abs(row.value[k])>drop_tolerance))
                    continue;
                lis_matrix_graph_union(parent,rank,i,row.index[k]);
                root = lis_matrix_graph_find(parent,i);
            }
            continue;
        }

        if(row.nnz>entry_capacity)
        {
            LIS_MATRIX_GRAPH_ENTRY *tmp;
            tmp = (LIS_MATRIX_GRAPH_ENTRY *)lis_realloc(
                entries,row.nnz*sizeof(LIS_MATRIX_GRAPH_ENTRY));
            if(tmp==NULL)
            {
                err = LIS_ERR_OUT_OF_MEMORY;
                LIS_SETERR_MEM(row.nnz*sizeof(LIS_MATRIX_GRAPH_ENTRY));
                goto cleanup;
            }
            entries = tmp;
            entry_capacity = row.nnz;
        }

        for(k=0;k<row.nnz;k++)
        {
            if(row.index[k]<0 || row.index[k]>=active->n)
            {
                LIS_SETERR(LIS_ERR_ILL_ARG,
                    "matrix graph row contains an out-of-range column\n");
                err = LIS_ERR_ILL_ARG;
                goto cleanup;
            }
            entries[k].col = row.index[k];
            entries[k].value = row.value[k];
        }

        for(k=1;k<row.nnz && row.index[k-1]<=row.index[k];k++) ;
        if(k<row.nnz)
            qsort(entries,(size_t)row.nnz,sizeof(*entries),
                  lis_matrix_graph_entry_compare);

        k = 0;
        while(k<row.nnz)
        {
            LIS_INT col;
            LIS_SCALAR combined;

            col = entries[k].col;
            combined = entries[k].value;
            j = k+1;
            while(j<row.nnz && entries[j].col==col)
            {
                combined += entries[j].value;
                j++;
            }

            if(col!=i && lis_matrix_graph_scalar_abs(combined)>drop_tolerance)
                lis_matrix_graph_union(parent,rank,i,col);

            k = j;
        }
    }

    count = 0;
    for(i=0;i<active->n;i++)
    {
        root = lis_matrix_graph_find(parent,i);
        if(root_label[root]<0) root_label[root] = count++;
        labels[i] = root_label[root];
    }

    *component_count = count;
    err = LIS_SUCCESS;

cleanup:
    if(row_source_ready) lis_precon_row_source_destroy(&row);
    lis_free(entries);
    lis_free(root_label);
    lis_free(rank);
    lis_free(parent);
    if(C) lis_matrix_destroy(C);

    LIS_DEBUG_FUNC_OUT;
    return err;
}


#if !defined(USE_MPI) && !defined(_COMPLEX) && !defined(USE_COMPLEX)
/* Scratch is linear in n, including for heavily disconnected systems.
 * Column duplicates are combined before taking absolute values. */
typedef struct
{
    LIS_INT column_mark,component_mark;
    LIS_SCALAR value,component_sum;
    LIS_REAL row_norm,diagonal,defect;
    LIS_INT label,flags,size,column_nonzero;
} LIS_SINGULAR_ROW;

static LIS_INT lis_singular_combine_row(LIS_MATRIX a,LIS_INT i,
    LIS_SINGULAR_ROW *work,LIS_INT *touched,LIS_INT *count)
{
    LIS_INT k,j;
    LIS_SCALAR v;
    *count=0;
    for(k=a->ptr[i];k<a->ptr[i+1];k++)
    {
        j=a->index[k];v=a->value[k];
        if(j<0 || j>=a->n)return LIS_ERR_ILL_ARG;
        if(!isfinite((double)v))return LIS_BREAKDOWN;
        if(work[j].column_mark!=i)
        {
            work[j].column_mark=i;work[j].value=v;
            touched[(*count)++]=j;
        }
        else
        {
            work[j].value+=v;
            if(!isfinite((double)work[j].value))return LIS_BREAKDOWN;
        }
    }
    return LIS_SUCCESS;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_matrix_diagnose_singularity_v1"
LIS_INT lis_matrix_diagnose_singularity_v1(
    LIS_MATRIX a,LIS_REAL graph_drop,LIS_REAL exact_tol,
    LIS_REAL near_tol,LIS_REAL small_tol,
    LIS_INT labels[],LIS_INT flags[],
    LIS_MATRIX_COMPONENT_DIAGNOSTIC_V1 components[],
    LIS_MATRIX_SINGULARITY_REPORT_V1 *report)
{
#if defined(USE_MPI) || defined(_COMPLEX) || defined(USE_COMPLEX)
    (void)a;(void)graph_drop;(void)exact_tol;(void)near_tol;(void)small_tol;
    (void)labels;(void)flags;(void)components;(void)report;
    LIS_SETERR(LIS_ERR_NOT_IMPLEMENTED,"singularity diagnostics require a non-MPI real build\n");
    return LIS_ERR_NOT_IMPLEMENTED;
#else
    LIS_SINGULAR_ROW *work=NULL;
    LIS_INT *parent=NULL,*rank=NULL,*root_label=NULL,*touched=NULL,*groups=NULL;
    LIS_MATRIX_SINGULARITY_REPORT_V1 out;
    LIS_INT n,i,j,k,c,ncols,ngroups,root,err=LIS_SUCCESS;
    LIS_REAL mag,row_norm,scale=0;
    if(!a || !report || !isfinite((double)graph_drop) || graph_drop<0 ||
       !isfinite((double)exact_tol) || exact_tol<0 ||
       !isfinite((double)near_tol) || near_tol<exact_tol ||
       !isfinite((double)small_tol) || small_tol<0 || small_tol>=1)
        return LIS_ERR_ILL_ARG;
    if(sizeof(LIS_SCALAR)!=8 || a->nprocs!=1 ||
       a->matrix_type!=LIS_MATRIX_CSR || a->is_scaled || a->is_splited)
        return LIS_ERR_NOT_IMPLEMENTED;
    err=lis_matrix_check(a,LIS_MATRIX_CHECK_ALL);if(err)return err;
    n=a->n;
    if(n<0 || n!=a->gn)return LIS_ERR_ILL_ARG;
    memset(&out,0,sizeof(out));out.n=n;
    if(n==0){*report=out;return LIS_SUCCESS;}
    if(!labels || !flags || !components || !a->ptr ||
       a->nnz<0 || (a->nnz && (!a->index || !a->value)) ||
       a->ptr[0]!=0 || a->ptr[n]!=a->nnz)
        return LIS_ERR_ILL_ARG;
    for(i=0;i<n;i++)
        if(a->ptr[i]<0 || a->ptr[i+1]<a->ptr[i] || a->ptr[i+1]>a->nnz)
            return LIS_ERR_ILL_ARG;
    if((size_t)n>SIZE_MAX/sizeof(*work) ||
       (size_t)n>SIZE_MAX/sizeof(*parent))return LIS_OUT_OF_MEMORY;

    work=(LIS_SINGULAR_ROW*)lis_calloc((size_t)n*sizeof(*work),"singularity rows");
    if(!work){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    parent=(LIS_INT*)lis_malloc((size_t)n*sizeof(*parent),"singularity parent");
    if(!parent){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    rank=(LIS_INT*)lis_malloc((size_t)n*sizeof(*rank),"singularity rank");
    if(!rank){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    root_label=(LIS_INT*)lis_malloc((size_t)n*sizeof(*root_label),"singularity root labels");
    if(!root_label){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    touched=(LIS_INT*)lis_malloc((size_t)n*sizeof(*touched),"singularity touched columns");
    if(!touched){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    groups=(LIS_INT*)lis_malloc((size_t)n*sizeof(*groups),"singularity touched components");
    if(!groups){err=LIS_OUT_OF_MEMORY;goto cleanup;}
    for(i=0;i<n;i++)
    {
        parent[i]=i;rank[i]=0;root_label[i]=-1;
        work[i].column_mark=work[i].component_mark=-1;
    }

    /* First pass: algebraic CSR semantics, scale, DOF diagnostics,
     * and weak components of the thresholded graph. */
    for(i=0;i<n;i++)
    {
        err=lis_singular_combine_row(a,i,work,touched,&ncols);if(err)goto cleanup;
        row_norm=0;
        for(k=0;k<ncols;k++)
        {
            j=touched[k];mag=fabs(work[j].value);
            row_norm+=mag;
            if(mag>0)work[j].column_nonzero=1;
            if(j!=i && mag>graph_drop)
                lis_matrix_graph_union(parent,rank,i,j);
        }
        if(!isfinite((double)row_norm)){err=LIS_BREAKDOWN;goto cleanup;}
        work[i].row_norm=row_norm;
        if(row_norm>scale)scale=row_norm;
        if(work[i].column_mark!=i)
            work[i].flags|=LIS_SINGULAR_MISSING_DIAG;
        else work[i].diagonal=fabs(work[i].value);
        if(work[i].diagonal==0)work[i].flags|=LIS_SINGULAR_ZERO_DIAG;
        if(row_norm==0)work[i].flags|=LIS_SINGULAR_ZERO_ROW;
    }
    out.operator_scale=scale;
    for(i=0;i<n;i++)
    {
        root=lis_matrix_graph_find(parent,i);
        if(root_label[root]<0)root_label[root]=out.component_count++;
        c=root_label[root];work[i].label=c;work[c].size++;
        if(!work[i].column_nonzero)work[i].flags|=LIS_SINGULAR_ZERO_COLUMN;
        if(scale>0 && work[i].row_norm>0 && work[i].row_norm/scale<=small_tol)
            work[i].flags|=LIS_SINGULAR_SMALL_ROW;
        if(work[i].row_norm>0 && work[i].diagonal>0 &&
           work[i].diagonal/work[i].row_norm<=small_tol)
            work[i].flags|=LIS_SINGULAR_SMALL_DIAG;
        if(work[i].flags&LIS_SINGULAR_ZERO_ROW)out.zero_rows++;
        if(work[i].flags&LIS_SINGULAR_ZERO_COLUMN)out.zero_columns++;
        if(work[i].flags&LIS_SINGULAR_MISSING_DIAG)out.missing_diagonals++;
        if(work[i].flags&LIS_SINGULAR_ZERO_DIAG)out.zero_diagonals++;
        if(work[i].flags&LIS_SINGULAR_SMALL_ROW)out.small_rows++;
        if(work[i].flags&LIS_SINGULAR_SMALL_DIAG)out.small_diagonals++;
        work[i].column_mark=-1;
    }

    /* Second pass: compute A times all component indicators together.
     * Even graph-dropped couplings contribute to the defect, including
     * entries in rows outside the indicator's support. Normalize before
     * accumulation to avoid overflow in the squared norm. */
    if(scale>0)
        for(i=0;i<n;i++)
        {
            err=lis_singular_combine_row(a,i,work,touched,&ncols);if(err)goto cleanup;
            ngroups=0;
            for(k=0;k<ncols;k++)
            {
                j=touched[k];c=work[j].label;
                if(work[c].component_mark!=i)
                {
                    work[c].component_mark=i;work[c].component_sum=0;
                    groups[ngroups++]=c;
                }
                work[c].component_sum+=work[j].value/scale;
            }
            for(k=0;k<ngroups;k++)
            {
                c=groups[k];
                work[c].defect=hypot(work[c].defect,work[c].component_sum);
                if(!isfinite((double)work[c].defect)){err=LIS_BREAKDOWN;goto cleanup;}
            }
        }

    /* Publish only after all computations have succeeded. */
    for(c=0;c<out.component_count;c++)
    {
        components[c].size=work[c].size;
        components[c].indicator_defect=work[c].defect/sqrt((double)work[c].size);
        if(components[c].indicator_defect<=exact_tol)
        {
            components[c].indicator_class=LIS_SINGULAR_INDICATOR_EXACT;
            out.exact_indicators++;
        }
        else if(components[c].indicator_defect<=near_tol)
        {
            components[c].indicator_class=LIS_SINGULAR_INDICATOR_NEAR;
            out.near_indicators++;
        }
        else components[c].indicator_class=LIS_SINGULAR_INDICATOR_OTHER;
    }
    for(i=0;i<n;i++){labels[i]=work[i].label;flags[i]=work[i].flags;}
    *report=out;
cleanup:
    lis_free(groups);lis_free(touched);lis_free(root_label);
    lis_free(rank);lis_free(parent);lis_free(work);
    if(err==LIS_BREAKDOWN)
        LIS_SETERR(LIS_BREAKDOWN,"nonfinite matrix coefficient or singularity diagnostic sum\n");
    else if(err==LIS_OUT_OF_MEMORY)
        LIS_SETERR(LIS_OUT_OF_MEMORY,"singularity diagnostic workspace allocation failed\n");
    return err;
#endif
}
