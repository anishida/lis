#ifndef LIS_EMBEDDING_NORM_PRIVATE_H
#define LIS_EMBEDDING_NORM_PRIVATE_H

#include <math.h>

/* Scaled sum of squares: no transcendental call per vector entry.
 * Keep intermediate squares in [0,1] even where long double == double. */
typedef struct { long double scale,ssq; } embedding_norm;
static inline void embedding_norm_add(embedding_norm *n,long double value)
{
    long double a=fabsl(value),r;
    if(!isfinite(a))
    {
        n->scale=a;
        return;
    }
    if(!isfinite(n->scale) || a==0)return;
    if(n->scale<a)
    {
        r=n->scale/a;
        n->ssq=1+n->ssq*r*r;
        n->scale=a;
    }
    else
    {
        r=a/n->scale;
        n->ssq+=r*r;
    }
}
static inline long double embedding_norm_value(const embedding_norm *n)
{
    return n->scale*sqrtl(n->ssq);
}

#endif
