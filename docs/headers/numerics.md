# `<curupixa/numerics.h>`
Array-based dense linear algebra, independent of phylogenetics and runtime contexts.

Include `<curupixa/numerics.h>` and link `curupixa::core`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [foundation](../foundation.md), [probability numerics](../probability-numerics.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_lstsq()`](#crpx_lstsq), [`crpx_svd_array()`](#crpx_svd_array).
### crpx_lstsq
\brief Solve full-column-rank least squares using column-pivoted Householder QR. a supplies m*n finite values and y supplies m finite values, with m>=n>0. x supplies n writable values and is committed only on CRPX_OK. The solution minimises ||a*x-y||_2 without forming normal equations. A numerical rank threshold of 16*DBL_EPSILON*max(m,n) times the first pivot norm is used. Inputs are scaled together to reduce overflow; local scratch is allocated. Returns INVALID_ARGUMENT, ALLOCATION, RANK or NUMERIC on failure. Products exceeding representable storage are rejected before input traversal.

```c
crpx_status crpx_lstsq (const double *a, size_t m, size_t n, const double *y, double *x);
```
### crpx_svd_array
\brief Compute the thin decomposition a=U*diag(s)*Vt by bounded Jacobi sweeps. a supplies m*n finite values; r=min(m,n). Caller supplies u[m*r], s[r] and vt[r*n]. Singular values decrease and are nonnegative. All outputs are valid only on CRPX_OK. NULL control selects {100,0,8*DBL_EPSILON}; otherwise require max_iter>0 and finite nonnegative tolerances. Work is allocated. The dimensionless objective is the largest absolute normalised correlation between resolved column pairs visited during the last sweep. Stop when it is <=max(4*DBL_EPSILON,rel_tol), or <=abs_tol when abs_tol>0. Report counts completed sweeps; it is optional. Numerically null columns with norm at most 4*DBL_EPSILON*||scaled input||_F are deflated, independently of tolerance; their singular values and left directions can be zero. Uniformly tiny but well-conditioned matrices remain scaled relatively and are not all deflated. NULL vectors for zero singular directions need not form orthonormal bases. Returns INVALID_ARGUMENT, ALLOCATION, NUMERIC or CONVERGENCE. Iteration exhaustion reports LIMIT; arithmetic failure reports NUMERIC. There is no best-iterate output on error. Rank selection is the caller's responsibility.

```c
crpx_status crpx_svd_array (const double *a, size_t m, size_t n, double *u, double *s, double *vt,
                            const crpx_control *control, crpx_report *report);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_NUMERICS_H
#define CURUPIXA_NUMERICS_H
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_STOP_NONE = 0,
  CRPX_STOP_ABSOLUTE,
  CRPX_STOP_RELATIVE,
  CRPX_STOP_LIMIT,
  CRPX_STOP_NUMERIC,
  CRPX_STOP_INCREASE,
  CRPX_STOP_DIRECT
} crpx_stop_reason;
typedef struct {
  size_t max_iter; /**< Positive finite sweep/iteration bound. */
  double abs_tol;  /**< Finite nonnegative absolute threshold; zero disables. */
  double rel_tol;  /**< Finite nonnegative relative threshold; zero disables. */
} crpx_control;
typedef struct {
  crpx_stop_reason reason; /**< Stop condition; NONE before computation starts. */
  size_t iterations;       /**< Completed sweeps/iterations. */
  double objective;        /**< Algorithm-specific quantity and units, described below. */
} crpx_report;

/*! \brief Solve full-column-rank least squares using column-pivoted Householder QR.
    a supplies m*n finite values and y supplies m finite values, with m>=n>0.
    x supplies n writable values and is committed only on CRPX_OK. The solution
    minimises ||a*x-y||_2 without forming normal equations. A numerical rank
    threshold of 16*DBL_EPSILON*max(m,n) times the first pivot norm is used.
    Inputs are scaled together to reduce overflow; local scratch is allocated.
    Returns INVALID_ARGUMENT, ALLOCATION, RANK or NUMERIC on failure. Products
    exceeding representable storage are rejected before input traversal. */
crpx_status crpx_lstsq (const double *a, size_t m, size_t n, const double *y, double *x);

/*! \brief Compute the thin decomposition a=U*diag(s)*Vt by bounded Jacobi sweeps.
    a supplies m*n finite values; r=min(m,n). Caller supplies u[m*r], s[r]
    and vt[r*n]. Singular values decrease and are nonnegative. All outputs are
    valid only on CRPX_OK. NULL control selects {100,0,8*DBL_EPSILON}; otherwise
    require max_iter>0 and finite nonnegative tolerances. Work is allocated.

    The dimensionless objective is the largest absolute normalised correlation
    between resolved column pairs visited during the last sweep. Stop when it
    is <=max(4*DBL_EPSILON,rel_tol), or <=abs_tol when abs_tol>0. Report counts
    completed sweeps; it is optional. Numerically null columns with norm at most
    4*DBL_EPSILON*||scaled input||_F are deflated, independently of tolerance;
    their singular values and left directions can be zero. Uniformly tiny but
    well-conditioned matrices remain scaled relatively and are not all deflated.
    NULL vectors for zero singular directions need not form orthonormal bases.

    Returns INVALID_ARGUMENT, ALLOCATION, NUMERIC or CONVERGENCE. Iteration
    exhaustion reports LIMIT; arithmetic failure reports NUMERIC. There is no
    best-iterate output on error. Rank selection is the caller's responsibility. */
crpx_status crpx_svd_array (const double *a, size_t m, size_t n, double *u, double *s, double *vt,
                            const crpx_control *control, crpx_report *report);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
