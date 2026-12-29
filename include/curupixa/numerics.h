/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file numerics.h
   \brief Array-based dense linear algebra, independent of phylogenetics and runtime contexts.

   Include this header for QR least squares or thin SVD; link curupixa::core. Arrays are contiguous row-major doubles with explicit positive
   dimensions. Use separate input and output arrays unless explicitly allowed. Failures use the calling thread's diagnostics. The dependency-free algorithms target small/moderate dense matrices. */
#ifndef CURUPIXA_NUMERICS_H
#define CURUPIXA_NUMERICS_H
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

/* Divide each nonzero row by its Euclidean length. Input must contain rows*columns finite
   values. Supply a separate output array or out==x for in-place preparation. A zero row or
   invalid input leaves out unchanged. Linear time and constant scratch space. */
crpx_status crpx_normalise_rows (const double *x, size_t rows, size_t columns, double *out);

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
crpx_status crpx_least_squares_solve (const double *a, size_t m, size_t n, const double *y, double *x);

/*! \brief Minimise ||a*x-y||_2 subject to x>=0, with the same dimensions,
    rank requirements, finite inputs and output contract as crpx_least_squares_solve.
    Lawson-Hanson active set on pivoted QR. An inactive column enters when
    its residual correlation divided by its norm exceeds 32*n*DBL_EPSILON
    times the norm of the projected response. At most 3*n*n triangular
    solves, then CRPX_ERROR_CONVERGENCE. O(m*n) scratch, O(m*n^2) QR
    and O(n^2) per active-set update. See docs/numerics.md. */
crpx_status crpx_least_squares_solve_nonnegative (const double *a, size_t m, size_t n, const double *y, double *x);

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
crpx_status crpx_svd_decompose_array (const double *a, size_t m, size_t n, double *u, double *s, double *vt,
                                      const crpx_control *control, crpx_report *report);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_svd_array (const double *a, size_t m, size_t n, double *u, double *s, double *vt,
                            const crpx_control *control, crpx_report *report);
crpx_status crpx_lstsq (const double *a, size_t m, size_t n, const double *y, double *x);
crpx_status crpx_nnls (const double *a, size_t m, size_t n, const double *y, double *x);

#ifdef __cplusplus
}
#endif
#endif
