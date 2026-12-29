/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file reduction.h
    \brief Dimension reduction for feature rows and pairwise distances. Link curupixa::core.
    Dimensions are positive. Supply finite, disjoint, row-major arrays owned by the caller. Constructors copy
    or summarise inputs, set *out=NULL on failure and return immutable references safe to share.
    Free functions accept NULL. Transforms need no scratch allocations. Discard partial outputs
    on error. Only construction of random projections and randomised SVD advance the supplied
    worker's stream. See docs/reduction.md for assumptions, complexity and examples. */
#ifndef CURUPIXA_REDUCTION_H
#define CURUPIXA_REDUCTION_H
#include "distance_matrix.h"
#include "random_stream.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_random_projection crpx_random_projection;
/* Map p inputs to r coordinates. Each input contributes a random sign divided by sqrt(nonzeros)
   to each of nonzeros distinct random destinations. Use 1..r destinations, r for dense random signs.
   O(p*nonzeros+r) expected setup time. Kane and Nelson (2014), doi:10.1145/2559902. */
crpx_status crpx_random_projection_new (size_t p, size_t r, size_t nonzeros, crpx_rng_stream *rng,
                                        crpx_random_projection **out);
void crpx_random_projection_free (crpx_random_projection *projection);
/* Transform x[n*p] into coordinates[n*r] in O(n*(r+p*nonzeros)) work. */
crpx_status crpx_random_projection_transform (const crpx_random_projection *projection, const double *x, size_t n,
                                              double *coordinates);

typedef struct crpx_pca_reference crpx_pca_reference;
/* Centre n*p observations without rescaling. Retain r positive principal variances, 1<=r<=min(n-1,p).
   Uses crpx_svd_decompose_array with default controls. Returns RANK on a null retained direction. */
crpx_status crpx_pca_reference_new (const double *x, size_t n, size_t p, size_t r, crpx_pca_reference **out);
void crpx_pca_reference_free (crpx_pca_reference *reference);
/* Borrow the r*p unit axes and r sample standard deviations until release. NULL reference returns NULL. */
const double *crpx_pca_axes (const crpx_pca_reference *reference);
const double *crpx_pca_standard_deviations (const crpx_pca_reference *reference);
/* Map n*p observations to n*r coordinates and back to n*p approximations, O(n*p*r) each. */
crpx_status crpx_pca_transform (const crpx_pca_reference *reference, const double *x, size_t n, double *coordinates);
crpx_status crpx_pca_reconstruct (const crpx_pca_reference *reference, const double *coordinates, size_t n, double *x);

/* Approximate A=U diag(s) Vt from an n*p matrix using a Gaussian sketch of width l and
   power_steps subspace iterations. Require 1<=rank<=l<=min(n,p). Return U[n*rank], s[rank]
   in decreasing order, Vt[rank*p]. RANK if fewer than rank directions resolve. Work per pass
   O(n*p*l+(n+p)*l^2), storage O((n+p)*l). Halko et al. (2011), doi:10.1137/090771806. */
crpx_status crpx_svd_decompose_randomised (const double *a, size_t n, size_t p, size_t rank, size_t l,
                                           size_t power_steps, crpx_rng_stream *rng, double *u, double *s, double *vt);

/* Diagonalise a symmetric n*n matrix by cyclic Jacobi rotations. Signed eigenvalues[n] in
   decreasing order, eigenvectors in columns of vectors[n*n]. O(n^3) per sweep, at most 100. */
crpx_status crpx_symmetric_eigen (const double *matrix, size_t n, double *eigenvalues, double *vectors);

typedef struct crpx_mds_reference crpx_mds_reference;
/* Classical metric multidimensional scaling. Supply all distances (unsquared) between m
   landmarks, 1<=r<m. Returns RANK for fewer than r positive directions. Negative eigenvalues
   beyond round-off trigger a warning. O(m^3) per sweep, O(m^2) temporary storage. */
crpx_status crpx_mds_reference_new (const struct crpx_distance_matrix_struct *distances, size_t r,
                                    crpx_mds_reference **out);
void crpx_mds_reference_free (crpx_mds_reference *reference);
/* Borrow the m*r landmark coordinates and all m signed eigenvalues until release. NULL for NULL. */
const double *crpx_mds_coordinates (const crpx_mds_reference *reference);
const double *crpx_mds_eigenvalues (const crpx_mds_reference *reference);
/* Supply n*m non-negative distances to the same landmarks in the same column order.
   Write n*r coordinates, O(n*m*r). De Silva and Tenenbaum (2004), Landmark MDS. */
crpx_status crpx_mds_transform (const crpx_mds_reference *reference, const double *distances, size_t n,
                                double *coordinates);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_svd_randomised (const double *a, size_t n, size_t p, size_t rank, size_t l, size_t power_steps,
                                 crpx_rng_stream *rng, double *u, double *s, double *vt);

#ifdef __cplusplus
}
#endif
#endif
