/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file outliers.h
   \brief Unusual observations, prediction against a reference and changes between samples.
   Include core.h and link curupixa::core. Matrices of observations have one row per observation. Dimensions must be positive and data
   finite. Buffers are borrowed and disjoint, except where stated. Constructors copy or summarise the observations and set *out=NULL on
   failure. Share completed objects read-only. Give each worker separate output and scratch arrays. Free functions accept NULL. Invalid
   inputs, size overflow, allocation and numerical failures return recoverable statuses. See docs/outliers.md for definitions, assumptions,
   worked examples and references. */
#ifndef CURUPIXA_OUTLIERS_H
#define CURUPIXA_OUTLIERS_H
#include "gaussian.h"
#include "graph.h"
#include "random_stream.h"
#include "reduction.h"
#ifdef __cplusplus
extern "C" {
#endif

/* Exact pairwise order statistics with asymptotic normal scale factors only. For n>=2, Qn uses difference rank choose(floor(n/2)+1,2),
   counting unordered pairs from one. Sn uses a low median of high medians including self. O(n) extra storage. Rousseeuw & Croux (1993),
   doi:10.1080/01621459.1993.10476408. */
crpx_status crpx_robust_scales (const double *x, size_t n, double *qn, double *sn);

typedef struct crpx_projection_reference crpx_projection_reference;
typedef struct {
  double q1, median, q3, mad;    /* Linear sample quantiles and unscaled median absolute deviation. */
  double modified_z, iqr_excess; /* Signed normalised deviation and distance outside [q1,q3] in IQR units. */
  size_t lower, upper;           /* Inclusive counts <= and >= the projected query. */
} crpx_projection_score;
typedef struct {
  double outlyingness, depth;     /* Largest |modified_z| and smallest inclusive half-space fraction. */
  double left, right, skew, ecod; /* Sums of negative log tail fractions and maximum of the three sums. */
} crpx_projection_summary;

/* Fit on n*p values. Pass NULL and count=p to use the original columns, or supply count*p nonzero projection rows. Retains ordered samples
   for exact ranks. Time O(n*count*(p+log n)) with a supplied matrix, O(n*p*log n) on columns. */
crpx_status crpx_projection_reference_new (const double *x, size_t n, size_t p, const double *directions, size_t count,
                                           crpx_projection_reference **out);
void crpx_projection_reference_free (crpx_projection_reference *reference);
/* Score one query[p] against the fixed reference. Supply summary and optional details[count].
   For a zero scale the signed ratio is zero at zero deviation
   and signed infinity elsewhere. Empty empirical tails cost +infinity. ECOD uses the more extreme tail on numerically zero skew. Outputs
   may be partial on error. */
crpx_status crpx_projection_score_query (const crpx_projection_reference *reference, const double *query,
                                         crpx_projection_score *details, crpx_projection_summary *summary);
/* Fit a single unprojected column of held-out calibration scores first. Upper-tail probability (1 + count >= score)/(n+1), including ties.
   Requires exchangeability for split conformal validity. Infinite scores representing empty tails or zero scales are allowed here and in
   calibration via crpx_conformal_reference_new(). O(log n) per query. */
typedef struct crpx_conformal_reference crpx_conformal_reference;
crpx_status crpx_conformal_reference_new (const double *scores, size_t n, crpx_conformal_reference **out);
void crpx_conformal_reference_free (crpx_conformal_reference *reference);
crpx_status crpx_conformal_upper_tail (const crpx_conformal_reference *calibration, double score, double *out);

/* Compare a query with equally spaced bins along the fitted directions. The rightmost bin includes the maximum. Skip constant directions
   for an equal query and report infinite surprise for an unequal one. Empty bins and extrapolation also yield infinity. Average the
   negative natural log densities over the varying directions, returning zero if all are constant and match. O(count*(p+log n)), no
   allocation. */
crpx_status crpx_projection_histogram_score (const crpx_projection_reference *reference, const double *query,
                                             size_t bins, double *score);

/* Return a Gaussian kernel log density given Euclidean distances[n] to reference observations in p dimensions and a common bandwidth>0. For
   leave-one-out scoring omit self before calling. O(n), no allocation. Returns -infinity when every squared scaled distance overflows. */
crpx_status crpx_gaussian_kernel_log_density (const double *distances, size_t n, size_t p, double bandwidth,
                                              double *log_density);

/* Compute the sample mean[p] and factor the covariance of n*p observations with denominator n-1, n>=2. Multiply off-diagonals by
   1-shrinkage (0..1), then add ridge>=0 to each variance. A singular covariance requires regularisation. O(n*p^2+p^3) work. Release *out
   with crpx_covariance_free(). Squared Cholesky pivots <= p*DBL_EPSILON times their input variance are treated as singular. Discard mean on
   failure. */
crpx_status crpx_sample_covariance_new (const double *x, size_t n, size_t p, double shrinkage, double ridge,
                                        double *mean, crpx_covariance **out);

/* Use a supplied mean and covariance, including a regularised or robust estimate. Work, mean and query have covariance->size entries.
   Return squared Mahalanobis distance and optionally the natural log Gaussian density. O(p^2) time, no allocation. */
crpx_status crpx_mahalanobis_squared (const crpx_covariance *covariance, const double *mean, const double *query,
                                      double *work, double *squared, double *log_density);

/* Score one query[p] on the r retained axes of a fixed PCA reference. Supply coordinates[r].
   T squared is the sum of squared standardised coordinates using n-1 sample variances.
   Residual is squared Euclidean reconstruction error. O(p*r), no allocation. Coordinates may be partial on error. */
crpx_status crpx_pca_score_query (const crpx_pca_reference *reference, const double *query, double *coordinates,
                                  double *t_squared, double *residual);

/* Independent random axis splits on samples drawn without replacement. Require 2<=sample<=n, trees>=1, an initialised caller-owned random
   stream and n*p observations. Depth limited to ceil(log2(sample)). Liu et al. (2008), doi:10.1109/ICDM.2008.17. */
typedef struct crpx_isolation_forest crpx_isolation_forest;
crpx_status crpx_isolation_forest_new (const double *x, size_t n, size_t p, size_t sample, size_t trees,
                                       crpx_rng_stream *stream, crpx_isolation_forest **out);
void crpx_isolation_forest_free (crpx_isolation_forest *forest);
/* Query length p. Return 2^(-mean adjusted path length/c(sample)). Optional leaf_ids[trees] give partition labels for co-association or
   proximity. O(p + trees*log(sample)) including input checks, no allocation or random draws. */
crpx_status crpx_isolation_forest_score_query (const crpx_isolation_forest *forest, const double *query,
                                               size_t *leaf_ids, double *score);

/* Compare two univariate samples. Return the two-sided Kolmogorov-Smirnov distance, Wasserstein-1 and energy distance (twice the integral
   of the squared empirical CDF difference). O((n+m) log(n+m)) time. */
crpx_status crpx_empirical_distances (const double *x, size_t n, const double *y, size_t m, double *ks,
                                      double *wasserstein, double *energy);
/* Pooled IDs 0..n-1 and n..n+m-1. Callback supplies symmetric finite dissimilarities (non-negative, zero diagonal implicit) or kernel
   entries (diagonal queried for the V estimator). The U estimator omits within-group diagonals and requires n,m>=2. Callback failures
   propagate. O((n+m)^2) calls, O(1) scratch. Scores can be negative, especially with the U estimator. */
typedef enum { CRPX_ENERGY_DISTANCE, CRPX_MMD_SQUARED } crpx_sample_contrast;
crpx_status crpx_two_sample_score (size_t n, size_t m, crpx_graph_weight_callback pair, void *data,
                                   crpx_sample_contrast method, bool unbiased, double *out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_projection_evaluate (const crpx_projection_reference *reference, const double *query,
                                      crpx_projection_score *details, crpx_projection_summary *summary);
crpx_status crpx_pca_evaluate (const crpx_pca_reference *reference, const double *query, double *coordinates,
                               double *t_squared, double *residual);
crpx_status crpx_isolation_forest_evaluate (const crpx_isolation_forest *forest, const double *query, size_t *leaf_ids,
                                            double *score);

#ifdef __cplusplus
}
#endif
#endif
