/* SPDX-License-Identifier: MIT */
/*! \file centroids.h
    \brief Centroid estimation, vector quantisation and individual transfers. Link curupixa::core.
    Matrices contain finite doubles in row order. Inputs are borrowed for one call. Keep writable
    buffers separate from inputs. See docs/centroids.md for objectives, assumptions and references. */
#ifndef CURUPIXA_CENTROIDS_H
#define CURUPIXA_CENTROIDS_H
#include "partition.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_CENTROID_EUCLIDEAN, /**< Squared Euclidean distance. */
  CRPX_CENTROID_SPHERICAL  /**< One minus cosine. Rows and centres must have nonzero norms. */
} crpx_centroid_metric;
typedef enum {
  CRPX_CENTROID_EMEANS,    /**< Exponentially averaged counts and sums, cosine step schedule. */
  CRPX_CENTROID_MINIBATCH, /**< Cumulative counts and sums. */
  CRPX_CENTROID_LLOYD      /**< Replace each occupied centre by the full-pass mean or direction. */
} crpx_centroid_method;
typedef struct {
  crpx_centroid_method method;
  crpx_centroid_metric metric;
  size_t passes;         /**< Positive pass limit. */
  size_t batch_size;     /**< 0 selects a batch by the FAISS scaling law. Ignored by Lloyd. */
  double initial_step;   /**< e-means only. 0 selects the fitted step, otherwise (0,1]. */
  double balance_rate;   /**< Nonnegative dual step. 0 disables approximate balancing. */
  size_t balance_passes; /**< Price updates on fixed centres. These imply reassignment. */
  bool reassign;         /**< True gives exact final assignments including any prices. */
} crpx_centroid_options;

/* Five passes of Euclidean e-means, automatic batch and step, exact reassignment.
   Balance is off. If enabled, default to five extra price updates on the full sample. */
void crpx_centroid_options_init (crpx_centroid_options *options);

/* Write labels[n] for x[n*d] using centres[k*d]. Add optional prices[k] to losses for
   selection. Ties favour lower indices. Optional losses[n] and total exclude the prices.
   O(n*k*d) time, O(1) scratch for Euclidean or O(k*d) for spherical. Discard outputs on failure. */
crpx_status crpx_centroids_assign (const double *x, size_t n, size_t d, const double *centres, size_t k,
                                   crpx_centroid_metric metric, const double *prices, size_t *labels, double *losses,
                                   double *total);

/* Fit k<=n centres. Supply k distinct starting row indices or NULL for k-means++.
   Give each worker an initialised rng for starts and batch shuffles. Optional prices[k]
   receives the learned assignment penalties. Iterations count fitting passes. Converged
   indicates stable assignments in ordinary full-pass Lloyd only. Empty groups are possible.
   Release *out with crpx_partition_free. Failures leave *out NULL. O(n*k*d) per pass. */
crpx_status crpx_centroids_fit (const double *x, size_t n, size_t d, size_t k, const size_t *initial,
                                crpx_rng_stream *rng, const crpx_centroid_options *options, double *prices,
                                crpx_partition **out);

/* Refine arbitrary labels[n] in [0,k) for squared Euclidean loss. Recompute means and fill
   missing groups from high-residual rows first. Each pass tries all one-row transfers.
   At convergence no improving transfer was found. O(n*k*d) per pass. Free *out with
   crpx_partition_free. Input labels stay unchanged. On failure *out is NULL. */
crpx_status crpx_centroids_refine (const double *x, size_t n, size_t d, size_t k, const size_t *labels,
                                   size_t max_passes, crpx_partition **out);

/* One mutable stream per worker. Construction copies k*d starting coordinates. Rows are
   assigned before updating centres. Pass step=0 for cumulative sums or (0,1] for exponential
   updates. Optional labels[n] receives pre-update assignments. A failed update leaves the
   state unchanged. Discard the labels on error. No allocation during an update.
   Construction costs O(k*d) time and storage. Each batch takes O(n*k*d) work. */
typedef struct crpx_centroid_stream crpx_centroid_stream;
crpx_status crpx_centroid_stream_new (const double *centres, size_t k, size_t d, crpx_centroid_metric metric,
                                      crpx_centroid_stream **out);
crpx_status crpx_centroid_stream_update (crpx_centroid_stream *stream, const double *x, size_t n, double step,
                                         size_t *labels);
/* Copy cluster counts[k] and/or coordinate sums[k*d] to caller storage. Counts and
   sums use the same forgetting schedule. For spherical fits these are sums of
   unit vectors. At least one output is required. Discard outputs on failure. */
crpx_status crpx_centroid_stream_statistics (const crpx_centroid_stream *stream, double *sums, double *counts);
/* Borrow the k*d coordinates until the next update or release. */
const double *crpx_centroid_stream_centres (const crpx_centroid_stream *stream);
void crpx_centroid_stream_free (crpx_centroid_stream *stream);
#ifdef __cplusplus
}
#endif
#endif
