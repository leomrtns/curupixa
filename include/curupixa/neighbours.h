/* SPDX-License-Identifier: MIT */
/*! \file neighbours.h
    \brief Priority queues, neighbour graphs, outlier scores, prediction and landmarks. */
#ifndef CURUPIXA_NEIGHBOURS_H
#define CURUPIXA_NEIGHBOURS_H
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "random_stream.h"
typedef struct {
  size_t id;
  double distance;
} crpx_neighbour;
/* Negative means a is preferred. NULL orders by increasing distance then ID. The queue borrows context.
   Peek/pop return the worst retained item. Push keeps the best capacity items. O(log capacity), O(capacity) storage. */
typedef int (*crpx_priority_compare) (crpx_neighbour a, crpx_neighbour b, void *context);
typedef struct crpx_queue crpx_queue;
crpx_status crpx_queue_new (size_t capacity, crpx_priority_compare compare, void *context, crpx_queue **out);
void crpx_queue_free (crpx_queue *q);
void crpx_queue_clear (crpx_queue *q);
size_t crpx_queue_size (const crpx_queue *q);
crpx_status crpx_queue_push (crpx_queue *q, crpx_neighbour item);
crpx_status crpx_queue_peek (const crpx_queue *q, crpx_neighbour *out);
crpx_status crpx_queue_pop (crpx_queue *q, crpx_neighbour *out);

/* Return a finite nonnegative distance or any value strictly above bound when certified. Infinite bound requires
   exact evaluation. IDs may index independent query and reference collections. */
typedef crpx_status (*crpx_bounded_distance) (void *data, size_t query, size_t reference, double bound, double *value);
/* Append candidates in [first,first+n) to a default queue, dropping distances > radius (+infinity allowed).
   Reuse across blocks for one query. NULL queue streams all radius hits via visit. skip_zero suppresses
   all zero distances. On error earlier candidates remain processed. */
typedef crpx_status (*crpx_neighbour_visit) (void *data, crpx_neighbour hit);
crpx_status crpx_neighbours_scan (crpx_queue *q, size_t query, size_t first, size_t n, double radius, bool skip_zero,
                                  crpx_bounded_distance distance, void *data, crpx_neighbour_visit visit,
                                  void *visitor_data);

/* Each row lists exactly k distinct reference IDs in ascending (distance, ID) order. The caller owns
   the output rows. The training scan writes n*k entries, omitting only each query's own ID (k<n).
   The query scan writes count*k entries for independent query IDs first..first+count-1 against all n
   references (k<=n). Both retain zero distances. One queue per call, O(n log(k+1)) work per row.
   On a distance error, completed rows remain available. */
crpx_status crpx_knn_find_training_neighbours (size_t n, size_t k, crpx_bounded_distance distance, void *data,
                                               crpx_neighbour *rows);
crpx_status crpx_knn_find_query_neighbours (size_t n, size_t k, size_t first, size_t count,
                                            crpx_bounded_distance distance, void *data, crpx_neighbour *rows);

/* Borrow n sorted training rows, stride entries apart. Use the first k entries of each (0<k<=stride,
   k<n). All distances must be finite and non-negative. Construction checks these prefixes, excluding
   self and repeated IDs, in O(nk) time and space. Keep rows unchanged until free. Readers may share the
   reference. Construct one per k when reusing a larger scan. Failure leaves *out NULL. */
typedef struct crpx_knn_reference crpx_knn_reference;
crpx_status crpx_knn_reference_new (size_t n, size_t stride, size_t k, const crpx_neighbour *rows,
                                    crpx_knn_reference **out);
void crpx_knn_reference_free (crpx_knn_reference *ref);

/* The same O(k) score applies to a training row or a new query, leaving all reference scales fixed.
   Supply exactly k sorted distinct neighbours from the same reference IDs. For external query rows,
   callers ensure unique IDs. Scoring checks bounds and ordering only. LOF compares mean reachability
   distances, simplified LOF compares raw mean distances, radius_ratio compares kth distances.
   PLOF compares root-mean-square distances and subtracts one. Ratios
   use 0/0=1 and positive/0=+infinity. Dimension is NaN for k=1, a zero distance or all equal distances. */
typedef struct {
  double nearest, kth, mean, median, rms;
  double lof, simplified_lof, radius_ratio, plof, dimension;
} crpx_knn_scores;
crpx_status crpx_knn_score (const crpx_knn_reference *ref, const crpx_neighbour *row, crpx_knn_scores *scores);
/* LoOP uses the reference RMS of PLOF and a finite lambda>0 (often 3). Pass plof from crpx_knn_score.
   When all reference PLOFs are zero, only a positive PLOF receives 1. Infinite reference PLOF returns
   CRPX_ERROR_NUMERIC since the normalisation is undefined. This bounded score is not a p-value. */
crpx_status crpx_knn_loop_score (const crpx_knn_reference *ref, double plof, double lambda, double *score);

/* Borrow sorted IDs of references listing id as a neighbour. Count is the in-degree (ODIN).
   Mutual counts and INFLO use the intersection and union of outgoing and incoming neighbours,
   respectively. Shared counts and Jaccard similarity compare two outgoing sets, in O(k log(n+1)). */
crpx_status crpx_knn_incoming (const crpx_knn_reference *ref, size_t id, const size_t **ids, size_t *count);
crpx_status crpx_knn_connectivity (const crpx_knn_reference *ref, size_t id, size_t *mutual, double *inflo);
crpx_status crpx_knn_shared (const crpx_knn_reference *ref, size_t first, size_t second,
                             size_t *shared, double *jaccard);

/* Optional geometry within one neighbourhood. Supply a symmetric reference-to-reference distance
   and separate scratch[k]. Computes LDOF (NaN for k=1) and the average chaining distance from the query
   by growing a minimum spanning tree. O(k^2) work. For COF, supply the chaining distance for this row
   and one per reference. Equal distances favour the earlier neighbour. Same ratio conventions as LOF. */
crpx_status crpx_knn_geometry (size_t n, size_t k, const crpx_neighbour *row, crpx_bounded_distance distance,
                               void *data, double *scratch, double *ldof, double *chaining);
crpx_status crpx_knn_cof (size_t n, size_t k, const crpx_neighbour *row, const double *reference_chaining,
                          double chaining, double *cof);

/* Equal votes, smallest class ID on ties. Supply labels[n] in 0..classes-1. Outputs are counts[classes],
   the winning label and Shannon entropy in nats. Regression returns the arithmetic mean of neighbours'
   finite responses. Both accept sorted training or query rows. O(k+classes) and O(k) work respectively. */
crpx_status crpx_knn_classify (size_t n, size_t k, const crpx_neighbour *row, const size_t *labels,
                               size_t classes, size_t *counts, size_t *winner, double *entropy);
crpx_status crpx_knn_regress (size_t n, size_t k, const crpx_neighbour *row, const double *responses, double *mean);

/* Write m coordinates in supplied reference order. The caller can stream one row at a time. */
crpx_status crpx_landmark_row (size_t query, const size_t *references, size_t m, crpx_bounded_distance distance,
                               void *data, double *row);
/* Select m distinct IDs from 0..n-1. Uniform first seed. PLUS_PLUS samples proportional to squared nearest
   distance, falling back to uniform on ties at zero. O(n) workspace. */
typedef enum { CRPX_LANDMARK_UNIFORM, CRPX_LANDMARK_FARTHEST, CRPX_LANDMARK_PLUS_PLUS } crpx_landmark_method;
crpx_status crpx_landmarks_select (size_t n, size_t m, crpx_landmark_method method, crpx_rng_stream *rng,
                                   crpx_bounded_distance distance, void *data, size_t *references);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_knn_training_rows (size_t n, size_t k, crpx_bounded_distance distance, void *data,
                                    crpx_neighbour *rows);
crpx_status crpx_knn_query_rows (size_t n, size_t k, size_t first, size_t count, crpx_bounded_distance distance,
                                 void *data, crpx_neighbour *rows);

#ifdef __cplusplus
}
#endif
#endif
