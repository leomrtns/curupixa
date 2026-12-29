/* SPDX-License-Identifier: MIT */
/*! \file sketch.h
    \brief Sketch arbitrary hashed keys and positive weights independently of their source. */
#ifndef CURUPIXA_SKETCH_H
#define CURUPIXA_SKETCH_H
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

/* Local minimisers of consecutive hashes. Pass each hash with its start position. A break in
   consecutive positions starts a new run. Reset between records, even if positions are contiguous.
   Emit the leftmost minimum of each complete window only when its position changes. On success
   *emitted indicates whether *selected was written. O(width) space, amortised O(1) per hash. */
typedef struct crpx_minimiser_window crpx_minimiser_window;
typedef struct {
  uint64_t hash;
  size_t position;
} crpx_minimiser;
crpx_status crpx_minimiser_window_new (size_t width, crpx_minimiser_window **out);
void crpx_minimiser_window_reset (crpx_minimiser_window *window);
void crpx_minimiser_window_free (crpx_minimiser_window *window);
crpx_status crpx_minimiser_window_add (crpx_minimiser_window *window, uint64_t hash, size_t position,
                                       crpx_minimiser *selected, bool *emitted);

/* One worker per mutable sketch. Supply uniformly hashed keys using a common convention.
   Keep at most k distinct hashes <= threshold. Use SIZE_MAX for threshold sampling alone,
   UINT64_MAX for bottom-k alone. Frequencies accumulate on retained keys. */
typedef struct crpx_sketch crpx_sketch;
typedef struct {
  double jaccard, containment_a, containment_b, cosine, weighted_jaccard;
  size_t common, sampled_union;
} crpx_sketch_overlap;
crpx_status crpx_sketch_new (size_t k, uint64_t threshold, crpx_sketch **out);
void crpx_sketch_free (crpx_sketch *s);
crpx_status crpx_sketch_add (crpx_sketch *s, uint64_t hash, double weight);
/* Borrow ascending distinct hashes until mutation/free. */
const uint64_t *crpx_sketch_hashes (const crpx_sketch *s, size_t *count);
/* Restrict the union to the lower threshold and the smaller k. Each containment fraction divides the
   common count by the number retained from its own input within that union. Weighted Jaccard divides
   the sum of minimum weights by the sum of maximum weights, using zero for missing keys. An empty
   denominator gives NaN. */
crpx_status crpx_sketch_compare (const crpx_sketch *a, const crpx_sketch *b, crpx_sketch_overlap *out);

/* Independent MinHash coordinates using exponential races (ProbMinHash2). One complete
   positive weight per distinct key. Repeated keys take maximum weight. Equal weights estimate
   ordinary Jaccard. Compare only nonempty sketches with identical seed and width. */
typedef struct crpx_minhash crpx_minhash;
crpx_status crpx_minhash_new (size_t width, uint64_t seed, crpx_minhash **out);
void crpx_minhash_free (crpx_minhash *s);
crpx_status crpx_minhash_add (crpx_minhash *s, uint64_t key, double weight);
crpx_status crpx_minhash_similarity (const crpx_minhash *a, const crpx_minhash *b, double *out);

/* Count-Min frequency upper bounds using seeded row hashes. Add checks every
   counter before mutation. Width and depth must both be positive. */
typedef struct crpx_count_min crpx_count_min;
crpx_status crpx_count_min_new (size_t width, size_t depth, uint64_t seed, crpx_count_min **out);
void crpx_count_min_free (crpx_count_min *s);
crpx_status crpx_count_min_add (crpx_count_min *s, uint64_t key, uint64_t count);
crpx_status crpx_count_min_get (const crpx_count_min *s, uint64_t key, uint64_t *out);
#ifdef __cplusplus
}
#endif
#endif
