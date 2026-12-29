/* SPDX-License-Identifier: MIT */
/*! \file affine.h
    \brief Pairwise alignment of ordered observations with affine gap costs.
    Include <curupixa/core.h>. See docs/affine.md for recurrences and examples.
    Gotoh (1982), doi:10.1016/0022-2836(82)90398-9. */
#ifndef CURUPIXA_AFFINE_H
#define CURUPIXA_AFFINE_H
#include "status.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_AFFINE_GLOBAL, /**< Consume both inputs. */
  CRPX_AFFINE_FIT,    /**< Consume the first input, free prefix and suffix of the second. */
  CRPX_AFFINE_LOCAL   /**< Best pair of intervals, possibly empty. */
} crpx_affine_mode;

typedef struct {
  crpx_affine_mode mode;
  double open, extend; /**< Non-negative costs. A run of length L costs open + (L-1)*extend. */
  ptrdiff_t diagonal;  /**< Centre j-i in prefix coordinates, from -n to m. Ignored for full search. */
  size_t radius;       /**< SIZE_MAX for full search, zero for a single diagonal. */
} crpx_affine_options;

/* Defaults: global, gap costs 1 and 0.1, unrestricted. Passing NULL options also selects these. */
void crpx_affine_options_init (crpx_affine_options *options);

typedef enum {
  CRPX_AFFINE_TABLE,               /**< size_t labels and row-major square score table. */
  CRPX_AFFINE_DOT,                 /**< Dot product of two rows. */
  CRPX_AFFINE_COSINE,              /**< Cosine of two non-zero rows. */
  CRPX_AFFINE_NEGATIVE_SQUARED_L2, /**< Negative SQUARED Euclidean distance. */
  CRPX_AFFINE_CALLBACK             /**< User function of zero-based indices. */
} crpx_affine_metric;

/* Called for in-band pairs. On success write one finite score. Errors propagate to the caller. */
typedef crpx_status (*crpx_affine_callback) (void *context, size_t i, size_t j, double *score);

typedef struct {
  size_t n, m; /**< First and second row counts. Empty inputs allowed. */
  crpx_affine_metric metric;
  double offset;                /**< Add to every paired score, e.g. -0.5 for cosine. */
  size_t width;                 /**< Vector dimension or alphabet size. Ignored for callback. */
  const double *x, *y;          /**< Row-major n*width and m*width finite values for vector metrics. */
  const size_t *first, *second; /**< n and m labels in [0,width) for table scoring. */
  const double *table;          /**< table[first[i]*width + second[j]]. */
  crpx_affine_callback pair;
  void *context;
} crpx_affine_input;

typedef struct crpx_affine_workspace crpx_affine_workspace;
typedef struct {
  double score;
  size_t first_begin, first_end, second_begin, second_end; /**< Half-open, zero-based intervals. */
  size_t length;
  char *path; /**< NUL-terminated. M consumes both, D first alone, I second alone. */
} crpx_affine_result;

/* Optional reusable scratch, exclusive to one call at a time. NULL workspace requests temporary storage.
   Constructors and traceback leave *out NULL on failure. Both free functions accept NULL. */
crpx_status crpx_affine_workspace_new (crpx_affine_workspace **out);
void crpx_affine_workspace_free (crpx_affine_workspace *workspace);
void crpx_affine_result_free (crpx_affine_result *result);

/* Maximise the score inside the requested band, allowing switches between opposite gaps.
   CRPX_ERROR_NOT_FOUND if the band admits no path. A successful restricted search can miss the
   unrestricted optimum. Inputs are borrowed for the call. Supply non-overlapping output storage.
   For w columns in the band: O((n+1)w) cell updates plus pair scoring and input validation.
   Score uses O(w) rolling storage, plus O(n+m) for cosine norms. Traceback also reserves
   (n+1)w bytes for predecessors and O(n+m) bytes for the owned path. */
crpx_status crpx_affine_score (const crpx_affine_input *data, const crpx_affine_options *options,
                               crpx_affine_workspace *workspace, double *score);
crpx_status crpx_affine_align (const crpx_affine_input *data, const crpx_affine_options *options,
                               crpx_affine_workspace *workspace, crpx_affine_result **out);
#ifdef __cplusplus
}
#endif
#endif
