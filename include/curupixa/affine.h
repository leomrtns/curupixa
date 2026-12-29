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
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Borrow the configured data directory. CURUPIXA_MATRIX_DIR in the program environment
   overrides the build default. Configure it before starting threads and leave it unchanged. */
const char *crpx_matrix_get_data_directory (void);

/* Labelled square alignment scores in header order. Read-only after loading. Pass an explicit
   path, e.g. <prefix>/share/curupixa/matrices/BLOSUM62. The first data line lists 1..256 unique
   case-sensitive tokens (1..15 bytes), followed by one labelled row per token, in any order.
   Use whitespace separators, # comments and finite numeric scores with decimal points.
   On failure *out is NULL. Borrow labels and scores until free. */
typedef struct {
  size_t width;
  char (*labels)[16];
  double *scores;
} crpx_score_matrix;
/* Add observations to a caller-owned, initially zero, row-major width*width count table.
   Codes are in [0,width), width 1..256. weights=NULL gives one per pair. Zero weight skips
   both codes, e.g. gaps. Symmetric mode splits each observation equally across orientations.
   O(length) time and constant scratch. On arithmetic overflow discard the partial counts. */
crpx_status crpx_pair_counts_add (size_t width, const uint8_t *first, const uint8_t *second, size_t length,
                                  const double *weights, bool symmetric, double *counts);

/* Copy a finite square table, or estimate one from pairs or a transition matrix. Supply
   width distinct labels as in the file format. Matrices are row-major. Each constructor
   uses O(width^2) time and output storage, returns NULL in *out on error. */
crpx_status crpx_score_matrix_new (size_t width, const char *const *labels, const double *values,
                                   crpx_score_matrix **out);
/* Construct log-odds scores from paired observations. The independent model uses
   the two empirical marginal frequencies. Add pseudocount >= 0
   per ordered cell. Every smoothed count must be positive. units_per_bit=2 gives half bits. */
crpx_status crpx_score_matrix_new_from_pair_counts (size_t width, const char *const *labels, const double *counts,
                                                    double pseudocount, double units_per_bit, crpx_score_matrix **out);
/* Construct log-odds scores from conditional transition probabilities using
   units_per_bit * log2(P[i,j]/background[j]). Positive stochastic rows and positive
   background probabilities each summing to one within 1e-10. Scores are unrounded. */
crpx_status crpx_score_matrix_new_from_transition_probabilities (size_t width, const char *const *labels,
                                                                 const double *transition, const double *background,
                                                                 double units_per_bit, crpx_score_matrix **out);
/* Replace path with a labelled text table. Optional compression follows the file suffix. */
crpx_status crpx_score_matrix_write (const char *path, const crpx_score_matrix *matrix);
crpx_status crpx_score_matrix_read (const char *path, crpx_score_matrix **out);
void crpx_score_matrix_free (crpx_score_matrix *matrix);
/* Look up a token such as "A" or "TTC". Unknown labels return NOT_FOUND and leave *code unchanged. */
crpx_status crpx_score_matrix_find_code (const crpx_score_matrix *matrix, const char *label, uint8_t *code);

typedef enum {
  CRPX_AFFINE_GLOBAL, /**< Consume both inputs. */
  CRPX_AFFINE_FIT,    /**< Consume the first input, free prefix and suffix of the second. */
  CRPX_AFFINE_LOCAL,  /**< Best pair of intervals, possibly empty. */
  /* Same endpoints, requiring a paired column between opposite gaps. */
  CRPX_AFFINE_GLOBAL_SEPARATED,
  CRPX_AFFINE_FIT_SEPARATED,
  CRPX_AFFINE_LOCAL_SEPARATED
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
  CRPX_AFFINE_CALLBACK,            /**< User function of zero-based indices. */
  CRPX_AFFINE_BYTE_TABLE,          /**< uint8_t labels, alphabet of at most 256 symbols. */
  CRPX_AFFINE_SPAN,                /**< Score a contiguous part of one row per call. */
  CRPX_AFFINE_PACKED_DOT           /**< Ordinary x rows and y from crpx_affine_pack_target(). */
} crpx_affine_metric;

/* Rearrange m rows of width finite values into a separate m*width buffer for PACKED_DOT.
   O(m*width) time, no allocation. Keep the packed values immutable for repeated searches and
   use only with the same dimensions. Normalise both series first for cosine similarity. */
crpx_status crpx_affine_pack_target (const double *y, size_t m, size_t width, double *packed);

/* Called for in-band pairs. On success write one finite score. Errors propagate to the caller. */
typedef crpx_status (*crpx_affine_callback) (void *context, size_t i, size_t j, double *score);

/* Write count finite scores for (i,first_j) through (i,first_j+count-1). Borrow scores for this
   call only. Applies the same offset and error rules as the single-pair callback. */
typedef crpx_status (*crpx_affine_span_callback) (void *context, size_t i, size_t first_j, size_t count,
                                                  double *scores);

typedef struct {
  size_t n, m; /**< First and second row counts. Empty inputs allowed. */
  crpx_affine_metric metric;
  double offset;                /**< Add to every paired score, e.g. -0.5 for cosine. */
  size_t width;                 /**< Vector dimension or alphabet size. Ignored for callback. */
  const double *x, *y;          /**< Row-major finite vectors except packed y for PACKED_DOT. */
  /* n and m codes in [0,width). Select the union member matching the metric. */
  union {
    const size_t *first;
    const uint8_t *first_bytes;
  };
  union {
    const size_t *second;
    const uint8_t *second_bytes;
  };
  const double *table;          /**< table[first[i]*width + second[j]]. */
  union {
    crpx_affine_callback pair;
    crpx_affine_span_callback span;
  };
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

/* Maximise the score inside the requested band, allowing switches between opposite gaps by default.
   CRPX_ERROR_NOT_FOUND if the band admits no path. A successful restricted search can miss the
   unrestricted optimum. Inputs are borrowed for the call. Supply non-overlapping output storage.
   For w columns in the band: O((n+1)w) cell updates plus pair scoring and input validation.
   Score uses O(w) rolling storage, plus O(n+m) for cosine norms. Traceback also reserves
   (n+1)w bytes for predecessors and O(n+m) bytes for the owned path. */
crpx_status crpx_affine_score (const crpx_affine_input *data, const crpx_affine_options *options,
                               crpx_affine_workspace *workspace, double *score);
crpx_status crpx_affine_align (const crpx_affine_input *data, const crpx_affine_options *options,
                               crpx_affine_workspace *workspace, crpx_affine_result **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
const char *crpx_matrix_directory (void);
crpx_status crpx_score_matrix_from_counts (size_t width, const char *const *labels, const double *counts,
                                           double pseudocount, double units_per_bit, crpx_score_matrix **out);
crpx_status crpx_score_matrix_from_transition (size_t width, const char *const *labels, const double *transition,
                                               const double *background, double units_per_bit, crpx_score_matrix **out);
crpx_status crpx_score_matrix_code (const crpx_score_matrix *matrix, const char *label, uint8_t *code);

#ifdef __cplusplus
}
#endif
#endif
