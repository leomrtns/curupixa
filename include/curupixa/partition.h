/* SPDX-License-Identifier: MIT */
/*! \file partition.h
    \brief Cluster observations and measure agreement, separation and dispersion. */
#ifndef CURUPIXA_PARTITION_H
#define CURUPIXA_PARTITION_H
#include "execution.h"
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "random_stream.h"
#include "distance_matrix.h"
/* Owned labels[n] index sizes[k] and centres[k*dimensions] or exemplars[k].
   cost sums squared errors for Euclidean centroids, one minus cosine for spherical centroids,
   or assigned distances for exemplars. Fixed-budget fits leave converged false.
   At an iteration limit inspect converged. Failures leave *out NULL. */
typedef struct {
  size_t n, k, dimensions, iterations;
  size_t *labels, *sizes, *exemplars;
  double *centres;
  double cost;
  bool converged;
} crpx_partition;
void crpx_partition_free (crpx_partition *result);
/* Lloyd iterations on n by dimensions row-major finite observations, k<=n. Supply distinct initial row
   indices or NULL for k-means++ with a private rng. Empty clusters take the largest residual
   from a non-singleton cluster. O(iterations*n*k*dimensions) time. */
crpx_status crpx_kmeans_fit (const double *x, size_t n, size_t dimensions, size_t k, const size_t *initial,
                             crpx_rng_stream *rng, size_t max_iterations, crpx_partition **out);
/* Split largest eligible group first. Stop when k_limit groups are reached or every group is
   at/below max_size, at depth_limit, or fails min_gain (absolute SSE reduction). Each child needs
   at least min_size rows. SIZE_MAX disables depth limit. max_size=1 attempts all splits up to k_limit. */
typedef struct {
  size_t k_limit, max_size, min_size, depth_limit, max_iterations;
  double min_gain;
} crpx_bisection;
crpx_status crpx_kmeans_bisect (const double *x, size_t n, size_t dimensions, const crpx_bisection *options,
                                crpx_rng_stream *rng, crpx_partition **out);
/* Similarity = negative distance, diagonal = preference[i]. 0<=damping<1. Require stable>0
   unchanged nonempty exemplar sets for convergence. Dense input borrows the packed matrix.
   If offsets[n+1] and indices are supplied, each sorted distinct row lists permitted exemplar IDs
   including self and at least one other. Restricted search needs two doubles per allowed pair.
   No exemplars or uncovered rows at limit return CONVERGENCE. */
crpx_status crpx_affinity_propagation_fit (const struct crpx_distance_matrix_struct *matrix, const double *preference,
                                           const size_t *offsets, const size_t *indices, double damping, size_t stable,
                                           size_t max_iterations, crpx_partition **out);

/*! Independent k-means++ starts on the same rows. Use seed and stream IDs first_id through
   first_id+count-1, independent of scheduling. Supply count output slots. Free each successful
   partition with crpx_partition_free, even on partial failure. Failed items leave NULL.
   Top-level argument errors before dispatch leave the output array untouched. */
crpx_status crpx_kmeans_fit_batch (const double *x, size_t n, size_t dimensions, size_t k, size_t max_iterations,
                                   uint64_t seed, uint64_t first_id, size_t count, crpx_partition **results,
                                   const crpx_execution_options *options, crpx_status *statuses);

/* Compare two complete label vectors on the same n>=2 observations. Every size_t value is a label,
   including SIZE_MAX. First = prediction, second = reference for directional measures.
   Each occupied cell gives the original labels and the sizes of the intersection and both groups. */
typedef struct {
  size_t first, second, count, first_size, second_size;
} crpx_partition_cell;

typedef struct {
  size_t first_clusters, second_clusters, intersections;
  uint64_t first_pairs, second_pairs, shared_pairs; /* Unordered distinct pairs grouped together. */
  double rand_index, adjusted_rand, jaccard, dice, fowlkes_mallows;
  double wallace_first_to_second, wallace_second_to_first;
  double adjusted_wallace_first_to_second, adjusted_wallace_second_to_first;
  double bcubed_precision, bcubed_recall, bcubed_f1; /* Mean over observations, then harmonic mean. */
  double first_entropy, second_entropy, mutual_information, variation_of_information; /* Natural logs. */
  double homogeneity, completeness, v_measure; /* V = arithmetic-mean normalised mutual information. */
} crpx_partition_comparison;

/* Supply cells[n] for reusable scratch and the sparse contingency table, or NULL for temporary
   storage. On success read cells[0..intersections) in lexicographic order. O(n log n) sorting,
   O(n) space. Pair counts must fit uint64_t. Undefined pair ratios are NaN. Identical partitions
   give adjusted Rand and V of one even for constant labels. See docs/partitions.md. */
crpx_status crpx_partition_compare (const size_t *first, const size_t *second, size_t n,
                                    crpx_partition_comparison *out, crpx_partition_cell *cells);

/* Maximum overlap under one-to-one relabelling. Labels must cover 0..k-1 on each side.
   Supply mapping[first_k] for the matched second labels, SIZE_MAX for unmatched rows.
   *matched counts observations in matched cells. O(n + min(k1,k2)^2 max(k1,k2)) time,
   O(k1*k2) scratch. Tied assignments can have different mappings. */
crpx_status crpx_partition_match (const size_t *first, size_t first_k, const size_t *second, size_t second_k,
                                  size_t n, size_t *mapping, size_t *matched);

/* labels is a row-major runs by n array with arbitrary IDs. Return one minus the weighted
   proportion of runs grouping each pair together. Weights[runs] must be finite, non-negative
   with a positive finite sum, or NULL for equal weights. O(runs*n^2) time. Release *out with
   crpx_distance_matrix_free. Errors leave *out NULL. */
crpx_status crpx_partition_coassociation_distances (const size_t *labels, size_t runs, size_t n,
                                                    const double *weights, crpx_distance_matrix_t *out);

/* Silhouette widths use (between-within)/max(between,within), zero for a zero denominator.
   neighbour indexes the closest competing group, with ties resolved by the smallest index. */
typedef struct {
  double within, between, width;
  size_t neighbour;
} crpx_silhouette;

/* For a complete n by n dissimilarity matrix, labels[n] must cover 0..k-1, 2<=k<=n.
   items[n] reports mean distance within the group excluding self, lowest mean distance to
   another group, width and competing group. Singleton within and width are zero.
   mean is the optional mean width across observations. O(n^2) time, O(k) scratch. */
crpx_status crpx_partition_silhouette (const struct crpx_distance_matrix_struct *matrix, const size_t *labels,
                                       size_t k, crpx_silhouette *items, double *mean);

/* Medoids are k distinct sample IDs, 2<=k<=n. Use the two nearest medoid distances, including
   self. neighbour indexes the medoids array. Only distances to medoids must be finite.
   Supply items[n] and optionally the mean width. O(n*k) time and constant scratch. */
crpx_status crpx_medoid_silhouette (const struct crpx_distance_matrix_struct *matrix, const size_t *medoids,
                                    size_t k, crpx_silhouette *items, double *mean);

/* Minimum separation divided by maximum within-group diameter. Same inputs as the ordinary
   silhouette. O(n^2) time, O(k) scratch. Zero diameter gives +infinity or NaN for 0/0. */
crpx_status crpx_partition_dunn (const struct crpx_distance_matrix_struct *matrix, const size_t *labels,
                                 size_t k, double *index);

typedef struct {
  double within_ss, between_ss; /* Sums of squared Euclidean distances. */
  double calinski_harabasz, davies_bouldin;
} crpx_centroid_scores;

/* x is n by dimensions, row-major, finite. Labels must cover 0..k-1, 2<=k<n.
   Recompute centroids from x. Davies-Bouldin uses mean Euclidean distance to the centroid.
   Zero denominators give +infinity or NaN for 0/0. O((n+k^2)*dimensions) time and
   O(k*dimensions) scratch. All scoring routines borrow inputs. Discard output on error. */
crpx_status crpx_partition_centroid_scores (const double *x, size_t n, size_t dimensions,
                                            const size_t *labels, size_t k, crpx_centroid_scores *out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_kmeans_run (const double *x, size_t n, size_t dimensions, size_t k, const size_t *initial,
                             crpx_rng_stream *rng, size_t max_iterations, crpx_partition **out);
crpx_status crpx_kmeans_run_batch (const double *x, size_t n, size_t dimensions, size_t k, size_t max_iterations,
                                   uint64_t seed, uint64_t first_id, size_t count, crpx_partition **results,
                                   const crpx_execution_options *options, crpx_status *statuses);
crpx_status crpx_affinity_propagation (const struct crpx_distance_matrix_struct *matrix, const double *preference,
                                       const size_t *offsets, const size_t *indices, double damping, size_t stable,
                                       size_t max_iterations, crpx_partition **out);

#ifdef __cplusplus
}
#endif
#endif
