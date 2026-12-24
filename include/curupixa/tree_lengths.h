/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file tree_lengths.h
   \brief Normalise tree edge weights and assign lengths from a weighted tree distribution. */
#ifndef CURUPIXA_TREE_LENGTHS_H
#define CURUPIXA_TREE_LENGTHS_H
#include "newick_space.h"
#include "distance_matrix.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum { CRPX_LENGTHS_REQUIRE, CRPX_LENGTHS_UNIT_IF_ABSENT } crpx_tree_length_policy;
typedef enum { CRPX_LENGTHS_FEATURE_MEAN, CRPX_LENGTHS_OLS, CRPX_LENGTHS_NNLS } crpx_tree_length_method;
typedef struct {
  bool normalise_inputs; /* Divide each observation by its non-stem total before averaging. */
  crpx_tree_length_policy missing;
} crpx_tree_length_options;
typedef struct crpx_tree_length_model crpx_tree_length_model;
/* Defaults: normalise observations, reject missing lengths. UNIT_IF_ABSENT explicitly uses one per stored non-root edge only when ALL such
   edges lack lengths, with INFO diagnostic; partial annotations remain errors. Root stem is never a metric edge. */
void crpx_tree_length_options_init (crpx_tree_length_options *options);
/*! For each tip calculate the decrease in phylogenetic diversity on removing it. Write one value per node ID
   (zero at internal nodes). Rooted diversity connects tips to the biological root. Unrooted diversity spans the tips
   alone. Exclude stems. Require complete nonnegative lengths, or explicitly select unit fallback for wholly absent
   lengths (one unit across both halves of an unrooted degree-two storage root). O(nodes) time and scratch. */
crpx_status crpx_tree_tip_diversity_loss (const crpx_tree *tree, crpx_tree_length_policy missing,
                                          double *loss, size_t capacity);
/* Explicitly replace all non-root edges by a finite nonnegative constant, retaining the root stem and other metadata in a copy. For
   topology-only observations, length=1 supplies unit weights before a length-requiring analysis. Existing edge weights are replaced only by
   this explicit request, never by a fallback hidden inside scoring. O(nodes) work/storage; failure sets out=NULL. */
crpx_status crpx_tree_lengths_uniform (const crpx_tree *tree, double length, crpx_tree **out);
/* Return an independent copy scaled to non-root total one, plus optional original total. Inputs are unchanged; no hidden scale metadata is
   attached. Complete nonnegative finite lengths and positive representable total required. Root stem annotation is preserved unchanged.
   Failure sets out=NULL and leaves original_total unchanged. O(nodes) work/storage. */
crpx_status crpx_tree_lengths_normalise (const crpx_tree *tree, crpx_tree **out, double *original_total);
/* Prepare immutable conditional clade/split means, or a mean patristic matrix for fixed-topology OLS or NNLS. Same unique taxon labels and logical
   rootedness required throughout. Multiplicity times optional finite nonnegative likelihood defines weights; NULL uses multiplicities.
   Zero-weight observations are skipped. Inputs are not retained. Feature means condition on occurrence, include terminal features, and sum
   duplicate clades/splits within each tree (unary paths and the two halves of an unrooted storage-root edge). Preparation: feature hashing
   O(sum(nodes*ceil(taxa/64))) expected work/storage plus name lookups; least squares instead O(sum(nodes*taxa)+taxa^2) work and O(taxa^2) retained
   storage, using patristic matrices. One model can be shared by independent workers. */
crpx_status crpx_tree_length_model_new (const crpx_tree_space *space, const double *likelihoods,
                                        crpx_tree_length_method method, const crpx_tree_length_options *options,
                                        crpx_tree_length_model **out);
/* Copy a complete finite pairwise matrix with at least two rows in its original units. labels[i]
   names row i and must be unique and nonempty. Choose OLS or NNLS. The
   model accepts either logical rooting since pair distances have no root.
   O(n^2) storage and pair visits plus name sorting. Failure sets *out=NULL. */
crpx_status crpx_tree_length_model_new_from_distances (const struct crpx_distance_matrix_struct *distances,
                                                      const char *const *labels, crpx_tree_length_method method,
                                                      crpx_tree_length_model **out);
void crpx_tree_length_model_free (crpx_tree_length_model *model);
/* Clone topology and metadata, assigning lengths independently of the topology score. FEATURE_MEAN uses rooted clades or unrooted splits;
   unseen features remain missing with WARNING (no invented estimate). Duplicate features share their identifiable total equally. Both least-squares methods use
   unrooted splits regardless of biological rootedness: minimise sum_{i<j}(d_mean(i,j)-sum_{e on path(i,j)}l_e)^2 using pivoted Householder
   QR, grouping identical columns before fitting. Root/unary subdivisions cannot be separately identified by tip distances; equal sharing is
   an explicit convention. OLS is unconstrained: negative fitted lengths are permitted, reported with WARNING and never silently clipped.
   NNLS refits the other edges whenever an edge reaches zero (crpx_nnls).
   Multifurcations supported; rank-deficient/empty designs return recoverable errors. OLS work O(taxa^2*edges^2), storage O(taxa^2*edges),
   with O(edges^2) per additional NNLS step. Root stem is retained, never fitted. No likelihood/significance test is
   implied. References: Cavalli-Sforza & Edwards (1967), doi:10.1111/j.1558-5646.1967.tb03411.x; QR solver contract in numerics.h. Failure
   sets out=NULL; on success ownership belongs to caller. */
crpx_status crpx_tree_length_model_assign (const crpx_tree_length_model *model, const crpx_tree *tree, crpx_tree **out);

typedef enum {
  CRPX_SCALE_ORIGINAL,
  CRPX_SCALE_NODAL,
  CRPX_SCALE_AVERAGE,
  CRPX_SCALE_RESIZED,
  CRPX_SCALE_TOTAL,
  CRPX_SCALE_BOUNDED
} crpx_tree_scale;
/* Transform a copy preserving metadata and the stem. Average divides by mean edge length,
   resized by node count, total by edge sum, bounded by shortest edge > epsilon.
   Nodal replaces each edge by the indicator length > epsilon. Unrooted degree-two
   storage roots split one edge whose halves are transformed jointly. Unary chains
   retain separate edges. missing controls wholly absent lengths. Optional divisor
   reports 1 for original/nodal. O(nodes) time and space. */
crpx_status crpx_tree_lengths_transform (const crpx_tree *tree, crpx_tree_scale mode, double epsilon,
                                         crpx_tree_length_policy missing, crpx_tree **out, double *divisor);
/* Like new_from_distances but drop NaN pairs from the least-squares design.
   OLS requires enough independent rows. NNLS solutions can be nonunique. */
crpx_status crpx_tree_length_model_new_from_observations (const struct crpx_distance_matrix_struct *distances,
                                                          const char *const *labels, crpx_tree_length_method method,
                                                          crpx_tree_length_model **out);

#ifdef __cplusplus
}
#endif
#endif
