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

typedef enum { CRPX_LENGTHS_REQUIRE, CRPX_LENGTHS_UNIT_IF_ABSENT, CRPX_LENGTHS_UNIT_IF_MISSING } crpx_tree_length_policy;
typedef enum { CRPX_LENGTHS_FEATURE_MEAN, CRPX_LENGTHS_OLS, CRPX_LENGTHS_NNLS } crpx_tree_length_method;
typedef struct {
  bool normalise_inputs; /* Divide each observation by its non-stem total before averaging. */
  crpx_tree_length_policy missing;
} crpx_tree_length_options;
typedef struct crpx_tree_length_model crpx_tree_length_model;
/* Defaults: normalise each observation and use UNIT_IF_MISSING. Missing edges receive one unit (half at
   each side of an unrooted binary storage root), with a warning. UNIT_IF_ABSENT allows this only on wholly
   unannotated trees. REQUIRE reports any missing edge. All policies exclude the root stem. */
void crpx_tree_length_options_init (crpx_tree_length_options *options);
/*! For each tip calculate the decrease in phylogenetic diversity on removing it. Write one value per node ID
   (zero at internal nodes). Rooted diversity connects tips to the biological root. Unrooted diversity spans the tips
   alone. Exclude stems. The missing-length policy controls which edges can receive unit lengths. O(nodes) time and scratch. */
crpx_status crpx_tree_tip_diversity_loss (const crpx_tree *tree, crpx_tree_length_policy missing,
                                          double *loss, size_t capacity);

/*! Immutable snapshot for nested maximum phylogenetic diversity (PD) sets. Same edge, root and missing-length
   rules as tip_diversity_loss. Accepts polytomies. No source pointer survives construction. */
typedef struct crpx_tree_diversity crpx_tree_diversity;
crpx_status crpx_tree_diversity_new (const crpx_tree *tree, crpx_tree_length_policy missing, crpx_tree_diversity **out);
void crpx_tree_diversity_free (crpx_tree_diversity *index);
typedef struct {
  crpx_node_id tip;
  double gain, diversity; /**< Increment and cumulative PD in input length units. */
} crpx_diversity_step;
/*! constraints is NULL or one int8_t per original node. At tips -1 excludes, 0 allows, +1 requires.
   Supply steps for at least the eligible tips. Returns *used eligible tips, required tips first. Every prefix
   containing all required tips maximises PD at its size. Read backwards for successive deletions.
   Unrooted singleton PD is zero. Ties use node order. O(nodes + tips log tips) time, O(nodes) scratch.
   Steel (2005), Phylogenetic diversity and the greedy algorithm. */
crpx_status crpx_tree_diversity_order (const crpx_tree_diversity *index, const int8_t *constraints,
                                       crpx_diversity_step *steps, size_t capacity, size_t *used);
typedef enum { CRPX_PD_NEVER, CRPX_PD_SOMETIMES, CRPX_PD_ALWAYS } crpx_diversity_membership;
/*! Classify every tip across all optimum size-k sets under the same constraints. tolerance is an absolute
   PD shortfall counted as a tie. Supply one entry per original node (internal nodes receive NEVER).
   Optional sensitivity analysis costs up to one further ordering per eligible tip, O(nodes) scratch. */
crpx_status crpx_tree_diversity_membership (const crpx_tree_diversity *index, const int8_t *constraints, size_t k,
                                            double tolerance, crpx_diversity_membership *membership, size_t capacity);

/* Explicitly replace all non-root edges by a finite nonnegative constant, retaining the root stem and other metadata in a copy. For
   topology-only observations, length=1 supplies unit weights before a length-requiring analysis. Existing edge weights are replaced only by
   this explicit request, never by a fallback hidden inside scoring. O(nodes) work/storage; failure sets out=NULL. */
crpx_status crpx_tree_lengths_uniform (const crpx_tree *tree, double length, crpx_tree **out);
/* Return an independent copy scaled to non-root total one, plus optional original total. Inputs are unchanged; no hidden scale metadata is
   attached. Use unit fallback for missing edges. A tree with edges of total zero gives equal shares per biological edge and
   reports original_total=0 with a warning. A topology with no edges cannot be normalised. Requesting the original total
   requires that it fit in a double. The root stem retains its annotation.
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
   NNLS refits the other edges whenever an edge reaches zero (crpx_least_squares_solve_nonnegative).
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
   retain separate edges. missing controls imputation. For zero total, total and average scaling assign uniform biological
   edges with a warning and report divisor zero. Bounded scaling retains every edge if none exceeds epsilon. Optional
   divisor reports one for original/nodal. O(nodes) time and space. */
crpx_status crpx_tree_lengths_transform (const crpx_tree *tree, crpx_tree_scale mode, double epsilon,
                                         crpx_tree_length_policy missing, crpx_tree **out, double *divisor);
/* Like new_from_distances but drop NaN pairs from the least-squares design.
   OLS requires enough independent rows. NNLS solutions can be nonunique. */
crpx_status crpx_tree_length_model_new_from_incomplete_distances (const struct crpx_distance_matrix_struct *distances,
                                                                  const char *const *labels,
                                                                  crpx_tree_length_method method,
                                                                  crpx_tree_length_model **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_length_model_new_from_observations (const struct crpx_distance_matrix_struct *distances,
                                                          const char *const *labels, crpx_tree_length_method method,
                                                          crpx_tree_length_model **out);

#ifdef __cplusplus
}
#endif
#endif
