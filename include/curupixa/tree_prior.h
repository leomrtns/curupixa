/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file tree_prior.h
   \brief Tree priors and finite-population coalescence, with explicit conditioning and random state.
   Kingman (1982), doi:10.1016/0304-4149(82)90011-4; Gernhard (2008), doi:10.1016/j.jtbi.2008.04.005;
   Mallo, de Oliveira Martins and Posada (2016), doi:10.1093/sysbio/syv082. */
#ifndef CURUPIXA_TREE_PRIOR_H
#define CURUPIXA_TREE_PRIOR_H
#include "sampling.h"
/* These biological prior distributions describe rooted trees. Samples are marked logically rooted, including rooted PDA. Density evaluation
   requires an explicitly rooted input and returns UNSUPPORTED otherwise. Random constraint resolution separately supports rooted clades or
   unrooted splits and preserves the constraint's interpretation. */
#ifdef __cplusplus
extern "C" {
#endif
typedef enum {
  CRPX_TREE_PRIOR_UNIFORM,
  CRPX_TREE_PRIOR_YULE,
  CRPX_TREE_PRIOR_BIRTH_DEATH,
  CRPX_TREE_PRIOR_COALESCENT,
  CRPX_TREE_PRIOR_BOUNDED_COALESCENT
} crpx_tree_prior_kind;
typedef struct {
  crpx_tree_prior_kind kind;
  double birth_rate, death_rate, origin_age, coalescent_scale;
} crpx_tree_prior;
/* Uniform means labelled rooted binary topologies (PDA), without lengths. Yule/BD condition on n contemporary tips and fixed origin_age,
   with complete sampling. birth_rate>0, death_rate>=0; subcritical and critical BD are supported. They return the reconstructed extant
   tree, excluding extinct lineages and root stem. Coalescent uses constant pairwise waiting-time scale (e.g. 2Ne for diploids). All outputs
   are rooted binary; labels are copied. Independent calls share no state. BOUNDED_COALESCENT conditions the
   coalescent on reaching one lineage before the positive origin_age; it supports at most 512 tips. Its crown is
   younger than origin_age and the remaining stem is omitted. It uses the same pairwise time scale as COALESCENT. */
crpx_status crpx_tree_prior_sample (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                    crpx_uniform_function uniform, void *state, crpx_tree **out);
/* Draw a complete tree given a root split. side[i] assigns tip i to one of two non-empty groups. Uniform uses independent
   PDA resolutions on the two sides. Dated priors condition their ranked topology on the split while retaining their original branching-time
   distribution. No rejection sampling of rare splits is used. */
crpx_status crpx_tree_prior_sample_given_root_split (const crpx_tree_prior *prior, size_t leaves,
                                                     const char *const *labels, const bool *side,
                                                     crpx_uniform_function uniform, void *state, crpx_tree **out);
/* Natural log probability of a particular labelled split with first_side tips on one side.
   Exchangeability gives every split of that size the same probability. */
crpx_status crpx_tree_prior_split_log_probability (const crpx_tree_prior *prior, size_t leaves, size_t first_side,
                                                   double *out);
/* Density of labelled, non-plane trees with respect to ordered branching ages; child order contributes no factor. Inputs for dated priors
   must be ultrametric, have positive edges and contemporary tips. The bounded coalescent subtracts log P(N(origin_age)=1)
   and has zero density at or beyond that deadline. Uniform ignores lengths. No fitting of parameters is performed. Outputs
   stay unchanged on failure. */
crpx_status crpx_tree_prior_log_density (const crpx_tree_prior *prior, const crpx_tree *tree, double *value);
/* Uniform labelled binary resolutions conditional on supplied clades. Existing lengths/labels are retained; new edges have length zero.
   Unary constraints are rejected by this inference interface (the lower constructor can preserve them). The density is a topology
   probability, not a density for new branch lengths. */
crpx_status crpx_tree_resolution_sample (const crpx_tree *constraint, crpx_uniform_function uniform, void *state,
                                         crpx_tree **out);
crpx_status crpx_tree_resolution_log_probability (const crpx_tree *constraint, const crpx_node_id *constraint_tips,
                                                  const crpx_tree *candidate, const crpx_node_id *candidate_tips,
                                                  size_t taxa, double *value);

/*! Finite-population coalescent calculations for composing species/locus/gene simulators. At k lineages the
   total merger rate is k*(k-1)/(2*coalescent_scale). duration and coalescent_scale use the same time unit;
   for diploid populations in generations the usual scale is 2Ne. Counts run backwards in biological time.
   The caller supplies biological time direction and branch units for these scalar operations.
   In the complexity bounds below, n denotes initial_lineages. */
#define CRPX_COALESCENT_MAX_LINEAGES 512u

/*! Write P(N(duration)=j | N(0)=initial_lineages) at out[j], j=0..initial_lineages, or its natural logarithm.
   Supply 0..512 initial lineages, finite duration>=0, finite scale>0, and capacity>=initial_lineages+1.
   Zero and one lineage are absorbing. Impossible counts have probability zero/log probability -INFINITY.
   Positive probabilities may underflow in ordinary output; log output preserves rare transitions unless the
   logarithm itself overflows. Output is unchanged on failure. Reuses the general Markov-chain evaluator for
   short intervals, with O(n^2) temporary space and O(n*(n+256)*(1+n^2*duration/scale)) worst-case work there.
   A stable long-interval spectral sum takes O(n^2) work and O(n) scratch. No mutable state is shared. */
crpx_status crpx_coalescent_compute_lineage_count_probabilities (
    size_t initial_lineages, double duration, double coalescent_scale, bool log_probabilities,
    double *out, size_t capacity);

/*! Draw ordinary merger times within one population branch. Supply capacity>=max(initial_lineages-1,0).
   On success, initial_lineages-*remaining_lineages slots contain strictly increasing elapsed times in
   (0,duration). Assign uniformly selected pairs separately when constructing a genealogy. O(n) work, O(n)
   automatic scratch, no allocation. Arguments follow the probability function's ranges. A zero uniform draw uses
   2^-54, as in the whole-tree sampler. A branch with n<2 or duration=0 needs neither a callback nor a times array.
   Outputs remain unchanged on error; the caller-owned random stream may advance. */
crpx_status crpx_coalescent_sample_branch_merger_times (
    size_t initial_lineages, double duration, double coalescent_scale, crpx_uniform_function uniform,
    void *state, double *merger_times, size_t capacity, size_t *remaining_lineages);

/*! Draw exactly initial_lineages-final_lineages merger times conditional on N(duration)=final_lineages.
   Requires 0<=final<=initial<=512, finite duration>=0 and finite scale>0. A positive count cannot reach zero;
   a decreasing count at duration zero is also impossible (NOT_FOUND with a diagnostic). Supply the required
   number of output slots; for no mergers, callback and times may be NULL. Output times increase strictly
   inside (0,duration). Exponential tilting avoids rejecting almost every draw for a rare endpoint, including
   complete coalescence before a short deadline. O(n) scratch and work per attempt; 1000000 failed attempts
   return CONVERGENCE. Outputs are unchanged on error, but the stream may advance. NUMERIC reports times
   that cannot be distinguished in double precision; no positive length floor is inserted. A zero uniform
   draw uses 2^-54, matching the whole-tree prior's endpoint convention. */
crpx_status crpx_coalescent_sample_branch_merger_times_given_final_count (
    size_t initial_lineages, size_t final_lineages, double duration, double coalescent_scale,
    crpx_uniform_function uniform, void *state, double *merger_times, size_t capacity);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_prior_sample_split (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                          const bool *side, crpx_uniform_function uniform, void *state,
                                          crpx_tree **out);
crpx_status crpx_tree_resolution_log_density (const crpx_tree *constraint, const crpx_node_id *constraint_tips,
                                              const crpx_tree *candidate, const crpx_node_id *candidate_tips,
                                              size_t taxa, double *value);

#ifdef __cplusplus
}
#endif
#endif
