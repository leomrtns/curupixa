/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file tree_summary.h
   \brief Weighted consensus and credibility summaries of a single common-taxon treespace.
   Link curupixa::phylogenetics. Rootedness is biological metadata, never inferred from storage orientation. Margush and McMorris (1981),
   consensus; Baele et al. (2025), doi:10.1093/bioinformatics/btaf488, HIPSTR. Unrooted reconstruction uses a canonical reference tip and
   the observed directional component divisions. */
#ifndef CURUPIXA_TREE_SUMMARY_H
#define CURUPIXA_TREE_SUMMARY_H
#include "newick_space.h"
#include "bipartition.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_tree_summary crpx_tree_summary;
typedef enum {
  CRPX_SUMMARY_EXTENDED = 1,
  CRPX_SUMMARY_MCC,
  CRPX_SUMMARY_HIPSTR,
  CRPX_SUMMARY_MRHIPSTR,
  CRPX_SUMMARY_QUARTET,
  CRPX_SUMMARY_QUARTET_OBSERVED,
  CRPX_SUMMARY_MAP,
  CRPX_SUMMARY_CCP_MAP
} crpx_tree_summary_method;
typedef struct {
  size_t entries, unique_topologies, credible_entries;
  double total_weight, leading_frequency, entropy, effective_topologies, coverage;
} crpx_tree_summary_diagnostics;
/*! Prepare an immutable owned snapshot. Taxon labels must be nonempty, unique and identical across entries; correspondence is alphabetical.
   likelihoods=NULL assigns factor one; otherwise factors must be finite and nonnegative and multiply integer multiplicities. At least one
   effective weight must be positive. A posterior sample ordinarily needs no further likelihood weighting. No input pointer is retained.
   Preparation uses packed uint64_t masks and open-addressed hash tables for clades and divisions. Expected preparation cost is proportional
   to the total node-mask words, plus sorting masks and per-entry feature signatures. Complete-signature checked topology hashing aggregates
   duplicate weights in expected total-signature work; sorting U unique weights costs O(U log U). Consensus compatibility/reconstruction can
   take quadratic feature comparisons. Empirical diagnostics reuse cumulative frequencies in O(log U) time; MAP reuses its cached winner. */
crpx_status crpx_tree_summary_new (const crpx_tree_space *space, const double *likelihoods, crpx_tree_summary **out);
/* Same as new with exp(log factor - largest log factor). Negative infinity excludes an entry. The total and entry weights use this rescaled
   unit. Very small factors may underflow. */
crpx_status crpx_tree_summary_new_from_log_factors (const crpx_tree_space *space, const double *logs,
                                                    crpx_tree_summary **out);
/* Explicit leaf IDs tips[entry][taxon] replace input tip names with labels in the owned snapshot. Supply positive integer multiplicities OR
   real nonnegative weights, both NULL for one per entry. Real zero weights skip the corresponding entries. All included trees share logical
   rootedness. Explicit label order defines mask bits and the first reference tip for unrooted data. */
crpx_status crpx_tree_summary_new_from_mapped_trees (const crpx_tree *const *trees, const crpx_node_id *const *tips,
                                                     size_t count, size_t taxa, const char *const *labels,
                                                     const uint64_t *multiplicities, const double *weights,
                                                     crpx_tree_summary **out);
/* Unrooted, complete species bipartitions in labels order. Nonnegative weights (NULL means one) add across identical and complementary
   rows. total_weight is the denominator for each split (one for frequencies). Each combined weight must be <= total_weight. Ignore trivial
   splits. No sample trees are required. Supports extended consensus, feature queries, construction and CRPX_TREE_SAMPLE_SPLITS.
   Tree-dependent requests return UNSUPPORTED. All inputs are copied. */
crpx_status crpx_tree_summary_new_from_bipartitions (size_t taxa, const char *const *labels,
                                                     const crpx_bipartition_t *splits, const double *weights,
                                                     size_t count, double total_weight, crpx_tree_summary **out);
void crpx_tree_summary_free (crpx_tree_summary *model);
/*! Clone with a common computational root on the edge of taxon zero for unrooted models. The returned clone is marked rooted to permit
   explicitly requested rooted kernels. This is a representation convention, not an inferred biological rooting. Rooted models retain their
   input root. The input is never changed. */
crpx_status crpx_tree_summary_orient (const crpx_tree_summary *model, const crpx_tree *tree, crpx_tree **out);
bool crpx_tree_summary_is_rooted (const crpx_tree_summary *model);
size_t crpx_tree_summary_taxa (const crpx_tree_summary *model);
size_t crpx_tree_summary_entries (const crpx_tree_summary *model);
/*! Borrow a tree or taxon label until the summary is freed. Invalid indices give NULL for these views
   and NAN for an entry weight. Each entry weight includes its multiplicity and any supplied factor. */
const crpx_tree *crpx_tree_summary_entry (const crpx_tree_summary *model, size_t index);
double crpx_tree_summary_entry_weight (const crpx_tree_summary *model, size_t index);
const char *crpx_tree_summary_label (const crpx_tree_summary *model, size_t taxon);
/* SIZE_MAX for an unknown label. Total weight includes multiplicities. sample_count returns the exact integer count when fitted from
   counts, zero for real weights or bipartition input. */
size_t crpx_tree_summary_find_label_index (const crpx_tree_summary *model, const char *label);
double crpx_tree_summary_total_weight (const crpx_tree_summary *model);
uint64_t crpx_tree_summary_sample_count (const crpx_tree_summary *model);

/* Components include singletons, the full set and oriented internal sets. Component IDs differ from feature indices. Start at
   full_component and follow first_division then next until SIZE_MAX. Each division partitions parent into disjoint children. When has_ccp
   is true all observations are binary and conditional_probability is division weight / parent weight, otherwise NAN. Borrow masks until
   summary_free. find_component returns SIZE_MAX for absent or invalid masks. */
typedef struct {
  const uint64_t *mask;
  size_t words, taxa, first_division;
  double weight;
} crpx_tree_component;
typedef struct {
  size_t parent, left, right, next;
  double weight, conditional_probability;
} crpx_tree_division;
bool crpx_tree_summary_has_ccp (const crpx_tree_summary *model);
size_t crpx_tree_summary_component_count (const crpx_tree_summary *model);
size_t crpx_tree_summary_full_component (const crpx_tree_summary *model);
size_t crpx_tree_summary_find_component (const crpx_tree_summary *model, const uint64_t *mask, size_t words);
crpx_status crpx_tree_summary_component (const crpx_tree_summary *model, size_t id, crpx_tree_component *out);
crpx_status crpx_tree_summary_division (const crpx_tree_summary *model, size_t id, crpx_tree_division *out);

size_t crpx_tree_summary_feature_count (const crpx_tree_summary *model);
/*! Borrowed nontrivial clade/split mask, valid until model free. Unrooted masks always exclude canonical taxon zero. Padding is zero.
   Frequencies are weighted occurrence probabilities, counting a feature once per input tree. */
const uint64_t *crpx_tree_summary_feature_words (const crpx_tree_summary *model, size_t feature, size_t *words);
double crpx_tree_summary_feature_support (const crpx_tree_summary *model, size_t feature);
/*! Log support remains finite when a positive frequency underflows in ordinary probability space. */
double crpx_tree_summary_feature_log_support (const crpx_tree_summary *model, size_t feature);
size_t crpx_tree_summary_feature_size (const crpx_tree_summary *model, size_t feature);
/*! Construct a topology from pairwise compatible feature indices. Duplicates are harmless. All taxa are retained; missing relationships
   remain unresolved. Output owns labels, has no inferred branch lengths and inherits the logical rootedness of the model. */
crpx_status crpx_tree_summary_build_tree_from_features (const crpx_tree_summary *model, const size_t *features,
                                                        size_t count, crpx_tree **out);
/* Find the first entry in input order whose cumulative weight exceeds quantile * total weight.
   Supply a quantile in [0,1). Optional log_frequency gives the log relative frequency of the
   entire topology group. Requires sampled trees. O(log entries). */
crpx_status crpx_tree_summary_find_entry_by_quantile (const crpx_tree_summary *model, double quantile, size_t *entry,
                                                      double *log_frequency);
/* Visit features by decreasing priority, retaining compatible ones. Supply one finite priority per feature in feature-index order, or NULL
   for extended consensus. Ties follow the mask order. The optional score is always the sum of retained supports. The caller owns the resulting tree. */
crpx_status crpx_tree_summary_build_greedy_consensus (const crpx_tree_summary *model, const double *priorities,
                                                      crpx_tree **out, double *score);
/*! EXTENDED greedily adds compatible positive-support features in decreasing support order with lexical ties. Its score is summed retained
   feature support. MCC requires binary observations and returns the observed topology with largest summed log feature support; unrooted MCC is maximum bipartition
   credibility. HIPSTR is exact over the observed directional-division graph, not all possible trees. MRHIPSTR first maximises the number of
   majority features, then log credibility. Binary divisions are required for these reconstructions; unsupported unresolved components
   return UNSUPPORTED. Their score is log credibility. QUARTET_OBSERVED selects the observed candidate with maximum weighted
   resolved-quartet agreement. QUARTET starts there and applies steepest-improvement binary NNI until a local optimum; its score is expected
   resolved agreement, not a global-optimality certificate. Reconstructed QUARTET trees are always logically unrooted because the objective
   supplies no root constraint; an INFO diagnostic reports this for rooted inputs. QUARTET_OBSERVED preserves the sampled root. Quartet
   reconstruction requires binary observations and can be expensive: each candidate enumerates all taxa-choose-four quartets. These
   objectives differ and scores must not be compared across methods. MAP aggregates duplicate topology weights and returns the most frequent
   observed topology with its weighted frequency as score. CCP_MAP maximises the sum of log conditional division probabilities over the
   binary graph (CCD1), returning that log probability. It can reconstruct unseen trees. Stable label/mask ordering resolves ties. Output
   owns a tree. MAP/MCC and observed quartet outputs retain sampled annotations. Reconstructed quartet output transports starting-tree
   lengths with node IDs; these are inherited weights, not fitted estimates. Other reconstructions have no estimated lengths. Use
   tree_lengths.h explicitly if fitting is wanted; it does not affect the topology score. */
crpx_status crpx_tree_summary_build_tree (const crpx_tree_summary *model, crpx_tree_summary_method method,
                                          crpx_tree **out, double *score);
/*! Bounded quartet NNI counterpart. max_moves=0 searches until a local optimum; otherwise local_optimum=false means that the accepted-move
   budget ended before optimality was checked. A local optimum never certifies a globally optimal quartet tree. */
crpx_status crpx_tree_summary_optimise_quartets_nni (const crpx_tree_summary *model, size_t max_moves,
                                                     bool *local_optimum, crpx_tree **out, double *score);
/*! Group identical topologies and return the leading relative frequency, entropy in nats, exp(entropy) and size and coverage of the shortest
   prefix reaching requested_coverage in (0,1]. Frequencies are normalised grouped weights. Ties use entry order. One includes every
   positive-weight group. Binary search over cached cumulative frequencies takes O(log U) time for U distinct topologies. */
crpx_status crpx_tree_summary_diagnose (const crpx_tree_summary *model, double requested_coverage,
                                        crpx_tree_summary_diagnostics *out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
size_t crpx_tree_summary_label_index (const crpx_tree_summary *model, const char *label);
crpx_status crpx_tree_summary_from_features (const crpx_tree_summary *model, const size_t *features, size_t count,
                                             crpx_tree **out);
crpx_status crpx_tree_summary_entry_quantile (const crpx_tree_summary *model, double quantile, size_t *entry,
                                              double *log_frequency);
crpx_status crpx_tree_summary_greedy_consensus (const crpx_tree_summary *model, const double *priorities,
                                                crpx_tree **out, double *score);
crpx_status crpx_tree_summary_estimate (const crpx_tree_summary *model, crpx_tree_summary_method method,
                                        crpx_tree **out, double *score);
crpx_status crpx_tree_summary_quartet_search (const crpx_tree_summary *model, size_t max_moves, bool *local_optimum,
                                              crpx_tree **out, double *score);

#ifdef __cplusplus
}
#endif
#endif
