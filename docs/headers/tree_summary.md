# `<curupixa/tree_summary.h>`
Weighted consensus and credibility summaries of a single common-taxon treespace.

Include `<curupixa/tree_summary.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree summary methods](../tree-summary-methods.md), [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`newick_space.h`](newick_space.md) | Included automatically. |
## Public functions
[`crpx_tree_summary_diagnose()`](#crpx_tree_summary_diagnose), [`crpx_tree_summary_entries()`](#crpx_tree_summary_entries), [`crpx_tree_summary_entry()`](#crpx_tree_summary_entry), [`crpx_tree_summary_entry_weight()`](#crpx_tree_summary_entry_weight), [`crpx_tree_summary_estimate()`](#crpx_tree_summary_estimate), [`crpx_tree_summary_feature_count()`](#crpx_tree_summary_feature_count), [`crpx_tree_summary_feature_log_support()`](#crpx_tree_summary_feature_log_support), [`crpx_tree_summary_feature_size()`](#crpx_tree_summary_feature_size), [`crpx_tree_summary_feature_support()`](#crpx_tree_summary_feature_support), [`crpx_tree_summary_feature_words()`](#crpx_tree_summary_feature_words), [`crpx_tree_summary_free()`](#crpx_tree_summary_free), [`crpx_tree_summary_from_features()`](#crpx_tree_summary_from_features), [`crpx_tree_summary_is_rooted()`](#crpx_tree_summary_is_rooted), [`crpx_tree_summary_label()`](#crpx_tree_summary_label), [`crpx_tree_summary_new()`](#crpx_tree_summary_new), [`crpx_tree_summary_orient()`](#crpx_tree_summary_orient), [`crpx_tree_summary_quartet_search()`](#crpx_tree_summary_quartet_search), [`crpx_tree_summary_taxa()`](#crpx_tree_summary_taxa).
### crpx_tree_summary_diagnose
Aggregate duplicate topology masses, entropy in nats, effective topology count exp(entropy), and the smallest observed credible set reaching mass in (0,1]. Boundary ties use entry order; retained_mass reports the resulting actual coverage. Hash grouping, entropy and sorted cumulative masses are prepared once; each diagnostic request uses a binary search without allocating. Mass=1 includes all positive-weight topology groups even when a tiny normalised mass underflows. This is empirical topology diversity, not an MCMC effective sample size or a universal decision that one summary is adequate.

```c
crpx_status crpx_tree_summary_diagnose (const crpx_tree_summary *model, double mass,
                                        crpx_tree_summary_diagnostics *out);
```
### crpx_tree_summary_entries
```c
size_t crpx_tree_summary_entries (const crpx_tree_summary *model);
```
### crpx_tree_summary_entry
Borrowed owned-snapshot entry and its effective multiplicity*likelihood weight. Views survive until model free.

```c
const crpx_tree *crpx_tree_summary_entry (const crpx_tree_summary *model, size_t index);
```
### crpx_tree_summary_entry_weight
```c
double crpx_tree_summary_entry_weight (const crpx_tree_summary *model, size_t index);
```
### crpx_tree_summary_estimate
MAJORITY uses support>0.5; EXTENDED greedily adds compatible positive-support features in decreasing support order with lexical ties. Their score is summed retained feature support. MCC returns the observed topology with largest summed log feature support; unrooted MCC is maximum bipartition credibility. HIPSTR is exact over the observed directional-division graph, not all possible trees. MRHIPSTR first maximises the number of majority features, then log credibility. Binary divisions are required for these reconstructions; unsupported unresolved components return UNSUPPORTED. Their score is log credibility. QUARTET_OBSERVED selects the observed candidate with maximum weighted resolved-quartet agreement. QUARTET starts there and applies steepest-improvement binary NNI until a local optimum; its score is expected resolved agreement, not a global-optimality certificate. Reconstructed QUARTET trees are always logically unrooted because the objective supplies no root constraint; an INFO diagnostic reports this for rooted inputs. QUARTET_OBSERVED preserves the sampled root. Quartet reconstruction requires binary observations and can be expensive: each candidate enumerates all taxa-choose-four quartets. These objectives differ and scores must not be compared across methods. MAP aggregates duplicate topology weights and returns the highest mass observed topology, with its probability mass as score. Stable label/mask ordering resolves ties. Output owns a tree.

```c
crpx_status crpx_tree_summary_estimate (const crpx_tree_summary *model, crpx_tree_summary_method method,
                                        crpx_tree **out, double *score);
```
### crpx_tree_summary_feature_count
```c
size_t crpx_tree_summary_feature_count (const crpx_tree_summary *model);
```
### crpx_tree_summary_feature_log_support
Log support remains finite when a positive frequency underflows in ordinary probability space.

```c
double crpx_tree_summary_feature_log_support (const crpx_tree_summary *model, size_t feature);
```
### crpx_tree_summary_feature_size
```c
size_t crpx_tree_summary_feature_size (const crpx_tree_summary *model, size_t feature);
```
### crpx_tree_summary_feature_support
```c
double crpx_tree_summary_feature_support (const crpx_tree_summary *model, size_t feature);
```
### crpx_tree_summary_feature_words
Borrowed nontrivial clade/split mask, valid until model free. Unrooted masks always exclude canonical taxon zero. Padding is zero. Frequencies are weighted occurrence probabilities, counting a feature once per input tree.

```c
const uint64_t *crpx_tree_summary_feature_words (const crpx_tree_summary *model, size_t feature, size_t *words);
```
### crpx_tree_summary_free
```c
void crpx_tree_summary_free (crpx_tree_summary *model);
```
### crpx_tree_summary_from_features
Construct a topology from pairwise compatible feature indices. Duplicates are harmless. All taxa are retained; missing relationships remain unresolved. Output owns labels, has no inferred branch lengths and inherits the logical rootedness of the model.

```c
crpx_status crpx_tree_summary_from_features (const crpx_tree_summary *model, const size_t *features, size_t count,
                                             crpx_tree **out);
```
### crpx_tree_summary_is_rooted
```c
bool crpx_tree_summary_is_rooted (const crpx_tree_summary *model);
```
### crpx_tree_summary_label
```c
const char *crpx_tree_summary_label (const crpx_tree_summary *model, size_t taxon);
```
### crpx_tree_summary_new
Prepare an immutable owned snapshot. Taxon labels must be nonempty, unique and identical across entries; correspondence is alphabetical. likelihoods=NULL assigns factor one; otherwise factors must be finite and nonnegative and multiply integer multiplicities. At least one effective weight must be positive. A posterior sample ordinarily needs no further likelihood weighting. No input pointer is retained. Preparation uses packed uint64_t masks and open-addressed hash tables for clades and divisions. Expected preparation cost is proportional to the total node-mask words, plus sorting masks and per-entry feature signatures. Complete-signature checked topology hashing aggregates duplicate masses in expected total-signature work; sorting U unique masses costs O(U log U). Consensus compatibility/reconstruction can take quadratic feature comparisons. Empirical diagnostics reuse cached mass prefixes in O(log U) time; MAP reuses its cached winner.

```c
crpx_status crpx_tree_summary_new (const crpx_tree_space *space, const double *likelihoods, crpx_tree_summary **out);
```
### crpx_tree_summary_orient
Clone with a common computational root on the edge of alphabetical taxon zero for unrooted models. The returned clone is marked rooted to permit explicitly requested rooted kernels. This is a representation convention, not an inferred biological rooting. Rooted models retain their input root. The input is never changed.

```c
crpx_status crpx_tree_summary_orient (const crpx_tree_summary *model, const crpx_tree *tree, crpx_tree **out);
```
### crpx_tree_summary_quartet_search
Bounded quartet NNI counterpart. max_moves=0 searches until a local optimum; otherwise local_optimum=false means that the accepted-move budget ended before optimality was checked. A local optimum never certifies a globally optimal quartet tree.

```c
crpx_status crpx_tree_summary_quartet_search (const crpx_tree_summary *model, size_t max_moves, bool *local_optimum,
                                              crpx_tree **out, double *score);
```
### crpx_tree_summary_taxa
```c
size_t crpx_tree_summary_taxa (const crpx_tree_summary *model);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_TREE_SUMMARY_H
#define CURUPIXA_TREE_SUMMARY_H
#include "newick_space.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_tree_summary crpx_tree_summary;
typedef enum {
  CRPX_SUMMARY_MAJORITY,
  CRPX_SUMMARY_EXTENDED,
  CRPX_SUMMARY_MCC,
  CRPX_SUMMARY_HIPSTR,
  CRPX_SUMMARY_MRHIPSTR,
  CRPX_SUMMARY_QUARTET,
  CRPX_SUMMARY_QUARTET_OBSERVED,
  CRPX_SUMMARY_MAP
} crpx_tree_summary_method;
typedef struct {
  size_t entries, unique_topologies, credible_entries;
  double total_weight, leading_mass, entropy, effective_topologies, retained_mass;
} crpx_tree_summary_diagnostics;
/*! Prepare an immutable owned snapshot. Taxon labels must be nonempty, unique and identical across entries; correspondence is alphabetical.
   likelihoods=NULL assigns factor one; otherwise factors must be finite and nonnegative and multiply integer multiplicities. At least one
   effective weight must be positive. A posterior sample ordinarily needs no further likelihood weighting. No input pointer is retained.
   Preparation uses packed uint64_t masks and open-addressed hash tables for clades and divisions. Expected preparation cost is proportional
   to the total node-mask words, plus sorting masks and per-entry feature signatures. Complete-signature checked topology hashing aggregates
   duplicate masses in expected total-signature work; sorting U unique masses costs O(U log U). Consensus compatibility/reconstruction can
   take quadratic feature comparisons. Empirical diagnostics reuse cached mass prefixes in O(log U) time; MAP reuses its cached winner. */
crpx_status crpx_tree_summary_new (const crpx_tree_space *space, const double *likelihoods, crpx_tree_summary **out);
void crpx_tree_summary_free (crpx_tree_summary *model);
/*! Clone with a common computational root on the edge of alphabetical taxon zero for unrooted models. The returned clone is marked rooted to
   permit explicitly requested rooted kernels. This is a representation convention, not an inferred biological rooting. Rooted models retain
   their input root. The input is never changed. */
crpx_status crpx_tree_summary_orient (const crpx_tree_summary *model, const crpx_tree *tree, crpx_tree **out);
bool crpx_tree_summary_is_rooted (const crpx_tree_summary *model);
size_t crpx_tree_summary_taxa (const crpx_tree_summary *model);
size_t crpx_tree_summary_entries (const crpx_tree_summary *model);
/*! Borrowed owned-snapshot entry and its effective multiplicity*likelihood weight. Views survive until model free. */
const crpx_tree *crpx_tree_summary_entry (const crpx_tree_summary *model, size_t index);
double crpx_tree_summary_entry_weight (const crpx_tree_summary *model, size_t index);
const char *crpx_tree_summary_label (const crpx_tree_summary *model, size_t taxon);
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
crpx_status crpx_tree_summary_from_features (const crpx_tree_summary *model, const size_t *features, size_t count,
                                             crpx_tree **out);
/*! MAJORITY uses support>0.5; EXTENDED greedily adds compatible positive-support features in decreasing support order with lexical ties.
   Their score is summed retained feature support. MCC returns the observed topology with largest summed log feature support; unrooted MCC
   is maximum bipartition credibility. HIPSTR is exact over the observed directional-division graph, not all possible trees. MRHIPSTR first
   maximises the number of majority features, then log credibility. Binary divisions are required for these reconstructions; unsupported
   unresolved components return UNSUPPORTED. Their score is log credibility. QUARTET_OBSERVED selects the observed candidate with maximum
   weighted resolved-quartet agreement. QUARTET starts there and applies steepest-improvement binary NNI until a local optimum; its score is
   expected resolved agreement, not a global-optimality certificate. Reconstructed QUARTET trees are always logically unrooted because the
   objective supplies no root constraint; an INFO diagnostic reports this for rooted inputs. QUARTET_OBSERVED preserves the sampled root.
   Quartet reconstruction requires binary observations and can be expensive: each candidate enumerates all taxa-choose-four quartets. These
   objectives differ and scores must not be compared across methods. MAP aggregates duplicate topology weights and returns the highest mass
   observed topology, with its probability mass as score. Stable label/mask ordering resolves ties. Output owns a tree. */
crpx_status crpx_tree_summary_estimate (const crpx_tree_summary *model, crpx_tree_summary_method method,
                                        crpx_tree **out, double *score);
/*! Bounded quartet NNI counterpart. max_moves=0 searches until a local optimum; otherwise local_optimum=false means that the accepted-move
   budget ended before optimality was checked. A local optimum never certifies a globally optimal quartet tree. */
crpx_status crpx_tree_summary_quartet_search (const crpx_tree_summary *model, size_t max_moves, bool *local_optimum,
                                              crpx_tree **out, double *score);
/*! Aggregate duplicate topology masses, entropy in nats, effective topology count exp(entropy), and the smallest observed credible set
   reaching mass in (0,1]. Boundary ties use entry order; retained_mass reports the resulting actual coverage. Hash grouping, entropy and
   sorted cumulative masses are prepared once; each diagnostic request uses a binary search without allocating. Mass=1 includes all
   positive-weight topology groups even when a tiny normalised mass underflows. This is empirical topology diversity, not an MCMC effective
   sample size or a universal decision that one summary is adequate. */
crpx_status crpx_tree_summary_diagnose (const crpx_tree_summary *model, double mass,
                                        crpx_tree_summary_diagnostics *out);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
