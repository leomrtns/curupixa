# `<curupixa/tree_prior.h>`
Sample and evaluate tree priors with explicit conditioning and random state.

Include `<curupixa/tree_prior.h>` and link `curupixa::inference`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree sampling](../tree-sampling.md), [comparison and inference](../comparison-and-inference.md), [molecular clocks](../molecular-clocks.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`sampling.h`](sampling.md) | Included automatically. |
## Public functions
[`crpx_tree_prior_log_density()`](#crpx_tree_prior_log_density), [`crpx_tree_prior_sample()`](#crpx_tree_prior_sample), [`crpx_tree_prior_sample_split()`](#crpx_tree_prior_sample_split), [`crpx_tree_prior_split_log_probability()`](#crpx_tree_prior_split_log_probability), [`crpx_tree_resolution_log_density()`](#crpx_tree_resolution_log_density), [`crpx_tree_resolution_sample()`](#crpx_tree_resolution_sample).
### crpx_tree_prior_log_density
Density of labelled, non-plane trees with respect to ordered branching ages; child order contributes no factor. Inputs for dated priors must be ultrametric, have positive edges and contemporary tips. Uniform ignores lengths. No fitting of parameters is performed. Outputs stay unchanged on failure.

```c
crpx_status crpx_tree_prior_log_density (const crpx_tree_prior *prior, const crpx_tree *tree, double *value);
```
### crpx_tree_prior_sample
Uniform means labelled rooted binary topologies (PDA), without lengths. Yule/BD condition on n contemporary tips and fixed origin_age, with complete sampling. birth_rate>0, death_rate>=0; subcritical and critical BD are supported. They return the reconstructed extant tree, excluding extinct lineages and root stem. Coalescent uses constant pairwise waiting-time scale (e.g. 2Ne for diploids). All outputs are rooted binary; labels are copied. Independent calls share no state.

```c
crpx_status crpx_tree_prior_sample (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                    crpx_uniform_function uniform, void *state, crpx_tree **out);
```
### crpx_tree_prior_sample_split
Condition on a specified root bipartition: side[i] assigns input tip i to either side; both must be nonempty. Uniform uses independent PDA resolutions on the two sides. Dated priors condition their ranked topology on the split while retaining their original branching-time distribution. No rejection sampling of rare splits is used.

```c
crpx_status crpx_tree_prior_sample_split (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                          const bool *side, crpx_uniform_function uniform, void *state,
                                          crpx_tree **out);
```
### crpx_tree_prior_split_log_probability
Probability of one particular unordered root split, whose first side contains first_side tips.

```c
crpx_status crpx_tree_prior_split_log_probability (const crpx_tree_prior *prior, size_t leaves, size_t first_side,
                                                   double *out);
```
### crpx_tree_resolution_log_density
```c
crpx_status crpx_tree_resolution_log_density (const crpx_tree *constraint, const crpx_node_id *constraint_tips,
                                              const crpx_tree *candidate, const crpx_node_id *candidate_tips,
                                              size_t taxa, double *value);
```
### crpx_tree_resolution_sample
Uniform labelled binary resolutions conditional on supplied clades. Existing lengths/labels are retained; new edges have length zero. Unary constraints are rejected by this inference interface (the lower constructor can preserve them). The density is a topology probability, not a density for new branch lengths.

```c
crpx_status crpx_tree_resolution_sample (const crpx_tree *constraint, crpx_uniform_function uniform, void *state,
                                         crpx_tree **out);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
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
  CRPX_TREE_PRIOR_COALESCENT
} crpx_tree_prior_kind;
typedef struct {
  crpx_tree_prior_kind kind;
  double birth_rate, death_rate, origin_age, coalescent_scale;
} crpx_tree_prior;
/* Uniform means labelled rooted binary topologies (PDA), without lengths. Yule/BD condition on n contemporary tips and fixed origin_age,
   with complete sampling. birth_rate>0, death_rate>=0; subcritical and critical BD are supported. They return the reconstructed extant
   tree, excluding extinct lineages and root stem. Coalescent uses constant pairwise waiting-time scale (e.g. 2Ne for diploids). All outputs
   are rooted binary; labels are copied. Independent calls share no state. */
crpx_status crpx_tree_prior_sample (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                    crpx_uniform_function uniform, void *state, crpx_tree **out);
/* Condition on a specified root bipartition: side[i] assigns input tip i to either side; both must be nonempty. Uniform uses independent
   PDA resolutions on the two sides. Dated priors condition their ranked topology on the split while retaining their original branching-time
   distribution. No rejection sampling of rare splits is used. */
crpx_status crpx_tree_prior_sample_split (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                          const bool *side, crpx_uniform_function uniform, void *state,
                                          crpx_tree **out);
/* Probability of one particular unordered root split, whose first side contains first_side tips. */
crpx_status crpx_tree_prior_split_log_probability (const crpx_tree_prior *prior, size_t leaves, size_t first_side,
                                                   double *out);
/* Density of labelled, non-plane trees with respect to ordered branching ages; child order contributes no factor. Inputs for dated priors
   must be ultrametric, have positive edges and contemporary tips. Uniform ignores lengths. No fitting of parameters is performed. Outputs
   stay unchanged on failure. */
crpx_status crpx_tree_prior_log_density (const crpx_tree_prior *prior, const crpx_tree *tree, double *value);
/* Uniform labelled binary resolutions conditional on supplied clades. Existing lengths/labels are retained; new edges have length zero.
   Unary constraints are rejected by this inference interface (the lower constructor can preserve them). The density is a topology
   probability, not a density for new branch lengths. */
crpx_status crpx_tree_resolution_sample (const crpx_tree *constraint, crpx_uniform_function uniform, void *state,
                                         crpx_tree **out);
crpx_status crpx_tree_resolution_log_density (const crpx_tree *constraint, const crpx_node_id *constraint_tips,
                                              const crpx_tree *candidate, const crpx_node_id *candidate_tips,
                                              size_t taxa, double *value);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
