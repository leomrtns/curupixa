# `<curupixa/amalgamation.h>`
Build a conditional-clade distribution from sampled trees; evaluate and sample amalgamated gene trees.

Include `<curupixa/amalgamation.h>` and link `curupixa::inference`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/amalgamation.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree summary methods](../tree-summary-methods.md), [tree sampling](../tree-sampling.md), [comparison and inference](../comparison-and-inference.md), [molecular clocks](../molecular-clocks.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`sampling.h`](sampling.md) | Included automatically. |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_amalgamation_clade_weight()`](#crpx_amalgamation_clade_weight), [`crpx_amalgamation_clade_words()`](#crpx_amalgamation_clade_words), [`crpx_amalgamation_clades()`](#crpx_amalgamation_clades), [`crpx_amalgamation_free()`](#crpx_amalgamation_free), [`crpx_amalgamation_log_probability()`](#crpx_amalgamation_log_probability), [`crpx_amalgamation_new()`](#crpx_amalgamation_new), [`crpx_amalgamation_new_weighted()`](#crpx_amalgamation_new_weighted), [`crpx_amalgamation_sample()`](#crpx_amalgamation_sample), [`crpx_amalgamation_samples()`](#crpx_amalgamation_samples), [`crpx_amalgamation_split()`](#crpx_amalgamation_split), [`crpx_amalgamation_split_count()`](#crpx_amalgamation_split_count), [`crpx_amalgamation_taxa()`](#crpx_amalgamation_taxa), [`crpx_amalgamation_total_weight()`](#crpx_amalgamation_total_weight), [`crpx_amalgamation_workspace_clear()`](#crpx_amalgamation_workspace_clear), [`crpx_amalgamation_workspace_free()`](#crpx_amalgamation_workspace_free), [`crpx_amalgamation_workspace_new()`](#crpx_amalgamation_workspace_new).
### crpx_amalgamation_clade_weight
```c
double crpx_amalgamation_clade_weight (const crpx_amalgamation *model, size_t clade);
```
### crpx_amalgamation_clade_words
```c
const uint64_t *crpx_amalgamation_clade_words (const crpx_amalgamation *model, size_t clade, size_t *words);
```
### crpx_amalgamation_clades
```c
size_t crpx_amalgamation_clades (const crpx_amalgamation *model);
```
### crpx_amalgamation_free
```c
void crpx_amalgamation_free (crpx_amalgamation *model);
```
### crpx_amalgamation_log_probability
Product of conditional split probabilities, returned in log space. Unsupported clades or splits give OK and -INFINITY. Branch lengths are ignored. Binary topology is required; outputs stay unchanged on error. Clade lookup uses open-addressed hashing with full-mask collision checks, taking expected O(nodes * ceil(taxa/64)) work plus split-list lookup. Masks use O(nodes * ceil(taxa/64)) worker storage.

```c
crpx_status crpx_amalgamation_log_probability (const crpx_amalgamation *model, const crpx_tree *tree,
                                               const crpx_node_id *tips, crpx_amalgamation_workspace *workspace,
                                               double *log_probability);
```
### crpx_amalgamation_new
Empirical conditional clade distribution (CCD): each observed binary split receives its weighted count divided by the count of its parent clade. All trees must be rooted, strictly binary and contain exactly the same taxa. tip_nodes[tree][taxon] supplies their explicit correspondence; labels in input trees are ignored. labels supplies unique nonempty names for generated tips. Names may identify gene copies; species correspondence remains external. weights=NULL gives each sampled tree weight one. Weights must be positive. The result owns all counts, splits and labels, and retains no input pointers. This models a distribution on amalgamated trees, not a DTL likelihood.

```c
crpx_status crpx_amalgamation_new (const crpx_tree *const *trees, const crpx_node_id *const *tip_nodes,
                                   size_t tree_count, size_t taxa, const char *const *labels, const uint64_t *weights,
                                   crpx_amalgamation **out);
```
### crpx_amalgamation_new_weighted
Real-weight version of the empirical CCP model. Zero-weight entries are ignored; other weights must be finite and nonnegative, with positive total. Integer sample counts are unavailable (samples() returns zero); total_weight() returns the supplied mass. Counts accumulate in long double; the precision of probabilities remains bounded by the platform floating-point representation.

```c
crpx_status crpx_amalgamation_new_weighted (const crpx_tree *const *trees, const crpx_node_id *const *tip_nodes,
                                            size_t tree_count, size_t taxa, const char *const *labels,
                                            const double *weights, crpx_amalgamation **out);
```
### crpx_amalgamation_sample
Assemble a new tree from conditional splits, possibly absent from the original sample. Callback returns an independent uniform variate in [0,1), using only caller-owned state. Output has labels and no branch lengths. No global RNG, worker threads or retained mutable model state. The same CCD factors are used by probability evaluation and sampling. log_probability may be NULL.

```c
crpx_status crpx_amalgamation_sample (const crpx_amalgamation *model, crpx_amalgamation_uniform uniform, void *state,
                                      crpx_tree **out, double *log_probability);
```
### crpx_amalgamation_samples
```c
uint64_t crpx_amalgamation_samples (const crpx_amalgamation *model);
```
### crpx_amalgamation_split
```c
crpx_status crpx_amalgamation_split (const crpx_amalgamation *model, size_t clade, size_t split, size_t *left,
                                     size_t *right, double *probability);
```
### crpx_amalgamation_split_count
```c
size_t crpx_amalgamation_split_count (const crpx_amalgamation *model, size_t clade);
```
### crpx_amalgamation_taxa
```c
size_t crpx_amalgamation_taxa (const crpx_amalgamation *model);
```
### crpx_amalgamation_total_weight
Public read-only access to the fitted model. Taxon bit positions follow the constructor's labels. Borrowed words remain valid until model destruction. A tip clade has no splits. Invalid indices report an error and yield NULL, NAN or zero as appropriate.

```c
double crpx_amalgamation_total_weight (const crpx_amalgamation *model);
```
### crpx_amalgamation_workspace_clear
```c
void crpx_amalgamation_workspace_clear (crpx_amalgamation_workspace *workspace);
```
### crpx_amalgamation_workspace_free
```c
void crpx_amalgamation_workspace_free (crpx_amalgamation_workspace *workspace);
```
### crpx_amalgamation_workspace_new
One mutable workspace per concurrent evaluator. Capacity is retained; the tree is not retained. Immutable models can be shared between workers.

```c
crpx_status crpx_amalgamation_workspace_new (crpx_amalgamation_workspace **out);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_AMALGAMATION_H
#define CURUPIXA_AMALGAMATION_H
#include "tree.h"
#include "sampling.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_amalgamation crpx_amalgamation;
typedef struct crpx_amalgamation_workspace crpx_amalgamation_workspace;
typedef crpx_uniform_function crpx_amalgamation_uniform;
/* Empirical conditional clade distribution (CCD): each observed binary split receives its weighted count divided by the count of its parent
   clade. All trees must be rooted, strictly binary and contain exactly the same taxa. tip_nodes[tree][taxon] supplies their explicit
   correspondence; labels in input trees are ignored. labels supplies unique nonempty names for generated tips. Names may identify gene
   copies; species correspondence remains external. weights=NULL gives each sampled tree weight one. Weights must be positive. The result
   owns all counts, splits and labels, and retains no input pointers. This models a distribution on amalgamated trees, not a DTL likelihood. */
crpx_status crpx_amalgamation_new (const crpx_tree *const *trees, const crpx_node_id *const *tip_nodes,
                                   size_t tree_count, size_t taxa, const char *const *labels, const uint64_t *weights,
                                   crpx_amalgamation **out);
/*! Real-weight version of the empirical CCP model. Zero-weight entries are ignored; other weights must be finite and nonnegative, with
   positive total. Integer sample counts are unavailable (samples() returns zero); total_weight() returns the supplied mass. Counts
   accumulate in long double; the precision of probabilities remains bounded by the platform floating-point representation. */
crpx_status crpx_amalgamation_new_weighted (const crpx_tree *const *trees, const crpx_node_id *const *tip_nodes,
                                            size_t tree_count, size_t taxa, const char *const *labels,
                                            const double *weights, crpx_amalgamation **out);
/*! Public read-only access to the fitted model. Taxon bit positions follow the constructor's labels. Borrowed words remain valid until model
   destruction. A tip clade has no splits. Invalid indices report an error and yield NULL, NAN or zero as appropriate. */
double crpx_amalgamation_total_weight (const crpx_amalgamation *model);
const uint64_t *crpx_amalgamation_clade_words (const crpx_amalgamation *model, size_t clade, size_t *words);
double crpx_amalgamation_clade_weight (const crpx_amalgamation *model, size_t clade);
size_t crpx_amalgamation_split_count (const crpx_amalgamation *model, size_t clade);
crpx_status crpx_amalgamation_split (const crpx_amalgamation *model, size_t clade, size_t split, size_t *left,
                                     size_t *right, double *probability);
void crpx_amalgamation_free (crpx_amalgamation *model);
size_t crpx_amalgamation_taxa (const crpx_amalgamation *model);
size_t crpx_amalgamation_clades (const crpx_amalgamation *model);
uint64_t crpx_amalgamation_samples (const crpx_amalgamation *model);
/* One mutable workspace per concurrent evaluator. Capacity is retained; the tree is not retained. Immutable models can be shared between
   workers. */
crpx_status crpx_amalgamation_workspace_new (crpx_amalgamation_workspace **out);
void crpx_amalgamation_workspace_free (crpx_amalgamation_workspace *workspace);
void crpx_amalgamation_workspace_clear (crpx_amalgamation_workspace *workspace);
/* Product of conditional split probabilities, returned in log space. Unsupported clades or splits give OK and -INFINITY. Branch lengths are
   ignored. Binary topology is required; outputs stay unchanged on error. Clade lookup uses open-addressed hashing with full-mask collision
   checks, taking expected O(nodes * ceil(taxa/64)) work plus split-list lookup. Masks use O(nodes * ceil(taxa/64)) worker storage. */
crpx_status crpx_amalgamation_log_probability (const crpx_amalgamation *model, const crpx_tree *tree,
                                               const crpx_node_id *tips, crpx_amalgamation_workspace *workspace,
                                               double *log_probability);
/* Assemble a new tree from conditional splits, possibly absent from the original sample. Callback returns an independent uniform variate in
   [0,1), using only caller-owned state. Output has labels and no branch lengths. No global RNG, worker threads or retained mutable model
   state. The same CCD factors are used by probability evaluation and sampling. log_probability may be NULL. */
crpx_status crpx_amalgamation_sample (const crpx_amalgamation *model, crpx_amalgamation_uniform uniform, void *state,
                                      crpx_tree **out, double *log_probability);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
