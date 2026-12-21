# `<curupixa/character_analysis.h>`
Calculate likelihood or Sankoff parsimony from the same discrete-character observations.

Include `<curupixa/character_analysis.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`character_data.h`](character_data.md) | Included automatically. |
| [`likelihood.h`](likelihood.md) | Included automatically. |
## Public functions
[`crpx_character_analysis_free()`](#crpx_character_analysis_free), [`crpx_character_analysis_likelihood()`](#crpx_character_analysis_likelihood), [`crpx_character_analysis_likelihood_workspace()`](#crpx_character_analysis_likelihood_workspace), [`crpx_character_analysis_new()`](#crpx_character_analysis_new), [`crpx_character_analysis_parsimony()`](#crpx_character_analysis_parsimony), [`crpx_character_analysis_pattern_log_likelihoods()`](#crpx_character_analysis_pattern_log_likelihoods), [`crpx_character_analysis_pattern_scores()`](#crpx_character_analysis_pattern_scores).
### crpx_character_analysis_free
```c
void crpx_character_analysis_free (crpx_character_analysis *analysis);
```
### crpx_character_analysis_likelihood
```c
crpx_status crpx_character_analysis_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                                const crpx_substitution_model *model,
                                                const crpx_likelihood_options *options,
                                                crpx_character_analysis *analysis, double *log_likelihood);
```
### crpx_character_analysis_likelihood_workspace
Borrowed workspace for likelihood partial-vector access; never free it.

```c
crpx_likelihood_workspace *crpx_character_analysis_likelihood_workspace (crpx_character_analysis *analysis);
```
### crpx_character_analysis_new
A worker-owned reusable workspace gives likelihood and parsimony the same tree/data mapping, pattern weights and error convention. No tree, data or model ownership is transferred; the objects need remain alive only during a call. Separate workers may share immutable data/models and a read-only tree.

```c
crpx_status crpx_character_analysis_new (crpx_character_analysis **out);
```
### crpx_character_analysis_parsimony
Hard-polytomy Sankoff parsimony for any state count. NULL costs with count=0 means unordered unit change cost, evaluated in O(nodes*states*patterns). Otherwise costs[parent_state*states+child_state] has states² finite nonnegative entries and zero diagonal; asymmetric costs are permitted and rooting matters. This general case costs O(edges*states²*patterns). Positive tip likelihood entries define allowed states; their relative magnitudes do not change costs. Returns checked weighted total only on success. Unit scores are represented exactly up to 2^53; larger totals return OVERFLOW. A failed call clears the pattern-score view. Workspace storage is O(nodes*states + patterns + taxa).

```c
crpx_status crpx_character_analysis_parsimony (const crpx_tree *tree, const crpx_character_data *data,
                                               const double *costs, size_t cost_count,
                                               crpx_character_analysis *analysis, double *score);
```
### crpx_character_analysis_pattern_log_likelihoods
```c
const double *crpx_character_analysis_pattern_log_likelihoods (const crpx_character_analysis *analysis, size_t *count);
```
### crpx_character_analysis_pattern_scores
```c
const double *crpx_character_analysis_pattern_scores (const crpx_character_analysis *analysis, size_t *count);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_CHARACTER_ANALYSIS_H
#define CURUPIXA_CHARACTER_ANALYSIS_H
#include "character_data.h"
#include "likelihood.h"
/* Unordered parsimony is root invariant. Custom costs on an unrooted tree must satisfy symmetry and the triangle inequality; otherwise UNSUPPORTED is returned rather than using the storage orientation as biology. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_character_analysis crpx_character_analysis;
/* A worker-owned reusable workspace gives likelihood and parsimony the same tree/data mapping, pattern weights and error convention. No
   tree, data or model ownership is transferred; the objects need remain alive only during a call. Separate workers may share immutable
   data/models and a read-only tree. */
crpx_status crpx_character_analysis_new (crpx_character_analysis **out);
void crpx_character_analysis_free (crpx_character_analysis *analysis);
crpx_status crpx_character_analysis_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                                const crpx_substitution_model *model,
                                                const crpx_likelihood_options *options,
                                                crpx_character_analysis *analysis, double *log_likelihood);
/* Hard-polytomy Sankoff parsimony for any state count. NULL costs with count=0 means unordered unit change cost, evaluated in
   O(nodes*states*patterns). Otherwise costs[parent_state*states+child_state] has states² finite nonnegative entries and zero diagonal;
   asymmetric costs are permitted and rooting matters. This general case costs O(edges*states²*patterns). Positive tip likelihood entries
   define allowed states; their relative magnitudes do not change costs. Returns checked weighted total only on success. Unit scores are
   represented exactly up to 2^53; larger totals return OVERFLOW. A failed call clears the pattern-score view. Workspace storage is
   O(nodes*states + patterns
   + taxa). */
crpx_status crpx_character_analysis_parsimony (const crpx_tree *tree, const crpx_character_data *data,
                                               const double *costs, size_t cost_count,
                                               crpx_character_analysis *analysis, double *score);
const double *crpx_character_analysis_pattern_scores (const crpx_character_analysis *analysis, size_t *count);
const double *crpx_character_analysis_pattern_log_likelihoods (const crpx_character_analysis *analysis, size_t *count);
/* Borrowed workspace for likelihood partial-vector access; never free it. */
crpx_likelihood_workspace *crpx_character_analysis_likelihood_workspace (crpx_character_analysis *analysis);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
