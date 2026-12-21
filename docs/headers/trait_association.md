# `<curupixa/trait_association.h>`
Reusable binary-trait pairing and phylogenetic signal calculations.

Include `<curupixa/trait_association.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/trait_association.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_association_workspace_free()`](#crpx_association_workspace_free), [`crpx_association_workspace_new()`](#crpx_association_workspace_new), [`crpx_trait_binary_dispersion()`](#crpx_trait_binary_dispersion), [`crpx_trait_contrasting_pairs()`](#crpx_trait_contrasting_pairs), [`crpx_trait_d_statistic()`](#crpx_trait_d_statistic).
### crpx_association_workspace_free
```c
void crpx_association_workspace_free (crpx_association_workspace *workspace);
```
### crpx_association_workspace_new
```c
crpx_status crpx_association_workspace_new (crpx_association_workspace **out);
```
### crpx_trait_binary_dispersion
Raw sum of absolute child-to-parent changes using inverse adjusted-branch-length nodal means, as in caper phylo.d. Requires complete binary observations and strictly positive lengths. Reuses the Brownian Gaussian-message primitive. This raw dispersion is NOT normalised D.

```c
crpx_status crpx_trait_binary_dispersion (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const uint8_t *values, crpx_association_workspace *workspace, double *score);
```
### crpx_trait_contrasting_pairs
Maximise edge-disjoint tip pairs differing in both binary characters; report support extremes among ALL maximum pairings. 00/11 supports positive association, 01/10 opposes it. Strictly binary rooted tree; branch lengths ignored. tips lists every tree leaf exactly once; values are 0/1, UINT8_MAX excludes a tip. O(nodes) time and retained worker memory; no permutations or multiple-testing policy.

```c
crpx_status crpx_trait_contrasting_pairs (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const uint8_t *first, const uint8_t *second,
                                          crpx_association_workspace *workspace, crpx_pairing_result *result);
```
### crpx_trait_d_statistic
D=(observed-brownian_mean)/(random_mean-brownian_mean). Reference means are explicit: a downstream program can obtain them by repeated calls above with shuffled tips and Brownian-threshold simulations. No permutation is mandatory inside the score function, but reference calibration is necessary to call it D.

```c
crpx_status crpx_trait_d_statistic (double observed, double brownian_mean, double random_mean, double *value);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_TRAIT_ASSOCIATION_H
#define CURUPIXA_TRAIT_ASSOCIATION_H
#include "tree.h"
/* Contrasting edge-disjoint pairs are root independent. Binary nodal dispersion requires a logically rooted tree because its sequence of mergers affects the result. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_association_workspace crpx_association_workspace;
typedef struct {
  size_t pairs, supporting_minimum, supporting_maximum, observed_tips;
} crpx_pairing_result;
crpx_status crpx_association_workspace_new (crpx_association_workspace **out);
void crpx_association_workspace_free (crpx_association_workspace *workspace);
/* Maximise edge-disjoint tip pairs differing in both binary characters; report support extremes among ALL maximum pairings. 00/11 supports
   positive association, 01/10 opposes it. Strictly binary rooted tree; branch lengths ignored. tips lists every tree leaf exactly once;
   values are 0/1, UINT8_MAX excludes a tip. O(nodes) time and retained worker memory; no permutations or multiple-testing policy. */
crpx_status crpx_trait_contrasting_pairs (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const uint8_t *first, const uint8_t *second,
                                          crpx_association_workspace *workspace, crpx_pairing_result *result);
/* Raw sum of absolute child-to-parent changes using inverse adjusted-branch-length nodal means, as in caper phylo.d. Requires complete
   binary observations and strictly positive lengths. Reuses the Brownian Gaussian-message primitive. This raw dispersion is NOT normalised
   D. */
crpx_status crpx_trait_binary_dispersion (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const uint8_t *values, crpx_association_workspace *workspace, double *score);
/* D=(observed-brownian_mean)/(random_mean-brownian_mean). Reference means are explicit: a downstream program can obtain them by repeated
   calls above with shuffled tips and Brownian-threshold simulations. No permutation is mandatory inside the score function, but reference
   calibration is necessary to call it D. */
crpx_status crpx_trait_d_statistic (double observed, double brownian_mean, double random_mean, double *value);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
