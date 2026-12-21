# `<curupixa/continuous_traits.h>`
Fit Brownian trait models, reconstruct ancestral traits and calculate independent contrasts.

Include `<curupixa/continuous_traits.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/continuous_traits.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_brownian_fit()`](#crpx_brownian_fit), [`crpx_brownian_options_init()`](#crpx_brownian_options_init), [`crpx_brownian_result_free()`](#crpx_brownian_result_free), [`crpx_brownian_result_log_likelihood()`](#crpx_brownian_result_log_likelihood), [`crpx_brownian_result_means()`](#crpx_brownian_result_means), [`crpx_brownian_result_nodes()`](#crpx_brownian_result_nodes), [`crpx_brownian_result_root_mean()`](#crpx_brownian_result_root_mean), [`crpx_brownian_result_sigma2()`](#crpx_brownian_result_sigma2), [`crpx_brownian_result_tips()`](#crpx_brownian_result_tips), [`crpx_brownian_result_variances()`](#crpx_brownian_result_variances), [`crpx_pic_calculate()`](#crpx_pic_calculate), [`crpx_pic_result_contrasts()`](#crpx_pic_result_contrasts), [`crpx_pic_result_count()`](#crpx_pic_result_count), [`crpx_pic_result_free()`](#crpx_pic_result_free), [`crpx_pic_result_nodes()`](#crpx_pic_result_nodes), [`crpx_pic_result_variances()`](#crpx_pic_result_variances).
### crpx_brownian_fit
Explicit tip_nodes[i] -> values[i] mapping. Every tree leaf must occur exactly once; names and internal labels are irrelevant. Missing/nonfinite observations are rejected. Both routines require >=2 tips and complete finite positive non-root edge lengths; the root stem is ignored. Inputs are only borrowed for the duration of the call. Results own their arrays, use original node IDs, and remain valid after destroying the tree. No tree is changed or cached. Construction failures set *out=NULL; independent calls are reentrant. Both algorithms use O(nodes) time and memory, with no dense tip covariance.

```c
crpx_status crpx_brownian_fit (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values, size_t count,
                               const crpx_brownian_options *options, crpx_brownian_result **out);
```
### crpx_brownian_options_init
Default fits the root mean and diffusion variance without allocating ancestral arrays or performing the outside- subtree pass. Reconstruction is opt-in.

```c
void crpx_brownian_options_init (crpx_brownian_options *options);
```
### crpx_brownian_result_free
Brownian ML: root mean fitted freely, sigma2 = residual quadratic form / tips. Constant data have a boundary estimate and return INVALID_ARGUMENT. Optional ancestral marginals use a flat prior on the root state and plug-in sigma2: the root state is integrated rather than fixed at root_mean. Diffusion rate and tree uncertainty are excluded. Polytomies and unary nodes are supported. sigma2 has trait^2 / branch-length units; variances have trait^2 units. The likelihood is the Gaussian density of observed tips at fitted parameters.

```c
void crpx_brownian_result_free (crpx_brownian_result *result);
```
### crpx_brownian_result_log_likelihood
```c
double crpx_brownian_result_log_likelihood (const crpx_brownian_result *result);
```
### crpx_brownian_result_means
Borrowed arrays indexed by node ID, valid until result_free; absent in score- only mode (NULL and count=0). NULL scalar results return NAN.

```c
const double *crpx_brownian_result_means (const crpx_brownian_result *result, size_t *count);
```
### crpx_brownian_result_nodes
```c
size_t crpx_brownian_result_nodes (const crpx_brownian_result *result);
```
### crpx_brownian_result_root_mean
```c
double crpx_brownian_result_root_mean (const crpx_brownian_result *result);
```
### crpx_brownian_result_sigma2
```c
double crpx_brownian_result_sigma2 (const crpx_brownian_result *result);
```
### crpx_brownian_result_tips
```c
size_t crpx_brownian_result_tips (const crpx_brownian_result *result);
```
### crpx_brownian_result_variances
```c
const double *crpx_brownian_result_variances (const crpx_brownian_result *result, size_t *count);
```
### crpx_pic_calculate
Standardised phylogenetically independent contrasts on a strictly binary rooted tree. Contrast sign follows first- child minus second-child order. Contrasts use trait / sqrt(branch-length) units. Returned variance is the pre- standardisation evolutionary variance (adjusted branch-length units). A nonbinary tree returns UNSUPPORTED; constant observations are permitted.

```c
crpx_status crpx_pic_calculate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values,
                                size_t count, crpx_pic_result **out);
```
### crpx_pic_result_contrasts
```c
const double *crpx_pic_result_contrasts (const crpx_pic_result *result);
```
### crpx_pic_result_count
```c
size_t crpx_pic_result_count (const crpx_pic_result *result);
```
### crpx_pic_result_free
```c
void crpx_pic_result_free (crpx_pic_result *result);
```
### crpx_pic_result_nodes
Parallel arrays in postorder contrast order; all views last until free.

```c
const crpx_node_id *crpx_pic_result_nodes (const crpx_pic_result *result);
```
### crpx_pic_result_variances
```c
const double *crpx_pic_result_variances (const crpx_pic_result *result);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_CONTINUOUS_TRAITS_H
#define CURUPIXA_CONTINUOUS_TRAITS_H
#include "tree.h"
/* These root-mean/PIC interfaces require crpx_tree_is_rooted(tree). Unrooted trees return UNSUPPORTED; choose and report a biological rooting before fitting. Stationary root-independent OU covariance is available through phylogenetic_regression.h. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_brownian_result crpx_brownian_result;
typedef struct crpx_pic_result crpx_pic_result;
typedef struct {
  bool reconstruct;
} crpx_brownian_options;
/* Default fits the root mean and diffusion variance without allocating ancestral arrays or performing the outside- subtree pass.
   Reconstruction is opt-in. */
void crpx_brownian_options_init (crpx_brownian_options *options);
/* Explicit tip_nodes[i] -> values[i] mapping. Every tree leaf must occur exactly once; names and internal labels are irrelevant.
   Missing/nonfinite observations are rejected. Both routines require >=2 tips and complete finite positive non-root edge lengths; the root
   stem is ignored. Inputs are only borrowed for the duration of the call. Results own their arrays, use original node IDs, and remain valid
   after destroying the tree. No tree is changed or cached. Construction failures set *out=NULL; independent calls are reentrant. Both
   algorithms use O(nodes) time and memory, with no dense tip covariance. */
crpx_status crpx_brownian_fit (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values, size_t count,
                               const crpx_brownian_options *options, crpx_brownian_result **out);
/* Brownian ML: root mean fitted freely, sigma2 = residual quadratic form / tips. Constant data have a boundary estimate and return
   INVALID_ARGUMENT. Optional ancestral marginals use a flat prior on the root state and plug-in sigma2: the root state is integrated rather
   than fixed at root_mean. Diffusion rate and tree uncertainty are excluded. Polytomies and unary nodes are supported. sigma2 has trait^2 /
   branch-length units; variances have trait^2 units. The likelihood is the Gaussian density of observed tips at fitted parameters. */
void crpx_brownian_result_free (crpx_brownian_result *result);
size_t crpx_brownian_result_nodes (const crpx_brownian_result *result);
size_t crpx_brownian_result_tips (const crpx_brownian_result *result);
double crpx_brownian_result_root_mean (const crpx_brownian_result *result);
double crpx_brownian_result_sigma2 (const crpx_brownian_result *result);
double crpx_brownian_result_log_likelihood (const crpx_brownian_result *result);
/* Borrowed arrays indexed by node ID, valid until result_free; absent in score- only mode (NULL and count=0). NULL scalar results return
   NAN. */
const double *crpx_brownian_result_means (const crpx_brownian_result *result, size_t *count);
const double *crpx_brownian_result_variances (const crpx_brownian_result *result, size_t *count);

/* Standardised phylogenetically independent contrasts on a strictly binary rooted tree. Contrast sign follows first- child minus
   second-child order. Contrasts use trait / sqrt(branch-length) units. Returned variance is the pre- standardisation evolutionary variance
   (adjusted branch-length units). A nonbinary tree returns UNSUPPORTED; constant observations are permitted. */
crpx_status crpx_pic_calculate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values,
                                size_t count, crpx_pic_result **out);
void crpx_pic_result_free (crpx_pic_result *result);
size_t crpx_pic_result_count (const crpx_pic_result *result);
/* Parallel arrays in postorder contrast order; all views last until free. */
const crpx_node_id *crpx_pic_result_nodes (const crpx_pic_result *result);
const double *crpx_pic_result_contrasts (const crpx_pic_result *result);
const double *crpx_pic_result_variances (const crpx_pic_result *result);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
