# `<curupixa/phylogenetic_regression.h>`
Construct Brownian/OU trait covariances for the shared Gaussian regression API.

Include `<curupixa/phylogenetic_regression.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetic_regression.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`gaussian.h`](gaussian.md) | Included automatically. |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_phylogenetic_covariance()`](#crpx_phylogenetic_covariance), [`crpx_phylogenetic_prediction()`](#crpx_phylogenetic_prediction), [`crpx_trait_covariance_options_init()`](#crpx_trait_covariance_options_init).
### crpx_phylogenetic_covariance
```c
crpx_status crpx_phylogenetic_covariance (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const crpx_trait_covariance_options *options, crpx_covariance **out);
```
### crpx_phylogenetic_prediction
Prepare conditional ancestral moments for every node (including tips) using the same Brownian/OU covariance definition. Call crpx_gaussian_predict() with the chosen mean vectors. Brownian root mean is fixed by that vector; this is different from brownian_fit()'s flat-root, fitted-rate reconstruction. Observed error variances affect conditioning, but not the latent target variances.

```c
crpx_status crpx_phylogenetic_prediction (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const crpx_trait_covariance_options *options, crpx_gaussian_prediction **out);
```
### crpx_trait_covariance_options_init
Default Brownian, lambda=1, no measurement error. OU uses a stationary root: Cij=exp(-alpha*path_distance)/(2alpha), alpha>0. Brownian Cij=root-to-MRCA length. lambda in [0,1] scales off-diagonals only. Optional errors add to the diagonal in units relative to the overall fitted diffusion variance. Tips are explicitly ordered, distinct leaves; subsets allow omission of missing observations without changing the tree. Errors and lengths must be finite and nonnegative. Reuse the returned factor in crpx_gaussian_regression() across markers/responses.

```c
void crpx_trait_covariance_options_init (crpx_trait_covariance_options *options);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_PHYLOGENETIC_REGRESSION_H
#define CURUPIXA_PHYLOGENETIC_REGRESSION_H
#include "tree.h"
#include "gaussian.h"
/* Brownian covariance/prediction requires explicit logical rootedness. Stationary OU covariance depends only on path distance and also accepts unrooted trees. */
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { CRPX_TRAIT_BROWNIAN, CRPX_TRAIT_OU_STATIONARY } crpx_trait_covariance_kind;
typedef struct {
  crpx_trait_covariance_kind kind;
  double alpha, lambda;
  const double *tip_error_variances;
} crpx_trait_covariance_options;
/* Default Brownian, lambda=1, no measurement error. OU uses a stationary root: Cij=exp(-alpha*path_distance)/(2alpha), alpha>0. Brownian
   Cij=root-to-MRCA length. lambda in [0,1] scales off-diagonals only. Optional errors add to the diagonal in units relative to the overall
   fitted diffusion variance. Tips are explicitly ordered, distinct leaves; subsets allow omission of missing observations without changing
   the tree. Errors and lengths must be finite and nonnegative. Reuse the returned factor in crpx_gaussian_regression() across
   markers/responses. */
void crpx_trait_covariance_options_init (crpx_trait_covariance_options *options);
crpx_status crpx_phylogenetic_covariance (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const crpx_trait_covariance_options *options, crpx_covariance **out);
/* Prepare conditional ancestral moments for every node (including tips) using the same Brownian/OU covariance definition. Call
   crpx_gaussian_predict() with the chosen mean vectors. Brownian root mean is fixed by that vector; this is different from brownian_fit()'s
   flat-root, fitted-rate reconstruction. Observed error variances affect conditioning, but not the latent target variances. */
crpx_status crpx_phylogenetic_prediction (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const crpx_trait_covariance_options *options, crpx_gaussian_prediction **out);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
