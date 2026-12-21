# `<curupixa/inference.h>`
The inference umbrella includes the gene/species and general phylogenetics umbrellas. It adds tree-distribution sampling and evaluation, biological tree priors, clock models and caller-directed tree optimisation. These interfaces expose their conditioning and probability conventions in the declarations below.

Include `<curupixa/inference.h>` and link `curupixa::inference`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree sampling](../tree-sampling.md), [comparison and inference](../comparison-and-inference.md), [molecular clocks](../molecular-clocks.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`amalgamation.h`](amalgamation.md) | Included automatically. |
| [`dtl.h`](dtl.md) | Included automatically. |
| [`gene_species.h`](gene_species.md) | Included automatically. |
| [`molecular_clock.h`](molecular_clock.md) | Included automatically. |
| [`tree_prior.h`](tree_prior.md) | Included automatically. |
| [`tree_search.h`](tree_search.md) | Included automatically. |
| [`treespace_sampling.h`](treespace_sampling.md) | Included automatically. |
## Public functions
[`crpx_dtl_minimum_log_probability()`](#crpx_dtl_minimum_log_probability), [`crpx_metropolis_accept()`](#crpx_metropolis_accept).
### crpx_dtl_minimum_log_probability
Conditional probability of one selected minimum-cost history under the finite distribution P(history | observed gene tree, species tree, costs) proportional to exp(-history_cost). Reuses the DTL recurrence, first summing histories then minimising. log_probability=-minimum_cost-log_partition. Tied minimum histories each have this probability; their probabilities are not added together. This is not a gene-tree likelihood or a continuous-time birth-death model. The workspace finishes in minimum-cost mode, allowing explicit traceback. Outputs stay unchanged on error. Two dynamic-programming evaluations occur; allocated DP capacity is reused between them and across calls.

```c
crpx_status crpx_dtl_minimum_log_probability (const crpx_tree *gene, const crpx_dtl_species *species,
                                              const crpx_node_id *tip_map, const crpx_dtl_costs *costs,
                                              crpx_dtl_workspace *workspace, crpx_dtl_history_probability *result);
```
### crpx_metropolis_accept
Caller supplies target log-density difference and log q(reverse)-log q(forward), including any Jacobian, and log(U) for U in [0,1). No RNG or chain state is hidden here. Signed infinities are supported; undefined infinity arithmetic and NaNs return INVALID_ARGUMENT without changing accepted.

```c
crpx_status crpx_metropolis_accept (double log_target_change, double log_reverse_forward, double log_uniform,
                                    bool *accepted);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_INFERENCE_H
#define CURUPIXA_INFERENCE_H
#include "gene_species.h"
#include "dtl.h"
#include "amalgamation.h"
#include "treespace_sampling.h"
#include "tree_search.h"
#include "tree_prior.h"
#include "molecular_clock.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  double minimum_cost, log_partition, log_probability;
} crpx_dtl_history_probability;
/* Conditional probability of one selected minimum-cost history under the finite distribution P(history | observed gene
   tree, species tree, costs) proportional to exp(-history_cost). Reuses the DTL recurrence, first summing histories
   then minimising. log_probability=-minimum_cost-log_partition. Tied minimum histories each have this probability;
   their probabilities are not added together. This is not a gene-tree likelihood or a continuous-time birth-death
   model. The workspace finishes in minimum-cost mode, allowing explicit traceback. Outputs stay unchanged on error.
   Two dynamic-programming evaluations occur; allocated DP capacity is reused between them and across calls. */
crpx_status crpx_dtl_minimum_log_probability (const crpx_tree *gene, const crpx_dtl_species *species,
                                              const crpx_node_id *tip_map, const crpx_dtl_costs *costs,
                                              crpx_dtl_workspace *workspace, crpx_dtl_history_probability *result);
/* Caller supplies target log-density difference and log q(reverse)-log q(forward), including any Jacobian, and log(U) for U in [0,1). No
   RNG or chain state is hidden here. Signed infinities are supported; undefined infinity arithmetic and NaNs return INVALID_ARGUMENT
   without changing accepted. */
crpx_status crpx_metropolis_accept (double log_target_change, double log_reverse_forward, double log_uniform,
                                    bool *accepted);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
