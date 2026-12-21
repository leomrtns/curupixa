# `<curupixa/treespace_sampling.h>`
Empirical and generative sampling from one common-taxon tree distribution.

Include `<curupixa/treespace_sampling.h>` and link `curupixa::inference`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree summary methods](../tree-summary-methods.md), [tree sampling](../tree-sampling.md), [comparison and inference](../comparison-and-inference.md), [molecular clocks](../molecular-clocks.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`newick_space.h`](newick_space.md) | Included automatically. |
| [`sampling.h`](sampling.md) | Included automatically. |
## Public functions
[`crpx_treespace_distribution_entries()`](#crpx_treespace_distribution_entries), [`crpx_treespace_distribution_entry_probability()`](#crpx_treespace_distribution_entry_probability), [`crpx_treespace_distribution_free()`](#crpx_treespace_distribution_free), [`crpx_treespace_distribution_has_ccp()`](#crpx_treespace_distribution_has_ccp), [`crpx_treespace_distribution_is_rooted()`](#crpx_treespace_distribution_is_rooted), [`crpx_treespace_distribution_log_probability()`](#crpx_treespace_distribution_log_probability), [`crpx_treespace_distribution_new()`](#crpx_treespace_distribution_new), [`crpx_treespace_distribution_sample()`](#crpx_treespace_distribution_sample), [`crpx_treespace_sampling_options_init()`](#crpx_treespace_sampling_options_init).
### crpx_treespace_distribution_entries
```c
size_t crpx_treespace_distribution_entries (const crpx_treespace_distribution *distribution);
```
### crpx_treespace_distribution_entry_probability
Normalised original-entry mass; duplicate topologies retain separate entries.

```c
crpx_status crpx_treespace_distribution_entry_probability (const crpx_treespace_distribution *distribution,
                                                           size_t entry, double *probability);
```
### crpx_treespace_distribution_free
```c
void crpx_treespace_distribution_free (crpx_treespace_distribution *distribution);
```
### crpx_treespace_distribution_has_ccp
```c
bool crpx_treespace_distribution_has_ccp (const crpx_treespace_distribution *distribution);
```
### crpx_treespace_distribution_is_rooted
```c
bool crpx_treespace_distribution_is_rooted (const crpx_treespace_distribution *distribution);
```
### crpx_treespace_distribution_log_probability
Evaluate exactly the topology distribution used by EMPIRICAL or CCP. Unsupported topology has -INFINITY with OK. Logical rootedness must match the model, names must identify the same taxa, and lengths are ignored. SPLITS/QUARTETS return UNSUPPORTED because a greedy construction order is not a normalised tree-proposal density. No mutable workspace is retained in the shared model.

```c
crpx_status crpx_treespace_distribution_log_probability (const crpx_treespace_distribution *distribution,
                                                         crpx_treespace_sample_mode mode, const crpx_tree *tree,
                                                         double *log_probability);
```
### crpx_treespace_distribution_new
Prepare an immutable snapshot with common uniquely named taxa and logical rootedness. Each mass is multiplicity times likelihood; NULL likelihoods means one. log_likelihoods=true interprets supplied values as logs (including -INFINITY for zero mass), avoiding overflow. Linear factors must be finite and nonnegative. At least one effective mass must be positive. Posterior samples ordinarily need no extra likelihood weighting. The source collection may subsequently be changed or freed. Every worker supplies its own random state and output.

```c
crpx_status crpx_treespace_distribution_new (const crpx_tree_space *space, const double *likelihoods,
                                             bool log_likelihoods, crpx_treespace_distribution **out);
```
### crpx_treespace_distribution_sample
EMPIRICAL clones an input tree according to normalised entry masses. CCP assembles conditional divisions and can produce an unobserved topology; binary inputs are required. Unrooted CCP uses a fixed alphabetical reference tip as a computational orientation, retaining unrooted output metadata. It fits a reference-tip conditional distribution, not a marginal over arbitrary biological roots. SPLITS samples a support-weighted random ordering and greedily retains compatible observed features. QUARTETS first samples one observed resolution for every quartet, then biases the same ordering towards concordant features. These two heuristics can return multifurcations and do not claim a global minimum of conflicts. Their topology probabilities are not evaluated: pass log_probability=NULL or receive UNSUPPORTED. Both preserve every input taxon and assign no invented branch lengths. EMPIRICAL preserves sampled lengths. For exact modes, optional log_probability is topology probability (summing empirical duplicates), not probability of a particular index. A failed draw may consume random numbers. Output is NULL on failure.

```c
crpx_status crpx_treespace_distribution_sample (const crpx_treespace_distribution *distribution,
                                                crpx_treespace_sample_mode mode,
                                                const crpx_treespace_sampling_options *options,
                                                crpx_uniform_function uniform, void *state, crpx_tree **out,
                                                double *log_probability);
```
### crpx_treespace_sampling_options_init
```c
void crpx_treespace_sampling_options_init (crpx_treespace_sampling_options *options);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_TREESPACE_SAMPLING_H
#define CURUPIXA_TREESPACE_SAMPLING_H
#include "newick_space.h"
#include "sampling.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_treespace_distribution crpx_treespace_distribution;
typedef enum {
  CRPX_TREESPACE_SAMPLE_EMPIRICAL,
  CRPX_TREESPACE_SAMPLE_CCP,
  CRPX_TREESPACE_SAMPLE_SPLITS,
  CRPX_TREESPACE_SAMPLE_QUARTETS
} crpx_treespace_sample_mode;
typedef struct {
  size_t max_quartets; /**< Explicit cost bound for quartet-guided draws; default 100000, zero disallows enumeration. */
} crpx_treespace_sampling_options;
void crpx_treespace_sampling_options_init (crpx_treespace_sampling_options *options);
/*! Prepare an immutable snapshot with common uniquely named taxa and logical rootedness. Each mass is multiplicity times likelihood; NULL
   likelihoods means one. log_likelihoods=true interprets supplied values as logs (including -INFINITY for zero mass), avoiding overflow.
   Linear factors must be finite and nonnegative. At least one effective mass must be positive. Posterior samples ordinarily need no extra
   likelihood weighting. The source collection may subsequently be changed or freed. Every worker supplies its own random state and output. */
crpx_status crpx_treespace_distribution_new (const crpx_tree_space *space, const double *likelihoods,
                                             bool log_likelihoods, crpx_treespace_distribution **out);
void crpx_treespace_distribution_free (crpx_treespace_distribution *distribution);
size_t crpx_treespace_distribution_entries (const crpx_treespace_distribution *distribution);
/*! Normalised original-entry mass; duplicate topologies retain separate entries. */
crpx_status crpx_treespace_distribution_entry_probability (const crpx_treespace_distribution *distribution,
                                                           size_t entry, double *probability);
bool crpx_treespace_distribution_is_rooted (const crpx_treespace_distribution *distribution);
bool crpx_treespace_distribution_has_ccp (const crpx_treespace_distribution *distribution);
/*! EMPIRICAL clones an input tree according to normalised entry masses. CCP assembles conditional divisions and can produce an unobserved
   topology; binary inputs are required. Unrooted CCP uses a fixed alphabetical reference tip as a computational orientation, retaining
   unrooted output metadata. It fits a reference-tip conditional distribution, not a marginal over arbitrary biological roots. SPLITS
   samples a support-weighted random ordering and greedily retains compatible observed features. QUARTETS first samples one observed
   resolution for every quartet, then biases the same ordering towards concordant features. These two heuristics can return multifurcations
   and do not claim a global minimum of conflicts. Their topology probabilities are not evaluated: pass log_probability=NULL or receive
   UNSUPPORTED. Both preserve every input taxon and assign no invented branch lengths. EMPIRICAL preserves sampled lengths. For exact modes,
   optional log_probability is topology probability (summing empirical duplicates), not probability of a particular index. A failed draw may
   consume random numbers. Output is NULL on failure. */
crpx_status crpx_treespace_distribution_sample (const crpx_treespace_distribution *distribution,
                                                crpx_treespace_sample_mode mode,
                                                const crpx_treespace_sampling_options *options,
                                                crpx_uniform_function uniform, void *state, crpx_tree **out,
                                                double *log_probability);
/*! Evaluate exactly the topology distribution used by EMPIRICAL or CCP. Unsupported topology has -INFINITY with OK. Logical rootedness must
   match the model, names must identify the same taxa, and lengths are ignored. SPLITS/QUARTETS return UNSUPPORTED because a greedy
   construction order is not a normalised tree-proposal density. No mutable workspace is retained in the shared model. */
crpx_status crpx_treespace_distribution_log_probability (const crpx_treespace_distribution *distribution,
                                                         crpx_treespace_sample_mode mode, const crpx_tree *tree,
                                                         double *log_probability);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
