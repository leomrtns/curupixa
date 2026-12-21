# `<curupixa/tree_representatives.h>`
Weighted representative trees, agreement kernels and posterior-supported taxon pruning.

Include `<curupixa/tree_representatives.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree representatives](../tree-representatives.md), [tree summary methods](../tree-summary-methods.md), [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`newick_space.h`](newick_space.md) | Included automatically. |
## Public functions
[`crpx_tree_representatives_free()`](#crpx_tree_representatives_free), [`crpx_tree_space_credible_set()`](#crpx_tree_space_credible_set), [`crpx_tree_space_kast()`](#crpx_tree_space_kast), [`crpx_tree_space_mapminer()`](#crpx_tree_space_mapminer), [`crpx_tree_space_mast()`](#crpx_tree_space_mast), [`crpx_tree_space_medoids()`](#crpx_tree_space_medoids).
### crpx_tree_representatives_free
Release all returned trees, names and arrays; NULL is accepted. Results retain no input pointers.

```c
void crpx_tree_representatives_free (crpx_tree_representatives *result);
```
### crpx_tree_space_credible_set
Compact exact topology duplicates, rank by empirical mass, and retain the smallest deterministic prefix whose mass reaches target. target lies in (0,1]. Equal masses use the lowest source-entry index. Scores/masses are merged topology probabilities; objective and covered_mass are the actually retained total. A max_results limit reports truncated=true and can prevent reaching target.

```c
crpx_status crpx_tree_space_credible_set (const crpx_tree_space *space, double target, const double *likelihoods,
                                          const crpx_representative_options *options, crpx_tree_representatives **out);
```
### crpx_tree_space_kast
Intersect retained taxa across ALL maximum agreement subtrees. The kernel can be empty; then trees[0] is an empty tree and score zero. Binary pair dynamic programming intersects tied optimum subsolutions before combining independent sides. Neither witness-list truncation nor max_results affects that intersection. A work limit before the complete optimum is established returns CONVERGENCE and NULL. Small/multifurcating problems use the exhaustive search described above. Scores are kernel taxon counts, masses one. Swenson et al. (2012), The Kernel of Maximum Agreement Subtrees, IEEE/ACM TCBB 9:1023–1030.

```c
crpx_status crpx_tree_space_kast (const crpx_tree_space *space, const crpx_representative_options *options,
                                  crpx_tree_representatives **out);
```
### crpx_tree_space_mapminer
Search removal counts 0..maximum_removed for projected MAP probability >=target (0<target<=1). For each retained taxon set, merge identical restricted topologies and sum their posterior masses. Return the best-scoring retained sets at the smallest successful removal count; if target is unattainable within the requested range, return the best sets at maximum_removed. protected_taxa may be NULL or taxa flags in lexical taxon-label order. likelihoods follows medoids. Scores/masses are projected modal probability, objective its best value. Tied modal topologies on the same retained set are all eligible results. Exhaustion returns exact=false when a usable candidate exists, otherwise CONVERGENCE. Small layers are searched exhaustively; larger layers use reproducible multistart exchange search with exact=false. max_evaluations remains a total work budget and warning diagnostics report the heuristic fallback. Cranston and Rannala (2007), doi:10.1080/10635150701485091.

```c
crpx_status crpx_tree_space_mapminer (const crpx_tree_space *space, double target, size_t maximum_removed,
                                      const bool *protected_taxa, const double *likelihoods,
                                      const crpx_representative_options *options, crpx_tree_representatives **out);
```
### crpx_tree_space_mast
Find maximum agreement subtrees, suppressing unary paths. Scores are retained taxon counts; masses are one. All trees participate. Up to exhaustive_taxa_limit (default16), enumerate retained subsets from largest to smallest and complete the first feasible layer. Larger binary collections use common-triple pair dynamic programming; unrooted collections consider every retained anchor using median-directed components. This establishes the exact size and KAST without enumerating an exponential solution DAG. MAST returns capped distinct witnesses; truncated warns when that witness list is not certified complete. Multifurcations use budgeted exhaustive subsets. A work limit returns exact=false if a candidate was found, otherwise CONVERGENCE and NULL. Finden and Gordon (1985), Obtaining common pruned trees, Journal of Classification 2:255–276; Swenson et al. (2012), The Kernel of Maximum Agreement Subtrees, IEEE/ACM TCBB 9:1023–1030.

```c
crpx_status crpx_tree_space_mast (const crpx_tree_space *space, const crpx_representative_options *options,
                                  crpx_tree_representatives **out);
```
### crpx_tree_space_medoids
Weighted PAM BUILD plus best-improvement swaps using exact RF distances. k=0 selects min(2,unique topologies). likelihoods=NULL uses sample multiplicities; otherwise entry mass is multiplicity*finite nonnegative likelihood. Exact duplicate topologies share one eligible representative. Zero-mass entries may be represented but do not affect the objective. Scores/masses are assigned cluster mass, ordered decreasingly. Rootedness comes from the collection. O(entries²) retained distances; preparation uses 64-bit split vectors and ignores branch lengths. A work limit returns a usable local result with exact=false. exact denotes exhaustive medoid-set enumeration only for k=1, not global PAM optimality for k>1. Schubert and Rousseeuw (2021), doi:10.1016/j.is.2021.101804 (PAM objective and swap search).

```c
crpx_status crpx_tree_space_medoids (const crpx_tree_space *space, size_t k, const double *likelihoods,
                                     const crpx_representative_options *options, crpx_tree_representatives **out);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_TREE_REPRESENTATIVES_H
#define CURUPIXA_TREE_REPRESENTATIVES_H
#include "newick_space.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_REPRESENTATIVE_MEDOIDS,
  CRPX_REPRESENTATIVE_MAST,
  CRPX_REPRESENTATIVE_KAST,
  CRPX_REPRESENTATIVE_MAPMINER,
  CRPX_REPRESENTATIVE_CREDIBLE_SET
} crpx_representative_method;

typedef struct {
  size_t max_evaluations;       /**< Zero selects 1,000,000 subset/candidate evaluations. */
  size_t max_results;           /**< Zero selects 1024 retained solutions; medoids use k instead. */
  size_t max_exact_subsets;     /**< MAPminer: zero selects 4096 subsets per exact layer. */
  size_t search_restarts;       /**< MAPminer: zero selects eight reproducible exchange-search starts. */
  size_t exhaustive_taxa_limit; /**< MAST/KAST: zero selects 16; larger binary problems use pair dynamic programming. */
} crpx_representative_options;

typedef struct {
  crpx_representative_method method;
  size_t count, taxa, samples, evaluations;
  crpx_tree **trees;       /**< Owned topology-only trees, ranked by decreasing score. */
  char **taxon_labels;     /**< Owned labels in lexical order. */
  unsigned char *retained; /**< count*taxa flags in taxon_labels order. */
  double *scores;          /**< Method-specific score; see each function. Larger is more representative. */
  double *masses;          /**< Probability mass represented by each result. */
  size_t *source_indices;  /**< Representative original entry, or SIZE_MAX for a kernel. */
  size_t *assignments;     /**< samples entries for medoids, otherwise NULL. Values index returned trees. */
  double objective;        /**< Medoid weighted mean RF distance; MAPminer modal mass; other methods see docs. */
  double covered_mass;     /**< Credible-set retained mass; medoid assignments cover mass one. */
  bool exact;              /**< Exhaustive search/optimality established under the stated search space. */
  bool converged;          /**< Medoid local optimum or complete subset layer reached before the work budget. */
  bool truncated;          /**< The list may omit optimal DAG witnesses, or max_results capped eligible results. */
} crpx_tree_representatives;

/*! Release all returned trees, names and arrays; NULL is accepted. Results retain no input pointers. */
void crpx_tree_representatives_free (crpx_tree_representatives *result);

/*! Weighted PAM BUILD plus best-improvement swaps using exact RF distances. k=0 selects min(2,unique topologies). likelihoods=NULL uses
   sample multiplicities; otherwise entry mass is multiplicity*finite nonnegative likelihood. Exact duplicate topologies share one eligible
   representative. Zero-mass entries may be represented but do not affect the objective. Scores/masses are assigned cluster mass, ordered
   decreasingly. Rootedness comes from the collection. O(entries²) retained distances; preparation uses 64-bit split vectors and ignores
   branch lengths. A work limit returns a usable local result with exact=false. exact denotes exhaustive medoid-set enumeration only for
   k=1, not global PAM optimality for k>1. Schubert and Rousseeuw (2021), doi:10.1016/j.is.2021.101804 (PAM objective and swap search). */
crpx_status crpx_tree_space_medoids (const crpx_tree_space *space, size_t k, const double *likelihoods,
                                     const crpx_representative_options *options, crpx_tree_representatives **out);

/*! Find maximum agreement subtrees, suppressing unary paths. Scores are retained taxon counts; masses are one. All trees participate. Up to
   exhaustive_taxa_limit (default16), enumerate retained subsets from largest to smallest and complete the first feasible layer. Larger
   binary collections use common-triple pair dynamic programming; unrooted collections consider every retained anchor using median-directed
   components. This establishes the exact size and KAST without enumerating an exponential solution DAG. MAST returns capped distinct
   witnesses; truncated warns when that witness list is not certified complete. Multifurcations use budgeted exhaustive subsets. A work
   limit returns exact=false if a candidate was found, otherwise CONVERGENCE and NULL. Finden and Gordon (1985), Obtaining common pruned
   trees, Journal of Classification 2:255–276; Swenson et al. (2012), The Kernel of Maximum Agreement Subtrees, IEEE/ACM TCBB 9:1023–1030. */
crpx_status crpx_tree_space_mast (const crpx_tree_space *space, const crpx_representative_options *options,
                                  crpx_tree_representatives **out);

/*! Intersect retained taxa across ALL maximum agreement subtrees. The kernel can be empty; then trees[0] is an empty tree and score zero.
   Binary pair dynamic programming intersects tied optimum subsolutions before combining independent sides. Neither witness-list truncation
   nor max_results affects that intersection. A work limit before the complete optimum is established returns CONVERGENCE and NULL.
   Small/multifurcating problems use the exhaustive search described above. Scores are kernel taxon counts, masses one. Swenson et al.
   (2012), The Kernel of Maximum Agreement Subtrees, IEEE/ACM TCBB 9:1023–1030. */
crpx_status crpx_tree_space_kast (const crpx_tree_space *space, const crpx_representative_options *options,
                                  crpx_tree_representatives **out);

/*! Search removal counts 0..maximum_removed for projected MAP probability >=target (0<target<=1). For each retained taxon set, merge
   identical restricted topologies and sum their posterior masses. Return the best-scoring retained sets at the smallest successful removal
   count; if target is unattainable within the requested range, return the best sets at maximum_removed. protected_taxa may be NULL or taxa
   flags in lexical taxon-label order. likelihoods follows medoids. Scores/masses are projected modal probability, objective its best value.
   Tied modal topologies on the same retained set are all eligible results. Exhaustion returns exact=false when a usable candidate exists,
   otherwise CONVERGENCE. Small layers are searched exhaustively; larger layers use reproducible multistart exchange search with
   exact=false. max_evaluations remains a total work budget and warning diagnostics report the heuristic fallback. Cranston and Rannala
   (2007), doi:10.1080/10635150701485091. */
crpx_status crpx_tree_space_mapminer (const crpx_tree_space *space, double target, size_t maximum_removed,
                                      const bool *protected_taxa, const double *likelihoods,
                                      const crpx_representative_options *options, crpx_tree_representatives **out);

/*! Compact exact topology duplicates, rank by empirical mass, and retain the smallest deterministic prefix whose mass reaches target. target
   lies in (0,1]. Equal masses use the lowest source-entry index. Scores/masses are merged topology probabilities; objective and
   covered_mass are the actually retained total. A max_results limit reports truncated=true and can prevent reaching target. */
crpx_status crpx_tree_space_credible_set (const crpx_tree_space *space, double target, const double *likelihoods,
                                          const crpx_representative_options *options, crpx_tree_representatives **out);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
