# Consensus and representative trees

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Use one [collection](trees.md#newick-and-nexus) of trees with the same uniquely named tips. For one estimate choose a score below. For several trees, choose whether to retain observed trees, prune taxa or cover a fraction of the sample. For new draws see [fitted distributions](inference.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Consensus, MCC and MAP](#point-estimates) · [HIPSTR](#hipstr-and-mrhipstr) · [Quartets](#quartet-search) | [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | `crpx_tree_summary_new()`, `crpx_tree_summary_estimate()` |
| [Diversity and support](#topology-mass-and-support) | [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | `crpx_tree_summary_diagnose()`, `crpx_tree_summary_feature_support()` |
| [Medoids](#weighted-medoids) · [Credible sets](#empirical-credible-sets) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) | `crpx_tree_space_medoids()`, `crpx_tree_space_credible_set()` |
| [MAST and KAST](#mast-and-kast) · [MAPminer](#mapminer-objective) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) | `crpx_tree_space_mast()`, `crpx_tree_space_kast()`, `crpx_tree_space_mapminer()` |
| [Shared rooting](#shared-rooting) | [treespace_rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h) | `crpx_tree_space_root_compact()` |

## Point estimates

[Public functions and declarations](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h). `crpx_tree_summary_new()` creates an immutable snapshot with a common alphabetical taxon order. Its effective entry weight is integer multiplicity multiplied by an optional finite non-negative likelihood factor. A posterior MCMC sample ordinarily already represents posterior mass through frequency and needs no additional likelihood weighting. Applying another likelihood factor changes that target distribution.

```c
#include <curupixa/phylogenetics.h>

crpx_status extended_consensus (const crpx_tree_space *space, crpx_tree **out, double *score)
{
  crpx_tree_summary *model = NULL;
  *out = NULL;
  /* NULL uses multiplicities alone. Reuse the model to try other methods. */
  crpx_status status = crpx_tree_summary_new (space, NULL, &model);
  if (status == CRPX_OK)
    status = crpx_tree_summary_estimate (model, CRPX_SUMMARY_EXTENDED, out, score);
  crpx_tree_summary_free (model);  /* The caller frees *out with crpx_tree_free(). */
  return status;
}
```

The model records relationships in packed 64-bit masks. A rooted clade is the set of descendants of a node. An unrooted split is an unordered bipartition of the complete tip set; its canonical mask excludes the alphabetical reference tip. Complementary representations therefore identify the same unrooted edge. A relationship contributes at most once per input tree, including across the two children of an artificial storage root. Public mask, size and support queries expose the fitted scientific quantities without exposing allocation or lookup internals.

| Method passed to `crpx_tree_summary_estimate()` | Objective and output |
| --- | --- |
| `CRPX_SUMMARY_MAJORITY` | Retain relationships with weighted support strictly greater than 0.5. The score is the sum of retained relationship supports. |
| `CRPX_SUMMARY_EXTENDED` | Consider positive-support relationships in decreasing support order and retain those compatible with the relationships already selected. Lexical mask order resolves ties. The score is summed retained support. |
| `CRPX_SUMMARY_MAP` | Merge duplicate topology weights and select the observed topology with greatest empirical mass. The score is that probability mass. |
| `CRPX_SUMMARY_MCC` | Select an observed topology with the largest sum of log relationship supports. Rooted inputs use clades; unrooted inputs use each non-trivial bipartition once, giving maximum bipartition credibility. |
| `CRPX_SUMMARY_HIPSTR` | Reconstruct the highest-credibility binary tree permitted by the observed directional-division graph. Recombination can produce a topology absent from the sample. The score is log credibility. |
| `CRPX_SUMMARY_MRHIPSTR` | First maximise the number of majority-supported relationships, then maximise log credibility. This lexicographic objective expresses majority preference without an arbitrary large numerical bonus. The returned numerical score is log credibility. |
| `CRPX_SUMMARY_QUARTET_OBSERVED` | Select the observed candidate with greatest weighted resolved-quartet agreement. The score is the expected agreeing-quartet count. |
| `CRPX_SUMMARY_QUARTET` | Start from that observed candidate and apply steepest-improvement binary NNI until a local optimum. The result can be absent from the original sample and is always logically unrooted; its score is expected resolved-quartet agreement. |

Each returned tree owns its labels and retains every taxon. MAP, MCC and observed-quartet results preserve the selected sample's lengths and logical rootedness. Consensus may retain multifurcations. Consensus and HIPSTR inherit the model's rootedness and produce topologies with missing lengths. To assign lengths afterwards see [fitting a tree to the sample](rooting.md#assigning-branch-lengths). Compare scores only within the same objective.

### HIPSTR and MrHIPSTR

For a rooted clade $C$ with marginal support $f(C)$, consider each observed binary division into $A$ and $B$. Give tips score zero and compute

$$
S(C)=\log f(C)+\max_{A\mathbin{\dot\cup}B=C}\{S(A)+S(B)\}.
$$

A missing required binary division gives `CRPX_ERROR_UNSUPPORTED`. MrHIPSTR ranks solutions by their number of majority relationships before using $S$ to break ties. With unrooted input, the common reference tip orients each split for this recurrence. The output remains unrooted. A [CCP model](inference.md#fitted-treespace-distributions) multiplies conditional division probabilities and can therefore give a different most probable tree.

### Quartet search

Reconstruction requires binary observations. `crpx_tree_summary_quartet_search()` limits the number of accepted nearest-neighbour interchanges (NNI). Set the limit to zero to continue to a local optimum. A false `local_optimum` flag means the search reached the limit before checking optimality. The search gives no global optimality guarantee.

Quartet agreement is invariant to rooting. `CRPX_SUMMARY_QUARTET` returns an unrooted tree and emits an INFO diagnostic for rooted input. The swaps carry forward the starting tree's node weights. Treat them as inherited annotations until you fit lengths on the reconstructed topology.

### Topology mass and support

Use `crpx_tree_summary_feature_count()` as the loop bound. `crpx_tree_summary_feature_words()` borrows a mask and `crpx_tree_summary_label()` identifies the taxon at each bit. `crpx_tree_summary_feature_log_support()` retains small positive probabilities that round to zero on the ordinary scale. `crpx_tree_summary_entry()` and `crpx_tree_summary_entry_weight()` give access to the original observations in the snapshot. The views last until `crpx_tree_summary_free()`.

`crpx_tree_summary_from_features()` constructs a topology from explicitly selected compatible relationships. This supports downstream selection strategies without requiring access to private model storage. `crpx_tree_summary_diagnose()` reports compacted topology counts, leading mass, entropy in nats, $\exp(H)$ as an effective number of topologies, and the number and retained mass of an empirical credible-set prefix. These describe empirical diversity. Preparation caches topology masses, entropy and cumulative mass prefixes; a diagnostic call performs an allocation-free binary search. A mass-one request includes all positive-weight topology groups even if tiny probabilities underflow in ordinary normalised arithmetic. These quantities neither estimate temporal MCMC effective sample size nor decide universally whether one summary suffices for a later calculation.

Clade and division interning use open-addressed hash tables with full packed-mask collision checks. Preparation sorts masks and per-entry feature signatures; complete-signature topology hashing aggregates duplicate masses without pairwise entry comparison. Sorting the $U$ unique masses costs $O(U\log U)$. Empirical diagnostics then reuse cached mass prefixes in $O(\log U)$ time, and MAP reuses its cached winner. Consensus compatibility and reconstruction can still require quadratic feature comparisons. Quartet scoring enumerates all four-tip subsets for every candidate; NNI multiplies that cost by the number of neighbours evaluated. Hashing improves preparation without removing those separate search costs.

- Margush and McMorris (1981), *Consensus n-trees*. Majority support and compatibility.
- [Baele et al. (2025)](https://doi.org/10.1093/bioinformatics/btaf488). HIPSTR reconstruction. Curupixa adapts the directional construction for unrooted samples and implements majority preference lexicographically.

## Sets of trees

| Method | Representative score | Current search |
| --- | --- | --- |
| Weighted medoids | Assigned cluster probability mass | Weighted RF PAM; zero `k` chooses up to two representatives. |
| MAST | Retained taxon count | Exact small-input enumeration; polynomial common-triple pair dynamic programming for larger binary inputs; bounded exhaustive fallback for multifurcations. |
| KAST | Kernel taxon count | Intersect every optimal subsolution; capped MAST witness output does not truncate the kernel calculation. |
| MAPminer | Projected modal probability | Exact small removal layers and warned reproducible multistart exchange search for larger layers. |
| Empirical credible set | Merged topology probability | Exact topology hashing and a deterministic mass-ranked prefix. |

### Inputs, ownership and rootedness

Every collection entry must have the same uniquely named taxon set and the same logical rootedness as its collection. Labels are compared exactly and placed in lexical order in the result's `taxon_labels`. Trees default to rooted, including multifurcating roots. Declare unrooted interpretation when agreement should compare splits: use an explicit input annotation, a reader policy or the collection setter. The stored flag determines which agreement relationships are compared; it does not provide evidence of ancestry.

The implementation prepares descendant taxon sets in 64-bit words. For unrooted comparisons, each projected edge split is oriented away from the first retained taxon, and exact duplicates are removed. Thus a different storage root, a degree-two artificial root, and a reversed edge direction do not change a topology signature. Rooted comparisons retain directed descendant clades. Removing taxa contracts unary paths in either representation. Multifurcations remain unresolved; agreement means equality of the restricted topology, rather than compatibility with an arbitrary binary refinement.

Successful calls return an owned `crpx_tree_representatives`; release it with `crpx_tree_representatives_free()`. Full observed representatives preserve their source tree, including lengths, internal labels and node IDs. Restricted witnesses retain surviving labels and sum lengths along contracted paths; a missing segment leaves the contracted path missing. Root stem annotations follow the contracted root path. These are source-tree edge weights and labels, not estimates of support or mean lengths over the reduced distribution. Kernel edge weights come from the source witness used to construct the kernel, not a fitted kernel model. The result retains no input pointers. Concurrent callers can share a read-only collection; all masks, grouping tables and output trees belong to the individual call.

For medoids, credible sets and MAPminer, entry mass is its integer collection multiplicity multiplied by an optional finite non-negative likelihood factor. Omit the factors to use multiplicity alone. The total mass must be positive. Factors are rescaled before multiplication and normalised without expanding repeated samples. A posterior MCMC sample already represents posterior probability through multiplicity; multiplying by likelihood again generally changes the target distribution. Likelihood factors are an explicit caller choice.

### Results and work limits

`trees`, `scores`, `masses` and `source_indices` have `count` entries. `retained` contains `count * taxa` byte flags in `taxon_labels` order. The row order gives the representative rank. Higher scores rank first; method-specific score meanings appear below. A source index identifies the original collection entry from which the returned topology was restricted; a kernel uses `SIZE_MAX` because it summarises all optimal agreement subtrees.

`exact` states whether the claimed global optimum or complete optimal subset layer was established. `converged` records completion of the relevant subset layer, or attainment of a medoid local optimum. For multiple medoids, convergence establishes only a PAM local optimum, and `exact` remains false. `truncated` states that the output cap omitted eligible results, or that a binary MAST witness list is not certified to enumerate the entire optimum DAG. An exact search can return a truncated list of optima; these are different limitations.

An omitted options structure uses at most 1,000,000 subset/candidate evaluations and retains at most 1024 output rows; medoids return `k` rows instead. MAPminer uses exact layers of at most 4096 subsets and otherwise defaults to eight reproducible exchange-search starts. Set `max_evaluations` and `max_results` explicitly for a reproducible larger search. Limits on expensive combinatorial searches are part of the public contract. A usable partial result emits a warning through the diagnostic handler. An operation that cannot establish any usable result returns a recoverable error.

### Weighted medoids

`crpx_tree_space_medoids()` uses exact RF distances, with rooted or unrooted semantics supplied by the collection. Set `k=0` to select up to two distinct topology representatives; explicit `k` must not exceed the number of unique topologies. Duplicate topologies are eligible only once as medoids, but all original entries contribute their mass to assignments.

The objective is the weighted mean distance from a sampled tree to its closest medoid. Deterministic BUILD selects initial medoids, followed by best-improvement PAM swaps. Ties use input-entry order, and a medoid assigns itself. The algorithm minimises a weighted objective directly, so compacting a highly repeated topology does not silently reduce its importance. Tree medoids use full weighted swap costs. The [generic k-medoids API](graphs.md) uses FastPAM1.

Each output score and mass is the probability mass assigned to that cluster. Outputs are ranked by decreasing cluster mass; `assignments` maps every original entry to its ranked representative. `objective` is the weighted mean RF distance and `covered_mass` is one. A distance matrix requires quadratic storage in the number of entries. Preparation and topology deduplication avoid expanding integer multiplicities.

```c
#include <curupixa/phylogenetics.h>

crpx_status leading_medoid (const crpx_tree_space *space, size_t *entry, double *mass)
{
  crpx_tree_representatives *result = NULL;
  /* k=0 requests up to two distinct medoids. Use the sample multiplicities. */
  crpx_status status = crpx_tree_space_medoids (space, 0, NULL, NULL, &result);
  if (status == CRPX_OK) {
    *entry = result->source_indices[0];  /* Index into the original collection. */
    *mass = result->masses[0];          /* Fraction assigned to the larger cluster. */
  }
  crpx_tree_representatives_free (result);
  return status;
}
```

The objective and exchange procedure follow PAM; see Schubert and Rousseeuw (2021), *Fast and eager k-medoids clustering: O(k) runtime improvement of the PAM, CLARA, and CLARANS algorithms*, doi:[10.1016/j.is.2021.101804](https://doi.org/10.1016/j.is.2021.101804).

### MAST and KAST

`crpx_tree_space_mast()` searches retained taxon sets from largest to smallest. Each candidate projects the precomputed split vectors and checks exact agreement across every input topology. Once it finds an agreeing set, it completes that entire taxon-count layer. The returned trees are maximum agreement subtrees when `exact=true`; score is retained taxon count, and mass is one. Tied retained sets are returned separately, subject to the output cap.

`crpx_tree_space_kast()` intersects the retained taxa across **all** maximum agreement subtrees in the completed optimal layer, including solutions omitted by the output cap. The output tree is their kernel agreement subtree. The kernel can contain fewer taxa than any MAST and can even be empty. An empty kernel is returned as an empty tree with score zero.

Small problems, up to `exhaustive_taxa_limit` taxa (default16), use retained-subset enumeration to return the complete tied list when the output cap permits. Multifurcating inputs also use this bounded exponential fallback. For larger binary inputs, the implementation instead uses a polynomial common-triple pair dynamic programme. For a pair `(a,b)`, the independent sides are defined by the triples `ax|b` and `by|a` common to every tree. Each side takes its maximum subsolution; tied kernels intersect before the two disjoint sides unite. Pairs are processed in increasing component size in the first input tree, ensuring dependencies are already computed. This follows the binary recurrence underlying Swenson et al.'s kernel construction.

For unrooted input, each retained taxon is considered as an anchor. Storage-orientation LCAs identify the three-terminal median of `(a,b,anchor)` and the component towards each terminal. These components define common rooted triples without declaring a biological root. Maximising over anchors covers every unrooted optimum; intersecting all global tied kernels preserves taxa present in every unrooted MAST. The implementation stops checking further sample trees for a pair once both common sides contain only their mandatory terminal. This can save substantial work in dispersed tree collections.

Binary preparation takes at most `O(samples * taxa² * height)` work per anchor; the pair recurrence takes `O(taxa³ * words)` work, with `words=ceil(taxa/64)`, and retains `O(taxa² * words)` scratch. Unrooted input repeats this for each anchor. The evaluation budget counts solved pair states; preparing common component masks for an anchor is additional polynomial work and is not a wall-clock deadline. Identical full topologies take a direct agreement path without building the pair table. The polynomial method returns a bounded collection of distinct witnesses from the optimal-solution DAG, with `truncated=true` whenever completeness of the witness list is not established. The exact KAST is computed from all tied subsolutions and does not depend on which witnesses were returned.

A work-limited MAST search can return candidates with `exact=false`; their maximality has not been proved. KAST instead returns `CRPX_ERROR_CONVERGENCE` before an incomplete kernel could be mistaken for the intersection of all optima.

References:

- Finden and Gordon (1985), *Obtaining common pruned trees*, Journal of Classification 2:255–276: maximum agreement subtrees.
- Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*, IEEE/ACM TCBB 9:1023–1030: kernels across tied MASTs and the ambiguity hidden by choosing one witness.

### MAPminer objective

`crpx_tree_space_mapminer()` searches removal counts from zero to `maximum_removed`. For a retained taxon set, identical restricted topologies are grouped and their original masses are summed. The modal group mass is the projected MAP probability. The search stops at the first completely searched removal count whose best projected modal mass reaches `target`; it returns the highest-scoring retained sets at that removal count. Tied modal topologies on the same retained set are also eligible results.

Set `protected_taxa` to preserve specified labels; the flags follow the result's lexical label order. If the probability target is unattainable within the requested removal range, the function returns the best results from the largest permitted removal count. Check `objective` against `target` to distinguish this outcome. A budget limit can return a usable candidate with `exact=false`, but cannot establish that its removal count is minimal.

The method preserves all original taxon data during initial phylogenetic inference and only projects the resulting tree sample. Its mass is the summed probability of complete projected topologies, rather than a product of marginal clade supports. Several retained sets can have the same optimal score. Layers with at most `max_exact_subsets` candidate removal sets (default4096) are searched exhaustively. Larger layers use a reproducible multistart one-for-one exchange search: the first start extends the preceding layer's best removal set, and further starts use local deterministic SplitMix schedules. Each pass considers swapping a removed taxon with an unprotected retained taxon and accepts the best strict improvement. This avoids requiring an exhaustive scan of every four- or five-taxon removal set in an 85-taxon sample. `search_restarts` defaults to eight; all candidate evaluations count towards the total work limit. The heuristic fallback emits a warning and sets `exact=false`, because local optima cannot establish the globally smallest removal count. Protected taxa are excluded from combination generation, so skipped invalid subsets cannot evade the evaluation budget.

This implements the original posterior-supported pruning objective with a different search strategy from the paper's Metropolis–Hastings optimiser and threshold accepting. The public result distinguishes a proved optimum from a usable bounded or heuristic result.

- Cranston and Rannala (2007), *Summarizing a Posterior Distribution of Trees Using Agreement Subtrees*, Systematic Biology 56:578–590, doi:[10.1080/10635150701485091](https://doi.org/10.1080/10635150701485091).

### Empirical credible sets

`crpx_tree_space_credible_set()` groups exact topology duplicates using a hash index with exact bit-vector collision checks. It orders groups by decreasing mass and retains the smallest deterministic prefix reaching `target`. Equal masses use the earliest original source index. The last selected topology can cause the covered mass to exceed the target. This is an empirical ranked credible set, with a deterministic tie convention; it is not a CCD-based credible set over previously unseen topologies.

Scores and masses are merged topology probabilities. `covered_mass` reports the mass actually returned. If the result cap prevents reaching the target, `truncated=true` and a warning is emitted. A credible set describes sampled topology mass; it neither measures MCMC autocorrelation nor establishes that one topology is a sufficient summary for a downstream calculation.

## Shared rooting

`crpx_tree_summary_orient()` returns a rooted clone for a calculation requiring a fixed orientation. With unrooted data it puts the root on the terminal edge of the alphabetically first taxon. The terminal edge selects the direction in which to read the other splits. Only non-trivial splits contribute to unrooted credibility.

[Public function and declaration](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h). `crpx_tree_space_root_compact()` gives independent copies a shared reference-tip rooting. It preserves input trees, labels and weights, reports existing biological roots through a warning, and marks the returned collection rooted because a common rooting was explicitly requested.

Compactness alone cannot distinguish pendant reference tips. Every unrooted non-trivial split has exactly one side excluding any fixed anchor, giving a bijection to oriented clades. Apart from the shared all-but-anchor root clade, the number of distinct clades is therefore the same for every pendant anchor. The function reports this degeneracy and selects a caller-specified reference tip or the alphabetical first tip. Its exactness is restricted to this pendant-anchor family; it does not establish a biological root or optimise arbitrary internal edge choices. The [root-selection guide](rooting.md#root-selection-from-branch-lengths) describes midpoint, minimum-variance and MAD criteria when branch information is available.
