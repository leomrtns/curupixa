# Consensus and representative trees

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Use one [collection](trees.md#newick-and-nexus) of trees with the same uniquely named tips. For one estimate choose a score below. For several trees, choose whether to retain observed trees, prune taxa or cover a fraction of the sample. For new draws see [fitted distributions](tree-distributions.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Consensus, MCC and MAP](#point-estimates) · [HIPSTR](#hipstr-and-mrhipstr) · [Quartets](#quartet-search) | [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | `crpx_tree_summary_new()`, `crpx_tree_summary_estimate()` |
| [Diversity and support](#topology-frequencies-and-support) | [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | `crpx_tree_summary_diagnose()`, `crpx_tree_summary_feature_support()` |
| [Medoids](#medoids-and-distance-choice) · [Credible sets](#empirical-credible-sets) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) | `crpx_tree_space_medoids()`, `crpx_tree_space_credible_set()` |
| [MAST and KAST](#mast-and-kast) · [MAPminer](#mapminer-objective) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) | `crpx_tree_space_mast()`, `crpx_tree_space_kast()`, `crpx_tree_space_mapminer()` |
| [Shared rooting](#shared-rooting) | [treespace_rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h) | `crpx_tree_space_root_compact()` |

## Point estimates

`crpx_tree_summary_new()` creates an immutable snapshot with a common alphabetical taxon order. Its effective entry weight is integer multiplicity multiplied by an optional finite non-negative likelihood factor. For posterior MCMC draws, use multiplicity alone. Weighting again by the likelihood changes the target distribution.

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
| `CRPX_SUMMARY_EXTENDED` | Consider positive-support relationships in decreasing support order and retain those compatible with the relationships already selected. Lexical mask order resolves ties. The score is summed retained support. |
| `CRPX_SUMMARY_MAP` | Group identical observed topologies and select the most frequent. The score is its relative frequency. |
| `CRPX_SUMMARY_CCP_MAP` | Maximise the sum of log conditional division probabilities in the [CCD1 model](tree-distributions.md#conditional-clade-probabilities). The score is the log probability of the reconstructed topology. |
| `CRPX_SUMMARY_MCC` | Select an observed topology with the largest sum of log relationship supports. Binary rooted inputs use clades. Binary unrooted inputs use each non-trivial bipartition once, giving maximum bipartition credibility. |
| `CRPX_SUMMARY_HIPSTR` | Reconstruct the highest-credibility binary tree permitted by the observed directional-division graph. Recombination can produce a topology absent from the sample. The score is log credibility. |
| `CRPX_SUMMARY_MRHIPSTR` | First maximise the number of majority-supported relationships, then maximise log credibility. This lexicographic objective expresses majority preference without an arbitrary large numerical bonus. The returned numerical score is log credibility. |
| `CRPX_SUMMARY_QUARTET_OBSERVED` | Select the observed candidate with greatest weighted resolved-quartet agreement. The score is the expected agreeing-quartet count. |
| `CRPX_SUMMARY_QUARTET` | Start from that observed candidate and apply steepest-improvement binary NNI until a local optimum. The result can be absent from the original sample and is always logically unrooted; its score is expected resolved-quartet agreement. |

For [bipartitions without trees](tree-distributions.md#sampling-from-bipartitions-alone), use `crpx_tree_summary_new_from_bipartitions()` and `CRPX_SUMMARY_EXTENDED`. With complete trees, every relationship supported by more than half the total weight enters the extended consensus. The algorithm also checks compatibility for high-support relationships because projected data from different species sets can violate this property. To keep only a chosen support range, pass the corresponding compatible indices to `crpx_tree_summary_from_features()`.

Each returned tree owns its labels and retains every taxon. MAP, MCC and observed-quartet results preserve the selected sample's lengths and logical rootedness. Consensus may retain multifurcations. Consensus, CCD1 MAP and HIPSTR inherit the model's rootedness and produce topologies with missing lengths. To assign lengths afterwards see [fitting a tree to the sample](rooting.md#assigning-branch-lengths). Compare scores only within the same objective.

### HIPSTR and MrHIPSTR

For a rooted clade $C$ with marginal support $f(C)$, consider each observed binary division into $A$ and $B$. Give tips score zero and compute

$$
S(C)=\log f(C)+\max_{A\mathbin{\dot\cup}B=C}\{S(A)+S(B)\}.
$$

A missing required binary division gives `CRPX_ERROR_UNSUPPORTED`. MrHIPSTR ranks solutions by their number of majority relationships before using $S$ to break ties. With unrooted input, the common reference tip orients each split for this recurrence. The output remains unrooted. A [CCP model](tree-distributions.md#conditional-clade-probabilities) multiplies conditional division probabilities and can therefore give a different most probable tree.

### Quartet search

Reconstruction requires binary observations. `crpx_tree_summary_quartet_search()` limits the number of accepted nearest-neighbour interchanges (NNI). Set the limit to zero to continue to a local optimum. A false `local_optimum` flag means the search reached the limit before checking optimality. The search gives no global optimality guarantee.

Quartet agreement is invariant to rooting. `CRPX_SUMMARY_QUARTET` returns an unrooted tree and emits an INFO diagnostic for rooted input. The swaps carry forward the starting tree's node weights. Treat them as inherited annotations until you fit lengths on the reconstructed topology.

### Topology frequencies and support

Use `crpx_tree_summary_feature_count()` as the loop bound. `crpx_tree_summary_feature_words()` borrows a mask and `crpx_tree_summary_label()` identifies the taxon at each bit. `crpx_tree_summary_feature_log_support()` retains small positive probabilities that round to zero on the ordinary scale. `crpx_tree_summary_entry()` and `crpx_tree_summary_entry_weight()` give access to the original observations in the snapshot. The views last until `crpx_tree_summary_free()`.

`crpx_tree_summary_from_features()` constructs a topology from explicitly selected compatible relationships.

`crpx_tree_summary_diagnose(model, requested_coverage, &stats)` counts distinct topologies and reports the relative frequency of the most frequent one (`leading_frequency`). For normalised topology frequencies $p_t$, entropy is $H=-\sum_t p_t\log p_t$ in nats. The effective number of topologies is $\exp(H)$. The [credible set](#empirical-credible-sets) contains `credible_entries` distinct topologies and their combined frequency is `coverage`. Requesting one includes every positive-weight group even if a normalised weight underflows. Estimating the effective sample size of an MCMC chain also requires the temporal order of draws.

The summary stores each distinct mask and division in a hash table and checks all words on collisions. Sorted lists of feature IDs identify duplicate topologies. Sorting $U$ unique topologies by weight costs $O(U\log U)$. Cumulative frequencies allow an allocation-free binary search in $O(\log U)$ per diagnostic request. MAP reuses its cached winner. Consensus and reconstruction can require quadratic comparisons. Quartet scoring enumerates every four-tip subset per candidate.

- Margush and McMorris (1981), *Consensus n-trees*. Majority support and compatibility.
- [Baele et al. (2025)](https://doi.org/10.1093/bioinformatics/btaf488). HIPSTR reconstruction. Curupixa adapts the directional construction for unrooted samples and implements majority preference lexicographically.

## Sets of trees

| Method | Representative score | Current search |
| --- | --- | --- |
| Medoids | Fraction of total weight assigned to the cluster | PAM with a [choice of distances](#medoids-and-distance-choice). Zero `k` chooses up to two representatives. |
| MAST | Retained taxon count | Exact small-input enumeration; polynomial common-triple pair dynamic programming for larger binary inputs; bounded exhaustive fallback for multifurcations. |
| KAST | Kernel taxon count | Intersect every optimal subsolution; capped MAST witness output does not truncate the kernel calculation. |
| MAPminer | Projected modal probability | Exact small removal layers and warned reproducible multistart exchange search for larger layers. |
| Empirical credible set | Relative topology frequency | Group identical topologies and retain the most frequent up to the requested coverage. |

### Inputs, ownership and rootedness

Every collection entry must have the same uniquely named taxon set and the same logical rootedness as its collection. Labels are compared exactly and placed in lexical order in the result's `taxon_labels`. Trees default to rooted, including multifurcating roots. Declare unrooted interpretation when agreement should compare splits: use an explicit input annotation, a reader policy or the collection setter. The stored flag determines which agreement relationships are compared; it does not provide evidence of ancestry.

The implementation prepares descendant taxon sets in 64-bit words. For unrooted comparisons, each projected edge split is oriented away from the first retained taxon, and exact duplicates are removed. Thus a different storage root, a degree-two artificial root, and a reversed edge direction do not change a topology signature. Rooted comparisons retain directed descendant clades. Removing taxa contracts unary paths in either representation. Multifurcations remain unresolved; agreement means equality of the restricted topology, rather than compatibility with an arbitrary binary refinement.

Release the owned `crpx_tree_representatives` with `crpx_tree_representatives_free()`. Each call owns its masks, grouping tables and trees. Concurrent callers can share a read-only collection and release it after the calls return.

Full observed representatives preserve lengths, internal labels and node IDs. Restricted witnesses retain surviving labels and sum lengths along contracted paths. A missing segment leaves the contracted length missing. Root stem annotations follow the contracted root path. Kernel edge weights come from the source witness. These annotations describe individual trees. Estimate [support](#topology-frequencies-and-support) and [mean lengths](rooting.md#prepared-distribution-and-assignment) separately across the sample.

For medoids, credible sets and MAPminer, the weight of an entry equals its count times an optional finite non-negative likelihood factor. At least one weight must be positive. Normalising these weights to sum to one gives the contribution of each entry. For example, counts of 8 and 2 give contributions of 0.8 and 0.2. Supplying factors of 1 and 2 changes the weights to 8 and 4 and the contributions to 2/3 and 1/3.

### Results and work limits

`trees`, `scores` and `source_indices` have `count` entries. `retained` contains `count * taxa` byte flags in `taxon_labels` order. The row order gives the representative rank. Higher scores rank first; method-specific score meanings appear below. A source index identifies the original collection entry from which the returned topology was restricted; a kernel uses `SIZE_MAX` because it summarises all optimal agreement subtrees.

`exact` states whether the claimed global optimum or complete optimal subset layer was established. `converged` records completion of the relevant subset layer, or attainment of a medoid local optimum. For multiple medoids, convergence establishes only a PAM local optimum, and `exact` remains false. `truncated` states that the output cap omitted eligible results, or that a binary MAST witness list is not certified to enumerate the entire optimum DAG. An exact search can return a truncated list of optima; these are different limitations.

An omitted options structure uses at most 1,000,000 subset/candidate evaluations and retains at most 1024 output rows; medoids return `k` rows instead. MAPminer uses exact layers of at most 4096 subsets and otherwise defaults to eight reproducible exchange-search starts. Set `max_evaluations` and `max_results` explicitly for a reproducible larger search. A usable partial result emits a warning through the diagnostic handler. An operation that cannot establish any usable result returns a recoverable error.

### Medoids and distance choice

`crpx_tree_space_medoids()` selects observed trees. Choose `options.medoid_distance` independently of the observation weights. With null options or `CRPX_MEDOID_DEFAULT`, the library warns once and uses RF. Selecting RF explicitly suppresses this warning. An unavailable distance or invalid input returns an error. For example, missing lengths cause a patristic comparison to fail.

| Suffix after `CRPX_MEDOID_` | Coordinates or cost | Uses branch lengths |
| --- | --- | --- |
| `RF` | Count different rooted clades or unrooted splits | No |
| `WEIGHTED_RF`, `BRANCH_SCORE` | Absolute or Euclidean difference in lengths of corresponding edges including terminal edges | Yes |
| `PATH_EDGES`, `PATRISTIC` | Euclidean difference in pairwise path distances | Only `PATRISTIC` |
| `COPHENETIC_TOPOLOGY`, `COPHENETIC_LENGTH` | [Shared paths](distances.md#cophenetic-distances) from the root or all reference tips | Only `COPHENETIC_LENGTH` |
| `TRIPLET`, `QUARTET` | Count disagreements including a resolution versus a polytomy | No |
| `SPLIT_ASSIGNMENT` | Minimum total split matching cost with a penalty for unmatched splits | No |
| `DSPR` | Mean of the two directions of the [greedy dSPR approximation](distances.md#greedy-dspr-and-hdist-conventions) in a common taxon order | No |
| `CUSTOM` | Supply `custom_distance` and optional worker-owned `distance_state` | Callback determines this |

Length comparisons require complete non-negative branch lengths in comparable units. To compare relative lengths use [normalised copies](rooting.md#assigning-branch-lengths). Triplets require rooted input. Quartets, assignment and dSPR compare unrooted relationships. Other built-ins follow the logical flag. For custom distances, the callback receives the original trees once per unordered pair. Supply a symmetric, finite, non-negative dissimilarity with zero diagonal.

For normalised observation weights $p_i$ and proposed medoids $M$, `objective` is $\sum_i p_i\min_{j\in M}d(T_i,T_j)$. PAM first adds the candidate giving the smallest cost at each step, then takes the best improving exchange until convergence or the evaluation limit. Ties use entry order and each medoid assigns itself. Each `scores[j]` is the sum of contributions assigned to cluster $j$. Results are ranked by this fraction and `assignments[i]` indexes the ranked result. Together the clusters have `coverage` one.

Identical distance rows share one eligible candidate. The same topology can therefore supply several representatives when its lengths differ. Set `k=0` for up to two representatives. Larger choices must fit the number of distinct rows. For $N$ entries, preparation stores $N^2$ distances and temporary per-tree indices. Path, cophenetic and quartet indices can require quadratic space in the number of tips per entry. A candidate evaluation takes $O(Nk)$ time. One medoid is exact with a complete search. For multiple medoids PAM finds a local optimum.

```c
#include <curupixa/phylogenetics.h>

crpx_status leading_medoid (const crpx_tree_space *space, size_t *entry, double *fraction)
{
  crpx_tree_representatives *result = NULL;
  /* Use counts for observations and edge counts for shared paths. */
  crpx_representative_options options = {.medoid_distance = CRPX_MEDOID_COPHENETIC_TOPOLOGY};
  crpx_status status = crpx_tree_space_medoids (space, 0, NULL, &options, &result);
  if (status == CRPX_OK) {
    *entry = result->source_indices[0];  /* Index of the observed tree. */
    *fraction = result->scores[0];       /* Share assigned to the largest cluster. */
  }
  crpx_tree_representatives_free (result);
  return status;
}
```

- [Schubert and Rousseeuw (2021)](https://doi.org/10.1016/j.is.2021.101804) describe PAM exchange methods. Tree medoids evaluate the full weighted cost. The [generic k-medoids API](graphs.md) implements FastPAM1.

### MAST and KAST

In exhaustive mode, `crpx_tree_space_mast()` searches retained taxon sets from largest to smallest. Each candidate projects the precomputed split vectors and checks exact agreement across every input topology. Once it finds an agreeing set, it completes that entire taxon-count layer. The returned trees are maximum agreement subtrees when `exact=true`; `scores[i]` gives the retained taxon count and `coverage` is one. Tied retained sets are returned separately, subject to the output cap.

`crpx_tree_space_kast()` intersects the retained taxa across all maximum agreement subtrees in the completed optimal layer, including solutions omitted by the output cap. The output tree is their kernel agreement subtree. The kernel can contain fewer taxa than any MAST and can even be empty. An empty kernel is returned as an empty tree with score zero.

Small problems, up to `exhaustive_taxa_limit` taxa (default 16), use retained-subset enumeration to return the complete tied list when the output cap permits. Multifurcating inputs also use this bounded exponential fallback.

For larger binary inputs a dynamic programme solves taxon pairs using rooted triples shared by all trees. For a pair `(a,b)`, the independent sides are defined by the triples `ax|b` and `by|a` common to every tree. Each side takes its maximum subsolution; tied kernels intersect before the two disjoint sides unite. Pairs are processed in increasing component size in the first input tree, ensuring dependencies are already computed. This follows the binary recurrence underlying Swenson et al.'s kernel construction.

For unrooted input, each retained taxon is considered as an anchor. Storage-orientation LCAs identify the three-terminal median of `(a,b,anchor)` and the component towards each terminal. These components define common rooted triples without declaring a biological root. Maximising over anchors covers every unrooted optimum; intersecting all global tied kernels preserves taxa present in every unrooted MAST. The implementation stops checking further sample trees for a pair once both common sides contain only their mandatory terminal. This can save substantial work in dispersed tree collections.

Binary preparation takes at most `O(samples * taxa² * height)` work per anchor; the pair recurrence takes `O(taxa³ * words)` work, with `words=ceil(taxa/64)`, and retains `O(taxa² * words)` scratch. Unrooted input repeats this for each anchor. The evaluation budget counts solved pair states; preparing common component masks for an anchor is additional polynomial work and is not a wall-clock deadline. Identical full topologies take a direct agreement path without building the pair table. The polynomial method returns a bounded collection of distinct witnesses from the optimal-solution DAG, with `truncated=true` whenever completeness of the witness list is not established. The exact KAST is computed from all tied subsolutions and does not depend on which witnesses were returned.

A work-limited MAST search can return candidates with `exact=false`; their maximality has not been proved. KAST instead returns `CRPX_ERROR_CONVERGENCE` before an incomplete kernel could be mistaken for the intersection of all optima.

- Finden and Gordon (1985), *Obtaining common pruned trees*, Journal of Classification 2:255–276: maximum agreement subtrees.
- Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*, IEEE/ACM TCBB 9:1023–1030: kernels across tied MASTs and the ambiguity hidden by choosing one witness.

### MAPminer objective

`crpx_tree_space_mapminer()` searches removal counts from zero to `maximum_removed`. For each retained taxon set, sum the normalised weights of trees that become identical after pruning. The largest such sum is the relative frequency of the modal restricted topology. The argument `minimum_frequency` in $(0,1]$ sets the required frequency of this single topology. The search stops at the first removal count meeting the threshold and returns the best sets at that count, including tied modal topologies. Since the returned groups can overlap, `coverage` is undefined (`NAN`).

Set `protected_taxa` to preserve specified labels; the flags follow the result's lexical label order. If the frequency threshold is unattainable within the requested removal range, the function returns the best results from the largest permitted removal count. Check `objective` against `minimum_frequency` to distinguish this outcome. A budget limit can return a usable candidate with `exact=false`, but cannot establish that its removal count is minimal.

Pruning acts on trees inferred with the full taxon set. The score sums the probabilities of trees that project to the same topology. Several retained sets can have the same optimal score.

Layers with at most `max_exact_subsets` candidate removal sets (default 4096) are searched exhaustively. Larger layers use a reproducible multistart one-for-one exchange search: the first start extends the preceding layer's best removal set, and further starts use local deterministic SplitMix schedules. Each pass considers swapping a removed taxon with an unprotected retained taxon and accepts the best strict improvement. `search_restarts` defaults to eight; all candidate evaluations count towards the total work limit.

The heuristic fallback emits a warning and sets `exact=false`, because local optima cannot establish the globally smallest removal count. Protected taxa are excluded from combination generation, so skipped invalid subsets cannot evade the evaluation budget.

Cranston and Rannala used Metropolis–Hastings and threshold accepting for this pruning objective. Curupixá uses exhaustive enumeration or exchanges, depending on the number of candidate sets.

- Cranston and Rannala (2007), *Summarizing a Posterior Distribution of Trees Using Agreement Subtrees*, Systematic Biology 56:578–590, doi:[10.1080/10635150701485091](https://doi.org/10.1080/10635150701485091).

### Empirical credible sets

`crpx_tree_space_credible_set()` groups identical observed topologies, adds their normalised weights and orders them by decreasing relative frequency. Equal frequencies use the earliest original entry. The argument `requested_coverage` in $(0,1]$ sets the minimum combined frequency of the returned topologies. The function takes the shortest prefix reaching it.

For example, with counts 60, 25 and 15, requesting 0.80 returns two trees. Their `scores` are 0.60 and 0.25. Both `coverage` and `objective` are 0.85. With `max_results=1`, only the first tree is returned, `coverage` is 0.60 and `truncated` is true. A warning reports the cap. All frequencies refer to observed topologies.

## Shared rooting

`crpx_tree_summary_orient()` returns a rooted clone for a calculation requiring a fixed orientation. With unrooted data it puts the root on the terminal edge of the first taxon in the fitted order. The terminal edge selects the direction in which to read the other splits. Only non-trivial splits contribute to unrooted credibility.

`crpx_tree_space_root_compact()` copies the collection and roots each copy on the terminal edge of the same reference taxon. The returned collection preserves labels and weights. The function warns if the inputs already have biological roots. Release the result with `crpx_tree_space_free()`.

Compactness alone cannot distinguish pendant reference tips. Every unrooted non-trivial split has exactly one side excluding any fixed anchor, giving a bijection to oriented clades. Apart from the shared all-but-anchor root clade, the number of distinct clades is therefore the same for every pendant anchor. The function reports this degeneracy and selects a caller-specified reference tip or the alphabetical first tip. This criterion compares terminal edges only. Inferring a biological root requires additional information. The [root-selection guide](rooting.md#root-selection-from-branch-lengths) describes midpoint, minimum-variance and MAD criteria when branch information is available.
