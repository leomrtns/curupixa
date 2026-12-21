# `tree_representatives.h`
Include `<curupixa/tree_representatives.h>` and link `curupixa::phylogenetics`. The umbrella `<curupixa/phylogenetics.h>` also exposes these methods. This header provides collections of representative trees, agreement subtrees and posterior-supported skeletons. Point summaries and fitted generative distributions are documented with their own headers.

## Inputs, ownership and rootedness
Every collection entry must have the same uniquely named taxon set and the same logical rootedness as its collection. Labels are compared exactly and placed in lexical order in the result's `taxon_labels`. Trees default to rooted, including multifurcating roots. Declare unrooted interpretation when agreement should compare splits: use an explicit input annotation, a reader policy or the collection setter. The stored flag determines which agreement relationships are compared; it does not provide evidence of ancestry.

The implementation prepares descendant taxon sets in 64-bit words. For unrooted comparisons, each projected edge split is oriented away from the first retained taxon, and exact duplicates are removed. Thus a different storage root, a degree-two artificial root, and a reversed edge direction do not change a topology signature. Rooted comparisons retain directed descendant clades. Removing taxa contracts unary paths in either representation. Multifurcations remain unresolved; agreement means equality of the restricted topology, rather than compatibility with an arbitrary binary refinement.

Successful calls return an owned `crpx_tree_representatives`; release it with `crpx_tree_representatives_free()`. Its trees contain labels and topology, with no branch lengths or inherited node-support labels. The result retains no input pointers. Concurrent callers can share a read-only collection; all masks, grouping tables and output trees belong to the individual call.

For medoids, credible sets and MAPminer, entry mass is its integer collection multiplicity multiplied by an optional finite non-negative likelihood factor. Omit the factors to use multiplicity alone. The total mass must be positive. Factors are rescaled before multiplication and normalised without expanding repeated samples. A posterior MCMC sample already represents posterior probability through multiplicity; multiplying by likelihood again generally changes the target distribution. Likelihood factors are an explicit caller choice.

## Results and work limits
`trees`, `scores`, `masses` and `source_indices` have `count` entries. `retained` contains `count * taxa` byte flags in `taxon_labels` order. The row order gives the representative rank. Higher scores rank first; method-specific score meanings appear below. A source index identifies the original collection entry from which the returned topology was restricted; a kernel uses `SIZE_MAX` because it summarises all optimal agreement subtrees.

`exact` states whether the claimed global optimum or complete optimal subset layer was established. `converged` records completion of the relevant subset layer, or attainment of a medoid local optimum. For multiple medoids, convergence establishes only a PAM local optimum, and `exact` remains false. `truncated` states that the output cap omitted eligible results, or that a binary MAST witness list is not certified to enumerate the entire optimum DAG. An exact search can return a truncated list of optima; these are different limitations.

An omitted options structure uses at most 1,000,000 subset/candidate evaluations and retains at most 1024 output rows; medoids return `k` rows instead. MAPminer uses exact layers of at most 4096 subsets and otherwise defaults to eight reproducible exchange-search starts. Set `max_evaluations` and `max_results` explicitly for a reproducible larger search. Limits on expensive combinatorial searches are part of the public contract. A usable partial result emits a warning through the diagnostic handler. An operation that cannot establish any usable result returns a recoverable error.

## Weighted medoids
`crpx_tree_space_medoids()` uses exact RF distances, with rooted or unrooted semantics supplied by the collection. Set `k=0` to select up to two distinct topology representatives; explicit `k` must not exceed the number of unique topologies. Duplicate topologies are eligible only once as medoids, but all original entries contribute their mass to assignments.

The objective is the weighted mean distance from a sampled tree to its closest medoid. Deterministic BUILD selects initial medoids, followed by best-improvement PAM swaps. Ties use input-entry order, and a medoid assigns itself. The algorithm minimises a weighted objective directly, so compacting a highly repeated topology does not silently reduce its importance. This implementation evaluates full weighted swap costs; it does not claim the FastPAM1 acceleration used by the separate generic `kmedoids.h` interface.

Each output score and mass is the probability mass assigned to that cluster. Outputs are ranked by decreasing cluster mass; `assignments` maps every original entry to its ranked representative. `objective` is the weighted mean RF distance and `covered_mass` is one. A distance matrix requires quadratic storage in the number of entries. Preparation and topology deduplication avoid expanding integer multiplicities.

```c
crpx_tree_representatives *representatives = NULL;
crpx_status status = crpx_tree_space_medoids(space, 0, NULL, NULL, &representatives);
if (status == CRPX_OK) {
  /* representatives->trees[0] represents representatives->masses[0] of the sample. */
  crpx_tree_representatives_free(representatives);
}
```

The objective and exchange procedure follow PAM; see Schubert and Rousseeuw (2021), *Fast and eager k-medoids clustering: O(k) runtime improvement of the PAM, CLARA, and CLARANS algorithms*, doi:[10.1016/j.is.2021.101804](https://doi.org/10.1016/j.is.2021.101804).

## MAST and KAST
`crpx_tree_space_mast()` searches retained taxon sets from largest to smallest. Each candidate projects the precomputed split vectors and checks exact agreement across every input topology. Once it finds an agreeing set, it completes that entire taxon-count layer. The returned trees are maximum agreement subtrees when `exact=true`; score is retained taxon count, and mass is one. Tied retained sets are returned separately, subject to the output cap.

`crpx_tree_space_kast()` intersects the retained taxa across **all** maximum agreement subtrees in the completed optimal layer, including solutions omitted by the output cap. The output tree is their kernel agreement subtree. The kernel can contain fewer taxa than any MAST and can even be empty. An empty kernel is returned as an empty tree with score zero.

Small problems, up to `exhaustive_taxa_limit` taxa (default16), use retained-subset enumeration to return the complete tied list when the output cap permits. Multifurcating inputs also use this bounded exponential fallback. For larger binary inputs, the implementation instead uses a polynomial common-triple pair dynamic programme. For a pair `(a,b)`, the independent sides are defined by the triples `ax|b` and `by|a` common to every tree. Each side takes its maximum subsolution; tied kernels intersect before the two disjoint sides unite. Pairs are processed in increasing component size in the first input tree, ensuring dependencies are already computed. This follows the binary recurrence underlying Swenson et al.'s kernel construction.

For unrooted input, each retained taxon is considered as an anchor. Storage-orientation LCAs identify the three-terminal median of `(a,b,anchor)` and the component towards each terminal. These components define common rooted triples without declaring a biological root. Maximising over anchors covers every unrooted optimum; intersecting all global tied kernels preserves taxa present in every unrooted MAST. The implementation stops checking further sample trees for a pair once both common sides contain only their mandatory terminal. This can save substantial work in dispersed tree collections.

Binary preparation takes at most `O(samples * taxa² * height)` work per anchor; the pair recurrence takes `O(taxa³ * words)` work, with `words=ceil(taxa/64)`, and retains `O(taxa² * words)` scratch. Unrooted input repeats this for each anchor. The evaluation budget counts solved pair states; preparing common component masks for an anchor is additional polynomial work and is not a wall-clock deadline. Identical full topologies take a direct agreement path without building the pair table. The polynomial method returns a bounded collection of distinct witnesses from the optimal-solution DAG, with `truncated=true` whenever completeness of the witness list is not established. The exact KAST is computed from all tied subsolutions and does not depend on which witnesses were returned.

A work-limited MAST search can return candidates with `exact=false`; their maximality has not been proved. KAST instead returns `CRPX_ERROR_CONVERGENCE` before an incomplete kernel could be mistaken for the intersection of all optima.

References: Finden and Gordon (1985), *Obtaining common pruned trees*, Journal of Classification 2:255–276; Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*, IEEE/ACM Transactions on Computational Biology and Bioinformatics 9:1023–1030. The latter paper explains why choosing one arbitrary MAST can conceal substantial ambiguity.

## MAPminer objective
`crpx_tree_space_mapminer()` searches removal counts from zero to `maximum_removed`. For a retained taxon set, identical restricted topologies are grouped and their original masses are summed. The modal group mass is the projected MAP probability. The search stops at the first completely searched removal count whose best projected modal mass reaches `target`; it returns the highest-scoring retained sets at that removal count. Tied modal topologies on the same retained set are also eligible results.

Set `protected_taxa` to preserve specified labels; the flags follow the result's lexical label order. If the probability target is unattainable within the requested removal range, the function returns the best results from the largest permitted removal count. Check `objective` against `target` to distinguish this outcome. A budget limit can return a usable candidate with `exact=false`, but cannot establish that its removal count is minimal.

The method preserves all original taxon data during initial phylogenetic inference and only projects the resulting tree sample. Its mass is the summed probability of complete projected topologies, rather than a product of marginal clade supports. Several retained sets can have the same optimal score. Layers with at most `max_exact_subsets` candidate removal sets (default4096) are searched exhaustively. Larger layers use a reproducible multistart one-for-one exchange search: the first start extends the preceding layer's best removal set, and further starts use local deterministic SplitMix schedules. Each pass considers swapping a removed taxon with an unprotected retained taxon and accepts the best strict improvement. This avoids requiring an exhaustive scan of every four- or five-taxon removal set in an 85-taxon sample. `search_restarts` defaults to eight; all candidate evaluations count towards the total work limit. The heuristic fallback emits a warning and sets `exact=false`, because local optima cannot establish the globally smallest removal count. Protected taxa are excluded from combination generation, so skipped invalid subsets cannot evade the evaluation budget.

This implements the original posterior-supported pruning objective with a different search strategy from the paper's Metropolis–Hastings optimiser and threshold accepting. The public result distinguishes a proved optimum from a usable bounded or heuristic result.

Reference: Cranston and Rannala (2007), *Summarizing a Posterior Distribution of Trees Using Agreement Subtrees*, Systematic Biology 56:578–590, doi:[10.1080/10635150701485091](https://doi.org/10.1080/10635150701485091).

## Empirical credible sets
`crpx_tree_space_credible_set()` groups exact topology duplicates using a hash index with exact bit-vector collision checks. It orders groups by decreasing mass and retains the smallest deterministic prefix reaching `target`. Equal masses use the earliest original source index. The last selected topology can cause the covered mass to exceed the target. This is an empirical ranked credible set, with a deterministic tie convention; it is not a CCD-based credible set over previously unseen topologies.

Scores and masses are merged topology probabilities. `covered_mass` reports the mass actually returned. If the result cap prevents reaching the target, `truncated=true` and a warning is emitted. A credible set describes sampled topology mass; it neither measures MCMC autocorrelation nor establishes that one topology is a sufficient summary for a downstream calculation.
