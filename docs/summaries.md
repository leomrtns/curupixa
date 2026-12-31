# Consensus and representative trees

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Use one [collection](trees.md#newick-and-nexus) of trees with the same uniquely named tips. To summarise the whole sample by one topology, choose an objective below. To preserve differences within the sample, select [several representatives](#sets-of-trees). For new draws see [fitted distributions](tree-distributions.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Consensus, MCC and MAP](#point-estimates) · [HIPSTR](#hipstr-and-mrhipstr) · [Quartets](#quartet-search) | [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | `crpx_tree_summary_new()`, `crpx_tree_summary_build_tree()` |
| [Diversity and support](#topology-frequencies-and-support) | [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | `crpx_tree_summary_diagnose()`, `crpx_tree_summary_feature_support()` |
| [Medoids](#medoids-and-distance-choice) · [Credible sets](#empirical-credible-sets) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) | `crpx_tree_space_find_medoids()`, `crpx_tree_space_select_credible_set()` |
| [MAST and KAST](#mast-and-kast) · [MAPminer](#mapminer-objective) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h) | `crpx_tree_space_find_mast()`, `crpx_tree_space_find_kast()`, `crpx_tree_space_find_mapminer_subtrees()` |
| [Shared rooting](#shared-rooting) | [treespace_rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h) | `crpx_tree_space_root_at_reference_tip()` |

## Point estimates

To report one tree, first decide whether it must appear in the sample. You can choose the most frequent observed topology, find an observed tree whose individual relationships have high support, or assemble a new topology from relationships across trees.

`crpx_tree_summary_new()` creates an immutable snapshot in alphabetical taxon order. Each entry's weight equals its integer multiplicity times an optional finite non-negative likelihood factor. At least one weight must be positive. For posterior draws from a Markov chain, use multiplicities alone. Weighting again by likelihood changes the target distribution.

```c
#include <curupixa/phylogenetics.h>

crpx_status extended_consensus (const crpx_tree_space *space, crpx_tree **out, double *score)
{
  crpx_tree_summary *model = NULL;
  *out = NULL;
  /* NULL uses multiplicities alone. Reuse the model to try other methods. */
  crpx_status status = crpx_tree_summary_new (space, NULL, &model);
  if (status == CRPX_OK)
    status = crpx_tree_summary_build_tree (model, CRPX_SUMMARY_EXTENDED, out, score);
  crpx_tree_summary_free (model);  /* The caller frees *out with crpx_tree_free(). */
  return status;
}
```

Check `crpx_tree_summary_is_rooted()` to choose how to interpret a relationship. `crpx_tree_summary_taxa()` gives the number of tip positions in its bit vector. `crpx_tree_summary_entries()` counts stored trees, including repeated topologies. A summary built only from bipartitions has zero tree entries.

A rooted clade contains all tips descended from a node. Cutting an unrooted edge divides the complete tip set into two groups (a split). Store the group excluding the first taxon in alphabetical order, our [reference tip](#shared-rooting). Both directions of the same edge then give the same group. Assign one bit to each taxon, packed into 64-bit words.

A clade is non-trivial when it contains at least two tips and excludes at least one. A non-trivial split has at least two tips on each side.

To measure support for a clade or split, sum the weights of trees containing it and divide by total tree weight. Count each relationship once per tree, including a split represented by both children of a binary storage root. For example, two occurrences among three equally weighted trees give support $2/3$. For the extended consensus in the example, the score adds these fractions over the retained non-trivial relationships and may exceed one.

| Method passed to `crpx_tree_summary_build_tree()` | Objective and output |
| --- | --- |
| `CRPX_SUMMARY_EXTENDED` | Start with the most strongly supported clades or splits. In decreasing order of positive support, add each relationship that can coexist with all previous choices in one tree. Break ties by bit pattern. Return the sum of retained supports. |
| `CRPX_SUMMARY_MAP` | Select the most frequent observed topology and report its relative frequency. In a posterior sample this estimates the maximum a posteriori (MAP) topology. |
| `CRPX_SUMMARY_CCP_MAP` | Find the most probable binary topology under the [conditional clade distribution (CCD1)](tree-distributions.md#conditional-clade-probabilities). Add the log probabilities of the child divisions given their parents. Return this log probability. |
| `CRPX_SUMMARY_MCC` | For binary observations, select the observed topology with maximum clade credibility (MCC), or maximum split credibility on unrooted trees. Return the sum of the natural logarithms of non-trivial clade or split supports. |
| `CRPX_SUMMARY_HIPSTR` | Maximise the same log credibility over all binary trees assembled from observed divisions. The optimum can be absent from the sample. |
| `CRPX_SUMMARY_MRHIPSTR` | First maximise the number of relationships supported by more than half the weight, then maximise log credibility. Return log credibility. |
| `CRPX_SUMMARY_QUARTET_OBSERVED` | Select the observed tree with the largest mean number of resolved four-tip relationships in agreement with a tree drawn from the weighted sample. Return that mean. |
| `CRPX_SUMMARY_QUARTET` | Start from that observed tree and exchange neighbouring subtrees until no exchange improves the same score. Return the mean agreement and an unrooted tree. |

With complete trees, each relationship supported by more than half the total weight belongs to the extended consensus. Such relationships are mutually compatible because any two must occur together in at least one tree. For [bipartitions without trees](tree-distributions.md#sampling-from-bipartitions-alone), use `crpx_tree_summary_new_from_bipartitions()` and `CRPX_SUMMARY_EXTENDED`. When different sets of species underlie the supports, even two apparent majorities may conflict. Compatibility is therefore checked throughout.

To select only relationships in a given support range, pass compatible indices to `crpx_tree_summary_build_tree_from_features()`. To change the order of consideration, pass one priority per relationship to `crpx_tree_summary_build_greedy_consensus()`. Higher priorities come first. The score still sums the retained supports.

Each returned tree owns its labels and retains every taxon. MAP, MCC and observed-quartet results preserve the selected sample's lengths and logical rootedness. Consensus may retain multifurcations. Consensus, CCD1 MAP and HIPSTR inherit the model's rootedness and produce topologies with missing lengths. To assign lengths afterwards see [fitting a tree to the sample](rooting.md#assigning-branch-lengths). Compare scores only within the same objective.

### HIPSTR and MrHIPSTR

Highest Independent Posterior Subtree Reconstruction (HIPSTR) searches over combinations of observed binary divisions. For instance, two sampled trees can share a clade but resolve it differently. Either resolution can be combined with an observed arrangement outside that clade. This restricts the search to subdivisions seen in the data while permitting new combinations.

For a rooted clade $C$ with marginal support $f(C)$, consider each observed division into disjoint groups $A$ and $B$. Give tips score zero. Start with the smallest clades and compute

$$
S(C)=\log f(C)+\max_{A\mathbin{\dot\cup}B=C}\{S(A)+S(B)\}.
$$

If no combination of observed binary divisions resolves the entire tree, the call returns `CRPX_ERROR_UNSUPPORTED`. The majority-rule variant (MrHIPSTR) first counts majority relationships and uses $S$ to break ties. For unrooted input, use the same [reference tip](#shared-rooting) throughout to orient splits. The result remains unrooted. A model of [conditional clade probabilities](tree-distributions.md#conditional-clade-probabilities) scores how often each particular division occurs given the parent clade. That objective may favour a different topology.

### Quartet search

For every subset of four taxa, two trees agree if both resolve the same pair against the other pair. An unresolved quartet contributes zero to the agreement count. Use `CRPX_SUMMARY_QUARTET_OBSERVED` to compare only observed candidates. For a wider search supply binary observations. Each step takes the nearest-neighbour interchange (NNI) with the largest improvement in weighted mean agreement.

With `crpx_tree_summary_optimise_quartets_nni()`, set a limit on accepted interchanges or pass zero to continue to a local optimum. A false `local_optimum` means the limit was reached before checking optimality. Even a local optimum can have a lower score than a more distant topology.

Quartet agreement is invariant to rooting. `CRPX_SUMMARY_QUARTET` returns an unrooted tree and emits an informational message for rooted input. Each branch length stays attached to its original node ID during swaps. Treat those lengths as inherited annotations until you fit the reconstructed topology.

### Topology frequencies and support

In the API, a feature means a non-trivial clade or split. Loop from zero to `crpx_tree_summary_feature_count()` with a strict less-than test. Read each group's tip count with `crpx_tree_summary_feature_size()`, its packed bits with `crpx_tree_summary_feature_words()` and its weighted frequency with `crpx_tree_summary_feature_support()`. `crpx_tree_summary_label()` identifies the taxon at each bit. `crpx_tree_summary_feature_log_support()` retains small positive frequencies that round to zero on the ordinary scale. The masks, labels and original tree views from `crpx_tree_summary_entry()` remain valid until `crpx_tree_summary_free()`. Use `crpx_tree_summary_entry_weight()` to retrieve their weights.

To look up a tip by name, use `crpx_tree_summary_find_label_index()`. An unknown name gives `SIZE_MAX`. To select an entry by cumulative weight in input order, pass a quantile $q$ with $0 \le q < 1$ to `crpx_tree_summary_find_entry_by_quantile()`. The first entry whose cumulative weight exceeds $q$ times the total weight is selected. Its optional log frequency combines the weights of every entry with the same topology.

Entries with identical non-trivial clades or splits form one topology group, irrespective of branch lengths.

`crpx_tree_summary_diagnose(model, requested_coverage, &stats)` counts distinct topologies and reports the relative frequency of the most frequent one (`leading_frequency`). For normalised topology frequencies $p_t$, entropy is $H=-\sum_t p_t\log p_t$ in nats. The effective number of topologies is $\exp(H)$. The [credible set](#empirical-credible-sets) contains `credible_entries` distinct topologies and their combined frequency is `coverage`. Setting `requested_coverage = 1` includes every positive-weight group even if a normalised weight underflows. To estimate the effective sample size of Markov chain Monte Carlo (MCMC) draws, you also need their temporal order.

The summary stores each distinct mask and division in a hash table and checks all words on collisions. Sorted lists of feature IDs identify duplicate topologies. Sorting $U$ unique topologies by weight costs $O(U\log U)$. Cumulative frequencies allow an allocation-free binary search in $O(\log U)$ per diagnostic request. MAP reuses its cached winner. Consensus and reconstruction can require quadratic comparisons. Quartet scoring enumerates every four-tip subset per candidate.

- Margush and McMorris (1981), *Consensus n-trees*. Majority support and compatibility.
- [Baele et al. (2025)](https://doi.org/10.1093/bioinformatics/btaf488). HIPSTR reconstruction. For unrooted samples, Curupixá orients splits from a reference tip. MrHIPSTR breaks ties in the number of majority relationships by maximising log credibility.

## Sets of trees

| Method | Representative score | Current search |
| --- | --- | --- |
| Medoids | Fraction of total weight assigned to the cluster | Partitioning around medoids (PAM) with a [choice of distances](#medoids-and-distance-choice). Zero `k` chooses up to two representatives. |
| Maximum agreement subtree (MAST) | Number of retained taxa | Enumerate small subsets or solve larger binary problems using shared rooted triples. Bound exhaustive work on multifurcations. |
| Kernel agreement subtree (KAST) | Number of taxa present in every MAST | Intersect all tied solutions, including those omitted from the returned MAST list. |
| MAPminer | Relative frequency of the most common topology after pruning | Enumerate small problems. For larger problems try repeated exchanges from reproducible starting sets and emit a warning. |
| Empirical credible set | Relative topology frequency | Group identical topologies and retain the most frequent up to the requested coverage. |

### Inputs, ownership and rootedness

Use collections with the same unique taxon names and the same logical rootedness throughout. The result's `taxon_labels` contains the names in lexical order. By default even a tree with a multifurcating root is rooted. To compare unrooted splits declare unrooted input with an annotation, a reader policy or the collection setter.

After restricting each tree to selected taxa, compare the remaining rooted clades or unrooted splits. For each split, store the side excluding the first remaining taxon, one bit per taxon in 64-bit words. Discard duplicate splits. Changing the storage root or reversing an edge then leaves the result unchanged. Contract unary paths but preserve unresolved branching. Agreement requires identical topologies after restriction. Two trees compatible only after resolving a multifurcation fail this test.

Release the owned `crpx_tree_representatives` with `crpx_tree_representatives_free()`. Each call owns its masks, grouping tables and trees. Concurrent callers can share a read-only collection and release it after the calls return.

A representative copied from the full sample preserves lengths, internal labels and node IDs. Pruned trees keep surviving labels and add lengths along contracted paths. A missing segment leaves the contracted length missing. Root stem annotations follow the contracted root path. Kernel lengths come from one source tree. Estimate [support](#topology-frequencies-and-support) and [mean lengths](rooting.md#prepared-distribution-and-assignment) separately across the sample.

For medoids, credible sets and MAPminer, the weight of an entry equals its count times an optional finite non-negative likelihood factor. At least one weight must be positive. Normalising these weights to sum to one gives the contribution of each entry. For example, counts of 8 and 2 give contributions of 0.8 and 0.2. Supplying factors of 1 and 2 changes the weights to 8 and 4 and the contributions to 2/3 and 1/3.

### Results and work limits

`trees`, `scores` and `source_indices` each contain `count` entries, ranked with higher scores first. `retained` contains `count * taxa` byte flags in `taxon_labels` order. A source index identifies the entry from which a representative was copied or pruned. For a kernel, `SIZE_MAX` signifies that the result summarises all maximum agreement subtrees.

Read `exact` to check whether the search established the optimum or completed all subsets of the relevant size. `converged` indicates completion at that size or a local optimum for medoids. For multiple medoids a local optimum leaves `exact` false. `truncated` indicates that a cap excluded results or that the returned agreement subtrees may omit other optimal solutions. Even when the optimum size is exact, the list can be incomplete.

With default options, allow up to 1,000,000 evaluations of subsets or candidates and retain up to 1,024 rows. Medoids return `k` rows. MAPminer checks all subsets for a given removal count if there are at most 4,096. Otherwise it tries eight reproducible starting sets. Set `max_evaluations` and `max_results` for larger searches. A usable partial result generates a warning. If there is no usable result, check the error status.

### Medoids and distance choice

A medoid is an observed tree chosen to represent its cluster. `crpx_tree_space_find_medoids()` minimises the weighted mean distance to the nearest representative. Choose the distance in `options.medoid_distance` independently of the observation weights. Omission or `CRPX_MEDOID_DEFAULT` gives a warning and uses Robinson–Foulds distance (RF). Selecting RF explicitly suppresses this warning. An unavailable distance or invalid input returns an error.

| Suffix after `CRPX_MEDOID_` | Coordinates or cost | Uses branch lengths |
| --- | --- | --- |
| `RF` | Count different rooted clades or unrooted splits | No |
| `WEIGHTED_RF`, `BRANCH_SCORE` | Absolute or Euclidean difference in lengths of corresponding edges including terminal edges | Yes |
| `PATH_EDGES`, `PATRISTIC` | Euclidean difference in pairwise path distances | Only `PATRISTIC` |
| `COPHENETIC_TOPOLOGY`, `COPHENETIC_LENGTH` | [Shared paths](distances.md#cophenetic-distances) from the root or all reference tips | Only `COPHENETIC_LENGTH` |
| `TRIPLET`, `QUARTET` | Count disagreements including a resolution versus a polytomy | No |
| `SPLIT_ASSIGNMENT` | Minimum total split matching cost with a penalty for unmatched splits | No |
| `DSPR` | Mean of the two directions of the [greedy subtree pruning and regrafting distance (dSPR)](distances.md#greedy-dspr-and-hdist-conventions) in a common taxon order | No |
| `CUSTOM` | Supply `custom_distance` and optional worker-owned `distance_state` | Callback determines this |

Length comparisons preserve non-negative edges in the supplied units and fill a missing edge with one unit, with a warning. In unrooted comparisons, each missing half at a binary storage root receives half a unit. The returned medoid retains its original annotations. To compare relative lengths use [normalised copies](rooting.md#assigning-branch-lengths). Triplets require rooted input. Quartets, assignment and dSPR compare unrooted relationships. Other built-ins follow the logical flag. For custom distances, the callback receives the original trees once per unordered pair. Supply a symmetric, finite, non-negative dissimilarity with zero diagonal.

For normalised observation weights $p_i$ and proposed medoids $M$, `objective` is $\sum_i p_i\min_{j\in M}d(T_i,T_j)$. PAM first adds the candidate giving the smallest cost at each step, then takes the best improving exchange until convergence or the evaluation limit. Ties use entry order and each medoid assigns itself. Each `scores[j]` is the sum of contributions assigned to cluster $j$. Results are ranked by this fraction and `assignments[i]` indexes the ranked result. Together the clusters have `coverage` one.

Identical distance rows share one eligible candidate. The same topology can therefore supply several representatives when its lengths differ. Set `k=0` for up to two representatives. Larger choices must fit the number of distinct rows. For $N$ entries, preparation stores $N^2$ distances and temporary per-tree indices. Path, cophenetic and quartet indices can require quadratic space in the number of tips per entry. A candidate evaluation takes $O(Nk)$ time. One medoid is exact with a complete search. For multiple medoids PAM finds a local optimum.

```c
#include <curupixa/phylogenetics.h>

crpx_status leading_medoid (const crpx_tree_space *space, size_t *entry, double *fraction)
{
  crpx_tree_representatives *result = NULL;
  /* Use counts for observations and edge counts for shared paths. */
  crpx_representative_options options = {.medoid_distance = CRPX_MEDOID_COPHENETIC_TOPOLOGY};
  crpx_status status = crpx_tree_space_find_medoids (space, 0, NULL, &options, &result);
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

A maximum agreement subtree (MAST) retains as many taxa as possible while giving identical relationships in every tree after pruning. Every tree participates regardless of multiplicity. In exhaustive mode, `crpx_tree_space_find_mast()` tests sets of retained taxa in decreasing order of size. At the first size allowing agreement, it checks all remaining sets of that size. For a completed search `scores[i]` gives the maximum retained taxon count and `coverage` is one. Tied sets are returned separately up to the output limit.

`crpx_tree_space_find_kast()` intersects the retained taxa across all maximum agreement subtrees at the largest feasible size, including solutions omitted by the output cap. The output tree is their kernel agreement subtree. The kernel can contain fewer taxa than any MAST and can even be empty. An empty kernel is returned as an empty tree with score zero.

Small problems, up to `exhaustive_taxa_limit` taxa (default 16), use retained-subset enumeration to return the complete tied list when the output cap permits. Multifurcating inputs also use this bounded exponential fallback.

For larger binary inputs, a dynamic programme solves smaller problems first. For a pair $(a,b)$, let $ax\mid b$ mean that $a$ and $x$ share a more recent ancestor than either shares with $b$. Retain candidate $x$ on the side of $a$ only when all trees show this triple. Apply the same rule using $by\mid a$ for the side of $b$. Solve the two sides independently. Intersect the kernels of tied solutions within each side before combining both sides. Processing pairs by increasing group size in the first tree ensures that smaller results are available. This follows Swenson et al.'s binary recurrence.

On unrooted trees, choose each taxon in turn as a reference tip that must survive pruning. Temporarily read the tree from that tip. For $a,b$ and the reference tip, the three paths between pairs meet at a single vertex. Find it as the deepest of the three pairwise common ancestors in storage order. The branches towards $a$ and $b$ now define the two sides for the same recurrence. Once only $a$ and $b$ remain possible on their respective sides, skip the remaining trees for this pair.

Every non-empty optimum includes some reference tip. Taking the best size over all choices therefore covers every unrooted optimum. Intersecting kernels across all tied optima identifies the taxa present in every unrooted MAST.

For $m$ trees, $n$ taxa, maximum height $h$ and $W=\lceil n/64\rceil$ words per set, forming common sides costs $O(mn^2(h+W))$ per reference tip. The pair recurrence takes $O(n^3W)$ work and $O(n^2W)$ working storage. Unrooted input repeats this for each reference tip. The evaluation limit counts solved pairs. Computing common sides adds work outside this limit. Identical topologies can be detected directly.

The polynomial method returns examples of distinct solutions from the graph of optimal choices. This graph can encode exponentially many subtrees. The result marks `truncated=true` if the list may be incomplete. The kernel includes only taxa retained in every optimal solution.

At the work limit, `crpx_tree_space_find_mast()` may return candidates with `exact=false` and no proof of maximal size. An incomplete KAST search returns `CRPX_ERROR_CONVERGENCE`.

- Finden and Gordon (1985), *Obtaining common pruned trees*, Journal of Classification 2:255–276. Maximum agreement subtrees.
- Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*, IEEE/ACM TCBB 9:1023–1030. Kernels across tied MASTs and the ambiguity hidden by choosing one example.

### MAPminer objective

MAPminer asks how few taxa you can remove before a single topology accounts for a specified fraction of the sample. `crpx_tree_space_find_mapminer_subtrees()` tests removal counts from zero to `maximum_removed`. For each retained set, add the normalised weights of trees that become identical after pruning. The largest such sum is the relative frequency of the most common restricted topology.

Set `minimum_frequency` in $(0,1]$ for this one topology. The search stops at the first removal count meeting the threshold and returns the best sets at that count, including tied topologies. Because the returned groups can overlap, `coverage` is undefined (`NAN`).

To protect particular taxa, set `protected_taxa` in lexical order of taxon names. If the threshold is unattainable in the requested range, the function returns the best results at the largest permitted removal count. Compare `objective` with `minimum_frequency` to detect this outcome. If the search reaches its work limit, it can return a usable candidate with `exact=false` without proving its removal count minimal.

Begin with trees inferred on the full taxon set. Compare their topologies after pruning, keeping their original weights. Several retained sets can have the same optimal score.

At each removal count, enumerate all candidate sets if there are at most `max_exact_subsets` (default 4,096). Otherwise start by extending the best removal set from the preceding size. Choose additional starts using reproducible SplitMix random streams. At each step try exchanging a removed taxon for a retained unprotected one, and accept the best strict improvement. `search_restarts` defaults to eight. Every evaluation counts towards the work limit.

The heuristic fallback emits a warning and sets `exact=false`, because local optima cannot establish the globally smallest removal count. Only subsets that retain all protected taxa enter the search and count towards the evaluation limit.

Cranston and Rannala used Metropolis–Hastings and threshold accepting for this pruning objective. Curupixá uses exhaustive enumeration or exchanges, depending on the number of candidate sets.

- Cranston and Rannala (2007), *Summarizing a Posterior Distribution of Trees Using Agreement Subtrees*, Systematic Biology 56:578–590, doi:[10.1080/10635150701485091](https://doi.org/10.1080/10635150701485091).

### Empirical credible sets

For a posterior sample, a credible set collects enough distinct topologies to reach a chosen proportion of the draws. `crpx_tree_space_select_credible_set()` groups identical observed topologies, sums their normalised weights and orders them by decreasing relative frequency. For ties, the earliest entry comes first. Use `requested_coverage` in $(0,1]$ for the minimum combined frequency. Include topologies in order until their cumulative frequency reaches that threshold.

With counts 60, 25 and 15, requesting 0.80 returns two trees. Their `scores` are 0.60 and 0.25. Both `coverage` and `objective` are 0.85. With `max_results = 1`, only the first tree is returned, `coverage` is 0.60 and `truncated` is true. A warning reports the cap. All frequencies refer to observed topologies.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  /* Each unrooted quartet represents a different grouping of the four tips. */
  const char *trees[] = {"[&U] ((A,B),C,D);", "[&U] ((A,C),B,D);", "[&U] ((A,D),B,C);"};
  const uint64_t counts[] = {60, 25, 15};
  crpx_tree_space *space = NULL;
  crpx_tree_representatives *result = NULL;
  crpx_status s = crpx_tree_space_new (&space);
  for (size_t i = 0; i < 3 && s == CRPX_OK; ++i) {
    crpx_tree *tree = NULL;
    s = crpx_tree_new_from_newick (trees[i], &tree, NULL);
    if (s == CRPX_OK) s = crpx_tree_space_add (space, tree, counts[i]);
    crpx_tree_free (tree);  /* The collection stores its own copy. */
  }
  /* Use the counts alone, with the default limit on the number returned. */
  if (s == CRPX_OK) s = crpx_tree_space_select_credible_set (space, 0.80, NULL, NULL, &result);
  if (s == CRPX_OK)
    printf ("%zu trees cover %.2f of the sample\n", result->count, result->coverage);
  else
    fprintf (stderr, "%s\n", crpx_status_string (s));
  crpx_tree_representatives_free (result);
  crpx_tree_space_free (space);
  return s != CRPX_OK;
}
```

## Shared rooting

To run the same rooted calculation on several unrooted trees, choose a reference tip, a named taxon present in every tree. Place a temporary root on its terminal edge. The reference gives a consistent direction for reading splits across trees. Only non-trivial splits contribute to unrooted credibility.

`crpx_tree_summary_orient()` returns a rooted copy. For an unrooted sample it uses the first taxon in the fitted order as reference. A rooted sample keeps its supplied root.

`crpx_tree_space_root_at_reference_tip()` makes a separate copy of every tree and roots each copy on the edge leading to the same reference tip. Use at least two matching, uniquely named tips. The collection preserves labels and weights. Already rooted input generates a warning. Release the returned collection with `crpx_tree_space_free()`.

Why do all reference tips give the same number of distinct clades? For any split, exactly one side excludes the chosen tip. With `AB|CD` and reference A, this gives CD. With reference C, it gives AB. In either case the complement recovers the entire split. The only extra non-singleton group below the root contains every tip except the reference and occurs in every tree.

All terminal edges therefore tie on this criterion. The call reports the tie and uses the supplied tip or, with `NULL`, the first tip in alphabetical order. It considers only terminal edges. To estimate a biological root from lengths, see [midpoint, minimum variance and minimal ancestor deviation](rooting.md#root-selection-from-branch-lengths).
