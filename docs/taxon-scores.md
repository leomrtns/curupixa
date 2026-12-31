# Taxon scores and diversity

[General phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

A rogue taxon is one whose placement varies across a tree sample. A taxon can change position across trees yet contribute a long branch to each one. Rank disagreement across trees and measure diversity on a specified tree separately. A long terminal branch alone establishes neither instability nor an error.

| Question | Header | First call |
| --- | --- | --- |
| [Which tips account for disagreement across trees?](#distance-based-rogue-scores) | [taxon_scores.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/taxon_scores.h) | `crpx_tree_space_rogue_scores()` |
| [How often do tied agreement subtrees exclude a tip?](#agreement-ties) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h), `taxon_scores.h` | `crpx_tree_space_find_mast()`, `crpx_mast_exclusion_scores()` |
| [How much diversity does one tip add?](#individual-losses) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_tip_diversity_loss()` |
| [Which sets of tips maximise diversity?](#selecting-a-diverse-subset) | `tree_lengths.h` | `crpx_tree_diversity_new()`, `crpx_tree_diversity_order()` |

## Distance-based rogue scores

To ask how much closer trees become when you remove a tip, start with the Robinson–Foulds (RF) distance between their sets of splits. Use `CRPX_ROGUE_RF` to measure the decrease in RF after deleting the same tip from both trees. Use the patristic score to include differences in branch lengths.

Each method fills a caller-owned array of doubles. Larger scores mean more disagreement by that criterion within the observed sample. The units differ between methods. Ranks start at one and ties share a rank, for example 1, 1, 3.

```c
#include <curupixa/phylogenetics.h>

/* Supply one slot per tip in each array. The sample must contain at least two draws. */
crpx_status rank_rf (const crpx_tree_space *space, size_t capacity, crpx_node_id *ids,
                     double *scores, size_t *ranks)
{
  /* NULL selects all unordered pairs. Supply a tree instead for a fixed reference. */
  crpx_status s = crpx_tree_space_rogue_scores (space, NULL, CRPX_ROGUE_RF,
                                              scores, ids, capacity);
  if (s != CRPX_OK) return s;
  size_t n = crpx_tree_leaf_count (crpx_tree_space_get (space, 0));
  /* ranks[i] and scores[i] describe the tip whose node ID is ids[i]. */
  return crpx_taxon_ranks (scores, n, ranks);
}
```

Tip names must be unique and match exactly. The output follows ascending tip node ID in the reference, or the first sample entry when the reference is `NULL`. Pass `NULL` for the ID array if the order is known. This order also matches the sample output in the separate [Tanglegrams chapter](tanglegrams.md#ranking-a-tree-sample). For different reference trees, match names before accumulating. `crpx_taxon_ranks()` takes $O(n\log n)$ time and $O(n)$ scratch for $n$ finite scores.

For a sample in which entry $i$ occurs $w_i$ times, let $N=\sum_i w_i$ be the total number of draws. In comparisons against a reference give entry $i$ weight $w_i/N$. When averaging over all pairs of draws, pair $i<j$ receives weight $w_iw_j/\binom{N}{2}$. Pairs of draws from the same entry contribute zero and count in the denominator.

With $m$ entries, a fixed reference needs $m$ comparisons and storage for two prepared trees at a time. For all pairs, keep $m$ prepared trees and compare $m(m-1)/2$ pairs. Both approaches preserve polytomies and use unrooted splits or paths between tips, even on biologically rooted input.

### Selecting a measure

| Method | Contribution of one pair to taxon $t$ | Reusable pair function |
| --- | --- | --- |
| `CRPX_ROGUE_RF` | RF before deletion minus RF after deleting $t$ from both trees | `crpx_splitset_rf_removal_scores()` |
| `CRPX_ROGUE_ASSIGNMENT` | Units of minimum split matching cost attributed to $t$ | `crpx_splitset_assignment_scores()` |
| `CRPX_ROGUE_DSPR` | Fraction of two comparisons (one in each direction) in which the approximate subtree prune and regraft distance calculation pruned $t$ | `crpx_splitset_spr_pruning_scores()` |
| `CRPX_ROGUE_PATH_EDGES` | Decrease in the Euclidean path difference after omitting pairs involving $t$, in edge counts | `crpx_cophenetic_path_removal_scores()` |
| `CRPX_ROGUE_PATRISTIC` | Same decrease in branch-length units | `crpx_cophenetic_path_removal_scores()` |

Only the patristic option reads branch lengths. It uses the observed non-negative lengths, excludes the root stem and supplies unit lengths for missing edges with a warning. For the split methods on a single pair, prepare two `crpx_splitset` objects with `crpx_splitset_new_from_tree()`, assigning the same bit to each taxon in both trees. All pair functions write one score per tip in the order used at preparation. Check the status before reading output and free each set with `crpx_splitset_free()`.

Workers may share immutable preparations. Give each worker its own output buffers and a separate workspace for the approximate subtree prune and regraft distance (dSPR).

For paralogs, use the [mapped distances chapter](paralogs.md#split-and-pruning-scores-per-gene-copy) to represent each species in the positions of its gene copies. Each score describes one copy. Reuse the same species preparation while the ordered copy map stays fixed.

### RF and matching

RF counts non-trivial splits present in just one tree. A split is non-trivial when both sides have at least two tips. For example, deleting A from the splits `AB|CDE` and `ABC|DE` makes the first trivial. Deleting C instead makes both splits `AB|DE`.

Each split occupies one row of bits, with a tip’s bit indicating which side contains it. The complement represents the same split. After removing one tip, a reduced row has at most two distinct extensions to the original tip set. If two rows unique to opposite trees become identical, RF falls by two. If a unique row merges with a shared row or another unique row from the same tree, RF falls by one.

The calculation checks the size of the smaller side before comparing packed words. With $s$ distinct splits in the union and $W=\lceil n/64\rceil$ words per split on $n$ tips, scoring all deletions takes $O(s^2W+(s+1)n)$ time in the worst case and $O(s)$ extra space beyond the outputs. Both sets of splits remain valid. Recompute after accepting a deletion because gains for different tips can describe the same conflict.

For the assignment score, remove the shared rows and find a matching of the remaining splits with minimum total cost. For a matched pair of rows, identify the tips whose bits differ (exclusive OR) and give one unit to each tip in the smaller of this set and its complement. For an unmatched row use its smaller side. When both orientations have equal cost, every tip receives half a unit.

The scores sum to the optimal matching cost before deletion. Other optimal assignments may distribute it differently, and deleting a tip may change the matching. The cost matrix takes $O(s^2)$ space and the calculation takes $O(s^2W+s^3+n)$ time.

### Pruning and paths

To find tips moved by the greedy dSPR calculation, keep track of the original members of each pruned group, including pairs of sister tips previously collapsed to a single tip. `crpx_splitset_spr_pruning_scores()` enables this recording in a `crpx_spr_workspace`, compares both directions and leaves the reverse sequence of pruned groups available. Each tip scores 0, 0.5 or 1 according to whether it was pruned in neither, one or both directions. A single move can involve several tips. The calculation is heuristic and the order of bits can affect ties.

Each round may require solving another assignment problem with cubic running time and quadratic storage. The sample API warns at 500 tips for dSPR and at 4,096 tips for either assignment-based measure. A dense 4,096 by 4,096 matrix of doubles alone occupies 128 MiB.

For paths, let $\Delta_{ij}$ be the difference between the two trees in the length or edge count of the path joining tips $i$ and $j$. Set $B=\sum_{i<j}\Delta_{ij}^2$ and $Q_t=\sum_{j\ne t}\Delta_{tj}^2$. The score for tip $t$ is $\sqrt B-\sqrt{B-Q_t}$.

Contracting a path through a node with one child preserves the summed length, so the patristic score gives the exact decrease after deletion. For edge counts, omit the pairs involving $t$ but keep the original counts for other pairs, even when deletion creates a node with one child. On an unrooted tree, count the two edges at a binary storage root as halves of a single edge.

For trees on $n$ tips with up to $V$ nodes, use `crpx_cophenetic_index_new()` with the unrooted option for linear storage and $O(nV)$ work. Release them with `crpx_cophenetic_index_free()`. If packed coordinates are available, `crpx_tree_comparison_path_removal_scores()` uses $O(n^2)$ time and $O(n)$ scratch. The [tree distances chapter](distances.md#choosing-storage-for-repeated-comparisons) compares both representations.

## Agreement ties

A maximum agreement subtree (MAST) retains the largest possible number of tips on which all trees agree. `crpx_tree_space_find_mast()` uses the sample’s rooted or unrooted interpretation. For each tip, `crpx_mast_exclusion_scores(result, scores, capacity, &complete)` counts the returned subsets omitting it and divides by `result->count`. Read `scores[i]` alongside `result->taxon_labels[i]` in lexical order. Scanning $r$ subsets of an $n$-tip sample takes $O(rn)$ time. Release the result with `crpx_tree_representatives_free()`.

For two incompatible unrooted quartets all four three-tip subsets agree. Each tip has exclusion frequency 0.25. When `complete` is false, the fraction describes only the returned subsets. It is possible to prove the maximum size while omitting tied subsets. For membership in every maximum agreement subtree use `crpx_tree_space_find_kast()`, which intersects optimal solutions. See the [representative trees chapter](summaries.md) for limits on enumeration and the dynamic programme for binary trees.

## Individual losses

To find how much total branch length the removal of a single tip would cost, call `crpx_tree_tip_diversity_loss()`. It calculates all such losses in linear time, indexed by original node ID. An unusually high value can flag an isolated tip for inspection.

Suppose two sister tips each have a terminal branch of length 1 and their parent has an incoming branch of length 9 on a rooted tree. Removing either tip costs 1. Removing the second tip after the first costs 10. The [branch lengths chapter](rooting.md#tip-diversity-loss) gives the algorithm for independent deletions.

## Selecting a diverse subset

Phylogenetic diversity (PD) sums the lengths of edges connecting the selected tips, including paths to the biological root on a rooted tree. Exclude the stem above the root. On an unrooted tree a singleton has PD zero.

Phylogenetic diversity analysis (PDA) asks which $k$ tips maximise that sum. In topology priors the same abbreviation means proportional to distinguishable arrangements. For one tree with non-negative edge lengths, at least one sequence of nested subsets achieves the maximum for every feasible $k$. You can therefore obtain all subset sizes from one ordering.

```c
#include <curupixa/phylogenetics.h>

/* steps needs one row per eligible tip. rules can be NULL to allow every tip. */
crpx_status diversity_curve (const crpx_tree *tree, const int8_t *rules,
                            crpx_diversity_step *steps, size_t capacity, size_t *used)
{
  crpx_tree_diversity *index = NULL;
  crpx_status s = crpx_tree_diversity_new (tree, CRPX_LENGTHS_REQUIRE, &index);
  if (s == CRPX_OK) s = crpx_tree_diversity_order (index, rules, steps, capacity, used);
  /* The caller owns the output. Retain the index instead for repeated masks. */
  crpx_tree_diversity_free (index);
  return s;
}
```

With no restrictions, take the first $k$ tip IDs for any positive $k$ up to `*used`. Read their total PD from `steps[k-1].diversity`. Reading backwards removes `steps[k-1].tip` at a cost of `steps[k-1].gain`.

For `rules`, supply `NULL` or one signed byte per original node. A tip value of +1 requires it, 0 permits it and −1 excludes it. Internal entries are ignored. At least one tip must remain eligible. Required tips appear first. When removing tips, stop when all remaining tips are required. For deletion ranks, assign `rank[steps[i].tip] = used - i` to optional tips. Reserve zero for internal, required and excluded nodes.

Use exclusions to omit absent species or to measure sensitivity to a suspected outlier. Selecting high PD can favour a long isolated branch. For many families, share one immutable species snapshot and supply a separate mask and output per worker.

The example requires measured branch lengths. Use `CRPX_LENGTHS_UNIT_IF_ABSENT` to allow a wholly unannotated tree. In that case each edge counts as one unit, with half a unit on each side of a binary storage root in an unrooted tree. For a partly annotated tree, `CRPX_LENGTHS_UNIT_IF_MISSING` retains the observed non-negative values and fills only missing edges. Imputation emits a warning. Both interpretations preserve paths through nodes with a single child and allow multifurcations.

### Why one ordering works

The first tip selected within a subtree adds the edge leading into that subtree. Each later tip can add only previously uncovered edges. At each node pass on the longest available path and record the remaining contributions. Sorting the gains gives an optimal prefix for every feasible size in $O(V+n\log n)$ time and $O(V)$ space for $V$ nodes and $n$ tips. Ties use original tip IDs. See the [derivation for rooted, unrooted and mandatory selections](tree-algorithms.md#phylogenetic-diversity).

### Which tips are indispensable?

For a fixed feasible $k$, call `crpx_tree_diversity_membership(index, rules, k, tolerance, membership, nodes)`. Allocate one `crpx_diversity_membership` per original node. A tip is `CRPX_PD_ALWAYS`, `CRPX_PD_SOMETIMES` or `CRPX_PD_NEVER` across optimal sets. Internal entries receive `CRPX_PD_NEVER`. The tolerance is an absolute permitted decrease in PD, in branch-length units. Zero compares the computed totals exactly. Use a small positive tolerance when decimal lengths can accumulate round-off.

The calculation first finds one optimum. For each optional tip it then requires the opposite choice and checks whether the best attainable PD still falls within tolerance. This sensitivity analysis needs at most $n$ further orderings, reusing the same temporary storage.

## Measurements and references

At 500 tips, selecting an optimal subset for every size on a rooted tree took 57 µs after preparation, against 448 µs for repeated path scans. At 50 tips the simpler scan was faster. See [taxon score measurements](tree-algorithms.md#taxon-score-measurements) for the input trees, preparation costs, distance comparisons and limitations.

- Faith (1992), [Conservation evaluation and phylogenetic diversity](https://doi.org/10.1016/0006-3207(92)91201-3), defines the length criterion.
- Steel (2005), *Phylogenetic diversity and the greedy algorithm*, and Pardi and Goldman (2005), *Species choice for comparative genomics: being greedy works*, establish greedy optimality for tree diversity.
- Minh, Klaere and von Haeseler (2006), *Phylogenetic diversity within seconds*, develop fast addition and pruning. [IQ-TREE 3’s PDA implementations](https://github.com/iqtree/iqtree3/tree/6100a5f08984fc48224a1209f9702cc19f46303f/pda) include both strategies.
- Menardo et al. (2018), [Treemmer](https://doi.org/10.1186/s12859-018-2164-8), describe reducing redundancy in large trees.
- Aberer, Krompass and Stamatakis (2013), [RogueNaRok](https://doi.org/10.1093/sysbio/sys078), and Smith (2022), [information-based rogue detection](https://doi.org/10.1093/sysbio/syab099), address consensus quality. The scores above quantify distance changes, pruning traces or agreement exclusions.
- Swenson et al. (2012), *The kernel of maximum agreement subtrees*, treat ties by intersecting maximum solutions.
