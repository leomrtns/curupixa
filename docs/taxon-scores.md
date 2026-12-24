# Taxon scores and diversity

[General phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

A taxon can move between clades across a sample yet contribute a long branch on every tree. Rank disagreement across trees and measure diversity on a specified tree separately. A long terminal branch alone establishes neither instability nor an error.

| Question | Header | First call |
| --- | --- | --- |
| [Which tips account for disagreement across trees?](#distance-based-rogue-scores) | [taxon_scores.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/taxon_scores.h) | `crpx_tree_space_rogue_scores()` |
| [How often do tied agreement subtrees exclude a tip?](#agreement-ties) | [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h), `taxon_scores.h` | `crpx_tree_space_mast()`, `crpx_mast_exclusion_scores()` |
| [How much diversity does one tip add?](#individual-losses) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_tip_diversity_loss()` |
| [Which sets of tips maximise diversity?](#selecting-a-diverse-subset) | `tree_lengths.h` | `crpx_tree_diversity_new()`, `crpx_tree_diversity_order()` |

## Distance-based rogue scores

Start with `CRPX_ROGUE_RF` for a fast measure of the fall in topological disagreement on deleting each tip. Use the patristic score to include differences in branch lengths. Each method fills a caller-owned array of doubles. Larger scores mean more disagreement by that criterion. These scores describe the observed sample. Ranks start at one and ties share a rank, for example 1, 1, 3. The units differ between methods.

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

With multiplicities $w_i$ and $N=\sum_i w_i$, comparison with a reference gives entry $i$ weight $w_i/N$. Without a reference, pair $i<j$ receives $w_iw_j/\binom{N}{2}$. Pairs of draws from the same entry contribute zero and count in the denominator. With $m$ entries, a fixed reference needs $m$ comparisons and two preparations at a time. All-pairs scoring retains $m$ preparations and visits $m(m-1)/2$ pairs. Both preserve polytomies and use unrooted splits or tip paths, even on biologically rooted input.

### Selecting a measure

| Method | Contribution of one pair to taxon $t$ | Reusable pair function |
| --- | --- | --- |
| `CRPX_ROGUE_RF` | RF before deletion minus RF after deleting $t$ from both trees | `crpx_splitset_rf_removal_scores()` |
| `CRPX_ROGUE_ASSIGNMENT` | Units of minimum split matching cost attributed to $t$ | `crpx_splitset_assignment_scores()` |
| `CRPX_ROGUE_DSPR` | Fraction of the two pruning directions in which $t$ was pruned | `crpx_splitset_spr_pruning_scores()` |
| `CRPX_ROGUE_PATH_EDGES` | Decrease in the Euclidean path difference after omitting pairs involving $t$, in edge counts | `crpx_cophenetic_path_removal_scores()` |
| `CRPX_ROGUE_PATRISTIC` | Same decrease in branch-length units | `crpx_cophenetic_path_removal_scores()` |

Only the patristic option reads lengths. It requires complete finite non-negative edges, excluding the stem. Each split method accepts two `crpx_splitset` objects prepared by `crpx_splitset_from_tree()` with a common bit order. All pair functions use the preparation order and write one value per position. Check the status before reading output. Free each splitset with `crpx_splitset_free()`. Workers may share immutable preparations. Give each worker its own output buffers and dSPR workspace.

For paralogs, use the [mapped distances chapter](paralogs.md#split-and-pruning-scores-per-gene-copy) to construct species coordinates in gene-copy order. Each score describes a copy. Retain the same species preparation while the ordered copy map stays fixed.

### RF and matching

An RF difference counts a nontrivial split present in just one tree. Removing one tip can erase a split with a two-tip side or merge two rows differing at that bit after a possible complement. There are at most two distinct extensions of a reduced row. Merging two opposing unique rows reduces RF by two. Merging a unique row with a shared row or another row from the same tree reduces RF by one. For example, deleting A from AB|CDE and ABC|DE erases the first split. Deleting C makes the two splits identical.

The calculation checks the smaller side sizes before comparing packed words. With $s$ distinct splits in the union and $W=\lceil n/64\rceil$, all deletions take $O(s^2W+(s+1)n)$ worst-case work and $O(s)$ extra space beyond the outputs. The original splitsets remain valid. Recompute after accepting a deletion because different single-tip gains can describe the same conflict.

Assignment matches the remaining splits after shared rows have been removed. Each unit of cost goes to one bit in the shorter of the XOR set and its complement. For an unmatched row use its smaller side. When both orientations have equal cost, every tip receives half a unit. The scores sum to the optimal matching cost. They describe the assigned pairs before deletion, which can change if you rematch after deletion. Other optimal assignments can distribute it differently. The matrix takes $O(s^2)$ space and the calculation takes $O(s^2W+s^3+n)$ time.

### Pruning and paths

Greedy dSPR records the original members of each pruned group, including previously collapsed cherries. The pair function enables recording on a `crpx_spr_workspace`, compares both directions and leaves the reverse trace available. Each tip contributes 0, 0.5 or 1. A single move can implicate several tips. Ties can depend on bit order. The result describes two heuristic traces. Each round can require another cubic assignment solve with quadratic scratch. The sample API warns at 500 tips for dSPR and at 4,096 tips for either assignment-based measure. A dense 4,096 by 4,096 double matrix alone occupies 128 MiB.

For path differences $\Delta_{ij}$ set $B=\sum_{i<j}\Delta_{ij}^2$ and $Q_t=\sum_{j\ne t}\Delta_{tj}^2$. The score is $\sqrt B-\sqrt{B-Q_t}$. Contracting a unary path preserves its length, so the patristic score gives the exact decrease after deletion. Edge counts keep the original coordinates, including any newly unary nodes. A binary unrooted storage root contributes one edge across its two halves.

Use unrooted `crpx_cophenetic_index_new()` preparations for linear storage and $O(nV)$ work on trees of up to $V$ nodes. Release them with `crpx_cophenetic_index_free()`. If packed coordinates are available, `crpx_tree_comparison_path_removal_scores()` uses $O(n^2)$ time and $O(n)$ scratch. The [tree distances chapter](distances.md#choosing-storage-for-repeated-comparisons) compares both representations.

## Agreement ties

`crpx_tree_space_mast()` returns maximum agreement subtrees in the interpretation of the tree sample. For each taxon, `crpx_mast_exclusion_scores(result, scores, capacity, &complete)` counts returned subsets omitting it and divides by `result->count`. Read `scores[i]` alongside `result->taxon_labels[i]` in lexical order. With $r$ witnesses the scan costs $O(rn)$ time. Release the result with `crpx_tree_representatives_free()`.

For two incompatible unrooted quartets all four three-tip subsets agree. Each tip has exclusion frequency 0.25. When `complete` is false, the fraction describes only the returned witnesses. A search can certify the maximum size while omitting tied subsets. For membership in every maximum agreement subtree use `crpx_tree_space_kast()`, which intersects optimal solutions. See the [representative trees chapter](summaries.md) for limits on enumeration and the binary dynamic programme.

## Individual losses

`crpx_tree_tip_diversity_loss()` gives each tip’s exclusive length in linear time, indexed by original node ID. An unusually high value can flag an isolated tip for inspection. For a rooted cherry with pendant lengths 1 and 1 and a shared incoming length 9, each independent deletion costs 1. Removing the second tip after the first costs 10. The [branch lengths chapter](rooting.md#tip-diversity-loss) gives the single-deletion algorithm.

## Selecting a diverse subset

Phylogenetic diversity (PD) sums the edge lengths connecting the selected tips, including paths to the biological root on a rooted tree. The root stem is excluded. On an unrooted tree a singleton has PD zero. Phylogenetic diversity analysis (PDA) asks which $k$ tips maximise that sum. In topology priors the same abbreviation means proportional to distinguishable arrangements. For one tree with non-negative edges there exists a nested sequence of optima, even when several different sets tie. One ordering therefore answers every feasible $k$.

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

For each positive $k$ up to `*used`, take the first $k$ tip IDs and read `steps[k-1].diversity`. Reading backwards removes `steps[k-1].tip` at cost `steps[k-1].gain`. With mandatory tips, stop when all remaining tips are mandatory. For a vector of deletion ranks, assign `rank[steps[i].tip] = used - i` to optional tips. Reserve zero for internal, mandatory and excluded nodes.

Supply `NULL` or one signed byte per original node. A tip value of +1 requires it, 0 permits it and −1 excludes it. Internal entries are ignored. At least one tip must remain eligible. Only sizes at least as large as the number of required tips are feasible. Mandatory tips appear first. Use exclusions to omit absent species or to measure sensitivity to a suspected outlier. Selecting high PD can favour a long isolated branch. For many families, share one immutable species snapshot and supply a separate mask and output per worker.

The default example requires measured lengths. `CRPX_LENGTHS_UNIT_IF_ABSENT` allows a wholly unannotated tree, counting a binary unrooted storage edge as two halves of one unit. Partial annotations, negative lengths and non-finite lengths fail. Both interpretations preserve unary paths and multifurcations.

### Why one ordering works

For rooted selection, start at the root. For unrooted selection with a mandatory tip, start at that tip. Otherwise a farthest eligible tip from any eligible tip is a diameter endpoint. Start there with gain zero. The next choice completes a diameter. An optimum of every size of at least two can include this endpoint.

Within each rooted subtree the first selected path earns its incoming edge. Further selections earn only previously uncovered lengths. Merge the child sequences in decreasing marginal gain and add the incoming length to the first choice. Non-negative lengths preserve this order. With mandatory tips, allocate the connecting paths to those tips first, then apply the same rule to the remaining branches. This gives the maximum sum for every feasible prefix. Ties use original tip IDs.

Only the best path at each node can still gain length from the parent edge. One reverse traversal propagates those paths. A single sort of the resulting tip gains replaces rescanning after each addition. Time is $O(V+n\log n)$ and space is $O(V)$, including temporary storage.

### Which tips are indispensable?

For a fixed feasible $k$, call `crpx_tree_diversity_membership(index, rules, k, tolerance, membership, nodes)`. Allocate one `crpx_diversity_membership` per original node. A tip is `CRPX_PD_ALWAYS`, `CRPX_PD_SOMETIMES` or `CRPX_PD_NEVER` across optimal sets. Internal entries receive NEVER. The tolerance is an absolute permitted decrease in PD, in branch-length units. Zero compares the computed totals exactly. Use a small positive tolerance when decimal lengths can accumulate round-off.

The calculation first finds one optimum. For each free tip it then forces the opposite choice and checks whether the best attainable PD still qualifies. This optional sensitivity analysis needs at most $n$ further orderings, with the same linear scratch. For routine subsampling use the ordering alone.

## Measurements and references

Median CPU time in microseconds at 500 tips, from five timed blocks on an AMD EPYC 9V74 with GCC 14.2 and `-O3`. The [benchmark source](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.c) includes reproduction commands. The [measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.tsv) include 50 tips, allocation requests and checksums. Each size uses one fixed-seed pair of independent histories. These are implementation comparisons on those inputs.

| Calculation | Comparison method | Current method |
| --- | ---: | ---: |
| All RF decreases | Rebuild induced splitsets 322,212 | Compare original rows 1,398 |
| Prepared RF | Previous hash matching 106 | Merge sorted rows 6.7 |
| Assignment distance | Previous implementation 149,724 | Direct XOR and Jonker–Volgenant 37,702 |
| Rooted PD for every size | Rescan remaining paths 448 | Propagate and sort 57 |
| Unrooted PD for every size | Rescan remaining paths 399 | Propagate and sort 68 |

PD ordering uses a prepared snapshot, which cost another 15–16 microseconds. At 50 rooted tips the simple rescan was faster (3 versus 7 microseconds). For independent 50-tip trees bidirectional dSPR took 4,661 microseconds against 14 for RF decreases. At 500 tips the dSPR trial used one label swap (4,397 microseconds). It gives no timing for independent 500-tip histories. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_taxon_scores.c) check individual RF decreases by rebuilding and compare PD prefixes and mandatory membership with exhaustive small subsets.

- Faith (1992), [Conservation evaluation and phylogenetic diversity](https://doi.org/10.1016/0006-3207(92)91201-3), defines the length criterion.
- Steel (2005), *Phylogenetic diversity and the greedy algorithm*, and Pardi and Goldman (2005), *Species choice for comparative genomics: being greedy works*, establish greedy optimality for tree diversity.
- Minh, Klaere and von Haeseler (2006), *Phylogenetic diversity within seconds*, develop fast addition and pruning. [IQ-TREE 3’s PDA implementations](https://github.com/iqtree/iqtree3/tree/6100a5f08984fc48224a1209f9702cc19f46303f/pda) include both strategies.
- Menardo et al. (2018), [Treemmer](https://doi.org/10.1186/s12859-018-2164-8), describe reducing redundancy in large trees.
- Aberer, Krompass and Stamatakis (2013), [RogueNaRok](https://doi.org/10.1093/sysbio/sys078), and Smith (2022), [information-based rogue detection](https://doi.org/10.1093/sysbio/syab099), address consensus quality. The scores above quantify distance changes, pruning traces or agreement exclusions.
- Swenson et al. (2012), *The kernel of maximum agreement subtrees*, treat ties by intersecting maximum solutions.
