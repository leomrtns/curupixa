# Tanglegrams and rogue taxa

[General phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. [tanglegram.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tanglegram.h) declares the public types and calls.

A tanglegram shows two trees side by side with links between corresponding tips. A pair of links crosses if its endpoints appear in opposite orders. You can often reduce the number of crossings by reordering the children of internal nodes while preserving both topologies. A taxon whose placement varies across a tree sample is sometimes called a rogue taxon. Repeated crossings involving the same taxon provide one way to identify candidates.

| Question | Start with |
| --- | --- |
| How many pairs of links cross before and after rotation? | [Count and minimise crossings](#optimising-the-orders) |
| How can I compare many gene families with a species tree? | [Reuse the species topology](#one-reference-and-many-families) |
| Which taxa account for the crossings? | [Score tips, find a minimum removal set or reoptimise](#which-tips-to-remove) |
| Which taxa repeatedly disagree across a sample? | [Calculate a rank vector](#ranking-a-tree-sample) |

## Optimising the orders

For two trees with the same unique tip names, use `crpx_tanglegram_workspace_new_matched()` to connect each taxon to its counterpart. Each pair of links can cross only if both endpoints are distinct on each side. Such pairs are eligible for the denominator of the crossing fraction.

The example gives the crossing count for the supplied orders and the fraction of eligible pairs that cross after local optimisation. The `exact` flag indicates whether the search proved that the final count is minimal.

```c
#include <curupixa/phylogenetics.h>

crpx_status compare_orders (const crpx_tree *a, const crpx_tree *b,
                            uint64_t *raw, double *fraction, bool *exact)
{
  crpx_tanglegram_workspace *w = NULL;
  crpx_tanglegram_result result;
  uint64_t pairs;
  crpx_status status = crpx_tanglegram_workspace_new_matched (a, b, &w);
  /* Save the count before the next call replaces the layout. */
  if (status == CRPX_OK) status = crpx_tanglegram_score (w, &result);
  if (status == CRPX_OK) {
    *raw = result.crossings;
    /* A zero budget here allows the local search to converge. */
    status = crpx_tanglegram_optimise (w, 0, &result);
  }
  if (status == CRPX_OK) {
    *exact = result.exact;
    status = crpx_tanglegram_crossing_fraction (w, fraction, &pairs);
  }
  crpx_tanglegram_workspace_free (w);
  return status;
}
```

For example, in the supplied orders `ABCD` and `ACBD` only the links for B and C cross. Call `crpx_tanglegram_crossing_fraction()` immediately after `crpx_tanglegram_score()` to obtain the original fraction, 1/6 in this case. After `crpx_tanglegram_optimise()` the fraction refers to the best orders found.

Use the same ordering convention throughout a collection. Local search can depend on which tree is first. For a symmetric heuristic score, use the smaller count from both argument orders with the same settings.

To supply your own links, pass `crpx_tanglegram_workspace_new(a, b, links, count, &w)` an array of `crpx_tanglegram_link` values. Each holds the two original tip IDs. Both constructors store copies of the ordered trees and links in the workspace. You may free the inputs immediately. When matching by name, a missing, duplicated or unmatched name causes an error. Check the status with `crpx_status_string()`.

On success, `result.first_order` and `result.second_order` refer to arrays of tip IDs in the workspace, including unlinked tips. Copy these arrays if you need the orders after the next search, successful change of trees or workspace destruction.

### Scores and rooting

`result.crossings` counts unordered crossing link pairs. Duplicate links count with their multiplicity. Pairs sharing an endpoint cannot cross. The denominator returned by `crpx_tanglegram_crossing_fraction()` counts only pairs with distinct endpoints on both sides. With $n$ one-to-one links it is $n(n-1)/2$. With no eligible pairs both outputs are zero.

Distinct topologies can have zero crossings. For example, the rooted trees `((A,B),(C,D));` and `(A,(B,(C,D)));` both admit the order `ABCD`. The crossing fraction measures disagreement in tip order. Since zero can correspond to different topologies, this dissimilarity fails the identity condition of a metric.

Each tree keeps its own logical rootedness, unary nodes and polytomies. In a rooted tree, descendants of a node form a contiguous block. In an unrooted tree, the tips on one side of a split can occupy the end and beginning of an order. Picture the tips on a circle and try a cut between each pair of consecutive tips to obtain the possible linear orders.

The opposite rank of a link is the position of its endpoint on the other tree. Moving the first tip to the end adds one crossing per larger opposite rank and removes one per smaller rank for each of that tip’s links. Contributions from links at the same tip cancel. This gives the costs of all cuts in one linear scan. An exhaustive search covers every permissible order independently of the storage root. A limited search can depend on that orientation.

Ordinary optimisation ignores lengths. To score the retained layout with a different emphasis, pass a symmetric pair-weight function to `crpx_tanglegram_weighted_crossings()`. For example, weight pairs by patristic distance on the first tree after checking its branch lengths. The callback receives both links and caller data, writes a finite non-negative weight and returns a status. The two totals sum the weights of crossing and eligible pairs respectively. Divide only when the eligible total is positive. This separate evaluation visits all link pairs in quadratic time.

### Choosing a search

To improve the order on each tree in turn, call `crpx_tanglegram_optimise(w, budget, &result)`. A budget of one evaluation gives the original score. Zero lets the alternating search run until a full round gives no improvement. A zero-initialised `crpx_tanglegram_options` structure selects the same method. Each search starts from the stored orders.

To seek a proof of the global minimum, call `crpx_tanglegram_search(w, &options, &result)` with `options.method = CRPX_TANGLEGRAM_CERTIFY`. This restores the former `AUTO` behaviour. Only this method attempts global enumeration. Set `options.max_evaluations` to a positive limit for larger trees. A zero limit permits exhaustive enumeration, which can take exponential time.

| `options.method` | Calculation |
| --- | --- |
| `CRPX_TANGLEGRAM_CERTIFY` | Try ordering by mean opposite rank from both directions and refine the best orders using crossing counts. For rooted binary trees also try the original order independently. Search other orders to prove optimality when feasible. |
| `CRPX_TANGLEGRAM_AUTO`, `CRPX_TANGLEGRAM_ALTERNATE` | Alternate one-sided optimisations until a full round stops improving the score. This is the default for repeated comparisons. |
| `CRPX_TANGLEGRAM_MEAN_RANK` | Sort children by the mean opposite rank of their descendant links. Fast screening with potentially higher crossing counts. |
| `CRPX_TANGLEGRAM_ORDER_FIRST`, `CRPX_TANGLEGRAM_ORDER_SECOND` | Change only the named side. Keep the other tree’s supplied order fixed. |

With `starts = 0`, `CRPX_TANGLEGRAM_CERTIFY` tries two initial directions and the other two-sided methods try one. Set `starts = 1` to order the first tree initially, or `starts = 2` to try both directions. Larger values add reproducible shuffles controlled by `seed`. With only one start, the separate trial from the original binary orders is omitted. In a tie, the first solution found is retained.

`result.evaluations` counts the initial order, candidate passes and lower-bound calculations. A positive limit applies to the total. With `CRPX_TANGLEGRAM_CERTIFY` and a positive limit, enumeration is skipped when the estimated number of orders exceeds eight times that limit.

If `result.exact` is false, the reported count gives an upper bound on the minimum. A true flag means that the count is zero or that the minimum was proved for the selected objective. In a one-sided search the proof holds with the other tree fixed.

### How a pass works

With one order fixed, each binary node has two possible orders for its descendant blocks. Visit children before parents, merge their lists of opposite ranks and count inversions (pairs in reversed order) to find which choice gives fewer crossings. At a polytomy the exact calculation compares subsets of children to find an optimal order. If a node has more than ten children, heuristic passes on that side use mean ranks. See the [recurrence and search bounds](tree-algorithms.md#tanglegram-passes).

## One reference and many families

For one family, the [gene–species distance chapter](paralogs.md#distances-between-a-gene-tree-and-a-species-tree) describes `crpx_gene_species_tanglegram_new()`. For repeated comparisons, prepare the species tree once with `crpx_tanglegram_tree_new(species, &reference)`. Workers may share the immutable reference. Each gene tip has one mapping indexed by its original node ID. Several tips may map to the same species. Species without copies remain in the order.

```c
#include <curupixa/phylogenetics.h>

crpx_status compare_families (const crpx_tree *species, const crpx_tree *const *genes,
                              const crpx_node_id *const *mapping, size_t count,
                              uint64_t *crossings)
{
  crpx_tanglegram_tree *reference = NULL;
  /* The species snapshot stays valid for every family below. */
  crpx_status status = crpx_tanglegram_tree_new (species, &reference);
  for (size_t i = 0; i < count && status == CRPX_OK; ++i) {
    crpx_tanglegram_workspace *w = NULL;
    crpx_tanglegram_result result;
    /* mapping[i][gene_tip] gives the corresponding species node ID. */
    status = crpx_tanglegram_workspace_new_against (genes[i], reference, mapping[i], &w);
    if (status == CRPX_OK) status = crpx_tanglegram_optimise (w, 0, &result);
    if (status == CRPX_OK) crossings[i] = result.crossings;
    crpx_tanglegram_workspace_free (w);
  }
  crpx_tanglegram_tree_free (reference);
  return status;
}
```

To reuse both storage and topology, start each worker with `crpx_tanglegram_workspace *w = NULL`. Prepare each family with `crpx_tanglegram_tree_new()`, then call `crpx_tanglegram_workspace_bind(&w, family, reference, links, count)`. This copies the links and reuses buffers when they fit. Keep both prepared trees until you successfully bind another pair or free the workspace. On failure, the previous pair remains valid.

For a single prepared pair use `crpx_tanglegram_workspace_new_prepared()`. Free the workspace before releasing each of its trees with `crpx_tanglegram_tree_free()`.

## Which tips to remove

After scoring or searching, choose the side to assess with `CRPX_TANGLEGRAM_FIRST` or `CRPX_TANGLEGRAM_SECOND`. With the gene tree first, removing a tip on the first side removes one gene copy’s links. Removing a tip on the second side removes the links of every copy in that species. Allocate one row per tip on the selected side. Rows and masks follow the corresponding result order.

| Question | Function | Result |
| --- | --- | --- |
| How many crossings involve the links at each tip? | `crpx_tanglegram_tip_scores()` | Counts of crossing and eligible pairs involving this tip, their ratio and a rank from 1 for the largest crossing count. Ties share rank. |
| How few tips must I remove for zero crossings? | `crpx_tanglegram_noncrossing_subset()` | A Boolean keep vector and the number retained. |
| How much would removing one tip help after reordering? | `crpx_tanglegram_removal_scores()` | The remaining count, reduction, new fraction and a flag indicating whether both optima were proved, for one trial per tip. |
| What if I can remove up to $k$ tips? | `crpx_tanglegram_prune()` | A greedy sequence of at most $k$ strict improvements. |

For example, supply a Boolean array with one slot per species to find a smallest set of species whose removal eliminates crossings in a gene–species layout.

```c
#include <curupixa/phylogenetics.h>

crpx_status retain_species (crpx_tanglegram_workspace *w, size_t species,
                            bool *keep, size_t *retained)
{
  /* Run after the crossing search. keep[i] refers to result.second_order[i]. */
  bool globally_optimal;
  return crpx_tanglegram_noncrossing_subset (w, CRPX_TANGLEGRAM_SECOND, 1, keep,
                                             species, retained, &globally_optimal);
}
```

To count crossings with earlier and later tips, the calculation visits the order in both directions and keeps cumulative frequencies of opposite ranks in a Fenwick tree. The counts on either side sum to twice the crossing count because each crossing involves two tips on that side. Divide the count for a tip by the number of eligible pairs involving it. The fraction is zero if there are none. With paralogs, examine both counts and fractions because species with more copies have more opportunities to cross.

For $V$ nodes across the two trees and $E$ links, ranking takes $O(V+E\log V+V\log V)$ time.

For a fixed layout with one link per tip, read the opposite ranks in order on the selected side. Keeping a longest increasing subsequence retains the largest number of tips whose links do not cross. Here that number is six.

```text
First order       A B C D E F G H
Opposite ranks    1 3 4 2 5 7 8 6
Keep              A B C   E F G
```

For multiple links, give each tip the interval from its smallest to its largest opposite rank. Successive retained intervals may touch but their interiors must remain disjoint and in order. The algorithm in the [chapter on ordered subsequences](graphs.md#ordered-subsequences) takes $O(E+n\log n)$ time with $O(n)$ temporary storage for $n$ tips on the selected side. Unlinked tips are always retained.

Pass a budget of one to `crpx_tanglegram_noncrossing_subset()` for the minimum number of deletions in the current layout. Larger budgets allow other orders. Zero requests exhaustive enumeration. The `exact` flag refers to optimality across layouts. You may need to reorder the tips after pruning to reproduce a solution found in another layout. The original crossing solution remains available.

A common tip order permits different topologies. For agreement of the induced trees, see [maximum agreement subtrees](summaries.md) (MAST).

Removal scores and greedy pruning require a two-sided search. Each trial omits all incident links and reoptimises with the same options, retaining the inherited order as a candidate. A trial can only decrease the raw count or leave it unchanged. The fraction may rise when the denominator shrinks. Independent deletion costs up to $n$ further searches. Greedy pruning repeats these trials after each accepted deletion, breaking ties in the original result order. Even if each comparison is exact, a different sequence of deletions may remove more crossings under the same limit.

## Ranking a tree sample

To find taxa repeatedly involved in crossings, call `crpx_tree_space_tanglegram_rogues()` with a two-sided search method. Supply trees with the same unique tip names and allocate a contiguous array of `crpx_tanglegram_rogue` rows, one per taxon. Rows follow ascending tip ID in the reference tree or, for all pairs, in the first tree. The example accumulates the mean fractions in an existing vector in this order.

```c
#include <curupixa/phylogenetics.h>

crpx_status rank_sample (const crpx_tree_space *space, crpx_tanglegram_rogue *rows,
                         size_t taxa, double *sum, bool *exact)
{
  crpx_tanglegram_options options = {.method = CRPX_TANGLEGRAM_AUTO, .max_evaluations = 128};
  /* NULL selects all unordered pairs. false skips costly deletion trials. */
  crpx_status s = crpx_tree_space_tanglegram_rogues (space, NULL, &options, false,
                                                    rows, taxa, exact);
  if (s != CRPX_OK) return s;
  size_t n = crpx_tree_leaf_count (crpx_tree_space_get (space, 0));
  for (size_t i = 0; i < n; ++i) {
    /* rows[i].tip identifies the taxon, rows[i].rank its position with ties. */
    sum[i] += rows[i].mean_fraction;
  }
  return CRPX_OK;
}
```

For each pair of trees on $n$ taxa, divide the number of crossings involving tip $i$ by $n-1$, its number of possible partners. Use zero for a single tip. Rank 1 denotes the largest weighted mean fraction (`mean_fraction`). Equal means receive the same rank, for example 1, 1, 3. `variance` gives the weighted population variance of the fractions.

`exclusion_frequency` gives the weighted fraction of comparisons in which a largest noncrossing subset excluded the tip. Only one such subset per layout contributes, even in a tie. Set `reoptimise = true` for `mean_improvement`, the mean decrease in the crossing count after deleting the taxon and reordering. Otherwise this field is `NAN`.

With a reference, each entry contributes its multiplicity $w_j$ divided by $N=\sum_j w_j$. Without a reference, require at least two draws. Each pair of distinct entries contributes $w_j w_k/\binom{N}{2}$. Pairs of copies from the same entry contribute zero crossings and remain in the denominator. For $M$ entries, the reference approach streams $M$ comparisons. All-pairs mode stores the prepared trees and visits $M(M-1)/2$ pairs. Both reuse worker storage.

Different optimal layouts can place the same crossing on different tips. The order in which solutions are found, the reference and the starting orders can therefore affect the ranks. The `exact` flag records whether the optima were proved for the crossing searches and any requested deletion trials. The ranks describe conflicts in tip order. For distance-based rankings in the same output order, see [Taxon scores and diversity](taxon-scores.md).

## Benchmark

At 500 tips on each side, alternating search took 243 µs per random pair after preparation, compared with 163 µs for ordering by mean rank and 722 µs for `CRPX_TANGLEGRAM_CERTIFY`. Ordering by mean rank often gave more crossings. See the [timings, allocation costs and solution comparisons](tree-algorithms.md#tanglegram-measurements).

## References

- Fernau, Kaufmann and Poths (2005), *Comparing trees via crossing minimization*, study the combinatorial tree comparison problem.
- Buchin et al. (2012), *Drawing (complete) binary tanglegrams: hardness, approximation, fixed-parameter tractability*, analyse two-sided crossing minimisation.
- Fenwick (1994), *A new data structure for cumulative frequency tables*, describes the prefix sums used to count inversions.
- The interval extension, search policy and sample ranks here specify Curupixá’s conventions. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_tanglegram.c) independently enumerate legal orders and retained subsets on small examples.
