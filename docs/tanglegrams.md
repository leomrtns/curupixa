# Tanglegrams and rogue taxa

[General phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. [tanglegram.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tanglegram.h) declares the public types and calls.

A tanglegram connects corresponding tips across two trees. A pair of links crosses if its endpoints appear in opposite orders. Reordering the children of internal nodes changes the drawing while preserving the topology.

| Question | Start with |
| --- | --- |
| How many links cross before and after rotation? | [Count and minimise crossings](#optimising-the-orders) |
| How can I compare many gene families with a species tree? | [Reuse the species topology](#one-reference-and-many-families) |
| Which taxa account for the crossings? | [Score tips, find a minimum removal set or reoptimise](#which-tips-to-remove) |
| Which taxa repeatedly disagree across a sample? | [Calculate a rank vector](#ranking-a-tree-sample) |

## Optimising the orders

For ordinary trees with the same unique tip names, prepare one link per taxon. Use `crpx_tanglegram_score()` for the supplied tip orders. The example returns their raw crossing count and the fraction of eligible pairs that cross after local optimisation. The flag indicates whether the search established the minimum.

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

Raw scoring visits the tips in the snapshots’ traversal order, without rotating either tree. For example, ABCD opposite ACBD has one crossing in six eligible pairs. Call `crpx_tanglegram_crossing_fraction()` immediately after scoring for that fraction. When comparing a collection, apply the same ordering convention to all inputs. Local search can depend on which tree is first. For a symmetric heuristic score, use the smaller count from both argument orders with the same settings.

For unequal trees use `crpx_tanglegram_workspace_new(a, b, links, count, &w)`. Each `crpx_tanglegram_link` holds the two original tip IDs. Both constructors own their snapshots and copy the links. Inputs can be freed immediately. On failure, check the returned status with `crpx_status_string()`. A missing, duplicated or unmatched name makes the matched constructor fail. The result borrows `first_order` and `second_order`, including unlinked tips, until the next search, successful rebind or workspace destruction.

### Scores and rooting

`result.crossings` counts unordered crossing link pairs. Duplicate links count with their multiplicity. Pairs sharing an endpoint cannot cross. The denominator returned by `crpx_tanglegram_crossing_fraction()` counts only pairs with distinct endpoints on both sides. With $n$ one-to-one links it is $n(n-1)/2$. With no eligible pairs both outputs are zero.

Distinct topologies can have zero crossings. For example, `((A,B),(C,D));` and `(A,(B,(C,D)));` both admit the order ABCD. The fraction measures disagreement in tip order and fails the identity condition of a metric.

Each tree supplies its own logical rootedness. Rooted subtrees occupy contiguous blocks. An unrooted split may wrap around the ends of the order. The algorithm represents these embeddings by circular orders and tries cuts between successive tips. For each link on the first tip, moving that tip to the end adds one crossing per larger opposite rank and removes one per smaller rank. Summing over the moved tip’s links cancels within-tip terms. All cuts of one circular order therefore cost one linear scan. An exact search covers every embedding independently of the storage root. A limited search can depend on that orientation. Both trees retain their original structure and flags.

Ordinary optimisation ignores lengths. To score the retained layout with a different emphasis, pass a symmetric pair-weight function to `crpx_tanglegram_weighted_crossings()`. For example, weight pairs by patristic distance on the first tree after checking its branch lengths. The callback receives both links and caller data, writes a finite non-negative weight and returns a status. The two totals sum the weights of crossing and eligible pairs respectively. Divide only when the eligible total is positive. This separate evaluation visits all link pairs in quadratic time.

### Choosing a search

`crpx_tanglegram_optimise(w, budget, &result)` and zero-initialised options now select alternating local search. Zero allows the local search to converge. One evaluation gives the supplied-order score. Each call restarts from the snapshots.

To reproduce the former AUTO policy, call `crpx_tanglegram_search(w, &options, &result)` with `options.method = CRPX_TANGLEGRAM_CERTIFY`. Only this method attempts a global crossing search. A zero budget here permits exhaustive enumeration, which can take exponential time. Use a finite budget for larger trees.

| `options.method` | Calculation |
| --- | --- |
| `CRPX_TANGLEGRAM_CERTIFY` | Start with mean descendant ranks from both directions, refine the best layout using crossing counts and try the original order independently on rooted binary trees. Search for a global certificate when feasible. |
| `CRPX_TANGLEGRAM_AUTO`, `CRPX_TANGLEGRAM_ALTERNATE` | Alternate one-sided optimisations until a full round stops improving the score. This is the default for repeated comparisons. |
| `CRPX_TANGLEGRAM_MEAN_RANK` | Sort children by the mean opposite rank of their descendant links. Fast screening with potentially higher crossing counts. |
| `CRPX_TANGLEGRAM_ORDER_FIRST`, `CRPX_TANGLEGRAM_ORDER_SECOND` | Change only the named side. Keep the other tree’s supplied order fixed. |

The default `starts=0` selects two initial directions for CERTIFY and one for the other two-sided methods. A value of one starts by ordering the first tree. A value of two tries both directions. Larger values add reproducible shuffles controlled by `seed`. CERTIFY with one start omits the independent binary restart. Equal best costs retain the first solution.

`evaluations` counts the initial order, candidate passes and lower-bound calculations. A positive budget is a ceiling. CERTIFY skips enumeration when the estimated number of orders exceeds eight times the budget. A false `exact` means the count is an upper bound. True certifies zero or a completed optimisation for the selected objective, which includes the fixed-side constraint in a one-sided call.

### How a pass works

For a fixed opposite order, let $r(a)$ be the opposite rank of link $a$. Putting child block $A$ before $B$ costs

$$
C(A,B)=\sum_{a\in A}\sum_{b\in B} [r(a)>r(b)].
$$

Each link pair with distinct source tips contributes at exactly one node, their lowest common ancestor. Rotations below that node leave the two descendant sets unchanged. A binary node can therefore choose the cheaper of $C(A,B)$ and $C(B,A)$ independently. Ties preserve its current orientation. A traversal from descendants to ancestors merges sorted rank lists and counts inversions during each merge.

With $V$ nodes, $E$ links and height $h$, a binary pass takes $O(V+Eh)$ time and $O(V+E)$ storage. Balanced trees give logarithmic height. A caterpillar can require quadratic work. Initial scoring and mean-rank passes on binary trees use a Fenwick tree in $O(V+E\log V)$ time.

At a polytomy of degree $d$ the exact pass computes all block-pair costs and tries each child as the last member of each subset. The recurrence is $F(S)=\min_{j\in S}[F(S\setminus\{j\})+\sum_{i\in S\setminus\{j\}}C(i,j)]$ with $F(\varnothing)=0$. The subset step takes $O(d^2 2^d)$ time and $O(2^d+d^2)$ storage. For $m$ descendant links, block comparisons and sorting for the next ancestor cost $O(dm+m\log m)$. If any node on the moving side has more than ten children, that side uses mean ranks during heuristic passes. Unary vertices and polytomies retain their degrees.

A one-sided pass solves the rooted problem exactly up to that degree limit. Two-sided global search can then enumerate just the other side. On a rooted enumerated tree, assigning tied ranks within undecided subtrees omits their internal crossings and gives a lower bound. Branches with bounds at least as high as the best score can be skipped. When neither side has an exact one-sided solver, the full search enumerates both sets of permutations and includes cuts on unrooted sides. Worst-case search is exponential for binary trees and factorial in node degrees.

## One reference and many families

For one family, the [mapped distances chapter](paralogs.md#mapped-tree-distances) describes `crpx_gene_species_tanglegram_new()`. For repeated comparisons, prepare the species tree once with `crpx_tanglegram_tree_new(species, &reference)`. Workers may share the immutable reference. Each gene tip has one mapping indexed by its original node ID. Several tips may map to the same species. Species without copies remain in the order.

```c
#include <curupixa/phylogenetics.h>

crpx_status compare_families (const crpx_tree *species, const crpx_tree *const *genes,
                              const crpx_node_id *const *mapping, size_t count,
                              uint64_t *crossings)
{
  crpx_tanglegram_tree *reference = NULL;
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

To reuse both storage and topology, start each worker with `crpx_tanglegram_workspace *w = NULL`. Prepare each family with `crpx_tanglegram_tree_new()`, then call `crpx_tanglegram_workspace_bind(&w, family, reference, links, count)`. This copies the links and reuses buffers when they fit. Both snapshots are borrowed. Release the previous family after the next successful bind. A failed bind preserves the previous pair. For a single prepared pair use `crpx_tanglegram_workspace_new_prepared()`. Free the workspace before the last snapshots and release each snapshot with `crpx_tanglegram_tree_free()`.

## Which tips to remove

After scoring or searching, choose `CRPX_TANGLEGRAM_FIRST` or `CRPX_TANGLEGRAM_SECOND`. Allocate one row per tip on that side. Rows and masks follow the corresponding result order. With the gene tree first, the two sides analyse individual copies and whole species respectively.

| Question | Function | Result |
| --- | --- | --- |
| How many crossings touch each tip now? | `crpx_tanglegram_tip_scores()` | Incident count, eligible pairs, fraction and one-based descending count rank. Ties share rank. |
| How few tips must I remove for zero crossings? | `crpx_tanglegram_noncrossing_subset()` | A Boolean keep vector and the number retained. |
| How much would removing one tip help after reordering? | `crpx_tanglegram_removal_scores()` | One trial per tip, reporting the remaining count, its reduction, the new fraction and exactness. |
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

Two Fenwick passes count crossings with earlier and later tips. The incident counts on either side sum to twice the crossing count. The fraction at each tip divides by its incident eligible pairs and is zero when there are none. Ranking takes $O(V+E\log V+V\log V)$ time. With paralogs, examine both counts and fractions because species with more copies have more opportunities to cross.

For a fixed layout, read the opposite ranks in source order. In the example below the longest increasing subsequence retains six tips.

```text
First order       A B C D E F G H
Opposite ranks    1 3 4 2 5 7 8 6
Keep              A B C   E F G
```

For multiple links, give each tip the interval from its smallest to its largest opposite rank. Successive retained intervals may touch. Removing one species then removes all links to its copies together. The algorithm in the [ordered subsequences chapter](graphs.md#ordered-subsequences) solves this in $O(E+n\log n)$ time with $O(n)$ scratch for $n$ source tips. Unlinked tips always survive.

Pass a subset budget of one for the exact minimum deletions in the current layout. Larger budgets search other orders for a larger subset. Zero requests exhaustive enumeration. The subset’s `exact` flag concerns global optimality across layouts. A mask found in a different layout may require reordering after pruning. The original crossing solution remains available. A common leaf order permits different topologies, whereas MAST (see the [representative trees chapter](summaries.md)) requires agreement of the induced trees.

Removal scores and greedy pruning require a two-sided search. Each trial omits all incident links and reoptimises with the same options, retaining the inherited order as a candidate. A trial can only decrease the raw count or leave it unchanged. The fraction may rise when the denominator shrinks. Independent deletion costs up to $n$ further searches. Greedy pruning repeats these trials after each accepted deletion, breaking ties in the original result order. Even exact individual comparisons give a heuristic path for a fixed removal budget.

## Ranking a tree sample

`crpx_tree_space_tanglegram_rogues()` returns one `crpx_tanglegram_rogue` row per taxon in ascending node ID order of the reference, or the first entry for all-pairs analysis. All trees must have the same unique tip names. Allocate one contiguous array of structures. Each row holds its tip ID, rank and four numbers directly. The example adds the mean fractions to an existing vector in the same order.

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

For each layout, the score of tip $i$ is its incident crossing count divided by $n-1$, or zero for a single tip. Rank 1 denotes the largest weighted mean fraction. Equal means receive the same rank, for example 1, 1, 3. `variance` is the weighted population variance of the fractions. `exclusion_frequency` is the weighted fraction of comparisons omitting this tip from one maximum noncrossing subset of the retained layout. Set `reoptimise=true` to obtain `mean_improvement`, the mean raw reduction in crossing count after deleting that taxon and reordering. Otherwise it is `NAN`.

With a reference, each entry contributes its multiplicity $w_j$ divided by $N=\sum_j w_j$. Without a reference, require at least two draws. Each pair of distinct entries contributes $w_j w_k/\binom N2$. Pairs of copies from the same entry contribute zero crossings and remain in the denominator. For $M$ entries, the reference approach streams $M$ comparisons. All-pairs mode stores the prepared trees and visits $M(M-1)/2$ pairs. Both reuse worker storage.

This ranking measures ordering conflict. Different optimal layouts can place the same crossing on different tips. The first optimal witness, the reference choice and heuristic starts can therefore affect the ranks. The output flag certifies the crossing searches, including requested deletion trials. It gives no statistical confidence level. The [Taxon scores and diversity chapter](taxon-scores.md) uses the same output order for distance-based rankings.

## Benchmark

Median search time in microseconds per pair, excluding preparation, across five passes on an AMD EPYC 9V74 with GCC 14.2 and `-O3`. The [driver and reproduction commands](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tanglegram.c) generate fixed-seed binary trees. The [TSV](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tanglegram.tsv) includes preparation, allocation requests, totals and pairwise comparisons with commit `db85aaf`.

| First tips / reference tips | Pairs | Previous | Mean rank | Alternate | Certify |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7 / 7 | 64 | 616 | 1.1 | 1.6 | 5.7 |
| 50 / 50 | 80 | 443 | 12.8 | 14.3 | 48.9 |
| 50 / 25 | 80 | 326 | 10.8 | 15.4 | 36.3 |
| 500 / 500 | 20 | 39,935 | 163 | 243 | 722 |
| 500 / 250 | 20 | 36,464 | 162 | 226 | 710 |
| 500 / 500, caterpillars | 12 | 45,881 | 154 | 393 | 966 |
| 500 / 500, five label swaps | 12 | 42,341 | 71 | 72 | 214 |

The Certify column records the former AUTO policy. CERTIFY and the previous exhaustive solver agreed on all 64 seven-tip optima. The other runs used a budget of eight times the first tree’s tip count. Mean rank was fastest overall but gave higher counts than the previous method on 17 of 20 random 500-tip pairs. ALTERNATE reproduced all 224 larger baseline counts. CERTIFY improved 169 and tied 55. These larger comparisons establish heuristic quality on this sample. Their global minima remain unknown.

A separate [fixed-order benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.tsv) used a fixed permutation of 500 links. Scoring the supplied rooted layout took 4.5 µs and gave 61,575 crossings. Alternating to convergence took 182 µs and reduced the count to 56,330. Neither call allocated memory after preparation.

For 500 copies against 250 species, a fresh pair requested about 99.5 kB versus 67.7 kB previously. Sharing the reference and rebinding the workspace reduced amortised requests to 25.0 kB and 4.8 allocations per family over 20 families. These figures sum requested bytes, excluding allocator overhead and internal library allocations. Live memory and elapsed time can vary independently of allocation volume.

## References

- Fernau, Kaufmann and Poths (2005), *Comparing trees via crossing minimization*, study the combinatorial tree comparison problem.
- Buchin et al. (2012), *Drawing (complete) binary tanglegrams: hardness, approximation, fixed-parameter tractability*, analyse two-sided crossing minimisation.
- Fenwick (1994), *A new data structure for cumulative frequency tables*, describes the prefix sums used to count inversions.
- The interval extension, search policy and sample ranks here specify Curupixá’s conventions. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_tanglegram.c) independently enumerate legal orders and retained subsets on small examples.
