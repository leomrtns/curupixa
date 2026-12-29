# Tree search and proposal acceptance

[Inference](inference.md) · Include `<curupixa/inference.h>` and link `curupixa::inference`.

To minimise a score, evaluate all local rearrangements and keep the best improvement. To sample trees in a Markov chain, propose a change at random and decide whether to accept it. These two uses of tree rearrangement require different calculations.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Optimise a score](#independent-optimisation-and-acceptance) | [tree_search.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_search.h) | `crpx_tree_search_nni()` |
| [Accept a proposal](#acceptance-decisions) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_metropolis_accept()` |
| [Score a history of duplications, transfers and losses (DTL)](#conditional-dtl-history-probabilities) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_dtl_minimum_cost_history_log_probability()` |

For empirical and conditional topology proposals see [tree distributions and sampling](tree-distributions.md).

## Independent optimisation and acceptance

A nearest-neighbour interchange (NNI) swaps two subtrees on opposite ends of an internal edge. For a rooted tree, exchange one child of an internal node with that node's sibling. `crpx_tree_search_nni()` selects rooted or unrooted moves according to the tree's logical rootedness. Supply a binary tree. The function clones the input once and preserves the tip identifiers so that existing maps to observations remain valid.

Each round evaluates a number of neighbours linear in the number of nodes. The search takes the move with the largest strict decrease in your objective. For a quantity to maximise, such as a log likelihood or a sum of quartet agreement scores, return its negative. Keep the objective deterministic for fixed inputs. Successive trials reuse one tree object. The pointer stays the same while the topology changes, so refresh cached quantities that depend on it. The last evaluation refreshes any cached values for the returned tree. The count in `result.evaluations` includes this call, the initial score and every trial, including rejected neighbours. The count in `result.moves` includes only accepted interchanges.

For example, minimise the Robinson–Foulds distance to a known reference tree. The initial quartet differs from the reference in one split. One exchange should reduce the distance from two to zero.

```c
#include <curupixa/inference.h>
#include <stdio.h>

/* Both trees use the same four tip names. Compare their unrooted splits. */
static crpx_status distance (const crpx_tree *trial, void *reference, double *score)
{
  size_t rf;
  crpx_status s = crpx_tree_rf_distance (trial, reference, false, &rf);
  if (!s) *score = (double)rf;
  return s;
}

int main (void)
{
  crpx_tree *start = NULL, *reference = NULL;
  crpx_tree_search_result result = {0};
  crpx_status s = crpx_tree_new_from_newick ("[&U] ((A,B),(C,D));", &start, NULL);
  if (!s) s = crpx_tree_new_from_newick ("[&U] ((A,C),(B,D));", &reference, NULL);
  /* A limit of zero allows the search to continue to a local optimum. */
  if (!s) s = crpx_tree_search_nni (start, distance, reference, 0, &result);
  if (!s) printf ("Moves %zu, final distance %.0f\n", result.moves, result.score);
  crpx_tree_free (result.tree);
  crpx_tree_free (reference);
  crpx_tree_free (start);
  return s != CRPX_OK;
}
```

Use `crpx_tree_search_unrooted_nni()` to request unrooted search explicitly. This is useful for objectives such as quartet agreement that ignore root position. When a binary storage root divides an internal edge, unrooted search also tries the two exchanges across that edge. Ordinary rooted moves adjacent to the storage root can simply relocate it. For a storage root with three children the search inserts a degree-two root halfway along its first child edge. That root remains in the returned copy for traversal. Explicitly rooted input gives a warning and the returned copy is unrooted.

Swaps keep lengths attached to node IDs. If the objective requires fitted lengths, fit them on a separate copy in the scoring callback.

The objective receives a borrowed trial tree, a user pointer and a score output. Never modify or retain the trial tree. An error status or a non-finite score stops the search and leaves the result unchanged. With `max_moves=0`, search continues until a complete neighbourhood gives no strict improvement. Inspect `result.local_optimum` to check whether the search reached this point before a move limit. A better tree may exist beyond the neighbours examined. Release `result.tree` with `crpx_tree_free()`.

### Acceptance decisions

Suppose a Metropolis–Hastings sampler proposes to replace tree $T$ by $T'$. For a target distribution $\pi$ and proposal probabilities $q$, the log acceptance probability is

$$
\min\left(0,\ \log\pi(T')-\log\pi(T)+\log q(T\mid T')-\log q(T'\mid T)\right).
$$

A uniform topology prior cancels from the target difference. The proposal terms cancel when the forward and reverse probabilities agree. Several rearrangements can yield the same topology. In that case, either sum the probabilities in each direction or pair each [individual rearrangement](moves.md#proposing-a-tree-topology) with its inverse. For the latter calculation, use `info.log_reverse - info.log_forward` for the operation actually drawn. Include the log absolute Jacobian if the move transforms continuous parameters. For example, a forward probability of $1/22$ and reverse probability of $1/44$ with unchanged target give acceptance probability $1/2$.

Supply the two log differences and $\log U$ for $U$ uniform in $[0,1)$. Initialise the stream once with `crpx_rng_stream_init()`. On success commit the edit when `*accepted` is true and roll it back otherwise. Undefined sums such as $+\infty-\infty$ give `CRPX_ERROR_INVALID_ARGUMENT` and leave the decision unchanged.

```c
#include <curupixa/inference.h>
#include <math.h>

crpx_status accept_move (double change, double log_ratio, crpx_rng_stream *rng, bool *accepted)
{
  /* A zero draw represents log(U) = minus infinity. */
  double u = crpx_rng_stream_double (rng);
  return crpx_metropolis_accept (change, log_ratio, u == 0.0 ? -INFINITY : log (u), accepted);
}
```

## Conditional DTL history probabilities

Given a gene tree $G$ and a species tree $S$, several histories of duplications, transfers and losses (DTL) can explain the same observations. For a cost function $C$, assign each allowed history $h$ weight $\exp[-C(h)]$. The sum of these weights is the partition function $Z$. For one selected minimum-cost history $h_*$, `crpx_dtl_minimum_cost_history_log_probability()` returns its cost, $\log Z$ and the conditional log probability

$$
\log P(h_*\mid G,S,C)=-C(h_*)-\log Z.
$$

Each tied history contributes separately to the sum. The reported probability concerns just the selected history. The function evaluates the fixed-root partition first and then minimises the cost, leaving the mapping available for extraction. Use a separate workspace per worker.

Both trees must be logically rooted. Use the [minimum-cost DTL evaluator](dtl.md) for optimisation alone or to search over gene roots.

## References

- [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) derives the acceptance rule for asymmetric proposals.
