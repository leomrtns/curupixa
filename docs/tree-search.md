# Tree search and proposal acceptance

[Inference](inference.md) · Include `<curupixa/inference.h>` and link `curupixa::inference`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Optimise a score](#independent-optimisation-and-acceptance) | [tree_search.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_search.h) | `crpx_tree_search_nni()` |
| [Accept a proposal](#acceptance-decisions) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_metropolis_accept()` |
| [Score a DTL history](#conditional-dtl-history-probabilities) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_dtl_minimum_cost_history_log_probability()` |

For empirical and conditional topology proposals see [tree distributions and sampling](tree-distributions.md).

## Independent optimisation and acceptance

`crpx_tree_search_nni()` minimises a finite caller-supplied objective by steepest descent. Logical rootedness selects rooted or unrooted binary NNI neighbours. It clones the starting tree once. Stable tip IDs preserve explicit maps. The callback can evaluate negative log likelihood, reconciliation costs, a sum of per-locus quartet scores or another objective, using its own parameters and reusable state. The callback must be deterministic for fixed parameters and refresh any topology-dependent snapshots. The final callback evaluates the returned topology so numerical caches describe that result.

`crpx_tree_search_unrooted_nni()` adds the exchanges across the unrooted edge represented by the artificial root's two child edges. This matters for quartet and unrooted RF objectives: rooted moves adjacent to that root otherwise only relocate it. The same implementation performs both searches. The explicit unrooted entry point accepts a degree-two or degree-three storage root. For degree three it inserts a computational degree-two root in its copy while preserving existing tip IDs. Explicitly rooted input emits a warning and the returned copy is unrooted.

Swaps keep lengths attached to node IDs. If the objective requires fitted lengths, include the fit in the scoring callback.

The objective receives a borrowed trial tree, a user pointer and a score output. With `max_moves=0`, search continues until a complete neighbourhood gives no strict improvement. Inspect `result.local_optimum` and release `result.tree` with `crpx_tree_free()`.

### Acceptance decisions

After a [reversible move](moves.md), supply the log target change, log reverse-to-forward proposal ratio (including any Jacobian) and $\log U$ for $U$ uniform in $[0,1)$. On success, commit if `*accepted` is true and roll back otherwise.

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

For the selected minimum-cost history $h_*$, `crpx_dtl_minimum_cost_history_log_probability()` returns its cost, the log partition and the conditional log probability
$$
\log P(h_*\mid G,S,C)=-C(h_*)-\log Z.
$$
The partition sums over histories for the supplied gene and species trees. The sum includes each tied history separately. The function evaluates the fixed-root partition first and then minimises the cost, leaving the mapping available for extraction. Use a separate workspace per worker.

Both trees must be logically rooted. Use the [minimum-cost DTL evaluator](dtl.md) for optimisation alone or to search over gene roots.
