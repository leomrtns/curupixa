# Tree distributions and search

[Inference](inference.md) · Include `<curupixa/inference.h>` and link `curupixa::inference`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Fit and draw from a sample](#fitted-treespace-distributions) | [treespace_sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h) | `crpx_treespace_distribution_new()`, `crpx_treespace_distribution_sample()` |
| [Explicit rooted CCP](#empirical-amalgamation) | [amalgamation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/amalgamation.h) | `crpx_amalgamation_new_weighted()`, `crpx_amalgamation_sample()` |
| [Optimise a score](#independent-optimisation-and-acceptance) | [tree_search.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_search.h) | `crpx_tree_search_nni()` |
| [Accept a proposal](#acceptance-decisions) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_metropolis_accept()` |
| [Score a DTL history](#conditional-dtl-history-probabilities) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_dtl_minimum_cost_history_log_probability()` |

## Fitted treespace distributions

Fit a [tree space](trees.md#newick-and-nexus) with one common set of uniquely named tips. The logical flag selects rooted clades or unrooted splits.

`crpx_treespace_distribution_new()` takes a snapshot of the sample. Entry weight equals multiplicity times an optional likelihood factor. Supply factors directly or on the log scale. In log mode, subtracting a common offset preserves the normalised weights and minus infinity denotes zero mass.

Each worker supplies its own random callback state and receives an owned tree. A failed draw may advance the stream.

```c
#include <curupixa/inference.h>

static double uniform_draw (void *state)
{
  return crpx_rng_stream_double (state);  /* Advance the caller's stream. */
}

crpx_status sample_ccp (const crpx_tree_space *space, crpx_rng_stream *rng,
                        crpx_tree **out, double *log_probability)
{
  crpx_treespace_distribution *fit = NULL;
  *out = NULL;
  /* Use the sample multiplicities and a common taxon set. */
  crpx_status status = crpx_treespace_distribution_new (space, NULL, false, &fit);
  if (status == CRPX_OK)
    status = crpx_treespace_distribution_sample (fit, CRPX_TREESPACE_SAMPLE_CCP,
                                                 NULL, uniform_draw, rng, out, log_probability);
  crpx_treespace_distribution_free (fit);  /* The caller owns the sampled tree. */
  return status;
}
```

Initialise `rng` with `crpx_rng_stream_init()` once. Move the draw into a loop to reuse the fitted model. Use `crpx_treespace_distribution_has_ccp()` to check availability and `crpx_treespace_distribution_log_probability()` to score another topology. A topology outside the fitted support gives minus infinity. `crpx_treespace_distribution_entry_probability()` reports the probability of a particular input entry.

| Sampling mode | Construction and probability contract |
| --- | --- |
| `CRPX_TREESPACE_SAMPLE_EMPIRICAL` | Draw an original tree according to entry mass. Exact topology probability sums the mass of duplicate entries. Sampled branch lengths are retained. |
| `CRPX_TREESPACE_SAMPLE_CCP` | Draw conditional child divisions, allowing new combinations absent from the input. Requires binary input divisions. The matching evaluator returns exact topology probability under this fitted model. |
| `CRPX_TREESPACE_SAMPLE_SPLITS` | Sample a support-weighted ordering of relationships and greedily retain compatible ones. Can return multifurcations. |
| `CRPX_TREESPACE_SAMPLE_QUARTETS` | Sample observed quartet resolutions and use them to bias the compatible-feature ordering. Enumeration has an explicit cost limit. It is a stochastic greedy heuristic and can return multifurcations. |

For unrooted conditional clade probabilities (CCP), the alphabetically first tip orients every split during fitting, sampling and evaluation. The distribution conditions on this choice and returns unrooted trees. New combinations of observed divisions can occur. Unobserved divisions have probability zero. The factorisation follows [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054).

The split and quartet heuristics retain every taxon and leave lengths unset. `crpx_treespace_sampling_options_init()` sets a limit of 100,000 quartets. Adjust `max_quartets` before drawing. Multiple construction orders can yield the same topology, so a single order’s probability would undercount its mass. Pass a null probability output for these draws. Requesting a log probability returns `CRPX_ERROR_UNSUPPORTED`.

For an independent Metropolis–Hastings proposal, use the empirical or CCP evaluator to obtain forward and reverse topology probabilities. Include any proposal factors for lengths and other parameters. If the fitted distribution changes during the chain, check that the adaptation preserves the target distribution.

## Empirical amalgamation

Use `amalgamation.h` when you have rooted binary trees and explicit tip correspondences. For unrooted samples use the [reference-tip model](#fitted-treespace-distributions).

`crpx_amalgamation_new()` constructs an empirical conditional-clade distribution from weighted rooted binary sample trees. Every sample contains the same uniquely identified gene copies; explicit tip arrays provide correspondence, independently of labels or species membership. It records counts for each observed clade and each of its binary splits. Split probabilities are split counts divided by parent-clade counts. Immutable models can be shared among workers.

`crpx_amalgamation_log_probability()` sums the log conditional split probabilities. An absent clade or split has probability zero. `crpx_amalgamation_sample()` samples the same conditional splits to assemble a new tree, potentially combining splits in a way absent from the original sample. A caller-owned uniform callback supplies randomness. Generated tips receive caller-supplied unique labels; branch lengths are absent. Each paralog has a distinct tip identity.

For direct access to a conditional clade distribution (CCD), iterate over `crpx_amalgamation_clades()`. Read a clade with `crpx_amalgamation_clade_words()` and `crpx_amalgamation_clade_weight()`. For each division up to `crpx_amalgamation_split_count()` call `crpx_amalgamation_split()`. Keep the model alive while using borrowed masks. Create `crpx_amalgamation_workspace_new()` for repeated scoring, then release the workspace with `crpx_amalgamation_workspace_free()` and the model with `crpx_amalgamation_free()`.

The empirical conditional-clade construction follows the amalgamation principle described by [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054). Clade lookup uses open-addressed hashing with full-mask collision checks and geometrically grown storage. The expected mask lookup work is proportional to nodes times mask words; observed division lists and validation add their own costs. `crpx_amalgamation_new_weighted()` accepts finite non-negative real weights, including fractional counts. Evaluations reuse mask storage and repeat validation and traversal. Each sample allocates its output tree and temporary arrays.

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
The partition sums over histories for the supplied gene and species trees. Tied histories each contribute their own mass. The function evaluates the fixed-root partition first and then minimises the cost, leaving the mapping available for extraction. Use a separate workspace per worker.

Both trees must be logically rooted. Use the [minimum-cost DTL evaluator](dtl.md) for optimisation alone or to search over gene roots.
