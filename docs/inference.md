# Tree distributions and search

[Capability map](README.md) · Include `<curupixa/inference.h>` and link `curupixa::inference`.

Draw from a fitted distribution, evaluate a specified tree or supply a score for topology search. For one summary of a sample use [consensus and representatives](summaries.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Fit and draw from a sample](#fitted-treespace-distributions) | [treespace_sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h) | `crpx_treespace_distribution_new()`, `crpx_treespace_distribution_sample()` |
| [Explicit rooted CCP](#empirical-amalgamation) | [amalgamation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/amalgamation.h) | `crpx_amalgamation_new_weighted()`, `crpx_amalgamation_sample()` |
| [Tree priors and resolutions](priors.md#tree-priors) | [tree_prior.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) | `crpx_tree_prior_sample()`, `crpx_tree_prior_log_density()` |
| [Branch rates](priors.md#molecular-clocks) | [molecular_clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/molecular_clock.h) | `crpx_clock_sample()`, `crpx_clock_log_density()` |
| [Optimise a score](#independent-optimisation-and-acceptance) | [tree_search.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_search.h) | `crpx_tree_search_nni()` |
| [Accept a proposal](#acceptance-decisions) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_metropolis_accept()` |
| [Score a DTL history](#conditional-dtl-history-probabilities) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `crpx_dtl_minimum_cost_history_log_probability()` |

## Fitted treespace distributions

Fit a [tree space](trees.md#newick-and-nexus) with one common set of uniquely named tips. The logical flag selects rooted clades or unrooted splits.

[Public functions and declarations](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h). `crpx_treespace_distribution_new()` prepares an immutable distribution snapshot. Multiplicity is multiplied by optional linear or log likelihood factors, and log factors allow a common scale to be removed before normalisation. Negative infinity denotes zero mass in log mode. Every worker supplies its own random callback state and receives its own output tree. A failed draw may consume random numbers.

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
| `CRPX_TREESPACE_SAMPLE_SPLITS` | Sample a support-weighted ordering of relationships and greedily retain compatible ones. Can return multifurcations. No exact topology-density evaluator is claimed. |
| `CRPX_TREESPACE_SAMPLE_QUARTETS` | Sample observed quartet resolutions and use them to bias the compatible-feature ordering. Enumeration has an explicit cost limit. It is a stochastic greedy heuristic and can return multifurcations. |

Unrooted CCP uses the same fixed alphabetical reference tip throughout fitting, sampling and evaluation. Its output remains logically unrooted. This defines a reference-tip conditional distribution; it does not marginalise over arbitrary biological root positions. Unsupported clades or divisions receive probability zero. A possible new tree is assembled from supported parts, not from arbitrary novel clades. The parent-conditioned factorisation follows [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054); no reconciliation model is needed for this component.

The split and quartet heuristics return all taxa with lengths absent. Multiple construction orders can yield a single topology. `crpx_treespace_sampling_options_init()` sets the enumeration limit to 100,000 quartets. Adjust `max_quartets` before drawing. Requesting a log probability for those modes returns `CRPX_ERROR_UNSUPPORTED`; pass a null probability output for heuristic draws. They must not be used as though they supplied an exact independent Metropolis–Hastings proposal density. Empirical and CCP modes provide matching evaluators for callers that need such densities, subject to any separately required branch or parameter proposal factors.

A stationary MCMC target requires correct forward and reverse proposal probabilities. Fitting or adapting a treespace model during a chain also requires an explicit adaptation policy; the sampling API alone does not establish stationarity. Independent empirical sampling, fitted-distribution sampling and posterior inference are distinct statistical operations.

## Empirical amalgamation

The [summary interface](summaries.md#point-estimates) describes point estimators; the [distribution interface](#fitted-treespace-distributions) describes sampling modes. The direct `amalgamation.h` interface below requires explicitly rooted inputs; `treespace_sampling.h` also provides an unrooted reference-tip conditional model.

`crpx_amalgamation_new()` constructs an empirical conditional-clade distribution from weighted rooted binary sample trees. Every sample contains the same uniquely identified gene copies; explicit tip arrays provide correspondence, independently of labels or species membership. It records counts for each observed clade and each of its binary splits. Split probabilities are split counts divided by parent-clade counts. Immutable models can be shared among workers.

`crpx_amalgamation_log_probability()` multiplies those conditional split probabilities in log space. An absent clade or split has probability zero. `crpx_amalgamation_sample()` samples the same conditional splits to assemble a new tree, potentially combining splits in a way absent from the original sample. A caller-owned uniform callback supplies randomness. Generated tips receive caller-supplied unique labels; branch lengths are absent. A gene-copy-to-species map remains separate, so paralogs need no special change to this distribution.

For direct access to a conditional clade distribution (CCD), iterate over `crpx_amalgamation_clades()`. Read a clade with `crpx_amalgamation_clade_words()` and `crpx_amalgamation_clade_weight()`. For each division up to `crpx_amalgamation_split_count()` call `crpx_amalgamation_split()`. Keep the model alive while using borrowed masks. Create `crpx_amalgamation_workspace_new()` for repeated scoring, then release the workspace with `crpx_amalgamation_workspace_free()` and the model with `crpx_amalgamation_free()`.

The empirical conditional-clade construction follows the amalgamation principle described by [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054). Clade lookup uses open-addressed hashing with full-mask collision checks and geometrically grown storage. The expected mask lookup work is proportional to nodes times mask words; observed division lists and validation add their own costs. `crpx_amalgamation_new_weighted()` accepts finite non-negative real weights, and public queries expose fitted clade masks, weights and conditional divisions. Evaluator workspaces retain mask capacity, but validation/traversal still perform preparation; each sample allocates its output tree and construction scratch.

## Independent optimisation and acceptance

`crpx_tree_search_nni()` minimises a finite caller-supplied objective by steepest descent; logical rootedness selects rooted or unrooted binary NNI neighbours. It clones the starting tree once; stable tip IDs preserve explicit maps. The callback can evaluate ordinary likelihood, reconciliation costs, a sum of per-locus quartet scores or another objective, using its own parameters and reusable state. The callback must be deterministic for fixed parameters and refresh any topology-dependent snapshots. The final callback evaluates the returned topology so numerical caches describe that result.

`crpx_tree_search_unrooted_nni()` adds the exchanges across the unrooted edge represented by the artificial root's two child edges. This matters for quartet and unrooted RF objectives: rooted moves adjacent to that root otherwise only relocate it. The same implementation performs both searches. The explicit unrooted entry point accepts a degree-two or degree-three storage root. For degree three it inserts a computational degree-two root in its copy while preserving existing tip IDs. Explicitly rooted input emits a warning and the returned copy is unrooted.

The search stops at a strict local optimum or a caller-selected move limit. Its result distinguishes those outcomes. Branch lengths remain attached to node IDs during swaps; their optimisation is the caller's responsibility.

Use the negative log likelihood when maximising a likelihood. The objective receives a borrowed trial tree, a user pointer and a score output. With `max_moves=0`, search continues until a complete neighbourhood gives no strict improvement. Inspect `result.local_optimum` and release `result.tree` with `crpx_tree_free()`. The search establishes local optimality only.

### Acceptance decisions

[Reversible moves](moves.md) and acceptance are separate operations. Supply the log target change, log reverse-to-forward proposal ratio (including any Jacobian) and $\log U$ for $U$ uniform in $[0,1)$. The application commits or rolls back the proposal after a successful return.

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

`crpx_dtl_minimum_cost_history_log_probability()` returns the minimum cost, log partition and conditional log probability of one selected minimum-cost history:
$$
\log P(h_*\mid G,S,C)=-C(h_*)-\log Z.
$$
This is normalised over reconciliations of the supplied trees, not over possible gene-tree topologies. Equal-cost histories retain separate probabilities. The function calls the explicit fixed-root log-partition calculation, then the recommended reconciliation kernel, reusing workspace capacity and leaving minimum-cost mappings available. The same mutable workspace must not be shared across simultaneous evaluations.

Both trees must be logically rooted. Use the [minimum-cost DTL evaluator](dtl.md) for optimisation alone or to search over gene roots.
