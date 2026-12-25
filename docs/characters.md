# Discrete character models

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

A site can be a morphological character, an ordered category, a count or a sequence position. Start with a feature-by-taxon matrix and one state alphabet. For features with different alphabets, score each group under its own model and add log likelihoods if the groups are independent. See [continuous traits](traits.md#continuous-traits) for measurements and [ancestral reconstruction](traits.md) for internal states.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Build observations](#constructing-data) | [character_data.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_data.h), [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h) | `crpx_character_data_from_states()`, `crpx_character_data_from_alignment_dna()` |
| [Score characters](#one-analysis-workspace-per-worker) | [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h) | `crpx_character_analysis_new()`, `crpx_character_analysis_likelihood()` |
| [Nominal, ordinal, count and hidden states](#finite-state-features) | [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_rates()`, `crpx_substitution_model_ordered()` |
| [Branch length grids and independent gamma lengths](#branch-length-grids-and-independent-gamma-lengths) | [length_grid.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/length_grid.h), [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_grid()`, `crpx_substitution_model_gamma_grid()`, `crpx_substitution_model_gamma()` |
| [Branch models and derivatives](#branch-models-and-derivatives) | [likelihood.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood.h), [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h) | `crpx_likelihood_evaluate_branches()`, `crpx_likelihood_directions_new()` |
| [Site mixtures and ascertainment](site-models.md) | [site_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/site_models.h) | `crpx_site_likelihood_evaluate()`, `crpx_site_likelihood_reconstruct()` |
| [Proteins, codons and indels](sequences.md#sequence-models) | [sequence_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h) | `crpx_substitution_model_protein()`, `crpx_poisson_indel_evaluate()` |
| [HKY and F81](#models-and-statistical-assumptions) · [GTR and rates](#general-four-state-generators) | [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_hky()`, `crpx_substitution_model_gtr()` |
| [Score parsimony](#parsimony-models) | [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h), [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_character_analysis_parsimony()`, `crpx_parsimony_score()` |
| [Evaluate repeatedly](#repeated-evaluation-and-reconstruction) · [Bound truncation error](#bounded-approximation) | [likelihood.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood.h) | `crpx_likelihood_binding_new()`, `crpx_likelihood_evaluate_prepared()` |
| [Incremental evaluation](moves.md#accepted-and-trial-likelihoods) | [likelihood_session.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) | `crpx_likelihood_session_evaluate()` |

## Likelihood and parsimony

For a tree with tips A, B and C and complete non-negative lengths, this function scores one binary site. Its states are ordered by the `names` array. The [complete example](https://github.com/leomrtns/curupixa/blob/main/examples/discrete_characters.c) compares three branch models and parsimony.

```c
#include <curupixa/phylogenetics.h>

crpx_status score_site (const crpx_tree *tree, double *log_likelihood)
{
  const char *names[] = {"A", "B", "C"};
  const uint8_t states[] = {0, 0, 1};
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_character_analysis *worker = NULL;
  /* Three taxa, one site, unit weight and no pattern compression. */
  crpx_status status = crpx_character_data_from_binary (names, 3, 1, states, NULL, false, &data);
  if (status == CRPX_OK) status = crpx_substitution_model_poisson (2, &model);
  if (status == CRPX_OK) status = crpx_character_analysis_new (&worker);
  /* NULL options select the lengths on the tree. */
  if (status == CRPX_OK)
    status = crpx_character_analysis_likelihood (tree, data, model, NULL, worker, log_likelihood);
  crpx_character_analysis_free (worker);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  return status;
}
```

### Constructing data

Give every taxon a unique, non-empty name that matches a tree tip exactly. Tip and data order may differ. Constructors copy input arrays and return an opaque owned object; constructor failure sets its output pointer to `NULL`. The tree, data, model and analysis workspace have separate destructors.

Use `crpx_character_data_from_states()` for arbitrary discrete state indices `0..states-1`, with `SIZE_MAX` for an unknown observation. `crpx_character_data_from_binary()` accepts `0`, `1` and `UINT8_MAX` for unknown. `crpx_character_data_from_masks()` accepts nonzero sets of allowed states for up to 64 states; the low bit denotes state zero. `crpx_character_data_from_tip_likelihoods()` accepts nonnegative finite observation weights for any positive state count, including counts above 64. At least one state per taxon/site must have positive weight. `crpx_character_data_from_alignment_dna()` converts an existing DNA alignment and preserves IUPAC ambiguities.

State and mask inputs have site-major layout `[site][taxon]`. General observation-weight inputs have layout `[site][taxon][state]`. An unknown observation has weight one for every state. These are likelihood weights for the observation conditional on the true state; normalising an ambiguous observation to sum to one changes its likelihood by a constant and is unnecessary.

Optional compaction combines exactly equal columns and sums their nonnegative integer site weights with overflow checks. Pattern values use `[pattern][taxon][state]` layout. Read `crpx_character_data_patterns()` for the compressed count. `crpx_character_data_pattern_data()`, `crpx_character_data_pattern_weights()` and `crpx_character_data_site_patterns()` return borrowed arrays of values, weights and original-site-to-pattern indices. Their lifetimes end when the object is freed. Zero site weights are permitted. Empty alignments with zero sites evaluate to zero total log likelihood or parsimony score after taxon/model validation.

Use `crpx_character_data_find_taxon()` to get a data index by name and `crpx_character_data_name()` for the reverse lookup. `crpx_character_data_map_tips()` fills one node ID per taxon in data order. Allocate `crpx_character_data_taxa()` entries. Use `crpx_character_data_sites()` for the input column count and `crpx_character_data_total_weight()` for the sum of site weights.

Dense pattern storage costs $O(PNS)$ doubles for $P$ patterns, $N$ taxa and $S$ states. Construction can temporarily reserve space for every input column before shrinking to the distinct patterns.

### One analysis workspace per worker

Create an unbound `crpx_character_analysis`, then call `crpx_character_analysis_likelihood()` or `crpx_character_analysis_parsimony()`. Each call validates the taxon mapping. The workspace borrows the inputs for the duration of each call. Immutable data/models and a read-only tree can be shared across workers with separate analysis workspaces. Mutating or freeing a shared tree requires application-level synchronisation.

For several trees and one observation set, use `crpx_character_analysis_likelihood_batch()` or `crpx_character_analysis_parsimony_batch()`. Create one `crpx_character_analysis_new()` workspace for each [worker slot](parallelism.md), pass the array and slot count and release each with `crpx_character_analysis_free()` after the last batch. Supply a score and optionally a status per tree. Each tree follows the scalar rooting, length and polytomy rules. Pattern order within a tree remains fixed.

Both batches return totals. Likelihood scoring reuses one pattern of partials per worker, even when `retain_partials` is set. Leave `edge_values` null to use individual tree lengths in fixed mode. An override array applies to every tree in node ID order. Repeat a selected tree with a scalar call for per-pattern scores or partial vectors.

The likelihood method accepts an immutable substitution model and branch options. NULL branch options use each non-root node's stored incoming-edge length. The numerical likelihood workspace is available through a borrowed accessor for per-pattern log likelihoods and scaled partial-vector inspection. Refreshing an evaluation invalidates previous borrowed numerical views.

In sitewise exponential mode, each edge length has an independent exponential prior at each site. The log likelihood for patterns $p$ with weights $w_p$ is
$$
\sum_p w_p\log\left[\sum_{\text{ancestral states}}\pi_{\text{root}}\prod_e\mathbb E_{t_e}\{P_e(t_e)\}\right].
$$
Sharing a single random length per edge across an alignment changes the integral. See the [two-site example](#sitewise-and-shared-edge-marginal-likelihoods).

`crpx_likelihood_options_init()` sets fixed-length defaults. Set `branch_mode=CRPX_BRANCH_SITEWISE_EXPONENTIAL` and `mean_branch_length` to average each supplied edge with the same exponential mean. Alternatively, `edge_values` gives one nonnegative value per node: fixed lengths or exponential means according to the selected mode. The root entry is ignored.

An artificial binary root splits one unrooted edge into two supplied edges. For fixed lengths their sum determines the transition along that edge. With independent exponential priors, those two edge lengths instead sum to a different prior from one exponential length. Set `collapse_binary_root=true` and provide `root_edge_value` to treat the two root-child edges as one kernel with the supplied length or prior mean; this requires exactly two root children. Their original two edge parameters are then ignored. Other degree-two vertices remain explicit edges. The example shows both prior choices so the score's statistical meaning is visible in downstream code.

Likelihood work uses logs and per-node scales. `crpx_likelihood_workspace_log_partial()` provides normalised log partials and a log scale; adding that scale recovers their unnormalised logs. The ordinary partial accessor exponentiates into a borrowed scratch vector and can underflow very small state contributions. Workspaces retain their largest allocated capacity for reuse; free and recreate a workspace to release earlier large allocations. Retaining every partial costs $O(PVS)$ doubles for $V$ nodes; `retain_partials=false` reuses $O(VS)$ working storage and disables partial queries, while retaining per-pattern log likelihoods.

### Parsimony models

NULL change costs with a zero cost count selects unordered, equal-cost Sankoff parsimony. A change costs one and an unchanged state costs zero. Hard polytomies and unary nodes are handled directly. The implementation takes $O(EPS)$ work for $E$ edges and $P$ patterns, with $S$ states; it uses the minimum child cost to avoid an extra state loop.

For general Sankoff costs, provide a row-major matrix `cost[parent_state][child_state]` containing finite nonnegative entries and a zero diagonal. Directed/asymmetric costs are supported, so changing the root can change the result. This mode takes $O(EPS^2)$ work. Parsimony treats each positive observation weight as an allowed state and ignores its magnitude; use an explicit cost matrix to represent unequal change costs.

The returned total uses pattern weights; the per-pattern score accessor returns unweighted scores. Unit-cost totals are checked exactly up to $2^{53}$, the range of consecutive integers in `double`; larger totals return `CRPX_ERROR_OVERFLOW`. General floating-point costs use checked floating-point accumulation. Scalar outputs remain unchanged on failure, and a failed parsimony call clears the pattern-score view.

Use `parsimony.h` for compact masks of up to 64 states. Choose the analysis wrapper to share arbitrary-state data with likelihood or to supply a cost matrix.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_parsimony_workspace_new()`, `crpx_parsimony_score()` and `crpx_parsimony_score_alignment()` | Equal-cost unordered Sankoff scoring for 1–64 states, ambiguity masks and hard polytomies. Pattern-major masks and optional weights give checked weighted totals and optional unweighted pattern scores. One mutable worker buffer per concurrent call; unit costs are root invariant. |

### Likelihood and reconstruction

`likelihood.c` checks rootedness in the shared evaluator and in incremental session kernel preparation. A logically unrooted tree is accepted for marginal pruning only when `crpx_substitution_model_is_reversible()` confirms detailed balance with the model's actual root frequencies. Analytic Poisson/F81/HKY models satisfy this property. Explicit generators and binary-pair models must pass the numerical balance test. This is the pulley principle of Felsenstein (1981), doi:10.1007/BF01734359. Symmetry of selected rate parameters alone is insufficient if the supplied root frequencies are not stationary.

Fixed durations under a common reversible generator obey the semigroup property, so insertion of an artificial binary storage root does not change the likelihood when its two lengths sum to the original edge length. Integrating the two lengths independently under sitewise exponential distributions does not have that property. On a logically unrooted tree with a binary storage root, use `collapse_binary_root` for `CRPX_BRANCH_SITEWISE_EXPONENTIAL` and [transition tables](#branch-length-grids-and-independent-gamma-lengths). Supply the combined length or mean in `root_edge_value` when the model reads edge values. Other degree-two vertices remain explicit model edges, as documented in `likelihood.h`.

`reconstruction.c` obtains marginal node-state probabilities through the same guarded likelihood evaluator. Those probabilities may describe internal vertices of an unrooted tree under a reversible stationary model; calling them biological ancestors still requires external rooting information. Joint ancestral maximum-likelihood states require explicit rootedness because maximising an extra artificial root state differs from marginalising it. Prepared likelihood bindings preserve rootedness by cloning the tree. Sessions recheck the live tree and model rather than caching an unchecked interpretation.

`character_analysis.c` delegates likelihood to the same evaluator. Its unordered unit-cost parsimony, `parsimony.c`, and ordered parsimony in `reconstruction.c` are root invariant. A custom cost matrix on an unrooted tree must be symmetric and satisfy the triangle inequality. Symmetry makes reversal harmless; the triangle inequality makes insertion/suppression of an artificial root harmless. Directed or non-metric matrices require explicit rootedness. The shared check is in `parsimony_internal.h`; the transformation kernels themselves remain private.

### Repeated evaluation and reconstruction

Use `crpx_likelihood_workspace_new()` to prepare numerical storage. For one evaluation call `crpx_likelihood_evaluate()`. For repeated changes to a fixed tree's parameters, prepare a binding. For trial topologies, consider [sessions](moves.md#accepted-and-trial-likelihoods).

The separate [reconstruction module](traits.md#discrete-ancestral-reconstruction) supplies full-data marginal ASR and coherent/global-state parsimony reconstructions without adding work to score-only calls. [Continuous traits](traits.md#continuous-traits) provide linear-memory PIC and Brownian fitting with optional ancestral marginals. The [trait example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) composes these interfaces.

Construct `crpx_likelihood_binding_new(tree,data,&binding)` once, then call `crpx_likelihood_evaluate_prepared(binding,model,&options,workspace,&score)`. The binding owns a tree snapshot and retains one reference to immutable data. You may release the original tree and your data reference. Rebuild the binding to adopt edits. Release it with `crpx_likelihood_binding_free()` and the worker with `crpx_likelihood_workspace_free()`.

A binding can be shared read-only by workers with independent numerical workspaces. Repeated evaluations reuse the tip mapping, traversal and allocated buffers. A change in transition caching can grow the workspace. Explicit matrix exponentials can allocate temporary storage. Models and edge arrays are read afresh on every evaluation, so interleaving models/bindings cannot reuse stale parameters. `crpx_likelihood_workspace_clear()` explicitly releases retained capacity; the storage-size getter includes that capacity and excludes allocator overhead.

## Branch length grids and independent gamma lengths

Use a transition table when many edges or proposed trees reuse the same lengths. For a character whose rate can change independently on each branch, use a gamma law for the effective length on each edge. This form of heterotachy allows one character to evolve rapidly on one lineage and slowly on another. The gamma shape controls the variation. Each character starts afresh, including repeated observations of the same pattern.

| What determines a branch transition? | Constructor in `substitution_model.h` | Tree lengths or `edge_values` |
| --- | --- | --- |
| One specified length per edge | `crpx_substitution_model_grid()` | Lookup lengths |
| One specified mean per edge, gamma variation about that mean | `crpx_substitution_model_gamma_grid()` | Lookup means |
| One gamma distribution for the whole tree, independent draws | `crpx_substitution_model_gamma()` | Replaced by the supplied mean and shape |
| A weighted choice among grid points, independent draws | `crpx_substitution_model_length_mixture()` | Replaced by the supplied distribution |

The example compares two binary traits on a rooted polytomy. The same three numbers serve as fixed lengths in the first calculation and as means in the second. For shape $a$ and mean $\mu$, the standard deviation is $\mu/\sqrt a$. Shape one recovers independent exponential lengths. Larger shapes concentrate lengths around their means.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  const char *taxa[] = {"A", "B", "C"};
  const size_t observations[] = {0, 0, 1,  1, 0, 1};  /* One row per trait. */
  const double t[] = {0.001, 0.01, 0.1};
  crpx_tree *tree = NULL;
  crpx_character_data *data = NULL;
  crpx_likelihood_workspace *work = NULL;
  crpx_substitution_model *base = NULL, *fixed = NULL, *gamma = NULL;
  crpx_status s = crpx_tree_from_newick ("[&R] (A:0.001,B:0.01,C:0.1);", &tree, NULL);
  if (!s) s = crpx_character_data_from_states (taxa, 3, 2, 2, observations, NULL, true, &data);
  if (!s) s = crpx_substitution_model_poisson (2, &base);
  if (!s) s = crpx_substitution_model_grid (base, t, 3, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR, &fixed);
  if (!s) s = crpx_substitution_model_gamma_grid (base, t, 3, 0.5, CRPX_LENGTH_EXACT,
                                                  CRPX_LENGTH_FLOOR, &gamma);
  crpx_substitution_model_free (base);  /* Both tables own their matrices. */

  /* Reuse the same worker's buffers for both natural log likelihoods. */
  double a, b;
  if (!s) s = crpx_likelihood_workspace_new (&work);
  if (!s) s = crpx_likelihood_evaluate (tree, data, fixed, NULL, work, &a);
  if (!s) s = crpx_likelihood_evaluate (tree, data, gamma, NULL, work, &b);
  if (!s) printf ("Fixed %.8f, independent gamma %.8f\n", a, b);
  crpx_likelihood_workspace_free (work);
  crpx_substitution_model_free (gamma);
  crpx_substitution_model_free (fixed);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  return s != CRPX_OK;
}
```

The example gives `-8.49930607` for fixed lengths and `-8.66311532` for independent gamma lengths. To score a tree without lengths, omit the fixed-length calculation and replace the gamma grid constructor with `crpx_substitution_model_gamma(base, 0.01, 0.5, &gamma)`. To assign relative weights 1, 2 and 3 to the three fixed durations instead, retain the fixed table and use `crpx_substitution_model_length_mixture(fixed, (double[]){1, 2, 3}, 3, &gamma)`. The weights must be finite and non-negative with positive sum. Each constructor integrates once, so scoring needs one matrix per law, irrespective of how many characters, edges or trees use it.

### Selecting the grid

Supply strictly increasing points in the generator's time units. Replace each exact biological zero by a small positive duration, normally `CRPX_LENGTH_FLOOR` ($10^{-12}$). Use the same positive replacement for grid construction and lookup. Positive values below the replacement keep their values. Include the replacement in the table if the tree contains zeros. Missing lengths on lookup edges give `CRPX_ERROR_NOT_FOUND`. The tree itself retains the original lengths.

| Function in `length_grid.h` | Selection and intended use |
| --- | --- |
| `crpx_length_grid_distinct()` | Sort observed edge values and merge exact duplicates. Use the returned count for lossless reuse after zero replacement. |
| `crpx_length_grid_linear()` and `crpx_length_grid_log()` | Space points uniformly in length or log length, including both endpoints. Log spacing concentrates points near short branches. |
| `crpx_length_grid_empirical()` | Select empirical quantiles, including both extrema for two or more points. Repeated values affect ranks. Use the returned count after ties merge. |
| `crpx_length_grid_gamma()` | Take the conditional mean in each equal-probability gamma interval. Use equal weights for discrete integration, or use the continuous gamma constructor for direct integration. |
| `crpx_length_grid_adaptive()` | Bound the absolute interpolation error of each fixed-time transition probability. Pass `crpx_substitution_model_max_exit_rate(base)`, the tolerance and `NULL, 0` for the buffer and capacity to obtain the required count, then repeat with allocated storage. |

`CRPX_LENGTH_EXACT` requires equality in double precision. `CRPX_LENGTH_NEAREST` selects the closest point in length units, including outside the grid, and chooses the smaller length on ties. `CRPX_LENGTH_INTERPOLATE` blends the two neighbouring probability matrices linearly in length. Missing exact matches and extrapolation under interpolation give `CRPX_ERROR_OUT_OF_RANGE`. For tree search, rescore competitive trees at their original lengths. Even small transition errors can change their order.

### Reuse and conditional scores

Use the default `CRPX_BRANCH_FIXED` with every table, including gamma tables. The constructor has already integrated the durations. Share immutable tables between workers, with one numerical workspace per worker. A table stores $G K^2$ probabilities for $G$ points and $K\le512$ states. `crpx_substitution_model_grid_storage_size()` reports its storage in bytes. Borrow keys with `crpx_substitution_model_grid_points()` and row-major matrices with `crpx_substitution_model_grid_matrix()` until model destruction. A common law has no keys and one matrix at index zero. For a single averaged matrix use `crpx_substitution_model_transition_gamma()`. This mathematical operation returns the identity at mean zero.

For a logically unrooted tree, use reversible processes with a common stationary distribution. A binary storage root requires `collapse_binary_root=true` with tables. Give `root_edge_value` the combined biological length or mean for lookup. A common law applies once on this edge. The other half is an exact identity. For distinct laws on different branches, use [branch models](#branch-models-and-derivatives).

To compare candidate lengths on one branch, prepare `crpx_likelihood_directions_new()`, then call `crpx_likelihood_evaluate_branch_grid()` with the child node, a grid over the same states, one pattern index and one prior weight per point (`NULL` for equal weights). Supply a log likelihood buffer of grid size. The optional outputs give normalised log posterior probabilities for `crpx_sample_log_weights()` and the log of the prior-averaged likelihood. For independent lengths multiply each pattern's log integral by its multiplicity and sum. Draw separately for each repeated observation. Passing `SIZE_MAX` as the pattern instead fits one candidate length shared across the observations on this edge.

Use the underlying generator and a fixed duration for derivatives, continuous histories and the Poisson indel process. The [technical appendix](tree-algorithms.md#integrating-a-branch-parameter) gives the independence assumptions, interpolation bound and measured effects on speed and tree rankings.

## Finite-state features

Choose rates in the units of the branch lengths. For an explicit generator $Q$, the transition from a parent in state $i$ to its child in state $j$ over time $t$ has probability $[\exp(tQ)]_{ij}$. Each off-diagonal entry is a rate per unit time. The diagonal is the negative sum of the other entries in its row. A zero off-diagonal forbids a direct jump. Several jumps during the same branch can still connect the two states.

| Feature | Model constructor | Meaning of the inputs |
| --- | --- | --- |
| Nominal, equal rates | `crpx_substitution_model_poisson()` | Each alternative has the same rate. This is the symmetric Mk model. |
| Nominal, reversible | `crpx_substitution_model_reversible()` | Positive frequencies and non-negative exchangeabilities for pairs 01, 02, …, 12, … in upper triangle order. Off-diagonal rates are proportional to $r_{ij}\pi_j$ with mean stationary exit rate one. |
| General directed process | `crpx_substitution_model_rates()` | Row-major $K\times K$ generator and $K$ non-negative root weights with positive total. The weights can concentrate on a single state. Rates keep their supplied scale. |
| Ordinal | `crpx_substitution_model_ordered()` | Two arrays of length $K-1$. Entry $i$ gives the rates $i\to i+1$ and $i+1\to i$. |
| Count | `crpx_substitution_model_copy_number()` | With state $i$, the gain rate is acquisition plus $i$ times duplication, and the loss rate is $i$ times loss. Zero is absorbing when acquisition is zero. |
| Hidden rate class | `crpx_substitution_model_hidden()` | A visible process, a class generator, a rate multiplier per class and class weights at the root. |

The last three models preserve the supplied rates. Ordered and count models require root weights, just like the directed generator. A count model with $K$ states blocks further gains at $K-1$. Increase $K$ and check stability if posterior probability accumulates at this boundary. For parsimony, [ordered reconstruction](traits.md#parsimony-reconstruction) charges one change per step between ranks.

### Branch models and derivatives

In this example a three-level trait can move one level at a time. The root starts in the lowest level. The code scores two observations of the trait on a rooted polytomy and computes the change in log likelihood per unit of length on the edge to A.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  crpx_tree *tree = NULL;
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_reconstruction_workspace *work = NULL;
  crpx_likelihood_directions *directions = NULL;
  const char *names[] = {"A", "B", "C"};
  const size_t observations[] = {0, 1, 2,  1, SIZE_MAX, 2}; /* B is missing in row two. */
  const double up[] = {0.6, 0.3}, down[] = {0.2, 0.4}, root[] = {1, 0, 0};
  crpx_status s = crpx_tree_from_newick ("[&R] (A:0.2,B:0.3,C:0.4);", &tree, NULL);
  if (!s) s = crpx_character_data_from_states (names, 3, 2, 3, observations, NULL, true, &data);
  if (!s) s = crpx_substitution_model_ordered (3, up, down, root, &model);
  if (!s) s = crpx_reconstruction_workspace_new (&work);
  crpx_node_id tips[3];
  if (!s) s = crpx_character_data_map_tips (data, tree, tips, 3);
  const crpx_branch_models models = {model, NULL, 0}; /* Same process on every edge. */
  if (!s) s = crpx_likelihood_directions_new (tree, data, &models, NULL, work, &directions);
  crpx_branch_score score;
  /* Evaluate a trial length of 0.25, keeping all other edges fixed. */
  if (!s) s = crpx_likelihood_evaluate_branch_length (directions, tips[0], 0.25, &score);
  if (!s) printf ("log L %.6f, slope %.6f, curvature %.6f\n",
                  score.log_likelihood, score.first_derivative, score.second_derivative);
  else fprintf (stderr, "%s\n", crpx_status_string (s));
  crpx_likelihood_directions_free (directions);
  crpx_reconstruction_workspace_free (work);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  return s != CRPX_OK;
}
```

For a score alone, pass the same `crpx_branch_models` to `crpx_likelihood_evaluate_branches()` with a likelihood workspace. The baseline supplies the root distribution. To vary the process along the tree, give `by_node` one model pointer per node and set `count` to the node count. A null entry selects the baseline. Each pointer refers to the incoming edge, so the root slot is ignored. All models must use the same states in the same order. Use `crpx_likelihood_reconstruct_branches()` for marginal probabilities or `crpx_likelihood_joint_states_branches()` for joint assignments and conditional draws.

On an unrooted tree, every edge must satisfy detailed balance with the same stationary distribution. A binary storage root divides one edge. Use the same model object on both halves there and whenever collapsing the root. Fixed lengths support any number of children. A directed model with a non-stationary root law requires a rooted tree.

`crpx_likelihood_directions_new()` retains the messages on both sides of every edge. It supports `CRPX_BRANCH_FIXED` and needs positive likelihood for each pattern. On a collapsed binary root vary the combined edge through the first child. Use `crpx_likelihood_evaluate_branch_length()` for a generator or `crpx_likelihood_evaluate_branch_grid()` for discrete candidates. The result owns the arrays and borrows immutable models until `crpx_likelihood_directions_free()`. Different workers can read it concurrently. Changing other branches, observations or model parameters requires a new snapshot.

`crpx_likelihood_directions_vectors()` exposes the parent-side vector $a$ including the root prior, child-side vector $b$ and log scale $c$. For a trial length $t$, let $v=\exp(tQ)b$ and $z=a^\mathsf{T}v$. The pattern log likelihood is $c+\log z$. Its slope is $g=a^\mathsf{T}Qv/z$ and curvature is $a^\mathsf{T}Q^2v/z-g^2$. The reported values sum these quantities with pattern weights. A positive slope indicates a local increase with length. The API evaluates a supplied length. The caller selects any optimisation procedure.

Two tree passes and $O(PVK)$ retained values suffice for $P$ patterns, $V$ nodes and $K$ states. A trial then needs one transition and two generator products per pattern, independent of the number of tips. The exported vectors and derivative calculation use scaled ordinary probabilities. For grid scores the snapshot also retains log vectors wherever scaling would lose very small probabilities. The evaluator sums tiny products in log space. A zero denominator, including underflow, gives `CRPX_ERROR_NUMERIC`.

### Hidden rates within a trait

With $K$ visible states and $H$ classes, joint state $cK+i$ represents visible state $i$ in class $c$. For visible generator $Q$, class generator $R$ and multipliers $r_c$, the joint generator is $\mathrm{diag}(r)\otimes Q+R\otimes I_K$. A jump changes just one coordinate. The root probabilities are the products of the two sets of normalised root weights.

Call `crpx_character_data_expand_hidden(data, H, &expanded)` once. The copy repeats the likelihood of each visible observation for every class while preserving the compressed patterns, site indices and weights. Score `expanded` with the joint model. Sum the reconstructed probabilities at $cK+i$ over $c$ to obtain the marginal probability of visible state $i$. Release both character objects independently with `crpx_character_data_free()`. For a category fixed over the entire tree for each feature, use [site mixtures and ascertainment](site-models.md).

### State count and cost

The ceiling `CRPX_CTMC_MAX_STATES` is 512 for explicit generators, including the product $HK$ in hidden models. The analytic equal-rates and F81 models accept larger alphabets. A general model stores $O(K^2)$ entries. For $D$ positive off-diagonal rates a [Core transition product](numerics.md#finite-markov-chains) takes $O(K+D)$ work per uniformisation term. The term count depends on the rates, time and contributions from rare states.

For a short feature matrix, pruning applies transitions directly. When log partials span a wide range, the calculation groups entries of similar magnitude and combines the projected groups in log space. For many patterns a dense transition can be reused. This cache costs up to $8EK^2$ bytes on $E$ edges with eight-byte doubles. Joint maximisation uses the full cache for explicit generators. At 512 states and 1,000 edges this is 1.95 GiB. Conditional sampling can compute a single transition row at the selected parent. Measure retained workspace bytes with `crpx_likelihood_workspace_storage_size()`.

Default fixed-length pruning uses ordinary double transition products and log partials. An individual transition smaller than the representable range can become zero. For example, exactly 180 jumps of a Poisson process with mean one have log probability $-1-\log(180!)$. To retain such paths in likelihood and ASR, initialise `crpx_likelihood_options` and set `branch_mode = CRPX_BRANCH_FIXED_LOG`. Explicit generators then use log-domain uniformisation for $t\max_i(-q_{ii})\le2048$. Larger products give a range error. This costs extra work. For an optional faster calculation with a reported error interval see [bounded approximation](#bounded-approximation).

The [feature benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/feature-likelihood.c) scores four features on eight tips using a prepared binding and streaming partials. With GCC 14 at `-O3` on an AMD EPYC 9V74, the [saved run](https://github.com/leomrtns/curupixa/blob/main/benchmarks/feature-likelihood.tsv) took about 0.7 ms per 61-state score. At 512 states it took 31.9 ms for local ordered changes and 42.0 ms for a dense generator. Both retained 76,552 workspace bytes, excluding the model, observations, binding and temporary storage. The dense control uses equal exchangeabilities and checks the score against analytic Poisson pruning. Timing depends on the observed states.

An [earlier version](https://github.com/leomrtns/curupixa/blob/main/benchmarks/feature-likelihood-baseline.tsv) formed a full transition matrix whenever finite log partials differed by at least 600. This cost 1.62 s per 512-state ordered score. Grouping the inputs preserved the reported scores to 12 significant digits on all twelve inputs. To rerun the current implementation with an installed library, compile the benchmark with `cc -O3 benchmarks/feature-likelihood.c $(pkg-config --cflags --libs --static curupixa-phylogenetics) -o feature-likelihood` and run `./feature-likelihood`.

### Bounded approximation

`crpx_likelihood_evaluate_truncated()` scores a prepared binding under an explicit generator with fixed lengths. Choose a per-edge Poisson tail tolerance between `DBL_EPSILON` and one, excluding one. Each length times the largest exit rate must be at most 64. The result bounds the total weighted log likelihood in exact arithmetic. Floating-point rounding and underflow are separate sources of error. The workspace retains the truncated partials and pattern scores if requested.

```c
#include <curupixa/phylogenetics.h>
#include <math.h>

/* Reuse a binding and a worker workspace. Request a width below 0.001 log units. */
crpx_status score_with_refinement (const crpx_likelihood_binding *binding,
                                   const crpx_substitution_model *model,
                                   crpx_likelihood_workspace *work, double *score)
{
  if (!score) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_log_likelihood_interval bounds;
  crpx_status s = crpx_likelihood_evaluate_truncated (binding, model, NULL, 1e-12, work, &bounds);
  if (s == CRPX_OK && isfinite (bounds.lower) && bounds.upper - bounds.lower < 0.001) {
    *score = bounds.lower;
    return CRPX_OK;
  }
  /* Ordinary pruning also handles long branches and analytic models. */
  if (s && s != CRPX_ERROR_OUT_OF_RANGE && s != CRPX_ERROR_UNSUPPORTED) return s;
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  if (s == CRPX_OK && !isfinite (bounds.lower)) o.branch_mode = CRPX_BRANCH_FIXED_LOG;
  return crpx_likelihood_evaluate_prepared (binding, model, &o, work, score);
}
```

Truncating the [uniformisation series](numerics.md#computation-and-approximation) drops paths with many virtual events. All retained transition weights keep their original values. Multiple changes and reversals can occur. The lower likelihood sums retained paths. A rare observation may require more jumps than the truncation allows, giving a lower log likelihood of $-\infty$. In that case consider `CRPX_BRANCH_FIXED_LOG` for refinement.

For a retained child partial $b$ with maximum absolute error $e_b$, transition projection has error at most $e_b+\delta\max b$ where $\delta$ bounds the omitted probability. This follows because the full transition has row sums one. When multiplying two nonnegative messages $u,v$, the error is bounded by $e_u(\max v+e_v)+e_v\max u$. Propagating these bounds requires one extra number per node. Adding the root bound to the retained probability gives an upper bound for the pattern. The implementation also caps this probability at the product of the largest observation weights across tips. The reported endpoints sum pattern log bounds with their original weights.

At tolerance $10^{-12}$ the [benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/feature-likelihood.tsv) took 1.09 ms for the 512-state ordered model with interval width $1.21\times10^{-6}$ log units. The dense case took 29.6 ms with width 0.0105. Here the approximation helped most when only neighbouring states could change directly. The width describes each actual calculation, so choose the acceptable error for the comparison at hand.

### References for feature models

- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359) derives pruning and the pulley principle for reversible models.
- [Lewis (2001)](https://doi.org/10.1080/106351501753462876) describes the Mk model for morphological characters and conditioning on variable characters.
- [Pagel (1994)](https://doi.org/10.1098/rspb.1994.0006) models correlated binary characters through rates on joint states.
- Tuffley and Steel (1998), *Mathematical Biosciences* 147, 63–91, describe covarion processes in which rates can change along a lineage.
- [Hahn et al. (2005)](https://doi.org/10.1101/gr.3567505) use a birth–death process for gene family sizes. The finite upper boundary and acquisition term here are explicit modelling choices.
- [Ji et al. (2020)](https://doi.org/10.1093/molbev/msaa130) describe two-pass computation of branch likelihood gradients.

## Likelihood design

The [reference audit](#likelihood-reference-audit) traces the transition formulae to biomcmc-recomb and guenomu. The [binary example](#likelihood-and-parsimony) shows how to score one site.

### Models and statistical assumptions

The [branch integral](tree-algorithms.md#integrating-a-branch-parameter) explains why splitting an edge at the storage root or sharing one length across sites changes the integrated model.

Poisson/equal-rates and F81 support arbitrary positive state counts; HKY supports DNA in A,C,G,T order. The stationary mean substitution rate is one, except for the constant one-state process. Frequency weights must be positive and finite. Constructors normalise them with checked arithmetic. Fixed transition matrices use analytic exponential decays; the sitewise exponential-prior mode replaces each decay by its analytic Laplace transform. No numerical eigensystem is used.

The exponential parameter is a mean length in expected substitutions per site. Integration is independent per supplied edge and per site. Integer pattern weights remain exact repetitions of that sitewise model. An alignment-wide integral with one length per edge shared by all sites defines a different statistical model and is not implemented by averaging transition matrices.

Fixed mode with a generator uses each edge's own tree length or an explicit per-node override. Sitewise mode accepts distinct edge means or a common mean without adding branch lengths to the tree. The stem above the root is ignored. An explicit binary-root collapse parameter chooses one process for the edge divided by an artificial root; otherwise both supplied child edges retain their own processes. Other degree-two vertices remain explicit. No topology is modified during scoring.

### General four-state generators

For DNA, choose `crpx_substitution_model_hky()` for a transition/transversion multiplier or `crpx_substitution_model_gtr()` for general time-reversible (GTR) substitution. For arbitrary state counts use `crpx_substitution_model_poisson()` for equal rates or `crpx_substitution_model_f81()` for unequal stationary frequencies. Release all these models with `crpx_substitution_model_free()`.

`crpx_substitution_model_gtr()` takes four base frequencies and six positive exchangeabilities in AC, AG, AT, CG, CT, GT order. The mean exit rate at stationarity is one. `crpx_substitution_model_rates4()` retains the scale of the supplied matrix, so branch lengths must use its time unit. `crpx_substitution_model_generator()` retrieves the generator. `crpx_substitution_model_transition()` forms a transition matrix and `crpx_substitution_model_apply()` applies a transition to a vector.

`crpx_substitution_model_rates4()` accepts a potentially non-reversible generator and an explicit root distribution. Each row must sum to zero and off-diagonal rates must be non-negative. Fixed-length transitions use uniformisation with scaling and squaring. A four-by-four resolvent gives the sitewise exponential integral.

For two binary traits, `crpx_substitution_model_binary_pair()` builds states 00, 01, 10 and 11 with eight conditional rates for single-bit changes. A character evolves independently when its rates are the same in both states of the other character. Use the likelihood evaluator to score each set of rates and [reconstruction](traits.md) to infer ancestral states.

### Workspaces and partials

Character data and substitution models are immutable and separately owned. A numerical workspace borrows no tree, data or model after returning. Re-evaluating validates the leaf-name mapping and rebuilds analytic edge kernels, traversal and downward partials. This conservative full refresh prevents stale model/length/topology caches. Independent workers can share read-only inputs while retaining separate workspaces; MPI communication and work partitioning belong to the application.

Likelihood calculation uses log-space conditional vectors. Every child is incorporated with log-sum-exp; per-node normalisation and scales bound the stored vectors. Impossible data return negative infinity with a successful status. Zero-weight patterns contribute nothing. Scalar outputs remain unchanged on error, and failed calls invalidate cached views. Getters expose per-pattern logs, normalised downward log partials and corresponding scales. Ordinary partials use a separate exponentiated scratch vector whose tiny components can underflow; the log accessor preserves those contributions.

Retaining all partials uses $O(PVS)$ doubles for patterns $P$, nodes $V$ and states $S$. Streaming reuses $O(VS)$ partial storage, retains $O(P)$ pattern logs and disables node-partial getters. [Transition storage](#state-count-and-cost) depends on the model. Input pattern storage separately uses $O(PNS)$ doubles for taxa $N$. The current data representation prioritises an explicit common interface; sparse-tip encodings can be added later without changing the tree backbone.

Poisson/F81 projection uses a stationary weighted sum and one state-wise combination, giving $O(PES)$ work for $E$ edges. HKY uses a cached four-state log transition per edge. Kernels are prepared once per evaluation, rather than per pattern. Tiny-time HKY series avoid cancellation at low transition rates; the integrated kernel uses positive algebra. Extended-range intermediates retain sub-double transitions on the tested Linux platform. Extremely ill-conditioned HKY inputs on platforms without a wider `long double` range can return a recoverable overflow status; no such runtime was tested here.

### Parsimony through the same interface

The common analysis wrapper consumes the same names, patterns, ambiguity and site weights for likelihood and Sankoff parsimony. Equal change costs use $O(PES)$ work; a general directed state-cost matrix uses $O(PES^2)$. Parsimony interprets positive tip observation weights as allowed states, ignoring their magnitude. Branch lengths and likelihood models do not affect parsimony. The existing compact mask-based parsimony API remains available independently.

### Validation

Tests compare pruning with complete state enumeration, model matrices with independent generator uniformisation and resolvent inversion, and compressed with expanded weights. They cover binary and larger alphabets, polytomies, zero/short/long branches, single root-edge semantics, huge state-likelihood ratios, concurrent worker-local workspaces and failure outputs. The [validation report](history.md#local-validation) records build and codec checks.

### Example and concurrency validation

Build [discrete_characters.c](https://github.com/leomrtns/curupixa/blob/main/examples/discrete_characters.c) with the installed target in your CMake project.

```cmake
find_package(curupixa CONFIG REQUIRED)
add_executable(discrete_example /path/to/curupixa/examples/discrete_characters.c)
target_link_libraries(discrete_example PRIVATE curupixa::phylogenetics)
```

The example reports fixed-length log likelihood `-5.39209264`, sitewise exponential log likelihood `-6.49189976`, collapsed-root sitewise log likelihood `-7.68647685` and parsimony `3`. Its three likelihood scores use different explicit branch assumptions.

The character-analysis regression suite also runs four POSIX workers against the same read-only tree, data and model, with one analysis workspace per worker. Each worker repeats fixed-length likelihood, streaming sitewise likelihood and parsimony 100 times and compares the results with independently calculated serial scores. AddressSanitizer and UndefinedBehaviourSanitizer cover memory errors and undefined behaviour in this test. Detecting thread races requires separate checks.

In the instrumented static build, 100 evaluations after warm-up reused a binding without further allocation, mapping or validation. The one-off interface made 1,000 allocations, 100 mappings and 100 validations. Separate tests cover snapshot lifetimes, concurrent calls, Gaussian covariance and precision, root invariance of paths, allocation failure and wide trees. The branchtraits regression suite ran unchanged. Installed headers were checked in C17 and C++17.

## Likelihood reference audit

The local biomcmc-recomb and guenomu implementations both calculate an HKY transition averaged over an exponential branch-length distribution, then use pruning and weighted site-pattern log likelihoods. Guenomu adds scaling and equal-weight site categories. Curupixa uses these mathematical ideas with explicit immutable models, separate worker-owned workspaces and recoverable errors.

### Sources and implemented assumptions

| Local reference | Relevant code |
| --- | --- |
| `../biomcmc-recomb/src/likelihood.c:46–80` | HKY normalisation, analytic decay rates and exponential-averaged transitions. |
| `../biomcmc-recomb/src/likelihood.c:94–134` | Pruning and weighted site likelihoods using the same averaged matrix on each edge. |
| `../biomcmc-recomb/src/update_chain_params.c:156–179` | Proposed segment mean branch length updates the transition matrix; individual edge lengths are absent from this calculation. |
| `../guenomu/lib/phylogeny.c:285–304` | Empirical frequencies, discrete gamma category means and initial averaged matrices. |
| `../guenomu/lib/phylogeny.c:332–378` | Closed-form HKY projectors, decay rates and exponential averaging. |
| `../guenomu/lib/likelihood.c:64–134` | Per-pattern/category scaling, root-edge evaluation and log-space category averaging. |
| `../guenomu/src/main.c:168` | The importance-sampling path selects the constant likelihood implementation. |
| `../guenomu/src/test/main_likelihood.c:31–47` | The standalone test invokes the actual likelihood engine. |

The model in [Martins, Leal and Kishino (2008), DOI 10.1371/journal.pone.0002651](https://pmc.ncbi.nlm.nih.gov/articles/PMC2440540/) explicitly assumes independent branch lengths across edges and alignment positions, conditional on the segment's mean. This supports the sitewise interpretation of the executable reference code. Guenomu's category mixture makes the mean vary between site categories; its matrices still integrate exponential branches within each category.

### Transition model and units

Use A,C,G,T state order, stationary frequencies $\pi$, $\pi_R=\pi_A+\pi_G$ and $\pi_Y=\pi_C+\pi_T$. For HKY, the unnormalised off-diagonal generator entries are $q_{ij}=\pi_j\kappa$ for A↔G or C↔T, and $q_{ij}=\pi_j$ otherwise. Divide by
$$
D=2\left[\kappa(\pi_A\pi_G+\pi_C\pi_T)+\pi_R\pi_Y\right]
$$
and set each diagonal to the negative row sum. This gives stationary mean substitution rate one, so fixed lengths and exponential means use expected substitutions per site. The positive analytic decay rates are $0$, $1/D$, $(\kappa\pi_R+\pi_Y)/D$ and $(\kappa\pi_Y+\pi_R)/D$. Writing the associated projectors as $\Pi_k$, the fixed and averaged transitions are
$$
P(t)=\sum_k\Pi_k e^{-a_k t},\qquad
\bar P(\mu)=\int_0^\infty P(t)\mu^{-1}e^{-t/\mu}\,dt
=\sum_k\frac{\Pi_k}{1+a_k\mu}=(I-\mu Q)^{-1}.
$$
Here $\mu$ is the mean length. At zero mean the transition matrix is the identity. The reference code uses the density $e^{-t/\mu}/\mu$ for positive $\mu$. Its accompanying text printed the exponent with the wrong sign.

For arbitrary-state F81, $Q_{ij}=\pi_j/(1-\sum_s\pi_s^2)$ for $i\ne j$. Uniform frequencies give the equal-rates/Poisson model; with $K>1$ states its decay rate is $K/(K-1)$. The binary equal-rates case therefore has $P_{00}(t)=(1+e^{-2t})/2$. Curupixa handles the one-state constant process separately.

### Sitewise and shared-edge marginal likelihoods

Curupixa's `CRPX_BRANCH_SITEWISE_EXPONENTIAL` matches the reference's independent-edge, independent-site integration. Pattern compression remains valid: each pattern's averaged likelihood can be raised to its integer weight. Each supplied edge may have a distinct exponential mean. An alignment-wide shared-edge integral defines a different model:
$$
\prod_h\int L_h(\mathbf t)p(\mathbf t)\,d\mathbf t
\quad\hbox{versus}\quad
\int\prod_h L_h(\mathbf t)p(\mathbf t)\,d\mathbf t.
$$
The first expression is the implemented sitewise model. The second uses one random length per edge shared by all positions and requires joint integration. The [gamma and discrete alternatives](#branch-length-grids-and-independent-gamma-lengths) use the first expression. Conditioning on a single edge also permits the second calculation for that edge alone.

For a binary process with a stationary root and two observed zero states joined by one edge, one site's joint likelihood is $f(T)=(1+e^{-2T})/4$. With two repeated sites and $T\sim\mathrm{Exp}(\text{mean }\mu)$,
$$
\mathbb E[f(T)^2]=\frac{1+2/(1+2\mu)+1/(1+4\mu)}{16},\qquad
\mathbb E[f(T)]^2=\left[\frac{1+1/(1+2\mu)}{4}\right]^2.
$$
At $\mu=0.5$, these equal $7/48$ and $9/64$ respectively. The difference arises because the second model couples the two sites through their shared length.

### Root-edge convention

The references treat an artificial binary root as superfluous. Guenomu directly connects its two root children with one transition matrix. A fixed process satisfies $P(t_1)P(t_2)=P(t_1+t_2)$, so splitting an edge preserves its path likelihood. Independently averaged exponential edges generally satisfy $\bar P(\mu_1)\bar P(\mu_2)\ne\bar P(\mu_1+\mu_2)$.

The default curupixa convention attaches one process to each supplied non-root edge. The explicit binary-root collapse option instead uses one specified effective root-edge parameter and an identity process on the other half. This preserves the reference's single root-edge interpretation without silently inferring an exponential prior from two supplied half-edges. A root at a degree-three internal node avoids artificial edge splitting naturally. The root stem never contributes an additional transition.

### Numerical and concurrency checks

- Biomcmc-recomb stores loop indices and partial-vector pointers at file scope (`likelihood.c:29–32`), so concurrent evaluations share mutable scratch state. Its pruning lacks scaling and can underflow on large trees.
- Guenomu allocates `lnmax` arrays with `malloc` (`phylogeny.c:200–203`), then initialises tip scales only for category indices greater than zero (`phylogeny.c:49–55`). Category-zero tip scales are read uninitialised by likelihood evaluation.
- Guenomu exposes a nominal state-count argument but requires four states (`phylogeny.h:60`). Generic state handling requires new loops and storage contracts.
- A zero total frequency for purines or pyrimidines causes division by zero in the legacy analytic projectors. Curupixa requires positive finite frequency weights and checks representability after normalisation.
- Global real/dummy likelihood function pointers and cyclic proposal-vector ownership belong to the original applications. Curupixa keeps scoring mode, data ownership and cache validity in explicit objects.

Both reference sources credit Leonardo de Oliveira Martins and carry GPL-2.0-or-later notices (2006 and 2009 respectively). Derived Curupixa sources retain that attribution and are now offered under MIT with the author’s confirmed rights.
