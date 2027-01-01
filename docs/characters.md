# Discrete character models

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

A site can be a morphological character, an ordered category, a count or a sequence position. Start with a feature-by-taxon matrix and one state alphabet. For features with different alphabets, score each group under its own model and add log likelihoods if the groups are independent. See [continuous traits](traits.md#continuous-traits) for measurements and [ancestral reconstruction](traits.md) for internal states.

Likelihood measures how probable the observations are under a specified tree and model. Parsimony gives the minimum cost of state changes over all assignments to internal nodes. Both calculations work on trees with multifurcations. Use a rooted tree when the direction of change matters. On an unrooted tree the storage root is the node from which Curupixá traverses the tree. Its position need not represent an ancestor.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Build observations](#constructing-data) | [character_data.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_data.h), [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h) | `crpx_character_data_new_from_states()`, `crpx_character_data_new_from_dna_alignment()` |
| [Score characters](#one-analysis-workspace-per-worker) | [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h) | `crpx_character_analysis_new()`, `crpx_character_analysis_evaluate_likelihood()` |
| [Nominal, ordinal, count and hidden states](#finite-state-features) | [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_new_from_rate_matrix()`, `crpx_substitution_model_new_ordered()` |
| [Branch length grids and independent gamma lengths](#branch-length-grids-and-independent-gamma-lengths) | [length_grid.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/length_grid.h), [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_new_length_grid()`, `crpx_substitution_model_new_gamma_grid()`, `crpx_substitution_model_new_gamma_lengths()` |
| [Branch models and derivatives](#branch-models-and-derivatives) | [likelihood.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood.h), [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h) | `crpx_likelihood_evaluate_branch_models()`, `crpx_likelihood_directions_new()` |
| [Site mixtures and ascertainment](site-models.md) | [site_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/site_models.h) | `crpx_site_likelihood_evaluate()`, `crpx_site_likelihood_reconstruct_marginals()` |
| [Proteins, codons and indels](sequences.md#sequence-models) | [sequence_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h) | `crpx_substitution_model_new_protein()`, `crpx_poisson_indel_evaluate_likelihood()` |
| [Hasegawa–Kishino–Yano (HKY) and Felsenstein 1981 (F81)](#models-and-statistical-assumptions) · [General time-reversible (GTR) and directed models](#general-four-state-generators) | [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_new_hky()`, `crpx_substitution_model_new_gtr()` |
| [Score parsimony](#parsimony-models) | [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h), [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_character_analysis_score_parsimony()`, `crpx_parsimony_score()` |
| [Evaluate repeatedly](#repeated-evaluation-and-reconstruction) · [Bound truncation error](#bounded-approximation) | [likelihood.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood.h) | `crpx_likelihood_binding_new()`, `crpx_likelihood_evaluate_prepared()` |
| [Incremental evaluation](moves.md#accepted-and-trial-likelihoods) | [likelihood_session.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) | `crpx_likelihood_session_evaluate()` |

## Likelihood and parsimony

For a tree with tips A, B and C, this function scores one binary site. It retains measured non-negative lengths and fills each missing edge with one unit, reporting a warning. The states in `states` follow the order in `names`. On success, `*log_likelihood` is the natural logarithm of the probability of observing 0, 0 and 1 under a symmetric two-state model. The [complete example](https://github.com/leomrtns/curupixa/blob/main/examples/discrete_characters.c) compares three branch models and parsimony.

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
  crpx_status status = crpx_character_data_new_from_binary (names, 3, 1, states, NULL, false, &data);
  if (status == CRPX_OK) status = crpx_substitution_model_new_poisson (2, &model);
  if (status == CRPX_OK) status = crpx_character_analysis_new (&worker);
  /* NULL options select the lengths on the tree. */
  if (status == CRPX_OK)
    status = crpx_character_analysis_evaluate_likelihood (tree, data, model, NULL, worker, log_likelihood);
  crpx_character_analysis_free (worker);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  return status;
}
```

### Constructing data

Give every taxon a unique, non-empty name that matches a tree tip exactly. Tip and data order may differ. Constructors copy input arrays and return an object that you own. On failure, the output pointer is set to `NULL`. The tree, data, model and analysis workspace have separate destructors.

Use `crpx_character_data_new_from_states()` for arbitrary discrete state indices `0..states-1`, with `SIZE_MAX` for an unknown observation. `crpx_character_data_new_from_binary()` accepts `0`, `1` and `UINT8_MAX` for unknown. `crpx_character_data_new_from_masks()` accepts nonzero sets of allowed states for up to 64 states. The low bit denotes state zero. `crpx_character_data_new_from_tip_likelihoods()` accepts nonnegative finite observation weights for any positive state count, including counts above 64. At least one state per taxon/site must have positive weight. `crpx_character_data_new_from_dna_alignment()` converts an existing DNA alignment and preserves ambiguity codes from the International Union of Pure and Applied Chemistry (IUPAC), such as R for A or G.

For more than 64 states, `crpx_character_data_new_from_mask_words()` accepts consecutive 64-bit words per observation in `[site][taxon][word]` order. Supply $\lceil K/64\rceil$ words per observation for $K$ states. Set bit `s%64` in word `s/64` for state `s`. Clear unused high bits. For example, `uint64_t words[] = {1, 1}` allows states 0 and 64 in a 65-state alphabet. The [codon adapter](sequences.md#codon-model) uses this representation when absence follows 64 sense codons. The constructor copies and expands each set into observation weights in $O(K)$ time and space per observation.

State and mask inputs have site-major layout `[site][taxon]`. General observation-weight inputs have layout `[site][taxon][state]`. An unknown observation has weight one for every state. These are likelihood weights for the observation conditional on the true state. An ambiguous observation assigns weight one to each possible state and zero to the others. Normalising the weights to sum to one would change the likelihood by a constant factor.

Optional compaction combines exactly equal columns and sums their nonnegative integer site weights with overflow checks. Pattern values use `[pattern][taxon][state]` layout. Read `crpx_character_data_patterns()` for the compressed count. `crpx_character_data_get_tip_likelihoods()`, `crpx_character_data_pattern_weights()` and `crpx_character_data_site_patterns()` return borrowed arrays of values, weights and original-site-to-pattern indices. Their lifetimes end when the object is freed. Zero site weights are permitted. Empty alignments with zero sites evaluate to zero total log likelihood or parsimony score after taxon/model validation.

Use `crpx_character_data_find_taxon()` to get a data index by name and `crpx_character_data_get_taxon_name()` for the reverse lookup. `crpx_character_data_map_tips()` fills one node ID per taxon in data order. Allocate `crpx_character_data_taxa()` entries. Use `crpx_character_data_sites()` for the input column count and `crpx_character_data_total_weight()` for the sum of site weights.

For example, if the only two sites are identical and their weights are 2 and 3, both map to pattern zero after compaction. Its weight is 5. If the log likelihood of one occurrence is $-2$, the contribution to the total is $5\times(-2)=-10$. Use `crpx_character_data_states()` to obtain the number of entries in each tip vector.

Dense pattern storage costs $O(PNS)$ doubles for $P$ patterns, $N$ taxa and $S$ states. Construction can temporarily reserve space for every input column before shrinking to the distinct patterns.

### One analysis workspace per worker

Create a workspace with `crpx_character_analysis_new()`. You can change the tree and observations between calls to `crpx_character_analysis_evaluate_likelihood()` or `crpx_character_analysis_score_parsimony()`. Each call validates the taxon mapping. The workspace borrows the inputs for the duration of each call. Workers with separate workspaces can share the immutable data and models and read the same tree. Mutating or freeing a shared tree requires application-level synchronisation.

When two owners need to release the observations independently, call `crpx_character_data_retain(data)` while the original reference is live. Success adds a reference to the same data without copying the patterns. Balance the constructor and each successful retain with one `crpx_character_data_free(data)`. Borrowed arrays expire when the last reference is released.

For several trees and one observation set, use `crpx_character_analysis_evaluate_likelihood_batch()` or `crpx_character_analysis_score_parsimony_batch()`. Use `crpx_batch_workers(count, options)` with the tree count and the execution options for this batch to determine the number of [worker slots](parallelism.md). Create one distinct workspace per slot with `crpx_character_analysis_new()`. Pass the array and slot count to the batch call and release each workspace with `crpx_character_analysis_free()` after the last batch. Supply a score and optionally a status per tree. Each tree follows the scalar rooting, length and polytomy rules. Pattern order within a tree remains fixed.

Both batches return one total per tree. A partial likelihood at a node is the likelihood of the observations below that node, conditional on its state. Each worker stores one pattern of partial likelihoods at a time, even when `retain_partials` is set. Leave `edge_values` null to use individual tree lengths in fixed mode. An override array applies to every tree in node ID order. Repeat a selected tree with a scalar call for per-pattern scores or partial vectors.

The likelihood method accepts an immutable substitution model and branch options. `NULL` branch options use each non-root node's stored incoming-edge length. Read the log likelihood for each pattern with `crpx_character_analysis_get_pattern_log_likelihoods()`. To inspect partial likelihoods, borrow the numerical workspace with `crpx_character_analysis_likelihood_workspace()`. The next evaluation invalidates these views.

In sitewise exponential mode each edge length has an independent exponential prior at each site. For pattern $p$ with weight $w_p$, let $a_{pi}(x_i)$ be the observation weight at tip $i$ in state $x_i$. Sum over assignments $x$ to all nodes, with root probability $\pi(x_r)$ and transition matrix $P_{uv}(t)$ on edge $u\to v$. The weighted log likelihood is

$$
\sum_p w_p\log\left[\sum_x\pi(x_r)
  \prod_{i\ \mathrm{tip}}a_{pi}(x_i)
  \prod_{u\to v}\mathbb E_{t_{uv}}[P_{uv}(t_{uv})_{x_u x_v}]\right].
$$

Sharing a single random length per edge across an alignment changes the integral. See the [two-site example](#sitewise-and-shared-edge-marginal-likelihoods).

`crpx_likelihood_options_init()` sets fixed-length defaults. Set `branch_mode=CRPX_BRANCH_SITEWISE_EXPONENTIAL` and `mean_branch_length` to average each supplied edge with the same exponential mean. Alternatively, `edge_values` gives one nonnegative value per node. The mode determines whether these are fixed lengths or exponential means. The root entry is ignored.

A binary storage root divides one unrooted edge into two. For fixed lengths under the same reversible process, the transition depends on their sum. Two independent exponential lengths have a sum with a different distribution from a single exponential length. Set `collapse_binary_root=true` and supply the combined length or mean in `root_edge_value` to use a single transition. This requires exactly two root children and supersedes both original parameters. Other degree-two vertices retain their incident edges.

Likelihood work uses logs and per-node scales. `crpx_likelihood_workspace_log_partial()` provides normalised log partials and a log scale. Adding that scale recovers their unnormalised logs. For scaled likelihoods, `crpx_likelihood_workspace_partial()` exponentiates the same vector. Multiply each entry by the exponential of the returned log scale to recover its original value. Very small values can underflow, so use log partials for rare states. Both accessors return one entry per state for the requested node and pattern. The next ordinary partial query overwrites the exponentiated vector.

Read unweighted natural log likelihoods in compact pattern order with `crpx_likelihood_workspace_pattern_log_likelihoods(workspace, &count)`. The vector and the log partials belong to the workspace. Copy them before another evaluation or before clearing or freeing the workspace.

Workspaces retain their largest allocated capacity for reuse. Call `crpx_likelihood_workspace_clear()` to release retained storage. Retaining every partial costs $O(PVS)$ doubles for $V$ nodes. Setting `retain_partials=false` reuses $O(VS)$ working storage. Both partial queries then return `CRPX_ERROR_NOT_FOUND`, while the per-pattern log likelihoods remain available.

### Parsimony models

Pass `NULL` for the costs and zero for the number of entries to use unordered, equal-cost Sankoff parsimony. A change costs one and an unchanged state costs zero. Nodes with one child and hard polytomies (simultaneous divergences into more than two children) enter the calculation as given. Reusing the minimum cost for each child reduces the work to $O(EPS)$ for $E$ edges, $P$ patterns and $S$ states.

For general Sankoff costs, provide a row-major matrix `cost[parent_state][child_state]` containing finite nonnegative entries and a zero diagonal. Directed/asymmetric costs are supported, so changing the root can change the result. This mode takes $O(EPS^2)$ work. Parsimony treats each positive observation weight as an allowed state and ignores its magnitude. Use an explicit cost matrix to represent unequal change costs.

The returned total uses pattern weights. The per-pattern score accessor returns unweighted scores. Unit-cost totals are checked exactly up to $2^{53}$, the range of consecutive integers in `double`. Larger totals return `CRPX_ERROR_OVERFLOW`. General floating-point costs use checked floating-point accumulation. Scalar outputs remain unchanged on failure, and a failed parsimony call clears the pattern-score view.

Use `parsimony.h` for compact masks of up to 64 states. Choose the analysis wrapper to share arbitrary-state data with likelihood or to supply a cost matrix.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_parsimony_workspace_new()`, `crpx_parsimony_score()` and `crpx_parsimony_score_dna_alignment()` | Equal-cost unordered Sankoff scoring for 1–64 states, ambiguity masks and hard polytomies. Pattern-major masks and optional weights give checked weighted totals and optional unweighted pattern scores. One mutable worker buffer per concurrent call. Unit costs are root invariant. |

### Likelihood and reconstruction

Check that `crpx_substitution_model_states(model)` equals `crpx_character_data_states(data)` and that both use the same state order. For example, a four-state DNA model in A, C, G, T order requires observation vectors in that order. `crpx_substitution_model_frequencies(model)` returns the model’s normalised root probabilities $\pi_i$ in a borrowed array, valid until `crpx_substitution_model_free(model)`. In a directed model the initial distribution at the root can differ from the stationary distribution.

To score an unrooted tree, use a model that satisfies detailed balance with its root frequencies. For states $i,j$, this means $\pi_i P_{ij}(t)=\pi_j P_{ji}(t)$, so reversing an edge preserves the likelihood. This is the pulley principle ([Felsenstein 1981](https://doi.org/10.1007/BF01734359)). The evaluator and incremental sessions check this condition with `crpx_substitution_model_is_reversible()`. The analytic Poisson, F81 and HKY models satisfy it. Models with supplied rate matrices and binary-pair models must pass a numerical check. Symmetry of selected rates alone cannot establish stationarity.

For a single reversible instantaneous rate matrix $Q$, the transition probability matrix over time $t$ is $P(t)=\exp(tQ)$. Transitions on two consecutive edges therefore satisfy $P(t_1)P(t_2)=P(t_1+t_2)$. Independent exponential averaging and grid approximations can break this identity. For a logically unrooted tree with a binary storage root, use `collapse_binary_root` with `CRPX_BRANCH_SITEWISE_EXPONENTIAL` and [transition tables](#branch-length-grids-and-independent-gamma-lengths). Supply the combined length or mean in `root_edge_value` when the model reads edge values.

Use `crpx_likelihood_reconstruct_marginals()` to obtain each node's state probabilities conditional on all the observations. The same reversibility check applies to unrooted trees. Interpreting internal nodes as biological ancestors requires external rooting information. Joint maximum-likelihood assignments require a rooted tree because maximising over an extra root state differs from summing over it. Prepared bindings preserve the rootedness of the copied tree. Sessions recheck the live tree and model.

Unit-cost and ordered parsimony scores are root invariant. For a custom matrix on an unrooted tree, symmetry preserves the cost when an edge is reversed. The triangle inequality ensures that inserting a root within an edge cannot lower the minimum cost. Curupixá requires both conditions. Use an explicitly rooted tree for directed or non-metric costs.

### Repeated evaluation and reconstruction

Use `crpx_likelihood_workspace_new()` to prepare numerical storage. For one evaluation call `crpx_likelihood_evaluate()`. For repeated changes to a fixed tree's parameters, prepare a binding. For repeated changes to a live tree, use a [likelihood session](moves.md#accepted-and-trial-likelihoods). After a trial calculation, `crpx_likelihood_session_has_pending_trial()` tells you whether the session still needs a decision. Accept a successful trial with `crpx_likelihood_session_commit()` or discard a pending trial with `crpx_likelihood_session_reject()`.

For [ancestral state reconstruction](traits.md#discrete-ancestral-reconstruction), request marginal state probabilities or an optimal parsimony assignment and the states possible in any optimum. For [continuous traits](traits.md#continuous-traits), calculate phylogenetically independent contrasts and fit Brownian motion in linear memory, with optional marginal estimates at ancestral nodes. The [trait example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) uses both interfaces.

Construct `crpx_likelihood_binding_new(tree,data,&binding)` once, then call `crpx_likelihood_evaluate_prepared(binding,model,&options,workspace,&score)`. The binding owns a tree snapshot and retains one reference to immutable data. You may release the original tree and your data reference. Rebuild the binding to adopt edits. Release it with `crpx_likelihood_binding_free()` and the worker with `crpx_likelihood_workspace_free()`.

A binding can be shared read-only by workers with independent numerical workspaces. Repeated evaluations reuse the tip mapping, traversal and allocated buffers. A change in transition caching can grow the workspace. Explicit matrix exponentials can allocate temporary storage. Models and edge arrays are read afresh on every evaluation, so interleaving models/bindings cannot reuse stale parameters. `crpx_likelihood_workspace_clear()` explicitly releases retained capacity. `crpx_likelihood_workspace_storage_size()` includes that capacity and excludes allocator overhead.

## Branch length grids and independent gamma lengths

Use a transition table when many edges or proposed trees reuse the same lengths. For a character whose rate can change independently on each branch, use a gamma law for the effective length on each edge. This form of heterotachy allows one character to evolve rapidly on one lineage and slowly on another. The gamma shape controls the variation. Each character starts afresh, including repeated observations of the same pattern.

| What determines a branch transition? | Constructor in `substitution_model.h` | Tree lengths or `edge_values` |
| --- | --- | --- |
| One specified length per edge | `crpx_substitution_model_new_length_grid()` | Lookup lengths |
| One specified mean per edge, gamma variation about that mean | `crpx_substitution_model_new_gamma_grid()` | Lookup means |
| One gamma distribution for the whole tree, independent draws | `crpx_substitution_model_new_gamma_lengths()` | Replaced by the supplied mean and shape |
| A weighted choice among grid points, independent draws | `crpx_substitution_model_new_length_mixture()` | Replaced by the supplied distribution |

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
  crpx_status s = crpx_tree_new_from_newick ("[&R] (A:0.001,B:0.01,C:0.1);", &tree, NULL);
  if (!s) s = crpx_character_data_new_from_states (taxa, 3, 2, 2, observations, NULL, true, &data);
  if (!s) s = crpx_substitution_model_new_poisson (2, &base);
  if (!s) s = crpx_substitution_model_new_length_grid (base, t, 3, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR, &fixed);
  if (!s) s = crpx_substitution_model_new_gamma_grid (base, t, 3, 0.5, CRPX_LENGTH_EXACT,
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

The example gives `-8.49930607` for fixed lengths and `-8.66311532` for independent gamma lengths. To score a tree without lengths, omit the fixed-length calculation and replace the gamma grid constructor with `crpx_substitution_model_new_gamma_lengths(base, 0.01, 0.5, &gamma)`. To assign relative weights 1, 2 and 3 to the three fixed durations instead, retain the fixed table and use `crpx_substitution_model_new_length_mixture(fixed, (double[]){1, 2, 3}, 3, &gamma)`. The weights must be finite and non-negative with positive sum. A grid stores one matrix per point. With a common gamma distribution or a common discrete mixture, the constructor integrates once and all branches use the same averaged matrix.

### Selecting the grid

Supply strictly increasing points in the time units used to specify the rates. For table lookup, choose a positive zero replacement at the observed length scale. `CRPX_LENGTH_FLOOR` denotes the smallest positive representable double and serves as a fallback when no scale is available. Use the same positive replacement for grid construction and lookup. Positive values below the replacement keep their values. Include the replacement in the table if the tree contains zeros. Missing lengths receive one unit per biological edge with a warning. An exact table must include that duration. Otherwise lookup reports the missing point or an out-of-range duration. The tree itself retains the original lengths.

| Function in `length_grid.h` | Selection and intended use |
| --- | --- |
| `crpx_length_grid_init_distinct()` | Sort observed edge values and merge exact duplicates. Use the returned count for lossless reuse after zero replacement. |
| `crpx_length_grid_init_linear()` and `crpx_length_grid_init_logarithmic()` | Space points uniformly in length or log length, including both endpoints. Log spacing concentrates points near short branches. |
| `crpx_length_grid_init_empirical()` | Select empirical quantiles, including both extrema for two or more points. Repeated values affect ranks. Use the returned count after ties merge. |
| `crpx_length_grid_init_gamma()` | Take the conditional mean in each equal-probability gamma interval. Use equal weights for discrete integration, or use the continuous gamma constructor for direct integration. |
| `crpx_length_grid_init_adaptive()` | Bound the absolute interpolation error of each fixed-time transition probability. Pass `crpx_substitution_model_max_exit_rate(base)`, the tolerance and `NULL, 0` for the buffer and capacity to obtain the required count, then repeat with allocated storage. |

`CRPX_LENGTH_EXACT` requires equality in double precision. `CRPX_LENGTH_NEAREST` selects the closest point in length units, including outside the grid, and chooses the smaller length on ties. `CRPX_LENGTH_INTERPOLATE` blends the two neighbouring probability matrices linearly in length. Missing exact matches and extrapolation under interpolation give `CRPX_ERROR_OUT_OF_RANGE`. For tree search, rescore competitive trees at their original lengths. Even small transition errors can change their order.

### Reuse and conditional scores

Use the default `CRPX_BRANCH_FIXED` with every table, including gamma tables. Gamma and mixture constructors have already integrated over the durations. Share immutable tables between workers, with one numerical workspace per worker. A table stores $G K^2$ probabilities for $G$ points and $K\le512$ states. `crpx_substitution_model_grid_storage_size()` reports its storage in bytes. Borrow keys with `crpx_substitution_model_grid_points()` and row-major matrices with `crpx_substitution_model_grid_matrix()` until model destruction. A common law has no keys and one matrix at index zero. For a single averaged matrix use `crpx_substitution_model_compute_transition_matrix_gamma()`. This mathematical operation returns the identity at mean zero.

For a logically unrooted tree, use reversible processes with a common stationary distribution. A binary storage root requires `collapse_binary_root=true` with tables. Give `root_edge_value` the combined biological length or mean for lookup. A common law applies once on this edge. The other half is an exact identity. For distinct laws on different branches, use [branch models](#branch-models-and-derivatives).

To compare candidate lengths on one branch, prepare `crpx_likelihood_directions_new()`, then call `crpx_likelihood_evaluate_branch_grid()` with the child node, a grid over the same states, one pattern index and one prior weight per point (`NULL` for equal weights). Supply a log likelihood buffer of grid size. The optional outputs give normalised log posterior probabilities for `crpx_sample_index_from_log_weights()` and the log of the prior-averaged likelihood. For independent lengths multiply each pattern's log integral by its multiplicity and sum. Draw separately for each repeated observation. Pass `SIZE_MAX` as the pattern to score each candidate length shared by all observations on this edge.

Use a model with an instantaneous rate matrix and a fixed duration for derivatives, continuous histories and the Poisson indel process. The [technical appendix](tree-algorithms.md#integrating-a-branch-parameter) gives the independence assumptions, interpolation bound and measured effects on speed and tree rankings.

## Finite-state features

Choose rates in the units of the branch lengths. The instantaneous rate matrix $Q$ is also called the generator of the continuous-time Markov chain. For this matrix, the transition from a parent in state $i$ to its child in state $j$ over time $t$ has probability $[\exp(tQ)]_{ij}$. Each off-diagonal entry is a rate per unit time. The diagonal is the negative sum of the other entries in its row. A zero off-diagonal forbids a direct jump. Several jumps during the same branch can still connect the two states.

| Feature | Model constructor | Meaning of the inputs |
| --- | --- | --- |
| Nominal, equal rates | `crpx_substitution_model_new_poisson()` | Each alternative has the same rate. This is the symmetric Mk model. |
| Nominal, reversible | `crpx_substitution_model_new_from_exchangeabilities()` | Positive frequencies and non-negative exchangeabilities for pairs 01, 02, …, 12, … in upper triangle order. Off-diagonal rates are proportional to $r_{ij}\pi_j$ with mean stationary exit rate one. |
| General directed process | `crpx_substitution_model_new_from_rate_matrix()` | Row-major $K\times K$ rate matrix and $K$ non-negative root weights with positive total. The weights can concentrate on a single state. Rates keep their supplied scale. |
| Ordinal | `crpx_substitution_model_new_ordered()` | Two arrays of length $K-1$. Entry $i$ gives the rates $i\to i+1$ and $i+1\to i$. |
| Count | `crpx_substitution_model_new_copy_number()` | With state $i$, the gain rate is acquisition plus $i$ times duplication, and the loss rate is $i$ times loss. Zero is absorbing when acquisition is zero. |
| Hidden rate class | `crpx_substitution_model_new_with_hidden_classes()` | A visible process, a rate matrix for changes of class, a rate multiplier per class and class weights at the root. |

The last three models preserve the supplied rates. Ordered and count models require root weights, as does the general directed process. A count model with $K$ states blocks further gains at $K-1$. Increase $K$ and check stability if posterior probability accumulates at this boundary. For parsimony, [ordered reconstruction](traits.md#parsimony-reconstruction) charges one change per step between ranks.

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
  crpx_status s = crpx_tree_new_from_newick ("[&R] (A:0.2,B:0.3,C:0.4);", &tree, NULL);
  if (!s) s = crpx_character_data_new_from_states (names, 3, 2, 3, observations, NULL, true, &data);
  if (!s) s = crpx_substitution_model_new_ordered (3, up, down, root, &model);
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

The log likelihood at length 0.25 is `-12.928827`. The positive slope of `2.900717` means a small increase in that length would improve the score.

For a score alone, pass the same `crpx_branch_models` to `crpx_likelihood_evaluate_branch_models()` with a likelihood workspace. The baseline model in `models` specifies the root distribution. To vary the process along the tree, give `by_node` one model pointer per node and set `count` to the node count. A null entry selects the baseline. Each pointer refers to the incoming edge, so the root slot is ignored. All models must use the same states in the same order. Use `crpx_likelihood_reconstruct_marginals_branch_models()` for marginal probabilities or `crpx_likelihood_reconstruct_joint_states_branch_models()` for joint assignments and conditional draws.

On an unrooted tree, every edge must satisfy detailed balance with the same stationary distribution. A binary storage root divides one edge. Use the same model object on both halves there and whenever collapsing the root. Fixed lengths support any number of children. A directed model with a non-stationary root law requires a rooted tree.

`crpx_likelihood_directions_new()` stores a conditional likelihood vector for each side of every edge. It supports `CRPX_BRANCH_FIXED` and needs positive likelihood for each pattern. On a collapsed binary root vary the combined edge through the first child. Use `crpx_likelihood_evaluate_branch_length()` for a model specified by a rate matrix or `crpx_likelihood_evaluate_branch_grid()` for discrete candidates. The result owns the arrays and borrows immutable models until `crpx_likelihood_directions_free()`. Different workers can read it concurrently. Changing other branches, observations or model parameters requires a new snapshot.

`crpx_likelihood_directions_vectors()` exposes the parent-side vector $a$ including the root prior, child-side vector $b$ and log scale $c$. For a trial length $t$, let $v=\exp(tQ)b$ and $z=a^\mathsf{T}v$. The pattern log likelihood is $c+\log z$. Its slope is $g=a^\mathsf{T}Qv/z$ and curvature is $a^\mathsf{T}Q^2v/z-g^2$. The reported values sum these quantities with pattern weights. A positive slope indicates a local increase with length. An optimiser can use the slope and curvature to select the next trial length.

Two tree passes and $O(PVK)$ retained values suffice for $P$ patterns, $V$ nodes and $K$ states. A trial then needs one transition and two multiplications of a vector by $Q$ per pattern, independent of the number of tips. The exported vectors and derivative calculation use scaled ordinary probabilities. For grid scores the snapshot also retains log vectors wherever scaling would lose very small probabilities. The evaluator sums tiny products in log space. A zero denominator, including underflow, gives `CRPX_ERROR_NUMERIC`.

### Hidden rates within a trait

To let the rate of change vary along a lineage, augment the observed state with an unobserved rate class. With $K$ visible states and $H$ classes, joint state $cK+i$ represents visible state $i$ in class $c$. For visible-state rate matrix $Q$, class rate matrix $R$ and multipliers $r_c$, the joint rate matrix is $\mathrm{diag}(r)\otimes Q+R\otimes I_K$. A jump changes just one coordinate. The root probabilities are the products of the two sets of normalised root weights.

Call `crpx_character_data_new_with_hidden_classes(data, H, &expanded)` once. The copy repeats the likelihood of each visible observation for every class while preserving the compressed patterns, site indices and weights. Score `expanded` with the joint model. Sum the reconstructed probabilities at $cK+i$ over $c$ to obtain the marginal probability of visible state $i$. Release both character objects independently with `crpx_character_data_free()`. For a category fixed over the entire tree for each feature, use [site mixtures and ascertainment](site-models.md).

### State count and cost

The ceiling `CRPX_CTMC_MAX_STATES` is 512 for explicit rate matrices, including the product $HK$ in hidden models. The analytic equal-rates and F81 models accept larger alphabets. A general model stores $O(K^2)$ entries. In uniformisation the number of potential jumps has a Poisson distribution. Some jumps leave the state unchanged. Summing over the possible numbers of jumps gives the transition probabilities of the continuous-time Markov process. For $D$ positive off-diagonal rates a [Core transition product](numerics.md#finite-markov-chains) takes $O(K+D)$ work per uniformisation term. The term count depends on the rates, time and contributions from rare states.

For a short feature matrix, pruning applies transitions directly. When log partials span a wide range, the calculation groups entries of similar magnitude and combines the projected groups in log space. For many patterns a dense transition can be reused. This cache costs up to $8EK^2$ bytes on $E$ edges with eight-byte doubles. Joint maximisation uses the full cache for explicit rate matrices. At 512 states and 1,000 edges this is 1.95 GiB. Conditional sampling can compute a single transition row at the selected parent. Measure retained workspace bytes with `crpx_likelihood_workspace_storage_size()`.

Default fixed-length pruning uses ordinary double transition products and log partials. An individual transition smaller than the representable range can become zero. For example, exactly 180 jumps of a Poisson process with mean one have log probability $-1-\log(180!)$. To retain such paths in likelihood and ancestral reconstruction, initialise `crpx_likelihood_options` and set `branch_mode = CRPX_BRANCH_FIXED_LOG`. Explicit generators then use log-domain uniformisation for $t\max_i(-q_{ii})\le2048$. Larger products give a range error. This costs extra work. For an optional faster calculation with a reported error interval see [bounded approximation](#bounded-approximation).

The [feature benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/feature-likelihood.c) scores four features on eight tips using a prepared binding and streaming partials. With GCC 14 at `-O3` on an AMD EPYC 9V74, the [saved run](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/feature-likelihood.tsv) took about 0.7 ms per 61-state score. At 512 states it took 31.9 ms for local ordered changes and 42.0 ms for a dense generator. Both retained 76,552 workspace bytes, excluding the model, observations, binding and temporary storage. The dense control uses equal exchangeabilities and checks the score against analytic Poisson pruning. Timing depends on the observed states.

An [earlier version](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/feature-likelihood-baseline.tsv) formed a full transition matrix whenever finite log partials differed by at least 600. This cost 1.62 s per 512-state ordered score. Grouping the inputs preserved the reported scores to 12 significant digits on all twelve inputs. To rerun the current implementation with an installed library, compile the benchmark with `cc -O3 tests/benchmarks/feature-likelihood.c $(pkg-config --cflags --libs --static curupixa-phylogenetics) -o feature-likelihood` and run `./feature-likelihood`.

### Bounded approximation

`crpx_likelihood_evaluate_truncated()` scores a prepared binding under an explicit rate matrix with fixed lengths. Choose a per-edge Poisson tail tolerance between `DBL_EPSILON` and one, excluding one. Each length times the largest exit rate must be at most 64. The result bounds the total weighted log likelihood in exact arithmetic. Floating-point rounding and underflow are separate sources of error. The workspace retains the truncated partials and pattern scores if requested.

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

At tolerance $10^{-12}$ the [benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/feature-likelihood.tsv) took 1.09 ms for the 512-state ordered model with interval width $1.21\times10^{-6}$ log units. The dense case took 29.6 ms with width 0.0105. Here the approximation helped most when only neighbouring states could change directly. To rank two trees, compare their intervals and refine the scores if the intervals overlap.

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

Poisson/equal-rates and F81 support arbitrary positive state counts. HKY uses DNA in A, C, G, T order. The stationary mean substitution rate is one, except for the constant one-state process. Frequency weights must be positive and finite. Constructors normalise them with checked arithmetic. Fixed transition matrices use analytic exponential decays. Averaging over an exponential length replaces each decay by its analytic Laplace transform. Both expressions are available in closed form.

The exponential parameter is a mean length in expected substitutions per site. Integration is independent per supplied edge and per site. Integer pattern weights remain exact repetitions of that sitewise model. For lengths shared by all sites, integrate the product of site likelihoods over the common lengths.

Fixed mode with an instantaneous rate matrix uses each edge's own tree length or an explicit per-node override. Sitewise mode accepts distinct edge means or a common mean without adding branch lengths to the tree. The stem above the root is ignored. An explicit binary-root collapse parameter chooses one process for the edge divided by an artificial root. By default, each child edge retains its process. Other degree-two vertices remain explicit. The topology is preserved during scoring.

### General four-state generators

For DNA, choose `crpx_substitution_model_new_hky()` for a transition/transversion multiplier or `crpx_substitution_model_new_gtr()` for general time-reversible (GTR) substitution. For arbitrary state counts use `crpx_substitution_model_new_poisson()` for equal rates or `crpx_substitution_model_new_f81()` for unequal stationary frequencies. Release all these models with `crpx_substitution_model_free()`.

`crpx_substitution_model_new_gtr()` takes four base frequencies and six positive exchangeabilities in AC, AG, AT, CG, CT, GT order. The mean exit rate at stationarity is one. `crpx_substitution_model_new_from_four_state_rates()` retains the scale of the supplied matrix, so branch lengths must use its time unit. Use `crpx_substitution_model_copy_rate_matrix()` to copy the fitted or supplied instantaneous rates $Q$. The transition probabilities over duration $t$ are the entries of $P(t)=\exp(tQ)$. `crpx_substitution_model_compute_transition_matrix()` forms a transition matrix and `crpx_substitution_model_apply_transition()` applies a transition to a vector.

For reversible models, `crpx_substitution_model_write_paml()` saves the exchangeabilities and frequencies in the format used by Phylogenetic Analysis by Maximum Likelihood (PAML). `crpx_substitution_model_read_paml()` returns a new model with stationary mean rate one. Keep the original scale separately when branch lengths refer to absolute time. See [PAML matrix files](sequences.md#paml-matrix-files) for the format and a complete example.

`crpx_substitution_model_new_from_four_state_rates()` accepts a potentially non-reversible rate matrix and an explicit root distribution. Each row must sum to zero and off-diagonal rates must be non-negative. Fixed-length transitions use uniformisation with scaling and squaring. A four-by-four resolvent gives the sitewise exponential integral.

For two binary traits, `crpx_substitution_model_new_binary_pair()` builds states 00, 01, 10 and 11 with eight conditional rates for single-bit changes. A character evolves independently when its rates are the same in both states of the other character. Use the likelihood evaluator to score each set of rates and [reconstruction](traits.md) to infer ancestral states.

### Workspaces and partials

Character data and substitution models are immutable and separately owned. Each ordinary evaluation borrows inputs for the duration of the call. It checks the mapping from tip names to data rows and recalculates edge transitions, traversal order and partial likelihoods from tips to root. This prevents accidental reuse after changes to the model, lengths or topology. Workers can share read-only inputs while retaining separate workspaces. An application using the Message Passing Interface (MPI) distributes the work and transfers the results between processes.

The conditional likelihood at a node combines contributions from all children in log space. Normalisation at each node limits the range of stored values. An impossible observation gives negative infinity with a successful status. Zero-weight patterns contribute zero. On error, scalar outputs remain unchanged and cached views become invalid. The accessors return per-pattern log likelihoods, normalised log partials and their scales. Use the log accessor to inspect components that would underflow after exponentiation.

Retaining all partials uses $O(PVS)$ doubles for patterns $P$, nodes $V$ and states $S$. Streaming reuses $O(VS)$ partial storage, retains $O(P)$ pattern logs and disables node-partial getters. [Transition storage](#state-count-and-cost) depends on the model. Input pattern storage separately uses $O(PNS)$ doubles for taxa $N$.

For Poisson and F81, multiplying by a transition matrix takes one stationary weighted sum and one calculation per state. This costs $O(PES)$ across $P$ patterns and $E$ edges with $S$ states. For HKY the calculation stores one four-state log transition matrix per edge for reuse across patterns.

For short HKY branches, series expansions avoid cancellation. The integrated formula uses sums of positive terms. On the tested Linux platform, intermediate calculations in `long double` retained transitions too small for `double`. When both types have the same range, extreme inputs may produce a recoverable overflow error. The tests did not cover platforms with that restriction.

### Parsimony through the same interface

With `crpx_character_analysis_score_parsimony()`, reuse the names, patterns, ambiguity and site weights from likelihood scoring. Equal change costs take $O(PES)$ work. A general directed cost matrix takes $O(PES^2)$. Positive observation weights indicate allowed states irrespective of magnitude. Only topology and the state costs enter the recursion. Use `crpx_character_analysis_get_pattern_parsimony_scores()` for the unweighted minimum cost of each pattern. On unrooted trees the check for the triangle inequality adds $O(S^3)$ work per custom cost matrix on each call.

For a DNA alignment, `crpx_parsimony_score_dna_alignment()` matches tips by name and converts ambiguous bases to four-state masks. For an arbitrary alphabet of up to 64 states, `crpx_parsimony_score()` accepts one mask per pattern and tip and returns an integer total. Allocate a `crpx_parsimony_workspace` with `crpx_parsimony_workspace_new()` per worker and call `crpx_parsimony_workspace_free()` after the last tree.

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

The local biomcmc-recomb and guenomu implementations both calculate an HKY transition averaged over an exponential branch-length distribution, then use pruning and weighted site-pattern log likelihoods. Guenomu adds scaling and equal-weight site categories. Curupixá uses these mathematical ideas with explicit immutable models, separate worker-owned workspaces and recoverable errors.

### Sources and implemented assumptions

| Local reference | Relevant code |
| --- | --- |
| `../biomcmc-recomb/src/likelihood.c:46–80` | HKY normalisation, analytic decay rates and exponential-averaged transitions. |
| `../biomcmc-recomb/src/likelihood.c:94–134` | Pruning and weighted site likelihoods using the same averaged matrix on each edge. |
| `../biomcmc-recomb/src/update_chain_params.c:156–179` | The proposed segment mean determines the transition matrix for every edge. |
| `../guenomu/lib/phylogeny.c:285–304` | Empirical frequencies, discrete gamma category means and initial averaged matrices. |
| `../guenomu/lib/phylogeny.c:332–378` | Closed-form HKY projectors, decay rates and exponential averaging. |
| `../guenomu/lib/likelihood.c:64–134` | Per-pattern/category scaling, root-edge evaluation and log-space category averaging. |
| `../guenomu/src/main.c:168` | The importance-sampling path selects the constant likelihood implementation. |
| `../guenomu/src/test/main_likelihood.c:31–47` | The standalone test invokes the actual likelihood engine. |

The model in [Martins, Leal and Kishino (2008), DOI 10.1371/journal.pone.0002651](https://pmc.ncbi.nlm.nih.gov/articles/PMC2440540/) explicitly assumes independent branch lengths across edges and alignment positions, conditional on the segment's mean. This supports the sitewise interpretation of the executable reference code. Guenomu's category mixture makes the mean vary between site categories. Within each category the matrices integrate over exponentially distributed lengths.

### Transition model and units

Use A,C,G,T state order, stationary frequencies $\pi$, $\pi_R=\pi_A+\pi_G$ and $\pi_Y=\pi_C+\pi_T$. For HKY, the unnormalised off-diagonal generator entries are $q_{ij}=\pi_j\kappa$ for A↔G or C↔T, and $q_{ij}=\pi_j$ otherwise. Divide by
$$
D=2\left[\kappa(\pi_A\pi_G+\pi_C\pi_T)+\pi_R\pi_Y\right]
$$
and set each diagonal entry to the negative sum of the off-diagonal rates in its row. This gives stationary mean substitution rate one, so fixed lengths and exponential means use expected substitutions per site. The non-negative decay rates are $0$, $1/D$, $(\kappa\pi_R+\pi_Y)/D$ and $(\kappa\pi_Y+\pi_R)/D$. Writing the associated projectors as $\Pi_k$, the fixed and averaged transitions are
$$
P(t)=\sum_k\Pi_k e^{-a_k t},\qquad
\bar P(\mu)=\int_0^\infty P(t)\mu^{-1}e^{-t/\mu}\,dt
=\sum_k\frac{\Pi_k}{1+a_k\mu}=(I-\mu Q)^{-1}.
$$
Here $\mu$ is the mean length. At zero mean the transition matrix is the identity. The reference code uses the density $e^{-t/\mu}/\mu$ for positive $\mu$. Its accompanying text printed the exponent with the wrong sign.

For arbitrary-state F81, $Q_{ij}=\pi_j/(1-\sum_s\pi_s^2)$ for $i\ne j$. Uniform frequencies give the equal-rates Poisson model. With $K>1$ states its decay rate is $K/(K-1)$. The binary equal-rates case therefore has $P_{00}(t)=(1+e^{-2t})/2$. Curupixá handles the one-state constant process separately.

### Sitewise and shared-edge marginal likelihoods

With `CRPX_BRANCH_SITEWISE_EXPONENTIAL` each edge length varies independently across sites and edges. Raising a pattern's averaged likelihood to its integer weight therefore accounts for repeated observations. Each edge may have a distinct mean. Write $L_h(\mathbf t)$ for the likelihood at site $h$ given edge lengths $\mathbf t$ with joint density $p$. The following expressions give the likelihood with independent lengths (left) and shared lengths (right).
$$
\prod_h\int L_h(\mathbf t)p(\mathbf t)\,d\mathbf t
\quad\hbox{versus}\quad
\int\prod_h L_h(\mathbf t)p(\mathbf t)\,d\mathbf t.
$$
The [gamma and discrete alternatives](#branch-length-grids-and-independent-gamma-lengths) also use the first expression. The second requires joint integration. When only one edge varies, `crpx_likelihood_evaluate_branch_grid()` with pattern `SIZE_MAX` and prior weights evaluates the shared-length integral under a discrete distribution on that edge.

For a binary process with a stationary root and two observed zero states joined by one edge, one site's joint likelihood is $f(T)=(1+e^{-2T})/4$. With two repeated sites and $T\sim\mathrm{Exp}(\text{mean }\mu)$,
$$
\mathbb E[f(T)^2]=\frac{1+2/(1+2\mu)+1/(1+4\mu)}{16},\qquad
\mathbb E[f(T)]^2=\left[\frac{1+1/(1+2\mu)}{4}\right]^2.
$$
At $\mu=0.5$ the shared-length likelihood $\mathbb E[f(T)^2]$ is $7/48$. With independent lengths the likelihood $\mathbb E[f(T)]^2$ is $9/64$. A short shared edge favours agreement at both sites simultaneously.

### Root-edge convention

In both reference calculations a binary storage root represents a position on an edge. Guenomu directly connects its two root children with one transition matrix. A fixed process satisfies $P(t_1)P(t_2)=P(t_1+t_2)$, so splitting an edge preserves its path likelihood. Independently averaged exponential edges generally satisfy $\bar P(\mu_1)\bar P(\mu_2)\ne\bar P(\mu_1+\mu_2)$.

The default Curupixá convention attaches one process to each supplied non-root edge. The explicit binary-root collapse option instead uses one specified effective root-edge parameter and an identity process on the other half. This preserves the reference's single root-edge interpretation without silently inferring an exponential prior from two supplied half-edges. A root at a degree-three internal node avoids artificial edge splitting naturally. The root stem never contributes an additional transition.

### Numerical and concurrency checks

- Biomcmc-recomb stores loop indices and partial-vector pointers at file scope (`likelihood.c:29–32`), so concurrent evaluations share mutable scratch state. Its pruning lacks scaling and can underflow on large trees.
- Guenomu allocates `lnmax` arrays with `malloc` (`phylogeny.c:200–203`), then initialises tip scales only for category indices greater than zero (`phylogeny.c:49–55`). Category-zero tip scales are read uninitialised by likelihood evaluation.
- Guenomu exposes a nominal state-count argument but requires four states (`phylogeny.h:60`). Generic state handling requires new loops and storage contracts.
- A zero total frequency for purines or pyrimidines causes division by zero in the legacy analytic projectors. Curupixá requires positive finite frequency weights and checks representability after normalisation.
- Global real/dummy likelihood function pointers and cyclic proposal-vector ownership belong to the original applications. Curupixá keeps scoring mode, data ownership and cache validity in explicit objects.

Both reference sources credit Leonardo de Oliveira Martins and carry GPL-2.0-or-later notices (2006 and 2009 respectively). Derived Curupixá sources retain that attribution and are now offered under MIT with the author’s confirmed rights.
