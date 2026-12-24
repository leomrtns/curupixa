# Tree distributions and sampling

[Inference](inference.md) · Include [`<curupixa/inference.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) and link `curupixa::inference`.

Prepare one `crpx_tree_summary` with [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h). Use it for [point estimates](summaries.md#point-estimates) and for sampling or scoring with [tree_distribution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_distribution.h). Choose a mode by the observations available.

| Mode for `crpx_tree_distribution_sample()` | Required observations | Possible output | Exact log probability |
| --- | --- | --- | --- |
| [`CRPX_TREE_SAMPLE_EMPIRICAL`](#empirical-trees) | Complete trees and their weights | An observed tree with its lengths | Yes |
| [`CRPX_TREE_SAMPLE_CCP`](#conditional-clade-probabilities) | Binary trees with observed parent and child relationships | Any combination allowed by the observed divisions | Yes, under CCD1 |
| [`CRPX_TREE_SAMPLE_SPLITS`](#sampling-from-bipartitions-alone) | Weighted bipartitions alone, or the clades or splits of complete trees | A compatible, possibly unresolved tree | Unavailable |
| [`CRPX_TREE_SAMPLE_QUARTETS`](#quartet-guidance) | Complete trees, including unresolved trees | A compatible tree guided by sampled quartets | Unavailable |

## Empirical trees

Use `crpx_tree_summary_new(space, factors, &model)` for a collection of trees with matching unique tip names and logical rootedness. Each entry has a count $n_i$ (its multiplicity) and an optional factor $a_i$. With `NULL` factors, $a_i=1$. Entry weight is $w_i=n_i a_i$. Its probability is $w_i/\sum_j w_j$. For example, two copies of one topology and one of a second give relative frequencies $2/3$ and $1/3$. Applying a likelihood factor to a posterior sample changes those frequencies.

`crpx_tree_summary_new_from_log_factors()` subtracts the largest log factor before exponentiation. Minus infinity gives zero weight. Underflow can exclude extremely small contributions. Use `crpx_tree_summary_entry_weight()` for the weight in the fitted units and `crpx_tree_distribution_entry_probability()` for the normalised value. `crpx_tree_summary_sample_count()` reports the integer total for count input. `crpx_tree_summary_total_weight()` also works with real weights.

An empirical draw chooses an entry, including its annotations. The probability of its topology sums over every matching entry, ignoring lengths. The draw calls `crpx_tree_summary_entry_quantile()` to find the first cumulative weight above the random threshold in logarithmic time. The combined log frequency of its topology is available from the same lookup. Scoring an arbitrary tree compares it with each entry using rooted clades or unrooted bipartitions.

## Conditional clade probabilities

See [relationships and divisions](tree-algorithms.md#relationships-and-divisions) for how the same directed graph supports several optimisation and sampling objectives.

A clade frequency measures how often a set of descendants occurs. A conditional clade probability (CCP) measures how often a particular division occurs among trees containing that set. A conditional clade distribution (CCD) assigns probabilities to complete trees. In CCD1 the probability of each division depends only on its parent set.

For a binary tree, the two child sets $A,B$ are disjoint and cover the parent $C$. Let $w(C)$ sum the weights of trees containing $C$, and $w(C\to A,B)$ sum those displaying this division. Starting at the full set, draw a division, repeat for each child and stop at singletons.

$$
p(A,B\mid C)=\frac{w(C\to A,B)}{w(C)},\qquad
p(T)=\prod_{C\ \mathrm{internal\ in}\ T}p(A_C,B_C\mid C).
$$

For unrooted trees, place a computational root on the terminal edge of the first taxon. Reading every other bipartition on the side away from this tip gives nested or disjoint sets within each tree. The two maximal proper subsets of a binary parent are its children. This recovers the divisions from splits grouped by tree. Curupixá uses a postorder traversal to record the sets and divisions directly. The orientation is fixed during fitting and evaluation. Generated trees retain the unrooted flag. Changing the reference taxon can change the fitted distribution.

### What disappears when we pool splits

Consider two samples of three equally weighted rooted trees. Each row shows the division of one three-taxon clade. In that tree the remaining tip is the other child of the root.

| Parent | Sample 1 | Sample 2 |
| --- | --- | --- |
| ABC | AB and C | AC and B |
| ABD | AD and B | AB and D |
| ACD | AC and D | AD and C |

In each sample AB, AC, AD, ABC, ABD and ACD occur once each. Yet `(((A,B),C),D);` has CCD1 probability $1/3$ in sample 1 and zero in sample 2. Adding the same reference tip beside the root gives the corresponding example for unrooted splits. Pooled frequencies lose the information about which child sets occurred together.

Store the observations once. `crpx_tree_summary_component_count()` includes singleton sets and the full set. To inspect the graph start at `crpx_tree_summary_full_component()`. Read a `crpx_tree_component` with `crpx_tree_summary_component()` and follow `first_division` with `crpx_tree_summary_division()`. Each division gives the two child IDs, its weight, its conditional probability and the next division ID. `SIZE_MAX` ends the list. `crpx_tree_summary_find_component()` looks up packed words. A feature index in the [support table](summaries.md#topology-frequencies-and-support) identifies a non-trivial relationship and has a separate numbering scheme.

### Sampling and optimisation

```c
#include <curupixa/inference.h>

static double uniform_draw (void *state)
{
  return crpx_rng_stream_double (state);  /* One initialised stream per worker. */
}

crpx_status sample_ccp (const crpx_tree_summary *model, crpx_rng_stream *rng,
                        crpx_tree **out, double *log_probability)
{
  /* Each new combination of divisions has its own topology probability. */
  return crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL,
                                        uniform_draw, rng, out, log_probability);
}
```

Initialise the stream once with `crpx_rng_stream_init()`. A draw can combine subtrees never observed together. For $n$ tips it visits $n-1$ internal nodes, scans their division lists and uses at most $n-1$ random draws. The pending subtrees use $O(n)$ storage. With unary or multifurcating observations after orientation, `crpx_tree_summary_has_ccp()` is false and CCP requests return `CRPX_ERROR_UNSUPPORTED`.

Use `crpx_tree_distribution_log_probability()` to score a supplied tree under the empirical or CCD1 model. Matching tip names and logical rootedness are required. A valid binary topology outside the CCD1 distribution gives minus infinity. For repeated scoring with explicit tip IDs, use `crpx_tree_ccp_log_probability_oriented()` with a `crpx_tree_ccp_workspace_new()` workspace per worker. For an unrooted sample first obtain an oriented copy with `crpx_tree_summary_orient()`. Free that tree and call `crpx_tree_ccp_workspace_free()` after use. The workspace reuses packed masks and traversal arrays. Expected work scales with node count times words per mask plus divisions inspected.

For explicit input correspondence, `crpx_tree_summary_new_from_mapped_trees()` uses `tips[entry][taxon]` and distinct names supplied in bit order. Gene copies can have separate names. Supply either integer multiplicities or real weights. Zero real weights skip entries. The [Python example](https://github.com/leomrtns/curupixa/blob/main/examples/python_api.py) shows the mapping and workspace calls.

`crpx_tree_summary_estimate(model, CRPX_SUMMARY_CCP_MAP, &tree, &score)` finds the highest-probability CCD1 topology. Its dynamic programme starts with zero at tips and maximises $\log p(A,B\mid C)+S(A)+S(B)$ over observed divisions. The score is the natural log probability. [HIPSTR](summaries.md#hipstr-and-mrhipstr) uses the same graph with marginal clade or split frequencies. Empirical MAP selects the most frequent observed topology.

## Sampling from bipartitions alone

Supply a candidate list of complete unordered bipartitions. The following function takes one relative frequency per split, in the bit order given by `labels`. For counts, replace `1.0` by the total number of sampled trees. Each tree can contribute many splits, so the sum of the split counts usually exceeds this denominator.

```c
#include <curupixa/inference.h>

crpx_status draw_from_splits (size_t taxa, const char *const *labels,
                              const crpx_bipartition_t *splits, const double *frequency,
                              size_t count, crpx_uniform_function uniform, void *state, crpx_tree **out)
{
  crpx_tree_summary *model = NULL;
  *out = NULL;
  /* Opposite encodings of one split add to the same weight. */
  crpx_status status = crpx_tree_summary_new_from_bipartitions (taxa, labels, splits, frequency,
                                                               count, 1.0, &model);
  if (status == CRPX_OK)
    status = crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_SPLITS, NULL,
                                            uniform, state, out, NULL);
  crpx_tree_summary_free (model);  /* For repeated draws, keep model until the last draw. */
  return status;
}
```

Trivial splits and zero weights contribute nothing. Each combined weight must be finite and between zero and the denominator. An empty list gives the star tree. For [partial species splits](paralogs.md#missing-species), first score complete candidates against the observed species masks. Passing the stored side alone would assign all absent species to its complement.

For each positive support $f_s$, draw an independent uniform $U_s$ and sort by decreasing $\log f_s-\log(-\log U_s)$. This gives a random order weighted by support. Retain each split compatible with all earlier selections. For example, if `AB | CDE` comes before `AC | BDE`, only the first survives. Without further splits the tree remains unresolved. Every draw retains all tips. Extended consensus uses the same compatibility rule in decreasing support order. Supply your own priority per feature to `crpx_tree_summary_greedy_consensus()` to change the order while keeping the compatibility rule and summed support score.

Greedy selection changes the frequencies of conflicting splits. Even a compatible split with low support is always retained when it conflicts with nothing. This sampler therefore defines a construction rule without fitting the supplied frequencies as exact output probabilities. Sorting $F$ candidates costs $O(F\log F)$. Compatibility costs at most $O(FnW)$ for $W=\lceil n/64\rceil$ words per mask. Building the inclusion hierarchy can take $O(n^2W)$.

## Quartet guidance

`CRPX_TREE_SAMPLE_QUARTETS` draws one observed resolution per four-taxon subset according to entry weights. An unresolved draw contributes zero. For each candidate split count agreements minus conflicts across quartets it resolves. Add four times this count divided by the total number of quartets to its log priority before compatible selection. This heuristic requires enumeration of $\binom n4$ quartets. `crpx_tree_sampling_options_init()` sets `max_quartets` to 100,000. A larger request returns `CRPX_ERROR_UNSUPPORTED` unless the caller raises the limit.

## Ownership and proposal probabilities

The summary owns its data. Share it read-only and free it with `crpx_tree_summary_free()` after the last worker finishes. Free each returned tree with `crpx_tree_free()`. Reconstructed trees have no estimated lengths. Use [length assignment](rooting.md#prepared-distribution-and-assignment) separately. A failed draw can advance the stream.

For split and quartet draws, pass `NULL` for the log probability output. Many construction orders give the same tree. Requesting their topology probability returns `CRPX_ERROR_UNSUPPORTED`. For [Metropolis–Hastings proposals](tree-search.md#acceptance-decisions) the empirical and CCD1 evaluators give forward and reverse topology probabilities. Include separate proposal factors for lengths and other parameters. Check that any adaptation preserves the intended stationary distribution.

## References

- [Larget (2013)](https://doi.org/10.1093/sysbio/syt014) derives conditional clade probabilities for topology estimation.
- [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054) use conditional divisions in ALE to combine observed subtrees.
- [Berling et al. (2025)](https://doi.org/10.1371/journal.pcbi.1012789) distinguish CCD1 from models parameterised by marginal clade probabilities (CCD0) or conditioned on additional sister information (CCD2).
