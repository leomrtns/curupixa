# Tree priors, dates and molecular clocks

[Inference](inference.md) · Include `<curupixa/inference.h>` and link `curupixa::inference`.

Use a tree prior to specify probabilities for topologies and, if needed, branching times. Given the times, a molecular clock specifies rates of substitution on the branches. Multiplying each duration by its rate gives the length needed for a sequence likelihood. For time conversion and particle weights alone, include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Topology and time priors](#tree-priors) | [tree_prior.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) | `crpx_tree_prior_sample()`, `crpx_tree_prior_log_density()` |
| [Resolve a constraint tree](#constraint-resolutions) | [tree_prior.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) | `crpx_tree_resolution_sample()`, `crpx_tree_resolution_log_probability()` |
| [Draw or score rates](#molecular-clocks) | [molecular_clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/molecular_clock.h) | `crpx_clock_sample_rates()`, `crpx_clock_evaluate_rate_log_density()` |
| [Convert ages and rates](#dates-rates-and-likelihood) | [clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/clock.h) | `crpx_clock_compute_ages_from_lengths()`, `crpx_clock_compute_lengths_from_ages()` |
| [Particle weights and resampling](#numerical-smc-primitives) | [particle_weights.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/particle_weights.h) | `crpx_particle_normalise_log_weights()`, `crpx_particle_choose_next_temperature()`, `crpx_particle_resample_indices()` |

## Tree priors

Initialise a `crpx_tree_prior` with its kind and relevant parameters, then call `crpx_tree_prior_sample()` or `crpx_tree_prior_log_density()`. All four kinds return rooted binary trees with contemporary tips. Supply labels to copy or pass `NULL` for numeric names. Free each sampled tree with `crpx_tree_free()`.

| Prior kind | Conditioning and parameters |
| --- | --- |
| `CRPX_TREE_PRIOR_UNIFORM` | Each labelled rooted binary topology has the same probability (proportional to distinguishable arrangements, PDA). Lengths are absent. |
| `CRPX_TREE_PRIOR_YULE` | Tip count and fixed origin age, positive birth rate, complete extant sampling. |
| `CRPX_TREE_PRIOR_BIRTH_DEATH` | The same conditioning, with a non-negative death rate that may equal or exceed the birth rate. |
| `CRPX_TREE_PRIOR_COALESCENT` | Kingman coalescent with constant pairwise waiting-time scale, for example $2N_e$ generations for diploids with effective population size $N_e$. |

Under Yule and birth–death priors, the returned tree contains only extant lineages and their ancestors. The origin marks the start of the process. The crown is the most recent common ancestor of the extant tips. The stem between them is omitted. All branching ages, including the crown age, are sampled conditional on being younger than `origin_age`.

In the coalescent, with $k$ extant lineages, draw an exponential wait at rate $\binom{k}{2}/s$ for `coalescent_scale` $s$. Choose the merging pair uniformly.

The density refers to labelled trees with unordered children and to branching ages sorted in time. Each unordered pair of children contributes once. Supply a rooted binary tree. Dated priors require positive durations and contemporary tips. Changing time units changes the density. The uniform topology prior ignores lengths.

### Conditioning on a specified root split

`crpx_tree_prior_sample_given_root_split()` accepts one boolean group assignment per input tip and samples conditional on that root division. Both groups must be nonempty. Under the uniform prior, draw the topology within each group independently and uniformly. Dated coalescent/Yule/birth–death priors retain their branching-time distribution and sample compatible ranked histories directly. At each step before the final merger, the probability of choosing the first side is its remaining within-side merger count divided by the total remaining within-side merger count. This avoids rejection sampling for rare splits.

`crpx_tree_prior_split_log_probability()` returns $\log P(S)$ for the specified unordered split $S$. For a tree $T$ containing that root split, subtract this value from the result of `crpx_tree_prior_log_density()` to obtain $\log p(T\mid S)=\log p(T)-\log P(S)$. For an incompatible tree the conditional log density is $-\infty$.

For example, four labelled tips have 15 equally probable rooted binary topologies under the uniform prior. A specified split `AB|CD` occurs in one topology. Both log probabilities are $-\log 15$, so the conditional log probability of that topology is zero.

```c
#include <curupixa/inference.h>
#include <stdio.h>

int main (void)
{
  /* Choose the uniform prior on labelled rooted binary topologies. */
  crpx_tree_prior prior = {.kind = CRPX_TREE_PRIOR_UNIFORM};
  double log_split;
  /* The two tips on a given side identify a particular split, here AB|CD. */
  crpx_status s = crpx_tree_prior_split_log_probability (&prior, 4, 2, &log_split);
  if (!s) printf ("Log probability of AB|CD %.6f\n", log_split);  /* -2.708050 */
  return s != CRPX_OK;
}
```

### Constraint resolutions

`crpx_tree_resolution_sample()` draws a binary refinement of a constraint tree. It keeps each original relationship, assigns zero length to new edges and rejects unary constraints. To evaluate a binary candidate with the same logical rootedness, supply `crpx_tree_resolution_log_probability()` with both sets of tip IDs in matching taxon order. An incompatible candidate has log probability minus infinity. See [resolution counts](moves.md#constructing-trees-and-resolving-constraints) for the rooted and unrooted normalisers.

## Molecular clocks

For a rooted tree, let $a_v$ be the age of node $v$, increasing into the past. A branch from parent $u$ to child $v$ has duration $a_u-a_v$. The clock model gives a distribution for its rate $r_v$ in substitutions per site per unit time. `crpx_clock_sample_rates()` draws rates into a caller-owned array. `crpx_clock_evaluate_rate_log_density()` evaluates supplied rates conditional on the ages. Both index the branch by its child ID. Supply a separate rate array with one element per node. The root slot must contain `mean_rate`, including when evaluating rates supplied by the caller. A different positive root rate gives log density `-INFINITY`. Zero, negative or non-finite rates give `CRPX_ERROR_INVALID_ARGUMENT`. Use a traversal workspace per worker. A failed draw may consume random numbers and leave a partially filled array.

### Rate models

Initialise a `crpx_clock_model` with its kind, arithmetic mean rate and relevant dispersion, then call `crpx_clock_sample_rates()` or `crpx_clock_evaluate_rate_log_density()`. The root array entry equals the supplied mean rate and has no density factor. Callers retain ownership of all arrays and may release them after the call. Give each concurrent evaluation its own workspace and random stream.

| Kind | Definition |
| --- | --- |
| `CRPX_CLOCK_STRICT` | Every branch rate equals the supplied mean. Sampling is deterministic. The log score is zero when all rates match and minus infinity otherwise. |
| `CRPX_CLOCK_LOGNORMAL` | For arithmetic mean $m$ and log standard deviation $s$, draw independent log rates with mean $\log(m)-s^2/2$. |
| `CRPX_CLOCK_EXPONENTIAL` | Independent exponential branch rates with mean $m$. Dispersion is unused. |
| `CRPX_CLOCK_AUTOCORRELATED` | Conditional lognormal rates between branch midpoints, with conditional arithmetic mean equal to the parent's rate. |

For the autocorrelated model, conditional log variance is $s^2(t_{\rm child}+t_{\rm parent})/2$ for dispersion $s$ and branch durations $t$. Root children use the fixed mean rate at the root and half their own duration. Thus dispersion has inverse square-root time units. Independent lognormal dispersion is dimensionless. When the interval between midpoints is zero, the child rate equals the parent rate with probability one. Positive dispersion is required for both lognormal kinds. For a strict clock, pass `NULL` as the random callback. Each branch has a constant rate in this approximation.

For variable rates the returned log density is with respect to branch rates, conditional on dates and model parameters. It excludes the age prior, calibrations, hyperparameter priors and any Jacobian introduced by a downstream parameter transformation. In particular, proposing a rate in log coordinates still requires the appropriate proposal-density ratio.

## Dates, rates and likelihood

`crpx_clock_compute_lengths_from_ages()` accepts node ages increasing into the past, plus either absolute branch rates or a single positive rate. It returns `(parent_age-child_age)*rate` for every incoming edge. Supply the resulting array through `crpx_likelihood_options.edge_values` and keep the time lengths on the tree. The root stem has no substitution length. Arrays use node IDs, and the conversion supports multifurcations, unary nodes and dated tips. Zero durations give zero substitution lengths. Choose rates in the same time unit as the ages.

`crpx_clock_compute_ages_from_lengths()` reconstructs ages from time lengths and supplied leaf ages. Omit leaf ages for contemporary tips at zero. Every path to the tips must imply a consistent age for an internal node, within the supplied tolerance. Supply a traversal workspace once and reuse it. The function resets its borrowed tree identity after each call, allowing the input tree to be freed safely.

```c
#include <curupixa/phylogenetics.h>

crpx_status strict_lengths (const crpx_tree *tree, const double *ages, double *lengths)
{
  /* Ages are in years. The strict rate is 0.002 substitutions per site per year.
     Allocate separate arrays, each with crpx_tree_node_count(tree) entries. */
  return crpx_clock_compute_lengths_from_ages (tree, ages, NULL, 0.002, lengths, crpx_tree_node_count (tree));
}
```

A branch lasting three years gives 0.006 expected substitutions per site. For variable rates pass the absolute rate array in place of `NULL`. The conversion writes zero at the root and leaves the original time tree available for evaluating the prior. Time and rate are confounded in their product. Changing the time unit requires adjusting rate and prior parameters.

## Numerical SMC primitives

In sequential Monte Carlo (SMC), each particle represents one candidate state, for example a tree with model parameters. An importance weight measures its contribution to the current approximation. `crpx_particle_normalise_log_weights()` converts log weights to probabilities $w_i$ and returns the logarithm of the sum of the original weights and the effective sample size (ESS), $1/\sum_i w_i^2$. With $N$ equally weighted particles this is $N$. Pass `-INFINITY` for a particle with zero weight. If every entry is `-INFINITY` the sum of the weights is zero and the call returns `CRPX_ERROR_NOT_FOUND`. A log weight of zero represents a weight of one.

When introducing the likelihood gradually, raise it to a power $\beta$ increasing to one. Given normalised weights and finite log likelihoods $\ell_i$, `crpx_particle_choose_next_temperature()` uses bisection to choose the largest next power $\beta+\delta\le1$ whose conditional ESS is at least `fraction` times $N$. Supply a fraction strictly between zero and one. The criterion measures the effect of the next increment with the current weights held fixed.

$$
\mathrm{CESS}(\delta)=N\frac{(\sum_i w_i e^{\delta\ell_i})^2}{\sum_i w_i e^{2\delta\ell_i}}.
$$

If 64 bisection steps yield no positive increment satisfying the bound, the call returns `CRPX_ERROR_CONVERGENCE`. Choose the resampling threshold separately in the calling program.

`crpx_particle_resample_indices()` returns ancestor indices for the previous population. Systematic resampling uses one uniform draw for the whole population. Stratified resampling uses a separate draw for each offspring. Use these indices to copy states into a separate particle array. Supply the output buffers and a checked `crpx_uniform_function` callback.

The [phyloSMC program](https://github.com/leomrtns/phyloSMC) combines these operations for annealed and online inference. [Tip insertion](moves.md#constructing-trees-and-resolving-constraints) describes the additional proposal terms.

## References

- [Gernhard (2008)](https://doi.org/10.1016/j.jtbi.2008.04.005). Conditioning reconstructed birth–death trees.
- [Kingman (1982)](https://doi.org/10.1016/0304-4149(82)90011-4). Pairwise coalescent waiting times.
- [Drummond et al. (2006)](https://doi.org/10.1371/journal.pbio.0040088). Independent relaxed clocks.
- [Thorne et al. (1998)](https://doi.org/10.1093/oxfordjournals.molbev.a025892). Rate autocorrelation in molecular dating. Curupixá uses the midpoint convention above.
- [Del Moral, Doucet and Jasra (2006)](https://doi.org/10.1111/j.1467-9868.2006.00553.x) describe sequential Monte Carlo samplers.
