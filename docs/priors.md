# Tree priors, dates and molecular clocks

[Inference](inference.md) · Include `<curupixa/inference.h>` and link `curupixa::inference`.

A tree prior describes topology and possibly branching times. A molecular clock describes substitution rates conditional on times. For time conversion and particle weights alone, include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Topology and time priors](#tree-priors) | [tree_prior.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) | `crpx_tree_prior_sample()`, `crpx_tree_prior_log_density()` |
| [Resolve a constraint tree](#constraint-resolutions) | [tree_prior.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) | `crpx_tree_resolution_sample()`, `crpx_tree_resolution_log_density()` |
| [Draw or score rates](#molecular-clocks) | [molecular_clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/molecular_clock.h) | `crpx_clock_sample()`, `crpx_clock_log_density()` |
| [Convert ages and rates](#dates-rates-and-likelihood) | [clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/clock.h) | `crpx_tree_ages()`, `crpx_clock_lengths()` |
| [Particle weights and resampling](#numerical-smc-primitives) | [particle_weights.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/particle_weights.h) | `crpx_particle_normalise()`, `crpx_particle_temperature()`, `crpx_particle_resample()` |

## Tree priors

Initialise a `crpx_tree_prior` with its kind and relevant parameters, then call `crpx_tree_prior_sample()` or `crpx_tree_prior_log_density()`. All four kinds return rooted binary trees with contemporary tips. Labels are copied; omitting labels generates numeric names.

| Prior kind | Conditioning and parameters |
| --- | --- |
| `CRPX_TREE_PRIOR_UNIFORM` | Uniform labelled rooted binary topologies (PDA); no branch lengths. |
| `CRPX_TREE_PRIOR_YULE` | Tip count and fixed origin age, positive birth rate, complete extant sampling. |
| `CRPX_TREE_PRIOR_BIRTH_DEATH` | The same conditioning, with nonnegative death rate; critical and subcritical cases are supported. |
| `CRPX_TREE_PRIOR_COALESCENT` | Kingman coalescent with constant pairwise waiting-time scale, for example 2Ne in diploid generations. |

Yule and birth–death return the reconstructed extant tree, excluding extinct lineages and the stem from origin to crown. Branching ages, including the crown age, are sampled conditional on being younger than `origin_age`.

 The coalescent chooses a pair uniformly at each merger and draws exponential waits at rate `choose(k,2)/coalescent_scale`.

The density is for labelled, non-plane trees with respect to ordered branching ages. Each unordered pair of children contributes once. Supply a rooted binary tree. Dated priors require positive durations and contemporary tips. Changing time units changes the density. The uniform topology prior ignores lengths.

### Conditioning on a specified root split

`crpx_tree_prior_sample_split()` accepts one boolean group assignment per input tip and samples conditional on that root division. Both groups must be nonempty. PDA uses independent uniform resolutions within each group. Dated coalescent/Yule/birth–death priors retain their branching-time distribution and sample compatible ranked histories directly. At each step before the final merger, the probability of choosing the first side is its remaining within-side merger count divided by the total remaining within-side merger count. This avoids rejection sampling for rare splits.

`crpx_tree_prior_split_log_probability()` returns $\log P(S)$ for the specified unordered split $S$. For a tree $T$ containing that root split, subtract this value from the result of `crpx_tree_prior_log_density()` to obtain $\log p(T\mid S)=\log p(T)-\log P(S)$. For an incompatible tree the conditional log density is $-\infty$.

For example, four labelled tips have 15 equally probable rooted binary topologies under the uniform prior. A specified split `AB|CD` occurs in one topology. Both log probabilities are $-\log 15$, so the conditional log probability of that topology is zero.

### Constraint resolutions

`crpx_tree_resolution_sample()` draws a binary refinement of a constraint tree. It keeps each original relationship, assigns zero length to new edges and rejects unary constraints. `crpx_tree_resolution_log_density()` needs corresponding tip arrays. An incompatible candidate has log probability minus infinity. See [resolution counts](moves.md#constructing-trees-and-resolving-constraints) for the rooted and unrooted normalisers.

## Molecular clocks

For a rooted tree, let $a_v$ be the age of node $v$, increasing into the past. A branch from parent $u$ to child $v$ has duration $a_u-a_v$. The clock model gives a distribution for its rate $r_v$ in substitutions per site per unit time. `crpx_clock_sample()` draws rates into a caller-owned array. `crpx_clock_log_density()` evaluates supplied rates conditional on the ages. Both index the branch by its child ID. Use a traversal workspace per worker. A failed draw may consume random numbers and leave a partially filled array.

### Rate models

Initialise a `crpx_clock_model` with its kind, arithmetic mean rate and relevant dispersion, then call `crpx_clock_sample()` or `crpx_clock_log_density()`. The root array entry equals the supplied mean rate and has no density factor. Callers retain ownership of all arrays and may release them after the call. Give each concurrent evaluation its own workspace and random stream.

| Kind | Definition |
| --- | --- |
| `CRPX_CLOCK_STRICT` | Every branch rate equals the supplied mean. Sampling is deterministic. The log score is zero on this point mass and minus infinity elsewhere. |
| `CRPX_CLOCK_LOGNORMAL` | For arithmetic mean $m$ and log standard deviation $s$, draw independent log rates with mean $\log(m)-s^2/2$. |
| `CRPX_CLOCK_EXPONENTIAL` | Independent exponential branch rates with mean m. Dispersion is unused. |
| `CRPX_CLOCK_AUTOCORRELATED` | Conditional lognormal rates between branch midpoints, with conditional arithmetic mean equal to the parent's rate. |

For the autocorrelated model, conditional log variance is $s^2(t_{\rm child}+t_{\rm parent})/2$ for dispersion $s$ and branch durations $t$. Root children use the fixed mean rate at the root and half their own duration. Thus dispersion has inverse square-root time units. Independent lognormal dispersion is dimensionless. Zero-time conditional transitions are point masses. Positive dispersion is required for both lognormal kinds. Use the strict kind for a deterministic rate. Each branch has a constant rate in this approximation.

The returned log density is with respect to branch rates, conditional on dates and model parameters. It excludes the age prior, calibrations, hyperparameter priors and any Jacobian introduced by a downstream parameter transformation. In particular, proposing a rate in log coordinates still requires the appropriate proposal-density ratio.

## Dates, rates and likelihood

`crpx_clock_lengths()` accepts node ages increasing into the past, plus either absolute branch rates or a single positive rate. It returns `(parent_age-child_age)*rate` for every incoming edge. Supply the resulting array through `crpx_likelihood_options.edge_values` and keep the time lengths on the tree. The root stem has no substitution length. Arrays use node IDs, and the conversion supports multifurcations, unary nodes and dated tips. Zero durations give zero substitution lengths. Choose rates in the same time unit as the ages.

`crpx_tree_ages()` reconstructs ages from time lengths and supplied leaf ages. Omit leaf ages for contemporary tips at zero. Every path to the tips must imply a consistent age for an internal node, within the supplied tolerance. Supply a traversal workspace once and reuse it. The function resets its borrowed tree identity after each call, allowing the input tree to be freed safely.

```c
#include <curupixa/phylogenetics.h>

crpx_status strict_lengths (const crpx_tree *tree, const double *ages, double *lengths)
{
  /* Ages are in years. The strict rate is 0.002 substitutions per site per year.
     Allocate separate arrays, each with crpx_tree_node_count(tree) entries. */
  return crpx_clock_lengths (tree, ages, NULL, 0.002, lengths, crpx_tree_node_count (tree));
}
```

A branch lasting three years gives 0.006 expected substitutions per site. For variable rates pass the absolute rate array in place of `NULL`. The conversion writes zero at the root and leaves the original time tree available for evaluating the prior. Time and rate are confounded in their product. Changing the time unit requires adjusting rate and prior parameters.

## Numerical SMC primitives

`crpx_particle_normalise()` converts log importance weights to ordinary probabilities, returning the log normaliser and effective sample size. It supports zero weights represented by minus infinity. An all-zero weight vector gives `CRPX_ERROR_NOT_FOUND`. `crpx_particle_temperature()` chooses a likelihood-power increment by conditional ESS using bisection, with explicit current weights and finite scores. Choose the resampling threshold in the calling program.

`crpx_particle_resample()` returns ancestor indices under systematic or stratified resampling. Use these indices to copy states into a separate particle array. Supply the output buffers and a checked `crpx_uniform_function` callback.

The [phyloSMC program](https://github.com/leomrtns/phyloSMC) combines these operations for annealed and online inference. [Tip insertion](moves.md#constructing-trees-and-resolving-constraints) describes the additional proposal terms.

## References

- [Gernhard (2008)](https://doi.org/10.1016/j.jtbi.2008.04.005). Conditioning reconstructed birth–death trees.
- [Kingman (1982)](https://doi.org/10.1016/0304-4149(82)90011-4). Pairwise coalescent waiting times.
- [Drummond et al. (2006)](https://doi.org/10.1371/journal.pbio.0040088). Independent relaxed clocks.
- [Thorne et al. (1998)](https://doi.org/10.1093/oxfordjournals.molbev.a025892). Rate autocorrelation in molecular dating. Curupixa uses the midpoint convention above.
