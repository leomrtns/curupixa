# inference.h — inference and tree distributions
Fitted tree distributions, sampling, priors, clocks and optimisation. This component includes `gene_species.h`. Include `<curupixa/inference.h>` and link `curupixa::inference`. [Read the actual public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h). These guides document API use and methods alongside the linked headers, which provide declarations and detailed argument contracts.

| Public headers | Explanation |
| --- | --- |
| [treespace_sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h) | [Empirical and generative draws](#fitted-treespace-distributions) |
| [tree_prior.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_prior.h) | [Biological priors and their densities](#tree-priors) |
| [molecular_clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/molecular_clock.h) | [Rate models](#molecular-clocks) |
| [amalgamation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/amalgamation.h) | [Direct conditional-clade interface](#empirical-amalgamation) |
| [tree_search.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_search.h) | [Objective-driven NNI search](#independent-optimisation-and-acceptance) |
| [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | [Metropolis acceptance and conditional history probabilities](#conditional-dtl-history-probabilities) |

## Fitted treespace distributions
The declarations below belong to one common-taxon treespace. Include `<curupixa/phylogenetics.h>` for summaries, representative sets and shared-root preparation, or `<curupixa/inference.h>` when sampling a fitted distribution. Each umbrella includes its public prerequisites. Every input tree must contain the same uniquely named tips; the collection's explicit logical-rootedness flag determines whether relationships are rooted clades or unrooted splits. See [rootedness and migration](phylogenetics.md#logical-rootedness-and-downstream-migration) before adapting older callers.
### `treespace_sampling.h`
[Public functions and declarations](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h). `crpx_treespace_distribution_new()` prepares an immutable distribution snapshot. Multiplicity is multiplied by optional linear or log likelihood factors, and log factors allow a common scale to be removed before normalisation. Negative infinity denotes zero mass in log mode. Every worker supplies its own random callback state and receives its own output tree. A failed draw may consume random numbers.

| Sampling mode | Construction and probability contract |
| --- | --- |
| `CRPX_TREESPACE_SAMPLE_EMPIRICAL` | Draw an original tree according to entry mass. Exact topology probability sums the mass of duplicate entries. Sampled branch lengths are retained. |
| `CRPX_TREESPACE_SAMPLE_CCP` | Draw conditional child divisions, allowing new combinations absent from the input. Requires binary input divisions. The matching evaluator returns exact topology probability under this fitted model. |
| `CRPX_TREESPACE_SAMPLE_SPLITS` | Sample a support-weighted ordering of relationships and greedily retain compatible ones. Can return multifurcations. No exact topology-density evaluator is claimed. |
| `CRPX_TREESPACE_SAMPLE_QUARTETS` | Sample observed quartet resolutions and use them to bias the compatible-feature ordering. Enumeration has an explicit cost limit. It is a stochastic greedy heuristic and can return multifurcations. |

Unrooted CCP uses the same fixed alphabetical reference tip throughout fitting, sampling and evaluation. Its output remains logically unrooted. This defines a reference-tip conditional distribution; it does not marginalise over arbitrary biological root positions. Unsupported clades or divisions receive probability zero. A possible new tree is assembled from supported parts, not from arbitrary novel clades. The parent-conditioned factorisation follows [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054); no reconciliation model is needed for this component.

The split and quartet heuristics preserve all taxa and invent no branch lengths, but their construction-order probabilities do not immediately give a normalised probability for each resulting topology. Requesting a log probability for those modes returns `CRPX_ERROR_UNSUPPORTED`; pass a null probability output for heuristic draws. They must not be used as though they supplied an exact independent Metropolis–Hastings proposal density. Empirical and CCP modes provide matching evaluators for callers that need such densities, subject to any separately required branch or parameter proposal factors.

A stationary MCMC target requires correct forward and reverse proposal probabilities. Fitting or adapting a treespace model during a chain also requires an explicit adaptation policy; the sampling API alone does not establish stationarity. Independent empirical sampling, fitted-distribution sampling and posterior inference are distinct statistical operations.
### Further work
These methods assume one common taxon set and one treespace. Supertrees across several treespaces, weighted medoid acceleration, polynomial multifurcating agreement methods and stronger or certified quartet reconstruction searches remain in [the future-work register](developer.md#development-roadmap). Public contracts state where this implementation returns an observed candidate, an optimum in a restricted graph, or a bounded-search result.

## Tree priors
General construction and draws live in `sampling.h` in `curupixa_phylogenetics`. Biological priors live in `tree_prior.h` in `curupixa_inference`. Conditional-clade distributions remain in `amalgamation.h` in inference. No sampling function starts threads or chooses a random seed.
### Biological priors
Initialise a `crpx_tree_prior` with its kind and relevant parameters, then call `crpx_tree_prior_sample()` or `crpx_tree_prior_log_density()`. All four kinds return rooted binary trees with contemporary tips. Labels are copied; omitting labels generates numeric names.
| Prior kind | Conditioning and parameters |
| --- | --- |
| `CRPX_TREE_PRIOR_UNIFORM` | Uniform labelled rooted binary topologies (PDA); no branch lengths. |
| `CRPX_TREE_PRIOR_YULE` | Tip count and fixed origin age, positive birth rate, complete extant sampling. |
| `CRPX_TREE_PRIOR_BIRTH_DEATH` | The same conditioning, with nonnegative death rate; critical and subcritical cases are supported. |
| `CRPX_TREE_PRIOR_COALESCENT` | Kingman coalescent with constant pairwise waiting-time scale, for example 2Ne in diploid generations. |

Yule and birth–death return the reconstructed extant tree, excluding extinct lineages and the stem from origin to crown. Their branching ages are sampled conditional on being younger than `origin_age`; this is not a prior conditioned on a fixed crown age. The coalescent chooses a pair uniformly at each merger and draws exponential waits at rate `choose(k,2)/coalescent_scale`. There are no serially sampled tips, changing population sizes, incomplete sampling or fossil lineages in this interface. See [Gernhard (2008)](https://doi.org/10.1016/j.jtbi.2008.04.005) and [Kingman (1982)](https://doi.org/10.1016/0304-4149(82)90011-4). The evaluator returns a density for labelled non-plane trees with respect to ordered branching ages. Child order has no probability factor. Dated inputs must have positive edges and contemporary tips; changing the time unit changes the density. Uniform topology probabilities ignore lengths. No function estimates rates, origin ages or population sizes.
### Conditioning on a specified root split
`crpx_tree_prior_sample_split()` accepts one boolean group assignment per input tip and samples conditional on that root division. Both groups must be nonempty. PDA uses independent uniform resolutions within each group. Dated coalescent/Yule/birth–death priors retain their branching-time distribution and sample compatible ranked histories directly. At each step before the final merger, the probability of choosing the first side is its remaining within-side merger count divided by the total remaining within-side merger count. This avoids rejection sampling for rare splits.

`crpx_tree_prior_split_log_probability()` supplies the normalising probability of one particular unordered split with the given group sizes. Divide the ordinary tree-prior density by this probability for compatible trees, and assign zero probability to incompatible trees. The two functions use the same labelled, non-plane topology convention as the existing prior interface.

## Molecular clocks
Molecular clocks supply substitution lengths to the existing likelihood evaluator. They add no fields to a tree and require no allocation until requested. `clock.h` and `particle_weights.h` belong to general phylogenetics; the probability models in `molecular_clock.h` belong to inference. The downstream [phyloSMC program](https://github.com/leomrtns/phyloSMC) combines these primitives into annealed and online inference.
### Rate models
Initialise a `crpx_clock_model` with its kind, arithmetic mean rate and relevant dispersion, then call `crpx_clock_sample()` or `crpx_clock_log_density()`. Both functions use the same conditional distributions. The root array entry equals the supplied mean rate and has no density factor. They borrow no arrays or input pointers after returning; separate concurrent evaluations need separate mutable workspaces and random streams.
| Kind | Definition |
| --- | --- |
| `CRPX_CLOCK_STRICT` | Every branch rate equals the supplied mean. Sampling is deterministic; scoring returns zero on this point mass and minus infinity elsewhere. |
| `CRPX_CLOCK_LOGNORMAL` | Independent lognormal branch rates with supplied arithmetic mean m and log standard deviation s: log rate has mean `log(m)-s²/2`. |
| `CRPX_CLOCK_EXPONENTIAL` | Independent exponential branch rates with mean m. Dispersion is unused. |
| `CRPX_CLOCK_AUTOCORRELATED` | Conditional lognormal rates between branch midpoints, with conditional arithmetic mean equal to the parent's rate. |

For the autocorrelated model, conditional log variance is `dispersion²*(child_duration+parent_duration)/2`. Root children use the fixed mean rate at the root and half their own duration. Thus dispersion has inverse square-root time units; independent lognormal dispersion is dimensionless. Zero-time conditional transitions are point masses. Positive dispersion is required for both lognormal kinds; use the strict kind for a deterministic rate. The model uses constant rates along branches when calculating sequence lengths. It does not integrate a continuous geometric Brownian trajectory within a branch. See [Drummond et al. (2006)](https://doi.org/10.1371/journal.pbio.0040088) for independent relaxed clocks and [Thorne et al. (1998)](https://doi.org/10.1093/oxfordjournals.molbev.a025892) for autocorrelation in molecular dating; the header specifies the midpoint convention used here.

The returned log density is with respect to branch rates, conditional on dates and model parameters. It excludes the age prior, calibrations, hyperparameter priors and any Jacobian introduced by a downstream parameter transformation. In particular, proposing a rate in log coordinates still requires the appropriate proposal-density ratio. Tree-prior sampling and density evaluation remain in `tree_prior.h`.

## Empirical amalgamation
The [summary interface](phylogenetics.md#tree_summaryh) describes point estimators; the [distribution interface](#fitted-treespace-distributions) describes sampling modes. The direct `amalgamation.h` interface below requires explicitly rooted inputs; `treespace_sampling.h` also provides an unrooted reference-tip conditional model.

`crpx_amalgamation_new()` constructs an empirical conditional-clade distribution from weighted rooted binary sample trees. Every sample contains the same uniquely identified gene copies; explicit tip arrays provide correspondence, independently of labels or species membership. It records counts for each observed clade and each of its binary splits. Split probabilities are split counts divided by parent-clade counts. Immutable models can be shared among workers.

`crpx_amalgamation_log_probability()` multiplies those conditional split probabilities in log space. An absent clade or split has probability zero. `crpx_amalgamation_sample()` samples the same conditional splits to assemble a new tree, potentially combining splits in a way absent from the original sample. A caller-owned uniform callback supplies randomness. Generated tips receive caller-supplied unique labels; branch lengths are absent. A gene-copy-to-species map remains separate, so paralogs need no special change to this distribution.

The empirical conditional-clade construction follows the amalgamation principle described by [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054). It does not reproduce every part of the ALE software. Clade lookup uses open-addressed hashing with full-mask collision checks and geometrically grown storage. The expected mask lookup work is proportional to nodes times mask words; observed division lists and validation add their own costs. `crpx_amalgamation_new_weighted()` accepts finite non-negative real weights, and public queries expose fitted clade masks, weights and conditional divisions. Evaluator workspaces retain mask capacity, but validation/traversal still perform preparation; each sample allocates its output tree and construction scratch.
## Independent optimisation and acceptance
`crpx_tree_search_nni()` minimises a finite caller-supplied objective by steepest descent; logical rootedness selects rooted or unrooted binary NNI neighbours. It clones the starting tree once; stable tip IDs preserve explicit maps. The callback can evaluate ordinary likelihood, reconciliation costs, a sum of per-locus quartet scores or another objective, using its own parameters and reusable state. The callback must be deterministic for fixed parameters and refresh any topology-dependent snapshots. The final callback evaluates the returned topology so numerical caches describe that result.

`crpx_tree_search_unrooted_nni()` adds the exchanges across the unrooted edge represented by the artificial root's two child edges. This matters for quartet and unrooted RF objectives: rooted moves adjacent to that root otherwise only relocate it. The same implementation performs both searches. The explicit unrooted entry point accepts a degree-two or degree-three storage root. For degree three it inserts a computational degree-two root in its copy while preserving existing tip IDs. Explicitly rooted input emits a warning and the returned copy is unrooted.

The search stops at a strict local optimum or a caller-selected move limit. Its result distinguishes those outcomes. Branch lengths remain attached to node IDs during swaps; their optimisation is the caller's responsibility. NNI search does not guarantee a global optimum and does not implement the ASTRAL dynamic programme. `crpx_metropolis_accept()` separately evaluates the acceptance decision from supplied log-target change, proposal ratio and log-uniform variate; it owns neither a chain nor an RNG.

## Conditional DTL history probabilities
In the inference library, `crpx_dtl_minimum_cost_history_log_probability()` returns the minimum cost, log partition and conditional log probability of one selected minimum-cost history:
$$
\log P(h_*\mid G,S,C)=-C(h_*)-\log Z.
$$
This is normalised over reconciliations of the supplied trees, not over possible gene-tree topologies. Equal-cost histories retain separate probabilities. The function calls the explicit fixed-root log-partition calculation, then the recommended reconciliation kernel, reusing workspace capacity and leaving minimum-cost mappings available. The same mutable workspace must not be shared across simultaneous evaluations.
