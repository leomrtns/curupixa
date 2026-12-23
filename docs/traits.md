# Ancestral states and comparative methods

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

For ancestral state reconstruction (ASR) start with discrete states or a Brownian fit. For phylogenetic comparative methods (PCM) choose contrasts, regression or association. The [complete C/C++ example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) composes prepared likelihood, marginal ASR, parsimony, Brownian fitting and PIC using only public headers.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Marginal probabilities](#discrete-ancestral-reconstruction) | [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h) | `crpx_likelihood_reconstruct()` |
| [Joint states and histories](#discrete-ancestral-states-and-histories) | [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h), [stochastic_mapping.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/stochastic_mapping.h) | `crpx_likelihood_joint_states()`, `crpx_substitution_bridge_sample()` |
| [Optimal parsimony states](#parsimony-reconstruction) | [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h) | `crpx_parsimony_reconstruct()` |
| [Brownian fit and PIC](#continuous-traits) | [continuous_traits.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/continuous_traits.h) | `crpx_brownian_fit()`, `crpx_pic_calculate()` |
| [PGLS, OU and prediction](#continuous-traits-and-regression) | [phylogenetic_regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetic_regression.h), [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) | `crpx_phylogenetic_covariance()`, `crpx_gaussian_regression()` |
| [Binary association](#bacterial-trait-association) | [trait_association.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/trait_association.h) | `crpx_trait_contrasting_pairs()`, `crpx_trait_d_statistic()` |

## Discrete ancestral reconstruction

Include `reconstruction.h` for full-data marginal likelihood reconstructions and optimal parsimony reconstructions. These functions move the upward/outside contributions and ambiguity-set calculations from branchtraits into curupixa. Score-only callers continue using `likelihood.h` or `character_analysis.h`; their calls allocate no reconstruction arrays or run upward/traceback passes.

### Ownership and basic use

Construct a `crpx_reconstruction_workspace` for each concurrent worker. Construction allocates only a small control object. Each call returns an independently owned opaque result, with its own destructor. The result remains valid after another call, after destroying the workspace, or after destroying the input tree/data/model. Result node indices refer to the input tree at the time of calculation; labels are not copied into results. Rebuild a result after changing topology, observations or model parameters.

Workspaces retain capacities but no borrowed tree/data/model identities between calls. `crpx_reconstruction_workspace_clear()` releases all retained buffers and nested workspaces without invalidating owned results; the next call allocates lazily again. All immutable inputs may be shared read-only by workers using separate mutable workspaces. Calls set their output pointer to `NULL` on failure, and leave previously returned results intact. As with other curupixa functions, the caller synchronises mutations and destruction of shared inputs.

```c
#include <curupixa/phylogenetics.h>

crpx_status root_probability (const crpx_tree *tree, const crpx_character_data *data,
                              const crpx_substitution_model *model, double *out)
{
  /* Report state 0 at the biological root, conditional on all tips, for pattern 0. */
  crpx_status status = crpx_tree_require_rooted (tree);
  crpx_reconstruction_workspace *worker = NULL;
  crpx_likelihood_reconstruction *result = NULL;
  if (status == CRPX_OK) status = crpx_reconstruction_workspace_new (&worker);
  if (status == CRPX_OK)
    status = crpx_likelihood_reconstruct (tree, data, model, NULL, worker, &result);
  if (status == CRPX_OK) {
    const double *p = crpx_likelihood_reconstruction_probabilities (result, crpx_tree_root (tree), 0);
    if (p) *out = p[0];  /* Copy the scalar before releasing its owner. */
    else status = CRPX_ERROR_OUT_OF_RANGE;
  }
  crpx_likelihood_reconstruction_free (result);
  crpx_reconstruction_workspace_free (worker);
  return status;
}
```

The [character-analysis guide](characters.md#likelihood-and-parsimony) describes constructing immutable data/models and choosing branch options. Sites refer to compact patterns through `crpx_character_data_site_patterns()`. Reconstruction results use pattern indices, avoiding repeated ancestral vectors for identical columns.

### Marginal likelihood ASR

`crpx_likelihood_reconstruct()` returns $P(X_v=s\mid\text{all tip observations})$ for every node, state and pattern. It combines downward subtree likelihoods with an upward message containing the root prior and observations outside that subtree. Downward partials alone provide a different conditional quantity at non-root nodes. The supplied root distribution, finite-state model, ambiguity weights, fixed versus sitewise-exponential edges and artificial binary-root collapse have exactly the same interpretation as `crpx_likelihood_evaluate()`. Root stems remain excluded. The function ignores the retention flag because reconstruction requires downward partials.

Poisson/F81 and HKY models are reversible. Their upward transition uses detailed balance, preserving linear work per state for Poisson/F81. HKY uses its four-state analytic log kernel. Supplied four-state generators may be non-reversible; their upward pass applies the transition transpose directly. Pruning and reconstruction share private transition-kernel code: adding a backend or improving its numerical implementation requires no corresponding downstream implementation of an upward transition. The public contract specifies probabilities and conditioning rather than exposing traversal order or numerical buffer layout.

Messages remain in log space, and sibling exclusion counts impossible contributions explicitly rather than subtracting negative infinity. Zero-length edges, unary nodes and arbitrary polytomies are supported. An impossible pattern has no conditional distribution, so reconstruction returns `INVALID_ARGUMENT`, including for a zero-weight pattern. Scoring alone continues to allow impossible data with log likelihood `-INFINITY`. Marginal vectors do not identify a single joint maximum-posterior history; choosing each node's most probable state independently need not maximise a joint probability. For a coherent joint assignment, conditional ancestral draws and branch histories, see [the additional reconstruction interfaces](#discrete-ancestral-states-and-histories).

The result score equals the likelihood scorer's weighted log likelihood. Pattern weights affect that score; they do not change a pattern's conditional node probabilities. Full output and retained likelihood partials require $O(PVK)$ memory, with $O(VK)$ extra worker scratch for $P$ patterns, $V$ nodes and $K$ states. Poisson/F81 passes use $O(PVK)$ time; no dense arbitrary-state transition matrices are allocated. A single-state model and alphabets above 64 states are supported.

### Parsimony reconstruction

`crpx_parsimony_reconstruct()` computes the hard-polytomy Sankoff objective. Select `CRPX_PARSIMONY_UNORDERED` for unit change costs, `CRPX_PARSIMONY_ORDERED` for $|i-j|$, or `CRPX_PARSIMONY_CUSTOM` with an explicit row-major directed cost matrix. The first two use linear min-plus transforms, so ordered reconstruction needs no dense $K\times K$ matrix. Custom finite nonnegative costs require zero diagonal, allow asymmetry, and make rooting relevant. Branch lengths have no role in this objective. Positive observation entries identify allowed states; their magnitudes do not change parsimony costs.

The result provides two different forms of reconstruction:
- `crpx_parsimony_reconstruction_assignment()` gives one jointly coherent optimal assignment, choosing the smallest state on exact local ties. Its selected edge costs sum to the reported pattern score.
- `crpx_parsimony_reconstruction_optimal_states()` gives, for each node, every state that occurs in some globally optimal assignment for that pattern. This uses downward plus outside costs. Choosing each node independently from these sets need not produce a jointly optimal assignment.

Each pattern minimises its own unweighted objective, even when its weight is zero; weights affect the total score only. Globally admissible here refers to that full-tree pattern objective, rather than the local subtree objective. Integer unit/ordered scores are exact up to the checked $2^{53}$ weighted-total limit. With fractional custom costs, accumulation and sibling subtraction can introduce floating-point round-off. The explicit relative tolerance controls only the ambiguity-set comparison:
$$

|c_s-c_{\min}|\leq\epsilon\max(1,|c_s|,|c_{\min}|).

$$
Choose zero for exact representable integer costs, or a small tolerance appropriate to the number and scale of fractional operations. A larger tolerance can deliberately admit near-optimal states; it does not alter the optimum or coherent traceback. Output storage costs $O(PVK)$ for admissibility bytes and $O(PV)$ for the selected states, plus $O(VK)$ worker scratch. Ordered/unordered time costs $O(PVK)$; arbitrary directed costs require $O(PEK^2)$ for $E$ edges.

### Validation and downstream stability

The reconstruction tests enumerate complete state assignments on tiny trees independently of pruning/messages. They compare every node probability for Poisson, F81 and HKY under fixed and sitewise-exponential branches, including collapsed roots, unary nodes, polytomies, unknown/weighted observations and zero edges. They separately enumerate every optimum under unordered, ordered and directed parsimony, checking all admissible states and the cost of the coherent assignment. Additional cases cover subnormal edges, impossible data, independent result lifetime, single-state models and 70-state characters.

### Discrete ancestral states and histories

Supply a logically rooted tree for joint reconstruction. `crpx_joint_reconstruction_free()` releases the assignments. For conditional histories create a `crpx_mapping_workspace` with `crpx_mapping_workspace_new()`, release each output with `crpx_branch_history_free()` and release worker storage with `crpx_mapping_workspace_free()`.

`crpx_likelihood_joint_states()` returns one state per node and pattern. Set `sample=false` for a joint maximum-probability assignment, or `true` for a conditional draw given the observations. A sampled assignment uses the same observation weights and root distribution as the likelihood. Pattern weights describe repeated observations of that pattern; the result contains one assignment per distinct pattern, so call again for independent histories of repeated sites.

For stochastic histories, first sample ancestral endpoints, then call `crpx_substitution_bridge_sample()` for each branch and pattern. It returns real change times and visited states, omitting virtual self transitions. With likelihood overrides or a collapsed root, use the effective branch parameters from that likelihood rather than the original stored lengths. Uniformisation truncation has an explicit conditional error bound. Choose a tolerance and a virtual-event limit; insufficient capacity or numerical accuracy returns `CRPX_ERROR_CONVERGENCE`, without a history. Rare endpoints can require a larger limit or looser tolerance. This routine conditions on a fixed length; it does not sample a branch length integrated out by another likelihood calculation. See [Hobolth and Stone (2009)](https://doi.org/10.1214/09-AOAS247).

### Shared calculations

Likelihood marginal reconstruction in `reconstruction.h` uses the evaluator in `likelihood.h`, including its prepared transition kernels and downward partials. Joint maximum-probability reconstruction uses the same traversal with maximisation in place of summation. Conditional ancestral sampling uses the summed partials and samples states from the root towards the tips. It therefore returns one coherent assignment; independently sampling each marginal would give a different distribution.

Parsimony scoring in `character_analysis.h`, reconstruction in `reconstruction.h` and the integer scoring interface in `parsimony.h` share the private state-cost transformations in `parsimony_internal.h`. Unit costs and ordered costs have linear state transforms; custom costs retain the quadratic transform. The integer interface preserves its exact integer arithmetic. Brownian fitting and binary-trait dispersion share the Gaussian message calculation in `gaussian_internal.h`.

Create a mutable workspace once for repeated evaluations. Its temporary arrays grow when necessary and are reused. Returned reconstruction, history and regression objects own their result arrays; release them with their matching destructor. Each concurrent calculation needs its own mutable workspace.

## Continuous traits

`continuous_traits.h` adapts the compact Gaussian-pruning and independent-contrast core from branchtraits into a general curupixa module. It adds no node fields, external dependencies or dense tip-covariance matrix. Each call uses linear work/storage, and its opaque result owns all returned arrays independently of the tree. The application can release its tree after the call. Concurrent calls can read the same immutable tree; mutation and destruction remain caller-synchronised.

### Explicit observations and edge requirements

Pass parallel arrays `tip_nodes[i]` and `values[i]`, with one finite observation for every tip. Node IDs identify the mapping, so names, duplicate names and internal labels are irrelevant. The functions validate count, uniqueness and tip identity. Missing/nonfinite observations are rejected. Each non-root edge must have a finite, strictly positive length; root stem values are ignored. Zero or negative lengths return an error because the current contrast/Gaussian recursions require positive evolutionary variances.

```c
#include <curupixa/phylogenetics.h>

crpx_status ancestral_means (const crpx_tree *tree, const crpx_node_id *tips,
                             const double *values, size_t n, crpx_brownian_result **out)
{
  crpx_brownian_options options;
  crpx_brownian_options_init (&options);
  /* Order values by tips. Request the outside pass to recover internal states. */
  options.reconstruct = true;
  return crpx_brownian_fit (tree, tips, values, n, &options, out);
}
```

Read the node-indexed means with `crpx_brownian_result_means(result, &count)` and variances with `crpx_brownian_result_variances(result, &count)`. The result owns the array until `crpx_brownian_result_free()`.

### Brownian likelihood and reconstruction

`crpx_brownian_fit()` estimates the root mean and diffusion variance by maximum likelihood, with variance estimate $\hat\sigma^2=\mathrm{SSE}/n$ for $n$ tips. This is the Gaussian tip density at fitted parameters. The diffusion parameter has trait-squared per branch-length units. Constant data have a boundary estimate with no finite optimum density and return `CRPX_ERROR_INVALID_ARGUMENT`.

Read the fitted parameters with `crpx_brownian_result_root_mean()` and `crpx_brownian_result_sigma2()`. `crpx_brownian_result_log_likelihood()` gives the maximised log likelihood. The default fit performs a single pass. In this mode ancestral array queries return `NULL` and count zero.

Set `crpx_brownian_options.reconstruct=true` to obtain node marginals conditional on all tip observations. The calculation integrates the root state under a flat prior and conditions on the fitted diffusion variance and supplied tree. The marginal variances have trait-squared units. Tip means equal the observations and tip variances are zero. Gaussian prefix and suffix products exclude each child's contribution in constant work per edge, avoiding subtraction of almost equal precisions. The method handles polytomies and unary vertices.

### Independent contrasts

`crpx_pic_calculate()` calculates standardised phylogenetically independent contrasts on a strictly bifurcating rooted tree. Nonbinary trees return `CRPX_ERROR_UNSUPPORTED`. Constant data are valid and produce zero contrasts. Each contrast uses first-child minus second-child sign, divided by the square root of their adjusted branch-length sum. Signs can therefore change when child order changes; squared contrasts and their interpretation remain unchanged. Output arrays give the internal node, standardised contrast and pre-standardisation variance in postorder. Non-ultrametric trees are supported.

Use `crpx_pic_result_count()` as the length of the parallel arrays returned by `crpx_pic_result_nodes()`, `crpx_pic_result_contrasts()` and `crpx_pic_result_variances()`. These arrays belong to the result. Release them together with `crpx_pic_result_free()`.

### Validation

Tests independently construct the dense Brownian tip covariance on small trees to verify ML means, rates and likelihoods. A separate conditional Gaussian precision matrix verifies every ancestral mean and variance. Binary examples also compare the sum of squared contrasts with the independent covariance-based residual sum of squares. Tests cover unary vertices, polytomies, unequal tip depths, negative root stems, exact contrast examples, score-only allocation policy, invalid mappings, missing data, zero/missing lengths and result ownership after tree destruction.

### Continuous traits and regression

For phylogenetic generalised least squares (PGLS), initialise `crpx_trait_covariance_options` with `crpx_trait_covariance_options_init()` and call `crpx_phylogenetic_covariance()`. Pass distinct tips in response order. You may omit tips with missing observations. Edge lengths must be finite and non-negative. Both models ignore the root stem.

- Brownian motion requires logical rootedness. The covariance $C_{ij}$ equals the distance from the root to the most recent common ancestor of $i$ and $j$.
- Stationary Ornstein–Uhlenbeck (OU) covariance depends on the path length $d(i,j)$ and accepts either tree interpretation. Set `kind=CRPX_TRAIT_OU_STATIONARY` and $\alpha>0$ to obtain $C_{ij}=\exp(-\alpha d(i,j))/(2\alpha)$.

Pagel's $\lambda$ scales off-diagonal entries. Optional tip error variances add to the diagonal in units relative to the fitted diffusion variance. The default is Brownian motion with $\lambda=1$ and zero error.

Prepare the covariance factor once, then use `crpx_gaussian_regression()` for responses or design matrices. Supply an intercept column when wanted. The function fits coefficients, residual variance and their covariance by whitening and Householder QR. Choose ML or REML explicitly. A rank-deficient design is rejected; an exact zero-residual fit has variance zero and an infinite boundary log likelihood. This is a dense calculation: factoring the covariance costs O(n³), and a factor stores O(n²) numbers. The specialised Brownian messages remain preferable when their narrower model is sufficient.

`crpx_phylogenetic_prediction()` prepares conditional ancestral means and marginal variances using the same covariance constructor, then `crpx_gaussian_predict()` evaluates responses with supplied mean vectors without allocation. Brownian prediction here conditions on a fixed root mean; it therefore has different assumptions from the flat-root Brownian fitter. Supply covariance and means at the intended diffusion scale; this predictor does not estimate them.

`crpx_logistic_mixed_fit()` fits a binary response with a supplied Gaussian random-effect covariance, using penalised quasi-likelihood (PQL). A phylogenetic covariance gives a phylogenetic logistic regression. Its covariance scale is supplied rather than estimated. The working regressions call the general Gaussian fitter. Following [Breslow and Clayton (1993)](https://doi.org/10.2307/2290687), PQL is an approximation, and the reported penalised log likelihood is not an integrated marginal likelihood. Non-convergence or separation returns an error. Parameter optimisation and significance testing remain separate operations.

Stationary OU covariance uses dimensionless sums $\alpha\,d(i,j)$ along actual paths and evaluates $\exp[-\log(2)-\log(\alpha)-\alpha\,d(i,j)]$. Zero distances use the directly computed variance $0.5/\alpha$. Scaling each edge before summation avoids raw-distance overflow when alpha is small; saturating an unrepresentably large dimensionless sum is safe because its covariance is already numerically zero. Combining variance and decay in log space preserves covariances that would disappear if `exp(-distance)` underflowed first. OU covariance and prediction remain available on unrooted trees, with root stems ignored; Brownian covariance retains its explicit biological-root requirement and root-to-MRCA interpretation.

### Bacterial trait association

`crpx_trait_contrasting_pairs()` finds the maximum number of edge-disjoint tip pairs differing in both binary traits. It reports the minimum and maximum number supporting association among all maximum pairings, as used in [Scoary](https://doi.org/10.1186/s13059-016-1108-8). The exact dynamic programme takes O(nodes) time for either logical interpretation. Each internal node, including the storage root, must have two children. The objective ignores lengths. Supply every leaf. `UINT8_MAX` explicitly excludes an observation. No association model is imposed on the result, and p-values or corrections for multiple testing are separate calculations.

`crpx_trait_binary_dispersion()` computes the raw sum of changes with inverse adjusted-branch-length nodal means, following the `caper::phylo.d` convention. It requires a logically rooted binary tree, complete binary observations and strictly positive lengths. `crpx_trait_d_statistic()` scales this score with supplied Brownian-threshold and randomly shuffled reference means to obtain [Fritz and Purvis D](https://doi.org/10.1111/j.1523-1739.2010.01455.x). Those reference means are necessary to define D; permutations are not hidden inside the function. Your program can reuse the workspace while shuffling tip values and simulating Brownian-threshold traits, and can reuse the reference means for the same tree and prevalence.

For the two association scores, pairing uses undirected paths while dispersion accumulates changes through directed mergers. Stochastic mapping takes two explicitly ordered endpoint states for a single branch.

### References

- [Felsenstein (1985)](https://doi.org/10.1086/284325). Independent contrasts.
- Hansen and Martins (1996), *Evolution* 50, 1404–1417. Stationary Ornstein–Uhlenbeck covariance.
- [Comparative methods bibliography](references.md#comparative-methods-and-sampling-additions). Binary traits, mixed models and conditioned histories.
