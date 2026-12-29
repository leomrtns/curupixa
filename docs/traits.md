# Ancestral states and comparative methods

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Use ancestral state reconstruction (ASR) to infer values at internal nodes from observations at the tips. For categorical traits, choose probabilities under a substitution model or state assignments with the lowest parsimony cost. For continuous measurements, start with Brownian motion. Phylogenetic comparative methods (PCM) account for common ancestry when comparing species. The [complete C/C++ example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) combines likelihood, reconstruction, parsimony, a Brownian fit and phylogenetically independent contrasts (PIC).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Marginal probabilities](#discrete-ancestral-reconstruction) | [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h) | `crpx_likelihood_reconstruct_marginals()` |
| [Joint states and histories](#discrete-ancestral-states-and-histories) | [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h), [stochastic_mapping.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/stochastic_mapping.h) | `crpx_likelihood_reconstruct_joint_states()`, `crpx_substitution_bridge_sample()` |
| [Optimal parsimony states](#parsimony-reconstruction) | [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h) | `crpx_parsimony_reconstruct()` |
| [Brownian fit and PIC](#continuous-traits) | [continuous_traits.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/continuous_traits.h) | `crpx_brownian_fit()`, [`crpx_brownian_evaluate_multivariate()`](#correlated-continuous-traits), `crpx_pic_calculate()` |
| [Regression and prediction](#continuous-traits-and-regression) | [phylogenetic_regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetic_regression.h), [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) | `crpx_phylogenetic_covariance_new()`, `crpx_gaussian_regression_fit()` |
| [Phylogenetic mixed models](#phylogenetic-mixed-models) | [phylogenetic_regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetic_regression.h), [regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/regression.h) | `crpx_phylogenetic_mixed_plan_new()`, `crpx_mixed_fit()` |
| [Binary association](#bacterial-trait-association) | [trait_association.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/trait_association.h) | `crpx_trait_maximise_contrasting_pairs()`, `crpx_trait_compute_d_statistic()` |

## Discrete ancestral reconstruction

Use `reconstruction.h` to infer node states from all observations. At a node the evidence includes the observations below it and those elsewhere on the tree, including its sister subtrees. For a score alone, call [likelihood or parsimony](characters.md#likelihood-and-parsimony).

### Ownership and basic use

Create one `crpx_reconstruction_workspace` per worker. Each result owns its arrays and survives later calls and destruction of the workspace, tree, data or model. Node indices refer to the input tree at evaluation time. Save the labels separately and recompute after changing the topology, observations or model parameters.

A workspace borrows inputs during the call and retains buffer capacity between calls. Use `crpx_reconstruction_workspace_clear()` to release its buffers and nested workspaces. Failure sets the output pointer to `NULL` and preserves earlier results. Workers can share immutable inputs. Synchronise edits and destruction.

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
    status = crpx_likelihood_reconstruct_marginals (tree, data, model, NULL, worker, &result);
  if (status == CRPX_OK) {
    const double *probabilities = crpx_likelihood_reconstruction_probabilities (result, crpx_tree_root (tree), 0);
    if (probabilities) *out = probabilities[0];  /* Copy the scalar before releasing its owner. */
    else status = CRPX_ERROR_OUT_OF_RANGE;
  }
  crpx_likelihood_reconstruction_free (result);
  crpx_reconstruction_workspace_free (worker);
  return status;
}
```

The [character-analysis guide](characters.md#likelihood-and-parsimony) describes constructing the data and substitution model and choosing branch options. Sites refer to compact patterns through `crpx_character_data_site_patterns()`. Reconstruction results use pattern indices, avoiding repeated ancestral vectors for identical columns.

### Marginal likelihood ASR

For every node $v$, state $s$ and pattern, `crpx_likelihood_reconstruct_marginals()` gives $P(X_v=s\mid\text{all tip observations})$. First compute the likelihood of observations below each node conditional on each possible state there, working from tips to root. Then visit nodes from root to tips to include the root distribution and observations outside each subtree. Multiplying the two contributions and normalising over states gives the desired probabilities.

Use the same root distribution, substitution model, observation weights, [length model](characters.md#branch-length-grids-and-independent-gamma-lengths) and root collapse options as for `crpx_likelihood_evaluate()`. The root stem is ignored. Reconstruction always retains the subtree likelihoods, even if `retain_partials` is false.

For an instantaneous rate matrix $Q$, the first traversal applies the transition matrix $P(t)=\exp(tQ)$ on a branch of length $t$. The second traversal applies its transpose. Under the equal-rates Poisson and Felsenstein 1981 (F81) models, each update takes linear time in the number of states. The Hasegawa–Kishino–Yano (HKY) model uses a four-state formula in log space. Use `crpx_likelihood_reconstruct_marginals_branch_models()` to specify [different processes on different branches](characters.md#branch-models-and-derivatives). For features evolving at different rates, [site mixtures](site-models.md) average node probabilities over categories conditional on the observations.

When computing the contribution of the other children of a parent, count terms with probability zero separately to avoid subtracting negative infinity. For very rare transitions, see [log-domain pruning](characters.md#state-count-and-cost). Zero-length edges, unary nodes and arbitrary polytomies are supported. An impossible pattern has no conditional distribution, so reconstruction returns `CRPX_ERROR_INVALID_ARGUMENT`, including for a zero-weight pattern. Scoring alone continues to allow impossible data with log likelihood `-INFINITY`.

The most probable state at each node can yield a jointly suboptimal assignment. For a coherent joint assignment, conditional ancestral draws and branch histories, see [the additional reconstruction interfaces](#discrete-ancestral-states-and-histories).

To visit all results, loop over node IDs below `crpx_likelihood_reconstruction_nodes(result)` and pattern indices below `crpx_likelihood_reconstruction_patterns(result)`. For each pair, `crpx_likelihood_reconstruction_probabilities(result, node, pattern)` returns a borrowed vector of `crpx_likelihood_reconstruction_states(result)` probabilities in model order. Invalid indices give `NULL`. Copy any vectors you need before calling `crpx_likelihood_reconstruction_free(result)`.

Use `crpx_likelihood_reconstruction_get_log_likelihood()` to retrieve the weighted log likelihood of the tip observations. Pattern weights affect the total score alone. The conditional probabilities refer to one occurrence of the pattern. Full output and retained likelihood partials require $O(PVK)$ memory, with $O(VK)$ extra worker scratch for $P$ patterns, $V$ nodes and $K$ states. Poisson and F81 calculations without tables use $O(PVK)$ time. Models with explicit rate matrices may also use a [transition cache](characters.md#state-count-and-cost). A single-state model and alphabets above 64 states are supported.

### Parsimony reconstruction

Use `crpx_parsimony_reconstruct()` to minimise the total cost of changes along edges by the Sankoff algorithm. A multifurcation is treated as observed, with all its children attached to the same node. Select `CRPX_PARSIMONY_UNORDERED` for unit change costs, `CRPX_PARSIMONY_ORDERED` for $|i-j|$, or `CRPX_PARSIMONY_CUSTOM` with an explicit row-major directed cost matrix. For $K$ states the first two choices take linear work per edge by exploiting the simple forms of the cost functions. Custom costs must be finite and non-negative with zero diagonal. An unrooted tree also requires symmetry and the triangle inequality. On a rooted tree the cost of a change can depend on its direction. Branch lengths have no role in this objective. All states with positive observation weights are equally admissible.

Index the result by node ID and compact pattern. The upper bounds, both exclusive, are `crpx_parsimony_reconstruction_nodes(result)` and `crpx_parsimony_reconstruction_patterns(result)`. Choose between a single assignment across the tree and all admissible states at one node.

- `crpx_parsimony_reconstruction_get_assigned_state(result, node, pattern)` returns the state at this node in one optimal assignment for the whole tree. The selected edge costs sum to the minimum for that pattern. Exact local ties favour the smallest state index. An invalid index gives `SIZE_MAX`.
- `crpx_parsimony_reconstruction_optimal_states(result, node, pattern)` returns one byte per state, or `NULL` for invalid indices. Read `crpx_parsimony_reconstruction_states(result)` bytes. A nonzero byte marks a state compatible with an optimum within the specified tolerance. The calculation adds the costs inside and outside the subtree at that node. Choosing each node independently from these sets need not produce a jointly optimal assignment.

`crpx_parsimony_reconstruction_pattern_scores(result)` gives the minimum cost of each pattern before weighting, including patterns of weight zero. `crpx_parsimony_reconstruction_score(result)` gives the sum of those costs multiplied by the pattern weights. Both the pattern scores and the state indicators belong to the result. Release them together with `crpx_parsimony_reconstruction_free(result)`.

Integer unit/ordered scores are exact up to the checked $2^{53}$ weighted-total limit. With fractional custom costs, accumulation and sibling subtraction can introduce floating-point round-off. Let $c_s$ be the minimum cost over the whole tree with the node fixed at state $s$ and $c_{\min}$ the minimum over all its states. The relative tolerance $\epsilon$ determines which states appear in the admissible set. Include $s$ when

$$
  |c_s-c_{\min}|\leq\epsilon\max(1,|c_s|,|c_{\min}|).
$$

Choose zero for exact representable integer costs, or a small tolerance appropriate to the number and scale of fractional operations. A larger tolerance can admit near-optimal states while leaving the reported minimum and the selected assignment unchanged. Output storage costs $O(PVK)$ for admissibility bytes and $O(PV)$ for the selected states, plus $O(VK)$ worker scratch. Ordered and unordered calculations take $O(PVK)$ time for $P$ patterns and $V$ nodes. Arbitrary directed costs require $O(PEK^2)$ for $E$ edges.

### Validation and downstream stability

The reconstruction tests enumerate complete state assignments on tiny trees independently of the tree traversal algorithm. They compare every node probability for Poisson, F81 and HKY under fixed and sitewise-exponential branches, including collapsed roots, unary nodes, polytomies, unknown/weighted observations and zero edges. They separately enumerate every optimum under unordered, ordered and directed parsimony, checking all admissible states and the cost of the coherent assignment. Additional cases cover subnormal edges, impossible data, independent result lifetime, single-state models and 70-state characters.

### Discrete ancestral states and histories

Joint maxima require a logically rooted tree. Conditional draws follow the [marginal rooting rules](characters.md#likelihood-and-reconstruction). Use `crpx_likelihood_reconstruct_joint_states_branch_models()` to override individual edge models in either calculation. `crpx_joint_reconstruction_free()` releases the assignments. For conditional histories create a `crpx_mapping_workspace` with `crpx_mapping_workspace_new()`, release each output with `crpx_branch_history_free()` and release worker storage with `crpx_mapping_workspace_free()`.

`crpx_likelihood_reconstruct_joint_states()` returns one state per node and pattern. Set `sample=false` for a joint maximum-probability assignment, or `true` for a conditional draw given the observations. A sampled assignment uses the same observation weights and root distribution as the likelihood. The result contains one assignment per distinct pattern. Call again for independent histories of repeated sites.

To sample the changes along an edge, first draw the states at its two endpoints, then call `crpx_substitution_bridge_sample()` for each branch and pattern. It returns real change times and visited states, omitting virtual self transitions. With likelihood overrides or a collapsed root, use the effective branch parameters from that likelihood. Uniformisation represents possible changes as a sequence of potential events at a constant rate, including events that leave the state unchanged. Choose a tolerance for the omitted conditional probability and a limit on the number of potential events. Insufficient capacity or numerical accuracy gives `CRPX_ERROR_CONVERGENCE` and no history. Rare endpoints can require a larger limit or looser tolerance.

The bridge calculation requires a model with an instantaneous rate matrix $Q$ and a fixed length $t$. If the transition probability $[\exp(tQ)]_{ij}$ between the supplied endpoints is zero in working precision, the call returns `CRPX_ERROR_NOT_FOUND`. For a discrete distribution, sample the length conditional on both sampled endpoints using weights proportional to the prior weight times the corresponding transition probability. If the likelihood integrated out that length, supply a conditional length draw before simulating the bridge. See [Hobolth and Stone (2009)](https://doi.org/10.1214/09-AOAS247).

### Shared calculations

Likelihood marginal reconstruction in `reconstruction.h` uses the evaluator in `likelihood.h`, including its prepared transition kernels and downward partials. Joint maximum-probability reconstruction uses the same traversal with maximisation in place of summation. Conditional ancestral sampling uses the summed partials and samples states from the root towards the tips. Sampling each node conditional on its parent preserves dependencies between states. Independent draws from node marginals would lose those dependencies.

Parsimony scoring in `character_analysis.h`, reconstruction in `reconstruction.h` and the integer scoring interface in `parsimony.h` share the private state-cost transformations in `parsimony_internal.h`. Work per edge is linear in the number of states for unit and ordered costs and quadratic for custom costs. The integer interface preserves its exact integer arithmetic. Independent contrasts and binary-trait dispersion share the Gaussian message calculation in `gaussian_internal.h`.

## Continuous traits

`continuous_traits.h` extends Gaussian pruning and independent contrasts from branchtraits. For one trait use `crpx_brownian_fit()` to estimate the diffusion rate. For a supplied diffusion covariance use [`crpx_brownian_evaluate_multivariate()`](#correlated-continuous-traits). At fixed trait count both take linear time and space in the number of nodes. All outputs survive destruction of the tree.

### Explicit observations and edge requirements

Supply one complete, finite observation for every tip of a logically rooted tree with at least two leaves. Pair each `tip_nodes[i]` with `values[i]` for a single trait, or row `i` for several traits. IDs must identify distinct leaves. Duplicate labels are permitted. Every non-root edge must have a finite, strictly positive length because the recursions divide by evolutionary variances. The root stem is ignored.

```c
#include <curupixa/phylogenetics.h>

crpx_status ancestral_means (const crpx_tree *tree, const crpx_node_id *tips,
                             const double *values, size_t n, crpx_brownian_result **out)
{
  crpx_brownian_options options;
  crpx_brownian_options_init (&options);
  /* Order values by tips. Request the preorder pass to recover internal states. */
  options.reconstruct = true;
  return crpx_brownian_fit (tree, tips, values, n, &options, out);
}
```

Read the node-indexed means with `crpx_brownian_result_means(result, &count)` and variances with `crpx_brownian_result_variances(result, &count)`. The result owns both arrays until `crpx_brownian_result_free()`.

### Brownian likelihood and reconstruction

`crpx_brownian_fit()` estimates the root mean and diffusion variance by maximum likelihood, with variance estimate $\hat\sigma^2=\mathrm{SSE}/n$ for $n$ tips. Here $\mathrm{SSE}$ denotes the residual sum of squares weighted by the inverse Brownian covariance for unit diffusion. The score is the log of the Gaussian tip density at the fitted parameters. Diffusion has units of squared trait per unit of branch length. Constant data have a boundary estimate with no finite optimum density and return `CRPX_ERROR_INVALID_ARGUMENT`.

Read the fitted parameters with `crpx_brownian_result_root_mean()` and `crpx_brownian_result_sigma2()`. `crpx_brownian_result_log_likelihood()` gives the maximised log likelihood. Use `crpx_brownian_result_nodes()` and `crpx_brownian_result_tips()` for the numbers of nodes and observations. The default fit performs a single pass. In this mode ancestral array queries return `NULL` and count zero.

Set `crpx_brownian_options.reconstruct=true` to obtain node marginals conditional on all tip observations. The calculation integrates the root state under a flat prior and conditions on the fitted diffusion variance and supplied tree. The marginal variances have trait-squared units. Tip means equal the observations and tip variances are zero. The [conditional Gaussian calculation](#correlated-continuous-traits) handles polytomies and unary vertices.

### Correlated continuous traits

Use `crpx_brownian_evaluate_multivariate()` to score a supplied, positive-definite diffusion covariance $\Sigma$ for $d$ continuous traits. Along an edge of length $t$ the increment has mean zero and covariance $t\Sigma$. Distinct edges have independent increments. Include the overall diffusion scale in $\Sigma$. Constant columns are valid. Every tip needs all $d$ measurements, treated as exact.

```c
#include <curupixa/phylogenetics.h>

crpx_status two_traits (const crpx_tree *tree, const crpx_node_id *tips, size_t n,
                        const double *rows, double *score, double *means, double *factors)
{
  /* Each row in tips order holds two observations. Prepare their covariance per unit length. */
  const double sigma[] = {1, 0.5,  0.5, 2};
  crpx_covariance *diffusion = NULL;
  crpx_status status = crpx_covariance_new (sigma, 2, &diffusion);
  if (status == CRPX_OK)
    status = crpx_brownian_evaluate_multivariate (tree, tips, rows, n, diffusion, NULL,
                                         score, means, factors);
  /* At node v the second trait has mean means[2*v+1] and variance 2*factors[v]. */
  crpx_covariance_free (diffusion);
  return status;
}
```

The required score is the natural log density of the observations. Supply `fixed_root[d]` to condition on a known root state. With `NULL` the score uses the maximum-likelihood root, while reconstruction integrates over the root under a flat prior. The caller supplies separate buffers for `means[nodes*d]` and `factors[nodes]`, each optional. For node $i$ the marginal covariance is `factors[i]` times the original $\Sigma$. Passing `NULL` for both omits reconstruction. An unrooted tree returns `CRPX_ERROR_UNSUPPORTED`, missing lengths `CRPX_ERROR_NOT_FOUND` and invalid observations `CRPX_ERROR_INVALID_ARGUMENT`. Errors leave outputs unchanged.

In a traversal from tips to root (postorder), each subtree contributes a mean vector and covariance $v\Sigma$. Crossing an edge adds its length to $v$. Combining two such summaries with means $x,y$ and factors $a,b$ gives a contrast with covariance $(a+b)\Sigma$, a new mean $(bx+ay)/(a+b)$ and factor $ab/(a+b)$. The score sums the Gaussian log densities of those contrasts and the final root residual. In the return traversal from root to tips (preorder), given parent state $p$, the child with subtree mean $m$ and factor $v$ across length $t$ has conditional mean $(tm+vp)/(t+v)$ and covariance $tv\Sigma/(t+v)$. Averaging over the parent marginal adds $(v/(t+v))^2$ times its covariance. This uses one visit per edge in each direction, including at polytomies.

Prepare the Cholesky factor once in $O(d^3)$ time with [Core's covariance API](numerics.md#covariance-and-regression). Share it read-only across fits. For $n$ tips and $V$ nodes each evaluation uses $O(Vd+nd^2)$ work and $O(Vd)$ scratch. Only the contrasts and any fixed-root residual need triangular solves. Complete observations and a common diffusion matrix make all reconstructed means independent of correlations in $\Sigma$. Correlations affect the likelihood and the covariance of each reconstructed state.

### Independent contrasts

`crpx_pic_calculate()` calculates standardised phylogenetically independent contrasts on a strictly bifurcating rooted tree. Nonbinary trees return `CRPX_ERROR_UNSUPPORTED`. Constant data are valid and produce zero contrasts. For each pair of children with values $x,y$ and adjusted branch lengths $a,b$, the standardised contrast is $(x-y)/\sqrt{a+b}$. Start with each tip's observed value and branch length. At an internal node, use $(bx+ay)/(a+b)$ as its value and add $ab/(a+b)$ to its own incoming length. This adjustment accounts for the uncertainty in estimating that value from the descendants. Reversing child order changes the sign and preserves the squared contrast. Output arrays give the internal node, standardised contrast and pre-standardisation variance in postorder. Non-ultrametric trees are supported.

Use `crpx_pic_result_count()` as the length of the parallel arrays returned by `crpx_pic_result_nodes()`, `crpx_pic_result_contrasts()` and `crpx_pic_result_variances()`. These arrays belong to the result. Release them together with `crpx_pic_result_free()`.

### Validation

Tests independently construct the dense Brownian tip covariance on small trees to verify maximum-likelihood means, rates and likelihoods. A separate conditional Gaussian precision matrix verifies every ancestral mean and variance. For two traits, a diagonal diffusion reproduces the sum of scalar likelihoods. With correlated traits the tests check the joint likelihood and fixed-root marginals against direct conditioning of the dense covariance matrix. Binary examples also compare the sum of squared contrasts with the independent covariance-based residual sum of squares. Tests cover unary vertices, polytomies, unequal tip depths, negative root stems, exact contrast examples, score-only allocation policy, invalid mappings, missing data, zero/missing lengths and result ownership after tree destruction.

### Continuous traits and regression

For phylogenetic generalised least squares (PGLS), initialise `crpx_trait_covariance_options` with `crpx_trait_covariance_options_init()` and call `crpx_phylogenetic_covariance_new()`. Pass distinct tips in response order. You may omit tips with missing observations. Edge lengths must be finite and non-negative. Both models ignore the root stem.

- Brownian motion requires logical rootedness. The covariance $C_{ij}$ equals the distance from the root to the most recent common ancestor of $i$ and $j$.
- Stationary Ornstein–Uhlenbeck (OU) covariance depends on the path length $d(i,j)$ and accepts either tree interpretation. Set `kind=CRPX_TRAIT_OU_STATIONARY` and $\alpha>0$ to obtain $C_{ij}=\exp(-\alpha d(i,j))/(2\alpha)$.

Pagel's $\lambda$ between zero and one scales off-diagonal entries. Optional tip error variances add to the diagonal in units relative to the fitted diffusion variance. The default is Brownian motion with $\lambda=1$ and zero error.

Prepare the covariance factor once, then pass each response and design matrix to `crpx_gaussian_regression_fit()`. Include a column of ones to fit an intercept. The calculation transforms the data to remove residual correlations and then uses Householder QR decomposition to estimate coefficients, residual variance and the coefficient covariance. Choose maximum likelihood (ML) or restricted maximum likelihood (REML). A rank-deficient design gives an error. An exact zero-residual fit has variance zero and an infinite boundary log likelihood. For $n$ observations the covariance factorisation costs $O(n^3)$ time and $O(n^2)$ storage. For Brownian motion with complete data and a single mean the [tree calculation](#brownian-likelihood-and-reconstruction) takes linear time.

`crpx_phylogenetic_prediction_new()` prepares conditional ancestral means and marginal variances using the same covariance constructor, then `crpx_gaussian_predict()` evaluates responses with supplied mean vectors without allocation. Here Brownian prediction conditions on a fixed root mean. The [Brownian fitter](#brownian-likelihood-and-reconstruction) integrates over that mean under a flat prior when reconstructing node states. Supply covariance and means at the intended diffusion scale. Release the prediction with `crpx_gaussian_prediction_free()` and the covariance factor with `crpx_covariance_free()`.

`crpx_logistic_mixed_fit_pql()` fits a binary response with a supplied Gaussian random-effect covariance, using penalised quasi-likelihood (PQL). A phylogenetic covariance gives a phylogenetic logistic regression. Set the covariance scale before fitting. The working regressions call the general Gaussian fitter. Following [Breslow and Clayton (1993)](https://doi.org/10.2307/2290687), PQL approximates the fit. The reported penalised log likelihood conditions on fitted random effects. Computing a marginal likelihood would require integrating over them. Non-convergence or separation returns an error. Parameter optimisation and significance testing remain separate operations.

Stationary OU covariance uses dimensionless sums $\alpha\,d(i,j)$ along actual paths and evaluates $\exp[-\log(2)-\log(\alpha)-\alpha\,d(i,j)]$. Zero distances use the directly computed variance $0.5/\alpha$. Scaling each edge before summation avoids raw-distance overflow when $\alpha$ is small. If the scaled sum overflows, the covariance is already numerically zero. Combining variance and decay in log space preserves covariances that would disappear if `exp(-distance)` underflowed first. OU covariance and prediction remain available on unrooted trees, with root stems ignored. Brownian covariance requires a biological root.

### Phylogenetic mixed models

Use `crpx_phylogenetic_mixed_plan_new()` when repeated observations share a species effect or when you want to estimate how much variation follows the tree. Pass one tip identifier per observation. A species may appear several times or be absent. Additional `crpx_random_term` entries can represent laboratory, site or subject effects. See [Core mixed models](regression.md#random-effects) for all five response families, starting values and output conventions.

This example estimates variation among species separately from variation between replicate measurements. The three tips have equal root-to-tip lengths. A and B share one unit of evolutionary history. Each pair of observations shares its entire species effect.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
  crpx_tree *tree = NULL;
  if (crpx_tree_new_from_newick("[&R]((A:1,B:1):1,C:2);", &tree, NULL) != CRPX_OK)
    return 1;
  /* Match rows by name, independently of the parser's numbering. */
  const char *species[] = {"A","A","B","B","C","C"};
  crpx_node_id tips[6];
  for (size_t i = 0; i < 6; ++i) {
    tips[i] = CRPX_NODE_NONE;
    for (size_t j = 0; j < crpx_tree_node_count(tree); ++j) {
      const char *name = crpx_tree_get_label(tree, (crpx_node_id)j);
      if (name && !strcmp(name, species[i])) tips[i] = (crpx_node_id)j;
    }
  }
  crpx_trait_covariance_options trait;
  crpx_trait_covariance_options_init(&trait);  /* Brownian motion */
  crpx_mixed_plan *plan = NULL;
  crpx_status s = crpx_phylogenetic_mixed_plan_new(tree, tips, 6, &trait,
                                                   NULL, 0, NULL, &plan);
  crpx_tree_free(tree);  /* The plan owns its copy of the process. */
  if (s != CRPX_OK) return 1;

  double x[] = {1,1,1,1,1,1}, y[] = {0,2,3,5,6,8};
  crpx_regression_data d = {6, 1, x, y, NULL, NULL, NULL};
  crpx_mixed_options o;
  crpx_mixed_options_init(&o, CRPX_GLM_GAUSSIAN);
  crpx_mixed_result *r = NULL;
  s = crpx_mixed_fit(plan, &d, &o, &r);
  if (s == CRPX_OK) {
    double rate = r->variance * r->scales[0] * r->scales[0];
    printf("Brownian variance per unit length %.4f, residual variance %.4f\n",
           rate, r->variance);
  }
  crpx_mixed_result_free(r);
  crpx_mixed_plan_free(plan);
  return s == CRPX_OK ? 0 : 1;
}
```

The example gives a Brownian variance rate of 2.7180 and a residual variance of 2.0278. For this tree the marginal covariance between measurements on A and B is the fitted Brownian rate times one. Between two measurements on A it is the rate times two. Each observation also has its own residual variance. For unequal residual variances pass relative precisions as Gaussian weights. Leave `tip_error_variances` null for this API. To inspect node effects, supply `node_order` with room for `crpx_tree_node_count(tree)` identifiers. Then `random_effects[j]` refers to the original node `node_order[j]`. These are estimates of the random contribution alone. Add the appropriate fixed predictor before interpreting a response.

#### From branch lengths to a Gaussian process

Supply finite non-negative lengths for every edge. The root stem is ignored. The tree may have multifurcations. Each child inherits its parent's effect multiplied by $a$ and adds an independent Gaussian increment of variance $v$ before the overall scale is applied. A zero-length edge copies the parent under either base process.

- Brownian motion requires a logically rooted tree. The root effect is fixed at zero. For branch length $t$, $a=1$ and $v=t$.
- Stationary Ornstein–Uhlenbeck (OU) accepts rooted and unrooted trees. Set `trait.kind=CRPX_TRAIT_OU_STATIONARY` and `trait.alpha` to a positive decay rate $\alpha$. The root variance is $1/(2\alpha)$. Along a branch $a=\exp(-\alpha t)$ and $v=(1-a^2)/(2\alpha)$. This preserves the stationary variance and gives covariance $\exp(-\alpha d)/(2\alpha)$ for path length $d$, independent of the storage root.

For Pagel's $\lambda\in[0,1]$, multiply all innovation variances by $\lambda$ and add $(1-\lambda)$ times the original marginal variance at each tip to its terminal innovation. This preserves the variance of each species and scales covariance between distinct species. The addition occurs once per tip, so even at $\lambda=0$ replicates still share a species effect. The plan fixes $\alpha$ and $\lambda$. To profile either parameter, prepare a plan at each candidate value and refit the other parameters.

Preparation takes linear time in nodes and observations before adding further random terms. [Core elimination](regression.md#elimination-and-numerical-checks) integrates the Gaussian model exactly and uses the Laplace approximation for non-Gaussian responses. A tree process couples the species, so the independent-group quadrature option is unavailable. The underlying approach is related to the tree recursions of [Ho and Ané (2014)](https://doi.org/10.1093/sysbio/syu005).

### Bacterial trait association

For two binary traits, `crpx_trait_maximise_contrasting_pairs()` finds the maximum number of tip pairs differing in both traits whose connecting paths share no edge. A pair with states 00 and 11 supports positive association. A pair with states 01 and 10 opposes it. It reports the minimum and maximum number supporting association among all maximum pairings, as used in [Scoary](https://doi.org/10.1186/s13059-016-1108-8). The exact dynamic programme takes linear time in the number of nodes for either logical interpretation. For each subtree, keep five possibilities. Either every path ends inside that subtree or one unmatched tip of type 00, 01, 10 or 11 can connect to a tip outside it. At each merger join complementary types from opposite children. When two solutions give the same maximum number of pairs, retain the smallest and largest counts supporting positive association.

Each internal node, including the storage root, must have two children. The objective ignores lengths. Supply every leaf. `UINT8_MAX` explicitly excludes an observation. Use `crpx_association_workspace_new()` once per worker and `crpx_association_workspace_free()` after the last score. Any significance test or correction for multiple testing is a separate calculation.

`crpx_trait_compute_binary_dispersion()` computes the sum of absolute changes between each child and parent, weighting child values by the inverse of adjusted branch length to obtain the parent mean, following the `caper::phylo.d` convention. It requires a logically rooted binary tree, complete binary observations and strictly positive lengths. `crpx_trait_compute_d_statistic()` scales this score with supplied Brownian-threshold and randomly shuffled reference means to obtain [Fritz and Purvis D](https://doi.org/10.1111/j.1523-1739.2010.01455.x). For observed score $s$, Brownian reference mean $b$ and random reference mean $r$, the statistic is $D=(s-b)/(r-b)$. A score equal to the Brownian reference mean gives $D=0$ and a score equal to the random reference mean gives $D=1$. Equal reference means leave the scale undefined and give `CRPX_ERROR_INVALID_ARGUMENT`. Your program can reuse the workspace while shuffling tip values and simulating Brownian-threshold traits, and can reuse the reference means for the same tree and prevalence.

Pairing uses undirected paths, so its result is independent of root position. Dispersion depends on the order in which lineages merge at ancestral nodes.

### References

- [Felsenstein (1985)](https://doi.org/10.1086/284325). Independent contrasts.
- [Clavel, Escarguel and Merceron (2015)](https://doi.org/10.1111/2041-210X.12420). Multivariate models of continuous trait evolution.
- Freckleton (2012), *Methods in Ecology and Evolution* 3, 940–947. Efficient Gaussian likelihood calculations for comparative analyses.
- Hansen and Martins (1996), *Evolution* 50, 1404–1417. Stationary Ornstein–Uhlenbeck covariance.
- [Comparative methods bibliography](references.md#comparative-methods-and-sampling-additions). Binary traits, mixed models and conditioned histories.
