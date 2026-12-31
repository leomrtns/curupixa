# Generalised linear and mixed models

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`. The declarations are in [regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/regression.h).

Use a generalised linear model (GLM) to relate a measurement, probability or count to predictors. A mixed model adds random effects shared by related observations. For example, animals in the same herd may experience the same exposure. A herd intercept accounts for this dependence while a fixed coefficient measures the change in log odds between periods within a herd.

| Question | Start here |
| --- | --- |
| How do I fit logistic regression, handle separation or predict a new response? | [Fixed effects](#fixed-effects) · `crpx_glm_fit()` |
| How do I estimate variation between groups or fit random slopes? | [Random effects](#random-effects) · `crpx_mixed_plan_new()` and `crpx_mixed_fit()` |
| How do I compare integration methods or score parameters repeatedly? | [Marginal likelihood](#marginal-likelihood) · `crpx_mixed_score_at_scales()` |
| How does the calculation exploit groups and trees? | [Elimination and numerical checks](#elimination-and-numerical-checks) |

For a known covariance between Gaussian observations see [covariance and regression](numerics.md#covariance-and-regression). For observations on related species see [phylogenetic mixed models](traits.md#phylogenetic-mixed-models).

## Fixed effects

Supply `crpx_regression_data` with $n$ rows and $p$ predictor columns, stored row by row. Include a column of ones for an intercept. The linear predictor is $\eta_i=o_i+x_i^\top\beta$, where the optional offset $o_i$ has a fixed coefficient of one. For a Poisson model of event counts with different exposure times, supply the logarithm of each positive exposure as the offset. The coefficients then describe the event rate per unit time.

| Family constant after `CRPX_GLM_` | Response $y$ | Returned mean or probability | Conditional variance of $y$ |
| --- | --- | --- | --- |
| `GAUSSIAN` | Real measurement | $\mu=\eta$ | $\sigma^2$ for unit weights |
| `BINOMIAL` | Integer successes among $m$ trials | $\pi=1/(1+\exp(-\eta))$ | $m\pi(1-\pi)$ |
| `POISSON` | Non-negative integer | $\mu=\exp(\eta)$ | $\mu$ |
| `NEGATIVE_BINOMIAL` | Non-negative integer | $\mu=\exp(\eta)$ | $\mu+\mu^2/k$ |
| `GAMMA` | Strictly positive measurement | $\mu=\exp(\eta)$ | $\mu^2/k$ |

The response families use the same links and conditional variances when a random contribution is added to the linear predictor. For the Gamma model the rate is $k/\mu$. For the negative binomial the size is $k$ and the success probability is $k/(k+\mu)$. In both families a larger $k$ reduces conditional variance at fixed mean.

The optional `trials` array gives positive integer denominators for binomial observations. Each row defaults to one trial. Multiply the fitted probability by $m$ for the expected count. Set `shape` to a fixed positive $k$ for the negative binomial or Gamma family. The default is one. For example, $k=1$ gives the exponential distribution for Gamma responses. To estimate $k$ by profiling, refit at each candidate value and compare the full log likelihoods.

Supply finite values and $n\ge p>0$. Remove incomplete rows consistently from all arrays. Positive `weights` multiply each row's log likelihood, including its normalising constant. Integer weights therefore replicate observations. Fractional weights define a weighted objective. The exception is a Gaussian mixed model, where weights specify relative precision. All optional arrays default to unit weights, zero offsets or one trial as appropriate.

### Logistic regression with separation

In this example both controls fail and both treated individuals succeed. The ordinary likelihood increases as the two fitted probabilities approach zero and one. Firth's adjustment gives finite coefficients. The example also evaluates the unpenalised likelihood at those coefficients and predicts the outcome for a treated individual.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  /* Columns are the intercept and an indicator of treatment. */
  double x[] = {1,0, 1,0, 1,1, 1,1}, y[] = {0,0,1,1};
  crpx_regression_data d = {4, 2, x, y, NULL, NULL, NULL};
  crpx_glm_options o;
  crpx_glm_options_init(&o, CRPX_GLM_BINOMIAL);
  o.firth = true;
  crpx_glm_result *r = NULL;
  crpx_status s = crpx_glm_fit(&d, &o, &r);
  if (s != CRPX_OK) return 1;

  double ll, treated[] = {1,1}, probability;
  s = crpx_glm_log_likelihood(&d, o.family, o.shape, r->coefficients, 0, &ll);
  if (s == CRPX_OK)
    s = crpx_glm_predict(o.family, 1, 2, treated, r->coefficients,
                         NULL, NULL, &probability);
  if (s == CRPX_OK)
    printf("Treated probability %.6f, log likelihood %.6f\n", probability, ll);
  crpx_glm_result_free(r);
  return s == CRPX_OK ? 0 : 1;
}
```

The probability is $5/6$ and the unpenalised log likelihood is $4\log(5/6)$, about −0.729286. In this particular two-group design the correction amounts to adding half a success and half a failure to each group. In general it depends on the design.

### Fitting and prediction

Initialise `crpx_glm_options` with `crpx_glm_options_init()`. For ridge regression supply `ridge[j]` for each column. A zero leaves that coefficient unpenalised, commonly the intercept. The penalty subtracted from the objective is $\sum_j \lambda_j\beta_j^2/2$. Predictor units affect its strength. Choose either ridge or Firth's binomial correction.

For row log likelihood $\ell_i$, let $g_i=\partial\ell_i/\partial\eta_i$ and $I_i=-E[\partial^2\ell_i/\partial\eta_i^2]$, both including the weight. Iteratively reweighted least squares solves for a change $\delta$ in the coefficients by fitting the working residuals $g_i/\sqrt{I_i}$ to the rows $\sqrt{I_i}x_i^\top$. A Householder QR decomposition avoids forming the normal equations. Ridge adds rows with diagonal entries $\sqrt{\lambda_j}$ and residuals $-\sqrt{\lambda_j}\beta_j$. Each update costs $O(np^2+p^3)$ time and uses $O(np+p^2)$ storage.

Firth's logistic objective adds $\tfrac12\log|X^\top I X|$ to the log likelihood, where $I$ is the diagonal matrix of the $I_i$. For triangular factor $R$ of the weighted design, this addition is $\sum_j\log|R_{jj}|$. Solving $R^\top v_i=x_i$ gives the leverage $h_i=I_i v_i^\top v_i$. Add $h_i(1/2-\pi_i)$ to the row score before solving for the step. If a trial decreases the objective beyond round-off, the next trial uses half the step. The defaults are 100 iterations and tolerance $10^{-8}$.

`objective` includes the selected penalty. For Gaussian fits the starting criterion is half the negative weighted residual sum of squares. The fitted variance is the weighted residual sum of squares divided by the sum of weights. An exact fit at zero residual variance has unbounded Gaussian likelihood. `log_likelihood` includes distribution constants and excludes penalties. For scoring Gaussian coefficients with `crpx_glm_log_likelihood()` specify a positive variance explicitly.

`crpx_glm_predict()` applies the inverse link to each new row with optional offsets and optional random contributions. Allocate one output per row separately from the inputs. After an arithmetic error discard the predictions. Fits borrow input arrays for the call and own their results. Check the returned status before reading any result. Invalid data, insufficient rank and failure to converge generate diagnostics. See [diagnostics](runtime.md) for capturing messages in a worker.

## Random effects

Use a linear mixed model (LMM) for Gaussian responses or a generalised linear mixed model (GLMM) for the other four families. With a random intercept $b_g$ for group $g$, the predictor becomes $\eta_i=o_i+x_i^\top\beta+b_{g(i)}$. Observations are conditionally independent given the random effects. Repeated measurements within a group share the same $b_g$.

### Estimating variation among groups

Here three groups each have two observations. The group means are 1, 4 and 7. Estimate the common mean, the residual variance and the variance between groups. The same preparation supports maximum likelihood (ML) and restricted maximum likelihood (REML).

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {1,1,1,1,1,1}, y[] = {0,2,3,5,6,8};
  size_t group[] = {0,0,1,1,2,2};
  crpx_random_term intercept = {3, group, NULL, NULL};
  crpx_regression_data d = {6, 1, x, y, NULL, NULL, NULL};
  crpx_mixed_plan *plan = NULL;
  if (crpx_mixed_plan_new(6, NULL, &intercept, 1, &plan) != CRPX_OK) return 1;

  crpx_mixed_options o;
  crpx_mixed_options_init(&o, CRPX_GLM_GAUSSIAN);
  crpx_status s = CRPX_OK;
  for (int restricted = 0; restricted < 2; ++restricted) {
    o.reml = restricted != 0;
    crpx_mixed_result *r = NULL;
    s = crpx_mixed_fit(plan, &d, &o, &r);
    if (s != CRPX_OK) break;
    /* The Gaussian scale is a ratio of standard deviations. */
    double between = r->variance * r->scales[0] * r->scales[0];
    printf("%s mean %.3f, residual %.3f, between %.3f, first fitted %.3f\n",
           restricted ? "REML" : "ML", r->coefficients[0],
           r->variance, between, r->fitted[0]);
    crpx_mixed_result_free(r);
  }
  crpx_mixed_plan_free(plan);
  return s == CRPX_OK ? 0 : 1;
}
```

Both fits give a mean of 4 and a residual variance of 2. The between-group variance is 5 under ML and 8 under REML. For ML, the variance of a group mean due to residual error is $2/2=1$. The estimated first group deviation is therefore $(1-4)5/(5+1)=-2.5$. The fitted value 1.5 lies between the group mean and the overall mean. This shrinkage increases as residual variation increases.

### Slopes, nesting and crossed groups

Each `crpx_random_term` contributes $l_i b_{g(i)}$ to row $i$. Use zero-based `group` identifiers below `levels`. The default loading $l_i=1$ gives intercepts. A column of elapsed times gives slopes. To vary both intercept and slope by subject supply two terms using the same groups. Each has its own variance. The two sets of coefficients are independent in the model. In `lme4` formula notation the equivalent random terms are `(1 | subject) + (0 + time | subject)`. A freely estimated intercept–slope correlation requires a richer covariance model.

For subjects nested in clinics, give each clinic a level in one term and each distinct clinic–subject pair a level in the other. For subjects measured in multiple laboratories, use one term per factor with the same subject identifier across laboratories. The two factors are then crossed. To specify known relatedness between levels supply a positive definite covariance from `crpx_covariance_new()`. Each term has covariance $s^2 K$, with $K$ equal to the supplied matrix or the identity. Gaussian models multiply this covariance by the residual variance as well.

`crpx_mixed_plan_new()` copies the group, loading, covariance and optional process data. Share the immutable plan across workers or responses with the same row order and random design. Each call allocates private scratch. A new fixed design, response or offset only requires a new `crpx_regression_data` view. Use $n>p$. Free each result with `crpx_mixed_result_free()` and the plan with `crpx_mixed_plan_free()`. A failed fit leaves the output pointer null.

`scales` lists the optional process first and then the terms in input order. `random_effects` contains the process node effects followed by each term's coefficients in level order. Gaussian estimates are best linear unbiased predictors (BLUPs) at the fitted variances. In other families these are conditional modes. `latent[i]` is the combined random contribution on row $i$. `fitted[i]` applies the inverse link including that contribution. For predictions on new rows, form the corresponding sum from the fitted coefficients and loadings and supply it as `latent` to `crpx_glm_predict()`. Using zero for a new group's effect gives a prediction conditional on zero. For a nonlinear link, averaging over a new group's distribution generally gives a different answer.

## Marginal likelihood

The marginal likelihood averages the conditional likelihood over the distribution of the random effects. Initialise the controls with `crpx_mixed_options_init()`. To compare proposed parameters or use an external optimiser, call `crpx_mixed_score_at_scales()` with one non-negative scale per component. Supply the process scale first when present, then one scale per random term in plan order. Read `log_likelihood` from the result.

For Gaussian data pass `NULL` for the coefficients. At the supplied scales the calculation estimates the fixed effects and residual variance. For other families pass the fixed coefficients you want to score. The internal search then finds the conditional modes of the random effects. To search over the scales as well, use `crpx_mixed_fit()`. This also varies the fixed coefficients for non-Gaussian families.

### Comparing integration rules

For a non-Gaussian response give `crpx_mixed_score_at_scales()` fixed coefficients and non-negative scales. The example compares the Laplace approximation and adaptive Gauss–Hermite quadrature at exactly the same Poisson parameters. There are three groups of three observations, an intercept, a slope and one group standard deviation.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {1,-1, 1,0, 1,1, 1,-1, 1,0, 1,1, 1,-1, 1,0, 1,1};
  double y[] = {0,2,4, 1,3,1, 0,3,2};
  size_t group[] = {0,0,0, 1,1,1, 2,2,2};
  crpx_random_term term = {3, group, NULL, NULL};
  crpx_regression_data d = {9, 2, x, y, NULL, NULL, NULL};
  crpx_mixed_plan *plan = NULL;
  if (crpx_mixed_plan_new(9, NULL, &term, 1, &plan) != CRPX_OK) return 1;
  crpx_mixed_options o;
  crpx_mixed_options_init(&o, CRPX_GLM_POISSON);
  double beta[] = {0.2,-0.3}, scale[] = {0.7};
  size_t nodes[] = {1,7,15,31};
  crpx_status s = CRPX_OK;
  for (size_t j = 0; j < 4; ++j) {
    /* Only the numerical integration changes between calls. */
    o.quadrature = nodes[j];
    crpx_mixed_result *r = NULL;
    s = crpx_mixed_score_at_scales(plan, &d, &o, beta, scale, &r);
    if (s != CRPX_OK) break;
    printf("%zu nodes, marginal log likelihood %.10f\n", nodes[j], r->log_likelihood);
    crpx_mixed_result_free(r);
  }
  crpx_mixed_plan_free(plan);
  return s == CRPX_OK ? 0 : 1;
}
```

The 31-node result agrees with independent 150-node integration about zero to within $10^{-9}$ at −19.2463051702. To estimate the parameters instead, replace the evaluation with `crpx_mixed_fit(plan, &d, &o, &r)`. Compare coefficients and scales as well as the likelihood when changing integration rules.

### Gaussian integration

Let $T$ map independent standard Gaussian variables to the random contribution in units of residual standard deviation. Write $W=\operatorname{diag}(w_i)$ for relative observation precisions. Conditional residual variance is $\sigma^2/w_i$. The marginal covariance of the response is $\sigma^2 C$ with $C=W^{-1}+TT^\top$. For any supplied scales, pass `NULL` as the coefficients. Each evaluation profiles out the generalised least squares estimate $\hat\beta$ and the residual variance. With $e=y-o-X\hat\beta$ and $d=n$ for ML or $n-p$ for REML,
$$
\hat\sigma^2=e^\top C^{-1}e/d,\qquad
\ell=-\tfrac12\left[d\{1+\log(2\pi\hat\sigma^2)\}+\log|C|+\mathbf{1}_{\rm REML}\log|X^\top C^{-1}X|\right].
$$
Gaussian integration is exact up to numerical precision. A positive residual variance is required. REML accounts for estimation of fixed effects. Use ML when comparing different fixed designs because the restricted likelihood depends on the design used to remove fixed effects.

### Laplace approximation and quadrature

For a non-Gaussian response write the random contribution as $Tu$ with $u$ standard normal. At fixed coefficients and scales define
$$
F(u)=\sum_i\ell_i(o_i+x_i^\top\beta+(Tu)_i)-\tfrac12 u^\top u,\qquad
H=I+T^\top W T,
$$
where $W$ now contains the observed negative second derivatives of the conditional log likelihoods at the mode $\hat u$. Damped Newton steps maximise $F$. The quadratic expansion at the mode integrates to the Laplace approximation $\ell_{\rm L}=F(\hat u)-\tfrac12\log|H|$. Standard normal density constants cancel the Gaussian integral. For the Gamma and negative binomial links the observed curvature differs from the expected information used to fit fixed effects. Substituting the latter changes the determinant and can change the estimated variances.

For a unit-weight Gamma row, the log likelihood up to constants is $-k(\eta+y\exp(-\eta))$. Its negative second derivative is $ky/\mu$, whose expectation is $k$. For the negative binomial row, the corresponding expression is $y\eta-(y+k)\log(k+\mu)$. Its negative second derivative is $(y+k)k\mu/(k+\mu)^2$, whose expectation is $k\mu/(k+\mu)$. These examples explain why the implementation keeps two curvature values per row calculation. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_regression.c) compare both families with direct numerical integration of each group density.

Laplace is the default (`quadrature=1`). Skewed conditional densities, common with small group sizes or infrequent events, can make it inaccurate. With a single independent grouping term, each group contributes a one-dimensional integral. For a group with mode $m$, curvature $h$ and log integrand $F_g$, add the following correction to its Laplace log likelihood,
$$
\log\sum_j a_j\exp\left[F_g(m+z_j/\sqrt h)-F_g(m)+z_j^2/2\right].
$$
Here $z_j,a_j$ are nodes and weights for expectation under a standard normal, with $\sum_j a_j=1$. Rescaling by $1/\sqrt h$ concentrates evaluations near the mode. One node at zero gives the Laplace result. Choose 7, 15 or 31 nodes for a single independent random intercept or slope. A process, correlated levels or multiple terms require Laplace. Unsupported combinations return `CRPX_ERROR_UNSUPPORTED`.

For binary data with a fixed supplied covariance, `crpx_logistic_mixed_fit_pql()` in [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) also provides penalised quasi-likelihood (PQL). It iterates working Gaussian regressions. Its penalised conditional log likelihood omits the integration determinant. Comparing it numerically to a marginal log likelihood would mix two criteria.

### Optimisation and failure modes

The outer [Nelder–Mead simplex](https://doi.org/10.1093/comjnl/7.4.308) varies the scales and, for non-Gaussian responses, the fixed coefficients. Each trial solves the inner Gaussian equations or finds the conditional mode anew. Defaults are initial scales 0.5, initial non-Gaussian coefficients zero, tolerance $10^{-6}$ and at most 1,000 simplex updates. Set `initial_scales` and `initial_coefficients` for other starts. Leave the latter null for Gaussian models. The inner Newton solve allows 100 iterations with a relative change threshold of $10^{-10}$.

Internally the absolute value of each trial scale lets the search cross zero. A near-zero estimate is checked at zero before reporting a boundary fit. A zero component triggers a warning and remains a valid result. Two terms representing the same grouping and loading may identify only the sum of their variances. Centre and scale predictors, check the design rank and compare several starts. Convergence is local. Separation can prevent finite estimates. The mixed fitter detects a separating direction when the fitted fixed predictor itself supplies one. This sufficient check can miss other directions. Investigate large coefficients and flat likelihoods even after numerical convergence.

## Elimination and numerical checks

A large grouping factor can have thousands of levels while each row involves just one of them. Eliminating those effects individually also works when the levels are related by a tree. The same calculation covers the Gaussian likelihood, every Newton step and the determinant for Laplace integration.

### A scalar process and a small dense system

Supply `crpx_random_process` to express a Gaussian process on one or more trees. Number the $N$ nodes so that `parent[j]` precedes $j$, using `SIZE_MAX` for each root. For each observation supply its node in `node[i]`. Internal nodes can be unobserved. With transition $a_j$, innovation variance $v_j\ge0$, component scale $s$ and independent standard normal $u_j$, the effect is
$$
b_j=a_j b_{\mathrm{parent}(j)}+\sqrt{V_j}u_j,\qquad V_j=s^2 v_j.
$$
Use a parent effect of zero at each root. This representation includes a time series with transition $\rho$ and stationary variance one by taking $v_{\rm root}=1$ and $v_j=1-\rho^2$ thereafter. With no supplied process, the largest factor with independent levels becomes a forest of isolated roots. Any other factors remain in a dense system. For covariance $K=LL^\top$ the plan stores the design multiplied by $L$ so that the latent coefficients have independent priors.

To derive the elimination, consider one working quadratic. Let $f_i$ denote the current random contribution, $g_i$ the conditional score and $w_i$ the negative curvature. The working right-hand side is $r_i^*=g_i+w_i f_i$. For Gaussian regression take $r_i^*=w_i(y_i-o_i)$ and append the fixed columns to the dense design. Write $l_i$ for the scalar loading on node $j$ and $z_i$ for the dense row as a column vector. Accumulate $h=\sum w_i l_i^2$, $r=\sum l_i r_i^*$ and $c=\sum w_i l_i z_i$ over the node's observations. For dense coefficients $d$, the quadratic contains
$$
\tfrac12 h b_j^2-r b_j+b_j c^\top d+\tfrac12 d^\top Dd-B^\top d.
$$
The common dense block starts with $D=\sum w_i z_i z_i^\top$ plus unit penalties for standardised random coefficients, and $B=\sum z_i r_i^*$. Process children before parents. Completing the square in $u_j$ gives $A=1+V_j h$ and $t=V_j/A$. Add $(a_j^2h/A,a_jr/A,a_jc/A)$ to the parent's $(h,r,c)$, subtract $tcc^\top$ from $D$ and $tcr$ from $B$, and accumulate $\log A$ for the determinant. After elimination the matrix $D$ is the Schur complement, the reduced system for the dense coefficients. Solve it by Cholesky factorisation. The final fixed-effect pivots contribute to the restricted determinant only. Gaussian observation precision also contributes $-\sum_i\log w_i$ to $\log|C|$.

Visit parents before children to recover $b_j=[a_j b_{\mathrm{parent}(j)}+V_j(r-c^\top d)]/A$. A deterministic edge with $V_j=0$ needs no special inverse. The solve avoids constructing an observation-by-observation covariance. With $q$ remaining dense random coefficients, set $k=q+p$ for Gaussian regression or $k=q$ for a conditional mode solve. Each solve takes $O((n+N)(1+k)^2+k^3)$ work and $O((n+N)(1+k)+k^2)$ storage, in addition to inputs and outer optimisation. Fixed predictors cost $O(np)$ to evaluate. Adaptive integration adds $O(J(n+N))$ work for $J$ nodes. Two large crossed factors can still leave a large dense system.

### Reproducible comparisons

The [cattle data](https://github.com/vincentarelbundock/Rdatasets/blob/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/lme4/cbpp.csv) from `lme4` contain 56 herd-period records. Fit binomial `incidence` out of `size`, with an intercept, indicators for periods 2, 3 and 4, and one independent intercept for each of 15 herds. In R formula notation this is `cbind(incidence, size-incidence) ~ period + (1 | herd)` with treatment contrasts. All likelihoods below include the binomial coefficients.

| Integration | Fitted log likelihood | Herd standard deviation in log odds |
| --- | ---: | ---: |
| Laplace | −92.026281865 | 0.64226139 |
| 7 adaptive nodes | −91.983354269 | 0.64752058 |
| 15 adaptive nodes | −91.983369036 | 0.64751847 |
| 31 adaptive nodes | −91.983369037 | 0.64751847 |

The Laplace coefficients (−1.39853, −0.99233, −1.12867, −1.58031) agree to the published precision with the [turboglmm example](https://github.com/jaredhuling/turboglmm/tree/7ed8c78e7f574cd9d01688969c6fd0000fdff9dd). An independent check using SciPy 1.15.3, 180 standard normal nodes centred at zero and BFGS optimisation gave −91.9833690373 and a standard deviation of 0.6475183. Agreement here checks one scalar integration problem. Crossed effects require separate checks against dense covariance calculations, as in [the regression tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_regression.c).

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/regression.c) and [saved timings](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/regression.tsv) use eight observations per group, two fixed columns and 64 to 512 rows. At 512 rows, one Gaussian ML evaluation at scale 0.6 took 10.8 microseconds with grouped elimination, 713 microseconds with a previously factored dense covariance and 39.1 milliseconds including dense factorisation. All three gave −333.15545740206. The times cover profiling the coefficients and residual variance at one scale. A search over scales requires many evaluations.

The separate binary benchmark times an entire PQL fit. Reconstructing the supplied covariance once per fit and updating only its working diagonal reduced the 512-row time from 386 to 232 milliseconds relative to [3469e6c](https://github.com/leomrtns/curupixa/commit/3469e6c). Both gave −288.67937798184. Timings are median CPU times across seven blocks after warm-up on an AMD EPYC 9V74 with GCC 14.2, a Release shared library and a single thread. Compile the driver with `cc -std=c17 -O3 tests/benchmarks/regression.c $(pkg-config --cflags --libs curupixa-core) -lm -o regression`. Run `./regression` for all measurements or `./regression pql` for the penalised quasi-likelihood fit alone.

### References

- [Nelder and Wedderburn (1972)](https://doi.org/10.2307/2344614) introduced the generalised linear model and iterative weighted fitting.
- [Firth (1993)](https://doi.org/10.1093/biomet/80.1.27) derives the score adjustment for first-order bias reduction and its Jeffreys penalty in canonical exponential families.
- [Bates et al. (2015)](https://doi.org/10.18637/jss.v067.i01) describe relative covariance factors, penalised least squares and profiled ML and REML in `lme4`.
- [Breslow and Clayton (1993)](https://doi.org/10.2307/2290687) develop approximate inference for generalised linear mixed models, including PQL.
- [Liu and Pierce (1994)](https://doi.org/10.1093/biomet/81.3.624) explain centring and scaling Gauss–Hermite quadrature around a mode.
- [Ho and Ané (2014)](https://doi.org/10.1093/sysbio/syu005) derive linear-time recursions for Gaussian models of continuous traits on trees.
