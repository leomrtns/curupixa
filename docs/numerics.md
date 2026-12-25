# Numerics and statistics

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Least squares and SVD](#linear-algebra) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_lstsq()`, `crpx_svd_array()` |
| [Non-negative least squares](#non-negative-least-squares) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_nnls()` |
| [Dense and sparse matrices](#linear-algebra) | [svd.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/svd.h) | `crpx_matrix_from_array()`, `crpx_sparse_matrix_new()`, `crpx_svd_decompose()` |
| [Finite Markov chains](#finite-markov-chains) | [ctmc.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ctmc.h) | `crpx_ctmc_new()`, `crpx_ctmc_apply()`, `crpx_ctmc_transition()`, `crpx_ctmc_transition_gamma()` |
| [Gaussian regression and prediction](#covariance-and-regression) | [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) | `crpx_covariance_new()`, `crpx_gaussian_regression()`, `crpx_gaussian_predict()` |
| [Tails and effect shrinkage](#empirical-statistics) | [empirical_statistics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_statistics.h) | `crpx_pareto_tail_fit()`, `crpx_normal_shrinkage()` |

## Linear algebra

Use `crpx_lstsq()` for full-rank least squares. Pass a flat row-major array with one row per observation. This function fits an intercept and slope to three observations. The caller provides two doubles for the result.

```c
#include <curupixa/core.h>

crpx_status fit_line (double beta[2])
{
  const double design[] = {1, -1,  1, 0,  1, 1};
  const double response[] = {0, 0, 6};
  /* With columns (1, x) the fitted coefficients are (2, 3). */
  return crpx_lstsq (design, 3, 2, response, beta);
}
```

`crpx_svd_array()` computes a thin Jacobi decomposition in caller buffers. For an owned result use `crpx_matrix_from_array()`, `crpx_svd_decompose()` and `crpx_svd_reconstruct()`. The singular values, left vectors and transposed right vectors are borrowed from the result. Release it with `crpx_svd_free()` and the matrix with `crpx_matrix_free()`.

For element access use `crpx_matrix_get()` and `crpx_matrix_set()` or borrow the row-major buffer through `crpx_matrix_const_data()`. `crpx_matrix_transpose()` returns an owned matrix. `crpx_matrix_multiply_vector()` applies the matrix to a vector. Inspect the decomposition with `crpx_svd_singular_values()`, `crpx_svd_left_vectors()` and `crpx_svd_right_vectors_transposed()`.

Use `crpx_sparse_matrix_from_dense()` to compress a dense matrix. `crpx_sparse_matrix_offsets()` gives the column boundaries into `crpx_sparse_matrix_row_indices()` and `crpx_sparse_matrix_values()`. For sparse matrix-vector products use `crpx_sparse_matrix_multiply_vector()` on compressed columns. `crpx_svd_decompose_sparse()` materialises a dense matrix, so budget storage for every entry. Release the original with `crpx_sparse_matrix_free()`. For $m\ge n$, dense QR and each full one-sided Jacobi sweep cost $O(mn^2)$.

The array API reads finite observation-by-variable matrices and writes results on success. QR rejects dependent columns. SVD reports completed sweeps and the maximum correlation encountered between resolved columns. Its dimensionless stopping criterion deflates directions below four machine epsilons times the scaled input Frobenius norm. This avoids stalls on subnormal residuals while preserving uniformly tiny well-conditioned inputs. For large dense problems, benchmark these kernels against BLAS/LAPACK on representative matrices.

### Non-negative least squares

Use `crpx_nnls(A, m, n, y, x)` to minimise $\|Ax-y\|_2^2$ with every coefficient $x_j\geq 0$. The dimensions and rank requirements match `crpx_lstsq()`. Both solvers require finite inputs and $m\geq n>0$ with independent columns. They write the result only on success.

```c
#include <curupixa/core.h>

crpx_status fit_nonnegative_line (double coefficients[2])
{
  /* The first column fits an intercept. Both coefficients must be nonnegative. */
  const double design[] = {1,0, 1,1, 1,2};
  const double response[] = {3,2,1};
  return crpx_nnls (design, 3, 2, response, coefficients);
}
```

Ordinary least squares gives intercept 3 and slope −1. Constraining the slope to zero requires refitting the intercept to the mean, 2. Simply clipping the slope leaves twice the optimal residual sum of squares in this example. The same distinction matters when [fitting non-negative branches](rooting.md#assigning-branch-lengths).

Both solvers first reduce the design by column-pivoted Householder QR. A feasible ordinary fit also solves NNLS. Otherwise the Lawson–Hanson active set starts at zero. For residual $r=y-Ax$, optimality requires $A_j^T r=0$ on positive coefficients and $A_j^T r\leq0$ at zero. A positive violation scaled by the column norm admits a variable. When a trial crosses zero, move to the first boundary and refit the remaining free variables. Givens rotations update the triangular system after each change.

QR takes $O(mn^2)$ time and $O(mn)$ scratch space. Each active-set update takes $O(n^2)$ time. After $3n^2$ restricted solves without convergence the function returns `CRPX_ERROR_CONVERGENCE`. `CRPX_ERROR_RANK` indicates a numerically dependent design. See [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) for the numerical tolerances.

- [Lawson and Hanson (1995), *Solving Least Squares Problems*](https://doi.org/10.1137/1.9781611971217), Chapter 23. Active sets and orthogonal transformations for NNLS.

## Finite Markov chains

Use `crpx_ctmc_new()` to prepare a continuous-time Markov chain on $K$ states ($1\le K\le512$). Supply a finite, row-major generator $Q$. Each off-diagonal entry $q_{ij}\ge0$ gives the transition rate from state $i$ to state $j$ per unit time. The diagonal equals the negative sum of outgoing rates. The constructor accepts rounding residuals up to $10^{-12}$ times the row's absolute sum and recomputes the diagonal. Absorbing states, irreversible transitions and disconnected classes are allowed.

```c
#include <curupixa/core.h>

crpx_status probability_in_state_one (double time, double answer[2])
{
  const double q[] = {-2, 2,  1, -1};
  const double indicator[] = {0, 1};
  crpx_ctmc *chain = NULL;
  crpx_status status = crpx_ctmc_new (2, q, &chain);
  /* At fixed time t, answer[i] is Pr(X(t) = 1 | X(0) = i). */
  if (status == CRPX_OK)
    status = crpx_ctmc_apply (chain, time, false, false, indicator, answer);
  crpx_ctmc_free (chain);
  return status;
}
```

For fixed duration $t$, `crpx_ctmc_apply()` evaluates $P x$ with $P=\exp(tQ)$. Set `transpose=true` for $P^\top x$, for example to advance a column of initial state probabilities. Set `exponential=true` to average transitions over an exponential duration with mean $t$, giving $P=(I-tQ)^{-1}$. Both require finite $t\ge0$ and give the identity at zero. Use `crpx_ctmc_generator_apply()` for $Qx$, including $Q(Px)$ for the fixed-time derivative. These products accept finite signed vectors and permit in-place operation. Use `crpx_ctmc_transition()` for the complete row-major $P$ when many inputs share the same duration.

Preparation copies $Q$ in $O(K^2)$ time and space. Share the result across readers and call `crpx_ctmc_free()` after the last use. `crpx_ctmc_generator()` borrows the retained matrix. `crpx_ctmc_states()` and `crpx_ctmc_nonzeros()` return $K$ and the count $E$ of positive off-diagonal rates. Invalid rates return `CRPX_ERROR_INVALID_ARGUMENT`, excessive dimensions `CRPX_ERROR_OUT_OF_RANGE` and overflow of time times the largest exit rate `CRPX_ERROR_OVERFLOW`. Use results only on success.

### Computation and approximation

Uniformisation writes the fixed-time transition as a weighted sum of powers of $B=I+Q/\nu$, where $\nu=\max_i(-q_{ii})$. The weights are Poisson probabilities with mean $\mu=t\nu$. A zero generator gives the identity. Each vector term takes $O(K+E)$ work and $O(K)$ scratch, using compressed columns for sparse chains. The ordinary product splits long durations into intervals with $\mu\le64$. It tests convergence entry by entry to preserve small probabilities along paths that require many transitions. Very small products can still underflow. For $\mu>2048$ it builds the full matrix. Matrix evaluation scales the mean down to at most one, sums the series and squares back to the requested duration. Each squaring costs $O(K^3)$ and uses $O(K^2)$ scratch.

When very small probabilities matter, `crpx_ctmc_apply_log()` evaluates $\log(Px)$ directly from natural logarithms of nonnegative components of $x$. Pass `-INFINITY` for exact zeros. For a one-way unit-rate chain starting at zero with more than 180 available jumps, the log probability of state 180 at time one is $-1-\log(180!)$. Its exponential underflows in double precision. The log product recovers the finite value in either direction. This fallback accepts fixed durations with $\mu\le2048$, uses $O(K)$ scratch and evaluates at most $K+256$ terms per interval of mean at most 64.

The log product accumulates terms with log-sum-exp. Once every reachable state has appeared, a bound on the Poisson tail controls the error relative to the smallest positive output. A second bound handles exceptionally rare paths. Erasing cycles in a walk of $k$ jumps leaves a simple path of length $l\le K-1$. Its jumps occupy at most $\binom{k}{l}$ possible sets of positions. Each intervening return probability is at most one. Including the Poisson weights, the total contribution relative to that simple path is at most $\mu^{k-l}/(k-l)!$. For the first omitted term $j\ge K$, summing over all simple paths bounds the relative remainder by $\sum_{h\ge j-K+1}\mu^h/h!$. Either bound below machine epsilon suffices in exact arithmetic. Floating-point errors accumulate separately.

For an explicit speed–accuracy trade-off at $\mu\le64$, `crpx_ctmc_apply_truncated()` takes a tolerance from `DBL_EPSILON` inclusive to one exclusive. If the first omitted weight is $w_j$ and $j+1>\mu$, the omitted weight is at most $w_j/(1-\mu/(j+1))$ by the decreasing Poisson ratios. The returned bound times $\|x\|_\infty$ bounds the absolute truncation error in infinity norm. Use the one-norm for both quantities with transposed products. These bounds exclude floating-point rounding. Truncation may give zero for possible events, which can invalidate a log likelihood.

For exponential durations a tridiagonal generator permits linear-time elimination for each vector product. General chains with $K\ge32$ and $\mu\le1$ use geometric weights $\mu^j/(1+\mu)^{j+1}$ in the same vector recurrence. Other cases form the dense inverse by elimination in $O(K^3)$ time. Computing pivots from the remaining rates and row sums avoids subtraction of nearly equal diagonal updates.

### Gamma-distributed durations

Use `crpx_ctmc_transition_gamma()` when the elapsed time $T$ has mean $t$ and shape $a$. The two-state example returns all four transition probabilities averaged over a gamma distribution with mean 0.2 and shape 2. In particular, `p[1]` is the probability of ending in state one given a start in state zero.

```c
#include <curupixa/core.h>

crpx_status average_transitions (double p[4])
{
  const double q[] = {-2, 2,  1, -1};
  crpx_ctmc *chain = NULL;
  crpx_status s = crpx_ctmc_new (2, q, &chain);
  /* Times have the same units as the reciprocal of each rate in q. */
  if (!s) s = crpx_ctmc_transition_gamma (chain, 0.2, 2, p, 4);
  crpx_ctmc_free (chain);
  return s;
}
```

Supply finite $a>0$, finite $t\ge0$ and space for $K^2$ doubles in row-major order. The gamma scale is $b=t/a$ and the variance is $t^2/a$. The Laplace transform gives $E[\exp(TQ)]=(I-bQ)^{-a}$. At zero mean the result is the identity. At shape one the exponential-duration calculation applies. As $a$ increases at fixed mean the transition approaches $\exp(tQ)$. Read the output only after success. Time-rate products and scales outside the working range can give `CRPX_ERROR_OVERFLOW`.

For integer shapes the sum of independent exponential durations gives the required gamma law. Binary powering of the exponential transition takes $O(\log a)$ matrix products. The general method mixes the uniformisation probabilities over gamma time. The count then has negative-binomial weights with $z=b\nu$, $w_0=(1+z)^{-a}$ and $w_j/w_{j-1}=z(a+j-1)/(j(1+z))$. The transition is the sum of $w_j B^j$. This construction applies to directed processes and absorbing states.

For rapid convergence each series uses mean count and scale at most one. Halving the shape at fixed scale permits recovery by matrix squaring. To double the scale, write $R_b=(I-bQ)^{-1}$ and use $R_{2b}^a=(2I-R_b)^{-a}R_b^a$. The first factor has the same negative-binomial expansion with step matrix $R_b$ and $z=1$. The number of scale and shape reductions grows logarithmically. Each initial term costs $O(K(K+E))$ for $E$ positive rates, and each dense product costs $O(K^3)$. The calculation uses $O(K^2)$ scratch. Broad duration distributions can require many dense products, so retain the matrix when reusing its parameters. All calculations use ordinary double probabilities subject to rounding and underflow.

### Timing and references

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/ctmc.c) compares complete matrices and single products at $t=0.5$ for 20, 61, 128 and 512 states. At 512 states, moving only to adjacent states at rate 0.5 each, a positive vector took 41 µs at fixed time and 12 µs for exponential durations. A fixed-time indicator vector took 269 µs because distant states require more terms. At tolerance $10^{-6}$ the latter took 13 µs with maximum absolute error $1.7\times10^{-8}$. For a dense chain with off-diagonal rates $1/511$, the positive fixed-time product took 1.13 ms. The log product took 7.43 ms for the adjacent-state indicator and 79.2 ms for the dense positive vector. These calls used no heap allocations after preparation.

[Saved measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/ctmc.tsv) give per-call CPU times across five blocks on one AMD EPYC 9V74 core, allocation requests and total requested bytes on warm-up. The log products were timed in a second run on the same machine. Errors compare matrix row sums with one and vector outputs with explicit matrix products. For the log product this comparison exponentiates the result. The [unit tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_ctmc.c) also compare log probabilities directly with Poisson values below the floating-point range. Preparation checks successful construction. Reproduce from the repository root with GCC 14.2 and GNU ld on Linux, choosing an available CPU.

```sh
gcc -O3 -std=c17 -Iinclude -Iinclude/curupixa benchmarks/ctmc.c src/ctmc.c src/status.c \
  -lm -Wl,--wrap=malloc,--wrap=calloc -o /tmp/chains
taskset -c 0 /tmp/chains
```

- Jensen (1953), *Markoff chains as an aid in the study of Markoff processes*, Skandinavisk Aktuarietidskrift 36, 87–91. Uniformisation of a continuous-time chain.
- Norris (1997), *Markov Chains*, Cambridge University Press. Continuous-time transition semigroups and exponential holding times.
- Higham (2008), *Functions of Matrices*, SIAM. Matrix powers, analytic functions and scaling by squaring.
- Johnson, Kemp and Kotz (2005), *Univariate Discrete Distributions*, third edition, Wiley. The negative-binomial law as a gamma mixture of Poisson counts.

## Covariance and regression

Given a positive definite covariance $C$, `crpx_covariance_new()` computes its Cholesky factor in cubic time and quadratic space. Reuse the factor in `crpx_covariance_solve()` or fit $y\sim N(X\beta,\sigma^2 C)$ by whitening and Householder QR. Include the intercept as a design column. For $n>p>0$ observations and predictors, the variance estimate under maximum likelihood is $\mathrm{RSS}/n$ and the restricted maximum likelihood estimate is $\mathrm{RSS}/(n-p)$.

```c
#include <curupixa/core.h>

crpx_status fit_gls (const crpx_covariance *factor, const double *x, const double *y,
                     crpx_regression_result **fit)
{
  crpx_regression_workspace *work = NULL;
  *fit = NULL;
  crpx_status status = crpx_regression_workspace_new (&work);
  /* Two columns in x, REML enabled. Reuse work inside a loop over responses. */
  if (status == CRPX_OK) status = crpx_gaussian_regression (factor, x, 2, y, true, work, fit);
  crpx_regression_workspace_free (work);  /* *fit owns its coefficients. */
  return status;
}
```

Read `fit->coefficients`, `fit->coefficient_covariance` and `fit->log_likelihood` before `crpx_regression_result_free(fit)`. The Gaussian routines retain the triangular factor of the whitened design for coefficient covariance and restricted maximum likelihood (REML). A singular design returns `CRPX_ERROR_INVALID_ARGUMENT`. Zero residual variation gives a boundary fit.

`crpx_gaussian_prediction_new()` prepares conditional prediction and `crpx_gaussian_predict()` evaluates it. For a binary response use `crpx_logistic_mixed_fit()`, an approximate penalised quasi-likelihood fit. Release independent results and factors with `crpx_gaussian_prediction_free()`, `crpx_logistic_result_free()` and `crpx_covariance_free()`. See [phylogenetic regression](traits.md#continuous-traits-and-regression) for constructing covariance from a tree.

## Empirical statistics

For a generalised Pareto tail, pass `crpx_pareto_tail_fit()` an explicit threshold and a minimum of at least 20 observations strictly above it. The fit uses probability-weighted moments and requires variation among the excesses. A fitted shape of one or more implies an infinite mean and is rejected. For a value at or above the threshold, `crpx_pareto_tail_probability()` returns the estimated upper-tail probability and its logarithm, including the estimated probability of exceeding the threshold. A negative shape gives a finite endpoint. Above it the model assigns probability zero. Calibration depends on the threshold and tail model.

For empirical Bayes shrinkage, supply `crpx_normal_shrinkage()` with effect estimates and positive standard errors. The working likelihood treats features as independent normal observations. Start the centred-normal prior scale grid at zero for a point mass, then supply strictly increasing positive scales. The Dirichlet count `null_weight` for the point mass gives unpenalised fitting at 1 and favours the null at 10.

Expectation maximisation estimates mixture weights. Inspect `converged` even on success, as the last iterate is available at the iteration limit. The result owns posterior means, standard deviations, local false-sign rates and local false-discovery rates. Release it with `crpx_shrinkage_free()`. Scratch storage per call grows linearly with the sum of feature and grid counts.

- [Hosking and Wallis (1987)](https://doi.org/10.2307/1269343). Generalised Pareto fitting by probability-weighted moments.
- [Stephens (2017)](https://doi.org/10.1093/biostatistics/kxw041). Unimodal shrinkage and local false-sign rates.
