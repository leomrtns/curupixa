# Numerics and statistics

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Use a flat array of doubles for a single fit or prepare a reusable object for repeated calculations. Store matrix entries row by row. For example, element $(i,j)$ of an array with $n$ columns is `a[i*n+j]`, counting from zero. Use separate input and output buffers unless a function explicitly permits overlap.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Least squares and SVD](#linear-algebra) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_least_squares_solve()`, `crpx_svd_decompose_array()` |
| [Non-negative least squares](#non-negative-least-squares) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_least_squares_solve_nonnegative()` |
| [Dense and sparse matrices](#linear-algebra) | [svd.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/svd.h) | `crpx_matrix_new_from_array()`, `crpx_sparse_matrix_new()`, `crpx_svd_decompose()` |
| [Finite Markov chains](#finite-markov-chains) | [ctmc.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ctmc.h) | `crpx_markov_new()`, `crpx_markov_apply_transition()`, `crpx_markov_compute_transition_matrix()`, `crpx_markov_compute_transition_matrix_gamma()` |
| [Estimate transitions or rates](#estimating-markov-matrices) | [ctmc.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ctmc.h) | `crpx_markov_fit_probabilities_from_pair_counts()`, `crpx_markov_fit_rates_from_jump_counts_and_times()` |
| [Gaussian regression and prediction](#covariance-and-regression) | [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) | `crpx_covariance_new()`, `crpx_gaussian_regression_fit()`, `crpx_gaussian_predict()` |
| [Generalised linear and mixed models](regression.md) | [regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/regression.h) | `crpx_glm_fit()`, `crpx_mixed_plan_new()`, `crpx_mixed_score_at_scales()`, `crpx_mixed_fit()` |
| [Tails and effect shrinkage](#empirical-statistics) | [empirical_statistics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_statistics.h) | `crpx_pareto_tail_fit()`, `crpx_normal_shrinkage_fit()` |

## Linear algebra

For repeated comparisons of directions, call `crpx_normalise_rows(x, n, d, out)` from `numerics.h` on $n$ finite rows of $d$ entries. Each output row is the input divided by its Euclidean norm. Scaling by its largest absolute entry before squaring avoids overflow and underflow of the whole sum. A zero row returns `CRPX_ERROR_INVALID_ARGUMENT` before any output changes. The operation takes $O(nd)$ time and constant scratch space. Supply a separate array or use `out=x` to replace the original values. The [alignment example](affine.md#repeated-vector-comparisons) reuses these rows for cosine scoring.

For low-rank approximation, projections and eigenvectors of a symmetric matrix see [dimensionality reduction](reduction.md). For frequency analysis or similarity at different offsets see [signal transforms](transforms.md).

Use `crpx_least_squares_solve()` to find the coefficients $x$ that minimise the sum of squared residuals $\|Ax-y\|_2^2$. The columns of the design matrix $A$ must be linearly independent. Pass a flat row-major array with one row per observation. This function fits an intercept and slope to three observations. The caller provides two doubles for the result.

```c
#include <curupixa/core.h>

crpx_status fit_line (double beta[2])
{
  const double design[] = {1, -1,  1, 0,  1, 1};
  const double response[] = {0, 0, 6};
  /* With columns (1, x) the fitted coefficients are (2, 3). */
  return crpx_least_squares_solve (design, 3, 2, response, beta);
}
```

A singular value decomposition (SVD) writes a matrix as $A=U\,\mathrm{diag}(s)V^\mathsf{T}$. The non-negative singular values $s$ describe how strongly the matrix stretches each direction. For an $m$ by $n$ matrix, `crpx_svd_decompose_array()` computes the thin decomposition by Jacobi rotations. Provide space for $mr$, $r$ and $rn$ doubles for $U$, $s$ and $V^\mathsf{T}$, respectively, with $r=\min(m,n)$. For an owned result use `crpx_matrix_new_from_array()`, `crpx_svd_decompose()` and `crpx_svd_reconstruct()`. The singular values, left vectors and transposed right vectors are borrowed from the result. Release it with `crpx_svd_free()` and the matrix with `crpx_matrix_free()`.

To allocate a zero-filled matrix use `crpx_matrix_new()`. Query its dimensions with `crpx_matrix_rows()` and `crpx_matrix_columns()`. Use `crpx_matrix_data()` for writable access while you have exclusive use of the matrix. The decomposition retains the input dimensions in `crpx_svd_rows()` and `crpx_svd_columns()`. The number of singular vectors kept by the caller’s choice of truncation is `crpx_svd_rank()`. A retained singular value can be zero.

For element access use `crpx_matrix_get()` and `crpx_matrix_set()` or borrow the row-major buffer through `crpx_matrix_const_data()`. `crpx_matrix_transpose()` returns an owned matrix. `crpx_matrix_multiply_vector()` applies the matrix to a vector. Inspect the decomposition with `crpx_svd_singular_values()`, `crpx_svd_left_vectors()` and `crpx_svd_right_vectors_transposed()`.

Use `crpx_sparse_matrix_new_from_dense()` to keep entries whose absolute value exceeds the supplied tolerance. To recover a dense copy with zeros in the omitted cells, call `crpx_matrix_new_from_sparse()` and release the copy with `crpx_matrix_free()`. Use `crpx_sparse_matrix_rows()` and `crpx_sparse_matrix_columns()` for dimensions and `crpx_sparse_matrix_nonzero()` for the number of stored entries. `crpx_sparse_matrix_transpose()` returns an independent matrix, also stored by column.

`crpx_sparse_matrix_offsets()` gives the column boundaries into `crpx_sparse_matrix_row_indices()` and `crpx_sparse_matrix_values()`. For sparse matrix-vector products use `crpx_sparse_matrix_multiply_vector()` on compressed columns. `crpx_svd_decompose_sparse()` materialises a dense matrix, so budget storage for every entry. Release the original with `crpx_sparse_matrix_free()`. For $m\ge n$, a full sweep of one-sided Jacobi rotations over column pairs costs $O(mn^2)$.

The array functions require finite entries. Use numerical results only on success. A least-squares fit with dependent columns gives `CRPX_ERROR_RANK`. The optional SVD report records how many sweeps finished and the largest absolute correlation encountered between non-negligible columns on the last sweep.

During SVD, Curupixá excludes directions with norm at most four times machine epsilon times the Frobenius norm (the square root of the sum of squared entries) of the scaled input. This relative threshold prevents iterations stalling on residuals near the floating-point limit and preserves uniformly tiny, well-conditioned inputs. For large dense problems, compare timings against libraries implementing the Basic Linear Algebra Subprograms (BLAS) and Linear Algebra Package (LAPACK) on representative matrices.

### Non-negative least squares

Use `crpx_least_squares_solve_nonnegative(A, m, n, y, x)` to minimise $\|Ax-y\|_2^2$ with every coefficient $x_j\geq 0$. The dimensions and rank requirements match `crpx_least_squares_solve()`. Both solvers require finite inputs and $m\geq n>0$ with independent columns. They write the result only on success.

```c
#include <curupixa/core.h>

crpx_status fit_nonnegative_line (double coefficients[2])
{
  /* The first column fits an intercept. Both coefficients must be nonnegative. */
  const double design[] = {1,0, 1,1, 1,2};
  const double response[] = {3,2,1};
  return crpx_least_squares_solve_nonnegative (design, 3, 2, response, coefficients);
}
```

Ordinary least squares gives intercept 3 and slope −1. Constraining the slope to zero requires refitting the intercept to the mean, 2. Keeping the original intercept and setting the slope to zero gives a residual sum of squares of $0^2+1^2+2^2=5$. Refitting the intercept reduces this to $1^2+0^2+1^2=2$. The same distinction matters when [fitting non-negative branches](rooting.md#assigning-branch-lengths).

Both solvers use Householder reflections and column pivoting to factor the design into an orthogonal matrix $Q$ and a triangular matrix $R$ (QR factorisation). An ordinary least-squares fit with non-negative coefficients also solves non-negative least squares (NNLS). Otherwise the Lawson–Hanson method starts with all coefficients fixed at zero and progressively releases constraints. For residual $r=y-Ax$, optimality requires $A_j^T r=0$ on positive coefficients and $A_j^T r\leq0$ at zero. When a coefficient fixed at zero violates this condition, the algorithm can release it. It compares violations after dividing by the corresponding column norms. If a trial would make a coefficient negative, the solver moves to the first zero crossing and refits the remaining free variables. Givens rotations update the triangular system after each change.

QR takes $O(mn^2)$ time and $O(mn)$ scratch space. Each active-set update takes $O(n^2)$ time. After $3n^2$ restricted solves without convergence the function returns `CRPX_ERROR_CONVERGENCE`. `CRPX_ERROR_RANK` indicates a numerically dependent design. See [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) for the numerical tolerances.

- [Lawson and Hanson (1995), *Solving Least Squares Problems*](https://doi.org/10.1137/1.9781611971217), Chapter 23. Active sets and orthogonal transformations for NNLS.

## Finite Markov chains

Use `crpx_markov_new()` to prepare a continuous-time Markov chain on $K$ states ($1\le K\le512$). Supply the instantaneous rate matrix $Q$ in row-major order. In continuous-time Markov theory this matrix is called the *generator* because it determines the transition probabilities at every duration, $P(t)=\exp(tQ)$. All rates must be finite. Each off-diagonal entry $q_{ij}\ge0$ gives the transition rate from state $i$ to state $j$ per unit time. The diagonal equals the negative sum of outgoing rates. The constructor accepts rounding residuals up to $10^{-12}$ times the row's absolute sum and recomputes the diagonal. Absorbing states, irreversible transitions and disconnected classes are allowed.

```c
#include <curupixa/core.h>

crpx_status probability_in_state_one (double time, double answer[2])
{
  const double q[] = {-2, 2,  1, -1};
  const double indicator[] = {0, 1};
  crpx_markov *chain = NULL;
  crpx_status status = crpx_markov_new (2, q, &chain);
  /* At fixed time t, answer[i] is Pr(X(t) = 1 | X(0) = i). */
  if (status == CRPX_OK)
    status = crpx_markov_apply_transition (chain, time, false, false, indicator, answer);
  crpx_markov_free (chain);
  return status;
}
```

For fixed duration $t$, `crpx_markov_apply_transition()` evaluates $P x$ with $P=\exp(tQ)$. Set `transpose=true` for $P^\top x$, for example to advance a column of initial state probabilities. Set `exponential=true` to average transitions over an exponential duration with mean $t$, giving $P=(I-tQ)^{-1}$. Both require finite $t\ge0$ and give the identity at zero. Use `crpx_markov_apply_rate_matrix()` for $Qx$, including $Q(Px)$ for the fixed-time derivative. These products accept finite signed vectors and permit in-place operation. Use `crpx_markov_compute_transition_matrix()` for the complete row-major $P$ when many inputs share the same duration.

Preparation copies $Q$ in $O(K^2)$ time and space. Share the result across readers and call `crpx_markov_free()` after the last use. `crpx_markov_get_rate_matrix()` borrows the retained matrix. `crpx_markov_state_count()` and `crpx_markov_positive_rate_count()` return $K$ and the count $E$ of positive off-diagonal rates. Invalid rates return `CRPX_ERROR_INVALID_ARGUMENT`, excessive dimensions `CRPX_ERROR_OUT_OF_RANGE` and a duration that overflows when multiplied by the largest exit rate `CRPX_ERROR_OVERFLOW`. Use results only on success.

### Estimating Markov matrices

A pair of observations records the initial and final states. A complete path also records the intermediate states and the time spent in each one. For example, a path $A \to B \to A$ contributes one unchanged pair to the first calculation and two jumps to the second.

| Observations or input | Core function | Result |
| --- | --- | --- |
| Counts of ordered pairs at one interval | `crpx_markov_fit_probabilities_from_pair_counts()` | Transition probabilities $P$ at that interval |
| Jump counts and total time in each state | `crpx_markov_fit_rates_from_jump_counts_and_times()` | Instantaneous rates $Q$ per unit time |
| An existing rate matrix $Q$ | `crpx_markov_new()` | A reusable chain with a private copy of $Q$ |
| A prepared chain | `crpx_markov_get_rate_matrix()` | A read-only pointer to $Q$ valid for the lifetime of the chain |

Both fitting functions take row-major arrays with 1–512 states. Each runs in $O(K^2)$ time with constant scratch and requires an output array of $K^2$ doubles. Use outputs only on success.

For paired observations at a common time interval, count starts in state $i$ and ends in state $j$ as $C_{ij}$. Include unchanged pairs. Maximising $\sum_{ij}C_{ij}\log P_{ij}$ under unit row sums gives $P_{ij}=C_{ij}/\sum_k C_{ik}$. Each row needs positive support. A positive pseudocount adds the same weight to every cell before normalisation and gives a smoothed estimate. Fractional counts may represent weighted observations. The input and output may coincide. For [pair counts and log-odds scores](affine.md#estimating-score-tables) use the same state order in both tables.

For completely observed paths, supply actual jump counts $N_{ij}$ with zero diagonal and the total time $T_i>0$ spent in each state. A path returning to its starting state can contribute several jumps. Conditional on the starting states, the log likelihood up to a constant is
$$
\ell(Q)=\sum_{i\ne j} \big(N_{ij}\log q_{ij}-T_i q_{ij}\big).
$$
Unrestricted maximum likelihood gives $q_{ij}=N_{ij}/T_i$. With fixed positive stationary weights $\pi$ and detailed balance, write $q_{ij}=r_{ij}\pi_j$ and maximise jointly for each unordered pair. This gives $r_{ij}=(N_{ij}+N_{ji})/(T_i\pi_j+T_j\pi_i)$. Each diagonal equals the negative sum of outgoing rates. Supply separate output storage for $Q$.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  /* Six pairs start and end in state zero. Two move from zero to one. */
  double pairs[] = {6,2, 1,3}, p[4];
  crpx_status s = crpx_markov_fit_probabilities_from_pair_counts(2, pairs, 0, p);
  /* Counts of jumps pooled over observed paths, with dwell times in hours. */
  double jumps[] = {0,6, 2,0}, hours[] = {3,1}, pi[] = {0.25,0.75}, q[4];
  if (!s) s = crpx_markov_fit_rates_from_jump_counts_and_times(2, jumps, hours, pi, q);
  if (!s) printf("P(0,1) %.2f, q(0,1) %.2f per hour\n", p[1], q[1]);
  return s != CRPX_OK;
}
```

This gives a probability of 0.25 and a rate of 2.40 per hour for the two separate datasets. Pass `NULL` instead of `pi` for unrestricted rates. Feed the result to `crpx_markov_new()` to evaluate other durations. With tip observations alone, jump counts and dwell times are latent. Fitting $Q$ in that setting requires accounting for unobserved histories. Some transition matrices at a single lag cannot be expressed as $\exp(tQ)$ for any valid rate matrix.

- Anderson and Goodman (1957), [Statistical Inference about Markov Chains](https://doi.org/10.1214/aoms/1177707039), derive transition estimates from observed counts.
- Bladt and Sørensen (2005), [Statistical inference for discretely observed Markov jump processes](https://doi.org/10.1111/j.1467-9868.2005.00508.x), discuss complete-path statistics and missing paths.

### Computation and approximation

To evaluate a continuous-time chain using discrete jumps, Curupixá applies uniformisation. This expresses the fixed-time transition as a weighted sum of powers of $B=I+Q/\nu$, where $\nu=\max_i(-q_{ii})$. The weights are Poisson probabilities with mean $\mu=t\nu$. If all rates are zero, $P(t)$ is the identity. Each vector term takes $O(K+E)$ work and $O(K)$ scratch, using compressed columns for sparse chains. The ordinary product splits long durations into intervals with $\mu\le64$. It tests convergence entry by entry to preserve small probabilities along paths that require many transitions. Very small products can still underflow. For $\mu>2048$ it builds the full matrix. For a full matrix, Curupixá halves the duration until the mean is at most one, sums the series and repeatedly squares the matrix to restore the original duration. Each squaring costs $O(K^3)$ and uses $O(K^2)$ scratch.

When very small probabilities matter, `crpx_markov_apply_transition_log()` evaluates $\log(Px)$ directly from natural logarithms of non-negative components of $x$. Pass `-INFINITY` for exact zeros. For a one-way unit-rate chain starting at zero with more than 180 available jumps, the log probability of state 180 at time one is $-1-\log(180!)$. Its exponential underflows in double precision. The log product recovers the finite value in either direction. This fallback accepts fixed durations with $\mu\le2048$, uses $O(K)$ scratch and evaluates at most $K+256$ terms per interval of mean at most 64.

When probabilities are represented by their logarithms $x_i$, their sum has logarithm $a+\log\sum_i\exp(x_i-a)$ for $a=\max_i x_i$. This calculation (log-sum-exp) keeps the largest exponential at one whenever at least one probability is positive.

Once every reachable state has appeared, a bound on the Poisson tail controls the error relative to the smallest positive output. A second bound handles exceptionally rare paths. Erasing cycles in a walk of $k$ jumps leaves a simple path of length $l\le K-1$. Its jumps occupy at most $\binom{k}{l}$ possible sets of positions. Each intervening return probability is at most one. Including the Poisson weights, the total contribution relative to that simple path is at most $\mu^{k-l}/(k-l)!$. For the first omitted term $j\ge K$, summing over all simple paths bounds the relative remainder by $\sum_{h\ge j-K+1}\mu^h/h!$. Either bound below machine epsilon suffices in exact arithmetic. Floating-point errors accumulate separately.

To stop the series early at $\mu\le64$, `crpx_markov_apply_transition_truncated()` takes a tolerance from `DBL_EPSILON` inclusive to one exclusive. If the first omitted weight is $w_j$ and $j+1>\mu$, the omitted weight is at most $w_j/(1-\mu/(j+1))$ by the decreasing Poisson ratios. The returned bound times $\|x\|_\infty$ bounds the absolute truncation error in infinity norm. Use the one-norm for both quantities with transposed products. These bounds exclude floating-point rounding. Truncation may give zero for possible events, which can invalidate a log likelihood.

For exponential durations a tridiagonal rate matrix permits linear-time elimination for each vector product. General chains with $K\ge32$ and $\mu\le1$ use geometric weights $\mu^j/(1+\mu)^{j+1}$ in the same vector recurrence. Other cases form the dense inverse by elimination in $O(K^3)$ time. Computing pivots from the remaining rates and row sums avoids subtraction of nearly equal diagonal updates.

### Gamma-distributed durations

Use `crpx_markov_compute_transition_matrix_gamma()` when the elapsed time $T$ has mean $t$ and shape $a$. The two-state example returns all four transition probabilities averaged over a gamma distribution with mean 0.2 and shape 2. In particular, `p[1]` is the probability of ending in state one given a start in state zero.

```c
#include <curupixa/core.h>

crpx_status average_transitions (double p[4])
{
  const double q[] = {-2, 2,  1, -1};
  crpx_markov *chain = NULL;
  crpx_status s = crpx_markov_new (2, q, &chain);
  /* Times have the same units as the reciprocal of each rate in q. */
  if (!s) s = crpx_markov_compute_transition_matrix_gamma (chain, 0.2, 2, p, 4);
  crpx_markov_free (chain);
  return s;
}
```

Supply finite $a>0$, finite $t\ge0$ and space for $K^2$ doubles in row-major order. The gamma scale is $b=t/a$ and the variance is $t^2/a$. The Laplace transform gives $E[\exp(TQ)]=(I-bQ)^{-a}$. At zero mean the result is the identity. At shape one the exponential-duration calculation applies. As $a$ increases at fixed mean the transition approaches $\exp(tQ)$. Read the output only after success. Time-rate products and scales outside the working range can give `CRPX_ERROR_OVERFLOW`.

For integer shapes the sum of independent exponential durations gives the required gamma law. Binary powering of the exponential transition takes $O(\log a)$ matrix products. The general method mixes the uniformisation probabilities over gamma time. The count then has negative-binomial weights with $z=b\nu$, $w_0=(1+z)^{-a}$ and $w_j/w_{j-1}=z(a+j-1)/(j(1+z))$. The transition is the sum of $w_j B^j$. This construction applies to directed processes and absorbing states.

For rapid convergence the initial series uses a mean count and dimensionless scale $z$ of at most one. Halving the shape at fixed scale permits recovery by matrix squaring. To double the scale, write $R_b=(I-bQ)^{-1}$ and use $R_{2b}^a=(2I-R_b)^{-a}R_b^a$. The first factor has the same negative-binomial expansion with step matrix $R_b$ and $z=1$. The number of scale and shape reductions grows logarithmically. Each initial term costs $O(K(K+E))$ for $E$ positive rates, and each dense product costs $O(K^3)$. The calculation uses $O(K^2)$ scratch. Broad duration distributions can require many dense products, so retain the matrix when reusing its parameters. All calculations use ordinary double probabilities subject to rounding and underflow.

### Timing and references

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/ctmc.c) compares complete matrices and single products at $t=0.5$ for 20, 61, 128 and 512 states. At 512 states, moving only to adjacent states at rate 0.5 each, a positive vector took 41 µs at fixed time and 12 µs for exponential durations. A fixed-time indicator vector took 269 µs because distant states require more terms. At tolerance $10^{-6}$ the latter took 13 µs with maximum absolute error $1.7\times10^{-8}$. For a dense chain with off-diagonal rates $1/511$, the positive fixed-time product took 1.13 ms. The log product took 7.43 ms for the adjacent-state indicator and 79.2 ms for the dense positive vector. These calls used no heap allocations after preparation.

[Saved measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/ctmc.tsv) give per-call CPU times across five blocks on one AMD EPYC 9V74 core, allocation requests and total requested bytes on warm-up. The log products were timed in a second run on the same machine. Errors compare matrix row sums with one and vector outputs with explicit matrix products. For the log product this comparison exponentiates the result. The [unit tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_ctmc.c) also compare log probabilities directly with Poisson values below the floating-point range. Preparation checks successful construction. Reproduce from the repository root with GCC 14.2 and GNU ld on Linux, choosing an available CPU.

```sh
gcc -O3 -std=c17 -Iinclude -Iinclude/curupixa tests/benchmarks/ctmc.c src/ctmc.c src/status.c \
  -lm -Wl,--wrap=malloc,--wrap=calloc -o /tmp/chains
taskset -c 0 /tmp/chains
```

- Jensen (1953), *Markoff chains as an aid in the study of Markoff processes*, Skandinavisk Aktuarietidskrift 36, 87–91. Uniformisation of a continuous-time chain.
- Norris (1997), *Markov Chains*, Cambridge University Press. Continuous-time transition semigroups and exponential holding times.
- Higham (2008), *Functions of Matrices*, SIAM. Matrix powers, analytic functions and scaling by squaring.
- Johnson, Kemp and Kotz (2005), *Univariate Discrete Distributions*, third edition, Wiley. The negative-binomial law as a gamma mixture of Poisson counts.

## Covariance and regression

Use generalised least squares when observations have unequal variances or correlated errors. Write the model as $y\sim N(X\beta,\sigma^2 C)$ with a known positive definite covariance structure $C$. For $n$ observations, `crpx_covariance_new()` factors $C=LL^\mathsf{T}$ with $L$ lower triangular (Cholesky factorisation), using cubic time and quadratic space. Reuse the factor with `crpx_covariance_solve()` for linear systems or with `crpx_gaussian_regression_fit()` for fitting.

The regression applies $L^{-1}$ to the response and each design column (whitening), then solves the resulting ordinary least-squares problem by Householder QR. Include a column of ones to fit an intercept. Let RSS denote the sum of squared residuals after whitening. For $n>p>0$ observations and predictors, the maximum likelihood variance estimate is $\mathrm{RSS}/n$. Restricted maximum likelihood (REML) gives $\mathrm{RSS}/(n-p)$.

```c
#include <curupixa/core.h>

crpx_status fit_gls (const crpx_covariance *factor, const double *x, const double *y,
                     crpx_regression_result **fit)
{
  crpx_regression_workspace *work = NULL;
  *fit = NULL;
  crpx_status status = crpx_regression_workspace_new (&work);
  /* Two columns in x, REML enabled. Reuse work inside a loop over responses. */
  if (status == CRPX_OK) status = crpx_gaussian_regression_fit (factor, x, 2, y, true, work, fit);
  crpx_regression_workspace_free (work);  /* *fit owns its coefficients. */
  return status;
}
```

Read `fit->coefficients`, `fit->coefficient_covariance` and `fit->log_likelihood` before `crpx_regression_result_free(fit)`. The Gaussian routines retain the triangular factor of the whitened design for coefficient covariance and restricted maximum likelihood. A singular design returns `CRPX_ERROR_INVALID_ARGUMENT`. Zero residual variation gives variance zero and log likelihood `+INFINITY`.

`crpx_gaussian_prediction_new()` prepares conditional prediction and `crpx_gaussian_predict()` evaluates it. For logistic regression, random slopes and estimation of variance components see [generalised linear and mixed models](regression.md). For a binary response with a fixed random-effect covariance, `crpx_logistic_mixed_fit_pql()` provides a penalised quasi-likelihood approximation. Release independent results and factors with `crpx_gaussian_prediction_free()`, `crpx_logistic_result_free()` and `crpx_covariance_free()`. See [phylogenetic regression](traits.md#continuous-traits-and-regression) for constructing covariance from a tree.

## Empirical statistics

To estimate the probability of observations beyond a high threshold, fit a generalised Pareto distribution to the amounts by which observations exceed the threshold. Pass `crpx_pareto_tail_fit()` an explicit threshold and a minimum of at least 20 observations strictly above it. The fit uses probability-weighted moments and requires variation among the excesses. A fitted shape of one or more implies an infinite mean and is rejected. For a value at or above the threshold, `crpx_pareto_tail_probability()` returns the estimated upper-tail probability and its logarithm, including the estimated probability of exceeding the threshold. A negative shape gives a finite endpoint. Above it the model assigns probability zero. Calibration depends on the threshold and tail model.

Use empirical Bayes shrinkage to adjust uncertain effect estimates towards zero. Supply `crpx_normal_shrinkage_fit()` with effect estimates and positive standard errors. The working likelihood treats features as independent normal observations. Model the effects as a mixture of centred normal distributions. The first standard deviation must be zero, allowing an effect to be exactly zero. Supply the remaining positive standard deviations in strictly increasing order. The parameter `null_weight` controls the Dirichlet prior on the mixture weight at zero. A value of 1 gives unpenalised fitting. A value of 10 favours a larger proportion of zero effects.

Expectation maximisation estimates mixture weights. Inspect `converged` even on success, as the last iterate is available at the iteration limit. The result owns posterior means, standard deviations, local false-sign rates and local false-discovery rates. The local false-sign rate is the smaller of the posterior probabilities of a non-positive and a non-negative effect. The local false-discovery rate is the posterior probability of an exactly zero effect. Release it with `crpx_shrinkage_result_free()`. Scratch storage per call grows linearly with the sum of feature and grid counts.

- [Hosking and Wallis (1987)](https://doi.org/10.2307/1269343). Generalised Pareto fitting by probability-weighted moments.
- [Stephens (2017)](https://doi.org/10.1093/biostatistics/kxw041). Unimodal shrinkage and local false-sign rates.
