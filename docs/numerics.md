# Numerics and statistics

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Least squares and SVD](#linear-algebra) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_lstsq()`, `crpx_svd_array()` |
| [Non-negative least squares](#non-negative-least-squares) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_nnls()` |
| [Dense and sparse matrices](#linear-algebra) | [svd.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/svd.h) | `crpx_matrix_from_array()`, `crpx_sparse_matrix_new()`, `crpx_svd_decompose()` |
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
