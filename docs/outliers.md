# Outliers and distribution changes

[Core](core.md) · Include [`<curupixa/outliers.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/outliers.h) or `<curupixa/core.h>` and link `curupixa::core`.

Choose the population to compare against first. To describe an unusual member of a sample, include it in the analysis and state how you handled its own contribution. For a new observation, fit on a separate reference and keep that reference fixed. To compare two populations, use both samples together.

| What do you have? | Where to start |
| --- | --- |
| Pairwise distances or a distance callback | [Neighbour scores and prediction](graphs.md#neighbour-scores-and-prediction), including local outlier factor (LOF) and reverse neighbours |
| An existing density hierarchy | [GLOSH scores](graphs.md#hdbscan) from HDBSCAN* |
| One or more measurements per observation | [Robust scales and projections](#robust-scales-and-projections), [covariance and principal components](#covariance-and-principal-components) or [isolation forest](#isolation-forest) |
| Held-out reference scores | [Calibrating a score](#calibrating-a-score) |
| Two samples | [Distribution changes](#distribution-changes) |

Matrices have one row per observation, in contiguous row-major order. Supply finite inputs and disjoint buffers. Constructors copy the data they need. Share fitted references read-only and give each worker separate outputs, scratch and random streams. Check the returned status before reading results. Invalid shapes, non-finite data, allocation failure and numerical failures have distinct [status codes](README.md#api-conventions) where specified in the header.

## Robust scales and projections

Compare a query with a fixed reference sample, one variable or projection at a time. For each direction use the reference median and the median absolute deviation (MAD). The signed modified score is $0.67449(x-\mathrm{median})/\mathrm{MAD}$. The constant makes the scale comparable to a standard deviation for normal data. The signed `iqr_excess` measures how far the value lies outside the central half of the sample in units of the interquartile range (IQR). A magnitude above 1.5 therefore crosses the usual boxplot fence. Quantiles interpolate at zero-based position $(n-1)p$. A zero scale gives zero for zero displacement and signed infinity otherwise.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  const double training[] = {1,2, 2,2, 3,2, 4,2, 5,2}, query[] = {4,2};
  crpx_projection_reference *ref = NULL;
  crpx_projection_score axis[2];
  crpx_projection_summary result;
  /* NULL uses the two columns directly. Fit once for any number of queries. */
  crpx_status s = crpx_projection_reference_new (training, 5, 2, NULL, 2, &ref);
  if (!s) s = crpx_projection_score_query (ref, query, axis, &result);
  if (!s) printf ("%zu at or above 4, depth %.2f\n", axis[0].upper, result.depth);
  crpx_projection_reference_free (ref);
  return s != CRPX_OK;
}
```

Two reference observations have a first coordinate of at least four. The minimum inclusive tail fraction, or depth along the supplied directions, is 2/5. Each observation tied with the query counts towards both tails. For a contrast such as $x_1-x_2$, pass the row `{1,-1}` and count 1. With several directions the maximum absolute modified score approximates Stahel–Donoho outlyingness up to scale. The minimum depth bounds Tukey half-space depth from above. Oblique directions can reveal unusual combinations of ordinary measurements.

For empirical cumulative distribution outlier detection (ECOD), `left` and `right` sum the negative natural logarithms of the lower and upper tail fractions respectively. The third sum, `skew`, uses the upper tail for positive empirical skew and the lower for negative skew. Here a numerically zero third moment uses the more extreme tail. `ecod` is the largest of these sums. This convention for zero skew and a fixed reference matter when comparing implementations. An empty tail gives infinity. Inspect individual counts to locate the responsible measurements. Repeated or correlated measurements can increase the score together.

For histogram scoring, call `crpx_projection_histogram_score(ref, query, bins, &score)`. For a bin containing $c$ of $n$ observations and width $w$, the contribution is $-\log(c/(nw))$. Bins are equally wide over the observed range, closed on the left, with the maximum included. Average over varying directions. A matching constant contributes nothing and all matching constants give zero. Empty bins and values outside the range give infinity. This variant of lightweight online detector of anomalies (LODA) uses caller-supplied projections, a fixed sample and a chosen bin count. It reuses ranks, so you can change the number of bins between calls. Rescale directions consistently when comparing scores.

For $m$ directions, $p$ columns and $n$ reference rows, preparation costs $O(mn(p+\log n))$ and retains $O(m(n+p))$ values. A query costs $O(m(p+\log n))$. On the original columns the projection cost falls from $O(p)$ to constant per direction.

For two alternative scales call `crpx_robust_scales(x, n, &qn, &sn)` on one column with $n\ge2$. Put $h=\lfloor n/2\rfloor+1$. The first result is 2.21914446 times the $\binom h2$-th smallest absolute difference over distinct unordered pairs. The second is 1.1926 times the lower median over observations of their upper median distances to all observations, including themselves. Both use asymptotic normal scaling and omit small-sample corrections. The implementation sorts one copy and uses $O(n)$ storage. Finding the inner medians by binary search costs $O(n\log n)$ overall. Selecting the pair difference uses repeated passes over sorted rows of the implicit triangle. Each pass costs at most $O(n\log n)$ and discards at least half the remaining entries of at least half the active rows.

## Covariance and principal components

See [dimensionality reduction](reduction.md) to project a matrix, reconstruct observations or inspect the fitted axes with the same principal component reference.

Use squared Mahalanobis distance when departures along correlated measurements should count less than departures across them. With covariance $C=LL^T$, solve $Lz=x-\bar x$ and return $z^Tz$. The optional Gaussian log density includes the normalising constant and log determinant. You can reuse a supplied [covariance factor](numerics.md) or estimate one from a training sample.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  const double x[] = {1,0, 2,0, 3,0}, query[] = {4,3};
  double mean[2], work[2], squared, coordinate[1], t2, residual;
  crpx_covariance *c = NULL;
  crpx_pca_reference *pc = NULL;
  /* The second variable is constant. Add one variance unit to each diagonal. */
  crpx_status s = crpx_sample_covariance_new (x, 3, 2, 0, 1, mean, &c);
  if (!s) s = crpx_mahalanobis_squared (c, mean, query, work, &squared, NULL);
  /* Keep one principal component and measure variation orthogonal to it too. */
  if (!s) s = crpx_pca_reference_new (x, 3, 2, 1, &pc);
  if (!s) s = crpx_pca_score_query (pc, query, coordinate, &t2, &residual);
  if (!s) printf ("Mahalanobis squared %.1f, T squared %.1f, residual %.1f\n", squared, t2, residual);
  crpx_pca_reference_free (pc);
  crpx_covariance_free (c);
  return s != CRPX_OK;
}
```

The three scores are 11, 4 and 9. The sample covariance divides by $n-1$. Shrinkage $s$ multiplies off-diagonals by $1-s$, then the ridge adds to the diagonal. Choose units before setting the ridge. A positive definite matrix is required. For input variance $C_{jj}$, the factorisation is treated as singular when $L_{jj}^2\le p\,\mathrm{DBL\_EPSILON}\,C_{jj}$. Translate measurements with very large offsets before using a double-precision mean to score small deviations. Fitting costs $O(np^2+p^3)$ and scoring costs $O(p^2)$. Covariance and mean estimates can themselves change substantially in the presence of extreme observations.

Principal component analysis (PCA) uses the [thin singular value decomposition](numerics.md) of the centred matrix without rescaling. For $r$ retained positive variances, the coordinates $z_i$ are projections on the corresponding right singular vectors. The sum $T^2=\sum_i z_i^2/(\sigma_i^2/(n-1))$ uses singular values $\sigma_i$. The squared residual measures the part outside the retained subspace. Fitting takes $O(np\min(n,p))$ per Jacobi sweep, with $O(rp)$ retained storage and scoring time. A null retained direction returns `CRPX_ERROR_RANK`.

For multimodal samples, `crpx_gaussian_kernel_log_density(distances, n, p, bandwidth, &log_density)` needs Euclidean distances from the query to all $n$ reference observations in $p$ dimensions. It computes the natural log of the average of $(2\pi h^2)^{-p/2}\exp(-d_i^2/(2h^2))$ for bandwidth $h>0$ using a shifted exponential sum in $O(n)$ time. Omit self for leave-one-out comparisons. The density depends on the measurement units and bandwidth.

## Isolation forest

An observation isolated after few random cuts receives a high score. Fit one forest to the rows of the reference sample. Reuse its cuts for each new query. Randomness enters only when fitting the forest.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  const double x[] = {0,0,0,0,0,1};
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 17, 2); /* Seed and independent job identifier. */
  crpx_isolation_forest *forest = NULL;
  crpx_status s = crpx_isolation_forest_new (x, 6, 1, 4, 32, &rng, &forest);
  for (size_t i = 0; !s && i < 6; ++i) {
    double score;
    s = crpx_isolation_forest_score_query (forest, x + i, NULL, &score);
    if (!s) printf ("%zu %.4f\n", i, score); /* The final point scores highest. */
  }
  crpx_isolation_forest_free (forest);
  return s != CRPX_OK;
}
```

Each tree uses $b$ observations sampled without replacement. At each node choose uniformly among varying columns, then cut uniformly between the observed extremes. Stop at depth $\lceil\log_2 b\rceil$ or when all remaining rows agree. A leaf of size $m$ adds the expected search length $c(m)=2\sum_{i=2}^m 1/i$ to its depth. For mean adjusted depth $\bar d$, the score is $2^{-\bar d/c(b)}$. A constant sample gives 0.5. With $T$ trees, training costs $O(np+Tpb\log b)$ and retains $O(Tb)$ nodes. A query takes $O(p+T\log b)$ including input validation.

Supply `leaf_ids[T]` instead of `NULL` for the partition label from each tree. To [compare repeated partitions](partitions.md#matching-and-repeated-partitions), put query $i$'s label for tree $t$ at `labels[t*n+i]`. The resulting dissimilarity is the fraction of trees separating each pair. For single queries keep only their labels to avoid allocating a complete matrix.

## Calibrating a score

For a measure where larger values are more unusual, fit the model first. Score a separate calibration sample and each future query the same way. The split conformal upper tail is $(1+\#\{s_i\ge s\})/(n+1)$. Ties count conservatively. A false alarm bound at a chosen level requires exchangeability of calibration and future observations conditional on training. Reusing the calibration set for model selection or ignoring relatedness between samples can violate that assumption.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  double scores[] = {1, 2, 2, 5}, tail;
  crpx_conformal_reference *c = NULL;
  crpx_status s = crpx_conformal_reference_new (scores, 4, &c);
  if (!s) s = crpx_conformal_upper_tail (c, 2, &tail);
  if (!s) printf ("Upper tail %.2f\n", tail); /* Three scores tie or exceed 2, giving 4/5. */
  crpx_conformal_reference_free (c);
  return s != CRPX_OK;
}
```

Sorting takes $O(n\log n)$ time and $O(n)$ storage. Each query takes $O(\log n)$ time. Infinite scores are accepted and NaNs are rejected. The smallest possible result is $1/(n+1)$.

## Distribution changes

For univariate samples, measure the maximum absolute difference between empirical cumulative distribution functions (Kolmogorov–Smirnov distance), its integrated absolute value (Wasserstein-1) and twice the integrated squared difference (energy distance). Sorting followed by a merge at distinct observations takes $O((n+m)\log(n+m))$ time and linear scratch.

```c
#include <curupixa/core.h>
#include <math.h>
#include <stdio.h>

/* A pooled index addresses the first sample followed by the second. */
static crpx_status distance (void *data, size_t i, size_t j, double *value)
{
  const double *x = data;
  *value = fabs (x[i] - x[j]);
  return CRPX_OK;
}

int main (void)
{
  double x[] = {0,2, 1,2,3}, ks, w, e, pairs;
  crpx_status s = crpx_empirical_distances (x, 2, x + 2, 3, &ks, &w, &e);
  if (!s) s = crpx_two_sample_score (2, 3, distance, x, CRPX_ENERGY_DISTANCE, false, &pairs);
  if (!s) printf ("KS %.3f W1 %.3f energy %.3f via pairs %.3f\n", ks, w, e, pairs);
  return s != CRPX_OK;
}
```

Both energy calculations give $7/9$. For a general dissimilarity $d$, energy is $2\bar d_{XY}-\bar d_{XX}-\bar d_{YY}$. Use a distance of strong negative type to distinguish distributions given finite first moments. With `CRPX_MMD_SQUARED` the callback supplies a kernel, and squared maximum mean discrepancy reverses those signs. A characteristic kernel, such as the Gaussian on Euclidean data, distinguishes probability distributions. The caller supplies these mathematical properties. The callback is evaluated once per distinct unordered pair. The default shown includes the diagonal in each within-sample mean, with a zero diagonal assumed for distances. Pass `true` to omit diagonals and divide by the number of ordered distinct pairs. This unbiased estimator requires independent samples of at least two observations each and can be negative. Both versions take quadratic time and constant scratch. Resampling and decisions about significance belong to the calling analysis.

## References

- [Rousseeuw and Croux (1993)](https://doi.org/10.1080/01621459.1993.10476408) derive the pairwise robust scales.
- Zuo (2003), *Projection-based depth functions and associated medians*, develops projection depth and outlyingness. Tukey (1975), *Mathematics and the picturing of data*, describes half-space depth.
- [Li et al. (2022)](https://doi.org/10.1109/TKDE.2022.3159580) describe ECOD. [Pevný (2016)](https://doi.org/10.1007/s10994-015-5521-0) describes LODA.
- [Jolliffe and Cadima (2016)](https://doi.org/10.1098/rsta.2015.0202) review PCA. Silverman (1986), *Density Estimation for Statistics and Data Analysis*, discusses bandwidth choice.
- [Liu, Ting and Zhou (2008)](https://doi.org/10.1109/ICDM.2008.17) derive isolation forest scores.
- [Bates et al. (2023)](https://doi.org/10.1214/22-AOS2244) discuss conformal outlier detection and multiple comparisons.
- [Székely and Rizzo (2013)](https://doi.org/10.1016/j.jspi.2013.03.018) describe energy statistics. [Gretton et al. (2012)](https://www.jmlr.org/papers/v13/gretton12a.html) develop kernel two-sample tests.
