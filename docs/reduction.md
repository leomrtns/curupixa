# Dimensionality reduction

[Core](core.md) · Include [`<curupixa/core.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) and link `curupixa::core`. See [reduction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reduction.h) for array sizes and ownership.

| Available data and objective | Method | First call |
| --- | --- | --- |
| Feature vectors arriving individually, with no reference sample | [Random projection](#random-projection) | `crpx_random_projection_new()` |
| Preserve the largest variations around a common mean | [Principal components](#principal-components) | `crpx_pca_reference_new()` |
| Approximate a large matrix using a few factors | [Truncated singular value decomposition](#truncated-singular-value-decomposition) | `crpx_svd_decompose_randomised()` |
| Convert distances to coordinates, using all or some observations as references | [Multidimensional scaling](#multidimensional-scaling) | `crpx_mds_reference_new()` |

For comparable coordinates, use one projection or fitted reference for every group being compared. For example, when comparing two series of vectors, a projection drawn independently for each series changes the meaning of their dot products. Use the same feature order and units for both. Check how the reduction affects the final calculation, such as the identity of the nearest neighbour or the path of an alignment.

Store $n$ observations with $p$ features each in a row-major array of finite doubles. Write $r$ coordinates per row to a separate array. Constructors retain their own data and leave `*out` null on failure. You can share a completed reference across workers. Each worker supplies its own output buffers and [random stream](probability.md#random-streams-and-reproducibility) for any random draws. Applying an existing transform allocates no memory. Discard partial outputs after an error.

## Random projection

Choose this method for a common low-dimensional representation when you have no sample for estimating axes. Draw the map once from a seeded stream. The example projects two vectors differing by one unit in their first feature.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {1,2,3,4, 2,2,3,4}, z[6];
  crpx_rng_stream rng;
  crpx_rng_stream_init(&rng, 19, 0);
  crpx_random_projection *map = NULL;
  /* Each of four inputs contributes to two of three outputs. */
  if (crpx_random_projection_new(4, 3, 2, &rng, &map) != CRPX_OK) return 1;
  crpx_status s = crpx_random_projection_transform(map, x, 2, z);
  crpx_random_projection_free(map);
  if (s != CRPX_OK) return 1;
  double squared = 0;
  for (size_t j = 0; j < 3; ++j) {
    double delta = z[j] - z[3+j];
    squared += delta * delta;
  }
  printf("Squared distance %.6f\n", squared);
  return 0;
}
```

For each input feature choose $s$ distinct output positions uniformly and independently of the choices for other features. Give each position a random sign and magnitude $1/\sqrt{s}$. Use `nonzeros=r` for a dense matrix of random signs or $1\le s<r$ for a sparse map. Construction takes $O(ps+r)$ expected time and retains $O(ps)$ entries. Transforming all rows costs $O(n(ps+r))$.

Each column of the resulting $r\times p$ matrix $R$ has unit norm, so the example gives exactly 1 up to round-off. For general differences the cross terms have expectation zero over random signs, giving $E\|R(x-y)\|^2=\|x-y\|^2$. By the same reasoning $E[(Rx)^\top Ry]=x^\top y$ when both vectors use the same map. This makes a shared map useful for comparing sequences by cross-correlation. An unbiased dot product at each offset still leaves uncertainty about which offset maximises the correlation.

For a fixed sample of $n$ vectors, the Johnson–Lindenstrauss result for dense random signs gives a sufficient dimension of order $\epsilon^{-2}\log(n/\delta)$ for simultaneous relative squared-distance error at most $\epsilon$ with failure probability at most $\delta$. Very sparse choices require additional care. With $s=1$ two features can map to the same coordinate and cancel completely. Compare several seeds and a sample of original distances when choosing $r$ and $s$.

- [Achlioptas (2003)](https://doi.org/10.1016/S0022-0000(03)00025-4) gives distance concentration bounds for random signs.
- [Kane and Nelson (2014)](https://doi.org/10.1145/2559902) analyse sparse projections with a fixed number of nonzeros per column.

## Principal components

Use principal component analysis (PCA) to retain the largest sample variances in $r$ orthogonal directions. Fit on the reference rows with `crpx_pca_reference_new()`. Each call to `crpx_pca_transform()` then centres observations using the means stored in that reference. The example keeps the first direction and reconstructs a new point.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {6,3, 2,3, 4,4, 4,2};
  double query[] = {7,5}, z[1], recovered[2];
  crpx_pca_reference *pca = NULL;
  if (crpx_pca_reference_new(x, 4, 2, 1, &pca) != CRPX_OK) return 1;
  /* The first column varies more. The second reconstructs to its mean. */
  crpx_status s = crpx_pca_transform(pca, query, 1, z);
  if (s == CRPX_OK) s = crpx_pca_reconstruct(pca, z, 1, recovered);
  if (s == CRPX_OK) printf("Reconstruction %.1f %.1f\n", recovered[0], recovered[1]);
  crpx_pca_reference_free(pca);
  return s == CRPX_OK ? 0 : 1;
}
```

The fitted mean is $(4,3)$ and the reconstruction is $(7,3)$. Rescale the columns before fitting if the units would otherwise dominate variation. Apply the same rescaling to queries. For a reference matrix $X$ with mean row $\mu$, write the centred matrix as $U\Sigma V^\top$. The coordinates of a row are $(x-\mu)V_r$, and the reconstruction is $\mu+zV_r^\top$. The first $r$ axes minimise the sum of squared reconstruction errors among affine subspaces of dimension $r$.

`crpx_pca_axes()` returns $V_r^\top$ as $r$ rows. `crpx_pca_standard_deviations()` gives the retained singular values divided by $\sqrt{n-1}$. Both arrays belong to the reference. To obtain squared reconstruction errors and standardised distances use [`crpx_pca_score_query()`](outliers.md#covariance-and-principal-components). A requested direction with zero numerical variance gives `CRPX_ERROR_RANK`. Choose $1\le r\le\min(n-1,p)$. Signs can change across fits, and any orthonormal basis of a tied subspace is valid.

Fitting uses the full thin decomposition, with $O(np\min(n,p))$ work per Jacobi sweep and $O(np)$ scratch. The reference occupies $O(pr)$ space. Projection and reconstruction each cost $O(npr)$ for $n$ new rows.

- [Jolliffe and Cadima (2016)](https://doi.org/10.1098/rsta.2015.0202) review variance, reconstruction and scaling in PCA.

## Truncated singular value decomposition

Given a matrix $A$, a rank-$r$ singular value decomposition (SVD) approximates it by $U_r\Sigma_rV_r^\top$. For the best rank-$r$ approximation in squared error up to numerical precision, use [`crpx_svd_decompose()`](numerics.md#linear-algebra). When $r$ is much smaller than both matrix dimensions, `crpx_svd_decompose_randomised()` can reduce work and storage. Both functions operate on the supplied matrix. Centre its columns first if you want principal components.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {8,0,0, 0,2,0, 0,0,1}, u[3], s[1], vt[3];
  crpx_rng_stream rng;
  crpx_rng_stream_init(&rng, 7, 0);
  /* Retain one factor, sample two directions and refine five times. */
  if (crpx_svd_decompose_randomised(x, 3, 3, 1, 2, 5, &rng, u, s, vt) != CRPX_OK) return 1;
  printf("Approximate leading singular value %.4f\n", s[0]);
  return 0;
}
```

The largest singular value here is 8. For an $n\times p$ matrix allocate `u[n*r]`, `s[r]` and `vt[r*p]`. Row $i$ of $U_r\Sigma_r$ has coordinate `u[i*r+j] * s[j]` along direction $j$. A new row can be projected by taking its dot product with each row of `vt`.

Choose a sketch width $r\le l\le\min(n,p)$. Draw $l$ Gaussian directions as the columns of $\Omega$. Orthonormalise $A\Omega$ to obtain $Q$. Each power step alternates orthonormalisation of $A^\top Q$ and the product of $A$ with that new basis. In exact arithmetic $t$ steps emphasise each singular value as $\sigma_j^{2t+1}$. Reorthogonalisation limits loss of weaker directions in floating point. A thin decomposition $A^\top Q=L\Sigma R^\top$ gives $A\approx(QR)\Sigma L^\top$. Retain the first $r$ columns.

The steps require $O((t+1)(npl+(n+p)l^2))$ work plus $O(pl^2)$ per final Jacobi sweep, with $O((n+p)l)$ temporary storage. A slowly decaying spectrum can require a larger $l$ or more steps. Test the residual on representative rows. `CRPX_ERROR_RANK` indicates too few resolved directions. The fit can also fail if Jacobi iteration reaches its limit.

- [Halko, Martinsson and Tropp (2011)](https://doi.org/10.1137/090771806) derive the Gaussian range finder and power iteration.

## Multidimensional scaling

Use classical multidimensional scaling (MDS) to recover coordinates from pairwise distances. If a full distance matrix is too costly, select $m$ representative observations called landmarks. Compute their mutual distances and supply the other rows as distances to the landmarks. The following example places a point between two landmarks four units apart.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  crpx_distance_matrix_t d = NULL;
  crpx_mds_reference *ref = NULL;
  if (crpx_distance_matrix_new(2, &d) != CRPX_OK) return 1;
  crpx_status s = crpx_distance_matrix_set(d, 0, 1, 4);
  if (s == CRPX_OK) s = crpx_mds_reference_new(d, 1, &ref);
  crpx_distance_matrix_free(d);
  if (s != CRPX_OK) return 1;

  /* Distances in landmark order. The query lies one unit from landmark 0. */
  double distances[] = {1,3}, z[1];
  s = crpx_mds_transform(ref, distances, 1, z);
  if (s == CRPX_OK) {
    const double *ends = crpx_mds_coordinates(ref);
    printf("Landmarks %.2f %.2f, query %.2f\n", ends[0], ends[1], z[0]);
  }
  crpx_mds_reference_free(ref);
  return s == CRPX_OK ? 0 : 1;
}
```

The centred landmarks lie at $-2$ and $2$ in either order. The query lies halfway between landmark 0 and the origin. Supply complete non-negative distances in their original units. Rescale extreme distances before squaring. `crpx_mds_coordinates()` and `crpx_mds_eigenvalues()` return borrowed arrays containing $m\times r$ landmark coordinates and all $m$ signed eigenvalues respectively. For classical scaling take every observation as a landmark. For a subset use [`crpx_landmarks_select()` and `crpx_landmark_row()`](graphs.md#nearest-neighbours-and-landmarks) to select landmarks and generate query rows.

Let $a_i$ be the mean of the squared distances from landmark $i$ to all $m$ landmarks, including itself, and let $b$ be the mean of the $a_i$. Centring gives the Gram matrix
$$
B_{ij}=(a_i+a_j-b-d_{ij}^2)/2.
$$
`crpx_symmetric_eigen()` exposes the same cyclic Jacobi calculation for any finite symmetric square array. It returns signed eigenvalues in decreasing order and corresponding unit eigenvectors in columns. Each rotation removes one off-diagonal entry. A sweep with all off-diagonal magnitudes within eight machine epsilons of zero relative to the largest input entry ends the iteration. The limit is 100 sweeps.

Landmark coordinates are $V_r\Lambda_r^{1/2}$ from the leading positive eigenpairs of $B$. For distances $d_i$ from a new point, form $g_i=(a_i+\overline{d^2}-b-d_i^2)/2$ and return $\Lambda_r^{-1/2}V_r^\top g$. This projects the point onto the retained landmark subspace. Variation in directions missing from the landmarks cannot be recovered. The retained coordinates minimise the squared Frobenius error in the landmark Gram matrix among Euclidean representations with at most $r$ dimensions. Raw pairwise distances can still change.

The threshold for zero eigenvalues is $32m$ machine epsilons times the largest absolute eigenvalue. A negative eigenvalue with magnitude above this threshold indicates non-Euclidean distances. The function warns and keeps positive directions. Inspect the signed spectrum before interpreting distances. Requesting more positive directions than available returns `CRPX_ERROR_RANK`. Fitting costs $O(m^3)$ per sweep and $O(m^2)$ temporary storage. The reference retains $O(mr)$ entries. Projecting $n$ additional rows takes $O(nmr)$ time, with one row at a time sufficient.

- [Gower (1966)](https://doi.org/10.1093/biomet/53.3-4.325) relates centred distances, inner products and principal coordinates.
- De Silva and Tenenbaum (2004), *Sparse multidimensional scaling using landmark points*, derive the extension from landmarks to other observations.
