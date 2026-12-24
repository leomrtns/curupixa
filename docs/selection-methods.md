# Subset selection methods

[Development and migration](developer.md) · [API and examples in Choosing subsets](diversity.md)

A subset can retain the extremes of a cloud, represent dense regions or cover rare features. These criteria can select different rows even on a line. Given 100 observations at 0, another 100 at 1 and a single observation at 10, two endpoints give maximum separation. The pair $\{0,1\}$ gives total nearest distance 9, compared with 100 for $\{0,10\}$. A third question is how frequently each subset would occur under an explicit sampling law.

| Input | Technical detail |
| --- | --- |
| Pairwise distances | [Incremental updates and outliers](#distance-objectives) |
| Sets and similarities | [Diminishing returns](#diminishing-returns) |
| Feature vectors and kernels | [Projections](#projections-and-determinants), [simplex exchanges](#simplex-exchanges), [sampling](#determinantal-sampling) |
| Comparison | [Tree distances as inputs](#tree-distances-as-inputs), [measurements](#measurements), [references](#references) |

## Distance objectives

For subset $S$, maintain $a_i=\min_{j\in S}d(i,j)$ and, when needed, $b_i=\sum_{j\in S}d(i,j)$ for every unused observation. Adding $u$ costs one column of distances. Its previous $a_u$ gives the smallest newly introduced pair distance. Its $b_u$ increases the unordered pair sum by exactly that amount. Updating $a_i$ for all remaining points gives the new covering radius $\max_i a_i$. The maximum of an empty set of remaining distances is taken as zero.

Farthest-first chooses the largest $a_i$. With a metric, append the worst represented point to the $k$ centres. These $k+1$ points are at least the final radius apart. Two must share an optimal ball, so the radius is at most twice the optimum. Conversely, two members of any optimal maximin $k$-set must share one of the first $k-1$ greedy centres as a nearest neighbour. Their separation is at most twice the distance at the last greedy insertion. The same sequence therefore gives a lower bound of half the optimum separation for $k\ge2$. The max-sum rule uses the largest $b_i$ and targets a different objective.

### Allowing outliers

For $z$ allowed omissions, the objective is the $(n-z)$th order statistic of all $n$ nearest distances, counting the centres. Trimming the score of an existing selection may leave several centres allocated to points that could have been omitted.

The robust search tests radii in the sorted list of pair distances including zero. At a trial radius $r$, repeatedly select a radius-$r$ ball containing the most uncovered observations. Mark the concentric ball of radius $3r$ covered. Each newly covered point decrements neighbourhood counts once, so a trial costs $O(n^2)$, including all $k$ selections. Binary search and sorting cost $O(n^2\log n)$ in total. The sorted copy of the packed array accounts for most scratch memory.

For the bound, assign each optimal inlier to one optimal centre. At $r$ at least the optimum, if the chosen small ball meets a remaining assigned group, the expanded ball covers that whole group by the triangle inequality. Charge the group to this step. Otherwise the small ball contains at least as many new points as the largest remaining group, and its points are disjoint from every remaining group. Charge one group to these new points. After $k$ steps at least $n-z$ points are covered. A failed trial is therefore below the optimum. Success below the optimum is possible, so the search retains a successful upper endpoint and relies only on the implication of failure. The reported radius is the achieved order statistic, which can be smaller than $3r$.

## Diminishing returns

For a nonnegative matrix $A$ of candidate rows and client columns with nonnegative weights, facility location maximises

$$
f(S)=\sum_j w_j\max_{i\in S} A_{ij},\qquad f(\varnothing)=0.
$$

For binary incidence this is weighted maximum coverage. The state is a vector of current maxima or the union of packed bit sets. A gain is the weighted sum of positive increases. Those increases can only decrease as the state grows. This proves monotonicity and submodularity and justifies using an earlier gain as an upper bound. For a common bound $B$ and similarities $B-d_{ij}$, maximising this expression for a nonempty set minimises the weighted sum of nearest distances.

A full pass checks all remaining candidates. A lazy pass pops the largest saved upper bound from a heap, recomputes it and accepts it once it beats the next bound, comparing IDs on ties. Otherwise it reinserts the new bound. In exact arithmetic these give identical greedy orders. Each step recovers at least $1/k$ of the outstanding gap to the optimum, since the best $k$ elements together can add at most $k$ times the largest gain. Thus the final value is at least $1-(1-1/k)^k$ times optimum.

Stochastic greedy tests up to $\lceil(n/k)\log(1/\epsilon)\rceil$ remaining rows sampled uniformly without replacement at each step. The expected approximation factor is at least $1-1/e-\epsilon$. For expensive evaluations a sample can save work even when the heap refreshes many bounds. For cheap evaluations the random draws can outweigh the saving. Max-sum gains grow as more points enter the set, so lazy upper bounds would be invalid there.

With $m$ columns a dense gain takes $O(m)$ work. A bit-set gain scans $\lceil m/64\rceil$ words, using population counts for unit weights and visiting newly covered bits for unequal weights. Full and lazy scans need at most $O(nk)$ gain evaluations. Lazy heap updates cost $O(\log n)$ each. Stochastic selection uses at most $n\log(1/\epsilon)+k$ evaluations. Dense selection also validates all $nm$ similarities. Scoring a fixed subset checks the selected rows. Scratch for the state and candidate pool is linear in the two dimensions.

## Projections and determinants

[Itauba's observed-row selection](https://github.com/leomrtns/itauba/blob/ab1ea66/src/analysis_selection.c) combines projection, starting-point policy and search. Core accepts the rows after any caller-chosen centring, scaling or dimensional reduction. This lets applications reproduce a search in principal component coordinates, retain low-variance directions or use a kernel.

For the pixel purity index (PPI), independent standard normal entries generate a direction uniform on the sphere after normalisation. Positive rescaling preserves the extrema, so the implementation skips normalisation. Each end of a random projection exposes a supporting face of the convex hull. A unique maximiser is a vertex. The selection frequency reflects the solid angle of its normal cone. Narrow cones can be missed even after many directions. Duplicated observations need a tie convention, here the first row. For $p$ directions and $d$ coordinates the pass costs $O(pnd)$ time and $O(d)$ scratch. A full hull may include every row, leaving the choice of $k$ vertices open. Itauba also offers [VCA and iterative purity extraction](https://github.com/leomrtns/itauba/blob/ab1ea66/docs/extraction.md). Their choices of illumination model, signal-to-noise threshold and iterative stopping rule belong to the application. Core exposes the independent projection counts and residual selection steps.

For the Gram matrix $L=XX^\mathsf{T}$, adding row $i$ multiplies the selected determinant by the Schur complement

$$
q_i=L_{ii}-L_{iS}L_{SS}^{-1}L_{Si}.
$$

This is the squared norm of the residual orthogonal to the selected rows. The largest pivot implements the automatic target generation process (ATGP) rule. Partial Cholesky stores the projected coordinates of each candidate, subtracting one squared coordinate from its residual per step. No explicit inverse is needed. The search uses $O(nk)$ scratch and $O(nk(d+k))$ work on features, or $O(nk^2)$ work on a supplied kernel. Fixed scoring replaces $n$ by $k$. Maximising a sequence of pivots is a heuristic for the maximum determinant subset.

Translation changes this determinant. Rescaling all feature rows by the same positive constant $c$ adds $2k\log c$ to every log determinant of size $k$. Per-row factors $q_i$ instead multiply a subset's determinant by $\prod_{i\in S}q_i^2$. Choosing $I+XX^\mathsf{T}$ as a kernel gives $\det(I+X_S^\mathsf{T}X_S)$ by the determinant identity for rectangular products. That regularised information criterion remains defined when $k>d$.

## Simplex exchanges

For $k$ points choose the first as origin $o$ and let the $r=k-1$ rows of $E$ be differences from $o$. Then

$$
\log V=\tfrac12\log\det(EE^\mathsf{T})-\log(r!).
$$

The factorial gives ordinary length, area or higher-dimensional volume. A kernel gives the difference inner products by subtracting the origin row and column and adding its diagonal. With squared Euclidean distances $D$ the same product is $(D_{io}+D_{jo}-D_{ij})/2$. Arbitrary dissimilarities may produce negative pivots.

N-FINDR replaces one vertex at a time to increase volume. Itauba searches in $r$ principal components and evaluates determinants by elimination. In Core a single factorisation gives the projected coordinates of all candidates and a lower triangular matrix $T$ of selected edge coordinates. For vertex $j>0$ solve $Tg_j=e_j$ for the gradient of its barycentric coordinate. Set $g_0=-\sum_{j>0}g_j$. At projected position $z$, the coordinate is $\lambda_j(z)=\mathbf{1}[j=0]+z^\mathsf{T}g_j$.

Replacing vertex $j$ preserves its opposite face. The volume ratio equals the ratio of the perpendicular heights above that face. The old height is $1/\lVert g_j\rVert$. The candidate's signed height in the current plane is $\lambda_j(z)/\lVert g_j\rVert$, and its orthogonal residual has squared length $h^2$. Pythagoras gives

$$
(V_{\mathrm{new}}/V)^2=\lambda_j(z)^2+h^2\lVert g_j\rVert^2.
$$

In exactly $r$ dimensions the last term vanishes. In higher dimensions omitting it misses improvements. For example, replacing $(1,0)$ on a unit segment starting at $(0,0)$ by $(0,2)$ doubles length despite a zero projected coordinate. This extension allows a search directly in the original feature space.

A pass examines every exchange, accepts the best improving one and verifies the gain by refactoring the new simplex. The factorisation also refreshes coordinates after moving the origin. Time per pass is $O(nk(d+k))$ on coordinates or $O(nk^2)$ on a kernel, with $O(nk+k^2)$ scratch. A local maximum can depend on the starting set. Comparing multiple starts requires using the same geometry and dimension.

A common power-of-two scale protects products before factorisation. For $r$ pivots the numerical rank cutoff is $64r$ times machine epsilon times the largest initial squared norm, measured from the anchor for affine data. A squared exchange ratio must exceed one by $128r$ machine epsilons and the freshly computed log volume must increase. Near dependence can change the result with input precision or pivot order.

## Determinantal sampling

For a positive semidefinite $L$ with eigenvalues $\ell_i$, Cauchy–Binet gives $\sum_{|S|=k}\det L_{SS}=e_k(\ell)$, the elementary symmetric polynomial of degree $k$. The fixed-size determinantal point process assigns probability $\det L_{SS}/e_k(\ell)$. The distribution can favour several different subsets, even when a greedy search repeatedly returns one of them.

A thin SVD of features yields the eigenvectors and squared singular values without materialising $XX^\mathsf{T}$. A supplied kernel requires an additional check that the positive spectral reconstruction reproduces the input, since singular values alone discard signs. With $r=\min(n,d)$, singular values at or below $16r$ machine epsilons times the leading singular value are discarded. Near rank deficiency the resulting numerical law depends on the input representation. The model requires at least $k$ retained directions.

Write $E_{ij}$ for the elementary sum of degree $j$ on the first $i$ eigenvalues. Store $E_{i0}=1$ and $E_{ij}=E_{i-1,j}+\ell_i E_{i-1,j-1}$ in log space. Walk backwards from $(r,k)$, including eigenvector $i$ with probability $\ell_i E_{i-1,j-1}/E_{ij}$ and reducing $j$ after inclusion. In the resulting orthonormal basis, sample a row with probability proportional to its squared norm. A Householder reflection moves that row onto the final axis. Dropping the axis conditions the remaining subspace to vanish at that row, preventing reselection.

Preparation costs one thin SVD plus $O(rk)$ for the table, with an additional $O(n^3)$ reconstruction check for a dense kernel. Retained storage is $O(nr+rk)$. Each draw takes $O(r+nk^2)$ work and $O(nk)$ private scratch. Sharing one immutable model amortises the decomposition.

## Tree distances as inputs

With nonnegative edge lengths, choose an internal origin and assign tip $i$ the coordinate $\sqrt{\ell_e}$ on each edge $e$ in its path from the origin, zero elsewhere. The squared difference between tips cancels shared edges and sums exactly the patristic path length. A patristic matrix can therefore enter the simplex routine directly as squared distances. Squaring its entries again changes the geometry. For metric k-centre the same path lengths can enter directly as ordinary distances. Origin-dependent determinants require a choice of coordinates or kernel.

Every strictly positive pendant edge gives its tip a unique nonzero coordinate, so every such tip is a convex hull vertex. Hull membership alone can be uninformative for reducing these data. The length of the minimal connecting subtree, pairwise spread and simplex volume are distinct objectives. The [tree appendix](tree-algorithms.md#phylogenetic-diversity) explains the stronger exact result available for branch coverage on one tree.

## Measurements

The [driver](https://github.com/leomrtns/curupixa/blob/main/benchmarks/diversity.c) and [saved results](https://github.com/leomrtns/curupixa/blob/main/benchmarks/diversity.tsv) use GCC 14.2, an AMD EPYC 9V74 and a static Release build on Linux. Reproduce from the repository root with a GNU-compatible linker.

```sh
B=build/diversity
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DCURUPIXA_BUILD_PHYLOGENETICS=OFF
cmake --build "$B" --target curupixa_core
cc -std=c17 -O3 -Iinclude -I"$B/include/curupixa/global" benchmarks/diversity.c \
  "$B/libcurupixa_core.a" -lm -Wl,--wrap=malloc,--wrap=calloc -o "$B/diversity"
"$B/diversity" > "$B/diversity.tsv"
```

Eight groups have 12 coordinates, a unit offset on the group axis and independent uniform noise of width 0.25. The last $n/32$ rows instead have noise of width 10. The stream uses seed 7713 and stream ID $n$. Distances are Euclidean and similarities are $1/(1+d^2)$. Coverage uses 512 independent bits per row with inclusion probability $1/16$ and column weights cycling from one to five. The simplex trials use the first seven coordinates. All subset sizes are eight.

| Operation | 128 rows, µs | 512 rows, µs | Check at 512 rows |
| --- | ---: | ---: | --- |
| Rescan distances / update nearest | 30.0 / 9.1 | 106 / 34.2 | Same IDs, trimmed radius 1.634 |
| Robust k-centre | 1,754 | 32,265 | Trimmed radius 0.482 |
| Coverage, full / lazy / stochastic | 30.2 / 22.0 / 21.8 | 291 / 97.0 / 173 | Covered weights 895 / 895 / 887 |
| Facility, full / lazy / stochastic | 156 / 74.0 / 85.1 | 3,112 / 1,333 / 1,042 | Sums 450.75 / 450.75 / 451.39 |
| Rebuild Gram minors / update pivots | 230 / 43.2 | 945 / 209 | Same IDs and log determinant 39.196 |
| Rebuild determinants / one exchange pass | 272 / 65.4 | 1,160 / 254 | Same swap and log volume −4.580 |
| DPP preparation / one subsequent draw | 296 / 7.47 | 1,006 / 36.6 | Log normaliser 49.046 |

Times are median process CPU microseconds per call over five blocks, excluding data generation and final validation. The TSV records repetitions, max-sum, the full local search, projection counts and allocation requests. The wrappers count requested bytes from linked objects, excluding allocator overhead and calls internal to shared libraries. These are cumulative requests per call. At 512 rows the robust search requested 1,054,792 bytes against 4,096 for farthest-first. The exchange pass requested 33,344 bytes while direct elimination used a fixed stack buffer. The exchange comparison measures the same neighbourhood from the same initial IDs and excludes PCA and multiple starts. It measures the arithmetic change independently of Itauba's full workflow.

Lazy and full greedy returned identical ordered IDs. Stochastic rows use $\epsilon=0.1$, seed 981 and stream ID $n$ reset at each block. The recorded score is from the last call. Its variation does not estimate expected performance. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_diversity.c) independently enumerate small metric subsets, compute determinants by signed permutations, check all possible exchanges on small clouds and compare 30,000 draws per representation with exact probabilities. A separate 10,000-draw check uses a wide matrix with repeated singular values and verifies the distribution after the input is freed.

## References

- Gonzalez (1985), *Clustering to minimize the maximum intercluster distance*, develops the farthest-first traversal and metric packing argument.
- Charikar, Khuller, Mount and Narasimhan (2001), *Algorithms for facility location problems with outliers*, give the expanded-ball approximation for robust k-centre.
- Nemhauser, Wolsey and Fisher (1978), *An analysis of approximations for maximizing submodular set functions—I*, establish the greedy bound.
- Minoux (1978), *Accelerated greedy algorithms for maximizing submodular set functions*, derives lazy evaluation.
- Mirzasoleiman et al. (2015), *Lazier Than Lazy Greedy*, analyse stochastic greedy sampling and its expected guarantee.
- Boardman, Kruse and Green (1995), *Mapping target signatures via partial unmixing of AVIRIS data*, introduce projection-based extreme pixel selection.
- Winter (1999), [N-FINDR: An algorithm for fast autonomous spectral end-member determination in hyperspectral data](https://doi.org/10.1117/12.366289), describes simplex volume maximisation.
- Ren and Chang (2000), [Automatic spectral target recognition in hyperspectral imagery](https://doi.org/10.1109/7.892673), describe orthogonal residual selection.
- Chen, Zhang and Zhou (2018), *Fast Greedy MAP Inference for Determinantal Point Process to Improve Recommendation Diversity*, develop incremental determinant selection.
- Kulesza and Taskar (2012), *Determinantal Point Processes for Machine Learning*, derive fixed-size distributions and spectral sampling.
