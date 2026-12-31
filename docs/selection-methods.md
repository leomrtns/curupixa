# Subset selection methods

[Development and migration](developer.md) · [API and examples in Choosing subsets](diversity.md)

A subset of observations can retain extreme points, represent dense regions or cover rare features. These criteria can select different rows even on a line. Given 100 observations at 0, another 100 at 1 and a single observation at 10, two endpoints give maximum separation. If each observation is assigned to the nearer selected point, the pair $\{0,1\}$ gives a total distance of 9, compared with 100 for $\{0,10\}$. A third question is how frequently each subset would occur under an explicit sampling law.

| Input | Technical detail |
| --- | --- |
| Pairwise distances | [Incremental updates and outliers](#distance-objectives) |
| Sets and similarities | [Diminishing returns](#diminishing-returns) |
| Feature vectors and kernels | [Projections](#projections-and-determinants), [simplex exchanges](#simplex-exchanges), [sampling](#determinantal-sampling) |
| Comparison | [Tree distances as inputs](#tree-distances-as-inputs), [measurements](#measurements), [references](#references) |

## Distance objectives

Suppose we have pairwise distances $d(i,j)$ for $n$ observations. We want to select $k$ centres. A small covering radius keeps the most distant observation close to a centre. A large minimum pair distance spreads the centres apart. For non-negative symmetric distances with zero diagonal and the triangle inequality, farthest-first selection gives bounds for both objectives.

For subset $S$, maintain $a_i=\min_{j\in S}d(i,j)$ and, when needed, $b_i=\sum_{j\in S}d(i,j)$ for every unused observation. To add observation $u$, compute its distances to the remaining points once. Its previous $a_u$ gives the smallest newly introduced pair distance. The increase in the sum over unordered pairs is exactly $b_u$. Updating $a_i$ for all remaining points gives the new covering radius $\max_i a_i$. The maximum of an empty set of remaining distances is taken as zero.

Farthest-first chooses the largest $a_i$. For metric distances and $k<n$, append the observation farthest from its nearest centre to the $k$ chosen centres. These $k+1$ points are at least the final radius apart. In an optimal covering by $k$ balls, two must lie inside the same ball. Their distance is at most twice its radius by the triangle inequality, so the greedy covering radius is at most twice the optimum. For the maximum separation problem with $k\ge 2$, two members of any optimal set of $k$ points must share one of the first $k-1$ greedy centres as a nearest neighbour. Their separation is at most twice the distance at the last greedy insertion. The same sequence therefore gives a lower bound of half the optimum separation for $k\ge2$. The max-sum rule uses the largest $b_i$ and targets a different objective.

### Allowing outliers

To tolerate $z$ outliers, minimise the radius needed to cover at least $n-z$ observations. Sort all $n$ distances to the nearest centre, including a zero for each centre. The trimmed radius is the value in position $n-z$ counting from one. Trimming the score of an existing selection may leave several centres allocated to points that could have been omitted.

The robust search tests radii in the sorted list of pair distances including zero. At a trial radius $r$, repeatedly select a centre with the most uncovered observations within distance $r$. Mark every observation within $3r$ of that centre as covered. For each newly covered observation, subtract one from the count of every neighbourhood containing it. A trial costs $O(n^2)$, including all $k$ selections. Binary search and sorting cost $O(n^2\log n)$ in total. The sorted copy of the packed array accounts for most scratch memory.

To see why the factor three suffices, take any optimal solution. Partition $n-z$ of the observations it covers into at most $k$ groups by their assigned centre. Assume the trial radius $r$ equals or exceeds the optimal radius. After each step, match one of these groups to at least as many newly covered observations as that group had left uncovered.

If the small ball meets an uncovered member of a remaining group, the expanded ball covers that whole group. The distance between any two members is at most $2r$ by the triangle inequality. Otherwise the small ball contains at least as many uncovered observations as any remaining group, since the centre of that group was also a candidate. These new observations lie outside the remaining groups, so count them in place of the uncovered members of one group. Remove the matched group and repeat. Any additional observations covered in other groups reduce their future requirements.

After $k$ steps at least $n-z$ points are covered. A failed trial is therefore below the optimum. Success below the optimum is possible, so the search retains a successful upper endpoint and relies only on the implication of failure. The reported radius is the achieved trimmed radius, which can be smaller than $3r$.

## Diminishing returns

In facility location we select rows of a non-negative similarity matrix $A$. Column $j$ represents a client, an observation we want to represent. Each candidate row $i$ offers similarity $A_{ij}$ to that client. For non-negative client weights $w_j$ maximise

$$
f(S)=\sum_j w_j\max_{i\in S} A_{ij},\qquad f(\varnothing)=0.
$$

For binary incidence this is weighted maximum coverage. The state is a vector of current maxima or the union of packed bit sets. A gain is the weighted sum of positive increases. Adding a candidate can only increase or preserve the score (monotonicity). For a given candidate, adding other rows first can only reduce or preserve its gain (submodularity). An earlier gain is therefore an upper bound on the current one. For a common bound $B$ and similarities $B-d_{ij}$, maximising this expression for a nonempty set minimises the weighted sum of nearest distances.

A full pass checks all remaining candidates. In lazy evaluation, take the candidate with the largest saved upper bound from a priority queue. Recompute its gain and accept it once it beats the next bound, comparing IDs on ties. Otherwise return the candidate to the queue with its new bound. In exact arithmetic, both procedures give identical greedy orders. Each step recovers at least $1/k$ of the outstanding gap to the optimum, since the best $k$ elements together can add at most $k$ times the largest gain. Thus the final value is at least $1-(1-1/k)^k$ times the optimum.

Stochastic greedy tests up to $\lceil(n/k)\log(1/\epsilon)\rceil$ remaining rows sampled uniformly without replacement at each step. The expected approximation factor is at least $1-1/e-\epsilon$. For expensive evaluations a sample can save work even when the heap refreshes many bounds. For cheap evaluations the random draws can outweigh the saving. Max-sum gains grow as more points enter the set, so lazy upper bounds would be invalid there.

With $m$ columns a dense gain takes $O(m)$ work. A bit-set gain scans $\lceil m/64\rceil$ words, counting newly set bits for unit weights and visiting newly covered bits for unequal weights. Full and lazy scans need at most $O(nk)$ gain evaluations. Priority queue updates cost $O(\log n)$ each. Stochastic selection uses at most $n\log(1/\epsilon)+k$ evaluations. Dense selection also validates all $nm$ similarities. Scoring a fixed subset checks the selected rows. Scratch for the state and candidate pool is linear in the two dimensions.

## Projections and determinants

[Itauba's observed-row selection](https://github.com/leomrtns/itauba/blob/ab1ea66/src/analysis_selection.c) combines projection, starting-point policy and search. Core accepts the rows after any caller-chosen centring, scaling or dimensional reduction. This lets applications reproduce a search in principal component coordinates, retain low-variance directions or use a kernel.

The pixel purity index (PPI) counts how frequently a point has an extreme projection onto a random direction. To obtain a direction uniformly distributed on the sphere, draw independent standard normal coordinates and divide the vector by its length. Positive rescaling preserves the extrema, so the implementation skips normalisation. The convex hull is the smallest convex set containing the observations. The points at each end of a projection lie on a supporting face of this hull. A unique maximiser is a vertex. The selection frequency reflects the fraction of directions for which that vertex maximises the projection. These directions form its normal cone. Narrow cones can be missed even after many directions. Duplicated observations need a tie convention, here the first row. For $p$ directions and $d$ coordinates the pass costs $O(pnd)$ time and $O(d)$ scratch. Every row can be a vertex of the convex hull. In that case finding the hull still leaves the choice of $k$ vertices open. Itauba also offers [vertex component analysis (VCA) and iterative purity extraction](https://github.com/leomrtns/itauba/blob/ab1ea66/docs/extraction.md). Their choices of illumination model, signal-to-noise threshold and iterative stopping rule belong to the application. Core exposes the independent projection counts and residual selection steps.

Let $X$ contain $n$ observations as rows with $d$ features each. The Gram matrix $L=XX^\mathsf{T}$ contains their pairwise dot products. Adding row $i$ to a set $S$ of independent rows multiplies the selected determinant by the Schur complement

$$
q_i=L_{ii}-L_{iS}L_{SS}^{-1}L_{Si}.
$$

This is the squared norm of the residual orthogonal to the selected rows. Choosing the largest such multiplier (pivot) implements the automatic target generation process (ATGP) rule. Partial Cholesky stores the projected coordinates of each candidate, subtracting one squared coordinate from its residual per step. This avoids computing an explicit inverse. The search uses $O(nk)$ scratch and $O(nk(d+k))$ work on features, or $O(nk^2)$ work on a supplied kernel. Fixed scoring replaces $n$ by $k$. Maximising a sequence of pivots is a heuristic for the maximum determinant subset.

Translation changes this determinant. Rescaling all feature rows by the same positive constant $c$ adds $2k\log c$ to every log determinant of size $k$. Per-row scale factors $c_i$ multiply a subset's determinant by $\prod_{i\in S}c_i^2$. Choosing $I+XX^\mathsf{T}$ as a kernel gives $\det(I+X_S^\mathsf{T}X_S)$ by the determinant identity for rectangular products. That regularised information criterion remains defined when $k>d$.

## Simplex exchanges

To find $k$ points enclosing a large $(k-1)$-dimensional volume, compare sets of vertices by the volumes of their simplices. For a given set choose the first point as origin $o$ and let the $r=k-1$ rows of $E$ be differences from $o$. Then

$$
\log V=\tfrac12\log\det(EE^\mathsf{T})-\log(r!).
$$

The factorial gives ordinary length, area or higher-dimensional volume. A kernel gives the difference inner products by subtracting the origin row and column and adding its diagonal. With squared Euclidean distances $D$ the same product is $(D_{io}+D_{jo}-D_{ij})/2$. Arbitrary dissimilarities may produce negative pivots.

N-FINDR replaces one vertex at a time to increase volume. Itauba searches in $r$ principal components and evaluates determinants by elimination. In Core a single factorisation gives the projected coordinates of all candidates and a lower triangular matrix $T$ of selected edge coordinates. Barycentric coordinates express a point in the plane of the simplex as a weighted sum of the vertices, with weights summing to one. Write $e_j$ for coordinate vector $j$. For vertex $j>0$ solve $Tg_j=e_j$ for the gradient of its barycentric coordinate. Set $g_0=-\sum_{j>0}g_j$. At projected position $z$, the coordinate is $\lambda_j(z)=\mathbf{1}[j=0]+z^\mathsf{T}g_j$.

Replacing vertex $j$ preserves its opposite face. The volume ratio equals the ratio of the perpendicular heights above that face. The old height is $1/\lVert g_j\rVert$. The candidate's signed height in the current plane is $\lambda_j(z)/\lVert g_j\rVert$, and its orthogonal residual has squared length $h^2$. Pythagoras gives

$$
(V_{\mathrm{new}}/V)^2=\lambda_j(z)^2+h^2\lVert g_j\rVert^2.
$$

In exactly $r$ dimensions the last term vanishes. In higher dimensions omitting it misses improvements. For example, replacing $(1,0)$ on a unit segment starting at $(0,0)$ by $(0,2)$ doubles length despite a zero projected coordinate. This extension allows a search directly in the original feature space.

A pass examines every exchange, accepts the best improving one and verifies the gain by refactoring the new simplex. The factorisation also refreshes coordinates after moving the origin. Time per pass is $O(nk(d+k))$ on coordinates or $O(nk^2)$ on a kernel, with $O(nk+k^2)$ scratch. A local maximum can depend on the starting set. Comparing multiple starts requires using the same geometry and dimension.

A common power-of-two scale protects products before factorisation. For $r$ pivots the numerical rank cutoff is $64r$ times machine epsilon times the largest initial squared norm, measured from the first selected vertex for a simplex. A squared exchange ratio must exceed one by $128r$ machine epsilons and the freshly computed log volume must increase. Near dependence can change the result with input precision or pivot order.

## Determinantal sampling

To sample a subset of size $k$, assign each subset a weight equal to the determinant of its principal submatrix of $L$. For positive semidefinite $L$ with eigenvalues $\ell_i$, Cauchy–Binet gives $\sum_{|S|=k}\det L_{SS}=e_k(\ell)$, the sum of all products of $k$ distinct indexed eigenvalues (the elementary symmetric polynomial of degree $k$). The fixed-size determinantal point process (DPP) assigns probability $\det L_{SS}/e_k(\ell)$. The distribution can favour several different subsets, even when a greedy search repeatedly returns one of them.

A thin singular value decomposition (SVD) of the feature matrix yields the eigenvectors and squared singular values without materialising $XX^\mathsf{T}$. For a supplied kernel, Curupixá checks whether using the singular values as non-negative eigenvalues reconstructs the input. The singular values alone discard the signs of the eigenvalues. Set $r=\min(n,d)$ for $n$ rows of $d$ features, or $r=n$ for a supplied kernel. Singular values at or below $16r$ machine epsilons times the leading singular value are discarded. Near rank deficiency the resulting numerical law depends on the input representation. The model requires at least $k$ retained directions.

Write $E_{ij}$ for the elementary sum of degree $j$ on the first $i$ eigenvalues. Store $E_{i0}=1$ and $E_{ij}=E_{i-1,j}+\ell_i E_{i-1,j-1}$ in log space. Walk backwards from $(r,k)$, including eigenvector $i$ with probability $\ell_i E_{i-1,j-1}/E_{ij}$ and reducing $j$ after inclusion. In the resulting orthonormal basis, sample a row with probability proportional to its squared norm. A Householder reflection moves that row onto the final axis. Dropping the axis conditions the remaining subspace to vanish at that row, preventing reselection.

Preparation costs one thin SVD plus $O(rk)$ for the table, with an additional $O(n^3)$ reconstruction check for a dense kernel. Retained storage is $O(nr+rk)$. Each draw takes $O(r+nk^2)$ work and $O(nk)$ private scratch. Sharing one immutable model amortises the decomposition.

## Tree distances as inputs

The patristic distance between tips is the sum of branch lengths along the path joining them. To represent this distance in Euclidean coordinates, assume non-negative edge lengths, choose any vertex as origin and assign tip $i$ the coordinate $\sqrt{\ell_e}$ on each edge $e$ in its path from the origin, zero elsewhere. The squared difference between tips cancels shared edges and sums exactly the patristic path length. A patristic matrix can therefore enter the simplex routine directly as squared distances. Squaring its entries again changes the geometry. For metric k-centre the same path lengths can enter directly as ordinary distances. Origin-dependent determinants require a choice of coordinates or kernel.

Choosing an internal vertex as the origin gives each tip with a positive terminal branch a unique nonzero coordinate. Each such tip is a convex hull vertex. Hull membership alone can be uninformative for reducing these data. The length of the minimal connecting subtree, pairwise spread and simplex volume are distinct objectives. The [tree appendix](tree-algorithms.md#phylogenetic-diversity) explains the stronger exact result available for branch coverage on one tree.

## Measurements

The [driver](https://github.com/leomrtns/curupixa/blob/main/tools/benchmarks/diversity.c) and [saved results](https://github.com/leomrtns/curupixa/blob/main/tools/benchmarks/diversity.tsv) use GCC 14.2, an AMD EPYC 9V74 and a static Release build on Linux. Reproduce from the repository root with a GNU-compatible linker.

```sh
B=build/diversity
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DCURUPIXA_BUILD_PHYLOGENETICS=OFF
cmake --build "$B" --target curupixa_core
cc -std=c17 -O3 -Iinclude -I"$B/include/curupixa/global" tools/benchmarks/diversity.c \
  "$B/libcurupixa_core.a" -lm -Wl,--wrap=malloc,--wrap=calloc -o "$B/diversity"
"$B/diversity" > "$B/diversity.tsv"
```

Eight groups have 12 coordinates, a unit offset on the group axis and independent uniform noise of width 0.25. The last $n/32$ rows instead have noise of width 10. The stream uses seed 7713 and stream ID $n$. Distances are Euclidean and similarities are $1/(1+d^2)$. Coverage uses 512 independent bits per row with inclusion probability $1/16$ and column weights cycling from one to five. The simplex trials use the first seven coordinates. All subset sizes are eight. Both trimmed radius comparisons allow $n/32$ observations to lie outside the covering radius.

| Operation | 128 rows, µs | 512 rows, µs | Check at 512 rows |
| --- | ---: | ---: | --- |
| Rescan distances / update nearest | 30.0 / 9.1 | 106 / 34.2 | Same IDs, trimmed radius 1.634 |
| Robust k-centre | 1,754 | 32,265 | Trimmed radius 0.482 |
| Coverage, full / lazy / stochastic | 30.2 / 22.0 / 21.8 | 291 / 97.0 / 173 | Covered weights 895 / 895 / 887 |
| Facility, full / lazy / stochastic | 156 / 74.0 / 85.1 | 3,112 / 1,333 / 1,042 | Sums 450.75 / 450.75 / 451.39 |
| Rebuild Gram minors / update pivots | 230 / 43.2 | 945 / 209 | Same IDs and log determinant 39.196 |
| Rebuild determinants / one exchange pass | 272 / 65.4 | 1,160 / 254 | Same swap and log volume −4.580 |
| DPP preparation / one subsequent draw | 296 / 7.47 | 1,006 / 36.6 | Log normaliser 49.046 |

Times are median process CPU microseconds per call over five blocks, excluding data generation and final validation. The tab-separated file records repetitions, max-sum, the full local search, projection counts and allocation requests. The wrappers count requested bytes from linked objects, excluding allocator overhead and calls internal to shared libraries. These are cumulative requests per call. At 512 rows the robust search requested 1,054,792 bytes against 4,096 for farthest-first. The exchange pass requested 33,344 bytes while direct elimination used a fixed stack buffer. The exchange comparison measures the same neighbourhood from the same initial IDs and excludes principal component analysis (PCA) and multiple starts. It measures the arithmetic change independently of Itauba's full workflow.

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
