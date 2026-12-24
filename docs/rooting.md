# Roots and branch lengths

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

[Declare the interpretation](trees.md#logical-rootedness-and-downstream-migration) when the stored root is correct. To move it, select a location and apply it. To assign lengths, start from a copy of a fixed topology.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Tip diversity loss](#tip-diversity-loss) · [Transform edges](#edge-transformations) · [Fit observed pairs](#incomplete-pair-observations) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_lengths_transform()`, `crpx_tree_length_model_new_from_observations()` |
| [Select an edge](#root-selection-from-branch-lengths) | [rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rooting.h) | `crpx_tree_root_midpoint()`, `crpx_tree_root_minvar()`, `crpx_tree_root_mad()` |
| [Move the root](#rooting-inside-an-edge) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_reroot()`, `crpx_tree_reroot_edge()` |
| [Scale edges](#assigning-branch-lengths) · [OLS and NNLS](#fitting-a-fixed-topology) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_lengths_normalise()`, `crpx_tree_length_model_assign()` |

The [consensus chapter](summaries.md#shared-rooting) describes `crpx_tree_space_root_compact()` in `treespace_rooting.h` for a common reference across trees.

## Rooting inside an edge

`crpx_tree_reroot_edge(tree, child, fraction, policy, &root)` places a binary root inside the edge from `child`'s parent to `child`. The fraction is measured from the parent.

- `CRPX_TREE_REUSE_BINARY_ROOT` suppresses the old bifurcating root, joins its two incident lengths, and reuses that vertex ID as the new root. This keeps node count fixed and leaves a strictly binary tree binary. The root label remains attached to its reused ID and therefore moves with it.
- `CRPX_TREE_KEEP_OLD_ROOT` appends one new root, keeping the old root vertex and its label at their former location. The old root can become unary. This also handles an implementation root of degree three or higher; a degree-three root becomes bifurcating after edge reorientation.

Both policies preserve vertex IDs and tip names. Internal labels remain vertex-attached; the downstream application must reassess support values or other annotations whose biological meaning depends on the original topology. Root stem metadata follows the new root and is excluded from pairwise tip distances. Unknown lengths propagate through sums/splits as unknown; signed lengths remain supported by the general representation, and unrepresentable sums return `OVERFLOW`.

A unary storage root returns `CRPX_ERROR_UNSUPPORTED`. Resolve its stem chain before rerooting. If the root has more than two children, use `CRPX_TREE_KEEP_OLD_ROOT`. Reuse requires a binary root.

Fractions zero and one place a binary root on the selected edge, adding a zero-length segment when the original length is known. This preserves a tip even when rooting exactly at its edge endpoint. To root at an existing internal vertex without inserting an extra zero segment, use `crpx_tree_reroot()` instead. A zero-length edge permits any fraction but supplies no unique geometric placement.

The operation prepares replacement connectivity, lengths and label pointers in $O(\mathrm{capacity})$ temporary storage. The tree retains ownership of its label strings. A failed check or allocation preserves the tree, its capacity, its revision and the output argument.

## Root selection from branch lengths

`rooting.h` provides midpoint, minimum-variance and minimal ancestor deviation (MAD) root selection in `curupixa_phylogenetics`. Each function reads a tree and returns an edge, a position along that edge and the value of its objective. Root selection leaves the tree unchanged. A separate call to `crpx_tree_reroot_edge()` applies the selected location.

The stored root supplies an orientation for traversal. These calculations search the entire metric tree, treating an existing binary root as a subdivision of an edge. The resulting location is an estimate of the biological root under the assumptions of the selected method. Applying that location preserves the topology and distances between tips. The resulting root-to-tip distances may differ.

### Input and output

Supply a structurally valid tree with at least two tips and complete, finite, non-negative lengths on every edge. The root stem is ignored. Multifurcations and unary internal vertices are accepted. A unary storage root is rejected with `CRPX_ERROR_UNSUPPORTED`, because traversing its stem would add a terminal vertex without a taxon. Remove that stem or supply a different representation before selecting a root.

A `crpx_root_location` contains `child`, `fraction` and `score`. The selected edge joins `child` to its parent in the input tree. If its length is $l$, the returned position is $x=l\,\mathtt{fraction}$ from the parent. Fractions zero and one denote existing vertices; a zero-length edge is represented with fraction zero. The location refers to the input node IDs and orientation, so calculate it again after editing the tree.

The methods minimise different quantities. Midpoint returns the maximum distance from its root to a tip, in the input length units. Minimum variance returns the population variance of root-to-tip distances, in squared input units. MAD returns a dimensionless root-mean-square deviation between zero and one. Compare scores within a single method because their units differ.

Exactly equal calculated scores are resolved by the smallest child ID, with the smallest fraction on a constant edge. Floating-point rounding can resolve mathematically tied candidates differently after changing the representation. Several adjacent edges can represent the same optimal vertex, and a connected set of zero-length edges can represent the same metric point. The interface returns one representative rather than enumerating tied locations.

### Using a selected location

```c
#include <curupixa/phylogenetics.h>

crpx_status apply_mad (crpx_tree *tree)
{
  /* Inspect the optimum before changing any edges. */
  crpx_root_location location;
  crpx_status status = crpx_tree_root_mad (tree, NULL, &location);
  if (status == CRPX_OK) {
    crpx_node_id root;
    status = crpx_tree_reroot_edge (tree, location.child, location.fraction,
                                   CRPX_TREE_KEEP_OLD_ROOT, &root);
  }
  return status;
}
```

Before [applying a location](#rooting-inside-an-edge), check how the chosen policy affects node labels and arrays indexed by node ID. Reusing a binary root moves its label. Keeping it may leave a unary vertex.

Passing `NULL` as the calculation workspace allocates temporary storage. For repeated calculations, construct a `crpx_rooting_workspace` with `crpx_rooting_workspace_new()`, pass it to any of the three methods, and release it with `crpx_rooting_workspace_free()`. Capacity is retained between calls, including calls on unrelated trees. No tree pointer is retained. Concurrent calculations may share a read-only tree when each uses a separate workspace. Outputs remain unchanged on failure.

### Midpoint

Let $d(u,v)$ be the sum of edge lengths on the path between two points. Find a pair of tips $a,b$ attaining the diameter
$$
D=\max_{i,j}d(i,j).
$$
The midpoint root lies halfway along their path. Equivalently, it minimises
$$
M(r)=\max_i d(r,i),\qquad M(r_*)=D/2.
$$
Two traversals identify diameter endpoints. Distances from both endpoints then locate the centre by examining the edges. This requires $O(v)$ time and storage for $v$ stored vertices, including multifurcations. An all-zero tree has score zero and an arbitrary representative root determined by the tie rule.

Midpoint rooting uses equality of accumulated evolutionary distance as a guide to ancestry. Strong rate differences can displace the selected root even when the topology and branch lengths are known accurately. Mai, Sayyari and Mirarab give a linear-time treatment alongside their minimum-variance method [1].

### Minimum variance

For $n$ tips, define
$$
\bar d(r)=\frac{1}{n}\sum_i d(r,i),\qquad
V(r)=\frac{1}{n}\sum_i\bigl(d(r,i)-\bar d(r)\bigr)^2.
$$
Consider an edge of length $l$ directed from its stored parent $p$ to child $c$, and let $C$ be the tips on the child side. Moving the root a distance $x$ along this edge increases distances to tips outside $C$ by $x$ and decreases distances to tips inside $C$ by $x$. Write $s_i=-1$ for $i\in C$ and $s_i=1$ otherwise. Then
$$
d(r(x),i)=d(p,i)+s_i x,
$$
so
$$
V(r(x))=V(p)+B x+A x^2,
$$
where
$$
A=1-\bar s^2,\qquad
B=2\left[\frac{1}{n}\sum_i s_i d(p,i)-\bar s\,\bar d(p)\right],\qquad
\bar s=1-\frac{2|C|}{n}.
$$
For $A>0$, the minimum on this edge is
$$
x_* = \min\left(l,\max\left(0,-\frac{B}{2A}\right)\right).
$$
Subtree tip counts and distance sums provide the coefficients in constant time per edge. Propagating the quadratic to the child supplies the variance needed for the next edge. The global minimum is found in $O(v)$ time with $O(v)$ storage. This is the objective introduced by Mai, Sayyari and Mirarab [1]. Each tip has equal weight, giving the population variance with denominator $n$.

### Minimal ancestor deviation

For a candidate root $r$, let $\alpha_r(i,j)$ be the last common ancestor of tips $i,j$ under the induced orientation. For a positive-distance pair, define
$$
\delta_{ij}(r)
=\frac{d(\alpha_r(i,j),i)-d(\alpha_r(i,j),j)}{d(i,j)}.
$$
The common path from the root to the ancestor cancels, giving the useful identity
$$
\delta_{ij}(r)=\frac{d(r,i)-d(r,j)}{d(i,j)}.
$$
The implemented MAD objective is the A1-B1 definition of Tria, Landan and Dagan [2]: the root-mean-square relative deviation over tip pairs,
$$
R(r)=\left[\frac{1}{|P|}\sum_{(i,j)\in P}\delta_{ij}(r)^2\right]^{1/2}.
$$
For strictly positive tip distances, $P$ contains all $\binom n2$ unordered pairs. On trees containing zero-length paths, Curupixa omits pairs with $d(i,j)=0$ from both the numerator and denominator. If no positive-distance pair remains, MAD returns `CRPX_ERROR_INVALID_ARGUMENT`. Packages that replace zero lengths with a small constant can give different estimates for coincident tips.

On an edge, pairs on the same side have constant deviations. For a pair straddling the edge, the difference of root-to-tip distances changes linearly with root position, so its squared deviation is quadratic. Summing these contributions gives
$$
S(r(x))=S(p)+B_e x+A_e x^2,\qquad S(r)=|P|R(r)^2.
$$
We minimise this quadratic on each edge, including endpoints. Its constant term includes same-side pairs as well as straddling pairs. Omitting same-side contributions would compare different objectives between candidate edges.

To accumulate coefficients efficiently, traverse from each tip $i$. For a directed edge away from $i$, let $u$ be its near endpoint, $q=d(i,u)$, and $J$ the tips beyond its far endpoint. Accumulate the subtree sums
$$
H_1=\sum_{j\in J,\ d(i,j)>0}\frac{1}{d(i,j)},\qquad
H_2=\sum_{j\in J,\ d(i,j)>0}\frac{1}{d(i,j)^2}.
$$
The contribution to the quadratic along this direction is
$$
A_i=4H_2,\qquad B_i=4(2qH_2-H_1).
$$
If this direction reverses the stored edge, substitute $y=l-x$, giving coefficients $A_i$ and $-B_i-2A_i l$ in the stored direction. Each straddling pair is encountered from both tips; dividing accumulated coefficients by two counts it once. The initial value of $S$ is calculated at the stored root and propagated across edges. Each source-tip traversal takes $O(v)$ time and reuses the same arrays, giving $O(nv)$ time and $O(v)$ scratch. For ordinary phylogenetic trees, $v=O(n)$ and the time is quadratic in tip count.

The original MAD formulation assumes contemporaneous taxa. It evaluates departures from equal ancestral distances without changing the supplied branch lengths. Applying it to serially sampled taxa would require a separate justification or an extension incorporating sampling times.

### Numerical calculations and validation

Lengths are internally divided by the maximum edge length, and accumulated quantities use `long double`. Scores for midpoint and minimum variance are converted back to their original units. A score exceeding the finite `double` range returns `CRPX_ERROR_OVERFLOW`; conversion to `double` can underflow for extremely small variance. Long double precision and range depend on the platform, and nearly tied minima should be interpreted accordingly.

`test_rooting` compares selected locations and scores with independent numerical minimisation on every edge. Its reference distances come from all-pairs shortest paths, and MAD is calculated directly from pairwise root-to-tip differences. Tests also apply the selected roots and check preservation of tip identities and pairwise distances. Fixtures cover ultrametric and non-ultrametric trees, two-tip trees, multifurcations, unary internal vertices, zero lengths and invalid inputs.

### References

- [1] Mai U, Sayyari E, Mirarab S (2017). Minimum variance rooting of phylogenetic trees and implications for species tree reconstruction. *PLOS ONE* 12: e0182238. [doi:10.1371/journal.pone.0182238](https://doi.org/10.1371/journal.pone.0182238).

- [2] Tria FDK, Landan G, Dagan T (2017). Phylogenetic rooting using minimal ancestor deviation. *Nature Ecology & Evolution* 1: 0193. [doi:10.1038/s41559-017-0193](https://doi.org/10.1038/s41559-017-0193). The [authors' manuscript](https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen/mad-preprint.pdf) includes the detailed algorithm and alternative definitions.

## Assigning branch lengths

Use `<curupixa/tree_lengths.h>` to assign weights to a fixed topology. Use a common unit across observations or normalise each tree first. [Weighted RF and branch scores](distances.md#tree-comparisons) use the resulting lengths. Topological RF, greedy dSPR, quartet agreement and DL/ILS count relationships or events independently of the assigned lengths.

### Normalisation and missing lengths

`crpx_tree_lengths_normalise(tree,&copy,&original_total)` returns a copy whose non-root edges sum to one. The stem retains its annotation. Save the optional `original_total` to restore the scale. Every edge must have a finite non-negative length and the sum must be positive and representable.

`crpx_tree_lengths_uniform(tree,1,&copy)` sets every non-root length to one in a copy, including previously measured edges. It preserves the stem and other annotations. To supply a fallback for individual missing lengths, use `crpx_tree_branch_length_or()` with a finite default or NaN.

`crpx_tree_length_options_init()` enables normalisation and requires complete lengths. Set `missing=CRPX_LENGTHS_UNIT_IF_ABSENT` to use one per stored edge when all lengths are absent. This choice emits an INFO diagnostic. Partial annotations return an error. Subdividing an edge with a degree-two vertex increases the unit path length by one.

For `crpx_tree_patristic_distance()` and `crpx_tree_patristic_matrix()` pass NaN as `missing_length` to require complete lengths or 1 to fill individual gaps. Path difference compares two such distance matrices.

### Prepared distribution and assignment

`crpx_tree_length_model_new()` prepares conditional means (`CRPX_LENGTHS_FEATURE_MEAN`) or a mean patristic matrix for ordinary (`CRPX_LENGTHS_OLS`) or non-negative (`CRPX_LENGTHS_NNLS`) least squares. Inputs need the same unique taxa and logical rootedness. Multiplicity times an optional nonnegative likelihood factor defines each observation’s weight. Entries with zero weight are excluded. Normalisation divides each observation by its own total before pooling. Disable it only when raw input scales are comparable. A posterior sample ordinarily already includes likelihood through its sampling frequency; extra likelihood weighting is a deliberate change of distribution. The preparation owns its names and statistics and retains no input pointers. It is immutable and shareable; assignment scratch belongs to each call.

`crpx_tree_length_model_assign(model,target,&copy)` clones the target, retaining its labels, logical rootedness and root stem. This can be applied to consensus, HIPSTR, sampled topologies or representatives after their scores have been calculated.

To fit a medoid to its cluster, build a tree space from the members identified by the representative's `assignments`, with their original weights, and fit only that cluster. An unmodified medoid is an observed member with its source lengths; an optionally fitted copy retains that topology but has derived lengths.

For feature means, sum all segments of an identical feature within each observation, then average those totals conditional on that feature occurring. Features are clades for rooted collections and canonical bipartitions for unrooted collections; terminal features are included. Two root-child edges of an unrooted binary storage root represent one split, so their weights are summed. The conditional mean is $\bar l_f=\sum_{t:f\in t}w_t l_{tf}/\sum_{t:f\in t}w_t$. Duplicate segments in a target share this identifiable total equally. An unseen feature stays missing and generates a WARNING.

Expected preparation work is $O(\sum_t V_t\lceil T/64\rceil)$ plus name lookup costs, with hash-indexed exact 64-bit feature masks. Retained statistics require $O(F\lceil T/64\rceil)$ storage for $F$ distinct features. Conditional means on different splits need not sum to one on an arbitrary target; call normalisation afterwards if that is wanted.

### Fitting a fixed topology

Supply a complete matrix in its original units with `crpx_tree_length_model_new_from_distances()` or use the mean patristic matrix from a tree sample. Row labels must be unique and match the target tips. A matrix supplies no root, so the same model accepts rooted and unrooted targets. A model prepared from trees retains the sample’s logical rooting requirement.

On a fixed target topology fit $\min_l\sum_{i<j}(\bar d_{ij}-\sum_{e\in P(i,j)}l_e)^2$. The path-incidence matrix uses unrooted splits regardless of the target's biological rootedness. Distances identify only the combined length along a unary path or across a degree-two root. Identical columns form one group and its fitted total is shared equally. A unary edge above all taxa has zero contribution and receives zero; the root stem itself remains untouched. Multifurcations are supported. Pivoted Householder QR (`crpx_lstsq`) avoids normal equations and reports numerical rank failure.

Ordinary least squares retains negative estimates and logs a warning. [NNLS](numerics.md#non-negative-least-squares) constrains all lengths to be non-negative and refits the remaining edges when a constraint binds. Zero-length edges remain present. Check for strict positivity separately if a time model requires it.

```c
#include <curupixa/phylogenetics.h>

crpx_status fit_matrix (const struct crpx_distance_matrix_struct *matrix,
                        const char *const *labels, const crpx_tree *tree, crpx_tree **out)
{
  /* Labels follow matrix rows. Existing edge lengths are replaced in the copy. */
  crpx_tree_length_model *model = NULL;
  *out = NULL;
  crpx_status s = crpx_tree_length_model_new_from_distances (matrix, labels, CRPX_LENGTHS_NNLS, &model);
  if (s == CRPX_OK) s = crpx_tree_length_model_assign (model, tree, out);
  crpx_tree_length_model_free (model);  /* The caller owns the fitted tree. */
  return s;
}
```

A topology search can compare residual sums of squares or use minimum evolution, which compares the sums of estimated edge lengths. These criteria can favour different topologies. Balanced minimum evolution (BME) uses topology-dependent weights on the input distances. `crpx_tree_length_model_assign()` keeps the topology fixed.

Preparing the mean patristic matrix takes $O(\sum_t V_t T)$ work and $O(T^2)$ retained storage. Reuse the packed matrix across target topologies. Each dense QR fit takes $O(T^2 E^2)$ work and $O(T^2 E)$ storage for $E$ distinct target splits. NNLS adds $O(E^2)$ work per active-set update. Budget for two dense arrays of $\binom{T}{2} E$ doubles during QR. For 500 tips and 997 splits these alone need about 1.85 GiB. Construction and assignment return a status and set the output pointer to `NULL` on failure.

For a tree sample, choose the weighting and normalisation before fitting.

```c
#include <curupixa/phylogenetics.h>

crpx_status fit_lengths (const crpx_tree_space *space, const crpx_tree *representative,
                         crpx_tree **annotated)
{
  crpx_tree_length_options options;
  crpx_tree_length_options_init(&options); /* normalise observations, require lengths */
  crpx_tree_length_model *model = NULL;
  *annotated = NULL;
  crpx_status status = crpx_tree_length_model_new(space, NULL, CRPX_LENGTHS_OLS,
                                                 &options, &model);
  if (status == CRPX_OK)
    status = crpx_tree_length_model_assign(model, representative, annotated);
  /* On success the caller releases the fitted copy with crpx_tree_free(). */
  crpx_tree_length_model_free(model);
  return status;
}
```

- Cavalli-Sforza and Edwards (1967), *Phylogenetic analysis: models and estimation procedures*, Evolution 21:550–570, doi:[10.1111/j.1558-5646.1967.tb03411.x](https://doi.org/10.1111/j.1558-5646.1967.tb03411.x): least-squares tree estimation.
- [Desper and Gascuel (2002)](https://doi.org/10.1089/106652702761034136). Ordinary and balanced minimum-evolution tree searches.
- [Linear algebra](numerics.md#linear-algebra) describes the full-rank pivoted QR solver used to fit lengths to a fixed topology.

## Tip diversity loss

`crpx_tree_tip_diversity_loss(tree, CRPX_LENGTHS_REQUIRE, loss, nodes)` returns the decrease in phylogenetic diversity when each tip is removed separately. Supply space for `crpx_tree_node_count(tree)` doubles. Read `loss[tip]` in the original length units. Internal entries are zero. For several deletions, see the [Taxon scores and diversity chapter](taxon-scores.md#selecting-a-diverse-subset). It accounts for changes in the remaining tips after each deletion.

Rooted diversity sums the lengths connecting the tips to the root, excluding the stem. An edge disappears when its only descendant tip disappears. Unrooted diversity sums the lengths connecting the tips to one another. An edge disappears when either side contains only the removed tip. In a two-tip unrooted tree each tip therefore accounts for the entire path. Losses from separate deletions need not add up to the loss from a joint deletion.

Postorder accumulation gives each subtree’s tip count and the bitwise exclusive OR of its tip IDs. For a singleton the latter gives the tip ID directly. Applying exclusive OR with the whole tree’s value identifies a singleton on the opposite side. This handles unary paths and multifurcations in $O(V)$ time and storage for $V$ nodes. Require complete non-negative lengths or explicitly use `CRPX_LENGTHS_UNIT_IF_ABSENT` for a tree without lengths. The latter counts the halves of an unrooted degree-two storage root as one edge. Partial lengths return an error.

- [Faith (1992)](https://doi.org/10.1016/0006-3207(92)91201-3) defines phylogenetic diversity using the lengths connecting the selected taxa.

## Edge transformations

`crpx_tree_lengths_transform(tree, mode, epsilon, missing, &copy, &divisor)` returns an independent copy in linear time and space. Use `crpx_tree_free()` afterwards. The optional divisor reports the applied scale. All modes preserve polytomies, logical rootedness and the root stem. Use CRPX_LENGTHS_REQUIRE for complete nonnegative edges. CRPX_LENGTHS_UNIT_IF_ABSENT supplies unit lengths if all are absent. Partial annotations fail.

| Mode | Operation |
| --- | --- |
| CRPX_SCALE_ORIGINAL | Retain values |
| CRPX_SCALE_NODAL | Replace lengths above epsilon by one and the rest by zero |
| CRPX_SCALE_AVERAGE | Divide by the mean metric edge length |
| CRPX_SCALE_RESIZED | Divide by the number of metric vertices |
| CRPX_SCALE_TOTAL | Divide by total length |
| CRPX_SCALE_BOUNDED | Divide lengths above epsilon by the smallest such length, retaining shorter lengths |

The first two modes report divisor one. Undefined divisors return INVALID_ARGUMENT. In an unrooted tree a degree-two storage root divides one edge. Sum its two lengths before applying a threshold or counting edges and preserve their proportions on output. Other unary subdivisions remain separate. A declared rooted tree counts its root as a vertex. To count unrooted internodes, unroot a copy first. Unit path length counts edges, so subtract one for the number of intervening vertices on an ordinary unsuppressed tip path.

- [super_distance](https://github.com/leomrtns/super_distance) motivates these alternative scalings for combining gene trees.

## Incomplete pair observations

Use `crpx_tree_length_model_new_from_observations()` with a labelled distance matrix and CRPX_LENGTHS_OLS or CRPX_LENGTHS_NNLS. Pass the model to `crpx_tree_length_model_assign()` as above. The least-squares design contains only finite pairs, so a missing distance has zero influence. Assignment needs at least as many observations as distinct fitted edges. A rank-deficient design can fail to identify the lengths even then. For nonnegative fitted lengths use `crpx_tree_patristic_matrix()` to predict missing pairs in the returned leaf order. Preserve measured values if filling the original matrix.
