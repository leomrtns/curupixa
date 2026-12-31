# Roots and branch lengths

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

If the stored root is already correct, [declare the interpretation](trees.md#logical-rootedness-and-downstream-migration). If you know where the root belongs, move it to a vertex or a point along an edge. With complete branch lengths you can also estimate a location from the distances to tips. For trees that lack lengths, [fit them on a copy](#assigning-branch-lengths) using other observations.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Tip diversity loss](#tip-diversity-loss) · [Transform edges](#edge-transformations) · [Fit observed pairs](#incomplete-pair-observations) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_lengths_transform()`, `crpx_tree_length_model_new_from_incomplete_distances()` |
| [Select an edge](#root-selection-from-branch-lengths) | [rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rooting.h) | `crpx_tree_root_midpoint()`, `crpx_tree_root_minvar()`, `crpx_tree_root_mad()` |
| [Move the root](#rooting-inside-an-edge) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_reroot()`, `crpx_tree_reroot_edge()` |
| [Scale edges](#assigning-branch-lengths) · [OLS and NNLS](#fitting-a-fixed-topology) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_lengths_normalise()`, `crpx_tree_length_model_assign()` |

The [consensus chapter](summaries.md#shared-rooting) describes `crpx_tree_space_root_at_reference_tip()` in `treespace_rooting.h` for a common reference across trees.

## Rooting inside an edge

`crpx_tree_reroot_edge(tree, child, fraction, policy, &root)` places a binary root on the incoming edge of `child`. Measure the fraction from the parent. For instance, a fraction of 0.25 on an edge of length 8 leaves lengths 2 on the parent's side and 6 on the child's. Applying the change marks the tree rooted and warns if it was already rooted.

- `CRPX_TREE_REUSE_BINARY_ROOT` suppresses the old bifurcating root, joins its two incident lengths, and reuses that vertex ID as the new root. This keeps node count fixed and leaves a strictly binary tree binary. The root label remains attached to its reused ID and therefore moves with it.
- `CRPX_TREE_KEEP_OLD_ROOT` adds one new root. The old root and its label stay at their former location. A binary root then has just one child (a unary node). A root of degree three becomes bifurcating.

Both policies preserve vertex IDs and tip names. Internal labels stay with their vertices. Reassess support values or other annotations whose biological meaning depends on the original topology. The stem length above the root follows the new root and contributes to no pairwise tip distance.

When a tree has some measured edges, a reroot that joins or divides a partly measured path first substitutes one for a missing segment. Each missing half of a binary storage root on an unrooted input receives 0.5. For example, joining a measured half of 3 to a missing half gives 3.5. The warning identifies the substitution. If all non-stem lengths are absent, rerooting preserves a topology-only tree. Rerooting accepts signed lengths. An unrepresentable sum gives `CRPX_ERROR_OVERFLOW`.

A unary storage root returns `CRPX_ERROR_UNSUPPORTED`. Resolve its stem chain before rerooting. If the root has more than two children, use `CRPX_TREE_KEEP_OLD_ROOT`. Reuse requires a binary root.

Fractions zero and one place a binary root on the selected edge, adding a zero-length segment when the original length is known. This preserves a tip even when rooting exactly at its edge endpoint. To root at an existing internal vertex without inserting an extra zero segment, use `crpx_tree_reroot()` instead. A zero-length edge permits any fraction but supplies no unique geometric placement.

The operation prepares replacement connectivity, lengths and label pointers in $O(\mathrm{capacity})$ temporary storage. The tree retains ownership of its label strings. A failed check or allocation preserves the tree, its capacity, its revision and the output argument.

## Root selection from branch lengths

To estimate a root without an outgroup, choose a criterion for how closely distances to the tips should agree. Each method in `rooting.h` returns the best edge, the position along it and a score. The input stays unchanged until you call `crpx_tree_reroot_edge()`.

| Method | Criterion to minimise | Score units |
| --- | --- | --- |
| `crpx_tree_root_midpoint()` | Greatest distance from root to tip | Input length |
| `crpx_tree_root_minvar()` | Population variance of all root-to-tip distances | Squared length |
| `crpx_tree_root_mad()` | Root mean square of the relative difference in ancestral distances over tip pairs (minimal ancestor deviation, MAD) | Dimensionless, from 0 to 1 |

The search covers every point of every edge, treating a binary storage root as an edge subdivision. The biological interpretation depends on the method's assumptions. Applying the result preserves unrooted relationships and distances between tips. Root-to-tip distances may change.

### Input and output

Supply a structurally valid tree with at least two tips. Root estimation uses observed finite non-negative lengths and supplies one for missing edges with a warning. An unrooted binary storage root divides one unit across its two halves. The root stem is ignored. Multifurcations and unary internal vertices are accepted. A unary storage root is rejected with `CRPX_ERROR_UNSUPPORTED`, because traversing its stem would add a terminal vertex without a taxon. Remove that stem or supply a different representation before selecting a root.

In `crpx_root_location`, `child` identifies an edge from its parent in the input and `score` gives the minimum in the table above. For an edge of length $l$, the position lies $x=l\,\mathtt{fraction}$ from the parent. Fractions zero and one denote existing vertices. Zero-length edges have fraction zero. Recalculate the location after any tree edit.

Compare scores only within a method because their units differ. A small variance indicates similar root-to-tip distances in the chosen units. A small MAD indicates similar ancestral distances relative to the path length for each pair. The midpoint score equals half the tree’s diameter. A systematic change in evolutionary rate can still bias the inferred location.

For exactly equal computed scores, the result uses the smallest child ID and then the smallest fraction. Adjacent edges can represent the same vertex. Connected zero-length edges can represent the same point. Rounding can break ties differently after a change in representation.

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

Minimum-variance rooting gives equal weight to each of the $n$ tips. For candidate root $r$, calculate the mean distance and population variance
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

Minimal ancestor deviation (MAD) measures how much farther a pair's most recent common ancestor lies from one tip than from the other. Relative to each pair's path length, what is the size of this discrepancy? For candidate root $r$, let $\alpha_r(i,j)$ be the most recent common ancestor of tips $i,j$. For a positive-distance pair, define
$$
\delta_{ij}(r)
=\frac{d(\alpha_r(i,j),i)-d(\alpha_r(i,j),j)}{d(i,j)}.
$$
The common path from the root to the ancestor cancels, giving the useful identity
$$
\delta_{ij}(r)=\frac{d(r,i)-d(r,j)}{d(i,j)}.
$$
For the set $P$ of unordered pairs at positive distance, take the root mean square as in the A1-B1 definition of Tria, Landan and Dagan [2],
$$
R(r)=\left[\frac{1}{|P|}\sum_{(i,j)\in P}\delta_{ij}(r)^2\right]^{1/2}.
$$
With strictly positive tip distances, $P$ contains all $\binom n2$ unordered pairs. Otherwise omit pairs with $d(i,j)=0$ from both numerator and denominator. If none remain, MAD returns `CRPX_ERROR_INVALID_ARGUMENT`. Packages that replace zero lengths with a small constant can give different estimates for coincident tips.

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
If this direction reverses the stored edge, substitute $y=l-x$, giving coefficients $A_i$ and $-B_i-2A_i l$ in the stored direction. Each straddling pair is encountered from both tips. Dividing the accumulated coefficients by two counts it once. Calculate the initial value of $S$ at the stored root and propagate it across edges.

Each traversal from one tip takes $O(v)$ time and reuses the same arrays, giving $O(nv)$ time and $O(v)$ working storage. For ordinary phylogenetic trees, $v=O(n)$ and the time is quadratic in tip count.

The original MAD formulation assumes contemporaneous taxa. It evaluates departures from equal ancestral distances without changing the supplied branch lengths. Applying it to serially sampled taxa would require a separate justification or an extension incorporating sampling times.

### Numerical calculations and validation

For numerical stability the calculation divides all lengths by the maximum edge length when positive and accumulates sums in `long double`. Midpoint and minimum-variance scores are converted back to their original units. A score exceeding the finite `double` range returns `CRPX_ERROR_OVERFLOW`. Very small variances can underflow on conversion to `double`. Interpret nearly tied minima with care because `long double` precision and range depend on the platform.

`test_rooting` compares selected locations and scores with independent numerical minimisation on every edge. Its reference distances come from all-pairs shortest paths, and MAD is calculated directly from pairwise root-to-tip differences. Tests also apply the selected roots and check preservation of tip identities and pairwise distances. Fixtures cover ultrametric and non-ultrametric trees, two-tip trees, multifurcations, unary internal vertices, zero lengths and invalid inputs.

### References

- [1] Mai U, Sayyari E, Mirarab S (2017). Minimum variance rooting of phylogenetic trees and implications for species tree reconstruction. *PLOS ONE* 12: e0182238. [doi:10.1371/journal.pone.0182238](https://doi.org/10.1371/journal.pone.0182238).

- [2] Tria FDK, Landan G, Dagan T (2017). Phylogenetic rooting using minimal ancestor deviation. *Nature Ecology & Evolution* 1: 0193. [doi:10.1038/s41559-017-0193](https://doi.org/10.1038/s41559-017-0193). The [authors' manuscript](https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen/mad-preprint.pdf) includes the detailed algorithm and alternative definitions.

## Assigning branch lengths

Use `<curupixa/tree_lengths.h>` to estimate edge lengths on a given tree. Use a common unit across observations or normalise each tree first. [Weighted Robinson–Foulds (RF) distances and branch scores](distances.md#tree-comparisons) depend on the resulting lengths. Topological RF distance, estimated numbers of subtree moves, quartet agreement and counts of duplication, loss or incomplete lineage sorting events depend on topology alone.

### Normalisation and missing lengths

`crpx_tree_lengths_normalise(tree, &copy, &original_total)` returns a copy whose non-root edges sum to one. The stem retains its annotation. The function retains measured non-negative lengths and supplies unit weights for missing edges before scaling. If every edge is zero it warns, assigns equal shares per biological edge and reports an original total of zero. A single vertex has no edges to normalise. With a positive total, the optional `original_total` restores the completed tree’s scale. Pass `NULL` for that argument if the total might exceed the range of a double.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  crpx_tree *tree = NULL, *copy = NULL;
  double original;
  crpx_status s = crpx_tree_new_from_newick ("[&R] (A:2,B:3,C:5);", &tree, NULL);
  if (!s) s = crpx_tree_lengths_normalise (tree, &copy, &original);
  if (!s) {
    /* The first child is A. Its length is now 2/10 of the original total. */
    crpx_node_id a = crpx_tree_first_child (copy, crpx_tree_root (copy));
    double length;
    s = crpx_tree_get_branch_length (copy, a, &length);
    if (!s) printf ("Original total %.1f, scaled A %.1f\n", original, length);
  }
  crpx_tree_free (copy);
  crpx_tree_free (tree);
  return s != CRPX_OK;
}
```

`crpx_tree_lengths_uniform(tree,1,&copy)` sets every non-root length to one in a copy, including previously measured edges. It preserves the stem and other annotations. To supply a fallback for individual missing lengths, use `crpx_tree_get_branch_length_or()` with a finite default or NaN.

`crpx_tree_length_options_init()` enables normalisation and selects `CRPX_LENGTHS_UNIT_IF_MISSING`. It preserves every observed length and gives each missing edge one unit, or 0.5 per missing half at an unrooted binary storage root. The library warns when filling a gap. `CRPX_LENGTHS_REQUIRE` requires measurements everywhere. `CRPX_LENGTHS_UNIT_IF_ABSENT` accepts a wholly unannotated tree and rejects partial annotations.

Other calculations use branch length as a model parameter. A zero evolutionary time gives an identity transition matrix in a fixed-length discrete character likelihood. Independent contrasts and the scalar Brownian fit require positive branch variances. Dated clocks require explicit times or rates. Supplying unit edges to those models is a modelling decision. A caller can request a completed tree using `crpx_tree_lengths_transform(tree, CRPX_SCALE_ORIGINAL, 0, CRPX_LENGTHS_UNIT_IF_MISSING, &copy, NULL)` and validate the model’s remaining requirements. [Character likelihoods](characters.md) · [Continuous traits](traits.md)

A patristic distance is the sum of lengths along the path between two tips. For `crpx_tree_patristic_distance()` and `crpx_tree_patristic_matrix()` pass `NAN` as `missing_length` to require complete lengths or 1 to fill individual gaps. Path difference compares two such distance matrices.

### Prepared distribution and assignment

From a tree sample, `crpx_tree_length_model_new()` can estimate the mean length of each observed clade or split (`CRPX_LENGTHS_FEATURE_MEAN`). Alternatively, prepare a mean matrix of tip distances for ordinary least squares (OLS, `CRPX_LENGTHS_OLS`) or non-negative least squares (NNLS, `CRPX_LENGTHS_NNLS`). Use the same unique tip names and the same rooted or unrooted interpretation throughout.

Each observation's weight is its multiplicity times an optional non-negative likelihood factor. Entries of weight zero are excluded. A posterior sample ordinarily incorporates likelihood through sampling frequency. Adding a likelihood factor changes the distribution. Normalisation divides each observation by its own total before averaging. Disable it only when raw input scales are comparable.

Share the resulting immutable model across workers. It owns copies of names and statistics, so you may release the observations after construction. Each assignment uses separate temporary storage. Release the model with `crpx_tree_length_model_free()` after the last assignment.

`crpx_tree_length_model_assign(model,target,&copy)` clones the target, retaining its labels, logical rootedness and root stem. Use this after calculating scores for a [consensus or representative tree](summaries.md) or to give a sampled topology branch lengths.

A medoid is an observed tree chosen to represent a cluster. To estimate lengths for its topology from that cluster, build a tree space from the members identified by the representative's `assignments`, with their original weights. Fit only that cluster. The original medoid retains its source lengths.

In a rooted sample, identify an edge by its descendant tips (a clade). In an unrooted sample, use the two groups of tips it separates (a split), treating the two orientations as identical. Include terminal edges. Add lengths of repeated occurrences within one tree first, such as the two halves of an unrooted edge divided by a binary storage root.

For a clade or split $f$, let $l_{tf}$ be that total length in tree $t$ and $w_t$ the tree weight. The conditional mean $\bar l_f=\sum_{t:f\in t}w_t l_{tf}/\sum_{t:f\in t}w_t$ uses only trees containing $f$. Divide the estimate equally among repeated segments of the target. An unseen clade or split stays missing and generates a warning.

For $T$ tips and $V_t$ nodes in tree $t$, hashing exact bit sets in 64-bit words takes expected $O(\sum_t V_t\lceil T/64\rceil)$ work plus name lookups. Storage for $F$ distinct clades or splits is $O(F\lceil T/64\rceil)$. Conditional means on a new topology may sum to a value other than one. Normalise the fitted tree afterwards if needed.

### Fitting a fixed topology

Supply a complete matrix in its original units with `crpx_tree_length_model_new_from_distances()` or use the mean patristic matrix from a tree sample. Row labels must be unique and match the target tips. A matrix supplies no root, so the same model accepts rooted and unrooted targets. A model prepared from trees retains the sample’s logical rooting requirement.

For a fixed topology, let $P(i,j)$ contain the edges on the path between tips $i,j$, and let $\bar d_{ij}$ denote their observed or mean distance. Fit lengths $l_e$ by minimising $\sum_{i<j}(\bar d_{ij}-\sum_{e\in P(i,j)}l_e)^2$. Each row in the design matrix marks the edges on one path, using unrooted splits even on rooted trees. Multifurcations are allowed.

Distances identify only the combined length along a unary path or across a degree-two root. Group identical columns and share the fitted total equally among those edges. An edge with all taxa below it lies on no tip-to-tip path and receives zero. The root stem retains its original annotation. The solver uses a pivoted Householder QR factorisation (`crpx_least_squares_solve()`) to avoid forming normal equations and to detect numerical rank failure.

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

With $T$ tips and $V_t$ nodes in tree $t$, preparing the mean patristic matrix takes $O(\sum_t V_t T)$ work and $O(T^2)$ retained storage. Reuse the packed matrix across target topologies. Each dense QR fit takes $O(T^2 E^2)$ work and $O(T^2 E)$ storage for $E$ distinct target splits. NNLS adds $O(E^2)$ work per update of the set of constrained edges. Allow for two dense arrays of $\binom{T}{2} E$ doubles during QR. For 500 tips and 997 splits these alone need about 1.85 GiB. Construction and assignment return a status and set the output pointer to `NULL` on failure.

For a tree sample, choose the weighting and normalisation before fitting.

```c
#include <curupixa/phylogenetics.h>

crpx_status fit_lengths (const crpx_tree_space *space, const crpx_tree *representative,
                         crpx_tree **annotated)
{
  crpx_tree_length_options options;
  crpx_tree_length_options_init (&options); /* normalise observations, require lengths */
  crpx_tree_length_model *model = NULL;
  *annotated = NULL;
  crpx_status status = crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS,
                                                 &options, &model);
  if (status == CRPX_OK)
    status = crpx_tree_length_model_assign(model, representative, annotated);
  /* On success the caller releases the fitted copy with crpx_tree_free(). */
  crpx_tree_length_model_free(model);
  return status;
}
```

- Cavalli-Sforza and Edwards (1967), *Phylogenetic analysis: models and estimation procedures*, Evolution 21:550–570, [doi:10.1111/j.1558-5646.1967.tb03411.x](https://doi.org/10.1111/j.1558-5646.1967.tb03411.x). Least-squares tree estimation.
- [Desper and Gascuel (2002)](https://doi.org/10.1089/106652702761034136). Ordinary and balanced minimum-evolution tree searches.
- [Linear algebra](numerics.md#linear-algebra) describes the full-rank pivoted QR solver used to fit lengths to a fixed topology.

## Tip diversity loss

`crpx_tree_tip_diversity_loss(tree, CRPX_LENGTHS_REQUIRE, loss, nodes)` returns the decrease in phylogenetic diversity when each tip is removed separately. Supply space for `crpx_tree_node_count(tree)` doubles. Read `loss[tip]` in the original length units. Internal entries are zero. For several deletions, see the [Taxon scores and diversity chapter](taxon-scores.md#selecting-a-diverse-subset). It accounts for changes in the remaining tips after each deletion.

Rooted diversity sums the lengths connecting the tips to the root, excluding the stem. An edge disappears when its only descendant tip disappears. Unrooted diversity sums the lengths connecting the tips to one another. An edge disappears when either side contains only the removed tip. In a two-tip unrooted tree each tip therefore accounts for the entire path. Losses from separate deletions need not add up to the loss from a joint deletion.

Postorder accumulation gives each subtree’s tip count and the bitwise exclusive OR of its tip IDs. For a singleton the latter gives the tip ID directly. Applying exclusive OR with the whole tree’s value identifies a singleton on the opposite side. This handles unary paths and multifurcations in $O(V)$ time and storage for $V$ nodes. Require complete non-negative lengths or explicitly use `CRPX_LENGTHS_UNIT_IF_ABSENT` for a tree without lengths. The latter counts the halves of an unrooted degree-two storage root as one edge. For partial measurements select `CRPX_LENGTHS_UNIT_IF_MISSING`.

- [Faith (1992)](https://doi.org/10.1016/0006-3207(92)91201-3) defines phylogenetic diversity using the lengths connecting the selected taxa.

## Edge transformations

`crpx_tree_lengths_transform(tree, mode, epsilon, missing, &copy, &divisor)` transforms an independent copy in linear time and space. Supply a finite non-negative threshold `epsilon` in the input length units. The optional divisor gives the applied scale. For an all-zero tree, total and average scaling assign equal weights to the biological edges and return a divisor of zero. Bounded scaling retains the original values and returns one when all edges fall below or at the threshold. All modes preserve polytomies, logical rootedness and the root stem. Use `CRPX_LENGTHS_REQUIRE` for complete non-negative lengths or `CRPX_LENGTHS_UNIT_IF_ABSENT` to supply unit lengths when all are absent. For partial measurements use `CRPX_LENGTHS_UNIT_IF_MISSING`. In `CRPX_SCALE_ORIGINAL` mode this produces a copy with missing edges filled and all measured lengths preserved. Free the copy with `crpx_tree_free()`.

| Mode | Operation |
| --- | --- |
| `CRPX_SCALE_ORIGINAL` | Retain values |
| `CRPX_SCALE_NODAL` | Replace lengths above epsilon by one and the rest by zero |
| `CRPX_SCALE_AVERAGE` | Divide by the mean edge length |
| `CRPX_SCALE_RESIZED` | Divide by the number of vertices after accounting for storage roots |
| `CRPX_SCALE_TOTAL` | Divide by total length |
| `CRPX_SCALE_BOUNDED` | Divide lengths above epsilon by the smallest such length, retaining shorter lengths |

For scaling, count only vertices and edges of the underlying tree. In an unrooted tree a degree-two storage root divides one edge. Sum its lengths before applying a threshold or counting edges and preserve their proportions on output. Other unary subdivisions remain separate. Count a declared biological root as a vertex. The first two modes report divisor one. Total and average scaling require at least one edge. Requesting a divisor outside the representable range gives `CRPX_ERROR_OVERFLOW`.

To count unrooted internodes, unroot a copy first. On a path where each edge contributes one unit, subtract one from the length to get the number of intervening vertices.

- [super_distance](https://github.com/leomrtns/super_distance) motivates these alternative scalings for combining gene trees.

## Incomplete pair observations

To fit lengths despite missing distances, mark each unobserved pair with `NAN`. Pass the labelled matrix to `crpx_tree_length_model_new_from_incomplete_distances()` with `CRPX_LENGTHS_OLS` or `CRPX_LENGTHS_NNLS`, then call `crpx_tree_length_model_assign()`. Only observed pairs contribute to the sum of squared errors. Assignment requires at least as many observed pairs as distinct fitted edges. Even then a rank-deficient design can leave lengths undetermined.

With non-negative fitted lengths, use `crpx_tree_patristic_matrix()` to predict missing pairs in the returned leaf order. Match the returned leaf IDs to matrix rows by name with `crpx_tree_get_label()`. Fill only missing entries in the original matrix and keep measured values.
