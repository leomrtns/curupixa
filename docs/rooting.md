# Roots and branch lengths

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

[Declare the interpretation](trees.md#logical-rootedness-and-downstream-migration) when the stored root is correct. To move it, select a location and apply it. To assign lengths, start from a copy of a fixed topology.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Select an edge](#root-selection-from-branch-lengths) | [rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rooting.h) | `crpx_tree_root_midpoint()`, `crpx_tree_root_minvar()`, `crpx_tree_root_mad()` |
| [Move the root](#rooting-inside-an-edge) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_reroot()`, `crpx_tree_reroot_edge()` |
| [Use a common reference](summaries.md#shared-rooting) | [treespace_rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h) | `crpx_tree_space_root_compact()` |
| [Scale or fit edges](#assigning-branch-lengths) | [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | `crpx_tree_lengths_normalise()`, `crpx_tree_length_model_assign()` |

## Rooting inside an edge

`crpx_tree_reroot_edge(tree, child, fraction, policy, &root)` places a binary root inside the edge from `child`'s parent to `child`. The fraction is measured from the parent. The policies are:
- `CRPX_TREE_REUSE_BINARY_ROOT`: suppress the old bifurcating root, join its two incident lengths, and reuse that vertex ID as the new root. This keeps node count fixed and leaves a strictly binary tree binary. The root label remains attached to its reused ID and therefore moves with it.
- `CRPX_TREE_KEEP_OLD_ROOT`: append one new root, keeping the old root vertex and its label at their former location. The old root can become unary. This also handles an implementation root of degree three or higher; a degree-three root becomes bifurcating after edge reorientation.

Neither policy deletes or renumbers existing vertices. Leaves retain their IDs and names. Internal labels remain vertex-attached; the downstream application must reassess support values or other annotations whose biological meaning depends on the original topology. Root stem metadata follows the new root and is excluded from pairwise tip distances. Unknown lengths propagate through sums/splits as unknown; signed lengths remain supported by the general representation, and unrepresentable sums return `OVERFLOW`.

The old root must have at least two children. Unary root stem chains return `UNSUPPORTED`, allowing the application to decide whether to remove, annotate or retain those vertices. Reuse also returns `UNSUPPORTED` when the old root has more than two children; select `KEEP_OLD_ROOT` to represent the additional root explicitly. There is no silent dropping of labels or unary chains.

Fractions zero and one still place a binary root on the selected edge, adding a zero-length segment when the original length is known. This preserves a tip even when rooting exactly at its edge endpoint. To root at an existing internal vertex without inserting an extra zero segment, use `crpx_tree_reroot()` instead. A zero-length edge permits any fraction but supplies no unique geometric placement. No automatic midpoint or diameter choice is made by this primitive.

The function prepares replacement connectivity and optional length/label-pointer arrays in $O(\mathrm{capacity})$ scratch, preserving the original tree, capacity, revision and output argument if any check/allocation fails. It copies label pointers without duplicating their strings and commits only after reorientation succeeds. The old tree object remains the owner. Reuse keeps the node count fixed; this transactional implementation trades temporary capacity-proportional storage for a simple failure contract. Numerical analyses that do not root trees incur none of this scratch cost.

## Root selection from branch lengths

`rooting.h` provides midpoint, minimum-variance and minimal ancestor deviation (MAD) root selection in `curupixa_phylogenetics`. Each function reads a tree and returns an edge, a position along that edge and the value of its objective. Root selection leaves the tree unchanged. A separate call to `crpx_tree_reroot_edge()` applies the selected location.

The stored root supplies an orientation for traversal. These calculations search the entire metric tree, treating an existing binary root as a subdivision of an edge. The resulting location is an estimate of the biological root under the assumptions of the selected method. Applying that location preserves the topology and distances between tips; it does not impose a clock or make the branch lengths ultrametric.

### Input and output

Supply a structurally valid tree with at least two tips and complete, finite, non-negative lengths on every edge. The root stem is ignored. Multifurcations and unary internal vertices are accepted. A unary storage root is rejected with `CRPX_ERROR_UNSUPPORTED`, because traversing its stem would add a terminal vertex without a taxon. Remove that stem or supply a different representation before selecting a root.

A `crpx_root_location` contains `child`, `fraction` and `score`. The selected edge joins `child` to its parent in the input tree. If its length is $l$, the returned position is $x=l\,\mathtt{fraction}$ from the parent. Fractions zero and one denote existing vertices; a zero-length edge is represented with fraction zero. The location refers to the input node IDs and orientation, so calculate it again after editing the tree.

The methods minimise different quantities. Midpoint returns the maximum distance from its root to a tip, in the input length units. Minimum variance returns the population variance of root-to-tip distances, in squared input units. MAD returns a dimensionless root-mean-square deviation between zero and one. These scores describe clock-likeness according to their respective definitions; they are not posterior root probabilities.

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

`CRPX_TREE_KEEP_OLD_ROOT` preserves the old vertex and appends a new root; the old vertex can become unary. For an existing binary root in a tree with more than two tips, `CRPX_TREE_REUSE_BINARY_ROOT` instead suppresses that subdivision and reuses its node ID. Choose the policy according to how internal labels and external arrays should be handled. The existing rerooting operation moves the old root label when reusing it; reassess support annotations after rerooting.

Passing `NULL` as the calculation workspace allocates temporary storage. For repeated calculations, construct a `crpx_rooting_workspace` with `crpx_rooting_workspace_new()`, pass it to any of the three methods, and release it with `crpx_rooting_workspace_free()`. Capacity is retained between calls, including calls on unrelated trees. No tree pointer is retained. Concurrent calculations may share a read-only tree when each uses a separate workspace. Outputs remain unchanged on failure, and no worker threads or global mutable state are introduced.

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
Subtree tip counts and distance sums provide the coefficients in constant time per edge. Propagating the quadratic to the child supplies the variance needed for the next edge. The global minimum is found in $O(v)$ time with $O(v)$ storage. This is the objective introduced by Mai, Sayyari and Mirarab [1]. Every tip has equal weight; the denominator is $n$, rather than the sample-variance denominator $n-1$.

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
For strictly positive tip distances, $P$ contains all $\binom n2$ unordered pairs. On trees containing zero-length paths, Curupixa omits pairs with $d(i,j)=0$ from both the numerator and denominator. If no positive-distance pair remains, MAD returns `CRPX_ERROR_INVALID_ARGUMENT`. No small positive constant is substituted for a zero length. This convention makes the treatment of coincident tips explicit and need not match packages that regularise lengths before calculating MAD.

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

Include `<curupixa/tree_lengths.h>` or `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. These functions treat branch lengths as mechanical edge weights; their biological units remain the caller's responsibility. No statistical test or topology optimisation is bundled into length fitting. Topology-only RF, greedy dSPR, quartet objectives and combinatorial DL/ILS reconciliation intentionally ignore lengths under their documented scoring contracts; supplying or fitting lengths does not change those objectives. Weighted RF and branch-score comparisons are separate existing APIs. Length-weighted reconciliation requires a separately defined event objective; it is recorded in the roadmap rather than silently changing current event counts.

### Normalisation and missing lengths

`crpx_tree_lengths_normalise(tree,&copy,&original_total)` returns an independent tree whose non-root edges sum to one. The original remains unchanged, the stem annotation is preserved unchanged, and the optional total permits restoration of the original edge scale. No permanent original-scale field is added to the tree. Complete finite nonnegative edge lengths and a positive representable total are required; zero or partial totals return recoverable errors. Missing annotations differ from zero-length edges. `crpx_tree_lengths_uniform(tree,1,&copy)` explicitly replaces every non-root edge by one in a copy, retaining the stem and other annotations; it can supply unit weights before an analysis requiring complete lengths. This is a deliberate transformation, including when the input has existing weights. For optional reads, `crpx_tree_branch_length_or()` returns an explicit finite default or NaN without reporting absence as an error.

`crpx_tree_length_options_init()` enables per-input normalisation and requires supplied lengths. Set `missing=CRPX_LENGTHS_UNIT_IF_ABSENT` to explicitly use one per non-root stored edge for an entirely unannotated observation; an INFO diagnostic reports this choice. Partial annotations still fail. A unit edge is defined by storage: inserting a degree-two vertex and assigning one to both segments changes path lengths. Unit-edge patristic distances count stored edges and are not invariant to such subdivisions. Existing `crpx_tree_patristic_distance()` and `crpx_tree_patristic_matrix()` retain their explicit `missing_length` argument: pass NaN for strict checking or 1 to impute missing edges. A matrix of these distances is a path-length matrix; the path-difference distance is a subsequent comparison of two such matrices.

### Prepared distribution and assignment

`crpx_tree_length_model_new()` prepares either `CRPX_LENGTHS_FEATURE_MEAN` or `CRPX_LENGTHS_OLS`. Inputs need the same unique taxa and logical rootedness. Multiplicity times an optional nonnegative likelihood factor defines each observation's mass; zero-mass observations are excluded. Normalisation divides each observation by its own total before pooling. Disable it only when raw input scales are comparable. A posterior sample ordinarily already includes likelihood through its sampling frequency; extra likelihood weighting is a deliberate change of distribution. The preparation owns its names and statistics and retains no input pointers. It is immutable and shareable; assignment scratch belongs to each call.

`crpx_tree_length_model_assign(model,target,&copy)` clones the target, retaining its labels, logical rootedness and root stem. The supplied topology is never changed. This can be applied to consensus, HIPSTR, sampled topologies or representatives after their scores have been calculated. To fit a medoid to its cluster, build a tree space from the members identified by the representative's `assignments`, with their original weights, and fit only that cluster. An unmodified medoid is an observed member with its source lengths; an optionally fitted copy retains that topology but has derived lengths.

For feature means, sum all segments of an identical feature within each observation, then average those totals conditional on that feature occurring. Features are clades for rooted collections and canonical bipartitions for unrooted collections; terminal features are included. Two root-child edges of an unrooted binary storage root represent one split, so their weights are summed. The conditional mean is $\bar l_f=\sum_{t:f\in t}w_t l_{tf}/\sum_{t:f\in t}w_t$. Duplicate segments in a target share this identifiable total equally. An unseen feature stays missing and generates a WARNING; it never inherits an arbitrary target annotation. Expected preparation work is $O(\sum_t V_t\lceil T/64\rceil)$ plus name lookup costs, with hash-indexed exact 64-bit feature masks. Retained statistics require $O(F\lceil T/64\rceil)$ storage for $F$ distinct features. Conditional means on different splits need not sum to one on an arbitrary target; call normalisation afterwards if that is wanted.

For OLS, first average the observations' patristic matrices on the common named taxa. On a fixed target topology fit $\min_l\sum_{i<j}(\bar d_{ij}-\sum_{e\in P(i,j)}l_e)^2$. The path-incidence matrix uses unrooted splits regardless of the target's biological rootedness. Root position and unary subdivisions cannot be separately identified from tip distances: identical columns are grouped and their fitted total shared equally. A unary edge above all taxa has zero contribution and receives zero; the root stem itself remains untouched. Multifurcations are supported. Pivoted Householder QR (`crpx_lstsq`) avoids normal equations and reports numerical rank failure. This is unconstrained OLS: negative estimates are allowed, reported with a WARNING and never silently clipped; algorithms requiring nonnegative weights may reject them. Check the fitted copy for negative lengths before using a model requiring positive time.

OLS preparation computes weighted mean patristic distances without retaining a clade/split union in $O(\sum_t V_t T)$ work with $O(T^2)$ retained matrix storage. The current dense reference fit uses $O(T^2 E^2)$ work and $O(T^2 E)$ storage for $E$ distinct target splits, so it is optional fitting, not a calculation to repeat inside every fast score. All failures return statuses; constructors/assignment leave a NULL output. Use one preparation for repeated target assignments rather than rebuilding its observations.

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
- [Linear algebra](core.md#linear-algebra) describes the full-rank pivoted QR solver used to fit lengths to a fixed topology.
