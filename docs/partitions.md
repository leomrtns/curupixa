# Assessing partitions

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`. [partition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/partition.h) declares the assessment functions. See the [clustering chapter](graphs.md#centroids-and-exemplars) to estimate a partition.

| Question | Start with |
| --- | --- |
| Which observations fit a competing group better? | [Silhouettes and separation](#silhouettes-and-separation) |
| How dispersed are the groups around their centres? | [Centroid scores](#centroid-scores) |
| Do two partitions agree after renumbering? | [Comparing labels](#comparing-labels) |
| Which groups correspond, and how often do observations stay together across runs? | [Matching and repeated partitions](#matching-and-repeated-partitions) |

Supply one label per observation in the same order as your data. For $k$ groups, use consecutive `size_t` labels from zero to $k-1$, each present at least once. Comparison and repeated partitions also accept arbitrary IDs. Every ID represents a group. To exclude observations marked as noise by a clustering algorithm, remove those observations from all corresponding inputs.

Use separate input and output arrays. The functions borrow inputs and use private temporary storage. Read outputs only after `CRPX_OK`. Check for `CRPX_ERROR_INVALID_ARGUMENT` on incomplete inputs and `CRPX_ERROR_NUMERIC` if sums overflow. Some scores are mathematically undefined even for valid data. The conventions below specify when the result can contain `NAN` or `INFINITY`.

## Silhouettes and separation

For each observation, compare its mean distance $a$ to the other members of its group with its smallest mean distance $b$ to another group. A negative silhouette width $s=(b-a)/\max(a,b)$ indicates a closer group on average. `crpx_partition_silhouette()` writes `within`, `between`, `width` and the competing label `neighbour` to each `crpx_silhouette`. Pass `NULL` as the last argument if you only need individual results.

```c
#include <curupixa/core.h>
#include <math.h>

crpx_status assess_groups (crpx_silhouette items[4], double *mean, double *dunn, double *medoid_mean)
{
  const double x[] = {0, 2, 8, 10};
  const size_t labels[] = {0, 0, 1, 1}, medoids[] = {0, 3};
  crpx_distance_matrix_t m;
  crpx_status s = crpx_distance_matrix_new (4, &m);
  if (s) return s;
  /* Store each distance once in the lower triangle. */
  for (size_t i = 1; i < 4 && !s; ++i)
    for (size_t j = 0; j < i && !s; ++j) s = crpx_distance_matrix_set (m, i, j, fabs (x[i] - x[j]));
  if (!s) s = crpx_partition_silhouette (m, labels, 2, items, mean);
  if (!s) s = crpx_partition_dunn (m, labels, 2, dunn);
  /* Keep the ordinary widths when also comparing the two medoids. */
  crpx_silhouette by_medoid[4];
  if (!s) s = crpx_medoid_silhouette (m, medoids, 2, by_medoid, medoid_mean);
  crpx_distance_matrix_free (m);
  return s;
}
```

For the observation at 2, $a=2$ and $b=(6+8)/2=7$, giving width $5/7$. The mean over the four observations is $47/63$. Ties favour the smallest competing label. Singletons have $a=s=0$. When $a=b=0$ the width is zero. The calculation requires $2\le k\le n$, a complete dissimilarity matrix, $O(n^2)$ time and $O(k)$ extra memory. On a tree, [`crpx_tree_silhouette()`](distances.md#groups-of-tips-and-diversity-shares) computes the same statistic directly from paths.

`crpx_partition_dunn()` divides the smallest distance across groups by the largest distance within any group. Here $6/2=3$. A single pair can determine either extreme. This index has the same input requirements and complexity as the ordinary silhouette. Zero diameter gives positive infinity for separated groups and `NAN` when separation also vanishes.

`crpx_medoid_silhouette()` uses the two smallest distances to $k$ distinct representatives from the sample. The closest represents the observation and `neighbour` indexes the second in the medoid array. Equal distances favour earlier entries. The mean here is $0.875$. A medoid with a positive distance to its nearest competitor scores one, even in a singleton group. Two zero distances give width zero. Only distances to the medoids must be present. This different criterion takes $O(nk)$ time and constant extra memory.

- [Rousseeuw (1987)](https://doi.org/10.1016/0377-0427(87)90125-7) introduced the silhouette to diagnose individual assignments and assess a partition.
- Lenssen and Schubert (2024), *Clustering by direct optimization of the Medoid Silhouette*, describe the medoid silhouette and optimisation over representatives.
- [Dunn (1974)](https://doi.org/10.1080/01969727408546059) compares separation with diameter.

## Centroid scores

Use `crpx_partition_centroid_scores()` for $n$ observations with $d$ numerical features on comparable scales and $2\le k<n$. Supply finite coordinates in row order. The calculation recomputes the group means $\mu_g$ and grand mean $\mu$ from the labels.

```c
#include <curupixa/core.h>

crpx_status assess_centres (crpx_centroid_scores *scores)
{
  const double x[] = {0, 2, 8, 10};
  const size_t labels[] = {0, 0, 1, 1};
  /* Four rows of one coordinate each. The centroids are 1 and 9. */
  return crpx_partition_centroid_scores (x, 4, 1, labels, 2, scores);
}
```

The sum of squared distances from each observation to its centroid is $W=4$ (`within_ss`). Between groups, $B=\sum_g n_g\|\mu_g-\mu\|^2=64$ (`between_ss`), where $n_g$ is group size. A larger Calinski–Harabasz index $[B/(k-1)]/[W/(n-k)]$ favours compact, separated groups. Here `calinski_harabasz` is 32.

For Davies–Bouldin, let $r_g$ be the mean Euclidean distance to centroid $g$ among its members. For each group $g$ take the largest $(r_g+r_h)/\|\mu_g-\mu_h\|$ over other groups $h$. `davies_bouldin` averages these worst ratios equally over groups. Smaller values favour separation. Here both radii are 1 and the result is $2/8=0.25$. A positive numerator over zero gives infinity. Any $0/0$ gives `NAN` for the affected index. Computing both indices costs $O((n+k^2)d)$ time and $O(kd)$ memory.

- [Caliński and Harabasz (1974)](https://doi.org/10.1080/03610927408827101) introduced the variance ratio criterion.
- [Davies and Bouldin (1979)](https://doi.org/10.1109/TPAMI.1979.4766909) assess the worst competitor of each cluster.

## Comparing labels

`crpx_partition_compare()` compares two partitions on the same $n\ge2$ observations, with arbitrary group IDs. Treat the first partition $A$ as the prediction and the second $B$ as the reference for directional scores. For example, two predicted pairs can split a reference triple and join one of its members with a fourth observation.

```c
#include <curupixa/core.h>

crpx_status compare_labels (crpx_partition_comparison *scores, crpx_partition_cell cells[4])
{
  const size_t prediction[] = {9, 9, 40, 40}, reference[] = {7, 7, 7, 2};
  /* Supply four scratch cells. Only scores->intersections cells are occupied on return. */
  return crpx_partition_compare (prediction, reference, 4, scores, cells);
}
```

The output has `first_clusters` and `second_clusters` equal to two, with three occupied intersections. Read each cell's original labels `first` and `second`, intersection `count` and marginal group sizes `first_size` and `second_size`. Cells are sorted by the first label and then the second. Reuse an array of $n$ cells or supply `NULL` for temporary storage. Sorting takes $O(n\log n)$ time and $O(n)$ storage, even when every observation has its own label. Pair counts must fit `uint64_t`.

### Pair agreement

Of $T=n(n-1)/2$ unordered observation pairs, let $P$ count those together in $A$, $R$ those together in $B$ and $C$ those together in both. These are `first_pairs`, `second_pairs` and `shared_pairs`. Here $P=2,R=3,C=1$. The two Wallace coefficients are $1/2$ and $1/3$, so the choice of direction matters.

| Field | Definition |
| --- | --- |
| `rand_index` | $1-(P+R-2C)/T$, including pairs apart in both |
| `adjusted_rand` | $(C-PR/T)/[(P+R)/2-PR/T]$ |
| `wallace_first_to_second`, `wallace_second_to_first` | $C/P$ and $C/R$, pair precision and recall |
| `adjusted_wallace_first_to_second`, `adjusted_wallace_second_to_first` | $(W-E)/(1-E)$ with the corresponding Wallace coefficient $W$ and $E=R/T$ or $P/T$ |
| `jaccard`, `dice`, `fowlkes_mallows` | $C/(P+R-C)$, $2C/(P+R)$ and $C/\sqrt{PR}$ |

The adjustments use the expectation under random permutation at fixed group sizes. Negative values indicate less agreement than this expectation. When an adjusted Rand denominator vanishes both partitions coincide and the result is one. Other undefined pair ratios give `NAN`, for example pair precision with all predictions singletons.

### Observation and information measures

For each observation, divide the size of its intersection by the size of its predicted group and by that of its reference group. Average each ratio over observations to obtain `bcubed_precision` and `bcubed_recall`. Their harmonic mean is `bcubed_f1`. The example gives $3/4$, $2/3$ and $12/17$. Each observation contributes once, including singletons.

Use relative group sizes to calculate `first_entropy` and `second_entropy` as $H=-\sum_i p_i\log p_i$ in natural logarithm units. With intersection frequencies $p_{ij}$ and marginal frequencies $p_i,q_j$, `mutual_information` is $I=\sum_{ij}p_{ij}\log[p_{ij}/(p_iq_j)]$ over occupied cells. `variation_of_information` is $H(A)+H(B)-2I$, zero for identical groupings. `homogeneity` is $I/H(B)$, `completeness` is $I/H(A)$ and `v_measure` is $2I/[H(A)+H(B)]$, also called normalised mutual information with arithmetic normalisation. A zero entropy denominator gives one. These entropy measures have no adjustment for chance agreement.

- [Hubert and Arabie (1985)](https://doi.org/10.1007/BF01908075) derive the adjusted Rand index. Severiano et al. (2011), *Adjusted Wallace coefficient as a measure of congruence between typing methods*, describe chance adjustment for directional agreement.
- [Amigó et al. (2009)](https://doi.org/10.1007/s10791-008-9066-8) discuss B-cubed and its weighting of individual observations.
- [Meilă (2007)](https://doi.org/10.1016/j.jmva.2006.11.013) derives variation of information. [Rosenberg and Hirschberg (2007)](https://aclanthology.org/D07-1043/) define the V-measure.

## Matching and repeated partitions

For a one-to-one correspondence, `crpx_partition_match()` maximises the number of observations in paired groups. Give both partitions compact labels. For $r\le c$ groups on the smaller and larger sides, the [assignment](graphs.md#assignment) uses a dense table, $O(n+r^2c)$ time and $O(rc)$ scratch. `mapping` translates first labels to second labels. Extra groups on the first side receive `SIZE_MAX`. Ties can give different mappings with the same count.

```c
#include <curupixa/core.h>

crpx_status compare_runs (size_t mapping[2], size_t *matched, crpx_distance_matrix_t *distances)
{
  const size_t labels[] = {0, 0, 1, 1,  1, 1, 1, 0};
  const double weights[] = {3, 1};
  /* The first group maps to label 1 and the second to 0. Three observations match. */
  crpx_status s = crpx_partition_match (labels, 2, labels + 4, 2, 4, mapping, matched);
  if (s) return s;
  /* Two runs, four observations. Release a successful result with crpx_distance_matrix_free. */
  return crpx_partition_coassociation_distances (labels, 2, 4, weights, distances);
}
```

Across $m$ partitions of the same observations, `crpx_partition_coassociation_distances()` computes the fraction of total weight separating each pair. This equals one minus their co-association, the weighted frequency of sharing a label within a run. In the example, observations 2 and 3 are together in the first run only, so their distance is $1/4$. Use arbitrary label IDs within each row, with no need to align labels between runs. Pass `NULL` for equal weights or finite non-negative weights with a positive finite sum. The calculation takes $O(mn^2)$ time and stores one [packed matrix](graphs.md#binary-merges-and-linkage) of $n(n-1)/2$ doubles.

- [Fred and Jain (2005)](https://doi.org/10.1109/TPAMI.2005.113) use co-association frequencies to combine multiple clusterings.
