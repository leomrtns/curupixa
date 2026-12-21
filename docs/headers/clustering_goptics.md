# `<curupixa/clustering_goptics.h>`
Cluster objects from supplied distances using the generalised OPTICS calculation.

Include `<curupixa/clustering_goptics.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/clustering_goptics.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`distance_generator.h`](distance_generator.md) | Included automatically. |
## Public functions
[`crpx_optics_core_distances()`](#crpx_optics_core_distances), [`crpx_optics_extract_clusters()`](#crpx_optics_extract_clusters), [`crpx_optics_free()`](#crpx_optics_free), [`crpx_optics_order()`](#crpx_optics_order), [`crpx_optics_predecessors()`](#crpx_optics_predecessors), [`crpx_optics_reachability_distances()`](#crpx_optics_reachability_distances), [`crpx_optics_run()`](#crpx_optics_run), [`crpx_optics_run_neighbours()`](#crpx_optics_run_neighbours), [`crpx_optics_size()`](#crpx_optics_size), [`crpx_status()`](#crpx_status).
### crpx_optics_core_distances
```c
const double *crpx_optics_core_distances (const struct crpx_optics_struct *ordering);
```
### crpx_optics_extract_clusters
Extract DBSCAN clusters at epsilon <= the ordering's search epsilon. labels has n entries in original sample order, cluster IDs start at zero, and noise is SIZE_MAX. Leading border points attach to their best adjacent core after the ordering cut; ties use core sample ID. Extraction does not mutate the ordering.

```c
crpx_status crpx_optics_extract_clusters (const struct crpx_optics_struct *ordering, double epsilon, size_t *labels,
                                          size_t capacity, size_t *cluster_count);
```
### crpx_optics_free
```c
void crpx_optics_free (crpx_optics_t ordering);
```
### crpx_optics_order
order[position] identifies an original sample. The remaining arrays use original sample indices, with INFINITY for undefined distances and SIZE_MAX for undefined predecessors. Concurrent result reads are safe.

```c
const size_t *crpx_optics_order (const struct crpx_optics_struct *ordering);
```
### crpx_optics_predecessors
```c
const size_t *crpx_optics_predecessors (const struct crpx_optics_struct *ordering);
```
### crpx_optics_reachability_distances
```c
const double *crpx_optics_reachability_distances (const struct crpx_optics_struct *ordering);
```
### crpx_optics_run
OPTICS ordering with a heap, O(n) workspace and O(n^2) distance queries in the default full scan. Distances must be finite and non-negative. min_points includes the query point itself and must lie in 1..n. Neighbourhoods include distance == epsilon. Ties use sample ID. The result owns all arrays; it does not retain the generator.

```c
crpx_status crpx_optics_run (crpx_distance_generator_t generator, size_t component, size_t min_points, double epsilon,
                             crpx_optics_t *out);
```
### crpx_optics_run_neighbours
```c
crpx_status crpx_optics_run_neighbours (size_t samples, crpx_neighbour_callback neighbours, void *data,
                                        size_t min_points, double epsilon, crpx_optics_t *out);
```
### crpx_optics_size
```c
size_t crpx_optics_size (const struct crpx_optics_struct *ordering);
```
### crpx_status
Optional indexed radius search: return every other sample at distance <= epsilon exactly once. IDs and distances have capacity entries; query itself is omitted and contributes the implicit distance zero. The callback may use a spatial/metric index and may return neighbours in any order. The callback and its data must remain valid until run_neighbours returns.

```c
typedef crpx_status (*crpx_neighbour_callback) (void *data, size_t query, double epsilon, size_t *ids,
                                                double *distances, size_t capacity, size_t *count);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_CLUSTERING_GOPTICS_H
#define CURUPIXA_CLUSTERING_GOPTICS_H
#include <stddef.h>
#include "distance_generator.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_optics_struct *crpx_optics_t;
/* OPTICS ordering with a heap, O(n) workspace and O(n^2) distance queries in the default full scan. Distances must be finite and
   non-negative. min_points includes the query point itself and must lie in 1..n. Neighbourhoods include distance == epsilon. Ties use
   sample ID. The result owns all arrays; it does not retain the generator. */
crpx_status crpx_optics_run (crpx_distance_generator_t generator, size_t component, size_t min_points, double epsilon,
                             crpx_optics_t *out);
/* Optional indexed radius search: return every other sample at distance <= epsilon exactly once. IDs and distances have capacity entries;
   query itself is omitted and contributes the implicit distance zero. The callback may use a spatial/metric index and may return neighbours
   in any order. The callback and its data must remain valid until run_neighbours returns. */
typedef crpx_status (*crpx_neighbour_callback) (void *data, size_t query, double epsilon, size_t *ids,
                                                double *distances, size_t capacity, size_t *count);
crpx_status crpx_optics_run_neighbours (size_t samples, crpx_neighbour_callback neighbours, void *data,
                                        size_t min_points, double epsilon, crpx_optics_t *out);
void crpx_optics_free (crpx_optics_t ordering);
size_t crpx_optics_size (const struct crpx_optics_struct *ordering);
/* order[position] identifies an original sample. The remaining arrays use original sample indices, with INFINITY for undefined distances
   and SIZE_MAX for undefined predecessors. Concurrent result reads are safe. */
const size_t *crpx_optics_order (const struct crpx_optics_struct *ordering);
const double *crpx_optics_core_distances (const struct crpx_optics_struct *ordering);
const double *crpx_optics_reachability_distances (const struct crpx_optics_struct *ordering);
const size_t *crpx_optics_predecessors (const struct crpx_optics_struct *ordering);
/* Extract DBSCAN clusters at epsilon <= the ordering's search epsilon. labels has n entries in original sample order, cluster IDs start at
   zero, and noise is SIZE_MAX. Leading border points attach to their best adjacent core after the ordering cut; ties use core sample ID.
   Extraction does not mutate the ordering. */
crpx_status crpx_optics_extract_clusters (const struct crpx_optics_struct *ordering, double epsilon, size_t *labels,
                                          size_t capacity, size_t *cluster_count);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
