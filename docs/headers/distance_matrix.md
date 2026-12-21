# `<curupixa/distance_matrix.h>`
Store symmetric pairwise distances and summarise observations from gene copies by species.

Include `<curupixa/distance_matrix.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_distance_matrix_clone()`](#crpx_distance_matrix_clone), [`crpx_distance_matrix_data()`](#crpx_distance_matrix_data), [`crpx_distance_matrix_fill()`](#crpx_distance_matrix_fill), [`crpx_distance_matrix_free()`](#crpx_distance_matrix_free), [`crpx_distance_matrix_get()`](#crpx_distance_matrix_get), [`crpx_distance_matrix_new()`](#crpx_distance_matrix_new), [`crpx_distance_matrix_set()`](#crpx_distance_matrix_set), [`crpx_distance_matrix_size()`](#crpx_distance_matrix_size), [`crpx_species_distances_add()`](#crpx_species_distances_add), [`crpx_species_distances_add_genes()`](#crpx_species_distances_add_genes), [`crpx_species_distances_clear()`](#crpx_species_distances_clear), [`crpx_species_distances_export()`](#crpx_species_distances_export), [`crpx_species_distances_free()`](#crpx_species_distances_free), [`crpx_species_distances_get()`](#crpx_species_distances_get), [`crpx_species_distances_merge()`](#crpx_species_distances_merge), [`crpx_species_distances_new()`](#crpx_species_distances_new).
### crpx_distance_matrix_clone
```c
crpx_status crpx_distance_matrix_clone (const struct crpx_distance_matrix_struct *source, crpx_distance_matrix_t *out);
```
### crpx_distance_matrix_data
```c
const double *crpx_distance_matrix_data (const struct crpx_distance_matrix_struct *matrix, size_t *count);
```
### crpx_distance_matrix_fill
```c
crpx_status crpx_distance_matrix_fill (crpx_distance_matrix_t matrix, double value);
```
### crpx_distance_matrix_free
```c
void crpx_distance_matrix_free (crpx_distance_matrix_t matrix);
```
### crpx_distance_matrix_get
```c
crpx_status crpx_distance_matrix_get (const struct crpx_distance_matrix_struct *matrix, size_t row, size_t column,
                                      double *value);
```
### crpx_distance_matrix_new
Packed symmetric off-diagonal storage, n(n-1)/2 doubles. Diagonal is zero. Missing values are NaN; inputs must be non-negative finite values or NaN.

```c
crpx_status crpx_distance_matrix_new (size_t size, crpx_distance_matrix_t *out);
```
### crpx_distance_matrix_set
```c
crpx_status crpx_distance_matrix_set (crpx_distance_matrix_t matrix, size_t row, size_t column, double value);
```
### crpx_distance_matrix_size
```c
size_t crpx_distance_matrix_size (const struct crpx_distance_matrix_struct *matrix);
```
### crpx_species_distances_add
```c
crpx_status crpx_species_distances_add (crpx_species_distances_t distances, size_t a, size_t b, double value);
```
### crpx_species_distances_add_genes
map[i] gives the species for gene i; SIZE_MAX skips a gene. Validates the full map before adding any observation.

```c
crpx_status crpx_species_distances_add_genes (crpx_species_distances_t distances,
                                              const struct crpx_distance_matrix_struct *genes, const size_t *map);
```
### crpx_species_distances_clear
```c
void crpx_species_distances_clear (crpx_species_distances_t distances);
```
### crpx_species_distances_export
```c
crpx_status crpx_species_distances_export (const struct crpx_species_distances_struct *distances,
                                           crpx_distance_matrix_t matrix, int use_minimum);
```
### crpx_species_distances_free
```c
void crpx_species_distances_free (crpx_species_distances_t distances);
```
### crpx_species_distances_get
```c
crpx_status crpx_species_distances_get (const struct crpx_species_distances_struct *distances, size_t a, size_t b,
                                        double *mean, double *minimum, uint64_t *count);
```
### crpx_species_distances_merge
```c
crpx_status crpx_species_distances_merge (crpx_species_distances_t to,
                                          const struct crpx_species_distances_struct *from);
```
### crpx_species_distances_new
Keep means, minima and counts separately; no overloaded matrix triangles. Each observed pair contributes once. NaN observations are skipped.

```c
crpx_status crpx_species_distances_new (size_t species, crpx_species_distances_t *out);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_DISTANCE_MATRIX_H
#define CURUPIXA_DISTANCE_MATRIX_H
#include <stddef.h>
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_distance_matrix_struct *crpx_distance_matrix_t;
typedef struct crpx_species_distances_struct *crpx_species_distances_t;

/* Packed symmetric off-diagonal storage, n(n-1)/2 doubles. Diagonal is zero. Missing values are NaN; inputs must be non-negative finite
   values or NaN. */
crpx_status crpx_distance_matrix_new (size_t size, crpx_distance_matrix_t *out);
void crpx_distance_matrix_free (crpx_distance_matrix_t matrix);
size_t crpx_distance_matrix_size (const struct crpx_distance_matrix_struct *matrix);
crpx_status crpx_distance_matrix_clone (const struct crpx_distance_matrix_struct *source, crpx_distance_matrix_t *out);
crpx_status crpx_distance_matrix_set (crpx_distance_matrix_t matrix, size_t row, size_t column, double value);
crpx_status crpx_distance_matrix_get (const struct crpx_distance_matrix_struct *matrix, size_t row, size_t column,
                                      double *value);
crpx_status crpx_distance_matrix_fill (crpx_distance_matrix_t matrix, double value);
const double *crpx_distance_matrix_data (const struct crpx_distance_matrix_struct *matrix, size_t *count);

/* Keep means, minima and counts separately; no overloaded matrix triangles. Each observed pair contributes once. NaN observations are
   skipped. */
crpx_status crpx_species_distances_new (size_t species, crpx_species_distances_t *out);
void crpx_species_distances_free (crpx_species_distances_t distances);
void crpx_species_distances_clear (crpx_species_distances_t distances);
crpx_status crpx_species_distances_add (crpx_species_distances_t distances, size_t a, size_t b, double value);
crpx_status crpx_species_distances_get (const struct crpx_species_distances_struct *distances, size_t a, size_t b,
                                        double *mean, double *minimum, uint64_t *count);
crpx_status crpx_species_distances_merge (crpx_species_distances_t to,
                                          const struct crpx_species_distances_struct *from);
/* map[i] gives the species for gene i; SIZE_MAX skips a gene. Validates the full map before adding any observation. */
crpx_status crpx_species_distances_add_genes (crpx_species_distances_t distances,
                                              const struct crpx_distance_matrix_struct *genes, const size_t *map);
crpx_status crpx_species_distances_export (const struct crpx_species_distances_struct *distances,
                                           crpx_distance_matrix_t matrix, int use_minimum);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
