# `<curupixa/distance_generator.h>`
Evaluate distances through a supplied callback and reuse results in clustering calculations.

Include `<curupixa/distance_generator.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_generator.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_distance_generator_components()`](#crpx_distance_generator_components), [`crpx_distance_generator_free()`](#crpx_distance_generator_free), [`crpx_distance_generator_get()`](#crpx_distance_generator_get), [`crpx_distance_generator_get_all()`](#crpx_distance_generator_get_all), [`crpx_distance_generator_new()`](#crpx_distance_generator_new), [`crpx_distance_generator_reset()`](#crpx_distance_generator_reset), [`crpx_distance_generator_samples()`](#crpx_distance_generator_samples), [`crpx_distance_generator_set_callback()`](#crpx_distance_generator_set_callback), [`crpx_status()`](#crpx_status).
### crpx_distance_generator_components
```c
size_t crpx_distance_generator_components (const struct crpx_distance_generator_struct *generator);
```
### crpx_distance_generator_free
```c
void crpx_distance_generator_free (crpx_distance_generator_t generator);
```
### crpx_distance_generator_get
```c
crpx_status crpx_distance_generator_get (crpx_distance_generator_t generator, size_t first, size_t second,
                                         size_t component, double *out);
```
### crpx_distance_generator_get_all
```c
crpx_status crpx_distance_generator_get_all (crpx_distance_generator_t generator, size_t first, size_t second,
                                             double *out, size_t capacity);
```
### crpx_distance_generator_new
The callback receives first<second and writes components finite distances. Negative distances are permitted. Diagonal distances are zero without a call. data remains caller-owned and must outlive use of the generator. Calls/reset/replacement are serialised, including callback execution. The callback must not recursively access this generator. Destruction requires exclusive ownership. Cached vectors are allocated only on first use; the optional pointer index requires O(samples^2) storage. cache=false reuses O(components) storage, without an allocation per query. Different generators may share data only if it is safe.

```c
crpx_status crpx_distance_generator_new (size_t samples, size_t components, crpx_distance_callback callback, void *data,
                                         bool cache, crpx_distance_generator_t *out);
```
### crpx_distance_generator_reset
```c
crpx_status crpx_distance_generator_reset (crpx_distance_generator_t generator);
```
### crpx_distance_generator_samples
```c
size_t crpx_distance_generator_samples (const struct crpx_distance_generator_struct *generator);
```
### crpx_distance_generator_set_callback
```c
crpx_status crpx_distance_generator_set_callback (crpx_distance_generator_t generator, crpx_distance_callback callback,
                                                  void *data);
```
### crpx_status
```c
typedef crpx_status (*crpx_distance_callback) (void *data, size_t first, size_t second, double *distances,
                                               size_t components);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_DISTANCE_GENERATOR_H
#define CURUPIXA_DISTANCE_GENERATOR_H
#include <stdbool.h>
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_distance_generator_struct *crpx_distance_generator_t;
typedef crpx_status (*crpx_distance_callback) (void *data, size_t first, size_t second, double *distances,
                                               size_t components);

/* The callback receives first<second and writes components finite distances. Negative distances are permitted. Diagonal distances are zero
   without a call. data remains caller-owned and must outlive use of the generator. Calls/reset/replacement are serialised, including
   callback execution. The callback must not recursively access this generator. Destruction requires exclusive ownership. Cached vectors are
   allocated only on first use; the optional pointer index requires O(samples^2) storage. cache=false reuses O(components) storage, without
   an allocation per query. Different generators may share data only if it is safe. */
crpx_status crpx_distance_generator_new (size_t samples, size_t components, crpx_distance_callback callback, void *data,
                                         bool cache, crpx_distance_generator_t *out);
void crpx_distance_generator_free (crpx_distance_generator_t generator);
size_t crpx_distance_generator_samples (const struct crpx_distance_generator_struct *generator);
size_t crpx_distance_generator_components (const struct crpx_distance_generator_struct *generator);
crpx_status crpx_distance_generator_get (crpx_distance_generator_t generator, size_t first, size_t second,
                                         size_t component, double *out);
crpx_status crpx_distance_generator_get_all (crpx_distance_generator_t generator, size_t first, size_t second,
                                             double *out, size_t capacity);
crpx_status crpx_distance_generator_reset (crpx_distance_generator_t generator);
crpx_status crpx_distance_generator_set_callback (crpx_distance_generator_t generator, crpx_distance_callback callback,
                                                  void *data);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
