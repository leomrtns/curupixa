# `<curupixa/empirical_frequency.h>`
Summarise observed frequencies for statistical calculations.

Include `<curupixa/empirical_frequency.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_empfreq_entries()`](#crpx_empfreq_entries), [`crpx_empfreq_free()`](#crpx_empfreq_free), [`crpx_empfreq_merge()`](#crpx_empfreq_merge), [`crpx_empfreq_mode()`](#crpx_empfreq_mode), [`crpx_empfreq_new()`](#crpx_empfreq_new), [`crpx_empfreq_range()`](#crpx_empfreq_range), [`crpx_empfreq_size()`](#crpx_empfreq_size), [`crpx_empfreq_sort()`](#crpx_empfreq_sort), [`crpx_empfreq_total()`](#crpx_empfreq_total), [`crpx_mode_int64()`](#crpx_mode_int64), [`crpx_rank_double()`](#crpx_rank_double), [`crpx_rank_int64()`](#crpx_rank_int64).
### crpx_empfreq_entries
Borrowed data remains valid until sort/free. Concurrent reads are safe.

```c
const crpx_empfreq_entry *crpx_empfreq_entries (const struct crpx_empfreq_struct *frequencies);
```
### crpx_empfreq_free
```c
void crpx_empfreq_free (crpx_empfreq_t frequencies);
```
### crpx_empfreq_merge
```c
crpx_status crpx_empfreq_merge (const struct crpx_empfreq_struct *a, const struct crpx_empfreq_struct *b,
                                crpx_empfreq_t *out);
```
### crpx_empfreq_mode
```c
crpx_status crpx_empfreq_mode (const struct crpx_empfreq_struct *frequencies, int64_t *value);
```
### crpx_empfreq_new
Objects own their storage and have no context or reference-count dependency. Zero weights are omitted. Entries start ordered by decreasing frequency, with ties resolved by increasing value. Empty histograms are valid.

```c
crpx_status crpx_empfreq_new (const int64_t *values, const uint64_t *weights, size_t size, crpx_empfreq_t *out);
```
### crpx_empfreq_range
```c
crpx_status crpx_empfreq_range (const struct crpx_empfreq_struct *frequencies, int64_t *minimum, int64_t *maximum);
```
### crpx_empfreq_size
```c
size_t crpx_empfreq_size (const struct crpx_empfreq_struct *frequencies);
```
### crpx_empfreq_sort
```c
crpx_status crpx_empfreq_sort (crpx_empfreq_t frequencies, bool decreasing);
```
### crpx_empfreq_total
```c
uint64_t crpx_empfreq_total (const struct crpx_empfreq_struct *frequencies);
```
### crpx_mode_int64
```c
crpx_status crpx_mode_int64 (const int64_t *values, const uint64_t *weights, size_t size, int64_t *out);
```
### crpx_rank_double
```c
crpx_status crpx_rank_double (const double *values, size_t size, bool decreasing, size_t *indices);
```
### crpx_rank_int64
Return the original indices in value order, breaking ties by increasing index. The output must have room for size indices and must not overlap the input.

```c
crpx_status crpx_rank_int64 (const int64_t *values, size_t size, bool decreasing, size_t *indices);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_EMPIRICAL_FREQUENCY_H
#define CURUPIXA_EMPIRICAL_FREQUENCY_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_empfreq_struct *crpx_empfreq_t;
typedef struct {
  int64_t value;
  uint64_t frequency;
} crpx_empfreq_entry;

/* Objects own their storage and have no context or reference-count dependency. Zero weights are omitted. Entries start ordered by
   decreasing frequency, with ties resolved by increasing value. Empty histograms are valid. */
crpx_status crpx_empfreq_new (const int64_t *values, const uint64_t *weights, size_t size, crpx_empfreq_t *out);
crpx_status crpx_empfreq_merge (const struct crpx_empfreq_struct *a, const struct crpx_empfreq_struct *b,
                                crpx_empfreq_t *out);
void crpx_empfreq_free (crpx_empfreq_t frequencies);
size_t crpx_empfreq_size (const struct crpx_empfreq_struct *frequencies);
uint64_t crpx_empfreq_total (const struct crpx_empfreq_struct *frequencies);
/* Borrowed data remains valid until sort/free. Concurrent reads are safe. */
const crpx_empfreq_entry *crpx_empfreq_entries (const struct crpx_empfreq_struct *frequencies);
crpx_status crpx_empfreq_sort (crpx_empfreq_t frequencies, bool decreasing);
crpx_status crpx_empfreq_mode (const struct crpx_empfreq_struct *frequencies, int64_t *value);
crpx_status crpx_empfreq_range (const struct crpx_empfreq_struct *frequencies, int64_t *minimum, int64_t *maximum);
crpx_status crpx_mode_int64 (const int64_t *values, const uint64_t *weights, size_t size, int64_t *out);

/* Return the original indices in value order, breaking ties by increasing index. The output must have room for size indices and must not
   overlap the input. */
crpx_status crpx_rank_int64 (const int64_t *values, size_t size, bool decreasing, size_t *indices);
crpx_status crpx_rank_double (const double *values, size_t size, bool decreasing, size_t *indices);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
