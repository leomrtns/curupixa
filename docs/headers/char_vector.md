# `<curupixa/char_vector.h>`
Own and resize collections of strings, including taxon names and sequences.

Include `<curupixa/char_vector.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_char_vector_append()`](#crpx_char_vector_append), [`crpx_char_vector_clone()`](#crpx_char_vector_clone), [`crpx_char_vector_deduplicate()`](#crpx_char_vector_deduplicate), [`crpx_char_vector_equal()`](#crpx_char_vector_equal), [`crpx_char_vector_find()`](#crpx_char_vector_find), [`crpx_char_vector_free()`](#crpx_char_vector_free), [`crpx_char_vector_get()`](#crpx_char_vector_get), [`crpx_char_vector_length()`](#crpx_char_vector_length), [`crpx_char_vector_new()`](#crpx_char_vector_new), [`crpx_char_vector_push()`](#crpx_char_vector_push), [`crpx_char_vector_remove_empty()`](#crpx_char_vector_remove_empty), [`crpx_char_vector_resize()`](#crpx_char_vector_resize), [`crpx_char_vector_select()`](#crpx_char_vector_select), [`crpx_char_vector_set()`](#crpx_char_vector_set), [`crpx_char_vector_size()`](#crpx_char_vector_size), [`crpx_char_vector_sort()`](#crpx_char_vector_sort).
### crpx_char_vector_append
```c
crpx_status crpx_char_vector_append (crpx_char_vector_t vector, size_t position, const char *suffix);
```
### crpx_char_vector_clone
```c
crpx_status crpx_char_vector_clone (const struct crpx_char_vector_struct *source, crpx_char_vector_t *out);
```
### crpx_char_vector_deduplicate
```c
crpx_status crpx_char_vector_deduplicate (crpx_char_vector_t vector, size_t *removed);
```
### crpx_char_vector_equal
```c
bool crpx_char_vector_equal (const struct crpx_char_vector_struct *a, const struct crpx_char_vector_struct *b);
```
### crpx_char_vector_find
```c
crpx_status crpx_char_vector_find (const struct crpx_char_vector_struct *vector, const char *string, size_t *position);
```
### crpx_char_vector_free
```c
void crpx_char_vector_free (crpx_char_vector_t vector);
```
### crpx_char_vector_get
Invalid vector/index returns NULL from get() or zero from length() and reports a diagnostic. Empty valid slots do not report errors.

```c
const char *crpx_char_vector_get (const struct crpx_char_vector_struct *vector, size_t position);
```
### crpx_char_vector_length
```c
size_t crpx_char_vector_length (const struct crpx_char_vector_struct *vector, size_t position);
```
### crpx_char_vector_new
Owns copies of all strings. Empty slots read as "". No reference counting or borrowed writable strings. Concurrent reads are safe until the next change.

```c
crpx_status crpx_char_vector_new (size_t size, crpx_char_vector_t *out);
```
### crpx_char_vector_push
```c
crpx_status crpx_char_vector_push (crpx_char_vector_t vector, const char *string);
```
### crpx_char_vector_remove_empty
```c
crpx_status crpx_char_vector_remove_empty (crpx_char_vector_t vector, size_t *removed);
```
### crpx_char_vector_resize
```c
crpx_status crpx_char_vector_resize (crpx_char_vector_t vector, size_t size);
```
### crpx_char_vector_select
Reduce/reorder in one operation; repeated indices copy their strings.

```c
crpx_status crpx_char_vector_select (crpx_char_vector_t vector, const size_t *indices, size_t count);
```
### crpx_char_vector_set
```c
crpx_status crpx_char_vector_set (crpx_char_vector_t vector, size_t position, const char *string);
```
### crpx_char_vector_size
```c
size_t crpx_char_vector_size (const struct crpx_char_vector_struct *vector);
```
### crpx_char_vector_sort
Sort lexically or by decreasing length; old_indices maps new positions to old. old_indices may be NULL. Ties retain original order.

```c
crpx_status crpx_char_vector_sort (crpx_char_vector_t vector, bool lexical, size_t *old_indices);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_CHAR_VECTOR_H
#define CURUPIXA_CHAR_VECTOR_H
#include <stdbool.h>
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_char_vector_struct *crpx_char_vector_t;

/* Owns copies of all strings. Empty slots read as "". No reference counting or borrowed writable strings. Concurrent reads are safe until
   the next change. */
crpx_status crpx_char_vector_new (size_t size, crpx_char_vector_t *out);
void crpx_char_vector_free (crpx_char_vector_t vector);
crpx_status crpx_char_vector_clone (const struct crpx_char_vector_struct *source, crpx_char_vector_t *out);
size_t crpx_char_vector_size (const struct crpx_char_vector_struct *vector);
/* Invalid vector/index returns NULL from get() or zero from length() and reports a diagnostic. Empty valid slots do not report errors. */
const char *crpx_char_vector_get (const struct crpx_char_vector_struct *vector, size_t position);
size_t crpx_char_vector_length (const struct crpx_char_vector_struct *vector, size_t position);
crpx_status crpx_char_vector_resize (crpx_char_vector_t vector, size_t size);
crpx_status crpx_char_vector_set (crpx_char_vector_t vector, size_t position, const char *string);
crpx_status crpx_char_vector_append (crpx_char_vector_t vector, size_t position, const char *suffix);
crpx_status crpx_char_vector_push (crpx_char_vector_t vector, const char *string);
/* Reduce/reorder in one operation; repeated indices copy their strings. */
crpx_status crpx_char_vector_select (crpx_char_vector_t vector, const size_t *indices, size_t count);
/* Sort lexically or by decreasing length; old_indices maps new positions to old. old_indices may be NULL. Ties retain original order. */
crpx_status crpx_char_vector_sort (crpx_char_vector_t vector, bool lexical, size_t *old_indices);
crpx_status crpx_char_vector_remove_empty (crpx_char_vector_t vector, size_t *removed);
crpx_status crpx_char_vector_deduplicate (crpx_char_vector_t vector, size_t *removed);
bool crpx_char_vector_equal (const struct crpx_char_vector_struct *a, const struct crpx_char_vector_struct *b);
crpx_status crpx_char_vector_find (const struct crpx_char_vector_struct *vector, const char *string, size_t *position);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
