# `<curupixa/index_arrangement.h>`
Enumerate and manipulate combinations and permutations of indices.

Include `<curupixa/index_arrangement.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`global/global_variable.h`](global_global_variable.md) | Included automatically. |
## Public functions
[`crpx_index_combination_is_valid()`](#crpx_index_combination_is_valid), [`crpx_index_combination_new()`](#crpx_index_combination_new), [`crpx_index_combination_next()`](#crpx_index_combination_next), [`crpx_index_combination_prev()`](#crpx_index_combination_prev), [`crpx_index_combination_reset_first()`](#crpx_index_combination_reset_first), [`crpx_index_combination_reset_last()`](#crpx_index_combination_reset_last), [`crpx_index_permutation_combine()`](#crpx_index_permutation_combine), [`crpx_index_permutation_inverse()`](#crpx_index_permutation_inverse), [`crpx_index_permutation_is_valid()`](#crpx_index_permutation_is_valid), [`crpx_index_permutation_new()`](#crpx_index_permutation_new), [`crpx_index_permutation_next()`](#crpx_index_permutation_next), [`crpx_index_permutation_prev()`](#crpx_index_permutation_prev), [`crpx_index_permutation_reset()`](#crpx_index_permutation_reset), [`crpx_index_permutation_reverse()`](#crpx_index_permutation_reverse), [`crpx_index_permutation_swap()`](#crpx_index_permutation_swap), [`crpx_index_permutation_swap_no_checks()`](#crpx_index_permutation_swap_no_checks).
### crpx_index_combination_is_valid
```c
bool crpx_index_combination_is_valid (crpx_index_combination_t c);
```
### crpx_index_combination_new
combination (k = 2, n = 4) : { 0 1 }{ 0 2 }{ 0 3 }{ 1 2 }{ 1 3 }{ 2 3 } notice that all are in increasing order

```c
crpx_index_combination_t crpx_index_combination_new (crpx_global_t cglob, size_t n, size_t k);
```
### crpx_index_combination_next
```c
bool crpx_index_combination_next (crpx_index_combination_t c);
```
### crpx_index_combination_prev
```c
bool crpx_index_combination_prev (crpx_index_combination_t c);
```
### crpx_index_combination_reset_first
```c
void crpx_index_combination_reset_first (crpx_index_combination_t c);
```
### crpx_index_combination_reset_last
```c
void crpx_index_combination_reset_last (crpx_index_combination_t c);
```
### crpx_index_permutation_combine
```c
bool crpx_index_permutation_combine (crpx_index_permutation_t p, const crpx_index_permutation_t pa,
                                     const crpx_index_permutation_t pb);
```
### crpx_index_permutation_inverse
```c
bool crpx_index_permutation_inverse (crpx_index_permutation_t q, const crpx_index_permutation_t p);
```
### crpx_index_permutation_is_valid
Validity predicates and normal iterator exhaustion are not errors. Constructors and operations report failures through the context logger and the thread-local status diagnostics. Each worker must own the arrangement it mutates.

```c
bool crpx_index_permutation_is_valid (const crpx_index_permutation_t p);
```
### crpx_index_permutation_new
permutations (size=3) : {0 1 2} {0 2 1} {1 0 2} {1 2 0} {2 0 1} {2 1 0}

```c
crpx_index_permutation_t crpx_index_permutation_new (crpx_global_t cglob, size_t n);
```
### crpx_index_permutation_next
```c
bool crpx_index_permutation_next (crpx_index_permutation_t p);
```
### crpx_index_permutation_prev
```c
bool crpx_index_permutation_prev (crpx_index_permutation_t p);
```
### crpx_index_permutation_reset
```c
void crpx_index_permutation_reset (crpx_index_permutation_t p);
```
### crpx_index_permutation_reverse
```c
void crpx_index_permutation_reverse (crpx_index_permutation_t p);
```
### crpx_index_permutation_swap
```c
bool crpx_index_permutation_swap (crpx_index_permutation_t p, const size_t i, const size_t j);
```
### crpx_index_permutation_swap_no_checks
```c
void crpx_index_permutation_swap_no_checks (crpx_index_permutation_t p, const size_t i, const size_t j);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef _curupixa_index_arrangement_h_
#define _curupixa_index_arrangement_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include "global/global_variable.h"

typedef struct {
  size_t size, *idx;
  crpx_global_t cglob;
} crpx_index_permutation_struct, *crpx_index_permutation_t;

typedef struct {
  size_t k, n, *idx;
  crpx_global_t cglob;
} crpx_index_combination_struct, *crpx_index_combination_t;

/* permutations (size=3) : {0 1 2} {0 2 1} {1 0 2} {1 2 0} {2 0 1} {2 1 0} */

crpx_index_permutation_t crpx_index_permutation_new (crpx_global_t cglob, size_t n);
void del_crpx_index_permutation (crpx_index_permutation_t p);
void crpx_index_permutation_reset (crpx_index_permutation_t p);
bool crpx_index_permutation_swap (crpx_index_permutation_t p, const size_t i, const size_t j);
void crpx_index_permutation_swap_no_checks (crpx_index_permutation_t p, const size_t i, const size_t j);
/* Validity predicates and normal iterator exhaustion are not errors. Constructors and operations report failures through the context logger
   and the thread-local status diagnostics. Each worker must own the arrangement it mutates. */
bool crpx_index_permutation_is_valid (const crpx_index_permutation_t p);
void crpx_index_permutation_reverse (crpx_index_permutation_t p); // reverse all elements backwards
bool crpx_index_permutation_inverse (crpx_index_permutation_t q, const crpx_index_permutation_t p);
bool crpx_index_permutation_next (crpx_index_permutation_t p);
bool crpx_index_permutation_prev (crpx_index_permutation_t p);
bool crpx_index_permutation_combine (crpx_index_permutation_t p, const crpx_index_permutation_t pa,
                                     const crpx_index_permutation_t pb);

/* combination (k = 2, n = 4) : { 0 1 }{ 0 2 }{ 0 3 }{ 1 2 }{ 1 3 }{ 2 3 } notice that all are in increasing order */

crpx_index_combination_t crpx_index_combination_new (crpx_global_t cglob, size_t n, size_t k);
void del_crpx_index_combination (crpx_index_combination_t c);
void crpx_index_combination_reset_first (crpx_index_combination_t c);
void crpx_index_combination_reset_last (crpx_index_combination_t c);
bool crpx_index_combination_is_valid (crpx_index_combination_t c);
bool crpx_index_combination_next (crpx_index_combination_t c);
bool crpx_index_combination_prev (crpx_index_combination_t c);

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
