# `<curupixa/svd.h>`
Owned matrices and thin SVD; link only curupixa::core.

Include `<curupixa/svd.h>` and link `curupixa::core`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/svd.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [foundation](../foundation.md), [probability numerics](../probability-numerics.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_matrix_columns()`](#crpx_matrix_columns), [`crpx_matrix_const_data()`](#crpx_matrix_const_data), [`crpx_matrix_data()`](#crpx_matrix_data), [`crpx_matrix_free()`](#crpx_matrix_free), [`crpx_matrix_from_array()`](#crpx_matrix_from_array), [`crpx_matrix_get()`](#crpx_matrix_get), [`crpx_matrix_multiply_vector()`](#crpx_matrix_multiply_vector), [`crpx_matrix_new()`](#crpx_matrix_new), [`crpx_matrix_rows()`](#crpx_matrix_rows), [`crpx_matrix_set()`](#crpx_matrix_set), [`crpx_matrix_transpose()`](#crpx_matrix_transpose), [`crpx_sparse_matrix_columns()`](#crpx_sparse_matrix_columns), [`crpx_sparse_matrix_free()`](#crpx_sparse_matrix_free), [`crpx_sparse_matrix_from_dense()`](#crpx_sparse_matrix_from_dense), [`crpx_sparse_matrix_multiply_vector()`](#crpx_sparse_matrix_multiply_vector), [`crpx_sparse_matrix_new()`](#crpx_sparse_matrix_new), [`crpx_sparse_matrix_nonzero()`](#crpx_sparse_matrix_nonzero), [`crpx_sparse_matrix_offsets()`](#crpx_sparse_matrix_offsets), [`crpx_sparse_matrix_row_indices()`](#crpx_sparse_matrix_row_indices), [`crpx_sparse_matrix_rows()`](#crpx_sparse_matrix_rows), [`crpx_sparse_matrix_to_dense()`](#crpx_sparse_matrix_to_dense), [`crpx_sparse_matrix_transpose()`](#crpx_sparse_matrix_transpose), [`crpx_sparse_matrix_values()`](#crpx_sparse_matrix_values), [`crpx_svd_columns()`](#crpx_svd_columns), [`crpx_svd_decompose()`](#crpx_svd_decompose), [`crpx_svd_decompose_sparse()`](#crpx_svd_decompose_sparse), [`crpx_svd_free()`](#crpx_svd_free), [`crpx_svd_left_vectors()`](#crpx_svd_left_vectors), [`crpx_svd_rank()`](#crpx_svd_rank), [`crpx_svd_reconstruct()`](#crpx_svd_reconstruct), [`crpx_svd_right_vectors_transposed()`](#crpx_svd_right_vectors_transposed), [`crpx_svd_rows()`](#crpx_svd_rows), [`crpx_svd_singular_values()`](#crpx_svd_singular_values).
### crpx_matrix_columns
Column query returns zero for NULL.

```c
size_t crpx_matrix_columns (const struct crpx_matrix_struct *matrix);
```
### crpx_matrix_const_data
Borrow read-only rows*columns storage; NULL owner returns NULL.

```c
const double *crpx_matrix_const_data (const struct crpx_matrix_struct *matrix);
```
### crpx_matrix_data
Borrow mutable rows*columns storage; NULL owner returns NULL.

```c
double *crpx_matrix_data (crpx_matrix_t matrix);
```
### crpx_matrix_free
Free matrix and values; NULL is accepted.

```c
void crpx_matrix_free (crpx_matrix_t matrix);
```
### crpx_matrix_from_array
Copy rows*columns doubles; non-finite values are stored, not rejected here.

```c
crpx_status crpx_matrix_from_array (const double *values, size_t rows, size_t columns, crpx_matrix_t *out);
```
### crpx_matrix_get
Read one zero-based element; OUT_OF_RANGE leaves required *out unchanged.

```c
crpx_status crpx_matrix_get (const struct crpx_matrix_struct *matrix, size_t row, size_t column, double *out);
```
### crpx_matrix_multiply_vector
Compute matrix*input into output[rows]; input_size=columns and output_size=rows. Inputs/output must not overlap. Values are not validated; non-finite arithmetic propagates in output, so CRPX_OK denotes valid dimensions, not finite results.

```c
crpx_status crpx_matrix_multiply_vector (const struct crpx_matrix_struct *matrix, const double *input,
                                         size_t input_size, double *output, size_t output_size);
```
### crpx_matrix_new
Allocate positive rows*columns zero-filled doubles.

```c
crpx_status crpx_matrix_new (size_t rows, size_t columns, crpx_matrix_t *out);
```
### crpx_matrix_rows
Dimension queries return zero for NULL.

```c
size_t crpx_matrix_rows (const struct crpx_matrix_struct *matrix);
```
### crpx_matrix_set
Set one zero-based element, including non-finite values; OUT_OF_RANGE on bounds failure.

```c
crpx_status crpx_matrix_set (crpx_matrix_t matrix, size_t row, size_t column, double value);
```
### crpx_matrix_transpose
Allocate columns-by-rows transpose; no values are shared with matrix.

```c
crpx_status crpx_matrix_transpose (const struct crpx_matrix_struct *matrix, crpx_matrix_t *out);
```
### crpx_sparse_matrix_columns
Return columns, or zero for NULL.

```c
size_t crpx_sparse_matrix_columns (const struct crpx_sparse_matrix_struct *matrix);
```
### crpx_sparse_matrix_free
Destroy the CSC arrays/descriptor; NULL is accepted.

```c
void crpx_sparse_matrix_free (crpx_sparse_matrix_t matrix);
```
### crpx_sparse_matrix_from_dense
Retain finite dense entries whose absolute value exceeds finite zero_tolerance>=0. Non-finite source values or tolerance return INVALID_ARGUMENT.

```c
crpx_status crpx_sparse_matrix_from_dense (const struct crpx_matrix_struct *matrix, double zero_tolerance,
                                           crpx_sparse_matrix_t *out);
```
### crpx_sparse_matrix_multiply_vector
Same dimensions, non-overlap and arithmetic propagation rules as dense multiply.

```c
crpx_status crpx_sparse_matrix_multiply_vector (const struct crpx_sparse_matrix_struct *matrix, const double *input,
                                                size_t input_size, double *output, size_t output_size);
```
### crpx_sparse_matrix_new
Compressed sparse columns: offsets has columns+1 entries, starts at zero, ends at nonzero, and is non-decreasing. Row indices must be strictly increasing within each column and <rows. Positive dimensions are required; nonzero may be zero, allowing NULL row_indices/values. Values may be non-finite. Construction copies all arrays. Invalid structural arrays return INVALID_ARGUMENT without retaining any input pointers.

```c
crpx_status crpx_sparse_matrix_new (size_t rows, size_t columns, size_t nonzero, const size_t *offsets,
                                    const size_t *row_indices, const double *values, crpx_sparse_matrix_t *out);
```
### crpx_sparse_matrix_nonzero
Return explicitly stored count, or zero for NULL (not an inferred numerical count).

```c
size_t crpx_sparse_matrix_nonzero (const struct crpx_sparse_matrix_struct *matrix);
```
### crpx_sparse_matrix_offsets
Borrow columns+1 boundaries; NULL owner returns NULL.

```c
const size_t *crpx_sparse_matrix_offsets (const struct crpx_sparse_matrix_struct *matrix);
```
### crpx_sparse_matrix_row_indices
Borrow nonzero row indices; empty storage or NULL owner can return NULL.

```c
const size_t *crpx_sparse_matrix_row_indices (const struct crpx_sparse_matrix_struct *matrix);
```
### crpx_sparse_matrix_rows
Return rows, or zero for NULL.

```c
size_t crpx_sparse_matrix_rows (const struct crpx_sparse_matrix_struct *matrix);
```
### crpx_sparse_matrix_to_dense
Allocate dense rows*columns storage, filling unstored cells with zero.

```c
crpx_status crpx_sparse_matrix_to_dense (const struct crpx_sparse_matrix_struct *matrix, crpx_matrix_t *out);
```
### crpx_sparse_matrix_transpose
Allocate independent CSC transpose with canonical sorted row indices.

```c
crpx_status crpx_sparse_matrix_transpose (const struct crpx_sparse_matrix_struct *matrix, crpx_sparse_matrix_t *out);
```
### crpx_sparse_matrix_values
Borrow nonzero values; empty storage or NULL owner can return NULL.

```c
const double *crpx_sparse_matrix_values (const struct crpx_sparse_matrix_struct *matrix);
```
### crpx_svd_columns
Return original columns, or zero for NULL.

```c
size_t crpx_svd_columns (const struct crpx_svd_struct *decomposition);
```
### crpx_svd_decompose
Thin SVD A = U diag(s) Vt. Singular values decrease. U has rows*rank entries, Vt has rank*columns entries. rank=0 keeps min(rows,columns). tolerance=0 uses 8*DBL_EPSILON; sweeps=0 uses 100. All workspaces are local and failures leave *out=NULL. CRPX_ERROR_CONVERGENCE reports an exhausted sweep limit. This dependency-free dense Jacobi backend targets small/moderate matrices; sparse input is explicitly materialised, so storage is O(rows*columns). Columns for numerically zero singular values may be zero vectors. Input values must be finite, 0<=tolerance<1 and rank<=min(rows,columns); excessive rank returns OUT_OF_RANGE. This calls crpx_svd_array, including its relative null-column deflation; rank is the retained count, not a numerical rank estimate.

```c
crpx_status crpx_svd_decompose (const struct crpx_matrix_struct *matrix, size_t rank, double tolerance, size_t sweeps,
                                crpx_svd_t *out);
```
### crpx_svd_decompose_sparse
Same controls/result as dense decomposition; explicitly allocate a full dense copy first.

```c
crpx_status crpx_svd_decompose_sparse (const struct crpx_sparse_matrix_struct *matrix, size_t rank, double tolerance,
                                       size_t sweeps, crpx_svd_t *out);
```
### crpx_svd_free
Destroy the decomposition and all its factor arrays; NULL is accepted.

```c
void crpx_svd_free (crpx_svd_t decomposition);
```
### crpx_svd_left_vectors
Borrow U[rows*rank], row-major; NULL owner returns NULL.

```c
const double *crpx_svd_left_vectors (const struct crpx_svd_struct *decomposition);
```
### crpx_svd_rank
Return retained factor count, or zero for NULL.

```c
size_t crpx_svd_rank (const struct crpx_svd_struct *decomposition);
```
### crpx_svd_reconstruct
Allocate U*diag(s)*Vt[rows*columns]. Truncation is an algebraic approximation, not evidence that omitted directions are physical background. Arithmetic overflow is not separately diagnosed by this matrix multiplication.

```c
crpx_status crpx_svd_reconstruct (const struct crpx_svd_struct *decomposition, crpx_matrix_t *out);
```
### crpx_svd_right_vectors_transposed
Borrow Vt[rank*columns], row-major; NULL owner returns NULL.

```c
const double *crpx_svd_right_vectors_transposed (const struct crpx_svd_struct *decomposition);
```
### crpx_svd_rows
Return original rows, or zero for NULL.

```c
size_t crpx_svd_rows (const struct crpx_svd_struct *decomposition);
```
### crpx_svd_singular_values
Borrow rank descending singular values; NULL owner returns NULL.

```c
const double *crpx_svd_singular_values (const struct crpx_svd_struct *decomposition);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_SVD_H
#define CURUPIXA_SVD_H
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_matrix_struct *crpx_matrix_t;
typedef struct crpx_sparse_matrix_struct *crpx_sparse_matrix_t;
typedef struct crpx_svd_struct *crpx_svd_t;

/* Matrices own their storage. Dense arrays use row-major order. Concurrent reads are safe; callers serialise changes and destruction of the
   same matrix. */
/* Allocate positive rows*columns zero-filled doubles. */
crpx_status crpx_matrix_new (size_t rows, size_t columns, crpx_matrix_t *out);
/* Copy rows*columns doubles; non-finite values are stored, not rejected here. */
crpx_status crpx_matrix_from_array (const double *values, size_t rows, size_t columns, crpx_matrix_t *out);
/* Free matrix and values; NULL is accepted. */
void crpx_matrix_free (crpx_matrix_t matrix);
/* Dimension queries return zero for NULL. */
size_t crpx_matrix_rows (const struct crpx_matrix_struct *matrix);
/* Column query returns zero for NULL. */
size_t crpx_matrix_columns (const struct crpx_matrix_struct *matrix);
/* Borrow mutable rows*columns storage; NULL owner returns NULL. */
double *crpx_matrix_data (crpx_matrix_t matrix);
/* Borrow read-only rows*columns storage; NULL owner returns NULL. */
const double *crpx_matrix_const_data (const struct crpx_matrix_struct *matrix);
/* Read one zero-based element; OUT_OF_RANGE leaves required *out unchanged. */
crpx_status crpx_matrix_get (const struct crpx_matrix_struct *matrix, size_t row, size_t column, double *out);
/* Set one zero-based element, including non-finite values; OUT_OF_RANGE on bounds failure. */
crpx_status crpx_matrix_set (crpx_matrix_t matrix, size_t row, size_t column, double value);
/* Allocate columns-by-rows transpose; no values are shared with matrix. */
crpx_status crpx_matrix_transpose (const struct crpx_matrix_struct *matrix, crpx_matrix_t *out);
/* Compute matrix*input into output[rows]; input_size=columns and output_size=rows. Inputs/output must not overlap. Values are not
   validated; non-finite arithmetic propagates in output, so CRPX_OK denotes valid dimensions, not finite results. */
crpx_status crpx_matrix_multiply_vector (const struct crpx_matrix_struct *matrix, const double *input,
                                         size_t input_size, double *output, size_t output_size);

/* Compressed sparse columns: offsets has columns+1 entries, starts at zero, ends at nonzero, and is non-decreasing. Row indices must be
   strictly increasing within each column and <rows. Positive dimensions are required; nonzero may be zero, allowing NULL
   row_indices/values. Values may be non-finite. Construction copies all arrays. Invalid structural arrays return INVALID_ARGUMENT without
   retaining any input pointers. */
crpx_status crpx_sparse_matrix_new (size_t rows, size_t columns, size_t nonzero, const size_t *offsets,
                                    const size_t *row_indices, const double *values, crpx_sparse_matrix_t *out);
/* Destroy the CSC arrays/descriptor; NULL is accepted. */
void crpx_sparse_matrix_free (crpx_sparse_matrix_t matrix);
/* Return rows, or zero for NULL. */
size_t crpx_sparse_matrix_rows (const struct crpx_sparse_matrix_struct *matrix);
/* Return columns, or zero for NULL. */
size_t crpx_sparse_matrix_columns (const struct crpx_sparse_matrix_struct *matrix);
/* Return explicitly stored count, or zero for NULL (not an inferred numerical count). */
size_t crpx_sparse_matrix_nonzero (const struct crpx_sparse_matrix_struct *matrix);
/* Borrow columns+1 boundaries; NULL owner returns NULL. */
const size_t *crpx_sparse_matrix_offsets (const struct crpx_sparse_matrix_struct *matrix);
/* Borrow nonzero row indices; empty storage or NULL owner can return NULL. */
const size_t *crpx_sparse_matrix_row_indices (const struct crpx_sparse_matrix_struct *matrix);
/* Borrow nonzero values; empty storage or NULL owner can return NULL. */
const double *crpx_sparse_matrix_values (const struct crpx_sparse_matrix_struct *matrix);
/* Allocate dense rows*columns storage, filling unstored cells with zero. */
crpx_status crpx_sparse_matrix_to_dense (const struct crpx_sparse_matrix_struct *matrix, crpx_matrix_t *out);
/* Retain finite dense entries whose absolute value exceeds finite zero_tolerance>=0. Non-finite source values or tolerance return
   INVALID_ARGUMENT. */
crpx_status crpx_sparse_matrix_from_dense (const struct crpx_matrix_struct *matrix, double zero_tolerance,
                                           crpx_sparse_matrix_t *out);
/* Allocate independent CSC transpose with canonical sorted row indices. */
crpx_status crpx_sparse_matrix_transpose (const struct crpx_sparse_matrix_struct *matrix, crpx_sparse_matrix_t *out);
/* Same dimensions, non-overlap and arithmetic propagation rules as dense multiply. */
crpx_status crpx_sparse_matrix_multiply_vector (const struct crpx_sparse_matrix_struct *matrix, const double *input,
                                                size_t input_size, double *output, size_t output_size);

/* Thin SVD A = U diag(s) Vt. Singular values decrease. U has rows*rank entries, Vt has rank*columns entries. rank=0 keeps
   min(rows,columns). tolerance=0 uses 8*DBL_EPSILON; sweeps=0 uses 100. All workspaces are local and failures leave *out=NULL.
   CRPX_ERROR_CONVERGENCE reports an exhausted sweep limit. This dependency-free dense Jacobi backend targets small/moderate matrices;
   sparse input is explicitly materialised, so storage is O(rows*columns). Columns for numerically zero singular values may be zero vectors.
   Input values must be finite, 0<=tolerance<1 and rank<=min(rows,columns); excessive rank returns OUT_OF_RANGE. This calls crpx_svd_array,
   including its relative null-column deflation; rank is the retained count, not a numerical rank estimate. */
crpx_status crpx_svd_decompose (const struct crpx_matrix_struct *matrix, size_t rank, double tolerance, size_t sweeps,
                                crpx_svd_t *out);
/* Same controls/result as dense decomposition; explicitly allocate a full dense copy first. */
crpx_status crpx_svd_decompose_sparse (const struct crpx_sparse_matrix_struct *matrix, size_t rank, double tolerance,
                                       size_t sweeps, crpx_svd_t *out);
/* Destroy the decomposition and all its factor arrays; NULL is accepted. */
void crpx_svd_free (crpx_svd_t decomposition);
/* Return retained factor count, or zero for NULL. */
size_t crpx_svd_rank (const struct crpx_svd_struct *decomposition);
/* Return original rows, or zero for NULL. */
size_t crpx_svd_rows (const struct crpx_svd_struct *decomposition);
/* Return original columns, or zero for NULL. */
size_t crpx_svd_columns (const struct crpx_svd_struct *decomposition);
/* Borrow rank descending singular values; NULL owner returns NULL. */
const double *crpx_svd_singular_values (const struct crpx_svd_struct *decomposition);
/* Borrow U[rows*rank], row-major; NULL owner returns NULL. */
const double *crpx_svd_left_vectors (const struct crpx_svd_struct *decomposition);
/* Borrow Vt[rank*columns], row-major; NULL owner returns NULL. */
const double *crpx_svd_right_vectors_transposed (const struct crpx_svd_struct *decomposition);
/* Allocate U*diag(s)*Vt[rows*columns]. Truncation is an algebraic approximation, not evidence that omitted directions are physical
   background. Arithmetic overflow is not separately diagnosed by this matrix multiplication. */
crpx_status crpx_svd_reconstruct (const struct crpx_svd_struct *decomposition, crpx_matrix_t *out);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
