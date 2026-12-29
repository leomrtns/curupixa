/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file svd.c
   \brief Owned dense/CSC matrices and compatibility adapters to the shared array SVD.
   Matrix construction and conversions copy caller data. The Jacobi arithmetic lives in numerics_svd.c; this file handles storage and
   truncation only. */
#include "svd.h"
#include "numerics.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

struct crpx_matrix_struct {
  size_t rows, columns;
  double *values;
};
struct crpx_sparse_matrix_struct {
  size_t rows, columns, nonzero;
  size_t *offsets, *row_indices;
  double *values;
};
struct crpx_svd_struct {
  size_t rows, columns, rank;
  double *singular, *left, *right;
};

/* Test storage multiplication before any allocation or caller-array traversal. */
static bool
product_fits (size_t a, size_t b, size_t item_size)
{
  return !a || b <= SIZE_MAX / a / item_size;
}

/* Allocate the descriptor and zero-filled row-major values as one owned object. */
crpx_status
crpx_matrix_new (size_t rows, size_t columns, crpx_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!rows || !columns) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!product_fits (rows, columns, sizeof (double))) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_matrix_t matrix = calloc (1, sizeof (*matrix));
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  matrix->values = calloc (rows * columns, sizeof (double));
  if (!matrix->values) { free (matrix); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  matrix->rows = rows;
  matrix->columns = columns;
  *out = matrix;
  return CRPX_OK;
}

/* Copy ordinary contiguous values without taking ownership of the input. */
crpx_status
crpx_matrix_new_from_array (const double *values, size_t rows, size_t columns, crpx_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!values) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_matrix_new (rows, columns, out);
  if (status == CRPX_OK) memcpy ((*out)->values, values, rows * columns * sizeof (double));
  return CRPX_REPORT_STATUS (status);
}

/* Release values and descriptor; NULL permits unconditional cleanup paths. */
void
crpx_matrix_free (crpx_matrix_t matrix)
{
  if (matrix) { free (matrix->values); free (matrix); }
}
/* Return the stored row dimension without exposing descriptor internals. */
size_t
crpx_matrix_rows (const struct crpx_matrix_struct *matrix)
{
  return matrix ? matrix->rows : 0;
}
/* Return the stored column dimension, or zero for a missing object. */
size_t
crpx_matrix_columns (const struct crpx_matrix_struct *matrix)
{
  return matrix ? matrix->columns : 0;
}
/* Borrow mutable values; the matrix remains responsible for their lifetime. */
double *
crpx_matrix_data (crpx_matrix_t matrix)
{
  return matrix ? matrix->values : NULL;
}
/* Borrow values through a read-only pointer for concurrent read-only clients. */
const double *
crpx_matrix_const_data (const struct crpx_matrix_struct *matrix)
{
  return matrix ? matrix->values : NULL;
}

/* Check both indices before reading a single stored element. */
crpx_status
crpx_matrix_get (const struct crpx_matrix_struct *matrix, size_t row, size_t column, double *out)
{
  if (!matrix || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (row >= matrix->rows || column >= matrix->columns) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *out = matrix->values[row * matrix->columns + column];
  return CRPX_OK;
}

/* Check both indices before changing a single stored element. */
crpx_status
crpx_matrix_set (crpx_matrix_t matrix, size_t row, size_t column, double value)
{
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (row >= matrix->rows || column >= matrix->columns) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  matrix->values[row * matrix->columns + column] = value;
  return CRPX_OK;
}

/* Allocate an independent transpose; no shared view or alias survives. */
crpx_status
crpx_matrix_transpose (const struct crpx_matrix_struct *matrix, crpx_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_matrix_new (matrix->columns, matrix->rows, out);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t i = 0; i < matrix->rows; ++i)
    for (size_t j = 0; j < matrix->columns; ++j)
      (*out)->values[j * matrix->rows + i] = matrix->values[i * matrix->columns + j];
  return CRPX_OK;
}

/* Accumulate each row dot product in extended precision into caller storage. */
crpx_status
crpx_matrix_multiply_vector (const struct crpx_matrix_struct *matrix, const double *input, size_t input_size,
                             double *output, size_t output_size)
{
  if (!matrix || !input || !output) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (input_size != matrix->columns || output_size != matrix->rows)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < matrix->rows; ++i) {
    long double sum = 0;
    for (size_t j = 0; j < matrix->columns; ++j) sum += (long double)matrix->values[i * matrix->columns + j] * input[j];
    output[i] = (double)sum;
  }
  return CRPX_OK;
}

/* Validate canonical CSC offsets/indices, then copy all supplied arrays. */
crpx_status
crpx_sparse_matrix_new (size_t rows, size_t columns, size_t nonzero, const size_t *offsets, const size_t *row_indices,
                        const double *values, crpx_sparse_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!rows || !columns || !offsets || (nonzero && (!row_indices || !values)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (columns == SIZE_MAX || columns + 1 > SIZE_MAX / sizeof (size_t) || nonzero > SIZE_MAX / sizeof (size_t) ||
      nonzero > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (offsets[0] || offsets[columns] != nonzero) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t j = 0; j < columns; ++j) {
    if (offsets[j] > offsets[j + 1] || offsets[j + 1] > nonzero)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t k = offsets[j]; k < offsets[j + 1]; ++k)
      if (row_indices[k] >= rows || (k > offsets[j] && row_indices[k] <= row_indices[k - 1]))
        return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  crpx_sparse_matrix_t matrix = calloc (1, sizeof (*matrix));
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  matrix->offsets = malloc ((columns + 1) * sizeof (size_t));
  if (nonzero) {
    matrix->row_indices = malloc (nonzero * sizeof (size_t));
    matrix->values = malloc (nonzero * sizeof (double));
  }
  if (!matrix->offsets || (nonzero && (!matrix->row_indices || !matrix->values))) {
    crpx_sparse_matrix_free (matrix);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  matrix->rows = rows;
  matrix->columns = columns;
  matrix->nonzero = nonzero;
  memcpy (matrix->offsets, offsets, (columns + 1) * sizeof (size_t));
  if (nonzero) {
    memcpy (matrix->row_indices, row_indices, nonzero * sizeof (size_t));
    memcpy (matrix->values, values, nonzero * sizeof (double));
  }
  *out = matrix;
  return CRPX_OK;
}

/* Release all three CSC arrays and their descriptor, including partial objects. */
void
crpx_sparse_matrix_free (crpx_sparse_matrix_t matrix)
{
  if (matrix) { free (matrix->offsets); free (matrix->row_indices); free (matrix->values); free (matrix); }
}
/* Read the sparse row dimension, or zero when matrix is NULL. */
size_t
crpx_sparse_matrix_rows (const struct crpx_sparse_matrix_struct *matrix)
{
  return matrix ? matrix->rows : 0;
}
/* Read the sparse column dimension, or zero when matrix is NULL. */
size_t
crpx_sparse_matrix_columns (const struct crpx_sparse_matrix_struct *matrix)
{
  return matrix ? matrix->columns : 0;
}
/* Read the number of explicitly stored entries, which may include zeros. */
size_t
crpx_sparse_matrix_nonzero (const struct crpx_sparse_matrix_struct *matrix)
{
  return matrix ? matrix->nonzero : 0;
}
/* Borrow column boundaries; their storage belongs to the sparse matrix. */
const size_t *
crpx_sparse_matrix_offsets (const struct crpx_sparse_matrix_struct *matrix)
{
  return matrix ? matrix->offsets : NULL;
}
/* Borrow sorted row indices without permitting mutation of the CSC structure. */
const size_t *
crpx_sparse_matrix_row_indices (const struct crpx_sparse_matrix_struct *matrix)
{
  return matrix ? matrix->row_indices : NULL;
}
/* Borrow explicitly stored values; NULL also represents an empty value array. */
const double *
crpx_sparse_matrix_values (const struct crpx_sparse_matrix_struct *matrix)
{
  return matrix ? matrix->values : NULL;
}

/* Scatter CSC values into independently owned, initially zero dense storage. */
crpx_status
crpx_matrix_new_from_sparse (const struct crpx_sparse_matrix_struct *matrix, crpx_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_matrix_new (matrix->rows, matrix->columns, out);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t j = 0; j < matrix->columns; ++j)
    for (size_t k = matrix->offsets[j]; k < matrix->offsets[j + 1]; ++k)
      (*out)->values[matrix->row_indices[k] * matrix->columns + j] = matrix->values[k];
  return CRPX_OK;
}

/* Count then copy entries exceeding the absolute zero tolerance in column order. */
crpx_status
crpx_sparse_matrix_new_from_dense (const struct crpx_matrix_struct *matrix, double zero_tolerance,
                                   crpx_sparse_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!matrix || !isfinite (zero_tolerance) || zero_tolerance < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (matrix->columns == SIZE_MAX || matrix->columns + 1 > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t nonzero = 0;
  for (size_t i = 0; i < matrix->rows * matrix->columns; ++i) {
    if (!isfinite (matrix->values[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    nonzero += fabs (matrix->values[i]) > zero_tolerance;
  }
  if (nonzero > SIZE_MAX / sizeof (size_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *offsets = calloc (matrix->columns + 1, sizeof (size_t));
  size_t *indices = nonzero ? malloc (nonzero * sizeof (size_t)) : NULL;
  double *values = nonzero ? malloc (nonzero * sizeof (double)) : NULL;
  if (!offsets || (nonzero && (!indices || !values))) {
    free (offsets);
    free (indices);
    free (values);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  size_t count = 0;
  for (size_t j = 0; j < matrix->columns; ++j) {
    for (size_t i = 0; i < matrix->rows; ++i) if (fabs (matrix->values[i * matrix->columns + j]) > zero_tolerance) {
      indices[count] = i;
      values[count++] = matrix->values[i * matrix->columns + j];
    }
    offsets[j + 1] = count;
  }
  crpx_status status = crpx_sparse_matrix_new (matrix->rows, matrix->columns, nonzero, offsets, indices, values, out);
  free (offsets);
  free (indices);
  free (values);
  return CRPX_REPORT_STATUS (status);
}

/* Count entries by old row and scatter them into canonical transposed CSC order. */
crpx_status
crpx_sparse_matrix_transpose (const struct crpx_sparse_matrix_struct *matrix, crpx_sparse_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (matrix->rows == SIZE_MAX || matrix->rows + 1 > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *offsets = calloc (matrix->rows + 1, sizeof (size_t));
  size_t *next = calloc (matrix->rows, sizeof (size_t));
  size_t *indices = matrix->nonzero ? malloc (matrix->nonzero * sizeof (size_t)) : NULL;
  double *values = matrix->nonzero ? malloc (matrix->nonzero * sizeof (double)) : NULL;
  if (!offsets || !next || (matrix->nonzero && (!indices || !values))) {
    free (offsets);
    free (next);
    free (indices);
    free (values);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t k = 0; k < matrix->nonzero; ++k) offsets[matrix->row_indices[k] + 1]++;
  for (size_t i = 0; i < matrix->rows; ++i) offsets[i + 1] += offsets[i];
  memcpy (next, offsets, matrix->rows * sizeof (size_t));
  for (size_t j = 0; j < matrix->columns; ++j)
    for (size_t k = matrix->offsets[j]; k < matrix->offsets[j + 1]; ++k) {
      size_t position = next[matrix->row_indices[k]]++;
      indices[position] = j;
      values[position] = matrix->values[k];
    }
  crpx_status status =
      crpx_sparse_matrix_new (matrix->columns, matrix->rows, matrix->nonzero, offsets, indices, values, out);
  free (offsets);
  free (next);
  free (indices);
  free (values);
  return CRPX_REPORT_STATUS (status);
}

/* Zero the caller's output then accumulate each sparse column contribution. */
crpx_status
crpx_sparse_matrix_multiply_vector (const struct crpx_sparse_matrix_struct *matrix, const double *input,
                                    size_t input_size, double *output, size_t output_size)
{
  if (!matrix || !input || !output) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (input_size != matrix->columns || output_size != matrix->rows)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < output_size; ++i) output[i] = 0;
  for (size_t j = 0; j < matrix->columns; ++j)
    for (size_t k = matrix->offsets[j]; k < matrix->offsets[j + 1]; ++k)
      output[matrix->row_indices[k]] += matrix->values[k] * input[j];
  return CRPX_OK;
}

/* Release all owned thin factors; partial allocation and NULL are both safe. */
void
crpx_svd_free (crpx_svd_t decomposition)
{
  if (decomposition) {
    free (decomposition->singular);
    free (decomposition->left);
    free (decomposition->right);
    free (decomposition);
  }
}
/* Return the retained factor count, rather than an inferred numerical rank. */
size_t
crpx_svd_rank (const struct crpx_svd_struct *decomposition)
{
  return decomposition ? decomposition->rank : 0;
}
/* Return the original row count, or zero for NULL. */
size_t
crpx_svd_rows (const struct crpx_svd_struct *decomposition)
{
  return decomposition ? decomposition->rows : 0;
}
/* Return the original column count, or zero for NULL. */
size_t
crpx_svd_columns (const struct crpx_svd_struct *decomposition)
{
  return decomposition ? decomposition->columns : 0;
}
/* Borrow descending singular values for the lifetime of the decomposition. */
const double *
crpx_svd_singular_values (const struct crpx_svd_struct *decomposition)
{
  return decomposition ? decomposition->singular : NULL;
}
/* Borrow row-major left factors; rows are original observations. */
const double *
crpx_svd_left_vectors (const struct crpx_svd_struct *decomposition)
{
  return decomposition ? decomposition->left : NULL;
}
/* Borrow row-major transposed right factors; each row is a retained direction. */
const double *
crpx_svd_right_vectors_transposed (const struct crpx_svd_struct *decomposition)
{
  return decomposition ? decomposition->right : NULL;
}

/* Adapt the historical owned-matrix API to the shared array kernel.  Full thin factors are computed once, then leading columns are copied
   into the requested truncated result.  There is one Jacobi implementation for all consumers. */
crpx_status
crpx_svd_decompose (const struct crpx_matrix_struct *matrix, size_t rank, double tolerance, size_t sweeps,
                    crpx_svd_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!matrix || !isfinite (tolerance) || tolerance < 0 || tolerance >= 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t rows = matrix->rows, columns = matrix->columns;
  size_t thin = rows < columns ? rows : columns;
  if (!rank) rank = thin;
  if (rank > thin) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (!product_fits (rows, thin, sizeof (double)) || !product_fits (thin, columns, sizeof (double)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *u = malloc (rows * thin * sizeof (double));
  double *s = malloc (thin * sizeof (double));
  double *vt = malloc (thin * columns * sizeof (double));
  if (!u || !s || !vt) { free (u); free (s); free (vt); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  crpx_control control = {sweeps ? sweeps : 100, 0, tolerance ? tolerance : 8 * DBL_EPSILON};
  crpx_status status = crpx_svd_decompose_array (matrix->values, rows, columns, u, s, vt, &control, NULL);
  crpx_svd_t result = NULL;
  if (status != CRPX_OK) goto done;
  result = calloc (1, sizeof (*result));
  if (!result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  result->rows = rows;
  result->columns = columns;
  result->rank = rank;
  result->singular = malloc (rank * sizeof (double));
  result->left = malloc (rows * rank * sizeof (double));
  result->right = malloc (rank * columns * sizeof (double));
  if (!result->singular || !result->left || !result->right) {
    status = CRPX_ERROR_ALLOCATION;
    crpx_svd_free (result);
    goto done;
  }
  memcpy (result->singular, s, rank * sizeof (double));
  for (size_t i = 0; i < rows; ++i) memcpy (result->left + i * rank, u + i * thin, rank * sizeof (double));
  memcpy (result->right, vt, rank * columns * sizeof (double));
  *out = result;
done:
  free (u);
  free (s);
  free (vt);
  /* Retain the established owned-API overflow status for arithmetic overflow. */
  return CRPX_REPORT_STATUS (status == CRPX_ERROR_NUMERIC ? CRPX_ERROR_OVERFLOW : status);
}

/* Materialise a temporary dense matrix explicitly, then use the shared SVD adapter. */
crpx_status
crpx_svd_decompose_sparse (const struct crpx_sparse_matrix_struct *matrix, size_t rank, double tolerance, size_t sweeps,
                           crpx_svd_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_matrix_t dense;
  crpx_status status = crpx_matrix_new_from_sparse (matrix, &dense);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  status = crpx_svd_decompose (dense, rank, tolerance, sweeps, out);
  crpx_matrix_free (dense);
  return CRPX_REPORT_STATUS (status);
}

/* Multiply retained U, singular values and Vt into an independent dense result. */
crpx_status
crpx_svd_reconstruct (const struct crpx_svd_struct *decomposition, crpx_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!decomposition) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_matrix_new (decomposition->rows, decomposition->columns, out);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t i = 0; i < decomposition->rows; ++i)
    for (size_t j = 0; j < decomposition->columns; ++j) {
      long double sum = 0;
      for (size_t k = 0; k < decomposition->rank; ++k)
        sum += (long double)decomposition->left[i * decomposition->rank + k] * decomposition->singular[k] *
               decomposition->right[k * decomposition->columns + j];
      (*out)->values[i * decomposition->columns + j] = (double)sum;
    }
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_matrix_from_array (const double *values, size_t rows, size_t columns, crpx_matrix_t *out)
{ return crpx_matrix_new_from_array (values, rows, columns, out); }

crpx_status
crpx_sparse_matrix_to_dense (const struct crpx_sparse_matrix_struct *matrix, crpx_matrix_t *out)
{ return crpx_matrix_new_from_sparse (matrix, out); }

crpx_status
crpx_sparse_matrix_from_dense (const struct crpx_matrix_struct *matrix, double zero_tolerance,
                               crpx_sparse_matrix_t *out)
{ return crpx_sparse_matrix_new_from_dense (matrix, zero_tolerance, out); }
