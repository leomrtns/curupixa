/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file numerics_internal.h
    \brief Private checked array validation shared by independent QR/SVD objects. */
#ifndef CURUPIXA_NUMERICS_INTERNAL_H
#define CURUPIXA_NUMERICS_INTERNAL_H
#include "numerics.h"
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>

/* Reject impossible storage before traversing caller memory. */
static inline int
crpx_numerics_valid (const double *a, size_t m, size_t n)
{
  if (!a || !m || !n || m > SIZE_MAX / n / sizeof (double)) return 0;
  for (size_t i = 0; i < m*n; ++i)
    if (!isfinite (a[i])) return 0;
  return 1;
}

/* Apply one Householder step to an already scaled/whitened design and response.
   QR least squares and Gaussian regression share the reflector arithmetic but
   retain different outputs: the regression also needs R for covariance/REML.
   norm is the checked trailing-column norm and must be finite and positive. */
static inline crpx_status
crpx_qr_reflector (double *matrix, double *response, size_t rows, size_t columns,
                   size_t column, double norm)
{
  double old = matrix[column * columns + column], diagonal = -copysign (norm, old);
  double first = old - diagonal, tau = (diagonal - old) / diagonal;
  if (!isfinite (first)) return CRPX_ERROR_NUMERIC;
  matrix[column * columns + column] = diagonal;
  for (size_t i = column + 1; i < rows; ++i)
    matrix[i * columns + column] /= first;
  for (size_t j = column + 1; j < columns; ++j) {
    long double product = matrix[column * columns + j];
    for (size_t i = column + 1; i < rows; ++i)
      product += (long double)matrix[i * columns + column] * matrix[i * columns + j];
    double change = (double)(tau * product);
    matrix[column * columns + j] -= change;
    for (size_t i = column + 1; i < rows; ++i)
      matrix[i * columns + j] -= matrix[i * columns + column] * change;
  }
  long double product = response[column];
  for (size_t i = column + 1; i < rows; ++i)
    product += (long double)matrix[i * columns + column] * response[i];
  double change = (double)(tau * product);
  response[column] -= change;
  for (size_t i = column + 1; i < rows; ++i)
    response[i] -= matrix[i * columns + column] * change;
  return CRPX_OK;
}
#endif
