/* SPDX-License-Identifier: MIT */
/* Branch length grids. Work in original time units except when spacing points on a
   transformed axis. No tree or model state is retained. */
#include "length_grid.h"
#include "prob_distribution.h"
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static bool
replace_zero_endpoints (double *minimum, double *maximum, double zero)
{
  if (!isfinite (zero) || zero <= 0 || !isfinite (*minimum) || !isfinite (*maximum) ||
      *minimum < 0 || *maximum < *minimum) return false;
  if (!*minimum) *minimum = zero;
  if (!*maximum) *maximum = zero;
  return *minimum <= *maximum;
}

static crpx_status
fill_regular_grid (double minimum, double maximum, double zero, size_t count, double *points, bool logarithmic)
{
  if (!points || !count || !replace_zero_endpoints (&minimum, &maximum, zero) || (count == 1) != (minimum == maximum))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (count > SIZE_MAX / sizeof (*points)) return CRPX_ERROR_OVERFLOW;
  points[0] = minimum;
  if (count == 1) return CRPX_OK;
  long double start = logarithmic ? logl (minimum) : minimum;
  long double end = logarithmic ? logl (maximum) : maximum;
  for (size_t i = 1; i + 1 < count; ++i) {
    long double x = start + (end - start) * ((long double)i / (count - 1));
    points[i] = logarithmic ? (double)expl (x) : (double)x;
    if (!(points[i] > points[i - 1] && points[i] < maximum)) return CRPX_ERROR_NUMERIC;
  }
  points[count - 1] = maximum;
  return CRPX_OK;
}

crpx_status
crpx_length_grid_init_linear (double minimum, double maximum, double zero, size_t count, double *points)
{
  return CRPX_REPORT_STATUS (fill_regular_grid (minimum, maximum, zero, count, points, false));
}

crpx_status
crpx_length_grid_init_logarithmic (double minimum, double maximum, double zero, size_t count, double *points)
{
  return CRPX_REPORT_STATUS (fill_regular_grid (minimum, maximum, zero, count, points, true));
}

crpx_status
crpx_length_grid_init_gamma (double mean, double shape, double zero, size_t count, double *points)
{
  if (!isfinite (mean) || mean < 0 || !isfinite (zero) || zero <= 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!mean) mean = zero;
  /* Using a unit-mean variate avoids overflow in the rate shape/mean. */
  crpx_status status = crpx_discrete_gamma (shape, shape, points, count);
  if (status) return status;
  for (size_t i = 0; i < count; ++i) {
    points[i] *= mean;
    if (!isfinite (points[i]) || !(points[i] > (i ? points[i - 1] : 0))) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  }
  return CRPX_OK;
}

static int
compare_lengths (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

static crpx_status
select_observed_lengths (const double *values, size_t n, double zero, size_t count, double *points, size_t *used)
{
  if (!values || !n || !isfinite (zero) || zero <= 0 || !count || !points || !used)
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof (*values) || count > SIZE_MAX / sizeof (*points)) return CRPX_ERROR_OVERFLOW;
  for (size_t i = 0; i < n; ++i)
    if (!isfinite (values[i]) || values[i] < 0) return CRPX_ERROR_INVALID_ARGUMENT;
  /* With enough output space the caller's array doubles as sorting storage. */
  double *sorted = count < n ? malloc (n * sizeof (*sorted)) : points;
  if (!sorted) return CRPX_ERROR_ALLOCATION;
  memmove (sorted, values, n * sizeof (*sorted));
  for (size_t i = 0; i < n; ++i) if (!sorted[i]) sorted[i] = zero;
  qsort (sorted, n, sizeof (*sorted), compare_lengths);

  if (count > n) count = n;
  /* Increment ranks by (n-1)/(count-1) using integer remainders to avoid an
     overflowing product. The initial half-denominator rounds to nearest. */
  size_t intervals = count > 1 ? count - 1 : 1;
  size_t rank = count > 1 ? 0 : n / 2, remainder = intervals / 2, written = 0;
  for (size_t i = 0; i < count; ++i) {
    double value = sorted[rank];
    if (!written || points[written - 1] != value) points[written++] = value;
    rank += (n - 1) / intervals;
    remainder += (n - 1) % intervals;
    if (remainder >= intervals) {
      ++rank;
      remainder -= intervals;
    }
  }
  if (sorted != points) free (sorted);
  *used = written;
  return CRPX_OK;
}

crpx_status
crpx_length_grid_init_distinct (const double *values, size_t n, double zero, double *points, size_t *used)
{
  return CRPX_REPORT_STATUS (select_observed_lengths (values, n, zero, n, points, used));
}

crpx_status
crpx_length_grid_init_empirical (const double *values, size_t n, double zero, size_t count, double *points,
                                 size_t *used)
{
  return CRPX_REPORT_STATUS (select_observed_lengths (values, n, zero, count, points, used));
}

crpx_status
crpx_length_grid_init_adaptive (double minimum, double maximum, double zero, double max_exit_rate, double tolerance,
                                double *points, size_t capacity, size_t *used)
{
  if (!used || (!points && capacity) || !replace_zero_endpoints (&minimum, &maximum, zero) ||
      !isfinite (max_exit_rate) || max_exit_rate < 0 || !(tolerance > 0 && tolerance < 1))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);

  /* With nu >= max exit rate, uniformisation bounds each |P''(t)| by
     2 nu^2 / (1/2 + nu t). For a step d in y = sqrt(1/2 + nu t),
     h^2 max|P''|/8 <= d^2 (1 + d/sqrt(2))^2. Invert without cancellation. */
  long double nu = max_exit_rate;
  long double start = sqrtl (0.5L + nu * minimum), end = sqrtl (0.5L + nu * maximum);
  long double span = (long double)maximum - minimum;
  long double step = 2 * sqrtl (tolerance) / (1 + sqrtl (1 + 2 * sqrtl (2.L * tolerance)));
  long double intervals = ceill ((nu * span / (start + end)) / step);
  if (!isfinite (intervals) || intervals >= SIZE_MAX / sizeof (*points))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t count = intervals >= 1 ? (size_t)intervals + 1 : (span ? 2 : 1);
  *used = count;
  if (!points) return CRPX_OK;
  if (capacity < count) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  points[0] = minimum;
  for (size_t i = 1; i < count; ++i) {
    /* Recover t from y without subtracting 1/2 from a nearly equal square.
       This also covers a zero generator, whose transition is constant. */
    long double axis_fraction = (long double)i / (count - 1);
    long double fraction = axis_fraction * (2 * start + axis_fraction * (end - start)) / (start + end);
    points[i] = i + 1 == count ? maximum : (double)(minimum + fraction * span);
    /* Check the actual interval after rounding to double. A very small tolerance
       can require steps finer than the local spacing of representable lengths. */
    long double width = (long double)points[i] - points[i - 1];
    long double scaled_lower = nu * points[i - 1];
    if (!(width > 0) || nu * width > sqrtl (8 * (long double)tolerance * fmaxl (0.5L, scaled_lower)))
      return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  }
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_length_grid_log (double minimum, double maximum, double zero, size_t count, double *points)
{ return crpx_length_grid_init_logarithmic (minimum, maximum, zero, count, points); }

crpx_status
crpx_length_grid_adaptive (double minimum, double maximum, double zero, double max_exit_rate, double tolerance,
                           double *points, size_t capacity, size_t *used)
{ return crpx_length_grid_init_adaptive (minimum, maximum, zero, max_exit_rate, tolerance, points, capacity, used); }

crpx_status
crpx_length_grid_linear (double minimum, double maximum, double zero, size_t count, double *points)
{ return crpx_length_grid_init_linear (minimum, maximum, zero, count, points); }

crpx_status
crpx_length_grid_gamma (double mean, double shape, double zero, size_t count, double *points)
{ return crpx_length_grid_init_gamma (mean, shape, zero, count, points); }

crpx_status
crpx_length_grid_distinct (const double *values, size_t n, double zero, double *points, size_t *used)
{ return crpx_length_grid_init_distinct (values, n, zero, points, used); }

crpx_status
crpx_length_grid_empirical (const double *values, size_t n, double zero, size_t count, double *points, size_t *used)
{ return crpx_length_grid_init_empirical (values, n, zero, count, points, used); }
