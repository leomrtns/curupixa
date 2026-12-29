/* SPDX-License-Identifier: MIT */
/* Continuous-time Markov chains. Uniformisation gives a nonnegative series for both
   forward and transposed products, including reducible chains and zero-rate states.
   See docs/numerics.md for the Poisson tail and resolvent algorithms. */
#include "ctmc.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

struct crpx_ctmc {
  size_t n, positive_rates;
  double max_exit_rate;
  double *rate_matrix; /* Q, row major. */
  double *step;        /* Embedded transition I + Q/max_exit_rate, stored by columns. */
  /* Compress the embedded chain B^T only when indexing saves space. */
  size_t *start;
  uint16_t *column;
  bool tridiagonal;
};

size_t
crpx_markov_state_count (const crpx_markov *chain)
{ return chain ? chain->n : 0; }
size_t
crpx_markov_positive_rate_count (const crpx_markov *chain)
{ return chain ? chain->positive_rates : 0; }
const double *
crpx_markov_get_rate_matrix (const crpx_markov *chain)
{ return chain ? chain->rate_matrix : NULL; }
void
crpx_markov_free (crpx_markov *chain)
{
  if (!chain) return;
  free (chain->rate_matrix);
  free (chain->step);
  free (chain->start);
  free (chain->column);
  free (chain);
}

/* Exit rates derive from the off-diagonals. Recomputing a rounded diagonal also
   keeps B nonnegative when several rows have nearly equal exit rates. */
static crpx_status
prepare_embedded_chain (crpx_markov *chain, const double *rate_matrix)
{
  size_t n = chain->n;
  chain->rate_matrix = malloc (n * n * sizeof (double));
  if (!chain->rate_matrix) return CRPX_ERROR_ALLOCATION;
  chain->tridiagonal = true;
  for (size_t i = 0; i < n; ++i) {
    long double exit_rate = 0;
    for (size_t j = 0; j < n; ++j) {
      double a = rate_matrix[i * n + j];
      if (!isfinite (a) || (i == j ? a > 0 : a < 0)) return CRPX_ERROR_INVALID_ARGUMENT;
      if (i == j) continue;
      chain->rate_matrix[i * n + j] = a;
      if (a > 0) {
        ++chain->positive_rates;
        if (i > j + 1 || j > i + 1) chain->tridiagonal = false;
        exit_rate += a;
      }
    }
    if (exit_rate > DBL_MAX) return CRPX_ERROR_OVERFLOW;
    double diagonal = rate_matrix[i * n + i];
    if (fabsl (exit_rate + diagonal) > 1e-12L * exit_rate - 1e-12L * diagonal) return CRPX_ERROR_INVALID_ARGUMENT;
    chain->rate_matrix[i * n + i] = -(double)exit_rate;
    if (exit_rate > chain->max_exit_rate) chain->max_exit_rate = (double)exit_rate;
  }
  if (!chain->max_exit_rate) return CRPX_OK;
  size_t entries = n * n;
  if (chain->positive_rates + n <= entries / 2) {
    entries = chain->positive_rates + n;
    chain->start = malloc ((n + 1) * sizeof (size_t));
    chain->column = malloc (entries * sizeof (uint16_t));
    if (!chain->start || !chain->column) return CRPX_ERROR_ALLOCATION;
  }
  chain->step = malloc (entries * sizeof (double));
  if (!chain->step) return CRPX_ERROR_ALLOCATION;
  /* Store B by columns. Forward products then accumulate an entire output
     vector per input coordinate, enabling SIMD across the dense inner loop. */
  size_t k = 0;
  for (size_t i = 0; i < n; ++i) {
    if (chain->start) chain->start[i] = k;
    for (size_t j = 0; j < n; ++j) {
      double value = chain->rate_matrix[j * n + i];
      double b = i == j ? (chain->max_exit_rate + value) / chain->max_exit_rate : value / chain->max_exit_rate;
      if (!b && value > 0) return CRPX_ERROR_NUMERIC;
      if (chain->column) {
        if (!b) continue;
        chain->column[k] = (uint16_t)j;
      }
      chain->step[k++] = b;
    }
  }
  if (chain->start) chain->start[n] = k;
  return CRPX_OK;
}

crpx_status
crpx_markov_new (size_t states, const double *rate_matrix, crpx_markov **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!rate_matrix || !states) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (states > CRPX_CTMC_MAX_STATES) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  crpx_markov *chain = calloc (1, sizeof (*chain));
  if (!chain) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  chain->n = states;
  crpx_status status = prepare_embedded_chain (chain, rate_matrix);
  if (status != CRPX_OK) crpx_markov_free (chain);
  else *out = chain;
  return CRPX_REPORT_STATUS (status);
}

/* Write Qx as a sum of rates times state differences. Constant vectors then
   have exactly zero derivative even when a diagonal rounded at construction. */
crpx_status
crpx_markov_apply_rate_matrix (const crpx_markov *chain, const double *in, double *out)
{
  if (!chain || !in || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = chain->n;
  long double sums[CRPX_CTMC_MAX_STATES] = {0};
  for (size_t j = 0; j < n; ++j)
    if (!isfinite (in[j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!chain->max_exit_rate) {
    memset (out, 0, n * sizeof (*out));
    return CRPX_OK;
  }
  for (size_t j = 0; j < n; ++j) {
    size_t first = chain->start ? chain->start[j] : 0;
    size_t end = chain->start ? chain->start[j + 1] : n;
    for (size_t k = first; k < end; ++k) {
      size_t i = chain->column ? chain->column[k] : k;
      double rate = chain->rate_matrix[i * n + j];
      if (rate > 0) sums[i] += rate * ((long double)in[j] - in[i]);
    }
  }
  for (size_t i = 0; i < n; ++i)
    if (!isfinite (sums[i]) || fabsl (sums[i]) > DBL_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < n; ++i) out[i] = (double)sums[i];
  return CRPX_OK;
}

/* A matrix right-hand side uses contiguous row updates. For a vector avoid
   striding or clearing an entire matrix. */
static void
apply_embedded_chain (const crpx_markov *chain, const double *x, double *y, bool transpose)
{
  size_t n = chain->n;
  if (!transpose) memset (y, 0, n * sizeof (double));
  for (size_t i = 0; i < n; ++i) {
    size_t first = chain->start ? chain->start[i] : i * n;
    size_t end = chain->start ? chain->start[i + 1] : first + n;
    if (!transpose) {
      if (!x[i]) continue;
      for (size_t k = first; k < end; ++k) y[chain->column ? chain->column[k] : k - first] += chain->step[k] * x[i];
    } else {
      double v = 0;
      for (size_t k = first; k < end; ++k) v += chain->step[k] * x[chain->column ? chain->column[k] : k - first];
      y[i] = v;
    }
  }
}

static void
multiply_matrices (size_t n, const double *a, const double *b, double *out, const size_t *start, const uint16_t *column)
{
  memset (out, 0, n * n * sizeof (double));
  for (size_t i = 0; i < n; ++i) {
    size_t first = start ? start[i] : i * n, end = start ? start[i + 1] : first + n;
    double *row = out + i * n;
    for (size_t k = first; k < end; ++k) {
      if (!a[k]) continue;
      const double *source = b + n * (column ? column[k] : k - first);
      for (size_t j = 0; j < n; ++j) row[j] += a[k] * source[j];
    }
  }
}

static void
identity (size_t n, double *a)
{
  memset (a, 0, n * n * sizeof (double));
  for (size_t i = 0; i < n; ++i) a[i * n + i] = 1;
}

/* A fixed duration gives Poisson weights (z=0). Mixing over a gamma duration
   gives negative-binomial weights, with mean and scale z expressed in jumps.
   The exponential case (z=mean) gives geometric weights. Writing the general
   recurrence using mean=shape*z also handles z rounding to zero at large shape.
   After term j the remaining Poisson weights are bounded by a geometric
   progression starting at w_(j+1). The opt-in approximation returns partial
   sums directly, keeping the omitted probability visible to the caller.
   The normal path also requires negligible *relative* increments for every
   component. Stopping on mass alone can erase a rare, many-step transition. */
static crpx_status
weighted_series (const crpx_markov *chain, double mean, double z, bool matrix, bool transpose, double *power,
                 double *next, double *out, double tolerance, double *tail)
{
  size_t n = chain->n, length = matrix ? n * n : n;
  bool geometric = z > 0 && z == mean;
  double weight = geometric ? 1 / (1 + mean) : exp (-mean * (z ? log1p (z) / z : 1));
  double ratio = mean / (1 + mean);
  for (size_t i = 0; i < length; ++i) out[i] = weight * power[i];
  /* Poisson mean <= 64. With gamma mean and scale <= 1, successive
     ratios are <= 1/2 after the first jump. Both tails underflow by term 1,100. */
  for (unsigned j = 1; j <= 1100; ++j) {
    if (!z) weight *= mean / j;
    else if (geometric) weight *= ratio;
    else weight *= (mean + (j - 1) * z) / (j * (1 + z));
    if (tail && j + 1 > mean) {
      double bound = weight / (1 - mean / (j + 1));
      if (bound <= tolerance) {
        *tail = bound;
        return CRPX_OK;
      }
    }
    if (weight == 0) return CRPX_OK;
    if (matrix) multiply_matrices (n, chain->step, power, next, chain->start, chain->column);
    else apply_embedded_chain (chain, power, next, transpose);
    double *swap = power;
    power = next;
    next = swap;
    bool small = j > mean && weight < DBL_EPSILON && !tail;
    for (size_t i = 0; i < length; ++i) {
      double term = weight * power[i];
      if (small && fabs (term) > DBL_EPSILON * fabs (out[i])) small = false;
      out[i] += term;
    }
    if (small) return CRPX_OK;
  }
  return CRPX_ERROR_CONVERGENCE;
}

static crpx_status
normalise (size_t n, double *matrix)
{
  for (size_t i = 0; i < n; ++i) {
    double *row = matrix + i * n;
    long double sum = 0;
    for (size_t j = 0; j < n; ++j) sum += row[j];
    if (!(sum > 0) || !isfinite (sum)) return CRPX_ERROR_NUMERIC;
    double scale = (double)(1 / sum);
    for (size_t j = 0; j < n; ++j) row[j] *= scale;
  }
  return CRPX_OK;
}

/* The power series acts on B^T. Return probabilities in parent-by-child order. */
static crpx_status
restore_rows (size_t n, double *out)
{
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < i; ++j) {
      double tmp = out[i * n + j];
      out[i * n + j] = out[j * n + i];
      out[j * n + i] = tmp;
    }
  return normalise (n, out);
}

/* Squaring doubles a fixed duration or adds two gamma shapes at a common scale.
   Normalising at each step prevents exponential amplification of row-sum drift. */
static crpx_status
square_transition (size_t n, unsigned squares, double *out, double *work)
{
  for (unsigned i = 0; i < squares; ++i) {
    multiply_matrices (n, out, out, work, NULL, NULL);
    crpx_status status = normalise (n, work);
    if (status) return status;
    memcpy (out, work, n * n * sizeof (double));
  }
  return CRPX_OK;
}

static crpx_status
fixed_time_transition (const crpx_markov *chain, double mean, double *out)
{
  unsigned squares = 0;
  while (mean > 1) {
    mean *= 0.5;
    ++squares;
  }
  size_t n = chain->n;
  double *work = malloc (2 * n * n * sizeof (double));
  if (!work) return CRPX_ERROR_ALLOCATION;
  identity (n, work);
  crpx_status status = weighted_series (chain, mean, 0, true, false, work, work + n * n, out, 0, NULL);
  if (!status) status = restore_rows (n, out);
  if (!status) status = square_transition (n, squares, out, work);
  free (work);
  return status;
}

/* Integrating exp(sQ) against an exponential density gives (I-tQ)^-1.
   State elimination recomputes the pivot from the remaining exit rates plus
   the row sum of the right-hand side (the probability of absorption before
   the next jump). This avoids subtracting nearly equal numbers for long times.
   The off-diagonal array stores positive coefficients throughout. */
static crpx_status
resolvent (const crpx_markov *chain, double t, double *out)
{
  size_t n = chain->n;
  double *a = malloc (n * n * sizeof (double));
  if (!a) return CRPX_ERROR_ALLOCATION;
  memset (out, 0, n * n * sizeof (double));
  for (size_t i = 0; i < n; ++i) {
    double scale = 1 / (1 - t * chain->rate_matrix[i * n + i]);
    out[i * n + i] = scale;
    for (size_t j = 0; j < n; ++j) a[i * n + j] = i == j ? 0 : (t * chain->rate_matrix[i * n + j]) * scale;
  }
  for (size_t k = 0; k < n; ++k) {
    double *row = a + k * n, *rhs = out + k * n;
    long double pivot = 0;
    for (size_t j = 0; j <= k; ++j) pivot += rhs[j];
    for (size_t j = k + 1; j < n; ++j) pivot += row[j];
    if (!(pivot > 0) || !isfinite (pivot)) {
      free (a);
      return CRPX_ERROR_NUMERIC;
    }
    for (size_t j = k + 1; j < n; ++j) row[j] /= (double)pivot;
    for (size_t j = 0; j <= k; ++j) rhs[j] /= (double)pivot;
    for (size_t i = k + 1; i < n; ++i) {
      double factor = a[i * n + k];
      if (factor == 0) continue;
      /* A diagonal contribution would be a self-loop. The next pivot already accounts for it. */
      for (size_t j = k + 1; j < n; ++j) a[i * n + j] += factor * row[j];
      for (size_t j = 0; j <= k; ++j) out[i * n + j] += factor * rhs[j];
    }
  }
  for (size_t i = n; i-- > 0;) {
    for (size_t k = i + 1; k < n; ++k) {
      double factor = a[i * n + k];
      if (!factor) continue;
      for (size_t j = 0; j < n; ++j) out[i * n + j] += factor * out[k * n + j];
    }
  }
  free (a);
  return normalise (n, out);
}

/* For nearest-neighbour jumps, elimination reduces to two convex recurrences.
   y[i] combines x[i] and y[i-1]. The final value combines y[i] and out[i+1].
   Transposing the sweeps reverses their order and their direction. */
static void
tridiagonal (const crpx_markov *chain, double t, bool transpose, double *v)
{
  size_t n = chain->n;
  double local[CRPX_CTMC_MAX_STATES], left[CRPX_CTMC_MAX_STATES];
  double stay[CRPX_CTMC_MAX_STATES], right[CRPX_CTMC_MAX_STATES];
  for (size_t i = 0; i < n; ++i) {
    const double *row = chain->rate_matrix + i * n;
    double down = i ? (t * row[i - 1]) * stay[i - 1] : 0;
    double up = i + 1 < n ? t * row[i + 1] : 0;
    local[i] = 1 / (1 + down);
    left[i] = down / (1 + down);
    /* Scale before adding so two large rates cannot overflow their sum. */
    double scale = fmax (1 + down, up);
    double a = (1 + down) / scale, b = up / scale;
    stay[i] = a / (a + b);
    right[i] = b / (a + b);
  }
  if (transpose) {
    for (size_t i = 0; i + 1 < n; ++i) {
      v[i + 1] += right[i] * v[i];
      v[i] *= stay[i];
    }
    for (size_t i = n - 1; i > 0; --i) {
      v[i - 1] += left[i] * v[i];
      v[i] *= local[i];
    }
  } else {
    for (size_t i = 1; i < n; ++i) v[i] = local[i] * v[i] + left[i] * v[i - 1];
    for (size_t i = n - 1; i-- > 0;) v[i] = stay[i] * v[i] + right[i] * v[i + 1];
  }
}

crpx_status
crpx_markov_compute_transition_matrix (const crpx_markov *chain, double t, bool exponential, double *out,
                                       size_t capacity)
{
  if (!chain || !out || t < 0 || !isfinite (t)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = chain->n;
  if (capacity < n * n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  double mean = chain->max_exit_rate * t;
  if (!isfinite (mean)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!mean) {
    identity (n, out);
    return CRPX_OK;
  }
  if (!exponential) return CRPX_REPORT_STATUS (fixed_time_transition (chain, mean, out));
  if (!chain->tridiagonal) return CRPX_REPORT_STATUS (resolvent (chain, t, out));
  identity (n, out);
  for (size_t i = 0; i < n; ++i) tridiagonal (chain, t, true, out + i * n);
  return CRPX_REPORT_STATUS (normalise (n, out));
}

/* An integer shape is a sum of exponential durations. Repeated squaring uses
   the existing resolvent and avoids long series for widely dispersed times. */
static crpx_status
gamma_integer (const crpx_markov *chain, double scale, uint32_t shape, double *out)
{
  size_t n = chain->n, bytes = n * n * sizeof (double);
  crpx_status status = crpx_markov_compute_transition_matrix (chain, scale, true, out, n * n);
  if (status || shape == 1) return status;
  double *work = malloc (2 * bytes);
  if (!work) return CRPX_ERROR_ALLOCATION;
  double *base = work + n * n;
  memcpy (base, out, bytes);
  uint32_t bit = 1;
  while (bit <= shape / 2) bit *= 2;
  for (bit /= 2; bit && status == CRPX_OK; bit /= 2) {
    multiply_matrices (n, out, out, work, NULL, NULL);
    if (shape & bit) multiply_matrices (n, work, base, out, NULL, NULL);
    else memcpy (out, work, bytes);
    status = normalise (n, out);
  }
  free (work);
  return status;
}

crpx_status
crpx_markov_compute_transition_matrix_gamma (const crpx_markov *chain, double mean, double shape, double *out,
                                             size_t capacity)
{
  if (!chain || !out || !isfinite (mean) || mean < 0 || !isfinite (shape) || shape <= 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = chain->n;
  if (capacity < n * n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  double u = chain->max_exit_rate * mean;
  if (!isfinite (u)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!u) {
    identity (n, out);
    return CRPX_OK;
  }
  double z = u / shape;
  if (!isfinite (z)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (shape == 1 || (shape <= UINT32_MAX && shape == floor (shape) && z >= DBL_MIN && mean / shape >= DBL_MIN))
    return CRPX_REPORT_STATUS (gamma_integer (chain, mean / shape, (uint32_t)shape, out));

  /* Halving the scale controls the decay of the count weights. Halving the
     shape controls the initial mean count at this reduced scale. */
  unsigned doublings = 0, squares = 0;
  double scale = 0;
  if (z > 1) {
    scale = mean / shape;
    if (!isfinite (scale)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    while (z > 1) {
      z *= .5;
      scale *= .5;
      u *= .5;
      ++doublings;
    }
  }
  while (u > 1 || (doublings && shape > 1)) {
    shape *= .5;
    u *= .5;
    ++squares;
  }
  size_t bytes = n * n * sizeof (double);
  double *work = malloc ((doublings ? 3 : 2) * bytes);
  if (!work) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  double *next = work + n * n;
  identity (n, work);
  crpx_status status = weighted_series (chain, u, z, true, false, work, next, out, 0, NULL);
  if (!status) status = restore_rows (n, out);

  /* For R(s)=(I-sQ)^-1 the commuting factors satisfy
     R(2s)^a=(2I-R(s))^-a R(s)^a. The correction is a negative-binomial
     series with z=1, stochastic step R(s) and initial power R(s)^a. */
  for (unsigned i = 0; i < doublings && status == CRPX_OK; ++i) {
    double *step = next + n * n;
    status = crpx_markov_compute_transition_matrix (chain, scale, true, step, n * n);
    if (status) break;
    memcpy (work, out, bytes);
    crpx_markov correction = {.n = n, .step = step};
    status = weighted_series (&correction, shape, 1, true, false, work, next, out, 0, NULL);
    if (!status) status = normalise (n, out);
    scale *= 2;
  }
  if (!status) status = square_transition (n, squares, out, work);
  free (work);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
apply_matrix (const crpx_markov *chain, double t, bool exponential, bool transpose, const double *in, double *out)
{
  size_t n = chain->n;
  double *matrix = malloc (n * n * sizeof (double));
  if (!matrix) return CRPX_ERROR_ALLOCATION;
  crpx_status status =
      exponential ? resolvent (chain, t, matrix) : fixed_time_transition (chain, chain->max_exit_rate * t, matrix);
  if (status == CRPX_OK)
    for (size_t i = 0; i < n; ++i) {
      double sum = 0;
      for (size_t j = 0; j < n; ++j) sum += in[j] * matrix[transpose ? j * n + i : i * n + j];
      out[i] = sum;
    }
  free (matrix);
  return status;
}

static crpx_status
apply_transition_series (const crpx_markov *chain, double t, bool exponential, bool transpose, const double *in,
                         double *out, double tolerance, double *tail)
{
  if (!chain || !in || !out || t < 0 || !isfinite (t)) return CRPX_ERROR_INVALID_ARGUMENT;
  size_t n = chain->n;
  double mean = t * chain->max_exit_rate;
  if (!isfinite (mean)) return CRPX_ERROR_OVERFLOW;
  if (tail && mean > 64) return CRPX_ERROR_OUT_OF_RANGE;
  double power[CRPX_CTMC_MAX_STATES], next[CRPX_CTMC_MAX_STATES], result[CRPX_CTMC_MAX_STATES];
  double scale = 0;
  for (size_t i = 0; i < n; ++i) {
    if (!isfinite (in[i])) return CRPX_ERROR_INVALID_ARGUMENT;
    scale = fmax (scale, fabs (in[i]));
  }
  if (!mean || !scale) {
    memmove (out, in, n * sizeof (double));
    if (tail) *tail = 0;
    return CRPX_OK;
  }
  /* Ordinary probability vectors need no scaling. Leave room for the sum
     over all origins when computing a transposed product. */
  if (scale <= DBL_MAX / (2 * n) && scale >= DBL_MIN) scale = 1;
  for (size_t i = 0; i < n; ++i) result[i] = in[i] / scale;
  crpx_status status = CRPX_OK;
  if (exponential && chain->tridiagonal) tridiagonal (chain, t, transpose, result);
  /* For short random intervals the geometric series avoids dense
     inversion. Larger means require many terms, favouring elimination. */
  else if ((exponential && (mean > 1 || n < 32)) || mean > 64 * 32) {
    status = apply_matrix (chain, t, exponential, transpose, result, power);
    if (status == CRPX_OK) memcpy (result, power, n * sizeof (double));
  } else {
    /* Repeated short steps use the semigroup property and avoid matrix
       storage. For extreme times use the logarithmic squaring path. */
    unsigned steps = (unsigned)ceil (mean / 64);
    if (!steps) steps = 1;
    for (unsigned step = 0; step < steps && status == CRPX_OK; ++step) {
      memcpy (power, result, n * sizeof (double));
      status = weighted_series (chain, mean / steps, exponential ? mean : 0, false, transpose, power, next, result,
                                tolerance, tail);
    }
  }
  if (status != CRPX_OK) return status;
  for (size_t i = 0; i < n; ++i) {
    result[i] *= scale;
    if (!isfinite (result[i])) return CRPX_ERROR_OVERFLOW;
  }
  memcpy (out, result, n * sizeof (double));
  return CRPX_OK;
}

crpx_status
crpx_markov_apply_transition (const crpx_markov *chain, double t, bool exponential, bool transpose, const double *in,
                              double *out)
{ return CRPX_REPORT_STATUS (apply_transition_series (chain, t, exponential, transpose, in, out, 0, NULL)); }

crpx_status
crpx_markov_apply_transition_truncated (const crpx_markov *chain, double t, bool transpose, const double *in,
                                        double tolerance, double *out, double *tail_bound)
{
  if (!tail_bound || !(tolerance >= DBL_EPSILON && tolerance < 1))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (apply_transition_series (chain, t, false, transpose, in, out, tolerance, tail_bound));
}

/* Logarithms preserve possible transitions whose probabilities underflow.
   Keep this slower path separate from the vectorisable arithmetic products. */
static double
log_add (double a, double b)
{
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  return a > b ? a + log1p (exp (b - a)) : b + log1p (exp (a - b));
}

static void
apply_embedded_chain_log (const crpx_markov *chain, bool transpose, const double *x, double *y)
{
  size_t n = chain->n;
  for (size_t i = 0; i < n; ++i) y[i] = -INFINITY;
  for (size_t j = 0; j < n; ++j) {
    size_t first = chain->start ? chain->start[j] : j * n, end = chain->start ? chain->start[j + 1] : first + n;
    if (!transpose && x[j] == -INFINITY) continue;
    for (size_t k = first; k < end; ++k) {
      size_t i = chain->column ? chain->column[k] : k - first;
      size_t from = transpose ? i : j, to = transpose ? j : i;
      if (chain->step[k] && x[from] != -INFINITY) y[to] = log_add (y[to], x[from] + log (chain->step[k]));
    }
  }
}

/* For h>mean bound sum_{i>=h} mean^i/i! by its first term times a
   geometric series. Use the same bound for ordinary Poisson weights. */
static double
log_tail (double first, size_t h, double mean)
{ return h > mean ? first - log1p (-mean / (h + 1)) : INFINITY; }

static crpx_status
log_series (const crpx_markov *chain, double mean, double log_mean, bool transpose, double *v)
{
  size_t n = chain->n;
  double a[CRPX_CTMC_MAX_STATES], b[CRPX_CTMC_MAX_STATES], *power = a, *next = b;
  double max_input = -INFINITY, minimum = INFINITY;
  double weight = -mean, excess = 0, threshold = log (DBL_EPSILON);
  bool saturated = true;
  for (size_t i = 0; i < n; ++i) {
    power[i] = v[i];
    if (v[i] == -INFINITY) saturated = false;
    else {
      if (v[i] > max_input) max_input = v[i];
      v[i] -= mean;
      if (v[i] < minimum) minimum = v[i];
    }
  }
  if (max_input == -INFINITY) return CRPX_OK;
  /* The infinity norm contracts forward. For a transpose the one-norm
     contracts, so n times the maximum also bounds every component. */
  if (transpose) max_input += log ((double)n);
  for (size_t j = 1; j <= n + 256; ++j) {
    weight += log_mean - log ((double)j);
    if (saturated && log_tail (weight, j, mean) < threshold + (minimum - max_input)) return CRPX_OK;

    /* A second relative bound applies even for arbitrarily rare events.
       Erasing cycles leaves a simple path of length l <= n-1. A walk of
       length k can retain those l jumps in at most binom(k,l) ways. Each
       intervening return probability is <= 1. In Poisson weights the ratio
       to the simple path is therefore at most mean^(k-l)/(k-l)!.
       The tail starting at j relative to the partial sum is bounded by
       the exponential tail starting at j-(n-1), below epsilon by h=256. */
    if (j >= n) {
      size_t h = j - n + 1;
      excess += log_mean - log ((double)h);
      if (log_tail (excess, h, mean) < threshold) return CRPX_OK;
    }
    apply_embedded_chain_log (chain, transpose, power, next);
    double *swap = power;
    power = next;
    next = swap;
    /* Once a step discovers no new reachable state the support is final. */
    saturated = true;
    minimum = INFINITY;
    for (size_t i = 0; i < n; ++i) {
      if (v[i] == -INFINITY && power[i] != -INFINITY) saturated = false;
      v[i] = log_add (v[i], weight + power[i]);
      if (v[i] != -INFINITY && v[i] < minimum) minimum = v[i];
    }
  }
  return CRPX_ERROR_CONVERGENCE;
}

crpx_status
crpx_markov_apply_transition_log (const crpx_markov *chain, double t, bool transpose, const double *in, double *out)
{
  if (!chain || !in || !out || t < 0 || !isfinite (t)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double mean = t * chain->max_exit_rate;
  if (!isfinite (mean)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (mean > 64 * 32) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  double v[CRPX_CTMC_MAX_STATES], largest = -INFINITY, smallest = INFINITY;
  for (size_t i = 0; i < chain->n; ++i) {
    if (in[i] != -INFINITY && !isfinite (in[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (in[i] > largest) largest = in[i];
    if (in[i] != -INFINITY && in[i] < smallest) smallest = in[i];
    v[i] = in[i];
  }
  if (t && chain->max_exit_rate && largest != -INFINITY) {
    /* Subtract the common offset of large log likelihoods. Choosing the
       finite endpoint closest to zero keeps every magnitude bounded. */
    double shift = largest < -64 ? largest : (smallest > 64 ? smallest : 0);
    if (shift)
      for (size_t i = 0; i < chain->n; ++i) v[i] -= shift;
    unsigned steps = mean > 64 ? (unsigned)ceil (mean / 64) : 1;
    mean /= steps;
    /* t*rate itself may underflow although its logarithm is finite. */
    double log_mean = mean < DBL_MIN ? log (t) + log (chain->max_exit_rate) : log (mean);
    for (unsigned i = 0; i < steps; ++i) {
      crpx_status status = log_series (chain, mean, log_mean, transpose, v);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    }
    if (shift)
      for (size_t i = 0; i < chain->n; ++i) v[i] += shift;
  }
  memcpy (out, v, chain->n * sizeof (*out));
  return CRPX_OK;
}

/* Conditional counts identify P at their observation lag. The paths between
   endpoints may contain any number of jump_counts, including returns to the initial state. */
crpx_status
crpx_markov_fit_probabilities_from_pair_counts (size_t states, const double *pair_counts, double pseudocount,
                                                double *probabilities)
{
  if (!pair_counts || !probabilities || !states || states > CRPX_CTMC_MAX_STATES || !isfinite (pseudocount) ||
      pseudocount < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < states; ++i) {
    double row_total = 0;
    for (size_t j = 0; j < states; ++j) {
      double count = pair_counts[i * states + j];
      if (!isfinite (count) || count < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      row_total += count + pseudocount;
    }
    if (!isfinite (row_total)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    if (row_total == 0) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "An empty row has no ML transition estimate. Supply counts or a positive pseudocount.");
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    }
    for (size_t j = 0; j < states; ++j)
      probabilities[i * states + j] = (pair_counts[i * states + j] + pseudocount) / row_total;
  }
  return CRPX_OK;
}

/* For a complete path, the estimate for i -> j is jumps / time at risk in i.
   Fit both directions together only when the stationary distribution is fixed. */
crpx_status
crpx_markov_fit_rates_from_jump_counts_and_times (size_t states, const double *jump_counts, const double *dwell_times,
                                                  const double *stationary_weights, double *rate_matrix)
{
  if (!jump_counts || !dwell_times || !rate_matrix || !states || states > CRPX_CTMC_MAX_STATES)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < states; ++i) {
    if (!(dwell_times[i] > 0) || !isfinite (dwell_times[i]) ||
        (stationary_weights && (!(stationary_weights[i] > 0) || !isfinite (stationary_weights[i]))) ||
        jump_counts[i * states + i] != 0) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Supply positive dwell times and weights and a jump count matrix with zero diagonal.");
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    }
    for (size_t j = 0; j < states; ++j)
      if (!isfinite (jump_counts[i * states + j]) || jump_counts[i * states + j] < 0)
        return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  for (size_t i = 0; i < states; ++i) {
    double exit_rate = 0;
    for (size_t j = 0; j < states; ++j) {
      if (j == i) continue;
      long double changes = jump_counts[i * states + j], exposure = dwell_times[i];
      if (stationary_weights) {
        /* A shared exchangeability pools jumps and their weighted exposures in
           both directions. The arbitrary overall scale of the weights cancels. */
        changes += jump_counts[j * states + i];
        exposure += (long double)dwell_times[j] * stationary_weights[i] / stationary_weights[j];
      }
      double rate = (double)(changes / exposure);
      if (!isfinite (rate) || (changes > 0 && rate == 0)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      rate_matrix[i * states + j] = rate;
      exit_rate += rate;
    }
    if (!isfinite (exit_rate)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    rate_matrix[i * states + i] = -exit_rate;
  }
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_transition_estimate (size_t states, const double *pair_counts, double pseudocount, double *probabilities)
{ return crpx_markov_fit_probabilities_from_pair_counts (states, pair_counts, pseudocount, probabilities); }

crpx_status
crpx_ctmc_estimate_generator (size_t states, const double *jump_counts, const double *dwell_times,
                              const double *stationary_weights, double *rate_matrix)
{
  return crpx_markov_fit_rates_from_jump_counts_and_times (states, jump_counts, dwell_times, stationary_weights,
                                                           rate_matrix);
}

crpx_status
crpx_ctmc_new (size_t states, const double *rate_matrix, crpx_ctmc **out)
{ return crpx_markov_new (states, rate_matrix, out); }

void
crpx_ctmc_free (crpx_ctmc *model)
{ crpx_markov_free (model); }

size_t
crpx_ctmc_states (const crpx_ctmc *model)
{ return crpx_markov_state_count (model); }

size_t
crpx_ctmc_nonzeros (const crpx_ctmc *model)
{ return crpx_markov_positive_rate_count (model); }

const double *
crpx_ctmc_generator (const crpx_ctmc *model)
{ return crpx_markov_get_rate_matrix (model); }

crpx_status
crpx_ctmc_generator_apply (const crpx_ctmc *model, const double *in, double *out)
{ return crpx_markov_apply_rate_matrix (model, in, out); }

crpx_status
crpx_ctmc_transition (const crpx_ctmc *model, double parameter, bool exponential, double *out, size_t capacity)
{ return crpx_markov_compute_transition_matrix (model, parameter, exponential, out, capacity); }

crpx_status
crpx_ctmc_transition_gamma (const crpx_ctmc *model, double mean, double shape, double *out, size_t capacity)
{ return crpx_markov_compute_transition_matrix_gamma (model, mean, shape, out, capacity); }

crpx_status
crpx_ctmc_apply (const crpx_ctmc *model, double parameter, bool exponential, bool transpose, const double *in,
                 double *out)
{ return crpx_markov_apply_transition (model, parameter, exponential, transpose, in, out); }

crpx_status
crpx_ctmc_apply_log (const crpx_ctmc *model, double parameter, bool transpose, const double *log_input, double *log_out)
{ return crpx_markov_apply_transition_log (model, parameter, transpose, log_input, log_out); }

crpx_status
crpx_ctmc_apply_truncated (const crpx_ctmc *model, double parameter, bool transpose, const double *in, double tolerance,
                           double *out, double *tail_bound)
{ return crpx_markov_apply_transition_truncated (model, parameter, transpose, in, tolerance, out, tail_bound); }
