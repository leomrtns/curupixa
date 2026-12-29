/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file transforms.c
    \brief Portable transforms on doubles. See docs/transforms.md for normalisation and derivations. */
#include "transforms.h"
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* One block holds the data followed by the roots of unity. The optional second
   block holds either Bluestein's factors or the accumulated cross-spectrum. */
struct crpx_transform_workspace {
  crpx_complex *data, *extra;
  size_t capacity, extra_capacity, width, chirp_n;
};

static crpx_status
failure (crpx_status status, const char *function, const char *reason)
{
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, function, reason);
  return crpx_status_report (status, __FILE__, __LINE__, function);
}

crpx_status
crpx_transform_workspace_new (crpx_transform_workspace **out)
{
  if (!out) return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply storage for a workspace pointer.");
  *out = calloc (1, sizeof (**out));
  return *out ? CRPX_OK : failure (CRPX_ERROR_ALLOCATION, __func__, "Cannot allocate a transform workspace.");
}

static void
release (crpx_transform_workspace *w)
{
  free (w->data);
  free (w->extra);
}

void
crpx_transform_workspace_free (crpx_transform_workspace *w)
{
  if (w) release (w);
  free (w);
}

static inline crpx_complex
multiply (crpx_complex a, crpx_complex b)
{ return (crpx_complex){a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }

static inline crpx_complex
phase (double angle)
{ return (crpx_complex){cos (angle), sin (angle)}; }

/* Iterative Cooley-Tukey FFT. Permute into bit-reversed order, then
   combine adjacent transforms of length half in place. */
static void
fft_radix2 (crpx_complex *x, size_t n, const crpx_complex *roots, size_t period, bool inverse)
{
  for (size_t i = 1, j = 0; i < n; i++) {
    size_t bit = n / 2;
    while (j & bit) {
      j ^= bit;
      bit /= 2;
    }
    j ^= bit;
    if (i < j) {
      crpx_complex swap = x[i];
      x[i] = x[j];
      x[j] = swap;
    }
  }
  for (size_t half = 1; half < n; half *= 2) {
    size_t stride = period / (2 * half);
    for (size_t offset = 0; offset < n; offset += 2 * half) {
      for (size_t k = 0; k < half; k++) {
        crpx_complex r = roots[k * stride];
        if (inverse) r.im = -r.im;
        crpx_complex a = x[offset + k], b = multiply (x[offset + half + k], r);
        x[offset + k] = (crpx_complex){a.re + b.re, a.im + b.im};
        x[offset + half + k] = (crpx_complex){a.re - b.re, a.im - b.im};
      }
    }
  }
  if (inverse) {
    double scale = 1.0 / n;
    for (size_t i = 0; i < n; i++) {
      x[i].re *= scale;
      x[i].im *= scale;
    }
  }
}

/* Check the combined size before forming 2*length-1 or rounding up.
   For a pair operation length is already n+m-1. */
static crpx_status
prepare (crpx_transform_workspace *w, size_t length, bool pair)
{
  const size_t limit = SIZE_MAX / sizeof (crpx_complex);
  if (length > limit) return CRPX_ERROR_OVERFLOW;
  bool bluestein = !pair && (length & (length - 1));
  size_t target = bluestein ? 2 * length - 1 : length;
  size_t width = 1;
  while (width < target) width *= 2;
  size_t need = width + width / 2;
  size_t extra = bluestein ? width + length : pair ? width / 2 + 1 : 0;
  if (need > limit || extra > limit) return CRPX_ERROR_OVERFLOW;
  if (need > w->capacity) {
    crpx_complex *data = realloc (w->data, need * sizeof (*data));
    if (!data) return CRPX_ERROR_ALLOCATION;
    w->data = data;
    w->capacity = need;
  }
  if (extra > w->extra_capacity) {
    crpx_complex *buffer = realloc (w->extra, extra * sizeof (*buffer));
    if (!buffer) return CRPX_ERROR_ALLOCATION;
    w->extra = buffer;
    w->extra_capacity = extra;
  }
  crpx_complex *roots = w->data + width;
  if (width != w->width) {
    double step = -2 * acos (-1.0) / width;
    for (size_t k = 0; k < width / 2; k++) roots[k] = phase (step * k);
    w->width = width;
  }
  if (pair) w->chirp_n = 0;
  if (bluestein && w->chirp_n != length) {
    /* exp(-2 pi i j k/n) factors into chirps of j, k and j-k. Mirror
       the last chirp into negative lags and transform its kernel once.
       Reduce k^2 modulo 2n recursively to keep the angle accurate. */
    crpx_complex *kernel = w->extra, *chirp = kernel + width;
    double step = -acos (-1.0) / length;
    memset (kernel, 0, width * sizeof (*kernel));
    for (size_t k = 0, square = 0; k < length; k++) {
      chirp[k] = phase (step * square);
      kernel[k] = (crpx_complex){chirp[k].re, -chirp[k].im};
      if (k) kernel[width - k] = kernel[k];
      square = (square + 2 * k + 1) % (2 * length);
    }
    fft_radix2 (kernel, width, roots, width, false);
    w->chirp_n = length;
  }
  return CRPX_OK;
}

static void
fourier (crpx_transform_workspace *w, size_t n, bool inverse)
{
  size_t width = w->width;
  crpx_complex *x = w->data, *roots = x + width;
  if (width == n) {
    fft_radix2 (x, n, roots, n, inverse);
    return;
  }
  /* For arbitrary lengths use Bluestein's convolution. Conjugation
     implements the inverse with the same stored factors as the forward. */
  const crpx_complex *kernel = w->extra, *chirp = kernel + width;
  for (size_t i = 0; i < n; i++) {
    if (inverse) x[i].im = -x[i].im;
    x[i] = multiply (x[i], chirp[i]);
  }
  memset (x + n, 0, (width - n) * sizeof (*x));
  fft_radix2 (x, width, roots, width, false);
  for (size_t i = 0; i < width; i++) x[i] = multiply (x[i], kernel[i]);
  fft_radix2 (x, width, roots, width, true);
  for (size_t i = 0; i < n; i++) {
    x[i] = multiply (x[i], chirp[i]);
    if (inverse) x[i] = (crpx_complex){x[i].re / n, -x[i].im / n};
  }
}

static bool
finite_values (const double *x, size_t n)
{
  for (size_t i = 0; i < n; i++)
    if (!isfinite (x[i])) return false;
  return true;
}

static bool
finite_complex (const crpx_complex *x, size_t n)
{
  for (size_t i = 0; i < n; i++)
    if (!isfinite (x[i].re) || !isfinite (x[i].im)) return false;
  return true;
}

/* A NULL workspace borrows a stack descriptor and releases only its scratch. */
static crpx_status
finish (crpx_transform_workspace *work, crpx_transform_workspace *local, crpx_status status, const char *function)
{
  if (!work) release (local);
  if (status == CRPX_OK) return status;
  const char *reason = status == CRPX_ERROR_ALLOCATION ? "Cannot allocate transform scratch."
                       : status == CRPX_ERROR_OVERFLOW ? "Transform dimensions exceed addressable storage."
                       : status == CRPX_ERROR_INVALID_ARGUMENT
                           ? "Transform inputs must be finite."
                           : "Transform produced non-finite values. Rescale the inputs.";
  return failure (status, function, reason);
}

crpx_status
crpx_fft (const crpx_complex *input, size_t n, bool inverse, crpx_transform_workspace *work, crpx_complex *output)
{
  if (!input || !n || !output)
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply two buffers and a positive length.");
  crpx_transform_workspace local = {0}, *w = work ? work : &local;
  crpx_status status = prepare (w, n, false);
  if (!status && !finite_complex (input, n)) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (!status) {
    memcpy (w->data, input, n * sizeof (*input));
    fourier (w, n, inverse);
    if (finite_complex (w->data, n)) memcpy (output, w->data, n * sizeof (*output));
    else status = CRPX_ERROR_NUMERIC;
  }
  return finish (work, &local, status, __func__);
}

/* A pair Z[k], Z[-k] separates the transforms of two real signals
   packed into one complex input. In a real FFT the signals are the even
   and odd samples. In a correlation they are the two inputs. */
static inline void
unpack_real_spectra (crpx_complex a, crpx_complex b, crpx_complex *x, crpx_complex *y)
{
  *x = (crpx_complex){.5 * a.re + .5 * b.re, .5 * a.im - .5 * b.im};
  *y = (crpx_complex){.5 * a.im + .5 * b.im, .5 * b.re - .5 * a.re};
}

crpx_status
crpx_fft_real (const double *input, size_t n, crpx_transform_workspace *work, crpx_complex *spectrum)
{
  if (!input || !n || !spectrum)
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply samples, positive length and spectrum output.");
  crpx_transform_workspace local = {0}, *w = work ? work : &local;
  crpx_status status = prepare (w, n, false);
  if (!status && !finite_values (input, n)) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (!status) {
    crpx_complex *z = w->data;
    if (w->width == n && n > 1) {
      /* A half-length FFT uses every second root of the original transform. */
      size_t half = n / 2;
      for (size_t i = 0; i < half; i++) z[i] = (crpx_complex){input[2 * i], input[2 * i + 1]};
      fft_radix2 (z, half, z + n, n, false);
      for (size_t k = 0; k < half; k++) {
        crpx_complex even, odd;
        unpack_real_spectra (z[k], z[k ? half - k : 0], &even, &odd);
        odd = multiply (odd, z[n + k]);
        spectrum[k] = (crpx_complex){even.re + odd.re, even.im + odd.im};
      }
      spectrum[half] = (crpx_complex){z[0].re - z[0].im, 0};
    } else {
      for (size_t i = 0; i < n; i++) z[i] = (crpx_complex){input[i], 0};
      fourier (w, n, false);
      memcpy (spectrum, z, (n / 2 + 1) * sizeof (*spectrum));
    }
    if (!finite_complex (spectrum, n / 2 + 1)) status = CRPX_ERROR_NUMERIC;
    spectrum[0].im = 0;
    if (!(n % 2)) spectrum[n / 2].im = 0;
  }
  return finish (work, &local, status, __func__);
}

crpx_status
crpx_fft_real_inverse (const crpx_complex *spectrum, size_t n, crpx_transform_workspace *work, double *output)
{
  if (!spectrum || !n || !output)
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply spectrum, original length and sample output.");
  crpx_transform_workspace local = {0}, *w = work ? work : &local;
  crpx_status status = prepare (w, n, false);
  if (!status && !finite_complex (spectrum, n / 2 + 1)) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (!status && (spectrum[0].im != 0 || (!(n % 2) && spectrum[n / 2].im != 0))) {
    if (!work) release (&local);
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "DC and any Nyquist bin must have zero imaginary part.");
  }
  if (!status) {
    crpx_complex *z = w->data;
    if (w->width == n && n > 1) {
      /* Reconstruct the packed spectrum. Unpacking X[k], X[n/2-k] gives
         the even transform and the odd transform times -i times root[k]. */
      size_t half = n / 2;
      for (size_t k = 0; k < half; k++) {
        crpx_complex even, rotated;
        unpack_real_spectra (spectrum[k], spectrum[half - k], &even, &rotated);
        rotated = multiply (rotated, (crpx_complex){z[n + k].re, -z[n + k].im});
        z[k] = (crpx_complex){even.re - rotated.re, even.im - rotated.im};
      }
      fft_radix2 (z, half, z + n, n, true);
      for (size_t j = 0; j < half; j++) {
        output[2 * j] = z[j].re;
        output[2 * j + 1] = z[j].im;
      }
    } else {
      /* Negative frequencies are conjugate copies of the positive ones. */
      memcpy (z, spectrum, (n / 2 + 1) * sizeof (*spectrum));
      for (size_t k = n / 2 + 1; k < n; k++) z[k] = (crpx_complex){spectrum[n - k].re, -spectrum[n - k].im};
      fourier (w, n, true);
      for (size_t i = 0; i < n; i++) output[i] = z[i].re;
    }
    if (!finite_values (output, n)) status = CRPX_ERROR_NUMERIC;
  }
  return finish (work, &local, status, __func__);
}

/* Pack two real channels into one complex FFT. If their scales differ, move
   powers of two between them so that recovering the smaller channel from the
   sum and difference of mirror bins keeps precision. Products stay unchanged. */
static void
accumulate_spectrum (crpx_transform_workspace *w, const double *x, size_t n, const double *y, size_t m, size_t stride,
                     bool correlate)
{
  double xmax = 0, ymax = 0;
  for (size_t i = 0; i < n; i++)
    if (fabs (x[i * stride]) > xmax) xmax = fabs (x[i * stride]);
  for (size_t i = 0; i < m; i++)
    if (fabs (y[i * stride]) > ymax) ymax = fabs (y[i * stride]);
  if (xmax == 0 || ymax == 0) return;
  int shift = (ilogb (xmax) - ilogb (ymax)) / 2;
  size_t width = w->width;
  crpx_complex *z = w->data;
  memset (z, 0, width * sizeof (*z));
  for (size_t i = 0; i < n; i++) z[i].re = shift ? scalbn (x[i * stride], -shift) : x[i * stride];
  for (size_t i = 0; i < m; i++) z[i].im = shift ? scalbn (y[i * stride], shift) : y[i * stride];
  fft_radix2 (z, width, z + width, width, false);
  for (size_t k = 0; k <= width / 2; k++) {
    crpx_complex u, v;
    unpack_real_spectra (z[k], z[k ? width - k : 0], &u, &v);
    if (correlate) u.im = -u.im;
    crpx_complex product = multiply (u, v);
    w->extra[k].re += product.re;
    w->extra[k].im += product.im;
  }
}

static crpx_status
linear_product (const double *x, size_t n, const double *y, size_t m, size_t d, bool correlate,
                crpx_transform_workspace *work, double *output, const char *function)
{
  if (!x || !y || !output || !n || !m || !d)
    return failure (CRPX_ERROR_INVALID_ARGUMENT, function,
                    "Supply two non-empty signals, a positive dimension and output.");
  if (n > SIZE_MAX / sizeof (double) / d || m > SIZE_MAX / sizeof (double) / d)
    return failure (CRPX_ERROR_OVERFLOW, function, "Signal dimensions exceed addressable storage.");
  crpx_transform_workspace local = {0}, *w = work ? work : &local;
  if (n + m - 1 > SIZE_MAX / sizeof (*output))
    return failure (CRPX_ERROR_OVERFLOW, function, "Output exceeds addressable storage.");
  /* Direct sums avoid padding and strided FFT input when one signal is short.
     Check the padded storage bound before inspecting a long signal. */
  size_t threshold = d == 1 ? 8 : 16;
  bool direct = n <= threshold || m <= threshold;
  crpx_status status = direct ? CRPX_OK : prepare (w, n + m - 1, true);
  if (status) return finish (work, &local, status, function);
  if (!finite_values (x, n * d) || !finite_values (y, m * d))
    return finish (work, &local, CRPX_ERROR_INVALID_ARGUMENT, function);
  if (direct) {
    memset (output, 0, (n + m - 1) * sizeof (*output));
    for (size_t i = 0; i < n; i++) {
      size_t start = correlate ? n - 1 - i : i;
      for (size_t j = 0; j < m; j++) {
        double dot = 0;
        for (size_t k = 0; k < d; k++) dot += x[i * d + k] * y[j * d + k];
        output[start + j] += dot;
      }
    }
    if (!finite_values (output, n + m - 1))
      return failure (CRPX_ERROR_NUMERIC, function, "Product overflow. Rescale the inputs.");
    return CRPX_OK;
  }
  size_t width = w->width;
  crpx_complex *z = w->data;
  memset (w->extra, 0, (width / 2 + 1) * sizeof (*w->extra));
  for (size_t j = 0; j < d; j++) accumulate_spectrum (w, x + j, n, y + j, m, d, correlate);
  /* Sum before inversion. Even for many features only one inverse FFT is needed. */
  memcpy (z, w->extra, (width / 2 + 1) * sizeof (*z));
  for (size_t k = width / 2 + 1; k < width; k++) z[k] = (crpx_complex){z[width - k].re, -z[width - k].im};
  fft_radix2 (z, width, z + width, width, true);
  if (!finite_complex (z, width)) status = CRPX_ERROR_NUMERIC;
  else {
    /* The negative lags wrap to the end of the zero-padded array. */
    size_t left = correlate ? n - 1 : 0;
    for (size_t i = 0; i < left; i++) output[i] = z[width - left + i].re;
    for (size_t i = left; i < n + m - 1; i++) output[i] = z[i - left].re;
  }
  return finish (work, &local, status, function);
}

crpx_status
crpx_convolve (const double *x, size_t n, const double *y, size_t m, crpx_transform_workspace *work, double *output)
{ return linear_product (x, n, y, m, 1, false, work, output, __func__); }

crpx_status
crpx_cross_correlate (const double *x, size_t n, const double *y, size_t m, size_t dimensions,
                      crpx_transform_workspace *work, double *output)
{ return linear_product (x, n, y, m, dimensions, true, work, output, __func__); }

/* Even indices first, followed by odd indices in reverse order. A length-n
   FFT of this permutation supplies the DCT-II after phase correction. */
static size_t
cosine_index (size_t j, size_t n)
{ return (j & 1) ? n - 1 - j / 2 : j / 2; }

crpx_status
crpx_dct (const double *input, size_t n, bool inverse, crpx_transform_workspace *work, double *output)
{
  if (!input || !n || !output)
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply two buffers and a positive length.");
  crpx_transform_workspace local = {0}, *w = work ? work : &local;
  crpx_status status = prepare (w, n, false);
  if (!status && !finite_values (input, n)) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (!status) {
    crpx_complex *z = w->data;
    double step = .5 * acos (-1.0) / n;
    double dc = sqrt (1.0 / n), scale = sqrt (2.0 / n);
    if (inverse) {
      /* The imaginary part of the rotated kth bin is minus the cosine
         coefficient at n-k, before normalisation. */
      z[0] = (crpx_complex){input[0] / dc, 0};
      for (size_t k = 1; k < n; k++)
        z[k] = multiply (phase (step * k), (crpx_complex){input[k] / scale, -input[n - k] / scale});
      fourier (w, n, true);
      for (size_t j = 0; j < n; j++) output[j] = z[cosine_index (j, n)].re;
    } else {
      for (size_t j = 0; j < n; j++) z[cosine_index (j, n)] = (crpx_complex){input[j], 0};
      fourier (w, n, false);
      output[0] = dc * z[0].re;
      for (size_t k = 1; k < n; k++) output[k] = scale * multiply (z[k], phase (-step * k)).re;
    }
    if (!finite_values (output, n)) status = CRPX_ERROR_NUMERIC;
  }
  return finish (work, &local, status, __func__);
}

crpx_status
crpx_walsh_hadamard (double *values, size_t n)
{
  if (!values || !n || (n & (n - 1)))
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply a signal with a power-of-two length.");
  if (n > SIZE_MAX / sizeof (*values))
    return failure (CRPX_ERROR_OVERFLOW, __func__, "Signal exceeds addressable storage.");
  if (!finite_values (values, n))
    return failure (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Transform inputs must be finite.");
  /* Sylvester's recursion stacks the sum and difference of two equal halves. */
  double scale = sqrt (1.0 / n);
  for (size_t i = 0; i < n; i++) values[i] *= scale;
  for (size_t half = 1; half < n; half *= 2)
    for (size_t offset = 0; offset < n; offset += 2 * half)
      for (size_t j = offset; j < offset + half; j++) {
        double a = values[j], b = values[j + half];
        values[j] = a + b;
        values[j + half] = a - b;
      }
  if (!finite_values (values, n))
    return failure (CRPX_ERROR_NUMERIC, __func__, "Transform overflow. Rescale the inputs.");
  return CRPX_OK;
}
