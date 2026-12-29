/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file transforms.h
    \brief Fourier and orthogonal transforms, linear convolution and lag scores. Link curupixa::core.
    Supply finite data, positive sizes and caller-owned output. Discard output on error.
    Pass NULL for temporary scratch or reuse a workspace per worker. See docs/transforms.md. */
#ifndef CURUPIXA_TRANSFORMS_H
#define CURUPIXA_TRANSFORMS_H
#include "status.h"
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  double re, im;
} crpx_complex;

typedef struct crpx_transform_workspace crpx_transform_workspace;
/* Scratch grows on demand and retains the most recent transform factors. Failure leaves *out NULL. */
crpx_status crpx_transform_workspace_new (crpx_transform_workspace **out);
void crpx_transform_workspace_free (crpx_transform_workspace *work);

/* Arbitrary n. O(n log n) time and O(n) scratch. Forward sign -1, inverse sign +1 and divisor n.
   Input and output each have n elements and may coincide. */
crpx_status crpx_fft (const crpx_complex *input, size_t n, bool inverse, crpx_transform_workspace *work,
                      crpx_complex *output);
/* Real input/output has n entries. Spectrum stores bins 0 through floor(n/2), no doubling.
   Inverse requires real DC and (for even n) Nyquist bins. Keep buffers separate. */
crpx_status crpx_fft_real (const double *input, size_t n, crpx_transform_workspace *work, crpx_complex *spectrum);
crpx_status crpx_fft_real_inverse (const crpx_complex *spectrum, size_t n, crpx_transform_workspace *work,
                                   double *output);

/* Linear convolution, output[n+m-1]. O((n+m) log(n+m)) time and O(n+m) scratch.
   Input and output use separate storage. */
crpx_status crpx_convolve (const double *x, size_t n, const double *y, size_t m, crpx_transform_workspace *work,
                           double *output);
/* Row-major x[n][dimensions] and y[m][dimensions]. Sum dot products x[i] . y[i+lag] over the overlap.
   Store the unnormalised sum at output[n-1+lag] for lags 1-n through m-1. Use dimensions=1 for scalars.
   Separate output[n+m-1]. O(dimensions*(n+m) log(n+m)) time and O(n+m) scratch. */
crpx_status crpx_cross_correlate (const double *x, size_t n, const double *y, size_t m, size_t dimensions,
                                  crpx_transform_workspace *work, double *output);

/* Orthonormal cosine transform (type II, inverse type III) of any length n.
   O(n log n) time and O(n) scratch. Input and output each have n entries and may coincide. */
crpx_status crpx_dct (const double *input, size_t n, bool inverse, crpx_transform_workspace *work, double *output);
/* Orthonormal Walsh-Hadamard transform in natural Sylvester order. Its own inverse.
   Transform n entries in place. Power of two only, O(n log n) time, O(1) scratch. */
crpx_status crpx_walsh_hadamard (double *values, size_t n);

#ifdef __cplusplus
}
#endif
#endif
