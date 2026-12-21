/*
 * This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT AND BSD-3-Clause */

/*! \file maths_and_bits.c
   \brief Maths and bits functions. */

/* Provide numerical and bit-manipulation primitives shared by other modules. */
#include "lowlevel.h"
#include "maths_and_bits.h"
#include "status.h"

uint32_t
crpx_prev_power_of_two (uint32_t x)
{
  x |= (x >> 1);
  x |= (x >> 2);
  x |= (x >> 4);
  x |= (x >> 8);
  x |= (x >> 16);
  return x - (x >> 1);
}

uint32_t
crpx_next_power_of_two (uint32_t x)
{
  x--;
  x |= (x >> 1);
  x |= (x >> 2);
  x |= (x >> 4);
  x |= (x >> 8);
  x |= (x >> 16);
  return x + 1;
}

uint32_t
crpx_reverse_bits32 (uint32_t v)
{                                                        // https://graphics.stanford.edu/~seander/bithacks.html
  v = ((v >> 1) & 0x55555555) | ((v & 0x55555555) << 1); // swap odd and even bits
  v = ((v >> 2) & 0x33333333) | ((v & 0x33333333) << 2); // swap consecutive pairs
  v = ((v >> 4) & 0x0F0F0F0F) | ((v & 0x0F0F0F0F) << 4); // swap nibbles ...
  v = ((v >> 8) & 0x00FF00FF) | ((v & 0x00FF00FF) << 8); // swap bytes
  v = (v >> 16) | (v << 16);                             // swap 2-byte long pairs
  return v;
}

uint64_t
crpx_interleave_64bits (uint64_t xylo) /* [y4y3y2y1 x4x3x2x1] --> [y4x4 y3x3 y2x2 y1x1] */
{ // https://github.com/yinqiwen/geohash-int/blob/master/geohash.c; https://graphics.stanford.edu/~seander/bithacks.html has for 32bits
  /* yinqiwen (2013), BSD-3-Clause; see LICENSES/Geohash-BSD-3-Clause.txt. */
  static const uint64_t B[] = {0x5555555555555555, 0x3333333333333333, 0x0F0F0F0F0F0F0F0F, 0x00FF00FF00FF00FF,
                               0x0000FFFF0000FFFF};
  static const unsigned int S[] = {1, 2, 4, 8, 16};
  uint64_t x = xylo & UINT64_C (0xFFFFFFFF); // Interleave lower  bits of x and y, so the bits of x
  uint64_t y =
      xylo >>
      32; // are in the even positions and bits from y in the odd; //https://graphics.stanford.edu/~seander/bithacks.html#InterleaveBMN

  // x and y must initially be less than 2**32. (@leomrtns: original algo uses two uint32_t xlo and ylo)
  x = (x | (x << S[4])) & B[4];
  y = (y | (y << S[4])) & B[4];
  x = (x | (x << S[3])) & B[3];
  y = (y | (y << S[3])) & B[3];
  x = (x | (x << S[2])) & B[2];
  y = (y | (y << S[2])) & B[2];
  x = (x | (x << S[1])) & B[1];
  y = (y | (y << S[1])) & B[1];
  x = (x | (x << S[0])) & B[0];
  y = (y | (y << S[0])) & B[0];
  return x | (y << 1);
}

uint64_t
crpx_deinterleave_64bits (uint64_t interleaved) /* [y4y3y2y1 x4x3x2x1] <-- [y4x4 y3x3 y2x2 y1x1] */
{                                               // https://github.com/yinqiwen/geohash-int/blob/master/geohash.c
  /* yinqiwen (2013), BSD-3-Clause; see LICENSES/Geohash-BSD-3-Clause.txt. */
  static const uint64_t B[] = {0x5555555555555555, 0x3333333333333333, 0x0F0F0F0F0F0F0F0F,
                               0x00FF00FF00FF00FF, 0x0000FFFF0000FFFF, 0x00000000FFFFFFFF};
  static const unsigned int S[] = {0, 1, 2, 4, 8, 16};
  uint64_t x =
      interleaved; ///reverse the interleave process (http://stackoverflow.com/questions/4909263/how-to-efficiently-de-interleave-bits-inverse-morton)
  uint64_t y = interleaved >> 1;
  x = (x | (x >> S[0])) & B[0];
  y = (y | (y >> S[0])) & B[0];
  x = (x | (x >> S[1])) & B[1];
  y = (y | (y >> S[1])) & B[1];
  x = (x | (x >> S[2])) & B[2];
  y = (y | (y >> S[2])) & B[2];
  x = (x | (x >> S[3])) & B[3];
  y = (y | (y >> S[3])) & B[3];
  x = (x | (x >> S[4])) & B[4];
  y = (y | (y >> S[4])) & B[4];
  x = (x | (x >> S[5])) & B[5];
  y = (y | (y >> S[5])) & B[5];
  return x | (y << 32);
}

/* https://github.com/lemire/Code-used-on-Daniel-Lemire-s-blog/blob/master/extra/search/shotgun/shotguntest.c binary search algos */

/* trick to swap a bit range within an integer, where r=swapped int; b=original int; n=length; i,j = positions to swap;
   x=temp var: x = ((b >> i) ^ (b >> j)) & ((1U << n) - 1); r = b ^ ((x << i) | (x << j)); swaps the n consecutive bits
   starting at positions i and j (from the right) See https://github.com/lemire/Code-used-on-Daniel-Lemire-s-
   blog/blob/master/extra/binomialcoef/binom.c for alternative */

int
crpx_choose_n_k (int n, int k)
{
  if (n < 0 || k < 0 || k > n) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), 0);
  if (k > n - k) k = n - k;
  uint64_t result = 1;
  for (int i = 1; i <= k; i++) {
    result = result * (uint64_t)(n - k + i) / (uint64_t)i;
    if (result > INT_MAX) return (CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW), 0);
  }
  return (int)result;
}

/* order-th lexicographically ordered set of k elements out of n; output is in result (of length at least k) */
void
crpx_ordered_combination_n_k (int *result, int n, int k, int order)
{ /* Independently unrank lexicographic combinations by counting each possible suffix. */
  int count = crpx_choose_n_k (n, k);
  if (!count) return; /* crpx_choose_n_k already reported the failure. */
  if (!result || k <= 0 || order < 0 || order >= count) { CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT); return; }
  /* Preserve the legacy one-based elements; index_arrangement uses zero-based elements. */
  int next = 1;
  for (int i = 0; i < k; i++) {
    for (;;) {
      int suffixes = crpx_choose_n_k (n - next, k - i - 1);
      if (order < suffixes) break;
      order -= suffixes;
      next++;
    }
    result[i] = next++;
  }
}
