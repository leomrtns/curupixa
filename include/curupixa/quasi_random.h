/* This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file quasi_random.h
   \brief Generate context-based additive sequences and Halton points. */
#ifndef _curupixa_quasi_random_h_
#define _curupixa_quasi_random_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include "global/global_variable.h"
#include "quasi_sequence.h"

/* Context-based randomised sequence interface. Use quasi_sequence.h for deterministic reset, seek, checked dimensions and Sobol points. Additive
   slopes are initialised randomly. Dimensions are checked at 1..2048; Halton exhaustion fills the result with NAN. Operations
   return a status and log errors through the object's context. Each concurrent worker must own its sequence. */

typedef struct {
  size_t size, leap, rem, iteration; /*!< leap and remainder are used by halton */
  double *r, *slopes;                /*!< r = vector with quasi-random, slopes = random additive-step vector */
  crpx_global_t cglob;
  crpx_quasi_sequence *halton, *reverse;
} crpx_quasi_random_struct, *crpx_quasi_random_t;

crpx_quasi_random_t crpx_quasi_random_new (crpx_global_t cglob, size_t size);
void crpx_quasi_random_free (crpx_quasi_random_t q);
/* Randomise draws independent slopes in (0,1), rather than the structured generator powers of a Korobov lattice. It also resets the
   point/iteration. Additive next advances r[i]=(r[i]+slopes[i]) mod 1. Halton names distinguish reversed digits from reversed coordinate
   order; sample laws are preserved. */
crpx_status crpx_quasi_random_randomise (crpx_quasi_random_t sequence);
crpx_status crpx_quasi_random_next_additive (crpx_quasi_random_t sequence);
crpx_status crpx_quasi_random_next_reverse_halton (crpx_quasi_random_t sequence);
crpx_status crpx_quasi_random_next_halton_reversed_coordinates (crpx_quasi_random_t sequence);

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
