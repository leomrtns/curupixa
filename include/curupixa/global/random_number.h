/* This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file random_number.h
   \brief Draw random values from a context or a separately seeded stream for each concurrent calculation. */
#ifndef _global_random_number_h_
#define _global_random_number_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include "context_types.h"
#include "random_number_generators.h"
#include "../status.h"

#include "../random_stream.h"

/* Historical generator IDs 0..20 are retained except retired IDs 2 (Moremur), 13 (RRMixer) and 19 (Xorgens). The context default is ID 17,
   xoshiro256++. Context draws are serialised across arbitrary host threads. Their assignment to workers depends on scheduling; use
   worker-owned streams for reproducible parallel work. Seed zero requests entropy. */
crpx_status crpx_set_random_generator_checked (crpx_global_t context, uint8_t generator, uint64_t seed);
/* Checked draws leave *result unchanged on failure. Legacy integer draws use zero as their failure sentinel; floating draws use NAN. Prefer
   checked draws when zero is a valid result. Failures are observable through status diagnostics and legacy wrappers log them. */
crpx_status crpx_random_64bits_checked (crpx_global_t context, uint64_t *result);
crpx_status crpx_random_range_checked (crpx_global_t context, uint64_t bound, uint64_t *result);
void crpx_set_random_generator (crpx_global_t cglob, uint8_t rng_id, uint64_t seed);
extern uint64_t crpx_random_64bits (crpx_global_t cglob);
extern uint32_t crpx_random_32bits (crpx_global_t cglob);
extern uint32_t crpx_random_32bits_extra (crpx_global_t cglob, uint32_t *extra_result);
extern uint64_t crpx_random_range (crpx_global_t cglob, uint64_t n);
extern double crpx_random_double (crpx_global_t cglob);                      // [0,1)
extern double crpx_random_double_include_one (crpx_global_t cglob);          // [0,1]
extern double crpx_random_double_positive (crpx_global_t cglob);             // (0,1)
extern double crpx_random_double_positive_include_one (crpx_global_t cglob); // (0,1]
extern double crpx_random_normal (crpx_global_t cglob,
                                  double *extra_result); // generates _2_ random numbers, one is stored in extra_result
extern /* Marsaglia polar draws using two 32-bit uniform coordinates from one 64-bit word; precision and draw consumption differ from the
   default 53-bit coordinate sampler. The name promises this law, not a platform-independent speed advantage. */
    double
    crpx_random_normal_polar32 (crpx_global_t cglob,
                                double *extra_result); // generates _2_ random numbers, one is stored in extra_result

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
