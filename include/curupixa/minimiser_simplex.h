/* Copyright (C) 2022-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file minimiser_simplex.h
   \brief Minimise a supplied numerical objective using a simplex; parameters and stopping rules are explicit. */
#ifndef CURUPIXA_MINIMISER_SIMPLEX_H
#define CURUPIXA_MINIMISER_SIMPLEX_H
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_simplex crpx_simplex;
typedef crpx_status (*crpx_objective) (const double *point, size_t dimensions, void *parameters, double *value);
/* Unconstrained Nelder–Mead search. Keep parameters alive while the simplex uses the callback.
   Each worker needs its own simplex. A callback error or non-finite objective leaves the current
   vertices unchanged. */
crpx_status crpx_simplex_new (size_t dimensions, crpx_objective objective, void *parameters, crpx_simplex **out);
void crpx_simplex_free (crpx_simplex *simplex);
/* Initialise or restart at point[dimensions]. The other vertices differ from point in one coordinate
   each. Supply finite steps[dimensions] that change the corresponding coordinates in double precision. */
crpx_status crpx_simplex_init (crpx_simplex *simplex, const double *point, const double *steps);
crpx_status crpx_simplex_iterate (crpx_simplex *simplex);
/* Both absolute tolerances must hold: maximum vertex distance from the best point and maximum objective difference. CONVERGENCE means the
   budget expired; the best point/value remain available. */
crpx_status crpx_simplex_minimise (crpx_simplex *simplex, size_t maximum_iterations, double point_tolerance,
                                   double value_tolerance, size_t *iterations);
/* After initialisation, borrow the best point until the next update or free. Size is the maximum
   Euclidean distance from that point to any vertex. Before initialisation these three calls return
   NULL or NAN and report CRPX_ERROR_INVALID_ARGUMENT. */
const double *crpx_simplex_best_point (const crpx_simplex *simplex);
double crpx_simplex_best_value (const crpx_simplex *simplex);
double crpx_simplex_size (const crpx_simplex *simplex);
size_t crpx_simplex_dimensions (const crpx_simplex *simplex);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_simplex_initialise (crpx_simplex *simplex, const double *point, const double *steps);
crpx_status crpx_simplex_run (crpx_simplex *simplex, size_t maximum_iterations, double point_tolerance,
                              double value_tolerance, size_t *iterations);

#ifdef __cplusplus
}
#endif
#endif
