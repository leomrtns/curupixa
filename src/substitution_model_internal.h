/* Private closed-form kernel cache. SPDX-License-Identifier: MIT */
/*! \file substitution_model_internal.h
   \brief Internal model representation shared by numerical transition calculations. */
#ifndef CURUPIXA_SUBSTITUTION_MODEL_INTERNAL_H
#define CURUPIXA_SUBSTITUTION_MODEL_INTERNAL_H
#include "substitution_model.h"
#include <stdbool.h>
typedef struct crpx_transition_grid crpx_transition_grid;
struct crpx_substitution_model {
  crpx_transition_grid *grid;
  size_t states;
  double *rates;
  crpx_markov *process; /* Arbitrary-state rate matrix. The four-state implementation stores rates inline. */
  bool hky;
  double *pi, base_decay, transition_decay, group_decay[2], group_mass[2], kappa;
};
void crpx_private_hky_log_matrix (const crpx_substitution_model *, double, crpx_branch_mode, double[16]);
void crpx_private_rates_log_matrix (const crpx_substitution_model *, double, crpx_branch_mode, double[16]);
double crpx_private_grid_zero (const crpx_substitution_model *model);
bool crpx_private_grid_constant (const crpx_substitution_model *model);
bool crpx_private_grid_reversible (const crpx_transition_grid *grid);
crpx_status crpx_private_grid_retain (crpx_transition_grid *grid);
void crpx_private_grid_free (crpx_transition_grid *grid);
crpx_status crpx_private_grid_lookup (const crpx_transition_grid *grid, double length, const double **matrix,
                                      double *fraction);
crpx_status crpx_private_grid_transition (const crpx_substitution_model *model, double length, const double *input,
                                          double *output);
#endif
