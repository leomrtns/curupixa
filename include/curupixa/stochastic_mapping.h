/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file stochastic_mapping.h
   \brief Sample CTMC branch histories conditional on endpoint states by uniformisation.
   Hobolth and Stone (2009), doi:10.1214/09-AOAS247. */
#ifndef CURUPIXA_STOCHASTIC_MAPPING_H
#define CURUPIXA_STOCHASTIC_MAPPING_H
#include "sampling.h"
#include "substitution_model.h"
/* The branch bridge conditions on two explicitly ordered endpoint states and a length; no tree is accepted and no biological root is inferred. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_mapping_workspace crpx_mapping_workspace;
typedef struct {
  size_t count;
  double *times;
  size_t *states;
  double omitted_probability_bound;
} crpx_branch_history;
crpx_status crpx_mapping_workspace_new (crpx_mapping_workspace **out);
void crpx_mapping_workspace_free (crpx_mapping_workspace *workspace);
void crpx_branch_history_free (crpx_branch_history *history);
/* Sample changes between states first and last over a fixed length. Supply an instantaneous
   rate matrix through the model and a tolerance in (0,1). An endpoint probability of zero
   in working precision gives NOT_FOUND. If max_virtual_events fails to bound the omitted
   conditional probability by tolerance, return CONVERGENCE. Failure sets *out=NULL.
   On success states[0] is first and the count changes occur at the sorted times[i],
   leading to states[i+1]. The result owns both arrays. Release it with crpx_branch_history_free().
   Reuse one workspace per worker. To obtain coherent endpoints, call
   crpx_likelihood_reconstruct_joint_states() with sample=true before sampling the branch history. */
crpx_status crpx_substitution_bridge_sample (const crpx_substitution_model *model, double length, size_t first,
                                             size_t last, double tolerance, size_t max_virtual_events,
                                             crpx_uniform_function uniform, void *state,
                                             crpx_mapping_workspace *workspace, crpx_branch_history **out);
#ifdef __cplusplus
}
#endif
#endif
