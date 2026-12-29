/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file molecular_clock.h
   \brief Sample and evaluate branch-rate models independently of an inference algorithm.
   Drummond et al. (2006), doi:10.1371/journal.pbio.0040088; Thorne et al. (1998), doi:10.1093/oxfordjournals.molbev.a025892. */
#ifndef CURUPIXA_MOLECULAR_CLOCK_H
#define CURUPIXA_MOLECULAR_CLOCK_H
#include "clock.h"
#include "sampling.h"
/* All clock models require an explicitly rooted tree and ages relative to that biological root. Unrooted inputs return UNSUPPORTED; no automatic clock rooting is performed. */
#ifdef __cplusplus
extern "C" {
#endif
typedef enum {
  CRPX_CLOCK_STRICT,
  CRPX_CLOCK_LOGNORMAL,
  CRPX_CLOCK_EXPONENTIAL,
  CRPX_CLOCK_AUTOCORRELATED
} crpx_clock_kind;
typedef struct {
  crpx_clock_kind kind;
  double mean_rate, dispersion;
} crpx_clock_model;
/* Use positive mean_rate in substitutions per site per unit time. It is an arithmetic mean.
   LOGNORMAL uses dispersion > 0 as the standard deviation of log rate. EXPONENTIAL
   uses only mean_rate. For AUTOCORRELATED the log child rate has a normal distribution
   with mean log(parent_rate)-v/2 and variance v=dispersion^2 times the time between
   the two branch midpoints. For a root child use half its duration and mean_rate
   as the parent rate. A zero interval copies the parent rate. Each branch has a
   constant rate over its duration. STRICT sets every rate to mean_rate without a draw.
   Supply separate ages and rates arrays indexed by node ID, count equal to the node
   count and a traversal workspace per worker. Ages may include dated tips. The root
   rate equals mean_rate. Failure may leave partial output and consume draws. */
crpx_status crpx_clock_sample_rates (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                                     crpx_uniform_function uniform, void *state, crpx_tree_workspace *workspace,
                                     double *rates, size_t count);
/* Natural log density of non-root rates conditional on ages and model parameters.
   Rates must be finite and strictly positive. Values outside a point mass, including
   a root entry different from mean_rate, give -INFINITY. Failure preserves *value.
   Add priors, calibrations and any change-of-variable Jacobian separately. */
crpx_status crpx_clock_evaluate_rate_log_density (const crpx_clock_model *model, const crpx_tree *tree,
                                                  const double *ages, const double *rates,
                                                  crpx_tree_workspace *workspace, size_t count, double *value);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_clock_sample (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                               crpx_uniform_function uniform, void *state, crpx_tree_workspace *workspace,
                               double *rates, size_t count);
crpx_status crpx_clock_log_density (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                                    const double *rates, crpx_tree_workspace *workspace, size_t count, double *value);

#ifdef __cplusplus
}
#endif
#endif
