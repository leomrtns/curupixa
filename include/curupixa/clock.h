/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file clock.h
   \brief Convert dated nodes and branch rates to lengths without changing a tree. */
#ifndef CURUPIXA_CLOCK_H
#define CURUPIXA_CLOCK_H
#include "tree.h"
/* Time conversion requires crpx_tree_is_rooted(tree)==true. Unrooted inputs return UNSUPPORTED before writing outputs; the direction of time cannot be inferred from a storage root. */
#ifdef __cplusplus
extern "C" {
#endif
/* Write (parent age - child age) * rate for each non-root node. Ages increase into the past.
   All ages must be finite, including the root age. Supply absolute positive rates indexed by
   child ID or use rates=NULL for a single positive mean_rate. Only the root rate is ignored.
   Zero durations are allowed. Write zero for the root. Arrays must have one entry per node
   and the output must be disjoint from its inputs. Failure leaves the output unchanged. */
crpx_status crpx_clock_compute_lengths_from_ages (const crpx_tree *tree, const double *ages, const double *rates,
                                                  double mean_rate, double *lengths, size_t count);
/* Recover node ages from elapsed times stored on the tree. Supply a traversal workspace and
   count equal to the node count. tip_ages is indexed by node ID and only leaf entries are read.
   NULL assigns age zero to every tip. Each child implies a parent age by adding its incoming
   duration. Consecutive estimates x,y must agree within tolerance * max(1, |x|, |y|). Retain
   the last estimate at each node. Non-root edges need finite nonnegative durations.
   Ignore the root stem. Failure may leave a partial result. */
crpx_status crpx_clock_compute_ages_from_lengths (const crpx_tree *tree, const double *tip_ages, double tolerance,
                                                  crpx_tree_workspace *workspace, double *ages, size_t count);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_clock_lengths (const crpx_tree *tree, const double *ages, const double *rates, double mean_rate,
                                double *lengths, size_t count);
crpx_status crpx_tree_ages (const crpx_tree *tree, const double *tip_ages, double tolerance,
                            crpx_tree_workspace *workspace, double *ages, size_t count);

#ifdef __cplusplus
}
#endif
#endif
