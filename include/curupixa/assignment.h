/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file assignment.h
   Rectangular Jonker-Volgenant assignment alongside the Hungarian solver in lowlevel_algorithms.h. The workspace avoids allocations when
   successive cost matrices fit the original dimensions. */
#ifndef CURUPIXA_ASSIGNMENT_H
#define CURUPIXA_ASSIGNMENT_H
#include <stddef.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

/* Construct with workspace_new; use each workspace in one calculation at a time. Dimensions are capacities. */
typedef struct {
  size_t rows, columns;
  long double *row_potential, *column_potential, *distance;
  size_t *row_column, *column_row, *previous, *remaining;
  unsigned char *visited_rows, *visited_columns;
} crpx_assignment_workspace;

crpx_status crpx_assignment_workspace_new (size_t rows, size_t columns, crpx_assignment_workspace **out);
void crpx_assignment_workspace_free (crpx_assignment_workspace *workspace);
/* Jonker–Volgenant minimum-cost matching. Supply rows <= columns and finite non-negative costs in
   row-major order. The caller provides assignment[rows] and total. On success assignment[i] gives
   the zero-based column matched to row i and *total is the sum of the matched costs. Columns are
   distinct. Outputs remain unchanged on failure. Ties can differ from the Hungarian solution.
   Time O(rows^2*columns), scratch O(rows+columns). */
crpx_status crpx_assignment_solve_jv (const double *costs, size_t rows, size_t columns, size_t *assignment,
                                      double *total);
crpx_status crpx_assignment_solve_jv_with_workspace (crpx_assignment_workspace *workspace, const double *costs,
                                                     size_t rows, size_t columns, size_t *assignment, double *total);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_assignment_jv (const double *costs, size_t rows, size_t columns, size_t *assignment, double *total);
crpx_status crpx_assignment_jv_with_workspace (crpx_assignment_workspace *workspace, const double *costs, size_t rows,
                                               size_t columns, size_t *assignment, double *total);

#ifdef __cplusplus
}
#endif
#endif
