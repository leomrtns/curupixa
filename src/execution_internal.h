/* SPDX-License-Identifier: MIT */
#ifndef CRPX_EXECUTION_INTERNAL_H
#define CRPX_EXECUTION_INTERNAL_H
#include "execution.h"

/* Group short inputs by their approximate work per item. See the batch measurements. */
static inline size_t
crpx_batch_block (size_t target, size_t units)
{
  return units >= target ? 1 : target / (units ? units : 1);
}

/* Defaults bound scheduling overhead. Callers can always choose a finer grain. */
static inline crpx_execution_options
crpx_batch_plan (const crpx_execution_options *options, size_t default_block)
{
  crpx_execution_options plan = {0, default_block};
  if (options) {
    plan.threads = options->threads;
    if (options->block_size) plan.block_size = options->block_size;
  }
  return plan;
}

/* A worker may be a thread borrowed from the host's runtime. Save and restore its
   complete diagnostics, including recursion guards, regardless of what the task sets. */
typedef struct {
  crpx_status_handler error_handler;
  crpx_diagnostic_handler diagnostic_handler;
  crpx_status last_error;
  bool reporting, in_batch;
} crpx_status_scope;
crpx_status_scope *crpx_thread_scope (void);
#endif
