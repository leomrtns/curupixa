/* SPDX-License-Identifier: MIT */
/*! \file execution.h
    \brief Synchronous batches of independent operations. Link curupixa::core. */
#ifndef CURUPIXA_EXECUTION_H
#define CURUPIXA_EXECUTION_H
#include "status.h"
#include <stddef.h>
#include <stdbool.h>
#ifdef __cplusplus
extern "C" {
#endif

/*! NULL or zero-initialised options run serially. The thread budget includes the caller.
   block_size is the number of consecutive items dispatched together, zero for the method default.
   A team needs at least two full blocks. Nested batches run serially. */
typedef struct {
  unsigned threads;
  size_t block_size;
} crpx_execution_options;

bool crpx_openmp_enabled (void); /**< Whether this build includes the optional OpenMP backend. */
/*! Maximum scratch slots for this count and these options (zero for an empty batch).
   Allocate one private workspace per slot. Actual teams can be smaller. */
unsigned crpx_batch_workers (size_t count, const crpx_execution_options *options);
/*! Visit item in [0,count) once. worker is a local scratch slot, never a random stream ID.
   Calls may overlap and finish in any order. Share immutable inputs and write distinct outputs.
   Handler bindings obtained during a task are valid only until it returns.
   Return a status synchronously. Never throw or longjmp across a batch. */
typedef crpx_status (*crpx_batch_task) (void *data, size_t item, unsigned worker);
/*! Generic default block size is one. Finish all items and return the first failure by input index.
   Optional statuses[count] records each outcome. An empty batch succeeds. Argument errors before dispatch
   leave outputs untouched. The caller owns all buffers until return. Each task runs with isolated
   handlers. The caller receives the first failure and one representative message (highest severity,
   earliest item, up to 255 bytes). A serial build warns on an explicit parallel request. */
crpx_status crpx_batch_run (size_t count, crpx_batch_task task, void *data, const crpx_execution_options *options,
                            crpx_status *statuses);
#ifdef __cplusplus
}
#endif
#endif
