/* SPDX-License-Identifier: MIT */
/* One team per batch. The primary thread reports outcomes after the join so that callbacks
   never have to cross language runtimes or acquire application locks from a worker. */
#include "execution_internal.h"
#include "config.h"
#include <stdint.h>
#include <string.h>
#ifdef CRPX_ENABLE_OPENMP
#include <omp.h>
#endif

bool
crpx_openmp_enabled (void)
{
#ifdef CRPX_ENABLE_OPENMP
  return true;
#else
  return false;
#endif
}

unsigned
crpx_batch_workers (size_t count, const crpx_execution_options *options)
{
  if (!count) return 0;
  if (!options || options->threads < 2) return 1;
#ifdef CRPX_ENABLE_OPENMP
  size_t blocks = count / (options->block_size ? options->block_size : 1);
  if (blocks < 2) return 1;
  unsigned workers = options->threads;
  if (blocks < workers) workers = (unsigned)blocks;
  return workers;
#else
  return 1;
#endif
}

typedef struct {
  size_t item, failed, message_item;
  crpx_status status;
  crpx_diagnostic_level level;
  char message[256];
} outcome;

static void
capture (void *data, crpx_diagnostic_level level, const char *file, int line, const char *fn, const char *text)
{
  (void)file;
  (void)line;
  (void)fn;
  outcome *result = data;
  if (result->message_item != SIZE_MAX &&
      (level > result->level || (level == result->level && result->message_item <= result->item)))
    return;
  result->message_item = result->item;
  result->level = level;
  size_t n = 0;
  while (n + 1 < sizeof result->message && text[n]) ++n;
  memcpy (result->message, text, n);
  result->message[n] = '\0';
}

/* Combine summaries once per worker. Scheduling cannot affect which item wins. */
static void
merge (outcome *total, const outcome *part)
{
  if (part->failed < total->failed) {
    total->failed = part->failed;
    total->status = part->status;
  }
  if (part->message_item != SIZE_MAX && (total->message_item == SIZE_MAX || part->level < total->level ||
                                         (part->level == total->level && part->message_item < total->message_item))) {
    total->message_item = part->message_item;
    total->level = part->level;
    memcpy (total->message, part->message, sizeof total->message);
  }
}

typedef struct {
  size_t count, grain;
  crpx_batch_task task;
  void *data;
  crpx_status *statuses;
} batch;

static void
run_block (const batch *b, size_t start, unsigned worker, outcome *local)
{
  size_t length = b->count - start;
  if (length > b->grain) length = b->grain;
  crpx_status_scope *scope = crpx_thread_scope ();
  for (size_t j = 0; j < length; ++j) {
    size_t i = start + j;
    local->item = i;
    *scope = (crpx_status_scope){.in_batch = true, .diagnostic_handler = {capture, local}};
    crpx_status s = b->task (b->data, i, worker);
    if (b->statuses) b->statuses[i] = s;
    if (s != CRPX_OK && i < local->failed) {
      local->failed = i;
      local->status = s;
    }
  }
}

static void
run_worker (const batch *b, unsigned worker, bool parallel, outcome *total)
{
  outcome local = {.failed = SIZE_MAX, .message_item = SIZE_MAX};
  crpx_status_scope *scope = crpx_thread_scope ();
  crpx_status_scope saved = *scope;
#ifdef CRPX_ENABLE_OPENMP
  if (parallel) {
    /* A signed induction variable also works with OpenMP 2.0 on MSVC. */
    int64_t blocks = (int64_t)(1 + (b->count - 1) / b->grain);
#pragma omp for schedule(dynamic, 1) nowait
    for (int64_t block = 0; block < blocks; ++block) run_block (b, (size_t)block * b->grain, worker, &local);
  }
#endif
  if (!parallel) run_block (b, 0, worker, &local);
  *scope = saved;
#ifdef CRPX_ENABLE_OPENMP
  if (parallel) {
#pragma omp critical(crpx_batch_outcome)
    merge (total, &local);
    return;
  }
#endif
  merge (total, &local);
}

crpx_status
crpx_batch_run (size_t count, crpx_batch_task task, void *data, const crpx_execution_options *options,
                crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!task) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > INT64_MAX || count > SIZE_MAX / sizeof (crpx_status)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  batch b = {count, count, task, data, statuses};
  outcome total = {.failed = SIZE_MAX, .message_item = SIZE_MAX};
#ifdef CRPX_ENABLE_OPENMP
  unsigned workers = crpx_batch_workers (count, options);
  if (workers > 1 && !crpx_thread_scope ()->in_batch && !omp_in_parallel ()) {
    int available = omp_get_num_procs ();
    if (available > 0 && (unsigned)available < workers) workers = (unsigned)available;
  } else workers = 1;
  if (workers > 1) {
    b.grain = options->block_size ? options->block_size : 1;
#pragma omp parallel num_threads(workers) default(none) shared(b, total)
    {
      run_worker (&b, (unsigned)omp_get_thread_num (), true, &total);
    }
  }
#else
  unsigned workers = 1;
  if (options && options->threads > 1)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Parallel batch requested from a serial build. Running on the caller thread.");
#endif
  if (workers == 1) run_worker (&b, 0, false, &total);
  if (total.message_item != SIZE_MAX)
    crpx_diagnostic_message (total.level, __FILE__, __LINE__, __func__, total.message);
  return CRPX_REPORT_STATUS (total.status);
}
