# Context and logging

[Runtime](runtime.md) · Include `<curupixa/global/global_variable.h>` and link `curupixa::runtime`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Context lifetime](#the-context) | [global/global_variable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h), [global/context_types.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/context_types.h) | `crpx_global_new()`, `crpx_global_retain()`, `crpx_global_free()` |
| [Logging and allocation](#recoverable-errors-and-logging) | [global/lowlevel.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/lowlevel.h), [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) | `crpx_logger_set_file_checked()`, `crpx_status_set_handler()` |

## The context

`crpx_global_t` is a pointer to a reference-counted object. `crpx_global_new(seed, level)` sets up a generator, its mutable state, elapsed-time tracking and logger destinations. Use a nonzero seed for reproducibility. Zero requests operating-system entropy. A null level selects errors. `global/context_types.h` supplies just the forward declaration for code passing a handle.

Record the original seed, generator choice and library version in the application. The state advances as draws are taken. An explicit stream passed to another calculation follows its own seed. A context affects calls that receive the handle, and messages routed through a handler bound to it.

Context construction returns `NULL` on failure. Each context serialises its generator and logger separately using C11 atomics. Retain a reference with `crpx_global_retain()` before handing it to a worker. Each owner calls `crpx_global_free()` once. Direct access to mutable fields requires exclusive ownership.

Rebuild applications compiled against the experimental context layout and record the library version with the seed. Corrections to seeding changed the sequences produced by earlier versions.

The context allocation helpers `crpx_malloc`, `crpx_calloc`, `crpx_realloc`, `crpx_reallocarray` and `crpx_free` add source locations to diagnostics. Keep the original pointer until reallocation succeeds. Objects returned by library constructors have their own destructors.

### Recoverable errors and logging

Check the returned `crpx_status` before using calculation outputs. Scalar compatibility APIs keep their documented sentinels (`NULL`, `NAN`, or false). Predicate results, iterator exhaustion, absent optional values, and ordinary distribution support boundaries are not failures. Raw state-transform primitives retain their documented valid-buffer preconditions.

Failures in status-returning APIs and numerical or legacy error paths pass through `CRPX_REPORT_STATUS`. The macro records a thread-local diagnostic and invokes any installed callback with the status, source file, line and function. Use `crpx_status_report_completion()` to report the final status of a higher-level operation, including success. A successful completion preserves the previous thread-local error. Without a callback, reporting is quiet and needs only the portable core.

Use `crpx_logger_set_level()` to change the console threshold. To add messages from your application call `crpx_logger_info(context, "Read %zu trees", count)`, `crpx_logger_warning()` or `crpx_logger_error()`. These macros pass the source location to `crpx_logger_message()`.

Bind both handlers in each worker to send status reports and explanatory messages to one logger. The logger filters records by severity. WARNING and INFO preserve the last failure status.

The example uses `curupixa::phylogenetics` to read an unannotated Newick tree. At the INFO threshold the logger records a warning that the reader used the rooted default.

```c
#include <curupixa/phylogenetics.h>

crpx_status read_with_logging (void)
{
  crpx_global_t context = crpx_global_new (123, "info");
  if (!context) return crpx_status_last_error ();
  /* Save both previous bindings so the caller gets them back. */
  crpx_status_handler previous =
    crpx_status_set_handler (crpx_logger_status_callback, context);
  crpx_diagnostic_handler previous_message =
    crpx_diagnostic_set_handler (crpx_logger_diagnostic_callback, context);
  crpx_tree *tree = NULL;
  crpx_status status = crpx_tree_from_newick ("(A,B);", &tree, NULL);
  /* Inspect status before using tree. Failures are logged automatically. */
  crpx_tree_free (tree);
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_diagnostic_set_handler (previous_message.callback, previous_message.user_data);
  crpx_global_free (context);
  return status;
}
```

Each thread installs its own handler; bindings do not propagate to newly created threads. A handler borrows its user data. Retain a live context reference for each worker and restore or disable its handler before releasing that reference.

A callback may call other library routines on independent objects; recursive reporting is suppressed and cannot replace the original failure. It must not throw, `longjmp`, or mutate objects involved in the interrupted calculation. Reporting preserves `errno` across the callback. These are synchronous diagnostics, not async-signal-safe handlers.

Propagation may produce several diagnostics for one failed operation. Algorithms may also report failed internal attempts that they subsequently recover from. Use the returned status as the authoritative outcome. For a legacy sentinel call, `crpx_status_clear_error()` followed by `crpx_status_last_error()` distinguishes a reported failure on the current thread; success does not clear earlier failures.

This diagnostic state is separate from the logger's context-wide sticky flag. Use `crpx_logger_get_error()` / `crpx_logger_clear_error()` to access that flag safely while workers share a context. ERROR and FATAL record it even when output is filtered, and FATAL never terminates the host application.

The runtime status adapter uses INFO for success, WARNING for iteration limits or objective increases, and ERROR for other failures. Its severity thresholds apply to these records in the same way as direct logger calls.

`crpx_logger_set_file_checked()` reports an I/O error and keeps the old destination if opening the replacement fails. The void setter wraps the checked function. Checked timers and zero-seed requests report I/O failures when the clock or operating-system entropy source is unavailable. Context and allocation helpers can log directly, so binding the same logger to a status callback may produce a second message.
