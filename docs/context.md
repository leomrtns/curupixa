# Context and logging

[Runtime](runtime.md) · Include `<curupixa/global/global_variable.h>` and link `curupixa::runtime`.

Create one context for each group of calculations that should share a logger, timer or random number generator. For example, you can send error messages from several worker threads to the same file. To handle errors in functions that take no context, use the [status interface](#recoverable-errors-and-logging).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Context lifetime](#the-context) | [global/global_variable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h), [global/context_types.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/context_types.h) | `crpx_global_new()`, `crpx_global_retain()`, `crpx_global_free()` |
| [Logging and allocation](#recoverable-errors-and-logging) | [global/lowlevel.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/lowlevel.h), [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) | `crpx_logger_set_file_checked()`, `crpx_status_set_handler()` |

## The context

`crpx_global_t` points to an object that counts how many owners still use it. `crpx_global_new(seed, level)` sets up a generator, its mutable state, elapsed-time tracking and logger destinations. Use a nonzero seed for reproducibility. Zero requests operating-system entropy. Pass `NULL` for the level to log errors only. `global/context_types.h` supplies just the forward declaration for code passing a handle.

Record the original seed, generator choice and library version before making any draws. The context holds the current state, which changes with each draw. A [Core stream](probability.md#random-streams-and-reproducibility) stores its state separately and can be seeded independently.

Context construction returns `NULL` on failure. Retain a live reference with `crpx_global_retain()` before handing it to a worker. If the reference count reaches its limit, a further retain returns `NULL` and reports `CRPX_ERROR_OVERFLOW`. Each owner calls `crpx_global_free()` once per acquired reference. The final release closes the log file and frees the generator. Direct reads and writes of mutable fields require exclusive access.

One lock protects each draw and any replacement of the generator. A separate lock protects log records and changes to their destination. Workers can draw concurrently with logging. A sequence of draws can interleave with another worker's calls. Use a [separate stream](generators.md) for each reproducible task. Independent contexts writing to the same destination may interleave their messages.

Rebuild applications compiled against the experimental context layout and record the library version with the seed. Corrections to seeding changed the sequences produced by earlier versions.

The context allocation helpers `crpx_malloc`, `crpx_calloc`, `crpx_realloc`, `crpx_reallocarray` and `crpx_free` add source locations to diagnostics. For a non-zero request, keep the original pointer until reallocation succeeds. A request to reallocate zero bytes releases the block and returns `NULL`. Objects returned by library constructors have their own destructors.

When writing a wrapper with its own source location, pass the file and line explicitly to `crpx_malloc_with_errmsg()`, `crpx_calloc_with_errmsg()`, `crpx_realloc_with_errmsg()`, `crpx_reallocarray_with_errmsg()` or `crpx_free_with_errmsg()` before the usual arguments. The array variants check the product of element count and size for overflow.

### Recoverable errors and logging

Check the returned `crpx_status` before using results. Some older functions signal failure with a special return value such as `NULL`, `NAN` or false. A false result can also be normal, for example when testing a condition or reaching the end of an iteration. The same applies to absent optional values and probabilities at the boundaries of a distribution. For low-level operations on generator state, provide valid buffers of the sizes specified in the headers.

When an operation calls `CRPX_REPORT_STATUS` on failure, Curupixá records the error on the calling thread and invokes its installed callback, if any. The callback receives the status, source file, line and function. Use `crpx_status_report_completion()` to report the final status of an operation, including success. Success preserves any previous error on this thread. Core alone supports this reporting and prints nothing by default.

To forward an application error to the installed handler, `crpx_status_report()` records the error and returns the same status. `CRPX_REPORT_STATUS(status)` supplies the source location automatically. Use `crpx_diagnostic_message()` to send the reason or a warning. For direct terminal output, `crpx_fprintf_colour()` writes an ANSI-coloured label followed by formatted text to a supplied stream.

Use `crpx_logger_set_level()` to change the console threshold. If you read the level from a configuration file, `crpx_logger_parse_level(text, NULL)` returns its numeric value. It checks the first letter, ignoring case, and defaults to ERROR. To retrieve the canonical name, pass a buffer of at least eight bytes as the second argument. To add messages from your application call `crpx_logger_info(context, "Read %zu trees", count)`, `crpx_logger_warning()` or `crpx_logger_error()`. These macros pass the source location to `crpx_logger_message()`.

For threads your application creates, install a status handler and a message handler in each worker to send status reports and explanatory messages to one logger. For [Curupixá batches](parallelism.md#errors-and-diagnostics) register the handlers on the thread calling the batch. The logger filters records by severity. WARNING and INFO preserve the last failure status.

The example links `curupixa::phylogenetics` to read an unannotated Newick tree. At the INFO threshold the logger records a warning that the reader used the rooted default.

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
  crpx_status status = crpx_tree_new_from_newick ("(A,B);", &tree, NULL);
  /* Inspect status before using tree. Failures are logged automatically. */
  crpx_tree_free (tree);
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_diagnostic_set_handler (previous_message.callback, previous_message.user_data);
  crpx_global_free (context);
  return status;
}
```

New threads start without handlers. Keep the user data alive for as long as the handlers can run. In a thread pool restore both previous handlers before releasing a context or returning the worker to the pool. This prevents a later job from using an expired context.

A callback runs synchronously on the reporting thread and may call library routines on independent objects. It must return normally, preserve objects involved in the interrupted calculation and synchronise access to any shared state it updates. Reporting preserves `errno` and suppresses recursive diagnostics so they cannot replace the original failure. Keep these routines out of asynchronous signal handlers.

A failed operation can produce several diagnostics as the error propagates. Algorithms may also recover from failed attempts. Use the returned status for the outcome. To check an older function that uses a special error value, call `crpx_status_clear_error()` immediately before the operation, then read `crpx_status_last_error()` afterwards.

The logger also records whether any thread sharing this context has logged an error. Read this flag with `crpx_logger_get_error()` and reset it with `crpx_logger_clear_error()`. Both calls are safe while workers share the context. ERROR and FATAL set the flag even when the severity filter suppresses output. FATAL leaves the application running.

`crpx_logger_status_callback()` logs INFO for success, WARNING for iteration limits or objective increases, and ERROR for other failures. Its severity thresholds apply to these records in the same way as direct logger calls.

`crpx_logger_set_file_checked()` reports an I/O error and keeps the old destination if opening the replacement fails. Use this checked form when you need to detect failure, as `crpx_logger_set_file()` discards the returned status. Checked timers and zero-seed requests report I/O failures when the clock or operating-system entropy source is unavailable. Context and allocation helpers can log directly, so binding the same logger to a status callback may produce a second message.
