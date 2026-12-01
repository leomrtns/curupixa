# C layout and navigation

Both projects use the same layout: public headers in `include/<project>/`,
implementations and private headers in `src/`. A public task header may have
several implementing files. The [source map](source-map.md) and file-level
annotations explain those relationships; `tools/module_map.py` checks them.
Private headers are not installed. Public include names and API signatures
remain independent of source-file organisation.

## Formatting policy

Code targets **120 columns**. Block-comment prose targets **140 columns**;
URLs, tables, equations and structured examples may exceed that soft limit.
Use two-space indentation, a space before parentheses and the return type above
a function definition. Keep function boundaries visible.

Short control flow stays on one line when the complete line fits:

```c
if (!result) return ITA_ALLOC;
if (accepted) { total += value; count++; changed = 1; }
for (size_t j = 0; j < count; ++j) if (weights[j] > 0) {
  /* Longer work remains below the combined loop and condition. */
  accumulate (weights[j], values[j], result);
}
```

Short blocks can contain up to three simple statements. Nested decisions,
comments within a body and longer cleanup sequences keep their separate lines.
Short signatures, calls, related declarations and initialisers stay together
when they fit. Blank lines separate logical steps rather than every statement.
This layout changes presentation; it does not introduce braces or rewrite logic.

Block comments end on their last content line:

```c
/* Scale before the solve to avoid overflowing a column norm. The caller's
   arrays remain unchanged, and only a successful solve commits coefficients. */
```

Comments should explain ownership, dimensions, constraints, failure retention
and algorithmic decisions. Preserve licence notices, mathematical notation,
tables and example code. Header/source annotations use repository-relative
paths, not installed filesystem paths.

## Reproducing the layout

Use clang-format **19**; version 19.1.7 is the tested tool. It is an optional
developer dependency, not a build or runtime requirement. `.clang-format`
records the base style. The small Python post-pass handles the compact
multi-statement and loop/condition forms that clang-format expands, and wraps
ordinary block prose independently of the code limit:

```sh
python3 tools/format_c.py --clang-format /path/to/clang-format
python3 tools/format_c.py --check --clang-format /path/to/clang-format
```

An omitted path uses `clang-format` or `clang-format-19` from `PATH`. Optional
file arguments restrict the operation. The default selects maintained `.c`
and `.h` files in the public/source/example/test/binding directories, ignoring
generated and ignored build products. Run the complete command rather than
clang-format alone: otherwise compact blocks will be expanded again.

After adding or renaming modules:

```sh
python3 tools/module_map.py --write
python3 tools/format_c.py
python3 tools/module_map.py
```

The formatter is idempotent. During this migration, a separate lexical comparison
checked that C tokens were unchanged, excluding comments and whitespace and the
intentional relocation of one test's source include. Numerical tests, installed
header checks and downstream consumers supplement that check. Formatting alone
does not establish numerical correctness or improve algorithmic performance.
