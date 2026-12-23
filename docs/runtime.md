# Runtime

[Capability map](README.md) · Include [`<curupixa/global/global_variable.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h) and link `curupixa::runtime`.

Use `crpx_global_t` for shared logging or a context generator. For permutations and randomised sequences, also include `<curupixa/index_arrangement.h>` or `<curupixa/quasi_random.h>` respectively. The [portable streams](probability.md#random-streams-and-reproducibility) keep state in the caller. For hashes and storing keys see [Core containers](containers.md#hash-tables).

| Topic | Methods |
| --- | --- |
| [Context and logging](context.md) | Initialise a context, bind diagnostics, manage memory and handle errors from concurrent workers |
| [Random generators, iterators and bits](generators.md) | Choose a generator, assign streams to workers, enumerate subsets, manipulate bits and measure elapsed time |
