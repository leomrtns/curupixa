# Runtime

[Capability map](README.md) · Include [`<curupixa/global/global_variable.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h) and link `curupixa::runtime`.

Use `crpx_global_t` to share a logger or use the context generator. The [portable streams](probability.md#random-streams-and-reproducibility) keep state in the caller. For storing keys see [hash tables](containers.md#hash-tables).

| Topic | Methods |
| --- | --- |
| [Context and logging](context.md) | Initialise a context, bind diagnostics, manage memory and handle errors from concurrent workers |
| [Random generators, hashes and bits](generators.md) | Choose a generator, assign streams to workers, hash keys, manipulate bits and measure elapsed time |
