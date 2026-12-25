# Runtime

[Capability map](README.md) · Include [`<curupixa/global/global_variable.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h) and link `curupixa::runtime`.

A Runtime context (`crpx_global_t`) groups a logger, a random number generator and a timer. Share a context when several workers need the same log destination. To reproduce simulations independently of thread scheduling, give each job its own [Core random stream](probability.md#random-streams-and-reproducibility).

Include `<curupixa/index_arrangement.h>` for permutations or `<curupixa/quasi_random.h>` for randomised sequences. For hashes and key storage see [Core containers](containers.md#hash-tables).

| Topic | Methods |
| --- | --- |
| [Context and logging](context.md) | Initialise a context, route diagnostics to the logger, manage memory and handle errors from concurrent workers |
| [Random generators, iterators and bits](generators.md) | Choose a generator, assign streams to workers, enumerate subsets, manipulate bits and measure elapsed time |
