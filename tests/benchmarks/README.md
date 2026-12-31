# Library benchmarks

These optional experiments measure Curupixá implementations. The saved inputs, timings and memory measurements are the evidence behind the results in the library manual. Correctness fixtures run with the [library tests](../). Short [API examples](../../examples/) show how to call the same functions.

| Comparison | Results and reproduction |
| --- | --- |
| Branch lengths in H-distance, quartet and cophenetic comparisons | [Accuracy, rankings, time and memory on 70S trees with 24–500 tips](branch-length-distances/) |
| Tree construction, traversal, SPR moves and distances in Curupixá and biomcmc-lib | [Results on 50- and 500-tip trees](tree-pairs-2026-12-21/REPORT.md) · [Driver and commands](tree-pairs-2026-12-21/native-library-comparison/) |
| Gene–species reconciliation across library revisions and against DynaDup | [Models, event counts, timings and replay commands](reconciliation-alternatives/) |
| Individual library operations | [Tree-distance kernels](../../docs/tree-algorithms.md#distance-kernel-experiments) · [Batch scheduling and compiler experiments](../../docs/performance.md) · [File compression](../../docs/files.md#codec-workers-and-memory) · [Numerics](../../docs/numerics.md) |

The C drivers in this directory have their measurements in the adjacent TSV files. The larger comparisons also preserve the software revisions, raw observations and commands used for the published tables. Historical records use the paths from the measured revision. For a new run, follow the current reproduction instructions and write to a separate output directory.
