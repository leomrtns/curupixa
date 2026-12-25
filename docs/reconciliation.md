# Gene duplication, loss and ILS

[Gene and species trees](gene_species.md) · Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Map copies](#explicit-taxon-mapping) | [taxon_map.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/taxon_map.h) | `crpx_gene_species_map_labels()` |
| [Optimise DL and ILS](#dlils-reconciliation) · [Many families](#several-gene-families) | [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | `crpx_dli_species_new()`, `crpx_dli_reconcile()`, `crpx_dli_reconcile_batch()` |
| [Inspect every root](#complete-root-scores-and-arbitrary-mappings) | [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | `crpx_dli_reconcile_all_roots()`, `crpx_dli_get_root_mapping()` |
| [Per-node counts](#detailed-fixed-root-results) | [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | `crpx_dli_reconcile_detailed()` |
| [Optimise DTL](dtl.md) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_reconcile()` |

## Explicit taxon mapping

`crpx_gene_species_map_labels()` matches whole labels or one zero-based delimited field exactly and case-sensitively. For `Homo_sapiens|copy7`, delimiter `'|'` and field `0` select `Homo_sapiens`. Delimiter zero requires field zero and matches the whole label. Duplicate species tip names, empty fields and unmatched names return errors. On failure the caller's output map remains unchanged. On success internal gene entries contain `CRPX_NODE_NONE`; leaf entries identify species node IDs.

To construct the map from an annotation table, allocate one entry per gene node and fill each tip entry with the corresponding species node ID. Use exact identifiers to distinguish species whose names overlap.

## DL/ILS reconciliation

Include `<curupixa/reconciliation.h>` or the umbrella `<curupixa/gene_species.h>` and link `curupixa::gene_species`. `crpx_dli_species_new()` prepares an immutable rooted binary species snapshot; `crpx_dli_workspace_new()` creates mutable worker storage. Call `crpx_dli_reconcile()` with a gene-node-indexed tip map, a loss scope and these objects. Several gene copies may identify the same species tip. Labels and lengths are ignored. Species preparation can be shared between workers; each simultaneous evaluation needs its own workspace.

A logically rooted gene is scored only at its supplied root. A logically unrooted gene is scored at every edge, including pendant edges. An unrooted binary topology may have a degree-two storage root, which is suppressed, or a degree-three storage root, which remains an ordinary vertex. Other multifurcations and unary nodes return `CRPX_ERROR_UNSUPPORTED`; singleton genes are supported.

`crpx_dli_result` contains three complete records: `duplication`, `loss` and `ils`. Each records its own root endpoints and D/L/I scores. The duplication objective breaks duplication ties by loss, followed by edge IDs; the other objectives break ties by edge IDs.

The ILS optimum can have a different gene root from the DL optimum. To report one reconciliation, read all three counts from the same record. `rootings` reports the number of candidates examined.

```c
#include <curupixa/gene_species.h>

crpx_status score_family (const crpx_tree *gene, const crpx_tree *species,
                         const crpx_node_id *tip_map, crpx_dli_result *out)
{
  /* species is rooted; gene's logical flag selects fixed-root or all-edge optimisation.
     tip_map has one entry per gene node, with species tip IDs at gene leaves. */
  crpx_dli_species *prepared = NULL;
  crpx_dli_workspace *worker = NULL;
  crpx_status status = crpx_dli_species_new(species, &prepared);
  if (status == CRPX_OK) status = crpx_dli_workspace_new(&worker);
  if (status == CRPX_OK)
    status = crpx_dli_reconcile(gene, prepared, tip_map,
                              CRPX_DLI_REPRESENTED_SPECIES, worker, out);
  /* Inspect the three result records only when status == CRPX_OK. */
  crpx_dli_workspace_free(worker);
  crpx_dli_species_free(prepared);
  return status;
}
```

For a representative 500-tip paralogous family, prepared DLI took 27 µs at the supplied root and 58 µs over all roots, versus 46 µs and 80 µs in the preserved benchmark. The [saved experiment](https://github.com/leomrtns/curupixa/blob/main/benchmarks/reconciliation-alternatives/README.md) includes other shapes, repeated runs and memory costs.

### Several gene families

Use `crpx_dli_reconcile_batch()` to score many families against one species preparation. The [default block size](performance.md#scheduling-small-jobs) uses the first gene as a size estimate. For highly variable families, set `block_size = 1` to distribute individual jobs. Each `maps[i]` uses the node IDs of `genes[i]`. A batch may mix rooted and unrooted binary genes, paralogs and different sets of represented species. The same loss scope applies throughout. Each family costs the same as one scalar reconciliation and each worker needs enough space for the largest family it processes.

```c
#include <curupixa/gene_species.h>

crpx_status score_families (const crpx_dli_species *species, const crpx_tree *const *genes,
                            const crpx_node_id *const *maps, size_t count,
                            crpx_dli_result *scores, crpx_status *statuses)
{
  /* The budget includes the caller. A serial build needs just one workspace. */
  crpx_execution_options options = {.threads = 4};
  crpx_dli_workspace *work[4] = {NULL};
  unsigned slots = crpx_batch_workers (count, &options);
  crpx_status status = CRPX_OK;
  for (unsigned i = 0; i < slots && status == CRPX_OK; ++i)
    status = crpx_dli_workspace_new (&work[i]);
  if (status == CRPX_OK)
    status = crpx_dli_reconcile_batch (species, genes, maps, count, CRPX_DLI_REPRESENTED_SPECIES,
                                       work, slots, scores, &options, statuses);
  /* Repeated batches can reuse work and species before this cleanup. */
  for (unsigned i = 0; i < slots; ++i) crpx_dli_workspace_free (work[i]);
  return status;
}
```

Allocate `count` results and optionally `count` statuses. A setup failure leaves both arrays untouched. Once scoring starts, every family runs and the call returns the first failure in input order. For each `statuses[i] == CRPX_OK`, read, for example, `scores[i].ils.extra_lineages` for the ILS optimum. A failed family leaves its result unchanged. Pass `NULL` for the execution options to run serially.

Reserve each workspace exclusively until return. The batch invalidates mapping queries on its worker slots. To recover a mapping for a selected family, call `crpx_dli_reconcile()` on that family and then `crpx_dli_get_mapping()`.

### Recurrence and lineage identity

For child component mappings $a,b$, let $m=\mathrm{LCA}(a,b)$ and $d=\mathbf{1}[m=a\ \mathrm{or}\ m=b]$. Combining their messages adds $d$ duplications and $h(a)+h(b)-2h(m)-2(1-d)$ losses, where $h$ is species depth. With `CRPX_DLI_ALL_SPECIES`, losses use the full species topology below the family's mapped MRCA; species above that MRCA contribute no losses. With `CRPX_DLI_REPRESENTED_SPECIES`, absent species are removed and unary paths contracted before counting depth. The original topology and node IDs remain available in the snapshot for mappings.

![Directional reconciliation: one downward pass and one complementary pass supply the two components at every candidate root edge](reconciliation-messages.svg)

The two passes follow the recurrence in biomcmc and genefam-dist. The upward combination uses the parent-side and sister-side messages in place of the two children. Every directed component is evaluated once; joining the messages across each edge scores all rootings without constructing rerooted trees. The prepared species index answers each LCA query in constant time using range minima over an Euler tour.

Let $N_g$ be gene-copy count, $N_r$ the number of distinct represented species, $D$ the duplication count, $L_r$ losses on the contracted represented species tree, and $P$ the sum of mapped gene-edge path lengths on that tree. There are $N_g-1-D$ gene speciations, so $L_r=P-2(N_g-1-D)$.

Every one of the $2N_r-2$ edges below the represented MRCA is crossed at least once. Consequently the extra-lineage crossing count is $I=P-(2N_r-2)=L_r-2D+2(N_g-N_r)$.

The leaf correction holds for paralogs and unequal gene and species counts. It also holds for one represented species, where both sides are zero. Substituting the total species count for $N_r$, or full-tree losses for $L_r$, generally invalidates the identity. On an uncontracted tree the crossing formula subtracts the number of occupied species edges instead.

With paralogs, the ILS score counts extra lineages under the stated LCA mapping. Inferring whether duplication or ancestral polymorphism caused an observed discordance requires additional evidence.

### Ownership, mappings and cost

For the lineage correction with paralogs, examples of tied root scores and comparisons with earlier implementations, see [directional reconciliation](tree-algorithms.md#directional-reconciliation).

The default species preparation takes $O(S\log S)$ time and storage, using an Euler tour and a sparse range-minimum table. Evaluation takes $O(S+G)$ work and worker storage for $S$ species and $G$ gene vertices. The family-specific represented depths require two linear species sweeps. Validation and connectivity snapshots are included in evaluation; repeated calls retain capacities but still perform structural validation. No permanent fields or links are added to tree nodes. The saved benchmark reports preparation separately and includes complete API evaluation costs.

When a program already owns an immutable ancestry index, `crpx_dli_species_new_from_index()` reuses it with $O(S)$ owned auxiliary storage and $O(\log S)$ LCA queries. Its reconciliation cost is $O(S+G\log S)$, and the borrowed index must outlive the DLI preparation. Storage measurements exclude the borrowed index.

Mappings are optional caller-owned outputs. After success, query `crpx_dli_mapping_size()`, allocate that many node IDs only if needed, and call `crpx_dli_get_mapping()` with `CRPX_DLI_DUPLICATIONS`, `CRPX_DLI_LOSSES` or `CRPX_DLI_ILS`. Original gene IDs identify the mapped vertices. An unrooted degree-two storage root is reused as the virtual root; a degree-three storage root needs one extra entry at index `gene_nodes`. Mapping extraction is linear, does not allocate, and does not require the input trees or species snapshot to remain alive. A subsequent evaluation invalidates the preceding mapping preparation. Errors leave the result/output arrays unchanged and report a recoverable status through the diagnostic facility.

## Complete root scores and arbitrary mappings

`crpx_dli_reconcile_all_roots()` uses the same prepared species and worker types as `crpx_dli_reconcile()`. It deliberately examines every edge even if the gene is logically rooted, emitting a warning when it ignores the supplied biological root. It never changes either input. The returned `const crpx_dli_root_scores *` is a borrowed workspace view: `count` and `scores` describe every candidate; `best` contains the same independent optimum records as the main API. Keep each candidate's D/L/I counts together when defining another joint objective.

Complete-vector storage is allocated only when this operation is requested, retained for reuse, and released by `crpx_dli_workspace_clear()` or `free()`. The view becomes invalid at the next reconciliation, clear or free; do not free it yourself. Singleton genes return one record `(tip,NONE)` with zero scores. Binary degree-two and unrooted degree-three storage roots are supported. Other multifurcations require a specified biological model and return `UNSUPPORTED`.

`crpx_dli_get_root_mapping()` accepts an edge from this view and writes its species-node mapping into caller-owned storage. You can query any candidate edge. The virtual-root convention, capacity query and original gene-node identities are the same as `crpx_dli_get_mapping()`. No input tree or species-snapshot pointer survives reconciliation, so copied mappings and result records are independent of their input lifetimes. Changing a tree's connectivity or interpretation requires another reconciliation.

## Detailed fixed-root results

Choose `crpx_dli_reconcile_detailed()` when you need per-node duplication flags/loss counts and per-species lineage counts, or a one-off calculation with lower retained memory. Both inputs must be rooted and binary. This stateless interface returns an owned `crpx_dli_details`, released with `crpx_dli_details_free()`. Its mapping and arrays are borrowed from that result until destruction. The `crpx_dli_details_*()` accessors expose totals, node mappings, duplication flags, node losses and species-edge lineage counts.

This method uses full-species losses and explicit edge crossings below the mapped gene root. Its extra-lineage count includes occupied unary paths through unrepresented species, so it can differ from the prepared API's contracted represented-species ILS convention. This distinction is a scientific use case, not merely a speed difference. On the saved 500-tip corpus its working heap was about 36 kB versus 136 kB for prepared fixed-root DLI, which retains a species index and reusable buffers. Prepared DLI remains the recommended repeated-scoring interface; minimum-only prepared DLI used less working heap than the removed all-root implementation; a complete vector adds storage. Reusing an existing ancestry index can reduce preparation memory.

## References

- Zmasek and Eddy (2001), *A simple algorithm to infer gene duplication and speciation events on a gene tree*, Bioinformatics 17:821–828, doi:[10.1093/bioinformatics/17.9.821](https://doi.org/10.1093/bioinformatics/17.9.821): LCA duplication/speciation classification.
- Maddison (1997), *Gene trees in species trees*, Systematic Biology 46:523–536, doi:[10.1093/sysbio/46.3.523](https://doi.org/10.1093/sysbio/46.3.523): gene lineages within species histories.
- Bender and Farach-Colton (2000), *The LCA Problem Revisited*: Euler-tour reduction of LCA to RMQ. Curupixa uses a sparse table, rather than their linear-space RMQ construction.
- Leonardo de Oliveira Martins, [genefam-dist `topology_mrca.c`](https://github.com/leomrtns/genefam-dist/blob/1502602863eb4180f4114724506180d12632390c/lib/topology_mrca.c), and earlier biomcmc/guenomu versions: downward/upward reconciliation recurrence and independent root minima.
- [SIAM J. Comput. (2000)](https://doi.org/10.1137/S0097539798343362) and [IEEE/ACM TCBB (2010)](https://doi.org/10.1109/TCBB.2010.14): original DL reconciliation/loss-counting references retained from the author's implementation.
- [PLoS Comput. Biol. (2009)](https://doi.org/10.1371/journal.pcbi.1000501) and [Mol. Phylogenet. Evol. (1997)](https://doi.org/10.1006/mpev.1997.0434): original deep-coalescence/ancestral-polymorphism references. The represented-species identity used here is derived above.
- Zhang et al. (2020), doi:[10.1093/molbev/msaa139](https://doi.org/10.1093/molbev/msaa139): the paralogy-aware quartet objective; Curupixa does not implement the complete ASTRAL-Pro search.
