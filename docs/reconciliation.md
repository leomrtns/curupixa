# Gene duplication, loss and ILS

[Gene and species trees](gene_species.md) · Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`.

Reconciliation maps a gene tree into a species tree. This gives a minimum number of gene duplications and losses (DL) under the ancestor mapping and a count of extra gene lineages associated with incomplete lineage sorting (ILS). On each occupied species branch, the ILS score counts every gene lineage beyond the first. The biological cause of an observed disagreement requires separate evidence. The prefix `dli` combines the three quantities.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Map copies](#explicit-taxon-mapping) | [taxon_map.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/taxon_map.h) | `crpx_gene_species_map_labels()` |
| [Optimise DL and ILS](#dlils-reconciliation) · [Many families](#several-gene-families) | [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | `crpx_dli_species_new ()`, `crpx_dli_reconcile ()`, `crpx_dli_reconcile_batch()` |
| [Inspect every root](#complete-root-scores-and-arbitrary-mappings) | [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | `crpx_dli_reconcile_all_roots()`, `crpx_dli_get_root_mapping()` |
| [Per-node counts](#detailed-fixed-root-results) | [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | `crpx_dli_reconcile_detailed()` |
| [Optimise duplications, transfers and losses (DTL)](dtl.md) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_reconcile()` |

## Explicit taxon mapping

`crpx_gene_species_map_labels()` matches whole labels or one zero-based delimited field exactly and case-sensitively. For `Homo_sapiens|copy7`, delimiter `'|'` and field `0` select `Homo_sapiens`. Delimiter zero requires field zero and matches the whole label. Duplicate species tip names, empty fields and unmatched names return errors. On failure the caller's output map remains unchanged. On success internal gene entries contain `CRPX_NODE_NONE` and leaf entries identify species node IDs.

To construct the map from an annotation table, allocate one entry per gene node and fill each tip entry with the corresponding species node ID. Use exact identifiers to distinguish species whose names overlap.

In the example, the two copies in species A share a gene ancestor mapped to A. The gene tree therefore requires one duplication. The species tree has no missing descendant and the two copies merge within A, so there are no losses or extra lineages.

```c
#include <curupixa/gene_species.h>
#include <inttypes.h>
#include <stdio.h>

int main (void)
{
  crpx_tree *gene = NULL, *species = NULL;
  crpx_dli_species *prepared = NULL;
  crpx_dli_workspace *work = NULL;
  crpx_dli_result scores;
  crpx_node_id map[5];  /* Three leaves and two internal nodes in this gene tree. */
  crpx_status s = crpx_tree_new_from_newick ("[&R] ((A_1,A_2),B_1);", &gene, NULL);
  if (!s) s = crpx_tree_new_from_newick ("[&R] (A,B);", &species, NULL);
  /* Use the part before the underscore as the species name. */
  if (!s) s = crpx_gene_species_map_labels (gene, species, '_', 0, map, 5);
  if (!s) s = crpx_dli_species_new (species, &prepared);
  if (!s) s = crpx_dli_workspace_new (&work);
  if (!s) s = crpx_dli_reconcile (gene, prepared, map, CRPX_DLI_REPRESENTED_SPECIES, work, &scores);
  if (!s) printf ("Duplications %" PRIu64 "\n", scores.duplication.duplications);
  crpx_dli_workspace_free (work);
  crpx_dli_species_free (prepared);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  return s != CRPX_OK;
}
```

## DL/ILS reconciliation

Use `crpx_dli_species_new()` to prepare an immutable copy of a rooted binary species tree. Share it among workers and create one mutable `crpx_dli_workspace` per worker. Call `crpx_dli_reconcile()` with the tip map and a rule for counting losses. Choose `CRPX_DLI_REPRESENTED_SPECIES` to remove species absent from the gene family before counting losses, or `CRPX_DLI_ALL_SPECIES` to retain them below the family's most recent common ancestor. After mapping, reconciliation uses the topology alone, independently of labels and lengths.

For a rooted gene tree the calculation uses its supplied root. For an unrooted gene tree it tests all possible root positions along edges, including terminal edges. An unrooted binary topology may have a degree-two storage root, which is suppressed, or a degree-three storage root, which remains an ordinary vertex. Other multifurcations and unary nodes return `CRPX_ERROR_UNSUPPORTED`. A gene tree with a single tip is valid.

The fields `duplication`, `loss` and `ils` in `crpx_dli_result` correspond to minimising duplications, losses and extra lineages respectively. Each record holds the chosen root and all three counts at that root. Among roots tied for duplications, choose one with fewest losses. Remaining ties and ties for the other objectives are resolved by the order of edge endpoint IDs.

The ILS optimum can have a different gene root from the DL optimum. To report one reconciliation, read all three counts from the same record. `rootings` reports the number of candidates examined.

```c
#include <curupixa/gene_species.h>

crpx_status score_family (const crpx_tree *gene, const crpx_tree *species,
                         const crpx_node_id *tip_map, crpx_dli_result *out)
{
  /* The species tree is rooted. Gene rootedness determines which edges to test.
     tip_map has one entry per gene node, with species tip IDs at gene leaves. */
  crpx_dli_species *prepared = NULL;
  crpx_dli_workspace *worker = NULL;
  crpx_status status = crpx_dli_species_new(species, &prepared);
  if (status == CRPX_OK) status = crpx_dli_workspace_new (&worker);
  if (status == CRPX_OK)
    status = crpx_dli_reconcile(gene, prepared, tip_map,
                              CRPX_DLI_REPRESENTED_SPECIES, worker, out);
  /* Inspect the three result records only when status == CRPX_OK. */
  crpx_dli_workspace_free (worker);
  crpx_dli_species_free (prepared);
  return status;
}
```

For a representative 500-tip paralogous family, prepared DLI took 27 µs at the supplied root and 58 µs over all roots, compared with 46 µs and 80 µs for the previous routines on the same inputs. The [saved experiment](https://github.com/leomrtns/curupixa/blob/main/benchmarks/reconciliation-alternatives/README.md) includes other shapes, repeated runs and memory costs.

### Several gene families

Use `crpx_dli_reconcile_batch()` to score many families against one species preparation. By default Curupixá estimates how many families to assign at a time from the [size of the first gene tree](performance.md#scheduling-small-jobs). For highly variable families, set `block_size = 1` to distribute individual jobs. Each `maps[i]` uses the node IDs of `genes[i]`. A batch may mix rooted and unrooted binary genes, paralogs and different sets of represented species. The same loss scope applies throughout. Each family costs the same as one scalar reconciliation and each worker needs enough space for the largest family it processes.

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

For a leaf use its mapped species. For an internal gene node whose two children map to species nodes $a,b$, let $m=\mathrm{LCA}(a,b)$ be their lowest common ancestor. Count one duplication ($d=1$) if $m=a$ or $m=b$, and a speciation ($d=0$) otherwise. With $h$ the depth in species edges, the number of losses added at this node is $h(a)+h(b)-2h(m)-2(1-d)$. A speciation accounts for the first edge towards each child without a loss.

For `CRPX_DLI_ALL_SPECIES` use the full species topology below the family's most recent common ancestor (MRCA). For `CRPX_DLI_REPRESENTED_SPECIES` remove absent species and contract paths with just one surviving child before counting depth. The original node IDs remain available for mappings.

![Directional reconciliation: one downward pass and one complementary pass supply the two components at every candidate root edge](reconciliation-messages.svg)

As in biomcmc and genefam-dist, summarise each side of a gene edge by its species mapping and accumulated counts. Start at the leaves and work towards the storage root. In the second pass, combine the summary from above the parent with that of the sibling subtree. Each direction along every edge now has a summary. Joining the two sides at each possible root gives all scores without rerooting the tree. The species index answers each lowest common ancestor query in constant time by finding a minimum depth between visits to the two nodes during a traversal of the species tree (an Euler tour).

Let $N_g$ be gene-copy count, $N_r$ the number of distinct represented species, $D$ the duplication count, $L_r$ losses on the contracted represented species tree, and $P$ the sum, over gene edges, of the numbers of species edges on the corresponding paths. There are $N_g-1-D$ gene speciations, so $L_r=P-2(N_g-1-D)$.

Every one of the $2N_r-2$ edges below the represented MRCA is crossed at least once. Consequently the extra-lineage crossing count is $I=P-(2N_r-2)=L_r-2D+2(N_g-N_r)$.

The correction term $2(N_g-N_r)$ holds for paralogs and unequal gene and species counts. It also holds for one represented species, where both sides are zero. Substituting the total species count for $N_r$, or full-tree losses for $L_r$, generally invalidates the identity. On an uncontracted tree the crossing formula subtracts the number of occupied species edges instead.

With paralogs, the ILS score counts extra lineages under the stated LCA mapping. Inferring whether duplication or ancestral polymorphism caused an observed discordance requires additional evidence.

### Ownership, mappings and cost

For the lineage correction with paralogs, examples of tied root scores and comparisons with earlier implementations, see [directional reconciliation](tree-algorithms.md#directional-reconciliation).

The default species preparation takes $O(S\log S)$ time and storage, for $S$ species vertices. It records an Euler tour and a table of minimum depths over intervals of lengths that are powers of two. Evaluation takes $O(S+G)$ work and worker storage for $S$ species and $G$ gene vertices. The family-specific represented depths require two linear species sweeps. Each evaluation validates the tree structure and copies its connections into reusable workspace arrays. Use `crpx_dli_species_storage_size()` and `crpx_dli_workspace_storage_size()` for storage in bytes. The saved benchmark reports preparation separately and includes complete API evaluation costs.

When a program already owns an immutable ancestry index, `crpx_dli_species_new_from_index()` reuses it with $O(S)$ owned auxiliary storage and $O(\log S)$ LCA queries. Its reconciliation cost is $O(S+G\log S)$, and the borrowed index must outlive the DLI preparation. Storage measurements exclude the borrowed index.

Mappings are optional caller-owned outputs. After success, query `crpx_dli_mapping_size()`, allocate that many node IDs only if needed, and call `crpx_dli_get_mapping()` with `CRPX_DLI_DUPLICATIONS`, `CRPX_DLI_LOSSES` or `CRPX_DLI_ILS`. Original gene IDs identify the mapped vertices. An unrooted degree-two storage root is reused as the virtual root. A degree-three storage root needs one extra entry at index `gene_nodes`. Extracting the mapping takes linear time and uses the existing buffers. You may release both trees and the species preparation before extraction. A subsequent evaluation invalidates the preceding mapping preparation. Errors leave the result/output arrays unchanged and report a recoverable status through the diagnostic facility.

## Complete root scores and arbitrary mappings

`crpx_dli_reconcile_all_roots()` uses the same prepared species and worker types as `crpx_dli_reconcile()`. It deliberately examines every edge even if the gene tree is logically rooted, emitting a warning when it ignores the supplied biological root. It never changes either input. The returned `const crpx_dli_root_scores *` is a borrowed view of the workspace. Its `count` and `scores` describe every candidate. Its `best` field contains the same independent optimum records as the main API. Keep each candidate's duplication, loss and extra-lineage counts together when defining another joint objective.

Storage for the full array of scores is allocated on the first request, retained for reuse and released by `crpx_dli_workspace_clear()` or `crpx_dli_workspace_free()`. Copy any needed entries before the next reconciliation or before clearing or freeing the workspace. Singleton genes return one record `(tip,NONE)` with zero scores. Binary degree-two and unrooted degree-three storage roots are supported. Other multifurcations require a specified biological model and return `CRPX_ERROR_UNSUPPORTED`.

`crpx_dli_get_root_mapping()` accepts an edge from this view and writes its species-node mapping into caller-owned storage. You can query any candidate edge. The virtual-root convention, capacity query and original gene-node identities are the same as `crpx_dli_get_mapping()`. No input tree or species-snapshot pointer survives reconciliation, so copied mappings and result records are independent of their input lifetimes. Changing a tree's connectivity or interpretation requires another reconciliation.

## Detailed fixed-root results

Choose `crpx_dli_reconcile_detailed()` when you need per-node duplication flags/loss counts and per-species lineage counts, or a one-off calculation with lower retained memory. Both inputs must be rooted and binary. This stateless interface returns an owned `crpx_dli_details`, released with `crpx_dli_details_free()`. Its mapping and arrays are borrowed from that result until destruction. Read the totals with `crpx_dli_details_duplications()`, `crpx_dli_details_losses()` and `crpx_dli_details_extra_lineages()`.

Use gene node IDs to index `crpx_dli_details_mapping()`, `crpx_dli_details_duplication_nodes()` and `crpx_dli_details_node_losses()`. Each array contains `crpx_dli_details_gene_nodes()` entries. For the number of lineages crossing each species edge, use `crpx_dli_details_species_lineages()`, indexed by the species node at the lower end of that edge.

This method uses full-species losses and explicit edge crossings below the mapped gene root. Its extra-lineage count includes occupied unary paths through unrepresented species, so it can differ from the prepared API's contracted represented-species ILS convention. On the saved 500-tip corpus its working heap was about 36 kB versus 136 kB for prepared fixed-root DLI, which retains a species index and reusable buffers. For repeated scoring, reuse a prepared species tree. Retaining only the three optima used less working memory than the previous implementation that retained every root. Requesting the full vector adds storage. Reusing an existing ancestry index can reduce preparation memory.

## References

- Zmasek and Eddy (2001), *A simple algorithm to infer gene duplication and speciation events on a gene tree*, Bioinformatics 17:821–828, doi:[10.1093/bioinformatics/17.9.821](https://doi.org/10.1093/bioinformatics/17.9.821) describe the lowest common ancestor rule for distinguishing duplications from speciations.
- Maddison (1997), *Gene trees in species trees*, Systematic Biology 46:523–536, doi:[10.1093/sysbio/46.3.523](https://doi.org/10.1093/sysbio/46.3.523) describes gene lineages within species histories.
- Bender and Farach-Colton (2000), *The LCA Problem Revisited*, reduce ancestor queries to range minima using an Euler tour. Curupixá uses a sparse table for these queries.
- Leonardo de Oliveira Martins, [genefam-dist `topology_mrca.c`](https://github.com/leomrtns/genefam-dist/blob/1502602863eb4180f4114724506180d12632390c/lib/topology_mrca.c), and earlier biomcmc/guenomu versions implement the two-pass calculation and independent root minima.
- [SIAM J. Comput. (2000)](https://doi.org/10.1137/S0097539798343362) and [IEEE/ACM TCBB (2010)](https://doi.org/10.1109/TCBB.2010.14) give the original duplication and loss counting methods cited in the implementation.
- [PLoS Comput. Biol. (2009)](https://doi.org/10.1371/journal.pcbi.1000501) and [Mol. Phylogenet. Evol. (1997)](https://doi.org/10.1006/mpev.1997.0434) discuss deep coalescence and ancestral polymorphism. The represented-species identity used here is derived above.
- Zhang et al. (2020), doi:[10.1093/molbev/msaa139](https://doi.org/10.1093/molbev/msaa139) describe the [ASTRAL-Pro quartet score](paralogs.md#paralogy-aware-quartet-objective) for genes with paralogs.
