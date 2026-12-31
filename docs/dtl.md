# Duplication, transfer and loss

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

A gene family can disagree with its species tree through gene duplication, horizontal transfer between lineages or loss of copies. To find the least costly explanation, supply costs for these three events (DTL) and a rooted binary species tree. Use one entry per gene node in the mapping array. At each gene tip, enter the corresponding species tip ID. For [mapping by label](reconciliation.md#explicit-taxon-mapping) use the gene and species trees library.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Minimise event cost](#dtl-reconciliation) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_species_new()`, `crpx_dtl_reconcile()` |
| [Trace one solution](#optional-best-mappings) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_mapping_size()`, `crpx_dtl_get_mapping()` |
| [Sum fixed-root histories](#fixed-root-log-partition) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_log_partition()` |

## DTL reconciliation

`crpx_dtl_reconcile()` minimises the total cost of duplication, transfer and loss. Each event has a finite non-negative cost. Several gene tips can map to one species. Use a rooted binary species tree. For repeated scoring, keep the immutable `crpx_dtl_species` preparation and give each worker its own `crpx_dtl_workspace`.

For a rooted gene tree the calculation uses its supplied root. For an unrooted gene tree it examines every edge and reuses calculations for each direction. A binary unrooted topology can have a degree-two or degree-three storage root. Singleton genes are supported. Other multifurcations and unary nodes return `CRPX_ERROR_UNSUPPORTED`. Branch lengths do not affect event costs. To constrain transfers by time, pass an age per species node to `crpx_dtl_species_new()`. Tip ages must be zero, each parent must be older than its children and `origin_age` must exceed the root age. Pass `NULL` for the ages to use the undated calculation.

```c
#include <curupixa/phylogenetics.h>

crpx_status score_dtl (const crpx_tree *gene, const crpx_tree *species, const crpx_node_id *tip_map,
                       crpx_dtl_result *result)
{
  crpx_dtl_species *prepared = NULL;
  crpx_dtl_workspace *worker = NULL;
  crpx_dtl_costs costs = {2.0, 3.0, 1.0}; /* duplication, transfer, loss */
  crpx_status status = crpx_dtl_species_new (species, NULL, 0, &prepared); /* undated */
  if (status == CRPX_OK) status = crpx_dtl_workspace_new (&worker);
  if (status == CRPX_OK)
    status = crpx_dtl_reconcile (gene, prepared, tip_map, &costs, worker, result);
  /* On success the caller keeps result->cost, counts and the optimal root. */
  crpx_dtl_workspace_free (worker);
  crpx_dtl_species_free (prepared);
  return status;
}
```

### Event space and optimisation

Consider a gene lineage entering a branch of the species tree. At speciation the two gene descendants can follow the two descendant species. If only one descendant survives, count a loss on the other branch. A duplication leaves two gene descendants in the same species. After a transfer one descendant stays in the donor species and the other enters a recipient.

For each part of the gene tree below a directed edge, store the minimum cost of explaining its descendants starting in each possible species branch. In the undated calculation, transfer recipients can be any species branches that are neither ancestors nor descendants of the donor and differ from it. With dates, split species branches into segments at every distinct divergence age. A transfer must join two distinct branches during the same open interval between ages.

Every duplication or transfer must correspond to an observed branching in the gene tree. This excludes hidden duplications with extinct descendants and chains of transfers and losses along a single gene edge. The minimum is exact within this set of histories. An undated solution may lack a globally consistent chronology.

In an undated tree, all eligible recipients for a donor lie in sibling subtrees along its path to the root. First compute the best recipient in each subtree. In a second pass from root to tips, combine the best value from the sibling subtree with the best value inherited from above. This gives all donor minima in linear time for a given gene component. With dates, keep the two lowest values in each time interval so that the donor itself can be excluded.

Two passes over the gene tree provide a cost for each direction along every edge. Reusing these costs across all possible gene roots requires $O(GK)$ work and storage for $G$ gene vertices and $K$ possible species branches or dated segments. Read $K$ with `crpx_dtl_species_states()`. Splitting branches at divergence ages can make $K$ substantially larger than the number of species nodes. Each cell stores a double. Additional storage is $O(G+K)$. The [reconciliation measurements](tree-algorithms.md#measured-effect-of-reuse) distinguish the savings from reusing recipient minima and those from reusing the calculations across gene roots.

The history begins at the top of the species root stem. Losses before the gene root contribute to the score. Even if the selected history contains no transfers, this can give a higher cost than a duplication and loss calculation starting at the family’s most recent common ancestor. When histories tie, the first one visited determines the event counts.

Read `cost` and `counts` from `crpx_dtl_result`. For costs 2, 3 and 1, one duplication, one transfer and two losses give a score of 7. All counts refer to the same optimum. Read `rootings` for the number of root positions considered. The fields `first` and `second` identify the chosen edge endpoints for an unrooted gene tree. For a fixed root or singleton they hold the root or tip ID and `CRPX_NODE_NONE`. The input trees stay unchanged. Errors leave the result unchanged and invalidate earlier mappings.

### Optional best mappings

For a mapping, query `crpx_dtl_mapping_size()` after success, allocate that many entries and call `crpx_dtl_get_mapping()` with an optional counts output (or `NULL`). Entries use original gene IDs and identify event, species branch and transfer recipient. For an unrooted gene tree, the optimal edge needs a root ID. As in [reconciliation without transfers](reconciliation.md#ownership-mappings-and-cost), reuse the suppressed degree-two root ID or append one entry for a degree-three storage root.

To recover the chosen events, the implementation repeats the comparisons using the stored costs in $O(GK)$ work. Keep the species preparation alive while extracting mappings. The input gene tree and tip map can be released after reconciliation. Call `crpx_dtl_workspace_clear()` to release retained buffers between analyses. Use `crpx_dtl_species_storage_size()` and `crpx_dtl_workspace_storage_size()` for storage in bytes.

The [saved benchmark](https://github.com/leomrtns/curupixa/blob/main/tools/benchmarks/reconciliation-alternatives/README.md) compares minimum costs with explicit rerooting and the original recurrence that examined every possible recipient. Tests include paralogs and missing species. The current implementation uses recipient minima for optimisation and sums over recipients for the partition below.

### Fixed-root log partition

To compare the weight of one history with the combined weight of all histories, assign history $h$ with cost $C(h)$ the weight $\exp[-C(h)]$. For a supplied gene root, `crpx_dtl_log_partition()` returns $\log Z$, where

$$
Z = \sum_h \exp(-C(h)).
$$

The sum ranges over the finite histories described above. Supply a rooted gene tree. The calculation fixes the gene root at the supplied position. Reusing `crpx_dtl_workspace` for this sum invalidates any mapping prepared by a preceding reconciliation. Summing over all recipients costs at worst $O(GK^2)$ work and $O(GK)$ storage. Dated histories identify the time segment of each event. Changing the segmentation can change the partition, so this sum describes a discrete set of histories. Call `crpx_dtl_reconcile()` again if you need minimum-cost mappings after computing a partition.

For a conditional log probability of one optimal history see [inference.h](tree-search.md#conditional-dtl-history-probabilities).

## References

- Doyon, Scornavacca, Gorbunov, Szöllősi, Ranwez and Berry (2010), *An Efficient Algorithm for Gene/Species Trees Parsimonious Reconciliation with Losses, Duplications and Transfers*, WABI, describe dynamic programming for dated reconciliation. The event restrictions and origin convention used here are given above.
