# Duplication, transfer and loss

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Prepare a rooted species tree once. Supply an array indexed by gene node ID, with a species tip ID at each gene tip. [Label mapping and DL/ILS](gene_species.md) use the same correspondence convention.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Minimise event cost](#dtl-reconciliation) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_species_new()`, `crpx_dtl_reconcile()` |
| [Trace one solution](#optional-best-mappings) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_mapping_size()`, `crpx_dtl_get_mapping()` |
| [Sum fixed-root histories](#fixed-root-log-partition) | [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | `crpx_dtl_log_partition()` |

## DTL reconciliation

`crpx_dtl_reconcile()` minimises the total cost of duplication, transfer and loss. Each event has a finite non-negative cost. Several gene tips can map to one species. Use a rooted binary species tree. For repeated scoring, keep the immutable `crpx_dtl_species` preparation and give each worker its own `crpx_dtl_workspace`.

For a rooted gene tree the calculation uses its supplied root. For an unrooted gene tree it examines every edge and reuses calculations for each direction. A binary unrooted topology can have a degree-two or degree-three storage root. Singleton genes are supported. Other multifurcations and unary nodes return `CRPX_ERROR_UNSUPPORTED`. The score counts events independently of branch lengths. To constrain transfers by time, supply species ages consistent with strict ancestry and contemporaneous extant tips.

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

For a gene component $g$ entering species state $s$, the dynamic programme minimises the costs of speciation, duplication, transfer and descent with loss. A transfer combines one child continuing in $s$ and the other entering an admissible recipient. Undated recipients are incomparable species branches. Dated recipients lie in the same open time interval; species branches are sliced at species divergence ages. Each duplication/transfer consumes an observed gene branching. Hidden duplication subtrees and transfer-loss chains along an unsplit gene edge are excluded. The answer is exact within this specified finite event space, not a claim about every possible DTL convention. Undated solutions need not admit one globally consistent chronology. The finite-history log-partition calculation below uses exactly the same event restrictions.

For undated inputs, a recipient incomparable to $s$ lies in a sibling subtree of one of its ancestors. One subtree-minimum pass followed by one outside-minimum pass therefore gives the best recipient for every donor in linear work. For dated inputs, the two lowest values per interval give the best recipient other than the donor itself. This replaces a scan of all recipients at every cell. Two directional gene passes share the component calculations across all candidate roots. With $K$ prepared species states, work and storage are $O(GK)$; dated slicing can make $K$ substantially greater than the number of species nodes. Score cells retain doubles, with $O(G+K)$ auxiliary storage, rather than a traceback record at every cell.

The origin remains the top of the species root stem. Losses between that origin and the gene root are included, unlike LCA DL scores that start at the family's MRCA. Thus disabling transfers does not automatically make scores from these differently conditioned interfaces identical. Equal-cost histories retain a deterministic first-encountered tie; several optimal histories can have different event counts.

`crpx_dtl_result` returns one optimum's `cost`, `counts`, edge endpoints and candidate-root count together. The counts satisfy `cost = duplication_cost*D + transfer_cost*T + loss_cost*L`; they do not combine separate event-count minima. The original supplied/storage root is unchanged. Prepared species may be shared; every simultaneous evaluation requires its own workspace. Errors leave the caller's result unchanged and invalidate old traceback information.

### Optional best mappings

Only allocate a mapping array if needed: query `crpx_dtl_mapping_size()` after success, then call `crpx_dtl_get_mapping()` with an optional counts output (or `NULL`). Entries use original gene IDs and identify event, species branch and transfer recipient. The virtual-root convention matches the [DL/ILS alternative](gene_species.md#ownership-mappings-and-cost): reuse the suppressed degree-two root ID, or append one entry for a degree-three storage root. Choices are recomputed from the retained score rows in $O(GK)$ work, avoiding permanent per-cell traceback storage. Keep the prepared species snapshot alive until mapping extraction or the next evaluation/free; gene trees and tip-map arrays are not retained. One mutable workspace per worker is required.

- Doyon, Scornavacca, Gorbunov, Szöllősi, Ranwez and Berry (2010), *An Efficient Algorithm for Gene/Species Trees Parsimonious Reconciliation with Losses, Duplications and Transfers*, WABI, describe dated DTL dynamic programming. This implementation's directional sharing, recipient minima, event restrictions and origin convention are specified above. The [saved benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/reconciliation-alternatives/README.md) compares minimum costs with explicit rerooting and the original recipient-enumerating recurrence, including paralogs and missing species. The duplicated slower minimum-cost recurrence has been removed; the current workspace serves reconciliation, mapping and a separately named partition calculation.

### Fixed-root log partition

`crpx_dtl_log_partition()` returns $\log Z$, where
$$
Z = \sum_h \exp(-C(h)).
$$
The sum ranges over the finite histories described above. This API requires a rooted gene, evaluates that fixed input, and does not search root positions. It shares `crpx_dtl_workspace` capacity with reconciliation and invalidates its preceding mapping preparation. It retains double-valued cells without a per-cell traceback table. Its recipient-enumerating sum recurrence has worst-case $O(GK^2)$ work and $O(GK)$ storage. Dated histories distinguish event segments, rather than continuous event times; changing species slicing can change the partition. The finite partition is not a continuous-time birth–death likelihood. Call `crpx_dtl_reconcile()` again if you need minimum-cost mappings after computing a partition.

For a conditional log probability of one optimal history see [inference.h](inference.md#conditional-dtl-history-probabilities).
