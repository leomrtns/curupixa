# Gene and species trees

[Capability map](README.md) · Include [`<curupixa/gene_species.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h) and link `curupixa::gene_species`.

A gene family can contain several copies of a gene in one species and none in another. Start by mapping each gene tip to the species it came from. Then compare the trees directly or count evolutionary events that explain their differences. The [complete example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) maps names, estimates the subtree prune and regraft distance and searches for a gene root.

| Topic | Methods |
| --- | --- |
| [Gene duplication, loss and ILS](reconciliation.md) | Count duplications, losses and extra lineages associated with incomplete lineage sorting (ILS). Choose how to count missing species. Retrieve the best or near-optimal gene roots, their mappings and per-branch lineage counts. |
| [Distances and paralog quartets](paralogs.md) | Compare gene copies or project gene splits onto species, account for missing taxa, combine distances across families, count tanglegram crossings and score agreement on sets of four species. |

To include horizontal gene transfer, use [duplication, transfer and loss (DTL) reconciliation](dtl.md) in general phylogenetics. It uses the same tip map and minimises an explicit sum of event costs.

See the [migration guide](developer.md#guenomu-and-genefam-dist-algorithms) for the corresponding guenomu and genefam-dist routines.

The original split comparisons and reconciliation recurrences come from `guenomu/src/topology_splitset.c`, `guenomu/src/topology_mrca.c` and their successors in `genefam-dist/lib/`. The adapted sources retain the author’s attribution and MIT licence.
