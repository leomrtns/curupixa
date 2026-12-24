# Gene and species trees

[Capability map](README.md) · Include [`<curupixa/gene_species.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h) and link `curupixa::gene_species`.

Each gene tip identifies one copy. Several copies can map to the same species. Prepare the species tree once and give each worker a workspace. The [complete example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) maps names, computes dSPR and searches gene roots.

| Topic | Methods |
| --- | --- |
| [Gene duplication, loss and ILS](reconciliation.md) | Map copies, prepare a species tree, score a fixed gene root or search all edges and extract mappings |
| [Distances and paralog quartets](paralogs.md) | Map both sides of gene splits to species and score candidates with missing taxa, aggregate family distances, compare mapped copies by RF, dSPR, assignment, path, branch and cophenetic scores, count tanglegram crossings and count quartet agreement across species |

For transfers, use the [DTL evaluator](dtl.md) in general phylogenetics. It uses the same tip map and minimises an explicit sum of event costs.

See the [migration guide](developer.md#guenomu-and-genefam-dist-algorithms) for the corresponding guenomu and genefam-dist routines.

The original split comparisons and reconciliation recurrences come from `guenomu/src/topology_splitset.c`, `guenomu/src/topology_mrca.c` and their successors in `genefam-dist/lib/`. The adapted sources retain the author’s attribution and MIT licence.
