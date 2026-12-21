# gene_species.h — gene/species calculations
Explicit gene/species correspondence, reconciliation and paralogy-aware comparisons. This component includes phylogenetics.h.
Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`. [Read the actual public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h). Function contracts live in the headers; the sections below explain methods and assumptions.

| Public headers | Explanation |
| --- | --- |
| [taxon_map.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/taxon_map.h), [gene_species_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species_distances.h) | [Explicit correspondence and mapped comparisons](#explicit-taxon-mapping) |
| [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | [Reconciliation at the supplied root](#reconciliation-at-a-supplied-root) |
| [reconciliation_roots.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation_roots.h) | [Two-pass all-root scores and selected-root mappings](#reconciliation-over-every-gene-root) |
| [paralog_quartets.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/paralog_quartets.h) | [Paralogy-aware quartet objective](#paralogy-aware-quartet-objective) |

## Cladistic distances and reconciliation
These modules adapt the reusable split-pruning and reconciliation algorithms in guenomu and the newer genefam-dist. Their data belong to analysis objects; the 12-byte connectivity node has no additional fields. Include only the public headers required by the application:
```c
#include <curupixa/spr_distance.h>
#include <curupixa/reconciliation_roots.h>
#include <curupixa/taxon_map.h>
```
The [complete example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) shows ownership, explicit mapping, distances and root optimisation. The headers also work through `add_subdirectory()` using the unprefixed spelling, such as `#include <spr_distance.h>`.
### Explicit taxon mapping
`crpx_gene_species_map_labels()` matches whole labels or one zero-based delimited field exactly and case-sensitively. For `Homo_sapiens|copy7`, delimiter `'|'` and field `0` select `Homo_sapiens`. Delimiter zero requires field zero and matches the whole label. Duplicate species tip names, empty fields and unmatched names return errors. On failure the caller's output map remains unchanged. On success internal gene entries contain `CRPX_NODE_NONE`; leaf entries identify species node IDs.

Applications can also construct this map themselves, for example from an annotation table. Each map must have one entry per gene node. Curupixa deliberately replaces the old case-insensitive longest-substring name guessing with explicit fields or caller-supplied identities. Species with overlapping names consequently cannot acquire silent accidental matches.
### Reconciliation at a supplied root
`reconciliation.h` provides `crpx_reconcile_lca()` for rooted, strictly binary gene and species trees. Its result owns the LCA map and per-species lineage counts, plus duplication, loss and extra-lineage totals. It uses the full species tree, within the gene family's mapped MRCA. It remains useful when the gene root is known or the downstream application needs the mapped nodes and lineage counts.
### Reconciliation over every gene root
`ancestry_index.h` provides an immutable connectivity snapshot with binary-lifting LCA queries. Building costs $O(S\log S)$ time/storage; each LCA costs $O(\log S)$. This replaces the reference's quadratic MRCA cache. The snapshot owns all its arrays, holds no tree pointer, and can be shared read-only among workers. Rebuild it after changing species connectivity; node IDs in maps must refer to the same snapshot. Labels and branch lengths do not affect it.

`crpx_reconcile_all_roots()` scores every edge of an unrooted binary gene tree using two directional message passes. Supply binary storage with a degree-two root, regardless of its logical rootedness: the function suppresses its artificial root and bridges the two children. It considers each original edge of that unrooted topology once, including terminal edges. Endpoints retain original gene node IDs; the bridge has the original root's children as endpoints. It returns scores rather than changing or allocating a rerooted tree. A single-tip gene has one degenerate zero-score candidate with both endpoints `CRPX_NODE_NONE`.

Choose the loss convention explicitly:
- `CRPX_RECONCILE_ALL_SPECIES` counts losses along the full species tree below the family's MRCA.
- `CRPX_RECONCILE_REPRESENTED_SPECIES` suppresses absent species and the resulting unary paths, reproducing the historical family-specific convention.

Extra lineages always use the represented-species convention and the legacy identity
$$
C = L_{\mathrm{represented}} - 2D + 2(n_{\mathrm{gene\ tips}}-n_{\mathrm{represented\ species}}).
$$
The candidate array reports all three scores together. `crpx_root_reconciliations_minima()` returns three **indices**, one for each objective. These indices can identify different rootings; combining the three minimum values does not describe a single reconciled tree. Choose an actual candidate when applying a weighted or joint objective. Polytomous reconciliation and dated transfers require a separately specified biological model and currently return `UNSUPPORTED` for these binary routines.

After building the reusable species index, all-root scoring uses $O(S+G\log S)$ work and $O(S+G)$ temporary storage. Result arrays own their scores and retain neither inputs nor the index. Independent calls can share the index and input trees while using ordinary separate results; no shared mutable reconciliation state exists.
### Other reusable material and boundaries
| Reference material | Curupixa position |
| --- | --- |
| guenomu/genefam splitsets, RF, assignment, dSPR, MRCA and reconciliation | Covered by the modules above, with explicit mapping and separate analysis ownership. |
| guenomu branch-integrated likelihood, patterns and phylogeny buffers | Redesigned as arbitrary-state character/model/likelihood objects; see [character analysis](phylogenetics.md#likelihood-and-parsimony) and the [reference likelihood audit](phylogenetics.md#likelihood-reference-audit). |
| Tree parsing, collections, distance construction, RNG, distributions, histograms and assignment | Already represented by independent curupixa modules; see the [migration inventory](developer.md#migration-coverage). |
| Tree-sample consensus/support, credible-set summaries and indexed collection deduplication | Implemented in general phylogenetics; see the summary and representative interfaces in phylogenetics.h. Fitted generative sampling is in inference.h. |
| guenomu chain proposals, checkpoint layout, control parser and posterior hierarchy | Application-specific. A future reusable sampler or proposal layer should define its own state and callback contracts rather than attaching chain fields to trees. |

The local reference source files are `guenomu/src/topology_splitset.c`, `guenomu/src/topology_mrca.c` and their newer `genefam-dist/lib/` counterparts. Original authorship remains in the adapted files; the author has authorised MIT relicensing of these contributions. The implementations operate on the curupixa backbone and retain no dependency on either reference software.

## Comparison and inference interfaces
The [library organisation](developer.md#library-organisation) describes linking and dependencies. This guide distinguishes the calculations implemented in this branch from the searches and probability models using them. All new APIs use explicit inputs and return recoverable statuses. Public result arrays are owned or borrowed as specified in their headers; no analysis buffers are attached to ordinary trees.
### Paralogy-aware quartet objective
`crpx_paralog_quartets_new()` accepts a rooted binary gene tree, an explicit gene-copy-to-species map and caller-supplied duplication/speciation tags. Speciation tags must separate disjoint species sets. Eligible quartets contain four distinct species and have speciation at every triple LCA. Records with the same species quartet and anchor LCA form one equivalence class. `crpx_paralog_quartets_score()` counts how many prepared classes agree with a candidate species-tree quartet index. Duplicated copies within one class contribute once; independently duplicated loci may contribute different classes. Absent species contribute no quartets.
This implements the per-locus objective in Definitions 1–5 of [Zhang et al. (2020)](https://doi.org/10.1093/molbev/msaa139), independently of rooting, tagging and species-tree search. Preparation explicitly enumerates gene-copy quartets and sorts eligible records. Candidate scoring is allocation-free and linear in the number of retained classes. This branch does not implement ASTRAL-Pro's constrained bipartition dynamic programme, search-space construction or automatic rooting/tagging. The [generic NNI optimiser](inference.md#independent-optimisation-and-acceptance) can use this objective, with a different search procedure.
### LCA reconciliation and selected-root mappings
`crpx_reconcile_lca()` returns the mapping and event counts for a fixed rooted gene tree. `crpx_reconcile_all_roots_into()` scores all edge rootings using two directional passes and reusable worker arrays. `crpx_reconcile_all_roots()` uses the same implementation as a one-off wrapper with an independently owned result. `crpx_reconciliation_root_mapping()` extracts mappings for a chosen scored edge without altering the original tree. The original artificial-root ID identifies the selected virtual root in that output.
The species tree is rooted and binary; these operations allow several gene copies per species. Losses can be counted against the full or represented species tree. Duplication, loss and extra-lineage minima remain independent: their best roots can differ. The legacy extra-lineage identity is applied to each candidate separately, using represented-species losses. These score conventions do not infer how many biological ILS events actually occurred.
### Validation
Tests check paralog equivalence classes and compare every selected-root LCA mapping against independent reconstruction and fixed-root reconciliation. Ordinary distances and the DTL recurrence are covered with their lower-level phylogenetics interfaces.
