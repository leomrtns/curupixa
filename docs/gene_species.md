# gene_species.h — gene/species calculations
Explicit gene/species correspondence, reconciliation and paralogy-aware comparisons. This component includes phylogenetics.h.
Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`. [Read the actual public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h). Function contracts live in the headers; the sections below explain methods and assumptions.

| Public headers | Explanation |
| --- | --- |
| [taxon_map.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/taxon_map.h), [gene_species_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species_distances.h) | [Explicit correspondence and mapped comparisons](#explicit-taxon-mapping) |
| [reconciliation.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) | [Reconciliation at the supplied root](#reconciliation-at-a-supplied-root) |
| [reconciliation_roots.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation_roots.h) | [Two-pass all-root scores and selected-root mappings](#reconciliation-over-every-gene-root) |
| [paralog_quartets.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/paralog_quartets.h) | [Paralogy-aware quartet objective](#paralogy-aware-quartet-objective) |

The [fast DL/ILS alternatives](#fast-dlils-alternatives) use the same public `reconciliation.h`; the original fixed-root and all-root APIs remain available. [Minimum-cost DTL](phylogenetics.md#minimum-cost-dtl-alternative) belongs to the lower-level `dtl.h`, which this umbrella also includes.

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

## Fast DL/ILS alternatives
Include `<curupixa/reconciliation.h>` or the umbrella `<curupixa/gene_species.h>` and link `curupixa::gene_species`. `crpx_dli_species_new()` prepares an immutable rooted binary species snapshot; `crpx_dli_workspace_new()` creates mutable worker storage. Call `crpx_dli_evaluate()` with a gene-node-indexed tip map, a loss scope and these objects. Several gene copies may identify the same species tip. Labels and lengths are ignored. Species preparation can be shared between workers; each simultaneous evaluation needs its own workspace.

A logically rooted gene is scored only at its supplied root. A logically unrooted gene is scored at every edge, including pendant edges. An unrooted binary topology may have a degree-two storage root, which is suppressed, or a degree-three storage root, which remains an ordinary vertex. Other multifurcations and unary nodes return `CRPX_ERROR_UNSUPPORTED`; singleton genes are supported. No root or polytomy is silently chosen or resolved, and input trees are unchanged.

`crpx_dli_result` contains three complete records: `duplication`, `loss` and `ils`. Each records its own root endpoints and D/L/I scores. The duplication objective breaks duplication ties by loss, followed by edge IDs; the other objectives break ties by edge IDs. These records are independent optima. In particular the ILS optimum can have a different gene root from the DL optimum. Combining D from one record and I from another does not describe one reconciliation. `rootings` reports the number of candidates examined.

### Recurrence and lineage identity
For child component mappings $a,b$, let $m=\operatorname{LCA}(a,b)$ and $d=\mathbf{1}[m=a\ \mathrm{or}\ m=b]$. Combining their messages adds $d$ duplications and $h(a)+h(b)-2h(m)-2(1-d)$ losses, where $h$ is species depth. With `CRPX_RECONCILE_ALL_SPECIES`, losses use the full species topology below the family's mapped MRCA; species above that MRCA contribute no losses. With `CRPX_RECONCILE_REPRESENTED_SPECIES`, absent species are removed and unary paths contracted before counting depth. The original topology and node IDs remain available in the snapshot for mappings.

![Directional reconciliation: one downward pass and one complementary pass supply the two components at every candidate root edge](reconciliation-messages.svg)

This is the author's original biomcmc/genefam-dist downward/upward recurrence, expressed as directed component messages. The upward combination uses the parent-side and sister-side messages in place of the two children. Every directed component is evaluated once; joining the messages across each edge scores all rootings without constructing rerooted trees. The new evaluator replaces repeated public ancestor queries with constant-time Euler-tour range-minimum queries. It does not replace or remove `crpx_reconcile_lca()` or `crpx_reconcile_all_roots_into()`.

Let $N_g$ be gene-copy count, $N_r$ the number of distinct represented species, $D$ the duplication count, $L_r$ losses on the contracted represented species tree, and $P$ the sum of mapped gene-edge path lengths on that tree. There are $N_g-1-D$ gene speciations, so $L_r=P-2(N_g-1-D)$. Every one of the $2N_r-2$ edges below the represented MRCA is crossed at least once. Consequently the extra-lineage crossing count is $I=P-(2N_r-2)=L_r-2D+2(N_g-N_r)$. This establishes the leaf correction with paralogs and unequal gene/species leaf counts under this convention. It also holds for one represented species, where both sides are zero. Substituting the total species count for $N_r$, or full-tree losses for $L_r$, generally invalidates the identity. On an uncontracted tree the crossing formula subtracts the number of occupied species edges instead.

This ILS/ancestral-polymorphism score is combinatorial. It imposes no population sizes, coalescent likelihood or prior. With paralogs, it describes lineage crossings under the supplied LCA convention; it does not identify which observed discordances were biologically caused by duplication rather than ILS.

### Ownership, mappings and cost
Species preparation takes $O(S\log S)$ time and storage, using an Euler tour and a sparse range-minimum table. Evaluation takes $O(S+G)$ work and worker storage for $S$ species and $G$ gene vertices. The family-specific represented depths require two linear species sweeps. Validation and connectivity snapshots are included in evaluation; repeated calls retain capacities but still perform structural validation. No permanent fields or links are added to tree nodes. The saved benchmark reports preparation separately and includes complete API evaluation costs.

Mappings are optional caller-owned outputs. After success, query `crpx_dli_mapping_size()`, allocate that many node IDs only if needed, and call `crpx_dli_mapping()` with `CRPX_DLI_DUPLICATIONS`, `CRPX_DLI_LOSSES` or `CRPX_DLI_ILS`. Original gene IDs identify the mapped vertices. An unrooted degree-two storage root is reused as the virtual root; a degree-three storage root needs one extra entry at index `gene_nodes`. Mapping extraction is linear, does not allocate, and does not require the input trees or species snapshot to remain alive. A subsequent evaluation invalidates the preceding mapping preparation. Errors leave the result/output arrays unchanged and report a recoverable status through the diagnostic facility.

```c
/* species is rooted; gene's logical flag selects fixed-root or all-edge optimisation.
   tip_map has one entry per gene node, with species tip IDs at gene leaves. */
crpx_dli_species *prepared = NULL;
crpx_dli_workspace *worker = NULL;
crpx_dli_result result;
crpx_status status = crpx_dli_species_new(species, &prepared);
if (status == CRPX_OK) status = crpx_dli_workspace_new(&worker);
if (status == CRPX_OK)
  status = crpx_dli_evaluate(gene, prepared, tip_map,
                            CRPX_RECONCILE_REPRESENTED_SPECIES, worker, &result);
/* Inspect the three result records only when status == CRPX_OK. */
crpx_dli_workspace_free(worker);
crpx_dli_species_free(prepared);
```

The LCA event classification follows Zmasek and Eddy (2001), *A simple algorithm to infer gene duplication and speciation events on a gene tree*, Bioinformatics 17:821–828, doi:[10.1093/bioinformatics/17.9.821](https://doi.org/10.1093/bioinformatics/17.9.821). The lineage interpretation relates to Maddison (1997), *Gene trees in species trees*, Systematic Biology 46:523–536, doi:[10.1093/sysbio/46.3.523](https://doi.org/10.1093/sysbio/46.3.523). The Euler-tour LCA reduction is described by Bender and Farach-Colton (2000), *The LCA Problem Revisited*; this implementation uses a sparse table rather than their linear-space RMQ construction. The original directional implementation is Leonardo de Oliveira Martins's `topology_mrca.c`, preserved in [genefam-dist](https://github.com/leomrtns/genefam-dist/blob/1502602863eb4180f4114724506180d12632390c/lib/topology_mrca.c). [Reproducible benchmark and limitations](../benchmarks/reconciliation-alternatives/README.md).
