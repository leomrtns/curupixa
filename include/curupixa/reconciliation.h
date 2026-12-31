/* Reimplementation of biomcmc-lib reconciliation (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file reconciliation.h
   \brief Reconcile DL/ILS at supplied or optimised gene roots with optional mappings. */
#ifndef CURUPIXA_RECONCILIATION_H
#define CURUPIXA_RECONCILIATION_H
#include "execution.h"
#include "ancestry_index.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum { CRPX_DLI_ALL_SPECIES, CRPX_DLI_REPRESENTED_SPECIES, CRPX_DLI_FROM_SPECIES_ROOT } crpx_dli_loss_scope;
/* Full-species lineages count every occupied edge below the family's common ancestor. */
typedef enum { CRPX_DLI_REPRESENTED_LINEAGES, CRPX_DLI_FULL_SPECIES_LINEAGES } crpx_dli_lineage_scope;
/* For a single root, full_losses start at the mapped family ancestor and species_root_losses at the
   species root. The two extra-lineage counts exclude unoccupied branches. Counts are in events. */
typedef struct {
  uint64_t duplications, represented_losses, full_losses, species_root_losses;
  uint64_t represented_extra_lineages, full_extra_lineages;
} crpx_dli_event_counts;
typedef struct {
  crpx_node_id first, second;
  uint64_t duplications, losses, extra_lineages;
} crpx_dli_root_score;
typedef struct {
  crpx_dli_root_score duplication, loss, ils; /* Separate optima; never combine these into a fictitious root. */
  size_t rootings;
} crpx_dli_result;
/* Borrowed worker-owned scores; invalidated by next reconciliation/free. Never free this view. */
typedef struct {
  size_t count;
  const crpx_dli_root_score *scores;
  crpx_dli_result best;
} crpx_dli_root_scores;

/* Recommended DL/ILS reconciliation. Species snapshots are immutable, own their connectivity and use Euler-tour RMQ for O(1) LCA queries
   with O(S log S) preparation/storage. LCA event classification: Zmasek and Eddy (2001), doi:10.1093/bioinformatics/17.9.821; directional
   traversal: Martins, biomcmc/genefam-dist topology_mrca.c. Rooted binary species are required; lengths and labels are ignored. */
typedef struct crpx_dli_species crpx_dli_species;
typedef struct crpx_dli_workspace crpx_dli_workspace;
typedef enum { CRPX_DLI_DUPLICATIONS, CRPX_DLI_LOSSES, CRPX_DLI_ILS } crpx_dli_objective;

crpx_status crpx_dli_species_new (const crpx_tree *species, crpx_dli_species **result);
/* Reuse an existing immutable ancestry index instead of allocating an RMQ table. This preserves the shared-index/lower-preparation-memory
   use case of the former all-root API. The borrowed index must outlive this species preparation; owned auxiliary storage is O(S), LCA
   queries O(log S), hence O(S+G log S) reconciliation. The default new() owns an independent RMQ snapshot and is recommended for
   throughput. */
crpx_status crpx_dli_species_new_from_index (const crpx_ancestry_index *index, crpx_dli_species **result);
void crpx_dli_species_free (crpx_dli_species *species);
size_t crpx_dli_species_storage_size (const crpx_dli_species *species);
crpx_status crpx_dli_workspace_new (crpx_dli_workspace **result);
void crpx_dli_workspace_clear (crpx_dli_workspace *workspace);
void crpx_dli_workspace_free (crpx_dli_workspace *workspace);
size_t crpx_dli_workspace_storage_size (const crpx_dli_workspace *workspace);
/* Rooted genes: score the supplied root only. Unrooted genes: score every edge with two message passes. Binary trees (including unrooted
   degree-three storage roots), singleton genes and paralogs are supported. Input trees are unchanged, no tree pointers are retained.
   Mapping is gene-node indexed, leaf entries only. ALL_SPECIES counts full-tree losses below the mapped root; REPRESENTED_SPECIES contracts
   absent/unary species branches. FROM_SPECIES_ROOT also counts losses above the family ancestor. Here ILS counts extra crossings on
   the represented tree. I=Lr-2D+2(Ng-Nr), where Nr counts distinct represented species. Ties
   use lexicographic edge endpoint IDs; duplication ties use losses next. O(S+G) evaluation, O(S+G) worker storage after preparation. One
   mutable workspace per worker; prepared species may be shared. Failure leaves result unchanged and invalidates mapping queries. */
crpx_status crpx_dli_reconcile (const crpx_tree *gene, const crpx_dli_species *species, const crpx_node_id *tip_map,
                                crpx_dli_loss_scope scope, crpx_dli_workspace *workspace, crpx_dli_result *result);
/* Independently choose loss and lineage scopes. Honour logical rootedness. Pass NULL for by_root to retain
   only optima, or receive a borrowed workspace view of the evaluated roots (one for a supplied root).
   On failure best is unchanged, by_root is set to NULL, and workspace queries are invalidated. */
crpx_status crpx_dli_reconcile_with_scopes (const crpx_tree *gene, const crpx_dli_species *species,
                                            const crpx_node_id *tip_map, crpx_dli_loss_scope losses,
                                            crpx_dli_lineage_scope lineages, crpx_dli_workspace *workspace,
                                            crpx_dli_result *best, const crpx_dli_root_scores **by_root);
/* Report all six counts at a supplied/evaluated edge in O(1). Keep the
   original species preparation alive for this query. No vector of root scores is required. */
crpx_status crpx_dli_get_root_event_counts (const crpx_dli_workspace *workspace, crpx_node_id first,
                                            crpx_node_id second, crpx_dli_event_counts *counts);
/* Copy roots within max_excess events of the specified minimum, in the view's order. Zero includes all ties.
   Query size with output=NULL and capacity=0. Insufficient space returns OUT_OF_RANGE and the required count
   without modifying output. Supply separate storage for the copy. O(number of evaluated roots). */
crpx_status crpx_dli_copy_near_optimal_roots (const crpx_dli_root_scores *roots, crpx_dli_objective objective,
                                              uint64_t max_excess, crpx_dli_root_score *output,
                                              size_t capacity, size_t *count);
/* Score genes[i] with tip_maps[i] against one immutable species preparation. Rooting follows each
   gene as in crpx_dli_reconcile(). Supply slots >= crpx_batch_workers(count, options) distinct,
   non-null workspaces for exclusive use until return. They retain capacity but no traceback.
   results[count] and optional statuses[count] follow input order. Failed items leave their result
   unchanged. See crpx_batch_run() for dispatch, empty batches and error reporting. */
crpx_status crpx_dli_reconcile_batch (const crpx_dli_species *species, const crpx_tree *const *genes,
                                      const crpx_node_id *const *tip_maps, size_t count, crpx_dli_loss_scope scope,
                                      crpx_dli_workspace *const *workspaces, size_t slots, crpx_dli_result *results,
                                      const crpx_execution_options *options, crpx_status *statuses);
/* Batch counterpart of reconcile_with_scopes(). Each result holds the optima under the same chosen scopes. */
crpx_status crpx_dli_reconcile_batch_with_scopes (const crpx_dli_species *species, const crpx_tree *const *genes,
                                                 const crpx_node_id *const *tip_maps, size_t count,
                                                 crpx_dli_loss_scope losses, crpx_dli_lineage_scope lineages,
                                                 crpx_dli_workspace *const *workspaces, size_t slots,
                                                 crpx_dli_result *results, const crpx_execution_options *options,
                                                 crpx_status *statuses);
/* Optional traceback into caller storage. Mapping has original gene_nodes entries plus one virtual-root entry for unrooted degree-three
   storage roots; a suppressed degree-two root retains its original ID. Query required size first. No allocation; original IDs retained. The
   species ID at the virtual/supplied root is included. Queries use the latest successful evaluation; copied outputs are independent. Errors
   leave output unchanged. */
size_t crpx_dli_mapping_size (const crpx_dli_workspace *workspace);
crpx_status crpx_dli_get_mapping (crpx_dli_workspace *workspace, crpx_dli_objective objective, crpx_node_id *mapping,
                                  size_t capacity);

/* Explicitly search every root even for a logically rooted input (WARNING: ignores the supplied gene root). Same fast recurrence as
   reconcile(), additionally retains the complete score vector. This allocates extra storage only when requested. Binary degree-two and
   unrooted degree-three storage roots are supported. Failure sets result=NULL. Root scores remain paired by candidate. */
crpx_status crpx_dli_reconcile_all_roots (const crpx_tree *gene, const crpx_dli_species *species,
                                          const crpx_node_id *tip_map, crpx_dli_loss_scope scope,
                                          crpx_dli_workspace *workspace, const crpx_dli_root_scores **result);
/* Copy the mapping for any evaluated edge, also after optimum-only scoring, or for the supplied root. O(gene nodes), no allocation. */
crpx_status crpx_dli_get_root_mapping (crpx_dli_workspace *workspace, crpx_node_id first, crpx_node_id second,
                                       crpx_node_id *mapping, size_t capacity);

typedef struct crpx_dli_details crpx_dli_details;
/* Recover an owned detailed reconciliation at a selected edge (or supplied root) after scalar scoring.
   Keep the species preparation alive. Node indexing follows get_root_mapping(). Counts always use the
   full species tree below the family ancestor. No rerooted copy is needed. O(gene nodes + species nodes).
   On failure *out is NULL. */
crpx_status crpx_dli_get_root_details (crpx_dli_workspace *workspace, crpx_node_id first, crpx_node_id second,
                                       crpx_dli_details **out);
/* Detailed one-off reconciliation: choose this when lower retained memory or per-node event/loss/lineage arrays are needed. For repeated
   scoring/root search, use the prepared reconcile() API above. Rooted, strictly bifurcating LCA reconciliation. gene_to_species has one
   entry per gene node; only gene leaf entries are used and must identify species leaves. Multiple gene copies may map to the same species.
   The result owns arrays of node IDs/counts and retains no tree pointers. Inputs remain unchanged. Losses count missing descendants below
   the mapped gene root (the represented family's MRCA); species outside this subtree contribute no losses. This does not optimise over
   possible gene roots. Extra lineages sum max(crossings-1,0) on species edges using the LCA mapping, excluding the species root stem. */
crpx_status crpx_dli_reconcile_detailed (const crpx_tree *gene, const crpx_tree *species,
                                         const crpx_node_id *gene_to_species, crpx_dli_details **out);
void crpx_dli_details_free (crpx_dli_details *result);
uint64_t crpx_dli_details_duplications (const crpx_dli_details *result);
uint64_t crpx_dli_details_losses (const crpx_dli_details *result);
uint64_t crpx_dli_details_extra_lineages (const crpx_dli_details *result);
size_t crpx_dli_details_gene_nodes (const crpx_dli_details *result);
const crpx_node_id *crpx_dli_details_mapping (const crpx_dli_details *result);
const uint8_t *crpx_dli_details_duplication_nodes (const crpx_dli_details *result);
const uint64_t *crpx_dli_details_node_losses (const crpx_dli_details *result);
const uint64_t *crpx_dli_details_species_lineages (const crpx_dli_details *result, size_t *nodes);

#ifdef __cplusplus
}
#endif
#endif
