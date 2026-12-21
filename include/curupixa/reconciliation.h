/* Reimplementation of biomcmc-lib reconciliation (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file reconciliation.h
   \brief Reconcile DL/ILS at supplied or optimised gene roots with optional mappings. */
#ifndef CURUPIXA_RECONCILIATION_H
#define CURUPIXA_RECONCILIATION_H
#include "reconciliation_roots.h"
/* Fixed-root reconciliation requires both trees to be logically rooted; unrooted input returns UNSUPPORTED with an error diagnostic. Use reconciliation_roots.h for efficient alternative gene-root scores against a rooted species tree. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_reconciliation crpx_reconciliation;
/* Rooted, strictly bifurcating LCA reconciliation. gene_to_species has one entry per gene node; only gene leaf entries are used and must
   identify species leaves. Multiple gene copies may map to the same species. The result owns arrays of node IDs/counts and retains no tree
   pointers. Inputs remain unchanged. Losses count missing descendants below the mapped gene root (the represented family's MRCA); species
   outside this subtree contribute no losses. This does not optimise over possible gene roots. Extra lineages sum max(crossings-1,0) on
   species edges using the LCA mapping, excluding the species root stem. */
crpx_status crpx_reconcile_lca (const crpx_tree *gene, const crpx_tree *species, const crpx_node_id *gene_to_species,
                                crpx_reconciliation **out);
void crpx_reconciliation_free (crpx_reconciliation *result);
uint64_t crpx_reconciliation_duplications (const crpx_reconciliation *result);
uint64_t crpx_reconciliation_losses (const crpx_reconciliation *result);
uint64_t crpx_reconciliation_extra_lineages (const crpx_reconciliation *result);
size_t crpx_reconciliation_gene_nodes (const crpx_reconciliation *result);
const crpx_node_id *crpx_reconciliation_mapping (const crpx_reconciliation *result);
const uint8_t *crpx_reconciliation_duplication_nodes (const crpx_reconciliation *result);
const uint64_t *crpx_reconciliation_node_losses (const crpx_reconciliation *result);
const uint64_t *crpx_reconciliation_species_lineages (const crpx_reconciliation *result, size_t *nodes);

/* Fast alternatives preserve the older entry points above. Species snapshots are immutable, own their connectivity and use Euler-tour RMQ
   for O(1) LCA queries with O(S log S) preparation/storage. LCA event classification: Zmasek and Eddy (2001),
   doi:10.1093/bioinformatics/17.9.821; directional traversal: Martins, biomcmc/genefam-dist topology_mrca.c. Rooted binary species are
   required; lengths and labels are ignored. */
typedef struct crpx_dli_species crpx_dli_species;
typedef struct crpx_dli_workspace crpx_dli_workspace;
typedef enum { CRPX_DLI_DUPLICATIONS, CRPX_DLI_LOSSES, CRPX_DLI_ILS } crpx_dli_objective;
typedef struct {
  crpx_root_reconciliation_score duplication, loss,
      ils; /* Separate optima; never combine these into a fictitious root. */
  size_t rootings;
} crpx_dli_result;
crpx_status crpx_dli_species_new (const crpx_tree *species, crpx_dli_species **result);
void crpx_dli_species_free (crpx_dli_species *species);
size_t crpx_dli_species_storage_size (const crpx_dli_species *species);
crpx_status crpx_dli_workspace_new (crpx_dli_workspace **result);
void crpx_dli_workspace_free (crpx_dli_workspace *workspace);
size_t crpx_dli_workspace_storage_size (const crpx_dli_workspace *workspace);
/* Rooted genes: score the supplied root only. Unrooted genes: score every edge with two message passes. Binary trees (including unrooted
   degree-three storage roots), singleton genes and paralogs are supported. Input trees are unchanged, no tree pointers are retained.
   Mapping is gene-node indexed, leaf entries only. ALL_SPECIES counts full-tree losses below the mapped root; REPRESENTED_SPECIES contracts
   absent/unary species branches. ILS always counts extra lineage crossings on the represented tree. In particular I=Lr-2D+2(Ng-Nr), where
   Nr is the number of distinct represented species, not the total species count. This is a combinatorial score, not an ILS likelihood. Ties
   use lexicographic edge endpoint IDs; duplication ties use losses next. O(S+G) evaluation, O(S+G) worker storage after preparation. One
   mutable workspace per worker; prepared species may be shared. Failure leaves result unchanged and invalidates mapping queries. */
crpx_status crpx_dli_evaluate (const crpx_tree *gene, const crpx_dli_species *species, const crpx_node_id *tip_map,
                               crpx_reconciliation_scope scope, crpx_dli_workspace *workspace, crpx_dli_result *result);
/* Optional traceback into caller storage. Mapping has original gene_nodes entries plus one virtual-root entry for unrooted degree-three
   storage roots; a suppressed degree-two root retains its original ID. Query required size first. No allocation; original IDs retained. The
   species ID at the virtual/supplied root is included. Queries use the latest successful evaluation; copied outputs are independent. Errors
   leave output unchanged. */
size_t crpx_dli_mapping_size (const crpx_dli_workspace *workspace);
crpx_status crpx_dli_mapping (crpx_dli_workspace *workspace, crpx_dli_objective objective, crpx_node_id *mapping,
                              size_t capacity);

#ifdef __cplusplus
}
#endif
#endif
