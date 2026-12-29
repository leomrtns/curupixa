/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file dtl.h
   \brief Calculate dated or undated finite-history DTL reconciliation costs with explicit tip correspondence.

   The recurrence enumerates only the observed-tree histories defined below; it is not the extinction-aware model of Szöllősi et al. (2013),
   doi:10.1093/sysbio/syt054. */
#ifndef CURUPIXA_DTL_H
#define CURUPIXA_DTL_H
#include "tree.h"
/* Species preparation requires a logical root. reconcile() honours gene rootedness; log_partition() requires a fixed rooted gene. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_dtl_species crpx_dtl_species;
typedef struct crpx_dtl_workspace crpx_dtl_workspace;
typedef struct {
  double duplication, transfer, loss;
} crpx_dtl_costs;
typedef enum { CRPX_DTL_TIP, CRPX_DTL_SPECIATION, CRPX_DTL_DUPLICATION, CRPX_DTL_TRANSFER } crpx_dtl_event;
typedef struct {
  crpx_dtl_event event;
  crpx_node_id species, recipient;
} crpx_dtl_mapping;
typedef struct {
  uint64_t duplications, transfers, losses;
} crpx_dtl_counts;

/* Prepare an immutable rooted binary species snapshot. NULL ages selects an undated model: transfer recipients must be incomparable species
   branches; global temporal consistency is not imposed. Otherwise ages[node] are finite times before the present, leaves have age zero and
   parents are strictly older. origin_age must be strictly greater than the root age. Edges are sliced at every distinct species age;
   transfers join segments in the same open interval. A finite series of gene events within one interval admits times in gene order. The
   origin is fixed at the top of the species root stem. No inputs are retained. Undated origin_age is ignored. Branch lengths and labels are
   ignored. */
crpx_status crpx_dtl_species_new (const crpx_tree *species, const double *ages, double origin_age,
                                  crpx_dtl_species **result);
void crpx_dtl_species_free (crpx_dtl_species *species);
/* Count branches in the undated model or branch segments in the dated model, including the stem. */
size_t crpx_dtl_species_states (const crpx_dtl_species *species);
size_t crpx_dtl_species_storage_size (const crpx_dtl_species *species);
/* One optimal history under the supplied costs. Ties retain the first history encountered. */
typedef struct {
  double cost;
  crpx_dtl_counts counts;
  crpx_node_id first, second; /* Rooted: supplied root,NONE. Unrooted: edge endpoints; singleton: tip,NONE. */
  size_t rootings;
} crpx_dtl_result;
crpx_status crpx_dtl_workspace_new (crpx_dtl_workspace **result);
void crpx_dtl_workspace_clear (crpx_dtl_workspace *workspace);
void crpx_dtl_workspace_free (crpx_dtl_workspace *workspace);
size_t crpx_dtl_workspace_storage_size (const crpx_dtl_workspace *workspace);
/* Minimise duplication, transfer and loss costs. Index tip_map by gene node ID. Each gene tip
   must map to a species tip, and multiple copies may map to the same tip. Input lengths are ignored.
   The supplied root is fixed for rooted genes. For unrooted genes, reuse the costs computed in both
   directions on every edge, including terminal edges. Require binary genes, allowing a singleton or
   an unrooted degree-three storage root.

   The history begins at the species root stem. Duplications and transfers must correspond to observed
   gene branching events. Losses occur during descent at a species split. The minimum is exact for
   these histories. Undated transfers may be globally inconsistent in time. Subtree and outside
   minima give O(G*K) work and storage for G gene nodes and K prepared species states, plus O(G+K)
   scratch. See Doyon et al. (2010), WABI, An Efficient Algorithm for Gene/Species Trees Parsimonious
   Reconciliation with Losses, Duplications and Transfers, for the dated dynamic programme. */
crpx_status crpx_dtl_reconcile (const crpx_tree *gene, const crpx_dtl_species *species, const crpx_node_id *tip_map,
                                const crpx_dtl_costs *costs, crpx_dtl_workspace *workspace, crpx_dtl_result *result);
/* Optional best-scenario mappings: allocate only if wanted. No per-cell traceback table is retained; choices are reconstructed from values.
   counts may be NULL; otherwise it receives the same scenario counts as reconcile(). Prepared species must remain alive until next
   evaluation/free when mappings are requested. Gene/map not retained. A degree-three unrooted storage root needs an extra virtual-root
   entry; other IDs remain unchanged. Failures invalidate old traceback and leave outputs unchanged. Mapping root is the old degree-two
   storage root, or extra entry gene_nodes for a degree-three storage root. */
size_t crpx_dtl_mapping_size (const crpx_dtl_workspace *workspace);
crpx_status crpx_dtl_get_mapping (crpx_dtl_workspace *workspace, crpx_dtl_mapping *mapping, size_t capacity,
                                  crpx_dtl_counts *counts);

/* Fixed-root finite-history partition: log(sum_h exp(-cost(h))). This does not search roots or return a reconciliation. Rooted genes only;
   same event/chronology/origin conventions as reconcile(). Retains O(G*K) double cells; scans recipients in O(G*K^2) worst-case work. Uses
   the same workspace, invalidating previous mapping preparation. Outputs unchanged on error. No likelihood interpretation is imposed. */
crpx_status crpx_dtl_log_partition (const crpx_tree *gene, const crpx_dtl_species *species, const crpx_node_id *tip_map,
                                    const crpx_dtl_costs *costs, crpx_dtl_workspace *workspace, double *result);

#ifdef __cplusplus
}
#endif
#endif
