/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file dtl.h
   \brief Calculate dated or undated finite-history DTL reconciliation costs with explicit tip correspondence.

   The recurrence enumerates only the observed-tree histories defined below; it is not the extinction-aware model of Szöllősi et al. (2013),
   doi:10.1093/sysbio/syt054. */
#ifndef CURUPIXA_DTL_H
#define CURUPIXA_DTL_H
#include "tree.h"
/* Species preparation requires a logical root. The original crpx_dtl_evaluate requires a rooted gene; crpx_dtl_optimise below also searches unrooted genes. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_dtl_species crpx_dtl_species;
typedef struct crpx_dtl_workspace crpx_dtl_workspace;
typedef struct {
  double duplication, transfer, loss;
} crpx_dtl_costs;
typedef enum { CRPX_DTL_MINIMUM_COST, CRPX_DTL_LOG_PARTITION } crpx_dtl_mode;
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
size_t crpx_dtl_species_states (const crpx_dtl_species *species);
size_t crpx_dtl_species_storage_size (const crpx_dtl_species *species);
crpx_status crpx_dtl_workspace_new (crpx_dtl_workspace **result);
void crpx_dtl_workspace_free (crpx_dtl_workspace *workspace);
void crpx_dtl_workspace_clear (crpx_dtl_workspace *workspace);
size_t crpx_dtl_workspace_storage_size (const crpx_dtl_workspace *workspace);

/* Finite observed-tree DTL model, with explicit tip mappings (gene-node indexed, leaf entries only). Gene and species trees must be rooted
   and binary. All costs are finite and nonnegative. Duplication/transfer consume a gene branching; speciation either splits the gene
   children between species children, or passes one gene lineage to one child and pays one loss for the other child. Unobserved duplication,
   transfer-loss chains and extinct subtrees are excluded. MINIMUM_COST returns the least total event cost; LOG_PARTITION returns
   log(sum_history exp(-total_cost)). This is a weighted finite-history partition, not a continuous-time birth-death likelihood. Dated
   histories distinguish event segments, not continuous event times; changing the slicing changes the partition. Gene children and gene
   copies retain distinct identities. Mutable capacity is retained for reuse; one workspace per concurrent call. Prepared species must
   remain alive until the next evaluation/clear/free if traceback is required. The gene tree and map are not retained. Outputs change only
   on success; failure invalidates the preceding traceback. Memory O(gene_nodes * species_states); work additionally scans contemporaneous
   recipient states for each gene branching and donor state. */
crpx_status crpx_dtl_evaluate (const crpx_tree *gene, const crpx_dtl_species *species, const crpx_node_id *tip_map,
                               const crpx_dtl_costs *costs, crpx_dtl_mode mode, crpx_dtl_workspace *workspace,
                               double *value);
/* One minimum-cost history, with first encountered tie. Mapping has one entry per gene node; species identifies an incoming species branch
   (root stem for species root). recipient is NONE except at a transfer. Loss counts include losses between the fixed origin and the gene
   root. MINIMUM_COST mode required. Output capacity must cover gene_node_count; no allocation is needed. */
crpx_status crpx_dtl_traceback (crpx_dtl_workspace *workspace, crpx_dtl_mapping *mapping, size_t capacity,
                                crpx_dtl_counts *counts);
/* Minimum-cost alternative: no probability or likelihood interpretation. It preserves the finite observed-history event space above,
   including fixed species-root-stem origin, excluded hidden duplication and transfer-loss chains, and the dated/undated transfer
   constraints. See Doyon et al. (2010), WABI, An Efficient Algorithm for Gene/Species Trees Parsimonious Reconciliation with Losses,
   Duplications and Transfers, for dated DTL dynamic programming; this API's restricted histories are explicit. Subtree/outside minima
   replace recipient scans. Rooted genes retain the supplied root; unrooted genes search every edge using shared directed-component rows,
   including terminal edges. Supports paralogs and binary unrooted degree-three storage roots. Branch lengths ignored. O(G*K) work/storage,
   K prepared species states, plus O(G+K) scratch. Counts and a selected root are returned together for ONE optimum. Exact within this
   documented event space; undated solutions need not be globally time-consistent. First encountered equal-cost history wins. */
typedef struct crpx_dtl_optimiser crpx_dtl_optimiser;
typedef struct {
  double cost;
  crpx_dtl_counts counts;
  crpx_node_id first, second; /* Rooted: supplied root,NONE. Unrooted: edge endpoints; singleton: tip,NONE. */
  size_t rootings;
} crpx_dtl_optimum;
crpx_status crpx_dtl_optimiser_new (crpx_dtl_optimiser **result);
void crpx_dtl_optimiser_free (crpx_dtl_optimiser *workspace);
size_t crpx_dtl_optimiser_storage_size (const crpx_dtl_optimiser *workspace);
crpx_status crpx_dtl_optimise (const crpx_tree *gene, const crpx_dtl_species *species, const crpx_node_id *tip_map,
                               const crpx_dtl_costs *costs, crpx_dtl_optimiser *workspace, crpx_dtl_optimum *result);
/* Optional best-scenario mappings: allocate only if wanted. No per-cell traceback table is retained; choices are reconstructed from values.
   Prepared species must remain alive until next evaluation/free when mappings are requested. Gene/map not retained. A degree-three unrooted
   storage root needs an extra virtual-root entry; other IDs remain unchanged. Failures invalidate old traceback and leave outputs
   unchanged. Mapping root is the old degree-two storage root, or extra entry gene_nodes for a degree-three storage root. */
size_t crpx_dtl_optimum_mapping_size (const crpx_dtl_optimiser *workspace);
crpx_status crpx_dtl_optimum_mapping (crpx_dtl_optimiser *workspace, crpx_dtl_mapping *mapping, size_t capacity);

#ifdef __cplusplus
}
#endif
#endif
