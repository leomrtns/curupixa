/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file tree_distribution.h
   \brief Sample and score topologies using the same observations as tree_summary.h.
   Link curupixa::inference. Larget (2013), doi:10.1093/sysbio/syt014 and Szöllősi et al. (2013), doi:10.1093/sysbio/syt054 describe the
   conditional clade probability factorisation. */
#ifndef CURUPIXA_TREE_DISTRIBUTION_H
#define CURUPIXA_TREE_DISTRIBUTION_H
#include "tree_summary.h"
#include "sampling.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_TREE_SAMPLE_EMPIRICAL, /**< Draw an observed entry with its labels and branch lengths. */
  CRPX_TREE_SAMPLE_CCP,       /**< Draw each binary division given its parent component (CCD1). */
  CRPX_TREE_SAMPLE_SPLITS,    /**< Greedy compatible clades or bipartitions in random weighted order. */
  CRPX_TREE_SAMPLE_QUARTETS   /**< Bias the order by sampled quartet resolutions. */
} crpx_tree_sample_mode;
typedef struct {
  size_t max_quartets; /**< Default 100000, zero disallows quartet enumeration. */
} crpx_tree_sampling_options;
void crpx_tree_sampling_options_init (crpx_tree_sampling_options *options);

/* Return the entry weight divided by the total weight. Duplicate entries remain
   separate here. To sum over entries with the same topology, evaluate its log
   probability with CRPX_TREE_SAMPLE_EMPIRICAL. */
crpx_status crpx_tree_distribution_entry_probability (const crpx_tree_summary *model, size_t entry,
                                                      double *probability);

/* Reuse an immutable summary across workers, supplying an independent uniform [0,1) callback and state per worker. Output is owned on
   success and NULL on failure. Failed draws can advance the stream. EMPIRICAL and CCP optionally return the natural log probability of the
   topology. CCP requires binary trees and may generate unobserved combinations. Unrooted CCP uses the terminal edge of taxon zero as a
   common orientation. Every mode preserves logical rootedness and all taxa. SPLITS also accepts summaries from complete bipartitions alone.
   QUARTETS requires observed trees. These greedy methods can leave polytomies. Pass NULL for log_probability or receive UNSUPPORTED. Only
   EMPIRICAL retains lengths. NULL options uses defaults. */
crpx_status crpx_tree_distribution_sample (const crpx_tree_summary *model, crpx_tree_sample_mode mode,
                                           const crpx_tree_sampling_options *options, crpx_uniform_function uniform,
                                           void *state, crpx_tree **out, double *log_probability);
/* Exact log probability under EMPIRICAL (sum over duplicate topologies) or CCP. Require the same labels and logical rootedness. Lengths are
   ignored. A valid topology outside the fitted support gives OK and -INFINITY. Unsupported modes or a missing sample give UNSUPPORTED. */
crpx_status crpx_tree_distribution_log_probability (const crpx_tree_summary *model, crpx_tree_sample_mode mode,
                                                    const crpx_tree *tree, double *log_probability);

/* Repeated CCD1 scoring with explicit tip IDs in summary bit order. Supply the oriented binary tree (rooted input directly, or
   crpx_tree_summary_orient for an unrooted sample). Labels are ignored. A workspace retains capacity until cleared or freed. Use one per
   worker. Expected time O(nodes * ceil(taxa/64) + divisions inspected), scratch O(nodes * ceil(taxa/64)). */
typedef struct crpx_tree_ccp_workspace crpx_tree_ccp_workspace;
crpx_status crpx_tree_ccp_workspace_new (crpx_tree_ccp_workspace **out);
void crpx_tree_ccp_workspace_free (crpx_tree_ccp_workspace *workspace);
void crpx_tree_ccp_workspace_clear (crpx_tree_ccp_workspace *workspace);
crpx_status crpx_tree_ccp_log_probability_oriented (const crpx_tree_summary *model, const crpx_tree *tree,
                                                    const crpx_node_id *tips, crpx_tree_ccp_workspace *workspace,
                                                    double *log_probability);
#ifdef __cplusplus
}
#endif
#endif
