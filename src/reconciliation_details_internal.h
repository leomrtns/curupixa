/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#ifndef CRPX_RECONCILIATION_DETAILS_INTERNAL_H
#define CRPX_RECONCILIATION_DETAILS_INTERNAL_H
#include "reconciliation.h"

struct crpx_dli_details {
  size_t gene_nodes, species_nodes;
  uint64_t duplications, losses, extra_lineages;
  crpx_node_id *mapping;
  uint8_t *duplication_nodes;
  uint64_t *node_losses, *lineages;
};

/* Allocate an owned result and a temporary signed balance for each species node. */
crpx_status crpx_dli_details_allocate (size_t gene_nodes, size_t species_nodes, crpx_dli_details **out,
                                       int64_t **balance);

/* Both mapped child edges end at the parent LCA. Only speciation inherits the first edge on each side.
   Total crossings fit uint64_t: each gene edge can cross each species edge at most once and IDs are 32-bit. */
static inline void
dli_record_branching (crpx_dli_details *r, crpx_node_id gene, crpx_node_id a, crpx_node_id b,
                      const uint32_t *depth, int64_t *balance)
{
  crpx_node_id parent = r->mapping[gene];
  bool duplication = parent == a || parent == b;
  uint64_t paths = (uint64_t)(depth[a] - depth[parent]) + (depth[b] - depth[parent]);
  r->duplication_nodes[gene] = duplication;
  r->duplications += duplication;
  r->node_losses[gene] = paths - (duplication ? 0 : 2);
  r->losses += r->node_losses[gene];
  ++balance[a];
  ++balance[b];
  balance[parent] -= 2;
}

/* In species postorder all child paths have arrived. The net balance crosses the incoming edge. */
static inline void
dli_count_crossings (crpx_dli_details *r, crpx_node_id node, crpx_node_id parent, int64_t *balance)
{
  uint64_t crossings = (uint64_t)balance[node];
  r->lineages[node] = crossings;
  if (crossings > 1) r->extra_lineages += crossings - 1;
  if (parent != CRPX_NODE_NONE) balance[parent] += balance[node];
}
#endif
