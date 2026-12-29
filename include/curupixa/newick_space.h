/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * Reimplementation of biomcmc-lib Newick/tree collections with explicit ownership. */
/*! \file newick_space.h
   \brief Store collections of trees parsed from Newick data. */
#ifndef CRPX_NEWICK_SPACE_H
#define CRPX_NEWICK_SPACE_H
#include "tree.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_tree_space crpx_tree_space;
/* Collections own independent tree copies. Concurrent readers may share a const collection; mutation requires caller synchronisation.
   Returned views live until collection mutation/free. */
crpx_status crpx_tree_space_new (crpx_tree_space **result);
void crpx_tree_space_free (crpx_tree_space *space);
crpx_status crpx_tree_space_clone (const crpx_tree_space *space, crpx_tree_space **result);
size_t crpx_tree_space_size (const crpx_tree_space *space);
/* Defaults to rooted. The first entry establishes an empty, undeclared collection's interpretation; subsequent entries must agree.
   Explicitly setting the flag applies it to all owned trees, invalidating their prepared analyses. */
bool crpx_tree_space_is_rooted (const crpx_tree_space *space);
crpx_status crpx_tree_space_set_rooted (crpx_tree_space *space, bool rooted);
uint64_t crpx_tree_space_total_weight (const crpx_tree_space *space);
/* Borrow one entry until mutation or destruction. Invalid indices give NULL. */
const crpx_tree *crpx_tree_space_get (const crpx_tree_space *space, size_t index);
crpx_status crpx_tree_space_get_entry_weight (const crpx_tree_space *space, size_t index, uint64_t *weight);
crpx_status crpx_tree_space_add (crpx_tree_space *space, const crpx_tree *tree, uint64_t weight);
/* Appending a list is transactional: errors preserve the original collection. Empty input/trailing whitespace/comments are allowed; each
   tree requires a semicolon. */
crpx_status crpx_tree_space_add_newick (crpx_tree_space *space, const char *text, size_t *error_offset);
/* Auto-detect Newick or NEXUS (#NEXUS, TREES blocks, TREE/UTREE and TRANSLATE). NEXUS tree names are not retained. Explicit
   [R]/[&R]/[U]/[&U] declarations are preserved; unannotated trees default to rooted, including polytomies. UTREE declares unrooted
   interpretation. */
crpx_status crpx_tree_space_add_trees (crpx_tree_space *space, const char *text, size_t *error_offset);
/* As add_trees, with a caller-declared input context (tree.h). Contradictory annotations/UTREE declarations return INVALID_ARGUMENT;
   failures preserve the collection. Empty input leaves its interpretation unchanged. */
crpx_status crpx_tree_space_add_trees_with_rooting (crpx_tree_space *space, const char *text,
                                                    crpx_tree_read_rooting rooting, size_t *error_offset);
/* File reading detects Newick/NEXUS and compression through crpx_file_open(AUTO), streaming one tree at a time. A failed read destroys the
   partial result. Offsets count decompressed bytes from the start. */
crpx_status crpx_tree_space_read_file (const char *path, crpx_tree_space **result, size_t *error_offset);
/* As read_file, using a caller-declared input context. An empty file retains that context (rooted for FROM_INPUT). */
crpx_status crpx_tree_space_read_file_with_rooting (const char *path, crpx_tree_read_rooting rooting,
                                                    crpx_tree_space **result, size_t *error_offset);
/* Writes one representative per entry; weights are available separately and are not encoded in Newick. Compression follows the filename
   suffix, subject to available optional compression libraries. */
crpx_status crpx_tree_space_write_file (const crpx_tree_space *space, const char *path);
/* Merge topologically identical entries, retaining the first tree's labels/lengths and summing weights. Requires unique, matching
   leaf-label sets. Rooted/unrooted comparison uses exact RF distance. Transactional and O(entries^2) RF comparisons; use for modest
   collections, not an index for huge samples. */
crpx_status crpx_tree_space_merge_identical_topologies (crpx_tree_space *space, bool rooted);
/* Select original entry indices burnin, burnin+thin, ... before compaction. thin must be positive. Entry weights are retained; selection
   counts entries rather than expanding weighted repetitions. */
crpx_status crpx_tree_space_select_by_burnin_and_thinning (const crpx_tree_space *space, size_t burnin, size_t thin,
                                                           crpx_tree_space **result);
/* Transactionally append independent copies, multiplying integer weights. Self-merge is supported. */
crpx_status crpx_tree_space_merge (crpx_tree_space *space, const crpx_tree_space *from, uint64_t multiplier);
/* Weight of this entry divided by total collection weight. Repeated topologies count separately
   until their entries have been merged. Out-of-range indices leave frequency unchanged. */
crpx_status crpx_tree_space_get_entry_frequency (const crpx_tree_space *space, size_t index, double *frequency);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_space_weight (const crpx_tree_space *space, size_t index, uint64_t *weight);
crpx_status crpx_tree_space_frequency (const crpx_tree_space *space, size_t index, double *frequency);
crpx_status crpx_tree_space_select (const crpx_tree_space *space, size_t burnin, size_t thin, crpx_tree_space **result);
crpx_status crpx_tree_space_compact (crpx_tree_space *space, bool rooted);

#ifdef __cplusplus
}
#endif
#endif
