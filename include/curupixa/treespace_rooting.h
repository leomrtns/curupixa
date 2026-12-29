/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file treespace_rooting.h
   \brief Choose a shared computational root for trees with the same named taxa. */
#ifndef CURUPIXA_TREESPACE_ROOTING_H
#define CURUPIXA_TREESPACE_ROOTING_H
#include "newick_space.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Clone each tree and root the copy on the edge leading to reference_tip. NULL selects the first taxon
   in lexical order. For each nontrivial split, take the side excluding this tip as a clade. This gives
   one distinct clade per distinct split, plus the common clade containing all other tips. Every choice
   of reference tip therefore gives the same number of clades. An INFO diagnostic explains the tie.
   This convention supplies a computational root. It gives no evidence for a particular biological root.

   Supply at least two matching, uniquely labelled tips in every tree. The copies retain the weights,
   labels and pairwise distances and are marked rooted. A degree-two storage root is reused where
   possible. Existing rooting produces a WARNING. Preparation costs O(trees * nodes * taxa).
   Release the owned collection with crpx_tree_space_free(). */
crpx_status crpx_tree_space_root_at_reference_tip (const crpx_tree_space *space, const char *reference_tip,
                                                   crpx_tree_space **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_space_root_compact (const crpx_tree_space *space, const char *reference_tip,
                                          crpx_tree_space **out);

#ifdef __cplusplus
}
#endif
#endif
