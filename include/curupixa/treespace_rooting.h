/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file treespace_rooting.h
   \brief Choose a shared computational root for trees with the same named taxa. */
#ifndef CURUPIXA_TREESPACE_ROOTING_H
#define CURUPIXA_TREESPACE_ROOTING_H
#include "newick_space.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Root independent copies on the same pendant edge. NULL reference_tip chooses the lexicographically first taxon. Each leaf-anchor gives a
   bijection between nontrivial unrooted splits and oriented clades, plus the common all-but-anchor root clade. Consequently the number of
   distinct clades is identical for all pendant anchors: compactness alone cannot identify a biological root. This operation returns that
   exact optimum within the pendant-anchor family, emits INFO about the degeneracy, and marks output rooted because the caller explicitly
   requested a common rooting. It does not optimise over arbitrary incompatible internal edges. Inputs/weights are retained unchanged,
   labels must be unique and identical, and every input needs at least two tips. Existing rooted inputs emit WARNING. For binary trees a
   degree-two artificial root is reused; otherwise a root is inserted without altering pairwise tip distances. O(trees * nodes * taxa)
   reference preparation; caller owns *out and frees it with crpx_tree_space_free(). */
crpx_status crpx_tree_space_root_compact (const crpx_tree_space *space, const char *reference_tip,
                                          crpx_tree_space **out);
#ifdef __cplusplus
}
#endif
#endif
