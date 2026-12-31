/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file sampling.h
   \brief Reusable draws and tree construction, independent of biological prior models. */
#ifndef CURUPIXA_SAMPLING_H
#define CURUPIXA_SAMPLING_H
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef double (*crpx_uniform_function) (void *state);
/* Return one draw from the supplied callback. Values outside [0,1), including
   non-finite values, give INVALID_ARGUMENT. Use a separate stream per worker. */
crpx_status crpx_sample_uniform (crpx_uniform_function uniform, void *state, double *value);
/* Draw one zero-based index with probability proportional to exp(log_weights[i]).
   Supply at least one finite entry. Use -INFINITY for zero weight. NaN and +INFINITY
   give INVALID_ARGUMENT. A failure leaves *selected unchanged. */
crpx_status crpx_sample_index_from_log_weights (const double *log_weights, size_t count, crpx_uniform_function uniform,
                                                void *state, size_t *selected);
/* Write a random permutation of 0..count-1 into indices. A bad draw can leave
   the array partially shuffled. */
crpx_status crpx_sample_permutation (size_t *indices, size_t count, crpx_uniform_function uniform, void *state);
/* Import a parent array in O(nodes) time. Exactly one parent must be NODE_NONE; remaining entries identify input node indices. Child order
   follows input index. Labels and lengths are node-indexed; NULL omits them, NAN marks missing lengths. The root's optional length is its
   stem. Input indices need not be topologically sorted; output IDs may differ. Internal labels and unary nodes are supported. The result
   follows the rooted default; call crpx_tree_unroot() for an unrooted parent-array interpretation. */
crpx_status crpx_tree_new_from_parents (const crpx_node_id *parents, size_t nodes, const char *const *labels,
                                        const double *lengths, crpx_tree **out);
/* Leaves are [0,leaves), internal vertices [leaves,2*leaves-1). children has two entries per internal vertex. Every non-root vertex must
   occur exactly once. ages=NULL omits lengths, otherwise ages are finite, non-negative and parent>=child. labels is leaf-indexed and may be NULL. Node
   IDs in the resulting tree are independent of these input indices. The resulting history is logically rooted, with or without ages. Call
   crpx_tree_unroot() if only its unrooted topology is wanted. No input pointers survive construction. */
crpx_status crpx_tree_new_from_binary_history (size_t leaves, const size_t *children, size_t root, const double *ages,
                                               const char *const *labels, crpx_tree **out);
/* Uniformly resolve each multifurcation, preserving logical rootedness and each existing incoming length/label; inserted edges have length
   zero. Unary nodes are retained. Rooted inputs condition on their clades; unrooted inputs condition on their splits. Local rooted
   resolutions at a degree-d unrooted storage root have equal 2d-3 root multiplicity, so projection gives uniform unrooted resolutions. */
crpx_status crpx_tree_resolve_random (const crpx_tree *tree, crpx_uniform_function uniform, void *state,
                                      crpx_tree **out);
/* Insert a new labelled tip on the incoming edge of child. child=root inserts above the biological root and requires rooted input. Non-root
   edge length is split by fraction measured from parent. At a root insertion stem_length supplies the new edge to the old root. The pendant
   length is supplied separately. Input is unchanged; output retains logical rootedness and node IDs may differ. All existing non-root
   lengths must be finite and nonnegative when present. Missing edges receive unit fallback with a warning. The original root stem annotation follows the output root, including above-root insertion. */
crpx_status crpx_tree_insert_tip (const crpx_tree *tree, crpx_node_id child, double fraction, double pendant_length,
                                  double stem_length, const char *label, crpx_tree **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_from_parents (const crpx_node_id *parents, size_t nodes, const char *const *labels,
                                    const double *lengths, crpx_tree **out);
crpx_status crpx_tree_from_binary_history (size_t leaves, const size_t *children, size_t root, const double *ages,
                                           const char *const *labels, crpx_tree **out);
crpx_status crpx_sample_log_weights (const double *log_weights, size_t count, crpx_uniform_function uniform,
                                     void *state, size_t *selected);

#ifdef __cplusplus
}
#endif
#endif
