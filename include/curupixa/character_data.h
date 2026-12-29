/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file character_data.h
   \brief Prepare named discrete observations and repeated patterns for likelihood, parsimony and ancestral states. */
#ifndef CURUPIXA_CHARACTER_DATA_H
#define CURUPIXA_CHARACTER_DATA_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "alignment.h"
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_character_data crpx_character_data;
/* Supply unique, non-empty names and a positive state count. The constructors copy
   the observations into an immutable object and set *out=NULL on failure. For
   [site][taxon] observations, SIZE_MAX denotes an unknown state. Binary inputs
   accept 0, 1 and UINT8_MAX (unknown). For up to 64 states, each nonzero mask
   gives the allowed states. Set all valid bits for an unknown observation.
   Pass NULL weights for unit multiplicity. Zero weights are allowed. With
   compact=true, identical columns share a pattern and their weights are added. */
crpx_status crpx_character_data_new_from_states (const char *const *names, size_t taxa, size_t sites, size_t states,
                                                 const size_t *observations, const size_t *weights, bool compact,
                                                 crpx_character_data **out);
crpx_status crpx_character_data_new_from_masks (const char *const *names, size_t taxa, size_t sites, size_t states,
                                                const uint64_t *masks, const size_t *weights, bool compact,
                                                crpx_character_data **out);
/* Generalisation to arbitrary state counts. Each [site][taxon] has ceil(states/64) consecutive
   words. Bit s%64 of word s/64 permits state s. Unused high bits must be zero. */
crpx_status crpx_character_data_new_from_mask_words (const char *const *names, size_t taxa, size_t sites, size_t states,
                                                     const uint64_t *words, const size_t *weights, bool compact,
                                                     crpx_character_data **out);
crpx_status crpx_character_data_new_from_binary (const char *const *names, size_t taxa, size_t sites,
                                                 const uint8_t *observations, const size_t *weights, bool compact,
                                                 crpx_character_data **out);
/* values[site][taxon][state] gives the likelihood of the observation conditional
   on the true state. Entries must be finite and non-negative, with at least one
   positive entry per observation. Use all ones for an unknown observation.
   Rescaling changes the likelihood. Parsimony considers only which entries are positive. */
crpx_status crpx_character_data_new_from_tip_likelihoods (const char *const *names, size_t taxa, size_t sites,
                                                          size_t states, const double *values, const size_t *weights,
                                                          bool compact, crpx_character_data **out);
crpx_status crpx_character_data_new_from_dna_alignment (const crpx_alignment *alignment, bool compact,
                                                        crpx_character_data **out);
/* Copy each visible observation vector once per hidden class, preserving the original
   site-to-pattern map and weights. Joint state = class * visible_states + visible_state.
   Result owns its storage. Time and space scale as patterns * taxa * joint states. */
crpx_status crpx_character_data_new_with_hidden_classes (const crpx_character_data *visible, size_t classes,
                                                         crpx_character_data **out);

void crpx_character_data_free (crpx_character_data *data);
/* Optional shared ownership of this immutable object. Each successful retain requires one free; the caller already owns a live reference
   when retaining. Prepared likelihood bindings use this to avoid copying observations. */
crpx_status crpx_character_data_retain (const crpx_character_data *data);
size_t crpx_character_data_taxa (const crpx_character_data *data);
size_t crpx_character_data_sites (const crpx_character_data *data);
size_t crpx_character_data_states (const crpx_character_data *data);
size_t crpx_character_data_patterns (const crpx_character_data *data);
size_t crpx_character_data_total_weight (const crpx_character_data *data);
const char *crpx_character_data_get_taxon_name (const crpx_character_data *data, size_t taxon);
crpx_status crpx_character_data_find_taxon (const crpx_character_data *data, const char *name, size_t *taxon);
/* These read-only arrays remain valid until the last reference is freed.
   The first holds tip likelihoods in [pattern][taxon][state] order. The second
   gives one multiplicity per pattern. The third maps each original site to its
   zero-based pattern index, even when its site weight is zero. */
const double *crpx_character_data_get_tip_likelihoods (const crpx_character_data *data);
const size_t *crpx_character_data_pattern_weights (const crpx_character_data *data);
const size_t *crpx_character_data_site_patterns (const crpx_character_data *data);
/* Map data taxa to unique, exactly matching tree leaf labels. Output remains unchanged on failure. Neither tree nor output is retained by
   this function. */
crpx_status crpx_character_data_map_tips (const crpx_character_data *data, const crpx_tree *tree,
                                          crpx_node_id *taxa_to_nodes, size_t capacity);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_character_data_expand_hidden (const crpx_character_data *visible, size_t classes,
                                               crpx_character_data **out);
crpx_status crpx_character_data_from_states (const char *const *names, size_t taxa, size_t sites, size_t states,
                                             const size_t *observations, const size_t *weights, bool compact,
                                             crpx_character_data **out);
crpx_status crpx_character_data_from_masks (const char *const *names, size_t taxa, size_t sites, size_t states,
                                            const uint64_t *masks, const size_t *weights, bool compact,
                                            crpx_character_data **out);
crpx_status crpx_character_data_from_mask_words (const char *const *names, size_t taxa, size_t sites, size_t states,
                                                 const uint64_t *words, const size_t *weights, bool compact,
                                                 crpx_character_data **out);
crpx_status crpx_character_data_from_binary (const char *const *names, size_t taxa, size_t sites,
                                             const uint8_t *observations, const size_t *weights, bool compact,
                                             crpx_character_data **out);
crpx_status crpx_character_data_from_tip_likelihoods (const char *const *names, size_t taxa, size_t sites,
                                                      size_t states, const double *values, const size_t *weights,
                                                      bool compact, crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_dna (const crpx_alignment *alignment, bool compact,
                                                    crpx_character_data **out);
const char *crpx_character_data_name (const crpx_character_data *data, size_t taxon);
const double *crpx_character_data_pattern_data (const crpx_character_data *data);

#ifdef __cplusplus
}
#endif
#endif
