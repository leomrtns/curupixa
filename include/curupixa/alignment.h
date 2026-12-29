/* Reimplementation of biomcmc-lib alignment (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file alignment.h
   \brief Read sequence alignments and count repeated site patterns for distance and likelihood calculations. */
#ifndef CURUPIXA_ALIGNMENT_H
#define CURUPIXA_ALIGNMENT_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "distance_matrix.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_alignment crpx_alignment;
typedef enum { CRPX_DISTANCE_P, CRPX_DISTANCE_JC69, CRPX_DISTANCE_K2P } crpx_sequence_distance;
/*! Optional NEXUS input policies. Existing readers use zero flags. */
typedef enum {
  CRPX_ALIGNMENT_CAPTURE_CHARSETS = 1u, /**< Retain contiguous CHARSET declarations in ASSUMPTIONS/SETS blocks. */
  CRPX_ALIGNMENT_ALLOW_MISSING_GAP = 2u /**< Also accept the historical FORMAT MISSING=- convention. */
} crpx_alignment_input_flags;

/* Immutable owned copies, unique nonempty taxon names; ASCII sequence symbols are uppercased. Ragged FASTA is allowed unless
   compact_patterns=true. */
crpx_status crpx_alignment_new (const char *const *names, const char *const *sequences, size_t taxa,
                                bool compact_patterns, crpx_alignment **out);
void crpx_alignment_free (crpx_alignment *alignment);
/* FASTA (including leading comment lines) or one NEXUS DATA/CHARACTERS MATRIX. NEXUS accepts DNA/RNA/NUCLEOTIDE data
   types, quoted labels, nested comments, sequential and labelled interleaved rows, standard DNA gap/missing/matchchar.
   Blocks must be closed. Unsupported layout/format commands and multiple matrices fail. Other NEXUS commands/formats
   return UNSUPPORTED where detected. */
crpx_status crpx_alignment_new_from_text (const char *text, bool compact_patterns, crpx_alignment **out);
crpx_status crpx_alignment_read (const char *path, bool compact_patterns, crpx_alignment **out);
/*! Parse using optional input policies. Unknown flags return INVALID_ARGUMENT. With CAPTURE_CHARSETS, unsupported disjoint/stepped
   CHARSET expressions return UNSUPPORTED, invalid coordinates return PARSE and integer overflow returns OVERFLOW. Default readers
   continue to ignore these declarations.
   Sequences, pattern ordering and DNA state-mask semantics are otherwise identical to the existing readers. */
crpx_status crpx_alignment_new_from_text_with_options (const char *text, bool compact_patterns, unsigned flags,
                                                       crpx_alignment **out);
crpx_status crpx_alignment_read_with_options (const char *path, bool compact_patterns, unsigned flags,
                                             crpx_alignment **out);
/*! Number of retained declarations, in file order; zero for NULL and readers without CAPTURE_CHARSETS. */
size_t crpx_alignment_charset_count (const crpx_alignment *alignment);
/*! Borrow a declaration's name and zero-based half-open [start,end) site interval. All output pointers are required; results remain
   unchanged on failure. Names and intervals remain valid until alignment_free. A single-site CHARSET has end=start+1. */
crpx_status crpx_alignment_charset (const crpx_alignment *alignment, size_t index, const char **name,
                                   size_t *start, size_t *end);
crpx_status crpx_alignment_write_fasta (const crpx_alignment *alignment, const char *path, size_t line_width);
size_t crpx_alignment_taxa (const crpx_alignment *alignment);
bool crpx_alignment_is_aligned (const crpx_alignment *alignment);
size_t crpx_alignment_sites (const crpx_alignment *alignment);
const char *crpx_alignment_get_taxon_name (const crpx_alignment *alignment, size_t taxon);
const char *crpx_alignment_sequence (const crpx_alignment *alignment, size_t taxon);
crpx_status crpx_alignment_find_taxon (const crpx_alignment *alignment, const char *name, size_t *taxon);
size_t crpx_alignment_patterns (const crpx_alignment *alignment);
/* Pattern data are column-major: data[pattern*taxa + taxon]. Missing lengths or ragged data produce no pattern arrays; returned pointers
   remain valid until free. */
const unsigned char *crpx_alignment_get_pattern_symbols (const crpx_alignment *alignment);
const size_t *crpx_alignment_pattern_weights (const crpx_alignment *alignment);
const size_t *crpx_alignment_get_site_pattern_indices (const crpx_alignment *alignment);
/* IUPAC DNA state mask A=1 C=2 G=4 T/U=8, ambiguity=union, -/?/X/N=15; unrecognised characters return zero. */
uint8_t crpx_dna_state_mask (unsigned char symbol);
/* Pairwise deletion of all non-ACGT/U sites; counts original sites even when patterns are compacted. Saturated JC/K2P returns +INFINITY
   with OK; no usable sites returns NOT_FOUND. Invalid DNA symbols return INVALID_ARGUMENT. */
crpx_status crpx_alignment_compute_pairwise_distance (const crpx_alignment *alignment, size_t a, size_t b,
                                                      crpx_sequence_distance model, double *distance,
                                                      size_t *used_sites);
/* The finite-distance matrix stores saturated estimates and pairs without usable sites as NaN; use pairwise_distance to distinguish those
   cases. */
crpx_status crpx_alignment_compute_distance_matrix (const crpx_alignment *alignment, crpx_sequence_distance model,
                                                    crpx_distance_matrix_t *out);
/* Per-pattern 4-state tip vectors; caller allocates >= 4*patterns doubles. Ambiguities have 1 for each allowed state. */
crpx_status crpx_alignment_encode_dna_tip_states (const crpx_alignment *alignment, size_t taxon, double *states,
                                                  size_t capacity);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_alignment_from_text (const char *text, bool compact_patterns, crpx_alignment **out);
crpx_status crpx_alignment_from_text_with_options (const char *text, bool compact_patterns, unsigned flags,
                                                   crpx_alignment **out);
crpx_status crpx_alignment_tip_states (const crpx_alignment *alignment, size_t taxon, double *states, size_t capacity);
crpx_status crpx_alignment_pairwise_distance (const crpx_alignment *alignment, size_t a, size_t b,
                                              crpx_sequence_distance model, double *distance, size_t *used_sites);
crpx_status crpx_alignment_distance_matrix (const crpx_alignment *alignment, crpx_sequence_distance model,
                                            crpx_distance_matrix_t *out);
const size_t *crpx_alignment_site_patterns (const crpx_alignment *alignment);
const unsigned char *crpx_alignment_pattern_data (const crpx_alignment *alignment);
const char *crpx_alignment_name (const crpx_alignment *alignment, size_t taxon);

#ifdef __cplusplus
}
#endif
#endif
