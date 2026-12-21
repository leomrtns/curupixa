# `<curupixa/alignment.h>`
Read sequence alignments and count repeated site patterns for distance and likelihood calculations.

Include `<curupixa/alignment.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`distance_matrix.h`](distance_matrix.md) | Included automatically. |
## Public functions
[`crpx_alignment_charset()`](#crpx_alignment_charset), [`crpx_alignment_charset_count()`](#crpx_alignment_charset_count), [`crpx_alignment_distance_matrix()`](#crpx_alignment_distance_matrix), [`crpx_alignment_find_taxon()`](#crpx_alignment_find_taxon), [`crpx_alignment_free()`](#crpx_alignment_free), [`crpx_alignment_from_text()`](#crpx_alignment_from_text), [`crpx_alignment_from_text_with_options()`](#crpx_alignment_from_text_with_options), [`crpx_alignment_is_aligned()`](#crpx_alignment_is_aligned), [`crpx_alignment_name()`](#crpx_alignment_name), [`crpx_alignment_new()`](#crpx_alignment_new), [`crpx_alignment_pairwise_distance()`](#crpx_alignment_pairwise_distance), [`crpx_alignment_pattern_data()`](#crpx_alignment_pattern_data), [`crpx_alignment_pattern_weights()`](#crpx_alignment_pattern_weights), [`crpx_alignment_patterns()`](#crpx_alignment_patterns), [`crpx_alignment_read()`](#crpx_alignment_read), [`crpx_alignment_read_with_options()`](#crpx_alignment_read_with_options), [`crpx_alignment_sequence()`](#crpx_alignment_sequence), [`crpx_alignment_site_patterns()`](#crpx_alignment_site_patterns), [`crpx_alignment_sites()`](#crpx_alignment_sites), [`crpx_alignment_taxa()`](#crpx_alignment_taxa), [`crpx_alignment_tip_states()`](#crpx_alignment_tip_states), [`crpx_alignment_write_fasta()`](#crpx_alignment_write_fasta), [`crpx_dna_state_mask()`](#crpx_dna_state_mask).
### crpx_alignment_charset
Borrow a declaration's name and zero-based half-open [start,end) site interval. All output pointers are required; results remain unchanged on failure. Names and intervals remain valid until alignment_free. A single-site CHARSET has end=start+1.

```c
crpx_status crpx_alignment_charset (const crpx_alignment *alignment, size_t index, const char **name,
                                   size_t *start, size_t *end);
```
### crpx_alignment_charset_count
Number of retained declarations, in file order; zero for NULL and readers without CAPTURE_CHARSETS.

```c
size_t crpx_alignment_charset_count (const crpx_alignment *alignment);
```
### crpx_alignment_distance_matrix
The finite-distance matrix stores saturated estimates and pairs without usable sites as NaN; use pairwise_distance to distinguish those cases.

```c
crpx_status crpx_alignment_distance_matrix (const crpx_alignment *alignment, crpx_sequence_distance model,
                                            crpx_distance_matrix_t *out);
```
### crpx_alignment_find_taxon
```c
crpx_status crpx_alignment_find_taxon (const crpx_alignment *alignment, const char *name, size_t *taxon);
```
### crpx_alignment_free
```c
void crpx_alignment_free (crpx_alignment *alignment);
```
### crpx_alignment_from_text
FASTA (including leading comment lines) or one NEXUS DATA/CHARACTERS MATRIX. NEXUS accepts DNA/RNA/NUCLEOTIDE data types, quoted labels, nested comments, sequential and labelled interleaved rows, standard DNA gap/missing/matchchar. Blocks must be closed. Unsupported layout/format commands and multiple matrices fail. Other NEXUS commands/formats return UNSUPPORTED where detected.

```c
crpx_status crpx_alignment_from_text (const char *text, bool compact_patterns, crpx_alignment **out);
```
### crpx_alignment_from_text_with_options
Parse using optional input policies. Unknown flags return INVALID_ARGUMENT. With CAPTURE_CHARSETS, unsupported disjoint/stepped CHARSET expressions return UNSUPPORTED, invalid coordinates return PARSE and integer overflow returns OVERFLOW. Default readers continue to ignore these declarations. Sequences, pattern ordering and DNA state-mask semantics are otherwise identical to the existing readers.

```c
crpx_status crpx_alignment_from_text_with_options (const char *text, bool compact_patterns, unsigned flags,
                                                  crpx_alignment **out);
```
### crpx_alignment_is_aligned
```c
bool crpx_alignment_is_aligned (const crpx_alignment *alignment);
```
### crpx_alignment_name
```c
const char *crpx_alignment_name (const crpx_alignment *alignment, size_t taxon);
```
### crpx_alignment_new
Immutable owned copies, unique nonempty taxon names; ASCII sequence symbols are uppercased. Ragged FASTA is allowed unless compact_patterns=true.

```c
crpx_status crpx_alignment_new (const char *const *names, const char *const *sequences, size_t taxa,
                                bool compact_patterns, crpx_alignment **out);
```
### crpx_alignment_pairwise_distance
Pairwise deletion of all non-ACGT/U sites; counts original sites even when patterns are compacted. Saturated JC/K2P returns +INFINITY with OK; no usable sites returns NOT_FOUND. Invalid DNA symbols return INVALID_ARGUMENT.

```c
crpx_status crpx_alignment_pairwise_distance (const crpx_alignment *alignment, size_t a, size_t b,
                                              crpx_sequence_distance model, double *distance, size_t *used_sites);
```
### crpx_alignment_pattern_data
Pattern data are column-major: data[pattern*taxa + taxon]. Missing lengths or ragged data produce no pattern arrays; returned pointers remain valid until free.

```c
const unsigned char *crpx_alignment_pattern_data (const crpx_alignment *alignment);
```
### crpx_alignment_pattern_weights
```c
const size_t *crpx_alignment_pattern_weights (const crpx_alignment *alignment);
```
### crpx_alignment_patterns
```c
size_t crpx_alignment_patterns (const crpx_alignment *alignment);
```
### crpx_alignment_read
```c
crpx_status crpx_alignment_read (const char *path, bool compact_patterns, crpx_alignment **out);
```
### crpx_alignment_read_with_options
```c
crpx_status crpx_alignment_read_with_options (const char *path, bool compact_patterns, unsigned flags,
                                             crpx_alignment **out);
```
### crpx_alignment_sequence
```c
const char *crpx_alignment_sequence (const crpx_alignment *alignment, size_t taxon);
```
### crpx_alignment_site_patterns
```c
const size_t *crpx_alignment_site_patterns (const crpx_alignment *alignment);
```
### crpx_alignment_sites
```c
size_t crpx_alignment_sites (const crpx_alignment *alignment);
```
### crpx_alignment_taxa
```c
size_t crpx_alignment_taxa (const crpx_alignment *alignment);
```
### crpx_alignment_tip_states
Per-pattern 4-state tip vectors; caller allocates >= 4*patterns doubles. Ambiguities have 1 for each allowed state.

```c
crpx_status crpx_alignment_tip_states (const crpx_alignment *alignment, size_t taxon, double *states, size_t capacity);
```
### crpx_alignment_write_fasta
```c
crpx_status crpx_alignment_write_fasta (const crpx_alignment *alignment, const char *path, size_t line_width);
```
### crpx_dna_state_mask
IUPAC DNA state mask A=1 C=2 G=4 T/U=8, ambiguity=union, -/?/X/N=15; unrecognised characters return zero.

```c
uint8_t crpx_dna_state_mask (unsigned char symbol);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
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
crpx_status crpx_alignment_from_text (const char *text, bool compact_patterns, crpx_alignment **out);
crpx_status crpx_alignment_read (const char *path, bool compact_patterns, crpx_alignment **out);
/*! Parse using optional input policies. Unknown flags return INVALID_ARGUMENT. With CAPTURE_CHARSETS, unsupported disjoint/stepped
   CHARSET expressions return UNSUPPORTED, invalid coordinates return PARSE and integer overflow returns OVERFLOW. Default readers
   continue to ignore these declarations.
   Sequences, pattern ordering and DNA state-mask semantics are otherwise identical to the existing readers. */
crpx_status crpx_alignment_from_text_with_options (const char *text, bool compact_patterns, unsigned flags,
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
const char *crpx_alignment_name (const crpx_alignment *alignment, size_t taxon);
const char *crpx_alignment_sequence (const crpx_alignment *alignment, size_t taxon);
crpx_status crpx_alignment_find_taxon (const crpx_alignment *alignment, const char *name, size_t *taxon);
size_t crpx_alignment_patterns (const crpx_alignment *alignment);
/* Pattern data are column-major: data[pattern*taxa + taxon]. Missing lengths or ragged data produce no pattern arrays; returned pointers
   remain valid until free. */
const unsigned char *crpx_alignment_pattern_data (const crpx_alignment *alignment);
const size_t *crpx_alignment_pattern_weights (const crpx_alignment *alignment);
const size_t *crpx_alignment_site_patterns (const crpx_alignment *alignment);
/* IUPAC DNA state mask A=1 C=2 G=4 T/U=8, ambiguity=union, -/?/X/N=15; unrecognised characters return zero. */
uint8_t crpx_dna_state_mask (unsigned char symbol);
/* Pairwise deletion of all non-ACGT/U sites; counts original sites even when patterns are compacted. Saturated JC/K2P returns +INFINITY
   with OK; no usable sites returns NOT_FOUND. Invalid DNA symbols return INVALID_ARGUMENT. */
crpx_status crpx_alignment_pairwise_distance (const crpx_alignment *alignment, size_t a, size_t b,
                                              crpx_sequence_distance model, double *distance, size_t *used_sites);
/* The finite-distance matrix stores saturated estimates and pairs without usable sites as NaN; use pairwise_distance to distinguish those
   cases. */
crpx_status crpx_alignment_distance_matrix (const crpx_alignment *alignment, crpx_sequence_distance model,
                                            crpx_distance_matrix_t *out);
/* Per-pattern 4-state tip vectors; caller allocates >= 4*patterns doubles. Ambiguities have 1 for each allowed state. */
crpx_status crpx_alignment_tip_states (const crpx_alignment *alignment, size_t taxon, double *states, size_t capacity);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
