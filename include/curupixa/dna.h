/* SPDX-License-Identifier: MIT */
/*! \file dna.h
    \brief Compare, orient and translate IUPAC sequences. */
#ifndef CURUPIXA_DNA_H
#define CURUPIXA_DNA_H
#include "execution.h"
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "gff3_format.h"
typedef enum { CRPX_DNA_EXACT, CRPX_DNA_DELETE_AMBIGUOUS, CRPX_DNA_COMPATIBLE, CRPX_DNA_FRACTIONAL } crpx_dna_policy;
typedef struct {
  double differences;
  size_t compared;
  bool exceeded;
} crpx_dna_score;
/* Equal lengths. Case and U/T are equivalent. '?' and '-' are skipped unless gaps_as_state treats
   '-' as a fifth state. X=N. Fractional mismatches assume independent uniform draws from each set.
   Stop on strictly exceeding bound (+infinity for full score). Only the visited prefix is validated. */
crpx_status crpx_dna_compare (const char *a, const char *b, size_t length, crpx_dna_policy policy, bool gaps_as_state,
                              double bound, crpx_dna_score *out);
/* Prepared queries share invariant columns. Immutable owned copy. Write one score per input row.
   On truncation compared counts evaluated sites, in invariant-first order. */
typedef struct crpx_dna_queries crpx_dna_queries;
crpx_status crpx_dna_queries_new (const crpx_alignment *queries, crpx_dna_queries **out);
void crpx_dna_queries_free (crpx_dna_queries *queries);
crpx_status crpx_dna_queries_compare (const crpx_dna_queries *queries, const char *reference, size_t length,
                                      crpx_dna_policy policy, bool gaps_as_state, double bound, crpx_dna_score *out);
/* Hamming distance on the low k two-bit pairs (k=0..32). */
crpx_status crpx_dna_packed_distance (uint64_t a, uint64_t b, size_t k, unsigned *distance);
/* NCBI translation tables. Indices use TCAG order at each position. Residues are the
   internal translation (including '*' for a fixed stop), with a terminating NUL. Bit i
   records whether triplet i can initiate or terminate a complete coding sequence. */
typedef struct {
  char residues[65];
  uint64_t starts, stops;
} crpx_genetic_code;
crpx_status crpx_genetic_code_get (unsigned table, crpx_genetic_code *out);
/* Translate in the selected frame and strand with an NCBI table number. complete_cds=false
   translates internal residues as in crpx_dna_translate. For a complete CDS require whole
   codons after the frame offset, a valid start and stop for every IUPAC resolution, and no
   definite internal stops. Emit M and a terminal '*'. Supply floor(length/3)+1 bytes. */
crpx_status crpx_dna_translate_with_ncbi_code (const char *dna, size_t length, unsigned frame, bool reverse,
                                               unsigned table, bool complete_cds, char *protein);

/* Non-overlapping output buffers need length+1 or floor(length/3)+1 bytes respectively.
   Frame 0..2 starts at the selected strand's 5' end. Ignore incomplete final codon.
   code=NULL uses standard code. Alternatively provide 64 amino acids in NCBI TCAG order, '*' for stop.
   Ambiguous codons give a shared translation or X. Gaps and '?' are invalid. */
crpx_status crpx_dna_reverse_complement (const char *dna, size_t length, char *out);
crpx_status crpx_dna_translate (const char *dna, size_t length, unsigned frame, bool reverse, const char *code,
                                char *protein);
/* Supply CDS feature indices in transcription order for one transcript, same sequence and strand.
   Skip the initial phase, check later phases at junctions. Caller frees the returned string with free(). */
crpx_status crpx_gff3_cds_new (const crpx_gff3 *document, const size_t *features, size_t n, char **out);
/*! Compare one reference with count equal-length rows under the scalar prefix and ambiguity rules.
   One output per row. Only results with OK status are valid. See crpx_batch_run for diagnostics. */
crpx_status crpx_dna_compare_batch (const char *reference, const char *const *rows, size_t count, size_t length,
                                    crpx_dna_policy policy, bool gaps_as_state, double bound, crpx_dna_score *results,
                                    const crpx_execution_options *options, crpx_status *statuses);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_dna_translate_code (const char *dna, size_t length, unsigned frame, bool reverse, unsigned table,
                                     bool complete_cds, char *protein);

#ifdef __cplusplus
}
#endif
#endif
