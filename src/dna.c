/* SPDX-License-Identifier: MIT */
/* Compare, orient and translate IUPAC sequences. */
#include "dna.h"
#include "execution_internal.h"
#include "dna_internal.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

static unsigned
bits (unsigned x)
{
  unsigned n = 0;
  while (x) {
    x &= x - 1;
    n++;
  }
  return n;
}
static void
score_site (crpx_dna_score *s, unsigned x, unsigned y, crpx_dna_policy policy, bool gaps, double bound)
{
  if (x == 32 || y == 32 || (!gaps && (x == 16 || y == 16))) return;
  if (policy == CRPX_DNA_DELETE_AMBIGUOUS && ((x & (x - 1)) || (y & (y - 1)))) return;
  s->compared++;
  if (policy == CRPX_DNA_FRACTIONAL) s->differences += 1 - (double)bits (x & y) / (bits (x) * bits (y));
  else s->differences += policy == CRPX_DNA_COMPATIBLE ? !(x & y) : x != y;
  s->exceeded = s->differences > bound;
}
crpx_status
crpx_dna_compare (const char *a, const char *b, size_t n, crpx_dna_policy policy, bool gaps, double bound,
                  crpx_dna_score *out)
{
  if (!a || !b || !out || (unsigned)policy > CRPX_DNA_FRACTIONAL || !(bound >= 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Integer policies can count sites and errors independently. Finite cutoffs must
     preserve the exact visited prefix, including which malformed symbols are reached. */
  if (isinf (bound) && policy != CRPX_DNA_FRACTIONAL) {
    size_t compared = 0, differences = 0;
    unsigned invalid = 0, limit = gaps ? 32 : 16;
    for (size_t i = 0; i < n; ++i) {
      unsigned x = crpx_dna_symbol (a[i]), y = crpx_dna_symbol (b[i]);
      invalid |= (!x) | (!y);
      unsigned use = (x | y) < limit;
      if (policy == CRPX_DNA_DELETE_AMBIGUOUS) use &= ((x & (x - 1)) | (y & (y - 1))) == 0;
      compared += use;
      differences += use & (policy == CRPX_DNA_COMPATIBLE ? !(x & y) : x != y);
    }
    if (invalid) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    *out = (crpx_dna_score){(double)differences, compared, false};
    return CRPX_OK;
  }
  crpx_dna_score s = {0};
  for (size_t i = 0; i < n && !s.exceeded; i++) {
    unsigned x = crpx_dna_symbol (a[i]), y = crpx_dna_symbol (b[i]);
    if (!x || !y) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    score_site (&s, x, y, policy, gaps, bound);
  }
  *out = s;
  return CRPX_OK;
}
struct crpx_dna_queries {
  size_t n, m, common;
  size_t *index;
  unsigned char *states;
};
void
crpx_dna_queries_free (crpx_dna_queries *q)
{
  if (q) {
    free (q->index);
    free (q->states);
    free (q);
  }
}
crpx_status
crpx_dna_queries_new (const crpx_alignment *a, crpx_dna_queries **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!a || !crpx_alignment_is_aligned (a)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = crpx_alignment_taxa (a), m = crpx_alignment_sites (a);
  if (!n || !m || m > SIZE_MAX / n || m > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_dna_queries *q = calloc (1, sizeof *q);
  if (!q || !(q->states = malloc (n * m)) || !(q->index = malloc (m * sizeof (size_t)))) {
    crpx_dna_queries_free (q);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  q->n = n;
  q->m = m;
  for (size_t i = 0; i < n; i++) {
    const char *p = crpx_alignment_sequence (a, i);
    for (size_t j = 0; j < m; j++) {
      unsigned x = crpx_dna_symbol (p[j]);
      if (!x) {
        crpx_dna_queries_free (q);
        return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      }
      q->states[i * m + j] = (unsigned char)x;
    }
  }
  /* Only identical masks (including missingness) allow sharing under every policy. */
  size_t end = m;
  for (size_t j = 0; j < m; j++) {
    size_t i = 1;
    while (i < n && q->states[i * m + j] == q->states[j]) i++;
    if (i == n) q->index[q->common++] = j;
    else q->index[--end] = j;
  }
  *out = q;
  return CRPX_OK;
}
crpx_status
crpx_dna_queries_compare (const crpx_dna_queries *q, const char *p, size_t m, crpx_dna_policy policy, bool gaps,
                          double bound, crpx_dna_score *out)
{
  if (!q || !p || m != q->m || !out || (unsigned)policy > CRPX_DNA_FRACTIONAL || !(bound >= 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_dna_score shared = {0};
  for (size_t i = 0; i <= q->n; i++) {
    crpx_dna_score s = shared;
    size_t end = i ? m : q->common;
    for (size_t t = i ? q->common : 0; t < end && !s.exceeded; t++) {
      size_t j = q->index[t];
      unsigned x = crpx_dna_symbol (p[j]);
      if (!x) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      score_site (&s, q->states[(i ? i - 1 : 0) * m + j], x, policy, gaps, bound);
    }
    if (i) out[i - 1] = s;
    else shared = s;
  }
  return CRPX_OK;
}
crpx_status
crpx_dna_packed_distance (uint64_t a, uint64_t b, size_t k, unsigned *distance)
{
  if (!distance || k > 32) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  uint64_t x = a ^ b;
  if (k < 32) x &= (UINT64_C (1) << (2 * k)) - 1;
  /* Collapse each differing base to a single bit before counting. */
  x = (x | (x >> 1)) & UINT64_C (0x5555555555555555);
#if defined(__GNUC__) || defined(__clang__)
  *distance = (unsigned)__builtin_popcountll (x);
#else
  *distance = bits ((uint32_t)x) + bits ((uint32_t)(x >> 32));
#endif
  return CRPX_OK;
}
static unsigned
complement (unsigned x)
{ return ((x & 1) << 3) | ((x & 2) << 1) | ((x & 4) >> 1) | ((x & 8) >> 3); }
crpx_status
crpx_dna_reverse_complement (const char *dna, size_t n, char *out)
{
  if (!dna || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < n; i++) {
    unsigned x = crpx_dna_symbol (dna[n - 1 - i]);
    if (!x || x > 15) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    out[i] = "-ACMGRSVTWYHKDBN"[complement (x)];
  }
  out[n] = 0;
  return CRPX_OK;
}
/* NCBI gc.prt, TCAG order. Store only the changed (triplet index, residue) pairs.
   Initiation and termination are independent of the internal meaning of a codon. */
static const char standard_code[] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

crpx_status
crpx_genetic_code_get (unsigned table, crpx_genetic_code *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  static const struct {
    unsigned char id;
    uint64_t starts, stops;
    struct {
      unsigned char index;
      char residue;
    } changes[6];
  } codes[] = {
      /* clang-format off */
    { 1, UINT64_C(0x0000000800080008), UINT64_C(0x0000000000004c00), {{0,0}}},
    { 2, UINT64_C(0x0008000f00000000), UINT64_C(0x0000c00000000c00), {{14,'W'}, {34,'M'}, {46,'*'}, {47,'*'}}},
    { 3, UINT64_C(0x0008000c00000000), UINT64_C(0x0000000000000c00), {{14,'W'}, {16,'T'}, {17,'T'}, {18,'T'}, {19,'T'}, {34,'M'}}},
    { 4, UINT64_C(0x0008000f0008000c), UINT64_C(0x0000000000000c00), {{14,'W'}}},
    { 5, UINT64_C(0x0008000f00000008), UINT64_C(0x0000000000000c00), {{14,'W'}, {34,'M'}, {46,'S'}, {47,'S'}}},
    { 6, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004000), {{10,'Q'}, {11,'Q'}}},
    { 9, UINT64_C(0x0008000800000000), UINT64_C(0x0000000000000c00), {{14,'W'}, {42,'N'}, {46,'S'}, {47,'S'}}},
    {10, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000000c00), {{14,'C'}}},
    {11, UINT64_C(0x0008000f00080008), UINT64_C(0x0000000000004c00), {{0,0}}},
    {12, UINT64_C(0x0000000800080000), UINT64_C(0x0000000000004c00), {{19,'S'}}},
    {13, UINT64_C(0x0008000c00000008), UINT64_C(0x0000000000000c00), {{14,'W'}, {34,'M'}, {46,'G'}, {47,'G'}}},
    {14, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000000800), {{10,'Y'}, {14,'W'}, {42,'N'}, {46,'S'}, {47,'S'}}},
    {15, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004400), {{11,'Q'}}},
    {16, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004400), {{11,'L'}}},
    {21, UINT64_C(0x0008000800000000), UINT64_C(0x0000000000000c00), {{14,'W'}, {34,'M'}, {42,'N'}, {46,'S'}, {47,'S'}}},
    {22, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004440), {{6,'*'}, {11,'L'}}},
    {23, UINT64_C(0x0008000900000000), UINT64_C(0x0000000000004c04), {{2,'*'}}},
    {24, UINT64_C(0x0008000800080008), UINT64_C(0x0000000000000c00), {{14,'W'}, {46,'S'}, {47,'K'}}},
    {25, UINT64_C(0x0008000800000008), UINT64_C(0x0000000000000c00), {{14,'G'}}},
    {26, UINT64_C(0x0000000800080000), UINT64_C(0x0000000000004c00), {{19,'A'}}},
    {27, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004000), {{10,'Q'}, {11,'Q'}, {14,'W'}}},
    {28, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004c00), {{10,'Q'}, {11,'Q'}, {14,'W'}}},
    {29, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004000), {{10,'Y'}, {11,'Y'}}},
    {30, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000004000), {{10,'E'}, {11,'E'}}},
    {31, UINT64_C(0x0000000800000000), UINT64_C(0x0000000000000c00), {{10,'E'}, {11,'E'}, {14,'W'}}},
    {32, UINT64_C(0x0008000f00080008), UINT64_C(0x0000000000004400), {{11,'W'}}},
    {33, UINT64_C(0x0008000800080008), UINT64_C(0x0000000000000800), {{10,'Y'}, {14,'W'}, {46,'S'}, {47,'K'}}},
    {34, UINT64_C(0x0008000f00080008), UINT64_C(0x0000000000004400), {{11,'O'}}},
      /* clang-format on */
  };
  for (size_t t = 0; t < sizeof codes / sizeof *codes; ++t) {
    if (table != codes[t].id) continue;
    memcpy (out->residues, standard_code, sizeof standard_code);
    out->starts = codes[t].starts;
    out->stops = codes[t].stops;
    for (size_t j = 0; j < 6 && codes[t].changes[j].residue; ++j)
      out->residues[codes[t].changes[j].index] = codes[t].changes[j].residue;
    return CRPX_OK;
  }
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__, "Unknown NCBI genetic code number.");
  return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
}

static char
translate_codon (const unsigned *x, const char *code)
{
  static const unsigned mask[] = {8, 2, 1, 4};
  char aa = 0;
  for (unsigned i = 0; i < 4; i++)
    if (x[0] & mask[i])
      for (unsigned j = 0; j < 4; j++)
        if (x[1] & mask[j])
          for (unsigned k = 0; k < 4; k++)
            if (x[2] & mask[k]) {
              char c = code[16 * i + 4 * j + k];
              if (aa && aa != c) return 'X';
              aa = c;
            }
  return aa;
}
static crpx_status
translate (const char *dna, size_t n, unsigned frame, bool reverse, const char *code, const crpx_genetic_code *cds,
           char *out)
{
  if (!dna || !out || frame > 2) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (cds && (n < frame + 6 || (n - frame) % 3)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  unsigned codon[3];
  size_t count = 0;
  for (size_t i = 0; i < n; i++) {
    unsigned x = crpx_dna_symbol (dna[reverse ? n - 1 - i : i]);
    if (!x || x > 15) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    if (i < frame) continue;
    size_t t = (i - frame) % 3;
    codon[t] = reverse ? complement (x) : x;
    if (t != 2) continue;
    char aa = translate_codon (codon, code);
    if (cds && (!count || i == n - 1)) {
      /* Resolve an ambiguous boundary only if all expansions qualify. */
      uint64_t mask = !count ? cds->starts : cds->stops;
      char boundary[64];
      for (unsigned j = 0; j < 64; ++j) boundary[j] = (mask >> j) & 1 ? 'Y' : 'N';
      if (translate_codon (codon, boundary) != 'Y') goto invalid_cds;
      aa = !count ? 'M' : '*';
    } else if (cds && aa == '*') goto invalid_cds;
    out[count++] = aa;
  }
  out[count] = 0;
  return CRPX_OK;
invalid_cds:
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                           "Check the start, stop and internal codons against the selected NCBI table.");
  return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
}

crpx_status
crpx_dna_translate (const char *dna, size_t n, unsigned frame, bool reverse, const char *code, char *out)
{ return translate (dna, n, frame, reverse, code ? code : standard_code, NULL, out); }

crpx_status
crpx_dna_translate_code (const char *dna, size_t n, unsigned frame, bool reverse, unsigned table, bool complete_cds,
                         char *out)
{
  crpx_genetic_code code;
  crpx_status status = crpx_genetic_code_get (table, &code);
  if (status) return status;
  return translate (dna, n, frame, reverse, code.residues, complete_cds ? &code : NULL, out);
}

crpx_status
crpx_gff3_cds_new (const crpx_gff3 *doc, const size_t *ids, size_t n, char **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!doc || !ids || !n) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const crpx_gff3_feature *prev = NULL;
  const char *seq = NULL;
  size_t len = 0, used = 0;
  char *result = NULL;
  for (int pass = 0; pass < 2; pass++) {
    used = 0;
    prev = NULL;
    for (size_t i = 0; i < n; i++) {
      const crpx_gff3_feature *f = crpx_gff3_feature_at (doc, ids[i]);
      if (!f || strcmp (f->type, "CDS") || f->phase < 0 || (f->strand != '+' && f->strand != '-')) goto invalid;
      bool rev = f->strand == '-';
      if (!i && !pass) {
        crpx_status s = crpx_gff3_sequence (doc, f->seqid, &seq, &len);
        if (s) return CRPX_REPORT_STATUS (s);
      }
      if (f->end > len || f->end <= f->start) goto invalid;
      if (prev && (prev->strand != f->strand || strcmp (prev->seqid, f->seqid) ||
                   (rev ? prev->start < f->end : prev->end > f->start) || (size_t)f->phase != (3 - used % 3) % 3))
        goto invalid;
      /* Internal phases describe bases completing the preceding codon. Keep those bases. */
      size_t skip = i ? 0 : (size_t)f->phase;
      if (skip > f->end - f->start) goto invalid;
      size_t span = (size_t)(f->end - f->start) - skip;
      if (pass) {
        if (rev) {
          crpx_status s = crpx_dna_reverse_complement (seq + f->start, span, result + used);
          if (s) {
            free (result);
            return s;
          }
        } else memcpy (result + used, seq + f->start + skip, span);
      }
      used += span;
      prev = f;
    }
    if (!pass) {
      result = malloc (used + 1);
      if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    }
  }
  result[used] = 0;
  *out = result;
  return CRPX_OK;
invalid:
  free (result);
  return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
}

typedef struct {
  const char *reference;
  const char *const *rows;
  size_t length;
  crpx_dna_policy policy;
  bool gaps;
  double bound;
  crpx_dna_score *results;
} dna_batch;

static crpx_status
compare_row (void *data, size_t i, unsigned worker)
{
  (void)worker;
  const dna_batch *b = data;
  return crpx_dna_compare (b->reference, b->rows[i], b->length, b->policy, b->gaps, b->bound, b->results + i);
}

crpx_status
crpx_dna_compare_batch (const char *reference, const char *const *rows, size_t count, size_t length,
                        crpx_dna_policy policy, bool gaps, double bound, crpx_dna_score *results,
                        const crpx_execution_options *options, crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!reference || !rows || !results || (unsigned)policy > CRPX_DNA_FRACTIONAL || !(bound >= 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*results)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  /* Bound dispatch frequency on short rows. Long rows can already amortise a dispatch. */
  size_t grain = crpx_batch_block (16384, length);
  crpx_execution_options plan = crpx_batch_plan (options, grain);
  dna_batch b = {reference, rows, length, policy, gaps, bound, results};
  return crpx_batch_run (count, compare_row, &b, &plan, statuses);
}
