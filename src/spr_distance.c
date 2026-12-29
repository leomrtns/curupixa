/* Adapted from genefam-dist/lib/topology_splitset.c and guenomu.
 * Copyright (C) 2009-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Calculate the historical greedy dSPR approximation from ordinary or previously prepared splitsets. */
#include "spr_distance.h"
#include "execution_internal.h"
#include "hashtable.h"
#include "tip_correspondence.h"
#include "assignment.h"
#include "lowlevel_algorithms.h"
#include <stdlib.h>
#include <string.h>

typedef struct {
  uint64_t *words;
  size_t ones, nwords;
} spr_row;
typedef struct {
  spr_row *rows;
  uint64_t *storage;
  size_t count, capacity, stride;
} spr_set;
typedef struct {
  size_t first, last;
} spr_group;
typedef struct {
  spr_group *groups;
  size_t *next, *taxa, *round_ends;
  size_t capacity, used_taxa, rounds;
  bool ready;
} spr_trace;
struct crpx_spr_workspace {
  spr_set a, b, agree, disagree;
  double *costs;
  size_t *assignment, *indices;
  size_t assignment_capacity, index_capacity, bits;
  crpx_assignment_workspace *packed_assignment;
  uint64_t *scratch;
  size_t scratch_words;
  bool record_pruned_taxa;
  spr_trace trace;
};
static size_t
popcount (uint64_t x)
{
  /* Portable constant-work population count; no target-specific CPU requirement. */
  x -= (x >> 1) & UINT64_C (0x5555555555555555);
  x = (x & UINT64_C (0x3333333333333333)) + ((x >> 2) & UINT64_C (0x3333333333333333));
  x = (x + (x >> 4)) & UINT64_C (0x0f0f0f0f0f0f0f0f);
  return (size_t)((x * UINT64_C (0x0101010101010101)) >> 56);
}
static uint64_t
mask (size_t bits)
{
  return bits % 64 ? (UINT64_C (1) << (bits % 64)) - 1 : UINT64_MAX;
}
static size_t
words_for (size_t bits)
{
  return bits / 64 + (bits % 64 != 0);
}
static void
set_free (spr_set *s)
{
  free (s->rows);
  free (s->storage);
  memset (s, 0, sizeof (*s));
}
static void
trace_clear (spr_trace *trace)
{
  free (trace->groups);
  free (trace->next);
  free (trace->taxa);
  free (trace->round_ends);
  *trace = (spr_trace){0};
}

void
crpx_spr_workspace_set_record_pruned_taxa (crpx_spr_workspace *w, bool record_pruned_taxa)
{
  if (!w || w->record_pruned_taxa == record_pruned_taxa) return;
  w->record_pruned_taxa = record_pruned_taxa;
  if (!record_pruned_taxa) trace_clear (&w->trace);
}

size_t
crpx_spr_workspace_prune_count (const crpx_spr_workspace *w)
{
  return w && w->trace.ready ? w->trace.rounds : 0;
}

const size_t *
crpx_spr_workspace_pruned_taxa (const crpx_spr_workspace *w, size_t round, size_t *count)
{
  if (count) *count = 0;
  if (round >= crpx_spr_workspace_prune_count (w)) return NULL;
  size_t start = round ? w->trace.round_ends[round - 1] : 0;
  if (count) *count = w->trace.round_ends[round] - start;
  return w->trace.taxa + start;
}

void
crpx_spr_workspace_clear (crpx_spr_workspace *w)
{
  if (!w) return;
  set_free (&w->a);
  set_free (&w->b);
  set_free (&w->agree);
  set_free (&w->disagree);
  free (w->costs);
  free (w->assignment);
  free (w->indices);
  free (w->scratch);
  crpx_assignment_workspace_free (w->packed_assignment);
  trace_clear (&w->trace);
  bool record_pruned_taxa = w->record_pruned_taxa;
  memset (w, 0, sizeof (*w));
  w->record_pruned_taxa = record_pruned_taxa;
}
crpx_status
crpx_spr_workspace_new (crpx_spr_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_spr_workspace_free (crpx_spr_workspace *w)
{
  if (w) { crpx_spr_workspace_clear (w); free (w); }
}
size_t
crpx_spr_workspace_storage_size (const crpx_spr_workspace *w)
{
  if (!w) return 0;
  const spr_set *sets[] = {&w->a, &w->b, &w->agree, &w->disagree};
  size_t n = sizeof (*w);
  for (size_t i = 0; i < 4; ++i) n += sets[i]->capacity * (sizeof (spr_row) + sets[i]->stride * sizeof (uint64_t));
  if (w->packed_assignment)
    n += sizeof (*w->packed_assignment) +
         w->packed_assignment->rows * (3 * sizeof (long double) + 4 * sizeof (size_t) + 2);
  return n + w->assignment_capacity * w->assignment_capacity * sizeof (double) +
         (w->assignment_capacity + w->index_capacity) * sizeof (size_t) + w->scratch_words * sizeof (uint64_t) +
         w->trace.capacity * (sizeof (spr_group) + 3 * sizeof (size_t));
}

/* Active split bits own disjoint linked lists of original taxon indices. Merge collapsed groups in constant time and copy taxa only when
   pruned. */
static crpx_status
trace_prepare (spr_trace *trace, size_t bits)
{
  if (bits > trace->capacity) {
    if (bits > SIZE_MAX / sizeof (spr_group) || bits > SIZE_MAX / sizeof (size_t))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    spr_trace fresh = {.capacity = bits};
    fresh.groups = malloc (bits * sizeof (*fresh.groups));
    fresh.next = malloc (bits * sizeof (*fresh.next));
    fresh.taxa = malloc (bits * sizeof (*fresh.taxa));
    fresh.round_ends = malloc (bits * sizeof (*fresh.round_ends));
    if (!fresh.groups || !fresh.next || !fresh.taxa || !fresh.round_ends) {
      trace_clear (&fresh);
      return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    }
    trace_clear (trace);
    *trace = fresh;
  }
  trace->rounds = trace->used_taxa = 0;
  for (size_t bit = 0; bit < bits; ++bit) {
    trace->groups[bit] = (spr_group){bit, bit};
    trace->next[bit] = SIZE_MAX;
  }
  return CRPX_OK;
}

static void
trace_merge (spr_trace *trace, size_t first, size_t second)
{
  spr_group *kept = trace->groups + first;
  spr_group removed = trace->groups[second];
  trace->next[kept->last] = removed.first;
  kept->last = removed.last;
}

static void
trace_prune (spr_trace *trace, const size_t *bits, size_t count)
{
  for (size_t i = 0; i < count; ++i)
    for (size_t taxon = trace->groups[bits[i]].first; taxon != SIZE_MAX; taxon = trace->next[taxon])
      trace->taxa[trace->used_taxa++] = taxon;
  trace->round_ends[trace->rounds++] = trace->used_taxa;
}
static crpx_status
set_reserve (spr_set *s, size_t rows, size_t words)
{
  if (rows <= s->capacity && words <= s->stride) { s->count = 0; return CRPX_OK; }
  size_t capacity = rows > s->capacity ? rows : s->capacity, stride = words > s->stride ? words : s->stride;
  if (capacity > SIZE_MAX / sizeof (spr_row) || (stride && capacity > SIZE_MAX / stride / sizeof (uint64_t)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  spr_row *r = capacity ? calloc (capacity, sizeof (*r)) : NULL;
  uint64_t *storage = capacity && stride ? calloc (capacity * stride, sizeof (*storage)) : NULL;
  if (capacity && (!r || !storage)) { free (r); free (storage); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  set_free (s);
  s->rows = r;
  s->storage = storage;
  s->capacity = capacity;
  s->stride = stride;
  for (size_t i = 0; i < capacity; ++i) r[i].words = storage + i * stride;
  return CRPX_OK;
}
static void
restrict_row (spr_row *r, size_t bits)
{
  r->nwords = words_for (bits);
  r->ones = 0;
  if (!r->nwords) return;
  r->words[r->nwords - 1] &= mask (bits);
  for (size_t i = 0; i < r->nwords; ++i) r->ones += popcount (r->words[i]);
}
static void
normalise (spr_row *r, size_t bits)
{
  restrict_row (r, bits);
  if (!r->nwords) return;
  /* Match the reference orientation: equal-size sides retain bit zero. */
  if (r->ones > bits - r->ones || (r->ones == bits - r->ones && !(r->words[0] & 1))) {
    for (size_t i = 0; i < r->nwords; ++i) r->words[i] = ~r->words[i];
    r->words[r->nwords - 1] &= mask (bits);
    r->ones = bits - r->ones;
  }
}
static bool
equal (const spr_row *a, const spr_row *b)
{
  return a->ones == b->ones && !memcmp (a->words, b->words, a->nwords * sizeof (uint64_t));
}
static int
compare_rows (const void *left, const void *right)
{
  const spr_row *a = left, *b = right;
  if (a->ones != b->ones) return a->ones > b->ones ? 1 : -1;
  for (size_t i = a->nwords; i > 0; --i)
    if (a->words[i - 1] != b->words[i - 1]) return a->words[i - 1] > b->words[i - 1] ? 1 : -1;
  return 0;
}
static void
row_copy (spr_row *to, const spr_row *from)
{
  memcpy (to->words, from->words, from->nwords * sizeof (uint64_t));
  to->nwords = from->nwords;
  to->ones = from->ones;
}
static void
erase (spr_set *s, size_t i)
{
  spr_row tmp = s->rows[i];
  s->rows[i] = s->rows[--s->count];
  s->rows[s->count] = tmp;
}
static void
reduce_rows (spr_set *s, size_t bits)
{
  for (size_t i = 0; i < s->count;) {
    normalise (s->rows + i, bits);
    if (s->rows[i].ones < 2) erase (s, i);
    else ++i;
  }
}
static void
sort_unique (spr_set *s)
{
  if (s->count > 1) qsort (s->rows, s->count, sizeof (spr_row), compare_rows);
  /* Do not overwrite row descriptors: each owns a distinct slice of storage. */
  for (size_t i = 1; i < s->count;) {
    if (equal (s->rows + i, s->rows + i - 1)) {
      spr_row removed = s->rows[i];
      memmove (s->rows + i, s->rows + i + 1, (s->count - i - 1) * sizeof (spr_row));
      s->rows[--s->count] = removed;
    } else ++i;
  }
}
static void
simplify (spr_set *s, size_t bits)
{
  reduce_rows (s, bits);
  sort_unique (s);
}
static void
discard_known_agreements (spr_set *s, const spr_set *known)
{
  for (size_t i = 0; i < s->count;) {
    size_t j = 0;
    for (; j < known->count; ++j) if (equal (s->rows + i, known->rows + j)) break;
    if (j < known->count) erase (s, i);
    else ++i;
  }
}
static void
agreement (crpx_spr_workspace *w, bool biomc2)
{
  for (size_t i = 0; i < w->a.count;) {
    size_t j = 0;
    for (; j < w->b.count; ++j) if (equal (w->a.rows + i, w->b.rows + j)) break;
    if (j == w->b.count) { ++i; continue; }
    row_copy (w->agree.rows + w->agree.count++, w->a.rows + i);
    erase (&w->a, i);
    erase (&w->b, j);
  }
  if (biomc2) { discard_known_agreements (&w->a, &w->agree); discard_known_agreements (&w->b, &w->agree); }
}
static void
bit_set (spr_row *r, size_t i, bool value)
{
  uint64_t bit = UINT64_C (1) << (i % 64);
  if (value) r->words[i / 64] |= bit;
  else r->words[i / 64] &= ~bit;
}
static bool
bit_get (const spr_row *r, size_t i)
{
  return (r->words[i / 64] >> (i % 64)) & 1;
}
static void
replace_bit (crpx_spr_workspace *w, size_t to, size_t from)
{
  spr_set *sets[] = {&w->a, &w->b, &w->agree};
  for (size_t k = 0; k < 3; ++k)
    for (size_t i = 0; i < sets[k]->count; ++i) bit_set (sets[k]->rows + i, to, bit_get (sets[k]->rows + i, from));
  if (w->record_pruned_taxa) w->trace.groups[to] = w->trace.groups[from];
}
static void
resize_sets (crpx_spr_workspace *w, bool biomc2)
{
  spr_set *sets[] = {&w->a, &w->b, &w->agree};
  for (size_t i = 0; i < 3; ++i) {
    reduce_rows (sets[i], w->bits);
    if (!biomc2) sort_unique (sets[i]);
  }
}
static void
compress_agreement (crpx_spr_workspace *w, bool biomc2, bool tree_splits)
{
  bool collapsed = false;
  for (;;) {
    size_t i = w->agree.count;
    for (size_t j = 0; j < w->agree.count; ++j) if (w->agree.rows[j].ones == 2) {
      /* Preserve the canonical smallest-cherry tie rule without sorting the entire set after each collapse. */
      if (i == w->agree.count || (tree_splits && compare_rows (w->agree.rows + j, w->agree.rows + i) < 0)) i = j;
      if (!tree_splits) break;
    }
    if (i == w->agree.count) break;
    collapsed = true;
    size_t first = SIZE_MAX, second = SIZE_MAX;
    for (size_t bit = 0; bit < w->bits; ++bit) if (bit_get (w->agree.rows + i, bit)) {
      if (first == SIZE_MAX) first = bit;
      else { second = bit; break; }
    }
    if (w->record_pruned_taxa) trace_merge (&w->trace, first, second);
    if (second < w->bits - 1) replace_bit (w, second, w->bits - 1);
    --w->bits;
    if (biomc2) {
      /* The sampler carries unmatched rows, in their current order and orientation, until the next actual prune. */
      for (size_t j = 0; j < w->a.count; ++j) restrict_row (w->a.rows + j, w->bits);
      for (size_t j = 0; j < w->b.count; ++j) restrict_row (w->b.rows + j, w->bits);
      reduce_rows (&w->agree, w->bits);
    } else if (tree_splits) reduce_rows (&w->agree, w->bits);
    else resize_sets (w, false);
  }
  /* Restriction commutes with complementing a split. Unmatched rows need their new cardinalities and canonical orientations only before
     matching resumes. Agreement duplicates do not change the smallest cherry; deduplicate all sets once at the end. This retains the
     original pruning/tie semantics, for compatible tree-derived splits, with no extra scratch storage. Arbitrary packed inputs retain eager
     reduction. If nothing collapsed, retain the unmatched row order because it breaks assignment ties. */
  if (tree_splits && collapsed) resize_sets (w, false);
}
static crpx_status
assign (crpx_spr_workspace *w, bool find_prunes, bool use_jv, uint64_t *score)
{
  size_t n = w->a.count > w->b.count ? w->a.count : w->b.count;
  *score = 0;
  w->disagree.count = 0;
  if (!n) return CRPX_OK;
  if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof (double) || (long double)n * (w->bits / 2) > 9007199254740992.0L)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (n > w->assignment_capacity) {
    double *costs = malloc (n * n * sizeof (double));
    size_t *a = malloc (n * sizeof (size_t));
    if (!costs || !a) { free (costs); free (a); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
    free (w->costs);
    free (w->assignment);
    w->costs = costs;
    w->assignment = a;
    w->assignment_capacity = n;
  }
  if (use_jv && (!w->packed_assignment || w->packed_assignment->rows < n)) {
    crpx_assignment_workspace *next = NULL;
    crpx_status status = crpx_assignment_workspace_new (n, n, &next);
    if (status != CRPX_OK) return status;
    crpx_assignment_workspace_free (w->packed_assignment);
    w->packed_assignment = next;
  }
  memset (w->costs, 0, n * n * sizeof (double));
  for (size_t i = 0; i < w->a.count; ++i)
    for (size_t j = 0; j < w->b.count; ++j) {
      size_t ones = 0;
      for (size_t k = 0; k < words_for (w->bits); ++k) ones += popcount (w->a.rows[i].words[k] ^ w->b.rows[j].words[k]);
      if (w->bits - ones < ones) ones = w->bits - ones;
      w->costs[i * n + j] = (double)ones;
    }
  double total;
  crpx_status status =
      use_jv ? crpx_assignment_solve_jv_with_workspace (w->packed_assignment, w->costs, n, n, w->assignment, &total)
             : crpx_assignment_solve_hungarian (w->costs, n, n, w->assignment, &total);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  *score = (uint64_t)total;
  if (!find_prunes) return CRPX_OK;
  for (size_t i = 0; i < w->a.count; ++i) if (w->assignment[i] < w->b.count) {
    spr_row *r = w->disagree.rows + w->disagree.count++;
    for (size_t k = 0; k < words_for (w->bits); ++k)
      r->words[k] = w->a.rows[i].words[k] ^ w->b.rows[w->assignment[i]].words[k];
    normalise (r, w->bits);
  }
  sort_unique (&w->disagree);
  return CRPX_OK;
}
static bool
subset (const spr_row *container, const spr_row *part, bool complement, size_t bits)
{
  for (size_t i = 0; i < part->nwords; ++i) {
    uint64_t word = complement ? ~container->words[i] : container->words[i];
    if (i + 1 == part->nwords) word &= mask (bits);
    if ((word & part->words[i]) != part->words[i]) return false;
  }
  return true;
}
typedef struct {
  const crpx_splitset *splitset;
  const uint64_t *const *packed;
  size_t count;
} spr_input;

static crpx_status
load_set (spr_set *to, spr_input input, size_t bits)
{
  size_t width = words_for (bits);
  for (size_t i = 0; i < input.count; ++i) {
    const uint64_t *source;
    if (input.splitset) {
      const struct crpx_bipartition_struct *b = crpx_splitset_get (input.splitset, i);
      if (crpx_bipartition_size (b) != bits) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      source = crpx_bipartition_words (b, NULL);
    } else source = input.packed[i];
    if (!source) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    spr_row *r = to->rows + to->count++;
    memcpy (r->words, source, width * sizeof (uint64_t));
  }
  simplify (to, bits);
  return CRPX_OK;
}

/* Count shared sorted rows without disturbing the order used by pruning. */
static size_t
count_shared (const spr_set *a, const spr_set *b)
{
  size_t i = 0, j = 0, shared = 0;
  while (i < a->count && j < b->count) {
    int order = compare_rows (a->rows + i, b->rows + j);
    if (order <= 0) ++i;
    if (order >= 0) ++j;
    if (!order) ++shared;
  }
  return shared;
}

static crpx_status
prepare_pruning (crpx_spr_workspace *w, size_t bits, size_t words, size_t smaller)
{
  crpx_status status = set_reserve (&w->disagree, smaller, words);
  if (status != CRPX_OK) return status;
  if (bits > w->index_capacity) {
    if (bits > SIZE_MAX / sizeof (size_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    size_t *indices = malloc (bits * sizeof (size_t));
    if (!indices) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    free (w->indices);
    w->indices = indices;
    w->index_capacity = bits;
  }
  if (words > w->scratch_words) {
    if (words > SIZE_MAX / sizeof (uint64_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    uint64_t *scratch = malloc (words * sizeof (uint64_t));
    if (!scratch) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    free (w->scratch);
    w->scratch = scratch;
    w->scratch_words = words;
  }
  return w->record_pruned_taxa ? trace_prepare (&w->trace, bits) : CRPX_OK;
}

static crpx_status
compare_inputs (spr_input a, spr_input b, size_t bits, crpx_spr_workspace *w, crpx_spr_measure measure,
                bool full_metrics, size_t max_spr, crpx_spr_result *out)
{
  size_t words = words_for (bits), smaller = a.count < b.count ? a.count : b.count;
  crpx_status status = set_reserve (&w->a, a.count, words);
  if (status == CRPX_OK) status = set_reserve (&w->b, b.count, words);
  if (status == CRPX_OK) status = load_set (&w->a, a, bits);
  if (status == CRPX_OK) status = load_set (&w->b, b, bits);
  if (status != CRPX_OK) return status;
  if (w->a.count > SIZE_MAX - w->b.count) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_spr_result result = {.rf = w->a.count + w->b.count - 2 * count_shared (&w->a, &w->b)};
  if (measure == CRPX_SPR_COMPARE_RF || !result.rf) { *out = result; return CRPX_OK; }

  status = set_reserve (&w->agree, smaller, words);
  if (status != CRPX_OK) return status;
  w->bits = bits;
  if (full_metrics || measure == CRPX_SPR_COMPARE_HDIST) {
    agreement (w, false);
    status = assign (w, false, !full_metrics, &result.hdist);
    if (status != CRPX_OK) return status;
    if (measure == CRPX_SPR_COMPARE_HDIST) { *out = result; return CRPX_OK; }
    /* Rebuild: agreement compression must retain the full trees' common edges. */
    w->a.count = w->b.count = w->agree.count = 0;
    status = load_set (&w->a, a, bits);
    if (status == CRPX_OK) status = load_set (&w->b, b, bits);
    if (status != CRPX_OK) return status;
  }
  status = prepare_pruning (w, bits, words, smaller);
  if (status != CRPX_OK) return status;
  bool first_assignment = true;
  bool biomc2 = measure == CRPX_SPR_COMPARE_DSPR_BIOMC2;
  for (;;) {
    agreement (w, biomc2);
    /* Opaque splitsets come from tree extraction and have compatible rows. Packed callers can supply arbitrary rows. */
    compress_agreement (w, biomc2, a.splitset && b.splitset);
    if (!w->a.count || !w->b.count) break;
    uint64_t cost;
    status = assign (w, true, biomc2, &cost);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    if (first_assignment) { result.reduced_hdist = cost; first_assignment = false; }
    if (!w->disagree.count) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
    spr_row prune = {w->scratch, 0, words_for (w->bits)};
    row_copy (&prune, w->disagree.rows);
    if (prune.ones > 1) {
      bool found = false;
      for (size_t i = 0; i < w->disagree.count && !found; ++i)
        for (size_t j = 0; j < w->agree.count; ++j) if (equal (w->disagree.rows + i, w->agree.rows + j)) {
          row_copy (&prune, w->disagree.rows + i);
          found = true;
          break;
        }
      for (size_t i = 0; i < w->a.count; ++i)
        if (!subset (w->a.rows + i, &prune, false, w->bits) && !subset (w->a.rows + i, &prune, true, w->bits)) {
          ++result.spr_extra;
          break;
        }
    }
    if (prune.ones >= w->bits || (!prune.ones && !biomc2)) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
    if (++result.spr > max_spr) break;
    size_t n = w->bits - prune.ones, used = 0;
    for (size_t bit = 0; bit < w->bits; ++bit) if (bit_get (&prune, bit)) w->indices[used++] = bit;
    if (w->record_pruned_taxa && used) trace_prune (&w->trace, w->indices, used);
    /* Reference tail-swap restriction preserves its deterministic tie behaviour. */
    size_t low = 0, high = prune.ones;
    for (size_t tail = w->bits; tail > n;) {
      --tail;
      if (w->indices[low] >= n) break;
      if (high && tail == w->indices[high - 1]) --high;
      else replace_bit (w, w->indices[low++], tail);
    }
    w->bits = n;
    resize_sets (w, biomc2);
  }
  if (w->record_pruned_taxa) w->trace.ready = true;
  *out = result;
  return CRPX_OK;
}

crpx_status
crpx_splitset_spr_distance (const crpx_splitset *a, const crpx_splitset *b, crpx_spr_workspace *w, crpx_spr_result *out)
{
  if (w && w->record_pruned_taxa) w->trace.ready = false;
  if (!a || !b || !w || !out || crpx_splitset_taxa (a) != crpx_splitset_taxa (b))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  spr_input left = {.splitset = a, .count = crpx_splitset_count (a)};
  spr_input right = {.splitset = b, .count = crpx_splitset_count (b)};
  return compare_inputs (left, right, crpx_splitset_taxa (a), w, CRPX_SPR_COMPARE_DSPR, true, SIZE_MAX, out);
}

crpx_status
crpx_spr_compare_packed (const uint64_t *const *a, size_t a_count, const uint64_t *const *b, size_t b_count,
                         size_t taxa, crpx_spr_workspace *w, crpx_spr_measure measure, size_t max_spr,
                         crpx_spr_result *out)
{
  if (w && w->record_pruned_taxa) w->trace.ready = false;
  if ((!a && a_count) || (!b && b_count) || !taxa || !w || !out || measure < CRPX_SPR_COMPARE_RF ||
      measure > CRPX_SPR_COMPARE_DSPR_BIOMC2)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  spr_input left = {.packed = a, .count = a_count};
  spr_input right = {.packed = b, .count = b_count};
  return compare_inputs (left, right, taxa, w, measure, false, max_spr, out);
}
/* Tree adapters share explicit taxon mapping; no analysis state is attached to nodes. */
crpx_status
crpx_tree_spr_distance (const crpx_tree *a, const crpx_tree *b, crpx_spr_workspace *w, crpx_spr_result *result)
{
  if (w && w->record_pruned_taxa) w->trace.ready = false;
  if (!a || !b || !w || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tip_correspondence *correspondence = NULL;
  crpx_splitset *first = NULL, *second = NULL;
  crpx_status status = crpx_tip_correspondence_new (a, b, &correspondence);
  if (status == CRPX_OK) status = crpx_splitset_new_from_tree (a, correspondence->first, correspondence->taxa, &first);
  if (status == CRPX_OK)
    status = crpx_splitset_new_from_tree (b, correspondence->second, correspondence->taxa, &second);
  if (status == CRPX_OK) status = crpx_splitset_spr_distance (first, second, w, result);
  crpx_tip_correspondence_free (correspondence);
  crpx_splitset_free (first);
  crpx_splitset_free (second);
  return CRPX_REPORT_STATUS (status);
}

typedef struct {
  const crpx_tree *const *trees;
  const crpx_splitset *reference;
  crpx_hashtable_t labels;
  size_t taxa;
  crpx_node_id *tips;
  crpx_spr_workspace *const *workspaces;
  crpx_spr_result *results;
} spr_batch;

/* Index the reference in leaf-node order, preserving the scalar heuristic's tie choices.
   During dispatch the index is read-only. Each worker fills its own inverse permutation. */
static crpx_status
spr_ordered_splits (const crpx_tree *tree, crpx_hashtable_t labels, size_t taxa, crpx_node_id *tips,
                    bool reference, crpx_splitset **out)
{
  if (!tree) return CRPX_ERROR_INVALID_ARGUMENT;
  if (!reference) memset (tips, 0xff, taxa * sizeof (*tips));
  size_t used = 0, nodes = crpx_tree_node_count (tree);
  for (size_t node = 0; node < nodes; ++node) {
    crpx_node_id tip = (crpx_node_id)node;
    if (crpx_tree_first_child (tree, tip) != CRPX_NODE_NONE) continue;
    const char *name = crpx_tree_get_label (tree, tip);
    if (!name || !*name || used == taxa) return CRPX_ERROR_INVALID_ARGUMENT;
    bool found;
    if (reference) {
      crpx_status status = crpx_hashtable_put_string (labels, name, used, &found);
      if (status != CRPX_OK) return status;
      if (found) return CRPX_ERROR_INVALID_ARGUMENT;
      tips[used] = tip;
    } else {
      uint64_t position;
      crpx_status status = crpx_hashtable_find (labels, name, strlen (name), &found, &position);
      if (status != CRPX_OK) return status;
      if (!found || tips[position] != CRPX_NODE_NONE) return CRPX_ERROR_INVALID_ARGUMENT;
      tips[position] = tip;
    }
    ++used;
  }
  if (used != taxa) return CRPX_ERROR_INVALID_ARGUMENT;
  return crpx_splitset_new_from_tree (tree, tips, taxa, out);
}

static crpx_status
compare_spr (void *data, size_t i, unsigned worker)
{
  const spr_batch *b = data;
  crpx_splitset *second = NULL;
  crpx_node_id *tips = b->tips + worker * b->taxa;
  crpx_status status = spr_ordered_splits (b->trees[i], b->labels, b->taxa, tips, false, &second);
  if (status == CRPX_OK) {
    /* A worker's last comparison depends on scheduling, so keep only the requested scores. */
    crpx_spr_workspace *w = b->workspaces[worker];
    bool record = w->record_pruned_taxa;
    w->record_pruned_taxa = false;
    status = crpx_splitset_spr_distance (b->reference, second, w, b->results + i);
    w->record_pruned_taxa = record;
  }
  crpx_splitset_free (second);
  return status;
}

crpx_status
crpx_tree_spr_distance_batch (const crpx_tree *reference, const crpx_tree *const *trees, size_t count,
                              crpx_spr_workspace *const *workspaces, size_t slots, crpx_spr_result *results,
                              const crpx_execution_options *options, crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!reference || !trees || !workspaces || !results) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*results)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_execution_options plan = crpx_batch_plan (options, 1);
  unsigned workers = crpx_batch_workers (count, &plan);
  if (slots < workers) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (unsigned i = 0; i < workers; ++i) {
    if (!workspaces[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (unsigned j = 0; j < i; ++j)
      if (workspaces[i] == workspaces[j]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  size_t taxa = crpx_tree_leaf_count (reference);
  if (!taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (taxa > SIZE_MAX / workers / sizeof (crpx_node_id)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_node_id *tips = malloc (taxa * workers * sizeof (*tips));
  if (!tips) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_hashtable_t labels = NULL;
  crpx_splitset *first = NULL;
  crpx_status status = crpx_hashtable_new (taxa, 0, &labels);
  if (status == CRPX_OK) status = spr_ordered_splits (reference, labels, taxa, tips, true, &first);
  if (status == CRPX_OK) {
    for (unsigned i = 0; i < workers; ++i) workspaces[i]->trace.ready = false;
    spr_batch batch = {trees, first, labels, taxa, tips, workspaces, results};
    status = crpx_batch_run (count, compare_spr, &batch, &plan, statuses);
  } else {
    status = CRPX_REPORT_STATUS (status);
  }
  crpx_splitset_free (first);
  crpx_hashtable_free (labels);
  free (tips);
  return status;
}
