/* SPDX-License-Identifier: MIT */
#include "affine.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <string.h>

/* Enumerate paths, independently of the three-state dynamic programme. */
static int
inside (const crpx_affine_options *o, size_t i, size_t j)
{ return o->radius == SIZE_MAX || fabs ((double)j - (double)i - (double)o->diagonal) <= o->radius; }

static double
enumerate (const crpx_affine_input *a, const crpx_affine_options *o, size_t i, size_t j, char last, double value)
{
  if (!inside (o, i, j)) return -INFINITY;
  double best = (o->mode % 3 == CRPX_AFFINE_LOCAL || (i == a->n && (o->mode % 3 == CRPX_AFFINE_FIT || j == a->m)))
                    ? value
                    : -INFINITY;
  if (i < a->n && (last != 'I' || o->mode < CRPX_AFFINE_GLOBAL_SEPARATED))
    best = fmax (best, enumerate (a, o, i + 1, j, 'D', value - (last == 'D' ? o->extend : o->open)));
  if (j < a->m && (last != 'D' || o->mode < CRPX_AFFINE_GLOBAL_SEPARATED))
    best = fmax (best, enumerate (a, o, i, j + 1, 'I', value - (last == 'I' ? o->extend : o->open)));
  if (i < a->n && j < a->m)
    best = fmax (
        best, enumerate (a, o, i + 1, j + 1, 'M', value + a->table[a->first[i] * a->width + a->second[j]] + a->offset));
  return best;
}

static crpx_status
span (void *context, size_t i, size_t j, size_t count, double *scores)
{
  const crpx_affine_input *a = context;
  if (!a) return CRPX_ERROR_IO;
  assert (count && i < a->n && j + count <= a->m);
  for (size_t k = 0; k < count; ++k) scores[k] = a->table[a->first[i] * a->width + a->second[j + k]];
  return CRPX_OK;
}

static void
verify (crpx_affine_input *a, crpx_affine_options *o, crpx_affine_workspace *w)
{
  double expected = -INFINITY;
  for (size_t i = 0; i <= (o->mode % 3 == CRPX_AFFINE_LOCAL ? a->n : 0); i++)
    for (size_t j = 0; j <= (o->mode % 3 == CRPX_AFFINE_GLOBAL ? 0 : a->m); j++)
      expected = fmax (expected, enumerate (a, o, i, j, 0, 0));
  crpx_affine_result *r;
  double score;
  crpx_status status = crpx_affine_score (a, o, w, &score);
  assert (crpx_affine_align (a, o, w, &r) == status);
  crpx_affine_input by_row = *a;
  by_row.metric = CRPX_AFFINE_SPAN;
  by_row.span = span;
  by_row.context = a;
  double alternative;
  assert (crpx_affine_score (&by_row, o, w, &alternative) == status);
  if (!status) assert (alternative == score);
  if (expected == -INFINITY) {
    assert (status == CRPX_ERROR_NOT_FOUND && !r);
    return;
  }
  assert (status == CRPX_OK && score == expected && r->score == score);
  assert (r->length == strlen (r->path));
  size_t i = r->first_begin, j = r->second_begin;
  assert (o->mode % 3 == CRPX_AFFINE_LOCAL || (!i && (o->mode % 3 == CRPX_AFFINE_FIT || !j)));
  if (o->mode >= CRPX_AFFINE_GLOBAL_SEPARATED) assert (!strstr (r->path, "DI") && !strstr (r->path, "ID"));
  double value = 0;
  for (size_t l = 0; l < r->length; l++) {
    assert (inside (o, i, j));
    char state = r->path[l];
    if (state == 'M') value += a->table[a->first[i] * a->width + a->second[j]] + a->offset;
    else {
      assert (state == 'D' || state == 'I');
      value -= l && state == r->path[l - 1] ? o->extend : o->open;
    }
    if (state != 'I') ++i;
    if (state != 'D') ++j;
  }
  assert (inside (o, i, j) && i == r->first_end && j == r->second_end && value == expected);
  assert (o->mode % 3 == CRPX_AFFINE_LOCAL || (i == a->n && (o->mode % 3 == CRPX_AFFINE_FIT || j == a->m)));
  crpx_affine_result_free (r);
}

static crpx_status
pair (void *p, size_t i, size_t j, double *s)
{
  if (!p) return CRPX_ERROR_IO;
  *s = ((const double *)p)[i * 2 + j];
  return CRPX_OK;
}

static void
check_tables (void)
{
  const char *file = "test-affine-scores.tmp";
  const char *tables[] = {"# codons\nAAA CTT\nCTT -1 2\nAAA 3 -0.5 # reordered",
                          "",
                          "A A\n",
                          "A B\nA 1 2\n",
                          "A\nA nan",
                          "A\nA 2 3",
                          "A\nB 0",
                          "A\nA 0\nA 1"};
  for (size_t t = 0; t < sizeof tables / sizeof *tables; ++t) {
    FILE *f = fopen (file, "w");
    assert (f && fputs (tables[t], f) >= 0 && !fclose (f));
    crpx_score_matrix *m;
    crpx_status s = crpx_score_matrix_read (file, &m);
    assert (!remove (file));
    if (t) {
      assert (s == CRPX_ERROR_PARSE && !m);
      continue;
    }
    assert (!s && m->width == 2 && m->scores[1] == -.5 && m->scores[2] == -1);
    uint8_t x, y;
    assert (!crpx_score_matrix_find_code (m, "AAA", &x) && !crpx_score_matrix_find_code (m, "CTT", &y));
    assert (crpx_score_matrix_find_code (m, "aaa", &x) == CRPX_ERROR_NOT_FOUND && x == 0);
    crpx_affine_input a = {0};
    a.n = a.m = 1;
    a.metric = CRPX_AFFINE_BYTE_TABLE;
    a.width = m->width;
    a.first_bytes = &x;
    a.second_bytes = &y;
    a.table = m->scores;
    double score;
    assert (!crpx_affine_score (&a, NULL, NULL, &score) && score == -.5);
    y = 2;
    assert (crpx_affine_score (&a, NULL, NULL, &score) == CRPX_ERROR_OUT_OF_RANGE);
    a.metric = CRPX_AFFINE_SPAN;
    a.span = span;
    assert (crpx_affine_score (&a, NULL, NULL, &score) == CRPX_ERROR_IO);
    crpx_score_matrix_free (m);
  }
}

/* Compare every partial block against ordinary rows. Exact integer inputs also test ties. */
static void
check_packing (void)
{
  double x[17 * 5], y[19 * 5], packed[19 * 5];
  for (int i = 0; i < 17 * 5; ++i) x[i] = (i * 13) % 17 - 8;
  for (int j = 0; j < 19 * 5; ++j) y[j] = (j * 7) % 19 - 9;
  crpx_affine_input in = {0};
  in.x = x;
  in.width = 5;
  in.n = 17;
  crpx_affine_options opt;
  crpx_affine_options_init (&opt);
  opt.mode = CRPX_AFFINE_LOCAL;
  for (in.m = 1; in.m <= 19; ++in.m) {
    assert (!crpx_affine_pack_target (y, in.m, in.width, packed));
    for (opt.diagonal = -16; opt.diagonal <= (ptrdiff_t)in.m; ++opt.diagonal)
      for (opt.radius = 0; opt.radius <= 20; opt.radius += 2) {
        double first, second;
        in.y = y;
        in.metric = CRPX_AFFINE_DOT;
        assert (!crpx_affine_score (&in, &opt, NULL, &first));
        in.y = packed;
        in.metric = CRPX_AFFINE_PACKED_DOT;
        assert (!crpx_affine_score (&in, &opt, NULL, &second) && first == second);
      }
  }
}

static void
check_estimates (void)
{
  const char *labels[] = {"A", "B"};
  uint8_t a[] = {0, 0, 1, 255}, b[] = {0, 1, 1, 255};
  double w[] = {3, 2, 3, 0}, c[4] = {0};
  assert (!crpx_pair_counts_add (2, a, b, 4, w, true, c));
  assert (c[0] == 3 && c[1] == 1 && c[2] == 1 && c[3] == 3);
  assert (crpx_pair_counts_add (2, a, b, 4, NULL, false, c) == CRPX_ERROR_OUT_OF_RANGE && c[0] == 3);
  double prob[] = {.75, .25, .25, .75}, pi[] = {.5, .5};
  crpx_score_matrix *m, *r;
  assert (!crpx_score_matrix_new_from_pair_counts (2, labels, c, 0, 2, &m));
  assert (!crpx_score_matrix_new_from_transition_probabilities (2, labels, prob, pi, 2, &r));
  for (size_t i = 0; i < 4; ++i) assert (fabs (m->scores[i] - r->scores[i]) < 1e-14);
  assert (m->scores[1] == -2 && fabs (m->scores[0] - 2 * log2 (1.5)) < 1e-14);
  crpx_score_matrix_free (r);
  const char *path = "test-affine-estimated.tmp";
  assert (!crpx_score_matrix_write (path, m));
  assert (!crpx_score_matrix_read (path, &r));
  assert (!memcmp (m->scores, r->scores, sizeof prob) && !strcmp (r->labels[1], "B"));
  assert (!remove (path));
  crpx_score_matrix_free (r);
  crpx_score_matrix_free (m);
  prob[0] = .5;
  assert (crpx_score_matrix_new_from_transition_probabilities (2, labels, prob, pi, 1, &m) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !m);
  c[0] = 0;
  assert (crpx_score_matrix_new_from_pair_counts (2, labels, c, 0, 1, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
  assert (!crpx_score_matrix_new_from_pair_counts (2, labels, c, .5, 1, &m));
  crpx_score_matrix_free (m);
  const char *duplicate[] = {"A", "A"};
  assert (crpx_score_matrix_new (2, duplicate, c, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
  assert (!crpx_pair_counts_add (2, a, b, 3, NULL, false, c) && c[1] == 2 && c[2] == 1);
}

int
main (void)
{
  check_estimates ();
  check_packing ();
  check_tables ();
  crpx_affine_workspace *w;
  assert (crpx_affine_workspace_new (&w) == CRPX_OK);
  size_t x[] = {0, 1, 1, 0}, y[] = {1, 0, 1, 0};
  double table[] = {3, -6, -2, 1};
  crpx_affine_input a = {0};
  a.width = 2;
  a.table = table;
  a.first = x;
  a.second = y;
  a.offset = -.5;
  crpx_affine_options o;
  crpx_affine_options_init (&o);
  for (a.n = 0; a.n <= 4; a.n++)
    for (a.m = 0; a.m <= 4; a.m++)
      for (int mode = 0; mode <= 5; mode++)
        for (int g = 0; g < 3; g++) {
          o.mode = (crpx_affine_mode)mode;
          o.open = g;
          o.extend = (2 - g) * .5;
          o.radius = SIZE_MAX;
          verify (&a, &o, w);
          for (o.diagonal = -(ptrdiff_t)a.n; o.diagonal <= (ptrdiff_t)a.m; o.diagonal++)
            for (o.radius = 0; o.radius < 4; o.radius++) verify (&a, &o, w);
        }

  double xx[] = {2, 0, 0, 1}, yy[] = {1, 0, 0, 1}, zero[] = {0, 0, 0, 1};
  a.n = a.m = 2;
  a.x = xx;
  a.y = yy;
  a.offset = 0;
  double score;
  a.metric = CRPX_AFFINE_COSINE;
  assert (crpx_affine_score (&a, NULL, w, &score) == CRPX_OK && score == 2);
  a.x = zero;
  assert (crpx_affine_score (&a, NULL, w, &score) == CRPX_ERROR_NUMERIC);
  a.x = xx;
  a.metric = CRPX_AFFINE_DOT;
  assert (crpx_affine_score (&a, NULL, NULL, &score) == CRPX_OK && score == 3);
  a.metric = CRPX_AFFINE_NEGATIVE_SQUARED_L2;
  assert (crpx_affine_score (&a, NULL, w, &score) == CRPX_OK && score == -1);
  a.metric = CRPX_AFFINE_CALLBACK;
  a.context = table;
  a.pair = pair;
  assert (crpx_affine_score (&a, NULL, w, &score) == CRPX_OK && score == 4);
  a.context = NULL;
  crpx_affine_result *r;
  assert (crpx_affine_align (&a, NULL, NULL, &r) == CRPX_ERROR_IO && !r);
  a.metric = CRPX_AFFINE_TABLE;
  x[0] = 2;
  assert (crpx_affine_align (&a, NULL, w, &r) == CRPX_ERROR_OUT_OF_RANGE && !r);
  crpx_affine_options_init (&o);
  o.open = o.extend = DBL_MAX;
  a.n = 0;
  assert (crpx_affine_score (&a, &o, w, &score) == CRPX_ERROR_NUMERIC);
  crpx_affine_workspace_free (w);
  return 0;
}
