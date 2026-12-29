/* SPDX-License-Identifier: MIT */
#include "affine.h"
#include <assert.h>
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
  double best =
      (o->mode == CRPX_AFFINE_LOCAL || (i == a->n && (o->mode == CRPX_AFFINE_FIT || j == a->m))) ? value : -INFINITY;
  if (i < a->n) best = fmax (best, enumerate (a, o, i + 1, j, 'D', value - (last == 'D' ? o->extend : o->open)));
  if (j < a->m) best = fmax (best, enumerate (a, o, i, j + 1, 'I', value - (last == 'I' ? o->extend : o->open)));
  if (i < a->n && j < a->m)
    best = fmax (
        best, enumerate (a, o, i + 1, j + 1, 'M', value + a->table[a->first[i] * a->width + a->second[j]] + a->offset));
  return best;
}

static void
verify (crpx_affine_input *a, crpx_affine_options *o, crpx_affine_workspace *w)
{
  double expected = -INFINITY;
  for (size_t i = 0; i <= (o->mode == CRPX_AFFINE_LOCAL ? a->n : 0); i++)
    for (size_t j = 0; j <= (o->mode == CRPX_AFFINE_GLOBAL ? 0 : a->m); j++)
      expected = fmax (expected, enumerate (a, o, i, j, 0, 0));
  crpx_affine_result *r;
  double score;
  crpx_status status = crpx_affine_score (a, o, w, &score);
  assert (crpx_affine_align (a, o, w, &r) == status);
  if (expected == -INFINITY) {
    assert (status == CRPX_ERROR_NOT_FOUND && !r);
    return;
  }
  assert (status == CRPX_OK && score == expected && r->score == score);
  assert (r->length == strlen (r->path));
  size_t i = r->first_begin, j = r->second_begin;
  assert (o->mode == CRPX_AFFINE_LOCAL || (!i && (o->mode == CRPX_AFFINE_FIT || !j)));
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
  assert (o->mode == CRPX_AFFINE_LOCAL || (i == a->n && (o->mode == CRPX_AFFINE_FIT || j == a->m)));
  crpx_affine_result_free (r);
}

static crpx_status
pair (void *p, size_t i, size_t j, double *s)
{
  if (!p) return CRPX_ERROR_IO;
  *s = ((const double *)p)[i * 2 + j];
  return CRPX_OK;
}

int
main (void)
{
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
      for (int mode = 0; mode <= 2; mode++)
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
