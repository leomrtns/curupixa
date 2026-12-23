/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Edge weights are handled independently of topology scoring and biological units. */
#include "tree_lengths.h"
#include "hashtable.h"
#include "topology_distance.h"
#include "numerics.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

struct crpx_tree_length_model {
  size_t taxa, words, features, capacity;
  bool rooted;
  crpx_tree_length_method method;
  char **names;
  crpx_hashtable_t table;
  double *means, *mass, *distances;
};
typedef struct {
  size_t nodes, groups;
  size_t *group, *copies;
  uint64_t *masks;
  double *length;
} features;
static void
features_free (features *f)
{
  free (f->group);
  free (f->copies);
  free (f->masks);
  free (f->length);
  memset (f, 0, sizeof (*f));
}
/* Expected misses must not pollute the API error log. */
static crpx_status
lookup (crpx_hashtable_t table, const void *key, size_t bytes, uint64_t *id)
{
  bool found;
  crpx_status status = crpx_hashtable_find (table, key, bytes, &found, id);
  return status == CRPX_OK ? (found ? CRPX_OK : CRPX_ERROR_NOT_FOUND) : status;
}
static int
compare_names (const void *a, const void *b)
{
  return strcmp (*(char *const *)a, *(char *const *)b);
}
static size_t
taxon (const crpx_tree_length_model *m, const char *name)
{
  if (!name) return SIZE_MAX;
  size_t lo = 0, hi = m->taxa;
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    int c = strcmp (name, m->names[mid]);
    if (!c) return mid;
    if (c < 0) hi = mid;
    else lo = mid + 1;
  }
  return SIZE_MAX;
}
void
crpx_tree_length_options_init (crpx_tree_length_options *o)
{
  if (o) *o = (crpx_tree_length_options){true, CRPX_LENGTHS_REQUIRE};
}
/* Unit fallback is all-or-none, so a partially annotated metric never silently changes scale. */
static crpx_status
metric (const crpx_tree *t, crpx_tree_length_policy policy, bool *unit, double *total)
{
  crpx_status status = crpx_tree_validate (t);
  if (status != CRPX_OK) return status;
  size_t known = 0, edges = 0;
  long double sum = 0;
  for (size_t i = 0; i < crpx_tree_node_count (t); i++) if (i != crpx_tree_root (t)) {
    double v;
    edges++;
    status = crpx_tree_branch_length_or (t, (crpx_node_id)i, NAN, &v);
    if (status == CRPX_OK && isnan (v)) continue;
    if (status != CRPX_OK) return status;
    if (!isfinite (v) || v < 0) return CRPX_ERROR_INVALID_ARGUMENT;
    known++;
    sum += v;
  }
  *unit = false;
  if (known != edges) {
    if (known || policy != CRPX_LENGTHS_UNIT_IF_ABSENT) return CRPX_ERROR_NOT_FOUND;
    *unit = true;
    sum = edges;
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
                             "No edge lengths supplied: explicitly using one per stored non-root edge");
  }
  if (sum > DBL_MAX) return CRPX_ERROR_OVERFLOW;
  *total = (double)sum;
  return CRPX_OK;
}
crpx_status
crpx_tree_lengths_uniform (const crpx_tree *tree, double length, crpx_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!isfinite (length) || length < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree *copy = NULL;
  crpx_status status = crpx_tree_clone (tree, &copy);
  for (size_t i = 0; copy && status == CRPX_OK && i < crpx_tree_node_count (copy); i++)
    if (i != crpx_tree_root (copy)) status = crpx_tree_set_branch_length (copy, (crpx_node_id)i, length);
  if (status == CRPX_OK) *out = copy;
  else crpx_tree_free (copy);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_lengths_normalise (const crpx_tree *tree, crpx_tree **out, double *original)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  bool unit;
  double total;
  crpx_status status = metric (tree, CRPX_LENGTHS_REQUIRE, &unit, &total);
  if (status == CRPX_OK && total <= 0) status = CRPX_ERROR_INVALID_ARGUMENT;
  crpx_tree *copy = NULL;
  if (status == CRPX_OK) status = crpx_tree_clone (tree, &copy);
  for (size_t i = 0; copy && status == CRPX_OK && i < crpx_tree_node_count (copy); i++)
    if (i != crpx_tree_root (copy)) {
      double value;
      status = crpx_tree_branch_length (copy, (crpx_node_id)i, &value);
      if (status == CRPX_OK) status = crpx_tree_set_branch_length (copy, (crpx_node_id)i, value / total);
    }
  if (status == CRPX_OK) {
    *out = copy;
    if (original) *original = total;
  } else crpx_tree_free (copy);
  return CRPX_REPORT_STATUS (status);
}
/* Hash exact descendant masks; canonical complements merge both halves of an artificial unrooted root edge. */
static crpx_status
extract (const crpx_tree_length_model *m, const crpx_tree *t, bool rooted, features *f)
{
  crpx_status status = crpx_tree_validate_policy (t, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
  if (status != CRPX_OK) return status;
  if (crpx_tree_leaf_count (t) != m->taxa) return CRPX_ERROR_INVALID_ARGUMENT;
  f->nodes = crpx_tree_node_count (t);
  if (f->nodes > SIZE_MAX / m->words / sizeof (uint64_t) || f->nodes > SIZE_MAX / sizeof (size_t))
    return CRPX_ERROR_OVERFLOW;
  uint64_t *desc = calloc (f->nodes * m->words, sizeof (*desc));
  f->masks = calloc (f->nodes * m->words, sizeof (*f->masks));
  f->group = malloc (f->nodes * sizeof (*f->group));
  f->copies = calloc (f->nodes, sizeof (*f->copies));
  f->length = calloc (f->nodes, sizeof (*f->length));
  crpx_tree_workspace *w = NULL;
  crpx_hashtable_t table = NULL;
  if (!desc || !f->masks || !f->group || !f->copies || !f->length) { status = CRPX_ERROR_ALLOCATION; goto done; }
  status = crpx_hashtable_new (f->nodes, 0, &table);
  if (status == CRPX_OK) status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &w);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (w, t);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *post = crpx_tree_workspace_postorder (w);
  for (size_t k = 0; k < f->nodes; k++) {
    crpx_node_id v = post[k], p = crpx_tree_parent (t, v);
    f->group[v] = SIZE_MAX;
    uint64_t *bits = desc + (size_t)v * m->words;
    if (crpx_tree_first_child (t, v) == CRPX_NODE_NONE) {
      size_t a = taxon (m, crpx_tree_label (t, v));
      if (a == SIZE_MAX) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      bits[a / 64] |= UINT64_C (1) << (a % 64);
    }
    if (p != CRPX_NODE_NONE)
      for (size_t j = 0; j < m->words; j++) desc[(size_t)p * m->words + j] |= bits[j];
    if (p == CRPX_NODE_NONE) continue;
    uint64_t *key = f->masks + f->groups * m->words;
    for (size_t j = 0; j < m->words; j++) key[j] = !rooted && (bits[0] & 1) ? ~bits[j] : bits[j];
    if (m->taxa % 64) key[m->words - 1] &= (UINT64_C (1) << (m->taxa % 64)) - 1;
    bool empty = true;
    for (size_t j = 0; j < m->words; j++) if (key[j]) empty = false;
    if (empty) continue; /* A unary stem above every taxon has no tip-to-tip metric contribution. */
    uint64_t id;
    status = lookup (table, key, m->words * sizeof (*key), &id);
    if (status == CRPX_ERROR_NOT_FOUND) {
      id = f->groups++;
      status = crpx_hashtable_put (table, key, m->words * sizeof (*key), id, NULL);
    }
    if (status != CRPX_OK) goto done;
    f->group[v] = (size_t)id;
    f->copies[id]++;
  }
done:
  free (desc);
  crpx_hashtable_free (table);
  crpx_tree_workspace_free (w);
  if (status != CRPX_OK) features_free (f);
  return status;
}
void
crpx_tree_length_model_free (crpx_tree_length_model *m)
{
  if (!m) return;
  if (m->names)
    for (size_t i = 0; i < m->taxa; i++) free (m->names[i]);
  free (m->names);
  free (m->means);
  free (m->mass);
  free (m->distances);
  crpx_hashtable_free (m->table);
  free (m);
}
static crpx_status
reserve (crpx_tree_length_model *m)
{
  if (m->features < m->capacity) return CRPX_OK;
  size_t cap = m->capacity ? m->capacity * 2 : 16;
  if (cap < m->capacity || cap > SIZE_MAX / sizeof (double)) return CRPX_ERROR_OVERFLOW;
  double *a = calloc (cap, sizeof (*a)), *b = calloc (cap, sizeof (*b));
  if (!a || !b) { free (a); free (b); return CRPX_ERROR_ALLOCATION; }
  if (m->features) { memcpy (a, m->means, m->features * sizeof (*a)); memcpy (b, m->mass, m->features * sizeof (*b)); }
  free (m->means);
  free (m->mass);
  m->means = a;
  m->mass = b;
  m->capacity = cap;
  return CRPX_OK;
}
crpx_status
crpx_tree_length_model_new (const crpx_tree_space *space, const double *likelihoods, crpx_tree_length_method method,
                            const crpx_tree_length_options *options, crpx_tree_length_model **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_tree_length_options defaults;
  crpx_tree_length_options_init (&defaults);
  if (!options) options = &defaults;
  if (!space || !crpx_tree_space_size (space) || method < CRPX_LENGTHS_FEATURE_MEAN || method > CRPX_LENGTHS_OLS ||
      options->missing < CRPX_LENGTHS_REQUIRE || options->missing > CRPX_LENGTHS_UNIT_IF_ABSENT)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_length_model *m = calloc (1, sizeof (*m));
  if (!m) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  m->method = method;
  m->rooted = crpx_tree_space_is_rooted (space);
  const crpx_tree *first = crpx_tree_space_get (space, 0);
  crpx_status status = crpx_tree_validate_policy (first, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
  m->taxa = crpx_tree_leaf_count (first);
  m->words = (m->taxa + 63) / 64;
  if (!m->taxa) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (status == CRPX_OK) {
    m->names = calloc (m->taxa, sizeof (*m->names));
    if (!m->names) status = CRPX_ERROR_ALLOCATION;
  }
  size_t at = 0;
  for (size_t v = 0; status == CRPX_OK && v < crpx_tree_node_count (first); v++)
    if (crpx_tree_first_child (first, (crpx_node_id)v) == CRPX_NODE_NONE) {
      const char *s = crpx_tree_label (first, (crpx_node_id)v);
      m->names[at] = malloc (strlen (s) + 1);
      if (!m->names[at]) status = CRPX_ERROR_ALLOCATION;
      else strcpy (m->names[at++], s);
    }
  if (status == CRPX_OK) qsort (m->names, m->taxa, sizeof (*m->names), compare_names);
  if (status == CRPX_OK && method == CRPX_LENGTHS_FEATURE_MEAN) status = crpx_hashtable_new (16, 0, &m->table);
  if (status == CRPX_OK && method == CRPX_LENGTHS_OLS) {
    if (m->taxa > SIZE_MAX / m->taxa / sizeof (double)) status = CRPX_ERROR_OVERFLOW;
    else {
      m->distances = calloc (m->taxa * m->taxa, sizeof (double));
      if (!m->distances) status = CRPX_ERROR_ALLOCATION;
    }
  }
  /* Rescale actual effective masses in log space: neither multiplicity*likelihood overflow nor an irrelevant zero-mass row sets scale. */
  double maxlog = -INFINITY;
  for (size_t i = 0; status == CRPX_OK && i < crpx_tree_space_size (space); i++) {
    uint64_t w;
    status = crpx_tree_space_weight (space, i, &w);
    if (status != CRPX_OK) break;
    double factor = likelihoods ? likelihoods[i] : 1;
    if (!isfinite (factor) || factor < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    if (w && factor) maxlog = fmax (maxlog, log ((double)w) + log (factor));
  }
  double mass = 0;
  for (size_t i = 0; status == CRPX_OK && i < crpx_tree_space_size (space); i++) {
    uint64_t multiplicity;
    status = crpx_tree_space_weight (space, i, &multiplicity);
    if (status != CRPX_OK) break;
    double factor = likelihoods ? likelihoods[i] : 1;
    double weight = multiplicity && factor ? exp (log ((double)multiplicity) + log (factor) - maxlog) : 0;
    if (!weight) continue;
    const crpx_tree *t = crpx_tree_space_get (space, i);
    bool unit;
    double total;
    if (crpx_tree_is_rooted (t) != m->rooted) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    status = metric (t, options->missing, &unit, &total);
    if (status != CRPX_OK) break;
    if (options->normalise_inputs && total <= 0) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    double scale = options->normalise_inputs ? total : 1;
    if (method == CRPX_LENGTHS_FEATURE_MEAN) {
      features f = {0};
      status = extract (m, t, m->rooted, &f);
      if (status != CRPX_OK) break;
      for (size_t v = 0; v < f.nodes; v++) if (f.group[v] != SIZE_MAX) {
        double value = 1;
        if (!unit) status = crpx_tree_branch_length (t, (crpx_node_id)v, &value);
        if (status != CRPX_OK) break;
        f.length[f.group[v]] += value / scale;
      }
      for (size_t g = 0; status == CRPX_OK && g < f.groups; g++) {
        uint64_t id;
        const uint64_t *key = f.masks + g * m->words;
        status = lookup (m->table, key, m->words * sizeof (*key), &id);
        if (status == CRPX_ERROR_NOT_FOUND) {
          status = reserve (m);
          if (status == CRPX_OK) {
            id = m->features++;
            status = crpx_hashtable_put (m->table, key, m->words * sizeof (*key), id, NULL);
          }
        }
        if (status != CRPX_OK) break;
        /* Per-feature mass conditions on occurrence; absent features contribute neither a zero length nor denominator mass. */
        double next = m->mass[id] + weight;
        m->means[id] += (weight / next) * (f.length[g] - m->means[id]);
        m->mass[id] = next;
      }
      features_free (&f);
    } else {
      /* OLS needs only the pooled metric: do not retain the distribution's potentially huge union of clades. */
      status = crpx_tree_validate_policy (t, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
      if (status == CRPX_OK && crpx_tree_leaf_count (t) != m->taxa) status = CRPX_ERROR_INVALID_ARGUMENT;
      for (size_t v = 0; status == CRPX_OK && v < crpx_tree_node_count (t); v++)
        if (crpx_tree_first_child (t, (crpx_node_id)v) == CRPX_NODE_NONE &&
            taxon (m, crpx_tree_label (t, (crpx_node_id)v)) == SIZE_MAX)
          status = CRPX_ERROR_INVALID_ARGUMENT;
    }
    if (status == CRPX_OK && method == CRPX_LENGTHS_OLS) {
      crpx_distance_matrix_t d = NULL;
      crpx_node_id *order = NULL;
      status = crpx_tree_patristic_matrix (t, unit ? 1 : NAN, &d, &order);
      double next = mass + weight;
      for (size_t a = 0; status == CRPX_OK && a < m->taxa; a++)
        for (size_t b = 0; b < a; b++) {
          double value;
          status = crpx_distance_matrix_get (d, a, b, &value);
          if (status != CRPX_OK) break;
          size_t x = taxon (m, crpx_tree_label (t, order[a])), y = taxon (m, crpx_tree_label (t, order[b]));
          double *entry = m->distances + x * m->taxa + y;
          *entry += (weight / next) * (value / scale - *entry);
          m->distances[y * m->taxa + x] = *entry;
        }
      crpx_distance_matrix_free (d);
      crpx_tree_node_ids_free (order);
    }
    mass += weight;
  }
  if (status == CRPX_OK && !mass) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (status == CRPX_OK) *out = m;
  else crpx_tree_length_model_free (m);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_tree_length_model_assign (const crpx_tree_length_model *m, const crpx_tree *t, crpx_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!m || !t || crpx_tree_is_rooted (t) != m->rooted) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  features f = {0};
  crpx_status status = extract (m, t, m->method == CRPX_LENGTHS_FEATURE_MEAN && m->rooted, &f);
  double *fit = NULL, *a = NULL, *y = NULL;
  crpx_tree *copy = NULL;
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  fit = malloc ((f.groups ? f.groups : 1) * sizeof (*fit));
  if (!fit) { status = CRPX_ERROR_ALLOCATION; goto done; }
  if (m->method == CRPX_LENGTHS_FEATURE_MEAN) {
    bool missing = false;
    for (size_t g = 0; g < f.groups; g++) {
      uint64_t id;
      status = lookup (m->table, f.masks + g * m->words, m->words * sizeof (uint64_t), &id);
      if (status == CRPX_ERROR_NOT_FOUND) {
        fit[g] = NAN;
        missing = true;
        status = CRPX_OK;
      } else if (status == CRPX_OK) fit[g] = m->means[id];
      if (status != CRPX_OK) goto done;
    }
    if (missing)
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                               "Unobserved target features have no conditional length estimate and remain missing");
  } else {
    if (m->taxa > SIZE_MAX / (m->taxa - 1 ? m->taxa - 1 : 1)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    size_t rows = m->taxa * (m->taxa - 1) / 2;
    if (!f.groups || rows < f.groups) { status = CRPX_ERROR_UNSUPPORTED; goto done; }
    if (rows > SIZE_MAX / f.groups / sizeof (double)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    a = malloc (rows * f.groups * sizeof (*a));
    y = malloc (rows * sizeof (*y));
    if (!a || !y) { status = CRPX_ERROR_ALLOCATION; goto done; }
    /* A column is the cut indicator for one identifiable split. Grouping removed root/unary duplicate columns before QR. */
    size_t row = 0;
    for (size_t i = 0; i < m->taxa; i++)
      for (size_t j = 0; j < i; j++, row++) {
        y[row] = m->distances[i * m->taxa + j];
        for (size_t g = 0; g < f.groups; g++) {
          const uint64_t *bits = f.masks + g * m->words;
          a[row * f.groups + g] = ((bits[i / 64] >> (i % 64)) & 1) != ((bits[j / 64] >> (j % 64)) & 1);
        }
      }
    status = crpx_lstsq (a, rows, f.groups, y, fit);
    if (status != CRPX_OK) goto done;
    bool negative = false;
    for (size_t g = 0; g < f.groups; g++) if (fit[g] < 0) negative = true;
    if (negative)
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                               "Unconstrained OLS produced negative edge weights; no clipping was applied");
  }
  status = crpx_tree_clone (t, &copy);
  for (size_t v = 0; status == CRPX_OK && v < f.nodes; v++) if (v != crpx_tree_root (t)) {
    size_t g = f.group[v];
    double value = g == SIZE_MAX ? 0 : fit[g] / (double)f.copies[g];
    status = isnan (value) ? crpx_tree_clear_branch_length (copy, (crpx_node_id)v)
                           : crpx_tree_set_branch_length (copy, (crpx_node_id)v, value);
  }
  if (status == CRPX_OK) { *out = copy; copy = NULL; }
done:
  crpx_tree_free (copy);
  features_free (&f);
  free (fit);
  free (a);
  free (y);
  return CRPX_REPORT_STATUS (status);
}
