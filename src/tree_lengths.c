/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Edge weights are handled independently of topology scoring and biological units. */
#include "tree_lengths.h"
#include "tree_paths_internal.h"
#include "hashtable.h"
#include "topology_distance.h"
#include "numerics.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

struct crpx_tree_length_model {
  size_t taxa, words, features, capacity;
  bool rooted, from_matrix, incomplete;
  crpx_tree_length_method method;
  char **names;
  crpx_hashtable_t table;
  double *means, *feature_weight;
  crpx_distance_matrix_t distances;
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
  if (o) *o = (crpx_tree_length_options){true, CRPX_LENGTHS_UNIT_IF_MISSING};
}
/* Check the policy before using a mixture of observed and unit lengths. */
static crpx_status
check_metric_edges (const crpx_tree *tree, crpx_tree_length_policy policy, crpx_branch_length_range *range)
{
  crpx_status s = crpx_tree_validate (tree);
  if (s != CRPX_OK) return s;
  s = crpx_tree_get_branch_length_range (tree, range);
  if (s != CRPX_OK) return s;
  if (range->minimum < 0) return CRPX_ERROR_INVALID_ARGUMENT;
  if (range->missing && (policy == CRPX_LENGTHS_REQUIRE ||
                         (range->present && policy == CRPX_LENGTHS_UNIT_IF_ABSENT)))
    return CRPX_ERROR_NOT_FOUND;
  if (range->missing)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Using unit lengths on missing edges, halved at an unrooted binary storage root");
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
  return crpx_tree_lengths_transform (tree, CRPX_SCALE_TOTAL, 0, CRPX_LENGTHS_UNIT_IF_MISSING, out, original);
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
      size_t a = taxon (m, crpx_tree_get_label (t, v));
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
  free (m->feature_weight);
  crpx_distance_matrix_free (m->distances);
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
  if (m->features) { memcpy (a, m->means, m->features * sizeof (*a)); memcpy (b, m->feature_weight, m->features * sizeof (*b)); }
  free (m->means);
  free (m->feature_weight);
  m->means = a;
  m->feature_weight = b;
  m->capacity = cap;
  return CRPX_OK;
}
/* Translate row names once per matrix. The model stores just one triangle
   in canonical label order, independently of the topology to be fitted. */
static crpx_status
add_distances (crpx_tree_length_model *m, const struct crpx_distance_matrix_struct *d,
               const char *const *labels, const crpx_tree *tree, const crpx_node_id *order,
               double fraction)
{
  size_t *id = malloc (m->taxa * sizeof (*id));
  if (!id) return CRPX_ERROR_ALLOCATION;
  crpx_status status = CRPX_OK;
  for (size_t i = 0; i < m->taxa; ++i) {
    id[i] = taxon (m, labels ? labels[i] : crpx_tree_get_label (tree, order[i]));
    if (id[i] == SIZE_MAX) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    for (size_t j = 0; j < i; ++j) {
      double value, previous;
      status = crpx_distance_matrix_get (d, i, j, &value);
      if (status != CRPX_OK) break;
      if (m->incomplete && isnan (value)) {
        status = crpx_distance_matrix_set (m->distances, id[i], id[j], NAN);
        if (status != CRPX_OK) break;
        continue;
      }
      if (!isfinite (value)) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
      status = crpx_distance_matrix_get (m->distances, id[i], id[j], &previous);
      if (status != CRPX_OK) break;
      double mean = previous + fraction * (value - previous);
      if (!isfinite (mean)) { status = CRPX_ERROR_OVERFLOW; break; }
      status = crpx_distance_matrix_set (m->distances, id[i], id[j], mean);
      if (status != CRPX_OK) break;
    }
    if (status != CRPX_OK) break;
  }
  free (id);
  return status;
}

static crpx_status
prepare_distances (crpx_tree_length_model *m)
{
  crpx_status status = crpx_distance_matrix_new (m->taxa, &m->distances);
  if (status == CRPX_OK) status = crpx_distance_matrix_fill (m->distances, 0);
  return status;
}

static crpx_status
prepare_matrix_model (bool incomplete, const struct crpx_distance_matrix_struct *d,
                                           const char *const *labels, crpx_tree_length_method method,
                                           crpx_tree_length_model **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!d || !labels || crpx_distance_matrix_size (d) < 2 ||
      (method != CRPX_LENGTHS_OLS && method != CRPX_LENGTHS_NNLS))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_length_model *m = calloc (1, sizeof (*m));
  if (!m) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  m->method = method;
  m->from_matrix = true;
  m->incomplete = incomplete;
  m->taxa = crpx_distance_matrix_size (d);
  m->words = (m->taxa + 63) / 64;
  m->names = calloc (m->taxa, sizeof (*m->names));
  crpx_status status = m->names ? CRPX_OK : CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; status == CRPX_OK && i < m->taxa; ++i) {
    if (!labels[i] || !*labels[i]) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    m->names[i] = malloc (strlen (labels[i]) + 1);
    if (!m->names[i]) { status = CRPX_ERROR_ALLOCATION; break; }
    strcpy (m->names[i], labels[i]);
  }
  if (status == CRPX_OK) {
    qsort (m->names, m->taxa, sizeof (*m->names), compare_names);
    for (size_t i = 1; i < m->taxa; ++i)
      if (!strcmp (m->names[i - 1], m->names[i])) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
  }
  if (status == CRPX_OK) status = prepare_distances (m);
  if (status == CRPX_OK) status = add_distances (m, d, labels, NULL, NULL, 1);
  if (status == CRPX_OK) *out = m;
  else crpx_tree_length_model_free (m);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_length_model_new_from_distances (const struct crpx_distance_matrix_struct *d, const char *const *labels,
                                           crpx_tree_length_method method, crpx_tree_length_model **out)
{
  return prepare_matrix_model (false, d, labels, method, out);
}

crpx_status
crpx_tree_length_model_new_from_incomplete_distances (const struct crpx_distance_matrix_struct *d,
                                                      const char *const *labels, crpx_tree_length_method method,
                                                      crpx_tree_length_model **out)
{
  return prepare_matrix_model (true, d, labels, method, out);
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
  if (!space || !crpx_tree_space_size (space) || method < CRPX_LENGTHS_FEATURE_MEAN || method > CRPX_LENGTHS_NNLS ||
      options->missing < CRPX_LENGTHS_REQUIRE || options->missing > CRPX_LENGTHS_UNIT_IF_MISSING)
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
      const char *s = crpx_tree_get_label (first, (crpx_node_id)v);
      m->names[at] = malloc (strlen (s) + 1);
      if (!m->names[at]) status = CRPX_ERROR_ALLOCATION;
      else strcpy (m->names[at++], s);
    }
  if (status == CRPX_OK) qsort (m->names, m->taxa, sizeof (*m->names), compare_names);
  if (status == CRPX_OK && method == CRPX_LENGTHS_FEATURE_MEAN) status = crpx_hashtable_new (16, 0, &m->table);
  if (status == CRPX_OK && method != CRPX_LENGTHS_FEATURE_MEAN) status = prepare_distances (m);
  /* Rescale positive weights in log space to avoid overflow. */
  double maxlog = -INFINITY;
  for (size_t i = 0; status == CRPX_OK && i < crpx_tree_space_size (space); i++) {
    uint64_t w;
    status = crpx_tree_space_get_entry_weight (space, i, &w);
    if (status != CRPX_OK) break;
    double factor = likelihoods ? likelihoods[i] : 1;
    if (!isfinite (factor) || factor < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    if (w && factor) maxlog = fmax (maxlog, log ((double)w) + log (factor));
  }
  double total_weight = 0;
  for (size_t i = 0; status == CRPX_OK && i < crpx_tree_space_size (space); i++) {
    uint64_t multiplicity;
    status = crpx_tree_space_get_entry_weight (space, i, &multiplicity);
    if (status != CRPX_OK) break;
    double factor = likelihoods ? likelihoods[i] : 1;
    double weight = multiplicity && factor ? exp (log ((double)multiplicity) + log (factor) - maxlog) : 0;
    if (!weight) continue;
    const crpx_tree *t = crpx_tree_space_get (space, i);
    if (crpx_tree_is_rooted (t) != m->rooted) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    crpx_tree *scaled = NULL;
    crpx_branch_length_range range;
    if (options->normalise_inputs) {
      status = crpx_tree_lengths_transform (t, CRPX_SCALE_TOTAL, 0, options->missing, &scaled, NULL);
      if (status != CRPX_OK) break;
      t = scaled;
    } else {
      status = check_metric_edges (t, options->missing, &range);
      if (status != CRPX_OK) break;
    }
    crpx_metric_edges edges = crpx_private_metric_edges (t, m->rooted);
    if (method == CRPX_LENGTHS_FEATURE_MEAN) {
      features f = {0};
      status = extract (m, t, m->rooted, &f);
      for (size_t v = 0; status == CRPX_OK && v < f.nodes; v++) if (f.group[v] != SIZE_MAX) {
        double value;
        status = crpx_tree_get_branch_length_or (t, (crpx_node_id)v, crpx_private_unit_edge (&edges, v), &value);
        if (status != CRPX_OK) break;
        f.length[f.group[v]] += value;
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
        /* Only trees displaying the feature contribute to its mean length. */
        double next = m->feature_weight[id] + weight;
        m->means[id] += (weight / next) * (f.length[g] - m->means[id]);
        m->feature_weight[id] = next;
      }
      features_free (&f);
    } else {
      /* Least squares pools the metric, so the union of observed clades can be discarded. */
      status = crpx_tree_validate_policy (t, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
      if (status == CRPX_OK && crpx_tree_leaf_count (t) != m->taxa) status = CRPX_ERROR_INVALID_ARGUMENT;
      for (size_t v = 0; status == CRPX_OK && v < crpx_tree_node_count (t); v++)
        if (crpx_tree_first_child (t, (crpx_node_id)v) == CRPX_NODE_NONE &&
            taxon (m, crpx_tree_get_label (t, (crpx_node_id)v)) == SIZE_MAX)
          status = CRPX_ERROR_INVALID_ARGUMENT;
    }
    if (status == CRPX_OK && method != CRPX_LENGTHS_FEATURE_MEAN) {
      crpx_distance_matrix_t d = NULL;
      crpx_node_id *order = NULL;
      status = crpx_tree_patristic_matrix (t, 1, &d, &order);
      if (status == CRPX_OK) status = add_distances (m, d, NULL, t, order, weight / (total_weight + weight));
      crpx_distance_matrix_free (d);
      crpx_tree_node_ids_free (order);
    }
    crpx_tree_free (scaled);
    total_weight += weight;
  }
  if (status == CRPX_OK && !total_weight) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (status == CRPX_OK) *out = m;
  else crpx_tree_length_model_free (m);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_tree_length_model_assign (const crpx_tree_length_model *m, const crpx_tree *t, crpx_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!m || !t || (!m->from_matrix && crpx_tree_is_rooted (t) != m->rooted))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  features f = {0};
  crpx_status status = extract (m, t, m->method == CRPX_LENGTHS_FEATURE_MEAN && m->rooted, &f);
  double *fit = NULL, *a = NULL;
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
    const double *y = crpx_distance_matrix_data (m->distances, NULL);
    size_t pairs = rows;
    if (m->incomplete)
      for (size_t i = 0; i < pairs; ++i) if (isnan (y[i])) --rows;
    if (!f.groups || rows < f.groups) { status = CRPX_ERROR_UNSUPPORTED; goto done; }
    if (rows > SIZE_MAX / f.groups / sizeof (double)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    a = malloc (rows * f.groups * sizeof (*a));
    double *observed = NULL;
    if (rows < pairs) observed = malloc (rows * sizeof (*observed));
    if ((rows < pairs && !observed) || !a || !y) { free (observed); status = CRPX_ERROR_ALLOCATION; goto done; }
    /* A column is the cut indicator for one identifiable split. Grouping removed root/unary duplicate columns before QR. */
    size_t row = 0, pair = 0;
    for (size_t i = 0; i < m->taxa; i++)
      for (size_t j = 0; j < i; j++, pair++) {
        if (observed) {
          if (isnan (y[pair])) continue;
          observed[row] = y[pair];
        }
        for (size_t g = 0; g < f.groups; g++) {
          const uint64_t *bits = f.masks + g * m->words;
          a[row * f.groups + g] = ((bits[i / 64] >> (i % 64)) & 1) != ((bits[j / 64] >> (j % 64)) & 1);
        }
        ++row;
      }
    if (observed) y = observed;
    status = m->method == CRPX_LENGTHS_NNLS ? crpx_least_squares_solve_nonnegative (a, rows, f.groups, y, fit)
                                            : crpx_least_squares_solve (a, rows, f.groups, y, fit);
    free (observed);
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
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_lengths_transform (const crpx_tree *tree, crpx_tree_scale mode, double epsilon,
                             crpx_tree_length_policy missing, crpx_tree **out, double *divisor)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || (unsigned)mode > CRPX_SCALE_BOUNDED || (unsigned)missing > CRPX_LENGTHS_UNIT_IF_MISSING || epsilon < 0 ||
      !isfinite (epsilon))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_branch_length_range range;
  crpx_status s = check_metric_edges (tree, missing, &range);
  if (s != CRPX_OK) return CRPX_REPORT_STATUS (s);
  size_t nodes = crpx_tree_node_count (tree);
  crpx_node_id root = crpx_tree_root (tree);
  crpx_metric_edges metric = crpx_private_metric_edges (tree, crpx_tree_is_rooted (tree));
  crpx_node_id a = metric.first_half, b = metric.second_half;
  bool split = a != CRPX_NODE_NONE;
  size_t edges = nodes - 1 - split;
  double *values = calloc (nodes, sizeof (*values));
  if (!values) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  double largest = 0;
  for (crpx_node_id i = 0; i < nodes; ++i) if (i != root) {
    s = crpx_tree_get_branch_length_or (tree, i, crpx_private_unit_edge (&metric, i), values + i);
    if (s != CRPX_OK) goto done;
    if (values[i] > largest) largest = values[i];
  }
  double scale = 1;
  bool half_scale = false;
  bool relative = mode == CRPX_SCALE_TOTAL || mode == CRPX_SCALE_AVERAGE;
  long double relative_sum = 0;
  if (relative) {
    if (!edges) { s = CRPX_ERROR_TOPOLOGY; goto done; }
    if (largest == 0)
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                               "All branches are zero. Assigning equal lengths per biological edge for normalisation");
    else for (size_t i = 0; i < nodes; ++i) relative_sum += (long double)values[i] / largest;
    if (mode == CRPX_SCALE_AVERAGE) relative_sum /= edges;
    if (divisor) {
      long double divisor_value = relative_sum * largest;
      if (divisor_value > DBL_MAX) { s = CRPX_ERROR_OVERFLOW; goto done; }
      scale = (double)divisor_value;
      if (largest && !scale) { s = CRPX_ERROR_OVERFLOW; goto done; }
    }
  } else if (mode == CRPX_SCALE_RESIZED) scale = (double)(nodes - split);
  else if (mode == CRPX_SCALE_BOUNDED) {
    scale = INFINITY;
    for (crpx_node_id i = 0; i < nodes; ++i) if (i != root && i != b) {
      double v = values[i] + (i == a ? values[b] : 0);
      if (v > epsilon && v < scale) scale = v;
    }
    if (isinf (scale)) {
      if (split && isinf (values[a] + values[b])) {
        if (divisor) { s = CRPX_ERROR_OVERFLOW; goto done; }
        half_scale = true;
        scale = 0.5 * values[a] + 0.5 * values[b];
      } else {
        scale = 1;
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                                 "No branch exceeds the scaling threshold. Retaining input lengths");
      }
    }
  }
  crpx_tree *copy = NULL;
  s = crpx_tree_clone (tree, &copy);
  for (crpx_node_id i = 0; !s && i < nodes; i++)
    if (i != root) {
      double v = values[i];
      bool half = i == a || i == b;
      if (relative) {
        if (largest) v = (double)(((long double)v / largest) / relative_sum);
        else v = crpx_private_unit_edge (&metric, i) / (mode == CRPX_SCALE_TOTAL ? edges : 1);
      } else {
        long double full = half ? (long double)values[a] + values[b] : v;
        if (mode == CRPX_SCALE_NODAL) {
          if (isinf (full)) v = (0.5 * v) / (0.5 * values[a] + 0.5 * values[b]);
          else v = full > epsilon ? (half ? (double)(v / full) : 1) : 0;
        } else if (mode != CRPX_SCALE_BOUNDED || full > epsilon) v = (half_scale ? 0.5 * v : v) / scale;
      }
      s = isfinite (v) ? crpx_tree_set_branch_length (copy, i, v) : CRPX_ERROR_OVERFLOW;
    }
  if (s) crpx_tree_free (copy);
  else {
    *out = copy;
    if (divisor) *divisor = scale;
  }
done:
  free (values);
  return CRPX_REPORT_STATUS (s);
}

/* A rooted edge disappears when its only descendant tip is removed. An unrooted
   edge can also disappear through the complementary singleton. XOR recovers the
   ID on either singleton side without storing descendant masks. */
crpx_status
crpx_tree_tip_diversity_loss (const crpx_tree *tree, crpx_tree_length_policy missing, double *loss, size_t capacity)
{
  if (!tree || !loss || (unsigned)missing > CRPX_LENGTHS_UNIT_IF_MISSING)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = crpx_tree_node_count (tree), tips = crpx_tree_leaf_count (tree);
  if (!n) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  crpx_branch_length_range range;
  crpx_status status = check_metric_edges (tree, missing, &range);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (n > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tree_workspace *w = NULL;
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &w);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (w, tree);
  if (status != CRPX_OK) {
    crpx_tree_workspace_free (w);
    return CRPX_REPORT_STATUS (status);
  }
  typedef struct {
    uint32_t count;
    crpx_node_id id;
  } descendants;
  descendants *below = calloc (n, sizeof (*below));
  if (!below) {
    crpx_tree_workspace_free (w);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  bool rooted = crpx_tree_is_rooted (tree);
  const crpx_node_id *post = crpx_tree_workspace_postorder (w);
  crpx_node_id root = crpx_tree_root (tree);
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id v = post[i];
    if (!below[v].count) below[v] = (descendants){1, v};
    if (v != root) {
      crpx_node_id p = crpx_tree_parent (tree, v);
      below[p].count += below[v].count;
      below[p].id ^= below[v].id;
    }
  }
  size_t degree = 0;
  for (crpx_node_id c = crpx_tree_first_child (tree, root); c != CRPX_NODE_NONE; c = crpx_tree_next_sibling (tree, c))
    ++degree;
  memset (loss, 0, n * sizeof (*loss));
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id v = post[i];
    if (v == root || (!rooted && below[v].count == tips)) continue;
    double length = !rooted && degree == 2 && crpx_tree_parent (tree, v) == root ? 0.5 : 1.0;
    if (range.present) {
      status = crpx_tree_get_branch_length_or (tree, v, length, &length);
      if (status != CRPX_OK) break;
    }
    if (below[v].count == 1) loss[below[v].id] += length;
    if (!rooted && below[v].count == tips - 1) loss[below[root].id ^ below[v].id] += length;
  }
  free (below);
  crpx_tree_workspace_free (w);
  return CRPX_REPORT_STATUS (status);
}

/* Keep the stored adjacency separate from the direction towards a particular PD anchor. */
typedef struct {
  crpx_node_id parent, first, next;
  double length;
} pd_vertex;
struct crpx_tree_diversity {
  size_t nodes, tips;
  bool rooted;
  crpx_node_id root;
  pd_vertex vertex[];
};

crpx_status
crpx_tree_diversity_new (const crpx_tree *tree, crpx_tree_length_policy missing, crpx_tree_diversity **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || (unsigned)missing > CRPX_LENGTHS_UNIT_IF_MISSING) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_branch_length_range range;
  crpx_status status = check_metric_edges (tree, missing, &range);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t n = crpx_tree_node_count (tree);
  if (!n) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (n > (SIZE_MAX - sizeof (crpx_tree_diversity)) / sizeof (pd_vertex))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tree_diversity *p = malloc (sizeof (*p) + n * sizeof (pd_vertex));
  if (!p) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  p->nodes = n;
  p->tips = crpx_tree_leaf_count (tree);
  p->rooted = crpx_tree_is_rooted (tree);
  p->root = crpx_tree_root (tree);
  size_t degree = 0;
  for (crpx_node_id i = crpx_tree_first_child (tree, p->root); i != CRPX_NODE_NONE;
       i = crpx_tree_next_sibling (tree, i))
    ++degree;
  for (size_t i = 0; i < n; ++i) {
    pd_vertex *v = p->vertex + i;
    v->parent = crpx_tree_parent (tree, i);
    v->first = crpx_tree_first_child (tree, i);
    v->next = crpx_tree_next_sibling (tree, i);
    v->length = !p->rooted && degree == 2 && v->parent == p->root ? 0.5 : 1;
    if (!range.present || i == p->root) continue;
    status = crpx_tree_get_branch_length_or (tree, i, v->length, &v->length);
    if (status != CRPX_OK) {
      free (p);
      return CRPX_REPORT_STATUS (status);
    }
  }
  *out = p;
  return CRPX_OK;
}

void
crpx_tree_diversity_free (crpx_tree_diversity *p)
{ free (p); }

/* A tip's gain stops growing when its path meets a higher-priority path. */
typedef struct {
  crpx_node_id tip;
  bool required;
  long double gain;
} pd_path;
typedef struct {
  crpx_node_id parent, order;
  long double distance;
  pd_path *best;
} pd_walk;

static int
pd_compare (const void *left, const void *right)
{
  const pd_path *a = left, *b = right;
  if (a->required != b->required) return a->required ? -1 : 1;
  if (a->gain != b->gain) return a->gain > b->gain ? -1 : 1;
  return (a->tip > b->tip) - (a->tip < b->tip);
}

/* Traverse the undirected tree away from anchor. The reverse order visits children before parents. */
static void
pd_orient (const crpx_tree_diversity *p, pd_walk *w, crpx_node_id anchor)
{
  w[0].order = anchor;
  w[anchor].parent = CRPX_NODE_NONE;
  w[anchor].distance = 0;
  size_t count = 1;
  for (size_t i = 0; i < count; ++i) {
    crpx_node_id v = w[i].order;
    const pd_vertex *node = p->vertex + v;
    if (node->parent != CRPX_NODE_NONE && node->parent != w[v].parent) {
      crpx_node_id a = node->parent;
      w[count++].order = a;
      w[a].parent = v;
      w[a].distance = w[v].distance + node->length;
    }
    for (crpx_node_id a = node->first; a != CRPX_NODE_NONE; a = p->vertex[a].next) {
      if (a == w[v].parent) continue;
      w[count++].order = a;
      w[a].parent = v;
      w[a].distance = w[v].distance + p->vertex[a].length;
    }
  }
}

static crpx_status
pd_order (const crpx_tree_diversity *p, const int8_t *constraints, pd_path *paths, pd_walk *w, size_t *used,
          size_t *required)
{
  size_t count = 0, forced = 0, anchor = 0;
  for (size_t i = 0; i < p->nodes; ++i) {
    w[i].best = NULL;
    if (p->vertex[i].first != CRPX_NODE_NONE) continue;
    int rule = constraints ? constraints[i] : 0;
    if (rule < -1 || rule > 1) return CRPX_ERROR_INVALID_ARGUMENT;
    if (rule < 0) continue;
    if (rule) {
      if (!forced) anchor = count;
      ++forced;
    }
    paths[count++] = (pd_path){i, rule == 1, 0};
  }
  if (!count) return CRPX_ERROR_INVALID_ARGUMENT;
  if (!p->rooted) {
    /* A farthest eligible tip is a diameter endpoint. A required tip already anchors the entire solution. */
    if (!forced) {
      pd_orient (p, w, paths[0].tip);
      for (size_t i = 1; i < count; ++i)
        if (w[paths[i].tip].distance > w[paths[anchor].tip].distance) anchor = i;
    }
    pd_path first = paths[anchor];
    paths[anchor] = paths[0];
    paths[0] = first;
  }
  size_t start = p->rooted ? 0 : 1;
  pd_orient (p, w, p->rooted ? p->root : paths[0].tip);
  for (size_t i = start; i < count; ++i) w[paths[i].tip].best = paths + i;
  /* Each edge goes to the longest remaining path below it, giving priority to mandatory tips.
     Later gains can only increase that winner's priority. Sorting therefore recovers every greedy step. */
  for (size_t i = p->nodes - 1; i > 0; --i) {
    crpx_node_id v = w[i].order, parent = w[v].parent;
    pd_path *best = w[v].best;
    if (!best) continue;
    best->gain += p->vertex[v].parent == parent ? p->vertex[v].length : p->vertex[parent].length;
    if (!w[parent].best || pd_compare (best, w[parent].best) < 0) w[parent].best = best;
  }
  /* One sort beat repeated path scans at 500 tips. */
  qsort (paths + start, count - start, sizeof (*paths), pd_compare);
  *used = count;
  *required = forced;
  return CRPX_OK;
}

crpx_status
crpx_tree_diversity_order (const crpx_tree_diversity *p, const int8_t *constraints, crpx_diversity_step *steps,
                           size_t capacity, size_t *used)
{
  if (!p || !steps || !used) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  pd_path *paths = calloc (p->tips, sizeof (*paths));
  pd_walk *w = calloc (p->nodes, sizeof (*w));
  size_t count, required;
  crpx_status s = paths && w ? pd_order (p, constraints, paths, w, &count, &required) : CRPX_ERROR_ALLOCATION;
  if (s == CRPX_OK && capacity < count) s = CRPX_ERROR_OUT_OF_RANGE;
  if (s == CRPX_OK) {
    long double sum = 0;
    for (size_t i = 0; i < count; ++i) {
      sum += paths[i].gain;
      steps[i] = (crpx_diversity_step){paths[i].tip, (double)paths[i].gain, (double)sum};
    }
    *used = count;
  }
  free (w);
  free (paths);
  return CRPX_REPORT_STATUS (s);
}

static long double
pd_total (const pd_path *paths, size_t k)
{
  long double total = 0;
  for (size_t i = 0; i < k; ++i) total += paths[i].gain;
  return total;
}

crpx_status
crpx_tree_diversity_membership (const crpx_tree_diversity *p, const int8_t *constraints, size_t k, double tolerance,
                                crpx_diversity_membership *membership, size_t capacity)
{
  if (!p || !membership || !k || !isfinite (tolerance) || tolerance < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < p->nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  pd_path *paths = calloc (p->tips, sizeof (*paths));
  pd_walk *w = calloc (p->nodes, sizeof (*w));
  int8_t *rules = calloc (p->nodes, 1);
  size_t count, required;
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!paths || !w || !rules) goto done;
  if (constraints) memcpy (rules, constraints, p->nodes);
  s = pd_order (p, rules, paths, w, &count, &required);
  if (s != CRPX_OK) goto done;
  if (k < required || k > count) {
    s = CRPX_ERROR_OUT_OF_RANGE;
    goto done;
  }
  long double optimum = pd_total (paths, k);
  for (size_t i = 0; i < p->nodes; ++i) membership[i] = CRPX_PD_NEVER;
  for (size_t i = 0; i < k; ++i) membership[paths[i].tip] = CRPX_PD_ALWAYS;
  if (k == required || k == count) goto done;
  /* An alternative optimum containing the opposite choice suffices to establish a tie. */
  for (size_t i = 0; i < p->nodes; ++i) {
    if (rules[i] || p->vertex[i].first != CRPX_NODE_NONE) continue;
    rules[i] = membership[i] == CRPX_PD_ALWAYS ? -1 : 1;
    s = pd_order (p, rules, paths, w, &count, &required);
    if (s != CRPX_OK) break;
    if (optimum - pd_total (paths, k) <= tolerance) membership[i] = CRPX_PD_SOMETIMES;
    rules[i] = 0;
  }
done:
  free (w);
  free (paths);
  free (rules);
  return CRPX_REPORT_STATUS (s);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_tree_length_model_new_from_observations (const struct crpx_distance_matrix_struct *distances,
                                              const char *const *labels, crpx_tree_length_method method,
                                              crpx_tree_length_model **out)
{ return crpx_tree_length_model_new_from_incomplete_distances (distances, labels, method, out); }
