/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * Reimplementation of biomcmc-lib distance-based tree construction.
 * BioNJ equations follow Gascuel (1997), doi:10.1093/oxfordjournals.molbev.a025808. */
#include "dendrogram.h"
#include <float.h>
#include "union_find_internal.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct crpx_dendrogram {
  size_t leaves;
  crpx_join_method method;
  crpx_merge rows[];
};

void
crpx_dendrogram_free (crpx_dendrogram *d)
{ free (d); }

size_t
crpx_dendrogram_size (const crpx_dendrogram *d)
{ return d ? d->leaves : 0; }

crpx_join_method
crpx_dendrogram_method (const crpx_dendrogram *d)
{ return d ? d->method : CRPX_JOIN_INVALID; }

const crpx_merge *
crpx_dendrogram_merges (const crpx_dendrogram *d)
{ return d && d->leaves > 1 ? d->rows : NULL; }

static crpx_status
allocate_merges (size_t n, crpx_join_method method, crpx_dendrogram **out)
{
  if (!n) return CRPX_ERROR_INVALID_ARGUMENT;
  if (n - 1 > (UINT32_MAX - 1) / 2 || n - 1 > (SIZE_MAX - sizeof (crpx_dendrogram)) / sizeof (crpx_merge))
    return CRPX_ERROR_OVERFLOW;
  *out = malloc (sizeof (crpx_dendrogram) + (n - 1) * sizeof (crpx_merge));
  if (!*out) return CRPX_ERROR_ALLOCATION;
  (*out)->leaves = n;
  (*out)->method = method;
  return CRPX_OK;
}

static crpx_status
initialise_distances (const struct crpx_distance_matrix_struct *distances, size_t n, double **matrix)
{
  size_t i, j;
  double *values, value;
  crpx_status status;
  if (n > SIZE_MAX / n / sizeof (*values)) return CRPX_ERROR_OVERFLOW;
  values = (double *)calloc (n * n, sizeof (*values));
  if (!values) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (i = 0; i < n; ++i)
    for (j = 0; j < i; ++j) {
      status = crpx_distance_matrix_get (distances, i, j, &value);
      if (status != CRPX_OK || !isfinite (value) || value < 0) {
        free (values);
        return CRPX_REPORT_STATUS (status == CRPX_OK ? CRPX_ERROR_INVALID_ARGUMENT : status);
      }
      values[i * n + j] = values[j * n + i] = value;
    }
  *matrix = values;
  return CRPX_OK;
}

/* For reducible linkage rules, reciprocal nearest neighbours can be merged
   immediately. Keep the remaining chain and prefer its predecessor on ties. */
static crpx_status
chain_clustering (double *matrix, crpx_dendrogram *d)
{
  double *height = NULL;
  size_t *weight = NULL, *chain = NULL;
  uint32_t *ids = NULL;
  uint8_t *alive = NULL;
  size_t n = d->leaves, active, next, depth = 0, i, first, second, neighbour, previous;
  double best, value, new_height, coefficient;
  crpx_status status = CRPX_OK;
  height = (double *)calloc (n, sizeof (*height));
  weight = (size_t *)malloc (n * sizeof (*weight));
  chain = (size_t *)malloc (n * sizeof (*chain));
  ids = (uint32_t *)malloc (n * sizeof (*ids));
  alive = (uint8_t *)malloc (n * sizeof (*alive));
  if (!height || !weight || !chain || !ids || !alive) {
    status = CRPX_ERROR_ALLOCATION;
    goto finished;
  }
  for (i = 0; i < n; ++i) {
    weight[i] = 1;
    ids[i] = (uint32_t)i;
    alive[i] = 1;
  }
  next = n;
  active = n;
  bool invert = d->method == CRPX_LINKAGE_CENTROID || d->method == CRPX_LINKAGE_MEDIAN;
  while (active > 1) {
    if (invert) {
      /* Inversions break reducibility. Start each merge with the globally nearest pair. */
      best = INFINITY;
      first = second = 0;
      for (i = 0; i < n; i++)
        if (alive[i])
          for (size_t j = 0; j < i; j++)
            if (alive[j] && matrix[i * n + j] < best) {
              first = i;
              second = j;
              best = matrix[i * n + j];
            }
    } else {
      if (!depth) {
        for (i = 0; !alive[i]; ++i) {}
        chain[depth++] = i;
      }
      first = chain[depth - 1];
      neighbour = SIZE_MAX;
      best = INFINITY;
      for (i = 0; i < n; ++i)
        if (alive[i] && i != first && matrix[first * n + i] < best) {
          best = matrix[first * n + i];
          neighbour = i;
        }
      previous = depth > 1 ? chain[depth - 2] : SIZE_MAX;
      if (previous != SIZE_MAX && matrix[first * n + previous] <= best) neighbour = previous;
      if (neighbour != previous) {
        chain[depth++] = neighbour;
        continue;
      }
      second = previous;
      depth -= 2;
    }
    new_height = matrix[first * n + second] * 0.5;
    d->rows[next - n] = (crpx_merge){ids[second], ids[first], new_height - height[second], new_height - height[first]};
    coefficient = (double)weight[first] / (double)(weight[first] + weight[second]);
    for (i = 0; i < n; ++i)
      if (alive[i] && i != first && i != second) {
        double x = matrix[first * n + i], y = matrix[second * n + i];
        if (d->method == CRPX_LINKAGE_SINGLE) value = fmin (x, y);
        else if (d->method == CRPX_LINKAGE_COMPLETE) value = fmax (x, y);
        else if (d->method == CRPX_LINKAGE_WPGMA) value = 0.5 * x + 0.5 * y;
        else if (d->method == CRPX_LINKAGE_AVERAGE) value = coefficient * x + (1 - coefficient) * y;
        else {
          /* Lance-Williams recurrence on squared distances. Scale first to avoid squaring large inputs. */
          double z = matrix[first * n + second], scale = fmax (z, fmax (x, y));
          if (scale == 0) value = 0;
          else {
            x /= scale;
            y /= scale;
            z /= scale;
            double square;
            if (d->method == CRPX_LINKAGE_WARD) {
              double a = weight[first], b = weight[second], c = weight[i];
              square = ((a + c) * x * x + (b + c) * y * y - c * z * z) / (a + b + c);
            } else {
              double a = d->method == CRPX_LINKAGE_MEDIAN ? 0.5 : coefficient;
              square = a * x * x + (1 - a) * y * y - a * (1 - a) * z * z;
            }
            value = scale * sqrt (fmax (0, square));
          }
        }
        if (!isfinite (value)) {
          status = CRPX_ERROR_OVERFLOW;
          goto finished;
        }
        matrix[second * n + i] = matrix[i * n + second] = value;
      }
    weight[second] += weight[first];
    height[second] = new_height;
    ids[second] = (uint32_t)next++;
    alive[first] = 0;
    --active;
  }
finished:
  free (height);
  free (weight);
  free (chain);
  free (ids);
  free (alive);
  return CRPX_REPORT_STATUS (status);
}

static void
store_limbs (crpx_merge *row, uint32_t first, uint32_t second, double first_limb, double second_limb,
             double pair_distance, bool preserve_negative)
{
  if (!preserve_negative) {
    if (first_limb < 0) {
      first_limb = 0;
      second_limb = fmax (0, pair_distance);
    } else if (second_limb < 0) {
      second_limb = 0;
      first_limb = fmax (0, pair_distance);
    }
  }
  *row = (crpx_merge){first, second, first_limb, second_limb};
}

/* Keep reduced distances in their original slots. Only BioNJ needs a
   second matrix for variances. Corrections to reported limbs never feed
   back into the reduction. */
static crpx_status
neighbour_joining (double *matrix, crpx_dendrogram *d, bool preserve_negative)
{
  bool bio = d->method == CRPX_JOIN_BIONJ;
  double *variance = NULL;
  long double *sums = NULL, criterion, best, first_limb, second_limb, lambda, delta, vij, value;
  size_t n = d->leaves, active, next, i, j, first = 0, second = 0, a, b, k;
  size_t *indices = NULL;
  uint32_t *ids = NULL;
  crpx_status status = CRPX_OK;
  if (bio) variance = (double *)malloc (n * n * sizeof (*variance));
  sums = (long double *)malloc (n * sizeof (*sums));
  indices = (size_t *)malloc (n * sizeof (*indices));
  ids = (uint32_t *)malloc (n * sizeof (*ids));
  if ((bio && !variance) || !sums || !indices || !ids) {
    status = CRPX_ERROR_ALLOCATION;
    goto finished;
  }
  for (i = 0; i < n; ++i) {
    indices[i] = i;
    ids[i] = (uint32_t)i;
  }
  if (bio)
    for (i = 0; i < n * n; ++i) variance[i] = matrix[i];
  active = n;
  next = n;
  while (active > 2) {
    for (i = 0; i < active; ++i) {
      sums[i] = 0;
      for (j = 0; j < active; ++j)
        if (j != i) sums[i] += matrix[indices[i] * n + indices[j]];
      if (!isfinite (sums[i])) {
        status = CRPX_ERROR_OVERFLOW;
        goto finished;
      }
    }
    best = INFINITY;
    for (i = 0; i < active; ++i)
      for (j = i + 1; j < active; ++j) {
        criterion = (long double)(active - 2) * matrix[indices[i] * n + indices[j]] - sums[i] - sums[j];
        if (!isfinite (criterion)) {
          status = CRPX_ERROR_OVERFLOW;
          goto finished;
        }
        if (criterion < best) {
          best = criterion;
          first = i;
          second = j;
        }
      }
    a = indices[first];
    b = indices[second];
    first_limb = 0.5L * ((long double)matrix[a * n + b] + (sums[first] - sums[second]) / (active - 2));
    second_limb = (long double)matrix[a * n + b] - first_limb;
    if (!isfinite ((double)first_limb) || !isfinite ((double)second_limb)) {
      status = CRPX_ERROR_OVERFLOW;
      goto finished;
    }
    lambda = 0.5L;
    vij = 0;
    if (bio) {
      vij = variance[a * n + b];
      if (vij > 0) {
        delta = 0;
        for (i = 0; i < active; ++i)
          if (i != first && i != second) {
            k = indices[i];
            delta += (long double)variance[b * n + k] - variance[a * n + k];
          }
        lambda += delta / (2.0L * (active - 2) * vij);
        lambda = fminl (1, fmaxl (0, lambda));
      }
    }
    store_limbs (&d->rows[next - n], ids[first], ids[second], (double)first_limb, (double)second_limb,
                 matrix[a * n + b], preserve_negative);
    for (i = 0; i < active; ++i)
      if (i != first && i != second) {
        k = indices[i];
        value = lambda * ((long double)matrix[a * n + k] - first_limb) +
                (1 - lambda) * ((long double)matrix[b * n + k] - second_limb);
        if (!isfinite ((double)value)) {
          status = CRPX_ERROR_OVERFLOW;
          goto finished;
        }
        matrix[a * n + k] = matrix[k * n + a] = (double)value;
        if (bio) {
          value = lambda * variance[a * n + k] + (1 - lambda) * variance[b * n + k] - lambda * (1 - lambda) * vij;
          if (!isfinite ((double)value)) {
            status = CRPX_ERROR_OVERFLOW;
            goto finished;
          }
          variance[a * n + k] = variance[k * n + a] = fmax (0, (double)value);
        }
      }
    ids[first] = (uint32_t)next++;
    --active;
    indices[second] = indices[active];
    ids[second] = ids[active];
  }
  if (active == 2) {
    first_limb = (long double)matrix[indices[0] * n + indices[1]] * 0.5L;
    store_limbs (&d->rows[next - n], ids[0], ids[1], (double)first_limb, (double)first_limb,
                 matrix[indices[0] * n + indices[1]], preserve_negative);
  }
finished:
  free (variance);
  free (sums);
  free (indices);
  free (ids);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_dendrogram_new (const struct crpx_distance_matrix_struct *distances, crpx_join_method method,
                     bool preserve_negative, crpx_dendrogram **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!distances || method < CRPX_LINKAGE_SINGLE || method > CRPX_LINKAGE_MEDIAN)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = crpx_distance_matrix_size (distances);
  crpx_dendrogram *d = NULL;
  double *matrix = NULL;
  crpx_status status = allocate_merges (n, method, &d);
  if (status == CRPX_OK) status = initialise_distances (distances, n, &matrix);
  if (status == CRPX_OK)
    status = (method != CRPX_JOIN_NJ && method != CRPX_JOIN_BIONJ) ? chain_clustering (matrix, d)
                                                                   : neighbour_joining (matrix, d, preserve_negative);
  if (status == CRPX_OK && !preserve_negative) {
    /* Bound cancellation at the input scale, retaining a smaller observed separation. */
    double largest = 0, smallest = INFINITY;
    for (size_t i = 1; i < n; ++i) for (size_t j = 0; j < i; ++j) {
      double value;
      crpx_distance_matrix_get (distances, i, j, &value);
      if (value > largest) largest = value;
      if (value > 0 && value < smallest) smallest = value;
    }
    double spacing = largest - nextafter (largest, 0);
    long double tolerance = fminl (nextafter (smallest / 2, 0), (long double)n * spacing);
    size_t rounded = 0;
    for (size_t i = 0; i + 1 < n; ++i) {
      double *limbs[] = {&d->rows[i].first_length, &d->rows[i].second_length};
      for (size_t j = 0; j < 2; ++j)
        if (*limbs[j] > 0 && *limbs[j] <= tolerance) { *limbs[j] = 0; ++rounded; }
    }
    if (rounded) crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                                          "Estimated branches within input-scale rounding uncertainty were set to zero");
  }
  free (matrix);
  if (status == CRPX_OK) *out = d;
  else free (d);
  return CRPX_REPORT_STATUS (status);
}

static int
compare_edges (const void *left, const void *right)
{
  const crpx_graph_edge *a = left, *b = right;
  if (a->weight != b->weight) return a->weight < b->weight ? -1 : 1;
  if (a->first != b->first) return a->first < b->first ? -1 : 1;
  return (a->second > b->second) - (a->second < b->second);
}

crpx_status
crpx_dendrogram_new_from_mst (const crpx_spanning_forest *mst, crpx_dendrogram **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!mst || !mst->vertices || mst->components != 1 || mst->edge_count != mst->vertices - 1 ||
      (mst->edge_count && !mst->edges))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = mst->vertices;
  if (n > SIZE_MAX / sizeof (crpx_graph_edge)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_dendrogram *d = NULL;
  crpx_status status = allocate_merges (n, CRPX_LINKAGE_SINGLE, &d);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (n == 1) {
    *out = d;
    return CRPX_OK;
  }

  /* The threshold components of an MST equal those of the full graph.
     Each union creates one internal node. The input vertices stay leaves. */
  crpx_graph_edge *edges = malloc ((n - 1) * sizeof (*edges));
  size_t *parent = malloc (n * sizeof (*parent)), *sizes = malloc (n * sizeof (*sizes));
  uint32_t *id = malloc (n * sizeof (*id));
  double *height = calloc (n, sizeof (*height));
  if (!edges || !parent || !sizes || !id || !height) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  for (size_t i = 0; i < n; ++i) {
    parent[i] = i;
    sizes[i] = 1;
    id[i] = (uint32_t)i;
  }
  for (size_t i = 0; i < n - 1; ++i) {
    edges[i] = mst->edges[i];
    if (edges[i].first >= n || edges[i].second >= n || !isfinite (edges[i].weight) || edges[i].weight < 0) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
  }
  qsort (edges, n - 1, sizeof (*edges), compare_edges);
  for (size_t i = 0; i < n - 1; ++i) {
    size_t a = crpx_component_root (parent, edges[i].first);
    size_t b = crpx_component_root (parent, edges[i].second);
    if (a == b) {
      status = CRPX_ERROR_TOPOLOGY;
      goto done;
    }
    double h = edges[i].weight * 0.5;
    d->rows[i] = (crpx_merge){id[a], id[b], h - height[a], h - height[b]};
    size_t root = crpx_component_join (parent, sizes, a, b);
    height[root] = h;
    id[root] = (uint32_t)(n + i);
  }
done:
  free (edges);
  free (parent);
  free (sizes);
  free (height);
  free (id);
  if (status == CRPX_OK) *out = d;
  else free (d);
  return CRPX_REPORT_STATUS (status);
}
