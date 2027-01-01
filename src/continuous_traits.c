/* Linear Gaussian pruning and PIC adapted from branchtraits/src/continuous.c.
 * Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Fit Brownian trait models, reconstruct ancestral traits and calculate independent contrasts. */
/* Felsenstein (1985), Phylogenies and the comparative method, doi:10.1086/284325. */
#include "tree_paths_internal.h"
#include "continuous_traits.h"
#include "gaussian_internal.h"
#include <string.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

#define LOG_2PI 1.837877066409345483560659472811
typedef struct {
  size_t nodes, tips;
  crpx_node_id root;
  crpx_tree_workspace *workspace;
  double *length, *values;
} continuous_tree;
struct crpx_brownian_result {
  size_t nodes, tips;
  double root_mean, sigma2, log_likelihood;
  double *mean, *variance;
};
struct crpx_pic_result {
  size_t count;
  crpx_node_id *node;
  double *contrast, *variance;
};
static void
clear_trait_tree (continuous_tree *index)
{
  crpx_tree_workspace_free (index->workspace);
  free (index->length);
  free (index->values);
}
static crpx_status
prepare_trait_tree (const crpx_tree *tree, const crpx_node_id *tips, const double *values, size_t count, size_t d,
                    continuous_tree *index)
{
  if (!tree || !tips || !values) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Brownian root estimation and PIC direction require a declared biological root. */
  crpx_status status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  index->nodes = crpx_tree_node_count (tree);
  index->tips = crpx_tree_leaf_count (tree);
  index->root = crpx_tree_root (tree);
  if (!index->nodes || index->tips < 2) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (count != index->tips) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (index->nodes > SIZE_MAX / d / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  index->length = calloc (index->nodes, sizeof (double));
  index->values = malloc (index->nodes * d * sizeof (double));
  if (!index->length || !index->values) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_metric_edges missing = crpx_private_metric_edges (tree, true);
  for (size_t node = 0; node < index->nodes; ++node) {
    index->values[node * d] = NAN;
    if (node != index->root) {
      status = crpx_private_metric_length (tree, (crpx_node_id)node, &missing, 1, index->length + node);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      if (!isfinite (index->length[node]) || index->length[node] <= 0) {
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                                 "Brownian and contrast calculations require positive edge variances; zero can give a singular density");
        return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      }
    }
  }
  for (size_t i = 0; i < count; ++i) {
    if (tips[i] >= index->nodes || crpx_tree_first_child (tree, tips[i]) != CRPX_NODE_NONE ||
        isfinite (index->values[tips[i] * d]))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < d; ++j) {
      if (!isfinite (values[i * d + j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      index->values[tips[i] * d + j] = values[i * d + j];
    }
  }
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &index->workspace);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (index->workspace, tree);
  return CRPX_REPORT_STATUS (status);
}
void
crpx_brownian_options_init (crpx_brownian_options *o)
{
  if (o) o->reconstruct = false;
}
void
crpx_brownian_result_free (crpx_brownian_result *r)
{
  if (r) { free (r->mean); free (r->variance); free (r); }
}
size_t
crpx_brownian_result_nodes (const crpx_brownian_result *r)
{
  return r ? r->nodes : 0;
}
size_t
crpx_brownian_result_tips (const crpx_brownian_result *r)
{
  return r ? r->tips : 0;
}
double
crpx_brownian_result_root_mean (const crpx_brownian_result *r)
{
  return r ? r->root_mean : NAN;
}
double
crpx_brownian_result_sigma2 (const crpx_brownian_result *r)
{
  return r ? r->sigma2 : NAN;
}
double
crpx_brownian_result_log_likelihood (const crpx_brownian_result *r)
{
  return r ? r->log_likelihood : NAN;
}
const double *
crpx_brownian_result_means (const crpx_brownian_result *r, size_t *count)
{
  if (count) *count = r && r->mean ? r->nodes : 0;
  return r ? r->mean : NULL;
}
const double *
crpx_brownian_result_variances (const crpx_brownian_result *r, size_t *count)
{
  if (count) *count = r && r->variance ? r->nodes : 0;
  return r ? r->variance : NULL;
}
/* Integrating two independent Gaussian messages produces a contrast with
   covariance (a+b)*diffusion. Solve only the lower triangular system because
   the squared norm in whitened coordinates gives the quadratic form. */
static long double
contrast_energy (const double *x, const double *y, double variance, const crpx_covariance *diffusion, long double *z)
{
  if (!diffusion) {
    long double residual = ((long double)*x - *y) / sqrt (variance);
    return residual * residual;
  }
  size_t d = diffusion->size;
  long double squared = 0;
  for (size_t i = 0; i < d; ++i) {
    long double delta = (long double)x[i] - y[i];
    const double *row = diffusion->lower + i * d;
    for (size_t j = 0; j < i; ++j) delta -= row[j] * z[j];
    z[i] = delta / row[i];
    squared += z[i] * z[i];
  }
  return squared / variance;
}

/* Complete, noiseless observations keep every message covariance proportional
   to one diffusion matrix. Store just its scalar factor v at each node.
   A NULL diffusion gives the unscaled residuals for fitting a single trait. */
static crpx_status
brownian_prune (const crpx_tree *tree, const continuous_tree *index, const crpx_covariance *diffusion,
                const double *root, double *v, long double *z, long double *energy, long double *logdet)
{
  size_t d = diffusion ? diffusion->size : 1;
  const crpx_node_id *order = crpx_tree_workspace_postorder (index->workspace);
  *energy = *logdet = 0;
  for (size_t i = 0; i < index->nodes; ++i) {
    crpx_node_id node = order[i], child = crpx_tree_first_child (tree, node);
    if (child == CRPX_NODE_NONE) continue;
    double *mean = index->values + node * d;
    /* A unary vertex simply propagates the child message along its edge. */
    memcpy (mean, index->values + child * d, d * sizeof (*mean));
    v[node] = v[child] + index->length[child];
    if (!isfinite (v[node])) return CRPX_ERROR_OVERFLOW;
    while ((child = crpx_tree_next_sibling (tree, child)) != CRPX_NODE_NONE) {
      const double *other = index->values + child * d;
      double accumulated = v[node], incoming = v[child] + index->length[child], sum = accumulated + incoming;
      if (!isfinite (sum)) return CRPX_ERROR_OVERFLOW;
      *energy += contrast_energy (mean, other, sum, diffusion, z);
      *logdet += log (sum);
      /* The precision-weighted mean uses the opposite variance in each numerator. */
      double old_weight = incoming / sum, child_weight = accumulated / sum;
      /* Preserve constant columns exactly, including boundary fits. */
      for (size_t j = 0; j < d; ++j)
        if (mean[j] != other[j]) mean[j] = old_weight * mean[j] + child_weight * other[j];
      /* Multiply the smaller variance by the larger weight to limit underflow. */
      v[node] = accumulated <= incoming ? accumulated * old_weight : incoming * child_weight;
      if (!(v[node] > 0)) return CRPX_ERROR_OVERFLOW;
    }
  }
  /* The final normalising density remains in the profile likelihood even
     when fitting the root makes its residual zero. */
  const double *centre = index->values + index->root * d;
  for (size_t j = 0; j < d; ++j)
    if (!isfinite (centre[j])) return CRPX_ERROR_OVERFLOW;
  if (root) *energy += contrast_energy (centre, root, v[index->root], diffusion, z);
  *logdet += log (v[index->root]);
  return isfinite (*energy) && isfinite (*logdet) ? CRPX_OK : CRPX_ERROR_OVERFLOW;
}

/* Given the parent state, conditioning a child uses only its subtree message
   (m,v) and the edge length t. Integrate the linear conditional mean over the
   parent marginal. Its slope v/(t+v) propagates uncertainty from the parent.
   Preorder lets marginals replace subtree messages in place, even at polytomies. */
static crpx_status
brownian_marginals (const crpx_tree *tree, const continuous_tree *index, size_t d, const double *root, double *v)
{
  if (root) {
    memcpy (index->values + index->root * d, root, d * sizeof (*root));
    v[index->root] = 0;
  }
  const crpx_node_id *order = crpx_tree_workspace_preorder (index->workspace);
  for (size_t i = 1; i < index->nodes; ++i) {
    crpx_node_id node = order[i];
    if (v[node] == 0) continue; /* Leaves are observed exactly. */
    crpx_node_id parent = crpx_tree_parent (tree, node);
    const double *ancestor = index->values + parent * d;
    double *mean = index->values + node * d;
    double t = index->length[node], sum = v[node] + t, slope = v[node] / sum, own = t / sum;
    v[node] = (v[node] <= t ? v[node] * own : t * slope) + slope * (slope * v[parent]);
    if (!isfinite (v[node]) || !(v[node] > 0)) return CRPX_ERROR_OVERFLOW;
    for (size_t j = 0; j < d; ++j) {
      if (mean[j] != ancestor[j]) mean[j] = own * mean[j] + slope * ancestor[j];
      if (!isfinite (mean[j])) return CRPX_ERROR_OVERFLOW;
    }
  }
  return CRPX_OK;
}

crpx_status
crpx_brownian_fit (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values, size_t count,
                   const crpx_brownian_options *options, crpx_brownian_result **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  continuous_tree index = {0};
  crpx_brownian_result *r = NULL;
  double *v = NULL;
  crpx_status status = prepare_trait_tree (tree, tip_nodes, values, count, 1, &index);
  if (status != CRPX_OK) goto done;
  r = calloc (1, sizeof (*r));
  v = calloc (index.nodes, sizeof (*v));
  if (!r || !v) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  r->nodes = index.nodes;
  r->tips = index.tips;
  long double sse, logdet;
  status = brownian_prune (tree, &index, NULL, NULL, v, NULL, &sse, &logdet);
  if (status != CRPX_OK) goto done;
  r->root_mean = index.values[index.root];
  long double sigma2 = sse / (long double)index.tips;
  if (!(sigma2 > 0)) {
    status = CRPX_ERROR_INVALID_ARGUMENT;
    goto done;
  }
  if (sigma2 > DBL_MAX || !((double)sigma2 > 0)) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  r->sigma2 = (double)sigma2;
  long double log_likelihood = -0.5L * ((long double)index.tips * (LOG_2PI + log (r->sigma2) + 1) + logdet);
  if (!isfinite (log_likelihood) || fabsl (log_likelihood) > DBL_MAX) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  r->log_likelihood = (double)log_likelihood;
  if (options && options->reconstruct) {
    status = brownian_marginals (tree, &index, 1, NULL, v);
    if (status != CRPX_OK) goto done;
    for (size_t i = 0; i < index.nodes; ++i) {
      v[i] *= r->sigma2;
      if (!isfinite (v[i])) {
        status = CRPX_ERROR_OVERFLOW;
        goto done;
      }
    }
    r->mean = index.values;
    r->variance = v;
    index.values = v = NULL;
  }
  *out = r;
  r = NULL;
done:
  crpx_brownian_result_free (r);
  free (v);
  clear_trait_tree (&index);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_brownian_evaluate_multivariate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values,
                                     size_t count, const crpx_covariance *diffusion, const double *fixed_root,
                                     double *log_likelihood, double *means, double *variance_factors)
{
  if (!log_likelihood || !diffusion || !diffusion->size || !diffusion->lower || !isfinite (diffusion->log_determinant))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t d = diffusion->size;
  if (d > SIZE_MAX / d / sizeof (double) || d > SIZE_MAX / sizeof (long double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (fixed_root)
    for (size_t j = 0; j < d; ++j)
      if (!isfinite (fixed_root[j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  continuous_tree index = {0};
  double *v = NULL;
  long double *z = NULL;
  crpx_status status = prepare_trait_tree (tree, tip_nodes, values, count, d, &index);
  if (status != CRPX_OK) goto done;
  v = calloc (index.nodes, sizeof (*v));
  z = malloc (d * sizeof (*z));
  if (!v || !z) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  long double energy, logdet;
  status = brownian_prune (tree, &index, diffusion, fixed_root, v, z, &energy, &logdet);
  if (status != CRPX_OK) goto done;
  /* The joint tip covariance is the tree covariance times the diffusion
     matrix in the Kronecker product. Neither dense tip matrix is needed. */
  long double score = -0.5L * (energy + d * logdet + (long double)count * (d * LOG_2PI + diffusion->log_determinant));
  if (!isfinite (score) || fabsl (score) > DBL_MAX) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  if (means || variance_factors) {
    status = brownian_marginals (tree, &index, d, fixed_root, v);
    if (status != CRPX_OK) goto done;
    if (means) memcpy (means, index.values, index.nodes * d * sizeof (*means));
    if (variance_factors) memcpy (variance_factors, v, index.nodes * sizeof (*v));
  }
  *log_likelihood = (double)score;
done:
  free (v);
  free (z);
  clear_trait_tree (&index);
  return CRPX_REPORT_STATUS (status);
}
void
crpx_pic_result_free (crpx_pic_result *r)
{
  if (r) { free (r->node); free (r->contrast); free (r->variance); free (r); }
}
size_t
crpx_pic_result_count (const crpx_pic_result *r)
{
  return r ? r->count : 0;
}
const crpx_node_id *
crpx_pic_result_nodes (const crpx_pic_result *r)
{
  return r ? r->node : NULL;
}
const double *
crpx_pic_result_contrasts (const crpx_pic_result *r)
{
  return r ? r->contrast : NULL;
}
const double *
crpx_pic_result_variances (const crpx_pic_result *r)
{
  return r ? r->variance : NULL;
}
crpx_status
crpx_pic_calculate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values, size_t count,
                    crpx_pic_result **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  continuous_tree index = {0};
  crpx_pic_result *r = NULL;
  double *variance = NULL;
  crpx_status status = prepare_trait_tree (tree, tip_nodes, values, count, 1, &index);
  if (status != CRPX_OK) goto done;
  if (index.tips - 1 > SIZE_MAX / sizeof (crpx_node_id)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  r = calloc (1, sizeof (*r));
  variance = calloc (index.nodes, sizeof (double));
  if (!r || !variance) { status = CRPX_ERROR_ALLOCATION; goto done; }
  r->node = malloc ((index.tips - 1) * sizeof (crpx_node_id));
  r->contrast = malloc ((index.tips - 1) * sizeof (double));
  r->variance = malloc ((index.tips - 1) * sizeof (double));
  if (!r->node || !r->contrast || !r->variance) { status = CRPX_ERROR_ALLOCATION; goto done; }
  const crpx_node_id *order = crpx_tree_workspace_postorder (index.workspace);
  double *mean = index.values;
  for (size_t i = 0; i < index.nodes; ++i) {
    crpx_node_id node = order[i], a = crpx_tree_first_child (tree, node);
    if (a == CRPX_NODE_NONE) continue;
    crpx_node_id b = crpx_tree_next_sibling (tree, a);
    if (b == CRPX_NODE_NONE || crpx_tree_next_sibling (tree, b) != CRPX_NODE_NONE) {
      status = CRPX_ERROR_UNSUPPORTED;
      goto done;
    }
    double av = variance[a] + index.length[a], bv = variance[b] + index.length[b], v = av + bv;
    long double contrast = ((long double)mean[a] - mean[b]) / sqrt (v);
    if (!isfinite (v) || !isfinite (contrast) || fabsl (contrast) > DBL_MAX) {
      status = CRPX_ERROR_OVERFLOW;
      goto done;
    }
    r->node[r->count] = node;
    r->contrast[r->count] = (double)contrast;
    r->variance[r->count++] = v;
    crpx_private_gaussian_product (mean[a], av, mean[b], bv, mean + node, variance + node);
  }
  *out = r;
  r = NULL;
  status = CRPX_OK;
done:
  crpx_pic_result_free (r);
  free (variance);
  clear_trait_tree (&index);
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_brownian_multivariate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values, size_t count,
                            const crpx_covariance *diffusion, const double *fixed_root, double *log_likelihood,
                            double *means, double *variance_factors)
{
  return crpx_brownian_evaluate_multivariate (tree, tip_nodes, values, count, diffusion, fixed_root, log_likelihood,
                                              means, variance_factors);
}
