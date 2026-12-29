/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file mixed_regression.c
    \brief Scalar Gaussian elimination on a forest, a dense Schur complement for crossed terms,
    and marginal likelihood optimisation. See docs/regression.md for the derivation. */
#include "regression_internal.h"
#include "minimiser_simplex.h"

typedef struct {
  size_t levels, base, column;
  double *lower;
} component;

struct crpx_mixed_plan {
  size_t n, count, effects, primary, nodes, q;
  component *terms;
  size_t *parent, *node;
  double *transition, *innovation, *loading, *dense;
  bool independent;
};

void
crpx_mixed_plan_free (crpx_mixed_plan *p)
{
  if (!p) return;
  if (p->terms)
    for (size_t j = 0; j < p->count; j++) free (p->terms[j].lower);
  free (p->terms);
  free (p->parent);
  free (p->node);
  free (p->transition);
  free (p->innovation);
  free (p->loading);
  free (p->dense);
  free (p);
}

/* Explicit process takes precedence. Otherwise eliminate the largest independent factor
   first, keeping one scalar per level rather than a square matrix across levels. */
static crpx_status
plan_dimensions (crpx_mixed_plan *p, const crpx_random_process *process, const crpx_random_term *terms, size_t count)
{
  if (process &&
      (!process->nodes || !process->parent || !process->transition || !process->innovation || !process->node))
    return CRPX_ERROR_INVALID_ARGUMENT;
  p->primary = process ? 0 : SIZE_MAX;
  p->nodes = process ? process->nodes : 0;
  p->count = count + (process != NULL);
  p->terms = calloc (p->count, sizeof (component));
  if (!p->terms) return CRPX_ERROR_ALLOCATION;
  if (process) p->terms[0].levels = p->nodes;
  for (size_t j = 0; j < count; j++) {
    const crpx_random_term *t = terms + j;
    if (!t->levels || !t->group || (t->covariance && (!t->covariance->lower || t->covariance->size != t->levels)))
      return CRPX_ERROR_INVALID_ARGUMENT;
    p->terms[j + (process != NULL)].levels = t->levels;
    if (!process && !t->covariance && t->levels > p->nodes) {
      p->nodes = t->levels;
      p->primary = j;
    }
  }
  p->independent = !process && count == 1 && p->nodes > 0;
  for (size_t j = 0; j < p->count; j++) {
    component *t = p->terms + j;
    if (t->levels > SIZE_MAX / sizeof (double) - p->effects) return CRPX_ERROR_OVERFLOW;
    t->base = p->effects;
    p->effects += t->levels;
    if (j != p->primary) {
      t->column = p->q;
      p->q += t->levels;
    }
  }
  if (p->q && (p->n > SIZE_MAX / sizeof (double) / p->q || p->q > SIZE_MAX / sizeof (double) / p->q))
    return CRPX_ERROR_OVERFLOW;
  return CRPX_OK;
}

static crpx_status
prepare_forest (crpx_mixed_plan *p, const crpx_random_process *s, const crpx_random_term *terms)
{
  if (!p->nodes) return CRPX_OK;
  p->parent = malloc (p->nodes * sizeof (size_t));
  p->transition = malloc (p->nodes * sizeof (double));
  p->innovation = malloc (p->nodes * sizeof (double));
  p->loading = malloc (p->n * sizeof (double));
  p->node = malloc (p->n * sizeof (size_t));
  if (!p->parent || !p->transition || !p->innovation || !p->loading || !p->node) return CRPX_ERROR_ALLOCATION;
  for (size_t j = 0; j < p->nodes; j++) {
    p->parent[j] = s ? s->parent[j] : SIZE_MAX;
    p->transition[j] = s ? s->transition[j] : 0;
    p->innovation[j] = s ? s->innovation[j] : 1;
    if ((p->parent[j] != SIZE_MAX && p->parent[j] >= j) || !isfinite (p->transition[j]) ||
        !isfinite (p->innovation[j]) || p->innovation[j] < 0)
      return CRPX_ERROR_INVALID_ARGUMENT;
  }
  for (size_t i = 0; i < p->n; i++) {
    p->node[i] = s ? s->node[i] : terms[p->primary].group[i];
    p->loading[i] = s || !terms[p->primary].loading ? 1 : terms[p->primary].loading[i];
    if (p->node[i] >= p->nodes || !isfinite (p->loading[i])) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  return CRPX_OK;
}

/* Precompute unscaled ZL, where LL' is a caller-supplied covariance between levels.
   The dense part has no column for the factor eliminated by scalar messages. */
static crpx_status
prepare_dense (crpx_mixed_plan *p, const crpx_random_term *terms, size_t count)
{
  if (!p->q) return CRPX_OK;
  p->dense = calloc (p->n * p->q, sizeof (double));
  if (!p->dense) return CRPX_ERROR_ALLOCATION;
  for (size_t k = 0; k < count; k++) {
    size_t j = k + (p->count - count);
    if (j == p->primary) continue;
    component *t = p->terms + j;
    size_t m = t->levels;
    if (terms[k].covariance) {
      t->lower = malloc (m * m * sizeof (double));
      if (!t->lower) return CRPX_ERROR_ALLOCATION;
      memcpy (t->lower, terms[k].covariance->lower, m * m * sizeof (double));
    }
    for (size_t i = 0; i < p->n; i++) {
      size_t g = terms[k].group[i];
      double slope = terms[k].loading ? terms[k].loading[i] : 1;
      if (g >= m || !isfinite (slope)) return CRPX_ERROR_INVALID_ARGUMENT;
      double *row = p->dense + i * p->q + t->column;
      if (!t->lower) row[g] = slope;
      else
        for (size_t l = 0; l <= g; l++) {
          row[l] = slope * t->lower[g * m + l];
          if (!isfinite (row[l])) return CRPX_ERROR_NUMERIC;
        }
    }
  }
  return CRPX_OK;
}

crpx_status
crpx_mixed_plan_new (size_t n, const crpx_random_process *s, const crpx_random_term *terms, size_t count,
                     crpx_mixed_plan **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!n || (!s && !count) || (count && !terms))
    return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                      "Supply observations and at least one random term or process.");
  if (count >= SIZE_MAX / sizeof (component) || n > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_mixed_plan *p = calloc (1, sizeof (*p));
  if (!p) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  p->n = n;
  crpx_status status = plan_dimensions (p, s, terms, count);
  if (!status) status = prepare_forest (p, s, terms);
  if (!status) status = prepare_dense (p, terms, count);
  if (status) {
    crpx_mixed_plan_free (p);
    return reg_error (
        status, __func__,
        "Cannot prepare random effects. Check level indices, process order, covariance dimensions and storage.");
  }
  *out = p;
  return CRPX_OK;
}

void
crpx_mixed_options_init (crpx_mixed_options *o, crpx_glm_family f)
{
  if (o) *o = (crpx_mixed_options){f, 1, false, 1, 1e-6, 1000, NULL, NULL};
}

void
crpx_mixed_result_free (crpx_mixed_result *r)
{
  if (r) {
    free (r->coefficients);
    free (r->fitted);
    free (r->latent);
    free (r->scales);
    free (r->random_effects);
    free (r);
  }
}

/* Private to one invocation. Reuse the storage at every objective and Newton step. */
typedef struct {
  const crpx_mixed_plan *plan;
  const crpx_regression_data *data;
  const crpx_mixed_options *opt;
  crpx_mixed_result *fit;
  size_t dim;
  double *constant, *fixed, *curvature, *target, *row, *block, *rhs, *mult;
  double *h, *r, *cross, *den, *node_value, *mode, *candidate, *trial;
  double logdet, log_weights;
} mixed_work;

static void
release_work (mixed_work *w)
{
  free (w->constant);
  free (w->fixed);
  free (w->curvature);
  free (w->target);
  free (w->row);
  free (w->block);
  free (w->rhs);
  free (w->mult);
  free (w->h);
  free (w->r);
  free (w->cross);
  free (w->den);
  free (w->node_value);
  free (w->mode);
  free (w->candidate);
  free (w->trial);
}

static crpx_status
allocate_work (mixed_work *w)
{
  const crpx_mixed_plan *p = w->plan;
  size_t n = p->n, m = p->nodes, k = w->data->predictors;
  size_t dim = w->dim = p->q + (w->opt->family == CRPX_GLM_GAUSSIAN ? k : 0);
  size_t stride = dim ? dim : 1;
  if (stride > SIZE_MAX / sizeof (double) / stride || m > SIZE_MAX / sizeof (double) / stride)
    return CRPX_ERROR_OVERFLOW;
  crpx_mixed_result *r = w->fit = calloc (1, sizeof (*r));
  if (!r) return CRPX_ERROR_ALLOCATION;
  r->observations = n;
  r->predictors = k;
  r->components = p->count;
  r->effects = p->effects;
#define RESERVE(field, count)                                                                                          \
  do {                                                                                                                 \
    field = calloc ((count) != 0 ? (count) : 1, sizeof (double));                                                      \
    if (!(field)) return CRPX_ERROR_ALLOCATION;                                                                        \
  } while (0)
  RESERVE (r->coefficients, k);
  RESERVE (r->fitted, n);
  RESERVE (r->latent, n);
  RESERVE (r->scales, p->count);
  RESERVE (r->random_effects, p->effects);
  RESERVE (w->constant, n);
  RESERVE (w->fixed, n);
  RESERVE (w->curvature, n);
  RESERVE (w->target, n);
  RESERVE (w->row, stride);
  RESERVE (w->block, stride * stride);
  RESERVE (w->rhs, stride);
  RESERVE (w->mult, stride);
  RESERVE (w->h, m);
  RESERVE (w->r, m);
  RESERVE (w->cross, m * stride);
  RESERVE (w->den, m);
  RESERVE (w->node_value, m);
  RESERVE (w->mode, p->effects);
  RESERVE (w->candidate, p->effects);
  RESERVE (w->trial, p->effects);
#undef RESERVE
  for (size_t i = 0; i < n; i++) {
    w->constant[i] = reg_constant (w->data, i, w->opt->family, w->opt->shape);
    w->log_weights += log (weight_at (w->data, i));
  }
  return CRPX_OK;
}

/* Assemble one weighted quadratic in the process values and remaining coefficients.
   For Gaussian fits put unpenalised fixed columns last so only REML counts their pivots. */
static void
accumulate_rows (mixed_work *w)
{
  const crpx_mixed_plan *p = w->plan;
  size_t d = w->dim, k = w->data->predictors;
  memset (w->h, 0, p->nodes * sizeof (double));
  memset (w->r, 0, p->nodes * sizeof (double));
  memset (w->cross, 0, p->nodes * d * sizeof (double));
  memset (w->block, 0, d * d * sizeof (double));
  memset (w->rhs, 0, d * sizeof (double));
  for (size_t j = 0; j < p->q; j++) w->block[j * d + j] = 1;
  for (size_t i = 0; i < p->n; i++) {
    double a = w->curvature[i], b = w->target[i];
    for (size_t j = 0; j < p->q; j++) w->row[j] = p->dense[i * p->q + j] * w->mult[j];
    if (d > p->q) memcpy (w->row + p->q, w->data->design + i * k, k * sizeof (double));
    if (p->nodes) {
      size_t u = p->node[i];
      double l = p->loading[i];
      w->h[u] += a * l * l;
      w->r[u] += b * l;
      for (size_t j = 0; j < d; j++) w->cross[u * d + j] += a * l * w->row[j];
    }
    for (size_t j = 0; j < d; j++) {
      w->rhs[j] += b * w->row[j];
      if (w->row[j] != 0)
        for (size_t l = 0; l <= j; l++) w->block[j * d + l] += a * w->row[j] * w->row[l];
    }
  }
}

/* Integrate the scalar conditional at each child. Using 1+v*h (rather than 1/v+h)
   handles deterministic edges and zero variance components without a special factorisation. */
static void
eliminate_forest (mixed_work *w)
{
  const crpx_mixed_plan *p = w->plan;
  size_t d = w->dim;
  double sd = w->fit->scales[p->primary];
  for (size_t i = p->nodes; i-- > 0;) {
    double v = sd * sd * p->innovation[i], a = p->transition[i];
    double den = w->den[i] = 1 + v * w->h[i], t = v / den;
    w->logdet += log1p (v * w->h[i]);
    double *c = w->cross + i * d;
    for (size_t j = 0; j < d; j++) {
      w->rhs[j] -= t * c[j] * w->r[i];
      for (size_t l = 0; l <= j; l++) w->block[j * d + l] -= t * c[j] * c[l];
    }
    size_t parent = p->parent[i];
    if (parent == SIZE_MAX) continue;
    w->h[parent] += a * a * w->h[i] / den;
    w->r[parent] += a * w->r[i] / den;
    for (size_t j = 0; j < d; j++) w->cross[parent * d + j] += a * c[j] / den;
  }
}

/* Cholesky of the lower triangle of the Schur complement and two triangular solves. */
static crpx_status
solve_block (mixed_work *w)
{
  size_t d = w->dim, q = w->plan->q;
  double *a = w->block, *b = w->rhs;
  for (size_t i = 0; i < d; i++) {
    double diag = a[i * d + i];
    for (size_t j = 0; j <= i; j++) {
      long double sum = a[i * d + j];
      for (size_t k = 0; k < j; k++) sum -= (long double)a[i * d + k] * a[j * d + k];
      if (!isfinite (sum)) return CRPX_ERROR_NUMERIC;
      if (i == j) {
        if (sum <= 0 || (i >= q && sum <= 64 * DBL_EPSILON * diag)) return CRPX_ERROR_RANK;
        a[i * d + j] = sqrt ((double)sum);
        if (i < q || w->opt->reml) w->logdet += log ((double)sum);
      } else a[i * d + j] = (double)sum / a[j * d + j];
    }
    b[i] = (b[i] - reg_dot (a + i * d, b, i)) / a[i * d + i];
  }
  for (size_t i = d; i-- > 0;) {
    for (size_t j = i + 1; j < d; j++) b[i] -= a[j * d + i] * b[j];
    b[i] /= a[i * d + i];
    if (!isfinite (b[i])) return CRPX_ERROR_NUMERIC;
  }
  return CRPX_OK;
}

/* Recover independent unit-variance innovations. Their squared norm is the Gaussian penalty. */
static crpx_status
solve_working (mixed_work *w)
{
  const crpx_mixed_plan *p = w->plan;
  w->logdet = 0;
  accumulate_rows (w);
  if (p->nodes) eliminate_forest (w);
  crpx_status status = solve_block (w);
  if (status) return status;
  for (size_t j = 0; j < p->count; j++) {
    const component *t = p->terms + j;
    if (j != p->primary) {
      memcpy (w->candidate + t->base, w->rhs + t->column, t->levels * sizeof (double));
      continue;
    }
    for (size_t i = 0; i < p->nodes; i++) {
      double parent = p->parent[i] == SIZE_MAX ? 0 : p->transition[i] * w->node_value[p->parent[i]];
      double s = w->fit->scales[j] * sqrt (p->innovation[i]);
      double b = w->r[i] - reg_dot (w->cross + i * w->dim, w->rhs, w->dim);
      double u = s * (b - w->h[i] * parent) / w->den[i];
      w->candidate[t->base + i] = u;
      w->node_value[i] = parent + s * u;
    }
  }
  return isfinite (w->logdet) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

/* Transform standardised innovations into effects and the contribution of each row.
   This also implements interpolation between two trials in a damped Newton step. */
static void
expand_effects (mixed_work *w, const double *mode)
{
  const crpx_mixed_plan *p = w->plan;
  crpx_mixed_result *fit = w->fit;
  for (size_t j = 0; j < p->count; j++) {
    const component *t = p->terms + j;
    double *b = fit->random_effects + t->base;
    const double *u = mode + t->base;
    for (size_t i = 0; i < t->levels; i++) {
      if (j == p->primary) {
        double parent = p->parent[i] == SIZE_MAX ? 0 : p->transition[i] * b[p->parent[i]];
        b[i] = parent + fit->scales[j] * sqrt (p->innovation[i]) * u[i];
      } else {
        w->row[t->column + i] = fit->scales[j] * u[i];
        b[i] = fit->scales[j] * (t->lower ? reg_dot (t->lower + i * t->levels, u, i + 1) : u[i]);
      }
    }
  }
  for (size_t i = 0; i < p->n; i++) {
    double latent = p->nodes ? p->loading[i] * fit->random_effects[p->terms[p->primary].base + p->node[i]] : 0;
    if (p->q) latent += reg_dot (w->row, p->dense + i * p->q, p->q);
    fit->latent[i] = latent;
  }
}

/* Profile the residual variance. The penalised minimum equals the marginal GLS
   residual sum of squares by completion of the square. */
static crpx_status
gaussian_objective (mixed_work *w)
{
  const crpx_regression_data *d = w->data;
  crpx_mixed_result *fit = w->fit;
  for (size_t i = 0; i < d->observations; i++) {
    w->curvature[i] = weight_at (d, i);
    w->target[i] = w->curvature[i] * (d->response[i] - offset_at (d, i));
  }
  crpx_status status = solve_working (w);
  if (status) return status;
  memcpy (fit->coefficients, w->rhs + w->plan->q, d->predictors * sizeof (double));
  expand_effects (w, w->candidate);
  double rss = reg_dot (w->candidate, w->candidate, fit->effects);
  for (size_t i = 0; i < d->observations; i++) {
    fit->fitted[i] =
        offset_at (d, i) + fit->latent[i] + reg_dot (d->design + i * d->predictors, fit->coefficients, d->predictors);
    double residual = d->response[i] - fit->fitted[i];
    rss += weight_at (d, i) * residual * residual;
  }
  double df = (double)(d->observations - (w->opt->reml ? d->predictors : 0));
  fit->variance = rss / df;
  if (!(fit->variance > 0)) return CRPX_ERROR_NUMERIC;
  fit->log_likelihood = -.5 * (df * (log (2 * acos (-1.0)) + log (fit->variance) + 1) + w->logdet - w->log_weights);
  return isfinite (fit->log_likelihood) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

/* At fixed beta, use the observed second derivative of the conditional log likelihood.
   Supplying gradient + curvature * current contribution avoids dividing by tiny weights. */
static double
conditional_objective (mixed_work *w, const double *u)
{
  expand_effects (w, u);
  double value = -.5 * reg_dot (u, u, w->plan->effects);
  for (size_t i = 0; i < w->plan->n; i++) {
    double eta = w->fixed[i] + w->fit->latent[i];
    reg_row row = reg_observation (w->data, i, w->opt->family, w->opt->shape, eta, w->constant[i]);
    if (!isfinite (row.mean) || !isfinite (row.ll) || !isfinite (row.curvature) || !isfinite (eta)) return -INFINITY;
    value += row.ll;
    w->fit->fitted[i] = row.mean;
    w->curvature[i] = row.curvature;
    w->target[i] = row.score + row.curvature * w->fit->latent[i];
  }
  return value;
}

/* Non-negative abscissae and log probability weights for standard normal quadrature.
   Roots of the probabilists' Hermite polynomial He_m, weights (m-1)!/[m He_{m-1}(x)^2].
   Reflect the nonzero nodes in the origin. */
typedef struct {
  double x, log_weight;
} normal_node;
static const normal_node rule7[] = {
    {0, -0.78275933924963259},
    {1.1544053947399682, -1.4266032431173417},
    {2.3667594107345415, -3.4816336378191783},
    {3.7504397177257425, -7.5087447782395298},
};
static const normal_node rule15[] = {
    {0, -1.1448881338708286},
    {0.799129068324548, -1.4590272451296609},
    {1.6067100690287297, -2.4144355629216911},
    {2.4324368270097581, -4.0532539930241258},
    {3.2890824243987664, -6.4583641964156593},
    {4.1962077112690155, -9.782660903562082},
    {5.1900935913047812, -14.330441330013045},
    {6.3639478888298386, -20.875292951511394},
};
static const normal_node rule31[] = {
    {0, -1.4992653688351678},
    {0.55994758784100285, -1.6547909651774733},
    {1.1212973740470094, -2.1229077816722888},
    {1.6854979050690519, -2.9083212300429597},
    {2.2540950007544107, -4.0191697908807136},
    {2.8287927681575078, -5.4675131799025429},
    {3.4115324158431557, -7.2701159684965271},
    {4.0046009014912229, -9.4496610617464949},
    {4.6107897973239904, -12.036633323277744},
    {5.2336415117127073, -15.072318164132991},
    {5.877855885986258, -18.613788468576622},
    {6.5500142687656826, -22.74274067966725},
    {7.2600004888908645, -27.582608773304369},
    {8.0241932273616463, -33.336264159451773},
    {8.8743014094887904, -40.38757804006972},
    {9.893385708986651, -49.699065599874821},
};

/* Each independent group has its own scalar mode and curvature. Accumulate the
   log correction to Laplace in one pass per node, rather than rescanning each group. */
static double
quadrature_correction (mixed_work *w)
{
  size_t count = w->opt->quadrature;
  const normal_node *rule = count == 7 ? rule7 : count == 15 ? rule15 : rule31;
  const crpx_mixed_plan *p = w->plan;
  double sd = w->fit->scales[0];
  for (size_t j = 0; j < p->nodes; j++) w->r[j] = rule[0].log_weight;
  for (size_t k = 1; k <= count / 2; k++)
    for (int sign = -1; sign <= 1; sign += 2) {
      double x = sign * rule[k].x;
      for (size_t j = 0; j < p->nodes; j++) {
        double delta = x / sqrt (w->den[j]);
        w->node_value[j] = delta;
        w->h[j] = rule[k].log_weight + .5 * x * x - delta * (w->mode[j] + .5 * delta);
      }
      for (size_t i = 0; i < p->n; i++) {
        size_t j = p->node[i];
        double eta = w->fixed[i] + w->fit->latent[i];
        double shifted = eta + sd * p->loading[i] * w->node_value[j];
        reg_row a = reg_observation (w->data, i, w->opt->family, w->opt->shape, eta, 0);
        reg_row b = reg_observation (w->data, i, w->opt->family, w->opt->shape, shifted, 0);
        w->h[j] += b.ll - a.ll;
      }
      for (size_t j = 0; j < p->nodes; j++) w->r[j] += reg_softplus (w->h[j] - w->r[j]);
    }
  double sum = 0;
  for (size_t j = 0; j < p->nodes; j++) sum += w->r[j];
  return sum;
}

static crpx_status
laplace_objective (mixed_work *w, const double *beta)
{
  const crpx_regression_data *d = w->data;
  size_t m = w->plan->effects;
  memcpy (w->fit->coefficients, beta, d->predictors * sizeof (double));
  for (size_t i = 0; i < d->observations; i++)
    w->fixed[i] = offset_at (d, i) + reg_dot (d->design + i * d->predictors, beta, d->predictors);
  memset (w->mode, 0, m * sizeof (double));
  double value = conditional_objective (w, w->mode);
  if (!isfinite (value)) return CRPX_ERROR_NUMERIC;
  for (size_t it = 0; it < 100; it++) {
    crpx_status status = solve_working (w);
    if (status) return status;
    double change = 0;
    for (size_t j = 0; j < m; j++) {
      if (!isfinite (w->candidate[j])) return CRPX_ERROR_NUMERIC;
      change = fmax (change, fabs (w->candidate[j] - w->mode[j]) / (1 + fabs (w->mode[j])));
    }
    if (change < 1e-10) {
      /* Determinants are for the current mode, in standardised coordinates. */
      w->fit->log_likelihood = value - .5 * w->logdet;
      if (w->opt->quadrature > 1) w->fit->log_likelihood += quadrature_correction (w);
      return isfinite (w->fit->log_likelihood) ? CRPX_OK : CRPX_ERROR_NUMERIC;
    }
    bool accepted = false;
    for (double rate = 1; rate >= 0x1p-40; rate *= .5) {
      for (size_t j = 0; j < m; j++) w->trial[j] = w->mode[j] + rate * (w->candidate[j] - w->mode[j]);
      double trial = conditional_objective (w, w->trial);
      if (!isfinite (trial) || trial < value - 128 * DBL_EPSILON * (1 + fabs (value))) continue;
      memcpy (w->mode, w->trial, m * sizeof (double));
      value = trial;
      accepted = true;
      break;
    }
    if (!accepted) return CRPX_ERROR_CONVERGENCE;
  }
  return CRPX_ERROR_CONVERGENCE;
}

/* The simplex may cross zero. Opposite signs represent the same variance, so
   report the absolute scale. Public scoring calls validate non-negative scales. */
static crpx_status
score_at_scales (mixed_work *w, const double *beta, const double *scales)
{
  const crpx_mixed_plan *p = w->plan;
  for (size_t j = 0; j < p->count; j++) {
    w->fit->scales[j] = fabs (scales[j]);
    if (j != p->primary)
      for (size_t k = 0; k < p->terms[j].levels; k++) w->mult[p->terms[j].column + k] = fabs (scales[j]);
  }
  if (w->opt->family == CRPX_GLM_GAUSSIAN) return gaussian_objective (w);
  return laplace_objective (w, beta);
}

static crpx_status
negative_log_likelihood (const double *point, size_t n, void *params, double *value)
{
  mixed_work *w = params;
  crpx_status status = score_at_scales (w, point, point + n - w->plan->count);
  *value = -w->fit->log_likelihood;
  return status;
}

static crpx_status
fit_mixed_parameters (mixed_work *w)
{
  const crpx_mixed_options *o = w->opt;
  /* Gaussian coefficients have a closed-form estimate at each set of scales.
     For other families optimise the coefficients and scales together. */
  size_t k = o->family == CRPX_GLM_GAUSSIAN ? 0 : w->data->predictors;
  size_t dim = k + w->plan->count;
  crpx_simplex *simplex = NULL;
  crpx_status status = crpx_simplex_new (dim, negative_log_likelihood, w, &simplex);
  if (status) return status;
  double *point = calloc (dim, sizeof (double)), *step = malloc (dim * sizeof (double));
  if (!point || !step) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  for (size_t i = 0; i < dim; i++) {
    if (i < k) point[i] = o->initial_coefficients ? o->initial_coefficients[i] : 0;
    else point[i] = o->initial_scales ? o->initial_scales[i - k] : .5;
    step[i] = .15 * (1 + fabs (point[i]));
  }
  status = crpx_simplex_init (simplex, point, step);
  if (status == CRPX_OK)
    status = crpx_simplex_minimise (simplex, o->max_iterations, o->tolerance, o->tolerance, &w->fit->iterations);
  if (status == CRPX_OK) {
    memcpy (point, crpx_simplex_best_point (simplex), dim * sizeof (double));
    /* Check the actual boundary before rounding a small scale to zero. */
    double best = crpx_simplex_best_value (simplex);
    for (size_t j = k; j < dim; j++)
      if (fabs (point[j]) < 4 * o->tolerance) {
        double saved = point[j], value;
        point[j] = 0;
        if (negative_log_likelihood (point, dim, w, &value) ||
            value > best + 64 * DBL_EPSILON * (1 + fabs (best)))
          point[j] = saved;
        else best = value;
      }
    status = score_at_scales (w, point, point + k);
  }
done:
  crpx_simplex_free (simplex);
  free (point);
  free (step);
  return status;
}

/* A separating direction can give a flat numerical optimum with arbitrarily large
   coefficients. Test the fitted direction as a sufficient certificate. This is
   deliberately conservative: a full separation test would require a separate search. */
static bool
separates (const crpx_regression_data *d, crpx_glm_family family, const double *beta)
{
  if (family == CRPX_GLM_GAUSSIAN || family == CRPX_GLM_GAMMA) return false;
  bool strict = false;
  for (size_t i = 0; i < d->observations; i++) {
    double direction = reg_dot (d->design + i * d->predictors, beta, d->predictors);
    if (direction == 0) continue;
    if (direction < 0 && d->response[i] != 0) return false;
    if (direction > 0 && (family != CRPX_GLM_BINOMIAL || d->response[i] != trials_at (d, i))) return false;
    strict = true;
  }
  return strict;
}

static crpx_status
mixed_run (const crpx_mixed_plan *plan, const crpx_regression_data *data, const crpx_mixed_options *options,
           const double *beta, const double *scales, bool search, crpx_mixed_result **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!plan || !data || !options || plan->n != data->observations || plan->n <= data->predictors ||
      (search && (!options->max_iterations || !(options->tolerance > 0 && options->tolerance < 1))))
    return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Check plan size, fixed design and mixed model controls.");
  crpx_status status = reg_validate (data, options->family, options->shape);
  if (status) return reg_error (status, __func__, "Invalid regression rows, weights, trials or shape.");
  bool gaussian = options->family == CRPX_GLM_GAUSSIAN;
  if (!gaussian && options->reml)
    return reg_error (CRPX_ERROR_UNSUPPORTED, __func__, "REML requires Gaussian responses.");
  if (options->quadrature != 1 &&
      (gaussian || !plan->independent ||
       (options->quadrature != 7 && options->quadrature != 15 && options->quadrature != 31)))
    return reg_error (CRPX_ERROR_UNSUPPORTED, __func__,
                      "Adaptive quadrature requires a single independent scalar term and 7, 15 or 31 nodes.");
  if (search) {
    scales = options->initial_scales;
    beta = options->initial_coefficients;
  }
  if ((!search && (!scales || (!gaussian && !beta))) || (gaussian && beta) ||
      (beta && !crpx_numerics_valid (beta, 1, data->predictors)))
    return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                      "Supply scales and non-Gaussian coefficients. Gaussian fits profile coefficients internally.");
  if (scales)
    for (size_t j = 0; j < plan->count; j++)
      if (!isfinite (scales[j]) || scales[j] < 0)
        return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                          "Random effect scales must be finite and non-negative.");
  mixed_work work = {.plan = plan, .data = data, .opt = options};
  status = allocate_work (&work);
  /* Conditional evaluations permit a redundant fixed design. An outer search needs full rank. */
  if (!status && search && !gaussian)
    status = crpx_least_squares_solve (data->design, plan->n, data->predictors, data->response, work.fit->coefficients);
  if (!status) status = search ? fit_mixed_parameters (&work) : score_at_scales (&work, beta, scales);
  release_work (&work);
  if (status) {
    crpx_mixed_result_free (work.fit);
    return reg_error (status, __func__,
                      status == CRPX_ERROR_CONVERGENCE
                          ? "Mixed fit did not converge. Check starting values and iteration budget."
                          : "Mixed model failed. Check rank, residual variation, scale and workspace size.");
  }
  if (search && separates (data, options->family, work.fit->coefficients)) {
    crpx_mixed_result_free (work.fit);
    return reg_error (CRPX_ERROR_CONVERGENCE, __func__, "A separating fixed effect prevents a finite maximum.");
  }
  if (search)
    for (size_t i = 0; i < plan->count; i++)
      if (work.fit->scales[i] == 0) {
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                                 "A random effect has zero estimated variance. Inspect the boundary fit.");
        break;
      }
  *out = work.fit;
  return CRPX_OK;
}

crpx_status
crpx_mixed_score_at_scales (const crpx_mixed_plan *plan, const crpx_regression_data *data,
                            const crpx_mixed_options *options, const double *beta, const double *scales,
                            crpx_mixed_result **out)
{
  return mixed_run (plan, data, options, beta, scales, false, out);
}

crpx_status
crpx_mixed_fit (const crpx_mixed_plan *plan, const crpx_regression_data *data, const crpx_mixed_options *options,
                crpx_mixed_result **out)
{
  return mixed_run (plan, data, options, NULL, NULL, true, out);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_mixed_evaluate (const crpx_mixed_plan *plan, const crpx_regression_data *data, const crpx_mixed_options *options,
                     const double *coefficients, const double *scales, crpx_mixed_result **out)
{ return crpx_mixed_score_at_scales (plan, data, options, coefficients, scales, out); }
