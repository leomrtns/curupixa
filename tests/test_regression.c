/* SPDX-License-Identifier: MIT */
/* Analytical fits, independent dense references and direct quadrature. */
#include "core.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#define OK(call) assert ((call) == CRPX_OK)
static void
near_value (double a, double b, double tol)
{
  if (!(fabs (a - b) < tol)) fprintf (stderr, "%.15g != %.15g within %g\n", a, b, tol);
  assert (fabs (a - b) < tol);
}

static void
fixed (void)
{
  /* Replication, offsets and grouped counts. Each distinct design row has its own mean. */
  double x[] = {1, 0, 1, 0, 1, 1, 1, 1}, w[] = {2, 1, 1, 2}, y[] = {1, 4, 2, 5};
  double offset[] = {0, 0, 0, 0}, trials[] = {5, 5, 5, 5};
  crpx_regression_data d = {4, 2, x, y, w, offset, NULL};
  crpx_glm_options o;
  crpx_glm_result *r;
  for (int f = CRPX_GLM_GAUSSIAN; f <= CRPX_GLM_GAMMA; f++) {
    crpx_glm_options_init (&o, (crpx_glm_family)f);
    o.shape = 2.5;
    d.trials = f == CRPX_GLM_BINOMIAL ? trials : NULL;
    offset[2] = offset[3] = f == CRPX_GLM_GAUSSIAN ? 2 : log (2);
    OK (crpx_glm_fit (&d, &o, &r));
    double ll, pred[4];
    OK (crpx_glm_log_likelihood (&d, o.family, o.shape, r->coefficients, r->variance, &ll));
    near_value (r->log_likelihood, ll, 1e-9);
    OK (crpx_glm_predict (o.family, 4, 2, x, r->coefficients, offset, NULL, pred));
    for (size_t i = 0; i < 4; i++) {
      near_value (r->fitted[i], pred[i], 1e-12);
      near_value (pred[i], (i < 2 ? 2. : 4.) / (d.trials ? 5 : 1), 1e-7);
    }
    if (f == CRPX_GLM_GAUSSIAN) near_value (r->variance, 2, 1e-12);
    if (f == CRPX_GLM_BINOMIAL) {
      /* Independent grouped binomial PMF, including combinatorial constants. */
      double exact = 0;
      for (size_t i = 0; i < 4; i++)
        exact += w[i] * (log (i == 2 ? 10 : i == 3 ? 1 : 5) + y[i] * log (pred[i]) + (5 - y[i]) * log1p (-pred[i]));
      near_value (ll, exact, 1e-10);
    }
    crpx_glm_result_free (r);
  }
  /* Complete separation. Jeffreys' adjustment adds half a success and half a failure per cell. */
  double binary[] = {0, 0, 1, 1}, ridge[] = {0, 1};
  d.response = binary;
  d.weights = NULL;
  d.offset = NULL;
  crpx_glm_options_init (&o, CRPX_GLM_BINOMIAL);
  assert (crpx_glm_fit (&d, &o, &r) != CRPX_OK && !r);
  o.firth = true;
  OK (crpx_glm_fit (&d, &o, &r));
  near_value (r->coefficients[0], -log (5), 1e-7);
  near_value (r->coefficients[1], 2 * log (5), 1e-7);
  crpx_glm_result_free (r);
  /* Changing predictor units leaves the probabilities unchanged. */
  x[5] = x[7] = 1e11;
  OK (crpx_glm_fit (&d, &o, &r));
  near_value (r->fitted[2], 5. / 6, 1e-7);
  crpx_glm_result_free (r);
  x[5] = x[7] = 1;
  o.ridge = ridge;
  assert (crpx_glm_fit (&d, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  o.firth = false;
  OK (crpx_glm_fit (&d, &o, &r));
  near_value (r->coefficients[1], 2 * (1 - r->fitted[2]), 1e-8);
  crpx_glm_result_free (r);
  binary[0] = 2;
  assert (crpx_glm_fit (&d, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  binary[0] = 0;
  o.ridge = NULL;
  x[5] = x[7] = 0;
  assert (crpx_glm_fit (&d, &o, &r) == CRPX_ERROR_RANK && !r);
}

static void
gaussian (void)
{
  /* Three balanced pairs, means 1, 4, 7. Within SS=6. The ANOVA solution
     separates within and between variances under both ML and REML. */
  double x[] = {1, 1, 1, 1, 1, 1}, y[] = {0, 2, 3, 5, 6, 8};
  size_t groups[] = {0, 0, 1, 1, 2, 2};
  crpx_random_term term = {3, groups, NULL, NULL};
  crpx_regression_data d = {6, 1, x, y, NULL, NULL, NULL};
  crpx_mixed_options o;
  crpx_mixed_options_init (&o, CRPX_GLM_GAUSSIAN);
  crpx_mixed_plan *p = NULL;
  crpx_mixed_result *r = NULL;
  OK (crpx_mixed_plan_new (6, NULL, &term, 1, &p));
  groups[1] = 100; /* Check deep copy. */
  for (int reml = 0; reml < 2; reml++) {
    o.reml = reml != 0;
    OK (crpx_mixed_fit (p, &d, &o, &r));
    double var = reml ? 8 : 5;
    near_value (r->variance, 2, 2e-6);
    near_value (r->coefficients[0], 4, 1e-10);
    near_value (r->scales[0] * r->scales[0] * r->variance, var, 1e-5);
    near_value (r->random_effects[0], -3 * var / (1 + var), 1e-6);
    crpx_mixed_result *check;
    OK (crpx_mixed_score_at_scales (p, &d, &o, NULL, r->scales, &check));
    near_value (check->log_likelihood, r->log_likelihood, 1e-12);
    crpx_mixed_result_free (check);
    crpx_mixed_result_free (r);
  }
  double flat[] = {0, 1, 0, 1, 0, 1};
  d.response = flat;
  OK (crpx_mixed_fit (p, &d, &o, &r));
  near_value (r->scales[0], 0, 2e-6);
  crpx_mixed_result_free (r);
  crpx_mixed_plan_free (p);
  assert (crpx_mixed_plan_new (6, NULL, &term, 1, &p) == CRPX_ERROR_INVALID_ARGUMENT && !p);
}

static void
crossed (void)
{
  /* A correlated random slope and an independent crossed intercept. Compare
     both coefficient estimates and determinants with the n-by-n marginal GLS. */
  size_t a[] = {0, 1, 0, 1, 0, 1}, b[] = {0, 0, 1, 1, 2, 2};
  double x[] = {1, 0, 1, 1, 1, 2, 1, 0, 1, 1, 1, 2}, z[] = {-1, 1, 1, 2, .5, 1};
  double w[] = {1, 2, 3, 2, 1, 1}, off[] = {.1, .2, .3, .2, .1, 0}, y[] = {1, 2, 4, 2, 6, 8}, adjusted[6];
  double c[] = {1, .25, .25, 2}, s[] = {.35, 1.1}, v[36];
  crpx_covariance *corr, *dense;
  OK (crpx_covariance_new (c, 2, &corr));
  crpx_random_term terms[] = {{2, a, z, corr}, {3, b, NULL, NULL}};
  crpx_mixed_plan *plan;
  OK (crpx_mixed_plan_new (6, NULL, terms, 2, &plan));
  crpx_covariance_free (corr);
  for (size_t i = 0; i < 6; i++) {
    adjusted[i] = y[i] - off[i];
    for (size_t j = 0; j < 6; j++)
      v[i * 6 + j] = (i == j) / w[i] + s[0] * s[0] * z[i] * z[j] * c[2 * a[i] + a[j]] + s[1] * s[1] * (b[i] == b[j]);
  }
  OK (crpx_covariance_new (v, 6, &dense));
  crpx_regression_workspace *work;
  OK (crpx_regression_workspace_new (&work));
  crpx_regression_data d = {6, 2, x, y, w, off, NULL};
  crpx_mixed_options o;
  crpx_mixed_options_init (&o, CRPX_GLM_GAUSSIAN);
  for (int reml = 0; reml < 2; reml++) {
    o.reml = reml != 0;
    crpx_regression_result *gls;
    crpx_mixed_result *r;
    OK (crpx_mixed_score_at_scales (plan, &d, &o, NULL, s, &r));
    OK (crpx_gaussian_regression_fit (dense, x, 2, adjusted, o.reml, work, &gls));
    near_value (r->log_likelihood, gls->log_likelihood, 1e-10);
    for (size_t k = 0; k < 2; k++) near_value (r->coefficients[k], gls->coefficients[k], 1e-10);
    for (size_t i = 0; i < 6; i++)
      near_value (r->latent[i], z[i] * r->random_effects[a[i]] + r->random_effects[2 + b[i]], 1e-10);
    crpx_regression_result_free (gls);
    crpx_mixed_result_free (r);
  }
  crpx_covariance_free (dense);
  crpx_regression_workspace_free (work);
  crpx_mixed_options_init (&o, CRPX_GLM_POISSON);
  crpx_mixed_result *r;
  double beta[] = {.3, .4};
  OK (crpx_mixed_score_at_scales (plan, &d, &o, beta, s, &r));
  /* Conditional mode equation for the independent factor. */
  for (size_t j = 0; j < 3; j++) {
    double score = 0;
    for (size_t i = 0; i < 6; i++)
      if (b[i] == j) score += w[i] * (y[i] - r->fitted[i]);
    near_value (r->random_effects[2 + j], s[1] * s[1] * score, 1e-8);
  }
  crpx_mixed_result_free (r);
  o.quadrature = 7;
  assert (crpx_mixed_score_at_scales (plan, &d, &o, beta, s, &r) == CRPX_ERROR_UNSUPPORTED && !r);
  crpx_mixed_plan_free (plan);
}

static void
integration (void)
{
  double x[] = {1, -1, 1, 0, 1, 1, 1, -1, 1, 0, 1, 1, 1, -1, 1, 0, 1, 1}, y[] = {0, 2, 4, 1, 3, 1, 0, 3, 2};
  size_t g[] = {0, 0, 0, 1, 1, 1, 2, 2, 2};
  crpx_random_term term = {3, g, NULL, NULL};
  crpx_regression_data d = {9, 2, x, y, NULL, NULL, NULL};
  crpx_mixed_options o;
  crpx_mixed_options_init (&o, CRPX_GLM_POISSON);
  crpx_mixed_plan *p;
  OK (crpx_mixed_plan_new (9, NULL, &term, 1, &p));
  crpx_mixed_result *r;
  double beta[] = {.2, -.3}, s = .7;
  for (size_t q = 1; q <= 31; q = q == 1 ? 7 : 2 * q + 1) {
    o.quadrature = q;
    OK (crpx_mixed_score_at_scales (p, &d, &o, beta, &s, &r));
    /* Independent 150-node unshifted standard-normal integration. */
    if (q == 31) near_value (r->log_likelihood, -19.246305170192766, 1e-9);
    crpx_mixed_result_free (r);
  }
  /* Both noncanonical links use observed curvature in the mode integral.
     Independent references integrate each joint density over [-14,14] standard
     deviations by adaptive Gauss-Kronrod quadrature (shape 2.5). */
  double positive[] = {1, 2, 4, 1, 3, 1, 1, 3, 2};
  d.response = positive;
  s = .5;
  o.shape = 2.5;
  o.family = CRPX_GLM_NEGATIVE_BINOMIAL;
  OK (crpx_mixed_score_at_scales (p, &d, &o, beta, &s, &r));
  near_value (r->log_likelihood, -17.690968523671515, 1e-9);
  crpx_mixed_result_free (r);
  o.family = CRPX_GLM_GAMMA;
  OK (crpx_mixed_score_at_scales (p, &d, &o, beta, &s, &r));
  near_value (r->log_likelihood, -17.362648864166367, 1e-9);
  crpx_mixed_result_free (r);
  s = 0;
  for (int f = CRPX_GLM_BINOMIAL; f <= CRPX_GLM_GAMMA; f++) {
    double ll, yy[] = {1, 1, 1, 1, 0, 0, 0, 0, 1};
    if (f == CRPX_GLM_GAMMA)
      for (size_t i = 0; i < 9; i++) yy[i] += 1;
    d.response = yy;
    o.family = (crpx_glm_family)f;
    o.shape = 2;
    OK (crpx_glm_log_likelihood (&d, o.family, o.shape, beta, 0, &ll));
    OK (crpx_mixed_score_at_scales (p, &d, &o, beta, &s, &r));
    near_value (r->log_likelihood, ll, 1e-10);
    crpx_mixed_result_free (r);
  }
  /* Symmetric groups give probability one half at the mean effect. */
  double successes[] = {1, 2, 1, 5, 5, 5, 9, 8, 9}, trials[] = {10, 10, 10, 10, 10, 10, 10, 10, 10};
  d.response = successes;
  d.trials = trials;
  crpx_mixed_options_init (&o, CRPX_GLM_BINOMIAL);
  for (size_t q = 1; q <= 15; q += 14) {
    o.quadrature = q;
    OK (crpx_mixed_fit (p, &d, &o, &r));
    near_value (r->coefficients[0], 0, 1e-5);
    near_value (r->coefficients[1], 0, 1e-5);
    assert (r->scales[0] > 1 && r->scales[0] < 2);
    crpx_mixed_result_free (r);
  }
  /* A constant response admits no finite logit intercept, even when floating
     point arithmetic gives a likelihood indistinguishable from one. */
  double zeros[9] = {0};
  d.response = zeros;
  o.quadrature = 1;
  assert (crpx_mixed_fit (p, &d, &o, &r) == CRPX_ERROR_CONVERGENCE && !r);
  d.response = successes;
  o.max_iterations = 1;
  assert (crpx_mixed_fit (p, &d, &o, &r) == CRPX_ERROR_CONVERGENCE && !r);
  crpx_mixed_plan_free (p);
}

/* Cross-check the dense-only path with an equivalent scalar autoregressive
   process. Both describe a series with covariance rho^|i-j| and repeated rows. */
static void
process (void)
{
  size_t parent[] = {SIZE_MAX, 0, 1}, node[] = {0, 1, 0, 2, 2, 1};
  double a[] = {0, .5, .5}, v[] = {1, .75, .75};
  double matrix[] = {1, .5, .25, .5, 1, .5, .25, .5, 1};
  crpx_random_process process = {3, parent, a, v, node};
  crpx_mixed_plan *forest, *dense;
  OK (crpx_mixed_plan_new (6, &process, NULL, 0, &forest));
  crpx_covariance *covariance;
  OK (crpx_covariance_new (matrix, 3, &covariance));
  crpx_random_term term = {3, node, NULL, covariance};
  OK (crpx_mixed_plan_new (6, NULL, &term, 1, &dense));
  crpx_covariance_free (covariance);
  parent[1] = 2;
  crpx_mixed_plan *invalid;
  assert (crpx_mixed_plan_new (6, &process, NULL, 0, &invalid) == CRPX_ERROR_INVALID_ARGUMENT && !invalid);
  double x[] = {1, 1, 1, 1, 1, 1}, y[] = {1, 2, 3, 4, 6, 2}, beta = .4, sd = .7;
  crpx_regression_data d = {6, 1, x, y, NULL, NULL, NULL};
  crpx_mixed_options o;
  crpx_mixed_options_init (&o, CRPX_GLM_POISSON);
  crpx_mixed_result *r, *s;
  OK (crpx_mixed_score_at_scales (forest, &d, &o, &beta, &sd, &r));
  OK (crpx_mixed_score_at_scales (dense, &d, &o, &beta, &sd, &s));
  near_value (r->log_likelihood, s->log_likelihood, 1e-9);
  for (size_t i = 0; i < 6; i++) near_value (r->latent[i], s->latent[i], 1e-9);
  crpx_mixed_result_free (r);
  crpx_mixed_result_free (s);
  crpx_mixed_plan_free (forest);
  crpx_mixed_plan_free (dense);
}

int
main (void)
{
  fixed ();
  gaussian ();
  crossed ();
  integration ();
  process ();
  return 0;
}
