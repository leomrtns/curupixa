/* SPDX-License-Identifier: MIT */
/* Per-evaluation cost for four discrete traits on a fixed eight-tip tree. See docs/characters.md. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/phylogenetics.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define OK(x) assert ((x) == CRPX_OK)

static void
measure (size_t k, bool dense)
{
  const char *labels[] = {"a", "b", "c", "d", "e", "f", "g", "h"};
  const char *newick = "(((a:0.1,b:0.2):0.2,(c:0.1,d:0.3):0.1):0.4,((e:0.1,f:0.4):0.1,(g:0.2,h:0.1):0.3):0.3);";
  crpx_tree *tree;
  crpx_character_data *data;
  crpx_likelihood_binding *binding;
  crpx_likelihood_workspace *w;
  crpx_substitution_model *m;
  OK (crpx_tree_new_from_newick (newick, &tree, NULL));
  size_t obs[32];
  /* Local changes on each trait. Across traits cover the range of the alphabet. */
  for (size_t i = 0; i < 32; ++i) obs[i] = (i / 8) * ((k - 4) / 3) + (i + i / 8) % 4;
  OK (crpx_character_data_new_from_states (labels, 8, 4, k, obs, NULL, true, &data));
  OK (crpx_likelihood_binding_new (tree, data, &binding));
  OK (crpx_likelihood_workspace_new (&w));
  double *rates = malloc (k * k * sizeof (*rates));
  assert (rates);
  for (size_t i = 0; i < k * k; ++i) rates[i] = 1;
  if (dense) OK (crpx_substitution_model_new_from_exchangeabilities (k, rates, rates, &m));
  else OK (crpx_substitution_model_new_ordered (k, rates, rates, rates, &m));
  free (rates);
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.retain_partials = false;
  double score;
  OK (crpx_likelihood_evaluate_prepared (binding, m, &options, w, &score));
  assert (isfinite (score));
  /* Equal exchangeabilities give a closed-form independent check. */
  if (dense) {
    double expected;
    crpx_substitution_model *analytic;
    OK (crpx_substitution_model_new_poisson (k, &analytic));
    OK (crpx_likelihood_evaluate_prepared (binding, analytic, &options, w, &expected));
    assert (fabs (score - expected) < 1e-9);
    crpx_substitution_model_free (analytic);
  }
  size_t passes = 0;
  clock_t start = clock ();
  double elapsed;
  do {
    double repeat;
    OK (crpx_likelihood_evaluate_prepared (binding, m, &options, w, &repeat));
    assert (score == repeat);
    ++passes;
    elapsed = (double)(clock () - start) / CLOCKS_PER_SEC;
  } while (elapsed < .15 || passes < 3);
  printf ("%s\t%zu\t%zu\t%.3f\t%zu\t%.12g", dense ? "dense" : "ordered", k, passes, 1e6 * elapsed / passes,
          crpx_likelihood_workspace_storage_size (w), score);
  crpx_log_likelihood_interval bounds;
  passes = 0;
  start = clock ();
  do {
    OK (crpx_likelihood_evaluate_truncated (binding, m, &options, 1e-12, w, &bounds));
    assert (score >= bounds.lower - 1e-9 && score <= bounds.upper + 1e-9);
    ++passes;
    elapsed = (double)(clock () - start) / CLOCKS_PER_SEC;
  } while (elapsed < .15 || passes < 3);
  printf ("\t%zu\t%.3f\t%.12g\t%.12g\t%zu\n", passes, 1e6 * elapsed / passes, score - bounds.lower,
          bounds.upper - bounds.lower, crpx_likelihood_workspace_storage_size (w));
  fflush (stdout);
  crpx_likelihood_workspace_free (w);
  crpx_likelihood_binding_free (binding);
  crpx_substitution_model_free (m);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
}

int
main (void)
{
  const size_t sizes[] = {4, 20, 61, 128, 256, 512};
  printf (
      "generator\tstates\titerations\tcpu_us_per_score\tworkspace_bytes\tlog_likelihood\ttruncated_iterations\ttruncated_cpu_us\tobserved_error\tinterval_width\ttruncated_workspace_bytes\n");
  for (size_t i = 0; i < sizeof sizes / sizeof *sizes; ++i) {
    measure (sizes[i], false);
    measure (sizes[i], true);
  }
  return 0;
}
