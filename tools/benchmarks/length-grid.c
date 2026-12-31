/* SPDX-License-Identifier: MIT */
/* Prepared likelihood on reproducible binary trees. See docs/tree-algorithms.md.
   Run with a Release library. For allocation counts use static libraries and
   -DCOUNT_ALLOCATIONS -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc with GNU ld. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/phylogenetics.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)

#ifdef COUNT_ALLOCATIONS
/* Count requests from statically linked objects during warm scoring. */
static size_t requests, bytes;
void *__wrap_malloc (size_t size);
void *__wrap_calloc (size_t n, size_t size);
void *__wrap_realloc (void *p, size_t size);
void *__real_malloc (size_t size);
void *__real_calloc (size_t n, size_t size);
void *__real_realloc (void *p, size_t size);
void *
__wrap_malloc (size_t size)
{
  ++requests;
  bytes += size;
  return __real_malloc (size);
}
void *
__wrap_calloc (size_t n, size_t size)
{
  ++requests;
  bytes += n * size;
  return __real_calloc (n, size);
}
void *
__wrap_realloc (void *p, size_t size)
{
  ++requests;
  bytes += size;
  return __real_realloc (p, size);
}
#endif

enum { MAX_TIPS = 500, MAX_FEATURES = 1000 };
static const double lengths[] = {0.001, 0.01, 0.1};

typedef struct {
  size_t tips, states, features;
  bool continuous;
  crpx_likelihood_binding *binding;
  crpx_substitution_model *base;
  double score, per_feature[MAX_FEATURES];
  size_t alternatives;
  crpx_likelihood_binding *nni[2 * MAX_TIPS];
  double reference[2 * MAX_TIPS];
} trial;

/* Internal nodes occupy [0, tips-2] and have children 2i+1 and 2i+2.
   The two length regimes use precisely the same observations. */
static void
prepare (trial *t)
{
  char labels[MAX_TIPS][16];
  const char *names[MAX_TIPS];
  const size_t n = t->tips, k = t->states;
  crpx_tree *tree;
  OK (crpx_tree_new (&tree));
  uint64_t branches = 7461, traits = 9547;
  for (crpx_node_id i = 0; i < 2 * n - 1; ++i) {
    crpx_node_id id;
    OK (crpx_tree_add_node (tree, i ? (i - 1) / 2 : CRPX_NODE_NONE, &id));
    assert (id == i);
    if (i) {
      double x = t->continuous ? .001 * pow (100, crpx_splitmix_uniform (&branches)) : lengths[i % 3];
      OK (crpx_tree_set_branch_length (tree, i, x));
    }
    if (i >= n - 1) {
      size_t tip = i - (n - 1);
      snprintf (labels[tip], sizeof labels[tip], "tip%u", (unsigned)tip);
      names[tip] = labels[tip];
      OK (crpx_tree_set_label (tree, i, names[tip]));
    }
  }
  OK (crpx_tree_set_rooted (tree, true));

  /* Synthetic clustered features with occasional one-step changes.
     The benchmark measures numerical error, not statistical fit. */
  size_t *observations = malloc (t->features * n * sizeof *observations);
  assert (observations);
  for (size_t p = 0; p < t->features; ++p) {
    size_t state[2 * MAX_TIPS];
    state[0] = p % k;
    for (size_t i = 1; i < 2 * n - 1; ++i) {
      size_t parent = state[(i - 1) / 2];
      double u = crpx_splitmix_uniform (&traits);
      if (u < .05 && parent) --parent;
      else if (u > .95 && parent + 1 < k) ++parent;
      state[i] = parent;
      if (i >= n - 1) observations[p * n + i - (n - 1)] = parent;
    }
  }
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (names, n, t->features, k, observations, NULL, false, &data));
  OK (crpx_likelihood_binding_new (tree, data, &t->binding));
  /* In the LG grid sweep also compare both rooted nearest-neighbour
     interchanges around each internal edge. Lengths follow child IDs. */
  if (t->continuous && n == 50 && k == 20) {
    for (crpx_node_id i = 1; i < n - 1; ++i) {
      crpx_node_id sibling = i % 2 ? i + 1 : i - 1;
      for (crpx_node_id child = 2 * i + 1; child <= 2 * i + 2; ++child) {
        crpx_tree *other;
        OK (crpx_tree_clone (tree, &other));
        OK (crpx_tree_swap_subtrees (other, sibling, child));
        OK (crpx_likelihood_binding_new (other, data, &t->nni[t->alternatives++]));
        crpx_tree_free (other);
      }
    }
  }
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  free (observations);

  if (k == 4) OK (crpx_substitution_model_new_hky ((double[]){3, 2, 1, 4}, 2, &t->base));
  else if (k == 20) OK (crpx_substitution_model_new_protein (CRPX_PROTEIN_LG, NULL, &t->base));
  else if (k == 61) OK (crpx_substitution_model_new_gy94 (2, .5, NULL, &t->base));
  else {
    double *rates = malloc (k * k * sizeof *rates);
    assert (rates);
    for (size_t i = 0; i < k * k; ++i) rates[i] = .5;
    if (k == 128) OK (crpx_substitution_model_new_from_exchangeabilities (k, rates, rates, &t->base));
    else OK (crpx_substitution_model_new_ordered (k, rates, rates, rates, &t->base));
    free (rates);
  }
}

static double
elapsed_us (clock_t start)
{ return 1e6 * (double)(clock () - start) / CLOCKS_PER_SEC; }

/* Construct the collection once per model, then reuse it for each evaluation.
   Average short preparation runs including destruction of all but the last copy. */
static void
measure (trial *t, const char *method, crpx_length_lookup lookup, const double *points, size_t count)
{
  crpx_substitution_model *grid = NULL;
  double setup = 0;
  if (points) {
    clock_t start = clock ();
    size_t builds = 0;
    do {
      crpx_substitution_model_free (grid);
      OK (crpx_substitution_model_new_length_grid (t->base, points, count, lookup, CRPX_LENGTH_FLOOR, &grid));
      ++builds;
    } while (elapsed_us (start) < 5000 && builds < 10000);
    setup = elapsed_us (start) / (double)builds;
  }
  const crpx_substitution_model *model = grid ? grid : t->base;
  crpx_likelihood_workspace *w;
  OK (crpx_likelihood_workspace_new (&w));
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.retain_partials = false;
  double score;
  clock_t start = clock ();
  OK (crpx_likelihood_evaluate_prepared (t->binding, model, &options, w, &score));
  double warm = elapsed_us (start);
  assert (isfinite (score));
  const double *logs = crpx_likelihood_workspace_pattern_log_likelihoods (w, NULL);
  double error = 0;
  if (!grid) t->score = score;
  for (size_t p = 0; p < t->features; ++p) {
    if (!grid) t->per_feature[p] = logs[p];
    error = fmax (error, fabs (logs[p] - t->per_feature[p]));
  }
  if (lookup == CRPX_LENGTH_EXACT) assert (error < 1e-8 && fabs (score - t->score) < 1e-8 * (double)t->features);

  /* Keep individual fast measurements above the timer resolution. */
  size_t repeats = (size_t)(10000 / (1 + warm)) + 1;
  double times[3];
#ifdef COUNT_ALLOCATIONS
  requests = bytes = 0;
#endif
  for (size_t b = 0; b < 3; ++b) {
    start = clock ();
    for (size_t i = 0; i < repeats; ++i) {
      double again;
      OK (crpx_likelihood_evaluate_prepared (t->binding, model, &options, w, &again));
      assert (again == score);
    }
    double value = elapsed_us (start) / (double)repeats;
    size_t j = b;
    for (; j && value < times[j - 1]; --j) times[j] = times[j - 1];
    times[j] = value;
  }
  size_t grid_bytes = grid ? crpx_substitution_model_grid_storage_size (grid) : 0;
  printf ("%zu\t%zu\t%zu\t%s\t%s\t%zu\t%.3f\t%zu\t%.3f\t%zu\t%zu\t", t->tips, t->states, t->features,
          t->continuous ? "continuous" : "three", method, count, setup, repeats, times[1],
          crpx_likelihood_workspace_storage_size (w), grid_bytes);
#ifdef COUNT_ALLOCATIONS
  printf ("%zu\t%zu\t", requests / (3 * repeats), bytes / (3 * repeats));
#else
  printf ("NA\tNA\t");
#endif
  /* Exclude pairs tied at the reference precision. A new tie counts as
     a lost ordering. The original tree is candidate zero. */
  size_t pairs = 0, lost = 0;
  double candidates[2 * MAX_TIPS] = {score};
  for (size_t i = 0; i <= t->alternatives; ++i) {
    if (i) OK (crpx_likelihood_evaluate_prepared (t->nni[i - 1], model, &options, w, &candidates[i]));
    assert (isfinite (candidates[i]));
    if (!grid) t->reference[i] = candidates[i];
    for (size_t j = 0; j < i; ++j) {
      double difference = t->reference[i] - t->reference[j];
      if (fabs (difference) <= 1e-8) continue;
      ++pairs;
      if (copysign (1, difference) * (candidates[i] - candidates[j]) <= 1e-8) ++lost;
    }
  }
  printf ("%.15g\t%.8g\t%.8g\t%zu\t%zu\n", score, score - t->score, error, pairs, lost);
  fflush (stdout);
  crpx_likelihood_workspace_free (w);
  crpx_substitution_model_free (grid);
}

static void
compare (size_t tips, size_t states, size_t features, bool continuous)
{
  trial t = {.tips = tips, .states = states, .features = features, .continuous = continuous};
  prepare (&t);
  measure (&t, "ordinary", CRPX_LENGTH_EXACT, NULL, 0);
  if (!continuous) measure (&t, "exact", CRPX_LENGTH_EXACT, lengths, 3);
  else {
    /* Sweep grid size on a common case. Keep the large-state runs small. */
    bool sweep = tips == 50 && states == 20;
    for (size_t n = sweep ? 8 : 32; n <= (sweep ? 128u : 32u); n *= 2) {
      double points[128];
      OK (crpx_length_grid_init_logarithmic (lengths[0], lengths[2], CRPX_LENGTH_FLOOR, n, points));
      measure (&t, "nearest", CRPX_LENGTH_NEAREST, points, n);
      measure (&t, "interpolate", CRPX_LENGTH_INTERPOLATE, points, n);
    }
  }
  crpx_substitution_model_free (t.base);
  for (size_t i = 0; i < t.alternatives; ++i) crpx_likelihood_binding_free (t.nni[i]);
  crpx_likelihood_binding_free (t.binding);
}

int
main (void)
{
  printf ("tips\tstates\tfeatures\tlengths\tmethod\tgrid_points\tsetup_us\trepeats_per_block\tmedian_score_us\t"
          "workspace_bytes\tgrid_bytes\twarm_requests\twarm_requested_bytes\tlog_likelihood\tdelta\t"
          "max_feature_error\tordered_pairs\tlost_orderings\n");
  const size_t states[] = {4, 20, 61, 128, 512};
  for (size_t n = 50; n <= MAX_TIPS; n *= 10) {
    for (size_t i = 0; i < sizeof states / sizeof *states; ++i) {
      size_t k = states[i], p = k >= 128 ? 1 : 4;
      compare (n, k, p, false);
      if (k <= 128) compare (n, k, p, true);
      if (k <= 20 || (k == 61 && n == 50)) compare (n, k, 100, false);
    }
  }
  compare (50, 4, MAX_FEATURES, false);
  return 0;
}
