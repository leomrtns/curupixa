/* SPDX-License-Identifier: MIT */
/* CTMC products and complete kernels. Run independently of CTest, see docs/numerics.md. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/ctmc.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define OK(call) assert ((call) == CRPX_OK)

static size_t requests, bytes;
void *__real_malloc (size_t size);
void *__real_calloc (size_t n, size_t size);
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

enum method { BUILD, MATRIX, ACTION, APPROX, LOG_ACTION };
typedef struct {
  size_t n;
  bool ordered, integrated;
  crpx_markov *m;
  double *q, *kernel, *input, *output, *reference, *log_input;
} study;

static void
run (study *s, enum method method)
{
  switch (method) {
  case BUILD: {
    crpx_markov *copy;
    OK (crpx_markov_new (s->n, s->q, &copy));
    crpx_markov_free (copy);
    break;
  }
  case MATRIX:
    OK (crpx_markov_compute_transition_matrix (s->m, 0.5, s->integrated, s->kernel, s->n * s->n));
    break;
  case ACTION:
    OK (crpx_markov_apply_transition (s->m, 0.5, s->integrated, false, s->input, s->output));
    break;
  case LOG_ACTION:
    OK (crpx_markov_apply_transition_log (s->m, 0.5, false, s->log_input, s->output));
    break;
  case APPROX: {
    double tail;
    OK (crpx_markov_apply_transition_truncated (s->m, 0.5, false, s->input, 1e-6, s->output, &tail));
    assert (tail <= 1e-6);
    break;
  }
  }
}

/* Verify row sums and action accuracy against a direct product with the complete kernel. */
static double
verify (study *s, enum method method)
{
  double error = 0;
  for (size_t i = 0; i < s->n; ++i) {
    if (method == MATRIX) {
      double sum = 0;
      s->reference[i] = 0;
      for (size_t j = 0; j < s->n; ++j) {
        double p = s->kernel[i * s->n + j];
        assert (p >= 0);
        sum += p;
        s->reference[i] += p * s->input[j];
      }
      error = fmax (error, fabs (1 - sum));
    } else if (method != BUILD) {
      assert (isfinite (s->output[i]));
      double value = method == LOG_ACTION ? exp (s->output[i]) : s->output[i];
      error = fmax (error, fabs (value - s->reference[i]));
    }
  }
  assert (error <= (method == APPROX ? 1e-6 : 1e-12));
  return error;
}

static void
measure (study *s, enum method method, const char *input)
{
  const char *name[] = {"prepare", "transition", "apply", "truncated", "log_apply"};
  requests = bytes = 0;
  clock_t start = clock ();
  run (s, method);
  double warm = (double)(clock () - start) / CLOCKS_PER_SEC;
  size_t allocations = requests, allocated = bytes;
  size_t repeat = warm > .005 ? 1 : (size_t)(.005 / (warm + 1e-7)) + 1;
  if (repeat > 10000) repeat = 10000;
  double times[5];
  for (size_t i = 0; i < 5; ++i) {
    start = clock ();
    for (size_t j = 0; j < repeat; ++j) run (s, method);
    double t = 1e6 * (clock () - start) / CLOCKS_PER_SEC / repeat;
    size_t j = i;
    for (; j && times[j - 1] > t; --j) times[j] = times[j - 1];
    times[j] = t;
  }
  double error = verify (s, method);
  printf ("%zu\t%s\t%s\t%s\t%s\t%zu\t%.4f\t%.4f\t%.4f\t%zu\t%zu\t%.5g\n", s->n, s->ordered ? "ordered" : "dense",
          method == BUILD ? "both" : (s->integrated ? "exponential" : "fixed"), name[method], input, repeat, times[0],
          times[2], times[4], allocations, allocated, error);
}

static void
experiment (size_t n, bool ordered)
{
  double *memory = calloc (2 * n * n + 4 * n, sizeof (double));
  assert (memory);
  study s = {n,
             ordered,
             false,
             NULL,
             memory,
             memory + n * n,
             memory + 2 * n * n,
             memory + 2 * n * n + n,
             memory + 2 * n * n + 2 * n,
             memory + 2 * n * n + 3 * n};
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < n; ++j) {
      if (j == i) continue;
      double rate = ordered ? .5 * (i + 1 == j || j + 1 == i) : 1.0 / (n - 1);
      s.q[i * n + j] = rate;
      s.q[i * n + i] -= rate;
    }
  }
  OK (crpx_markov_new (n, s.q, &s.m));
  measure (&s, BUILD, "none");
  for (int b = 0; b < 2; ++b) {
    s.integrated = b;
    for (size_t i = 0; i < n; ++i) s.input[i] = (i % 17 + 1) / 17.;
    measure (&s, MATRIX, "none");
    measure (&s, ACTION, "positive");
    if (!b) {
      measure (&s, APPROX, "positive");
      for (size_t i = 0; i < n; ++i) s.log_input[i] = log (s.input[i]);
      measure (&s, LOG_ACTION, "positive");
    }
    for (size_t i = 0; i < n; ++i) {
      s.input[i] = i == 0;
      s.reference[i] = s.kernel[i * n];
    }
    measure (&s, ACTION, "indicator");
    if (!b) {
      measure (&s, APPROX, "indicator");
      for (size_t i = 0; i < n; ++i) s.log_input[i] = i == 0 ? 0 : -INFINITY;
      measure (&s, LOG_ACTION, "indicator");
    }
  }
  crpx_markov_free (s.m);
  free (memory);
}
int
main (void)
{
  printf (
      "states\tgenerator\tduration\tmethod\tinput\trepeats\tmin_us\tmedian_us\tmax_us\tallocations\tbytes\tmax_abs_error\n");
  const size_t sizes[] = {20, 61, 128, 512};
  for (size_t i = 0; i < sizeof (sizes) / sizeof (*sizes); ++i) {
    experiment (sizes[i], false);
    experiment (sizes[i], true);
  }
  return 0;
}
