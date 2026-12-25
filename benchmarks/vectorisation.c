/* SPDX-License-Identifier: MIT */
/* Serial compiler experiment. See the compiler experiments section of docs/parallelism.md.
   Compile this driver separately from the libraries to keep the call boundary in LTO builds. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/bipartition.h>
#include <curupixa/diversity.h>
#include <curupixa/dna.h>
#include <curupixa/partition.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)
enum { PASSES = 5, ROWS = 64, SITES = 4096, N = 512, D = 32, K = 8, CLIENTS = 256 };

/* Count allocation requests per public call, excluding generation of synthetic inputs. */
static size_t calls, bytes;
void *__real_malloc (size_t);
void *__real_calloc (size_t, size_t);
void *
__wrap_malloc (size_t n)
{
  ++calls;
  bytes += n;
  return __real_malloc (n);
}
void *
__wrap_calloc (size_t n, size_t size)
{
  ++calls;
  bytes += n * size;
  return __real_calloc (n, size);
}

static char reference[SITES], dna[2][ROWS][SITES];
static crpx_dna_score expected[3][ROWS];
static crpx_bipartition_t a[ROWS], b[ROWS];
static size_t different[ROWS];
static double points[N * D], similarity[CLIENTS * CLIENTS];
static size_t first[K], selected[K];
static double coverage[K];
static double sse;

/* Build an independent oracle from the known masks. One substitution per 16 sites on average
   makes the finite bound stop early. Mixed rows also exercise gaps, lowercase and U/T. */
static void
prepare (void)
{
  const unsigned masks[] = {1, 2, 4, 8, 5, 10, 15, 0, 0, 8, 1};
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 17, 100);
  for (size_t j = 0; j < SITES; ++j) reference[j] = "ACGT"[j % 4];
  for (size_t i = 0; i < ROWS; ++i) {
    for (size_t j = 0; j < SITES; ++j) {
      unsigned x = j % 4, y = ((crpx_rng_stream_next (&rng) & 15) ? x : (x + 1) % 4);
      for (size_t which = 0; which < 2; ++which) {
        unsigned z = which && !(j % 19) ? 4 + (j / 19 + i) % 7 : y;
        dna[which][i][j] = "ACGTRYN-?Ua"[z];
        if (!masks[z]) continue;
        crpx_dna_score *v = &expected[which][i];
        v->differences += !(masks[x] & masks[z]);
        ++v->compared;
        if (which && !expected[2][i].exceeded) {
          expected[2][i] = *v;
          expected[2][i].exceeded = v->differences > 8;
        }
      }
    }
  }
  /* Dyadic coordinates and equal-size groups permit an independent SSE check. */
  for (size_t c = 0; c < K; ++c) first[c] = c;
  for (size_t i = 0; i < N; ++i)
    for (size_t j = 0; j < D; ++j) points[i * D + j] = 4 * (i % K) + (crpx_rng_stream_next (&rng) & 255) / 256.;
  for (size_t c = 0; c < K; ++c)
    for (size_t j = 0; j < D; ++j) {
      double mean = 0;
      for (size_t i = c; i < N; i += K) mean += points[i * D + j];
      mean /= N / K;
      for (size_t i = c; i < N; i += K) {
        double delta = points[i * D + j] - mean;
        sse += delta * delta;
      }
    }
  for (size_t i = 0; i < CLIENTS * CLIENTS; ++i) similarity[i] = crpx_rng_stream_next (&rng) & 255;
  /* Compare each selection with a direct scan of all total similarities after adding a row. */
  bool used[CLIENTS] = {false};
  double best[CLIENTS] = {0};
  for (size_t t = 0; t < K; ++t) {
    for (size_t i = 0; i < CLIENTS; ++i)
      if (!used[i]) {
        double total = 0;
        for (size_t j = 0; j < CLIENTS; ++j) total += fmax (best[j], similarity[i * CLIENTS + j]);
        if (total > coverage[t]) {
          coverage[t] = total;
          selected[t] = i;
        }
      }
    used[selected[t]] = true;
    for (size_t j = 0; j < CLIENTS; ++j) best[j] = fmax (best[j], similarity[selected[t] * CLIENTS + j]);
  }
}

static void
make_pairs (size_t bits)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 17, bits);
  for (size_t i = 0; i < ROWS; ++i) {
    OK (crpx_bipartition_new (bits, &a[i]));
    OK (crpx_bipartition_new (bits, &b[i]));
    different[i] = 0;
    for (size_t j = 0; j < bits; ++j) {
      unsigned x = crpx_rng_stream_next (&rng) & 3;
      OK (crpx_bipartition_set (a[i], j, x & 1));
      OK (crpx_bipartition_set (b[i], j, x >> 1));
      different[i] += x == 1 || x == 2;
    }
  }
}

enum method { PLAIN, MIXED, CUTOFF, SHORT, LONG_BITS, KMEANS, FACILITY };
static const char *names[] = {"dna_plain", "dna_iupac", "dna_cutoff", "xor_500", "xor_32768", "kmeans", "facility"};
static const size_t repetitions[] = {256, 256, 8192, 262144, 4096, 48, 8};

static double
run (enum method method, size_t row)
{
  if (method <= CUTOFF) {
    crpx_dna_score s, check = expected[method][row];
    OK (crpx_dna_compare (reference, dna[method != PLAIN][row], SITES, CRPX_DNA_COMPATIBLE, false,
                          method == CUTOFF ? 8 : INFINITY, &s));
    assert (s.compared == check.compared && s.differences == check.differences && s.exceeded == check.exceeded);
    return s.differences + s.compared;
  }
  if (method <= LONG_BITS) {
    size_t x;
    OK (crpx_bipartition_xor_count (a[row], b[row], &x));
    assert (x == different[row]);
    return x;
  }
  if (method == KMEANS) {
    crpx_partition *p;
    OK (crpx_kmeans_run (points, N, D, K, first, NULL, 20, &p));
    assert (p->converged && fabs (p->cost - sse) <= 1e-12 * sse);
    for (size_t i = 0; i < N; ++i) assert (p->labels[i] == i % K);
    double cost = p->cost;
    crpx_partition_free (p);
    return cost;
  }
  size_t ids[K];
  crpx_selection_step steps[K];
  const crpx_greedy_options options = {.method = CRPX_GREEDY_FULL};
  OK (crpx_facility_select (similarity, CLIENTS, CLIENTS, NULL, K, &options, ids, steps));
  for (size_t t = 0; t < K; ++t) assert (ids[t] == selected[t] && steps[t].objective == coverage[t]);
  return steps[K - 1].objective;
}

int
main (int argc, char **argv)
{
  if (argc != 2) return 1;
  prepare ();
  for (int m = PLAIN; m <= FACILITY; ++m) {
    bool bits = m == SHORT || m == LONG_BITS;
    if (bits) make_pairs (m == SHORT ? 500 : 32768);
    double checksum = 0, ns[PASSES];
    size_t n = repetitions[m];
    for (size_t pass = 0; pass < PASSES; ++pass) {
      calls = bytes = 0;
      double sum = 0;
      clock_t start = clock ();
      for (size_t i = 0; i < n; ++i) sum += run (m, i % ROWS);
      double time = (clock () - start) * 1e9 / CLOCKS_PER_SEC / n;
      if (pass) assert (sum == checksum);
      checksum = sum;
      size_t slot = pass;
      while (slot && time < ns[slot - 1]) {
        ns[slot] = ns[slot - 1];
        --slot;
      }
      ns[slot] = time;
    }
    printf ("%s\t%s\t%zu\t%.3f\t%.3f\t%.3f\t%zu\t%zu\t%.17g\n", argv[1], names[m], n, ns[0], ns[PASSES / 2],
            ns[PASSES - 1], calls / n, bytes / n, checksum);
    if (bits)
      for (size_t i = 0; i < ROWS; ++i) {
        crpx_bipartition_free (a[i]);
        crpx_bipartition_free (b[i]);
      }
  }
  return 0;
}
