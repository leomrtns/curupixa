/* Run one tree-pair comparison per process. Input is two single-line Newick records.
   Parsing, establishing a common root, quartet selection and printing are outside the timers. */
#define _POSIX_C_SOURCE 200809L
#include <curupixa/phylogenetics.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef enum { H, QUARTET, COPHENETIC, PATH } family;
typedef struct {
  const char *name;
  family group;
  bool lengths;
  int variant;
} method;
static const method methods[] = {
  {"h_topology", H, false, -1}, {"h_edge", H, true, -1}, {"h_mean_tip", H, true, CRPX_H_MEAN_TIP_PATH},
  {"quartet_unit", QUARTET, false, CRPX_QUARTET_UNIT},
  {"quartet_internal", QUARTET, true, CRPX_QUARTET_INTERNAL_LENGTH},
  {"quartet_internal_total", QUARTET, true, CRPX_QUARTET_INTERNAL_OVER_TOTAL},
  {"quartet_internal_longest", QUARTET, true, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT},
  {"quartet_total", QUARTET, true, CRPX_QUARTET_TOTAL_LENGTH},
  {"cophenetic_topology", COPHENETIC, false, 0}, {"cophenetic_length", COPHENETIC, true, 0},
  {"path_topology", PATH, false, 0}, {"path_length", PATH, true, 0}
};

typedef struct {
  crpx_tree_comparison *comparison;
  crpx_quartet_weight_index *quartets;
} preparation;
typedef size_t quartet[4];

static double seconds(void)
{
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + t.tv_nsec * 1e-9;
}

static long peak_kib(void)
{
  /* VmHWM measures this executable after exec, including parsing, both indices and scoring scratch. */
  FILE *file = fopen("/proc/self/status", "r");
  char line[256];
  long peak = -1;
  if (file) {
    while (fgets(line, sizeof line, file))
      if (sscanf(line, "VmHWM: %ld kB", &peak) == 1) break;
    fclose(file);
  }
  return peak;
}

static crpx_status load_tree(crpx_tree **tree, crpx_node_id *tips, size_t n, bool rooted)
{
  char *record = NULL;
  size_t cap = 0;
  crpx_status status = CRPX_ERROR_INVALID_ARGUMENT;
  if (getline(&record, &cap, stdin) > 0) status = crpx_tree_new_from_newick(record, tree, NULL);
  free(record);
  if (status || crpx_tree_leaf_count(*tree) != n) return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i < n; i++) tips[i] = CRPX_NODE_NONE;
  for (crpx_node_id id = 0; id < crpx_tree_node_count(*tree); id++) {
    if (crpx_tree_first_child(*tree, id) != CRPX_NODE_NONE) continue;
    const char *name = crpx_tree_get_label(*tree, id);
    size_t i;
    char extra;
    if (!name || sscanf(name, "T%zu%c", &i, &extra) != 1 || i >= n || tips[i] != CRPX_NODE_NONE)
      return CRPX_ERROR_INVALID_ARGUMENT;
    tips[i] = id;
  }
  /* The empirical BioNJ trees have no biological root. For the rooted experiment
     orient each at the midpoint of the same terminal edge. Four-tip controls supply their own root. */
  if (rooted && !crpx_tree_is_rooted(*tree)) {
    crpx_node_id first = crpx_tree_first_child(*tree, crpx_tree_root(*tree));
    crpx_node_id second = crpx_tree_next_sibling(*tree, first), root;
    bool binary = second != CRPX_NODE_NONE && crpx_tree_next_sibling(*tree, second) == CRPX_NODE_NONE;
    return crpx_tree_reroot_edge(*tree, tips[0], 0.5,
                                 binary ? CRPX_TREE_REUSE_BINARY_ROOT : CRPX_TREE_KEEP_OLD_ROOT, &root);
  }
  return rooted ? CRPX_OK : crpx_tree_set_rooted(*tree, false);
}

static crpx_status score(const method *m, const preparation *a, const preparation *b, const quartet *sample,
                         size_t count, double *value, double *bound)
{
  if (m->group == H)
    return crpx_tree_comparison_split_matching_h_distance(a->comparison, b->comparison, m->lengths,
               m->variant < 0 ? CRPX_H_MEAN_TIP_PATH : (crpx_h_subtree_weight)m->variant,
               m->variant >= 0, value, bound);
  if (m->group == PATH)
    return crpx_tree_comparison_path_difference(a->comparison, b->comparison, m->lengths, value);
  if (m->group == COPHENETIC)
    return m->lengths ? crpx_tree_comparison_cophenetic_length(a->comparison, b->comparison, value)
                      : crpx_tree_comparison_cophenetic_topology(a->comparison, b->comparison, value);
  if (!sample) {
    crpx_quartet_weight_distance result;
    crpx_status s = crpx_quartet_compare_resolution_weights(a->quartets, b->quartets, m->variant, &result);
    if (!s) {
      *value = result.squared_distance;
      *bound = result.squared_upper_bound;
    }
    return s;
  }
  /* Apply the same four-coordinate squared distance to a fixed uniform sample.
     Every selected quartet contributes to both sums, including coincident tip pairs. */
  long double sum = 0, upper = 0;
  for (size_t i = 0; i < count; i++) {
    unsigned left, right;
    double x, y;
    crpx_status s = crpx_quartet_get_resolution_weight(a->quartets, sample[i], m->variant, &left, &x);
    if (!s) s = crpx_quartet_get_resolution_weight(b->quartets, sample[i], m->variant, &right, &y);
    if (s) return s;
    sum += left == right ? (x-y)*(x-y) : x*x+y*y;
    upper += x*x+y*y;
  }
  *value = (double)sum;
  *bound = (double)upper;
  return CRPX_OK;
}

/* Partition the actual squared score by whether either weight reached the specified limit. */
typedef struct {
  size_t seen, capped;
  long double capped_score, ordinary_score;
} ratio_audit;

static crpx_status audit_quartet(const preparation pair[2], const size_t tips[4], ratio_audit *audit)
{
  unsigned left, right;
  double a, b;
  crpx_status s = crpx_quartet_get_resolution_weight(pair[0].quartets, tips, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &left, &a);
  if (!s) s = crpx_quartet_get_resolution_weight(pair[1].quartets, tips, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &right, &b);
  if (s) return s;
  long double x = a, y = b, cost = left == right ? (x-y)*(x-y) : x*x+y*y;
  ++audit->seen;
  if (a == CRPX_QUARTET_MAX_PENDANT_RATIO || b == CRPX_QUARTET_MAX_PENDANT_RATIO) { ++audit->capped; audit->capped_score += cost; }
  else audit->ordinary_score += cost;
  return CRPX_OK;
}

static crpx_status audit_ratios(const preparation pair[2], size_t n, const quartet *sample, size_t count)
{
  ratio_audit audit = {0};
  crpx_status s = CRPX_OK;
  if (sample) {
    for (size_t i = 0; !s && i < count; ++i) s = audit_quartet(pair, sample[i], &audit);
  } else {
    for (size_t a = 0; !s && a < n; ++a)
      for (size_t b = a+1; !s && b < n; ++b)
        for (size_t c = b+1; !s && c < n; ++c)
          for (size_t d = c+1; !s && d < n; ++d) {
            size_t tips[] = {a,b,c,d};
            s = audit_quartet(pair, tips, &audit);
          }
  }
  if (!s) printf("%zu\t%zu\t%.17Lg\t%.17Lg\n", audit.seen, audit.capped, audit.capped_score, audit.ordinary_score);
  return s;
}

int main(int argc, char **argv)
{
  if (argc != 7) {
    fprintf(stderr, "Usage: measure tips rooted(0/1) method quartet-list|- sample-count check|time\n");
    return 2;
  }
  size_t n = strtoul(argv[1], NULL, 10), count = strtoul(argv[5], NULL, 10);
  bool rooted = !strcmp(argv[2], "1"), timing = !strcmp(argv[6], "time");
  const method *m = NULL;
  for (size_t i = 0; i < sizeof methods / sizeof methods[0]; i++)
    if (!strcmp(argv[3], methods[i].name)) m = &methods[i];
  if (!m || n < 4 || (m->group == H && rooted)) return 2;
  quartet *sample = NULL;
  if (m->group == QUARTET && strcmp(argv[4], "-")) {
    FILE *file = fopen(argv[4], "r");
    sample = calloc(count, sizeof *sample);
    if (!file || !sample || !count) return 2;
    for (size_t i = 0; i < count; i++)
      if (fscanf(file, "%zu %zu %zu %zu", sample[i], sample[i]+1, sample[i]+2, sample[i]+3) != 4) return 2;
    fclose(file);
  }
  preparation prepared[2] = {0};
  double prep = 0, elapsed = 0, value = NAN, bound = NAN;
  for (int i = 0; i < 2; i++) {
    crpx_tree *tree = NULL;
    crpx_node_id *tips = calloc(n, sizeof *tips);
    if (!tips || load_tree(&tree, tips, n, rooted)) return 2;
    double start = seconds();
    crpx_status s = m->group == QUARTET
      ? crpx_quartet_weight_index_new(tree, tips, n, m->lengths, &prepared[i].quartets)
      : crpx_tree_comparison_new(tree, tips, n, rooted, m->lengths, &prepared[i].comparison);
    prep += seconds() - start;
    crpx_tree_free(tree);
    free(tips);
    if (s) return 2;
  }
  if (!strcmp(argv[6], "audit")) {
    crpx_status s = m->group == QUARTET ? audit_ratios(prepared, n, sample, count) : CRPX_ERROR_INVALID_ARGUMENT;
    for (int i = 0; i < 2; ++i) crpx_quartet_weight_index_free(prepared[i].quartets);
    free(sample);
    return s ? 2 : 0;
  }
  crpx_status status = score(m, prepared, prepared+1, sample, count, &value, &bound);
  size_t calls = 0;
  if (timing && !status) {
    double start = seconds();
    do {
      status = score(m, prepared, prepared+1, sample, count, &value, &bound);
      calls++;
      elapsed = seconds() - start;
    } while (!status && elapsed < 0.003 && calls < 4096);
  }
  if (status || !isfinite(value)) {
    fprintf(stderr, "%s failed on a valid benchmark pair: %s\n", m->name, crpx_status_string(status));
    return 2;
  }
  printf("ok\t%.17g\t%.17g\t%.9g\t%.9g\t%zu\t%ld\n", value, bound, prep,
         calls ? elapsed/calls : NAN, calls, peak_kib());
  for (int i = 0; i < 2; i++) {
    crpx_tree_comparison_free(prepared[i].comparison);
    crpx_quartet_weight_index_free(prepared[i].quartets);
  }
  free(sample);
  return 0;
}
