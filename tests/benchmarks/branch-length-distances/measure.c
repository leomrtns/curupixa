/* Run one tree-pair comparison per process. Input is two single-line Newick records.
   Parsing, establishing a common root, quartet selection and printing are outside the timers. */
#define _POSIX_C_SOURCE 200809L
#include <curupixa/phylogenetics.h>
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef enum { H, QUARTET, COPHENETIC, PATH, SPLIT } family;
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
  {"quartet_internal_shortest", QUARTET, true, CRPX_QUARTET_INTERNAL_OVER_SHORTEST_PENDANT},
  {"quartet_internal_mean", QUARTET, true, CRPX_QUARTET_INTERNAL_OVER_MEAN_PENDANT},
  {"quartet_fraction_longest", QUARTET, true, CRPX_QUARTET_INTERNAL_FRACTION_LONGEST_PENDANT},
  {"quartet_fraction_shortest", QUARTET, true, CRPX_QUARTET_INTERNAL_FRACTION_SHORTEST_PENDANT},
  {"quartet_fraction_mean", QUARTET, true, CRPX_QUARTET_INTERNAL_FRACTION_MEAN_PENDANT},
  {"h_subtree_total", H, true, CRPX_H_SUBTREE_TOTAL_LENGTH},
  {"h_subtree_per_tip", H, true, CRPX_H_SUBTREE_LENGTH_PER_TIP},
  {"h_shortest_tip", H, true, CRPX_H_SHORTEST_TIP_PATH},
  {"h_longest_tip", H, true, CRPX_H_LONGEST_TIP_PATH},
  {"h_shortest_adjacent", H, true, CRPX_H_SHORTEST_ADJACENT_BRANCH},
  {"h_longest_adjacent", H, true, CRPX_H_LONGEST_ADJACENT_BRANCH},
  {"weighted_split_l1", SPLIT, true, 0}, {"branch_score_l2", SPLIT, true, 1},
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
  if (m->group == SPLIT) {
    crpx_tree_distance_result result;
    crpx_status status = crpx_tree_comparison_compute_split_distances(a->comparison, b->comparison, &result);
    if (!status) { *value = m->variant ? result.branch_score : result.weighted_rf;
                  *bound = m->variant ? result.branch_scale : result.length_scale; }
    return status;
  }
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
    long double u = x, v = y;
    sum += left == right ? (u-v)*(u-v) : u*u+v*v;
    upper += u*u+v*v;
  }
  if (sum > DBL_MAX || upper > DBL_MAX) return CRPX_ERROR_OVERFLOW;
  *value = (double)sum;
  *bound = (double)upper;
  return CRPX_OK;
}

static void diagnostics(void *data, crpx_diagnostic_level level, const char *file, int line,
                        const char *function, const char *message)
{
  (void)data; (void)level; (void)file; (void)line;
  fprintf(stderr, "%s: %s\n", function, message);
}

int main(int argc, char **argv)
{
  crpx_diagnostic_set_handler(diagnostics, NULL);
  if (argc != 7 && argc != 8) {
    fprintf(stderr, "Usage: measure tips rooted(0/1) method quartet-list|- sample-count check|time [scale: original|nodal|average|resized|total|bounded]\n");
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
    if (argc == 8) {
      const char *scales[] = {"original", "nodal", "average", "resized", "total", "bounded"};
      unsigned scale = 0;
      while (scale < 6 && strcmp(argv[7], scales[scale])) ++scale;
      crpx_tree *copy = NULL;
      crpx_status transformed = scale == 6 ? CRPX_ERROR_INVALID_ARGUMENT :
        crpx_tree_lengths_transform(tree, scale, 0, CRPX_LENGTHS_UNIT_IF_MISSING, &copy, NULL);
      if (transformed) { fprintf(stderr, "Length transform failed: %s\n", crpx_status_string(transformed)); return 2; }
      crpx_tree_free(tree); tree = copy;
    }
    double start = seconds();
    crpx_status s = m->group == QUARTET
      ? crpx_quartet_weight_index_new(tree, tips, n, m->lengths, &prepared[i].quartets)
      : crpx_tree_comparison_new(tree, tips, n, rooted, m->lengths, &prepared[i].comparison);
    prep += seconds() - start;
    crpx_tree_free(tree);
    free(tips);
    if (s) { fprintf(stderr, "Preparation failed: %s\n", crpx_status_string(s)); return 2; }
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
