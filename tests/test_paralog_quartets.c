/* SPDX-License-Identifier: MIT */
#include "paralog_quartets.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static crpx_node_id
leaf (const crpx_tree *tree, const char *name)
{
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    const char *label = crpx_tree_get_label (tree, (crpx_node_id)i);
    if (label && !strcmp (label, name)) return (crpx_node_id)i;
  }
  return CRPX_NODE_NONE;
}

static void
check_family (const char *newick, bool two_loci, bool pectinate)
{
  crpx_tree *gene, *species, *other, *star;
  OK (crpx_tree_new_from_newick (newick, &gene, NULL));
  OK (crpx_tree_set_rooted (gene, true));
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &species, NULL));
  OK (crpx_tree_new_from_newick ("((A,C),(B,D));", &other, NULL));
  OK (crpx_tree_new_from_newick ("(A,B,C,D);", &star, NULL));
  size_t nodes = crpx_tree_node_count (gene);
  size_t *map = calloc (nodes, sizeof (*map));
  uint8_t *tags = calloc (nodes, sizeof (*tags));
  assert (map && tags);
  for (size_t i = 0; i < nodes; i++)
    if (crpx_tree_first_child (gene, (crpx_node_id)i) == CRPX_NODE_NONE)
      map[i] = (size_t)(crpx_tree_get_label (gene, (crpx_node_id)i)[0] - 'A');
  crpx_node_id duplicate = two_loci ? crpx_tree_root (gene) : crpx_tree_parent (gene, leaf (gene, "A1"));
  tags[duplicate] = 1;
  crpx_paralog_quartets *quartets;
  OK (crpx_paralog_quartets_new (gene, map, 4, tags, &quartets));
  assert (quartets->count == (two_loci ? 2 : 1));
  if (pectinate) {
    crpx_node_id abc = crpx_tree_parent (gene, leaf (gene, "C"));
    assert (quartets->classes[0].anchor == abc && abc != crpx_tree_root (gene));
  }
  crpx_node_id tips[4];
  const char *names[] = {"A", "B", "C", "D"};
  crpx_quartet_index *index;
  for (size_t i = 0; i < 4; i++) tips[i] = leaf (species, names[i]);
  OK (crpx_quartet_index_new (species, tips, 4, &index));
  crpx_paralog_quartet_score score;
  OK (crpx_paralog_quartets_score (quartets, index, &score));
  assert (score.agreement == quartets->count && score.total == quartets->count);
  crpx_quartet_index_free (index);
  for (size_t i = 0; i < 4; i++) tips[i] = leaf (other, names[i]);
  OK (crpx_quartet_index_new (other, tips, 4, &index));
  OK (crpx_paralog_quartets_score (quartets, index, &score));
  assert (score.conflict == quartets->count && !score.agreement);
  crpx_quartet_index_free (index);
  for (size_t i = 0; i < 4; i++) tips[i] = leaf (star, names[i]);
  OK (crpx_quartet_index_new (star, tips, 4, &index));
  OK (crpx_paralog_quartets_score (quartets, index, &score));
  assert (score.unresolved_species == quartets->count);
  crpx_quartet_index_free (index);
  crpx_paralog_quartets_free (quartets);
  tags[duplicate] = 0;
  assert (crpx_paralog_quartets_new (gene, map, 4, tags, &quartets) == CRPX_ERROR_INVALID_ARGUMENT && !quartets);
  free (map);
  free (tags);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  crpx_tree_free (other);
  crpx_tree_free (star);
}

#include "species_projection.h"
#include <math.h>
static void
projection (void)
{
  size_t map[] = {0, 1, 2, 3, 4, 4};
  crpx_bipartition_t bits;
  OK (crpx_bipartition_new (6, &bits));
  OK (crpx_bipartition_set (bits, 0, true));
  OK (crpx_bipartition_set (bits, 1, true));
  OK (crpx_bipartition_set (bits, 4, true));
  crpx_species_projection *s;
  OK (crpx_species_projection_new_from_gene_split (bits, map, 6, &s));
  /* A B E1 | C D E2 implies AB | CDE and ABE | CD. F may join either side. */
  assert (s->count == 2 && crpx_bipartition_count (s->present) == 5);
  const crpx_species_projection *families[] = {s};
  for (size_t i = 0; i < 2; ++i) {
    crpx_bipartition_t candidate;
    OK (crpx_bipartition_clone (s->rows[i].side, &candidate));
    uint64_t mask = crpx_bipartition_words (candidate, NULL)[0];
    assert (mask == 3 || mask == 12);
    for (size_t f = 0; f < 2; ++f) {
      OK (crpx_bipartition_set (candidate, 5, f));
      double support;
      OK (crpx_species_projection_sum_family_support (candidate, families, NULL, 1, &support));
      assert (support == 1);
      OK (crpx_bipartition_complement (candidate, candidate));
      assert (crpx_bipartition_same_split_masked (candidate, s->rows[i].side, s->present));
      OK (crpx_bipartition_complement (candidate, candidate));
    }
    crpx_bipartition_free (candidate);
  }
  assert (!crpx_bipartition_equal (s->rows[0].side, s->rows[1].side));
  crpx_species_projection_free (s);
  crpx_bipartition_free (bits);
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("[&U](((A,B),E1),E2,(C,D));", &t, NULL));
  crpx_node_id tips[] = {leaf (t, "A"), leaf (t, "B"), leaf (t, "C"), leaf (t, "D"), leaf (t, "E1"), leaf (t, "E2")};
  crpx_splitset *set;
  OK (crpx_splitset_new_from_tree (t, tips, 6, &set));
  OK (crpx_species_projection_new_from_gene_splitset (set, map, 6, &s));
  assert (s->count == 2 && s->rows[0].multiplicity == 2 && s->rows[1].multiplicity == 2);
  crpx_species_projection_free (s);
  map[4] = map[5] = SIZE_MAX;
  OK (crpx_species_projection_new_from_gene_splitset (set, map, 6, &s));
  assert (s->count == 1 && s->rows[0].multiplicity == 3);
  crpx_species_projection_free (s);
  crpx_splitset_free (set);
  crpx_tree_free (t);
  /* The lowest observed species may be in a later word. Missing bits cannot break a tie. */
  crpx_bipartition_t observed, row;
  OK (crpx_bipartition_new (131, &observed));
  OK (crpx_bipartition_new (131, &row));
  OK (crpx_bipartition_set (row, 0, true));
  for (size_t i = 0; i < 4; ++i) {
    OK (crpx_bipartition_set (observed, 65 + 21 * i, true));
    if (i < 2) OK (crpx_bipartition_set (row, 65 + 21 * i, true));
  }
  OK (crpx_bipartition_canonicalise_masked (row, observed));
  assert (crpx_bipartition_count (row) == 2 && crpx_bipartition_words (row, NULL)[2] == 1);
  crpx_bipartition_free (row);
  crpx_bipartition_free (observed);
  crpx_family_distances *f;
  OK (crpx_family_distances_new (3, &f));
  crpx_distance_matrix_t g, h, m;
  OK (crpx_distance_matrix_new (4, &g));
  OK (crpx_distance_matrix_new (2, &h));
  OK (crpx_distance_matrix_new (3, &m));
  size_t copies[] = {0, 0, 1, 1};
  for (size_t i = 2; i < 4; i++)
    for (size_t j = 0; j < 2; j++) OK (crpx_distance_matrix_set (g, i, j, 2 * (2 * (i - 2) + j + 1)));
  OK (crpx_distance_matrix_set (h, 0, 1, 10));
  bool paralogs;
  OK (crpx_family_distances_add (f, g, copies, 1, &paralogs));
  assert (paralogs);
  OK (crpx_family_distances_add (f, h, map, 1, &paralogs));
  assert (!paralogs);
  double expected[] = {7.5, 5, 6, 2, 6, 2};
  for (int i = 0; i < 6; i++) {
    size_t coverage[3];
    double v;
    OK (crpx_family_distances_export (f, i / 2, i % 2, m, coverage));
    assert (coverage[0] == 2 && coverage[1] == 0);
    OK (crpx_distance_matrix_get (m, 0, 1, &v));
    assert (v == expected[i]);
    OK (crpx_distance_matrix_get (m, 2, 1, &v));
    assert (isnan (v));
  }
  crpx_family_distances_free (f);
  /* The single-copy history must survive the first allocation of copy-specific statistics. */
  OK (crpx_family_distances_new (3, &f));
  OK (crpx_family_distances_add (f, h, map, 3, NULL));
  OK (crpx_family_distances_add (f, g, copies, 1, NULL));
  OK (crpx_family_distances_add (f, g, copies, 0, NULL));
  OK (crpx_family_distances_export (f, CRPX_FAMILY_MINIMUM, CRPX_ACROSS_MEAN, m, NULL));
  double value;
  OK (crpx_distance_matrix_get (m, 1, 0, &value));
  assert (value == 8);
  OK (crpx_family_distances_export (f, CRPX_FAMILY_POOLED, CRPX_ACROSS_MEAN, m, NULL));
  OK (crpx_distance_matrix_get (m, 1, 0, &value));
  assert (fabs (value - 50.0 / 7) < 1e-12);
  crpx_family_distances_free (f);
  crpx_distance_matrix_free (m);
  crpx_distance_matrix_free (g);
  crpx_distance_matrix_free (h);
}

int
main (void)
{
  projection ();
  check_family ("(((A1,A2),B),(C,D));", false, false);
  check_family ("((((A1,A2),B),C),D);", false, true);
  check_family ("(((A1,B1),(C1,D1)),((A2,B2),(C2,D2)));", true, false);
  puts ("paralog quartet tests passed");
  return 0;
}
