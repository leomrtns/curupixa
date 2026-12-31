/* SPDX-License-Identifier: MIT */
/* Exercise dSPR distances, compatibility policies and optional taxon traces. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "gene_species_distances.h"
#include "spr_distance.h"
#include "taxon_map.h"
#include "taxon_scores.h"
#include "topology_distance.h"
#include "topology_randomise.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)
static uint64_t
rng (void *state)
{
  uint64_t *x = state;
  *x = *x * UINT64_C (6364136223846793005) + 1;
  return *x;
}
static void
pair (crpx_spr_workspace *w, const char *first, const char *second, size_t spr, size_t rf)
{
  crpx_tree *a, *b;
  OK (crpx_tree_new_from_newick (first, &a, NULL));
  OK (crpx_tree_new_from_newick (second, &b, NULL));
  crpx_spr_result r;
  uint64_t revision = crpx_tree_revision (a);
  OK (crpx_tree_spr_distance (a, b, w, &r));
  assert (r.spr == spr && r.rf == rf);
  assert (revision == crpx_tree_revision (a));
  size_t exact;
  OK (crpx_tree_rf_distance (a, b, false, &exact));
  assert (r.rf == exact);
  crpx_tree_free (a);
  crpx_tree_free (b);
}

static void
check_packed_trace (crpx_spr_workspace *w)
{
  /* The common AB and EF cherries become single active bits. A prune of their collapsed groups must include all four original taxa. */
  const uint64_t left[] = {0x03, 0x30, 0x07}, right[] = {0x03, 0x30, 0x0b};
  const uint64_t *a[] = {left, left + 1, left + 2}, *b[] = {right, right + 1, right + 2};
  crpx_spr_result plain, traced;
  OK (crpx_spr_compare_packed (a, 3, b, 3, 6, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &plain));
  assert (plain.rf == 2 && plain.spr == 1 && plain.reduced_hdist == 2);
  size_t count = 17, before = crpx_spr_workspace_storage_size (w);
  assert (!crpx_spr_workspace_prune_count (w));
  assert (!crpx_spr_workspace_pruned_taxa (w, 0, &count) && !count);
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  assert (crpx_spr_workspace_storage_size (w) == before);
  OK (crpx_spr_compare_packed (a, 3, b, 3, 6, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &traced));
  assert (traced.rf == plain.rf && traced.spr == plain.spr && traced.spr_extra == plain.spr_extra);
  assert (traced.hdist == plain.hdist && traced.reduced_hdist == plain.reduced_hdist);
  assert (crpx_spr_workspace_storage_size (w) > before);
  assert (crpx_spr_workspace_prune_count (w) == 1);
  const size_t *taxa = crpx_spr_workspace_pruned_taxa (w, 0, &count);
  assert (taxa && count == 4);
  unsigned mask = 0;
  for (size_t i = 0; i < count; ++i) { assert (taxa[i] < 6); mask |= 1U << taxa[i]; }
  assert (mask == 0x33);
  assert (!crpx_spr_workspace_pruned_taxa (w, 1, NULL));
  crpx_spr_workspace_set_record_pruned_taxa (w, false);
  assert (crpx_spr_workspace_storage_size (w) == before);
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  OK (crpx_spr_compare_packed (a, 3, b, 3, 6, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &traced));
  assert (crpx_spr_workspace_prune_count (w) == 1);

  const uint64_t *invalid[] = {NULL};
  traced.spr = 123;
  assert (crpx_spr_compare_packed (invalid, 1, b, 3, 6, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &traced) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  assert (traced.spr == 123 && !crpx_spr_workspace_prune_count (w));
  OK (crpx_spr_compare_packed (a, 3, b, 3, 6, w, CRPX_SPR_COMPARE_DSPR, 0, &traced));
  assert (traced.rf == 2 && traced.spr == 1 && !crpx_spr_workspace_prune_count (w));
  OK (crpx_spr_compare_packed (a, 3, b, 3, 6, w, CRPX_SPR_COMPARE_HDIST, SIZE_MAX, &traced));
  assert (traced.rf == 2 && traced.hdist == 2 && !traced.spr && !crpx_spr_workspace_prune_count (w));
  OK (crpx_spr_compare_packed (a, 3, b, 3, 6, w, CRPX_SPR_COMPARE_RF, SIZE_MAX, &traced));
  assert (traced.rf == 2 && !traced.hdist && !traced.spr && !crpx_spr_workspace_prune_count (w));

  /* Ignore high padding bits while retaining taxon indices beyond word zero. */
  const uint64_t left_wide[] = {0, UINT64_C (3) | (UINT64_C (1) << 63)}, right_wide[] = {0, 5};
  const uint64_t *wide_a[] = {left_wide}, *wide_b[] = {right_wide};
  crpx_spr_workspace_clear (w);
  OK (crpx_spr_compare_packed (wide_a, 1, wide_b, 1, 70, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &traced));
  assert (traced.rf == 2 && traced.spr == 1 && crpx_spr_workspace_prune_count (w) == 1);
  taxa = crpx_spr_workspace_pruned_taxa (w, 0, &count);
  assert (count == 2 && taxa[0] == 65 && taxa[1] == 66);
  crpx_spr_workspace_set_record_pruned_taxa (w, false);
}

/* Packed callers may supply mutually incompatible rows. Keep the historical reduction/tie semantics even when a row becomes trivial during
   a common-cherry collapse; it must not reappear in a later pruning trace. */
static void
check_incompatible_packed (crpx_spr_workspace *w)
{
  const uint64_t left[] = {173, 901, 766, 834, 237, 636, 320, 17, 260, 36};
  const uint64_t right[] = {217, 890, 258, 932, 287, 320, 17, 260, 36};
  const uint64_t *a[10], *b[9];
  for (size_t i = 0; i < 10; ++i) a[i] = left + i;
  for (size_t i = 0; i < 9; ++i) b[i] = right + i;
  crpx_spr_result result;
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  OK (crpx_spr_compare_packed (a, 10, b, 9, 10, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &result));
  assert (result.rf == 11 && result.spr == 3 && result.spr_extra == 1 && result.reduced_hdist == 6);
  assert (crpx_spr_workspace_prune_count (w) == 3);
  size_t count;
  const size_t *taxa = crpx_spr_workspace_pruned_taxa (w, 2, &count);
  assert (count == 2 && taxa[0] == 6 && taxa[1] == 1);
  crpx_spr_workspace_set_record_pruned_taxa (w, false);
}

static void
check_tree_trace (crpx_spr_workspace *w)
{
  crpx_tree *a, *b;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &a, NULL));
  const char *variants[] = {"((A,C),(B,D));", "((D,B),(C,A));"};
  unsigned first_mask = 0;
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  for (size_t i = 0; i < 2; ++i) {
    OK (crpx_tree_new_from_newick (variants[i], &b, NULL));
    crpx_spr_result result;
    OK (crpx_tree_spr_distance (a, b, w, &result));
    assert (result.spr == 1 && result.rf == 2 && crpx_spr_workspace_prune_count (w) == 1);
    size_t count;
    const size_t *taxa = crpx_spr_workspace_pruned_taxa (w, 0, &count);
    assert (taxa && count == 2 && taxa[0] < 4 && taxa[1] < 4 && taxa[0] != taxa[1]);
    unsigned mask = (1U << taxa[0]) | (1U << taxa[1]);
    if (i == 0) first_mask = mask;
    else assert (mask == first_mask);
    crpx_tree_free (b);
  }
  OK (crpx_tree_new_from_newick ("(A,B,C,D);", &b, NULL));
  crpx_spr_result result;
  OK (crpx_tree_spr_distance (a, b, w, &result));
  assert (!result.spr && result.rf == 1 && !crpx_spr_workspace_prune_count (w));
  crpx_tree_free (a);
  crpx_tree_free (b);
  crpx_spr_workspace_set_record_pruned_taxa (w, false);
}

static void
check_biomc2_policy (crpx_spr_workspace *w)
{
  /* Two seven-tip binary trees for which sorting after each collapse changes the greedy distance. Keep both public policies and the
     reported taxa. */
  const uint64_t left[] = {3, 24, 28, 60}, right[] = {48, 3, 51, 55};
  const uint64_t *a[] = {left, left + 1, left + 2, left + 3};
  const uint64_t *b[] = {right, right + 1, right + 2, right + 3};
  crpx_spr_result result;
  OK (crpx_spr_compare_packed (a, 4, b, 4, 7, w, CRPX_SPR_COMPARE_DSPR, SIZE_MAX, &result));
  assert (result.rf == 6 && result.spr == 2);
  OK (crpx_spr_compare_packed (a, 4, b, 4, 7, w, CRPX_SPR_COMPARE_DSPR_BIOMC2, SIZE_MAX, &result));
  assert (result.rf == 6 && result.spr == 1 && !crpx_spr_workspace_prune_count (w));
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  OK (crpx_spr_compare_packed (a, 4, b, 4, 7, w, CRPX_SPR_COMPARE_DSPR_BIOMC2, SIZE_MAX, &result));
  assert (result.rf == 6 && result.spr == 1 && crpx_spr_workspace_prune_count (w) == 1);
  size_t count;
  const size_t *taxa = crpx_spr_workspace_pruned_taxa (w, 0, &count);
  assert (taxa && count == 2 && taxa[0] == 2 && taxa[1] == 3);
  OK (crpx_spr_compare_packed (a, 4, b, 4, 7, w, CRPX_SPR_COMPARE_DSPR, 1, &result));
  assert (result.spr == 2 && crpx_spr_workspace_prune_count (w) == 1);
  taxa = crpx_spr_workspace_pruned_taxa (w, 0, &count);
  assert (taxa && count == 3 && taxa[0] == 0 && taxa[1] == 1 && taxa[2] == 3);
  crpx_spr_workspace_set_record_pruned_taxa (w, false);
}

static void
test_copies (void)
{
  crpx_tree *gene, *species;
  OK (crpx_tree_new_from_newick ("((A1:1,B:2):1,(A2:1,(C:1,D:1):1):1);", &gene, NULL));
  OK (crpx_tree_new_from_newick ("((A:2,B:1):2,C:2,D:2,E:5);", &species, NULL));
  crpx_node_id map[16];
  size_t at = 0;
  for (crpx_node_id i = 0; i < crpx_tree_node_count (gene); ++i)
    if (crpx_tree_first_child (gene, i) == CRPX_NODE_NONE)
      for (crpx_node_id j = 0; j < crpx_tree_node_count (species); ++j)
        if (crpx_tree_first_child (species, j) == CRPX_NODE_NONE &&
            crpx_tree_get_label (gene, i)[0] == crpx_tree_get_label (species, j)[0]) {
          map[i] = j;
          ++at;
        }
  assert (at == 5);
  crpx_gene_species_comparison *pair;
  OK (crpx_gene_species_comparison_new (gene, species, map, false, true, &pair));
  double scores[5], total, expected;
  OK (crpx_tree_comparison_path_difference (pair->gene, pair->species, true, &expected));
  OK (crpx_tree_comparison_path_removal_scores (pair->gene, pair->species, true, scores, 5, &total));
  assert (total == expected && total > 0);
  crpx_gene_species_comparison_free (pair);
  crpx_splitset *a, *b;
  OK (crpx_gene_species_splitsets_new (gene, species, map, &a, &b));
  crpx_spr_workspace *w;
  OK (crpx_spr_workspace_new (&w));
  OK (crpx_splitset_spr_pruning_scores (a, b, w, scores, 5));
  double observed[5] = {0};
  for (size_t d = 0; d < 2; ++d) {
    crpx_spr_result r;
    OK (crpx_splitset_spr_distance (d ? b : a, d ? a : b, w, &r));
    for (size_t i = 0; i < crpx_spr_workspace_prune_count (w); ++i) {
      size_t count;
      const size_t *row = crpx_spr_workspace_pruned_taxa (w, i, &count);
      for (size_t j = 0; j < count; ++j) observed[row[j]] += 0.5;
    }
  }
  for (size_t i = 0; i < 5; ++i) assert (scores[i] == observed[i]);
  crpx_spr_workspace_free (w);
  crpx_splitset_free (a);
  crpx_splitset_free (b);
  crpx_tree_free (gene);
  crpx_tree_free (species);
}

static void
check_spr_batch (crpx_spr_workspace *w)
{
  crpx_tree *a, *b, *star, *wrong, *duplicate;
  OK (crpx_tree_new_from_newick ("(((A,B),C),(D,(E,F)));", &a, NULL));
  OK (crpx_tree_new_from_newick ("[&U] ((F,A),(B,D),(C,E));", &b, NULL));
  OK (crpx_tree_new_from_newick ("(A,B,C,D,E,F);", &star, NULL));
  OK (crpx_tree_new_from_newick ("(A,B,C,D,E,G);", &wrong, NULL));
  OK (crpx_tree_new_from_newick ("(A,B,C,D,E,E);", &duplicate, NULL));
  const crpx_tree *queries[] = {a, wrong, duplicate, NULL, star, b, b};
  crpx_spr_workspace *workers[] = {w, NULL};
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  crpx_execution_options plan = {.threads = 2, .block_size = 1};
  crpx_spr_result results[7], expected;
  crpx_status statuses[7] = {CRPX_ERROR_UNSUPPORTED};
  OK (crpx_tree_spr_distance_batch (NULL, NULL, 0, NULL, 0, NULL, NULL, NULL));
  if (crpx_batch_workers (7, &plan) > 1) {
    assert (crpx_tree_spr_distance_batch (a, queries, 7, workers, 2, results, &plan, statuses)
            == CRPX_ERROR_INVALID_ARGUMENT);
    workers[1] = w;
    assert (crpx_tree_spr_distance_batch (a, queries, 7, workers, 2, results, &plan, statuses)
            == CRPX_ERROR_INVALID_ARGUMENT);
  }
  OK (crpx_spr_workspace_new (&workers[1]));
  assert (crpx_tree_spr_distance_batch (duplicate, queries, 7, workers, 2, results, &plan, statuses)
          == CRPX_ERROR_INVALID_ARGUMENT);
  assert (statuses[0] == CRPX_ERROR_UNSUPPORTED);
  OK (crpx_tree_spr_distance (a, b, w, &expected));
  assert (crpx_spr_workspace_prune_count (w));
  for (size_t i = 0; i < 7; ++i) results[i].rf = 123;
  assert (crpx_tree_spr_distance_batch (a, queries, 7, workers, 2, results, &plan, statuses)
          == CRPX_ERROR_INVALID_ARGUMENT);
  assert (!crpx_spr_workspace_prune_count (w));
  for (size_t i = 0; i < 7; ++i) {
    assert (statuses[i] == crpx_tree_spr_distance (a, queries[i], w, &expected));
    if (statuses[i] != CRPX_OK) { assert (results[i].rf == 123); continue; }
    assert (results[i].rf == expected.rf && results[i].spr == expected.spr && results[i].spr_extra == expected.spr_extra);
    assert (results[i].hdist == expected.hdist && results[i].reduced_hdist == expected.reduced_hdist);
  }
  assert (crpx_spr_workspace_prune_count (w));
  OK (crpx_tree_spr_distance_batch (a, queries + 4, 3, workers, 1, results, NULL, NULL));
  assert (results[0].spr == 0 && results[1].spr == expected.spr && !crpx_spr_workspace_prune_count (w));
  crpx_spr_workspace_set_record_pruned_taxa (w, false);
  crpx_spr_workspace_free (workers[1]);
  crpx_tree_free (a);
  crpx_tree_free (b);
  crpx_tree_free (star);
  crpx_tree_free (wrong);
  crpx_tree_free (duplicate);
}

int
main (void)
{
  test_copies ();
  crpx_spr_workspace *w;
  OK (crpx_spr_workspace_new (&w));
  size_t empty = crpx_spr_workspace_storage_size (w);
  pair (w, "((A,B),(C,D));", "((A,B),(C,D));", 0, 0);
  pair (w, "((A,B),(C,D));", "((A,C),(B,D));", 1, 2);
  pair (w, "((A,B),(C,D));", "(A,B,C,D);", 0, 1); /* unresolved compatibility */
  pair (w, "(((A,B),C),(D,(E,F)));", "(((A,C),B),(D,(E,F)));", 1, 2);
  check_packed_trace (w);
  check_incompatible_packed (w);
  check_tree_trace (w);
  check_spr_batch (w);
  check_biomc2_policy (w);
  uint64_t state = 19;
  for (size_t size = 4; size <= 130; size = size < 10 ? size + 1 : 130) {
    crpx_tree *a, *b;
    OK (crpx_tree_new_random_binary (size, NULL, rng, &state, &a));
    OK (crpx_tree_clone (a, &b));
    crpx_spr_result result;
    OK (crpx_tree_spr_distance (a, a, w, &result));
    assert (!result.rf && !result.spr);
    for (size_t iteration = 0; iteration < 8; ++iteration) {
      crpx_status move = crpx_tree_random_spr (b, .5, rng, &state);
      assert (move == CRPX_OK || move == CRPX_ERROR_NOT_FOUND);
      OK (crpx_tree_spr_distance (a, b, w, &result));
      crpx_spr_workspace_set_record_pruned_taxa (w, true);
      crpx_spr_result traced;
      OK (crpx_tree_spr_distance (a, b, w, &traced));
      assert (result.spr == traced.spr && result.rf == traced.rf && result.spr_extra == traced.spr_extra);
      assert (result.hdist == traced.hdist && result.reduced_hdist == traced.reduced_hdist);
      assert (crpx_spr_workspace_prune_count (w) == traced.spr);
      bool seen[130] = {false};
      for (size_t round = 0; round < traced.spr; ++round) {
        size_t count;
        const size_t *taxa = crpx_spr_workspace_pruned_taxa (w, round, &count);
        assert (taxa && count);
        for (size_t j = 0; j < count; ++j) { assert (taxa[j] < size && !seen[taxa[j]]); seen[taxa[j]] = true; }
      }
      crpx_spr_workspace_set_record_pruned_taxa (w, false);
      size_t rf;
      OK (crpx_tree_rf_distance (a, b, false, &rf));
      assert (result.rf == rf && result.spr <= size - 3);
      /* Both binary trees have equal split counts: positive/zero dummy policies coincide, providing an independent h-distance
         implementation. */
      size_t nodes = crpx_tree_node_count (a);
      crpx_node_id *map = malloc (nodes * sizeof (*map));
      assert (map);
      OK (crpx_gene_species_map_labels (a, b, 0, 0, map, nodes));
      uint64_t hdist;
      OK (crpx_gene_species_split_distances (a, b, map, &rf, &hdist));
      assert (result.rf == rf && result.hdist == hdist);
      free (map);
    }
    crpx_tree_free (a);
    crpx_tree_free (b);
    if (size == 130) break;
  }
  crpx_tree *gene, *species;
  OK (crpx_tree_new_from_newick ("(((A|1,A|2),B|1),(C|1,D|1));", &gene, NULL));
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &species, NULL));
  crpx_node_id map[9];
  OK (crpx_gene_species_map_labels (gene, species, '|', 0, map, 9));
  crpx_spr_result r;
  OK (crpx_gene_species_spr_distance (gene, species, map, w, &r));
  assert (!r.rf && !r.spr);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &gene, NULL));
  OK (crpx_tree_new_from_newick ("((A,C),(B,D));", &species, NULL));
  OK (crpx_tree_spr_distance (gene, species, w, &r));
  assert (r.hdist == 2 && r.reduced_hdist == 2); /* legacy skipped the one-pair assignment */
  crpx_tree_free (species);
  OK (crpx_tree_new_from_newick ("((A,C),(B,E));", &species, NULL));
  crpx_spr_result before = r;
  assert (crpx_tree_spr_distance (gene, species, w, &r) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (!memcmp (&r, &before, sizeof (r)));
  crpx_tree_free (gene);
  crpx_tree_free (species);
  /* Common cherries (E,F) and (C,G) are still two tips each in the original assignment. */
  OK (crpx_tree_new_from_newick ("(D,(A,B),((F,E),(G,C)));", &gene, NULL));
  OK (crpx_tree_new_from_newick ("(B,((C,G),D),(A,(F,E)));", &species, NULL));
  OK (crpx_tree_spr_distance (gene, species, w, &r));
  assert (r.hdist == 5 && r.reduced_hdist == 3);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  assert (crpx_spr_workspace_storage_size (w) > empty);
  crpx_spr_workspace_clear (w);
  assert (crpx_spr_workspace_storage_size (w) == empty);
  crpx_spr_workspace_free (w);
  puts ("dSPR split pruning, optional original-taxon traces, mapped copies and reusable workspace: passed");
  return 0;
}
