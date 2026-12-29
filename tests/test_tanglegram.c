/* SPDX-License-Identifier: MIT */
#include "tanglegram.h"
#include <math.h>
#include <assert.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static crpx_node_id
tip (const crpx_tree *tree, const char *label)
{
  for (size_t node = 0; node < crpx_tree_node_count (tree); node++) {
    const char *name = crpx_tree_get_label (tree, (crpx_node_id)node);
    if (name && !strcmp (name, label)) return (crpx_node_id)node;
  }
  assert (0);
  return CRPX_NODE_NONE;
}

static uint64_t
count_crossings (const crpx_tanglegram_result *result, const crpx_tanglegram_link *links, size_t count)
{
  size_t first[64], second[64];
  uint64_t crossings = 0;
  for (size_t i = 0; i < result->first_leaves; i++) first[result->first_order[i]] = i;
  for (size_t i = 0; i < result->second_leaves; i++) second[result->second_order[i]] = i;
  for (size_t i = 0; i < count; i++)
    for (size_t j = 0; j < i; j++) {
      if (links[i].first == links[j].first || links[i].second == links[j].second) continue;
      crossings +=
          (first[links[i].first] < first[links[j].first]) != (second[links[i].second] < second[links[j].second]);
    }
  return crossings;
}

/* Verify legal permutations by checking every descendant set directly. In an
   unrooted embedding the block may wrap around the boundary of the order. */
static bool
legal (const crpx_tree *tree, const crpx_node_id *order)
{
  bool seen[64] = {0};
  for (size_t i = 0; i < 5; ++i) {
    assert (order[i] < crpx_tree_node_count (tree) && !seen[order[i]]);
    assert (crpx_tree_first_child (tree, order[i]) == CRPX_NODE_NONE);
    seen[order[i]] = true;
  }
  for (crpx_node_id node = 0; node < crpx_tree_node_count (tree); ++node) {
    unsigned runs = 0;
    bool start = false, last = false;
    for (size_t i = 0; i < 5; ++i) {
      crpx_node_id v = order[i];
      while (v != CRPX_NODE_NONE && v != node) v = crpx_tree_parent (tree, v);
      bool here = v == node;
      if (!i) start = here;
      if (here && !last) ++runs;
      last = here;
    }
    if (runs > 1 && crpx_tree_is_rooted (tree)) return false;
    if (runs > 1u + (unsigned)(start && last)) return false;
  }
  return true;
}

static size_t
orders (const crpx_tree *tree, crpx_node_id legal_orders[120][5])
{
  const char *labels[] = {"A", "B", "C", "D", "E"};
  size_t n = 0;
  for (unsigned x = 0; x < 3125; ++x) {
    unsigned code = x, mask = 0;
    for (size_t i = 0; i < 5; ++i, code /= 5) {
      mask |= 1u << (code % 5);
      legal_orders[n][i] = tip (tree, labels[code % 5]);
    }
    if (mask == 31 && legal (tree, legal_orders[n])) ++n;
  }
  return n;
}

static crpx_status
constant_weight (crpx_tanglegram_link a, crpx_tanglegram_link b, void *data, double *weight)
{
  assert (a.first != b.first && a.second != b.second);
  *weight = *(double *)data;
  return CRPX_OK;
}

static void
oracle (void)
{
  const char *forms[] = {"((A,B),(C,(D,E)));", "((A,B,C),((D),E));", "[&U]((A,B),C,(D,E));", "[&U]((D,E),((A,B),C));"};
  for (size_t i = 0; i < 4; ++i)
    for (size_t j = 0; j < 4; ++j) {
      crpx_tree *a, *b;
      OK (crpx_tree_new_from_newick (forms[i], &a, NULL));
      OK (crpx_tree_new_from_newick (forms[j], &b, NULL));
      crpx_node_id left[121][5], right[121][5];
      size_t m = orders (a, left), n = orders (b, right);
      assert (m && n);
      crpx_tanglegram_tree *x, *y;
      OK (crpx_tanglegram_tree_new (a, &x));
      OK (crpx_tanglegram_tree_new (b, &y));
      for (unsigned trial = 0; trial < 5; ++trial) {
        crpx_tanglegram_link links[8];
        for (size_t k = 0; k < 5; ++k) links[k] = (crpx_tanglegram_link){left[0][k], right[0][(2 * k + trial) % 5]};
        links[5] = links[trial];
        links[6] = (crpx_tanglegram_link){links[0].first, links[4].second};
        links[7] = (crpx_tanglegram_link){links[4].first, links[1].second};
        size_t count = trial ? 8 : 5;
        uint64_t min = UINT64_MAX, deleted[64];
        memset (deleted, 255, sizeof (deleted));
        crpx_tanglegram_workspace *w;
        OK (crpx_tanglegram_workspace_new_prepared (x, y, links, count, &w));
        crpx_tanglegram_result r;
        OK (crpx_tanglegram_score (w, &r));
        assert (r.evaluations == 1 && r.crossings == count_crossings (&r, links, count));
        crpx_node_id original[5];
        memcpy (original, r.second_order, sizeof (original));
        uint64_t one = UINT64_MAX;
        for (size_t l = 0; l < m; ++l)
          for (size_t h = 0; h < n; ++h) {
            crpx_tanglegram_result z = {
                .first_leaves = 5, .second_leaves = 5, .first_order = left[l], .second_order = right[h]};
            uint64_t c = count_crossings (&z, links, count);
            if (c < min) min = c;
            if (!memcmp (original, right[h], sizeof (original)) && c < one) one = c;
            if (trial == 1)
              for (size_t k = 0; k < 5; ++k) {
                crpx_node_id v = left[0][k];
                crpx_tanglegram_link reduced[8];
                size_t kept = 0;
                for (size_t e = 0; e < count; ++e)
                  if (links[e].first != v) reduced[kept++] = links[e];
                uint64_t smaller = count_crossings (&z, reduced, kept);
                if (smaller < deleted[v]) deleted[v] = smaller;
              }
          }
        for (unsigned method = 1; method <= 4; ++method) {
          crpx_tanglegram_options opt = {.method = (crpx_tanglegram_method)method, .starts = 4, .seed = 17};
          OK (crpx_tanglegram_search (w, &opt, &r));
          assert (r.crossings >= min && r.crossings == count_crossings (&r, links, count));
          assert (legal (a, r.first_order) && legal (b, r.second_order));
          if (method == CRPX_TANGLEGRAM_ORDER_FIRST && crpx_tree_is_rooted (a)) assert (r.exact && r.crossings == one);
        }
        OK (crpx_tanglegram_search (w, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &r));
        assert (r.exact && r.crossings == min && min == count_crossings (&r, links, count));
        assert (legal (a, r.first_order) && legal (b, r.second_order));
        uint64_t pairs = 0, eligible;
        for (size_t k = 0; k < count; ++k)
          for (size_t h = 0; h < k; ++h)
            pairs += links[k].first != links[h].first && links[k].second != links[h].second;
        double fraction, weight = 2, crossed, total;
        OK (crpx_tanglegram_crossing_fraction (w, &fraction, &eligible));
        assert (eligible == pairs && fraction == (double)min / pairs);
        OK (crpx_tanglegram_weighted_crossings (w, constant_weight, &weight, &crossed, &total));
        assert (crossed == 2 * min && total == 2 * pairs);
        for (size_t side = 0; side < 2; ++side) {
          crpx_tanglegram_tip scores[5];
          OK (crpx_tanglegram_tip_scores (w, (crpx_tanglegram_side)side, scores, 5));
          uint64_t sum = 0, all = 0;
          for (size_t k = 0; k < 5; ++k) {
            sum += scores[k].crossings;
            all += scores[k].comparable_pairs;
            assert (scores[k].tip == (side ? r.second_order : r.first_order)[k]);
            size_t rank = 1;
            for (size_t h = 0; h < 5; ++h) rank += scores[h].crossings > scores[k].crossings;
            assert (rank == scores[k].rank);
          }
          assert (sum == 2 * min && all == 2 * pairs);
        }
        if (trial == 1) {
          crpx_tanglegram_removal scores[5];
          OK (crpx_tanglegram_removal_scores (w, CRPX_TANGLEGRAM_FIRST, scores, 5));
          for (size_t k = 0; k < 5; ++k) {
            assert (scores[k].exact && scores[k].crossings == deleted[r.first_order[k]]);
            assert (scores[k].improvement == min - scores[k].crossings);
          }
          size_t used;
          OK (crpx_tanglegram_prune (w, CRPX_TANGLEGRAM_SECOND, 5, scores, &used));
          assert (!min || (used && scores[used - 1].crossings == 0));
          assert (count_crossings (&r, links, count) == min);
          OK (crpx_tanglegram_search (w, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &r));
          assert (r.crossings == min);
        }
        size_t retained;
        bool keep[5], exact;
        for (unsigned side = 0; side < 2; ++side) {
          OK (crpx_tanglegram_noncrossing_subset (w, (crpx_tanglegram_side)side, 1, keep, 5, &retained, &exact));
          const crpx_node_id *order = side ? r.second_order : r.first_order;
          size_t fixed = retained, brute = 0;
          unsigned witness = 0;
          for (size_t k = 0; k < 5; ++k)
            if (keep[k]) witness |= 1u << k;
          for (unsigned mask = 0; mask < 32; ++mask) {
            crpx_tanglegram_link reduced[8];
            size_t used = 0, total_kept = 0;
            for (size_t k = 0; k < 5; ++k)
              if (mask & (1u << k)) {
                ++total_kept;
                for (size_t h = 0; h < count; ++h)
                  if ((side ? links[h].second : links[h].first) == order[k]) reduced[used++] = links[h];
              }
            uint64_t c = count_crossings (&r, reduced, used);
            if (!c && total_kept > brute) brute = total_kept;
            if (mask == witness) assert (total_kept == retained && c == 0);
          }
          assert (brute == fixed);
          OK (crpx_tanglegram_noncrossing_subset (w, (crpx_tanglegram_side)side, 0, keep, 5, &retained, &exact));
          assert (exact && retained >= fixed && (retained == 5) == !min);
        }
        crpx_tanglegram_workspace_free (w);
      }
      crpx_tanglegram_tree_free (x);
      crpx_tanglegram_tree_free (y);
      crpx_tree_free (a);
      crpx_tree_free (b);
    }
}

static void
distribution (void)
{
  crpx_tree *a, *b;
  crpx_tree_space *space;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &a, NULL));
  OK (crpx_tree_new_from_newick ("((C,A),(D,B));", &b, NULL));
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add (space, a, 2));
  OK (crpx_tree_space_add (space, b, 1));
  crpx_tanglegram_options opt = {.method = CRPX_TANGLEGRAM_CERTIFY};
  crpx_tanglegram_rogue scores[4];
  bool exact;
  OK (crpx_tree_space_tanglegram_rogues (space, a, &opt, true, scores, 4, &exact));
  assert (exact);
  double total = 0, removed = 0, gain = 0;
  for (size_t i = 0; i < 4; ++i) {
    assert (!i || scores[i].tip > scores[i - 1].tip);
    total += scores[i].mean_fraction;
    removed += scores[i].exclusion_frequency;
    gain += scores[i].mean_improvement;
    assert (scores[i].rank == (scores[i].mean_fraction ? 1u : 3u));
    assert (fabs (scores[i].variance - (scores[i].mean_fraction ? 2.0 / 81 : 0)) < 1e-12);
  }
  assert (fabs (total - 2.0 / 9) < 1e-12 && fabs (removed - 1.0 / 3) < 1e-12 && fabs (gain - 4.0 / 3) < 1e-12);
  OK (crpx_tree_space_tanglegram_rogues (space, NULL, &opt, false, scores, 4, &exact));
  total = 0;
  for (size_t i = 0; i < 4; ++i) {
    assert (isnan (scores[i].mean_improvement));
    total += scores[i].mean_fraction;
  }
  assert (exact && fabs (total - 4.0 / 9) < 1e-12);
  /* Exercise both directions of buffer reuse and independent reference matching. */
  OK (crpx_tree_space_add (space, a, 1));
  OK (crpx_tree_space_add (space, b, 1));
  OK (crpx_tree_space_tanglegram_rogues (space, a, &opt, false, scores, 4, &exact));
  total = 0;
  for (size_t i = 0; i < 4; ++i) total += scores[i].mean_fraction;
  assert (exact && fabs (total - 4.0 / 15) < 1e-12);
  OK (crpx_tree_space_tanglegram_rogues (space, NULL, &opt, false, scores, 4, &exact));
  total = 0;
  for (size_t i = 0; i < 4; ++i) total += scores[i].mean_fraction;
  assert (exact && fabs (total - 0.4) < 1e-12);
  crpx_tanglegram_workspace *w;
  OK (crpx_tanglegram_workspace_new_matched (a, b, &w));
  crpx_tree_space_free (space);
  crpx_tree_free (a);
  crpx_tree_free (b);
  crpx_tanglegram_result r;
  OK (crpx_tanglegram_search (w, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &r));
  assert (r.crossings == 1 && r.exact);
  crpx_tanglegram_workspace_free (w);
}

static void
rebind (void)
{
  crpx_tree *small, *large;
  OK (crpx_tree_new_from_newick ("[&R](A,B);", &small, NULL));
  OK (crpx_tree_new_from_newick ("[&R](A,B,C,D,E,F,G,H,I,J,K);", &large, NULL));
  crpx_tanglegram_tree *a, *b;
  OK (crpx_tanglegram_tree_new (small, &a));
  OK (crpx_tanglegram_tree_new (large, &b));
  crpx_tree_free (small);
  crpx_tree_free (large);
  crpx_tanglegram_workspace *w = NULL;
  crpx_tanglegram_link links[] = {{1, 1}, {1, 2}, {2, 2}, {2, 1}};
  OK (crpx_tanglegram_workspace_bind (&w, a, a, links, 4));
  crpx_tanglegram_result r;
  OK (crpx_tanglegram_search (w, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &r));
  assert (r.exact && r.crossings == 1);
  crpx_tanglegram_link bad = {0, 1};
  assert (crpx_tanglegram_workspace_bind (&w, a, a, &bad, 1) == CRPX_ERROR_INVALID_ARGUMENT);
  double fraction;
  uint64_t pairs;
  OK (crpx_tanglegram_crossing_fraction (w, &fraction, &pairs));
  assert (pairs == 2 && fraction == 0.5);
  OK (crpx_tanglegram_workspace_bind (&w, b, b, links, 4));
  assert (crpx_tanglegram_crossing_fraction (w, &fraction, &pairs) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tanglegram_options options = {.method = CRPX_TANGLEGRAM_ORDER_FIRST};
  OK (crpx_tanglegram_search (w, &options, &r));
  assert (!r.exact && r.crossings == 1);
  crpx_tanglegram_removal rows[11];
  assert (crpx_tanglegram_removal_scores (w, CRPX_TANGLEGRAM_FIRST, rows, 11) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_tanglegram_optimise (w, 0, &r));
  assert (!r.exact && r.crossings == 1);
  OK (crpx_tanglegram_optimise (w, 32, &r));
  assert (!r.exact && r.evaluations <= 32 && r.crossings == 1);
  OK (crpx_tanglegram_removal_scores (w, CRPX_TANGLEGRAM_FIRST, rows, 11));
  for (size_t i = 0; i < 11; ++i) assert (rows[i].improvement == (rows[i].tip <= 2));
  crpx_tanglegram_workspace *original = w;
  OK (crpx_tanglegram_workspace_bind (&w, a, b, links, 4));
  assert (w == original);
  OK (crpx_tanglegram_optimise (w, 8, &r));
  assert (r.crossings == 1);
  OK (crpx_tanglegram_workspace_bind (&w, a, a, NULL, 0));
  OK (crpx_tanglegram_search (w, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &r));
  OK (crpx_tanglegram_crossing_fraction (w, &fraction, &pairs));
  assert (!pairs && !fraction);
  bool keep[2], exact;
  size_t n;
  OK (crpx_tanglegram_noncrossing_subset (w, CRPX_TANGLEGRAM_FIRST, 1, keep, 2, &n, &exact));
  assert (n == 2 && exact && keep[0] && keep[1]);
  crpx_tanglegram_workspace_free (w);
  crpx_tanglegram_tree_free (a);
  crpx_tanglegram_tree_free (b);
}

int
main (void)
{
  rebind ();
  oracle ();
  distribution ();
  crpx_tree *first, *second;
  crpx_tanglegram_workspace *workspace;
  crpx_tanglegram_result result;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &first, NULL));
  OK (crpx_tree_set_rooted (first, true));
  OK (crpx_tree_new_from_newick ("((A,C),(B,D));", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  crpx_tanglegram_link links[5];
  const char *names[] = {"A", "B", "C", "D"};
  for (size_t i = 0; i < 4; i++) links[i] = (crpx_tanglegram_link){tip (first, names[i]), tip (second, names[i])};
  uint64_t first_revision = crpx_tree_revision (first), second_revision = crpx_tree_revision (second);
  OK (crpx_tanglegram_workspace_new (first, second, links, 4, &workspace));
  OK (crpx_tanglegram_optimise (workspace, 1, &result));
  assert (result.evaluations == 1 && !result.exact);
  assert (count_crossings (&result, links, 4) == result.crossings);
  OK (crpx_tanglegram_search (workspace, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &result));
  assert (result.exact && result.crossings == 1);
  assert (count_crossings (&result, links, 4) == 1);
  assert (crpx_tree_revision (first) == first_revision && crpx_tree_revision (second) == second_revision);
  crpx_tanglegram_workspace_free (workspace);
  crpx_tree_free (second);

  /* Five tips versus three, including a polytomy and several copies per species. */
  crpx_tree_free (first);
  OK (crpx_tree_new_from_newick ("((A1,A2),(B,C,X));", &first, NULL));
  OK (crpx_tree_set_rooted (first, true));
  OK (crpx_tree_new_from_newick ("(C,B,A);", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  links[0] = (crpx_tanglegram_link){tip (first, "A1"), tip (second, "A")};
  links[1] = (crpx_tanglegram_link){tip (first, "A2"), tip (second, "A")};
  links[2] = (crpx_tanglegram_link){tip (first, "B"), tip (second, "B")};
  links[3] = (crpx_tanglegram_link){tip (first, "C"), tip (second, "C")};
  links[4] = links[0];
  OK (crpx_tanglegram_workspace_new (first, second, links, 5, &workspace));
  crpx_tree_free (first);
  crpx_tree_free (second);
  OK (crpx_tanglegram_optimise (workspace, 1000, &result));
  assert (result.exact && result.crossings == 0 && result.first_leaves == 5 && result.second_leaves == 3);
  assert (count_crossings (&result, links, 5) == 0);
  crpx_tanglegram_workspace_free (workspace);

  /* Complete bipartite links force one crossing per pair of tips on each side. */
  OK (crpx_tree_new_from_newick ("(A,B);", &first, NULL));
  OK (crpx_tree_set_rooted (first, true));
  OK (crpx_tree_new_from_newick ("(X,Y,Z);", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  crpx_tanglegram_link complete[6];
  for (size_t i = 0; i < 2; i++)
    for (size_t j = 0; j < 3; j++)
      complete[i * 3 + j] = (crpx_tanglegram_link){(crpx_node_id)(i + 1), (crpx_node_id)(j + 1)};
  OK (crpx_tanglegram_workspace_new (first, second, complete, 6, &workspace));
  OK (crpx_tanglegram_search (workspace, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &result));
  assert (result.exact && result.crossings == 3);
  assert (count_crossings (&result, complete, 6) == 3);
  crpx_tanglegram_workspace_free (workspace);
  /* Independent enumeration of all 2! * 3! embeddings for every simple bipartite link subset; compare both the initial counter and optimum. */
  const crpx_node_id right_orders[6][3] = {{1, 2, 3}, {1, 3, 2}, {2, 1, 3}, {2, 3, 1}, {3, 1, 2}, {3, 2, 1}};
  const crpx_node_id left_orders[2][2] = {{1, 2}, {2, 1}};
  for (unsigned mask = 0; mask < 64; mask++) {
    crpx_tanglegram_link subset[6];
    size_t count = 0;
    for (size_t i = 0; i < 6; i++)
      if (mask & (1u << i)) subset[count++] = complete[i];
    uint64_t minimum = UINT64_MAX;
    for (size_t i = 0; i < 2; i++)
      for (size_t j = 0; j < 6; j++) {
        crpx_tanglegram_result candidate = {0};
        candidate.first_order = left_orders[i];
        candidate.first_leaves = 2;
        candidate.second_order = right_orders[j];
        candidate.second_leaves = 3;
        uint64_t value = count_crossings (&candidate, subset, count);
        if (value < minimum) minimum = value;
      }
    OK (crpx_tanglegram_workspace_new (first, second, subset, count, &workspace));
    OK (crpx_tanglegram_optimise (workspace, 1, &result));
    assert (result.crossings == count_crossings (&result, subset, count));
    OK (crpx_tanglegram_search (workspace, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &result));
    assert (result.exact && result.crossings == minimum);
    crpx_tanglegram_workspace_free (workspace);
  }
  OK (crpx_tanglegram_workspace_new (first, second, NULL, 0, &workspace));
  OK (crpx_tanglegram_optimise (workspace, 1, &result));
  assert (result.exact && result.crossings == 0);
  crpx_tanglegram_workspace_free (workspace);
  complete[0].first = crpx_tree_root (first);
  assert (crpx_tanglegram_workspace_new (first, second, complete, 6, &workspace) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (!workspace);
  crpx_tree_free (first);
  crpx_tree_free (second);
  return 0;
}
