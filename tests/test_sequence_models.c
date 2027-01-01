/* SPDX-License-Identifier: MIT */
/* Check symbol conventions, block boundaries, published matrices and standard-code neighbourhoods. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "sequence_models.h"
#include "dna.h"
#include "reconstruction.h"
#include <assert.h>
#include <math.h>
#include <string.h>
#include <stdio.h>

#define OK(call) assert ((call) == CRPX_OK)

static crpx_alignment *
alignment (const char *left, const char *right)
{
  const char *names[] = {"A", "B"};
  const char *rows[] = {left, right};
  crpx_alignment *a;
  OK (crpx_alignment_new (names, rows, 2, true, &a));
  return a;
}

/* Read the original site, including when it shares a compressed pattern. */
static uint64_t
allowed (const crpx_character_data *data, size_t site, size_t taxon)
{
  assert (site < crpx_character_data_sites (data));
  size_t p = crpx_character_data_site_patterns (data)[site], k = crpx_character_data_states (data);
  const double *values = crpx_character_data_get_tip_likelihoods (data) + (p * 2 + taxon) * k;
  uint64_t result = 0;
  for (size_t i = 0; i < k; ++i)
    if (values[i]) result |= UINT64_C (1) << i;
  return result;
}

static void
test_symbols (void)
{
  crpx_alignment *a = alignment ("a-?nRX", "A-?NrX");
  crpx_character_data *d;
  OK (crpx_character_data_new_from_dna_alignment_with_gaps (a, true, &d));
  assert (crpx_character_data_states (d) == 5);
  assert (allowed (d, 0, 0) == 1 && allowed (d, 1, 1) == 16 && allowed (d, 2, 0) == 31);
  assert (allowed (d, 3, 1) == 15 && allowed (d, 4, 0) == 5 && allowed (d, 5, 0) == 15);
  assert (crpx_character_data_patterns (d) == 5);
  crpx_character_data_free (d);
  OK (crpx_character_data_new_from_dna_alignment (a, true, &d));
  assert (crpx_character_data_states (d) == 4 && allowed (d, 1, 0) == 15);
  crpx_character_data_free (d);
  crpx_alignment_free (a);

  a = alignment ("01?", "10?");
  uint64_t masks[256] = {['0'] = 1, ['1'] = UINT64_C (1) << 63, ['?'] = UINT64_MAX};
  OK (crpx_character_data_new_from_alignment_symbols (a, 64, masks, false, &d));
  assert (allowed (d, 0, 1) == masks['1'] && allowed (d, 2, 0) == UINT64_MAX);
  crpx_character_data_free (d);
  assert (crpx_character_data_new_from_alignment_symbols (a, 63, masks, false, &d) == CRPX_ERROR_OUT_OF_RANGE && !d);
  assert (crpx_character_data_new_from_alignment_symbols (a, 65, masks, false, &d) == CRPX_ERROR_INVALID_ARGUMENT &&
          !d);
  masks['?'] = 0;
  assert (crpx_character_data_new_from_alignment_symbols (a, 64, masks, false, &d) == CRPX_ERROR_PARSE && !d);
  crpx_alignment_free (a);
}

static void
test_blocks (void)
{
  crpx_alignment *a = alignment ("--A-T?--", "-C--T--C");
  crpx_gap_block blocks[2];
  size_t n;
  OK (crpx_alignment_find_gap_blocks (a, 1, NULL, 0, &n));
  assert (n == 2);
  assert (crpx_alignment_find_gap_blocks (a, 1, blocks, 1, &n) == CRPX_ERROR_OUT_OF_RANGE && n == 2);
  OK (crpx_alignment_find_gap_blocks (a, 1, blocks, 2, &n));
  assert (n == 2 && blocks[0].start == 0 && blocks[0].end == 4 && blocks[1].start == 5 && blocks[1].end == 8);
  crpx_character_data *d;
  OK (crpx_character_data_new_from_gap_blocks (a, blocks, n, CRPX_GAP_COLUMNS, 4, false, &d));
  assert (allowed (d, 0, 0) == 8 && allowed (d, 0, 1) == 8 && allowed (d, 1, 0) == 15 && allowed (d, 1, 1) == 4);
  crpx_character_data_free (d);
  OK (crpx_character_data_new_from_gap_blocks (a, blocks, n, CRPX_GAP_RUNS, 3, true, &d));
  assert (allowed (d, 0, 0) == 4 && allowed (d, 0, 1) == 4 && allowed (d, 1, 0) == 7 && allowed (d, 1, 1) == 2);
  crpx_character_data_free (d);
  OK (crpx_character_data_new_from_gap_blocks (a, blocks, n, CRPX_GAP_PRESENT, 2, true, &d));
  assert (allowed (d, 0, 0) == 2 && allowed (d, 1, 0) == 3);
  crpx_character_data_free (d);
  assert (crpx_character_data_new_from_gap_blocks (a, blocks, n, CRPX_GAP_COLUMNS, 3, true, &d) ==
              CRPX_ERROR_OUT_OF_RANGE &&
          !d);
  OK (crpx_alignment_find_gap_blocks (a, 2, NULL, 0, &n));
  assert (n == 3);
  blocks[1].start = 2;
  assert (crpx_character_data_new_from_gap_blocks (a, blocks, 2, CRPX_GAP_RUNS, 3, true, &d) ==
              CRPX_ERROR_OUT_OF_RANGE &&
          !d);
  OK (crpx_character_data_new_from_gap_blocks (a, NULL, 0, CRPX_GAP_PRESENT, 2, true, &d));
  assert (!crpx_character_data_sites (d));
  crpx_character_data_free (d);
  crpx_alignment_free (a);
}

static void
test_protein (void)
{
  crpx_character_data *d;
  crpx_alignment *a = alignment ("BZJX?-", "DNAWKM");
  OK (crpx_character_data_new_from_protein_alignment (a, true, &d));
  crpx_alignment_free (a);
  assert (allowed (d, 0, 0) == 12 && allowed (d, 1, 0) == 96 && allowed (d, 2, 0) == 1536);
  for (size_t j = 3; j < 6; ++j) assert (allowed (d, j, 0) == 1048575);
  crpx_character_data_free (d);
  a = alignment ("A*", "GH");
  assert (crpx_character_data_new_from_protein_alignment (a, false, &d) == CRPX_ERROR_PARSE && !d);
  crpx_alignment_free (a);

  /* Normalised A->R rates computed separately from the lower-triangular reference tables. */
  const double first[] = {0.023780081185767844,  0.025454593384367893, 0.029789215066487212, 0.010980916443171687,
                          0.03141795651064713,   0.003780240999285149, 0.03067509397449226,  0.021235753517526223,
                          0.022452619475306156,  0.004687538656544289, 0.012153476088246126, 0.009131408872261791,
                          0.0031307734061986783, 0.012179194642235373};
  crpx_substitution_model *m;
  for (unsigned id = 0; id <= CRPX_PROTEIN_Q_YEAST; ++id) {
    OK (crpx_substitution_model_new_protein ((crpx_protein_matrix)id, NULL, &m));
    assert (crpx_substitution_model_states (m) == 20 && crpx_substitution_model_is_reversible (m));
    double q[400], mean = 0;
    const double *pi = crpx_substitution_model_frequencies (m);
    OK (crpx_substitution_model_copy_rate_matrix (m, q, 400));
    assert (fabs (q[1] - first[id]) < 1e-13);
    for (size_t i = 0; i < 20; ++i) mean -= pi[i] * q[21 * i];
    assert (fabs (mean - 1) < 1e-13);
    /* A reversed triangular ordering would also preserve row sums and reversibility. */
    const char *path = "test-reversible.tmp";
    OK (crpx_substitution_model_write_paml (path, m));
    crpx_substitution_model *copy;
    OK (crpx_substitution_model_read_paml (path, 20, NULL, &copy));
    assert (!remove (path));
    double other[400];
    OK (crpx_substitution_model_copy_rate_matrix (copy, other, 400));
    for (size_t k = 0; k < 400; ++k) assert (fabs (other[k] - q[k]) < 1e-12);
    crpx_substitution_model_free (copy);
    crpx_substitution_model_free (m);
  }
  double weights[20];
  for (size_t i = 0; i < 20; ++i) weights[i] = 1;
  OK (crpx_substitution_model_new_protein (CRPX_PROTEIN_LG, weights, &m));
  assert (crpx_substitution_model_frequencies (m)[0] == 0.05);
  crpx_substitution_model_free (m);
  assert (crpx_substitution_model_new_protein ((crpx_protein_matrix)100, NULL, &m) == CRPX_ERROR_INVALID_ARGUMENT &&
          !m);
}

static void
test_matrix_files (void)
{
  const char *path = "test-custom-rate.tmp";
  const char *tables[] = {"1\n2 3\n.25 .25 .5;\nA B C\n",
                          "1 2 3 1 1",
                          "1 2 -3 1 1 1",
                          "1 2 nan 1 1 1",
                          "1 2 3 1 1 0",
                          "1 2 3 1 1 1\n3 2 1"};
  for (size_t i = 0; i < sizeof tables / sizeof *tables; ++i) {
    FILE *file = fopen (path, "w");
    assert (file && fputs (tables[i], file) >= 0 && !fclose (file));
    crpx_substitution_model *m;
    crpx_status status = crpx_substitution_model_read_paml (path, 3, NULL, &m);
    assert (!remove (path));
    if (i) assert (status == CRPX_ERROR_PARSE && !m);
    else {
      double q[9];
      OK (status);
      OK (crpx_substitution_model_copy_rate_matrix (m, q, 9));
      assert (fabs (q[2] / q[1] - 4) < 1e-14 && fabs (q[5] / q[1] - 6) < 1e-14);
      crpx_substitution_model_free (m);
    }
  }
  crpx_substitution_model *m;
  assert (crpx_substitution_model_read_paml (path, 3, NULL, &m) == CRPX_ERROR_IO && !m);
  double rates[] = {-1, 1, 2, -2}, pi[] = {.5, .5};
  OK (crpx_substitution_model_new_from_rate_matrix (2, rates, pi, &m));
  assert (crpx_substitution_model_write_paml (path, m) == CRPX_ERROR_UNSUPPORTED);
  crpx_substitution_model_free (m);
}

static void
test_codes (void)
{
  const unsigned ids[] = {1,  2,  3,  4,  5,  6,  9,  10, 11, 12, 13, 14, 15, 16,
                          21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34};
  const char *states[64];
  char protein[65]; /* Up to 64 residues plus the string terminator. */
  size_t n;
  crpx_genetic_code code;
  assert (crpx_genetic_code_get (7, &code) == CRPX_ERROR_NOT_FOUND);
  for (size_t t = 0; t < sizeof ids / sizeof *ids; ++t) {
    unsigned id = ids[t];
    OK (crpx_genetic_code_get (id, &code));
    OK (crpx_codon_list_sense_triplets (id, states, &n));
    assert (n >= 60 && n <= 64 && strlen (code.residues) == 64);
    crpx_substitution_model *m;
    OK (crpx_substitution_model_new_gy94_with_code (id, 2, 0, NULL, 0, &m));
    double q[64 * 64];
    assert (crpx_substitution_model_states (m) == n);
    OK (crpx_substitution_model_copy_rate_matrix (m, q, 64 * 64));
    crpx_substitution_model_free (m);
    for (size_t i = 0; i < n; ++i) {
      OK (crpx_dna_translate_with_ncbi_code (states[i], 3, 0, false, id, false, protein + i));
      assert (protein[i] != '*');
      if (id == 1) assert (!strcmp (states[i], crpx_codon_get_standard_triplet (i)));
      for (size_t j = 0; j < i; ++j)
        if (protein[i] != protein[j]) assert (!q[i * n + j]);
    }
  }
  OK (crpx_dna_translate_with_ncbi_code ("GTGGTGTAA", 9, 0, false, 11, true, protein));
  assert (!strcmp (protein, "MV*"));
  OK (crpx_dna_translate_with_ncbi_code ("TTACACCAC", 9, 0, true, 11, true, protein));
  assert (!strcmp (protein, "MV*"));
  assert (crpx_dna_translate_with_ncbi_code ("GTGGTGTAA", 9, 0, false, 1, true, protein) == CRPX_ERROR_PARSE);
  OK (crpx_dna_translate_with_ncbi_code ("TGRTGA", 6, 0, false, 4, false, protein));
  assert (!strcmp (protein, "WW"));
  OK (crpx_dna_translate_with_ncbi_code ("ATGTGATGA", 9, 0, false, 27, true, protein));
  assert (!strcmp (protein, "MW*"));
  OK (crpx_dna_translate_with_ncbi_code ("TAG", 3, 0, false, 34, false, protein));
  assert (!strcmp (protein, "O"));
  crpx_alignment *a = alignment ("TGA---???", "TGGNNN???");
  crpx_character_data *d;
  OK (crpx_character_data_new_from_codon_alignment_with_code (a, 4, true, true, &d));
  assert (crpx_character_data_states (d) == 63 && allowed (d, 1, 0) == (UINT64_C (1) << 62));
  crpx_character_data_free (d);
  OK (crpx_character_data_new_from_codon_alignment_with_code (a, 28, true, false, &d));
  assert (crpx_character_data_states (d) == 65);
  const double *v = crpx_character_data_get_tip_likelihoods (d);
  for (size_t i = 0; i < 65; i++) {
    assert (v[130 + i] == (i == 64) && v[195 + i] == (i != 64));
    assert (v[260 + i] == 1);
  }
  crpx_character_data_free (d);
  crpx_alignment_free (a);
  const char *names[] = {"t"};
  uint64_t words[] = {0, 2};
  assert (crpx_character_data_new_from_mask_words (names, 1, 1, 65, words, NULL, false, &d) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_character_data_new_from_mask_words (names, 1, 1, 66, words, NULL, false, &d));
  assert (crpx_character_data_get_tip_likelihoods (d)[65] == 1);
  crpx_character_data_free (d);
}

static void
test_codons (void)
{
  crpx_character_data *d;
  crpx_alignment *a = alignment ("UUY---TGN???", "TTTTTCTGGGGG");
  OK (crpx_character_data_new_from_codon_alignment (a, true, &d));
  crpx_alignment_free (a);
  assert (crpx_character_data_sites (d) == 4 && crpx_character_data_states (d) == 61);
  assert (allowed (d, 0, 0) == 3 && allowed (d, 1, 0) == (UINT64_C (1) << 61) - 1);
  assert (allowed (d, 2, 0) == (7u << 10) && allowed (d, 3, 0) == allowed (d, 1, 0));
  assert (allowed (d, 3, 1) == UINT64_C (1) << 60);
  crpx_character_data_free (d);
  a = alignment ("TAA", "AAA");
  assert (crpx_character_data_new_from_codon_alignment (a, false, &d) == CRPX_ERROR_PARSE && !d);
  crpx_alignment_free (a);
  a = alignment ("A-G", "AAA");
  assert (crpx_character_data_new_from_codon_alignment (a, false, &d) == CRPX_ERROR_PARSE && !d);
  crpx_alignment_free (a);
  a = alignment ("AAGT", "TTAA");
  assert (crpx_character_data_new_from_codon_alignment (a, false, &d) == CRPX_ERROR_INVALID_ARGUMENT && !d);
  crpx_alignment_free (a);

  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_gy94 (3, 0.25, NULL, &m));
  assert (crpx_substitution_model_is_reversible (m));
  double q[61 * 61];
  OK (crpx_substitution_model_copy_rate_matrix (m, q, 61 * 61));
  /* From TTT, TTC is a synonymous transition, TTA a nonsynonymous transversion,
     TCT a nonsynonymous transition and TCC requires two nucleotides to change. */
  assert (q[2] > 0 && fabs (q[1] / q[2] - 12) < 1e-12 && fabs (q[4] / q[2] - 3) < 1e-12 && !q[5]);
  size_t neighbours = 0;
  for (size_t i = 0; i < 61; ++i) {
    char aa[2];
    OK (crpx_dna_translate (crpx_codon_get_standard_triplet (i), 3, 0, false, NULL, aa));
    assert (aa[0] != '*');
    for (size_t j = 0; j < 61; ++j) neighbours += q[i * 61 + j] > 0;
  }
  assert (neighbours == 526 && !crpx_codon_get_standard_triplet (61));
  crpx_substitution_model_free (m);
  OK (crpx_substitution_model_new_gy94 (3, 0, NULL, &m));
  OK (crpx_substitution_model_copy_rate_matrix (m, q, 61 * 61));
  assert (q[1] > 0 && !q[2] && !q[4]);
  crpx_substitution_model_free (m);
  assert (crpx_substitution_model_new_gy94 (0, 1, NULL, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
}

/* Reversibility provides an independent two-tip check. Collapsing the storage root
   puts both observations at opposite ends of one branch of length 0.7. */
static void
check_reconstruction (const crpx_alignment *a, const crpx_substitution_model *m, bool codons)
{
  crpx_character_data *data;
  if (codons) OK (crpx_character_data_new_from_codon_alignment (a, true, &data));
  else OK (crpx_character_data_new_from_protein_alignment (a, true, &data));
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&U] (A:0.25,B:0.45);", &tree, NULL));
  crpx_reconstruction_workspace *w;
  crpx_likelihood_reconstruction *r;
  OK (crpx_reconstruction_workspace_new (&w));
  OK (crpx_likelihood_reconstruct_marginals (tree, data, m, NULL, w, &r));
  const size_t k = crpx_substitution_model_states (m);
  double p[61 * 61], sum = 0;
  OK (crpx_substitution_model_compute_transition_matrix (m, 0.7, CRPX_BRANCH_FIXED, p, k * k));
  double expected = crpx_substitution_model_frequencies (m)[0] * p[1];
  assert (fabs (crpx_likelihood_reconstruction_get_log_likelihood (r) - log (expected)) < 1e-10);
  const double *posterior = crpx_likelihood_reconstruction_probabilities (r, crpx_tree_root (tree), 0);
  for (size_t i = 0; i < k; ++i) sum += posterior[i];
  assert (fabs (sum - 1) < 1e-12);
  crpx_likelihood_reconstruction_free (r);
  crpx_reconstruction_workspace_free (w);
  crpx_tree_free (tree);
  crpx_character_data_free (data);
}

static crpx_character_data *
dna_gap (const char *left, const char *right)
{
  crpx_alignment *a = alignment (left, right);
  crpx_character_data *data;
  OK (crpx_character_data_new_from_dna_alignment_with_gaps (a, true, &data));
  crpx_alignment_free (a);
  return data;
}

static void
test_indel_pair (crpx_poisson_indel_workspace *w, const crpx_substitution_model *m)
{
  /* Root the process at A analytically. For an edge of length d, the expected
     number of shared characters is theta*exp(-mu*d), and each tip has mean theta. */
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&U] (A:0.25,B:0.45);", &tree, NULL));
  crpx_character_data *data = dna_gap ("AA-AA", "CCG-?");
  assert (crpx_character_data_patterns (data) == 4);
  crpx_poisson_indel_result r;
  OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 3, 2, w, &r));
  double theta = 1.5, shared = theta * exp (-2 * 0.7), expected = 2 * theta - shared;
  double changed = (1 - exp (-4 * 0.7 / 3)) / 4;
  /* Two A-C pairs, two singletons and one A opposite an unknown observation. */
  double score =
      -expected - log (120.) + 2 * log (shared * changed / 4) + 2 * log ((theta - shared) / 4) + log (theta / 4);
  assert (fabs (r.log_likelihood - score) < 1e-12 && fabs (r.expected_columns - expected) < 1e-12);
  assert (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 0, 2, w, &r) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 3, NAN, w, &r) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (fabs (r.log_likelihood - score) < 1e-12);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("(B:0,A:0);", &tree, NULL));
  OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 3, 2, w, &r));
  assert (r.log_likelihood == -HUGE_VAL && r.expected_columns == theta);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("(A,B);", &tree, NULL));
  OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 3, 2, w, &r));
  double imputed = r.log_likelihood;
  for (crpx_node_id v = 0; v < crpx_tree_node_count (tree); ++v)
    if (v != crpx_tree_root (tree))
      OK (crpx_tree_set_branch_length (tree, v, 1));
  OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 3, 2, w, &r));
  assert (r.log_likelihood == imputed);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
}

static void
test_indel_star (crpx_poisson_indel_workspace *w, const crpx_substitution_model *m)
{
  /* Enumerate visible origins and survival events on a star, then move the root
     into the A edge and permute the tips. N guarantees presence regardless of state. */
  const char *names[] = {"A", "B", "C"}, *rows[] = {"NN", "--", "N-"};
  crpx_alignment *a;
  crpx_character_data *data;
  OK (crpx_alignment_new (names, rows, 3, false, &a));
  OK (crpx_character_data_new_from_dna_alignment_with_gaps (a, true, &data));
  crpx_alignment_free (a);
  double x = exp (-0.2), y = exp (-0.3), z = exp (-0.4);
  double mean = 1 - (1 - x) * (1 - y) * (1 - z) + (1 - x) + (1 - y) + (1 - z);
  double expected = -mean - log (2.) + log (x * (1 - y) * z) + log ((1 - x) + x * (1 - y) * (1 - z));
  const char *trees[] = {"[&R] (A:0.2,B:0.3,C:0.4);", "[&U] (A:0.1,(C:0.4,B:0.3):0.1);"};
  for (size_t i = 0; i < 2; ++i) {
    crpx_tree *tree;
    OK (crpx_tree_new_from_newick (trees[i], &tree, NULL));
    crpx_poisson_indel_result r;
    OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 1, 1, w, &r));
    assert (fabs (r.log_likelihood - expected) < 1e-12);
    assert (fabs (r.expected_columns - mean) < 1e-12);
    crpx_tree_free (tree);
  }
  crpx_character_data_free (data);
}

static void
test_indel_generic (crpx_poisson_indel_workspace *w)
{
  /* A two-state model and an explicit third absence state. At B the observation
     weights are 2 for any present character and 3 for absence. */
  const char *names[] = {"A", "B"};
  const double observations[] = {1, 1, 0, 2, 2, 3, 0, 0, 1, 0, 0, 1};
  size_t counts[] = {1, 0};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_tip_likelihoods (names, 2, 2, 3, observations, counts, false, &data));
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("(A:0.1,B:0.3);", &tree, NULL));
  crpx_substitution_model *m;
  const double pi[] = {1, 1}, asym[] = {2}, rate[] = {1};
  OK (crpx_substitution_model_new_ordered (2, rate, rate, pi, &m));
  crpx_poisson_indel_result r;
  OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 1, 1, w, &r));
  double s = exp (-0.4);
  assert (fabs (r.log_likelihood + 2 - s - log (3 - s)) < 1e-12);
  crpx_character_data_free (data);
  OK (crpx_character_data_new_from_states (names, 2, 0, 3, NULL, NULL, true, &data));
  OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 1, 1, w, &r));
  assert (fabs (r.log_likelihood + 2 - s) < 1e-12);
  crpx_character_data_free (data);
  OK (crpx_character_data_new_from_states (names, 2, 1, 3, (size_t[]){2, 2}, NULL, true, &data));
  assert (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 1, 1, w, &r) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_substitution_model_free (m);
  OK (crpx_substitution_model_new_ordered (2, rate, asym, pi, &m));
  assert (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 1, 1, w, &r) == CRPX_ERROR_UNSUPPORTED);
  crpx_substitution_model_free (m);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
}

/* Sum over all present residues or codons analytically. Ambiguity distinguishes a
   known presence from an unknown observation consistently across alphabet sizes. */
static void
test_indel_alphabets (crpx_poisson_indel_workspace *w)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&U] (A:0.3,B:0.7);", &tree, NULL));
  const double s = exp (-1.);
  double expected = -(2 - s) - log (6.) + log (s) + log (1 - s);
  for (unsigned codons = 0; codons < 2; ++codons) {
    crpx_substitution_model *m;
    crpx_character_data *data;
    crpx_alignment *a;
    if (codons) {
      a = alignment ("NNN---???", "NNNNNNNNN");
      OK (crpx_character_data_new_from_codon_alignment_with_gaps (a, true, &data));
      OK (crpx_substitution_model_new_gy94 (2, 0.25, NULL, &m));
    } else {
      a = alignment ("X-?", "XXX");
      OK (crpx_character_data_new_from_protein_alignment_with_gaps (a, true, &data));
      OK (crpx_substitution_model_new_protein (CRPX_PROTEIN_LG, NULL, &m));
    }
    size_t k = crpx_substitution_model_states (m);
    uint64_t absence = UINT64_C (1) << k;
    assert (crpx_character_data_states (data) == k + 1);
    assert (allowed (data, 0, 0) == absence - 1 && allowed (data, 1, 0) == absence);
    assert (allowed (data, 2, 0) == 2 * absence - 1);
    crpx_poisson_indel_result result;
    OK (crpx_poisson_indel_evaluate_likelihood (tree, data, m, 1, 1, w, &result));
    assert (fabs (result.log_likelihood - expected) < 1e-12);
    crpx_character_data_free (data);
    crpx_alignment_free (a);
    crpx_substitution_model_free (m);
  }
  crpx_alignment *a = alignment ("?A?", "ATG");
  crpx_character_data *data;
  OK (crpx_character_data_new_from_codon_alignment_with_gaps (a, true, &data));
  assert (!(allowed (data, 0, 0) & (UINT64_C (1) << 61)));
  crpx_character_data_free (data);
  crpx_alignment_free (a);
  a = alignment ("?-?", "GGG");
  assert (crpx_character_data_new_from_codon_alignment_with_gaps (a, false, &data) == CRPX_ERROR_PARSE && !data);
  crpx_alignment_free (a);
  crpx_tree_free (tree);
}

/* With three tips and two possible symbols, all 3^3-1 visible columns together
   must have probability Pr(length = 1). Check each under two root placements. */
static void
test_indel_normalisation (crpx_poisson_indel_workspace *w)
{
  crpx_tree *star, *split;
  OK (crpx_tree_new_from_newick ("[&U] (A:0.2,B:0.3,C:0.4);", &star, NULL));
  OK (crpx_tree_new_from_newick ("[&R] (A:0.1,(B:0.3,C:0.4):0.1);", &split, NULL));
  const char *names[] = {"A", "B", "C"};
  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_f81 (2, (double[]){0.8, 0.2}, &m));
  double sum = 0, mean = 0;
  for (size_t p = 0; p < 26; ++p) {
    const size_t column[] = {p / 9, p / 3 % 3, p % 3};
    crpx_character_data *d;
    OK (crpx_character_data_new_from_states (names, 3, 1, 3, column, NULL, false, &d));
    crpx_poisson_indel_result a, b;
    OK (crpx_poisson_indel_evaluate_likelihood (star, d, m, 1.3, 0.6, w, &a));
    OK (crpx_poisson_indel_evaluate_likelihood (split, d, m, 1.3, 0.6, w, &b));
    assert (fabs (a.log_likelihood - b.log_likelihood) < 1e-12);
    sum += exp (a.log_likelihood);
    mean = a.expected_columns;
    crpx_character_data_free (d);
  }
  assert (fabs (sum - mean * exp (-mean)) < 1e-12);
  crpx_substitution_model_free (m);
  crpx_tree_free (star);
  crpx_tree_free (split);
}

static void
test_indel (void)
{
  crpx_poisson_indel_workspace *w;
  OK (crpx_poisson_indel_workspace_new (&w));
  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_poisson (4, &m));
  test_indel_pair (w, m);
  test_indel_star (w, m);
  test_indel_generic (w);
  test_indel_alphabets (w);
  test_indel_normalisation (w);
  crpx_substitution_model_free (m);
  crpx_poisson_indel_workspace_free (w);
}

int
main (void)
{
  test_indel ();
  test_symbols ();
  test_blocks ();
  test_protein ();
  test_codes ();
  test_matrix_files ();
  test_codons ();
  crpx_alignment *a = alignment ("A", "R");
  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_protein (CRPX_PROTEIN_LG, NULL, &m));
  check_reconstruction (a, m, false);
  crpx_substitution_model_free (m);
  crpx_alignment_free (a);
  a = alignment ("TTT", "TTC");
  OK (crpx_substitution_model_new_gy94 (2, 0.5, NULL, &m));
  check_reconstruction (a, m, true);
  crpx_substitution_model_free (m);
  crpx_alignment_free (a);
  return 0;
}
