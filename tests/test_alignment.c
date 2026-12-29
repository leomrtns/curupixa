/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Validate sequence input, weighted site patterns and optional NEXUS partition metadata. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "alignment.h"
#include "file_compression.h"
#include "nexus_common.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define OK(expression) assert ((expression) == CRPX_OK)

/*! Reconstruct original columns from the weighted pattern map and check distance/ambiguity semantics. */
static void
test_patterns (void)
{
  crpx_alignment *a;
  OK (crpx_alignment_new_from_text (">taxon one\nacgt acgt NN\n>taxon two\nacgt ACGA RY\n", true, &a));
  assert (crpx_alignment_taxa (a) == 2 && crpx_alignment_sites (a) == 10);
  assert (crpx_alignment_patterns (a) == 7);
  const unsigned char *patterns = crpx_alignment_get_pattern_symbols (a);
  const size_t *mapping = crpx_alignment_get_site_pattern_indices (a), *weights = crpx_alignment_pattern_weights (a);
  size_t sum = 0, index;
  for (size_t p = 0; p < crpx_alignment_patterns (a); ++p) sum += weights[p];
  assert (sum == 10);
  for (size_t site = 0; site < 10; ++site)
    for (size_t taxon = 0; taxon < 2; ++taxon)
      assert (patterns[mapping[site] * 2 + taxon] == (unsigned char)crpx_alignment_sequence (a, taxon)[site]);
  OK (crpx_alignment_find_taxon (a, "taxon two", &index));
  assert (index == 1);
  double distance;
  size_t used;
  OK (crpx_alignment_compute_pairwise_distance (a, 0, 1, CRPX_DISTANCE_P, &distance, &used));
  assert (distance == 0.125 && used == 8);
  OK (crpx_alignment_compute_pairwise_distance (a, 0, 1, CRPX_DISTANCE_JC69, &distance, &used));
  assert (fabs (distance + 0.75 * log (1 - 4.0 / 24.0)) < 1e-14);
  double states[28];
  OK (crpx_alignment_encode_dna_tip_states (a, 1, states, 28));
  size_t ambiguous = mapping[8];
  assert (states[4 * ambiguous] == 1 && states[4 * ambiguous + 1] == 0 && states[4 * ambiguous + 2] == 1);
  crpx_alignment_free (a);
  OK (crpx_alignment_new_from_text (">x\nAAA\n>y\nCCC\n", true, &a));
  OK (crpx_alignment_compute_pairwise_distance (a, 0, 1, CRPX_DISTANCE_K2P, &distance, &used));
  assert (isinf (distance));
  crpx_alignment_free (a);
  assert (crpx_alignment_new_from_text (">x\nAAA\n>x\nAAA\n", false, &a) == CRPX_ERROR_INVALID_ARGUMENT && !a);
  OK (crpx_alignment_new_from_text (">x\nA\n>y\nAC\n", false, &a));
  assert (!crpx_alignment_is_aligned (a));
  crpx_alignment_free (a);
  assert (crpx_alignment_new_from_text (">x\nA\n>y\nAC\n", true, &a) == CRPX_ERROR_INVALID_ARGUMENT && !a);
}

/*! Preserve established NEXUS labels, comments and matrix layouts while rejecting malformed/unsupported inputs. */
static void
test_nexus (void)
{
  crpx_alignment *a;
  const char *input = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=8;\n"
                      "FORMAT DATATYPE=DNA GAP=- MISSING=? INTERLEAVE=YES;\nMATRIX\n"
                      "'taxon [one]' AC[comment[nested]]GT\n'second ''taxon' AGGT\n\n"
                      "'taxon [one]' ACGT\n'second ''taxon' .C..\n;\nEND;";
  OK (crpx_alignment_new_from_text (input, true, &a));
  assert (!strcmp (crpx_alignment_get_taxon_name (a, 0), "taxon [one]"));
  assert (!strcmp (crpx_alignment_get_taxon_name (a, 1), "second 'taxon"));
  assert (!strcmp (crpx_alignment_sequence (a, 0), "ACGTACGT"));
  assert (!strcmp (crpx_alignment_sequence (a, 1), "AGGTACGT"));
  crpx_alignment_free (a);
  assert (crpx_alignment_new_from_text ("#NEXUS\nBEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; MATRIX\nx AC\n", true, &a) ==
              CRPX_ERROR_PARSE &&
          !a);
  assert (
      crpx_alignment_new_from_text ("#NEXUS\nBEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; FORMAT TRANSPOSE; MATRIX\nx AC\n;",
                                    true, &a) == CRPX_ERROR_UNSUPPORTED &&
      !a);
  OK (crpx_alignment_new_from_text ("# leading FASTA comment\n; another comment\n>A\nAC\n>B\nAG\n", true, &a));
  assert (!strcmp (crpx_alignment_sequence (a, 1), "AG"));
  crpx_alignment_free (a);
  OK (crpx_alignment_new_from_text (
      "#NEXUS\nBEGIN TREES; TREE MATRIX = (a,b); END;\n"
      "BEGIN DATA; DIMENSIONS NTAX=2 NCHAR=8; FORMAT DATATYPE=DNA GAP='-' MISSING='?'; MATRIX\n"
      "a AC GT\nAC GT\nb AG GT AG GT\n; END;",
      true, &a));
  assert (!strcmp (crpx_alignment_sequence (a, 0), "ACGTACGT"));
  assert (!strcmp (crpx_alignment_sequence (a, 1), "AGGTAGGT"));
  crpx_alignment_free (a);
  const char *unsupported[] = {
      "#NEXUS BEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; FORMAT DATATYPE=PROTEIN; MATRIX\nx AC\n; END;",
      "#NEXUS BEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; FORMAT EQUATE=R; MATRIX\nx AC\n; END;",
      "#NEXUS BEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; FORMAT RESPECTCASE; MATRIX\nx AC\n; END;",
      "#NEXUS BEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; MATRIX\nx AC\n; MATRIX\nx GT\n; END;"};
  for (size_t i = 0; i < sizeof (unsupported) / sizeof (*unsupported); i++)
    assert (crpx_alignment_new_from_text (unsupported[i], true, &a) == CRPX_ERROR_UNSUPPORTED && !a);
  const char *malformed[] = {"#NEXUS BEGIN DATA; DIMENSIONS NTAX=1oops NCHAR=2; MATRIX\nx AC\n; END;",
                             "#NEXUS BEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; MATRIX\nx AC\n;",
                             "#NEXUS BEGIN DATA; DIMENSIONS NTAX=1 NCHAR=2; MATRIX\n'x'AC\n; END;"};
  for (size_t i = 0; i < sizeof (malformed) / sizeof (*malformed); i++)
    assert (crpx_alignment_new_from_text (malformed[i], true, &a) == CRPX_ERROR_PARSE && !a);
  char *copy = NULL;
  assert (crpx_nexus_strip_comments ("unbalanced [", &copy, NULL) == CRPX_ERROR_PARSE && !copy);
}

/*! Optional partition metadata leaves default parser policy and site-pattern coordinates unchanged. */
static void
test_nexus_partitions (void)
{
  const char *input = "#NEXUS\nBEGIN DATA; DIMENSIONS NTAX=2 NCHAR=4;\n"
                      "FORMAT DATATYPE=DNA INTERLEAVE MISSING=-; MATRIX\n"
                      "'first taxon' AC\nsecond AG\n\n'first taxon' AC\nsecond AG\n; END;\n"
                      "BEGIN ASSUMPTIONS; CHARSET 'right ''gene' = 3-4;\n"
                      "CHARSET left = 1 [nested [comment]] - 2; END;\n";
  crpx_alignment *a = NULL;
  assert (crpx_alignment_new_from_text (input, true, &a) == CRPX_ERROR_UNSUPPORTED && !a);
  OK (crpx_alignment_new_from_text_with_options (input, true, CRPX_ALIGNMENT_ALLOW_MISSING_GAP, &a));
  assert (crpx_alignment_charset_count (a) == 0);
  crpx_alignment_free (a);
  unsigned flags = CRPX_ALIGNMENT_CAPTURE_CHARSETS | CRPX_ALIGNMENT_ALLOW_MISSING_GAP;
  OK (crpx_alignment_new_from_text_with_options (input, true, flags, &a));
  assert (crpx_alignment_taxa (a) == 2 && crpx_alignment_sites (a) == 4);
  assert (!strcmp (crpx_alignment_get_taxon_name (a, 0), "first taxon"));
  assert (!strcmp (crpx_alignment_sequence (a, 1), "AGAG"));
  assert (crpx_alignment_patterns (a) == 2 && crpx_alignment_charset_count (a) == 2);
  const size_t *mapping = crpx_alignment_get_site_pattern_indices (a);
  const size_t *weights = crpx_alignment_pattern_weights (a);
  assert (mapping[0] == 0 && mapping[1] == 1 && mapping[2] == 0 && mapping[3] == 1);
  assert (weights[0] == 2 && weights[1] == 2);
  const char *name = NULL;
  size_t start = 99, end = 99;
  OK (crpx_alignment_charset (a, 0, &name, &start, &end));
  assert (!strcmp (name, "right 'gene") && start == 2 && end == 4);
  OK (crpx_alignment_charset (a, 1, &name, &start, &end));
  assert (!strcmp (name, "left") && start == 0 && end == 2);
  const char *unchanged = name;
  assert (crpx_alignment_charset (a, 2, &name, &start, &end) == CRPX_ERROR_OUT_OF_RANGE);
  assert (name == unchanged && start == 0 && end == 2);
  assert (crpx_alignment_charset (a, 0, NULL, &start, &end) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_alignment_free (a);
  assert (crpx_alignment_charset_count (NULL) == 0);
  assert (crpx_alignment_new_from_text_with_options (input, true, 4u, &a) == CRPX_ERROR_INVALID_ARGUMENT && !a);

  const char *prefix = "#NEXUS BEGIN DATA; DIMENSIONS NTAX=2 NCHAR=4; MATRIX\na ACAC\nb AGAG\n; END; BEGIN SETS; ";
  const char *bad[] = {"CHARSET x = 0-2;",
                       "CHARSET x = 2-1;",
                       "CHARSET x = 1-5;",
                       "CHARSET x = 1-4\\2;",
                       "CHARSET x = 1-2 4;",
                       "CHARSET x = 1-2,3-4;",
                       "CHARSET x = 999999999999999999999999999999999;"};
  const crpx_status expected[] = {CRPX_ERROR_PARSE,       CRPX_ERROR_PARSE,       CRPX_ERROR_PARSE,
                                  CRPX_ERROR_UNSUPPORTED, CRPX_ERROR_UNSUPPORTED, CRPX_ERROR_UNSUPPORTED,
                                  CRPX_ERROR_OVERFLOW};
  for (size_t i = 0; i < sizeof bad / sizeof *bad; i++) {
    char text[512];
    snprintf (text, sizeof text, "%s%s END;", prefix, bad[i]);
    OK (crpx_alignment_new_from_text (text, true, &a));
    assert (crpx_alignment_charset_count (a) == 0);
    crpx_alignment_free (a);
    assert (crpx_alignment_new_from_text_with_options (text, true, CRPX_ALIGNMENT_CAPTURE_CHARSETS, &a) ==
                expected[i] &&
            !a);
  }
  char singleton[512];
  snprintf (singleton, sizeof singleton, "%s CHARSET site = 4; END;", prefix);
  OK (crpx_alignment_new_from_text_with_options (singleton, false, CRPX_ALIGNMENT_CAPTURE_CHARSETS, &a));
  OK (crpx_alignment_charset (a, 0, &name, &start, &end));
  assert (start == 3 && end == 4 && crpx_alignment_patterns (a) == 4);
  crpx_alignment_free (a);

  FILE *file = fopen ("alignment-partitions.nex", "w");
  assert (file && fputs (input, file) >= 0 && !fclose (file));
  OK (crpx_alignment_read_with_options ("alignment-partitions.nex", true, flags, &a));
  assert (crpx_alignment_charset_count (a) == 2);
  crpx_alignment_free (a);
  assert (!remove ("alignment-partitions.nex"));
}

/*! Round-trip enabled raw/compressed FASTA streams inside the project build directory. */
static void
test_io (void)
{
  const char *paths[] = {"alignment-test.fasta", "alignment-test.fasta.gz", "alignment-test.fasta.bz2"};
  crpx_alignment *a, *b;
  OK (crpx_alignment_new_from_text (">A\nACGTN\n>B\nACGT-\n", true, &a));
  const crpx_file_format formats[] = {CRPX_FILE_RAW, CRPX_FILE_GZIP, CRPX_FILE_BZIP2};
  for (size_t i = 0; i < 3; ++i) {
    if (!crpx_file_format_available (formats[i])) continue;
    OK (crpx_alignment_write_fasta (a, paths[i], 2));
    OK (crpx_alignment_read (paths[i], true, &b));
    assert (!strcmp (crpx_alignment_sequence (b, 1), "ACGT-"));
    assert (crpx_alignment_sites (b) == 5);
    crpx_alignment_free (b);
    assert (!remove (paths[i]));
  }
  crpx_alignment_free (a);
}

/*! Execute independent pattern, parser, metadata and file-interface regressions. */
#include "dna.h"
#include "sequence_io.h"
static void
records (void)
{
  const char *path = "wrapped.fastq";
  crpx_file *f;
  crpx_sequence_reader *r;
  crpx_sequence_record row;
  const char *text = "@a xyz\r\nAC\nGT\n+\n@@\n++\n@b\nT\n+\n";
  OK (crpx_file_open (path, "w", CRPX_FILE_RAW, &f));
  OK (crpx_file_write (f, text, strlen (text)));
  OK (crpx_file_close (f));
  OK (crpx_file_open (path, "r", CRPX_FILE_AUTO, &f));
  OK (crpx_sequence_reader_new (f, &r));
  OK (crpx_sequence_reader_next (r, &row));
  assert (!strcmp (row.description, "xyz") && !strcmp (row.sequence, "ACGT") && !strcmp (row.quality, "@@++"));
  assert (crpx_sequence_reader_next (r, &row) == CRPX_ERROR_PARSE);
  crpx_sequence_reader_free (r);
  OK (crpx_file_close (f));
  remove (path);
  /* Read a FASTA line spanning multiple codec buffers, followed by an unterminated last line. */
  const char *multi = crpx_file_format_available (CRPX_FILE_ZSTD) ? "long.fa.zst" : "long.fa";
  OK (crpx_file_open (multi, "w", CRPX_FILE_AUTO, &f));
  if (crpx_file_format_available (CRPX_FILE_ZSTD)) assert (crpx_file_get_format (f) == CRPX_FILE_ZSTD);
  char block[16384];
  memset (block, 'A', sizeof block);
  OK (crpx_file_write (f, ">a\n", 3));
  OK (crpx_file_write (f, block, sizeof block));
  OK (crpx_file_write (f, "\n>b\nTY", 6));
  OK (crpx_file_close (f));
  OK (crpx_file_open (multi, "r", CRPX_FILE_AUTO, &f));
  OK (crpx_sequence_reader_new (f, &r));
  OK (crpx_sequence_reader_next (r, &row));
  assert (row.length == sizeof block && !row.quality && !memcmp (row.sequence, block, sizeof block));
  OK (crpx_sequence_reader_next (r, &row));
  assert (!strcmp (row.name, "b") && !strcmp (row.sequence, "TY"));
  assert (crpx_sequence_reader_next (r, &row) == CRPX_ERROR_NOT_FOUND);
  crpx_sequence_reader_free (r);
  OK (crpx_file_close (f));
  remove (multi);
  char buf[50], back[50];
  const char *symbols = "ACGTRYSWKMBDHVN";
  OK (crpx_dna_reverse_complement (symbols, 15, buf));
  OK (crpx_dna_reverse_complement (buf, 15, back));
  assert (!strcmp (symbols, back));
  OK (crpx_dna_translate ("ATGGCNTARNNN", 12, 0, false, NULL, buf));
  assert (!strcmp (buf, "MA*X"));
  OK (crpx_dna_translate ("CAT", 3, 0, true, NULL, buf));
  assert (!strcmp (buf, "M"));
  unsigned d;
  OK (crpx_dna_packed_distance (0, UINT64_MAX, 32, &d));
  assert (d == 32);
  crpx_alignment *a;
  OK (crpx_alignment_new_from_text (">a\nARN-?\n>b\nAYNAT\n", true, &a));
  crpx_dna_queries *q;
  OK (crpx_dna_queries_new (a, &q));
  crpx_dna_score scores[2], one;
  for (int policy = 0; policy < 4; policy++) {
    OK (crpx_dna_queries_compare (q, "AGTAG", 5, policy, true, INFINITY, scores));
    for (int i = 0; i < 2; i++) {
      OK (crpx_dna_compare (crpx_alignment_sequence (a, i), "AGTAG", 5, policy, true, INFINITY, &one));
      assert (fabs (one.differences - scores[i].differences) < 1e-9 && one.compared == scores[i].compared);
    }
  }
  crpx_dna_queries_free (q);
  crpx_alignment_free (a);
  crpx_gff3 *doc;
  char *cds;
  size_t ids[] = {0, 1};
  OK (crpx_gff3_new_from_text ("##gff-version "
                           "3\nx\t.\tCDS\t1\t4\t.\t+\t0\t.\nx\t.\tCDS\t7\t8\t.\t+"
                           "\t2\t.\n##FASTA\n>x\nATGAAGCC\n",
                           &doc));
  OK (crpx_gff3_cds_new (doc, ids, 2, &cds));
  assert (!strcmp (cds, "ATGACC"));
  free (cds);
  crpx_gff3_free (doc);
  OK (crpx_gff3_new_from_text (
      "##gff-version 3\nx\t.\tCDS\t5\t8\t.\t-\t0\t.\nx\t.\tCDS\t1\t2\t.\t-\t2\t.\n##FASTA\n>x\nGGACTCAT\n", &doc));
  OK (crpx_gff3_cds_new (doc, ids, 2, &cds));
  assert (!strcmp (cds, "ATGACC"));
  free (cds);
  crpx_gff3_free (doc);
}

/* Compare the full scan with a finite bound that visits every site. */
static void
test_batch (void)
{
  const char alphabet[] = "ACGTURYKMSWBDHVNX?-acgturykmswbdhvnx";
  enum { N = sizeof alphabet - 1 };
  char ref[N], rows[N][N];
  const char *queries[N];
  for (size_t i = 0; i < N; ++i) {
    ref[i] = alphabet[i];
    queries[i] = rows[i];
    for (size_t j = 0; j < N; ++j) rows[i][j] = alphabet[(j + i) % N];
  }
  crpx_execution_options plan = {4, 3};
  crpx_dna_score results[N], expected;
  crpx_status statuses[N];
  for (int policy = 0; policy <= CRPX_DNA_FRACTIONAL; ++policy)
    for (int gaps = 0; gaps <= 1; ++gaps) {
      OK (crpx_dna_compare_batch (ref, queries, N, N, policy, gaps, INFINITY, results, &plan, statuses));
      for (size_t i = 0; i < N; ++i) {
        OK (crpx_dna_compare (ref, queries[i], N, policy, gaps, N, &expected));
        assert (!statuses[i] && !results[i].exceeded && results[i].compared == expected.compared);
        assert (results[i].differences == expected.differences);
      }
    }
  rows[1][0] = 'T';
  rows[1][1] = (char)0xff;
  OK (crpx_dna_compare_batch (ref, queries, N, N, CRPX_DNA_EXACT, false, 0, results, &plan, statuses));
  assert (results[1].exceeded && results[1].compared == 1);
  assert (crpx_dna_compare_batch (ref, queries, N, N, CRPX_DNA_EXACT, false, INFINITY, results, &plan, statuses) ==
          CRPX_ERROR_PARSE);
  for (size_t i = 0; i < N; ++i) assert (statuses[i] == (i == 1 ? CRPX_ERROR_PARSE : CRPX_OK));
}

int
main (void)
{
  test_batch ();
  records ();
  test_patterns ();
  test_nexus ();
  test_nexus_partitions ();
  test_io ();
  puts ("alignments, patterns and sequence I/O: passed");
  return 0;
}
