/* SPDX-License-Identifier: MIT */
/* Convert aligned observations into ordinary discrete characters. The same masks drive
   likelihood, parsimony and ancestral reconstruction, regardless of the alphabet. */
#include "sequence_models.h"
#include "dna.h"
#include "affine.h"
#include "dna_internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Each table row describes one position within a character. Intersecting across
   positions avoids enumerating possible resolutions of ambiguous triplets. */
static crpx_status
aligned_masks (const crpx_alignment *a, size_t states, const uint64_t *lookup, size_t width, bool codon_gap,
               bool compact, crpx_character_data **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!a || !crpx_alignment_is_aligned (a) || !lookup || !states || states > 64 || crpx_alignment_sites (a) % width)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t taxa = crpx_alignment_taxa (a), sites = crpx_alignment_sites (a) / width;
  /* Some genetic codes have all 64 internal states. Absence then needs a second word. */
  size_t total = states + codon_gap, words = total > 64 ? 2 : 1;
  if (taxa > SIZE_MAX / sizeof (char *) || (sites && taxa > SIZE_MAX / sites / words / sizeof (uint64_t)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  const char **names = malloc (taxa * sizeof (*names));
  uint64_t *masks = sites ? malloc (taxa * sites * words * sizeof (*masks)) : NULL;
  crpx_status status = CRPX_OK;
  if (!names || (sites && !masks)) status = CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < taxa && !status; ++i) {
    names[i] = crpx_alignment_get_taxon_name (a, i);
    const unsigned char *s = (const unsigned char *)crpx_alignment_sequence (a, i);
    for (size_t j = 0; j < sites; ++j, s += width) {
      uint64_t mask = lookup[s[0]];
      bool absence = false;
      if (width == 3) {
        /* Only a full gap triplet denotes absence. Intersections reject partial gaps. */
        if (s[0] == '-' && s[1] == '-' && s[2] == '-') {
          absence = codon_gap;
          mask = codon_gap ? 0 : UINT64_MAX >> (64 - states);
        } else {
          mask &= lookup[256 + s[1]] & lookup[512 + s[2]];
          absence = codon_gap && s[0] == '?' && s[1] == '?' && s[2] == '?';
        }
      }
      if ((!mask && !absence) || (states < 64 && mask >> states)) {
        status = mask ? CRPX_ERROR_OUT_OF_RANGE : CRPX_ERROR_PARSE;
        break;
      }
      uint64_t *dest = masks + (j * taxa + i) * words;
      dest[0] = mask;
      if (words == 2) dest[1] = absence;
      else if (absence) dest[0] |= UINT64_C (1) << states;
    }
  }
  if (status == CRPX_ERROR_PARSE && width == 3)
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
        "Expected whole codons with a sense interpretation under the selected code or a full gap.");
  if (!status) status = crpx_character_data_new_from_mask_words (names, taxa, sites, total, masks, NULL, compact, out);
  free (masks);
  free (names);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_character_data_new_from_alignment_symbols (const crpx_alignment *alignment, size_t states,
                                                const uint64_t masks[256], bool compact, crpx_character_data **out)
{ return aligned_masks (alignment, states, masks, 1, false, compact, out); }

crpx_status
crpx_character_data_new_from_dna_alignment_with_gaps (const crpx_alignment *alignment, bool compact,
                                                      crpx_character_data **out)
{
  uint64_t masks[256];
  for (unsigned i = 0; i < 256; ++i) masks[i] = crpx_dna_symbol ((unsigned char)i);
  masks['?'] = 31;
  return aligned_masks (alignment, 5, masks, 1, false, compact, out);
}

crpx_status
crpx_alignment_find_gap_blocks (const crpx_alignment *alignment, size_t min_taxa, crpx_gap_block *blocks,
                                size_t capacity, size_t *count)
{
  if (!alignment || !count || !crpx_alignment_is_aligned (alignment) || !min_taxa ||
      min_taxa > crpx_alignment_taxa (alignment) || (!blocks && capacity))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const size_t taxa = crpx_alignment_taxa (alignment), sites = crpx_alignment_sites (alignment);
  size_t start = 0, found = 0;
  for (size_t j = 0; j < sites; ++j) {
    size_t gaps = 0;
    for (size_t i = 0; i < taxa && gaps < min_taxa; ++i) gaps += crpx_alignment_sequence (alignment, i)[j] == '-';
    if (gaps >= min_taxa) continue;
    /* start always follows the last excluded column. */
    if (start < j) {
      if (found < capacity) blocks[found] = (crpx_gap_block){start, j};
      ++found;
    }
    start = j + 1;
  }
  if (start < sites) {
    if (found < capacity) blocks[found] = (crpx_gap_block){start, sites};
    ++found;
  }
  *count = found;
  return CRPX_REPORT_STATUS (blocks && found > capacity ? CRPX_ERROR_OUT_OF_RANGE : CRPX_OK);
}

crpx_status
crpx_character_data_new_from_gap_blocks (const crpx_alignment *alignment, const crpx_gap_block *blocks, size_t count,
                                         crpx_gap_feature feature, size_t states, bool compact,
                                         crpx_character_data **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!alignment || !crpx_alignment_is_aligned (alignment) || (!blocks && count) || states < 2 ||
      (unsigned)feature > CRPX_GAP_RUNS)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const size_t taxa = crpx_alignment_taxa (alignment), sites = crpx_alignment_sites (alignment);
  if (taxa > SIZE_MAX / sizeof (char *) || (count && taxa > SIZE_MAX / count / sizeof (size_t)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (count > sites) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  for (size_t j = 0; j < count; ++j)
    if (blocks[j].start >= blocks[j].end || blocks[j].end > sites || (j && blocks[j - 1].end > blocks[j].start))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  const char **names = malloc (taxa * sizeof (*names));
  size_t *values = count ? malloc (taxa * count * sizeof (*values)) : NULL;
  crpx_status status = CRPX_OK;
  if (!names || (count && !values)) status = CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < taxa && !status; ++i) {
    names[i] = crpx_alignment_get_taxon_name (alignment, i);
    const char *s = crpx_alignment_sequence (alignment, i);
    for (size_t j = 0; j < count; ++j) {
      size_t value = 0;
      for (size_t t = blocks[j].start; t < blocks[j].end; ++t) {
        if (s[t] == '?') {
          value = SIZE_MAX;
          break;
        }
        if (s[t] != '-') continue;
        if (feature == CRPX_GAP_PRESENT) value = 1;
        else if (feature == CRPX_GAP_COLUMNS || t == blocks[j].start || s[t - 1] != '-') ++value;
      }
      if (value != SIZE_MAX && value >= states) {
        status = CRPX_ERROR_OUT_OF_RANGE;
        break;
      }
      values[j * taxa + i] = value;
    }
  }
  if (!status) status = crpx_character_data_new_from_states (names, taxa, count, states, values, NULL, compact, out);
  free (names);
  free (values);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
protein_data (const crpx_alignment *alignment, bool gap, bool compact, crpx_character_data **out)
{
  uint64_t masks[256] = {0};
  for (size_t i = 0; i < 20; ++i) masks[(unsigned char)CRPX_PROTEIN_ALPHABET[i]] = UINT64_C (1) << i;
  masks['B'] = masks['D'] | masks['N'];
  masks['Z'] = masks['E'] | masks['Q'];
  masks['J'] = masks['I'] | masks['L'];
  masks['X'] = (UINT64_C (1) << 20) - 1;
  masks['-'] = gap ? UINT64_C (1) << 20 : masks['X'];
  masks['?'] = masks['X'] | masks['-'];
  return aligned_masks (alignment, gap ? 21 : 20, masks, 1, false, compact, out);
}

crpx_status
crpx_character_data_new_from_protein_alignment (const crpx_alignment *alignment, bool compact,
                                                crpx_character_data **out)
{ return protein_data (alignment, false, compact, out); }

crpx_status
crpx_character_data_new_from_protein_alignment_with_gaps (const crpx_alignment *alignment, bool compact,
                                                          crpx_character_data **out)
{ return protein_data (alignment, true, compact, out); }

/* TCAG order is common to all tables. Keep state indices and amino acids together so
   observation masks and the nonsynonymous rate multiplier always use the same ordering. */
static const char triplets[64][4] = {
    "TTT", "TTC", "TTA", "TTG", "TCT", "TCC", "TCA", "TCG", "TAT", "TAC", "TAA", "TAG", "TGT", "TGC", "TGA", "TGG",
    "CTT", "CTC", "CTA", "CTG", "CCT", "CCC", "CCA", "CCG", "CAT", "CAC", "CAA", "CAG", "CGT", "CGC", "CGA", "CGG",
    "ATT", "ATC", "ATA", "ATG", "ACT", "ACC", "ACA", "ACG", "AAT", "AAC", "AAA", "AAG", "AGT", "AGC", "AGA", "AGG",
    "GTT", "GTC", "GTA", "GTG", "GCT", "GCC", "GCA", "GCG", "GAT", "GAC", "GAA", "GAG", "GGT", "GGC", "GGA", "GGG",
};

static crpx_status
codon_alphabet (unsigned table, const char **states, char *amino, size_t *count)
{
  crpx_genetic_code code;
  crpx_status status = crpx_genetic_code_get (table, &code);
  if (status) return status;
  size_t n = 0;
  for (unsigned i = 0; i < 64; ++i) {
    if (code.residues[i] == '*') continue;
    if (states) states[n] = triplets[i];
    if (amino) amino[n] = code.residues[i];
    ++n;
  }
  *count = n;
  return CRPX_OK;
}

crpx_status
crpx_codon_list_sense_triplets (unsigned table, const char **states, size_t *count)
{
  if (!count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return codon_alphabet (table, states, NULL, count);
}

const char *
crpx_codon_get_standard_triplet (size_t index)
{
  /* The standard code skips TAA and TAG together, then TGA. */
  if (index >= 61) return NULL;
  return triplets[index + (index >= 10 ? 2 : 0) + (index >= 12)];
}

crpx_status
crpx_character_data_new_from_codon_alignment_with_code (const crpx_alignment *a, unsigned table, bool gap, bool compact,
                                                        crpx_character_data **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  const char *codons[64];
  size_t n;
  crpx_status status = crpx_codon_list_sense_triplets (table, codons, &n);
  if (status) return status;
  uint64_t masks[3 * 256] = {0};
  for (unsigned c = 0; c < 256; ++c) {
    unsigned bases = crpx_dna_symbol ((unsigned char)c);
    if (!bases || bases == 16) continue;
    if (bases == 32) bases = 15;
    for (size_t state = 0; state < n; ++state)
      for (unsigned p = 0; p < 3; ++p)
        if (bases & crpx_dna_symbol ((unsigned char)codons[state][p])) masks[p * 256 + c] |= UINT64_C (1) << state;
  }
  return aligned_masks (a, n, masks, 3, gap, compact, out);
}

crpx_status
crpx_character_data_new_from_codon_alignment (const crpx_alignment *a, bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_codon_alignment_with_code (a, 1, false, compact, out); }

crpx_status
crpx_character_data_new_from_codon_alignment_with_gaps (const crpx_alignment *a, bool compact,
                                                        crpx_character_data **out)
{ return crpx_character_data_new_from_codon_alignment_with_code (a, 1, true, compact, out); }

crpx_status
crpx_substitution_model_new_gy94 (double kappa, double omega, const double *frequencies, crpx_substitution_model **out)
{ return crpx_substitution_model_new_gy94_with_code (1, kappa, omega, frequencies, frequencies ? 61 : 0, out); }

crpx_status
crpx_substitution_model_new_gy94_with_code (unsigned table, double kappa, double omega, const double *frequencies,
                                            size_t count, crpx_substitution_model **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!isfinite (kappa) || !(kappa > 0) || !isfinite (omega) || omega < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double rates[64 * 63 / 2], equal[64];
  char amino[64];
  const char *codons[64];
  size_t n;
  crpx_status status = codon_alphabet (table, codons, amino, &n);
  if (status) return status;
  if (count != (frequencies ? n : 0)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t pos = 0;
  for (size_t i = 0; i < n; ++i) {
    equal[i] = 1;
    const char *a = codons[i];
    for (size_t j = i + 1; j < n; ++j) {
      const char *b = codons[j];
      unsigned differences = 0, pair = 0;
      for (unsigned t = 0; t < 3; ++t) {
        if (a[t] == b[t]) continue;
        ++differences;
        pair = crpx_dna_symbol ((unsigned char)a[t]) | crpx_dna_symbol ((unsigned char)b[t]);
      }
      /* A/G and C/T are transitions. A multi-base jump has instantaneous rate zero. */
      double rate = differences == 1 ? ((pair == 5 || pair == 10) ? kappa : 1) : 0;
      if (amino[i] != amino[j]) rate *= omega;
      if (!isfinite (rate)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
      rates[pos++] = rate;
    }
  }
  return crpx_substitution_model_new_from_exchangeabilities (n, frequencies ? frequencies : equal, rates, out);
}

/* Published numerical parameter estimates. Each row stores the 20 stationary weights followed
   by the 190 unordered exchangeabilities in packed upper-triangle order. See docs/sequences.md
   for original papers, precision, conversions from the reference tables and checks. */
crpx_status
crpx_substitution_model_new_protein (crpx_protein_matrix matrix, const double *frequencies,
                                     crpx_substitution_model **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  /* clang-format off */
  static const double parameters[][210] = {
    [CRPX_PROTEIN_LG] = {
      0.07906592, 0.05594094, 0.04197696, 0.05305195, 0.01293699, 0.04076696, 0.07158593, 0.05733694, 0.02235498,
      0.06215694, 0.0990809, 0.06459994, 0.02295098, 0.04230196, 0.04403996, 0.06119694, 0.05328695, 0.01206599,
      0.03415497, 0.06914693,
      0.425093, 0.276818, 0.395144, 2.489084, 0.969894, 1.038545, 2.06604, 0.358858, 0.14983, 0.395337, 0.536518,
      1.124035, 0.253701, 1.177651, 4.727182, 2.139501, 0.180717, 0.218959, 2.54787, 0.751878, 0.123954, 0.534551,
      2.807908, 0.36397, 0.390192, 2.426601, 0.126991, 0.301848, 6.326067, 0.484133, 0.052722, 0.332533, 0.858151,
      0.578987, 0.593607, 0.31444, 0.170887, 5.076149, 0.528768, 1.695752, 0.541712, 1.437645, 4.509238, 0.191503,
      0.068427, 2.145078, 0.371004, 0.089525, 0.161787, 4.008358, 2.000679, 0.045376, 0.612025, 0.083688,
      0.062556, 0.523386, 5.24387, 0.844926, 0.927114, 0.01069, 0.015076, 0.282959, 0.025548, 0.017416, 0.394456,
      1.240275, 0.42586, 0.02989, 0.135107, 0.037967, 0.084808, 0.003499, 0.569265, 0.640543, 0.320627, 0.594007,
      0.013266, 0.89368, 1.105251, 0.075382, 2.784478, 1.14348, 0.670128, 1.165532, 1.959291, 4.128591, 0.267959,
      4.813505, 0.072854, 0.582457, 3.234294, 1.672569, 0.035855, 0.624294, 1.223828, 1.080136, 0.236199,
      0.257336, 0.210332, 0.348847, 0.423881, 0.044265, 0.069673, 1.807177, 0.173735, 0.018811, 0.419409,
      0.611973, 0.604545, 0.077852, 0.120037, 0.245034, 0.311484, 0.008705, 0.044261, 0.296636, 0.139538,
      0.089586, 0.196961, 1.73999, 0.129836, 0.268491, 0.054679, 0.076701, 0.108882, 0.366317, 0.697264, 0.442472,
      0.682139, 0.508851, 0.990012, 0.584262, 0.597054, 5.306834, 0.119013, 4.145067, 0.159069, 4.273607,
      1.112727, 0.078281, 0.064105, 1.033739, 0.11166, 0.232523, 10.649107, 0.1375, 6.312358, 2.592692, 0.24906,
      0.182287, 0.302936, 0.619632, 0.299648, 1.702745, 0.656604, 0.023918, 0.390322, 0.748683, 1.136863,
      0.049906, 0.131932, 0.185202, 1.798853, 0.099849, 0.34696, 2.020366, 0.696175, 0.481306, 1.898718, 0.094464,
      0.361819, 0.165001, 2.457121, 7.803902, 0.654683, 1.338132, 0.571468, 0.095131, 0.089613, 0.296501,
      6.472279, 0.248862, 0.400547, 0.098369, 0.140825, 0.245841, 2.188158, 3.151815, 0.18951, 0.249313,
    },
    [CRPX_PROTEIN_WAG] = {
      0.08662791, 0.043972, 0.0390894, 0.05704511, 0.0193078, 0.0367281, 0.05805891, 0.08325181, 0.0244313,
      0.048466, 0.08620901, 0.06202861, 0.0195027, 0.0384319, 0.0457631, 0.06951791, 0.06101271, 0.0143859,
      0.0352742, 0.07089561,
      55.1571, 50.9848, 73.8998, 102.704, 90.8598, 158.285, 141.672, 31.6954, 19.3335, 39.7915, 90.6265, 89.3496,
      21.0494, 143.855, 337.079, 212.111, 11.3133, 24.0735, 200.601, 63.5346, 14.7304, 52.8191, 303.55, 43.9157,
      58.4665, 213.715, 18.6979, 49.7671, 535.142, 68.3162, 10.2711, 67.9489, 122.419, 55.4413, 116.392, 38.1533,
      25.1849, 542.942, 26.5256, 154.364, 94.7198, 112.556, 395.629, 55.4236, 13.1528, 301.201, 19.8221, 9.61621,
      19.5081, 397.423, 203.006, 7.19167, 108.6, 19.6246, 3.02949, 61.6783, 617.416, 86.5584, 93.0676, 3.9437,
      8.48047, 47.9855, 10.3754, 4.67304, 42.3984, 107.176, 37.4866, 12.9767, 32.5711, 15.2335, 9.88179, 2.1352,
      30.6674, 24.8972, 17.0135, 38.4287, 7.40339, 39.0482, 39.802, 10.9404, 140.766, 51.2984, 71.707, 54.3833,
      100.214, 546.947, 33.0052, 429.411, 11.3917, 86.9489, 389.49, 154.526, 9.99208, 93.3372, 102.887, 85.7928,
      21.5737, 22.771, 30.1281, 56.7717, 57.0025, 12.7395, 15.4263, 258.443, 31.5124, 8.11339, 68.2355, 70.4939,
      82.2765, 15.6557, 19.6303, 58.8731, 24.941, 3.04501, 6.13037, 37.3558, 17.41, 4.9931, 24.357, 134.182,
      22.5833, 33.6983, 10.3604, 18.7247, 13.819, 49.9462, 89.0432, 40.4141, 67.9371, 69.6198, 74.0169, 47.3307,
      26.2569, 387.344, 11.8358, 317.097, 32.3832, 425.746, 105.947, 9.99288, 31.944, 145.816, 21.2483, 42.017,
      782.13, 25.7555, 485.402, 211.517, 41.5844, 34.4739, 32.6622, 66.5309, 39.8618, 180.034, 93.4276, 8.8836,
      55.6896, 96.713, 138.698, 13.7505, 13.3264, 30.5434, 119.063, 17.1329, 49.3905, 151.612, 51.5706, 42.8437,
      205.845, 16.1444, 54.5931, 17.1903, 152.964, 645.428, 64.9892, 161.328, 79.5384, 13.9405, 21.6046, 31.4887,
      437.802, 52.3742, 78.6993, 23.2739, 11.0864, 29.1148, 138.823, 248.539, 36.5369, 31.473,
    },
  };
  /* clang-format on */
  if ((unsigned)matrix < sizeof parameters / sizeof *parameters) {
    const double *row = parameters[matrix];
    return crpx_substitution_model_new_from_exchangeabilities (20, frequencies ? frequencies : row, row + 20, out);
  }
  static const char *const files[] = {
      [CRPX_PROTEIN_JTT] = "JTT.dat",
      [CRPX_PROTEIN_DAYHOFF] = "DAYHOFF.dat",
      [CRPX_PROTEIN_VT] = "VT.dat",
      [CRPX_PROTEIN_MTREV24] = "MTREV24.dat",
      [CRPX_PROTEIN_Q_PFAM] = "Q.PFAM.dat",
      [CRPX_PROTEIN_Q_PFAM_GB] = "Q.PFAM_GB.dat",
      [CRPX_PROTEIN_Q_LG] = "Q.LG.dat",
      [CRPX_PROTEIN_Q_BIRD] = "Q.BIRD.dat",
      [CRPX_PROTEIN_Q_INSECT] = "Q.INSECT.dat",
      [CRPX_PROTEIN_Q_MAMMAL] = "Q.MAMMAL.dat",
      [CRPX_PROTEIN_Q_PLANT] = "Q.PLANT.dat",
      [CRPX_PROTEIN_Q_YEAST] = "Q.YEAST.dat",
  };
  if ((unsigned)matrix >= sizeof files / sizeof *files || !files[matrix])
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const char *dir = crpx_matrix_get_data_directory ();
  size_t length = strlen (dir) + strlen (files[matrix]) + 2;
  char *path = malloc (length);
  if (!path) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  snprintf (path, length, "%s/%s", dir, files[matrix]);
  crpx_status status = crpx_substitution_model_read_paml (path, 20, frequencies, out);
  free (path);
  return status;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_substitution_model_gy94_code (unsigned table, double kappa, double omega, const double *frequencies, size_t count,
                                   crpx_substitution_model **out)
{ return crpx_substitution_model_new_gy94_with_code (table, kappa, omega, frequencies, count, out); }

crpx_status
crpx_codon_states (unsigned table, const char **states, size_t *count)
{ return crpx_codon_list_sense_triplets (table, states, count); }

const char *
crpx_codon_state (size_t index)
{ return crpx_codon_get_standard_triplet (index); }

crpx_status
crpx_alignment_gap_blocks (const crpx_alignment *alignment, size_t min_taxa, crpx_gap_block *blocks, size_t capacity,
                           size_t *count)
{ return crpx_alignment_find_gap_blocks (alignment, min_taxa, blocks, capacity, count); }

crpx_status
crpx_character_data_from_alignment_symbols (const crpx_alignment *alignment, size_t states, const uint64_t masks[256],
                                            bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_alignment_symbols (alignment, states, masks, compact, out); }

crpx_status
crpx_character_data_from_alignment_dna_gap (const crpx_alignment *alignment, bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_dna_alignment_with_gaps (alignment, compact, out); }

crpx_status
crpx_character_data_from_gap_blocks (const crpx_alignment *alignment, const crpx_gap_block *blocks, size_t count,
                                     crpx_gap_feature feature, size_t states, bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_gap_blocks (alignment, blocks, count, feature, states, compact, out); }

crpx_status
crpx_character_data_from_alignment_protein (const crpx_alignment *alignment, bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_protein_alignment (alignment, compact, out); }

crpx_status
crpx_character_data_from_alignment_protein_gap (const crpx_alignment *alignment, bool compact,
                                                crpx_character_data **out)
{ return crpx_character_data_new_from_protein_alignment_with_gaps (alignment, compact, out); }

crpx_status
crpx_character_data_from_alignment_codons_code (const crpx_alignment *alignment, unsigned table, bool gap, bool compact,
                                                crpx_character_data **out)
{ return crpx_character_data_new_from_codon_alignment_with_code (alignment, table, gap, compact, out); }

crpx_status
crpx_character_data_from_alignment_codons (const crpx_alignment *alignment, bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_codon_alignment (alignment, compact, out); }

crpx_status
crpx_character_data_from_alignment_codons_gap (const crpx_alignment *alignment, bool compact, crpx_character_data **out)
{ return crpx_character_data_new_from_codon_alignment_with_gaps (alignment, compact, out); }

crpx_status
crpx_substitution_model_gy94 (double kappa, double omega, const double *frequencies, crpx_substitution_model **out)
{ return crpx_substitution_model_new_gy94 (kappa, omega, frequencies, out); }

crpx_status
crpx_substitution_model_protein (crpx_protein_matrix matrix, const double *frequencies, crpx_substitution_model **out)
{ return crpx_substitution_model_new_protein (matrix, frequencies, out); }
