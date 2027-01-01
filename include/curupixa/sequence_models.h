/* SPDX-License-Identifier: MIT */
/*! \file sequence_models.h
   \brief Map aligned symbols and intervals onto discrete characters and construct matching substitution models.
   Link curupixa::phylogenetics. Constructors copy inputs and set out to NULL on failure. Release each
   character matrix with crpx_character_data_free() and each model with crpx_substitution_model_free(). */
#ifndef CURUPIXA_SEQUENCE_MODELS_H
#define CURUPIXA_SEQUENCE_MODELS_H
#include "character_data.h"
#include "substitution_model.h"
/* Tree edge durations retain observed values. Missing durations receive one per biological edge
   with a warning. Model-specific positive-variance and non-negative-length requirements still apply. */
#ifdef __cplusplus
extern "C" {
#endif

/*! Map each uppercased alignment byte to a state mask, with bit i representing state i.
   Use 1..64 states. A zero mask rejects that symbol. For unknowns allow every valid bit.
   All alignment adapters require equal row lengths. compact merges identical columns. */
crpx_status crpx_character_data_new_from_alignment_symbols (const crpx_alignment *alignment, size_t states,
                                                            const uint64_t masks[256], bool compact,
                                                            crpx_character_data **out);
/*! Five states A,C,G,T,gap. IUPAC symbols including N and X allow bases only. '?' allows all five.
   Use crpx_character_data_new_from_dna_alignment() for the usual four states with gaps unknown. */
crpx_status crpx_character_data_new_from_dna_alignment_with_gaps (const crpx_alignment *alignment, bool compact,
                                                                  crpx_character_data **out);

typedef struct {
  size_t start, end; /**< Zero-based half-open interval of original alignment columns. */
} crpx_gap_block;
typedef enum { CRPX_GAP_PRESENT, CRPX_GAP_COLUMNS, CRPX_GAP_RUNS } crpx_gap_feature;
/*! Find maximal consecutive columns with '-' in at least min_taxa rows (1..taxa).
   Pass NULL and capacity=0 to measure. Otherwise supply capacity blocks. On insufficient space
   writes the first capacity blocks, sets count to the full requirement and returns OUT_OF_RANGE. */
crpx_status crpx_alignment_find_gap_blocks (const crpx_alignment *alignment, size_t min_taxa, crpx_gap_block *blocks,
                                            size_t capacity, size_t *count);
/*! One character per ordered, disjoint, nonempty block. Count presence (0/1), columns with '-'
   or maximal '-' runs within each row and interval. A '?' anywhere makes that observation unknown.
   Supply states >= 2. Counts >= states return OUT_OF_RANGE. Region boundaries split runs. */
crpx_status crpx_character_data_new_from_gap_blocks (const crpx_alignment *alignment, const crpx_gap_block *blocks,
                                                     size_t count, crpx_gap_feature feature, size_t states,
                                                     bool compact, crpx_character_data **out);

typedef struct crpx_poisson_indel_workspace crpx_poisson_indel_workspace;
typedef struct {
  double log_likelihood;   /**< Natural log probability of the ordered alignment, including its length. */
  double expected_columns; /**< Mean number of visible columns under this model. */
} crpx_poisson_indel_result;
/*! Allocate mutable scratch once per worker. Reuse with different data, models and trees. */
crpx_status crpx_poisson_indel_workspace_new (crpx_poisson_indel_workspace **out);
void crpx_poisson_indel_workspace_free (crpx_poisson_indel_workspace *workspace);
/*! Score a fixed alignment under the stationary Poisson indel process (Bouchard-Côté & Jordan, 2013).
   Supply a reversible model with a K-state rate matrix and K+1 character states, with absence last. For DNA
   use crpx_character_data_new_from_dna_alignment_with_gaps() with a four-state substitution model.
   Each positive-weight column needs a tip with zero absence weight. Weights count columns.
   Accept rooted or unrooted trees and multifurcations. Each edge needs a finite nonnegative
   length. Positive finite insertion and per-character deletion rates use the same time unit as Q.
   Inputs are borrowed. Result changes only on success. Impossible patterns give -INFINITY. */
crpx_status crpx_poisson_indel_evaluate_likelihood (const crpx_tree *tree, const crpx_character_data *alignment,
                                                    const crpx_substitution_model *model, double insertion_rate,
                                                    double deletion_rate, crpx_poisson_indel_workspace *workspace,
                                                    crpx_poisson_indel_result *result);

#define CRPX_PROTEIN_ALPHABET "ARNDCQEGHILKMFPSTWYV"
typedef enum {
  CRPX_PROTEIN_LG,
  CRPX_PROTEIN_WAG,
  CRPX_PROTEIN_JTT,
  CRPX_PROTEIN_DAYHOFF,
  CRPX_PROTEIN_VT,
  CRPX_PROTEIN_MTREV24,
  CRPX_PROTEIN_Q_PFAM,
  CRPX_PROTEIN_Q_PFAM_GB,
  CRPX_PROTEIN_Q_LG,
  CRPX_PROTEIN_Q_BIRD,
  CRPX_PROTEIN_Q_INSECT,
  CRPX_PROTEIN_Q_MAMMAL,
  CRPX_PROTEIN_Q_PLANT,
  CRPX_PROTEIN_Q_YEAST
} crpx_protein_matrix;
/*! Use CRPX_PROTEIN_ALPHABET order. B=D/N, Z=E/Q, J=I/L. X, '?' and '-' allow every residue.
   Other symbols, including stops, are invalid. */
crpx_status crpx_character_data_new_from_protein_alignment (const crpx_alignment *alignment, bool compact,
                                                            crpx_character_data **out);
/*! Append absence to the protein alphabet. '-' permits only absence, '?' allows every state
   and X permits only the 20 residues. Use these observations with a 20-state Poisson indel process. */
crpx_status crpx_character_data_new_from_protein_alignment_with_gaps (const crpx_alignment *alignment, bool compact,
                                                                      crpx_character_data **out);
/*! Empirical exchangeabilities. frequencies=NULL selects the published frequencies. Otherwise supply
   20 positive weights in CRPX_PROTEIN_ALPHABET order. Lengths are expected changes per residue.
   LG and WAG are built in. Other models load a .dat file in crpx_matrix_get_data_directory() on each
   construction. A missing file returns IO. Reuse the immutable model for repeated evaluations. */
crpx_status crpx_substitution_model_new_protein (crpx_protein_matrix matrix, const double *frequencies,
                                                 crpx_substitution_model **out);

/*! NCBI code by number. Enumerate internal sense codons in TCAG order. *count is 60..64.
   Optional states receives up to 64 borrowed static triplet strings. Dual-use stops have
   their internal amino acid meaning. Use the same table for all three calls. */
crpx_status crpx_codon_list_sense_triplets (unsigned table, const char **states, size_t *count);
/*! Apply the ambiguity rules below with the chosen alphabet. With gap=true append absence
   as state *count. Only '---' and '???' permit absence. */
crpx_status crpx_character_data_new_from_codon_alignment_with_code (const crpx_alignment *alignment, unsigned table,
                                                                    bool gap, bool compact, crpx_character_data **out);
/*! GY94 on the chosen internal sense codons. Supply NULL and zero for equal weights or
   exactly the number of positive weights returned by crpx_codon_list_sense_triplets(). */
crpx_status crpx_substitution_model_new_gy94_with_code (unsigned table, double kappa, double omega,
                                                        const double *frequencies, size_t count,
                                                        crpx_substitution_model **out);

/*! Standard genetic code. State indices 0..60 enumerate triplets in TCAG order skipping stops.
   Returns a static three-letter string or NULL outside that range. */
const char *crpx_codon_get_standard_triplet (size_t index);
/*! Require complete aligned triplets. '---' is unknown. Expand IUPAC and '?' to compatible sense
   codons. Partial gaps and triplets with only stop interpretations return PARSE. */
crpx_status crpx_character_data_new_from_codon_alignment (const crpx_alignment *alignment, bool compact,
                                                          crpx_character_data **out);
/*! Append absence to the 61 sense codons. A full gap triplet permits only absence.
   Three question marks allow all 62 states. NNN permits the 61 sense codons only. */
crpx_status crpx_character_data_new_from_codon_alignment_with_gaps (const crpx_alignment *alignment, bool compact,
                                                                    crpx_character_data **out);
/*! Goldman-Yang type single-nucleotide model. Positive transition multiplier kappa and nonnegative
   nonsynonymous multiplier omega. frequencies gives 61 positive weights in crpx_codon_get_standard_triplet() order,
   or NULL for equal frequencies. Lengths are expected changes per codon. */
crpx_status crpx_substitution_model_new_gy94 (double kappa, double omega, const double *frequencies,
                                              crpx_substitution_model **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_substitution_model_gy94_code (unsigned table, double kappa, double omega, const double *frequencies,
                                               size_t count, crpx_substitution_model **out);
crpx_status crpx_codon_states (unsigned table, const char **states, size_t *count);
const char *crpx_codon_state (size_t index);
crpx_status crpx_alignment_gap_blocks (const crpx_alignment *alignment, size_t min_taxa, crpx_gap_block *blocks,
                                       size_t capacity, size_t *count);
crpx_status crpx_character_data_from_alignment_symbols (const crpx_alignment *alignment, size_t states,
                                                        const uint64_t masks[256], bool compact,
                                                        crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_dna_gap (const crpx_alignment *alignment, bool compact,
                                                        crpx_character_data **out);
crpx_status crpx_character_data_from_gap_blocks (const crpx_alignment *alignment, const crpx_gap_block *blocks,
                                                 size_t count, crpx_gap_feature feature, size_t states, bool compact,
                                                 crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_protein (const crpx_alignment *alignment, bool compact,
                                                        crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_protein_gap (const crpx_alignment *alignment, bool compact,
                                                            crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_codons_code (const crpx_alignment *alignment, unsigned table, bool gap,
                                                            bool compact, crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_codons (const crpx_alignment *alignment, bool compact,
                                                       crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_codons_gap (const crpx_alignment *alignment, bool compact,
                                                           crpx_character_data **out);
crpx_status crpx_poisson_indel_evaluate (const crpx_tree *tree, const crpx_character_data *alignment,
                                         const crpx_substitution_model *model, double insertion_rate,
                                         double deletion_rate, crpx_poisson_indel_workspace *workspace,
                                         crpx_poisson_indel_result *result);
crpx_status crpx_substitution_model_gy94 (double kappa, double omega, const double *frequencies,
                                          crpx_substitution_model **out);
crpx_status crpx_substitution_model_protein (crpx_protein_matrix matrix, const double *frequencies,
                                             crpx_substitution_model **out);

#ifdef __cplusplus
}
#endif
#endif
