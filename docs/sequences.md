# Sequences, annotations and files

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

For large FASTA or FASTQ files, [read one record at a time](#streaming-records). Read a complete alignment for site patterns and distances, an annotation for genomic intervals, or [a byte sequence for indexing](files.md#substring-and-edit-distance). For trees in NEXUS use [newick_space.h](trees.md#newick-and-nexus).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Stream FASTA or FASTQ](#streaming-records) | [sequence_io.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_io.h) | `crpx_sequence_reader_next()` |
| [Compare and translate IUPAC DNA](#iupac-comparison-and-translation) | [dna.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dna.h) | `crpx_dna_compare()`, `crpx_dna_translate()`, [NCBI codes](#choosing-a-genetic-code) · `crpx_dna_translate_with_ncbi_code()` |
| [Read FASTA and NEXUS](#alignments) | [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h), [nexus_common.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/nexus_common.h) | `crpx_alignment_read()`, `crpx_alignment_new_from_text()` |
| [Calculate DNA distances](#alignments) | [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h) | `crpx_alignment_compute_pairwise_distance()`, `crpx_alignment_compute_distance_matrix()` |
| [Proteins, codons and gaps](#sequence-models) · [Poisson indels](#poisson-indel-process) | [sequence_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h) | `crpx_substitution_model_new_protein()`, `crpx_substitution_model_new_gy94()`, `crpx_alignment_find_gap_blocks()`, `crpx_poisson_indel_evaluate_likelihood()` |
| [Read or save a reversible model](#paml-matrix-files) | [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_read_paml()`, `crpx_substitution_model_write_paml()` |
| [Choose a codon alphabet](#codon-model) | [sequence_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h) | `crpx_codon_list_sense_triplets()`, `crpx_character_data_new_from_codon_alignment_with_code()`, `crpx_substitution_model_new_gy94_with_code()` |
| [Read GFF3 or compressed streams](#gff3-annotations-and-compressed-input) | [gff3_format.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gff3_format.h), [file_compression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/file_compression.h) | `crpx_gff3_read()`, `crpx_gff3_query()`, `crpx_file_open()` |
| [Enumerate k-mers and hash windows](#rolling-sequence-hashes) | [kmerhash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/kmerhash.h), [rolling_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h), [sequence_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_hash.h) | `crpx_kmer_iterator_new()`, `crpx_rolling_hash_new()`, `crpx_sequence_hash_new()` |

## Streaming records

Open a [Core stream](files.md) in read mode. The reader borrows it exclusively and reuses storage proportional to the longest record. Copy fields before passing them to asynchronous workers. The independently implemented reader uses the buffered record approach of [Heng Li’s kseq.h](https://github.com/attractivechaos/klib/blob/master/kseq.h). The parser accepts wrapped sequences and wrapped printable FASTQ qualities, including lines beginning with @ or +. Blank lines, missing identifiers, empty sequences and mismatched quality lengths give `CRPX_ERROR_PARSE`. FASTA records have a `NULL` quality pointer. Stop reading after any error. Free the reader before closing the stream. Reading takes linear time in the input size.

```c
#include <curupixa/phylogenetics.h>

crpx_status count_bases (crpx_file *input, size_t *total)
{
  crpx_sequence_reader *reader;
  crpx_sequence_record record;
  crpx_status s = crpx_sequence_reader_new (input, &reader);
  if (s) return s;
  *total = 0;
  while ((s = crpx_sequence_reader_next (reader, &record)) == CRPX_OK) {
    /* Each view expires on the next call. */
    if (record.length > SIZE_MAX - *total) { s = CRPX_ERROR_OVERFLOW; break; }
    *total += record.length;
  }
  crpx_sequence_reader_free (reader);
  return s == CRPX_ERROR_NOT_FOUND ? CRPX_OK : s;
}
```

## IUPAC comparison and translation

DNA ambiguity codes specify sets of permitted bases according to the International Union of Pure and Applied Chemistry (IUPAC). For four-state DNA likelihood and parsimony, obtain a mask for each symbol with `crpx_dna_state_mask()`. N, X, ? and gaps allow all four bases there. For explicit absence use [gap observations](#gap-observations). The proportion of differences and the Jukes–Cantor (JC69) and Kimura two-parameter (K2P) distances exclude ambiguous pairs. Exact k-mer and DNA rolling windows restart after ambiguity. The general polynomial byte hash and split-rotation sequence hash use different recurrences from the historical biomcmc-lib salted rotation. Rebuild stored hashes when changing algorithms.

`crpx_dna_compare()` compares two equal-length sequences in linear time. Letter case is immaterial and U is equivalent to T. For an ambiguity such as R (A or G) compared with A, the mismatch depends on the policy.

| Policy | Mismatch rule for permitted sets $A,B$ | R against A |
| --- | --- | --- |
| `CRPX_DNA_EXACT` | Count one when the two sets differ | 1 |
| `CRPX_DNA_COMPATIBLE` | Count one when the sets are disjoint | 0 |
| `CRPX_DNA_DELETE_AMBIGUOUS` | Skip sites with multiple possibilities in either row | Omitted |
| `CRPX_DNA_FRACTIONAL` | Compute the expected mismatch under independent uniform choices from each set, $1-\frac{\lvert A\cap B\rvert}{\lvert A\rvert\lvert B\rvert}$. | 0.5 |

A site is skipped if either sequence has a question mark there. A gap also excludes that site unless `gaps_as_state` is true. If `exceeded` is true, `differences` and `compared` describe only the sites visited before stopping. For packed unambiguous words use `crpx_dna_packed_distance()` to count differing two-bit pairs in a machine word.

Use `crpx_dna_compare_batch()` for a single reference against $q$ equal-length rows. Supply $q$ scores in input order and an optional status per row. With `INFINITY` as the bound, the integer policies accumulate counts over the entire row. A finite bound preserves the exact prefix up to and including the first excess difference. A malformed symbol beyond that prefix remains unread. Each row takes at most $O(L)$ work and constant scratch for $L$ sites. The [batch scheduler](parallelism.md) groups short rows.

For repeated scans, `crpx_dna_queries_new()` copies $q$ aligned rows of length $L$ and partitions sites by equality of masks in $O(qL)$ time and space. Share this index read-only. Each `crpx_dna_queries_compare()` call writes $q$ caller-owned scores, evaluating shared columns once and $v$ variable columns per row in $O(L+q(v+1))$ time. With a finite stopping bound, shared columns are compared first, so a partial count may cover different sites from a left-to-right scan. Release the index with `crpx_dna_queries_free()`.

```c
#include <curupixa/phylogenetics.h>
#include <string.h>

int main (void)
{
  /* GCN encodes alanine for every third base. Reserve room for a terminator. */
  char peptide[4];
  crpx_status s = crpx_dna_translate ("ATGGCNTAA", 9, 0, false, NULL, peptide);
  return s != CRPX_OK || strcmp (peptide, "MA*") != 0;
}
```

Use `crpx_dna_reverse_complement()` with a separate buffer of `length+1` bytes. For `crpx_dna_translate()` reserve `length/3 + 1` bytes using integer division. Choose either strand and a frame from 0 to 2 counted from its 5′ end. Translation omits an incomplete final codon. Gaps and question marks are invalid. A codon with several possible products yields X. Supply a 64-character TCAG-ordered table to change genetic code. Translation takes linear time and constant scratch space.

For a spliced coding sequence (CDS) pass the indices of its segments in transcription order to `crpx_gff3_cds_new()`. Select one transcript using the Parent attributes. Provide embedded or attached sequence data. The function checks intervals, strand and phases, trims the initial phase and keeps bases completing codons at later junctions. Free the joined coding sequence with `free()`.

### Choosing a genetic code

Pass the NCBI translation table number to `crpx_dna_translate_with_ncbi_code()`. The genetic code for an annotated coding sequence is often recorded under `transl_table`. Table 11 illustrates why the first codon matters. In this bacterial example, GTG at the beginning of a complete coding sequence translates to methionine. Internal GTG translates to valine.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main(void)
{
  char whole[4], fragment[4]; /* Three residues including the stop, plus NUL. */
  const char *dna = "GTGGTGTAA";
  crpx_status s = crpx_dna_translate_with_ncbi_code(dna, 9, 0, false, 11, true, whole);
  if (!s) s = crpx_dna_translate_with_ncbi_code(dna, 9, 0, false, 11, false, fragment);
  if (!s) printf("%s %s\n", whole, fragment);
  return s != CRPX_OK;
}
```

The result is `MV* VV*`. With `complete_cds=true`, the selected strand after the frame offset must contain a whole number of codons, a valid initiator and a terminal stop. Every resolution of an ambiguous start or end must satisfy the corresponding condition. An unambiguous internal stop gives `CRPX_ERROR_PARSE`. Mixed internal translations give X. Use the output only on success. For fragments and codon alignments, the internal interpretation applies throughout. Tables 27, 28 and 31 have triplets with both a sense and a termination role. Only an explicitly complete end invokes their termination role.

| NCBI table | Examples and distinguishing features |
| --- | --- |
| 1, 11 | Standard and bacterial, archaeal and plant plastid codes. Same internal residues, different allowed starts |
| 4, 25, 34 | Mycoplasma/Spiroplasma and some mitochondria (TGA to W), candidate division SR1 and Gracilibacteria (TGA to G), alternative archaeal (TAG to pyrrolysine O) |
| 2, 3, 5, 9, 13, 14, 21–24, 33 | Additional mitochondrial codes |
| 6, 10, 12, 15, 16, 26–32 | Alternative nuclear and plastid codes |

Use `crpx_genetic_code_get(table, &code)` to inspect the assignments. The output is a caller-owned `crpx_genetic_code`. For bases numbered T=0, C=1, A=2, G=3, triplet $(i,j,k)$ has index $16i+4j+k$. Look up its internal amino acid in `code.residues` and its initiation and termination flags in the corresponding bits of `code.starts` and `code.stops`. An unsupported number gives `CRPX_ERROR_NOT_FOUND`. Translation uses linear time and constant scratch. The 20-state empirical protein models require an explicit decision about residues outside their alphabet, including O.

## Alignments

Use `crpx_alignment_read(path, true, &alignment)` for FASTA or a NEXUS DNA, RNA or nucleotide matrix. For text already in memory use `crpx_alignment_new_from_text()`. The NEXUS parser accepts labelled interleaved rows and sequential rows. To start with arrays of unique names and sequences, call `crpx_alignment_new()`.

With the compaction argument set to `true`, all rows must have equal length. Use `false` to accept FASTA records of different lengths. Check `crpx_alignment_is_aligned()` before treating records as columns. Use `crpx_alignment_find_taxon()` to find a row by name and `crpx_alignment_get_taxon_name()` to look up the name by row. `crpx_alignment_taxa()` counts rows and `crpx_alignment_sequence()` gives the symbols in one row. Names and sequences belong to the alignment until `crpx_alignment_free()`. Export with `crpx_alignment_write_fasta()`.

For aligned rows, `crpx_alignment_sites()` counts the original columns and `crpx_alignment_patterns()` counts the stored patterns. With compaction enabled, `crpx_alignment_get_site_pattern_indices()` maps each original column to a distinct pattern of symbols across taxa. `crpx_alignment_pattern_weights()` gives their multiplicities. Read symbol $(p,i)$ at `crpx_alignment_get_pattern_symbols(alignment)[p * taxa + i]`, where $p$ is the pattern index and $i$ the row index.

For [likelihood](characters.md), `crpx_character_data_new_from_dna_alignment()` converts DNA ambiguity into observation weights. To encode a single row, supply four doubles per pattern to `crpx_alignment_encode_dna_tip_states()`. Each allowed base receives one in A, C, G, T order. For instance R gives `{1, 0, 1, 0}`.

For pairwise distances only positions at which both symbols are unambiguous A, C, G, T or U count. Repeated patterns count with their multiplicities.

```c
#include <curupixa/phylogenetics.h>

crpx_status sequence_difference (double *distance, size_t *used)
{
  crpx_alignment *alignment = NULL;
  /* Site 5 is missing in B. One of the four comparable sites differs. */
  crpx_status status = crpx_alignment_new_from_text (">A\nACGTA\n>B\nATGTN\n", true, &alignment);
  if (status == CRPX_OK)
    status = crpx_alignment_compute_pairwise_distance (alignment, 0, 1, CRPX_DISTANCE_P, distance, used);
  crpx_alignment_free (alignment);  /* Expect *distance = 0.25 and *used = 4. */
  return status;
}
```

For comparable positions, a transition exchanges A with G or C with T. Other substitutions are transversions. Choose `CRPX_DISTANCE_P` for the proportion $p$ of differences, `CRPX_DISTANCE_JC69` for $-3\log(1-4p/3)/4$, or `CRPX_DISTANCE_K2P` for $-\log(1-2P-Q)/2-\log(1-2Q)/4$ with transition and transversion fractions $P,Q$. Saturation gives positive infinity on a successful pair query. An empty comparison returns `CRPX_ERROR_NOT_FOUND`. In the packed matrix from `crpx_alignment_compute_distance_matrix()` both cases give `NaN`. Free the matrix with `crpx_distance_matrix_free()`. Resolve these entries before [distance-based reconstruction](distances.md#distance-based-construction).

### NEXUS metadata and compatibility flags

To retain named groups of sites or accept older NEXUS conventions, pass a combination of flags to the `_with_options()` readers. A zero mask disables both options. `CRPX_ALIGNMENT_CAPTURE_CHARSETS` retains contiguous intervals from `SETS` or `ASSUMPTIONS` blocks in file order. `CRPX_ALIGNMENT_ALLOW_MISSING_GAP` accepts historical `MISSING=-` input. Combine flags when both behaviours are needed. Unsupported disjoint or stepped intervals return `CRPX_ERROR_UNSUPPORTED`, while malformed coordinates return `CRPX_ERROR_PARSE`. [Alignment interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h)

```c
#include <curupixa/alignment.h>

int main (void)
{
  const char *text = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\n"
                     "FORMAT DATATYPE=DNA;\nMATRIX\na ACGT\nb TGCA\n;\nEND;\n"
                     "BEGIN SETS;\nCHARSET first = 1-2;\nEND;\n";
  /* Capture the named interval alongside the compacted site patterns. */
  crpx_alignment *alignment = NULL;
  crpx_status status = crpx_alignment_new_from_text_with_options (
    text, true, CRPX_ALIGNMENT_CAPTURE_CHARSETS, &alignment);
  if (status == CRPX_OK && crpx_alignment_charset_count (alignment)) {
    const char *name = NULL;
    size_t start = 0, end = 0;
    status = crpx_alignment_charset (alignment, 0, &name, &start, &end);
  }
  crpx_alignment_free (alignment);
  return status == CRPX_OK ? 0 : 1;
}
```

| Functions | Contract |
| --- | --- |
| `crpx_alignment_new_from_text_with_options()`, `crpx_alignment_read_with_options()` | Select capture and missing/gap compatibility. Unknown flags return `CRPX_ERROR_INVALID_ARGUMENT`. |
| `crpx_alignment_charset_count()` | Count declarations, with zero for a null alignment or disabled capture. |
| `crpx_alignment_charset()` | Borrow a name and zero-based half-open `[start,end)` interval. Output pointers are required and stay unchanged on failure. A single site has `end=start+1`. |

`crpx_nexus_strip_comments()` removes nested comments from text and preserves newlines, quoted labels and doubled apostrophes. Release the returned string with `free()`. For unmatched brackets or quotes, inspect the parse offset on failure. Tree readers interpret rooting annotations before discarding comments.

The example retains `first` with `[0,2)`, corresponding to NEXUS's inclusive one-based sites 1–2. Coordinates index original sites even when equal columns share a compact pattern. Names and intervals last until the alignment is freed. Capture preserves sequence data, pattern ordering and DNA ambiguity masks. [NEXUS, Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590)

## Sequence models

Use [sequence_models.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h) to convert equal-length rows into discrete characters for [likelihood and parsimony](characters.md) or [ancestral reconstruction](traits.md). Choose how to interpret one column or group of columns.

| Observation | Constructor | Interpretation |
| --- | --- | --- |
| [Amino acid](#protein-matrices) | `crpx_character_data_new_from_protein_alignment()` | One of 20 residues, with ambiguity |
| [Codon](#codon-model) | `crpx_character_data_new_from_codon_alignment()` | One of 61 sense codons per aligned triplet |
| [Gap or region](#gap-observations) | `crpx_character_data_new_from_dna_alignment_with_gaps()` or `crpx_character_data_new_from_gap_blocks()` | A fifth DNA state or a discrete observation per interval |
| [Insertion and deletion](#poisson-indel-process) | `crpx_poisson_indel_evaluate_likelihood()` | Probability of the observed alignment, including its length |

For a custom alphabet, use `crpx_character_data_new_from_alignment_symbols(alignment, states, masks, compact, &data)` with 1–64 states. Index `uint64_t masks[256]` by the uppercase bytes stored in the alignment. Bit $i$ permits state $i$. For example, `masks['R'] = 5` permits states 0 and 2. A zero entry gives `CRPX_ERROR_PARSE` for that symbol and an invalid bit gives `CRPX_ERROR_OUT_OF_RANGE`.

The constructors copy the observations. With `compact=true` identical observations across taxa share a pattern, with one count per original site. For $n$ taxa and $L$ characters, forming masks takes $O(nL)$ time and space. Expanding them into $K$ observation weights per tip and site takes $O(nLK)$ expected time, including optional hashing. Retain the data for repeated evaluations, then call `crpx_character_data_free()`. Free each model with `crpx_substitution_model_free()`. Constructor failures set the output pointer to `NULL`.

### Protein matrices

For fixed alignment scores such as BLOSUM62, PAM250 or structural 3Di scores, see [labelled score tables in Core](affine.md#labelled-score-tables). For a probability of change along a branch, choose one of the evolutionary models below. Its exchangeabilities and frequencies determine a rate matrix $Q$ and the transition probabilities $P(t)=\exp(Qt)$ depend on branch length $t$.

LG and WAG are built into the library. Existing calls for the remaining models load the corresponding [PAML file](#paml-matrix-files) each time a model is constructed. Construct the model once and share it read-only. A missing file gives `CRPX_ERROR_IO`. The model identifier and frequency argument retain their original meanings. See [construction timings and storage in the technical appendix](developer.md#protein-matrix-storage-and-construction).

In Q.LG and Q.PFAM, $Q$ denotes the instantaneous rate matrix estimated with QMaker. Q.LG is a new fit using the LG dataset, so the suffix identifies training data. LG and Q.LG have different exchangeabilities and frequencies. Likewise, Q.BIRD and Q.PLANT use data from their respective taxonomic groups.

First convert the alignment with `crpx_character_data_new_from_protein_alignment()`. Then match the substitution process to the same alphabet. `crpx_substitution_model_new_protein(matrix, frequencies, &model)` uses the published stationary frequencies when `frequencies` is `NULL`. To change composition, supply 20 positive weights in `CRPX_PROTEIN_ALPHABET` order, `ARNDCQEGHILKMFPSTWYV`. The same order identifies reconstructed states. B permits D or N, Z permits E or Q, J permits I or L, and X, `?` and `-` permit any residue. Other symbols, including a stop, give `CRPX_ERROR_PARSE`.

The model uses symmetric exchangeabilities $r_{ij}$ with off-diagonal rates $Q_{ij}=c\,r_{ij}\pi_j$. The normalisation $-\sum_i\pi_i Q_{ii}=1$ puts lengths in expected substitutions per residue. For fixed lengths, reversible substitution models support rooted and unrooted trees, including multifurcations. This example obtains the probability of alanine at a specified internal node on a rooted tree.

```c
#include <curupixa/phylogenetics.h>

crpx_status alanine_probability (double *probability)
{
  crpx_tree *tree = NULL;
  crpx_alignment *a = NULL;
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_reconstruction_workspace *w = NULL;
  crpx_likelihood_reconstruction *r = NULL;
  crpx_status s = crpx_tree_new_from_newick ("[&R] (A:0.25,B:0.45);", &tree, NULL);
  if (!s) s = crpx_alignment_new_from_text (">A\nA\n>B\nR\n", true, &a);
  if (!s) s = crpx_character_data_new_from_protein_alignment (a, true, &data);
  if (!s) s = crpx_substitution_model_new_protein (CRPX_PROTEIN_LG, NULL, &model);
  if (!s) s = crpx_reconstruction_workspace_new (&w);
  if (!s) s = crpx_likelihood_reconstruct_marginals (tree, data, model, NULL, w, &r);
  if (!s) {
    /* Site zero has one posterior probability per amino acid. Copy A before freeing r. */
    const double *p = crpx_likelihood_reconstruction_probabilities (r, crpx_tree_root (tree), 0);
    *probability = p[0];
  }
  crpx_likelihood_reconstruction_free (r);
  crpx_reconstruction_workspace_free (w);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_alignment_free (a);
  crpx_tree_free (tree);
  return s;
}
```

| `crpx_protein_matrix` | Estimates and source |
| --- | --- |
| `CRPX_PROTEIN_LG` | [Le and Gascuel (2008)](https://doi.org/10.1093/molbev/msn067), general protein families |
| `CRPX_PROTEIN_WAG` | [Whelan and Goldman (2001)](https://doi.org/10.1093/oxfordjournals.molbev.a003851), multiple protein families |
| `CRPX_PROTEIN_JTT` | [Jones, Taylor and Thornton (1992)](https://doi.org/10.1093/bioinformatics/8.3.275), accepted point mutations |
| `CRPX_PROTEIN_DAYHOFF` | Dayhoff, Schwartz and Orcutt (1978), *A model of evolutionary change in proteins*, accepted point mutations |
| `CRPX_PROTEIN_VT` | Müller and Vingron (2000), *Modeling amino acid replacement*, variable time between protein pairs |
| `CRPX_PROTEIN_MTREV24` | Adachi and Hasegawa (1996), *Model of amino acid substitution in proteins encoded by mitochondrial DNA*, vertebrate mitochondria |
| `CRPX_PROTEIN_Q_PFAM`, `CRPX_PROTEIN_Q_PFAM_GB`, `CRPX_PROTEIN_Q_LG` | [Minh et al. (2021)](https://doi.org/10.1093/molbev/msab035), QMaker estimates for general protein datasets |
| `CRPX_PROTEIN_Q_BIRD`, `CRPX_PROTEIN_Q_INSECT`, `CRPX_PROTEIN_Q_MAMMAL`, `CRPX_PROTEIN_Q_PLANT`, `CRPX_PROTEIN_Q_YEAST` | Minh et al. (2021), QMaker estimates for individual taxonomic groups |

For reproducibility, the numerical estimates use the precision of the [IQ-TREE reference tables](https://github.com/iqtree/iqtree2/blob/a00094e03d1ae984e1497e16738f91514df8c366/model/modelprotein.cpp). For each pair $i<j$ the lower triangle entry at $j(j-1)/2+i$ becomes the upper triangle entry $(i,j)$ in row order. Each table contains 190 exchangeabilities and 20 frequencies. A separate check of the six earlier matrices against [Pyvolve](https://github.com/sjspielman/pyvolve/blob/6145db82049941d559c9d7ba9756525fa6419ea1/src/empirical_matrices.py) after reordering residues and matching the overall WAG scale found absolute differences below $3\times10^{-13}$ for exchangeabilities and $10^{-8}$ for frequencies.

### PAML matrix files

Choose `crpx_substitution_model_read_paml()` for a reversible evolutionary model with 2–512 states. The [matrix directory](https://github.com/leomrtns/curupixa/tree/main/matrices) contains `JTT.dat`, `DAYHOFF.dat`, `VT.dat`, `MTREV24.dat`, `Q.PFAM.dat`, `Q.PFAM_GB.dat`, `Q.LG.dat`, `Q.BIRD.dat`, `Q.INSECT.dat`, `Q.MAMMAL.dat`, `Q.PLANT.dat` and `Q.YEAST.dat`. The extension distinguishes these models from the labelled [alignment score tables](affine.md#labelled-score-tables) in the same directory.

For deployment, install the data files with the library. CMake and Autotools default to `<prefix>/share/curupixa/matrices` using the prefix chosen at configuration. For an uninstalled build or a relocated package, set `CURUPIXA_MATRIX_DIR` to the actual directory before starting the application. Leave the environment unchanged during threaded execution. With `CURUPIXA_INSTALL=OFF` CMake defaults to the source matrix directory. The borrowed string from `crpx_matrix_get_data_directory()` gives the selected directory. An explicit file path bypasses directory lookup.

The file lists the strict lower triangle by row followed by the stationary frequencies. For states A, B and C, the first three numbers are the exchangeabilities BA, CA and CB. Every exchangeability must be non-negative with at least one positive entry. All frequencies must be positive. Supply `NULL` to keep the file frequencies or a vector of positive weights to replace them. The reader accepts whitespace, decimal points, `#` comments and trailing alphabet notes. State labels belong to the application. Agree on their order before reading a file.

This example fits a reversible rate matrix from observed jumps and dwell times with fixed stationary weights. It saves the fitted relative rates and loads them for phylogenetic use. The file name is supplied on the command line and will be replaced.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main(int argc, char **argv)
{
  if (argc != 2) return 1;
  double jumps[] = {0,6, 2,0}, hours[] = {3,1}, pi[] = {.25,.75}, q[4];
  crpx_substitution_model *fit = NULL, *copy = NULL;
  crpx_status s = crpx_markov_fit_rates_from_jump_counts_and_times(2, jumps, hours, pi, q);
  /* The first model retains the original time unit. */
  if (!s) s = crpx_substitution_model_new_from_rate_matrix(2, q, pi, &fit);
  if (!s) s = crpx_substitution_model_write_paml(argv[1], fit);
  if (!s) s = crpx_substitution_model_read_paml(argv[1], 2, NULL, &copy);
  /* The reloaded model has stationary mean exit rate one. */
  if (!s) s = crpx_substitution_model_copy_rate_matrix(copy, q, 4);
  if (!s) printf("Relative rates %.3f and %.3f\n", q[1], q[2]);
  crpx_substitution_model_free(copy);
  crpx_substitution_model_free(fit);
  return s != CRPX_OK;
}
```

The fitted rates are 2.4 and 0.8 per hour. Dividing by the stationary mean rate 1.2 gives 2.000 and 0.667 after reading. Keep the original scale separately if absolute time matters. The writer recovers each exchangeability as $Q_{ij}/\pi_j$. A nonreversible process or a transition table without instantaneous rates returns `CRPX_ERROR_UNSUPPORTED`. Both operations take $O(K^2)$ time and memory. See [Core's estimators](numerics.md#estimating-markov-matrices) for the data assumptions and [PAML's LG file](https://github.com/abacus-gene/paml/blob/master/dat/lg.dat) for a standard example.

### Codon model

A codon represents three consecutive aligned nucleotides. `crpx_character_data_new_from_codon_alignment()` reads complete triplets from the first column. `crpx_codon_get_standard_triplet(i)` returns a borrowed triplet for $i=0,\ldots,60$ in TCAG order under the standard code, skipping TAA, TAG and TGA. Other indices return `NULL`. U denotes T. Each IUPAC ambiguity code or `?` expands to compatible sense codons. For example, TGN permits TGT, TGC and TGG. A whole `---` is unknown. A partial gap or triplet permitting only stops gives `CRPX_ERROR_PARSE`. A row length indivisible by three gives `CRPX_ERROR_INVALID_ARGUMENT`.

For `crpx_substitution_model_new_gy94(kappa, omega, frequencies, &model)` provide positive transition multiplier $\kappa$, non-negative nonsynonymous multiplier $\omega$, and 61 positive codon weights or `NULL` for equal frequencies. Among the 526 directed single-nucleotide changes, the rate is proportional to the target codon frequency multiplied by $\kappa$ for a transition and by $\omega$ for an amino acid change. Both factors can apply. Other instantaneous changes have rate zero. The mean rate is one change per codon. This [Goldman and Yang (1994)](https://doi.org/10.1093/oxfordjournals.molbev.a040153) variant uses a common nonsynonymous multiplier across amino acid pairs. At $\omega=0$, amino acid classes become disconnected. Protein and codon models each require $O(K^2)$ construction time and space.

```c
#include <curupixa/phylogenetics.h>

crpx_status codon_rates (double *ratio)
{
  /* TTT -> TTC is a synonymous transition. TTT -> TTA changes the amino acid. */
  crpx_substitution_model *m = NULL;
  double q[61 * 61];
  crpx_status s = crpx_substitution_model_new_gy94 (3, 0.25, NULL, &m);
  if (!s) s = crpx_substitution_model_copy_rate_matrix (m, q, 61 * 61);
  if (!s) *ratio = q[1] / q[2];  /* Equal codon frequencies give 3 / 0.25 = 12. */
  crpx_substitution_model_free (m);
  return s;
}
```

For alternative codes, use the same [NCBI table number](#choosing-a-genetic-code) for the data, model and reconstructed labels. Remove annotated terminal stops before fitting a model of internal codons. The number $K$ of internal sense codons varies from 60 to 64. Frequency arrays must follow the order returned by `crpx_codon_list_sense_triplets()`. Pass `NULL` as the label array if you need only the count.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main(void)
{
  const unsigned table = 4; /* TGA codes for tryptophan in this example. */
  const char *names[] = {"a","b"}, *rows[] = {"TGA","TGG"}, *labels[64];
  crpx_alignment *a = NULL;
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  size_t k;
  crpx_status s = crpx_codon_list_sense_triplets(table, labels, &k);
  if (!s) s = crpx_alignment_new(names, rows, 2, true, &a);
  /* No separate gap state. Compact repeated columns. */
  if (!s) s = crpx_character_data_new_from_codon_alignment_with_code(a, table, false, true, &data);
  /* Equal frequencies, transition multiplier 2, nonsynonymous multiplier 0.3. */
  if (!s) s = crpx_substitution_model_new_gy94_with_code(table, 2, .3, NULL, 0, &model);
  if (!s) printf("%zu states, %s and %s\n", k, labels[12], labels[13]);
  crpx_substitution_model_free(model);
  crpx_character_data_free(data);
  crpx_alignment_free(a);
  return s != CRPX_OK;
}
```

This prints `62 states, TGA and TGG`. The TGA to TGG change is synonymous in table 4. Set `gap=true` to append absence after the $K$ sense codons for the [Poisson indel process](#poisson-indel-process). Then `---` indicates absence alone, `NNN` allows the $K$ sense codons and `???` permits all $K+1$ states. If $K=64$, the input uses [two mask words](characters.md#constructing-data) per observation.

### Gap observations

For the usual four-state DNA analysis `crpx_character_data_new_from_dna_alignment()` treats gaps as unknown. To let the model score transitions to and from a gap, use `crpx_character_data_new_from_dna_alignment_with_gaps()` and a five-state model such as `crpx_substitution_model_new_poisson(5, &model)`. The states are A, C, G, T and `-`. N and X require a base. A question mark also allows absence. Independent columns can give a long deletion disproportionate influence when a single event accounts for several consecutive gaps.

To treat a region as one observation, supply ordered disjoint `crpx_gap_block` intervals or find them with `crpx_alignment_find_gap_blocks()`. A block is a maximal stretch in which each column contains a gap in at least `min_taxa` rows. The rows may vary across the block. Boundaries use zero-based original columns, including `start` and excluding `end`. Pass `NULL, 0` to measure the required capacity. A short buffer receives the first intervals, the full count and `CRPX_ERROR_OUT_OF_RANGE`. Detection takes $O(nL)$ time and constant extra space for $n$ rows of length $L$.

`crpx_character_data_new_from_gap_blocks()` returns one character per block. Select `CRPX_GAP_PRESENT` for any gap (0 or 1), `CRPX_GAP_COLUMNS` for the number of gap columns or `CRPX_GAP_RUNS` for the number of separate stretches of gaps in each row. Terminal gaps count, interval boundaries split runs and a `?` anywhere inside makes the observation unknown. Supply at least two states, with a state count greater than the largest observation. Counts outside the supplied range give `CRPX_ERROR_OUT_OF_RANGE`.

```c
#include <curupixa/phylogenetics.h>

crpx_status gap_runs (crpx_character_data **out)
{
  const char *names[] = {"A", "B"};
  const char *rows[] = {"--A-T?--", "-C--T--C"};
  crpx_alignment *a = NULL;
  crpx_gap_block blocks[2];
  size_t count;
  *out = NULL;
  crpx_status s = crpx_alignment_new (names, rows, 2, false, &a);
  /* At least one gap per column gives [0,4) and [5,8). */
  if (!s) s = crpx_alignment_find_gap_blocks (a, 1, blocks, 2, &count);
  if (!s) s = crpx_character_data_new_from_gap_blocks (a, blocks, count, CRPX_GAP_RUNS, 3, true, out);
  crpx_alignment_free (a);
  /* The caller owns two characters. Counts by row are (2, ?) and (2, 1). */
  return s;
}
```

These counts describe the observed alignment. Inferring deletion direction or event counts requires additional assumptions. [Simmons and Ochoterena (2000)](https://doi.org/10.1093/sysbio/49.2.369) discuss how gap boundaries affect the interpretation of indels as characters. Selecting intervals from the observed gaps enriches the sample for insertions and deletions (indels). For a likelihood of prespecified regions, supply those regions directly. Combining gap counts with a fifth state for the same columns can count the same evidence twice.

### Poisson indel process

`crpx_poisson_indel_evaluate_likelihood()` scores a fixed alignment under the [Poisson indel process of Bouchard-Côté and Jordan (2013)](https://doi.org/10.1073/pnas.1220450110). It integrates over origins and deletions of individual characters. Insertions have a constant rate $\lambda$ per lineage. Each present character disappears at rate $\mu$. Use positive finite rates per unit time, with time measured in the same units as the substitution rate matrix. The mean sequence length at stationarity is $\lambda/\mu$. The [Thorne–Kishino–Felsenstein process (TKF91)](https://doi.org/10.1007/BF02193625) instead makes the total insertion rate depend on sequence length. Both describe single-character events. For linked gap stretches see [gap observations](#gap-observations).

Use a stationary reversible substitution rate matrix on $K$ present states with $K+1$ observation states, reserving the last for absence. Transition tables give `CRPX_ERROR_UNSUPPORTED`. In the final column below, unknown observations permit both presence and absence.

| Observations | Substitution model | Known presence, unknown identity | Absence | Unknown |
| --- | --- | --- | --- | --- |
| `crpx_character_data_new_from_dna_alignment_with_gaps()` | 4 bases | N or X | `-` | `?` |
| `crpx_character_data_new_from_protein_alignment_with_gaps()` | 20 residues | X | `-` | `?` |
| `crpx_character_data_new_from_codon_alignment_with_gaps()` | 61 sense codons | NNN | `---` | `???` |

The codon adapter models the loss or insertion of a whole codon. It rejects partial gaps, and a single question mark within a known codon allows any base at that position. With arbitrary alphabets use `crpx_character_data_new_from_alignment_symbols()` or [tip likelihoods](characters.md#constructing-data). Every positive-weight column needs at least one tip that rules out absence. This excludes entirely gapped columns and columns containing only gaps and question marks. Enter multiplicities as counts of original columns. A zero weight skips a pattern.

```c
#include <curupixa/phylogenetics.h>

crpx_status alignment_score (crpx_poisson_indel_result *result)
{
  crpx_alignment *alignment = NULL;
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_tree *tree = NULL;
  crpx_poisson_indel_workspace *workspace = NULL;
  crpx_status status = crpx_alignment_new_from_text (">A\nAA-AA\n>B\nCCG-?\n", true, &alignment);
  if (!status) status = crpx_character_data_new_from_dna_alignment_with_gaps (alignment, true, &data);
  if (!status) status = crpx_substitution_model_new_poisson (4, &model);
  if (!status) status = crpx_tree_new_from_newick ("[&U] (A:0.25,B:0.45);", &tree, NULL);
  if (!status) status = crpx_poisson_indel_workspace_new (&workspace);
  /* Use one workspace per worker. Vary the rates or tree on subsequent calls. */
  if (!status) status = crpx_poisson_indel_evaluate_likelihood (tree, data, model, 3, 2, workspace, result);
  crpx_poisson_indel_workspace_free (workspace);
  crpx_tree_free (tree);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_alignment_free (alignment);
  return status;
}
```

`expected_columns` gives the mean number of visible columns. For the two tips above it is $(3/2)(2-e^{-2(0.25+0.45)})\approx2.6301$. `log_likelihood` is the natural logarithm of the probability of the ordered alignment, including its length. With general tip likelihoods the score incorporates their supplied scale. Impossible patterns give `-INFINITY` on success. Failures leave the result unchanged. Each edge requires a finite non-negative length. The calculation accepts multifurcations. Stationarity and reversibility allow evaluation on either rooted or unrooted trees with the same edge lengths, ignoring a root stem. Other models give `CRPX_ERROR_UNSUPPORTED`.

For an edge of length $t_v$ ending at node $v$, let $s_v=e^{-\mu t_v}$. The expected number of insertions along that edge surviving to $v$ is $a_v=(\lambda/\mu)(1-s_v)$. At the root use $a_r=\lambda/\mu$. Conditional on a character being present at $v$, its probability of reaching at least one tip is $u_v=1-\prod_c(1-s_c u_c)$ over the children $c$, with $u_v=1$ at tips. Thus the expected number of visible columns is $M=\sum_v a_v u_v$.

For each pattern $p$, calculate a partial likelihood $F_v(i)$ conditional on state $i$ being present at node $v$. Write $G_c$ for the product of tip absence weights below child $c$. Each child contributes $s_c\sum_j P_{ij}(t_c)F_c(j)+(1-s_c)G_c$, allowing either survival and substitution or deletion. Multiply these contributions at each internal node. At tips use the observed state weights. For an origin at $v$, all tips outside its subtree must allow absence. Let $H_v$ be the product of those outside absence weights. Summing over possible origins gives the column intensity $I_p=\sum_v a_v H_v\sum_i \pi_i F_v(i)$. With $L$ observed columns and pattern counts $w_p$, the score is

$$
\log \mathcal L=-M-\log(L!)+\sum_p w_p\log I_p.
$$

The calculation uses log probabilities. An origin is impossible if any tip outside its subtree requires the character to be present. Pruning visits each node once per distinct pattern and makes one substitution projection per edge. The second pass sums origins. For $V$ nodes, scratch occupies $O(VK)$ plus the substitution kernel's own storage. Tests check the two-tip formula, ambiguous tip weights and zero-length edges. For two symbols and three tips, the probabilities of all 26 visible single-column alignments sum to $M e^{-M}$. Moving the root from the trifurcation onto an edge preserves each probability.

## GFF3 annotations and compressed input

A General Feature Format version 3 (GFF3) document describes features such as genes and coding sequences on named sequences. Read it with `crpx_gff3_read()` and visit `crpx_gff3_feature_count()` features using `crpx_gff3_feature_at()`. For example, find `ID` with `crpx_gff3_find_attribute()`, then call `crpx_gff3_attribute_value_count()` and `crpx_gff3_attribute_value()`. `crpx_gff3_sequence()` retrieves an associated sequence by identifier. Attach external sequences with `crpx_gff3_set_sequences()` or parse an in-memory document with `crpx_gff3_new_from_text()`. Export with `crpx_gff3_write()` and release with `crpx_gff3_free()`.

The parsed annotation object owns the records. Each feature view remains valid until the object is freed. The reader converts GFF3 one-based closed coordinates to zero-based half-open intervals, so a feature written as `1..10` has `start=0,end=10`. All overlap queries use that convention and include nested and overlapping features. Comma-separated attribute values remain distinct from percent-escaped commas within one value.

The writer preserves comments and unknown directives in the annotation section. The alignment parser normalises embedded FASTA records. External FASTA attachment copies data and links the exact first identifier in each description to the decoded sequence identifier. Duplicate first identifiers fail without replacing the existing sequences.

The parser follows the [Sequence Ontology GFF3 format specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) for field syntax, escaping, strands, phases and sequence regions. It requires `##gff-version 3` and a phase for coding sequences (`CDS`). The phase gives the number of bases before the first complete codon starts, measured from the feature's 5′ end in the direction of translation. The parser retains `Target` and `Gap` as attributes. Validate the ontology and parent graph separately if your analysis relies on them. An encoded zero byte (`%00`) gives `CRPX_ERROR_UNSUPPORTED` because public strings are NUL-terminated. Features crossing a circular origin may extend beyond a declared sequence region, as permitted by GFF3. `crpx_gff3_query()` scans the feature array, including overlapping intervals.

The following query looks for genes overlapping the last base of a feature occupying sites 1 to 10.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  const char *text = "##gff-version 3\n"
                     "chr1\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n";
  crpx_gff3 *doc = NULL;
  size_t hit, count;
  crpx_status s = crpx_gff3_new_from_text (text, &doc);
  /* Site 10 is [9,10) in the zero-based query. Expect one hit at index 0. */
  if (!s) s = crpx_gff3_query (doc, "chr1", 9, 10, "gene", &hit, 1, &count);
  if (!s && count) printf ("First overlapping feature %zu\n", hit);
  crpx_gff3_free (doc);
  return s != CRPX_OK;
}
```

For larger inputs, read the required capacity from `count` on `CRPX_ERROR_OUT_OF_RANGE`, then repeat the query with sufficient space. To enumerate declared sequence regions, use `crpx_gff3_region_count()` and `crpx_gff3_region_at()`. Visit attributes by index with `crpx_gff3_attribute_count()` and `crpx_gff3_attribute_key()`. Borrow the embedded alignment with `crpx_gff3_sequences()`. Use `crpx_gff3_to_text()` for in-memory export.

For raw or compressed input see [Core file streams](files.md#compressed-streams). The same stream interface underlies the biological readers.

## Rolling sequence hashes

To select local seeds, pass the `hash` and `position` fields returned by `crpx_sequence_hash_next()` to [Core's minimiser window](files.md#local-minimisers). Positions skipped after ambiguous bases break the run. For a reduced protein alphabet apply `crpx_sequence_hash_set_map()` before scanning. Use the same map, window length and seed in all sequences.

A k-mer is a stretch of $k$ consecutive symbols. To treat a DNA k-mer and its reverse complement as the same word, use `kmerhash.h` with $1\le k\le32$. Encode each base in two bits and choose the smaller of the two strand encodings as the canonical value. Each step returns the original sequence position, forward and reverse-complement encodings, the canonical encoding, orientation and a seeded final hash. A, C, G, T and U are case-insensitive. Other bytes interrupt the window. The iterator borrows the input sequence and never joins bases across an ambiguous character or gap. For longer windows use `crpx_sequence_hash_new()` and compare original strings to resolve hash collisions.

For arbitrary bytes, use the [Core rolling hash](files.md#sliding-windows).

Create each iterator with `crpx_rolling_hash_new()` or `crpx_kmer_iterator_new()`. Load the first sequence and each subsequent one with `crpx_rolling_hash_reset()` or `crpx_kmer_iterator_reset()`. Advance with `crpx_rolling_hash_next()` or `crpx_kmer_iterator_next()` until `CRPX_ERROR_NOT_FOUND`. Finish with `crpx_rolling_hash_free()` or `crpx_kmer_iterator_free()`.

### Split-rotation alternative

The `crpx_sequence_hash_*` functions use the 33/31-bit split rotation of [ntHash2 (Kazemi et al., 2022)](https://doi.org/10.1093/bioinformatics/btac564). Rotating the two subwords separately increases the rotation period from 64 to 1023. The initial window costs $O(k)$ and later valid windows $O(1)$, with fixed-size tables. The 64-bit hashes can collide. For exact identities, compare the underlying words when hashes match.

Choose `CRPX_HASH_DNA`, `CRPX_HASH_PROTEIN` or `CRPX_HASH_BYTES` at construction. DNA accepts A/C/G/T/U in either case, treats U as T and breaks a window at any other byte. It updates forward and reverse-complement hashes together. Their sum is invariant to strand orientation. The returned orientation flag records which strand hash is smaller, with ties assigned to forward. DNA windows can exceed 32 bases, whereas `kmerhash.h` retains its exact two-bit encoding for $k\leq32$.

Protein mode maps ASCII letters to 26 case-insensitive codes. Other bytes, including gaps and stops, break the window. Byte mode accepts all 256 values literally, including zero. To group symbols into a smaller alphabet, pass a code per byte to `crpx_sequence_hash_set_map()`. Equal codes identify the same symbol. Code 256 interrupts the window. This allows protein grouping without embedding a particular biological scoring scheme. DNA maps retain the four complementary codes `0..3`. The complement is `3-code`.

The iterator borrows the input. Keep it unchanged until reset or destruction and give each worker its own iterator. `next` returns `CRPX_ERROR_NOT_FOUND` at exhaustion and leaves the supplied result unchanged. All positions refer to the original byte sequence, including positions after an invalid character.

```c
#include <curupixa/phylogenetics.h>

crpx_status count_windows (const char *sequence, size_t size, size_t *out)
{
  crpx_sequence_hash *iterator = NULL;
  crpx_status status = crpx_sequence_hash_new (51, 0, CRPX_HASH_DNA, &iterator);
  if (status == CRPX_OK) status = crpx_sequence_hash_reset (iterator, sequence, size);
  size_t count = 0;
  while (status == CRPX_OK) {
    crpx_sequence_hash_value word;
    status = crpx_sequence_hash_next (iterator, &word);
    if (status == CRPX_ERROR_NOT_FOUND) {
      *out = count;  /* Normal end of this input. */
      status = CRPX_OK;
      break;
    }
    if (status == CRPX_OK) ++count;  /* word.position and word.hash are available here. */
  }
  crpx_sequence_hash_free (iterator);
  return status;
}
```

With DNA seed zero, the DNA iterator uses ntHash 2.4.0's original base constants and canonical sums. Other seeds and alphabets use Curupixá's reproducible SplitMix-derived symbol tables. Those outputs have their own format. Protein mode uses the split-rotation recurrence and the selected alphabet map. [aaHash (Wong et al., 2023)](https://doi.org/10.1093/bioadv/vbad162) is a related protein-specific method.

### Provenance and checks

The one-step rotations and DNA constants follow the MIT-licensed [ntHash source](https://github.com/bcgsc/ntHash), commit `c26bd4572a19de81e30d55042dbd33c1fd21d4b6`. Its notice is retained in `LICENSES/ntHash-MIT.txt` and installed with the library. The arbitrary-distance rotation, iterator, maps and protein/byte interfaces were written for Curupixá.

Tests compare incremental updates with freshly initialised windows for all three alphabets, reverse-complement invariance, invalid-character gaps and reduced alphabets. Window lengths include 1, 2, 31–33, 64–65 and 1023–1024. A separate local comparison compiled the original ntHash implementation and checked 75,591 DNA hash values for tested lengths 3..2050. The ntHash API crashed at length one in that comparison. Lengths one and two were checked from the recurrence and Curupixá's direct-window tests instead.

## References

- Jukes and Cantor (1969), *Evolution of protein molecules*. Equal-rate correction for multiple substitutions.
- [Kimura (1980)](https://doi.org/10.1007/BF01731581). Separate transition and transversion corrections.
- [Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590). NEXUS format.
- [File formats and sequence indexing](references.md). Format specifications, method sources and attributions.
- [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi) describes the organisms and translation rules. The [NCBI gc.prt snapshot](https://github.com/ncbi/ncbi-cxx-toolkit-public/blob/d9681de4c838b69f1f1b5e81f05df67190371bd3/src/objects/seqfeat/gc.prt) supplies the 28 internal, initiation and termination tables.
- [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) defines strand-relative CDS phase.
