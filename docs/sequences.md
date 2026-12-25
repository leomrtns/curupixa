# Sequences, annotations and files

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Read an alignment for site patterns and distances, an annotation for genomic intervals, or [a byte sequence for indexing](files.md#substring-and-edit-distance). For trees in NEXUS use [newick_space.h](trees.md#newick-and-nexus).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Stream FASTA or FASTQ](#streaming-records) | [sequence_io.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_io.h) | `crpx_sequence_reader_next()` |
| [Compare and translate IUPAC DNA](#iupac-comparison-and-translation) | [dna.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dna.h) | `crpx_dna_compare()`, `crpx_dna_translate()` |
| [Read FASTA and NEXUS](#alignments) | [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h), [nexus_common.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/nexus_common.h) | `crpx_alignment_read()`, `crpx_alignment_from_text()` |
| [Calculate DNA distances](#alignments) | [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h) | `crpx_alignment_pairwise_distance()`, `crpx_alignment_distance_matrix()` |
| [Read GFF3 or compressed streams](#gff3-annotations-and-compressed-input) | [gff3_format.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gff3_format.h), [file_compression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/file_compression.h) | `crpx_gff3_read()`, `crpx_gff3_query()`, `crpx_file_open()` |
| [Count k-mers and hash windows](#rolling-sequence-hashes) | [kmerhash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/kmerhash.h), [rolling_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h), [sequence_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_hash.h) | `crpx_kmer_iterator_new()`, `crpx_rolling_hash_new()`, `crpx_sequence_hash_new()` |

## Alignments

`crpx_alignment_read(path, true, &alignment)` reads FASTA or a NEXUS DNA, RNA or nucleotide matrix. The parser accepts labelled interleaved rows and sequential rows. Use `crpx_alignment_new()` for arrays of names and sequences. Check `crpx_alignment_is_aligned()` before treating records as columns. Use `crpx_alignment_find_taxon()` to find the row by name. Alignment-owned names and sequences last until `crpx_alignment_free()`. Export with `crpx_alignment_write_fasta()`.

With compaction enabled, `crpx_alignment_site_patterns()` maps original sites to repeated patterns. `crpx_alignment_pattern_weights()` gives their multiplicities. For [likelihood](characters.md), `crpx_character_data_from_alignment_dna()` converts DNA ambiguity into observation weights. For pairwise distances only positions at which both symbols are unambiguous A, C, G, T or U count. Repeated patterns count with their multiplicities.

```c
#include <curupixa/phylogenetics.h>

crpx_status sequence_difference (double *distance, size_t *used)
{
  crpx_alignment *alignment = NULL;
  /* Site 5 is missing in B. One of the four comparable sites differs. */
  crpx_status status = crpx_alignment_from_text (">A\nACGTA\n>B\nATGTN\n", true, &alignment);
  if (status == CRPX_OK)
    status = crpx_alignment_pairwise_distance (alignment, 0, 1, CRPX_DISTANCE_P, distance, used);
  crpx_alignment_free (alignment);  /* Expect *distance = 0.25 and *used = 4. */
  return status;
}
```

Choose `CRPX_DISTANCE_P` for the proportion $p$ of differences, `CRPX_DISTANCE_JC69` for $-3\log(1-4p/3)/4$, or `CRPX_DISTANCE_K2P` for $-\log(1-2P-Q)/2-\log(1-2Q)/4$ with transition and transversion fractions $P,Q$. Saturation gives positive infinity on a successful pair query. An empty comparison returns `CRPX_ERROR_NOT_FOUND`. The packed matrix represents both cases by NaN. Resolve these entries before [distance-based reconstruction](distances.md#distance-based-construction).

### NEXUS metadata and compatibility flags

The `_with_options()` readers take an explicit mask. A zero mask disables both options. `CRPX_ALIGNMENT_CAPTURE_CHARSETS` retains contiguous intervals from `SETS` or `ASSUMPTIONS` blocks in file order. `CRPX_ALIGNMENT_ALLOW_MISSING_GAP` accepts historical `MISSING=-` input. Combine flags when both behaviours are needed. Unsupported disjoint or stepped intervals return `CRPX_ERROR_UNSUPPORTED`, while malformed coordinates return `CRPX_ERROR_PARSE`. [Alignment interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h)

```c
#include <curupixa/alignment.h>

int main(void)
{
  const char *text = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\n"
                     "FORMAT DATATYPE=DNA;\nMATRIX\na ACGT\nb TGCA\n;\nEND;\n"
                     "BEGIN SETS;\nCHARSET first = 1-2;\nEND;\n";
  /* Capture the named interval alongside the compacted site patterns. */
  crpx_alignment *alignment = NULL;
  crpx_status status = crpx_alignment_from_text_with_options(
    text, true, CRPX_ALIGNMENT_CAPTURE_CHARSETS, &alignment);
  if (status == CRPX_OK && crpx_alignment_charset_count(alignment)) {
    const char *name = NULL;
    size_t start = 0, end = 0;
    status = crpx_alignment_charset(alignment, 0, &name, &start, &end);
  }
  crpx_alignment_free(alignment);
  return status == CRPX_OK ? 0 : 1;
}
```

| Functions | Contract |
| --- | --- |
| `crpx_alignment_from_text_with_options()`, `crpx_alignment_read_with_options()` | Select capture and missing/gap compatibility. Unknown flags return `CRPX_ERROR_INVALID_ARGUMENT`. |
| `crpx_alignment_charset_count()` | Count declarations, with zero for a null alignment or disabled capture. |
| `crpx_alignment_charset()` | Borrow a name and zero-based half-open `[start,end)` interval. Output pointers are required and stay unchanged on failure. A single site has `end=start+1`. |

`crpx_nexus_strip_comments()` removes nested comments from text and preserves newlines, quoted labels and doubled apostrophes. It returns an owned string or a parse offset for unmatched brackets or quotes. Tree readers interpret rooting annotations before discarding comments.

The example retains `first` with `[0,2)`, corresponding to NEXUS's inclusive one-based sites 1–2. Coordinates index original sites even when equal columns share a compact pattern. Names and intervals last until the alignment is freed. Capture preserves sequence data, pattern ordering and DNA ambiguity masks. [NEXUS, Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590)

## GFF3 annotations and compressed input

Read with `crpx_gff3_read()` and visit `crpx_gff3_feature_count()` features using `crpx_gff3_feature_at()`. For example, find `ID` with `crpx_gff3_find_attribute()`, then call `crpx_gff3_attribute_value_count()` and `crpx_gff3_attribute_value()`. `crpx_gff3_sequence()` retrieves an associated sequence by identifier. Attach external sequences with `crpx_gff3_set_sequences()` or parse an in-memory document with `crpx_gff3_from_text()`. Export with `crpx_gff3_write()` and release with `crpx_gff3_free()`.

The parsed annotation object owns the records. Each feature view remains valid until the object is freed. The reader converts GFF3 one-based closed coordinates to zero-based half-open intervals, so a feature written as `1..10` has `start=0,end=10`. All overlap queries use that convention and include nested and overlapping features. Comma-separated attribute values remain distinct from percent-escaped commas within one value.

The writer preserves comments and unknown directives in the annotation section; embedded FASTA is normalised by the alignment parser. External FASTA attachment copies data and links the exact first identifier in each description to the decoded sequence identifier. Duplicate first identifiers fail without replacing the existing sequences.

The parser follows the [Sequence Ontology GFF3 format specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) for field syntax, escaping, strands, phases and sequence regions. It requires `##gff-version 3` and a phase for `CDS`. The parser retains `Target` and `Gap` as attributes. Validate the ontology and parent graph separately if your analysis relies on them. `%00` returns `UNSUPPORTED` because public strings are NUL-terminated. Features crossing a circular origin may extend beyond a declared sequence region, as permitted by GFF3. `crpx_gff3_query()` scans the feature array, including overlapping intervals.

For raw or compressed input see [Core file streams](files.md#compressed-streams). The same stream interface underlies the biological readers.

## Rolling sequence hashes

`kmerhash.h` provides an exact two-bit canonical DNA iterator for `k=1..32`. Each step returns the original sequence position, forward and reverse-complement encodings, the canonical encoding, orientation and a seeded final hash. A/C/G/T/U are case-insensitive; other bytes break the contiguous window. The iterator borrows the input sequence and never joins bases across an ambiguous character or gap. For longer windows use `crpx_sequence_hash_new()` and compare original strings to resolve hash collisions.

For arbitrary bytes, use the [Core rolling hash](files.md#sliding-windows).

Create each iterator with `crpx_rolling_hash_new()` or `crpx_kmer_iterator_new()`. Advance with `crpx_rolling_hash_next()` or `crpx_kmer_iterator_next()` until `CRPX_ERROR_NOT_FOUND`. To reuse the iterator on another sequence, call `crpx_rolling_hash_reset()` or `crpx_kmer_iterator_reset()`.

### Split-rotation alternative

The `crpx_sequence_hash_*` functions use the 33/31-bit split rotation of [ntHash2 (Kazemi et al., 2022)](https://doi.org/10.1093/bioinformatics/btac564). Rotating the two subwords separately increases the rotation period from 64 to 1023. The initial window costs $O(k)$ and later valid windows $O(1)$, with fixed-size tables. These remain finite 64-bit hashes with possible collisions; applications requiring exact identities should compare the underlying words when hashes match.

Choose `CRPX_HASH_DNA`, `CRPX_HASH_PROTEIN` or `CRPX_HASH_BYTES` at construction. DNA accepts A/C/G/T/U in either case, treats U as T and breaks a window at any other byte. It updates forward and reverse-complement hashes together; their sum is invariant to strand orientation. The returned orientation flag records which strand hash is smaller, with ties assigned to forward. DNA windows can exceed 32 bases, whereas `kmerhash.h` retains its exact two-bit encoding for $k\leq32$.

Protein mode maps ASCII letters to 26 case-insensitive codes. Other bytes, including gaps and stops, break the window. Byte mode accepts all 256 values literally, including zero. `crpx_sequence_hash_set_map` can define a reduced alphabet: equal codes share a symbol-table entry, and code 256 breaks the window. This allows protein grouping without embedding a particular biological scoring scheme. DNA maps retain the four complementary codes `0..3`; the complement is `3-code`.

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

With DNA seed zero, the DNA iterator uses ntHash 2.4.0's original base constants and canonical sums. Other seeds and alphabets use Curupixa's reproducible SplitMix-derived symbol tables; those outputs have their own format. Protein mode uses the split-rotation recurrence and the selected alphabet map. [aaHash (Wong et al., 2023)](https://doi.org/10.1093/bioadv/vbad162) is a related protein-specific method.

### Provenance and checks

The one-step rotations and DNA constants follow the MIT-licensed [ntHash source](https://github.com/bcgsc/ntHash), commit `c26bd4572a19de81e30d55042dbd33c1fd21d4b6`. Its notice is retained in `LICENSES/ntHash-MIT.txt` and installed with the library. The arbitrary-distance rotation, iterator, maps and protein/byte interfaces were written for Curupixa.

Tests compare incremental updates with freshly initialised windows for all three alphabets, reverse-complement invariance, invalid-character gaps and reduced alphabets. Window lengths include 1, 2, 31–33, 64–65 and 1023–1024. A separate local comparison compiled the original ntHash implementation and checked 75,591 DNA hash values for tested lengths 3..2050. The ntHash API crashed at length one in that comparison; lengths one and two were checked from the recurrence and Curupixa's direct-window tests instead.

## References

- Jukes and Cantor (1969), *Evolution of protein molecules*. Equal-rate correction for multiple substitutions.
- [Kimura (1980)](https://doi.org/10.1007/BF01731581). Separate transition and transversion corrections.
- [Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590). NEXUS format.
- [File formats and sequence indexing](references.md). Format specifications, method sources and attributions.

## Streaming records

Open a [Core stream](files.md) in read mode. The reader borrows it exclusively and reuses storage proportional to the longest record. Copy fields before passing them to asynchronous workers. The independently implemented reader uses the buffered record approach of [Heng Li’s kseq.h](https://github.com/attractivechaos/klib/blob/master/kseq.h). The parser accepts wrapped sequences and wrapped printable FASTQ qualities, including lines beginning with @ or +. Blank lines, missing identifiers, empty sequences and mismatched quality lengths give PARSE. FASTA records have a NULL quality. Reading takes linear time in the input size.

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

Likelihood and parsimony expand IUPAC sets using `crpx_dna_state_mask()`. N, X, ? and gaps allow all four bases there. Conventional p, JC69 and K2P distances delete ambiguous pairs. Exact k-mer and DNA rolling windows restart after ambiguity. The general polynomial byte hash and split-rotation sequence hash use different recurrences from the historical biomcmc-lib salted rotation. Rebuild stored hashes when changing algorithms.

`crpx_dna_compare()` counts mismatches and comparable sites in linear time. EXACT compares masks, COMPATIBLE tests disjointness, DELETE_AMBIGUOUS omits multi-base symbols and FRACTIONAL adds $1-|A\cap B|/(|A||B|)$ per site. Thus R against A contributes 1, 0, no observation or 0.5 respectively. Gaps can form a fifth state. A question mark always skips the pair. A score exceeding the bound is partial. For packed unambiguous words use `crpx_dna_packed_distance()` to count differing two-bit pairs in a machine word.

Use `crpx_dna_compare_batch()` for a single reference against $q$ equal-length rows. Supply $q$ scores in input order and an optional status per row. With `INFINITY` as the bound, the integer policies accumulate counts over the entire row. A finite bound preserves the exact prefix up to and including the first excess difference. A malformed symbol beyond that prefix remains unread. Each row takes at most $O(L)$ work and constant scratch for $L$ sites. The [batch scheduler](parallelism.md) groups short rows.

For repeated scans, `crpx_dna_queries_new()` copies $q$ aligned rows of length $L$ and partitions sites by equality of masks in $O(qL)$ time and space. Share this index read-only. Each `crpx_dna_queries_compare()` call writes $q$ caller-owned scores, evaluating shared columns once and $v$ variable columns per row in $O(L+q(v+1))$ time. Release the index with `crpx_dna_queries_free()`.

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

Use `crpx_dna_reverse_complement()` with a separate output buffer. Translation accepts either strand and a zero-based frame. A codon with several possible products yields X. Supply a 64-character TCAG-ordered table to change genetic code. Translation takes linear time and constant scratch space.

For a spliced coding sequence pass CDS indices in transcription order to `crpx_gff3_cds_new()`. Select one transcript using the Parent attributes. Provide embedded or attached sequence data. The function checks intervals, strand and phases, trims the initial phase and keeps bases completing codons at later junctions. Free the joined coding sequence with `free()`.

- [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi) gives the standard and alternative translation tables.
- [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) defines strand-relative CDS phase.
