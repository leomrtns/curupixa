# Affine alignment

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`. [affine.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/affine.h) declares the input, options, workspace and result.

Align two ordered series when corresponding observations occur at different offsets. An alignment pairs some observations in order and leaves gaps for the rest. With an affine gap cost you can charge more for starting a gap than for extending it by one observation. The score is the sum of paired scores minus the costs of all gap runs.

| What do you need? | Start here |
| --- | --- |
| A score for each candidate target | [Score and traceback](#score-and-traceback) · `crpx_affine_score()` |
| The actual row pairs and gaps | [Score and traceback](#score-and-traceback) · `crpx_affine_align()` |
| BLOSUM, PAM, 3Di or a custom alphabet | [Labelled score tables](#labelled-score-tables) · `crpx_score_matrix_read()` |
| Estimate and save log-odds scores | [Estimating score tables](#estimating-score-tables) · `crpx_pair_counts_add()`, `crpx_score_matrix_new_from_pair_counts()`, `crpx_score_matrix_write()` |
| Many comparisons against one vector series | [Repeated vector comparisons](#repeated-vector-comparisons) · `crpx_affine_pack_target()` |
| A substitution table, vector score or custom function | [Pair scores](#pair-scores) · `crpx_affine_input` |
| A specific interval or a restricted search | [Endpoints and bands](#endpoints-and-bands) · `crpx_affine_options_init()` |
| Recurrences, ties and memory requirements | [Algorithm](#algorithm) |

## Score and traceback

Suppose three measurements form a query. We want to locate them in a longer recording. Here the rows are two-dimensional directions, and the target has one extra measurement at the start. Cosine similarity is one for the same direction. Subtracting 0.5 gives a reward of 0.5 for a perfect match and a cost of 0.5 for perpendicular vectors.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {1,0, 0,1, -1,0};
  double y[] = {0,-1, 2,0, 0,3, -2,0};
  crpx_affine_input in = {0};
  in.n = 3;
  in.m = 4;
  in.metric = CRPX_AFFINE_COSINE;
  in.width = 2;
  in.x = x;
  in.y = y;
  in.offset = -0.5;

  crpx_affine_options o;
  crpx_affine_options_init(&o);
  o.mode = CRPX_AFFINE_FIT;  /* Allow unpaired target ends. */
  crpx_affine_workspace *w = NULL;
  if (crpx_affine_workspace_new(&w) != CRPX_OK) return 1;

  /* Screen by score. Recover a path only for a promising hit. */
  double score;
  crpx_status s = crpx_affine_score(&in, &o, w, &score);
  if (s == CRPX_OK && score > 1) {
    crpx_affine_result *r = NULL;
    s = crpx_affine_align(&in, &o, w, &r);
    if (s == CRPX_OK)
      printf("score %.1f, target [%zu,%zu), path %s\n",
             r->score, r->second_begin, r->second_end, r->path);
    crpx_affine_result_free(r);
  }
  crpx_affine_workspace_free(w);
  return s == CRPX_OK ? 0 : 1;
}
```

The output is `score 1.5, target [1,4), path MMM`. Start at the zero-based indices `first_begin` and `second_begin`. Read `length` operations from `path`. An `M` consumes one row from each series, including mismatches. A `D` consumes only the first series, an `I` only the second. At the end the indices equal `first_end` and `second_end`, both exclusive. The returned string also has a terminating zero.

If you already need a path, call `crpx_affine_align()` directly. The two calls each perform a search. Supply a separate workspace to each worker or pass `NULL` for temporary storage. The workspace retains the largest buffers used so far. Each result owns its path independently of the workspace. Check the status before using outputs. A failed alignment leaves the result pointer null.

## Pair scores

Zero-initialise `crpx_affine_input` and supply lengths `n` and `m`. Each score receives the same additive `offset`. This changes the relative reward for pairing rows and can alter the best path.

| `metric` after `CRPX_AFFINE_` | Required data | Score before adding `offset` |
| --- | --- | --- |
| `DOT` | `x` and `y` with `width` columns each | $x_i^\top y_j$ |
| `COSINE` | Same arrays with finite, non-zero row norms | $x_i^\top y_j/(\Vert x_i\Vert\Vert y_j\Vert)$ |
| `NEGATIVE_SQUARED_L2` | Same arrays | $-\Vert x_i-y_j\Vert^2$ |
| `TABLE` | `first` and `second` arrays of `size_t` labels and a square `table` | Entry at row `first[i]` and column `second[j]` |
| `BYTE_TABLE` | `first_bytes` and `second_bytes` arrays of `uint8_t` codes, square `table` | Table entry for two codes in $[0,\text{width})$ |
| `PACKED_DOT` | Ordinary rows in `x`, packed target in `y` | Dot product of the original rows |
| `SPAN` | `span` function and optional `context` | Scores for consecutive pairs in one row |
| `CALLBACK` | `pair` function and optional `context` | Score supplied for indices `i` and `j` |

Store finite numbers in row-major order. For table scoring set `width` to the alphabet size. Labels start at zero. Both inputs must use the same mapping. For example, a run of [spherical e-means](centroids.md) on pooled rows gives a common set of directions. Their pairwise dot products form a score table. Replacing each row by the nearest centre is an approximation. You can evaluate its effect by comparing the row pairs to those obtained from the original vectors.

This second example scores a pair of integer sequences. Changing the input to a callback gives the same result. A callback can also read application-specific objects through `context`. Return a failing status to stop the search.

```c
#include <curupixa/core.h>
#include <stdio.h>

static crpx_status score_pair(void *context, size_t i, size_t j, double *score)
{
  const crpx_affine_input *a = context;
  *score = a->first[i] == a->second[j] ? 2 : -1;
  return CRPX_OK;
}

int main(void)
{
  size_t x[] = {0,1}, y[] = {0,0,0,1};
  double table[] = {2,-1, -1,2};
  crpx_affine_input a = {0};
  a.n = 2;
  a.m = 4;
  a.metric = CRPX_AFFINE_TABLE;
  a.width = 2;
  a.first = x;
  a.second = y;
  a.table = table;
  double by_table, by_callback;
  /* NULL options select global alignment with open=1 and extend=0.1. */
  if (crpx_affine_score(&a, NULL, NULL, &by_table) != CRPX_OK) return 1;
  a.metric = CRPX_AFFINE_CALLBACK;
  a.pair = score_pair;
  a.context = &a;
  if (crpx_affine_score(&a, NULL, NULL, &by_callback) != CRPX_OK) return 1;
  printf("%.1f %.1f\n", by_table, by_callback);
  return 0;
}
```

Both scores are 2.9. Two identical pairs earn 4 and a run of two gaps costs 1.1.

With `CRPX_AFFINE_SPAN`, supply `a.span` in place of `a.pair`. Curupixá calls `span(context, i, first_j, count, scores)` once per row containing candidate pairs. For each `k` from zero to `count-1`, write the finite score for pair `(i, first_j + k)` into `scores[k]`. Only the part inside the band is requested. The temporary array belongs to the workspace. This interface lets an application combine several measurements for a whole row or use vector instructions. Returning an error interrupts the search. Use named fields when initialising inputs, since the callback pointers and the two label representations now occupy unions.

## Labelled score tables

For a fixed reward or penalty for each pair of symbols, pass a file path to `crpx_score_matrix_read()`. The default installation directory is `<prefix>/share/curupixa/matrices/`. Call `crpx_matrix_get_data_directory()` for the directory and append the file name to form a path. Set `CURUPIXA_MATRIX_DIR` in the application environment before starting threads to override the directory. The returned string is borrowed. Explicit paths work independently of the setting. The [source tables](https://github.com/leomrtns/curupixa/tree/main/matrices) contain five BLOSUM (blocks substitution matrix) tables (BLOSUM45, BLOSUM50, BLOSUM62, BLOSUM80 and BLOSUM90) and three point accepted mutation matrices (PAM30, PAM70 and PAM250). Choose the gap costs in the same units as the table. BLOSUM45, BLOSUM50 and PAM250 use thirds of a bit and the others use half bits. A score of 4 in BLOSUM62 corresponds to a log odds of two bits, or about four times the background odds.

Pass the path to `BLOSUM62` as the first argument to this example. The two input sequences are `AW` and `AR`. The example chooses gap costs of 11 and 1 table units.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(int argc, char **argv)
{
  if (argc != 2) return 1;
  crpx_score_matrix *m = NULL;
  crpx_status s = crpx_score_matrix_read(argv[1], &m);
  uint8_t x[2], y[2];
  /* Look up the codes once. The ordering depends on the file. */
  if (!s) s = crpx_score_matrix_find_code(m, "A", &x[0]);
  if (!s) s = crpx_score_matrix_find_code(m, "W", &x[1]);
  if (!s) s = crpx_score_matrix_find_code(m, "R", &y[1]);
  if (!s) {
    y[0] = x[0];
    crpx_affine_input a = {0};
    a.n = a.m = 2;
    a.metric = CRPX_AFFINE_BYTE_TABLE;
    a.first_bytes = x;
    a.second_bytes = y;
    a.width = m->width;
    a.table = m->scores;
    crpx_affine_options o;
    crpx_affine_options_init(&o);
    o.open = 11;
    o.extend = 1;
    double score;
    s = crpx_affine_score(&a, &o, NULL, &score);
    if (!s) printf("score %.1f\n", score);
  }
  crpx_score_matrix_free(m);
  return s != CRPX_OK;
}
```

BLOSUM62 gives $4-3=1$. Keep the loaded table for all comparisons, sharing it read-only across workers. For long sequences of single-byte symbols, prepare a lookup array once from `m->labels`, flagging absent symbols explicitly. A direct call to `crpx_score_matrix_find_code()` scans up to $q$ labels and returns `CRPX_ERROR_NOT_FOUND` for an unknown symbol. A table with $q$ labels needs $q^2$ doubles and $16q$ label bytes plus the descriptor. Only requested tables are loaded.

### File format

Put 1 to 256 unique, case-sensitive labels of up to 15 bytes on the first data line. Supply one row per label in any order, with scores in header order. Separate fields with whitespace. A `#` begins a comment. Use finite numbers with a decimal point. The reader accepts asymmetric scores and rejects duplicate, missing, extra or malformed rows with `CRPX_ERROR_PARSE`. A failed read leaves the output pointer null. Reading takes linear time in the file size plus $O(q^2)$ label comparisons. For example, a custom table for two codons could contain

```text
    AAA AAG
AAA   3   1
AAG   1   4
```

DNA ambiguity codes require explicit labels and scores if they occur in the input. For the 3Di structural alphabet, supply Foldseek's [mat3di.out](https://github.com/steineggerlab/foldseek/blob/master/data/mat3di.out) separately. Each symbol represents a structural environment even when its letter also names an amino acid. The reader uses the printed scores and ignores calibration comments. A probability of substitution over a branch requires an [evolutionary model in Phylogenetics](sequences.md#protein-matrices).

### Estimating score tables

To score matches between two alphabets with the same labels, count paired observations and compare their joint frequencies with the frequencies expected under independence. For example, each column below contains one pair of binary states. With symmetric counting the total weight for an unequal pair is shared equally between its two orientations.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  const char *labels[] = {"A", "B"};
  uint8_t first[]  = {0,0,0,0,1,1,1,1};
  uint8_t second[] = {0,0,0,1,0,1,1,1};
  double counts[4] = {0};
  crpx_score_matrix *m = NULL;
  /* Repeat this call to accumulate evidence across aligned blocks. */
  crpx_status s = crpx_pair_counts_add(2, first, second, 8, NULL, true, counts);
  /* Every pair has support, so use zero pseudocount and two units per bit. */
  if (!s) s = crpx_score_matrix_new_from_pair_counts(2, labels, counts, 0, 2, &m);
  if (!s) s = crpx_score_matrix_write("pairs.txt", m);
  if (!s) printf("AA %.3f, AB %.3f\n", m->scores[0], m->scores[1]);
  crpx_score_matrix_free(m);
  return s != CRPX_OK;
}
```

The expected output is `AA 1.170, AB -2.000`. The counts are 3, 1, 1 and 3 in row order. Under independence the expected count is 2 per cell. For counts $C_{ij}$, pseudocount $a$ per ordered cell and units per bit $u$, set $D_{ij}=C_{ij}+a$. A dot in a subscript denotes summation over that index. The unrounded score is
$$
S_{ij}=u\log_2\frac{D_{ij}D_{\cdot\cdot}}{D_{i\cdot}D_{\cdot j}}.
$$
Each smoothed count must be positive for finite scores. Choose $a>0$ for sparse samples and report it with the scale. Use one count array per worker. The optional weights array has one non-negative value per pair. Zero skips the position, including any placeholder codes for gaps. Set `symmetric=false` for directed observations. Accumulating $L$ pairs takes $O(L)$ time and constant scratch. Discard partial counts on arithmetic failure.

To reproduce a BLOSUM-style weighting for one aligned block, group closely related rows first. For each pair of different groups of sizes $r$ and $s$, count each of the $rs$ cross-group sequence pairs with weight $1/(rs)$ per retained column. Omit comparisons inside a group. The same calculation works for paired structural states from a 3Di alignment. The caller chooses the blocks, grouping, gap treatment and reference pairs. These decisions determine which population the scores describe.

For an existing transition matrix $P$ and positive background probabilities $b$, `crpx_score_matrix_new_from_transition_probabilities()` computes $u\log_2(P_{ij}/b_j)$. Pass positive stochastic rows and a probability vector. For PAM-style scores at a chosen distance, evaluate a fitted substitution process at that distance and use its equilibrium frequencies as the background. For example, the Dayhoff process at 2.5 expected changes per site gives a comparison at 250 PAM units. Historical tables can use different rounding and frequency conventions. For empirical transitions from observed pairs see [estimating Markov matrices](numerics.md#estimating-markov-matrices).

Use `crpx_score_matrix_new(q, labels, values, &m)` to copy any finite square table, including raw transition probabilities. All three constructors accept 1–256 distinct labels in file order and take $O(q^2)$ time and storage. A failed constructor sets the result to `NULL`. The writer replaces the named file, selecting compression by suffix. Loading a table preserves its numerical values. Record its interpretation and units separately because the text format carries labels and numbers only.

## Repeated vector comparisons

For many cosine comparisons, normalise each vector once with `crpx_normalise_rows()` from [numerics.h](numerics.md#linear-algebra). Then use `CRPX_AFFINE_DOT` on the normalised rows. For a repeatedly used target, `crpx_affine_pack_target()` groups eight adjacent rows by coordinate so the compiler can evaluate independent dot products together. The final incomplete group remains in row order. The output occupies exactly as many doubles as the input. Preparation takes linear time and requires separate input and output buffers. You may release the original target afterwards.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double target[] = {0,2, 2,0, 0,1, 2,2, -1,0, 1,1, 0,-1, 2,1};
  double packed[16], query[] = {3,0, 0,5};
  /* Prepare the target outside the query loop. */
  crpx_status s = crpx_normalise_rows(target, 8, 2, target);
  if (!s) s = crpx_affine_pack_target(target, 8, 2, packed);
  crpx_affine_input a = {0};
  a.metric = CRPX_AFFINE_PACKED_DOT;
  a.width = 2;
  a.m = 8;
  a.y = packed;
  crpx_affine_options o;
  crpx_affine_options_init(&o);
  o.mode = CRPX_AFFINE_FIT;
  /* Repeat from here for each query. Reuse a workspace for large batches. */
  if (!s) s = crpx_normalise_rows(query, 2, 2, query);
  a.n = 2;
  a.x = query;
  double score;
  if (!s) s = crpx_affine_score(&a, &o, NULL, &score);
  if (!s) printf("%.1f\n", score);
  return s != CRPX_OK;
}
```

The score is 2.0 because target rows 1 and 2 point in the two query directions. Share the packed target read-only. Supply one workspace per worker. Both row callbacks and packed scoring use up to one extra row of doubles, reusing the space otherwise used for cosine norms. The two dot metrics use the supplied values directly. Rounding and the clipping of direct cosine scores to $[-1,1]$ can affect ties. With very narrow bands or short targets there may be few complete groups to process.

## Endpoints and bands

Prefix coordinates $(i,j)$ count rows already consumed. The mode determines which prefixes may begin and end a path.

| `mode` | Start | End |
| --- | --- | --- |
| `CRPX_AFFINE_GLOBAL` | $(0,0)$ | $(n,m)$ |
| `CRPX_AFFINE_FIT` | Any $(0,j)$ | Any $(n,j)$ |
| `CRPX_AFFINE_LOCAL` | Any cell | Any cell |

To require a paired column between opposite gap runs, choose `CRPX_AFFINE_GLOBAL_SEPARATED`, `CRPX_AFFINE_FIT_SEPARATED` or `CRPX_AFFINE_LOCAL_SEPARATED`. These preserve the corresponding endpoints above and omit the $I$ to $D$ and $D$ to $I$ transitions below. For two single symbols scoring $-5$ with opening cost 1, global mode can score $-2$ with two opposite gaps. Separated global mode must pair the symbols and scores $-5$. Check endpoint and tie conventions separately when comparing implementations.

Fit mode consumes the whole first series and skips unused ends of the second for free. Local mode allows an empty path with score zero. When all pair scores are non-positive, as with unshifted negative squared distances, a positive offset may be needed for a useful local match. Empty series are permitted. A global alignment against an empty series pays for one gap run if the other series has any rows.

By default `radius=SIZE_MAX` searches the full grid. A finite radius $r$ permits cells satisfying $|j-i-b|\le r$ with `diagonal` $b$ between $-n$ and $m$. For the first example, `o.diagonal = 1` and `o.radius = 0` restrict the search to the three pairs shown. A positive diagonal places the query later in the target. This matches the lag convention of [cross-correlation](transforms.md). The band must contain all required endpoints. An impossible band returns `CRPX_ERROR_NOT_FOUND`.

A successful banded search gives the optimum within the band. Long insertions or deletions can move a better path outside it. Widen the band or compare with a full search to check the approximation. The [vector-align example](https://github.com/leomrtns/curupixa-apps/blob/main/docs/vector-align.md) measures both score loss and agreement of row pairs.

## Algorithm

Let $M,D,I$ denote the best scores ending in a paired column, a first-only column or a second-only column. A gap of length $L$ costs $g+(L-1)e$ for non-negative opening cost $g$ and extension cost $e$. With $s_{ij}$ the score for rows $i-1$ and $j-1$, the interior recurrence is
$$
\begin{aligned}
M_{ij}&=s_{ij}+\max(M_{i-1,j-1},D_{i-1,j-1},I_{i-1,j-1}),\\
D_{ij}&=\max(M_{i-1,j}-g,I_{i-1,j}-g,D_{i-1,j}-e),\\
I_{ij}&=\max(M_{i,j-1}-g,D_{i,j-1}-g,I_{i,j-1}-e).
\end{aligned}
$$
Set unavailable predecessors to negative infinity. At permitted starts, include zero as a candidate for $M$. This allows a local path to restart. The recurrence allows a deletion immediately followed by an insertion, or the reverse, each paying its own opening cost. These paths can win for severe mismatches. Extending the same run always costs $e$, including when $e>g$.

For tied end scores the first endpoint in row order wins, with priority $M,D,I$ within a cell. For gaps, tied predecessors favour opening from $M$, then switching direction, then extending. A local paired score of zero restarts the path. Alternative optimal paths can pair different observations.

For $w=\min(m+1,2r+1)$ or $w=m+1$ without a band, two rolling rows use $O(w)$ scores. Traceback stores one byte per allocated cell, $(n+1)w$ bytes, plus at most $n+m$ path operations and a terminator. Each byte encodes a predecessor for each state. After input validation, table scoring costs $O((n+1)w)$ time. Vector scoring multiplies the per-pair cost by the dimension. Cosine scoring additionally stores $n+m$ norms. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_affine.c) enumerate paths independently on short series and recompute scores from returned operations.

### Measurements

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/affine.c) compares two synthetic series of 256 rows with 128 coordinates, using full global search and one worker. The [five runs](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/affine.tsv) report CPU time on an AMD EPYC 9V74 with GCC 14.2 at `-O3`. Median times per search were 35.70 ms for direct cosine, 10.31 ms for dot products on unit rows and 2.83 ms for packed dot products. Each figure excludes one-time preparation. The scores agreed within $10^{-10}$. Normalising both inputs took a median 0.33 ms and packing the target took 0.54 ms, each paid once. Packing used a separate 256 KiB buffer. After warm-up, score calls used the retained workspace without further allocations. Using a row callback for the same scalar loop gave no measurable improvement over the pair callback. These timings apply to this input shape and machine. The layout follows the grouping of target vectors in [Sumaúma](https://github.com/leomrtns/sumauma/blob/4f685b2fc0d96dbf7e6e2cdca076b84ede5b4559/src/alignment.c#L161-L227).

For the separate [bounded edit search](files.md#bounded-global-edit-distance), two 2,048-byte strings at distance 21 and limit 32 required 67 caller-supplied scratch entries (536 bytes here). Median times were 3.77 microseconds for the wavefront and 14.88 ms for full dynamic programming. This favourable example contains long exact matches. Compile the benchmark with assertions enabled. Define `BASELINE` to compare the original operations against commit `30b6ddc`.

### References

- [Henikoff and Henikoff (1992)](https://doi.org/10.1073/pnas.89.22.10915) estimate substitution scores from conserved protein blocks.
- Dayhoff, Schwartz and Orcutt (1978), *A model of evolutionary change in proteins*, describe the accepted mutation model behind PAM scores.
- [NCBI score tables](https://github.com/ncbi/ncbi-cxx-toolkit-public/tree/1120b446567bc431c0a56e3edcdb2b836d04f360/src/util/tables) provide the public-domain numerical values and scale factors. The distributed files record authors and original sources.
- [van Kempen et al. (2024)](https://doi.org/10.1038/s41587-023-01773-0) describe the 3Di alphabet and structural search in Foldseek.
- [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9) derives dynamic programming with affine gap costs.
- [Smith and Waterman (1981)](https://doi.org/10.1016/0022-2836(81)90087-5) describe optimal local alignment by allowing restarts.
- [Altschul and Erickson (1986)](https://doi.org/10.1007/BF02462326) explain why traceback must retain information about the gap states.
