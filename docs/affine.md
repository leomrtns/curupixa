# Affine alignment

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`. [affine.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/affine.h) declares the input, options, workspace and result.

Align two ordered series when corresponding observations occur at different offsets. An alignment pairs some observations in order and leaves gaps for the rest. With an affine gap cost you can charge more for starting a gap than for extending it by one observation. The score is the sum of paired scores minus the costs of all gap runs.

| What do you need? | Start here |
| --- | --- |
| A score for each candidate target | [Score and traceback](#score-and-traceback) · `crpx_affine_score()` |
| The actual row pairs and gaps | [Score and traceback](#score-and-traceback) · `crpx_affine_align()` |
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

## Endpoints and bands

Prefix coordinates $(i,j)$ count rows already consumed. The mode determines which prefixes may begin and end a path.

| `mode` | Start | End |
| --- | --- | --- |
| `CRPX_AFFINE_GLOBAL` | $(0,0)$ | $(n,m)$ |
| `CRPX_AFFINE_FIT` | Any $(0,j)$ | Any $(n,j)$ |
| `CRPX_AFFINE_LOCAL` | Any cell | Any cell |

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

### References

- [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9) derives dynamic programming with affine gap costs.
- [Smith and Waterman (1981)](https://doi.org/10.1016/0022-2836(81)90087-5) describe optimal local alignment by allowing restarts.
- [Altschul and Erickson (1986)](https://doi.org/10.1007/BF02462326) explain why traceback must retain information about the gap states.
