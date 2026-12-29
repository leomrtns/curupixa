/* SPDX-License-Identifier: MIT */
/* Gotoh alignment for ordered rows. Keeping all three predecessor states avoids the
   ambiguity of tracing back through a single matrix of best scores. */
#include "affine.h"
#include "numerics_internal.h"

enum { MATCH, DELETE_FIRST, INSERT_SECOND, STOP };
typedef struct {
  double value[3];
} scores;
static const scores absent = {{-INFINITY, -INFINITY, -INFINITY}};

struct crpx_affine_workspace {
  scores *rows;
  double *scratch;
  unsigned char *trace;
  size_t columns, capacity, cells;
};

void
crpx_affine_options_init (crpx_affine_options *options)
{
  if (options) *options = (crpx_affine_options){CRPX_AFFINE_GLOBAL, 1, .1, 0, SIZE_MAX};
}

crpx_status
crpx_affine_workspace_new (crpx_affine_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}

static void
release_buffers (crpx_affine_workspace *workspace)
{
  free (workspace->rows);
  free (workspace->trace);
  free (workspace->scratch);
}

void
crpx_affine_workspace_free (crpx_affine_workspace *workspace)
{
  if (workspace) release_buffers (workspace);
  free (workspace);
}

void
crpx_affine_result_free (crpx_affine_result *r)
{
  if (r) free (r->path);
  free (r);
}

static crpx_status
alignment_error (crpx_status status, const char *reason)
{
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__, reason);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
validate_alignment (const crpx_affine_input *in, const crpx_affine_options *options)
{
  if (!in || (unsigned)options->mode > CRPX_AFFINE_LOCAL || !(options->open >= 0) || !isfinite (options->open) ||
      !(options->extend >= 0) || !isfinite (options->extend) || !isfinite (in->offset))
    return alignment_error (CRPX_ERROR_INVALID_ARGUMENT,
                 "Supply ordered inputs, a finite score offset and finite non-negative gap costs.");
  size_t n = in->n, m = in->m, d = in->width;
  if (n > PTRDIFF_MAX || m > PTRDIFF_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (options->radius != SIZE_MAX && (options->diagonal < -(ptrdiff_t)n || options->diagonal > (ptrdiff_t)m))
    return alignment_error (CRPX_ERROR_OUT_OF_RANGE, "The requested diagonal lies outside the alignment grid.");
  if (in->metric == CRPX_AFFINE_CALLBACK)
    return in->pair ? CRPX_OK : alignment_error (CRPX_ERROR_INVALID_ARGUMENT, "Supply a pair scoring function.");
  if (in->metric == CRPX_AFFINE_SPAN)
    return in->span ? CRPX_OK : alignment_error (CRPX_ERROR_INVALID_ARGUMENT, "Supply a row scoring function.");
  if (in->metric == CRPX_AFFINE_TABLE || in->metric == CRPX_AFFINE_BYTE_TABLE) {
    int bytes = in->metric == CRPX_AFFINE_BYTE_TABLE;
    int missing = bytes ? (n && !in->first_bytes) || (m && !in->second_bytes) : (n && !in->first) || (m && !in->second);
    if (missing || (bytes && d > 256) || !crpx_numerics_valid (in->table, d, d))
      return alignment_error (CRPX_ERROR_INVALID_ARGUMENT, "Supply two label arrays and a finite square score table.");
    if (!bytes && (n > SIZE_MAX / sizeof (size_t) || m > SIZE_MAX / sizeof (size_t)))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    for (size_t i = 0; i < n; i++)
      if ((bytes ? in->first_bytes[i] : in->first[i]) >= d)
        return alignment_error (CRPX_ERROR_OUT_OF_RANGE, "First input has a label outside the score table.");
    for (size_t j = 0; j < m; j++)
      if ((bytes ? in->second_bytes[j] : in->second[j]) >= d)
        return alignment_error (CRPX_ERROR_OUT_OF_RANGE, "Second input has a label outside the score table.");
  } else if ((unsigned)in->metric > CRPX_AFFINE_PACKED_DOT || !d || (n && !crpx_numerics_valid (in->x, n, d)) ||
             (m && !crpx_numerics_valid (in->y, m, d)))
    return alignment_error (CRPX_ERROR_INVALID_ARGUMENT,
                            "Check the alignment metric, row dimensions and finite vector entries.");
  return CRPX_OK;
}

static crpx_status
reserve_alignment_buffers (crpx_affine_workspace *workspace, const crpx_affine_input *in, size_t width, int trace)
{
  if (width > SIZE_MAX / 2 / sizeof (scores) || (trace && width > SIZE_MAX / (in->n + 1)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (width > workspace->columns) {
    scores *p = realloc (workspace->rows, 2 * width * sizeof (*p));
    if (!p) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->rows = p;
    workspace->columns = width;
  }
  if (trace && (in->n + 1) * width > workspace->cells) {
    unsigned char *p = realloc (workspace->trace, (in->n + 1) * width);
    if (!p) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->trace = p;
    workspace->cells = (in->n + 1) * width;
  }
  /* Row scores and cosine norms never need storage at the same time. */
  int by_row = in->metric == CRPX_AFFINE_SPAN || in->metric == CRPX_AFFINE_PACKED_DOT;
  if (!by_row && in->metric != CRPX_AFFINE_COSINE) return CRPX_OK;
  size_t count = by_row ? width : in->n + in->m;
  if (count > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (count > workspace->capacity) {
    double *p = realloc (workspace->scratch, count * sizeof (*p));
    if (!p) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->scratch = p;
    workspace->capacity = count;
  }
  if (by_row) return CRPX_OK;
  /* Compute lengths once. Divide components before multiplication to avoid overflowing the dot product. */
  for (size_t i = 0; i < count; i++) {
    const double *row = i < in->n ? in->x + i * in->width : in->y + (i - in->n) * in->width;
    double norm = 0;
    for (size_t k = 0; k < in->width; k++) norm = hypot (norm, row[k]);
    if (norm == 0 || !isfinite (norm))
      return alignment_error (CRPX_ERROR_NUMERIC, "Cosine scoring requires finite, non-zero row norms.");
    workspace->scratch[i] = norm;
  }
  return CRPX_OK;
}

/* Keep incomplete final groups in row order to avoid padding short targets. */
enum { LANES = 8 };
crpx_status
crpx_affine_pack_target (const double *y, size_t m, size_t d, double *packed)
{
  if (!packed || packed == y || !crpx_numerics_valid (y, m, d))
    return alignment_error (CRPX_ERROR_INVALID_ARGUMENT, "Supply finite target rows and a separate packing buffer.");
  size_t j = 0;
  for (; j + LANES <= m; j += LANES)
    for (size_t k = 0; k < d; ++k)
      for (size_t l = 0; l < LANES; ++l) packed[j * d + k * LANES + l] = y[(j + l) * d + k];
  for (size_t k = j * d; k < m * d; ++k) packed[k] = y[k];
  return CRPX_OK;
}

static void
packed_dots (const crpx_affine_input *in, size_t i, size_t j, size_t stop, double *out)
{
  size_t d = in->width;
  const double *x = in->x + i * d;
  while (j < stop) {
    size_t start = j - j % LANES;
    const double *y = in->y + start * d;
    if (j == start && stop - j >= LANES) {
      /* Independent accumulators preserve coordinate order and allow portable SIMD. */
      double sums[LANES] = {0};
      for (size_t k = 0; k < d; ++k)
        for (size_t l = 0; l < LANES; ++l) sums[l] += x[k] * y[k * LANES + l];
      for (size_t l = 0; l < LANES; ++l) *out++ = sums[l];
      j += LANES;
    } else {
      /* A band can begin or end inside a packed group. */
      size_t stride = start + LANES <= in->m ? LANES : 1;
      y += (j - start) * (stride == 1 ? d : 1);
      double sum = 0;
      for (size_t k = 0; k < d; ++k) sum += x[k] * y[k * stride];
      *out++ = sum;
      ++j;
    }
  }
}

static inline crpx_status
pair_score (const crpx_affine_input *in, const double *norm, size_t i, size_t j, double *out)
{
  size_t d = in->width;
  double s = 0;
  if (in->metric == CRPX_AFFINE_TABLE) s = in->table[in->first[i] * d + in->second[j]];
  else if (in->metric == CRPX_AFFINE_BYTE_TABLE) s = in->table[in->first_bytes[i] * d + in->second_bytes[j]];
  else if (in->metric == CRPX_AFFINE_CALLBACK) {
    s = NAN;
    crpx_status status = in->pair (in->context, i, j, &s);
    if (status) return status;
  } else {
    const double *x = in->x + i * d, *y = in->y + j * d;
    if (in->metric == CRPX_AFFINE_COSINE) {
      double a = norm[i], b = norm[in->n + j];
      for (size_t k = 0; k < d; k++) s += (x[k] / a) * (y[k] / b);
      if (isfinite (s)) s = fmin (1, fmax (-1, s));
    } else if (in->metric == CRPX_AFFINE_DOT) {
      for (size_t k = 0; k < d; k++) s += x[k] * y[k];
    } else {
      for (size_t k = 0; k < d; k++) s -= (x[k] - y[k]) * (x[k] - y[k]);
    }
  }
  *out = s + in->offset;
  return isfinite (*out) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

/* Row interval [lo,hi). Using unsigned arithmetic and testing against the
   remaining width avoids signed overflow at a displaced diagonal. */
typedef struct {
  size_t lo, hi;
} interval;
static inline interval
row_band (size_t i, size_t m, const crpx_affine_options *options)
{
  if (options->radius == SIZE_MAX) return (interval){0, m + 1};
  size_t r = options->radius, shift = options->diagonal < 0 ? (size_t)-options->diagonal : 0;
  if (i < shift) {
    size_t left = shift - i;
    if (r < left) return (interval){0, 0};
    return (interval){0, r - left >= m ? m + 1 : r - left + 1};
  }
  size_t j = i - shift + (options->diagonal > 0 ? (size_t)options->diagonal : 0);
  return (interval){j > r ? j - r : 0, j >= m || r >= m - j ? m + 1 : j + r + 1};
}

static inline unsigned
best_state (scores v)
{
  unsigned k = v.value[1] > v.value[0] ? 1 : 0;
  return v.value[2] > v.value[k] ? 2 : k;
}

/* Open from a pair or, if allowed, the opposite gap. Opening from the same state would
   silently replace the extension cost when opening a gap is cheaper. */
static inline unsigned
extend_or_open_gap (scores v, unsigned state, const crpx_affine_options *options, int separated, double *value)
{
  unsigned other = 3 - state;
  unsigned prev = !separated && v.value[other] > v.value[MATCH] ? other : MATCH;
  *value = v.value[prev] - options->open;
  double extend = v.value[state] - options->extend;
  if (extend > *value) {
    *value = extend;
    return state;
  }
  /* Distinguish an overflowing gap from an unreachable cell. */
  if (*value == -INFINITY && (v.value[prev] != -INFINITY || v.value[state] != -INFINITY)) return STOP;
  return prev;
}

typedef struct {
  size_t i, j;
  unsigned state;
  double value;
} endpoint;
static crpx_status
fill_alignment_rows (const crpx_affine_input *in, const crpx_affine_options *options, crpx_affine_workspace *workspace,
                     size_t width, int trace, int separated, endpoint *end)
{
  int by_row = in->metric == CRPX_AFFINE_SPAN || in->metric == CRPX_AFFINE_PACKED_DOT;
  interval prev = {0, 0};
  scores *above = workspace->rows, *row = above + width;
  for (size_t i = 0; i <= in->n; i++) {
    interval now = row_band (i, in->m, options);
    /* Intersect this row with the preceding row shifted by one paired column. */
    size_t begin = now.lo > prev.lo + 1 ? now.lo : prev.lo + 1;
    size_t stop = now.hi < prev.hi + 1 ? now.hi : prev.hi + 1;
    if (i && in->metric == CRPX_AFFINE_PACKED_DOT && begin < stop) {
      packed_dots (in, i - 1, begin - 1, stop - 1, workspace->scratch);
    } else if (i && in->metric == CRPX_AFFINE_SPAN && begin < stop) {
      for (size_t k = 0; k < stop - begin; ++k) workspace->scratch[k] = NAN;
      crpx_status status = in->span (in->context, i - 1, begin - 1, stop - begin, workspace->scratch);
      if (status) return alignment_error (status, "The alignment row scoring function failed.");
    }
    for (size_t j = now.lo; j < now.hi; j++) {
      size_t col = j - now.lo;
      scores here = absent;
      unsigned pm = STOP, pd = STOP, pi = STOP;
      if (i && j >= begin && j < stop) {
        scores diagonal = above[j - 1 - prev.lo];
        pm = best_state (diagonal);
        double s;
        if (by_row) {
          s = workspace->scratch[j - begin] + in->offset;
          if (!isfinite (s))
            return alignment_error (CRPX_ERROR_NUMERIC, "Expected a finite score for every pair in the row.");
        } else {
          crpx_status status = pair_score (in, workspace->scratch, i - 1, j - 1, &s);
          if (status) return alignment_error (status, "A pair score failed or exceeded the numerical range.");
        }
        if (diagonal.value[pm] != -INFINITY) {
          here.value[MATCH] = diagonal.value[pm] + s;
          if (!isfinite (here.value[MATCH])) return alignment_error (CRPX_ERROR_NUMERIC, "Alignment score overflow.");
        }
      }
      if ((i == 0 && (j == 0 || options->mode == CRPX_AFFINE_FIT)) ||
          (options->mode == CRPX_AFFINE_LOCAL && here.value[MATCH] <= 0)) {
        here.value[MATCH] = 0;
        pm = STOP;
      }
      if (i && j >= prev.lo && j < prev.hi)
        pd = extend_or_open_gap (above[j - prev.lo], DELETE_FIRST, options, separated, &here.value[DELETE_FIRST]);
      if (col) pi = extend_or_open_gap (row[col - 1], INSERT_SECOND, options, separated, &here.value[INSERT_SECOND]);
      if ((col && pi == STOP) || (i && j >= prev.lo && j < prev.hi && pd == STOP))
        return alignment_error (CRPX_ERROR_NUMERIC, "Cumulative gap cost exceeds the numerical range.");
      row[col] = here;
      /* Two bits per state select one of three predecessors or the start. */
      if (trace) workspace->trace[i * width + col] = (unsigned char)(pm | (pd << 2) | (pi << 4));
      if (options->mode == CRPX_AFFINE_LOCAL || (i == in->n && (options->mode == CRPX_AFFINE_FIT || j == in->m))) {
        unsigned state = best_state (here);
        if (here.value[state] > end->value) *end = (endpoint){i, j, state, here.value[state]};
      }
    }
    prev = now;
    scores *swap = above;
    above = row;
    row = swap;
  }
  if (end->value == -INFINITY)
    return alignment_error (CRPX_ERROR_NOT_FOUND, "No complete path in this band. Widen it or use full alignment.");
  return CRPX_OK;
}

static crpx_status
trace_alignment (const crpx_affine_input *in, const crpx_affine_options *options, const unsigned char *trace,
                 size_t width, endpoint end, crpx_affine_result **out)
{
  crpx_affine_result *r = calloc (1, sizeof (*r));
  if (!r) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  r->first_end = end.i;
  r->second_end = end.j;
  r->score = end.value;
  r->path = malloc (end.i + end.j + 1);
  if (!r->path) {
    free (r);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  while (1) {
    interval row = row_band (end.i, in->m, options);
    unsigned code = trace[end.i * width + (end.j - row.lo)];
    unsigned prev = (code >> (2 * end.state)) & 3;
    if (prev == STOP) break;
    r->path[r->length++] = "MDI"[end.state];
    if (end.state != INSERT_SECOND) end.i--;
    if (end.state != DELETE_FIRST) end.j--;
    end.state = prev;
  }
  r->first_begin = end.i;
  r->second_begin = end.j;
  for (size_t i = 0; i < r->length / 2; i++) {
    char tmp = r->path[i];
    r->path[i] = r->path[r->length - 1 - i];
    r->path[r->length - 1 - i] = tmp;
  }
  r->path[r->length] = 0;
  *out = r;
  return CRPX_OK;
}

static crpx_status
compute_alignment (const crpx_affine_input *in, const crpx_affine_options *options, crpx_affine_workspace *workspace,
                   crpx_affine_result **out, double *score)
{
  crpx_affine_options defaults;
  if (!options) {
    crpx_affine_options_init (&defaults);
    options = &defaults;
  }
  /* The three extra modes preserve the public options layout and the original defaults. */
  int separated = options->mode >= CRPX_AFFINE_GLOBAL_SEPARATED && options->mode <= CRPX_AFFINE_LOCAL_SEPARATED;
  if (separated) {
    defaults = *options;
    defaults.mode = (crpx_affine_mode)(options->mode - CRPX_AFFINE_GLOBAL_SEPARATED);
    options = &defaults;
  }
  crpx_status status = validate_alignment (in, options);
  if (status) return status;
  /* Reject impossible endpoints before allocating traceback storage. */
  if (options->mode != CRPX_AFFINE_LOCAL && options->radius != SIZE_MAX) {
    interval start = row_band (0, in->m, options), finish = row_band (in->n, in->m, options);
    if (start.lo >= start.hi || finish.lo >= finish.hi ||
        (options->mode == CRPX_AFFINE_GLOBAL && (start.lo || finish.hi <= in->m)))
      return alignment_error (CRPX_ERROR_NOT_FOUND,
                              "The band excludes a required endpoint. Widen it or use full alignment.");
  }
  size_t width = in->m + 1;
  if (options->radius < width / 2) width = 2 * options->radius + 1;
  crpx_affine_workspace temporary = {0};
  if (!workspace) workspace = &temporary;
  endpoint end = {0, 0, STOP, -INFINITY};
  status = reserve_alignment_buffers (workspace, in, width, out != NULL);
  if (!status) status = fill_alignment_rows (in, options, workspace, width, out != NULL, separated, &end);
  if (!status && out) status = trace_alignment (in, options, workspace->trace, width, end, out);
  if (!status && score) *score = end.value;
  release_buffers (&temporary);
  return status;
}

crpx_status
crpx_affine_score (const crpx_affine_input *in, const crpx_affine_options *options, crpx_affine_workspace *workspace,
                   double *score)
{
  if (!score) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return compute_alignment (in, options, workspace, NULL, score);
}

crpx_status
crpx_affine_align (const crpx_affine_input *in, const crpx_affine_options *options, crpx_affine_workspace *workspace,
                   crpx_affine_result **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  return compute_alignment (in, options, workspace, out, NULL);
}
