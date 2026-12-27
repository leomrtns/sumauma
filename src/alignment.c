/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>
#ifdef SUMAUMA_PROTEIN_MODELS
#include <curupixa/sequence_models.h>
#endif

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

sumauma_scoring sumauma_scoring_default(void)
{
  return (sumauma_scoring){2, -1, 3, 1};
}

sumauma_options sumauma_options_default(void)
{
  return (sumauma_options){.scoring = sumauma_scoring_default()};
}

crpx_status sumauma_protein_matrix(const char *model, double distance, double values[400])
{
  if (!model || !values || !isfinite(distance) || distance <= 0)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
#ifdef SUMAUMA_PROTEIN_MODELS
  crpx_protein_matrix id;
  if (!strcmp(model, "lg")) id = CRPX_PROTEIN_LG;
  else if (!strcmp(model, "wag")) id = CRPX_PROTEIN_WAG;
  else if (!strcmp(model, "jtt")) id = CRPX_PROTEIN_JTT;
  else if (!strcmp(model, "dayhoff")) id = CRPX_PROTEIN_DAYHOFF;
  else return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  if (strcmp(SUMAUMA_PROTEIN_ALPHABET, CRPX_PROTEIN_ALPHABET))
    return CRPX_REPORT_STATUS(CRPX_ERROR_UNSUPPORTED);

  crpx_substitution_model *m = NULL;
  crpx_status status = crpx_substitution_model_protein(id, NULL, &m);
  if (status) return status;
  double p[400];
  status = crpx_substitution_model_transition(m, distance, CRPX_BRANCH_FIXED, p, 400);
  if (!status) {
    /* Under stationarity the joint and independent probabilities share pi_i. */
    const double *pi = crpx_substitution_model_frequencies(m);
    for (size_t k = 0; k < 400; ++k) {
      if (!(p[k] > 0 && isfinite(p[k]))) {
        status = CRPX_ERROR_NUMERIC;
        break;
      }
      p[k] = log(p[k]) - log(pi[k % 20]);
    }
    if (!status) memcpy(values, p, sizeof p);
  }
  crpx_substitution_model_free(m);
  return CRPX_REPORT_STATUS(status);
#else
  return CRPX_REPORT_STATUS(CRPX_ERROR_UNSUPPORTED);
#endif
}

void sumauma_alignment_free(sumauma_alignment *r)
{
  if (!r) return;
  free(r->first);
  free(r->second);
  free(r->first_3di);
  free(r->second_3di);
  free(r->operations);
  free(r);
}

typedef struct {
  void *data;
  size_t bytes;
} buffer;

static crpx_status reserve(buffer *b, size_t n, size_t width)
{
  if (n > SIZE_MAX / width) return CRPX_ERROR_OVERFLOW;
  size_t bytes = n * width;
  if (bytes <= b->bytes) return CRPX_OK;
  void *data = realloc(b->data, bytes);
  if (!data) return CRPX_ERROR_ALLOCATION;
  *b = (buffer){data, bytes};
  return CRPX_OK;
}

struct sumauma_workspace {
  buffer query, target, substitutions, row, trace;
  /* Compile identity and arbitrary symbol order into the same lookup. */
  double table[26][26], bound;
  int allowed[26];
};

crpx_status sumauma_workspace_new(sumauma_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc(1, sizeof **out);
  return *out ? CRPX_OK : CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
}

void sumauma_workspace_free(sumauma_workspace *w)
{
  if (!w) return;
  free(w->query.data);
  free(w->target.data);
  free(w->substitutions.data);
  free(w->row.data);
  free(w->trace.data);
  free(w);
}

static int code(char c)
{
  return c >= 'a' && c <= 'z' ? c - 'a' : c - 'A';
}

static double larger(double a, double b)
{
  return a > b ? a : b;
}

static crpx_status compile(sumauma_workspace *w, const sumauma_options *o, size_t dim)
{
  const sumauma_scoring p = o->scoring;
  const sumauma_matrix t = o->matrix;
  if (o->mode < SUMAUMA_GLOBAL || o->mode > SUMAUMA_SEMIGLOBAL ||
      !isfinite(p.match) || !isfinite(p.mismatch) || !isfinite(p.gap_open) || !isfinite(p.gap_extend) ||
      p.gap_open < 0 || p.gap_extend < 0 || !isfinite(o->cosine_offset))
    return CRPX_ERROR_INVALID_ARGUMENT;
  w->bound = larger(p.gap_open, p.gap_extend);
  if (t.size || t.alphabet || t.values) {
    if (dim || !t.alphabet || !t.values || !t.size || t.size > 26 || strlen(t.alphabet) != t.size)
      return CRPX_ERROR_INVALID_ARGUMENT;
    memset(w->allowed, 0, sizeof w->allowed);
    for (size_t i = 0; i < t.size; ++i) {
      int c = code(t.alphabet[i]);
      if (c < 0 || c >= 26 || w->allowed[c]) return CRPX_ERROR_INVALID_ARGUMENT;
      w->allowed[c] = 1;
    }
    for (size_t i = 0; i < t.size; ++i)
      for (size_t j = 0; j < t.size; ++j) {
        double s = t.values[i * t.size + j];
        if (!isfinite(s)) return CRPX_ERROR_INVALID_ARGUMENT;
        w->bound = larger(w->bound, fabs(s));
        w->table[code(t.alphabet[i])][code(t.alphabet[j])] = s;
      }
  } else if (dim) {
    w->bound = larger(w->bound, 1 + fabs(o->cosine_offset));
  } else {
    w->bound = larger(w->bound, larger(fabs(p.match), fabs(p.mismatch)));
    for (int i = 0; i < 26; ++i) {
      w->allowed[i] = 1;
      for (int j = 0; j < 26; ++j) w->table[i][j] = i == j ? p.match : p.mismatch;
    }
  }
  return !dim && o->cosine_offset != 0 ? CRPX_ERROR_INVALID_ARGUMENT : CRPX_OK;
}

/* Store eight adjacent target vectors by coordinate. Each lane accumulates
   one dot product in coordinate order, without reassociating a reduction. */
enum { WIDTH = 8 };
static crpx_status normalise(sumauma_embedding e, buffer *storage, int packed)
{
  size_t n = e.rows, d = e.columns;
  if (packed && n > SIZE_MAX - (WIDTH - 1)) return CRPX_ERROR_OVERFLOW;
  size_t padded = packed ? (n + WIDTH - 1) / WIDTH * WIDTH : n;
  if (d > SIZE_MAX / padded) return CRPX_ERROR_OVERFLOW;
  crpx_status status = reserve(storage, padded * d, sizeof(double));
  if (status) return status;
  double *data = storage->data;
  if (n != padded) memset(data + (padded - WIDTH) * d, 0, WIDTH * d * sizeof(double));
  for (size_t i = 0; i < n; ++i) {
    const double *src = e.values + i * d;
    double *dst = packed ? data + (i / WIDTH) * WIDTH * d + i % WIDTH : data + i * d;
    size_t stride = packed ? WIDTH : 1;
    /* Scale before squaring to handle both large and subnormal vectors. */
    double scale = 0, sum = 0;
    for (size_t k = 0; k < d; ++k) {
      if (!isfinite(src[k])) return CRPX_ERROR_INVALID_ARGUMENT;
      scale = larger(scale, fabs(src[k]));
    }
    if (!scale) return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t k = 0; k < d; ++k) {
      double value = src[k] / scale;
      dst[k * stride] = value;
      sum += value * value;
    }
    double factor = 1 / sqrt(sum);
    for (size_t k = 0; k < d; ++k) dst[k * stride] *= factor;
  }
  return CRPX_OK;
}

static crpx_status prepare(sumauma_workspace *w, const sumauma_sequence *s, int target, size_t *length)
{
  const sumauma_embedding e = s->embedding;
  size_t n = s->residues ? strlen(s->residues) : e.rows;
  if (!n || (s->three_di && (!s->residues || strlen(s->three_di) != n)))
    return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; s->residues && i < n; ++i) {
    int c = code(s->residues[i]);
    if (c < 0 || c >= 26) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  *length = n;
  buffer *storage = target ? &w->target : &w->query;
  if (e.values || e.rows || e.columns) {
    if (s->three_di || !e.values || e.rows != n || !e.columns) return CRPX_ERROR_INVALID_ARGUMENT;
    return normalise(e, storage, target);
  }
  crpx_status status = reserve(storage, n, 1);
  if (status) return status;
  unsigned char *codes = storage->data;
  const char *letters = s->three_di ? s->three_di : s->residues;
  for (size_t i = 0; i < n; ++i) {
    int c = code(letters[i]);
    if (c < 0 || c >= 26 || !w->allowed[c]) return CRPX_ERROR_INVALID_ARGUMENT;
    codes[i] = (unsigned char)c;
  }
  return CRPX_OK;
}

static void cosines(const double *x, const double *y, size_t n, size_t d, double offset, double *scores)
{
  for (size_t j = 0; j < n; j += WIDTH) {
    double dot[WIDTH] = {0};
    for (size_t k = 0; k < d; ++k)
      for (size_t lane = 0; lane < WIDTH; ++lane)
        dot[lane] += x[k] * y[k * WIDTH + lane];
    for (size_t lane = 0; lane < WIDTH; ++lane) {
      double s = dot[lane];
      scores[j + lane] = (s < -1 ? -1 : s > 1 ? 1 : s) - offset;
    }
    y += d * WIDTH;
  }
}

/* Keep both gap predecessors even when the best path to the cell ends
   in a pair. An optimal extension can pass through a non-maximal state. */
enum { PAIR, UP, LEFT, STOP, STATE_MASK = 3, EXTEND_UP = 4, EXTEND_LEFT = 8 };
typedef struct { double pair, up, left; } cell;
typedef struct { double score; size_t i, j; unsigned state; } endpoint;

static unsigned best(cell s)
{
  /* Encode ties in the state priority so traceback has no data-dependent
     branches for the common case of three finite candidates. */
  unsigned up = (s.up > s.pair) & (s.up >= s.left);
  unsigned left = (s.left > s.pair) & (s.left > s.up);
  return up * UP + left * LEFT;
}

static double maximum(cell s)
{
  return larger(s.pair, larger(s.up, s.left));
}

/* A NULL trace selects the rolling-row scoring path. For semi-global fits
   leading/trailing LEFT runs are free and omitted from the reported path.
   Switching directly between opposite gaps is still disallowed. */
static endpoint fill(sumauma_workspace *w, size_t m, size_t n, size_t d,
                     const sumauma_options *o, unsigned char *trace)
{
  const sumauma_scoring p = o->scoring;
  int local = o->mode == SUMAUMA_LOCAL, fit = o->mode == SUMAUMA_SEMIGLOBAL;
  endpoint end = {.score = local ? 0 : -INFINITY, .state = STOP};
  cell *row = w->row.data;
  const unsigned char *a = w->query.data, *b = w->target.data;
  double *sub = w->substitutions.data;
  row[0] = (cell){0, -INFINITY, -INFINITY};
  if (trace) trace[0] = STOP;
  for (size_t j = 1; j <= n; ++j) {
    double cost = j == 1 ? -p.gap_open : row[j - 1].left - p.gap_extend;
    row[j] = (cell){-INFINITY, -INFINITY, local || fit ? 0 : cost};
    if (trace) trace[j] = local || fit ? STOP : LEFT | (j > 1 ? EXTEND_LEFT : 0);
  }
  for (size_t i = 1; i <= m; ++i) {
    unsigned char *step = trace ? trace + i * (n + 1) : NULL;
    cell diagonal = row[0];
    double cost = i == 1 ? -p.gap_open : row[0].up - p.gap_extend;
    row[0] = (cell){-INFINITY, local ? 0 : cost, -INFINITY};
    if (step) step[0] = local ? STOP : UP | (i > 1 ? EXTEND_UP : 0);
    if (d) cosines((const double *)w->query.data + (i - 1) * d, w->target.data, n, d, o->cosine_offset, sub);
    const double *table = d ? NULL : w->table[a[i - 1]];
    cell prev = row[0];
    for (size_t j = 1; j <= n; ++j) {
      cell above = row[j];
      double pair = maximum(diagonal) + (d ? sub[j - 1] : table[b[j - 1]]);
      double open_up = above.pair - p.gap_open, extend_up = above.up - p.gap_extend;
      double open_left = prev.pair - p.gap_open, extend_left = prev.left - p.gap_extend;
      prev = (cell){pair, larger(open_up, extend_up), larger(open_left, extend_left)};
      if (local) {
        prev.pair = larger(0, pair);
        if (pair > end.score) end = (endpoint){pair, i, j, PAIR};
      }
      if (step) {
        unsigned state = local && maximum(prev) <= 0 ? STOP : best(prev);
        step[j] = (unsigned char)(state | (extend_up >= open_up ? EXTEND_UP : 0) |
                                          (extend_left >= open_left ? EXTEND_LEFT : 0));
      }
      row[j] = prev;
      diagonal = above;
    }
  }
  if (fit) {
    for (size_t j = 1; j <= n; ++j)
      if (row[j].pair > end.score) end = (endpoint){row[j].pair, m, j, PAIR};
    if (row[n].up > end.score) end = (endpoint){row[n].up, m, n, UP};
  } else if (!local) end = (endpoint){maximum(row[n]), m, n, best(row[n])};
  return end;
}

/* The same path projects onto any per-position track. D consumes the first
   sequence only, I consumes the second only. */
static char *project(const char *s, size_t start, const char *path, size_t length, char skip)
{
  char *aligned = malloc(length + 1);
  if (!aligned) return NULL;
  for (size_t k = 0; k < length; ++k) aligned[k] = path[k] == skip ? '-' : s[start++];
  aligned[length] = '\0';
  return aligned;
}

static crpx_status traceback(const sumauma_sequence *a, const sumauma_sequence *b,
                             const unsigned char *trace, size_t stride, endpoint end, sumauma_alignment **out)
{
  sumauma_alignment *r = calloc(1, sizeof *r);
  if (!r) return CRPX_ERROR_ALLOCATION;
  r->score = end.score;
  size_t i = r->first_end = end.i, j = r->second_end = end.j;
  r->operations = malloc(i + j + 1);
  if (!r->operations) goto fail;
  unsigned state = end.state;
  while (state != STOP) {
    unsigned step = trace[i * stride + j];
    r->operations[r->length++] = "MDI"[state];
    if (state != LEFT) --i;
    if (state != UP) --j;
    if (state == PAIR) state = trace[i * stride + j] & STATE_MASK;
    else if (state == UP) state = step & EXTEND_UP ? UP : PAIR;
    else state = step & EXTEND_LEFT ? LEFT : PAIR;
    if (!i && !j) break;
  }
  r->first_start = i;
  r->second_start = j;
  size_t length = r->length;
  char *path = r->operations;
  path[length] = '\0';
  for (size_t k = 0; k < length / 2; ++k) {
    char tmp = path[k];
    path[k] = path[length - k - 1];
    path[length - k - 1] = tmp;
  }
  if (a->residues) {
    r->first = project(a->residues, i, path, length, 'I');
    r->second = project(b->residues, j, path, length, 'D');
    if (!r->first || !r->second) goto fail;
  }
  if (a->three_di) {
    r->first_3di = project(a->three_di, i, path, length, 'I');
    r->second_3di = project(b->three_di, j, path, length, 'D');
    if (!r->first_3di || !r->second_3di) goto fail;
  }
  *out = r;
  return CRPX_OK;
fail:
  sumauma_alignment_free(r);
  return CRPX_ERROR_ALLOCATION;
}

static crpx_status run(sumauma_workspace *w, const sumauma_sequence *a, const sumauma_sequence *targets,
                       size_t count, const sumauma_options *options, double *scores, sumauma_alignment **out)
{
  if (!w || !a || (count && (!targets || (!scores && !out)))) return CRPX_ERROR_INVALID_ARGUMENT;
  sumauma_options defaults = sumauma_options_default();
  const sumauma_options *o = options ? options : &defaults;
  size_t m, n, d = a->embedding.columns;
  crpx_status status = compile(w, o, d);
  if (!status) status = prepare(w, a, 0, &m);
  if (status) return status;
  for (size_t k = 0; k < count; ++k) {
    const sumauma_sequence *b = targets + k;
    if (!!a->residues != !!b->residues || !!a->three_di != !!b->three_di || d != b->embedding.columns)
      return CRPX_ERROR_INVALID_ARGUMENT;
    status = prepare(w, b, 1, &n);
    if (status) return status;
    /* A path has at most m+n columns. Reserve headroom for rounding. */
    if (m >= SIZE_MAX - n || w->bound > DBL_MAX / (2.0 * (double)(m + n))) return CRPX_ERROR_OVERFLOW;
    status = reserve(&w->row, n + 1, sizeof(cell));
    if (!status && d) status = reserve(&w->substitutions, n + WIDTH - 1, sizeof(double));
    if (!status && out) status = reserve(&w->trace, m + 1, n + 1);
    if (status) return status;
    if (out) {
      endpoint end = fill(w, m, n, d, o, w->trace.data);
      return traceback(a, b, w->trace.data, n + 1, end, out);
    }
    scores[k] = fill(w, m, n, d, o, NULL).score;
  }
  return CRPX_OK;
}

crpx_status sumauma_score_many(sumauma_workspace *w, const sumauma_sequence *query,
                               const sumauma_sequence *targets, size_t count,
                               const sumauma_options *options, double *scores)
{
  return CRPX_REPORT_STATUS(run(w, query, targets, count, options, scores, NULL));
}

crpx_status sumauma_align_with(sumauma_workspace *w, const sumauma_sequence *a, const sumauma_sequence *b,
                               const sumauma_options *options, sumauma_alignment **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  return CRPX_REPORT_STATUS(run(w, a, b, 1, options, NULL, out));
}

crpx_status sumauma_align(const sumauma_sequence *a, const sumauma_sequence *b,
                          const sumauma_scoring *scoring, sumauma_alignment **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  sumauma_workspace *w;
  crpx_status status = sumauma_workspace_new(&w);
  if (status) return status;
  sumauma_options o = sumauma_options_default();
  if (scoring) o.scoring = *scoring;
  status = sumauma_align_with(w, a, b, &o, out);
  sumauma_workspace_free(w);
  return status;
}
