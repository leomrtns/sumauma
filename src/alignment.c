/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>
#include <curupixa/affine.h>
#include "unit.h"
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

#ifdef SUMAUMA_PROTEIN_MODELS
/* Take ownership of the constructed model. The transition matrix uses
   expected substitutions per residue and the stationary background.
   Scaling the upstream log2 odds by ln(2) expresses scores in nats. */
static crpx_status protein_scores(crpx_substitution_model *model, double distance, double values[400])
{
  double transitions[400];
  crpx_status status = crpx_substitution_model_compute_transition_matrix(model, distance, CRPX_BRANCH_FIXED,
                                                                         transitions, 400);
  if (!status) {
    char alphabet[20][2] = {{0}};
    const char *labels[20];
    for (size_t i = 0; i < 20; ++i) {
      alphabet[i][0] = SUMAUMA_PROTEIN_ALPHABET[i];
      labels[i] = alphabet[i];
    }
    const double *pi = crpx_substitution_model_frequencies(model);
    crpx_score_matrix *scores = NULL;
    status = crpx_score_matrix_new_from_transition_probabilities(20, labels, transitions, pi, log(2.0), &scores);
    if (!status) memcpy(values, scores->scores, sizeof transitions);
    crpx_score_matrix_free(scores);
  }
  crpx_substitution_model_free(model);
  return CRPX_REPORT_STATUS(status);
}
#endif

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
  crpx_status status = crpx_substitution_model_new_protein(id, NULL, &m);
  return status ? status : protein_scores(m, distance, values);
#else
  return CRPX_REPORT_STATUS(CRPX_ERROR_UNSUPPORTED);
#endif
}

crpx_status sumauma_protein_matrix_read_paml(const char *path, double distance, double values[400])
{
  if (!path || !*path || !values || !isfinite(distance) || distance <= 0)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
#ifdef SUMAUMA_PROTEIN_MODELS
  crpx_substitution_model *m = NULL;
  crpx_status status = crpx_substitution_model_read_paml(path, 20, NULL, &m);
  return status ? status : protein_scores(m, distance, values);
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
  crpx_affine_workspace *affine;
  buffer query, target, substitutions;
  buffer row, trace; /* Strict semi-global ends and dense symbol batches. */
  /* Compile identity and arbitrary symbol order into the same lookup. */
  double table[26 * 26], bound;
  int allowed[26];
};

crpx_status sumauma_workspace_new(sumauma_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc(1, sizeof **out);
  if (!*out) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  crpx_status status = crpx_affine_workspace_new(&(*out)->affine);
  if (status) {
    free(*out);
    *out = NULL;
  }
  return status;
}

void sumauma_workspace_free(sumauma_workspace *w)
{
  if (!w) return;
  crpx_affine_workspace_free(w->affine);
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
        w->table[26 * code(t.alphabet[i]) + code(t.alphabet[j])] = s;
      }
  } else if (dim) {
    w->bound = larger(w->bound, 1 + fabs(o->cosine_offset));
  } else {
    w->bound = larger(w->bound, larger(fabs(p.match), fabs(p.mismatch)));
    for (int i = 0; i < 26; ++i) {
      w->allowed[i] = 1;
      for (int j = 0; j < 26; ++j) w->table[26 * i + j] = i == j ? p.match : p.mismatch;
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
    status = unit_vector(src, d, dst, stride);
    if (status) return status;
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

typedef struct { ptrdiff_t lag; size_t radius; } band;

/* A single scorer serves the Curupixa span callback and semi-global rows.
   The padded blocks permit vectorised reads at either edge of a local band. */
typedef struct {
  sumauma_workspace *workspace;
  const sumauma_options *options;
  const uint8_t *first, *second;
  size_t dimension;
} scorer;

static crpx_status score_span(void *context, size_t i, size_t j, size_t count, double *scores)
{
  const scorer *s = context;
  sumauma_workspace *w = s->workspace;
  const sumauma_scoring p = s->options->scoring;
  if (s->dimension) {
    size_t start = j / WIDTH * WIDTH;
    const double *x = w->query.data, *y = w->target.data;
    double *block = w->substitutions.data;
    cosines(x + i * s->dimension, y + start * s->dimension, j + count - start, s->dimension,
            s->options->cosine_offset, block + start);
    if (scores != block + j) memcpy(scores, block + j, count * sizeof(double));
  } else if (s->first && s->options->matrix.size) {
    const sumauma_matrix scores_by_code = s->options->matrix;
    const double *row = scores_by_code.values + scores_by_code.size * s->first[i];
    for (size_t k = 0; k < count; ++k) scores[k] = row[s->second[j + k]];
  } else {
    for (size_t k = 0; k < count; ++k)
      scores[k] = s->first[i] == s->second[j + k] ? p.match : p.mismatch;
  }
  return CRPX_OK;
}

/* FIT_SEPARATED permits deletions adjacent to clipped target flanks.
   Sumauma treats those flanks as free insertions, so opposite gaps may
   only meet through a pair, including at the two ends. The same dense
   recurrence with charged flanks retains extension-first ties and the
   measured throughput advantage for global symbol batches. */
enum { PAIR, UP, LEFT, STOP, STATE_MASK = 3, EXTEND_UP = 4, EXTEND_LEFT = 8 };
typedef struct { double pair, up, left; } cell;

static crpx_status dense_alignment(scorer *s, size_t m, size_t n, double *score, sumauma_alignment *result)
{
  sumauma_workspace *w = s->workspace;
  const sumauma_scoring p = s->options->scoring;
  int fit = s->options->mode == SUMAUMA_SEMIGLOBAL;
  crpx_status status = reserve(&w->row, n + 1, sizeof(cell));
  if (!status && result) status = reserve(&w->trace, m + 1, n + 1);
  if (status) return status;

  cell *row = w->row.data;
  const uint8_t *a = w->query.data, *b = w->target.data;
  unsigned char *trace = result ? w->trace.data : NULL;
  row[0] = (cell){0, -INFINITY, -INFINITY};
  if (trace) trace[0] = STOP;
  for (size_t j = 1; j <= n; ++j) {
    double cost = j == 1 ? -p.gap_open : row[j - 1].left - p.gap_extend;
    row[j] = (cell){-INFINITY, -INFINITY, fit ? 0 : cost};
    if (trace) trace[j] = fit ? STOP : LEFT | (j > 1 ? EXTEND_LEFT : 0);
  }
  for (size_t i = 1; i <= m; ++i) {
    cell diagonal = row[0];
    row[0] = (cell){-INFINITY, i == 1 ? -p.gap_open : row[0].up - p.gap_extend, -INFINITY};
    unsigned char *step = trace ? trace + i * (n + 1) : NULL;
    if (step) step[0] = UP | (i > 1 ? EXTEND_UP : 0);
    /* For letters, index the prepared table directly. Byte equality
       and vector scoring fill a contiguous row once per query residue. */
    double *sub = w->substitutions.data;
    const double *table = s->dimension || s->first ? NULL : w->table + 26 * a[i - 1];
    if (!table) score_span(s, i - 1, 0, n, sub);
    cell prev = row[0];
    for (size_t j = 1; j <= n; ++j) {
      cell above = row[j];
      double match = table ? table[b[j - 1]] : sub[j - 1];
      double pair = larger(diagonal.pair, larger(diagonal.up, diagonal.left)) + match;
      double open_up = above.pair - p.gap_open, extend_up = above.up - p.gap_extend;
      double open_left = prev.pair - p.gap_open, extend_left = prev.left - p.gap_extend;
      prev = (cell){pair, larger(open_up, extend_up), larger(open_left, extend_left)};
      if (step) {
        /* Record both gap decisions, including non-maximal states. */
        unsigned up = (prev.up > prev.pair) & (prev.up >= prev.left);
        unsigned left = (prev.left > prev.pair) & (prev.left > prev.up);
        unsigned best = up * UP + left * LEFT;
        step[j] = (unsigned char)(best | (extend_up >= open_up ? EXTEND_UP : 0) |
                                  (extend_left >= open_left ? EXTEND_LEFT : 0));
      }
      row[j] = prev;
      diagonal = above;
    }
  }
  size_t i = m, j = n;
  unsigned state = PAIR;
  /* Uncharged trailing insertions are omitted. In the remaining endpoint
     ties select the first paired column, then up, then left. */
  if (fit) {
    j = 1;
    for (size_t k = 2; k <= n; ++k)
      if (row[k].pair > row[j].pair) j = k;
  }
  *score = row[j].pair;
  if (row[n].up > *score) {
    j = n;
    state = UP;
    *score = row[n].up;
  }
  if (!fit && row[n].left > *score) {
    state = LEFT;
    *score = row[n].left;
  }
  if (!result) return CRPX_OK;

  result->first_end = i;
  result->second_end = j;
  result->operations = malloc(i + j + 1);
  if (!result->operations) return CRPX_ERROR_ALLOCATION;
  char *path = result->operations;
  while (state != STOP) {
    unsigned step = trace[i * (n + 1) + j];
    path[result->length++] = "MDI"[state];
    if (state != LEFT) --i;
    if (state != UP) --j;
    if (!i && !j) break;
    if (state == PAIR) state = trace[i * (n + 1) + j] & STATE_MASK;
    else if (state == UP) state = step & EXTEND_UP ? UP : PAIR;
    else state = step & EXTEND_LEFT ? LEFT : PAIR;
  }
  result->second_start = j;
  path[result->length] = '\0';
  for (size_t k = 0; k < result->length / 2; ++k) {
    char tmp = path[k];
    path[k] = path[result->length - k - 1];
    path[result->length - k - 1] = tmp;
  }
  return CRPX_OK;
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

/* Translate scores and coordinates without retaining any upstream storage.
   The caller owns the result, independently of the workspace lifetime. */
static crpx_status solve(scorer *s, size_t m, size_t n, const band *strip,
                         double *score, sumauma_alignment *result)
{
  sumauma_workspace *w = s->workspace;
  const sumauma_options *o = s->options;
  if (m >= SIZE_MAX - n || w->bound > DBL_MAX / (2.0 * (double)(m + n))) return CRPX_ERROR_OVERFLOW;
  if (strip && (strip->lag <= -(ptrdiff_t)m || strip->lag >= (ptrdiff_t)n))
    return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = CRPX_OK;
  if (s->dimension || s->first) {
    if (n > SIZE_MAX - (WIDTH - 1)) return CRPX_ERROR_OVERFLOW;
    status = reserve(&w->substitutions, n + WIDTH - 1, sizeof(double));
    if (status) return status;
  }
  if (o->mode == SUMAUMA_SEMIGLOBAL || (o->mode == SUMAUMA_GLOBAL && !s->dimension))
    return dense_alignment(s, m, n, score, result);

  crpx_affine_options settings = {
    .mode = o->mode == SUMAUMA_GLOBAL ? CRPX_AFFINE_GLOBAL_SEPARATED : CRPX_AFFINE_LOCAL_SEPARATED,
    .open = o->scoring.gap_open, .extend = o->scoring.gap_extend,
    .diagonal = strip ? strip->lag : 0, .radius = strip ? strip->radius : SIZE_MAX
  };
  crpx_affine_input input = {.n = m, .m = n, .metric = CRPX_AFFINE_SPAN, .span = score_span, .context = s};
  if (s->first && o->matrix.size) {
    input.metric = CRPX_AFFINE_BYTE_TABLE;
    input.width = o->matrix.size;
    input.table = o->matrix.values;
    input.first_bytes = s->first;
    input.second_bytes = s->second;
  } else if (!s->dimension && !s->first) {
    input.metric = CRPX_AFFINE_BYTE_TABLE;
    input.width = 26;
    input.table = w->table;
    input.first_bytes = w->query.data;
    input.second_bytes = w->target.data;
  }
  if (!result) return crpx_affine_score(&input, &settings, w->affine, score);
  crpx_affine_result *r = NULL;
  status = crpx_affine_align(&input, &settings, w->affine, &r);
  if (status) return status;
  *score = r->score;
  if (r->length) {
    result->first_start = r->first_begin;
    result->first_end = r->first_end;
    result->second_start = r->second_begin;
    result->second_end = r->second_end;
  }
  result->length = r->length;
  result->operations = malloc(r->length + 1);
  if (result->operations) memcpy(result->operations, r->path, r->length + 1);
  crpx_affine_result_free(r);
  return result->operations ? CRPX_OK : CRPX_ERROR_ALLOCATION;
}

static crpx_status align_tracks(scorer *s, size_t m, size_t n, const band *strip,
                                const sumauma_sequence *a, const sumauma_sequence *b, sumauma_alignment **out)
{
  sumauma_alignment *r = calloc(1, sizeof *r);
  if (!r) return CRPX_ERROR_ALLOCATION;
  crpx_status status = solve(s, m, n, strip, &r->score, r);
  if (!status && a && a->residues) {
    r->first = project(a->residues, r->first_start, r->operations, r->length, 'I');
    r->second = project(b->residues, r->second_start, r->operations, r->length, 'D');
    if (!r->first || !r->second) status = CRPX_ERROR_ALLOCATION;
  }
  if (!status && a && a->three_di) {
    r->first_3di = project(a->three_di, r->first_start, r->operations, r->length, 'I');
    r->second_3di = project(b->three_di, r->second_start, r->operations, r->length, 'D');
    if (!r->first_3di || !r->second_3di) status = CRPX_ERROR_ALLOCATION;
  }
  if (status) sumauma_alignment_free(r);
  else *out = r;
  return status;
}

static crpx_status run(sumauma_workspace *w, const sumauma_sequence *a, const sumauma_sequence *targets,
                       size_t count, const sumauma_options *options, const band *strip,
                       double *scores, sumauma_alignment **out)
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
    scorer s = {.workspace = w, .options = o, .dimension = d};
    if (out) return align_tracks(&s, m, n, strip, a, b, out);
    status = solve(&s, m, n, NULL, scores + k, NULL);
    if (status) return status;
  }
  return CRPX_OK;
}

crpx_status sumauma_score_many(sumauma_workspace *w, const sumauma_sequence *query,
                               const sumauma_sequence *targets, size_t count,
                               const sumauma_options *options, double *scores)
{
  return CRPX_REPORT_STATUS(run(w, query, targets, count, options, NULL, scores, NULL));
}

crpx_status sumauma_align_with(sumauma_workspace *w, const sumauma_sequence *a, const sumauma_sequence *b,
                               const sumauma_options *options, sumauma_alignment **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  return CRPX_REPORT_STATUS(run(w, a, b, 1, options, NULL, NULL, out));
}

crpx_status sumauma_align_band(sumauma_workspace *w, const sumauma_sequence *a, const sumauma_sequence *b,
                               const sumauma_options *options, ptrdiff_t lag, size_t radius, sumauma_alignment **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!options || options->mode != SUMAUMA_LOCAL) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  if (radius > PTRDIFF_MAX / 3) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  band strip = {lag, radius};
  return CRPX_REPORT_STATUS(run(w, a, b, 1, options, &strip, NULL, out));
}

crpx_status sumauma_align_codes(sumauma_workspace *w, const uint8_t *a, size_t m, const uint8_t *b, size_t n,
                                const sumauma_options *options, sumauma_alignment **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  sumauma_options defaults = sumauma_options_default();
  const sumauma_options *o = options ? options : &defaults;
  sumauma_matrix table = o->matrix;
  if (!w || !a || !b || !m || !n || table.alphabet || table.size > 256 || !!table.values != !!table.size)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  if (m >= SIZE_MAX - n) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  /* Raw codes index the table directly, with no letter remapping.
     Check the entire input before either native or semi-global scoring. */
  sumauma_options identity = *o;
  identity.matrix = (sumauma_matrix){0};
  crpx_status status = compile(w, &identity, 0);
  if (status) return CRPX_REPORT_STATUS(status);
  if (table.size) {
    w->bound = larger(o->scoring.gap_open, o->scoring.gap_extend);
    for (size_t i = 0; i < table.size * table.size; ++i) {
      if (!isfinite(table.values[i])) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
      w->bound = larger(w->bound, fabs(table.values[i]));
    }
    for (size_t i = 0; i < m; ++i)
      if (a[i] >= table.size) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < n; ++j)
      if (b[j] >= table.size) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  }
  scorer s = {.workspace = w, .options = o, .first = a, .second = b};
  return CRPX_REPORT_STATUS(align_tracks(&s, m, n, NULL, NULL, NULL, out));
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
