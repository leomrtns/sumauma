/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

sumauma_scoring sumauma_scoring_default(void)
{
  return (sumauma_scoring){2, -1, 3, 1};
}

void sumauma_alignment_free(sumauma_alignment *alignment)
{
  if (!alignment) return;
  free(alignment->first);
  free(alignment->second);
  free(alignment->first_3di);
  free(alignment->second_3di);
  free(alignment);
}

static char upper(char c)
{
  return c >= 'a' && c <= 'z' ? (char)(c - 'a' + 'A') : c;
}

static int letters(const char *s)
{
  if (!s || !*s) return 0;
  for (; *s; ++s)
    if (upper(*s) < 'A' || upper(*s) > 'Z') return 0;
  return 1;
}

static crpx_status validate(const sumauma_sequence *seq)
{
  if (!seq || !letters(seq->residues)) return CRPX_ERROR_INVALID_ARGUMENT;
  size_t length = strlen(seq->residues);
  if (seq->three_di && (!letters(seq->three_di) || strlen(seq->three_di) != length))
    return CRPX_ERROR_INVALID_ARGUMENT;
  sumauma_embedding e = seq->embedding;
  if (!e.values && !e.rows && !e.columns) return CRPX_OK;
  if (seq->three_di || !e.values || e.rows != length || !e.columns) return CRPX_ERROR_INVALID_ARGUMENT;
  if (e.columns > SIZE_MAX / sizeof(double) / e.rows) return CRPX_ERROR_OVERFLOW;
  return CRPX_OK;
}

/* Normalise each row once. Scaling before squaring handles large and subnormal
   finite inputs without overflowing or losing the entire norm to underflow. */
static crpx_status normalise(sumauma_embedding e, double **out)
{
  if (!e.values) return CRPX_OK;
  *out = malloc(e.rows * e.columns * sizeof(double));
  if (!*out) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < e.rows; ++i) {
    const double *src = e.values + i * e.columns;
    double *dst = *out + i * e.columns;
    double scale = 0, sum = 0;
    for (size_t k = 0; k < e.columns; ++k) {
      if (!isfinite(src[k])) return CRPX_ERROR_INVALID_ARGUMENT;
      if (fabs(src[k]) > scale) scale = fabs(src[k]);
    }
    if (!scale) return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t k = 0; k < e.columns; ++k) {
      dst[k] = src[k] / scale;
      sum += dst[k] * dst[k];
    }
    double factor = 1 / sqrt(sum);
    for (size_t k = 0; k < e.columns; ++k) dst[k] *= factor;
  }
  return CRPX_OK;
}

static double cosine(const double *a, const double *b, size_t columns)
{
  double sum = 0;
  for (size_t k = 0; k < columns; ++k) sum += a[k] * b[k];
  return sum < -1 ? -1 : sum > 1 ? 1 : sum;
}

/* Each byte records the best terminal state and the predecessors of BOTH
   gap states. Following only cell maxima can split an optimal gap run. */
enum { PAIR = 0, UP = 1, LEFT = 2, STATE_MASK = 3, EXTEND_UP = 4, EXTEND_LEFT = 8 };
typedef struct {
  double pair, up, left;
} scores;

static unsigned best(scores s)
{
  if (s.pair >= s.up && s.pair >= s.left) return PAIR;
  return s.up >= s.left ? UP : LEFT;
}

static double maximum(scores s)
{
  return fmax(s.pair, fmax(s.up, s.left));
}

static double gap(double pair, double running, sumauma_scoring p, unsigned char *trace, unsigned flag)
{
  double open = pair - p.gap_open;
  double extend = running - p.gap_extend;
  if (extend >= open) {
    *trace |= flag;
    return extend;
  }
  return open;
}

static double fill(const char *a, const char *b, const double *x, const double *y, size_t dim,
                   sumauma_scoring p, scores *row, unsigned char *trace)
{
  size_t m = strlen(a), n = strlen(b);
  row[0] = (scores){0, -INFINITY, -INFINITY};
  trace[0] = PAIR;
  for (size_t j = 1; j <= n; ++j) {
    row[j] = (scores){-INFINITY, -INFINITY, j == 1 ? -p.gap_open : row[j - 1].left - p.gap_extend};
    trace[j] = LEFT | (j > 1 ? EXTEND_LEFT : 0);
  }
  for (size_t i = 1; i <= m; ++i) {
    unsigned char *step = trace + i * (n + 1);
    scores diagonal = row[0];
    row[0] = (scores){-INFINITY, i == 1 ? -p.gap_open : row[0].up - p.gap_extend, -INFINITY};
    step[0] = UP | (i > 1 ? EXTEND_UP : 0);
    for (size_t j = 1; j <= n; ++j) {
      scores above = row[j], previous = row[j - 1];
      double substitution = dim ? cosine(x + (i - 1) * dim, y + (j - 1) * dim, dim)
                                : (upper(a[i - 1]) == upper(b[j - 1]) ? p.match : p.mismatch);
      row[j].pair = maximum(diagonal) + substitution;
      step[j] = 0;
      row[j].up = gap(above.pair, above.up, p, &step[j], EXTEND_UP);
      row[j].left = gap(previous.pair, previous.left, p, &step[j], EXTEND_LEFT);
      step[j] |= best(row[j]);
      diagonal = above;
    }
  }
  return maximum(row[n]);
}

static void reverse(char *s, size_t n)
{
  s[n] = '\0';
  for (size_t i = 0; i < n / 2; ++i) {
    char tmp = s[i];
    s[i] = s[n - 1 - i];
    s[n - 1 - i] = tmp;
  }
}

static crpx_status traceback(const sumauma_sequence *a, const sumauma_sequence *b, const unsigned char *trace,
                             double score, sumauma_alignment **out)
{
  size_t i = strlen(a->residues), j = strlen(b->residues), stride = j + 1, capacity = i + j + 1;
  sumauma_alignment *r = calloc(1, sizeof *r);
  if (!r) return CRPX_ERROR_ALLOCATION;
  r->score = score;
  r->first = malloc(capacity);
  r->second = malloc(capacity);
  if (a->three_di) {
    r->first_3di = malloc(capacity);
    r->second_3di = malloc(capacity);
  }
  if (!r->first || !r->second || (a->three_di && (!r->first_3di || !r->second_3di))) {
    sumauma_alignment_free(r);
    return CRPX_ERROR_ALLOCATION;
  }
  unsigned state = trace[i * stride + j] & STATE_MASK;
  while (i || j) {
    unsigned step = trace[i * stride + j];
    size_t k = r->length++;
    if (state != LEFT) --i;
    if (state != UP) --j;
    r->first[k] = state == LEFT ? '-' : a->residues[i];
    r->second[k] = state == UP ? '-' : b->residues[j];
    if (a->three_di) {
      r->first_3di[k] = state == LEFT ? '-' : a->three_di[i];
      r->second_3di[k] = state == UP ? '-' : b->three_di[j];
    }
    if (state == PAIR) state = trace[i * stride + j] & STATE_MASK;
    else if (state == UP) state = step & EXTEND_UP ? UP : PAIR;
    else state = step & EXTEND_LEFT ? LEFT : PAIR;
  }
  reverse(r->first, r->length);
  reverse(r->second, r->length);
  if (a->three_di) {
    reverse(r->first_3di, r->length);
    reverse(r->second_3di, r->length);
  }
  *out = r;
  return CRPX_OK;
}

crpx_status sumauma_align(const sumauma_sequence *a, const sumauma_sequence *b,
                          const sumauma_scoring *scoring, sumauma_alignment **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_status status = validate(a);
  if (!status) status = validate(b);
  if (status) return CRPX_REPORT_STATUS(status);

  sumauma_scoring p = scoring ? *scoring : sumauma_scoring_default();
  if (!!a->three_di != !!b->three_di || a->embedding.columns != b->embedding.columns ||
      !isfinite(p.match) || !isfinite(p.mismatch) || !isfinite(p.gap_open) || !isfinite(p.gap_extend) ||
      p.gap_open < 0 || p.gap_extend < 0)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);

  size_t m = strlen(a->residues), n = strlen(b->residues);
  if (m + 1 > SIZE_MAX / (n + 1) || n + 1 > SIZE_MAX / sizeof(scores))
    return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  /* At most m+n terms enter a score. Reserve headroom for round-off. */
  double limit = DBL_MAX / (2.0 * (m + n));
  if (p.gap_open > limit || p.gap_extend > limit ||
      (!a->embedding.columns && (fabs(p.match) > limit || fabs(p.mismatch) > limit)))
    return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);

  double *x = NULL, *y = NULL;
  status = normalise(a->embedding, &x);
  if (!status) status = normalise(b->embedding, &y);
  if (!status) {
    unsigned char *trace = malloc((m + 1) * (n + 1));
    scores *row = malloc((n + 1) * sizeof *row);
    if (!trace || !row) status = CRPX_ERROR_ALLOCATION;
    else {
      const char *first = a->three_di ? a->three_di : a->residues;
      const char *second = b->three_di ? b->three_di : b->residues;
      double score = fill(first, second, x, y, a->embedding.columns, p, row, trace);
      status = traceback(a, b, trace, score, out);
    }
    free(row);
    free(trace);
  }
  free(x);
  free(y);
  return CRPX_REPORT_STATUS(status);
}
