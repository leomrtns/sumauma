/* SPDX-License-Identifier: MIT */
#include <sumauma/features.h>
#include <curupixa/global/hash_functions_generators.h>
#include <curupixa/rolling_hash.h>
#include "unit.h"

#include <float.h>
#include <stdlib.h>
#include <string.h>

static crpx_status validate(sumauma_embedding x)
{
  if (!x.values || !x.rows || !x.columns) return CRPX_ERROR_INVALID_ARGUMENT;
  return x.rows > SIZE_MAX / sizeof(double) / x.columns ? CRPX_ERROR_OVERFLOW : CRPX_OK;
}

static crpx_status units(sumauma_embedding x, double **out)
{
  crpx_status status = validate(x);
  if (status) return status;
  *out = malloc(x.rows * x.columns * sizeof(double));
  if (!*out) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < x.rows; ++i) {
    size_t offset = i * x.columns;
    status = unit_vector(x.values + offset, x.columns, *out + offset, 1);
    if (status) return status;
  }
  return CRPX_OK;
}

/* Portable radix-2 transform. Reuse one twiddle table across coordinates
   and defer scaling until we extract the non-circular lags. */
typedef struct { double re, im; } wave;

static void fft(wave *a, size_t n, const wave *roots, int inverse)
{
  for (size_t i = 1, j = 0; i < n; ++i) {
    size_t bit = n >> 1;
    while (j & bit) {
      j ^= bit;
      bit >>= 1;
    }
    j |= bit;
    if (i < j) {
      wave tmp = a[i];
      a[i] = a[j];
      a[j] = tmp;
    }
  }
  for (size_t half = 1; half < n; half *= 2) {
    size_t step = n / (2 * half);
    for (size_t i = 0; i < n; i += 2 * half) {
      for (size_t j = 0; j < half; ++j) {
        wave r = roots[j * step], u = a[i + j], v = a[i + j + half];
        if (inverse) r.im = -r.im;
        double re = r.re * v.re - r.im * v.im, im = r.re * v.im + r.im * v.re;
        a[i + j] = (wave){u.re + re, u.im + im};
        a[i + j + half] = (wave){u.re - re, u.im - im};
      }
    }
  }
}

static int higher(const void *first, const void *second)
{
  const sumauma_peak *a = first, *b = second;
  if (a->score != b->score) return a->score > b->score ? -1 : 1;
  if (a->overlap != b->overlap) return a->overlap > b->overlap ? -1 : 1;
  return (a->lag > b->lag) - (a->lag < b->lag);
}

crpx_status sumauma_peaks(sumauma_embedding x, sumauma_embedding y, double offset, size_t minimum,
                          size_t separation, sumauma_peak *out, size_t capacity, size_t *count)
{
  if (!out || !count || !capacity || !separation || !minimum || minimum > x.rows || minimum > y.rows ||
      x.columns != y.columns || !isfinite(offset))
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = validate(x);
  if (!status) status = validate(y);
  if (status) return CRPX_REPORT_STATUS(status);
  size_t lags = x.rows + y.rows - 1, n = 1;
  while (n < lags) n *= 2;
  if (n > SIZE_MAX / (3 * sizeof(wave)) || lags > SIZE_MAX / sizeof(sumauma_peak) ||
      fabs(offset) > DBL_MAX / (2.0 * (double)lags)) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  double *a = NULL, *b = NULL;
  wave *work = calloc(3 * n, sizeof(wave));
  sumauma_peak *peaks = malloc(lags * sizeof *peaks);
  if (!work || !peaks) status = CRPX_ERROR_ALLOCATION;
  if (!status) status = units(x, &a);
  if (!status) status = units(y, &b);
  if (status) goto done;

  wave *roots = work + n, *power = work + 2 * n;
  for (size_t j = 0; j < n / 2; ++j) {
    double angle = -6.2831853071795864769 * (double)j / (double)n;
    roots[j] = (wave){cos(angle), sin(angle)};
  }
  for (size_t k = 0; k < x.columns; ++k) {
    /* Pack two real signals into a single complex transform F = X + iY.
       Hermitian symmetry gives X(t) and Y(t) from F(t) and conj(F(-t)).
       Accumulate conj(X)*Y across features before the one inverse FFT. */
    memset(work, 0, n * sizeof(wave));
    for (size_t i = 0; i < x.rows; ++i) work[i].re = a[i * x.columns + k];
    for (size_t i = 0; i < y.rows; ++i) work[i].im = b[i * y.columns + k];
    fft(work, n, roots, 0);
    for (size_t j = 0; j < n; ++j) {
      wave u = work[j], v = work[(n - j) % n];
      double xr = (u.re + v.re) * 0.5, xi = (u.im - v.im) * 0.5;
      double yr = (u.im + v.im) * 0.5, yi = (v.re - u.re) * 0.5;
      power[j].re += xr * yr + xi * yi;
      power[j].im += xr * yi - xi * yr;
    }
  }
  fft(power, n, roots, 1);
  size_t used = 0;
  for (size_t i = 0; i < lags; ++i) {
    ptrdiff_t lag = (ptrdiff_t)i - (ptrdiff_t)(x.rows - 1);
    size_t m = lag < 0 ? x.rows - (size_t)(-lag) : x.rows;
    size_t p = lag > 0 ? y.rows - (size_t)lag : y.rows;
    size_t length = m < p ? m : p;
    if (length < minimum) continue;
    size_t index = lag < 0 ? n - (size_t)(-lag) : (size_t)lag;
    double sum = power[index].re / (double)n;
    /* Cancellation in the inverse transform can nudge perfect matches
       outside the physical bounds, particularly at very short overlaps. */
    if (sum > (double)length) sum = (double)length;
    if (sum < -(double)length) sum = -(double)length;
    double score = (sum - offset * (double)length) / sqrt((double)length);
    peaks[used++] = (sumauma_peak){lag, length, sum, score};
  }
  qsort(peaks, used, sizeof *peaks, higher);
  /* Reuse transform scratch for the exclusion mask. Stop at the requested
     count. Each lag can be masked by at most two accepted neighbours. */
  unsigned char *excluded = (unsigned char *)work;
  memset(excluded, 0, lags);
  *count = 0;
  for (size_t i = 0; i < used && *count < capacity; ++i) {
    size_t j = (size_t)(peaks[i].lag + (ptrdiff_t)(x.rows - 1));
    if (excluded[j]) continue;
    out[(*count)++] = peaks[i];
    size_t start = j < separation ? 0 : j - separation + 1;
    size_t stop = separation > lags - j ? lags : j + separation;
    memset(excluded + start, 1, stop - start);
  }
done:
  free(work);
  free(peaks);
  free(a);
  free(b);
  return CRPX_REPORT_STATUS(status);
}

crpx_status sumauma_sketch(sumauma_embedding x, size_t width, uint64_t seed, double *out)
{
  if (!out || !width || width > x.columns) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = validate(x);
  if (status) return CRPX_REPORT_STATUS(status);
  double *row = malloc(x.columns * sizeof *row);
  uint64_t *map = malloc(x.columns * sizeof *map);
  if (!row || !map) status = CRPX_ERROR_ALLOCATION;
  /* One sign and one destination per original coordinate. No dense random
     matrix, training set or shared generator state is needed. */
  for (size_t k = 0; !status && k < x.columns; ++k) map[k] = crpx_hashint_splitmix64(seed + k);
  for (size_t i = 0; !status && i < x.rows; ++i) {
    status = unit_vector(x.values + i * x.columns, x.columns, row, 1);
    if (status) break;
    double *dst = out + i * width;
    memset(dst, 0, width * sizeof(double));
    for (size_t k = 0; k < x.columns; ++k)
      dst[(map[k] >> 1) % width] += (map[k] & 1) ? row[k] : -row[k];
    if (unit_vector(dst, width, dst, 1)) status = CRPX_ERROR_NUMERIC;
  }
  free(row);
  free(map);
  return CRPX_REPORT_STATUS(status);
}

static double dot(const double *x, const double *y, size_t d)
{
  double value = 0;
  for (size_t k = 0; k < d; ++k) value += x[k] * y[k];
  return value;
}

static size_t nearest(const double *row, const double *centres, size_t states, size_t d)
{
  size_t best = 0;
  double score = -INFINITY;
  for (size_t c = 0; c < states; ++c) {
    double s = dot(row, centres + c * d, d);
    if (s > score) {
      score = s;
      best = c;
    }
  }
  return best;
}

crpx_status sumauma_fit_codebook(sumauma_embedding x, size_t states, size_t iterations, double *out)
{
  if (!states || states > 256 || states > x.rows || !iterations || !out)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  double *data = NULL;
  crpx_status status = units(x, &data);
  size_t d = x.columns;
  double *sums = NULL, *best = NULL;
  uint8_t *labels = NULL;
  if (status) goto done;
  sums = malloc(states * d * sizeof(double));
  best = malloc(x.rows * sizeof(double));
  labels = malloc(x.rows);
  if (!sums || !best || !labels) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  /* Start at row zero, then choose the row least similar to its nearest
     existing centre. Update that similarity incrementally for each seed. */
  size_t next = 0;
  for (size_t c = 0; c < states; ++c) {
    memcpy(out + c * d, data + next * d, d * sizeof(double));
    next = 0;
    for (size_t i = 0; i < x.rows; ++i) {
      double s = dot(data + i * d, out + c * d, d);
      if (!c || s > best[i]) best[i] = s;
      if (best[i] < best[next]) next = i;
    }
  }
  for (size_t t = 0; t < iterations; ++t) {
    int changed = 0;
    memset(sums, 0, states * d * sizeof(double));
    for (size_t i = 0; i < x.rows; ++i) {
      const double *row = data + i * d;
      size_t c = nearest(row, out, states, d);
      if (!t || labels[i] != c) changed = 1;
      labels[i] = (uint8_t)c;
      for (size_t j = 0; j < d; ++j) sums[c * d + j] += row[j];
    }
    if (!changed) break;
    /* Retain the previous centre for empty or exactly cancelling clusters.
       unit_vector validates before writing any coordinates. */
    for (size_t c = 0; c < states; ++c) unit_vector(sums + c * d, d, out + c * d, 1);
  }
done:
  free(sums);
  free(best);
  free(labels);
  free(data);
  return CRPX_REPORT_STATUS(status);
}

crpx_status sumauma_quantise(sumauma_embedding x, sumauma_embedding centres, uint8_t *out)
{
  if (!out || centres.rows > 256 || x.columns != centres.columns)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  double *book = NULL, *row = NULL;
  crpx_status status = validate(x);
  if (!status) status = units(centres, &book);
  if (!status) {
    row = malloc(x.columns * sizeof(double));
    if (!row) status = CRPX_ERROR_ALLOCATION;
  }
  for (size_t i = 0; !status && i < x.rows; ++i) {
    status = unit_vector(x.values + i * x.columns, x.columns, row, 1);
    if (!status) out[i] = (uint8_t)nearest(row, book, centres.rows, x.columns);
  }
  free(book);
  free(row);
  return CRPX_REPORT_STATUS(status);
}

typedef struct { uint64_t hash; size_t start; } window;

static int earlier(const void *first, const void *second)
{
  const window *a = first, *b = second;
  if (a->hash != b->hash) return a->hash < b->hash ? -1 : 1;
  return (a->start > b->start) - (a->start < b->start);
}

crpx_status sumauma_kmers(const uint8_t *data, size_t length, size_t k, size_t *out, size_t capacity, size_t *count)
{
  if (!data || !length || !k || !out || !capacity || !count) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *count = 0;
  if (length < k) return CRPX_OK;
  size_t n = length - k + 1;
  if (n > SIZE_MAX / sizeof(window)) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  window *windows = malloc(n * sizeof *windows);
  if (!windows) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  crpx_rolling_hash *h = NULL;
  crpx_status status = crpx_rolling_hash_new(k, 0, &h);
  if (!status) status = crpx_rolling_hash_reset(h, data, length);
  for (size_t i = 0; !status && i < n; ++i) {
    status = crpx_rolling_hash_next(h, &windows[i].hash, &windows[i].start);
    /* Mix polynomial hashes before bottom-k sampling to disperse small codes. */
    if (!status) windows[i].hash = crpx_hashint_splitmix64(windows[i].hash);
  }
  crpx_rolling_hash_free(h);
  if (!status) {
    qsort(windows, n, sizeof *windows, earlier);
    size_t first = 0;
    for (size_t i = 0; i < n && *count < capacity; ++i) {
      if (i && windows[i].hash != windows[i - 1].hash) first = *count;
      size_t j = first;
      while (j < *count && memcmp(data + out[j], data + windows[i].start, k)) ++j;
      if (j == *count) out[(*count)++] = windows[i].start;
    }
  }
  free(windows);
  return CRPX_REPORT_STATUS(status);
}
