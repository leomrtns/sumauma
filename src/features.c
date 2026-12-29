/* SPDX-License-Identifier: MIT */
#include <sumauma/features.h>
#include <curupixa/affine.h>
#include <curupixa/centroids.h>
#include <curupixa/global/hash_functions_generators.h>
#include <curupixa/numerics.h>
#include <curupixa/rolling_hash.h>
#include <curupixa/sketch.h>
#include <curupixa/transforms.h>
#include "unit.h"

#include <float.h>
#include <stdio.h>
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
  return crpx_normalise_rows(x.values, x.rows, x.columns, *out);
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
  size_t lags = x.rows + y.rows - 1;
  if (lags > SIZE_MAX / sizeof(sumauma_peak) ||
      fabs(offset) > DBL_MAX / (2.0 * (double)lags)) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  double *a = NULL, *b = NULL;
  double *sums = malloc(lags * sizeof *sums);
  sumauma_peak *peaks = malloc(lags * sizeof *peaks);
  if (!sums || !peaks) status = CRPX_ERROR_ALLOCATION;
  if (!status) status = units(x, &a);
  if (!status) status = units(y, &b);
  /* Curupixa chooses direct summation for small inputs and the FFT
     otherwise. Non-circular lags start at 1 - x.rows in both cases. */
  if (!status) status = crpx_cross_correlate(a, x.rows, b, y.rows, x.columns, NULL, sums);
  if (status) goto done;

  size_t used = 0;
  for (size_t i = 0; i < lags; ++i) {
    ptrdiff_t lag = (ptrdiff_t)i - (ptrdiff_t)(x.rows - 1);
    size_t m = lag < 0 ? x.rows - (size_t)(-lag) : x.rows;
    size_t p = lag > 0 ? y.rows - (size_t)lag : y.rows;
    size_t length = m < p ? m : p;
    if (length < minimum) continue;
    double sum = sums[i];
    /* Cancellation in the inverse transform can nudge perfect matches
       outside the physical bounds, particularly at very short overlaps. */
    if (sum > (double)length) sum = (double)length;
    if (sum < -(double)length) sum = -(double)length;
    double score = (sum - offset * (double)length) / sqrt((double)length);
    peaks[used++] = (sumauma_peak){lag, length, sum, score};
  }
  qsort(peaks, used, sizeof *peaks, higher);
  /* Reuse the sums for the exclusion mask. Stop at the requested
     count. Each lag can be masked by at most two accepted neighbours. */
  unsigned char *excluded = (unsigned char *)sums;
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
  free(sums);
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

crpx_status sumauma_fit_codebook(sumauma_embedding x, size_t states, size_t iterations, double *out)
{
  if (!states || states > 256 || states > x.rows || !iterations || !out)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  double *data = NULL;
  crpx_status status = units(x, &data);
  size_t d = x.columns, seeds[256];
  double *best = status ? NULL : malloc(x.rows * sizeof(double));
  if (!best) {
    free(data);
    return CRPX_REPORT_STATUS(status ? status : CRPX_ERROR_ALLOCATION);
  }
  /* Keep the established deterministic farthest-first starts. Saturate
     selected rows so that duplicate directions still yield distinct indices. */
  seeds[0] = 0;
  for (size_t c = 1; c < states; ++c) {
    size_t next = 0;
    for (size_t i = 0; i < x.rows; ++i) {
      double similarity = dot(data + i * d, data + seeds[c - 1] * d, d);
      if (c == 1 || similarity > best[i]) best[i] = similarity;
      if (i == seeds[c - 1]) best[i] = INFINITY;
      if (best[i] < best[next]) next = i;
    }
    seeds[c] = next;
  }
  /* Upstream performs its own stable unit scaling on the original data.
     Release the normalised seed-selection scratch before fitting. */
  free(best);
  free(data);
  crpx_centroid_options options;
  crpx_centroid_options_init(&options);
  options.method = CRPX_CENTROID_LLOYD;
  options.metric = CRPX_CENTROID_SPHERICAL;
  options.passes = iterations;
  crpx_rng_stream stream;
  crpx_rng_stream_init(&stream, 0, 0);
  crpx_partition *fit = NULL;
  status = crpx_centroids_fit(x.values, x.rows, d, states, seeds, &stream, &options, NULL, &fit);
  if (!status) memcpy(out, fit->centres, states * d * sizeof(double));
  crpx_partition_free(fit);
  return CRPX_REPORT_STATUS(status);
}

crpx_status sumauma_quantise(sumauma_embedding x, sumauma_embedding centres, uint8_t *out)
{
  if (!out || centres.rows > 256 || x.columns != centres.columns)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = validate(x);
  if (!status) status = validate(centres);
  if (status) return CRPX_REPORT_STATUS(status);
  if (x.rows > SIZE_MAX / sizeof(size_t)) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  size_t *labels = malloc(x.rows * sizeof *labels);
  if (!labels) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  status = crpx_centroids_assign(x.values, x.rows, x.columns, centres.values, centres.rows,
                                 CRPX_CENTROID_SPHERICAL, NULL, labels, NULL, NULL);
  /* Every code fits because the public alphabet is capped at 256. */
  if (!status)
    for (size_t i = 0; i < x.rows; ++i) out[i] = (uint8_t)labels[i];
  free(labels);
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

/* Emit the leftmost minimum only when its position changes. Feed each
   record to a fresh selector, so no word or window spans a boundary. */
crpx_status sumauma_minimisers(const uint8_t *data, size_t length, size_t k, size_t width,
                               size_t *out, size_t *count)
{
  if (!data || !length || !k || !width || !out || !count) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *count = 0;
  if (length < k || length - k + 1 < width) return CRPX_OK;
  crpx_rolling_hash *hashes = NULL;
  crpx_minimiser_window *selector = NULL;
  crpx_status status = crpx_rolling_hash_new(k, 0, &hashes);
  if (!status) status = crpx_rolling_hash_reset(hashes, data, length);
  if (!status) status = crpx_minimiser_window_new(width, &selector);
  for (size_t i = 0; !status && i <= length - k; ++i) {
    uint64_t hash;
    size_t position;
    crpx_minimiser selected;
    bool emitted;
    status = crpx_rolling_hash_next(hashes, &hash, &position);
    if (!status)
      status = crpx_minimiser_window_add(selector, crpx_hashint_splitmix64(hash), position, &selected, &emitted);
    if (!status && emitted) out[(*count)++] = selected.position;
  }
  crpx_rolling_hash_free(hashes);
  crpx_minimiser_window_free(selector);
  return CRPX_REPORT_STATUS(status);
}

/* Concatenation preserves direction and position relative to the centre.
   Keep the centre in the same slot at both ends, padding beyond the unit. */
crpx_status sumauma_context_windows(sumauma_embedding x, size_t radius, double *out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = validate(x);
  if (status) return CRPX_REPORT_STATUS(status);
  size_t limit = SIZE_MAX / sizeof(double) / x.rows / x.columns;
  if (radius > (limit - 1) / 2) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < x.rows * x.columns; ++i)
    if (!isfinite(x.values[i])) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  size_t width = (2 * radius + 1) * x.columns;
  memset(out, 0, x.rows * width * sizeof *out);
  for (size_t i = 0; i < x.rows; ++i) {
    size_t left = i < radius ? i : radius;
    size_t right = x.rows - i - 1 < radius ? x.rows - i - 1 : radius;
    memcpy(out + i * width + (radius - left) * x.columns, x.values + (i - left) * x.columns,
           (left + 1 + right) * x.columns * sizeof *out);
  }
  return CRPX_OK;
}

/* Only established correspondences enter the count matrix. State numbers
   are arbitrary, so the labels here exist solely to preserve byte order. */
crpx_status sumauma_pair_scores(size_t states, const uint8_t *first, const uint8_t *second, size_t length,
                                double pseudocount, double *out)
{
  if (!states || states > 256 || !length || !first || !second || !out || !isfinite(pseudocount) || pseudocount <= 0)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  double *counts = calloc(states * states, sizeof *counts);
  if (!counts) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  crpx_status status = crpx_pair_counts_add(states, first, second, length, NULL, true, counts);
  char names[256][4];
  const char *labels[256];
  for (size_t i = 0; i < states; ++i) {
    snprintf(names[i], sizeof names[i], "%u", (unsigned)i);
    labels[i] = names[i];
  }
  crpx_score_matrix *scores = NULL;
  if (!status)
    status = crpx_score_matrix_new_from_pair_counts(states, labels, counts, pseudocount, log(2.0), &scores);
  if (!status) memcpy(out, scores->scores, states * states * sizeof *out);
  crpx_score_matrix_free(scores);
  free(counts);
  return CRPX_REPORT_STATUS(status);
}
