/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_UNIT_H
#define SUMAUMA_UNIT_H

#include <curupixa/status.h>
#include <math.h>
#include <stddef.h>

/* Scale before squaring so that both subnormal and near-DBL_MAX inputs work.
   A stride of one permits in-place use. The pairwise kernel also uses this
   to interleave coordinates from adjacent target residues. */
static inline crpx_status unit_vector(const double *src, size_t d, double *dst, size_t stride)
{
  double scale = 0, sum = 0;
  for (size_t k = 0; k < d; ++k) {
    if (!isfinite(src[k])) return CRPX_ERROR_INVALID_ARGUMENT;
    if (fabs(src[k]) > scale) scale = fabs(src[k]);
  }
  if (!scale) return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t k = 0; k < d; ++k) {
    double value = src[k] / scale;
    dst[k * stride] = value;
    sum += value * value;
  }
  double factor = 1 / sqrt(sum);
  for (size_t k = 0; k < d; ++k) dst[k * stride] *= factor;
  return CRPX_OK;
}
#endif
