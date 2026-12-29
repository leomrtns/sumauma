/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_FEATURES_H
#define SUMAUMA_FEATURES_H

#include <sumauma/alignment.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* All matrices are nonempty row-major views as in alignment.h. Outputs are
   caller-owned, disjoint from inputs and unspecified on failure. */
typedef struct {
  ptrdiff_t lag;       /* Second index minus first index. */
  size_t overlap;
  double cosine_sum;   /* Ungapped sum, before subtracting the offset. */
  double score;        /* (cosine_sum - offset * overlap) / sqrt(overlap). */
} sumauma_peak;

/* Rank ungapped diagonals by cross-correlation. Write at most capacity
   records in decreasing score order, setting *count to the number returned.
   minimum (overlap), separation (absolute lag difference) and capacity must
   be positive. minimum may not exceed the shorter input length. */
crpx_status sumauma_peaks(sumauma_embedding x, sumauma_embedding y, double offset, size_t minimum,
                          size_t separation, sumauma_peak *out, size_t capacity, size_t *count);

/* Signed feature hashing of unit vectors to 1..columns coordinates, returned
   as rows * width doubles. Use the same seed and width for every input.
   A zero projection from cancellation is a numeric error. */
crpx_status sumauma_sketch(sumauma_embedding x, size_t width, uint64_t seed, double *out);

/* Fit 1..256 unit centres by spherical k-means. Supply at least states rows
   and one iteration. Write states * columns doubles, the centres in code
   order. Fewer distinct directions may give duplicate centres. */
crpx_status sumauma_fit_codebook(sumauma_embedding x, size_t states, size_t iterations, double *out);

/* Map each row to its nearest centre by cosine, breaking ties by lowest
   index. Write rows bytes, including possible zero bytes. */
crpx_status sumauma_quantise(sumauma_embedding x, sumauma_embedding centres, uint8_t *out);

/* Return up to capacity distinct sampled k-mers as zero-based offsets into
   data in ascending rolling hash order. Collisions are resolved by comparing
   bytes. Short inputs give zero offsets. All sizes must be positive. */
crpx_status sumauma_kmers(const uint8_t *data, size_t length, size_t k, size_t *out, size_t capacity, size_t *count);

/* Return the positions of minimum mixed hashes in consecutive windows
   of width k-mers. Emit changes only, breaking ties at the leftmost word.
   Supply length offsets. Positive sizes, zero hits for short inputs. */
crpx_status sumauma_minimisers(const uint8_t *data, size_t length, size_t k, size_t width,
                               size_t *out, size_t *count);

/* Concatenate row i and up to radius neighbours on each side in input
   order, padding missing rows with zeros. Call separately for each unit.
   Write rows * (2 * radius + 1) * columns doubles. */
crpx_status sumauma_context_windows(sumauma_embedding x, size_t radius, double *out);

/* Learn symmetric natural log odds from length > 0 aligned training pairs,
   excluding gaps. Codes must be in [0,states), states in 1..256. Add a
   positive pseudocount to every ordered cell. Write states * states doubles. */
crpx_status sumauma_pair_scores(size_t states, const uint8_t *first, const uint8_t *second, size_t length,
                                double pseudocount, double *out);

#ifdef __cplusplus
}
#endif
#endif
