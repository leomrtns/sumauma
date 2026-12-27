/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_ALIGNMENT_H
#define SUMAUMA_ALIGNMENT_H

#include <stddef.h>
#include <curupixa/status.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Borrowed row-major matrix. Supply rows * columns finite doubles, one nonzero
   vector per residue. Zero-initialise the entire view when absent. */
typedef struct {
  const double *values;
  size_t rows, columns;
} sumauma_embedding;

/* Nonempty, ungapped, NUL-terminated ASCII letters. Both inputs must carry the
   same representation. Omit both optional fields for amino acid identity, set
   three_di for state identity (one letter per residue), or supply embeddings
   with the same number of columns for cosine scoring. */
typedef struct {
  const char *residues;
  const char *three_di;
  sumauma_embedding embedding;
} sumauma_sequence;

/* All scores must be finite. A run of k gaps costs gap_open + (k-1)*gap_extend,
   including at the ends. Penalties are non-negative. Cosine scoring ignores
   match and mismatch. */
typedef struct {
  double match, mismatch, gap_open, gap_extend;
} sumauma_scoring;

sumauma_scoring sumauma_scoring_default(void); /* +2, -1, 3, 1 */

/* Owned, NUL-terminated rows with '-' for gaps. State rows are NULL unless
   three_di was supplied. All present rows have length columns. */
typedef struct {
  double score;
  size_t length;
  char *first, *second;
  char *first_3di, *second_3di;
} sumauma_alignment;

/* Global affine alignment, forbidding adjacent gaps in opposite rows. Identity
   is case-insensitive. Input case is preserved. Pass NULL for default scoring.
   The inputs are borrowed for the call. On success *out owns the result.
   On failure *out is NULL (if supplied). Returns a Curupixa status for invalid
   inputs, unsafe dimensions or scores, or allocation failure. */
crpx_status sumauma_align(const sumauma_sequence *first, const sumauma_sequence *second,
                          const sumauma_scoring *scoring, sumauma_alignment **out);
void sumauma_alignment_free(sumauma_alignment *alignment); /* NULL is safe. */

#ifdef __cplusplus
}
#endif
#endif
