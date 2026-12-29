/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_ALIGNMENT_H
#define SUMAUMA_ALIGNMENT_H

#include <stddef.h>
#include <stdint.h>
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
   with the same number of columns for cosine scoring. For unlabelled vector
   sequences, omit residues on both inputs and supply embedding shapes. */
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

/* GLOBAL charges all gaps. LOCAL returns the best positive segment, or
   an empty path. SEMIGLOBAL aligns the whole first sequence, allowing free
   overhangs of the second. Returned paths exclude those overhangs. */
typedef enum { SUMAUMA_GLOBAL, SUMAUMA_LOCAL, SUMAUMA_SEMIGLOBAL } sumauma_mode;

/* Borrowed square substitution table. Alphabet is a NUL-terminated string of
   size distinct ASCII letters ignoring case. Rows index the first sequence.
   Unknown letters are errors. A zero-initialised view selects identity. */
typedef struct {
  const char *alphabet;
  const double *values;
  size_t size;
} sumauma_matrix;

typedef struct {
  sumauma_scoring scoring;
  sumauma_mode mode;
  sumauma_matrix matrix; /* Labelled letters/3Di, or raw byte table in align_codes. */
  double cosine_offset;  /* Subtracted per paired vector, zero for letters. */
} sumauma_options;

sumauma_options sumauma_options_default(void); /* Global, identity or cosine. */

#define SUMAUMA_PROTEIN_ALPHABET "ARNDCQEGHILKMFPSTWYV"
/* Construct 20 x 20 natural log odds in the order above. Model is one of
   "lg", "wag", "jtt", "dayhoff". Distance is positive, in expected changes
   per residue. Writes only on success. Core-only builds return UNSUPPORTED. */
crpx_status sumauma_protein_matrix(const char *model, double distance, double values[400]);

/* As above, reading a 20-state PAML exchangeability and frequency
   file explicitly. The file must use SUMAUMA_PROTEIN_ALPHABET order.
   The caller owns the path. No process-wide settings are changed. */
crpx_status sumauma_protein_matrix_read_paml(const char *path, double distance, double values[400]);

/* Owned, NUL-terminated rows with '-' for gaps. State rows are NULL unless
   three_di was supplied. Unlabelled vector inputs yield NULL residue rows.
   All present rows have length columns. Source intervals are zero-based and
   half-open. Each operations byte consumes both (M), first only (D) or second
   only (I). M includes mismatches. The final byte is followed by a NUL. */
typedef struct {
  double score;
  size_t length;
  char *first, *second;
  char *first_3di, *second_3di;
  size_t first_start, first_end, second_start, second_end;
  char *operations;
} sumauma_alignment;

/* One mutable workspace per concurrent call. Reuse it between any modes and
   shapes. Scratch storage grows on demand and is released on free. */
typedef struct sumauma_workspace sumauma_workspace;
crpx_status sumauma_workspace_new(sumauma_workspace **out);
void sumauma_workspace_free(sumauma_workspace *workspace);

/* As for sumauma_align below, with explicit workspace and optional options.
   NULL options select the defaults. Results outlive the workspace. */
crpx_status sumauma_align_with(sumauma_workspace *workspace, const sumauma_sequence *first,
                               const sumauma_sequence *second, const sumauma_options *options,
                               sumauma_alignment **out);

/* Local alignment restricted to cells with |(j-i)-lag| <= radius. The
   centre diagonal must intersect the input. Requires explicit LOCAL options.
   Exact within the band only. Ownership and errors as for align_with. */
crpx_status sumauma_align_band(sumauma_workspace *workspace, const sumauma_sequence *first,
                               const sumauma_sequence *second, const sumauma_options *options,
                               ptrdiff_t lag, size_t radius, sumauma_alignment **out);

/* Align two nonempty byte arrays by exact code equality in any mode. All
   256 values including zero are data. Supply no cosine offset. For a score table use matrix={NULL,values,width}
   with 1..256 rows in byte order. Otherwise use identity scores.
   Returns a path and spans with NULL residue rows, as for unlabelled vectors. */
crpx_status sumauma_align_codes(sumauma_workspace *workspace, const uint8_t *first, size_t m,
                                const uint8_t *second, size_t n, const sumauma_options *options,
                                sumauma_alignment **out);

/* Score query against count targets in order, without traceback. All arrays
   are borrowed. Supply at least count doubles, disjoint from inputs. Ignore
   all output on failure. A count of zero permits NULL targets and scores. */
crpx_status sumauma_score_many(sumauma_workspace *workspace, const sumauma_sequence *query,
                               const sumauma_sequence *targets, size_t count,
                               const sumauma_options *options, double *scores);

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
