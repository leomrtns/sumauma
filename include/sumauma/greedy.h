/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_GREEDY_H
#define SUMAUMA_GREEDY_H

#include <sumauma/alignment.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Merge i creates node count+i from two lower IDs. Leaves are the zero-based
   input indices. Each operation consumes a column of both children (M), the
   left child (D) or the right child (I). The NUL-terminated path has one byte
   per parent column. Score is the global optimum divided by the longer child
   length. It is a similarity, with no statistical or branch-length units. */
typedef struct {
  size_t left, right;
  double score;
  char *operations;
} sumauma_merge;

/* Row-major means in the original coordinates, possibly zero. For letters
   the columns are A..Z, with each frequency divided by the descendant count. */
typedef struct {
  double *values;
  size_t rows, columns;
} sumauma_profile;

typedef struct {
  size_t count, length;
  char **rows;           /* count NUL-terminated rows in input order, '-' for gaps. */
  sumauma_merge *merges; /* count-1 records, root last. */
  sumauma_profile *profiles; /* Optional count-1 summaries, same order as merges. */
} sumauma_greedy_result;

/* Experimental progressive alignment and rooted merge tree. Supply at least
   two labelled sequences, either all with residue embeddings of a common width
   or all without (case-insensitive one-hot letters). Inputs are borrowed.
   Only global mode without a substitution table or 3Di track is supported.
   Uses gap_open, gap_extend and cosine_offset. NULL selects pairwise defaults.
   Each parent column averages unit vectors over its descendant leaves with
   gaps contributing zero. Score a column pair by dot product minus offset.
   Ties prefer the lexicographically smallest ordered pair of node IDs.
   On success *out owns the complete result. On failure *out is NULL when
   supplied. Returns Curupixa statuses as for sumauma_align_with. */
crpx_status sumauma_greedy(const sumauma_sequence *sequences, size_t count,
                           const sumauma_options *options, sumauma_greedy_result **out);
/* Also retain each parent profile in its own coordinates, including the
   root. The result owns the profiles. Free with sumauma_greedy_free(). */
crpx_status sumauma_greedy_with_profiles(const sumauma_sequence *sequences, size_t count,
                                         const sumauma_options *options, sumauma_greedy_result **out);
void sumauma_greedy_free(sumauma_greedy_result *result); /* NULL is safe. */

#ifdef __cplusplus
}
#endif
#endif
