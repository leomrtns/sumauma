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

/* Row-major means. In sequence alignment the means include gaps as zeros.
   For letters or 3Di the columns are A..Z. Each row also has occupancy
   (fraction present) and variance (sum of coordinate population variances
   over present observations). All three arrays belong to the result. */
typedef struct {
  double *values;
  size_t rows, columns;
  double *occupancy, *variance;
} sumauma_profile;

typedef struct {
  size_t count, length;
  char **rows;               /* count NUL-terminated rows in input order, '-' for gaps. */
  sumauma_merge *merges;     /* count-1 records, root last. */
  sumauma_profile *profiles; /* Optional count-1 summaries, same order as merges. */
  double objective_before, objective_after; /* Leaf sum of pairs in sumauma_align_profiles only. */
  size_t proposed, accepted; /* Neighbour interchanges tried and retained. */
} sumauma_greedy_result;

typedef struct { size_t left, right; } sumauma_guide_pair;

typedef struct {
  sumauma_options alignment;        /* Global only. Use gap costs and cosine_offset. */
  const sumauma_guide_pair *guide;   /* Optional explicit fixed guide. */
  size_t guide_count;               /* Zero for NULL, otherwise count-1. */
  int average_linkage;              /* Infer a fixed guide from original pairs only. Excludes guide. */
  double uncertainty;               /* Non-negative shrinkage strength, 0 disables it. */
  size_t refinement_rounds;         /* Maximum improving tree moves after the initial alignment. */
  int keep_profiles;
} sumauma_profile_options;

/* Default to greedy, no shrinkage or refinement, retained profiles. */
void sumauma_profile_options_init(sumauma_profile_options *options);

/* Supply at least two labelled sequences, all with the same representation:
   letters, a parallel 3Di string or per-residue embeddings of a common width.
   The output rows always contain the original residues. Inputs are borrowed.
   A guide joins distinct, still-live children at each step. Average linkage
   uses distances max(0,1-offset) minus leaf similarity. Otherwise choose
   the greatest length-normalised similarity, then smallest ordered IDs.
   Parent scores use a dot product of means minus the offset. Shrinkage scales
   each mean by 1/sqrt(1+uncertainty*(1-occupancy+occupancy*variance)) for
   scoring only. Refinement accepts strict increases in the unshrunk sum of
   leaf-pair scores after removing double gaps, with affine penalties.
   NULL options select defaults. On success *out owns the complete result.
   On failure *out is NULL when supplied. Statuses as for sumauma_align_with. */
crpx_status sumauma_align_profiles(const sumauma_sequence *sequences, size_t count,
                                   const sumauma_profile_options *options, sumauma_greedy_result **out);

/* Greedy shortcuts without the all-leaf objective. Pass global options or
   NULL for defaults. The second call also retains all internal profiles.
   Both return rooted merge trees without inferred biological branch lengths. */
crpx_status sumauma_greedy(const sumauma_sequence *sequences, size_t count,
                           const sumauma_options *options, sumauma_greedy_result **out);
crpx_status sumauma_greedy_with_profiles(const sumauma_sequence *sequences, size_t count,
                                         const sumauma_options *options, sumauma_greedy_result **out);
void sumauma_greedy_free(sumauma_greedy_result *result); /* NULL is safe. */

/* Rigid summaries of a fixed alignment, one per merge. Coordinate means
   and trace variances exclude gaps. Units are input length and length^2. */
typedef struct {
  size_t count; /* Number of internal profiles, equal to leaf_count-1. */
  sumauma_profile *profiles;
} sumauma_coordinate_result;

/* Borrow leaf_count-1 ordered merge paths and leaf_count coordinate matrices.
   Supply one finite XYZ row per ungapped residue, in common units. At each
   merge fit the right child into the left frame by least squares over M
   columns. Requires at least three matches and centred cross-covariance of
   rank >=2 at every merge (CRPX_ERROR_RANK otherwise). No reflection or
   scaling. This describes the observed coordinates conditional on a chosen
   alignment. On success free *out with sumauma_coordinates_free. On failure
   *out is NULL if supplied. Errors as for sumauma_align_profiles and SVD. */
crpx_status sumauma_superpose_profiles(const sumauma_merge *merges, const sumauma_embedding *coordinates,
                                       size_t leaf_count, sumauma_coordinate_result **out);
void sumauma_coordinates_free(sumauma_coordinate_result *result);

#ifdef __cplusplus
}
#endif
#endif
