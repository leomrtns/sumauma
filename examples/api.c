/* SPDX-License-Identifier: MIT */
#include <stdio.h>
#include <sumauma/alignment.h>

int main(void)
{
  const double x[] = {1, 0, 0, 1, -1, 0};
  const double y[] = {1, 0, 0, 1};
  sumauma_sequence a = {.residues = "MKT", .embedding = {x, 3, 2}};
  sumauma_sequence b = {.residues = "MT", .embedding = {y, 2, 2}};
  sumauma_options options = sumauma_options_default();
  options.scoring.gap_open = 0.5;
  sumauma_workspace *workspace = NULL;
  sumauma_alignment *result = NULL;

  /* Score both candidates without a traceback matrix. */
  const double z[] = {0, -1, -1, 0};
  sumauma_sequence targets[] = {b, {.residues = "FA", .embedding = {z, 2, 2}}};
  double scores[2];
  crpx_status status = sumauma_workspace_new(&workspace);
  if (!status) status = sumauma_score_many(workspace, &a, targets, 2, &options, scores);

  /* Recover the path of the highest-scoring candidate only. */
  if (!status) {
    const sumauma_sequence *best = &targets[scores[1] > scores[0]];
    status = sumauma_align_with(workspace, &a, best, &options, &result);
  }
  sumauma_workspace_free(workspace);
  if (status) {
    fprintf(stderr, "%s\n", crpx_status_string(status));
    return 1;
  }
  printf("%s\n%s\nscore %g\npath %s\n", result->first, result->second, result->score, result->operations);
  sumauma_alignment_free(result);
  return 0;
}
