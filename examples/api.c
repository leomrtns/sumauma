/* SPDX-License-Identifier: MIT */
#include <stdio.h>
#include <sumauma/alignment.h>

int main(void)
{
  const double x[] = {1, 0, 0, 1, -1, 0};
  const double y[] = {1, 0, 0, 1};
  sumauma_sequence a = {.residues = "MKT", .embedding = {x, 3, 2}};
  sumauma_sequence b = {.residues = "MT", .embedding = {y, 2, 2}};
  sumauma_scoring scoring = sumauma_scoring_default();
  scoring.gap_open = 0.5;
  sumauma_alignment *result = NULL;
  crpx_status status = sumauma_align(&a, &b, &scoring, &result);
  if (status != CRPX_OK) {
    fprintf(stderr, "%s\n", crpx_status_string(status));
    return 1;
  }
  printf("%s\n%s\nscore %g\n", result->first, result->second, result->score);
  sumauma_alignment_free(result);
  return 0;
}
