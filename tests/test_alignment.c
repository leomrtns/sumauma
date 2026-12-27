/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define CHECK(expr) do { if (!(expr)) { fprintf(stderr, "%d: %s\n", __LINE__, #expr); return 1; } } while (0)

int main(void)
{
  sumauma_sequence a = {.residues = "mKT"}, b = {.residues = "MT"};
  sumauma_alignment *r = NULL;
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_OK);
  CHECK(r && r->score == 1 && r->length == 3);
  CHECK(!strcmp(r->first, "mKT") && !strcmp(r->second, "M-T"));
  CHECK(!r->first_3di && !r->second_3di);
  sumauma_alignment_free(r);

  a.three_di = "acd";
  b.three_di = "AC";
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_OK);
  CHECK(r->score == 1 && !strcmp(r->first, "mKT") && !strcmp(r->second, "MT-"));
  CHECK(!strcmp(r->first_3di, "acd") && !strcmp(r->second_3di, "AC-"));
  sumauma_alignment_free(r);

  b.three_di = "A";
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  b.three_di = NULL;
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  a.three_di = NULL;
  double x[] = {DBL_MAX, DBL_MAX, -1, 1, 1, 0};
  double y[] = {DBL_MIN, DBL_MIN, -2, 2};
  a.embedding = (sumauma_embedding){x, 3, 2};
  b.embedding = (sumauma_embedding){y, 2, 2};
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_OK);
  CHECK(fabs(r->score + 1) < 1e-12 && !strcmp(r->second, "MT-"));
  sumauma_alignment_free(r);
  x[0] = NAN;
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  a.embedding.columns = SIZE_MAX;
  CHECK(sumauma_align(&a, &b, NULL, &r) == CRPX_ERROR_OVERFLOW && !r);

  a = (sumauma_sequence){.residues = "A"};
  b = (sumauma_sequence){.residues = "ABBB"};
  sumauma_scoring p = sumauma_scoring_default();
  p.gap_extend = 0.25;
  CHECK(sumauma_align(&a, &b, &p, &r) == CRPX_OK);
  CHECK(!strcmp(r->first, "A---") && r->score == -1.5);
  sumauma_alignment_free(r);
  p.match = DBL_MAX;
  CHECK(sumauma_align(&a, &b, &p, &r) == CRPX_ERROR_OVERFLOW && !r);
  CHECK(sumauma_align(NULL, &b, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  CHECK(sumauma_align(&a, &b, NULL, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK(crpx_status_last_error() == CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_alignment_free(NULL);
  return 0;
}
