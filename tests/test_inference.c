/* SPDX-License-Identifier: MIT */
#include <sumauma/inference.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#define CHECK(test) do { if (!(test)) { fprintf(stderr, "%d: %s\n", __LINE__, #test); return 1; } } while (0)
int main(void)
{
  double operator[] = {1, 0, 0, 2}, observations[] = {2, 3}, means[2] = {0}, draws[4];
  sumauma_gaussian_inverse *inverse = NULL, empty = {0};
  CHECK(sumauma_gaussian_inverse_sample(&empty, means, 1, 61, draws) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK(sumauma_gaussian_inverse_predict(&empty, observations, means) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK(!sumauma_gaussian_inverse_new((sumauma_embedding){operator,2,2}, .5, 2, &inverse));
  CHECK(!sumauma_gaussian_inverse_predict(inverse, observations, means));
  CHECK(fabs(means[0] - 1.6) < 1e-12 && fabs(means[1] - 12/8.5) < 1e-12);
  CHECK(!sumauma_gaussian_inverse_sample(inverse, means, 2, 61, draws));
  CHECK(sumauma_gaussian_inverse_sample(inverse, means, SIZE_MAX, 61, draws) == CRPX_ERROR_OVERFLOW);
  sumauma_gaussian_inverse_free(inverse);
  CHECK(sumauma_gaussian_inverse_new((sumauma_embedding){operator,2,2}, 0, 2, &inverse) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK(!inverse);
  double pairs[] = {log(.45),log(.45)}, gap[] = {log(.5),log(.5)};
  sumauma_alignment_posterior *posterior = NULL;
  CHECK(!sumauma_pair_hmm_posterior((sumauma_embedding){pairs,2,1},gap,gap,NULL,&posterior));
  CHECK(fabs(posterior->matches[0] - .045/.059) < 1e-12 && fabs(posterior->matches[1] - .014/.059) < 1e-12);
  sumauma_alignment_posterior_free(posterior);
  sumauma_pair_hmm model = sumauma_pair_hmm_default();
  model.transition[5] = .1;
  CHECK(sumauma_pair_hmm_posterior((sumauma_embedding){pairs,2,1},gap,gap,&model,&posterior) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK(!posterior);
  sumauma_alignment_posterior_free(NULL);
  return 0;
}
