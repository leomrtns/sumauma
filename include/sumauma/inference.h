/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_INFERENCE_H
#define SUMAUMA_INFERENCE_H
#include <sumauma/alignment.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Gaussian inverse y=A*z+noise with independent N(0,prior_variance)
   coefficients. Owned gain[coefficients*observations] and full posterior
   covariance[coefficients*coefficients]. Share immutable preparations.
   Preparation uses Curupixa Cholesky solves in coefficient space. */
typedef struct {
  size_t observations, coefficients;
  double *gain, *covariance;
} sumauma_gaussian_inverse;
crpx_status sumauma_gaussian_inverse_new(sumauma_embedding observation_operator, double noise_variance,
                                         double prior_variance, sumauma_gaussian_inverse **out);
void sumauma_gaussian_inverse_free(sumauma_gaussian_inverse *inverse);
/* Predict coefficients from finite observations. Disjoint outputs.
   No allocation. On failure discard output. */
crpx_status sumauma_gaussian_inverse_predict(const sumauma_gaussian_inverse *inverse,
                                              const double *observations, double *means);
/* Seeded joint posterior samples, output[draws*coefficients]. */
crpx_status sumauma_gaussian_inverse_sample(const sumauma_gaussian_inverse *inverse, const double *means,
                                             size_t draws, uint64_t seed, double *samples);
/* Normalised pair-HMM, state order M,D,I. start sums to one. Each transition
   row plus end probability sums to one. Opposite gap switches are forbidden.
   Emissions are log probabilities of observed symbols, <=0 or -INFINITY.
   This sums indel paths conditional on observed strings, unlike transition
   probabilities between already homologous sites at a given branch length. */
typedef struct {
  double start[3], transition[9], end[3];
} sumauma_pair_hmm;
sumauma_pair_hmm sumauma_pair_hmm_default(void);
typedef struct {
  size_t rows, columns;
  double log_likelihood;
  double *matches; /* Posterior P(first i paired with second j), row-major. */
} sumauma_alignment_posterior;
crpx_status sumauma_pair_hmm_posterior(sumauma_embedding paired_log_emissions, const double *first_log_emissions,
                                       const double *second_log_emissions, const sumauma_pair_hmm *model,
                                       sumauma_alignment_posterior **out);
void sumauma_alignment_posterior_free(sumauma_alignment_posterior *posterior);
#ifdef __cplusplus
}
#endif
#endif
