/* SPDX-License-Identifier: MIT */
#include <sumauma/inference.h>
#include <curupixa/gaussian.h>
#include <curupixa/random_stream.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Destroy both reusable operators and their shape metadata. */
void sumauma_gaussian_inverse_free(sumauma_gaussian_inverse *inverse)
{
  if (!inverse) return;
  free(inverse->gain);
  free(inverse->covariance);
  free(inverse);
}

/* Work in coefficient space. A learned basis may have thousands of measured
   wavelengths and only a few coefficients to factor and solve. */
crpx_status sumauma_gaussian_inverse_new(sumauma_embedding operator, double noise_variance,
                                         double prior_variance, sumauma_gaussian_inverse **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!operator.values || !operator.rows || !operator.columns || !isfinite(noise_variance) ||
      noise_variance <= 0 || !isfinite(prior_variance) || prior_variance <= 0)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = operator.rows, d = operator.columns;
  if (d > SIZE_MAX / sizeof(double) / d || n > SIZE_MAX / sizeof(double) / d)
    return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  sumauma_gaussian_inverse *inverse = calloc(1, sizeof *inverse);
  double *precision = calloc(d * d, sizeof *precision), *rhs = malloc(d * sizeof *rhs);
  crpx_covariance *factor = NULL;
  crpx_status status = CRPX_OK;
  if (!inverse || !precision || !rhs) { status = CRPX_ERROR_ALLOCATION; goto done; }
  inverse->observations = n;
  inverse->coefficients = d;
  inverse->gain = malloc(n * d * sizeof(double));
  inverse->covariance = malloc(d * d * sizeof(double));
  if (!inverse->gain || !inverse->covariance) { status = CRPX_ERROR_ALLOCATION; goto done; }
  /* Store (A / noise_sd)' temporarily in the gain buffer. Scaling before
     the products avoids losing weak signals by underflowing A' A when
     both sensor response and noise use small physical units. */
  double noise_sd = sqrt(noise_variance);
  for (size_t j = 0; j < d; ++j)
    for (size_t i = 0; i < n; ++i) {
      double value = operator.values[i * d + j];
      if (!isfinite(value)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      inverse->gain[j * n + i] = value / noise_sd;
    }
  /* Assemble A' A / noise_variance + I / prior_variance symmetrically. */
  for (size_t j = 0; j < d; ++j) {
    for (size_t k = 0; k <= j; ++k) {
      double value = j == k ? 1 / prior_variance : 0;
      for (size_t i = 0; i < n; ++i)
        value += inverse->gain[j * n + i] * inverse->gain[k * n + i];
      if (!isfinite(value)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      precision[j * d + k] = precision[k * d + j] = value;
    }
  }
  status = crpx_covariance_new(precision, d, &factor);
  if (status) goto done;
  /* Retain cross-coefficient uncertainty for joint reconstruction and draws. */
  for (size_t k = 0; k < d; ++k) {
    memset(rhs, 0, d * sizeof *rhs);
    rhs[k] = 1;
    status = crpx_covariance_solve(factor, rhs, precision, d);
    if (status) goto done;
    for (size_t j = 0; j < d; ++j) inverse->covariance[j * d + k] = precision[j];
  }
  /* Solve a gain column at a time, using each temporary column before
     overwriting it. Divide by noise_sd again to accept unscaled inputs. */
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < d; ++j) rhs[j] = inverse->gain[j * n + i];
    status = crpx_covariance_solve(factor, rhs, precision, d);
    if (status) goto done;
    for (size_t j = 0; j < d; ++j) {
      double value = precision[j] / noise_sd;
      if (!isfinite(value)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      inverse->gain[j * n + i] = value;
    }
  }
done:
  free(precision);
  free(rhs);
  crpx_covariance_free(factor);
  if (status) sumauma_gaussian_inverse_free(inverse);
  else *out = inverse;
  return CRPX_REPORT_STATUS(status);
}

/* Apply the prepared gain without refitting or factorising for each pixel. */
crpx_status sumauma_gaussian_inverse_predict(const sumauma_gaussian_inverse *inverse,
                                              const double *observations, double *means)
{
  if (!inverse || !inverse->observations || !inverse->coefficients || !inverse->gain || !observations || !means)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < inverse->observations; ++i)
    if (!isfinite(observations[i])) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t j = 0; j < inverse->coefficients; ++j) {
    double value = 0;
    for (size_t i = 0; i < inverse->observations; ++i)
      value += inverse->gain[j * inverse->observations + i] * observations[i];
    if (!isfinite(value)) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
    means[j] = value;
  }
  return CRPX_OK;
}

/* Transform independent standard normal draws by the posterior Cholesky. */
crpx_status sumauma_gaussian_inverse_sample(const sumauma_gaussian_inverse *inverse, const double *means,
                                             size_t draws, uint64_t seed, double *samples)
{
  if (!inverse || !inverse->coefficients || !inverse->covariance || !means || !draws || !samples)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  size_t d = inverse->coefficients;
  if (draws > SIZE_MAX / sizeof(double) / d) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  crpx_covariance *factor = NULL;
  crpx_status status = crpx_covariance_new(inverse->covariance, d, &factor);
  if (status) return status;
  double *normal = malloc(d * sizeof *normal);
  if (!normal) { crpx_covariance_free(factor); return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION); }
  for (size_t draw = 0; draw < draws; ++draw) {
    for (size_t k = 0; k < d; ++k) normal[k] = crpx_splitmix_normal(&seed);
    for (size_t j = 0; j < d; ++j) {
      double value = means[j];
      for (size_t k = 0; k <= j; ++k) value += factor->lower[j * d + k] * normal[k];
      if (!isfinite(value)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      samples[draw * d + j] = value;
    }
  }
done:
  free(normal);
  crpx_covariance_free(factor);
  return CRPX_REPORT_STATUS(status);
}

/* Explicit termination makes the likelihood a probability of the strings,
   rather than an arbitrary score converted to confidence by softmax. */
sumauma_pair_hmm sumauma_pair_hmm_default(void)
{
  return (sumauma_pair_hmm){{0.9,0.05,0.05}, {0.88,0.05,0.05, 0.28,0.70,0, 0.28,0,0.70}, {0.02,0.02,0.02}};
}

void sumauma_alignment_posterior_free(sumauma_alignment_posterior *posterior)
{
  if (!posterior) return;
  free(posterior->matches);
  free(posterior);
}

/* Impossible paths remain -INFINITY without underflowing remote histories. */
static double log_add(double first, double second)
{
  if (first == -INFINITY) return second;
  if (second == -INFINITY) return first;
  double greater = fmax(first, second);
  return greater + log1p(exp(fmin(first, second) - greater));
}

/* Forward and backward probabilities retain the gap state because extending
   an existing gap and opening a new gap have different probabilities. */
crpx_status sumauma_pair_hmm_posterior(sumauma_embedding pairs, const double *first, const double *second,
                                       const sumauma_pair_hmm *model, sumauma_alignment_posterior **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!pairs.values || !pairs.rows || !pairs.columns || !first || !second)
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  size_t m = pairs.rows, n = pairs.columns;
  if (m == SIZE_MAX || n == SIZE_MAX || m + 1 > SIZE_MAX / 6 / sizeof(double) / (n + 1))
    return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  sumauma_pair_hmm defaults = sumauma_pair_hmm_default();
  if (!model) model = &defaults;
  double log_start[3], log_end[3], log_transition[9], start_total = 0;
  for (size_t state = 0; state < 3; ++state) {
    double total = model->end[state];
    double initial = model->start[state];
    if (!isfinite(total) || total <= 0 || total > 1 || !isfinite(initial) || initial < 0 || initial > 1)
      return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
    start_total += initial;
    /* Explicit zeros are legal path exclusions. Avoid raising a floating
       point divide-by-zero exception on every forbidden gap switch. */
    log_start[state] = initial ? log(initial) : -INFINITY;
    log_end[state] = log(total);
    for (size_t next = 0; next < 3; ++next) {
      double probability = model->transition[state * 3 + next];
      if (!isfinite(probability) || probability < 0 || probability > 1 ||
          ((state + next == 3) && probability != 0)) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
      total += probability;
      log_transition[state * 3 + next] = probability ? log(probability) : -INFINITY;
    }
    if (fabs(total - 1) > 1e-12) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  }
  if (fabs(start_total - 1) > 1e-12) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < m * n; ++i)
    if (!(pairs.values[i] <= 0)) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < m; ++i)
    if (!(first[i] <= 0)) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t j = 0; j < n; ++j)
    if (!(second[j] <= 0)) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  size_t cells = (m + 1) * (n + 1), stride = n + 1;
  double *forward = malloc(6 * cells * sizeof *forward);
  sumauma_alignment_posterior *result = calloc(1, sizeof *result);
  crpx_status status = CRPX_OK;
  if (!forward || !result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  double *backward = forward + 3 * cells;
  for (size_t k = 0; k < 6 * cells; ++k) forward[k] = -INFINITY;
  /* An arrival consumes both symbols (M), first only (D), or second only (I).
     The origin is a start event rather than an emitting match state. */
  for (size_t i = 0; i <= m; ++i)
    for (size_t j = 0; j <= n; ++j)
      for (size_t state = 0; state < 3; ++state) {
        size_t consume_first = state != 2, consume_second = state != 1;
        if (i < consume_first || j < consume_second) continue;
        size_t previous_i = i - consume_first, previous_j = j - consume_second;
        double emission = state == 0 ? pairs.values[(i-1)*n+j-1] : state == 1 ? first[i-1] : second[j-1];
        double weight = -INFINITY;
        if (!previous_i && !previous_j) weight = log_start[state];
        for (size_t previous = 0; previous < 3; ++previous)
          weight = log_add(weight, forward[3*(previous_i*stride+previous_j)+previous] +
                                   log_transition[3*previous+state]);
        forward[3*(i*stride+j)+state] = weight + emission;
      }
  /* Include the terminal event in every suffix and visit successors first. */
  for (size_t i = m + 1; i-- > 0;)
    for (size_t j = n + 1; j-- > 0;)
      for (size_t state = 0; state < 3; ++state) {
        double weight = i == m && j == n ? log_end[state] : -INFINITY;
        for (size_t next = 0; next < 3; ++next) {
          size_t next_i = i + (next != 2), next_j = j + (next != 1);
          if (next_i > m || next_j > n) continue;
          double emission = next == 0 ? pairs.values[i*n+j] : next == 1 ? first[i] : second[j];
          weight = log_add(weight, log_transition[3*state+next] + emission +
                                   backward[3*(next_i*stride+next_j)+next]);
        }
        backward[3*(i*stride+j)+state] = weight;
      }
  result->log_likelihood = -INFINITY;
  for (size_t state = 0; state < 3; ++state)
    result->log_likelihood = log_add(result->log_likelihood, forward[3*(m*stride+n)+state] + log_end[state]);
  if (!isfinite(result->log_likelihood)) { status = CRPX_ERROR_NUMERIC; goto done; }
  result->rows = m;
  result->columns = n;
  result->matches = malloc(m * n * sizeof(double));
  if (!result->matches) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j < n; ++j) {
      size_t index = 3*((i+1)*stride+j+1);
      double probability = exp(forward[index] + backward[index] - result->log_likelihood);
      result->matches[i*n+j] = fmin(1, probability);
    }
done:
  free(forward);
  if (status) sumauma_alignment_posterior_free(result);
  else *out = result;
  return CRPX_REPORT_STATUS(status);
}
