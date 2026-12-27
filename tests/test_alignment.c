/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>
#include <sumauma/features.h>

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define CHECK(expr) do { if (!(expr)) { fprintf(stderr, "%d: %s\n", __LINE__, #expr); return 1; } } while (0)

static int check_workspace(void)
{
  sumauma_workspace *w = NULL;
  CHECK(sumauma_workspace_new(&w) == CRPX_OK);
  sumauma_options o = sumauma_options_default();
  sumauma_sequence a = {.residues = "AC"};
  sumauma_sequence targets[] = {{.residues = "AACAA"}, {.residues = "CA"}, {.residues = "C"}};
  double values[] = {1, -2, -6, 3}, scores[3];
  o.matrix = (sumauma_matrix){"CA", values, 2};
  o.mode = SUMAUMA_SEMIGLOBAL;
  CHECK(sumauma_score_many(w, &a, NULL, 0, &o, NULL) == CRPX_OK);
  CHECK(sumauma_score_many(w, &a, targets, 3, &o, scores) == CRPX_OK && scores[0] == 4);
  for (size_t i = 0; i < 3; ++i) {
    sumauma_alignment *r;
    CHECK(sumauma_align_with(w, &a, targets + i, &o, &r) == CRPX_OK);
    CHECK(r->score == scores[i] && r->first_start == 0 && r->first_end == 2);
    if (!i) CHECK(r->second_start == 1 && r->second_end == 3 && !strcmp(r->operations, "MM"));
    sumauma_alignment_free(r);
  }

  /* Reject bad shapes and unknown letters even after warming the workspace. */
  o.matrix.size = 1;
  CHECK(sumauma_score_many(w, &a, targets, 3, &o, scores) == CRPX_ERROR_INVALID_ARGUMENT);
  o.matrix = (sumauma_matrix){"AA", values, 2};
  CHECK(sumauma_score_many(w, &a, targets, 3, &o, scores) == CRPX_ERROR_INVALID_ARGUMENT);
  o.matrix = (sumauma_matrix){"AG", values, 2};
  CHECK(sumauma_score_many(w, &a, targets, 3, &o, scores) == CRPX_ERROR_INVALID_ARGUMENT);
  o = sumauma_options_default();
  o.mode = SUMAUMA_LOCAL;
  double x[] = {1, 0, 0, 2}, y[] = {0, -2, 2, 0, 0, 1};
  sumauma_sequence query = {.embedding = {x, 2, 2}}, subject = {.embedding = {y, 3, 2}};
  o.cosine_offset = 0.25;
  sumauma_alignment *r = NULL;
  CHECK(sumauma_align_with(w, &query, &subject, &o, &r) == CRPX_OK);
  CHECK(!r->first && !r->second && !strcmp(r->operations, "MM"));
  CHECK(r->score == 1.5 && r->second_start == 1 && r->second_end == 3);
  CHECK(sumauma_score_many(w, &query, &subject, 1, &o, scores) == CRPX_OK && scores[0] == r->score);
  CHECK(sumauma_score_many(w, &a, targets, 3, NULL, scores) == CRPX_OK);
  sumauma_workspace_free(w);
  CHECK(!strcmp(r->operations, "MM"));
  sumauma_alignment_free(r);
  return 0;
}

static int check_model(void)
{
  double values[400] = {0};
  CHECK(sumauma_protein_matrix("wag", 0, values) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status s = sumauma_protein_matrix("lg", 0.5, values);
  if (s == CRPX_ERROR_UNSUPPORTED) return 0;
  CHECK(s == CRPX_OK);
  CHECK(values[0] > 0);
  for (int i = 0; i < 20; ++i)
    for (int j = 0; j < 20; ++j)
      CHECK(fabs(values[20*i+j] - values[20*j+i]) < 1e-10);
  CHECK(sumauma_protein_matrix("lg", 1000, values) == CRPX_OK);
  for (int k = 0; k < 400; ++k) CHECK(fabs(values[k]) < 1e-9);
  return 0;
}

static int check_features(void)
{
  double x[] = {DBL_MAX, 0, 0, DBL_MIN}, y[] = {-1, 0, 1, 0, 0, 2};
  sumauma_sequence a = {.embedding = {x, 2, 2}}, b = {.embedding = {y, 3, 2}};
  sumauma_peak peaks[4];
  size_t count;
  CHECK(!sumauma_peaks(a.embedding, b.embedding, 0, 1, 1, peaks, 4, &count));
  CHECK(count == 4 && peaks[0].lag == 1 && peaks[0].overlap == 2 && fabs(peaks[0].cosine_sum - 2) < 1e-12);
  CHECK(sumauma_peaks(a.embedding, b.embedding, 0, 3, 1, peaks, 4, &count) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK(sumauma_peaks(a.embedding, b.embedding, DBL_MAX, 1, 1, peaks, 4, &count) == CRPX_ERROR_OVERFLOW);
  double centres[4], reduced[2];
  CHECK(!sumauma_sketch(a.embedding, 1, 42, reduced) && fabs(reduced[1]) == 1);
  CHECK(!sumauma_fit_codebook(a.embedding, 2, 10, centres));
  uint8_t codes[3];
  CHECK(!sumauma_quantise(b.embedding, (sumauma_embedding){centres, 2, 2}, codes));
  CHECK(codes[1] == 0 && codes[2] == 1);
  size_t offsets[3];
  CHECK(!sumauma_kmers(codes, 3, 1, offsets, 3, &count) && count == 2);
  CHECK(!sumauma_kmers(codes, 3, 4, offsets, 3, &count) && !count);

  /* Switch representations in the same workspace with a compressed trace
     followed by a full-width traceback that includes embedded zero bytes. */
  sumauma_workspace *w = NULL;
  sumauma_alignment *r = NULL;
  sumauma_options o = sumauma_options_default();
  CHECK(!sumauma_workspace_new(&w));
  CHECK(sumauma_align_band(w, &a, &b, &o, 1, 0, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  o.mode = SUMAUMA_LOCAL;
  CHECK(!sumauma_align_band(w, &a, &b, &o, 1, 0, &r));
  CHECK(r->score == 2 && r->second_start == 1 && !strcmp(r->operations, "MM"));
  sumauma_alignment_free(r);
  CHECK(sumauma_align_band(w, &a, &b, &o, PTRDIFF_MIN, 0, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  CHECK(sumauma_align_band(w, &a, &b, &o, 0, SIZE_MAX, &r) == CRPX_ERROR_OVERFLOW && !r);
  CHECK(!sumauma_align_codes(w, codes + 1, 2, codes, 3, &o, &r));
  CHECK(r->score == 4 && !r->first && r->second_start == 1 && !strcmp(r->operations, "MM"));
  sumauma_alignment_free(r);
  CHECK(sumauma_align_codes(w, codes, 1, codes, SIZE_MAX, &o, &r) == CRPX_ERROR_OVERFLOW && !r);
  sumauma_workspace_free(w);
  return 0;
}

int main(void)
{
  CHECK(!check_workspace());
  CHECK(!check_features());
  CHECK(!check_model());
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
