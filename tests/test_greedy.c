/* SPDX-License-Identifier: MIT */
#include <sumauma/greedy.h>

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define CHECK(expr) do { if (!(expr)) { fprintf(stderr, "%d: %s\n", __LINE__, #expr); return 1; } } while (0)
#define LETTERS(s) {.residues = s}

static int check_refresh(void)
{
  /* With gaps excluded by cost, count identities directly. After 0 and 1
     merge, 2's best original partner (0, three identities) has disappeared.
     Their parent has only 1.5 expected identities to 2, so 2 and 3 win. */
  sumauma_sequence family[] = {LETTERS("AAAAAAA"), LETTERS("AAAACCC"), LETTERS("CCCCAAA"), LETTERS("CCGGGGG")};
  sumauma_options o = sumauma_options_default();
  o.scoring.gap_open = o.scoring.gap_extend = 100;
  sumauma_greedy_result *r;
  CHECK(sumauma_greedy(family, 4, &o, &r) == CRPX_OK);
  CHECK(r->count == 4 && r->length == 7);
  const sumauma_merge *m = r->merges;
  CHECK(m[0].left == 0 && m[0].right == 1 && m[0].score == 4.0 / 7);
  CHECK(m[1].left == 2 && m[1].right == 3 && m[1].score == 2.0 / 7);
  CHECK(m[2].left == 4 && m[2].right == 5 && fabs(m[2].score - 0.75 / 7) < 1e-14);
  for (size_t i = 0; i < 4; ++i) CHECK(!strcmp(family[i].residues, r->rows[i]));
  sumauma_greedy_free(r);
  return 0;
}

static int check_indels(void)
{
  sumauma_sequence family[] = {LETTERS("AC"), LETTERS("aTC"), LETTERS("ATCG")};
  sumauma_options o = sumauma_options_default();
  o.scoring.gap_open = o.scoring.gap_extend = 0.25;
  sumauma_greedy_result *r;
  CHECK(sumauma_greedy(family, 3, &o, &r) == CRPX_OK);
  CHECK(r->length == 4 && !strcmp(r->rows[0], "A-C-") && !strcmp(r->rows[1], "aTC-"));
  CHECK(!strcmp(r->rows[2], "ATCG"));
  CHECK(r->merges[0].score == 2.75 / 4 && !strcmp(r->merges[0].operations, "MMMI"));
  CHECK(r->merges[1].score == 1.5 / 4 && !strcmp(r->merges[1].operations, "MIMI"));
  sumauma_greedy_free(r);

  /* The raw dot product must preserve the half-occupied D's weight. */
  sumauma_sequence partial[] = {LETTERS("ABCD"), LETTERS("ABC"), LETTERS("XXXD")};
  CHECK(sumauma_greedy(partial, 3, &o, &r) == CRPX_OK);
  CHECK(!strcmp(r->rows[1], "ABC-") && !strcmp(r->merges[0].operations, "MMMD"));
  CHECK(fabs(r->merges[1].score - 0.5 / 4) < 1e-14);
  sumauma_greedy_free(r);

  /* The gap introduced at the root must reach both leaves of node 3. */
  sumauma_sequence nested[] = {LETTERS("AB"), LETTERS("AB"), LETTERS("ACDB")};
  CHECK(sumauma_greedy_with_profiles(nested, 3, &o, &r) == CRPX_OK);
  CHECK(r->profiles[0].rows == 2 && r->profiles[1].rows == 4 && r->profiles[1].columns == 26);
  CHECK(r->profiles[1].values[26 + ('C' - 'A')] == 1.0 / 3);
  CHECK(!strcmp(r->merges[1].operations, "MDDM") && !strcmp(r->rows[2], "ACDB"));
  CHECK(!strcmp(r->rows[0], "A--B") && !strcmp(r->rows[1], "A--B"));
  sumauma_greedy_free(r);
  return 0;
}

static int check_vectors(void)
{
  /* The last column cancels exactly in the first parent. Its dot product
     with the last leaf is then zero, irrespective of that leaf's label. */
  double x[] = {DBL_MAX, 1, DBL_MIN}, y[] = {1, 1, -1}, z[] = {-1, -1, -1};
  sumauma_sequence family[] = {{.residues = "AAA", .embedding = {x, 3, 1}},
                               {.residues = "BBB", .embedding = {y, 3, 1}},
                               {.residues = "AAA", .embedding = {z, 3, 1}}};
  sumauma_options o = sumauma_options_default();
  o.cosine_offset = 0.25;
  sumauma_greedy_result *r;
  CHECK(sumauma_greedy(family, 3, &o, &r) == CRPX_OK);
  CHECK(r->merges[0].left == 0 && r->merges[0].right == 1 && r->merges[0].score == 0.25 / 3);
  CHECK(r->merges[1].score == -2.75 / 3 && !strcmp(r->rows[1], "BBB"));
  sumauma_greedy_free(r);

  z[1] = NAN;
  CHECK(sumauma_greedy(family, 3, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  z[1] = 0;
  CHECK(sumauma_greedy(family, 3, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  family[2].embedding = (sumauma_embedding){0};
  CHECK(sumauma_greedy(family, 3, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  family[0].embedding.columns = SIZE_MAX;
  CHECK(sumauma_greedy(family, 3, NULL, &r) == CRPX_ERROR_OVERFLOW && !r);
  return 0;
}

/* Hand-compute state frequencies, occupancy and variance. The original
   residues label the output even though the structural states determine it. */
static int check_profiles(void)
{
  const sumauma_sequence inputs[] = {{.residues = "aa", .three_di = "AC"},
                                     {.residues = "bbb", .three_di = "ATC"},
                                     {.residues = "CCC", .three_di = "GTC"}};
  sumauma_profile_options o;
  sumauma_profile_options_init(&o);
  sumauma_guide_pair guide[] = {{0, 1}, {3, 2}};
  o.guide = guide;
  o.guide_count = 2;
  o.alignment.scoring.gap_open = o.alignment.scoring.gap_extend = 0.25;
  sumauma_greedy_result *r = NULL;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_OK);
  CHECK(!strcmp(r->rows[0], "a-a") && !strcmp(r->rows[1], "bbb"));
  const sumauma_profile *root = r->profiles + 1;
  CHECK(root->rows == 3 && root->columns == 26 && root->values[0] == 2.0 / 3);
  CHECK(root->occupancy[0] == 1 && root->occupancy[1] == 2.0 / 3);
  CHECK(fabs(root->variance[0] - 4.0 / 9) < 1e-14 && root->variance[1] == 0);
  CHECK(r->objective_before == 4.5 && r->objective_before == r->objective_after);
  CHECK(!r->proposed && !r->accepted);
  sumauma_greedy_free(r);

  o.keep_profiles = 0;
  o.uncertainty = 2;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_OK);
  CHECK(!r->profiles && fabs(r->merges[1].score - (1 + 0.5 / sqrt(2)) / 3) < 1e-14);
  sumauma_greedy_free(r);
  guide[1].left = 1;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  guide[1].left = 4;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  guide[1].left = 2;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  o.guide_count = 1;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  o.guide = NULL;
  o.guide_count = 0;
  o.uncertainty = NAN;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  o.uncertainty = 0;
  o.average_linkage = 1;
  o.refinement_rounds = 2;
  CHECK(sumauma_align_profiles(inputs, 3, &o, &r) == CRPX_OK);
  CHECK(r->objective_before <= r->objective_after && r->proposed >= 2);
  sumauma_greedy_free(r);
  return 0;
}

/* Three matched non-collinear points suffice. Position 1 in the right child
   has no match and should keep its transformed height above the plane. */
static int check_coordinates(void)
{
  double a[] = {0,0,0, 1,0,0, 0,2,0};
  double b[] = {5,3,2, 5,3,3, 5,4,2, 3,3,2};
  sumauma_embedding xyz[] = {{a, 3, 3}, {b, 4, 3}};
  sumauma_merge merge = {0, 1, 0, "MIMM"};
  sumauma_coordinate_result *r = NULL;
  CHECK(sumauma_superpose_profiles(&merge, xyz, 2, &r) == CRPX_OK);
  CHECK(r->count == 1 && r->profiles[0].rows == 4 && r->profiles[0].columns == 3);
  CHECK(r->profiles[0].occupancy[1] == 0.5 && fabs(r->profiles[0].values[5] - 1) < 1e-12);
  for (size_t i = 0; i < 4; ++i) CHECK(r->profiles[0].variance[i] < 1e-20);
  sumauma_coordinates_free(r);

  merge.operations = "MIM";
  CHECK(sumauma_superpose_profiles(&merge, xyz, 2, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  merge.operations = "MIMMD";
  CHECK(sumauma_superpose_profiles(&merge, xyz, 2, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  merge.operations = "MIMX";
  CHECK(sumauma_superpose_profiles(&merge, xyz, 2, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  merge.operations = "MIMM";
  a[7] = 0;
  CHECK(sumauma_superpose_profiles(&merge, xyz, 2, &r) == CRPX_ERROR_RANK && !r);
  a[7] = NAN;
  CHECK(sumauma_superpose_profiles(&merge, xyz, 2, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  sumauma_coordinates_free(NULL);
  return 0;
}

int main(void)
{
  CHECK(!check_refresh());
  CHECK(!check_indels());
  CHECK(!check_vectors());
  CHECK(!check_profiles());
  CHECK(!check_coordinates());
  sumauma_sequence same[9];
  for (size_t i = 0; i < 9; ++i) same[i] = (sumauma_sequence)LETTERS("a");
  sumauma_greedy_result *r;
  CHECK(sumauma_greedy(same, 9, NULL, &r) == CRPX_OK);
  for (size_t i = 0; i < 8; ++i) {
    CHECK(r->merges[i].left == 2 * i && r->merges[i].right == 2 * i + 1);
    CHECK(r->merges[i].score == 1);
  }
  sumauma_greedy_free(r);
  CHECK(sumauma_greedy(NULL, 2, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  CHECK(sumauma_greedy(same, 1, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  CHECK(sumauma_greedy(same, SIZE_MAX, NULL, &r) == CRPX_ERROR_OVERFLOW && !r);
  CHECK(sumauma_greedy(same, 2, NULL, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_options o = sumauma_options_default();
  o.mode = SUMAUMA_LOCAL;
  CHECK(sumauma_greedy(same, 2, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  o.mode = SUMAUMA_GLOBAL;
  o.matrix.size = 1;
  CHECK(sumauma_greedy(same, 2, &o, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  same[1].three_di = "A";
  CHECK(sumauma_greedy(same, 2, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  same[1] = (sumauma_sequence)LETTERS("A-");
  CHECK(sumauma_greedy(same, 2, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  sumauma_greedy_free(NULL);
  return 0;
}
