/* SPDX-License-Identifier: MIT */
/* Consume the files written by test_store.py through the public interface. */
#include <sumauma/store.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(expr) do { if (!(expr)) { fprintf(stderr, "%d: %s\n", __LINE__, #expr); return 1; } } while (0)

int main(int argc, char **argv)
{
  CHECK(argc == 3);
  sumauma_store *s = NULL;
  sumauma_record *r = NULL;
  CHECK(sumauma_store_open(NULL, &s) == CRPX_ERROR_INVALID_ARGUMENT && !s);
  CHECK(sumauma_store_read(NULL, "zeta", &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  crpx_status status = sumauma_store_open(argv[2], &s);
  if (!strcmp(argv[1], "index")) {
    CHECK(status == CRPX_ERROR_PARSE && !s);
    return 0;
  }
  CHECK(status == CRPX_OK && s);
  CHECK(sumauma_store_count(s) == 3 && sumauma_store_dimensions(s) == 3);
  CHECK(!strcmp(sumauma_store_name(s, 0), "zeta") && !strcmp(sumauma_store_name(s, 1), "beta"));
  CHECK(!sumauma_store_name(s, 3));
  CHECK(strstr(sumauma_store_metadata(s), "\"model\":\"toy\""));
  CHECK(sumauma_store_read(s, "missing", &r) == CRPX_ERROR_NOT_FOUND && !r);
  CHECK(sumauma_store_read(s, "long", &r) == CRPX_OK);
  CHECK(r->sequence.embedding.rows == 701 && r->sequence.embedding.values[2102] == -1.25);
  sumauma_record_free(r);
  CHECK(sumauma_store_read(s, "beta", &r) == CRPX_OK);
  CHECK(!r->three_di && r->sequence.embedding.values[2] == 1.5);
  sumauma_record_free(r);
  status = sumauma_store_read(s, "zeta", &r);
  sumauma_store_close(s);
  if (!strcmp(argv[1], "record")) {
    CHECK(status == CRPX_ERROR_PARSE && !r);
    return 0;
  }
  CHECK(status == CRPX_OK && r);
  CHECK(!strcmp(r->sequence.residues, "Mc") && !strcmp(r->three_di, "ad"));
  CHECK(!r->sequence.three_di && r->sequence.embedding.rows == 2 && r->sequence.embedding.columns == 3);
  CHECK(r->sequence.embedding.values[0] == -2.5 && r->sequence.embedding.values[4] == 3);
  sumauma_alignment *a = NULL;
  CHECK(sumauma_align(&r->sequence, &r->sequence, NULL, &a) == CRPX_OK);
  CHECK(fabs(a->score - 2.0) < 1e-12);
  sumauma_alignment_free(a);
  sumauma_record_free(r);
  sumauma_record_free(NULL);
  sumauma_store_close(NULL);
  return 0;
}
