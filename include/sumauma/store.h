/* SPDX-License-Identifier: MIT */
#ifndef SUMAUMA_STORE_H
#define SUMAUMA_STORE_H

#include <sumauma/alignment.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct sumauma_store sumauma_store;

/* Owned residue labels and embedding ready for sumauma_align(). The optional
   3Di track is separate because the two scoring modes are mutually exclusive.
   All fields remain valid after closing the store, until sumauma_record_free(). */
typedef struct {
  sumauma_sequence sequence;
  const char *three_di;
} sumauma_record;

/* One handle per reader. Open validates the index, sizes and header checksum.
   On failure *out is NULL. The file must remain unchanged while open. */
crpx_status sumauma_store_open(const char *path, sumauma_store **out);
void sumauma_store_close(sumauma_store *store);

/* Names in original write order and the opaque JSON metadata are borrowed
   until close. Return NULL or 0 for NULL handles or out-of-range indices. */
size_t sumauma_store_count(const sumauma_store *store);
size_t sumauma_store_dimensions(const sumauma_store *store);
const char *sumauma_store_name(const sumauma_store *store, size_t index);
const char *sumauma_store_metadata(const sumauma_store *store);

/* Verify one record, converting its little-endian float32 matrix to doubles.
   *out is NULL on error. Missing names return CRPX_ERROR_NOT_FOUND and
   malformed data or bad checksums return CRPX_ERROR_PARSE. */
crpx_status sumauma_store_read(sumauma_store *store, const char *name, sumauma_record **out);
void sumauma_record_free(sumauma_record *record);

#ifdef __cplusplus
}
#endif
#endif
