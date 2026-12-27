/* SPDX-License-Identifier: MIT */
#include <sumauma/store.h>

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define seek_file _fseeki64
#define tell_file _ftelli64
#else
#define seek_file fseek
#define tell_file ftell
#endif

_Static_assert(sizeof(float) == 4 && FLT_RADIX == 2 && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128,
               "SMA requires IEEE binary32 floats");

typedef struct {
  const char *name;
  uint64_t offset;
  uint32_t rows, checksum;
  int states;
} entry;

struct sumauma_store {
  FILE *file;
  size_t width, count;
  char *metadata;
  unsigned char *index;
  const char **names; /* Write order. Search entries are sorted separately. */
  entry *entries;
  uint32_t crc_table[256];
};

static uint32_t u32(const unsigned char *p)
{
  return p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

/* Reflected CRC-32/ISO-HDLC, incremental across header, metadata and index. */
static uint32_t crc(const sumauma_store *s, uint32_t previous, const unsigned char *p, size_t bytes)
{
  uint32_t c = ~previous;
  for (size_t i = 0; i < bytes; ++i) c = s->crc_table[(c ^ p[i]) & 255] ^ (c >> 8);
  return ~c;
}

void sumauma_store_close(sumauma_store *s)
{
  if (!s) return;
  if (s->file) fclose(s->file);
  free(s->metadata);
  free(s->index);
  free(s->names);
  free(s->entries);
  free(s);
}

size_t sumauma_store_count(const sumauma_store *s) { return s ? s->count : 0; }
size_t sumauma_store_dimensions(const sumauma_store *s) { return s ? s->width : 0; }
const char *sumauma_store_metadata(const sumauma_store *s) { return s ? s->metadata : NULL; }

const char *sumauma_store_name(const sumauma_store *s, size_t i)
{
  return s && i < s->count ? s->names[i] : NULL;
}

static int by_name(const void *a, const void *b)
{
  return strcmp(((const entry *)a)->name, ((const entry *)b)->name);
}

static crpx_status read_bytes(FILE *file, void *out, size_t bytes)
{
  if (fread(out, 1, bytes, file) == bytes) return CRPX_OK;
  return ferror(file) ? CRPX_ERROR_IO : CRPX_ERROR_PARSE;
}

static crpx_status read_index(sumauma_store *s)
{
  unsigned char h[32];
  crpx_status status = read_bytes(s->file, h, sizeof h);
  if (status) return status;
  if (memcmp(h, "SMA\001\r\n\032\n", 8)) return CRPX_ERROR_PARSE;
  s->width = u32(h + 8);
  s->count = u32(h + 12);
  size_t meta = u32(h + 16);
  uint64_t offset = u32(h + 20) | (uint64_t)u32(h + 24) << 32;
  uint64_t start = (uint64_t)meta + sizeof h;
  if (!s->width || !s->count || meta < 2 || start >= offset) return CRPX_ERROR_PARSE;
  if (seek_file(s->file, 0, SEEK_END)) return CRPX_ERROR_IO;
  int64_t length = tell_file(s->file);
  if (length < 0) return CRPX_ERROR_IO;
  if (offset >= (uint64_t)length) return CRPX_ERROR_PARSE;
  uint64_t tail = (uint64_t)length - offset;
  if (tail / 14 < s->count || tail > (uint64_t)s->count * (65535 + 13)) return CRPX_ERROR_PARSE;
  if (tail > SIZE_MAX || meta == SIZE_MAX || s->count > SIZE_MAX / sizeof(entry)) return CRPX_ERROR_OVERFLOW;
  size_t bytes = (size_t)tail;
  s->index = malloc(bytes);
  s->metadata = malloc(meta + 1);
  s->entries = malloc(s->count * sizeof(entry));
  s->names = malloc(s->count * sizeof *s->names);
  if (!s->index || !s->metadata || !s->entries || !s->names) return CRPX_ERROR_ALLOCATION;
  if (seek_file(s->file, sizeof h, SEEK_SET)) return CRPX_ERROR_IO;
  if ((status = read_bytes(s->file, s->metadata, meta))) return status;
  if (seek_file(s->file, (int64_t)offset, SEEK_SET)) return CRPX_ERROR_IO;
  if ((status = read_bytes(s->file, s->index, bytes))) return status;
  uint32_t check = crc(s, crc(s, 0, h, 28), (unsigned char *)s->metadata, meta);
  if (crc(s, check, s->index, bytes) != u32(h + 28)) return CRPX_ERROR_PARSE;
  s->metadata[meta] = 0;
  if (s->metadata[0] != '{' || s->metadata[meta - 1] != '}') return CRPX_ERROR_PARSE;
  for (size_t i = 0; i < meta; ++i)
    if (s->metadata[i] < 32 || s->metadata[i] > 126) return CRPX_ERROR_PARSE;

  /* Derive payload addresses from the lengths. This prevents aliasing,
     gaps and references outside the data section without trusting offsets. */
  unsigned char *p = s->index;
  for (size_t i = 0; i < s->count; ++i) {
    if (bytes < 14) return CRPX_ERROR_PARSE;
    size_t n = u32(p) & 65535;
    int states = (int)(u32(p) >> 16);
    uint32_t rows = u32(p + 4);
    if (!n || n + 13 > bytes || p[12 + n] || states > 1 || !rows) return CRPX_ERROR_PARSE;
    for (size_t j = 0; j < n; ++j)
      if (p[12 + j] < 33 || p[12 + j] > 126) return CRPX_ERROR_PARSE;
    uint64_t stride = 4 * (uint64_t)s->width + 1 + (unsigned)states;
    if (rows > (offset - start) / stride) return CRPX_ERROR_PARSE;
    s->names[i] = (char *)p + 12;
    s->entries[i] = (entry){s->names[i], start, rows, u32(p + 8), states};
    start += rows * stride;
    p += n + 13;
    bytes -= n + 13;
  }
  if (bytes || start != offset) return CRPX_ERROR_PARSE;
  qsort(s->entries, s->count, sizeof(entry), by_name);
  for (size_t i = 1; i < s->count; ++i)
    if (!by_name(&s->entries[i - 1], &s->entries[i])) return CRPX_ERROR_PARSE;
  return CRPX_OK;
}

crpx_status sumauma_store_open(const char *path, sumauma_store **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!path) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_store *s = calloc(1, sizeof *s);
  if (!s) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  for (unsigned i = 0; i < 256; ++i) {
    uint32_t c = i;
    for (int k = 0; k < 8; ++k) c = (c >> 1) ^ ((c & 1) ? 0xedb88320u : 0);
    s->crc_table[i] = c;
  }
  s->file = fopen(path, "rb");
  crpx_status status = s->file ? read_index(s) : CRPX_ERROR_IO;
  if (status) {
    sumauma_store_close(s);
    return CRPX_REPORT_STATUS(status);
  }
  *out = s;
  return CRPX_OK;
}

void sumauma_record_free(sumauma_record *r)
{
  if (!r) return;
  free((void *)r->sequence.residues);
  free((void *)r->sequence.embedding.values);
  free((void *)r->three_di);
  free(r);
}

static crpx_status read_track(sumauma_store *s, size_t n, const char **out, uint32_t *check)
{
  char *p = malloc(n + 1);
  if (!p) return CRPX_ERROR_ALLOCATION;
  *out = p;
  crpx_status status = read_bytes(s->file, p, n);
  if (status) return status;
  *check = crc(s, *check, (unsigned char *)p, n);
  p[n] = 0;
  for (size_t i = 0; i < n; ++i)
    if (!(p[i] >= 'A' && p[i] <= 'Z') && !(p[i] >= 'a' && p[i] <= 'z')) return CRPX_ERROR_PARSE;
  return CRPX_OK;
}

static crpx_status read_record(sumauma_store *s, const entry *e, sumauma_record *r)
{
  size_t n = e->rows, d = s->width;
  if (n > SIZE_MAX / sizeof(double) / d) return CRPX_ERROR_OVERFLOW;
  if (seek_file(s->file, (int64_t)e->offset, SEEK_SET)) return CRPX_ERROR_IO;
  uint32_t check = 0;
  crpx_status status = read_track(s, n, &r->sequence.residues, &check);
  if (!status && e->states) status = read_track(s, n, &r->three_di, &check);
  if (status) return status;
  double *values = malloc(n * d * sizeof(double));
  if (!values) return CRPX_ERROR_ALLOCATION;
  r->sequence.embedding = (sumauma_embedding){values, n, d};

  /* Expand in blocks without allocating a second full matrix. */
  unsigned char buffer[8192];
  for (size_t i = 0; i < n * d;) {
    size_t count = n * d - i;
    if (count > sizeof buffer / 4) count = sizeof buffer / 4;
    if ((status = read_bytes(s->file, buffer, count * 4))) return status;
    check = crc(s, check, buffer, count * 4);
    for (size_t j = 0; j < count; ++j) {
      uint32_t bits = u32(buffer + 4 * j);
      float value;
      memcpy(&value, &bits, sizeof value);
      if (!isfinite(value)) return CRPX_ERROR_PARSE;
      values[i++] = value;
    }
  }
  if (check != e->checksum) return CRPX_ERROR_PARSE;
  for (size_t i = 0; i < n; ++i) {
    size_t k = 0;
    while (k < d && !values[i * d + k]) ++k;
    if (k == d) return CRPX_ERROR_PARSE;
  }
  return CRPX_OK;
}

crpx_status sumauma_store_read(sumauma_store *s, const char *name, sumauma_record **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!s || !name) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  entry key = {.name = name};
  const entry *e = bsearch(&key, s->entries, s->count, sizeof(entry), by_name);
  if (!e) return CRPX_REPORT_STATUS(CRPX_ERROR_NOT_FOUND);
  sumauma_record *r = calloc(1, sizeof *r);
  if (!r) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  crpx_status status = read_record(s, e, r);
  if (status) {
    sumauma_record_free(r);
    return CRPX_REPORT_STATUS(status);
  }
  *out = r;
  return CRPX_OK;
}
