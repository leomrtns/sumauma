# Residue representation stores

Save precomputed features once and retrieve individual proteins by identifier without loading the other matrices or starting a model runtime. A single `.sma` file holds the original ungapped sequences, one common embedding width, optional 3Di tracks and shared provenance. Each matrix row represents one residue in its original order. Remove special tokens and padding before writing.

## Python

After [installation](README.md), run the following example in a writable directory. The vectors are synthetic. Real experiments should record the exact model revision, layer, preprocessing, source data and origin of any 3Di states. Keep different feature spaces in separate files, even when their widths coincide.

```python
from sumauma import align
from sumauma.store import Store, write_store

metadata = {"model": "synthetic", "layer": 0, "source": "manual example"}
records = [
    ("long", "MKT", [[1, 0], [0, 1], [-1, 0]], "acd"),
    ("short", "MT", [[1, 0], [0, 1]], None),
]
write_store("pair.sma", records, metadata)
with Store("pair.sma") as store:
    assert store.metadata == metadata and store.dimensions == 2
    assert len(store) == 2 and list(store) == ["long", "short"]
    a, b = store["long"], store["short"]
    with open("pair.faa", "w") as output:
        store.write_fasta(output)

result = align(a.sequence, b.sequence, embeddings=(a.vectors, b.vectors), gap_open=0.5)
assert result.second == "MT-" and result.score == 1.5
```

`write_store(path, records, metadata)` consumes four-field tuples in order. Identifiers are unique printable ASCII words without whitespace. Sequences and optional states are ASCII letters, with case preserved. Use `None` for missing states. Matrices must have one nonempty, finite, nonzero row per residue after conversion to binary32. Conversion can lose precision. Supply a JSON dictionary with string keys and finite values. The writer replaces the destination atomically once all records have been written. It retains the index and the current record in memory.

`Store(path)` verifies the header and index on opening. Iteration yields names in write order. Missing names raise `KeyError`. Each lookup checks the selected record and returns `Record(sequence, vectors, three_di)`. Corrupt or inconsistent data raise `ValueError`. The vectors are read-only two-dimensional float32 memory views, backed directly by the file on little-endian systems. Closing the store prevents new reads. Existing views keep the mapping alive. Never truncate or modify an open store in place. Use `write_fasta(stream, three_di=True)` to export a complete set of states. This raises `ValueError` if any record lacks states.

## C

Link [the installed C library](README.md#linking-from-c) and include [sumauma/store.h](../include/sumauma/store.h). The Python writer produces the same file that C reads. With the file above, the following function returns the same embedding alignment score.

```c
#include <sumauma/store.h>

crpx_status example(double *score)
{
  sumauma_store *s = NULL;
  sumauma_record *a = NULL, *b = NULL;
  sumauma_alignment *result = NULL;
  sumauma_scoring p = sumauma_scoring_default();
  p.gap_open = 0.5;
  crpx_status status = sumauma_store_open("pair.sma", &s);
  if (!status) status = sumauma_store_read(s, "long", &a);
  if (!status) status = sumauma_store_read(s, "short", &b);
  sumauma_store_close(s);
  if (!status) status = sumauma_align(&a->sequence, &b->sequence, &p, &result);
  if (!status) *score = result->score;
  sumauma_alignment_free(result);
  sumauma_record_free(a);
  sumauma_record_free(b);
  return status;
}
```

Each reader needs its own handle to a seekable file. Use `sumauma_store_count`, `sumauma_store_dimensions` and `sumauma_store_name` to inspect record count, width and zero-based names in write order. Names and the opaque JSON string from `sumauma_store_metadata` are borrowed until close. The reader checks the metadata checksum and envelope. Parse the JSON separately for field-level validation. Each returned record owns its sequence, double-precision matrix and optional `three_di` string. To score states, construct a separate `sumauma_sequence` using the record's residues and states with an empty embedding. The [alignment API](alignment.md) accepts one representation at a time.

Opening and reading return Curupixá statuses and clear the output pointer on failure. Missing keys return `CRPX_ERROR_NOT_FOUND`, invalid data return `CRPX_ERROR_PARSE`, and file operations may return `CRPX_ERROR_IO`. Size overflow and allocation failure are reported separately. The C reader sorts an auxiliary index for logarithmic lookup. The Python reader uses a dictionary. Both use memory proportional to the index and metadata plus selected records. Checking or converting a matrix costs time proportional to its element count.

## Binary format, version 1

All integers are unsigned little-endian. Tracks contain no separators or terminators. Matrix coordinates are little-endian IEEE 754 binary32 in row-major order. CRC-32 follows the convention of Python's [binascii.crc32](https://docs.python.org/3/library/binascii.html#binascii.crc32) and detects accidental corruption. It provides no authentication.

| Section | Contents in file order |
| --- | --- |
| Header, 32 bytes | Eight magic bytes `53 4d 41 01 0d 0a 1a 0a`, width (u32), record count (u32), metadata byte count (u32), absolute index offset (u64), directory CRC (u32) |
| Metadata | Compact ASCII JSON object with non-ASCII text escaped |
| Payloads | One per input record, each containing residue letters, optional 3Di letters and the matrix |
| Index | One entry per payload in order, consuming all remaining bytes |

An index entry consists of identifier byte count (u16), presence of states (u16, 0 or 1), residue count (u32), payload CRC (u32), identifier bytes and one zero byte. Counts and dimensions must be positive. The length of each payload is the residue count times `1 + presence + 4 × width`. Readers derive offsets from these lengths and reject gaps, overlap or trailing data. The directory CRC covers the first 28 header bytes, metadata and index concatenated in that order. Each payload CRC covers its entire record. A corrupt payload is detected when read and leaves independent records accessible.
