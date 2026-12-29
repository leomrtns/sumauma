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

## Paired structure files

Use [sumauma.io](../python/sumauma/io.py) for structural alphabets without vectors. All readers work offline. To export an existing store, call `store.write_fasta(aa)` and `store.write_fasta(ss, three_di=True)` on two open text streams. Keep the provenance of the states with the files. Use separate sets for states obtained from coordinates and those predicted from a sequence.

```python
from sumauma.io import read_paired

rows = read_paired("examples/pair.faa", "examples/pair.3di.fasta")
assert rows["longer"].sequence == "MKT"
assert rows["longer"].three_di == "acd"
```

`read_paired(amino_acids, three_di, aligned=False)` matches the first word of each FASTA header by exact, unique identifier. It returns a dictionary of `Tracks(sequence, three_di)` in amino acid file order. Residues are ASCII letters. 3Di admits the 20 standard letters ACDEFGHIKLMNPQRSTVWY and X for unknown, in either case. Case is retained. There is no implicit scoring rule for X. Both tracks must contain the same number of residues in the same coordinate system. With `aligned=True` they must have identical hyphen masks, all rows must have equal widths and no row or column can be empty. These checks cannot detect biologically incorrect labelling. Preserve and compare the ungapped inputs.

### Foldseek and FoldMason

Install [Foldseek](https://github.com/steineggerlab/foldseek) and [FoldMason](https://github.com/steineggerlab/foldmason) on the executable search path for local conversions. The wrappers run external commands with one CPU thread and require a new output directory per step. They never download a model or database. For a small example place the [three Foldseek example domains](https://github.com/steineggerlab/foldseek/tree/1eb9f2fc3973b439daf66d7dc9ededfbcebf62b3/example) `d1asha_`, `d1b0ba_` and `d1cg5a_` in `build/structures`. Check the source terms before using or redistributing these inputs.

```sh
python -m sumauma.io tracks build/structures build/tracks
python -m sumauma.io msa build/tracks/tracks_aa.fa build/tracks/tracks_3di.fa build/family
```

```python
from sumauma.io import read_paired, read_foldmason

source = read_paired("build/tracks/tracks_aa.fa", "build/tracks/tracks_3di.fa")
rows, guide = read_foldmason("build/family/msa", source=source)
print(len(rows), len(next(iter(rows.values())).sequence), guide)
```

The commands call `foldseek_tracks(source, folder, foldseek="foldseek")` and `foldmason(amino_acids, three_di, folder, executable="foldmason")`, respectively. The first returns ungapped tracks from a structure file or directory. Its [optional prediction mode](models.md#predicted-structural-profiles) instead takes a FASTA. The second stages both tracks in the same order without shuffling, then runs `structuremsa` and returns the checked alignment and guide. Each writes a local manifest with the external version and track checksums. The tools can leave partial output after an error. Use only results of successful calls.

`read_foldmason(prefix, source=None)` reads `_aa.fa`, `_3di.fa` and `.nw` appended to the prefix. It checks the Newick leaf identifiers with Curupixá and returns the original guide text, retaining branch lengths where supplied and preserving multifurcations. The phylogenetics component is required for that check. Pass the ungapped mapping as `source` to check that every original amino acid and state survives in order, ignoring letter case. The paired readers take time and memory linear in total input size. Bad tracks raise `ValueError`. Missing files and failed external commands raise `OSError` and `subprocess.CalledProcessError`, respectively.

With Foldseek 11-b853a93 and FoldMason 4-dd3c235 this procedure gave three rows of 154 columns. Running FoldMason `easy-msa` directly on the same structures gave 155 columns and a different first merge. The paired files lack Cartesian coordinates. Neither guide establishes a biological root, evolutionary branch lengths or ancestral three-dimensional structures.

### Foldseek search intervals

Use the following explicit output fields with `foldseek easy-search` or `convertalis`. For example, given the structures above, search a single query against the whole directory, including the query itself.

```sh
foldseek easy-search build/structures/d1asha_ build/structures build/hits.tsv build/tmp --threads 1 \
  --format-output query,target,qstart,qend,tstart,tend,qaln,taln,q3dialn,t3dialn
```

```python
from sumauma.io import read_foldseek

for query, target in read_foldseek("build/hits.tsv", queries=source, targets=source):
    print(query.name, target.name, target.start, target.stop)
```

`read_foldseek(path, queries=None, targets=None)` streams headerless TSV in `sumauma.io.FOLDSEEK_FIELDS` order. Each hit yields two `Segment(name, start, stop, sequence, three_di)` rows. It converts one-based inclusive offsets to zero-based half-open intervals, checks the span against the ungapped residue count and rejects unequal widths or double gaps. Supply one or both source maps to verify the named ungapped slices in both alphabets. These offsets index the exported protein, including any omissions introduced during structure conversion. They need not equal PDB residue numbers. A local hit alone does not define an evolutionary domain or establish orthology.

## Downloading databases

Run `python -m sumauma.io list` to inspect the installed Foldseek catalogue without a network request. The underlying [databases command](https://github.com/steineggerlab/foldseek#databases) supplies names and source links. Check current size, available scratch space, release, citation and reuse conditions for the exact precomputed resource. Some require hundreds of gigabytes. Foldseek and FoldMason distribute their software under GPLv3. The data, annotations, assembled archives and model weights have their own terms. Consult the [PDB policies](https://www.wwpdb.org/about/usage-policies) or [AlphaFold DB terms](https://alphafold.ebi.ac.uk/terms) as applicable and check any additional material in the selected package.

Only the explicit `fetch` operation invokes the downloader. After reviewing the terms, set `DATA_TERMS` to the applicable licence and source notice. The following example requests the full prebuilt PDB resource.

```sh
python -m sumauma.io fetch PDB build/pdb --licence "${DATA_TERMS:?record the reviewed terms first}"
```

The Python equivalents are `databases(foldseek="foldseek")` and `fetch_database(name, folder, licence=..., foldseek="foldseek", expected=None)`. The latter accepts a catalogue entry and a fresh directory. It returns the local `db` prefix or model directory. Keep `manifest.json` with the files. It records the catalogue URL, user-supplied terms, Foldseek version and SHA-256 of each delivered file. Hashing adds a sequential pass over the download. These local fingerprints identify a snapshot. They neither authenticate the provider nor force future downloads to return the same release. For an exact repeat supply a trusted prior manifest with `--expected FILE` or `expected=path`. The downloader checks the requested name, licence, source and Foldseek version before transfer and every delivered digest afterwards. A mismatch raises `ValueError` and any downloaded files must be treated as unverified. Confirm expected digests with the provider where available. No third-party database, executable or weights are included with Sumaúma.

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
