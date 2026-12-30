# Pairwise alignment

Use `align` when you need the correspondence between positions. Use `score_many` when you need scores for a panel and will trace back only selected pairs. The C library, CLI and Python package use the same affine gap recurrence. See the [build guide](README.md) for installation.

## Choosing an objective

| Mode | Positions included | Typical use |
| --- | --- | --- |
| `global` | All positions of both inputs | Two comparable full-length sequences |
| `local` | The highest-scoring pair of segments | A shared domain in longer proteins |
| `semiglobal` | All of the first sequence, with free flanks on the second | Locating a query in a longer target |

Every path preserves the order of the positions in each sequence. Local alignment can identify one block shared by rearranged sequences. Finding the order and orientation of multiple blocks requires a separate analysis.

### Symbols and substitution tables

By default equal letters score 2 and unequal letters score −1. All ASCII letters, including `X`, match themselves. Case is preserved on output and ignored for scoring. Supply a square table to specify a different alphabet and score each ordered pair of symbols. A symbol outside that alphabet is an error. Ambiguity and masking have no implicit scores.

3Di describes local tertiary interactions using a discrete structural alphabet. Supply one state per residue to score state pairs and project the path onto amino acids. Record whether the states came from coordinates or a predictor such as ProstT5. Predictions may share information and errors with the original sequence. State identity is a baseline. To use a 3Di substitution matrix supply its alphabet and values explicitly.

### Evolutionary scores

The built-in `lg`, `wag`, `jtt` and `dayhoff` models use the published frequencies and exchangeabilities through [Curupixá](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h). Specify a positive evolutionary distance `t` in expected substitutions per residue across both branches. Under stationarity and reversibility, the probability of observing residues `i` and `j` with common ancestry is `π[i] P[i,j](t)`, where `π` gives the stationary frequencies and `P(t) = exp(tQ)` is the transition matrix for generator `Q`. Under independent sampling the probability is `π[i] π[j]`. Cancelling the first factor gives the score in natural logarithm units.

```text
s(i,j) = log P[i,j](t) − log π[j]
```

The table uses the 20 letters `ARNDCQEGHILKMFPSTWYV`. At large distances transition probabilities approach stationary frequencies and the scores tend to zero. At very small distances numerical zeros can make the logarithm undefined. Construction then fails. Gap costs are specified independently. The resulting optimum is a score conditional on the chosen distance and penalties. It provides neither an estimate of that distance nor a likelihood for a tree.

### Learned representations

Supply one finite nonzero vector per position. The score is the dot product of the two unit vectors minus `cosine_offset`, which defaults to zero. The library scales each row by its largest absolute coordinate before normalisation to reduce the risk of overflow or underflow. It clamps the cosine to the interval from −1 to 1 before subtracting the offset. A positive offset penalises weak matches, which can otherwise accumulate over long local alignments. Estimate an appropriate offset and gap costs on independent calibration data.

Both matrices must use the same coordinate system, typically the same model revision, layer and preprocessing. Remove padding and special tokens. Check that the row order matches the residues and retain the model, tokenisation, chunking and sequence provenance. The API checks dimensions and numerical validity. It also supports unlabelled numerical sequences, for example a series of feature vectors representing genomic intervals. Keep the mapping from row indices to intervals alongside the input.

## Command line

Run these commands from the repository root after the [native build](README.md).

```sh
build/sumauma align examples/pair.faa
build/sumauma align --3di examples/pair.3di.fasta examples/pair.faa > build/pair_aa.fa
build/sumauma align --3di examples/pair.3di.fasta --emit-3di examples/pair.faa > build/pair_3di.fa
build/sumauma align --mode local --model lg --distance 0.5 examples/pair.faa
```

`align` expects two nonempty FASTA records with distinct identifiers. The first word of each header is the identifier. Descriptions are discarded. Sequence lines may wrap and must contain only ungapped ASCII letters, with no whitespace or blank lines.

The `--3di` file must contain the same identifiers and lengths as the residue file. Order may differ. Output follows the residue file. In the [example](../examples/pair.faa), residue identity pairs `T` with `T`, giving `MKT` and `M-T`. The [state strings](../examples/pair.3di.fasta) instead pair `a` with `a` and `c` with `c`. The two redirected files contain the following rows.

| Identifier | Aligned amino acids | Aligned 3Di |
| --- | --- | --- |
| longer | `MKT` | `acd` |
| shorter | `MT-` | `ac-` |

Two matches contribute 4 and one gap costs 3, giving 1. Aligned FASTA goes to standard output. Standard error contains a tab-separated `score` line. Local and semi-global alignments also report `first` and `second` intervals as zero-based start and exclusive end. A local comparison with no positive score produces two empty rows and zero coordinates.

`score` reads a query followed by one or more targets in the same FASTA file. It writes tab-separated `query`, `target` and `score` columns in input order. It streams groups of up to 256 targets. Supply states directly as FASTA letters to screen 3Di sequences. Paired `--3di` and `--emit-3di` are specific to `align`. A later error may follow valid output. Check the exit code before using a result file. Codes 0, 1 and 2 indicate success, a processing failure and invalid arguments respectively.

Both commands accept `--mode`, `--gap-open` and `--gap-extend`. Choose between `--match` and `--mismatch` for identity, `--model` with `--distance` for amino acids, or `--matrix FILE` for a custom table. For example, save the following as `build/ac.txt` and score an A/C alphabet with `build/sumauma score --matrix build/ac.txt build/ac.faa`, where `build/ac.faa` contains your query and targets.

```text
# Columns follow the header. First sequence selects the row.
  A C
A 3 -2
C -1 4
```

The header lists unique letters separated by whitespace. Each letter must label exactly one complete row, in any order. Scores must be finite. A `#` starts a comment. A labelled `*` row and column, as in some published protein matrices, are checked and then discarded. Stop symbols remain invalid in the sequences.

The FASTA pairing convention follows the [genefam-dist OMA workflow](https://github.com/leomrtns/genefam-dist/blob/main/scripts/align_oma_hogs.py). Its multiple alignment and guide tree stages remain separate.

## C API

Include [sumauma/alignment.h](../include/sumauma/alignment.h) and link `sumauma::sumauma`. The [standalone example](../examples/api.c) and [build commands](README.md#linking-from-c) show a complete query, batch, selection and traceback.

1. Initialise `sumauma_sequence` values with `.residues` pointing to nonempty NUL-terminated strings. Zero-initialise unused fields. Set `.three_di` on all inputs for state scoring, or set `.embedding` to `{values, rows, columns}` for contiguous row-major matrices of doubles. All matrices need the same number of columns. For unlabelled vectors set every `.residues` pointer to `NULL`.
2. Start with `sumauma_options_default()`. Set `.mode`, `.scoring`, `.cosine_offset` or `.matrix` as needed. For a custom table supply `(sumauma_matrix){alphabet, values, size}` with `size * size` row-major doubles. To make a protein table, call `sumauma_protein_matrix("lg", 0.5, values)` with storage for 400 doubles and use `SUMAUMA_PROTEIN_ALPHABET` and size 20. Check the returned status before use.
3. Allocate one `sumauma_workspace` per concurrent caller with `sumauma_workspace_new(&w)`. Reuse it across input shapes and scoring modes. `sumauma_score_many(w, &query, targets, count, &options, scores)` fills one double per target. Ignore the output on failure. Pass `NULL` options for defaults. Inputs and tables are borrowed until return.
4. Call `sumauma_align_with(w, &query, &target, &options, &result)` for a path. The original `sumauma_align(&a, &b, &scoring, &result)` remains available for global alignment with a temporary workspace and optional `sumauma_scoring_default()` settings. Each successful call returns independent storage. Free results with `sumauma_alignment_free` and release retained scratch space with `sumauma_workspace_free`.

On `CRPX_OK`, `result->score` gives the optimum and `length` counts columns. The `first` and `second` strings contain aligned labels or are null for unlabelled vectors. The `first_3di` and `second_3di` strings contain aligned state rows when supplied. Each byte in `operations` consumes both inputs (`M`, including mismatches), only the first (`D`) or only the second (`I`). Start from `first_start` and `second_start`. The corresponding `first_end` and `second_end` are exclusive. All coordinates are zero-based. A path may outlive its workspace.

A failed alignment sets the supplied output pointer to null. Use `crpx_status_string(status)` for diagnostics. Invalid representations and scores return `CRPX_ERROR_INVALID_ARGUMENT`. Unsafe size or score arithmetic returns `CRPX_ERROR_OVERFLOW`. Allocation failures return `CRPX_ERROR_ALLOCATION`. Protein matrix construction can also report `CRPX_ERROR_NUMERIC` for unusable probabilities or `CRPX_ERROR_UNSUPPORTED` in core-only builds.

## Python

After [installing the package](README.md#python-build), call the same engine from Python. The binding copies matrices before releasing the interpreter lock. Native contiguous float32 and float64 buffers avoid converting each coordinate into a Python object. Nested numerical sequences work without NumPy.

```python
from sumauma import align, align_path, protein_matrix, score_many

assert align("MKT", "MT").second == "M-T"
states = align("MKT", "MT", three_di=("acd", "ac"))
assert (states.second, states.second_3di) == ("MT-", "ac-")

fit = align_path("MT", "GGMTQ", mode="semiglobal")
assert list(fit.pairs()) == [(0, 2), (1, 3)]
assert (fit.second_start, fit.second_end, fit.operations) == (2, 4, "MM")
assert score_many("MT", ["GGMTQ", "AA"], mode="local") == [4, 0]

# Two vectors point in the same directions. The final gap costs 0.5.
x = [[1, 0], [0, 1], [-1, 0]]
y = [[1, 0], [0, 1]]
result = align("MKT", "MT", embeddings=(x, y), gap_open=0.5)
assert (result.first, result.second, result.score) == ("MKT", "MT-", 1.5)
assert align_path(None, None, embeddings=(x, y)).operations == "MMD"
assert score_many(x, [y], vectors=True, gap_open=0.5) == [1.5]

# Reuse the same table for a screen and a selected traceback.
table = protein_matrix("lg", 0.5)
scores = score_many("MKT", ["MT", "MKT"], matrix=table)
assert scores[0] == align("MKT", "MT", matrix=table).score
```

`align` returns an immutable `Alignment` tuple with `score`, `first`, `second`, `first_3di` and `second_3di`. Missing rows are `None`. `align_path` returns an `AlignmentPath` with that tuple in `.alignment`, four interval bounds and `.operations`. Its `pairs()` iterator yields matched index pairs. Changing the order of inputs changes the meaning of semi-global fitting and asymmetric scores.

`score_many` accepts an iterable of targets and returns a list of scores. It converts groups of up to 1,024 strings or 16 matrices at a time. For states, pass the state strings directly. For vectors, pass matrices directly with `vectors=True`. All modes accept `gap_open` and `gap_extend`. A custom `matrix=(alphabet, rows)` overrides the identity scores `match` and `mismatch`. Vector scoring ignores identity scores and excludes custom substitution tables. `cosine_offset` applies only to vectors.

Invalid values or shapes raise `ValueError`, unsuitable types may raise `TypeError`, and unsafe arithmetic or allocation failures raise `OverflowError` or `MemoryError`. Protein models are optional in native builds. Calling `protein_matrix` without them raises `NotImplementedError`.

### Local bands and discrete alphabets

Use `align_path(a, b, mode="local", band=(lag, radius))` to restrict the search. `align_codes(x, y, **options)` returns a path for two byte strings. The corresponding C calls are `sumauma_align_band` and `sumauma_align_codes`. The [feature guide](features.md) describes the coordinates, further restrictions, FFT proposals and error cases.

### Projection onto a reference

Use `project(reference, query, **options)` to align labelled inputs globally and extract a query row in fixed reference coordinates. Each insertion is a triple giving the number of reference residues preceding it and the half-open query interval. A boundary of zero is before the first reference position. For repeated projections keep insertions separate, since two runs at the same boundary need not be homologous. For a reference-free approach, use [progressive multiple alignment](greedy.md).

```python
from sumauma import project

query = "tAGGCa"
row, insertions = project("AC", query, gap_open=1, gap_extend=0.25)
assert row == "AC"
assert [(i, query[start:end]) for i, start, end in insertions] == [(0, "t"), (1, "GG"), (2, "a")]
```

## Globin example

[The example](../benchmarks/globins.py) retrieves four aligned globins from a pinned HMMER tutorial revision. It checks SHA-256 before parsing the original Stockholm file and uses an existing verified copy offline. A missing file is downloaded from `raw.githubusercontent.com`. If necessary, download [that revision](https://raw.githubusercontent.com/EddyRivasLab/hmmer/9acd8b6758a0ca5d21db6d167e0277484341929b/tutorial/globins4.sto) separately.

```sh
python benchmarks/globins.py build/globins4.sto
python benchmarks/globins.py --fasta build/globins4.sto > build/globins.faa
build/sumauma score --model lg --distance 0.5 build/globins.faa
```

The first command removes the gaps before aligning all six pairs independently using identity and, when available, LG at 0.5 expected changes per residue. It also builds a [greedy multiple alignment](greedy.md) with one-hot amino acid vectors and projects its columns onto the same six pairs. The script writes the Newick merge tree to standard error. This tree describes the order of alignment decisions and has no inferred branch lengths.

The tab-separated table compares matched residue indices against the structural reference. Recall divides the shared count by the reference count. Precision divides it by the predicted count and is undefined (`NA`) for an empty prediction. Pooled ratios sum counts before division.

For each unordered pair A and B, the script also maps residues through each third protein C. It reports how many complete two-step mappings agree with the direct alignment. A gap preventing either step removes the observation from the denominator. A missing direct pairing counts as disagreement. All complete two-step mappings in a projected multiple alignment agree by construction. This check cannot establish biological accuracy.

### Stored residue vectors

Use [the optional encoders](models.md) on the exported FASTA or supply a matching [store](store.md). The following comparisons require no model runtime once the store exists.

```sh
python benchmarks/globins.py build/globins4.sto --store build/globins.sma
python benchmarks/globins.py build/globins4.sto --store build/globins.sma --quantised --fft
```

The script checks each identifier and exact ungapped sequence and reports provenance to standard error. It compares independent global cosine alignments with the projections of a greedy alignment of the same vectors. A store with 3Di states also adds a state-identity comparison. Supply states for all four proteins or none.

Alternatively, install NumPy and replace `--store build/globins.sma` with `--embeddings vectors.npz`. Include a matrix under each identifier and the exact ungapped sequence as a Unicode scalar under the identifier followed by `_sequence`. For example, the human beta globin keys are `HBB_HUMAN` and `HBB_HUMAN_sequence`. Include scalar `model`, `revision` and `layer` entries for the entire archive.

### Local comparisons

Either `--quantised` or `--fft` adds a full local cosine alignment as a control. The local comparisons subtract `--local-offset` (default 0.5) from each paired score. All methods use illustrative gap costs of 3 for opening and 1 for extension. The local results use the same full structural reference as the global ones, so short accurate segments can have low recall.

- `--quantised` learns 16 centres from the four globins and aligns the corresponding codes with 1 for a match and 0 otherwise before subtracting the offset. The same data serve for fitting and evaluation for demonstration only.
- `--fft` uses peaks of the fast Fourier transform cross-correlation to propose up to three diagonal bands of radius 12, separating peak lags by at least eight positions. The ungapped proposals use `peak_offset=0`, independently of the local penalty. Negative background scores can favour short terminal overlaps. For these globins of comparable length the example requires each proposed diagonal to overlap at least half of the shorter sequence. This assumption could exclude a shared terminal domain in other families. The best local path may lie outside the bands.

For each approximation, standard error reports the score of the chosen path under the original local cosine objective alongside the unrestricted optimum. A code path can have a negative rescored value. The retained count is the number of unrestricted matched pairs also present in the approximate path, divided by the number of unrestricted pairs. Identical paths must share both starting positions and every operation. Equal scores can correspond to different paths. See the [logbook](logbook.md) for results and limitations of this single-family example.

## Algorithm and limitations

A run of `k` charged gaps costs `open + (k − 1) × extend`. Defaults are 3 and 1 respectively. Both penalties must be finite and non-negative. For prefixes of lengths `i` and `j`, the three scores end in a paired column `P`, a gap in the second row `U` or a gap in the first row `L`. Each alignment maximises the total pair score less all charged gap costs. Direct switches between opposite gaps are forbidden.

```text
P(i,j) = max(P(i-1,j-1), U(i-1,j-1), L(i-1,j-1)) + s(i,j)
U(i,j) = max(P(i-1,j) - open, U(i-1,j) - extend)
L(i,j) = max(P(i,j-1) - open, L(i,j-1) - extend)
```

At the origin only `P` is finite, with value zero. Only a single gap run is possible on each axis. Global alignment charges both runs and takes the best state at the bottom right. Local alignment sets boundary costs to zero, floors `P` at zero and stops traceback at zero. It selects the first maximum positive paired endpoint in row-major order, returning an empty path when none exists.

Semi-global alignment makes the top row free. It considers every paired endpoint in the final row and the final `U` state in the last column. This is equivalent to waiving the costs of leading and trailing gaps in the first sequence and trimming them from admissible global paths. An overhang cannot abut a gap in the opposite row. Ties favour the earliest paired endpoint.

Within a cell, ties favour a pair, then a gap in the second row, then a gap in the first. Gap-state ties follow the engine conventions documented below. Traceback stores both gap decisions because an optimal extension can pass through a cell in which another state scores higher. Results optimise the specified objective up to floating-point rounding. Only one optimum is returned.

For lengths `m` and `n`, symbol scoring takes `O(mn)` time. Vectors of width `d` take `O(mnd)` time and `O((m+n)d)` extra space for normalised values. The engine packs eight target vectors by coordinate so the compiler can evaluate independent dot products together. The query is prepared once per native batch. Score-only evaluation stores a row of scores and linear input buffers. Traceback adds one byte per cell, about 100 MB for two lengths of 10,000. A workspace retains its largest allocations until freed. One query against many targets still visits every cell for each target.

Select gap costs and offsets for the representation using separate calibration data. Raw scores across objectives have different scales. A high score alone establishes neither homology nor orthology.

## References

- [Needleman and Wunsch (1970)](https://doi.org/10.1016/0022-2836(70)90057-4) describe global dynamic programming for protein comparisons.
- [Smith and Waterman (1981)](https://doi.org/10.1016/0022-2836(81)90087-5) introduce local alignment.
- [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9) gives the affine gap recurrence. The allowed transitions and traceback conventions used here are specified above.
- [Le and Gascuel (2008)](https://doi.org/10.1093/molbev/msn067) describe the LG model used in the worked comparison. Curupixá supplies the empirical parameters for all four [protein models](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sequence_models.h).
- Bashford, Chothia and Lesk (1987), *Journal of Molecular Biology* 196, 199–216, provide the structural globin alignment sampled in the HMMER tutorial.
- [Van Kempen et al. (2024)](https://doi.org/10.1038/s41587-023-01773-0) introduce the 3Di representation used by Foldseek.
- [Heinzinger et al. (2024)](https://doi.org/10.1093/nargab/lqae150) describe prediction of structural states from sequences with ProstT5.

## Engine migration

Global letter alignment retains the specialised serial kernel. Global vector and local searches use Curupixá separated-gap modes and Sumaúma score spans. The stricter semi-global kernel is retained because Curupixá fit permits an all-gap query in an empty target interval.

Global letter and semi-global ties prefer gap extension. Upstream vector and local ties prefer opening. Equally optimal paths can differ from frozen experiments. Vector scores retain cosine clipping.

LG and WAG remain built in. JTT and Dayhoff now load PAML files. C callers can use `sumauma_protein_matrix_read_paml(path, distance, values)`, install matrices at the configured Curupixá prefix or set `CURUPIXA_MATRIX_DIR` before execution. Wheels carry JTT and Dayhoff files and select their paths explicitly.
