# Pairwise alignment

Given two whole proteins, Sumaúma finds a global alignment under one scoring rule. Every residue appears once, in order. Each output column contains either a pair of residues or a single residue opposite a gap. Choose global alignment when the full lengths are comparable. Unrelated terminal domains can distort the result.

## Choosing a representation

| Input besides the two protein sequences | Score for pairing positions i and j | Typical question |
| --- | --- | --- |
| None | Match or mismatch of the two amino acid letters | Where would residue identity place gaps? |
| Two strings of 3Di states | Match or mismatch of the two state letters | How would a structural alphabet change the correspondence? |
| Two matrices of residue embeddings | Cosine of the two row vectors | Which residues have similar learned representations? |

3Di describes local tertiary interactions using a discrete structural alphabet. Supply one state for each residue. Record whether the states came from coordinates or from a sequence predictor such as ProstT5. Predicted states can share errors and information with the amino acid sequence. The identity score is a simple baseline. It uses neither a substitution matrix nor the Foldseek scoring function.

The embedding matrices must share a coordinate system, normally the same model, revision, layer and preprocessing. Remove special tokens and padding before calling the library. Every row must correspond to exactly one residue in the original order. The caller retains responsibility for this correspondence and for recording provenance. The aligner checks the dimensions and numerical inputs.

## Command line

After the [native build](README.md), run the following commands from the project root.

```sh
build/sumauma align examples/pair.faa
build/sumauma align --3di examples/pair.3di.fasta examples/pair.faa > build/pair_aa.fa
build/sumauma align --3di examples/pair.3di.fasta --emit-3di examples/pair.faa > build/pair_3di.fa
```

Each input file must contain exactly two nonempty FASTA records. The first word of each header is the identifier. The two identifiers must differ. Descriptions are discarded. Sequence lines may wrap but must contain only ungapped ASCII letters, with no whitespace or blank lines. Case is preserved on output and ignored for identity scoring. All letters, including `X`, match themselves. There is no special treatment of ambiguity or masking.

The optional `--3di` file must contain the same identifiers with matching ungapped lengths. File order may differ. Output follows the amino acid file. In the [example](../examples/pair.faa), residue identity pairs `T` with `T`, giving `MKT` and `M-T`. The [state strings](../examples/pair.3di.fasta) instead pair `a` with `a` and `c` with `c`. The two redirected files contain the following rows.

| Identifier | Aligned amino acids | Aligned 3Di |
| --- | --- | --- |
| longer | `MKT` | `acd` |
| shorter | `MT-` | `ac-` |

Two matches contribute 4 and one gap costs 3, giving 1. The CLI writes the score to standard error, separated from the word `score` by a tab. The two runs select the same path deterministically for the same inputs and settings. Use `--match`, `--mismatch`, `--gap-open` and `--gap-extend` to change the scores. Exit codes are 0 for success, 1 for input, alignment or output failures, and 2 for invalid arguments.

The FASTA pairing convention follows the [genefam-dist OMA workflow](https://github.com/leomrtns/genefam-dist/blob/main/scripts/align_oma_hogs.py). That workflow also builds multiple alignments and guide trees. Sumaúma currently handles one pair and produces no tree.

## C API

Include [sumauma/alignment.h](../include/sumauma/alignment.h) and link `sumauma::sumauma`. The [standalone example](../examples/api.c) and [build commands](README.md#linking-from-c) demonstrate a complete call with two synthetic embedding matrices.

1. Initialise two `sumauma_sequence` values with `.residues` pointing to nonempty, NUL-terminated strings. Zero-initialise unused fields. To select 3Di scoring, set both `.three_di` strings. To select cosine scoring, set both `.embedding` views to `{values, rows, columns}`. Each view borrows a contiguous row-major array of `double` values. Mixing the two modes is invalid.
2. Call `sumauma_scoring_default()` and adjust the returned fields, or pass `NULL` for defaults. The identity scores are `match = 2` and `mismatch = -1`. Cosine scoring ignores these two finite parameters. All modes subtract non-negative `gap_open = 3` and `gap_extend = 1` by default.
3. Call `sumauma_align(&a, &b, &scoring, &result)`. Keep all inputs valid and unchanged until return. The library retains no input pointers. On `CRPX_OK`, `result->score` gives the optimal score and `result->length` counts columns, including gaps. The `first` and `second` strings contain aligned residues. The `first_3di` and `second_3di` strings contain the aligned states when supplied and are otherwise null.
4. Release the entire result with `sumauma_alignment_free(result)`. Pass a fresh output pointer on each call. On failure, the function sets the supplied output to null and reports a Curupixá status. Use `crpx_status_string(status)` for a description. Invalid representations and scores return `CRPX_ERROR_INVALID_ARGUMENT`. Unsafe size or score arithmetic returns `CRPX_ERROR_OVERFLOW`. Insufficient memory returns `CRPX_ERROR_ALLOCATION`.

## Python

After [installing the package](README.md#python-build), use `sumauma.align` with two positional strings. The optional arguments are keyword-only.

```python
from sumauma import align

protein = align("MKT", "MT")
assert protein.second == "M-T"

structural = align("MKT", "MT", three_di=("acd", "ac"))
assert (structural.second, structural.second_3di) == ("MT-", "ac-")

# The first two rows of x point in the same directions as the rows of y.
x = [[1, 0], [0, 1], [-1, 0]]
y = [[1, 0], [0, 1]]
result = align("MKT", "MT", embeddings=(x, y), gap_open=0.5)
assert (result.first, result.second, result.score) == ("MKT", "MT-", 1.5)
```

The return value is an immutable `Alignment` tuple with named fields `score`, `first`, `second`, `first_3di` and `second_3di`. Absent state rows are `None`. Use `match`, `mismatch`, `gap_open` and `gap_extend` for the C scoring parameters. The binding copies numeric rows into double arrays and releases the interpreter lock during alignment. Invalid values or shapes raise `ValueError`, unsuitable types may raise `TypeError`, and unsafe arithmetic or allocation failures raise `OverflowError` or `MemoryError` respectively.

## Algorithm and limitations

For a pair of nonzero finite vectors, the cosine is their dot product divided by the product of their Euclidean norms. Each row is scaled by its largest absolute coordinate before normalisation to reduce the risk of overflow and underflow. The resulting dot product is clamped to the interval from −1 to 1 to account for rounding. In the synthetic example the two pairs contribute one each. The final gap costs 0.5, hence the score of 1.5.

Let `s(i,j)` denote the selected pair score. A run of `k` gaps costs `open + (k − 1) × extend`, including at either end. The algorithm maximises the sum of pair scores less all gap costs. Direct transitions between gaps in opposite rows are forbidden. For prefixes of lengths `i` and `j`, the three scores end in a paired column `P`, a gap in the second row `U` or a gap in the first row `L`.

```text
P(i,j) = max(P(i-1,j-1), U(i-1,j-1), L(i-1,j-1)) + s(i,j)
U(i,j) = max(P(i-1,j) - open, U(i-1,j) - extend)
L(i,j) = max(P(i,j-1) - open, L(i,j-1) - extend)
```

At the origin only `P` is finite, with value zero. On each axis only the relevant single gap run is allowed. The largest terminal score at the full input lengths gives the optimum. Ties favour a paired column, then a gap in the second row, then a gap in the first. Within a gap state, extension wins a tie. Traceback stores both gap decisions separately because an optimal run may pass through a cell in which another state scores higher.

For lengths `m` and `n` the identity calculation takes `O(mn)` time. Embeddings of width `d` require `O(mnd)` time and `O((m+n)d)` space for normalised copies. The algorithm keeps one row of scores and one byte per traceback cell, including boundaries. Traceback therefore requires roughly 100 MB for two proteins of 10,000 residues each. The procedure optimises the stated objective exactly up to floating-point rounding. It returns one optimum and does not estimate alignment uncertainty.

These scores have arbitrary relative scales. Tune gap penalties for the representation and validate them on independent data. A high score alone establishes neither homology nor orthology. No significance test or evolutionary correction is applied.

## References

- [Needleman and Wunsch (1970)](https://doi.org/10.1016/0022-2836(70)90057-4) describe global dynamic programming for protein comparisons.
- [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9) gives the affine gap recurrence. The allowed transitions and traceback conventions used here are specified above.
- [Van Kempen et al. (2024)](https://doi.org/10.1038/s41587-023-01773-0) introduce the 3Di representation used by Foldseek.
- [Heinzinger et al. (2024)](https://doi.org/10.1093/nargab/lqae150) describe prediction of structural states from sequences with ProstT5.
