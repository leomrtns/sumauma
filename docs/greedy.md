# Progressive multiple alignment

Given two or more unaligned sequences, this experiment jointly constructs a multiple sequence alignment and a rooted binary **merge tree**. Each internal node represents an alignment of its two children. Its column vectors summarise the descendants and determine the next comparison. The root records the last merge. The tree has no inferred branch lengths, biological rooting, substitution model or support values.

Use sequences with comparable domain order and orientation. Rearrangements violate the monotone alignment assumption. The procedure keeps every insertion and has no fixed reference sequence.

## Example

After [building the CLI](README.md), try this small family.

```sh
printf '>first\nAC\n>second\naTC\n>third\nATCG\n' > build/family.faa
build/sumauma greedy --gap-open 0.25 --gap-extend 0.25 build/family.faa > build/family.fa 2> build/tree.nwk
```

The command writes aligned FASTA to standard output and the Newick tree to standard error on success. Check the exit code before reading either file. Give each FASTA record a distinct identifier. The first word of each header supplies its name. Use `build/sumauma greedy --store FAMILY.sma` for stored embeddings in file order. Both forms accept `--cosine-offset`, `--gap-open` and `--gap-extend`.

The second and third inputs merge first, aligning `aTC-` with `ATCG`. Their parent has four columns. The first sequence then aligns to this parent with path `MIMI`. Propagating both paths from the root produces the following alignment.

```text
first   A-C-
second  aTC-
third   ATCG
```

## Python

With the [Python package installed](README.md#python-build), pass a sequence of nonempty strings of ungapped ASCII letters. Lower and upper case score identically. The alignment preserves input order and case.

```python
from sumauma import greedy

family = ["AC", "aTC", "ATCG"]
result = greedy(family, gap_open=0.25, gap_extend=0.25)
assert list(result.rows) == ["A-C-", "aTC-", "ATCG"]
print(result.newick(["first", "second", "third"]))
for merge in result.merges:
    print(merge.left, merge.right, merge.score, merge.operations)
```

For learned representations, pass `embeddings=matrices` in sequence order. Each matrix contains one finite nonzero vector per input position. Keep the same width, model, layer and preprocessing for the entire family. Here synthetic vectors put the first two sequences together despite their different labels.

```python
from sumauma import greedy

matrices = [[[1], [1], [1]], [[1], [1], [-1]], [[-1], [-1], [-1]]]
result = greedy(["AAA", "BBB", "AAA"], embeddings=matrices, cosine_offset=0.25, keep_profiles=True)
assert (result.merges[0].left, result.merges[0].right) == (0, 1)
assert result.profiles[0] == ((1.0,), (1.0,), (0.0,))
assert result.profiles[-1][-1] == (-1 / 3,)
```

The last column of this first merge has mean zero. It contributes zero similarity before subtracting the offset. The other two columns each have similarity −1 to the remaining sequence.

By default, `profiles` is `None`. With `keep_profiles=True`, entry `i` gives the mean vectors for the parent created in merge `i`, before later ancestors introduce gaps. Its length equals `len(result.merges[i].operations)`. The last entry is the root. With letters, the 26 coordinates are the fractions of descendant leaves carrying A through Z. The missing mass is the gap fraction. With embeddings, the coordinates retain their original order. A zero mean can represent cancellation as well as absence. These means can have norm below one, so passing them to a cosine aligner would lose the occupancy weighting and can fail on zero rows.

## C API

Include [sumauma/greedy.h](../include/sumauma/greedy.h) and link `sumauma::sumauma`. The [C tests](../tests/test_greedy.c) exercise the call with letters and vectors. Supply an array of `sumauma_sequence` with `.residues` on every entry. Zero-initialise unused fields. The optional `.embedding` views borrow contiguous row-major doubles. The function requires either embeddings for all entries or letters alone. To align discrete 3Di states directly, supply them as the letters. A second track or substitution matrix is unsupported.

```c
sumauma_sequence seq[] = {{.residues = "AC"}, {.residues = "aTC"}, {.residues = "ATCG"}};
sumauma_options opt = sumauma_options_default();
opt.scoring.gap_open = opt.scoring.gap_extend = 0.25;
sumauma_greedy_result *r = NULL;
crpx_status status = sumauma_greedy(seq, 3, &opt, &r);
if (status == CRPX_OK) {
  /* r->rows[0] is "A-C-" and r->merges[1].operations is "MIMI". */
  sumauma_greedy_free(r);
}
```

The function borrows all inputs until it returns. Pass null options for the defaults. Only global alignment is supported. The result owns `count` rows of `length` columns and `count - 1` merge records. On failure the supplied output pointer is set to null. Invalid inputs, arithmetic overflow and allocation failures return the [pairwise status codes](alignment.md#c-api).

Use `sumauma_greedy_with_profiles` with the same arguments to retain every parent. The result owns `profiles[i].values`, a row-major array of `profiles[i].rows * profiles[i].columns` doubles. The ordinary call leaves `profiles` null and releases retired profiles as it proceeds. Retaining the summaries adds one double per coordinate per internal column in C. Each coordinate is also materialised as a Python float when accessed through the Python result.

Leaves have IDs from zero to `count - 1`. Merge `i` creates node `count + i`. Its `left` and `right` fields identify the two children. One byte of `operations` describes each parent column. `M` consumes both children, `D` consumes only the left child and `I` only the right. A gap introduced above a node passes to its entire subtree without advancing the node’s own path. The labels `I` and `D` indicate a path convention and do not assign evolutionary direction to an indel.

## Objective and search

Each leaf column is a unit vector, either a normalised residue embedding or a one-hot vector over 26 letters. Thus two letters score 1 for identity and 0 otherwise before the offset. The pairwise `match` and `mismatch` parameters do not apply.

A parent column is the mean vector across all its descendant leaves, with a gap contributing the zero vector. Equivalently, weight each child column by its number of descendant leaves and divide their sum by the total leaf count. A child absent at this position still contributes its leaf count to the denominator. A column occupied in half the descendants has norm at most one half. A column of disagreeing directions can have even smaller norm.

The pair score for two columns is the dot product of their means minus `cosine_offset` (default zero). By linearity the dot product averages all cross-child leaf cosines, with a zero for each comparison involving a gap. To keep this weighting when reusing the [pairwise cosine kernel](alignment.md#learned-representations), extend each mean vector to unit length by appending a coordinate of magnitude `sqrt(max(0, 1 − squared_norm))`. Use a different coordinate for each side and set the other to zero. The extra coordinates make no contribution to the dot product.

1. Score every leaf pair by [global affine alignment](alignment.md). A new gap run costs 3 for its first column and 1 for each extension by default. These costs apply to the two profiles under comparison. Internal gap costs from earlier rounds are not charged again.
2. Divide each optimum by the greater of the two current lengths. This length is fixed before traceback. The first merge in the example scores `(3 − 0.25) / 4 = 0.6875`. Select the highest normalised similarity. Exact ties prefer the smallest left ID and then the smallest right ID.
3. Realign the winning pair to obtain its path. Form the new parent profile. Recompute its similarity to every remaining profile. Keep scores between unchanged nodes and discard obsolete candidates when they reach the top of the priority queue.
4. Continue to a single root and project its columns to the original leaves. Report rows in input order. The score at each merge measures that comparison only. Successive scores need not decrease.

## Cost and limits

For `n` leaves the algorithm scores exactly `(n − 1)²` pairs without traceback, then performs `n − 1` winning alignments with traceback. For maximum intermediate length `L` and vector width `d`, these comparisons take `O(n² L² d)` time. The heap costs at most `O(n² log n)` time and `O(n²)` space. Live profiles, recorded paths and output rows require `O(n L d)` space. One shared workspace retains up to `O(L²)` traceback cells. Projecting a root of length `R` takes `O(n R)` time. The root can grow to the sum of all input lengths.

Each pair comparison optimises its own affine objective. The overall method is greedy. Early errors persist, ties can make input order matter, and large clusters can overweight closely related leaves. The retained columns are summaries of observed sequences, with no model for ancestral insertions or deletions. Evaluate alignment accuracy and tree recovery independently on held-out families before drawing evolutionary conclusions.

## References

- [Hogeweg and Hesper (1984)](https://doi.org/10.1007/BF02257378) discuss the relationship between sequence alignment and tree construction.
- [Feng and Doolittle (1987)](https://doi.org/10.1007/BF02603120) describe progressive alignment for phylogenetic analysis. The occupancy weighting, similarity normalisation and merge decisions above specify this experiment.
