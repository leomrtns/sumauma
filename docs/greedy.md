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

## Four comparisons

`sumauma.profiles.align_profiles` adds a common evaluation score, two scalar tracks per internal column and a choice of search strategy. It keeps profiles by default. Pass `keep_profiles=False` for just the paths, rows and scores. The original `greedy` shortcut skips the final all-pairs evaluation.

| `method` | Decisions | Additional arguments |
| --- | --- | --- |
| `"guide"` | Compute average linkage from original leaf similarities once. Follow this fixed tree throughout alignment. | Optional `guide` gives ordered pairs of child IDs instead. |
| `"greedy"` | Score new parent profiles against all surviving nodes. | Default method |
| `"uncertain"` | Repeat the greedy search with reduced weight on sparse or dispersed columns. | `uncertainty=1` by default. Zero recovers greedy. |
| `"refined"` | Start with greedy, then evaluate tree changes against the complete leaf alignment. | `rounds=1` by default. Optional `guide` and `uncertainty` change the starting alignment. |

The fixed guide uses the same length-normalised leaf similarity as greedy. Its dissimilarity is `max(0, 1 − cosine_offset) − similarity`, clamped at zero for rounding. The first term bounds the score per position because each paired cosine is at most one and gaps cost a nonnegative amount. Average linkage ranks clusters by the average of these original dissimilarities over cross-cluster pairs. Curupixá supplies deterministic binary merges. We discard the heights. For an external guide supply exactly `n − 1` pairs of distinct live IDs. Each leaf starts at its zero-based input index and merge `i` creates node `n + i`. An unresolved tree requires an explicit choice of binary guide from the caller.

```python
from sumauma.profiles import align_profiles

family = ["aa", "bbb", "CCC"]
states = ["AC", "ATC", "GTC"]  # Synthetic state labels
fixed = align_profiles(family, method="guide", guide=[(0, 1), (3, 2)],
                       three_di=states, gap_open=0.25, gap_extend=0.25)
assert fixed.rows == ("a-a", "bbb", "CCC")
root = fixed.profiles[-1]
assert root.occupancy == (1, 2 / 3, 1)
assert root.mean[0][0] == 2 / 3
assert abs(root.variance[0] - 4 / 9) < 1e-12

refined = align_profiles(family, method="refined", three_di=states, rounds=2)
assert refined.objective_after >= refined.objective_before
```

Supply `three_di` or `embeddings` in sequence order. A state track must have one letter per residue. Scoring uses literal case-insensitive state identity, including X. This treats X as a distinct state. Check how the source encodes unavailable measurements before interpreting the result. Distinguish coordinate-derived 3Di from predicted states, and retain provenance for learned vectors. The procedure estimates no coordinates from state labels.

## C API

Include [sumauma/greedy.h](../include/sumauma/greedy.h) and link `sumauma::sumauma`. The [C tests](../tests/test_greedy.c) exercise the call with letters and vectors. Supply an array of `sumauma_sequence` with `.residues` on every entry. Zero-initialise unused fields. The optional `.embedding` views borrow contiguous row-major doubles. Use one representation throughout the family. Supply letters alone, embeddings or a parallel `.three_di` string for every sequence. Returned rows always carry the original residues. A substitution matrix is unsupported.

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

Use `sumauma_greedy_with_profiles` with the same arguments to retain every parent. The result owns `profiles[i].values`, a row-major array of `profiles[i].rows * profiles[i].columns` doubles. The ordinary call leaves `profiles` null and releases retired profiles as it proceeds. Each summary also owns `rows` doubles for each of `occupancy` and `variance`. These tracks share the matrix allocation. Python materialises retained coordinates as individual floats. Rebuild C clients after the addition of fields to the public structures.

Leaves have IDs from zero to `count - 1`. Merge `i` creates node `count + i`. Its `left` and `right` fields identify the two children. One byte of `operations` describes each parent column. `M` consumes both children, `D` consumes only the left child and `I` only the right. A gap introduced above a node passes to its entire subtree without advancing the node’s own path. The labels `I` and `D` indicate a path convention and do not assign evolutionary direction to an indel.

For all four searches initialise `sumauma_profile_options o` with `sumauma_profile_options_init(&o)`, then call `sumauma_align_profiles(seq, count, &o, &r)`. Set `o.alignment` for gap costs and the offset. Set `o.average_linkage = 1` to infer a fixed guide or supply `o.guide` and `o.guide_count` for explicit pairs. Both guide settings default to absent. Set `o.uncertainty` for shrinkage and `o.refinement_rounds` for post-root moves. Both default to zero. Release any successful result with `sumauma_greedy_free(r)`. Only the general call computes `objective_before` and `objective_after`.

## Objective and search

Each leaf column is a unit vector, either a normalised residue embedding or a one-hot vector over 26 letters. Thus two letters score 1 for identity and 0 otherwise before the offset. The pairwise `match` and `mismatch` parameters do not apply.

A parent column is the mean vector across all its descendant leaves, with a gap contributing the zero vector. Equivalently, weight each child column by its number of descendant leaves and divide their sum by the total leaf count. A child absent at this position still contributes its leaf count to the denominator. A column occupied in half the descendants has norm at most one half. A column of disagreeing directions can have even smaller norm.

The pair score for two columns is the dot product of their means minus `cosine_offset` (default zero). By linearity the dot product averages all cross-child leaf cosines, with a zero for each comparison involving a gap. Curupixá scores those vectors directly, without normalisation or auxiliary coordinates. Each new target is packed once for repeated scoring. Winning pairs use the ordinary dot product for traceback. Both use global affine paths with at least one match between opposite gap runs.

1. Score every leaf pair by [global affine alignment](alignment.md). A new gap run costs 3 for its first column and 1 for each extension by default. These costs apply to the two profiles under comparison. Internal gap costs from earlier rounds are not charged again.
2. Divide each optimum by the greater of the two current lengths. This length is fixed before traceback. The first merge in the example scores `(3 − 0.25) / 4 = 0.6875`. Select the highest normalised similarity. Exact ties prefer the smallest left ID and then the smallest right ID.
3. Realign the winning pair to obtain its path. Form the new parent profile. Recompute its similarity to every remaining profile. Keep scores between unchanged nodes and discard obsolete candidates when they reach the top of the priority queue.
4. Continue to a single root and project its columns to the original leaves. Report rows in input order. The score at each merge measures that comparison only. Successive scores need not decrease.

### Measuring dispersion

For each column let `q` be the fraction of descendants present and `m` the mean including gap zeros. Every column has at least one observation. The conditional mean among present observations is `m/q`. Their population trace variance is `v = 1 − ||m/q||²` because each observation has unit squared length. This gives one nonnegative measure of disagreement per position, invariant under a common orthogonal change of coordinates. A sparse column with one observation has zero measured dispersion and small occupancy.

For uncertainty strength `λ ≥ 0`, the scoring vector is `m / sqrt(1 + λ ((1 − q) + q v))`. This treats each absent observation as maximally dispersed and each present observation according to measured dispersion. The inverse square root scales the vector so its squared magnitude falls in proportion to the inverse of the inflated variance factor. Apply this independently on each side, then subtract the offset. The unmodified means propagate upwards, avoiding repeated shrinkage. This heuristic attenuates negative as well as positive evidence. The data contain related leaves and no effective sample size correction. The reported variance describes heterogeneity conditional on a chosen alignment. It gives neither path posterior probabilities nor calibrated confidence in an ancestral sequence.

### Refining the complete alignment

Compute a common sum of pairs by projecting the completed alignment onto every unordered leaf pair. Drop double gaps without breaking runs. A paired position contributes the original leaf dot product minus the offset. Each one-sided gap run costs `gap_open + (length − 1) × gap_extend`, including at the ends. Opposite runs exposed by projection each incur an opening cost. The sum has units of raw alignment score and depends on family size. It is distinct from the normalised profile similarities used for choosing merges.

After the last merge, consider each internal child and its sibling. Exchange the sibling with either grandchild in turn, rebuild the alignment along that candidate tree and measure the same unshrunk sum. A round keeps the best improving move in parent, child and grandchild order. Differences up to 64 machine epsilons times the larger absolute score or one are treated as ties. Stop at the requested number of accepted rounds or when no move improves the score. `proposed` counts candidate alignments and `accepted` counts retained moves. The final tree, paths and profiles describe the same accepted alignment. Internal IDs can change between rounds. Optimising this score can worsen agreement with an independent reference.

## Coordinate summaries

When actual coordinates are available, `superpose_profiles` takes one XYZ matrix per leaf in the original ungapped residue order and follows the selected paths. Supply finite points in common units, such as Cα positions in ångströms. Match identifiers, residue identities, chains, insertion codes and alternate positions before passing matrices. Missing observations require preprocessing. A structural alphabet or learned vector does not supply these XYZ points.

```python
from sumauma.profiles import align_profiles, superpose_profiles

result = align_profiles(["ABC", "AXBC"], gap_open=0.2, gap_extend=0.2)
points = [(0, 0, 0), (1, 0, 0), (0, 2, 0)]
moved = [(5, 3, 2), (5, 3, 3), (5, 4, 2), (3, 3, 2)]
root = superpose_profiles(result, [points, moved])[-1]
assert root.occupancy == (1, 0.5, 1, 1)
assert abs(root.mean[1][2] - 1) < 1e-12
```

At each merge fit a proper rotation and translation of the right child into the left frame by least squares over equally weighted paired columns. The Kabsch fit uses the singular value decomposition of the centred cross-covariance. Complete both frames by cross products of their first two singular directions so even coplanar matches give a proper rotation. Fewer than three matches or a second singular value at most 64 machine epsilons times the first gives `CRPX_ERROR_RANK` or Python `ValueError`. Gaps make no contribution to the fit. No rescaling or mirror reflection is allowed.

Here the mean is conditional on presence. A single observed position keeps its transformed coordinates. Weight both children by their counts of occupied descendants. For weights `a + b = 1`, the trace variance is `a v₁ + b v₂ + a b ||x₁ − x₂||²` in squared length units. It measures spatial dispersion after alignment. Frames depend on merge order. The resulting centroids may violate bond lengths, steric constraints and domain boundaries. These are descriptive summaries of observed structures, with no reconstruction model for physical ancestral structures.

In C pass `r->merges`, a borrowed array of three-column `sumauma_embedding` views, `r->count` and an output pointer to `sumauma_superpose_profiles`. Release the successful `sumauma_coordinate_result` with `sumauma_coordinates_free`. Its `count` is the number of internal nodes, each with one profile in merge order.

## Cost and limits

For `n` leaves the greedy algorithm scores exactly `(n − 1)²` pairs without traceback, then performs `n − 1` winning alignments with traceback. For maximum intermediate length `L` and vector width `d`, these comparisons take `O(n² L² d)` time. The heap costs at most `O(n² log n)` time and `O(n²)` space. Live profiles, recorded paths and output rows require `O(n L d)` space. One shared workspace retains up to `O(L²)` traceback cells. Projecting a root of length `R` takes `O(n R)` time. The root can grow to the sum of all input lengths.

Inferring the fixed guide costs `n(n − 1)/2` pair scores plus quadratic time and space for average linkage. A supplied guide skips that stage. Following a guide costs `n − 1` tracebacks. The final sum of pairs costs `O(n² R d)`. Each refinement round tries `2(n − 2)` alternatives, each with a complete guided rebuild and evaluation. Only the current, best and trial trees need to coexist. Coordinate superposition adds linear work and storage in the total number of profile columns, plus one 3 × 3 decomposition per merge. Start with small families. Exhaustive searches over live pairs and repeated full alignments are expensive at large family sizes.

Each pair comparison optimises its own affine objective. The overall method is greedy. Early errors persist, ties can make input order matter, and large clusters can overweight closely related leaves. The retained columns are summaries of observed sequences, with no model for ancestral insertions or deletions. Evaluate alignment accuracy and tree recovery independently on held-out families before drawing evolutionary conclusions.

## Reproducing comparisons

[benchmarks/profiles.py](../benchmarks/profiles.py) runs the four approaches with identical costs. The first command fetches or reuses the [verified HMMER globin alignment](alignment.md#globin-example). The second runs offline. Use `--store` for matched globin vectors and optional states, or include an external [FoldMason](https://github.com/steineggerlab/foldmason) alignment for a separate comparison. Supplying only `--foldmason` as an empirical source skips the globin download. The prefix identifies the corresponding `_aa.fa`, `_3di.fa` and `.nw` files. Supply `--source` to check these against the unaligned inputs. The imported alignment is a comparator. Its guide tree supplies no independent evolutionary truth.

```sh
PYTHONPATH=build/python python benchmarks/profiles.py --globins build/globins4.sto > build/profiles.tsv
PYTHONPATH=build/python python benchmarks/profiles.py --synthetic-only --simulations 10 --replicates 3
PYTHONPATH=build/python python benchmarks/profiles.py --globins build/globins4.sto \
  --foldmason build/msa --source build/db_aa.fa build/db_3di.fa --simulations 0
```

Pair precision divides exact shared residue pairs by all predicted pairs. Recall divides by all reference pairs. Counts pool projections over all unordered leaf pairs. For gap placement the corresponding events specify which row has a gap, the opposite residue index and the number of residues preceding the gap. This checks the exact boundary as well as whether a residue aligns to a gap.

For six simulated tips, generate a 64-site uniform amino acid root and one of two labelled binary tree shapes with randomly permuted tip names. On each branch delete each site with probability 0.045, replace a retained letter with a different letter with probability 0.16 and independently insert a fresh site after each position with probability 0.035. Only inherited site identifiers establish correspondence. The three disjoint family sets use seeds `719 + 3i`, `720 + 3i` and `721 + 3i` for training, validation and test indices starting at zero. No fitting occurs here. The generating process is a controlled stress test with single-site events.

`true_splits` measures the fraction of nontrivial unrooted generating splits recovered, only in simulations. For stability, compare each tree with reruns using random input permutations or circular eight-column block resamples of its own inferred alignment. Carry all precomputed tracks along with their residues. Skip empty resampled sequences and report valid replicate counts. The block analysis leaves contextual vectors frozen. These fractions measure repeatability conditional on a method, without estimating branch support. Three tips have no nontrivial unrooted split. Undefined ratios appear as `NA`.

Times cover the original single-thread alignment call, excluding generation, file loading, quality evaluation and resampling. Memory is the cumulative process peak including Python, where available. Feature payload counts one byte for each letter or state and four bytes per stored vector coordinate. Headers, sequence labels, temporary copies and additional tracks are excluded.

### Observations

With gap costs 3 and 1 and zero offset, every method recovered 692 of 827 structural residue pairs among 838 predicted pairs in the four globins, and 42 of 113 gap events among 91 predicted. No refinement improved the leaf score of 101. On a separate three-globin FoldMason comparison (`d1asha_`, `d1b0ba_`, `d1cg5a_` from the [Foldseek examples](https://github.com/steineggerlab/foldseek/tree/1eb9f2f/example)), refining the letter alignment raised the score from 16 to 18 while reducing shared pairs from 34 to 27 out of 401. With coordinate-derived 3Di the count rose from 143 to 181. FoldMason itself uses structural information, so this comparison cannot establish independent accuracy.

The following are pooled counts for ten test simulations with three replicates per perturbation, using Curupixá `ed2d5fa`, GCC 14.2 Release on an AMD EPYC 9V74 host. Time is the mean per test family. The full process including the empirical data and all 30 simulated families peaked at 16,736 KiB. All ten refinement rounds accepted a score increase. More shared pairs coincided with fewer recovered splits and gap events.

| Method | Shared / predicted pairs (7,710 reference) | Shared / predicted gaps (2,810 reference) | True splits | Block stability | Mean CPU / wall ms |
| --- | --- | --- | --- | --- | --- |
| Fixed guide | 3,387 / 8,569 | 260 / 1,092 | 27 / 30 | 0.911 | 2.45 / 2.45 |
| Greedy | 3,311 / 8,590 | 254 / 1,050 | 26 / 30 | 0.933 | 3.77 / 3.77 |
| Uncertain | 3,266 / 8,585 | 239 / 1,060 | 26 / 30 | 0.933 | 3.93 / 3.94 |
| Refined | 3,432 / 8,698 | 208 / 834 | 21 / 30 | 0.656 | 15.19 / 15.21 |

A separate kernel check used 28 strings of length 84 sampled with Python `Random(193).choices("ABCDEFG", k=84)`, followed by independent uniform coordinates on [−1, 1] from the same generator. Packing each new target reduced median CPU time over three greedy calls from 0.274 to 0.164 seconds for letters and 1.253 to 0.406 seconds for width 160, with matching sums of merge scores. The [independent tests](../tests/test_greedy.py) compare decisions and paths to exhaustive enumeration on short inputs. These small runs provide no scaling or generalisation guarantee.

## References

- [Hogeweg and Hesper (1984)](https://doi.org/10.1007/BF02257378) discuss the relationship between sequence alignment and tree construction.
- [Feng and Doolittle (1987)](https://doi.org/10.1007/BF02603120) describe progressive alignment for phylogenetic analysis. The occupancy weighting, similarity normalisation and merge decisions above specify this experiment.
- [Kabsch (1976)](https://doi.org/10.1107/S0567739476001873) derives the least-squares rotation between matched point sets. The recursive coordinate summaries here condition on progressive alignment paths.
- [Curupixá affine alignment](https://github.com/leomrtns/curupixa/blob/ed2d5fa/docs/affine.md), [dendrograms](https://github.com/leomrtns/curupixa/blob/ed2d5fa/include/curupixa/dendrogram.h) and [numerics](https://github.com/leomrtns/curupixa/blob/ed2d5fa/docs/numerics.md) define the shared dot kernels, average linkage and dense singular value decomposition.
