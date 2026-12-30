# Local context, FFT and candidate retrieval

Full local alignment of two vector sequences evaluates every pair of positions. For long sequences, use the fast Fourier transform (FFT) to find promising offsets and restrict the search to those regions. Alternatively, convert each vector into a discrete state and align the states. For many sequences, shared short words can first identify a smaller set of pairs to examine.

These are independent experiments. The unrestricted [pairwise engine](alignment.md) remains available as a control. The [globin example](alignment.md#local-comparisons) compares paths on real sequences. The [benchmark](../benchmarks/benchmark.py) with `--features` measures time and path retention on synthetic data with known insertions.

## Find offsets

Supply two nonempty matrices of finite, nonzero vectors of the same width. Use a shared feature space, model, layer and preprocessing. Neither the [Python package](README.md#python-build) nor the C engine needs a model runtime to work with [stored matrices](store.md).

```python
from sumauma import align_fft, align_path, peaks

x = [[1, 0], [0, 1], [-1, 0]]
y = [[0, -1], [0, -1]] + x
peak = peaks(x, y, minimum=3, limit=1)[0]
assert (peak.lag, peak.overlap) == (2, 3)
full = align_path(None, None, embeddings=(x, y), mode="local")
band = align_path(None, None, embeddings=(x, y), mode="local", band=(peak.lag, 0))
fast = align_fft(None, None, embeddings=(x, y), minimum=3, radius=0, limit=1)
assert full == band == fast
assert list(fast.pairs()) == [(0, 2), (1, 3), (2, 4)]
```

For a quick check on the [ESM-2 example](models.md), run `build/sumauma peaks build/globins.sma HBB_HUMAN HBA_HUMAN`. The CLI prints up to five rows of tab-separated values with the same defaults as `peaks(x, y)`.

At lag `k`, pair position `i` in the first input with `i + k` in the second wherever both exist. A positive lag skips leading positions of the second sequence. For lengths `m` and `n`, the lags run from `1 − m` to `n − 1`. Each returned peak has four fields.

| Field | Meaning |
| --- | --- |
| `lag` | Signed offset in input positions |
| `overlap` | Number of pairs on this diagonal |
| `cosine_sum` | Sum of the row cosines over those pairs |
| `score` | `(cosine_sum − cosine_offset × overlap) / sqrt(overlap)` |

The square-root divisor reduces the preference of an unscaled sum for long overlaps. Scores have no significance calibration. A large positive offset can favour short overlaps if most cosines are small. Choose a minimum overlap that respects the shortest region of interest.

`peaks` takes `minimum=1` overlapping positions, `separation=1` position between selected lags, `limit=5` results and `cosine_offset=0`. All three counts must be positive. The minimum cannot exceed the shorter length. Rank eligible lags by decreasing score, then decreasing overlap and increasing lag. Accept a lag only if it is sufficiently distant from every previous selection. Round-off can change the order of near ties.

The C kernel normalises each row and uses [Curupixá cross-correlation](https://github.com/leomrtns/curupixa/blob/main/docs/transforms.md#lag-scores-and-convolution). Short inputs use direct sums. Otherwise, zero padding to a power of two `N ≥ m + n − 1` keeps both ends separate. Summing the product of the conjugated first spectrum and the second spectrum across coordinates before one inverse FFT computes all non-circular dot-product sums. For width `d`, the FFT path takes `O(d N log N)` time including ranking, with `O((m+n)d + N)` scratch space.

## Search bands

`align_path(..., mode="local", band=(lag, radius))` visits cells where `abs((j − i) − lag) ≤ radius`. The centre must intersect the matrix. Radius zero allows only an ungapped segment. The returned optimum is exact within this band. Its score cannot exceed the unrestricted optimum. A band of width `w = 2 × radius + 1` needs at most `(m+1) × min(w, n+1)` traceback bytes plus linear input and score buffers. Computing the vector scores costs `O((m+n)d + m min(w,n) d)` time. Wide bands or many proposals can cost more than one unrestricted search.

`align_fft(a, b, embeddings=(x, y))` combines proposal and local alignment. Pass two strings or two `None` labels and reusable input matrices. Each band is scored on the original vectors. The return value is an [AlignmentPath](alignment.md#python). The best path can be missed if the proposals exclude part of it.

- `radius=16`, `limit=3` and `minimum=1` control the bands. By default `separation` is one greater than the radius. `peak_offset=0` centres the FFT sums independently of the local substitution penalty `cosine_offset=0`. Gap costs default to 3 and 1.
- `width=None` uses all coordinates for the FFT. With a smaller width, `sketch(matrix, width, seed=0)` maps each original coordinate to a signed bucket using the same seeded hash for every residue. It normalises before and after accumulation in linear time. Using the same seed and width is essential. Projection changes the proposed lags and can fail if coordinates cancel to zero. Use a different seed or omit projection in that case.
- `bridge=0` searches separate bands. With a positive value, group peaks in increasing lag order while the difference from the first lag in a group stays within `bridge`. Use the midpoint rounded down and expand the radius by half the span rounded up. This lets one path cross between two offsets separated by an indel. Equal path scores favour the group with the strongest peak, then the leftmost group.

For example, `align_fft(None, None, embeddings=(x, y), width=16, radius=16, bridge=128)` requires at least 16 coordinates. It can accommodate two strong diagonals 96 positions apart. No choice of band permits rearranged blocks to change order.

## Learn local context

A residue can have different neighbours in two domains of the same protein. Choose the evolutionary unit before computing its windows. A gene may produce several isoforms and an isoform may contain domains with different histories. `Unit` keeps the parent protein, a unique observation ID and a family label. Gene, isoform and domain IDs are separate annotations. Give a domain interval as zero-based `[start, end)` in that ungapped protein. Subintervals require `domain_id`. For a whole protein, omit the interval. No transcript selection, domain detection or orthology assignment is implicit.

```python
from sumauma import align_codes
from sumauma.context import Unit, fit_context

a = Unit("a", "training", "ACDWAC", gene_id="gene1", isoform_id="p1")
b = Unit("b", "training", "ACDWDC", gene_id="gene2", isoform_id="p2")
matches = [(i, i) for i in range(6)]
model = fit_context([a, b], radius=1, rank=3, states=4, pairs=[("a", "b", matches)])

x = model.transform(Unit("x", "held", "QQDWACRR", domain_id="d1", start=2, end=6))
y = model.transform(Unit("y", "held", "DWDC"))
path = align_codes(x.codes, y.codes, scores=model.scores)
parent_pairs = [(i + x.unit.start, j + y.unit.start) for i, j in path.pairs()]
assert x.unit.residues == "DWAC" and len(x.vectors) == len(x.codes) == 4
```

Use `representation="residues"` by default, `"three_di"` for state letters or `"vectors"` for a numerical matrix. Supply optional tracks as `Unit(..., three_di=text, source=...)` or `Unit(..., vectors=rows, source=...)`. Each track spans the complete protein. Give one consistent source across training and evaluation, including model revision, layer and preprocessing where applicable. Distinguish coordinate-derived 3Di from predicted states. A source is a caller-provided label. A model with long-range context may already have used residues beyond the interval.

The first two representations use one-hot A–Z indicators, ignoring case. Ambiguity letters have their own indicators. Vector columns retain the supplied scale and order. `context_windows(rows, radius=1)` concatenates feature rows in order, from the left neighbour through the centre to the right neighbour. Windows are computed separately on each sliced unit. Missing neighbours give zero blocks. Radius zero keeps only the central row. For input width `d` and radius `h`, each expanded row has width `p = (2h + 1)d`. Even small radii can make large embeddings expensive.

`fit_context` fits one [principal component analysis (PCA)](https://github.com/leomrtns/curupixa/blob/main/docs/reduction.md#principal-components) on the pooled training windows, then [spherical k-means](#discretise-vectors) on their projections. Every position has equal weight. Defaults are rank 4, 8 states and 10 passes. With `n` training positions, choose rank `r ≤ min(n−1, p)` with positive retained variance. Zero projected vectors have no cosine direction and fail encoding. Fitting uses `O(np)` scratch and `O(np min(n,p))` work per decomposition sweep. Transforming `m` positions costs `O(mpr)` before quantisation. `model.transform(unit)` returns the original unit, projected vectors and one byte per position. Keep the same fitted model throughout a comparison. The in-memory basis retains training centring and axis orientation. Save the ordered training inputs and settings to reproduce a fit.

Evaluation rejects shared training unit, family, gene or isoform identifiers, recorded by namespace in `model.training_ids`. Use globally consistent IDs and group related families more broadly before fitting where needed. This check cannot identify unlabelled relatives or overlap with a pretrained encoder. Projected rows can go directly to the [profile aligner](greedy.md) alongside `unit.residues`. Decide separately whether repeated isoforms, paralogues or repeated domains represent independent observations in the intended tree.

### Learn state scores

By default `model.scores` is `None`. Supply reference pairs as `(left_unit_id, right_unit_id, matches)` within training families. Each match supplies strictly increasing, zero-based residue indices relative to each unit, omitting gaps. Supply only independently supported correspondences. Each pair of positions adds one observation. Repeated pairs and overrepresented families receive additional weight. Reusing the resulting optimum as a reference would bias evaluation.

`pair_scores(first, second, states, pseudocount=0.5)` also accepts two equal-length strings of already paired bytes. Curupixá divides each observation equally between its two orientations, adds a positive pseudocount per ordered cell and normalises to a joint distribution `q`. Cell `i,j` receives `ln(q[i,j] / (q[i,·] q[·,j]))`, in nats relative to independent sampling with the same marginal frequencies. For `L` observations and `s` states the cost is `O(L + s²)` with `O(s²)` storage. These odds describe the supplied training mixture. Overlapping windows introduce dependence and the summed score has no automatic distance or significance interpretation.

## Discretise vectors

Learn one codebook on training rows and freeze it for all sequences being compared. Save its ordered centres, training provenance and the model settings with the experiment. Numeric state labels carry no order or evolutionary interpretation.

```python
from sumauma import align_codes, fit_codebook, quantise

training = [[1, 0], [0, 1], [-1, 0], [0, -1]]
centres = fit_codebook(training, states=4, iterations=10)
a = quantise([[2, 0], [0, 2], [-2, 0]], centres)
b = quantise([[3, 0], [-4, 0]], centres)
path = align_codes(a, b, gap_open=0.5)
assert path.operations == "MDM"
```

`fit_codebook` uses [Curupixá spherical Lloyd iterations](https://github.com/leomrtns/curupixa/blob/main/docs/centroids.md). Start at the first unit row and repeatedly select the row least similar to its nearest centre. Assign rows by maximum cosine, breaking ties at the lowest index. Replace each centre with the normalised sum of its assigned unit rows. Empty clusters and exact cancellations preserve the previous centre. Stop on stable assignments or after the iteration limit. The defaults are 16 states and 10 iterations. Use 1 to 256 states, at most the number of training rows, and at least one iteration. Repeated directions can give duplicate centres. Training order matters. For `s` states, `t` iterations and `r` rows, cost is `O((t+1) r s d)` time and `O((r+s)d)` space.

`quantise` assigns each row to its nearest centre in `O(s d)` time and returns a byte string. Zero is a valid state. `align_codes` uses exact byte equality by default, standard affine penalties and any [pairwise mode](alignment.md#choosing-an-objective). It returns spans and operations without gapped labels. Use `match` and `mismatch` to choose a score scale or pass `scores` as a finite square table of width 1 to 256 indexed directly by the bytes. Letter-labelled matrices and vector offsets are unsupported. Encoding removes the coordinate loop from the dynamic programme, while full traceback still needs quadratic space. A small change near a cluster boundary can change an entire path.

## Screen candidates

```python
from sumauma import candidate_pairs, dayhoff6

sequences = ["ACDLFG", "ACDLFG", "VVVVVV"]
codes = [dayhoff6(s) for s in sequences]
assert candidate_pairs(codes, k=3) == [(0, 1, 4)]
```

Use byte strings from `quantise`, case-normalised ASCII letters or `dayhoff6`. The six groups in code order are C, AGPST, DENQ, HKR, ILMV and FWY. The reduced alphabet ignores case and rejects ambiguous or non-canonical letters. It increases the chance of a shared word and can produce many additional candidates.

For each input, `candidate_pairs(codes, k=5, sample=32, max_frequency=64, minimum=1)` takes up to `sample` distinct length-`k` words with the smallest mixed rolling hashes. A short sequence contributes no words. Equal hashes are checked against the actual bytes. The Python inverted index discards words occurring in more than `max_frequency` sequences. The output lists `(i, j, shared)` in ascending input index order, with `i < j` and at least `minimum` distinct shared sampled words.

With `window=w`, use the leftmost minimum mixed hash of every complete window of `w` consecutive words. This replaces the whole-sequence sample and ignores its size. `minimisers(data, k, window)` in `sumauma.context` returns zero-based positions each time the selected offset changes. Repeated words can recur at different offsets. The index counts each distinct word once per input. The selector costs amortised constant time per position and `O(w)` scratch, with up to linear output. Two identical blocks of at least `k + w − 1` bytes share a selected word before frequency filtering.

Sorting the windows of one sequence for the whole-sequence sample costs `O(m log m)` time and `O(m)` storage, plus byte verification for equal hashes. The index needs at most one entry per sampled word per sequence. A retained word in `f` sequences generates `f(f−1)/2` pair updates. Distinct candidate storage can be quadratic. Sampling and filtering can lose homologues. Verify candidates with alignments and independent evidence. The [greedy aligner](greedy.md) deliberately scores all live pairs and does not apply this filter.

### Short shared segments

This small CPU experiment embeds an identical 14-letter segment between two independent flanks. Training uses four other sequences. Each positive pair shares at least 12 identical interior radius-one windows. With five-letter words and a minimiser window of eight, that is just enough for one complete window. The constructed example tests coverage of a short segment. It gives no estimate of sensitivity after divergence.

```python
from random import Random
from sumauma import candidate_pairs, dayhoff6
from sumauma.context import Unit, fit_context

rng = Random(32)

def letters(n):
    return "".join(rng.choices("ARNDCQEGHILKMFPSTWYV", k=n))

training = [Unit(f"train{i}", f"T{i}", letters(128)) for i in range(4)]
model = fit_context(training, radius=1, rank=8, states=16)
units = []
for i in range(32):
    domain = letters(14)
    for j in range(2):
        units.append(Unit(f"{i}.{j}", f"F{i}", letters(57) + domain + letters(57)))

for encode in (lambda u: u.sequence.encode(), lambda u: dayhoff6(u.sequence),
               lambda u: model.transform(u).codes):
    codes = [encode(u) for u in units]
    for settings in (dict(sample=8), dict(window=8)):
        hits = candidate_pairs(codes, k=5, **settings)
        recovered = sum(units[i].family_id == units[j].family_id for i, j, _ in hits)
        print(32 - recovered, 2016 - len(hits))
```

The two reported counts are missed planted pairs out of 32 and full comparisons avoided out of 2,016. The two selectors may retain different numbers of index entries.

| Representation | Sample of 8, missed / avoided | Window of 8, missed / avoided |
| --- | --- | --- |
| Letters | 19 / 2,003 | 0 / 1,983 |
| Dayhoff6 | 18 / 1,594 | 0 / 1,116 |
| Context codes | 18 / 1,953 | 0 / 1,785 |

The extra candidates for reduced alphabets include chance matches. Neither representation changes the exhaustive [greedy search](greedy.md) by default. For real comparisons, tune operating points on separate calibration families and include costs of fitting, encoding and verifying candidates.

## C API

Include [sumauma/features.h](../include/sumauma/features.h) and link [the C library](README.md#linking-from-c). Pass borrowed row-major double matrices. Allocate the output separately and ignore it on failure.

| Call | Output to allocate |
| --- | --- |
| `sumauma_peaks` | `capacity` peak records and a count |
| `sumauma_sketch` | `rows × width` doubles |
| `sumauma_fit_codebook` | `states × columns` doubles |
| `sumauma_quantise` | One byte per row |
| `sumauma_context_windows` | `rows × (2 × radius + 1) × columns` doubles |
| `sumauma_pair_scores` | `states × states` doubles |
| `sumauma_minimisers` | `length` offsets and a count |
| `sumauma_kmers` | `capacity` offsets into the input byte string and a count |

For PCA, fit a `crpx_pca_reference` with `crpx_pca_reference_new`, call `crpx_pca_transform` with matching window widths and free the basis with `crpx_pca_reference_free`. See the [upstream C example](https://github.com/leomrtns/curupixa/blob/main/docs/reduction.md#principal-components). To score raw codes with a learned table, pass `options.matrix = (sumauma_matrix){NULL, scores, states}`.

Use [sumauma_align_band and sumauma_align_codes](../include/sumauma/alignment.h) with a workspace. Pass local options explicitly for the band search. Free successful paths with `sumauma_alignment_free`. See the [native tests](../tests/test_alignment.c) for complete calls. Invalid inputs, overflow and allocation failures follow the [alignment status conventions](alignment.md#c-api). Zero projections give `CRPX_ERROR_NUMERIC`. Python raises `ValueError` for numerical and shape failures.

## References

- [Jolliffe and Cadima (2016)](https://doi.org/10.1098/rsta.2015.0202) review PCA and the role of feature scaling.
- [Henikoff and Henikoff (1992)](https://doi.org/10.1073/pnas.89.22.10915) derive substitution scores from observed residue pairs. Here observations are learned states, with no sequence clustering or rounding.
- [Roberts et al. (2004)](https://doi.org/10.1093/bioinformatics/bth408) describe using minimisers to retain local word matches.
- [Katoh et al. (2002)](https://doi.org/10.1093/nar/gkf436) use FFT correlation to locate candidate homologous regions in MAFFT. Here the features are arbitrary vectors and the proposals restrict local dynamic programming.
- [Dhillon and Modha (2001)](https://doi.org/10.1023/A:1007612920971) describe spherical k-means with cosine similarity.
- [Steinegger and Söding (2017)](https://doi.org/10.1038/nbt.3988) describe MMseqs2 and [their 2018 paper](https://doi.org/10.1038/s41467-018-04964-5) describes Linclust. Reduced alphabets and sampled words motivate this filter. Its sorting, verification and frequency rules are specific to Sumaúma.
