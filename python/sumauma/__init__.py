"""Alignment of symbol sequences and numerical representations."""

from itertools import combinations, islice
from typing import NamedTuple

from . import _native
def protein_matrix(model, distance, *, path=None):
    """Natural log odds from Curupixa or an explicit 20-state PAML file."""
    if path is None and model in ("jtt", "dayhoff"):
        from pathlib import Path
        packaged = Path(__file__).with_name("matrices") / (model.upper() + ".dat")
        if packaged.exists():
            path = str(packaged)
    from os import fspath
    return _native.protein_matrix(model, distance, None if path is None else fspath(path))



class Alignment(NamedTuple):
    """Optimal score and gapped rows, with optional matching 3Di rows."""

    score: float
    first: str | None
    second: str | None
    first_3di: str | None
    second_3di: str | None


class AlignmentPath(NamedTuple):
    """Zero-based half-open input spans and one operation per alignment column."""

    alignment: Alignment
    first_start: int
    first_end: int
    second_start: int
    second_end: int
    operations: str

    def pairs(self):
        """Yield zero-based pairs of source indices for matched columns."""
        i, j = self.first_start, self.second_start
        for op in self.operations:
            if op == "M":
                yield i, j
            if op != "I":
                i += 1
            if op != "D":
                j += 1


def _options(*, mode="global", matrix=None, match=2.0, mismatch=-1.0,
             gap_open=3.0, gap_extend=1.0, cosine_offset=0.0):
    return mode, matrix, match, mismatch, gap_open, gap_extend, cosine_offset


def align_path(first, second, *, three_di=None, embeddings=None, band=None, **options):
    """Like align, with coordinates and an M/D/I path consuming both/first/second.

    Pass None for both labels and embeddings=(x, y) for vector sequences
    without residue names. Use pairs() to recover matched indices.
    In local mode band=(lag, radius) restricts the search to diagonals
    within radius of lag, measured as second index minus first.
    """
    states_a = states_b = rows_a = rows_b = None
    if three_di is not None and embeddings is not None:
        raise ValueError("choose either three_di or embeddings")
    if three_di is not None:
        if isinstance(three_di, str):
            raise TypeError("three_di must be a pair of strings")
        states_a, states_b = three_di
        if not isinstance(states_a, str) or not isinstance(states_b, str):
            raise TypeError("three_di must be a pair of strings")
    if embeddings is not None:
        rows_a, rows_b = embeddings
        if rows_a is None or rows_b is None:
            raise ValueError("two embedding matrices are required")
    if band is not None:
        lag, radius = band
        band = lag, radius
    raw, *path = _native.align(first, second, states_a, states_b, rows_a, rows_b, _options(**options), band)
    return AlignmentPath(Alignment(*raw), *path)


def align(first, second, *, three_di=None, embeddings=None, band=None, mode="global", matrix=None,
          match=2.0, mismatch=-1.0, gap_open=3.0, gap_extend=1.0, cosine_offset=0.0):
    """Align two nonempty strings of ungapped ASCII letters.

    Choose global, local or semiglobal (fit first into second). Supply
    three_di=(states_a, states_b) to score states instead of residues.
    matrix=(alphabet, rows) replaces match and mismatch. Alternatively,
    embeddings=(rows_a, rows_b) scores nonzero vectors by cosine minus
    cosine_offset. A gap of length k costs gap_open + (k - 1) * gap_extend.
    """
    return align_path(first, second, three_di=three_di, embeddings=embeddings, band=band, mode=mode,
                      matrix=matrix, match=match, mismatch=mismatch, gap_open=gap_open,
                      gap_extend=gap_extend, cosine_offset=cosine_offset).alignment


def score_many(query, targets, *, vectors=False, **options):
    """Return scores in target order, without traceback.

    Pass strings (residues or states), or set vectors=True and provide a
    query matrix and an iterable of target matrices. Scoring options match
    align(). Stream targets in bounded groups to limit native copies.
    """
    if isinstance(targets, str):
        raise TypeError("expected an iterable of sequences, not a single string")
    settings = _options(**options)
    iterator = iter(targets)
    scores = []
    while True:
        group = tuple(islice(iterator, 16 if vectors else 1024))
        if group or not scores:
            scores.extend(_native.score_many(query, group, vectors, settings))
        if not group:
            return scores


class Merge(NamedTuple):
    """Child IDs, normalised similarity and path from children to parent."""

    left: int
    right: int
    score: float
    operations: str


class GreedyResult(NamedTuple):
    """Gapped leaves in input order and a rooted tree in merge order."""

    rows: tuple[str, ...]
    merges: tuple[Merge, ...]
    profiles: tuple[tuple[tuple[float, ...], ...], ...] | None

    def newick(self, names=None):
        """Return a Newick tree with quoted leaf names and no branch lengths."""
        n = len(self.rows)
        labels = list(map(str, range(n))) if names is None else list(names)
        if len(labels) != n or any(not isinstance(label, str) or not label or
                                   any(c in label for c in "\r\n\0") for label in labels):
            raise ValueError("provide one nonempty, single-line label per input")
        if len(set(labels)) != n:
            raise ValueError("tree labels must be distinct")
        # Iterative traversal avoids recursion and quadratic string copying
        # when repeatedly merging a singleton with a growing family.
        pending = [2 * n - 2]
        parts = []
        while pending:
            node = pending.pop()
            if isinstance(node, str):
                parts.append(node)
            elif node < n:
                parts.append("'" + labels[node].replace("'", "''") + "'")
            else:
                merge = self.merges[node - n]
                pending.extend((")", merge.right, ",", merge.left, "("))
        return "".join(parts) + ";"


def greedy(sequences, *, embeddings=None, gap_open=3, gap_extend=1, cosine_offset=0, keep_profiles=False):
    """Merge closest live profiles, rescoring each new parent against all survivors.

    Supply at least two labelled sequences. Column means include gaps as
    zero vectors. The tree represents merge order, without branch lengths.
    Set keep_profiles=True to retain parent means in merge order.
    """
    if isinstance(sequences, str):
        raise TypeError("provide an iterable of sequences")
    vectors = None if embeddings is None else tuple(embeddings)
    rows, merges, profiles = _native.greedy(tuple(sequences), vectors, gap_open, gap_extend,
                                            cosine_offset, keep_profiles)
    return GreedyResult(rows, tuple(Merge(*m) for m in merges), profiles)


class Peak(NamedTuple):
    """Lag j-i, overlapping length, raw sum of cosines and ranking score."""

    lag: int
    overlap: int
    cosine_sum: float
    score: float


def peaks(x, y, *, cosine_offset=0, minimum=1, separation=1, limit=5):
    """Rank diagonals by offset-corrected cosine sum divided by sqrt(overlap)."""
    return tuple(Peak(*p) for p in _native.peaks(x, y, cosine_offset, minimum, separation, limit))


def sketch(matrix, width, *, seed=0):
    """Project coordinates by signed hashing. Keep width and seed fixed across inputs."""
    if not 0 <= seed < 2**64:
        raise ValueError("seed must be an unsigned 64-bit integer")
    return _native.transform(matrix, False, width, 1, seed)


def align_fft(first, second, *, embeddings, radius=16, limit=3, minimum=1, separation=None, bridge=0,
              width=None, seed=0, peak_offset=0, cosine_offset=0, gap_open=3, gap_extend=1):
    """Return the best local path inside FFT-selected bands, a heuristic.

    Supply reusable matrices. Optional signed sketches affect proposal
    generation only. peak_offset centres the ungapped correlations.
    A positive bridge joins nearby peaks in a wider band so one path can
    cross an insertion. All paths use original coordinates and cosine_offset.
    """
    if radius < 0 or bridge < 0:
        raise ValueError("radius and bridge must be non-negative")
    x, y = embeddings
    if separation is None:
        separation = radius + 1
    u, v = (x, y) if width is None else (sketch(x, width, seed=seed), sketch(y, width, seed=seed))
    candidates = peaks(u, v, cosine_offset=peak_offset, minimum=minimum, limit=limit, separation=separation)
    # Bound the total span of each cluster. A chain of small changes must
    # not silently turn a narrow search into a full quadratic calculation.
    groups = []
    for p in sorted(candidates, key=lambda p: p.lag):
        if not groups or p.lag - groups[-1][0] > bridge:
            groups.append((p.lag, p.lag, p.score))
        else:
            left, _, best = groups[-1]
            groups[-1] = left, p.lag, max(best, p.score)
    groups.sort(key=lambda group: (-group[2], group[0]))
    bands = [((left + right) // 2, radius + (right - left + 1) // 2) for left, right, _ in groups]
    paths = (align_path(first, second, embeddings=(x, y), mode="local", band=band,
                        cosine_offset=cosine_offset, gap_open=gap_open, gap_extend=gap_extend)
             for band in bands)
    return max(paths, key=lambda path: path.alignment.score)


def fit_codebook(matrix, states=16, iterations=10):
    """Fit up to 256 spherical k-means centres to training rows."""
    return _native.transform(matrix, True, states, iterations, 0)


def quantise(matrix, centres):
    """Return one byte per row, indexed from zero in a shared codebook."""
    return _native.quantise(matrix, centres)


def align_codes(first, second, *, scores=None, **options):
    """Align two code strings (bytes). Return spans and path with unlabelled rows."""
    raw, *path = _native.align(None, None, None, None, None, None, _options(**options), None, (first, second, scores))
    return AlignmentPath(Alignment(*raw), *path)


_DAYHOFF = {letter: i for i, group in enumerate(("C", "AGPST", "DENQ", "HKR", "ILMV", "FWY"))
            for letter in group}


def dayhoff6(sequence):
    """Encode the 20 canonical amino acids as six groups, rejecting ambiguous letters."""
    if not isinstance(sequence, str) or not sequence or not sequence.isascii():
        raise ValueError("expected a nonempty ASCII protein sequence")
    try:
        return bytes(_DAYHOFF[c] for c in sequence.upper())
    except KeyError as exc:
        raise ValueError(f"non-canonical amino acid {exc.args[0]!r}") from None


def candidate_pairs(codes, *, k=5, sample=32, max_frequency=64, minimum=1, window=None):
    """Return (i, j, hits) sorted by indices for sequences sharing sampled byte k-mers.

    Count distinct exact matches, skipping keys found in more than
    max_frequency inputs. Hits are a filter for subsequent alignment.
    """
    if k < 1 or sample < 1 or max_frequency < 2 or minimum < 1:
        raise ValueError("expected positive k, sample, minimum and max_frequency >= 2")
    index = {}
    for i, data in enumerate(codes):
        words = (_native.kmers(data, k, sample) if window is None
                 else {data[j:j+k] for j in _native.minimisers(data, k, window)})
        for key in words:
            bucket = index.setdefault(key, [])
            # A single extra entry marks a key for exclusion. Compare the
            # actual byte strings so hash collisions never count as hits.
            if len(bucket) <= max_frequency:
                bucket.append(i)
    counts = {}
    for bucket in index.values():
        if len(bucket) <= max_frequency:
            for pair in combinations(bucket, 2):
                counts[pair] = counts.get(pair, 0) + 1
    return [(i, j, count) for (i, j), count in sorted(counts.items()) if count >= minimum]


class Projection(NamedTuple):
    """Query placed on reference columns, plus (boundary, start, end) insertions."""

    row: str
    insertions: tuple[tuple[int, int, int], ...]


def project(reference, query, **options):
    """Project one query onto fixed reference positions by global alignment.

    Keep insertions as half-open query intervals following a given number
    of reference residues. Sharing a boundary implies no correspondence
    between insertions in different queries.
    """
    path = align_path(reference, query, mode="global", **options)
    if path.alignment.first is None:
        raise ValueError("projection requires labelled sequences")
    row, insertions = [], []
    j = 0
    for op in path.operations:
        if op == "I":
            if insertions and insertions[-1][0] == len(row):
                insertions[-1] = (len(row), insertions[-1][1], j + 1)
            else:
                insertions.append((len(row), j, j + 1))
        else:
            row.append("-" if op == "D" else query[j])
        j += op != "D"
    return Projection("".join(row), tuple(insertions))

from .inference import GaussianInverse, posterior_linear_gaussian
