"""Check the public Python interface and the alignment path independently."""

from array import array
from itertools import combinations, product
import math
from random import Random
import unittest

from sumauma import (Alignment, align, align_codes, align_fft, align_path, candidate_pairs, dayhoff6,
                     fit_codebook, peaks, project, protein_matrix, quantise, score_many, sketch)


def paths(a, b, previous=None):
    """Enumerate every global alignment without opposite consecutive gaps."""
    if not a and not b:
        yield ()
    if a and b:
        for tail in paths(a[1:], b[1:]):
            yield ((a[0], b[0]),) + tail
    if a and previous != 1:
        for tail in paths(a[1:], b, 0):
            yield ((a[0], "-"),) + tail
    if b and previous != 0:
        for tail in paths(a, b[1:], 1):
            yield (("-", b[0]),) + tail


def score(path, opening, extension, matrix=None):
    value = 0
    previous = None
    for x, y in path:
        if "-" in (x, y):
            value -= extension if previous == (x == "-") else opening
            previous = x == "-"
        else:
            if matrix is None:
                value += 2 if x == y else -1
            else:
                alphabet, table = matrix
                value += table[alphabet.index(x)][alphabet.index(y)]
            previous = None
    return value


def segments(a, b, mode):
    """Enumerate legal half-open intervals and the path within each pair."""
    if mode == "local":
        yield 0, 0, 0, 0, ()
        for i, end_i in combinations(range(len(a) + 1), 2):
            for j, end_j in combinations(range(len(b) + 1), 2):
                for path in paths(a[i:end_i], b[j:end_j]):
                    yield i, end_i, j, end_j, path
    else:
        # Trim only after enumerating full paths. A clipped overhang cannot
        # abut a gap in the opposite row, even though the overhang is free.
        for path in paths(a, b):
            start, stop = 0, len(path)
            while path[start][0] == "-":
                start += 1
            while path[stop - 1][0] == "-":
                stop -= 1
            yield 0, len(a), start, len(b) - (len(path) - stop), path[start:stop]


class TestAlignment(unittest.TestCase):
    def test_exhaustive(self):
        words = ["".join(p) for n in range(1, 5) for p in product("AC", repeat=n)]
        for a, b in product(words, repeat=2):
            candidates = set(paths(a, b))
            for opening, extension in [(3, 1), (0, 0), (0.5, 2), (2, 0)]:
                result = align(a, b, gap_open=opening, gap_extend=extension)
                path = tuple(zip(result.first, result.second, strict=True))
                self.assertIn(path, candidates)
                best = max(score(p, opening, extension) for p in candidates)
                self.assertEqual(result.score, best, (a, b, opening, extension))
                self.assertEqual(score(path, opening, extension), best)

    def test_segment_paths_and_batch_scores(self):
        words = ["".join(p) for n in range(1, 4) for p in product("AC", repeat=n)]
        words += ["ACCA", "CAAC", "AACAC"]
        asymmetric = ("CA", [[3, -5], [0.5, 2]])
        for mode, matrix, (opening, extension) in product(
                ("local", "semiglobal"), (None, asymmetric), ((3, 1), (0.5, 2), (0, 0))):
            options = dict(mode=mode, matrix=matrix, gap_open=opening, gap_extend=extension)
            for a in words:
                scores = score_many(a, words, **options)
                for b, batch_score in zip(words, scores, strict=True):
                    with self.subTest(a=a, b=b, **options):
                        candidates = set(segments(a, b, mode))
                        best = max(score(p, opening, extension, matrix) for *_, p in candidates)
                        self.assertEqual(batch_score, best)
                        result = align_path(a, b, **options)
                        rows = result.alignment
                        path = tuple(zip(rows.first, rows.second, strict=True))
                        self.assertIn((result.first_start, result.first_end, result.second_start,
                                       result.second_end, path), candidates)
                        operations = "".join("I" if x == "-" else "D" if y == "-" else "M" for x, y in path)
                        self.assertEqual(result.operations, operations)
                        self.assertEqual(rows.score, best)
                        self.assertEqual(score(path, opening, extension, matrix), best)
                        if mode == "local" and best == 0:
                            self.assertEqual(path, ())

    def test_states_and_ties(self):
        self.assertEqual(align("MKT", "MT", three_di=("acd", "ac")),
                         Alignment(1, "MKT", "MT-", "acd", "ac-"))
        self.assertEqual(align("AA", "A").second, "-A")
        self.assertEqual(align("A", "B", mismatch=-10, gap_open=0).score, -10)

    def test_cosine(self):
        x = [[1, 0], [0, 2], [-1, 0]]
        y = [[3, 0], [0, 4]]
        self.assertEqual(align("MKT", "MT", embeddings=(x, y), gap_open=0.5),
                         Alignment(1.5, "MKT", "MT-", None, None))
        self.assertAlmostEqual(align("A", "B", embeddings=([[3, 4]], [[1, 0]])).score, 0.6)
        self.assertEqual(align("A", "A", embeddings=([[1]], [[-1]])).score, -1)

    def test_generic_vectors(self):
        # Exercise a full block of eight lanes and an incomplete block.
        x = [[2, 0, 0], [0, 1, 0], [0, 0, -1]]
        y = [[-1, 0, 0]] * 7 + x + [[0, -1, 0]]
        for fmt in ("f", "d"):
            buf = memoryview(array(fmt, sum(y, []))).cast("B").cast(fmt, (11, 3))
            for mode in ("global", "local", "semiglobal"):
                result = align_path(None, None, embeddings=(x, buf), mode=mode, cosine_offset=0.25)
                self.assertEqual(list(result.pairs()), [(0, 7), (1, 8), (2, 9)])
                self.assertIsNone(result.alignment.first)
                expected = 2.25 if mode != "global" else 2.25 - 9 - 3
                self.assertEqual(result.alignment.score, expected)
                self.assertEqual(score_many(x, [buf, y] * 10, vectors=True, mode=mode, cosine_offset=0.25),
                                 [expected] * 20)

    def test_scoring_options(self):
        custom = ("dc", [[4, 1], [-3, 2]])
        self.assertEqual(align("A", "T", three_di=("D", "c"), matrix=custom).score, 1)
        self.assertEqual(score_many("C", ["d"] * 1025, matrix=custom), [-3] * 1025)
        self.assertEqual(score_many("A", []), [])
        self.assertEqual(align_path("A", "C", mode="local").operations, "")
        try:
            alphabet, table = protein_matrix("lg", 0.5)
        except NotImplementedError:
            return
        self.assertEqual(len(alphabet), 20)
        self.assertEqual(align("A", "R", matrix=(alphabet, table)).score, table[0][1])
        with self.assertRaises(ValueError):
            align("X", "M", matrix=(alphabet, table))

    def test_invalid_modes(self):
        for bad in [("AC", [[1, 0]]), ("Aa", [[1, 2], [1, 2]]), ("AG", [[1, 2], [1, 2]]),
                    ("AC", [[1, math.inf], [0, 1]]), ("AC", None)]:
            with self.assertRaises(ValueError):
                score_many("A", ["C"], matrix=bad)
        with self.assertRaises(TypeError):
            align("A", "A", matrix="lg")
        for options in (dict(mode="unknown"), dict(cosine_offset=0.1)):
            with self.assertRaises(ValueError):
                align("A", "A", **options)
        with self.assertRaises(ValueError):
            align_path(None, "A", embeddings=([[1]], [[2]]))
        with self.assertRaises(ValueError):
            score_many([[1]], [[[2]]], vectors=True, matrix=("A", [[1]]))
        with self.assertRaises(ValueError):
            score_many("A", ["A", "X\0Y"])

    def test_invalid(self):
        for bad in ["", "-", "a b", "1", "A\0B", "é"]:
            with self.assertRaises(ValueError):
                align(bad, "A")
        for kwargs in [dict(gap_open=-1), dict(gap_extend=math.inf), dict(match=math.nan),
                       dict(three_di=("A", "AB")), dict(three_di=("A", "A"), embeddings=([], []))]:
            with self.assertRaises(ValueError):
                align("A", "A", **kwargs)
        for bad in [[], [[]], [[1, 2]], [[0]], [[math.inf]], [[math.nan]], [[1], [2]]]:
            with self.assertRaises(ValueError):
                align("A", "B", embeddings=([[1]], bad))
        with self.assertRaises(ValueError):
            align("AA", "B", embeddings=([[1], [1, 2]], [[1]]))
        with self.assertRaises(TypeError):
            align("A", "B", embeddings=([[1]], [[None]]))


class TestFeatures(unittest.TestCase):
    def test_fft_every_lag(self):
        rng = Random(19)
        for m, n, d in ((1, 1, 1), (1, 8, 2), (7, 2, 4), (13, 9, 5), (9, 17, 32)):
            x, y = ([[rng.uniform(-1, 1) for _ in range(d)] for _ in range(length)] for length in (m, n))
            result = peaks(x, y, limit=m + n, cosine_offset=0.17)
            self.assertEqual(sorted(p.lag for p in result), list(range(1 - m, n)))
            self.assertEqual(list(result), sorted(result, key=lambda p: -p.score))
            for p in result:
                # Direct summation over the true overlap, without circular wrap.
                pairs = [(a, y[i + p.lag]) for i, a in enumerate(x) if 0 <= i + p.lag < n]
                total = sum(sum(a * b for a, b in zip(u, v)) / (math.hypot(*u) * math.hypot(*v)) for u, v in pairs)
                self.assertEqual(p.overlap, len(pairs))
                self.assertAlmostEqual(p.cosine_sum, total, places=11)
                self.assertAlmostEqual(p.score, (total - 0.17 * len(pairs)) / math.sqrt(len(pairs)), places=11)
        for p in peaks([[1]] * 8, [[1]] * 8, limit=15, cosine_offset=1):
            self.assertLessEqual(p.score, 0)

    def test_fft_bands(self):
        x = [[1, 0], [0, 1], [-1, 0]] * 6
        y = [[0, -1]] * 11 + x + [[0, -1]] * 4 + x
        found = peaks(x, y, minimum=len(x), limit=2, separation=8)
        self.assertEqual({p.lag for p in found}, {11, 33})
        for a, b in ((x, y), (y, x)):
            expected = align_path(None, None, embeddings=(a, b), mode="local", cosine_offset=0.5)
            result = align_fft(None, None, embeddings=(a, b), radius=0, minimum=len(x), cosine_offset=0.5)
            self.assertEqual(result.alignment.score, expected.alignment.score)
            self.assertEqual(result.operations, "M" * len(x))
            self.assertIn(abs(result.second_start - result.first_start), (11, 33))
            self.assertEqual(align_path(None, None, embeddings=(a, b), mode="local", band=(0, len(y)),
                                        cosine_offset=0.5), expected)

    def test_bridge(self):
        # The exact path follows two diagonals separated by a long insertion.
        source = [[float(i == j) for i in range(40)] for j in range(40)]
        target = source[:20] + [[-1] * 40] * 10 + source[20:]
        opts = dict(embeddings=(source, target), gap_open=1, gap_extend=0.25)
        expected = align_path(None, None, mode="local", **opts)
        self.assertEqual(expected.operations, "M" * 20 + "I" * 10 + "M" * 20)
        self.assertLess(align_fft(None, None, radius=1, limit=2, **opts).alignment.score, expected.alignment.score)
        self.assertEqual(align_fft(None, None, radius=1, limit=2, bridge=10, **opts), expected)

    def test_exhaustive_band_paths(self):
        def inside(segment, lag, radius):
            i, _, j, _, path = segment
            for x, y in path:
                i += x != "-"
                j += y != "-"
                if abs(j - i - lag) > radius:
                    return False
            return True

        for a, b in product(("A", "AG", "GAA", "AGAG"), repeat=2):
            all_paths = list(segments(a, b, "local"))
            for lag, radius in product(range(1 - len(a), len(b)), range(3)):
                legal = [s for s in all_paths if inside(s, lag, radius)]
                for opening, extension in ((0, 0), (0.25, 0.5), (3, 1)):
                    best = max(score(s[-1], opening, extension) for s in legal)
                    r = align_path(a, b, mode="local", band=(lag, radius), gap_open=opening, gap_extend=extension)
                    path = tuple(zip(r.alignment.first, r.alignment.second, strict=True))
                    self.assertIn((r.first_start, r.first_end, r.second_start, r.second_end, path), legal)
                    self.assertEqual(score(path, opening, extension), best)
                    self.assertEqual(r.alignment.score, best)

    def test_codebook(self):
        rows = [[1, 0], [0, 1], [1e-310, 0], [0, 1e300], [1, 0.1], [0.1, 1]]
        centres = fit_codebook(rows, 2)
        self.assertEqual(quantise(rows, centres), bytes([0, 1] * 3))
        self.assertEqual(centres, fit_codebook(rows, 2))
        for centre in centres:
            self.assertAlmostEqual(math.hypot(*centre), 1)
        self.assertEqual(quantise([[1, 1]], [[1, 0], [0, 1]]), bytes([0]))
        self.assertEqual(fit_codebook([[1], [-1]], 1), ((1.0,),))
        projected = sketch(rows, 1, seed=8)
        self.assertEqual(projected, sketch(rows, 1, seed=8))
        self.assertTrue(all(abs(r[0]) == 1 for r in projected))
        for mode in ("global", "local", "semiglobal"):
            path = align_codes(bytes([0, 255, 0]), bytes([255, 0]), mode=mode)
            ref = align_path("ABA", "BA", mode=mode)
            self.assertEqual((path.alignment.score, path[1:]), (ref.alignment.score, ref[1:]))
            self.assertIsNone(path.alignment.first)

    def test_candidates(self):
        self.assertEqual(dayhoff6("caDhLF"), bytes(range(6)))
        codes = [b"ABABAB", b"ABAC", b"AC", b"XAB", b"A"]
        self.assertEqual(candidate_pairs(codes, k=2), [(0, 1, 2), (0, 3, 1), (1, 2, 1), (1, 3, 1)])
        self.assertEqual(candidate_pairs(codes, k=2, minimum=2), [(0, 1, 2)])
        self.assertEqual(candidate_pairs(codes, k=2, max_frequency=2), [(0, 1, 1), (1, 2, 1)])
        self.assertEqual(candidate_pairs([bytes(range(256))] * 2, k=2, sample=4), [(0, 1, 4)])

    def test_projection(self):
        self.assertEqual(project("AC", "tAGGCa", gap_open=1, gap_extend=0.25),
                         ("AC", ((0, 0, 1), (1, 2, 4), (2, 5, 6))))
        self.assertEqual(project("ACD", "AD"), ("A-D", ()))

    def test_errors(self):
        bad = [[1], [0]]
        for call in [lambda: peaks(bad, [[1]]), lambda: peaks([[1]], [[1]], minimum=2),
                     lambda: peaks([[1]], [[1]], separation=0), lambda: fit_codebook(bad, 0),
                     lambda: fit_codebook([[1]] * 257, 257), lambda: quantise([[1]], [[1, 2]]),
                     lambda: sketch([[1]], 2), lambda: align_codes(b"", b"a"),
                     lambda: align_codes(b"A", b"A", matrix=("A", [[1]])), lambda: dayhoff6("AX"),
                     lambda: align("A", "B", band=(0, 1)), lambda: align("A", "B", mode="local", band=(1, 0)),
                     lambda: align("A", "B", mode="local", band=(0, -1))]:
            with self.assertRaises(ValueError):
                call()


if __name__ == "__main__":
    unittest.main()
