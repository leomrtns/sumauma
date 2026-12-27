"""Check the public Python interface and the alignment path independently."""

from array import array
from itertools import combinations, product
import math
import unittest

from sumauma import Alignment, align, align_path, protein_matrix, score_many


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


if __name__ == "__main__":
    unittest.main()
