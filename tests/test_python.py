"""Check the public Python interface and the alignment path independently."""

from itertools import product
import math
import unittest

from sumauma import Alignment, align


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


def score(path, opening, extension):
    value = 0
    previous = None
    for x, y in path:
        if "-" in (x, y):
            value -= extension if previous == (x == "-") else opening
            previous = x == "-"
        else:
            value += 2 if x == y else -1
            previous = None
    return value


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
