"""Independent checks of training boundaries, scores and candidate words."""

from dataclasses import replace
from math import dist, log, sqrt
from random import Random
import unittest

from sumauma import _native, align_codes, align_path, candidate_pairs, peaks
from sumauma.context import Unit, context_windows, fit_context, minimisers, pair_scores


class ContextTests(unittest.TestCase):
    def setUp(self):
        self.a = Unit("left", "train", "ACDWAC", gene_id="g1", isoform_id="p1")
        self.b = Unit("right", "train", "ACDWDC")
        self.query = Unit("q", "test", "QQDWACRR", start=2, end=6, domain_id="D1")
        self.pairs = [("left", "right", [(i, i) for i in range(6)])]

    def test_windows_and_projection(self):
        rows = [(1, 2), (3, 4)]
        self.assertEqual(context_windows(rows, 2),
                         ((0, 0, 0, 0, 1, 2, 3, 4, 0, 0), (0, 0, 1, 2, 3, 4, 0, 0, 0, 0)))
        # PCA centres on the training mean (4, 3), even when the query
        # consists of one point. Its leading axis is horizontal up to sign.
        train = Unit("t", "train", "AAAA", vectors=[[6, 3], [2, 3], [4, 4], [4, 2]], source="features-v1")
        model = fit_context([train], representation="vectors", radius=0, rank=2, states=2)
        point = Unit("x", "held", "A", vectors=[[7, 5]], source=train.source)
        row, = model.transform(point).vectors
        mean, operator = _native.basis_parameters(model._basis)
        self.assertEqual(mean, (4, 3))
        for m, coefficients, truth in zip(mean, operator, point.vectors[0], strict=True):
            self.assertAlmostEqual(m + sum(a * b for a, b in zip(row, coefficients, strict=True)), truth)
        self.assertAlmostEqual(abs(row[0]), 3)
        self.assertAlmostEqual(abs(row[1]), 2)
        second = model.transform(replace(point, vectors=[[4, 6]])).vectors[0]
        self.assertAlmostEqual(dist(row, second), sqrt(10))
        for invalid in (replace(point, source="other"), replace(point, vectors=[[2]])):
            with self.assertRaises(ValueError):
                model.transform(invalid)

    def test_domain_and_groups(self):
        model = fit_context([self.a, self.b], states=4, rank=3, pairs=self.pairs)
        result = model.transform(self.query)
        self.assertEqual(result.unit.residues, "DWAC")
        self.assertEqual(result.unit.start, 2)
        self.assertEqual(len(result.codes), 4)
        self.assertEqual(len(result.vectors[0]), 3)
        # Changing either flank must leave all windows unchanged.
        other = model.transform(replace(self.query, sequence="FFDWACSS"))
        self.assertEqual(other.vectors, result.vectors)
        self.assertEqual(other.codes, result.codes)
        self.assertEqual(len(model.scores), 4)
        for key in ("unit_id", "family_id", "gene_id", "isoform_id"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                model.transform(replace(self.query, **{key: getattr(self.a, key)}))

    def test_three_di(self):
        train = replace(self.a, three_di="KARMPA", source="coordinates")
        query = replace(self.query, three_di="KKRMPAPP", source=train.source)
        model = fit_context([train], representation="three_di", states=3, rank=2)
        result = model.transform(query)
        self.assertEqual(result.codes, model.transform(replace(query, sequence="XXXXXXXX")).codes)
        with self.assertRaises(ValueError):
            model.transform(replace(query, source="predicted"))

    def test_strict_flanks(self):
        # In a trimmed global path the only way to consume the query
        # without an immediate switch to the opposite gap is a pair.
        result = align_path("A", "B", mode="semiglobal", mismatch=-5, gap_open=1)
        self.assertEqual((result.alignment.score, result.operations), (-5, "M"))

    def test_tied_gap_runs(self):
        # Match +1, mismatch -1. With the same objective and gap costs,
        # opening or extending the final deletion both attain -1.
        costs = dict(gap_open=1, gap_extend=1)
        letters = align_path("AAB", "A", match=1, **costs)
        vectors = align_path("AAB", "A", embeddings=([[1], [1], [-1]], [[1]]), **costs)
        self.assertEqual((letters.alignment.score, letters.operations), (-1, "MDD"))
        self.assertEqual((vectors.alignment.score, vectors.operations), (-1, "DMD"))

    def test_pair_scores(self):
        # Three 00 pairs and one 01, split across orientations, plus
        # 0.5 per ordered cell. Total 6, margins 4.5 and 1.5.
        table = pair_scores(bytes(4), bytes([0, 0, 0, 1]), 2)
        for i, row in enumerate(((3.5, 1), (1, 0.5))):
            for j, mass in enumerate(row):
                expected = log(6 * mass / ((4.5, 1.5)[i] * (4.5, 1.5)[j]))
                self.assertAlmostEqual(table[i][j], expected)
        for mode in ("global", "local", "semiglobal"):
            ref = align_path("ABA", "BA", mode=mode, matrix=("AB", table))
            path = align_codes(bytes([0, 1, 0]), bytes([1, 0]), scores=table, mode=mode)
            self.assertEqual(path.alignment.score, ref.alignment.score)
            self.assertEqual(path[1:], ref[1:])
        wide = pair_scores(b"\xff", b"\xff", 256)
        self.assertEqual(align_codes(b"\xff", b"\xff", scores=wide).alignment.score, wide[255][255])

    def test_invalid(self):
        for bad in ({"sequence": "A-"}, {"unit_id": ""}, {"three_di": "AB"},
                    {"start": -1}, {"start": 3}, {"end": 7}, {"vectors": [[1]] * 6}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                replace(self.a, **bad)
        for left, right, matches in (("left", "right", [(1, 0), (0, 1)]),
                                     ("left", "right", [(0, 6)]), ("left", "q", [(0, 1)])):
            with self.assertRaises(ValueError):
                fit_context([self.a, self.b], pairs=[(left, right, matches)])
        for call in (lambda: fit_context([self.a, self.a]),
                     lambda: fit_context([self.a], rank=6),
                     lambda: context_windows([[1]], -1),
                     lambda: context_windows([[float("nan")]], 1),
                     lambda: minimisers(b"a", 1, 0),
                     lambda: pair_scores(b"\0", b"\0\0", 1),
                     lambda: pair_scores(b"\1", b"\0", 1),
                     lambda: pair_scores(b"\0", b"\0", 1, 0),
                     lambda: align_codes(b"\1", b"\0", scores=[[1]]),
                     lambda: align_codes(b"\0", b"\0", scores=[[1, 0]])):
            with self.assertRaises(ValueError):
                call()

    def test_minimisers(self):
        self.assertEqual(minimisers(b"AAAAAA", 2, 3), (0, 1, 2))
        self.assertEqual(minimisers(b"AAAAAA", 2, 6), ())
        self.assertEqual(minimisers(b"A", 1, 1), (0,))
        codes = [b"ABABAB", b"ABA", b"TTTT"]
        self.assertEqual(candidate_pairs(codes, k=2, window=1), candidate_pairs(codes, k=2))
        self.assertEqual(candidate_pairs([b"AAAAAA", b"AAAAA"], k=2, window=2), [(0, 1, 1)])

    def test_long_correlations(self):
        # Unit vectors make the direct reference independent of FFT packing
        # and scaling. Verify every lag on two non-power-of-two lengths.
        rng = Random(42)
        a, b = ([rng.choice((-1, 1)) for _ in range(n)] for n in (181, 147))
        lags = peaks([[v] for v in a], [[v] for v in b], limit=len(a) + len(b))
        self.assertEqual(len(lags), len(a) + len(b) - 1)
        for peak in lags:
            overlap = range(max(0, -peak.lag), min(len(a), len(b) - peak.lag))
            self.assertEqual(peak.overlap, len(overlap))
            self.assertAlmostEqual(peak.cosine_sum, sum(a[i] * b[i + peak.lag] for i in overlap))


if __name__ == "__main__":
    unittest.main()
