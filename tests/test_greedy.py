"""Compare progressive alignment against exhaustive short paths and uncached merges."""

from itertools import combinations, product
from math import hypot
from random import Random
import unittest

from sumauma import greedy
from sumauma.profiles import align_profiles, superpose_profiles


def paths(m, n, last=""):
    if not m and not n:
        yield ""
    if m and n:
        for tail in paths(m - 1, n - 1, "M"):
            yield "M" + tail
    if m and last != "I":
        for tail in paths(m - 1, n, "D"):
            yield "D" + tail
    if n and last != "D":
        for tail in paths(m, n - 1, "I"):
            yield "I" + tail


def tie_key(path):
    # Walk backwards. Prefer M, D, I at a free decision and extend a tied gap.
    return tuple("MDI".index(op) if after == "M" else int(after != op)
                 for op, after in zip(path[::-1], "M" + path[:0:-1]))


def reference(strings, embeddings=None, gap_open=3, gap_extend=1, cosine_offset=0, uncertainty=0):
    # Keep every descendant index, with None for gaps. Re-evaluate all pairs
    # at each stage. There are no profile means, cached scores or heap here.
    def similarity(x, y):
        if x is None or y is None:
            return 0
        a, i = x
        b, j = y
        if embeddings is None:
            return int(strings[a][i].upper() == strings[b][j].upper())
        u, v = embeddings[a][i], embeddings[b][j]
        return sum(p * q for p, q in zip(u, v)) / (hypot(*u) * hypot(*v))

    def reliability(col):
        # For unit observations the average pairwise squared distance divided
        # by two equals the population trace variance, counting self-pairs.
        if not uncertainty:
            return 1
        present = [x for x in col if x is not None]
        scatter = sum(1 - similarity(a, b) for a, b in product(present, repeat=2)) / len(present)**2
        q = len(present) / len(col)
        return (1 + uncertainty * (1 - q + q * scatter)) ** -0.5

    def compare(left, right):
        x, y = list(zip(*left.values())), list(zip(*right.values()))
        sub = [[sum(similarity(a, b) for a, b in product(col, row)) / (len(col) * len(row))
                * reliability(col) * reliability(row) - cosine_offset
                for row in y] for col in x]

        def score(path):
            i = j = total = 0
            last = ""
            for op in path:
                if op == "M":
                    total += sub[i][j]
                else:
                    total -= gap_extend if op == last else gap_open
                i += op != "I"
                j += op != "D"
                last = op
            return total / max(len(x), len(y))

        path = min(paths(len(x), len(y)), key=lambda p: (-score(p), tie_key(p)))
        return score(path), path

    groups = {i: {i: [(i, j) for j in range(len(s))]} for i, s in enumerate(strings)}
    merges = []
    while len(groups) > 1:
        pairs = [(i, j, *compare(groups[i], groups[j])) for i, j in combinations(sorted(groups), 2)]
        i, j, value, path = max(pairs, key=lambda item: item[2])
        parent = {}
        for child, gap in [(i, "I"), (j, "D")]:
            for leaf, row in groups.pop(child).items():
                positions = iter(row)
                parent[leaf] = [None if op == gap else next(positions) for op in path]
        groups[len(strings) + len(merges)] = parent
        merges.append((i, j, value, path))
    rows = ["".join("-" if x is None else strings[i][x[1]] for x in parent[i]) for i in range(len(strings))]
    return rows, merges


class TestGreedy(unittest.TestCase):
    def check_reference(self, strings, **settings):
        rows, merges = reference(strings, **settings)
        if "uncertainty" in settings:
            result = align_profiles(strings, method="uncertain", **settings)
        else:
            result = greedy(strings, **settings)
        self.assertEqual(list(result.rows), rows)
        for observed, (left, right, score, path) in zip(result.merges, merges, strict=True):
            self.assertEqual((observed.left, observed.right, observed.operations), (left, right, path))
            self.assertAlmostEqual(observed.score, score, places=12)
        return result

    def test_recompute_after_merge(self):
        # 0,2 and 2,3 score 3/6. After 0,1 merge the new parent scores 2/6
        # against 2, leaving the unaffected 2,3 pair as the unique winner.
        result = self.check_reference(["AAAAAA", "AAAATT", "ATTTAA", "ATTCCC"], gap_open=10)
        self.assertEqual([(m.left, m.right) for m in result.merges], [(0, 1), (2, 3), (4, 5)])

    def test_projection_and_ties(self):
        result = self.check_reference(["AC", "aTC", "ATCG"], gap_open=0.25, gap_extend=0.25)
        self.assertEqual(list(result.rows), ["A-C-", "aTC-", "ATCG"])
        self.check_reference(["A", "AA", "AAA", "AAAA"], gap_open=0, gap_extend=0)
        tied = self.check_reference(["a", "A", "a", "A"])
        self.assertEqual(tied.newick(), "(('0','1'),('2','3'));")
        self.assertEqual(tied.newick(["a b", "c,d", "e'f", "g"]), "(('a b','c,d'),('e''f','g'));")

    def test_vectors(self):
        # Compare against all cross-leaf cosines, counting gaps as zero.
        rng = Random(73)
        for _ in range(20):
            strings = [c * rng.randint(1, 3) for c in "abcde"]
            vectors = [[[rng.uniform(-1, 1) for _ in range(3)] for _ in s] for s in strings]
            self.check_reference(strings, embeddings=vectors, gap_open=0.42, gap_extend=0.21, cosine_offset=0.2)
        self.check_reference(["AAA", "BBB", "CCC"], embeddings=[[[1], [1], [1]], [[1], [1], [-1]],
                                                               [[-1], [-1], [-1]]], cosine_offset=0.25)

    def test_internal_profiles(self):
        seq = ["AB", "AB", "ACDB"]
        self.assertIsNone(greedy(seq).profiles)
        result = greedy(seq, keep_profiles=True, gap_open=0.25, gap_extend=0.25)
        self.assertEqual([len(node) for node in result.profiles], [2, 4])
        self.assertEqual(result.profiles[1][1][2], 1 / 3)
        result = greedy(["A", "B"], embeddings=[[[1, 2]], [[-1, -2]]], keep_profiles=True)
        self.assertEqual(result.profiles, (((0, 0),),))

    def test_guides(self):
        strings = ["AA", "ABBAC", "ACB", "BABC", "CAACA"]
        options = dict(gap_open=0.4, gap_extend=0.2, cosine_offset=0.15)
        fixed = align_profiles(strings, method="guide", **options)
        guide = [(m.left, m.right) for m in fixed.merges]
        self.assertEqual(fixed, align_profiles(strings, method="guide", guide=guide, **options))
        self.assertEqual({*guide[0]}, {1, 3})
        self.assertEqual({*guide[1]}, {4, 5})
        dynamic = align_profiles(strings, **options)
        self.assertEqual(dynamic.merges, greedy(strings, **options).merges)
        self.assertEqual(dynamic.merges[1][:2], (2, 4))
        shrunk = align_profiles(strings, method="uncertain", **options)
        self.assertEqual(shrunk.merges[2][:2], (5, 6))
        self.assertEqual(dynamic, align_profiles(strings, method="uncertain", uncertainty=0, **options))

    def test_uncertainty(self):
        # Compare all greedy decisions with the uncached exhaustive search.
        rng = Random(1701)
        for _ in range(14):
            strings = [c * rng.randint(1, 3) for c in "abcd"]
            vectors = [[[rng.uniform(-1, 1) for _ in range(3)] for _ in s] for s in strings]
            result = self.check_reference(strings, embeddings=vectors, uncertainty=1.7,
                                          gap_open=0.43, gap_extend=0.22, cosine_offset=0.2)
            # Reconstruct the reported root directly from its projected leaves.
            rows = [iter(v) for v in vectors]
            root = result.profiles[-1]
            for i, col in enumerate(zip(*result.rows, strict=True)):
                observed = [next(row) for row, c in zip(rows, col) if c != "-"]
                unit = [tuple(x / hypot(*v) for x in v) for v in observed]
                mean = [sum(coords) / len(unit) for coords in zip(*unit)]
                variance = sum((x - y)**2 for v in unit for x, y in zip(v, mean)) / len(unit)
                self.assertAlmostEqual(root.variance[i], variance)
                self.assertAlmostEqual(root.occupancy[i], len(unit) / len(rows))
                for x, y in zip(root.mean[i], mean):
                    self.assertAlmostEqual(x, y * root.occupancy[i])

    def test_refinement(self):
        strings = ["BAAC", "BA", "BAAA", "CCCA", "CCAB"]
        options = dict(gap_open=0.4, gap_extend=0.2, cosine_offset=0.15)

        def objective(rows):
            # Remove double gaps first, including those inside affine runs.
            total = 0
            for x, y in combinations(rows, 2):
                previous = None
                for a, b in zip(x, y, strict=True):
                    if a == b == "-":
                        continue
                    gap = None if "-" not in (a, b) else a == "-"
                    if gap is None:
                        total += int(a == b) - 0.15
                    else:
                        total -= 0.2 if previous == gap else 0.4
                    previous = gap
            return total

        original = align_profiles(strings, **options)
        refined = align_profiles(strings, method="refined", rounds=3, **options)
        self.assertEqual((refined.proposed, refined.accepted), (18, 2))
        self.assertAlmostEqual(refined.objective_before, objective(original.rows))
        self.assertAlmostEqual(refined.objective_after, objective(refined.rows))
        self.assertGreater(refined.objective_after, refined.objective_before)
        self.assertAlmostEqual(refined.objective_after, 6.25)
        # The retained tree, paths and statistics must all reproduce the MSA.
        guide = [(m.left, m.right) for m in refined.merges]
        replay = align_profiles(strings, method="guide", guide=guide, **options)
        self.assertEqual(refined[:3], replay[:3])
        tied = align_profiles(["AAA"] * 5, method="refined", rounds=3, keep_profiles=False)
        self.assertEqual((tied.proposed, tied.accepted, tied.profiles), (6, 0, None))

    def test_structural_states(self):
        labels, states = ["aa", "bbb", "CCC"], ["AC", "ATC", "GTC"]
        options = dict(gap_open=0.25, gap_extend=0.25)
        result = align_profiles(labels, three_di=states, **options)
        baseline = align_profiles(states, **options)
        self.assertEqual(result[1:], baseline[1:])
        self.assertEqual(result.rows, ("a-a", "bbb", "CCC"))
        self.assertEqual(result.profiles[-1].occupancy, (1, 2 / 3, 1))

    def test_rigid_summary(self):
        # Three landmarks fix a rigid frame even if they lie in a plane.
        # The fourth landmark belongs only to the second child.
        base = [(0, 0, 0), (1, 0, 0), (0, 2, 0)]
        expanded = base[:1] + [(0, 0, 1)] + base[1:]
        rotated = [(5 - y, 3 + x, 2 + z) for x, y, z in expanded]
        result = align_profiles(["ABC", "AXBC", "ABC"], method="guide", guide=[(0, 1), (3, 2)],
                                gap_open=0.2, gap_extend=0.2)
        first, root = superpose_profiles(result, [base, rotated, base])
        self.assertEqual(first.occupancy, (1, 0.5, 1, 1))
        self.assertEqual(root.occupancy, (1, 1 / 3, 1, 1))
        self.assertLess(max(root.variance), 1e-20)
        for point, expected in zip(root.mean, expanded, strict=True):
            for x, y in zip(point, expected, strict=True):
                self.assertAlmostEqual(x, y)

    def test_coordinate_dispersion(self):
        # Centred tetrahedron. Translation and rotation are free, scale is
        # fixed. Radii 1, 2, 3 along the same vector give trace variance 2.
        tetrahedron = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
        points = [[(s * x, s * y, s * z) for x, y, z in tetrahedron] for s in (1, 2, 3)]
        result = greedy(["ABCD"] * 3)
        root = superpose_profiles(result, points)[-1]
        for i, value in enumerate(root.variance):
            self.assertAlmostEqual(value, 2)
            for x, y in zip(root.mean[i], points[1][i]):
                self.assertAlmostEqual(x, y)
        # Reflections cannot be corrected by a proper rotation.
        pair = greedy(["ABCD"] * 2)
        mirror = [(-x, y, z) for x, y, z in tetrahedron]
        self.assertGreater(sum(superpose_profiles(pair, [tetrahedron, mirror])[0].variance), 0.1)
        for invalid in ([[0, 0, 0]] * 4, [[i, i, i] for i in range(4)], [[0, 0]] * 4,
                        [[0, 1, float("nan")]] * 4, tetrahedron[:3]):
            with self.assertRaises(ValueError):
                superpose_profiles(pair, [tetrahedron, invalid])

    def test_invalid_profiles(self):
        for guide in ([], [(0, 1)], [(0, 0), (2, 3)], [(0, 1), (1, 2)], [(1, 3), (0, 2)],
                      [(0, 1), (-1, 2)], [(0, 1), (4, 2)]):
            with self.assertRaises(ValueError):
                align_profiles(["A", "B", "C"], method="guide", guide=guide)
        for kw in (dict(method="other"), dict(method="uncertain", uncertainty=-1),
                   dict(method="refined", rounds=-1), dict(three_di=["A", "BB"]),
                   dict(three_di=["A", "-"]), dict(three_di=["A", "B"], embeddings=[[[1]], [[2]]]),
                   dict(three_di=["A"]), dict(guide=[(0, 1)])):
            with self.assertRaises(ValueError):
                align_profiles(["A", "B"], **kw)

    def test_invalid(self):
        for seq in ([], ["A"], ["A", ""], ["a-", "aC"]):
            with self.assertRaises(ValueError):
                greedy(seq)
        for vectors in ([[[1]]], [[[1]], [[1, 1]]], [[[1]], [[0]]], [[[1]], [[float("nan")]]]):
            with self.assertRaises(ValueError):
                greedy(["A", "B"], embeddings=vectors)


if __name__ == "__main__":
    unittest.main()
