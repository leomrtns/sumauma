"""Compare progressive alignment against exhaustive short paths and uncached merges."""

from itertools import combinations, product
from math import hypot
from random import Random
import unittest

from sumauma import greedy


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


def reference(strings, embeddings=None, gap_open=3, gap_extend=1, cosine_offset=0):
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

    def compare(left, right):
        x, y = list(zip(*left.values())), list(zip(*right.values()))
        sub = [[sum(similarity(a, b) for a, b in product(col, row)) / (len(col) * len(row)) - cosine_offset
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

    def test_invalid(self):
        for seq in ([], ["A"], ["A", ""], ["a-", "aC"]):
            with self.assertRaises(ValueError):
                greedy(seq)
        for vectors in ([[[1]]], [[[1]], [[1, 1]]], [[[1]], [[0]]], [[[1]], [[float("nan")]]]):
            with self.assertRaises(ValueError):
                greedy(["A", "B"], embeddings=vectors)


if __name__ == "__main__":
    unittest.main()
