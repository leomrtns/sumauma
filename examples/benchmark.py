"""Time one query against a reproducible panel. Run with a Release build.

The vectors are synthetic. Repeated feature rows limit the size of Python's
input objects. Every target still requires a full dynamic programming pass.
Use --biopython to compare the identity objective with Bio.Align as well.
"""

import argparse
from array import array
from math import isclose
from random import Random
from statistics import median
from time import perf_counter

import sumauma


def measure(label, run, expected=None):
    samples = []
    for _ in range(args.repeat):
        start = perf_counter()
        scores = run()
        samples.append(perf_counter() - start)
        if expected is None:
            expected = scores
        if len(scores) != len(expected) or not all(isclose(a, b, abs_tol=1e-10, rel_tol=1e-12)
                                                   for a, b in zip(scores, expected)):
            raise ValueError(f"{label} disagrees with traceback")
    t = median(samples)
    print(f"{label:32} {t:8.4f} s  {args.count / t:9.1f} pairs/s  sum {sum(scores):.9g}")
    return expected


def pack(rows):
    flat = array("f")
    for row in rows:
        flat.extend(row)
    return memoryview(flat).cast("B").cast("f", (len(rows), len(rows[0])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=1024)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--biopython", action="store_true")
    args = parser.parse_args()
    if args.count < 1 or args.repeat < 1:
        parser.error("count and repeat must be positive")
    rng = Random(713)
    print(f"{args.count} targets, median of {args.repeat} runs, global mode, gaps 3/1")
    letters = ["".join(rng.choices("ARNDCQEGHILKMFPSTWYV", k=160)) for _ in range(args.count + 1)]
    query, targets = letters[0], letters[1:]
    reference = measure("letters 160, traceback",
                        lambda: [sumauma.align(query, t).score for t in targets])
    if hasattr(sumauma, "score_many"):
        measure("letters 160, score_many", lambda: sumauma.score_many(query, targets), reference)
    if args.biopython:
        import Bio
        from Bio import Align

        aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                        open_gap_score=-3, extend_gap_score=-1)
        measure(f"Bio.Align {Bio.__version__}, score", lambda: [aligner.score(query, t) for t in targets], reference)

    # Use exactly representable binary32 inputs for both Python interfaces.
    vectors = [array("f", (rng.uniform(-1, 1) for _ in range(128))).tolist() for _ in range(256)]
    rows = [rng.choices(vectors, k=96) for _ in range(args.count + 1)]
    x, ys = rows[0], rows[1:]
    labels = "X" * len(x)
    reference = measure("vectors 96x128, traceback",
                        lambda: [sumauma.align(labels, labels, embeddings=(x, y)).score for y in ys])
    if hasattr(sumauma, "score_many"):
        measure("vectors 96x128, score_many", lambda: sumauma.score_many(x, ys, vectors=True), reference)
        x, ys = pack(x), [pack(y) for y in ys]
        measure("float32 96x128, score_many", lambda: sumauma.score_many(x, ys, vectors=True), reference)
