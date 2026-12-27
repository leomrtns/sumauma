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


def feature_benchmark(count, repeat):
    """Report speed and lost correspondences separately for two kinds of indel."""
    rng = Random(557)

    def timed(label, operation):
        seconds = []
        for _ in range(repeat):
            start = perf_counter()
            result = operation()
            seconds.append(perf_counter() - start)
        print(f"{label:32} {median(seconds):8.4f} s", end="  ")
        return result

    # Pairs of simulated relatives, with no accidental cross-family positives
    # assumed in the denominator. The index has no access to these pair IDs.
    alphabet = "ARNDCQEGHILKMFPSTWYV"
    strings = []
    for _ in range((count + 1) // 2):
        a = "".join(rng.choices(alphabet, k=160))
        b = "".join(rng.choice(alphabet) if rng.random() < 0.2 else c for c in a)
        strings.extend((a, b))
    positives = {(i, i + 1) for i in range(0, count - 1, 2)}
    for name, encode in (("letters", str.encode), ("Dayhoff6", sumauma.dayhoff6)):
        codes = list(map(encode, strings[:count]))
        pairs = timed(name + ", k=7, sample=32", lambda: sumauma.candidate_pairs(codes, k=7))
        hits = positives.intersection((i, j) for i, j, _ in pairs)
        print(f"{len(hits)}/{len(positives)} planted pairs, {len(pairs)}/{count * (count-1) // 2} candidates")

    # One query, an unrelated prefix, then an exact copy with an insertion.
    # Reproducible continuous inputs need no installed model or NumPy.
    def vectors(length):
        return [[rng.uniform(-1, 1) for _ in range(128)] for _ in range(length)]

    source = vectors(2048)
    query = pack(source)
    prefix = vectors(71)
    book = timed("fit 64 centres, 512 rows", lambda: sumauma.fit_codebook(pack(source[:512]), 64))
    print("in-sample demonstration")
    for length in (8, 96):
        target = pack(prefix + source[:1024] + vectors(length) + source[1024:])
        print(f"Local alignment of 2048 x {target.shape[0]} rows, 128 coordinates, insertion {length}")
        opts = dict(embeddings=(query, target), cosine_offset=0.25)
        full = timed("full cosine", lambda: sumauma.align_path(None, None, mode="local", **opts))
        pairs = set(full.pairs())
        print(f"score {full.alignment.score:.6g}, {len(pairs)} paired columns")

        def report(path):
            same = path[1:] == full[1:]
            print(f"{len(pairs.intersection(path.pairs()))}/{len(pairs)} full pairs, identical path {same}")

        for width in (None, 16):
            report(timed(f"FFT, width {width or 128}, radius 16",
                         lambda: sumauma.align_fft(None, None, minimum=1024, width=width, radius=16, **opts)))
        report(timed("FFT, width 16, bridge 128",
                     lambda: sumauma.align_fft(None, None, minimum=1024, width=16, radius=16, bridge=128, **opts)))
        # Include encoding both inputs. The resulting score has different
        # units, so compare paths in original residue coordinates instead.
        report(timed("encode both + align codes", lambda: sumauma.align_codes(
            sumauma.quantise(query, book), sumauma.quantise(target, book),
            mode="local", match=0.75, mismatch=-0.25)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=1024)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--biopython", action="store_true")
    parser.add_argument("--features", action="store_true", help="also time candidate filtering and paths across indels")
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
    if args.features:
        feature_benchmark(args.count, args.repeat)
