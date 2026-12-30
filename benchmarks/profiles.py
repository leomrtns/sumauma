"""Compare four progressive methods on verified globins and simulated histories.

Run PYTHONPATH=build/python python benchmarks/profiles.py --globins build/globins4.sto
or add --synthetic-only for a network-free test. See docs/greedy.md for
the estimands, units, seeds, resampling procedure and structural inputs.
"""

import argparse
import csv
from itertools import combinations
from pathlib import Path
from random import Random
import sys
from time import perf_counter, process_time

from globins import load_store, reference
from sumauma.profiles import align_profiles


def splits(names, children):
    """Discard the root, duplicate complements and terminal edges."""
    leaves = frozenset(names)
    clades = [frozenset([x]) for x in names]
    result = set()
    for left, right in children:
        group = clades[left] | clades[right]
        clades.append(group)
        if 1 < len(group) < len(names) - 1:
            result.add(frozenset((group, leaves - group)))
    return result


def simulated(seed):
    """Generate a six-tip history with labelled insertions and known homology."""
    rng = Random(seed)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    columns = list(range(64))
    root = {i: rng.choice(alphabet) for i in columns}
    tips = [f"tip{i}" for i in range(6)]
    rng.shuffle(tips)
    # Alternate between two shapes. Random labels and sorted output prevent
    # the order of the leaves from revealing the generating splits.
    joins = [(0, 1), (2, 3), (4, 5), (7, 8), (6, 9)] if rng.randrange(2) else [
        (0, 1), (2, 6), (3, 7), (4, 5), (8, 9)]
    states = {10: root}
    for parent in range(10, 5, -1):
        for child in joins[parent - 6]:
            observations = {}
            for site, value in states[parent].items():
                if rng.random() > 0.045:
                    observations[site] = rng.choice(alphabet.replace(value, "")) if rng.random() < 0.16 else value
                if rng.random() < 0.035:
                    # Insertions keep unique IDs. Only descendants can inherit
                    # one, even if two insertions occur at the same boundary.
                    new = len(columns)
                    columns.insert(columns.index(site) + 1, new)
                    observations[new] = rng.choice(alphabet)
            states[child] = observations
    rows = {name: "".join(states[i].get(col, "-") for col in columns) for i, name in enumerate(tips)}
    return dict(sorted(rows.items())), splits(tips, joins)


def events(a, b):
    """Project onto two rows. A gap event includes the opposite row's boundary."""
    pairs, gaps = set(), set()
    i = j = 0
    for x, y in zip(a, b, strict=True):
        if x != "-" and y != "-":
            pairs.add((i, j))
        elif x != y:
            gaps.add((i, j, x == "-"))
        i += x != "-"
        j += y != "-"
    return pairs, gaps


def ratio(numerator, denominator):
    """Keep undefined metrics separate from zero agreement."""
    return f"{numerator / denominator:.5f}" if denominator else "NA"


def accuracy(expected, predicted):
    """Pool exact residue-pair and gap hits before computing precision and recall."""
    observed = [0, 0]
    reference_count = [0, 0]
    hits = [0, 0]
    for i, j in combinations(range(len(expected)), 2):
        target = events(expected[i], expected[j])
        actual = events(predicted[i], predicted[j])
        for k in range(2):
            hits[k] += len(target[k] & actual[k])
            observed[k] += len(actual[k])
            reference_count[k] += len(target[k])
    for k in range(2):
        yield hits[k]
        yield observed[k]
        yield reference_count[k]
        yield ratio(hits[k], observed[k])
        yield ratio(hits[k], reference_count[k])


def block_sample(rows, tracks, rng):
    """Resample eight-column circular blocks from the inferred MSA itself."""
    width = len(rows[0])
    indices = [(start + i) % width for start in rng.choices(range(width), k=(width + 7) // 8)
               for i in range(8)][:width]
    sample = []
    for row, (_, features) in zip(rows, tracks, strict=True):
        # Use the same source positions for every track even when the
        # embedding was precomputed on a different surrounding context.
        offsets = iter(range(len(row)))
        positions = [next(offsets) if x != "-" else None for x in row]
        selected = [col for col in indices if positions[col] is not None]
        if not selected:
            return None
        values = None if features is None else [features[positions[col]] for col in selected]
        if isinstance(features, str):
            values = "".join(values)
        sample.append(("".join(row[col] for col in selected), values))
    return sample


def peak_kib():
    """Process high-water mark, including earlier calls and the interpreter."""
    try:
        import resource
    except ImportError:
        return "NA"
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak // 1024 if sys.platform == "darwin" else peak


def compare(output, label, rows, args, *, truth=None, states=None, vectors=None):
    """Time only the original alignment. Resampling measures split stability."""
    names = tuple(rows)
    sequences = [rows[name].replace("-", "") for name in names]
    if vectors:
        features = [vectors[name].tolist() for name in names]
        representation, width = "embeddings", 4 * len(features[0][0])
    elif states:
        features = [states[name] for name in names]
        representation, width = "3Di", 1
    else:
        features = [None] * len(names)
        representation, width = "letters", 1
    tracks = list(zip(sequences, features, strict=True))

    def run(method, inputs):
        """Pass only ungapped observations to the progressive algorithm."""
        seq, values = zip(*inputs)
        return align_profiles(seq, method=method, keep_profiles=False,
                              embeddings=values if vectors else None, three_di=values if states else None,
                              gap_open=args.gap_open, gap_extend=args.gap_extend, cosine_offset=args.offset)

    def topology(result, order):
        return splits(order, ((m.left, m.right) for m in result.merges))

    for method in ("guide", "greedy", "uncertain", "refined"):
        clock, cpu = perf_counter(), process_time()
        result = run(method, tracks)
        elapsed, used = perf_counter() - clock, process_time() - cpu
        memory = peak_kib()
        base = topology(result, names)
        order_hits = block_hits = block_count = 0
        if base:
            # Identical random streams across methods make perturbations paired.
            rng = Random(72)
            for _ in range(args.replicates):
                order = rng.sample(range(len(names)), len(names))
                permuted = run(method, [tracks[i] for i in order])
                order_hits += len(base & topology(permuted, [names[i] for i in order]))
                resampled = block_sample(result.rows, tracks, rng)
                if resampled:
                    block_hits += len(base & topology(run(method, resampled), names))
                    block_count += 1
        output.writerow([label, representation, method, *accuracy(tuple(rows.values()), result.rows),
                         ratio(len(base & truth), len(truth)) if truth else "NA",
                         ratio(order_hits, len(base) * args.replicates), ratio(block_hits, len(base) * block_count),
                         block_count, f"{result.objective_before:.6g}", f"{result.objective_after:.6g}",
                         result.proposed, result.accepted, f"{elapsed:.6f}", f"{used:.6f}", memory, width,
                         result.newick(names)])


def main():
    """Keep independent simulated families and observed references distinct."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--globins", type=Path, help="cache or reuse the verified globins4.sto")
    parser.add_argument("--store", type=Path, help="globin vectors, optionally including matched 3Di states")
    parser.add_argument("--foldmason", type=Path, help="prefix of _aa.fa, _3di.fa and .nw results")
    parser.add_argument("--source", type=Path, nargs=2, metavar=("AA", "STATES"), help="unaligned paired FASTAs")
    parser.add_argument("--synthetic-only", action="store_true")
    parser.add_argument("--simulations", type=int, default=1, help="families per train, validation and test split")
    parser.add_argument("--replicates", type=int, default=2, help="permutation and block replicates per row")
    parser.add_argument("--gap-open", type=float, default=3)
    parser.add_argument("--gap-extend", type=float, default=1)
    parser.add_argument("--offset", type=float, default=0)
    args = parser.parse_args()
    if args.simulations < 0 or args.replicates < 0 or (args.synthetic_only and not args.simulations):
        parser.error("choose nonnegative counts and at least one dataset")
    if args.source and not args.foldmason:
        parser.error("--source requires --foldmason")
    if args.synthetic_only and (args.globins or args.store or args.foldmason):
        parser.error("--synthetic-only excludes empirical inputs")
    print("serial, one thread", args, file=sys.stderr)
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    output.writerow("family representation method pair_hits pair_total pair_reference pair_precision pair_recall "
                    "gap_hits gap_total gap_reference gap_precision gap_recall true_splits order_stability "
                    "block_stability valid_blocks before after proposed accepted wall_s cpu_s process_peak_KiB "
                    "feature_bytes_per_residue tree".split())
    if not args.synthetic_only and (args.globins or args.store or not args.foldmason):
        rows = reference(args.globins)
        compare(output, "globins", rows, args)
        if args.store:
            sequences = {name: row.replace("-", "") for name, row in rows.items()}
            vectors, states = load_store(args.store, sequences)
            compare(output, "globins", rows, args, vectors=vectors)
            if states:
                compare(output, "globins", rows, args, states=states)

    if args.foldmason:
        from sumauma.io import read_foldmason, read_paired

        source = read_paired(*args.source) if args.source else None
        aligned, _ = read_foldmason(args.foldmason, source=source)
        rows = {name: record.sequence for name, record in aligned.items()}
        states = {name: record.three_di.replace("-", "") for name, record in aligned.items()}
        compare(output, "FoldMason", rows, args)
        compare(output, "FoldMason", rows, args, states=states)

    for index in range(args.simulations):
        # Disjoint seed classes keep test histories fixed when adding training families.
        for part, split in enumerate(("train", "validation", "test")):
            seed = 719 + 3 * index + part
            rows, truth = simulated(seed)
            compare(output, f"{split}-{seed}", rows, args, truth=truth)


if __name__ == "__main__":
    main()
