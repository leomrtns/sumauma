"""Compare independent pairs and multiple alignments with a globin reference.

Run PYTHONPATH=build/python python examples/globins.py from the repository root.
Pass a file name such as build/globins4.sto to save the verified reference on
first use or to use an existing copy offline. Add --fasta to prepare the
four unaligned sequences for the native sumauma score command. Supply
--store FILE.sma or --embeddings FILE.npz to evaluate residue vectors.
For 3Di alone use --tracks AA.fa STATES.fa with the two ungapped tracks.
See docs/alignment.md for the archive layout and the consistency statistic.

HMMER's tutorial/globins4.sto contains four rows from the structural alignment
of Bashford, Chothia and Lesk (1987), J. Mol. Biol. 196, 199-216. HMMER's
source licence is BSD-3-Clause. We fetch the original data separately.

Recall divides shared residue pairs by reference pairs. Precision divides
them by predicted pairs. The pooled ratios sum counts before division.
The six comparisons share sequences and represent a single family. Identity
and LG use different score scales. The example gap costs and LG distance
were chosen for illustration, so a ranking would be unwarranted.
"""

import argparse
from hashlib import sha256
from itertools import combinations
import math
from pathlib import Path
import sys
from urllib.request import urlopen

REVISION = "9acd8b6758a0ca5d21db6d167e0277484341929b"
URL = f"https://raw.githubusercontent.com/EddyRivasLab/hmmer/{REVISION}/tutorial/globins4.sto"
SHA256 = "8ebe534e622a992224c48f7c166accdf68a0aabfaed26c915932d56434656a85"


def reference(path):
    """Join the interleaved Stockholm blocks of the pinned tutorial file."""
    local = path is not None and path.exists()
    if local:
        data = path.read_bytes()
    else:
        with urlopen(URL, timeout=30) as source:
            data = source.read()
    if sha256(data).hexdigest() != SHA256:
        raise ValueError("expected the unmodified HMMER globins4.sto file")
    if path is not None and not local:
        with path.open("xb") as cache:
            cache.write(data)
    rows = {}
    for line in data.decode("ascii").splitlines():
        if line and not line.startswith(("#", "//")):
            name, segment = line.split()
            rows[name] = rows.get(name, "") + segment.replace(".", "-")
    return rows


def reference_pairs(first, second):
    """Match the zero-based coordinate convention of AlignmentPath.pairs()."""
    i = j = 0
    for a, b in zip(first, second, strict=True):
        if a != "-" and b != "-":
            yield i, j
        if a != "-":
            i += 1
        if b != "-":
            j += 1


def consistency(names, matches):
    """Count two-step correspondences supported by the direct alignment."""
    shared = total = 0
    for a, b in combinations(names, 2):
        for via in names:
            if via in (a, b):
                continue
            for i, k in matches[a, via].items():
                if k in matches[via, b]:
                    total += 1
                    shared += matches[a, b].get(i) == matches[via, b][k]
    return shared, total


def load_vectors(path, rows):
    """Reject mismatched source sequences before comparing residue positions."""
    import numpy as np

    with np.load(path, allow_pickle=False) as data:
        print("embedding source", *(data[k].item() for k in ("model", "revision", "layer")), file=sys.stderr)
        vectors = {}
        for name, aligned in rows.items():
            if data[name + "_sequence"].item() != aligned.replace("-", ""):
                raise ValueError(f"sequence mismatch for {name}")
            vectors[name] = data[name]
        return vectors


def load_store(path, sequences):
    from sumauma.store import Store

    with Store(path) as store:
        print("embedding source", store.metadata, file=sys.stderr)
        vectors, states = {}, {}
        for name, sequence in sequences.items():
            if name not in store:
                raise ValueError(f"missing store record for {name}")
            record = store[name]
            if sequence != record.sequence:
                raise ValueError(f"sequence mismatch for {name}")
            vectors[name] = record.vectors
            if record.three_di is not None:
                states[name] = record.three_di
        if states and states.keys() != sequences.keys():
            raise ValueError("provide 3Di states for all four globins or none")
        return vectors, states


def evaluate(rows, method, correspondences):
    """Score either pairwise paths or projections of a shared alignment."""
    def report(first, second, hits, target, observed):
        precision = f"{hits / observed:.4f}" if observed else "NA"
        print(method, first, second, hits, target, observed,
              f"{hits / target:.4f}", precision, sep="\t")

    matches = {}
    shared = predicted = expected = 0
    for a, b in combinations(rows, 2):
        target = set(reference_pairs(rows[a], rows[b]))
        observed = set(correspondences(a, b))
        matches[a, b] = dict(observed)
        matches[b, a] = {j: i for i, j in observed}
        hits = len(target & observed)
        report(a, b, hits, len(target), len(observed))
        shared += hits
        predicted += len(observed)
        expected += len(target)
    report("pooled", "-", shared, expected, predicted)
    supported, total = consistency(rows, matches)
    agreement = f"{supported}/{total}" if total else "NA"
    print(f"{method} transitive agreement {agreement}", file=sys.stderr)


def progressive(rows, method, sequences, vectors=None):
    from sumauma import greedy

    names = list(rows)
    data = [vectors[name] for name in names] if vectors else None
    msa = greedy([sequences[name] for name in names], embeddings=data)
    projected = dict(zip(names, msa.rows, strict=True))
    print(method, "merge tree", msa.newick(names), file=sys.stderr)
    evaluate(rows, method, lambda a, b: reference_pairs(projected[a], projected[b]))


def cosine_score(path, first, second, offset):
    """Rescore a code alignment in the original vector space, including its gaps."""
    def unit(vector):
        scale = max(map(abs, vector))
        values = [value / scale for value in vector]
        norm = math.hypot(*values)
        return [value / norm for value in values]

    score = 0.0
    for i, j in path.pairs():
        score += math.fsum(a * b for a, b in zip(unit(first[i]), unit(second[j]), strict=True)) - offset
    previous = None
    for op in path.operations:
        if op != "M":
            score -= 1 if previous == op else 3
        previous = op
    return score


def local_comparison(rows, sequences, vectors, args):
    from sumauma import align_codes, align_fft, align_path, fit_codebook, quantise

    offset = args.local_offset
    full = {}
    for a, b in combinations(rows, 2):
        full[a, b] = align_path(sequences[a], sequences[b], mode="local", cosine_offset=offset,
                                embeddings=(vectors[a], vectors[b]))
    evaluate(rows, "local", lambda a, b: full[a, b].pairs())

    def compare(method, approximate, score):
        evaluate(rows, method, lambda a, b: approximate[a, b].pairs())
        identical = 0
        for (a, b), optimal in full.items():
            candidate = approximate[a, b]
            exact = set(optimal.pairs())
            retained = len(exact.intersection(candidate.pairs()))
            # The score can tie even if the path differs.
            identical += (candidate.first_start == optimal.first_start and
                          candidate.second_start == optimal.second_start and
                          candidate.operations == optimal.operations)
            overlap = f"{retained}/{len(exact)}" if exact else "NA"
            print(f"{method} {a} {b} local score {score(a, b, candidate):.6g}"
                  f" optimum {optimal.alignment.score:.6g} retained pairs {overlap}", file=sys.stderr)
        print(f"{method} identical local paths {identical}/{len(full)}", file=sys.stderr)

    if args.quantised:
        print("Fitting and evaluating on the same four globins for demonstration only.", file=sys.stderr)
        matrices = {name: matrix.tolist() for name, matrix in vectors.items()}
        centres = fit_codebook([row for matrix in matrices.values() for row in matrix])
        codes = {name: quantise(matrix, centres) for name, matrix in vectors.items()}
        paths = {(a, b): align_codes(codes[a], codes[b], mode="local", match=1 - offset, mismatch=-offset)
                 for a, b in full}
        compare("quantised", paths, lambda a, b, p: cosine_score(p, matrices[a], matrices[b], offset))
    if args.fft:
        # For comparable whole globins, exclude short terminal overlaps.
        # Keep the local substitution penalty out of the ungapped proposal.
        paths = {(a, b): align_fft(sequences[a], sequences[b], embeddings=(vectors[a], vectors[b]),
                                   cosine_offset=offset, peak_offset=0, radius=12, limit=3, separation=8,
                                   minimum=(min(len(sequences[a]), len(sequences[b])) + 1) // 2)
                 for a, b in full}
        compare("fft", paths, lambda a, b, p: p.alignment.score)


def run(args):
    rows = reference(args.path)
    sequences = {name: row.replace("-", "") for name, row in rows.items()}
    if args.fasta:
        for name, sequence in sequences.items():
            print(f">{name}", sequence, sep="\n")
        return

    from sumauma import align_path, protein_matrix

    vectors, states = {}, {}
    if args.store:
        vectors, states = load_store(args.store, sequences)
    elif args.embeddings:
        vectors = load_vectors(args.embeddings, rows)
    elif args.tracks:
        from sumauma.io import read_paired

        tracks = read_paired(*args.tracks)
        if {k: row.sequence.upper() for k, row in tracks.items()} != sequences:
            raise ValueError("track identifiers or amino acid sequences differ from the reference")
        states = {k: row.three_di.upper() for k, row in tracks.items()}

    print("method\tfirst\tsecond\tshared\treference\tpredicted\trecall\tprecision")
    evaluate(rows, "identity", lambda a, b: align_path(sequences[a], sequences[b]).pairs())
    try:
        lg = protein_matrix("lg", 0.5)
    except NotImplementedError:
        print("Skipping LG because the installed library lacks protein models.", file=sys.stderr)
    else:
        evaluate(rows, "LG", lambda a, b: align_path(sequences[a], sequences[b], matrix=lg).pairs())
    progressive(rows, "greedy-aa", sequences)
    if states:
        evaluate(rows, "3Di", lambda a, b: align_path(sequences[a], sequences[b],
                                                     three_di=(states[a], states[b])).pairs())
    if vectors:
        evaluate(rows, "cosine", lambda a, b: align_path(sequences[a], sequences[b],
                                                        embeddings=(vectors[a], vectors[b])).pairs())
        progressive(rows, "greedy-vectors", sequences, vectors)
        if args.quantised or args.fft:
            local_comparison(rows, sequences, vectors, args)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("path", type=Path, nargs="?", help="optional local copy of globins4.sto")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--embeddings", type=Path, help="NumPy archive of residue vectors")
    source.add_argument("--store", type=Path, help="sumauma representation store with optional 3Di states")
    source.add_argument("--tracks", type=Path, nargs=2, metavar=("AA", "STATES"),
                        help="paired unaligned amino acid and 3Di FASTA")
    source.add_argument("--fasta", action="store_true", help="write unaligned FASTA instead of evaluating")
    parser.add_argument("--quantised", action="store_true", help="compare code alignments with full local paths")
    parser.add_argument("--fft", action="store_true", help="compare FFT-selected bands with full local paths")
    parser.add_argument("--local-offset", type=float, default=0.5, help="cosine offset for local comparisons")
    args = parser.parse_args()
    if (args.quantised or args.fft) and not (args.embeddings or args.store):
        parser.error("local comparisons require --store or --embeddings")
    try:
        run(args)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
