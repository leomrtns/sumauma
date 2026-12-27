"""Compare independently aligned pairs with a published globin alignment.

Run PYTHONPATH=build/python python examples/globins.py from the repository root.
Pass a file name such as build/globins4.sto to save the verified reference on
first use or to use an existing copy offline. Add --fasta to prepare the
four unaligned sequences for the native sumauma score command. Supply
--embeddings FILE.npz to evaluate precomputed residue vectors as well.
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


def evaluate(rows, method, vectors=None, **options):
    from sumauma import align_path

    def report(first, second, hits, target, observed):
        print(method, first, second, hits, target, observed,
              f"{hits / target:.4f}", f"{hits / observed:.4f}", sep="\t")

    matches = {}
    shared = predicted = expected = 0
    for (name_a, a), (name_b, b) in combinations(rows.items(), 2):
        target = set(reference_pairs(a, b))
        embeddings = None if vectors is None else (vectors[name_a], vectors[name_b])
        path = align_path(a.replace("-", ""), b.replace("-", ""), embeddings=embeddings, **options)
        observed = set(path.pairs())
        matches[name_a, name_b] = dict(observed)
        matches[name_b, name_a] = {j: i for i, j in observed}
        hits = len(target & observed)
        report(name_a, name_b, hits, len(target), len(observed))
        shared += hits
        predicted += len(observed)
        expected += len(target)
    report("pooled", "-", shared, expected, predicted)
    supported, total = consistency(rows, matches)
    print(f"{method} transitive agreement {supported}/{total}", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("path", type=Path, nargs="?", help="optional local copy of globins4.sto")
    parser.add_argument("--embeddings", type=Path, help="optional NumPy archive of residue vectors")
    parser.add_argument("--fasta", action="store_true", help="write unaligned FASTA instead of evaluating")
    args = parser.parse_args()
    if args.fasta and args.embeddings:
        parser.error("choose either FASTA export or embedding evaluation")
    try:
        rows = reference(args.path)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if args.fasta:
        for name, row in rows.items():
            print(f">{name}", row.replace("-", ""), sep="\n")
        sys.exit(0)

    from sumauma import protein_matrix

    print("method\tfirst\tsecond\tshared\treference\tpredicted\trecall\tprecision")
    evaluate(rows, "identity")
    try:
        lg = protein_matrix("lg", 0.5)
    except NotImplementedError:
        print("Skipping LG because the installed library lacks protein models.", file=sys.stderr)
    else:
        evaluate(rows, "LG", matrix=lg)
    if args.embeddings:
        evaluate(rows, "cosine", vectors=load_vectors(args.embeddings, rows))
