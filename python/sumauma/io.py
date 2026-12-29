"""Validate paired structure alphabets and run optional external tools."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from typing import NamedTuple

from . import _native
from .models import read_fasta


class Tracks(NamedTuple):
    """Residue and structure rows sharing one coordinate system."""

    sequence: str
    three_di: str


def _validate(name, aa, states):
    """Require one state per residue, allowing X as an unknown state."""
    if (len(aa) != len(states) or not aa.strip("-") or not aa.isascii()
            or not aa.replace("-", "").isalpha() or not states.isascii()
            or set(states.upper()) - set("ACDEFGHIKLMNPQRSTVWYX-")
            or any((a == "-") != (b == "-") for a, b in zip(aa, states))):
        raise ValueError(f"invalid paired amino acid and 3Di tracks for {name}")
    return Tracks(aa, states)


def read_paired(amino_acids, three_di, *, aligned=False):
    """Join two FASTA files by exact identifier in amino acid file order."""
    states = dict(read_fasta(three_di, aligned=aligned))
    rows = {}
    for name, aa in read_fasta(amino_acids, aligned=aligned):
        if name not in states:
            raise ValueError(f"missing 3Di track for {name}")
        rows[name] = _validate(name, aa, states.pop(name))
    if states:
        raise ValueError(f"unexpected 3Di track for {next(iter(states))}")
    if aligned:
        if len({len(row.sequence) for row in rows.values()}) != 1:
            raise ValueError("unequal alignment widths")
        if any(all(char == "-" for char in col) for col in zip(*(r.sequence for r in rows.values()))):
            raise ValueError("empty alignment column")
    return rows


def read_foldmason(prefix, *, source=None):
    """Return paired MSA rows and the original guide Newick, checking optional input tracks."""
    rows = read_paired(f"{prefix}_aa.fa", f"{prefix}_3di.fa", aligned=True)
    tree = Path(f"{prefix}.nw").read_text(encoding="utf-8")
    labels = _native.newick_leaves(tree)
    if len(labels) != len(rows) or set(labels) != rows.keys():
        raise ValueError("guide tree leaves differ from alignment identifiers")
    if source is not None:
        # Alignment may change case or order. Every underlying symbol,
        # including an unknown state, must keep its input coordinate.
        for name, row in rows.items():
            if name not in source or tuple(x.replace("-", "").upper() for x in row) != tuple(
                    x.upper() for x in source[name]):
                raise ValueError(f"changed FoldMason tracks for {name}")
        if source.keys() != rows.keys():
            raise ValueError("FoldMason omitted input sequences")
    return rows, tree


FOLDSEEK_FIELDS = "query,target,qstart,qend,tstart,tend,qaln,taln,q3dialn,t3dialn"


class Segment(NamedTuple):
    """One aligned row and its zero-based, half-open interval in the source."""

    name: str
    start: int
    stop: int
    sequence: str
    three_di: str


def _segment(name, start, end, aa, states, source):
    """Convert one-based inclusive Foldseek coordinates and check both source slices."""
    tracks = _validate(name, aa, states)
    start, stop = int(start) - 1, int(end)
    if (not name or not name.isascii() or not name.isprintable() or " " in name
            or start < 0 or stop - start != len(aa.replace("-", ""))):
        raise ValueError(f"invalid Foldseek segment for {name}")
    if source is not None:
        if name not in source or any(x.replace("-", "").upper() != y[start:stop].upper()
                                     for x, y in zip(tracks, source[name], strict=True)):
            raise ValueError(f"segment disagrees with source for {name}")
    return Segment(name, start, stop, *tracks)


def read_foldseek(path, *, queries=None, targets=None):
    """Stream pairs of aligned segments from headerless TSV with FOLDSEEK_FIELDS."""
    with open(path, encoding="ascii") as data:
        for number, line in enumerate(data, 1):
            try:
                q, t, qs, qe, ts, te, qa, ta, qd, td = line.rstrip("\r\n").split("\t")
                a = _segment(q, qs, qe, qa, qd, queries)
                b = _segment(t, ts, te, ta, td, targets)
                if any(x == y == "-" for x, y in zip(qa, ta, strict=True)):
                    raise ValueError("double gap")
            except ValueError as exc:
                raise ValueError(f"invalid Foldseek line {number} ({exc})") from exc
            yield a, b


def _run(*args, capture=False):
    """Invoke an external program directly. Preserve diagnostics and nonzero exits."""
    return subprocess.run(args, check=True, text=True, stdout=subprocess.PIPE if capture else None).stdout


def databases(*, foldseek="foldseek"):
    """List resources advertised by the installed Foldseek, without downloading."""
    listing = _run(foldseek, "databases", "--tsv", "1", capture=True)
    return {name: url for name, kind, taxonomy, url in (line.split("\t") for line in listing.splitlines())}


def _digest(path):
    """Fingerprint arbitrarily large files without loading them into memory."""
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch_database(name, folder, *, licence, foldseek="foldseek", expected=None):
    """Request one database in a fresh directory and record local content and terms."""
    available = databases(foldseek=foldseek)
    if name not in available or not licence.strip():
        raise ValueError("choose an advertised database and specify its reviewed data licence")
    version = _run(foldseek, "version", capture=True).strip()
    info = dict(name=name, source=available[name], licence=licence, foldseek=version)
    if expected is not None:
        known = json.loads(Path(expected).read_text(encoding="utf-8"))
        if (not isinstance(known, dict) or not isinstance(known.get("sha256"), dict) or not known["sha256"]
                or any(known.get(key) != value for key, value in info.items())):
            raise ValueError("expected manifest does not match the requested source, licence and Foldseek version")
    target = Path(folder).absolute()
    target.mkdir(parents=True, exist_ok=False)
    # The external downloader may resolve a floating version. Record every
    # delivered file, including release notes, to recognise that exact snapshot.
    with TemporaryDirectory(dir=target) as scratch:
        _run(foldseek, "databases", name, target / "db", scratch, "--threads", "1")
    files = {p.relative_to(target).as_posix(): _digest(p) for p in sorted(target.rglob("*")) if p.is_file()}
    if not files or not any(p.startswith("db") for p in files):
        raise ValueError("Foldseek produced an empty download")
    if expected is not None and files != known["sha256"]:
        raise ValueError("download differs from expected SHA-256 manifest")
    info["sha256"] = files
    (target / "manifest.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return target / "db"


def foldseek_tracks(source, folder, *, model=None, weights=None, foldseek="foldseek"):
    """Export paired tracks for local structures or predict states from a FASTA file."""
    if model not in (None, "ProstT5", "ModernProst") or (model is None) != (weights is None):
        raise ValueError("provide model and weights together for prediction")
    source = Path(source).resolve(strict=True)
    target = Path(folder).absolute()
    if source.is_dir() and target.resolve().is_relative_to(source):
        raise ValueError("create the output outside the input structure directory")
    version = _run(foldseek, "version", capture=True).strip()
    info = dict(source=str(source), foldseek=version, representation="coordinate-derived")
    options = []
    if model:
        flag = f"--{model.lower()}-model"
        if flag not in _run(foldseek, "createdb", "-h", capture=True):
            raise ValueError(f"installed Foldseek lacks {flag}")
        checkpoint = Path(weights).resolve(strict=True)
        if checkpoint.is_dir():
            checkpoint /= f"{model.lower()}-f16.gguf"
        options = [flag, checkpoint]
        info.update(model=model, weights=str(checkpoint), representation="sequence-predicted",
                    input_sha256=_digest(source), weights_sha256=_digest(checkpoint))
    target.mkdir(parents=True, exist_ok=False)
    aa, states = target / "tracks_aa.fa", target / "tracks_3di.fa"
    with TemporaryDirectory(dir=target.parent) as scratch:
        db = Path(scratch) / "db"
        _run(foldseek, "createdb", source, db, "--threads", "1", *options)
        ss = f"{db}_ss"
        # Structure databases may share one header table across both tracks.
        # Link it only inside the temporary database, never in user inputs.
        if not Path(f"{ss}_h.index").exists():
            _run(foldseek, "lndb", f"{db}_h", f"{ss}_h")
        if model == "ModernProst":
            # The 3Di track is a profile. Conversion discards the probability
            # distribution and the separate 12-state profile.
            _run(foldseek, "profile2consensus", ss, f"{db}_calls", "--threads", "1")
            ss = f"{db}_calls"
        _run(foldseek, "convert2fasta", db, aa)
        _run(foldseek, "convert2fasta", ss, states)
    rows = read_paired(aa, states)
    if model:
        original = {k: seq.upper() for k, seq in read_fasta(source)}
        if original != {k: v.sequence.upper() for k, v in rows.items()}:
            raise ValueError("Foldseek changed source identifiers or sequences")
    info["sha256"] = {p.name: _digest(p) for p in (aa, states)}
    (target / "manifest.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return rows


def foldmason(amino_acids, three_di, folder, *, executable="foldmason"):
    """Align two ungapped FASTAs with FoldMason and verify both tracks against the inputs."""
    rows = read_paired(amino_acids, three_di)
    target = Path(folder).absolute()
    target.mkdir(parents=True, exist_ok=False)
    prefix = target / "msa"
    with TemporaryDirectory(dir=target) as scratch:
        db = Path(scratch) / "db"
        for field, path in enumerate((db, f"{db}_ss")):
            # FoldMason joins by internal numeric ID. Stage the sequences
            # in identical order and disable independent shuffling.
            fasta = Path(f"{path}.fa")
            with fasta.open("w", encoding="ascii") as output:
                for name, tracks in rows.items():
                    output.write(f">{name}\n{tracks[field]}\n")
            _run(executable, "base:createdb", fasta, path, "--shuffle", "0", "--threads", "1")
        _run(executable, "structuremsa", db, prefix, "--threads", "1")
    result = read_foldmason(prefix, source=rows)
    info = dict(foldmason=_run(executable, "version", capture=True).strip(),
                amino_acids_sha256=_digest(Path(amino_acids)), three_di_sha256=_digest(Path(three_di)))
    (target / "manifest.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return result


def main():
    """Expose the opt-in network step separately from local structure operations."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="list the installed Foldseek catalogue offline")
    fetch = commands.add_parser("fetch", help="download a named Foldseek resource, possibly hundreds of GB")
    fetch.add_argument("name")
    fetch.add_argument("folder", help="new directory for the database and manifest")
    fetch.add_argument("--licence", required=True, help="record data-specific terms reviewed before downloading")
    fetch.add_argument("--expected", help="trusted manifest for exact repeat downloads")
    convert = commands.add_parser("tracks", help="extract 3Di from structures or predict it from a FASTA file")
    convert.add_argument("source")
    convert.add_argument("folder", help="new directory for the FASTA files")
    convert.add_argument("--model", choices=("ProstT5", "ModernProst"))
    convert.add_argument("--weights", help="local model path")
    msa = commands.add_parser("msa", help="align paired FASTA files with FoldMason")
    msa.add_argument("amino_acids")
    msa.add_argument("three_di")
    msa.add_argument("folder", help="new directory for the alignment and guide tree")
    args = parser.parse_args()
    try:
        if args.command == "list":
            for name, url in databases().items():
                print(name, url, sep="\t")
        elif args.command == "fetch":
            print(fetch_database(args.name, args.folder, licence=args.licence, expected=args.expected))
        elif args.command == "tracks":
            foldseek_tracks(args.source, args.folder, model=args.model, weights=args.weights)
        else:
            foldmason(args.amino_acids, args.three_di, args.folder)
    except (OSError, ValueError, NotImplementedError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
