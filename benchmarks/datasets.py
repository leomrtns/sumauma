"""Verified benchmark inputs from one catalogue, with bounded download memory.

Run `python benchmarks/datasets.py list` or `fetch ID CACHE_DIRECTORY`.
Existing files are verified again. Mismatches fail without replacing them.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import tempfile
from urllib.request import urlopen

CATALOGUE = Path(__file__).with_name('datasets.json')
BLOCK_SIZE = 1024 * 1024


def catalogue():
    """Read shared provenance, keeping it separate from downloaded payloads."""
    return json.loads(CATALOGUE.read_text(encoding='utf-8'))['datasets']


def fingerprint(path):
    """Hash a potentially large file with constant-size transfer buffers."""
    digest, size = sha256(), 0
    with Path(path).open('rb') as source:
        while block := source.read(BLOCK_SIZE):
            digest.update(block)
            size += len(block)
    return dict(sha256=digest.hexdigest(), size=size)


def _verify(path, entry):
    measured = fingerprint(path)
    if measured['sha256'] != entry['sha256'] or ('size' in entry and measured['size'] != entry['size']):
        raise ValueError(f'unexpected bytes for {path}; existing inputs are never silently re-pinned')
    return measured


def _record(identifier, path, entry, measured):
    """Keep a portable source record, and notify an enclosing benchmark run."""
    record = dict(dataset=identifier, path=str(path.resolve()), source=entry, **measured)
    sidecar = path.with_name(path.name+'.provenance.json')
    # Only metadata changes here; the verified scientific input is untouched.
    sidecar.write_text(json.dumps(record, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    if destination := os.environ.get('SUMAUMA_PROVENANCE_LOG'):
        with Path(destination).open('a', encoding='utf-8') as output:
            output.write(json.dumps(record, ensure_ascii=False)+'\n')


def fetch(identifier, path, *, download=True):
    """Verify or download one known input, publishing only complete valid bytes.

    Downloads use a temporary file beside the destination. A failed transfer
    or checksum leaves no accepted partial input. Existing caches work offline.
    """
    entry = catalogue()[identifier]
    if entry['kind'] != 'download':
        raise ValueError(f'{identifier} has no downloadable payload')
    path = Path(path)
    if not path.exists():
        if not download:
            raise FileNotFoundError(f'{path} missing; explicitly enable download')
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as output:
                temporary = Path(output.name)
                with urlopen(entry['url'], timeout=90) as source:
                    size = 0
                    while block := source.read(BLOCK_SIZE):
                        size += len(block)
                        if 'size' in entry and size > entry['size']:
                            raise ValueError('download exceeds the pinned size')
                        output.write(block)
            _verify(temporary, entry)
            # Exclusive creation prevents a concurrent downloader overwriting a
            # cache another process has just completed. Both use the same pin.
            try:
                os.link(temporary, path)
            except FileExistsError:
                _verify(path, entry)
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
    measured = _verify(path, entry)
    _record(identifier, path, entry, measured)
    return path


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('operation', choices=('list', 'fetch'))
    parser.add_argument('identifier', nargs='?')
    parser.add_argument('cache', nargs='?', type=Path)
    args = parser.parse_args()
    try:
        if args.operation == 'list':
            for key, entry in catalogue().items():
                print(key, entry['kind'], entry['role'], sep='\t')
        elif args.identifier is None or args.cache is None:
            parser.error('fetch requires ID and CACHE_DIRECTORY')
        else:
            entry = catalogue()[args.identifier]
            print(fetch(args.identifier, args.cache/entry['filename']))
    except (ValueError, KeyError, OSError) as exc:
        parser.error(str(exc))
