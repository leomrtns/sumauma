"""Check citation metadata or synchronise it from the canonical CMake version.

Run --write after changing project(VERSION) and optionally supply --date on
an actual release. Without --date, a stale release date is removed when the
version changes. This never creates a tag, commits or publishes a release.
"""
import argparse
from datetime import date
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def project_version(root=ROOT):
    """Read the same constrained version expression as Python packaging."""
    text = (root / 'CMakeLists.txt').read_text(encoding='utf-8')
    match = re.search(r'project\(sumauma VERSION (?P<value>[0-9]+\.[0-9]+\.[0-9]+) LANGUAGES C\)', text)
    if not match:
        raise ValueError('expected project(sumauma VERSION major.minor.patch LANGUAGES C)')
    return match['value']


def citation_metadata(root=ROOT, *, write=False, released=None, tag=None):
    """Maintain only release fields, preserving human-authored citation content."""
    version = project_version(root)
    if tag is not None and tag != 'v'+version:
        raise ValueError(f'tag must be v{version}')
    path = root / 'CITATION.cff'
    original = path.read_text(encoding='utf-8')
    match = re.search(r'^version:\s*[\'\"]?([0-9]+\.[0-9]+\.[0-9]+)[\'\"]?\s*$', original, re.MULTILINE)
    if not match:
        raise ValueError('expected one simple citation version')
    updated = original[:match.start()] + f'version: {version}' + original[match.end():]
    if released is not None:
        date.fromisoformat(released)
        updated = re.sub(r'^date-released:.*\n?', '', updated, flags=re.MULTILINE)
        updated = updated.replace(f'version: {version}', f'version: {version}\ndate-released: {released}', 1)
    elif match[1] != version:
        updated = re.sub(r'^date-released:.*\n?', '', updated, flags=re.MULTILINE)
    if write:
        path.write_text(updated, encoding='utf-8')
    elif updated != original:
        raise ValueError('citation differs from CMake; run python cmake/release.py --write')
    return version


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--check', action='store_true', help='check consistency without changing files (default)')
    parser.add_argument('--date', help='actual release date in YYYY-MM-DD form')
    parser.add_argument('--tag', help='require the release tag to match v<version>')
    args = parser.parse_args()
    if args.check and args.write:
        parser.error('choose --check or --write')
    try:
        print(citation_metadata(write=args.write, released=args.date, tag=args.tag))
    except ValueError as exc:
        parser.error(str(exc))
