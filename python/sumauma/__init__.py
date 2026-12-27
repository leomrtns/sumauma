"""Pairwise alignment of symbol sequences and numerical representations."""

from itertools import islice
from typing import NamedTuple

from . import _native
from ._native import protein_matrix


class Alignment(NamedTuple):
    """Optimal score and gapped rows, with optional matching 3Di rows."""

    score: float
    first: str | None
    second: str | None
    first_3di: str | None
    second_3di: str | None


class AlignmentPath(NamedTuple):
    """Zero-based half-open input spans and one operation per alignment column."""

    alignment: Alignment
    first_start: int
    first_end: int
    second_start: int
    second_end: int
    operations: str

    def pairs(self):
        """Yield zero-based pairs of source indices for matched columns."""
        i, j = self.first_start, self.second_start
        for op in self.operations:
            if op == "M":
                yield i, j
            if op != "I":
                i += 1
            if op != "D":
                j += 1


def _options(*, mode="global", matrix=None, match=2.0, mismatch=-1.0,
             gap_open=3.0, gap_extend=1.0, cosine_offset=0.0):
    return mode, matrix, match, mismatch, gap_open, gap_extend, cosine_offset


def align_path(first, second, *, three_di=None, embeddings=None, **options):
    """Like align, with coordinates and an M/D/I path consuming both/first/second.

    Pass None for both labels and embeddings=(x, y) for vector sequences
    without residue names. Use pairs() to recover matched indices.
    """
    states_a = states_b = rows_a = rows_b = None
    if three_di is not None and embeddings is not None:
        raise ValueError("choose either three_di or embeddings")
    if three_di is not None:
        if isinstance(three_di, str):
            raise TypeError("three_di must be a pair of strings")
        states_a, states_b = three_di
        if not isinstance(states_a, str) or not isinstance(states_b, str):
            raise TypeError("three_di must be a pair of strings")
    if embeddings is not None:
        rows_a, rows_b = embeddings
        if rows_a is None or rows_b is None:
            raise ValueError("two embedding matrices are required")
    raw, *path = _native.align(first, second, states_a, states_b, rows_a, rows_b, _options(**options))
    return AlignmentPath(Alignment(*raw), *path)


def align(first, second, *, three_di=None, embeddings=None, mode="global", matrix=None,
          match=2.0, mismatch=-1.0, gap_open=3.0, gap_extend=1.0, cosine_offset=0.0):
    """Align two nonempty strings of ungapped ASCII letters.

    Choose global, local or semiglobal (fit first into second). Supply
    three_di=(states_a, states_b) to score states instead of residues.
    matrix=(alphabet, rows) replaces match and mismatch. Alternatively,
    embeddings=(rows_a, rows_b) scores nonzero vectors by cosine minus
    cosine_offset. A gap of length k costs gap_open + (k - 1) * gap_extend.
    """
    return align_path(first, second, three_di=three_di, embeddings=embeddings, mode=mode,
                      matrix=matrix, match=match, mismatch=mismatch, gap_open=gap_open,
                      gap_extend=gap_extend, cosine_offset=cosine_offset).alignment


def score_many(query, targets, *, vectors=False, **options):
    """Return scores in target order, without traceback.

    Pass strings (residues or states), or set vectors=True and provide a
    query matrix and an iterable of target matrices. Scoring options match
    align(). Stream targets in bounded groups to limit native copies.
    """
    if isinstance(targets, str):
        raise TypeError("expected an iterable of sequences, not a single string")
    settings = _options(**options)
    iterator = iter(targets)
    scores = []
    while True:
        group = tuple(islice(iterator, 16 if vectors else 1024))
        if group or not scores:
            scores.extend(_native.score_many(query, group, vectors, settings))
        if not group:
            return scores
