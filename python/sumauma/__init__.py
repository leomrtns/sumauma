"""Global protein alignment using the native sumauma library."""

from typing import NamedTuple

from . import _native


class Alignment(NamedTuple):
    """Optimal score and gapped residue rows, with optional matching 3Di rows."""

    score: float
    first: str
    second: str
    first_3di: str | None
    second_3di: str | None


def align(first, second, *, three_di=None, embeddings=None,
          match=2.0, mismatch=-1.0, gap_open=3.0, gap_extend=1.0):
    """Globally align two nonempty strings of ungapped ASCII letters.

    Pass three_di=(states_a, states_b) to score state identity instead of
    residue identity, or embeddings=(rows_a, rows_b) for cosine similarity
    between finite nonzero vectors, one per residue. Cosine ignores match
    and mismatch. A gap of length k costs gap_open + (k - 1) * gap_extend.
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
    return Alignment(*_native.align(first, second, states_a, states_b, rows_a, rows_b,
                                    match, mismatch, gap_open, gap_extend))
