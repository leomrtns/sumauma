"""Progressive profile alignments with explicit guides and measured refinement."""

from typing import NamedTuple

from . import GreedyResult, Merge, _native


class Profile(NamedTuple):
    """One internal node, before higher merges introduce further gaps.

    Sequence means include gaps as zeros. XYZ means exclude gaps. Occupancy
    is the fraction present. Variance is the trace of the population
    covariance among occupied observations.
    """

    mean: tuple[tuple[float, ...], ...]
    occupancy: tuple[float, ...]
    variance: tuple[float, ...]


class ProfileResult(NamedTuple):
    """Input-order rows, merge-order summaries and unshrunk leaf sum of pairs."""

    rows: tuple[str, ...]
    merges: tuple[Merge, ...]
    profiles: tuple[Profile, ...] | None
    objective_before: float
    objective_after: float
    proposed: int
    accepted: int

    def newick(self, names=None):
        """Quote names and render the final merge order without branch lengths."""
        return GreedyResult(self.rows, self.merges, None).newick(names)


def align_profiles(sequences, *, method="greedy", guide=None, embeddings=None, three_di=None,
                   gap_open=3, gap_extend=1, cosine_offset=0, uncertainty=None, rounds=None, keep_profiles=True):
    """Align a family of ungapped letters, optionally using per-position features.

    method='guide' follows average linkage on the leaf similarities or a
    user-supplied guide of ordered pairs of live node IDs. Leaves are
    0..n-1 and merge i creates n+i. 'greedy' rescores the new profile each
    round. 'uncertain' adds shrinkage (uncertainty defaults to 1). 'refined'
    starts with greedy and proposes rooted neighbour interchanges after the
    final merge (rounds defaults to 1). Explicit guide or uncertainty in
    refined mode changes its starting method. A move requires a higher
    projected leaf-pair objective after recomputing the entire alignment.

    Supply at most one of embeddings (equal-width vector matrices) and
    three_di (state strings matching sequence lengths). Both follow input
    order. The returned rows always carry the original letters.
    """
    if isinstance(sequences, str) or isinstance(three_di, str):
        raise TypeError("provide a collection with one entry per sequence")
    if embeddings is not None and three_di is not None:
        raise ValueError("choose either embeddings or 3Di states")
    if method not in ("guide", "greedy", "uncertain", "refined"):
        raise ValueError("method must be guide, greedy, uncertain or refined")
    if guide is not None and method not in ("guide", "refined"):
        raise ValueError("only guide and refined accept a guide")
    if uncertainty is not None and method not in ("uncertain", "refined"):
        raise ValueError("only uncertain and refined accept shrinkage")
    if rounds is not None and method != "refined":
        raise ValueError("only refined accepts refinement rounds")
    vectors = None if embeddings is None else tuple(embeddings)
    states = None if three_di is None else tuple(three_di)
    pairs = None if guide is None else tuple(tuple(pair) for pair in guide)
    if uncertainty is None:
        uncertainty = 1 if method == "uncertain" else 0
    if rounds is None:
        rounds = 1 if method == "refined" else 0
    rows, merges, profiles, before, after, proposed, accepted = _native.align_profiles(
        tuple(sequences), vectors, states, pairs, gap_open, gap_extend, cosine_offset,
        uncertainty, rounds, keep_profiles, method == "guide" and guide is None)
    summaries = None if profiles is None else tuple(Profile(*p) for p in profiles)
    return ProfileResult(rows, tuple(Merge(*m) for m in merges), summaries, before, after, proposed, accepted)


def superpose_profiles(result, coordinates):
    """Summarise fixed correspondences in XYZ space in each left child's frame.

    Pass a greedy or align_profiles result and one matrix of finite XYZ
    coordinates per leaf, in ungapped residue order. Each merge requires
    three or more matched points and a cross-covariance of rank at least
    two. Means and trace variances exclude gaps. Occupancy reports their
    complement. These descriptive summaries have no physical structure model.
    """
    paths = tuple((m.left, m.right, m.operations) for m in result.merges)
    return tuple(Profile(*p) for p in _native.superpose_profiles(paths, tuple(coordinates)))
