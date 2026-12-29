"""Learn compact local representations on designated training families."""

from array import array
from dataclasses import KW_ONLY, dataclass, field
from typing import NamedTuple

from . import _native, fit_codebook, quantise


def _letters(text):
    """A gap, ambiguous punctuation or whitespace would shift the coordinates."""
    return isinstance(text, str) and text.isascii() and text.isalpha()


@dataclass(frozen=True)
class Unit:
    """One evolutionary unit with coordinates in a supplied full protein.

    Set start and end to a zero-based half-open domain interval. Attach
    tracks for the entire protein. A source identifies how they were made.
    Gene, isoform and domain identifiers remain separate annotations.
    """

    unit_id: str
    family_id: str
    sequence: str
    _: KW_ONLY
    gene_id: str | None = None
    isoform_id: str | None = None
    domain_id: str | None = None
    start: int = 0
    end: int | None = None
    three_di: str | None = None
    vectors: object = field(default=None, repr=False, compare=False)
    source: str | None = None

    def __post_init__(self):
        """Check all tracks against the same ungapped coordinate system."""
        if not _letters(self.sequence):
            raise ValueError("expected an ungapped sequence of ASCII letters")
        for label in (self.unit_id, self.family_id, self.gene_id, self.isoform_id, self.domain_id, self.source):
            if label is not None and (not isinstance(label, str) or not label.strip()):
                raise ValueError("identifiers and source must be nonempty strings")
        if self.unit_id is None or self.family_id is None:
            raise ValueError("unit_id and family_id are required")
        n = len(self.sequence)
        if self.end is None:
            object.__setattr__(self, "end", n)
        if type(self.start) is not int or type(self.end) is not int or not 0 <= self.start < self.end <= n:
            raise ValueError("invalid unit interval")
        if (self.start or self.end != n) and self.domain_id is None:
            raise ValueError("a subinterval requires a domain_id")
        if self.three_di is not None and (not _letters(self.three_di) or len(self.three_di) != n):
            raise ValueError("expected one 3Di letter per residue")
        if self.vectors is not None and len(self.vectors) != n:
            raise ValueError("expected one feature row per residue")
        if self.source is None and (self.three_di is not None or self.vectors is not None):
            raise ValueError("identify the source of the supplied tracks")

    @property
    def residues(self):
        """Return only the unit, preserving case and the parent sequence."""
        return self.sequence[self.start:self.end]


def context_windows(rows, radius=1):
    """Concatenate ordered neighbouring feature rows, with zero padding."""
    return _native.context_rows(rows, radius, None)


def minimisers(data, k, window):
    """Return start offsets of changing minima over windows of k-mer hashes."""
    return _native.minimisers(data, k, window)


def pair_scores(first, second, states, pseudocount=0.5):
    """Symmetric natural log odds from two equal-length strings of paired bytes."""
    return _native.pair_scores(first, second, states, pseudocount)


# A fixed ASCII order keeps held-out letters in the same feature space.
_ONE_HOT = {chr(65 + i): tuple(float(i == j) for j in range(26)) for i in range(26)}


def _windows(unit, representation, radius, source):
    """Slice before expansion so windows cannot read across unit boundaries."""
    if representation != "residues" and unit.source != source:
        raise ValueError("training and evaluation tracks must have the same source")
    if representation == "vectors" and unit.vectors is not None:
        rows = unit.vectors[unit.start:unit.end]
    elif representation == "residues" or (representation == "three_di" and unit.three_di is not None):
        text = unit.residues if representation == "residues" else unit.three_di[unit.start:unit.end]
        rows = [_ONE_HOT[letter] for letter in text.upper()]
    else:
        raise ValueError("every unit needs the chosen representation (residues, three_di or vectors)")
    return context_windows(rows, radius)


class EncodedUnit(NamedTuple):
    """Projected rows and byte labels in local coordinates with parent provenance."""

    unit: Unit
    vectors: tuple
    codes: bytes


@dataclass(frozen=True)
class Context:
    """Shared training basis and codebook, optionally with a learned score table."""

    representation: str
    source: str | None
    radius: int
    centres: tuple
    scores: tuple | None
    training_ids: frozenset
    _basis: object = field(repr=False)

    def transform(self, unit):
        """Apply the fixed basis and centres to a held-out evolutionary unit."""
        if self.training_ids.intersection(_groups(unit)):
            raise ValueError("evaluation shares a unit, family, gene or isoform with training")
        windows = _windows(unit, self.representation, self.radius, self.source)
        vectors = _native.context_rows(windows, 0, self._basis)
        return EncodedUnit(unit, vectors, quantise(vectors, self.centres))


def _groups(unit):
    """Use separate namespaces so, for example, a gene ID cannot alias a family."""
    for name in ("unit_id", "family_id", "gene_id", "isoform_id"):
        label = getattr(unit, name)
        if label is not None:
            yield name, label


def _training_scores(pairs, records, states, pseudocount):
    """Collect only strictly increasing correspondences in annotated units."""
    first, second = bytearray(), bytearray()
    for left, right, matches in pairs:
        if left not in records or right not in records or left == right:
            raise ValueError("each reference pair must name two distinct training units")
        a, x = records[left]
        b, y = records[right]
        if a.family_id != b.family_id:
            raise ValueError("reference pairs must be within a training family")
        previous_i = previous_j = -1
        for i, j in matches:
            if (type(i) is not int or type(j) is not int or
                    not previous_i < i < len(x) or not previous_j < j < len(y)):
                raise ValueError("reference indices must increase within both units")
            first.append(x[i])
            second.append(y[j])
            previous_i, previous_j = i, j
    return pair_scores(bytes(first), bytes(second), states, pseudocount)


def fit_context(training, *, representation="residues", radius=1, rank=4, states=8,
                iterations=10, pairs=None, pseudocount=0.5):
    """Learn PCA and a spherical codebook from the pooled windows of training units.

    Select residues, three_di or vectors. Optionally supply reference pairs
    (left_id, right_id, matches) where matches gives zero-based pairs of
    indices relative to each unit. Keep entire families out for evaluation.
    """
    units = tuple(training)
    if not units or len({u.unit_id for u in units}) != len(units):
        raise ValueError("provide training units with unique unit_id values")
    source = None if representation == "residues" else units[0].source
    # Avoid retaining Python floats for every coordinate in the pooled
    # training matrix. Only one unit needs an expanded Python window array.
    data = array("d")
    width = None
    for unit in units:
        rows = _windows(unit, representation, radius, source)
        if width is not None and len(rows[0]) != width:
            raise ValueError("inconsistent training feature widths")
        width = len(rows[0])
        for row in rows:
            data.extend(row)
    pooled = memoryview(data).cast("B").cast("d", shape=(len(data) // width, width))
    basis = _native.fit_basis(pooled, rank)
    projected = _native.context_rows(pooled, 0, basis)
    centres = fit_codebook(projected, states, iterations)
    scores = None
    if pairs is not None:
        # Split the pooled byte codes at the exact training boundaries
        # before looking up reference indices relative to each unit.
        labels = quantise(projected, centres)
        records = {}
        start = 0
        for unit in units:
            end = start + unit.end - unit.start
            records[unit.unit_id] = unit, labels[start:end]
            start = end
        scores = _training_scores(pairs, records, states, pseudocount)
    groups = frozenset(group for unit in units for group in _groups(unit))
    return Context(representation, source, radius, centres, scores, groups, basis)
