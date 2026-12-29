"""Finite-state sequence evolution with branch times, block indels and truth.

The experimental engine uses uniformisation of an arbitrary finite CTMC and
Gillespie scheduling of insertions and deletions. No model runtime or NumPy
is needed. See docs/simulation.md for rates, boundary rules and validation.
"""
from bisect import bisect_right
from dataclasses import dataclass, asdict
from math import fsum, isfinite
from random import Random
import argparse
import json
from pathlib import Path

from . import _native


@dataclass(frozen=True)
class StateModel:
    """Alphabet, generator Q and root/inserted-state distribution in that order.

    Q determines time units and need not be reversible or have unit mean rate.
    Root probabilities need not be stationary for a caller-supplied model.
    """
    alphabet: tuple
    rates: tuple
    frequencies: tuple
    name: str = "custom"

    def __post_init__(self):
        alphabet = tuple(self.alphabet)
        rates = tuple(tuple(float(x) for x in row) for row in self.rates)
        frequencies = tuple(float(x) for x in self.frequencies)
        n = len(alphabet)
        if (not 1 <= n <= 256 or len(set(alphabet)) != n or any(x is None for x in alphabet)
                or len(rates) != n or any(len(row) != n for row in rates)
                or len(frequencies) != n or any(not isfinite(x) or x < 0 for x in frequencies)
                or abs(fsum(frequencies)-1) > 1e-12):
            raise ValueError("expected a distinct alphabet, square rates and normalised root frequencies")
        for i, row in enumerate(rates):
            if (any(not isfinite(x) or (j != i and x < 0) for j, x in enumerate(row)) or row[i] > 0
                    or abs(fsum(row)) > 1e-12 * abs(row[i])):
                raise ValueError("rate rows must have nonnegative off-diagonals and sum to zero")
        object.__setattr__(self, "alphabet", alphabet)
        object.__setattr__(self, "rates", rates)
        object.__setattr__(self, "frequencies", frequencies)

    @classmethod
    def equal(cls, alphabet="ACGT"):
        """Upstream equal rates with one expected change/site/unit at stationarity."""
        rates, frequencies = _native.simulation_model("equal", len(alphabet))
        return cls(tuple(alphabet), rates, frequencies[0], "equal")

    @classmethod
    def protein(cls, model="wag"):
        """Use Curupixa WAG or LG in canonical amino-acid order."""
        rates, frequencies = _native.simulation_model(model, 20)
        return cls(tuple("ARNDCQEGHILKMFPSTWYV"), rates, frequencies[0], model)


@dataclass(frozen=True)
class LengthModel:
    """Finite probabilities for lengths 1..K, shared or separate for I and D."""
    probabilities: tuple = (1.0,)

    def __post_init__(self):
        values = tuple(float(x) for x in self.probabilities)
        if not values or any(not isfinite(p) or p < 0 for p in values) or abs(fsum(values)-1) > 1e-12:
            raise ValueError("length probabilities must be finite, nonnegative and sum to one")
        object.__setattr__(self, "probabilities", values)

    @property
    def mean(self):
        return fsum(k*p for k, p in enumerate(self.probabilities, 1))

    @classmethod
    def geometric(cls, mean=3, maximum=30):
        """Geometric law conditioned on length <= maximum; report its actual mean."""
        if not isfinite(mean) or mean < 1 or not isinstance(maximum, int) or maximum < 1:
            raise ValueError("expected mean >=1 and positive maximum")
        if mean == 1:
            return cls()
        p = 1/mean
        values = [p * (1-p)**k for k in range(maximum)]
        total = fsum(values)
        return cls(tuple(x/total for x in values))


@dataclass(frozen=True)
class Site:
    """One inherited homology identifier and its index into the model alphabet."""
    identifier: int
    state: int


@dataclass(frozen=True)
class Event:
    """Branch-relative time and immutable site IDs; D length includes overhang."""
    node: int
    time: float
    kind: str
    sites: tuple
    before: tuple
    after: tuple
    position: int
    proposed_length: int


@dataclass
class Simulation:
    """True histories and independent post-evolution observation masks.

    Nodes and events contain state indices. alignment() returns the supplied
    alphabet labels, with None for a gap. IDs preserve homology after masking.
    """
    model: StateModel
    tree: tuple
    nodes: dict
    events: tuple
    order: tuple
    masks: dict
    metadata: dict

    @property
    def tips(self):
        internal = {parent for parent, _, _ in self.tree if parent >= 0}
        return {name: node for node, (_, name, _) in enumerate(self.tree) if node not in internal}

    @property
    def columns(self):
        """IDs present in at least one true tip, in generating alignment order."""
        alive = {site.identifier for node in self.tips.values() for site in self.nodes[node]}
        return tuple(identifier for identifier in self.order if identifier in alive)

    def alignment(self, observed=False, include_extinct=False):
        """Project tips onto true columns; masking does not alter generating truth."""
        rows = {}
        columns = self.order if include_extinct else self.columns
        for name, node in self.tips.items():
            row = {site.identifier: self.model.alphabet[site.state] for site in self.nodes[node]}
            if observed:
                row = {identifier: value for identifier, value in row.items() if identifier not in self.masks[node]}
            rows[name] = tuple(row.get(identifier) for identifier in columns)
        return rows

    def sequences(self, observed=False):
        """Return ungapped label sequences after optional observation deletion."""
        return {name: tuple(x for x in row if x is not None) for name, row in self.alignment(observed).items()}

    def write(self, folder):
        """Write truth.json and true/observed FASTA in a fresh directory.

        FASTA needs one-character labels and whitespace-free names. General
        JSON-serialisable categorical labels remain usable through truth.json.
        """
        target = Path(folder)
        target.mkdir(parents=True, exist_ok=False)
        payload = dict(metadata=self.metadata, model=asdict(self.model), tree=self.tree,
                       order=self.order, alignment_columns=self.columns, nodes={str(k): [asdict(s) for s in v] for k,v in self.nodes.items()},
                       events=[asdict(e) for e in self.events], masks={str(k): sorted(v) for k,v in self.masks.items()})
        (target / "truth.json").write_text(json.dumps(payload, allow_nan=False, indent=2)+"\n", encoding="utf-8")
        if any(not isinstance(x, str) or len(x) != 1 or not x.isascii() or not x.isalpha() for x in self.model.alphabet):
            return
        if any(not name or any(c.isspace() for c in name) for name in self.tips):
            raise ValueError("FASTA names must be nonempty without whitespace; truth.json was written")
        for observed in (False, True):
            rows = self.alignment(observed)
            prefix = "observed" if observed else "true"
            for aligned in (False, True):
                with (target / (prefix + ("_aligned.fasta" if aligned else ".fasta"))).open("w") as output:
                    for name, row in rows.items():
                        symbols = ("-" if x is None else x for x in row) if aligned else (x for x in row if x is not None)
                        output.write(">"+name+"\n"+"".join(symbols)+"\n")


def _cumulative(weights):
    """Prepare fixed-order categorical draws without changing their rate scale."""
    total, result = 0.0, []
    for weight in weights:
        total += weight
        result.append(total)
    return result


def _choose(rng, cumulative):
    """Draw in a fixed categorical order, including zero-probability entries."""
    return min(bisect_right(cumulative, rng.random()*cumulative[-1]), len(cumulative)-1)


def simulate(tree, *, model=None, root_length=100, root=None, insertion_rate=0.02, deletion_rate=0.02,
             insertion_lengths=None, deletion_lengths=None, missing_probability=0,
             seed=0, max_events=1000000, max_sites=1000000):
    """Simulate a rooted Newick tree with all non-root branch lengths supplied.

    Insertion event rate is lambda*(L+1). A block of length k has L+k-1
    overlapping deletion starts, each at rate mu*p(k). Boundary overhangs
    are clipped. Uniformisation adds substitution proposals at nu*L, with
    rejection probability 1+Q[state,state]/nu. This represents the finite
    CTMC exactly in continuous time, up to arithmetic and PRNG resolution.
    Resource limits raise errors and never return truncated histories.
    """
    model = StateModel.equal() if model is None else model
    insertion_lengths = LengthModel.geometric() if insertion_lengths is None else insertion_lengths
    deletion_lengths = insertion_lengths if deletion_lengths is None else deletion_lengths
    for rate in (insertion_rate, deletion_rate):
        if not isfinite(rate) or rate < 0:
            raise ValueError("indel rates must be finite and nonnegative")
    if not isfinite(missing_probability) or not 0 <= missing_probability <= 1:
        raise ValueError("missing_probability must lie in [0,1]")
    if (not isinstance(root_length, int) or root_length < 0 or not isinstance(seed, int)
            or not isinstance(max_events, int) or max_events < 1 or not isinstance(max_sites, int) or max_sites < 1):
        raise ValueError("invalid length, seed or resource bound")
    branches = _native.simulation_tree(tree)
    rng = Random(seed)
    observed_rng = Random(str(seed)+":missing")
    frequencies = _cumulative(model.frequencies)
    if root is None:
        if root_length > max_sites:
            raise ValueError("root exceeds max_sites")
        initial = [Site(i, _choose(rng, frequencies)) for i in range(root_length)]
    else:
        indices = {label: i for i,label in enumerate(model.alphabet)}
        try:
            initial = [Site(i, indices[label]) for i,label in enumerate(root)]
        except KeyError as exc:
            raise ValueError(f"unknown root state {exc.args[0]!r}") from None
        if len(initial) > max_sites:
            raise ValueError("root exceeds max_sites")
    order = list(range(len(initial)))
    next_id = len(initial)
    nu = max(-row[i] for i,row in enumerate(model.rates))
    transitions = []
    if nu:
        for i, row in enumerate(model.rates):
            transitions.append(_cumulative([max(0, (1 if i == j else 0) + rate/nu) for j,rate in enumerate(row)]))
    insert_cdf = _cumulative(insertion_lengths.probabilities)
    deletion_mean = deletion_lengths.mean
    roots = [i for i,(parent,_,_) in enumerate(branches) if parent == -1]
    if len(roots) != 1:
        raise ValueError("expected one root")
    children = [[] for _ in branches]
    for node, (parent, _, _) in enumerate(branches):
        if parent >= 0:
            children[parent].append(node)
    root_id = roots[0]
    nodes = {root_id: tuple(initial)}
    pending = list(reversed(children[root_id]))
    events = []
    proposals = 0
    # Explicit traversal avoids a Python recursion limit on ladder trees.
    while pending:
        node = pending.pop()
        parent, _, duration = branches[node]
        current = list(nodes[parent])
        time = 0.0
        while time < duration:
            length = len(current)
            rates = (nu*length, insertion_rate*(length+1),
                     deletion_rate*(length+deletion_mean-1) if length else 0)
            total = fsum(rates)
            if not isfinite(total):
                raise OverflowError("total event rate overflow")
            if not total:
                break
            wait = rng.expovariate(total)
            if time+wait > duration:
                break
            if time+wait <= time:
                raise ArithmeticError("event clock cannot advance at this scale")
            time += wait
            proposals += 1
            if proposals > max_events:
                raise RuntimeError("max_events exceeded")
            event_type = _choose(rng, _cumulative(rates))
            if event_type == 0:
                position = rng.randrange(length)
                old = current[position]
                state = _choose(rng, transitions[old.state])
                if state == old.state:
                    continue
                current[position] = Site(old.identifier, state)
                events.append(Event(node,time,"S",(old.identifier,),(old.state,),(state,),position,1))
            elif event_type == 1:
                count = _choose(rng, insert_cdf)+1
                if next_id+count > max_sites:
                    raise RuntimeError("max_sites exceeded")
                position = rng.randrange(length+1)
                added = [Site(next_id+i, _choose(rng,frequencies)) for i in range(count)]
                # A shared total column order is extended at an inherited anchor.
                # Concurrent insertions on different branches retain distinct IDs.
                anchor = (order.index(current[position].identifier) if position < length else
                          order.index(current[-1].identifier)+1 if current else len(order))
                identifiers = tuple(site.identifier for site in added)
                order[anchor:anchor] = identifiers
                current[position:position] = added
                next_id += count
                events.append(Event(node,time,"I",identifiers,(),tuple(s.state for s in added),position,count))
            else:
                # Weight k by its number of overlapping starts. Sampling p(k)
                # directly would underrepresent long deletions near boundaries.
                deletion_weights = [p*(length+k-1) for k,p in enumerate(deletion_lengths.probabilities,1)]
                count = _choose(rng,_cumulative(deletion_weights))+1
                position = rng.randrange(1-count,length)
                stop = min(length,position+count)
                start = max(0,position)
                removed = current[start:stop]
                del current[start:stop]
                events.append(Event(node,time,"D",tuple(s.identifier for s in removed),
                                    tuple(s.state for s in removed),(),position,count))
        nodes[node] = tuple(current)
        pending.extend(reversed(children[node]))
    leaves = [i for i in range(len(branches)) if not children[i]]
    masks = {node: frozenset(s.identifier for s in nodes[node] if observed_rng.random() < missing_probability)
             for node in leaves}
    metadata = dict(engine="uniformised-ctmc-overlap-indels-v1", tree=tree, seed=seed,
                    root_length=len(initial), insertion_rate=insertion_rate, deletion_rate=deletion_rate,
                    insertion_lengths=insertion_lengths.probabilities, deletion_lengths=deletion_lengths.probabilities,
                    missing_probability=missing_probability, time_units="inverse units of supplied Q",
                    uniformisation_proposals=proposals, max_events=max_events,max_sites=max_sites)
    return Simulation(model,tuple(branches),nodes,tuple(events),tuple(order),masks,metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree", help="rooted Newick with explicit nonnegative edge lengths")
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--model", choices=("dna","protein","wag","lg"), default="dna")
    parser.add_argument("--length", type=int, default=100)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--insertion-rate", type=float, default=.02)
    parser.add_argument("--deletion-rate", type=float, default=.02)
    parser.add_argument("--indel-mean", type=float, default=3)
    parser.add_argument("--maximum-indel", type=int, default=30)
    parser.add_argument("--missing", type=float, default=0)
    args = parser.parse_args()
    try:
        model = (StateModel.equal("ACGT") if args.model == "dna" else StateModel.equal("ARNDCQEGHILKMFPSTWYV")
                 if args.model == "protein" else StateModel.protein(args.model))
        result = simulate(args.tree,model=model,root_length=args.length,seed=args.seed,
                          insertion_rate=args.insertion_rate,deletion_rate=args.deletion_rate,
                          insertion_lengths=LengthModel.geometric(args.indel_mean,args.maximum_indel),
                          missing_probability=args.missing)
        result.write(args.output)
    except (ValueError,RuntimeError,OverflowError,ArithmeticError,NotImplementedError,OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
