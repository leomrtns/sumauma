"""Small explicit probabilistic models for alignments and measured signals."""
from math import log
from typing import NamedTuple
from . import _native


class GaussianInverse:
    """Prepare y=A*z+epsilon with a spherical Gaussian prior and white noise.

    Operator rows are measured channels, columns are latent coefficients.
    Reuse for spectra with the same basis, instrument and noise variance.
    """
    def __init__(self, operator, noise_variance, prior_variance=1):
        self._plan, self.covariance = _native.gaussian_prepare(operator, noise_variance, prior_variance)

    def predict(self, observations):
        """Return the posterior coefficient mean using the prepared gain."""
        return _native.gaussian_predict(self._plan, [[y] for y in observations], 0, 0)[0]

    def sample(self, observations, draws=1, seed=0):
        """Return joint posterior draws including cross-coefficient dependence."""
        if draws < 1 or not 0 <= seed < 2**64:
            raise ValueError("draws must be positive and seed an unsigned 64-bit integer")
        return _native.gaussian_predict(self._plan, [[y] for y in observations], draws, seed)


def posterior_linear_gaussian(observations, operator, noise_variance, prior_variance=1):
    """Return mean and full covariance for one Gaussian inverse problem."""
    inverse = GaussianInverse(operator, noise_variance, prior_variance)
    return inverse.predict(observations), inverse.covariance


class CorrespondencePosterior(NamedTuple):
    """Log likelihood of strings and posterior correspondence probabilities."""
    log_likelihood: float
    matches: tuple[tuple[float, ...], ...]


def correspondence_posterior(log_pairs, first_log_emissions, second_log_emissions, *,
                             start=(0.9, 0.05, 0.05),
                             transitions=((0.88, 0.05, 0.05), (0.28, 0.70, 0), (0.28, 0, 0.70)),
                             end=(0.02, 0.02, 0.02)):
    """Sum pair-HMM indel paths with M,D,I transitions and termination.

    Supply joint log emission probabilities for pairs and marginal logs for
    gap-emitted symbols. Each transition row plus end sums to one. Opposite
    gaps are forbidden. Calibration depends on the model and training data.
    """
    raw = _native.pair_hmm_posterior(log_pairs, [[p] for p in first_log_emissions],
                                    [[p] for p in second_log_emissions],
                                    transitions, [start], [end])
    return CorrespondencePosterior(*raw)


def symbol_correspondence(first, second, joint, alphabet, frequencies=None, **options):
    """Use fixed joint emissions over a discrete alphabet.

    At branch length t, joint[a,b]=pi[a]*P[a,b](t) supplies paired emissions.
    This neither estimates t nor derives the gap probabilities from t.
    """
    states = len(alphabet)
    if not states or len(set(alphabet)) != states:
        raise ValueError("provide a distinct alphabet")
    frequencies = tuple([1 / states] * states if frequencies is None else frequencies)
    table = tuple(tuple(row) for row in joint)
    if len(table) != states or any(len(row) != states for row in table):
        raise ValueError("joint table must match the alphabet")
    if len(frequencies) != states or any(not 0 < p <= 1 for p in frequencies) or abs(sum(frequencies) - 1) > 1e-12:
        raise ValueError("frequencies must be positive and sum to one")
    if any(not 0 <= p <= 1 for row in table for p in row) or abs(sum(map(sum, table)) - 1) > 1e-12:
        raise ValueError("joint probabilities must sum to one")
    indices = {symbol: i for i, symbol in enumerate(alphabet)}
    try:
        a, b = ([indices[c] for c in sequence] for sequence in (first, second))
    except KeyError as exc:
        raise ValueError(f"unknown symbol {exc.args[0]!r}") from None
    return correspondence_posterior([[log(table[i][j]) if table[i][j] else -float("inf") for j in b] for i in a],
                                     [log(frequencies[i]) for i in a], [log(frequencies[j]) for j in b], **options)


def cross_correlate(first, second):
    """Raw sums at lags 1-len(first) through len(second)-1, no scaling."""
    return _native.cross_correlate(first, second)[0]


def protein_correspondence(first, second, distance, model="lg", **hmm_options):
    """Use Curupixa LG/WAG emissions pi[a]*P[a,b](distance).

    Distance is expected substitutions per residue. Gap probabilities remain
    explicit HMM parameters. No branch length or tree is estimated here.
    """
    # Unicode case folding can change the number of symbols. Reject such
    # inputs before translating residue letters to preserve coordinates.
    if any(not isinstance(row, str) or not row.isascii() or not row.isalpha() for row in (first, second)):
        raise ValueError("expected nonempty ungapped ASCII protein sequences")
    joint, frequencies = _native.protein_emissions(model, distance)
    return symbol_correspondence(first.upper(), second.upper(), joint,
                                  "ARNDCQEGHILKMFPSTWYV", frequencies[0], **hmm_options)


class LearnedGaussianInverse:
    """Fit a small shared PCA representation, then condition on an instrument.

    Training rows must be separate complete signals on a shared calibrated
    axis. Fit on independent samples, then freeze rank and prior variance
    before evaluating new instruments or samples.
    """

    def __init__(self, training, operator, noise_variance, *, rank=3, prior_variance=1):
        from math import fsum, isfinite
        basis = _native.fit_basis(training, rank)
        self.mean, self.components = _native.basis_parameters(basis)
        width = len(self.mean)
        operator = tuple(tuple(row) for row in operator)
        if (not operator or any(len(row) != width or any(not isfinite(x) for x in row) for row in operator)):
            raise ValueError("operator must have one column per training channel")
        # The instrument sees the prior mean as well as the latent basis.
        # Omitting this offset would fit baseline intensity with latent noise.
        self.offset = tuple(fsum(x * m for x, m in zip(row, self.mean)) for row in operator)
        projected = [[fsum(row[j] * self.components[j][k] for j in range(width))
                      for k in range(rank)] for row in operator]
        self.inverse = GaussianInverse(projected, noise_variance, prior_variance)

    def predict(self, observations):
        """Return reconstructed signal mean and marginal posterior variances.

        The uncertainty covers coefficients in the fitted subspace. It omits
        discarded basis directions and uncertainty in training the basis.
        """
        from math import fsum
        observations = tuple(observations)
        if len(observations) != len(self.offset):
            raise ValueError("one observation per instrument row is required")
        coefficients = self.inverse.predict([y - b for y, b in zip(observations, self.offset)])
        covariance = self.inverse.covariance
        reconstructed, variances = [], []
        for mean, row in zip(self.mean, self.components):
            reconstructed.append(mean + fsum(a * z for a, z in zip(row, coefficients)))
            variance = fsum(row[i] * covariance[i][j] * row[j] for i in range(len(row)) for j in range(len(row)))
            variances.append(max(0, variance))
        return tuple(reconstructed), tuple(variances)
