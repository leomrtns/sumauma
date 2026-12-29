# Probabilistic correspondence and signal reconstruction

The two models here make uncertainty explicit while keeping computation on a CPU. One sums alignment paths under a specified pair hidden Markov model (pair-HMM). The other solves an inverse problem with a small Gaussian latent representation. Both expose the observation assumptions.

## Correspondence versus state change

A substitution model supplies $P_{ab}(t)$, the probability of state $b$ at an already corresponding site, conditional on state $a$ and branch length $t$. Curupixá provides these matrices, likelihoods and ancestral-state calculations. Correspondence probability asks whether positions $i$ and $j$ occupy the same ancestral position after marginalising insertions and deletions.

```python
from sumauma.inference import protein_correspondence, symbol_correspondence

p = protein_correspondence("AC", "AC", distance=0.2)
assert p.matches[0][0] > 0.9
q = symbol_correspondence("AA", "A", [[0.45, 0.05], [0.05, 0.45]], "AB")
assert abs(sum(row[0] for row in q.matches) - 1) < 1e-12
```

The protein helper uses Curupixá LG or WAG joint emissions $\pi_a P_{ab}(t)$ and gap emissions $\pi$. Distance is expected substitutions per residue. The helper does not fit distance or derive gap probabilities from it. The generic helper takes a joint probability table, alphabet and optional gap-emission frequencies. Pair-HMM inference is established probabilistic alignment. This implementation makes no claim of algorithmic novelty.

## Pair-HMM contract

Use `correspondence_posterior(log_pairs, first_log_emissions, second_log_emissions)` for another fitted emission model. `log_pairs` has shape $m$ by $n$. Gap-emission arrays have lengths $m$ and $n$. Each value is a log probability at most zero, with negative infinity permitted for impossible emissions. The caller supplies normalised distributions over the underlying alphabets. The routine validates only the entries for the observed symbols.

States M, D and I emit both symbols, the first only and the second only. Default initial probabilities are (0.9, 0.05, 0.05). Default transition rows are (0.88, 0.05, 0.05), (0.28, 0.70, 0) and (0.28, 0, 0.70). Each state terminates with probability 0.02. Transition rows plus terminal probabilities sum to one. Initial probabilities sum to one. Opposite gap transitions are forbidden. Terminal probabilities are positive. These defaults are illustrative and have no biological calibration.

For each arrival, the forward recurrence sums predecessor weights times transition and emission probabilities. The backward recurrence sums suffix probabilities including termination. The matched probability is $\exp(F_M(i+1,j+1)+B_M(i+1,j+1)-\log L)$. Computation uses log space. Origin and termination are explicit. Conditioning on complete strings can favour an initial match over an initial deletion even with repeated symbols. Each posterior row and column sums to at most one. Gap mass occupies the remainder.

The result gives `log_likelihood` of the two strings jointly with termination and the row-major `matches` probabilities. Impossible observations raise `ValueError`. Time and memory are $O(mn)$. The whole matrix is evaluated. Banding would restrict the path set and require reporting excluded mass.

Tests compare every posterior and likelihood with exhaustive histories for all shape combinations from one to four symbols. Calibration needs separate fitting and held-out evaluation. A softmax over uncalibrated cosine or merge scores does not define this model.

## A small Gaussian inverse

Suppose $y=A z+\epsilon$, with $\epsilon\sim N(0,\sigma^2 I)$ and $z\sim N(0,\tau^2 I)$. Operator $A$ can combine a learned spectral basis and a known instrument response. The posterior covariance and mean are

$$
C=(A^T A/\sigma^2+I/\tau^2)^{-1},\qquad \mu=C A^T y/\sigma^2.
$$

```python
from sumauma import GaussianInverse, posterior_linear_gaussian

mean, covariance = posterior_linear_gaussian([3], [[1, 1]], noise_variance=1)
assert abs(mean[0] - 1) < 1e-12
assert abs(covariance[0][1] + 1/3) < 1e-12

plan = GaussianInverse([[1, 0], [0, 2]], noise_variance=0.5, prior_variance=2)
mean = plan.predict([2, 3])
samples = plan.sample([2, 3], draws=100, seed=71)
assert len(samples) == 100
```

Prepare once and reuse the gain for spectra sharing an operator, prior and noise level. Changed assumptions require a new preparation. Full covariance preserves coefficient correlations. For basis $B$, reconstruct $B\mu$ and $BCB^T$. For centred training data, add the prior mean and its instrument-transformed offset separately. Coefficients are signed. Chemical mixture constraints are not implicit.

Preparation uses Curupixá Cholesky solves in coefficient space. With $n$ observations and $d$ coefficients, cost is $O(nd^2+d^3)$ time and $O(nd+d^2)$ storage. Prediction takes $O(nd)$. Sampling factorises the covariance and transforms normal draws, taking $O(d^3+s d^2)$ for $s$ samples. Fixed seeds reproduce joint draws. Invalid variances, dimensions and arithmetic are errors.

## Learn a compact signal basis

`LearnedGaussianInverse(training, operator, noise_variance, rank=3, prior_variance=1)` fits Curupixá PCA to complete training signals. Each training row is a signal on the same axis. Instrument rows are observed channels and columns are original signal channels. The model retains the training mean and reconstruction axes and accounts for the instrument-transformed mean before inversion.

```python
from sumauma.inference import LearnedGaussianInverse

plan = LearnedGaussianInverse([[0, 1], [2, 1], [4, 1]], [[1, 0], [0, 1]], 0.25, rank=1)
mean, variance = plan.predict([3, 100])
assert abs(mean[0] - 2.8) < 1e-12
assert mean[1] == 1 and variance[1] == 0
```

Training contained no variation in the second channel, so the model is certain there despite a contradictory observation. Report residuals and compare discarded training variation with measurement noise. Marginal variances exclude uncertainty in the fitted basis and all discarded directions. Freeze rank and prior variance before held-out evaluation. A changed measurement operator requires a new Gaussian preparation. The same basis can be reused.

## What comes from BAM?

[Bayesian Anything Model](https://bayesian-anything-model.github.io/) conditions a learned flow on measurements, a forward operator and noise. Its imaging network and weights are not used here. Its image results give no calibration guarantee for proteins or spectra. Transferable principles are operator conditioning, reuse across observations and explicit posterior sampling.

For this Gaussian model the conditional transport is exact, $z=\mu+L\eta$, with $LL^T=C$ and standard normal $\eta$. A learned low-rank basis reduces its dimension. This supplies a reference for a future small conditional surrogate. Such a surrogate needs to beat the prepared linear operator in cost while retaining coverage on held-out instruments and noise levels. A general neural flow remains a research direction.

The [Raman example](models.md#raman-registration) uses real licensed inputs and a simulated observation process. Its operator is known by construction. It is not an estimate of the real instrument response.

## C API and references

Include [inference.h](../include/sumauma/inference.h) and link `sumauma::sumauma`. Constructors borrow inputs for the call and return owned objects through `out`, set to null on failure. Matching destructors accept null. Prediction and sampling use disjoint caller-owned arrays. The [C tests](../tests/test_inference.c) demonstrate both models. Python copies numeric buffers before releasing the interpreter lock.

- Durbin et al. (1998), *Biological Sequence Analysis*, describe pair-HMM forward, backward and posterior alignment.
- [Spagnoletti et al., BAM](https://arxiv.org/abs/2609.39660v1) describe operator-conditioned learned posterior transport for imaging.
- [Rasmussen and Williams (2006), chapter 2](https://gaussianprocess.org/gpml/chapters/RW2.pdf) derive Gaussian conditioning and Bayesian linear models.
