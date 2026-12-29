"""Independent tiny-history sums and conditional Gaussian calculations."""
from itertools import product
import math
from random import Random
import unittest

from sumauma import GaussianInverse, posterior_linear_gaussian
from sumauma.inference import correspondence_posterior, cross_correlate, symbol_correspondence


class TestInference(unittest.TestCase):
    def test_gaussian_inverse(self):
        inverse = GaussianInverse([[1, 0], [0, 2]], 0.5, 2)
        self.assertAlmostEqual(inverse.covariance[0][0], 1 / 2.5)
        self.assertAlmostEqual(inverse.covariance[1][1], 1 / 8.5)
        self.assertEqual(inverse.covariance[0][1], 0)
        first = inverse.predict([2, 3])
        self.assertAlmostEqual(first[0], 4 / 2.5)
        self.assertAlmostEqual(first[1], 12 / 8.5)
        second = inverse.predict([4, 6])
        self.assertEqual(second, tuple(2 * value for value in first))
        mean, covariance = posterior_linear_gaussian([3], [[1, 1]], 1)
        self.assertAlmostEqual(mean[0], 1)
        self.assertAlmostEqual(mean[1], 1)
        self.assertAlmostEqual(covariance[0][0], 2 / 3)
        self.assertAlmostEqual(covariance[0][1], -1 / 3)
        draws = inverse.sample([2, 3], 12000, seed=31)
        self.assertEqual(inverse.sample([2, 3], 2, seed=31), draws[:2])
        for j in range(2):
            average = sum(row[j] for row in draws) / len(draws)
            variance = sum((row[j] - average)**2 for row in draws) / len(draws)
            self.assertAlmostEqual(average, first[j], delta=0.03)
            self.assertAlmostEqual(variance, inverse.covariance[j][j], delta=0.025)

    def test_measurement_units(self):
        # Rescale the instrument response, observations and noise standard
        # deviation together. Directly squaring 1e-200 would erase the signal.
        for scale in (1, 1e-150):
            plan = GaussianInverse([[1e-50 * scale]], scale * scale, 1e200)
            self.assertAlmostEqual(plan.predict([1e50 * scale])[0] / 1e100, 1)
            self.assertAlmostEqual(plan.covariance[0][0] / 1e100, 1)

    def test_gaussian_coverage(self):
        # Under the stated prior and noise, posterior intervals cover the
        # planted latent coefficient at the advertised ensemble frequency.
        rng = Random(671)
        inverse = GaussianInverse([[1], [2]], 0.25)
        covered = 0
        sd = math.sqrt(inverse.covariance[0][0])
        for _ in range(2000):
            latent = rng.gauss(0, 1)
            measured = [latent + rng.gauss(0, .5), 2*latent + rng.gauss(0, .5)]
            covered += abs(inverse.predict(measured)[0] - latent) < 1.96 * sd
        self.assertGreater(covered / 2000, .93)
        self.assertLess(covered / 2000, .97)

    def test_enumerate_histories(self):
        start = [.9, .05, .05]
        transitions = [[.88, .05, .05], [.28, .70, 0], [.28, 0, .70]]
        rng = Random(941)
        for m, n in product(range(1, 5), repeat=2):
            pairs = [[rng.uniform(.05, .3) for _ in range(n)] for _ in range(m)]
            first, second = [.5]*m, [.5]*n
            weights = []
            # Enumerate all legal state paths and sum their event weights,
            # without either dynamic-programming recurrence.
            def enumerate_paths(i, j, state, weight, matched):
                if i == m and j == n:
                    weights.append((weight * .02, matched))
                    return
                for next_state in range(3):
                    ni, nj = i + (next_state != 2), j + (next_state != 1)
                    if ni > m or nj > n:
                        continue
                    transition = start[next_state] if state is None else transitions[state][next_state]
                    if not transition:
                        continue
                    emission = pairs[i][j] if next_state == 0 else first[i] if next_state == 1 else second[j]
                    events = matched + [(i, j)] if next_state == 0 else matched
                    enumerate_paths(ni, nj, next_state, weight * transition * emission, events)
            enumerate_paths(0, 0, None, 1, [])
            likelihood = sum(w for w, _ in weights)
            posterior = correspondence_posterior([[math.log(p) for p in row] for row in pairs],
                                                  list(map(math.log, first)), list(map(math.log, second)))
            self.assertAlmostEqual(posterior.log_likelihood, math.log(likelihood))
            for i, row in enumerate(posterior.matches):
                self.assertLessEqual(sum(row), 1+1e-12)
                for j, observed in enumerate(row):
                    expected = sum(w for w, matches in weights if (i, j) in matches) / likelihood
                    self.assertAlmostEqual(observed, expected)
            for j in range(n):
                self.assertLessEqual(sum(row[j] for row in posterior.matches), 1+1e-12)

    def test_symbols_and_impossible(self):
        stopped = correspondence_posterior([[math.log(.3)]], [0], [0], start=(1, 0, 0),
                                            transitions=((0, 0, 0),) * 3, end=(1, 1, 1))
        self.assertEqual(stopped.log_likelihood, math.log(.3))
        self.assertEqual(stopped.matches, ((1,),))
        posterior = symbol_correspondence("AA", "A", [[.45, .05], [.05, .45]], "AB")
        self.assertAlmostEqual(posterior.matches[0][0], .045/.059)
        self.assertAlmostEqual(posterior.matches[1][0], .014/.059)
        with self.assertRaises(ValueError):
            correspondence_posterior([[-math.inf]], [-math.inf], [-math.inf])
        with self.assertRaises(ValueError):
            correspondence_posterior([[0]], [0], [0], end=(.1, .1, .1))
        with self.assertRaises(ValueError):
            symbol_correspondence("A", "B", [[1, 1], [1, 1]], "AB")

    def test_learned_inverse(self):
        from sumauma.inference import LearnedGaussianInverse, protein_correspondence
        trained = LearnedGaussianInverse([[0, 1], [2, 1], [4, 1]], [[1, 0], [0, 1]], .25, rank=1)
        mean, variance = trained.predict([3, 100])
        # The basis learned no variation in the second coordinate.
        self.assertAlmostEqual(mean[0], 2.8)
        self.assertEqual(mean[1], 1)
        self.assertAlmostEqual(variance[0], .2)
        self.assertEqual(variance[1], 0)
        with self.assertRaises(ValueError):
            protein_correspondence("ß", "SS", .2)
        try:
            posterior = protein_correspondence("AC", "AC", .2)
        except NotImplementedError:
            pass
        else:
            self.assertGreater(posterior.matches[0][0], .9)

    def test_raw_correlation(self):
        self.assertEqual(cross_correlate([[2], [3]], [[4], [5], [6]]), (12, 23, 28, 12))
        for args in [([[1]], 0), ([[float("nan")]], 1), ([], 1)]:
            with self.assertRaises(ValueError):
                GaussianInverse(*args)
        with self.assertRaises(ValueError):
            GaussianInverse([[1]], 1).predict([1, 2])


if __name__ == "__main__":
    unittest.main()
