"""Register real Raman spectra and test a simulated inverse problem.

Install '.[raman]' and run python examples/raman.py build --download.
Add --image to use a 33.5 MB hyperspectral image, --save FILE.npz to keep
per-pixel diagnostics. Subsequent runs can omit --download.

Photothermal Spectroscopy Corp., PTIR5 reference data, CC0 1.0.
See https://github.com/photothermal/ptir5-reference-data and docs/models.md.
Different spatial positions can differ chemically. No measured shift, peak or
noise level is a calibration standard.
"""

import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import h5py
import numpy as np

from sumauma import posterior_linear_gaussian
from sumauma.inference import LearnedGaussianInverse, cross_correlate


REVISION = "44107e03c785c5e7f22e56ed3981fac0d9a625ec"
ROOT = f"https://raw.githubusercontent.com/photothermal/ptir5-reference-data/{REVISION}/real-world"
POINTS = ("raman-spectra.ptir", 206624, "35ecc0d68315e3212dd8b9ab6e238cb9fa47f9b20469ab9b3a7cd2cda6ad9dfe")
IMAGE = ("optir-raman-hyperspectral.ptir", 33507192, "4345e9affb49eb2727591bfef64c3909c547c7bc6cde7f9d29619b7e7630bd6c")


def dataset(folder, image, download):
    """Verify cached bytes before opening HDF5. Download only on explicit request."""
    name, size, digest = IMAGE if image else POINTS
    path = folder / name
    local = path.exists()
    if not local and not download:
        raise ValueError(f"{path} missing, pass --download to fetch {size} bytes")
    with path.open("rb") if local else urlopen(f"{ROOT}/{name}", timeout=90) as stream:
        data = stream.read(size + 1)
    if len(data) != size or sha256(data).hexdigest() != digest:
        raise ValueError(f"unexpected data for {name}")
    if not local:
        folder.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as output:
            output.write(data)
    return path


def acquire(path, image):
    """Load only Raman channels on the common 900–1100 cm^-1 instrument grid."""
    shape = (2000, 51, 51) if image else (2000,)
    kind = b"RamanHyperspectra" if image else b"RamanSpectrum"
    with h5py.File(path, "r") as source:
        rows = [m for m in source["MEASUREMENTS"].values() if m.attrs["TYPE"] == kind]
        if len(rows) != (1 if image else 12):
            raise ValueError("unexpected number of Raman acquisitions")
        rows.sort(key=lambda m: m.attrs["Timestamp"].item())
        spectra = []
        for measurement in rows:
            # Exclude optical and infrared measurements with independent axes.
            # Every selected grid must agree exactly for integer shifts.
            attr = measurement.attrs
            start, step = attr["XStart"].item(), attr["XIncrement"].item()
            if (attr["XUnits"] != b"cm-1" or measurement["DATA"].shape != shape
                    or not np.isfinite([start, step]).all() or step <= 0):
                raise ValueError("invalid Raman grid")
            if spectra and (start, step) != grid:
                raise ValueError("inconsistent Raman axes")
            grid = start, step
            axis = start + step * np.arange(shape[0])
            band = (axis >= 900) & (axis <= 1100)
            if band.sum() < 32:
                raise ValueError("insufficient Raman channels")
            spectra.append(measurement["DATA"][band].astype(float))
    data = np.moveaxis(spectra[0], 0, -1) if image else np.stack(spectra)
    if not np.isfinite(data).all():
        raise ValueError("non-finite intensities")
    return axis[band], data


def register(reference, sample, radius=6):
    """Return lag in bins, sample minus reference, and whole-band normalised correlation."""
    # One norm per spectrum penalises non-overlap. Per-channel cosine
    # normalisation would discard scalar intensity.
    norm = np.linalg.norm(reference) * np.linalg.norm(sample)
    if not norm or not 0 <= radius < len(reference) or reference.shape != sample.shape:
        raise ValueError("registration needs two nonzero equal-length spectra and a valid radius")
    scores = cross_correlate(reference[:, None], sample[:, None])
    centre = len(reference) - 1
    lag = max(range(-radius, radius + 1), key=lambda k: (scores[centre + k], -abs(k)))
    return lag, scores[centre + lag] / norm


def held_out(points, operator, sigma):
    """Train on eight point acquisitions and estimate four separate, artificially degraded spectra."""
    # Fix one scale from training data. Using a held-out spectrum's latent
    # maximum at prediction time would leak information from the answer.
    scale = np.median(np.max(np.abs(points[:8]), axis=1))
    model = LearnedGaussianInverse(points[:8] / scale, operator, sigma**2, rank=3)
    truth = points[8:] / scale
    noisy = truth @ operator.T + np.random.default_rng(43).normal(0, sigma, truth.shape)
    # Reuse a single operator, noise variance and prepared posterior gain.
    means, variances = zip(*(model.predict(row) for row in noisy))
    sd = np.sqrt(variances)
    errors = np.asarray(means) - truth
    print(f"four held-out spectra, observation RMSE {np.mean((noisy - truth)**2)**0.5:.4f}, "
          f"training mean RMSE {np.mean((model.mean - truth)**2)**0.5:.4f}, "
          f"rank 3 PCA RMSE {np.mean(errors**2)**0.5:.4f}, mean conditional SD {sd.mean():.4f}, "
          f"within 1.96 SD {np.count_nonzero(np.abs(errors) <= 1.96 * sd)}/{errors.size}")


def inverse(signal, points=None):
    """Blur a real, normalised band under known synthetic noise and infer its intensities."""
    truth = signal / np.max(np.abs(signal))
    # Three-channel smoothing, repeating the endpoint at either edge.
    eye = np.eye(len(truth))
    padded = np.pad(eye, ((1, 1), (0, 0)), mode="edge")
    operator = (padded[:-2] + 2 * eye + padded[2:]) / 4
    sigma = 0.03
    measured = operator @ truth + np.random.default_rng(42).normal(0, sigma, len(truth))
    print(f"simulated blur and noise, unit peak, observation RMSE {np.mean((measured - truth)**2)**0.5:.4f}")
    # An independent prior on intensities can amplify high-frequency noise.
    # Keep the lowest third of an orthonormal cosine basis as a second model.
    n = len(signal)
    smooth = np.cos(np.pi * (np.arange(n)[:, None] + 0.5) * np.arange(n // 3) / n) * np.sqrt(2 / n)
    smooth[:, 0] /= np.sqrt(2)
    for basis in (eye, smooth):
        mean, covariance = posterior_linear_gaussian(measured, operator @ basis, noise_variance=sigma**2)
        # Transform the joint covariance back to intensities before reporting
        # channel uncertainty. Marginal coefficient errors alone would lose correlations.
        sd = np.sqrt(np.diag(basis @ covariance @ basis.T))
        print(f"{basis.shape[1]} coefficients, posterior mean RMSE "
              f"{np.mean((basis @ mean - truth)**2)**0.5:.4f}, mean posterior SD {sd.mean():.4f}")

    if points is not None:
        held_out(points, operator, sigma)


def run(args):
    """Retain spatial dimensions and the measured peak and area before shifting."""
    axis, data = acquire(dataset(args.folder, args.image, args.download), args.image)
    step = axis[1] - axis[0]
    # Join outer five-channel means at their centre coordinates.
    left = data[..., :5].mean(axis=-1, keepdims=True)
    right = data[..., -5:].mean(axis=-1, keepdims=True)
    data -= left + (right - left) * (axis - axis[2]) / (axis[-3] - axis[2])
    ref = data[25, 25] if args.image else data[0]
    lag = np.empty(data.shape[:-1], dtype=int)
    score = np.empty_like(lag, dtype=float)
    for index in np.ndindex(lag.shape):
        # Each pixel or acquisition is a separate spectrum. Never concatenate
        # neighbouring spatial positions into the spectral dimension.
        lag[index], score[index] = register(ref, data[index])
    peak = axis[data.argmax(axis=-1)]
    area = step * (data[..., 1:] + data[..., :-1]).sum(axis=-1) / 2
    shift = lag * step
    print(f"{lag.shape} spectra, {len(axis)} bins, step {step:.6f} cm^-1, "
          f"lag range [{shift.min():.3f}, {shift.max():.3f}] cm^-1, median correlation {np.median(score):.4f}")
    print(f"median peak {np.median(peak):.3f} cm^-1, median signed area {np.median(area):.3f} intensity cm^-1")
    if args.save:
        with args.save.open("xb") as output:
            np.savez(output, axis=axis, shift=shift, correlation=score, peak=peak, area=area)
    # A controlled perturbation has known displacement, unlike real measurements.
    recovered, _ = register(ref, np.pad(ref[:-3], (3, 0)))
    print(f"injected +3 bins, recovered {recovered:+d} bins")
    inverse(ref, None if args.image else data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=Path, help="verified PTIR5 data directory")
    parser.add_argument("--download", action="store_true", help="download missing data from the pinned source")
    parser.add_argument("--image", action="store_true", help="analyse the 51 by 51 Raman image")
    parser.add_argument("--save", type=Path, help="new NumPy archive for diagnostics")
    try:
        run(parser.parse_args())
    except (OSError, ValueError) as error:
        parser.error(str(error))
