"""CPU reference for the rectangular-delay G2Net three-detector search.

Records and templates are real arrays in H1, L1, V1 order. Each channel
contains two seconds at 2048 Hz. Use the same strain units for observations
and PSD estimation. Templates have their reference time at one second.
"""

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.signal import welch
from scipy.signal.windows import tukey

FS = 2048
SAMPLES = 2 * FS
NFFT = 2 * SAMPLES
DF = FS / NFFT
BAND = slice(int(20 / DF), int(512 / DF))
RADII = (23, 58)  # L1 and V1 relative to H1, in samples
WINDOW = tukey(SAMPLES, alpha=0.1)


def _batch(values, name):
    values = np.asarray(values)
    if (values.ndim != 3 or values.shape[1:] != (3, SAMPLES)
            or not len(values) or not np.isrealobj(values)
            or not np.isfinite(values).all()):
        raise ValueError(f"{name} must be a nonempty real, finite (N, 3, {SAMPLES}) array")
    return values.astype(np.float64, copy=False)


def estimate_psd(noise):
    """Average independent noise spectra on the one-sided FFT grid (3, 4097)."""
    grid = np.fft.rfftfreq(NFFT, 1 / FS)
    total = np.zeros((3, len(grid)))
    records = _batch(noise, "noise")
    for record in records:
        freq, density = welch(record, fs=FS, window="hann", nperseg=1024,
                              noverlap=512, detrend=False, scaling="density")
        floor = np.median(density, axis=-1, keepdims=True) * 1e-6
        log_density = np.log(np.maximum(density, np.maximum(floor, np.finfo(float).tiny)))
        for channel, spectrum in enumerate(log_density):
            total[channel] += np.exp(np.interp(grid, freq, spectrum))
    return total / len(records)


class MatchedFilter:
    """Precompute PSD-weighted templates and return one network score per record."""

    def __init__(self, templates, psd):
        templates = _batch(templates, "templates")
        psd = np.asarray(psd)
        if psd.shape != (3, NFFT // 2 + 1) or not np.isrealobj(psd):
            raise ValueError("Expected a real one-sided PSD of shape (3, 4097)")
        density = psd[:, BAND]
        if not np.isfinite(density).all() or np.any(density <= 0):
            raise ValueError("In-band PSD values must be positive and finite")

        h = np.fft.rfft(templates, n=NFFT)[..., BAND] / FS
        norm = np.sqrt(4 * DF * np.sum(abs(h)**2 / density, axis=-1, keepdims=True))
        if not np.isfinite(norm).all() or np.any(norm <= 0):
            raise ValueError("Each template needs finite in-band power at every site")
        # NumPy's inverse FFT includes 1/NFFT; the one-sided inner product uses 4 df.
        self.weights = (4 * DF * NFFT) * h.conj() / (density * norm)

    def score(self, records, chunk=8):
        """Maximize over shared template, H1 time (0.25–1.75 s) and site delays.

        `chunk` bounds the number of templates filtered at once. For large
        datasets, pass small batches of records to reuse the same weights.
        """
        if not isinstance(chunk, int) or chunk < 1:
            raise ValueError("chunk must be a positive integer")
        records = _batch(records, "records")
        data = np.fft.rfft(records * WINDOW, n=NFFT)[..., BAND] / FS
        margin = max(RADII)
        half = 3 * FS // 4
        lags = np.arange(-half - margin, half + margin + 1) % NFFT
        center = slice(margin, -margin)
        best = np.zeros(len(records))
        for start in range(0, len(self.weights), chunk):
            product = data[:, None] * self.weights[None, start:start + chunk]
            # Moving the band to bin zero rotates phase but preserves magnitude.
            z = np.fft.ifft(product, n=NFFT)
            power = abs(z[..., lags])**2
            network = power[:, :, 0, center].copy()
            for site, radius in enumerate(RADII, start=1):
                peak = maximum_filter1d(power[:, :, site], 2 * radius + 1, axis=-1)
                network += peak[..., center]
            best = np.maximum(best, network.max(axis=(1, 2)))
        return np.sqrt(best)


def demo():
    """Compare the same synthetic noise before and after adding a chirp."""
    rng = np.random.default_rng(42)
    psd = estimate_psd(rng.normal(size=(16, 3, SAMPLES)))
    t = np.arange(SAMPLES) / FS - 1
    chirp = np.exp(-0.5 * (t / 0.08)**2) * np.cos(2 * np.pi * (160 * t + 200 * t**2))
    template = np.array([chirp, 0.9 * chirp, 0.6 * chirp])
    signal = np.array([np.roll(h, lag) for h, lag in zip(template, (0, 12, -31))])
    noise = rng.normal(size=template.shape)
    engine = MatchedFilter(template[None], psd)
    before, after = engine.score([noise, noise + signal])
    print(f"Noise: {before:.3f} | Noise + chirp: {after:.3f}")


if __name__ == "__main__":
    demo()
