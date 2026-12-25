"""Tests use only in-memory synthetic records."""

import unittest

import numpy as np
from scipy.signal.windows import tukey

from matched_filter import MatchedFilter, estimate_psd


class MatchedFilterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(7)
        cls.templates = rng.normal(size=(3, 3, 4096))
        cls.records = rng.normal(size=(2, 3, 4096))
        cls.psd = estimate_psd(rng.normal(size=(6, 3, 4096)))

    def test_direct_delay_scan(self):
        # Independent reference: keep frequencies at their original bins and
        # enumerate all allowed time shifts without a sliding maximum filter.
        band = slice(80, 2048)
        h = np.fft.rfft(self.templates, n=8192)[..., band] / 2048
        data = np.fft.rfft(self.records[0] * tukey(4096, 0.1), n=8192)[:, band] / 2048
        density = self.psd[:, band]
        norm = np.sqrt(4 * 0.25 * np.sum(abs(h)**2 / density, axis=-1))
        spectrum = np.zeros((len(h), 3, 8192), dtype=complex)
        spectrum[..., band] = h.conj() * data / density
        power = abs(4 * 2048 * np.fft.ifft(spectrum) / norm[..., None])**2
        lags = np.arange(-1536, 1537)
        network = power[:, 0, lags].copy()
        for site, radius in [(1, 23), (2, 58)]:
            network += np.maximum.reduce(
                [power[:, site, lags + shift] for shift in range(-radius, radius + 1)]
            )
        actual = MatchedFilter(self.templates, self.psd).score(self.records[:1])
        np.testing.assert_allclose(actual, np.sqrt(network.max()), rtol=1e-12)

    def test_batch_and_template_normalization(self):
        engine = MatchedFilter(self.templates, self.psd)
        expected = [engine.score(record[None], chunk=1)[0] for record in self.records]
        scaled = MatchedFilter(-7 * self.templates, self.psd)
        np.testing.assert_allclose(scaled.score(self.records, chunk=2), expected, rtol=1e-12)
        np.testing.assert_array_equal(engine.score(self.records * 0), np.zeros(2))

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            MatchedFilter(self.templates, self.psd * 0)
        with self.assertRaises(ValueError):
            MatchedFilter(self.templates * 0, self.psd)
        engine = MatchedFilter(self.templates, self.psd)
        with self.assertRaises(ValueError):
            engine.score(self.records[:, :2])
        with self.assertRaises(ValueError):
            engine.score(self.records, chunk=0)


if __name__ == "__main__":
    unittest.main()
