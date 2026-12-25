# G2Net 2021 · Three-detector matched filtering

[简体中文](README_zh.md) · [Python implementation](matched_filter.py) · [Tests](test_matched_filter.py)

Can a smaller template bank speed up a binary black hole search? In our G2Net 2021 experiments on Kaggle, cutting B0 from 2,048 to 1,024 templates raised throughput from 13.05 to 25.55 records/s on a Tesla T4. The small gain in detection efficiency was inconclusive: its 95% interval included zero.

## Run the CPU example

```bash
python -m pip install numpy scipy
python matched_filter.py
python -m unittest -v
```

The demo scores the same synthetic noise before and after adding a chirp. To use your own arrays, call `MatchedFilter(templates, estimate_psd(noise)).score(records)`. Each input has shape `(N, 3, 4096)` in H1, L1, V1 order: two seconds at 2,048 Hz. Use independent noise for the power spectral density (PSD).

## Search method

The filter weights each correlation by the inverse detector PSD over 20 ≤ *f* < 512 Hz. It uses the same template at all sites and maximizes the sum of squared magnitudes over arrival times. Relative to H1, L1 and V1 may shift by ±23 and ±58 samples. The score is the square root of that maximum.

- **B00:** Random templates; the smaller bank excludes precessing systems.
- **B0:** Select the least-covered waveform within each spin family, then halve each family for the smaller bank.
- **B1:** Add templates until every placement candidate matches a shared template at 0.97 or better in all three detectors.

## Numerical experiments

We stratified 560,000 labeled records by signal presence (90% development, 5% validation, 5% internal test). All five banks used the same 14,000 signal and 14,000 noise test records.

| Bank | Templates | ROC AUC | Detection at 1% FPR |
| --- | ---: | ---: | ---: |
| B00 | 2,048 | 0.824620 | 52.136% |
| B00 | 1,024 | 0.823032 | 51.950% |
| B0 | 2,048 | 0.824890 | 52.250% |
| B0 | 1,024 | 0.824899 | 52.429% |
| B1 | 885 | 0.824822 | 52.214% |

![ROC curves for five banks, with a close-up at low false-positive rates](figures/historical-roc.png)

[Weak-signal recovery](figures/paired-recovery.png) · [Template overlap](figures/template-overlap.png)

The [G2Net dataset](https://www.kaggle.com/competitions/g2net-gravitational-wave-detection/data), split files and template banks are not included.
