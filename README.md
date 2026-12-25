# G2Net 2021: How many templates does a binary black hole search need?

[简体中文](README_zh.md) · [Kaggle competition](https://www.kaggle.com/competitions/g2net-gravitational-wave-detection) · [Data and access](https://www.kaggle.com/competitions/g2net-gravitational-wave-detection/data)

We ran this matched-filter study on **Kaggle** using the **G2Net 2021 Gravitational Wave Detection** dataset. A template is a predicted gravitational waveform. Searching more templates can improve the chance of matching a signal, but it also costs more time per record.

**Halving the B0 bank nearly doubled filtering throughput**, from 13.05 to 25.55 records/s on one Tesla T4. At the same 140 false positives, the smaller bank detected 25 more signals out of 14,000. The paired 95% interval for the change in efficiency includes zero, so these data do not establish an improvement in sensitivity.

## Numerical experiments

### A. Data and template banks

Each two-second record contains simulated strain from LIGO Hanford (H1), LIGO Livingston (L1) and Virgo (V1), sampled at 2,048 Hz. We compared five configurations on the **same 28,000 records**: 14,000 with a binary black hole signal in Gaussian noise and 14,000 with noise alone. This is a retrospective comparison on previously examined records, not a Kaggle leaderboard score.

#### How the records were split

We split the 560,000 labeled records into **90% development, 5% validation and 5% historical test**, stratified by signal presence. After excluding records reserved for earlier evaluations from the holdout candidates, we shuffled each class with a fixed seed. Both validation and historical test contain 14,000 records per class. All banks used the same partitions, so every comparison pairs scores for the same record. The official unlabeled test set played no part in this comparison.

The remaining 504,000 records served distinct purposes:

| Purpose | Records | Selection |
| --- | ---: | --- |
| Noise power spectra | 4,096 | Noise only, separate from threshold calibration |
| Threshold calibration | 10,000 | Noise only, shared across banks |
| Weak-signal injections | 768 | Separate noise records, one per simulated source |
| Internal reserve | 40,000 | 20,000 per class, outside the historical comparison |
| Implementation checks | 288 | 32 noise records plus a balanced 256-record pilot |
| Remaining development pool | 448,848 | Not scored in the five-bank comparison |

The splits are disjoint. The 768 noise records used for injections are **not** the 768 noiseless candidate waveforms held out when building B1.

#### From strain to a network score

We estimated a separate power spectral density (PSD) for each detector using Welch's method with 1,024-sample Hann windows and 50% overlap. We interpolated each log spectrum onto the 0.25 Hz filter grid, then averaged the resulting PSDs across noise records. We weighted the frequency-domain correlations by the inverse PSD and normalized by the template norm over $20 \le f < 512$ Hz.

For template $k$, let $z_{i,k}$ denote the complex matched-filter output in detector $i$. The score for one record is

$$
R = \max_{k,t,u,v}\sqrt{|z_{H1,k}(t)|^2 + |z_{L1,k}(t+u)|^2 + |z_{V1,k}(t+v)|^2}.
$$

The template index is shared across all three sites. Relative to H1, the rectangular windows allow ±11 ms for L1 and ±28 ms for V1, rounded up to 23 and 58 samples respectively. Taking magnitudes lets the phases vary independently. This is a timing-constrained power sum, not a fully coherent search.

#### Three ways to construct a bank

- **B00 — remove a spin family.** Start with 2,048 random IMRPhenomPv2 templates. Remove every precessing template without changing the other 1,024.
- **B0 — halve each family.** Within each spin family, select the least well-matched candidate by mean detector match. Keep the first half of each selection sequence for the smaller bank. Unlike B00 at 1,024, this bank still includes 512 precessing templates.
- **B1 — let a match target set the size.** For each candidate, take the weakest of the three detector matches for each template, then the best such value across templates. Select the least-covered candidate across all spin families until every placement candidate reaches 0.97.

### B. Ranking, detection efficiency and filtering cost

![Full ROC curves and a close-up below 2% false-positive rate for all five banks](figures/historical-roc.png)

*Figure 1. The curves almost coincide over the full range. The right panel zooms in on low false-positive rates; the vertical line marks the comparison at 1%.*

ROC area (AUC) measures ranking across thresholds. For detection efficiency, each bank had to exceed its own 141st-highest noise score. That gave exactly **140 false positives in 14,000 noise records** for every bank. The three spin counts are nonspinning / aligned-spin / precessing. Each template requires one correlation per detector per record.

| Bank | Templates | Spin counts | Correlations | ROC AUC | Signals detected | Efficiency at 1% FPR |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 | 2,048 | 512 / 512 / 1,024 | 6,144 | 0.824890 | 7,315 | 52.250% |
| B0 | 1,024 | 256 / 256 / 512 | 3,072 | 0.824899 | 7,340 | 52.429% |
| B00 | 2,048 | 512 / 512 / 1,024 | 6,144 | 0.824620 | 7,299 | 52.136% |
| B00 | 1,024 | 512 / 512 / 0 | 3,072 | 0.823032 | 7,273 | 51.950% |
| B1 | 885 | 45 / 124 / 716 | 2,655 | 0.824822 | 7,310 | 52.214% |

Halving B0 changed efficiency by **+0.18 percentage points** (paired 95% interval: −0.33 to +0.43) and AUC by +0.000009 (−0.000521 to +0.000540). The speed measurement used two warm passes over 64 records in reverse bank order. It included record I/O but excluded building and loading the banks.

Removing all precessing templates from B00 yielded 26 fewer detections. B1 used **56.8% fewer correlations** than full B00 and detected 11 more signals (+0.08 percentage points; 95% interval: −0.39 to +0.39). B1 changes both size and composition, so this comparison cannot isolate the effect of size alone.

<details>
<summary>How the paired intervals were calculated</summary>

We used paired DeLong intervals for AUC differences. For efficiency differences we resampled signal and noise records separately, reused each draw across banks and re-estimated every noise threshold. The limits are the 2.5th and 97.5th percentiles of 4,000 paired differences for these fixed banks.

</details>

### C. Recovery of weak and precessing signals

The historical labels do not give signal strength. We therefore injected IMRPhenomPv2 waveforms into G2Net noise and varied the optimal network signal-to-noise ratio (SNR) from 0 to 12 in steps of two. All three banks saw the same 768 waveform–noise pairs, 256 per spin family. Each bank used a **fixed threshold calibrated on 10,000 separate noise records** for a nominal 1% false-positive rate. The observed rate at SNR 0 need not be exactly 1%.

![Recovery versus injected SNR for all 768 pairs and separately for each of the three spin families](figures/paired-recovery.png)

*Figure 2. At SNR 6, B00 (2,048), B0 (2,048) and B1 (885) recovered 235, 229 and 225 of 768 injections. At SNR 8 the counts were 697, 697 and 696. At SNR 0, only noise crosses the threshold.*

## Why B1 stopped at 885 templates

We reserved 768 of 4,096 candidates before placement. The first 885 selected templates brought all 3,328 remaining candidates to a match of at least 0.97. That guarantee applies only to the placement pool. The last column below uses the **same evaluation cutoff of 0.97** on the same 256 held-out precessing waveforms, even as the placement target changes.

| Placement target | Mixed-spin templates | Nonprecessing-only templates¹ | Precessing waveforms covered by the mixed bank |
| ---: | ---: | ---: | ---: |
| 0.95 | 648 | 153 | 126/256 (49.2%) |
| 0.97 | 885 | 223 | 184/256 (71.9%) |
| 0.99 | 1,527 | 453 | 190/256 (74.2%) |

¹ The nonprecessing-only bank used its own placement pool. Growing the mixed bank from 648 to 885 covered 58 more held-out waveforms. The next 642 templates covered just six more.

## Shared templates and waveform coverage

![Exact intersections of B00, B0 and B1, with 375 precessing and 108 nonprecessing templates common to all three](figures/template-overlap.png)

*Figure 3. Each region counts identical H1, L1 and V1 waveform arrays in exactly the indicated banks. Circle areas are schematic. Nonprecessing includes both nonspinning and aligned-spin systems.*

Sharing a template is different from covering an unseen waveform. In a common H1-only test, full B00 and B0 covered 83.6% and 85.2% of precessing draws, and 93.8% and 97.7% of nonprecessing draws. On a separate three-detector test, B1 covered 184/256 precessing and 489/512 nonprecessing waveforms. Different test sets and match definitions prevent a direct comparison of those percentages. A strong channel can dominate detection in noise even when the weakest channel falls short of the placement target.

## Data access

This overview presents the methods and aggregate results. It distributes no strain records, labels, record IDs, split files, per-record scores or experiment bundles. Obtain the data directly from [Kaggle](https://www.kaggle.com/competitions/g2net-gravitational-wave-detection/data) under the [competition rules](https://www.kaggle.com/competitions/g2net-gravitational-wave-detection/rules).
