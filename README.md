# PC-8644 · Can frequency-bin fluctuations identify discrete binaries?

Jing-Hong Han · College of Science, China Agricultural University

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008644/) · [中文摘要](README.zh.md) · [Main proof and forecasts](Proof.md) · [Infinite-array proofs](Limits.md) · [Verification](Verification.md) · [Results](results) · [Work log](log.md)

## Published SMBH population

**Partial reproduction.** [Ellis et al.](https://arxiv.org/pdf/2308.08546v2#page=3) give an environmentally driven binary baseline. Their Fig. 2 implies 3.62 expected spikes across the 12 plotted interior bins. Applying their Eq. (6) to the [published densities](https://arxiv.org/pdf/2306.17021v4#page=9) gives 4.01. The per-bin difference remains unresolved. We preserve both results.

[Reconstruction and dilution curves](ellis/README.md) · [中文复核](ellis/README.zh.md) · [Bin-by-bin comparison](ellis/results/comparison.csv) · [Six smooth spectra](ellis/results/dilution.csv)

These calculations concern intrinsic spikes. An independent check of corrected NANOGrav posteriors concerns the observed spectrum. Neither calculation calibrates the detection power of a timing array for the Ellis population. This part of PC-8644 remains open here.

## Earlier simulations with an illustrative binary population

The following results use the separate Poisson and brightness model in [Section 2](Proof.md). The 200-pulsar, 24-year forecast detects a binary component in **88.51%** of held-out spectra when an equal mean smooth power is added. The corresponding false-alarm rate on Gaussian skies is **3.43%**. These percentages apply only to that simulation. Each decision uses one recovered spectrum. The procedure projects away a common unknown amplitude including exterior leakage, estimates a scale from the same 15 powers and calibrates the resulting score over the entire amplitude range.

[Finite arrays and proof of the false-alarm bound](Arrays.md) · [200-pulsar counts](results/array200.csv) · [100-pulsar counts](results/array100.csv) · [32-pulsar counts](results/array32.csv)

## Increasing the array size

At 50% added smooth power, each count has denominator 12,000. The array designs use the same cadence, timing noise and source population. The nominal upper level is 5% including calibration randomness. Intervals condition on the calibrated procedure.

| Pulsars | Detections | Detection rate | 95% interval | Gaussian false alarms | False-alarm rate |
|---:|---:|---:|---:|---:|---:|
| 32 | 7,855 | 65.46% | 64.60–66.31% | 374 | 3.12% |
| 100 | 9,733 | 81.11% | 80.40–81.81% | 382 | 3.18% |
| 200 | 10,621 | 88.51% | 87.92–89.07% | 412 | 3.43% |

For 200 pulsars the same rule gives 95.80%, 88.51%, 74.63% and 48.16% detection at smooth fractions 0%, 50%, 75% and 90% in the additive design. [All seven fractions and the fixed-total control](Arrays.md) include a matched-amplitude benchmark. The physical spectrum shape, timing noise law and relative exterior power are specified. The sizes describe hypothetical arrays. No minimum pulsar count or observational identification is claimed.

**Scope.** The forecasts use a hypothetical design and do not identify the origin of an observed signal. No official verdict is claimed.

## Original 32-pulsar benchmark with a specified amplitude

These are the original matched energy-test runs. The new array comparison uses fresh skies and also reports a scale-adjusted score.

| Smooth fraction | 0% | 10% | 25% | 50% | 75% | 90% | 100% |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Add smooth power at fixed binary level](results/run3.csv) | 75.65% | 73.45% | 68.77% | 58.83% | 41.63% | 22.67% | 4.97% |
| [Hold total power fixed](results/run0.csv) | 75.27% | 72.61% | 67.87% | 57.07% | 37.69% | 17.80% | 4.88% |

The final column checks the null, with a normalized limit in the additive case. The two runs use different seeds. At 50% in the additive experiment, the 95% conditional interval is 57.94–59.71% from 7,059 detections in 12,000 held-out trials. The matched null rejected 619 times in 12,000 validation trials.

## Where to find each result

| Question | Answer and derivation |
|---|---|
| Can the one-bin second difference distinguish matched spectra after noisy recovery? | [Proof, Sections 1–3](Proof.md). The best test's power is strictly between size and one under the finite-noise assumptions. |
| How does it depend on the smooth fraction $\eta$? | [Proof, Sections 1 and 3](Proof.md). Exact probability integral at any fraction. Excess covariance scales as $(1-\eta)^2$ under power rescaling. Optimal excess power has that order locally. |
| How often is a specified upward spike seen? | [Proof, Section 4](Proof.md). The fixed relative threshold of Ellis et al. gives a monotone tail probability under the stated positive-margin condition in the additive power spectrum. |
| Can an ideal array separate the backgrounds? | [Limits, Sections 1–4](Limits.md). Yes for fixed positive binary fraction and a known matched reference. For unknown power scales, project the full template including leakage. An empty population sets a ceiling only if it gives an allowed null. |
| What if the number of sources grows too? | [Limits, Sections 5–6](Limits.md). For calibrated all-sky contrasts the boundary depends on $N(1-\eta)^2/m$, where $m$ multiplies source count at fixed mean power. The particular cross-only weights retain overlap. |

The fraction alone does not specify a population-independent power curve. An isotropic Gaussian field can have a fluctuating recovered spectrum. A rejection tests the matched Gaussian null and does not uniquely identify binaries among all physical alternatives.

## Reproduce

From the repository root with Python 3.12 or 3.13, run the deterministic checks first.

```sh
python -m pip install -r requirements.txt
python verify.py
```

This checks the five historical and three new CSVs without changing them. [Verification.md](Verification.md) describes the independent timing calculation, the optional full simulation in a separate working directory, pointwise intervals, and the exact scope of the seven [Lean lemmas](Contrast.lean). [Reference outputs](checks/reference.txt) are included.

## Prior work and credit

[Lamb et al.](https://arxiv.org/abs/2511.09659) and [Kuntz, Smarra and Vaglio](https://arxiv.org/abs/2603.12311) establish the relevant fourth-moment and connected four-pulsar results. Section 1 explains their role in the dilution calculation.

[Huang's #3934](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934) and its single-spectrum follow-up motivate the distinction between identifiability and power on one sky. [Section 5](Proof.md) details the relationship and literature. The present analysis starts with waves and obtains a single-spectrum test after quadratic recovery. [Allen](https://arxiv.org/abs/2205.05637) and [Allen and Romano](https://arxiv.org/abs/2208.07230) motivate the distinction between sample variance of recovered powers and cosmic variance of HD curve reconstruction.

OpenAI Codex assisted with derivations, code, verification and writing. [Selected redacted development records](trace/events.jsonl) cover the original work. The [log](log.md) describes the later integration. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSES/Apache-2.0.txt).
