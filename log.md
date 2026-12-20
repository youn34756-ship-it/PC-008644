# Work log

2026-12-20 (UTC). Examined the live problem catalogue and tracker, the accepted contribution list, the references on the question and the earlier #3934. The repeat-spectrum assumption in #3934 motivates testing a single realization. I chose to simulate waves, including the phase sum and a timing fit, because independent additive Gaussian errors on recovered powers would miss their common fluctuations. I use matched mean spectra to avoid rewarding a slope difference. I will evaluate a contrast of recovered energy densities, with the specified unit step, and vary both dilution and sensitivity.

The analysis distinguishes the exact change of a covariance from the rejection probability of a calibrated test. A Gaussian smoothing argument gives a separate bound on what any measurable contrast test can achieve locally.

I ran `python forecast.py --run 0 --n 600` as a smoke test. The combined score had power .7567 at the binary endpoint, but its validation size reached .0917 in one small split. I replaced the smoke output with 12,000 test draws per condition, using `python forecast.py --run i` for i from 0 to 3. I added the fifth experiment (`--run 4`) to sample pulsar-specific calibration error. The four earlier settings keep the same random draws. The calibrated histogram score gave .7399 at zero smooth contribution in run 0. The simpler energy statistic reached .7527. Both are reported, along with the single and scan tests.

I ran `python validate.py` separately. The independent antenna average matched all entries of the target covariance to within .0125. The Gaussian variance check for the k=10 contrast gave 2.0716364 versus 2.0618648. See validation.txt for all rows. The transfer matrix is ill-conditioned in absolute power units. This motivated checking quadrature refinement and exact mean recovery.

I ran `lake env lean Contrast.lean` using Lean 4.35.0 and Mathlib. The full Mathlib import was slow, so I narrowed imports and followed the real-number module deprecation notice. The final seven local lemmas passed. Only the standard Lean axioms occur (lean_output.txt). This problem has expert verification. No official checker or official verdict exists for this forecast at preparation time.

## 2026-12-20 · Integrated solution and deterministic audit

Starting point: [the original forecast](https://github.com/youn34756-ship-it/PC-008644/commit/bf0cfb91fa5621df95c2db555c02f19bb6abcdc2). The original code, the five raw tables, Lean source, output and selected redacted records are retained.

- Compared the question with Ellis et al., Section II.C, and the spectral-shape discussion in Section 5 of the nanohertz review. Distinguished Gaussian wave coefficients from recovered quadratic powers. Added the finite-noise probability representation and extended the optimal local result to the normalized additive experiment.
- Derived the relative-spike tail, separated a known template from an unknown amplitude and a free mean spectrum, and recorded which arguments require individual directional data. Added the joint source-count limit and the overlap argument for the specified cross-only weights.
- Independently evaluated the timing response by the midpoint trigonometric sum and its derivatives. Checked all 360 grid nodes including the two-row unknown-amplitude witness. Added the deterministic critical-limit integration.
- Compared the main table against the CSVs. The original cross-only energy entry at smooth fraction 0.10 read 0.3499. The raw value in run 0 is 4319/12000, rounded to 0.3599. Corrected the manuscript only. Added an automated check of every displayed energy entry.
- Ran the deterministic checks in [Verification.md](Verification.md). No new sky draws or new Lean build were used for this integration. Codex assisted with the mathematical development, editing and checks. The original selected trace does not cover this integration.

## 2026-12-20 · Unknown normalization, leakage and attribution

The earlier two-center cancellation used a known exterior subtraction. Under a common unknown normalization of the entire spectrum its null mean can be nonzero. We now distinguish known exterior, unknown common scale and separate active/exterior scales. The revised proof includes a scale-uniform bound when one also retains total power. The empty-population ceiling is conditional on the remaining Gaussian law belonging to the null.

We added the finite-population fourth moments of Lamb et al. and the four-pulsar correlator of Kuntz, Smarra and Vaglio to the main argument. The ideal-array appendix also documents the distinction between an independent-phase model and the exact finite-distance response.

The deterministic grid calculation now carries the exterior bands through the timing projection and tests both corrected combinations at all active nodes. These edits leave the known-spectrum forecast, original CSVs and seven local Lean lemmas unchanged. The original redacted development trace does not cover this revision.

## 2026-12-20 · Finite-array size, unknown amplitude and verification

- Independently checked the Gaussian covariance in physical pulsar coordinates. The original 32-pulsar treatment retains background fluctuations. The auxiliary diagnostic had printed center 9 as 10, now corrected by selecting the frequency label. The stored diagnostic is updated. The error did not enter the main forecasts. Fixed the legacy console labels and added a switch that disables both timing noises.
- The original five simulations were rerun on Linux. Counts differ from the Windows archive as recorded in Verification.md. An amplitude perturbation check showed that a fixed threshold could reject many more Gaussian skies than expected when the true strain exceeded its reference by 10%.
- Added 100 and 200 pulsars and a new 32-pulsar control, keeping cadence, time span, noise and source population fixed. For each geometry we compared a matched benchmark with a projected statistic normalized by a scale from the same 15 powers. Here the amplitude uncertainty is limited to a common multiplicative strain factor across the whole GW spectrum.
- Coupled Gaussian skies over all amplitudes, bounded the quartic ratios on 128 cells and calibrated using independent row ranks. Checked the polynomial representation against direct quadratic powers. Regenerated the three complete new tables using two numerical environments and compared every detection count, false-alarm count and threshold.
- Codex assisted in the derivation, programming, reruns and writing. No new Lean certification is claimed. The original selected trajectory does not include this extension.

## 2026-12-20 · Reproduction from the cited papers

- Checked the PC-8644 source list, the two Ellis et al. arXiv papers and their source archives. Used the environmental marginal densities at the published best fit. Retained the earlier timing-array forecasts only as illustrative simulations.
- Extracted the original comparison curve separately. Found 12 plotted locations and an unresolved difference from integrating Eq. (6). Preserved this mismatch without tuning. Recorded the sensitivity to the different band powers obtained from the methods paper's Figs. 1 and 6.
- Computed marginal and overlapping spike probabilities under six published smooth shapes. Checked the transfers by enumeration and a separate million-draw calculation. Evaluated the corrected NANOGrav HD marginals separately with a dependence bound.
- Codex assisted with source retrieval, code, checks and writing. The earlier trace predates this work. No new Lean or official validation is claimed. The commands and pinned sources are in [the reproduction notes](ellis/README.md).
