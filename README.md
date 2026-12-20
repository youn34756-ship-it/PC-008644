# PC-8644 · How smooth power dilutes binary spikes

Jing-Hong Han · College of Science, China Agricultural University

[Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8644) · [Derivation, assumptions, tables and sources](Proof.md) · [Raw results](results) · [Research log](log.md)

For an illustrative 24-year PTA, the covariance-weighted energy of the 13 adjacent-bin contrasts has 75.27% detection probability at zero smooth fraction and 57.07% at 50% smooth fraction. The nominal false-alarm rate is 5%. Each test sees one simulated spectrum. At fixed matched covariance the best contrast test's excess power is asymptotically quadratic in the small binary fraction under the hypotheses in section 1. Even with no smooth component there is no population-independent guarantee.

## Reproduce

Run from the repository root. The reference run used Windows, Python 3.13.7, NumPy 2.3.3 and SciPy 1.16.2. Each default scenario uses 60,000 simulated array realizations, with common random numbers across fractions. Seeds and splits are in the source. No external data files are needed.

```sh
python -m pip install -r requirements.txt
python forecast.py
python validate.py
```

The five CSV files contain all 280 pre-defined comparisons and separate pointwise 95% intervals for false alarms and power. The intervals condition on each trained rule and cutoff. The reference diagnostics are in [validation.txt](validation.txt). Different BLAS implementations can change the orientation of simulated eigenmodes and thus some Monte Carlo draws.

## Verification

This is an expert-reviewed computational prediction. There is no official checking program. The optional [Lean file](Contrast.lean) verifies the stated algebra, finite weighted cutoff comparison and transfer of a uniform error to a power bound. The continuous density argument is given in [Proof.md](Proof.md) and the simulations have separate numerical tests. Run the following in a Mathlib project with Lean 4.35.0 and the matching Mathlib version.

```sh
lake env lean /path/to/Contrast.lean
```

[Redacted Codex tool records](trace/events.jsonl) cover selected development, simulation and verification steps. OpenAI Codex assisted in the derivation, implementation and writing. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSES/Apache-2.0.txt).
