# Verification and provenance

[Main derivation](Proof.md) · [Ideal-array proofs](Limits.md) · [Reference output](checks/reference.txt)

PC-8644 is evaluated by expert review. The checks here test the stated implementation and numerical identities. They do not certify the astrophysical population or prove the whole manuscript in a proof assistant.

## Deterministic review

Run from the repository root using Python 3.12 or 3.13 with the dependencies in [requirements.txt](requirements.txt).

```sh
python -m pip install -r requirements.txt
python verify.py
```

The script never calls the random-sky generator or overwrites the reference data. The integration check used Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. The dependency file preserves the original forecast pins and adds mpmath. Floating-point diagnostics may differ in their last digits.

1. **Tables.** [verify.py](verify.py) reads the five CSVs. It requires all 56 distinct mode, test and fraction combinations per scenario, verifies counts and recomputes both pointwise 95% Clopper–Pearson intervals per row. It checks all 42 rounded energy-test entries of [Proof.md](Proof.md) and all 14 overview percentages, plus the two counts for the additive example. The table uses nearest rounding with ties upward.
2. **Grid.** [checks/grid.py](checks/grid.py) constructs the time projection independently. For the midpoint grid with $M=576$ the mean Fourier exponential is $\sin(\pi f)/(M\sin(\pi f/M))$, using the continuous value at zero. Its first two derivatives recover the linear and quadratic time moments. After removing the constant and nuisance harmonics, even and odd polynomial residuals decouple. Trigonometric product identities then give the projected quadrature powers without building the forecast's QR factorization.
3. **Enclosures.** Disjoint sign-changing intervals inside $(-1,1)$ isolate all 24 roots of the degree-24 Legendre polynomial. The initial approximations only locate brackets. We propagate intervals through the weights, projection and inversion, verify strict column diagonal dominance and check the pivots. For each of 360 active frequencies and each of 78 center pairs the two-row template determinant interval excludes zero with a margin greater than $10^{-15}$ in the script's unnormalized convention. The unknown-amplitude argument uses centers 5 and 6. The 13 margins of the Ellis rule are strictly positive for the reference spectrum. The revised check also projects the 696 exterior nodes. In the convention of [Limits, Section 4](Limits.md#unknown-power-normalization-and-exterior-leakage) it encloses the nonzero mismatch of the active-only template under full-spectrum rescaling, then checks the common-scale pair and separate-scale determinant on all 360 active nodes. The original pair is retained for a known exterior. Only the final consistency comparison with the forecast's active and exterior projections uses floating-point midpoints. The enclosures rely on the arithmetic library and implementation.
4. **Growing populations.** [checks/critical.py](checks/critical.py) computes the exact-model matrices $C,S$ of the limit appendix by a separate complex-exponential projection, verifies the first moment, and evaluates the weighted chi-square tail by characteristic-function inversion. The central case is checked against the nominal size. The inversion uses an analytic truncation bound and numerical quadrature with an error estimate. Its outputs describe a joint limit, separate from the finite 24-year trials.

## Existing finite-array forecast

The tracked tables are the original runs. Each has 12,000 training null spectra, 12,000 training binary spectra, 12,000 calibration spectra, 12,000 validation null spectra and 12,000 evaluation spectra. The underlying draws are shared across fractions within a split. Separate rules and fractions are not independent replicates. The reported intervals condition on the trained rule and the calibration sample.

| Run | Source rate at 8 | Timing white noise | Change |
|---|---:|---:|---|
| [0](results/run0.csv) | 0.35 | 100 ns | Fixed total, reference |
| [1](results/run1.csv) | 2 | 100 ns | Higher mean occupancy at fixed power |
| [2](results/run2.csv) | 0.35 | 400 ns | Lower timing precision |
| [3](results/run3.csv) | 0.35 | 100 ns | Hold binaries fixed and add smooth power |
| [4](results/run4.csv) | 0.35 | 100 ns | Independent uncertain pulsar noise scales |

The original run used Windows, Python 3.13.7, NumPy 2.3.3 and SciPy 1.16.2. To rerun without replacing the published CSVs, use a fresh directory for output. With an activated environment at the repository root, a POSIX shell example is

```sh
root=$(pwd)
output=$(mktemp -d)
(cd "$output" && python "$root/forecast.py" && python "$root/validate.py")
printf '%s\n' "$output"
```

Eigenvector orientations can differ across numerical libraries and can change Monte Carlo draws. [validation.txt](validation.txt) is the original diagnostic output. This revision rechecks table arithmetic and response calculations without regenerating the random skies.

## Formal scope, credit and records

[Contrast.lean](Contrast.lean) checks seven local lemmas including the finite weighted threshold comparison. The original [axiom report](lean_output.txt) is retained. To reproduce it in a Mathlib project matching Lean 4.35.0 run `lake env lean /absolute/path/to/Contrast.lean`. The continuous density, joint limit, sky integrals and forecast are outside that formalization.

[log.md](log.md) distinguishes the original work from the integration. [trace/events.jsonl](trace/events.jsonl) is a selected redacted record of the original development. It is not a full transcript of this later analysis. [The earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934) and its single-spectrum supplement are discussed in the main text. No review outcome or endorsement is implied.
