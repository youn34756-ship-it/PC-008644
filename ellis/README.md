# PC-8644 · Reconstructing the published Ellis et al. baseline

[中文说明](README.zh.md) · [Source comparison](results/comparison.csv) · [Dilution](results/dilution.csv) · [Per-bin probabilities](results/single.csv)

**Status.** Partial reproduction. The published SMBH curve sums to 3.619 expected spikes. Integrating the plotted probability densities gives 4.013. This difference remains unresolved. The new numerical experiment concerns intrinsic excursions. A detection rate at fixed false-alarm probability for the Ellis population still requires a calibrated sampling distribution for recovered powers.

## Sources and scope

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008644/) cites [Ellis et al., *What is the source of the PTA GW signal?*](https://arxiv.org/abs/2308.08546v2) as its origin. Section II, Eqs. (1), (2), (4) and Table I select the circular, environmentally driven SMBH model with $p_{\rm BH}=0.84$, $\alpha=2.0$, $f_{\rm ref}=34$ nHz and $\beta=0.4$. The efficiency $p_{\rm BH}$ enters the merger rate. The source-frame transition frequency depends on chirp mass. Specifying a power fraction alone would leave this population undetermined.

We use the model's published *outputs* from [Ellis et al., *Gravitational Waves from SMBH Binaries in Light of the NANOGrav 15-Year Data*](https://arxiv.org/abs/2306.17021v4), cited as Ref. 14. Their Eqs. (1)–(13) map halo mergers, host scatter, binary evolution and source statistics to energy-density distributions. Their supplemental Fig. 6 supplies the 14 marginal densities evaluated at this fit. Its paths also agree between v3 and v4 in the copies examined. Neither arXiv source archive contained a binary-by-binary catalogue or the full numerical pipeline. This calculation never reconstructs individual sources from aggregate power or imports the earlier illustrative population from this repository.

- [sources.py](sources.py) checks the SHA-256 of both PDFs and the separate public data release. It parses vector coordinates, verifies axes against frequency labels and reads the two curves in the original Fig. 2 independently of all integrations. PDF versions are fixed. No image rasterization, curve fitting or tuning against Fig. 2 is used.
- [probability.py](probability.py) works in $u=\log_{10}\Omega$. For adjacent vertices in the methods paper's Fig. 6 it linearly interpolates the **logarithm** of density per unit $u$. With $s=\ln(p_1/p_0)$ and interval width $d$, the segment mass is $dp_0(\exp(s)-1)/s$, interpreted continuously at zero. Integrating the first moment replaces $s$ in that ratio by $s+d\ln 10$ and multiplies by $10^{u_0}$. Each curve is conditioned on its visible domain. The raw areas range from 0.999798 to 1.004110. [Bin diagnostics](results/bins.csv) report the means before any mixing.
- The original paper's Fig. 16 supplies six smooth shapes. The two axes are logarithmic. Each line is interpolated at the centers of the plotted violins. Only a shape ratio is needed, so a common factor of $h^2$ cancels. We vary the normalization for a controlled additive experiment. The resulting mixtures do not represent the authors' joint parameter fits.

## Calculation

Use the independent input powers $X_j$ of the original approximation in Eq. (6). Put $D_i(x)=0.6(x_{i-1}+x_{i+1})-x_i$. Eqs. (5), (7), (8) give an upward spike exactly when $D_i(x)<0$. Every extracted smooth shape $S$ satisfies $D_i(S)>0$ at all 12 interior positions. The common threshold uses the **mixed** neighboring powers.

For $f_j=j/T$ use $w_j=\ln((j+1)/j)$, following the log-width convention in the methods paper, Eq. (11). For reference binary spectrum $M$, set $B=w^\top M$ and $A=S/(w^\top S)$. The spectrum with smooth reference fraction $\eta$ is

$$Y=X+\frac{\eta}{1-\eta}BA,\qquad 0\leq\eta<1.$$

We evaluate the pure smooth endpoint separately. Each spike event now requires

$$-D_i(X)>\frac{\eta}{1-\eta}BD_i(A).$$

Thus every event shrinks with $\eta$ for a fixed draw. The count and its positive-probability event inherit this order. The code checks the sign and monotonicity. For a single bin integrate the center using its CDF $F_i$ and the neighbors with quantile functions $Q$,

$$P_i=\int_0^1\!\!\int_0^1\left[1-F_i\left(0.6(Q_{i-1}(s)+Q_{i+1}(t))+\frac{\eta}{1-\eta}BD_i(A)\right)\right]\,ds\,dt.$$

[comparison.csv](results/comparison.csv) uses 1,024 midpoint nodes per neighbor at zero dilution. Doubling from 512 changed the model probabilities by at most 0.0000034. The digitized and integrated model probabilities still differ by 0.01884–0.06213. The published curve has 12 vertices on bins 2 through 13 although the prose mentions 11. Its product of complements is 0.01314, consistent with the paper's rough percentage. Such a product generally fails for overlapping events. Even for the reconstructed marginals alone the product is 0.00742, whereas the joint calculation below gives approximately 0.000058 for no spike. Both of the latter numbers use the same reconstructed inputs.

### Overlapping events

For each input bin use 512 equiprobable cells. Keep a matrix of surviving probability indexed by the last two cell indices. Initialize each entry to $1/512^2$. For fixed center and right cells, all left cells above a single cutoff survive the no-spike constraint. Take the suffix sum over those left cells and divide by 512 to include the new right cell. Iteration gives the probability of no spikes while keeping shared bins consistent. Its complement gives the probability of at least one spike. The expected count just sums the 12 marginal probabilities.

The midpoint version uses the median within each cell. Evaluating each event with the center at its lower endpoint and its neighbors at their upper endpoints gives a subset of that event for every cell assignment. Reversing endpoints gives a superset. These inclusions also hold for the union and for count bounds, even though a shared cell has different roles in adjacent inequalities. Columns ending in lo and hi enclose the reconstructed integral up to floating-point error. They exclude digitization error, tail uncertainty, astrophysical systematics and uncertainty in the independence approximation.

### Normalization sensitivity

[run.py](run.py) reports two explicitly labeled references.

| Reference | Meaning of 50% | Expected spikes across the six shapes |
|---|---|---:|
| fig1_mean | Added band power equals that of the solid environmental mean in the methods paper, Fig. 1 | 2.26–2.38 |
| fig6_displayed | Added band power equals the expectation under the visible, normalized Fig. 6 densities | 2.49–2.60 |

The second reference is 80.09% of the first in band power. Under the visible distributions the first row therefore corresponds to about 55.53% of the resulting mean power. The authors discuss a long high-power tail in their supplement. The measured difference alone cannot establish its cause. We neither extrapolate past the displayed support nor silently rescale the binary draws.

## Separate check on observed powers

Use the corrected [NANOGrav 15-year free-spectrum KDEs v2.0.0](https://zenodo.org/records/21844115), HD-only analysis, first 14 bins. The release documents sampler corrections after publication of the original paper. With $\rho$ the timing-residual Fourier amplitude, $\Omega \propto f^5 \rho^2 T$ at fixed $T$ and Hubble constant, as in [Bringmann et al., Eq. (3.1)](https://arxiv.org/pdf/2611.23371#page=8). Hence we transform log-amplitude to log-power, dividing the density by two. Common multiplicative constants cancel from the event. We normalize on the released grid.

At bin 8 the published orange curve gives about 0.876 and the original prose gives 0.91. Eq. (6) applied to the corrected marginal data gives 0.9204. This is conditional on the observed data and an independence approximation. It does not measure the probability of a binary origin or a future detection rate.

For any coupling of the three posterior marginals, take thresholds $l,r$ and $t=0.6(l+r)$. Intersect the events that the left and right powers are at most $l,r$ and the center exceeds $t$. Bound the probability of this intersection by the union bound on its complement. For an upper bound use the reverse inequalities. With continuous marginals this gives

$$F_L(l)+F_R(r)-1-F_C(t)\ \le P_{\rm spike}\le\ 1+F_L(l)+F_R(r)-F_C(t).$$

Checking a grid of 1,025 quantiles per neighbor gives conservative bounds of approximately 0.591329 and 0.999504 for bin 8. No sharpness is claimed. A posterior from a single sky cannot substitute for repeated observations under a null and alternative.

## Reproduction

Run from the repository root with Python 3.13. The first run downloads two public PDFs and a numeric ZIP to a temporary cache. Use the same optional cache path for both scripts. Use a separate output directory to compare against the committed CSVs.

~~~sh
python -m pip install -r ellis/requirements.txt
python ellis/run.py --out ellis-rerun
python ellis/check.py --out ellis-rerun
~~~

[check.py](check.py) exhaustively checks 15,625 assignments on the first six published marginals, checks inverse CDFs and computes the posterior bounds. A separate dense-trapezoid implementation draws one million independent spectra from the digitized curves. Its largest deviations from the recorded calculations were 0.000817 for unmixed single-bin probabilities, 0.001225 for the mean count and 0.000131 for the union probability at equal added Fig. 1 power. Two runs with separate input caches produced byte-identical CSVs on the development system. These tests check numerical implementation. The original authors' files remain at the linked sources.

OpenAI Codex assisted with source extraction, derivation, software, checks and writing. No official assessment or new Lean certification is claimed.
