# How much does increasing the array size help?

This archived comparison uses the illustrative population in Section 2 of the main analysis. For the published Ellis et al. population, see the [source-based calculation and its limits](ellis/README.md).

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008644/) · [Main analysis](Proof.md) · [Ideal limit](Limits.md) · [Code](arrays.py) · [Checks](checks/arrays_check.py)

**At equal binary and added smooth power**, the unknown-amplitude procedure below detects 10,621 of 12,000 independent 200-pulsar spectra, with one spectrum per decision. The corresponding Gaussian control has 412 false alarms out of 12,000. The thresholds are calibrated at a nominal upper level of 5%. Increasing the array size helps in this forecast. No array size is a universal detection threshold.

## 1. Comparison at fixed observing time

Use the same 24 years, 576 observations per pulsar, 100 ns white noise, independent intrinsic red noise, timing fit, 15 recovered powers, 13 neighboring differences, leakage model and Poisson population with rate 0.35 at 8 as in [Section 2](Proof.md#2-a-reproducible-24-year-planning-experiment). The designs have 32, 100 and 200 directions distributed by the same Fibonacci prescription. They are distinct, non-nested hypothetical arrays. Each uses a separate random seed. The source count distribution, including its 9.4065 mean in the active band, does not increase with pulsar count. Each decision uses one sky.

- **add** holds binary power fixed and adds smooth power. The total power relative to the reference is $1/(1-\eta)$ for $\eta<1$. At 1 we show the normalized Gaussian limit.
- **fixed** keeps total power at its reference value. In both experiments the Gaussian control matches the total spectrum including exterior power.
- **matched** uses the original energy statistic with the common amplitude supplied and a separate calibration at that total. This is a benchmark.
- **unknown** uses the 12 projected combinations of the adjacent differences and one scale estimate from the same 15 powers. A single threshold per geometry covers every common amplitude. It uses neither the true fraction nor the true amplitude at decision time.

The entries are held-out detection percentages. The last column is a null check. The rows share random realizations within each array, including the same zero-fraction endpoint.

|Pulsars|Regime|Rule|0%|10%|25%|50%|75%|90%|100%|
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
|32|fixed|matched|74.79|72.52|67.47|55.83|37.36|17.68|4.79|
|32|fixed|unknown|81.80|78.57|72.23|57.74|35.07|14.38|2.70|
|32|add|matched|74.79|72.75|68.39|57.93|41.58|22.53|4.88|
|32|add|unknown|81.80|79.91|75.88|65.46|45.76|23.68|5.15|
|100|fixed|matched|88.47|86.78|83.29|74.29|54.56|28.78|4.81|
|100|fixed|unknown|92.17|89.99|85.93|75.16|52.31|25.04|2.73|
|100|add|matched|88.47|86.98|83.91|75.79|59.06|34.98|5.04|
|100|add|unknown|92.17|90.79|88.39|81.11|63.49|36.51|4.18|
|200|fixed|matched|93.58|92.48|89.98|83.55|66.00|38.53|5.23|
|200|fixed|unknown|95.80|94.53|91.79|83.78|64.34|34.90|3.06|
|200|add|matched|93.58|92.58|90.51|84.80|70.32|44.76|5.08|
|200|add|unknown|95.80|94.98|93.52|88.51|74.63|48.16|4.49|

At 50% added smooth power, the pointwise 95% conditional intervals for the unknown-amplitude procedure are 64.60–66.31%, 80.40–81.81% and 87.92–89.07% in increasing order of array size. The scores, observables and actual validation sizes differ between procedures. A higher rate here does not imply that ignorance of the amplitude improves optimal power. The unknown-amplitude rule also uses the measured scale and can reject a spectrum with large relative fluctuations even when its absolute power is small. A test with known amplitude could use this rule too.

### Sensitivity to a wrong amplitude

For the 50% additive design, multiply the true strain of **all** gravitational waves by the indicated ratio, keeping timing noise and the threshold fixed. The nominal ratio 1 uses the unperturbed runs. The frozen benchmark at 0.9 and 1.1 deliberately applies that same matched rule with the wrong amplitude. Both count columns have denominator 12,000. Each false-alarm column uses pure Gaussian waves. Each detection column uses the mixed population.

|Pulsars|Rule|Strain ratio|False alarms|Detections|
|---:|---|---:|---:|---:|
|32|matched|1.0|578|6951|
|32|unknown|1.0|374|7855|
|32|unknown|0.9|349|7648|
|32|frozen|0.9|74|5911|
|32|unknown|1.1|388|8021|
|32|frozen|1.1|2197|8059|
|100|matched|1.0|579|9095|
|100|unknown|1.0|382|9733|
|100|unknown|0.9|356|9570|
|100|frozen|0.9|55|8118|
|100|unknown|1.1|398|9847|
|100|frozen|1.1|2365|9927|
|200|matched|1.0|650|10176|
|200|unknown|1.0|412|10621|
|200|unknown|0.9|403|10482|
|200|frozen|0.9|62|9458|
|200|unknown|1.1|437|10706|
|200|frozen|1.1|2581|10752|

For 200 pulsars with a 10% upward shift, the frozen benchmark rejects 21.51% of Gaussian skies. The unknown-amplitude rule rejects 3.64%. Only the latter has the amplitude-uniform level guarantee proved below. Timing noise, spectral shape and relative exterior power remain specified. An unknown red-noise law or a separate exterior normalization requires a different calibration.

Raw tables with counts, thresholds and intervals are available for [32](results/array32.csv), [100](results/array100.csv) and [200](results/array200.csv) pulsars. The older [32-pulsar table](results/run3.csv) uses other random draws. Its 58.83% matched result is retained as an independent historical forecast.

## 2. What fluctuates after timing recovery?

Use physical units relative to the reference amplitude. Let $p$ denote the 15 weighted quadratic powers **before** subtracting timing noise or exterior power. In the [notation of the ideal limit](Limits.md), let $F$ average the two diagonal quadratures, $V=V_a+V_o$ and $T_n$ denote the temporal covariance of timing noise. Take $A=D\operatorname{diag}(\mu)J^{-1}$ from that appendix. Use the calibrated reference weights $w_{i\ell}$ for all amplitudes. With $e_\ell$ the spatial eigenvalues, put $h_{i\ell}=w_{i\ell}e_\ell$, $v=F(V)$ and $n_i=F(T_n)_i\sum_\ell w_{i\ell}$. At strain ratio $a\ge0$ relative to the reference, put $s=a^2$. Then

$$
\mathbb E_s p=n+sv,\qquad
\operatorname{Cov}_s(p)=B_0+sB_1+s^2B_2
$$

under the Gaussian null. Write $K(U,W)_{ij}=\sum_{r\in i,t\in j}U_{rt}W_{rt}$ for the sum over the two quadratures in each bin. With entrywise products,

$$
B_0=\tfrac12 K(T_n,T_n)\odot ww^\top,\quad
B_1=K(V,T_n)\odot hw^\top,\quad
B_2=\tfrac12 K(V,V)\odot hh^\top.
$$

Indeed each independent spatial mode has covariance $T_n+s e_\ell V$. The covariance of two squared real Gaussian coordinates is twice their squared covariance. Expanding this square gives the three matrices, including the mixed term. The binary population has the extra connected fourth moment in [Section 1](Proof.md#1-what-can-be-inferred-without-a-population-prior).

For the centered $k=10$ contrast at reference amplitude, these are the diagonal entries of $AB_j A^\top$ in reverse order. All entries are variances or contributions to variance.

|Pulsars|GW alone|GW and timing mixed|Timing alone|
|---:|---:|---:|---:|
|32|0.961388|0.866277|0.234200|
|100|0.318579|0.321177|0.103954|
|200|0.159677|0.176713|0.061902|

The first column survives turning off timing noise at fixed weights. It includes Earth terms, pulsar terms and interference. For 32 pulsars the three Gaussian contributions are 0.307764, 0.305331 and 0.348292. Reoptimizing the weights at zero noise gives $5.310723^2/32=0.881368$. This sample variance of a recovered power difference has a different definition from the cosmic variance of the angle-binned HD curve. See [Allen](https://arxiv.org/abs/2205.05637) and [Allen and Romano](https://arxiv.org/abs/2208.07230). Adding another independent cosmic-variance error would count fluctuations twice.

## 3. Eliminate the mean amplitude and estimate the scale

Whiten the 13 contrasts at unit reference power using $R$ with $R A(B_0+B_1+B_2)A^\top R^\top=I$. Choose the 12 orthonormal columns of $U$ perpendicular to $RAv$ and set $L=U^\top RA$. Then $Lv=0$ for the **full** common template including leakage. Thus the mean of $z=L(p-n)$ vanishes at every amplitude. Equivalently $z$ can be formed from $A(p-n-\hat s v)$ with any fitted value. Estimate power by

$$
\hat s=\frac1{15}\sum_i (p_i-n_i)/v_i,\qquad
\tau_j=\operatorname{tr}(LB_j L^\top),\qquad
S(p)=\frac{\|z\|^2}{\tau_0+\tau_1\hat s+\tau_2\hat s^2}.
$$

The estimator is unbiased under the matched model and may be negative. The denominator evaluated at the true power equals the null mean of the numerator. We verify $\tau_0,\tau_2>0$ and $\tau_1^2<4\tau_0\tau_2$ in all three geometries. No independence between estimator and numerator is assumed. The entire ratio is calibrated.

In normalized additive simulation units set $b=1-\eta$ and $p'=bp$. Replace $p-n$ by $p'-bn$, replace $\hat s$ by $b\hat s$ and multiply the constant and linear coefficients in the denominator by $b^2$ and $b$, respectively. Both sides of the ratio scale by $b^2$. The resulting implementation has a finite limit as $b\to0$ almost surely. This conversion is solely for simulating different total powers. In physical units the observer uses the formula above unchanged.

## 4. Finite-sample calibration for every common amplitude

**Proposition.** In the specified Gaussian model the procedure below satisfies

$$
\sup_{a\ge0}\Pr_a\{S(p)>c\}\le \frac{k}{m+1},\qquad
m=12000,\quad k=600.
$$

The probability includes the independent calibration sample and one new sky. It applies to each fixed array. It need not hold conditionally for each realized threshold. The statistical bound uses exact arithmetic. The code uses double precision and independent checks of the polynomial conversion.

**Proof.** For each calibration row independently draw a unit Gaussian background $G$ with exterior leakage and independent timing noise $N$. Couple the family of nulls by $X(a)=N+aG$. Each of the 15 powers is a polynomial of degree at most two in $a$. Thus the numerator and denominator of the score are polynomials of degree at most four. Compactify via $u=a/(1+a)$ and multiply both by $(1-u)^4$. Each monomial $a^j$ becomes $u^j(1-u)^{4-j}$. The denominator at 1 is positive almost surely since the averaged unit signal power is positive.

Divide $[0,1]$ into 128 equal closed cells. On each cell use its local coordinate $t\in[0,1]$ and expand both polynomials in the degree-four Bernstein basis $b_i(t)={4\choose i} t^i(1-t)^{4-i}$. Write the coefficients as $c_i,d_i$. The code expands the two linear factors $u$ and $1-u$ at the endpoints by the binomial formula. When all $d_i>0$, the ratio is a convex combination of $c_i/d_i$ with weights $d_i b_i(t)/\sum_j d_j b_j(t)$. Take the largest coefficient ratio as an upper bound for that row throughout the cell. If the denominator check fails, use an infinite threshold and never reject. All three archived thresholds are finite.

On each cell take the $k$th largest of its $m$ row bounds. Use the maximum of the 128 resulting cutoffs as $c$. For any fixed true amplitude this dominates the $k$th largest actual score at that amplitude on the calibration sample, because it dominates the cutoff of the containing cell. Exchangeability of the $m$ scores at that amplitude and a new score gives the bound for strict rejection, including ties. This argument works simultaneously as a bound on size for arbitrary fixed amplitudes. No grid interpolation of rejection probabilities is needed. The same proof covers the limiting Gaussian endpoint.

## 5. Numerical design and limits

[The implementation](arrays.py) generates 12,000 independent Gaussian training skies for the matched covariance, 12,000 Gaussian calibration skies, 12,000 validation null skies and 12,000 independent binary evaluation skies per array. Each row contains independent active Gaussian, exterior Gaussian and timing terms as needed. The unknown-amplitude rule uses analytical reference whitening and shares the calibration sample. Its coupling uses the first active Gaussian component plus the exterior. The matched benchmark uses the corresponding mixture of the two independent Gaussian active draws. Both test rules evaluate the same validation and alternative spectra at each fraction.

The seeds are $8644000+10N$ and the next integer for the binary skies. Seeds differ from the original run. Intervals are two-sided 95% Clopper–Pearson intervals conditional on the trained rule and threshold. They exclude population uncertainty and threshold uncertainty. Fixed and additive rows share simulations within an array. The 100 and 200 pulsar designs are idealized forecasts with homogeneous timing quality. The results cannot establish detection in a particular real array, nor identify every possible cause of non-Gaussianity.
