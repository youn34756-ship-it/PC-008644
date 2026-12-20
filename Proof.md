# Can the one-bin second difference detect discrete binaries?

Jing-Hong Han, College of Science, China Agricultural University

## Answer and scope

Yes, with appreciable but incomplete discrimination in a specified prospective array. One spectrum per decision suffices. Neither a positive detection in existing data nor a universal percentage follows. The smooth fraction alone cannot specify a power curve, even fixing the mean spectrum, the angular covariance and the instrument. Below I give a quantitative non-identifiability bound across populations, an exact covariance law, a local *optimal rejection probability* law and five single-array forecasts. All fractions refer to **ensemble mean GW energy**, before adding timing noise. Source phases interfere before a bin power is recovered.

For example, at a nominal false alarm probability of 0.05, the covariance-weighted energy test gives the following holdout rejection fractions. Each column uses the indicated smooth fraction. All rows use the same statistic construction, with null calibration for the corresponding design.

|Population and timing model|0|0.10|0.25|0.50|0.75|0.90|1|
|---|---:|---:|---:|---:|---:|---:|---:|
|Reference|.7527|.7261|.6787|.5707|.3769|.1780|.0488|
|More binaries at fixed mean power|.8204|.7837|.7145|.5387|.2706|.0999|.0458|
|400 ns white noise|.5086|.4742|.4093|.2839|.1465|.0712|.0540|
|Add smooth power at fixed binary level|.7565|.7345|.6877|.5883|.4163|.2267|.0497|
|Marginalize independent noise scales|.7461|.7194|.6721|.5620|.3657|.1701|.0549|
|Reference, cross terms only|.3841|.3499|.3228|.2428|.1462|.0793|.0519|

Small rounding variations are immaterial. In the reference case with 50% smooth power, one preselected upward spike has power .0925, the scan .5305, the energy test .5707 (95% conditional binomial interval .5618 to .5795), and a histogram score .5150. The energy test's measured null rejection here is .0509. Reporting several rules exposes their dependence on the population. Use one preselected rule on data. Selecting any significant result would require a new joint calibration.

## 1. What can be inferred without a population prior?

Let $X$ collect the real, post-fit timing coefficients of a single array. Work on their nonsingular support. Use the same response, noise law and total mean spectrum in the two hypotheses. A fixed linear timing fit, leakage and unequal pulsar geometry can all be included in the jumps and covariances below. Write $b=1-\eta$ for the binary fraction and take independent components

$$X_b=\sqrt b\,B+\sqrt{1-b}\,G+N,\qquad
 C=\int hh^\top\,d\nu(h),\quad G\sim{\cal N}(0,C),\quad N\sim{\cal N}(0,D).$$

Here $B$ is a compound Poisson sum with a symmetric finite measure $\nu$ on wave vectors, and $D$ includes both timing noise and any common Gaussian leakage outside the modeled band. Assume $D>0$ and finite sixth jump moment for the local expansion. The recovered contrast vector $Y=F(X)$ has coordinates $X^\top Q_i X-c_i$ with real symmetric $Q_i$. The choice below performs the energy conversion **before** taking the second difference. It permits negative noisy estimates.

### Exact dilution of the extra variance

The covariance of $X_b$ is $\Sigma=C+D$ for all $b$. The fourth cumulant tensor is $b^2\int h^{\otimes4}d\nu$, by differentiating the Poisson log characteristic function $\int (\cos(\sqrt b\,u^\top h)-1)d\nu$. Pair contractions and the connected term therefore give

$$
 {\rm Cov}_b(Y_i,Y_j)=2\,{\rm tr}(Q_i\Sigma Q_j\Sigma)
 + b^2 S_{ij},\qquad
 S_{ij}=\int (h^\top Q_i h)(h^\top Q_j h)d\nu.
$$

The mean is invariant. The second term is positive semidefinite as a Gram matrix, even for overlapping contrasts, and includes all single-wave terms. The first includes chance interference as well as instrumental uncertainty. For any fixed linear combination with nonzero shot response the variance changes strictly for every $b>0$. The same difference holds with independent non-Gaussian nuisance noise of finite fourth moment common to both hypotheses, since its own cumulant cancels. For fixed binary amplitude with added smooth power, divide data by the square root of total relative power. Then timing noise covariance becomes $bD_{\rm timing}$, so the matched null must change too. The excess covariance at a given fraction retains the factor $b^2$. This is a variance statement. Power of a threshold test requires a distribution.

### A bound at every fraction, and an optimal local power law

For any measurable test of the observed contrasts with values in $[0,1]$, let $\alpha$ denote its null expectation, and put $M_r=\int\|D^{-1/2}h\|^r d\nu$. With Gaussian nuisance covariance fixed,

$$
 |\mathbb E_b\psi(Y)-\alpha|\le\min\{1,b^2 M_4/\sqrt{24}\}.
$$

In particular replace each jump by $h/\sqrt m$ and the intensity by $m\nu$. Covariance is unchanged and the upper bound decreases as $1/m$. Even a purely binary origin can be arbitrarily hard to distinguish. No nontrivial uniform discrimination guarantee holds over unrestricted finite populations. For a fixed population the following sharper local result quantifies what remains accessible after reduction to contrasts. Write $p$ for the centered Gaussian density with covariance $\Sigma$, $\partial_h=h\cdot\nabla$, and

$$
 U(x)=\frac{\int\partial_h^4 p(x)d\nu}{24p(x)},\qquad
 Z=\mathbb E_0[U(X)\mid Y].
$$

For $0<\alpha<1$, let $q_\alpha$ select the top null $\alpha$ fraction of $Z$, randomizing a tie at the cutoff. Among *all* size-$\alpha$ tests based on those contrasts,

$$
 \left|\sup_\psi \mathbb E_b\psi(Y)
  -\{\alpha+b^2 \mathbb E_0[q_\alpha Z]\}\right|
 \le b^3 M_6/\sqrt{720}
 + b^4 \sqrt{8!}\,M_4^2/(2(4!)^2).
$$

This bound can be numerically loose in large dimension. Its role is to prove the order, uniformly over tests. The score coefficient is strictly positive if any $S_{ii}>0$. At fixed total level the best possible *excess detection probability* then vanishes quadratically as the population is diluted away. There is no implication that each implemented power curve is a quadratic or that all tests are monotone.

**Proof.** Interpolate by replacing $B$ with a Poisson sum of intensity $t\nu$ and giving the remaining Gaussian component covariance $\Sigma-t bC$, for $0\le t\le1$. Call its density $p_t$, so $p_0=p$. The Poisson derivative adds one jump minus the original density. Differentiation of the Gaussian covariance subtracts $b\int\partial_h^2/2\,d\nu$. Symmetry gives $p'_t=L p_t$ with

$$L f=\int\left[\tfrac12(f(\cdot+\sqrt b h)+f(\cdot-\sqrt b h))-f-\tfrac b2\partial_h^2 f\right]d\nu.$$

All derivatives used here are integrable. Each $p_t$ is the convolution of the fixed Gaussian of covariance $D$ and a probability measure. For $r$ mixed directional derivatives of this Gaussian, the $L^1$ norm is at most $\sqrt{r!}\prod_j\|D^{-1/2}h_j\|$. Indeed after whitening, differentiate the generating function $\exp(v\cdot x-|v|^2/2)$. The expectation of the product of two generating functions is $\exp(v\cdot w)$. The second moment of the mixed derivative polynomial is the sum over permutations of products of inner products, bounded by $r!$ times the product of squared norms. Apply Cauchy–Schwarz. Translation and probability convolution preserve this upper bound. These estimates and the finite intensity justify differentiation under the integrals, also for $p''_t=L^2p_t$ (equivalently differentiate the Poisson series and the smoothed Gaussian).

Taylor's integral remainder through degree three, averaged over the two signs, bounds $\|Lp_t\|_1$ by $b^2 M_4/\sqrt{24}$. Integration proves the first inequality. Applying this remainder twice with commuting translated derivatives bounds $\|L^2p_t\|_1$ by $b^4\sqrt{8!}M_4^2/(4!)^2$. The degree-five translation formula gives $\|Lp-b^2pU\|_1\le b^3M_6/\sqrt{720}$. Now integrate $p''_t$ with weight $1-t$ to prove the stated remainder in $L^1$, hence uniformly for bounded tests after any measurable reduction. Conditioning gives $\mathbb E_0[\psi U]=\mathbb E_0[\psi Z]$. At cutoff $c$, $(\psi-q_\alpha)(Z-c)\le0$ pointwise and the size difference vanishes. Taking the upper bound and evaluating the cutoff rule for the lower bound proves the envelope. Allowing size at most $\alpha$ gives the same supremum by filling unused size via randomization.

Finally $\mathbb E_0 Z=0$ by integration of derivatives. Gaussian integration by parts four times against $(Y_i-\mathbb E_0Y_i)^2$ gives $\mathbb E_0[(Y_i-\mathbb E_0Y_i)^2 Z]=S_{ii}$, because its fourth directional derivative is $24(h^\top Q_i h)^2$. Thus $Z$ is nonconstant when $S_{ii}>0$. The upper fractional mean of a nonconstant centered random variable is positive for every interior fraction. This proves strictness. Independently, unequal variances imply unequal laws at every positive $b$, hence some test improves on size at every interior level by randomizing a set of positive probability difference with a constant rule.

The argument uses symmetric phases and finite moments. An untruncated distance population can violate them. There is no assertion of this local exponent in that case. The formula for a fixed design can also be applied conditionally on known noise scales. The numerical noise-mixture row below uses unconditional simulation.

## 2. A reproducible 24-year planning experiment

### Array and sources

Take 32 pulsars on a deterministic Fibonacci sphere, 576 evenly spaced midpoints over 24 Julian years, and independent white errors of 100 ns per time of arrival (400 ns in the sensitivity variation). Project out a constant, slope, quadratic, sine and cosine at annual and semiannual frequencies, and the first three harmonics of the span as low-frequency nuisance modes. Use the real sine and cosine projections at $k=4,\ldots,18$ after the fit, with normalization $2/576$. The unit-step contrasts use centers 5 through 17. This is a design study with specified cadence and noise, without use of collaboration data.

The common one-sided residual PSD is $A^2(f\,{\rm yr})^{-4/3}/(12\pi^2 f^3)$, $A=2.1\times10^{-15}$. The reference amplitude uses the revised fixed-slope estimate in [the NANOGrav noise study](https://arxiv.org/abs/2606.28554). Use $r=fT$ with $T=24$ years. In units of $A\,{\rm yr}\,24^{5/3}/\sqrt{12\pi^2}$ per residual, the variance measure of each sine or cosine coefficient is $r^{-13/3}dr$. This follows from multiplying the one-sided PSD by $df$. Intrinsic red noise is independent by pulsar with 0.25 times the reference strain amplitude in this same convention and the same index. The nuisance-scale variant multiplies each pulsar's entire noise realization by $\exp(0.2Z-0.04)$ for iid standard normal $Z$, with unit mean *squared* scale. Both null and alternative marginalize these unknown draws, keeping the estimator weights fixed.

Define a finite frequency model using 24 Gauss–Legendre nodes and weights $r_j,d_j$ on every interval $[k-1/2,k+1/2]$, $k=1,\ldots,44$. Write $W$ for the post-fit projection matrix and $R_j$ for its action on the two sinusoidal columns at $r_j$. Thus $V_k=\sum_{j\in k} d_j r_j^{-13/3}R_jR_j^\top$ is the temporal covariance per unit diagonal spatial response. This implements off-grid leakage of **both** quadratures. Frequencies outside those intervals are omitted. In the exterior bins 1–3 and 19–44 include Gaussian common power under both models. Their sum $V_o$ includes leakage past the timing fit. Let $V_a$ sum the fifteen active bins.

The smooth model uses an isotropic Gaussian tensor signal with the same mean power as the binary model in every active bin. Its pulsar covariance $H$ has unit diagonal and off-diagonal $1/2+(3/2)x\log x-x/4$, $x=(1-p\cdot q)/2$. This matched-slope control isolates discreteness, including the case where the two physical spectra overlap locally. It does not assume every early-Universe spectrum has this slope.

In the binary model each active node has independent Poisson intensity $\lambda_j=d_j\,\lambda_8(r_j/8)^{-11/3}$, with $\lambda_8=0.35$ or $2$ per unit $r$ at 8. They give 9.4065 and 53.7514 expected binaries respectively in the active band. They are illustrative occupancy scenarios, without fitting a galaxy population. Each source has independent lognormal power mark $L=\exp(Z-1/2)$ and a sky direction $n$ uniform in area. For transverse orthonormal axes $m,l$, set $u=p\cdot m$, $v=p\cdot l$. Rotate the two responses $((u^2-v^2)/2,uv)/(1-p\cdot n)$ through a common uniform polarization angle, giving $F_+,F_\times$. Draw inclination cosine $c$ uniformly in $[-1,1]$, a common uniform orbital wave phase $\phi$, and iid uniform pulsar phases $\phi_p$. The complex vector has entries

$$h_p=\sqrt{15/4}\ e^{i\phi}(1-e^{i\phi_p})
 [ (1+c^2)F_+/2+icF_\times].$$

The sky average of the squared response norm is $1/3$, polarization and inclination give $2/5$, and the pulsar term doubles the diagonal. The isotropic Earth-term integral gives the Hellings–Downs off-diagonals. The code checks the full normalization numerically. The vector is proper by the common uniform phase. Send the real and imaginary parts through $R_j$ with scale $\sqrt{2L d_j r_j^{-13/3}/\lambda_j}$. Its squared amplitude scales as $r_j^{-2/3}$ as expected for monochromatic circular inspiral timing residuals. Summing the waves gives covariance $V_a\otimes H$. The simulator uses the independent pulsar-phase approximation, neglecting binary evolution across the pulsar delay, source removal and intrinsic chirping over the observation.

### Recovery and tests

Diagonalize $H$ with eigenvalues $e_l$. For each output bin $i$ and spatial eigenmode $l$, average the two squared quadratures and weight them by $w_{il}$. The calibrated estimator uses $w_{il}\propto e_l/(e_l+\rho_i)^2$, normalized by $\sum_l w_{il}e_l=1$, where $\rho_i$ is the reference ratio of projected timing noise to common variance averaged over its two quadratures. The cross-only version uses $(e_l-1)/\sum_l e_l(e_l-1)$, i.e. a matrix proportional to $H-I$ with exactly zero diagonal in pulsar coordinates. Subtract the expected weighted timing noise and Gaussian exterior contributions. Let $P$ be the resulting 15-vector. Its mean transfer matrix $J_{ik}$ is the average of the two diagonal entries of $V_k$ in output bin $i$. For a vector of within-bin PSD multipliers $a$, $\mathbb E P=Ja$. In the matched cases $a=\mathbf1$.

Since $\Omega\propto f^5 P_{\rm residual}$, set $\mu_i=(i/8)^{2/3}$ and $\widehat\Omega={\rm diag}(\mu)J^{-1}P$ in units of the reference mean at 8. This estimates bin-center energy under the stated within-bin shape. The condition number of $J$ is about 352. Its noise amplification enters the null calibration. Use

$$Y_i=\{2(\widehat\Omega_i-\mu_i)-(\widehat\Omega_{i-1}-\mu_{i-1})-(\widehat\Omega_{i+1}-\mu_{i+1})\}/\mu_i.$$

This is a deterministic recentering and rescaling of the requested contrast. In the additive experiment, divide by the increased total signal scale and match the null at that total. Exterior common leakage follows the total, timing amplitudes scale by $\sqrt b$ in normalized units and the endpoint $b=0$ is the limiting experiment.

Four upper-tail rules are reported. Use the single central spike at $i=10$, the maximum across bins standardized by null standard deviations, the energy $Y^\top\widehat{\rm Cov}_0(Y)^{-1}Y$, or the combined histogram score. The latter sums smoothed log frequency ratios in 32 pooled quantile bins for the standardized contrasts, their overall mean absolute value, the mean absolute value from center 11 onward and both extrema. It trains on the pure binary endpoint and the corresponding null. It uses dependent features, with no independence likelihood interpretation.

Each scenario uses 12,000 null training spectra and 12,000 pure binary training spectra, 12,000 new null calibration spectra, 12,000 further null validation spectra and 12,000 alternative evaluation spectra per fraction. No training or calibration arrays enter test counts. Fractions share random draws within a split. Under exchangeability, rejecting above the 600th largest calibration score with independent continuous tie breakers has **unconditional** null size $600/12001$. Each reported interval is 95% equal-tailed Clopper–Pearson conditional on training and calibration. The CSV includes validation null intervals separately. These are pointwise intervals, excluding model and training uncertainty. No chi-square or independent-bin approximation is used for critical values. The optional histogram score and energy test differ in power, and the two occupancy curves even change order. Variance alone would miss this.

### Relation to earlier work and limits

[PC-8644](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8644) asks for an observed **or planned** test and its dilution dependence. [Submission #3934](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934) identifies a jump measure from replicated contrasts with Gaussian errors on powers. Here the Poisson objects are waves. Recovery yields correlated quadratic forms from a single realization. The bound treats the optimal test after this reduction and the simulations give achievable power. The physical motivation is discussed in [2308.08546](https://arxiv.org/abs/2308.08546) and [the review](https://arxiv.org/abs/2512.18822). [NANOGrav's discreteness study](https://arxiv.org/abs/2404.07020) and [the customized noise analysis](https://arxiv.org/abs/2606.28554) motivate separating an isolated upward fluctuation from a population diagnostic. See also the [t-process forecast](https://arxiv.org/abs/2610.08906) and [interfering-source analysis](https://arxiv.org/abs/2610.32809).

The forecasts assume a known common amplitude and spectral shape per experiment. A search over those parameters, cadence gaps, correlated clock noise, uncertain chromatic terms, or clipping resolvable systems needs its own null and alternative. A rejection can indicate a departure from the specified Gaussian smooth null without uniquely identifying binaries. A cosmological background with its own non-Gaussianity is outside this comparison. The numerical rates are design-specific. The local law requires matched covariances and regularity as stated. These limits matter for converting a forecast into an observational claim.
