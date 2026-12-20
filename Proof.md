# PC-8644 · Discriminating discrete binaries with adjacent frequency bins

Jing-Hong Han, College of Science, China Agricultural University

## Answer and scope

**Scope of the simulation.** The population in Section 2 is illustrative. [The separate reconstruction from Ellis et al.](ellis/README.md) uses published power distributions. The array percentages below and the moment assumptions in the wave analysis cannot be transferred to that population without further work.

**Answer.** A test of one recovered spectrum can detect finite binary populations more often than it falsely rejects a matched smooth Gaussian background. The strength of the effect depends on the population, the noise and the decision rule. In the original 32-pulsar **added smooth power** experiment the joint test detects 7,059 of 12,000 held-out spectra at a smooth fraction of one half. The corresponding null count is 619 of 12,000. The pointwise 95% conditional interval for power is 57.94–59.71% ([run 3](results/run3.csv)). This is a prospective experiment, with no inference of an observed astrophysical fraction.

The problem's observable is $2\Omega_i-\Omega_{i-1}-\Omega_{i+1}$. All fractions refer to ensemble mean gravitational-wave energy in the active band, before timing noise. Keep the observing span and bin spacing fixed. The null and alternative at each fraction have identical total mean spectra and second moments. This prevents a fitted slope or amplitude difference from answering the question for us.

**Extended finite designs.** [Arrays.md](Arrays.md) compares 32, 100 and 200 pulsars at the same span and population. It also proves a finite-sample bound for unknown common strain amplitude. At equal added smooth power the 200-pulsar procedure detects 10,621 of 12,000 mixed skies with 412 false alarms out of 12,000 Gaussian controls. It combines 12 projected differences with one scale estimate from the recovered powers. The matched benchmark on the same skies uses only the 13 differences and gives 10,176 detections and 650 false alarms. These are achievable rates of different statistics.

**Road map.** Section 1 derives the covariance and sharp local optimal power. Section 2 specifies the array and the test behind the table. Section 3 solves the finite-noise probability problem at any fraction and extends the local result to added smooth power. Section 4 treats the fixed relative threshold of Ellis et al. [Limits.md](Limits.md) proves the ideal-array results, including unknown amplitudes, directional information, the competing source and pulsar limits, and the restriction to a particular cross-only weight.

For example, at a nominal false alarm probability of 0.05, the covariance-weighted energy test gives the following holdout rejection fractions. Each column uses the indicated smooth fraction. All rows use the same statistic construction, with null calibration for the corresponding design.

|Population and timing model|0|0.10|0.25|0.50|0.75|0.90|1|
|---|---:|---:|---:|---:|---:|---:|---:|
|Reference|.7527|.7261|.6787|.5707|.3769|.1780|.0488|
|More binaries at fixed mean power|.8204|.7837|.7145|.5387|.2706|.0999|.0458|
|400 ns white noise|.5086|.4742|.4093|.2839|.1465|.0712|.0540|
|Add smooth power at fixed binary level|.7565|.7345|.6877|.5883|.4163|.2267|.0497|
|Marginalize independent noise scales|.7461|.7194|.6721|.5620|.3657|.1701|.0549|
|Reference, cross terms only|.3841|.3599|.3228|.2428|.1462|.0793|.0519|

The additive row answers the case of a fixed binary level with increasing smooth power. The reference row instead keeps total power fixed. They use different seeds. At smooth fraction one the entries are null checks. For the additive row this is a normalized limiting experiment. In the reference case with 50% smooth power, one preselected upward spike has power .0925, the scan .5305, the energy test .5707 (95% conditional binomial interval .5618 to .5795), and a histogram score .5150. The energy test's measured null rejection here is .0509. Reporting several rules exposes their dependence on the population. Use one preselected rule on data. Selecting any significant result would require a new joint calibration.

## 1. What can be inferred without a population prior?

Let $X$ collect the real, post-fit timing coefficients of a single array. Work on their nonsingular support. Use the same response, noise law and total mean spectrum in the two hypotheses. A fixed linear timing fit, leakage and unequal pulsar geometry can all be included in the jumps and covariances below. Write $b=1-\eta$ for the binary fraction and take independent components

$$X_b=\sqrt b\,B+\sqrt{1-b}\,G+N,\qquad
 C=\int hh^\top\,d\nu(h),\quad G\sim{\cal N}(0,C),\quad N\sim{\cal N}(0,D).$$

Gaussianity applies to the **linear wave coefficients** of the smooth field. For example, if $x,y$ are independent centered normals of variance $\sigma^2$, $(x^2+y^2)/2$ is exponential with mean $\sigma^2$. Even a perfectly smooth ensemble spectrum gives fluctuating estimated powers. We retain the resulting joint quadratic forms. Smoothness of the mean by itself would not imply Gaussianity.

Here $B$ is a compound Poisson sum with a symmetric finite measure $\nu$ on wave vectors, and $D$ includes both timing noise and any common Gaussian leakage outside the modeled band. Assume $D>0$ and finite sixth jump moment for the local expansion. The recovered contrast vector $Y=F(X)$ has coordinates $X^\top Q_i X-c_i$ with real symmetric $Q_i$. The choice below performs the energy conversion **before** taking the second difference. It permits negative noisy estimates.

### What the four-point literature already establishes

[Lamb et al., *Finite Populations & Finite Time*](https://arxiv.org/abs/2511.09659) derive fourth moments of binary-induced Fourier coefficients, including the correction from Poisson fluctuations in source count (Eq. 20 and the polarized extension). [Kuntz, Smarra and Vaglio, *Looking for non-Gaussianity in Pulsar Timing Arrays through the Four Point Correlator*](https://arxiv.org/abs/2603.12311) separate Gaussian contractions from the connected contribution for four pulsars (Eqs. 16–17 and 36 of the preprint) and develop a perturbative likelihood. Equation numbers here refer to the cited preprints.

The pairing identity and the fourth-power scaling under wave-amplitude rescaling are background results. In PC-8644 the question is how a test on **one recovered spectrum** performs as smooth power is added. We propagate the connected term through the time response and adjacent-bin compression, derive an optimal local power envelope and give the entire fraction dependence for specified tests. Fourth moments alone do not determine those tail probabilities.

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

Diagonalize $H$ with eigenvalues $e_l$. For each output bin $i$ and spatial eigenmode $l$, average the two squared quadratures and weight them by $w_{il}$. The calibrated estimator (including both auto and cross terms) uses $w_{il}\propto e_l/(e_l+\rho_i)^2$, normalized by $\sum_l w_{il}e_l=1$, where $\rho_i$ is the reference ratio of projected timing noise to common variance averaged over its two quadratures. The cross-only version uses $(e_l-1)/\sum_l e_l(e_l-1)$, i.e. a matrix proportional to $H-I$ with exactly zero diagonal in pulsar coordinates. Subtract the expected weighted timing noise and Gaussian exterior contributions. Let $P$ be the resulting 15-vector. Its mean transfer matrix $J_{ik}$ is the average of the two diagonal entries of $V_k$ in output bin $i$. For a vector of within-bin PSD multipliers $a$, $\mathbb E P=Ja$. In the matched cases $a=\mathbf1$.

Since $\Omega\propto f^5 P_{\rm residual}$, set $\mu_i=(i/8)^{2/3}$ and $\widehat\Omega={\rm diag}(\mu)J^{-1}P$ in units of the reference mean at 8. This estimates bin-center energy under the stated within-bin shape. The condition number of $J$ is about 352. Its noise amplification enters the null calibration. Use

$$Y_i=\{2(\widehat\Omega_i-\mu_i)-(\widehat\Omega_{i-1}-\mu_{i-1})-(\widehat\Omega_{i+1}-\mu_{i+1})\}/\mu_i.$$

This is a deterministic recentering and rescaling of the requested contrast. In the additive experiment, divide by the increased total signal scale and match the null at that total. Exterior common leakage follows the total, timing amplitudes scale by $\sqrt b$ in normalized units and the endpoint $b=0$ is the limiting experiment.

Four upper-tail rules are reported. Use the single central spike at $i=10$, the maximum across bins standardized by null standard deviations, the energy $Y^\top\widehat{\rm Cov}_0(Y)^{-1}Y$, or the combined histogram score. The latter sums smoothed log frequency ratios in 32 pooled quantile bins for the standardized contrasts, their overall mean absolute value, the mean absolute value from center 11 onward and both extrema. It trains on the pure binary endpoint and the corresponding null. It uses dependent features, with no independence likelihood interpretation.

Each scenario uses 12,000 null training spectra and 12,000 pure binary training spectra, 12,000 new null calibration spectra, 12,000 further null validation spectra and 12,000 alternative evaluation spectra per fraction. No training or calibration arrays enter test counts. In the additive case the null training and calibration use the matched total at each fraction. The histogram positive training set is held at the pure binary endpoint throughout. Fractions share random draws within a split. Under exchangeability, rejecting above the 600th largest calibration score with independent continuous tie breakers has **unconditional** null size $600/12001$. Each reported interval is 95% equal-tailed Clopper–Pearson conditional on training and calibration. The CSV includes validation null intervals separately. These are pointwise intervals, excluding model and training uncertainty. No chi-square or independent-bin approximation is used for critical values. The optional histogram score and energy test differ in power, and the two occupancy curves even change order. Variance alone would miss this.


## 3. Power at any fraction, including added smooth power

Let $b=1-\eta$, with smooth fraction $\eta$. Fix the rule and use the same preprocessing under both hypotheses. Write $D_o$ for exterior common leakage and $D_t$ for timing noise in the vectorized experiment. With $C$ from Section 1 define

$$
D_b=\begin{cases}
D_o+D_t & \text{fixed total},\\
D_o+bD_t & \text{fixed binaries, added smooth power},
\end{cases}
\quad R_b=(1-b)C+D_b,\qquad \Sigma_b=C+D_b.
$$

The second row uses the normalization in Section 2. At fixed $b$, compare $X_b=\sqrt b B+G_b$, $G_b\sim\mathcal N(0,R_b)$ independent of $B$, against a Gaussian null with covariance $\Sigma_b$. We use $P_{0|b}$ for this matched null. This convention prevents accidental comparison to a different noise level. For the noise-scale mixture one may condition on the scales, then integrate the probabilities over their common law. For hidden scales, one must optimize the test for the marginal laws. An average of conditional optima can overstate achievable power.

### Strict discrimination and its finite-array ceiling

Suppose $R_b\succ0$ on the observation space and the fourth moments exist. For $0<b\le1$, $0<\alpha<1$ and at least one $S_{ii}>0$, the best test of that contrast or a vector containing it satisfies

$$
\alpha<\beta_b^*(\alpha)<1.
$$

The covariance identity in Section 1 applies at each fixed $b$ with $\Sigma_b$. In this design $\int h^\top Q_i h\,d\nu=\mathrm{tr}(Q_i C)=(2\mu_i-\mu_{i-1}-\mu_{i+1})/\mu_i>0$ by calibration and strict concavity. Thus $S_{ii}\ge\mathrm{tr}(Q_i C)^2/\Lambda>0$ for $\Lambda=\nu(\mathbb R^d)$, where $d$ is the dimension of the observed linear coefficients. Unequal variances give an event $E$ with higher probability under the alternative. The test $\alpha+\epsilon(1_E-P_{0|b}(E))$ for $0<\epsilon\le\min(\alpha,1-\alpha)$ gives the strict lower bound. The two raw laws have everywhere positive densities. Their images are mutually absolutely continuous. If miss probability tended to zero for a sequence of tests, null acceptance would tend to zero as well, contradicting the lower bound $1-\alpha$. For randomized tests include an independent uniform variable in both experiments.

### Exact representation with correlated bins

Write $F(x)_i=x^\top Q_i x-c_i$, let $\phi_R$ denote a centered Gaussian density, and let $u=\sqrt b\sum_{j=1}^k h_j$. For a measurable rule $0\le\psi\le1$, condition on the Poisson configuration to obtain

$$
\beta_b(\psi)=e^{-\Lambda}\sum_{k=0}^{\infty}\frac1{k!}
\int \left[\int\psi(F(x))\,\phi_{R_b}(x-u)\,dx\right]\prod_{j=1}^k\nu(dh_j).
$$

The empty sum has $u=0$. Truncation after $K$ terms indexed from zero through $K$ costs at most $\Pr(\mathrm{Pois}(\Lambda)>K)$. This representation retains interference of all waves. Conditional on any independently trained rule and calibration cutoff it gives the corresponding forecast probability. For arbitrary noise or prior mixtures integrate over their stated distributions.

For a single contrast diagonalize $R_b^{1/2}Q_iR_b^{1/2}$ with eigenvalues $\lambda_j$. Write $a_j$ for the coordinates of $R_b^{-1/2}u$ in the same basis. Completing the square, the contrast has the law of $\sum_j\lambda_j(Z_j+a_j)^2-c_i$ for independent standard normal $Z_j$. Its conditional characteristic function is

$$
\varphi(t\mid u)=e^{-itc_i}\prod_j\left[(1-2it\lambda_j)^{-1/2}
\exp\left(\frac{it\lambda_j a_j^2}{1-2it\lambda_j}\right)\right],
$$

where both factors are multiplied over all eigenvalues and the roots continue from $t=0$. Average over the configuration for $\varphi$. At a continuity point $q$, Fourier inversion gives

$$
\Pr_b(Y_i>q)=\frac12+\frac1\pi\int_0^\infty
\operatorname{Im}\!\left(e^{-itq}\varphi(t)\right)\frac{dt}{t}.
$$

For the null use $u=0$ and $\Sigma_b$. For joint characteristic functions use $Q=\sum_i t_iQ_i$, $c=\sum_i t_ic_i$ and evaluate at scalar argument one. Overlapping bins generally preclude multiplying marginal non-detection probabilities.

Let $L_b=dP_b^Y/dP_{0|b}^Y$. An exact expression for optimal size-$\alpha$ power is

$$
\beta_b^*(\alpha)=\inf_{\lambda\ge0}
\{\lambda\alpha+\mathbb E_{0|b}(L_b-\lambda)_+\}.
$$

The upper bound follows pointwise and equality follows by thresholding the likelihood ratio with randomization at a tie. Optimization is separate at each specified fraction. The table reports achievable performance of explicit rules.

### Why adding smooth power still gives a quadratic local law

Use fixed contrast matrices and allow a known deterministic recentering. Assume $R_b\to R_0\succ0$ and a finite sixth jump moment. Write $p_b=\phi_{\Sigma_b}$ and $f_b$ for the alternative density. The Section 1 interpolation at each $b$ now uses Gaussian covariance $\Sigma_b-tbC\succeq R_b\succeq cI$ for some $c>0$ near zero. Thus all derivative bounds are uniform, even if the normalized timing-noise covariance tends to zero. It follows that

$$
f_b-p_b=b^2 A_b+O_{L^1}(b^3),\qquad
A_b=\frac1{24}\int\partial_h^4p_b\,d\nu,\qquad
A_b\longrightarrow A_0\quad\text{in }L^1.
$$

The last step uses continuity of Gaussian derivatives on a compact set of positive definite covariances and the integrable fourth moment. Null sizes change uniformly by $o(1)$ since $p_b\to p_0$ in $L^1$. Mixing with the constant test zero or one restores the target size at a cost $o(1)$ in the score, in either direction. Consequently

$$
\beta_b^*(\alpha)=\alpha+b^2 K_\alpha+o(b^2),\qquad
K_\alpha=\sup_{\mathbb E_0\psi(F)=\alpha}\int\psi(F(x))A_0(x)\,dx>0.
$$

Indeed $\int A_0=0$ and $\int F_i^2 A_0=S_{ii}>0$ by four integrations by parts, so the projected signed measure is nonzero. Use its positive set and the randomized construction above. This proves the weak-binary law for **excess** power without assigning the same curve to every rule.

## 4. A fixed upward spike has a different dilution law

[Ellis et al., Section II.C, Eqs. (5)–(8)](https://arxiv.org/pdf/2308.08546) use a relative threshold $\iota=0.2$. Define

$$
L_i(x)=2x_i-(1+\iota)(x_{i-1}+x_{i+1}),\qquad m_i=-L_i(S).
$$

Here $S$ is a unit-level smooth spectrum and $U$ is the random binary spectrum at the same ensemble level. This section uses $S$ for a spectrum, distinct from the matrix in Section 1. With fixed population law and power rescaling, take $\Omega=\eta S+(1-\eta)U$ for the intrinsic additive powers or the recovered ideal limit justified in [Limits.md](Limits.md). In a finite array use Section 3 with the corresponding quadratic forms for $L_i(\widehat\Omega)$, retaining cross terms. This rule uses the neighboring powers as well as the contrast. The calibrated single-bin rule in the table uses a null quantile instead.

If $m_i>0$ on the chosen set $I$, then for $0\le\eta<1$

$$
P_{\rm spike}(\eta)=\Pr\left(\max_{i\in I}
\frac{L_i(U)}{m_i}>\frac{\eta}{1-\eta}\right).
$$

This follows by substituting the mixture in $L_i(\Omega)>0$ and taking the union. The right side decreases weakly to zero for almost surely finite responses, without requiring independent bins. For $m_i=0$, the bin contributes exactly when $L_i(U)>0$ for positive binary fraction. For $m_i<0$, the smooth spectrum alone triggers the rule.

For a Poisson configuration with $U=\sum_j u(\theta_j)$ and intensity measure $\nu$, substitute $t=\eta/(1-\eta)$ to obtain

$$
P_{\rm spike}=1-e^{-\Lambda}\sum_{k\ge0}\frac1{k!}
\int \mathbf 1\left\{\sum_{j=1}^kL_i(u(\theta_j))\le t m_i\ \forall i\in I\right\}
\prod_{j=1}^k\nu(d\theta_j).
$$

The tail error is again bounded by the Poisson tail. The decline of this fixed-threshold probability is compatible with perfect separation by shrinking two-sided thresholds in a noiseless infinite array.

## 5. Relation to earlier work and limits

[PC-8644](https://openrsi.foundation/openrsi-physics/commons/p/PC-008644/) asks for an observed **or planned** test and its dilution dependence. [Submission #3934](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934) identifies a jump measure from replicated contrasts with Gaussian errors on powers. Its [follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934#issuecomment-7873191648) also gives a single-spectrum overlap ceiling for a composite smooth class under an additive power model. We use that comparison explicitly in [Limits.md](Limits.md). Here the Poisson objects are waves. Recovery yields correlated quadratic forms from a single realization. The bound treats the optimal test after this reduction and the simulations give achievable power. The physical motivation is discussed in [2308.08546](https://arxiv.org/abs/2308.08546) and [the review](https://arxiv.org/abs/2512.18822). [NANOGrav's discreteness study](https://arxiv.org/abs/2404.07020) and [the customized noise analysis](https://arxiv.org/abs/2606.28554) motivate separating an isolated upward fluctuation from a population diagnostic. See also the [t-process forecast](https://arxiv.org/abs/2610.08906) and [interfering-source analysis](https://arxiv.org/abs/2610.32809).

The original table in this file assumes a known common amplitude and spectral shape per experiment, including exterior leakage. [Limits, Section 4](Limits.md#unknown-power-normalization-and-exterior-leakage) treats the idealized experiments with one or two unknown power scales. The numerical table above does not use those projections. [The finite-array extension](Arrays.md) treats a common unknown normalization with a calibrated ratio statistic, including the leakage in the template. Its level proof assumes known timing noise and a fixed spectral shape. A search over those parameters, cadence gaps, correlated clock noise, uncertain chromatic terms, or clipping resolvable systems needs its own null and alternative. A rejection can indicate a departure from the specified Gaussian smooth null without uniquely identifying binaries. A cosmological background with its own non-Gaussianity is outside this comparison. The numerical rates are design-specific. The local law requires matched covariances and regularity as stated. These limits matter for converting a forecast into an observational claim.

For the detailed ideal-array theorems, see [Limits.md](Limits.md). For checks, dependencies and the provenance of each quantitative claim see [Verification.md](Verification.md).
