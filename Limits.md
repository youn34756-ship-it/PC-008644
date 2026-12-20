# PC-8644 · What can an infinite array distinguish?

Jing-Hong Han · College of Science, China Agricultural University

[Main solution](Proof.md) · [Checks](Verification.md) · [Overview](README.md)

Keep the span, sampling, timing fit and bins of Section 2 fixed. Take $N$ pulsars, set both white and intrinsic red timing noise to zero and retain the Gaussian exterior leakage. Each decision sees one sky. Detection with probability tending to one and false-alarm probability tending to zero will be called consistent separation. All results use the independent pulsar phases, isotropic directions, uniform polarization and static-wave response specified in [Proof.md](Proof.md). The exact finite-distance response need not have the spatial factorization used below. We take the large-array limit within this fixed phase model. The short-wavelength approximation for a fixed pair is not a uniform error estimate as the sky becomes dense. See [Mingarelli and Mingarelli](https://arxiv.org/abs/1806.06979) and [Romano and Allen, Fig. 9](https://arxiv.org/abs/2308.05847).

| Data retained | Assumptions | Conclusion |
|---|---|---|
| Calibrated frequency differences | Known matched reference and fixed finite population law | One two-sided difference suffices at every fixed positive binary fraction |
| Calibrated differences | Unknown power normalization | Two centers for one unknown scale, three for separate active and exterior scales, conditional on a responsive source |
| Exact limiting all-sky vector | Arbitrary class of allowed mean differences | Exact overlap formula |
| Differences with an additional directional weight | Unknown isotropic Gaussian temporal covariance | Attainable empty-population ceiling |
| Calibrated differences with growing mean source count | Known matched reference, positive exterior covariance | Separation iff $N b^2/m\to\infty$ |
| The specified cross-only compression | Positive exterior covariance | Nonvanishing overlap |

## 1. The calibrated observable

Let $X$ be the $N\times30$ matrix of post-fit coefficients. In this appendix $H=K+I/2$ is the spatial matrix, $K$ the continuous positive semidefinite Earth-term HD kernel with diagonal $1/2$. Write $V_a,V_o$ for the temporal covariances of the active band and the exterior and $V=V_a+V_o$. At zero timing noise the calibrated weights become $1/(Ne_\ell)$ since $\sum_\ell e_\ell w_{i\ell}=1$. Hence

$$
 Z=H^{-1/2}X,\quad M_N=Z^\top Z/N=X^\top H^{-1}X/N.
$$

The symmetric inverse square root keeps the original direction labels. Let $F(M)$ average the two diagonal quadratures per output bin. Use the calibrated transfer $J$ and $\mu_k=(k/8)^{2/3}$, $k=4,\ldots,18$, with $F(V_a)=J\mathbf1$. Define

$$
(Du)_i=(2u_i-u_{i-1}-u_{i+1})/\mu_i,\qquad
 A=D\operatorname{diag}(\mu)J^{-1},\qquad i=5,\ldots,17 .
$$

Let $Q_i$ have the entries of row $i$ of $A$ halved and each repeated twice on its diagonal. These are single-row temporal matrices. The main solution uses the equivalent full-array forms. Define

$$
 Y_{N,i}=\operatorname{tr}(Q_i(M_N-V)),\quad
 d_i=\operatorname{tr}(Q_i V_a)=(D\mu)_i>0,\quad
 C_{ij}=2\operatorname{tr}(Q_iVQ_jV).
$$

Strict concavity gives $d_i>0$. The calibrated $Y_N$ equals the centered contrast in the forecast. The uncentered contrast after exterior subtraction is $Y_N+d$. Under the matched Gaussian null the rows of $Z$ are iid $\mathcal N(0,V)$ and Gaussian pairing gives **exactly** $\mathbb E_0Y_N=0$, $\operatorname{Cov}_0(Y_N)=C/N$. $C$ is positive definite because $V$ is positive definite and the $Q_i$ are linearly independent. Estimating powers given a known HD shape is different from reconstructing unknown correlations at many angles. See [Allen and Romano](https://arxiv.org/abs/2208.07230).

## 2. A direct consistency proof for a fixed population

Fix $b=1-\eta>0$ and the population law. Write $X=G_b+\sqrt b B$, with Gaussian spatial factor $H$, temporal factor $V_b=V_o+(1-b)V_a$, independent of the binary field $B$. Assume an almost surely finite source count and independent powers $L_j=\exp(\xi_j-1/2)$ with iid standard normal $\xi_j$. No uniform sampling of directions is needed in this section.

For any fixed center $i$, reject when $|Y_{N,i}|>N^{-1/4}$. The false-alarm probability is at most $C_{ii}/\sqrt N$. Under the alternative, evaluate the same centered statistic on $G_b$ alone. This constant term $a_N$ has mean $-bd_i$ and variance $2\operatorname{tr}(Q_iV_b Q_iV_b)/N$. Thus $|a_N|\ge bd_i/2$ with probability tending to one. This also settles the empty population.

Condition on count $s\ge1$, the Gaussian field, geometry, phases and $\xi_j-\bar\xi$. The common variable $u=\bar\xi/2$ remains normal with variance $1/(4s)$ and multiplies every wave by $e^u$. Including all interference terms,

$$
Y_{N,i}=a_N+\ell_N e^u+q_N e^{2u}.
$$

On the high-probability event above factor the polynomial as $a_N\prod_j(1-x/r_j)$ with at most two nonzero complex roots. For $|Y_{N,i}|\le\epsilon$, at least one factor has modulus at most $\delta=\sqrt{2\epsilon/(bd_i)}<1$. A constant polynomial cannot satisfy the event. The reverse triangle inequality confines $u$ to at most two intervals of length $\log((1+\delta)/(1-\delta))$. Conditional miss probability on this event is at most

$$
\frac{4\sqrt s}{\sqrt{2\pi}}\log\frac{1+\delta}{1-\delta}.
$$

Set $\epsilon=N^{-1/4}$ and integrate the bound capped at one over the fixed count distribution. Dominated convergence proves consistency. The coefficients may vary arbitrarily with $N$. The population energy statistic $N Y_N^\top C^{-1}Y_N$ also works with threshold $\sqrt N$ because its null mean is 13 and it dominates $NY_{N,i}^2/C_{ii}$. A calibrated fixed-size test can reach power one as well. The thresholds here use the theoretical covariance.

## 3. What remains of a single source?

From here suppose the empirical direction measure converges to uniform area on the sphere. The Fibonacci design has this property by equidistribution of irrational rotations on each fixed latitude band. For the joint limit multiply the base Poisson intensity $\nu(d\theta)$ on common source parameters by $m\ge1$ and divide each wave amplitude by $\sqrt m$. Pulsar phases are independent extra marks. The mean spectrum stays fixed. The base design has bounded antenna factors, a finite frequency grid and lognormal marks with all moments finite.

Let $P$ be the pulsar term of the full field times $\sqrt2$, decomposing the Gaussian components independently into Earth and pulsar parts. The following replacement is in the proof only. The actual statistic uses $Z$. Averaged over the source population, $Z$ and $P$ each have covariance $I\otimes V$ and cross covariance $(2H)^{-1/2}\otimes V$. Put $\delta_N=\operatorname{tr}(KH^{-1})/N$. Then

$$
\frac1N\mathbb E\|Z-P\|_F^2
=2\operatorname{tr}(V)\left[1-\frac1N\operatorname{tr}((2H)^{-1/2})\right]
\le 2\operatorname{tr}(V)\delta_N\to0 .
$$

Indeed the continuous kernel's feature map has compact image. Project onto the span of a finite $\sqrt\epsilon$-net. This writes $K=K_r+E_r$ with both pieces positive semidefinite, rank of $K_r$ bounded by $r(\epsilon)$ and diagonal of $E_r$ at most $\epsilon$. Hence $\delta_N\le r/N+2\epsilon$ since $K_r\preceq H$ and $H^{-1}\preceq2I$. The displayed inequality follows eigenvalue by eigenvalue. For $q_i(x)=x^\top Q_i x$, the average absolute difference between $q_i(Z_a)$ and $q_i(P_a)$ is bounded by $\|Q_i\|\|Z-P\|_F(\|Z\|_F+\|P\|_F)/N=o_P(1)$, also allowing bounded row weights. Rows inside a quadratic are treated as columns.

Given the common finite source list, rows of $P$ are independent. Each wave has mean zero over the pulsar phase. Cross terms disappear under this conditional average and the sampling variance of the average is $O(1/N)$ for each fixed list. The bounded single-source antenna is continuous except on a set of zero area. Thus angular averages converge. For a base single source let $z,u$ denote its $Z,P$ matrices. Define

$$
g_{N,i}(z)=N^{-1}\operatorname{tr}(Q_i z^\top z),\qquad
g_i(\theta)=\int\mathbb E_{\rm phase} q_i(u_p)\,\frac{d\Omega_p}{4\pi}.
$$

Then $g_N(z)$ and $g_N(u)$ converge to $g$ in $L^2(d\nu\,dP_{\rm phase})$. The preceding trace estimate integrated for one source has $V_a$ in place of $V$. It gives convergence of the difference in probability. The quadratic forms are dominated by a constant times $L$, since $\|H^{-1/2}\|\le\sqrt2$. This upgrades to the stated $L^2$ convergence. In particular $\int g\,d\nu=d$. At fixed $m=1$,

$$
Y_N \longrightarrow b\left(\sum_{j=1}^{M} g(\theta_j)-d\right)
$$

in probability under a coupling with the same common source list. Applying the same proof to individual powers before differencing justifies the ideal mixture in Section 4 of [Proof.md](Proof.md).

For node $j$ with quadrature weight $w_j$, dimensionless frequency $f_j$, intensity $\lambda_j$ and $30\times2$ temporal projection $R_j$, the orientation and phase average gives

$$
g_i=L\,\frac{5(1+6c^2+c^4)}{16}
\frac{w_j f_j^{-13/3}}{\lambda_j}
\operatorname{tr}(Q_iR_jR_j^\top),
$$

with $c$ the cosine of inclination. Each polarization has mean square $1/6$ over pulsar directions and the mixed product averages to zero. The inclination factor has mean one and second moment $355/252$ by integrating $c$ uniformly over $[-1,1]$. The second moment of $L$ is $\mathrm e$. Summing mean responses by input bin yields $AJ=D\operatorname{diag}(\mu)$ of full row rank. Thus $S=\int gg^\top d\nu$ is positive definite. This $S$ concerns the single-source limit.


## 4. Unknown mean spectra

**Only the exact limiting vector.** Suppose the null allows a measurable set $\mathcal S$ of mean differences including any fixed offsets. Write the observed limiting vector as $s+bU$, where $s$ is the smooth contribution and $U=\sum g_j$ the base binary difference vector. Under the pure Gaussian null the limit is a point in $\mathcal S$. The optimal power of a randomized rule of size at most $\alpha$ at every allowed point is exactly

$$
1-(1-\alpha)\Pr(s+bU\in\mathcal S).
$$

A rule must reject with probability at most $\alpha$ on $\mathcal S$ and at most one elsewhere. Taking both upper bounds pointwise attains the result. This specializes [Huang's single-spectrum bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934#issuecomment-7873191648) to noiseless limiting contrasts. It does not bound all sequences of rules exploiting shrinking residual fluctuations. Allowing every nonnegative binned mean makes the image all of difference space: solve the second-difference recursion and add a sufficiently large constant. Merely requiring smooth interpolation on a finite grid leaves this issue open. A quantitative curvature restriction instead gives a genuine overlap event.

### Unknown power normalization and exterior leakage

Use the observable **before** subtracting any unknown leakage. Define

$$
 W_N=A F(M_N),\quad o=A F(V_o),\quad d=A F(V_a)=D\mu,\quad t=d+o .
$$

In the reference experiment $Y_N=W_N-t$. Here every scale multiplies power. An unknown strain amplitude enters through its square. The transfer $A$ remains fixed. If the null temporal covariance is $\lambda_a V_a+\lambda_o V_o$, the mean of $W_N$ is $\lambda_a d+\lambda_o o$. Three different nuisance models give three different projections.

1. **Known exterior.** For $\lambda_o=1$ and unknown $\lambda_a$, use $d_6(W_N-o)_5-d_5(W_N-o)_6$. This is the earlier two-center formula since $W_N-o=Y_N+d$. A different known exterior uses its actual subtraction.
2. **Unknown common normalization.** For $\lambda_a=\lambda_o=\lambda$, use $t_6 W_{N,5}-t_5 W_{N,6}$. Applying the known-exterior formula to this null would give mean $(\lambda-1)(d_6 o_5-d_5 o_6)$. The interval calculation gives $-0.00127417<d_6 o_5-d_5 o_6<-0.00127415$. With that incorrect subtraction, for fixed $\lambda\ne 1$ the false-alarm probability of an absolute threshold shrinking to zero would tend to one.
3. **Two unknown normalizations.** If the scales are independent nuisance parameters, restrict to centers $I=(5,6,7)$ and take $\det[d_I,o_I,(W_N)_I]$. The first two columns are linearly independent by the preceding enclosure. The determinant is a linear contrast in the third column and its expectation vanishes for every pair of scales.

**Proof of separation.** Each statistic is $R_N=v^\top(W_N-a)$ for fixed $v$ orthogonal to the unknown template directions and known offset $a$. With $Q_v=\sum_i v_i Q_i$, the Gaussian null gives zero mean and variance $2\operatorname{tr}(Q_v V Q_v V)/N$ at temporal covariance $V$. For any fixed allowed Gaussian part of the alternative and a finite population, Section 3 gives the limit $b\sum_j v^\top g_j$. Conditional on at least one responsive source and $b>0$, an independent continuous power mark makes exact cancellation a probability-zero event. Thus the absolute threshold $N^{-1/4}$ gives pointwise consistency. Equivalently one can project off any known proper affine nuisance space if the projected single-source response is nonzero almost surely.

For a continuous frequency density, after factoring out the positive mark, inclination and frequency weights, the response is a real analytic function of frequency for the fixed finite sampling and timing projection. Full row rank of $AJ$ rules out an identically zero projection for nonzero $v$. Its zero set has measure zero. This does not settle a discrete grid. [The interval check](checks/grid.py) uses all 696 exterior nodes to compute $o$ and all 360 active nodes to check visibility. For $h_j=A F(R_j R_j^\top)$ with the positive source factors removed, the absolute projections in cases 1, 2 and 3 are respectively greater than $3.94\times10^{-5}$, $2.40\times10^{-5}$ and $1.21\times10^{-5}$ on the grid. These bounds do not imply a lower bound on physical source brightness.

**Optional uniform control.** For cases 2 and 3, one additional observable gives a uniform false-alarm bound. Use $U_N=\operatorname{tr}M_N$ and reject if $U_N>0$ and $|R_N|/U_N>N^{-1/4}$. Under a null with $V\ne0$, the mean of $U_N$ is $\operatorname{tr}V$, its variance is at most $2(\operatorname{tr}V)^2/N$, and the variance of $R_N$ is at most $2\|Q_v\|_{\rm op}^2(\operatorname{tr}V)^2/N$. Split at $U_N=\operatorname{tr}V/2$ and use Chebyshev twice. The false-alarm probability is at most

$$
 \min\{1,\ 8/N+8\|Q_v\|_{\rm op}^2/\sqrt N\}.
$$

The zero field is accepted by definition. For each fixed responsive alternative $U_N$ is tight by its bounded mean and the projected limit is almost surely nonzero, giving conditional power tending to one. The unnormalized pointwise argument uses the differences alone.

### Additional directional information

Without any fixed temporal spectrum, suppose the smooth null is still a zero-mean Gaussian field with spatial factor $H$ and a common unknown temporal covariance. Define $w_a=p_a-\bar p$ from pulsar directions and

$$
T_N=N^{-1}\sum_a w_a q(Z_a)^\top .
$$

This requires the individual rows, beyond the compressed all-sky $Y_N$. The same row replacement holds with the actual total ensemble covariance in the trace bound. For source direction $n$, put $x=p\cdot n$. The phase-averaged single-wave quadratic response is proportional to

$$
(1+x)^2\left[\frac{(1+c^2)^2}{4}\cos^2(2\varphi-\psi)+c^2\sin^2(2\varphi-\psi)\right].
$$

The transverse first moments vanish by azimuthal integration. The axial moment relative to the mean is $\int_{-1}^1 x(1+x)^2dx/\int_{-1}^1(1+x)^2dx=1/2$. Thus for the convention with denominator $1-p\cdot n$, at fixed base population,

$$
T_N\longrightarrow (b/2)\sum_j n_j g_j^\top .
$$

Conditional on the $g_j$, directions are independent and atomless in this model. With a responsive source exact cancellation would prescribe a single value of its direction after fixing all others. Under any allowed Gaussian null the limit vanishes.

A permutation test of $\|T_N\|_F$ using all row permutations with randomized ties has exact level $\alpha$ for every $N$ by exchangeability under the null. To show power, condition on the rows $q_a=q(Z_a)$. For a uniform permutation,

$$
\mathbb E_\pi\|T_N^\pi\|_F^2=
\frac{\sum_a\|w_a\|^2\sum_a\|q_a-\bar q\|^2}{N^2(N-1)}.
$$

Expand the square using $\sum_a w_a=0$. The mean absolute row norm is tight. The maximum divided by $N$ tends to zero in probability by conditional fourth moments for $P_a$, a union bound and the average absolute replacement bound. Hence $\sum_a\|q_a\|^2=o_P(N^2)$, and the permutation critical value tends to zero. Conditional power tends to one on the responsive event.

### Empty populations

Suppose every source responds almost surely and the remaining Gaussian field when $M=0$ is an allowed null. Even a full-data level-$\alpha$ rule has power at most $1-(1-\alpha)\Pr(M=0)$ by conditioning. The directional test attains it in the limit. For the unknown template case the scalar test above attains the same limit at pointwise asymptotic size by rejecting with independent probability $\alpha$ first, otherwise applying the threshold.

For $b>0$, rescaling the powers of a Poisson population of mean $\Lambda$ leaves empty probability $e^{-\Lambda}$. Retaining each source independently with probability $b$ at unchanged power gives empty probability $e^{-b\Lambda}$. These mechanisms have identical mean binary power but different optimal curves. At $b=0$ the alternative is the null. Check the empty-event assumption separately. With $V_o+(1-b)V_a$ on the empty event, cases 1 and 3 include that covariance when zero active power is allowed. In case 2 the projected empty mean equals $-b(t_6 d_5-t_5 d_6)\ne0$. In that experiment one can also detect the changed spectral balance of an empty band. Counting such rejections as individual source detections would be misleading. The fixed-reference proof in Section 2 permits a different answer because there the mean shift on an empty configuration is detectable. If the remaining Gaussian field is outside the specified null family, the empty-population ceiling does not apply.

## 5. Increasing both source count and pulsar count

Return to known matched mean and the calibrated all-sky vector. In the exact model $V_o\succ0$. Indeed the exterior has $29\times24$ positive nodes. With their negatives the distinct exponential nodes modulo 576 give a Vandermonde array of full time rank. The 30 output projections remain independent after fitting because the distinct integer harmonics and the polynomial columns form a full-column-rank confluent Vandermonde system. Thus positive quadrature weights give strict positivity. Very small eigenvalues can be clipped in floating-point simulations. The necessity proof uses the exact covariance.

**Theorem.** For $m=m_N\ge1$ and $b=b_N$, set $r_N=Nb^2/m$. There exist tests based on $Y_N$ with both errors vanishing iff $r_N\to\infty$, allowing sequence-dependent thresholds. If $r_N\to0$ the best power tends to size. This necessity statement concerns the specified compression only.

**Proof.** Use primes for the statistic formed from $P$ in place of $Z$. For each component, Gaussian pair contractions of the joint covariance and the Poisson fourth cumulant give

$$
\mathbb E(Y_{N,i}-Y'_{N,i})^2
 =2C_{ii}\delta_N/N+
 (b^2/m)\int\mathbb E_{\rm phase}\!\left[(g_{N,i}(z)-g_{N,i}(u))^2\right]d\nu.
$$

Indeed the paired cross term has factor $\operatorname{tr}((2H)^{-1})/N=1-\delta_N$, and a single jump's fourth power scales by $m(\sqrt{b/m})^4$. Thus the error is $o_{L^2}(N^{-1/2}+b/\sqrt m)$ by Section 3.

For the Poisson list $\Pi_m$ of intensity $m\nu$, condition on all common marks. With $\bar g_N=\mathbb E_{\rm phase}g_N(u)$ we obtain

$$
Y'_N=(b/\sqrt m)W_{m,N}+E_N/\sqrt N,\qquad
W_{m,N}=m^{-1/2}\int\bar g_N(d\Pi_m-m\,d\nu).
$$

Here $E_N$ is the sum of conditionally centered row quadratics divided by $\sqrt N$. The conditional mean follows by phase independence and $\int\bar g_Nd\nu=d$. By the Poisson variance identity one can replace $\bar g_N$ by $g$ with $o_{L^2}(1)$ error in $W$. Along any subsequence with $m\to m_*<\infty$ this converges in law to the corresponding centered Poisson integral $W_{m_*}$, by continuity of its characteristic exponent. Each component has no atom at zero: without responsive sources it equals $-\sqrt{m_*}d_i$, and otherwise at least one independent continuous mark enters with a nonzero coefficient. As $m\to\infty$ the centered exponent converges by second order expansion and finite second moment to that of $W_\infty\sim\mathcal N(0,S)$.

The row eighth moments are bounded uniformly. The base antenna is bounded, all lognormal moments exist and $m(b/m)^{k/2}\le1$ for $k\ge2$ bounds every source cumulant through order eight. This gives tightness of $E_N$ by conditional independence. For bounded $r_N$, put $B_a(\theta)=\mathbb E_{\rm phase}u_a u_a^\top$. Row $a$ has conditional covariance

$$
V+\frac bm \int B_a(\theta)(d\Pi_m-m\,d\nu).
$$

Its perturbation has mean square $O(b^2/m)=O(1/N)$ uniformly. Conditional fourth cumulants add over the independent phases and have expected absolute value $O(b^2/m)$. Pairing the conditional covariances now shows convergence in $L^1$ of the conditional covariance of $E_N$ to $C$. For any fixed linear combination the conditional fourth-order Lyapunov remainder has expectation $O(1/N)$ by the eighth moment bound. The conditional CLT gives convergence in probability of the conditional characteristic functions to that of $G\sim\mathcal N(0,C)$ (apply the deterministic CLT on almost surely converging subsubsequences). Boundedness gives joint convergence with $W$, independent in the limit.

Consequently, along each such subsequence,

$$
\begin{aligned}
r_N\to\infty &: \quad \sqrt m\,Y_N/b\Rightarrow W_{m_*},\\
r_N\to r<\infty &: \quad \sqrt N\,Y_N\Rightarrow G+\sqrt r\, W_{m_*}.
\end{aligned}
$$

Under the null $\sqrt N Y_N\Rightarrow G$. In the first regime reject for $|\sqrt N Y_{N,i}|>r_N^{1/4}$. Its null threshold diverges and the corresponding threshold in population units tends to zero. No limiting atom at zero implies consistency on every subsequence.

For necessity weak convergence alone would not control changing tests. Condition on everything except exterior Gaussian leakage. Each whitened row retains independent Gaussian covariance $V_o$ with arbitrary shift. For $Q(t)=\sum_i t_iQ_i$, $L(t)=V_o^{1/2}Q(t)V_o^{1/2}$ the characteristic function satisfies

$$
|\varphi_{\sqrt N Y_N}(t)|\le
\det(I+4L(t)^2/N)^{-N/4}
\le(1+c\|t\|^2/N)^{-N/4}.
$$

The noncentral factor has modulus at most one. The second bound follows from linear independence of the $Q_i$ and the determinant bound by one plus the trace of the positive increment. For $N\ge N_0>26$ the expression with $N_0$ is integrable in 13 dimensions and dominates. Fourier inversion gives pointwise density convergence, hence total variation convergence by normalization. At $r=0$ the two limiting laws coincide. For positive finite $r$ both densities are positive everywhere and their covariance difference is $rS$. The minimum error sum tends to one minus their total variation distance, strictly between zero and one. Every sequence failing to diverge has a bounded subsequence. This proves necessity.

In the critical regime with $m\to\infty$, $N Y_N^\top C^{-1}Y_N$ thus tends to a sum of independent $\chi^2_1$ variables with weights $1+r\lambda_j$, where $\lambda_j$ are generalized eigenvalues of $(S,C)$. [Deterministic inversion](checks/critical.py) evaluates this limit. It is separate from the finite design forecasts.

## 6. Why the particular cross-only weight retains overlap

Retain $V_o\succ0$. In the spatial eigenbasis take $x_\ell$ divided by $\sqrt{e_\ell}$. The forecast's cross-only contrasts equal

$$
\sum_\ell a_\ell A F(x_\ell x_\ell^\top)-A F(V),
\quad a_\ell=\frac{e_\ell(e_\ell-1)}{D_N},\qquad D_N=\operatorname{tr}(H^2)-N .
$$

Uniform area sampling makes $D_N/N^2$ tend to the positive sphere-pair average of the squared Earth kernel. Since $\operatorname{tr}H=N$, $e_{\max}\ge\operatorname{tr}(H^2)/N$. Its coefficient $a_*$ is therefore bounded below by a positive constant for large $N$, and $\sum|a_\ell|\le(\operatorname{tr}H^2+N)/D_N=O(1)$.

Condition on the binaries and all Gaussian modes except this one. The law is that of $R+a_* A F(xx^\top)$ with $x\sim\mathcal N(v,V_b)$, where $V_b=V_o+(1-b)V_a$ and $v$ is the selected binary shift. For the null use $V$ and $v=0$. The common unconditional second moments give a uniform bound on $\mathbb E\|R\|+\mathbb E\|v\|^2$. With probability at least one half both norms lie below a fixed bound.

On that event and for $y$ in the unit ball, solve $Aq=(y-R)/a_*$ by a bounded right inverse. Add a sufficiently large fixed multiple of the strictly positive kernel vector $J\operatorname{diag}(\mu)^{-1}\mathbf1$ to put the solutions into a common compact subset of the positive orthant. The Gaussian density is uniformly positive on the associated compact set of quadratures. Polar coordinates in each sine-cosine pair give the same property for their half squared radii. Integrating in a fixed small disk in the two-dimensional kernel and using the bounded linear Jacobian gives a common positive density lower bound on the unit ball. Removing the conditioning preserves at least half that bound. Thus the error sum stays bounded away from zero. This argument is specific to this cross-only weighting. It imposes no limitation on all possible cross-correlation estimators.
