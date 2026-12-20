# PC-8644 · What can an infinite array distinguish?

Jing-Hong Han · College of Science, China Agricultural University

[Main solution](Proof.md) · [Checks](Verification.md) · [Overview](README.md)

Keep the span, sampling, timing fit and bins of Section 2 fixed. Take $N$ pulsars, set both white and intrinsic red timing noise to zero and retain the Gaussian exterior leakage. Each decision sees one sky. Detection with probability tending to one and false-alarm probability tending to zero will be called consistent separation. All results use the independent pulsar phases, isotropic directions, uniform polarization and static-wave response specified in [Proof.md](Proof.md). The exact finite-distance response need not have the spatial factorization used below.

| Data retained | Assumptions | Conclusion |
|---|---|---|
| Calibrated frequency differences | Known matched reference and fixed finite population law | One two-sided difference suffices at every fixed positive binary fraction |
| Calibrated differences | Unknown template amplitude | Two differences suffice conditional on a responsive source |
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

**Unknown template amplitude.** More generally suppose both $s$ and the allowed null means lie in $a+L$ for a known proper linear subspace $L$. Take $v\perp L$ nonzero and subtract the known offset $a$ from the uncentered vector. The scalar projection has null mean zero, variance $O(1/N)$ for each fixed template and alternative limit $b\sum_j v^\top g_j$. Conditional on a responsive source, a continuous independent power mark makes exact cancellation a probability-zero event. The $N^{-1/4}$ absolute threshold gives pointwise consistency. For a single template of differences $d$, take $d_6(Y_N+d)_5-d_5(Y_N+d)_6$. Each row's normalization can be removed from both $d$ and the corresponding observable with only a common factor in this two-row determinant.

For a continuous frequency density, the projected factor is a real analytic function of frequency for a fixed finite sampling and timing projection. Full row rank of $AJ$ rules out an identically zero factor. Its zero set has measure zero. For a discrete grid this argument would be insufficient. [The interval check](checks/grid.py) verifies nonvanishing for the selected pair at all 360 nodes of the forecast and checks the signs of the template margins for the relative spike rule. A general subspace projection on a discrete grid must be checked separately.

**Additional directional information.** Without any fixed temporal spectrum, suppose the smooth null is still a zero-mean Gaussian field with spatial factor $H$ and a common unknown temporal covariance. Define $w_a=p_a-\bar p$ from pulsar directions and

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

**Empty populations.** Suppose every source responds almost surely and the remaining Gaussian field when $M=0$ is an allowed null. Even a full-data level-$\alpha$ rule has power at most $1-(1-\alpha)\Pr(M=0)$ by conditioning. The directional test attains it in the limit. For the unknown template case the scalar test above attains the same limit at pointwise asymptotic size by rejecting with independent probability $\alpha$ first, otherwise applying the threshold.

For $b>0$, rescaling the powers of a Poisson population of mean $\Lambda$ leaves empty probability $e^{-\Lambda}$. Retaining each source independently with probability $b$ at unchanged power gives empty probability $e^{-b\Lambda}$. These mechanisms have identical mean binary power but different optimal curves. At $b=0$ the alternative is the null. The fixed-reference proof in Section 2 permits a different answer because there the mean shift on an empty configuration is detectable. If the remaining Gaussian field is outside the specified null family, the empty-population ceiling does not apply.

## 5. Increasing both source count and pulsar count

Return to known matched mean and the calibrated all-sky vector. In the exact model $V_o\succ0$. Indeed the exterior has $29\times24$ positive nodes. With their negatives the distinct exponential nodes modulo 576 give a Vandermonde array of full time rank. The 30 output projections remain independent after fitting because the distinct integer harmonics and the polynomial columns form a full-column-rank confluent Vandermonde system. Thus positive quadrature weights give strict positivity. Very small eigenvalues can be clipped in floating-point simulations. The necessity proof uses the exact covariance.

**Theorem.** For $m=m_N\ge1$ and $b=b_N$, set $r_N=Nb^2/m$. There exist tests based on $Y_N$ with both errors vanishing iff $r_N\to\infty$, allowing sequence-dependent thresholds. If $r_N\to0$ the best power tends to size. This necessity statement concerns the specified compression only.

**Proof.** Use primes for the statistic formed from $P$ in place of $Z$. For each component, Gaussian pair contractions of the joint covariance and the Poisson fourth cumulant give

$$
\mathbb E(Y_{N,i}-Y'_{N,i})^2
 =2C_{ii}\delta_N/N+
 (b^2/m)\int\mathbb E_{\rm phase}[g_{N,i}(z)-g_{N,i}(u)]^2d\nu.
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
