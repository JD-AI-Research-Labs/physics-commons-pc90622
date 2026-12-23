# A nearly invariant density for a nonthermal Hamiltonian mean-field gas

## Result and idea

For the attractive Hamiltonian mean-field model and the precise product data of [Physics Commons PC-90622](https://github.com/OpenRSI-Foundation/physics-commons/issues/5004), we prove

$$
 \mathbb P\!\left(
   \sup_{|t|\le T_N}\|\mu_N(t)-\mu_0\|_{\rm Lip}>\varepsilon
 \right)\longrightarrow0
 \qquad(\varepsilon>0,\quad T_N=o(N^{5/8})).
 \tag{1}
$$

Here $\|\lambda\|_{\rm Lip}=\sup_{\|\varphi\|_\infty+\operatorname{Lip}(\varphi)\le1}\int\varphi\,d\lambda$, and $\mu_N(t)$ places mass $1/N$ at each particle at time $t$. This includes the requested $N^{1/2}$ time scale. It leaves the further milestones $N$ and larger powers open. The proof uses a static calculation with independent samples. First a quadratic change of density cancels the leading logarithmic derivative exactly. The mean-square size of the time-averaged cubic term is small for long averaging windows and large particle numbers. A signed correction then reduces the whole Liouville error to $O(N^{-5/8})$. The last step passes to an event over the entire time interval, including excursions between observation times.

## 1. Derivatives of the empirical fields

Write $b=\sqrt{2000}$, $g(p)=8(1+p^2/b^2)^{-3}/(3\pi b)$ and $\mu_0=d\theta\,g(p)dp/(2\pi)$. Let $P=\mu_0^{\otimes N}$, let $\Phi_t$ denote the particle flow, and write $\delta=N^{-1/2}$. The normalized centered fields, as functions of the configuration, are

$$
 Z_k(\varphi)=\delta\sum_{j=1}^N
 \left[e^{ik\theta_j}\varphi(p_j)-\mathbf 1_{\{k=0\}}\int\varphi g\right],
 \qquad m=Z_1(1).
$$

A bar denotes complex conjugation. The equations are
$$
 \dot\theta_j=p_j,\qquad
 \dot p_j=\delta\,\frac{m e^{-i\theta_j}-\bar m e^{i\theta_j}}{2i}.
$$
This is the sign of the attractive interaction in the question. The flow is globally defined by bounded acceleration and smoothness, and preserves Lebesgue volume by zero divergence.

Write $\mathcal D$ for differentiation along the flow. On field polynomials compute $\mathcal D=\mathcal L+\delta\mathcal B$ using the product rule and

$$
 \begin{aligned}
 \mathcal L Z_k(\varphi)&=ik Z_k(p\varphi)
  +\frac{\mathbf 1_{\{k=1\}}m-\mathbf 1_{\{k=-1\}}\bar m}{2i}
  \int\varphi' g,\\
 \mathcal B Z_k(\varphi)&=\frac1{2i}
 \left[m Z_{k-1}(\varphi')-\bar m Z_{k+1}(\varphi')\right].
 \end{aligned}
 \tag{2}
$$

These follow by differentiating each summand and extracting the means of the zero modes. At $k=0$ the first term of $\mathcal L$ is understood to be zero. These rules can be used formally on the displayed expressions and then evaluated on particle configurations. Only their sum has to define the true particle derivative. Both commute with conjugation.

Define two real functions and constants
$$
 f(p)=\frac{b}{b^2+p^2},\qquad h(p)=\frac{p}{b^2+p^2},
 \qquad c=\frac12\int h'g,\qquad \kappa=\frac3{1-c}.
$$
Thus $|c|\le 1/(2b^2)$ and $\kappa<4$. With $F=Z_1(f), H=Z_1(h)$ set
$$
 Q=\kappa(|F|^2-|H|^2),\qquad
 d\nu=\frac{e^Q}{\mathbb E_P e^Q}\,dP.
$$

Let $\rho$ and $w$ be the Lebesgue densities of $P$ and $\nu$ respectively. Since $(\log g)'=-6h$,
$$
 \mathcal D\log\rho=-6\operatorname{Im}(m\bar H).
$$
By $pf=bh$, $ph=1-bf$ and $\int f'g=0$, (2) gives
$$
 \mathcal L F=ibH,\qquad \mathcal L H=i(m-bF)-icm.
$$
Consequently $\mathcal L Q=2\kappa(1-c)\operatorname{Im}(m\bar H)$ and the cancellation is exact,
$$
 \mathcal D\log w=\delta R,\qquad
 R=\mathcal B Q
 =\kappa\operatorname{Im}
 \sum_{\varphi=f,h} s_\varphi
 \overline{Z_1(\varphi)}
 \left[m Z_0(\varphi')-\bar m Z_2(\varphi')\right],
 \quad s_f=1,\quad s_h=-1.
 \tag{3}
$$

We record two uniform integrability facts. By Hoeffding, for $V=F,H$,
$\Pr_P(|V|>r)\le4e^{-b^2r^2/4}$, using the real and imaginary parts and $\|\varphi\|_\infty\le1/b$. In particular $\mathbb E_P e^{2|Q|}$ is bounded uniformly in $N$ by Cauchy–Schwarz. Also $\mathbb E_P e^Q$ is bounded away from zero by Jensen. Thus
$$
 \|d\nu/dP\|_{L^2(P)}+\|dP/d\nu\|_{L^2(\nu)}\le C .
 \tag{4}
$$
Every field of a bounded test function has fixed finite $L^r(P)$ norms bounded by $C_r\|\varphi\|_\infty$, again by independence and boundedness. Below all unqualified probabilistic norms are under $P$.

## 2. Linearized observables and cancellation in the first harmonic

Define $R_t$ by replacing every field in (3) by its evolution under the rule $\mathcal L$. In particular $R_0=R$ and $\partial_t R_t=\mathcal L R_t$. The zero harmonics stay fixed and the second harmonic becomes $Z_2(e^{2ipt}\varphi')$. To describe the first harmonics for $\psi=1,f,h$, define
$$
 K_\psi(t)=\frac1{2i}\int (e^{ipt}\psi(p))' g(p)\,dp
 =\frac i2\int e^{ipt}\psi(p)g'(p)\,dp,\qquad t\ge0.
$$
All these functions decay exponentially by shifting the contour to $\operatorname{Im}p=b/2$, using the rational integrands with poles off the strip and integrable decay at infinity. Also
$$
 K_1(t)=\tfrac12 t e^{-bt}(1+bt+b^2t^2/3),
 \qquad \int_0^\infty |K_1(t)|\,dt=\frac5{2b^2}<1.
$$
The Fourier transform here follows by differentiating the transform of $(p^2+b^2)^{-1}$ twice with respect to $b^2$ before applying the normalizing constant. The same strict inequality holds with a sufficiently small exponential weight. Hence $r=\sum_{j\ge1}K_1^{*j}$ and $r_\psi=K_\psi+K_\psi*r$ are integrable with this weight, where convolutions are causal.

The first harmonic at time $t$ is
$$
 Z_1\!\left(e^{ipt}\left[\psi(p)+\int_0^t r_\psi(u)e^{-ipu}\,du\right]\right).
 \tag{5}
$$
Indeed, the free evolution is multiplication by $e^{ipt}$ in the test. The additional scalar forcing in its test equation is $(2i)^{-1}\int(\text{current test})'g$. Inserting (5) gives $K_\psi+K_1*r_\psi=r_\psi$, verifying (2) and the initial condition by direct differentiation. Thus no assertion about a propagator on a space of singular measures is needed.

Write $A_\psi(p)=\psi(p)+\int_0^\infty r_\psi(u)e^{-ipu}\,du$. These functions have bounded derivatives of every fixed order. The test in (5) differs from $e^{ipt}A_\psi(p)$ by $O(e^{-\eta t})$ in the uniform norm and in its first momentum derivative, for some $\eta>0$. The key identity is
$$
 \frac{A_\psi(p)}{A_1(p)}
 =\psi(p)-\frac12\int
      \frac{\psi(v)-\psi(p)}{v-p}g'(v)\,dv\ \in\mathbb R.
 \tag{6}
$$
In fact, writing $\widehat K(p)=\int_0^\infty K(u)e^{-ipu}du$, the convolution formulas give $A_1=(1-\widehat K_1)^{-1}$ and $A_\psi=\psi+\widehat K_\psi A_1$. To compute $\widehat K_\psi-\psi(p)\widehat K_1$, insert $e^{-\epsilon u}$ and integrate in $u$ first. The resulting factor is
$$
 \frac i2\,\frac{\psi(v)-\psi(p)}{\epsilon-i(v-p)} .
$$
It is bounded by $\|\psi'\|_\infty/2$. Dominated convergence against $g'$ yields (6). In particular $A_1\overline{A_\psi}$ is pointwise real. This will remove a potential nondecaying pairing in the cubic expression.

## 3. Two static moment bounds

For $S\ge1$ put
$$
 \overline R^{\,S}=\frac1S\int_0^S R_t\,dt,\qquad
 \Psi_S=\int_0^S(1-t/S)R_t\,dt.
$$
Here the overline with superscript $S$ denotes an average. We claim uniformly in $S,N$ that
$$
 \|\overline R^{\,S}\|_2\le C(S^{-1/2}+N^{-1/2}),
 \qquad
 \|\mathcal B\Psi_S\|_2
    \le C(S^{3/2}+S^2 N^{-1/2}).
 \tag{7}
$$
We also have $\|\Psi_S\|_4\le CS$ by the bounded tests in (5) and Hölder.

Here are the moment rules used to prove (7).

* For an even fixed number $d$ of normalized centered fields with uniformly bounded tests, the expectation of the product is the sum over all pairings of products of two-field expectations, up to $O_d(N^{-1})$ for fixed test bounds. Indeed expand in particle labels. A singleton index has zero expectation. The paired assignments with all pairs using distinct labels contribute the pairing expression times $(N)_{d/2}/N^{d/2}=1+O_d(N^{-1})$, with the falling factorial. Every other nonvanishing partition has at most $d/2-1$ distinct labels. This argument applies to complex fields by treating conjugation as replacement of $k,\varphi$ by $-k,\overline\varphi$.
* We encounter fields $Z_k(e^{i\alpha pt}a(p))$ with fixed integer angular index $k$, fixed integer frequency multiplier $\alpha$, and bounded amplitudes with two bounded derivatives. Their two-field expectation with $Z_l(e^{i\beta ps}b_0(p))$ vanishes unless $k+l=0$. In the latter case its magnitude is bounded by
$$
 C\left[\langle\alpha t+\beta s\rangle^{-2}
     +\mathbf1_{\{k=l=0\}}\langle\alpha t\rangle^{-2}
         \langle\beta s\rangle^{-2}\right],
 \qquad \langle v\rangle=1+|v|.
 \tag{8}
$$
This follows by integrating the product against $g$ and subtracting the product of means for the zero indices, then integrating twice by parts. The derivatives of $g$ through order two are integrable. In particular if $\alpha\ne0$, the integral of the right side in $t\in[0,S]$ is bounded independently of $s$.

For the first bound of (7), we may replace (5) by $Z_1(e^{ipt}A_\psi)$ throughout. The error in $R_t$ has $L^2$ norm $O(e^{-\eta t})$. Call the replaced polynomial $\widetilde R_t$. Its two types of cubic monomials have angular indices, up to simultaneous sign reversal,
$$
 (-1,1,0)\qquad\text{or}\qquad(-1,-1,2),
$$
with each frequency multiplier equal to its angular index. In the pairing expansion of $\mathbb E_P[\widetilde R_t\widetilde R_s]$, any pair joining nonzero indices at different times costs $C\langle t-s\rangle^{-2}$ by (8). All other factors are bounded. Without such a pair, both monomials must be of the first type and each must pair its two nonzero indices internally. Those contributions vanish after taking the imaginary parts in (3). Indeed the zero-mode fields are real, and the internal contraction is $\int A_1\overline{A_\psi}g$, real by (6). The pairing sum therefore gives the bound
$$
 \left|\mathbb E_P[\widetilde R_t\widetilde R_s]\right|
 \le C\big(\langle t-s\rangle^{-2}+N^{-1}\big).
$$
Integration over the time square proves the first assertion.

For the second bound we may again use the replaced fields. The error in $\mathcal B R_t$ is $O((1+t)e^{-\eta t})$ in $L^2$ by (2), (5) and the first-derivative error bound. In applying $\mathcal B$ to a product of three fields, each term becomes a product of four fields. In detail the differentiated factor of index $k$ supplies
$$
 Z_\sigma(1)\,
 Z_{k-\sigma}\!\left(e^{ikpt}\big(a'(p)+ikt\,a(p)\big)\right),
 \quad \sigma\in\{1,-1\},
$$
up to a fixed scalar. Terms without the explicit $t$ have bounded $L^2$ norm, so their integrals cost $O(S)$. In the others $k\ne0$. After extracting the factor $t$, distinguish the field with angular index $k-\sigma$ and frequency multiplier $k$. The two unaffected fields have multiplier equal to their angular index. The newly supplied $Z_\sigma(1)$ has multiplier zero.

In the eighth moment for two such quartic monomials at times $t,s$, consider the partner of the distinguished field at time $t$. If it is at time $s$, (8) bounds the integral in $t$ uniformly. If it is an unaffected field at the same time, a nonzero pairing requires angular index $\sigma-k$ and thus combined frequency multiplier $\sigma\ne0$. When both angular indices vanish, the product of means also decays as $\langle kt\rangle^{-2}$. Pairing with the newly supplied $Z_\sigma(1)$ is impossible by $k\ne0$. Thus every paired term integrates in absolute value over the time square to $O(S)$ before restoring the two scalar factors $t,s$. The unpaired error from the moment rule is $O(N^{-1})$ pointwise before these factors. Restoring them and the bounded weights $1-t/S,1-s/S$ gives $O(S^3+S^4/N)$ for the squared norm. There are finitely many monomials. This proves (7).

## 4. A signed correction with small Liouville error

Take $S=N^{1/4}$, and define the real signed Lebesgue density
$$
 w_*=w(1+\delta\Psi_S).
$$
It is integrable. Positivity or normalization will not be needed. Integration by parts in $t$ gives $\mathcal L\Psi_S=-R+\overline R^{\,S}$ because $\partial_t R_t=\mathcal L R_t$. Hence the product rule and (3) give the identity
$$
 \mathcal D w_*
 =w\left[\delta\overline R^{\,S}
           +\delta^2(\mathcal B\Psi_S+R\Psi_S)\right].
 \tag{9}
$$
The positive sign of $\delta\Psi_S$ in the density cancels the leading term. All differentiations concern finite sums at fixed $N,S$, with smooth test functions and finite time integrals. In particular no derivative is being taken through a probability limit.

By (4), (7) and $\|R\Psi_S\|_2\le CS$,
$$
 \begin{aligned}
 \int|\mathcal D w_*|
 &\le C\left[\delta(S^{-1/2}+N^{-1/2})
     +\delta^2(S^{3/2}+S^2 N^{-1/2}+S)\right]
 \le C N^{-5/8},\\
 \int |w_*-w|&\le C\delta S=o(1).
 \end{aligned}
 \tag{10}
$$
The integrals in (10) are with respect to Lebesgue volume. Let $\nu_*$ be the signed measure with density $w_*$. By volume preservation and the fundamental theorem of calculus, for every measurable set $E$ and $t\in\mathbb R$,
$$
 |\nu_*(\Phi_t^{-1}E)-\nu_*(E)|
 =\left|\int_E(w_*\circ\Phi_{-t}-w_*)\right|
 \le C|t|N^{-5/8}.
 \tag{11}
$$
In particular the error estimates are on the *flow of the full density*. We do not extrapolate a finite-time expansion of any particle trajectory.

## 5. From densities to the uniform event

Let $E$ be the event of a deviation in (1) at some time in $[0,1]$, for a fixed $\varepsilon>0$. We first show $P(E)\le C_\varepsilon e^{-c_\varepsilon N}$. For free motion the empirical measure at time $t\in[0,1]$ is the pushforward by $(\theta,p)\mapsto(\theta+tp,p)$, a uniformly Lipschitz map preserving $\mu_0$. Thus its bounded-Lipschitz distance from $\mu_0$ is at most a constant times the initial distance $d$. In particular the free first harmonic in empirical normalization has magnitude $O(d)$. Let $M(t)$ be the magnitude of the true first harmonic in empirical normalization, i.e. $|m(\Phi_t)|/\sqrt N$. Since each acceleration is bounded by $M(t)$, the sum of the position and momentum errors of each particle compared with its free motion is at most $2\int_0^t M(s)\,ds$ on this interval. Hence $M(t)\le Cd+2\int_0^t M(s)\,ds$, so by Gronwall the true distance is also $O(d)$ throughout the interval.

For any fixed positive threshold the initial probability of exceeding it is exponentially small. Restrict the Lipschitz unit ball to a fixed compact cylinder carrying all but a sufficiently small mass of $\mu_0$. Use a finite uniform net there with representatives from the ball, and apply Hoeffding to these finitely many bounded tests and to the indicator of the complement. The omitted integrals are bounded by the two tail masses. This proves the claimed estimate for $E$. By (4), Hölder and the fourth-moment estimate on $\Psi_S$,
$$
 \int_E |w_*|\le
  \|d\nu/dP\|_2\,\|1+\delta\Psi_S\|_4\,P(E)^{1/4}
 \le C_\varepsilon e^{-c'_\varepsilon N}.
$$

Now put $V_j=\bigcup_{l=0}^{j-1}\Phi_l^{-1}E$. As $V_{j+1}$ is the disjoint union of $\Phi_1^{-1}V_j$ and a subset of $E$, (11) gives
$$
 \nu_*(V_{j+1})\le\nu_*(V_j)+C N^{-5/8}+\int_E|w_*|.
$$
This is valid for a signed measure. Starting from the empty set and using $j=\lceil T_N\rceil+1$ iterations, we obtain an upper bound $o(1)$ on $\nu_*(V_j)$. Use (10) **once**, on the entire union, to deduce $\nu(V_j)=o(1)$. Finally $P(V_j)\le C\nu(V_j)^{1/2}$ by (4). The same statement for negative times follows by momentum reversal, which preserves the initial product law, the reference state and the distance. Their union proves (1).

## Sources and comparison

- [Proposal #5004](https://github.com/OpenRSI-Foundation/physics-commons/issues/5004) fixes the dynamics, product law, topology and time scales. It cites the long-time estimates of Caglioti and Rousset, also summarized in [Caglioti's conference abstract](https://www.math.unipd.it/~marson/IPERPD/Caglioti.pdf).
- [Qian and Yu, #5452](https://github.com/OpenRSI-Foundation/physics-commons/issues/5452) present an argument for every exponent below $1/3$ by an ordered expansion. Their [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/b80168b7ce10bb24987d5d16d20f6772795aa4f0/problems/PC-090622-result/proof.md) also uses the elementary Fourier transform and first-response kernel computed above. No prior time estimate is required for our argument.
- The cancellation in (6) is related to the one-dimensional kinetic blocking discussed by [Fouvry, Bar-Or and Chavanis](https://arxiv.org/abs/1907.07213) and [Fouvry, Chavanis and Pichon](https://arxiv.org/abs/2007.14685). We use no kinetic closure or collision model.
