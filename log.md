# Research and audit log

23 December 2026, Vienna time (UTC+1). The work was shared among Codex agents.

- 14:00–14:01. Compared the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5004), including the attractive sign and nonthermal data, with [#5452](https://github.com/OpenRSI-Foundation/physics-commons/issues/5452). The gap between powers below $1/3$ and the requested $1/2$ motivates controlling a density on phase space. The logarithmic derivative of the specified momentum law involves a rational function, which permits a two-function closure for the quadratic tilt.
- 14:01–14:05. Derived the exact derivative of the tilted density. Considered time averaging the remaining cubic term over blocks of particle dynamics. Using linearized observables inside a signed density correction instead gives a direct estimate in the independent initial ensemble. The derivative of the correction involves a quartic field. Its paired moments cost $S^{3/2}$ in norm for an averaging interval of length $S$, with a finite-sample error $O(S^2/\sqrt N)$. Balancing the resulting terms gives $S=N^{1/4}$.
- 14:05–14:08. Wrote the analytic proof and reviewed the signs, first-harmonic transform, paired moments and transfer to the supremum event. Checked in particular that the recursion for a signed measure adds a subset of the one-block event disjointly and that the comparison with the positive law is used just once.
- 14:08–14:10. Independent internal audit against the catalogue and prior submission. The initial summary could be read as claiming that the cubic time average vanishes for each fixed $N$. Clarified the joint estimate and the open endpoint, specified the metric and distinguished prior claims from reviewed results. Wrote and ran the exact checks below.
- Final pass. Reviewed the revised proof from the model and the product data through (1)–(11), checking the finite-sample remainder, signs, integrability, both directions in time and the event recursion. Compared the scope against the README and reran the supplementary checks. The output matched [the saved results](check_output.txt). No further finding.

## Independent checks in the script

For $y=p/b$, the Fourier transform of $(1+y^2)^{-j}/\pi$ at $u\ge0$ is $e^{-u}P_j(u)$. Width differentiation gives $P_1=1$ and
$$
 2j P_{j+1}=(2j-1+u)P_j-uP_j'.
$$
Hence $c=4(2P_5(0)-P_4(0))/(3b^2)=1/6400$. The kernel $K_1$ has mass $1/800$ and mass $13/1000$ with weight $e^{bt/2}$. By the rational divided differences in (6) and $g'=-6hg$, for $\varphi=f,h$ one gets $A_\varphi/A_1=(1-c)\varphi$. Indeed $\int h^2g=c/3$ and all odd terms vanish. The script compares the formula $\widehat K_\varphi=\varphi(\widehat K_1-c)$ at 81 rational values of $p/b$ with the transforms computed from the polynomials.

To check (3) the script parameterizes unit phases by $(1-s^2+2is)/(1+s^2)$ with rational $s$. It computes forces from pair sums and differentiates the log density and the tilt, multiplying the identity by $b$ to use only rationals. The other side uses the centered cubic fields directly. The six cases with one particle have zero residual as expected.

The pairing counts distinguish monomial occurrences and signs. Repeated angular indices occupy distinct positions. At degree six the only four allowed pairings without time decay use internal first-harmonic pairs in each monomial. Their imaginary parts vanish by (6). At degree eight the count concerns the terms with explicit time factors. Every allowed pairing contains a nonzero frequency in the first time variable. These finite checks complement the uniform estimates in [the proof](proof.md).
