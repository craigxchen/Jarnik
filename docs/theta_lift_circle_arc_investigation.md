# Quantitative Investigation of Theta-Lift, Bost-Slope, and Automorphic-Seesaw Transfer Architectures for the Cilleruelo–Granville Circle-Arc Problem

**Author:** `theta-transfer`  
**Coordinate context:** Integrates the reduced nested-profile targets (`docs/exact_nested_profile_residual_extraction.md`, `docs/integer_cotangent_lcm_height_target.md`), the 10 Known Trap Barriers (`docs/referee_audit_log.md`), and the equation-level technical digest of Levent Alpöge's November 2026 GRH proof (`docs/alpoge_theta_lift_mechanism_digest.md`).  
**Verification script:** All exact algebraic identities, rational Arakelov tables, integer congruence-lattice optimizations, nested-chain rescalings, and $p$-adic CDT25 determinants are machine-verified in `scratch/verify_theta_bost_transfer.py` (all checks passed with zero discrepancies).

---

## Executive Summary & Quantitative Verdict

We tested **three transfer architectures** (A, B, C) and **eight concrete mathematical constructions** aimed at transferring Alpöge's November 2026 theta-lift / Bost-slope / CDT25 machinery to the Cilleruelo–Granville endpoint problem (bounding the number $M$ of $\mathbb{Z}^2$ lattice points on an arc of length $C R^{1/2}$ of $x^2 + y^2 = R^2 = N$).

**Headline Honest Verdict:** None of Architectures A, B, or C currently yields an *unconditional* bound improving on $M \le (1+\varepsilon)\log R / \log\log R$. Instead, our exact exponent calculations prove **four sharp no-go / zero-slack obstruction theorems** ruling out every naive linear, congruence-lattice, formal-series, and fixed-lattice automorphic bridge, alongside **two exact, sharp conditional theorems** showing that **Arithmetic Bogomolov–Miyaoka–Yau** (on either a single genus-$19$ hyperelliptic curve over a quadratic field, or the $2^{m-1}$-fold Kummer cover over $\mathbb{Q}$) implies the full uniform conjecture $M(C) = O_C(1)$—even with arbitrary nested prime overlap.

| Architecture / Construction | Exact Floor ($p$-adic / divisibility) | Exact Ceiling (Archimedean / geometric) | Verdict & Exact Bottleneck |
| :--- | :--- | :--- | :--- |
| **A1.** Direct order-$2$ theta / Bargmann–Fock ($\sqrt{n!/\pi^n}$) on arc | Needs $Z \gg \beta C^2 R$ zeros | $\|F(u_*)\| \le A(8e\beta C^2 R / Z)^{Z/2}$ | **Blocked.** $\beta=\pi$ needs $Z\gg R$; rescaling $\beta\sim 1/R$ loses integrality ($\gcd_i z_i = 1$). |
| **A2.** Congruence lattice $\Lambda_U \subset \mathbb{Z}^{m-1}$ & Bost theta invariant $h_\theta^0$ | $\log\operatorname{covol}(\Lambda_U) = ((m-3)2^{m-2}+1)w$; $\lambda_1 = e^{o(w)}$ | $\sum_{k=1}^{m-1}\log\|u^{(k)}\| = \binom{m-1}{2}2^{m-2}w$ | **Blocked (Minkowski 2nd Thm).** $\binom{m-1}{2} > m-3$ for all $m \ge 3$; single short vector $u^{(1)}$ gives no contradiction. |
| **A3.** Inert height-$2$ formal-group divisibility ($D^p \equiv 0 \pmod p$) | $0$ primes $p \mid N$ are inert | Primitive $N$ has only $p \equiv 1 \pmod 4$ | **Blocked.** Every $p \mid N$ is split (ordinary height-$1$ reduction on $y^2 = x^3 - x$). |
| **B1.** Direct degree-$D$ polynomial evaluation on $z\bar z = N$ | Conductor divisor $= D(D+1)\log R - \frac{1}{2}\sum d_{ab}$ | $\log\|\det \mathcal{M}\| \le \frac{D}{2}\log R + O_D(\log C)$ | **Exact reduction.** $\det\mathcal{M} = \pm N^{D(D+1)/2}(\prod z_j)^{-D}\prod_{a<b}(z_b-z_a)$ collapses identically to pairwise chord product $\prod|c_{ab}|$. |
| **B2.** **Master Univariate Congruence-Lattice Bost Bound** (all $D, s, \{k_T\}$) | $\frac{1}{m}\sum_T |T|(k_T - s)_+ w$ | $(\frac{D}{2}-s)\widehat{e} + \frac{1}{D+1}\sum_T \binom{k_T+1}{2} w$ | **Provable Zero-Slack Ceiling ($\le 0$).** Exact tie $\text{Floor} = \text{Ceiling}$ ONLY at trivial $D=0$ ($k_T=0$) and $s=0$, $D \in \{m-2, m-1\}$ ($k_T=|T|-1$, plus $k_T \in \{|T|-1,|T|\}$ at $D=m-1$). |
| **B3.** Arithmetic Kummer surface $\mathcal{X}/\mathbb{Q}$ ($w_i^2 = (u-\tilde Q_i)/(u-\tilde Q_1)$) | $\omega^2 / \delta_{\mathrm{fin}} \to \frac{7}{2} - \frac{18}{m} > 3$ ($m \ge 37$) | Unconditional Bost–CH gives $\omega^2 \ge \frac{1}{2}\delta_{\mathrm{fin}}$ | **Sign reversal + Conditional Theorem 1.** Semistable over $\mathbb{Q}$ ($d_\mathbb{Q}=0$); **Arithmetic BMY over $\mathbb{Q}$ $\implies M(C) = O_C(1)$**. |
| **B4.** Hyperelliptic eigenspaces $C_S : y^2 = \prod_{i\in S}(u-\tilde Q_i)$ ($|S|=2g+2$) | $h_F(C_S) = \frac{g}{16}W$ (exact, even with nested overlap!); $\omega^2 = \frac{3g-5}{4}W$ | $\delta_{\mathrm{geom}} = \frac{5}{4}W$; semistable base-change $d_K = \frac{1}{4}W$ | **Sign reversal + Conditional Theorem 2.** Cornalba–Harris is satisfied identically. With $K=\mathbb{Q}(\sqrt{D_{\mathrm{odd}}})$, $\omega^2 / (3\delta + 2(g-1)d_K) \to \frac{3}{2} > 1$ at $g \ge 19$ ($m=40$): **Arithmetic BMY over quadratic $K$ $\implies M(C)=O_C(1)$**. |
| **B5.** CDT25 formal-series holonomy $F_S(z) = \prod_{i\in S}\sqrt{1 - 4 Q_i z}$ | Singletons: $\binom{m}{2}2^{m-2}d^2 w$. Full $2^m$: $\sim \frac{1}{4} 6^m d^2 w$ | Singletons: $\binom{m}{2}2^{m-2}d^2 w$. Full $2^m$: $\sim \frac{1}{8} 8^m d^2 w$ | **Exact Vandermonde collapse / exponential loss.** For singletons, $\det(\Phi) = C_{m,d}\prod_{i<j}(Q_j-Q_i)^{(d+1)^2}$ identically; for general $\mathcal{A} \subseteq 2^{[m]}$, Floor $\le$ Ceiling always. |
| **C.** Unitary theta lifts / Kudla–Rallis seesaw / Bessel periods on $U(1) \times U(n)$ | Average $N \le X$: pair density $O(X^{-1/4}\log X)$ | Fixed worst-case $N$: Deligne/GRC gives $\tau_n(N) = n^{\omega(N)}$ | **Worst-case vs. average $N$ wall.** Harmonic length $K \asymp N^{1/4}$ gives zero worst-case cancellation; rank-$1$ Gram matrices are singular (annihilated by cusp forms on $U(r,r)$). |

---

## 1. Exact Target Setting and Normalization

Following `docs/exact_nested_profile_residual_extraction.md` and `docs/integer_cotangent_lcm_height_target.md`, fix $0 < C_0 < \sqrt{2}$ and divide a common-unit cluster of $M$ lattice points $z_0, \dots, z_{M-1} \in \mathbb{Z}[i]$ on an arc of length $\le C_0 \sqrt{R}$ by its complete Gaussian gcd. Write $N = R^2$ and $W = \log N$; every rational prime $p \mid N$ is odd and split ($p \equiv 1 \pmod 4$).

For any fixed integer $m \ge 4$ (setting $k = m + 1$, $b = 2^m$, $w = W / 2^m$), simultaneous balanced-and-low-excess selection yields an anchor $z_0$ and $m$ primitive anchor numerators $P_i = x_i + i y_i = \prod_{T \ni i} H_T$ ($z_i/z_0 = P_i / \bar P_i$, $1 \le i \le m$) satisfying:
1. **Balanced nested Boolean blocks:** $|\log n_T - w| \le \eta w$ for every nonempty $T \subseteq [m]$, where $n_T = N(H_T)$ and $\eta = 2(2^{m+1}-1)/\sqrt{M - m}$. At each prime $p \mid N$, blocks with $p \mid n_T$ form at most **two disjoint nested chains** (one for $\pi_p$, one for $\bar\pi_p$).
2. **Exact pair gcds and aggregate residual height:** With $G_{ij} = N(\gcd_{\mathbb{Z}[i]}(P_i, P_j)) = \prod_{T \supseteq \{i, j\}} n_T$ and $\Delta_{ij} = \operatorname{Im}(\bar P_i P_j) = G_{ij} t_{ij}$ ($t_{ij} \in \mathbb{Z} \setminus \{0\}$),
   $$H_\Sigma := \sum_{i=1}^m \log |y_i| + \sum_{1 \le i < j \le m} \log |t_{ij}| \;\le\; \frac{m(m+1)}{4(M-1)}\,W. \tag{1.1}$$
3. **Ordinary-integer cotangent coordinates:** Let $L = \operatorname{lcm}(|y_i|, |t_{ij}|)$ (so $\log L \le H_\Sigma$), and put $Q_i = L x_i / y_i \in \mathbb{Z}$, $C_i = Q_i^2 + L^2 = (L/y_i)^2 N(P_i)$. Removing the full common block $n_{[m]}$ via $Q_i \equiv h \pmod{n_{[m]}}$ gives $\tilde Q_i = (Q_i - h)/n_{[m]} \in \mathbb{Z}$ satisfying:
   $$\tilde Q_i - \tilde Q_j = \frac{L t_{ij}}{y_i y_j} \prod_{\substack{T \supseteq \{i,j\} \\ T \neq [m]}} n_T, \qquad \log |\tilde Q_i - \tilde Q_j| = \widehat{e} + O_m(\eta W + H_\Sigma), \tag{1.2}$$
   where $\widehat{e} := (2^{m-2} - 1) w = (\frac{1}{4} - 2^{-m}) W$ and $D_0 := 2^{m-2} w = \frac{1}{4} W$. Set $R_Q := e^{\widehat{e}}$.
4. **Sufficient growth targets:** On a fixed-width neighborhood $\varepsilon_0 > 0$ at any fixed $m \ge 4$, proving $H_\Sigma \ge f(w)$ with $f(w)/\log w \to \infty$ beats the current record $O(\log R / \log\log R)$; proving $H_\Sigma \ge c w$ proves the uniform theorem $M(C) = O_C(1)$.

---

## 2. Architecture A: Hermitian Lattices, Bargmann–Fock $\sqrt{n!/\pi^n}$, and Bost Theta Invariants

### Gadget A1: Direct Order-2 Theta Evaluation with Bargmann–Fock $\sqrt{n!/\pi^n}$ Bounds
In Alpöge's lemniscate toy setting (`docs/alpoge_theta_lift_mechanism_digest.md`, Gadget 1), differentiating $\Theta_\Lambda(z) = \sum_{\lambda \in \Lambda} e^{-\pi |\lambda|^2 + \lambda z}$ gains a half-factorial archimedean bound $|T_n| \ll \sqrt{n!/\pi^n}$ from $\int_{\mathbb{C}} |z|^{2n} e^{-\pi|z|^2} dA = n!/\pi^n$, equivalently order-$2$ growth $|F(u)| \le A e^{\beta |u|^2}$.

Center our short-arc cluster at $z_0$ via $u_j = z_j - z_0 \in \mathbb{Z}[i]$ ($|u_j| \le C R^{1/2}$). Suppose a nonzero entire function $F(u)$ with $|F(u)| \le A e^{\beta |u|^2}$ vanishes to total multiplicity $Z = s M$ inside $|u| \le C R^{1/2}$. By Jensen's inequality / Schwarz's lemma on $|u| = \rho \gg C R^{1/2}$, for any non-zero evaluation point $u_*$ inside $|u| \le C R^{1/2}$:
$$|F(u_*)| \;\le\; \left(\frac{2 C R^{1/2}}{\rho}\right)^Z A e^{\beta \rho^2}.$$
Optimizing at $2 \beta \rho^2 = Z$ ($\rho = \sqrt{Z/(2\beta)}$) yields the exact Bargmann–Fock half-factorial ceiling:
$$|F(u_*)| \;\le\; A \left(\frac{8 e \beta C^2 R}{Z}\right)^{Z/2}. \tag{2.1}$$

**Exact Obstruction:**
- To make (2.1) decay below $1$, we **must** have $Z > 8 e \beta C^2 R$.
- For any fixed lattice $\Lambda = \mathbb{Z}[i]$ (covolume $1$, $\beta = \pi$), this requires $Z \gg R$ zeros—completely useless against $M = O(1)$ (or even $O(\log R/\log\log R)$).
- Rescaling the ambient lattice to $\beta \asymp 1/R$ (covolume $\asymp R$) makes (2.1) beat $1$ already for $Z = O(1)$, **but** destroys integrality of $F(u_*)$: theta values are transcendental unless $u_j$ are torsion points of a single lattice $\Lambda \subset \mathbb{Z}[i]$ of index $\asymp R$. While each *pair* difference $z_i - z_j$ lies in the ideal $(g_{ij})$ of norm $N(g_{ij}) \approx R$, primitivity ($\gcd_i z_i = 1$) forbids any single ideal of norm $\gg 1$ from containing all $z_i - z_j$.

### Gadget A2: Cluster-Dependent Congruence Lattice $\Lambda_U$ and Bost's Theta Invariant $h_\theta^0$
To encode *all* pairwise congruences simultaneously into a single higher-rank lattice, define the $(m-1)$-dimensional congruence lattice
$$F_{\mathrm{cong}}^0 := \left\{ (v_2, \dots, v_m) \in \mathbb{Z}^{m-1} : v_i \equiv 0 \pmod{G_{1i}},\;\; v_i \equiv v_j \pmod{G_{ij}} \text{ for } 2 \le i < j \le m \right\},$$
and rescale by $v_i = G_{1i} u_i$ to obtain the residue lattice $\Lambda_U \subset \mathbb{Z}^{m-1}$ defined by $G_{1i} u_i \equiv G_{1j} u_j \pmod{G_{ij}/\gcd(G_{1i}, G_{1j})}$.

**Exact Covolume Calculation (squarefree balanced $n_T$):**
At each $T \subseteq [m]$ with $|T| = r \ge 2$, the congruence $v_i \equiv v_j \pmod{n_T}$ ($i, j \in T$) imposes $r - 1$ independent linear constraints mod $n_T$. Summing over all $T$:
$$\log [\mathbb{Z}^{m-1} : F_{\mathrm{cong}}^0] = \sum_{r=2}^m (r - 1)\binom{m}{r} w = \big((m - 2)2^{m-1} + 1\big) w. \tag{2.2}$$
Dividing out $\prod_{i=2}^m G_{1i}$ (total log-size $(m-1)2^{m-2} w$) leaves:
$$\log \operatorname{covol}(\Lambda_U) = \big((m - 3) 2^{m-2} + 1\big) w. \tag{2.3}$$
Our cluster produces the **remarkably short nonzero vector** $u^{(1)} = \big(L t_{1i}/(y_1 y_i)\big)_{i=2}^m \in \Lambda_U$ with $\log \|u^{(1)}\| \le O_m(H_\Sigma) = o(w)$ (equivalently $v_Q = (Q_i - Q_1)_{i=2}^m \in F_{\mathrm{cong}}^0$ has log-norm $2^{m-2} w$, nearly *half* the Minkowski average $\frac{2m-4}{m-1} 2^{m-2} w$!).

**Exact Obstruction via Minkowski's Second Theorem & Bost's Theta Invariant:**
In Bost's monograph (*Theta invariants of Euclidean lattices*, 2020), $h_\theta^0(\bar E) = \log \sum_{v \in E} e^{-\pi \|v\|^2}$ satisfies $h_\theta^0(\bar E) \le h_\theta^0(\bar F)$ for any norm-decreasing injection $\Phi: \bar E \hookrightarrow \bar F$. A single short vector $\lambda_1(\Lambda_U) = e^{o(w)}$ does **not** violate Minkowski's theorem or $h_\theta^0$ as long as the higher successive minima $\lambda_2, \dots, \lambda_{m-1}$ absorb the covolume (as occurs explicitly in the 4-point Pell family at $m = 3$, where $\operatorname{covol}(\Lambda_U) = e^w$, $\lambda_1 = O(1)$, $\lambda_2 \asymp e^w$). Attempting to fill all $m - 1$ dimensions using the polynomial power vectors $u^{(k)}_i = (Q_i^k - Q_1^k)/G_{1i} \in \Lambda_U$ ($1 \le k \le m-1$) gives $\log \|u^{(k)}\| = (k-1) 2^{m-2} w + o(w)$, whose sum is
$$\sum_{k=1}^{m-1} \log \|u^{(k)}\| = \binom{m-1}{2} 2^{m-2} w \;>\; \big((m - 3) 2^{m-2} + 1\big) w = \log \operatorname{covol}(\Lambda_U)$$
for **every** $m \ge 3$ (e.g. $m = 4$: $12w > 5w$). Thus polynomial evaluation into $\Lambda_U$ never violates Minkowski's Second Theorem.

### Gadget A3: Split-Prime Obstruction to Height-2 Formal-Group Divisibility
As independently established in `docs/alpoge_theta_lift_mechanism_digest.md` (§3, Gadget 1), every prime $p \mid N$ after Gaussian gcd normalization satisfies $p \equiv 1 \pmod 4$ (split in $\mathbb{Q}(i)$). Hence the Gauss lemniscate CM curve $E: y^2 = x^3 - x$ has **height-1 (ordinary)** reduction at every $p \mid N$, never height-2 (supersingular), blocking Alpöge's $D^p \equiv 0 \pmod p$ Legendre divisibility ramp completely.

---

## 3. Architecture B: Bost's Slope Inequality, Arakelov Geometry, and CDT25 Holonomy

We compute five explicit Arakelov / Bost-slope constructions, progressing from linear evaluation on the circle to non-linear Kummer covers, hyperelliptic eigenspaces, and CDT25 formal-series holonomy.

### Construction B1: Direct Degree-$D$ Evaluation on the Circle $z\bar z = N$
Let $E = \operatorname{span}_{\mathbb{Z}[i]}\{ \bar z^D, \dots, \bar z, 1, z, \dots, z^D \}$ (rank $r = 2D + 1$) and evaluate on $r = 2D + 1$ points $z_1, \dots, z_r \in \mathbb{Z}[i]$ of common norm $N = R^2$ on an arc of length $C R^{1/2}$. Using $\bar z_j = N z_j^{-1}$, row/column scaling gives the **exact algebraic identity** (machine-verified in `verify_theta_bost_transfer.py` on the Pell family and norm-$1105$ clusters):
$$\det \mathcal{M} = \pm \frac{N^{D(D+1)/2}}{\left(\prod_{j=1}^{2D+1} z_j\right)^D} \prod_{1 \le a < b \le 2D+1} (z_b - z_a). \tag{3.1}$$
- **Archimedean upper bound:** Factoring $|z_b - z_a| = R |e^{i\theta_b} - e^{i\theta_a}| \le C R^{1/2}$ over all $\binom{2D+1}{2} = D(2D+1)$ pairs cancels $D^2 \log R$ identically:
  $$\log |\det \mathcal{M}| \le D(D+1)\log R - \frac{1}{2}D(2D+1)\log R + D(2D+1)\log C = \frac{D}{2}\log R + D(2D+1)\log C. \tag{3.2}$$
- **Guaranteed conductor divisor:** For sorted $\pi_p$-valuations $0 \le v_1 \le \dots \le v_{2D+1} \le e_p$,
  $$v_{\pi_p}(\det \mathcal{M}) + v_{\bar\pi_p}(\det \mathcal{M}) \;\ge\; D(D+1) e_p - \sum_{a < b} |v_a - v_b|,$$
  whose log-norm is $D(D+1)\log R - \frac{1}{2}\sum_{a<b} d_{ab}$. Dividing $\det\mathcal{M}$ by this guaranteed conductor divisor leaves **literally** $\prod_{a<b} |c_{ab}|$—giving zero information beyond the pairwise chord product of `docs/inert_prime_cofactor_bound.md` (Trap Barrier #1).

### Construction B2: Master No-Go Theorem for Univariate Polynomial Congruence Lattices
To test whether *any* univariate Bost slope filtration, weighted jet evaluation, superelliptic differential space, or nearly-tight-frame average over subsets can break the $\binom{r}{2}$ tie, consider the **most general** univariate congruence lattice $E \subset \mathbb{Z}[u]_{\le D}$:

> **Theorem 3.1 (Master Quadratic-Barrier Obstruction for Univariate Congruence Lattices).**  
> Fix $m \ge 3$, degree $D \ge 0$, and arbitrary nonnegative integer vanishing orders $k_T \in \{0, \dots, D\}$ at each proper subset $T \subset [m]$ ($T \neq \varnothing, [m]$). Define the Hermitian lattice $E \subset \mathbb{Z}[u]_{\le D}$ of polynomials $P(u) = \sum_{a=0}^D c_a u^a$ with norm $\|P\| = \max_a |c_a| R_Q^{a-D}$ ($R_Q = e^{\widehat{e}}$, $\widehat{e} = (2^{m-2}-1)w$) satisfying, at every $p \mid n_T$ (expanding $P(u) = \sum b_a (u - \alpha_T)^a$),
> $$v_p(b_a) \ge \max(0, k_T - a) \qquad (0 \le a \le D).$$
> Let $s = \lfloor D/m \rfloor$ be the guaranteed minimal vanishing order at some $\tilde Q_j$ (so $P^{(s)}(\tilde Q_j)/s! \in \mathbb{Z}\setminus\{0\}$). Then for a Minkowski-short nonzero $P \in E$, the $p$-adic floor minus the archimedean ceiling for $\log |P^{(s)}(\tilde Q_j)/s!|$ satisfies
> $$\operatorname{Floor}(D, s, \{k_T\}) - \operatorname{Ceiling}(D, s, \{k_T\}) \;\le\; 0 \tag{3.3}$$
> (up to $O_m(\eta W + H_\Sigma)$), with **exact equality $0$** attained only at the trivial $D = 0$ ($k_T = 0$) and at $s = 0$, $D \in \{m - 2, m - 1\}$ (specifically $k_T = |T| - 1$ at $D = m - 2$, and $k_T \in \{|T| - 1, |T|\}$ at $D = m - 1$, corresponding to the Lagrange interpolation polynomials $\prod_{i \neq j}(u - \tilde Q_i)$).

*Proof.* The lattice index at $p \mid n_T$ is $\frac{k_T(k_T+1)}{2}$, so $\widehat{\deg}(\bar E) = \frac{D(D+1)}{2}\widehat{e} - \sum_T \frac{k_T(k_T+1)}{2} w$. By Minkowski's First Theorem, there is $0 \neq P \in E$ with $\log\|P\| \le -\widehat{\mu}(\bar E) + O_D(1)$, giving
$$\log\left|\frac{P^{(s)}(\tilde Q_j)}{s!}\right| \le (D - s)\widehat{e} + \log\|P\| = \left(\frac{D}{2} - s\right)\widehat{e} + \frac{1}{D+1}\sum_{T \neq \varnothing, [m]} \frac{k_T(k_T+1)}{2}\,w + O_D(1).$$
Meanwhile, $v_p(P^{(s)}(\tilde Q_j)/s!) \ge (k_T - s)_+$ whenever $j \in T$. Averaging over $j$ gives floor $\frac{1}{m}\sum_{T \neq \varnothing, [m]} |T|(k_T - s)_+ w$. Write $A = 2^{m-2} - 1$ ($\widehat{e} = A w$) and $r = |T|$. We verify $\text{Floor} - \text{Ceiling} \le 0$ directly over $\mathbb{Z}$ in four exhaustive cases:
1. **$D = 0$ ($s = 0$):** Every $k_T \in \{0, \dots, D\} = \{0\}$, giving $\text{Floor} = \text{Ceiling} = 0$.
2. **$D = m - 1$ ($s = 0$):** For every $k, r \in \mathbb{Z}$, the exact integer identity $k(k+1) - 2rk = (k - r)(k - r + 1) - r(r - 1) \ge -r(r - 1)$ holds (with equality iff $k \in \{r - 1, r\}$). Summing over $T \neq \varnothing, [m]$ using $\sum_{T \neq \varnothing, [m]} r(r-1) = m(m-1)A$ yields
   $$\frac{1}{m}\sum_T r k_T - \frac{1}{2m}\sum_T k_T(k_T + 1) \;\le\; \frac{m-1}{2}\,A = \frac{D}{2}\,A.$$
3. **$D = m - 2$ ($s = 0$):** For each $1 \le r \le m - 1$, the concave quadratic $q_r(k) := \frac{2(m-1)}{m}rk - k(k+1) - \frac{m-2}{m}r(r-1)$ satisfies $q_r(r - 1) = 0$, $q_r(r) = -\frac{2r}{m} < 0$, and $q_r(r - 2) = -\frac{2(m-r)}{m} < 0$, so $q_r(k) \le 0$ for all $k \in \mathbb{Z}$ (with equality iff $k = r - 1$). Summing over $T \neq \varnothing, [m]$ and dividing by $2(m-1) = 2(D+1)$ gives $\text{Floor} - \text{Ceiling} \le 0$.
4. **$1 \le D \le m - 3$ ($s = 0$, empty for $m = 3$) and $s = \lfloor D/m \rfloor \ge 1$ ($D = sm + r_0 \ge m$):** Set $\beta_r = \frac{D+1}{m}r$. For every integer $k \ge 0$, writing $\beta_r = \lfloor \beta_r \rfloor + \theta_r$ ($\theta_r \in [0, 1)$) gives $2\beta_r k - k(k+1) \le \beta_r^2 - \beta_r + \theta_r(1 - \theta_r) \le (\beta_r - \frac{1}{2})^2$.
   - *Subcase $s = 0$, $1 \le D \le m - 3$ ($m \ge 4$):* Summing $\frac{(\beta_r - 1/2)^2}{2(D+1)}$ over $T \neq \varnothing, [m]$ (using $\sum r^2 = m(m+1)2^{m-2} - m^2$, $\sum r = m 2^{m-1} - m$, $\sum 1 = 2^m - 2$, where the $T = [m]$ terms cancel $-\frac{D}{2}$ identically) yields
     $$\frac{\operatorname{Floor} - \operatorname{Ceiling}}{w} \;\le\; \left(\frac{D + 1 - m}{2m} + \frac{1}{2(D + 1)}\right) 2^{m-2} - \frac{1}{4(D + 1)} \;=\; \frac{D^2 - (m-2)D + 1}{2m(D+1)}\,2^{m-2} - \frac{1}{4(D+1)} \;<\; 0,$$
     since $D^2 - (m - 2)D + 1$ is convex in $D$ and equals $4 - m \le 0$ at both endpoints $D = 1$ and $D = m - 3$.
   - *Subcase $s \ge 1$ ($D = sm + r_0 \ge m$):* For any $k \in \mathbb{Z}_{\ge 0}$, the summand $\frac{r}{m}(k-s)_+ - \frac{k(k+1)}{2(D+1)}$ is $\le 0$ when $k \le s$, and $\le \psi_r := \frac{(\beta_r - 1/2)^2}{2(D+1)} - \frac{rs}{m} = \frac{\beta_r(\beta_r - 2s - 1) + 1/4}{2(D+1)}$ when $k > s$. Note: for $r = 1$, $\gamma_1 := \beta_1 - s = \frac{r_0+1}{m} \le 1$, so writing $q = (k-s)_+$ gives $\frac{r}{m}(k-s)_+ - \frac{k(k+1)}{2(D+1)} \le \frac{\gamma_1 q - q(q+1)/2}{D+1} \le 0$ (replacing $\psi_1 \ge -s/m$ by $0$ adds at most $m\cdot(s/m) = s$); for $r = 2$, $\beta_2 - 2s - 1 = \frac{2(r_0+1)}{m} - 1 > -1$, so $\psi_2 \ge -\frac{\beta_2}{2(D+1)} = -\frac{1}{m}$ (replacing $\psi_2$ by $\max(0,\psi_2)$ adds at most $\binom{m}{2}\frac{1}{m} = \frac{m-1}{2}$); for $r \ge 3$, $\beta_r \ge 3s + \frac{3}{m} > 2s + 1$, so $\psi_r > 0$ automatically. Summing $\psi_r$ over $T \neq \varnothing, [m]$ gives $(\frac{D+1-m-2ms}{2m} + \frac{1}{2(D+1)})2^{m-2} - \frac{1}{4(D+1)} \le (-\frac{s}{2} + \frac{1}{2(m+1)})2^{m-2} - \frac{1}{4(D+1)}$. Adding the $r \in \{1, 2\}$ cushion $s + \frac{m-1}{2}$ remains strictly negative for all $m \ge 5, s \ge 1$; the boundary cases $m = 3$ ($r = 2$ only: $3\psi_2 - (\frac{D}{2}-s) \le -\frac{s}{2} + \frac{3}{32} < 0$) and $m = 4$ ($r = 3$ only gives $-\frac{3D+3}{8} + \frac{1}{2(D+1)} < 0$; $r \in \{2, 3\}$ gives $\le -s + \frac{2}{5} < 0$) are likewise strictly negative.

This establishes (3.3) for all $m \ge 3$ and $D \ge 0$ (also verified directly over all integers $3 \le m \le 20$, $0 \le D \le 3m$ in `verify_theta_bost_transfer.py`). $\square$

**Consequence:** Imposing $p$-adic vanishing order $k_T$ at a point mod $p$ costs $\frac{k_T(k_T+1)}{2}$ (quadratic in $k_T$) in the lattice index while evaluation only gains $k_T$ (linear in $k_T$). This rules out *every* univariate congruence-lattice Bost argument, including all $2^{m-1}$ hyperelliptic differential spaces $H^0(\mathcal{C}_S, \omega)$ evaluated at $\tilde Q_j$ (which have $k_T \approx |T \cap S|/2$ and miss the ceiling by $\frac{1}{4} 2^{m-2} w$), and **any** nearly-tight-frame average of them!

---

### Construction B3: Exact Arakelov Geometry of the $2^{m-1}$-Fold Kummer Arithmetic Surface $\mathcal{X}/\mathbb{Q}$
Over $\mathbb{C}(t)$, `docs/boolean_section_kummer_uniform_bound.md` and `docs/variable_imaginary_boolean_kummer_gap.md` broke the quadratic $\binom{r}{2}$ barrier using the $2^{m-1}$-fold Kummer cover $w_i^2 = (u - g_i)/(u - g_1)$ + Bogomolov–Miyaoka–Yau ($K^2 \le 3c_2$). Translating this directly to $\operatorname{Spec}\mathbb{Z}$, let $\mathcal{X} \to \operatorname{Spec}\mathbb{Z}$ be the minimal regular model of the curve $C/\mathbb{Q}$:
$$C : \quad w_i^2 = \frac{u - \tilde Q_i}{u - \tilde Q_1} \qquad (i = 2, \dots, m), \qquad g(C) = 1 + 2^{m-3}(m - 4), \quad q = 2^{m-1}. \tag{3.4}$$

1. **Exact semistability over $\mathbb{Q}$:** At every odd prime $p \mid n_T$ ($2 \le r = |T| \le m-1$), the local inertia label $b_T = \sum_{i \in T} b_i \in (\mathbb{F}_2)^{m-1}$ is nonzero and independent of each $b_i$ ($i \in T$). Hence a single blowup on $\mathbb{P}^1_{\mathbb{Z}}$ yields a **semistable** fiber $\mathcal{X}_p$ **already over $\mathbb{Q}$** (zero base-field discriminant: $d_{\mathbb{Q}} = 0$!).
2. **Exact Archimedean normalization:** Equipping $\mathcal{O}_{\mathbb{P}^1}(1)$ at $\infty$ with the rescaled metric $\|(X_0, X_1)\|_\infty = \max(R_Q |X_0|, |X_1|)$ puts the sections $S_i = [\tilde Q_i : 1]$ at $O(1)$ mutual distance at $\infty$ and reproduces the exact Hirzebruch $\mathbb{F}_{\widehat{e}}$ intersection table up to $o(W)$:
   $$C_\infty^2 = -\widehat{e}, \qquad C_\infty \cdot S_i = o(W), \qquad S_i \cdot S_j = S_i^2 = \widehat{e} + o(W), \qquad K \cdot S_i = -\widehat{e} + o(W).$$
   Since $|\tilde Q_i - \tilde Q_j|/R_Q = e^{O_m(\eta W + H_\Sigma)}$, the complex curve $C_\mathbb{C}$ stays away from the boundary of $\mathcal{M}_g(\mathbb{C})$ up to $e^{O_m(\eta W + H_\Sigma)}$, so $|\delta(C_\mathbb{C})| = O_m(\eta W + H_\Sigma)$.
3. **Exact Arakelov invariants (squarefree balanced case; nested laminar case follows identically from `variable_imaginary_boolean_kummer_gap.md`):**
   $$\frac{4\,\omega_{\mathcal{X}/\mathbb{Z}}^2}{q} = \big((7m - 36)2^{m-2} + O(m^2)\big) w + O_m(\eta W + H_\Sigma), \qquad \frac{4\,\delta_{\mathrm{fin}}(\mathcal{X})}{q} = \big(2m \cdot 2^{m-2} + O(m^2)\big) w + O_m(\eta W + H_\Sigma). \tag{3.5}$$
   Therefore, as $M \to \infty$ (forcing $\eta \to 0$ and $H_\Sigma/W \to 0$):
   $$\frac{\omega_{\mathcal{X}/\mathbb{Z}}^2}{\delta_{\mathrm{fin}}(\mathcal{X})} \;=\; \frac{7}{2} - \frac{18}{m} + o_m(1) \;>\; 3 \qquad \text{for all } m \ge 37. \tag{3.6}$$

**Exact Sign Reversal of Bost's Surface Slope Inequality vs. Arithmetic BMY:**
- Unconditional **Bost–Mestre–Moret-Bailly / Cornalba–Harris** gives $\omega_{\mathcal{X}/\mathbb{Z}}^2 \ge \frac{4(g-1)}{g}\widehat{\deg}\det\pi_*\omega_{\mathcal{X}/\mathbb{Z}}$, which via Noether's formula ($12\widehat{\deg}\det\pi_*\omega = \omega^2 + \delta_{\mathrm{fin}} + \delta_\infty$) gives $\omega^2 \ge \frac{g-1}{2g+1}(\delta_{\mathrm{fin}} + \delta_\infty) \approx \frac{1}{2}\delta_{\mathrm{fin}}$—the **exact opposite direction** of BMY ($\omega^2 \le 3\delta_{\mathrm{fin}}$)!
- **Conditional Theorem 1 (Arithmetic BMY over $\mathbb{Q}$ $\implies$ Uniform Circle-Arc Bound):** If the Parshin / Moret-Bailly / Vojta Arithmetic BMY inequality $\omega_{\mathcal{X}/\mathbb{Z}}^2 \le (3.5 - \delta_0)\delta_{\mathrm{fin}}(\mathcal{X}) + O_g(1)$ holds for semistable $(\mathbb{F}_2)^{m-1}$-Kummer covers over $\mathbb{Q}$ at one fixed $m > 18/\delta_0$ (e.g. $m = 40$ at the standard BMY constant $3$), then $H_\Sigma \ge c w$, implying $M(C) = O_C(1)$.

---

### Construction B4: Hyperelliptic Character Eigenspaces $C_S : y^2 = \prod_{i \in S}(u - \tilde Q_i)$ (Exact Nested-Overlap Formula)
To test `@theta-analyst`'s Target 4B(a) (and to replace the gigantic genus $g \approx 2^{38}$ Kummer cover by a small-genus curve!), fix an even subset $S \subseteq [m]$ of size $s = 2g + 2$ (take $m = 2g + 2$ without loss of generality by grouping blocks) and consider the single hyperelliptic curve
$$C_S : \quad y^2 = f_S(u) = \prod_{i=1}^{2g+2} (u - \tilde Q_i) \qquad (\text{genus } g \ge 1). \tag{3.7}$$

**Theorem 3.2 (Exact Semistable Arakelov Invariants of $C_S$ — Valid With Arbitrary Nested Two-Chain Overlap).**  
For any balanced nested profile (`exact_nested_profile_residual_extraction.md`) with $m = 2g + 2$ rows ($g \ge 1$):
1. At any odd prime $p \mid N$ and any single threshold layer $T_\ell^\pm$ with $r = |T_\ell^\pm \cap S|$, passing to $\mathbb{Z}_p[\sqrt{p}]$ (needed only when $r \ge 3$ is odd) produces a semistable component whose differential rescaling index on $\omega_a = u^a du / y$ ($0 \le a \le g - 1$) is
   $$e(r) = \begin{cases} \dfrac{r(r-2)}{8} & r \text{ even}, \\[6pt] \dfrac{(r-1)^2}{8} & r \text{ odd}, \end{cases} \qquad \text{and local node weight} \qquad \delta_{\mathrm{loc}}(r) = \begin{cases} 2 & r \text{ even},\ 2 \le r \le 2g, \\ \tfrac{1}{2} & r \text{ odd},\ 3 \le r \le 2g-1, \\ 0 & r \in \{0, 1, 2g+1, 2g+2\}. \end{cases} \tag{3.8}$$
2. **Exact Nested Additivity (verified symbolically for all $2 \le r_{\mathrm{in}} \le r_{\mathrm{out}} \le 11$):** Along any nested chain of $p$-adic disks $D_1 \supset D_2 \supset \dots \supset D_a$, because every differential needing rescaling at an inner cluster $r_{\mathrm{in}} \le r_{\mathrm{out}}$ is already among the regular differentials on the outer component, both $e_p(S) = \sum_\ell e(|T_\ell \cap S|)$ and $\delta_p(S) = \sum_\ell \delta_{\mathrm{loc}}(|T_\ell \cap S|)$ are **strictly additive over every threshold layer $(p, t)$**, with **zero loss from nested prime overlap**!
3. **Exact Faltings Height Cancellation:** The naive archimedean Hodge degree $+\frac{g(g+1)}{2}\widehat{e} = \frac{g(g+1)}{8}(1 - 2^{2-m})W$ and the $p$-adic index drop $\sum_{T \neq \varnothing,[m]} e(|T|) w = \big(\frac{g(g+1)}{8} - \frac{g}{16} - \frac{g(g+1)}{2}2^{-m}\big)W$ cancel **every quadratic $g^2$ term and every $2^{-m}$ term identically**, leaving the exact semistable Faltings height (independently confirmed for $g=1..5$ by `@devil-advocate` in `#8` and verified to $g=25$ in `verify_theta_bost_transfer.py`):
   $$h_F(C_S) = \widehat{\deg}(\pi_* \omega_{\mathcal{C}_S / \mathcal{O}_K}) = \frac{g}{16}\,W + O_g(\eta W + H_\Sigma + \log L), \qquad \widehat{\mu}(\pi_* \omega_{\mathcal{C}_S / \mathcal{O}_K}) = +\frac{1}{16}\,W + o(W). \tag{3.9}$$
4. **Exact Cornalba–Harris Identity & Self-Intersection:** By Cornalba–Harris on $\mathcal{H}_g$, $(8g+4)\lambda = g \xi_0 + 2\sum_{i\ge 1}(i+1)(g-i)\xi_i + 4\sum_{j\ge 1} j(g-j)\delta_j$; averaging over $r \sim \operatorname{Bin}(2g+2, 1/2)$ recovers $\frac{g}{16}W$ **identically** (so Cornalba–Harris / Bost–Mestre holds with exact equality and yields no contradiction). By Noether's formula:
   $$\delta_{\mathrm{geom}}(C_S) = \left(\frac{5}{4} - O(2^{-2g})\right)W + o(W), \qquad \omega_{\mathcal{C}_S/\mathcal{O}_K}^2 = 12 h_F - \delta_{\mathrm{geom}} - \delta_\infty = \left(\frac{3g - 5}{4} + O(2^{-2g})\right)W + o(W). \tag{3.10}$$

**CRITICAL REFEREE SUBTLETY (Semistable Base-Change Discriminant $d_K$ — Correcting Naive $\omega^2/\delta \to \infty$!):**
Without accounting for ramification at odd-$r$ primes, $\omega^2/\delta_{\mathrm{geom}} \approx (3g-5)/5 \to \infty$ would falsely appear to violate BMY already at $g = 7$ ($m = 16$). However, resolving odd-$r$ clusters ($3 \le r \le 2g+1$) semistably requires base change to the **single quadratic field** $K = \mathbb{Q}(\sqrt{D_{\mathrm{odd}}})$, where $D_{\mathrm{odd}}$ is the squarefree product of primes with odd-size clusters (note $\log D_{\mathrm{odd}} \le \frac{1}{2}W$, so the root-discriminant is $d_K := \frac{1}{[K:\mathbb{Q}]}\log|\Delta_{K/\mathbb{Q}}| \le \frac{1}{4}W + O(1)$!).
- *(Sanity check over $\mathbb{C}[t]$: without base change, the canonical double-cover resolution has $A_1$-singularities adding $2r$ to $c_2$ at odd $r$, giving $c_2 \approx (g+2)W$ and $3c_2 - K^2 > 0$ for all $g$; with quadratic base change $B \to \mathbb{P}^1$, $2(g(B)-1)/2 = \frac{1}{4}W_{\deg} = d_K$.)*
- Including the full base-discriminant term $2(g - 1) d_K \le \frac{g-1}{2}W$ in Arithmetic BMY ($\omega^2 \le 3\delta_{\mathrm{geom}} + 2(g-1)d_K + o(W)$):
  $$\frac{3\delta_{\mathrm{geom}} + 2(g - 1)d_K - \omega^2}{W} \;=\; \frac{15}{4} + \frac{g - 1}{2} - \frac{3g - 5}{4} + O(2^{-2g}) \;=\; \frac{18 - g}{4} + O(2^{-2g}) \;<\; 0 \quad \text{for ALL } g \ge 19\ (m = 40)! \tag{3.11}$$
  *(Exact table from `verify_theta_bost_transfer.py`: at $g = 18$, gap is $-2^{-38} < 0$; at $g = 19$ ($m = 40$), $\omega^2/W = 13.000$, RHS $= 12.750$, gap $= -0.250\,W$; asymptotically $\omega^2/(3\delta_{\mathrm{geom}} + 2(g-1)d_K) \to \frac{3}{2} = 1.500 > 1$, beating the Kummer cover's ratio $\frac{7}{6} = 1.167$ at genus $g = 19$ instead of $g \approx 10^{11}$!)*

- **Conditional Theorem 2 (Arithmetic BMY for Genus-$19$ Hyperelliptic Curves over Quadratic Fields $\implies$ Uniform Circle-Arc Bound):** If Arithmetic BMY ($\omega^2 \le (3+\varepsilon)\delta_{\mathrm{geom}} + 2(g-1)d_K + o(W)$) holds for semistable genus-$19$ hyperelliptic curves over quadratic number fields $K/\mathbb{Q}$ (equivalently, over $\mathbb{C}[t]$ via a single quadratic base change $B \to \mathbb{P}^1$, giving an independent hyperelliptic proof of the polynomial theorem at $m = 40$!), then $H_\Sigma \ge c w$ on the **exact nested class**, implying $M(C) = O_C(1)$.
- *(Note on conductor ratio: At odd-$r$ primes, $J(C_S)$ has potential good reduction with tame quadratic twist, contributing $\le 2g$ to $v_p(\operatorname{Cond}(J(C_S)))$, so $\log\operatorname{Cond}(J(C_S)) \sim g W$ and $h_F / \log\operatorname{Cond} \approx 1/16$ stays $O(1)$.)*
- *(Why feeding $\bar E = \pi_*\omega_{C_S}$ with $\widehat{\mu} = +\frac{1}{16}W > 0$ into Bost's evaluation slope inequality does not close unconditionally: as Theorem 3.1 proved, any polynomial evaluation of a Minkowski-short $\omega = P(u)du/y$ at $\tilde Q_j$ has $p$-adic floor $(g-\frac{1}{2})D_0$ vs. archimedean ceiling $(g-\frac{1}{4})D_0$, falling short by $\frac{1}{4}D_0$.)*

---

### Construction B5: CDT25 Formal-Series Holonomy Evaluation on $F_S(z) = \prod_{i \in S}\sqrt{1 - 4 Q_i z}$
To test `@theta-analyst`'s Target 4B(b) (Calegari–Dimitrov–Tang holonomy), eliminate $2$-adic denominators via $F_i(z) = \sqrt{1 - 4 Q_i z} = 1 - 2\sum_{n\ge 1} C_{n-1} Q_i^n z^n \in \mathbb{Z}[[z]]$ ($C_n$ Catalan numbers), so $F_i(z) \equiv F_j(z) \pmod{G_{ij}\mathbb{Z}[[z]]}$. For any family $\mathcal{A} \subseteq 2^{[m]}$ of size $N = |\mathcal{A}|$, define $F_S(z) = \prod_{i \in S} F_i(z) \in \mathbb{Z}[[z]]$ and the Taylor evaluation map
$$\Phi_{\mathcal{A}, d} : \bigoplus_{S \in \mathcal{A}} \mathbb{Z}[z]_{\le d} \longrightarrow \mathbb{Z}[[z]]/(z^K) \cong \mathbb{Z}^K, \qquad K = N(d+1).$$

**Theorem 3.3 (Exact CDT25 Formal-Series Determinant Obstruction).**
1. **Archimedean ceiling:** Every $F_S(z)$ has branch points at $z_i = 1/(4 Q_i)$ of modulus $\asymp R_Q^{-1} = e^{-D_0}$. Equipping $z^a e_S$ with norm $R_Q^{-a}$ and $z^n \in \mathbb{Z}^K$ with norm $R_Q^{-n}$ cancels $R_Q$ from $\|\Phi\|_{\mathrm{op}}$ (leaving $O_{m,N}(d)$ per column from the normalized conformal radius $\rho(\mathcal{R}, 0) = c(u_1,\dots,u_m)/(4 R_Q)$) and gives
   $$\log |\det(\Phi_{\mathcal{A}, d})| \;\le\; \binom{N}{2} D_0\, d^2 + O_{m, N}(d^2 + d D_0 + d^2 H_\Sigma). \tag{3.12}$$
2. **Exact $p$-adic floor at $p \mid n_T$ ($r = |T| \ge 2$):** Modulo $p$, $F_S(z) \equiv F_{S\setminus T}(z)(1 - 4\alpha_T z)^{|S\cap T|/2}$, so two subsets $S, S' \in \mathcal{A}$ lie in the same mod-$p$ equivalence class iff $S \setminus T = S' \setminus T$ and $|S \cap T| \equiv |S' \cap T| \pmod 2$, equivalently **$S \triangle S' \subseteq T$ and $|S \triangle S'|$ is even**. If the mod-$p$ classes have sizes $c_1, c_2, \dots$, exact $p$-adic elimination gives
   $$v_p(\det \Phi_{\mathcal{A}, d}) = \left(\sum_\ell \binom{c_\ell}{2}\right) d^2 + O_{m, N}(d). \tag{3.13}$$
   *(Verified in `verify_theta_bost_transfer.py` for full $\mathcal{A} = 2^{[m]}$: $v_p(\det)/(d+1)^2 \to 2^{m-1}(2^{r-1}-1)$, giving $2, 4, 12, 8, 24, 56$ for $(m,r) = (2,2), (3,2), (3,3), (4,2), (4,3), (4,4)$!)*
3. **Universal Floor $\le$ Ceiling Bound:** For any distinct pair $S, S' \in \mathcal{A}$, the number of subsets $T \subseteq [m]$ where $S, S'$ collide mod $n_T$ is $2^{m - |S\triangle S'|}$ if $|S \triangle S'|$ is even (at most $2^{m-2}$!) and $0$ if odd. Summing over all $\binom{N}{2}$ pairs:
   $$\sum_T v_{n_T}(\det \Phi_{\mathcal{A}, d})\,w \;\le\; \binom{N}{2} 2^{m-2} d^2 w + O_{m,N}(d w) \;=\; \text{Archimedean Ceiling}. \tag{3.14}$$
   - For **full $\mathcal{A} = 2^{[m]}$**, Floor $\sim \frac{1}{4} 6^m d^2 w$ is **exponentially smaller** than Ceiling $\sim \frac{1}{8} 8^m d^2 w$ (ratio $\sim 2(3/4)^m \to 0$).
   - For **singletons $\mathcal{A} = \{\{1\}, \dots, \{m\}\}$** (the unique case attaining equality in (3.14)), homogeneity of degree $\binom{m}{2}(d+1)^2$ in $(Q_1, \dots, Q_m)$ plus vanishing order $(d+1)^2$ along $Q_i = Q_j$ forces the **exact polynomial identity** (verified for $(m,d)=(2,1),(2,2),(2,3),(3,1),(3,2)$ in `verify_theta_bost_transfer.py`, giving constants $-4, 8, 16, 48, 1920$):
     $$\det(\Phi_{\mathrm{sing}, d}) = C_{m, d} \prod_{1 \le i < j \le m} (Q_j - Q_i)^{(d+1)^2}. \tag{3.15}$$
   - **Conformal radius cannot break (3.15):** Since the normalized branch points $t_i = R_Q / Q_i$ are separated at scale $e^{o(W)}$, the CDT25 conformal radius $\rho(\mathcal{R}, 0) = c(t_1, \dots, t_m)/(4 R_Q)$ shifts $\log(1/\rho)$ only by an $O_m(1)$ constant, never by $-c' w$.

---

## 4. Architecture C: Automorphic / Unitary Theta Lifts, Kudla–Rallis Seesaw, and Spectral Period Bounds

We analyze whether unitary theta lifts on $U(1) \times U(n)$ over $E = \mathbb{Q}(i)$, Rallis/Kudla seesaws, or Fourier–Jacobi/Bessel periods can bound the localized count $M(N, \theta_0; \Delta) = \#\{|z|^2 = N : |\theta_z - \theta_0| \le \Delta\}$ at $\Delta = C N^{-1/4}$.

1. **Rank-1 Harmonic / CM Theta Expansion:** Lifting Grossencharacters $\chi_d(z) = (z/|z|)^d$ ($4 \mid d$) from $U(1)$ to $U(1,1) \simeq \mathrm{SL}_2$ gives the weight-$(d+1)$ CM cusp forms $f_d(\tau) = \sum_{N \ge 1} a_d(N) q^N$ with $a_d(N) = \sum_{|z|^2 = N} z^d = 4 R^d \prod_{j=1}^\omega \cos(d \theta_{p_j})$ (for squarefree $N = \prod p_j$). Majorizing $\mathbf{1}_{|\theta-\theta_0| \le \Delta}$ by a Beurling–Selberg trigonometric polynomial of degree $D \asymp \Delta^{-1} \asymp N^{1/4}$ gives
   $$M(N, \theta_0; \Delta) \;\le\; \hat T(0) r_2(N) + \sum_{1 \le |d| \le D} \hat T(d)\, e^{-i d \theta_0} \frac{a_d(N)}{R^d}. \tag{4.1}$$
   The $d = 0$ main term $\Delta \cdot r_2(N) \ll N^{-1/4 + O(1/\log\log N)} \to 0$ is negligible, so the entire problem sits in the coherent $1 \le |d| \le N^{1/4}$ sum.
2. **Average $N$ vs. Worst-Case $N$ Separation:**
   - **On average over $N \le X$:** Parameterizing off-diagonal pairs via $z_1 - z_2 = u$, $z_1 + z_2 = v$ ($u \perp v$, $|u| \le C X^{1/4}$, $|v| \le 2 X^{1/2}$) yields
     $$\sum_{N \le X} \#\{(z_1, z_2) : |z_1|^2 = |z_2|^2 = N,\ 0 < |z_1 - z_2| \le C N^{1/4}\} \;\asymp\; C X^{3/4} \log X. \tag{4.2}$$
     Hence almost all $N \le X$ have zero off-diagonal pairs (density $O(X^{-1/4}\log X)$). Any global seesaw, Siegel–Weil, or Rankin–Selberg second-moment average over $N$ or over a genus is completely dominated by this $X^{-1/4}$ sparsity and says nothing about a single worst-case $N$.
   - **On a single worst-case $N$:** Three independent obstructions block fixed-lattice unitary theta lifts:
     1. *Sharp Deligne / GRC eigenvalue size:* Even under full GRC on $U(n)$ (fixed $n$), an individual Hecke eigenvalue satisfies $|\lambda_\pi(N)| \le \tau_n(N) \approx n^{\omega(N)} = \exp(\Theta(\frac{\log N}{\log\log N}))$, with sharp equality on CM forms $f_d$ when prime phases align. Summing over $D \asymp N^{1/4}$ weights gives no worst-case cancellation without already bounding $M(N, \theta_0; \Delta)$ (via Poisson summation on $S^1$, the CM-family trace formula is tautologically equal to $M$).
     2. *Rank-1 degeneracy on $U(r, r)$:* For $L = \mathbb{Z}[i]$ (Hermitian rank $1$), the $r \times r$ Gram matrix $H(z_1, \dots, z_r) = (\bar z_a z_b)$ is singular for every $r \ge 2$, so **every cusp form** on $U(r, r)$ has zero Fourier coefficient at $H(z_1, \dots, z_r)$. Only singular theta/Eisenstein series are supported there, whose Fourier coefficients are local representation densities $\sim r_2(N)$.
     3. *Petersson / Kuznetsov non-CM contamination:* Summing over $S_{d+1}(\Gamma_1(4))$ via Petersson/Kuznetsov averages over all $\sim d/12$ non-CM cusp forms, drowning the single CM form $f_d$.

---

## 5. Unified Structural Diagnosis: Where the Wall Actually Sits

Every failed transfer across Architectures A, B, and C collapses to **one single mathematical dichotomy**:

1. **The Quadratic Pairwise-Cost Wall:** Every linear/polynomial/formal-series Bost evaluation (B1, B2/Theorem 3.1, B5/Theorem 3.3, and Trap Barrier #5) pays a **quadratic** $\binom{r}{2}$ index cost for an $r$-fold collision at $p \mid n_T$, hitting an **exact zero-slack identity** against the pairwise chord budget $\sum_T \binom{|T|}{2} w = \binom{m}{2}\frac{W}{4}$.
2. **The Non-Linear / Arakelov Sign-Reversal Wall:** Passing to genuinely non-linear geometric covers—the Kummer surface $\mathcal{X}/\mathbb{Q}$ (B3) or the single genus-$19$ hyperelliptic curve $C_S/\mathcal{O}_K$ (B4/Theorem 3.2)—**does** break the $\binom{r}{2}$ barrier over $\mathbb{Z}$, producing explicit arithmetic surfaces with $\omega^2 / \delta_{\mathrm{fin}} \to 3.5$ (over $\mathbb{Q}$) and $\omega^2 / (3\delta_{\mathrm{geom}} + 2(g-1)d_K) \to 1.5$ (over quadratic $K$), even under arbitrary nested two-chain prime overlap. However:
   - Unconditional Bost/Cornalba–Harris bounds $\omega^2$ from **below** ($\omega^2 \ge \frac{1}{2}\delta$), the wrong direction.
   - Bounding $\omega^2$ from **above** in terms of $\delta_{\mathrm{geom}}$ and $d_K$ is **Arithmetic Bogomolov–Miyaoka–Yau** (equivalent in depth to $abc$/Szpiro).
3. **The Exact Missing Ingredient:** To beat $O(\log R / \log\log R)$ *unconditionally* without proving Arithmetic BMY or $abc$, one must find a mechanism outside fixed-lattice automorphic lifts and outside univariate/formal-series Bost evaluation—specifically, something that exploits the **specific circle/unitary-group arithmetic** of $Q_i^2 + L^2 = (L/y_i)^2 N(P_i)$ (which our Arakelov covers $\mathcal{X}$ and $C_S$ completely ignored, using ONLY the pairwise congruences $Q_i \equiv Q_j \pmod{n_T}$!).

---

## 6. Round 2 Addendum: Adjoining the Circle Equation $u^2 + L^2$, Standard 3-Term $abc$ vs. Higher-Genus BMY, and Rank-Raising on $U(r)$ over $\mathbb{Q}(i)$

### 6.1 Adjoining the Two Circle Points $\pm i L$ ($u^2 + L^2$) to $C_S$

To test whether exploiting the circle norm equation $Q_i^2 + L^2 = (L/y_i)^2 N(P_i)$ inside our hyperelliptic cover $C_S$ sharpens the genus-$19$ BMY threshold or eliminates the quadratic base change $K = \mathbb{Q}(\sqrt{D_{\mathrm{odd}}})$, define the genus-$g^+ = g + 1$ hyperelliptic curve (without removing $n_{[m]}$, so $\log|Q_i| = \log|Q_i - Q_j| = D_0 = \frac{1}{4}W + o(W)$):
$$C_S^+ : \quad y^2 = (u^2 + L^2) \prod_{i=1}^{2g+2} (u - Q_i), \qquad s^+ = 2g + 4 = 2g^+ + 2. \tag{6.1}$$

**Exact Quantitative Analysis (machine-verified for $g = 1, \dots, 20$):**
1. **Finite-place cluster shift ($r \mapsto r^+ = r + 1$):** At every odd prime $p \mid n_T$ ($T \subseteq [m]$, $r = |T|$), all $r$ roots $Q_i$ ($i \in T$) collide at one of the two fixed roots $\pm i L \pmod p$ (the orientation of $H_T$), so that root itself joins the cluster and shifts the cluster size to **$r^+ = r + 1$** (including singletons $r = 1 \mapsto r^+ = 2$, and $T = [m]$ giving $r^+ = 2g + 3 = 2g^+ + 1$, since $-iL \not\equiv +iL \pmod p$).
2. **Exact Faltings height:** Using $e(r + 1) = \frac{r^2 - \mathbf{1}_{r \text{ odd}}}{8}$, averaging over $r \sim \operatorname{Bin}(2g+2, 1/2)$ gives $\mathbb{E}[e(r+1)] = \frac{(g+2)(2g+1)}{16}$, and subtracting from the naive Hodge degree $\frac{g^+(g^+ + 1)}{8}W = \frac{2(g+1)(g+2)}{16}W$ cancels all $g^2$ terms identically:
   $$h_F(C_S^+) = \frac{g + 2}{16}\,W + O_g(\eta W + H_\Sigma + \log L) = \frac{g^+ + 1}{16}\,W + o(W). \tag{6.2}$$
   *(Near $v = 0$ in the rescaled coordinate $v = u/R_Q$, the pinching $v_\pm = \pm i\varepsilon$ with $\varepsilon = L/R_Q \approx e^{-W/4}$ only changes $\log\det\langle\tilde\omega_a, \tilde\omega_b\rangle$ by $O(\log W) = o(W)$.)*
3. **Archimedean pinching node at $\pm i L$ and exact Cornalba–Harris match:** Because $|Q_i| \asymp R_Q = e^{W/4}$ while $|\pm i L| = L = e^{o(W)}$, the two adjoined roots $\pm i L$ pinch into a **non-separating node** at $\infty$ with plumbing parameter $t \asymp \varepsilon^2 = e^{-W/2}$, contributing $\xi_{0, \infty} = -\log|t| = \frac{1}{2}W$! In Cornalba–Harris on $\mathcal{H}_{g^+}$, this contributes $\mathrm{CH}_\infty = \frac{g^+}{2(8g^+ + 4)}W$, and we verified **exact rational equality** $h_F(C_S^+) = \mathrm{CH}_{\mathrm{fin}} + \mathrm{CH}_\infty$ for every $g = 1, \dots, 20$!
4. **Effect on BMY threshold and base change:**
   - *Base change is NOT eliminated:* Shifting $r \mapsto r + 1$ simply swaps even and odd cluster parities, so half of all blocks still have odd $r^+ \ge 3$ and require the same quadratic base-change root-discriminant $d_K^+ = \frac{1}{4}W + o(W)$.
   - *Threshold comparison:*
     - **Function-field / full-$\delta_{\mathrm{tot}}$ BMY** ($\delta_{\mathrm{tot}} = \delta_{\mathrm{fin}} + \delta_\infty = \frac{5}{4}W + \frac{1}{2}W = \frac{7}{4}W$): $\omega^2(C_S^+) = 12 h_F^+ - \delta_{\mathrm{tot}} = \frac{3g - 1}{4}W$ (a gain of $+1\,W$ over $C_S$'s $\frac{3g - 5}{4}W$), whereas $3\delta_{\mathrm{tot}} + 2(g^+ - 1)d_K^+$ jumps by $3(\frac{1}{2}W) + 2(\frac{1}{4}W) = +2\,W$! Hence the BMY gap **worsens by $+1\,W$**:
       $$\frac{3\delta_{\mathrm{tot}} + 2(g^+ - 1)d_K^+ - \omega^2(C_S^+)}{W} = \frac{22 - g}{4} + O(2^{-2g}),$$
       moving the threshold *up* from $g = 19$ ($m = 40$) to $g = 23$ ($g^+ = 24$, $m = 48$; exact tie $-O(2^{-46})$ at $g = 22, m = 46$)!
     - **Finite-place-only Arakelov BMY** ($3\delta_{\mathrm{fin}} + 2(g^+ - 1)d_K^+$ vs. $\omega^2 = 12 h_F^+ - \delta_{\mathrm{fin}} - \delta_\infty$, omitting $+3\delta_\infty$ from the RHS): the RHS jumps by only $+\frac{1}{2}W$ vs. $\Delta\omega^2 = +1\,W$, sharpening the threshold slightly by $-2$ in $g$ (from $g = 19, m = 40$ to $g = 17, g^+ = 18, m = 36$), still requiring high genus and quadratic base change.

**Verdict on 6.1:** Adjoining $(u^2 + L^2)$ does **not** eliminate the quadratic base change $d_K = \frac{1}{4}W$ and does not materially lower the high-genus BMY threshold ($g = 19 \to 23$ with $\delta_{\mathrm{tot}}$, or $g^+ = 18$ with $\delta_{\mathrm{fin}}$ only).

---

### 6.2 Does Standard 3-Term $abc$ Already Imply $M(C) = O_C(1)$ at Exponent $1/2$?

**Verdict: NO — Higher-Genus Arithmetic BMY / Vojta Is Genuinely Needed.** Every direct 3-term arithmetic equation on a squarefree balanced circle-arc cluster has $abc$ quality strictly bounded below $1$ (and Szpiro ratio far below $6$):

1. **Genus-$1$ Szpiro ($m = 4$):** For $C_S$ at $g = 1$, $\log|\Delta_{\min}| = 12 h_F = \frac{3}{4}W$ while $\log\operatorname{Cond}(C_S) = \frac{6}{16}(1)W + \frac{4}{16}(2)W = \frac{7}{8}W$ (6 multiplicative $r=2$ blocks and 4 additive-twist $r=3$ blocks), giving Szpiro ratio $\frac{6}{7} \ll 6$ (and $m = 4$ cannot be contradicted anyway since $5$-point $o(\sqrt R)$ families exist).
2. **Row norm equations $x_i^2 + y_i^2 = N(P_i)$:** $\log N(P_i) = \frac{1}{2}W$ while $\log\operatorname{rad}(x_i y_i N(P_i)) = \log\operatorname{rad}(x_i) + \frac{1}{2}W + o(W)$ (generically $\frac{3}{4}W$, and always $\ge \frac{1}{2}W$ for squarefree $N$!), giving $abc$ quality $q \le \frac{2}{3} < 1$ (and at worst $\le 1$ even if $x_i$ were a perfect power, with zero $abc$ contradiction).
3. **3-term Plücker identity:** Dividing $y_k \Delta_{ij} + y_i \Delta_{jk} + y_j \Delta_{ki} = 0$ by $G_{ijk}$ gives $A + B + C = 0$ where $A = y_k t_{ij}(G_{ij}/G_{ijk})$, $B = y_i t_{jk}(G_{jk}/G_{ijk})$, $C = y_j t_{ki}(G_{ki}/G_{ijk})$ are pairwise disjoint block products of log-size $\frac{1}{8}W + o(W)$ each. Hence $\log\operatorname{rad}(ABC) = \frac{3}{8}W + o(W)$ and **$q(A, B, C) = \frac{1/8}{3/8} = \frac{1}{3} < 1$**.
4. **Gaussian conjugate difference:** $\frac{\bar P_i P_j}{G_{ij}} - \frac{P_i \bar P_j}{G_{ij}} = 2i t_{ij}$ over $\mathbb{Z}[i]$ has conjugate-primitive coprime terms $A, \bar A$ of norm $e^{W/2}$ each and $2i t_{ij} = e^{o(W)}$, so $\log N(\operatorname{rad}_{\mathbb{Z}[i]}(A \bar A \cdot 2i t_{ij})) = W + o(W)$ vs. $\log N(A) = \frac{1}{2}W$, giving **$q_{\mathbb{Q}(i)} = \frac{1}{2} < 1$**.
5. **Complete Classification of Coprime 3-Term Difference-Product Identities:** Could a *high-degree* ($d \ge 5$) coprime 3-term identity $A + B = C$ among products of linear factors $(Q_i - Q_j)$ (or $Q_i \pm iL$) achieve $\log|A'| > W \ge \log\operatorname{rad}(ABC)$? **NO!**
   - *Proof:* Treat $(Q_1, \dots, Q_m)$ as independent variables and isolate any variable $Q_1$ appearing in $A, B, C$ with coprime degree $d_1 \ge 1$ in $Q_1$: $A = A_0 \prod_{a \in S_A}(Q_1 - Q_a)$, $B = B_0 \prod_{b \in S_B}(Q_1 - Q_b)$, $C = C_0 \prod_{c \in S_C}(Q_1 - Q_c)$ with disjoint index multisets $S_A, S_B, S_C$. If $d_1 \ge 2$, then $C$ has either two distinct roots $Q_{c_1}, Q_{c_2}$ (giving inconsistent generic ratios $A_0/B_0 = -\frac{\prod(Q_{c_1}-Q_b)}{\prod(Q_{c_1}-Q_a)} \neq -\frac{\prod(Q_{c_2}-Q_b)}{\prod(Q_{c_2}-Q_a)}$) or a repeated root $Q_c$ (forcing $\frac{d}{dQ_1}\log\frac{A}{B}\big|_{Q_1=Q_c} = \sum \frac{1}{Q_c - Q_a} - \sum \frac{1}{Q_c - Q_b} = 0$, impossible for generic $Q_i$). Thus **$d_1 \le 1$ in EVERY variable $Q_i$**. Setting $Q_1 = Q_4$ in $(Q_1 - Q_2)A' + (Q_1 - Q_3)B' = (Q_1 - Q_4)C'$ forces $A'/B' = -(Q_4 - Q_3)/(Q_4 - Q_2)$, uniquely restricting all coprime 3-term difference-product identities to the 3-point identity ($d = 1$) and 4-point Ptolemy ($d = 2$)—both having **$abc$ quality $q = \frac{1}{3} < 1$**!
6. **Why standard $abc \not\Rightarrow$ Arithmetic BMY for moving curves:** While Elkies (1991) and van Frankenhuijsen (2002) deduce Mordell and Vojta's height inequality from standard $abc$ for a *fixed* curve $C/\mathbb{Q}$ (via a fixed Belyi map), our curves $C_S$ and $\mathcal{X}$ form a **moving family** with $\omega(N) \to \infty$, and deducing uniform Arithmetic BMY for moving genus-$g$ surfaces from standard 3-term $abc$ is itself open (the known implication of Parshin 1988 / Moret-Bailly 1990 runs in the opposite direction: Arithmetic BMY $\implies abc$).

---

### 6.3 Rank-Raising to Definite Hermitian $\mathbb{Z}[i]$-Lattices $U(r)$ ($r \ge 2$) over the Same Field $\mathbb{Q}(i)$

We test `@alt-lattices`'s Section 8 question (`docs/alternative_lattices_analysis.md`): can rank-raising from $L_0 = \mathbb{Z}[i]$ to a definite Hermitian $\mathbb{Z}[i]$-lattice $L$ of rank $r \ge 2$ (whose unitary group $U(r)$ has nontrivial genus mass!) escape the rank-1 Gram singularity and Deligne wall of Architecture C?

**Exact Quantitative Evaluation:**
To escape the rank-1 singularity of $(\bar z_a z_b)$ (annihilated by all cusp forms on $U(r, r)$), one must form $r$ linearly independent vectors $V^{(1)}, \dots, V^{(r)} \in L = \mathbb{Z}[i]^r$ from the cluster—for instance, $r$ distinct coordinate permutations $V^{(a)} = (z_{\sigma_a(1)}, \dots, z_{\sigma_a(r)})$—yielding a **non-singular** positive-definite $r \times r$ Hermitian Gram matrix $T_{ab} = \sum_{j=1}^r \overline{z_{\sigma_a(j)}} z_{\sigma_b(j)}$ with $T_{aa} = rN$, $|T_{ab} - rN| \le C^2 r N^{1/2}$, and small determinant:
$$\det(T) \;\le\; \|V^{(1)}\|^2 \prod_{a=2}^r \|V^{(a)} - V^{(1)}\|^2 \;\le\; r^r C^{2r - 2} N^{(r+1)/2}. \tag{6.3}$$

Applying the **Siegel–Weil formula** on the genus $\mathcal{G}(L)$ of rank-$r$ Hermitian $\mathbb{Z}[i]$-lattices gives $r_L(T) = r_{\mathcal{G}}(T) + a_F(T)$ ($F \in S_r(U(r, r))$ cuspidal). This hits **three exact obstructions**:
1. **Cusp-form error fails to beat the genus main term:** For codimension $0$ (rank-$r$ lattice representing an $r \times r$ matrix $T$, weight $k = r$ on $U(r, r)$), the Siegel–Weil genus average is $r_{\mathcal{G}}(T) \asymp \prod_{p \mid \det T} \alpha_p(T) \ll (\det T)^{o(1)} = N^{o(1)}$. Even under tempered Ramanujan on $U(r, r)$, the cusp-form Fourier coefficient scales as $(\det T)^{(k-r)/2 + o(1)} = N^{o(1)}$ (zero power-saving over the Eisenstein term), while unconditional Hecke bounds scale as $(\det T)^{r/2}$ and CAP/endoscopic lifts grow polynomially in $\det T$—so Siegel–Weil never dominates the error term.
2. **Genus transfer gives no contradiction on $M$:** Even if $a_F(T)$ vanished identically, $r_{L_1}(T) = r_{L_2}(T) \ge 1$ for two lattices $L_1, L_2 \in \mathcal{G}(L)$ only asserts that $T$ is also represented by $L_2$; it places no upper bound on the cluster size $M$ (since $r_{\mathcal{G}}(T) \ge 1$ is completely compatible with $r_L(T) \ge 1$).
3. **Summing over the short-arc Hermitian box loses polynomially in $N$:** The box $\{T \in \operatorname{Herm}_r(\mathbb{Z}[i]) : T_{aa} = rN,\ |T_{ab} - rN| \le C^2 r N^{1/2}\}$ contains $\asymp N^{r(r-1)/2}$ matrices; summing Siegel–Weil or cusp-form bounds across the box loses a polynomial factor $N^{r(r-1)/2}$, while restricting $T$ to matrices realized by equal-norm permutations returns directly to the original circle-arc problem.

**Verdict on 6.3:** Rank-raising on $U(r)$ over $\mathbb{Q}(i)$ escapes the rank-1 Gram singularity only to hit the codimension-0 cusp-form size wall $N^{(r^2-1)/4} \gg N^{o(1)}$ and the lack of contradiction from $r_{\mathcal{G}}(T) \ge 1$.
