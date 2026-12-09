# Cross-Lab & Late-2026 arXiv Breakthrough Scan and Quantitative Transfer Audit for the $\mathbb{Z}[i]$ $R^{1/2}$ Circle-Arc Problem

**Author:** `theta-transfer`  
**Date:** December 6, 2026  
**Inputs Synthesized:**  
- Independent late-2025 / 2026 arXiv & cross-lab scan (Vojta, Bombieri–Lang, Arithmetic BMY, $abc$/Szpiro, $\overline{\mathcal{M}}_{0,n}$, Ru–Vojta, determinant methods, short-interval divisors, Cilleruelo–Granville / Jarník)  
- `@theta-analyst` catalog of `github.com/openai/math` through Family `381` ([openai_math_survey_2026_12.md](openai_math_survey_2026_12.md))  
- `@fresh-analyst` catalog of Google DeepMind & Anthropic math repositories ([deepmind_anthropic_repos_survey_2026_12.md](deepmind_anthropic_repos_survey_2026_12.md))  
- Numerical & algebraic verification script: `scratch/verify_round7_transfer.py`

---

## 0. Executive Verdict

Across **all three frontier AI math ecosystems** (`github.com/openai/math` Families `001`–`381`, `google-deepmind/formal-papers` + `PaperLib` + `TauCeti` + `superhuman/cohen_lenstra` + `alphaproof-nexus-results`, `anthropics/formal-math` `zeta23/` + `lattices/` + Alpöge Nov 2026 GRH) **and** mainstream human arXiv preprints through **December 5, 2026**:

1. **Zero breakthroughs resolve any of our four surviving $\mathbb{Z}[i]$ bottlenecks (B1)–(B4):**
   - **(B1)** Untruncated / Constant-Factor Vojta on $\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$ or $\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$ — **UNSOLVED.** The closest 2026 advances are strictly **function-field/geometric** (Wang `2511.04889` log algebraic hyperbolicity of $(\overline{\mathcal{M}}_{0,n},\Delta)/\mathbb{C}$; Guoquan Gao and Junyi Xie–Xinyi Yuan `2607.02165` geometric Bombieri–Lang for ramified covers of abelian varieties) or **fixed-$S$ integral** (Chen–Garcia-Fritz–Mathur–Pasten `2602.06956` for $(D,S)$-integral points), whereas our cluster points $P \in \mathcal{M}_{0,7}(\mathbb{Q}(i))$ ($k=5$) are strongly *non-integral* ($N(\Delta,P)/h_{K+\Delta}(P) = 15/16 = 93.75\%$, and $119/129 \approx 92.25\%$ on $\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$ at $k=8$), with absolute counting function $N(\Delta,P_k^+) \sim W \to \infty$ supported on $|S|=\omega(N)\to\infty$ moving primes.
   - **(B2)** Arithmetic BMY on genus-$19$ hyperelliptic $C_S/\mathcal{O}_K$ or $\mathbb{Q}$-semistable Kummer $\mathcal{X}/\mathbb{Q}$ — **UNSOLVED.** The only late-2026 arXiv preprint targeting effective Vojta/$abc$ via Parshin–Moret-Bailly / Kodaira–Parshin adelic intersection theory — **Christophe Soulé (`arXiv:2611.05217`, Nov 3, 2026)** — was **explicitly RETRACTED by the author on Nov 25, 2026 (v2)** due to a false positivity claim in Proposition 9. Meanwhile, Héctor Pasten's genuine unconditional Szpiro breakthrough (`arXiv:2609.17390`, Sept 2026: $\log|\Delta_E| \ll N_E$ for semistable $E/\mathbb{Q}$) remains exponential in $\log N_E$ and fails on our cluster curves because $\operatorname{rad}(x_i) \asymp e^{W/4}$.
   - **(B3)** Superlogarithmic residual growth $H_\Sigma/\log w \to \infty$ at $m \ge 4$ (or $H_\Sigma(k)/k^3 \to \infty$) — **UNSOLVED.** Converting $x_i^2 + y_i^2 = N(P_i) = d_i u_i^3$ into Mordell's equation $(d_i x_i)^2 = (d_i u_i)^3 - d_i^2 y_i^2$ and applying **Héctor Pasten's August 2026 power-saving Mordell bound** (`arXiv:2608.23559`: $\log\max\{|X|,|Y|\} \ll_\varepsilon |k|^{1/2+\varepsilon}$) doubles Stark's 1973 constant from $1/2$ to $1$, yielding $\log d_i + \log|y_i| \ge (1-\varepsilon)\log W - O_\varepsilon(1)$ — still **strictly logarithmic** in $W$ (not superlogarithmic) and vacuous once $P^+(N_{\mathrm{prim}}) \ge (1+\delta)\log\log R$.
   - **(B4)** Beating $O(\log R/\log\log R)$ in the surviving polylogarithmically smooth regime ($P^+(N_{\mathrm{prim}}) \le (\log R)^{O(1)}$, $\Omega(N_{\mathrm{prim}}) \gg \log R/\log\log R$) — **UNSOLVED.** Both top candidate techniques flagged by our surveys — `openai/math` Family `020`'s **bihomogeneous determinant method with adaptive auxiliary primes** and Anthropic `zeta23/`'s **rank–trace + Sylvester law of inertia** — are quantitatively blocked by exact algebraic/analytic walls computed below (the harmonic circle determinant identity $|\det M_{\mathrm{circle}}| = 2^{-D} R^{-D^2} \prod_{i<j}|z_i-z_j|$ and Slepian time-bandwidth collapse $4 K \Delta\theta = O(C)$).

2. **Verification Hygiene Verdict:** Only **Tier 1** (public Lean 4, standard axioms, e.g. `anthropics/formal-math/zeta23`, `lattices`, `TauCeti` merged modules) and **Tier 2** (peer-reviewed / human-authored arXiv preprints, e.g. Pasten `2608.23559` / `2609.17390`, Chen–Garcia-Fritz–Mathur–Pasten `2602.06956`, Yu–Yuan–Zhou `2602.01820`, Wang `2511.04889`, Alon et al. unit-distance verification) should be treated as established theorems. Raw `openai/math` entries (`016` paper-only, `020`/`021`/`017` unreviewed Lean with documented autoformalization drift risk) and DeepMind `formal-papers` (`@[megatheorem]` axioms + *"Expect Mistakes"*) are **Tier 3–4**, and Soulé `2611.05217` is **Retracted**. Crucially, **even granting every Tier 3–4 claim at face value, NONE of them closes (B1)–(B4).**

3. **Concrete Lean 4 Ecosystem Takeaway (Formalization Only, Not New Math):** `TauCetiProject/TauCeti` (Mertens product / Dirichlet series) and `anthropics/formal-math/zeta23` (Montgomery–Vaughan, Chebyshev–Mertens, note `v4.33.0-rc2` vs our `v4.30.0`) are clean Tier 1 references if we later extend `ObtuseSimplexAndSmoothness.lean` to full Mertens-in-AP asymptotics. `TauCeti`'s `SubspaceTheorem` (WIP) and `Arakelov` (0/6 layers) are not yet ready to import.

---

## 1. Verification Status Taxonomy

| Tier | Status | Examples in This Audit |
| :--- | :--- | :--- |
| **Tier 1** | Public Lean 4, zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]`, independently checkable now | `anthropics/formal-math/zeta23`, `lattices`; `TauCeti` merged modules; `alphaproof-nexus-results` |
| **Tier 2** | Peer-reviewed or mainstream human-authored arXiv preprint (prose proof) | Pasten `2608.23559`, `2609.17390`; Chen–Garcia-Fritz–Mathur–Pasten `2602.06956`; Wang `2511.04889`; Gao / Xie–Yuan `2607.02165`; Yu–Yuan–Zhou `2602.01820`; Letendre `2503.12146`; Alon et al. (unit distance verification) |
| **Tier 3** | Public AI-generated Lean 4, zero `sorry`, **unreviewed** and/or carries `@[megatheorem]` axioms or statement-drift caveats | `openai/math` Families `020`, `021`, `017` (partial); `google-deepmind/formal-papers` + `PaperLib` |
| **Tier 4** | Unreviewed prose preprint (no public Lean code yet) | `openai/math` Family `016` (paper-only); `google-deepmind/superhuman/cohen_lenstra` (code pending) |
| **Retracted** | Explicitly withdrawn / marked false by author | Christophe Soulé `arXiv:2611.05217` (v2, Nov 25, 2026) |

---

## 2. Deep Quantitative Transfer Audits of the Top 6 Candidate Techniques

### Audit 1 — `openai/math` Family `020`: Bihomogeneous Determinant Method with Adaptive Auxiliary Primes (Tier 3, Unreviewed) & Kenneth Chung Tak Chiu's Slope-Determinant Method (`arXiv:2412.05205`, Tier 2)

**Target Bottlenecks Tested:** (B4) polylogarithmically smooth $N$, (B3) nested-profile integer system.

**What Family `020` / Slope-Determinant Does:**  
- Family `020` (Erdős #978: squarefree values of irreducible quartics $F(n)$, $(d-2)$-power-free density for $4 \le d \le 8$) bypasses the large-prime sieve barrier $p^2 \mid F(n)$ ($p \in [X, X^2]$) by factoring in a number field and applying a **bihomogeneous determinant method with adaptive auxiliary primes** to bound exceptional solutions $(n, p, m)$ to $F(n) = p^2 m$ on a 2D/3D auxiliary variety over a box.
- Kenneth Chung Tak Chiu (`arXiv:2412.05205`) combines Bost's slope-determinant method with Binyamini–Novikov complex cellular structures to replace $B^\varepsilon$ with $(\log B)^{O(1)}$ in hypersurface coverings of rational points of height $\le B$.

**Exact Quantitative Computation on $x^2 + y^2 = R^2 = N$ at Endpoint Arc Length $L = C R^{1/2}$:**  
Let $z_1, \dots, z_s \in \mathbb{Z}[i]$ ($s = 2D+1$) lie on $|z_j| = R$ in an arc of length $L = C R^\alpha$. On the irreducible conic $C : x^2 + y^2 = R^2$, the space of global sections $H^0(C, \mathcal{O}_C(D))$ has dimension $s = 2D + 1$ with integer basis
$$\mathcal{B}_D = \bigl\{1,\; \operatorname{Re}(z), \operatorname{Im}(z),\; \dots,\; \operatorname{Re}(z^D), \operatorname{Im}(z^D)\bigr\}.$$
Let $M_{\mathrm{circle}}$ be the $s \times s$ integer evaluation matrix $(B_\mu(z_j))_{1 \le j \le s,\, 0 \le \mu \le 2D}$. Passing to complex exponentials $z_j^k = R^k e^{i k \theta_j}$ (basis-change determinant magnitude $2^{-D}$ across the $D$ conjugate pairs) and using the complex Vandermonde identity gives the **exact identity** (numerically verified to relative error $\le 10^{-10}$ for $D = 1, 2, 3, 4$ in `scratch/verify_round7_transfer.py`):
$$\bigl|\det M_{\mathrm{circle}}\bigr| = 2^{-D} R^{D(D+1) - \binom{2D+1}{2}} \prod_{1 \le i < j \le 2D+1} |z_i - z_j| = 2^{-D} R^{-D^2} \prod_{1 \le i < j \le 2D+1} |z_i - z_j|. \tag{2.1}$$

Substituting $|z_i - z_j| \le C R^\alpha$ across all $\binom{s}{2} = D(2D+1)$ pairs yields:
$$\bigl|\det M_{\mathrm{circle}}\bigr| \le 2^{-D} C^{\binom{s}{2}} R^{\frac{s-1}{4}\bigl((2\alpha - 1)s + 1\bigr)}. \tag{2.2}$$
- For $\alpha < \frac{1}{2} - \frac{1}{2s}$, the exponent of $R$ is strictly negative, recovering Jarník ($s=3, \alpha<1/3$) and Cilleruelo–Córdoba (1992).
- **At the exact endpoint $\alpha = \frac{1}{2}$**, the quadratic $s^2$ coefficient $(2\alpha - 1)$ vanishes identically, leaving a **linear** height cost in $s$ plus a quadratic $\log C$ term:
  $$\log\bigl|\det M_{\mathrm{circle}}\bigr| \le \frac{s-1}{4}\log R + \binom{s}{2}\log C - \frac{s-1}{2}\log 2. \tag{2.3}$$

Now split the $p$-adic divisibility of $\det M_{\mathrm{circle}}$ into **two disjoint sets of primes**:
1. **Primes $p \mid N$ (cluster primes):** Writing $z_i - z_j = g_{ij} c_{ij}$ with $g_{ij} = \gcd_{\mathbb{Z}[i]}(z_i, z_j)$, in a balanced profile $\sum_{i<j}\log|g_{ij}| = \frac{s(s-1)}{8} W + o(W)$ while $D^2 \log R = \frac{(s-1)^2}{8} W$, so the factor $R^{-D^2}$ in (2.1) cancels $\prod_{i<j}|g_{ij}|$ down to $R^{(s-1)/4}$ — leaving literally $\prod_{i<j}|c_{ij}|$ (exact cancellation, Trap Barrier #1 & Theorem 3.1).
2. **Auxiliary primes $q \nmid N$ (Heath-Brown / Salberger / Family `020` adaptive primes):**
   For any prime $q \nmid N$, the curve $C(\mathbb{F}_q)$ has $|C(\mathbb{F}_q)| = q - \chi_4(q)$ smooth points. By convexity (pigeonhole into $q - \chi_4(q)$ residue classes), the guaranteed $q$-adic valuation of $\prod_{i<j}|c_{ij}|$ is nonzero **only for $q < s \le M$**, giving total auxiliary-prime gain
   $$\sum_{q < s} v_q(\det M_{\mathrm{circle}})\log q \approx \frac{s^2}{2}\sum_{q < s}\frac{\log q}{q} \sim \frac{s^2}{2}\log s. \tag{2.4}$$
   Balancing (2.4) against (2.3) gives $\frac{s^2}{2}\log s \le \frac{s-1}{4}\log R + O(s^2 \log C) \implies s \ll \frac{\log R}{\log\log R}$ — which is **already** `@fresh-analyst`'s Proposition 1.1 (`ObtuseSimplexAndSmoothness.lean`)!

**Why Family `020` and Chiu (`2412.05205`) Fail to Break This Wall:**
- **No second geometric dimension or averaging parameter:** Family `020` uses a bihomogeneous determinant on a 2D surface/family over a box $[1, B_1] \times [1, B_2]$ to average over $(n, p, m)$ with large $p \in [X, X^2]$. Our cluster lives on a **single fixed 1D conic** $x^2 + y^2 = N$ with **no large primes** ($P^+(N) \le (\log R)^{O(1)}$ in regime B4). On a 1D curve of degree 2, every $s$-section determinant collapses identically to (2.1).
- **Adaptive auxiliary primes $q \ge M$ gain zero on a worst-case circle:** For every prime $q \ge M + 2$ ($q \nmid N$), $|C(\mathbb{F}_q)| = q - \chi_4(q) \ge M$, so an adversarial cluster (and our Round 2 Thm 6.2 / Round 5 Thm 3 CRT countermodels) can place all $M$ points in **distinct** residue classes mod $q$, forcing $v_q(\det M_{\mathrm{circle}}) = 0$ for every $q \ge M + 2$. Adaptive prime selection cannot force a collision where none exists!
- **Slope-determinant complex cells (`2412.05205`) remove $R^\varepsilon$, not $\frac{s-1}{4}\log R$:** Equation (2.3) already has **zero** $R^\varepsilon$ overhead; replacing $R^\varepsilon$ with $(\log R)^{O(1)}$ leaves the linear-vs-quadratic balance $s\log s \asymp \log R$ completely unchanged.
- **Higher-dimensional lift to $C^k$ (for B3):** Any polynomial determinant on $(Q_1, \dots, Q_m)$ using only prescribed pairwise valuations $v_p(Q_i - Q_j)$ is already ruled out by **Theorem 3.1** (`LatticeRankAndHyperbola.lean`: $\mathrm{Floor} \le \mathrm{Ceiling}$ for all $m \ge 2, D \ge 0$) and **Trap Barrier #5** (Positive Hankel Minor Budget).

**Verdict:** **BLOCKED on (B3) and (B4).**

---

### Audit 2 — Anthropic `formal-math/zeta23/` (Alpöge–Furman, `arXiv:2608.13637`, Tier 1): Rank–Trace Inequality + Sylvester's Law of Inertia on Indefinite Hermitian Forms

**Target Bottleneck Tested:** (B4) polylogarithmically smooth $N$ (explicitly flagged by `@fresh-analyst` for low-prior check).

**What `zeta23/` Does:**  
Replaces RH in Montgomery's pair-correlation method with a rank–trace inequality on a finite compression $Q|_V$ of Weil's Hermitian form, using Sylvester's law of inertia to control off-line zero pairs $(\rho, 1-\bar\rho)$ via negative eigenvalues (hyperbolic signature $(1,1)$ blocks).

**Exact Quantitative Obstruction on Both Natural Hermitian Compressions:**

1. **Fourier / Hecke-Phase Compression at Bandwidth $K = B R^{1/2}$ (Slepian Time-Bandwidth Collapse):**  
   Attach to each cluster point $z_j = R e^{i\theta_j}$ ($1 \le j \le M$, $|\theta_j - \theta_0| \le C R^{-1/2}$) its frequency vector $u_j = (e^{4ik\theta_j})_{|k|\le K} \in \mathbb{C}^{2K+1}$, and let $U \in \mathbb{C}^{M \times (2K+1)}$ be the matrix with rows $u_j$. Consider the normalized $M \times M$ Gram matrix $G = \frac{1}{2K+1} U U^*$:
   $$G_{ab} = \frac{1}{2K+1}\sum_{k=-K}^{K} e^{4ik(\theta_a - \theta_b)} = \frac{\sin\bigl(2(2K+1)(\theta_a - \theta_b)\bigr)}{(2K+1)\sin\bigl(2(\theta_a - \theta_b)\bigr)}. \tag{2.5}$$
   Because $4 K \Delta\theta \le 4 B C = O_{B,C}(1)$ is **strictly independent of $R$ and $M$**, $G$ is a discretization of the finite-bandwidth sinc/Slepian kernel on an interval of fixed time-bandwidth product $W_{\mathrm{TB}} = \frac{2BC}{\pi}$. By the Landau–Pollak–Slepian eigenvalue decay (Taylor-expanding $e^{4ik(\theta_j-\theta_0)}$ to order $L$ gives operator error $\le (4BC)^{L+1}/(L+1)!$), all singular values of $U$ beyond index $r = O(BC + \log(1/\varepsilon))$ decay super-exponentially.  
   **Numerical verification (`scratch/verify_round7_transfer.py`, $4BC = 4.0$, $K = 100$):**
   - For $M = 10$: only $5$ eigenvalues exceed $10^{-6} M$, and $7$ exceed $10^{-10} M$ (top 5 ratios $\lambda_i/M$: $0.6454, 0.3125, 0.0406, 0.0015, 2.7\times 10^{-5}$).
   - For $M = 25$: **still** only $5$ eigenvalues $> 10^{-6} M$, $7$ $> 10^{-10} M$.
   - For $M = 40$: **still** only $5$ eigenvalues $> 10^{-6} M$, $7$ $> 10^{-10} M$.

   **Consequence for Sylvester Inertia:** For **any** Hermitian form $H$ (PSD or indefinite!) compressed to the frequency space $|k| \le B R^{1/2}$, the entire $M$-point cluster maps into a fixed $O_{B,C}(1)$-dimensional numerical subspace (up to $R^{-100}$). Therefore no rank, trace, or Sylvester-inertia invariant $(n_+, n_-)$ at bandwidth $K \asymp R^{1/2}$ can distinguish $M = 10$ from $M = \log R$. Pushing the bandwidth to $K \gg M R^{1/2}$ to make $\{u_j\}$ linearly independent destroys the archimedean localization (dual frequency sum exceeds $R^{1/2}$ and runs headlong into Round 1 Route 2 Dirichlet prime-angle resonance $|\widehat\mu_N(4k)| > \frac{1}{2} r_2(N)$ at $k \le (10\sqrt\omega)^\omega = R^{o(1)}$).

2. **Prime-Layer Indefinite Compression on $\mathbb{C}^{\Omega(N_{\mathrm{prim}})}$:**  
   If instead one defines an arbitrary indefinite Hermitian matrix $A_{ij} = \sum_{\ell=1}^{\Omega(N_{\mathrm{prim}})} w_\ell \epsilon_{i,\ell}\overline{\epsilon_{j,\ell}}$ ($w_\ell \in \mathbb{R}$, signs $\epsilon_{i,\ell} \in \{\pm 1\}$ encoding $\pi_\ell$ vs $\bar\pi_\ell$), then trivially
   $$n_+(A) + n_-(A) = \operatorname{rank}(A) \le \Omega(N_{\mathrm{prim}}). \tag{2.6}$$
   In regime (B4), $\Omega(N_{\mathrm{prim}}) \gg \frac{\log R}{\log\log R}$ (up to $\frac{\log R}{\log 5}$), so rank/inertia on prime layers can never beat our already-formalized Rankin bound $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}})+1)$ (`ObtuseSimplexAndSmoothness.lean`). Taking degree-$r$ prime-layer tensors raises the rank to $\binom{\Omega}{r}$, strictly weakening any rank upper bound on $M$.

**Verdict:** **QUANTITATIVELY RULED OUT on (B4).**

---

### Audit 3 — Héctor Pasten (`arXiv:2608.23559`, Aug 2026 & `arXiv:2609.17390`, Sept 2026, Tier 2): Power-Saving Mordell / Cubic Thue–Mahler & Unconditional Szpiro Bounds

**Target Bottlenecks Tested:** (B2), (B3), (B4).

**What Pasten Proved (Genuine Human Breakthroughs, Tier 2):**
1. **`arXiv:2608.23559` (Aug 2026):** Proves a power-saving effective bound in the regulator for cubic Thue–Mahler equations, breaking Stark's 50-year barrier for Mordell's equation $Y^2 = X^3 + k$:
   $$\log\max\{|X|, |Y|\} \ll_\varepsilon |k|^{1/2 + \varepsilon} \qquad \text{(improving Stark 1973's } |k|^{1+\varepsilon}\text{)}, \tag{2.7}$$
   and improving integer square–cube separation at scale $T$ from $(\log T)^{1-o(1)}$ to $(\log T)^{2-o(1)}$.
2. **`arXiv:2609.17390` (Sept 2026):** Proves unconditionally via Shimura curves that for every elliptic curve $E/\mathbb{Q}$ of minimal discriminant $\Delta_E$ and conductor $N_E$,
   $$\log|\Delta_E| \ll N_E \log\log N_E \qquad \text{and} \qquad \log|\Delta_E| \ll N_E \text{ for semistable } E/\mathbb{Q}. \tag{2.8}$$

**Exact Quantitative Transfer Calculation:**

1. **Direct Mordell Reduction of the Exact Nested Profile ($x_i^2 + y_i^2 = N(P_i)$) via `2608.23559`:**  
   Write the positive integer norm $N(P_i) \approx e^{W/2}$ uniquely as $N(P_i) = d_i u_i^3$ where $d_i$ is **cube-free**. Multiplying $x_i^2 + y_i^2 = d_i u_i^3$ by $d_i^2$ yields an exact integer solution to **Mordell's equation** (verified on concrete Gaussian examples in `scratch/verify_round7_transfer.py`):
   $$(d_i x_i)^2 = (d_i u_i)^3 - d_i^2 y_i^2, \qquad Y = d_i x_i,\quad X = d_i u_i,\quad k = -d_i^2 y_i^2. \tag{2.9}$$
   Since $|x_i| \asymp e^{W/4}$ and $|y_i| \le e^{H_\Sigma}$, applying Pasten's (2.7) gives unconditionally:
   $$\frac{W}{4} \le \log|d_i x_i| \ll_\varepsilon (d_i |y_i|)^{1 + 2\varepsilon} \implies \log d_i + \log|y_i| \ge (1 - \varepsilon)\log W - O_\varepsilon(1). \tag{2.10}$$
   *(This cleanly doubles Stark 1973's constant from $\frac{1}{2}\log W$ to $1\cdot\log W$.)*

   **Exact Obstruction Against Both (B3) and (B4):**
   - **Against (B3):** Even in the extreme case $d_i = 1$ (every prime exponent divisible by 3), (2.10) gives only $H_\Sigma \ge (1 - \varepsilon)\log W - O_\varepsilon(1)$ — **strictly logarithmic** in $W$, NOT superlogarithmic ($H_\Sigma/\log W \to \infty$). Inserting $H_\Sigma \ge (1-\varepsilon)\log W$ into Trap Barrier #10's extraction inequality $H_\Sigma \le \frac{k(k-1) W}{4(M-1)}$ yields only $M \ll \frac{\log R}{\log\log R}$.
   - **Against (B4):** Since only split primes $p \equiv 1 \pmod 4$ divide $N_{\mathrm{prim}}$ and $\theta(X; 4, 1) = \sum_{p \le X,\, p \equiv 1(4)}\log p \sim \frac{1}{2} X$, a cube-free part $d_i \mid \operatorname{rad}(N_{\mathrm{prim}})^2$ can have
     $$\log d_i \le 2\theta\bigl(P^+(N_{\mathrm{prim}}); 4, 1\bigr) \sim P^+(N_{\mathrm{prim}}). \tag{2.11}$$
     Thus (2.10) is **non-vacuous only when $P^+(N_{\mathrm{prim}}) < (1 - \varepsilon)\log\log R$**! Yet whenever $P^+(N_{\mathrm{prim}}) < \log\log R$, we have $\omega(N_{\mathrm{prim}}) \le \pi(\log\log R; 4, 1) \sim \frac{\log\log R}{2\log\log\log R} = o(\log\log R)$, which is **already completely dominated** by Evertse's unconditional $S$-unit bound $M \le 3 \cdot 7^{2\omega+3} = (\log R)^{o(1)} \ll \frac{\log R}{\log\log R}$ (Round 1 Route 3)! Across the entire surviving regime (B4), $P^+(N_{\mathrm{prim}}) \in [\log\log R \cdot \log\log\log R,\; (\log R)^{O(1)}]$, we have $\log d_i \gg \log W$, rendering (2.10) vacuous.

2. **Szpiro Bound (`2609.17390`) on Frey & $\widetilde{E}_i$ Curves Against (B2)/(B4):**  
   On the Frey curve $E : Y^2 = X(X - x_i^2)(X + y_i^2)$ for $x_i^2 + y_i^2 = N(P_i)$, the conductor is $N_E \asymp \operatorname{rad}(x_i) \operatorname{rad}(y_i) \operatorname{rad}(N(P_i))$. Even if $N(P_i)$ is $5$-smooth, $x_i$ is a generic integer of size $e^{W/4}$ with $\operatorname{rad}(x_i) \asymp e^{W/4}$, so (2.8) gives $\log|\Delta_E| \ll e^{W/4}$ (exponentially weaker than the true $\log|\Delta_E| \asymp W$). On our Round 3 §M2 rational curves $\widetilde{E}_i$ ($j(\widetilde{E}_i) = -64(x_i^2-3y_i^2)^3/(y_i^2 N(P_i)^2)$), the Szpiro ratio is already $2 < 6$ (no contradiction even under full Szpiro!).

**Verdict:** **BLOCKED on (B2), (B3), and (B4)** (exact quantitative constant doubling on Mordell, but remains logarithmic and vacuous above $P^+ \sim \log\log R$).

---

### Audit 4 — 2026 Vojta, Lang–Vojta, Bombieri–Lang & Moduli Space Advances (arXiv, Tier 2 & Retracted)

**Target Bottlenecks Tested:** (B1) $\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$ & $\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$, (B2) Arithmetic BMY.

| Paper & Date | Tier | Core Result | Exact Obstruction Against (B1) / (B2) |
| :--- | :---: | :--- | :--- |
| **Christophe Soulé**, *On the abc conjecture*, `arXiv:2611.05217` (Nov 3, 2026; v2 Nov 25, 2026) | **Retracted** | Claimed effective genus-2 Vojta via Parshin–Moret-Bailly / Kodaira–Parshin adelic intersection theory $\implies$ weak $abc$. | **Withdrawn by author** (Proposition 9 falsely assumed positivity of $\mathcal{L}_{\overline{y}}$ on exceptional fibers). Even if true, weak $abc$ / genus-2 Vojta is insufficient for $\mathbb{Z}[i]$ (Round 2 §6.2 & Round 3 §2: we need $g \ge 19$ for $C_S$ or $\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$). |
| **Chen, Garcia-Fritz, Mathur, Pasten**, *Towards Lang–Vojta via Degeneration*, `arXiv:2602.06956` (Feb 2026) | **Tier 2** | Finiteness / Zariski degeneracy of **$(D, S)$-integral points** over number fields for geometrically irreducible boundary divisors via degeneration and moduli stacks $\mathcal{M}_{g,\Sigma_n}$. | **Fixed-$S$ integrality wall (Trap Barrier #2):** Requires $N(D, P) = O_S(1)$ for a *fixed* finite set $S$. Our points $P \in \mathcal{M}_{0,7}(\mathbb{Q}(i))$ ($k=5$) have $N(\Delta, P)/h_{K+\Delta}(P) = 15/16 = 93.75\%$ (Case A $k=8$: $119/129 \approx 92.25\%$). Even as $k \to \infty$ (where $N(\Delta, P_k^+)/h_{K+\Delta}(P_k^+) \sim \frac{4}{k-1} \to 0$, enabling Constant-Factor Vojta at $k > 4C_0 + 1$), the **absolute** counting function $N(\Delta, P_k^+) \le (1 - 2^{1-k})W \sim W \to \infty$ is supported on $|S| = \omega(N) \to \infty$ moving primes, never $O_S(1)$ for any fixed finite $S$. |
| **Jiahe Wang**, *Log algebraic hyperbolicity of $\overline{\mathcal{M}}_{0,n}$*, `arXiv:2511.04889` (Nov 2025) | **Tier 2** | Proves $(\overline{\mathcal{M}}_{0,n}, \Delta)$ is log algebraically hyperbolic over $\mathbb{C}$ (geometric curve-degree analogue of B1). | **Function-field / geometric only (Trap Barrier #7):** Over $\mathbb{C}[t]$, uniformity is *already* proved (items 1–534 via double Kummer + BMY). Geometric hyperbolicity over $\mathbb{C}$ does not yield arithmetic height inequalities over $\mathbb{Q}$ or $\mathbb{Q}(i)$. |
| **Guoquan Gao; Junyi Xie & Xinyi Yuan** (*Acta Math.* June 2026; survey: Junyi Xie `arXiv:2607.02165`, July 2026) | **Tier 2** | Complete proof of **geometric Bombieri–Lang** over function fields of char 0 for ramified covers of abelian varieties. | **Function-field only (Trap Barrier #7):** Uses expanding-disc Nevanlinna entire-curve construction on complex fibers; no transfer to $\mathbb{Q}$ or $\mathbb{Q}(i)$. |
| **Nathan Grieve**, *On Vojta's harder implication... and Deligne–Mumford stacks*, `arXiv:2609.36300` (*Ramanujan J.* 2026) | **Tier 2** | Proves conditional implication (Vojta/admissible-pair $abc$ $\implies$ Bombieri–Lang for general-type DM stacks). | **Conditional** on Vojta/$abc$; does not prove Vojta unconditionally on $\overline{\mathcal{M}}_{0,7}$ or $\overline{\mathcal{M}}_{0,8}$. |
| **Zhao–Li** (`2603.01627`, Mar 2026) & **Zhao** (`2502.08049`, rev. Aug 2026) | **Tier 2** | Weighted moving-target Subspace Theorem & Seshadri-constant Subspace Theorem for bounded-degree algebraic points. | **Fixed-$S$ + single-place Ru–Vojta no-go:** Exponential $|S|$-dependence (Trap #2); at single place $S = \{v_\infty\}$, blocked unconditionally by our Round 5 Theorem B.1 ($\beta(L, D_*) < \tau(L, D_*)$ on $\overline{\mathcal{M}}_{0,k+2}/\mathbb{Q}(i)$). |
| **Yu–Yuan–Zhou** (`2602.01820`, Feb 2026), **Gao–Ge–Kühne** (`2105.15085` v4, Mar 2026), **Garcia-Fritz–Pasten** (`2605.14962`, May 2026) | **Tier 2** | Explicit quantitative Uniform Mordell–Lang & rank-dependent uniform pattern bounds on elliptic curves. | **Moving curve / moving rank obstruction (Round 3 §2, Trap #9):** Curves $C_S$ have moving Mordell–Weil rank and moving branch loci; Uniform Mordell–Lang bounds $|C(K)| \le c^{1+\operatorname{rk} J(K)}$, which cannot prevent $\operatorname{rk} J(C_S) \to \infty$ or $M \to \infty$ across moving $N$. |

---

### Audit 5 — Secondary `openai/math` Families (`016`, `017`, `021`, `167`, `030`, `373`–`381`), DeepMind (`cohen_lenstra`, `formal-papers`), Anthropic (`lattices/`), & Short-Interval Divisors (Letendre `2503.12146`)

| Source & Artifact | Tier | Quantitative / Structural Reason for Non-Transfer to (B1)–(B4) |
| :--- | :---: | :--- |
| **`openai/math` Family `016`** (Abelian Zilber–Pink & curves in $\mathcal{A}_2$) | **Tier 4** (no Lean) | Bounds intersections of a *fixed* subvariety $V \subset A$ or fixed curve $C \subset \mathcal{A}_2$ with special loci. Our hyperelliptic curves $C_S$ ($g \ge 19$) have moving branch loci in $\mathcal{M}_{0,2g+2}$, and our Round 3 §M2 elliptic curves $\widetilde{E}_i$ are pairwise non-isogenous with non-CM moving $j$-invariants. |
| **`openai/math` Family `017`** ($\mu(\pi) = 2$) | **Tier 3** (partial Lean) | Approximates a single fixed period $\pi$. Our cluster angles $\theta_i = \arctan(y_i/x_i)$ are moving combinations of $\omega(N) \to \infty$ prime phases $\arg(\pi_p)$, hitting the Round 1 Thm 3.3 (CDT25 Vandermonde collapse) & Round 3 §M1 (Legendre rank-2 Picard–Fuchs) moving-$Q_i$ wall. |
| **`openai/math` Family `021`** (Jacobsthal $h(k) \ll k^2/(\log\log 3k)^2$) | **Tier 3** | Breaks the $s=2$ linear-sieve barrier on **additive intervals** $[x, x+L] \subset \mathbb{Z}$. Our points lie on the quadratic norm shell $x^2+y^2=N$ where Round 2 Thm 6.2 & Round 5 Thm 3 CRT countermodels satisfy all local prime congruences (Trap Barrier #10). |
| **`openai/math` Family `167`** (Erdős Unit Distance Disproof + Weak Pinned Distances) | **Tier 1–2** (lower bound verified by Alon–Bloom–Gowers–Litt–Sawin–Shankar–Tsimerman–Wang–Wood) | Unit-distance disproof ($\nu(n) \ge n^{1+\delta}$) is a **lower bound** in $\mathbb{R}^2$ via infinite Golod–Shafarevich 3-power towers of totally real fields (not $\mathbb{Z}[i]$). The Weak Pinned Distance theorem bounds *average* pins (rare bad-pin fraction $\to 0$), decoupling from a single worst-case circle $x^2+y^2=R^2$. |
| **`openai/math` Family `030`** (Modularity over imaginary quadratic fields) | **Tier 3/4** | Modularity of Frey curves over $\mathbb{Q}(i)$ does not imply Szpiro/BMY; our $\widetilde{E}_i$ already have Szpiro ratio $2 < 6$ (Round 3 §M2). |
| **`openai/math` Families `373`–`381`** (Oct–Dec 2026: optimal transport, Navier–Stokes, ETH, $\omega=9/4$, LP, smooth 4D Poincaré) | **Tier 3–4** | Zero number theory, Diophantine geometry, Vojta, BMY, or circle-arc content. |
| **DeepMind `superhuman/cohen_lenstra`** (Pagano et al., Dec 3, 2026) | **Tier 4** (code pending) | Average $5$-torsion in $\mathrm{Cl}(K)$ and $3$-torsion 2nd moment **averaged over all quadratic discriminants $|D| \le X$**. Completely decouples from fixed $\mathbb{Q}(i)$ ($h=1$) and worst-case single $R$. |
| **DeepMind `formal-papers` + `PaperLib` + `TauCeti`** (Dec 2026) | **Tier 3** (`PaperLib`) / **Tier 1** (`TauCeti` merged) | Existing literature formalization corpus (`@[megatheorem]` axioms + *"Expect Mistakes"*). No new math. `TauCeti` has completed Mertens product / Dirichlet series (reusable Lean infra only); `SubspaceTheorem` is WIP and `Arakelov` is at **0/6 layers**. |
| **Anthropic `formal-math/lattices/`** (Nov 30, 2026, 4 papers) | **Tier 1** | Galactic quasi-polynomial quantum discrete Gaussian algorithms for high-rank ($m \to \infty$) SVP/Module-LWE. On 2D circles ($m=2$), Gaussian/Poisson/Fourier localization is already blocked by Dirichlet prime-angle resonance (Round 1 Route 2, Trap Barriers #4 & #7). |
| **Patrick Letendre**, *Divisors of an Integer in a Short Interval*, `arXiv:2503.12146` (*Integers* Oct 2026) | **Tier 2** | Establishes $\tau(n)^{1-\xi(\theta,\eta)}$-type bounds for $D_n(n^\theta, n^\eta)$ (the hyperbola analogue of our circle problem). At the exact endpoint $\theta=1/2, \eta=1/4$ ($\eta = \theta^2$), $\xi(1/2, 1/4) = 1$, so the power factor $\tau(n)^{1-\xi}$ collapses to $1$, leaving logarithmic/multiplicity factors — matching the $O(\log N/\log\log N)$ barrier (cf. Round 5 `LatticeRankAndHyperbola.lean`) and **not** proving uniform $D_n(n^{1/2}, C n^{1/4}) = O_C(1)$. |

---

## 3. Master Cross-Lab & arXiv Synthesis Matrix Against (B1)–(B4)

| Candidate / Ecosystem | Tier | (B1) Untrunc. Vojta $\overline{\mathcal{M}}_{0,7/8}$ | (B2) Arith. BMY $C_S / \mathcal{X}$ | (B3) $H_\Sigma/\log w \to \infty$ | (B4) Polylog-Smooth $P^+ \le (\log R)^{O(1)}$ | Exact Bottleneck / Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `openai/math` `020` (Bihomog. Det. + Adaptive Primes) | Tier 3 | No | No | Blocked | Blocked | 1D circle det collapses identically to (2.1); adaptive primes $q \ge M$ yield 0 collisions |
| `openai/math` `016` (Abelian Zilber–Pink) | Tier 4 | No | Blocked | No | No | Fixed subvariety vs moving $C_S$ / non-CM $\widetilde{E}_i$; paper-only |
| `openai/math` `017`, `021`, `167`, `030`, `373`–`381` | Tier 1–4 | No | No | Blocked | Blocked | Moving $\omega(N)$ phases / CRT quadratic shell / average pins / out of domain |
| `anthropics/formal-math/zeta23` (Sylvester Inertia) | Tier 1 | No | No | No | Blocked | Slepian rank collapse ($4BC = O(1)$) on Fourier forms; $\operatorname{rank} \le \Omega(N_{\mathrm{prim}})$ on prime layers |
| `anthropics/formal-math/lattices` (Quantum SVP) | Tier 1 | No | No | No | No | High-rank algorithmic SVP; 2D Poisson/Fourier blocked by Dirichlet resonance |
| DeepMind `formal-papers` / `TauCeti` / `cohen_lenstra` | Tier 1/3/4 | No (Subspace WIP) | No (Arakelov 0/6) | No | No | Existing papers + average over discriminants; Lean Mertens infra only |
| Pasten `2608.23559` (Power-Saving Mordell) | Tier 2 | No | No | Blocked | Blocked | Yields $\log d_i + \log|y_i| \ge (1-\varepsilon)\log W$: logarithmic (not superlog) & vacuous for $P^+ > \log\log R$ |
| Pasten `2609.17390` (Uncond. Szpiro $\log\Delta \ll N$) | Tier 2 | No | Blocked | No | Blocked | $\operatorname{rad}(x_i) \asymp e^{W/4}$ makes $N_E$ exponentially larger than $\log|\Delta_E| \asymp W$ |
| Soulé `2611.05217` (Parshin–Moret-Bailly $abc$) | **Retracted** | No | **Retracted** | No | No | Withdrawn Nov 25, 2026 (Prop. 9 false positivity); genus-2 / weak $abc$ also insufficient |
| Chen–Garcia-Fritz–Mathur–Pasten `2602.06956` | Tier 2 | Blocked | No | No | No | Fixed-$S$ $(D,S)$-integrality vs $N(\Delta,P)/h_{K+\Delta}(P)=15/16$ ($93.75\%$) & absolute $N(\Delta,P_k^+)\sim W\to\infty$ on $|S|=\omega(N)\to\infty$ |
| Wang `2511.04889` & Gao / Junyi Xie–Xinyi Yuan `2607.02165` | Tier 2 | Blocked | No | No | No | Function-field / $\mathbb{C}$-geometric only (Trap Barrier #7) |
| Kenneth C. T. Chiu `2412.05205` (Slope-Det.) | Tier 2 | No | No | No | Blocked | Removes $R^\varepsilon$ overhead, not linear $\frac{s-1}{4}\log R$ height in (2.3) |
| Letendre `2503.12146` (Short-Interval Divisors) | Tier 2 | No | No | No | Blocked | Endpoint $\xi(1/2, 1/4)=1$ matches $O(\log N/\log\log N)$ barrier, not $O_C(1)$ |

---

## 4. Strategic Conclusion After Round 7

1. **Our Rounds 1–6 conditional & unconditional architecture remains at the exact global frontier as of December 2026:**
   - **Conditional frontier:** Our Lean-formalized (`GaussianChain/VojtaContradictionFramework.lean`) reductions to **Untruncated / Constant-Factor Vojta on $\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$ or $\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$** (zero $abc$ radical!) and **Arithmetic BMY on $g=19$ $C_S$ / $m=37$ Kummer $\mathcal{X}$** are not superseded or resolved by any late-2026 lab or arXiv advance. Indeed, Soulé's Nov 2026 retraction (`2611.05217`, Prop. 9) confirms that arithmetic positivity on Kodaira–Parshin / moduli families remains the exact open frontier in human mathematics as well.
   - **Unconditional frontier:** Our Lean-formalized (`GaussianChain/ObtuseSimplexAndSmoothness.lean`, `GaussianChain/LatticeRankAndHyperbola.lean`) bounds ($M \le (\frac{2}{3}+\varepsilon)\frac{\log R}{\log\log R}$ for squarefree $N$, $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}})+1)$, and elimination of all large-prime regimes outside polylogarithmically smooth $N$) remain unimproved by any Oct–Dec 2026 release.
2. **Concrete Non-Hype Action Items:**
   - **Do NOT invest effort porting** `openai/math` `020`/`016`/`017`, `zeta23` Sylvester inertia, `lattices/` quantum Gaussian samplers, or DeepMind `cohen_lenstra` into a circle-arc proof attempt — each has a provable, quantitative obstruction recorded above.
   - **Optional Lean engineering asset:** If we later formalize the full Mertens-in-AP ($p \equiv 1,3 \pmod 4$) closure of `ObtuseSimplexAndSmoothness.lean` Theorem 2, `TauCetiProject/TauCeti` (Dirichlet series / Mertens product) and `anthropics/formal-math/zeta23` (Chebyshev–Mertens, Montgomery–Vaughan) provide Tier 1 Lean reference implementations (accounting for the `v4.33` vs `v4.30` toolchain delta).
