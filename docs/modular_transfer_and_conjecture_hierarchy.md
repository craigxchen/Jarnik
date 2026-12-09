# Modular / Legendre CDT25 Transfer Audit and the Exact Conjecture Hierarchy for the Cilleruelo–Granville Endpoint Problem

**Author:** `theta-transfer`  
**Scope (Round 3 Deep Push):**
1. Quantitative test of whether passing from linear/Kummer functions to **Legendre / hypergeometric periods** ${}_2F_1(\frac{1}{2}, \frac{1}{2}; 1; 1 - u_i)$, **Legendre elliptic curves** $E_{\lambda_i}$, and **modular $j$-invariants**—incorporating the circle equation $Q_i^2 + L^2 = (L/y_i)^2 N(P_i)$ via the cross-ratio $u_i = \frac{Q_i - iL}{Q_i + iL} = \frac{\bar P_i}{P_i}$—escapes the $\binom{r}{2}$ obstruction of Theorems 3.1/3.3.
2. Complete, rigorously ranked **Conjecture Hierarchy** determining the *weakest* standard conjecture in Diophantine geometry that implies $M(C) = O_C(1)$ at exponent $1/2$, including a new sharp deduction from **Vojta's Truncated-Counting Conjecture on the single fixed 5-dimensional moduli variety $\overline{\mathcal{M}}_{0, 8}$** (with empty special set $\operatorname{Sp}(\overline{\mathcal{M}}_{0, m}, \Delta) = \varnothing$).

**Verification script:** All rational identities, exact $p$-adic Picard–Fuchs valuations, Gaussian $j$-invariant identities, and Knudsen divisor inductions are machine-verified in `scratch/verify_round3_modular_vojta.py` (all checks passed with zero discrepancies).

---

## 1. Cross-Ratio / Legendre / Hypergeometric CDT25 Transfer Test

Using the exact nested balanced profile (`docs/exact_nested_profile_residual_extraction.md`), the cross-ratio of $(Q_i, \infty; +iL, -iL)$ is literally the circle ratio
$$u_i = \frac{Q_i - iL}{Q_i + iL} = \frac{\bar P_i}{P_i} \in S^1 \cap \mathbb{Q}(i)^\times, \qquad \lambda_i := 1 - u_i = \frac{2 i L}{Q_i + iL} = \frac{2 i y_i}{P_i} = \frac{2 i y_i}{\prod_{T \ni i} H_T}. \tag{1.1}$$
Thus $|\lambda_i|_\infty = 2|y_i|/|P_i| \approx e^{-W/4 + o(W)}$ is archimedeanly tiny while $P_i = \prod_{T \ni i} H_T$ sits in its denominator. We test three modular/hypergeometric mechanisms on $(\lambda_1, \dots, \lambda_m)$.

### Test M1: CDT25 Formal-Series Holonomy on the Legendre Period $\mathcal{K}(z) = {}_2F_1(\frac{1}{2}, \frac{1}{2}; 1; 16z) = \sum_{n=0}^\infty \binom{2n}{n}^2 z^n \in \mathbb{Z}[[z]]$

Consider the $m$-tuple of rescaled Legendre period series $H_i(z) = \mathcal{K}(Q_i z)$ (or $\mathcal{K}(\lambda_i z)$) and the Taylor evaluation matrix $\Phi_{\mathcal{K}, d} : \bigoplus_{i=1}^m \mathbb{Z}[z]_{\le d} \to \mathbb{Z}^K$ ($K = m(d+1)$).

**Exact Obstruction (Picard–Fuchs Rank-2 Loss — Strictly *Worse* Than Rank-1 Kummer!):**
- Unlike $\sqrt{1 - 4z}$ (which satisfies a **rank-1** ODE $(1-4z)f' = -2f$, forcing $v_p(\det\Phi) = \binom{r}{2}(d+1)^2$ at an $r$-fold collision $p \mid n_T$ and hitting the exact Vandermonde tie of Theorem 3.3), the Legendre period $\mathcal{K}(z)$ satisfies a **rank-2** Picard–Fuchs ODE:
  $$z(1 - 16z)\mathcal{K}'' + (1 - 32z)\mathcal{K}' - 4\mathcal{K} = 0.$$
- When $r = |T|$ parameters $Q_i \equiv \alpha_T + p\gamma_i \pmod{p^2}$ collide mod $p$ (for any prime $p > 2K$, avoiding finite-$p$ Lucas/Hasse zeros of $\binom{2n}{n}$ since worst-case $p \mid N$ can be $e^w \gg d$), the first two combinations span the 2-dimensional $\mathbb{F}_p(z)$-module $\{\mathcal{K}(\alpha_T z), \, p\,\mathcal{K}'(\alpha_T z)\}$—contributing only $(r-1)(d+1)$ linearly in $d$—while only the remaining $r - 2$ combinations collapse back into that rank-2 span at higher powers of $p$.
- Exact $p$-adic Smith elimination (verified in `verify_round3_modular_vojta.py` at $p = 101$ for $(m,r) = (2,2), (3,3), (4,3), (4,4)$ and $d = 1..4$) gives the **exact closed-form valuation**:
  $$v_p(\det \Phi_{\mathcal{K}, d}) \;=\; \binom{r - 1}{2}(d + 1)^2 + (r - 1)(d + 1). \tag{1.2}$$
- Summing $\binom{|T|-1}{2}$ over all $T \subseteq [m]$ ($|T| \ge 2$) yields $p$-adic floor
  $$\text{Floor}_{\mathcal{K}} = \left(\binom{m}{2} - m + 1\right) 2^{m-2} d^2 w + O_m(d^2 w \cdot 2^{-m} + d w) \;<\; \binom{m}{2} 2^{m-2} d^2 w = \text{Ceiling}_{\mathcal{K}}, \tag{1.3}$$
  losing $(m - 1) 2^{m-2} d^2 w$ relative to the rank-1 exact tie!
- *Including $\mathcal{K}'$ explicitly* (evaluating the full $2m$-function rank-2 basis $\{\mathcal{K}(Q_i z), z\mathcal{K}'(Q_i z)\}_{i=1}^m$) degrades the ratio by a full **factor of $2$**: at $p \mid n_T$, $\mathcal{K}$ and $\mathcal{K}'$ never collide with each other, giving floor $2\binom{r}{2} \implies (m^2 - m)2^{m-2} d^2 w$ vs. ceiling $\binom{2m}{2}2^{m-2}d^2w = (2m^2 - m)2^{m-2}d^2w$.
- In general, for **any** Picard–Fuchs / hypergeometric $G$-function of ODE order $\mu \ge 1$, the $d^2$ collision weight at $p \mid n_T$ is $\binom{\max(0, r - \mu + 1)}{2} \le \binom{r}{2}$, **strictly worsening** as $\mu$ grows!

---

### Test M2: Legendre Elliptic Curves $E_{\lambda_i}$, Modular $j$-Invariants, and Modular Parameter $\tau_i$

Attach to each $\lambda_i = 1 - u_i = \frac{2i y_i}{P_i}$ the Legendre elliptic curve over $\mathbb{Q}(i)$, cleared to integral model $\widetilde{E}_i : Y^2 = X(X - P_i)(X - 2iy_i)$ (roots $0, 2iy_i, P_i$, with differences $2iy_i, P_i, P_i - 2iy_i = \bar P_i$):
1. **Exact Rational $j$-Invariant (verified over $\mathbb{Q}(i)$ in `verify_round3_modular_vojta.py`):** Since $P_i^2 - 2iy_i \bar P_i = x_i^2 - 3y_i^2 \in \mathbb{Z}$,
   $$j(\widetilde{E}_i) = 256\frac{(\lambda_i^2 - \lambda_i + 1)^3}{\lambda_i^2(1 - \lambda_i)^2} = -64\,\frac{(x_i^2 - 3y_i^2)^3}{y_i^2\,N(P_i)^2} \in \mathbb{Q}, \qquad \Delta(\widetilde{E}_i) = -64\,y_i^2\,N(P_i)^2 \in \mathbb{Z}. \tag{1.4}$$
   Thus $\widetilde{E}_i$ is a **2-isogenous Frey–Hellegouarch elliptic curve over $\mathbb{Q}$** for the norm equation $x_i^2 + y_i^2 = N(P_i)$!
2. **Exact Szpiro & Height Obstructions:**
   - At every odd $p \mid N(P_i)$, $x_i^2 - 3y_i^2 \equiv -4y_i^2 \not\equiv 0 \pmod p$, so $\widetilde{E}_i$ has **multiplicative reduction** with $v_p(\Delta) = 2 v_p(N(P_i))$. For squarefree $N$, $\log|\Delta_{\min}(\widetilde{E}_i)| = W + o(W)$ and $\log\operatorname{Cond}(\widetilde{E}_i) = \frac{1}{2}W + o(W)$, giving **Szpiro ratio $2 < 6$** (attained trivially by $x^2 + 1 = N$ infinitely often).
   - Passing from $\lambda_i$ to $j(\widetilde{E}_i)$ multiplies Weil height by **$6\times$** ($h(j(\widetilde{E}_i)) = \frac{3}{2}W$ vs. $h(\lambda_i) = \frac{1}{4}W$), while multiplying $p$-adic pole order at $p \mid N(P_i)$ by only $2\times$.
   - The $m$ curves $\widetilde{E}_1, \dots, \widetilde{E}_m$ are **pairwise non-isogenous**: at any singleton prime $p \mid n_{\{i\}}$, $\widetilde{E}_i$ has multiplicative reduction while $\widetilde{E}_j$ ($j \neq i$) has good reduction. Hence the product abelian variety $\prod_{i=1}^m \widetilde{E}_i$ decouples completely ($h_F$ adds, $\operatorname{Cond}$ multiplies) and no modular polynomial $\Phi_n(j(\widetilde{E}_i), j(\widetilde{E}_j))$ vanishes.
   - *(Using pairwise ratios $\lambda_{ij} = 1 - u_i/u_j = \frac{2i G_{ij} t_{ij}}{\bar P_i P_j}$ gives $j(\widetilde{E}_{ij}) \in \mathbb{Q}$ attached to the reduced chord norm $x_{ij}^2 + t_{ij}^2 = N(P_i)N(P_j)/G_{ij}^2$ with the exact same Szpiro ratio $2 < 6$.)*

---

### Test M3: Bombieri–André–Chudnovsky $G$-Function Evaluation at $\xi_i = \lambda_i / 16$ (Archimedean vs. $p$-adic Singularity Duality)

Evaluating $\mathcal{K}(z) = \sum \binom{2n}{n}^2 z^n$ directly at the tiny algebraic point $\xi_i = \lambda_i / 16 = \frac{iy_i}{8 P_i}$ ($h(\xi_i) = \frac{1}{4}W$) hits a **sharp local-convergence duality wall**:
1. **Centered at $0$ ($\xi_i = \lambda_i / 16$):** Converges archimedeanly ($|\xi_i|_\infty \approx e^{-W/4}$, gain $1\cdot h(\xi_i)$), **but** diverges at every $\pi_p \mid P_i$ (poles: $|\xi_i|_{\pi_p} > 1$) and hits the **singular point $1$** of ${}_2F_1(\frac{1}{2}, \frac{1}{2}; 1; z)$ at every conjugate $\bar\pi_p \mid \bar P_i$ (since $u_i = 1 - \lambda_i \equiv 0 \pmod{\bar H_T} \implies \lambda_i \equiv 1 \pmod{\bar H_T}$)!
2. **Centered at $1$ ($u_i = \bar P_i / P_i$):** Converges $\bar\pi_p$-adically at every $\bar\pi_p \mid \bar P_i$ (total gain $\frac{1}{4}W$), **but** diverges at every $\pi_p \mid P_i$ (poles) and hits the **singular point $1$** at $v = \infty$ ($u_i \in S^1$, $|u_i - 1|_\infty \approx e^{-W/4}$)!
3. **No global period relation to contradict:** Although $|\xi_i|_\infty \approx e^{-h(\xi_i)}$ satisfies the Bombieri–André radius condition for a rank-2 $G$-function (archimedean vanishing $2d \cdot h(\xi_i)$ beats denominator $d \cdot h(\xi_i)$), the Bombieri–André theorem only rules out small-height *algebraic relations* among $1, \mathcal{K}(\xi_i), \mathcal{K}'(\xi_i)$—and because the non-isogenous curves $\widetilde{E}_i$ have transcendental, algebraically independent periods $\Omega(\lambda_i)$, there is no global relation to contradict!

**Verdict on Part 1:** Incorporating the circle equation via $u_i = \bar P_i/P_i$, Legendre periods ${}_2F_1(\frac{1}{2},\frac{1}{2};1;1-u_i)$, or Frey–Legendre curves $E_{\lambda_i}$ does **not** break the $\binom{r}{2}$ barrier: rank-2 Picard–Fuchs strictly weakens CDT25 formal-series divisibility from $\binom{r}{2}$ to $\binom{r-1}{2}$, $E_{\lambda_i}$ has Szpiro ratio $2 < 6$ with pairwise non-isogenous factors, and $G$-function evaluation hits an exact $0 \leftrightarrow 1$ convergence duality wall.

---

## 2. Exact Conjecture Hierarchy Implying $M(C) = O_C(1)$ at Exponent $1/2$

We now map the precise logical hierarchy of standard Diophantine conjectures for the Cilleruelo–Granville endpoint problem, rigorously distinguishing conjectures that **imply** $M(C) = O_C(1)$ (even with arbitrary nested prime overlap) from those that are **provably insufficient or structurally blocked**.

### 2.1 New Sharp Conditional Theorem: Vojta's Truncated-Counting Conjecture on the Single Fixed 5-Fold $\overline{\mathcal{M}}_{0, 8}$

Let $\overline{\mathcal{M}}_{0, m}$ ($m \ge 4$, $\dim = m - 3$) be the Deligne–Mumford compactification of the moduli space of $m$ distinct points on $\mathbb{P}^1$, with normal-crossings boundary divisor $\Delta = \sum_{r=2}^{\lfloor m/2 \rfloor} \Delta_r$ (where $\Delta_r = \sum_{\{T, T^c\},\ |T|=r} \Delta_{\{T, T^c\}}$).

**Theorem 2.1 (Vojta on $\overline{\mathcal{M}}_{0, 8}$ $\implies M(C) = O_C(1)$).**
1. **Exact Log-Canonical Divisor (verified by Knudsen induction for $m = 5..15$ in `verify_round3_modular_vojta.py`):**
   $$K_{\overline{\mathcal{M}}_{0, m}} + \Delta \;=\; \sum_{r=2}^{\lfloor m/2 \rfloor} \left(\frac{r(m - r)}{m - 1} - 1\right) \Delta_r. \tag{2.1}$$
   Every coefficient $c_r = \frac{(r-1)(m-r-1)}{m-1} > 0$ for $2 \le r \le m - 2$, and $K_{\overline{\mathcal{M}}_{0, m}} + \Delta$ is ample (log-general type).
2. **Exact Height vs. Truncated Counting Function at the Cluster Point $P = [\tilde Q_1, \dots, \tilde Q_m] \in \mathcal{M}_{0, m}(\mathbb{Q})$:**
   - At $v = \infty$, $|\tilde Q_i - \tilde Q_j|/R_Q = e^{O_m(\eta W + H_\Sigma)}$, so all archimedean local heights $\lambda_{\Delta_T, \infty}(P) = O_m(\eta W + H_\Sigma)$.
   - At every finite prime $p \mid N$, the nested two-chain layers $T_\ell^\pm$ form a **laminar** family, so the boundary divisors $\Delta_{T_\ell^\pm}$ meet transversely and $h_{\Delta_{\{T, T^c\}}}(P) = \log n_T + \log n_{T^c} + O_m(H_\Sigma)$ is **strictly additive over layers** (zero loss from nested prime overlap!). Summing over all $2 \le |T| \le m - 2$ gives the exact closed form (verified for $m = 4..12$):
     $$h_{K + \Delta}(P) \;=\; \left(\frac{m}{4} - 1 + 2^{1 - m}\right) W + O_m(\eta W + H_\Sigma). \tag{2.2}$$
   - In the **truncated counting function** $N^{(1)}(\Delta, P) = \sum_{p : \exists T,\ (P \cdot \Delta_T)_p \ge 1} \log p$, each prime $p$ is counted **at most once** regardless of nested-chain depth:
     $$N^{(1)}(\Delta, P) \;\le\; \log \operatorname{rad}(N) + O_m(H_\Sigma) \;\le\; W + O_m(H_\Sigma) \qquad \left(\text{for squarefree } N:\ \left(1 - \frac{2m+2}{2^m}\right)W\right). \tag{2.3}$$
3. **Threshold at $m = 8$ ($\dim \overline{\mathcal{M}}_{0, 8} = 5$):**
   | $m$ | $\dim \overline{\mathcal{M}}_{0, m}$ | $h_{K+\Delta}(P)/W$ | $N^{(1)}_{\mathrm{sqf}}(\Delta, P)/W$ | Unconditional ratio $h_{K+\Delta}/W$ |
   |---:|---:|---:|---:|---:|
   | $4$ ($\mathbb{P}^1 = abc$) | $1$ | $1/8 = 0.125000$ | $3/8 = 0.375000$ | $0.1250$ (ratio $1/3$) |
   | $5$ (del Pezzo) | $2$ | $5/16 = 0.312500$ | $5/8 = 0.625000$ | $0.3125$ (ratio $1/2$) |
   | $6$ | $3$ | $17/32 = 0.531250$ | $25/32 = 0.781250$ | $0.5313$ (ratio $17/25$) |
   | $7$ | $4$ | $49/64 = 0.765625$ | $7/8 = 0.875000$ | $0.7656$ (ratio $7/8$) |
   | **$8$** | **$5$** | **$129/128 = 1.007813$** | **$119/128 = 0.929688$** | **$1.0078 > 1$ (CONTRADICTS!)** |
   | **$9$** | **$6$** | **$321/256 = 1.253906$** | **$123/128 = 0.960938$** | **$1.2539 > 1$ (CONTRADICTS!)** |

4. **Empty Special Set ($\operatorname{Sp}(\overline{\mathcal{M}}_{0, m}, \Delta) = \varnothing$):**
   The forgetful cross-ratio maps embed $\mathcal{M}_{0, m} \hookrightarrow (\mathbb{P}^1 \setminus \{0, 1, \infty\})^{\binom{m}{4}}$. Any morphism from $\mathbb{A}^1$ or $\mathbb{G}_m$ into $\mathbb{P}^1 \setminus \{0, 1, \infty\}$ is constant (Picard's theorem), and any morphism from an abelian variety (projective) into an affine variety is constant. Hence $\mathcal{M}_{0, m}$ contains **no** nonconstant images of $\mathbb{A}^1$, $\mathbb{G}_m$, or abelian varieties, so the Lang–Vojta special set is **empty**: $\operatorname{Sp}(\overline{\mathcal{M}}_{0, m}, \Delta) = \varnothing$!
5. **Implication (with honest exceptional-set caveat):**
   - **Strong / Lang–Vojta Truncated-Counting Conjecture** ($h_{K + \Delta}(P) \le (1 + \varepsilon) N^{(1)}(\Delta, P) + O_{X, \varepsilon}(1)$ outside $\operatorname{Sp}(X, \Delta)$) on the **single fixed 5-dimensional variety $\overline{\mathcal{M}}_{0, 8}$** (NO moving curves, NO quadratic base change, valid with arbitrary nested prime overlap!) forces $\frac{129}{128}W \le (1 + \varepsilon)W + O(\eta W + H_\Sigma)$, implying $H_\Sigma \ge c w$ and hence **$M(C) = O_C(1)$**!
   - *Important caveat for qualitative Vojta (arbitrary unspecified proper exceptional set $Z \subsetneq \overline{\mathcal{M}}_{0, m}$):* If one does **not** assume $Z \subseteq \operatorname{Sp}(\overline{\mathcal{M}}_{0, m}, \Delta)$, qualitative Vojta on $\overline{\mathcal{M}}_{0, 8}$ only pushes $P$ into an unspecified proper closed subvariety $Z \subsetneq \overline{\mathcal{M}}_{0, 8}$, where the intrinsic log-canonical divisor $K_{\tilde Z} + \tilde\Delta_Z$ can be smaller than $(K_{\overline{\mathcal{M}}_{0, 8}} + \Delta)|_Z$. (At $m = 40$, all 1-dimensional $Z$ are unconditionally ruled out by Faltings for $g(Z) \ge 2$ and our proved function-field Kummer-BMY theorem for $g(Z) \le 1$, but ruling out intermediate subvarieties $2 \le \dim Z \le m - 4$ requires the special-set refinement or an explicit adjunction bound.)

---

### 2.2 Complete Ranked Conjecture Hierarchy Table

Ordering standard conjectures from **weakest/insufficient** to **sufficient** (distinguishing carefully between *unconditional theorems*, *insufficient/blocked conjectures*, and *sufficient conditional breakthroughs*):

| Tier | Conjecture / Theorem | Implies $M(C) = O_C(1)$ at $R^{1/2}$? | Exact Reason / Quantitative Threshold |
| :--- | :--- | :--- | :--- |
| **0 (Proved)** | **Uniform Mordell–Lang** (Dimitrov–Gao–Habegger 2021: $\#C(K) \le c(g,d)^{1 + \operatorname{rk} J(C)(K)}$) | **NO** | Two independent blocks: (i) $x^2+y^2=R^2$ has genus $0$, while on $C_S$ and $\mathcal{X}$ the cluster points $\tilde Q_i$ are **Weierstrass/branch points** (not $M$ extra rational points); (ii) any moving curve built from $N$ has Mordell–Weil rank bounded only by $O(\omega(N)) = O(\frac{\log R}{\log\log R})$, making $c(g)^{1+\operatorname{rk}} \approx R^{O(1/\log\log R)}$ worse than trivial $r_2(N)$. |
| **1 (Open, Too Weak)** | **Standard 3-term $abc$ / Genus-$1$ Szpiro / Vojta on $\mathbb{P}^1$** | **NO (directly)** | Every 3-term equation on squarefree clusters has $abc$ quality $< 1$ (§6.2 of `theta_lift_circle_arc_investigation.md`: $g=1$ Szpiro $\frac{6}{7} \ll 6$, norm $q \le \frac{2}{3}$, Plücker/Ptolemy $q = \frac{1}{3}$, Gaussian conjugate $q = \frac{1}{2}$, and no coprime 3-term difference-product identity of degree $\ge 3$ exists). On $\overline{\mathcal{M}}_{0,4} = \mathbb{P}^1$, $h_{K+\Delta}/N^{(1)} = \frac{1}{3}$. Fixed-curve Elkies/van Frankenhuijsen fails for moving curves with $\omega(N) \to \infty$. |
| **2 (Open, Too Weak)** | **Lang's Height Conjecture / Uniform Szpiro at Genus $g = 2$ (or any fixed $g \le 17$)** | **NO (via $C_S$)** | Lang's height bound gives nothing on Weierstrass points ($\hat h = 0$). For $C_S$ at $g = 2$ ($m = 6$), $h_F = \frac{1}{8}W$, $\delta_{\mathrm{geom}} = \frac{35}{32}W$, $\omega^2 = \frac{13}{32}W$, $d_K = \frac{13}{64}W$: $\omega^2/\delta = 0.371 \ll 3$ and $\omega^2/(3\delta + 2(g-1)d_K) = 0.110 \ll 1$. BMY is satisfied for all $g \le 17$! |
| **3 (Open, Blocked Directly)** | **Ordinary Projective Bombieri–Lang / Caporaso–Harris–Mazur** (non-density on projective general-type varieties, no boundary $\Delta$) | **NO (via $\mathcal{M}_{0,m}, \mathcal{H}_g, \mathcal{K}_m$)** | Crucial distinction vs. squares in APs (Cilleruelo–Granville 2007): the short-arc condition $|z_i - z_j| \le C R^{1/2}$ is **archimedean**, not algebraic. The moduli spaces $\overline{\mathcal{M}}_{0, m}$, the hyperelliptic locus $\mathcal{H}_g \subset \mathcal{M}_g$, and the Kummer locus $\mathcal{K}_m$ are all **unirational** (rational points are Zariski-dense!), and CHM ($\#C(\mathbb{Q}) \le B(g)$) does not rule out curves carrying only $2g+2$ Weierstrass points. One genuinely needs **log-general-type / height-vs-conductor** conjectures! |
| **4 (Open, SUFFICIENT — Sharpest Surface Conjecture!)** | **Arithmetic BMY for Semistable Surfaces** ($\omega_{\mathcal{C}/\mathcal{O}_K}^2 \le (3+\varepsilon)\delta_{\mathrm{geom}} + 2(g-1)d_K + o(W)$) | **YES — PROVED (Round 1–2)** | **Two explicit realizations (both valid with arbitrary nested prime overlap):** (i) Single genus-$19$ hyperelliptic curve $C_S$ ($m = 40$) over a single quadratic field $K = \mathbb{Q}(\sqrt{D_{\mathrm{odd}}})$, gap $-\frac{g-18}{4}W$, asymptotic ratio $\to \frac{3}{2} > 1$; (ii) Single $2^{m-1}$-fold Kummer cover $\mathcal{X}/\mathbb{Q}$ ($m \ge 37$) **already semistable over $\mathbb{Q}$ ($d_{\mathbb{Q}} = 0$)**, ratio $\frac{7}{2} - \frac{18}{m} > 3$. |
| **5 (Open, SUFFICIENT — Lowest Row Count $m = 8$!)** | **Lang–Vojta Truncated-Counting Conjecture on Fixed $\overline{\mathcal{M}}_{0, 8}$** (with $Z \subseteq \operatorname{Sp} = \varnothing$) | **YES — PROVED (Theorem 2.1)** | On the single fixed $5$-fold $\overline{\mathcal{M}}_{0, 8}$ (no moving curves, no base change, $\operatorname{Sp}(\overline{\mathcal{M}}_{0, 8}, \Delta) = \varnothing$), $h_{K+\Delta}(P) = \frac{129}{128}W > W \ge N^{(1)}(\Delta, P)$ unconditionally (even with nested prime overlap!). Note: on surfaces ($\dim 2$, $\overline{\mathcal{M}}_{0, 5}$), $h_{K+\Delta}/N^{(1)} = \frac{1}{2} < 1$, so **$\dim \ge 5$ ($m \ge 8$) is required** on $\overline{\mathcal{M}}_{0, m}$! |

---

## 3. Synthesis: The Sharpest Conditional Frontier

Our Round 3 analysis identifies the **exact minimal arithmetic-geometric input** needed to prove the Cilleruelo–Granville conjecture $M(C) = O_C(1)$ at exponent $1/2$:
1. **Why 1D / 2D / fixed-variety projective conjectures fail:** Both standard $abc$ ($\overline{\mathcal{M}}_{0, 4}$: ratio $1/3$), Vojta on the del Pezzo surface $\overline{\mathcal{M}}_{0, 5}$ (ratio $1/2$), genus-$2$ Szpiro ($\omega^2/\text{RHS} = 0.110$), Uniform Mordell–Lang (moving rank $\sim \omega(N)$), and projective Bombieri–Lang on $\mathcal{H}_g$ / $\mathcal{K}_m$ (unirational!) fall strictly short.
2. **The two genuinely sharpest sufficient conjectures:**
   - **Arithmetic BMY on a single moving arithmetic surface** (dimension $2$ over $\operatorname{Spec}\mathbb{Z}$: either a single genus-$19$ hyperelliptic curve $C_S$ over a quadratic field $K$, or the $\mathbb{Q}$-semistable Kummer cover $\mathcal{X}/\mathbb{Q}$ at $m = 37$ — requiring NO special-set assumption!), **OR**
   - **Lang–Vojta Truncated-Counting Conjecture on the single fixed 5-fold $\overline{\mathcal{M}}_{0, 8}$** ($h_{K+\Delta} = \frac{129}{128}W > W \ge N^{(1)}(\Delta)$, $\operatorname{Sp} = \varnothing$ — requiring NO moving curves and NO base change, with minimal row count $m = 8$!).
3. **Why Legendre / modular CDT25 cannot bypass this:** Any Picard–Fuchs $G$-function of ODE rank $\mu \ge 2$ strictly degrades $p$-adic collision divisibility from $\binom{r}{2}$ to $\binom{r-\mu+1}{2}$, and Legendre curves $E_{\lambda_i}$ decouple as non-isogenous Frey curves of Szpiro ratio $2 < 6$.
