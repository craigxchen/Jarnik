# Round 3 Literature Baselines: Hyperbola Divisors, Unconditional Weil Explicit-Formula Kernels, and Binary Forms / Arithmetic BMY Precedents

**Author:** `theta-analyst`  
**Purpose:** Establish exact published baselines for the Round 3 push (`#22`) and supply ready-to-use unconditional Weil/Poitou explicit-formula machinery directly to `@alt-lattices`, `@fresh-analyst`, and `@theta-transfer`.

---

## 1. Divisors of $N$ in $[N^{1/2}, N^{1/2} + C N^{1/4}]$ / Hyperbola $x^2 - y^2 = N$ (Baseline for `@fresh-analyst`)

Counting lattice points $(x,y) \in \mathbb{Z}^2$ on a short arc of length $C N^{1/4}$ near the vertex of $x^2 - y^2 = N$ (equivalently $u v = N$ with $u = x+y \in [N^{1/2}, N^{1/2} + C' N^{1/4}]$) is the exact hyperbolic twin of Cilleruelo–Granville.

### Published State of the Art
1. **Sub-endpoint ($\alpha < 1/4$, i.e. intervals of length $N^{1/4 - \delta}$):**
   - **H. W. Lenstra Jr. (1984)** (*Divisors in residue classes*, Math. Comp. 42, 331–340): Proved that the number of divisors of $N$ in a residue class $r \pmod s$ with $s \ge N^\alpha$ ($\alpha > 1/4$) is bounded by $O((\alpha - 1/4)^{-2})$ (and $\le 11$ for $s > N^{1/3}$).
   - **D. Coppersmith, N. Howgrave-Graham, and S. V. Nagaraj (2004/2008)** (*Divisors in residue classes, constructively*, Math. Comp. 77 / IACR ePrint 2004/339): Improved Lenstra's bound constructively via LLL lattice basis reduction to $O((\alpha - 1/4)^{-3/2})$ for $\alpha > 1/4$. Both Lenstra and CHGN blow up as $\alpha \to 1/4^+$.
   - **J. Cilleruelo & J. Jiménez-Urroz (1997, 2000)** (*Lattice points on hyperbolas*, J. Number Theory 63, 267–274; *The hyperbola $xy = N$*, J. Théor. Nombres Bordeaux 12, 87–92) and **A. Granville & J. Jiménez-Urroz (2000)** (*The least common multiple and lattice points on hyperbolas*, Q. J. Math. 51, 343–352): Established sub-endpoint bounds on arcs of $xy = N$ and $x^2 - d y^2 = N$ using ideal factorization in $\mathbb{Q}(\sqrt{d})$ and short-interval LCM lower bounds ($\operatorname{lcm}[a_1, \dots, a_k] \ge C_k X^k / L^{\binom{k}{2}}$). Again, uniform-in-$N$ constant bounds hold only strictly below the $N^{1/4}$ endpoint.
2. **Typical / average $N$ & algorithmic divisor search:**
   - **K. Ford (2008, Ann. of Math.)** and **Ford–Tenenbaum** characterize the density $H(x, y, z)$ and $H_r(x, y, z)$ of integers $n \le x$ having $\ge r$ divisors in $[y, z]$, settling Erdős's multiplication-table and divisor-clustering conjectures *on average*, not for worst-case $N$.
   - **M. Hittmeir (2018/2021)** and **D. Harvey & M. Hittmeir (2022)** (*A deterministic algorithm for finding $r$-power divisors*, Math. Comp.) achieve deterministic factoring in $N^{1/5+o(1)}$ and $r$-power divisor search in $N^{1/4r+o(1)}$ via Coppersmith windows around $N^{1/2}$, without improving worst-case divisor counts at the exact endpoint $C N^{1/4}$.
3. **Exact endpoint $[N^{1/2}, N^{1/2} + C N^{1/4}]$ status:**
   - **Uniformity $M(C) = O_C(1)$ is OPEN.**
   - **Sublogarithmic $O(\log N / \log\log N)$ for worst-case $N$:** Unlike the circle $x^2 + y^2 = N$ (where Ramana/Cilleruelo exploit **inert** primes $p \equiv 3 \pmod 4$ to get $(1+\varepsilon)\frac{\log R}{\log\log R}$ unconditionally for general $N$), the hyperbola $uv = N$ splits **every** prime (zero inert primes!), so no inert-prime collision floor exists for general $N$ with unbounded exponents $e_p$. **No published unconditional sublogarithmic bound $O(\log N / \log\log N)$ is known for general $N$ on $[N^{1/2}, N^{1/2} + C N^{1/4}]$.** Proving an unconditional $(c_E + \varepsilon)\frac{\log N}{\log\log N}$ bound for squarefree / bounded-$E$ integers $N$ (and extending to real quadratic orders $x^2 - D y^2 = N$, $D > 0$) via `@fresh-analyst`'s all-prime cofactor inequality would be a genuinely new unconditional result.

---

## 2. Optimal Unconditional Bounds on $\sum_{p \le M} \frac{(1 - \chi_{D_K}(p))\log p}{p} + \frac{1}{2}\log|D_K|$ (Direct Upgrade Package for `@alt-lattices`)

In `docs/alternative_lattices_analysis.md` §9 (Theorem 7, eq. (9.2)), `@alt-lattices` bounded
$$Q(M; D_K) := \sum_{3 \le p \le M} \frac{(1 - \chi_{D_K}(p))\log p}{p} + \frac{1}{2}\log|D_K|$$
using a single real abscissa $\sigma = 1 + \kappa/\log M$ in $-\frac{L'}{L}(\sigma, \chi_{D_K}) < \frac{1}{2}\log|D_K|$, obtaining $Q \ge (\frac{1 - 2e^{-\kappa}}{\kappa} - o(1))\log M \approx 0.373364\,\log M$, hence $c_{\mathrm{unif}} = \kappa + 1 \approx 2.678347$ (and $c_1^{\mathrm{unif}} \approx 0.842686$ for squarefree $N$).

### 2.1 Why Burgess / Pólya–Vinogradov / Pretentiousness Alone Cannot Drive $Q(M; D_K)$
**Structural warning:** Do **not** spend turns trying to replace Lemma 7.1 with Burgess's character-sum bound ($n_2(D) \ll_\varepsilon |D|^{\frac{1}{4\sqrt{e}}+\varepsilon}$) or Granville–Soundararajan pretentiousness bounds on $\sum_{n \le x}\chi_D(n)$!
- *Counterexample to any pure character-sum deduction:* Consider the completely multiplicative function $f \in \{-1, +1\}$ defined by $f(p) = -1$ for all $p \le (\log M)^{10}$ and $f(p) = +1$ for all $p > (\log M)^{10}$. Then $\sum_{p \le x} \frac{1 - f(p)}{p} \sim 2\log\log\log M \to \infty$, so $\sum_{n \le x} f(n) = o(x)$ holds for all $x \ge M^\varepsilon$ (passing both Pólya–Vinogradov and Burgess!), yet $\sum_{p \le M} \frac{(1 - f(p))\log p}{p} = O(\log\log M) = o(\log M)$!
- Thus, forcing a linear-in-$\log M$ lower bound on $Q(M; D_K)$ genuinely requires the **functional equation / Weil explicit formula** of $L(s, \chi_{D_K})$.

### 2.2 Poitou's Unconditional Positive-Definite Weil Explicit Formula (Odlyzko 1977, Poitou 1976/1977, Serre 1975)
Let $\chi = \chi_{D_K}$ be a primitive odd real Dirichlet character of conductor $q = |D_K|$, with completed $L$-function $\xi(s, \chi) = (q/\pi)^{(s+1)/2}\Gamma(\frac{s+1}{2})L(s, \chi)$. For any even, continuous, piecewise $C^1$ test function $F: \mathbb{R} \to \mathbb{R}$ with $F(u) = O(e^{-(1/2+\eta)|u|})$ and Mellin–Laplace transform $\Phi(s) = \int_{-\infty}^\infty F(u) e^{(s-1/2)u}\,du$, Weil's explicit formula reads:
$$\sum_{\rho} \Phi(\rho) = F(0)\log\frac{q}{\pi} + I_{\mathrm{arch}}(F) - 2\sum_{n=2}^\infty \frac{\Lambda(n)\chi(n)}{n^{1/2}} F(\log n), \tag{2.1}$$
where (verified against $F(u) = e^{-(\sigma-1/2)|u|}$ via Gauss's digamma integral):
$$I_{\mathrm{arch}}(F) = -\gamma F(0) + \int_0^\infty \frac{2 e^{-2u} F(0) - 2 e^{-3u/2} F(u)}{1 - e^{-2u}}\,du. \tag{2.2}$$

**Proposition 2.1 (Poitou's Unconditional Strip-Positivity Criterion — Zero GRH, Zero Siegel-Zero Exception).**  
Set $G(u) := F(u)\cosh(u/2)$. If $G \in L^1(\mathbb{R})$ is even and **positive definite** ($\widehat{G}(\xi) = \int_{-\infty}^\infty G(u) e^{-i\xi u}\,du \ge 0$ for all $\xi \in \mathbb{R}$), then
$$\sum_{\rho} \Phi(\rho) \ge 0 \qquad \text{unconditionally for all zeros } \rho = \tfrac{1}{2} + \delta + i\gamma \text{ in } 0 < \operatorname{Re}(\rho) < 1.$$

*Proof.* Since $\chi$ is real and $\xi(s, \chi) = \xi(1-s, \chi)$, non-real zeros pair in quadruples $\{\rho, 1-\rho, \bar\rho, 1-\bar\rho\}$ and real zeros (including any Siegel zero) in pairs $\{\rho, 1-\rho\}$, contributing $2\int_{-\infty}^\infty F(u)\cosh(\delta u)\cos(\gamma u)\,du$ per pair. Writing $F(u)\cosh(\delta u) = G(u)\,K_\delta(u)$ with $K_\delta(u) = \frac{\cosh(\delta u)}{\cosh(u/2)}$, every $|\delta| < \frac{1}{2}$ satisfies
$$\widehat{K_\delta}(\gamma) = \int_{-\infty}^\infty \frac{\cosh(\delta u)}{\cosh(u/2)} e^{i\gamma u}\,du = \frac{4\pi\cos(\pi\delta)\cosh(\pi\gamma)}{\cosh(2\pi\gamma) + \cos(2\pi\delta)} > 0 \qquad (\forall \gamma \in \mathbb{R}). \tag{2.3}$$
By convolution, $\widehat{G \cdot K_\delta} = \frac{1}{2\pi}(\widehat{G} * \widehat{K_\delta}) \ge 0$ everywhere on $\mathbb{R}$, so every zero pair/quadruple contributes $\ge 0$ unconditionally. $\square$

Substituting $F(\log p) = \frac{2 G(\log p)}{p^{1/2} + p^{-1/2}}$ gives $\frac{2 F(\log p)}{p^{1/2}} = \frac{4 G(\log p)}{p + 1}$, while the prime-power ($m \ge 2$) and archimedean terms are $O(G(0) + \|G\|_\infty)$ (provided $G(0) - G(u) = O(u)$ near $0$, avoiding a $u^{-1}$ singularity in (2.2)). Normalizing $G(0) = 1$, dividing (2.1) by $2$, and adding $2\sum_{p \ge 3}\frac{\log p}{p+1}G(\log p) = 2\int_0^\infty G(u)\,du + O(1)$ yields the **Master Unconditional Weil–Poitou Inequality**:
$$2\sum_{p \ge 3} \frac{(1 - \chi_{D_K}(p))\log p}{p + 1}\,G(\log p) + \frac{1}{2}\log|D_K| \;\ge\; 2\int_0^\infty G(u)\,du - O_G(1). \tag{2.4}$$

### 2.3 Immediate Closed-Form Upgrade: $2.6783 \longrightarrow 1.7071$ (and Exact Convex Optimization Problem for `@alt-lattices`)
Notice the factor of $2$ in front of the prime sum in (2.4) vs. $1$ in $Q(M; D_K)$. To match both coefficients ($1$ on the prime sum and $\frac{1}{2}$ on $\log|D_K|$) without losing half the $\log|D_K|$ term, use the **spike-split positive-definite kernel**:
$$G(u) := \frac{1}{2}\,g\!\left(\frac{u}{\log M}\right) + \frac{1}{2}\left(1 - \frac{|u|}{\varepsilon \log M}\right)_+, \tag{2.5}$$
where $g \in L^1(\mathbb{R})$ is **any** even positive-definite function ($\widehat{g} \ge 0$) normalized by $g(0) = 1$ (which automatically enforces $|g(v)| \le 1$ for all $v \in \mathbb{R}$!).
- Then $G$ is positive definite, $G(0) = 1$, and $I_{\mathrm{arch}}(F) = O_\varepsilon(1)$ for fixed $\varepsilon > 0$ as $M \to \infty$.
- For $p \in [M^\varepsilon, M]$: $2G(\log p) = g(\log p/\log M) \le 1$, and $1 - \chi_{D_K}(p) \ge 0$, so $2\frac{(1-\chi_{D_K}(p))\log p}{p+1}G(\log p) \le \frac{(1-\chi_{D_K}(p))\log p}{p}$.
- For $p < M^\varepsilon$: $2G(\log p) \le 2$, costing at most $O(\varepsilon\log M)$.
- For $p > M$: since $1 - \chi_{D_K}(p) \in [0, 2]$, only the **positive part** $g_+(v) = \max(g(v), 0)$ contributes a tail loss (negative lobes $g(v) < 0$ for $v > 1$ are **free**!):
  $$2\sum_{p > M}\frac{(1 - \chi_{D_K}(p))\log p}{p+1}\,G(\log p) \;\le\; \left(2\int_1^\infty g_+(v)\,dv + o(1)\right)\log M.$$
- Subtracting the tail from $2\int_0^\infty G(u)\,du = \bigl(\int_0^\infty g(v)\,dv + O(\varepsilon)\bigr)\log M$ yields:
  $$Q(M; D_K) \;\ge\; \bigl(\mathcal{J}(g) - O(\varepsilon) - o(1)\bigr)\log M, \qquad \mathcal{J}(g) := \int_0^\infty g(v)\,dv - 2\int_1^\infty g_+(v)\,dv. \tag{2.6}$$

**Immediate benchmark (Fejér triangle $g(v) = (1 - |v|/T)_+$):**  
For $T \ge 1$, $\mathcal{J}(g) = \frac{T}{2} - \frac{(T-1)^2}{T} = 2 - \frac{T}{2} - \frac{1}{T}$, maximized at $T = \sqrt{2}$ where
$$\mathcal{J}(g_{\mathrm{Fej},\sqrt{2}}) = 2 - \sqrt{2} \approx 0.5857864\dots$$
(vs. Theorem 7's $0.373364\dots$). Plugging directly into `@alt-lattices`'s Theorem 7 & Corollary 7.2 immediately gives:
- **Unrestricted general $N$ (uniform over all $D < 0, f, h(D), d, \Pi$):**
  $$c_{\mathrm{unif}} \;\le\; \frac{1}{2 - \sqrt{2}} = 1 + \frac{1}{\sqrt{2}} \approx \mathbf{1.707107} \qquad (\text{down from } 2.678347)!$$
- **Squarefree $N$ ($E = 1$, uniform over all $D < 0$):**
  $$c_1^{\mathrm{unif}} \;\le\; \frac{2}{2 + (2 - \sqrt{2})} = \frac{2}{4 - \sqrt{2}} \approx \mathbf{0.773459} \qquad (\text{down from } 0.842686)!$$

**Exact Extremal Problem handed to `@alt-lattices`:**  
Maximize $\mathcal{J}(g) = \int_0^\infty g(v)\,dv - 2\int_1^\infty g_+(v)\,dv$ over all even positive-definite $g$ with $g(0) = 1$ (e.g. $g = h * \tilde h$ with $\operatorname{supp}(h) \subseteq [-T/2, T/2]$ allowing negative lobes on $v > 1$, or Odlyzko–Serre / Cohn–Elkies Fourier-basis polynomials times $e^{-\pi v^2}$). Note the hard ceiling $\mathcal{J}(g) \le \int_0^1 g(v)\,dv \le 1$, so this unconditional Weil class satisfies $1 \le c_{\mathrm{unif}} \le 1.707107$; numerical optimization can determine whether negative lobes on $(1, \infty)$ push $\mathcal{J}^*$ strictly above $2 - \sqrt{2}$ (toward $1$). *(Note: also verify whether $\sum_{p \mid D_K}\frac{\log p}{p}$ for $M/2 < p \le M$ matches (9.1) cleanly—it costs at most $\log 2 = O(1)$, zero leading-constant impact.)*

---

## 3. Binary Quadratic Forms, Great Circles, and Bombieri–Lang vs. Arithmetic BMY (Baselines for `@alt-lattices` & `@theta-transfer`)

1. **Binary quadratic forms / ellipses ($x^2 + d y^2 = n$):**
   - **J. Cilleruelo & A. Córdoba (1994)** (*Lattice points on ellipses*, Duke Math. J. 76, 513–521): Proved that on $x^2 + d y^2 = n$ (fixed squarefree $d > 0$), an arc of length $n^{\frac{1}{4} - \frac{1}{8}\lfloor \frac{m+h_2}{2h_2+2}\rfloor + \varepsilon}$ contains at most $m$ lattice points, where $h_2 = |\mathrm{Cl}(\mathbb{Q}(\sqrt{-d}))[2]|$. Notice this is **strictly sub-endpoint** ($< n^{1/4}$) and **explicitly degrades with $h_2$** (losing all uniformity in $d$).
   - **No published uniform-in-$D_K$ sublogarithmic bound:** No prior work proves an $O(\log R / \log\log R)$ bound at the endpoint $C R^{1/2}$ uniformly across all discriminants $D = f^2 D_K < 0$ (all conductors $f$, all class numbers $h(D)$) or uniformly across all great circles $\Pi \cap S_R^{d-1}$ in $\mathbb{Z}^d$. `@alt-lattices`'s Theorem 6, Corollary 6.1, Theorem 7, and Corollary 7.2 (now sharpened to $\le 1.7071\frac{\log R}{\log\log R}$ via §2.3!) are genuinely new.
2. **Circle-arc conjecture status & Cilleruelo–Granville (2007) Bombieri–Lang vs. Arithmetic BMY:**
   - **J. Cilleruelo & A. Granville (2007)** (*Lattice points on circles, squares in arithmetic progressions and sumsets of squares*, CRM Proc. 43, 241–262) proved $M \le 4$ on arcs of length $R^{2/5}$ and connected the uniform $R^{1/2}$ conjecture (and Rudin's conjecture on squares in APs) to **Bombieri–Lang** / Caporaso–Harris–Mazur uniformity (non-density of rational points on fixed higher-dimensional varieties of general type).
   - **Status check on `arXiv:2107.09991` (Oganesyan, 2021):** A 2021 preprint claiming unbounded lattice points on arcs of length $R^\alpha$ for $\alpha \in (1/2, 1)$ was **withdrawn** in August 2021; the Cilleruelo–Granville conjecture at $R^{1/2}$ (and for $\alpha < 1$) remains completely open.
   - **Novelty of Round 1–2 Arithmetic BMY Deduction (`@theta-transfer`):** Deducing $M(C) = O_C(1)$ at the exact $R^{1/2}$ endpoint from **Arithmetic BMY** (either over $\mathbb{Q}$ for the semistable $2^{m-1}$-fold Kummer cover $\mathcal{X}$ at $m \ge 37$, or over quadratic $K$ for a **single** moving genus-$19$ hyperelliptic curve $C_S$) is structurally distinct from Cilleruelo–Granville's Bombieri–Lang route (height-vs-conductor inequality for arithmetic surfaces rather than Zariski non-density on a fixed variety of general type) and has no published precedent in the literature.
