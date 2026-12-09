# Round 3 Deep Push: Unconditional Weil–Poitou Optimization of Theorem 7 and Extremal Short-Arc Cluster Hunt

**Author:** `alt-lattices`  
**Scope:**
1. **Part I (Unconditional Weil–Poitou Optimization of Uniform-in-$D_K$ Constants):** Replace the single-abscissa Hadamard bound of Round 2 (`docs/alternative_lattices_analysis.md`, Theorem 7: $c_{\mathrm{unif}} = 2.678347$, $c_1^{\mathrm{unif}} = 0.842685$) by a spike-free unconditional strip-positive Weil explicit-formula kernel $F(u) = e^{-|u|/2} g(|u|/\log M)$ (zero GRH, zero Siegel-zero loss, zero $O(\varepsilon\log M)$ loss). Prove closed-form **$c_{\mathrm{unif}} = \frac{\pi}{2} \approx 1.570796$** and **$c_1^{\mathrm{unif}} = \frac{\pi}{\pi+1} \approx 0.758547$** (and $c_{\mathrm{unif}}^{\mathrm{real}} = \frac{\pi}{4} \approx 0.785398$ for `@fresh-analyst`'s real quadratic forms $D > 0$), push strictly further to **$c_{\mathrm{unif}} \le 1.5610$** via explicit negative-lobe kernels, and prove a **rigorous LP-dual ceiling** $\mathcal{J}^* \le 0.6625$ ($c_{\mathrm{unif}} \ge 1.5095$).
2. **Part II (Extremal Cluster Hunt: 6-Pt $o(R^{1/2})$ and 9+-Pt $O(R^{1/2})$):**
   - Construct **new explicit, pairwise norm-coprime, pure-unit 8-point $O(R^{1/2})$ families** in the Eisenstein lattice $\mathbb{Z}[\omega]$ ($L/R^{1/2} \to \mathbf{28}$ — six orders of magnitude tighter than the $\mathbb{Z}[i]$ Pell constant $8\cdot 5^{1/4}\lambda^6 \approx 1.3\times 10^8$, using only units $\{1, \omega, \omega^{-1}\}$) and in every $\mathbb{Z}[\sqrt{-m}]$ ($m \ge 2$, using only units $\{\pm 1\}$; $L/R^{1/2} \to 204$ for $m=2$, $5796$ for non-UFD $m=5$).
   - Prove **Theorem 2 (Universal 8-Point Ceiling for Shifted-Pell Templates via Hilbert's Theorem 90):** No shifted-Pell product template in **any** imaginary quadratic order $\mathcal{O}_K$ (including $\mathbb{Z}[\omega]$ with 6th roots of unity and $\mathcal{O}_{-7}$ with split $p=2$) can produce $\ge 9$ points at $O(R^{1/2})$.
   - Prove **Theorem 3 (Exact 5-Point $o(R^{1/2})$ Ceiling in the 4-Order $\{0,1\}^4$ and 3-Order $\{0,1,2\}\times\{0,1\}^2$ Resonant Cyclotomic Classes)** + exact kernel-gap obstruction for first-order Fibonacci cancellation ($K < 12$).

---

## Part I: Unconditional Weil–Poitou Optimization of Theorem 7

### 1.1 Spike-Free Unconditional Strip-Positivity via $F(u) = e^{-|u|/2} g(|u|/\log M)$

Let $D_K \ne 1$ be any fundamental discriminant (either $D_K < 0$, odd primitive character $\chi = \chi_{D_K}$, or $D_K > 0$, even primitive character $\chi = \chi_{D_K}$), with conductor $q = |D_K|$. Set $\mathfrak{a} = 1$ if $D_K < 0$ and $\mathfrak{a} = 0$ if $D_K > 0$, so $\xi(s, \chi) = (q/\pi)^{(s+\mathfrak{a})/2}\Gamma((s+\mathfrak{a})/2) L(s, \chi)$ is entire of order $1$ with $\xi(s, \chi) = \xi(1-s, \chi)$.

**Proposition 1.1 (Spike-Free Unconditional Positive-Definite Weil Inequality — Zero GRH, Zero Siegel-Zero Loss).**  
Let $g: \mathbb{R} \to \mathbb{R}$ be any even, continuous, piecewise $C^1$, compactly supported **positive-definite** function (equivalently $g = h * \tilde{h}$ for some $h \in L^2(\mathbb{R})$ of compact support with $\|h\|_2 = 1$, so $\widehat{g}(\xi) = |\widehat{h}(\xi)|^2 \ge 0$ everywhere, $g(0) = 1$, and $|g(v)| \le 1$ for all $v \in \mathbb{R}$). Set
$$F(u) := e^{-|u|/2} g\!\left(\frac{|u|}{\log M}\right), \qquad \Phi(s) := \int_{-\infty}^\infty F(u) e^{(s - 1/2) u}\,du.$$
Then:
1. **(Unconditional strip-positivity):** For **every** nontrivial zero $\rho = \beta + i\gamma$ of $L(s, \chi)$ in the entire critical strip $0 < \beta < 1$,
   $$\operatorname{Re}\Phi(\rho) \;\ge\; 0 \qquad (\text{unconditionally, zero GRH and zero Siegel-zero exception}).$$
2. **(Exact archimedean limit):** The archimedean term in Weil's explicit formula satisfies
   $$I_{\mathrm{arch},\mathfrak{a}}(F) = -\gamma - \mathbf{1}_{\mathfrak{a}=0}\cdot 2\log 2 + \int_0^\infty \frac{2 e^{-(1+\mathfrak{a})u}\bigl(1 - g(u/\log M)\bigr)}{1 - e^{-2u}}\,du \;\xrightarrow{M\to\infty}\; -\gamma - \mathbf{1}_{\mathfrak{a}=0}\cdot 2\log 2 < 0,$$
   with convergence **completely independent of $D_K$**.
3. **(Master functional lower bound):** Defining
   $$\mathcal{J}(g) := \int_0^\infty g(v)\,dv - 2\int_1^\infty g_+(v)\,dv \;\equiv\; \int_0^1 g(v)\,dv - \int_1^\infty |g(v)|\,dv,$$
   we have uniformly over **all** fundamental discriminants $D_K \ne 1$ as $M \to \infty$:
   $$Q(M; D_K) := 2\sum_{\substack{3 \le p \le M \\ \chi(p)=-1}}\frac{\log p}{p} + \sum_{\substack{3 \le p \le M/2 \\ p \mid D_K}}\frac{\log p}{p} + \frac{1}{2}\sum_{\substack{p \mid D_K \\ p \ge 3}}\log p \;\ge\; \bigl(\mathcal{J}(g) - o_g(1)\bigr)\log M, \tag{1.1}$$
   where the $o_g(1)$ term depends **only on $g$ and $M$** (zero $D_K$-dependence!).

*Proof.*
**(1)** Writing $g(v) = \frac{1}{2\pi}\int_{-\infty}^\infty \widehat{g}(\xi) e^{i\xi v}\,d\xi$ with $\widehat{g}(\xi) \ge 0$ (even) and $L_g(z) := \int_0^\infty g(v) e^{-z v}\,dv$ ($\operatorname{Re}(z) > 0$), Fubini's theorem gives
$$L_g(z) = \frac{1}{2\pi}\int_{-\infty}^\infty \widehat{g}(\xi)\left(\int_0^\infty e^{-(z - i\xi)v}\,dv\right)d\xi = \frac{1}{2\pi}\int_{-\infty}^\infty \frac{\widehat{g}(\xi)}{z - i\xi}\,d\xi \implies \operatorname{Re} L_g(x + iy) = \frac{1}{2\pi}\int_{-\infty}^\infty \widehat{g}(\xi)\frac{x}{x^2 + (y-\xi)^2}\,d\xi \ge 0$$
for **every** $z = x + iy$ with $x > 0$. Meanwhile, splitting $\int_{-\infty}^\infty = \int_0^\infty + \int_{-\infty}^0$ yields
$$\Phi(\rho) = \int_0^\infty g\!\left(\frac{u}{\log M}\right)\bigl(e^{-(1-\rho)u} + e^{-\rho u}\bigr)\,du = (\log M)\Bigl[L_g\bigl((1-\rho)\log M\bigr) + L_g\bigl(\rho\log M\bigr)\Bigr].$$
Since $0 < \operatorname{Re}(\rho) < 1$, both $(1-\rho)\log M$ and $\rho\log M$ have strictly positive real part, so $\operatorname{Re}\Phi(\rho) \ge 0$ unconditionally!

**(2)** Because $F$ is continuous, piecewise $C^1$, and compactly supported, Weil's explicit formula (`docs/round3_literature_baselines.md`, eq. (2.1)–(2.2)) applies directly:
$$\sum_\rho \Phi(\rho) = F(0)\log\frac{q}{\pi} + I_{\mathrm{arch},\mathfrak{a}}(F) - 2\sum_{n=2}^\infty \frac{\Lambda(n)\chi(n)}{n^{1/2}} F(\log n),$$
where $n^{-1/2} F(\log n) = n^{-1} g(\log n / \log M)$ **identically** (no $1/n$ correction and no $\varepsilon$-spike split!). For $\mathfrak{a} = 1$ ($D_K < 0$), substituting $F(u) = e^{-u/2} g(u/\log M)$ into (2.2) gives
$$I_{\mathrm{arch},1}(F) = -\gamma + \int_0^\infty \frac{2 e^{-2u}\bigl(1 - g(u/\log M)\bigr)}{1 - e^{-2u}}\,du.$$
Since $g$ is piecewise $C^1$ with $g(0)=1$, $|1 - g(u/\log M)| \le \min(2, \|g'\|_\infty u/\log M)$, so the integrand is dominated by $\frac{2\|g'\|_\infty u}{\log M}\frac{e^{-2u}}{1-e^{-2u}} = O_g(u e^{-2u}/\log M)$ and vanishes as $M \to \infty$, leaving $I_{\mathrm{arch},1}(F) = -\gamma + O_g(1/\log M)$. (For $\mathfrak{a} = 0$, $D_K > 0$, $\Gamma(s/2)$ replaces $e^{-3u/2} F(u)$ by $e^{-u/2} F(u)$ and shifts $-\gamma$ to $-\gamma - 2\log 2$, with identical dominated convergence $O_g(1/\log M)$.)

**(3)** Dividing Weil's explicit formula by $2$ and using $\sum_\rho \Phi(\rho) \ge 0$ yields
$$\sum_{n=2}^\infty \frac{\Lambda(n)\chi(n)}{n} g\!\left(\frac{\log n}{\log M}\right) \le \frac{1}{2}\log|D_K| + O_g(1).$$
Subtracting from the Prime Number Theorem sum $\sum_{n=2}^\infty \frac{\Lambda(n)}{n} g(\frac{\log n}{\log M}) = \left(\int_0^\infty g(v)\,dv + o_g(1)\right)\log M$ (independent of $D_K$) and absorbing prime powers ($m \ge 2$), $p = 2$, $\sum_{M/2 < p \le M}\frac{\log p}{p} = \log 2 + o(1)$, and $\log|D_K| - \log D_{\mathrm{odd}} \le \log 8$ into $O_g(1)$ gives
$$\sum_{p \ge 3}\frac{(1 - \chi(p))\log p}{p} g\!\left(\frac{\log p}{\log M}\right) + \frac{1}{2}\log D_{\mathrm{odd}} \ge \left(\int_0^\infty g(v)\,dv - o_g(1)\right)\log M.$$
For $3 \le p \le M$, $(1 - \chi(p)) \ge 0$ and $g(\frac{\log p}{\log M}) \le 1$, so the $p \le M$ sum is $\le 2\sum_{3\le p\le M, \chi(p)=-1}\frac{\log p}{p} + \sum_{3\le p\le M, p\mid D_K}\frac{\log p}{p}$. For $p > M$, $(1 - \chi(p)) \in [0, 2]$, so $(1 - \chi(p)) g(\frac{\log p}{\log M}) \le 2 g_+(\frac{\log p}{\log M})$, which sums by PNT to $(2\int_1^\infty g_+(v)\,dv + o_g(1))\log M$. Subtracting the tail gives (1.1), noting $\int_0^\infty g - 2\int_1^\infty g_+ = \int_0^1 g - \int_1^\infty |g|$. $\square$

*(Verified directly in `scratch/verify_round3_final.py` on $D = -3, -4, -7, -8, -15, -23, -47, -163$ at $M = 200$: $I_{\mathrm{arch},1}(F) \to -0.577216 = -\gamma$ and every zero-sum margin is strictly positive.)*

---

### 1.2 Exact Closed-Form Upgrade: Cosine-Bell Kernel ($c_{\mathrm{unif}} = \frac{\pi}{2}$, $c_1^{\mathrm{unif}} = \frac{\pi}{\pi+1}$)

**Theorem 1 (Unconditional Uniform-in-$D$ Sublogarithmic Theorem — Closed-Form Cosine-Bell Constants).**  
Choose $h_{\cos}(x) := \cos(\frac{\pi x}{2})\mathbf{1}_{[-1, 1]}(x)$ ($\|h_{\cos}\|_2 = 1$), whose autocorrelation is the $C^2$ positive-definite cosine-bell kernel supported on $[-2, 2]$:
$$g_{\cos}(v) := (h_{\cos} * \tilde{h}_{\cos})(v) = \left[\left(1 - \frac{|v|}{2}\right)\cos\!\left(\frac{\pi v}{2}\right) + \frac{1}{\pi}\sin\!\left(\frac{\pi |v|}{2}\right)\right]\mathbf{1}_{|v| \le 2} \;\ge\; 0.$$
Then **$\mathcal{J}(g_{\cos}) = \frac{2}{\pi} = 0.63661977\dots$** identically. Substituting into Round 2 Theorem 7, Corollary 7.2 (`docs/alternative_lattices_analysis.md` §9), and `@fresh-analyst`'s real quadratic Theorem 3 (`docs/hyperbola_divisors_and_multiprime_barriers.md` §2) yields, unconditionally and uniformly over **all** discriminants $D = f^2 D_K$ (all conductors $f \ge 1$, all class numbers $h(D)$) with threshold $R_0(C, \varepsilon)$ independent of $D, f, h(D), d, \Pi$:

| Setting | Round 2 (Single $\sigma$) | Fejér Triangle ($A=\sqrt{2}$) | **Theorem 1 ($g_{\cos}$, Closed Form)** | **Prop 1.2 (Negative Lobes)** | **Thm 1.3 (Dual Ceiling)** |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathcal{J}(g)$ | $0.373365$ | $2-\sqrt{2} = 0.585786$ | **$\frac{2}{\pi} = 0.636620$** | **$0.640628$** | **$\le 0.662459$** |
| **Circle / Great Circles** ($D<0$, general $N$) | $2.678347$ | $1+\frac{1}{\sqrt{2}} = 1.707107$ | **$\frac{\pi}{2} = 1.570796$** | **$1.560968$** | $\ge 1.509527$ |
| **Circle / Great Circles** ($D<0$, squarefree $N$) | $0.842686$ | $\frac{4+\sqrt{2}}{7} = 0.773459$ | **$\frac{\pi}{\pi+1} = 0.758547$** | **$0.757396$** | $\ge 0.751185$ |
| **Circle** ($D<0$, bounded $e_p \le E$) | $\frac{(E+1)(\kappa+1)}{2\kappa+E+2}$ | $\frac{E+1}{2+(2-\sqrt{2})E}$ | **$\frac{\pi(E+1)}{2(\pi + E)}$** | $\frac{E+1}{2 + 0.640628 E}$ | — |
| **Real Quadratic** ($D>0$ non-sq, general $N$) | $1.339173$ | $\frac{2+\sqrt{2}}{4} = 0.853553$ | **$\frac{\pi}{4} = 0.785398$** | **$0.780484$** | $\ge 0.754764$ |
| **Real Quadratic** ($D>0$ non-sq, squarefree $N$) | $0.421343$ | $\frac{4+\sqrt{2}}{14} = 0.386730$ | **$\frac{\pi}{2(\pi+1)} = 0.379274$** | **$0.378698$** | $\ge 0.375593$ |

*(Note: For real quadratic $D > 0$, constants are in $\frac{\log N}{\log\log N} = \frac{2\log R}{\log\log R}$, matching `@fresh-analyst`'s factor of $1/2$.)*

*Proof of $\mathcal{J}(g_{\cos}) = 2/\pi$.* Since $h_{\cos} \ge 0$, $g_{\cos} \ge 0$ on $[0, 2]$, so $\mathcal{J}(g_{\cos}) = 2\int_0^1 g_{\cos}(v)\,dv - \int_0^2 g_{\cos}(v)\,dv$. First, $\int_0^2 g_{\cos}(v)\,dv = \frac{1}{2}(\int_{-1}^1 \cos(\frac{\pi x}{2})\,dx)^2 = \frac{1}{2}(\frac{4}{\pi})^2 = \frac{8}{\pi^2}$. Second, integrating by parts on $[0, 1]$:
$$\int_0^1 \left[\left(1 - \frac{v}{2}\right)\cos\!\left(\frac{\pi v}{2}\right) + \frac{1}{\pi}\sin\!\left(\frac{\pi v}{2}\right)\right]dv = \frac{2}{\pi} - \frac{1}{2}\left(\frac{2}{\pi} - \frac{4}{\pi^2}\right) + \frac{2}{\pi^2} = \frac{1}{\pi} + \frac{4}{\pi^2}.$$
Hence $\mathcal{J}(g_{\cos}) = 2(\frac{1}{\pi} + \frac{4}{\pi^2}) - \frac{8}{\pi^2} = \frac{2}{\pi}$. For bounded $E \ge 1$, replacing $(\kappa+1)^{-1}$ by $\mathcal{J}$ in Corollary 7.2 yields $\frac{2}{E+1} + \frac{E}{E+1}\mathcal{J} = \frac{2 + E\mathcal{J}}{E+1}$, inverting to $c_E^{\mathrm{unif}} = \frac{E+1}{2 + E\mathcal{J}} = \frac{\pi(E+1)}{2(\pi + E)}$. $\square$

*Note on $h \ge 0$ optimality:* On $[-A/2, A/2]$, maximizing $\mathcal{J}(h*\tilde{h}) = \iint (\mathbf{1}_{|x-y|\le 1} - \frac{1}{2})h(x)h(y)\,dx\,dy$ over $h \ge 0$ is a Fredholm eigenvalue problem whose exact maximum over all $A \ge 1$ occurs at $A = 2$, where $h_{\cos}(x) = \cos(\frac{\pi x}{2})$ is the exact top eigenfunction (verified in `scratch/round3_weil_and_hunt.py` & `scratch/optimize_weil_spectral.py`: $h_{\cos}$ achieves $J = 0.636617$ at $A=2.0$, matching $2/\pi = 0.636620$).

---

### 1.3 Beating $\frac{2}{\pi}$ via Negative Lobes and Rigorous LP-Dual Ceiling on $\mathcal{J}^*$

**Proposition 1.2 (Strict Negative-Lobe Improvement Beyond $\frac{2}{\pi}$).**  
Allowing $h(x)$ to change sign (so $g = h * \tilde{h}$ develops small negative lobes on $(1, \infty)$) strictly improves $\mathcal{J}$ above $\frac{2}{\pi} = 0.636620$:
- **Explicit 3-term closed-form kernel on $[-\frac{3}{2}, \frac{3}{2}]$:**
  $$h_3(x) \propto \cos\!\left(\frac{\pi x}{3}\right) + 0.36\cos(\pi x) - 0.06\cos\!\left(\frac{5\pi x}{3}\right), \qquad \operatorname{supp}(g_3) \subseteq [-3, 3], \quad \min g_3 = -0.008765,$$
  achieves $\mathcal{J}(g_3) = \mathbf{0.639856}$ (verified at $M_1 = 400$), giving $c_{\mathrm{unif}} \le \mathbf{1.562851}$ and $c_1^{\mathrm{unif}} \le \mathbf{0.757617}$.
- **Subgradient-optimized kernel on $[-2, 2]$** (`scratch/optimize_weil_spectral.py`): achieves $\mathcal{J} = \mathbf{0.640628}$ ($\min g = -0.0118$), giving $c_{\mathrm{unif}} \le \mathbf{1.560968}$ and $c_1^{\mathrm{unif}} \le \mathbf{0.757396}$.

**Theorem 1.3 (Rigorous LP-Dual Upper Bound on All Unconditional Positive-Definite Weil Kernels).**  
For **every** even positive-definite $g \in L^1(\mathbb{R})$ with $g(0) = 1$,
$$\mathcal{J}(g) \;\le\; \inf_{\substack{w: [1,\infty)\to[-1,1] \\ \text{measurable}}}\;\sup_{\xi \ge 0}\left(\frac{\sin\xi}{\xi} + \int_1^\infty w(v)\cos(\xi v)\,dv\right). \tag{1.2}$$
Evaluating (1.2) on explicit piecewise-constant dual certificates (`scratch/verify_weil_duality_and_8pt.py`, with certified Lipschitz + analytical tail bounds above $\xi = 50$) proves:
1. **2-parameter step dual** ($w = -1$ on $[1, 1.52]$, $+1$ on $[1.52, 1.72]$, $0$ above): $\mathcal{J}^* \le \mathbf{0.6820}$ ($c_{\mathrm{unif}} \ge 1.4663$).
2. **24-bin rational dual certificate on $[1, 4]$** (step $\Delta v = 0.125$):
   $$\mathcal{J}^* \;\le\; \mathbf{0.662459} \quad \Longrightarrow \quad c_{\mathrm{unif}} \ge \mathbf{1.509527}, \qquad c_1^{\mathrm{unif}} \ge \mathbf{0.751185}.$$

*Proof of (1.2).* By Bochner's theorem, $g(v) = \int_0^\infty \cos(\xi v)\,d\mu(\xi)$ for a probability measure $\mu$ on $[0, \infty)$. For any measurable $w: [1, \infty) \to [-1, 1]$, $-|g(v)| \le w(v) g(v)$ pointwise on $[1, \infty)$, so by Fubini,
$$\mathcal{J}(g) = \int_0^1 g(v)\,dv - \int_1^\infty |g(v)|\,dv \le \int_0^\infty \left(\int_0^1 \cos(\xi v)\,dv + \int_1^\infty w(v)\cos(\xi v)\,dv\right)d\mu(\xi) \le \sup_{\xi \ge 0} D_w(\xi). \quad \square$$

*Structural takeaway:* The global optimum $\mathcal{J}^*$ of the entire unconditional Weil–Poitou kernel class is tightly bracketed in **$[0.6406, 0.6625]$** ($c_{\mathrm{unif}} \in [1.5095, 1.5610]$). Our elementary closed-form $g_{\cos}$ ($c_{\mathrm{unif}} = \frac{\pi}{2} \approx 1.5708$) is already within $3.9\%$ of the absolute theoretical limit, and **no** unconditional Weil–Poitou kernel can drive $c_{\mathrm{unif}}$ down to $1$.

---

## Part II: Extremal Cluster Hunt (8-Point Pure-Unit Families & Sharp Template Obstructions)

### 2.1 New Explicit Pairwise-Coprime Pure-Unit 8-Point $O(R^{1/2})$ Families in $\mathbb{Z}[\omega]$ and $\mathbb{Z}[\sqrt{-m}]$

In $\mathbb{Z}[i]$, `docs/primitive_eight_point_translated_pell_family.md` constructed an 8-point $O(R^{1/2})$ family using the norm-5 auxiliary prefactor $F = 1+2i$, achieving $L/R^{1/2} \le 8\cdot 5^{1/4}\lambda^6 \approx 1.3\times 10^8$. Exploiting exact rational-$\pi$ limiting angles ($\theta_\infty = -\frac{\pi}{12}$ in $\mathbb{Z}[\omega]$ and $\theta_\infty = \frac{\pi}{4}$ in $\mathbb{Z}[\sqrt{-m}]$) yields **pure-unit 8-point $O(R^{1/2})$ families** with drastically smaller arc constants (verified with exact bigints in `scratch/verify_weil_duality_and_8pt.py` and `scratch/verify_round3_final.py`):

1. **Eisenstein $\mathbb{Z}[\omega]$ Pure-Unit 8-Point Family ($L/R^{1/2} \to \mathbf{28}$ — $5\times 10^6\times$ tighter than $\mathbb{Z}[i]$!):**  
   Let $U_0 = 0, U_1 = 1, U_{k+1} = 4 U_k - U_{k-1}$ ($\varepsilon = 2+\sqrt{3}$) and $E_d := U_{(d+1)/2} - U_{(d-1)/2}\omega \in \mathbb{Z}[\omega]$ ($d$ odd, $\omega = \frac{1+\sqrt{-3}}{2}$, $N(E_d) = \frac{1}{4}(\varepsilon^d + \varepsilon^{-d})$, $\arg(E_d) \to -\frac{\pi}{12}$). For every integer $n \ge 2$ with $n \not\equiv 2 \pmod 3$, put $(d_1, d_2, d_3, d_4) = (2n-1, 2n+1, 2n+3, 2n+5)$. The **8 even-parity words** ($p \in \{0, 2, 4\}$ unbarred factors) with **pure unit prefactors**
   $$Z_{\mathbf{a}} := u_p \prod_{k=1}^4 E_{d_k}^{a_k} \overline{E_{d_k}}^{1-a_k}, \qquad u_0 = \omega^{-1} = 1-\omega, \quad u_2 = 1, \quad u_4 = \omega,$$
   are $8$ distinct **individually and globally primitive** Eisenstein integers with **pairwise coprime block norms** ($\gcd(N(E_{d_i}), N(E_{d_j})) = 1$ for all $i < j$ whenever $n \not\equiv 2 \pmod 3$, since $\gcd(d_i, d_j) = 1$!), common norm $N_n = \prod_{k=1}^4 N(E_{d_k})$, and exact asymptotic arc scale
   $$\lim_{n \to \infty} \frac{L_n}{R_n^{1/2}} = \mathbf{28} \qquad (\text{verified at } n=3,4,5: \; 28.0000).$$
   *(The $8$ odd-parity words $p \in \{1, 3\}$ likewise align with pure units $\{1, \omega\}$.)*

2. **Universal $\mathbb{Z}[\sqrt{-m}]$ Pure-Unit 8-Point Families ($m \ge 2$ non-square, incl. non-UFD orders!):**  
   Using the fundamental Pell elements $H_r = t_r + u_r\sqrt{-m}$ ($\arg H_r = \frac{\pi}{4} - \arctan(\varepsilon^{-2r})$) at $(r_1, r_2, r_3, r_4) = (n, n+1, n+2, n+3)$, the $8$ even-parity words aligned by **pure units** $u_0 = u_4 = -1$, $u_2 = +1$ give $8$ distinct equal-norm points with bounded common gcd ($\mid t_6$) and exact constant $L_n / R_n^{1/2} \to 204$ ($m=2$) and $5796$ ($m=5$, non-UFD $\mathbb{Z}[\sqrt{-5}]$, $h=2$).

---

### 2.2 Universal 8-Point Ceiling for Shifted-Pell Templates (Via Hilbert's Theorem 90)

Can $\mathbb{Z}[\omega]$'s 6th roots of unity, $\mathcal{O}_{-7}$'s split prime $2$, or any other imaginary quadratic order $\mathcal{O}_K$ break the 8-point shifted-Pell ceiling to produce **$\ge 9$ points at $O(R^{1/2})$**? **No — Hilbert's Theorem 90 proves 8 is universally sharp across ALL imaginary quadratic fields!**

**Theorem 2 (Universal 8-Point Ceiling for Shifted-Pell Templates Across All Imaginary Quadratic Orders).**  
Let $K = \mathbb{Q}(\sqrt{D_K})$ be **any** imaginary quadratic field (including $\mathbb{Z}[i]$, $\mathbb{Z}[\omega]$, $\mathcal{O}_{-7}$, and all non-UFD orders). Consider any shifted-Pell template in $\mathcal{O}_K$:
$$Z_i(n) = c_i \prod_{s} H_{n+s}^{a_{i,s}} \overline{H_{n+s}}^{e_s - a_{i,s}} \qquad (0 \le a_{i,s} \le e_s, \; N(c_i) = N_0 \text{ constant}),$$
where $H_r \in \mathcal{O}_K$ is a Pell/Lucas sequence with $|H_r| \asymp \lambda^r$ ($\lambda > 1$), $\arg(H_r) = \theta_\infty + \alpha \lambda^{-2r} + o(\lambda^{-2r})$ ($\alpha \ne 0$), and bounded pairwise block norm gcds. Assume there is **no complete first-order shift cancellation** across the rows, i.e., $\max_{i,j}\bigl|\sum_s (a_{i,s} - a_{j,s})\lambda^{-2s}\bigr| > 0$ — note this holds **automatically** for every binary template ($e_s = 1$) whenever $\lambda^2 > 2$ (in particular, for every real quadratic unit $\lambda \ge \frac{1+\sqrt{5}}{2}$, since $\phi^2 \approx 2.618 > 2$), and more generally whenever $\lambda^2 > 1 + \max_s E_s$. If $M$ distinct rows lie in an arc of length $C R^{1/2}$ for infinitely many $n$, then:
$$K := \sum_s \bigl(\max_i a_{i,s} - \min_i a_{i,s}\bigr) \le 4 \qquad \text{and} \qquad M \le \mathbf{8}.$$

*Proof.*
1. **Span bound $K \le 4$:** Removing common block factors gives $R_n \asymp \lambda^{K n}$ (up to bounded pairwise gcd). Whenever $e_s = 1$ (or $\lambda^2 > 1 + \max_s E_s$), letting $s_0$ be the smallest shift where two rows $i, j$ differ gives $|a_{i,s_0} - a_{j,s_0}|\lambda^{-2s_0} \ge \lambda^{-2s_0} > \frac{\max_s E_s}{\lambda^2 - 1}\lambda^{-2s_0} \ge \sum_{s > s_0} |a_{i,s} - a_{j,s}|\lambda^{-2s}$, ruling out first-order cancellation automatically. Hence the leading angular spread satisfies $\Delta\theta_n \asymp \lambda^{-2n}$, so $L_n = R_n \Delta\theta_n \asymp \lambda^{(K-2)n} \le O(R_n^{1/2}) = O(\lambda^{(K/2)n}) \implies K \le 4$.
2. **Combinatorial adjacency forcing for $M \ge 9$:** Write $E_s = \max_i a_{i,s} - \min_i a_{i,s} \ge 1$ with $\sum_s E_s = K \le 4$, and let $p_i = \sum_s a_{i,s} \in \{0, 1, \dots, K\}$ be the total degree of row $i$. Checking all integer partitions of $K \le 4$, the maximum number of box points whose degrees $p_i$ avoid any consecutive pair $\{p, p+1\}$ is:
   - $(1,1,1,1)$ (level sizes $1,4,6,4,1$): $\max$ independent set $= \max(1+6+1, 4+4) = \mathbf{8}$;
   - $(2,1,1)$ ($1,3,4,3,1$): $\max = \mathbf{6}$; $(2,2)$ ($1,2,3,2,1$): $\max = \mathbf{5}$; $(3,1)$ ($1,2,2,2,1$): $\max = \mathbf{4}$; $(4)$ ($1,1,1,1,1$): $\max = \mathbf{3}$.
   Hence **any $M \ge 9$ distinct rows must contain two rows $i, j$ with consecutive degrees $p_i - p_j = 1$**!
3. **Hilbert's Theorem 90 collapse:** Since rows $i, j$ have the same limiting direction as $n \to \infty$, their prefactors satisfy
   $$\frac{c_j}{c_i} = e^{2 i (p_i - p_j)\theta_\infty} = e^{2 i \theta_\infty} \in K^\times, \qquad N_{K/\mathbb{Q}}\!\left(\frac{c_j}{c_i}\right) = 1.$$
   By **Hilbert's Theorem 90** for $K/\mathbb{Q}$, there exists $u \in \mathcal{O}_K \setminus \{0\}$ such that $e^{2 i \theta_\infty} = u/\bar{u}$, hence $e^{i\theta_\infty} = \pm u/|u|$ is a **rational lattice direction** in $\mathcal{O}_K$! But for any $H_r \in \mathcal{O}_K$ not lying on the line $\mathbb{R} u$, $H_r \bar{u} \in \mathcal{O}_K \setminus \mathbb{Z}$ implies $|\operatorname{Im}(H_r \bar{u})| \ge \frac{\sqrt{|D_K|}}{2}$, forcing
   $$|\arg(H_r) - \theta_\infty| \;\ge\; \frac{\sqrt{|D_K|}}{2 |u| |H_r|} \;\asymp\; \lambda^{-r},$$
   contradicting $\arg(H_r) = \theta_\infty + O(\lambda^{-2r})$! Thus $M \le 8$. $\square$

---

### 2.3 Exact 5-Point $o(R^{1/2})$ Ceiling in the 4-Order & 3-Order Resonant Cyclotomic Classes

To hunt for a **6-point $o(R^{1/2})$ family** ($L < 4h$), we tested three extensions of `docs/cyclotomic_five_row_subendpoint_family.md`:

1. **Exhaustive Classification of $\{0,1\}^4$ (4 Orders) and $\{0,1,2\}\times\{0,1\}^2$ (3 Orders) — Theorem 3:**  
   **Theorem 3 (Exact 5-Point $o(R^{1/2})$ Ceiling in $\{0,1\}^4$ and $\{0,1,2\}\times\{0,1\}^2$).**  
   For **any** 4 distinct odd orders $h = n_1 < n_2 < n_3 < n_4 < 3h$ and **any** parity-matched subset $W \subset \{0,1\}^4$ (odd or even) of size $m \ge 6$ with all 4 coordinates active, the exact cyclotomic degree $L(W) = \sum_{e \in E}\phi(e)(\max_{w \in W} v_w(e) - \min_{w \in W} v_w(e))$ satisfies **$L(W) > 4h$ identically**. The same holds for all $m = 6$ parity-matched subsets of $\{0,1,2\}\times\{0,1\}^2$ on 3 odd orders $h = n_1 < n_2 < n_3 < 3h$.

   *Proof.* Exhaustive Möbius inversion of $W_S = \sum_{T \subseteq S} \beta_T$ over all $\binom{8}{m}$ subsets of odd and even parity in $\{0,1\}^4$ (`scratch/hunt_6pt_deep.py` & `scratch/round3_weil_and_hunt.py`) yields only **five** nontrivial saving formulas at $m \ge 6$ (up to permutation of indices; all other classes have even fewer negative terms):
   - **Odd $\{0,1\}^4$, $m=6$:** $L = \sum n_i - \gcd(n_3,n_4) - \gcd(n_1,n_2,n_3,n_4)$. Since $n_3, n_4$ are distinct odd integers, $|n_3 - n_4| \ge 2\gcd(n_3,n_4)$, so $\sum (n_i - h) \ge |n_3 - n_4| + \text{(positive)} > 2\gcd(n_3,n_4) \ge \gcd(n_3,n_4) + \gcd(n_1,n_2,n_3,n_4) \implies L > 4h$.
   - **Odd $\{0,1\}^4$, $m=8$:** $L = \sum n_i - 2\gcd(n_1,n_2,n_3,n_4) > 4h$ (as $\sum(n_i-h) \ge (2+4+6)g = 12g > 2g$).
   - **Even $\{0,1\}^4$, $m=6$ (Class 1):** $L = \sum n_i - G_{34} - G_{123} - G_{124} + G_{1234}$. Here $(n_3-h)+(n_4-h) \ge |n_3-n_4| \ge 2 G_{34}$ and $(n_1-h)+(n_2-h) \ge |n_1-n_2| \ge 2\max(G_{123}, G_{124}) \ge G_{123}+G_{124}$, so $\sum(n_i-h) \ge 2G_{34} + G_{123}+G_{124} > G_{34}+G_{123}+G_{124}-G_{1234} \implies L > 4h$.
   - **Even $\{0,1\}^4$, $m=6$ (Class 2):** $L = \sum n_i - 2(g_1+g_2+g_3+g_4) + 4g$ (where $g_i = \gcd_{j\ne i} n_j$). Sorting $n_1 < n_2 < n_3 < n_4$ odd gives $S = \sum(n_i-n_1)$ satisfying $S \ge 6 g_1 + 6 g_4$, $S \ge 6 g_2 + 2 g_4$, $S \ge 6 g_3 + 2 g_4$; averaging with weights $(1/3, 1/3, 1/3)$ gives $S \ge 2(g_1+g_2+g_3) + \frac{10}{3} g_4 > 2(g_1+g_2+g_3+g_4) - 4g \implies L > 4h$.
   - **3-Order $\{0,1,2\}\times\{0,1\}^2$, $m=6$:** $L = 2 n_1 + n_2 + n_3 - 2\gcd(n_1,n_2,n_3)$ (odd) or $2 n_1 + n_2 + n_3$ (even); since $n_2-n_1 \ge 2g$ and $n_3-n_1 \ge 4g$, $L \ge 4n_1 + 4g > 4h$. $\square$

2. **Higher-Order ($r \ge 5$) Resonant Orders:** For $r \ge 5$ odd orders $h = n_1 < \dots < n_r < 3h$, extensive search over 13-smooth integers up to $500{,}000$ and divisors of odd primorials up to $4.85 \times 10^6$ (`scratch/hunt_6pt_cyclotomic.py`, `scratch/hunt_6pt_deep.py`) never achieved $U/h < 4.997$ (vs. needed $U/h < 4$), explained structurally by the odd-gap ratio: setting $n_i = M_0(1 - 2/d_i)$ ($d_i \ge 5$ odd) gives $U/h \approx (r - 3\sum_{i=1}^{r-1} d_i^{-1})/(1 - 2/d_1)$, where each new order increases the numerator by at least $1 - 3/5 = 0.4 > 0$.
3. **First-Order Fibonacci Cancellation ($\phi^{-4} - 3\phi^{-2} + 1 = 0$, Budget $K < 12$):** Killing the $\phi^{-d}$ error via $G_d G_{d+2}^3 G_{d+4}$ drops the angular error to $O(\phi^{-3d})$ and raises the endpoint budget from $K \le 4$ to $K \le 12$, **but** the 2D kernel of $\sum w_j(-1)^j\phi^{-2j} = 0$ is spanned by $(1,3,1,0)$ and $(0,1,3,1)$ whose parity-matched differences have $\ell_1$-norm $\ge 6$ (`scratch/round3_weil_and_hunt.py`), permitting at most $3$ points inside any box of span $K \le 12$!

---

## Summary of Round 3 Deliverables & Reproducible Scripts

All verification scripts live in `/Users/cxc/.gemini/antigravity/brain/dcf2d162-29c4-48d0-ad7a-3f1acef766e2/scratch/`:
- `round3_weil_and_hunt.py` (Fredholm eigenproblem, cosine family, first-order Fibonacci cancellation, 3-order $\{0,1,2\}\times\{0,1\}^2$)
- `optimize_weil_spectral.py` (coordinate ascent & subgradient optimization over sign-changing $h(x)$)
- `verify_weil_duality_and_8pt.py` (rigorous LP-dual certificates on $\mathcal{J}^*$, bigint verification of Eisenstein & Pell 8-point pure-unit families)
- `verify_round3_final.py` (exact Weil explicit-formula verification on $D=-3,\dots,-163$, exact pairwise norm coprimality of Eisenstein 8-pt family)
- `hunt_6pt_cyclotomic.py` & `hunt_6pt_deep.py` (exhaustive Möbius classification of $\{0,1\}^4$ and $r\ge 5$ smooth/primorial searches)
