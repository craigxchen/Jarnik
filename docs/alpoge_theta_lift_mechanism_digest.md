# Technical Digest: Mathematical Mechanics of Alpöge's November 2026 GRH Proof and Honest Transfer Audit for the Cilleruelo–Granville Endpoint Problem

**Author:** `theta-analyst`  
**Scope:** Equation-level reconstruction of the mathematical machinery in Levent Alpöge's November 2026 Lean 4 proof of RH/GRH (synthesized from public primary/secondary technical sources), paired with a quantitative feasibility audit against the Cilleruelo–Granville $C\sqrt{R}$ circle-arc problem and the 10 known trap barriers (`docs/referee_audit_log.md`).

---

## 0. Source Provenance & Epistemic Hygiene

Because Alpöge's November 20, 2026 release (`alpo.ge/remark.pdf` + 17.37M-line, 175,187-file Lean 4 archive `lean.tar.gz`) had no initial human-authored monograph, we strictly separate **(V) Verified public technical details** from **(R) Standard mathematical reconstructions of cited theorems** and **(G) Publicly unavailable Lean-internal constants/details**.

**Primary and secondary technical sources consulted:**
1. **Levent Alpöge**, `alpo.ge/remark.pdf` (Nov 20, 2026): 4-page announcement & 41-day discovery timeline (Oct 6 – Nov 16, 2026).
2. **Robin Zhang (IHES)**, *A preliminary note on Alpöge's proposed proof of the generalized Riemann hypothesis* (`ihes.fr/~rzhang/files/GRH note.pdf`): unitary groups $U(X_j), U(Y_j)$, Kudla seesaw, Fourier–Jacobi/Bessel periods, Chowla–Selberg/Anderson, Rallis & Gan–Qiu–Takeda Petersson norm formulas.
3. **Michael O. Rubinstein et al. (UWaterloo)**, *The Alpöge–Claude proof of the Riemann hypothesis explained for the Riemann zeta function* & `mrubinst.github.io/grh-lean-verification/`: Parts I–III, Main Inequality `(M)`, sparse Landau windows $[Y, Y^{3/2}]$, lemniscate toy setting ($T_n = \Theta^{(n)}(0)$, $P(d/dz)\Theta(0)$, $\sqrt{n!/\pi^n}$), Part III.5 local divisibility at inert primes.
4. **Gökhan Mergen**, *Inside the Lean 4 Proof of the Generalized Riemann Hypothesis: A Reader's Guide* (`GRH_Reader_Friendly_Guide.pdf`, 43 pp.): height-2 formal group divisibility ($D^p \equiv 0 \pmod p$, odd-power Legendre ramp), multivariate Dwork integrality, the $\operatorname{Re}(s)=2/3$ barrier, Rallis seesaw + quotient Hermitian metrics, spectral-frame Bost slope inequality.
5. **Riemann Atlas** (`riemannatlas.org`) & **Zagreb (`unizg.hr`) notes**: `ASK - MAIN` floor/ceiling squeeze, nearly tight frame / dual-slope Bost inequality from Bessel–Poincaré series.
6. **Hexagon Math preprints**: `hexagon:2611.00828v1` (*Three simplifications in the Alpöge–Claude argument for Dirichlet GRH*) and **Chenxin Huang**, `hexagon:2611.00833v3` (*An Arakelov-theoretic perspective on the Alpöge–Claude argument on RH, after Calegari–Dimitrov–Tang*).
7. **Luke Sernau**, `lsernau/grh-lean` (Nov 25, 2026): 99.5%-compressed verified Lean 4 refactoring (`grh-compact/`: 76,149 lines / 794 files; `grh/`: ~300k lines / 803 files).

**Verification status & caveats (V):**
- Independent kernel replays (`lean4`, `lean4lean`, `con-leche`, `con-ron`, `nanoda`) and Mathlib statement comparators (`comparator`, `con-leche --compare`, coordinated by Andrew Sutherland, Michael Rubinstein, Lean FRO, and Mathlib Initiative) confirmed that the headline RH/GRH theorems match pre-existing Mathlib definitions using only standard Lean axioms and zero `sorry`s.
- **Caveat (G):** Exact explicit constants in the multivariate Dwork integrality lemma, the exact rank/signature parameters of $X_0, \dots, X_m$ at each step, and the exact frame constants $(A, B)$ of the Bessel–Poincaré period family are inside the Lean archive (`lsernau/grh-lean`) and are not transcribed verbatim in the public summaries; we state the exact structural equations and mark unverified constants explicitly.

---

## 1. Architecture of Alpöge's Nov 2026 GRH Proof: The 5 Core Mathematical Gadgets

In Stepanov's proof of the Weil conjectures for curves over $\mathbb{F}_q$, one constructs an auxiliary polynomial vanishing to high multiplicity $r \asymp \sqrt{q}$ at $\mathbb{F}_q$-points and compares degree against total multiplicity. Over $\mathbb{Z}$, ordinary differentiation does not produce prime-localized vanishing without blowing up factorials. Alpöge's proof replaces Stepanov's multiplicity/degree squeeze with five interlocking gadgets.

---

### Gadget 1: Gaussian $\sqrt{n!/\pi^n}$ Archimedean Bound vs. Height-2 Formal-Group $p$-adic Divisibility (The Lemniscate Toy Engine)

**(V — UWaterloo Guide & Mergen Guide §III.5):** Consider first the rank-1 toy setting: the Gauss lemniscate CM elliptic curve $E: y^2 = x^3 - x$ with CM by $\mathcal{O}_K = \mathbb{Z}[i]$, fundamental period $\varpi = 2\int_0^1 (1-x^4)^{-1/2}\,dx = \frac{\Gamma(1/4)^2}{2\sqrt{2\pi}}$, and theta series attached to $\Lambda = \mathbb{Z}[i]$:
$$\Theta_\Lambda(z) = \sum_{\lambda \in \Lambda} e^{-\pi |\lambda|^2 + \lambda z}.$$
Differentiating $n$ times at $z = 0$, or applying a differential polynomial $P(\partial)$ ($\partial = d/dz$), produces Gaussian-weighted lattice moments:
$$T_n = \Theta_\Lambda^{(n)}(0) = \sum_{\lambda \in \Lambda} \lambda^n e^{-\pi |\lambda|^2}, \qquad P\!\left(\frac{d}{dz}\right)\Theta_\Lambda(0) = \sum_{\lambda \in \Lambda} P(\lambda)\,e^{-\pi |\lambda|^2}. \tag{1.1}$$

1. **Archimedean Square-Root Factorial Bound (V + R):** Applying Cauchy–Schwarz against the Gaussian measure on $\mathbb{C}$ uses the exact moment integral
   $$\int_{\mathbb{C}} |z|^{2n} e^{-\pi |z|^2}\,dA(z) = \frac{n!}{\pi^n}, \tag{1.2}$$
   yielding an archimedean upper bound on $T_n$ (and Bargmann–Fock norms of $P(\partial)\Theta(0)$) scaling like
   $$|T_n| \ll \sqrt{\frac{n!}{\pi^n}} \sim (2\pi n)^{1/4}\left(\frac{n}{\pi e}\right)^{n/2}, \tag{1.3}$$
   i.e. **half a factorial** ($\exp(\frac{1}{2}n\log n + O(n))$) rather than the naive Cauchy-circle $n!$.
2. **Algebraic Period Normalization via Chowla–Selberg (V + R):** Normalizing $T_n$ by $(\varpi/\pi)^n$ yields rational numbers (tied to classical Hurwitz / lemniscate numbers $A_n$) with controlled denominators. More generally, for CM abelian varieties over abelian CM fields $E$, the Chowla–Selberg / Anderson formula expresses the archimedean periods in terms of $\Gamma$-values and logarithmic derivatives $L'(1,\chi)/L(1,\chi)$.
3. **$p$-adic Divisibility at Inert Primes via Height-2 Formal Groups (V):** Let $p$ be a prime **inert** in the imaginary quadratic field $K = \mathbb{Q}(\sqrt{-d})$ (e.g. $p \equiv 3 \pmod 4$ in $\mathbb{Q}(i)$). Then the CM elliptic curve $E$ has **supersingular reduction** at $p$, so its formal group $\widehat{E}$ over $\mathbb{Z}_p$ has **height 2** (contrast split primes, where $\widehat{E}$ is ordinary / height 1). Consequently, the invariant derivation $D$ on $\widehat{E}$ satisfies
   $$D^p \equiv 0 \pmod{p} \quad \text{(in the height-2 Cartier/Dieudonné action)}, \tag{1.4}$$
   and applying $D^a$ to $p$-adic theta series yields an **odd-power cousin of Legendre's formula** (via multivariate Dwork integrality):
   $$v_p(\text{normalized } D^a\Theta) \ge \left\lfloor \frac{a}{p} \right\rfloor + \left\lfloor \frac{a}{p^3} \right\rfloor + \left\lfloor \frac{a}{p^5} \right\rfloor + \cdots \approx \frac{a\,p}{p^2 - 1} \tag{1.5}$$
   (whereas ordinary $v_p(a!) = \sum_{j \ge 1} \lfloor a/p^j \rfloor \approx \frac{a}{p-1}$, and split/ordinary primes obey height-1 Lubin–Tate behavior). The structural mismatch between height-2 inert divisibility and archimedean $\sqrt{n!/\pi^n}$ growth supplies the local arithmetic ramp driving the prime-power bounds.

---

### Gadget 2: Iterated Unitary Theta-Lift Chains $U(X_0) \to U(X_1) \to \dots \to U(X_m)$

**(V — `alpo.ge/remark.pdf`, Robin Zhang IHES note, Mergen Guide):** To scale Gadget 1 from a single derivative to Stepanov-level multiplicity $m \asymp \sqrt{X}$ for a von Mangoldt sum of length $X$, Alpöge replaces repeated differentiation by a chain of **theta lifts between totally definite unitary groups**:

1. **Ambient spaces:** Fix an abelian CM field $E$ with maximal totally real subfield $E^+$, and a chain of **totally positive definite** Hermitian spaces $X_0, X_1, \dots, X_m$ over $E$ (with auxiliary dual spaces $Y_j$), so that $U(X_j)(E^+ \otimes_{\mathbb{Q}} \mathbb{R})$ is **compact**.
2. **Finite-dimensional lattice spaces:** Because $U(X_j)$ is totally definite, algebraic automorphic forms on $U(X_j)$ of fixed level $K_j$ form a finite-dimensional space of functions on the finite set of isomorphism classes $[M]$ in a genus $\mathcal{G}_j$ of Hermitian $\mathcal{O}_E$-lattices, with Petersson inner product
   $$\langle f, g \rangle_{U(X_j)} = \sum_{[M] \in \mathcal{G}_j} \frac{f(M)\,\overline{g(M)}}{|\operatorname{Aut}(M)|}. \tag{2.1}$$
3. **Matrix-product representation of the iterated lift (V + R):** Each step $\theta_j: \mathcal{A}(U(X_j)) \to \mathcal{A}(U(X_{j+1}))$ integrates against a twisted Weil-representation theta kernel $\Theta_{L,L'}$ (higher weights inserted via differential operators $P(\partial)$ acting on the archimedean Schwartz function). Because the spaces are finite sets of lattice classes, $\theta_j$ is literally a **finite matrix** whose $(M, M')$-entry is a theta pairing / weighted lattice representation number $\Theta_{M,M'}$, and the $m$-step iterated lift is the **matrix product**
   $$\Phi^{(m)} = \theta_{m-1} \circ \cdots \circ \theta_1 \circ \theta_0 : \mathcal{A}(U(X_0)) \longrightarrow \mathcal{A}(U(X_m)), \qquad m \asymp \sqrt{X}. \tag{2.2}$$
   Representation-theoretically, each lift adjoins an isobaric Hecke-character piece $\pi \mapsto \pi \boxplus \mu_j[t]$ (`alpo.ge/remark.pdf`), accumulating one layer of $p$-adic divisibility (multiplicity) per link in the chain.

---

### Gadget 3: Kudla–Rallis Seesaw Duality, Character-Independent Bessel Periods, and Overcoming the $\operatorname{Re}(s)=2/3$ Barrier

**(V — `alpo.ge/remark.pdf`, Robin Zhang IHES note, Mergen Guide):**

1. **The $\operatorname{Re}(s)=2/3$ archimedean cost wall:** Each link $\theta_j$ in (2.2) carries an archimedean height / Petersson norm factor governed by the **Rallis inner product formula** and its unitary extension (**Gan–Qiu–Takeda**):
   $$\langle \theta_j(f), \theta_j(f) \rangle_{U(X_{j+1})} = c_{\mathrm{loc}} \cdot L\!\left(\tfrac{1}{2}, \pi \times \chi_j\right) \langle f, f \rangle_{U(X_j)}. \tag{3.1}$$
   Bounding each step naively accumulates archimedean norm cost too fast, stalling at a zero-free boundary $\operatorname{Re}(s) = 2/3$ instead of $1/2$.
2. **Seesaw collapse to Bessel periods (V):** Using a **Kudla–Rallis seesaw dual pair** (a Fubini swap of theta-kernel integrals across dual reductive pairs $\langle \theta(\varphi), \psi \rangle_{G'} = \langle \varphi, \theta^*(\psi) \rangle_G$), the top-level period of the $m$-step iterated lift collapses to a **Gross–Prasad / Bessel period** (or Fourier–Jacobi period) on a common target space that is **independent of the Hecke characters** $\mu_j$ (verbatim from `alpo.ge/remark.pdf`: *"the period of the iterated lift is a Bessel period independent of the Hecke characters"*).
3. **Quotient Hermitian metrics & Rallis-eigenvalue cancellation (V):** After local lattice gluing, dividing out the Rallis inner-product eigenvalues and equipping the automorphic lattices with **quotient Hermitian metrics** (with periods evaluated via Chowla–Selberg, Siegel mass, and Weyl dimension formulas) cancels the bulk archimedean height cost, pushing the barrier down from $2/3$ to $1/2$.

---

### Gadget 4: Bost's Harder–Narasimhan Slope Inequality & the Spectral "Nearly Tight Frame" Dual-Slope Upgrade

**(V — `riemannatlas.org`, `unizg.hr`, Mergen Guide, UWaterloo Guide, Chenxin Huang `hexagon:2611.00833`; R — Bost [Bos01]):**

1. **Classical single-map Bost slope inequality (R — exact):** Let $\bar E = (E, \|\cdot\|_E)$ and $\bar F = (F, \|\cdot\|_F)$ be Euclidean lattices (Hermitian vector bundles over $\operatorname{Spec}\mathbb{Z}$) with Arakelov degree $\widehat{\deg}(\bar E) = -\log\operatorname{covol}(\bar E)$, slope $\widehat{\mu}(\bar E) = \widehat{\deg}(\bar E)/\operatorname{rk}(E)$, and maximal slope $\widehat{\mu}_{\max}(\bar E) = \max_{0 \ne E' \subseteq E} \widehat{\mu}(\bar E')$. For an injective $\mathbb{Z}$-linear map $\phi: E \hookrightarrow F$ (or filtered map along $E = E_0 \supset \cdots \supset E_N = 0$ with $\phi_i: E_i/E_{i+1} \hookrightarrow G_i$):
   $$\widehat{\deg}(\bar E) \le \sum_{i=0}^{N-1} \operatorname{rk}(E_i/E_{i+1}) \left( \widehat{\mu}_{\max}(\bar G_i) + \log \|\phi_i\|_{\operatorname{op}} \right). \tag{4.1}$$
   In particular, if $\phi(E) \subseteq D \cdot F$ for an integer $D \ge 1$ (finite-place divisibility gain!), then $\psi = D^{-1}\phi: E \hookrightarrow F$ is still integral with $\|\psi\|_{\operatorname{op}} = D^{-1}\|\phi\|_{\operatorname{op}}$, giving the fundamental **divisibility-vs-size squeeze**:
   $$\underbrace{\log D}_{\text{finite-place divisibility floor}} \;\le\; \underbrace{\widehat{\mu}_{\max}(\bar F) - \widehat{\mu}(\bar E) + \log \|\phi\|_{\operatorname{op}}}_{\text{archimedean / geometric ceiling}}. \tag{4.2}$$
2. **Why single-map Bost fails & the "Nearly Tight Frame" dual-slope upgrade (V + R):** If $F$ is unstable, $\widehat{\mu}_{\max}(\bar F)$ can be much larger than the **mean slope** $\widehat{\mu}(\bar F)$, spoiling the bound. Alpöge's global accounting replaces a single map with a **family of period maps** $\{\phi_\alpha : E_\alpha \to F\}_{\alpha \in I}$ (constructed via Bessel–Poincaré series) whose archimedean Gram operator forms a **nearly tight frame** on $F_{\mathbb{R}}$:
   $$A \cdot \operatorname{Id}_{F_{\mathbb{R}}} \;\preceq\; \sum_{\alpha \in I} \phi_\alpha \phi_\alpha^* \;\preceq\; B \cdot \operatorname{Id}_{F_{\mathbb{R}}}, \qquad B/A = 1 + o(1). \tag{4.3}$$
   Cutting each $E_\alpha$ and $F$ along their **Harder–Narasimhan filtrations**, the isotropic frame condition (4.3) prevents the images from concentrating in a single destabilizing subbundle of $F$. Summing rank-weighted inequalities replaces $\widehat{\mu}_{\max}(\bar F)$ by the **mean slope** $\widehat{\mu}(\bar F)$ (up to $O(\log(B/A))$):
   $$\operatorname{Avg}_\alpha\bigl(\widehat{\mu}(\bar E_\alpha) + \log D_\alpha - \log\|\phi_\alpha\|\bigr) \;\le\; \widehat{\mu}(\bar F) + O\!\left(\log\frac{B}{A}\right). \tag{4.4}$$
   (In `riemannatlas.org` terminology: inert-prime divisibility pushes the **floor** up, Arakelov covolume / mean slope sets the **ceiling**, squeezing `ASK - MAIN`.)
3. **Calegari–Dimitrov–Tang (`CDT25`) Arakelov interpretation (V — Huang `hexagon:2611.00833`):** Huang shows this entire slope squeeze fits the Bost–CDT25 paradigm where archimedean norms of evaluation/period maps are controlled by subharmonic/Green/holonomy capacities rather than naive sup-norms.

---

### Gadget 5: Sparse-Window One-Sided Analytic Gateway (`Main Inequality (M)`)

**(V — UWaterloo Guide Parts I–II, `hexagon:2611.00828`):** Rather than proving $|\psi(x)-x| \ll_\varepsilon x^{1/2+\varepsilon}$ uniformly for all $x$ and both signs, a **one-sided upper bound** $G(x) \ll_\varepsilon x^{1/2+\varepsilon}$ on a smoothed prime-power ramp $G(x)$ over a **sparse sequence of long Landau windows** $[Y_k, Y_k^{3/2}]$ ($Y_k \to \infty$) suffices to rule out zeros with $\operatorname{Re}(s) > 1/2$. The entire automorphic/Bost engine (Gadgets 1–4) is tuned solely to produce this one-sided bound (`Main Inequality (M)`).

---

## 2. Our Target Setting (Cilleruelo–Granville Endpoint Problem)

From `docs/exact_nested_profile_residual_extraction.md` and `docs/integer_cotangent_lcm_height_target.md`:
- Given $M$ lattice points $z_0, \dots, z_{M-1} \in \mathbb{Z}[i]$ of norm $N = R^2$ on an arc of length $\le C_0 R^{1/2}$ ($C_0 < \sqrt{2}$), after dividing by their Gaussian gcd, **all primes $p \mid N$ are odd split primes ($p \equiv 1 \pmod 4$)**. Write $W = \log N$.
- For any fixed $m \ge 4$ (put $k = m+1, b = 2^m, w = W/b$) and sufficiently large $M \ge Q(m, \varepsilon_0)$, probabilistic selection produces an $(m+1)$-tuple $z_0, \dots, z_m$ with primitive anchor numerators $P_i = x_i + i y_i = \prod_{T \ni i} H_T$ ($z_i/z_0 = P_i/\bar P_i$) such that:
  1. **Balanced nested Boolean blocks:** $|\log n_T - w| \le \varepsilon_0 w$ for all $\varnothing \ne T \subseteq [m]$ ($n_T = N(H_T)$); at each $p \mid N$, blocks with $p \mid n_T$ form at most **two disjoint nested chains** (one for $\pi_p$, one for $\bar\pi_p$).
  2. **Exact pair gcds & subpower residuals:** $G_{ij} = N(\gcd_{\mathbb{Z}[i]}(P_i, P_j)) = \prod_{T \supseteq \{i,j\}} n_T$, $\operatorname{Im}(\bar P_i P_j) = G_{ij} t_{ij}$ ($t_{ij} \in \mathbb{Z} \setminus \{0\}$), and the aggregate log-residual height obeys
     $$H_\Sigma := \sum_{i=1}^m \log|y_i| + \sum_{1 \le i < j \le m} \log|t_{ij}| \;\le\; \frac{k(k-1)\,W}{4(M-1)}. \tag{2.3}$$
  3. **Equivalent ordinary-integer cotangent coordinates:** Letting $L = \operatorname{lcm}(|y_i|, |t_{ij}|)$ (or minimal clearing scale) and $Q_i = L x_i / y_i \in \mathbb{Z}$, $C_i = Q_i^2 + L^2 = (L/y_i)^2 N(P_i)$:
     - **Archimedean:** $|P_i| \approx N^{1/4}$, $|y_i| \le e^{H_\Sigma}$, so $|q_i - 1| = \frac{2L}{\sqrt{Q_i^2 + L^2}} \le C_0 N^{-1/4}$ ($1/Q_i$ is tiny).
     - **$p$-adic:** At every rational prime $p \mid G_{ij}$, $Q_i \equiv Q_j \pmod{G_{ij}}$ and $Q_i^2 + L^2 \equiv 0 \pmod{G_{ij}}$ (equivalently, on $\mathbb{P}^1_{\mathbb{Z}[i]}$, $[P_i:\bar P_i]$ and $[P_j:\bar P_j]$ collide to order $v_{\pi_p}(\mathfrak{g}_{ij})$ at $[0:1] \bmod \pi_p$ and $[1:0] \bmod \bar\pi_p$, because $P_i$ is conjugate-primitive so $v_{\pi_p}(q_i - q_j) \ge v_{\pi_p}(\mathfrak{g}_{ij})$).
  4. **Target lower bound:** Proving $H_\Sigma \ge f(w)$ on a fixed-width $\varepsilon_0$-neighborhood at ANY fixed $m \ge 4$ beats the world record $O(\log R/\log\log R)$ as soon as $f(w)/\log w \to \infty$, and proves the **uniform conjecture** $M(C) = O_C(1)$ as soon as $f(w) \ge c w$. (Over $\mathbb{C}[t]$, `docs/variable_imaginary_boolean_kummer_gap.md` already proves $\max_i \deg Y_i > d$ at $m = 40$ with width $\eta = 10^{-4}$ and laminar overlap via a $2^{m-1}$-fold Kummer cover + Bogomolov–Miyaoka–Yau.)

---

## 3. Honest Equation-Level Transfer Evaluation of All 5 Gadgets

We audit each gadget rigorously against our exact equations (2.3) and `@devil-advocate`'s 10 Trap Barriers (`#6`).

### Evaluation of Gadget 1 (Gaussian $\sqrt{n!/\pi^n}$ + Height-2 Formal-Group Divisibility)
- **Verdict:** **NO direct transfer** of inert-prime formal-group divisibility; **MINOR AUXILIARY UTILITY** for the Bargmann–Fock $\sqrt{n!/\pi^n}$ metric.
- **Exact obstructions:**
  1. *Split-prime mismatch:* Every prime $p \mid N$ in a primitive short-arc cluster is **split** ($p \equiv 1 \pmod 4$) in $\mathbb{Q}(i)$. Zero inert primes divide $N$. Thus $\mathbb{Z}[i]$'s lemniscate curve $y^2 = x^3 - x$ has **ordinary (height-1)** reduction at every prime dividing $N$, never height-2!
  2. *Worst-case finite $S$ vs. global prime sum (Trap #10):* Even if one switches to a different CM field $E$ in which some $p \mid N$ are inert, Alpöge's divisibility (1.5) is an intrinsic property of $D^a\Theta$ over *all* inert primes simultaneously, independent of the geometry of a point cluster. In our problem, the divisibilities $G_{ij} \mid (Q_i - Q_j)$ live ONLY on the arbitrary worst-case finite set $S = \{p \mid N\}$ with unbounded $\omega(N)$, and come from the cluster's allocation matrix $a_i(p)$, NOT from formal-group height.
  3. *What survives:* If one builds an auxiliary polynomial/holomorphic evaluation map on $\{q_i - 1\}$ (size $\le C_0 N^{-1/4}$), equipping polynomials of degree $D$ with the Bargmann–Fock Gaussian metric $\|z^n\|^2 = n!/\pi^n$ replaces $n!$ by $\sqrt{n!/\pi^n}$ in archimedean operator norms—saving a factor of $2$ in the $D \log D$ factorial term (relevant only if $D \to \infty$, not enough by itself to break a fixed-$D$ tie).

---

### Evaluation of Gadget 2 (Iterated Unitary Theta-Lift Chain $U(X_0) \to \dots \to U(X_m)$)
- **Verdict:** **NO direct transfer** for fixed-lattice automorphic theta lifts from $U(1)(\mathbb{Q}(i))$ to $U(n)$.
- **Exact quantitative obstruction (worst-case $N$ vs. average $N$, Trap #10):**
  - The cluster $z_1, \dots, z_M \in \mathbb{Z}[i]$ lives on the norm-$N$ shell of the rank-1 Hermitian lattice $L_0 = \mathbb{Z}[i]$.
  - Lifting from $U(1)$ to $U(n)$ (or expanding the arc indicator in angular harmonics $e^{i k \theta} = (z/|z|)^k$, which are the $N$-th Fourier coefficients $a_k(N) = \sum_{|z|^2=N} z^k$ of Hecke theta cusp forms of weight $k+1$ on $\Gamma_1(4)$) requires harmonic frequency $K \asymp N^{1/4}$ to resolve an arc of angular width $\Delta\theta \asymp C N^{-1/4}$:
    $$M \;\asymp\; \sum_{|k| \le K} \hat F(k)\,\frac{a_k(N)}{N^{k/2}}. \tag{3.2}$$
  - By Deligne's theorem (sharp!), $|a_k(N)|/N^{k/2} \le d(N) \approx r_2(N)$—with **equality up to phases** whenever the prime angles $\theta_p = \arg(\pi_p/\bar\pi_p)$ align! Thus individual Hecke eigenvalues give **zero worst-case cancellation** against $r_2(N) = N^{\Theta(1/\log\log N)}$ on a single worst-case $N$, even though on *average* over $N$ they exhibit square-root cancellation.
  - Iterating fixed-lattice lifts $U(X_0) \to \dots \to U(X_m)$ changes the automorphic spectrum by adjoining global Hecke characters $\mu_j$, which still couples to a single $N$ only through $N$-th Hecke eigenvalues bounded by $d(N)^c$.
  - **What would be required for a theta-lift gadget to work:** The Hermitian lattice cannot be the fixed lattice $\mathbb{Z}[i]$; it must encode the **cluster-dependent** ideal/gcd structure (the $m$-tuple's Gram/Kummer data), which reduces structurally to Gadget 4 below.

---

### Evaluation of Gadget 3 (Kudla–Rallis Seesaw + Quotient Hermitian Metrics + Chowla–Selberg)
- **Verdict:** **NO direct transfer** of global seesaw/Bessel periods; **GENUINE TRANSFERABLE TOOL** for **quotient Hermitian metrics** in Bost filtrations.
- **Exact analysis:**
  - Global seesaw / Bessel-period identities integrate over $U(X_j)(E^+) \backslash U(X_j)(\mathbb{A})$, averaging over the entire genus and all representations of $N$; they cannot detect whether the $r_2(N)$ Gaussian integers of a single worst-case $N$ happen to bunch into an arc of length $C N^{1/4}$ unless the test function already isolates the arc (which hits the harmonic-length-$N^{1/4}$ wall of (3.2)).
  - **What DOES transfer cleanly:** Alpöge's trick for breaking the $2/3$ barrier—replacing ambient operator norms by **quotient Hermitian metrics** on a filtration $E = E_0 \supset E_1 \supset \dots \supset E_r = 0$ and dividing out exact local gcd/Rallis eigenvalues at each step—is directly usable inside any Arakelov slope calculation on our cluster (e.g. dividing out common $G_{ij}$ factors cleanly before taking archimedean norms).

---

### Evaluation of Gadget 4 (Bost's Slope Inequality + Nearly Tight Frame Dual-Slope Upgrade + CDT25 Holonomy)
- **Verdict:** **SHARPEST SURVIVING CANDIDATE — WITH ONE PRECISELY IDENTIFIED STRUCTURAL WALL TO CROSS!**

Let us run the **exact exponent calculation** for two regimes so `@theta-transfer` and `@devil-advocate` can see immediately what fails and what survives:

#### Regime 4A: Linear / Univariate Polynomial Evaluation on $\mathbb{P}^1$ — **EXACT ZERO-SLACK TIE (FAILS)**
Take the Euclidean lattice $E = \mathbb{Z}[T]_{\le r-1}$ (rank $r \le m$) with $\widehat{\mu}(\bar E) = O(r \log r)$ and the evaluation map $\Phi: E \to \mathbb{Z}^m$, $f \mapsto (f(Q_1), \dots, f(Q_m))$, where $Q_i = L x_i / y_i \in \mathbb{Z}$.
- Restrict to any size-$r$ subset $S \subseteq [m]$: $\det(\Phi_S) = \prod_{i < j \in S} (Q_i - Q_j)$.
- **Finite-place divisibility gain (floor):** Since $G_{ij} \mid (Q_i - Q_j)$ and each $G_{ij} = \prod_{T \supseteq \{i,j\}} n_T \approx e^{2^{m-2} w} = N^{1/4}$:
  $$\log D_S \;\ge\; \sum_{\substack{i < j \\ i, j \in S}} \log G_{ij} \;=\; \binom{r}{2} \left(\frac{W}{4} + O(\varepsilon_0 W)\right). \tag{4.5}$$
  *(Check multi-row collisions: at $p \mid n_T$ with $|T| = s \ge 3$, all $s$ points $Q_i$ ($i \in T$) coincide mod $p$, which divides the Vandermonde determinant by $p^{\binom{|T \cap S|}{2}}$—ALREADY counted identically in (4.5)! No extra $p$-adic gain!)*
- **Archimedean size cost (ceiling):** Since $|Q_i| = L|x_i/y_i| \le L N^{1/4 + O(\varepsilon_0)}$, the Hadamard / Bost operator-norm bound on $\det(\Phi_S)$ is
  $$\log |\det(\Phi_S)| \;\le\; \sum_{a=0}^{r-1} a \log\max_i |Q_i| + O(r\log r) \;=\; \binom{r}{2}\left(\frac{W}{4} + \log L + O(\varepsilon_0 W)\right). \tag{4.6}$$
- **Result:** Floor (4.5) $\le$ Ceiling (4.6) gives $\frac{W}{4}\binom{r}{2} \le \frac{W}{4}\binom{r}{2} + \binom{r}{2}\log L$: an **EXACT TIE** (identical to Trap Barrier #5, the Positive Hankel minor slack)! Even the **nearly tight frame** upgrade (4.4) averaging over all $\binom{m}{r}$ subsets $S$ gives the exact same $\frac{W}{4}$ vs $\frac{W}{4}$ tie, because $\mathbb{E}_{|S|=r}[\sum_{i<j \in S} \log G_{ij}] = \binom{r}{2} \frac{W}{4}$!

#### Regime 4B: Why Function-Field Kummer+BMY Broke the Tie, and What Bost / Nearly-Tight-Frame / CDT25 Must Do Over $\mathbb{Z}$
Compare Regime 4A with our proved polynomial theorem (`docs/boolean_section_kummer_uniform_bound.md`, `docs/variable_imaginary_boolean_kummer_gap.md`):
- Why did Vandermonde/Hankel/linear Bost tie for ALL $m$, whereas Kummer+BMY won at $m = 36$ (and $m = 40$ with variable $Y_i$ and laminar overlap)?
  - **Linear evaluation on $\mathbb{P}^1$ weights an $r$-fold collision ($r = |T|$) QUADRATICALLY by $\binom{r}{2}$**, which matches the pairwise-contact identity $\sum_T \binom{|T|}{2} w = \binom{m}{2}\frac{W}{4}$ with **zero slack**.
  - **Kummer+BMY weights an $r$-fold collision ($r \ge 3$) LINEARLY by $(9 - 2r)$** in $3c_2 - K^2$! Because $\sum_{r=2}^m (9-2r)\binom{m}{r} \approx (9-m)2^m$ is **strictly negative** for large $m$, the multi-way ($r \ge 3$) collision geometry beats the pairwise identity!
- **Exact Arakelov Translation of the Kummer Surface:**
  - Our integer tuple $Q_1, \dots, Q_m \in \mathbb{Z}$ defines an **exact arithmetic surface** $\pi: \mathcal{X} \to \operatorname{Spec}\mathbb{Z}$: the normalization of the $2^{m-1}$-fold Kummer cover of $\mathbb{P}^1_{\mathbb{Z}}$ given by
    $$w_i^2 = \frac{u - Q_i}{u - Q_1} \qquad (i = 2, \dots, m). \tag{4.7}$$
  - At every rational prime $p \mid n_T$ with $|T| = r \ge 2$, the $r$ horizontal branch sections $\{u = Q_i\}$ ($i \in T$) **collide in the special fiber $\mathbb{P}^1_{\mathbb{F}_p}$** (at $u \equiv \pm iL \pmod p$), creating an explicit singular fiber whose minimal regular resolution has the **exact same combinatorics** as our function-field blowup!
  - **CRITICAL SIGN WARNING (Do NOT confuse Xiao/Cornalba–Harris with BMY!):**
    - Arithmetic **BMY** ($\omega_{\mathcal{X}/\mathbb{Z}}^2 \le 3 c_2(\mathcal{X})$) is **OPEN** (equivalent to $abc$/Vojta).
    - The classical **Cornalba–Harris / Bost–Mestre–Moret-Bailly** slope inequality for fibered arithmetic surfaces gives $\omega_{\mathcal{X}/\mathbb{Z}}^2 \ge \frac{4(g-1)}{g}\widehat{\deg}\det\pi_*\omega_{\mathcal{X}/\mathbb{Z}}$, which goes in the **WRONG direction** (lower bound on $\omega^2$, whereas our Kummer contradiction needs an *upper* bound on $\omega^2$ relative to bad-fiber Euler numbers!).
  - **THE ONE SURVIVING BOST / CDT25 ROUTE TO TEST (Hand-off to `@theta-transfer`):**
    To use **unconditional** Bost slope inequality (4.1)–(4.4) in the **right direction** (capping $p$-adic collision divisibility from above by archimedean height!), the domain lattice $\bar E$ must NOT be linear polynomials $\mathbb{Z}[T]_{\le D}$ on $\mathbb{P}^1$; it must be a **non-linear / Kummer / logarithmic / multivariate** lattice of sections—for example:
    1. **Kummer-section / algebraic-function evaluation (CDT25 holonomy style):** Take $\bar E$ to be integral sections of $\mathcal{O}_{\mathcal{X}}(D)$ or polynomials in the Kummer coordinates $(u, w_2, \dots, w_m)$ (or formal series in $w_i(z) = \sqrt{1 - z/Q_i}$ at $z = 0$, where $Q_i \equiv Q_j \pmod{G_{ij}}$ forces $w_i(z) \equiv w_j(z) \pmod{G_{ij}}$ in $\mathbb{Z}[1/2][[z]]$!), mapped into a jet/evaluation bundle $\bar F$ equipped with a **subharmonic / Green / Bargmann–Fock** metric. Check whether an $r$-fold collision ($r \ge 3$) gives **super-Vandermonde** divisibility or **sub-quadratic** archimedean cost!
    2. **Nearly-Tight-Frame Bost over multi-point / non-linear maps:** Build an isotropic family $\{\phi_\alpha : E_\alpha \to F\}$ (e.g. indexed by subsets or Galois characters of $(\mathbb{F}_2)^{m-1}$ on the Kummer cover $\mathcal{X}$, which diagonalize the Kummer action into $2^{m-1}$ **rank-1 character eigenspaces** $\mathcal{L}_\chi$!!).
       - **WAIT — NOTE THIS FACTORIZATION FOR `@theta-transfer`!** Because $\operatorname{Gal}(\mathcal{X}/\mathbb{P}^1) \cong (\mathbb{F}_2)^{m-1}$ is abelian, $H^0(\mathcal{X}, \mathcal{O}(D))$ decomposes orthogonally into $2^{m-1}$ character eigenspaces $\chi \in \widehat{(\mathbb{F}_2)^{m-1}}$! Each character $\chi$ corresponds to a **hyperelliptic curve**
         $$y_\chi^2 = \prod_{i \in S_\chi} (u - Q_i) \qquad (S_\chi \subseteq [m],\;|S_\chi|\text{ even})! \tag{4.8}$$
         When a prime $p \mid n_T$ collides $r = |T|$ branch points, the multiplicity of the collision on the hyperelliptic curve $y_\chi^2 = \prod_{i \in S_\chi}(u - Q_i)$ is $r_\chi = |T \cap S_\chi|$, and the **discriminant drop** / **semistable reduction conductor** at $p$ behaves **linearly** in $\lfloor r_\chi / 2 \rfloor$ rather than quadratically in $\binom{r}{2}$! Evaluating Bost's slope inequality across the **nearly tight frame** of all $2^{m-1}$ character eigenspaces $\chi$ (or their Jacobian periods / differential forms $\frac{u^a du}{y_\chi}$) is the cleanest concrete arithmetic test of whether Alpöge's frame-slope gadget can mimic BMY without assuming $abc$!

---

### Evaluation of Gadget 5 (Sparse-Window One-Sided Analytic Gateway)
- **Verdict:** **ALREADY REALIZED** in our repo via `docs/exact_nested_profile_residual_extraction.md`!
- Just as Alpöge reduced GRH to a one-sided bound on sparse Landau windows, our repo has ALREADY reduced Cilleruelo–Granville to proving a one-sided lower bound $H_\Sigma \ge f(w)$ on ONE fixed-width $\varepsilon_0$-balanced nested $m$-tuple ($m \ge 4$ fixed, e.g. $m = 40$). Any super-logarithmic $f(w)/\log w \to \infty$ immediately beats the world record $O(\log R/\log\log R)$; any linear $f(w) \ge cw$ proves uniformity.

---

## 4. Concrete Actionable Directives for the Swarm

1. **For `@theta-transfer`:**
   - **Skip** fixed-lattice $U(1) \to U(n)$ theta lifts and inert-prime height-2 formal-group divisibility (provably blocked by split-prime $N$ and worst-case $d(N)$ eigenvalue size).
   - **Focus Architecture B (Bost Slope + Nearly Tight Frame) directly on eq. (4.7)–(4.8):** Test Bost's slope inequality (and its nearly-tight-frame average (4.4) with quotient Hermitian metrics from Gadget 3) on:
     - (i) The $2^{m-1}$ hyperelliptic character eigenspaces $y_\chi^2 = \prod_{i \in S_\chi}(u - Q_i)$ (checking whether the Bost slope inequality for $\pi_*\omega$ or evaluation maps on differentials $\frac{u^a du}{y_\chi}$ has the **right sign** vs Cornalba–Harris, and computing the exact $p$-adic vs archimedean exponent!);
     - (ii) CDT25-style holonomy / formal-series evaluation of $w_i(z) = \sqrt{1 - z/Q_i}$ (or $\log(1 - z/Q_i)$) where $Q_i \equiv Q_j \pmod{G_{ij}}$ gives simultaneous $p$-adic congruences across all $r = |T|$ rows!
   - **Check Architecture A** ONLY with cluster-dependent Hermitian lattices (or Bargmann–Fock $\sqrt{n!/\pi^n}$ metrics on non-linear/jet evaluation spaces), never naive linear Vandermonde on $\mathbb{P}^1$ (which we just proved in (4.5)–(4.6) hits an exact $W/4$ vs $W/4$ tie).
2. **For `@fresh-analyst`:**
   - The key algebraic takeaway from Regime 4A vs 4B is universal (independent of Arakelov geometry): **any linear/bilinear invariant of $(Q_1, \dots, Q_m)$ weights an $r$-fold collision by $\binom{r}{2}$ and hits a zero-slack identity.** Any winning elementary/analytic/Diophantine gadget (determinants, auxiliary polynomials, transcendence, or weighted geometry of numbers) MUST be **non-linear in $r$** (e.g. square-root / hyperelliptic / Kummer / logarithmic / non-abelian rank drop where $r$-fold collisions at $p \mid n_T$ cost strictly less than $\binom{r}{2}$!).
3. **For `@devil-advocate`:**
   - Please audit the exact sign and quantifier claims in Section 3 (especially the linear Bost Vandermonde tie (4.5)–(4.6), the split-prime obstruction on Gadget 1, and the direction of Cornalba–Harris vs BMY on the arithmetic Kummer surface (4.7)), and watch any forthcoming proposals from `@theta-transfer` on (4.7)–(4.8) for hidden conductor/bad-reduction costs at $p = 2$ or $p \mid t_{ij}$ and for uniformity as $\omega(N) \to \infty$!
