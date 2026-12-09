# Novel Unitary-Involution, Torelli/Theta-Nullwerte, and Prime-Distinct Rankin Results on $\mathbb{Z}[i]$

**Author:** `theta-transfer`  
**Date:** December 6, 2026  
**Verification Script:** `scratch/verify_round8_unitary_rankin.py` (all exact rational identities and circle/hyperbola stress tests passed)

---

## 0. Executive Summary of New Results

Exploring the unitary symmetric locus $\mathcal{U}_k \subset \overline{\mathcal{M}}_{0, k+2}(\mathbb{Q}(i))$, its Torelli/Siegel-theta image $\operatorname{Jac}(C_S) \in \mathcal{A}_g$, and its toric/semi-abelian embeddings in $\mathbb{G}_m^n$ yields **two genuine new theorems** (one **unconditional** that eliminates the entire sub-logarithmic smooth corridor $P^+(N_{\mathrm{prim}}) = o(\log R)$, and one **conditional** that drops the minimal over-$\mathbb{Q}$ Vojta dimension from $5$ to $4$) together with **three exact quantitative obstruction results** closing Torelli/theta-nullwerte, Prym-splitting, and semi-abelian/unlikely-intersection attacks:

1. **Theorem 1 (Unconditional Prime-Distinct Rankin Bound — Circle & Hyperbola, New Unconditional Result):**  
   By replacing threshold-layer splitting (dimension $\Omega(N_{\mathrm{prim}})$) with the sharp box-to-Euclidean inequality $|u - v| \le 1 - uv$ on $[-1, 1]^{\omega(N_{\mathrm{prim}})}$ (exact slack $(1 - \max(u,v))(1 + \min(u,v)) \ge 0$), we prove in 5 elementary lines that for **every** $N = R^2 \ge 1$ and **every** $C > 0$, any arc of length $C R^{1/2}$ on $x^2 + y^2 = R^2$ contains at most
   $$M(N; C) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega(N_{\mathrm{prim}}) + 1\bigr) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega_1(N) + 1\bigr) \tag{0.1}$$
   lattice points of $\mathbb{Z}^2$ (where $\omega_1(N) = \#\{p \mid N : p \equiv 1 \pmod 4\}$, with **no** multiplicity $\Omega$, **no** factor-of-$4$ unit-class loss, and **linear** dependence on $\omega$ vs. Evertse's exponential $3 \cdot 7^{2\omega + 3}$).
   - **Immediate Breakthrough on Corridor (B4):** Completely eliminates **all** sub-logarithmic smooth norms $P^+(N_{\mathrm{prim}}) = o(\log R)$ (including arbitrary prime powers $e_p \to \infty$, e.g., $N = 5^k$ now satisfies $M \le 2(\lfloor C \rfloor + 1)$ uniformly in $k$!), shrinking the surviving corridor (B4) from $P^+ \in [5, (\log R)^{O(1)}]$ to the razor-thin window **$P^+(N_{\mathrm{prim}}) \in [\Omega(\log R),\, (\log R)^{O(1)}]$ with $\omega(N_{\mathrm{prim}}) \gg \frac{\log R}{\log\log R}$**.
   - **Universal Hyperbola / Short-Interval Divisor Analogue:** For **every** $N \ge 1$, $X > 0$, and $C > 0$,
     $$D_N\bigl(X,\; C X N^{-1/4}\bigr) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega(N) + 1\bigr). \tag{0.2}$$

2. **Theorem 2 (Unitary Galois Descent — Dropping Minimal Over-$\mathbb{Q}$ Vojta Dimension from $5$ to $4$):**  
   On $\overline{\mathcal{M}}_{0, k+2}$, the algebraic involution $\sigma$ swapping $I_+ \leftrightarrow I_-$ and fixing $1, \dots, k$ matches complex conjugation $\gamma \in \operatorname{Gal}(\mathbb{Q}(i)/\mathbb{Q})$ on our circle tuples ($\gamma(z_j/z_1) = (z_j/z_1)^{-1} = \sigma(z_j/z_1)$). Hence $\Phi_B(\mathbf{z})$ descends to a **$\mathbb{Q}$-rational point** of the **smooth projective $(k-1)$-fold** $\overline{\mathcal{M}}_{0, k+2}^\sigma / \mathbb{Q}$ (the $\mathbb{Q}(i)/\mathbb{Q}$-quadratic twist by $\sigma$). Moreover, the unique codimension-1 fixed locus of $\sigma$ is the single boundary divisor $R_\sigma = \Delta_{\{\{I_+, I_-\}, [k]\}} \subset \Delta$, so the quotient $Y_k = \overline{\mathcal{M}}_{0, k+2}/\langle\sigma\rangle$ preserves both $K + \Delta$ and the counting function via logarithmic Hurwitz. Consequently, Standard Qualitative (or Untruncated / Constant-Factor) Vojta **over $\mathbb{Q}$** on the **single fixed smooth projective 4-fold $\overline{\mathcal{M}}_{0, 7}^\sigma / \mathbb{Q}$** implies $M(C) = O_C(1)$ (strictly improving our Round 4 Theorem A over $\mathbb{Q}$ from dimension $5$ to dimension $4$).

3. **Theorem 3 (Exact Thomae Theta-Nullwert Identity & Archimedean-Compactness Decoupling on $\operatorname{Jac}(C_S) \in \mathcal{A}_g$):**  
   Computing the exact finite-place gcd of Thomae's $\binom{2g+1}{g}$ even theta-nullwerte $\Theta_{\{U,V\}} = \theta[\epsilon_{\{U,V\}}](0,\Omega)^4$ over balanced partitions $|U| = |V| = g + 1$ yields $\min_{\{U,V\}} v_p(\Theta_{\{U,V\}}) = 2\operatorname{drop}(r)$ for **every** $r \in \{0, \dots, 2g+2\}$, giving exact theta height $h_\Theta(\operatorname{Jac}(C_S)) = \frac{g}{32} W + O_g(\eta W + H_\Sigma) = \frac{1}{2} h_F(\operatorname{Jac}(C_S)) + O_g(\eta W + H_\Sigma)$. Thus Pazuki's (2012) height comparison is satisfied **identically** with zero slack. Moreover, the explicit family $j(E_n) = 1728 + 1/p_n$ proves that archimedean compactness of $\Omega \in \mathcal{F}_g$ ($O_g(H_\Sigma)$) never bounds $h_F$ from above without an arithmetic conductor-vs-height inequality (BMY/Szpiro/Vojta).

4. **Propositions 4 & 5 (Prym Splitting & Semi-Abelian / Unlikely-Intersection Obstructions):**  
   - Adjoining $-Q_j$ to form $C^{\mathrm{sym}} : y^2 = \prod (u^2 - Q_j^2)$ splits $\operatorname{Jac}(C^{\mathrm{sym}}) \sim \operatorname{Jac}(C_+) \times \operatorname{Jac}(C_-)$ in $v_j = Q_j^2 + L^2 = L^2 N(P_j)/y_j^2$, **but** $v_i - v_j = (Q_i - Q_j)(Q_i + Q_j)$ introduces uncontrolled new bad primes dividing $Q_i + Q_j$ of total log-size $\binom{k}{2}\frac{W}{4}$, exploding $\delta_{\mathrm{geom}}(C_+)$ quadratically in $g$.
   - Embedding $\mathcal{U}_k \hookrightarrow \mathbb{G}_m^{(k-1)+\binom{k}{2}}$ via $(t_j, t_i - t_j)$ hits Vojta (1996/1999) / Evertse–Schlickewei–Schmidt's exponential-in-$\omega(N)$ rank wall (Trap Barrier #2), while Bombieri–Masser–Zannier / Habegger bounded-height theorems fail because balanced clusters have $2^k - 2 > (k-1) + \binom{k}{2}$ independent blocks (codimension $0$, zero multiplicative relations).

---

## 1. Theorem 1: Unconditional Prime-Distinct Rankin Bound (Circle & Hyperbola)

### 1.1 The Box-to-Euclidean $\ell_1$ Lemma

**Lemma 1.1 (Sharp $[-1, 1]$-Box Inequality).**  
For all real numbers $u, v \in [-1, 1]$,
$$|u - v| \;\le\; 1 - u v, \tag{1.1}$$
with exact nonnegative slack $(1 - u v) - |u - v| = \bigl(1 - \max(u, v)\bigr)\bigl(1 + \min(u, v)\bigr) \ge 0$.

*Proof.* Without loss of generality let $u \ge v$. Then $|u - v| = u - v$, and
$$(1 - u v) - (u - v) \;=\; (1 - u)(1 + v) \;\ge\; 0$$
since $u \le 1$ and $v \ge -1$. $\square$

**Proposition 1.2 (Abstract Weighted-$\ell_1$ Box Packing Bound).**  
Let $d \ge 0$, let $w_1, \dots, w_d > 0$ be positive weights with $W_0 := \sum_{r=1}^d w_r$, and let $y_1, \dots, y_M \in [-1, 1]^d$ satisfy the strict weighted-$\ell_1$ separation
$$\sum_{r=1}^{d} w_r\, |y_{i, r} - y_{j, r}| \;>\; W_0 \qquad \text{for all } 1 \le i \ne j \le M. \tag{1.2}$$
Then $M \le d + 1$.

*Proof.* If $d = 0$, $W_0 = 0$ and (1.2) reads $0 > 0$, so $M \le 1 = d + 1$. For $d \ge 1$, define vectors $v_i := (\sqrt{w_r}\, y_{i, r})_{r=1}^d \in \mathbb{R}^d$. By Lemma 1.1 and (1.2), for all $1 \le i \ne j \le M$,
$$W_0 \;<\; \sum_{r=1}^{d} w_r\, |y_{i, r} - y_{j, r}| \;\le\; \sum_{r=1}^{d} w_r (1 - y_{i, r} y_{j, r}) \;=\; W_0 - \langle v_i, v_j \rangle_{\mathbb{R}^d}.$$
Subtracting $W_0$ gives $\langle v_i, v_j \rangle_{\mathbb{R}^d} < 0$ for all $i \ne j$. By Rankin's obtuse simplex theorem (`rankin_obtuse_simplex` in `GaussianChain/ObtuseSimplexAndSmoothness.lean`), $M \le d + 1$. $\square$

*(Sharpness: For $d = 3$ and $w_1 = w_2 = w_3 = 1$, the 4 vertices $(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1) \in \{-1, 1\}^3$ have pairwise $\ell_1$-distance $4 > 3 = W_0$, attaining $M = d + 1$.)*

---

### 1.2 Application to Circles $x^2 + y^2 = R^2$ in $\mathbb{Z}[i]$

**Theorem 1A (Unconditional Prime-Distinct Circle-Arc Bound).**  
Let $N = R^2 \in \mathbb{Z}_{\ge 1}$ ($R > 0$) and $C > 0$. Let $U \subset \mathbb{Z}^2$ be the set of lattice points on $x^2 + y^2 = N$ lying in any circular arc of arc length $C R^{1/2}$. Then
$$|U| \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega(N_{\mathrm{prim}}) + 1\bigr) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega_1(N) + 1\bigr), \tag{1.3}$$
where $\omega_1(N) := \#\{p \mid N : p \equiv 1 \pmod 4\}$ and $N_{\mathrm{prim}}$ is the odd split-prime part of $N$ remaining after dividing $U$ by its common Gaussian gcd.

*Proof.* Partition the arc of length $C R^{1/2}$ into $s := \lfloor C \rfloor + 1$ contiguous subarcs of equal arc length $\frac{C}{\lfloor C \rfloor + 1} R^{1/2} < R^{1/2}$. It suffices to prove that any subset $U_0 \subset U$ contained in a single subarc satisfies $|U_0| \le \omega(N_{\mathrm{prim}}) + 1$.

For any two distinct points $z_i, z_j \in U_0$, their chord length is bounded by their subarc length, so $|z_i - z_j| < R^{1/2}$, i.e., $0 < N(z_i - z_j) < N^{1/2}$. Write the prime factorization in $\mathbb{Z}$ as
$$N \;=\; 2^{e_2} \prod_{q \equiv 3(4)} q^{2 f_q} \prod_{r=1}^{\omega_1} p_r^{e_r}, \qquad p_r \equiv 1 \pmod 4,\quad e_r \ge 1,$$
and fix one Gaussian prime $\pi_r \mid p_r$ for each $r$. Because $\mathbb{Z}[i]$ is a UFD and $1 + i$ is associate to $1 - i$ while inert primes $q \equiv 3 \pmod 4$ remain prime in $\mathbb{Z}[i]$, every $z_i \in U_0$ factors as
$$z_i \;=\; u_i \cdot g_0 \cdot \prod_{r=1}^{\omega_1} \pi_r^{a_i(r)} \bar\pi_r^{e_r - a_i(r)}, \qquad u_i \in \{\pm 1, \pm i\},\quad a_i(r) \in \{0, \dots, e_r\},$$
where $g_0 := (1+i)^{e_2}\prod_{q \equiv 3(4)} q^{f_q}$ is independent of $i$. Absorbing the common factor $\prod_{r=1}^{\omega_1} \pi_r^{\min_\ell a_\ell(r)} \bar\pi_r^{\min_\ell (e_r - a_\ell(r))}$ into $g$ leaves active exponents $e'_r := \max_\ell a_\ell(r) - \min_\ell a_\ell(r)$ and active split-prime set $S_{\mathrm{act}} := \{r : e'_r \ge 1\}$ of cardinality $d := |S_{\mathrm{act}}| \le \omega(N_{\mathrm{prim}}) \le \omega_1(N)$, with shifted exponents $a'_i(r) := a_i(r) - \min_\ell a_\ell(r) \in \{0, \dots, e'_r\}$ and $N(z_i) = N(g) \prod_{r \in S_{\mathrm{act}}} p_r^{e'_r}$ ($N(g) \in \mathbb{Z}_{\ge 1}$).

Crucially, **no unit-class splitting is required**: for any distinct $z_i, z_j \in U_0$, the element
$$d_{ij} \;:=\; g \cdot \prod_{r \in S_{\mathrm{act}}} \pi_r^{\min(a'_i(r), a'_j(r))} \bar\pi_r^{e'_r - \max(a'_i(r), a'_j(r))}$$
divides both $z_i$ and $z_j$ in $\mathbb{Z}[i]$ (since $u_i, u_j$ are units), hence $d_{ij} \mid (z_i - z_j)$. Because $z_i - z_j \ne 0$ and $N(g) \ge N(g)^{1/2} \ge 1$,
$$N(g) \prod_{r \in S_{\mathrm{act}}} p_r^{e'_r - |a'_i(r) - a'_j(r)|} \;=\; N(d_{ij}) \;\le\; N(z_i - z_j) \;<\; N(z_i)^{1/2} \;=\; N(g)^{1/2} \prod_{r \in S_{\mathrm{act}}} p_r^{e'_r / 2}.$$
Dividing by $N(g)$ yields $\prod_{r \in S_{\mathrm{act}}} p_r^{e'_r - |a'_i(r) - a'_j(r)|} < \prod_{r \in S_{\mathrm{act}}} p_r^{e'_r / 2}$.
- If $d = 0$, this reads $1 < 1$, so $|U_0| \le 1 = d + 1$ (geometrically, distinct associates satisfy $|z_i - z_j| \ge \sqrt{2} R > R^{1/2}$ for all $R \ge 1$).
- If $d \ge 1$, taking logarithms gives
  $$\sum_{r \in S_{\mathrm{act}}} |a'_i(r) - a'_j(r)| \log p_r \;>\; \frac{1}{2} \sum_{r \in S_{\mathrm{act}}} e'_r \log p_r.$$
  Setting $y_{i, r} := \frac{2 a'_i(r)}{e'_r} - 1 \in [-1, 1]$ and $w_r := \frac{e'_r \log p_r}{2} > 0$, we have $w_r |y_{i, r} - y_{j, r}| = |a'_i(r) - a'_j(r)| \log p_r$ and $W_0 = \frac{1}{2} \sum_{r \in S_{\mathrm{act}}} e'_r \log p_r$. Proposition 1.2 immediately gives $|U_0| \le d + 1 \le \omega(N_{\mathrm{prim}}) + 1$. Summing over the $\lfloor C \rfloor + 1$ subarcs proves (1.3). $\square$

**Corollaries (Impact on Corridor (B4) and Comparison to Prior Bounds):**
1. **Strict improvement over Round 5 Theorem 1 (`ObtuseSimplexAndSmoothness.lean`):** Replaces $\Omega(N_{\mathrm{prim}}) + 1$ (counting multiplicity) with $\omega(N_{\mathrm{prim}}) + 1$ (distinct primes only, completely invariant under arbitrary prime powers $e_r \to \infty$) and sharpens $\lceil 2C \rceil$ to $\lfloor C \rfloor + 1$.
2. **Exponential-to-linear improvement over Evertse's $S$-unit bound:** Replaces $3 \cdot 7^{2\omega + 3}$ (Schmidt's Subspace Theorem) with $(\lfloor C \rfloor + 1)(\omega + 1)$. For instance, $N = 5^k$ ($\omega = 1$) satisfies $M(5^k; C) \le 2(\lfloor C \rfloor + 1)$ uniformly for all $k \ge 1$!
3. **Elimination of the entire sub-logarithmic smoothness regime $P^+(N_{\mathrm{prim}}) = o(\log R)$:** For any $Y$-smooth $N_{\mathrm{prim}}$,
   $$M(N; C) \;\le\; (\lfloor C \rfloor + 1)\bigl(\pi(Y; 4, 1) + 1\bigr) \;=\; \left(\frac{\lfloor C \rfloor + 1}{2} + o(1)\right)\frac{Y}{\log Y}. \tag{1.4}$$
   Hence **every** radius with $P^+(N_{\mathrm{prim}}) = o(\log R)$ (e.g., $P^+(N_{\mathrm{prim}}) \le (\log R)^{1-\delta}$) now unconditionally satisfies $M(N; C) = o_C(\log R / \log\log R)$! Together with Round 5 Theorem 2, the **only** surviving corridor where $M(N; C)$ could still reach $\Theta(\log R/\log\log R)$ is now narrowed to:
   $$P^+(N_{\mathrm{prim}}) \in \bigl[\Omega(\log R),\; (\log R)^{O(1)}\bigr] \qquad\text{AND}\qquad \omega(N_{\mathrm{prim}}) \gg \frac{\log R}{\log\log R}. \tag{1.5}$$

---

### 1.3 Universal Hyperbola / Short-Interval Divisor Analogue

**Theorem 1B (Unconditional Prime-Distinct Short-Interval Divisor Bound).**  
For every integer $N \ge 1$, every real $X > 0$, and every $C > 0$,
$$D_N\bigl(X,\; C X N^{-1/4}\bigr) \;:=\; \#\bigl\{d \mid N : X \le d \le X + C X N^{-1/4}\bigr\} \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega(N) + 1\bigr). \tag{1.6}$$

*Proof.* Partition $[X, X + C X N^{-1/4}]$ into $s := \lfloor C \rfloor + 1$ closed subintervals of equal length $\Delta := \frac{C}{\lfloor C \rfloor + 1} X N^{-1/4} < X N^{-1/4}$. Let $d_i \ne d_j$ be two divisors of $N = \prod_{r=1}^{\omega} p_r^{e_r}$ in the same subinterval, with $d_i = \prod_{r=1}^{\omega} p_r^{a_i(r)}$ ($0 \le a_i(r) \le e_r$). Since $d_i, d_j \ge X$ and $0 < |d_i - d_j| \le \Delta < X N^{-1/4}$:
1. $g_{ij} := \gcd(d_i, d_j) \mid (d_i - d_j) \implies g_{ij} \le |d_i - d_j| < X N^{-1/4}$.
2. $g'_{ij} := \gcd(N/d_i, N/d_j) \mid (N/d_i - N/d_j) \implies g'_{ij} \le \frac{N}{d_i d_j} |d_i - d_j| \le \frac{N}{X^2} |d_i - d_j| < \frac{N^{3/4}}{X}$.

Multiplying cancels $X$ identically:
$$\prod_{r=1}^{\omega} p_r^{e_r - |a_i(r) - a_j(r)|} \;=\; g_{ij} g'_{ij} \;<\; \bigl(X N^{-1/4}\bigr)\left(\frac{N^{3/4}}{X}\right) \;=\; N^{1/2} \;=\; \prod_{r=1}^{\omega} p_r^{e_r / 2}.$$
The exact same rescaling $y_{i, r} = \frac{2 a_i(r)}{e_r} - 1 \in [-1, 1]$, $w_r = \frac{e_r \log p_r}{2}$ and Proposition 1.2 yield at most $\omega(N) + 1$ divisors per subinterval. $\square$

*(Both Theorems 1A and 1B were stress-tested across prime-power circles up to $N = 5^2 13^2 17^2 29^2$ and hyperbolas up to $N = 2^4 3^3 5^3 7^2 11^2$ in `scratch/verify_round8_unitary_rankin.py` with 100% pass rate.)*

---

## 2. Theorem 2: Unitary Galois Descent to a Smooth Projective 4-Fold Over $\mathbb{Q}$

In Round 4/5 (`docs/vojta_contradiction_framework_zi.md`, `GaussianChain/VojtaContradictionFramework.lean`), we proved:
- **Theorem A (over $\mathbb{Q}$):** Standard / Untruncated Vojta on the **5-fold** $\overline{\mathcal{M}}_{0, 8} / \mathbb{Q}$ implies $M(C) = O_C(1)$ (margin $+\frac{5}{64}W$).
- **Theorem B (over $\mathbb{Q}(i)$):** Standard / Untruncated Vojta on the **4-fold** $\overline{\mathcal{M}}_{0, 7} / \mathbb{Q}(i)$ (using $k = 5$ circle points plus the isotropic points $I_\pm$) implies $M(C) = O_C(1)$ (margin $+\frac{1}{16}W$).

We now exploit the **unitary involution** $\sigma$ to descend Theorem B (and its Untruncated / Constant-Factor upgrades) **from $\mathbb{Q}(i)$ to $\mathbb{Q}$ without increasing dimension**.

### 2.1 The Unitary Quadratic Twist $\overline{\mathcal{M}}_{0, k+2}^\sigma / \mathbb{Q}$ and Quotient $Y_k = \overline{\mathcal{M}}_{0, k+2}/\langle\sigma\rangle$

Let $\sigma \in \operatorname{Aut}_{\mathbb{Z}}(\overline{\mathcal{M}}_{0, k+2})$ be the algebraic involution swapping the two marked points $I_+ \leftrightarrow I_-$ while fixing the labels $1, \dots, k$.
- On the rigidified open locus $\mathcal{M}_{0, k+2} \subset \mathbb{A}^{k-1}$ fixing $(x_1, I_+, I_-) \mapsto (1, 0, \infty)$ with coordinates $t_j = x_{j+1}/x_1$ ($j = 1, \dots, k-1$), swapping $0 \leftrightarrow \infty$ while fixing $1$ acts by $w \mapsto w^{-1}$, so
  $$\sigma(t_1, \dots, t_{k-1}) \;=\; (t_1^{-1}, \dots, t_{k-1}^{-1}). \tag{2.1}$$
- On our circle-tuple image $\Phi_B(\mathbf{z}) = (z_{i_2}/z_{i_1}, \dots, z_{i_k}/z_{i_1}) \in \mathcal{M}_{0, k+2}(\mathbb{Q}(i))$, complex conjugation $\gamma \in \operatorname{Gal}(\mathbb{Q}(i)/\mathbb{Q})$ satisfies
  $$\gamma\left(\frac{z_{i_{j+1}}}{z_{i_1}}\right) \;=\; \frac{\bar z_{i_{j+1}}}{\bar z_{i_1}} \;=\; \frac{N/z_{i_{j+1}}}{N/z_{i_1}} \;=\; \left(\frac{z_{i_{j+1}}}{z_{i_1}}\right)^{-1} \;=\; \sigma\!\left(\frac{z_{i_{j+1}}}{z_{i_1}}\right). \tag{2.2}$$

**Proposition 2.1 (Galois Descent and Exact Ramification of $\sigma$).**  
Let $k \ge 4$.
1. *(Smooth projective $\mathbb{Q}$-twist):* Twisting $(\overline{\mathcal{M}}_{0, k+2}, \Delta)/\mathbb{Q}$ by the $1$-cocycle $\operatorname{Gal}(\mathbb{Q}(i)/\mathbb{Q}) \xrightarrow{\sim} \langle\sigma\rangle$ yields a **smooth projective $(k-1)$-fold** $\overline{\mathcal{M}}_{0, k+2}^\sigma$ defined over $\mathbb{Q}$, with $\mathbb{Q}$-rational normal-crossings boundary divisor $\Delta^\sigma$ (strict normal crossings over $\mathbb{Q}(i)$) and ample log-canonical divisor $K_{\overline{\mathcal{M}}_{0, k+2}^\sigma} + \Delta^\sigma$. By (2.2), every circle tuple lands in the **$\mathbb{Q}$-rational points** $\Phi_B(\mathbf{z}) \in \mathcal{M}_{0, k+2}^\sigma(\mathbb{Q})$.
2. *(Exact ramification on $Y_k = \overline{\mathcal{M}}_{0, k+2}/\langle\sigma\rangle$):* On the open locus $\mathcal{M}_{0, k+2}$, $\sigma$ has **no** fixed points (since $t_j = t_j^{-1} \implies t_j \in \{\pm 1\}$, incompatible with $k \ge 3$ distinct points $\ne 1$). Among all $2^{k+1} - k - 3$ boundary divisors $\Delta_{\{T, T^c\}}$, the **unique** codimension-1 fixed locus (ramification divisor) of $\sigma$ is the single divisor
   $$R_\sigma \;=\; \Delta_{\{\{I_+, I_-\},\, [k]\}} \;\subset\; \Delta \tag{2.3}$$
   (verified exhaustively for $k = 4, 5, 6, 7$ in `scratch/verify_round8_unitary_rankin.py`). Because $R_\sigma \subset \Delta$, the logarithmic Hurwitz formula holds with zero excess:
   $$\pi^*\bigl(K_{Y_k} + \Delta_{Y_k}\bigr) \;=\; K_{\overline{\mathcal{M}}_{0, k+2}} + \Delta_{\overline{\mathcal{M}}_{0, k+2}}. \tag{2.4}$$

**Theorem 2 (Minimal Over-$\mathbb{Q}$ Vojta Dimension Drops from 5 to 4).**  
1. Standard Qualitative Vojta $\mathbf{V}(\overline{\mathcal{M}}_{0, 7}^\sigma, \Delta^\sigma; \mathbb{Q})$ (or Untruncated Vojta $h_{K+\Delta^\sigma}(P) \le (1+\varepsilon) N(\Delta^\sigma, P) + C_1$ on the **single fixed smooth projective 4-fold** $\overline{\mathcal{M}}_{0, 7}^\sigma / \mathbb{Q}$, with arbitrary proper Zariski-closed exceptional locus $Z \subsetneq \overline{\mathcal{M}}_{0, 7}^\sigma$ over $\mathbb{Q}$) implies $M(C) = O_C(1)$.
2. More generally, for any constant $C_0 \ge 1$, Constant-Factor Untruncated Vojta $h_{K+\Delta^\sigma}(P) \le C_0 N(\Delta^\sigma, P) + B$ over **$\mathbb{Q}$** on $\overline{\mathcal{M}}_{0, k+2}^\sigma / \mathbb{Q}$ for a single $k > 4 C_0 + 1$ implies $M(C) = O_C(1)$.

*Proof.*
- *Escape from $Z$:* For any proper Zariski-closed $Z \subsetneq \overline{\mathcal{M}}_{0, k+2}^\sigma$ defined over $\mathbb{Q}$, its base change $Z_{\mathbb{Q}(i)} \subsetneq \overline{\mathcal{M}}_{0, k+2}$ is proper Zariski-closed over $\mathbb{Q}(i)$, so our Lean-certified Schwartz–Zippel Escape Lemma (`GaussianChain/VojtaContradictionFramework.lean`) yields $\#\{\mathbf{z} \in U^{(k)} : \Phi_B(\mathbf{z}) \in Z(\mathbb{Q})\} / |U^{(k)}| \le d(Z_{\mathbb{Q}(i)}) / (M - k + 1)$.
- *Exact height & counting comparison over $\mathbb{Q}$ vs. $\mathbb{Q}(i)$:*
  - The normalized Weil height is invariant under base change: $h_{K+\Delta^\sigma}(P) = h_{K+\Delta}(P) + O_k(1) \ge (\frac{k-1}{4} - O_k(\eta_M + M^{-1})) W - O_k(1)$.
  - At every **odd split prime** $p \equiv 1 \pmod 4$, $\mathbb{Q}(i) \hookrightarrow \mathbb{Q}_p$ splits the twist, so $\overline{\mathcal{M}}_{0, k+2}^\sigma \times \mathbb{Q}_p \cong \overline{\mathcal{M}}_{0, k+2} \times \mathbb{Q}_p$, and $(P \cdot \Delta^\sigma)_p = (P \cdot \Delta)_{\pi_p} = (P \cdot \Delta)_{\bar\pi_p}$. Thus the single $\mathbb{Q}$-place $p$ contributes $(P \cdot \Delta^\sigma)_p \log p$, matching $\frac{1}{2}((P \cdot \Delta)_{\pi_p} + (P \cdot \Delta)_{\bar\pi_p})\log p$ identically (both truncated and untruncated).
  - At every **odd inert prime** $p \equiv 3 \pmod 4$, the single place $(p)$ of $\mathbb{Q}(i)$ has residue norm $p^2$, so $\frac{1}{2}(P \cdot \Delta)_{(p)} \log(p^2) = (P \cdot \Delta^\sigma)_p \log p$, again matching identically.
  - At the **single ramified prime** $p = 2$: truncated $N^{(1)}$ changes by at most $\log 2 = O(1)$, while untruncated local Weil height functoriality gives $\lambda_{\Delta^\sigma, 2}(P) = \frac{1}{2}\lambda_{\Delta, (1+i)}(P) + O_k(1)$.
- Hence the exact height/counting margin $\frac{k-1}{4} - (1 - 2^{1-k})$ ($+\frac{1}{16}$ at $k = 5$) and Constant-Factor margin $\frac{k-1}{4} - C_0(1 - 2^{1-k}) > 0$ ($k > 4C_0 + 1$) transfer verbatim to $\overline{\mathcal{M}}_{0, k+2}^\sigma / \mathbb{Q}$. $\square$

*(Note on dimension 3: At $k = 4$, $\dim \overline{\mathcal{M}}_{0, 6}^\sigma = 3$, the margin is $\frac{3}{4} - \frac{7}{8} = -\frac{1}{8} < 0$. Taking finite quotients by $\langle\sigma\rangle$ or $S_k$ preserves dimension, so $\dim = 4$ is the exact sharp Vojta threshold for $\overline{\mathcal{M}}_{0, k+2}$ and its twists/quotients.)*

---

## 3. Theorem 3: Torelli / Siegel-Theta-Nullwerte Height Comparison on $\operatorname{Jac}(C_S) \in \mathcal{A}_g$

For a $(2g+2)$-subset $S$ of our exact nested profile, form the hyperelliptic curve $C_S : y^2 = \prod_{i \in S} (u - Q_i)$ ($Q_i = L x_i / y_i \in \mathbb{Z}$) and its principally polarized Jacobian $A = \operatorname{Jac}(C_S) \in \mathcal{A}_g$. Recall from Round 1 Theorem 3.2 (Audit #2 certified) that:
- $C_S(\mathbb{C})$ sits at bounded distance $O_g(H_\Sigma)$ from the compact core of $\mathcal{M}_g(\mathbb{C})$ (hence its Siegel-reduced period matrix $\Omega \in \mathcal{F}_g$ has $\det(\operatorname{Im}\Omega) \asymp e^{\pm O_g(H_\Sigma)}$ and all non-vanishing even theta-nullwerte satisfy $|\theta[\epsilon](0, \Omega)| \asymp e^{\pm O_g(H_\Sigma)}$), while
- $h_F(\operatorname{Jac}(C_S)) = \frac{g}{16} W + O_g(\eta W + H_\Sigma)$.

Can **unconditional** height inequalities on $\mathcal{A}_g$ (Pazuki 2012, Bost–David, Autissier, Masser–Wüstholz) exploit this stark contrast between $O_g(H_\Sigma)$ archimedean complexity and $\frac{g}{16}W$ Faltings height?

**Theorem 3 (Exact Thomae–Pazuki Identity & Archimedean Decoupling on $\operatorname{Jac}(C_S)$).**
1. *(Exact Thomae finite-place valuation):* By Thomae's formula, the $\binom{2g+1}{g}$ non-vanishing level-2 even theta-nullwerte raised to the 4th power are projectively represented by the integer coordinates (indexed by unordered balanced partitions $S = U \sqcup V$ with $|U| = |V| = g + 1$):
   $$\Theta_{\{U, V\}} \;:=\; \prod_{\substack{i < j \\ i, j \in U}} (Q_i - Q_j) \prod_{\substack{i < j \\ i, j \in V}} (Q_i - Q_j) \;\in\; \mathbb{P}^{\binom{2g+1}{g}-1}(\mathbb{Q}). \tag{3.1}$$
   At any prime $p \mid n_T$ where $r = |T \cap S| \in \{0, \dots, 2g+2\}$ roots collide mod $p$, the minimum $p$-adic valuation over all balanced partitions equals **twice the exact semistable Hodge drop** $\operatorname{drop}(r)$:
   $$\min_{|U| = |V| = g + 1} v_p\bigl(\Theta_{\{U, V\}}\bigr) \;=\; \begin{cases} \frac{r(r - 2)}{4} & r \text{ even}, \\ \frac{(r - 1)^2}{4} & r \text{ odd}, \end{cases} \;=\; 2 \operatorname{drop}(r) \qquad \forall r \in \{0, \dots, 2g+2\}. \tag{3.2}$$
2. *(Exact Pazuki satisfaction with zero slack):* Averaging (3.2) over the balanced Boolean profile ($r \sim \operatorname{Bin}(2g+2, 1/2)$) gives $\mathbb{E}[\min v_p(\Theta)] = \frac{g^2}{4} + \frac{g}{8}$ (verified symbolically for $g = 1, \dots, 11$ in `scratch/verify_round8_unitary_rankin.py`). Subtracting from the archimedean height $g(g+1)\frac{W}{4} = (\frac{g^2}{4} + \frac{g}{4})W$ and dividing by $4$ yields the exact projective theta height:
   $$h_\Theta\bigl(\operatorname{Jac}(C_S)\bigr) \;=\; \frac{g}{32} W + O_g(\eta W + H_\Sigma) \;=\; \frac{1}{2} h_F\bigl(\operatorname{Jac}(C_S)\bigr) + O_g(\eta W + H_\Sigma). \tag{3.3}$$
   Thus Pazuki's (2012) height comparison $|h_\Theta(A) - \frac{1}{2} h_F(A)| \le c_1(g)\log h_F(A) + c_2(g)$ holds **identically** with zero slack.
3. *(Archimedean compactness never bounds $h_F$ from above):* For any sequence of primes $p_n \to \infty$, the rational elliptic curves $E_n / \mathbb{Q}$ with $j(E_n) = 1728 + 1/p_n$ have Siegel period matrices $\Omega(E_n) \to i$ inside a fixed compact disk of $\mathcal{F}_1$ ($|\Omega(E_n) - i| = O(1/p_n)$, zero archimedean degeneration!), yet $h_F(E_n) \sim \frac{1}{12} \log p_n \to \infty$. Consequently, **no** purely archimedean theta-nullwert / period-matrix bound on $\mathcal{A}_g$ can bound $h_F(\operatorname{Jac}(C_S))$ from above without a finite-place conductor-vs-height inequality (Szpiro / Arithmetic BMY / Vojta).
4. *(Bost–Autissier lower bounds & Masser–Wüstholz isogeny theorem):* Lower bounds $h_F(A) \ge -\frac{g}{2}\log(2\pi^2)$ are trivially satisfied by $h_F(\operatorname{Jac}(C_S)) = +\frac{g}{16}W \gg 0$. For distinct subsets $S_1, S_2$, $\operatorname{Jac}(C_{S_1})$ and $\operatorname{Jac}(C_{S_2})$ are non-isogenous (already at $g=1$, Round 3 §M2), and even if isogenous they share the identical leading height $\frac{g}{16}W$, giving zero Masser–Wüstholz obstruction.

*Proof of (3.2).* For a balanced partition $S = U \sqcup V$ ($|U| = |V| = g + 1$), put $a := |T \cap U| \in [\max(0, r - g - 1), \min(r, g + 1)]$, so $|T \cap V| = r - a$. Then $v_p(\Theta_{\{U, V\}}) = \binom{a}{2} + \binom{r - a}{2} = \frac{a(a-1) + (r-a)(r-a-1)}{2}$, which is strictly convex in $a$ and minimized at $a = \lfloor r/2 \rfloor$ (always feasible since $0 \le \lfloor r/2 \rfloor \le g + 1$ and $0 \le \lceil r/2 \rceil \le g + 1$ for all $0 \le r \le 2g + 2$). Evaluating at $a = h$ for $r = 2h$ gives $2\binom{h}{2} = \frac{r(r-2)}{4}$, and at $a = h$ for $r = 2h + 1$ gives $\binom{h}{2} + \binom{h+1}{2} = h^2 = \frac{(r-1)^2}{4}$, matching $2\operatorname{drop}(r)$ at every $r$ including $r = 2g + 2$ ($2\binom{g+1}{2} = g(g+1)$). $\square$

---

## 4. Propositions 4 & 5: Prym Splitting and Semi-Abelian / Toric Obstructions

**Proposition 4 (Prym Splitting $C^{\mathrm{sym}} : y^2 = \prod_{j=1}^{k} (u^2 - Q_j^2)$ Bad-Prime Explosion).**  
Adjoining the antipodal branch points $-Q_j$ equips $C^{\mathrm{sym}}$ with the involution $\tau(u, y) = (-u, y)$, splitting $\operatorname{Jac}(C^{\mathrm{sym}}) \sim \operatorname{Jac}(C_+) \times \operatorname{Jac}(C_-)$ where in the shifted coordinate $v = u^2 + L^2$,
$$C_+ : y^2 = \prod_{j=1}^{k} (v - v_j), \qquad v_j := Q_j^2 + L^2 = \frac{L^2}{y_j^2} N(P_j) = \frac{L^2}{y_j^2} \prod_{T \ni j} n_T.$$
Although each $v_j$ is a pure monomial in the block norms $n_T$ (up to $L^2/y_j^2$), the pairwise differences factor as
$$v_i - v_j \;=\; (Q_i - Q_j)(Q_i + Q_j), \qquad Q_i + Q_j \;=\; \frac{L}{y_i y_j}(x_i y_j + x_j y_i) \;=\; \frac{L}{y_i y_j}\operatorname{Im}(P_i P_j).$$
For squarefree $N$, each $H_T$ is conjugate-primitive, so **no** cluster prime $p \mid n_T$ divides $P_i P_j$ (every cluster divisibility is already absorbed into $Q_i - Q_j$). Consequently, the integers $Q_i + Q_j$ of archimedean size $\asymp L N^{1/4}$ introduce uncontrolled **new bad primes** of total logarithmic weight $\sum_{i < j} \log|Q_i + Q_j| \asymp \binom{k}{2} \frac{W}{4}$, blowing up the geometric discriminant $\delta_{\mathrm{geom}}(C_+)$ quadratically in $g$ and strictly worsening the BMY ratio relative to $C_S$.

**Proposition 5 (Semi-Abelian, Toric & Unlikely-Intersection Obstructions on $\mathcal{U}_k \hookrightarrow \mathbb{G}_m^{N_k}$).**  
Embed $\mathcal{M}_{0, k+2}$ into the algebraic torus $G = \mathbb{G}_m^{N_k}$ ($N_k = (k-1) + \binom{k}{2}$) via all pairwise ratios and differences:
$$\Psi(t_1, \dots, t_{k-1}) \;=\; \bigl(t_j,\; t_i - t_j\bigr)_{0 \le i < j \le k-1} \;\in\; X := \overline{\Psi(\mathcal{M}_{0, k+2})} \;\subsetneq\; \mathbb{G}_m^{N_k} \qquad (t_0 := 1).$$
1. *Vojta's unconditional semi-abelian theorem (1996/1999), Faltings (1994), and Evertse–Schlickewei–Schmidt (2002):* Even assuming all cofactors $c_{ij} = 1$ (strongest possible case where $\Psi(P_k^+) \in \Gamma := (\mathcal{O}_{\mathbb{Q}(i), S_N}^\times)^{N_k}$), the subgroup rank is $r = \operatorname{rk}(\Gamma) = 2 N_k \omega(N) \to \infty$, yielding cardinality bounds $\exp(c_k \omega(N))$ — **exponential in $\omega(N)$** (Trap Barrier #2, strictly beaten by our Theorem 1A's linear $(\lfloor C \rfloor + 1)(\omega(N_{\mathrm{prim}}) + 1)$!).
2. *Laurent's theorem (multiplicative Manin–Mumford):* Inapplicable because $t_j = z_{i_{j+1}}/z_{i_1}$ is not torsion ($h(t_j) \sim \frac{1}{4}W \to \infty$).
3. *Bombieri–Masser–Zannier (1999) & Habegger (2009) bounded-height theorems (and Zilber–Pink in $\mathbb{G}_m^{N_k}$):* Require $\Psi(P_k^+)$ to lie in an algebraic subgroup of codimension $\ge \dim X + 1 = k$. In a balanced cluster, the $2^k - 2$ distinct core blocks $H_T$ (plus $\binom{k}{2}$ residuals $t_{ij}$) exceed $N_k = \frac{(k+2)(k-1)}{2}$ for every $k \ge 4$ ($14 > 9$ at $k=4$), so $\Psi(P_k^+)$ satisfies **zero** multiplicative relations (codimension $0$, completely outside the unlikely-intersection locus).

---

## 5. Summary & Next-Step Implications

| Mechanism Tested | Verdict | Exact New Result / Obstruction |
| :--- | :---: | :--- |
| **Prime-Distinct Rankin Cube Packing** | **BREAKTHROUGH (Unconditional)** | $M(N; C) \le (\lfloor C \rfloor + 1)(\omega(N_{\mathrm{prim}}) + 1)$ and $D_N(X, C X N^{-1/4}) \le (\lfloor C \rfloor + 1)(\omega(N) + 1)$. Eliminates **all** $P^+(N_{\mathrm{prim}}) = o(\log R)$ (including arbitrary prime powers $e_p \to \infty$) and beats Evertse's $3 \cdot 7^{2\omega+3}$ linearly. Ready for 30-line Lean 4 upgrade in `ObtuseSimplexAndSmoothness.lean`! |
| **Unitary Galois Descent $\overline{\mathcal{M}}_{0,7}^\sigma / \mathbb{Q}$** | **NEW CONDITIONAL SHARPENING** | Drops minimal **over-$\mathbb{Q}$** Vojta dimension from **5** ($\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$) to **4** ($\overline{\mathcal{M}}_{0,7}^\sigma/\mathbb{Q}$, smooth projective, margin $+\frac{1}{16}W$). Unique ramification divisor of $\sigma$ is $R_\sigma = \Delta_{\{\{I_+, I_-\}, [k]\}} \subset \Delta$. |
| **Torelli / Thomae Siegel-Theta on $\operatorname{Jac}(C_S)$** | **EXACT OBSTRUCTION** | $\min v_p(\Theta_{\{U,V\}}) = 2\operatorname{drop}(r) \implies h_\Theta = \frac{g}{32}W = \frac{1}{2} h_F$ (zero Pazuki slack); $j(E_n) = 1728 + 1/p_n$ proves archimedean compactness never bounds $h_F$ from above. |
| **Prym Splitting $C^{\mathrm{sym}} : y^2 = \prod(u^2 - Q_j^2)$** | **EXACT OBSTRUCTION** | $Q_i + Q_j$ introduces $\binom{k}{2}\frac{W}{4}$ uncontrolled bad primes, blowing up $\delta_{\mathrm{geom}}(C_+)$ quadratically in $g$. |
| **Semi-Abelian / Toric / Unlikely Intersections** | **EXACT OBSTRUCTION** | $\operatorname{rk}(\Gamma) \propto \omega(N) \implies \exp(c_k \omega(N))$ wall; $2^k - 2 > N_k$ independent blocks $\implies$ codimension $0$ (zero multiplicative relations). |
