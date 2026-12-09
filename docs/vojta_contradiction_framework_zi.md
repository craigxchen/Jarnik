# Closing the Special-Set Caveat: Standard Qualitative Vojta's Conjecture on a Single Fixed Moduli Variety Implies Uniform Short-Arc Circle Bounds in $\mathbb{Z}[i]$

**Author:** `theta-transfer`  
**Scope:** Self-contained, publication-grade proof that **standard qualitative Vojta's Truncated-Counting Conjecture**—allowing an *arbitrary unspecified proper Zariski-closed exceptional subset* $Z \subsetneq X$ (with **zero** special-set hypothesis $Z \subseteq \operatorname{Sp}$)—on **either**:
- the single fixed **5-fold** $\overline{\mathcal{M}}_{0, 8} / \mathbb{Q}$ (using $k = 8$ circle points symmetrically, with **zero archimedean pinching** and unconditional margin $+\frac{5}{64}W$), **or**
- the single fixed **4-fold** $\overline{\mathcal{M}}_{0, 7} / \mathbb{Q}(i)$ (using $k = 5$ circle points together with the two isotropic points $I_\pm = [1 : \pm i : 0]$ of the circle, with unconditional margin $+\frac{1}{16}W$),

**implies the uniform Cilleruelo–Granville endpoint conjecture** $M(C) = O_C(1)$ for lattice points $\mathbb{Z}^2$ on arcs of length $C\sqrt{R}$ of $x^2 + y^2 = R^2$.

**Verification script:** All exact rational margins, nested-chain $p$-adic cross-ratio valuations ($b_p = 0$ and general $e_p = 5$), and Schwartz–Zippel escape counts are machine-verified in `scratch/verify_vojta_framework_zi.py`.

---

## 1. Statement of the Main Conditional Theorems

Recall **Vojta's Truncated-Counting Conjecture** (Vojta 1998, *A more general abc conjecture*, IMRN 1998, Conjecture 2.3) specialized to a smooth projective variety $X$ over a number field $F$, a simple normal-crossings divisor $\Delta \subset X$ with $K_X + \Delta$ ample, and rational points $P \in (X \setminus \Delta)(F)$ (where the discriminant term $d(P) = 0$ since $P$ is $F$-rational):

> **Conjecture $\mathbf{V}(X, \Delta; F)$ (Standard Qualitative Vojta Truncated-Counting Conjecture).**  
> For every $\varepsilon > 0$, there exist a **proper** Zariski-closed subset $Z = Z(X, \Delta, F, \varepsilon) \subsetneq X$ and a constant $C_1 = C_1(X, \Delta, F, \varepsilon) < \infty$ such that every $P \in (X \setminus (\Delta \cup Z))(F)$ satisfies
> $$h_{K_X + \Delta}(P) \;\le\; N^{(1)}(\Delta, P) + \varepsilon\, h_{K_X + \Delta}(P) + C_1, \tag{1.1}$$
> where $h_{K_X + \Delta}$ is a Weil height on $X$ normalized by $[F : \mathbb{Q}]$ and $N^{(1)}(\Delta, P) = \frac{1}{[F:\mathbb{Q}]}\sum_{\mathfrak{p} : (P \cdot \Delta)_{\mathfrak{p}} \ge 1} \log N_{F/\mathbb{Q}}(\mathfrak{p})$ is the truncated counting function over finite places of $F$.

*(Crucially, $\mathbf{V}(X, \Delta; F)$ makes **no** assumption on the structure of the exceptional locus $Z \subsetneq X$; it is strictly weaker than the Lang–Vojta refinement asserting $Z \subseteq \operatorname{Sp}(X, \Delta)$.)*

Let $\overline{\mathcal{M}}_{0, M}$ be the Knudsen–Deligne–Mumford compactification of the moduli space of $M$ ordered distinct points on $\mathbb{P}^1$, smooth over $\operatorname{Spec}\mathbb{Z}$ of relative dimension $M - 3$, with simple normal-crossings boundary divisor $\Delta = \overline{\mathcal{M}}_{0, M} \setminus \mathcal{M}_{0, M}$.

> **Theorem A (Fixed 5-Fold over $\mathbb{Q}$, Zero Archimedean Pinching).**  
> Conjecture $\mathbf{V}(\overline{\mathcal{M}}_{0, 8}, \Delta; \mathbb{Q})$ implies that for every $C > 0$, there exists $M(C) < \infty$ such that every arc of length $C\sqrt{R}$ on $x^2 + y^2 = R^2$ contains at most $M(C)$ points of $\mathbb{Z}^2$.

> **Theorem B (Fixed 4-Fold over $\mathbb{Q}(i)$, Incorporating the Circle Isotropic Points $I_\pm$).**  
> Conjecture $\mathbf{V}(\overline{\mathcal{M}}_{0, 7}, \Delta; \mathbb{Q}(i))$ implies the same uniform bound $M(C) = O_C(1)$ for $\mathbb{Z}^2$.

Both theorems hold with **no squarefree assumption on $R^2$**, **no moving curves**, **no base change**, and **no special-set hypothesis on $Z$**.

---

## 2. Dense Balanced-and-Low-Excess Tuple Extraction

Fix $0 < C_0 < \sqrt{2}$ and put $\lambda = \log(2/C_0) > 0$. By standard arc subdivision and retaining a largest Gaussian-unit class divided by its complete Gaussian gcd (`docs/exact_nested_profile_residual_extraction.md`), it suffices to show that the cardinality $M = |U|$ of a primitive, common-unit short-arc cluster $U = \{z_1, \dots, z_M\} \subset \mathbb{Z}[i]$ of common norm $N = R^2 = \prod_{p \equiv 1 (4)} p^{e_p}$ ($W := \log N \ge 4(M-1)\lambda$) cannot tend to $\infty$.

Fix an integer $k \ge 4$, and let $U^{(k)}$ denote the set of all $M(M-1)\cdots(M-k+1)$ ordered $k$-tuples of distinct points in $U$. On each threshold layer $(p, t)$ ($1 \le t \le e_p$), define $f_j(p, t) = 2\mathbf{1}_{a_j(p) \ge t} - 1 \in \{\pm 1\}$ where $a_j(p) = v_{\pi_p}(z_j) \in \{0, \dots, e_p\}$. For an ordered $k$-tuple $\mathbf{z} = (z_{i_1}, \dots, z_{i_k}) \in U^{(k)}$, recall from `docs/exact_nested_profile_residual_extraction.md` eqs. (1)–(4):
$$A(\mathbf{z}) := \sum_{\varnothing \neq S \subseteq [k]} \mu_S(\mathbf{z})^2, \qquad B(\mathbf{z}) := \sum_{1 \le a < b \le k} \delta_{i_a, i_b},$$
with expectations over uniform $\mathbf{z} \in U^{(k)}$ satisfying
$$\mathbb{E}[A] \le a := \frac{2(2^k - 1)}{M - k + 1}, \qquad \mathbb{E}[B] \le b_0 := \frac{k(k-1)W}{4(M-1)}. \tag{2.1}$$

**Lemma 2.1 (Dense Good-Tuple Subset $\mathcal{G}_{1/2} \subset U^{(k)}$).**  
For any $M \ge k$, define
$$\mathcal{G}_{1/2} := \left\{ \mathbf{z} \in U^{(k)} : \frac{A(\mathbf{z})}{a} + \frac{B(\mathbf{z})}{b_0} \le 4 \right\}.$$
Then:
1. *(Density):* By Markov's inequality on $\mathbb{E}[A/a + B/b_0] \le 2$,
   $$\frac{|\mathcal{G}_{1/2}|}{|U^{(k)}|} \;\ge\; \frac{1}{2}. \tag{2.2}$$
2. *(Simultaneous pattern balance):* By Fourier inversion on $\{\pm 1\}^k$, for every $\mathbf{z} \in \mathcal{G}_{1/2}$ and every sign pattern $S \subseteq [k]$, the total logarithmic weight $W_S(\mathbf{z}) := \sum_{(p,t) : \{j : a_{i_j}(p) \ge t\} = S} \log p$ obeys
   $$\left| W_S(\mathbf{z}) - \frac{W}{2^k} \right| \;\le\; \eta_M \frac{W}{2^k}, \qquad \eta_M := \frac{2\sqrt{2}(2^k - 1)}{\sqrt{M - k + 1}}. \tag{2.3}$$
   *(Proof: by Cauchy–Schwarz, $|\sum_{\varnothing \neq T \subseteq [k]} \chi_T(S)\mu_T| \le \sqrt{(2^k - 1)A} \le \sqrt{4a(2^k-1)} = \eta_M$.)*
3. *(Uniform pairwise excess, residual height, and archimedean separation):* For every $\mathbf{z} \in \mathcal{G}_{1/2}$, put $B_M := 4 b_0 = \frac{k(k-1)W}{M-1}$. Then $B(\mathbf{z}) \le B_M$, the aggregate residual height obeys $H_\Sigma(\mathbf{z}) = \sum_{1 \le a < b \le k} \log|t_{i_a, i_b}| \le \frac{1}{2} B(\mathbf{z}) \le \frac{1}{2} B_M$, and for **every** pair $1 \le a < b \le k$, since $|z_{i_a}/z_{i_b} - 1| = 2|t_{i_a, i_b}| e^{-d_{i_a, i_b}/2}$ with $d_{i_a, i_b} = \frac{1}{2}W + \delta_{i_a, i_b}$ and $0 < 2\lambda \le \delta_{i_a, i_b} \le B_M$,
   $$2 e^{-W/4 - B_M/2} \;\le\; \left| \frac{z_{i_a}}{z_{i_b}} - 1 \right| \;\le\; 2 e^{-W/4 + B_M/2}. \tag{2.4}$$
   In particular, every $4$-point cross-ratio among $z_{i_1}, \dots, z_{i_k}$ satisfies $e^{-2 B_M} \le |\mathrm{CR}(z_{i_a}, z_{i_b}; z_{i_c}, z_{i_d})| \le e^{2 B_M}$.

---

## 3. The Elementary Schwartz–Zippel Escape Lemma (Closing the $Z$ Caveat)

Identify the circle $S^1 = \{x^2 + y^2 = R^2\}$ with $\mathbb{P}^1$ over $F$ as follows:
- **Case A ($F = \mathbb{Q}$, $b = 0$, $k = 8$, $M_{\mathrm{pts}} = 8$):** Stereographic projection from $z_0$ (or from any rational point on $x^2 + y^2 = R^2$, e.g. $z_1$) identifies $U \subset S^1(\mathbb{Q}) \xrightarrow{\sim} U_{\mathbb{P}^1} \subset \mathbb{P}^1(\mathbb{Q})$. Define $\Phi_A : U^{(k)} \to \mathcal{M}_{0, k}(\mathbb{Q})$ by $\Phi_A(z_{i_1}, \dots, z_{i_k}) = [z_{i_1}, \dots, z_{i_k}]$.
- **Case B ($F = \mathbb{Q}(i)$, $b = 2$, $k = 5$, $M_{\mathrm{pts}} = 7$):** On $S^1(\mathbb{Q}(i)) \subset \mathbb{P}^1(\mathbb{Q}(i))$ via $z \mapsto [z : R]$, the two isotropic points are $I_+ = [0 : 1]$ and $I_- = [1 : 0]$ (disjoint from $U$). Define $\Phi_B : U^{(k)} \to \mathcal{M}_{0, k+2}(\mathbb{Q}(i))$ by $\Phi_B(z_{i_1}, \dots, z_{i_k}) = [z_{i_1}, \dots, z_{i_k}, I_+, I_-]$.

Put $n := k + b - 3 = \dim \overline{\mathcal{M}}_{0, k+b}$ and $r_0 := 4 - b$ (so $(n, r_0) = (5, 4)$ in Case A and $(4, 2)$ in Case B). Fixing the first $3$ points of $(x_1, \dots, x_k, q_1, \dots, q_b)$ to $(0, 1, \infty)$ uniquely rigidifies $\mathrm{PGL}_2(F)$ and embeds $\mathcal{M}_{0, k+b}$ as a dense Zariski-open subset of $\mathbb{A}^n_F$ with explicit affine coordinates $(t_1, \dots, t_n)$:
- **Case A:** Fix $(x_1, x_2, x_3) \mapsto (0, 1, \infty)$; then $t_j = \mathrm{CR}(x_1, x_2; x_3, x_{j+3})$ for $j = 1, \dots, k - 3$.
- **Case B:** Fix $(x_1, I_+, I_-) \mapsto (1, 0, \infty)$; then $t_j = x_{j+1}/x_1$ for $j = 1, \dots, k - 1$ (literally $\Phi_B(z_{i_1}, \dots, z_{i_5}) = (z_{i_2}/z_{i_1}, z_{i_3}/z_{i_1}, z_{i_4}/z_{i_1}, z_{i_5}/z_{i_1}) \in \mathbb{A}^4(\mathbb{Q}(i))$!).

Notice the crucial **fiber injectivity property**: for every $r \in \{r_0, \dots, k\}$ and every fixed prefix $(x_1, \dots, x_{r-1}) \in U^{(r-1)}$, the coordinate $t_{r - r_0 + 1}$ is a **strictly injective** function of $x_r \in U \setminus \{x_1, \dots, x_{r-1}\}$!

**Lemma 3.1 (Schwartz–Zippel Escape Lemma on $\mathcal{M}_{0, k+b}$).**  
Let $Z \subsetneq \overline{\mathcal{M}}_{0, k+b}$ be **any** proper Zariski-closed subset over $F$. Then there exists an integer $d(Z) \ge 1$ (depending **only** on $Z$, completely independent of $U$, $M$, $R$, and $N$) such that
$$\frac{\#\{ \mathbf{z} \in U^{(k)} : \Phi(\mathbf{z}) \in Z(F) \}}{|U^{(k)}|} \;\le\; \frac{d(Z)}{M - k + 1}. \tag{3.1}$$

*Proof.* Because $\mathcal{M}_{0, k+b} \subset \mathbb{A}^n_F$ is irreducible and Zariski-open, $Z \cap \mathcal{M}_{0, k+b}$ is a proper Zariski-closed subset of $\mathcal{M}_{0, k+b}$, hence is contained in the zero locus $V(f)$ of a single **nonzero** polynomial $f \in F[t_1, \dots, t_n]$ of total degree $d := \deg(f) \ge 1$. Set $d(Z) := d$. We prove by induction on $m = 1, \dots, n$ that for any nonzero $g \in F[t_1, \dots, t_m]$ of total degree $\le \delta$ and $r = r_0 + m - 1$,
$$p_m(g) := \frac{\#\{ (x_1, \dots, x_r) \in U^{(r)} : g(t_1, \dots, t_m) = 0 \}}{|U^{(r)}|} \;\le\; \frac{\delta}{M - r + 1}.$$
- *Base case ($m = 1$, $r = r_0$):* For every fixed prefix $(x_1, \dots, x_{r_0 - 1}) \in U^{(r_0 - 1)}$, the coordinate $t_1$ takes $M - r_0 + 1$ distinct values as $x_{r_0}$ ranges over $U \setminus \{x_1, \dots, x_{r_0 - 1}\}$. Since $g(t_1)$ is a nonzero univariate polynomial of degree $\le \delta$, at most $\delta$ of these values are roots of $g$, giving $p_1(g) \le \frac{\delta}{M - r_0 + 1}$.
- *Inductive step ($m - 1 \to m$, $r = r_0 + m - 1$):* Write $g(t_1, \dots, t_m) = \sum_{j=0}^{d_m} c_j(t_1, \dots, t_{m-1}) t_m^j$ with $c_{d_m} \not\equiv 0$ of total degree $\le \delta - d_m$. Split all tuples $(x_1, \dots, x_r) \in U^{(r)}$ where $g = 0$ into two disjoint sets:
  1. Prefixes $(x_1, \dots, x_{r-1}) \in U^{(r-1)}$ with $c_{d_m}(t_1, \dots, t_{m-1}) = 0$: by the inductive hypothesis, the fraction of such prefixes (and hence of all $r$-tuples extending them) is at most $\frac{\delta - d_m}{M - (r-1) + 1} \le \frac{\delta - d_m}{M - r + 1}$.
  2. Prefixes $(x_1, \dots, x_{r-1}) \in U^{(r-1)}$ with $c_{d_m}(t_1, \dots, t_{m-1}) \neq 0$: for each such prefix, $t_m \mapsto g(t_1, \dots, t_{m-1}, t_m)$ is a nonzero univariate polynomial of degree $d_m$, and $t_m$ is injective in $x_r \in U \setminus \{x_1, \dots, x_{r-1}\}$, so at most $d_m$ of the $M - r + 1$ choices for $x_r$ vanish. Their total fraction in $U^{(r)}$ is at most $\frac{d_m}{M - r + 1}$.
  Summing yields $p_m(g) \le \frac{\delta - d_m}{M - r + 1} + \frac{d_m}{M - r + 1} = \frac{\delta}{M - r + 1}$. Taking $m = n$ ($r = k$) and $g = f$ proves (3.1). $\square$

**Corollary 3.2 (Uniform Escape from $Z$).**  
Whenever $M > k - 1 + 2 d(Z)$, we have $\frac{d(Z)}{M - k + 1} < \frac{1}{2} \le \frac{|\mathcal{G}_{1/2}|}{|U^{(k)}|}$, so there exists $\mathbf{z} \in \mathcal{G}_{1/2}$ with $\Phi(\mathbf{z}) \notin Z(F)$.

---

## 4. Exact Height vs. Truncated Counting Function on $\overline{\mathcal{M}}_{0, k}/\mathbb{Q}$ and $\overline{\mathcal{M}}_{0, k+2}/\mathbb{Q}(i)$

By Knudsen's induction (machine-verified for $M = 5..15$ in `verify_round3_modular_vojta.py`), the log-canonical divisor of $\overline{\mathcal{M}}_{0, M}$ over $\operatorname{Spec}\mathbb{Z}$ is the ample $\mathbb{Q}$-divisor
$$K_{\overline{\mathcal{M}}_{0, M}} + \Delta \;=\; \sum_{r = 2}^{\lfloor M/2 \rfloor} c_M(r)\, \Delta_r, \qquad c_M(r) := \frac{r(M - r)}{M - 1} - 1 = \frac{(r - 1)(M - r - 1)}{M - 1} > 0, \tag{4.1}$$
where $\Delta_r = \sum_{\{T, T^c\},\ |T| = r} \Delta_{\{T, T^c\}}$. Because $\overline{\mathcal{M}}_{0, M}$ is smooth over $\operatorname{Spec}\mathbb{Z}$ with smooth normal-crossings boundary $\Delta$, local finite-place intersection multiplicities $(P \cdot \Delta_{\{T, T^c\}})_{\mathfrak{p}} \in \mathbb{Z}_{\ge 0}$ are exact with **zero** $O(1)$-per-prime error (so no $O(\omega(N))$ drift occurs).

### 4.1 Exact Layerwise $p$-adic Additivity (Arbitrary Nested Prime Powers $e_p \ge 1$)

Let $\mathbf{z} = (z_{i_1}, \dots, z_{i_k}) \in \mathcal{G}_{1/2}$. Fix any prime $p \mid N$ and relabel so $0 \le a_1(p) \le a_2(p) \le \dots \le a_k(p) \le e_p$ (where $a_j(p) = v_{\pi_p}(z_{i_j})$). Under the $\pi_p$-adic embedding $\mathbb{Q}(i) \hookrightarrow \mathbb{Q}_p$, the points $w_j := z_{i_j}/R$ have relative valuations $v_{\pi_p}(w_j / w_1) = a_j(p) - a_1(p)$, while $I_+ = 0$ sits at $+\infty$ and $I_- = \infty$ sits at $-\infty$.

1. **Nested lower bound on $h_{K + \Delta}$:** For any $4$-tuple $i < j < \ell < r$ among the sorted points, the ultrametric inequality yields $v_{\pi_p}(\mathrm{CR}(w_i, w_r; w_j, w_\ell)) \ge a_\ell(p) - a_j(p)$, with equality whenever $p \nmid \prod |t_{ab}|$ (and strictly larger only when extra residual collisions occur, which only increases $(P \cdot \Delta)_p \ge 0$ since $c_M(r) > 0$). Thus the dual tree of the stable reduction over $\mathbb{Z}_p$ has an edge of length $\ge a_{j+1}(p) - a_j(p)$ separating $\{1, \dots, j\}$ from $\{j+1, \dots, k\}$ (in Case A) and $\{I_-, 1, \dots, j\}$ from $\{j+1, \dots, k, I_+\}$ (in Case B; and symmetrically with $I_+ \leftrightarrow I_-$ at $\bar\pi_p$). Summing over threshold layers $t \in \{1, \dots, e_p\}$ with $S_t := \{j : a_j(p) \ge t\}$:
   - **Case A ($\overline{\mathcal{M}}_{0, k}/\mathbb{Q}$, $k = 8$):** Every layer $t$ with $2 \le |S_t| \le k - 2$ contributes $c_k(|S_t|)\log p$ to $h_{K+\Delta}(P_k)$. By (2.3),
     $$h_{K + \Delta}^{\mathrm{fin}}(P_k) \;\ge\; (1 - \eta_M)\frac{W}{2^k}\sum_{r=2}^{k-2} \binom{k}{r} c_k(r) = (1 - \eta_M)\left(\frac{k}{4} - 1 + 2^{1-k}\right) W. \tag{4.2}$$
     At $v = \infty$, by (2.4) every cross-ratio lies in $[e^{-2 B_M}, e^{2 B_M}]$, so $|m_\infty(K + \Delta, P_k)| \le O_k(B_M) + O_k(1)$.
   - **Case B ($\overline{\mathcal{M}}_{0, k+2}/\mathbb{Q}(i)$, $k = 5$):** Every layer $t$ with $1 \le |S_t| \le k - 1$ contributes $\frac{1}{2} c_{k+2}(|S_t|+1)\log p$ at $\pi_p$ and $\frac{1}{2} c_{k+2}(|S_t|+1)\log p$ at $\bar\pi_p$ (total $c_{k+2}(|S_t|+1)\log p$). At the complex place $v = \infty$, by (2.4) all $k$ points $z_{i_1}, \dots, z_{i_k}$ collide together at depth $\frac{1}{4}W \pm \frac{1}{2}B_M$ away from $\{I_+, I_-\}$ (since $\mathrm{CR}(w_a, I_+; w_b, I_-) = 1 - z_{i_b}/z_{i_a}$ has $-\log|1 - z_{i_b}/z_{i_a}|_{\mathbb{C}} = \frac{1}{4}W \pm \frac{1}{2}B_M + O(1)$), hitting $\Delta_{\{[k], \{I_+, I_-\}\}}$ with coefficient $c_{k+2}(2) = \frac{k-1}{k+1}$. Summing finite + archimedean contributions gives
     $$h_{K + \Delta}(P_k^+) \;\ge\; (1 - \eta_M)\left(\frac{k(k-1)}{4(k+1)}\right) W + \frac{k-1}{k+1}\cdot\frac{W}{4} - O_k(B_M) - O_k(1) \;=\; \left(\frac{k - 1}{4} - O_k(\eta_M + M^{-1})\right) W - O_k(1). \tag{4.3}$$
     *(Note the exact algebraic simplification $\frac{k(k-1)}{4(k+1)} + \frac{k-1}{4(k+1)} = \frac{k - 1}{4}$ for every $k \ge 2$!)*

2. **Exact unconditional upper bound on $N^{(1)}(\Delta, P)$ (valid for arbitrary prime powers $e_p \ge 1$):**  
   For each prime $p \mid N$, let $b_p$ be the number of boundary-hitting layers at $p$ ($2 \le |S_t| \le k - 2$ in Case A; $1 \le |S_t| \le k - 1$ in Case B). If $b_p = 0$ and $p \nmid 2 \prod_{a < b}|t_{i_a, i_b}|$:
   - In Case A, $a_2(p) = \dots = a_{k-1}(p)$, so all $\binom{k}{4}$ cross-ratios satisfy $v_p(\mathrm{CR}) = v_p(1 - \mathrm{CR}) = 0$ (verified in `verify_vojta_framework_zi.py`), hence $P_k$ reduces to $k$ pairwise distinct points in $\mathbb{P}^1(\mathbb{F}_p)$ and does **not** meet $\Delta$ at $p$.
   - In Case B, $a_1(p) = \dots = a_k(p)$, so rescaling by $\pi_p^{-a_1(p)}$ leaves $k$ distinct finite nonzero points in $\mathbb{F}_p^\times$ disjoint from $\{0, \infty\}$, hence $P_k^+$ does **not** meet $\Delta$ at $\pi_p$ or $\bar\pi_p$.
   Using the elementary integer inequality $\mathbf{1}_{b_p \ge 1} \le b_p$ at every $p \mid N$, and noting that all primes dividing $\prod_{a < b} |t_{i_a, i_b}|$ contribute at most $\sum_{a < b} \log|t_{i_a, i_b}| = H_\Sigma(\mathbf{z}) \le \frac{1}{2} B_M$ (plus $\log 2$ for $p = 2$), we obtain **unconditionally for arbitrary nested $N$**:
   - **Case A ($\overline{\mathcal{M}}_{0, k}/\mathbb{Q}$):** $N^{(1)}(\Delta, P_k) \;\le\; \left(1 - \frac{2k + 2}{2^k} + O_k(\eta_M)\right) W + \frac{1}{2} B_M + \log 2$.
   - **Case B ($\overline{\mathcal{M}}_{0, k+2}/\mathbb{Q}(i)$):** $N^{(1)}(\Delta, P_k^+) \;\le\; \left(1 - 2^{1 - k} + O_k(\eta_M)\right) W + \frac{1}{2} B_M + \log 2$.

---

## 5. Completion of the Proofs of Theorems A and B (and Exact Comparison of $\overline{\mathcal{M}}_{0, k}$ vs. $\overline{\mathcal{M}}_{0, k+2}$)

| Setting | Fixed Variety $X$ | $\dim X$ | Circle pts $k$ | $h_{K+\Delta}(P)/W$ | Uncond. $N^{(1)}(\Delta, P)/W$ | Margin $\gamma_{\mathrm{LHS}} - \gamma_{\mathrm{RHS}}$ | Arch. pinching? |
| :--- | :--- |---:|---:|---:|---:|---:|:---:|
| $k = 7$, $b = 0$ | $\overline{\mathcal{M}}_{0, 7}/\mathbb{Q}$ | $4$ | $7$ | $49/64 = 0.7656$ | $\le 56/64 = 0.8750$ | $-0.1094$ (fails) | No |
| **Theorem A ($k = 8, b = 0$)** | **$\overline{\mathcal{M}}_{0, 8}/\mathbb{Q}$** | **$5$** | **$8$** | **$129/128 = 1.0078$** | **$\le 119/128 = 0.9297$** | **$+\frac{5}{64} = +0.0781$** | **No** |
| $k = 4$, $b = 2$ | $\overline{\mathcal{M}}_{0, 6}/\mathbb{Q}(i)$ | $3$ | $4$ | $3/4 = 0.7500$ | $\le 7/8 = 0.8750$ | $-0.1250$ (fails) | Yes ($\frac{3}{20}W$) |
| **Theorem B ($k = 5, b = 2$)** | **$\overline{\mathcal{M}}_{0, 7}/\mathbb{Q}(i)$** | **$4$** | **$5$** | **$1 = 16/16$** | **$\le 15/16 = 0.9375$** | **$+\frac{1}{16} = +0.0625$** | **Yes ($\frac{1}{6}W$)** |
| $k = 6$, $b = 2$ | $\overline{\mathcal{M}}_{0, 8}/\mathbb{Q}(i)$ | $5$ | $6$ | $5/4 = 1.2500$ | $\le 31/32 = 0.9688$ | $+\frac{9}{32} = +0.2813$ | Yes ($\frac{5}{28}W$) |

*Proof of Theorems A and B.* Suppose for contradiction that there exists a sequence of primitive common-unit short-arc clusters $U_n \subset \mathbb{Z}[i]$ with $M_n = |U_n| \to \infty$ (hence $W_n = \log N_n \ge 4(M_n - 1)\lambda \to \infty$, $\eta_{M_n} \to 0$, and $B_{M_n}/W_n = \frac{k(k-1)}{M_n - 1} \to 0$). Choose:
- In **Theorem A:** $(X, F, k, b) = (\overline{\mathcal{M}}_{0, 8}, \mathbb{Q}, 8, 0)$, $\gamma_{\mathrm{LHS}} = \frac{129}{128}$, $\gamma_{\mathrm{RHS}} = \frac{119}{128}$, and $\varepsilon = \frac{1}{32}$ (giving $(1 - \varepsilon)\gamma_{\mathrm{LHS}} - \gamma_{\mathrm{RHS}} = \frac{191}{4096} > 0$).
- In **Theorem B:** $(X, F, k, b) = (\overline{\mathcal{M}}_{0, 7}, \mathbb{Q}(i), 5, 2)$, $\gamma_{\mathrm{LHS}} = 1$, $\gamma_{\mathrm{RHS}} = \frac{15}{16}$, and $\varepsilon = \frac{1}{32}$ (giving $(1 - \varepsilon)\gamma_{\mathrm{LHS}} - \gamma_{\mathrm{RHS}} = \frac{1}{32} > 0$).

Apply Conjecture $\mathbf{V}(X, \Delta; F)$ with this fixed $\varepsilon$ to obtain a **fixed** proper Zariski-closed subset $Z \subsetneq X$ and a **fixed** constant $C_1 < \infty$. By Lemma 3.1, $Z$ yields a fixed degree bound $d(Z) \ge 1$. For all sufficiently large $n$ satisfying $M_n > k - 1 + 2 d(Z)$, Corollary 3.2 produces an ordered $k$-tuple $\mathbf{z}_n \in \mathcal{G}_{1/2}(U_n)$ whose moduli point $P_n = \Phi(\mathbf{z}_n) \in (X \setminus (\Delta \cup Z))(F)$ obeys both (1.1) and the bounds of §4. Dividing by $W_n$ and letting $n \to \infty$ yields $(1 - \varepsilon)\gamma_{\mathrm{LHS}} \le \gamma_{\mathrm{RHS}}$, a contradiction. $\blacksquare$

### Exact Answer on Adjoining $\infty$ and $\pm i L$
1. **Adjoining $\infty$ (anchor $z_0$):** Keeping all $k$ circle points symmetrically in $\overline{\mathcal{M}}_{0, k}/\mathbb{Q}$ (equivalent to adjoining $Q_0 = \infty$ to $k-1$ finite cotangents) saves $1$ circle point ($k = 8$ instead of $m = 8 \implies 9$ circle points) while staying on the **5-fold** $\overline{\mathcal{M}}_{0, 8}/\mathbb{Q}$ with zero archimedean pinching and margin $+\frac{5}{64}W$.
2. **Adjoining $\pm i L$ ($I_+, I_-$ over $\mathbb{Q}(i)$):** Unlike Arithmetic BMY (where archimedean pinching of $\pm iL$ *worsened* $C_S^+$ by $+1W$ because $3\delta_\infty$ penalized the RHS!), in Vojta's Truncated-Counting Conjecture the archimedean pinching contributes **$+\frac{k-1}{4(k+1)}W$ solely to the LHS** $h_{K+\Delta}$ and **$0$ to the finite-place RHS** $N^{(1)}(\Delta, P)$! Consequently, adjoining $I_\pm$ **genuinely lowers the minimal Vojta dimension from $\dim 5$ ($\overline{\mathcal{M}}_{0, 8}/\mathbb{Q}$, $k = 8$) down to $\dim 4$ ($\overline{\mathcal{M}}_{0, 7}/\mathbb{Q}(i)$, $k = 5$)**—and at $\dim 5$ ($\overline{\mathcal{M}}_{0, 8}/\mathbb{Q}(i)$, $k = 6$) amplifies the margin nearly $4\times$ to $+\frac{9}{32}W$!
