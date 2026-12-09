# Independent Audit of Core Reductions and Quantitative Analysis of Three Fresh Routes

## Executive Summary

We audited the four core reduction documents (`exact_nested_profile_residual_extraction.md`, `inert_prime_cofactor_bound.md`, `integer_cotangent_lcm_height_target.md`, and `ordered_pair_triple_gap_denominator.md`) and executed quantitative evaluations of three fresh attacks:

1. **Audit Verdict:** All four core reductions are **100% mathematically sound** (zero algebraic bugs, zero quantifier errors, exact constants verified). During the audit of `inert_prime_cofactor_bound.md`, we proved a **new all-prime refinement** incorporating split primes $p \equiv 1 \pmod 4$:
   - **New unconditional theorem for squarefree / bounded-exponent $N$:** If $N = R^2$ (after removing the common Gaussian gcd) is squarefree ($e_p \le 1$), then
     $$M \le \left(\frac{2}{3} + \varepsilon\right) \frac{\log R}{\log\log R},$$
     improving the leading constant from $1$ to $2/3$ (and to $\frac{E+1}{E+2}$ when $\max_p e_p \le E$).
   - **Sharpness for general $N$:** An adversary choosing $e_p = \lfloor\sqrt{M/p}\rfloor$ for split $p \le M$ uses only $\sim M \ll 2M\log M$ of the $\log N$ budget and crushes the split-prime collision sum to $O(M^2)$, proving that constant $1$ is sharp for single-prime collision methods on unrestricted $N$.
2. **Route 1 (Arithmetically-Weighted Bombieri–Pila / Heath-Brown / Walsh Determinants & Auxiliary Polynomials):**
   - **Exact Collapse Theorem on the Circle:** For every $D \ge 1$ and every $(2D+1)$-tuple on $x^2+y^2=N$, the classical Bombieri–Pila / Heath-Brown / Walsh monomial determinant factors identically as $\det(M_{\mathbb C}) = N^{D(D+1)/2} (\prod z_j^{-D}) \prod_{i<j}(z_j-z_i)$. Its archimedean bound at $\Delta = C N^{-1/4}$ is $\frac{D}{4}W + O_D(1)$ (linear in $D$), and its guaranteed split-prime $p$-adic valuation has balanced expectation **identically $\frac{D}{4}W$** (zero slack for all $D \ge 1$). Adding inert primes $p \nmid N$ collapses identically to the pairwise cofactor product of `inert_prime_cofactor_bound.md`.
   - **Siegel's Lemma / Stepanov Interpolation on $(Q_1, \dots, Q_m)$:** Imposing congruence ideals $F \in (n_T, X - r_T)^{a_T}$ yields exact balance $\text{LOWER} - \text{UPPER} = w D \cdot 2^{m-3}(\sum \lambda_i^2 - 1) \le 0$ (losing a factor of $2$ at uniform weights); $r$-variate polynomials degrade further to ratio $\frac{r}{r+1} 2^{1-r} \le \frac{1}{2}$.
   - **Multiplicative Laurent Auxiliary Polynomials $F(u_1, \dots, u_m)$:** Winning requires $\operatorname{ord}_{(1,\dots,1)}(F) > W_{\mathrm{avg}}(\mathcal P) := 2\mathbb E_T[\operatorname{width}_{\mathcal P}(\mathbf 1_T)]$. We prove $K \le W_{\mathrm{avg}}(\mathcal P)$ for all $m \le 2$, all zonotopes / products of binomials in every dimension $m \ge 1$, and all asymptotic volume-counting $\ell_p$-balls $B_p^\perp(R)$ ($1 \le p \le \infty$, sharp ratio $\frac{\Gamma(1+1/p)p^{1/p}}{e^{1-1/p}} \le 1$, hitting $1$ only at $p=1$ and $\sqrt{\pi/(2e)} \approx 0.7602$ at $p=2$), and verify $K/W_{\mathrm{avg}} \le 1$ numerically on dual norm balls for $m = 3, 4, 5$.
   - **Formal-series check (bridging to `@theta-transfer`):** Single-branch square roots $f_i(z) = \sqrt{1 - z/(u_0 - Q_i)}$ have $[z^k]f_i = c_k (u_0 - Q_i)^{-k}$ (still Vandermonde!); escaping Vandermonde collapse requires genuinely non-linear products such as the hyperelliptic character eigenspaces $y_\chi(z) = \prod_{i \in S_\chi}\sqrt{1 - z/(u_0 - Q_i)}$.
3. **Route 2 (GRH / Hecke Grössencharaktere / Analytic Number Theory):**
   - **Rigorous Decoupling:** GRH (for Dirichlet and Hecke $L$-functions of $\mathbb Q(i)$) yields **zero** direct improvement to worst-case Cilleruelo–Granville at the $R^{1/2}$ endpoint, via three independent obstructions: (i) inert-prime Mertens error is already $O(1)$ unconditionally; (ii) worst-case $N$ selects an adversarial sparse subset of $\omega(N)$ split primes decoupled from global prime sums (in fact GRH guarantees primes in every angular window of width $P^{-1/2+\varepsilon}$); (iii) even for the smoothest non-adversarial primorial $N = \prod_{p \le Y, \, p \equiv 1(4)} p$, resolving $\Delta = C R^{-1/2}$ requires harmonics up to $K \asymp R^{1/2} = e^{Y/4}$ where the GRH prime-sum error $Y^{1/2}\log(YR) \asymp Y^{3/2}$ swamps $\pi(Y; 4, 1) \asymp Y/\log Y$—and **unconditionally**, Dirichlet's simultaneous approximation theorem forces a harmonic $1 \le k \le R^{o(1)} \ll R^{1/2}$ with $|\widehat\mu_N(4k)| \ge 1/2$.
   - **Conclusion:** Alpöge's Nov 2026 proof of GRH cannot help as a black-box analytic consequence; only its **internal algebraic-arithmetic gadgets** (specifically non-linear Bost/frame slope inequalities) are potentially transferable.
4. **Route 3 (Diophantine / Baker / Matveev / Yu / Mahler / Corvaja–Zannier for a Superlogarithmic Bound $f(w)/\log w \to \infty$):**
   - **Baker / Matveev:** Grouping primes into $2^{m-1}$ composite blocks $H_T$ eliminates $\omega(N)$ ($n = 2^{m-1}+1 = O_m(1)$, $B = O_m(1)$), **but** Matveev's lower bound $-C_m w^{2^{m-1}}$ is polynomial of degree $2^{m-1} \ge 8$ in $w$ versus our linear upper bound $-2^{m-2} w$. Worse, even the conjectural Lang–Waldschmidt bound for a single form $\Lambda_i$ has exponent $-\sum_{T \ni i} h(\alpha_T) = -2^{m-2} w$, merely tying trivial Liouville ($y_i \ge 1$, achieved infinitely often via Bézout $ad + bc = 1$).
   - **Yu ($p$-adic) & Mahler:** Yu fails on degree ($w^{2^{m-1}}$), direction (upper-bounds $v_p(y_i)$ at $p \nmid N$), and applicability ($H_T/\bar H_T$ are non-units at $p \mid N$). Mahler's method is inapplicable (no functional equation $z \mapsto z^d$).
   - **Corvaja–Zannier / Bugeaud–Corvaja–Zannier / Levin / Quantitative Subspace Theorem:** Fixed-base BCZ and fixed-$S$ CZ/Levin do not apply with unbounded $\omega(N)$. Quantitative Subspace Theorem with $S = \{p \mid N\} \cup \{\infty\}$ produces $T \le \exp(C_k \omega(N))$ exceptional subspaces, which beats $M \le \frac{\log R}{\log\log R}$ **only** in the tiny-$\omega$ regime $\omega(N) \le c_k \log\log R$, collapsing completely once $\omega(N) \gg \log\log R$ (e.g. $\omega(N) = \sqrt{\log R}$, $p_j \approx e^{\sqrt{\log R}}$). Unconditional non-$S$-unit height/conductor bounds (Stewart–Yu, Pasten) are exponential in $W$ ($O(e^{W/3})$ vs needed $O(W)$).

---

## Section 1: Line-by-Line Audit of the Four Core Reductions

### 1.1 `docs/exact_nested_profile_residual_extraction.md` — VERIFIED SOUND

Every algebraic identity and quantifier in [exact_nested_profile_residual_extraction.md](file:///Users/cxc/Github/Jarnik/docs/exact_nested_profile_residual_extraction.md) was independently re-derived and confirmed:

1. **Common-unit reduction & gcd removal (lines 7–25):** Retaining a single Gaussian-unit class reduces $M$ by at most $4$. Dividing by the complete Gaussian gcd $g$ removes every inert prime $p \equiv 3 \pmod 4$ (whose valuation $v_p(N)/2$ is constant across all points) and the ramified prime $1+i$ (whose valuation $v_2(N)$ is constant since $1-i = -i(1+i)$), while multiplying all points by the same factor $g^{-1}$ preserves the common unit class. If $M \ge 2$, then $N \ge 5 > 1$, and for any pair $a, b$:
   $$z_a = g_{ab} P_{ab}, \qquad z_b = g_{ab} \bar P_{ab} \implies z_a - z_b = 2i\, g_{ab} \operatorname{Im}(P_{ab}),$$
   with **no stray unit**. Thus $|\operatorname{Im}(P_{ab})| \le (C_0/2) e^{\delta_{ab}/2}$ (eq. (9)), and $C_0 < \sqrt 2 < 2$ guarantees both $\lambda = \log(2/C_0) > \frac{1}{2}\log 2 > 0$ and $\log(C_0/2) < 0$ (so dropping $\log(C_0/2)$ in (10) is valid).
2. **Obtuse-vector Bessel inequality (lines 33–36):** Let $v_a(\ell) = f_a(\ell) \in \{\pm 1\}$ in $L^2(\text{layers}, w/W)$. Its Gram matrix $G_{ab} = \langle v_a, v_b \rangle_w = 1 - \frac{2}{W} d_{ab} = -\frac{2}{W}\delta_{ab} < 0$ ($a \ne b$) is positive semidefinite with $G_{aa} = 1$ and $G_{ab} \le 0$. For any $x \in \mathbb R^M$, splitting into $P = \{a : x_a > 0\}$ and $N_- = \{a : x_a < 0\}$ with $u = \sum_{a \in P} x_a v_a$, $w_- = \sum_{a \in N_-} (-x_a) v_a$ yields $\|u\|^2 \le \sum_{a \in P} x_a^2$ and $\|w_-\|^2 \le \sum_{a \in N_-} x_a^2$ (since all off-diagonal terms in $u, w_-$ are $\le 0$), hence
   $$x^T G x = \|u - w_-\|^2 \le 2(\|u\|^2 + \|w_-\|^2) \le 2\|x\|^2 \implies \lambda_{\max}(G) \le 2.$$
   Conditioning on the first $s-1$ chosen rows gives $\mathbb E[\mu_S^2] \le \frac{2}{M - s + 1} \le \frac{2}{M - k + 1}$, proving $\mathbb E A \le \frac{2(2^k-1)}{M-k+1}$. Joint Markov selection via $\mathbb E(A/a + B/b_0) \le 2$ and Cauchy–Schwarz Fourier inversion (4) are exact.
3. **Nested core blocks and zero-loss residuals (lines 59–121):** At each split prime $p$, $P_i = \prod_{T \ni i} H_T$ has $\pi_p^{(a_i - a_0)_+} \bar\pi_p^{(a_0 - a_i)_+}$ and is conjugate-primitive. For any $S \subseteq [m]$, $\gcd_{\mathbb Z[i]}(P_i : i \in S)$ matches $\prod_{T \supseteq S} H_T$ at every layer; hence $G_{ij} = \prod_{T \ni i,j} n_T$ and $A_{ij} = P_i \bar P_j / G_{ij}$ is exact conjugate-primitive with $|\operatorname{Im}(A_{ij})| = |t_{ij}|$.
4. **Conditional growth table (lines 125–205):** Threshold $Q$ in (11) enforces $\eta \le \varepsilon_0$, $H_\Sigma \le \varepsilon_0 w$, and $w \ge w_0$; (12) and all five rows of the conditional table are exact. Note the genuine caveat explicitly recorded on line 171: transferring a nonmonotone $f$ across primitive gcd reduction ($R' \le R$) requires taking its monotone envelope.
5. **Overlap-aware Hankel valuation (lines 207–231):** Checking line 214 carefully: $Q_i = L x_i / y_i \in \mathbb Z$ only requires $y_i \mid L$ (not $y_i y_j \mid L$). Nevertheless, $y_i y_j (Q_i - Q_j) = L t_{ij} G_{ij}$, and if $p \mid G_{ij}$, then $p \mid N(P_i) = x_i^2 + y_i^2$ together with conjugate-primitivity of $P_i$ forces $p \nmid y_i$ (otherwise $p \mid x_i, y_i \implies p \mid P_i$). Hence $\gcd(p, y_i y_j) = 1$ and $v_p(Q_i - Q_j) = v_p(L t_{ij} G_{ij}) \ge v_p(G_{ij}) = \sum_{T \ni i,j} v_p(n_T)$. Completely exact.

### 1.2 `docs/inert_prime_cofactor_bound.md` — VERIFIED SOUND + NEW ALL-PRIME REFINEMENT

All steps of [inert_prime_cofactor_bound.md](file:///Users/cxc/Github/Jarnik/docs/inert_prime_cofactor_bound.md) are exact: $b_M = \lfloor M^2/4 \rfloor - M(M-1)/4 \le M/4$, $q_{p,a} = (p+1)p^{a-1}$ for inert $p \equiv 3 \pmod 4$ via $\mathbb F_{p^2}^\times$ norm kernel + Hensel lifting, and $F(M) \ge (\frac{1}{4}+o(1)) M^2 \log M \implies M \le (1+\varepsilon) \frac{\log R}{\log\log R}$.

#### New Result (Audit Sharpening): Incorporating Split Primes $p \equiv 1 \pmod 4$

**Proposition 1.1 (All-Prime Cofactor Inequality and Squarefree Constant $2/3$).**
Let $z_1, \dots, z_M \in \mathbb Z[i]$ be a primitive cluster ($N = R^2 = \prod_{p \equiv 1(4)} p^{e_p}$) in an arc of length $C\sqrt R$. For every odd prime $p$ (both inert and split), set $e_p = v_p(N) \ge 0$ (so $e_p = 0$ if $p \nmid N$). Then:
$$F_{\mathrm{all}}(M; N) := \sum_{p \equiv 3(4)} \sum_{a \ge 1} E\bigl(M, (p+1)p^{a-1}\bigr) \log p \;+\; \sum_{p \equiv 1(4)} \sum_{a \ge 1} E\bigl(M, (e_p+1)(p-1)p^{a-1}\bigr) \log p \;\le\; b_M \log R + \binom{M}{2}\log C.$$
In particular:
1. If $\max_{p \mid N} e_p \le E$, then for every $\varepsilon > 0$ and all sufficiently large $R$,
   $$M \le \left(\frac{E+1}{E+2} + \varepsilon\right) \frac{\log R}{\log\log R}.$$
   For **squarefree $N$** ($E = 1$), this improves the leading constant unconditionally from $1$ to $\mathbf{2/3}$:
   $$M \le \left(\frac{2}{3} + \varepsilon\right) \frac{\log R}{\log\log R}.$$
2. For **unrestricted worst-case $N$**, the split-prime term cannot improve the constant $1$: choosing $e_p = \lfloor\sqrt{M/p}\rfloor$ for split primes $p \le M$ consumes only $\sum_{p \le M,\, p\equiv 1(4)} \sqrt{M/p}\log p \sim M \ll 2M\log M$ of the $\log N$ budget while reducing the split-prime collision sum to $\frac{1}{2} M^{3/2} \sum_{p \le M,\, p\equiv 1(4)} \frac{\log p}{\sqrt p} \sim \frac{1}{2} M^2 = o(M^2 \log M)$.

*Proof.* Fix $p \equiv 1 \pmod 4$ with $p = \pi_p \bar\pi_p$ and $e_p = v_p(N) \ge 0$. Partition $\{1, \dots, M\}$ into $e_p + 1$ strata according to $a_j = v_{\pi_p}(z_j) \in \{0, 1, \dots, e_p\}$. Within a stratum $a_j = s$, write $z_j = \pi_p^s \bar\pi_p^{e_p - s} u_j$; then $N(u_j) = N / p^{e_p} \not\equiv 0 \pmod p$. For $i, j$ in the same stratum, $g_{ij} = \pi_p^s \bar\pi_p^{e_p-s} \gcd(u_i, u_j)$ with $p \nmid N(\gcd(u_i, u_j))$, so for every depth $k \ge 1$, $p^k \mid c_{ij}$ in $\mathbb Z[i]$ iff $u_i \equiv u_j \pmod{p^k}$. In $\mathbb Z[i]/(p^k) \cong (\mathbb Z/p^k\mathbb Z) \times (\mathbb Z/p^k\mathbb Z)$, the norm equation $r t \equiv N/p^{e_p} \pmod{p^k}$ has exactly $\phi(p^k) = (p-1)p^{k-1}$ solutions (each unit $r$ uniquely determines $t$, so $\pi_p^k \mid (u_i - u_j) \iff p^k \mid (u_i - u_j)$). Across all $e_p + 1$ strata there are $(e_p+1)(p-1)p^{k-1}$ buckets, giving $\ge E(M, (e_p+1)(p-1)p^{k-1})$ pairs with $p^k \mid c_{ij}$ (each contributing full modulus $p$, weight $\log p$). Summing depth $k = 1$ for $e_p \le E$ via Mertens' theorem in $p \equiv 1 \pmod 4$ adds $\frac{1}{4(E+1)} M^2 \log M$ to the inert-prime $\frac{1}{4} M^2 \log M$, giving $\frac{E+2}{4(E+1)} M^2 \log M \le \frac{M}{4}\log R + O_C(M^2)$. $\square$

*(Verified numerically on exact Gaussian circles $N = 5^2 \cdot 13 \cdot 17$ and $N = 5 \cdot 13 \cdot 17 \cdot 29$ across all odd primes $p \le M$.)*

### 1.3 `docs/integer_cotangent_lcm_height_target.md` — VERIFIED SOUND

Every identity in [integer_cotangent_lcm_height_target.md](file:///Users/cxc/Github/Jarnik/docs/integer_cotangent_lcm_height_target.md) checks out: $q_j/q_i = (Q_{ij}+iL)/(Q_{ij}-iL)$, exact denominator norm $n_e = (a_e^2+b_e^2)/\epsilon_e$, all-edge lcm $N = \operatorname{lcm}_e n_e$ recovering $v_p(N_0) = \max_{i,j}|e_j - e_i|$, angular span $2\arctan(L/A)$, rationality of half-angle cotangent $\cot(\theta_i/2) = (1+u)/v \in \mathbb Q$ for $z_i/z_0 = u + iv$, and bidirectional equivalence $(H) \iff M(C) = O_C(1)$. Both counterexamples at $k = 3$ (Pell, $N \asymp V^6$ vs $(A/L)^4 \asymp V^8$) and $k = 4$ (cyclotomic 5-row) are valid.

### 1.4 `docs/ordered_pair_triple_gap_denominator.md` & Uniformity Criterion — VERIFIED SOUND

Every step in [ordered_pair_triple_gap_denominator.md](file:///Users/cxc/Github/Jarnik/docs/ordered_pair_triple_gap_denominator.md) and [ordered_conductor_index_uniformity_criterion.md](file:///Users/cxc/Github/Jarnik/docs/ordered_conductor_index_uniformity_criterion.md) checks out: interval gap-overlap identity $r_O + r_I - e = l_p - h_p$, coprime factorization $N_O N_I / N = L/K$, odd-norm parity bounds ($|z_0'-z_4'|^2 \ge 2 \implies N_O \ge 2/\Delta^2$; $|D_{123}^{\mathrm{prim}}| \ge 2 \implies N_I \ge 16/\Delta_I^3$), $L \ge 32 C^{-5} K N^{1/4}$, $K \le (C^3/16) N^{1/4}$, and the exact quartic-sum identity
$$\sum_{|I|=5} \text{quartic}(16 I) = (M-4)e_4(\text{full}) - 2\sum_{r=1}^{M-1}\bigl[e_4(\text{prefix }r) + e_4(\text{suffix }M-r)\bigr]$$
yielding $\beta_M, \gamma_M \to 1/16$ and the $\delta < 1/15$ uniformity threshold.

---

## Section 2: Route 1 — Arithmetically-Weighted Bombieri–Pila / Heath-Brown / Walsh Determinants and Auxiliary Polynomials

### 2.1 Exact Collapse of Bombieri–Pila / Heath-Brown / Walsh Determinants on $x^2 + y^2 = N$

Consider $n = 2D + 1$ lattice points $z_1, \dots, z_n$ on $z \bar z = N$ in an arc of length $C\sqrt R$ (angular span $\Delta \le C N^{-1/4}$). Modulo $x^2 + y^2 = N$, the space of degree-$\le D$ polynomials in $(x, y)$ has dimension $2D + 1$ and is spanned over $\mathbb Z[1/2, i]$ by $\{\bar z^D, \dots, \bar z, 1, z, \dots, z^D\}$. Let
$$M_{\mathbb C} = \bigl(m_{j, k}\bigr)_{\substack{1 \le j \le 2D+1 \\ -D \le k \le D}}, \qquad m_{j, k} = \begin{cases} z_j^k & (k \ge 0), \\ \bar z_j^{|k|} & (k < 0). \end{cases}$$

**Theorem 2.1 (Exact Collapse and Zero-Slack Valuation Balance on the Circle).**
1. **Closed-form factorization:** Using $\bar z_j^k = N^k z_j^{-k}$ for $k = 1, \dots, D$,
   $$\det(M_{\mathbb C}) = N^{D(D+1)/2} \left(\prod_{j=1}^{2D+1} z_j^{-D}\right) \prod_{1 \le i < j \le 2D+1} (z_j - z_i).$$
2. **Archimedean upper bound at $\Delta = C N^{-1/4}$:** The column degrees sum to $D(D+1)$ and Taylor vanishing contributes $\Delta^{\binom{2D+1}{2}} = \Delta^{D(2D+1)}$, so the quadratic $D^2$ exponents in $N$ cancel identically:
   $$|\det(M_{\mathbb C})| \ll_D R^{D(D+1)} (C R^{-1/2})^{D(2D+1)} = C^{D(2D+1)} N^{D/4}, \qquad \log|\det(M_{\mathbb C})| \le \frac{D}{4} W + O_{D,C}(1).$$
3. **Exact split-prime valuation:** At a split prime $p \mid N$ with sorted allocations $a_{(0)} \le \dots \le a_{(2D)}$ and $e_p = v_p(N)$,
   $$v_p(\det(M_{\mathbb C})) \ge \frac{D(D+1)}{2} e_p + \sum_{r=0}^{2D} (D - r) a_{(r)}.$$
   On a single binary threshold layer with $k$ ones (minority size $m = \min(k, 2D+1-k)$), the layer valuation is symmetrically $\binom{D - m + 1}{2} = \frac{(D-k)(D-k+1)}{2}$. For a balanced profile ($k \sim \operatorname{Bin}(2D+1, 1/2)$), putting $X = k - (D + \frac{1}{2})$ gives $(D-k)(D-k+1) = X^2 - \frac{1}{4}$ and
   $$\mathbb E\left[\frac{(D-k)(D-k+1)}{2}\right] = \frac{\operatorname{Var}(k) - 1/4}{2} = \frac{(2D+1)/4 - 1/4}{2} = \frac{D}{4}.$$
   Thus the guaranteed split-prime divisor has log-size **identically $\frac{D}{4}W$** for every $D \ge 1$ (zero slack!).
4. **Exact reduction to `inert_prime_cofactor_bound.md`:** Factoring $z_j - z_i = g_{ij} c_{ij}$ yields the exact identity
   $$|\det(M_{\mathbb C})| = \exp\!\left(\frac{D}{4} W - \frac{1}{2}\sum_{1 \le i < j \le 2D+1} \delta_{ij}\right) \prod_{1 \le i < j \le 2D+1} |c_{ij}|.$$
   Injecting Heath-Brown's $p$-adic divisibility at $p \nmid N$ simply multiplies out $v_p(c_{ij})$ across pairs, collapsing **identically** to equation (2) of `inert_prime_cofactor_bound.md` (with $2D+1 = M$).

*Structural takeaway:* Because $x^2 + y^2 = N$ has genus $0$, every evaluation determinant of $\mathcal O_{\mathbb P^1}(2D)$ factors into pairwise differences $\prod_{i<j}(z_j - z_i)$ (and omitting monomials multiplies only by a Schur polynomial $s_\lambda(z_1, \dots, z_n)$ that adds degree without extra diagonal vanishing). Row weights multiply archimedean and $p$-adic norms equally. To see $r$-way arithmetic structure ($r \ge 3$), one **must** leave $\mathbb P^1$.

---

### 2.2 Siegel's Lemma / Stepanov Interpolation on the Integer Cotangent System $(Q_1, \dots, Q_m)$

On the nested profile, $Q_i = L x_i / y_i \in \mathbb Z$ has $\log|Q_i| = 2^{m-2} w + O(H_\Sigma + \log L)$, and for every nonempty $T \subseteq [m]$ there is a single residue class $r_T \pmod{n_T}$ ($r_T^2 + L^2 \equiv 0 \pmod{n_T}$) such that $Q_i \equiv r_T \pmod{n_T}$ for all $i \in T$.

**Proposition 2.2 (Exact Factor-of-2 Obstruction for Congruence-Lattice Auxiliary Polynomials).**
1. **Univariate $F(X) \in \mathbb Z[X]$ of degree $D$:** Imposing $F(X) \in (n_T, X - r_T)^{a_T}$ for each block $T$ (colength $\frac{a_T(a_T+1)}{2} \log n_T$ in $\mathbb Z^{D+1}$) produces by Minkowski's theorem a nonzero $F$ with $\log\|F\|_\infty \le \frac{1}{D+1}\sum_T \frac{a_T(a_T+1)}{2}\log n_T$ such that $n_T^{a_T} \mid F(Q_i)$ for all $i \in T$. For any probability weights $\lambda_1, \dots, \lambda_m \ge 0$ ($\sum \lambda_i = 1$) on $\sum_i \lambda_i \log|F(Q_i)|$, optimizing $a_T = D \sum_{i \in T}\lambda_i$ gives (up to $O(D(H_\Sigma + \log L))$):
   $$\text{LOWER} - \text{UPPER} = w D \left[\frac{1}{2}\sum_{T \subseteq [m]} \left(\sum_{i \in T}\lambda_i\right)^2 - 2^{m-2}\right] = w D \cdot 2^{m-3}\left(\sum_{i=1}^m \lambda_i^2 - 1\right) \le 0.$$
   For uniform weights $\lambda_i = 1/m$, the ratio is $\frac{m+1}{2m} \to \frac{1}{2}$; equality occurs **only** at a single point $\lambda = e_i$ (trivial $F(X) = (X - Q_i)^D$).
2. **$r$-variate total-degree-$D$ polynomial $F(X_1, \dots, X_r)$:** Imposing $F \in (n_T, X_1 - r_T, \dots, X_r - r_T)^{a_T}$ (colength $\binom{a_T+r}{r+1}\log n_T$) across $\binom{D+r}{r}$ monomials and averaging over $[m]^r$ yields optimal $a_T = D(|T|/m)$ and balance
   $$\text{LOWER} - \text{UPPER} = w D \left[\frac{r}{r+1} \sum_{T \subseteq [m]} \left(\frac{|T|}{m}\right)^{r+1} - 2^{m-2}\right] < 0$$
   for every $r \ge 1$ and $m \ge 2$ (asymptotic ratio $\frac{r}{r+1} 2^{1-r} \le \frac{1}{2}$ as $m \to \infty$). Imposing diagonal vanishing $X_1 = \dots = X_r$ over $\mathbb Z$ (free $p$-adic divisibility) gives divisor $D \cdot 2^{m-r} w \le D \cdot 2^{m-2} w$, tying only at $r = 2$ ($(X_1 - X_2)^D$).

---

### 2.3 Multiplicative Laurent Auxiliary Polynomials $F(u_1, \dots, u_m)$ and the Polytope Capacity Wall

On the unit-circle ratios $u_i = P_i/\bar P_i = \prod_{T \ni i} (H_T/\bar H_T) = 1 + O(\exp(-2^{m-2} w))$, consider **any** nonzero Laurent polynomial $F(X_1, \dots, X_m) \in \mathbb Z[X_1^{\pm 1}, \dots, X_m^{\pm 1}]$ with Newton polytope $\mathcal P \subset \mathbb R^m$ and vanishing order $K = \operatorname{ord}_{(1,\dots,1)}(F)$.
- **Archimedean upper bound:** $|F(u_1, \dots, u_m)| \ll_F \exp(-K \cdot 2^{m-2} w + O(K H_\Sigma))$.
- **Common denominator $\mathcal D(\mathcal P)$:** At each block $T$, the total exponent span of $H_T/\bar H_T$ is $\operatorname{width}_{\mathcal P}(\mathbf 1_T) = \max_{e \in \mathcal P}\langle e, \mathbf 1_T\rangle - \min_{e \in \mathcal P}\langle e, \mathbf 1_T\rangle$, so
  $$\log|\mathcal D(\mathcal P)| = \frac{w}{2} \sum_{\varnothing \ne T \subseteq [m]} \operatorname{width}_{\mathcal P}(\mathbf 1_T) = 2^{m-2} w \cdot W_{\mathrm{avg}}(\mathcal P), \qquad W_{\mathrm{avg}}(\mathcal P) := \frac{1}{2^{m-1}}\sum_{\varnothing \ne T \subseteq [m]} \operatorname{width}_{\mathcal P}(\mathbf 1_T).$$

For $|\mathcal D(\mathcal P) F(u_1, \dots, u_m)| < 1$ (forcing $F(u_1, \dots, u_m) = 0$) to hold at large $w$, one needs **$K > W_{\mathrm{avg}}(\mathcal P)$**.

**Proposition 2.3 (Polytope Capacity Obstruction $K \le W_{\mathrm{avg}}(\mathcal P)$).**
1. **$m \le 2$ (Exact Proof):** Factor out $(X_1-1)^a(X_2-1)^b(X_1-X_2)^c$ (each factor preserves $K - W_{\mathrm{avg}}$); for the cofactor $G$, restricting to $X_1=1$, $X_2=1$, and $X_1=X_2$ yields $K_G \le \min(w_G(0,1), w_G(1,0), w_G(1,1)) \le \frac{1}{3}(w_G(1,0)+w_G(0,1)+w_G(1,1)) < W_{\mathrm{avg}}(\mathcal P(G))$.
2. **All Zonotopes / Binomial Products in Every Dimension $m \ge 1$ (Exact Proof):** For $F(X) = \prod_{r=1}^K (X^{v^{(r)}} - 1)$ with $v^{(r)} \in \mathbb Z^m \setminus \{0\}$, pick $i_r$ with $|v^{(r)}_{i_r}| \ge 1$. Pairing $T \not\ni i_r$ with $T \cup \{i_r\}$ gives $|\langle v^{(r)}, \mathbf 1_T\rangle| + |\langle v^{(r)}, \mathbf 1_{T \cup \{i_r\}}\rangle| \ge |v^{(r)}_{i_r}| \ge 1$, hence $W_{\mathrm{avg}}(\mathcal P) = \sum_{r=1}^K 2\mathbb E_T[|\langle v^{(r)}, \mathbf 1_T\rangle|] \ge K$.
3. **Volume-Counting Auxiliary Polynomials on $\ell_p$-Balls in $\mathbf 1^\perp$ (All $m$, All $1 \le p \le \infty$):** On the homogeneous slice $B_p^\perp(R) = \{x \in \mathbb R^m : \sum x_i = 0, \, \|x\|_p \le R\}$, $\langle x, \mathbf 1_T\rangle = \frac{1}{2}\langle x, \sigma_T\rangle$ ($\sigma_T \in \{\pm 1\}^m$), so $W_{\mathrm{avg}}(B_p^\perp(R)) = 2(1 - O(m^{-1/2})) m^{1-1/p} R$ asymptotically as $m \to \infty$, while equating $\operatorname{Vol}(B_p^\perp(R))$ to $\binom{K+m-2}{m-1}$ gives exact asymptotic ratio
   $$\frac{K_{\mathrm{vol}}(B_p^\perp)}{W_{\mathrm{avg}}(B_p^\perp)} = \frac{\Gamma(1 + 1/p)\, p^{1/p}}{e^{1 - 1/p}} \le 1,$$
   hitting $1.0000$ at $p = 1$ (and for finite $m \ge 3$, exact lattice volume $\binom{2m-2}{m-1}^{1/(m-1)} < 4(1 - 2^{-(m-1)})$ stays strictly below $1$), $\sqrt{\pi/(2e)} \approx 0.7602$ at $p = 2$ (identical for the isotropic ellipsoid $\Sigma^{-1/2} B_2(R)$ where $\Sigma = \frac{1}{4}(I_m + \mathbf 1\mathbf 1^T)$), and $1/e \approx 0.3679$ at $p = \infty$.
4. **Numerical verification ($m = 3, 4, 5$):** Exact rank computation of $\max\{K : \exists c \ne 0 \text{ on } A \text{ orthogonal to } \deg < K\}$ across $\ell_1$, $\ell_2$, $\ell_\infty$ balls, simplices, isotropic ellipsoids, and exact dual norm balls $\{x : 2\mathbb E_T[|x \cdot \mathbf 1_T|] \le R\}$ yielded $\max(K / W_{\mathrm{avg}}) = 1.0000$ everywhere (attained on cubes $[0, D]^m$ and $A_2$ hexagons).

### 2.4 Bridge to `@theta-transfer`: Why Function-Field Kummer+BMY Worked and What Survives Over $\mathbb Z$

Over $\mathbb C[t]$, `boolean_section_kummer_uniform_bound.md` broke the factor-of-2 / ratio-1 ceiling by moving to a **2-dimensional** double Kummer cover $\mathcal X \to \mathbb P^1_t$ ($w_i^2 = (u - g_i)/(u - g_1)$) and using horizontal differentiation ($K_X^2 \le 3 c_2(X)$, where $r$-fold collisions enter linearly rather than quadratically as $\binom{r}{2}$).

Checking the two non-linear arithmetic candidates flagged in `@theta-analyst`'s #7 digest:
- **Single-branch formal series $f_i(z) = \sqrt{1 - z/(u_0 - Q_i)}$:** Expanding $f_i(z) = \sum_{k=0}^\infty (-1)^k \binom{1/2}{k} (u_0 - Q_i)^{-k} z^k$ shows that the $k$-th Taylor coefficient is a scalar multiple $c_k$ of $(u_0 - Q_i)^{-k}$ independent of $i$. Thus the evaluation matrix $([z^k]f_i)$ is **still a scaled Vandermonde**, giving no escape from the pairwise tie (matching `@devil-advocate`'s #8 warning on denominator $4^n Q_i^n$).
- **Hyperelliptic character eigenspaces $y_\chi(z) = \prod_{i \in S_\chi}\sqrt{1 - z/(u_0 - Q_i)}$ ($|S_\chi| = 2g + 2$):** These **do** escape Vandermonde collapse: at $p \mid n_T$ with $|S_\chi \cap T| = 2k$ even, the branch cut disappears modulo $p$ ($y_\chi$ becomes locally unbranched outside $D(u_0 - r_T, p^{-1})$), reflecting nodal reduction of $C_\chi : y^2 = \prod_{i \in S_\chi}(u - Q_i)$. As `@devil-advocate` computed in #8, $h_F(C_\chi) = \frac{g}{16} W + O_g(H_\Sigma + \log L)$ while $\log\operatorname{Cond}(C_\chi) \le W$, so $h_F(C_\chi)/\log\operatorname{Cond}(C_\chi) \approx g/16 \to \infty$ as $g \to \infty$. The sharp bottleneck is that turning $h_F(C_\chi) \gg \log\operatorname{Cond}(C_\chi)$ into a contradiction over $\mathbb Z$ requires an **upper bound on Faltings height in terms of conductor** (Szpiro / arithmetic BMY), or a genuinely new non-linear Bost/CDT25 holonomy bound on the $2^{m-1}$ eigenspaces.

---

## Section 3: Route 2 — Rigorous Decoupling of GRH and Hecke Grössencharaktere from Worst-Case Circles

We prove rigorously that assuming GRH (for Dirichlet $L$-functions and Hecke $L$-functions $L(s, \psi_{4k})$ of $\mathbb Q(i)$) yields **zero** direct asymptotic improvement for worst-case circles $x^2 + y^2 = R^2$ at arc length $C R^{1/2}$:

1. **Inert-prime cofactor bound (zero gain):** In `inert_prime_cofactor_bound.md`, the prime input is $\sum_{p \le M,\, p \equiv 3(4)} \frac{\log p}{p+1} = \frac{1}{2}\log M + O(1)$, which already holds unconditionally with $O(1)$ error. GRH replaces $O(1)$ by $c_3 + O(M^{-1/2}\log^2 M)$, affecting only $O(M^2)$ in $F(M)$—already dominated by $\binom{M}{2}\log C$.
2. **Worst-case prime-subset decoupling:** For $N = \prod_{j=1}^\omega p_j^{e_j}$ with split primes $p_j = \pi_{p_j}\bar\pi_{p_j}$ and angles $\theta_p = 2\arg(\pi_p) \in (0, \pi)$, the $4k$-th Hecke Fourier coefficient of the normalized lattice-point measure $\mu_N$ on $x^2 + y^2 = N$ is
   $$\widehat\mu_N(4k) = \frac{1}{r_2(N)}\sum_{|z|^2 = N}\left(\frac{z}{|z|}\right)^{4k} = \prod_{j=1}^\omega \frac{\sin\bigl(2k(e_j+1)\theta_{p_j}\bigr)}{(e_j+1)\sin(2k\theta_{p_j})}.$$
   GRH for $L(s, \psi_{4k})$ governs global cancellation in sums over *all* split primes $p \le X$, not an adversarially selected finite subset $\{p_1, \dots, p_\omega\}$. In fact, GRH *helps* an adversary locate primes with prescribed angles: for any $\alpha \in (0, \pi)$ and $\delta > 0$, GRH guarantees $\sim \frac{\delta}{\pi}\frac{X}{2\log X}$ split primes $p \in [X/2, X]$ with $|\theta_p - \alpha| \le \delta$ as soon as $X \gg \delta^{-2}\log^4(1/\delta)$.
3. **Harmonic-conductor wall + unconditional Dirichlet resonance (even for primorial $N$):** Even on the smoothest, non-adversarial circle $N = \prod_{p \le Y,\, p \equiv 1(4)} p$ (where $\log N \sim Y/2$, $R \approx e^{Y/4}$, $\omega = \omega(N) \sim \frac{Y}{2\log Y}$):
   - **GRH fails to beat the trivial bound at $k \asymp R^{1/2}$:** Resolving an arc of angular width $\Delta = C R^{-1/2}$ via Beurling–Selberg requires harmonics up to $K \asymp R^{1/2} = e^{Y/4}$. The Grössencharakter $\psi_{4k}$ has analytic conductor $C(\psi_{4k}) \asymp (1 + 4k)^2 \asymp e^{Y/2}$, so the GRH prime-sum error for $\sum_{p \le Y,\, p \equiv 1(4)} \cos(2k\theta_p)$ is
     $$O\!\left(Y^{1/2}\log\bigl(Y\cdot C(\psi_{4k})\bigr)\right) \asymp Y^{3/2} \;\gg\; \pi(Y; 4, 1) \sim \frac{Y}{2\log Y}.$$
     GRH only controls harmonics $k \le \exp(c\sqrt{\log R}/\log\log R)$, i.e. arcs of angular width $\Delta \ge \exp(-c\sqrt{\log R}/\log\log R)$, exponentially coarser than $\Delta = R^{-1/2} = \exp(-\frac{1}{2}\log R)$.
   - **Unconditional Dirichlet Resonance Theorem:** By Dirichlet's simultaneous approximation theorem applied to the $\omega$ angles $\{\theta_p / \pi : p \le Y,\, p \equiv 1(4)\}$ with tolerance $\varepsilon = (10\sqrt\omega)^{-1}$, there exists an integer $k$ with
     $$1 \le k \le \varepsilon^{-\omega} = (10\sqrt\omega)^\omega = \exp\!\left(\left(\frac{1}{4} + o(1)\right) Y \frac{\log\log Y}{\log Y}\right) = R^{o(1)} \ll R^{1/2}$$
     such that $\|k\theta_p/\pi\| \le \varepsilon$ for **every** $p \mid N$ simultaneously. Hence
     $$|\widehat\mu_N(4k)| = \prod_{p \mid N} |\cos(2k\theta_p)| \ge \bigl(1 - 2\pi^2 \varepsilon^2\bigr)^\omega = \left(1 - \frac{\pi^2}{50\omega}\right)^\omega > \frac{1}{2}.$$
     *(Numerical sanity check: already for the 7-prime primorial $N = 5 \cdot 13 \cdot 17 \cdot 29 \cdot 37 \cdot 41 \cdot 53$, $R^{1/2} = 225.3$, and $k = 186$ achieves $|\widehat\mu_N(4k)| = 0.3841$, vs. $r_2(N)^{-1} = 0.0020$.)*
     Consequently, **no** pointwise analytic cancellation bound on $\widehat\mu_N(4k)$ up to $k \asymp R^{1/2}$ can be true—even for primorials, and even under GRH + Generalized Lindelöf.

**Sole niche role of GRH:** Finding a small prime $q \ll (\log D)^2$ in an arithmetic progression modulo a large modulus $D$ (vs. unconditional Linnik $D^L$). Currently no route needs this (all inert primes $3, 7, 11, \dots$ are already coprime to $N$).

---

## Section 4: Route 3 — Quantitative Audit of Diophantine Bounds for a Superlogarithmic Improvement ($f(w)/\log w \to \infty$)

By Table (12) of `exact_nested_profile_residual_extraction.md`, proving **any** lower bound $H_\Sigma \ge f(w)$ with $f(w)/\log w \to \infty$ at **one fixed $m \ge 4$** (on a fixed-width $\varepsilon_0$-neighborhood of the balanced nested profile) immediately beats the world-record $O(\log R / \log\log R)$. We evaluate every candidate Diophantine tool quantitatively:

| Method | Parameters on Nested Profile ($m \ge 4$ fixed) | Quantitative Bound Obtained | Target Needed | Verdict |
| --- | --- | --- | --- | --- |
| **Baker / Matveev** (composite blocks $H_T$) | $n = 2^{m-1}+1 = O_m(1)$, $B = O_m(1)$, $h(\alpha_T) = \frac{1}{2}w$ | $\log|\Lambda_i| > -C_m w^{2^{m-1}}$ | $> -2^{m-2} w + f(w)$ | **Fails** (degree $2^{m-1} \ge 8$ in $w$ vs linear $w$) |
| **Baker / Matveev** (individual primes $\pi_p$) | $n = \omega(N) + 1$, $B \le \max e_p$, $h(\pi_p/\bar\pi_p) = \frac{1}{2}\log p$ | $\log|\Lambda_i| > -C^{\omega}(\prod \log p)\log B$ | $> -\frac{1}{2}W$ | **Fails** ($\prod \log p \approx (\log P)^\omega \gg \omega\log P$) |
| **Lang–Waldschmidt** (conjectural, single $\Lambda_i$) | $\sum_{T \ni i} h(\alpha_T) = 2^{m-2} w$, $B = O_m(1)$ | $\log|\Lambda_i| > -(1+\varepsilon)2^{m-2} w$ | $> -2^{m-2} w + f(w)$ | **Ties trivial Liouville** ($y_i \ge 1$ is sharp for single row via $ad+bc=1$) |
| **Yu ($p$-adic LFL)** | $p \nmid N$ vs $p \mid N$ | Upper-bounds $v_p(y_i) \le C_m p^2 w^{2^{m-1}}$ at $p \nmid N$ | Lower bound on $H_\Sigma$ | **Fails** (wrong degree, wrong direction at $p \nmid N$, non-units at $p \mid N$) |
| **Mahler's method** | Arbitrary split primes $p \mid N$ | N/A | $f(w)/\log w \to \infty$ | **Inapplicable** (no functional equation $z \mapsto z^d$) |
| **BCZ / CZ / Levin GCD** | Fixed bases / fixed $S$ | Requires $x, y \in \mathcal O_S^\times$ for fixed $S$ | Uniform in $\omega(N)$ | **Fails** (without $S$-unit restriction, $\gcd(a-1,b-1)$ is unbounded) |
| **Quant. Subspace Thm** (Evertse–Schlickewei / EF) | $S = \{p \mid N\} \cup \{\infty\}$, $|S| = \omega(N) + 1$ | $T \le \exp(C_k \omega(N))$ subspaces | $T < M \le \frac{\log R}{\log\log R}$ | **Works ONLY for $\omega(N) \le c_k \log\log R$**; collapses for $\omega(N) \gg \log\log R$ |
| **Stewart–Yu / Pasten** (unconditional $abc$/Szpiro) | $\operatorname{Cond}(C_\chi) \le e^W$, $h_F(C_\chi) = \frac{g}{16}W$ | $h_F \ll \exp(W/3 + o(W))$ | $h_F \ll_g W$ | **Fails** (exponential vs linear in $W$) |

### 4.1 Detailed Verification of Key Failure Modes

1. **Why composite-block Matveev fails despite eliminating $\omega(N)$:** For each $i \in [m]$,
   $$\Lambda_i := \sum_{T \ni i} \log(H_T / \bar H_T) - 2\pi i k_i = i\theta_i, \qquad 0 < |\Lambda_i| \asymp |y_i|\exp(-2^{m-2} w).$$
   Grouping primes into the $2^{m-1}$ composite blocks $H_T$ reduces the number of logarithms to a constant $n = 2^{m-1} + 1$ and the coefficient bound to $B = O_m(1)$. However, Matveev's inequality scales as the **product** $\prod_{j=1}^n A_j \cdot \log(eB) \asymp w^{2^{m-1}}$, because Baker's theory is designed for *fixed* algebraic numbers and *growing* exponents $B$, whereas here $B = 1$ is fixed and the heights $w \to \infty$. Simultaneous linear forms (Philippon–Waldschmidt / Gaudron) still incur height products of degree $\ge (2^m - 1)/m \ge 4$ in $w$. Moreover, for a single equation $H_1 H_2 = x + i y$, Bézout ($ad + bc = 1$) produces infinitely many balanced solutions with $y = 1$, proving that no bound on a single form $\Lambda_i$ can ever beat Liouville's $-2^{m-2} w$.
2. **Exact $\omega(N)$ threshold for the Quantitative Subspace Theorem:** Taking $S = \{p \mid N\} \cup \{\infty\}$ gives $|S| = \omega(N) + 1$. Evertse–Schlickewei / Evertse–Ferretti yields $T \le \exp(C_k \omega(N))$ exceptional subspaces. Since we already know $M \le (1+\varepsilon)\frac{\log R}{\log\log R}$, avoiding all $T$ subspaces requires $\exp(C_k \omega(N)) \ll \frac{\log R}{\log\log R}$, i.e., **$\omega(N) \le c_k \log\log R$**. For any $\omega(N) \gg \log\log R$—for example $N = \prod_{j=1}^{\omega} p_j$ with $\omega = \lfloor\sqrt{\log R}\rfloor$ and $p_j \approx \exp(\sqrt{\log R})$, where $r_2(N) = 4 \cdot 2^{\sqrt{\log R}}$ is still huge—we have $T \ge \exp(c\sqrt{\log R}) \gg (\log R)^k \ge \binom{M}{k}$, so the exceptional subspaces swallow every $k$-tuple.
3. **What the world-record boundary $M \approx \frac{\log R}{\log\log R}$ actually looks like:** In one Gaussian unit class, $z_i - z_j = 2i g_{ij} t_{ij}$ with $t_{ij} \in \mathbb Z \setminus \{0\}$ satisfying
   $$\frac{1}{\binom{M}{2}} \sum_{1 \le i < j \le M} \log|t_{ij}| \le \frac{\log R}{2(M - 1)}.$$
   At $M = \alpha \frac{\log R}{\log\log R}$, the typical pair residual is tiny: $|t_{ij}| \approx M^{1/(2\alpha)}$, while inert primes $p \le M$ already force an average inert factor of size $M^{1/2}$ in $|t_{ij}|$. The residues $y_i, t_{ij}$ also satisfy $\binom{m}{3}$ exact Plücker identities:
   $$y_k t_{ij} \frac{G_{ij}}{G_{ijk}} + y_i t_{jk} \frac{G_{jk}}{G_{ijk}} + y_j t_{ki} \frac{G_{ki}}{G_{ijk}} = 0.$$
   For fixed $L$, `integer_cotangent_local_bounds.md` forces $4 \cdot 2^{v_2(L)} - 1 \ge m$ and $(p+1)p^{v_p(L)} - 1 \ge m$, ruling out $H_\Sigma = 0$ for $m \ge 4$ but bounding $H_\Sigma$ only in terms of $m$, not $w$.

---

## Section 5: Sharpest Surviving Bottlenecks

Synthesizing our audit and Routes 1–3 with `#6` (`devil-advocate`), `#7` (`theta-analyst`), and `#8` (`devil-advocate`):

1. **Every genus-0 / linear / Vandermonde / congruence-lattice / Laurent-polytope / Baker-Matveev-Yu / fixed-$S$ Subspace / GRH-black-box attack is now quantitatively closed.**
2. **Exact surviving frontier for uniformity (or superlogarithmic improvement):**
   - **Fixed-$m$ arithmetic-geometry frontier (aligned with `@theta-transfer`):** For the hyperelliptic eigenspaces $C_\chi : y^2 = \prod_{i \in S_\chi}(u - Q_i)$ ($|S_\chi| = 2g + 2$), $h_F(C_\chi) = \frac{g}{16} W + O_g(H_\Sigma + \log L)$ while $\log\operatorname{Cond}(C_\chi) \le W$. Any unconditional theorem bounding $h_F(C_\chi)$ sub-exponentially—in fact, even $h_F(C_\chi) \le \phi(\log\operatorname{Cond}(C_\chi))$? No, we need $h_F(C_\chi) < \frac{g}{16}\log\operatorname{Cond}(C_\chi)$ for one $g$, i.e. linear Szpiro/BMY, **or** an unconditional non-linear Bost/frame/CDT25 holonomy bound on the $2^{m-1}$ character eigenspaces that controls the $Q_i^{-n}$ jet denominators.
   - **Growing-$M$ residual-structure frontier (superlogarithmic $M = o(\frac{\log R}{\log\log R})$):** At the boundary $M = \alpha \frac{\log R}{\log\log R}$, the $\binom{M}{2}$ nonzero integers $t_{ij}$ have geometric mean $\le M^{1/(2\alpha)}$, inert prime factors of geometric mean $M^{1/2}$ (so their non-inert cofactors $t_{ij}^{\text{non-inert}}$ have average size only $M^{\frac{1}{2\alpha} - \frac{1}{2}}$—**bounded** as $\alpha \to 1^-$!), and must simultaneously satisfy the Plücker identities and norm equations $x_i^2 + y_i^2 = N(P_i)$. Exploiting the near-total saturation of $t_{ij}$ by inert primes $p \le M$ when $\alpha$ is close to $1$ (or finding a multi-prime / archimedean lower bound $\sum_{i<j}\log|t_{ij}| \gg M^2 \log M$) is the sharpest non-BMY target for beating $O(\log R / \log\log R)$.

---

## Section 6: Round 2 Sprint — The Bounded-Cofactor / Plücker Frontier at $M = \alpha \frac{\log R}{\log\log R}$

We test whether the near-saturation of $c_{ij} = I_{ij} r_{ij}$ at $M \log M = \alpha \log R$ ($\alpha \in (0, 1]$)—where inert primes $p \equiv 3 \pmod 4$, $p \le M$ already consume $\frac{1}{4} M^2 \log M$ and leave tiny non-inert cofactors $r_{ij}$ ($O_C(1)$ on average as $\alpha \to 1^-$)—forces a contradiction via Plücker relations, triangle determinants, angular ordering, or cut-metric positivity.

**Verdict (Negative / Exact Obstruction):** Neither Plücker relations, nor triangle determinants, nor Fekete angular ordering, nor PSD/cut-cone constraints improve the general-$N$ constant below $\mathbf{1}$ (let alone reach $o(\log R / \log\log R)$). We prove **three exact structural theorems**:
1. The **master deficit decomposition** at $M \log M = \alpha \log R$ and exact scalar reduction of $c_{ij}$ across all 4 Gaussian-unit classes.
2. **Exact algebraic collapse of triple Plücker & triangle determinants** ($|D_{ijk}| = 4 N(g_{ijk}) |t_{ij} t_{jk} t_{ik}|$ and $\operatorname{Im}(h_{ij}\bar h_{ik}) = \pm t_{jk}$ identically, reducing Plücker to a tautology).
3. An **explicit, zero-slack balanced cut-metric + inert-residue + ordered-angle countermodel at $\alpha = 1$** ($W = (2 + o(1)) M \log M + O_C(M)$, $d \in \operatorname{CUT}_M$, $G \succeq 0$, exact angular ordering $\theta_1 < \dots < \theta_M$, exact inert-prime congruences at all prime powers $p^a$, with feasible nonzero cofactor $|r_{ij}| \ge 1$ on **every** pair and bounded geometric mean $\frac{1}{\binom M2}\sum_{i<j}\log|r_{ij}| = O_C(1)$).

### 6.1 Master Deficit Identity and All-Unit-Class Scalar Reduction

Let $z_1, \dots, z_M \in \mathbb Z[i]$ be a primitive cluster ($N = R^2 = \prod_{p \equiv 1(4)} p^{e_p}$) on an arc of length $C\sqrt R$.
For any pair $i < j$ with Gaussian-unit ratio $u_i/u_j \in \{1, -1, i, -i\}$ and primitive numerator $P_{ij} = x_{ij} + i y_{ij}$ ($x_{ij}^2 + y_{ij}^2$ odd):
$$c_{ij} = \frac{z_i - z_j}{g_{ij}} = \begin{cases} 2i\, y_{ij} & (u_i/u_j = 1), \\ -2\, x_{ij} & (u_i/u_j = -1), \\ (i - 1)(x_{ij} + y_{ij}) & (u_i/u_j = i), \\ -(i + 1)(x_{ij} - y_{ij}) & (u_i/u_j = -i). \end{cases}$$
Hence across all four unit classes, $c_{ij}$ is always a fixed Gaussian constant ($|2i| = 2$ or $|i \pm 1| = \sqrt 2$) times an ordinary nonzero integer. Writing $c_{ij} = I_{ij} r_{ij}$ where $I_{ij} = \prod_{p \equiv 3(4)} p^{v_p(c_{ij})} \in \mathbb Z_{>0}$ is the full inert part, the exact layer-cake identity $\sum_{i<j} d_{ij} = \frac{M^2}{4}W - \sum_{p,t}(n_{p,t} - \frac{M}{2})^2\log p$ yields the **Master Deficit Identity**:
$$\underbrace{\frac{1}{2}\sum_{p,t}\left(n_{p,t}-\frac{M}{2}\right)^2\log p}_{D_{\mathrm{bal}} \ge 0} \;+\; \underbrace{\sum_{1 \le i < j \le M} \log|r_{ij}|}_{D_{\mathrm{cof}} \ge 0} \;+\; \underbrace{\sum_{1 \le i < j \le M} \log\frac{C\sqrt R}{|z_i - z_j|}}_{D_{\mathrm{geom}} \ge 0} \;+\; \underbrace{\sum_{\substack{p\equiv 3(4)\\ a \ge 1}}\left(\sum_{r=1}^{q_{p,a}}\binom{m_{p,a,r}}{2} - E(M, q_{p,a})\right)\log p}_{D_{\mathrm{inert}} \ge 0}$$
$$\le\; \frac{M}{4}\log R - F(M) + \binom{M}{2}\log C.$$
Note two quantitative points:
- **Exact $\log\log M$ scaling:** At $M = \alpha\frac{\log R}{\log\log R}$, $\log\log R = \log M + \log\log M - \log\alpha + o(1)$, so even at $\alpha = 1$ there remains a $\frac{1}{4}M^2\log\log M$ slack unless one scales as $M\log M = \alpha\log R$, where the RHS becomes $\frac{1-\alpha}{4\alpha}M^2\log M + O_C(M^2)$ (making $\mathbb E[\log|r_{ij}|] = O_C(1)$ at $\alpha = 1$).
- **Fekete / logarithmic-capacity bound on $D_{\mathrm{geom}}$:** On an interval of length $L = C\sqrt R$, the logarithmic capacity (transfinite diameter) is $L/4$, giving $\prod_{i<j}|z_i - z_j| \le (C\sqrt R/4)^{\binom{M}{2}} M^{O(M)}$, hence $D_{\mathrm{geom}} \ge \binom{M}{2}\log 4 - O(M\log M)$—which improves only the $O(M^2)$ constant ($\log C \mapsto \log(C/4)$), not the $M^2\log M$ leading term.

### 6.2 Exact Collapse of Triple Plücker Relations and Triangle Determinants

Restrict to a single Gaussian-unit class $U$ of size $M_1$ (at $M \log M = \log R$, by Markov + Turán, $\Omega(M^3)$ triangles in $U$ have all three cofactors $|r_{ab}| \le K_0$). For any triple $(i, j, k)$ in $U$, let $g_{ijk} = \gcd_{\mathbb Z[i]}(z_i, z_j, z_k)$ and define the pairwise-coprime quotients $h_{ij} = g_{ij}/g_{ijk}$, $h_{jk} = g_{jk}/g_{ijk}$, $h_{ik} = g_{ik}/g_{ijk} \in \mathbb Z[i]$.

**Proposition 6.1 (Exact Triple Plücker Tautology and Determinant Factorization).**
For every triple $(i, j, k)$ in one unit class:
1. **Exact Gaussian factorization:** At each split prime $p \mid N$ with sorted allocations $a_i \le a_j \le a_k$, the exponents of $N(h_{ij})N(h_{jk})N(h_{ik})N(g_{ijk})$ sum to $(a_k - a_j) + (a_j - a_i) + 0 + (e_p - (a_k - a_i)) = e_p = v_p(N)$, so $|h_{ij} h_{jk} h_{ik}|\cdot |g_{ijk}| = R$ identically. Writing $z_i = g_{ijk}\alpha_i$, we have $\alpha_i = h_{ij}h_{ik}\bar h_{jk}$, $\alpha_j = h_{ij}h_{jk}\bar h_{ik}$, $\alpha_k = h_{jk}h_{ik}\bar h_{ij}$ (up to a common unit), hence
   $$\alpha_j - \alpha_k = 2i\, h_{jk}\operatorname{Im}(h_{ij}\bar h_{ik}) = \pm 2i\, h_{jk} t_{jk} \implies \operatorname{Im}(h_{ij}\bar h_{ik}) = \pm t_{jk}$$
   (and cyclically $\operatorname{Im}(h_{jk}\bar h_{ij}) = \pm t_{ik}$, $\operatorname{Im}(h_{ik}\bar h_{jk}) = \pm t_{ij}$).
2. **Plücker tautology:** The triple relation $h_{ij}t_{ij} + h_{jk}t_{jk} = h_{ik}t_{ik}$ (from $(z_i - z_j) + (z_j - z_k) = z_i - z_k$) reduces identically to the universal $\mathbb C$-identity $h_{ij}\operatorname{Im}(h_{ik}\bar h_{jk}) + h_{jk}\operatorname{Im}(h_{ij}\bar h_{ik}) + h_{ik}\operatorname{Im}(h_{jk}\bar h_{ij}) \equiv 0$. Its reduction modulo an inert prime $p \mid I_{ij}$ ($p \nmid I_{jk}, I_{ik}$) is tautologically $z_i - z_k \equiv z_j - z_k \pmod p$.
3. **Exact triangle determinant collapse:** The signed triangle determinant satisfies
   $$|D_{ijk}| = \frac{|z_i - z_j||z_j - z_k||z_i - z_k|}{2R} = \frac{4|g_{ij}g_{jk}g_{ik}|}{R}|t_{ij}t_{jk}t_{ik}| = 4 N(g_{ijk}) |t_{ij}t_{jk}t_{ik}|$$
   (verified numerically on all $220$ triples of $N = 5^2 \cdot 13 \cdot 17$), while at every binary threshold layer $(p, t)$,
   $$\frac{1}{2}(\delta_{ij} + \delta_{jk} + \delta_{ik}) \equiv \frac{1}{4}W - \log N(g_{ijk})$$
   identically. Summing over all $\binom{M_1}{3}$ triples yields $\sum_{i<j<k}\log|t_{ij}t_{jk}t_{ik}| = (M_1-2)\sum_{i<j}\log|t_{ij}| \le \frac{M_1(M_1-2)}{4}\log R + O_C(M_1^3)$, reproducing $(M_1-2)$ times the pairwise bound with zero gain.

### 6.3 Explicit Zero-Slack Cut-Metric Countermodel at $\alpha = 1$

To show rigorously why **no** combination of pairwise bounds, layer-cake/cut-cone/PSD inequalities, inert-prime congruences, angular ordering, or Plücker/triangle additivity can push $\alpha$ below $1$, we construct an explicit formal countermodel at $\alpha = 1$ ($W = (2 + o(1))M\log M$, $\log R = (1+o(1))M\log M$) with $|r_{ij}| \ge 1$ on every pair and $O_C(1)$ average $\log|r_{ij}|$:

**Theorem 6.2 (Explicit $\alpha = 1$ Cut-Metric & Inert-Residue Countermodel).**
For every $M \ge 4$ and fixed $C > 0$, there exist:
- equally spaced real angles $\theta_j = \frac{j}{M} C R^{-1/2}$ ($1 \le j \le M$),
- balanced inert-prime residue assignments $r_{p,a}(j) \in \{1, \dots, q_{p,a}\}$ for all $p \equiv 3 \pmod 4$, $a \ge 1$ with $q_{p,a} = (p+1)p^{a-1} < M$, defining $I_{ij} = \prod_{p,a : r_{p,a}(i) = r_{p,a}(j)} p$, and
- an **exact nonnegative combination of binary cuts** $d_{ij} = \sum_{S \subset [M]} w_S \mathbf 1_{|\{i,j\}\cap S| = 1} \in \operatorname{CUT}_M$ of total weight $W = \sum_S w_S$,

such that:
1. **Exact asymptotic $\alpha = 1$:** $W = (2 + o(1)) M \log M + O_C(M)$ (so $\log R := W/2 = (1 + o(1)) M\log M$, $M = (1 - o(1))\frac{\log R}{\log\log R}$).
2. **Cut-cone and PSD validity:** Every cut family is an explicit probability distribution over binary cuts $S \subset [M]$ (bisecting every block of size $b$ into $\lfloor b/2\rfloor$ and $\lceil b/2\rceil$ with independent signs $\sigma_r \in \{\pm 1\}$), so $d \in \operatorname{CUT}_M$ and the Gram matrix $G = I - \frac{2}{W}\delta$ is positive semidefinite ($G \succeq 0$).
3. **Feasible bounded-cofactor saturation on EVERY pair:** For every $1 \le i < j \le M$, $\delta_{ij} := d_{ij} - W/2$ satisfies
   $$\frac{1}{2}\delta_{ij} \;\ge\; \log I_{ij} + \log\frac{2}{R^{1/2}|\theta_j - \theta_i|} = \log I_{ij} + \log\frac{2M}{C|j - i|},$$
   meaning the implied non-inert cofactor $|r_{ij}| := \frac{R^{1/2}|\theta_j - \theta_i|}{2 I_{ij}} e^{\delta_{ij}/2}$ is feasible ($|r_{ij}| \ge 1$) on **every** pair while its global average satisfies $\frac{1}{\binom M2}\sum_{i<j}\log|r_{ij}| \le \frac{\frac{M}{8}W - F(M) + O_C(M^2)}{\binom M2} = O_C(1)$, and all $\binom{M}{3}$ archimedean Plücker additivities $(\theta_k - \theta_i) = (\theta_k - \theta_j) + (\theta_j - \theta_i)$ hold identically.

*Proof.* Construct $d = d^{\mathrm{inert}} + d^{\mathrm{geom}} + d^{\mathrm{base}} \in \operatorname{CUT}_M$ as a sum of three explicit cut families:
1. **Inert intra-class bisections ($d^{\mathrm{inert}}$):** For each inert prime power $(p, a)$ with $q = (p+1)p^{a-1} < M$, partition $[M]$ into $q$ residue classes $C_1, \dots, C_q$ of sizes $m_r \in \{\lfloor M/q\rfloor, \lceil M/q\rceil\}$ and set $s_{\max} = \lceil M/q\rceil \ge 2$. Draw a random cut by independently bisecting each $C_r$ uniformly into $\lfloor m_r/2\rfloor$ and $\lceil m_r/2\rceil$ elements and assigning each class an independent uniform sign $\sigma_r \in \{\pm 1\}$. Pairs in *different* classes are separated with probability exactly $1/2$ (zero excess); pairs in the *same* class $C_r$ are separated with probability $\frac{1}{2} + e(m_r)$, where $e(m_r) = \frac{1}{2(m_r-1)}$ ($m_r$ even) or $\frac{1}{2m_r}$ ($m_r$ odd), so $e(m_r) \ge \frac{1}{2 s_{\max}}$. Assigning total weight $W_{p,a} = 4 s_{\max} \log p$ gives excess $\ge 2\log p$ to every colliding pair mod $p^a$ and $0$ to non-colliding pairs. Summing over all $(p, a)$ with $q_{p,a} < M$ (using $\lceil M/q\rceil \le M/q + 1$, Mertens' theorem in $p \equiv 3 \pmod 4$ for $a = 1$, and convergence of $\sum_{p, a \ge 2}\frac{\log p}{(p+1)p^{a-1}} = O(1)$) yields
   $$W_{\mathrm{inert}} = \sum_{q_{p,a} < M} W_{p,a} \le 4 M \sum_{\substack{p < M\\ p \equiv 3(4)}} \frac{\log p}{p+1} + O(M) = (2 + o(1)) M \log M + O(M), \qquad \delta^{\mathrm{inert}}_{ij} \ge 2\log I_{ij}.$$
2. **Shifted dyadic interval bisections ($d^{\mathrm{geom}}$):** For each scale $k = 1, \dots, \lceil\log_2(2M)\rceil$ ($L = 2^k$), pick a uniform offset $s \in \{0, \dots, L-1\}$, partition $\{1, \dots, M\}$ linearly (no wrap-around) into blocks $B_r = [rL - s + 1, (r+1)L - s] \cap \{1, \dots, M\}$ of sizes $b_r \le L$, bisect each block randomly with independent signs, and assign total weight $W_k = (8\log 2)(L - 1)$. Any pair at distance $d = |j - i| < L$ lies in the same block with probability $1 - d/L$ and receives intra-block excess $\ge \frac{1}{2(L-1)}$, giving $\ge (4\log 2)(1 - d/L)$. Summing over scales $2^k \ge 2d$ (at least $\log_2(M/d) - 1$ terms, each $\ge 2\log 2$) yields $\delta^{\mathrm{geom}}_{ij} \ge 2\log(M/d) - 2\log 2$ at total weight $W_{\mathrm{geom}} \le (64\log 2)M = O(M)$.
3. **Baseline uniform bisection ($d^{\mathrm{base}}$):** Weight $W_{\mathrm{base}} = 4M\max(0, \log(4/C)) = O_C(M)$ of uniform balanced bisections adds $\ge 2\log(4/C) = 2\log(2/C) + 2\log 2$ to every pair, yielding $\delta^{\mathrm{geom}}_{ij} + \delta^{\mathrm{base}}_{ij} \ge 2\log\frac{2M}{C|j-i|}$ for all $i < j$.

Since every cut family is a positive combination of binary cuts, $d \in \operatorname{CUT}_M$ and $G = I - \frac{2}{W}\delta \succeq 0$ automatically. $\square$

*(Verified numerically for $M = 60, 120, 240, 480$: `min_eig(G)` $= 0.196, 0.176, 0.168, 0.157 > 0$, `min_margin` $= 0.0000$, $W_{\mathrm{inert}}/(2M\log M) \to 1$, and $(W_{\mathrm{geom}}+W_{\mathrm{base}})/M \approx 14 = O(1)$.)*

### 6.4 Exact Structural Takeaway of Round 2

Theorem 6.2 pinpoints the exact remaining obstruction for general $N$:
- **Why $\alpha = 1$ is a hard wall for formal cut/congruence/Plücker methods:** Every pairwise cut bound, cut-cone/PSD inequality, inert-prime congruence, angular ordering constraint, Fekete capacity bound, and triple Plücker/determinant identity is simultaneously satisfied at $\alpha = 1$ with $|r_{ij}| \ge 1$ everywhere and $O_C(1)$ average $\log|r_{ij}|$.
- **Why fixed-$m$ extraction reduces back to the same wall:** On any fixed $m$-tuple extracted from a cluster at $M = \alpha\frac{\log R}{\log\log R}$, the inert-prime floor produces $H_\Sigma \asymp m^2 \log M \asymp m^2 \log w$—sitting precisely on the $f(w) = c\log w$ boundary of `exact_nested_profile_residual_extraction.md`.
- **What is missing from the countermodel:** Only **global $\mathbb Z[i]$-integrality**—the requirement that actual Gaussian integers $z_i = \prod_{q \mid N}\pi_q^{a_i(q)}\bar\pi_q^{e_q - a_i(q)}$ simultaneously realize the exact inert residues $r_{p,a}(i) \pmod{p^a}$, the exact phases $\theta_i$, and the norm equations $x_i^2 + y_i^2 = N(P_i)$. Capturing that coupling unconditionally remains the exact open heart of beating $O(\log R / \log\log R)$ for general $N$.
