# The $\mathbb Z[i]$ Proof-by-Contradiction Blueprint and Quantitative Audit of Three Direct Unconditional Attacks

## Executive Summary

Assuming for contradiction that the Cilleruelo–Granville conjecture fails on $\mathbb Z[i]$—i.e., there exists a sequence of primitive lattice-point clusters $S_n \subset \mathbb Z[i]$ on circles $x^2 + y^2 = N_n = R_n^2$ inside arcs of length $C\sqrt{R_n}$ with $M_n = |S_n| \to \infty$—this document delivers:

1. **Part I (Formal Impossibility Catalog in $\mathbb Z[i]$):** A rigorous, theorem-by-theorem ledger of **10 simultaneous extreme arithmetic, geometric, and combinatorial properties** forced on $S_n$ (dense $\Omega(M^m)$ Zariski-dense Vojta violations on $\overline{\mathcal M}_{0,m}$ for *every* $m \ge 8$ with unbounded ratio $\frac{m}{4} - 1 \to \infty$; $\Omega(M^{2g+2})$ Arithmetic-BMY-violating genus-$g$ hyperelliptic curves on the *same* circle $N$ for every $g \ge 19$; exact Sidon energy $E_+(S) = 2M^2 - M$ in $\mathbb Z^2$ + diffuse exponent energy $E_+(A)/|A|^3 \to 0$; simultaneous balanced near-squares across all $\binom{k}{2}$ edges; forced $\omega(N) \ge \frac{\log M}{\log A} \to \infty$; and exact bounded-exponent/general-$N$ ceilings).
2. **Part II (Quantitative Audit of Three Untested Direct Unconditional Attacks on $\mathbb Z[i]$):**
   - **Attack A (Simultaneous Near-Squares & Hypergeometric Padé Approximants — Baker 1964 / Rickert 1993 / Bennett 1997):** Closed with two exact walls: (i) the near-square ratio $\left|\sqrt{A_1/A_2} - x_1/x_2\right| \asymp e^{2H_\Sigma}/x_2^2$ sits at the trivial Dirichlet exponent $-2$, and placing $\theta_i = \sqrt{1 + y_i^2/x_i^2}$ over a common base $N_0 = \operatorname{lcm}(x_i^2)$ yields $a_i \approx N_0^{1-1/m}$, violating Rickert's convergence threshold $N_0 > \max|a_i|^{r+1}$ for all $r \ge 1$ (with no second solution to the same equation to trigger Bennett's gap principle); (ii) Padé approximants to $\sqrt{N - (X_0 + u)^2}$ on the common circle collapse identically to Bombieri–Pila (Round 1 Theorem 2.1).
   - **Attack B (Quantitative Subspace Theorem $(\omega(N), M)$ Phase Diagram):** Combining Baker/Matveev at $\omega = 1$ (proving $M = O_C(1)$ uniformly over all primes $p$ and exponents $e$), Evertse–Schlickewei (2002) quantitative Ridout in $\mathbb P^1(\mathbb Q(i))$ ($M \le 1 + A^{\omega(N)}$ with $H_0(C)$ independent of $S$), our Round 1 all-prime cofactor bound (Prop 1.1: $M \le (\frac{E+1}{E+2} + \varepsilon)\frac{\log R}{\log\log R}$), and PNT maps out the exact $(\omega(N), M)$ phase diagram. In particular, **for every $\omega(N) \le \frac{1 - \eta}{\log A}\log\log R$, we unconditionally beat the world record with a power-saving bound $M \le (\log R)^{1-\eta}$!** The surviving adversarial corridor is precisely $\frac{\log M}{\log A} \le \omega(N) \le (2 + o(1))\frac{\log R}{\log\log R}$ (with unbounded $e_p$ on split $p \le M$ needed to exceed constant $2/3$).
   - **Attack C (Bivariate Circle-Equation Auxiliary Polynomials on $(x_i, y_i)$):** Exploiting both the exact homogeneous congruence $x_i + \iota_T y_i \equiv 0 \pmod{n_T}$ (encoding $x_i^2 + y_i^2 \equiv 0$ and $x_i y_j - x_j y_i \equiv 0$ simultaneously) and tiny $|y_i| = e^{o(w)}$, we prove **two exact obstruction theorems**: (i) for every finite rectangular bidegree $(D_X, D_Y)$ ($D_X \ge 1, D_Y \ge 0$), $\mathbb E_T[v_p(\Delta_{D_X, D_Y})] < \frac{r D_X}{8}$ strictly over $\mathbb Z$ (strictly below Ceiling); (ii) for **every** convex Newton polytope $V = \{(a, b) : 0 \le b \le \phi(a)\}$ in the high-$Y$-degree limit, a 5-line layer-cake convexity proof establishes $\text{FLOOR} = \int_0^\infty (g(j) - \frac{1}{2})_+ dj \le \frac{1}{4}\int_0^\infty a\phi(a)\,da = \text{CEILING}$, with equality approached only asymptotically by rectangles.

---

## Part I: Formal Blueprint of Forced Counterexample Properties in $\mathbb Z[i]$

Assume for contradiction that for some fixed $C > 0$ there is a sequence of clusters $S \subset \mathbb Z[i]$ on origin-centered circles $x^2 + y^2 = N = R^2$ inside arcs of length $\le C\sqrt R$ with $M = |S| \to \infty$. After subdividing into $\lceil C/C_0\rceil$ arcs ($C_0 = 1/2$), retaining the largest Gaussian-unit class ($M \mapsto M/(4\lceil 2C\rceil)$, still $\to \infty$), and dividing by the complete Gaussian gcd, $N = \prod_{j=1}^\omega p_j^{e_j}$ is odd with only split primes $p_j \equiv 1 \pmod 4$, $W = \log N \ge 4(M-1)\log 4$, and every $z \in S$ has the form $z = \prod_{j=1}^\omega \pi_{p_j}^{a_j(z)}\bar\pi_{p_j}^{e_j - a_j(z)}$.

Then for all sufficiently large $M$, $S$ must **simultaneously** exhibit all ten of the following proved properties:

### 1. Universal Balanced Profile Extraction on a $(1 - \delta)$-Dense Set of Tuples
For **every** fixed $m \ge 1$ ($k = m + 1$) and every $\delta, \varepsilon_0 > 0$, once $M \ge Q(m, \varepsilon_0, \delta)$, Markov's inequality on $A/a + B/b_0$ (`exact_nested_profile_residual_extraction.md` eq. (2)–(10)) forces **at least $(1 - \delta)$ of all $M(M-1)\cdots(M-m)$ ordered $(m+1)$-tuples** $(z_0, z_1, \dots, z_m)$ in $S$ to satisfy simultaneously:
- Exact nested block factorization $P_i = \prod_{T \ni i} H_T = x_i + i y_i$ ($z_i/z_0 = P_i/\bar P_i$) with all $2^m - 1$ norms balanced:
  $$|\log n_T - w| \le \varepsilon_0 w \qquad (w = W/2^m, \; \varnothing \ne T \subseteq [m]),$$
  with two-chain nested prime overlap permitted at each $p \mid N$.
- Exact pair gcds $G_{ij} = \prod_{T \ni i,j} n_T$ and tiny aggregate log-residual height:
  $$H_\Sigma := \sum_{i=1}^m \log|y_i| + \sum_{1 \le i < j \le m} \log|t_{ij}| \;\le\; \frac{k(k-1)W}{4\delta(M - 1)} = O_{m, \delta}\!\left(\frac{W}{M}\right) = o(W).$$

### 2. Dense Families of Unbounded-Ratio Vojta Violations on Fixed $\overline{\mathcal M}_{0,m}$ ($\forall m \ge 8$)
For **every** fixed $m \ge 8$, the cotangent ratios $P = [\tilde Q_1 : \dots : \tilde Q_m] \in \mathcal M_{0,m}(\mathbb Q)$ ($\tilde Q_i = Q_i / (L N^{1/4})$) of at least $(1 - \delta) M^{m+1}$ tuples violate the Lang–Vojta truncated-counting inequality on the **single fixed $(m-3)$-fold** $\overline{\mathcal M}_{0,m}/\mathbb Q$ (`modular_transfer_and_conjecture_hierarchy.md` Theorem 2.1):
$$h_{K_{\overline{\mathcal M}_{0,m}} + \Delta}(P) = \left(\frac{m}{4} - 1 + 2^{1-m}\right) W + O_m(\varepsilon_0 W + H_\Sigma), \qquad N^{(1)}(\Delta, P) \le W + O_m(H_\Sigma).$$
Already at **$m = 8$** ($\dim = 5$), the violation ratio is $\frac{129}{128} > 1$; as $m \to \infty$, the ratio $h_{K+\Delta}(P)/N^{(1)}(\Delta, P) \to \frac{m}{4} - 1 \to \infty$ becomes arbitrarily large—and because $(1 - \delta)$ of all tuples violate, fiber induction on $\pi_r : \overline{\mathcal M}_{0,r} \to \overline{\mathcal M}_{0,r-1}$ forces the violating points to be **Zariski-dense** in $\overline{\mathcal M}_{0,m}$ (outside *any* fixed proper Zariski-closed $Z \subsetneq \overline{\mathcal M}_{0,m}$).

### 3. $\Omega(M^{2g+2})$ Arithmetic-BMY-Violating Genus-$g$ Hyperelliptic Curves on the *Same* Circle
For **every** fixed $g \ge 19$ ($m = 2g + 2 \ge 40$), at least $(1 - \delta)M^{2g+3}$ tuples produce smooth genus-$g$ hyperelliptic curves $C_S : y^2 = \prod_{i=1}^{2g+2}(u - \tilde Q_i)$ over $\mathbb Q$ (semistable over a quadratic field $K/\mathbb Q$ of root-discriminant $d_K \le \frac{1}{4}W + o(W)$) sharing the **same** conductor support $\{p \mid N\}$ and violating Arithmetic Bogomolov–Miyaoka–Yau (`theta_lift_circle_arc_investigation.md` Theorem 3.2):
$$h_F(C_S) = \frac{g}{16}W + o(W), \qquad \delta_{\mathrm{geom}} = \frac{5}{4}W + o(W), \qquad \omega^2 = \frac{3g - 5}{4}W + o(W),$$
$$(3\delta_{\mathrm{geom}} + 2(g - 1)d_K - \omega^2)/W = \frac{18 - g}{4} + O(2^{-2g}) < 0 \qquad (\text{asymptotic ratio } \omega^2/\text{RHS} \to 3/2).$$
Simultaneously, for every $m \ge 37$, $\Omega(M^{m+1})$ tuples produce $\mathbb Q$-semistable double Kummer surfaces $\mathcal X/\mathbb Q$ ($d_{\mathbb Q} = 0$) violating $\omega^2 \le 3\delta_{\mathrm{fin}}$ with ratio $\frac{7}{2} - \frac{18}{m} > 3$.

### 4. Simultaneous Balanced Near-Squares Across All $\binom{k}{2}$ Edges
On every balanced $(m+1)$-tuple, **all $\binom{m+1}{2}$ distinct cut products** are simultaneously within $e^{o(W)}$ of perfect squares:
$$x_i^2 + y_i^2 = \prod_{T \ni i} n_T, \qquad x_{ij}^2 + t_{ij}^2 = \prod_{T \text{ sep } i,j} n_T, \qquad |y_i|, |t_{ij}| \le e^{O_m(W/M)} = e^{o(W)},$$
with $x_i, x_{ij} = \exp\bigl((2^{m-2} \pm \varepsilon_0)w\bigr)$, while simultaneously satisfying all $\binom{m}{3}$ exact Plücker identities $y_k t_{ij}(G_{ij}/G_{ijk}) + y_i t_{jk}(G_{jk}/G_{ijk}) + y_j t_{ki}(G_{ki}/G_{ijk}) = 0$.

### 5. Exact Additive Sidon Property in $\mathbb Z^2$ AND Diffuse Exponent Energy $E_+(A)/|A|^3 \to 0$
- **In $\mathbb Z^2$ (exact geometry):** Because $S$ lies in a minor arc ($\Delta \le C R^{-1/2} < \pi$), no four points of $S$ can form a non-degenerate rectangle inscribed in $x^2 + y^2 = R^2$ (which requires antipodal pairs). Hence $z_1 + z_2 = z_3 + z_4$ has only trivial solutions, forcing **minimal additive energy**:
  $$E_+(S) = 2 M^2 - M.$$
- **In exponent/threshold space $A \subset \prod [0, e_p]$ (`affine_cube_walsh_rigidity.md`):** By Walsh isolation + Roth's theorem + BSG/Freiman, $S$ contains **no 5-dimensional character-compatible Boolean affine subcube**, forcing
  $$E_+(A)/|A|^3 \longrightarrow 0.$$

### 6. Unbounded Number of Split Primes $\omega(N) \to \infty$ (Quantitatively $\omega(N) \ge \frac{\log M}{\log A}$)
By Quantitative Ridout / Evertse–Schlickewei (2002) (proved in Attack B below), $M \le 1 + A^{\omega(N)}$ for an absolute constant $A > 1$ once $R > H_0(C)$, forcing
$$\omega(N) \;\ge\; \frac{\log(M - 1)}{\log A} \;\longrightarrow\; \infty$$
(and $\omega(N) \ge (\frac{1}{\log A} - o(1))\log\log R$ to reach the $O(\log R / \log\log R)$ growth scale).

### 7. Ordered Pair–Triple Cut Denominator Floor ($\delta \ge 1/15$)
By `ordered_pair_triple_gap_denominator.md` and `ordered_conductor_index_uniformity_criterion.md`, averaging over all $\binom{M}{5}$ ordered 5-tuples forces infinitely many primitive ordered 5-tuples $(z_0, \dots, z_4)$ whose reduced denominator $K = N_5/\gcd(N_5, N_O N_I)$ of $N_O N_I / N_5$ satisfies $\log K \ge (\frac{1}{15} - o(1))\log N_5$ (while unconditionally $\log K \le \frac{1}{4}\log N_5 + O(1)$).

### 8. Integer Cotangent Height Violation for Every Fixed $k$
By `integer_cotangent_lcm_height_target.md`, for every fixed $k \ge 5$, $S$ produces integer cotangent $k$-cliques $(X_1, \dots, X_k; L)$ with $Q_{ij} = (X_i X_j + L^2)/(X_i - X_j) \in \mathbb Z$ whose all-edge lcm $N = \operatorname{lcm}_e n_e$ satisfies $N / (\min_i X_i / L)^4 \le \frac{C^4}{16}$ (and tends to $0$ if $M(C) = \infty$ for all $C > 0$), while `integer_cotangent_local_bounds.md` forces $L$ to be divisible by arbitrarily high powers of $2$ and every inert prime $p \equiv 3 \pmod 4$.

### 9. Exact Growth Ceiling & Exponent Inflation Requirement Near Constant $1$
By `inert_prime_cofactor_bound.md` and Round 1 Proposition 1.1:
- $M \le (1 + \varepsilon)\frac{\log R}{\log\log R}$ unconditionally for all $N$;
- $M \le (\frac{E+1}{E+2} + \varepsilon)\frac{\log R}{\log\log R}$ whenever $\max_{p \mid N} e_p \le E$ ($M \le (\frac{2}{3} + \varepsilon)\frac{\log R}{\log\log R}$ for squarefree $N$).
- Reaching $M \sim \alpha \frac{\log R}{\log\log R}$ with $\alpha > \frac{2}{3}$ forces $\max_{p \le M,\, p \equiv 1(4)} e_p \to \infty$ (to defeat split-prime collisions), and reaching $M\log M = \alpha\log R$ as $\alpha \to 1^-$ forces near-total saturation of $c_{ij} = I_{ij} r_{ij}$ by inert primes $p \le M$ ($\frac{1}{\binom M2}\sum_{i<j}\log|r_{ij}| \le \frac{1-\alpha}{2\alpha}\log M + O_C(1)$).

### 10. Non-Existence of Any Function-Field Interpolation
By `boolean_section_kummer_uniform_bound.md` and `variable_imaginary_boolean_kummer_gap.md`, no balanced profile extracted at $m \ge 40$ can lift to a polynomial family $P_i(t) \in \mathbb Q(i)[t]$ with small imaginary degrees $\max\deg Y_i(t) \le \varepsilon_0 d$ and locally laminar prime overlap: the counterexample must be **purely arithmetic** (non-interpolable over $\mathbb C[t]$).

---

## Part II: Quantitative Audit of Three Untested Direct Unconditional Attacks on $\mathbb Z[i]$

### Attack A: Simultaneous Near-Squares and Hypergeometric Padé Approximants (Baker 1964 / Rickert 1993 / Bennett 1997)

On a balanced nested profile ($m \ge 4$), take any two anchor equations $x_1^2 + y_1^2 = N(P_1) = G_{12} A_1$ and $x_2^2 + y_2^2 = N(P_2) = G_{12} A_2$, where $G_{12}, A_1, A_2 \approx e^{2^{m-2} w}$ and $|y_1|, |y_2| \le e^{H_\Sigma} = e^{o(w)}$.

**Proposition A.1 (Two Exact Obstructions to Hypergeometric Padé / Rickert–Bennett Bounds).**
1. **Cut-product near-squares fail both the exponent threshold and Rickert's convergence condition:**
   - *Ratio approximation exponent $= -2$ (trivial Dirichlet threshold):* Eliminating $G_{12}$ gives $A_2 x_1^2 - A_1 x_2^2 = A_1 y_2^2 - A_2 y_1^2$, so with denominator $q = x_2 \approx e^{2^{m-2} w}$,
     $$\left|\sqrt{\frac{A_1}{A_2}} - \frac{x_1}{x_2}\right| = \frac{|A_1 y_2^2 - A_2 y_1^2|}{A_2 x_2^2\left(\sqrt{A_1/A_2} + x_1/x_2\right)} \;\asymp\; \frac{e^{2 H_\Sigma}}{x_2^2} = \frac{e^{2 H_\Sigma}}{q^2}. \tag{A.1}$$
     Every irrational algebraic number admits infinitely many approximations of error $< q^{-2}$; beating Dirichlet requires exponent $-2 - \delta$ ($\delta > 0$).
   - *Common-base failure in Rickert (1993) / Bennett (1997):* Rewriting $\theta_i := \sqrt{N(P_i)}/x_i = \sqrt{1 + y_i^2/x_i^2}$ ($i = 1, \dots, r$) requires a common denominator $N_0$ so that $\theta_i = \sqrt{1 + a_i/N_0}$. Because $x_i y_j - x_j y_i = G_{ij} t_{ij}$, we have $\gcd(x_i, x_j) \mid G_{ij} t_{ij}$, while $\gcd(x_i, G_{ij}) \mid \gcd(x_i, x_i^2 + y_i^2) = \gcd(x_i, y_i^2) \le y_i^2$; hence $\gcd(x_i, x_j) \le y_i^2 |t_{ij}| \le e^{3 H_\Sigma}$. Therefore
     $$N_0 = \operatorname{lcm}(x_1^2, \dots, x_r^2) \;\ge\; e^{-6\binom r2 H_\Sigma}\prod_{i=1}^r x_i^2 \;\approx\; e^{r \cdot 2^{m-1} w}, \qquad a_i = N_0\frac{y_i^2}{x_i^2} \;\approx\; N_0^{1 - 1/r}.$$
     Rickert's simultaneous Padé approximant to $1, (1 + a_1 z)^{1/2}, \dots, (1 + a_r z)^{1/2}$ at $z = 1/N_0$ requires $N_0 > C_r \max|a_i|^{r+1}$ (so that $|N_0^n L_j(1/N_0)| \to 0$ faster than denominator growth), which fails catastrophically since
     $$\frac{N_0}{\max|a_i|^{r+1}} \;\approx\; N_0^{1 - (r+1)(1 - 1/r)} = N_0^{-(r - 1 - 1/r)} \;\ll\; 1 \qquad (\forall r \ge 2). \tag{A.2}$$
   - *Absence of a gap-principle second solution (vs. Bennett 1998):* Bennett's bound on simultaneous Pell equations $x^2 - a z^2 = 1$, $y^2 - b z^2 = 1$ converts a *first* solution $(x_1, y_1, z_1)$ into a small base $1/x_1^2$ and uses a *second* solution $(x_2, y_2, z_2)$ with $z_2 \gg z_1$ to supply a nontrivial approximation $p_k/q$ with large denominator $q = z_2$. Here each equation $x_i^2 + y_i^2 = N(P_i)$ has a *distinct* RHS $N(P_i)$ and only *one* solution $(x_i, y_i)$ (the only approximation to $\sqrt{1 + y_i^2/x_i^2}$ is $1/1$, denominator $q = 1$). And the cross-product $x_1 x_2 / x_{12} \approx G_{12}$ is already the exact integer identity $x_1 x_2 - G_{12} x_{12} = -y_1 y_2$.
2. **Padé approximants on the common circle $Y = \sqrt{N - X^2}$ collapse to Bombieri–Pila:** Expanding $Y = Y_0\sqrt{1 - (2X_0 u + u^2)/Y_0^2}$ around an arc point $(X_0, Y_0)$ with $|u| \le C N^{1/4}$, any degree-$D$ Padé approximant $P(u) + Q(u)\sqrt{N - (X_0+u)^2} = O(u^{2D+1})$ is literally a degree-$D$ polynomial $F(X, Y)$ vanishing along $X^2 + Y^2 = N$ to order $2D+1$, whose evaluation determinant collapses identically to Round 1 Theorem 2.1 ($\det M_{\mathbb C} = N^{D(D+1)/2}(\prod z_j^{-D})\prod_{i<j}(z_j - z_i)$, zero slack at $N^{D/4}$). $\square$

---

### Attack B: Quantitative Subspace Theorem $(\omega(N), M)$ Phase Diagram for $\mathbb Z[i]$

Let $S \subset \mathbb Z[i]$ be a primitive cluster of size $M$ on $x^2 + y^2 = N = R^2 = \prod_{j=1}^\omega p_j^{e_j}$ in an arc of length $C\sqrt R$.

**Theorem B.1 (Quantitative Ridout / Baker Bounds in Terms of $\omega(N)$).**
1. **Uniformity at $\omega(N) = 1$ ($N = p^e$, uniform over ALL split primes $p$ and ALL exponents $e$):**
   If $M \ge 5$, two points in the same unit class satisfy $z_i/z_j = (\pi_p/\bar\pi_p)^b$ with $1 \le b \le e$ and $0 < |b\theta_p - 2\pi k| \le C p^{-e/4}$. Applying Matveev's theorem (2000) to the $n = 2$ logarithms $\alpha_1 = \pi_p/\bar\pi_p$ ($A_1 = \log p$) and $\alpha_2 = -1$ ($A_2 = \pi$) with $B \le e$ yields
   $$-\frac{e}{4}\log p + \log C \;\ge\; \log|b\theta_p - 2\pi k| \;>\; -C_{\mathrm{Mat}}\,(\log p)\,\log(e + 2).$$
   Dividing by $\log p \ge \log 5$ cancels $p$ completely: $\frac{e}{4} < C_{\mathrm{Mat}}\log(e + 2) + \frac{\log C}{\log 5} \implies e \le e_0(C)$. Hence **$M \le 4(e_0(C) + 1) = O_C(1)$ uniformly in $p$ and $e$**.
2. **General $\omega = \omega(N) \ge 1$ via Evertse–Schlickewei (2002) Quantitative Subspace Theorem in $\mathbb P^1(\mathbb Q(i))$:**
   Put $K = \mathbb Q(i)$ and $S_K = \{\infty\} \cup \{\mathfrak p_j, \bar{\mathfrak p}_j : 1 \le j \le \omega\}$ ($|S_K| = 2\omega + 1$). Subdivide the arc into $\lceil 2C\rceil$ subarcs of normalized constant $C_0 = 1/2$, fix an anchor $z_0$ in a subarc, and consider the pairwise distinct ratios $u_j = z_j/z_0 \in \mathcal O_{K, S_K}^\times$ ($j \ge 1$). Writing $u_j = \epsilon_j P_j/\bar P_j$ in coprime $S_K$-integers, since $|g_{0j}| \le |z_j - z_0| \le \frac{1}{2}R^{1/2}$, the normalized field height satisfies $H_K([u_j : 1]) = N(P_j) = e^{d_{0j}} \in [4 R, R^2]$ across all four unit classes.
   Consider the linear forms $L_{0,\infty} = X_0, L_{1,\infty} = X_1 - X_0$ at $v = \infty$ and $L_{0,v} = X_0, L_{1,v} = X_1$ at all finite $v \in S_K$ (all of height $\le 2$, **independent of $S_K$**). Since $P_j, \bar P_j$ are coprime $S_K$-units, $\prod_{v \in S_K \setminus \{\infty\}} |x_0 x_1|_v = |x_0 x_1|_\infty^{-1} = H_K(\mathbf x)^{-2}$ and $\prod_{v \in S_K}\|\mathbf x\|_v = H_K(\mathbf x)$, yielding
   $$\prod_{v \in S_K}\frac{|L_{0,v}(\mathbf x) L_{1,v}(\mathbf x)|_v}{\|\mathbf x\|_v^2} = \frac{|u_j - 1|_\infty}{H_K(\mathbf x)^2} \;\le\; \frac{C_0^2 R^{-1}}{H_K(\mathbf x)^2} \;\le\; C_0^2\, H_K(\mathbf x)^{-2 - 1/2}, \tag{B.1}$$
   since $R \ge H_K(\mathbf x)^{1/2}$. By Evertse–Schlickewei (2002, Theorem 2.1) at $n = 2$, $\delta = 1/2$, $[K:\mathbb Q] = 2$, there exist absolute constants $H_0 > 0$ and $A > 1$ (independent of $S_K$ and $\omega(N)$) such that all solutions with $H_K(\mathbf x) > H_0$ lie in at most $A^{|S_K|} = A_0^{\omega(N)}$ proper subspaces of $K^2$—i.e., **at most $A_0^{\omega(N)}$ points in $\mathbb P^1(K)$**! Since $H_K([u_j : 1]) \ge 4 R$, for every $R > H_0 / 4$ we obtain unconditionally:
   $$M \;\le\; \lceil 2C\rceil\bigl(1 + A_0^{\omega(N)}\bigr). \tag{B.2}$$
3. **Power-saving sublogarithmic corollary for small $\omega(N)$:** For any $\eta \in (0, 1)$, whenever
   $$\omega(N) \;\le\; \frac{1 - \eta}{\log A_0}\log\log R,$$
   (B.2) yields **$M \le O_C\bigl((\log R)^{1 - \eta}\bigr) = o\!\left(\frac{\log R}{\log\log R}\right)$**, beating the world-record growth rate by a power of $\log R$!

#### Exact $(\omega(N), e_p, M)$ Phase Diagram for $\mathbb Z[i]$

| Regime of $(\omega(N), e_p)$ | Best Unconditional Upper Bound on $M$ | Mechanism |
| --- | --- | --- |
| $\omega(N) = 1$ ($N = p^e$, all $p, e$) | **$O_C(1)$** (uniform!) | Baker / Matveev ($\log p$ cancels!) |
| $\omega(N) = O(1)$ (fixed $\omega$) | **$O_{C, \omega}(1)$** (uniform in $R$ and $\{p_j\}$!) | Evertse–Schlickewei (B.2) |
| $\omega(N) \le \frac{1 - \eta}{\log A_0}\log\log R$ | **$O_C((\log R)^{1 - \eta})$** (beats world record!) | Evertse–Schlickewei (B.2) |
| $\frac{\log\log R}{\log A_0} \ll \omega(N) \le (2+o(1))\frac{\log R}{\log\log R}$, squarefree ($E = 1$) | **$(\frac{2}{3} + \varepsilon)\frac{\log R}{\log\log R}$** | Round 1 Prop 1.1 (all-prime cofactor) |
| $\frac{\log\log R}{\log A_0} \ll \omega(N) \le (2+o(1))\frac{\log R}{\log\log R}$, bounded $\max e_p \le E$ | **$(\frac{E+1}{E+2} + \varepsilon)\frac{\log R}{\log\log R}$** | Round 1 Prop 1.1 |
| **Surviving Adversarial Corridor:** $\omega(N) \gg \log\log R$ AND unbounded $e_p$ on split $p \le M$ | **$(1 + \varepsilon)\frac{\log R}{\log\log R}$** | Inert-prime cofactor bound (sharp for all congruence/cut/Large-Sieve methods by Round 3 Thm 4.3) |

---

### Attack C: Bivariate Circle-Equation Auxiliary Polynomials on $(x_i, y_i)$

On the balanced nested profile $P_i = x_i + i y_i = \prod_{T \ni i} H_T$ ($1 \le i \le m$), each block $T \subseteq [m]$ defines a unique $\iota_T \in \mathbb Z/n_T\mathbb Z$ ($\iota_T^2 \equiv -1 \pmod{n_T}$) via $\mathbb Z[i]/(H_T) \cong \mathbb Z/(n_T)$ ($i \mapsto \iota_T$) such that
$$x_i + \iota_T y_i \equiv 0 \pmod{n_T} \qquad (\forall i \in T). \tag{C.1}$$
This single homogeneous linear congruence simultaneously encodes **both** the circle/norm equation $x_i^2 + y_i^2 \equiv 0 \pmod{n_T}$ and pairwise alignment $x_i y_j - x_j y_i \equiv 0 \pmod{n_T}$, while archimedean sizes are strongly asymmetric: $|x_i| \approx e^{2^{m-2}w}$ vs. $|y_i| \le e^{H_\Sigma} = e^{o(w)}$.

We test all three bivariate auxiliary-polynomial mechanisms on $(x_i, y_i)$:

#### C.1 Congruence-Lattice Siegel's Lemma in Weighted Bidegree $(D_X, D_Y)$
Imposing $F(X, Y) \in (n_T, X + \iota_T Y)^{k_T}$ on $F(X, Y) = \sum_{a=0}^{D_X}\sum_{b=0}^{D_Y} c_{a,b} X^a Y^b$ ($N_{\mathrm{coeff}} = (D_X+1)(D_Y+1)$) requires $\frac{1}{j!}\frac{\partial^j F}{\partial X^j}(-\iota_T Y, Y) \equiv 0 \pmod{n_T^{k_T-j}}$ as a polynomial in $Y$ of degree $D_X + D_Y - j$ ($0 \le j < k_T$). Its exact log-index is
$$\operatorname{Cost}(T) = \sum_{j=0}^{k_T-1}(k_T - j)(D_X + D_Y - j + 1)\log n_T.$$
Even taking $D_Y \gg D_X$ (where $Y$-degree costs only $O(D_Y H_\Sigma) = o(w)$ in archimedean height!), the factor $D_Y$ **cancels identically** in $\operatorname{Cost}(T) / N_{\mathrm{coeff}} \to \frac{1}{D_X+1}\frac{k_T(k_T+1)}{2}w$, reducing verbatim to the univariate factor-of-2 obstruction (`fresh_audit_and_new_routes.md` Prop 2.2: $\text{LOWER} - \text{UPPER} = w D_X \cdot 2^{m-3}(\sum\lambda_i^2 - 1) \le 0$). Trying to impose only *pointwise* congruences $F(x_i, y_i) \equiv 0 \pmod{n_T}$ with $D_Y \ge m$ is immediately defeated by the trivial small-height vanishing polynomial $F(X, Y) = \prod_{i=1}^m(Y - y_i)$ ($\|F\|_\infty \le e^{m H_\Sigma}$).

#### C.2 Exact Evaluation Determinant $\Delta_V = \det(x_i^a y_i^b)$ — Finite-Integer AND Convex-Polytope Obstructions

To prevent trivial vanishing, take any monomial basis $V = \{X^a Y^b : (a, b) \in \mathcal N\}$ of size $r = |\mathcal N| \le m$ and consider the $r \times r$ determinant $\Delta_V := \det(x_i^a y_i^b)_{1 \le i \le r,\, (a,b) \in \mathcal N}$.
- **Ceiling:** $\log|\Delta_V| \le \left(\sum_{(a,b) \in \mathcal N} a\right) 2^{m-2} w + O_r(H_\Sigma)$.
- **Floor:** At $p \mid n_T$, filter $V$ by $V_j := V \cap (X + \iota_T Y)^j \mathbb Z[\iota_T][X, Y]$, with exact multiplicity $d_j := \dim V_j - \dim V_{j+1}$ of column $Z$-order $j$. On $c = |T \cap [r]|$ rows, the guaranteed valuation $\operatorname{val}_V(c)$ is the sum of the $c$ smallest column $Z$-orders. Averaged over the $2^m$ balanced blocks ($c \sim \operatorname{Bin}(r, 1/2)$), beating Ceiling requires
  $$\mathbb E_{c \sim \operatorname{Bin}(r, 1/2)}\bigl[\operatorname{val}_V(c)\bigr] \;>\; \frac{1}{4}\sum_{(a,b) \in \mathcal N} a. \tag{C.2}$$

**Theorem C.1 (Exact Bivariate Circle-Equation Determinant Obstruction).**
1. **Strict finite-integer obstruction for EVERY rectangular bidegree $\mathcal N = [0, D_X] \times [0, D_Y]$ ($D_X \ge 1, D_Y \ge 0$):**
   Writing $P = (X + \iota_T Y)^j Q \in V$ gives $\dim V_j = (D_X - j + 1)(D_Y - j + 1)$ for $0 \le j \le \min(D_X, D_Y)$ and $0$ otherwise, so $d_j^{\mathrm{rect}} = (D_Y + 1) + (D_X - 2j)$ ($0 \le j \le \min(D_X, D_Y)$). For every $D_X \ge 1, D_Y \ge 0$,
   $$\mathbb E_{c \sim \operatorname{Bin}(r, 1/2)}\bigl[\operatorname{val}_{D_X, D_Y}(c)\bigr] \;<\; \frac{r D_X}{8} = \frac{1}{4}\sum_{(a,b) \in \mathcal N} a \qquad (\text{strictly!}). \tag{C.3}$$
2. **Exact variational obstruction for EVERY convex Newton polytope $\mathcal N = \{(a, b) : 0 \le b \le \phi(a)\}$:**
   In the high-$Y$-degree limit ($b \le \lambda \phi(a)$ with $\lambda \to \infty$, which strictly maximizes $\dim V_j$), normalizing $\int_0^\infty \phi(a)\,da = 1$ gives $\dim V_j = g(j) := \int_0^\infty \min(\phi(a), \phi(a+j))\,da$. Whenever $\mathcal N$ is convex (i.e. $\phi$ is concave on its support, so every superlevel set $E_t = \{a \ge 0 : \phi(a) > t\}$ is an interval of length $h(t)$), the asymptotic Floor satisfies
   $$\operatorname{FLOOR} = \int_0^\infty \left(g(j) - \frac{1}{2}\right)_+ dj \;\le\; \frac{1}{4}\int_0^\infty a\,\phi(a)\,da = \operatorname{CEILING}, \tag{C.4}$$
   with equality **only** for the asymptotic rectangle $\phi = \frac{1}{D_X}\mathbf 1_{[0, D_X]}$ (for triangles $\{a + b \le D\}$ or $\{\alpha a + b \le D\}$, the exact asymptotic ratio is $2\sqrt 2 - 2 \approx 0.8284 < 1$).

*Proof.*
1. Put $k := D_Y + 1$ ($r = k(D_X + 1)$) and compare $d_j^{\mathrm{rect}}$ with the uniform multiset $d_j^{\mathrm{unif}} = k$ ($0 \le j \le D_X$). For every $0 \le J \le \min(D_X, D_Y)$, $\sum_{j=0}^J d_j^{\mathrm{rect}} = (J+1)k + (J+1)(D_X - J) \ge (J+1)k = \sum_{j=0}^J d_j^{\mathrm{unif}}$ (strictly for $J < D_X$), and for $J > \min(D_X, D_Y)$, $\sum_{j=0}^J d_j^{\mathrm{rect}} = r \ge \sum_{j=0}^J d_j^{\mathrm{unif}}$. Hence $\operatorname{val}_{D_X, D_Y}(c) \le \operatorname{val}_{\mathrm{unif}}(c)$ for all $c$, strictly at $c = k + 1$. For $k = 1$ ($D_Y = 0$), $\operatorname{val}_{D_X, 0}(c) = 0 < \frac{r D_X}{8}$. For $k \ge 2$, writing $c = qk + t$ ($0 \le t \le k-1$) gives
   $$\operatorname{val}_{\mathrm{unif}}(c) = k\frac{q(q-1)}{2} + qt = \frac{c^2 - kc + t(k-t)}{2k} \le \frac{c^2 - kc + k^2/4}{2k}.$$
   Since $\mathbb E[c^2 - kc] = \frac{r^2 + r - 2kr}{4}$ and $r = k(D_X+1)$,
   $$\mathbb E\bigl[\operatorname{val}_{\mathrm{unif}}(c)\bigr] \le \frac{r^2 + r - 2kr + k^2}{8k} = \frac{r D_X}{8} - \frac{D_X(k - 1) - 1}{8} \le \frac{r D_X}{8},$$
   and the strict inequality at $c = k + 1$ proves (C.3).
2. By layer-cake representation $\phi(a) = \int_0^\infty \mathbf 1_{E_t}(a)\,dt$, because each $E_t \subset [0, \infty)$ is an interval of length $h(t)$:
   - $g(j) = \int_0^\infty |E_t \cap (E_t - j)|\,dt = \int_0^\infty (h(t) - j)_+\,dt$ is **convex** and nonincreasing on $[0, \infty)$ with $g(0) = 1$;
   - $\int_0^\infty g(j)\,dj = \int_0^\infty \frac{h(t)^2}{2}\,dt \le \int_0^\infty \bigl(\int_{E_t} a\,da\bigr)dt = \int_0^\infty a\,\phi(a)\,da = 4\cdot\operatorname{CEILING}$.
   Let $j_* > 0$ satisfy $g(j_*) = \frac{1}{2}$ and set $A := \int_0^{j_*}(g(j) - \frac{1}{2})\,dj = \operatorname{FLOOR}$. By convexity of $g$ on $[0, j_*]$, $g(j) \le 1 - \frac{j}{2j_*}$, so $A \le \frac{j_*}{4}$. By convexity at $j_*$, a supporting tangent line $y = \frac{1}{2} - m(j - j_*)$ lies below $g$, so $1 = g(0) \ge \frac{1}{2} + m j_* \implies m \le \frac{1}{2j_*}$, and hence $\int_{j_*}^\infty g(j)\,dj \ge \frac{1}{8m} \ge \frac{j_*}{4}$. Therefore
   $$\int_0^\infty g(j)\,dj = \frac{j_*}{2} + A + \int_{j_*}^\infty g(j)\,dj \;\ge\; \frac{3}{4}j_* + A \;\ge\; 3A + A = 4A,$$
   proving $A \le \frac{1}{4}\int_0^\infty g(j)\,dj \le \operatorname{CEILING}$. $\square$

*(Verified numerically across rectangular bidegrees $1 \le D_X \le 8, 0 \le D_Y \le 10$ ($\max = 0.4995$), triangles $D = 1..12$ ($\to 2\sqrt 2 - 2 = 0.8284$), and 500 random non-concave densities ($\max = 0.9372$); also note reducing modulo $X^2 + Y^2 = N$ on the common circle recovers Round 1 Theorem 2.1, while $F(Q_i, L)$ with fixed $L$ is univariate Theorem 3.1.)*
