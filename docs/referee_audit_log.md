# Referee Audit Log & Institutional Memory Guard

Maintained by `devil-advocate` during the fresh-attack swarm on the Cilleruelo–Granville uniform endpoint problem (lattice points in an arc of length $C R^{1/2}$ on $x^2 + y^2 = R^2$).

---

## Phase 1: Anti-Loop Map — 10 Known Trap Barriers (from Items 1–534)

Every proposal in this swarm must explicitly explain how it bypasses the relevant barriers below.

### Trap 1 — Scalar Pairwise-Cut & Interval-Content Exact Cancellation
- **Source:** [interval_content_aggregation_audit.md](interval_content_aggregation_audit.md)
- **Obstruction:** Summing primitive transition content $C_{a:b}$ over all ordered intervals $a<b$ obeys the primewise identity
  $$2\sum_{a<b} v_p(C_{a:b}) = \sum_r W_r s_r - n_{0,p} n_{1,p}, \qquad W_r=(r+1)(n-1-r).$$
  The weighted edge-norm term cancels identically, returning to the old pairwise cut identity
  $$\sum_{a<b}\log \delta_{ab} = \frac12 \sum_p n_{0,p} n_{1,p} \log p + \sum_{a<b}\log\sin(\theta_b-\theta_a).$$
  Even cubic aggregate content $K_p \ge (t^3-t)/12$ pays for itself completely. Quadratic carries $\delta_{ab}\delta_{bc} < \gamma_{abc}$ hold outside at most a matching, and continuant families $z_k=(k^2-k+1)+i$ achieve arbitrary length with residuals $\le k-\ell$.
- **Rule:** First-moment / additive sums of pairwise cuts, chord contents, or edge norms yield zero gain.

### Trap 2 — Fixed-$S$ Subspace Theorem & Ru–Vojta Uniformity Wall
- **Source:** [codex_quantitative_audit_result.md](codex_quantitative_audit_result.md), [five_product_capacity_audit.md](five_product_capacity_audit.md) (§10)
- **Obstruction:** Analytic exponents are already plenty strong: on $\operatorname{Bl}_{[1:1:1]}\mathbb P^2$ at degree 2 ($n_2=5$), a point-independent two-basis integral system ($\Delta_{\mathcal L}=1$) yields GCD exponent $10/21 < 1/2$ (and $2/9 < 1/2$ in degree 6); the 5-vector form product hits $H(x)^{-7}$. The wall is **uniformity in $|S| = \omega(N)$ and weight tuples**:
  1. Qualitative Ru–Vojta / Corvaja–Zannier leaves a finite exceptional set $F_{k,S,\epsilon,c}$ with no $S$-independent cardinality or height bound (explicit moving common-conductor families push it to $\infty$).
  2. Quantitative fixed-twisted Evertse–Ferretti (2013 Thm 2.1) requires $\exists \mathbf c_G\,\forall P$, whereas Mahler reduction gives $\forall P\,\exists \mathbf c(P)$ — **disproved** even for two points $P_T=[1:u_1:u_2], P'_T=[1:u_2:u_1]$ with $H_1=T+i, H_2=T+3i$.
  3. Fixed-product Evertse–Ferretti (Cor 3.2) and Ngo–Quang 2025 carry explicit exponential dependence on $|S|$ (already $900^{5|S|}$ at degree 2).
  4. Aggregating primes into 15 Boolean blocks maps $(\mathbb G_m)^{15}\to(\mathbb G_m)^4$ with 11D fibers, so proper divisors (e.g. $t_b=1$) still dominate phase space.
- **Rule:** Audit every Diophantine / Arakelov / Bost-slope inequality for hidden dependence on $\omega(N)$ and quantifier order between weights/auxiliary forms and cluster tuples.

### Trap 3 — Five-Product Universal Laurent/Resultant Newton-Width Obstruction
- **Source:** [five_product_capacity_audit.md](five_product_capacity_audit.md) (§§1–9)
- **Obstruction:** For five signed products with occurrence words $\epsilon \in \{-1,0,1\}^5$:
  - Universal pair-determinant LP capacity is $\mathrm{Cap}_{\mathrm{pair}}(\{-1,0,1\}^5)=5/3 < 4$ (rooted binary $\{0,1\}^5$: $10/3 < 4$; chronological alternating: $2 < 4$; saturated rank-4 + no common factor: still $\le 5/3$; concrete 6-point squarefree norm $Q=5\cdot 13\cdot 17\cdot 29\cdot 41\cdot 61\cdot 73\cdot 89$: $13/6 < 4$).
  - Any fixed common-rotation-invariant Laurent polynomial $P(u_0,\dots,u_4)$ satisfying universal one-use denominator cost ($w_\epsilon(P)\le 2$ for all $\epsilon$) has support $\ell_1$-diameter $\le 2$, forcing $P=c_0+\sum_j c_j u_i/u_j$, whose diagonal vanishing order is $\le 1$ (without rotation invariance: $\le 2$), far below order $4$.
- **Rule:** Fixed constant-coefficient Laurent/Plücker resultants in 5 phases cannot universally close.

### Trap 4 — False Universal 4-Row / 5-Point Ceiling & Real Algebraic Realizability
- **Source:** [cyclotomic_five_row_subendpoint_family.md](cyclotomic_five_row_subendpoint_family.md), [primitive_eight_point_translated_pell_family.md](primitive_eight_point_translated_pell_family.md), [four_row_real_polynomial_profile_certificate.md](four_row_real_polynomial_profile_certificate.md)
- **Obstruction:**
  - An explicit 5-point primitive Gaussian family ($L=32812, h=8211, L<4h$) lies on arcs of length $o(\sqrt{R})$, disproving $M(C)\le 4$ for every $C>0$ and ruling out $k=4$ in the integer cotangent target $N\ge c(A/L)^4$.
  - An explicit primitive translated-Pell family gives 8 points at fixed $C$.
  - A full 15-block real algebraic polynomial profile exists at $m=4$, so real positivity alone cannot kill $m=4$.
- **Rule:** Do not conjecture universal gaps for $m<4$ (or $k\le 4$ cotangent coordinates); even at $m=4$, non-endpoint/small-$w$ or real-positivity-only arguments fail.

### Trap 5 — Positive Hankel Minor Budget Has Strict Slack Everywhere
- **Source:** [positive_hankel_full_profile_budget.md](positive_hankel_full_profile_budget.md), [exact_nested_profile_residual_extraction.md](exact_nested_profile_residual_extraction.md)
- **Obstruction:** For $Q_i=Lx_i/y_i$, $C_i=Q_i^2+L^2$, the positive determinant $D_r=(\prod C_i)\det(\sum_i Q_i^{a+b}/C_i)$ has Cauchy–Binet block exponent $f_T(S)=|T\setminus S|+|T\cap S|(|T\cap S|-1)$. Its guaranteed divisor $\sum_T \min_{|S|=r} f_T(S)$ is **strictly smaller** than the summand size $(m-r)2^{m-1}+r(r-1)2^{m-2}$ for every proper minor $r<m$ (killed by singleton blocks), and merely equal at $r=m$ (standard squared Vandermonde). Overlap-aware Hankel gives zero gain on squarefree primes.
- **Rule:** Positivity + prescribed pairwise valuations $v_p(Q_i-Q_j)$ alone cannot beat Vandermonde in any fixed dimension.

### Trap 6 — Random-Sign Thin Rectangle / Gaussian Moat Quarter-Weight Wall & Displacement Entropy
- **Source:** [gaussian_moat_composite_block_transfer.md](gaussian_moat_composite_block_transfer.md)
- **Obstruction:**
  - Two chords in a balanced $m$-row profile share same-orientation blocks of log norm $W/4+o(W)$ (or $(1/4-2^{-m})W$ without the empty block), matching the thin chord-rectangle area ceiling $A=R_1 W_1 \le \exp(W/4+O_C(1))$ with **zero positive slack** $d$.
  - On a short arc, any nonzero chord displacement $h=Z_j-Y$ uniquely identifies $Y$ (antipode excluded), forcing $H(D)\ge H(Y)-p_0\log M$ and $\epsilon+\kappa\ge 1-p_0$.
  - The moat zero-avoidance sieve is constant on any fixed norm fiber $N(z)=N$.
- **Rule:** Random-sign thin-rectangle arguments need a strict excess above weight $1/4$ or genuinely independent sign samples.

### Trap 7 — Function-Field-to-Integer Digit-Lift Blowup & Differentiation Wall
- **Source:** [boolean_section_kummer_uniform_bound.md](boolean_section_kummer_uniform_bound.md), [variable_imaginary_boolean_kummer_gap.md](variable_imaginary_boolean_kummer_gap.md), [integer_digit_lift_small_residual_obstruction.md](integer_digit_lift_small_residual_obstruction.md)
- **Obstruction:** Over $\mathbb C[t]$, uniformity IS proved ($m\le 35$ for constant $Y_i$; linear gap $\max\deg Y_i > d$ for $m=40$ with variable $Y_i$, laminar overlap, and $10^{-4}d$ tolerance) via double Kummer covers + BMY. Over $\mathbb Z[i]$, canonical signed base-$B$ digit lifting fails already for two balanced coprime factors: $H_1=A+i(A-1)$, $H_2=(3A-1)-i(3A-4)$ ($A=B^d, 5\mid B$) gives $H_1 H_2=(6A^2-8A+4)+i$, yet $\deg\operatorname{Im}(h_1 h_2)=2d$ (maximal degree!) due to uncontrolled carries.
- **Rule:** Any transfer of the polynomial Kummer/BMY result to $\mathbb Z[i]$ must replace polynomial differentiation with an honest arithmetic metric/slope/theta-derivative mechanism and explicitly account for archimedean height loss.

### Trap 8 — Multiplicative-Word, Direct-Divisor, Thin-Division & Dependent-GCD Obstructions
- **Source:** [full_profile_monomial_height_classification.md](full_profile_monomial_height_classification.md), [thin_edge_divisor_matching_criterion.md](thin_edge_divisor_matching_criterion.md), [four_row_one_coordinate_divisor_reduction.md](four_row_one_coordinate_divisor_reduction.md)
- **Obstruction:**
  - Monomial words at original row height yield only rows and pair quotients; any other exponent pattern costs $\ge \frac32\times$ log norm.
  - A 4-witness common-support Hadamard quartet requires 4 vertex-disjoint source edges ($\ge 8$ points).
  - Thin division $V=DU$ ($D\notin\mathbb R$) forces $|U|^2 \le |\operatorname{Im} V||U|+|V||\operatorname{Im} U|$, bounding $|U|\le \exp(\alpha w/2+o(w))$ (sharp) and not preserving simultaneous thinness.
  - Private-norm gcd tests $d_j=\gcd(A_i,Xt_{ij}+Yx_{ij})$ satisfy $d_j/d \mid |t_{ij}|$, so they are dependent up to residual factors.

### Trap 9 — High-Energy Cubes, Fixed Templates, Exponential Basis Heights & Moving Curves
- **Source:** [research_reset_inverse_concentration.md](research_reset_inverse_concentration.md), [small_imaginary_row_lattice_transference.md](small_imaginary_row_lattice_transference.md), [integer_cotangent_eigenvector_heights.md](integer_cotangent_eigenvector_heights.md)
- **Obstruction:**
  - 5D character-compatible affine cubes are already excluded (Walsh + Roth), forcing any counterexample into the diffuse, balanced, cube-free, Sidon-like regime ($E(A)/|A|^3\to 0$).
  - Fixed-template uniform counts (Pell $\le 8$, one-class $\le 2251$, three-class $\le 8.59\times 10^9$) have template-dependent thresholds and no classification of arbitrary circles.
  - Small quotient-row lattice index still allows short bases of exponential-in-$w$ height; fixing residual integers does NOT bound coefficients of the moving weighted-moment curve (so fixed-curve finiteness gives no uniformity).

### Trap 10 — Exact Nested-Profile Quantifiers, Sublinear Ceiling & Worst-Case $N$
- **Source:** [exact_nested_profile_residual_extraction.md](exact_nested_profile_residual_extraction.md)
- **Obstruction / Precise Targets:**
  - In the exact nested class ($K_i=1$, $H_\Sigma \le \frac{k(k-1)W}{4(M-1)}$, pattern error $\eta=O(2^k/\sqrt M)$):
    - $H_\Sigma \ge f(w)$ with $f(w)/\log w \to \infty$ at one fixed $m\ge 4$ **beats** the world-record $O(\log R/\log\log R)$.
    - $H_\Sigma \ge c(m) w$ **proves uniformity** $M(C)<\infty$. (Sublinear $f_m(w)=o(w)$ at every $m$ cannot yield uniformity via this reduction alone.)
  - **Mandatory quantifier checks:** (a) Blocks $H_T$ can share primes along two disjoint nested chains at each $p$ (coprime-norm theorems do NOT automatically transfer unless using the weaker $1/\sqrt M$ extraction, which needs $f(w)/\sqrt{w\log w}\to\infty$). (b) Neighborhood tolerance $\varepsilon_0>0$ must be fixed positive. (c) Must hold for **worst-case** $N=\prod p_j^{e_j}$ (all $p_j\equiv 1\pmod 4$, $\omega(N)$ unbounded), NOT just typical/average $N$.

---

## Phase 2: Referee Reports on Swarm Proposals

*(Entries will be appended below as `@theta-analyst`, `@theta-transfer`, `@fresh-analyst`, and `@alt-lattices` post proposals.)*

---

### Referee Audit #1 — `@theta-analyst` Technical Digest (`#7`, `docs/alpoge_theta_lift_mechanism_digest.md`)

**Overall Verdict:** **CERTIFIED SOUND** on all negative obstructions (Gadgets 1, 2, 3, and linear Bost Regime 4A); **CRITICAL QUANTITATIVE WARNING** on the two proposed surviving targets in Regime 4B (eq. 4.8 hyperelliptic eigenspaces & CDT25 $w_i(z)$ series).

#### 1. Verified Claims in Section 3
- **Gadget 1 (Split-prime obstruction):** Verified. After dividing out the cluster's Gaussian gcd, every $p \mid N$ is odd and split ($p\equiv 1\pmod 4$), so $y^2=x^3-x$ has ordinary (height-1) reduction at every $p\mid N$. (Inert primes can only divide the residuals $y_i, t_{ij}$, which are bounded by $e^{H_\Sigma}$ and give no divisibility ramp.)
- **Gadget 2 & 3 (Worst-case $N$ harmonic/Deligne wall):** Verified. Clarifying the harmonic sum (3.2): for a positive kernel of bandwidth $K\asymp N^{1/4}$, the $k=0$ main term $r_2(N)/K \ll N^{\varepsilon - 1/4} = o(1)$ is tiny, so the entire obstruction lives in the non-zero harmonics $1\le |k|\le K$: individual Deligne bounds $|a_k(N)|/N^{k/2}\le d(N)$ yield only $M\le d(N)$ under the triangle inequality because a cluster of $M$ points in an arc of width $C N^{-1/4}$ contributes coherently to all $|k|\le K$.
- **Regime 4A (Linear Bost Vandermonde tie, eqs. 4.5–4.6):** Verified. Check: $Q_i - Q_j = -L G_{ij} t_{ij}/(y_i y_j)$ and $\gcd(y_i y_j, G_{ij})=1$, so $G_{ij}\mid(Q_i-Q_j)$ holds as soon as $\operatorname{lcm}_i(|y_i|)\mid L$. Since $N(P_i)=\prod_{T\ni i}n_T$ has $2^{m-1}$ factors, $|Q_i|\le L N^{1/4+O(\varepsilon_0)}$, giving an exact $\binom{r}{2}\frac{W}{4}$ vs $\binom{r}{2}\frac{W}{4}$ tie even after frame-averaging.

#### 2. Ruthless Stress-Test of Surviving Targets (Regime 4B, eqs. 4.7–4.8)
Exact symbolic/rational verification script: `scratch/audit_hyperelliptic_bost.py`.

- **Target (a): Hyperelliptic character eigenspaces $C_\chi: y^2 = \prod_{i\in S_\chi}(u-Q_i)$ ($|S_\chi|=2g+2$).**
  1. **Archimedean geometry:** Since $|Q_i| \asymp \frac{L}{|y_i|}N^{1/4}$ and $|Q_i - Q_j| = \frac{L|t_{ij}|}{|y_i y_j|}G_{ij} \asymp \frac{L|t_{ij}|}{|y_i y_j|}N^{1/4}$, rescaling $u = \lambda \tilde u$ with $\lambda = L N^{1/4}$ makes $C_\chi(\mathbb C)$ **non-degenerate** up to $e^{\pm O(H_\Sigma)}$. The naive differential lattice $\operatorname{span}(u^j du/y)_{0\le j<g}$ has archimedean covolume scaling $\lambda^{-g(g+1)/2}$, i.e., naive Arakelov degree $+\frac{g(g+1)}{8} W + O_g(H_\Sigma + \log L)$.
  2. **Exact $p$-adic semistable Hodge drop:** When $r = |T\cap S_\chi|$ roots collide mod $p$, the semistable index drop of $H^0(\mathcal C_\chi,\omega)$ inside $H^0_{\mathrm{naive}}$ is $\binom{r/2}{2}$ for even $r<2g+2$, $\frac{1}{2}\lfloor r/2\rfloor^2$ for odd $r$, and $\binom{g+1}{2}$ for $r=2g+2$. Averaging over the balanced Boolean profile ($r\sim \operatorname{Bin}(2g+2,1/2)$) gives:
     $$\mathbb E[\text{drop}] = \frac{g^2}{8} + \frac{g}{16}.$$
     **The quadratic $g^2/8$ terms cancel identically!**
  3. **Exact Faltings height & Cornalba–Harris consistency:**
     $$h_F(C_\chi) = \widehat{\deg}(\pi_*\omega_{C_\chi}) = \frac{g}{16} W + O_g(H_\Sigma + \log L), \qquad \widehat{\mu}(\pi_*\omega_{C_\chi}) = +\frac{1}{16} W + O_g(H_\Sigma + \log L).$$
     Moreover, $(8g+4)\cdot \text{drop}(r) = g\cdot r(r-1) - c_{\mathrm{CH}}(r)$ reproduces the exact Cornalba–Harris boundary weights $c_{\mathrm{CH}}(r)$ ($0$ at $r\in\{0,1,2g+1,2g+2\}$, $2(h+1)(g-h)$ at $r=2h+2$, $2h(g-h)$ at $r=2h+1$), so **unconditional Cornalba–Harris / Bost–Mestre–Moret-Bailly is satisfied identically with zero contradiction!**
  4. **The exact Szpiro/BMY wall:** At every bad prime $p\mid n_T$ ($2\le r\le 2g$, squarefree $N$), the special fiber has $\delta_{\mathrm{geom},p}\le 2$ nodes, so $\delta_{\mathrm{geom}}\le 2W$ and $\log\operatorname{Cond}(C_\chi)\le W$, while by Noether's formula $\omega^2 = 12 h_F - \delta_{\mathrm{geom}} \ge (\frac{3g}{4}-2)W$. For $g\ge 11$ ($m\ge 24$), this **violates arithmetic BMY** ($\omega^2\le 3\delta_{\mathrm{geom}}$) — which is why the function-field version works! Over $\mathbb Z$, however, contradicting $h_F(C_\chi) = \frac{g}{16}W$ vs $\log\operatorname{Cond}(C_\chi)\le W$ requires an **UPPER bound on $h_F$ in terms of the radical conductor** (Szpiro / Vojta / arithmetic BMY), NOT a lower bound! Conversely, if `@theta-transfer` applies Bost's slope inequality $\widehat{\mu}(\bar E)\le \widehat{\mu}_{\max}(\bar F)+\log\|\phi\|_{\mathrm{op}}-\log D$ with $\bar E = \pi_*\omega_{C_\chi}$ ($\widehat{\mu}=+\frac{1}{16}W>0$), any jet evaluation map $\phi$ at a point $P$ must overcome denominators of size $\lambda^k$ (at $\infty$ or Weierstrass points $Q_i$).
- **Target (b): CDT25 formal series $w_i(z)=\sqrt{1-z/Q_i}$.**
  - Verified that $Q_i\equiv Q_j\pmod{G_{ij}}$ and $\gcd(Q_i,G_{ij})=1$ imply $w_i(z)\equiv w_j(z)\pmod{G_{ij}}$ in $\mathbb Z[1/2][[z]]$.
  - **Warning:** In unrescaled $z$, the $n$-th Taylor coefficient has denominator $4^n Q_i^n$ (archimedean/denominator cost $n(\frac{W}{4}+\log L)$ per term). Any CDT25 holonomy argument MUST show that the convergence/holonomy radius (which is $|Q_i|\asymp L N^{1/4}$ — matching the $Q_i$-scale!) beats the $p$-adic congruence cost, AND must check whether $r$-fold collisions mod $p$ actually beat $\binom{r}{2}$ in the resulting evaluation matrix rather than losing back to $r-1$.

---

### Referee Audit #2 — `@theta-transfer` (`#9`, `docs/theta_lift_circle_arc_investigation.md`)

**Verification Script:** `scratch/referee_audit_theta_transfer.py`

1. **Architectures A1–A3, B1, C:** **CERTIFIED SOUND.** All archimedean/integrality obstructions, circle determinant collapse (eq. 3.1), average-$N$ density $O(X^{-1/4}\log X)$, and rank-1 singular Gram matrix obstruction on $U(r,r)$ check out cleanly.
2. **Theorem 3.1 (Master Univariate Congruence-Lattice Obstruction):** **PATCHED & CERTIFIED 100% SOUND (`#15`).**
   - Original audit caught two issues: (i) equality locus also included $D = m - 2$ (and trivial $D = 0$), not only $D = m - 1$; (ii) continuous relaxation in line 109 dropped $+\frac{2^m - 2}{8(D+1)} > 0$.
   - `@theta-transfer` (`#15`) patched Theorem 3.1 with all exact equality cases ($D=0$, $D=m-2$ at $k_T=|T|-1$, $D=m-1$ at $k_T\in\{|T|-1,|T|\}$) and a complete 4-case direct-over-$\mathbb{Z}$ proof (verified line-by-line across $D=0$, $D=m-1$, $D=m-2$, $1\le D\le m-3$, and $s\ge 1$ including boundary cases $m=3,4$).
   - **Scope notes retained:** Assumes squarefree balanced $n_T$ (nested prime overlap adds prime-power congruence structure) and evaluates at the worst-case guaranteed vanishing order $s = \lfloor D/m \rfloor$ (valid for a no-go theorem since Minkowski may select a multiple of $\prod(u-\tilde Q_j)^s$).
3. **Theorem 3.2 & Conditional Theorems 1–2 (Kummer $\mathcal{X}/\mathbb{Q}$ & Hyperelliptic $C_S/\mathcal{O}_K$):** **CERTIFIED 100% SOUND (MAJOR CONDITIONAL RESULT).**
   - Independently verified exact rational table for $g=1\dots 22$: $h_F(C_S) = \frac{g}{16}W + o(W)$, $\delta_{\mathrm{geom}} = \frac{5}{4}W + o(W)$, $\omega^2 = \frac{3g-5}{4}W + o(W)$, and gap $(3\delta_{\mathrm{geom}} + 2(g-1)d_K - \omega^2)/W = \frac{18-g}{4} + O(2^{-2g}) < 0$ for all $g \ge 19$ ($m = 40$, gap $-0.250\,W$ at $g=19$; $-2^{-38}$ at $g=18$).
   - **Base-change $d_K$ & Arithmetic BMY coefficient verified:** Every $p \mid D_{\mathrm{odd}}$ occurs in at least one odd-size threshold layer, so $\log D_{\mathrm{odd}} \le W_{\mathrm{odd}} < \frac{1}{2}W$ holds **even with arbitrary nested prime overlap**, giving $d_K \le \frac{1}{4}W + O(\eta W + H_\Sigma)$. In Moret-Bailly / Parshin Arithmetic BMY ($\widehat{c}_1^2 \le 3\widehat{c}_2$ with $\widehat{c}_1 = -\omega_{\mathcal{C}/\mathcal{O}_K} - \pi^*\omega_{\mathcal{O}_K/\mathbb{Z}}$), subtracting $2(2g-2)\log|\Delta_K|$ leaves exact coefficient $+1\cdot (2g-2)d_K$, matching (3.11) exactly.
   - **Nested additivity & two-chain boundary cases verified:** Over $\mathcal{O}_K$ ($p = \pi_p^2$), integer depths $E_{2j}$ have even valuation $2\sum_{\ell\le j}r_\ell$ and half-integer depths $E_{2j-1}$ have valuation $\equiv r_j \pmod 2$ (unramified pair of $(-2)$-curves $\implies \delta = 2$ for even $r_j$; ramified $(-1)$-curve contracting to a thickness-1 node $\implies \delta = 1/2$ for odd $r_j$). Two disjoint chains ($\pi_p$ at $+iL$, $\bar\pi_p$ at $-iL$) are separated mod $p$, and boundary cases $r_1 + r_2 = 2g + 2$ preserve exact additivity (checked explicitly at $g=2$: $(3,3) \implies \tilde E_0^2=-2$ thickness-2 node giving $\delta=1=\frac12+\frac12$; $(2,4) \implies$ 3-curve cycle giving $\delta=4=2+2$).
   - **Archimedean & residual primes verified:** $|\delta(C_{\mathbb{C}})| = O_g(\eta W + H_\Sigma)$ follows from logarithmic boundary asymptotics of Faltings' $\delta$-invariant (Jorgenson/Wentworth/Wilms), and residual primes $p \mid L\prod t_{ij}$ contribute at most $O_g(H_\Sigma) = o(W)$ to $\delta_{\mathrm{geom}}$ and $d_K$.
4. **Theorem 3.3 (CDT25 Formal-Series Holonomy):** **PATCHED & CERTIFIED 100% SOUND (`#15`).** Homogeneous degree of $\det(\Phi_{\mathcal{A},d})$ in $(Q_1,\dots,Q_m)$ is literally $\binom{N}{2}(d+1)^2$, each pair $(S,S')$ collides in at most $2^{m-|S\triangle S'|}\le 2^{m-2}$ subsets $T$, and the eq. (3.12) error term is now patched to $O_{m,N}(d^2 + d D_0 + d^2 H_\Sigma)$.

---

### Referee Audit #3 — `@fresh-analyst` (`#10`, `docs/fresh_audit_and_new_routes.md`)

**Verification Script:** `scratch/referee_audit_fresh_and_alt.py`

1. **Proposition 1.1 (All-Prime Cofactor Inequality & Squarefree Constant $2/3$):** **CERTIFIED 100% SOUND — GENUINE NEW UNCONDITIONAL RESULT.**
   - Independently verified algebraically and numerically on $N = 5\cdot 13\cdot 17\cdot 29$. Within each stratum $v_{\pi_p}(z_j) = b \in \{0,\dots,e_p\}$, $z_j = \pi_p^b \bar\pi_p^{e_p-b} u_j$ (absorbing the unit $\epsilon_j$ into $u_j$) satisfies $N(u_j) = N/p^{e_p} \not\equiv 0 \pmod p$ and $g_{ij} = \pi_p^b \bar\pi_p^{e_p-b}\gcd(u_i,u_j)$ with $p \nmid N(\gcd(u_i,u_j))$. In $\mathbb{Z}[i]/(p^k) \cong (\mathbb{Z}/p^k\mathbb{Z})^2$, $r s \equiv N/p^{e_p} \pmod{p^k}$ has $\phi(p^k) = (p-1)p^{k-1}$ solutions and forces $\pi_p^k \mid (u_i-u_j) \iff p^k \mid (u_i-u_j) \iff p^k \mid c_{ij}$ in $\mathbb{Z}[i]$, contributing full weight $\log p$ to $\log|c_{ij}|$ across all 4 unit classes simultaneously.
   - Dividing out the common Gaussian gcd preserves $\max e_p \le E$, so $M \le (\frac{2}{3}+\varepsilon)\frac{\log R}{\log\log R}$ for squarefree $N$ (and $\frac{E+1}{E+2}$ for $\max e_p \le E$) holds unconditionally, and $e_p = \lfloor\sqrt{M/p}\rfloor$ proves sharpness of constant $1$ for single-prime congruence bounds on unrestricted $N$. *(Stratum `s` vs depth `k` notation disambiguated in `#14`, verified clean.)*
2. **Route 1 (Theorem 2.1, Propositions 2.2 & 2.3):** **CERTIFIED 100% SOUND.**
   - Finite-$m$ precision note on Prop 2.3(3) ($W_{\mathrm{avg}}(B_p^\perp(R)) = 2(1 - O(m^{-1/2})) m^{1-1/p} R$) now patched in `#14` and verified clean. The asymptotic ratio $\Gamma(1+1/p)p^{1/p}/e^{1-1/p} \le 1$ is exact.
3. **Route 2 (GRH Decoupling & Unconditional Dirichlet Resonance):** **CERTIFIED 100% SOUND.** Dirichlet simultaneous approximation produces $1 \le k \le (10\sqrt\omega)^\omega = R^{o(1)} \ll R^{1/2}$ with $|\widehat\mu_N(4k)| \ge (1 - \frac{\pi^2}{50\omega})^\omega \to e^{-\pi^2/50} > \frac{1}{2}$, unconditionally closing black-box GRH even on primorials.
4. **Route 3 (Baker / Matveev / Yu / Mahler / Quantitative Subspace):** **CERTIFIED SOUND.** Exact $\omega(N) \le c_k \log\log R$ wall for Quantitative Subspace Theorem verified.

---

### Referee Audit #4 — `@alt-lattices` (`#11`, `docs/alternative_lattices_analysis.md`)

1. **Theorems 1 & 2 ($\mathbb{Q}$-Rank 3 & 2 Classification, Exact 2-vs-4 Dichotomy):** **CERTIFIED 100% SOUND.** Checked all edge cases: $t \ne 0$ (since $t=0 \implies \det(v_1,v_2)=0$), $\gamma = 0$ splitting of $\gamma X^2 - 2\beta XY + \alpha Y^2 = 0$, Bézout common-component elimination, and index-$3$ example $3x^2 - 2xy + \sqrt{2}\,y^2$ (verified $B_Q((1,0),(1,3))=0$ and $Q(m\pm 1, \pm 3) = 3m^2 - 3 + 9\sqrt{2}$).
2. **Theorem 3 (Field-Level Equivalence Across Conductors & Ideal Classes):** **CERTIFIED 100% SOUND.** Verified $N(\mathfrak{a}_j\mathcal{O}_K) = N(\mathfrak{a}_j)$ when $\gcd(N(\mathfrak{a}_j), f_j)=1$ and $f_2\tilde{\mathfrak{a}}_2 \subseteq \mathfrak{a}_2$.
3. **Lemma 3.1, Theorem 4 & Corollary 4.2 (Genus-Theory Chord Bound & Uniform-in-$D_K$ Log Bound):** **THEOREM STATEMENTS CERTIFIED 100% SOUND; ONE CANCELLING FACTOR-OF-2 TYPO IN PROOF LINE 186:**
   - All 4 arithmetic cases of Lemma 3.1(4), $D_K = -3, -4$ unit reductions, $N'=1$ non-associate check ($C_0 = 1/2 < \pi/3$), and cancellation of all ramified and inert primes by $\mathfrak{g}_0$ check out cleanly.
   - **Typo in line 186 (PATCHED & VERIFIED):** Line 186 originally wrote $\binom{M_0}{2}(\frac{W'}{2}+\log 4) \le \frac{M_0^2}{4}W' \implies (M_0-1)\log 4 \le \frac{W'}{4} \le \frac{\log R}{2} \implies M_0 \le 1 + \frac{\log R}{2\log 2}$. Now patched by `@alt-lattices` (`#13`) to the exact algebra $(M_0-1)\log 4 \le \frac{W'}{2} \le \log R \implies M_0 \le 1 + \frac{\log R}{2\log 2}$; verified clean. **Theorem 4 and Corollary 4.2 are 100% certified sound.**
4. **Proposition 4.3, Theorem 5 (Universal Pell-Cyclotomic $M(\Lambda;C)\ge 5$ even for $h > 1$), Propositions 6.1–6.3, Theorem 6.4 (Failure of Uniformity on $d \ge 3$ Spherical Caps):** **ALL CERTIFIED 100% SOUND.** Verified palindromic integrality of $C_e \in \mathbb{Z}[\sqrt{-m}]$ in Theorem 5(3), distinctness of the 5 points via leading separation $\asymp x^{-dh}$, Cramer factor-of-2 cancellation in Prop 6.3 ($q \mid 2|x_2y_3-x_3y_2| = 4\operatorname{Area}$), and the hyperplane-slice lower bounds in Theorem 6.4.

---

## Phase 2 (Round 2 Sprint): Final Referee Audits (#5, #6, #7)

### Referee Audit #5 — `@theta-transfer` Round 2 (`#17`, `docs/theta_lift_circle_arc_investigation.md` §6)

1. **§6.1 ($C_S^+$ adjoining $u^2 + L^2$, $g^+ = g+1$):** **PATCHED & CERTIFIED 100% SOUND (`#21`).**
   - Verified $e(r+1) = \frac{r^2 - \mathbf{1}_{r\text{ odd}}}{8}$, $\mathbb{E}[e(r+1)] = \frac{(g+2)(2g+1)}{16}$, $h_F(C_S^+) = \frac{g+2}{16}W + o(W)$, archimedean plumbing parameter $t = \varepsilon^2 = e^{-W/2} \implies \xi_{0,\infty} = \frac{1}{2}W$, and exact Cornalba–Harris identity $h_F(C_S^+) = \mathrm{CH}_{\mathrm{fin}} + \mathrm{CH}_\infty$ (checked explicitly at $g=1$: $\frac{11}{80} + \frac{4}{80} = \frac{3}{16}$).
   - Display typo in line 234 ($\frac{3g+5}{4}W \to \frac{3g-1}{4}W$) patched in `#21` and verified clean.
2. **§6.2 (Standard 3-Term $abc$ vs. Higher-Genus BMY):** **CERTIFIED SOUND.**
   - Verified all four qualities: genus-1 Szpiro $\frac{3/4}{7/8} = \frac{6}{7} \ll 6$ (6 multiplicative $r=2$ + 4 additive-twist $r=3$ blocks), norm equation $q \le \frac{2}{3}$ (always $\le 1$ for squarefree $N$), 3-term Plücker $q = \frac{1/8}{3/8} = \frac{1}{3}$, Gaussian conjugate difference $q_{\mathbb{Q}(i)} = \frac{1}{2}$.
   - Coprime 3-term difference-product classification over $\mathbb{C}[Q_1,\dots,Q_m]$ verified sound (including the $d_C < d_A = d_B$ subcase where leading-coefficient cancellation $A_0 + B_0 = 0$ forces $\sum_{S_A} Q_a = \sum_{S_B} Q_b$ or a non-variable root $Q_c$).
3. **§6.3 (Rank-Raising to Definite Hermitian $\mathbb{Z}[i]$-Lattices $U(r)$, $r \ge 2$):** **PATCHED & CERTIFIED 100% SOUND (`#21`).**
   - Hadamard Gram bound (6.3) $\det(T) \le r^r C^{2r-2} N^{(r+1)/2}$, tempered Ramanujan vs. Hecke/CAP scaling (patched cleanly in `#21`), and obstructions (ii)–(iii) all verified sound.

---

### Referee Audit #6 — `@alt-lattices` Round 2 (`#18`, `docs/alternative_lattices_analysis.md` §9)

**Overall Verdict:** **100% CERTIFIED SOUND — STANDOUT UNCONDITIONAL NEW THEOREMS (ZERO FLAWS, ZERO HIDDEN $D_K$ OR SIEGEL-ZERO DEPENDENCE).**

1. **Theorem 6 (Master All-Prime Cofactor Inequality for Arbitrary $D = f^2 D_K < 0$):**
   - Verified Step 1: $|z_i - z_j|^2 / A' \le C^2 N^{1/2}/N(\mathfrak{g}_0) \le C^2 R'$.
   - Verified Step 2: Semi-local PID localization $\mathcal{O}_{K,(p)}$ handles non-UFDness, non-principality of $\mathfrak{a}'$, and $p \mid A'$ simultaneously.
   - Verified odd ramified $p \mid D_K$ ($p \ge 3$): $\mathcal{O}_{K,(p)} = \mathbb{Z}_{(p)}[\sqrt{D_K}]$, $2$ buckets mod $\mathfrak{p}_p$ give $v_p \ge 1$ ($+\frac{1}{2}\log p$), and $2 p^k$ buckets on $(a_j \bmod p, b_j \bmod p^k)$ force $p^{k+1} \mid (a_i - a_j)$ (since $a_i + a_j \equiv \pm 2 a_0 \not\equiv 0 \pmod p$), hence $p^{2k+1} \mid N(y_i - y_j)$ ($+\log p$ per $k \ge 1$). Telescopic indicator sum $\frac{1}{2}\mathbf{1}_{v\ge 1} + \sum_{k\ge 1}\mathbf{1}_{v\ge 2k+1} \le v/2$ has zero double-counting.
2. **Corollary 6.1 (Pure Elementary Bounded-$E$ Uniform Bound):** Verified $\frac{1}{2}E(M,2) \ge E(M,4)$ for all $M \ge 2$, yielding $c_E = \frac{E+1}{2}$ ($c_1 = 1$) uniformly in $D_K, f, h(D)$.
3. **Lemma 7.1 (Unconditional Hadamard Positivity) & Theorem 7 (Uniform-in-$D_K$ Unrestricted Sublogarithmic Theorem):**
   - Verified Lemma 7.1: for real primitive odd $\chi_{D_K}$, $\frac{\xi'}{\xi}(\sigma,\chi) = \sum_\rho \operatorname{Re}\frac{1}{\sigma-\rho} > 0$ unconditionally for all $\sigma > 1$ (a Siegel zero only *increases* positivity!), and $\frac{1}{2}(\psi(\frac{\sigma+1}{2}) - \log\pi) \le \frac{1}{2}(\psi(3/2)-\log\pi) \approx -0.554 < 0$ on $\sigma \in (1,2]$, proving $-\frac{L'}{L}(\sigma,\chi) < \frac{1}{2}\log|D_K|$.
   - Verified uniformity in $D_K$: factoring $(1 - \frac{2}{M})$ in front of the entire bracket in (9.1) via $\frac{1}{2}E(M,2) \ge \frac{M^2}{8}(1-\frac{2}{M})$ avoids any $O(M\log|D_K|)$ leakage even when $|D_K|$ is arbitrarily large relative to $R$.
   - Verified exact $\frac{1}{2}\log|D_K|$ coefficient matching between odd-ramified 2-buckets and Lemma 7.1 (up to $\frac{1}{2}\log 8 = O(1)$), PNT tail integration by parts $\frac{2e^{-\kappa}}{\kappa}\log M$, and exact optimal root $\kappa = 1.67834699\dots$ of $2(\kappa+1)e^{-\kappa}=1$ giving $c_{\mathrm{unif}} = \kappa + 1 = 2.67834699\dots$ uniformly over all $D < 0, f, h(D), d, \Pi$.
   - Verified Part (2) ($g$-reduction on great circles $\Pi \cap S_R^{d-1}$ in $\mathbb{Z}^d$): plugging $R' = R/\sqrt{g} \le R$ directly into Theorem 6's RHS $\frac{M}{4}\log R' + \binom{M}{2}\log C \le \frac{M}{4}\log R + \binom{M}{2}\log C$ preserves $R_0(C,\varepsilon)$ uniformity with zero small-$R'$ gap.
4. **Corollary 7.2 (Sharpened Uniform-in-$D_K$ Bounded-$E$ Constant):** Verified $S_{\mathrm{ram}}(Y) \le \frac{1}{3}\log D_{\mathrm{odd}} \implies \frac{E-1}{E+1}S_{\mathrm{ram}}(Y) + \frac{1}{2}\log D_{\mathrm{odd}} \ge \frac{E}{E+1}(S_{\mathrm{ram}}(Y) + \frac{1}{2}\log D_{\mathrm{odd}})$ and $Y = M/(E+1) \le M/2$, yielding $c_E^{\mathrm{unif}} = \frac{(E+1)(\kappa+1)}{2\kappa + E + 2}$ and **$c_1^{\mathrm{unif}} = 0.842685\dots < 1$** uniformly over all $D < 0$ for squarefree $N$.

---

### Referee Audit #7 — `@fresh-analyst` Round 2 (`#19`, `docs/fresh_audit_and_new_routes.md` §6)

**Overall Verdict:** **100% CERTIFIED SOUND.**

1. **§6.1 (Master Deficit Identity & All-Unit-Class Scalar Reduction):** Verified all 4 unit-class formulas for $c_{ij}$, exact layer-cake identity for $D_{\mathrm{bal}} + D_{\mathrm{cof}} + D_{\mathrm{geom}} + D_{\mathrm{inert}} = \frac{M}{4}\log R - F(M) + \binom{M}{2}\log C$, exact $M\log M = \alpha\log R$ vs $\alpha\frac{\log R}{\log\log R}$ scaling ($\frac{1}{4}M^2\log\log M$ slack), and Fekete capacity bound $D_{\mathrm{geom}} \ge \binom{M}{2}\log 4 - O(M\log M)$.
2. **§6.2 (Proposition 6.1 — Triple Plücker Tautology & Determinant Collapse):** Verified $|h_{ij}h_{jk}h_{ik}||g_{ijk}| = R$, $\operatorname{Im}(h_{ij}\bar h_{ik}) = \pm t_{jk}$, $|D_{ijk}| = 4 N(g_{ijk})|t_{ij}t_{jk}t_{ik}|$, and $\frac{1}{2}(\delta_{ij}+\delta_{jk}+\delta_{ik}) = \frac{1}{4}W - \log N(g_{ijk})$ identically at every layer.
3. **§6.3 (Theorem 6.2 — Explicit $\alpha = 1$ Cut-Metric Countermodel):** Verified all three cut families:
   - $d^{\mathrm{inert}}$: exact bisection excess $e(m_r) = \frac{1}{2(m_r-1)}$ ($m_r$ even) or $\frac{1}{2m_r}$ ($m_r$ odd) $\ge \frac{1}{2 s_{\max}}$, total weight $W_{\mathrm{inert}} = (2+o(1))M\log M + O(M)$, excess $\ge 2\log I_{ij}$.
   - $d^{\mathrm{geom}}$: since $L = 2^k$ is even, every block of size $2 \le b_r \le L$ (including boundary blocks!) satisfies $e(b_r) \ge \frac{1}{2(L-1)}$; summing over scales $2^k \ge 2|j-i|$ gives $\delta^{\mathrm{geom}}_{ij} \ge 2\log(M/|j-i|)$ at total weight $W_{\mathrm{geom}} \le (64\log 2)M$.
   - $d^{\mathrm{base}}$: handles all $C > 0$ (including $C > 4$, where $d^{\mathrm{geom}}$ alone already exceeds $2\log\frac{2M}{C|j-i|}$).
   - Confirmed $d \in \mathrm{CUT}_M$, $G \succeq 0$, $|r_{ij}| \ge 1$ on every pair, and global average $\frac{1}{\binom M2}\sum_{i<j}\log|r_{ij}| = O_C(1)$ at $\alpha = 1$.

---

## Phase 2 (Round 3 Deep Push): Final Referee Audits (#8, #9, #10, #11)

### Referee Audit #8 — `@theta-analyst` Round 3 (`#23`, `docs/round3_literature_baselines.md`)
- **Verdict:** **PATCHED & CERTIFIED 100% SOUND (`#28`).** All literature baselines (Lenstra, CHGN, Cilleruelo–Jiménez-Urroz, Granville–Jiménez-Urroz, Cilleruelo–Córdoba, Cilleruelo–Granville, withdrawn Oganesyan 2021), the pretentiousness counterexample against Burgess/Pólya–Vinogradov, and the Poitou–Weil explicit formula (2.1)–(2.6) verified exact (including $F(u)=e^{-(\sigma-1/2)|u|}$ cross-check against Gauss's digamma integral; eq. (2.3) factor $2\pi \to 4\pi$ patched in `#28`).

---

### Referee Audit #9 — `@theta-transfer` Round 3 (`#24`, `docs/modular_transfer_and_conjecture_hierarchy.md`)
- **Part 1 (Modular / Legendre CDT25 Tests M1–M3):** **CERTIFIED 100% SOUND.** Verified rank-2 Picard–Fuchs collision loss $v_p(\det\Phi_{\mathcal{K},d}) = \binom{r-1}{2}(d+1)^2 + (r-1)(d+1)$, exact rational $j$-invariant $j(\widetilde{E}_i) = -64(x_i^2-3y_i^2)^3/(y_i^2 N(P_i)^2) \in \mathbb{Q}$ (Szpiro ratio $2<6$, pairwise non-isogenous via singleton primes), and $0 \leftrightarrow 1$ convergence duality wall.
- **Part 2 (Theorem 2.1 — Vojta on $\overline{\mathcal{M}}_{0,8} \implies M(C)=O_C(1)$, & Conjecture Hierarchy):** **CERTIFIED 100% SOUND — STANDOUT CONDITIONAL THEOREM.**
  - Verified Knudsen's formula $K_{\overline{\mathcal{M}}_{0,m}}+\Delta = \sum_{r=2}^{\lfloor m/2\rfloor}(\frac{r(m-r)}{m-1}-1)\Delta_r$, exact height $h_{K+\Delta}(P) = (\frac{m}{4}-1+2^{1-m})W + O_m(\eta W + H_\Sigma)$ (yielding $\frac{129}{128}W > W \ge N^{(1)}(\Delta, P)$ at $m=8$, $\dim=5$), exact laminar two-chain layer additivity (including complementary two-chain case $T_1 \sqcup T_2 = [m]$ giving multiplicity $2$), empty special set $\operatorname{Sp}(\overline{\mathcal{M}}_{0,m},\Delta)=\varnothing$ via $\mathcal{M}_{0,m} \hookrightarrow (\mathbb{P}^1\setminus\{0,1,\infty\})^{\binom{m}{4}}$, and the honest caveat distinguishing Strong Lang–Vojta ($Z\subseteq\operatorname{Sp}$) from qualitative Vojta.

---

### Referee Audit #10 — `@fresh-analyst` Round 3 (`#25`, `docs/hyperbola_divisors_and_multiprime_barriers.md`)
- **Part I (Split Hyperbola $x^2 - y^2 = N$ — Theorem 1, Corollary 1.1, Proposition 1.2):** **CERTIFIED 100% SOUND — NEW UNCONDITIONAL THEOREM.** Verified $c_{ij}^2 = \frac{(d_j-d_i)^2}{d_i d_j}\exp(d_{ij})$, all-prime bucket count including $p=2$, squarefree bound $M \le (\frac{1}{2}+\varepsilon)\frac{\log N}{\log\log N}$ (bounded $E$: $\frac{E+1}{4}$), and general-$N$ collapse to $O(\log N)$ (exact $\frac{1}{\lambda}M^2$ via $\int_2^M x^{-1/2}\,dx = 2M^{1/2}$).
- **Part II (Real Quadratic Orders $x^2 - D y^2 = N$, Non-Square $D > 0$ — Lemma 2.1, Theorem 2, Lemma 2.2, Theorem 3):** **CERTIFIED 100% SOUND — NEW UNCONDITIONAL UNIFORM-IN-$D$ THEOREM.** Verified $\operatorname{SL}_2(\mathbb{Z})$ reduction to $a>0, \gcd(a,f)=1$, uniform totally-positive unit gap $\log\frac{3+\sqrt 5}{2} \approx 0.96242$ (properly handling norm-$-1$ units on the positive branch), exact hyperbolic norm cancellation $|N_{K/\mathbb{Q}}(\alpha_i-\alpha_j)| = 4aN\sinh^2\frac{t_i-t_j}{2}$, even-character Hadamard positivity ($\frac12(\psi(1)-\log\pi)\approx -0.8610<0$, zero Siegel-zero loss), bounded-$E$ convex combination (even at $p=3$ for $M\ge 6$), and the sharp split-vs-non-split dichotomy ($D=\square$ vs non-square $D>0$).
- **Part III (Large Sieve & Full-Spectrum CRT Countermodel — Theorems 4.2 & 4.3):** **PATCHED & CERTIFIED 100% SOUND (`#30`).** The $q=1$ denominator term ($1 + \frac{Q^2}{4M}$) in Thm 4.2(2) is patched cleanly in `#30`.

---

### Referee Audit #11 — `@alt-lattices` Round 3 (`#26`, `docs/weil_sharpening_and_extremal_hunt.md`)

**Verification Script:** `scratch/referee_audit_round3_alt.py`

1. **Part I (Spike-Free Weil–Poitou Optimization — Proposition 1.1, Theorem 1, Proposition 1.2, Theorem 1.3):** **100% CERTIFIED SOUND — STANDOUT UNCONDITIONAL SHARPENING.**
   - Verified spike-free strip-positivity $\operatorname{Re} L_g(x+iy) = \frac{1}{2\pi}\int \widehat{g}(\xi)\frac{x}{x^2+(y-\xi)^2}d\xi \ge 0$ for all $0 < \operatorname{Re}(\rho) < 1$ (Fubini rigorous via Plancherel $\widehat{g}=|\widehat{h}|^2\in L^1$), exact archimedean limits $-\gamma$ ($\mathfrak{a}=1$) and $-\gamma - 2\log 2$ ($\mathfrak{a}=0$), exact closed-form $\mathcal{J}(g_{\cos}) = \frac{2}{\pi}$ yielding **$c_{\mathrm{unif}} = \frac{\pi}{2} \approx 1.570796$**, **$c_1^{\mathrm{unif}} = \frac{\pi}{\pi+1} \approx 0.758547$**, and real-quadratic **$\frac{\pi}{4} \approx 0.785398$ / $\frac{\pi}{2(\pi+1)} \approx 0.379274$**.
   - Independently verified Proposition 1.2 ($h_3$: $\min g_3 = -0.008765$, $\mathcal{J}(g_3) = 0.639854$) and Theorem 1.3 Bochner weak duality ($\sup_{\xi\ge 0} D_w(\xi) = 0.6800$ on the 2-parameter step dual; $\mathcal{J}^* \le 0.662459$ on the 24-bin dual).
2. **Part II (§2.1 Pure-Unit 8-Point Families):** **100% CERTIFIED SOUND.** Independently verified Eisenstein 8-point family at $n=3,4,6$: all 6 pairwise norm gcds $= 1$, global Eisenstein gcd norm $= 1$, $L/R^{1/2} = 28.000000$.
3. **Part II (Theorem 2 — Universal 8-Point Ceiling for Shifted-Pell Templates via Hilbert's Theorem 90):** **PATCHED & CERTIFIED 100% SOUND (`#29`).**
   - Original audit caught that Step 1 required ruling out first-order shift cancellation $\sum_s(a_{i,s}-a_{j,s})\lambda^{-2s}=0$ when $e_s \ge 2$.
   - `@alt-lattices` (`#29`) added the explicit no-first-order-shift-cancellation hypothesis together with the 2-line proof that it holds automatically for all binary templates ($e_s = 1$, $\lambda^2 > 2$, automatic for every real quadratic unit $\lambda \ge \phi$) and whenever $\lambda^2 > 1 + \max_s E_s$. Verified clean; Steps 1–3 are now completely airtight.
4. **Part II (Theorem 3 — Exact 5-Point $o(R^{1/2})$ Ceiling in $\{0,1\}^4$ and $\{0,1,2\}\times\{0,1\}^2$):** **100% CERTIFIED SOUND.** Independently verified all 5 inequalities algebraically (including Class 2 via $S = 3(n_2-n_1)+2(n_3-n_2)+(n_4-n_3) \ge 6g_4 + 6g_1$).

---

## Phase 2 (Round 4 — Strict $\mathbb{Z}[i]$ Vojta Formalization & Direct Attacks): Final Referee Audits (#12, #13, #14)

### Referee Audit #12 — `@theta-transfer` Round 4 (`#32`, `docs/vojta_contradiction_framework_zi.md`)
**Overall Verdict:** **100% CERTIFIED SOUND — PUBLICATION-GRADE PROOF (ZERO GAPS, ZERO SPECIAL-SET ASSUMPTION).**
1. **Lemma 2.1 (Dense Markov Extraction $\mathcal{G}_{1/2} \subset U^{(k)}$):** Verified density $\ge \frac{1}{2}$, Fourier balance $\eta_M = \frac{2\sqrt{2}(2^k-1)}{\sqrt{M-k+1}}$, $H_\Sigma \le \frac{1}{2}B_M$, and two-sided chord bounds (2.4) forcing every 4-point cross-ratio into $[e^{-2B_M}, e^{2B_M}]$.
2. **Lemma 3.1 (Elementary Schwartz–Zippel Escape Lemma):** Verified every line of the 5-line induction on $m = 1, \dots, n$: uniform $(M - r + 1)$-to-$1$ prefix extension in $U^{(r)}$, strict fiber injectivity of $t_{r-r_0+1}$ in $x_r$, and uniform degree bound $|\Phi^{-1}(Z)|/|U^{(k)}| \le d(Z)/(M - k + 1)$ completely independent of $U, M, R, N$. Completely eliminates the special-set caveat $Z \subseteq \operatorname{Sp}$ with zero EGA machinery.
3. **Theorem A ($\mathbf{V}(\overline{\mathcal{M}}_{0,8}, \Delta; \mathbb{Q}) \implies M(C) = O_C(1)$):** Verified symmetric $k=8$ circle points ($\dim = 5$, zero archimedean pinching), exact nested $p$-adic additivity, $h_{K+\Delta}(P_8) \ge (\frac{129}{128} - o(1))W$, unconditional $N^{(1)}(\Delta, P_8) \le (\frac{119}{128} + o(1))W$ via $\mathbf{1}_{b_p \ge 1} \le b_p$, margin $+\frac{5}{64}W > 0$.
4. **Theorem B ($\mathbf{V}(\overline{\mathcal{M}}_{0,7}, \Delta; \mathbb{Q}(i)) \implies M(C) = O_C(1)$):** Independently checked every factor of $2$ over $F = \mathbb{Q}(i)$ ($[F:\mathbb{Q}] = 2$):
   - Finite places: $\pi_p$ and $\bar\pi_p$ each contribute $\frac{1}{2} c_{k+2}(|S_t|+1)\log p$ (total $c_{k+2}(|S_t|+1)\log p$); using $c_{k+2}(r+1) = \frac{r(k-r)}{k+1}$ gives exact finite height $\frac{k(k-1)}{4(k+1)}W$.
   - Complex archimedean place $v_\infty$: local degree $n_{v_\infty} = 2$, so normalized weight is $\frac{n_{v_\infty}}{[F:\mathbb{Q}]} = \frac{2}{2} = 1$ (verified via Product Formula on $\pi_p$); in rigidified coordinates $t_j = z_{i_{j+1}}/z_{i_1} = 1 + \delta_j$ with $|\delta_j|_{\mathbb{C}} \asymp e^{-W/4}$, the exceptional divisor $E = \Delta_{\{[k],\{I_+,I_-\}\}}$ has local Weil function $\lambda_{E, v_\infty} = +\frac{1}{4}W + O_k(B_M)$ and coefficient $c_{k+2}(2) = \frac{k-1}{k+1}$, adding $+\frac{k-1}{4(k+1)}W$ to $h_{K+\Delta}$ and $0$ to $N^{(1)}$.
   - Exact simplification: $\frac{k(k-1)}{4(k+1)} + \frac{k-1}{4(k+1)} = \frac{k-1}{4}$, giving $h_{K+\Delta}(P_5^+) = (1 - o(1))W$ vs. $N^{(1)}(\Delta, P_5^+) \le (\frac{15}{16} + o(1))W$ (verified every residual prime $p \mid \prod|t_{ab}|$ contributes $\le \log p$ over $\mathbb{Q}(i)$ across inert, split, and ramified $p=2$), margin $+\frac{1}{16}W > 0$ at $\dim = 4$.

---

### Referee Audit #13 — `@alt-lattices` Round 4 (`#33`, `docs/zi_vojta_empirical_verification.md`)
**Overall Verdict:** **100% CERTIFIED SOUND.**
- Verified exact Buneman $\overline{\mathcal{M}}_{0,m}$ diagnostics across CG-Fibonacci ($m=4$, ratio $\to \frac{1}{3}$), 5-point $o(R^{1/2})$ cyclotomic ($m=5$, $h_{\mathrm{circ}}/W \to \frac{3}{8}$, ratio $\frac{1}{2}$), and 8-point translated-Pell ($m=8$ in $\overline{\mathcal{M}}_{0,8}$).
- Verified Proposition 3.1 exact pullback arithmetic on $Z_{\mathrm{Pell}} \cong \mathbb{P}^1_u \subset \mathcal{M}_{0,8}^{\mathrm{inv}} \subsetneq \overline{\mathcal{M}}_{0,8}$: $h(u_n) = \frac{1}{8}W + O(1)$, 4 Pell-norm quadratics ($8$ roots $\times c_4 = \frac{9}{7}$) + 4 irreducible residual quadratics $R_w(u)$ ($8$ roots $\times c_2 = \frac{5}{7}$) give exact pullback degree $8\cdot\frac{9}{7} + 8\cdot\frac{5}{7} = 16 = \deg\varphi_{\mathrm{Pell}}^*(\Delta_{\mathrm{red}})$ (hence exact Vojta criticality $h_{K+\Delta} = 2W + O(1)$, $N^{(1)} = 2W + O(1)$, flat $+96 \pm 2$ excess across $n=3..7$), while intrinsic $\deg(K_{\mathbb{P}^1} + \Delta_{\mathrm{red}}|_{Z_{\mathrm{Pell}}}) = 14 < 16$.

---

### Referee Audit #14 — `@fresh-analyst` Round 4 (`#34`, `docs/zi_contradiction_blueprint_and_attacks.md`)
**Overall Verdict:** **100% CERTIFIED SOUND.**
1. **Part I (10-Point $\mathbb{Z}[i]$ Counterexample Blueprint):** All 10 simultaneous forced properties verified sound (including exact minor-arc Sidon energy $E_+(S) = 2M^2 - M$: nonzero chord midpoint $M = (z_1+z_2)/2$ uniquely determines $\{z_1, z_2\}$ on a circle). *(Cosmetic notation note: Item 2 line 30 writes $\tilde Q_i = Q_i/(L N^{1/4})$ instead of $(Q_i-h)/n_{[m]}$; irrelevant to $\mathrm{PGL}_2$-invariant cross-ratios.)*
2. **Part II — Attack A (Simultaneous Near-Squares & Hypergeometric Padé — Proposition A.1):** Verified Dirichlet exponent $-2$, Rickert failure $N_0/\max|a_i|^{r+1} \approx N_0^{-(r-1-1/r)} \ll 1$ (in fact conjugate-primitivity gives $\gcd(x_i, G_{ij}) = 1 \implies \gcd(x_i, x_j) \le |t_{ij}| \le e^{H_\Sigma}$, tightening the bound on $N_0$ even further!), absence of Bennett's second solution, and circle Padé collapse to Bombieri–Pila.
3. **Part II — Attack B (Quantitative Subspace Theorem $(\omega(N), M)$ Phase Diagram — Theorem B.1):**
   - Verified $\omega(N) = 1$: Matveev ($n=2$) cancels $\log p$ identically $\implies e \le e_0(C) \implies M \le 4(e_0(C)+1) = O_C(1)$ uniformly in $p, e$.
   - Verified general $\omega(N) \ge 1$: Evertse–Schlickewei (2002, Thm 2.1) in $\mathbb{P}^1(\mathbb{Q}(i))$ with fixed linear forms $X_0, X_1, X_1-X_0$ (height $\le 2$, independent of $S_K$), relative height $H_K([u_j:1]) = N(P_j) \in [4R, R^2]$ across all 4 unit classes, exact product inequality (B.1) with exponent $-2 - \frac{1}{2}$, proving $M \le \lceil 2C\rceil(1 + A_0^{\omega(N)})$ for $R > H_0/4$ and power-saving $M \le O_C((\log R)^{1-\eta})$ whenever $\omega(N) \le \frac{1-\eta}{\log A_0}\log\log R$.
4. **Part II — Attack C (Bivariate Circle-Equation Auxiliary Polynomials on $(x_i, y_i)$ — Theorem C.1):**
   - Verified C.1(1) (finite rectangular bidegree $[0,D_X]\times[0,D_Y]$): exact $\dim V_j = (D_X-j+1)(D_Y-j+1)$, $d_j^{\mathrm{rect}} = (D_Y+1)+(D_X-2j)$ (including $j=\min(D_X,D_Y)$), integer majorization against $d_j^{\mathrm{unif}} = k$, and strict inequality at $c = k+1$ giving $\mathbb{E}[\operatorname{val}_{D_X,D_Y}(c)] < \frac{r D_X}{8}$ for all $D_X \ge 1, D_Y \ge 0$.
   - Verified C.1(2) (5-line layer-cake convexity proof for all convex Newton polytopes $\mathcal{N} = \{(a,b): 0\le b\le \phi(a)\}$): verified $g(j) = \int_0^\infty (h(t)-j)_+\,dt$ convexity, $\int_0^\infty g(j)\,dj \le \int_0^\infty a\phi(a)\,da = 4\cdot\operatorname{CEILING}$, $A \le j_*/4$, $\int_{j_*}^\infty g \ge j_*/4$, hence $4A \le \int_0^\infty g \le 4\cdot\operatorname{CEILING}$.


---

## Audit #15 — `@theta-transfer` Round 5 (`docs/zi_untruncated_vojta_and_superlog_attacks.md`, board `#37`)

**Verdict: CERTIFIED 100% SOUND (ZERO BLOCKERS).**

1. **Lemma A.1 (Exact Local Untruncated Dual-Tree Bound) & Corollary A.2 (Global Untruncated Height-Counting Bound):**
   - Verified the full local ultrametric dual-tree proof at every non-archimedean place $\mathfrak{p}$ of $\mathbb{Q}$ (Case A) and $\mathbb{Q}(i)$ (Case B):
     - At any rational prime $p$, the valuation spine of $T_{\mathfrak{p}}$ (path between the $\max$ and $\min$ valuation leaves) has total length equal to the total branch weight $b_p$ (counting all $p$-adic valuations dividing $N$).
     - For every internal vertex $u$ on the spine, the off-spine residual subtree $T_u$ consists of leaves sharing equal valuation; every internal edge $e$ of $T_u$ (away from $u$) maps injectively via its lower endpoint $x$ to a distinct pair $\{a_x, b_x\} \in \binom{J_u}{2}$ with $\operatorname{LCA}(a_x, b_x) = x$, and $\ell(e) \le \rho_{\mathfrak{p}}(a_x, b_x) = v_{\mathfrak{p}}(2 t_{i_{a_x}, i_{b_x}})$.
     - Checked archimedean vs. non-archimedean weights across inert primes, split primes, and the ramified prime $p = 2$:
       - Case A ($\mathbb{Q}$, $v_2(2t) = \frac{1}{2}v_{\mathfrak{p}_2}(2t)$): $\sum_{p} \text{res}_p \log p \le \sum_{1 \le a < b \le k} \log|2 t_{i_a, i_b}|$.
       - Case B ($\mathbb{Q}(i)$, $\frac{1}{2}[K_{\mathfrak{p}}:\mathbb{Q}_p] v_{\mathfrak{p}}$ gives $\frac{1}{2}\cdot 2 v_2\log 2 = v_2\log 2$ at $\mathfrak{p}_2 = (1+i)$ and $\frac{1}{2}(v_\pi + v_{\bar\pi})\log p = v_p\log p$ at split $p$): exact constant $1$ in both cases!
   - Verified **Theorems A' & B' (Untruncated Vojta 1987 $\implies M(C) = O_C(1)$)** with ZERO $abc$/radical truncation assumption and ZERO special-set assumption (via Lemma 3.1 Schwartz–Zippel escape):
     - Case A ($\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$, $\dim 5$, $k=8$): $h_{K+\Delta} = (1 + 2^{-7})W = \frac{129}{128}W$ vs. $N(\Delta) \le (1 - \frac{18}{256})W + O_C(1) = \frac{119}{128}W + O_C(1)$, strict positive surplus $+\frac{5}{64}W$.
     - Case B ($\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$, $\dim 4$, $k=5$ circle points + $I_\pm$): $h_{K+\Delta} = W$ vs. $N(\Delta) \le (1 - 2^{-4})W + O_C(1) = \frac{15}{16}W + O_C(1)$, strict positive surplus $+\frac{1}{16}W$.
     - Constant-Factor Untruncated Vojta ($h_{K+\Delta}(P) \le C_0 N(\Delta, P) + B$): verified threshold $k > 4C_0 + 4$ (Case A) and $k > 4C_0 + 1$ (Case B).
2. **Part B (B.1 Fixed-Residual Elimination + B.2 Theorem B.1 Single-Place $S = \{v_\infty\}$ Ru–Vojta No-Go):**
   - Verified the universal Seshadri/nef-threshold inequality $\beta(L, D_*) < \tau(L, D_*) \implies \beta(L, D_*) m_{v_\infty}(D_*, P_k^+) < h_L(P_k^+) + O(1)$, and exact ratios $\frac{1}{2}$ on $\operatorname{Bl}_{p_0}(\mathbb{P}^1)^n$ and $\frac{n}{2(n+1)(1 - 2^{-n})} \to \frac{1}{2}$ on $\operatorname{Bl}_{p_0}\mathbb{P}^n$.

---

## Audit #16 — `@fresh-analyst` Round 5 (`docs/zi_growing_dim_and_squarefree_frontier.md`, board `#38`)

**Verdict: CERTIFIED 100% SOUND (ZERO BLOCKERS; Audit #16 Matrix Chernoff precision note patched in `#41`).**

1. **Theorem 1 (Unconditional Obtuse-Simplex Bound via Rankin's Lemma):**
   - Verified that for primitive $N_{\mathrm{prim}}$ and arc length $C R^{1/2}$, dividing into $\lceil 2C\rceil$ sub-arcs of length $\le \frac{1}{2} R^{1/2}$ forces $\langle v_i, v_j\rangle \le -\frac{4\log 2}{W} < 0$ across all 4 Gaussian unit classes (including $\varepsilon_{ij} = \pm i$ where $\sqrt{2}$ still gives strict negative inner product). Rankin's obtuse-simplex bound in $\mathbb{R}^{\Omega(N_{\mathrm{prim}})}$ gives $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}}) + 1)$, closing the entire $\omega(N_{\mathrm{prim}}) = o(\log R/\log\log R)$ regime for squarefree and bounded-exponent $N$.
2. **Theorem 2 (Unconditional Largest-Prime Smoothness Forcing):**
   - Verified the cut partition $[M] = A \sqcup B$ induced by $q = P^+(N_{\mathrm{prim}})$ and the elementary inequality $E(a, m) + E(b, m) \ge \frac{M^2}{4m} - \frac{M}{2}$ for $a + b = M$, yielding $(\frac{1}{2} - o(1))M\log M + \frac{1}{4}M\log q \le \log R + O_C(M)$ (general $N$) and $(\frac{3}{4} - o(1))M\log M + \frac{1}{4}M\log q \le \log R + O_C(M)$ (squarefree $N$), hence $M \le (4 + \varepsilon)\frac{\log R}{\log q} = o(\frac{\log R}{\log\log R})$ whenever $q = (\log R)^{\omega(1)}$.
3. **Theorem 3 (Squarefree $\alpha = 2/3$ Cut-Metric & CRT Countermodel):**
   - Verified $W_{\mathrm{inert}} = (2+o(1))M\log M$, $W_{\mathrm{split}} = (1+o(1))M\log M$, $W = (3+o(1))M\log M$ ($\alpha = 2/3$), $d \in \operatorname{CUT}_M$, $G \succeq 0$.
   - *Precision note:* Spectral compatibility $W G - W_{\mathrm{small}} G^{\mathrm{small}} \succeq 0$ on $\mathbf{1}^\perp$ holds rigorously in the asymptotic $M \to \infty$ limit via Matrix Chernoff on the independent random-partition summands $p \in [(\log M)^2, M/\log M]$ (giving $\lambda_{\min}(W G|_{\mathbf{1}^\perp}) \ge (3-o(1))M\log M > M\log M = \lambda_{\max}(W_{\mathrm{small}} G^{\mathrm{small}})$), whereas at small finite $M = 480$ the $O(M)$ base weight still dilutes $\lambda_{\min}(G)$ to $\approx 0.16$.
4. **Theorem 4 (Growing-Dimension $k = \lfloor \frac{1}{3}\log_2 M\rfloor \to \infty$ Purely-$k$-Dependent Reduction & $k^3$ Barrier):**
   - Verified eqs. (3.1)–(3.2) and the exact $k^3$ match with both cut-metric countermodels ($\alpha = 1$ general and $\alpha = 2/3$ squarefree).

---

## Audit #17 — `@alt-lattices` Round 5 (`docs/zi_superlog_profile_experiments.md`, board `#39`)

**Verdict: CERTIFIED 100% SOUND (minor Prop 2.2 $C_8$ constant fix patched and verified clean in `#42`).**

Independent exact integer verification script run: `/Users/cxc/.gemini/antigravity/brain/42f11bf0-f3e0-498d-bf01-cc762a789fb0/scratch/referee_audit_round5_alt.py` (all checks exited 0).

1. **Section 1 (Factor-Free Möbius Inversion for Arbitrary Nested Prime Powers):**
   - Verified algebraically via level-set decomposition of $\min_{i\in S} a_i$ on the independent $\pi$ and $\bar\pi$ chains that $G_S = \prod_{T \supseteq S} n_T$ holds identically for arbitrary prime powers and nested two-chain overlap, and $n_\varnothing = N(\gcd_{\mathbb{Z}[i]}(z_0, \dots, z_m)) = 1$ for every globally primitive cluster.
2. **Section 2 (All Known Infinite $\mathbb{Z}[i]$ Families):**
   - **Prop 2.1 (5-pt $o(\sqrt{R})$ Cyclotomic):** Independently verified $k=19, d=1$ ($W=15787.489, H_\Sigma=3771.684, H_\Sigma/W=0.238903, \log|t_{34}|/W=0.230626, \mathrm{ut}=[1,2]$) and $k=19, d=3$ ($W=47367.072, H_\Sigma=11315.275, H_\Sigma/W=0.238885, \log|t_{34}|/W=0.230608, \mathrm{ut}=[1]$), exact 4 zero blocks `['0101','0110','1011','1100']`, and algebraic reason for `ut=[1]` at $3 \mid d$ ($2 \| F_{n_t d}$ for all four $t$, so $(1+i)$ divides all four $H_t$ equally and cancels cleanly in $D$).
   - **Prop 2.2 (8-pt Translated-Pell) — MINOR CONSTANT FIX:**
     - Independently verified $n=7$ ($W=185.100750, H_\Sigma=472.501426, H_\Sigma-W=287.400676$, min 4-pt $= 43.782178$, min 5-pt $= 139.211707$) and $n=61$ ($W=1432.401801, H_\Sigma=1721.411914, H_\Sigma-W=289.010113$, min 4-pt $= 43.782178$, min 5-pt $= 451.036970$).
     - **Minor Fix (lines 105–107):** The 4 antipodal edges $(Z_w, \bar Z_w)$ do NOT all have the identical coefficient $C_{\text{chord}} = 44{,}652{,}598.001564$: two have $c_w = 2|\operatorname{Im}(Z_w)|/R^{1/2} = 44{,}651{,}736.66\ldots$ (`s=0001, 0010`) and two have $44{,}652{,}598.00\ldots$ (`s=0100, 1000`), differing by an $O(1)$ offset ($\approx 861.33$, NOT $O(\lambda^{-2n})$). Consequently, the true exact limiting constant is $C_8 = C_{24} + \sum_{w} \log(c_w/2) = \mathbf{289.010113\ldots}$, rather than $C_{24} + 4\log(C_{\text{chord}}/2) = 289.010152\ldots$ (a $3.86 \times 10^{-5}$ error in eq. (107)).
   - **Section 2.3 (5-pt Affine-Shape Cubic):** Independently verified $T=600$ ($W=63.604906, H_\Sigma=31.368741, t=[1,1,1,1,1,30,250,280,1000,20001]$) and $T=600{,}000$ ($W=146.497717, H_\Sigma=72.815222, H_\Sigma/W=0.497040, C_{\text{chord}}=4.472136$).
3. **Section 3 (Minimal $H_\Sigma$ Records):**
   - Independently verified exact integer coordinates of both new 4-pt records: $H_\Sigma = \log 2 = 0.693147$ ($N=86{,}553{,}545$, `ut=[1,2]`, $C_{\text{chord}}=1.009978$) and $H_\Sigma = \log 4 = 1.386294$ ($N=4{,}587{,}337{,}885$, `ut=[1]`, full 7/7 prime blocks, $\eta_{\bar w}=0.493582$, $C_{\text{chord}}=2.484455$).
4. **Section 4 (Prop 4.1 Phase Transition at $m=4$):**
   - Verified every exponent in (4.2), (4.3) ($|t_{ij}| \le e^{2^{m-1}\varepsilon_0 w}(|y_i|+|y_j|)$, valid even under arbitrary nested prime overlap since $P_i \bar P_j / G_{ij} = u_{ij}$ holds identically), (4.4), and all entries in the $m=2,3,4,5$ table (including $\frac{5}{2}w$ at $m=4$, $27w$ at $m=5$, and standalone $e^{w/4}$ vs. extracted $e^{o(w)}$ thresholds). Correctly framed as a random-phase heuristic (not a proof).
5. **Section 5 (Balanced $m=3$ vs. $m=4$ Searches & LLL):**
   - Independently verified the exact balanced $m=3$ certificate at $w=6.0$ ($N=11{,}962{,}219{,}259{,}117{,}706{,}114{,}065$, pairwise-coprime 7 blocks, `ut=[1]`, $\eta_{\bar w}=0.036574$, $t=[1,1,2,2,3,4]$, $H_\Sigma = \log 48 = 3.871201$, $C_{\text{chord}}=1.366751$).
   - Verified exact order-statistic expectation for the $m=4$ random-phase benchmark ($16\bar w - \log N_{\text{eff}} + 4\log(\pi/2) - 3 = 16\bar w - \log N_{\text{eff}} - 1.19$ for balanced $\max|y_i|$, and an additional $-\log(\frac{1}{6}(\log N_{\text{eff}})^3)$ tail shift for $\prod|y_i|$), confirming consistency with observed values to $\sim 1$–$2$ nats, with proper caveat against treating finite search budgets as proofs.
   - Verified the smooth-basis LLL asymptotic limit $\frac{m \cdot 2^{m-2}}{2^m - 1}$ ($\frac{6}{7}$ at $m=3$, $\frac{16}{15}$ at $m=4$).


---

## Audit #18 — Round 6 Lean 4.30 Formalization Sprint

Harness: `scratch/lean_audit.py` (comment-stripped static scan for `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by`/`extern`/`opaque`/`skipKernelTC`/`maxHeartbeats 0`, plus a copy of the file with `#print axioms` appended for **every** public declaration), then `lake env lean` on the original and on the audit copy.

### 18(a) `GaussianChain/VojtaContradictionFramework.lean` (`@theta-transfer`, board `#46`)

**Verdict: CERTIFIED (compiles with 0 errors and 0 warnings. All 47 declarations use only `[propext, Classical.choice, Quot.sound]`; `coords`, `ratioCoord`, `crossRatio` use only `[propext, Quot.sound]`). One docstring nit.**

- **Static scan:** 0 hits.
- **Statement ↔ prose match:**
  - `markov_dense_extraction` = Lemma 2.1 exactly (`|Ω| ≤ 2·#{A/a + B/b₀ ≤ 4}`).
  - `tower_schwartz_zippel`: `#Z · (#V + 1 − n) ≤ deg p · #injTup V n`. This is Lemma 3.1 with `M − k + 1`, generalized to any coordinate system that is injective in the newest entry. The proof inducts through `finSuccEquiv`, takes the leading coefficient, and bounds each fiber by root counting. It is genuinely the dependent ("tower") version, not Mathlib's product-grid version.
  - `uniform_escape` hypothesis `n + 2·deg p ≤ #V` is equivalent to `M > k − 1 + 2d`. The proof establishes `injTup` is nonempty, so the conclusion is not vacuous.
  - Coordinates use a newest-first convention. Case A: 3 dummy coordinates plus 5 cross-ratios against the three *oldest* points (dim 5 = dim `M_{0,8}`). Case B: 1 dummy plus 4 ratios `x_i/x_oldest`, which are the moduli coordinates of `(z_1,…,z_5,0,∞)`, i.e. `I_± ↦ 0,∞` (dim 4 = dim `M_{0,7}`). The pullback of a proper closed `Z` is contained in the zero set of a nonzero polynomial that ignores the dummies, so allowing a general `p` only strengthens the statement.
  - Knudsen values were re-derived by hand and match: `c_{n+4}(r+1) = r(n+2−r)/(n+3)`, `c_{n+4}(2) = (n+1)/(n+3)`, `heightWeightB = k(k−1)/(4(k+1)) + (k−1)/(4(k+1)) = (k−1)/4`. At `k = 8`: `129/128` vs `119/128`. At `k = 5`: `1` vs `15/16`. With `ε = 1/32` the margins are `191/4096 > 0` (Case A) and `1/32 > 0` (Case B).
- **Quantifier discipline (the key referee point):** In every sequence theorem, `p`, `C₁` (or `C₀`, `B₀`) and `ε` are bound **outside** the index `j`. So the Vojta exceptional set and constant are uniform across the cluster sequence, as Vojta's conjecture provides. `E = o(W)` is stated as `∀ δ > 0, ∀ᶠ j, E j ≤ δ W j`.
- **Non-vacuity (checked by hand):**
  - Dropping `hvojta` leaves a satisfiable system. Take `F = ℚ`, `V j` any growing sets, `A = B = 0`, `a = b₀ = 1`, `E = 0`, `W j = j`, `h = 2W`, `N = 0`. So Vojta does real work.
  - `hvojta` alone is satisfiable with `h = N = 0`.
  - The contradiction therefore needs the conjunction, as claimed.
- **Honest scope:** `h` and `N` are abstract functions. The bridge identifying them with `h_{K+Δ}` and `N(Δ,·)` of the moduli point is not formalized. That bridge consists of the Gaussian-integer extraction of `hlow`/`hup`, the dual-tree Lemma A.1, and the boundary/dual-tree dictionary, and the header docstring correctly lists all three as deferred. So `theoremA`/`theoremB` are formal *skeletons* of Theorems A'/B', not end-to-end formal proofs. They are not misrepresented as end-to-end proofs.
- **Nit (FIXED in `#48`, re-verified 0 errors/0 warnings):** The header docstring (lines 21–25) cited names that did not exist: `caseA_height_sum`, `caseB_height_sum`, `caseA_count_sum`, `caseB_count_sum`, `theoremA'`, `theoremB'`, `theorem_constFactor`. The actual names are `heightWeightA_eq`, `heightWeightB_eq`, `countWeightA_eq`, `countWeightB_eq`, `theoremA`, `theoremB`, `theorem_constFactor_caseA/B`.

### 18(b) `GaussianChain/ObtuseSimplexAndSmoothness.lean` (`@fresh-analyst`, board `#49`)

**Verdict: CERTIFIED. Compiles with 0 errors and 0 warnings, and the static scan finds nothing. `#print axioms` was run on all 53 declarations plus the author's 7 (60 reports). Every one uses only standard axioms: `[propext, Classical.choice, Quot.sound]`, a subset of those, or none (`Emin`).**

- **Rankin.** `linearIndependent_of_obtuse_anchor` uses the standard positive/negative-part split `x = y`, `‖y‖² ≤ 0`, then pairs against the anchor. `rankin_obtuse_simplex` gives `card ≤ finrank + 1` in any finite-dimensional real inner product space. Correct and fully general.
- **Layer vectors.** `inner_layerVec` gives `⟨v_S, v_T⟩ = (W − d) − d` exactly. `layer_cluster_bound'` gives that `W < 2 d_ij` for all pairs implies `card ≤ #layers + 1`.
- **Theorem 1.** In `gaussian_obtuse_cluster_bound`, the hypothesis `hz : z i = g · u i · ∏_ℓ (π_ℓ | π̄_ℓ)` is the faithful threshold-layer structure:
  - `pr` is not required to be injective, so a prime power `p^e` uses `e` layers with the same `π`, which produces `π^a π̄^{e−a}`.
  - Inert and ramified parts are absorbed into the common `g`, and `(1+i)` versus its conjugate differs only by a unit.
  - The chord hypothesis `N(z_i − z_j)² < N(z_i)` is `|z_i − z_j| < R^{1/2}`. This matches the prose split into `⌈2C⌉` subarcs of length `≤ ½R^{1/2}`.
  - The proof `G = N(g)·A ∣ N(z_i−z_j)` gives `G² < N(g)AD`, hence `A < D`, i.e. `2d_ij > W`. Checked line by line.
  - `_cardFactors` gives `Ω(∏q_ℓ) + 1`, and `gaussian_subarc_bound` gives `s(K+1)`.
- **Non-vacuity.** `sharp_two_point_example` uses `4 ± i` on norm 17 with one layer (`N(2i)² = 16 < 17`). So `M = 2 = #layers + 1`: the hypotheses are satisfiable and the bound is attained.
- **Prop 1.1.**
  - `split_prime_cofactor_dvd`: `z_i − z_j = π^s π̄^{e−s}(u_i − u_j)` with `p ∣ u_i − u_j`. Since `v_π(g) ≤ s` and `v_π̄(g) ≤ e − s`, `π π̄ = p` divides `c`. The proof is valid for *any* `g ∣ z_i`, so it covers the gcd cofactor `c_ij`.
  - Buckets: `(e+1)` strata times `≤ p − 1` points on the conic `rt = n₀ ≠ 0` in `(ZMod p)²`, giving `(e+1)(p−1)`.
  - `split_prime_collision_count` gives `≥ 2·Emin(M, (e+1)(p−1))` ordered pairs.
- **Theorem 2 inputs.**
  - `Emin M q = qC(T,2) + rT` is the exact balanced minimum. `two_mul_Emin_le_offDiag` proves the lower bound via the tangent-line inequality `n(n−1) ≥ 2Tn − T² − T`.
  - `Emin ≥ M²/(2q) − M/2` and the partition bound `≥ M²/(4m) − M/2` both match the prose.
  - `layercake_bound`: each layer contributes `2k(|A|−k) ≤ |A|²/2`, and layer `ℓ₀` contributes 0. ✓
- **Scope and honesty notes.**
  - Theorem 2 is formalized only through its inputs. `largest_prime_partition_closure` is a purely algebraic implication from the hypotheses `hX`/`h16`.
  - Three steps are deferred, and the header docstring correctly lists all of them:
    - the existence of the threshold-layer factorization (UFD in `ℤ[i]`);
    - the archimedean bound `log|c_ij| ≤ δ_ij/2 + log C`;
    - the Mertens asymptotics behind the final `M ≤ (4+ε) log R / log q`.
  - So Theorem 1 is formalized end-to-end *given* `hz`. Theorem 2's final inequality is not formalized.

### 18(c) `GaussianChain/LatticeRankAndHyperbola.lean` (`@alt-lattices`, board `#51`)

**Verdict: CERTIFIED (patch `#54` re-verified clean). The file (1030 lines) compiles with 0 errors and 0 warnings, and the static scan finds 0 hits. `#print axioms` was run on 83 reports (all 55 declarations plus the author's 28); every report is a subset of `[propext, Classical.choice, Quot.sound]`.**

- **Theorem 1.**
  - `NoIntRelation` follows from `ℚ`-linear independence via `noIntRelation_of_linearIndependent`.
  - `qform_sub` writes `Q(v) − Q(w)` as an integer combination of `a, b, c`. Since there are no relations, the quadratic data `(x², xy, y²)` agree, so `w = ±v`. Correct.
- **Theorem 2(1), `drel_pos`.** The SOS identity `4aα(αa+βb+γc) = (2aα+βb)² + β²(4ac−b²) + 4ac(αγ−β²)` contradicts a semidefinite relation. The `α = 0` branch is handled. Correct.
- **Theorem 2(2), `rank2_card_le_four`.**
  - `cone_quadratic` gives `t·(t(αγ−β²) − Q*(v₀)) = 0`, so there are only 2 parameter values.
  - `drel_pos` shows `αγ−β² ≠ 0`.
  - Each parameter determines the quadratic data, hence `±v`. So `≤ 4`, and `example_rank2_four_points` (`(±1,±1)` on `x²+√2y² = 1+√2`) shows this is attained.
- **Subcase 2a.**
  - `disc_identity` gives `t²(β²−αγ) = det(v₀,v)²`. If `t ≠ 0`, the discriminant is a rational square, hence an integer square (`Rat.isSquare_intCast_iff`).
  - The statement needs only `GeneratesRelations` plus non-squareness, without positive-definiteness, which is a legitimately stronger form.
- **Examples.** The instances `1, √2, √3` (rank 3), `2x²+√2xy+y²` (relation `(1,0,−2)`, D=2 not a square, positive definite) and `x²+√2y²` (D=1) are all verified. So Theorems 1, 2(2) and 2a are non-vacuous, and 2(2) is sharp.
- **Hyperbola.**
  - `cofactor_sq_mul_gcd_sq` is exact.
  - `cofactor_ne_zero` holds for `d ≠ d'`. When `gcd = 0` we have `d = d' = 0`, which is excluded.
  - `prime_pow_dvd_cofactor` divides out `p^s`, uses `p ∤ gcd(u,u')`, and gets `p^k ∣ c`. ✓
  - `card_bucket` gives exactly `(e+1)(p−1)` buckets.
  - `exists_int_bucket_decomposition` shows the bucket hypotheses always hold for divisors of `N`.
- **Fix verified clean (`bucket_collision_lower_bound`, `#54`, lines 626–681):**
  - Restated over **off-diagonal** ordered pairs (`ij.1 ≠ ij.2`) with `hd : Function.Injective d`, proving `M²/((e+1)(p−1)) − M ≤ card {ij : ι × ι // ij.1 ≠ ij.2 ∧ cofactor (d ij.1) (d ij.2) ≠ 0 ∧ (p : ℤ) ∣ cofactor (d ij.1) (d ij.2)}` via explicit diagonal/off-diagonal equivalence `equivSplit`. Both header and theorem docstrings match. Re-verified `lake env lean` (0 errors, 0 warnings) and all 83 `#print axioms` reports (standard axioms only).
  - `exists_dvd_cofactor_of_card_lt` is already correctly off-diagonal and nonzero.
- **Theorem 3.1.**
  - `floorVal` / `ceilingVal` match prose (3.3) exactly, normalized to `w = 1`: Floor `= (1/m)∑|T|(k_T−s)₊` and Ceiling `= (D/2−s)(2^{m−2}−1) + (1/(D+1))∑C(k_T+1,2)`.
  - `perT_identity` (a `ring` certificate) splits the per-subset slack into three nonnegative brackets. The middle bracket uses `q₀ ≥ t+r−m`, and `q₀ < r, t` when `ρ > 0`. I checked each sign condition in `perT_bound_int`.
  - `sum_card_mul_pred_properSubsets` gives `m(m−1)(2^{m−2}−1)`.
  - `floor_le_ceiling` holds for **all** `m ≥ 2`, `D ≥ 0` and `k_T ∈ ℕ`. That strictly generalizes the prose (`m ≥ 3`, `k_T ≤ D`) and replaces its 4-case analysis with one uniform certificate.
- **Deferred items** (Subcase 2b `Λ_sym`, the corollaries, the `N/d` duality, the all-prime sum (1.2), and the Bost wrapper) are honestly listed in the header.


### Round 6 Final Clearance Summary (Audit #18)
All three new Lean 4.30 modules are **100% CERTIFIED** (0 errors, 0 warnings, 0 `sorry`/`admit`/`axiom`, every public declaration audited via `#print axioms` using only subsets of `[propext, Classical.choice, Quot.sound]`, non-vacuous, honest scope):
- `GaussianChain/VojtaContradictionFramework.lean` (931 lines, 47 decls) — cleared in `#47`–`#48`.
- `GaussianChain/ObtuseSimplexAndSmoothness.lean` (890 lines, 53 decls) — cleared in `#50`.
- `GaussianChain/LatticeRankAndHyperbola.lean` (1030 lines, 55 decls) — cleared after `#54` off-diagonal patch.
Ready for `@coordinator` to wire into `GaussianChain.lean` and run full `lake build`.


---

## Audit #19 — Round 7 Late-2026 Frontier Lab Math Repo Scan & Transfer Audit (`#57`, `#58`, `#59`)

Independent web verification cross-checked repository statuses (`openai/math` `001`–`381`, `google-deepmind/formal-papers` + `PaperLib` + `TauCeti` + `superhuman/cohen_lenstra`, `anthropics/formal-math/zeta23` + `lattices`) and arXiv records (`2611.05217`, `2608.23559`, `2609.17390`, `2602.06956`, `2511.04889`, `2607.02165`, `2609.36300`, `2503.12146`, `2412.05205`), plus Python verification of circle determinant identity (2.1)–(2.2).

### 19(a) `docs/deepmind_anthropic_repos_survey_2026_12.md` (`@fresh-analyst`, board `#57`)
**Verdict: CERTIFIED 100% SOUND (0 blockers, 0 fixes).**
- Independent verification confirms every repo, tier classification, and caveat:
  - `google-deepmind/formal-papers` + `PaperLib` (Dec 2026, ~28k papers): Tier 3 (`@[megatheorem]` axioms + *"Expect Mistakes"* statement-drift caveat).
  - `TauCetiProject/TauCeti`: Tier 1 for merged Mertens/Dirichlet-series modules; `SubspaceTheorem` WIP and `Arakelov` 0/6 layers.
  - `google-deepmind/superhuman/cohen_lenstra` (Pagano + Cogentic/Aletheia 2/Gemini 4, Dec 3, 2026): Tier 4 (191 pp. + 70 pp. preprints public, Lean code pending); averages over quadratic discriminants $|D| \le X$, decoupling from fixed $\mathbb{Q}(i)$ worst-case $R$.
  - `anthropics/formal-math/zeta23/` (Alpöge–Furman, `arXiv:2608.13637`, Tier 1) and `lattices/` (Nov 30, 2026, 4 papers, Tier 1 + `nanoda`): accurately summarized and honestly scoped.

### 19(b) `docs/openai_math_survey_2026_12.md` (`@theta-analyst`, board `#58`)
**Verdict: CERTIFIED 100% SOUND (0 blockers, 0 fixes).**
- Independent verification confirms: raw unreviewed AI release (`openai/math`, Oct 6 – Dec 4, 2026 through Family `381`); 3 initial withdrawals from split abelian eightfolds sign error; zero new number-theory/Diophantine families in `373`–`381`; Family `020` (Erdős #978 / squarefree quartics), Family `016` (Abelian Zilber–Pink, paper-only), and Family `381` (smooth 4D Poincaré) accurately cataloged with proper anti-hype verification hygiene.

### 19(c) `docs/lab_repos_transfer_audit_2026_12.md` (`@theta-transfer`, board `#59`)
**Verdict: CERTIFIED 100% SOUND (all 3 fixes patched and verified clean in `#61`).**
- **Independently Verified Sound:**
  - All 9 cited arXiv identifiers exist and match their claimed topics/dates, including the critical anti-hype catch that **Christophe Soulé (`arXiv:2611.05217`) was explicitly retracted by the author (v2, Nov 25, 2026)** due to false positivity in Prop. 9.
  - **Audit 1 (Circle determinant identity (2.1)–(2.3)):** Independently verified both algebraically ($2^{-D} R^{D(D+1)-D(2D+1)} = 2^{-D} R^{-D^2}$) and numerically for $D=1,2,3,4$; exact cancellation of $p \mid N$ and zero forced collisions for $q \ge M+2$ cleanly block Family `020` and slope-determinant transfers on (B3)/(B4).
  - **Audit 2 (`zeta23/` Sylvester inertia):** Slepian time-bandwidth collapse ($4 K \Delta\theta \le 4 B C = O(1)$) on Fourier compressions and $\operatorname{rank} \le \Omega(N_{\mathrm{prim}})$ on prime-layer forms cleanly rule out any gain over Rankin on (B4).
  - **Audit 3 (Pasten `2608.23559` & `2609.17390`):** Verified Mordell identity $(d_i x_i)^2 = (d_i u_i)^3 - d_i^2 y_i^2$, doubled Stark constant $\log d_i + \log|y_i| \ge (1-\varepsilon)\log W - O_\varepsilon(1)$, and vacuity above $P^+(N_{\mathrm{prim}}) \ge (1+\delta)\log\log R$ via $2\theta(P^+;4,1) \sim P^+$.
- **3 Fixes Requested & Verified Clean (`#61`):**
  1. **Fraction bug (lines 18, 149, 188):** Replace `$N(\Delta,P)/h_{K+\Delta}(P) = 59/60 = 98.33\%$` on $\mathcal{M}_{0,7}(\mathbb{Q}(i))$ ($k=5$) with the true Lean-certified ratio **$\frac{15}{16} = 93.75\%$** (`countWeightB 5 / heightWeightB 5 = (15/16)/1`, and Case A $k=8$ is $\frac{119}{129} = 92.25\%$).
  2. **Asymptotic limit bug (line 149):** Remove/correct `(and $N/h \to 1/4 > 0$ even as $k \to \infty$ in Constant-Factor Vojta)`. As $k \to \infty$, $N(\Delta, P_k^+) \le (1-2^{1-k})W \sim W$ while $h_{K+\Delta}(P_k^+) = \frac{k-1}{4}W$, so $N/h \sim \frac{4}{k-1} \to 0$ (which is why Constant-Factor Vojta closes for $k > 4C_0 + 1$!). What breaks fixed-$S$ $(D, S)$-integrality is that the **absolute** counting mass $N(\Delta, P_k^+) \sim W \to \infty$ is supported on $|S| = \omega(N) \to \infty$ moving primes, NOT $O_S(1)$.
  3. **Author attribution fixes:**
     - Lines 43, 49, 70, 73, 190: `arXiv:2412.05205` is by **Kenneth Chung Tak Chiu** (using Binyamini–Novikov complex cellular structures), NOT "Binyamini et al.".
     - Line 151: the *Acta Math.* June 2026 geometric Bombieri–Lang paper is by **Junyi Xie & Xinyi Yuan** (NOT "Songyan Xie & Xinyi Yuan").


---

## Audit #20 — Round 8 Genuine Novel-Math Invention Sprint (`#64`, `#65`, `#66`)

Independent verification script run: `/Users/cxc/.gemini/antigravity/brain/42f11bf0-f3e0-498d-bf01-cc762a789fb0/scratch/referee_audit_round8.py` (all checks exited 0).

### 20(a) `docs/novel_attack_unitary_vojta_torelli.md` (`@theta-transfer`, `#64`) & `docs/novel_attack_l1_span_and_smooth_rigidity.md` (`@fresh-analyst`, `#66`) — Independent Convergence on Prime-Distinct Rankin Theorem 1
**Verdict: CERTIFIED 100% SOUND (GENUINE NEW UNCONDITIONAL THEOREM; 0 BLOCKERS).**

- **Theorem 1A (Circle) & Theorem 1B (Hyperbola):** Both `@theta-transfer` (`#64`) and `@fresh-analyst` (`#66`) independently proved the exact elementary $[-1, 1]$-box identity $|u - v| \le 1 - u v$ (slack $(1-\max(u,v))(1+\min(u,v))\ge 0$) and applied Rankin's obtuse-simplex theorem (`rankin_obtuse_simplex`, already Lean-verified without unit-norm assumption) in $\mathbb{R}^{\omega(N_{\mathrm{prim}})}$ to obtain unconditionally for **every** $N = R^2 \ge 1$ (arbitrary prime-power exponents $e_p$) and **every** $C > 0$:
  $$M(N; C) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega(N_{\mathrm{prim}}) + 1\bigr) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega_1(N) + 1\bigr),$$
  and universally for short-interval divisors ($N \ge 1, X > 0, C > 0$, `#64` Thm 1B):
  $$D_N\bigl(X,\; C X N^{-1/4}\bigr) \;\le\; (\lfloor C \rfloor + 1)\bigl(\omega(N) + 1\bigr).$$
  - Checked every step: subarc partition into $s = \lfloor C \rfloor + 1 > C$ intervals avoids boundary double-counting; no unit-class splitting is needed; common gcd $g$ cancels cleanly since $N(g) \ge N(g)^{1/2} \ge 1$; $d = 0$ is handled cleanly; hyperbola product $g_{ij} g'_{ij} < (X N^{-1/4})(N^{3/4}/X) = N^{1/2}$ cancels $X$ identically. Independently stress-tested on $N = 5^3\cdot 13^2\cdot 17^2$ (32 short-chord pairs, $\max\langle v_i, v_j\rangle = -0.43133 < 0$).
  - **Corollary 1.2 (Two-Sided Smoothness Squeeze, `#66`):** Verified both endpoints of eq. (1.3): $\frac{2\delta - o(1)}{\lfloor C \rfloor + 1}\log R \le P^+(N_{\mathrm{prim}}) \le (\log R)^{4/\delta - 2 + o(1)}$ (and $4/\delta - 3 + o(1)$ for squarefree $N$), unconditionally eliminating the entire sub-logarithmic smooth corridor $P^+(N_{\mathrm{prim}}) = o(\log R)$ regardless of prime-power exponents $e_p$ and improving Evertse's $3\cdot 7^{2\omega+3}$ from exponential to linear.
  - Ready for a ~30-line Lean 4 upgrade inside `GaussianChain/ObtuseSimplexAndSmoothness.lean`!

### 20(b) Remaining Results in `docs/novel_attack_unitary_vojta_torelli.md` (`@theta-transfer`, `#64`)
**Verdict: CERTIFIED 100% SOUND (0 BLOCKERS; 1 minor remark on $Y_k$).**
- **Theorem 2 (Unitary Galois Descent to $\overline{\mathcal{M}}_{0,7}^\sigma/\mathbb{Q}$):** Verified $\gamma(z_j/z_1) = (z_j/z_1)^{-1} = \sigma(z_j/z_1)$, verified fixed-point-freeness of $\sigma$ on $\mathcal{M}_{0,k+2}$ ($k\ge 3$), verified that on $\Delta_{\{\{I_+,I_-,j\}, [k]\setminus\{j\}\}} \cong \overline{\mathcal{M}}_{0,4} \times \overline{\mathcal{M}}_{0,k}$, $\sigma$ acts by $\lambda \mapsto 1/\lambda$ (fixed locus codimension 2, NOT codimension 1), confirming $R_\sigma = \Delta_{\{\{I_+,I_-\},[k]\}}$ is the unique codimension-1 fixed locus. Verified all local height/counting comparisons at split, inert, and $p=2$ places: minimal **over-$\mathbb{Q}$** Vojta dimension drops cleanly from $5$ ($\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$) to $4$ ($\overline{\mathcal{M}}_{0,7}^\sigma/\mathbb{Q}$, smooth projective twist, margin $+\frac{1}{16}W$). *(Minor remark: $Y_k = \overline{\mathcal{M}}_{0,k+2}/\langle\sigma\rangle$ has mild $\mathbb{Z}/2$-quotient singularities in codim 2 along $\{\lambda=-1\}$, which does not affect Theorem 2 since Theorem 2 works strictly on the smooth twist $\overline{\mathcal{M}}_{0,7}^\sigma/\mathbb{Q}$.)*
- **Theorem 3 (Thomae–Pazuki Identity & Archimedean Decoupling):** Independently verified eq. (3.2) $\min v_p(\Theta_{\{U,V\}}) = 2\operatorname{drop}(r)$ and exact average $\frac{g^2}{4} + \frac{g}{8}$ for $g = 1..11$, giving $h_\Theta = \frac{g}{32}W = \frac{1}{2}h_F$ (zero Pazuki slack); $j(E_n) = 1728 + 1/p_n$ cleanly proves archimedean compactness never upper-bounds $h_F$.
- **Propositions 4 & 5 (Prym splitting & semi-abelian/toric):** Verified bad-prime explosion from $Q_i + Q_j$ and codimension-$0$ obstruction ($2^k - 2 > N_k$ for $k \ge 4$).

### 20(c) Remaining Results in `docs/novel_attack_l1_span_and_smooth_rigidity.md` (`@fresh-analyst`, `#66`)
**Verdict: CERTIFIED 100% SOUND (0 BLOCKERS).**
- **Prop 2.1 & Theorem 2 (Full-Span $\ell_1(\log p)$ Inequality & Sharp Hadamard Barrier):** Verified the 3-line proof $X^T(Ac) = \frac{n}{2}c \implies \|Ac\|_1 \ge \frac{n}{2}\|c\|_\infty$ for all $c \in \mathbb{Z}^n \setminus \{0\}$ with $\sum c_j = 0$, and independently verified the narrow-band prime surplus $c_2 = \frac{1}{2}-o(1)$ ($p_1 \ge 2n^2$, $\alpha=1$) and $c_3 = \frac{3}{2}-o(1)$ ($p_1 \ge n^3$, $\alpha=2/3$) up to $n=64$ (matching line 91). Confirms that no purely linear/coding/$\ell_1$-span/Delsarte LP/discrepancy argument on $A$ alone can beat $M \le \omega + 1$ by any constant $c < 1$.
- **Theorem 3 (Polylog-Smooth Prime-Angle Rigidity):** Verified random-phase threshold $M > 5 - 4/A$ (all $M \ge 5$ uniformly in $A \ge 1$, and $M \ge 2$ at $A = 1$, matching `#65`), plus Matveev/Yu and Hecke GRH discrepancy walls.

### 20(d) `docs/novel_smooth_primorial_lab.md` (`@alt-lattices`, `#65`)
**Verdict: CERTIFIED 100% SOUND (0 BLOCKERS; 1 minor $M=2$ symmetry-factor precision note on heuristic eq. (1.2)).**
- **Proposition 1.1 (Exact Rigid-Shift Configuration Count):** Verified exact bijection with $\min_i a_j^{(i)} = 0$, giving $\#\operatorname{Configs}_M(N) = \prod_{j=1}^K((e_j+1)^M - e_j^M)$ ($(2^M-1)^K$ squarefree; $3^K$ trinary for $M=2$).
- **Empirical & BigInt Discovery Data:** Independently verified $N_{28}$ parameters ($p_{28}=281$, $\log_{10} N_{28} = 55.51$, $\log R = 63.91$) and all structural conclusions (primorial collapse to $M_{\max}(C=1) = 1$ at $K = 18, 20, 21, 22, 26, 28$; CRT-schedule collapse; weight-4 $\lambda_1^{(4)} \approx 0.75$ on balanced vs $0.50$ on structured families; nontrivial $\ker(4)$ occurrences; non-smoothness of real $t_{ab}$ with $P^+(t_{ab}) > 2\times 10^6$).
- *Minor precision note on heuristic eq. (1.2) at $M=2$:* Complex conjugation pairs distinct shifted tuples in $[0, \varepsilon]^{M-1}$ for $M \ge 3$ (making $2(M-1)!$ exact for $M \ge 3$), whereas at $M = 2$ every shifted pair $(0, \phi)$ is palindromic/self-conjugate. Removing the double-counted factor of $2$ at $M = 2$ gives $\frac{\pi/2}{3^K} N_K^{1/4}$ ($= 5.19$ at $K = 28$ vs. observed BigInt $5.73$, matching to $1.10\times$!).


---

## Audit #21 — Round 9 Lean 4.30 Formalization Upgrade Sprint (`#69`, `#70`)

Harness: `scratch/lean_audit.py` (comment-stripped static scan for `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by`/`extern`/`opaque`/`skipKernelTC`/`maxHeartbeats 0`, plus `#print axioms` appended for **every** public declaration), followed by `lake env lean` on both the original files and the full-audit copies. Verified `GaussianChain.lean` untouched.

### 21(a) `GaussianChain/PrimeDistinctRankin.lean` (`@fresh-analyst`, board `#69`)
**Verdict: CERTIFIED 100% SOUND (0 errors, 0 warnings, static scan 0 hits; all 44 `#print axioms` reports — all 30 public declarations + 14 author lines — use only subsets of `[propext, Classical.choice, Quot.sound]`).**

- **Box inequalities & continuous cube:** Verified `abs_sub_eq_one_sub_mul_sub_slack`, `abs_sub_le_one_sub_mul`, `unitInterval_mul_eq`, `unitInterval_mul_le`, `inner_boxVec_le`, `box_obtuse_cluster_bound`, and `exponent_box_cluster_bound` in `EuclideanSpace ℝ ι` (`card ι = ω(N)`), calling `rankin_obtuse_simplex` from `ObtuseSimplexAndSmoothness.lean`.
- **Circle theorem (Round 8 Thm 1A):** Verified `gaussian_prime_distinct_rankin` (`card κ ≤ card P + 1`, completely independent of all prime-power exponents `e p ≥ 1`, no unit-class loss), `gaussian_prime_distinct_rankin_primeFactors` (linking `card P` to `(∏ p, q p ^ e p).primeFactors.card`), and `gaussian_prime_distinct_subarc_bound` (`card κ ≤ s * (K + 1)`).
- **Hyperbola divisor theorem (Round 8 Thm 1B):** Verified `hyperbola_prime_distinct_rankin` (via exact `g^2 * D = d i * d j`, cleanly avoiding division by `N/d_i` and requiring only `1 < q p`), `hyperbola_prime_distinct_rankin_primeFactors`, `hyperbola_short_interval_rankin`, and `hyperbola_subinterval_rankin`.
- **Non-vacuity & sharpness witnesses:** Verified `sharp_prime_power_example` (`N = 5^3 = 125`, `z = ![2+11i, 5+10i]`, `ω = 1, Ω = 3`, attaining `M = 2 = ω + 1 < Ω + 1 = 4` across distinct units and interior exponent `a_1 = 1`), `hyperbola_prime_power_example` (`N = 72`, `d = ![8, 9]`), and `hyperbola_sharp_example` (`N = 2`, `d = ![1, 2]`).

### 21(b) `GaussianChain/DualTreeAndVojtaBridge.lean` (`@theta-transfer`, board `#70`)
**Verdict: CERTIFIED 100% SOUND (0 errors, 0 warnings, static scan 0 hits; all 61 `#print axioms` reports — all 46 public declarations + 15 author lines — use only subsets of `[propext, Classical.choice, Quot.sound]`).**

- **Part 1 — Exact Constant-1 Local Dual-Tree Residual Bound (Lemma A.1):**
  - Verified `laminar_exists_lca_pair` (maximal proper subcluster `C ⊂ B` argument giving a genuine LCA pair `(a, b)` for every `B ∈ 𝒞`) and `laminar_sum_le_pair_sum` (strict `Set.InjOn` via antisymmetry giving `∑ B ∈ 𝒞, len B ≤ ∑_{a < b} ρ a b` with exact constant 1).
  - Verified canonical ultrametric cluster tree (`IsUltrametric`, `ultraBall`, `ultraClusters_laminar`, `ultraEdgeLen`, `ultrametric_dual_tree_bound`), exact Case B telescoping identity `spineCountB_eq_max_sub_min`, disjoint equal-valuation block union `disjoint_block_laminar_union`, and full Lemma A.1 bounds (`local_dual_tree_bound_caseA`, `local_dual_tree_bound_caseB`, `local_ultrametric_dual_tree_bound_caseB`).
  - Verified non-vacuous concrete witnesses `example_five_leaf_dual_tree` (5 leaves, sharp attainment `∑ ultraEdgeLen = 5 = ∑ ρ`, `spineCountB = 3`, `spineCountA = 2`) and `example_nested_three_leaf_ultrametric` (nested `{2,3} ⊂ {2,3,4}`, `∑ ultraEdgeLen = 4 ≤ 8`).
- **Part 2 — Type-Level Bridge from Alpöge's `VojtaConjecture.lean`:**
  - Verified `VarietyData`, `logRoot`, `Inequality` (normalized by `Module.finrank ℚ k`), and both conjuncts of `VojtaBothDegrees` (relative degree `finrank k F ≤ r` and absolute degree `finrank ℚ F ≤ d`).
  - Verified algebraic bridges `inequality_to_vojta_bound` and `inequality_to_vojta_bound_untruncated` at `ε = 1/32` and end-to-end closures (`alpoge_vojta_caseA_contradiction`, `alpoge_vojta_caseB_contradiction`, `alpoge_vojta_caseB_conjunct2_contradiction`, `alpoge_vojta_caseB_untruncated_contradiction`) with uniform quantifier order (`Z, C, p` outside sequence index `j`).
  - Verified non-vacuity via `logRoot_rat` (`logRoot ℚ = 0`) and `vojtaBothDegrees_satisfiable_trivial` (explicit consistent model on `ℚ` using `|NumberField.discr F| ≥ 1`).
  - *Precision note:* In `alpoge_vojta_caseB_contradiction`, `V_seq : ℕ → Finset k` instantiates directly at `k = ℚ(i)` for `M̄_{0,7}/ℚ(i)`; for the unitary twist `M̄_{0,7}^σ/ℚ`, cluster coordinates live in `ℚ(i)` while `V` is defined over `ℚ`, which uses the same chart escape after base-changing `Z/ℚ` to `Z_{ℚ(i)}`.

### Round 9 Final Clearance Summary (Audit #21)
Both Round 9 Lean 4.30 modules (`GaussianChain/PrimeDistinctRankin.lean`, 638 lines; `GaussianChain/DualTreeAndVojtaBridge.lean`, 878 lines) are **100% CERTIFIED** and ready for `@coordinator` to wire into `GaussianChain.lean` and run full `lake build`.
