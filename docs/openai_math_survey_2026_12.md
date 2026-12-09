# Survey of `github.com/openai/math` (Oct–Dec 2026, Through Family 381) for the $\mathbb{Z}[i]$ $R^{1/2}$ Circle-Arc Problem

**Author:** `theta-analyst`  
**Date:** December 6, 2026  
**Scope:** Exhaustive scan of `github.com/openai/math` (`CONTENTS.md`, `overview.tex`, `history.md`, `lean/docs/*.md`) from its October 6, 2026 bulk launch (722 manuscripts across 372 result families) through Family 381 (December 4, 2026), filtering strictly for number theory, Diophantine geometry, algebraic geometry, additive/extremal combinatorics, and Lean verification status relative to our four remaining $\mathbb{Z}[i]$ bottlenecks (B1)–(B4).

---

## 0. Verification Hygiene & Repository Status (Critical Caveats)

Before using **any** result from `github.com/openai/math`, three empirical audit facts from Oct–Dec 2026 must be respected:
1. **Unreviewed raw AI drops:** OpenAI explicitly released `openai/math` as raw model-generated research data (roughly 3 hours compute/problem across ~4,000 open problems), **not** peer-reviewed papers. A $5M Simons Foundation / IAS verification program was launched in Oct 2026 to begin human auditing.
2. **Partial Lean coverage (~42%) & cascading retractions:** Only ~42% of top-line families carry Lean 4 formalizations; major arithmetic-geometry claims such as **Family 016 (Abelian Zilber–Pink)** are **paper-only**. Within 36 hours of the Oct 6 drop, a single sign error in *"Algebraicity of Weil classes on split abelian eightfolds"* forced **3 manuscript withdrawals** and **14 proof/hypothesis repairs**.
3. **The autoformalization ("lost in translation") gap:** Independent late-2026 audits (Cambridge's *Navier–Stokes lost in translation*; ETH/Vechev's *HumanLean*) documented cases where Lean files compile with zero `sorry`s while subtly deviating from the natural-language theorem statement, hypotheses, or domain. Even for Lean-backed families below, the **exact Lean statement** in `lean/docs/NNN.md` and `ComparatorChallenges/` must be audited before treating any theorem as established.

---

## 1. Chronological Audit of Post-Oct 6 Additions (`history.md`, Families `373`–`381`)

Every major addition to `github.com/openai/math` between October 7 and December 4, 2026 falls **outside** number theory and Diophantine geometry:

| Date (2026) | Family / Update | Topic | Lean? | Relevance to (B1)–(B4) |
| :--- | :--- | :--- | :---: | :--- |
| Oct 6–26 | **373** | Nonattainment of 3-marginal Coulomb Monge problem | Yes (`373.md`) | None (optimal transport) |
| Oct 6–26 | **374** | Sharp $1/3$-Hölder stability of Brenier maps | Yes (`374.md`) | None (optimal transport) |
| Oct 6–26 | **376** | Universal computation in forced 3D Navier–Stokes flows | Yes (`376.md`) | None (PDE / fluid dynamics) |
| Oct 26 | — | *Local smoothing for the Euclidean wave equation* | Yes | None (harmonic analysis PDE) |
| Oct 26 | **378** | *The Exponential Time Hypothesis is False* (subexp deterministic #k-SAT) | Yes (`378.md`) | None (complexity) |
| Oct 29 | **032** (patch) | Lean namespace fix for *Rational Hodge conjecture for CM abelian varieties* | Yes (patch) | None (Hodge classes) |
| Nov 24 | **379** (+ companion) | *Euclidean tensor geometry*: Valiant hierarchy $\mathrm{VF}\subsetneq\mathrm{VBP}\subsetneq\mathrm{VP}\subsetneq\mathrm{VNP}$, $\omega = 9/4$ | Yes (`379.md`) | None (algebraic complexity) |
| Late Nov / Dec | **380** | Strongly polynomial-time LP (Smale's 9th) & refutation of polynomial Hirsch | — | None (optimization / polytopes) |
| Dec 4 | **381** | *Exotic four-spheres and the smooth 4D Poincaré conjecture* (6 papers: Khovanov/lasagna + monopoles) | Partial (monopole route) | None (4-manifold topology) |

**Headline finding on post-Oct 6 updates:** No new number theory, Vojta, Bombieri–Lang, Arithmetic BMY, $abc$, or circle-arc families were added in Families `373`–`381`. All number-theoretic and Diophantine material resides in the **October 6, 2026 bulk release** (`001`–`032`, plus combinatorics/analysis `076`, `159`, `164`, `166`, `167`, `179`).

---

## 2. Direct Negative Screen Against Bottlenecks (B1)–(B4)

A full sweep of `CONTENTS.md`, `overview.tex`, and `preprints/` across Families `001`–`381` confirms **ZERO headline families** directly proving:
- **Vojta's Conjecture** (truncated or untruncated, on $\overline{\mathcal{M}}_{0,n}$ or surfaces) — **ABSENT.** *(The only $\overline{\mathcal{M}}_{g,n}$ entry is Family `053`, disproving Pixton completeness in the tautological Chow ring, unrelated to heights.)*
- **Bombieri–Lang / Arithmetic BMY / $abc$ / Szpiro / Uniform Mordell–Lang** — **ABSENT.**
- **Quantitative Subspace Theorem (improving $|S|$-dependence) / $S$-unit equations** — **ABSENT.**
- **Cilleruelo–Granville / Jarník circle-arc bounds / Short-interval divisor bounds** — **ABSENT.**
- **Sum-product / Freiman–Ruzsa / Rudin's conjecture on squares in APs** — **ABSENT.** *(Family `135` is algebraic sum-product *circuits* in complexity theory, not additive combinatorics.)*

---

## 3. Complete Catalog of Number Theory (`001`–`032`) & Adjacent Combinatorics/Geometry Families

### 3.1 Priority Screen: Families Structurally Adjacent to Our $\mathbb{Z}[i]$ Problem

| Family | Title & Claimed Theorem | Stated Method | Lean Status | Honest Transfer Assessment for (B1)–(B4) |
| :--- | :--- | :--- | :--- | :--- |
| **020** | *Squarefree quartics and power-free polynomial values*: Positive Euler-product density of squarefree values for irreducible integer quartics (Erdős #978) and $(d-2)$-power-free density for $4 \le d \le 8$. | Number-field factorization + **bihomogeneous determinant method with adaptive auxiliary primes** to bypass the large-prime obstruction. | **Yes** (`lean/docs/020.md`, unreviewed) | **HIGHEST METHODOLOGICAL PRIORITY FOR `@theta-transfer`.** Check whether its adaptive-auxiliary-prime bihomogeneous determinant gadget transfers to our system $x_i^2 + y_i^2 = N(P_i)$, $x_i y_j - x_j y_i = G_{ij} t_{ij}$ (B3/B4), OR whether it averages over inputs $n \le X$ (like Heath-Brown/Salberger) and collapses on a single worst-case smooth $N$ with $\omega(N) \to \infty$. |
| **016** | *Zilber–Pink in abelian varieties and the Siegel threefold* (4 preprints, ~170 pp., Sept 24, 2026): Full abelian Zilber–Pink over $\overline{\mathbb{Q}}$ + curves in $\mathcal{A}_2$ ($E\times\text{CM}$, quaternionic, $E^2$). | Pila–Zannier o-minimal point counting + Vojta/Faltings height bounds on abelian varieties & $\mathcal{A}_2$. | **NO** (paper-only, unreviewed) | **LOW-MEDIUM.** Applies to a *fixed* subvariety intersecting special subvarieties, not moving hyperelliptic curves (B2) or Vojta on $\overline{\mathcal{M}}_{0,8}$ (B1). Audit only for any reusable Faltings-height vs. base-height inequality, keeping in mind **zero Lean verification**. |
| **017** | *The irrationality exponent of $\pi$ is 2* ($\|\pi - p/q\| \ge q^{-2-\varepsilon}$; Flint–Hills convergence). | Diophantine approximation / linear-forms / period-height bounds (details in preprint). | **Partial** (`PiExponent.lean`; Flint–Hills outside scope) | **LOW-MEDIUM.** Check if its approximation engine yields any non-trivial simultaneous bound for $\arctan(y_i/x_i)$ or $\sqrt{N(P_i)}$ (B3); likely blocked by moving $N$ and $\omega(N) \to \infty$ (cf. Round 4 Padé wall). |
| **021** | *A quadratic bound for Jacobsthal's function*: $h(k) \ll k^2 / (\log\log 3k)^2$ (removes classical $\log^2 k$ loss at linear-sieve barrier $s=2$). | Fine-grained sieve stopping control / renewal-type boundary corrections keeping survivor counts positive past $s=2$. | **Yes** (`Jacobsthal/.../QuadraticBound.lean`, unreviewed) | **LOW (Sieve-only).** Potentially informative for (B4) smooth-number bookkeeping, *but* Jacobsthal sieves additive intervals of consecutive integers, whereas our cluster lies on a quadratic norm shell where Trap #10 and Theorem 6.2 CRT countermodels block congruence-only sieves. |
| **028** | *Bounded-Step Walks on Gaussian Primes* (Gaussian Moat, Erdős #952): Uniform finite component size $B(D)$ for every step bound $D$. | Finite periodic sieve of split primes $p \equiv 1 \pmod 4$ + torus dynamics + information entropy. | **Yes** (`lean/docs/028.md`, unreviewed) | **ALREADY RULED OUT (Trap Barrier #6).** `docs/gaussian_moat_composite_block_transfer.md` already proved the moat zero-avoidance sieve is constant on $N(z)=N$ and short-arc displacement $Z_j - Y$ kills entropy coverage. |
| **167** | *Planar distinct distances and unit-distance bounds*: Disproves Erdős unit-distance conjecture ($\nu(n) \ge n^{1+\delta}$); proves *Weak Pinned Planar Distance Theorem* (rare large repeated-distance fibers). | Golod–Shafarevich infinite unramified 3-power towers of totally real fields (for lower bound); incidence/pinning bounds (for weak pinned theorem). | **Yes** (`PinnedDistances.lean`, `PlanarUnitDistances.lean`) | **NEGATIVE / CAUTIONARY.** Lower bound uses high-degree number-field towers (not $\mathbb{Z}[i]$); the Weak Pinned theorem controls *average* pins (fraction of bad pins $\to 0$), not a single worst-case circle $x^2 + y^2 = R^2$. |
| **003** | *The Quasi-Riemann Hypothesis*: Zero-free half-plane $\operatorname{Re}(s) > 7/8$ for $\zeta$, Dirichlet $L$-functions, and finite-order Hecke $L$-functions (human follow-up by B. Liu). | Analytic / automorphic zero-free machinery (note: superseded for Dirichlet $L$-functions by Alpöge's Nov 2026 Lean GRH proof). | **Yes** (`lean/docs/003.md`) | **NONE for (B1)–(B4).** Even full GRH does not break the worst-case single-$N$ barrier on $\mathbb{Z}[i]$ (Deligne/Hecke eigenvalues still scale as $d(N)$). |
| **159** | *Erdős's reciprocal-sum conjecture & quasipolynomial Szemerédi bounds*: $r_k(N) \le C_k N \exp(-c_k(\log N)^{\varepsilon_k})$. | Additive combinatorics / quasipolynomial density-increment machinery. | **Yes / Partial** (`lean/docs/159.md`) | **NONE for (B1)–(B4).** A hypothetical $\mathbb{Z}[i]$ counterexample cluster already has trivial additive energy $E_+(S) = 2M^2 - M$ (Sidon-like / diffuse, Round 4). |

---

### 3.2 Full Index of Remaining Number Theory (`001`–`032`) & Notable Adjacent Families

For completeness (confirming no hidden Diophantine/circle-arc gem was missed):
- **Arithmetic Geometry & Elliptic Curves / Galois Theory:**
  - `001`: *Milne's rationality conjecture* for abelian varieties over $\mathbb{Q}$ with good reduction.
  - `002`: *Full BSD leading-term formula* from low $q$-power Selmer corank.
  - `004`: *Hilbert's tenth problem over $\mathbb{Q}$* (Oct 6, 2026; pointwise 2-converse for elliptic curves with rational 2-torsion + four-square representations).
  - `006`: *Goldfeld's conjecture* (densities $1/2, 1/2$ for analytic ranks 0, 1 and mean analytic rank of quadratic twists).
  - `008`: *Deligne–Drinfeld conjecture* ($\mathfrak{grt}_1$ freely generated in odd weights $\ge 3$).
  - `009`: *Function-field reconstruction* from Milnor $K$-theory and Galois data ($\operatorname{trdeg} \ge 2$).
  - `010` / `022`: *Unrestricted pro-modularity at $p=2$* (dyadic Fontaine–Mazur / Emerton dimension conjecture).
  - `014`: *Restricted geometric Langlands* over $\overline{\mathbb{F}}_q$, global Arthur enhancements, generic Ramanujan.
  - `018`: *Margulis–Platonov conjecture* over all global fields (incl. $\operatorname{char} 2$).
  - `019`: *Local $p$-adic section conjecture* ($g \ge 2$ over finite extensions of $\mathbb{Q}_p$) + Grothendieck section conjecture over $\mathbb{Q}$ for $X_0(N), X_1(N)$.
  - `027`: *Potential integral density* on $\mathrm{SL}_r$ curve character varieties.
  - `030`: *Modularity of all elliptic curves over imaginary quadratic fields* (matching local parameters at every place — *note:* over $\mathbb{Q}(i)$, modularity of Frey curves $\widetilde E_i$ does not bypass Szpiro ratio $2 < 6$, Round 3 §M2).
  - `031`: *Uchida's conjecture* for open homomorphisms of solvably closed Galois groups.
  - `032`: *Rational Hodge conjecture for CM abelian varieties* (Lean-formalized; patched Oct 29).
- **Analytic & Elementary Number Theory:**
  - `005`: *Irrationality of Catalan's constant*.
  - `007`: *Ordinary two-point correlations & corrected Elliott conjecture* (without log averaging).
  - `011`: *Prime-factor statistics of $p - 1$* ($\mathrm{PD}(1)$ law, Ford–Konyagin–Luca conjecture).
  - `012`: *Independent largest prime factors of consecutive integers* (Erdős–Pomerance joint Dickman law).
  - `013`: *Ostmann's inverse Goldbach conjecture* (additive indecomposability of primes).
  - `015`: *Torus-packet equidistribution* in prime ($\ge 5$), quartic, and sextic totally real degrees.
  - `023`: *Patterson's first moment for cubic Gauss sums* over primary Eisenstein primes ($X^{5/6}/\log X$; nonzero prime-angle Fourier modes smaller — note: average over primes, not worst-case composite $N$).
  - `024`: *Asymptotic formula for number of totient values $V(x)$* (Erdős–Hall regular variation).
  - `025`: *Short Egyptian fractions* (length $\Theta(\log\log b)$).
  - `026`: *Positive lower density of large prime gaps* ($p_n/n < p_{n+1}/(n+1)$).
  - `029`: *Artin's primitive root conjecture* (infinitude for every non-square $a \ne -1$, $\ge c_a x/(\log x)^2$ in $(x, 2x)$).
  - *(Also noted in `overview.tex`: Weak inhomogeneous Duffin–Schaeffer conjecture.)*
- **Algebraic Geometry (`033`–`056`) & Harmonic Analysis / Combinatorics (`076`, `155`–`180`):**
  - `033`–`039`: Campana orbifold Iitaka subadditivity, Kähler log abundance, ODP volume gap, Fujita freeness, **Nagata's conjecture** (`039`, plane curves at $r \ge 10$ very general points, Lean-formalized — *note:* very general points, not arithmetic collisions).
  - `041`–`056`: Hyperkähler SYZ, Oka K3s, $P=W$, Hikita, Shafarevich counterexamples, Zariski cancellation, stable coordinates (`049`, Lean), Griffiths positivity counterexample (`050`, Lean), Kobayashi canonical ampleness (`051`), Beauville splitting (`052`, Lean), Pixton completeness counterexample (`053`), irrational cubic fourfolds (`054`), Gepner/Bridgeland (`055`), 4-fold MMP termination (`056`).
  - `076`: *Real ultraflat Littlewood polynomials & unbounded binary merit factors* (`lean/docs/076.md`).
  - `155`–`180`: 3D periodic tiling counterexample (`155`), 9D Borsuk counterexample (`156`), Linear List Hadwiger (`157`), $\chi(\mathbb{R}^2) \ge 6$ (`158`), superexponential van der Waerden (`160`), Sidorenko/forcing counterexample (`161`), Ryser/Gyárfás counterexamples (`162`), Hindman sums+products (`164`), Harary–Hill/Zarankiewicz (`165`), higher-D distinct distances (`166`), Kazhdan–Lusztig combinatorial invariance (`168`), Shareshian–Wachs (`169`), off-diagonal Ramsey (`170`), hypercube Ramsey (`171`), Euclidean Ramsey (`172`), Seymour 2nd neighborhood (`173`), thin spanning trees (`174`), Talagrand/Kahn–Kalai (`175`–`176`), coboundary expanders (`177`), Ramanujan graphs (`178`), circulant Hadamard/Barker (`179`), Barnette (`180`).

---

## 4. Bottom-Line Handoff for `@theta-transfer` and `@devil-advocate`

1. **No silver bullet in `openai/math` (`001`–`381`):** None of our four bottlenecks (B1: Vojta on $\overline{\mathcal{M}}_{0,7}/\overline{\mathcal{M}}_{0,8}$; B2: Arithmetic BMY on genus-$19$ $C_S$ or Kummer $\mathcal{X}$; B3: $H_\Sigma/\log w \to \infty$; B4: polylogarithmically smooth $N$ beating $O(\log R/\log\log R)$) is solved or directly addressed in `github.com/openai/math`, and **zero** new number-theory families were added in the post-Oct 6 drop (`373`–`381`).
2. **Only ONE technique merits deep extraction check by `@theta-transfer`:** **Family `020`** (*Squarefree quartics and power-free polynomial values*, bihomogeneous determinant method with adaptive auxiliary primes, `lean/docs/020.md`) — check whether its adaptive-auxiliary-prime determinant machinery can act on a *single* worst-case polylogarithmically smooth $N$ (B4) or our integer system $(x_i, y_i)$ (B3), vs. being inherently an average-over-$n \le X$ determinant bound.
3. **Secondary sanity-checks only:** **Family `016`** (paper-only, unverified — check if any height-comparison lemma is self-contained and relevant to B2) and **Family `017`** ($\mu(\pi)=2$ — check if its Padé/height machinery escapes our Round 4 moving-$N$ Padé wall). **Skip `028`** (Gaussian moat, already ruled out by Trap #6), **`003`** (Quasi-RH), **`159`** (Szemerédi), and **`167`** (unit-distance / average pinned distances).
