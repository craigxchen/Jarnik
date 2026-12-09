# Late-2026 Survey of Google DeepMind & Anthropic Math Repositories (Relevance Audit for $\mathbb Z[i]$ Circle-Arc Bottlenecks)

*Survey date: December 5, 2026. Strictly distinguishes publicly machine-checked Lean 4 / peer-reviewed results from raw AI drops or pending-code preprints.*

## Executive Verdict

Across all public **Google DeepMind** (`formal-papers` / `PaperLib`, `superhuman`, `alphaproof-nexus-results`, `formal-conjectures`, plus upstream dependency `TauCetiProject/TauCeti`) and **Anthropic** (`anthropics/formal-math`: `zeta23/`, `lattices/`, `3sum-apsp/`, `eth/`, `vp-vnp/`, `isp-hilbert-spaces/`) math releases through December 5, 2026:

- **No direct mathematical breakthrough resolves any of our four remaining $\mathbb Z[i]$ bottlenecks (B1)–(B4)** (Untruncated/Constant-Factor Vojta on $\overline{\mathcal M}_{0,7}/\mathbb Q(i)$ or $\overline{\mathcal M}_{0,8}/\mathbb Q$; Arithmetic BMY on genus-19 $C_S$ or Kummer $\mathcal X$; superlogarithmic $H_\Sigma/\log w \to \infty$ or $H_\Sigma(k)/k^3 \to \infty$; beating $O(\log R/\log\log R)$ in the polylogarithmically smooth regime $P^+(N_{\mathrm{prim}}) \le (\log R)^{O(1)}$).
- **One narrow technique worth a disciplined check by `@theta-transfer` (low prior):** the **rank–trace inequality + Sylvester's law of inertia on a finite compression of a Hermitian form** from Anthropic's `zeta23/` (Alpöge–Furman, arXiv:2608.13637), tested strictly on whether any *indefinite* multiplicative-phase Hermitian form escapes our PSD cut-metric walls (Round 2 Thm 6.2, Round 5 Thm 3) and the Large Sieve / Montgomery–Vaughan barrier (Round 3 Thm 4.2).
- **Concrete Lean 4 ecosystem assets (for formalization, not new math):**
  - `TauCetiProject/TauCeti` (completed Mertens product theorem & Dirichlet-series/Euler-product infrastructure; Subspace Theorem and Arakelov geometry remain WIP roadmaps).
  - `anthropics/formal-math/zeta23/` (verified Montgomery–Vaughan inequality, Weil explicit formula, Chebyshev–Mertens estimates; Lean `v4.33.0-rc2` vs our `v4.30.0`).
  - `anthropics/formal-math/lattices/` (verified discrete Gaussian, Poisson/theta, and Banaszczyk-style transference lemmas; Lean `v4.33+`).
  - `google-deepmind/formal-papers` + `PaperLib` (~28,000 AI-formalized existing arXiv papers; useful only as a search/seed index with mandatory `@[megatheorem]` axiom auditing and manual statement-fidelity checks).

---

## Verification Taxonomy Used Below

| Tier | Definition |
| --- | --- |
| **Tier 1** | Public Lean 4 code, zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, independently verifiable now. |
| **Tier 2** | Peer-reviewed publication or human-verified arXiv preprint (prose proof, no public Lean proof of full claim). |
| **Tier 3** | Public Lean 4 code with zero `sorry`, **but** autonomously AI-generated with `@[megatheorem]` private axioms and explicit statement-drift disclaimer (*"Expect Mistakes"*). |
| **Tier 4** | Public prose preprint claiming internal Lean 4 verification, **but Lean code is not yet publicly released** and independent refereeing is pending. |

---

## Part I: Google DeepMind Math Repositories (through Dec 5, 2026)

### 1. `google-deepmind/formal-papers`, `PaperLib`, and 42 Period Repos (`formal-papers-pre1500` … `formal-papers-2026`)
- **Release & Scale:** December 2026; ~28,000 existing math/CS papers (primarily permissively licensed arXiv preprints indexed as `arxiv/YYMM.NNNNN`) sharded across 42 chronological repos, backed by the root shared library **`PaperLib`** (built on top of **Mathlib**, **TauCeti**, `cslib`, and `cslib-frontier`).
- **Verification Status:** **Tier 3.** Builds enforce `warn.sorry = true` and `warningAsError = true`, so proofs pass the Lean 4 kernel without `sorry`. However:
  1. Missing background literature pillars are encoded as **`@[megatheorem]`** (private Lean axioms, transitive dependents tagged `@[megatheorem_corollary]`), tracked via `formalization.yaml` and `lake exe axioms`.
  2. DeepMind explicitly includes an **"Expect Mistakes"** disclaimer: autonomous Gemini translation can silently weaken hypotheses, omit conventions, or misstate the informal theorem even when the Lean proof type-checks.
- **Targeted Search for Our Keywords (`Vojta`, `Ru-Vojta`, `Subspace Theorem`, `Bombieri-Pila`, `Cilleruelo`, `Jarnik`, `Mertens`, `Arakelov`, `GaussianInt`):**
  - *New math:* None — `formal-papers` formalizes existing published/arXiv papers rather than solving open conjectures.
  - *Specific modules:* Web index searches returned no direct public hits for Cilleruelo–Granville, Jarník, Ru–Vojta, or Bombieri–Pila modules inside `PaperLib` or `formal-papers-2025/2026` (an exhaustive symbol scan would require sparse-checkout + `rg` locally, which is low-priority given that `formal-papers` contains no new breakthroughs on B1–B4).
- **Relevance to (B1)–(B4):** **None mathematically.** Potential Lean seed utility only after auditing `lake exe axioms` and verifying statement fidelity by hand.

### 2. Upstream Dependency of `PaperLib`: `TauCetiProject/TauCeti` & `TauCetiRoadmap`
- **Verification Status:** **Tier 1** for merged modules (Lean 4 kernel + adversarial AI code review, human-authored roadmaps); roadmap items without completed layers are specs only.
- **Number Theory & Arithmetic Geometry Audit:**
  - **Completed:** Analytic NT infrastructure — arithmetic Dirichlet series, Euler products, Tauberian theorems, and **Mertens' product theorem**. *(Note: our repo already vendors Mertens' first theorem in `GaussianChain/MertensFirst.lean` from `PrimeNumberTheoremAnd`; `TauCeti` could assist if we formalize Mertens in arithmetic progressions $p \equiv 1, 3 \pmod 4$ to complete the asymptotic side of `ObtuseSimplexAndSmoothness.lean`, though `Mathlib.NumberTheory.LSeries.PrimesInAP` already provides $L(1, \chi_4) \ne 0$.)*
  - **WIP / Early-Stage Roadmaps (NOT completed):**
    - *Roth's theorem and the Subspace Theorem over number fields (`SubspaceTheorem`)* — active roadmap target, not a finished importable library.
    - *Arakelov geometry and heights of abelian varieties* — reported at **0/6 layers completed** (only Layer 1 stubs for Hermitian bundles / Arakelov divisors; Green functions and heights missing).
- **Relevance to (B1)–(B4):** **None mathematically**; Subspace/Arakelov Lean libraries are not yet ready to import for (B1)/(B2).

### 3. `google-deepmind/superhuman` — `cohen_lenstra/` (Carlo Pagano + Cogentic / Aletheia 2 / Gemini 4)
- **Release:** December 3, 2026 (two preprints in `google-deepmind/superhuman/cohen_lenstra/`: 191 pp. + 70 pp.).
- **Verification Status:** **Tier 4.** DeepMind states that the main theorems of both papers were verified in Lean 4 using standard axioms only, **but the Lean 4 code has not yet been posted publicly** as of Dec 5, 2026 ("coming shortly"), and community refereeing is pending.
- **Mathematical Content:**
  1. Claims proof of the 1984 **Cohen–Lenstra 5-torsion conjecture** for imaginary quadratic fields: average size of $\mathrm{Cl}(K)[5]$ equals $2$.
  2. Companion paper bounds the second moment of $3$-torsion in quadratic fields (implying $3 \mid h_K$ for a positive proportion of real and imaginary quadratic fields).
  - *Methods:* Relation-lattice frameworks bypassing direct degree-5 bottlenecks via cubic relations, Bhargava-cube-style geometry of numbers, and homogeneous dynamics / Poisson summation controlling discriminant tails.
- **Relevance to (B1)–(B4):** **None.** This is **arithmetic statistics averaged over all quadratic discriminants $|D| \le X$**. Our problem lives over the **single fixed field $\mathbb Q(i)$** ($h_{\mathbb Q(i)} = 1$) for a **worst-case individual radius $R$**. Average-over-discriminants geometry of numbers cannot constrain a single ultra-smooth primorial circle $x^2 + y^2 = R^2$.

### 4. `google-deepmind/alphaproof-nexus-results` (AlphaProof Nexus — *Science*, Oct 2026)
- **Verification Status:** **Tier 1 / Tier 2** (peer-reviewed in *Science*, Oct 2026; full Lean 4 proofs public on GitHub).
- **Mathematical Content:** Solved **9 of 353** formalized open Erdős problems (including two 56-year-old Erdős–Sárközy questions around Erdős #12 on sets avoiding linear divisibility constraints), **44 of 492** OEIS conjectures, an algebraic geometry question on log-concavity of pure $O$-sequences, and a min-max optimization bound.
- **Relevance to (B1)–(B4):** **None.** None of the solved Erdős/OEIS problems concern circle arcs, short-interval divisors, or Diophantine height inequalities.

### 5. `google-deepmind/superhuman` (`aletheia/`) & `google-deepmind/formal-conjectures`
- **Verification Status:** `aletheia/` (arXiv:2602.10177, 2602.21201, FirstProof 6/10, Erdős-1051 irrationality series): **Tier 2** (natural-language proofs). `formal-conjectures`: **Tier 1** for statement type-checking (benchmark of *unproved* open statements).
- **Relevant Entries:** `FormalConjectures/Wikipedia/GaussCircleProblem.lean` (classical area-error problem, distinct from short-arc worst-case $M(C)$), Erdős #1212 (visible lattice points), Cilleruelo Sidon-set Erdős variants, and open issue tracking for **Bombieri–Lang** (issue #1765) and Vojta height inequalities.
- **Relevance to (B1)–(B4):** Statement-style reference only; no proof progress.

---

## Part II: Anthropic Math Repositories (`github.com/anthropics/formal-math`, through Dec 5, 2026)

Every subdirectory in `anthropics/formal-math` is a self-contained Lake project (`Challenge.lean`, `Solution.lean`, `comparator.json`, CI `.github/workflows/lean-projects.yml`) compiling with **zero `sorry`** and standard Lean axioms `[propext, Classical.choice, Quot.sound]` only (**Tier 1**).

### 1. `zeta23/` — Alpöge–Furman (arXiv:2608.13637, Aug 2026)
- **Verification Status:** **Tier 1** (public Lean `v4.33.0-rc2` / Mathlib `v4.33.0-rc2`, zero `sorry`, standard axioms; human-verified & authored by Levent Alpöge and Ralph Furman).
- **Mathematical Content:** Unconditionally proves $\ge 2/3$ (optimized to $\ge 67.25\%$ via Montgomery–Taylor window) of nontrivial zeros of $\zeta(s)$ are simple and on the critical line, and $\ge 5/6$ ($\ge 83.62\%$) are distinct.
  - *Core Method:* Replaces RH in Montgomery's pair-correlation deduction with a **rank–trace inequality** on a finite compression of **Weil's Hermitian form**, controlling off-line zero pairs via **Sylvester's law of inertia**.
- **Lean Modules Audited:** `Zeta23/Unconditional.lean`, `Zeta23/FinalMult.lean`, `Zeta23/ThmD/Mult.lean`, `Zeta23/ThmE/Mult.lean`, `Zeta23/ThmDE/Mult.lean`. Formally proves Weil's explicit formula, Riemann–von Mangoldt, Stirling's estimate for $\Gamma'/\Gamma$, **Chebyshev–Mertens estimates** ($\sum_{n \le X} \Lambda(n)^2$, $\sum_{n \le X} \Lambda(n)^2/n$, adapted from `PrimeNumberTheoremAnd`), and the **Montgomery–Vaughan frequency inequality**.
- **Relevance to (B1)–(B4):**
  - *Result itself:* **None.** Round 1 Route 2 already proved that even full **GRH** (100% of zeros on the critical line for all Dirichlet and Hecke $L$-functions) completely decouples from worst-case split-prime circles $x^2 + y^2 = R^2$.
  - *Technique (Rank–Trace + Sylvester Inertia):* **Low prior, worth 1 targeted check by `@theta-transfer`.** Our cut-metric Gram matrix $G = I - \frac{2}{W}\delta$ is already **PSD** ($G \succeq 0$, zero negative eigenvalues), our Round 5 Theorem 1 (`ObtuseSimplexAndSmoothness.lean`) already extracts the sharp rank bound $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}}) + 1)$, and both our $\alpha = 1$ (Round 2 Thm 6.2) and $\alpha = 2/3$ (Round 5 Thm 3) cut-metric countermodels satisfy every PSD/spectral constraint on $G$. Any new gain from Sylvester inertia would require constructing an **indefinite** Hermitian form encoding *multiplicative phase correlations* across primes that also bypasses our Large Sieve / Montgomery–Vaughan barrier (Round 3 Thm 4.2).
  - *Lean assets:* Clean verified **Montgomery–Vaughan** and **Chebyshev–Mertens** proofs (toolchain gap: `v4.33.0-rc2` vs our `v4.30.0`).

### 2. `lattices/` — Four Papers on Integral & Module Lattices (Nov 30, 2026)
- **Verification Status:** **Tier 1** (public Lean 4 + independent `nanoda` kernel verification; 132 main theorems + 190 intermediate statements; standard axioms `[propext, Classical.choice, Quot.sound]`; independently reviewed by CIRG / Chris Peikert for theoretical soundness and galactic impracticality).
- **Mathematical Content:**
  1. *Galactic quasi-polynomial quantum algorithms for integral and module lattices* (283 pp.): quantum discrete Gaussian sampler on the dual $\Lambda^*$ of any rank-$m$ integral lattice down to width $O(\sqrt m)$, finding orthonormal bases for rotations of $\mathbb Z^m$, decomposing lattices, and solving approximate SVP/SIVP/CVP, search Module-LWE, and NTRU rank-1 submodules over power-of-two cyclotomic rings in $2^{O(k^4 + k^2\log n)}$ quantum steps (impractical "galactic" constants: $n \ge 2^{29}$, $\gg 2^{1000}$ ops on ML-KEM-512).
  2. *Approximate search SVP reduces to SIS and SIVP and, quantumly, to LWE and GapSVP* (114 pp.): worst-case-to-average-case reductions below the smoothing parameter.
  3. *A converse of the dual attack, and a quantum equivalence of SIVP and LWE at small noise rates* (95 pp.): quantum extraction of short dual vectors from Gaussian distinguishers.
  4. *Public-key encryption from GapSVP within $\tilde O(n)$, classically* (49 pp.): classical adaptive reduction to decision LWE with exponential modulus.
- **Relevance to (B1)–(B4):** **None mathematically.**
  - All four papers concern **algorithmic/quantum complexity and worst-case/average-case reductions** in high-rank ($m \to \infty$) integral/cyclotomic module lattices—not worst-case deterministic upper bounds on lattice points on a fixed **2D circle** ($m = 2$, $x^2 + y^2 = R^2$) inside a $C\sqrt R$ arc.
  - Their discrete Gaussian / Poisson summation / Banaszczyk transference machinery controls *global* Gaussian mass over $\mathbb R^m$, whereas for 2D circle arcs we already exhausted Fourier/Poisson/Weil–Poitou localization (Round 1 Route 2, Round 3 cosine-bell kernel, Trap Barriers #4 & #7: arc length $C R^{1/2}$ has dual frequency resolution $R^{1/2}$, which Dirichlet prime-angle resonance defeats).
  - *Lean assets:* `PaperDefs/` and `CryptoDefs/` contain verified Lean 4 discrete Gaussian, theta/Poisson, and Banaszczyk-type transference lemmas (newer toolchain `v4.33+`).

### 3. Other `anthropics/formal-math` Subdirectories (Checked & Ruled Out)
- **`3sum-apsp/`** (Alman–Vassilevska Williams, arXiv:2610.06783; word RAM $O(n^{1.9992})$ 3SUM, $O(n^{2.99942})$ APSP; Lean `v4.33.1`, Tier 1) — fine-grained complexity.
- **`eth/`** (deterministic $k$-CNF counting refuting ETH; Lean `v4.33.1`, Tier 1) — complexity theory.
- **`vp-vnp/`** ($\mathrm{VP} \neq \mathrm{VNP}$ / permanent & Hamiltonian cycle circuit lower bounds; Lean `v4.33.1`, Tier 1) — algebraic complexity.
- **`isp-hilbert-spaces/`** (Dec 2026; counterexample to Invariant Subspace Problem on separable $\ell^2$; Lean `v4.34.1`, Tier 1) — functional analysis / operator theory.

---

## Summary Transfer Matrix Against Bottlenecks (B1)–(B4)

| Repo / Artifact | Lab & Date | Tier | (B1) Untrunc. Vojta $\overline{\mathcal M}_{0,7/8}$ | (B2) Arith. BMY $C_S/\mathcal X$ | (B3) $H_\Sigma/\log w \to \infty$ or $k^3$ | (B4) Ultra-Smooth $P^+ \le (\log R)^{O(1)}$ | Actionable Takeaway |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `formal-papers` + `PaperLib` | DeepMind (Dec 2026) | Tier 3 | No | No | No | No | Existing-literature corpus; audit `@[megatheorem]` & statements before reusing any Lean defs |
| `TauCeti` (dep of `PaperLib`) | Lean FRO / Mathlib | Tier 1 (merged) / WIP | No (Subspace WIP) | No (Arakelov 0/6) | No | No | Completed Mertens product / Dirichlet-series Lean infra only |
| `superhuman/cohen_lenstra` (Pagano) | DeepMind (Dec 3, 2026) | Tier 4 | No | No | No | No | Average over quadratic discriminants; decouples from fixed $\mathbb Q(i)$ worst-case $R$ |
| `alphaproof-nexus-results` | DeepMind (*Science* Oct 2026) | Tier 1/2 | No | No | No | No | 9 Erdős / 44 OEIS solutions unrelated to circle arcs |
| `formal-conjectures` | DeepMind (2026) | Tier 1 (stmts) | Issue #1765 only | No | No | No | Open statement benchmark only (`GaussCircleProblem.lean`, Bombieri–Lang issue) |
| `formal-math/zeta23` (Alpöge–Furman) | Anthropic (Aug 2026) | Tier 1 | No | No | No | Low-prior check | Result decoupled (Round 1 GRH proof); `@theta-transfer` may test rank–trace + Sylvester inertia on indefinite phase forms; verified Lean Montgomery–Vaughan |
| `formal-math/lattices` (4 papers) | Anthropic (Nov 30, 2026) | Tier 1 | No | No | No | No | High-rank quantum SVP/LWE discrete Gaussians; Poisson/Fourier already blocked on 2D circle arcs |
| `3sum-apsp`, `eth`, `vp-vnp`, `isp-hilbert-spaces` | Anthropic (Oct–Dec 2026) | Tier 1 | No | No | No | No | Out of domain (complexity & operator theory) |
