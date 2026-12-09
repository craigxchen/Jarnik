# Bridge Audit: Alpöge's December 2026 Lean 4 `VojtaConjecture` and `BogomolovMiyaokaYau` Statements Imply Uniform $R^{1/2}$ Circle-Arc Bounds in $\mathbb{Z}[i]$

**Date:** 2026-12-08  
**Branch:** `agent/uniform-gcd-formalization`  
**Source Inspected:** `statements_only.tar.gz` (41 Lean 4 statement files, 7,424 lines, released December 7, 2026 by Levent Alpöge and collaborator at `alpo.ge`).

> **Verification Status Caveat:** Every file in `statements_only.tar.gz` currently concludes with `theorem statement : Statement := sorry`; the actual proof scripts have not yet been released or independently verified by the Lean kernel or mathematical community. Accordingly, the implications below are **conditional** on the stated theorems in `VojtaConjecture.lean` and `BogomolovMiyaokaYau.lean`. What this note certifies is an **exact type-level and mathematical match**—with zero hidden dimension restrictions, zero special-set loopholes, and zero normalization mismatches—between those exact Lean statements and our verified reductions in [VojtaContradictionFramework.lean](../GaussianChain/VojtaContradictionFramework.lean), [vojta_contradiction_framework_zi.md](vojta_contradiction_framework_zi.md), [zi_untruncated_vojta_and_superlog_attacks.md](zi_untruncated_vojta_and_superlog_attacks.md), [novel_attack_unitary_vojta_torelli.md](novel_attack_unitary_vojta_torelli.md), and [theta_lift_circle_arc_investigation.md](theta_lift_circle_arc_investigation.md).

---

## 1. Main Conditional Bridge Theorem

Let $M(C)$ denote the supremum over all $R \ge 1$ and all arcs $I$ of length at most $C\sqrt{R}$ on $x^2 + y^2 = R^2$ of $\#(I \cap \mathbb{Z}^2)$.

**Theorem (Two Independent Bridges from `statements_only.tar.gz` to $M(C) = O_C(1)$).**
1. **Via `VojtaConjecture.Statement`:** Either conjunct (`Arithmetic.TowerBounds.vojtaExplicit` or `Arithmetic.TowerBounds.vojtaBothDegrees`) of `VojtaConjecture.Statement` implies $M(C) < \infty$ for every $C > 0$ (and `vojtaExplicit` yields an **effective** bound via our explicit Schwartz–Zippel escape threshold $M > k - 1 + 2d(Z)$).
2. **Via `BogomolovMiyaokaYau.Statement`:** `Arithmetic.Parshin.SchemeSetting.ComputableBounds` (already at base field $F = \mathbb{Q}$, $d = 1$, genus $g = 7$, $m = 16$) implies $M(C) < \infty$ for every $C > 0$ with a computable effective threshold.

Neither implication was established in Cilleruelo–Granville (2007), which deduced uniform bounds from Bombieri–Lang only for *algebraic* configurations (such as squares in arithmetic progressions) rather than archimedean short circle arcs (see Section 4).

---

## 2. Exact Type-Level Audit of `VojtaConjecture.lean`

### 2.1 Arbitrary Dimension Coverage (`threeFold` Is a Tower Function, Not $\dim V = 3$)

In `VojtaConjecture.lean` (lines 12–14, 252, 262):
```lean
def tower : ℕ → ℕ → ℕ
  | 0, x => x
  | h + 1, x => 2 ^ tower h x

def fiveExponentials (b : ℕ) : ℕ := AbcStatement.tower 5 (10 ^ 16 * (b + 1) ^ 5)
def threeFold (b j : ℕ) : ℕ := AbcStatement.tower 3 ((j + 2) ^ 2 ^ (2 * 10 ^ 15 * (b + 1) ^ 5))
```
Thus `fiveExponentials` and `threeFold` are explicit exponential-tower growth functions for the atlas/degree bounds, **not** restrictions on $\dim V$. Both `VojtaExplicitWith` (lines 334–345) and `VojtaBothDegrees` (lines 347–359) quantify universally over:
```lean
∀ (k : Type) [Field k] [NumberField k] (V : Variety k) (K D A : V.Divisor),
  K.IsCanonical → D.IsNormalCrossings → A.IsBig → ...
```
where `V : Variety k` (lines 99–108) is any integral, proper, smooth scheme over `Spec k` of **arbitrary** relative dimension `V.dim : ℕ`. This covers all three of our fixed moduli targets:
- $\overline{\mathcal{M}}_{0,7}^\sigma / \mathbb{Q}$ ($\dim = 4$, unitary quadratic twist, [novel_attack_unitary_vojta_torelli.md](novel_attack_unitary_vojta_torelli.md) Thm 2),
- $\overline{\mathcal{M}}_{0,7} / \mathbb{Q}(i)$ ($\dim = 4$, $k = 5$ circle points + $I_\pm$, [vojta_contradiction_framework_zi.md](vojta_contradiction_framework_zi.md) Thm B),
- $\overline{\mathcal{M}}_{0,8} / \mathbb{Q}$ ($\dim = 5$, $k = 8$ circle points symmetrically, [vojta_contradiction_framework_zi.md](vojta_contradiction_framework_zi.md) Thm A).

### 2.2 Exact Match of `Inequality` and Normalization

In `VojtaConjecture.lean` (lines 182, 186, 322–325):
```lean
def LocalHeight.height : ℝ := (∑ᶠ w, l F P w) / finrank k F
def LocalHeight.truncatedCount : ℝ :=
  (∑ᶠ (w : Place F) (_ : ∀ v ∈ S, ¬ w.LiesOver v), min (l F P w) w.logNorm) / finrank k F

def Inequality (lK lD lA : V.LocalHeight) (S : Finset (Place k)) (ε : ℝ) {F : Type}
    [Field F] [NumberField F] [Algebra k F] (P : V.Point F) (err : ℝ) : Prop :=
  lK.height P / finrank ℚ k + lD.height P / finrank ℚ k ≤
    lD.truncatedCount P S / finrank ℚ k + ε * (lA.height P / finrank ℚ k) + err
```
Dividing `LocalHeight.height` by `finrank ℚ k` yields total normalization by `[F : k] * [k : ℚ] = [F : ℚ]`, matching our exact normalized Weil height $h_{K+\Delta}(P)$ and truncated counting function $N^{(1)}(\Delta, P)$ outside $S$.

### 2.3 Closing $M(C) = O_C(1)$ via `VojtaBothDegrees` and `vojtaExplicit`

1. **Via `VojtaBothDegrees` (lines 347–354):** Instantiate with:
   - $(k, V) = (\mathbb{Q}, \overline{\mathcal{M}}_{0,8})$ ($k_{\mathrm{pts}} = 8$, margin $+\frac{5}{64}W$), or $(\mathbb{Q}, \overline{\mathcal{M}}_{0,7}^\sigma)$ ($k_{\mathrm{pts}} = 5$, margin $+\frac{1}{16}W$), or $(\mathbb{Q}(i), \overline{\mathcal{M}}_{0,7})$ ($k_{\mathrm{pts}} = 5$, margin $+\frac{1}{16}W$);
   - $K$ canonical, $D = \Delta$ (smooth normal-crossings boundary divisor), $A = K + \Delta$ (ample, hence big by Knudsen's formula), $S = \{\infty\}$, $\varepsilon = \frac{1}{32}$, and degree bound $r = 1$ (so $F = k$ is fixed).
   - The first conjunct of `VojtaBothDegrees` yields a **proper closed subset** `Z : Closeds V.X` (`Z ≠ ⊤`) and a **fixed constant** `C : ℝ` such that every $k$-rational point $P \in (V \setminus Z)(k)$ satisfies
     $$h_{K+\Delta}(P) \;\le\; N^{(1)}(\Delta, P) + \frac{1}{32} h_{K+\Delta}(P) + \operatorname{logRoot}(k) + C.$$
   - Because $\mathcal{M}_{0,m} \subset \mathbb{A}^{m-3}_k$ is dense open, $Z \cap \mathcal{M}_{0,m} \subseteq V(p)$ for a nonzero polynomial $p$ of fixed total degree $d(Z)$. Our Lean-verified `tower_schwartz_zippel` and `uniform_escape` in [VojtaContradictionFramework.lean](../GaussianChain/VojtaContradictionFramework.lean) guarantee a good tuple $\mathbf{z} \in \mathcal{G}_{1/2}$ with $\Phi(\mathbf{z}) \notin V(p)$ whenever $M > k_{\mathrm{pts}} - 1 + 2d(Z)$, triggering `theoremA` / `theoremB` to derive a contradiction from $M_n \to \infty$.
   - Note that we do **not** even require truncation $N^{(1)}$: our constant-1 local dual-tree bound (Lemma A.1 of [zi_untruncated_vojta_and_superlog_attacks.md](zi_untruncated_vojta_and_superlog_attacks.md)) bounds the untruncated counting function $N(\Delta, P) \ge N^{(1)}(\Delta, P)$ by the exact same $(1 - 2^{1-k} + o(1))W + H_\Sigma$.

2. **Via `vojtaExplicit` (lines 334–345) — Effective $M(C)$:**
   For any explicit atlas `Δ : Data K D A g` of $\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$ (or $\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$) and $\varepsilon = \frac{1}{32}$, `vojtaExplicit` gives an explicit modulus $N$ and an explicit exceptional locus `Δ.exceptional e` with $e = \max(\mathrm{fiveExponentials}(g), \mathrm{threeFold}(g + [k:\mathbb{Q}], 32))$, cut out by the finite set of nonzero integer polynomials `H : MvPolynomial (Fin V.dim) ℤ` satisfying `Bounded e H` (`totalDegree ≤ e` and $\ell_1$-coefficient norm $\le 2^e$). Summing our Schwartz–Zippel union bound over this finite set of hypersurfaces yields an explicit, effective upper bound on $M(C)$.

---

## 3. Exact Bridge via `BogomolovMiyaokaYau.lean` (Sharpened to Genus $g = 7$)

In `BogomolovMiyaokaYau.lean` (lines 280–288, 313–314), `ComputableBounds` asserts a computable function `A : ℕ × ℕ × ℕ → ℕ` such that for every smooth curve `C` of genus $g \ge 2$ over a number field $F$ with $[F:\mathbb{Q}] \le d$, and any base change `C'` over $E/F$ admitting a stable model $\mathcal{X} \to \operatorname{Spec} \mathcal{O}_E$:
$$\kappa \;\le\; (2g - 2 + \varepsilon)\,\Delta \;+\; (1 + \varepsilon)\sum_l \min(2g - 2,\; 3\nu(C, l))\, N(l) \;+\; A(g, d, n),$$
where $\kappa = \omega_{\mathcal{X}/\mathcal{O}_E}^2 / [E:F]$, $N(l) = \log N_{F/\mathbb{Q}}(l)$, $\nu(C, l)$ is the minimal number of nodes in the geometric special fiber over $l$, and crucially:
$$\Delta \;=\; \log|\operatorname{discr} F|$$
is the discriminant of the **base field $F$**, *not* the semistable extension $E$!

**Application to our hyperelliptic curve $C_S$ ([theta_lift_circle_arc_investigation.md](theta_lift_circle_arc_investigation.md), Theorem 3.2):**
- $C_S : y^2 = \prod_{i=1}^{2g+2}(u - \tilde{Q}_i)$ is defined over **$F = \mathbb{Q}$** ($d = 1$), so **$\Delta = \log|\operatorname{discr} \mathbb{Q}| = 0$** identically!
- Passing to the quadratic semistable extension $E = \mathbb{Q}(\sqrt{D_{\mathrm{odd}}})$ incurs **zero base-change discriminant penalty** in `BoundsWith` (whereas our Round 2 formulation over $\mathcal{O}_E$ had to pay $+2(g-1)d_E = \frac{g-1}{2}W$, pushing the threshold up to $g = 19$).
- Comparing our audited invariants from Theorem 3.2:
  $$\kappa \;=\; \omega^2(C_S) \;=\; \frac{3g - 5}{4} W + o(W), \qquad \sum_l 3\nu(C_S, l)\,N(l) \;\le\; 3\delta_{\mathrm{geom}}(C_S) \;=\; \frac{15}{4} W + o(W).$$
  The inequality $\frac{3g - 5}{4} > \frac{15}{4}$ already holds at **$g = 7$** ($m = 16$ non-anchor rows, $\kappa = 4W + o(W)$ vs. RHS $\le \frac{15}{4}W + o(W)$, margin $+\frac{1}{4}W$), immediately contradicting `BoundsWith 7 1 ε (A(7, 1, n))` for $\varepsilon = \frac{1}{32}$ as $M \to \infty$!

---

## 4. Why `UniformBombieriLang.lean` Alone Does *Not* Directly Apply

In contrast to `VojtaConjecture.lean` and `BogomolovMiyaokaYau.lean`, ordinary projective Bombieri–Lang (`UniformBombieriLang.lean`, no boundary divisor $\Delta$) does **not** directly imply $M(C) = O_C(1)$ for short circle arcs:
- In Cilleruelo–Granville (2007), Bombieri–Lang (via Caporaso–Harris–Mazur) implies uniform bounds for **squares in arithmetic progressions** and related *algebraic* configurations that cut out varieties of general type.
- For short circle arcs, the condition $|z_i - z_j| \le C\sqrt{R}$ is **archimedean**, not algebraic. The natural moduli spaces $\overline{\mathcal{M}}_{0,m}$, the hyperelliptic locus $\mathcal{H}_g$, and the Kummer locus $\mathcal{K}_m$ are all **unirational** (rational points are Zariski-dense).
- Consequently, capturing the archimedean short-arc condition genuinely requires **log-general-type / height-vs-conductor** inequalities—precisely the content of `VojtaConjecture.lean` and `BogomolovMiyaokaYau.lean`.
