import Mathlib
import GaussianChain.ModPrimeCollision

/-!
# Planar lattice rank, hyperbola cofactors, and the congruence-lattice obstruction

This file formalizes three self-contained unconditional results from the swarm notes.

## Part 1. Non-arithmetic planar lattices
Source: `docs/alternative_lattices_analysis.md`, Theorems 1 and 2.

Throughout, `Q(x, y) = a x² + b x y + c y²` with real coefficients (`qform a b c`).

* `rank3_eq_or_eq_neg`, `rank3_card_le_two` (Theorem 1). Suppose `a, b, c` have no nontrivial
  integer relation (`NoIntRelation`). By `noIntRelation_of_linearIndependent` this follows from
  `ℚ`-linear independence of `![a, b, c]`. Then two integer vectors with the same value of `Q`
  agree up to sign, so every level set `Q = R2` contains at most two integer points.
* `drel_pos` (Theorem 2(1)). If `Q` is positive definite (`0 < a`, `0 < 4ac - b²`) and
  `α a + β b + γ c = 0` is a nonzero integer relation, then `0 < β² - α γ`.
* `rank2_card_le_four` (Theorem 2(2)). If moreover `(α, β, γ)` generates every integer relation
  (`GeneratesRelations`), every level set contains at most four integer points.
* `rank2_card_le_two_of_not_isSquare` (Theorem 2(3), Subcase 2a). If `(α, β, γ)` generates every
  integer relation and `β² - α γ` is not a perfect square, every level set contains at most two
  integer points.
* Non-vacuity and sharpness:
  * `noIntRelation_one_sqrt_two_sqrt_three` and `example_rank3_card_le_two` treat the rank-3
    form `x² + √2 xy + √3 y²`.
  * `example_rank2_nonsquare_hyps` and `example_rank2_nonsquare_card_le_two` treat
    `2x² + √2 xy + y²`, which has relation `(1, 0, -2)` and discriminant `2`.
  * `example_rank2_square_hyps` and `example_rank2_square_card_le_four` instantiate Theorem 2(2)
    for `x² + √2 y²`, and `example_rank2_four_points` gives four integer points on
    `x² + √2 y² = 1 + √2`. So the bound `4` is attained.

## Part 2. Hyperbola cofactors
Source: `docs/hyperbola_divisors_and_multiprime_barriers.md`, Theorem 1.

* `cofactor d d' = (d' - d) / gcd(d, d')`, with `cofactor_mul_gcd`, the exact identity
  `cofactor_sq_mul_gcd_sq : c² · gcd² = (d' - d)²`, and `cofactor_ne_zero`.
* `prime_pow_dvd_cofactor`: if `d = p^s u`, `d' = p^s u'`, `p ∤ u`, and `u ≡ u' (mod p^k)`,
  then `p^k ∣ cofactor d d'`.
* `bucketKey` maps `d_i = p^{a_i} u_i` to `(a_i, u_i mod p) ∈ Fin (e+1) × (ZMod p)ˣ`. By
  `card_bucket` there are exactly `(e+1)(p-1)` buckets.
  * `dvd_cofactor_of_bucket_eq`: two points in the same bucket have `p ∣ c_ij`.
  * `bucket_collision_lower_bound`: for injective `d`, at least `M² / ((e+1)(p-1)) - M`
    off-diagonal ordered pairs `(i, j)` (`i ≠ j`) have `c_ij ≠ 0` and `p ∣ c_ij`.
  * `exists_dvd_cofactor_of_card_lt`: pigeonhole gives an off-diagonal pair with
    `0 ≠ c_ij` and `p ∣ c_ij`.
* `exists_bucket_decomposition`, `exists_int_bucket_decomposition`: every divisor of `N ≠ 0` is
  `p^a u` with `p ∤ u` and `a ≤ v_p(N)`. So the bucket hypotheses hold for divisors of `N`.

## Part 3. Univariate congruence-lattice obstruction
Source: `docs/theta_lift_circle_arc_investigation.md`, Theorem 3.1.

* `quad_barrier_int`, `quad_barrier_int_eq_iff`: `k(k+1) - 2rk ≥ -r(r-1)` over `ℤ`, with
  equality iff `k ∈ {r - 1, r}`.
* `perT_identity` writes the per-subset slack as an explicit sum of three nonnegative terms.
  `perT_bound_int` uses it to prove `2(m-1)(D+1) r (k-s) ≤ m(m-1) k(k+1) + (D-2s)(D+1) r(r-1)`
  for every integer `k`, every `m ≥ 2`, `1 ≤ r ≤ m - 1`, `D ≥ 0` and `s = ⌊D/m⌋`.
* `sum_card_mul_pred_properSubsets`: `∑_{∅ ≠ T ⊊ [m]} |T|(|T|-1) = m(m-1)(2^{m-2} - 1)`.
* `floor_le_ceiling` (Theorem 3.1): `Floor ≤ Ceiling` for every `m ≥ 2`, every `D ≥ 0` with
  `s = D / m`, and every family of vanishing orders `k_T ∈ ℕ`. The prose assumes `m ≥ 3` and
  `k_T ≤ D`; neither restriction is needed here.

The per-subset certificate in `perT_identity` replaces the four-case analysis of the prose
proof with one uniform argument.

## Not formalized here

* Theorem 2(3), Subcase 2b, beyond the four-point example: the reflection `τ` and the
  sublattice `Λ_sym`.
* The open-semicircle and short-arc corollaries of Theorems 1 and 2.
* The duality identity `c_ij = (N/d_i - N/d_j) / gcd(N/d_i, N/d_j)` of Theorem 1(1).
* The all-prime cofactor inequality (1.2), which sums the bucket bound over primes and prime
  powers.
* The Minkowski/Bost slope bookkeeping that turns Theorem 3.1 into a statement about short
  polynomials.

Every statement is fully proved, and no custom axioms are introduced.
-/

namespace GaussianChain
namespace LatticeRankAndHyperbola

open Finset

/-! ## Part 1. Non-arithmetic planar lattices -/

section Lattice

/-- `Q(x, y) = a x² + b x y + c y²` evaluated at an integer vector. -/
def qform (a b c : ℝ) (v : ℤ × ℤ) : ℝ :=
  a * (v.1 : ℝ) ^ 2 + b * ((v.1 : ℝ) * v.2) + c * (v.2 : ℝ) ^ 2

theorem qform_neg (a b c : ℝ) (v : ℤ × ℤ) : qform a b c (-v) = qform a b c v := by
  simp only [qform, Prod.fst_neg, Prod.snd_neg, Int.cast_neg]
  ring

/-- The difference of two values of `Q` is an integer combination of `a, b, c`. -/
theorem qform_sub (a b c : ℝ) (v w : ℤ × ℤ) :
    qform a b c v - qform a b c w =
      ((v.1 ^ 2 - w.1 ^ 2 : ℤ) : ℝ) * a + ((v.1 * v.2 - w.1 * w.2 : ℤ) : ℝ) * b +
        ((v.2 ^ 2 - w.2 ^ 2 : ℤ) : ℝ) * c := by
  simp only [qform]
  push_cast
  ring

/-- Two integer vectors with the same quadratic data `(x², xy, y²)` agree up to sign. -/
theorem eq_or_eq_neg_of_sqData {v w : ℤ × ℤ}
    (h1 : w.1 ^ 2 = v.1 ^ 2) (h2 : w.1 * w.2 = v.1 * v.2) (h3 : w.2 ^ 2 = v.2 ^ 2) :
    w = v ∨ w = -v := by
  obtain ⟨x, y⟩ := v
  obtain ⟨x', y'⟩ := w
  simp only at h1 h2 h3
  simp only [Prod.neg_mk, Prod.mk.injEq]
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp h1 with hx | hx
  · by_cases h0 : x = 0
    · have hx' : x' = 0 := by rw [hx, h0]
      rcases sq_eq_sq_iff_eq_or_eq_neg.mp h3 with hy | hy
      · exact Or.inl ⟨hx, hy⟩
      · exact Or.inr ⟨by rw [hx', h0, neg_zero], hy⟩
    · refine Or.inl ⟨hx, ?_⟩
      rw [hx] at h2
      exact mul_left_cancel₀ h0 h2
  · by_cases h0 : x = 0
    · have hx' : x' = 0 := by rw [hx, h0, neg_zero]
      rcases sq_eq_sq_iff_eq_or_eq_neg.mp h3 with hy | hy
      · exact Or.inl ⟨by rw [hx', h0], hy⟩
      · exact Or.inr ⟨hx, hy⟩
    · refine Or.inr ⟨hx, ?_⟩
      rw [hx] at h2
      have h2' : x * (-y') = x * y := by rw [← h2]; ring
      have := mul_left_cancel₀ h0 h2'
      linarith

/-- `a, b, c` have no nontrivial integer linear relation (`ℚ`-rank `3`). -/
def NoIntRelation (a b c : ℝ) : Prop :=
  ∀ p q r : ℤ, (p : ℝ) * a + q * b + r * c = 0 → p = 0 ∧ q = 0 ∧ r = 0

/-- `ℚ`-linear independence of `a, b, c` gives `NoIntRelation a b c`. -/
theorem noIntRelation_of_linearIndependent {a b c : ℝ}
    (h : LinearIndependent ℚ ![a, b, c]) : NoIntRelation a b c := by
  intro p q r hpqr
  have key := Fintype.linearIndependent_iff.mp h ![(p : ℚ), (q : ℚ), (r : ℚ)] (by
    simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, Rat.smul_def, Rat.cast_intCast]
    exact hpqr)
  refine ⟨?_, ?_, ?_⟩
  · simpa using key 0
  · simpa using key 1
  · simpa using key 2

/-- **Theorem 1 (pairs).** Without integer relations, equal values of `Q` force `w = ± v`. -/
theorem rank3_eq_or_eq_neg {a b c : ℝ} (hind : NoIntRelation a b c) {v w : ℤ × ℤ}
    (h : qform a b c v = qform a b c w) : w = v ∨ w = -v := by
  have h0 := qform_sub a b c v w
  rw [h, sub_self] at h0
  obtain ⟨h1, h2, h3⟩ := hind _ _ _ h0.symm
  exact eq_or_eq_neg_of_sqData (by linarith) (by linarith) (by linarith)

/-- **Theorem 1.** For a form of `ℚ`-rank `3`, each level set has at most two integer points. -/
theorem rank3_card_le_two {a b c : ℝ} (hind : NoIntRelation a b c) (R2 : ℝ)
    (s : Finset (ℤ × ℤ)) (hs : ∀ v ∈ s, qform a b c v = R2) : s.card ≤ 2 := by
  classical
  rcases s.eq_empty_or_nonempty with rfl | ⟨v₀, hv₀⟩
  · simp
  · have hsub : s ⊆ {v₀, -v₀} := by
      intro w hw
      rcases rank3_eq_or_eq_neg hind ((hs v₀ hv₀).trans (hs w hw).symm) with h | h
      · simp [h]
      · simp [h]
    exact (card_le_card hsub).trans card_le_two

theorem c_pos_of_posDef {a b c : ℝ} (ha : 0 < a) (hd : 0 < 4 * a * c - b ^ 2) : 0 < c := by
  nlinarith [sq_nonneg b]

/-- A positive-definite form pairs strictly positively with a semidefinite relation matrix. -/
theorem rel_pos_of_semidef {a b c α β γ : ℝ} (ha : 0 < a) (hd : 0 < 4 * a * c - b ^ 2)
    (hα : 0 < α) (hsemi : β ^ 2 ≤ α * γ) : 0 < α * a + β * b + γ * c := by
  have hc := c_pos_of_posDef ha hd
  have key : 4 * a * α * (α * a + β * b + γ * c) =
      (2 * a * α + β * b) ^ 2 + β ^ 2 * (4 * a * c - b ^ 2) + 4 * a * c * (α * γ - β ^ 2) := by
    ring
  have h3 : 0 ≤ 4 * a * c * (α * γ - β ^ 2) := mul_nonneg (by positivity) (by linarith)
  have hpos : 0 < (2 * a * α + β * b) ^ 2 + β ^ 2 * (4 * a * c - b ^ 2) +
      4 * a * c * (α * γ - β ^ 2) := by
    by_cases hβ : β = 0
    · subst hβ
      have h2 : 0 < 2 * a * α := by positivity
      nlinarith [mul_pos h2 h2]
    · have : 0 < β ^ 2 * (4 * a * c - b ^ 2) := mul_pos (by positivity) hd
      nlinarith [sq_nonneg (2 * a * α + β * b)]
  have h4 : 0 < 4 * a * α := by positivity
  rw [← key] at hpos
  by_contra hcon
  push Not at hcon
  nlinarith

/-- **Theorem 2(1).** For positive-definite `Q` and a nonzero integer relation
`α a + β b + γ c = 0`, the relation discriminant `β² - α γ` is positive. -/
theorem drel_pos {a b c : ℝ} (ha : 0 < a) (hd : 0 < 4 * a * c - b ^ 2) {α β γ : ℤ}
    (hrel : (α : ℝ) * a + β * b + γ * c = 0) (hne : ¬ (α = 0 ∧ β = 0 ∧ γ = 0)) :
    0 < β ^ 2 - α * γ := by
  by_contra hcon
  push Not at hcon
  have hsemiZ : β ^ 2 ≤ α * γ := by linarith
  have hsemi : (β : ℝ) ^ 2 ≤ (α : ℝ) * γ := by exact_mod_cast hsemiZ
  rcases lt_trichotomy α 0 with hα | hα | hα
  · have hα' : (0 : ℝ) < -(α : ℝ) := by
      have : (α : ℝ) < 0 := by exact_mod_cast hα
      linarith
    have h := rel_pos_of_semidef (β := -(β : ℝ)) (γ := -(γ : ℝ)) ha hd hα' (by linarith)
    linarith
  · subst hα
    have hβ2 : β ^ 2 = 0 := by nlinarith [sq_nonneg β]
    have hβ : β = 0 := (pow_eq_zero_iff two_ne_zero).mp hβ2
    subst hβ
    have hγ : γ ≠ 0 := fun hγ => hne ⟨rfl, rfl, hγ⟩
    have hc := c_pos_of_posDef ha hd
    have hγc : (γ : ℝ) * c = 0 := by simpa using hrel
    rcases mul_eq_zero.mp hγc with h | h
    · exact hγ (by exact_mod_cast h)
    · linarith
  · have h := rel_pos_of_semidef ha hd (by exact_mod_cast hα) hsemi
    linarith

/-- `(α, β, γ)` generates all integer relations among `a, b, c`: every integer relation is a
rational multiple of it (`ℚ`-rank `2` when `(α, β, γ) ≠ 0`). -/
def GeneratesRelations (a b c : ℝ) (α β γ : ℤ) : Prop :=
  ∀ p q r : ℤ, (p : ℝ) * a + q * b + r * c = 0 →
    ∃ t : ℚ, (p : ℚ) = t * α ∧ (q : ℚ) = t * β ∧ (r : ℚ) = t * γ

/-- Two points of one level set differ in quadratic data by a rational multiple of `(α, β, γ)`. -/
theorem rank2_param {a b c : ℝ} {α β γ : ℤ} (hgen : GeneratesRelations a b c α β γ)
    {v w : ℤ × ℤ} (h : qform a b c v = qform a b c w) :
    ∃ t : ℚ, (v.1 : ℚ) ^ 2 - (w.1 : ℚ) ^ 2 = t * α ∧
      (v.1 : ℚ) * v.2 - (w.1 : ℚ) * w.2 = t * β ∧
      (v.2 : ℚ) ^ 2 - (w.2 : ℚ) ^ 2 = t * γ := by
  have h0 := qform_sub a b c v w
  rw [h, sub_self] at h0
  obtain ⟨t, h1, h2, h3⟩ := hgen _ _ _ h0.symm
  push_cast at h1 h2 h3
  exact ⟨t, h1, h2, h3⟩

/-- The point `(x², xy, y²)` lies on the cone `XZ = Y²`; along the relation line this is a
quadratic equation in the parameter `t`, with roots `t = 0` and one other value. -/
theorem cone_quadratic {x₀ y₀ x y α β γ t : ℚ}
    (h1 : x₀ ^ 2 - x ^ 2 = t * α) (h2 : x₀ * y₀ - x * y = t * β)
    (h3 : y₀ ^ 2 - y ^ 2 = t * γ) :
    t * (t * (α * γ - β ^ 2) - (α * y₀ ^ 2 - 2 * β * x₀ * y₀ + γ * x₀ ^ 2)) = 0 := by
  linear_combination y ^ 2 * h1 + (t * β - x₀ * y₀ - x * y) * h2 + (x₀ ^ 2 - t * α) * h3

/-- Discriminant identity: `t² (β² - α γ) = det(v₀, v)²`. -/
theorem disc_identity {x₀ y₀ x y α β γ t : ℚ}
    (h1 : x₀ ^ 2 - x ^ 2 = t * α) (h2 : x₀ * y₀ - x * y = t * β)
    (h3 : y₀ ^ 2 - y ^ 2 = t * γ) :
    t ^ 2 * (β ^ 2 - α * γ) = (x₀ * y - x * y₀) ^ 2 := by
  linear_combination (y₀ ^ 2 - y ^ 2) * h1 - (t * β + (x₀ * y₀ - x * y)) * h2 + (t * α) * h3

/-- Equal parameters along the relation line force equal vectors up to sign. -/
theorem sqData_eq_of_same_param {v w w' : ℤ × ℤ} {α β γ t : ℚ}
    (h1 : (v.1 : ℚ) ^ 2 - (w.1 : ℚ) ^ 2 = t * α)
    (h2 : (v.1 : ℚ) * v.2 - (w.1 : ℚ) * w.2 = t * β)
    (h3 : (v.2 : ℚ) ^ 2 - (w.2 : ℚ) ^ 2 = t * γ)
    (h1' : (v.1 : ℚ) ^ 2 - (w'.1 : ℚ) ^ 2 = t * α)
    (h2' : (v.1 : ℚ) * v.2 - (w'.1 : ℚ) * w'.2 = t * β)
    (h3' : (v.2 : ℚ) ^ 2 - (w'.2 : ℚ) ^ 2 = t * γ) : w' = w ∨ w' = -w := by
  apply eq_or_eq_neg_of_sqData
  · have : ((w'.1 ^ 2 : ℤ) : ℚ) = ((w.1 ^ 2 : ℤ) : ℚ) := by push_cast; linarith
    exact_mod_cast this
  · have : ((w'.1 * w'.2 : ℤ) : ℚ) = ((w.1 * w.2 : ℤ) : ℚ) := by push_cast; linarith
    exact_mod_cast this
  · have : ((w'.2 ^ 2 : ℤ) : ℚ) = ((w.2 ^ 2 : ℤ) : ℚ) := by push_cast; linarith
    exact_mod_cast this

/-- **Theorem 2(2).** For positive-definite `Q` of `ℚ`-rank `2`, each level set has at most four
integer points (at most two antipodal pairs). -/
theorem rank2_card_le_four {a b c : ℝ} (ha : 0 < a) (hd : 0 < 4 * a * c - b ^ 2) {α β γ : ℤ}
    (hrel : (α : ℝ) * a + β * b + γ * c = 0) (hne : ¬ (α = 0 ∧ β = 0 ∧ γ = 0))
    (hgen : GeneratesRelations a b c α β γ) (R2 : ℝ)
    (s : Finset (ℤ × ℤ)) (hs : ∀ v ∈ s, qform a b c v = R2) : s.card ≤ 4 := by
  classical
  rcases s.eq_empty_or_nonempty with rfl | ⟨v₀, hv₀⟩
  · simp
  have hE : ((α : ℚ) * γ - (β : ℚ) ^ 2) ≠ 0 := by
    have h := drel_pos ha hd hrel hne
    have h' : (0 : ℚ) < (β : ℚ) ^ 2 - α * γ := by exact_mod_cast h
    intro h0
    linarith
  have triv1 : (v₀.1 : ℚ) ^ 2 - (v₀.1 : ℚ) ^ 2 = 0 * (α : ℚ) := by ring
  have triv2 : (v₀.1 : ℚ) * v₀.2 - (v₀.1 : ℚ) * v₀.2 = 0 * (β : ℚ) := by ring
  have triv3 : (v₀.2 : ℚ) ^ 2 - (v₀.2 : ℚ) ^ 2 = 0 * (γ : ℚ) := by ring
  by_cases hall : ∀ v ∈ s, v = v₀ ∨ v = -v₀
  · have hsub : s ⊆ {v₀, -v₀} := by
      intro v hv
      rcases hall v hv with h | h
      · simp [h]
      · simp [h]
    exact (card_le_card hsub).trans (card_le_two.trans (by norm_num))
  push Not at hall
  obtain ⟨v₁, hv₁, hv₁0, hv₁1⟩ := hall
  obtain ⟨t₁, g1, g2, g3⟩ := rank2_param hgen ((hs v₀ hv₀).trans (hs v₁ hv₁).symm)
  have ht₁ : t₁ ≠ 0 := by
    intro h0
    rw [h0] at g1 g2 g3
    rcases sqData_eq_of_same_param triv1 triv2 triv3 g1 g2 g3 with h | h
    · exact hv₁0 h
    · exact hv₁1 h
  have hK₁ := (mul_eq_zero.mp (cone_quadratic g1 g2 g3)).resolve_left ht₁
  have hsub : s ⊆ {v₀, -v₀, v₁, -v₁} := by
    intro v hv
    obtain ⟨t, f1, f2, f3⟩ := rank2_param hgen ((hs v₀ hv₀).trans (hs v hv).symm)
    rcases mul_eq_zero.mp (cone_quadratic f1 f2 f3) with h0 | hK
    · rw [h0] at f1 f2 f3
      rcases sqData_eq_of_same_param triv1 triv2 triv3 f1 f2 f3 with h | h
      · simp [h]
      · simp [h]
    · have htt : t = t₁ := by
        have : t * ((α : ℚ) * γ - (β : ℚ) ^ 2) = t₁ * ((α : ℚ) * γ - (β : ℚ) ^ 2) := by
          linarith
        exact mul_right_cancel₀ hE this
      rw [htt] at f1 f2 f3
      rcases sqData_eq_of_same_param g1 g2 g3 f1 f2 f3 with h | h
      · simp [h]
      · simp [h]
  exact (card_le_card hsub).trans card_le_four

/-- **Theorem 2(3), Subcase 2a.** If `(α, β, γ)` generates every integer relation and the
relation discriminant `β² - α γ` is not a perfect square, each level set has at most two integer
points. -/
theorem rank2_card_le_two_of_not_isSquare {a b c : ℝ} {α β γ : ℤ}
    (hgen : GeneratesRelations a b c α β γ) (hns : ¬ IsSquare (β ^ 2 - α * γ)) (R2 : ℝ)
    (s : Finset (ℤ × ℤ)) (hs : ∀ v ∈ s, qform a b c v = R2) : s.card ≤ 2 := by
  classical
  rcases s.eq_empty_or_nonempty with rfl | ⟨v₀, hv₀⟩
  · simp
  have triv1 : (v₀.1 : ℚ) ^ 2 - (v₀.1 : ℚ) ^ 2 = 0 * (α : ℚ) := by ring
  have triv2 : (v₀.1 : ℚ) * v₀.2 - (v₀.1 : ℚ) * v₀.2 = 0 * (β : ℚ) := by ring
  have triv3 : (v₀.2 : ℚ) ^ 2 - (v₀.2 : ℚ) ^ 2 = 0 * (γ : ℚ) := by ring
  have hsub : s ⊆ {v₀, -v₀} := by
    intro v hv
    obtain ⟨t, f1, f2, f3⟩ := rank2_param hgen ((hs v₀ hv₀).trans (hs v hv).symm)
    by_cases ht : t = 0
    · rw [ht] at f1 f2 f3
      rcases sqData_eq_of_same_param triv1 triv2 triv3 f1 f2 f3 with h | h
      · simp [h]
      · simp [h]
    · exfalso
      apply hns
      have hdisc := disc_identity f1 f2 f3
      have hsq : IsSquare (((β ^ 2 - α * γ : ℤ)) : ℚ) := by
        refine ⟨((v₀.1 : ℚ) * v.2 - (v.1 : ℚ) * v₀.2) / t, ?_⟩
        push_cast
        rw [div_mul_div_comm, eq_div_iff (mul_ne_zero ht ht)]
        linear_combination hdisc
      exact Rat.isSquare_intCast_iff.mp hsq
  exact (card_le_card hsub).trans card_le_two

/-! ### Non-vacuity and sharpness examples -/

theorem sqrt_two_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)

/-- `1, √2, √3` have no nontrivial integer relation. -/
theorem noIntRelation_one_sqrt_two_sqrt_three :
    NoIntRelation 1 (Real.sqrt 2) (Real.sqrt 3) := by
  intro p q r h
  have h2 : Real.sqrt 2 ^ 2 = 2 := sqrt_two_sq
  have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h6 : Real.sqrt 2 * Real.sqrt 3 = Real.sqrt 6 := by
    rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
    norm_num
  have irr2 : Irrational (Real.sqrt 2) := irrational_sqrt_two
  have irr3 : Irrational (Real.sqrt 3) := by
    simpa using Nat.prime_three.irrational_sqrt
  have irr6 : Irrational (Real.sqrt 6) := by
    have hns : ¬ IsSquare (6 : ℕ) := by
      rintro ⟨x, hx⟩
      have hx2 : x ≤ 2 := by nlinarith
      interval_cases x <;> omega
    simpa using irrational_sqrt_natCast_iff.mpr hns
  have hs2 : Real.sqrt 2 ≠ 0 := by positivity
  -- Step 1: `p q = 0`, by squaring `p + q √2 = - r √3`.
  have hpq : p * q = 0 := by
    by_contra hpq
    have hpq' : (2 * p * q : ℝ) ≠ 0 := by
      have : (p : ℝ) * q ≠ 0 := by exact_mod_cast hpq
      intro h0
      apply this
      linarith
    have e : (p : ℝ) + q * Real.sqrt 2 = -(r * Real.sqrt 3) := by linarith
    have hsq : ((p : ℝ) + q * Real.sqrt 2) ^ 2 = 3 * (r : ℝ) ^ 2 := by
      rw [e]
      linear_combination (r : ℝ) ^ 2 * h3
    have hsq' : (p : ℝ) ^ 2 + 2 * p * q * Real.sqrt 2 + 2 * q ^ 2 = 3 * r ^ 2 := by
      linear_combination hsq - (q : ℝ) ^ 2 * h2
    apply irr2.ne_rat ((3 * r ^ 2 - p ^ 2 - 2 * q ^ 2) / (2 * p * q))
    push_cast
    rw [eq_div_iff hpq']
    linarith
  rcases mul_eq_zero.mp hpq with hp | hq
  · -- Step 2a: `p = 0`, then `2 q + r √6 = 0` forces `r = 0`.
    subst hp
    have h' : (q : ℝ) * Real.sqrt 2 + r * Real.sqrt 3 = 0 := by simpa using h
    have hr : r = 0 := by
      by_contra hr
      have hr' : (r : ℝ) ≠ 0 := by exact_mod_cast hr
      apply irr6.ne_rat (-2 * q / r)
      push_cast
      rw [eq_div_iff hr']
      linear_combination (Real.sqrt 2) * h' - (q : ℝ) * h2 - (r : ℝ) * h6
    subst hr
    have hq' : (q : ℝ) * Real.sqrt 2 = 0 := by simpa using h'
    have hq : q = 0 := by
      have : (q : ℝ) = 0 := (mul_eq_zero.mp hq').resolve_right hs2
      exact_mod_cast this
    exact ⟨rfl, hq, rfl⟩
  · -- Step 2b: `q = 0`, then `p + r √3 = 0` forces `r = 0`.
    subst hq
    have h' : (p : ℝ) + r * Real.sqrt 3 = 0 := by simpa using h
    have hr : r = 0 := by
      by_contra hr
      have hr' : (r : ℝ) ≠ 0 := by exact_mod_cast hr
      apply irr3.ne_rat (-p / r)
      push_cast
      rw [eq_div_iff hr']
      linarith
    subst hr
    have hp : p = 0 := by
      have : (p : ℝ) = 0 := by simpa using h'
      exact_mod_cast this
    exact ⟨hp, rfl, rfl⟩

/-- **Theorem 1, explicit instance.** Every level set of `x² + √2 xy + √3 y²` has at most two
integer points. -/
theorem example_rank3_card_le_two (R2 : ℝ) (s : Finset (ℤ × ℤ))
    (hs : ∀ v ∈ s, qform 1 (Real.sqrt 2) (Real.sqrt 3) v = R2) : s.card ≤ 2 :=
  rank3_card_le_two noIntRelation_one_sqrt_two_sqrt_three R2 s hs

/-- The relation `(1, 0, -2)` generates all integer relations among `2, √2, 1`. -/
theorem genRel_two_sqrt_two_one : GeneratesRelations 2 (Real.sqrt 2) 1 1 0 (-2) := by
  intro p q r h
  have hq : q = 0 := by
    by_contra hq
    have hq' : (q : ℝ) ≠ 0 := by exact_mod_cast hq
    apply irrational_sqrt_two.ne_rat (-(2 * p + r) / q)
    push_cast
    rw [eq_div_iff hq']
    linarith
  subst hq
  have hr : (r : ℝ) = -2 * p := by
    simp at h
    linarith
  have hr' : r = -2 * p := by exact_mod_cast hr
  refine ⟨p, by simp, by simp, ?_⟩
  rw [hr']
  push_cast
  ring

/-- `2x² + √2 xy + y²` satisfies every hypothesis of Theorem 2, with non-square discriminant
`β² - αγ = 2`. -/
theorem example_rank2_nonsquare_hyps :
    (0 : ℝ) < 2 ∧ (0 : ℝ) < 4 * 2 * 1 - Real.sqrt 2 ^ 2 ∧
      ((1 : ℤ) : ℝ) * 2 + ((0 : ℤ) : ℝ) * Real.sqrt 2 + ((-2 : ℤ) : ℝ) * 1 = 0 ∧
      ¬ ((1 : ℤ) = 0 ∧ (0 : ℤ) = 0 ∧ (-2 : ℤ) = 0) ∧
      GeneratesRelations 2 (Real.sqrt 2) 1 1 0 (-2) ∧
      (0 : ℤ) ^ 2 - 1 * (-2) = 2 ∧ ¬ IsSquare ((0 : ℤ) ^ 2 - 1 * (-2)) := by
  refine ⟨by norm_num, by rw [sqrt_two_sq]; norm_num, by push_cast; ring, by decide,
    genRel_two_sqrt_two_one, by norm_num, ?_⟩
  rintro ⟨d, hd⟩
  have hd2 : d * d = 2 := by linarith
  have hlo : -2 < d := by nlinarith
  have hhi : d < 2 := by nlinarith
  interval_cases d <;> omega

/-- **Theorem 2, Subcase 2a, explicit instance.** Every level set of `2x² + √2 xy + y²` has at
most two integer points. -/
theorem example_rank2_nonsquare_card_le_two (R2 : ℝ) (s : Finset (ℤ × ℤ))
    (hs : ∀ v ∈ s, qform 2 (Real.sqrt 2) 1 v = R2) : s.card ≤ 2 :=
  rank2_card_le_two_of_not_isSquare genRel_two_sqrt_two_one
    example_rank2_nonsquare_hyps.2.2.2.2.2.2 R2 s hs

/-- The relation `(0, 1, 0)` generates all integer relations among `1, 0, √2`. -/
theorem genRel_one_zero_sqrt_two : GeneratesRelations 1 0 (Real.sqrt 2) 0 1 0 := by
  intro p q r h
  have h' : (p : ℝ) + r * Real.sqrt 2 = 0 := by simpa using h
  have hr : r = 0 := by
    by_contra hr
    have hr' : (r : ℝ) ≠ 0 := by exact_mod_cast hr
    apply irrational_sqrt_two.ne_rat (-p / r)
    push_cast
    rw [eq_div_iff hr']
    linarith
  subst hr
  have hp : p = 0 := by
    have : (p : ℝ) = 0 := by simpa using h'
    exact_mod_cast this
  subst hp
  exact ⟨q, by simp, by simp, by simp⟩

/-- `x² + √2 y²` satisfies every hypothesis of Theorem 2(2) (square discriminant `1`). -/
theorem example_rank2_square_hyps :
    (0 : ℝ) < 1 ∧ (0 : ℝ) < 4 * 1 * Real.sqrt 2 - 0 ^ 2 ∧
      ((0 : ℤ) : ℝ) * 1 + ((1 : ℤ) : ℝ) * 0 + ((0 : ℤ) : ℝ) * Real.sqrt 2 = 0 ∧
      ¬ ((0 : ℤ) = 0 ∧ (1 : ℤ) = 0 ∧ (0 : ℤ) = 0) ∧
      GeneratesRelations 1 0 (Real.sqrt 2) 0 1 0 := by
  refine ⟨by norm_num, ?_, by simp, by decide, genRel_one_zero_sqrt_two⟩
  have : 0 < Real.sqrt 2 := by positivity
  linarith

/-- **Theorem 2(2), explicit instance.** Every level set of `x² + √2 y²` has at most four
integer points. -/
theorem example_rank2_square_card_le_four (R2 : ℝ) (s : Finset (ℤ × ℤ))
    (hs : ∀ v ∈ s, qform 1 0 (Real.sqrt 2) v = R2) : s.card ≤ 4 :=
  rank2_card_le_four example_rank2_square_hyps.1 example_rank2_square_hyps.2.1
    example_rank2_square_hyps.2.2.1 example_rank2_square_hyps.2.2.2.1
    example_rank2_square_hyps.2.2.2.2 R2 s hs

/-- **Sharpness of Theorem 2(2).** The level set `x² + √2 y² = 1 + √2` contains the four integer
points `(±1, ±1)`. -/
theorem example_rank2_four_points :
    ({(1, 1), (1, -1), (-1, -1), (-1, 1)} : Finset (ℤ × ℤ)).card = 4 ∧
      ∀ v ∈ ({(1, 1), (1, -1), (-1, -1), (-1, 1)} : Finset (ℤ × ℤ)),
        qform 1 0 (Real.sqrt 2) v = 1 + Real.sqrt 2 := by
  constructor
  · decide
  · intro v hv
    simp only [Finset.mem_insert, Finset.mem_singleton] at hv
    rcases hv with rfl | rfl | rfl | rfl <;> norm_num [qform]

end Lattice

/-! ## Part 2. Hyperbola cofactors -/

section Hyperbola

/-- The hyperbola cofactor `c(d, d') = (d' - d) / gcd(d, d')`. -/
def cofactor (d d' : ℤ) : ℤ := (d' - d) / (Int.gcd d d' : ℤ)

theorem gcd_dvd_sub_cofactor (d d' : ℤ) : (Int.gcd d d' : ℤ) ∣ d' - d :=
  dvd_sub (Int.gcd_dvd_right d d') (Int.gcd_dvd_left d d')

theorem cofactor_mul_gcd (d d' : ℤ) : cofactor d d' * (Int.gcd d d' : ℤ) = d' - d :=
  Int.ediv_mul_cancel (gcd_dvd_sub_cofactor d d')

/-- Exact identity `c² · gcd(d, d')² = (d' - d)²`. -/
theorem cofactor_sq_mul_gcd_sq (d d' : ℤ) :
    cofactor d d' ^ 2 * (Int.gcd d d' : ℤ) ^ 2 = (d' - d) ^ 2 := by
  rw [← mul_pow, cofactor_mul_gcd]

/-- Distinct divisors have nonzero cofactor. -/
theorem cofactor_ne_zero {d d' : ℤ} (h : d ≠ d') : cofactor d d' ≠ 0 := by
  intro h0
  have := cofactor_mul_gcd d d'
  rw [h0, zero_mul] at this
  exact h (by linarith)

/-- Same `p`-stratum and congruent unit parts modulo `p^k` force `p^k ∣ c`. -/
theorem prime_pow_dvd_cofactor {p : ℕ} (hp : p.Prime) (s k : ℕ) {u u' : ℤ}
    (hu : ¬ (p : ℤ) ∣ u) (hcong : u ≡ u' [ZMOD ((p : ℤ) ^ k)]) :
    (p : ℤ) ^ k ∣ cofactor ((p : ℤ) ^ s * u) ((p : ℤ) ^ s * u') := by
  have hps : (0 : ℤ) < (p : ℤ) ^ s := pow_pos (by exact_mod_cast hp.pos) s
  have hgcd : (Int.gcd ((p : ℤ) ^ s * u) ((p : ℤ) ^ s * u') : ℤ) =
      (p : ℤ) ^ s * (Int.gcd u u' : ℤ) := by
    rw [Int.gcd_mul_left]
    push_cast
    rw [abs_of_pos hps]
  have hc : cofactor ((p : ℤ) ^ s * u) ((p : ℤ) ^ s * u') = (u' - u) / (Int.gcd u u' : ℤ) := by
    unfold cofactor
    rw [hgcd, show (p : ℤ) ^ s * u' - (p : ℤ) ^ s * u = (p : ℤ) ^ s * (u' - u) by ring]
    exact Int.mul_ediv_mul_of_pos _ _ hps
  rw [hc]
  have hu0 : u ≠ 0 := fun h0 => hu (h0 ▸ dvd_zero _)
  have hh0 : (Int.gcd u u' : ℤ) ≠ 0 := by
    intro h0
    have : Int.gcd u u' = 0 := by exact_mod_cast h0
    exact hu0 (Int.gcd_eq_zero_iff.mp this).1
  obtain ⟨c', hc'⟩ := gcd_dvd_sub_cofactor u u'
  rw [hc', Int.mul_ediv_cancel_left _ hh0]
  have hpk : (p : ℤ) ^ k ∣ (Int.gcd u u' : ℤ) * c' := by
    rw [← hc']
    exact hcong.dvd
  have hcop : IsCoprime ((p : ℤ) ^ k) (Int.gcd u u' : ℤ) := by
    apply IsCoprime.pow_left
    have hpi : Prime (p : ℤ) := Nat.prime_iff_prime_int.mp hp
    rw [Irreducible.coprime_iff_not_dvd hpi.irreducible]
    intro hph
    exact hu (hph.trans (Int.gcd_dvd_left u u'))
  exact hcop.dvd_of_dvd_mul_left hpk

section Bucket

variable {ι : Type*} [Fintype ι]

/-- The bucket of `d_i = p^{a_i} u_i` (`p ∤ u_i`, `a_i ≤ e`): stratum and unit residue mod `p`. -/
def bucketKey (p e : ℕ) [Fact p.Prime] (a : ι → ℕ) (u : ι → ℤ)
    (ha : ∀ i, a i ≤ e) (hu : ∀ i, ¬ (p : ℤ) ∣ u i) : ι → Fin (e + 1) × (ZMod p)ˣ :=
  fun i => (⟨a i, Nat.lt_succ_of_le (ha i)⟩,
    Units.mk0 (u i : ZMod p) (by
      rw [Ne, ZMod.intCast_zmod_eq_zero_iff_dvd]
      exact hu i))

/-- There are exactly `(e + 1)(p - 1)` buckets. -/
theorem card_bucket (p e : ℕ) [Fact p.Prime] :
    Fintype.card (Fin (e + 1) × (ZMod p)ˣ) = (e + 1) * (p - 1) := by
  rw [Fintype.card_prod, Fintype.card_fin, ZMod.card_units]

omit [Fintype ι] in
/-- Two points in one bucket have `p ∣ c_ij`. -/
theorem dvd_cofactor_of_bucket_eq (p e : ℕ) [Fact p.Prime] (d : ι → ℤ) (a : ι → ℕ)
    (u : ι → ℤ) (hdec : ∀ i, d i = (p : ℤ) ^ a i * u i) (ha : ∀ i, a i ≤ e)
    (hu : ∀ i, ¬ (p : ℤ) ∣ u i) {i j : ι}
    (hij : bucketKey p e a u ha hu i = bucketKey p e a u ha hu j) :
    (p : ℤ) ∣ cofactor (d i) (d j) := by
  simp only [bucketKey, Prod.mk.injEq, Fin.mk.injEq] at hij
  obtain ⟨haij, huij⟩ := hij
  have hres : (u i : ZMod p) = (u j : ZMod p) := by
    have := congrArg Units.val huij
    simpa using this
  have hcong : u i ≡ u j [ZMOD ((p : ℤ) ^ 1)] := by
    rw [pow_one]
    exact (ZMod.intCast_eq_intCast_iff _ _ _).mp hres
  have := prime_pow_dvd_cofactor (Fact.out : p.Prime) (a i) 1 (hu i) hcong
  rw [pow_one] at this
  rw [hdec i, hdec j, ← haij]
  exact this

open Classical in
/-- **Off-diagonal bucket collision lower bound.** For injective `d`, at least
`M² / ((e+1)(p-1)) - M` off-diagonal ordered pairs `(i, j)` (`i ≠ j`) satisfy
`c_ij ≠ 0` and `p ∣ c_ij`. -/
theorem bucket_collision_lower_bound (p e : ℕ) [Fact p.Prime] (d : ι → ℤ) (a : ι → ℕ)
    (u : ι → ℤ) (hdec : ∀ i, d i = (p : ℤ) ^ a i * u i) (ha : ∀ i, a i ≤ e)
    (hu : ∀ i, ¬ (p : ℤ) ∣ u i) (hd : Function.Injective d) :
    ((Fintype.card ι : ℝ) ^ 2) / (((e + 1) * (p - 1) : ℕ) : ℝ) - (Fintype.card ι : ℝ) ≤
      Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ cofactor (d ij.1) (d ij.2) ≠ 0 ∧
        (p : ℤ) ∣ cofactor (d ij.1) (d ij.2)} := by
  set f := bucketKey p e a u ha hu
  have hpos : 0 < (e + 1) * (p - 1) :=
    Nat.mul_pos (Nat.succ_pos e) (Nat.sub_pos_of_lt (Fact.out : p.Prime).one_lt)
  have h1 := ModPrimeCollision.orderedCollisionCount_lower_bound f (card_bucket p e).le hpos
  let equivSplit : {ij : ι × ι // f ij.1 = f ij.2} ≃
      ι ⊕ {ij : ι × ι // ij.1 ≠ ij.2 ∧ f ij.1 = f ij.2} :=
    { toFun := fun x =>
        if h : x.1.1 = x.1.2 then Sum.inl x.1.1 else Sum.inr ⟨x.1, h, x.2⟩
      invFun := fun
        | Sum.inl i => ⟨(i, i), rfl⟩
        | Sum.inr y => ⟨y.1, y.2.2⟩
      left_inv := fun x => by
        rcases x with ⟨⟨i, j⟩, hx⟩
        dsimp
        split_ifs with h
        · subst h; rfl
        · rfl
      right_inv := fun y => by
        rcases y with i | ⟨⟨i, j⟩, hne, hfeq⟩
        · simp
        · simp [hne] }
  have hsplit : ModPrimeCollision.orderedCollisionCount f =
      Fintype.card ι + Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ f ij.1 = f ij.2} := by
    unfold ModPrimeCollision.orderedCollisionCount
    rw [Fintype.card_congr equivSplit, Fintype.card_sum]
  have h2 : Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ f ij.1 = f ij.2} ≤
      Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ cofactor (d ij.1) (d ij.2) ≠ 0 ∧
        (p : ℤ) ∣ cofactor (d ij.1) (d ij.2)} :=
    Fintype.card_le_of_injective
      (fun x => ⟨x.1, x.2.1, cofactor_ne_zero (fun h => x.2.1 (hd h)),
        dvd_cofactor_of_bucket_eq p e d a u hdec ha hu x.2.2⟩)
      (fun x y hxy => by
        apply Subtype.ext
        have h := congrArg Subtype.val hxy
        exact h)
  have hsplitR : (ModPrimeCollision.orderedCollisionCount f : ℝ) - (Fintype.card ι : ℝ) =
      (Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ f ij.1 = f ij.2} : ℝ) := by
    have : (ModPrimeCollision.orderedCollisionCount f : ℝ) =
        (Fintype.card ι : ℝ) + (Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ f ij.1 = f ij.2} : ℝ) := by
      exact_mod_cast hsplit
    linarith
  have h2R : (Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ f ij.1 = f ij.2} : ℝ) ≤
      (Fintype.card {ij : ι × ι // ij.1 ≠ ij.2 ∧ cofactor (d ij.1) (d ij.2) ≠ 0 ∧
        (p : ℤ) ∣ cofactor (d ij.1) (d ij.2)} : ℝ) := by
    exact_mod_cast h2
  linarith

/-- **Pigeonhole.** With more than `(e+1)(p-1)` distinct divisors, some off-diagonal pair has a
nonzero cofactor divisible by `p`. -/
theorem exists_dvd_cofactor_of_card_lt (p e : ℕ) [Fact p.Prime] (d : ι → ℤ) (a : ι → ℕ)
    (u : ι → ℤ) (hdec : ∀ i, d i = (p : ℤ) ^ a i * u i) (ha : ∀ i, a i ≤ e)
    (hu : ∀ i, ¬ (p : ℤ) ∣ u i) (hd : Function.Injective d)
    (hcard : (e + 1) * (p - 1) < Fintype.card ι) :
    ∃ i j, i ≠ j ∧ cofactor (d i) (d j) ≠ 0 ∧ (p : ℤ) ∣ cofactor (d i) (d j) := by
  obtain ⟨i, j, hij, heq⟩ := Fintype.exists_ne_map_eq_of_card_lt (bucketKey p e a u ha hu)
    (by rw [card_bucket]; exact hcard)
  exact ⟨i, j, hij, cofactor_ne_zero (fun h => hij (hd h)),
    dvd_cofactor_of_bucket_eq p e d a u hdec ha hu heq⟩

end Bucket

/-- Every divisor of `N ≠ 0` decomposes as `p^a u` with `p ∤ u` and `a ≤ v_p(N)`. -/
theorem exists_bucket_decomposition (p : ℕ) [hp : Fact p.Prime] {N d : ℕ} (hN : N ≠ 0)
    (hd : d ∣ N) : ∃ a u : ℕ, d = p ^ a * u ∧ ¬ p ∣ u ∧ a ≤ padicValNat p N := by
  have hd0 : d ≠ 0 := by
    rintro rfl
    exact hN (zero_dvd_iff.mp hd)
  obtain ⟨a, u, hu, rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hd0 p hp.out.ne_one
  exact ⟨a, u, rfl, hu, (padicValNat_dvd_iff_le hN).mp ((dvd_mul_right _ _).trans hd)⟩

/-- Integer form of `exists_bucket_decomposition`. -/
theorem exists_int_bucket_decomposition (p : ℕ) [Fact p.Prime] {N d : ℕ} (hN : N ≠ 0)
    (hd : d ∣ N) :
    ∃ a : ℕ, ∃ u : ℤ, (d : ℤ) = (p : ℤ) ^ a * u ∧ ¬ (p : ℤ) ∣ u ∧ a ≤ padicValNat p N := by
  obtain ⟨a, u, hdu, hu, ha⟩ := exists_bucket_decomposition p hN hd
  refine ⟨a, u, by rw [hdu]; push_cast; ring, ?_, ha⟩
  exact_mod_cast hu

end Hyperbola

/-! ## Part 3. Univariate congruence-lattice obstruction (Theorem 3.1) -/

section CongruenceLattice

theorem int_mul_succ_nonneg (x : ℤ) : 0 ≤ x * (x + 1) := by
  rcases le_or_gt 0 x with h | h
  · exact mul_nonneg h (by linarith)
  · have h' : x + 1 ≤ 0 := by omega
    nlinarith

theorem int_mul_pred_nonneg (x : ℤ) : 0 ≤ x * (x - 1) := by
  have h := int_mul_succ_nonneg (x - 1)
  nlinarith

/-- The exact integer inequality `k(k+1) - 2rk ≥ -r(r-1)` (the case `D = m - 1`). -/
theorem quad_barrier_int (k r : ℤ) : -(r * (r - 1)) ≤ k * (k + 1) - 2 * r * k := by
  have h := int_mul_succ_nonneg (k - r)
  nlinarith

/-- Equality in `quad_barrier_int` holds exactly for `k ∈ {r - 1, r}`. -/
theorem quad_barrier_int_eq_iff (k r : ℤ) :
    k * (k + 1) - 2 * r * k = -(r * (r - 1)) ↔ k = r - 1 ∨ k = r := by
  constructor
  · intro h
    have h' : (k - r) * (k - r + 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp h' with h1 | h1
    · right
      linarith
    · left
      linarith
  · rintro (rfl | rfl) <;> ring

/-- The exact sum-of-nonnegative-terms certificate behind the per-subset bound. Here
`n = ms + t` plays the role of `D + 1`, `ρ = tr - mq₀` is the remainder of `tr` modulo `m`, and
`x = k - (sr + q₀)` is the offset from the integer maximizer. -/
theorem perT_identity (m s t r k q₀ : ℤ) :
    (m - 1) * (m * k * (k + 1) - 2 * (m * s + t) * r * (k - s)) +
        (m * s + t - 1 - 2 * s) * (m * s + t) * r * (r - 1) =
      (m - 1) * ((m - (t * r - m * q₀)) * ((k - (s * r + q₀)) * (k - (s * r + q₀) + 1)) +
          (t * r - m * q₀) * ((k - (s * r + q₀)) * (k - (s * r + q₀) - 1))) +
        (q₀ * (m - t - r + q₀) * (m - (t * r - m * q₀)) +
          (t * r - m * q₀) * (t - 1 - q₀) * (r - 1 - q₀)) +
        m * r * (m - r) * (s * (s + 1)) := by
  ring

/-- **Per-subset bound (integer form).** For `m ≥ 2`, `1 ≤ r ≤ m - 1`, `s ≥ 0`,
`ms ≤ D < ms + m` (i.e. `s = ⌊D/m⌋`) and every integer `k`,
`2(m-1)(D+1) r (k - s) ≤ m(m-1) k(k+1) + (D - 2s)(D+1) r(r-1)`. -/
theorem perT_bound_int (m D s r k : ℤ) (hm : 2 ≤ m) (hs : 0 ≤ s) (hsD : m * s ≤ D)
    (hDs : D < m * s + m) (hr1 : 1 ≤ r) (hrm : r ≤ m - 1) :
    0 ≤ (m - 1) * (m * k * (k + 1) - 2 * (D + 1) * r * (k - s)) +
        (D - 2 * s) * (D + 1) * r * (r - 1) := by
  obtain ⟨t, rfl⟩ : ∃ t, D = m * s + t - 1 := ⟨D + 1 - m * s, by ring⟩
  have ht1 : 1 ≤ t := by linarith
  have htm : t ≤ m := by linarith
  have hm0 : 0 < m := by linarith
  have hdiv : m * (t * r / m) + t * r % m = t * r := Int.mul_ediv_add_emod (t * r) m
  have hρ0 : 0 ≤ t * r % m := Int.emod_nonneg _ (by omega)
  have hρm : t * r % m < m := Int.emod_lt_of_pos _ hm0
  have htr : 0 ≤ t * r := mul_nonneg (by linarith) (by linarith)
  have hq0 : 0 ≤ t * r / m := Int.ediv_nonneg htr hm0.le
  set q₀ := t * r / m with hq₀
  set ρ := t * r % m with hρdef
  have hρ : ρ = t * r - m * q₀ := by linarith
  have hA : 0 ≤ (m - 1) * ((m - ρ) * ((k - (s * r + q₀)) * (k - (s * r + q₀) + 1)) +
      ρ * ((k - (s * r + q₀)) * (k - (s * r + q₀) - 1))) := by
    apply mul_nonneg (by linarith)
    apply add_nonneg
    · exact mul_nonneg (by linarith) (int_mul_succ_nonneg _)
    · exact mul_nonneg hρ0 (int_mul_pred_nonneg _)
  have hγ : 0 ≤ m - t - r + q₀ := by
    have h1 : m * (t + r - m) ≤ t * r := by
      nlinarith [mul_nonneg (sub_nonneg.mpr htm) (show (0 : ℤ) ≤ m - r by linarith)]
    have h2 : m * (t + r - m) < m * (q₀ + 1) := by linarith
    have h3 : t + r - m < q₀ + 1 := lt_of_mul_lt_mul_left h2 hm0.le
    linarith
  have hB : 0 ≤ q₀ * (m - t - r + q₀) * (m - ρ) + ρ * (t - 1 - q₀) * (r - 1 - q₀) := by
    apply add_nonneg
    · exact mul_nonneg (mul_nonneg hq0 hγ) (by linarith)
    · rcases eq_or_lt_of_le hρ0 with h0 | hpos
      · rw [← h0]
        simp
      · have hq_r : q₀ < r := by
          have h1 : t * r ≤ m * r := mul_le_mul_of_nonneg_right htm (by linarith)
          have h2 : m * q₀ < m * r := by linarith
          exact lt_of_mul_lt_mul_left h2 hm0.le
        have hq_t : q₀ < t := by
          have h1 : t * r ≤ t * (m - 1) := mul_le_mul_of_nonneg_left hrm (by linarith)
          have h2 : m * q₀ < m * t := by linarith
          exact lt_of_mul_lt_mul_left h2 hm0.le
        exact mul_nonneg (mul_nonneg hρ0 (by linarith)) (by linarith)
  have hC : 0 ≤ m * r * (m - r) * (s * (s + 1)) := by
    apply mul_nonneg
    · exact mul_nonneg (mul_nonneg hm0.le (by linarith)) (by linarith)
    · exact mul_nonneg hs (by linarith)
  rw [hρ] at hA hB
  have key := perT_identity m s t r k q₀
  have e1 : m * s + t - 1 + 1 = m * s + t := by ring
  rw [e1]
  linarith

/-- Proper nonempty subsets of `Fin m`. -/
def properSubsets (m : ℕ) : Finset (Finset (Fin m)) :=
  (Finset.univ : Finset (Fin m)).powerset.filter (fun T => T ≠ ∅ ∧ T ≠ Finset.univ)

theorem choose_mul_mul_pred_shift (n j : ℕ) :
    ((n + 2).choose (j + 2) : ℚ) * (((j : ℚ) + 2) * (((j : ℚ) + 2) - 1)) =
      ((n : ℚ) + 2) * ((n : ℚ) + 1) * (n.choose j : ℚ) := by
  have h1 : ((n + 2 : ℕ) : ℚ) * ((n + 1).choose (j + 1) : ℚ) =
      ((n + 2).choose (j + 2) : ℚ) * ((j + 2 : ℕ) : ℚ) := by
    exact_mod_cast Nat.add_one_mul_choose_eq (n + 1) (j + 1)
  have h2 : ((n + 1 : ℕ) : ℚ) * (n.choose j : ℚ) =
      ((n + 1).choose (j + 1) : ℚ) * ((j + 1 : ℕ) : ℚ) := by
    exact_mod_cast Nat.add_one_mul_choose_eq n j
  push_cast at h1 h2
  linear_combination (-((j : ℚ) + 1)) * h1 + (-((n : ℚ) + 2)) * h2

/-- `∑_j C(n+2, j) j (j-1) = (n+2)(n+1) 2^n`. -/
theorem sum_choose_mul_mul_pred (n : ℕ) :
    ∑ j ∈ range (n + 2 + 1), ((n + 2).choose j : ℚ) * ((j : ℚ) * ((j : ℚ) - 1)) =
      ((n : ℚ) + 2) * ((n : ℚ) + 1) * 2 ^ n := by
  rw [Finset.sum_range_succ', Finset.sum_range_succ']
  have hterm : ∀ i ∈ range (n + 1),
      ((n + 2).choose (i + 1 + 1) : ℚ) * (((i + 1 + 1 : ℕ) : ℚ) * (((i + 1 + 1 : ℕ) : ℚ) - 1)) =
        ((n : ℚ) + 2) * ((n : ℚ) + 1) * (n.choose i : ℚ) := by
    intro i _
    have := choose_mul_mul_pred_shift n i
    push_cast
    linear_combination this
  rw [Finset.sum_congr rfl hterm, ← Finset.mul_sum]
  have h' : ∑ i ∈ range (n + 1), (n.choose i : ℚ) = 2 ^ n := by
    exact_mod_cast Nat.sum_range_choose n
  rw [h']
  push_cast
  ring

/-- `∑_{∅ ≠ T ⊊ [m]} |T|(|T| - 1) = m(m-1)(2^{m-2} - 1)`. -/
theorem sum_card_mul_pred_properSubsets (m : ℕ) (hm : 2 ≤ m) :
    ∑ T ∈ properSubsets m, ((T.card : ℚ) * ((T.card : ℚ) - 1)) =
      (m : ℚ) * ((m : ℚ) - 1) * (2 ^ (m - 2) - 1) := by
  classical
  have hfull : ∑ T ∈ (Finset.univ : Finset (Fin m)).powerset,
      ((T.card : ℚ) * ((T.card : ℚ) - 1)) = (m : ℚ) * ((m : ℚ) - 1) * 2 ^ (m - 2) := by
    rw [Finset.sum_powerset_apply_card (fun j => (j : ℚ) * ((j : ℚ) - 1))]
    simp only [Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    obtain ⟨n, rfl⟩ : ∃ n, m = n + 2 := ⟨m - 2, by omega⟩
    rw [show n + 2 - 2 = n by omega, sum_choose_mul_mul_pred n]
    push_cast
    ring
  have hnot : (Finset.univ : Finset (Fin m)).powerset.filter
      (fun T => ¬ (T ≠ ∅ ∧ T ≠ Finset.univ)) = {∅, Finset.univ} := by
    ext T
    simp only [Finset.mem_filter, Finset.mem_powerset, Finset.subset_univ, true_and,
      Finset.mem_insert, Finset.mem_singleton]
    tauto
  have hne : (∅ : Finset (Fin m)) ≠ Finset.univ := by
    intro h
    have h0 : (Finset.univ : Finset (Fin m)).card = 0 := by rw [← h, Finset.card_empty]
    rw [Finset.card_univ, Fintype.card_fin] at h0
    omega
  rw [← Finset.sum_filter_add_sum_filter_not _ (fun T => T ≠ ∅ ∧ T ≠ Finset.univ), hnot,
    Finset.sum_pair hne] at hfull
  simp only [Finset.card_empty, Nat.cast_zero, zero_mul, Finset.card_univ,
    Fintype.card_fin, zero_add] at hfull
  unfold properSubsets
  linarith

/-- `Floor(D, s, {k_T})` of Theorem 3.1 (normalized by `w = 1`), with `s = D / m` and
`(k - s)₊` given by truncated subtraction in `ℕ`. -/
def floorVal (m D : ℕ) (k : Finset (Fin m) → ℕ) : ℚ :=
  (1 / (m : ℚ)) * ∑ T ∈ properSubsets m, (T.card : ℚ) * ((k T - D / m : ℕ) : ℚ)

/-- `Ceiling(D, s, {k_T})` of Theorem 3.1 (normalized by `w = 1`), with `ê = (2^{m-2} - 1)w`. -/
def ceilingVal (m D : ℕ) (k : Finset (Fin m) → ℕ) : ℚ :=
  ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) * (2 ^ (m - 2) - 1) +
    (1 / ((D : ℚ) + 1)) * ∑ T ∈ properSubsets m, (k T : ℚ) * ((k T : ℚ) + 1) / 2

/-- **Per-subset bound (rational form).** -/
theorem perT_bound_rat (m D r k : ℕ) (hm : 2 ≤ m) (hr1 : 1 ≤ r) (hrm : r ≤ m - 1) :
    (r : ℚ) / m * ((k - D / m : ℕ) : ℚ) - (k : ℚ) * ((k : ℚ) + 1) / 2 / ((D : ℚ) + 1) ≤
      ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) * ((r : ℚ) * ((r : ℚ) - 1)) /
        ((m : ℚ) * ((m : ℚ) - 1)) := by
  have hm0 : 0 < m := by omega
  have hmq : (0 : ℚ) < m := by exact_mod_cast hm0
  have hm1q : (0 : ℚ) < (m : ℚ) - 1 := by
    have : (2 : ℚ) ≤ m := by exact_mod_cast hm
    linarith
  have hDq : (0 : ℚ) < (D : ℚ) + 1 := by positivity
  have hdm1 : m * (D / m) + D % m = D := Nat.div_add_mod D m
  have hdm2 : D % m < m := Nat.mod_lt D hm0
  have hsD : m * (D / m) ≤ D := by omega
  have hDs : D < m * (D / m) + m := by omega
  have h2s : 2 * (D / m) ≤ D := le_trans (Nat.mul_le_mul_right _ hm) hsD
  have hden : (0 : ℚ) < (m : ℚ) * ((m : ℚ) - 1) := mul_pos hmq hm1q
  have hrr : (0 : ℚ) ≤ (r : ℚ) * ((r : ℚ) - 1) := by
    have : (1 : ℚ) ≤ r := by exact_mod_cast hr1
    nlinarith
  have hDs2 : (0 : ℚ) ≤ (D : ℚ) / 2 - ((D / m : ℕ) : ℚ) := by
    have : ((2 * (D / m) : ℕ) : ℚ) ≤ (D : ℚ) := by exact_mod_cast h2s
    push_cast at this
    linarith
  have hRHS : 0 ≤ ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) * ((r : ℚ) * ((r : ℚ) - 1)) /
      ((m : ℚ) * ((m : ℚ) - 1)) := div_nonneg (mul_nonneg hDs2 hrr) hden.le
  rcases le_or_gt (D / m) k with hks | hks
  · -- `s ≤ k`: use the integer certificate.
    have hint := perT_bound_int (m : ℤ) (D : ℤ) ((D / m : ℕ) : ℤ) (r : ℤ) (k : ℤ)
      (by exact_mod_cast hm) (by positivity) (by exact_mod_cast hsD) (by exact_mod_cast hDs)
      (by exact_mod_cast hr1) (by have := hrm; omega)
    have hF : (0 : ℚ) ≤ ((m : ℚ) - 1) * ((m : ℚ) * k * (k + 1) -
        2 * ((D : ℚ) + 1) * r * (k - ((D / m : ℕ) : ℚ))) +
        ((D : ℚ) - 2 * ((D / m : ℕ) : ℚ)) * ((D : ℚ) + 1) * r * (r - 1) := by
      exact_mod_cast hint
    rw [Nat.cast_sub hks]
    have hkey : ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) * ((r : ℚ) * ((r : ℚ) - 1)) /
          ((m : ℚ) * ((m : ℚ) - 1)) -
        ((r : ℚ) / m * ((k : ℚ) - ((D / m : ℕ) : ℚ)) -
          (k : ℚ) * ((k : ℚ) + 1) / 2 / ((D : ℚ) + 1)) =
        (((m : ℚ) - 1) * ((m : ℚ) * k * (k + 1) -
          2 * ((D : ℚ) + 1) * r * (k - ((D / m : ℕ) : ℚ))) +
          ((D : ℚ) - 2 * ((D / m : ℕ) : ℚ)) * ((D : ℚ) + 1) * r * (r - 1)) /
          (2 * (m : ℚ) * ((m : ℚ) - 1) * ((D : ℚ) + 1)) := by
      field_simp
      ring
    have hnonneg : 0 ≤ (((m : ℚ) - 1) * ((m : ℚ) * k * (k + 1) -
          2 * ((D : ℚ) + 1) * r * (k - ((D / m : ℕ) : ℚ))) +
          ((D : ℚ) - 2 * ((D / m : ℕ) : ℚ)) * ((D : ℚ) + 1) * r * (r - 1)) /
          (2 * (m : ℚ) * ((m : ℚ) - 1) * ((D : ℚ) + 1)) := by
      apply div_nonneg hF
      positivity
    linarith
  · -- `k < s`: the floor term vanishes.
    rw [Nat.sub_eq_zero_of_le hks.le]
    have : 0 ≤ (k : ℚ) * ((k : ℚ) + 1) / 2 / ((D : ℚ) + 1) := by positivity
    simp only [Nat.cast_zero, mul_zero, zero_sub]
    linarith

/-- **Theorem 3.1 (Master quadratic-barrier obstruction).** For every `m ≥ 2`, every `D ≥ 0`
(with `s = D / m`) and every family of vanishing orders `k_T ∈ ℕ` indexed by the proper
nonempty subsets `T ⊊ [m]`, the `p`-adic floor never exceeds the archimedean ceiling. -/
theorem floor_le_ceiling (m D : ℕ) (hm : 2 ≤ m) (k : Finset (Fin m) → ℕ) :
    floorVal m D k ≤ ceilingVal m D k := by
  classical
  have hmq : (0 : ℚ) < m := by exact_mod_cast (show 0 < m by omega)
  have hm1q : (0 : ℚ) < (m : ℚ) - 1 := by
    have : (2 : ℚ) ≤ m := by exact_mod_cast hm
    linarith
  have hcard : ∀ T ∈ properSubsets m, 1 ≤ T.card ∧ T.card ≤ m - 1 := by
    intro T hT
    simp only [properSubsets, Finset.mem_filter, Finset.mem_powerset] at hT
    obtain ⟨_, hne, hnu⟩ := hT
    constructor
    · exact Finset.card_pos.mpr (Finset.nonempty_iff_ne_empty.mpr hne)
    · have hlt : T.card < (Finset.univ : Finset (Fin m)).card :=
        Finset.card_lt_card (Finset.ssubset_univ_iff.mpr hnu)
      rw [Finset.card_univ, Fintype.card_fin] at hlt
      omega
  have hper : ∀ T ∈ properSubsets m,
      (T.card : ℚ) / m * ((k T - D / m : ℕ) : ℚ) -
          (k T : ℚ) * ((k T : ℚ) + 1) / 2 / ((D : ℚ) + 1) ≤
        ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) * ((T.card : ℚ) * ((T.card : ℚ) - 1)) /
          ((m : ℚ) * ((m : ℚ) - 1)) :=
    fun T hT => perT_bound_rat m D T.card (k T) hm (hcard T hT).1 (hcard T hT).2
  have hsum := Finset.sum_le_sum hper
  rw [Finset.sum_sub_distrib] at hsum
  have hR : ∑ T ∈ properSubsets m, ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) *
        ((T.card : ℚ) * ((T.card : ℚ) - 1)) / ((m : ℚ) * ((m : ℚ) - 1)) =
      ((D : ℚ) / 2 - ((D / m : ℕ) : ℚ)) * (2 ^ (m - 2) - 1) := by
    rw [← Finset.sum_div, ← Finset.mul_sum, sum_card_mul_pred_properSubsets m hm]
    field_simp
  rw [hR] at hsum
  have hF : (1 / (m : ℚ)) * ∑ T ∈ properSubsets m, (T.card : ℚ) * ((k T - D / m : ℕ) : ℚ) =
      ∑ T ∈ properSubsets m, (T.card : ℚ) / m * ((k T - D / m : ℕ) : ℚ) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun T _ => by ring
  have hC : (1 / ((D : ℚ) + 1)) * ∑ T ∈ properSubsets m, (k T : ℚ) * ((k T : ℚ) + 1) / 2 =
      ∑ T ∈ properSubsets m, (k T : ℚ) * ((k T : ℚ) + 1) / 2 / ((D : ℚ) + 1) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun T _ => by ring
  unfold floorVal ceilingVal
  rw [hF, hC]
  linarith

end CongruenceLattice

end LatticeRankAndHyperbola
end GaussianChain

#print axioms GaussianChain.LatticeRankAndHyperbola.rank3_eq_or_eq_neg
#print axioms GaussianChain.LatticeRankAndHyperbola.rank3_card_le_two
#print axioms GaussianChain.LatticeRankAndHyperbola.noIntRelation_of_linearIndependent
#print axioms GaussianChain.LatticeRankAndHyperbola.drel_pos
#print axioms GaussianChain.LatticeRankAndHyperbola.rank2_card_le_four
#print axioms GaussianChain.LatticeRankAndHyperbola.rank2_card_le_two_of_not_isSquare
#print axioms GaussianChain.LatticeRankAndHyperbola.noIntRelation_one_sqrt_two_sqrt_three
#print axioms GaussianChain.LatticeRankAndHyperbola.example_rank3_card_le_two
#print axioms GaussianChain.LatticeRankAndHyperbola.example_rank2_nonsquare_hyps
#print axioms GaussianChain.LatticeRankAndHyperbola.example_rank2_nonsquare_card_le_two
#print axioms GaussianChain.LatticeRankAndHyperbola.example_rank2_square_hyps
#print axioms GaussianChain.LatticeRankAndHyperbola.example_rank2_square_card_le_four
#print axioms GaussianChain.LatticeRankAndHyperbola.example_rank2_four_points
#print axioms GaussianChain.LatticeRankAndHyperbola.cofactor_sq_mul_gcd_sq
#print axioms GaussianChain.LatticeRankAndHyperbola.cofactor_ne_zero
#print axioms GaussianChain.LatticeRankAndHyperbola.prime_pow_dvd_cofactor
#print axioms GaussianChain.LatticeRankAndHyperbola.card_bucket
#print axioms GaussianChain.LatticeRankAndHyperbola.dvd_cofactor_of_bucket_eq
#print axioms GaussianChain.LatticeRankAndHyperbola.bucket_collision_lower_bound
#print axioms GaussianChain.LatticeRankAndHyperbola.exists_dvd_cofactor_of_card_lt
#print axioms GaussianChain.LatticeRankAndHyperbola.exists_int_bucket_decomposition
#print axioms GaussianChain.LatticeRankAndHyperbola.quad_barrier_int
#print axioms GaussianChain.LatticeRankAndHyperbola.quad_barrier_int_eq_iff
#print axioms GaussianChain.LatticeRankAndHyperbola.perT_identity
#print axioms GaussianChain.LatticeRankAndHyperbola.perT_bound_int
#print axioms GaussianChain.LatticeRankAndHyperbola.sum_card_mul_pred_properSubsets
#print axioms GaussianChain.LatticeRankAndHyperbola.perT_bound_rat
#print axioms GaussianChain.LatticeRankAndHyperbola.floor_le_ceiling
