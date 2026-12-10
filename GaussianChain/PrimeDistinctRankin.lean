import Mathlib
import GaussianChain.ObtuseSimplexAndSmoothness

/-!
# Prime-distinct obtuse-simplex bounds for Gaussian circles and hyperbola divisors

Lean 4.30 formalization of our Round 8 unconditional breakthrough
(`docs/novel_attack_l1_span_and_smooth_rigidity.md` Theorem 1 and
`docs/novel_attack_unitary_vojta_torelli.md` Theorem 1), upgrading the Round 5 bound
`M ≤ s * (Ω(N_prim) + 1)` (counting prime multiplicity) to `M ≤ s * (ω(N_prim) + 1)`
(distinct prime factors only, completely independent of all prime-power exponents `e_p`).

## What is formalized here (no `sorry`, no custom axioms)

1. **Box inequalities** (`abs_sub_eq_one_sub_mul_sub_slack`, `abs_sub_le_one_sub_mul`,
   `unitInterval_mul_eq`, `unitInterval_mul_le`): the exact identity
   `(2*x - 1)*(2*y - 1) = 1 - 2*|x - y| - 4 * min x y * (1 - max x y)` on `[0, 1]` and its
   `[-1, 1]` form `|u - v| ≤ 1 - u * v`.
2. **Continuous-cube obtuse-simplex bound** (`inner_boxVec_le`, `box_obtuse_cluster_bound`,
   `exponent_box_cluster_bound`): embedding normalized prime exponents `a_i(p) / e_p ∈ [0, 1]`
   into `EuclideanSpace ℝ ι` (where `ι` indexes **distinct** primes) and applying
   `rankin_obtuse_simplex` proves `Fintype.card κ ≤ Fintype.card ι + 1` whenever weighted box
   `ℓ₁`-distances strictly exceed half the total weight.
3. **Circle theorem** (`gaussian_prime_distinct_rankin`,
   `gaussian_prime_distinct_rankin_primeFactors`, `gaussian_prime_distinct_subarc_bound`,
   `sharp_prime_power_example`): distinct Gaussian integers
   `z i = g * u i * ∏ p, π_p^(a i p) * conj(π_p)^(e p - a i p)` (`e p ≥ 1`) with short chords
   `N(z i - z j)^2 < N(z i)` number at most `#P + 1 = ω(N_prim) + 1` (and at most `s * (K + 1)`
   across `s` subarcs), completely independent of all prime powers `e p`. The witness
   `sharp_prime_power_example` verifies `N = 5^3 = 125` (`ω = 1, Ω = 3`) with `z = ![2+11i, 5+10i]`
   attaining `M = 2 = ω + 1 < Ω + 1 = 4` across distinct unit classes and an interior exponent.
4. **Hyperbola divisor theorem** (`hyperbola_prime_distinct_rankin`,
   `hyperbola_prime_distinct_rankin_primeFactors`, `hyperbola_short_interval_rankin`,
   `hyperbola_subinterval_rankin`, `hyperbola_prime_power_example`, `hyperbola_sharp_example`):
   distinct divisors `d i = ∏ p, q_p^(a i p)` of `N = ∏ p, q_p^(e p)` satisfying the exact integer
   short-gap inequality `(d i - d j)^4 * N < (d i * d j)^2` (equivalently `|d i - d j| < √(d i d j) N^(-1/4)`)
   number at most `#P + 1 = ω(N) + 1` (and at most `s * (K + 1)` across `s` subintervals), with
   concrete witnesses on `N = 72 = 2^3 * 3^2` (`d = ![8, 9]`) and `N = 2` (`d = ![1, 2]`).
-/

namespace GaussianChain.PrimeDistinctRankin

open scoped BigOperators
open Finset
open GaussianChain.ObtuseSimplexAndSmoothness

/-! ## 1. Exact box inequalities -/

section BoxInequalities

/-- Exact slack identity on `ℝ`: `|u - v| = 1 - u * v - (1 - max u v) * (1 + min u v)`. -/
theorem abs_sub_eq_one_sub_mul_sub_slack (u v : ℝ) :
    |u - v| = 1 - u * v - (1 - max u v) * (1 + min u v) := by
  rcases le_total u v with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h), max_eq_right h, min_eq_left h]
    ring
  · rw [abs_of_nonneg (sub_nonneg.mpr h), max_eq_left h, min_eq_right h]
    ring

/-- On `[-1, 1]`, `|u - v| ≤ 1 - u * v`. -/
theorem abs_sub_le_one_sub_mul {u v : ℝ} (hu : |u| ≤ 1) (hv : |v| ≤ 1) :
    |u - v| ≤ 1 - u * v := by
  rw [abs_le] at hu hv
  have hmax : max u v ≤ 1 := max_le hu.2 hv.2
  have hmin : -1 ≤ min u v := le_min hu.1 hv.1
  have hslack : 0 ≤ (1 - max u v) * (1 + min u v) :=
    mul_nonneg (by linarith) (by linarith)
  linarith [abs_sub_eq_one_sub_mul_sub_slack u v]

/-- Exact slack identity on `[0, 1]`:
`(2*x - 1)*(2*y - 1) = 1 - 2*|x - y| - 4 * min x y * (1 - max x y)`. -/
theorem unitInterval_mul_eq (x y : ℝ) :
    (2 * x - 1) * (2 * y - 1) = 1 - 2 * |x - y| - 4 * min x y * (1 - max x y) := by
  rcases le_total x y with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h), min_eq_left h, max_eq_right h]
    ring
  · rw [abs_of_nonneg (sub_nonneg.mpr h), min_eq_right h, max_eq_left h]
    ring

/-- On `[0, 1]`, `(2*x - 1)*(2*y - 1) ≤ 1 - 2*|x - y|`. -/
theorem unitInterval_mul_le {x y : ℝ}
    (hx0 : 0 ≤ x) (hx1 : x ≤ 1) (hy0 : 0 ≤ y) (hy1 : y ≤ 1) :
    (2 * x - 1) * (2 * y - 1) ≤ 1 - 2 * |x - y| := by
  have hmin : 0 ≤ min x y := le_min hx0 hy0
  have hmax : max x y ≤ 1 := max_le hx1 hy1
  have hslack : 0 ≤ 4 * min x y * (1 - max x y) :=
    mul_nonneg (by linarith) (by linarith)
  linarith [unitInterval_mul_eq x y]

end BoxInequalities

/-! ## 2. Continuous-cube obtuse-simplex bound in `EuclideanSpace ℝ ι` -/

section ContinuousCube

variable {ι : Type*} [Fintype ι]

/-- Weighted box vector `(√w_p · (2 x_p - 1))_p` in `EuclideanSpace ℝ ι`. -/
noncomputable def boxVec (w : ι → ℝ) (x : ι → ℝ) : EuclideanSpace ℝ ι :=
  WithLp.toLp 2 (fun p => Real.sqrt (w p) * (2 * x p - 1))

/-- Upper bound on the inner product of two box vectors by weighted `ℓ₁`-distance. -/
theorem inner_boxVec_le (w : ι → ℝ) (hw : ∀ p, 0 ≤ w p) (x y : ι → ℝ)
    (hx : ∀ p, 0 ≤ x p ∧ x p ≤ 1) (hy : ∀ p, 0 ≤ y p ∧ y p ≤ 1) :
    inner ℝ (boxVec w x) (boxVec w y) ≤ (∑ p, w p) - 2 * ∑ p, w p * |x p - y p| := by
  have hterm : ∀ p, inner ℝ (Real.sqrt (w p) * (2 * x p - 1))
        (Real.sqrt (w p) * (2 * y p - 1))
      = w p * ((2 * x p - 1) * (2 * y p - 1)) := by
    intro p
    rw [real_inner_eq]
    have hs := Real.mul_self_sqrt (hw p)
    calc Real.sqrt (w p) * (2 * y p - 1) * (Real.sqrt (w p) * (2 * x p - 1))
        = (Real.sqrt (w p) * Real.sqrt (w p)) * ((2 * x p - 1) * (2 * y p - 1)) := by ring
      _ = w p * ((2 * x p - 1) * (2 * y p - 1)) := by rw [hs]
  calc inner ℝ (boxVec w x) (boxVec w y)
      = ∑ p, inner ℝ (Real.sqrt (w p) * (2 * x p - 1)) (Real.sqrt (w p) * (2 * y p - 1)) := by
        rw [PiLp.inner_apply]; rfl
    _ = ∑ p, w p * ((2 * x p - 1) * (2 * y p - 1)) :=
        Finset.sum_congr rfl (fun p _ => hterm p)
    _ ≤ ∑ p, w p * (1 - 2 * |x p - y p|) :=
        Finset.sum_le_sum (fun p _ => mul_le_mul_of_nonneg_left
          (unitInterval_mul_le (hx p).1 (hx p).2 (hy p).1 (hy p).2) (hw p))
    _ = ∑ p, (w p - 2 * (w p * |x p - y p|)) :=
        Finset.sum_congr rfl (fun p _ => by ring)
    _ = (∑ p, w p) - 2 * ∑ p, w p * |x p - y p| := by
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum]

/-- **Continuous-cube obtuse-simplex bound.** Points `x i ∈ [0, 1]^ι` whose pairwise weighted
`ℓ₁`-distances strictly exceed `(∑ w) / 2` number at most `card ι + 1`. -/
theorem box_obtuse_cluster_bound {κ : Type*} [Fintype κ] (w : ι → ℝ) (hw : ∀ p, 0 ≤ w p)
    (x : κ → ι → ℝ) (hx : ∀ i p, 0 ≤ x i p ∧ x i p ≤ 1)
    (hdist : ∀ i j, i ≠ j → (∑ p, w p) / 2 < ∑ p, w p * |x i p - x j p|) :
    Fintype.card κ ≤ Fintype.card ι + 1 := by
  have h := rankin_obtuse_simplex (V := EuclideanSpace ℝ ι) (fun i => boxVec w (x i))
    (fun i j hij => by
      have hin := inner_boxVec_le w hw (x i) (x j) (hx i) (hx j)
      linarith [hdist i j hij])
  rwa [finrank_euclideanSpace] at h

/-- **Exponent-box obtuse-simplex bound.** For integer coordinates `0 ≤ a i p ≤ e p` (`e p ≥ 1`),
if `∑ w_p * |a_i(p) - a_j(p)| / e_p > (∑ w_p) / 2` for `i ≠ j`, then `card κ ≤ card ι + 1`. -/
theorem exponent_box_cluster_bound {κ : Type*} [Fintype κ] (w : ι → ℝ) (hw : ∀ p, 0 ≤ w p)
    (e : ι → ℕ) (he : ∀ p, 1 ≤ e p) (a : κ → ι → ℕ) (ha : ∀ i p, a i p ≤ e p)
    (hdist : ∀ i j, i ≠ j →
      (∑ p, w p) / 2 < ∑ p, w p * |(a i p : ℝ) - (a j p : ℝ)| / (e p : ℝ)) :
    Fintype.card κ ≤ Fintype.card ι + 1 := by
  refine box_obtuse_cluster_bound w hw (fun i p => (a i p : ℝ) / (e p : ℝ)) ?_ ?_
  · intro i p
    have hep : (0 : ℝ) < (e p : ℝ) := by exact_mod_cast (show 0 < e p by have := he p; omega)
    refine ⟨div_nonneg (Nat.cast_nonneg _) hep.le, (div_le_one hep).mpr (by exact_mod_cast ha i p)⟩
  · intro i j hij
    have heq : ∀ p, w p * |(a i p : ℝ) / (e p : ℝ) - (a j p : ℝ) / (e p : ℝ)| =
        w p * |(a i p : ℝ) - (a j p : ℝ)| / (e p : ℝ) := by
      intro p
      have hep : (0 : ℝ) < (e p : ℝ) := by exact_mod_cast (show 0 < e p by have := he p; omega)
      rw [← sub_div, abs_div, abs_of_pos hep, mul_div_assoc]
    simp_rw [heq]
    exact hdist i j hij

end ContinuousCube

/-! ## 3. Circle Theorem: `M ≤ s * (ω(N_prim) + 1)` for arbitrary prime powers -/

section CirclePrimeDistinct

/-- Norm of a power in `GaussianInt`. -/
theorem norm_pow_gaussian (z : GaussianInt) (n : ℕ) : (z ^ n).norm = z.norm ^ n := by
  induction n with
  | zero => simp
  | succ k ih => rw [pow_succ, pow_succ, Zsqrtd.norm_mul, ih]

/-- Prime-power factor `π_p^(a p) * conj(π_p)^(e p - a p)`. -/
def primePowFactor {P : Type*} (pr : P → GaussianInt) (e a : P → ℕ) (p : P) : GaussianInt :=
  pr p ^ a p * star (pr p) ^ (e p - a p)

/-- Common prime-power factor dividing both `primePowFactor pr e a p` and
`primePowFactor pr e b p`. -/
def commonPowFactor {P : Type*} (pr : P → GaussianInt) (e a b : P → ℕ) (p : P) : GaussianInt :=
  pr p ^ min (a p) (b p) * star (pr p) ^ (e p - max (a p) (b p))

theorem norm_primePowFactor {P : Type*} (pr : P → GaussianInt) (e a : P → ℕ) (p : P)
    (ha : a p ≤ e p) :
    (primePowFactor pr e a p).norm = (pr p).norm ^ e p := by
  rw [primePowFactor, Zsqrtd.norm_mul, norm_pow_gaussian, norm_pow_gaussian, Zsqrtd.norm_conj,
    ← pow_add, Nat.add_sub_of_le ha]

theorem commonPowFactor_dvd_left {P : Type*} (pr : P → GaussianInt) (e a b : P → ℕ) (p : P) :
    commonPowFactor pr e a b p ∣ primePowFactor pr e a p :=
  mul_dvd_mul (pow_dvd_pow _ (min_le_left _ _))
    (pow_dvd_pow _ (Nat.sub_le_sub_left (le_max_left _ _) _))

theorem commonPowFactor_dvd_right {P : Type*} (pr : P → GaussianInt) (e a b : P → ℕ) (p : P) :
    commonPowFactor pr e a b p ∣ primePowFactor pr e b p :=
  mul_dvd_mul (pow_dvd_pow _ (min_le_right _ _))
    (pow_dvd_pow _ (Nat.sub_le_sub_left (le_max_right _ _) _))

theorem min_add_sub_max_add_natAbs {x y e : ℕ} (hx : x ≤ e) (hy : y ≤ e) :
    min x y + (e - max x y) + Int.natAbs ((x : ℤ) - y) = e := by
  omega

theorem norm_commonPowFactor_mul_diff {P : Type*} (pr : P → GaussianInt) (e a b : P → ℕ) (p : P)
    (ha : a p ≤ e p) (hb : b p ≤ e p) :
    (commonPowFactor pr e a b p).norm * (pr p).norm ^ Int.natAbs ((a p : ℤ) - b p) =
      (pr p).norm ^ e p := by
  rw [commonPowFactor, Zsqrtd.norm_mul, norm_pow_gaussian, norm_pow_gaussian, Zsqrtd.norm_conj,
    ← pow_add, ← pow_add, min_add_sub_max_add_natAbs ha hb]

theorem primeFactors_prod_prime_pow {P : Type*} [Fintype P] [DecidableEq P]
    (q : P → ℕ) (hq : ∀ p, (q p).Prime) (hqinj : Function.Injective q)
    (e : P → ℕ) (he : ∀ p, 1 ≤ e p) :
    (∏ p : P, q p ^ e p).primeFactors.card = Fintype.card P := by
  have hset : (∏ p : P, q p ^ e p).primeFactors = Finset.univ.image q := by
    ext r
    simp only [Nat.mem_primeFactors, Finset.mem_image, Finset.mem_univ, true_and]
    have hprod_ne : (∏ p : P, q p ^ e p) ≠ 0 :=
      Finset.prod_ne_zero_iff.mpr (fun p _ => pow_ne_zero _ (hq p).ne_zero)
    constructor
    · rintro ⟨hr, hdvd, _⟩
      obtain ⟨p, _, hrp⟩ := (hr.prime.dvd_finsetProd_iff _).mp hdvd
      have hrq := hr.prime.dvd_of_dvd_pow hrp
      exact ⟨p, ((Nat.prime_dvd_prime_iff_eq hr (hq p)).mp hrq).symm⟩
    · rintro ⟨p, rfl⟩
      refine ⟨hq p, ?_, hprod_ne⟩
      exact dvd_trans (dvd_pow_self (q p) (by have := he p; omega))
        (Finset.dvd_prod_of_mem _ (Finset.mem_univ p))
  rw [hset, Finset.card_image_of_injective _ hqinj, Finset.card_univ]

theorem natAbs_sub_cast_real (x y : ℕ) :
    ((Int.natAbs ((x : ℤ) - (y : ℤ)) : ℕ) : ℝ) = |(x : ℝ) - (y : ℝ)| := by
  rcases le_total x y with h | h
  · have h1 : Int.natAbs ((x : ℤ) - (y : ℤ)) = y - x := by omega
    rw [h1, Nat.cast_sub h, abs_of_nonpos (sub_nonpos.mpr (by exact_mod_cast h)), neg_sub]
  · have h1 : Int.natAbs ((x : ℤ) - (y : ℤ)) = x - y := by omega
    rw [h1, Nat.cast_sub h, abs_of_nonneg (sub_nonneg.mpr (by exact_mod_cast h))]

/-- **Circle Theorem (Prime-Distinct Rankin Bound, Round 8 Theorem 1).**
For distinct Gaussian integers `z i = g * u i * ∏ p, π_p^(a i p) * conj(π_p)^(e p - a i p)`
(`e p ≥ 1`, arbitrary prime powers) with short chords `N(z i - z j)^2 < N(z i)`, the cluster size
is at most `#P + 1`, completely independent of all prime-power exponents `e p`. -/
theorem gaussian_prime_distinct_rankin {P κ : Type*} [Fintype P] [Fintype κ]
    (pr : P → GaussianInt) (hpr : ∀ p, 1 < (pr p).norm)
    (e : P → ℕ) (he : ∀ p, 1 ≤ e p)
    (g : GaussianInt) (hg : g ≠ 0) (u : κ → GaussianInt) (hu : ∀ i, IsUnit (u i))
    (a : κ → P → ℕ) (ha : ∀ i p, a i p ≤ e p) (z : κ → GaussianInt)
    (hz : ∀ i, z i = g * u i * ∏ p, primePowFactor pr e (a i) p)
    (hinj : Function.Injective z)
    (hchord : ∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm) :
    Fintype.card κ ≤ Fintype.card P + 1 := by
  have hpr_pos : ∀ p, (0 : ℝ) < ((pr p).norm : ℝ) := fun p => by
    exact_mod_cast lt_trans one_pos (hpr p)
  have hlog_nonneg : ∀ p, 0 ≤ Real.log ((pr p).norm : ℝ) := fun p =>
    Real.log_nonneg (by exact_mod_cast (hpr p).le)
  let w : P → ℝ := fun p => (e p : ℝ) * Real.log ((pr p).norm : ℝ)
  have hw : ∀ p, 0 ≤ w p := fun p => mul_nonneg (Nat.cast_nonneg _) (hlog_nonneg p)
  refine exponent_box_cluster_bound w hw e he a ha ?_
  intro i j hij
  let Gij : GaussianInt := g * ∏ p, commonPowFactor pr e (a i) (a j) p
  have hGi : Gij ∣ z i := by
    rw [hz i, show g * u i * ∏ p, primePowFactor pr e (a i) p =
      (g * ∏ p, primePowFactor pr e (a i) p) * u i by ring]
    exact dvd_mul_of_dvd_left (mul_dvd_mul_left g
      (Finset.prod_dvd_prod_of_dvd _ _ (fun p _ => commonPowFactor_dvd_left pr e (a i) (a j) p))) _
  have hGj : Gij ∣ z j := by
    rw [hz j, show g * u j * ∏ p, primePowFactor pr e (a j) p =
      (g * ∏ p, primePowFactor pr e (a j) p) * u j by ring]
    exact dvd_mul_of_dvd_left (mul_dvd_mul_left g
      (Finset.prod_dvd_prod_of_dvd _ _ (fun p _ => commonPowFactor_dvd_right pr e (a i) (a j) p))) _
  have hGle : g.norm * (∏ p, (commonPowFactor pr e (a i) (a j) p).norm) ≤ (z i - z j).norm := by
    have h := norm_le_of_dvd (dvd_sub hGi hGj) (sub_ne_zero.mpr (hinj.ne hij))
    rwa [Zsqrtd.norm_mul, norm_finset_prod] at h
  have hAD : (∏ p, (commonPowFactor pr e (a i) (a j) p).norm) *
      (∏ p, (pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p)) = ∏ p, (pr p).norm ^ e p := by
    rw [← Finset.prod_mul_distrib]
    exact Finset.prod_congr rfl (fun p _ => norm_commonPowFactor_mul_diff pr e (a i) (a j) p
      (ha i p) (ha j p))
  have hzn : (z i).norm = g.norm * ((∏ p, (commonPowFactor pr e (a i) (a j) p).norm) *
      (∏ p, (pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p))) := by
    rw [hz i, Zsqrtd.norm_mul, Zsqrtd.norm_mul, norm_of_isUnit (hu i), norm_finset_prod, hAD]
    have h1 : (∏ p, (primePowFactor pr e (a i) p).norm) = ∏ p, (pr p).norm ^ e p :=
      Finset.prod_congr rfl (fun p _ => norm_primePowFactor pr e (a i) p (ha i p))
    rw [h1]
    ring
  have hg1 : 1 ≤ g.norm := by have := GaussianInt.norm_pos.mpr hg; omega
  have hA1 : 1 ≤ ∏ p, (commonPowFactor pr e (a i) (a j) p).norm := by
    have hpos : ∀ p, 0 < (commonPowFactor pr e (a i) (a j) p).norm := by
      intro p
      rw [commonPowFactor, Zsqrtd.norm_mul, norm_pow_gaussian, norm_pow_gaussian, Zsqrtd.norm_conj]
      exact mul_pos (pow_pos (lt_trans one_pos (hpr p)) _) (pow_pos (lt_trans one_pos (hpr p)) _)
    have := Finset.prod_pos (s := Finset.univ) (fun p _ => hpos p)
    omega
  have hAltD : ∏ p, (commonPowFactor pr e (a i) (a j) p).norm <
      ∏ p, (pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p) :=
    int_chord_core _ _ _ _ _ hg1 hA1 hGle (hchord i j hij) hzn
  have hDpos : 0 < ∏ p, (pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p) :=
    Finset.prod_pos (fun p _ => pow_pos (lt_trans one_pos (hpr p)) _)
  have hNltD2 : ∏ p, (pr p).norm ^ e p <
      (∏ p, (pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p)) ^ 2 := by
    rw [← hAD, sq]
    exact mul_lt_mul_of_pos_right hAltD hDpos
  have hNposR : (0 : ℝ) < ((∏ p, (pr p).norm ^ e p : ℤ) : ℝ) := by
    rw [Int.cast_prod]
    exact Finset.prod_pos (fun p _ => by
      rw [Int.cast_pow]; exact pow_pos (hpr_pos p) _)
  have hltR : ((∏ p, (pr p).norm ^ e p : ℤ) : ℝ) <
      (((∏ p, (pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p) : ℤ) : ℝ)) ^ 2 := by
    exact_mod_cast hNltD2
  have hlog := Real.log_lt_log hNposR hltR
  rw [Real.log_pow, Int.cast_prod, Int.cast_prod,
    Real.log_prod (fun p _ => by rw [Int.cast_pow]; exact pow_ne_zero _ (hpr_pos p).ne'),
    Real.log_prod (fun p _ => by rw [Int.cast_pow]; exact pow_ne_zero _ (hpr_pos p).ne')] at hlog
  have hL : (∑ p, Real.log (((pr p).norm ^ e p : ℤ) : ℝ)) = ∑ p, w p := by
    apply Finset.sum_congr rfl
    intro p _
    rw [Int.cast_pow, Real.log_pow]
  have hR : (∑ p, Real.log (((pr p).norm ^ Int.natAbs ((a i p : ℤ) - a j p) : ℤ) : ℝ)) =
      ∑ p, w p * |(a i p : ℝ) - (a j p : ℝ)| / (e p : ℝ) := by
    apply Finset.sum_congr rfl
    intro p _
    have hep : (e p : ℝ) ≠ 0 := by
      exact_mod_cast (show e p ≠ 0 by have := he p; omega)
    rw [Int.cast_pow, Real.log_pow, natAbs_sub_cast_real]
    dsimp [w]
    field_simp [hep]
  rw [hL, hR] at hlog
  push_cast at hlog
  linarith

/-- **Circle Theorem with `ω(N_prim) = N_prim.primeFactors.card`.** -/
theorem gaussian_prime_distinct_rankin_primeFactors {P κ : Type*} [Fintype P] [DecidableEq P]
    [Fintype κ]
    (pr : P → GaussianInt) (q : P → ℕ) (hq : ∀ p, (q p).Prime) (hqinj : Function.Injective q)
    (hprq : ∀ p, (pr p).norm = q p) (e : P → ℕ) (he : ∀ p, 1 ≤ e p)
    (g : GaussianInt) (hg : g ≠ 0) (u : κ → GaussianInt) (hu : ∀ i, IsUnit (u i))
    (a : κ → P → ℕ) (ha : ∀ i p, a i p ≤ e p) (z : κ → GaussianInt)
    (hz : ∀ i, z i = g * u i * ∏ p, primePowFactor pr e (a i) p)
    (hinj : Function.Injective z)
    (hchord : ∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm) :
    (∀ i, (z i).norm = g.norm * ((∏ p, q p ^ e p : ℕ) : ℤ)) ∧
      Fintype.card κ ≤ (∏ p, q p ^ e p).primeFactors.card + 1 := by
  have hpr : ∀ p, 1 < (pr p).norm := fun p => by
    rw [hprq]; exact_mod_cast (hq p).one_lt
  refine ⟨fun i => ?_, ?_⟩
  · rw [hz i, Zsqrtd.norm_mul, Zsqrtd.norm_mul, norm_of_isUnit (hu i), norm_finset_prod]
    have h1 : (∏ p, (primePowFactor pr e (a i) p).norm) = ∏ p, ((q p : ℤ) ^ e p) :=
      Finset.prod_congr rfl (fun p _ => by rw [norm_primePowFactor pr e (a i) p (ha i p), hprq])
    rw [h1]
    push_cast
    ring
  · rw [primeFactors_prod_prime_pow q hq hqinj e he]
    exact gaussian_prime_distinct_rankin pr hpr e he g hg u hu a ha z hz hinj hchord

/-- **Circle Theorem, subarc form (`M ≤ s * (K + 1)`).** -/
theorem gaussian_prime_distinct_subarc_bound {κ : Type*} [Fintype κ] {s K : ℕ}
    (z : κ → GaussianInt) (hinj : Function.Injective z) (c : κ → Fin s)
    (hchord : ∀ i j, c i = c j → i ≠ j → (z i - z j).norm ^ 2 < (z i).norm)
    (hclass : ∀ k : Fin s, ∃ (Pk : Type) (_ : Fintype Pk)
        (pr : Pk → GaussianInt) (e : Pk → ℕ) (g : GaussianInt)
        (u : κ → GaussianInt) (a : κ → Pk → ℕ),
        Fintype.card Pk ≤ K ∧ (∀ p, 1 < (pr p).norm) ∧ (∀ p, 1 ≤ e p) ∧ g ≠ 0 ∧
        ∀ i, c i = k → IsUnit (u i) ∧ (∀ p, a i p ≤ e p) ∧
          z i = g * u i * ∏ p, primePowFactor pr e (a i) p) :
    Fintype.card κ ≤ s * (K + 1) := by
  classical
  apply card_le_of_class_bound c
  intro k
  obtain ⟨Pk, hP, pr, e, g, u, a, hcard, hpr, he, hg, hzk⟩ := hclass k
  have h := gaussian_prime_distinct_rankin (κ := {i // c i = k}) pr hpr e he g hg
    (fun i => u i) (fun i => (hzk i i.2).1) (fun i => a i) (fun i => (hzk i i.2).2.1)
    (fun i => z i) (fun i => (hzk i i.2).2.2) (fun x y hxy => Subtype.ext (hinj hxy))
    (fun x y hxy => hchord x y (x.2.trans y.2.symm) (fun h => hxy (Subtype.ext h)))
  rw [Fintype.card_subtype] at h
  omega

/-- **Prime-power sharpness witness (`N = 5^3 = 125`, `ω = 1`, `Ω = 3`).**
`z_0 = 2 + 11i = (2+i)^3` and `z_1 = 5 + 10i = i * (2+i)^1 * (2-i)^2` satisfy every hypothesis of
`gaussian_prime_distinct_rankin` across distinct unit classes and an interior exponent (`a_1 = 1`),
attaining `M = 2 = ω + 1 < Ω + 1 = 4`. -/
theorem sharp_prime_power_example :
    let z : Fin 2 → GaussianInt := ![⟨2, 11⟩, ⟨5, 10⟩]
    let pr : Fin 1 → GaussianInt := ![⟨2, 1⟩]
    let e : Fin 1 → ℕ := ![3]
    let u : Fin 2 → GaussianInt := ![1, ⟨0, 1⟩]
    let a : Fin 2 → Fin 1 → ℕ := ![![3], ![1]]
    Function.Injective z ∧
      (∀ i, IsUnit (u i)) ∧
      (∀ i p, a i p ≤ e p) ∧
      (∀ i, z i = 1 * u i * ∏ p, primePowFactor pr e (a i) p) ∧
      (∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm) ∧
      (∀ i, (z i).norm = 125) ∧
      (125 : ℕ).primeFactors.card = 1 ∧
      ArithmeticFunction.cardFactors 125 = 3 := by
  intro z pr e u a
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro i j hij
    fin_cases i <;> fin_cases j <;> simp_all [z]
  · intro i
    fin_cases i
    · exact isUnit_one
    · rw [← Zsqrtd.norm_eq_one_iff' (by norm_num)]; decide
  · intro i p
    fin_cases i <;> fin_cases p <;> decide
  · intro i
    fin_cases i
    · decide
    · decide
  · decide
  · intro i
    fin_cases i <;> decide
  · have h125 : (125 : ℕ) = ∏ p : Fin 1, (![5] p) ^ (![3] p) := by decide
    rw [h125, primeFactors_prod_prime_pow ![5] (fun p => by fin_cases p; decide)
      (fun i j _ => by fin_cases i; fin_cases j; rfl) ![3] (fun p => by fin_cases p; decide),
      Fintype.card_fin]
  · have h125 : (125 : ℕ) = 5 * (5 * 5) := by norm_num
    have hp5 : Nat.Prime 5 := by decide
    rw [h125, ArithmeticFunction.cardFactors_mul (by norm_num) (by norm_num),
      ArithmeticFunction.cardFactors_mul (by norm_num) (by norm_num),
      ArithmeticFunction.cardFactors_apply_prime hp5]

end CirclePrimeDistinct

/-! ## 4. Hyperbola Divisor Theorem: `M ≤ s * (ω(N) + 1)` -/

section HyperbolaPrimeDistinct

theorem two_mul_min_add_natAbs (x y : ℕ) :
    2 * min x y + Int.natAbs ((x : ℤ) - y) = x + y := by
  omega

theorem int_pow_four_eq_natAbs_pow_four (x : ℤ) : x ^ 4 = (x.natAbs : ℤ) ^ 4 := by
  have h2 : x ^ 2 = (x.natAbs : ℤ) ^ 2 := by rw [Int.natAbs_sq]
  calc x ^ 4 = (x ^ 2) ^ 2 := by ring
    _ = ((x.natAbs : ℤ) ^ 2) ^ 2 := by rw [h2]
    _ = (x.natAbs : ℤ) ^ 4 := by ring

/-- **Hyperbola Divisor Theorem (Prime-Distinct Rankin Bound, Round 8 Theorem 1B).**
Distinct divisors `d i = ∏ p, q_p^(a i p)` of `N = ∏ p, q_p^(e p)` (`q_p > 1`, `e_p ≥ 1`)
satisfying `(d i - d j)^4 * N < (d i * d j)^2` (the exact integer form of
`|d i - d j| < √(d i d j) N^(-1/4)`) number at most `#P + 1`, completely independent of `e p`. -/
theorem hyperbola_prime_distinct_rankin {P κ : Type*} [Fintype P] [Fintype κ]
    (q : P → ℕ) (hq : ∀ p, 1 < q p) (e : P → ℕ) (he : ∀ p, 1 ≤ e p)
    (a : κ → P → ℕ) (ha : ∀ i p, a i p ≤ e p) (d : κ → ℕ)
    (hd : ∀ i, d i = ∏ p, q p ^ a i p) (hinj : Function.Injective d)
    (hgap : ∀ i j, i ≠ j →
      ((d i : ℤ) - (d j : ℤ)) ^ 4 * ((∏ p, q p ^ e p : ℕ) : ℤ) <
        ((d i : ℤ) * (d j : ℤ)) ^ 2) :
    Fintype.card κ ≤ Fintype.card P + 1 := by
  have hq_pos : ∀ p, (0 : ℝ) < (q p : ℝ) := fun p => by
    exact_mod_cast lt_trans one_pos (hq p)
  have hlog_nonneg : ∀ p, 0 ≤ Real.log (q p : ℝ) := fun p =>
    Real.log_nonneg (by exact_mod_cast (hq p).le)
  let w : P → ℝ := fun p => (e p : ℝ) * Real.log (q p : ℝ)
  have hw : ∀ p, 0 ≤ w p := fun p => mul_nonneg (Nat.cast_nonneg _) (hlog_nonneg p)
  refine exponent_box_cluster_bound w hw e he a ha ?_
  intro i j hij
  let g : ℕ := ∏ p, q p ^ min (a i p) (a j p)
  let D : ℕ := ∏ p, q p ^ Int.natAbs ((a i p : ℤ) - a j p)
  let N : ℕ := ∏ p, q p ^ e p
  have hgi : g ∣ d i := by
    rw [hd i]
    exact Finset.prod_dvd_prod_of_dvd _ _ (fun p _ => pow_dvd_pow _ (min_le_left _ _))
  have hgj : g ∣ d j := by
    rw [hd j]
    exact Finset.prod_dvd_prod_of_dvd _ _ (fun p _ => pow_dvd_pow _ (min_le_right _ _))
  have hgdvd : (g : ℤ) ∣ (d i : ℤ) - (d j : ℤ) :=
    dvd_sub (Int.natCast_dvd_natCast.mpr hgi) (Int.natCast_dvd_natCast.mpr hgj)
  have hne : (d i : ℤ) - (d j : ℤ) ≠ 0 := by
    intro h0
    exact hinj.ne hij (by exact_mod_cast sub_eq_zero.mp h0)
  have hgle : g ≤ Int.natAbs ((d i : ℤ) - (d j : ℤ)) :=
    Nat.le_of_dvd (Int.natAbs_pos.mpr hne) (Int.natCast_dvd.mp hgdvd)
  have hg4le : (g : ℤ) ^ 4 ≤ ((d i : ℤ) - (d j : ℤ)) ^ 4 := by
    conv_rhs => rw [int_pow_four_eq_natAbs_pow_four]
    exact pow_le_pow_left₀ (Nat.cast_nonneg _) (by exact_mod_cast hgle) 4
  have hg2D : g ^ 2 * D = d i * d j := by
    rw [hd i, hd j]
    dsimp [g, D]
    rw [← Finset.prod_pow, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
    apply Finset.prod_congr rfl
    intro p _
    rw [← pow_mul, mul_comm (min _ _) 2, ← pow_add, ← pow_add, two_mul_min_add_natAbs]
  have hNpos : (0 : ℤ) ≤ (N : ℤ) := Nat.cast_nonneg _
  have hg4N : (g : ℤ) ^ 4 * (N : ℤ) < (g : ℤ) ^ 4 * (D : ℤ) ^ 2 := by
    calc (g : ℤ) ^ 4 * (N : ℤ)
        ≤ ((d i : ℤ) - (d j : ℤ)) ^ 4 * (N : ℤ) := mul_le_mul_of_nonneg_right hg4le hNpos
      _ < ((d i : ℤ) * (d j : ℤ)) ^ 2 := hgap i j hij
      _ = ((g : ℤ) ^ 2 * (D : ℤ)) ^ 2 := by exact_mod_cast congrArg (· ^ 2) hg2D.symm
      _ = (g : ℤ) ^ 4 * (D : ℤ) ^ 2 := by ring
  have hgpos : 0 < g := Finset.prod_pos (fun p _ => pow_pos (lt_trans one_pos (hq p)) _)
  have hg4pos : (0 : ℤ) < (g : ℤ) ^ 4 := pow_pos (by exact_mod_cast hgpos) 4
  have hNltD2 : N < D ^ 2 := by
    have : (N : ℤ) < (D : ℤ) ^ 2 := lt_of_mul_lt_mul_left hg4N hg4pos.le
    exact_mod_cast this
  have hNposR : (0 : ℝ) < (N : ℝ) := by
    exact_mod_cast Finset.prod_pos (s := Finset.univ)
      (fun p _ => pow_pos (lt_trans one_pos (hq p)) (e p))
  have hlog := Real.log_lt_log hNposR (show (N : ℝ) < (D : ℝ) ^ 2 by exact_mod_cast hNltD2)
  rw [Real.log_pow] at hlog
  dsimp [N, D] at hlog
  rw [Nat.cast_prod, Nat.cast_prod,
    Real.log_prod (fun p _ => by rw [Nat.cast_pow]; exact pow_ne_zero _ (hq_pos p).ne'),
    Real.log_prod (fun p _ => by rw [Nat.cast_pow]; exact pow_ne_zero _ (hq_pos p).ne')] at hlog
  have hL : (∑ p, Real.log ((q p ^ e p : ℕ) : ℝ)) = ∑ p, w p := by
    apply Finset.sum_congr rfl
    intro p _
    rw [Nat.cast_pow, Real.log_pow]
  have hR : (∑ p, Real.log ((q p ^ Int.natAbs ((a i p : ℤ) - a j p) : ℕ) : ℝ)) =
      ∑ p, w p * |(a i p : ℝ) - (a j p : ℝ)| / (e p : ℝ) := by
    apply Finset.sum_congr rfl
    intro p _
    have hep : (e p : ℝ) ≠ 0 := by
      exact_mod_cast (show e p ≠ 0 by have := he p; omega)
    rw [Nat.cast_pow, Real.log_pow, natAbs_sub_cast_real]
    dsimp [w]
    field_simp [hep]
  rw [hL, hR] at hlog
  linarith

/-- **Hyperbola Divisor Theorem with `ω(N) = N.primeFactors.card`.** -/
theorem hyperbola_prime_distinct_rankin_primeFactors {P κ : Type*} [Fintype P] [DecidableEq P]
    [Fintype κ]
    (q : P → ℕ) (hq : ∀ p, (q p).Prime) (hqinj : Function.Injective q)
    (e : P → ℕ) (he : ∀ p, 1 ≤ e p)
    (a : κ → P → ℕ) (ha : ∀ i p, a i p ≤ e p) (d : κ → ℕ)
    (hd : ∀ i, d i = ∏ p, q p ^ a i p) (hinj : Function.Injective d)
    (hgap : ∀ i j, i ≠ j →
      ((d i : ℤ) - (d j : ℤ)) ^ 4 * ((∏ p, q p ^ e p : ℕ) : ℤ) <
        ((d i : ℤ) * (d j : ℤ)) ^ 2) :
    Fintype.card κ ≤ (∏ p, q p ^ e p).primeFactors.card + 1 := by
  rw [primeFactors_prod_prime_pow q hq hqinj e he]
  exact hyperbola_prime_distinct_rankin q (fun p => (hq p).one_lt) e he a ha d hd hinj hgap

/-- **Short-interval form:** divisors `d i ≥ X` with `(d i - d j)^4 * N < X^4` (i.e. inside an
interval of length `< X N^(-1/4)`) number at most `#P + 1`. -/
theorem hyperbola_short_interval_rankin {P κ : Type*} [Fintype P] [Fintype κ]
    (q : P → ℕ) (hq : ∀ p, 1 < q p) (e : P → ℕ) (he : ∀ p, 1 ≤ e p)
    (a : κ → P → ℕ) (ha : ∀ i p, a i p ≤ e p) (d : κ → ℕ)
    (hd : ∀ i, d i = ∏ p, q p ^ a i p) (hinj : Function.Injective d)
    (X : ℕ) (hX : ∀ i, X ≤ d i)
    (hgap : ∀ i j, i ≠ j →
      ((d i : ℤ) - (d j : ℤ)) ^ 4 * ((∏ p, q p ^ e p : ℕ) : ℤ) < (X : ℤ) ^ 4) :
    Fintype.card κ ≤ Fintype.card P + 1 := by
  refine hyperbola_prime_distinct_rankin q hq e he a ha d hd hinj (fun i j hij => ?_)
  have hX2 : (X : ℤ) ^ 2 ≤ (d i : ℤ) * (d j : ℤ) := by
    rw [sq]
    exact mul_le_mul (by exact_mod_cast hX i) (by exact_mod_cast hX j)
      (Nat.cast_nonneg _) (Nat.cast_nonneg _)
  have hX4 : (X : ℤ) ^ 4 ≤ ((d i : ℤ) * (d j : ℤ)) ^ 2 := by
    have : (X : ℤ) ^ 4 = ((X : ℤ) ^ 2) ^ 2 := by ring
    rw [this]
    exact pow_le_pow_left₀ (sq_nonneg _) hX2 2
  exact lt_of_lt_of_le (hgap i j hij) hX4

/-- **Subinterval form:** `s` subintervals of length `< X N^(-1/4)` contain at most
`s * (#P + 1)` divisors. -/
theorem hyperbola_subinterval_rankin {P κ : Type*} [Fintype P] [Fintype κ] {s : ℕ}
    (q : P → ℕ) (hq : ∀ p, 1 < q p) (e : P → ℕ) (he : ∀ p, 1 ≤ e p)
    (a : κ → P → ℕ) (ha : ∀ i p, a i p ≤ e p) (d : κ → ℕ)
    (hd : ∀ i, d i = ∏ p, q p ^ a i p) (hinj : Function.Injective d)
    (c : κ → Fin s)
    (hgap : ∀ i j, c i = c j → i ≠ j →
      ((d i : ℤ) - (d j : ℤ)) ^ 4 * ((∏ p, q p ^ e p : ℕ) : ℤ) <
        ((d i : ℤ) * (d j : ℤ)) ^ 2) :
    Fintype.card κ ≤ s * (Fintype.card P + 1) := by
  classical
  apply card_le_of_class_bound c
  intro k
  have h := hyperbola_prime_distinct_rankin (κ := {i // c i = k}) q hq e he
    (fun i => a i) (fun i => ha i) (fun i => d i) (fun i => hd i)
    (fun x y hxy => Subtype.ext (hinj hxy))
    (fun x y hxy => hgap x y (x.2.trans y.2.symm) (fun h => hxy (Subtype.ext h)))
  rwa [Fintype.card_subtype] at h

/-- **Hyperbola non-vacuity witness on prime-power `N = 2^3 * 3^2 = 72` (`ω = 2, Ω = 5`).**
Divisors `8` and `9` satisfy `(9 - 8)^4 * 72 = 72 < (8 * 9)^2 = 5184`. -/
theorem hyperbola_prime_power_example :
    let q : Fin 2 → ℕ := ![2, 3]
    let e : Fin 2 → ℕ := ![3, 2]
    let d : Fin 2 → ℕ := ![8, 9]
    let a : Fin 2 → Fin 2 → ℕ := ![![3, 0], ![0, 2]]
    Function.Injective d ∧
      (∀ i p, a i p ≤ e p) ∧
      (∀ i, d i = ∏ p, q p ^ a i p) ∧
      (∀ i j, i ≠ j →
        ((d i : ℤ) - (d j : ℤ)) ^ 4 * ((∏ p, q p ^ e p : ℕ) : ℤ) <
          ((d i : ℤ) * (d j : ℤ)) ^ 2) ∧
      (∏ p, q p ^ e p) = 72 := by
  intro q e d a
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro i j hij
    fin_cases i <;> fin_cases j <;> simp_all [d]
  · intro i p
    fin_cases i <;> fin_cases p <;> decide
  · intro i
    fin_cases i <;> decide
  · decide
  · decide

/-- **Hyperbola sharpness witness (`N = 2`, `ω = 1`, `M = 2 = ω + 1`).**
Divisors `1` and `2` satisfy `(2 - 1)^4 * 2 = 2 < (1 * 2)^2 = 4`. -/
theorem hyperbola_sharp_example :
    let q : Fin 1 → ℕ := ![2]
    let e : Fin 1 → ℕ := ![1]
    let d : Fin 2 → ℕ := ![1, 2]
    let a : Fin 2 → Fin 1 → ℕ := ![![0], ![1]]
    Function.Injective d ∧
      (∀ i p, a i p ≤ e p) ∧
      (∀ i, d i = ∏ p, q p ^ a i p) ∧
      (∀ i j, i ≠ j →
        ((d i : ℤ) - (d j : ℤ)) ^ 4 * ((∏ p, q p ^ e p : ℕ) : ℤ) <
          ((d i : ℤ) * (d j : ℤ)) ^ 2) := by
  intro q e d a
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro i j hij
    fin_cases i <;> fin_cases j <;> simp_all [d]
  · intro i p
    fin_cases i <;> fin_cases p <;> decide
  · intro i
    fin_cases i <;> decide
  · decide

end HyperbolaPrimeDistinct

end GaussianChain.PrimeDistinctRankin

#print axioms GaussianChain.PrimeDistinctRankin.abs_sub_le_one_sub_mul
#print axioms GaussianChain.PrimeDistinctRankin.unitInterval_mul_le
#print axioms GaussianChain.PrimeDistinctRankin.box_obtuse_cluster_bound
#print axioms GaussianChain.PrimeDistinctRankin.exponent_box_cluster_bound
#print axioms GaussianChain.PrimeDistinctRankin.gaussian_prime_distinct_rankin
#print axioms GaussianChain.PrimeDistinctRankin.gaussian_prime_distinct_rankin_primeFactors
#print axioms GaussianChain.PrimeDistinctRankin.gaussian_prime_distinct_subarc_bound
#print axioms GaussianChain.PrimeDistinctRankin.sharp_prime_power_example
#print axioms GaussianChain.PrimeDistinctRankin.hyperbola_prime_distinct_rankin
#print axioms GaussianChain.PrimeDistinctRankin.hyperbola_prime_distinct_rankin_primeFactors
#print axioms GaussianChain.PrimeDistinctRankin.hyperbola_short_interval_rankin
#print axioms GaussianChain.PrimeDistinctRankin.hyperbola_subinterval_rankin
#print axioms GaussianChain.PrimeDistinctRankin.hyperbola_prime_power_example
#print axioms GaussianChain.PrimeDistinctRankin.hyperbola_sharp_example
