import Mathlib

/-!
# Obtuse simplices, split-prime bucket collisions, and partition collision bounds

Lean companion to `docs/zi_growing_dim_and_squarefree_frontier.md` (Theorems 1 and 2) and to
`docs/fresh_audit_and_new_routes.md` (Proposition 1.1, split-prime buckets).

## What is formalized here (no `sorry`, no custom axioms)

1. **Rankin's obtuse-simplex bound** (`rankin_obtuse_simplex`): in a finite-dimensional real
   inner product space, a family of vectors with pairwise strictly negative inner products has
   at most `finrank + 1` members.
2. **Threshold-layer vectors** (`inner_layerVec`, `layer_cluster_bound`): a family of subsets
   `S i` of a weighted finite layer set whose pairwise cut weight exceeds the agreement weight
   has at most `#layers + 1` members.
3. **Theorem 1 on `ℤ[i]`** (`gaussian_obtuse_cluster_bound`,
   `gaussian_obtuse_cluster_bound_cardFactors`, `gaussian_subarc_bound`): distinct Gaussian
   integers `z i = g * u i * ∏ ℓ (π_ℓ or conj π_ℓ)` (common factor `g`, units `u i`; this is the
   threshold-layer factorization of a cluster on a circle after removing its common Gaussian gcd)
   whose pairwise chords satisfy `N(z i - z j)^2 < N(z i)` (i.e. `|z i - z j| < R^{1/2}` on the
   circle `|z| = R`) number at most `#layers + 1`; when every `N(π_ℓ)` is a rational prime this is
   `Ω(N_prim) + 1`, and with `s` chord-classes (subarcs) the bound is `s * (Ω + 1)`.
   `sharp_two_point_example` shows the hypotheses are satisfiable and the bound is attained.
4. **Split-prime bucket collisions (Prop 1.1)** (`card_normFiber_le`,
   `natCast_dvd_of_redPair_eq`, `split_prime_cofactor_dvd`, `split_prime_collision_count`):
   for an odd prime `p` with `κ^2 = -1` in `ZMod p` and `N(π) = p`, points
   `z i = π^(s i) * conj(π)^(e - s i) * u i` with `p ∤ N(u i) = n0` fall into at most
   `(e+1)(p-1)` buckets; two points in the same bucket have `p ∣ c` for **every** factorization
   `z i - z j = g * c` with `g ∣ z i` (in particular for the gcd cofactor `c_ij`), and the number
   of such ordered pairs is at least `2 * Emin M ((e+1)(p-1))`.
5. **Exact collision minimum and partition inequality (Theorem 2 inputs)**
   (`two_mul_Emin_le_offDiag`, `Emin_ge_real`, `Emin_partition_ge`, `layercake_bound`,
   `largest_prime_partition_closure`): `Emin M q = q * C(⌊M/q⌋, 2) + (M % q) ⌊M/q⌋` is a lower
   bound for colliding unordered pairs, `Emin M q ≥ M^2/(2q) - M/2`,
   `Emin a m + Emin b m ≥ (a+b)^2/(4m) - (a+b)/2`, the layer-cake bound
   `∑_{i,j ∈ A} d_ij ≤ (|A|^2/2)(W - w_{ℓ₀})` when layer `ℓ₀` is constant on `A`, and the algebraic
   closure of inequality (1.6).

## Deferred (not formalized here)

* The existence of the threshold-layer factorization for an arbitrary cluster (unique
  factorization in `ℤ[i]` plus removal of inert/ramified primes); it enters as the structural
  hypothesis `hz`.
* The archimedean step `log|c_ij| ≤ δ_ij/2 + log C` and the Mertens-type asymptotics that turn
  `largest_prime_partition_closure` into the `o(1)` statements (1.4)–(1.5).
-/

namespace GaussianChain.ObtuseSimplexAndSmoothness

open scoped BigOperators
open Finset

/-! ## 1. Rankin's obtuse-simplex bound -/

section Rankin

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- If `w` has strictly negative inner product with every `v i`, and the `v i` are pairwise
non-acute, then the `v i` are linearly independent. -/
theorem linearIndependent_of_obtuse_anchor {ι : Type*} [Fintype ι]
    (v : ι → V) (w : V)
    (hw : ∀ i, inner ℝ w (v i) < 0)
    (hob : ∀ i j, i ≠ j → inner ℝ (v i) (v j) ≤ 0) :
    LinearIndependent ℝ v := by
  classical
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have hsplit : ∀ i, g i = max (g i) 0 - max (-g i) 0 := by
    intro i
    rcases le_total 0 (g i) with h | h
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
  have hprod : ∀ i, max (g i) 0 * max (-g i) 0 = 0 := by
    intro i
    rcases le_total 0 (g i) with h | h
    · rw [max_eq_right (by linarith : -g i ≤ 0)]; ring
    · rw [max_eq_right h]; ring
  have hxy : ∑ i, max (g i) 0 • v i = ∑ i, max (-g i) 0 • v i := by
    have h0 : ∑ i, g i • v i = ∑ i, max (g i) 0 • v i - ∑ i, max (-g i) 0 • v i := by
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl (fun i _ => by rw [← sub_smul, ← hsplit i])
    rw [hg] at h0
    exact (sub_eq_zero.mp h0.symm)
  have hxx : inner ℝ (∑ i, max (g i) 0 • v i) (∑ i, max (g i) 0 • v i) ≤ 0 := by
    calc inner ℝ (∑ i, max (g i) 0 • v i) (∑ i, max (g i) 0 • v i)
        = inner ℝ (∑ i, max (g i) 0 • v i) (∑ i, max (-g i) 0 • v i) := by
          conv_rhs => rw [← hxy]
      _ = ∑ j, ∑ i, max (-g j) 0 * (max (g i) 0 * inner ℝ (v i) (v j)) := by
          simp only [sum_inner, inner_sum, real_inner_smul_left, real_inner_smul_right]
      _ ≤ 0 := by
          apply Finset.sum_nonpos
          intro j _
          apply Finset.sum_nonpos
          intro i _
          by_cases hij : i = j
          · subst hij
            rw [← mul_assoc, mul_comm (max (-g i) 0), hprod i, zero_mul]
          · exact mul_nonpos_of_nonneg_of_nonpos (le_max_right _ _)
              (mul_nonpos_of_nonneg_of_nonpos (le_max_right _ _) (hob i j hij))
  have hx0 : ∑ i, max (g i) 0 • v i = 0 := real_inner_self_nonpos.mp hxx
  have hy0 : ∑ i, max (-g i) 0 • v i = 0 := hxy ▸ hx0
  have hzero : ∀ (a : ι → ℝ), (∀ i, 0 ≤ a i) → ∑ i, a i • v i = 0 → ∀ i, a i = 0 := by
    intro a ha hsum i
    have hin : ∑ k, a k * inner ℝ w (v k) = 0 := by
      have := congrArg (fun x => inner ℝ w x) hsum
      simpa only [inner_sum, real_inner_smul_right, inner_zero_right] using this
    have hterm := (Finset.sum_eq_zero_iff_of_nonpos
      (fun k _ => mul_nonpos_of_nonneg_of_nonpos (ha k) (hw k).le)).mp hin i (Finset.mem_univ i)
    rcases mul_eq_zero.mp hterm with h | h
    · exact h
    · exact absurd h (hw i).ne
  intro i
  rw [hsplit i, hzero _ (fun k => le_max_right _ _) hx0 i,
    hzero _ (fun k => le_max_right _ _) hy0 i, sub_zero]

/-- **Rankin's obtuse-simplex bound** for `Fin M`-indexed families. -/
theorem rankin_obtuse_simplex_fin [FiniteDimensional ℝ V] {M : ℕ} (v : Fin M → V)
    (hob : ∀ i j, i ≠ j → inner ℝ (v i) (v j) < 0) :
    M ≤ Module.finrank ℝ V + 1 := by
  rcases Nat.eq_zero_or_pos M with hM | hM
  · omega
  · obtain ⟨k, rfl⟩ : ∃ k, M = k + 1 := ⟨M - 1, by omega⟩
    have hli : LinearIndependent ℝ (fun i : Fin k => v i.succ) :=
      linearIndependent_of_obtuse_anchor _ (v 0)
        (fun i => hob 0 i.succ (Fin.succ_ne_zero i).symm)
        (fun i j hij => (hob i.succ j.succ (fun h => hij (Fin.succ_injective _ h))).le)
    have h := hli.fintype_card_le_finrank
    rw [Fintype.card_fin] at h
    omega

/-- **Rankin's obtuse-simplex bound**: pairwise strictly obtuse vectors in a finite-dimensional
real inner product space number at most `finrank + 1`. -/
theorem rankin_obtuse_simplex [FiniteDimensional ℝ V] {ι : Type*} [Fintype ι] (v : ι → V)
    (hob : ∀ i j, i ≠ j → inner ℝ (v i) (v j) < 0) :
    Fintype.card ι ≤ Module.finrank ℝ V + 1 := by
  classical
  let e := Fintype.equivFin ι
  exact rankin_obtuse_simplex_fin (fun k => v (e.symm k))
    (fun a b hab => hob _ _ (fun h => hab (e.symm.injective h)))

/-- Rankin's bound in `EuclideanSpace ℝ (Fin d)`. -/
theorem rankin_euclidean {d M : ℕ} (v : Fin M → EuclideanSpace ℝ (Fin d))
    (hob : ∀ i j, i ≠ j → inner ℝ (v i) (v j) < 0) : M ≤ d + 1 := by
  have h := rankin_obtuse_simplex_fin v hob
  rwa [finrank_euclideanSpace_fin] at h

end Rankin

/-! ## 2. Threshold-layer vectors -/

section Layers

variable {L : Type*} [Fintype L] [DecidableEq L]

/-- Layers on which `S` and `T` agree. -/
def agreeSet (S T : Finset L) : Finset L := univ.filter (fun ℓ => (ℓ ∈ S ↔ ℓ ∈ T))

/-- Layers on which `S` and `T` disagree (the cut). -/
def cutSet (S T : Finset L) : Finset L := univ.filter (fun ℓ => ¬(ℓ ∈ S ↔ ℓ ∈ T))

/-- Agreement weight `W - d(S,T)`. -/
noncomputable def agreeWeight (w : L → ℝ) (S T : Finset L) : ℝ := ∑ ℓ ∈ agreeSet S T, w ℓ

/-- Cut distance `d(S,T)`. -/
noncomputable def cutDist (w : L → ℝ) (S T : Finset L) : ℝ := ∑ ℓ ∈ cutSet S T, w ℓ

theorem mem_agreeSet {S T : Finset L} {ℓ : L} : ℓ ∈ agreeSet S T ↔ (ℓ ∈ S ↔ ℓ ∈ T) := by
  simp [agreeSet]

theorem prod_agree_mul_prod_cut {M : Type*} [CommMonoid M] (S T : Finset L) (f : L → M) :
    (∏ ℓ ∈ agreeSet S T, f ℓ) * ∏ ℓ ∈ cutSet S T, f ℓ = ∏ ℓ, f ℓ :=
  Finset.prod_filter_mul_prod_filter_not _ _ _

theorem agreeWeight_add_cutDist (w : L → ℝ) (S T : Finset L) :
    agreeWeight w S T + cutDist w S T = ∑ ℓ, w ℓ :=
  Finset.sum_filter_add_sum_filter_not _ _ _

/-- `±1` sign of membership. -/
def layerSign (S : Finset L) (ℓ : L) : ℝ := if ℓ ∈ S then 1 else -1

/-- The weighted threshold-layer sign vector `(√w_ℓ · (2·1_{ℓ∈S} - 1))_ℓ`. -/
noncomputable def layerVec (w : L → ℝ) (S : Finset L) : EuclideanSpace ℝ L :=
  WithLp.toLp 2 (fun ℓ => Real.sqrt (w ℓ) * layerSign S ℓ)

theorem real_inner_eq (a b : ℝ) : inner ℝ a b = b * a := by simp

/-- `⟨v_S, v_T⟩ = (W - d) - d`. -/
theorem inner_layerVec (w : L → ℝ) (hw : ∀ ℓ, 0 ≤ w ℓ) (S T : Finset L) :
    inner ℝ (layerVec w S) (layerVec w T) = agreeWeight w S T - cutDist w S T := by
  have key : ∀ ℓ, inner ℝ (Real.sqrt (w ℓ) * layerSign S ℓ) (Real.sqrt (w ℓ) * layerSign T ℓ)
      = if (ℓ ∈ S ↔ ℓ ∈ T) then w ℓ else -w ℓ := by
    intro ℓ
    rw [real_inner_eq]
    have hs := Real.mul_self_sqrt (hw ℓ)
    have e1 : Real.sqrt (w ℓ) * layerSign T ℓ * (Real.sqrt (w ℓ) * layerSign S ℓ)
        = (Real.sqrt (w ℓ) * Real.sqrt (w ℓ)) * (layerSign S ℓ * layerSign T ℓ) := by ring
    rw [e1, hs]
    unfold layerSign
    by_cases hS : ℓ ∈ S <;> by_cases hT : ℓ ∈ T <;> simp [hS, hT]
  calc inner ℝ (layerVec w S) (layerVec w T)
      = ∑ ℓ, inner ℝ (Real.sqrt (w ℓ) * layerSign S ℓ) (Real.sqrt (w ℓ) * layerSign T ℓ) := by
        rw [PiLp.inner_apply]; rfl
    _ = ∑ ℓ, (if (ℓ ∈ S ↔ ℓ ∈ T) then w ℓ else -w ℓ) := Finset.sum_congr rfl (fun ℓ _ => key ℓ)
    _ = agreeWeight w S T - cutDist w S T := by
        rw [Finset.sum_ite, Finset.sum_neg_distrib]; rfl

/-- **Layer-vector reduction.** If every pair of distinct indices has cut weight strictly larger
than agreement weight (equivalently `2 d_ij > W`), there are at most `#layers + 1` indices. -/
theorem layer_cluster_bound {ι : Type*} [Fintype ι] (w : L → ℝ) (hw : ∀ ℓ, 0 ≤ w ℓ)
    (S : ι → Finset L)
    (hcut : ∀ i j, i ≠ j → agreeWeight w (S i) (S j) < cutDist w (S i) (S j)) :
    Fintype.card ι ≤ Fintype.card L + 1 := by
  have h := rankin_obtuse_simplex (V := EuclideanSpace ℝ L) (fun i => layerVec w (S i))
    (fun i j hij => by rw [inner_layerVec w hw]; linarith [hcut i j hij])
  rwa [finrank_euclideanSpace] at h

/-- Same statement in the form `W < 2 d_ij`. -/
theorem layer_cluster_bound' {ι : Type*} [Fintype ι] (w : L → ℝ) (hw : ∀ ℓ, 0 ≤ w ℓ)
    (S : ι → Finset L)
    (hcut : ∀ i j, i ≠ j → ∑ ℓ, w ℓ < 2 * cutDist w (S i) (S j)) :
    Fintype.card ι ≤ Fintype.card L + 1 :=
  layer_cluster_bound w hw S (fun i j hij => by
    have := agreeWeight_add_cutDist w (S i) (S j)
    linarith [hcut i j hij])

end Layers

/-! ## 3. Theorem 1 on `ℤ[i]` -/

section Gaussian

variable {L : Type*} [Fintype L] [DecidableEq L]

/-- The layer factor: `π_ℓ` on layers in `S`, its conjugate otherwise. -/
def layerFactor (pr : L → GaussianInt) (S : Finset L) (ℓ : L) : GaussianInt :=
  if ℓ ∈ S then pr ℓ else star (pr ℓ)

omit [Fintype L] in
theorem norm_layerFactor (pr : L → GaussianInt) (S : Finset L) (ℓ : L) :
    (layerFactor pr S ℓ).norm = (pr ℓ).norm := by
  unfold layerFactor
  split_ifs
  · rfl
  · exact Zsqrtd.norm_conj _

theorem norm_finset_prod {κ : Type*} (s : Finset κ) (f : κ → GaussianInt) :
    (∏ i ∈ s, f i).norm = ∏ i ∈ s, (f i).norm := by
  classical
  induction s using Finset.cons_induction with
  | empty => simp
  | cons a s ha ih => rw [Finset.prod_cons, Finset.prod_cons, Zsqrtd.norm_mul, ih]

theorem norm_dvd_of_dvd {a b : GaussianInt} (h : a ∣ b) : a.norm ∣ b.norm := by
  obtain ⟨c, rfl⟩ := h
  exact ⟨c.norm, Zsqrtd.norm_mul a c⟩

theorem norm_le_of_dvd {a b : GaussianInt} (h : a ∣ b) (hb : b ≠ 0) : a.norm ≤ b.norm :=
  Int.le_of_dvd (GaussianInt.norm_pos.mpr hb) (norm_dvd_of_dvd h)

theorem norm_of_isUnit {u : GaussianInt} (hu : IsUnit u) : u.norm = 1 :=
  (Zsqrtd.norm_eq_one_iff' (by norm_num) u).mpr hu

/-- Integer core of the chord argument. -/
theorem int_chord_core (ng A D X Z : ℤ) (hg1 : 1 ≤ ng) (hA1 : 1 ≤ A) (hGle : ng * A ≤ X)
    (hch : X ^ 2 < Z) (hZ : Z = ng * (A * D)) : A < D := by
  by_contra hcon'
  have hcon := not_lt.mp hcon'
  have hX0 : 0 ≤ ng * A := by positivity
  have h1 : (ng * A) ^ 2 ≤ X ^ 2 := pow_le_pow_left₀ hX0 hGle 2
  have h2 : ng * (A * D) ≤ ng * (A * A) :=
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hcon (by omega)) (by omega)
  have h3 : ng * (A * A) ≤ (ng * A) ^ 2 := by nlinarith
  rw [hZ] at hch
  linarith

/-- The agreement product is strictly smaller than the cut product. -/
theorem agreeProd_lt_cutProd {ι : Type*} (pr : L → GaussianInt) (hpr : ∀ ℓ, 1 < (pr ℓ).norm)
    (g : GaussianInt) (hg : g ≠ 0) (u : ι → GaussianInt) (hu : ∀ i, IsUnit (u i))
    (S : ι → Finset L) (z : ι → GaussianInt)
    (hz : ∀ i, z i = g * u i * ∏ ℓ, layerFactor pr (S i) ℓ)
    (hinj : Function.Injective z)
    (hchord : ∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm)
    (i j : ι) (hij : i ≠ j) :
    ∏ ℓ ∈ agreeSet (S i) (S j), (pr ℓ).norm < ∏ ℓ ∈ cutSet (S i) (S j), (pr ℓ).norm := by
  have hpos : ∀ ℓ, 0 < (pr ℓ).norm := fun ℓ => lt_trans one_pos (hpr ℓ)
  have hcommon : ∏ ℓ ∈ agreeSet (S i) (S j), layerFactor pr (S i) ℓ
      = ∏ ℓ ∈ agreeSet (S i) (S j), layerFactor pr (S j) ℓ := by
    apply Finset.prod_congr rfl
    intro ℓ hℓ
    have h := mem_agreeSet.mp hℓ
    unfold layerFactor
    by_cases hi : ℓ ∈ S i
    · simp [hi, h.mp hi]
    · simp [hi, (not_congr h).mp hi]
  have hsplit : ∀ k, z k = (g * ∏ ℓ ∈ agreeSet (S i) (S j), layerFactor pr (S k) ℓ) *
      (u k * ∏ ℓ ∈ cutSet (S i) (S j), layerFactor pr (S k) ℓ) := by
    intro k
    rw [hz k, ← prod_agree_mul_prod_cut (S i) (S j) (layerFactor pr (S k))]
    ring
  have hGi : (g * ∏ ℓ ∈ agreeSet (S i) (S j), layerFactor pr (S i) ℓ) ∣ z i := ⟨_, hsplit i⟩
  have hGj : (g * ∏ ℓ ∈ agreeSet (S i) (S j), layerFactor pr (S i) ℓ) ∣ z j := by
    rw [hcommon]; exact ⟨_, hsplit j⟩
  have hGle := norm_le_of_dvd (dvd_sub hGi hGj) (sub_ne_zero.mpr (hinj.ne hij))
  rw [Zsqrtd.norm_mul, norm_finset_prod] at hGle
  simp only [norm_layerFactor] at hGle
  have hzn : (z i).norm = g.norm * ((∏ ℓ ∈ agreeSet (S i) (S j), (pr ℓ).norm) *
      ∏ ℓ ∈ cutSet (S i) (S j), (pr ℓ).norm) := by
    rw [hz i, Zsqrtd.norm_mul, Zsqrtd.norm_mul, norm_of_isUnit (hu i), norm_finset_prod,
      prod_agree_mul_prod_cut]
    simp only [norm_layerFactor]
    ring
  have hg1 : 1 ≤ g.norm := by have := GaussianInt.norm_pos.mpr hg; omega
  have hA1 : 1 ≤ ∏ ℓ ∈ agreeSet (S i) (S j), (pr ℓ).norm := by
    have := Finset.prod_pos (s := agreeSet (S i) (S j)) (fun ℓ _ => hpos ℓ); omega
  exact int_chord_core _ _ _ _ _ hg1 hA1 hGle (hchord i j hij) hzn

/-- **Theorem 1 (obtuse-simplex cluster bound on `ℤ[i]`).** Distinct Gaussian integers with a
common threshold-layer factorization `z i = g * u i * ∏ ℓ (π_ℓ or conj π_ℓ)` and pairwise chords
`N(z i - z j)^2 < N(z i)` number at most `#layers + 1`. -/
theorem gaussian_obtuse_cluster_bound {ι : Type*} [Fintype ι]
    (pr : L → GaussianInt) (hpr : ∀ ℓ, 1 < (pr ℓ).norm)
    (g : GaussianInt) (hg : g ≠ 0) (u : ι → GaussianInt) (hu : ∀ i, IsUnit (u i))
    (S : ι → Finset L) (z : ι → GaussianInt)
    (hz : ∀ i, z i = g * u i * ∏ ℓ, layerFactor pr (S i) ℓ)
    (hinj : Function.Injective z)
    (hchord : ∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm) :
    Fintype.card ι ≤ Fintype.card L + 1 := by
  have hpos : ∀ ℓ, (0 : ℝ) < ((pr ℓ).norm : ℝ) := fun ℓ => by
    exact_mod_cast lt_trans one_pos (hpr ℓ)
  refine layer_cluster_bound (fun ℓ => Real.log ((pr ℓ).norm : ℝ))
    (fun ℓ => Real.log_nonneg (by exact_mod_cast (hpr ℓ).le)) S ?_
  intro i j hij
  have hlt := agreeProd_lt_cutProd pr hpr g hg u hu S z hz hinj hchord i j hij
  have hApos : (0 : ℝ) < ((∏ ℓ ∈ agreeSet (S i) (S j), (pr ℓ).norm : ℤ) : ℝ) := by
    rw [Int.cast_prod]; exact Finset.prod_pos (fun ℓ _ => hpos ℓ)
  have hlt' : ((∏ ℓ ∈ agreeSet (S i) (S j), (pr ℓ).norm : ℤ) : ℝ) <
      ((∏ ℓ ∈ cutSet (S i) (S j), (pr ℓ).norm : ℤ) : ℝ) := by exact_mod_cast hlt
  have hlog := Real.log_lt_log hApos hlt'
  rw [Int.cast_prod, Int.cast_prod, Real.log_prod (fun ℓ _ => (hpos ℓ).ne'),
    Real.log_prod (fun ℓ _ => (hpos ℓ).ne')] at hlog
  exact hlog

theorem cardFactors_prod_primes {κ : Type*} (s : Finset κ) (q : κ → ℕ)
    (hq : ∀ ℓ, (q ℓ).Prime) :
    ArithmeticFunction.cardFactors (∏ ℓ ∈ s, q ℓ) = s.card := by
  classical
  induction s using Finset.cons_induction with
  | empty => simp
  | cons a s ha ih =>
    rw [Finset.prod_cons, ArithmeticFunction.cardFactors_mul (hq a).ne_zero
      (Finset.prod_ne_zero_iff.mpr (fun ℓ _ => (hq ℓ).ne_zero)), ih,
      ArithmeticFunction.cardFactors_apply_prime (hq a), Finset.card_cons]
    ring

/-- **Theorem 1 with `Ω`.** If every layer prime has rational prime norm `q ℓ`, then
`N(z i) = N(g) · N_prim` with `N_prim = ∏ q ℓ`, and the cluster has at most `Ω(N_prim) + 1`
points. -/
theorem gaussian_obtuse_cluster_bound_cardFactors {ι : Type*} [Fintype ι]
    (pr : L → GaussianInt) (q : L → ℕ) (hq : ∀ ℓ, (q ℓ).Prime)
    (hprq : ∀ ℓ, (pr ℓ).norm = q ℓ)
    (g : GaussianInt) (hg : g ≠ 0) (u : ι → GaussianInt) (hu : ∀ i, IsUnit (u i))
    (S : ι → Finset L) (z : ι → GaussianInt)
    (hz : ∀ i, z i = g * u i * ∏ ℓ, layerFactor pr (S i) ℓ)
    (hinj : Function.Injective z)
    (hchord : ∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm) :
    (∀ i, (z i).norm = g.norm * ((∏ ℓ, q ℓ : ℕ) : ℤ)) ∧
      Fintype.card ι ≤ ArithmeticFunction.cardFactors (∏ ℓ, q ℓ) + 1 := by
  have hpr : ∀ ℓ, 1 < (pr ℓ).norm := fun ℓ => by
    rw [hprq]; exact_mod_cast (hq ℓ).one_lt
  refine ⟨fun i => ?_, ?_⟩
  · rw [hz i, Zsqrtd.norm_mul, Zsqrtd.norm_mul, norm_of_isUnit (hu i), norm_finset_prod]
    simp only [norm_layerFactor, hprq]
    push_cast
    ring
  · rw [cardFactors_prod_primes _ q hq, Finset.card_univ]
    exact gaussian_obtuse_cluster_bound pr hpr g hg u hu S z hz hinj hchord

/-- Splitting into `s` classes with at most `K` elements each gives at most `s * K` elements. -/
theorem card_le_of_class_bound {ι : Type*} [Fintype ι] {s K : ℕ} (c : ι → Fin s)
    (h : ∀ k, (univ.filter (fun i => c i = k)).card ≤ K) : Fintype.card ι ≤ s * K := by
  classical
  rw [← Finset.card_univ, Finset.card_eq_sum_card_fiberwise (f := c) (t := univ)
    (fun _ _ => Finset.mem_coe.mpr (Finset.mem_univ _))]
  calc ∑ k : Fin s, (univ.filter (fun i => c i = k)).card ≤ ∑ _k : Fin s, K :=
        Finset.sum_le_sum (fun k _ => h k)
    _ = s * K := by simp

/-- **Theorem 1, subarc form.** If the points are split into `s` classes (subarcs), each class
having its own threshold-layer factorization with at most `K` layers and short chords, then
there are at most `s * (K + 1)` points. -/
theorem gaussian_subarc_bound {ι : Type*} [Fintype ι] {s K : ℕ} (z : ι → GaussianInt)
    (hinj : Function.Injective z) (c : ι → Fin s)
    (hchord : ∀ i j, c i = c j → i ≠ j → (z i - z j).norm ^ 2 < (z i).norm)
    (hclass : ∀ k : Fin s, ∃ (Lk : Type) (_ : Fintype Lk) (_ : DecidableEq Lk)
        (pr : Lk → GaussianInt) (g : GaussianInt) (u : ι → GaussianInt) (S : ι → Finset Lk),
        Fintype.card Lk ≤ K ∧ (∀ ℓ, 1 < (pr ℓ).norm) ∧ g ≠ 0 ∧
        ∀ i, c i = k → IsUnit (u i) ∧ z i = g * u i * ∏ ℓ, layerFactor pr (S i) ℓ) :
    Fintype.card ι ≤ s * (K + 1) := by
  classical
  apply card_le_of_class_bound c
  intro k
  obtain ⟨Lk, hL, hdec, pr, g, u, S, hcard, hpr, hg, hzk⟩ := hclass k
  have h := gaussian_obtuse_cluster_bound (ι := {i // c i = k}) pr hpr g hg
    (fun i => u i) (fun i => (hzk i i.2).1) (fun i => S i) (fun i => z i)
    (fun i => (hzk i i.2).2) (fun a b hab => Subtype.ext (hinj hab))
    (fun a b hab => hchord a b (a.2.trans b.2.symm) (fun h => hab (Subtype.ext h)))
  rw [Fintype.card_subtype] at h
  omega

/-- Non-vacuity and sharpness: `4 + i` and `4 - i` on `x^2 + y^2 = 17` satisfy all hypotheses
with one layer (`π = 4 + i`), so `M = 2 = #layers + 1`. -/
theorem sharp_two_point_example :
    let z : Fin 2 → GaussianInt := ![⟨4, 1⟩, ⟨4, -1⟩]
    Function.Injective z ∧ (∀ i j, i ≠ j → (z i - z j).norm ^ 2 < (z i).norm) ∧
      (∀ i, z i = 1 * 1 * ∏ ℓ : Unit,
        layerFactor (fun _ => (⟨4, 1⟩ : GaussianInt)) (if i = 0 then {()} else ∅) ℓ) ∧
      (⟨4, 1⟩ : GaussianInt).norm = 17 := by
  intro z
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro a b hab
    fin_cases a <;> fin_cases b <;> simp_all [z]
  · decide
  · intro i
    fin_cases i
    · simp [z, layerFactor]
    · simp [z, layerFactor]
  · decide

end Gaussian

/-! ## 4. Split-prime bucket collisions (Proposition 1.1) -/

section SplitPrime

variable {p : ℕ} [hp : Fact p.Prime]

/-- Reductions modulo `π` and `conj π`, realised through a square root `κ` of `-1` mod `p`. -/
def redPair (κ : ZMod p) (z : GaussianInt) : ZMod p × ZMod p :=
  ((z.re : ZMod p) + κ * (z.im : ZMod p), (z.re : ZMod p) - κ * (z.im : ZMod p))

theorem redPair_mul (κ : ZMod p) (hκ : κ ^ 2 = -1) (z : GaussianInt) :
    (redPair κ z).1 * (redPair κ z).2 = ((z.norm : ℤ) : ZMod p) := by
  simp only [redPair, Zsqrtd.norm_def]
  push_cast
  linear_combination (-(z.im : ZMod p) ^ 2) * hκ

theorem exists_sqrt_neg_one (hp4 : p % 4 = 1) : ∃ κ : ZMod p, κ ^ 2 = -1 := by
  obtain ⟨κ, hκ⟩ := ZMod.exists_sq_eq_neg_one_iff.mpr (by omega : p % 4 ≠ 3)
  exact ⟨κ, by rw [hκ]; ring⟩

/-- Equal reductions modulo `π` and `conj π` force divisibility by `p`. -/
theorem natCast_dvd_of_redPair_eq (hp2 : p ≠ 2) (κ : ZMod p) (hκ : κ ^ 2 = -1)
    {x y : GaussianInt} (h : redPair κ x = redPair κ y) : (p : GaussianInt) ∣ x - y := by
  have h1 := congrArg Prod.fst h
  have h2 := congrArg Prod.snd h
  simp only [redPair] at h1 h2
  have h2ne : (2 : ZMod p) ≠ 0 := by
    intro h0
    have hd : (p : ℤ) ∣ 2 := (ZMod.intCast_zmod_eq_zero_iff_dvd 2 p).mp (by exact_mod_cast h0)
    have := Int.le_of_dvd (by norm_num) hd
    have := hp.out.two_le
    omega
  have hκne : κ ≠ 0 := by
    intro h0
    rw [h0] at hκ
    have : (1 : ZMod p) = 0 := by linear_combination hκ
    exact one_ne_zero this
  have hsum : ((x.re - y.re : ℤ) : ZMod p) + κ * ((x.im - y.im : ℤ) : ZMod p) = 0 := by
    push_cast; linear_combination h1
  have hdiff : ((x.re - y.re : ℤ) : ZMod p) - κ * ((x.im - y.im : ℤ) : ZMod p) = 0 := by
    push_cast; linear_combination h2
  have ha : ((x.re - y.re : ℤ) : ZMod p) = 0 := by
    have h2a : (2 : ZMod p) * ((x.re - y.re : ℤ) : ZMod p) = 0 := by
      linear_combination hsum + hdiff
    exact (mul_eq_zero.mp h2a).resolve_left h2ne
  have hb : ((x.im - y.im : ℤ) : ZMod p) = 0 := by
    have : κ * ((x.im - y.im : ℤ) : ZMod p) = 0 := by linear_combination hsum - ha
    exact (mul_eq_zero.mp this).resolve_left hκne
  obtain ⟨a', ha'⟩ := (ZMod.intCast_zmod_eq_zero_iff_dvd _ p).mp ha
  obtain ⟨b', hb'⟩ := (ZMod.intCast_zmod_eq_zero_iff_dvd _ p).mp hb
  refine ⟨⟨a', b'⟩, ?_⟩
  ext
  · norm_num
    linarith
  · norm_num
    linarith

/-- The norm fibre `{(r,t) : r t = c}` in `(ZMod p)^2` has at most `p - 1` points for `c ≠ 0`. -/
theorem card_normFiber_le (c : ZMod p) (hc : c ≠ 0) :
    Fintype.card {q : ZMod p × ZMod p // q.1 * q.2 = c} ≤ p - 1 := by
  have hne : ∀ q : {q : ZMod p × ZMod p // q.1 * q.2 = c}, q.1.1 ≠ 0 := by
    intro q h0
    apply hc
    rw [← q.2, h0, zero_mul]
  have hinj : Function.Injective
      (fun q : {q : ZMod p × ZMod p // q.1 * q.2 = c} => Units.mk0 q.1.1 (hne q)) := by
    intro q r hqr
    have h1 : q.1.1 = r.1.1 := by
      have := congrArg Units.val hqr
      simpa using this
    have h2 : q.1.2 = r.1.2 := by
      have hq := q.2
      have hr := r.2
      rw [h1] at hq
      exact mul_left_cancel₀ (h1 ▸ hne q) (hq.trans hr.symm)
    exact Subtype.ext (Prod.ext h1 h2)
  calc Fintype.card {q : ZMod p × ZMod p // q.1 * q.2 = c} ≤ Fintype.card (ZMod p)ˣ :=
        Fintype.card_le_of_injective _ hinj
    _ = p - 1 := ZMod.card_units p

/-- The bucket of a point: its stratum `s` and the reduction of its unit-part `u`. -/
def splitBucket (κ : ZMod p) (hκ : κ ^ 2 = -1) (e : ℕ) (n0 : ℤ) (s : Fin (e + 1))
    (u : GaussianInt) (hu : u.norm = n0) :
    Fin (e + 1) × {q : ZMod p × ZMod p // q.1 * q.2 = ((n0 : ℤ) : ZMod p)} :=
  (s, ⟨redPair κ u, by rw [redPair_mul κ hκ, hu]⟩)

/-- There are at most `(e+1)(p-1)` buckets. -/
theorem card_bucket_le (e : ℕ) (n0 : ℤ) (hn0 : ¬ (p : ℤ) ∣ n0) :
    Fintype.card (Fin (e + 1) × {q : ZMod p × ZMod p // q.1 * q.2 = ((n0 : ℤ) : ZMod p)})
      ≤ (e + 1) * (p - 1) := by
  rw [Fintype.card_prod, Fintype.card_fin]
  apply Nat.mul_le_mul_left
  apply card_normFiber_le
  intro h0
  exact hn0 ((ZMod.intCast_zmod_eq_zero_iff_dvd n0 p).mp h0)

/-- A Gaussian integer of rational prime norm is irreducible. -/
theorem irreducible_of_norm_prime {pr : GaussianInt} (hpr : pr.norm = p) : Irreducible pr := by
  refine irreducible_iff.mpr ⟨?_, ?_⟩
  · intro hu
    have := norm_of_isUnit hu
    rw [hpr] at this
    have : p = 1 := by exact_mod_cast this
    exact hp.out.one_lt.ne' this
  · intro a b hab
    have hn : a.norm * b.norm = (p : ℤ) := by rw [← Zsqrtd.norm_mul, ← hab, hpr]
    have ha0 := GaussianInt.norm_nonneg a
    have hb0 := GaussianInt.norm_nonneg b
    have hdvd : a.norm.natAbs ∣ p :=
      ⟨b.norm.natAbs, by rw [← Int.natAbs_mul, hn, Int.natAbs_natCast]⟩
    rcases hp.out.eq_one_or_self_of_dvd _ hdvd with h1 | h1
    · left
      rw [← Zsqrtd.norm_eq_one_iff' (by norm_num)]
      rw [← Int.natAbs_of_nonneg ha0, h1]
      rfl
    · right
      rw [← Zsqrtd.norm_eq_one_iff' (by norm_num)]
      have ha : a.norm = p := by rw [← Int.natAbs_of_nonneg ha0, h1]
      rw [ha] at hn
      have hp0 : (p : ℤ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
      exact mul_left_cancel₀ hp0 (hn.trans (mul_one _).symm)

/-- For an odd prime `p = N(π)`, `π` does not divide its conjugate. -/
theorem not_dvd_star (hp2 : p ≠ 2) {pr : GaussianInt} (hpr : pr.norm = p) : ¬ pr ∣ star pr := by
  intro h
  have hre : pr ∣ ((2 * pr.re : ℤ) : GaussianInt) := by
    have e : ((2 * pr.re : ℤ) : GaussianInt) = pr + star pr := by ext <;> simp; ring
    rw [e]; exact dvd_add (dvd_refl _) h
  have him : pr ∣ (⟨0, 2 * pr.im⟩ : GaussianInt) := by
    have e : (⟨0, 2 * pr.im⟩ : GaussianInt) = pr - star pr := by ext <;> simp; ring
    rw [e]; exact dvd_sub (dvd_refl _) h
  have h1 := norm_dvd_of_dvd hre
  have h2 := norm_dvd_of_dvd him
  rw [hpr, Zsqrtd.norm_intCast] at h1
  rw [hpr, Zsqrtd.norm_def] at h2
  have hpz : Prime (p : ℤ) := Nat.prime_iff_prime_int.mp hp.out
  have hp2' : ¬ (p : ℤ) ∣ 2 := by
    intro hd
    have := Int.le_of_dvd (by norm_num) hd
    have := hp.out.two_le
    omega
  have hre' : (p : ℤ) ∣ pr.re := by
    rcases hpz.dvd_or_dvd h1 with h | h <;> rcases hpz.dvd_or_dvd h with h' | h' <;>
      first | exact absurd h' hp2' | exact h'
  have h2' : (p : ℤ) ∣ (2 * pr.im) * (2 * pr.im) := by
    have e : (0 : ℤ) * 0 - (-1) * (2 * pr.im) * (2 * pr.im) = (2 * pr.im) * (2 * pr.im) := by ring
    simpa only [e] using h2
  have him' : (p : ℤ) ∣ pr.im := by
    rcases hpz.dvd_or_dvd h2' with h | h <;> rcases hpz.dvd_or_dvd h with h' | h' <;>
      first | exact absurd h' hp2' | exact h'
  obtain ⟨a, ha⟩ := hre'
  obtain ⟨b, hb⟩ := him'
  have hn : (p : ℤ) = pr.re * pr.re + pr.im * pr.im := by
    rw [← hpr, Zsqrtd.norm_def]; ring
  rw [ha, hb] at hn
  have hp0 : (p : ℤ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
  have hq : (p : ℤ) * (a * a + b * b) = 1 := by
    have : (p : ℤ) * ((p : ℤ) * (a * a + b * b)) = (p : ℤ) * 1 := by linear_combination -hn
    exact mul_left_cancel₀ hp0 this
  have := Int.le_of_dvd one_pos ⟨_, hq.symm⟩
  have := hp.out.two_le
  omega

/-- **Split-prime cofactor divisibility.** Two points in the same stratum
`z = π^s conj(π)^(e-s) u` with `p ∤ N(u)` and equal reductions of `u` modulo `π, conj π` satisfy
`p ∣ c` for every factorization `z_i - z_j = g * c` with `g ∣ z_i` (e.g. the gcd cofactor). -/
theorem split_prime_cofactor_dvd (hp2 : p ≠ 2) (κ : ZMod p) (hκ : κ ^ 2 = -1)
    {pr : GaussianInt} (hpr : pr.norm = p) (e s : ℕ) {n0 : ℤ} (hn0 : ¬ (p : ℤ) ∣ n0)
    {zi zj ui uj : GaussianInt}
    (hzi : zi = pr ^ s * star pr ^ (e - s) * ui) (hzj : zj = pr ^ s * star pr ^ (e - s) * uj)
    (hui : ui.norm = n0) (hred : redPair κ ui = redPair κ uj)
    {g c : GaussianInt} (hg : g ∣ zi) (hc : zi - zj = g * c) :
    (p : GaussianInt) ∣ c := by
  have hP := (irreducible_of_norm_prime hpr).prime
  have hprs : (star pr).norm = p := by rw [Zsqrtd.norm_conj, hpr]
  have hPs := (irreducible_of_norm_prime hprs).prime
  have hnd : ¬ pr ∣ star pr := not_dvd_star hp2 hpr
  have hnd' : ¬ star pr ∣ pr := by
    have := not_dvd_star hp2 hprs
    rwa [star_star] at this
  have hpu : ¬ pr ∣ ui := fun h => hn0 (by have := norm_dvd_of_dvd h; rwa [hpr, hui] at this)
  have hpsu : ¬ star pr ∣ ui := fun h => hn0 (by have := norm_dvd_of_dvd h; rwa [hprs, hui] at this)
  have hpeq : (p : GaussianInt) = pr * star pr := by
    rw [← Int.cast_natCast, ← hpr, Zsqrtd.norm_eq_mul_conj]
  obtain ⟨w, hw⟩ := natCast_dvd_of_redPair_eq hp2 κ hκ hred
  have hgc : g * c = pr ^ (s + 1) * (star pr ^ (e - s + 1) * w) := by
    rw [← hc, hzi, hzj, ← mul_sub, hw, hpeq]; ring
  have hpc : pr ∣ c := by
    by_contra hcon
    have h1 : pr ^ (s + 1) ∣ g * c := ⟨_, hgc⟩
    have h2 : pr ^ (s + 1) ∣ g := hP.pow_dvd_of_dvd_mul_right (s + 1) hcon h1
    have h3 : pr ^ s * pr ∣ pr ^ s * (star pr ^ (e - s) * ui) := by
      rw [← pow_succ, ← mul_assoc, ← hzi]; exact h2.trans hg
    have h4 : pr ∣ star pr ^ (e - s) * ui :=
      (mul_dvd_mul_iff_left (pow_ne_zero s hP.ne_zero)).mp h3
    rcases hP.dvd_or_dvd h4 with h5 | h5
    · exact hnd (hP.dvd_of_dvd_pow h5)
    · exact hpu h5
  have hpsc : star pr ∣ c := by
    by_contra hcon
    have h1 : star pr ^ (e - s + 1) ∣ g * c := ⟨pr ^ (s + 1) * w, by rw [hgc]; ring⟩
    have h2 := hPs.pow_dvd_of_dvd_mul_right _ hcon h1
    have h3 : star pr ^ (e - s) * star pr ∣ star pr ^ (e - s) * (pr ^ s * ui) := by
      rw [← pow_succ]
      have e1 : star pr ^ (e - s) * (pr ^ s * ui) = zi := by rw [hzi]; ring
      rw [e1]; exact h2.trans hg
    have h4 := (mul_dvd_mul_iff_left (pow_ne_zero _ hPs.ne_zero)).mp h3
    rcases hPs.dvd_or_dvd h4 with h5 | h5
    · exact hnd' (hPs.dvd_of_dvd_pow h5)
    · exact hpsu h5
  obtain ⟨c', rfl⟩ := hpc
  have : star pr ∣ c' := (hPs.dvd_or_dvd hpsc).resolve_left hnd'
  obtain ⟨c'', rfl⟩ := this
  exact ⟨c'', by rw [hpeq]; ring⟩

end SplitPrime

/-! ## 5. Exact collision minimum, partition inequality, layer cake -/

section Collisions

/-- `Emin M q = q * C(⌊M/q⌋, 2) + (M mod q) * ⌊M/q⌋`, the minimum number of equal-class unordered
pairs when `M` objects are put in `q` classes. -/
def Emin (M q : ℕ) : ℕ := q * (M / q).choose 2 + (M % q) * (M / q)

theorem two_mul_Emin_real (M q : ℕ) :
    (2 * (Emin M q : ℝ)) = 2 * ((M / q : ℕ) : ℝ) * M - q * ((M / q : ℕ) : ℝ) ^ 2
      - q * ((M / q : ℕ) : ℝ) := by
  have hdiv := Nat.div_add_mod M q
  have hM : (M : ℝ) = q * ((M / q : ℕ) : ℝ) + ((M % q : ℕ) : ℝ) := by exact_mod_cast hdiv.symm
  simp only [Emin]
  push_cast
  rw [Nat.cast_choose_two, hM]
  ring

/-- Tangent-line inequality `n(n-1) ≥ 2Tn - T^2 - T` for natural `n, T`. -/
theorem tangent_ineq (n T : ℕ) :
    2 * (T : ℝ) * n - (T : ℝ) ^ 2 - T ≤ (n : ℝ) * (n - 1) := by
  rcases le_or_gt n T with h | h
  · have h' : (n : ℝ) ≤ T := by exact_mod_cast h
    nlinarith [mul_nonneg (sub_nonneg.mpr h') (by linarith : (0 : ℝ) ≤ T - n + 1)]
  · have h' : (T : ℝ) + 1 ≤ n := by exact_mod_cast h
    nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ n - T) (by linarith : (0 : ℝ) ≤ n - T - 1)]

/-- **Exact collision minimum.** For any map into at most `q` classes, the number of ordered
off-diagonal colliding pairs is at least `2 * Emin (card α) q`. -/
theorem two_mul_Emin_le_offDiag {α β : Type*} [Fintype α] [Fintype β] [DecidableEq α]
    [DecidableEq β] (f : α → β) {q : ℕ} (hq : Fintype.card β ≤ q) :
    2 * Emin (Fintype.card α) q ≤
      (univ.offDiag.filter (fun x : α × α => f x.1 = f x.2)).card := by
  have hfib : (univ.offDiag.filter (fun x : α × α => f x.1 = f x.2)).card =
      ∑ b, ((univ.filter (fun a => f a = b)).offDiag).card := by
    rw [Finset.card_eq_sum_card_fiberwise (f := fun x : α × α => f x.1) (t := univ)
      (fun _ _ => Finset.mem_coe.mpr (Finset.mem_univ _))]
    apply Finset.sum_congr rfl
    intro b _
    congr 1
    ext ⟨x, y⟩
    simp only [Finset.mem_filter, Finset.mem_offDiag, Finset.mem_univ, true_and]
    constructor
    · rintro ⟨⟨hxy, hf⟩, hb⟩
      exact ⟨hb, hf.symm.trans hb, hxy⟩
    · rintro ⟨hx, hy, hxy⟩
      exact ⟨⟨hxy, hx.trans hy.symm⟩, hx⟩
  have hsum : (Fintype.card α : ℝ) = ∑ b, ((univ.filter (fun a => f a = b)).card : ℝ) := by
    rw [← Finset.card_univ, Finset.card_eq_sum_card_fiberwise (f := f) (t := univ)
      (fun _ _ => Finset.mem_coe.mpr (Finset.mem_univ _))]
    push_cast
    rfl
  have hoff : ∀ s : Finset α, ((s.offDiag.card : ℕ) : ℝ) = (s.card : ℝ) * (s.card - 1) := by
    intro s
    rw [Finset.offDiag_card, Nat.cast_sub (Nat.le_mul_self _), Nat.cast_mul]
    ring
  have hβ : (Fintype.card β : ℝ) ≤ q := by exact_mod_cast hq
  have key : ((2 * Emin (Fintype.card α) q : ℕ) : ℝ) ≤
      (((univ.offDiag.filter (fun x : α × α => f x.1 = f x.2)).card : ℕ) : ℝ) := by
    rw [hfib]
    push_cast
    rw [two_mul_Emin_real]
    set T : ℝ := ((Fintype.card α / q : ℕ) : ℝ) with hT
    have hT0 : 0 ≤ T := by positivity
    calc 2 * T * (Fintype.card α : ℝ) - q * T ^ 2 - q * T
        ≤ 2 * T * (Fintype.card α : ℝ) - (Fintype.card β : ℝ) * (T ^ 2 + T) := by
          nlinarith [mul_le_mul_of_nonneg_right hβ (by positivity : (0 : ℝ) ≤ T ^ 2 + T)]
      _ = ∑ b, (2 * T * ((univ.filter (fun a => f a = b)).card : ℝ) - T ^ 2 - T) := by
          rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
            Finset.sum_const, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, nsmul_eq_mul,
            ← hsum]
          ring
      _ ≤ ∑ b, ((univ.filter (fun a => f a = b)).card : ℝ) *
            (((univ.filter (fun a => f a = b)).card : ℝ) - 1) :=
          Finset.sum_le_sum (fun b _ => tangent_ineq _ _)
      _ = ∑ b, (((univ.filter (fun a => f a = b)).offDiag.card : ℕ) : ℝ) :=
          Finset.sum_congr rfl (fun b _ => (hoff _).symm)
  exact_mod_cast key

/-- `Emin M q ≥ M^2/(2q) - M/2`. -/
theorem Emin_ge_real (M q : ℕ) (hq : 0 < q) :
    (M : ℝ) ^ 2 / (2 * q) - M / 2 ≤ Emin M q := by
  have h2 := two_mul_Emin_real M q
  have hdiv := Nat.div_add_mod M q
  have hmod := Nat.mod_lt M hq
  have hM : (M : ℝ) = q * ((M / q : ℕ) : ℝ) + ((M % q : ℕ) : ℝ) := by exact_mod_cast hdiv.symm
  have hr : ((M % q : ℕ) : ℝ) < q := by exact_mod_cast hmod
  have hr0 : (0 : ℝ) ≤ ((M % q : ℕ) : ℝ) := by positivity
  have hqpos : (0 : ℝ) < q := by exact_mod_cast hq
  have key : (M : ℝ) ^ 2 - q * M ≤ q * (2 * (Emin M q : ℝ)) := by
    rw [h2, hM]
    nlinarith [mul_nonneg hr0 (sub_nonneg.mpr hr.le)]
  rw [div_sub_div _ _ (by positivity) (by norm_num), div_le_iff₀ (by positivity)]
  nlinarith

/-- **Partition inequality.** `Emin a m + Emin b m ≥ (a+b)^2/(4m) - (a+b)/2`. -/
theorem Emin_partition_ge (a b m : ℕ) (hm : 0 < m) :
    ((a : ℝ) + b) ^ 2 / (4 * m) - ((a : ℝ) + b) / 2 ≤ (Emin a m : ℝ) + Emin b m := by
  have ha := Emin_ge_real a m hm
  have hb := Emin_ge_real b m hm
  have hm' : (0 : ℝ) < m := by exact_mod_cast hm
  have hsq : ((a : ℝ) + b) ^ 2 / (4 * m) ≤ (a : ℝ) ^ 2 / (2 * m) + (b : ℝ) ^ 2 / (2 * m) := by
    rw [← add_div, div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_nonneg hm'.le (sq_nonneg ((a : ℝ) - b))]
  linarith

/-- **Algebraic closure of (1.6).** If the collision lower bounds `∑ λ_k (Emin a m_k + Emin b m_k)`
are dominated by `X`, and `X + ((a²+b²)/8) log q ≤ ((a+b)/8) W + K`, then
`((a+b)²/16) log q + ∑ λ_k ((a+b)²/(4 m_k) - (a+b)/2) ≤ ((a+b)/8) W + K`. -/
theorem largest_prime_partition_closure {κ : Type*} (P : Finset κ) (m : κ → ℕ)
    (hm : ∀ k ∈ P, 0 < m k) (lam : κ → ℝ) (hlam : ∀ k ∈ P, 0 ≤ lam k)
    (a b : ℕ) (W logq Kc X : ℝ) (hlogq : 0 ≤ logq)
    (hX : ∑ k ∈ P, lam k * ((Emin a (m k) : ℝ) + Emin b (m k)) ≤ X)
    (h16 : X + ((a : ℝ) ^ 2 + (b : ℝ) ^ 2) / 8 * logq ≤ ((a : ℝ) + b) / 8 * W + Kc) :
    ((a : ℝ) + b) ^ 2 / 16 * logq +
        ∑ k ∈ P, lam k * (((a : ℝ) + b) ^ 2 / (4 * m k) - ((a : ℝ) + b) / 2) ≤
      ((a : ℝ) + b) / 8 * W + Kc := by
  have hsum : ∑ k ∈ P, lam k * (((a : ℝ) + b) ^ 2 / (4 * m k) - ((a : ℝ) + b) / 2) ≤
      ∑ k ∈ P, lam k * ((Emin a (m k) : ℝ) + Emin b (m k)) :=
    Finset.sum_le_sum (fun k hk =>
      mul_le_mul_of_nonneg_left (Emin_partition_ge a b (m k) (hm k hk)) (hlam k hk))
  have hq : ((a : ℝ) + b) ^ 2 / 16 * logq ≤ ((a : ℝ) ^ 2 + (b : ℝ) ^ 2) / 8 * logq := by
    apply mul_le_mul_of_nonneg_right _ hlogq
    nlinarith [sq_nonneg ((a : ℝ) - b)]
  linarith

end Collisions

section SplitCount

variable {p : ℕ} [hp : Fact p.Prime]

open Classical in
/-- **Prop 1.1 collision count.** At least `2 * Emin M ((e+1)(p-1))` ordered pairs `(i, j)`,
`i ≠ j`, have `p ∣ c` for every factorization `z_i - z_j = g * c` with `g ∣ z_i`. -/
theorem split_prime_collision_count (hp2 : p ≠ 2) (κ : ZMod p) (hκ : κ ^ 2 = -1)
    {pr : GaussianInt} (hpr : pr.norm = p) (e : ℕ) {n0 : ℤ} (hn0 : ¬ (p : ℤ) ∣ n0)
    {α : Type*} [Fintype α] (z u : α → GaussianInt) (s : α → Fin (e + 1))
    (hz : ∀ i, z i = pr ^ (s i : ℕ) * star pr ^ (e - (s i : ℕ)) * u i)
    (hu : ∀ i, (u i).norm = n0) :
    2 * Emin (Fintype.card α) ((e + 1) * (p - 1)) ≤
      (univ.offDiag.filter (fun x : α × α => ∀ g c : GaussianInt,
        g ∣ z x.1 → z x.1 - z x.2 = g * c → (p : GaussianInt) ∣ c)).card := by
  let B : α → Fin (e + 1) × {q : ZMod p × ZMod p // q.1 * q.2 = ((n0 : ℤ) : ZMod p)} :=
    fun i => splitBucket κ hκ e n0 (s i) (u i) (hu i)
  refine le_trans (two_mul_Emin_le_offDiag B (card_bucket_le e n0 hn0)) ?_
  apply Finset.card_le_card
  intro x hx
  rw [Finset.mem_filter] at hx ⊢
  refine ⟨hx.1, ?_⟩
  intro g c hg hc
  have hB := hx.2
  simp only [B, splitBucket, Prod.mk.injEq, Subtype.mk.injEq] at hB
  obtain ⟨hs, hred⟩ := hB
  have hzj : z x.2 = pr ^ (s x.1 : ℕ) * star pr ^ (e - (s x.1 : ℕ)) * u x.2 := by
    rw [hz x.2, hs]
  exact split_prime_cofactor_dvd hp2 κ hκ hpr e (s x.1) hn0 (hz x.1) hzj (hu x.1) hred hg hc

end SplitCount

/-! ## 6. Layer cake (Theorem 2 input) -/

section LayerCake

variable {L : Type*} [Fintype L] [DecidableEq L]

/-- `0/1` indicator. -/
noncomputable def ind (S : Finset L) (ℓ : L) : ℝ := if ℓ ∈ S then 1 else 0

/-- Indicator of disagreement written polynomially. -/
noncomputable def xorInd (S T : Finset L) (ℓ : L) : ℝ :=
  ind S ℓ + ind T ℓ - 2 * ind S ℓ * ind T ℓ

theorem cutDist_eq_sum (w : L → ℝ) (S T : Finset L) :
    cutDist w S T = ∑ ℓ, w ℓ * xorInd S T ℓ := by
  rw [cutDist, cutSet, Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro ℓ _
  unfold xorInd ind
  by_cases hS : ℓ ∈ S <;> by_cases hT : ℓ ∈ T <;> norm_num [hS, hT]

/-- **Layer cake.** `∑_{i,j ∈ A} d(S_i, S_j) ≤ (|A|^2/2) (W - w_{ℓ₀})` when layer `ℓ₀` is constant
on `A` (this is the bound `∑_{i<j ∈ A} d_ij ≤ (|A|^2/4)(W - log q)` used in Theorem 2). -/
theorem layercake_bound {α : Type*} (w : L → ℝ) (hw : ∀ ℓ, 0 ≤ w ℓ) (S : α → Finset L)
    (A : Finset α) (ℓ0 : L) (hconst : ∀ i ∈ A, ∀ j ∈ A, (ℓ0 ∈ S i ↔ ℓ0 ∈ S j)) :
    ∑ i ∈ A, ∑ j ∈ A, cutDist w (S i) (S j) ≤ ((A.card : ℝ) ^ 2 / 2) * (∑ ℓ, w ℓ - w ℓ0) := by
  simp_rw [cutDist_eq_sum]
  have hswap : ∑ i ∈ A, ∑ j ∈ A, ∑ ℓ, w ℓ * xorInd (S i) (S j) ℓ =
      ∑ ℓ, w ℓ * ∑ i ∈ A, ∑ j ∈ A, xorInd (S i) (S j) ℓ := by
    calc ∑ i ∈ A, ∑ j ∈ A, ∑ ℓ, w ℓ * xorInd (S i) (S j) ℓ
        = ∑ i ∈ A, ∑ ℓ, ∑ j ∈ A, w ℓ * xorInd (S i) (S j) ℓ :=
          Finset.sum_congr rfl (fun i _ => Finset.sum_comm)
      _ = ∑ ℓ, ∑ i ∈ A, ∑ j ∈ A, w ℓ * xorInd (S i) (S j) ℓ := Finset.sum_comm
      _ = _ := by simp_rw [Finset.mul_sum]
  have hrow : ∀ ℓ, ∑ i ∈ A, ∑ j ∈ A, xorInd (S i) (S j) ℓ =
      2 * (A.card : ℝ) * (∑ i ∈ A, ind (S i) ℓ) - 2 * (∑ i ∈ A, ind (S i) ℓ) ^ 2 := by
    intro ℓ
    have hinner : ∀ i, ∑ j ∈ A, xorInd (S i) (S j) ℓ =
        (A.card : ℝ) * ind (S i) ℓ + (∑ j ∈ A, ind (S j) ℓ)
          - 2 * ind (S i) ℓ * (∑ j ∈ A, ind (S j) ℓ) := by
      intro i
      unfold xorInd
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul,
        Finset.mul_sum]
    rw [Finset.sum_congr rfl (fun i _ => hinner i), Finset.sum_sub_distrib,
      Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul, ← Finset.mul_sum,
      ← Finset.sum_mul, ← Finset.mul_sum]
    ring
  have hY : ∀ ℓ, ∑ i ∈ A, ∑ j ∈ A, xorInd (S i) (S j) ℓ ≤ (A.card : ℝ) ^ 2 / 2 := by
    intro ℓ
    rw [hrow]
    nlinarith [sq_nonneg ((A.card : ℝ) - 2 * ∑ i ∈ A, ind (S i) ℓ)]
  have hzero : ∑ i ∈ A, ∑ j ∈ A, xorInd (S i) (S j) ℓ0 = 0 := by
    apply Finset.sum_eq_zero
    intro i hi
    apply Finset.sum_eq_zero
    intro j hj
    have h := hconst i hi j hj
    unfold xorInd ind
    by_cases hS : ℓ0 ∈ S i
    · simp [hS, h.mp hS]; norm_num
    · simp [hS, (not_congr h).mp hS]
  rw [hswap, ← Finset.add_sum_erase _ _ (Finset.mem_univ ℓ0), hzero, mul_zero, zero_add]
  calc ∑ ℓ ∈ univ.erase ℓ0, w ℓ * ∑ i ∈ A, ∑ j ∈ A, xorInd (S i) (S j) ℓ
      ≤ ∑ ℓ ∈ univ.erase ℓ0, w ℓ * ((A.card : ℝ) ^ 2 / 2) :=
        Finset.sum_le_sum (fun ℓ _ => mul_le_mul_of_nonneg_left (hY ℓ) (hw ℓ))
    _ = ((A.card : ℝ) ^ 2 / 2) * (∑ ℓ, w ℓ - w ℓ0) := by
        rw [← Finset.sum_mul, Finset.sum_erase_eq_sub (Finset.mem_univ _)]
        ring

end LayerCake

end GaussianChain.ObtuseSimplexAndSmoothness

#print axioms GaussianChain.ObtuseSimplexAndSmoothness.rankin_obtuse_simplex
#print axioms GaussianChain.ObtuseSimplexAndSmoothness.gaussian_obtuse_cluster_bound_cardFactors
#print axioms GaussianChain.ObtuseSimplexAndSmoothness.gaussian_subarc_bound
#print axioms GaussianChain.ObtuseSimplexAndSmoothness.sharp_two_point_example
#print axioms GaussianChain.ObtuseSimplexAndSmoothness.split_prime_collision_count
#print axioms GaussianChain.ObtuseSimplexAndSmoothness.largest_prime_partition_closure
#print axioms GaussianChain.ObtuseSimplexAndSmoothness.layercake_bound
