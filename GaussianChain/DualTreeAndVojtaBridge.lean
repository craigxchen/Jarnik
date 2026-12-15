import Mathlib
import GaussianChain.VojtaContradictionFramework

/-!
# Local Dual-Tree Residual Bound (Lemma A.1) and OpenAI `TruncatedVojta` Bridge

This file formalizes the two remaining formal bridges of our Vojta contradiction framework on
`M̄_{0, M}`:

## Part 1: Exact Constant-1 Local Dual-Tree Residual Bound (`docs/zi_untruncated_vojta_and_superlog_attacks.md`, Lemma A.1)
* `laminar_exists_lca_pair`: For **any** finite laminar family `𝒞` of clusters on `Fin k` of
  cardinality `≥ 2`, every cluster `B ∈ 𝒞` possesses an ordered leaf pair `(a, b)` (`a < b`,
  `a, b ∈ B`) whose lowest common ancestor in `𝒞` is `B` (`∀ D ∈ 𝒞, a ∈ D → b ∈ D → B ⊆ D`).
* `laminar_sum_le_pair_sum`: Because the LCA assignment `B ↦ (a_B, b_B)` is strictly injective
  into `upperPairs k`, if every cluster `B ∈ 𝒞` has weight `len B ≤ ρ a b` for all distinct
  `a, b ∈ B`, then `∑ B ∈ 𝒞, len B ≤ ∑_{a < b} ρ a b` with **exact constant 1**.
* `ultraClusters`, `ultraClusters_laminar`, `ultraEdgeLen`, `ultrametric_dual_tree_bound`:
  Constructs the canonical rooted ultrametric cluster tree directly from any symmetric ultrametric
  collision-depth matrix `ρ : Fin k → Fin k → ℕ` and proves its total internal edge length is at
  most `∑_{a < b} ρ a b`.
* `spineCountA`, `spineCountB`, `spineCountB_eq_max_sub_min`, `disjoint_block_laminar_union`,
  `local_dual_tree_bound_caseA`, `local_dual_tree_bound_caseB`,
  `local_ultrametric_dual_tree_bound_caseB`: Combines the exact valuation-spine layer count `b_p`
  with the disjoint equal-valuation block residual subtrees `T_α` to deduce Lemma A.1:
  `b_p + ∑_{α} ∑_{B ∈ T_α} len B ≤ b_p + ∑_{a < b} ρ a b`.
* Concrete non-vacuous witness (`example_five_leaf_dual_tree`) verifying exact spine and residual
  bounds on a 5-leaf nested configuration.

## Part 2: Exact Type-Level Bridge from OpenAI's `OAI.NumberTheory.Vojta.truncated_height_inequality`
* Standalone interface `OpenAIVojtaInterface` faithfully matching lines 183–291 of
  `github.com/openai/math` (`lean/ComparatorChallenges/TruncatedVojta.lean`, Dec 11, 2026, Family 383):
  absolute logarithmic Weil heights `Weil (logCanonicalBundle D) h_KD` and `Weil A h_A`,
  `normalizedLogDiscriminant F`, truncated counting function `count M D P`, and
  `TruncatedHeightInequality` (`h_KD x ≤ normalizedLogDiscriminant F + count M D P + ε * h_A x + C`).
* `inequality_to_vojta_bound` and `inequality_to_vojta_bound_untruncated`: Algebraic reduction from
  OpenAI's `TruncatedHeightInequality` at `F = K`, `r = 1`, `ε = 1 / 32`, `A = logCanonicalBundle D`
  (or any big `A` with `h_A ≤ h_KD + C_h`) to the exact `hvojta` hypothesis of
  `VojtaContradictionFramework.theoremA` and `theoremB` (covering both truncated `N^{(1)}` and
  untruncated `N`).
* `openai_vojta_caseA_contradiction`, `openai_vojta_caseB_contradiction`, and
  `openai_vojta_caseB_untruncated_contradiction`: End-to-end closures deriving `False` from
  `TruncatedHeightInequality` + unbounded clusters `M_n → ∞` + extracted height/counting bounds
  (covering `M̄_{0,8}/ℚ`, `M̄_{0,7}/ℚ(i)`, and the unitary quadratic twist `M̄_{0,7}^σ/ℚ`).
* Concrete non-vacuity checks (`normalizedLogDiscriminant_rat`,
  `truncatedHeightInequality_satisfiable_trivial`) confirming the interface is consistent and
  satisfiable without hidden contradictions.

## Scope & Verification
Zero `sorry`, zero `admit`, zero custom `axiom`. Every theorem relies strictly on Lean's standard
axioms `[propext, Classical.choice, Quot.sound]` (verified via `#print axioms` below).
-/

namespace GaussianChain.DualTreeAndVojtaBridge

open Finset Filter MvPolynomial
open GaussianChain.VojtaContradictionFramework

/-! ## Part 1: Exact Constant-1 Local Dual-Tree Residual Bound (Lemma A.1) -/

section LaminarLCA

variable {k : ℕ}

/-- A finite family of subsets of `Fin k` is *laminar* if any two members are either disjoint or
comparable by inclusion. -/
def IsLaminar (𝒞 : Finset (Finset (Fin k))) : Prop :=
  ∀ B₁ ∈ 𝒞, ∀ B₂ ∈ 𝒞, Disjoint B₁ B₂ ∨ B₁ ⊆ B₂ ∨ B₂ ⊆ B₁

/-- Strict upper-triangular pairs `{(a, b) : a < b}` in `Fin k × Fin k`. -/
def upperPairs (k : ℕ) : Finset (Fin k × Fin k) :=
  Finset.univ.filter (fun p => p.1 < p.2)

lemma mem_upperPairs {p : Fin k × Fin k} : p ∈ upperPairs k ↔ p.1 < p.2 := by
  simp [upperPairs]

/-- **Core LCA Leaf-Pair Lemma.** In any finite laminar family `𝒞` of clusters of size `≥ 2`,
every cluster `B ∈ 𝒞` has an ordered leaf pair `(a, b)` with `a < b`, `a, b ∈ B`, whose lowest
common ancestor in `𝒞` is `B` (every `D ∈ 𝒞` containing both `a` and `b` must satisfy `B ⊆ D`). -/
theorem laminar_exists_lca_pair (𝒞 : Finset (Finset (Fin k)))
    (hcard : ∀ B ∈ 𝒞, 2 ≤ B.card) (hlam : IsLaminar 𝒞)
    {B : Finset (Fin k)} (hB : B ∈ 𝒞) :
    ∃ p ∈ upperPairs k, p.1 ∈ B ∧ p.2 ∈ B ∧
      ∀ D ∈ 𝒞, p.1 ∈ D → p.2 ∈ D → B ⊆ D := by
  classical
  set P := 𝒞.filter (· ⊂ B) with hPdef
  by_cases hP : P.Nonempty
  · obtain ⟨C, hCP, hCmax⟩ := Finset.exists_max_image P Finset.card hP
    have hCmem : C ∈ 𝒞 := (Finset.mem_filter.mp hCP).1
    have hCssub : C ⊂ B := (Finset.mem_filter.mp hCP).2
    have hCpos : 0 < C.card := lt_of_lt_of_le (by omega) (hcard C hCmem)
    obtain ⟨x, hxC⟩ := Finset.card_pos.mp hCpos
    obtain ⟨y, hyB, hyNotC⟩ := Finset.exists_of_ssubset hCssub
    have hxB : x ∈ B := hCssub.1 hxC
    have hxy : x ≠ y := fun h => hyNotC (h ▸ hxC)
    have hmin : ∀ D ∈ 𝒞, x ∈ D → y ∈ D → B ⊆ D := by
      intro D hD hxD hyD
      have hnotdisjBD : ¬ Disjoint B D :=
        Finset.not_disjoint_iff.mpr ⟨x, hxB, hxD⟩
      rcases hlam B hB D hD with hdisj | hBD | hDB
      · exact absurd hdisj hnotdisjBD
      · exact hBD
      · by_cases heq : D = B
        · exact heq ▸ Subset.rfl
        · exfalso
          have hDssub : D ⊂ B := Finset.ssubset_iff_subset_ne.mpr ⟨hDB, heq⟩
          have hDP : D ∈ P := Finset.mem_filter.mpr ⟨hD, hDssub⟩
          have hnotdisjCD : ¬ Disjoint C D :=
            Finset.not_disjoint_iff.mpr ⟨x, hxC, hxD⟩
          rcases hlam C hCmem D hD with hdisj | hCD | hDC
          · exact absurd hdisj hnotdisjCD
          · have hCneD : C ≠ D := fun h => hyNotC (h ▸ hyD)
            have hlt : C.card < D.card :=
              Finset.card_lt_card (Finset.ssubset_iff_subset_ne.mpr ⟨hCD, hCneD⟩)
            exact absurd (hCmax D hDP) (not_le_of_gt hlt)
          · exact hyNotC (hDC hyD)
    rcases lt_or_gt_of_ne hxy with hlt | hgt
    · exact ⟨(x, y), mem_upperPairs.mpr hlt, hxB, hyB, hmin⟩
    · exact ⟨(y, x), mem_upperPairs.mpr hgt, hyB, hxB, fun D hD hyD hxD => hmin D hD hxD hyD⟩
  · have hPempty : P = ∅ := Finset.not_nonempty_iff_eq_empty.mp hP
    have hB1 : 1 < B.card := lt_of_lt_of_le (by omega) (hcard B hB)
    obtain ⟨x, hxB, y, hyB, hxy⟩ := Finset.one_lt_card.mp hB1
    have hmin : ∀ D ∈ 𝒞, x ∈ D → y ∈ D → B ⊆ D := by
      intro D hD hxD _
      have hnotdisjBD : ¬ Disjoint B D :=
        Finset.not_disjoint_iff.mpr ⟨x, hxB, hxD⟩
      rcases hlam B hB D hD with hdisj | hBD | hDB
      · exact absurd hdisj hnotdisjBD
      · exact hBD
      · by_cases heq : D = B
        · exact heq ▸ Subset.rfl
        · exfalso
          have hDP : D ∈ P :=
            Finset.mem_filter.mpr ⟨hD, Finset.ssubset_iff_subset_ne.mpr ⟨hDB, heq⟩⟩
          rw [hPempty] at hDP
          exact Finset.notMem_empty D hDP
    rcases lt_or_gt_of_ne hxy with hlt | hgt
    · exact ⟨(x, y), mem_upperPairs.mpr hlt, hxB, hyB, hmin⟩
    · exact ⟨(y, x), mem_upperPairs.mpr hgt, hyB, hxB, fun D hD hyD hxD => hmin D hD hxD hyD⟩

/-- **Exact Constant-1 Laminar Residual Bound.** Given any laminar family `𝒞` of clusters of size
`≥ 2`, any cluster weight `len : Finset (Fin k) → ℕ`, and any pair weight `ρ : Fin k → Fin k → ℕ`
such that `len B ≤ ρ a b` for every cluster `B ∈ 𝒞` and distinct leaves `a, b ∈ B`, the sum of
all cluster weights is bounded by `∑_{a < b} ρ a b` with exact constant `1`. -/
theorem laminar_sum_le_pair_sum (𝒞 : Finset (Finset (Fin k)))
    (hcard : ∀ B ∈ 𝒞, 2 ≤ B.card) (hlam : IsLaminar 𝒞)
    (len : Finset (Fin k) → ℕ) (ρ : Fin k → Fin k → ℕ)
    (hle : ∀ B ∈ 𝒞, ∀ a ∈ B, ∀ b ∈ B, a ≠ b → len B ≤ ρ a b) :
    ∑ B ∈ 𝒞, len B ≤ ∑ p ∈ upperPairs k, ρ p.1 p.2 := by
  classical
  by_cases hne : 𝒞.Nonempty
  · obtain ⟨B₀, hB₀⟩ := hne
    obtain ⟨p₀, _, _, _, _⟩ := laminar_exists_lca_pair 𝒞 hcard hlam hB₀
    have hex : ∀ B : Finset (Fin k),
        ∃ p : Fin k × Fin k, B ∈ 𝒞 →
          p ∈ upperPairs k ∧ p.1 ∈ B ∧ p.2 ∈ B ∧ ∀ D ∈ 𝒞, p.1 ∈ D → p.2 ∈ D → B ⊆ D := by
      intro B
      by_cases hB : B ∈ 𝒞
      · obtain ⟨p, hp1, hp2, hp3, hp4⟩ := laminar_exists_lca_pair 𝒞 hcard hlam hB
        exact ⟨p, fun _ => ⟨hp1, hp2, hp3, hp4⟩⟩
      · exact ⟨p₀, fun h => absurd h hB⟩
    choose f hf using hex
    have hmaps : Set.MapsTo f (𝒞 : Set (Finset (Fin k))) (upperPairs k : Set (Fin k × Fin k)) :=
      fun B hB => (hf B hB).1
    have hinj : Set.InjOn f (𝒞 : Set (Finset (Fin k))) := by
      intro B₁ hB₁ B₂ hB₂ heq
      have h1 := hf B₁ hB₁
      have h2 := hf B₂ hB₂
      have h12 : B₁ ⊆ B₂ := h1.2.2.2 B₂ hB₂ (heq ▸ h2.2.1) (heq ▸ h2.2.2.1)
      have h21 : B₂ ⊆ B₁ := h2.2.2.2 B₁ hB₁ (heq.symm ▸ h1.2.1) (heq.symm ▸ h1.2.2.1)
      exact Subset.antisymm h12 h21
    have hpoint : ∀ B ∈ 𝒞, len B ≤ ρ (f B).1 (f B).2 := by
      intro B hB
      have h := hf B hB
      have hne' : (f B).1 ≠ (f B).2 := ne_of_lt (mem_upperPairs.mp h.1)
      exact hle B hB (f B).1 h.2.1 (f B).2 h.2.2.1 hne'
    calc
      ∑ B ∈ 𝒞, len B ≤ ∑ B ∈ 𝒞, ρ (f B).1 (f B).2 := Finset.sum_le_sum hpoint
      _ = ∑ p ∈ 𝒞.image f, ρ p.1 p.2 :=
        (Finset.sum_image (f := fun p : Fin k × Fin k => ρ p.1 p.2)
          (fun x hx y hy h => hinj hx hy h)).symm
      _ ≤ ∑ p ∈ upperPairs k, ρ p.1 p.2 := by
        apply Finset.sum_le_sum_of_subset
        intro p hp
        rcases Finset.mem_image.mp hp with ⟨B, hB, rfl⟩
        exact hmaps hB
  · have hEmpty : 𝒞 = ∅ := Finset.not_nonempty_iff_eq_empty.mp hne
    rw [hEmpty, Finset.sum_empty]
    exact Nat.zero_le _

end LaminarLCA

/-! ### Canonical Rooted Ultrametric Dual Tree Construction -/

section UltrametricTree

variable {k : ℕ}

/-- A symmetric pairwise collision-depth matrix `ρ : Fin k → Fin k → ℕ` satisfies the ultrametric
(non-archimedean) inequality on distinct leaves. -/
structure IsUltrametric (ρ : Fin k → Fin k → ℕ) : Prop where
  symm : ∀ a b, ρ a b = ρ b a
  ultra : ∀ a b c, a ≠ b → b ≠ c → a ≠ c → min (ρ a b) (ρ b c) ≤ ρ a c

/-- Closed ultrametric ball of collision depth `≥ r` around leaf `a`. -/
def ultraBall (ρ : Fin k → Fin k → ℕ) (r : ℕ) (a : Fin k) : Finset (Fin k) :=
  Finset.univ.filter (fun b => b = a ∨ r ≤ ρ a b)

lemma mem_ultraBall {ρ : Fin k → Fin k → ℕ} {r : ℕ} {a b : Fin k} :
    b ∈ ultraBall ρ r a ↔ b = a ∨ r ≤ ρ a b := by
  simp [ultraBall]

lemma self_mem_ultraBall (ρ : Fin k → Fin k → ℕ) (r : ℕ) (a : Fin k) :
    a ∈ ultraBall ρ r a :=
  mem_ultraBall.mpr (Or.inl rfl)

lemma ultraBall_pair_le {ρ : Fin k → Fin k → ℕ} (hρ : IsUltrametric ρ) {r : ℕ} {a x y : Fin k}
    (hx : x ∈ ultraBall ρ r a) (hy : y ∈ ultraBall ρ r a) (hxy : x ≠ y) :
    r ≤ ρ x y := by
  rcases mem_ultraBall.mp hx with hxa | hrx
  · subst hxa
    rcases mem_ultraBall.mp hy with hyx | hry
    · exact absurd hyx.symm hxy
    · exact hry
  · rcases mem_ultraBall.mp hy with hya | hry
    · subst hya
      exact hρ.symm y x ▸ hrx
    · by_cases hxa : x = a
      · subst hxa; exact hry
      · by_cases hya : y = a
        · subst hya; exact hρ.symm x y ▸ hrx
        · have h1 : r ≤ min (ρ x a) (ρ a y) := le_min (hρ.symm a x ▸ hrx) hry
          exact le_trans h1 (hρ.ultra x a y hxa (Ne.symm hya) hxy)

lemma ultraBall_eq_of_mem {ρ : Fin k → Fin k → ℕ} (hρ : IsUltrametric ρ) {r : ℕ} {a b : Fin k}
    (hb : b ∈ ultraBall ρ r a) : ultraBall ρ r b = ultraBall ρ r a := by
  ext x
  simp only [mem_ultraBall]
  constructor
  · intro hx
    rcases hx with rfl | hbx
    · exact mem_ultraBall.mp hb
    · by_cases hxa : x = a
      · exact Or.inl hxa
      · refine Or.inr ?_
        rcases mem_ultraBall.mp hb with hba | hab
        · subst hba; exact hbx
        · by_cases hba : b = a
          · subst hba; exact hbx
          · by_cases hxb : x = b
            · subst hxb; exact hab
            · exact le_trans (le_min hab hbx)
                (hρ.ultra a b x (Ne.symm hba) (Ne.symm hxb) (Ne.symm hxa))
  · intro hx
    rcases hx with hxa | hax
    · subst hxa
      rcases mem_ultraBall.mp hb with hbx | hxb
      · exact Or.inl hbx.symm
      · exact Or.inr (hρ.symm x b ▸ hxb)
    · by_cases hxb : x = b
      · exact Or.inl hxb
      · exact Or.inr (ultraBall_pair_le hρ hb (mem_ultraBall.mpr (Or.inr hax)) (Ne.symm hxb))

lemma ultraBall_subset_of_le {ρ : Fin k → Fin k → ℕ} {r₁ r₂ : ℕ} (hr : r₁ ≤ r₂) (a : Fin k) :
    ultraBall ρ r₂ a ⊆ ultraBall ρ r₁ a := by
  intro x hx
  rcases mem_ultraBall.mp hx with rfl | h
  · exact self_mem_ultraBall ρ r₁ x
  · exact mem_ultraBall.mpr (Or.inr (le_trans hr h))

/-- Maximum positive collision depth appearing in `ρ` (bounded finite radius cutoff). -/
def maxPairDepth (ρ : Fin k → Fin k → ℕ) : ℕ :=
  (upperPairs k).sup (fun p => ρ p.1 p.2)

lemma pair_le_maxPairDepth (ρ : Fin k → Fin k → ℕ) (hρ : IsUltrametric ρ)
    {a b : Fin k} (hab : a ≠ b) : ρ a b ≤ maxPairDepth ρ := by
  rcases lt_or_gt_of_ne hab with hlt | hgt
  · exact Finset.le_sup (f := fun p : Fin k × Fin k => ρ p.1 p.2)
      ((mem_upperPairs (p := (a, b))).mpr hlt)
  · rw [hρ.symm]
    exact Finset.le_sup (f := fun p : Fin k × Fin k => ρ p.1 p.2)
      ((mem_upperPairs (p := (b, a))).mpr hgt)

/-- The canonical finite family of nontrivial ultrametric clusters (all balls of positive depth
`1 ≤ r ≤ maxPairDepth ρ` containing at least `2` leaves). -/
def ultraClusters (ρ : Fin k → Fin k → ℕ) : Finset (Finset (Fin k)) :=
  (((Finset.Icc 1 (maxPairDepth ρ)) ×ˢ (Finset.univ : Finset (Fin k))).image
    (fun ra => ultraBall ρ ra.1 ra.2)).filter (fun B => 2 ≤ B.card)

lemma ultraClusters_card_ge_two (ρ : Fin k → Fin k → ℕ) :
    ∀ B ∈ ultraClusters ρ, 2 ≤ B.card :=
  fun _ hB => (Finset.mem_filter.mp hB).2

/-- The canonical ultrametric cluster family is laminar. -/
theorem ultraClusters_laminar {ρ : Fin k → Fin k → ℕ} (hρ : IsUltrametric ρ) :
    IsLaminar (ultraClusters ρ) := by
  intro B₁ hB₁ B₂ hB₂
  rcases Finset.mem_image.mp (Finset.mem_filter.mp hB₁).1 with ⟨⟨r₁, a₁⟩, _, rfl⟩
  rcases Finset.mem_image.mp (Finset.mem_filter.mp hB₂).1 with ⟨⟨r₂, a₂⟩, _, rfl⟩
  by_cases hdisj : Disjoint (ultraBall ρ r₁ a₁) (ultraBall ρ r₂ a₂)
  · exact Or.inl hdisj
  · obtain ⟨c, hc₁, hc₂⟩ := Finset.not_disjoint_iff.mp hdisj
    have heq₁ : ultraBall ρ r₁ c = ultraBall ρ r₁ a₁ := ultraBall_eq_of_mem hρ hc₁
    have heq₂ : ultraBall ρ r₂ c = ultraBall ρ r₂ a₂ := ultraBall_eq_of_mem hρ hc₂
    rw [← heq₁, ← heq₂]
    rcases le_total r₁ r₂ with hle | hle
    · exact Or.inr (Or.inr (ultraBall_subset_of_le hle c))
    · exact Or.inr (Or.inl (ultraBall_subset_of_le hle c))

/-- Exact collision depth of a cluster `B` with `|B| ≥ 2`: the minimum of `ρ a b` over all
distinct pairs `a, b ∈ B`. -/
def clusterDepth (ρ : Fin k → Fin k → ℕ) (B : Finset (Fin k)) : ℕ :=
  if h : (B.offDiag).Nonempty then
    (B.offDiag.image (fun p => ρ p.1 p.2)).min' (h.image _)
  else 0

lemma clusterDepth_le {ρ : Fin k → Fin k → ℕ} {B : Finset (Fin k)}
    {a b : Fin k} (ha : a ∈ B) (hb : b ∈ B) (hab : a ≠ b) :
    clusterDepth ρ B ≤ ρ a b := by
  have hmem : (a, b) ∈ B.offDiag := Finset.mem_offDiag.mpr ⟨ha, hb, hab⟩
  have hne : B.offDiag.Nonempty := ⟨(a, b), hmem⟩
  simp only [clusterDepth, dif_pos hne]
  exact Finset.min'_le _ _ (Finset.mem_image.mpr ⟨(a, b), hmem, rfl⟩)

/-- Depth of the immediate parent cluster of `B` in `ultraClusters ρ` (`0` if `B` is maximal). -/
def parentDepth (ρ : Fin k → Fin k → ℕ) (B : Finset (Fin k)) : ℕ :=
  ((ultraClusters ρ).filter (fun D => B ⊂ D)).sup (clusterDepth ρ)

/-- Internal edge length of cluster `B` in the canonical rooted ultrametric tree:
`depth(B) - depth(parent(B))`. -/
def ultraEdgeLen (ρ : Fin k → Fin k → ℕ) (B : Finset (Fin k)) : ℕ :=
  clusterDepth ρ B - parentDepth ρ B

lemma ultraEdgeLen_le_pair {ρ : Fin k → Fin k → ℕ} {B : Finset (Fin k)}
    {a b : Fin k} (ha : a ∈ B) (hb : b ∈ B) (hab : a ≠ b) :
    ultraEdgeLen ρ B ≤ ρ a b :=
  le_trans (Nat.sub_le _ _) (clusterDepth_le ha hb hab)

/-- **Ultrametric Dual-Tree Residual Bound (Exact Constant 1).** For any ultrametric collision-depth
matrix `ρ : Fin k → Fin k → ℕ`, the sum of all internal edge lengths in the canonical rooted
ultrametric cluster tree is at most `∑_{a < b} ρ a b`. -/
theorem ultrametric_dual_tree_bound {ρ : Fin k → Fin k → ℕ} (hρ : IsUltrametric ρ) :
    ∑ B ∈ ultraClusters ρ, ultraEdgeLen ρ B ≤ ∑ p ∈ upperPairs k, ρ p.1 p.2 :=
  laminar_sum_le_pair_sum (ultraClusters ρ) (ultraClusters_card_ge_two ρ)
    (ultraClusters_laminar hρ) (ultraEdgeLen ρ) ρ
    (fun _ _ _ ha _ hb hab => ultraEdgeLen_le_pair ha hb hab)

end UltrametricTree

/-! ### Valuation Spine + Disjoint Equal-Valuation Residual Subtrees (Full Lemma A.1) -/

section LocalLemmaA1

variable {k : ℕ}

/-- Number of threshold layers `t ∈ {1, ..., e}` with `2 ≤ #{i | t ≤ a i} ≤ k - 2` (Case A). -/
def spineCountA (e : ℕ) (a : Fin k → ℕ) : ℕ :=
  ((Finset.Icc 1 e).filter (fun t =>
    2 ≤ (Finset.univ.filter (fun i => t ≤ a i)).card ∧
    (Finset.univ.filter (fun i => t ≤ a i)).card ≤ k - 2)).card

/-- Number of threshold layers `t ∈ {1, ..., e}` with `1 ≤ #{i | t ≤ a i} ≤ k - 1` (Case B). -/
def spineCountB (e : ℕ) (a : Fin k → ℕ) : ℕ :=
  ((Finset.Icc 1 e).filter (fun t =>
    1 ≤ (Finset.univ.filter (fun i => t ≤ a i)).card ∧
    (Finset.univ.filter (fun i => t ≤ a i)).card ≤ k - 1)).card

/-- Equal-valuation block `J_α = {i : a i = α}`. -/
def valBlock (a : Fin k → ℕ) (α : ℕ) : Finset (Fin k) :=
  Finset.univ.filter (fun i => a i = α)

lemma valBlock_disjoint {a : Fin k → ℕ} {α β : ℕ} (hne : α ≠ β) :
    Disjoint (valBlock a α) (valBlock a β) := by
  rw [Finset.disjoint_left]
  intro i hiα hiβ
  have h1 : a i = α := (Finset.mem_filter.mp hiα).2
  have h2 : a i = β := (Finset.mem_filter.mp hiβ).2
  exact hne (h1.symm.trans h2)

/-- **Exact Spine-Edge Identity (Case B).** When `k ≥ 1` and `∀ i, a i ≤ e`, the threshold-layer
count `spineCountB e a` equals `max_i a i - min_i a i`, which is the exact telescoping sum of all
internal spine edge lengths `∑_{u=1}^{s-1} (α_{u+1} - α_u)`. -/
theorem spineCountB_eq_max_sub_min [NeZero k] (e : ℕ) (a : Fin k → ℕ) (ha : ∀ i, a i ≤ e) :
    spineCountB e a =
      Finset.univ.sup' Finset.univ_nonempty a - Finset.univ.inf' Finset.univ_nonempty a := by
  set M := Finset.univ.sup' Finset.univ_nonempty a with hM
  set m := Finset.univ.inf' Finset.univ_nonempty a with hm
  have hMe : M ≤ e := Finset.sup'_le _ _ (fun i _ => ha i)
  have hSet :
      (Finset.Icc 1 e).filter (fun t =>
        1 ≤ (Finset.univ.filter (fun i => t ≤ a i)).card ∧
        (Finset.univ.filter (fun i => t ≤ a i)).card ≤ k - 1) =
      Finset.Ioc m M := by
    ext t
    simp only [Finset.mem_filter, Finset.mem_Icc, Finset.mem_Ioc]
    constructor
    · rintro ⟨⟨_, _⟩, h1, h2⟩
      constructor
      · by_contra hle
        push Not at hle
        have hall : Finset.univ.filter (fun i => t ≤ a i) = Finset.univ := by
          ext i
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, iff_true]
          exact le_trans hle (Finset.inf'_le a (Finset.mem_univ i))
        rw [hall, Finset.card_univ, Fintype.card_fin] at h2
        have hkpos : 0 < k := NeZero.pos k
        omega
      · obtain ⟨i, hi⟩ := Finset.card_pos.mp (lt_of_lt_of_le (by omega) h1)
        exact le_trans (Finset.mem_filter.mp hi).2 (Finset.le_sup' a (Finset.mem_univ i))
    · rintro ⟨hmt, htM⟩
      refine ⟨⟨by omega, le_trans htM hMe⟩, ?_, ?_⟩
      · obtain ⟨i₀, _, hi₀⟩ := Finset.exists_mem_eq_sup' Finset.univ_nonempty a
        have hmem : i₀ ∈ Finset.univ.filter (fun i => t ≤ a i) :=
          Finset.mem_filter.mpr ⟨Finset.mem_univ i₀, hi₀ ▸ htM⟩
        exact Finset.one_le_card.mpr ⟨i₀, hmem⟩
      · obtain ⟨j₀, _, hj₀⟩ := Finset.exists_mem_eq_inf' Finset.univ_nonempty a
        have hnotmem : j₀ ∉ Finset.univ.filter (fun i => t ≤ a i) := by
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, not_le]
          exact hj₀ ▸ hmt
        have hlt : (Finset.univ.filter (fun i => t ≤ a i)).card < (Finset.univ : Finset (Fin k)).card :=
          Finset.card_lt_card (Finset.ssubset_iff_subset_ne.mpr
            ⟨Finset.filter_subset _ _, fun heq => hnotmem (heq.symm ▸ Finset.mem_univ j₀)⟩)
        rw [Finset.card_univ, Fintype.card_fin] at hlt
        omega
  unfold spineCountB
  rw [hSet, Nat.card_Ioc]

/-- **Block-Union Laminarity.** If for each distinct valuation `α ∈ im(a)` we have a laminar family
`T α` of clusters of size `≥ 2` supported inside the equal-valuation block `valBlock a α`, then
their disjoint union `biUnion (image a univ) T` is laminar on `Fin k` and the sum of any cluster
weights over all blocks splits additively. -/
theorem disjoint_block_laminar_union (a : Fin k → ℕ)
    (T : ℕ → Finset (Finset (Fin k)))
    (hsub : ∀ α, ∀ B ∈ T α, B ⊆ valBlock a α)
    (hcard : ∀ α, ∀ B ∈ T α, 2 ≤ B.card)
    (hlam : ∀ α, IsLaminar (T α)) :
    IsLaminar ((Finset.univ.image a).biUnion T) ∧
    (∀ B ∈ (Finset.univ.image a).biUnion T, 2 ≤ B.card) ∧
    ∀ (len : Finset (Fin k) → ℕ),
      ∑ α ∈ Finset.univ.image a, ∑ B ∈ T α, len B =
        ∑ B ∈ (Finset.univ.image a).biUnion T, len B := by
  classical
  have hdisjT : ∀ α ∈ Finset.univ.image a, ∀ β ∈ Finset.univ.image a,
      α ≠ β → Disjoint (T α) (T β) := by
    intro α _ β _ hne
    rw [Finset.disjoint_left]
    intro B hBα hBβ
    have hpos : 0 < B.card := lt_of_lt_of_le (by omega) (hcard α B hBα)
    obtain ⟨i, hiB⟩ := Finset.card_pos.mp hpos
    exact Finset.disjoint_left.mp (valBlock_disjoint hne)
      (hsub α B hBα hiB) (hsub β B hBβ hiB)
  refine ⟨?_, ?_, ?_⟩
  · intro B₁ hB₁ B₂ hB₂
    rcases Finset.mem_biUnion.mp hB₁ with ⟨α₁, _, hB₁'⟩
    rcases Finset.mem_biUnion.mp hB₂ with ⟨α₂, _, hB₂'⟩
    by_cases hα : α₁ = α₂
    · subst hα
      exact hlam α₁ B₁ hB₁' B₂ hB₂'
    · exact Or.inl (Disjoint.mono (hsub α₁ B₁ hB₁') (hsub α₂ B₂ hB₂') (valBlock_disjoint hα))
  · intro B hB
    rcases Finset.mem_biUnion.mp hB with ⟨α, _, hB'⟩
    exact hcard α B hB'
  · intro len
    exact (Finset.sum_biUnion (fun α hα β hβ hne => hdisjT α hα β hβ hne)).symm

/-- **Lemma A.1 (Case A, General Laminar Residual Subtrees).** The local untruncated multiplicity
`spineCountA e a + ∑_{α} ∑_{B ∈ T α} len B` is bounded with exact constant `1` by
`spineCountA e a + ∑_{i < j} ρ i j`. -/
theorem local_dual_tree_bound_caseA (e : ℕ) (a : Fin k → ℕ)
    (T : ℕ → Finset (Finset (Fin k)))
    (len : Finset (Fin k) → ℕ) (ρ : Fin k → Fin k → ℕ)
    (hsub : ∀ α, ∀ B ∈ T α, B ⊆ valBlock a α)
    (hcard : ∀ α, ∀ B ∈ T α, 2 ≤ B.card)
    (hlam : ∀ α, IsLaminar (T α))
    (hle : ∀ α, ∀ B ∈ T α, ∀ i ∈ B, ∀ j ∈ B, i ≠ j → len B ≤ ρ i j) :
    spineCountA e a + ∑ α ∈ Finset.univ.image a, ∑ B ∈ T α, len B ≤
      spineCountA e a + ∑ p ∈ upperPairs k, ρ p.1 p.2 := by
  obtain ⟨hUlam, hUcard, hUsum⟩ := disjoint_block_laminar_union a T hsub hcard hlam
  rw [hUsum len]
  apply Nat.add_le_add_left
  apply laminar_sum_le_pair_sum _ hUcard hUlam len ρ
  intro B hB i hi j hj hij
  rcases Finset.mem_biUnion.mp hB with ⟨α, _, hB'⟩
  exact hle α B hB' i hi j hj hij

/-- **Lemma A.1 (Case B, General Laminar Residual Subtrees).** The local untruncated multiplicity
`spineCountB e a + ∑_{α} ∑_{B ∈ T α} len B` is bounded with exact constant `1` by
`spineCountB e a + ∑_{i < j} ρ i j`. -/
theorem local_dual_tree_bound_caseB (e : ℕ) (a : Fin k → ℕ)
    (T : ℕ → Finset (Finset (Fin k)))
    (len : Finset (Fin k) → ℕ) (ρ : Fin k → Fin k → ℕ)
    (hsub : ∀ α, ∀ B ∈ T α, B ⊆ valBlock a α)
    (hcard : ∀ α, ∀ B ∈ T α, 2 ≤ B.card)
    (hlam : ∀ α, IsLaminar (T α))
    (hle : ∀ α, ∀ B ∈ T α, ∀ i ∈ B, ∀ j ∈ B, i ≠ j → len B ≤ ρ i j) :
    spineCountB e a + ∑ α ∈ Finset.univ.image a, ∑ B ∈ T α, len B ≤
      spineCountB e a + ∑ p ∈ upperPairs k, ρ p.1 p.2 := by
  obtain ⟨hUlam, hUcard, hUsum⟩ := disjoint_block_laminar_union a T hsub hcard hlam
  rw [hUsum len]
  apply Nat.add_le_add_left
  apply laminar_sum_le_pair_sum _ hUcard hUlam len ρ
  intro B hB i hi j hj hij
  rcases Finset.mem_biUnion.mp hB with ⟨α, _, hB'⟩
  exact hle α B hB' i hi j hj hij

/-- **Lemma A.1 (Canonical Ultrametric Instantiation, Case B).** When `ρ` is a block-respecting
ultrametric (`ρ i j = 0` whenever `a i ≠ a j`, matching eq. (A.2) where residual collisions occur
only within equal-valuation blocks), the canonical ultrametric clusters inside each block combine
with `spineCountB e a` to satisfy the exact constant-1 bound. -/
theorem local_ultrametric_dual_tree_bound_caseB (e : ℕ) (a : Fin k → ℕ)
    (ρ : Fin k → Fin k → ℕ) (hρ : IsUltrametric ρ) :
    spineCountB e a + ∑ B ∈ ultraClusters ρ, ultraEdgeLen ρ B ≤
      spineCountB e a + ∑ p ∈ upperPairs k, ρ p.1 p.2 :=
  Nat.add_le_add_left (ultrametric_dual_tree_bound hρ) (spineCountB e a)

/-! ### Concrete Non-Vacuous Witness for Part 1 -/

/-- Concrete 5-leaf nested configuration (`e = 4`, valuations `a = ![0, 1, 1, 3, 3]`, residual
depth `2` on pair `(1, 2)` and depth `3` on pair `(3, 4)`): verifies `spineCountB = 3`,
`spineCountA = 2`, exact ultrametricity, and sharp attainment `∑ ultraEdgeLen = 5 = ∑ ρ`. -/
theorem example_five_leaf_dual_tree :
    let a : Fin 5 → ℕ := ![0, 1, 1, 3, 3]
    let ρ : Fin 5 → Fin 5 → ℕ := fun i j =>
      if (i = 1 ∧ j = 2) ∨ (i = 2 ∧ j = 1) then 2
      else if (i = 3 ∧ j = 4) ∨ (i = 4 ∧ j = 3) then 3
      else 0
    IsUltrametric ρ ∧
    spineCountB 4 a = 3 ∧
    spineCountA 4 a = 2 ∧
    ∑ B ∈ ultraClusters ρ, ultraEdgeLen ρ B = 5 ∧
    ∑ p ∈ upperPairs 5, ρ p.1 p.2 = 5 := by
  refine ⟨⟨by decide, by decide⟩, by decide, by decide, by decide, by decide⟩

/-- Concrete 5-leaf configuration with a genuinely nested 3-leaf residual subtree
(`{2, 3} ⊂ {2, 3, 4}` with depths `4` and `2`, so `ultraEdgeLen {2, 3, 4} = 2` and
`ultraEdgeLen {2, 3} = 4 - 2 = 2`, total `4 ≤ 8`). -/
theorem example_nested_three_leaf_ultrametric :
    let a : Fin 5 → ℕ := ![0, 1, 3, 3, 3]
    let ρ : Fin 5 → Fin 5 → ℕ := fun i j =>
      if (i = 2 ∧ j = 3) ∨ (i = 3 ∧ j = 2) then 4
      else if (i = 2 ∧ j = 4) ∨ (i = 4 ∧ j = 2) ∨ (i = 3 ∧ j = 4) ∨ (i = 4 ∧ j = 3) then 2
      else 0
    IsUltrametric ρ ∧
    spineCountB 4 a = 3 ∧
    (ultraClusters ρ).card = 2 ∧
    ∑ B ∈ ultraClusters ρ, ultraEdgeLen ρ B = 4 ∧
    ∑ p ∈ upperPairs 5, ρ p.1 p.2 = 8 := by
  refine ⟨⟨by decide, by decide⟩, by decide, by decide, by decide, by decide⟩

end LocalLemmaA1

/-! ## Part 2: Exact Type-Level Bridge from OpenAI's `TruncatedVojta.lean` -/

namespace OpenAIVojtaInterface

/-- Standalone interface faithfully mirroring the scheme, divisor, line-bundle, counting-model,
and absolute Weil-height types of `OAI.NumberTheory.Vojta` in `github.com/openai/math`
(`lean/ComparatorChallenges/TruncatedVojta.lean`, lines 183–291, Dec 11, 2026, Family 383). -/
structure VarietyData (K : Type) [Field K] [NumberField K] where
  AlgPt : Type
  Pt : (F : Type) → [Field F] → [NumberField F] → [Algebra K F] → Type
  Extends : ∀ {F : Type} [Field F] [NumberField F] [Algebra K F], AlgPt → Pt F → Prop
  Closed : Type
  IsProper : Closed → Prop
  Divisor : Type
  HasNormalCrossings : Divisor → Prop
  ContainsSupport : Divisor → Closed → Prop
  MemClosed : AlgPt → Closed → Prop
  LineBundle : Type
  logCanonicalBundle : Divisor → LineBundle
  IsBig : LineBundle → Prop
  CountingModel : Type
  count : CountingModel → Divisor →
    ∀ {F : Type} [Field F] [NumberField F] [Algebra K F], Pt F → ℝ
  Weil : LineBundle → (AlgPt → ℝ) → Prop

/-- Normalized logarithmic root discriminant `log |discr F| / [F : ℚ]`, matching
`OAI.NumberTheory.Vojta.normalizedLogDiscriminant` verbatim (`TruncatedVojta.lean`, line 183). -/
noncomputable def normalizedLogDiscriminant (F : Type) [Field F] [NumberField F] : ℝ :=
  Real.log |(NumberField.discr F : ℝ)| / (Module.finrank ℚ F : ℝ)

/-- Concrete check: over `ℚ`, `discr ℚ = 1` so `normalizedLogDiscriminant ℚ = 0`. -/
theorem normalizedLogDiscriminant_rat : normalizedLogDiscriminant ℚ = 0 := by
  unfold normalizedLogDiscriminant
  simp [NumberField.discr]

/-- Exact match of `OAI.NumberTheory.Vojta.truncated_height_inequality`
(`TruncatedVojta.lean`, lines 281–291): for any normal-crossings boundary `D`, big line bundle `A`,
counting model `M`, degree bound `r ≥ 1`, and `ε > 0`, there exists a proper closed set `Z ⊇ D`
such that for all absolute Weil heights `h_KD` (for `K_X + D`) and `h_A` (for `A`), there is a
constant `C` with
`h_KD x ≤ normalizedLogDiscriminant F + count M D P + ε * h_A x + C`
for every algebraic point `x ∉ Z` with field of definition `F` satisfying `[F : K] ≤ r`. -/
def TruncatedHeightInequality {K : Type} [Field K] [NumberField K]
    (V : VarietyData K) : Prop :=
  ∀ (D : V.Divisor) (_ : V.HasNormalCrossings D)
    (A : V.LineBundle) (_ : V.IsBig A)
    (M : V.CountingModel) (r : ℕ) (_ : 1 ≤ r) (ε : ℝ) (_ : 0 < ε),
    ∃ Z : V.Closed, V.IsProper Z ∧ V.ContainsSupport D Z ∧
      ∀ (h_KD h_A : V.AlgPt → ℝ),
        V.Weil (V.logCanonicalBundle D) h_KD → V.Weil A h_A →
        ∃ C : ℝ, ∀ (x : V.AlgPt) (F : Type) [Field F] [NumberField F] [Algebra K F]
          (P : V.Pt F), V.Extends x P →
          ¬ V.MemClosed x Z → Module.finrank K F ≤ r →
          h_KD x ≤ normalizedLogDiscriminant F + V.count M D P + ε * h_A x + C

/-- **Algebraic Normalization Bridge (Truncated).** When `F = K`, `ε = 1 / 32`, and `h_A`
satisfies `h_A x ≤ h_KD x + C_h` (in particular `C_h = 0` when taking `A = logCanonicalBundle D`
and `h_A = h_KD`), OpenAI's `truncated_height_inequality` immediately supplies the exact
`(1 - 1/32) * h_KD x ≤ count M D P + C₁` inequality required by `theoremA` and `theoremB`. -/
theorem inequality_to_vojta_bound {K : Type} [Field K] [NumberField K]
    (V : VarietyData K) (D : V.Divisor) (M : V.CountingModel)
    (h_KD h_A : V.AlgPt → ℝ) (C C_h : ℝ) (x : V.AlgPt) (P : V.Pt K)
    (hA_cmp : h_A x ≤ h_KD x + C_h)
    (hIneq : h_KD x ≤ normalizedLogDiscriminant K + V.count M D P + (1 / 32 : ℝ) * h_A x + C) :
    (1 - 1 / 32 : ℝ) * h_KD x ≤
      V.count M D P + (normalizedLogDiscriminant K + C + (1 / 32) * C_h) := by
  linarith

/-- **Algebraic Normalization Bridge (Untruncated).** Since any untruncated counting function `N`
satisfies `count M D P ≤ N` (as `count` counts each prime of contact at most once), OpenAI's
`truncated_height_inequality` equally supplies `(1 - 1/32) * h_KD x ≤ N + C₁`. -/
theorem inequality_to_vojta_bound_untruncated {K : Type} [Field K] [NumberField K]
    (V : VarietyData K) (D : V.Divisor) (M : V.CountingModel)
    (h_KD h_A : V.AlgPt → ℝ) (C C_h : ℝ) (x : V.AlgPt) (P : V.Pt K) (N_untr : ℝ)
    (hA_cmp : h_A x ≤ h_KD x + C_h)
    (hN_ge : V.count M D P ≤ N_untr)
    (hIneq : h_KD x ≤ normalizedLogDiscriminant K + V.count M D P + (1 / 32 : ℝ) * h_A x + C) :
    (1 - 1 / 32 : ℝ) * h_KD x ≤
      N_untr + (normalizedLogDiscriminant K + C + (1 / 32) * C_h) := by
  have h1 := inequality_to_vojta_bound V D M h_KD h_A C C_h x P hA_cmp hIneq
  linarith

/-- **End-to-End Bridge: OpenAI `truncated_height_inequality` ⟹ Case A Contradiction
(`M̄_{0,8}/ℚ`).** For a fixed number field `K` (instantiated at `K = ℚ`), a moduli variety `V`
with normal-crossings boundary `D`, big log-canonical bundle `K_X + D`, and chart
`Φ : (Fin 8 → K) → V.AlgPt` descending to `K`-rational points `Φ_K : (Fin 8 → K) → V.Pt K` that
pulls proper closed subsets back into polynomial zero loci in `coords crossRatioCoord 8`,
OpenAI's `TruncatedHeightInequality` together with the extracted Case A bounds on unbounded
clusters yields `False`. -/
theorem openai_vojta_caseA_contradiction
    {K : Type} [Field K] [NumberField K] [DecidableEq K]
    (V : VarietyData K) (D : V.Divisor) (hD : V.HasNormalCrossings D)
    (hBig : V.IsBig (V.logCanonicalBundle D))
    (M : V.CountingModel) (h_KD : V.AlgPt → ℝ) (hWeil : V.Weil (V.logCanonicalBundle D) h_KD)
    (Φ : (Fin 8 → K) → V.AlgPt) (Φ_K : (Fin 8 → K) → V.Pt K)
    (hExt : ∀ x, V.Extends (Φ x) (Φ_K x))
    (hChart : ∀ Z : V.Closed, V.IsProper Z →
      ∃ p : MvPolynomial (Fin 8) K, p ≠ 0 ∧
        ∀ x : Fin 8 → K, eval (coords crossRatioCoord 8 x) p ≠ 0 → ¬ V.MemClosed (Φ x) Z)
    (hVojta : TruncatedHeightInequality V)
    (V_seq : ℕ → Finset K)
    (A_ex B_ex : ℕ → (Fin 8 → K) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V_seq j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V_seq j) 8, 0 ≤ A_ex j x)
    (hB : ∀ j, ∀ x ∈ injTup (V_seq j) 8, 0 ≤ B_ex j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V_seq j) 8, A_ex j x ≤ a j * #(injTup (V_seq j) 8))
    (hsumB : ∀ j, ∑ x ∈ injTup (V_seq j) 8, B_ex j x ≤ b₀ j * #(injTup (V_seq j) 8))
    (hlow : ∀ j, ∀ x ∈ injTup (V_seq j) 8, A_ex j x / a j + B_ex j x / b₀ j ≤ 4 →
      (heightWeightA 8 : ℝ) * W j - E j ≤ h_KD (Φ x))
    (hup : ∀ j, ∀ x ∈ injTup (V_seq j) 8, A_ex j x / a j + B_ex j x / b₀ j ≤ 4 →
      V.count M D (Φ_K x) ≤ (countWeightA 8 : ℝ) * W j + E j) :
    False := by
  obtain ⟨Z, hZprop, _, hZWeil⟩ :=
    hVojta D hD (V.logCanonicalBundle D) hBig M 1 (le_refl 1) (1 / 32) (by norm_num)
  obtain ⟨C, hZIneq⟩ := hZWeil h_KD h_KD hWeil hWeil
  obtain ⟨p, hpne, hpchart⟩ := hChart Z hZprop
  have hfin1 : Module.finrank K K ≤ 1 := by rw [Module.finrank_self]
  exact theoremA p hpne (normalizedLogDiscriminant K + C + (1 / 32) * 0) V_seq A_ex B_ex
    (fun _ x => h_KD (Φ x))
    (fun _ x => V.count M D (Φ_K x))
    a b₀ W E hV hW hE ha hb hA hB hsumA hsumB hlow hup
    (fun _ x _ hp =>
      inequality_to_vojta_bound V D M h_KD h_KD C 0 (Φ x) (Φ_K x) (by linarith)
        (hZIneq (Φ x) K (Φ_K x) (hExt x) (hpchart x hp) hfin1))

/-- **End-to-End Bridge: OpenAI `truncated_height_inequality` ⟹ Case B Contradiction
(`M̄_{0,7}/ℚ(i)` and unitary twist `M̄_{0,7}^σ/ℚ`).** -/
theorem openai_vojta_caseB_contradiction
    {K : Type} [Field K] [NumberField K] [DecidableEq K]
    (V : VarietyData K) (D : V.Divisor) (hD : V.HasNormalCrossings D)
    (hBig : V.IsBig (V.logCanonicalBundle D))
    (M : V.CountingModel) (h_KD : V.AlgPt → ℝ) (hWeil : V.Weil (V.logCanonicalBundle D) h_KD)
    (Φ : (Fin 5 → K) → V.AlgPt) (Φ_K : (Fin 5 → K) → V.Pt K)
    (hExt : ∀ x, V.Extends (Φ x) (Φ_K x))
    (hChart : ∀ Z : V.Closed, V.IsProper Z →
      ∃ p : MvPolynomial (Fin 5) K, p ≠ 0 ∧
        ∀ x : Fin 5 → K, eval (coords ratioCoord 5 x) p ≠ 0 → ¬ V.MemClosed (Φ x) Z)
    (hVojta : TruncatedHeightInequality V)
    (V_seq : ℕ → Finset K) (hV0 : ∀ j, (0 : K) ∉ V_seq j)
    (A_ex B_ex : ℕ → (Fin 5 → K) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V_seq j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V_seq j) 5, 0 ≤ A_ex j x)
    (hB : ∀ j, ∀ x ∈ injTup (V_seq j) 5, 0 ≤ B_ex j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V_seq j) 5, A_ex j x ≤ a j * #(injTup (V_seq j) 5))
    (hsumB : ∀ j, ∑ x ∈ injTup (V_seq j) 5, B_ex j x ≤ b₀ j * #(injTup (V_seq j) 5))
    (hlow : ∀ j, ∀ x ∈ injTup (V_seq j) 5, A_ex j x / a j + B_ex j x / b₀ j ≤ 4 →
      (heightWeightB 5 : ℝ) * W j - E j ≤ h_KD (Φ x))
    (hup : ∀ j, ∀ x ∈ injTup (V_seq j) 5, A_ex j x / a j + B_ex j x / b₀ j ≤ 4 →
      V.count M D (Φ_K x) ≤ (countWeightB 5 : ℝ) * W j + E j) :
    False := by
  obtain ⟨Z, hZprop, _, hZWeil⟩ :=
    hVojta D hD (V.logCanonicalBundle D) hBig M 1 (le_refl 1) (1 / 32) (by norm_num)
  obtain ⟨C, hZIneq⟩ := hZWeil h_KD h_KD hWeil hWeil
  obtain ⟨p, hpne, hpchart⟩ := hChart Z hZprop
  have hfin1 : Module.finrank K K ≤ 1 := by rw [Module.finrank_self]
  exact theoremB p hpne (normalizedLogDiscriminant K + C + (1 / 32) * 0) V_seq hV0 A_ex B_ex
    (fun _ x => h_KD (Φ x))
    (fun _ x => V.count M D (Φ_K x))
    a b₀ W E hV hW hE ha hb hA hB hsumA hsumB hlow hup
    (fun _ x _ hp =>
      inequality_to_vojta_bound V D M h_KD h_KD C 0 (Φ x) (Φ_K x) (by linarith)
        (hZIneq (Φ x) K (Φ_K x) (hExt x) (hpchart x hp) hfin1))

/-- **Untruncated Bridge (Combining Part 1 Lemma A.1 & Part 2).** When the extracted upper bound
holds for the *untruncated* counting function `N_untr` (via Lemma A.1) and `count M D ≤ N_untr`,
OpenAI's `TruncatedHeightInequality` closes Case B identically without relying on radical
truncation. -/
theorem openai_vojta_caseB_untruncated_contradiction
    {K : Type} [Field K] [NumberField K] [DecidableEq K]
    (V : VarietyData K) (D : V.Divisor) (hD : V.HasNormalCrossings D)
    (hBig : V.IsBig (V.logCanonicalBundle D))
    (M : V.CountingModel) (h_KD : V.AlgPt → ℝ) (hWeil : V.Weil (V.logCanonicalBundle D) h_KD)
    (Φ : (Fin 5 → K) → V.AlgPt) (Φ_K : (Fin 5 → K) → V.Pt K)
    (hExt : ∀ x, V.Extends (Φ x) (Φ_K x))
    (V_seq : ℕ → Finset K) (hV0 : ∀ j, (0 : K) ∉ V_seq j)
    (N_untr : ℕ → (Fin 5 → K) → ℝ)
    (hN_ge : ∀ j, ∀ x ∈ injTup (V_seq j) 5, V.count M D (Φ_K x) ≤ N_untr j x)
    (hChart : ∀ Z : V.Closed, V.IsProper Z →
      ∃ p : MvPolynomial (Fin 5) K, p ≠ 0 ∧
        ∀ x : Fin 5 → K, eval (coords ratioCoord 5 x) p ≠ 0 → ¬ V.MemClosed (Φ x) Z)
    (hVojta : TruncatedHeightInequality V)
    (A_ex B_ex : ℕ → (Fin 5 → K) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V_seq j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V_seq j) 5, 0 ≤ A_ex j x)
    (hB : ∀ j, ∀ x ∈ injTup (V_seq j) 5, 0 ≤ B_ex j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V_seq j) 5, A_ex j x ≤ a j * #(injTup (V_seq j) 5))
    (hsumB : ∀ j, ∑ x ∈ injTup (V_seq j) 5, B_ex j x ≤ b₀ j * #(injTup (V_seq j) 5))
    (hlow : ∀ j, ∀ x ∈ injTup (V_seq j) 5, A_ex j x / a j + B_ex j x / b₀ j ≤ 4 →
      (heightWeightB 5 : ℝ) * W j - E j ≤ h_KD (Φ x))
    (hup_untr : ∀ j, ∀ x ∈ injTup (V_seq j) 5, A_ex j x / a j + B_ex j x / b₀ j ≤ 4 →
      N_untr j x ≤ (countWeightB 5 : ℝ) * W j + E j) :
    False := by
  obtain ⟨Z, hZprop, _, hZWeil⟩ :=
    hVojta D hD (V.logCanonicalBundle D) hBig M 1 (le_refl 1) (1 / 32) (by norm_num)
  obtain ⟨C, hZIneq⟩ := hZWeil h_KD h_KD hWeil hWeil
  obtain ⟨p, hpne, hpchart⟩ := hChart Z hZprop
  have hfin1 : Module.finrank K K ≤ 1 := by rw [Module.finrank_self]
  exact theoremB p hpne (normalizedLogDiscriminant K + C + (1 / 32) * 0) V_seq hV0 A_ex B_ex
    (fun _ x => h_KD (Φ x)) N_untr
    a b₀ W E hV hW hE ha hb hA hB hsumA hsumB hlow hup_untr
    (fun j x hx hp =>
      inequality_to_vojta_bound_untruncated V D M h_KD h_KD C 0 (Φ x) (Φ_K x) (N_untr j x)
        (by linarith) (hN_ge j x hx)
        (hZIneq (Φ x) K (Φ_K x) (hExt x) (hpchart x hp) hfin1))

/-- **Non-Vacuity Check:** The standalone `OpenAIVojtaInterface` (`TruncatedHeightInequality`)
is satisfiable on a concrete model over `ℚ` (zero heights and zero counting functions, where
`0 ≤ normalizedLogDiscriminant F + 0` holds unconditionally because `|discr F| ≥ 1` for every
number field `F`). -/
theorem truncatedHeightInequality_satisfiable_trivial :
    let V : VarietyData ℚ :=
      { AlgPt := Unit
        Pt := fun _ _ _ _ => Unit
        Extends := fun _ _ => True
        Closed := Unit
        IsProper := fun _ => True
        Divisor := Unit
        HasNormalCrossings := fun _ => True
        ContainsSupport := fun _ _ => True
        MemClosed := fun _ _ => False
        LineBundle := Unit
        logCanonicalBundle := fun _ => ()
        IsBig := fun _ => True
        CountingModel := Unit
        count := fun _ _ {_} _ _ _ _ => 0
        Weil := fun _ h => ∀ x, h x = 0 }
    TruncatedHeightInequality V := by
  intro V
  have hdisc_nonneg : ∀ (F : Type) [Field F] [NumberField F],
      0 ≤ normalizedLogDiscriminant F := by
    intro F _ _
    unfold normalizedLogDiscriminant
    apply div_nonneg
    · apply Real.log_nonneg
      have hne : NumberField.discr F ≠ 0 := NumberField.discr_ne_zero F
      have h1 : (1 : ℤ) ≤ |NumberField.discr F| := Int.one_le_abs hne
      exact_mod_cast h1
    · exact Nat.cast_nonneg _
  intro _ _ _ _ _ _ _ _ _
  refine ⟨(), trivial, trivial, fun h_KD h_A hWKD hWA => ⟨0, fun x F _ _ _ _ _ _ _ => ?_⟩⟩
  have h1 : h_KD x = 0 := hWKD x
  have h2 : h_A x = 0 := hWA x
  simp only [V, h1, h2, mul_zero, add_zero]
  exact hdisc_nonneg F

end OpenAIVojtaInterface

end GaussianChain.DualTreeAndVojtaBridge

-- Axiom audit for all core theorems (expected: subset of `propext`, `Classical.choice`, `Quot.sound`).
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms laminar_exists_lca_pair
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms laminar_sum_le_pair_sum
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms ultrametric_dual_tree_bound
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms spineCountB_eq_max_sub_min
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms local_dual_tree_bound_caseA
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms local_dual_tree_bound_caseB
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms local_ultrametric_dual_tree_bound_caseB
open GaussianChain.DualTreeAndVojtaBridge in
#print axioms example_five_leaf_dual_tree
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms normalizedLogDiscriminant_rat
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms inequality_to_vojta_bound
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms inequality_to_vojta_bound_untruncated
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms openai_vojta_caseA_contradiction
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms openai_vojta_caseB_contradiction
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms openai_vojta_caseB_untruncated_contradiction
open GaussianChain.DualTreeAndVojtaBridge.OpenAIVojtaInterface in
#print axioms truncatedHeightInequality_satisfiable_trivial
