import Mathlib

/-!
# The Vojta contradiction framework on `M̄_{0,M}`: combinatorial and algebraic engine

This file formalizes the unconditional algebraic/combinatorial core of
`docs/vojta_contradiction_framework_zi.md` and
`docs/zi_untruncated_vojta_and_superlog_attacks.md`.

* `markov_dense_extraction` (Lemma 2.1): if two nonnegative functions have
  averages at most `a` and `b₀`, then at least half of the sample space satisfies
  `A / a + B / b₀ ≤ 4`.
* `tower_schwartz_zippel` (Lemma 3.1): a dependent Schwartz–Zippel lemma on ordered
  tuples of *distinct* elements of a finite set, for coordinate systems whose newest
  coordinate is injective in the newest entry.
* `uniform_escape` (Corollary 3.2): a dense set of tuples cannot lie inside the zero
  locus of a fixed nonzero polynomial once the ground set is large.
* `ratioCoord_injective`, `crossRatioCoord_injective`: the two concrete coordinate
  systems used in Cases B and A (ratios `x_j / x_1`, and cross-ratios against three
  fixed points).
* Knudsen log-canonical sums: `heightWeightA_eq`, `heightWeightB_eq`, and the
  counting-function sums `countWeightA_eq`, `countWeightB_eq`, plus the explicit
  margins `caseA_margin_eight` (`k = 8`) and `caseB_margin_five` (`k = 5`), and the
  constant-factor margins `caseA_constFactor_margin`, `caseB_constFactor_margin`.
* `vojta_dichotomy`, `vojta_dichotomy_constFactor`, `theoremA`, `theoremB`,
  `theorem_constFactor_caseA`, `theorem_constFactor_caseB`: the abstract contradiction
  closure (Theorems A/B of the prose note; with `N` read as the untruncated counting
  function they are Theorems A'/B').

## Scope

The arithmetic-geometric inputs — that the height `h_{K+Δ}` and the (untruncated)
counting function `N(Δ, ·)` of the moduli point of a good tuple obey the extracted
lower/upper bounds, and that a proper Zariski-closed subset of `M̄_{0,M}` lies in the
zero locus of a nonzero polynomial in the rigidified coordinates — are recorded as
explicit hypotheses. Vojta's conjecture itself enters only as a hypothesis
(`hvojta`), stated off the zero locus of a fixed nonzero polynomial `p`; it is satisfiable
on its own (e.g. `h = N = 0`, `C₁ = 0`), and the contradiction arises only from its
combination with the extracted bounds and `E = o(W)`. The non-contradiction forms
`vojta_dichotomy` / `vojta_dichotomy_constFactor` state the quantitative inequality directly.

Deferred (prose only, not formalized here): the Gaussian-integer extraction of the bounds
`hlow`/`hup` (`docs/exact_nested_profile_residual_extraction.md`, §4 of the Vojta framework
note), the stable-reduction dual-tree bound (Lemma A.1) for the untruncated counting function,
and the identification of boundary divisors of `M̄_{0,M}` with dual-tree edges. No uniform
lattice-point theorem is asserted unconditionally.
-/

namespace GaussianChain.VojtaContradictionFramework

open Finset

/-! ## 1. Dense Markov extraction (Lemma 2.1) -/

/-- **Lemma 2.1.** If `A, B ≥ 0` on a finite set `Ω` with `∑ A ≤ a·|Ω|` and
`∑ B ≤ b₀·|Ω|` (`a, b₀ > 0`), then at least half of `Ω` satisfies
`A ω / a + B ω / b₀ ≤ 4`. -/
theorem markov_dense_extraction {ι : Type*} (Ω : Finset ι) (A B : ι → ℝ) (a b₀ : ℝ)
    (ha : 0 < a) (hb : 0 < b₀)
    (hA : ∀ ω ∈ Ω, 0 ≤ A ω) (hB : ∀ ω ∈ Ω, 0 ≤ B ω)
    (hsumA : ∑ ω ∈ Ω, A ω ≤ a * #Ω) (hsumB : ∑ ω ∈ Ω, B ω ≤ b₀ * #Ω) :
    #Ω ≤ 2 * #{ω ∈ Ω | A ω / a + B ω / b₀ ≤ 4} := by
  classical
  set Φ : ι → ℝ := fun ω => A ω / a + B ω / b₀ with hΦ
  have hΦnn : ∀ ω ∈ Ω, 0 ≤ Φ ω := fun ω hω =>
    add_nonneg (div_nonneg (hA ω hω) ha.le) (div_nonneg (hB ω hω) hb.le)
  have hsumΦ : ∑ ω ∈ Ω, Φ ω ≤ 2 * #Ω := by
    have h1 : ∑ ω ∈ Ω, A ω / a ≤ #Ω := by
      rw [← Finset.sum_div, div_le_iff₀ ha]; linarith
    have h2 : ∑ ω ∈ Ω, B ω / b₀ ≤ #Ω := by
      rw [← Finset.sum_div, div_le_iff₀ hb]; linarith
    simp only [hΦ, Finset.sum_add_distrib]
    linarith
  set Bd := Ω.filter (fun ω => ¬ Φ ω ≤ 4) with hBd
  set Gd := Ω.filter (fun ω => Φ ω ≤ 4) with hGd
  have hsplit : #Gd + #Bd = #Ω := Finset.card_filter_add_card_filter_not _
  have hbad : 4 * (#Bd : ℝ) ≤ 2 * #Ω := by
    calc 4 * (#Bd : ℝ) = ∑ _ω ∈ Bd, (4 : ℝ) := by simp [mul_comm]
      _ ≤ ∑ ω ∈ Bd, Φ ω := by
          apply Finset.sum_le_sum
          intro ω hω
          exact le_of_lt (not_le.mp (Finset.mem_filter.mp hω).2)
      _ ≤ ∑ ω ∈ Ω, Φ ω := by
          apply Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
          intro ω hω _
          exact hΦnn ω hω
      _ ≤ 2 * #Ω := hsumΦ
  have hsplitR : (#Gd : ℝ) + #Bd = #Ω := by exact_mod_cast hsplit
  have : (#Ω : ℝ) ≤ 2 * #Gd := by linarith
  exact_mod_cast this

/-! ## 2. Ordered tuples of distinct elements -/

variable {β : Type*}

/-- Ordered `n`-tuples of pairwise distinct entries of `V`. -/
noncomputable def injTup (V : Finset β) (n : ℕ) : Finset (Fin n → β) := by
  classical
  exact (Fintype.piFinset fun _ : Fin n => V).filter Function.Injective

theorem mem_injTup {V : Finset β} {n : ℕ} {x : Fin n → β} :
    x ∈ injTup V n ↔ (∀ i, x i ∈ V) ∧ Function.Injective x := by
  classical
  unfold injTup
  rw [Finset.mem_filter, Fintype.mem_piFinset]

theorem cons_mem_injTup {V : Finset β} {n : ℕ} {a : β} {y : Fin n → β} :
    (Fin.cons a y : Fin (n + 1) → β) ∈ injTup V (n + 1) ↔
      y ∈ injTup V n ∧ a ∈ V ∧ a ∉ Set.range y := by
  rw [mem_injTup, mem_injTup, Fin.cons_injective_iff, Fin.forall_fin_succ]
  simp only [Fin.cons_zero, Fin.cons_succ]
  tauto

theorem tail_mem_injTup {V : Finset β} {n : ℕ} {x : Fin (n + 1) → β}
    (hx : x ∈ injTup V (n + 1)) : Fin.tail x ∈ injTup V n := by
  rw [← Fin.cons_self_tail x, cons_mem_injTup] at hx
  exact hx.1

/-- Fiber decomposition of a filtered set of `(n+1)`-tuples along `Fin.tail`. -/
theorem card_filter_injTup_succ [DecidableEq β] (V : Finset β) (n : ℕ)
    (P : (Fin (n + 1) → β) → Prop) [DecidablePred P] :
    #{x ∈ injTup V (n + 1) | P x} =
      ∑ y ∈ injTup V n, #{a ∈ V | a ∉ Set.range y ∧ P (Fin.cons a y)} := by
  classical
  rw [Finset.card_eq_sum_card_fiberwise (f := Fin.tail) (t := injTup V n)
    (fun x hx => tail_mem_injTup (Finset.mem_filter.mp hx).1)]
  apply Finset.sum_congr rfl
  intro y hy
  have hset : {x ∈ {x ∈ injTup V (n + 1) | P x} | Fin.tail x = y} =
      Finset.image (fun a => (Fin.cons a y : Fin (n + 1) → β))
        {a ∈ V | a ∉ Set.range y ∧ P (Fin.cons a y)} := by
    ext x
    simp only [Finset.mem_filter, Finset.mem_image]
    constructor
    · rintro ⟨⟨hx, hPx⟩, rfl⟩
      refine ⟨x 0, ?_, Fin.cons_self_tail x⟩
      rw [← Fin.cons_self_tail x, cons_mem_injTup] at hx
      exact ⟨hx.2.1, hx.2.2, by rwa [Fin.cons_self_tail]⟩
    · rintro ⟨a, ⟨haV, har, hP⟩, rfl⟩
      exact ⟨⟨cons_mem_injTup.mpr ⟨hy, haV, har⟩, hP⟩, Fin.tail_cons _ _⟩
  rw [hset]
  exact Finset.card_image_of_injective _ (fun a b h => by simpa using congrFun h 0)

/-- The admissible new entries over an injective `n`-tuple number `#V - n`. -/
theorem card_fiber [DecidableEq β] (V : Finset β) (n : ℕ) (y : Fin n → β)
    (hy : y ∈ injTup V n) : #{a ∈ V | a ∉ Set.range y} = #V - n := by
  classical
  rw [mem_injTup] at hy
  have hsub : Finset.univ.image y ⊆ V := by
    intro b hb
    obtain ⟨i, _, rfl⟩ := Finset.mem_image.mp hb
    exact hy.1 i
  have hset : {a ∈ V | a ∉ Set.range y} = V \ Finset.univ.image y := by
    ext a
    simp [Set.mem_range]
  rw [hset, Finset.card_sdiff_of_subset hsub,
    Finset.card_image_of_injective _ hy.2, Finset.card_univ, Fintype.card_fin]

theorem card_injTup_succ [DecidableEq β] (V : Finset β) (n : ℕ) :
    #(injTup V (n + 1)) = (#V - n) * #(injTup V n) := by
  classical
  have h := card_filter_injTup_succ V n (fun _ => True)
  simp only [and_true] at h
  rw [Finset.filter_true_of_mem (fun _ _ => trivial)] at h
  rw [h, Finset.sum_congr rfl (fun y hy => card_fiber V n y hy), Finset.sum_const,
    smul_eq_mul, mul_comm]

theorem card_injTup_zero (V : Finset β) : #(injTup V 0) = 1 := by
  classical
  have : injTup V 0 = {Fin.elim0} := by
    ext x
    simp only [Finset.mem_singleton]
    constructor
    · intro _; funext i; exact i.elim0
    · rintro rfl
      exact mem_injTup.mpr ⟨fun i => i.elim0, fun i => i.elim0⟩
  rw [this, Finset.card_singleton]

theorem card_injTup_pos [DecidableEq β] (V : Finset β) :
    ∀ n, n ≤ #V → 0 < #(injTup V n)
  | 0, _ => by rw [card_injTup_zero]; exact Nat.one_pos
  | n + 1, h => by
      rw [card_injTup_succ]
      exact Nat.mul_pos (by omega) (card_injTup_pos V n (by omega))

/-- The number of distinct-entry ordered `n`-tuples from `V` is the falling factorial
`#V (#V - 1) ⋯ (#V - n + 1)`. -/
theorem card_injTup [DecidableEq β] (V : Finset β) :
    ∀ n, #(injTup V n) = (#V).descFactorial n
  | 0 => by rw [card_injTup_zero, Nat.descFactorial_zero]
  | n + 1 => by rw [card_injTup_succ, card_injTup V n, Nat.descFactorial_succ]

/-! ## 3. Dependent (tower) Schwartz–Zippel on distinct tuples (Lemma 3.1) -/

variable {F : Type*} [Field F]

/-- A coordinate system: `g m a y` is the coordinate attached when the new entry `a` is
prepended to an `m`-tuple `y` (newest entry first). -/
def coords {F : Type*} (g : (m : ℕ) → β → (Fin m → β) → F) :
    (n : ℕ) → (Fin n → β) → (Fin n → F)
  | 0, _ => Fin.elim0
  | m + 1, x => Fin.cons (g m (x 0) (Fin.tail x)) (coords g m (Fin.tail x))

theorem coords_cons {F : Type*} (g : (m : ℕ) → β → (Fin m → β) → F) (m : ℕ) (a : β)
    (y : Fin m → β) :
    coords g (m + 1) (Fin.cons a y) = Fin.cons (g m a y) (coords g m y) := by
  simp [coords]

/-- Injectivity of a coordinate system in the newest entry. -/
def CoordInjective {F : Type*} (V : Finset β) (g : (m : ℕ) → β → (Fin m → β) → F) : Prop :=
  ∀ m (y : Fin m → β), y ∈ injTup V m →
    Set.InjOn (fun a => g m a y) {a | a ∈ V ∧ a ∉ Set.range y}

variable [DecidableEq F]

open MvPolynomial in
/-- **Lemma 3.1 (Tower Schwartz–Zippel).** For a coordinate system injective in the newest
entry and a nonzero polynomial `p` in `n` variables, the number of distinct-entry `n`-tuples
from `V` at which `p` vanishes, times `#V + 1 - n`, is at most `deg p` times the number of
all such tuples. -/
theorem tower_schwartz_zippel [DecidableEq β] (V : Finset β)
    (g : (m : ℕ) → β → (Fin m → β) → F) (hg : CoordInjective V g) :
    ∀ (n : ℕ) (p : MvPolynomial (Fin n) F), p ≠ 0 →
      #{x ∈ injTup V n | eval (coords g n x) p = 0} * (#V + 1 - n) ≤
        p.totalDegree * #(injTup V n)
  | 0, p, hp => by
      classical
      have hzero : {x ∈ injTup V 0 | eval (coords g 0 x) p = 0} = ∅ := by
        apply Finset.filter_false_of_mem
        intro x _
        rw [p.eq_C_of_isEmpty, eval_C]
        intro h0
        apply hp
        rw [p.eq_C_of_isEmpty, h0, C_0]
      rw [hzero, Finset.card_empty, zero_mul]
      exact Nat.zero_le _
  | n + 1, p, hp => by
      classical
      set p' : Polynomial (MvPolynomial (Fin n) F) := finSuccEquiv F n p with hp'
      set d0 := p'.natDegree with hd0
      set c := p'.leadingCoeff with hc
      have hp'0 : p' ≠ 0 := EmbeddingLike.map_ne_zero_iff.2 hp
      have hc0 : c ≠ 0 := by simpa [c] using hp'0
      have hdeg : c.totalDegree + d0 ≤ p.totalDegree :=
        totalDegree_coeff_finSuccEquiv_add_le p d0 (by simpa [Polynomial.leadingCoeff] using hc0)
      have IH := tower_schwartz_zippel V g hg n c hc0
      set Zc := #{y ∈ injTup V n | eval (coords g n y) c = 0} with hZc
      set T := #(injTup V n) with hT
      -- Fiber bound.
      have hfib : ∀ y ∈ injTup V n,
          #{a ∈ V | a ∉ Set.range y ∧ eval (coords g (n + 1) (Fin.cons a y)) p = 0} ≤
            if eval (coords g n y) c = 0 then #V - n else d0 := by
        intro y hy
        split_ifs with hcy
        · calc _ ≤ #{a ∈ V | a ∉ Set.range y} := by
                apply Finset.card_le_card
                intro a ha
                simp only [Finset.mem_filter] at ha ⊢
                exact ⟨ha.1, ha.2.1⟩
            _ = #V - n := card_fiber V n y hy
        · set q := p'.map (eval (coords g n y)) with hq
          have hqdeg : q.natDegree = d0 := by
            rw [hq, hd0, Polynomial.natDegree_map_of_leadingCoeff_ne_zero _ hcy]
          have hq0 : q ≠ 0 := by
            intro h
            apply hcy
            have hcoef : q.coeff d0 = eval (coords g n y) c := by
              rw [hq, Polynomial.coeff_map, hc, Polynomial.leadingCoeff, hd0]
            rw [← hcoef, h, Polynomial.coeff_zero]
          calc _ ≤ #q.roots.toFinset := by
                apply Finset.card_le_card_of_injOn (fun a => g n a y)
                · intro a ha
                  simp only [Finset.coe_filter, Set.mem_setOf_eq] at ha
                  simp only [Finset.mem_coe, Multiset.mem_toFinset,
                    Polynomial.mem_roots hq0, Polynomial.IsRoot.def]
                  have h2 := ha.2.2
                  rw [coords_cons, eval_eq_eval_mv_eval'] at h2
                  simpa [hq, hp'] using h2
                · intro a ha b hb hab
                  simp only [Finset.coe_filter, Set.mem_setOf_eq] at ha hb
                  exact hg n y hy ⟨ha.1, ha.2.1⟩ ⟨hb.1, hb.2.1⟩ hab
            _ ≤ Multiset.card q.roots := Multiset.toFinset_card_le _
            _ ≤ q.natDegree := Polynomial.card_roots' q
            _ = d0 := hqdeg
      have hZ : #{x ∈ injTup V (n + 1) | eval (coords g (n + 1) x) p = 0} ≤
          (#V - n) * Zc + d0 * T := by
        rw [card_filter_injTup_succ]
        calc _ ≤ ∑ y ∈ injTup V n, (if eval (coords g n y) c = 0 then #V - n else d0) :=
              Finset.sum_le_sum hfib
          _ = (#V - n) * Zc + d0 * #{y ∈ injTup V n | ¬ eval (coords g n y) c = 0} := by
              rw [Finset.sum_ite, Finset.sum_const, Finset.sum_const, smul_eq_mul, smul_eq_mul,
                mul_comm, mul_comm (#_) d0]
          _ ≤ (#V - n) * Zc + d0 * T := by
              apply Nat.add_le_add_left
              exact Nat.mul_le_mul_left _ (Finset.card_filter_le _ _)
      have hTs : #(injTup V (n + 1)) = (#V - n) * T := card_injTup_succ V n
      have hsub : #V + 1 - (n + 1) = #V - n := by omega
      rw [hsub, hTs]
      have hle : #V - n ≤ #V + 1 - n := by omega
      calc #{x ∈ injTup V (n + 1) | eval (coords g (n + 1) x) p = 0} * (#V - n)
          ≤ ((#V - n) * Zc + d0 * T) * (#V - n) := Nat.mul_le_mul_right _ hZ
        _ = (#V - n) * (Zc * (#V - n)) + (#V - n) * (d0 * T) := by ring
        _ ≤ (#V - n) * (Zc * (#V + 1 - n)) + (#V - n) * (d0 * T) := by
            apply Nat.add_le_add_right
            exact Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hle)
        _ ≤ (#V - n) * (c.totalDegree * T) + (#V - n) * (d0 * T) := by
            apply Nat.add_le_add_right
            exact Nat.mul_le_mul_left _ IH
        _ = (c.totalDegree + d0) * ((#V - n) * T) := by ring
        _ ≤ p.totalDegree * ((#V - n) * T) := Nat.mul_le_mul_right _ hdeg

open MvPolynomial in
/-- **Corollary 3.2 (Uniform escape).** If `#V ≥ n + 2·deg p` and `G` contains at least half
of all distinct-entry `n`-tuples, then some tuple of `G` lies off the zero locus of `p`. -/
theorem uniform_escape [DecidableEq β] (V : Finset β)
    (g : (m : ℕ) → β → (Fin m → β) → F) (hg : CoordInjective V g)
    (n : ℕ) (p : MvPolynomial (Fin n) F) (hp : p ≠ 0)
    (G : Finset (Fin n → β)) (hGsub : G ⊆ injTup V n) (hGdense : #(injTup V n) ≤ 2 * #G)
    (hM : n + 2 * p.totalDegree ≤ #V) :
    ∃ x ∈ G, eval (coords g n x) p ≠ 0 := by
  classical
  by_contra hcon
  push Not at hcon
  have hGZ : G ⊆ {x ∈ injTup V n | eval (coords g n x) p = 0} := by
    intro x hx
    exact Finset.mem_filter.mpr ⟨hGsub hx, hcon x hx⟩
  have hSZ := tower_schwartz_zippel V g hg n p hp
  have hTpos := card_injTup_pos V n (by omega)
  set Z := #{x ∈ injTup V n | eval (coords g n x) p = 0}
  have hGZc : #G ≤ Z := Finset.card_le_card hGZ
  have hZpos : 0 < Z := by omega
  have h1 : Z * (#V + 1 - n) ≤ p.totalDegree * (2 * Z) :=
    hSZ.trans (Nat.mul_le_mul_left _ (by omega))
  have h2 : 2 * p.totalDegree + 1 ≤ #V + 1 - n := by omega
  have h3 : Z * (2 * p.totalDegree + 1) ≤ p.totalDegree * (2 * Z) :=
    (Nat.mul_le_mul_left _ h2).trans h1
  nlinarith

/-! ## 4. The two concrete coordinate systems -/

/-- Case B coordinates over `M̄_{0,k+2}/ℚ(i)`: the new entry divided by the oldest entry
(the oldest entry itself is a dummy coordinate). -/
noncomputable def ratioCoord : (m : ℕ) → F → (Fin m → F) → F
  | 0, a, _ => a
  | m + 1, a, y => a / y (Fin.last m)

omit [DecidableEq F] in
theorem ratioCoord_injective (V : Finset F) (h0 : (0 : F) ∉ V) :
    CoordInjective V (ratioCoord (F := F)) := by
  intro m y hy a _ b _ hab
  cases m with
  | zero => simpa [ratioCoord] using hab
  | succ m =>
      have hy0 : y (Fin.last m) ≠ 0 := by
        intro h
        apply h0
        rw [← h]
        exact (mem_injTup.mp hy).1 _
      simp only [ratioCoord] at hab
      exact (div_left_inj' hy0).mp hab

/-- The cross-ratio `CR(x₁, x₂; x₃, a) = ((x₁ - x₃)(x₂ - a)) / ((x₁ - a)(x₂ - x₃))`. -/
def crossRatio (x₁ x₂ x₃ a : F) : F := ((x₁ - x₃) * (x₂ - a)) / ((x₁ - a) * (x₂ - x₃))

omit [DecidableEq F] in
theorem crossRatio_injOn (x₁ x₂ x₃ : F) (h12 : x₁ ≠ x₂) (h13 : x₁ ≠ x₃) (h23 : x₂ ≠ x₃)
    {a b : F} (ha : a ≠ x₁) (hb : b ≠ x₁) (hab : crossRatio x₁ x₂ x₃ a = crossRatio x₁ x₂ x₃ b) :
    a = b := by
  unfold crossRatio at hab
  have h1a : x₁ - a ≠ 0 := sub_ne_zero.mpr (Ne.symm ha)
  have h1b : x₁ - b ≠ 0 := sub_ne_zero.mpr (Ne.symm hb)
  have h13' : x₁ - x₃ ≠ 0 := sub_ne_zero.mpr h13
  have h23' : x₂ - x₃ ≠ 0 := sub_ne_zero.mpr h23
  rw [div_eq_div_iff (mul_ne_zero h1a h23') (mul_ne_zero h1b h23')] at hab
  have key : (x₁ - x₃) * (x₂ - x₃) * ((a - b) * (x₂ - x₁)) = 0 := by linear_combination hab
  rcases mul_eq_zero.mp key with h | h
  · exact absurd h (mul_ne_zero h13' h23')
  · rcases mul_eq_zero.mp h with h | h
    · exact sub_eq_zero.mp h
    · exact absurd (sub_eq_zero.mp h) (Ne.symm h12)

/-- Case A coordinates over `M̄_{0,k}/ℚ`: once three entries are present, the cross-ratio of
the new entry against the three oldest entries (the first three are dummy coordinates). -/
noncomputable def crossRatioCoord (m : ℕ) (a : F) (y : Fin m → F) : F :=
  if h : 3 ≤ m then
    crossRatio (y ⟨m - 1, by omega⟩) (y ⟨m - 2, by omega⟩) (y ⟨m - 3, by omega⟩) a
  else a

omit [DecidableEq F] in
theorem crossRatioCoord_injective (V : Finset F) :
    CoordInjective V (crossRatioCoord (F := F)) := by
  intro m y hy a ha b hb hab
  have hinj := (mem_injTup.mp hy).2
  unfold crossRatioCoord at hab
  split_ifs at hab with h3
  · have hne : ∀ {i j : ℕ} (hi : i < m) (hj : j < m), i ≠ j →
        y ⟨i, hi⟩ ≠ y ⟨j, hj⟩ := fun hi hj hij h => hij (Fin.mk.inj_iff.mp (hinj h))
    refine crossRatio_injOn _ _ _ (hne _ _ (by omega)) (hne _ _ (by omega))
      (hne _ _ (by omega)) ?_ ?_ hab
    · intro h; exact ha.2 ⟨_, h.symm⟩
    · intro h; exact hb.2 ⟨_, h.symm⟩
  · exact hab

/-! ## 5. Knudsen log-canonical sums and exact margins -/

/-- `∑_{r=0}^{k} C(k,r)·r·(k-r) = k(k-1)·2^{k-2}`, stated as `4·S = k(k-1)·2^k`. -/
theorem four_mul_sum_choose_mul_mul_sub (k : ℕ) :
    4 * ∑ r ∈ range (k + 1), k.choose r * (r * (k - r)) = k * (k - 1) * 2 ^ k := by
  rcases k with _ | _ | n
  · simp
  · simp [Finset.sum_range_succ]
  · have hterm : ∀ i ∈ range (n + 1),
        (n + 2).choose (i + 1) * ((i + 1) * (n + 2 - (i + 1))) =
          (n + 2) * (n + 1) * n.choose i := by
      intro i hi
      have hi' : i ≤ n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
      have e1 : (n + 2) * (n + 1).choose i = (n + 2).choose (i + 1) * (i + 1) :=
        Nat.add_one_mul_choose_eq (n + 1) i
      have e2 : n.choose i * (n + 1) = (n + 1).choose i * (n + 1 - i) := Nat.choose_mul_succ_eq n i
      have e3 : n + 2 - (i + 1) = n + 1 - i := by omega
      rw [e3]
      calc (n + 2).choose (i + 1) * ((i + 1) * (n + 1 - i))
          = ((n + 2).choose (i + 1) * (i + 1)) * (n + 1 - i) := by ring
        _ = (n + 2) * ((n + 1).choose i * (n + 1 - i)) := by rw [← e1]; ring
        _ = (n + 2) * (n + 1) * n.choose i := by rw [← e2]; ring
    rw [Finset.sum_range_succ', Finset.sum_range_succ, Finset.sum_congr rfl hterm,
      ← Finset.mul_sum, Nat.sum_range_choose]
    simp only [Nat.choose_self, Nat.sub_self, mul_zero, zero_mul, add_zero]
    rw [show n + 1 + 1 - 1 = n + 1 by omega, pow_succ, pow_succ]
    ring

/-- Rational form: `∑_{r=0}^{k} C(k,r)·r·(k-r) = k(k-1)2^k/4` in `ℚ`. -/
theorem sum_choose_mul_mul_sub_rat (k : ℕ) :
    ∑ r ∈ range (k + 1), (k.choose r : ℚ) * ((r : ℚ) * ((k : ℚ) - r)) =
      (k : ℚ) * ((k : ℚ) - 1) * 2 ^ k / 4 := by
  have h := four_mul_sum_choose_mul_mul_sub k
  have hcast : ∑ r ∈ range (k + 1), (k.choose r : ℚ) * ((r : ℚ) * ((k : ℚ) - r)) =
      ((∑ r ∈ range (k + 1), k.choose r * (r * (k - r)) : ℕ) : ℚ) := by
    push_cast
    apply Finset.sum_congr rfl
    intro r hr
    have hr' : r ≤ k := Nat.lt_succ_iff.mp (Finset.mem_range.mp hr)
    rw [Nat.cast_sub hr']
  rw [hcast]
  have h' : (4 : ℚ) * ((∑ r ∈ range (k + 1), k.choose r * (r * (k - r)) : ℕ) : ℚ) =
      (k : ℚ) * ((k : ℚ) - 1) * 2 ^ k := by
    rcases k with _ | k
    · simp
    · have := congrArg (fun t : ℕ => (t : ℚ)) h
      push_cast at this
      simpa using this
  linarith

/-- The Knudsen coefficient `c_M(r) = r(M-r)/(M-1) - 1` of `Δ_r` in `K + Δ` on `M̄_{0,M}`. -/
noncomputable def knudsenCoeff (M r : ℕ) : ℚ := (r : ℚ) * ((M : ℚ) - r) / ((M : ℚ) - 1) - 1

/-- Split off the two lowest and two highest terms of a sum over `range (n+5)`. -/
theorem sum_range_split_four (f : ℕ → ℚ) (n : ℕ) :
    ∑ r ∈ range (n + 5), f r = f 0 + f 1 + ∑ r ∈ Icc 2 (n + 2), f r + f (n + 3) + f (n + 4) := by
  rw [← Finset.Ico_add_one_right_eq_Icc, Finset.sum_Ico_eq_sum_range,
    show n + 2 + 1 - 2 = n + 1 by omega]
  rw [Finset.sum_range_succ, Finset.sum_range_succ, Finset.sum_range_succ',
    Finset.sum_range_succ']
  have : ∑ i ∈ range (n + 1), f (i + 1 + 1) = ∑ i ∈ range (n + 1), f (2 + i) :=
    Finset.sum_congr rfl (fun i _ => by congr 1; omega)
  rw [this]
  ring

/-- Split off the lowest and highest terms of a sum over `range (n+3)`. -/
theorem sum_range_split_two (f : ℕ → ℚ) (n : ℕ) :
    ∑ r ∈ range (n + 3), f r = f 0 + ∑ r ∈ Icc 1 (n + 1), f r + f (n + 2) := by
  rw [← Finset.Ico_add_one_right_eq_Icc, Finset.sum_Ico_eq_sum_range,
    show n + 1 + 1 - 1 = n + 1 by omega]
  rw [Finset.sum_range_succ, Finset.sum_range_succ']
  have : ∑ i ∈ range (n + 1), f (i + 1) = ∑ i ∈ range (n + 1), f (1 + i) :=
    Finset.sum_congr rfl (fun i _ => by congr 1; omega)
  rw [this]
  ring

/-- Normalized Case A log-canonical height weight on `M̄_{0,k}/ℚ`
(the symmetric `k`-point moduli point of a balanced good tuple). -/
noncomputable def heightWeightA (k : ℕ) : ℚ :=
  (∑ r ∈ Icc 2 (k - 2), (k.choose r : ℚ) * knudsenCoeff k r) / 2 ^ k

/-- Normalized Case A boundary-hitting layer weight (bounds `N(Δ,·)/W`). -/
noncomputable def countWeightA (k : ℕ) : ℚ :=
  (∑ r ∈ Icc 2 (k - 2), (k.choose r : ℚ)) / 2 ^ k

/-- Normalized Case B log-canonical height weight on `M̄_{0,k+2}/ℚ(i)`: finite layers plus the
archimedean pinching of the `k` circle points against the isotropic points `I_±`. -/
noncomputable def heightWeightB (k : ℕ) : ℚ :=
  (∑ r ∈ Icc 1 (k - 1), (k.choose r : ℚ) * knudsenCoeff (k + 2) (r + 1)) / 2 ^ k +
    knudsenCoeff (k + 2) 2 / 4

/-- Normalized Case B boundary-hitting layer weight. -/
noncomputable def countWeightB (k : ℕ) : ℚ :=
  (∑ r ∈ Icc 1 (k - 1), (k.choose r : ℚ)) / 2 ^ k

/-- **Knudsen identity, Case A:** `h_{K+Δ}/W = k/4 - 1 + 1/2^{k-1}` for `k ≥ 4`. -/
theorem heightWeightA_eq (k : ℕ) (hk : 4 ≤ k) :
    heightWeightA k = (k : ℚ) / 4 - 1 + 1 / 2 ^ (k - 1) := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 4 := ⟨k - 4, by omega⟩
  unfold heightWeightA
  have hfull := sum_choose_mul_mul_sub_rat (n + 4)
  have hchoose : ∑ r ∈ range (n + 4 + 1), ((n + 4).choose r : ℚ) = 2 ^ (n + 4) := by
    exact_mod_cast Nat.sum_range_choose (n + 4)
  have hk1 : ((n + 4 : ℕ) : ℚ) - 1 ≠ 0 := by push_cast; linarith
  have hsplit := sum_range_split_four
    (fun r => ((n + 4).choose r : ℚ) * knudsenCoeff (n + 4) r) n
  have hdecomp : ∑ r ∈ range (n + 5), ((n + 4).choose r : ℚ) * knudsenCoeff (n + 4) r =
      (∑ r ∈ range (n + 4 + 1), ((n + 4).choose r : ℚ) * ((r : ℚ) * (((n + 4 : ℕ) : ℚ) - r))) /
        (((n + 4 : ℕ) : ℚ) - 1) - ∑ r ∈ range (n + 4 + 1), ((n + 4).choose r : ℚ) := by
    rw [Finset.sum_div, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro r _
    unfold knudsenCoeff
    ring
  rw [hdecomp, hfull, hchoose] at hsplit
  have hn3 : ((n : ℚ) + 3) ≠ 0 := by positivity
  have f0 : ((n + 4).choose 0 : ℚ) * knudsenCoeff (n + 4) 0 = -1 := by
    simp [knudsenCoeff]
  have f1 : ((n + 4).choose 1 : ℚ) * knudsenCoeff (n + 4) 1 = 0 := by
    unfold knudsenCoeff
    push_cast
    rw [show (n : ℚ) + 4 - 1 = n + 3 by ring, one_mul, div_self hn3, sub_self, mul_zero]
  have f3 : ((n + 4).choose (n + 3) : ℚ) * knudsenCoeff (n + 4) (n + 3) = 0 := by
    unfold knudsenCoeff
    push_cast
    rw [show (n : ℚ) + 4 - (n + 3) = 1 by ring, show (n : ℚ) + 4 - 1 = n + 3 by ring, mul_one,
      div_self hn3, sub_self, mul_zero]
  have f4 : ((n + 4).choose (n + 4) : ℚ) * knudsenCoeff (n + 4) (n + 4) = -1 := by
    simp [knudsenCoeff]
  rw [f0, f1, f3, f4] at hsplit
  rw [show n + 4 - 2 = n + 2 by omega, show n + 4 - 1 = n + 3 by omega]
  have e : ∑ r ∈ Icc 2 (n + 2), ((n + 4).choose r : ℚ) * knudsenCoeff (n + 4) r =
      ((n + 4 : ℕ) : ℚ) * (((n + 4 : ℕ) : ℚ) - 1) * 2 ^ (n + 4) / 4 / (((n + 4 : ℕ) : ℚ) - 1) -
        2 ^ (n + 4) + 2 := by linarith
  rw [e]
  push_cast at hk1 ⊢
  rw [pow_succ 2 (n + 3)]
  field_simp

/-- **Case A counting weight:** `N(Δ,·)/W ≤ 1 - (2k+2)/2^k` for `k ≥ 4`. -/
theorem countWeightA_eq (k : ℕ) (hk : 4 ≤ k) :
    countWeightA k = 1 - (2 * (k : ℚ) + 2) / 2 ^ k := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 4 := ⟨k - 4, by omega⟩
  unfold countWeightA
  have hchoose : ∑ r ∈ range (n + 5), ((n + 4).choose r : ℚ) = 2 ^ (n + 4) := by
    exact_mod_cast Nat.sum_range_choose (n + 4)
  rw [sum_range_split_four (fun r => ((n + 4).choose r : ℚ)) n] at hchoose
  simp only [Nat.choose_zero_right, Nat.choose_one_right, Nat.choose_self, Nat.cast_one,
    show n + 4 - 2 = n + 2 by omega] at hchoose ⊢
  rw [show ((n + 4).choose (n + 3) : ℚ) = (n + 4 : ℕ) by
    rw [show n + 4 = (n + 3) + 1 by ring, Nat.choose_succ_self_right]] at hchoose
  have e : ∑ r ∈ Icc 2 (n + 2), ((n + 4).choose r : ℚ) = 2 ^ (n + 4) - (2 * (n + 4) + 2) := by
    push_cast at hchoose; linarith
  rw [e]
  push_cast
  field_simp

/-- **Knudsen identity, Case B:** `h_{K+Δ}/W = (k-1)/4` for `k ≥ 2`. -/
theorem heightWeightB_eq (k : ℕ) (hk : 2 ≤ k) :
    heightWeightB k = ((k : ℚ) - 1) / 4 := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 2 := ⟨k - 2, by omega⟩
  unfold heightWeightB
  have hfull := sum_choose_mul_mul_sub_rat (n + 2)
  have hcoef : ∀ r : ℕ, knudsenCoeff (n + 2 + 2) (r + 1) =
      (r : ℚ) * (((n + 2 : ℕ) : ℚ) - r) / (((n + 2 : ℕ) : ℚ) + 1) := by
    intro r
    unfold knudsenCoeff
    have : (((n + 2 + 2 : ℕ) : ℚ) - 1) ≠ 0 := by push_cast; linarith
    have h2 : (((n + 2 : ℕ) : ℚ) + 1) ≠ 0 := by push_cast; linarith
    field_simp
    push_cast
    ring
  have hsplit := sum_range_split_two
    (fun r => ((n + 2).choose r : ℚ) * ((r : ℚ) * (((n + 2 : ℕ) : ℚ) - r))) n
  rw [show n + 3 = n + 2 + 1 by ring, hfull] at hsplit
  simp only [Nat.cast_zero, zero_mul, mul_zero, Nat.choose_self, Nat.cast_one,
    sub_self, zero_add, add_zero, show n + 2 - 1 = n + 1 by omega] at hsplit ⊢
  simp_rw [hcoef]
  have e : ∑ r ∈ Icc 1 (n + 1), ((n + 2).choose r : ℚ) *
      ((r : ℚ) * (((n + 2 : ℕ) : ℚ) - r) / (((n + 2 : ℕ) : ℚ) + 1)) =
      (∑ r ∈ Icc 1 (n + 1), ((n + 2).choose r : ℚ) * ((r : ℚ) * (((n + 2 : ℕ) : ℚ) - r))) /
        (((n + 2 : ℕ) : ℚ) + 1) := by
    rw [Finset.sum_div]
    exact Finset.sum_congr rfl (fun r _ => by ring)
  rw [e, ← hsplit]
  push_cast
  have h4 : ((n : ℚ) + 2 + 1) ≠ 0 := by linarith
  field_simp

/-- **Case B counting weight:** `N(Δ,·)/W ≤ 1 - 2/2^k` for `k ≥ 2`. -/
theorem countWeightB_eq (k : ℕ) (hk : 2 ≤ k) :
    countWeightB k = 1 - 2 / 2 ^ k := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 2 := ⟨k - 2, by omega⟩
  unfold countWeightB
  have hchoose : ∑ r ∈ range (n + 3), ((n + 2).choose r : ℚ) = 2 ^ (n + 2) := by
    exact_mod_cast Nat.sum_range_choose (n + 2)
  rw [sum_range_split_two (fun r => ((n + 2).choose r : ℚ)) n] at hchoose
  simp only [Nat.choose_zero_right, Nat.choose_self, Nat.cast_one,
    show n + 2 - 1 = n + 1 by omega] at hchoose ⊢
  have e : ∑ r ∈ Icc 1 (n + 1), ((n + 2).choose r : ℚ) = 2 ^ (n + 2) - 2 := by linarith
  rw [e]
  field_simp

/-- Explicit Case A values at `k = 8` (`M̄_{0,8}/ℚ`, dimension 5): `129/128` versus `119/128`,
surplus `5/64`. -/
theorem caseA_margin_eight :
    heightWeightA 8 = 129 / 128 ∧ countWeightA 8 = 119 / 128 ∧
      heightWeightA 8 - countWeightA 8 = 5 / 64 := by
  rw [heightWeightA_eq 8 (by norm_num), countWeightA_eq 8 (by norm_num)]
  norm_num

/-- Explicit Case B values at `k = 5` (`M̄_{0,7}/ℚ(i)`, dimension 4): `1` versus `15/16`,
surplus `1/16`. -/
theorem caseB_margin_five :
    heightWeightB 5 = 1 ∧ countWeightB 5 = 15 / 16 ∧ heightWeightB 5 - countWeightB 5 = 1 / 16 := by
  rw [heightWeightB_eq 5 (by norm_num), countWeightB_eq 5 (by norm_num)]
  norm_num

/-- Case A constant-factor margin: for every `C₀ ≥ 0` and `k > 4C₀ + 4`,
`C₀ · countWeightA k < heightWeightA k`. -/
theorem caseA_constFactor_margin (C₀ : ℚ) (hC₀ : 0 ≤ C₀) (k : ℕ) (hk : 4 * C₀ + 4 < k) :
    C₀ * countWeightA k < heightWeightA k := by
  have hk4 : 4 ≤ k := by
    have : (4 : ℚ) < k := by linarith
    exact_mod_cast this.le
  rw [heightWeightA_eq k hk4, countWeightA_eq k hk4]
  have hpow : (0 : ℚ) < 2 ^ k := by positivity
  have hpow' : (0 : ℚ) < 2 ^ (k - 1) := by positivity
  have h1 : 1 - (2 * (k : ℚ) + 2) / 2 ^ k ≤ 1 := by
    have : 0 ≤ (2 * (k : ℚ) + 2) / 2 ^ k := by positivity
    linarith
  have h2 : (0 : ℚ) < 1 / 2 ^ (k - 1) := by positivity
  nlinarith

/-- Case B constant-factor margin: for every `C₀ ≥ 0` and `k > 4C₀ + 1`,
`C₀ · countWeightB k < heightWeightB k`. -/
theorem caseB_constFactor_margin (C₀ : ℚ) (hC₀ : 0 ≤ C₀) (k : ℕ) (hk : 4 * C₀ + 1 < k) :
    C₀ * countWeightB k < heightWeightB k := by
  have hk2 : 2 ≤ k := by
    have : (1 : ℚ) < k := by linarith
    have : 1 < k := by exact_mod_cast this
    omega
  rw [heightWeightB_eq k hk2, countWeightB_eq k hk2]
  have h1 : 1 - 2 / (2 : ℚ) ^ k ≤ 1 := by
    have : 0 ≤ 2 / (2 : ℚ) ^ k := by positivity
    linarith
  nlinarith

/-! ## 6. Abstract contradiction closure (Theorems A, B, A', B') -/

open MvPolynomial Filter

/-- **Abstract dichotomy.** Dense Markov extraction (Lemma 2.1), the Schwartz–Zippel escape
(Lemma 3.1), the extracted height and counting bounds on good tuples, and a Vojta-type
inequality off the zero locus of `p` yield: either the ground set is small, or
`((1-ε)γ_L - γ_R)·W ≤ (2-ε)·E + C₁`. -/
theorem vojta_dichotomy [DecidableEq β] (V : Finset β)
    (g : (m : ℕ) → β → (Fin m → β) → F) (hg : CoordInjective V g)
    (n : ℕ) (p : MvPolynomial (Fin n) F) (hp : p ≠ 0)
    (A B h N : (Fin n → β) → ℝ) (a b₀ ε γL γR W E C₁ : ℝ)
    (ha : 0 < a) (hb : 0 < b₀) (hε : ε ≤ 1)
    (hA : ∀ x ∈ injTup V n, 0 ≤ A x) (hB : ∀ x ∈ injTup V n, 0 ≤ B x)
    (hsumA : ∑ x ∈ injTup V n, A x ≤ a * #(injTup V n))
    (hsumB : ∑ x ∈ injTup V n, B x ≤ b₀ * #(injTup V n))
    (hlow : ∀ x ∈ injTup V n, A x / a + B x / b₀ ≤ 4 → γL * W - E ≤ h x)
    (hup : ∀ x ∈ injTup V n, A x / a + B x / b₀ ≤ 4 → N x ≤ γR * W + E)
    (hvojta : ∀ x ∈ injTup V n, eval (coords g n x) p ≠ 0 → (1 - ε) * h x ≤ N x + C₁) :
    #V < n + 2 * p.totalDegree ∨ ((1 - ε) * γL - γR) * W ≤ (2 - ε) * E + C₁ := by
  classical
  by_cases hM : n + 2 * p.totalDegree ≤ #V
  · right
    set G := {x ∈ injTup V n | A x / a + B x / b₀ ≤ 4} with hG
    have hdense : #(injTup V n) ≤ 2 * #G :=
      markov_dense_extraction (injTup V n) A B a b₀ ha hb hA hB hsumA hsumB
    obtain ⟨x, hxG, hx⟩ := uniform_escape V g hg n p hp G (Finset.filter_subset _ _) hdense hM
    obtain ⟨hxT, hxgood⟩ := Finset.mem_filter.mp hxG
    have h1 := hlow x hxT hxgood
    have h2 := hup x hxT hxgood
    have h3 := hvojta x hxT hx
    have h4 : (1 - ε) * (γL * W - E) ≤ (1 - ε) * h x :=
      mul_le_mul_of_nonneg_left h1 (by linarith)
    nlinarith
  · left
    omega

/-- **Abstract dichotomy, constant-factor form.** With a constant-factor Vojta-type inequality
`h ≤ C₀·N + B₀` (`C₀ ≥ 0`): either the ground set is small, or
`(γ_L - C₀γ_R)·W ≤ (1 + C₀)·E + B₀`. -/
theorem vojta_dichotomy_constFactor [DecidableEq β] (V : Finset β)
    (g : (m : ℕ) → β → (Fin m → β) → F) (hg : CoordInjective V g)
    (n : ℕ) (p : MvPolynomial (Fin n) F) (hp : p ≠ 0)
    (A B h N : (Fin n → β) → ℝ) (a b₀ C₀ B₀ γL γR W E : ℝ)
    (ha : 0 < a) (hb : 0 < b₀) (hC₀ : 0 ≤ C₀)
    (hA : ∀ x ∈ injTup V n, 0 ≤ A x) (hB : ∀ x ∈ injTup V n, 0 ≤ B x)
    (hsumA : ∑ x ∈ injTup V n, A x ≤ a * #(injTup V n))
    (hsumB : ∑ x ∈ injTup V n, B x ≤ b₀ * #(injTup V n))
    (hlow : ∀ x ∈ injTup V n, A x / a + B x / b₀ ≤ 4 → γL * W - E ≤ h x)
    (hup : ∀ x ∈ injTup V n, A x / a + B x / b₀ ≤ 4 → N x ≤ γR * W + E)
    (hvojta : ∀ x ∈ injTup V n, eval (coords g n x) p ≠ 0 → h x ≤ C₀ * N x + B₀) :
    #V < n + 2 * p.totalDegree ∨ (γL - C₀ * γR) * W ≤ (1 + C₀) * E + B₀ := by
  classical
  by_cases hM : n + 2 * p.totalDegree ≤ #V
  · right
    set G := {x ∈ injTup V n | A x / a + B x / b₀ ≤ 4} with hG
    have hdense : #(injTup V n) ≤ 2 * #G :=
      markov_dense_extraction (injTup V n) A B a b₀ ha hb hA hB hsumA hsumB
    obtain ⟨x, hxG, hx⟩ := uniform_escape V g hg n p hp G (Finset.filter_subset _ _) hdense hM
    obtain ⟨hxT, hxgood⟩ := Finset.mem_filter.mp hxG
    have h1 := hlow x hxT hxgood
    have h2 := hup x hxT hxgood
    have h3 := hvojta x hxT hx
    have h4 : C₀ * N x ≤ C₀ * (γR * W + E) := mul_le_mul_of_nonneg_left h2 hC₀
    nlinarith
  · left
    omega

/-- Generic sequence contradiction from a positive margin `μ = (1-ε)γ_L - γ_R > 0`. -/
theorem vojta_sequence_contradiction [DecidableEq β]
    (g : (m : ℕ) → β → (Fin m → β) → F) (n : ℕ) (p : MvPolynomial (Fin n) F) (hp : p ≠ 0)
    (V : ℕ → Finset β) (hg : ∀ j, CoordInjective (V j) g)
    (A B h N : ℕ → (Fin n → β) → ℝ) (a b₀ W E : ℕ → ℝ) (ε γL γR C₁ : ℝ)
    (hε : ε ≤ 1) (hmargin : γR < (1 - ε) * γL)
    (hV : Tendsto (fun j => #(V j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V j) n, 0 ≤ A j x) (hB : ∀ j, ∀ x ∈ injTup (V j) n, 0 ≤ B j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V j) n, A j x ≤ a j * #(injTup (V j) n))
    (hsumB : ∀ j, ∑ x ∈ injTup (V j) n, B j x ≤ b₀ j * #(injTup (V j) n))
    (hlow : ∀ j, ∀ x ∈ injTup (V j) n, A j x / a j + B j x / b₀ j ≤ 4 →
      γL * W j - E j ≤ h j x)
    (hup : ∀ j, ∀ x ∈ injTup (V j) n, A j x / a j + B j x / b₀ j ≤ 4 →
      N j x ≤ γR * W j + E j)
    (hvojta : ∀ j, ∀ x ∈ injTup (V j) n, eval (coords g n x) p ≠ 0 →
      (1 - ε) * h j x ≤ N j x + C₁) :
    False := by
  set μ := (1 - ε) * γL - γR with hμ
  have hμpos : 0 < μ := by linarith
  have h2ε : 0 < 2 - ε := by linarith
  set δ := μ / (2 * (2 - ε)) with hδ
  have hδpos : 0 < δ := div_pos hμpos (by linarith)
  have hδ' : (2 - ε) * δ = μ / 2 := by
    rw [hδ]; field_simp
  have ev1 : ∀ᶠ j in atTop, n + 2 * p.totalDegree ≤ #(V j) :=
    hV.eventually (eventually_ge_atTop _)
  have ev2 := hE δ hδpos
  have ev3 : ∀ᶠ j in atTop, 2 * |C₁| / μ + 1 ≤ W j := hW.eventually (eventually_ge_atTop _)
  obtain ⟨j, hj1, hj2, hj3⟩ := (ev1.and (ev2.and ev3)).exists
  rcases vojta_dichotomy (V j) g (hg j) n p hp (A j) (B j) (h j) (N j) (a j) (b₀ j) ε γL γR
      (W j) (E j) C₁ (ha j) (hb j) hε (hA j) (hB j) (hsumA j) (hsumB j) (hlow j) (hup j)
      (hvojta j) with hsmall | hbound
  · omega
  · have hWpos : 0 < W j := by
      have : 0 ≤ 2 * |C₁| / μ := by positivity
      linarith
    have hEW : (2 - ε) * E j ≤ (2 - ε) * (δ * W j) := mul_le_mul_of_nonneg_left hj2 h2ε.le
    have hkey : μ * W j ≤ μ / 2 * W j + C₁ := by
      calc μ * W j ≤ (2 - ε) * E j + C₁ := hbound
        _ ≤ (2 - ε) * (δ * W j) + C₁ := by linarith
        _ = μ / 2 * W j + C₁ := by rw [← mul_assoc, hδ']
    have hC : μ / 2 * W j ≤ |C₁| := by linarith [le_abs_self C₁]
    have hW2 : 2 * |C₁| / μ + 1 ≤ W j := hj3
    have : μ * (2 * |C₁| / μ + 1) ≤ μ * W j := mul_le_mul_of_nonneg_left hW2 hμpos.le
    rw [mul_add, mul_div_cancel₀ _ hμpos.ne', mul_one] at this
    linarith

/-- Generic sequence contradiction in constant-factor form (margin `γ_L > C₀γ_R`). -/
theorem vojta_sequence_contradiction_constFactor [DecidableEq β]
    (g : (m : ℕ) → β → (Fin m → β) → F) (n : ℕ) (p : MvPolynomial (Fin n) F) (hp : p ≠ 0)
    (V : ℕ → Finset β) (hg : ∀ j, CoordInjective (V j) g)
    (A B h N : ℕ → (Fin n → β) → ℝ) (a b₀ W E : ℕ → ℝ) (C₀ B₀ γL γR : ℝ)
    (hC₀ : 0 ≤ C₀) (hmargin : C₀ * γR < γL)
    (hV : Tendsto (fun j => #(V j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V j) n, 0 ≤ A j x) (hB : ∀ j, ∀ x ∈ injTup (V j) n, 0 ≤ B j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V j) n, A j x ≤ a j * #(injTup (V j) n))
    (hsumB : ∀ j, ∑ x ∈ injTup (V j) n, B j x ≤ b₀ j * #(injTup (V j) n))
    (hlow : ∀ j, ∀ x ∈ injTup (V j) n, A j x / a j + B j x / b₀ j ≤ 4 →
      γL * W j - E j ≤ h j x)
    (hup : ∀ j, ∀ x ∈ injTup (V j) n, A j x / a j + B j x / b₀ j ≤ 4 →
      N j x ≤ γR * W j + E j)
    (hvojta : ∀ j, ∀ x ∈ injTup (V j) n, eval (coords g n x) p ≠ 0 →
      h j x ≤ C₀ * N j x + B₀) :
    False := by
  set μ := γL - C₀ * γR with hμ
  have hμpos : 0 < μ := by linarith
  set δ := μ / (2 * (1 + C₀)) with hδ
  have hδpos : 0 < δ := div_pos hμpos (by linarith)
  have hδ' : (1 + C₀) * δ = μ / 2 := by
    rw [hδ]; field_simp
  have ev1 : ∀ᶠ j in atTop, n + 2 * p.totalDegree ≤ #(V j) :=
    hV.eventually (eventually_ge_atTop _)
  have ev2 := hE δ hδpos
  have ev3 : ∀ᶠ j in atTop, 2 * |B₀| / μ + 1 ≤ W j := hW.eventually (eventually_ge_atTop _)
  obtain ⟨j, hj1, hj2, hj3⟩ := (ev1.and (ev2.and ev3)).exists
  rcases vojta_dichotomy_constFactor (V j) g (hg j) n p hp (A j) (B j) (h j) (N j) (a j) (b₀ j)
      C₀ B₀ γL γR (W j) (E j) (ha j) (hb j) hC₀ (hA j) (hB j) (hsumA j) (hsumB j) (hlow j)
      (hup j) (hvojta j) with hsmall | hbound
  · omega
  · have hEW : (1 + C₀) * E j ≤ (1 + C₀) * (δ * W j) :=
      mul_le_mul_of_nonneg_left hj2 (by linarith)
    have hkey : μ * W j ≤ μ / 2 * W j + B₀ := by
      calc μ * W j ≤ (1 + C₀) * E j + B₀ := hbound
        _ ≤ (1 + C₀) * (δ * W j) + B₀ := by linarith
        _ = μ / 2 * W j + B₀ := by rw [← mul_assoc, hδ']
    have hC : μ / 2 * W j ≤ |B₀| := by linarith [le_abs_self B₀]
    have : μ * (2 * |B₀| / μ + 1) ≤ μ * W j := mul_le_mul_of_nonneg_left hj3 hμpos.le
    rw [mul_add, mul_div_cancel₀ _ hμpos.ne', mul_one] at this
    linarith

/-- **Theorem A (formal skeleton).** Vojta's inequality with `ε = 1/32` on `M̄_{0,8}/ℚ` off the
zero locus of a fixed nonzero polynomial `p` in the eight cross-ratio coordinates (three dummy
coordinates plus the five cross-ratios against the three oldest points), together with the
extracted Case A bounds `h ≥ heightWeightA 8 · W - E` and `N ≤ countWeightA 8 · W + E` on good
tuples with `E = o(W)`, is incompatible with clusters `V j` of unbounded size.
The same statement covers the untruncated counting function `N(Δ,·)` (Theorem A'). -/
theorem theoremA (p : MvPolynomial (Fin 8) F) (hp : p ≠ 0) (C₁ : ℝ)
    (V : ℕ → Finset F)
    (A B h N : ℕ → (Fin 8 → F) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V j) 8, 0 ≤ A j x) (hB : ∀ j, ∀ x ∈ injTup (V j) 8, 0 ≤ B j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V j) 8, A j x ≤ a j * #(injTup (V j) 8))
    (hsumB : ∀ j, ∑ x ∈ injTup (V j) 8, B j x ≤ b₀ j * #(injTup (V j) 8))
    (hlow : ∀ j, ∀ x ∈ injTup (V j) 8, A j x / a j + B j x / b₀ j ≤ 4 →
      (heightWeightA 8 : ℝ) * W j - E j ≤ h j x)
    (hup : ∀ j, ∀ x ∈ injTup (V j) 8, A j x / a j + B j x / b₀ j ≤ 4 →
      N j x ≤ (countWeightA 8 : ℝ) * W j + E j)
    (hvojta : ∀ j, ∀ x ∈ injTup (V j) 8, eval (coords crossRatioCoord 8 x) p ≠ 0 →
      (1 - 1 / 32) * h j x ≤ N j x + C₁) :
    False := by
  obtain ⟨hA8, hN8, _⟩ := caseA_margin_eight
  rw [hA8] at hlow
  rw [hN8] at hup
  exact vojta_sequence_contradiction crossRatioCoord 8 p hp V
    (fun j => crossRatioCoord_injective (V j)) A B h N a b₀ W E (1 / 32)
    ((129 / 128 : ℚ) : ℝ) ((119 / 128 : ℚ) : ℝ) C₁ (by norm_num) (by norm_num) hV hW hE ha hb
    hA hB hsumA hsumB hlow hup hvojta

/-- **Theorem B (formal skeleton).** Vojta's inequality with `ε = 1/32` on `M̄_{0,7}/ℚ(i)` off the
zero locus of a fixed nonzero polynomial `p` in the ratio coordinates `x_j / x_1` (one dummy
coordinate), together with the extracted Case B bounds `h ≥ heightWeightB 5 · W - E`,
`N ≤ countWeightB 5 · W + E` on good 5-tuples with `E = o(W)`, is incompatible with clusters
`V j ⊆ F \ {0}` of unbounded size. Covers the untruncated counting function (Theorem B'). -/
theorem theoremB (p : MvPolynomial (Fin 5) F) (hp : p ≠ 0) (C₁ : ℝ)
    (V : ℕ → Finset F) (hV0 : ∀ j, (0 : F) ∉ V j)
    (A B h N : ℕ → (Fin 5 → F) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V j) 5, 0 ≤ A j x) (hB : ∀ j, ∀ x ∈ injTup (V j) 5, 0 ≤ B j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V j) 5, A j x ≤ a j * #(injTup (V j) 5))
    (hsumB : ∀ j, ∑ x ∈ injTup (V j) 5, B j x ≤ b₀ j * #(injTup (V j) 5))
    (hlow : ∀ j, ∀ x ∈ injTup (V j) 5, A j x / a j + B j x / b₀ j ≤ 4 →
      (heightWeightB 5 : ℝ) * W j - E j ≤ h j x)
    (hup : ∀ j, ∀ x ∈ injTup (V j) 5, A j x / a j + B j x / b₀ j ≤ 4 →
      N j x ≤ (countWeightB 5 : ℝ) * W j + E j)
    (hvojta : ∀ j, ∀ x ∈ injTup (V j) 5, eval (coords ratioCoord 5 x) p ≠ 0 →
      (1 - 1 / 32) * h j x ≤ N j x + C₁) :
    False := by
  obtain ⟨hB5, hN5, _⟩ := caseB_margin_five
  rw [hB5] at hlow
  rw [hN5] at hup
  exact vojta_sequence_contradiction ratioCoord 5 p hp V
    (fun j => ratioCoord_injective (V j) (hV0 j)) A B h N a b₀ W E (1 / 32)
    ((1 : ℚ) : ℝ) ((15 / 16 : ℚ) : ℝ) C₁ (by norm_num) (by norm_num) hV hW hE ha hb
    hA hB hsumA hsumB hlow hup hvojta

/-- **Constant-factor untruncated Vojta, Case A.** For any `C₀ ≥ 0` and any `k > 4C₀ + 4`, a
constant-factor inequality `h ≤ C₀·N + B₀` on `M̄_{0,k}/ℚ` off a fixed polynomial zero locus is
incompatible with the extracted Case A bounds for clusters of unbounded size. -/
theorem theorem_constFactor_caseA (C₀ : ℚ) (hC₀ : 0 ≤ C₀) (k : ℕ)
    (hk : 4 * C₀ + 4 < k) (p : MvPolynomial (Fin k) F) (hp : p ≠ 0) (B₀ : ℝ)
    (V : ℕ → Finset F)
    (A B h N : ℕ → (Fin k → F) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V j) k, 0 ≤ A j x) (hB : ∀ j, ∀ x ∈ injTup (V j) k, 0 ≤ B j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V j) k, A j x ≤ a j * #(injTup (V j) k))
    (hsumB : ∀ j, ∑ x ∈ injTup (V j) k, B j x ≤ b₀ j * #(injTup (V j) k))
    (hlow : ∀ j, ∀ x ∈ injTup (V j) k, A j x / a j + B j x / b₀ j ≤ 4 →
      (heightWeightA k : ℝ) * W j - E j ≤ h j x)
    (hup : ∀ j, ∀ x ∈ injTup (V j) k, A j x / a j + B j x / b₀ j ≤ 4 →
      N j x ≤ (countWeightA k : ℝ) * W j + E j)
    (hvojta : ∀ j, ∀ x ∈ injTup (V j) k, eval (coords crossRatioCoord k x) p ≠ 0 →
      h j x ≤ (C₀ : ℝ) * N j x + B₀) :
    False := by
  have hm := caseA_constFactor_margin C₀ hC₀ k hk
  have hm' : (C₀ : ℝ) * (countWeightA k : ℝ) < (heightWeightA k : ℝ) := by exact_mod_cast hm
  exact vojta_sequence_contradiction_constFactor crossRatioCoord k p hp V
    (fun j => crossRatioCoord_injective (V j)) A B h N a b₀ W E (C₀ : ℝ) B₀
    (heightWeightA k : ℝ) (countWeightA k : ℝ) (by exact_mod_cast hC₀) hm' hV hW hE ha hb
    hA hB hsumA hsumB hlow hup hvojta

/-- **Constant-factor untruncated Vojta, Case B.** For any `C₀ ≥ 0` and any `k > 4C₀ + 1`, a
constant-factor inequality `h ≤ C₀·N + B₀` on `M̄_{0,k+2}/ℚ(i)` off a fixed polynomial zero
locus is incompatible with the extracted Case B bounds for clusters of unbounded size. -/
theorem theorem_constFactor_caseB (C₀ : ℚ) (hC₀ : 0 ≤ C₀) (k : ℕ)
    (hk : 4 * C₀ + 1 < k) (p : MvPolynomial (Fin k) F) (hp : p ≠ 0) (B₀ : ℝ)
    (V : ℕ → Finset F) (hV0 : ∀ j, (0 : F) ∉ V j)
    (A B h N : ℕ → (Fin k → F) → ℝ) (a b₀ W E : ℕ → ℝ)
    (hV : Tendsto (fun j => #(V j)) atTop atTop) (hW : Tendsto W atTop atTop)
    (hE : ∀ δ > 0, ∀ᶠ j in atTop, E j ≤ δ * W j)
    (ha : ∀ j, 0 < a j) (hb : ∀ j, 0 < b₀ j)
    (hA : ∀ j, ∀ x ∈ injTup (V j) k, 0 ≤ A j x) (hB : ∀ j, ∀ x ∈ injTup (V j) k, 0 ≤ B j x)
    (hsumA : ∀ j, ∑ x ∈ injTup (V j) k, A j x ≤ a j * #(injTup (V j) k))
    (hsumB : ∀ j, ∑ x ∈ injTup (V j) k, B j x ≤ b₀ j * #(injTup (V j) k))
    (hlow : ∀ j, ∀ x ∈ injTup (V j) k, A j x / a j + B j x / b₀ j ≤ 4 →
      (heightWeightB k : ℝ) * W j - E j ≤ h j x)
    (hup : ∀ j, ∀ x ∈ injTup (V j) k, A j x / a j + B j x / b₀ j ≤ 4 →
      N j x ≤ (countWeightB k : ℝ) * W j + E j)
    (hvojta : ∀ j, ∀ x ∈ injTup (V j) k, eval (coords ratioCoord k x) p ≠ 0 →
      h j x ≤ (C₀ : ℝ) * N j x + B₀) :
    False := by
  have hm := caseB_constFactor_margin C₀ hC₀ k hk
  have hm' : (C₀ : ℝ) * (countWeightB k : ℝ) < (heightWeightB k : ℝ) := by exact_mod_cast hm
  exact vojta_sequence_contradiction_constFactor ratioCoord k p hp V
    (fun j => ratioCoord_injective (V j) (hV0 j)) A B h N a b₀ W E (C₀ : ℝ) B₀
    (heightWeightB k : ℝ) (countWeightB k : ℝ) (by exact_mod_cast hC₀) hm' hV hW hE ha hb
    hA hB hsumA hsumB hlow hup hvojta

end GaussianChain.VojtaContradictionFramework

-- Axiom audit for the closure theorems (expected: `propext`, `Classical.choice`, `Quot.sound`).
#print axioms GaussianChain.VojtaContradictionFramework.uniform_escape
#print axioms GaussianChain.VojtaContradictionFramework.theoremA
#print axioms GaussianChain.VojtaContradictionFramework.theoremB
#print axioms GaussianChain.VojtaContradictionFramework.theorem_constFactor_caseA
#print axioms GaussianChain.VojtaContradictionFramework.theorem_constFactor_caseB
