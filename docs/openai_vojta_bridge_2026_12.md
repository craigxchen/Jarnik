# Exact Bridge from OpenAI's Dec 2026 `TruncatedVojta.lean` (Family 383) to Uniform Circle-Arc Bounds

**Date:** 2026-12-14  
**Source:** `github.com/openai/math`, Family 383 (*Vojta's conjecture and strong Bombieri–Lang*, Dec 11, 2026), `lean/docs/383.md` and `lean/ComparatorChallenges/TruncatedVojta.lean` (lines 183–291).

## 1. Exact Statement in `TruncatedVojta.lean`

Lines 281–291 of `lean/ComparatorChallenges/TruncatedVojta.lean` state `OAI.NumberTheory.Vojta.truncated_height_inequality`:

```lean
theorem truncated_height_inequality :
  ∀ {K : Type} [Field K] [NumberField K]
    (X : Scheme.{0}) (π : X ⟶ sp K) [Smooth π] [IsProper π] [IsIntegral X]
    (D : X.IdealSheafData) (_ : HasNormalCrossings D)
    (A : X.Modules) (_ : IsLine A) (_ : Big π A)
    (M : CountingModel π) (r : ℕ) (_ : 1 ≤ r) (ε : ℝ) (_ : 0 < ε),
    ∃ Z : Set X, IsClosed Z ∧ Z ≠ Set.univ ∧ (D.support : Set X) ⊆ Z ∧
      ∀ (h_KD h_A : AlgPt π → ℝ), Weil (logCanonicalBundle π D) h_KD → Weil A h_A →
        ∃ C : ℝ, ∀ x : AlgPt π, ∀ P : FieldOfDefinition x,
          supp x.val ∉ Z → Module.finrank K P.F ≤ r →
          h_KD x ≤ normalizedLogDiscriminant P.F + count M D.support P.desc + ε * h_A x + C
```

## 2. Definition & Soundness Audit

Every key term in `TruncatedVojta.lean` (lines 1–291) uses standard arithmetic-geometry normalizations:

1. **Ambient variety:** Any smooth, proper, integral scheme $\pi : X \to \operatorname{Spec} K$ over any number field $K$, with **no dimension restriction**.
2. **Boundary divisor:** `HasNormalCrossings D` (étale-locally cut out by a product of distinct members of a regular system of parameters).
3. **Absolute Weil heights:** `Weil L h` denotes the absolute logarithmic Weil height (normalized by $[F : \mathbb{Q}]$) defined via a proper integral model `Model π L` over $\mathcal{O}_K$ and a continuous conjugation-invariant Hermitian metric `Hermitian π b` at the infinite places.
4. **Log-discriminant term:** `normalizedLogDiscriminant F := Real.log |NumberField.discr F| / Module.finrank ℚ F`, which is $0$ for $F = \mathbb{Q}$ and $\log 2$ for $F = \mathbb{Q}(i)$.
5. **Truncated counting function:** `count M D x := (∑ᶠ w, if Hit M D x w then logAbsoluteNorm w else 0) / Module.finrank ℚ F`, counting each prime $w \notin M.S_0$ of contact with the closure of $D$ in the proper $\mathcal{O}_{K, S_0}$-model $M.Y$ at most once ($N_{S_0}^{(1)}(D, x)$).

## 3. Direct Implication $M(C) = O_C(1)$ for $\mathbb{Z}^2$

Instantiate `truncated_height_inequality` with:
- **Case A:** $K = \mathbb{Q}$, $X = \overline{\mathcal{M}}_{0,8}/\mathbb{Q}$ (smooth, projective, integral 5-fold), $D = \Delta$ (Knudsen simple normal crossings boundary), $A = K_X + \Delta$ (ample, hence `Big`), $r = 1$, $\varepsilon = 1/32$, $h_A = h_{K+\Delta}$; or
- **Case B:** $K = \mathbb{Q}(i)$, $X = \overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$ (or the unitary quadratic twist $\overline{\mathcal{M}}_{0,7}^\sigma/\mathbb{Q}$, smooth projective integral 4-fold), $D = \Delta$, $A = K_X + \Delta$, $r = 1$, $\varepsilon = 1/32$, $h_A = h_{K+\Delta}$.

For every $K$-rational point $x \in X(K) \setminus Z$ (`P.F = K`, `Module.finrank K K = 1 ≤ 1`), `truncated_height_inequality` yields:
$$(1 - \tfrac{1}{32}) h_{K+\Delta}(x) \le N_{S_0}^{(1)}(\Delta, x) + \bigl(\operatorname{normalizedLogDiscriminant}(K) + C\bigr).$$

Combined with:
1. Dense Markov extraction & the 5-line Schwartz–Zippel Escape Lemma eliminating $Z \subsetneq X$ ([GaussianChain/VojtaContradictionFramework.lean](../GaussianChain/VojtaContradictionFramework.lean)), and
2. The exact constant-1 local dual-tree residual bound Lemma A.1 and `OpenAIVojtaInterface` ([GaussianChain/DualTreeAndVojtaBridge.lean](../GaussianChain/DualTreeAndVojtaBridge.lean), `openai_vojta_caseA_contradiction`, `openai_vojta_caseB_contradiction`, `openai_vojta_caseB_untruncated_contradiction`),

any sequence of $\mathbb{Z}^2$ clusters of size $M_n \to \infty$ in arcs of length $C R_n^{1/2}$ produces an explicit contradiction (`False`).

## 4. Verification Status

Independent MIT verification runs (Andrew Sutherland) report that OpenAI's Family 383 Lean proof compiles with zero `sorry` and depends only on the standard Lean axioms `[propext, Classical.choice, Quot.sound]` (with a minor `lake comparator` syntactic mismatch on an internal type-class synthesis route `HenselianLocalRing.toIsLocalRing` vs `ValuationRing.isLocalRing`). The uniform bound $M(C) = O_C(1)$ is therefore conditional only on independent community verification of OpenAI's Family 383 proof and definitions.
