# Jarnik

Lean 4.30 formalization, mathematical proofs, and exact Rust numerical tools for the Cilleruelo–Granville endpoint problem: bounding the number of integer lattice points $M(C, R)$ on an arc of length $C R^{1/2}$ on the circle $x^2 + y^2 = R^2$.

## Main Results

### 1. Unconditional Bounds

| Setting | Condition | Bound | Source |
| :--- | :--- | :--- | :--- |
| $\mathbb{Z}^2$ circle (Lean-verified) | General $R^2$ | $(8 + \varepsilon)\frac{\log R}{\log\log R}$ | `GaussianChain/MainSublogBound.lean` |
| $\mathbb{Z}^2$ circle | General $R^2$ | $(1 + \varepsilon)\frac{\log R}{\log\log R}$ | [inert_prime_cofactor_bound.md](docs/inert_prime_cofactor_bound.md) |
| $\mathbb{Z}^2$ circle | Squarefree $R^2$ ($\max_p e_p \le E$) | $(\frac{2}{3} + \varepsilon)\frac{\log R}{\log\log R}$ ($\frac{E+1}{E+2}$) | [fresh_audit_and_new_routes.md](docs/fresh_audit_and_new_routes.md) |
| $\mathbb{Z}^2$ circle (Lean-verified) | Arbitrary prime powers $N_{\mathrm{prim}}$ | $M \le (\lfloor C\rfloor + 1)(\omega(N_{\mathrm{prim}}) + 1)$ | `GaussianChain/PrimeDistinctRankin.lean` |
| $\mathbb{Z}^2$ circle | Largest split prime $P^+(N_{\mathrm{prim}})$ | $M \le (4 + \varepsilon)\frac{\log R}{\log P^+(N_{\mathrm{prim}})}$ | [zi_growing_dim_and_squarefree_frontier.md](docs/zi_growing_dim_and_squarefree_frontier.md) |
| All 2D arithmetic lattices & great circles in $\mathbb{Z}^d$ | Uniform in $D < 0, f, h(D), d, \Pi$ | $(\frac{\pi}{2} + \varepsilon)\frac{\log R}{\log\log R}$ (squarefree $\frac{\pi}{\pi+1}$) | [weil_sharpening_and_extremal_hunt.md](docs/weil_sharpening_and_extremal_hunt.md) |
| Short-interval divisors on $x^2 - y^2 = N$ | Squarefree $N$ ($\max_p e_p \le E$) / general $N$ | $(\frac{1}{2} + \varepsilon)\frac{\log N}{\log\log N}$ ($\frac{E+1}{4}$) / $(\lfloor C\rfloor+1)(\omega(N)+1)$ | [hyperbola_divisors_and_multiprime_barriers.md](docs/hyperbola_divisors_and_multiprime_barriers.md), `GaussianChain/PrimeDistinctRankin.lean` |

### 2. Conditional Uniform Bound: $M(C, R) = O_C(1)$

**Conditional on OpenAI's Dec 11, 2026 Lean proof of Vojta's conjecture** (`github.com/openai/math`, Family 383, `OAI.NumberTheory.Vojta.truncated_height_inequality` via Arithmetic Tensor Geometry), we obtain the full uniform bound $M(C) = O_C(1)$ for $\mathbb{Z}^2$:

- **Exact condition:** `truncated_height_inequality` in `lean/ComparatorChallenges/TruncatedVojta.lean` (lines 281–291) applied to the single fixed 4-fold $\overline{\mathcal{M}}_{0,7}/\mathbb{Q}(i)$ (or unitary twist $\overline{\mathcal{M}}_{0,7}^\sigma/\mathbb{Q}$, or 5-fold $\overline{\mathcal{M}}_{0,8}/\mathbb{Q}$) with normal-crossings boundary $D = \Delta$, big line bundle $A = K_X + \Delta$, $r = 1$, and $\varepsilon = 1/32$ implies $M(C) = O_C(1)$ for $\mathbb{Z}^2$, with the proper exceptional set $Z \subsetneq X$ eliminated unconditionally by a 5-line Schwartz–Zippel escape lemma ([openai_vojta_bridge_2026_12.md](docs/openai_vojta_bridge_2026_12.md), [vojta_contradiction_framework_zi.md](docs/vojta_contradiction_framework_zi.md)).
- **Verification status:** Independent MIT runs (Andrew Sutherland) report that OpenAI's Family 383 proof compiles with zero `sorry` and standard axioms `[propext, Classical.choice, Quot.sound]` only (with a minor `lake comparator` type-class synthesis mismatch); the uniform bound remains conditional on full independent community verification of OpenAI's proof and definitions.

## Key Lean 4.30 Files

All modules imported by [GaussianChain.lean](GaussianChain.lean) compile with **0 errors and 0 `sorry`** (`lake build`, 8,526 jobs):

- [GaussianChain/MainSublogBound.lean](GaussianChain/MainSublogBound.lean) — Unconditional $(8 + \varepsilon)\frac{\log R}{\log\log R}$ arc bound.
- [GaussianChain/VojtaContradictionFramework.lean](GaussianChain/VojtaContradictionFramework.lean) — Dense Markov extraction, tower Schwartz–Zippel escape lemma, Knudsen log-canonical margins, and non-vacuous Vojta contradiction closures (`theoremA`, `theoremB`, `theorem_constFactor_caseA/B`).
- [GaussianChain/DualTreeAndVojtaBridge.lean](GaussianChain/DualTreeAndVojtaBridge.lean) — Exact constant-1 local dual-tree residual bound (Lemma A.1) and the standalone type-level `OpenAIVojtaInterface` bridging OpenAI's `OAI.NumberTheory.Vojta.truncated_height_inequality` to `theoremA` / `theoremB`.
- [GaussianChain/PrimeDistinctRankin.lean](GaussianChain/PrimeDistinctRankin.lean) — Continuous-cube Rankin bound proving $M \le s(\omega(N_{\mathrm{prim}}) + 1)$ on $\mathbb{Z}[i]$ circles and $D \le s(\omega(N) + 1)$ on short-interval hyperbola divisors, with sharpness witnesses.
- [GaussianChain/ObtuseSimplexAndSmoothness.lean](GaussianChain/ObtuseSimplexAndSmoothness.lean) — Rankin's obtuse-simplex theorem, $M \le s(\Omega(N_{\mathrm{prim}}) + 1)$, split-prime bucket divisibility, and largest-prime smoothness inequalities.
- [GaussianChain/LatticeRankAndHyperbola.lean](GaussianChain/LatticeRankAndHyperbola.lean) — Non-arithmetic 2D lattice $\mathbb{Q}$-rank 2/3 classification, hyperbola split-bucket bound, and direct-over-$\mathbb{Z}$ univariate congruence-lattice obstruction.

## Build & Documentation

```bash
# Build all Lean 4.30 modules
lake build

# Run Rust numerical tools (see src/numerics/ for subcommands)
cargo run -- search --n-max 1000000 --arc-scale 1.0
```

For the full research index, obstructions, and referee verification log, see [docs/swarm_research_summary_2026_11.md](docs/swarm_research_summary_2026_11.md) and [docs/referee_audit_log.md](docs/referee_audit_log.md) (Audits #1–#21).
