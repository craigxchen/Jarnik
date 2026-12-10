# Jarnik

Exact integer tools, mathematical research notes, and Lean 4.30 formalization for lattice points on short arcs of circles.

## Proven core & build

The umbrella module `GaussianChain.lean` builds cleanly under Lean 4.30 (`lake build`, 8,526 jobs, 0 errors, 0 `sorry`) and imports:
- the proved sublogarithmic core (`8 + epsilon` asymptotic theorem) and certificate-search machinery;
- the five Nov–Dec 2026 Lean 4.30 formalization modules (0 errors/warnings, 0 `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only); and
- the `PrimeReveal*.lean` projection/curvature modules (`PrimeReveal`, `PrimeRevealCube`, `PrimeRevealFaces`, `PrimeRevealAdditiveCurvature`, `PrimeRevealProjection`, `PrimeRevealBlockFibers`, `PrimeRevealCollisions`).

None of the imported lemmas asserts the unconditional uniform endpoint theorem.

## Uniform endpoint problem

The target is a uniform bound `M(C) = O_C(1)` for integer lattice points `Z^2` on arcs of length `C * R^(1/2)` on `x^2 + y^2 = R^2`. This remains **open** unconditionally.

### Current Research & Lean 4.30 Highlights (Nov–Dec 2026)

Start with the [Nov–Dec 2026 research summary](docs/swarm_research_summary_2026_11.md) and [referee audit log](docs/referee_audit_log.md) (Audits #1–#21) for the full index of proved unconditional theorems, conditional uniformity bridges, obstructions, and Lean 4.30 formalizations:

- **Unconditional bounds on `Z^2`, alternative lattices, and short-interval divisors:**
  - **Squarefree `R^2` record improved (`1 -> 2/3`):** `M(C, R) <= (2/3 + epsilon) log R / log log R` for squarefree `R^2` (`(E+1)/(E+2) + epsilon` for `max e_p <= E`) in [fresh_audit_and_new_routes.md](docs/fresh_audit_and_new_routes.md).
  - **Prime-distinct Rankin bound & smoothness squeeze:** `M(N; C) <= (floor(C) + 1) * (omega(N_prim) + 1)` (independent of all prime powers `e_p`) and the identical hyperbola divisor bound `D_N(X, C X N^(-1/4)) <= (floor(C) + 1) * (omega(N) + 1)` ([novel_attack_unitary_vojta_torelli.md](docs/novel_attack_unitary_vojta_torelli.md), [novel_attack_l1_span_and_smooth_rigidity.md](docs/novel_attack_l1_span_and_smooth_rigidity.md)), combining with largest-prime smoothness forcing `M <= (4 + epsilon) log R / log P^+(N_prim)` ([zi_growing_dim_and_squarefree_frontier.md](docs/zi_growing_dim_and_squarefree_frontier.md)) into a two-sided smoothness squeeze `P^+(N_prim) in [Omega_C(log R), (log R)^O(1)]`.
  - **Uniform-in-discriminant bound across all 2D arithmetic lattices & great circles in `Z^d`:** `(pi/2 + epsilon) log R / log log R` (`~1.5708`, squarefree `pi/(pi+1) ~ 0.7585`) uniformly in `D < 0`, class number `h(D)`, conductor `f`, dimension `d`, and plane `Pi` via spike-free Weil–Poitou optimization ([alternative_lattices_analysis.md](docs/alternative_lattices_analysis.md), [weil_sharpening_and_extremal_hunt.md](docs/weil_sharpening_and_extremal_hunt.md)), plus squarefree hyperbola (`1/2`) and uniform real-quadratic (`pi/4`) bounds ([hyperbola_divisors_and_multiprime_barriers.md](docs/hyperbola_divisors_and_multiprime_barriers.md)).
- **Conditional uniformity bridges (`M(C) = O_C(1)`):**
  - Standard qualitative, untruncated, and constant-factor Vojta's conjecture on the single fixed 4-fold `Mbar_{0,7}^sigma / Q` (or `Mbar_{0,7} / Q(i)`, or 5-fold `Mbar_{0,8} / Q`)—with the proper exceptional-set caveat `Z` completely eliminated via a 5-line Schwartz–Zippel escape lemma—implies `M(C) = O_C(1)` for `Z^2` ([vojta_contradiction_framework_zi.md](docs/vojta_contradiction_framework_zi.md), [zi_untruncated_vojta_and_superlog_attacks.md](docs/zi_untruncated_vojta_and_superlog_attacks.md)).
  - Exact type-level bridge audit of Levent Alpöge's Dec 7, 2026 `statements_only.tar.gz` (`VojtaConjecture.Statement` and `BogomolovMiyaokaYau.Statement`, noting their current `:= sorry` statements-only status) in [alpoge_vojta_bmy_bridge_2026_12.md](docs/alpoge_vojta_bmy_bridge_2026_12.md).
- **Lean 4.30 formalizations (imported by `GaussianChain.lean`, 0 errors/warnings, 0 `sorry`, standard axioms only):**
  - `GaussianChain/VojtaContradictionFramework.lean` (dense Markov extraction, tower Schwartz–Zippel escape, exact Knudsen margins, non-vacuous Vojta closure theorems).
  - `GaussianChain/ObtuseSimplexAndSmoothness.lean` (Rankin's obtuse-simplex theorem, `M <= s(Omega(N_prim) + 1)`, split-prime bucket divisibility, largest-prime partition inequalities).
  - `GaussianChain/LatticeRankAndHyperbola.lean` (non-arithmetic 2D lattice `Q`-rank 2/3 classification, hyperbola off-diagonal split-bucket bound, direct-over-`Z` proof of the univariate congruence-lattice obstruction).
  - `GaussianChain/PrimeDistinctRankin.lean` (continuous-cube Rankin theorem proving the prime-power-independent bounds `M <= s(omega(N_prim) + 1)` on `Z[i]` circles and `D <= s(omega(N) + 1)` on short-interval hyperbola divisors, with concrete sharpness witnesses).
  - `GaussianChain/DualTreeAndVojtaBridge.lean` (exact constant-1 laminar/ultrametric dual-tree residual bound Lemma A.1 and the standalone type-level `AlpogeVojtaInterface` bridging `VojtaConjecture.lean`'s `Inequality`/`VojtaBothDegrees` to `theoremA`/`theoremB`).

### Earlier Research Track (Items 1–534 & Prime-Reveal Program)

The [Claude review handoff](docs/claude_handoff_uniform_endpoint.md) and [continuation status](docs/endpoint_continuation_status.md) record the earlier research track through item 534 (all merged into `master`).

For general (non-squarefree) `R^2`, the strongest current general prose estimate has leading constant `1 + epsilon` in `log R / log log R`, by [inert-prime divisibility of primitive chord quotients](docs/inert_prime_cofactor_bound.md), while the Lean-verified asymptotic theorem retains constant `8 + epsilon`.

The continuation also records restricted uniform counts for quadratic-unit product templates, an [exact nested-profile extraction with an aggregate residual-height budget](docs/exact_nested_profile_residual_extraction.md), a [uniform bound of 35 nonanchor rows in the full Boolean polynomial model](docs/boolean_section_kummer_uniform_bound.md), and a [polynomial residual-degree extension](docs/variable_imaginary_boolean_kummer_gap.md). The earlier Ru–Vojta/generalized-GCD and determinant equality-case programs are retained as an audit trail and are not imported by the umbrella build.

The inverse-concentration reset (`docs/research_reset_inverse_concentration.md`), prime-reveal projection program (`docs/prime_reveal_projection_program.md`, formalized in `GaussianChain/PrimeReveal*.lean`), and parallel ordered/residual notes include:

- `docs/short_gap_prime_reveal_renormalization.md`
- `docs/positive_subset_transition_obstruction.md`
- `docs/inert_prime_residual_growth.md`
- `docs/adaptive_residual_diagonal_countermodel.md`
- `docs/transition_content_cocycle.md`
- `docs/interval_content_aggregation_audit.md`
- `docs/high_return_pattern_descent.md`
- `docs/five_product_capacity_audit.md`
- `docs/prime_reveal_projection_program.md`

## Historical research files

Files concerning finite beta calculations, uniform exceptional sets, adapted sextic bases, Segre embeddings, determinant surplus, and balanced prime-layer cuts are historical diagnostics only. They record failed or conditional routes and are intentionally excluded from `GaussianChain.lean`.

## Source layout

- `GaussianChain/` contains the Lean formalization.
- `src/numerics/` contains the Rust numerical code: exact arithmetic, Gaussian-integer factorization, lattice-point generation, cluster diagnostics, certificate search, and extension checking.
- `outputs/` is reserved for generated numerical JSON/JSONL artifacts.

## Commands

Run numerical commands with `cargo run -- <command>`.

```text
search --n-max N [--arc-scale C] [--min-cluster M] [--out path.jsonl]
arc-families --n-max N [--n-start A] [--arc-scale C] [--min-size M]
analyze-n --n N [--arc-scale C] [--out path.json]
cg-family [--n-start A] [--n-end B] [--arc-scale C] [--out path.jsonl]
random-squarefree --num-primes K --trials T [--arc-scale C]
known-cert
generate <max_z> <max_det> [limit]
extend-known [max_w] [comma_primes]
verify-circle <radius_squared>
sign-search <a> <n> <max_r> <max_t> [min_vectors] [max_results]
arc [min_radius_squared] [max_radius_squared]
```

## Lean

Lean is installed through `elan` and the proved core builds with:

```bash
lake build
```
