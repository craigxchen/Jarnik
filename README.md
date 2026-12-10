# Jarnik

Exact integer tools and Lean formalization for lattice points on short arcs of circles.

## Proven core

The main development proves the current sublogarithmic arc bound and contains
certificate-search machinery. The umbrella module `GaussianChain.lean` imports
the proved core and selected formalized research lemmas; none of those lemmas
asserts the uniform endpoint theorem.

## Uniform endpoint problem

The target is a uniform bound for lattice points on arcs of length

```text
C * R^(1/2).
```

This remains open in this repository.

Start with the [Claude review handoff](docs/claude_handoff_uniform_endpoint.md)
for the exact goal, proved claims, unproved inputs, and checker commands.
The [continuation status](docs/endpoint_continuation_status.md) records the
research through item 534. These notes and checkers are committed on
`agent/uniform-gcd-formalization`.

The strongest current general prose estimate has leading constant `1+epsilon`
in `log R/log log R`, by
[inert-prime divisibility of primitive chord quotients](docs/inert_prime_cofactor_bound.md).
The Lean-verified asymptotic theorem retains constant `8+epsilon`.
This improves the constant only; the radius-independent bound remains unproved.

The continuation also records restricted uniform counts for quadratic-unit
product templates, an
[exact nested-profile extraction with an aggregate residual-height budget](docs/exact_nested_profile_residual_extraction.md),
and a [uniform bound of 35 nonanchor rows in the full Boolean polynomial model](docs/boolean_section_kummer_uniform_bound.md).
The last result allows repeated roots under its stated coprimality hypotheses.
A [polynomial residual-degree extension](docs/variable_imaginary_boolean_kummer_gap.md)
also permits laminar root overlaps and varying imaginary parts: for forty
distinct row functions with block degrees within `1e-4` of `d>=1`, some
imaginary polynomial has degree greater than `d`.
No transfer of that polynomial obstruction to arbitrary Gaussian integer
configurations has been proved. The circle-side reductions, family
classifications, and Kummer argument remain prose proofs; finite checkers
verify specified identities, not the full mathematical arguments.

The earlier Ru--Vojta/generalized-GCD and determinant equality-case programs are no longer active. They are retained as an audit trail, but they are not imported by the umbrella build and should not be read as the current proof plan.

The inverse-concentration reset begins at:

- `docs/research_reset_inverse_concentration.md`

The parallel ordered/residual research includes:

- `docs/short_gap_prime_reveal_renormalization.md`
- `docs/positive_subset_transition_obstruction.md`
- `docs/inert_prime_residual_growth.md`
- `docs/adaptive_residual_diagonal_countermodel.md`
- `docs/transition_content_cocycle.md`
- `docs/interval_content_aggregation_audit.md`
- `docs/high_return_pattern_descent.md`
- `docs/five_product_capacity_audit.md`

The inert-prime note proves aggregate `m^2 log m` growth of the forced-reduced
Plucker residuals in the odd squarefree split model and sharpens the resulting
sublogarithmic coefficient.  The transition-content note identifies the exact
phase/conductor cocycle: prime re-entry is the rational content removed from a
product of primitive transition blocks.  The all-interval audit then proves
that scalar content cancels exactly back to the old pairwise cut bound, so
content size alone cannot close the endpoint.

The high-return descent note gives another positive reduction in the odd
squarefree split model. It shows that a hypothetical `n`-point counterexample
in that model must contain linearly many disjoint
complete orientation-pattern blocks, each of norm at most
`N^(2/n+o(1))`, and linearly many short transitions each involving linearly
many such blocks.  Thus the remaining uniformity problem is a dense Gaussian
phase-cancellation problem.  The countermodels show that support, collision,
run-count, and bounded-depth non-reuse estimates alone cannot supply the
missing contradiction; the next input must quantify critical lcm-height
efficiency of the actual signed Gaussian products.

The five-product audit tests the first proposed fixed-dimensional resultant at
the exact finite valuation level.  It proves that pair determinants, Plucker
cancellation, rank four, and pattern-forced monomial content cannot provide the
required fourth-order decay with a one-use conductor budget.  It replaces that
failed universal lemma by an exact weighted occurrence-pattern capacity test.

The broader program starts from the global exponent-angle model. After factoring the common norm, every point is represented by an exponent vector `a` in a Gaussian conductor box, and its angle is a linear form

```text
Phi(a) = sum_j (2 a_j - e_j) theta_j  mod 2 pi.
```

A hypothetical counterexample gives arbitrarily large sets of exponent vectors whose images lie in an interval of width `O(N^(-1/4))`.

The new program is to combine:

1. a weighted inverse-concentration theorem for these exponent boxes; and
2. arithmetic rigidity of the Gaussian prime angles
   `exp(2 i theta_j) = pi_j / conjugate(pi_j)`.

The intended contradiction is that high concentration forces either a heavy prime block, which can be descended, or a bounded-rank approximate relation that becomes an impossible exact multiplicative relation by Gaussian unique factorization.

## Nov–Dec 2026 Research & Lean 4.30 Additions

Start with the [Nov–Dec 2026 research summary](docs/swarm_research_summary_2026_11.md)
and [referee audit log](docs/referee_audit_log.md) (Audits #1–#21) for the full
index of newly proved unconditional theorems, conditional uniformity bridges,
obstructions, and Lean 4.30 formalizations:

- **Unconditional bounds on `Z^2` and short-interval divisors:**
  - Squarefree `R^2` constant improved from `1` to `2/3` (`(E+1)/(E+2)` for `max e_p <= E`) in [fresh_audit_and_new_routes.md](docs/fresh_audit_and_new_routes.md).
  - Prime-distinct Rankin bound `M(N; C) <= (floor(C) + 1) * (omega(N_prim) + 1)` (independent of all prime powers `e_p`) and the identical hyperbola divisor bound `D_N(X, C X N^(-1/4)) <= (floor(C) + 1) * (omega(N) + 1)` in [novel_attack_unitary_vojta_torelli.md](docs/novel_attack_unitary_vojta_torelli.md) and [novel_attack_l1_span_and_smooth_rigidity.md](docs/novel_attack_l1_span_and_smooth_rigidity.md), combining with largest-prime smoothness forcing ([zi_growing_dim_and_squarefree_frontier.md](docs/zi_growing_dim_and_squarefree_frontier.md)) into a two-sided smoothness squeeze.
  - Unconditional uniform-in-discriminant bound `(pi/2 + epsilon) log R / log log R` across all negative discriminants `D < 0`, class numbers `h(D)`, conductors `f`, and great circles in `Z^d` via spike-free Weil–Poitou optimization ([alternative_lattices_analysis.md](docs/alternative_lattices_analysis.md), [weil_sharpening_and_extremal_hunt.md](docs/weil_sharpening_and_extremal_hunt.md)), plus squarefree hyperbola and uniform real-quadratic bounds ([hyperbola_divisors_and_multiprime_barriers.md](docs/hyperbola_divisors_and_multiprime_barriers.md)).
- **Conditional uniformity bridges (`M(C) = O_C(1)`):**
  - Standard qualitative (and untruncated / constant-factor) Vojta's conjecture on the single fixed 4-fold `Mbar_{0,7}^sigma / Q` (or `Mbar_{0,7} / Q(i)`, or 5-fold `Mbar_{0,8} / Q`)—with the proper exceptional-set caveat `Z` completely eliminated via a 5-line Schwartz–Zippel escape lemma—implies `M(C) = O_C(1)` for `Z^2` ([vojta_contradiction_framework_zi.md](docs/vojta_contradiction_framework_zi.md), [zi_untruncated_vojta_and_superlog_attacks.md](docs/zi_untruncated_vojta_and_superlog_attacks.md)).
  - Exact type-level bridge audit of Levent Alpöge's Dec 7, 2026 `statements_only.tar.gz` (`VojtaConjecture.Statement` and `BogomolovMiyaokaYau.Statement`, noting their current `:= sorry` statements-only status) in [alpoge_vojta_bmy_bridge_2026_12.md](docs/alpoge_vojta_bmy_bridge_2026_12.md).
- **New Lean 4.30 formalizations (imported by `GaussianChain.lean`, 0 errors/warnings, 0 `sorry`, standard axioms only):**
  - `GaussianChain/VojtaContradictionFramework.lean` (dense Markov extraction, tower Schwartz–Zippel escape, exact Knudsen margins, non-vacuous Vojta closure theorems).
  - `GaussianChain/ObtuseSimplexAndSmoothness.lean` (Rankin's obtuse-simplex theorem, `M <= s(Omega(N_prim) + 1)`, split-prime bucket divisibility, largest-prime partition inequalities).
  - `GaussianChain/LatticeRankAndHyperbola.lean` (non-arithmetic 2D lattice `Q`-rank 2/3 classification, hyperbola off-diagonal split-bucket bound, direct-over-`Z` proof of the univariate congruence-lattice obstruction).
  - `GaussianChain/PrimeDistinctRankin.lean` (continuous-cube Rankin theorem proving the prime-power-independent bounds `M <= s(omega(N_prim) + 1)` on `Z[i]` circles and `D <= s(omega(N) + 1)` on short-interval hyperbola divisors, with concrete sharpness witnesses).
  - `GaussianChain/DualTreeAndVojtaBridge.lean` (exact constant-1 laminar/ultrametric dual-tree residual bound Lemma A.1 and the standalone type-level `AlpogeVojtaInterface` bridging `VojtaConjecture.lean`'s `Inequality`/`VojtaBothDegrees` to `theoremA`/`theoremB`).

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
