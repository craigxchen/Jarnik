#!/usr/bin/env python3
"""Exact finite checks for free graph-section collision-tree formulas.

This checks algebra, inertia labels, sampled jet-prefix trees, and finite
partition-coarsening inequalities. It does not prove the geometric free-point
claim or establish that a sampled tree is realized by global sections.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations
from math import comb
import random
from typing import Optional


@dataclass(frozen=True)
class Node:
    root: int
    depth: int
    sections: tuple[int, ...]
    parent: Optional[int]


def canon(mask: int, m: int) -> int:
    """Canonical representative modulo the all-ones vector."""
    all_ones = (1 << m) - 1
    return min(mask, mask ^ all_ones)


def section_label(i: int, m: int) -> int:
    return canon(1 << i, m)


def jet_tree(m: int, jets: list[tuple[int, ...]], root: int,
             offset: int = 0) -> list[Node]:
    """Return one forest of common Taylor-prefix collision centers."""
    assert len(jets) == m and all(len(row) == len(jets[0]) for row in jets)
    nodes: list[Node] = []
    previous: dict[tuple[int, ...], int] = {}
    for depth in range(1, len(jets[0]) + 1):
        groups: dict[tuple[int, ...], list[int]] = {}
        for i, row in enumerate(jets):
            groups.setdefault(row[:depth], []).append(i)
        current: dict[tuple[int, ...], int] = {}
        for prefix, members in sorted(groups.items()):
            if len(members) < 2:
                continue
            parent_local = previous.get(prefix[:-1]) if depth > 1 else None
            node_id = offset + len(nodes)
            nodes.append(Node(
                root=root,
                depth=depth,
                sections=tuple(members),
                parent=None if parent_local is None else offset + parent_local,
            ))
            current[prefix] = len(nodes) - 1
        previous = current
    # Every pair must be separated by the last jet coordinate.
    assert len(set(jets)) == m
    return nodes


def add_permutation_orbit(m: int, jets: list[tuple[int, ...]],
                          root_start: int, nodes: list[Node]) -> int:
    """Add every relabeling as a separate base point, balancing pair contacts."""
    next_root = root_start
    for perm in permutations(range(m)):
        relabeled = [()] * m
        for old, new in enumerate(perm):
            relabeled[new] = jets[old]
        nodes.extend(jet_tree(m, relabeled, next_root, len(nodes)))
        next_root += 1
    return next_root


def direct_state(m: int, nodes: list[Node]):
    """Compute XOR labels/statuses and check all local branch incidences."""
    labels: list[int] = []
    epsilons: list[int] = []
    xs: list[int] = []
    children: list[list[int]] = [[] for _ in nodes]
    for j, node in enumerate(nodes):
        if node.parent is not None:
            assert 0 <= node.parent < j
            assert nodes[node.parent].root == node.root
            children[node.parent].append(j)
        x = 0 if node.parent is None else epsilons[node.parent]
        incoming = 0 if node.parent is None else labels[node.parent]
        section_xor = 0
        for i in node.sections:
            section_xor ^= 1 << i
        label = canon(incoming ^ section_xor, m)
        eps = int(label != 0)
        xs.append(x)
        labels.append(label)
        epsilons.append(eps)
        if eps:
            for i in node.sections:
                assert label != section_label(i, m), (
                    "branched exceptional label equals an incident section label",
                    m, node, label, i,
                )
        if node.parent is not None and x and eps:
            assert labels[node.parent] != label
    return labels, epsilons, xs, children


def check_one_forest(m: int, nodes: list[Node], genus: int = 0) -> tuple[int, int]:
    labels, eps, xs, children = direct_state(m, nodes)
    contact_pairs = {(i, j): 0 for i in range(m) for j in range(i + 1, m)}
    pair_budget = 0
    for node in nodes:
        for a, i in enumerate(node.sections):
            for j in node.sections[a + 1:]:
                key = (min(i, j), max(i, j))
                contact_pairs[key] += 1
                pair_budget += 1

    # Independent final-branch node count: adjacent branched exceptionals and
    # the final exceptional-section incidence for each graph in each tree.
    n_direct = 0
    for j, node in enumerate(nodes):
        if node.parent is not None and eps[node.parent] and eps[j]:
            n_direct += 1
    last: dict[tuple[int, int], int] = {}
    for j, node in enumerate(nodes):
        for i in node.sections:
            key = (node.root, i)
            if key not in last or nodes[last[key]].depth < node.depth:
                last[key] = j
    n_direct += sum(eps[j] for j in last.values())

    # Tree-telescoped node formula.
    n_tel = 0
    local_L = 0
    local_kappa = 0
    for j, node in enumerate(nodes):
        r = len(node.sections)
        x = xs[j]
        epsilon = eps[j]
        s = r - sum(len(nodes[c].sections) for c in children[j])
        assert s >= 0
        n_tel += (epsilon - x) * r + x * epsilon
        local_L += 4 * (1 - epsilon) + (epsilon - x) * r + x * epsilon
        kappa = (r + x - 2 - epsilon) ** 2
        local_kappa += kappa
        local_deficit = kappa + 3 * (
            4 * (1 - epsilon) + (epsilon - x) * r + x * epsilon
        ) - r * (r - 1)
        if (x, epsilon) == (0, 0):
            assert r == m
            assert local_deficit == 16 - 3 * r
        elif (x, epsilon) == (0, 1):
            assert local_deficit == 9 - 2 * r
        elif (x, epsilon) == (1, 0):
            assert local_deficit == 13 - 4 * r
        else:
            assert (x, epsilon) == (1, 1)
            assert local_deficit == 7 - 3 * r

    assert n_direct == n_tel, (m, n_direct, n_tel)

    pair_count = m * (m - 1) // 2
    e = Fraction(pair_budget, pair_count)
    # The geometry has one line-bundle degree only when all pair contacts
    # agree; symmetrized jet samples below enforce this exactly.
    assert len(set(contact_pairs.values())) <= 1, (m, contact_pairs)
    assert e.denominator == 1, (m, e)

    base_euler = 4 * (m - 4) * (genus - 1)
    euler_4 = base_euler + local_L
    euler_direct = base_euler + 4 * len(nodes) - 4 * sum(eps) + n_direct
    assert euler_4 == euler_direct

    base_k = m * (m - 4) * e + 8 * (m - 4) * (genus - 1)
    k4 = base_k - local_kappa
    pair_corrected = sum(
        len(node.sections) * (len(node.sections) - 1)
        for node in nodes
    )
    d_formula = (
        4 * (m - 4) * (genus - 1)
        + 3 * m * e
        + sum(
            (len(node.sections) + xs[j] - 2 - eps[j]) ** 2
            + 3 * (
                4 * (1 - eps[j])
                + (eps[j] - xs[j]) * len(node.sections)
                + xs[j] * eps[j]
            )
            - len(node.sections) * (len(node.sections) - 1)
            for j, node in enumerate(nodes)
        )
    )
    # Exact deficit using the pair-contact identity.
    d_direct = 3 * euler_4 - k4
    assert d_direct == d_formula
    assert pair_corrected == 2 * pair_budget

    # Tree lower bound for K4.
    tree_sum = sum(
        (len(nodes[j].sections) - 2) * (eps[j] - xs[j])
        for j in range(len(nodes))
    )
    regrouped = 0
    for j, node in enumerate(nodes):
        r = len(node.sections)
        c = len(children[j])
        s = r - sum(len(nodes[k].sections) for k in children[j])
        regrouped += eps[j] * (s + 2 * c - 2)
    assert tree_sum == regrouped
    assert tree_sum >= 0
    assert k4 >= (
        8 * (m - 4) * (genus - 1)
        - 3 * m * e
        + sum(3 * len(node.sections) - 5 for node in nodes)
    )
    if m >= 7:
        assert d_direct <= (
            4 * (m - 4) * (genus - 1)
            + 3 * m * e
            + sum(9 - 2 * len(node.sections) for node in nodes)
        )
    return len(nodes), n_direct


def partitions(items: tuple[int, ...]):
    """Yield set partitions, with canonical block ordering."""
    if not items:
        yield ()
        return
    first, *tail = items
    for rest in partitions(tuple(tail)):
        yield ((first,),) + rest
        for j in range(len(rest)):
            merged = list(rest)
            merged[j] = tuple(sorted((first,) + merged[j]))
            yield tuple(sorted(merged))


def canonical_partition(p):
    return tuple(sorted(tuple(sorted(block)) for block in p))


def refines(core, actual) -> bool:
    actual_of = {i: k for k, block in enumerate(actual) for i in block}
    return all(len({actual_of[i] for i in block}) == 1 for block in core)


def check_partition_coarsenings(max_m: int = 6) -> tuple[int, int]:
    pairs_checked = 0
    blocks_checked = 0
    for m in range(3, max_m + 1):
        all_parts = sorted({canonical_partition(p) for p in partitions(tuple(range(m)))})
        for core in all_parts:
            core_size = [len(block) for block in core]
            for actual in all_parts:
                if not refines(core, actual):
                    continue
                pairs_checked += 1
                for block in actual:
                    contained = [j for j, cblock in enumerate(core)
                                 if cblock[0] in block]
                    assert all(set(core[j]).issubset(block) for j in contained)
                    q = sum(core_size[j] >= 2 for j in contained)
                    u = sum(core_size[j] == 1 for j in contained)
                    r = len(block)
                    assert r == sum(core_size[j] for j in contained)
                    if q:
                        deficit_delta = (9 - 2 * r) - sum(
                            9 - 2 * core_size[j]
                            for j in contained if core_size[j] >= 2
                        )
                        k_delta = (3 * r - 5) - sum(
                            3 * core_size[j] - 5
                            for j in contained if core_size[j] >= 2
                        )
                        assert deficit_delta == 9 * (1 - q) - 2 * u
                        assert k_delta == 5 * (q - 1) + 3 * u
                        assert deficit_delta <= 0
                        assert k_delta >= 0
                    elif r >= 2:
                        assert 9 - 2 * r <= 5
                        assert r * (r - 1) // 2 >= 1
                        assert 3 * r - 5 >= 1
                    blocks_checked += 1
    return pairs_checked, blocks_checked


def check_local_type_ranges() -> tuple[int, int]:
    proper = 0
    full = 0
    for m in range(3, 41):
        for r in range(2, m):
            cases = ((0, 1), (1, 0), (1, 1))
            for x, eps in cases:
                kappa = (r + x - 2 - eps) ** 2
                L = 4 * (1 - eps) + (eps - x) * r + x * eps
                w = kappa + 3 * L - r * (r - 1)
                assert w <= 9 - 2 * r
                proper += 1
        if m >= 7:
            r = m
            x, eps = 0, 0
            kappa = (r + x - 2 - eps) ** 2
            L = 4 * (1 - eps) + (eps - x) * r + x * eps
            w = kappa + 3 * L - r * (r - 1)
            assert w == 16 - 3 * m
            assert w <= 9 - 2 * m
            full += 1
    return proper, full


def random_jet_samples() -> tuple[int, int]:
    rng = random.Random(0xC0111510)
    forests_checked = 0
    centers_checked = 0
    # Every permutation orbit makes all pairwise contact totals equal.
    for m in range(3, 7):
        samples = 5 if m <= 5 else 3
        for sample in range(samples):
            # Force at least two initial value groups (proper-only roots),
            # then allow arbitrary branching and repeated equal-prefix depth.
            first = [rng.randrange(2) for _ in range(m)]
            if len(set(first)) == 1:
                first[-1] ^= 1
            rows = []
            for i in range(m):
                rows.append(tuple(
                    [first[i]]
                    + [rng.randrange(3) for _ in range(3)]
                    + [100 + i]
                ))
            assert all(
                len(node.sections) < m
                for node in jet_tree(m, rows, root=0)
            )
            # Use all label permutations as independent base points.
            nodes: list[Node] = []
            add_permutation_orbit(m, rows, 0, nodes)
            center_count, _ = check_one_forest(m, nodes, genus=sample % 3)
            forests_checked += 1
            centers_checked += center_count

    # A proper-root fixture with genuine ternary branching: six sections
    # share the first value, then split into three pairs.
    m = 7
    rows = [
        (0, pair, within, 100 + i)
        for i, (pair, within) in enumerate(
            [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1), (3, 0)]
        )
    ]
    seed_nodes = jet_tree(m, rows, root=0)
    child_counts: dict[int, int] = {}
    for node in seed_nodes:
        if node.parent is not None:
            child_counts[node.parent] = child_counts.get(node.parent, 0) + 1
    assert max(child_counts.values()) >= 3
    nodes = []
    add_permutation_orbit(m, rows, 5000, nodes)
    center_count, _ = check_one_forest(m, nodes, genus=1)
    forests_checked += 1
    centers_checked += center_count

    # Full-section unbranched prefix followed by a proper six-section cluster
    # that splits three ways, then into pairs.
    rows = [
        (0, 0, 0 if group < 3 else 1, group if group < 3 else 0,
         within, 200 + i)
        for i, (group, within) in enumerate(
            [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1), (3, 0)]
        )
    ]
    seed_nodes = jet_tree(m, rows, root=0)
    assert [len(node.sections) for node in seed_nodes[:2]] == [m, m]
    assert any(len(node.sections) == m - 1 for node in seed_nodes)
    nodes = []
    add_permutation_orbit(m, rows, 10000, nodes)
    center_count, _ = check_one_forest(m, nodes, genus=2)
    forests_checked += 1
    centers_checked += center_count

    # Full-section prefixes: all pairs have the same contact order, and the
    # full exceptional chain is unbranched before the sections separate.
    for m in range(7, 11):
        for repeated_depth in range(1, 5):
            rows = [
                tuple([0] * repeated_depth + [i])
                for i in range(m)
            ]
            nodes = jet_tree(m, rows, root=1000 + 10 * m + repeated_depth)
            _, direct_nodes = check_one_forest(m, nodes, genus=0)
            assert len(nodes) == repeated_depth
            assert all(len(node.sections) == m for node in nodes)
            assert direct_nodes == 0
            forests_checked += 1
            centers_checked += len(nodes)
    return forests_checked, centers_checked


def check_degree_gap_constants() -> tuple[int, int]:
    """Check weighted binomial sums and exact rational endpoint constants."""
    equal_cases = 0
    for m in range(36, 81):
        for d in (1, 2, 5):
            D = 2 ** (m - 1) * d
            s0 = sum(2 * d * comb(m, r) for r in range(2, m + 1))
            s1 = sum(2 * r * d * comb(m, r) for r in range(2, m + 1))
            pair = sum(2 * d * comb(r, 2) * comb(m, r)
                       for r in range(2, m + 1))
            assert pair == comb(m, 2) * D
            delta = Fraction((m - 1) * d, 250)
            E = D + delta
            q_extra = comb(m, 2) * delta
            deficit = 16 - 4 * m + 3 * m * E + 9 * s0 - 2 * s1 + 5 * q_extra
            k_lower = 32 - 8 * m - 3 * m * E + 3 * s1 - 5 * s0
            assert deficit == (
                16 - 4 * m - d * ((m - 36) * 2 ** (m - 1) + 14 * m + 18)
                + (3 * m + 5 * comb(m, 2)) * delta
            )
            assert k_lower == (
                32 - 8 * m + d * ((3 * m - 20) * 2 ** (m - 1) + 4 * m + 10)
                - 3 * m * delta
            )
            assert deficit < 0 < k_lower
            equal_cases += 1

    eta = Fraction(1, 10000)
    m = 40
    width_cases = 0
    for d in (1, 2, 10000, 20000):
        D = 2 ** 39 * d
        s0 = sum(2 * d * comb(m, r) for r in range(2, m + 1))
        s1 = sum(2 * r * d * comb(m, r) for r in range(2, m + 1))
        assert 3 * s1 - 5 * s0 == 220 * D + 170 * d
        assert 9 * s0 - 2 * s1 == -124 * D - 578 * d
        variation = d * sum(abs(18 - 4 * r) * comb(m, r)
                            for r in range(2, m + 1))
        assert variation <= 196 * D
        E_upper = (1 + eta) * D + 39 * d
        extra_upper = 780 * (2 * eta * D + 39 * d)
        k_lower = -288 - 120 * E_upper + (1 - eta) * (220 * D + 170 * d)
        deficit = -144 + 120 * E_upper - 124 * D - 578 * d + 196 * eta * D + 5 * extra_upper
        assert k_lower == -288 + (100 - 340 * eta) * D - (4510 + 170 * eta) * d
        assert deficit == -144 + (-4 + 8116 * eta) * D + 156202 * d
        assert deficit < 0 < k_lower
        width_cases += 1
    return equal_cases, width_cases


def main() -> None:
    ntrees, ncenters = random_jet_samples()
    ncoarsen, nblocks = check_partition_coarsenings()
    nproper, nfull = check_local_type_ranges()
    nequal, nwidth = check_degree_gap_constants()
    print(f"balanced jet-tree forests checked: {ntrees}")
    print(f"blowup centers checked: {ncenters}")
    print(f"coarsening pairs checked through m=6: {ncoarsen}")
    print(f"coarsened partition blocks checked: {nblocks}")
    print(f"proper-center type/r checks (m=3..40): {nproper}")
    print(f"full-center checks (m=7..40): {nfull}")
    print(f"equal-degree gap cases (m=36..80): {nequal}")
    print(f"forty-row positive-width cases: {nwidth}")


if __name__ == "__main__":
    main()
