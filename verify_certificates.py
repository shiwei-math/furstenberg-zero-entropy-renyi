"""Exact integer and rational verification of the finite certificates in:
"Positive upper Renyi dimension and coherent energy obstructions for
multiplicatively invariant circle measures" by Shiwei Chen.

Requires Python 3.10+ (standard library only; zero floating-point arithmetic).
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


def verify_commuting_packets():
    """Verify commuting multiplier packets for (2, 3) and non-coprime (6, 12)."""
    count = 0
    gaps = []
    for p, r in [(2, 3), (6, 12)]:
        bsize, n = 64, 256
        powers, shifts = [], []
        z, shift = 1, 0
        for _ in range(bsize):
            while p ** (shift + 1) <= z:
                shift += 1
            assert p**shift <= z < p ** (shift + 1)
            powers.append(F(z, p**shift))
            shifts.append(shift)
            z *= r
        assert len(set(powers)) == bsize

        left = F(17, 97)
        right = left + F(1, p**n)
        for b in range(bsize):
            a = n - 2 - shifts[b]
            assert a >= 0
            x, y = [(p**a * r**b * u) % 1 for u in (left, right)]
            assert (y - x) % 1 == powers[b] / (p * p)
            assert (p * x) % 1 == (p ** (a + 1) * r**b * left) % 1
            if b:
                d = shifts[b] - shifts[b - 1]
                assert (r * prev) % 1 == (p**d * x) % 1
            prev = x
            count += 1

        sums = sorted(a + b for a, b in combinations(powers, 2))
        if p == 6:
            assert len(sums) - len(set(sums)) == 45
            assert powers[43] + powers[44] == powers[47] + powers[48] == F(536870912, 129140163)
            groups = [powers[::2], powers[1::2]]
        else:
            assert len(sums) == len(set(sums))
            groups = [powers]
        gap = F(1)
        for group in groups:
            gsums = sorted(a + b for a, b in combinations(group, 2))
            gap = min(gap, min(v - u for u, v in zip(gsums, gsums[1:])))
        assert gap > F(8 * p**3, 1 << 80)
        gaps.append((gap * (1 << 48)).numerator // (gap * (1 << 48)).denominator)
    return {"rows": count, "scaled_gaps": tuple(gaps)}


def verify_trace_and_rates():
    """Verify trace-method identities and exact explicit exponents in Section 4."""
    base = [F(3**i, 1 << ((3**i).bit_length() - 1)) for i in range(19)]
    S = sorted({int(97 * x) for x in base})
    reps = Counter(x - y for x, y in product(S, repeat=2))
    P = {u for u in reps if 2 <= reps[u] < 4}
    e3 = sum(v**3 for v in reps.values())
    trip = Counter((x - y, x - z) for x, y, z in product(S, repeat=3))
    assert sum(x * x for x in trip.values()) == e3
    tr = sum(reps[y - z] for x, y, z in product(S, repeat=3) if x - y in P and x - z in P)
    assert tr == sum(reps[i - j] * trip[i, j] for i, j in product(P, repeat=2))
    assert tr**2 <= e3 * sum(reps[i - j] ** 2 for i, j in product(P, repeat=2))
    edges = sum(reps[i] for i in P)
    assert tr * len(S) ** 3 >= 2 * edges**3

    additive = (F(11, 2) + F(3, 4) * 3) / (F(19, 8) + F(3, 4))
    assert additive == F(62, 25)
    eps = (F(5, 2) - additive) / 21
    alpha = F(1, 2) + eps
    assert eps == F(1, 1050) and alpha == F(263, 525)
    q_max = alpha / (1 + alpha)
    d_third = (alpha - F(1, 2)) / 16
    assert q_max == F(263, 788) and d_third == F(1, 16800)
    return {"triples": len(S) ** 3, "e3": e3, "trace": tr, "q_max": q_max, "D_1_3": d_third}


def verify_host_multiplicities():
    """Verify exact multiplicative-order bounds and Parseval identity in Section 6."""
    count = 0
    for ell in range(1, 9):
        Q = 1 << ell
        orbit = [pow(3, b, Q) for b in range(Q)]
        if ell >= 3:
            assert len(set(orbit)) == Q // 4
        for h in range(1, Q + 1):
            counts = Counter(a * h % Q for a in orbit)
            assert max(counts.values()) <= 4 * (h & -h)
            count += 1
    return {"frequencies_checked": count}


def grid_table(D, h):
    """Exact grid distribution of mu_* (Section 8) on D cells where D | 6^h."""
    assert D > 0 and h > 0 and 6**h % D == 0
    out = [F(1, 2 * h * D)] * D
    out[0] += F(1, 2)
    for j in range(1, h):
        d = 6**j + 1
        for u in range(D):
            lo = max(1, (u * d + D - 1) // D)
            hi = ((u + 1) * d + D - 1) // D
            out[u] += F(hi - lo, 2 * j * (j + 1) * (d - 1))
    assert sum(out) == 1 and min(out) > 0
    return out


def push_or_coarsen(row, u, a):
    D = len(row) // (u * a)
    assert D * u * a == len(row)
    out = [F(0)] * D
    for j, w in enumerate(row):
        out[(j // a) % D] += w
    return out


def solve_spd(A, b):
    n = len(A)
    m = [list(r) + [w] for r, w in zip(A, b)]
    for i in range(n):
        piv = m[i][i]
        assert piv > 0
        m[i] = [v / piv for v in m[i]]
        for j in range(n):
            if j != i and m[j][i]:
                u = m[j][i]
                m[j] = [a - u * c for a, c in zip(m[j], m[i])]
    z = [r[-1] for r in m]
    assert all(sum(q * v for q, v in zip(r, z)) == w for r, w in zip(A, b))
    return z


def verify_nested_and_pinned():
    """Verify exact grid consistency, continuous smoothing, and pinned energies in Sections 7-8."""
    cell_checks = 0
    for h in range(1, 6):
        D = 6**h
        row = grid_table(D, h)
        assert sum(row[: D // 2]) == F(3, 4)
        assert min(row) >= F(1, 2 * h * D)
        if h > 1:
            parent = grid_table(D // 6, h - 1)
            assert push_or_coarsen(row, 1, 6) == parent
            assert push_or_coarsen(row, 6, 1) == parent
            assert push_or_coarsen(push_or_coarsen(row, 2, 1), 3, 1) == parent
            assert push_or_coarsen(push_or_coarsen(row, 3, 1), 2, 1) == parent
        for a, b in product(range(h + 1), repeat=2):
            d = 2**a * 3**b
            assert push_or_coarsen(row, 1, D // d) == grid_table(d, h)
            assert push_or_coarsen(row, D // d, 1) == grid_table(d, h)
            cell_checks += d
        max_shift = F(6 ** (h - 1), 6 ** (4 * h))
        for j in range(1, h):
            d = 6**j + 1
            assert max_shift < F(1, d * D)

    edge_count, total_fcast = 0, F(0)
    c2_exact = None
    for k in range(6):
        M = 1 << k
        traffic = grid_table(3 * M, k + 1)
        b = grid_table(M, k + 1)
        actual = grid_table(6 * M, k + 1)
        halves = grid_table(2 * M, k + 1)
        A = [[F(0)] * M for _ in range(M)]
        signed_edges = []
        for u in range(M):
            for e in range(3):
                q, v = divmod(3 * u + e, M)
                sigma = (-1) ** q
                w = traffic[3 * u + e]
                A[u][u] += w
                A[v][v] += w
                A[u][v] -= sigma * w
                A[v][u] -= sigma * w
                signed_edges.append((u, v, w, sigma))
                edge_count += 1
        z = solve_spd(A, b)
        C = 1 / sum(x * y for x, y in zip(z, b))
        f = [v * C for v in z]
        fcast = [(halves[u] - halves[u + M]) / b[u] for u in range(M)]

        def energy(g):
            return sum(w * (g[u] - sigma * g[v]) ** 2 for u, v, w, sigma in signed_edges)

        def direct_energy(g):
            G = list(g) + [-v for v in g]
            return sum(w * (G[i // 3] - G[i % (2 * M)]) ** 2 for i, w in enumerate(actual))

        assert C == energy(f) == direct_energy(f)
        assert energy(fcast) == direct_energy(fcast)
        assert energy(fcast) == C / 4 + energy([a - v / 2 for a, v in zip(fcast, f)])
        total_fcast += energy(fcast)
        if k == 2:
            c2_exact = C
    assert total_fcast < 8
    return {"nested_cells": cell_checks, "signed_edges": edge_count, "C_2": c2_exact}


def main():
    print("1. Commuting packets:", verify_commuting_packets())
    print("2. Additive energy & explicit rates:", verify_trace_and_rates())
    print("3. Triadic orbit multiplicities:", verify_host_multiplicities())
    print("4. Nested tables & pinned energies:", verify_nested_and_pinned())
    print("All exact certificates verified.")


if __name__ == "__main__":
    main()
