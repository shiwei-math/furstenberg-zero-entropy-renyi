"""Finite checks for Shiwei Chen's paper on upper Rényi dimension and dyadic energy.

Use Python 3.10 or later. All arithmetic is integral or rational. The
asymptotic statements and the external inputs are treated in the manuscript.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt

if not __debug__:
    raise SystemExit("Refusing to run with -O (assertions disabled).")


EXPECTED = {
    "PACKET": dict(
        count=128, scaled_gaps=(433469718, 11159594716), singletons=1926, doubles=45,
        collision=F(536870912, 129140163), shells=6, largest_B=128, depth=81,
    ),
    "TRACE": dict(count=6859, level=80, third_energy=10381, trace=8848),
    "RATES": dict(
        count=6, additive=F(62, 25), epsilon=F(1, 1050), alpha=F(263, 525),
        q_max=F(263, 788), D_third=F(1, 16800), tail=F(50, 1513),
        quarter=(F(1, 48), F(1, 24)), ranks=10,
    ),
    "HOST": dict(
        count=510, retained=F(95, 128), minimum=F(183, 2048), maximum=F(191, 2048),
    ),
    "NESTED": dict(
        count=27386, imbalance=F(1, 2), first=F(38881, 77760), minimum=F(1, 77760),
    ),
    "PINNED": dict(
        count=189, C_2=F(2418, 8035), numerator_bits=253, denominator_bits=253,
        grid_edges=14304, last_pin=F(4109, 106496),
    ),
    "COLUMNS": dict(count=106560, changed=4356, words=4096, passes=448, per_rule=28),
}


def verify_dyadic_shells():
    """Six sample shells with B = N/4, admissible for doubling and tripling."""
    count = 0
    for s in range(4, 10):
        n, bsize, m = 2**s, 2**(s-2), 9*s
        powers = [3**b for b in range(bsize)]
        labels = sorted((1 << (n - 2 - (r.bit_length() - 1))) * r for r in powers)
        assert labels[0] == 1 << (n - 2) and labels[-1] < 1 << (n - 1)
        # Worst separation uses distance 2^(-n-1) and diameter 2^(1-m).
        gap = min(y - x for x, y in zip(labels, labels[1:]))
        assert gap * 2**m > 2 ** (n + 2)
        assert F(gap, 2 ** (n + 1)) > F(4, 2**m)  # Endpoint tolerances.
        budget = isqrt(bsize) // 2
        assert 4 * budget**2 <= bsize
        assert F(1, 4) + F(4, 2**m) < 1  # Different wraps cannot coexist.
        count += 1
    return count, bsize, m


def verify_commuting_packets():
    # Check actual commuting rectangles in two bases (the second pair is not coprime).
    count = 0
    gaps = []
    for p, r in [(2, 3), (6, 12)]:
        bsize = 64
        n = 256
        powers, shifts = [], []
        z, shift = 1, 0
        for b in range(bsize):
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
        # The projected chart t=1/B, x=(b-b0)/B, z=(a-a0)/B.
        for i, j in product(range(bsize), repeat=2):
            X, Z = F(i - j, bsize), F(shifts[i] - shifts[j], bsize)
            assert powers[i] / powers[j] == (
                F(r) ** int(X * bsize) / F(p) ** int(Z * bsize)
            )
        # A 4-cycle would equate two disjoint pair sums up to 8 p^3 delta.
        sums = sorted(a + b for a, b in combinations(powers, 2))
        multiplicities = Counter(Counter(sums).values())
        if p == 6:
            # Genuine uncolored four-term collisions. Split into two classes
            # and check each class separately at this finite resolution.
            assert multiplicities == {1: 1926, 2: 45}
            singletons, doubles = multiplicities[1], multiplicities[2]
            collision = powers[43] + powers[44]
            assert len(sums) - len(set(sums)) == doubles
            assert powers[43] + powers[44] == powers[47] + powers[48]
            assert powers[43] + powers[44] == F(536870912, 129140163)
            groups = [powers[::2], powers[1::2]]
        else:
            assert multiplicities == {1: 2016}
            groups = [powers]
        gap = F(1)
        for group in groups:
            sums = sorted(a + b for a, b in combinations(group, 2))
            gap = min(gap, min(v - u for u, v in zip(sums, sums[1:])))
        assert gap > F(8 * p**3, 1 << 80)
        assert min(b - a for a, b in zip(sorted(powers), sorted(powers)[1:])) > F(
            4 * p**3, 1 << 80
        )
        gaps.append(int(gap * (1 << 48)))
    # 64 edges on two lists of 9 would force a repeated ordered neighbor pair.
    assert 64 * (64 - 9) > 9 * 9 * (9 - 1)
    shells, largest_B, depth = verify_dyadic_shells()
    return dict(
        count=count, scaled_gaps=tuple(gaps), singletons=singletons, doubles=doubles,
        collision=collision, shells=shells, largest_B=largest_B, depth=depth,
    )


def verify_rounded_trace():
    # Check the trace identities on rounded normalized powers of three.
    base = [F(3**i, 1 << ((3**i).bit_length() - 1)) for i in range(19)]
    S = sorted({int(97 * x) for x in base})
    reps = Counter(x - y for x, y in product(S, repeat=2))
    P = {u for u in reps if 2 <= reps[u] < 4}
    e3 = sum(v**3 for v in reps.values())
    trip = Counter((x - y, x - z) for x, y, z in product(S, repeat=3))
    assert sum(x * x for x in trip.values()) == e3
    tr = sum(reps[y - z] for x, y, z in product(S, repeat=3)
             if x - y in P and x - z in P)
    assert tr == sum(reps[i - j] * trip[i, j] for i, j in product(P, repeat=2))
    assert tr**2 <= e3 * sum(reps[i - j]**2 for i, j in product(P, repeat=2))
    edges = sum(reps[i] for i in P)
    assert tr * len(S)**3 >= 2 * edges**3
    mix = Counter(a + b for a, b in product(S, P))
    assert sum(c**2 for c in mix.values()) == sum(
        reps[i - j] for i, j in product(P, repeat=2)
    )
    # Second Cauchy--Schwarz estimate in the trace argument.
    weighted = sum(reps[i - j] ** 2 for i, j in product(P, repeat=2))
    assert weighted**2 <= len(P) * e3 * sum(c**2 for c in mix.values())
    return dict(count=len(S)**3, level=len(P), third_energy=e3, trace=tr)


def verify_higher_rank():
    """Sample orders below, at and above j/(j+1) for ten values of j."""
    count = 0
    for j in range(1, 11):
        endpoint = F(j, j + 1)
        step = F(1, 4 * (j + 1))
        for q in (endpoint - step, endpoint, endpoint + step):
            threshold = q / (j * (1 - q))
            assert (threshold < 1) == (q < endpoint)
            assert (threshold == 1) == (q == endpoint)
            if q < endpoint:
                alpha = (1 + threshold) / 2
                assert threshold < alpha < 1
                d = 1 + int(alpha / (1 - alpha))
                epsilon = (1 - alpha * (1 + F(1, d))) / 2
                assert d >= 2 and epsilon > 0
                assert epsilon + alpha * (1 + F(1, d)) < 1
        count += 1
    return count


def verify_rates():
    # Eliminate the level size, then the multiplicity, in the trace inequality.
    level_power = 3 - F(5, 8)
    size_power = 3 + F(5, 2)
    loss = 2 * level_power - 4
    assert (level_power, size_power, loss) == (F(19, 8), F(11, 2), F(3, 4))
    assert (level_power + loss, size_power + 3 * loss) == (F(25, 8), F(31, 4))
    additive = (size_power + 3 * loss) / (level_power + loss)
    assert additive == F(62, 25)
    eps = (F(5, 2) - additive) / 21
    alpha = F(1, 2) + eps
    assert eps == F(1, 1050) and alpha == F(263, 525)
    assert 1 + 6 * (2 - 2 * alpha) - 9 * alpha == additive
    assert 4 - 7 * alpha == F(1, 2) - 7 * eps > 0
    q_max = alpha / (1 + alpha)
    q = F(1, 3)
    d_third = (alpha - q / (1 - q)) / 16
    assert q_max == F(263, 788) and d_third == F(1, 16800)
    assert F(3, 4) * (1 + F(1, 4)) + F(1, 32) < 1
    assert F(3, 4) - F(2, 5) / (1 - F(2, 5)) == F(1, 12)

    # The square-root list, with and without the Shannon growth improvement.
    q = F(1, 4)
    quarter = tuple((F(1, 2) - (1 - beta) * q / (1 - q)) / 8 for beta in (0, F(1, 2)))
    assert quarter == (F(1, 48), F(1, 24))
    # Clear the logarithms in h_2(1/1024) <= 12/1024.
    assert 1024**1024 <= 2**12 * 1023**1023
    assert F(12, 1024) < F(1, 80)
    assert F(1, 8) + 9 * F(1, 80) < F(1, 2)

    # Exact cube-root partition sum. H_1/3 = (1/2) log2(S^3/Z).
    roots = [13, 9, 4, 3, 2, 1]
    Z = sum(i**3 for i in roots)
    L = 2
    probs = [F(i**3, Z) for i in roots]
    t = sum(probs[L:])
    assert F(sum(roots)**3, Z) >= L**2 * t
    capped = [min(t / L, v) for v in probs]
    assert sum(capped) >= t and max(capped) / sum(capped) <= F(1, L)
    # Shannon check by clearing all cell denominators in H >= log2 L.
    assert all((2 * Z * x).denominator == 1 for x in capped)
    w = [int(2 * Z * x) for x in capped]
    W = sum(w)
    prod = 1
    for a in w:
        assert a > 0
        prod *= a**a
    assert W**W >= L**W * prod
    return dict(
        count=len(roots), additive=additive, epsilon=eps, alpha=alpha, q_max=q_max,
        D_third=d_third, tail=t, quarter=quarter, ranks=verify_higher_rank(),
    )


def verify_host_transfer():
    # Exact multiplicities in the triadic averaging step, including zero frequency.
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

    # One dyadic block, two suffixes and a nonconstant trimmed law.
    Q = 64
    hist = [F(0)] * 8
    assert 3**Q * 2 < 4**Q
    for tail in [F(0), F(1, 2)]:
        weights = [F(1, 64) if a % 2 else F(1, 128) for a in range(Q)]
        weights[0] += F(1, 4)
        assert sum(weights) == 1
        w = [v if v <= F(1, 8) else F(0) for v in weights]
        # Exact Parseval in the group algebra of Qth roots. For each pair a,c
        # the sum over frequencies is Q if a=c, otherwise the vanishing full
        # sum over the orbit of a-c. Check the orbit sizes exactly.
        coeff = Counter()
        for a, c in product(range(Q), repeat=2):
            coeff[(a - c) % Q] += w[a] * w[c]
        assert coeff[0] == sum(v * v for v in w)
        assert Q * coeff[0] <= Q * F(1, 8) * sum(w)
        # Reduce the full sum of squared Fourier coefficients modulo
        # x^(Q/2) + 1, the cyclotomic polynomial for this power of two.
        spectrum_sum = [F(0)] * (Q // 2)
        for d, weight in coeff.items():
            for j in range(Q):
                sign, exponent = divmod(j * d % Q, Q // 2)
                spectrum_sum[exponent] += (-1)**sign * weight
        assert spectrum_sum == [Q * sum(v * v for v in w)] + [F(0)] * (Q // 2 - 1)
        for d in range(1, Q):
            assert Counter((j * d) % Q for j in range(Q)) == Counter(
                {v: d & -d for v in range(0, Q, d & -d)}
            )
        for b in range(Q):
            for a in range(Q):
                x = (a + tail + F(1, 2 * 4**Q)) / Q
                assert int(x * Q) == a
                hist[int(8 * ((3**b * x) % 1))] += w[a] / (2 * Q)
    assert min(hist) > F(1, 16)
    return dict(count=count, retained=sum(hist), minimum=min(hist), maximum=max(hist))


def grid_table(D, h):
    """Masses of the D cells in the atomic example, for D dividing 6^h."""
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
    # Push by T_u followed by coarsening by factor a, in a single grid.
    D = len(row) // (u * a)
    assert D * u * a == len(row)
    out = [F(0)] * D
    for j, w in enumerate(row):
        out[j // a % D] += w
    return out


def verify_nested_tables():
    count = 0
    for h in range(1, 6):
        D = 6**h
        row = grid_table(D, h)
        assert sum(row[:D // 2]) == F(3, 4)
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
            count += d
        # Check the exact grid law for two individual tail components.
        for j in (h, h + 1):
            denominator = 6**j + 1
            cells = Counter(a * D // denominator for a in range(1, denominator))
            assert len(cells) == D and set(cells.values()) == {6 ** (j - h)}
        # Moving the averaging square adds and removes h terms of mass 1/h^2.
        square = set(product(range(h), repeat=2))
        for da, db in ((1, 0), (0, 1)):
            shifted = {(a + da, b + db) for a, b in square}
            assert len(square - shifted) == len(shifted - square) == h
        # The two extremal shifts suffice because every shift is nonnegative.
        max_shift = F(6 ** (h - 1), 6 ** (4 * h))
        assert int(max_shift * D) == 0
        for j in range(1, h):
            d = 6**j + 1
            assert max_shift < F(1, d * D)
            for a in range(1, d):
                assert int((F(a, d) + max_shift) * D) == a * D // d
    return dict(
        count=count, imbalance=sum(row[:D // 2]) * 2 - 1, first=row[0], minimum=min(row),
    )


def verify_haar_grids():
    """Additional pinned trials on equal mixtures of Haar and a coprime grid."""
    edges = 0
    for k, d in ((5, 5), (7, 7), (9, 11), (12, 13)):
        m = 1 << k
        assert gcd(d, 6) == 1 and d < m
        # Unnormalized masses on the 3m intervals, total 6md.
        w = [d] * (3 * m)
        atoms = [0] * (3 * m)
        coarse = [d * 3] * m
        f = [0] * m
        for a in range(d):
            x = a * 3 * m // d
            w[x] += 3 * m
            atoms[x] += 1
            coarse[a * m // d] += 3 * m
            u = (2 * a % d) * m // d
            assert f[u] == 0
            f[u] = 1 if 2 * a < d else -1
        assert sum(f) == 1 and sum(abs(z) for z in f) == d
        assert sum(w) == 6 * m * d
        assert min(w) == d and max(coarse) == 3 * d + 3 * m
        assert [sum(w[3 * i:3 * i + 3]) for i in range(m)] == coarse
        assert [sum(w[i::m]) for i in range(m)] == coarse
        # Doubling and tripling preimages of every coarser dyadic cell.
        for j in range(k + 1):
            r = 1 << j
            for b in (1, 2, 3):
                assert sorted((a * b) % d for a in range(d)) == list(range(d))
                image = Counter(((a * b) % d) * r // d for a in range(d))
                assert image == Counter(a * r // d for a in range(d))
                assert all(count * r <= d + r for count in image.values())
        pin = F(sum(c * z for c, z in zip(coarse, f)), 6 * m * d)
        assert pin == F(1, 2 * d) + F(1, 2 * m)
        energy = 0
        for i, mass in enumerate(w):
            u = i // 3
            sign = (-1) ** (i // m)
            defect = f[u] - sign * f[i % m]
            assert not atoms[i] or defect == 0
            energy += mass * defect ** 2
            edges += 1
        e = F(energy, 6 * m * d)
        assert 0 < e <= F(2 * d, m)
        assert e / (pin * pin) <= F(8 * d**3, m)
        # The signed forecast integrates against the half pin to its imbalance.
        cond = [F(3 * m * f[u], coarse[u]) for u in range(m)]
        assert sum(c * z for c, z in zip(coarse, cond)) / (6 * m * d) == F(1, 2 * d)
    return edges, pin


def solve_spd(A, b):
    n = len(A)
    m = [list(r) + [w] for r, w in zip(A, b)]
    for i in range(n):
        # SPD ensures a positive Schur complement at every step.
        t = m[i][i]
        assert t > 0
        m[i] = [v / t for v in m[i]]
        for j in range(n):
            if j != i and m[j][i]:
                u = m[j][i]
                m[j] = [a - u * c for a, c in zip(m[j], m[i])]
    z = [r[-1] for r in m]
    assert all(sum(q * v for q, v in zip(r, z)) == w for r, w in zip(A, b))
    return z


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def verify_pinned_energies(mutate):
    count, total, prev = 0, F(0), None
    for k in range(6):
        M = 1 << k
        traffic = grid_table(3 * M, k + 1)
        b = grid_table(M, k + 1)
        actual = grid_table(6 * M, k + 1)
        halves = grid_table(2 * M, k + 1)
        A = [[F(0)] * M for _ in range(M)]
        incoming = [F(0)] * M
        signed_edges = []
        for u in range(M):
            assert sum(traffic[3 * u:3 * u + 3]) == b[u]
            for e in range(3):
                q, v = divmod(3 * u + e, M)
                sigma = (-1)**q
                w = traffic[3 * u + e]
                incoming[v] += w
                A[u][u] += w
                A[v][v] += w
                A[u][v] -= sigma * w
                A[v][u] -= sigma * w
                signed_edges.append((u, v, w, sigma))
                assert w == actual[3 * u + e] + actual[3 * M + 3 * u + e]
                count += 1
        assert incoming == b
        z = solve_spd(A, b)
        C = 1 / dot(z, b)
        f = [v * C for v in z]
        assert dot(b, f) == 1
        assert C > 0 and (prev is None or C <= prev)
        prev = C
        trial = [1 / b[0]] + [F(0)] * (M - 1)
        assert dot(b, trial) == 1
        fcast = [(halves[u] - halves[u + M]) / b[u] for u in range(M)]
        assert dot(fcast, b) == F(1, 2)

        def energy(g):
            return sum(w * (g[u] - sigma * g[v])**2 for u, v, w, sigma in signed_edges)

        def direct_energy(g):
            G = list(g) + [-v for v in g]
            return sum(w * (G[i // 3] - G[i % (2 * M)])**2
                       for i, w in enumerate(actual))

        assert C == energy(f) == direct_energy(f)
        assert energy(trial) == direct_energy(trial)
        assert C <= energy(trial) <= F(100, M * (k + 1))
        assert energy(fcast) == direct_energy(fcast)
        assert energy(fcast) == C / 4 + energy([a - v / 2 for a, v in zip(fcast, f)])
        total += energy(fcast)
        if k == 3:
            # Change just one sign while keeping all edge and vertex masses.
            j = M
            u, v, w, sigma = signed_edges[j]
            assert sigma == -1 and f[u] * f[v] != 0
            if mutate:
                signed_edges[j] = u, v, w, -sigma
            assert energy(f) == direct_energy(f), (
                "corrupted tripling carry changes pinned energy (k=3, 3u+e=8)"
            )
        if k == 2:
            certificate = C
    assert total < 8  # 8 < 8 ln 3
    grid_edges, last_pin = verify_haar_grids()
    return dict(
        count=count, C_2=certificate, numerator_bits=total.numerator.bit_length(),
        denominator_bits=total.denominator.bit_length(), grid_edges=grid_edges,
        last_pin=last_pin,
    )


def verify_reverse_decoding():
    """All 16 deterministic rules on two suffix bits and all 256 eight-bit words."""
    total = hits = 0
    per = 4 * (comb(6, 0) + comb(6, 1))
    for rule in range(16):
        records = set()
        passes = 0
        for word in product(range(2), repeat=8):
            total += 1
            errors = tuple(
                i for i in range(6)
                if word[i] != ((rule >> (2 * word[i + 1] + word[i + 2])) & 1)
            )
            state = word[-2:], errors
            assert state not in records
            records.add(state)
            decoded = list(word[-2:])
            for i in reversed(range(6)):
                prediction = (rule >> (2 * decoded[0] + decoded[1])) & 1
                decoded.insert(0, prediction ^ int(i in errors))
            assert tuple(decoded) == word
            passes += int(len(errors) <= 1)
        assert len(records) == 256 and passes == per
        hits += passes
    assert hits == per * 16
    return total, hits, per


def verify_commuting_columns():
    # A complete joint rectangle from one starting grid, including all cuts.
    B, N, m, k = 8, 40, 12, 3
    D = 2 ** (k + 1)
    signs = [(-1)**(i.bit_count()) for i in range(D)]
    assert all(signs[i] == -signs[i + D // 2] for i in range(D // 2))
    count, changes = 0, 0
    for t in range(37):
        indices = [
            [((pow(2, a, 37) * pow(3, b, 37) * t) % 37) * D // 37 for b in range(B)]
            for a in range(3 * N + 1)
        ]
        vals = [[signs[i] for i in column] for column in indices]
        for column, row in zip(indices, vals, strict=True):
            mx = max((v - row[0])**2 for v in row)
            cost = sum((u - v)**2 for u, v in zip(row, row[1:]))
            assert mx in (0, 4)
            assert mx <= cost
            # A second field with varying magnitudes tests the general bound.
            general = [signs[i] * (1 + i % (D // 2)) for i in column]
            assert max((v - general[0])**2 for v in general) <= B * sum(
                (u - v)**2 for u, v in zip(general, general[1:])
            )
            changes += mx // 4
        for n in range(N, 2 * N):
            for j in range(m - k):
                a = [n - 2 - ((3**b).bit_length() - 1) + j for b in range(B)]
                assert len(set(a)) == B and 0 <= min(a) <= max(a) <= 3 * N
                for b in range(B):
                    index = ((2 ** a[b] * 3**b * t) % 37) * D // 37
                    assert indices[a[b]][b] == index
                    assert vals[a[b]][b] == signs[index]
                    count += 1
    words, passes, per_rule = verify_reverse_decoding()
    return dict(count=count, changed=changes, words=words, passes=passes, per_rule=per_rule)


def certificates(mutate):
    return {
        "PACKET": verify_commuting_packets(),
        "TRACE": verify_rounded_trace(),
        "RATES": verify_rates(),
        "HOST": verify_host_transfer(),
        "NESTED": verify_nested_tables(),
        "PINNED": verify_pinned_energies(mutate),
        "COLUMNS": verify_commuting_columns(),
    }


def main():
    args = sys.argv[1:]
    if args not in ([], ["--mutate"]):
        print("usage: verify_certificates.py [--mutate]", file=sys.stderr)
        raise SystemExit(2)
    results = certificates(mutate=args == ["--mutate"])
    assert results == EXPECTED, results
    for name, values in results.items():
        fields = []
        for key, value in values.items():
            if isinstance(value, tuple):
                value = ",".join(map(str, value))
            fields.append(f"{key}={value}")
        print(name, *fields)
    print(f"PASS cases={len(results)}")


if __name__ == "__main__":
    main()
