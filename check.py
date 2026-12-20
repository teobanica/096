"""Check the finite orbit, clock and shift, and primitive power formulas."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product


def orbit_check(name, twist):
    # (a,b) denotes R^a W^b, where W=J for Q16 and W=T for D16.
    # R has order 8, W R = R^(-1) W and W^2 = R^twist.
    one, W = (0, 0), (0, 1)
    group = list(product(range(8), range(2)))

    def mul(g, h):
        a, b = g
        c, d = h
        return ((a + (-1)**b * c + twist * b * d) % 8, (b + d) % 2)

    inv = {g: next(h for h in group if mul(g, h) == one) for g in group}
    assert all(mul(inv[g], g) == one for g in group)
    assert all(mul(mul(g, h), j) == mul(g, mul(h, j))
               for g, h, j in product(group, repeat=3))

    def generates(u, v):
        seen, todo = {one}, [one]
        while todo:
            g = todo.pop()
            for h in (mul(g, u), mul(g, v)):
                if h not in seen:
                    seen.add(h)
                    todo.append(h)
        return len(seen) == len(group)

    def nielsen_orbit(j):
        start = ((j, 0), W)
        orbit, todo = {start}, [start]
        while todo:
            u, v = todo.pop()
            for pair in ((v, u), (inv[u], v), (mul(u, v), v)):
                if pair not in orbit:
                    orbit.add(pair)
                    todo.append(pair)
        return orbit

    generating_pairs = {(u, v) for u, v in product(group, repeat=2) if generates(u, v)}
    assert len(generating_pairs) == 96
    first, third = nielsen_orbit(1), nielsen_orbit(3)
    if twist == 4:
        assert first == third == generating_pairs
    else:
        assert len(first) == len(third) == 48
        assert first.isdisjoint(third) and first | third == generating_pairs

    # Coefficients in the basis (1, sqrt(2)/2) of the real quadratic field.
    # tr(R^a) = cos(a*pi/4) and tr(R^a W) = 0 for normalized trace.
    def trace(g):
        a, b = g
        if b:
            return (0, 0)
        return [(1, 0), (0, 1), (0, 0), (0, -1), (-1, 0), (0, -1),
                (0, 0), (0, 1)][a]

    for j, orbit in ((None, list(product(group, repeat=2))), (1, first), (3, third)):
        if j == 3 and first == third:
            continue
        counts = [Counter() for _ in range(4)]
        for u, v in orbit:
            c = mul(mul(u, v), mul(inv[u], inv[v]))
            for hist, g in zip(counts, (u, mul(u, u), c, mul(c, c))):
                hist[trace(g)] += 1
        averages = []
        for hist in counts:
            a = sum(r * n for (r, s), n in hist.items())
            b = sum(s * n for (r, s), n in hist.items())
            averages.append((Q(a, len(orbit)), Q(b, len(orbit))))

        sign = -1 if twist == 4 else 1
        if j is None:
            assert averages == [(0, 0), (Q(sign, 2), 0), (Q(1, 4), 0), (Q(1, 4), 0)]
            print(name, "all", len(orbit), 0, *(a for a, b in averages[1:]), sep="  ")
            continue
        u_coeff = 0 if twist == 4 else Q(2 - j, 3)
        assert averages == [(0, u_coeff), (Q(2 * sign, 3), 0), (0, 0), (-1, 0)]
        radical = {0: "0", Q(1, 3): "sqrt(2)/6", Q(-1, 3): "-sqrt(2)/6"}
        print(name, j, len(orbit), radical[averages[0][1]],
              *(a for a, b in averages[1:]), sep="  ")


def clock_check(k):
    # The first two columns of an invertible matrix over Z/4 reduce to
    # distinct nonzero vectors over Z/2. Count the phases of all these pairs.
    columns = []
    for p in product(range(4), repeat=k):
        parity = sum((x % 2) << j for j, x in enumerate(p))
        if parity:
            columns.append((p, parity))

    counts = [0] * 4
    for p, p_mod2 in columns:
        for q, q_mod2 in columns:
            if p_mod2 == q_mod2:
                continue
            omega = sum(p[j] * q[j+1] - p[j+1] * q[j]
                        for j in range(0, k-1, 2))
            counts[omega % 4] += 1
    total = sum(counts)
    assert total == (2**k - 1) * (2**k - 2) * 4**k
    # i^omega averages to zero, while i^(2 omega) is a real sign.
    assert counts[0] == counts[2] and counts[1] == counts[3]
    second = Q(counts[0] + counts[2] - counts[1] - counts[3], total)
    expected = Q(-1, 2**k - 1) if k % 2 else Q(-2, 2**k - 2)
    assert second == expected
    print(k, total, *counts, 0, second, sep="  ")


# Polynomials are lists of rational coefficients, with constant term first.
def multiply(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def polynomial_list(degree, legendre):
    # R_(n+1) = a t R_n - b R_(n-1), with R_0=1 and R_1=t.
    polys = [[Q(1)], [Q(0), Q(1)]]
    for n in range(1, degree):
        b = Q(n, n + 1) if legendre else Q(1)
        p = [Q(0)] + [(1 + b) * x for x in polys[n]]
        for j, x in enumerate(polys[n - 1]):
            p[j] -= b * x
        polys.append(p)
    return polys


def integral(p):
    return sum(Q(2, j + 1) * p[j] for j in range(0, len(p), 2))


def gram_vector(P, m):
    # Coefficients of [P_(m-1)(1-2z^2) - P_m(1-2z^2)] / (2z).
    def compose(poly):
        out = [poly[-1]]
        for x in reversed(poly[:-1]):
            out = multiply(out, [1, 0, -2])
            out[0] += x
        return out

    p = compose(P[m-1]) + [Q(0), Q(0)]
    q = compose(P[m])
    assert p[0] == q[0]
    return [(x - y) / 2 for x, y in zip(p[1:], q[1:])]


def gram_entry(p, q):
    # Integrate the product of two Gram vectors on [0,1].
    return sum(a / (j+1) for j, a in enumerate(multiply(p, q)))


def moment_check():
    P = polynomial_list(12, legendre=True)
    vectors = [gram_vector(P, m) for m in range(1, 13)]
    T = polynomial_list(24, legendre=False)
    print("m  a_m1  a_m2  a_m3  a_m4  a_m5  a_m6")
    rows = []
    for m in range(1, 13):
        density = [Q(0)] * (2 * m - 1)
        for j in range(m):
            for i, a in enumerate(multiply(P[j], P[j])):
                density[i] += Q(2 * j + 1, 2 * m) * a
        moments = [integral(multiply(density, p)) for p in T]
        assert moments[0] == 1 and not any(moments[1::2])
        row = moments[2::2]
        assert row[0] == -Q(1, 4 * m * m - 1)
        if m == 1:
            assert all(moment == -Q(1, 4*n*n - 1)
                       for n, moment in enumerate(row, start=1))
        assert all(moment == -gram_entry(vectors[m-1], v) < 0
                   for moment, v in zip(row, vectors))
        assert all(row[n-1] > row[n] for n in range(1, m))
        assert all(row[n-1] < row[n] for n in range(m, len(row)))
        rows.append(row)
        if m <= 4:
            print(m, *row[:6], sep="  ")
    assert rows == [list(column) for column in zip(*rows)]


if __name__ == "__main__":
    print("Group  j  Pairs  tr(u)  tr(u^2)  tr([u,v])  tr([u,v]^2)  (averages)")
    orbit_check("Q16", 4)
    orbit_check("D16", 0)
    print()
    print("k  Pairs  #1  #i  #-1  #-i  mean([u_1,u_2])  mean([u_1^2,u_2])")
    for k in range(2, 6):
        clock_check(k)
    print()
    moment_check()
