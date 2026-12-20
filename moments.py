"""Check the positive sum, the fixed diagonals and the tensor flip formula."""

from fractions import Fraction as Q
from math import comb, fsum, log, pi, sqrt

from check import gram_entry, gram_vector, polynomial_list


def positive_sum(m, n, b, h, add):
    # This gives -a_mn. The two tables can hold fractions or floats.
    return add((4*i - 1) * b[m-i] * b[n-i] * h[i]**2 / (h[m+i] * h[n+i])
               for i in range(1, min(m, n) + 1)) / (4*m*n)


def compare_integrals(limit=12):
    b = [Q(comb(2*j, j), 4**j) for j in range(2*limit + 1)]
    h = [j * x for j, x in enumerate(b)]
    P = polynomial_list(limit, legendre=True)
    vectors = [gram_vector(P, m) for m in range(1, limit + 1)]
    for m, p in enumerate(vectors, start=1):
        for n, q in enumerate(vectors, start=1):
            assert positive_sum(m, n, b, h, sum) == gram_entry(p, q) > 0
    print(f"Positive sum and Gram integral agree for all {limit**2} entries.")


def fixed_diagonals():
    heights = (10, 100, 1000, 4000, 10000)
    offsets = (0, 1, 2)
    b = [1.0]
    for j in range(1, 2*max(heights) + max(offsets) + 1):
        b.append(b[-1] * ((2*j - 1) / (2*j)))
    h = [j * x for j, x in enumerate(b)]

    def residual(m, d):
        n = m + d
        return 2*pi*sqrt(m*n) * positive_sum(m, n, b, h, fsum) - log(m)

    gamma = 0.5772156649015328606

    def limit(d):
        return gamma + 5*log(2) - 2 - 2*fsum(1/(2*j - 1) for j in range(1, d + 1))

    def row(label, values):
        print(f"{label:>5}", *(f"{value:13.9f}" for value in values))

    print("-2 pi sqrt(m(m+d)) a_(m,m+d) - log m")
    print("    m", *(f"{'d='+str(d):>13}" for d in offsets))
    for m in heights:
        row(m, (residual(m, d) for d in offsets))
    row("limit", (limit(d) for d in offsets))


def tensor_check(N):
    # F interchanges the two tensor factors. Store a matrix by its rows.
    flip = [j*N + i for i in range(N) for j in range(N)]
    indices = range(N*N)
    x = Q(1, N*N - 1)
    power = [[Q(i == j) for j in indices] for i in indices]
    values = []
    for ell in range(1, 5):
        # Left multiplication by E(S tensor S) = x (N F - I).
        power = [[x * (N * power[flip[i]][j] - power[i][j]) for j in indices]
                 for i in indices]
        if ell >= 2:
            values.append(sum(power[flip[i]][i] for i in indices) / N)
    assert values == [-x, x + 2*x**2, -3*x**2 - 4*x**3]
    print(N, *values, sep="  ")


if __name__ == "__main__":
    compare_integrals()
    print()
    fixed_diagonals()
    print()
    print("Tr(F E(S tensor S)^ell) / N")
    print("N  ell=2  ell=3  ell=4")
    for N in (2, 4, 6):
        tensor_check(N)
