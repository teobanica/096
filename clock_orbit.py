"""Enumerate the clock and shift orbits in ranks 2 and 3.

Adapted from Claude's independent check for the referee report.
All trace sums use integer real and imaginary parts.
"""

from fractions import Fraction as Q
from itertools import product


# In these ranks there is just one clock D and one shift T.
# The matrix i^c D^a T^b is stored as (c, a, b), with entries modulo 4.
one = (0, 0, 0)
D = (0, 1, 0)
T = (0, 0, 1)


def multiply(g, h):
    c, a, b = g
    f, p, q = h
    # T^b D^p = i^(-bp) D^p T^b.
    return ((c + f - b * p) % 4, (a + p) % 4, (b + q) % 4)


group = list(product(range(4), repeat=3))
mul = {g: {h: multiply(g, h) for h in group} for g in group}
inv = {g: next(h for h in group if mul[g][h] == one) for g in group}
assert all(mul[inv[g]][g] == one for g in group)
assert mul[D][T] == mul[(1, 0, 0)][mul[T][D]]


def commutator(g, h):
    return mul[mul[g][h]][mul[inv[g]][inv[h]]]


def trace(g):
    c, a, b = g
    if a or b:
        return (0, 0)
    return [(1, 0), (0, 1), (-1, 0), (0, -1)][c]


def moves(images):
    # Adjacent swaps, inversion of the first image, and right multiplication.
    a, b = images[:2]
    yield (b, a) + images[2:]
    if len(images) == 3:
        yield (a, images[2], b)
    yield (inv[a],) + images[1:]
    yield (mul[a][b],) + images[1:]


def orbit(start):
    seen = {start}
    todo = [start]
    while todo:
        for images in moves(todo.pop()):
            if images not in seen:
                seen.add(images)
                todo.append(images)
    return seen


def check(k, size, expected):
    start = (D, T) if k == 2 else (D, T, one)
    points = orbit(start)
    assert len(points) == size
    real = [0, 0, 0]
    imag = [0, 0, 0]
    for images in points:
        a, b = images[:2]
        for j, g in enumerate((a, commutator(a, b), commutator(mul[a][a], b))):
            x, y = trace(g)
            real[j] += x
            imag[j] += y
    assert imag == [0, 0, 0]
    means = [Q(x, size) for x in real]
    assert means == [0, 0, expected]
    print(k, size, *means, sep="  ")


if __name__ == "__main__":
    print("k  Orbit  mean(u_1)  mean([u_1,u_2])  mean([u_1^2,u_2])")
    check(2, 1536, -1)
    check(3, 172032, Q(-1, 7))
