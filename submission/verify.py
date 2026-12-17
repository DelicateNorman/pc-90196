"""Integer determinant and rational entropy verification. No external packages."""

import json
from fractions import Fraction as F
from itertools import permutations
from math import isqrt
from pathlib import Path

D = 10**18
B = 10**12
N = range(5)
flags = [(0, 2), (2, -1), (2, 1), (0, -2), (-2, 1), (-2, -1)]
weights = [1264, 2568, 3084, 3084]
assert sum(weights) == 10000
assert set(flags) == {
    (a, b) for a in range(-2, 3) for b in range(-2, 3) if (a * a - 2 * b * b) % 5 == 2
}


def mul(u, v):
    a, b = u
    c, d = v
    return a * c - b * d, a * d + b * c


def conj(u):
    return u[0], -u[1]


def total(seq):
    s = t = 0
    for a, b in seq:
        s += a
        t += b
    return s, t


R = isqrt(5 * D * D)
w1 = ((R - D) // 4, isqrt(10 * D * D + 2 * D * R) // 4)
w2 = (-(R + D) // 4, isqrt(10 * D * D - 2 * D * R) // 4)
omega = [(D, 0), w1, w2, conj(w2), conj(w1)]


def gram(v, a, b):
    norm = sum(x * x + y * y for x, y in v)
    assert len(v) == 25 and norm > 0
    mat = [[(0, 0)] * 5 for _ in N]
    for x in N:
        for j in N:
            mat[(2 * x - j) % 5][(2 * j - 2 * x) % 5] = total(
                mul(v[5 * x + y], omega[(a * y * y + b * y * j + 2 * a * j * j) % 5])
                for y in N
            )
    A = [[total(mul(mat[i][k], conj(mat[j][k])) for k in N) for j in N] for i in N]
    return A, 5 * D * D * norm


perms = [
    (p, (-1) ** sum(p[j] < p[i] for j in N for i in range(j))) for p in permutations(N)
]


def det(A, den, c):
    # det(c den I - B A)
    T = [
        [((c * den if i == j else 0) - B * u, -B * v) for j, (u, v) in enumerate(row)]
        for i, row in enumerate(A)
    ]
    re = im = 0
    for p, sign in perms:
        w = sign, 0
        for i, j in enumerate(p):
            w = mul(w, T[i][j])
        re += w[0]
        im += w[1]
    assert im == 0
    return re


def log2range(x):
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    s = sum(2 * z**j / j for j in range(1, 20, 2))
    return s, s + 2 * z**21 / (21 * (1 - z * z))


def logbounds(x):
    x = F(x)
    assert x >= 1
    k = 0
    while x > 2:
        x /= 2
        k += 1
    return tuple(u + k * v for u, v in zip(log2range(x), log2range(F(2))))


def check(A, den, centers):
    assert len(centers) == 5
    prev = 0
    cost = 0
    for i, c in enumerate(centers):
        assert type(c) is int and prev < c - 3 and c + 3 < B
        prev = c + 3
        sign = (-1) ** i
        assert sign * det(A, den, c - 2) < 0 < sign * det(A, den, c + 2)
        cost += F(c + 3, B) * logbounds(F(B, c - 3))[1]
    return cost


data = json.loads(Path(__file__).with_name("witness.json").read_text())
assert len(data) == 4
assert all(type(x) is int for v, _ in data for pair in v for x in pair)
for j, (a, b) in enumerate(flags):
    U = sum(
        F(w, 10000) * check(*gram(v, a, b), C[j]) for w, (v, C) in zip(weights, data)
    )
    print((a, b), "weighted entropy less than", int(U * 10**9) + 1, "/ 10^9")
    assert U < (F(1121, 1000) if j == 0 else F(7955, 10000))
h = F(7955, 10000) + F(28, 1000) * (F(1121, 1000) - F(7955, 10000))
assert 2 * h < logbounds(5)[0]
print("120 eigenvalue brackets verified; 2h =", 2 * h, "< ln 5")
