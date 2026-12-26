"""Rational bounds for C from two triangular interpolants, using Python integers."""

import json, sys
from math import isqrt
from fractions import Fraction

D = 10**10
N = 192
LOW = Fraction(1517, 10000)
HIGH = Fraction(152, 1000)


def need(c):
    if not c:
        raise ValueError("invalid or insufficient certificate")


def matrix(a, n, sign):
    need(type(a) is list and len(a) == n)
    need(all(type(row) is list and len(row) == n for row in a))
    need(all(type(x) is int for row in a for x in row))
    need(all(a[i][j] == sign * a[j][i] for i in range(n) for j in range(i + 1)))


def lower(f):
    matrix(f, N + 1, 1)
    need(all(x == 0 for x in f[0] + f[-1]))
    trace = sum(f[i][i] for i in range(N + 1))
    den = max(sum((a - b) ** 2 for a, b in zip(row, row[1:])) for row in f)
    need(den > 0)
    return Fraction(trace**2, N**3 * den)


def upper(s):
    m = N - 1
    matrix(s, m + 1, -1)
    ceilings = 0
    denominator = 12 * m * (2 * m * D) ** 2
    for j in range(m):
        numerator = 0
        for i in range(m):
            u = D * (i < j) + m * (s[i + 1][j + 1] - s[i + 1][j])
            v = D * (i <= j) + m * (s[i][j + 1] - s[i][j])
            for a, weight in enumerate((1, 4, 1)):
                y = (2 * j + a) * D
                numerator += weight * (
                    (2 - a) * (2 * m * u - y) ** 2 + a * (2 * m * v - y) ** 2
                )
        ceilings += 1 + isqrt(numerator * D**2 // denominator)
    return Fraction(ceilings**2, (m * D) ** 2)


def check(data):
    need(type(data) is dict and set(data) == {"primal", "stream"})
    lo = lower(data["primal"])
    need(lo > LOW)
    hi = upper(data["stream"])
    need(lo <= hi < HIGH)
    return lo, hi


if __name__ == "__main__":
    with open(sys.argv[1] if len(sys.argv) > 1 else "trial.json") as f:
        lo, hi = check(json.load(f))
    print("lower", lo)
    print("upper", hi)
    print("decimal display %.10f %.10f" % (float(lo), float(hi)))
    print("proved .1517 < C < .1520 subject to the variational proof")
