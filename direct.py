"""Independent full-state generator tests and endpoint ODE diagnostics."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hyp2f1
from scipy.integrate import quad


def tilted(c):
    # Differentiate the simple leading eigenvalue of the tilted generator.
    n = len(c) - 2
    m = 1 << n
    Q = np.zeros((m, m))
    K = np.zeros_like(Q)
    for s in range(m):
        a = [0] + [(s >> i) & 1 for i in range(n)] + [1]
        for i, j in zip(*np.triu_indices(n + 2, 1)):
            if a[i] == a[j] or not c[i, j]:
                continue
            t = s
            if i > 0:
                t ^= 1 << (i - 1)
            if j <= n:
                t ^= 1 << (j - 1)
            Q[s, t] += c[i, j]
            Q[s, s] -= c[i, j]
            if j == n + 1:
                K[s, t] += c[i, j]
    one = np.ones(m)
    pi = np.linalg.solve(Q.T + 1, one)
    r = pi @ K @ one
    v = np.linalg.solve(Q + pi[None, :], r * one - K @ one)
    return 1 + 2 * pi @ K @ v / r


def reduced(c):
    n = len(c) - 2
    A = np.diag(c.sum(axis=0)) - c
    x = np.r_[0.0, np.linalg.solve(A[1:-1, 1:-1], c[1:-1, -1]), 1.0]
    c = c / (x @ A @ x)
    dif = (x[:, None] - x) ** 2
    base = 1 / 3 + (c * dif**2).sum() / 3
    pair = {(i, j): k for k, (i, j) in enumerate(zip(*np.triu_indices(n, 1)))}
    if not pair:
        return base, x
    L = np.zeros((len(pair), len(pair)))
    b = np.zeros(len(pair))
    for (i, j), k in pair.items():
        b[k] = c[i + 1, j + 1] * dif[i + 1, j + 1]
        for a, d in [(i, j), (j, i)]:
            for z in range(-1, n + 1):
                if z == a or z == d:
                    continue
                r = c[a + 1, z + 1]
                L[k, k] += r
                if 0 <= z < n:
                    L[k, pair[tuple(sorted((z, d)))]] -= r
    return base + 2 * b @ np.linalg.solve(L, b), x


def network_test():
    rng = np.random.default_rng(213)
    for n in range(1, 8):
        p = np.diag(np.ones(n + 1), 1)
        f, _ = reduced(p + p.T)
        assert abs(f - 1 / 3 - 1 / (3 * (n + 1))) < 1e-11
        for _ in range(12):
            c = np.triu(rng.uniform(0.1, 4, (n + 2, n + 2)), 1)
            c[0, -1] = 0
            c += c.T.copy()
            f, x = reduced(c)
            assert abs(f - tilted(c)) < 1e-10
            h = np.diff(np.sort(x))
            path = np.diag(1 / h, 1)
            pathf, _ = reduced(path + path.T)
            assert f >= pathf - 1e-9
    # A plateau of equal mean occupation, with a site tied to the empty contact.
    c = np.zeros((5, 5))
    c[0, 1:4] = 1
    c[1:3, 4] = 1
    c += c.T.copy()
    assert abs(reduced(c)[0] - tilted(c)) < 1e-10
    print("7 equal chains, 84 full generator and subdivision tests, 1 tie passed")


def endpoint():
    def ode(t, u):
        a, b, e = u
        return [
            b,
            np.sqrt(t) * (0.25 * a - t * b) / (1 + t**2.5),
            b * b + (0.5 * a - t * b) ** 2 / t if t else b * b,
        ]

    sol = solve_ivp(ode, [0, 1], [0, 1, 0], method="DOP853", rtol=5.0e-13, atol=1.0e-14)
    assert sol.success
    a, b, e = sol.y[:, -1]
    E = e / (2 * b - a / 2) ** 2

    def profile(t):
        r = t**2.5
        f = hyp2f1(0.2, 0.6, 1.4, -r)
        g = f - 2.5 * r * (3 / 35) * hyp2f1(1.2, 1.6, 2.4, -r)
        return f, g

    def integrand(t):
        f, g = profile(t)
        return g * g + t * (f / 2 - g) ** 2

    f, g = profile(1)
    other = quad(integrand, 0, 1, epsabs=1e-12, epsrel=1e-12)[0] / (2 * g - f / 2) ** 2
    assert abs(other - E) < 1.0e-10
    print("ODE and hypergeometric quadrature agree to 1e-10, E about %.9f" % E)


if __name__ == "__main__":
    network_test()
    endpoint()
