import numpy as np
from scipy.linalg import eigh


def solve(n, verbose=False):
    i = np.arange(1, n)
    x = i / n

    def obj(weights):
        # optimize grid Green kernel f_ij for finite node masses M
        # L f D + D f L = 2/n I
        w = weights.sum()
        d = weights / w
        A = n * (2 * np.eye(n - 1) - np.eye(n - 1, k=1) - np.eye(n - 1, k=-1))
        v, U = eigh(A, np.diag(d), check_finite=False)
        B = U.T @ U / n
        f = U @ (2 * B / (v[:, None] + v[None, :])) @ U.T
        E = (f * (A @ f)).sum(axis=0)
        return f, E

    w = np.sqrt(x * (1 - x))
    w /= np.mean(w)
    for j in range(80):
        f, E = obj(w)
        if max(E) - min(E) < 2e-8:
            break
        w *= np.sqrt(E)
        w /= w.mean()
    w /= w.sum()
    f, E = obj(w)
    if verbose:
        print(
            n, "trial", np.trace(f) / n, "updates", j, "energy spread", max(E) - min(E)
        )
    return x, n * w, f


def witness(n):
    x, rho, v = solve(n, True)
    f = np.pad(v, 1)
    p = n * np.diff(f[:, 1:-1], axis=0) * rho
    q = p - ((np.arange(n)[:, None] < np.arange(1, n)).astype(float) - x)
    s = np.pad(q.cumsum(axis=1) / n, [(0, 0), (1, 0)])
    s = s - s[0, :][:, None]
    s = (s - s.T) / 2
    return f, s


if __name__ == "__main__":
    import json, sys

    f, s = witness(192)

    def pack(a):
        return np.rint(1.0e10 * a).astype(np.int64).tolist()

    print("Writing candidate. Numerical search status does not certify any bound.")
    with open(sys.argv[1], "w") as out:
        json.dump({"primal": pack(f), "stream": pack(s)}, out, separators=(",", ":"))
