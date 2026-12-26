"""Malformed matrices and well-formed but insufficient witnesses."""

import json
from copy import deepcopy
from verify import check, N


def bad(data):
    try:
        check(data)
    except ValueError:
        return
    raise RuntimeError("bad certificate accepted")


def run():
    with open("trial.json") as stream:
        trial = json.load(stream)
    tests = [None, {}, [], dict(trial, extra=1)]
    for field in ["primal", "stream"]:
        tests.append({field: trial[field]})
        for kind in [
            "shape",
            "ragged",
            "boolean",
            "float",
            "symmetry",
            "blank",
            "spike",
        ]:
            change = deepcopy(trial)
            a = change[field]
            if kind == "shape":
                a.pop()
            if kind == "ragged":
                a[3].pop()
            if kind == "boolean":
                a[0][0] = False
            if kind == "float":
                a[0][0] = 0.0
            if kind == "symmetry":
                a[3][4] += 1
            if kind == "blank":
                change[field] = [[0] * len(a) for _ in a]
            if kind == "spike":
                a[3][4] += 10**9
                a[4][3] = a[3][4] * (1 if field == "primal" else -1)
            tests.append(change)
    invalid = deepcopy(trial)
    invalid["primal"][N][N] = 1
    tests.append(invalid)
    for data in tests:
        bad(data)
    print(len(tests), "malformed or insufficient witnesses rejected")


if __name__ == "__main__":
    run()
