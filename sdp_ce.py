import math
import time
import json
import numpy as np
import cvxpy as cp


def C(n, k):
    if k < 0 or n < k:
        return 0
    return math.comb(n, k)


def key(a, b, r):
    return (min(a, b), max(a, b), r)


def variables(d):
    return {
        (a, b, r): cp.Variable()
        for a in range(1, d + 1)
        for b in range(a, d + 1)
        for r in range(a + 1)
    }


def entry(X, a, b, k):
    return sum(
        X[key(a, b, r)] * C(k, r)
        for r in range(min(a, b) + 1)
    )


def block(X, d, j):
    indices = list(range(max(1, j), d - j + 1))
    rows = []
    for a in indices:
        row = []
        for b in indices:
            value = 0
            for r in range(j, min(a, b) + 1):
                h = (
                    C(a - j, r - j)
                    * C(d - r - j, a - r)
                    * C(b - j, r - j)
                    * C(d - r - j, b - r)
                )
                if h:
                    value += math.sqrt(h) * X[key(a, b, r)]
            row.append(value)
        rows.append(row)
    return cp.bmat(rows)


def search_certificate(d, p, q, verbose=False, solver=cp.CLARABEL):
    assert 0 <= p < q
    fp = 2.0 ** (-d * (1 + p) / 2)
    fq = 2.0 ** (-d * (1 + q) / 2)
    slope = (fq - fp) / (q - p)
    intercept = fp - slope * p

    M = variables(d)
    L = variables(d)
    slack = cp.Variable()

    constraints = []
    for a in range(1, d + 1):
        for b in range(a, d + 1):
            kmin = max(0, a + b - d)
            kmax = min(a, b)
            for k in range(kmin, kmax + 1):
                m = entry(M, a, b, k)
                ell = entry(L, a, b, k)
                constraints.append(ell >= slack)
                if k >= 1:
                    lower = intercept + slope * (k - 1)
                    constraints.append(m >= lower + slack)

    for j in range(d // 2 + 1):
        BM = block(M, d, j)
        BL = block(L, d, j)
        n = BM.shape[0]
        I = np.eye(n)
        constraints.append(I - BL - BM >> slack * I)
        constraints.append(I - BL + BM >> slack * I)

    problem = cp.Problem(cp.Maximize(slack), constraints)
    t0 = time.time()
    problem.solve(solver=solver, verbose=verbose)
    dt = time.time() - t0
    if problem.status not in ("optimal", "optimal_inaccurate"):
        return {"status": problem.status, "time": dt}
    return {
        "d": d,
        "p": p,
        "q": q,
        "slack": float(slack.value),
        "status": problem.status,
        "time": dt,
        "M": {k: float(x.value) for k, x in M.items()},
        "L": {k: float(x.value) for k, x in L.items()},
    }


if __name__ == "__main__":
    import sys
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    p = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2
    q = float(sys.argv[3]) if len(sys.argv) > 3 else 0.25
    res = search_certificate(d, p, q, verbose=False)
    print({k: v for k, v in res.items() if k not in ("M", "L")})
