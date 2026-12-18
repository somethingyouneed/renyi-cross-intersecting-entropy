import json
import math
import sys
import time
from fractions import Fraction
from decimal import Decimal, localcontext, ROUND_FLOOR


SCALE = 10**12


def comb(n, k):
    if k < 0 or n < k:
        return 0
    return math.comb(n, k)


def key(a, b, r):
    return (min(a, b), max(a, b), r)


def lcm_list(vals):
    l = 1
    for v in vals:
        l = l * v // math.gcd(l, v)
    return l


def quantize_coeffs(X):
    return {k: int(round(v * SCALE)) for k, v in X.items()}


def unpack_coeffs(obj):
    if isinstance(obj, dict):
        return {tuple(k) if not isinstance(k, tuple) else k: v for k, v in obj.items()}
    return {(int(a), int(b), int(r)): v for a, b, r, v in obj}


def is_pd_int(A):
    """Exact Sylvester criterion via fraction-free Bareiss elimination.
    A is a symmetric integer matrix. Returns (True, None) if PD,
    (False, k) if leading principal minor k+1 is <= 0.
    """
    n = len(A)
    B = [row[:] for row in A]
    prev = 1
    for k in range(n):
        piv = B[k][k]
        if piv <= 0:
            return False, k
        if k == n - 1:
            return True, None
        for i in range(k + 1, n):
            bik = B[i][k]
            for j in range(k + 1, n):
                val = B[i][j] * piv - bik * B[k][j]
                # Exact division by prev
                B[i][j] = val // prev
        prev = piv
    return True, None


def exact_block_int(cq, d, j):
    """Return integer matrices BX = D * S_j X^{(j)} S_j for M/L coefficients
    given as integer numerators over SCALE, and W_int = D * S_j^2.
    D = SCALE * lcm_r w_r.
    """
    idx = list(range(max(1, j), d - j + 1))
    def weight(a):
        return comb(d - 2 * j, a - j)
    rs = list(range(j, d - j + 1))
    wr = [weight(r) for r in rs]
    L = lcm_list(wr)
    D = SCALE * L

    n = len(idx)
    B = [[0] * n for _ in range(n)]
    for ia, a in enumerate(idx):
        wa = weight(a)
        for ib, b in enumerate(idx):
            wb = weight(b)
            aa, bb = min(a, b), max(a, b)
            val = 0
            for r in range(j, min(a, b) + 1):
                wr_ = weight(r)
                N = wa * wb * comb(a - j, r - j) * comb(b - j, r - j)
                cnum = cq.get((aa, bb, r), 0)
                val += N * cnum * (L // wr_)
            B[ia][ib] = val
    Wdiag = [weight(a) * D for a in idx]
    return B, Wdiag


def pow2_bounds(E: Fraction, digits=30):
    """Return Fractions lo <= 2^{-E} <= hi, verified by exact integer powers."""
    num, den = E.numerator, E.denominator
    with localcontext() as ctx:
        ctx.prec = digits + 30
        val = Decimal(2) ** (-Decimal(num) / Decimal(den))
        scale = Decimal(10) ** digits
        n_floor = int((val * scale).to_integral_value(rounding=ROUND_FLOOR))

    B = 10 ** digits

    def is_lower(A):
        # A/B <= 2^{-num/den}  <=>  A^den * 2^num <= B^den
        return pow(A, den) * (1 << num) <= pow(B, den)

    def is_upper(A):
        # 2^{-num/den} <= A/B  <=>  B^den <= A^den * 2^num
        return pow(B, den) <= pow(A, den) * (1 << num)

    lo_num = n_floor
    while not is_lower(lo_num):
        lo_num -= 1
    while is_lower(lo_num + 1):
        lo_num += 1
    hi_num = n_floor + 1
    while not is_upper(hi_num):
        hi_num += 1
    while hi_num - 1 > 0 and is_upper(hi_num - 1):
        hi_num -= 1
    return Fraction(lo_num, B), Fraction(hi_num, B)


def entry_num(cq, a, b, k):
    aa, bb = min(a, b), max(a, b)
    s = 0
    for r in range(aa + 1):
        s += cq.get((aa, bb, r), 0) * comb(k, r)
    return s  # value = s / SCALE


def verify_certificate(cert):
    d = cert["d"]
    p = cert["p"]
    q = cert["q"]
    # p, q are exact Fractions passed in as strings? we convert before call
    p = Fraction(p) if not isinstance(p, Fraction) else p
    q = Fraction(q) if not isinstance(q, Fraction) else q
    M = quantize_coeffs(unpack_coeffs(cert["M"]))
    Lc = quantize_coeffs(unpack_coeffs(cert["L"]))

    # Endpoint exact rational bounds
    Ep = Fraction(d, 2) * (1 + p)
    Eq = Fraction(d, 2) * (1 + q)
    fp_lo, fp_hi = pow2_bounds(Ep)
    fq_lo, fq_hi = pow2_bounds(Eq)

    # Elementwise checks over all orbits a<=b, feasible k
    # L >= 0 everywhere; M >= secant(k-1) for k>=1.
    elem_ok = True
    elem_fail = None
    for a in range(1, d + 1):
        for b in range(a, d + 1):
            kmin = max(0, a + b - d)
            kmax = min(a, b)
            for k in range(kmin, kmax + 1):
                lval = Fraction(entry_num(Lc, a, b, k), SCALE)
                if lval < 0:
                    elem_ok = False
                    elem_fail = ("L<0", a, b, k, float(lval))
                    break
                if k >= 1:
                    x = Fraction(k - 1)
                    # exact line value = ((q-x) fp + (x-p) fq)/(q-p)
                    # compute a rational upper bound using lo/hi appropriately
                    if p <= x <= q:
                        line_hi = ((q - x) * fp_hi + (x - p) * fq_hi) / (q - p)
                    elif x < p:
                        # coeff of fp positive, coeff of fq negative
                        line_hi = ((q - x) * fp_hi + (x - p) * fq_lo) / (q - p)
                    else:  # x > q
                        # coeff of fp negative, coeff of fq positive
                        line_hi = ((q - x) * fp_lo + (x - p) * fq_hi) / (q - p)
                    mval = Fraction(entry_num(M, a, b, k), SCALE)
                    if mval < line_hi:
                        elem_ok = False
                        elem_fail = ("M<line", a, b, k, float(mval - line_hi))
                        break
            if not elem_ok:
                break
        if not elem_ok:
            break

    if not elem_ok:
        return {"ok": False, "stage": "elementwise", "detail": elem_fail}

    # PSD checks: D*(W - S L S - S M S) PD and D*(W - S L S + S M S) PD
    psd_ok = True
    psd_fail = None
    for j in range(d // 2 + 1):
        BM, Wdiag = exact_block_int(M, d, j)
        BL, _ = exact_block_int(Lc, d, j)
        n = len(Wdiag)
        for sign, label in [(-1, "minus"), (1, "plus")]:
            A = [[sign * BM[i][k] - BL[i][k] for k in range(n)] for i in range(n)]
            for i in range(n):
                A[i][i] += Wdiag[i]
            ok, idx = is_pd_int(A)
            if not ok:
                psd_ok = False
                psd_fail = (j, label, idx)
                break
        if not psd_ok:
            break
    if not psd_ok:
        return {"ok": False, "stage": "psd", "detail": psd_fail}
    return {"ok": True}


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "certificates_raw.json"
    with open(path) as f:
        certs = json.load(f)
    # Convert p,q to exact rational grid values matching intended endpoints.
    # We use the decimal strings of floats from numpy linspace.
    t0 = time.time()
    results = []
    for n, cert in enumerate(certs):
        d = cert["d"]
        # Use exact rational grid endpoints that cover [1/5, 1-2/d] with shared
        # endpoints. They differ from the float grid used by the solver by <=1e-16,
        # far below the positive slacks (~1e-4), and exact verification decides.
        idx = cert["interval_index"]
        left = Fraction(1, 5)
        right = Fraction(1) - Fraction(2, d)
        step = (right - left) / 32
        c = dict(cert)
        c["p"] = left + step * idx
        c["q"] = left + step * (idx + 1)
        res = verify_certificate(c)
        res["d"] = d
        res["interval_index"] = cert["interval_index"]
        results.append(res)
        if not res["ok"]:
            print("FAIL", res, flush=True)
        if (n + 1) % 16 == 0:
            print(f"verified {n+1}/{len(certs)} elapsed {time.time()-t0:.1f}s", flush=True)
    ok_count = sum(1 for r in results if r["ok"])
    print("TOTAL", len(results), "OK", ok_count, "FAIL", len(results) - ok_count)
    with open("exact_verification_results.json", "w") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
