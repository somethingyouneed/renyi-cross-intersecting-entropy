import json
import math
import sys
from fractions import Fraction
import numpy as np
from sdp_ce import entry, C
from exact_verify_cert import unpack_coeffs


def full_matrix(X, d):
    sets = list(range(1, 1 << d))
    n = len(sets)
    sizes = [bin(s).count("1") for s in sets]
    M = np.zeros((n, n), dtype=float)
    for i, A in enumerate(sets):
        a = sizes[i]
        for j in range(n):
            B = sets[j]
            b = sizes[j]
            k = (A & B).bit_count()
            M[i, j] = float(entry(X, a, b, k))
    return M, sets, sizes


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "certificates_raw.json"
    with open(path) as f:
        certs = json.load(f)
    # sample indices per d
    idxs = {0, 15, 31}
    checked = 0
    for cert in certs:
        d = cert["d"]
        if d > 8 or cert["interval_index"] not in idxs:
            continue
        idx = cert["interval_index"]
        left = Fraction(1, 5)
        right = Fraction(1) - Fraction(2, d)
        step = (right - left) / 32
        p = left + step * idx
        q = left + step * (idx + 1)
        fp = 2 ** (-d * float(1 + p) / 2)
        fq = 2 ** (-d * float(1 + q) / 2)
        slope = (fq - fp) / float(q - p)
        intercept = fp - slope * float(p)

        Mfull, sets, sizes = full_matrix(unpack_coeffs(cert["M"]), d)
        Lfull, _, _ = full_matrix(unpack_coeffs(cert["L"]), d)
        n = len(sets)
        # elementwise
        minL = Lfull.min()
        minMline = 1e9
        for i, A in enumerate(sets):
            a = sizes[i]
            for j in range(n):
                B = sets[j]
                b = sizes[j]
                k = (A & B).bit_count()
                if k >= 1:
                    x = k - 1
                    line = intercept + slope * x
                    diff = Mfull[i, j] - line
                    if diff < minMline:
                        minMline = diff
        I = np.eye(n)
        eig1 = np.linalg.eigvalsh(I - Lfull - Mfull).min()
        eig2 = np.linalg.eigvalsh(I - Lfull + Mfull).min()
        print(
            f"d={d} idx={idx} n={n} minL={minL:.3e} min(M-line)={minMline:.3e} "
            f"minEig(I-L-M)={eig1:.3e} minEig(I-L+M)={eig2:.3e}",
            flush=True,
        )
        assert minL >= -1e-7 and minMline >= -1e-7 and eig1 >= -1e-7 and eig2 >= -1e-7
        checked += 1
    print("full-matrix samples checked:", checked)


if __name__ == "__main__":
    main()
