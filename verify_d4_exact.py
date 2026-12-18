from itertools import combinations
import time


def verify_CE_exact(d):
    D = 1 << d
    universe = list(range(1, D))
    checked = 0
    t0 = time.time()

    for a in range(1, D // 2 + 1):
        for A in combinations(universe, a):
            checked += 1

            degrees = [
                sum((x >> i) & 1 for x in A)
                for i in range(d)
            ]

            weights = []
            for y in universe:
                if all(x & y for x in A):
                    w = sum(
                        degrees[i]
                        for i in range(d)
                        if (y >> i) & 1
                    )
                    weights.append(w)

            if len(weights) < a:
                continue

            weights.sort()
            total = 0
            for b, w in enumerate(weights, start=1):
                total += w
                if b < a:
                    continue
                N = a * b
                if N <= D:
                    continue
                if pow(N, N) > (1 << (d * total)):
                    return {
                        "counterexample": True,
                        "d": d,
                        "A": A,
                        "b": b,
                        "N": N,
                        "intersection_sum": total,
                        "checked_families": checked,
                    }

        print(
            f"d={d} a={a} done, checked={checked}, elapsed={time.time()-t0:.2f}s",
            flush=True,
        )

    return {
        "counterexample": False,
        "d": d,
        "checked_families": checked,
    }


if __name__ == "__main__":
    t0 = time.time()
    result = verify_CE_exact(4)
    print(result)
    print("elapsed", time.time() - t0)
