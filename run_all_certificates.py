import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import json
import time
from multiprocessing import Pool
import numpy as np


def pack_coeffs(X):
    return [[a, b, r, val] for (a, b, r), val in X.items()]


def worker(task):
    d, idx, p, q = task
    from sdp_ce import search_certificate
    t0 = time.time()
    try:
        res = search_certificate(d, p, q)
    except Exception as e:
        res = {"status": "exception", "error": repr(e), "d": d, "p": p, "q": q}
    res["interval_index"] = idx
    res["wall_time"] = time.time() - t0
    if res.get("status") in ("optimal", "optimal_inaccurate"):
        return {
            "d": d,
            "interval_index": idx,
            "p": p,
            "q": q,
            "status": res["status"],
            "slack": res["slack"],
            "time": res.get("time"),
            "M": pack_coeffs(res["M"]),
            "L": pack_coeffs(res["L"]),
        }
    return {
        "d": d,
        "interval_index": idx,
        "p": p,
        "q": q,
        "status": res.get("status"),
        "slack": res.get("slack"),
        "error": res.get("error"),
    }


def main():
    dims = [int(x) for x in sys.argv[1:]] if len(sys.argv) > 1 else list(range(4, 15))
    parts = 32
    workers = min(12, os.cpu_count() or 1)
    tasks = []
    for d in dims:
        left = 1 / 5
        right = 1 - 2 / d
        points = np.linspace(left, right, parts + 1)
        for i, (p, q) in enumerate(zip(points[:-1], points[1:])):
            tasks.append((d, i, float(p), float(q)))

    print(f"Running {len(tasks)} SDPs on {workers} workers", flush=True)
    t0 = time.time()
    results = []
    with open("certificates_raw.jsonl", "w") as logf, Pool(workers) as pool:
        for k, res in enumerate(pool.imap_unordered(worker, tasks), 1):
            results.append(res)
            logf.write(json.dumps(res) + "\n")
            logf.flush()
            s = res.get("slack")
            st = res.get("status")
            if k % 8 == 0 or st not in ("optimal", "optimal_inaccurate") or (s is not None and s <= 1e-8):
                print(
                    f"[{k}/{len(tasks)}] d={res['d']} idx={res['interval_index']} "
                    f"status={st} slack={s} elapsed={time.time()-t0:.1f}s",
                    flush=True,
                )

    results.sort(key=lambda r: (r["d"], r["interval_index"]))
    with open("certificates_raw.json", "w") as f:
        json.dump(results, f)

    print("Saved certificates_raw.json elapsed", time.time() - t0, flush=True)
    for d in dims:
        rd = [r for r in results if r["d"] == d]
        bad = [r for r in rd if r.get("status") not in ("optimal", "optimal_inaccurate") or r.get("slack", -1) <= 1e-8]
        slacks = [r.get("slack") for r in rd if r.get("slack") is not None]
        print(
            f"d={d}: total={len(rd)} min_slack={min(slacks) if slacks else None} bad={len(bad)}",
            flush=True,
        )
        for r in bad:
            print("   BAD", r, flush=True)


if __name__ == "__main__":
    main()
