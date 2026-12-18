import json
import sys


def main():
    cert_path = "certificates_raw.json"
    exact_path = "exact_verification_results.json"
    with open(cert_path) as f:
        certs = json.load(f)
    with open(exact_path) as f:
        exact = json.load(f)
    exact_map = {(r["d"], r["interval_index"]): r for r in exact}
    print("d | intervals | min_slack | max_slack | exact_ok | exact_fail")
    for d in range(4, 15):
        cd = [c for c in certs if c["d"] == d]
        slacks = [c.get("slack") for c in cd if c.get("slack") is not None]
        oks = sum(1 for c in cd if exact_map.get((d, c["interval_index"]), {}).get("ok"))
        fails = len(cd) - oks
        print(
            f"{d} | {len(cd)} | {min(slacks):.6e} | {max(slacks):.6e} | {oks} | {fails}"
        )
    print("total certificates", len(certs), "exact ok", sum(1 for r in exact if r["ok"]))


if __name__ == "__main__":
    main()
