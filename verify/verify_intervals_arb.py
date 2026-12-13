#!/usr/bin/env python3
"""Layer (a), second part: replay every interval certificate certs/interval_*.json with exact
rationals and Arb ball arithmetic (python-flint).  For each interval I = [pl, ph]:
  (1) ||T||_p <= 1 for all p in I,  (2) ||P(T)v||_p > B ||v||_p for all p in I,
  (3) K_l <= B^pl, K_h <= B^ph (checked in Arb) and the pointwise certificates at pl and ph.
Then ||P(S)||_p <= max(K_l^(1/pl), K_h^(1/ph)) <= B < ||P(T)||_p on I (Riesz-Thorin).
Finally checks that the intervals cover the claimed range certs/claim.json without gaps.

Usage:
  python verify_intervals_arb.py                     all intervals, all parts, coverage
  python verify_intervals_arb.py --coverage-only     K <= B^p checks and coverage only
  python verify_intervals_arb.py STEM [PART]         one certificate (STEM = file name without
                                                     .json), PART in {tl, l, h, all}
"""
import glob, json, os, sys, time
from fractions import Fraction as F
from cert_arb import A, m_certificate, tnorm_certificate, lower_certificate
HERE = os.path.dirname(os.path.abspath(__file__))
CERTS = os.path.join(HERE, "..", "certs")


def load(fn):
    with open(fn) as fh:
        D = json.load(fh)
    return D


def check_one(fn, part="all"):
    D = load(fn)
    pl, ph = F(D["pl"]), F(D["ph"]); a = [F(t) for t in D["a"]]
    T = [[F(t) for t in r] for r in D["T"]]; v = [F(t) for t in D["v"]]; B = F(D["B"])
    Kl, Kh = F(D["K_l"]), F(D["K_h"])
    t0 = time.time()
    if not (pl < ph and a[0] == 1 and B > 0):
        raise RuntimeError("malformed certificate")
    r = bool(A(Kl) <= A(B) ** A(pl)) and bool(A(Kh) <= A(B) ** A(ph))
    msg = []
    if part in ("tl", "all"):
        msg.append("tnorm=%d" % tnorm_certificate(T, pl, ph))
        msg.append("lower=%d" % lower_certificate(T, a, v, pl, ph, B))
    if part in ("l", "all"):
        msg.append("M_l=%d" % m_certificate(a, pl, Kl, [F(t) for t in D["phi_l"]]))
    if part in ("h", "all"):
        msg.append("M_h=%d" % m_certificate(a, ph, Kh, [F(t) for t in D["phi_h"]]))
    print(f"{os.path.basename(fn)}: I=[{pl},{ph}] B={B} part={part} boxes {' '.join(msg)}"
          f"  K<=B^p {'PASS' if r else 'FAIL'} ({time.time() - t0:.0f}s)", flush=True)
    return r, (pl, ph)


def coverage(ivals):
    C = load(os.path.join(CERTS, "claim.json"))
    lo, hi = F(C["pl"]), F(C["ph"])
    ivals = sorted(ivals)
    cov = bool(ivals) and ivals[0][0] <= lo and ivals[-1][1] >= hi and all(
        ivals[i][1] >= ivals[i + 1][0] for i in range(len(ivals) - 1))
    print(f"coverage of claimed range [{lo}, {hi}] by {len(ivals)} intervals:", "PASS" if cov else "FAIL")
    return cov


def main(argv):
    files = sorted(glob.glob(os.path.join(CERTS, "interval_*.json")))
    if argv and argv[0] != "--coverage-only":
        fn = os.path.join(CERTS, argv[0] + ".json")
        if fn not in files:
            raise SystemExit("unknown certificate " + argv[0])
        ok, _ = check_one(fn, argv[1] if len(argv) > 1 else "all")
        print("ARB_ALL_PASS" if ok else "ARB_FAIL")
        return ok
    ok = True; ivals = []
    for fn in files:
        if argv:  # coverage only: K <= B^p and interval endpoints
            D = load(fn); pl, ph = F(D["pl"]), F(D["ph"]); B = F(D["B"])
            r = bool(A(F(D["K_l"])) <= A(B) ** A(pl)) and bool(A(F(D["K_h"])) <= A(B) ** A(ph))
            print(f"{os.path.basename(fn)}: I=[{pl},{ph}] K<=B^p {'PASS' if r else 'FAIL'}")
            iv = (pl, ph)
        else:
            r, iv = check_one(fn)
        ok &= r; ivals.append(iv)
    ok &= coverage(ivals)
    print("ARB_ALL_PASS" if ok else "ARB_FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
