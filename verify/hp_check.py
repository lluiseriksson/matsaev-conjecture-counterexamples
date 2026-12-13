#!/usr/bin/env python3
"""Layer (b): independent 50-digit mpmath audit of every certificate in certs/.

For each certificate (p = 3 exact one and the interval certificates on [p_l, p_h]):
  * ||T||_p <= 1 by dense sampling + local refinement (50 digits) at several p,
  * ||P(T) v||_p / ||v||_p > B (resp. > K^(1/3) for p = 3),
  * the shift norm ||P(S)||_p is bracketed: cyclic power-method LOWER bound <= certified UPPER bound,
  * the pointwise certificate G <= 0 at random points (50 digits).
Prints HP_ALL_PASS when every check passes.
"""
import glob
import json
import os
import random
import sys
from fractions import Fraction as F

import mpmath as mp

mp.mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
CERTS = os.path.join(HERE, "..", "certs")


def q(s):
    f = F(s)
    return mp.mpf(f.numerator) / f.denominator


def pnorm_vec(w, p):
    return mp.power(sum(mp.power(abs(t), p) for t in w), 1 / p)


def mat_pnorm(M, p, n=4000):
    best, arg = mp.mpf(0), None
    for k in range(n):
        th = mp.pi * k / n
        x = [mp.cos(th), mp.sin(th)]
        val = pnorm_vec([M[0][0] * x[0] + M[0][1] * x[1], M[1][0] * x[0] + M[1][1] * x[1]], p) / pnorm_vec(x, p)
        if val > best:
            best, arg = val, th
    f = lambda th: -pnorm_vec([M[0][0] * mp.cos(th) + M[0][1] * mp.sin(th), M[1][0] * mp.cos(th) + M[1][1] * mp.sin(th)], p) / pnorm_vec([mp.cos(th), mp.sin(th)], p)
    lo, hi = arg - mp.pi / n, arg + mp.pi / n
    for _ in range(120):  # golden section
        m1, m2 = lo + (hi - lo) * mp.mpf("0.381966"), hi - (hi - lo) * mp.mpf("0.381966")
        if f(m1) < f(m2):
            hi = m2
        else:
            lo = m1
    return max(best, -f((lo + hi) / 2))


def polyT(a, T):
    T2 = [[sum(T[i][k] * T[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    return [[a[0] * (1 if i == j else 0) + a[1] * T[i][j] + a[2] * T2[i][j] for j in range(2)] for i in range(2)]


def cyclic_lower(a, p, N=64, iters=150, seeds=3):
    """Power method for the cyclic convolution on l^p(Z_N); a lower bound for ||P(S)||_p."""
    pp = p / (p - 1)
    best = mp.mpf(0)
    rnd = random.Random(7)
    for s in range(seeds):
        x = [mp.cos(2 * mp.pi * k * (s + 1) / N * 7) + mp.mpf(rnd.random()) / 10 for k in range(N)]
        for _ in range(iters):
            y = [sum(a[j] * x[(k - j) % N] for j in range(3)) for k in range(N)]
            z = [mp.sign(t) * mp.power(abs(t), p - 1) for t in y]
            u = [sum(a[j] * z[(k + j) % N] for j in range(3)) for k in range(N)]
            x = [mp.sign(t) * mp.power(abs(t), pp - 1) for t in u]
            nx = pnorm_vec(x, p)
            x = [t / nx for t in x]
        y = [sum(a[j] * x[(k - j) % N] for j in range(3)) for k in range(N)]
        best = max(best, pnorm_vec(y, p))
    return best


def Phi(phi, p, x, y):
    m = len(phi) - 1
    n = abs(x) + abs(y)
    if n == 0:
        return mp.mpf(0)
    s = mp.mpf(1) if x == 0 else mp.sign(x) * y / n
    t = (s + 1) * m / 2
    i = min(max(int(mp.floor(t)), 0), m - 1)
    w = t - i
    return mp.power(n, p) * (phi[i] * (1 - w) + phi[i + 1] * w)


def G_random(a, p, K, phi, n=3000, seed=1):
    rnd = random.Random(seed)
    worst = -mp.inf
    for _ in range(n):
        v = [mp.mpf(rnd.uniform(-1, 1)) for _ in range(3)]
        g = mp.power(abs(a[0] * v[0] + a[1] * v[1] + a[2] * v[2]), p) - K * mp.power(abs(v[0]), p) - Phi(phi, p, v[0], v[1]) + Phi(phi, p, v[1], v[2])
        worst = max(worst, g)
    return worst


def check(name, a, T, v, B, plist, K_by_p, phi_by_p):
    ok = True
    for p in plist:
        nT = mat_pnorm(T, p)
        PT = polyT(a, T)
        w = [PT[0][0] * v[0] + PT[0][1] * v[1], PT[1][0] * v[0] + PT[1][1] * v[1]]
        low = pnorm_vec(w, p) / pnorm_vec(v, p)
        r = nT <= 1 and low > B
        print(f"  {name} p={mp.nstr(p, 6)}: ||T||_p={mp.nstr(nT, 20)}  ||P(T)v||/||v||={mp.nstr(low, 20)}  B={mp.nstr(B, 12)}  {'ok' if r else 'FAIL'}")
        ok &= r
    for p, K in K_by_p.items():
        lo = cyclic_lower(a, p)
        up = mp.power(K, 1 / p)
        gw = G_random(a, p, K, phi_by_p[p])
        r = lo <= up <= B and gw <= 0
        print(f"  {name} shift norm at p={mp.nstr(p, 6)}: cyclic lower {mp.nstr(lo, 15)} <= certified upper {mp.nstr(up, 15)} <= B ; max sampled G = {mp.nstr(gw, 8)}  {'ok' if r else 'FAIL'}")
        ok &= r
    return ok


def main():
    ok = True
    with open(os.path.join(CERTS, "p3_certificate.json")) as fh:
        C = json.load(fh)
    a = [q(t) for t in C["a"]]
    T = [[q(t) for t in r] for r in C["T"]]
    v = [q(t) for t in C["v"]]
    K = q(C["K"])
    p = mp.mpf(3)
    B = mp.power(K, mp.mpf(1) / 3)
    ok &= check("p3", a, T, v, B, [p], {p: K}, {p: [q(t) for t in C["phi"]]})
    files = sorted(glob.glob(os.path.join(CERTS, "interval_*.json")))
    if "--quick" in sys.argv:
        files = files[:2]
    for fn in files:
        with open(fn) as fh:
            D = json.load(fh)
        pl, ph = q(D["pl"]), q(D["ph"])
        a = [q(t) for t in D["a"]]
        T = [[q(t) for t in r] for r in D["T"]]
        v = [q(t) for t in D["v"]]
        B = q(D["B"])
        ok &= check(os.path.basename(fn), a, T, v, B, [pl, (pl + ph) / 2, ph],
                    {pl: q(D["K_l"]), ph: q(D["K_h"])},
                    {pl: [q(t) for t in D["phi_l"]], ph: [q(t) for t in D["phi_h"]]})
    print("HP_ALL_PASS" if ok else "HP_FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
