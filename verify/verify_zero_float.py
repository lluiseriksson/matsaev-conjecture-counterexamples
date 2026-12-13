#!/usr/bin/env python3
"""Layer (a): exact rational verification of the p = 3 counterexample to Matsaev's conjecture.

Everything below uses fractions.Fraction and Python integers only.  The source contains no
float literals, no true-division operator and no power operator (see verify/ast_audit.py);
division is performed by operator.truediv on Fractions, cubes by repeated multiplication.

Claims verified (certs/p3_certificate.json):
  (C1) ||T||_{3 -> 3} <= 1 on real l^3_2           (exact Bernstein subdivision)
  (C2) ||P(T) v||_3^3 >= L3 * ||v||_3^3 with L3 > K (exact arithmetic)
  (C3) G(x,y,z) = |a.v|^3 - K|x|^3 - Phi(x,y) + Phi(y,z) <= 0 on R^3 (exact branch and bound)
       which by telescoping gives ||P(S)||_{l^3} <= K^(1/3).
Together with K < L3 this shows ||P(T)||_3 > ||P(S)||_3.
"""
import bisect
import json
import operator
import os
import sys
from fractions import Fraction as F
from math import comb

div = operator.truediv
HERE = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(HERE, "..", "certs", "p3_certificate.json")


def cube(x):
    return x * x * x


# ---------------------------------------------------------------- polynomials in one variable
def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(n)]


def pscale(a, c):
    return [c * x for x in a]


def signed_cube_poly(c0, c1, sign):
    lin = [sign * c0, sign * c1]
    return pmul(pmul(lin, lin), lin)


def bernstein_max(poly, l, r):
    """Max Bernstein coefficient of poly(s) on [l, r]; an upper bound for poly on [l, r]."""
    n = len(poly) - 1
    q = [F(0)] * (n + 1)
    base = [F(1)]
    lin = [l, r - l]
    for k, c in enumerate(poly):
        if k > 0:
            base = pmul(base, lin)
        q = padd(q, pscale(base, c))
    q = (q + [F(0)] * (n + 1))[: n + 1]
    return max(sum(div(F(comb(j, i)), comb(n, i)) * q[i] for i in range(j + 1)) for j in range(n + 1))


def nonpositive_on(poly, l, r, depth=0, counter=None):
    if bernstein_max(poly, l, r) <= 0:
        if counter is not None:
            counter[0] += 1
        return True
    if depth > 50:
        return False
    m = div(l + r, 2)
    return nonpositive_on(poly, l, m, depth + 1, counter) and nonpositive_on(poly, m, r, depth + 1, counter)


def check_T_contraction(T):
    """(C1): for s in [-1,1], |t11+t12 s|^3+|t21+t22 s|^3 <= 1+|s|^3 and the same with (s,1)."""
    (a, b), (c, d) = T
    cnt = [0]
    for (p0, p1, q0, q1) in [(a, b, c, d), (b, a, d, c)]:
        brk = {F(-1), F(1), F(0)}
        for (u, v) in [(p0, p1), (q0, q1)]:
            if v != 0 and -1 < div(-u, v) < 1:
                brk.add(div(-u, v))
        pts = sorted(brk)
        for l, r in zip(pts, pts[1:]):
            m = div(l + r, 2)
            s1 = 1 if p0 + p1 * m >= 0 else -1
            s2 = 1 if q0 + q1 * m >= 0 else -1
            s3 = 1 if m >= 0 else -1
            poly = padd(padd(signed_cube_poly(p0, p1, s1), signed_cube_poly(q0, q1, s2)),
                        pscale(padd([F(1)], signed_cube_poly(F(0), F(1), s3)), F(-1)))
            if not nonpositive_on(poly, l, r, 0, cnt):
                return False, cnt[0]
    return True, cnt[0]


def matmul2(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def lower_bound(T, a, v):
    """(C2): exact value of ||P(T)v||_3^3 / ||v||_3^3."""
    T2 = matmul2(T, T)
    PT = [[a[0] * (1 if i == j else 0) + a[1] * T[i][j] + a[2] * T2[i][j] for j in range(2)] for i in range(2)]
    w = [PT[0][0] * v[0] + PT[0][1] * v[1], PT[1][0] * v[0] + PT[1][1] * v[1]]
    return div(cube(abs(w[0])) + cube(abs(w[1])), cube(abs(v[0])) + cube(abs(v[1])))


# ---------------------------------------------------------------- the telescoping potential
class Potential:
    """Phi(x,y) = (|x|+|y|)^3 phi(s), s = sgn(x) y/(|x|+|y|), phi piecewise linear, phi(-1)=phi(1)."""

    def __init__(self, phi):
        self.m = len(phi) - 1
        self.nodes = [F(-1) + F(2 * k, self.m) for k in range(self.m + 1)]
        self.phi = [F(t) for t in phi]
        assert self.phi[0] == self.phi[self.m], "periodicity phi(-1) = phi(1) required"

    def at(self, s):
        i = min(max(bisect.bisect_right(self.nodes, s) - 1, 0), self.m - 1)
        w = div(s - self.nodes[i], self.nodes[i + 1] - self.nodes[i])
        return self.phi[i] * (1 - w) + self.phi[i + 1] * w

    def value(self, x, y):
        n = abs(x) + abs(y)
        if n == 0:
            return F(0)
        s = F(1) if x == 0 else (1 if x > 0 else -1) * div(y, n)
        return cube(n) * self.at(s)

    def range(self, xl, xh, yl, yh):
        """Rigorous enclosure [lo, hi] of Phi on the box (each coordinate of constant sign)."""
        ax0 = min(abs(xl), abs(xh)) if xl * xh >= 0 else F(0)
        ax1 = max(abs(xl), abs(xh))
        ay0 = min(abs(yl), abs(yh)) if yl * yh >= 0 else F(0)
        ay1 = max(abs(yl), abs(yh))
        nl, nh = cube(ax0 + ay0), cube(ax1 + ay1)
        if ax0 == 0 and ay0 == 0:
            slo, shi = F(-1), F(1)
        else:
            sx = -1 if xh <= 0 else 1
            S = [sx * div(Y, abs(X) + abs(Y)) for X in (xl, xh) for Y in (yl, yh)]
            slo, shi = min(S), max(S)
        vals = [self.at(slo), self.at(shi)]
        i = bisect.bisect_right(self.nodes, slo)
        j = bisect.bisect_left(self.nodes, shi)
        vals += self.phi[i:j]
        mn, mx = min(vals), max(vals)
        if ax0 == 0:
            mn, mx = min(mn, self.phi[self.m]), max(mx, self.phi[self.m])
        lo = nl * mn if mn >= 0 else nh * mn
        hi = nh * mx if mx >= 0 else nl * mx
        return lo, hi


def G_upper(box, a, K, Phi):
    xl, xh, yl, yh, zl, zh = box
    L = [a[0] * X + a[1] * Y + a[2] * Z for X in (xl, xh) for Y in (yl, yh) for Z in (zl, zh)]
    am = cube(max(abs(min(L)), abs(max(L))))
    xa = F(0) if xl <= 0 <= xh else min(abs(xl), abs(xh))
    clo, _ = Phi.range(xl, xh, yl, yh)
    _, dhi = Phi.range(yl, yh, zl, zh)
    return am - K * cube(xa) - clo + dhi


def initial_boxes():
    """Faces x=1, y=1, z=1 of the cube (G is even and positively homogeneous of degree 3),
    other two coordinates in [-1,0] or [0,1] (constant signs on every box)."""
    out = []
    for f in range(3):
        for u in [(-1, 0), (0, 1)]:
            for w in [(-1, 0), (0, 1)]:
                b = [None] * 3
                o = [i for i in range(3) if i != f]
                b[f] = (1, 1)
                b[o[0]] = u
                b[o[1]] = w
                out.append(tuple(F(c) for pr in b for c in pr))
    return out


def branch_and_bound(a, K, Phi, maxdepth=60):
    stack = [(b, 0) for b in initial_boxes()]
    closed = 0
    deepest = 0
    while stack:
        b, d = stack.pop()
        if G_upper(b, a, K, Phi) <= 0:
            closed += 1
            continue
        if d > maxdepth:
            return False, closed, deepest
        deepest = max(deepest, d)
        w = [b[1] - b[0], b[3] - b[2], b[5] - b[4]]
        j = w.index(max(w))
        mid = div(b[2 * j] + b[2 * j + 1], 2)
        lo = list(b)
        hi = list(b)
        lo[2 * j + 1] = mid
        hi[2 * j] = mid
        stack.append((tuple(lo), d + 1))
        stack.append((tuple(hi), d + 1))
    return True, closed, deepest


def main(quick=False):
    with open(CERT) as fh:
        C = json.load(fh)
    a = [F(t) for t in C["a"]]
    K = F(C["K"])
    T = [[F(t) for t in r] for r in C["T"]]
    v = [F(t) for t in C["v"]]
    Phi = Potential(C["phi"])
    ok = True
    r1, n1 = check_T_contraction(T)
    print(f"[C1] ||T||_3 <= 1 (exact Bernstein, {n1} pieces): {'PASS' if r1 else 'FAIL'}")
    ok &= r1
    L3 = lower_bound(T, a, v)
    r2 = L3 > K
    print(f"[C2] ||P(T)v||^3/||v||^3 = {L3.numerator}/{L3.denominator} > K = {K}: {'PASS' if r2 else 'FAIL'}")
    ok &= r2
    r0 = Phi.value(F(0), F(0)) == 0
    print(f"[C0] Phi(0,0) = 0 (telescoping endpoint condition): {'PASS' if r0 else 'FAIL'}")
    ok &= r0
    if quick:
        print("[C3] skipped (quick mode)")
    else:
        r3, nb, dp = branch_and_bound(a, K, Phi)
        print(f"[C3] G <= 0 on R^3 (exact branch and bound, {nb} boxes, depth {dp}): {'PASS' if r3 else 'FAIL'}")
        ok &= r3
    print("ALL_PASS" if ok else "SOME_FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(quick="--quick" in sys.argv) else 1)
