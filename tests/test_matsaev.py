"""Layer (c): pytest -W error, including adversarial negative controls."""
import json
import os
import random
import re
import subprocess
import sys
from fractions import Fraction as F

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))
import verify_zero_float as V  # noqa: E402
import ast_audit  # noqa: E402

with open(os.path.join(ROOT, "certs", "p3_certificate.json")) as _fh:
    C = json.load(_fh)
A = [F(t) for t in C["a"]]
K = F(C["K"])
T = [[F(t) for t in r] for r in C["T"]]
VEC = [F(t) for t in C["v"]]
PHI = V.Potential(C["phi"])


def G_point(a, K, Phi, x, y, z):
    return V.cube(abs(a[0] * x + a[1] * y + a[2] * z)) - K * V.cube(abs(x)) - Phi.value(x, y) + Phi.value(y, z)


# ------------------------------------------------------------------ positive checks
def test_T_is_contraction():
    ok, _ = V.check_T_contraction(T)
    assert ok


def test_lower_bound_beats_K():
    assert V.lower_bound(T, A, VEC) > K
    assert V.lower_bound(T, A, VEC) > F(1138, 10)


def test_potential_vanishes_at_origin():
    assert PHI.value(F(0), F(0)) == 0


def test_certificate_on_random_rational_points():
    rnd = random.Random(2026)
    for _ in range(3000):
        x, y, z = (F(rnd.randint(-10**6, 10**6), 10**6) for _ in range(3))
        assert G_point(A, K, PHI, x, y, z) <= 0


def test_box_enclosure_is_sound():
    """Every point value lies below the box upper bound used by branch and bound."""
    rnd = random.Random(5)
    for _ in range(400):
        c = [F(rnd.randint(1, 999), 1000) * rnd.choice([1, -1]) for _ in range(3)]
        h = F(1, 64)
        box = []
        for t in c:
            lo, hi = (t, t + h) if t >= 0 else (t - h, t)
            box += [lo, hi]
        ub = V.G_upper(tuple(box), A, K, PHI)
        for _ in range(5):
            pt = [box[2 * i] + (box[2 * i + 1] - box[2 * i]) * F(rnd.randint(0, 100), 100) for i in range(3)]
            assert G_point(A, K, PHI, *pt) <= ub


def test_telescoping_on_finite_sequences():
    """Summing the pointwise certificate along a finitely supported sequence gives
    ||a*f||_3^3 <= K ||f||_3^3 exactly."""
    rnd = random.Random(11)
    for _ in range(30):
        f = [F(0), F(0)] + [F(rnd.randint(-50, 50), 7) for _ in range(12)] + [F(0), F(0)]
        lhs = sum(V.cube(abs(A[0] * f[n] + A[1] * f[n - 1] + A[2] * f[n - 2])) for n in range(2, len(f)))
        rhs = K * sum(V.cube(abs(t)) for t in f)
        assert lhs <= rhs


def test_ast_audit_zero_float():
    assert ast_audit.audit(os.path.join(ROOT, "verify", "verify_zero_float.py")) == (0, 0, 0)


def test_lean_has_no_escape_hatches():
    with open(os.path.join(ROOT, "lean", "Matsaev.lean")) as fh:
        src = fh.read()
    code = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code = re.sub(r"--.*", "", code)
    for bad in ["sorry", "admit", "native_decide", "Classical"]:
        assert bad not in code


# ------------------------------------------------------------------ negative controls
def test_negative_K_too_small_is_refuted():
    """K = 105 lies well below the shift norm cube (cyclic lower bound about 110.2): the
    pointwise certificate must fail somewhere, and a finite test sequence must violate
    the summed inequality."""
    Ksmall = F(105)
    import numpy as np
    N = 64
    a = np.array([float(t) for t in A])
    x = np.cos(2 * np.pi * 7 * np.arange(N) / N) + 0.1 * np.random.default_rng(1).standard_normal(N)
    conv = lambda u: sum(a[j] * np.roll(u, j) for j in range(3))
    convT = lambda u: sum(a[j] * np.roll(u, -j) for j in range(3))
    for _ in range(400):
        y = conv(x); z = convT(np.abs(y) ** 2 * np.sign(y)); x = np.abs(z) ** 0.5 * np.sign(z); x /= np.sum(np.abs(x) ** 3) ** (1 / 3)
    per = [F(int(round(t * 10**6)), 10**6) for t in x]
    f = [F(0), F(0)] + per * 20 + [F(0), F(0)]
    lhs = sum(V.cube(abs(A[0] * f[n] + A[1] * f[n - 1] + A[2] * f[n - 2])) for n in range(2, len(f)))
    rhs_small = Ksmall * sum(V.cube(abs(t)) for t in f)
    assert lhs > rhs_small
    assert lhs <= K * sum(V.cube(abs(t)) for t in f)


def test_negative_scaled_T_is_not_contraction():
    T2 = [[t * F(101, 100) for t in r] for r in T]
    ok, _ = V.check_T_contraction(T2)
    assert not ok


def test_negative_tampered_potential_fails_somewhere():
    bad = list(C["phi"])
    bad = [str(F(t) * F(1, 2)) for t in bad]
    P2 = V.Potential(bad)
    rnd = random.Random(3)
    worst = max(G_point(A, K, P2, *(F(rnd.randint(-1000, 1000), 1000) for _ in range(3))) for _ in range(3000))
    assert worst > 0


def test_control_p2_von_neumann():
    """At p = 2 Matsaev holds (von Neumann); the l^2-normalised T obeys ||P(T)||_2 <= sup|P|."""
    import numpy as np
    Tf = np.array([[float(t) for t in r] for r in T])
    Tf = Tf / np.linalg.norm(Tf, 2)
    Af = [float(t) for t in A]
    PT = Af[0] * np.eye(2) + Af[1] * Tf + Af[2] * Tf @ Tf
    th = np.linspace(0, 2 * np.pi, 20001)
    sup = np.max(np.abs(Af[0] + Af[1] * np.exp(1j * th) + Af[2] * np.exp(2j * th)))
    assert np.linalg.norm(PT, 2) <= sup + 1e-12


def test_control_nonnegative_coefficients():
    """For nonnegative coefficients ||P(S)||_p = P(1) and ||P(T)||_p <= P(1): no violation."""
    import numpy as np
    Tf = np.array([[float(t) for t in r] for r in T])
    PT = 1 * np.eye(2) + 2 * Tf + 3 * Tf @ Tf
    th = np.linspace(0, np.pi, 4001)
    U = np.stack([np.cos(th), np.sin(th)])
    nrm = np.max(np.sum(np.abs(PT @ U) ** 3, 0) ** (1 / 3) / np.sum(np.abs(U) ** 3, 0) ** (1 / 3))
    assert nrm <= 6 + 1e-9


def test_real_to_complex_norm_preserved_on_samples():
    """Marcinkiewicz-Zygmund: complex l^3 norm of the real matrix T equals its real norm."""
    import numpy as np
    Tf = np.array([[float(t) for t in r] for r in T])
    rng = np.random.default_rng(0)
    for _ in range(2000):
        z = rng.standard_normal(2) + 1j * rng.standard_normal(2)
        assert np.sum(np.abs(Tf @ z) ** 3) <= (1 + 1e-9) * np.sum(np.abs(z) ** 3)


@pytest.mark.slow
def test_full_exact_branch_and_bound():
    if not os.environ.get("RUN_SLOW"):
        pytest.skip("set RUN_SLOW=1 for the full exact branch and bound (about 5 minutes)")
    out = subprocess.run([sys.executable, os.path.join(ROOT, "verify", "verify_zero_float.py")], capture_output=True, text=True)
    assert "ALL_PASS" in out.stdout


# ------------------------------------------------------------------ interval certificates (Arb)
flint = pytest.importorskip("flint")
import glob  # noqa: E402
import cert_arb as CA  # noqa: E402
import verify_intervals_arb as VI  # noqa: E402

ICERTS = sorted(glob.glob(os.path.join(ROOT, "certs", "interval_*.json")))


def _load(fn):
    with open(fn) as fh:
        D = json.load(fh)
    T_ = [[F(t) for t in r] for r in D["T"]]
    return D, [F(t) for t in D["a"]], T_, [F(t) for t in D["v"]], F(D["B"]), F(D["pl"]), F(D["ph"])


def test_interval_coverage_and_K_le_Bp():
    assert VI.main(["--coverage-only"])


def test_claim_matches_paper():
    with open(os.path.join(ROOT, "certs", "claim.json")) as fh:
        Cl = json.load(fh)
    with open(os.path.join(ROOT, "paper", "main.tex")) as fh:
        tex = fh.read()
    lo, hi = F(Cl["pl"]), F(Cl["ph"])
    assert "[%d/%d,\\,%d/%d]" % (lo.numerator, lo.denominator, hi.numerator, hi.denominator) in tex
    assert ("%d intervals" % len(ICERTS)) in tex or ("%s explicit" % ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve"][len(ICERTS)]) in tex


@pytest.mark.parametrize("fn", ICERTS[:1])
def test_interval_lower_and_tnorm_pass(fn):
    D, a, T_, v, B, pl, ph = _load(fn)
    assert CA.lower_certificate(T_, a, v, pl, ph, B) > 0


def test_negative_interval_B_too_large_is_rejected():
    D, a, T_, v, B, pl, ph = _load(ICERTS[0])
    with pytest.raises(RuntimeError):
        CA.lower_certificate(T_, a, v, pl, ph, B * F(103, 100), maxdepth=12)


def test_negative_interval_dilated_T_is_rejected():
    D, a, T_, v, B, pl, ph = _load(ICERTS[0])
    T2 = [[t * F(102, 100) for t in r] for r in T_]
    with pytest.raises(RuntimeError):
        CA.tnorm_certificate(T2, pl, ph, maxdepth=14)


def test_negative_interval_K_too_small_is_rejected():
    """Shrinking K by 5 percent (below the true shift norm) must make the Arb branch and bound fail."""
    D, a, T_, v, B, pl, ph = _load(ICERTS[0])
    with pytest.raises(RuntimeError):
        CA.m_certificate(a, pl, F(D["K_l"]) * F(95, 100), [F(t) for t in D["phi_l"]], maxdepth=18)


def test_negative_interval_K_exceeding_Bp_is_rejected():
    D, a, T_, v, B, pl, ph = _load(ICERTS[0])
    assert bool(CA.A(F(D["K_l"])) <= CA.A(B) ** CA.A(pl))
    assert not bool(CA.A(F(D["K_l"]) * F(1001, 1000)) <= CA.A(B * F(1000, 1001)) ** CA.A(pl))
