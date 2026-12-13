#!/usr/bin/env python3
"""Generate paper/intervals_table.tex and paper/intervals_data.tex from certs/interval_*.json.
All numbers are printed exactly (terminating decimals or fractions)."""
import glob, json, os
from fractions import Fraction as F
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = []
for fn in glob.glob(os.path.join(ROOT, "certs", "interval_*.json")):
    with open(fn) as fh: D = json.load(fh)
    rows.append((F(D["pl"]), D))
rows.sort(key=lambda r: r[0])


def fr(s):
    f = F(s)
    return str(f.numerator) if f.denominator == 1 else r"%s\tfrac{%d}{%d}" % ("-" if f < 0 else "", abs(f.numerator), f.denominator)


def dec(s):
    """exact terminating decimal of a rational whose denominator is 2^i 5^j"""
    f = F(s); k = 0
    while (f * 10 ** k).denominator != 1:
        k += 1
        assert k < 40, s
    n = f * 10 ** k
    sgn = "-" if n < 0 else ""; n = abs(n.numerator)
    if k == 0: return sgn + str(n)
    t = str(n).rjust(k + 1, "0")
    return sgn + t[:-k] + "." + t[-k:]


out = [r"\small", r"\begin{tabular}{ccccccc}", r"\toprule",
       r"$I=[p_l,p_h]$ & $a_1$ & $a_2$ & $B$ & $K_l$ & $K_h$ & boxes \\", r"\midrule"]
for _, D in rows:
    out.append(r"$[%s,%s]$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & %d\,/\,%d\,/\,%d \\" % (
        fr(D["pl"]), fr(D["ph"]), dec(D["a"][1]), dec(D["a"][2]), dec(D["B"]), dec(D["K_l"]), dec(D["K_h"]),
        D["tnorm_boxes"], D["mboxes_l"], D["mboxes_h"]))
out += [r"\bottomrule", r"\end{tabular}"]
with open(os.path.join(ROOT, "paper", "intervals_table.tex"), "w") as fh: fh.write("\n".join(out) + "\n")

data = [r"\begin{small}", r"\begin{tabular}{ccc}", r"\toprule", r"$I$ & $T$ & $v$ \\", r"\midrule"]
for _, D in rows:
    T = D["T"]; v = D["v"]
    data.append(r"$[%s,%s]$ & $\begin{pmatrix}%s & %s\\ %s & %s\end{pmatrix}$ & $\begin{pmatrix}%s\\ %s\end{pmatrix}$ \\[8pt]" % (
        fr(D["pl"]), fr(D["ph"]), dec(T[0][0]), dec(T[0][1]), dec(T[1][0]), dec(T[1][1]), dec(v[0]), dec(v[1])))
data += [r"\bottomrule", r"\end{tabular}", r"\end{small}"]
with open(os.path.join(ROOT, "paper", "intervals_data.tex"), "w") as fh: fh.write("\n".join(data) + "\n")
print("rows", len(rows))
