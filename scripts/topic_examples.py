"""Numerical examples for Topics 03, 05 and 06. Run from any directory.

These evaluations illustrate the formulas. They do not certify uniform errors
or the thermodynamic limits in the notes.
"""
from decimal import Decimal as D, localcontext
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from coefficients import load


def carpet(layers):
    """Four variable layers, followed by b_j = 4**j for j >= 5."""
    # Sum of j*2**(1-j) for j >= 5 equals 3/4.
    s = sum(D(b).ln() / (2**i) for i, b in enumerate(layers)) + 3*D(4).ln()/4
    c0 = (D(8)/3).ln() - 2*(1-D(-1).exp()).ln()
    return prod(layers), prod(4*(b-1) for b in layers), s, 2/(s+D(4).ln()), 2/(s-c0)


def moment(row, u):
    """Evaluate m_n and both K derivatives, with u=exp(-4K)."""
    p = d = dd = D(0)
    for coefficient in reversed(row):
        p, d, dd = u*p + coefficient, u*d + p, u*dd + 2*d
    # Include 2*((1-u)/4)**n by differentiating one factor at a time.
    x = (1-u)/4
    for _ in range(len(row)-1):
        p, d, dd = x*p, x*d - p/4, x*dd - d/2
    return 2*p, -8*u*d, 32*u*(d+u*dd)


def critical_coefficients(m1, m2):
    """Match F(0), F(1), F'(1) and F''(1) at the critical coupling."""
    catalan = D("0.91596559417721901505460351493238411077414937428167")
    pi = D("3.14159265358979323846264338327950288419716939937511")
    a = (2*catalan/pi).exp()/(2+D(2).sqrt())
    d2 = m1-2*m2+m1*m1
    powers = [D(16)/15, D(2), D(32)/15]
    values = []
    for r in powers:
        j, k = [s for s in powers if s != r]
        values.append((d2+(1-j-k)*m1+j*k*(1-a))/((r-j)*(r-k)))
    return [a] + values


def main():
    print("03  layers, side, sites, S, lower and upper k_B*T_c/J (nearest decimal)")
    for layers in ((1024, 4, 4, 4), (4, 4, 4, 1024)):
        side, sites, s, low, high = carpet(layers)
        print(layers, side, sites, f"{s:.6f} {low:.6f} {high:.6f}")

    rows = load()
    root = D(2).sqrt()
    u = 3-2*root
    print("\n05  n, -m_n'', R_n")
    for n in (6, 16, 26):
        m, d, dd = moment(rows[n], u)
        combined = -dd - (23*root*d-22*m)/15
        print(n, f"{-dd:.10f} {combined:.10f}")

    print("\n06  exponents 0, 16/15, 2, 32/15")
    coefficients = critical_coefficients(moment(rows[1], u)[0], moment(rows[2], u)[0])
    print(*(f"{c:.11f}" for c in coefficients))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 50
        main()
