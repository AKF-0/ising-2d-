"""Rational enclosures for the reduced free energy or pressure on the square lattice."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, isqrt

from coefficients import evaluate, load, strong


@lru_cache(maxsize=128)
def log_small(x, terms):
    """Ball for log(x) on [1,2], by the atanh series."""
    w = (x-1)/(x+1)
    if not 0 <= w <= Q(1, 3):
        raise ValueError("log argument outside [1,2]")
    y = w*w
    center = Q(0)
    for j in range(terms-1, -1, -1):
        center = Q(2, 2*j+1) + y*center
    return w*center, 2*w**(2*terms+1)/((2*terms+1)*(1-y))


def log_ball(x, terms):
    x = Q(x)
    if x <= 0 or terms < 1:
        raise ValueError("positive log argument and number of terms required")
    k = x.numerator.bit_length()-x.denominator.bit_length()
    reduced = x / Q(2)**k
    if reduced < 1:
        k -= 1
        reduced *= 2
    a, b = log_small(reduced, terms)
    c, d = log_small(Q(2), terms)
    return a+k*c, b+abs(k)*d


@lru_cache(maxsize=8)
def kernel(terms):
    """Polynomial in t^L for (1+t^L)^(-2), with uniform error."""
    if terms < 1:
        raise ValueError("positive number of terms required")
    coeff = [Q(0)]*terms
    for j in range(terms):
        scale = Q(4*(j+1), 9*3**j)
        for r in range(j+1):
            coeff[r] += scale * comb(j, r) * (-2)**r
    return coeff, Q(3+2*terms, 3**(terms+1))


def bounds(rows, u, z, order, terms=42):
    """Return (Chebyshev interval, moment interval) for rational inputs."""
    u, z = Q(u), Q(z)
    if not (0 < u <= 1 and 0 < z <= 1 and 1 <= order < len(rows)):
        raise ValueError("require 0 < u,z <= 1 and 1 <= order <= table length")
    length = order+1
    raw = strong(rows, u, order)
    base, base_rad = log_ball(u*z, terms)
    base, base_rad = -base/2, base_rad/2
    zl = z**length
    a, b = log_ball(1+zl, terms)
    upper, radius = base+a/length, base_rad+b/length
    weights, remainder = kernel(terms)
    powers = [Q(1)]
    for _ in range(terms-1):
        powers.append(powers[-1]*zl)
    for k in range(1, length):
        zk, zp = z**k, z**(2*length-k)
        value = sum(w * powers[r] * (zk/(k+r*length)-zp/(2*length-k+r*length))
                    for r, w in enumerate(weights))
        upper += raw[k]*value
        radius += abs(raw[k])*remainder*(zk/k-zp/(2*length-k))
    gap = 2*zl/(length*(1+zl))
    cheb = (upper-radius-gap, upper+radius)

    a, b = log_ball(1+z, terms)
    eta = z/(1+z)**2
    moment = base+a-sum(evaluate(rows[n], u)*((1-u)*eta)**n/n
                        for n in range(1, length))
    # Exact rational upper bound on 1/sqrt(order).
    scale = 10**30
    root = isqrt(scale**2 // order)
    root += int(root*root*order != scale**2)
    gap_m = (4*eta)**length * Q(root, scale)
    moments = (moment-base_rad-b-gap_m, moment+base_rad+b)
    if max(cheb[0], moments[0]) > min(cheb[1], moments[1]):
        raise ArithmeticError("inconsistent enclosures")
    return cheb, moments


def decimal(x, digits=14, up=False):
    """Fixed point; round toward -infinity or +infinity."""
    scale = 10**digits
    y = x*scale
    i = -((-y)//1) if up else y//1
    a, b = divmod(abs(i), scale)
    return f"{'-' if i < 0 else ''}{a}.{b:0{digits}d}"


def endpoints(interval):
    return decimal(interval[0]), decimal(interval[1], up=True)


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--u", type=Q, required=True, help="exp(-4K), e.g. 1/2")
    cmd.add_argument("--z", type=Q, required=True, help="exp(-2H), e.g. 1")
    cmd.add_argument("--order", type=int, default=26)
    cmd.add_argument("--quantity", choices=("pressure", "beta-f"), default="pressure",
                     help="pressure p or reduced free energy beta*f = -p")
    opt = cmd.parse_args()
    label = "beta*f" if opt.quantity == "beta-f" else "p"
    try:
        a, b = bounds(load(), opt.u, opt.z, opt.order)
    except ValueError as error:
        cmd.error(str(error))
    for name, interval in [("Chebyshev", a), ("Moments", b),
                           ("Intersection", (max(a[0], b[0]), min(a[1], b[1])))]:
        if opt.quantity == "beta-f":
            interval = (-interval[1], -interval[0])
        lo, hi = endpoints(interval)
        print(f"{name:12}  {lo} <= {label} <= {hi}")


if __name__ == "__main__":
    main()
