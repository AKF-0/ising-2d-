"""Exact checks for cut growth. Use --real to include the optional NumPy check.

Bit 0 is the uppermost site of a lower column. Series in a have integer
coefficients until the final logarithm. No physical coefficients are used
to build the kernel. NumPy is used only for an independent real-field check.
"""
import argparse
import os
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from math import comb, factorial
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from coefficients import load, strong
from cut_parity import (advance, bottom, hadamard, unpack, pop,
                        all_groups, single_check, odd_width_check)


def vertical(vec, h, v):
    out = vec[:]
    for i in range(h):
        bit = 1 << i
        for start in range(0, len(out), 2*bit):
            for k in range(start, start+bit):
                x, y = out[k], out[k+bit]
                out[k], out[k+bit] = x+y, x+v*y
    return out


def logarithm(x):
    # x' = x (log x)' with x(0) = 1.
    assert x[0] == 1
    y = [Fraction(0)]
    for i in range(1, len(x)):
        y.append(Fraction(i*x[i]-sum(j*y[j]*x[i-j] for j in range(1, i)), i))
    return y


def physical_coefficients(v, n):
    # The existing D table uses z, while this calculation uses a = z/v**2.
    raw = strong(load(), Fraction(1, v), n)
    return [0]+[Fraction(raw[k]*v**(2*k), k) for k in range(1, n+1)]


def parity_step(w):
    """Two successive two-row updates, the second on individual sectors."""
    x, y = (5, 2), (7, 3)
    dx, nx = x
    dy, ny = y
    states = range(1 << w)
    sectors = range(1 << ((w-1)//2))

    def row(f):
        # Convolution on the cut followed in Walsh coordinates.
        g = hadamard([val * nx**pop(i) * dx**(w-pop(i)) for i, val in enumerate(f)])
        for i in states:
            k = pop(i)
            d = pop((i ^ (i >> 1)) & ((1 << (w-1))-1))
            g[i] *= (dy+ny)**(w-k)*(dy-ny)**k*(dx+nx)**(w-1-d)*(dx-nx)**d
        out = hadamard(g)
        assert all(a % (1 << w) == 0 for a in out)
        return [a >> w for a in out]

    def check(f):
        new = [advance(f, w, 2, i, x, y) for i in sectors]
        assert list(map(sum, zip(*map(unpack, new)))) == row(row(unpack(f)))
        return new

    first = check(bottom(w, x, y))
    for f in first:
        check(f)
    return (1+len(first))*(1 << w)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def at(a, b, k):
    return sum(dot(a[i], b[k-i]) for i in range(k+1))


def lower(h, v, order):
    """Right vector x, dual y and the power series action (T-xy^T)/a."""
    n = 1 << h
    sites = [pop(i) for i in range(n)]
    bonds = [v**pop(i & (i >> 1)) for i in range(n)]
    x = [[1]+[0]*(n-1)]
    sx = [vertical(x[0], h, v)]
    roots = [1]
    for k in range(1, order+2):
        vec = [0]*n
        for i in range(1, n):
            if sites[i] <= k:
                vec[i] = (bonds[i]*sx[k-sites[i]][i]
                          - sum(roots[j]*x[k-j][i] for j in range(1, k)))
        x.append(vec)
        sx.append(vertical(vec, h, v))
        roots.append(sum(vec))
    den = [at(sx, x, k) for k in range(order+2)]
    y = []
    for k in range(order+2):
        y.append([sx[k][i] - sum(den[j]*y[k-j][i] for j in range(1, k+1))
                  for i in range(n)])
        assert at(y, x, k) == int(k == 0)

    def act(f):
        # Zero-extension by one order is exact because G(0)=0.
        z = f + [[0]*n]
        zt = [vertical(u, h, v) for u in z]
        yz = [at(y, z, k) for k in range(order+2)]
        tz, out = [], []
        for k in range(order+2):
            tz.append([(bonds[i]*zt[k-sites[i]][i] if k >= sites[i] else 0)
                       - sum(roots[j]*tz[k-j][i] for j in range(1, k+1))
                       for i in range(n)])
            out.append([tz[k][i] - sum(yz[j]*x[k-j][i] for j in range(k+1))
                        for i in range(n)])
        assert not any(out[0])
        return out[1:]
    return x, y, act


def kernel(h, v, kmax, dmax):
    """J[k][d] = [a^k s^d]J at c=1, and the derivative w.r.t. c."""
    x, y, act = lower(h, v, kmax)
    g = v-1
    n = 1 << h
    src = [[g*t if i & 1 else 0 for i, t in enumerate(x[k+1])]
           for k in range(kmax+1)]
    def with_d(f, factor=1):
        return [[factor*(v if i & 1 else 1)*t for i, t in enumerate(r)] for r in f]

    def combine(a, b, factor, extra=None):
        return [[t + (factor*(b[k-1][i]+(extra[k-1][i] if extra else 0))
                      if k else 0) for i, t in enumerate(row)] for k, row in enumerate(a)]

    f = act(src)
    b = with_d(f, v)
    df = db = [[0]*n for _ in range(kmax+1)]
    j = [[] for _ in range(kmax+1)]
    dj = [[] for _ in range(kmax+1)]
    for d in range(dmax+1):
        for k in range(kmax+1):
            j[k].append(at(y, b, k))
            dj[k].append(at(y, db, k))
        if d < dmax:
            p, q = act(f), act(b)
            dp, dq = act(df), act(db)
            f, b = combine(p, q, 1), with_d(combine(p, q, v))
            df, db = combine(dp, dq, 1, q), with_d(combine(dp, dq, v, q))
    return j, dj


def numerator(row, k, g):
    return [sum(comb(k+1, i)*(-g)**i*row[d-i] for i in range(min(d, k+1)+1))
            for d in range(len(row))]


def jacobi(g, kmax):
    # Half-line with c=1, including its c-derivative.
    u = [1]+[0]*kmax
    du = [0]*(kmax+1)
    def step(w):
        return [(2*g-1)*b+g*(a+c) for a, b, c in zip([0]+w, w, w[1:]+[0])]
    for _ in range(kmax+1):
        yield u[0], du[0]
        du = [a+b for a, b in zip(step(du), u)]
        du[0] += g*u[0]
        u = step(u)


def check_poles(j, dj, g):
    for k, (mk, dmk) in enumerate(jacobi(g, len(j)-1)):
        cat = sum(comb(k, 2*r)*(2*g-1)**(k-2*r)*g**(2*r)*
                  (comb(2*r, r)//(r+1)) for r in range(k//2+1))
        assert mk == cat
        for row, moment in [(j[k], mk), (dj[k], dmk)]:
            num = numerator(row, k, g)
            assert not any(num[2*k+2:])
            assert sum(Fraction(b, g**i) for i, b in enumerate(num)) == g**3*moment
    v = 1+g
    for d in range(len(j[0])):
        scale = g**(d+3)
        assert j[0][d] == scale*(v if d == 0 else 1)
        straight = v*(v*v if d == 1 else (2*v+d-2 if d > 1 else 0))
        other = (4*(g-1)+(g-2)*d)*(v if d == 0 else 1)
        assert dj[1][d] == scale*straight and j[1][d] == scale*(other+straight)
    # Differences kill every polynomial of degree below the moment index.
    for p in [len(j), len(j)+2]:
        for n, (moment, _) in enumerate(jacobi(g, len(j)-1)):
            for k in range(n+1):
                value = sum((-1)**(n-i)*comb(n, i)*Fraction(j[k][p+i], g**(p+i+3))
                            for i in range(n+1))
                assert value == (moment if k == n else 0)


def hankel_lead(g, r):
    m = [z[0] for z in jacobi(g, 2*r)]
    a = [[Fraction(m[i+j]) for j in range(r+1)] for i in range(r+1)]
    for i in range(r+1):
        assert a[i][i] == g**(2*i)
        for j in range(i+1, r+1):
            ratio = a[j][i]/a[i][i]
            a[j] = [p-ratio*q for p, q in zip(a[j], a[i])]


def mul(a, b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]


def minus(a, b):
    return [x-y for x, y in zip(a, b)]


def shift(u, k=1, fac=1):
    return [0]*k+[fac*b for b in u[:len(u)-k]] if k < len(u) else [0]*len(u)


def inv(a):
    assert a[0] == 1
    b = [1]
    for k in range(1, len(a)):
        b.append(-sum(a[i]*b[k-i] for i in range(1, k+1)))
    return b


def growth(v, n, j, dj):
    """Solve the single scalar equation after eliminating the mean density."""
    g = v-1
    one = [1]+[0]*n
    x = one[:]
    for step in range(1, n+1):
        q = minus(x, one)
        h = inv([1]+[v*t for t in q[1:]])
        f = mul(mul(x, q), h)
        fp = mul([1]+[2*t for t in q[1:]], h)
        fp = minus(fp, [v*t for t in mul(f, h)])
        r, rs, rc = [[0]*(n+1) for _ in range(3)]
        ix, power = inv(x), one
        for d in range(n-3):
            power = mul(power, ix)
            for k in range(n-3-d):
                w = shift(power, 3+d+k)
                for out, coeff in [(r, j[k][d]), (rs, (d+1)*j[k][d]),
                                   (rc, j[k][d]+dj[k][d])]:
                    for i in range(3+d+k, n+1):
                        out[i] += coeff*w[i]
        left = minus(minus(f, shift(one)), shift(r))
        slope = minus(mul(x, fp), shift(rs, fac=-1))
        residual = minus(mul(left, slope), shift(minus(f, shift(rc, fac=-1)), fac=g))
        assert not any(residual[:step])
        x[step] -= residual[step]
    return logarithm(x)


def physical_window(coeffs):
    """v=9, z=1/19. All interval endpoints are rational and rounded outward."""
    z = Fraction(1, 19)
    n = len(coeffs)-1
    phi = sum(c*(z/81)**i for i, c in enumerate(coeffs))
    radius = z**(n+1)/((n+1)*(1-z))
    lo, hi = phi-radius, phi+radius
    assert 0 < lo < hi < Fraction(1, 100)

    def exp_sum(t):
        return sum(t**i/factorial(i) for i in range(11))

    def half_log(x):
        u = (x-1)/(x+1)
        assert 0 <= u <= Fraction(1, 3)
        s = sum(u**(2*i+1)/(2*i+1) for i in range(22))
        return s, s+u**45/45/(1-u*u)

    def outward(x, y):
        scale = 10**16
        return (x*scale)//1, -((-y*scale)//1)

    base = Fraction(171, 80)
    growth_box = outward(base*exp_sum(lo),
                         base*(exp_sum(hi)+hi**11/factorial(11)/(1-hi/12)))
    x, y = half_log(Fraction(171, 128))
    b, c = half_log(Fraction(2))
    p_box = outward(lo+x+7*b, hi+y+7*c)
    return "growth and p times 1e16", growth_box, p_box


def exact_case(v):
    kmax, dmax = 7, 20
    j, dj = kernel(kmax+1, v, kmax, dmax)
    j2, dj2 = kernel(kmax+2, v, kmax, dmax)
    assert (j, dj) == (j2, dj2)
    check_poles(j, dj, v-1)
    hankel_lead(v-1, 16)
    n = kmax+4
    coeffs = growth(v, n, j, dj)
    assert coeffs == physical_coefficients(v, n)
    zeros = [[0]*(dmax+1) for _ in j]
    bare = growth(v, n, zeros, zeros)
    assert coeffs[:4] == bare[:4] and coeffs[4]-bare[4] == v*(v-1)**3
    first = growth(v, n, [j[0]]+zeros[1:], zeros)
    assert coeffs[:5] == first[:5] and coeffs[5]-first[5] == 4*v*(v-1)**3*(v-2)
    root, droot = [[row[:] for row in rows] for rows in (j, dj)]
    g = v-1
    for k, (m, dm) in enumerate(jacobi(g, kmax)):
        if k:
            for d in range(dmax+1):
                lead = g**(3+d)*comb(d, k)
                root[k][d] = lead*m
                droot[k][d] = lead*dm
    leading = growth(v, n, root, droot)
    assert leading[:6] == first[:6]
    if v == 2:
        assert coeffs[6]-leading[6] == 2
    window = physical_window(coeffs) if v == 9 else ""
    return f"v={v}, orders 1..{n}, k=0..{kmax}, d=0..{dmax}, Hankel pivots 0..16 passed. {window}"


def real_case(job):
    import numpy as np
    k, field, h = job
    v = np.exp(4*k)
    g = v-1
    a = np.exp(-2*field)/v**2
    def layer(l):
        ids = range(1 << l)
        weights = np.sqrt([a**pop(i)*v**pop(i & (i >> 1)) for i in ids])
        b = np.array([[v**pop(i & j) for i in ids] for j in ids])
        return np.linalg.eigh(weights[:, None]*b*weights[None, :])
    eig, vec = layer(h)
    eig1, vec1 = layer(h+1)
    lam = eig1[-1]/eig[-1]
    old = vec[:, -1]
    dens = sum(old[1::2]**2)
    newdens = sum(vec1[1::2, -1]**2)
    ga = (vec[:, :-1]*(eig[:-1]/eig[-1])) @ vec[:, :-1].T
    d = np.sqrt(np.tile([1., v], 1 << (h-1)))
    u = np.sqrt(a)
    b = np.block([[ga, u*ga*d[None, :]],
                  [u*d[:, None]*ga, a*v*d[:, None]*ga*d[None, :]]])
    omega = np.r_[old*0, d*old]
    xi = np.linalg.solve(np.eye(len(omega))-b/lam, b @ omega/lam)
    r = omega @ xi
    rs = r+xi @ xi
    tail = xi[len(old):]
    rc = r+tail @ tail
    f = lam*(lam-1)/(v*lam-g)
    fp = (2*lam-1-v*f)/(v*lam-g)
    err1 = abs(f-a*(1+g*dens+r))
    err2 = abs(newdens-(f+a*rc)/(lam*fp+a*rs))
    resid = (f-a*(1+r))*(lam*fp+a*rs)-a*g*(f+a*rc)
    err3 = abs(resid-a*g*(dens-newdens)*(lam*fp+a*rs))
    t = 0.46/lam
    p = np.r_[old, old*0]
    mat = np.column_stack([p, omega])
    total = b + mat @ np.array([[1., u], [u, a*v]]) @ mat.T
    proj = p @ np.linalg.solve(np.eye(len(p))-t*total, p)
    moment = omega @ np.linalg.solve(np.eye(len(p))-t*b, omega)
    err4 = abs(proj-(1-t*a*v*moment)/(1-t-t*a*(v-g*t)*moment))
    assert max(err1, err2, err3, err4) < 1e-11
    assert rs+1e-13 >= rc and rc+1e-13 >= r and r > 0
    return max(err1, err2, err3, err4), r, abs(dens-newdens)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--real", action="store_true", help="also check 20 real strips using NumPy")
    args = parser.parse_args()
    for env in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[env] = "1"
    with ProcessPoolExecutor(max_workers=4) as pool:
        print("sector components:", list(pool.map(parity_step, [4, 5, 6])), flush=True)
        tasks = [pool.submit(f) for f in (all_groups, single_check, odd_width_check)]
        for task in tasks:
            print(task.result(), flush=True)
        if args.real:
            jobs = [(k, f, l) for k, f in [(0.19, 0.32), (0.35, 0.2), (0.44, 0.03),
                                          (0.62, 0.1)] for l in range(2, 7)]
            checks = list(pool.map(real_case, jobs))
            print("real checks:", len(checks), "max residual:", max(c[0] for c in checks),
                  "range of R:", (min(c[1] for c in checks), max(c[1] for c in checks)),
                  flush=True)
        for result in pool.map(exact_case, [2, 3, 6, 9]):
            print("exact:", result, flush=True)
