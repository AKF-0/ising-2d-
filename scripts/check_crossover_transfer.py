"""Optional transfer-matrix check of the first order switch. Requires NumPy."""
import os
from math import log, pi, sqrt
from concurrent.futures import ProcessPoolExecutor
import argparse
from check_crossover import square, check as require, KC

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

# Common scale per site. It is held constant in all three derivatives.
P0 = log(2)/2 + 2*0.91596559417721901505/pi


def blocks(l, order=0):
    """All cyclic sectors of the spin transfer matrix, divided by exp(l*p_c)."""
    size = 1 << l
    def shift(x):
        return ((x << 1) & (size-1))+(x >> (l-1))
    d, reps = [], []
    for x in range(size):
        y, k = shift(x), 1
        while y > x:
            k += 1
            y = shift(y)
        if x == y:
            reps.append(x)
            d.append(k)
    d = np.asarray(d)
    require(sum(d)==size, 'orbits')
    s = 1-2*((np.asarray(reps)[:, None] >> np.arange(l)) & 1)
    pc = (s*np.roll(s, 1, axis=1)).sum(axis=1)
    stat = (l-s.sum(axis=1))//2
    def kernel(j):
        e = s @ np.roll(s, j, axis=1).T + .5*(pc[:, None]+pc[None, :])
        return np.exp(KC*e-l*P0)*e**order
    rows = np.asarray([kernel(j) for j in range(l)])
    # Sum over the l translations then renormalize shorter orbits.
    mats = np.fft.rfft(rows, axis=0)
    result = []
    for k, mat in enumerate(mats):
        good = (d*k)%l == 0
        fac = np.sqrt(d[good]/l)
        b = mat[good][:, good]*fac[:, None]*fac[None, :]
        require(np.max(abs(b-b.conj().T)) < 1.e-13*(1+np.max(abs(b))), 'momentum sector')
        result.append((1 if 2*k in (0, l) else 2, b, stat[good]))
    require(sum(mult*len(b) for mult, b, _ in result) == size, 'complete spectrum')
    return result


def powered(b, db, n):
    """B^n and first derivative, without assuming that B and B' commute."""
    if n == 1:
        return b, db
    a, da = powered(b, db, n//2)
    q, dq = a@a, a@da + da@a
    if n%2:
        return q@b, q@db+dq@b
    return q, dq


def trace_jets(mats, l, angle):
    out = np.zeros(3, dtype=complex)
    for (mult, b, sites), (_, db, _), (_, d2b, _) in zip(*mats):
        w = np.exp(1j*angle*sites)[None, :]
        b, db, d2b = b*w, db*w, d2b*w
        a, da = powered(b, db, l-1)
        out += mult*np.array([np.sum(a*b.T), l*np.sum(a*db.T),
                             l*np.sum(a*d2b.T+da*db.T)])
    return out


def partition_jet(l):
    v = l*l
    mats = [blocks(l, i) for i in range(3)]
    y = [trace_jets(mats, l, 2*pi*j/(v+1)) for j in range((v+1)//2+1)]
    a = np.fft.irfft(np.conj(y), n=v+1, axis=0)
    require(np.max(abs(a-a[::-1])) < 3.e-12*(2*v)**2, 'spin symmetry')
    require(min(a[:, 0])>0, 'positive weight')
    a = (a+a[::-1])/2
    # All spins positive have 2V satisfied bonds.
    require(max(abs(a[0]/a[0,0] - np.array([1.,2*v,(2*v)**2]))) < 2.e-7,
            'all plus')
    return a


def switch(l):
    a = partition_jet(l)
    s = l*l-2*np.arange(l*l+1)
    lo, hi = 0., 4.
    for _ in range(54):
        z = (lo+hi)/2
        h = z/l**(15/8)
        w = np.exp(h*s)
        prob = w*a[:, 0]
        prob /= prob.sum()
        m = prob@s
        if h*m < 1:
            lo = z
        else:
            hi = z
    require(abs(h*m-1) < 1.e-12, "matched order")
    i = np.argmin(abs(s-m))
    require(abs(s[i]-m) < 1-1.e-9, "unique k")

    def var(t):
        return (t[2]/t[0]-(t[1]/t[0])**2)/(l*l)

    ch = var(w@a)
    ds = ch-var(a[i])
    d0 = ch-var(a.sum(0))
    d2 = ch-var((s*s)@a)
    lin = 1+m/(h*(prob@((s-m)**2)))
    values = (l, z, s[i], ds/d0, ds/d2, lin)
    if l <= 7:
        require(np.allclose(values, square(l)[1], rtol=0, atol=1.e-9), "integer counts")
    return (*values, ds, d0, d2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--max-side", type=int, choices=range(3, 13), default=12)
    args = parser.parse_args()
    print("L z k left right regression Delta_S Delta_0 Delta_2")
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for l, z, k, *values in pool.map(switch, range(3, args.max_side+1)):
            print(l, f"{z:.9f}", k, *(f"{x:.8f}" for x in values), flush=True)
