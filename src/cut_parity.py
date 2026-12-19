"""Exact tests of the open-cut formula (Python 3.9+, no external packages).

Each edge uses the integer numerator of (1 + x sigma sigma'), each
field the numerator of (1 + y sigma). Sectors are scaled by the common
denominator. No floating-point square roots or tolerances are used.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt


def bits(mask,n):
    return [i for i in range(n) if (mask>>i)&1]


def pf(A):
    n = len(A)
    P = [0]*(1<<n)
    P[0] = 1
    for mask in range(1,1<<n):
        if bin(mask).count("1")%2:
            continue
        a = bits(mask,n)
        i = a[0]
        P[mask] = sum((-1)**k*A[i][j]*P[mask^(1<<i)^(1<<j)]
                      for k,j in enumerate(a[1:]))
    return P


def pop(x):
    return bin(x).count("1")


def det(a):
    """Fraction-free elimination with row pivoting."""
    a = [row[:] for row in a]
    n = len(a)
    prev, sign = 1, 1
    for k in range(n-1):
        if not a[k][k]:
            j = next((s for s in range(k+1, n) if a[s][k]), None)
            if j is None:
                return 0
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j], rem = divmod(a[i][j]*pivot - a[i][k]*a[k][j], prev)
                assert not rem
        prev = pivot
    return sign*a[-1][-1]


@lru_cache(None)
def small(w):
    return (0,) + tuple(1 << i for i in range(w)) + tuple(
        (1 << i) | (1 << j) for i, j in combinations(range(w), 2))


def matrix(w, entries):
    a = [[0]*(w+1) for _ in range(w+1)]
    for i, j in combinations(range(w+1), 2):
        q = (1 << i) | ((1 << j) if j < w else 0)
        a[i][j], a[j][i] = entries[q], -entries[q]
    assert entries[0] > 0
    return entries[0], a


def overlap(left, right, x):
    """One determinant of order w+1, including the odd crossing sector."""
    f, a = left
    g, b = right
    w = len(a)-1
    n = w+1
    dx, nx = x
    d = [nx]*w+[dx]
    c = f*g*dx**2
    mat = [[c*(i == j) - d[j]*sum(a[i][k]*d[k]*b[k][j] for k in range(n))
            for j in range(n)] for i in range(n)]
    sq, rem = divmod(det(mat), (f*g)**(w-1)*dx**2)
    assert not rem
    val = isqrt(sq)
    assert val*val == sq
    return val


def unpack(boundary):
    """Only for diagnostics. Reconstruct all components from the stored pairs."""
    norm, a = boundary
    w = len(a)-1
    values = pf(a)
    out = [norm]
    for s in range(1, 1 << w):
        mask = s | ((pop(s) % 2) << w)
        value, rem = divmod(values[mask], norm**(pop(mask)//2-1))
        assert not rem
        out.append(value)
    return out


@lru_cache(None)
def local(t, tag, x, y, last):
    """Incoming horizontal mask, outgoing horizontal mask, local field parity."""
    out = [[] for _ in range(1 << t)]
    for left in range(1 << t):
        for right in range(1 if last else 1 << t):
            across = 1 if last else x[1]**pop(right)*x[0]**(t-pop(right))
            for vertical in range(t):
                d = left ^ right ^ tag ^ (3*vertical)
                n = pop(d)
                weight = across*y[1]**n*y[0]**(t-n)
                if t == 2:
                    weight *= x[vertical]
                out[left].append((right, n % 2, weight))
    return out


def band(w, t, q, beta, s, u, x, y):
    """One row or two. beta fixes the left column. Right is free."""
    dp = {(0, 0): 1}
    for i in range(w):
        tag = ((s >> i) & 1) ^ (((u >> i) & 1) << (t-1))
        step = local(t, tag, x, y, i == w-1)
        nxt = {}
        for (left, remembered), old in dp.items():
            for right, p, weight in step[left]:
                bit = 0
                if beta is not None:
                    if i == 0 and p != beta:
                        continue
                    if 0 < i < w-1:
                        if i % 2 and i == w-2:
                            if p != ((q >> ((i-1)//2)) & 1):
                                continue
                        elif i % 2:
                            bit = p
                        elif (remembered ^ p) != ((q >> (i//2-1)) & 1):
                            continue
                key = (right, bit)
                nxt[key] = nxt.get(key, 0) + old*weight
        dp = nxt
    return dp.get((0, 0), 0)


def bottom(w, x, y):
    return matrix(w, {s: band(w, 1, 0, None, s, 0, x, y) for s in small(w)})


@lru_cache(None)
def section(w, t, q, beta, s, x, y):
    return matrix(w, {u: band(w, t, q, beta, s, u, x, y) for u in small(w)})


def advance(f, w, t, q, x, y):
    return matrix(w, {s: sum(overlap(f, section(w, t, q, b, s, x, y), x)
                             for b in (0, 1)) for s in small(w)})


def hadamard(seq):
    a = seq[:]
    m = 1
    while m < len(a):
        for low in range(0, len(a), 2*m):
            for i in range(low, low+m):
                u, v = a[i], a[i+m]
                a[i], a[i+m] = u+v, u-v
        m *= 2
    return a


def subspaces(n):
    # All binary subspaces via unique row-reduced bases.
    for dim in range(n+1):
        for pivots in combinations(range(n), dim):
            free = [(i, j) for i, p in enumerate(pivots)
                    for j in range(p+1, n) if j not in pivots]
            for v in range(1 << len(free)):
                basis = [1 << p for p in pivots]
                for k, (i, j) in enumerate(free):
                    if v >> k & 1:
                        basis[i] |= 1 << j
                space = [0]
                for row in basis:
                    space += [a ^ row for a in space]
                yield n-dim, space


def even_source_weights(w, h, x, y):
    # Fourier transform of the zero-field spin Boltzmann weights.
    n = w*h
    def pad(a):
        return a | ((pop(a) % 2) << (n-1))
    bonds = [(i, i+1) for i in range(n) if i%w < w-1]
    bonds += [(i, i+w) for i in range(n-w)]
    boltz = []
    for s in range(1 << n):
        cuts = sum(((s >> i) ^ (s >> j)) & 1 for i, j in bonds)
        boltz.append((x[0]+x[1])**(len(bonds)-cuts)*(x[0]-x[1])**cuts)
    z = hadamard(boltz)
    assert all(not (v % (1 << n)) for v in z)
    fields = [pop(pad(d)) for d in range(1 << (n-1))]
    field = [y[1]**a * y[0]**(n-a) for a in fields]
    return [[a * (z[pad(d) ^ s] >> n) for d, a in enumerate(field)]
            for s in range(1 << w) if not pop(s) % 2]


def defect(g):
    # Four positions in increasing order. Even masks 0,3,5,6,9,10,12,15.
    return g[0]*g[7]-g[1]*g[6]+g[2]*g[5]-g[4]*g[3]


def all_groups():
    weights = even_source_weights(4, 2, (3, 1), (2, 1))
    counts = [[0, 0] for _ in range(8)]
    for rank, c in subspaces(7):
        g = [sum(row[d] for d in c) for row in weights]
        delta = defect(g)
        assert delta >= 0
        counts[rank][delta == 0] += 1
    assert sum(sum(a) for a in counts) == 29212
    assert counts[0][1] == 0 and counts[1][1]
    return f"4x2 all even subspaces (positive defect, zero) by rank = {counts}"


def single_check():
    weights = even_source_weights(4, 4, (5, 2), (4, 1))
    fourier = [hadamard(row) for row in weights]
    # a=0 includes no constraint, otherwise project onto a.D=0
    for a in range(1 << 15):
        g = [(row[0]+row[a])//2 for row in fourier]
        assert defect(g) > 0
    # The two prescribed cells in the left and right half of the depth.
    plaquette = (1 << 1) | (1 << 2) | (1 << 5) | (1 << 6)
    checks = (plaquette, plaquette << 8)
    g = [sum(row[u] for u in (0, *checks, checks[0] ^ checks[1]))//4 for row in fourier]
    assert defect(g) == 0
    return f"4x4 all {1<<15} cases with <=1 check have positive defect, two checks match"


def odd_width_check():
    # Every rank <= 1 measurement on even magnetic sources in a 5x2 box.
    weights = even_source_weights(5, 2, (7, 2), (3, 1))
    g = [hadamard(row) for row in weights]
    tests = []
    for subset in combinations(range(5), 4):
        tests.append([sum(1 << i for j, i in enumerate(subset) if m >> j & 1) >> 1
                      for m in range(16) if not pop(m) % 2])
    for a in range(1 << 9):
        f = [(row[0]+row[a])//2 for row in g]
        values = [defect([f[i] for i in group]) for group in tests]
        assert min(values) >= 0 and max(values) > 0
    return "5x2 all 512 cases with <=1 check fail at least one of five quartets"
