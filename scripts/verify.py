"""Independent small-lattice checks and arithmetic regression tests."""
import os
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import acosh, comb, cos, log, pi, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from coefficients import divide, evaluate, load, sample, strong
from pressure import bounds, decimal, kernel, log_ball


def check_packed(nmax):
    base = 1 << (7*nmax)
    values = sample((base, nmax))
    rows = load()
    for n in range(1, nmax+1):
        value = values[n]
        digits = []
        for _ in range(n+1):
            digit = (value+base//2) % base - base//2
            digits.append(digit)
            value = divide(value-digit, base)
        if value or digits[::-1] != rows[n]:
            raise AssertionError(("packed", n))
    return sum(map(len, rows[:nmax+1]))


def add_product(out,p,q,scale=1):
    for j,x in enumerate(p):
        for k,y in enumerate(q):
            out[j+k]+=scale*x*y


def periodic(N):
    # Count subsets which contain site 0. Translation invariance gives all
    # subsets after multiplying by V/m. No boundary or strip approximation.
    L=2*N+1
    V=L**2
    neighbors=[{(i//L)*L+(i+1)%L,(i//L)*L+(i-1)%L,(i+L)%V,(i-L)%V}
               for i in range(V)]
    partition=[[1]]
    H=[[0]]
    C=[[0]]
    for m in range(1,N+1):
        r=[0]*(2*m+1)
        for tail in combinations(range(1,V),m-1):
            S=(0,)+tail
            e=sum(j in neighbors[i] for i,j in combinations(S,2))
            r[2*m-e]+=1
        partition.append([divide(V*x,m) for x in r])
        if sum(partition[m]) != comb(V,m):
            raise AssertionError(("count", m))
        h=[m*x for x in partition[m]]
        for j in range(1,m):
            add_product(h,H[j],partition[m-j],-1)
        H.append(h)
        c=[comb(2*m,m)//2]+[0]*(2*m)
        for j in range(1,m+1):
            for k,x in enumerate(H[j]):
                c[k]-=comb(2*m,m+j)*divide(x,V)
        C.append(c)
    return C


def check_periodic(nmax):
    rows = load()
    for n, poly in enumerate(periodic(nmax)[1:], 1):
        product = [0]*(2*n+1)
        add_product(product, [(-1)**j * comb(n, j) for j in range(n+1)], rows[n])
        if product != poly:
            raise AssertionError(("periodic", n))
    return nmax


def canonical(sites):
    if not sites:
        return ()
    a,b = min(sites)
    return tuple(sorted((x-a,y-b) for x,y in sites))


def local_coefficients(g, nmax):
    """k [w^k] Phi for k=0,...,nmax via the one-site conditional probability."""
    @lru_cache(None)
    def coefficient(sites, n):
        if not sites or n < len(sites):
            return int(n == 0 and not sites)
        tail = set(sites[1:])  # first point is the origin
        free = {(1,0),(0,1),(-1,0),(0,-1)} - tail
        s = 0
        for k in range(min(len(free),n-len(sites))+1):
            for added in combinations(free,k):
                new = tail.union(added)
                s += g**k*(coefficient(canonical(new),n-1)
                          -coefficient(canonical(new | {(0,0)}),n-1))
        return (1+g)**(4-len(free))*s
    out = [coefficient(((0,0),),n) for n in range(nmax+1)]
    coefficient.cache_clear()
    return out


def check_local(v):
    u = Q(1, v)
    nmax = 10
    local = local_coefficients(v-1, nmax)
    coeff = strong(load(), u, nmax)
    for k in range(1, nmax+1):
        if u**(2*k)*local[k] != coeff[k]:
            raise AssertionError(("local", v, k))
    return nmax


def torus_histogram(a,b):
    """Count periodic configurations by occupation and half boundary length."""
    edges = []
    for i in range(a*b):
        edges.append((i,i-a+1 if i%a+1 == a else i+1))
        edges.append((i,(i+a)%(a*b)))
    hist = Counter()
    for mask in range(1 << (a*b)):
        n = bin(mask).count("1")
        e = sum((mask>>i)&(mask>>j)&1 for i,j in edges)
        hist[n,2*n-e] += 1
    return hist


def check_torus(size):
    a,b = size
    hist = torus_histogram(a,b)
    count, dyadic = 0, 0
    for u in (Q(1),Q(7,8),Q(1,2),Q(1,6),Q(1,10),Q(0)):
        xi = [Q(0)]*(a*b+1)
        for (n,half),f in hist.items():
            xi[n] += f*u**half
        raw = [Q(0)]
        for k in range(1,17):
            raw.append(k*(xi[k] if k<len(xi) else Q(0))
                       -sum(raw[k-j]*xi[j] for j in range(1,min(k,len(xi)))))
        c = [t/(a*b) for t in raw]  # k c_k on this finite torus
        if u:
            local = local_coefficients(1/u-1,min(a,b)-1)
            for k in range(1,min(a,b)):
                if u**(2*k)*local[k] != c[k]:
                    raise AssertionError(("lifting",size,u,k))
        for z in (Q(0),Q(1,10),Q(1,2),Q(9,10),Q(99,100),Q(1)):
            weights = [p*z**i for i,p in enumerate(xi)]
            m = 1-2*sum(i*p for i,p in enumerate(weights))/(sum(weights)*a*b)
            approximants = [Q(0)]
            for length in range(1,17):
                part = sum(c[k]*(z**k-z**(2*length-k)) for k in range(1,length))
                ml = (1-z**(2*length)-2*part)/(1+z**length)**2
                if not (0<=ml<=m and m-ml<=m*4*z**length/(1+z**length)**2):
                    raise AssertionError(("Chebyshev",size,u,z,length))
                count += 1
                approximants.append(ml)
            prev = Q(0)
            for length in (2,4,8,16):
                new = sum((length-k)*(1+z**k)**2*z**(length-1-k)*approximants[k]
                          for k in range(1,length))/sum(z**k for k in range(length))**2
                bound = m*4*z**(length//2)/(1+z**(length//2))**2
                if not (prev<=new<=m and m-new<=bound):
                    raise AssertionError(("Fejer",size,u,z,length))
                prev = new
                dyadic += 1
    return count,dyadic


def check_interval(j):
    # A closed form for independent spins, tested against tighter log balls.
    rows = load()
    z = Q(1, j)
    target, error = log_ball((1+z)**2/z, 64)
    for interval in bounds(rows, 1, z, 26):
        if not (2*interval[0] <= target-error <= target+error <= 2*interval[1]):
            raise AssertionError(("independent spins", z))

    # Independent floating-point sanity check, not an enclosure of the integral.
    u = 1/j
    s = (1-u)/(2*sqrt(u))
    size = 4096
    ref = log(2*s)/2 + sum(acosh(s+1/s-cos(pi*(k+0.5)/size))
                            for k in range(size))/(2*size)
    for interval in bounds(rows, Q(1, j), 1, 26):
        if not interval[0] < ref < interval[1]:
            raise AssertionError(("zero field", u, ref))
    return j


def check_moments(p):
    """Test (14) against all x^j (1-x)^l with j+l <= 26."""
    u = Q(p, 1000)
    m8 = 1-16*u*u/(1-u)**4
    if m8 <= 0:
        raise ValueError("low-temperature input expected")
    rows = load()
    moments = [Q(1)]+[2*(1-u)**j*evaluate(row, u)/4**j
                      for j, row in enumerate(rows[1:], 1)]
    uniform = [Q(comb(2*j, j), 4**j) for j in range(len(rows))]
    count = 0
    while moments:
        for x, y in zip(moments, uniform):
            if not (x > 0 and y > 0 and x**8 >= m8*y**8 and x**8*m8 <= y**8):
                raise AssertionError(("moment comparison", p, count))
            count += 1
        moments = [x-y for x, y in zip(moments, moments[1:])]
        uniform = [x-y for x, y in zip(uniform, uniform[1:])]
    return count


def check_replicas(params):
    """Exact two-copy identity on one square with exp(K)=b, exp(H)=f."""
    b, f = map(Q, params)
    edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    spins = list(product((-1, 1), repeat=4))

    def weight(s, sign):
        return f**sum(s) * b**sum((1+sign*(-1)**k)*s[i]*s[j]
                                   for k, (i, j) in enumerate(edges))

    ref = sum(weight(s, 0) for s in spins)**2
    result = Q(0)
    for s, t in product(spins, repeat=2):
        mismatch = {i for i in range(4) if s[i] != t[i]}
        eligible = [(i, j) for i, j in edges
                    if i in mismatch and j in mismatch and s[i] == s[j]]
        for mask in range(1 << len(eligible)):
            labels = list(range(4))
            prob = Q(1)
            for k, (i, j) in enumerate(eligible):
                if (mask >> k) & 1:
                    labels = [labels[i] if x == labels[j] else x for x in labels]
                    prob *= 1-b**(-4)
                else:
                    prob *= b**(-4)
            for label in {labels[i] for i in mismatch}:
                total = 0
                for k, (i, j) in enumerate(edges):
                    for x, y in ((i, j), (j, i)):
                        if x in mismatch and labels[x] == label and y not in mismatch:
                            total += (-1)**k * s[y]
                prob *= 2 / (b**(2*total)+b**(-2*total))
            result += prob * weight(s, 1) * weight(t, -1)
    if result != ref:
        raise AssertionError(("two copies", params))
    return 1


def check_arithmetic():
    rows = load()
    if len(rows) != 27 or any(c <= 0 for row in rows for c in row):
        raise AssertionError("unexpected data for orders 1..26")
    for terms in (1, 4, 42):
        coeffs, error = kernel(terms)
        for j in range(21):
            t = Q(j, 20)
            if abs(evaluate(coeffs, t)-1/(1+t)**2) > error:
                raise AssertionError(("kernel", terms, t))
    for x in (Q(-1, 3), Q(0), Q(1, 7), Q(1, 8)):
        lo, hi = Q(decimal(x)), Q(decimal(x, up=True))
        if not lo <= x <= hi or hi-lo > Q(1, 10**14):
            raise AssertionError(("rounding", x))
    for u in (Q(1, 9), Q(1, 3), Q(3, 4), Q(1)):
        for z in (Q(1), Q(2, 3), Q(1, 8)):
            wide = bounds(rows, u, z, 7, terms=12)
            fine = bounds(rows, u, z, 7, terms=42)
            for (a, b), (c, d) in zip(wide, fine):
                if not a <= c <= d <= b:
                    raise AssertionError(("precision", u, z))


def main():
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        packed = pool.submit(check_packed, 16)
        torus = pool.submit(check_periodic, 4)
        arithmetic = pool.submit(check_arithmetic)
        local = list(pool.map(check_local, range(1, 22)))
        finite = list(pool.map(check_torus, [(3, 3), (3, 4), (4, 4)]))
        values = list(pool.map(check_interval, [2, 4, 10]))
        n_moments = sum(pool.map(check_moments,
                                 [1, 5, 10, 30, 50, 80, 100, 120, 140, 160, 170, 171]))
        copies = sum(pool.map(check_replicas, [(b, f) for b in (2, 3) for f in (1, 2, 3)]))
        print("Moment comparisons and two-copy identities:", n_moments, copies)
        print("Balanced digits, integer entries:", packed.result())
        print("9 by 9 torus, complete polynomial orders:", torus.result())
        print("Local recursion, exact values:", sum(local))
        print("Chebyshev and Fejer bounds on finite tori:", *map(sum, zip(*finite)))
        print("Independent-spin and Onsager checks:", len(values), "each")
        arithmetic.result()
        print("Remainder bounds and outward rounding: OK")


if __name__ == "__main__":
    main()
