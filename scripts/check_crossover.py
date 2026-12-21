"""Finite Ising squares and the critical Curie-Weiss crossover, Python 3.9+."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import comb, exp, floor, fsum, gamma, lgamma, log, sqrt

KC = log(1 + sqrt(2)) / 2


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def square_counts(l):
    """Exact counts by (down spins, disagreeing bonds), periodic in both axes."""
    v = l*l
    rows = 1 << l
    stride, bits = 2*v+1, v+1
    pop = [bin(i).count("1") for i in range(rows)]
    shift = [bits*(stride*pop[i] + pop[i ^ ((i >> 1) | ((i & 1) << (l-1)))])
             for i in range(rows)]

    def rotate(i, r):
        return ((i >> r) | (i << (l-r))) & (rows-1)

    # One base-2**bits digit per pair. Even the sum of all counts fits.
    starts = Counter(min(rotate(i, r) for r in range(l)) for i in range(rows))
    total = 0
    for top, multiplicity in starts.items():
        states = [0]*rows
        states[top] = 1 << shift[top]
        for _ in range(l-1):
            # Apply the vertical bond weight one spin at a time.
            for j in range(l):
                mask = 1 << j
                for i in range(rows):
                    if not i & mask:
                        a, b = states[i], states[i | mask]
                        states[i], states[i | mask] = a+(b << bits), b+(a << bits)
            states = [a << d for a, d in zip(states, shift)]
        total += multiplicity*sum(a << (bits*pop[i ^ top]) for i, a in enumerate(states))
    mask = (1 << bits)-1
    out = Counter()
    for down in range(v+1):
        for broken in range(stride):
            count = total & mask
            if count:
                out[down, broken] = count
                check(broken % 2 == 0, "boundary parity")
            total >>= bits
        check(sum(out[down, b] for b in range(stride)) == comb(v, down), "binomial")
    check(total == 0 and all(out[v-i, b] == n for (i, b), n in out.items()), "flip")
    if l <= 4:
        edges = [(x*l+y, ((x+1) % l)*l+y) for x in range(l) for y in range(l)]
        edges += [(x*l+y, x*l+(y+1) % l) for x in range(l) for y in range(l)]
        direct = Counter((bin(s).count("1"), sum(((s >> i) ^ (s >> j)) & 1
                         for i, j in edges)) for s in range(1 << v))
        check(out == direct, "enumeration")
    return out


def even(q):
    return 2*floor((q+1)/2)


def mean_var(weights, values):
    norm = fsum(weights)
    mu = fsum(p*x for p, x in zip(weights, values))/norm
    return mu, fsum(p*(x-mu)**2 for p, x in zip(weights, values))/norm


def square(l):
    v = l*l
    rows = [(v-2*i, 2*v-2*b, n*exp(-2*KC*b))
            for (i, b), n in square_counts(l).items()]
    s, e, w = zip(*rows)
    ans = []
    for h in (.02, .05, .10, .20, .35):
        tilted = [p*exp(h*x) for p, x in zip(w, s)]
        m, vs = mean_var(tilted, s)
        b, ve = mean_var(tilted, e)
        k = min(sorted(set(s)), key=lambda x: abs(x-m))
        q = even(h*m)
        fixed = [p if x == k else 0 for x, p in zip(s, w)]
        power = [p*(x/v)**q for x, p in zip(s, w)]
        ds = (ve-mean_var(fixed, e)[1])/v
        dq = (ve-mean_var(power, e)[1])/v
        # Independently sum the even-order probabilities and mixed moment.
        cov = fsum(p*(x-m)*(y-b) for p, x, y in zip(tilted, s, e))/fsum(tilted)
        term = list(w)
        mass = []
        mixed = []
        for j in range(0, 150, 2):
            mass.append(fsum(term))
            mixed.append(j*fsum(p*(y-b) for p, y in zip(term, e)))
            term = [p*(h*x)**2/((j+1)*(j+2)) for p, x in zip(term, s)]
        u, var = mean_var(mass, range(0, 150, 2))
        errors = [fsum(mass)/fsum(tilted)-1, u-h*m, var-(h*m+h*h*vs),
                  fsum(mixed)/fsum(mass)-h*cov]
        check(max(map(abs, errors)) < 1e-10, "order identities")
        ans.append((l, h, k, q, ds, dq, 1+m/(h*vs)))
    # At the first field-order switch hold k fixed across the two sides.
    lo, hi = 0., 4.
    for _ in range(52):
        z = (lo+hi)/2
        h = z/l**(15/8)
        tilted = [p*exp(h*x) for p, x in zip(w, s)]
        m, vs = mean_var(tilted, s)
        if h*m < 1:
            lo = z
        else:
            hi = z
    check(abs(h*m-1) < 1e-12, "square switch")
    k = min(sorted(set(s)), key=lambda x: abs(x-m))
    check(abs(k-m) < 1-1.e-9, "unique k at the first switch")
    ve = mean_var(tilted, e)[1]
    fixed = mean_var([p if x == k else 0 for p, x in zip(w, s)], e)[1]
    power = mean_var([p*x*x for p, x in zip(w, s)], e)[1]
    switch = (l, z, k, (ve-fixed)/(ve-mean_var(w, e)[1]),
              (ve-fixed)/(ve-power), 1+m/(h*vs))
    return ans, switch


def cw_limit(z):
    """Integrate exp(z*x-x**4/12) by its positive even moment series."""
    weights, x2 = [], []
    for n in range(2000):
        t = (2*n+1)/4
        w = exp(lgamma(t)-lgamma(.25)+n*(.5*log(12)+2*log(z))-lgamma(2*n+1))
        weights.append(w)
        x2.append(sqrt(12)*exp(lgamma(t+.5)-lgamma(t)))
        if n > 10 and w < 1e-21*max(weights) and w < weights[-2]:
            break
    else:
        raise ArithmeticError("series tail")
    order, var = mean_var(weights, range(0, 2*len(weights), 2))
    q = even(order)
    second = mean_var(weights, x2)[0]
    ch = (3*(1+order)-second**2)/4
    cq = (3*(1+q)-x2[q//2]**2)/4
    check(abs(var-order-(z*z*second-order**2)) < 1.e-8, "quartic identity")
    return order, q, ch, cq, ch/(ch-cq), 1+order/(var-order)


def cw_finite(n, z):
    # Recur from the middle binomial weight, retaining its logarithm.
    check(n % 2 == 0, "even volume")
    logw, xs = [0.], [0.]
    for i in range(1, n//2+1):
        logw.append(logw[-1]+log((n//2-i+1)/(n//2+i))+(4*i-2)/n)
        xs.append(2*i/n**.75)
    x = [-v for v in xs[:0:-1]]+xs
    a = logw[:0:-1]+logw
    fields = [exp(p+z*y) for p, y in zip(a, x)]
    mu, var = mean_var(fields, x)
    q = even(z*mu)
    y = [t*t/2 for t in x]
    ch = mean_var(fields, y)[1]
    cq = mean_var([exp(p)*t**q for p, t in zip(a, x)], y)[1]
    return z*mu, q, ch, cq, ch/(ch-cq), 1+mu/(z*var)


def crossover(z):
    limit = cw_limit(z)
    finite = [cw_finite(n, z) for n in (1024, 16384, 65536)]
    return z, limit, finite


def check_saddle():
    """Direct Gaussian moments at the unshifted saddle, through order 1/r."""
    k = Fraction(16, 15)
    alpha = k/2
    d = k*(k-1)

    # Moments of i times a standard normal divided by sqrt(d).
    def g(j):
        return 1 if j == 0 else -(j-1)*g(j-2)/d

    a, b, c = alpha, alpha*(alpha-1)/2, alpha*(alpha-1)*(alpha-2)/6
    u, v = d*(k-2)/6, d*(k-2)*(k-3)/24
    norm = v*g(4) + u*u*g(6)/2
    avg = b*g(2) + a*u*g(4)
    lead = a*a*g(2)
    second = ((2*a*c+b*b)*g(4) + 2*a*b*u*g(6)
              + a*a*(v*g(6)+u*u*g(8)/2) - lead*norm)
    check(-lead == 4, "fixed leading term")
    check(avg*avg-second == Fraction(49, 8), "fixed power correction")
    check(u*g(4)-g(2)/2 == Fraction(15, 32), "fixed log correction")


def first_switch():
    lo, hi = .8, 1.
    for _ in range(40):
        mid = (lo+hi)/2
        if cw_limit(mid)[0] < 1:
            lo = mid
        else:
            hi = mid
    left, right = cw_limit(lo), cw_limit(hi)
    check((left[1], right[1]) == (0, 2), "first order change")
    print(f"CW first switch {lo:.10f}, one-sided ratios {left[4]:.7f} {right[4]:.7f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--max-side", type=int, choices=range(4, 10), default=7,
                        help="last torus size, integer counting slows down above 7")
    args = parser.parse_args()
    check_saddle()
    first_switch()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        print("L H k q Delta_S Delta_Q regression_ratio")
        results = list(pool.map(square, range(3, args.max_side+1)))
        for block, _ in results:
            for row in block:
                print(*row[:4], *(f"{r:.8f}" for r in row[4:]))
        print("Square: L z_switch k left right regression")
        for _, (l, z, k, left, right, lin) in results:
            print(l, f"{z:.8f}", k, *(f"{x:.7f}" for x in (left, right, lin)))
        print("CW: z mean_order q C_H C_q actual regression | actual at N=1024,16384,65536")
        for z, limit, finite in pool.map(crossover, (.2, .8, 1., 2., 4., 8., 16.)):
            print(z, *(f"{x:.7f}" for x in limit), "|",
                  *(f"{r[4]:.7f}({r[1]})" for r in finite))
    print("PASS finite counts, order identities and quartic moment consistency")


if __name__ == "__main__":
    main()
