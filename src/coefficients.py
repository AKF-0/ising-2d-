"""Exact square-lattice coefficients. All polynomials have ascending powers."""
from concurrent.futures import ProcessPoolExecutor
from csv import reader
from math import comb, factorial
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "D.csv"


def divide(a, b):
    q, r = divmod(a, b)
    if r:
        raise ArithmeticError(f"non-exact division by {b}")
    return q


def evaluate(row, x):
    value = 0
    for c in reversed(row):
        value = value*x + c
    return value


def rectangles(v, order):
    """n [w^n] log Xi for a by b rectangles with a+b <= order+1.

    A configuration has weight w^|S| v^e(S).  One base-2^bits digit for
    each activity degree, including the constant. At most two forward
    bonds per occupied site even partway through a column update.
    """
    if order < 1 or not isinstance(v, int) or v < 1:
        raise ValueError("positive integer v and order required")
    area = (order+1)**2 // 4
    bits = max((comb(area, k) * v**(2*k)).bit_length()
               for k in range(min(area, order)+1))
    digit = (1 << bits)-1
    mask = (1 << (bits*(order+1)))-1
    table = {}
    for a in range(1, (order+1)//2 + 1):
        dim = 1 << a
        counts = [bin(i).count("1") for i in range(dim)]
        shifts = [bits*k for k in counts]
        vertical = [v**counts[i & (i >> 1)] for i in range(dim)]
        col = [1]+[0]*(dim-1)
        for b in range(1, order+2-a):
            # Tensor product of [[1, 1], [1, v]], one bit at a time.
            for k in range(a):
                step = 1 << k
                for start in range(0, dim, 2*step):
                    for i in range(start, start+step):
                        p, q = col[i], col[i+step]
                        col[i], col[i+step] = p+q, p+v*q
            for i in range(dim):
                col[i] = ((col[i]*vertical[i]) << shifts[i]) & mask
            if b < a:
                continue
            packed = sum(col)
            z = [(packed >> (bits*k)) & digit for k in range(order+1)]
            deriv = [0]*(order+1)
            for n in range(1, order+1):
                deriv[n] = n*z[n]-sum(deriv[k]*z[n-k] for k in range(1, n))
            table[a, b] = table[b, a] = deriv
    return table


def sample(job):
    """Return v^n D_n(1/v) for n >= 1 by finite rectangle differences."""
    v, order = job
    values = [0]
    powers = [1]
    tab = rectangles(v, order)
    for n in range(1, order+1):
        raw = 0
        for a in range(1, n+1):
            b = n+1-a
            for i, factor in enumerate((1, -2, 1)):
                if a > i:
                    raw += factor*tab[a-i, b][n]
                    if b > 1:
                        raw -= factor*tab[a-i, b-1][n]
        # powers[k] = -v^(2k) k c_k(1/v).
        powers.append(-raw)
        num = comb(2*n, n)//2 * v**(2*n)
        num += sum(comb(2*n, n+k)*powers[k]*v**(2*(n-k)) for k in range(1, n+1))
        values.append(divide(num, (v-1)**n))
    return values


def interpolate(samples):
    """Newton differences at v=2,3,... . Return ordinary powers of v."""
    leading = []
    while samples:
        leading.append(divide(samples[0], factorial(len(leading))))
        samples = [b-a for a, b in zip(samples, samples[1:])]
    row = [leading[-1]]
    for i in range(len(leading)-2, -1, -1):
        row = [p-(i+2)*q for p, q in zip([leading[i]]+row, row+[0])]
    return row


def generate(order, jobs):
    if order < 1 or jobs < 1:
        raise ValueError("order and jobs must be positive")
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        values = list(pool.map(sample, [(v, order) for v in range(2, order+4)]))
    rows = [[]]
    for n in range(1, order+1):
        ys = [col[n] for col in values]
        poly = interpolate(ys[:n+1])
        # Check every sampled point, including those not used for interpolation.
        if any(evaluate(poly, v) != y for v, y in enumerate(ys, 2)):
            raise ArithmeticError(f"interpolation failed at n={n}")
        if poly[-1] != comb(2*n, n)//2:
            raise ArithmeticError(f"constant term failed at n={n}")
        rows.append(poly[::-1])
    return rows


def load(path=DATA):
    rows = [[]]
    with Path(path).open(encoding="utf-8", newline="") as stream:
        data = reader(stream)
        if next(data) != ["n", "j", "D_n_j"]:
            raise ValueError("incorrect CSV header")
        for line in data:
            n, j, c = map(int, line)
            if n == len(rows):
                rows.append([])
            if n < 1 or n != len(rows)-1 or j != len(rows[n]):
                raise ValueError("unordered or missing coefficient")
            rows[n].append(c)
    if len(rows) < 2 or any(len(row) != n+1 for n, row in enumerate(rows[1:], 1)):
        raise ValueError("incomplete table")
    return rows


def strong(rows, u, order):
    """Recover k c_k(u) from D_n(u) by the triangular inverse transform."""
    if not 0 <= order < len(rows):
        raise ValueError("order outside coefficient table")
    coeff = [0]
    for n in range(1, order+1):
        c = comb(2*n, n)//2 - (1-u)**n * evaluate(rows[n], u)
        c -= sum(comb(2*n, n+j)*coeff[j] for j in range(1, n))
        coeff.append(c)
    return coeff
