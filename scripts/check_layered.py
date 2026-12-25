"""Compare exchangeable word laws using exact rational probabilities."""
from fractions import Fraction
from math import comb, prod


def laws(k):
    b = 4*((k+1)//2)
    nodes = list(range(b//4, b//4+k+1))+[b]
    d = {i: Fraction(1, prod(i-j for j in nodes if i != j)) for i in nodes}
    total = sum(x for x in d.values() if x > 0)
    return b, [{i: sign*x/total for i, x in d.items() if sign*x > 0}
               for sign in (-1, 1)]


def pattern(b, law, j, r):
    # For each possible total, count completions of one specified pattern.
    return sum(p*Fraction(comb(b-j, i-r), comb(b, i))
               for i, p in law.items() if 0 <= i-r <= b-j)


def main():
    checks = 0
    for k in range(2, 33):
        b, (left, right) = laws(k)
        if b in left or b not in right or sum(left.values()) != 1 or sum(right.values()) != 1:
            raise ArithmeticError(k)
        for j in range(k+1):
            for r in range(j+1):
                if pattern(b, left, j, r) != pattern(b, right, j, r):
                    raise ArithmeticError((k, j, r))
                checks += 1
        if pattern(b, left, k+1, k+1) == pattern(b, right, k+1, k+1):
            raise ArithmeticError(("missing contrast", k))
        if k == 2:
            print("P_A, P_B by plus count:", left, right)
    print("Matched pattern classes:", checks)
    print("All-plus patterns of length k+1 differ for all 31 choices of k.")


if __name__ == "__main__":
    main()
