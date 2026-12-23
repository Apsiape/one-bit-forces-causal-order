"""Exact majority and discard tests. Only the printed entropy controls use floats."""
import sys

if not sys.flags.isolated or not sys.dont_write_bytecode or not __debug__:
    raise SystemExit("Run python -I -B anc/votes.py with assertions enabled.")

from fractions import Fraction as F
from itertools import product
from math import comb, log2, log, sqrt, pi, lcm

HALF = F(1, 2)
SIGNS = (1, -1)
A, D = F(1, 4), F(1, 8)


def winner(total):
    return F(1) if total > 0 else F(0) if total < 0 else HALF


def bias(n):
    return F(comb(n-1, (n-1)//2), 2**n)


def all_coordinates(n):
    assert n <= 12 and 2**n <= 4096
    mass = [[F(), F()] for _ in range(n)]
    for z in product(SIGNS, repeat=n):
        vote = winner(sum(z))
        for i, bit in enumerate(z):
            mass[i][int(bit < 0)] += vote
    for row in mass:
        assert [v / 2**(n-1) for v in row] == [HALF+bias(n), HALF-bias(n)]


def density(z, x, y, mode, a):
    """Density relative to uniform. The three omitted vectors are independent fair signs."""
    n = len(z)
    p = winner(sum(z))
    ell = HALF + bias(n)
    if mode == "pointwise":
        # A rational admissible kernel, used to test arbitrary discard exactly.
        p = HALF + F(sum(z), 16)
    f, r = p, 1-p
    for zi, xi, yi in zip(z, x, y):
        w = ell if zi > 0 else 1-ell
        if mode == "pointwise":
            w = p
        if mode == "broken":
            w = HALF  # omit the necessary correction for the vote
        sx, sy = (a, D) if zi > 0 else (D, a)
        if mode == "perfect":
            sx, sy = w, 1-w
        f *= 1 + sx*xi/w
        r *= 1 + sy*yi/(1-w)
    return f+r


def fwht(v):
    h = 1
    while h < len(v):
        for start in range(0, len(v), 2*h):
            for i in range(start, start+h):
                v[i], v[i+h] = v[i]+v[i+h], v[i]-v[i+h]
        h *= 2


def support_forbidden(word):
    # Site order is i,j,k,z,b,c, least significant sign first.
    face = (word | (word >> 6) | (word >> 12)) & 63
    return bool(face) and (face & 7) & ~(face >> 3) == 0


def signs(word):
    return tuple(1-2*((word >> j) & 1) for j in range(3))


def full_table(mode, a):
    n = 3
    count = 1 << (6*n)
    # At most 262144 integers, each with less than 256 significant bits.
    assert count == 262144 and 128*count < 40_000_000
    reduced = {}
    for z, x, y in product(range(8), repeat=3):
        reduced[z, x, y] = density(signs(z), signs(x), signs(y), mode, a)
    scale = lcm(*(q.denominator for q in reduced.values()))
    assert min(reduced.values()) >= 0
    assert scale.bit_length() + 2*6*n < 256
    data = {key: int(val*scale) for key, val in reduced.items()}
    rows = [[0]*64 for _ in range(n)]
    table = [0]*count
    col = [(w & 1) | ((w >> 5) & 2) | ((w >> 10) & 4)
           for w in range(1 << 13)]
    for word in range(count):
        i, j, k, z, b, c = (col[(word >> t) & 4161] for t in range(6))
        val = data[z, b ^ k, c ^ j]
        table[word] = val
        for site in range(n):
            rows[site][(word >> (6*site)) & 63] += val
    assert sum(table) == count*scale
    for row in rows:
        for w, mass in enumerate(row):
            i, j, k, z, b, c = (1-2*((w >> t) & 1) for t in range(6))
            sx, sy = (a, D) if z > 0 else (D, a)
            if mode == "perfect":
                sx, sy = HALF + bias(n)*z, HALF - bias(n)*z
            if F(64*mass, count*scale) != 1+sx*b*k+sy*c*j:
                raise ValueError("incorrect one-site distribution")
    fwht(table)
    forbidden = 0
    strong = [True]*n
    for word, value in enumerate(table):
        if support_forbidden(word):
            forbidden += 1
            assert value == 0
        if value:
            for keep in range(n):
                # Every nonconstant product of discard channel directions
                # must vanish, even multiplied by an arbitrary retained term.
                if support_forbidden(word & ~(63 << (6*keep))):
                    strong[keep] = False
    assert forbidden == 185192 and all(v == (mode == "pointwise") for v in strong)
    print(mode, a, "records", count, "forbidden", forbidden,
          "all marginal tests pass; arbitrary discard", strong[0])


def h(r):
    p = (1+float(r))/2
    return -sum(x*log2(x) for x in (p, 1-p) if x)


def finite_saving():
    """Interval for the majority improvement at n = 301 using rational series."""
    n, k = 301, 16
    v = HALF+bias(n)
    assert k*2*n < 12000  # powers below have modest bit length

    def loss(r):
        q = r*r
        lower = sum(q**j/(2*j*(2*j-1)) for j in range(1, k+1))
        tail = q**(k+1)/((2*k+2)*(2*k+1)*(1-q))
        return lower, lower+tail

    def cost(x):
        c = loss(A/x)
        d = loss(D/(1-x))
        return [x*ci+(1-x)*di for ci, di in zip(c, d)]

    y = F(1,3)
    lo = 2*sum(y**(2*j+1)/(2*j+1) for j in range(k))
    hi = lo + 2*y**(2*k+1)/((2*k+1)*(1-y*y))
    c0, cv = cost(HALF), cost(v)
    lb = n*(c0[0]-cv[1])/hi
    ub = n*(c0[1]-cv[0])/lo
    assert 1 < lb < ub and ub-lb < F(1, 10**7)
    unit = 10**5
    l, r = int(lb*unit), int(ub*unit)+1
    assert (l, r) == (102632, 102633)
    assert F(l,unit) < lb < ub < F(r,unit)
    print("exact majority saving at n=301 in", l, "to", r, "units of 1/100000 bit")


def entropy_controls():
    assert A*A/(1-4*A*A) + D*D/(1-4*D*D) == F(1,10)
    assert (1-4*D*D)/(1-4*A*A) == F(5,4)
    rate = (h(A+D)+h(A-D)-h(2*A)-h(2*D))/2
    slope = log2(5/4)/(2*sqrt(2*pi))
    constant = -1/(5*pi*log(2))
    strong = 1+5*log(2)/32*log2(5/4)**2
    print("floating C, slope, constant, strong limit:",
          *(f"{x:.10f}" for x in (rate, slope, constant, strong)))
    for n in (2000, 2001, 10000, 10001):
        def G(x):
            return x*h(A/x)+(1-x)*h(D/(1-x))
        q = 0.5 + float(bias(n))
        lower = n*(G(q)-G(.5))
        beta = log2((1-D**2/(1-q)**2)/(1-A**2/q**2))/2
        assert beta > 0
        atom = 2*float(bias(n)) if n % 2 == 0 else float(F(comb(n,n//2), 2**n))
        # Majorize the tangent error by the maximal atom and a geometric sum.
        width = atom*(1+2/(log(2)*(2**beta-1)))
        error = lower - slope*sqrt(n) - constant
        print("n", n, "majority minus expansion", f"{error:.8f}",
              "tangent width at most (rounded)", f"{width:.8f}")


if __name__ == "__main__":
    for n in range(2, 13):
        all_coordinates(n)
    print("exact tie and coordinate weights, n = 2,...,12")
    for mode, a in (("majority", A), ("majority", HALF),
                    ("perfect", A), ("pointwise", A)):
        full_table(mode, a)
    try:
        full_table("broken", A)
    except ValueError as exc:
        assert str(exc) == "incorrect one-site distribution"
        print("uncalibrated majority rejected")
    else:
        raise AssertionError("accepted a broken rule")
    finite_saving()
    entropy_controls()
