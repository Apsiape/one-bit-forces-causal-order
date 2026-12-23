"""Exhaust the Pauli reduction and verify the characteristic polynomial over Z."""
import sys

if not sys.flags.isolated or not sys.dont_write_bytecode or not __debug__:
    raise SystemExit("Run python -I -B anc/qubits.py with assertions enabled.")

from decimal import Decimal as Q, getcontext
from itertools import product, permutations
from fractions import Fraction as F

U, V, ID = "IZZI", "ZIXZ", "IIII"
WORDS = tuple(map("".join, product("IXYZ", repeat=4)))
assert len(WORDS) == 256 and len(WORDS)**2 == 65536


def commutes(p, q):
    return sum(x != y and x != "I" and y != "I" for x, y in zip(p, q)) % 2 == 0


def masks(p):
    return (sum((p[i] != "I") << j for j, i in enumerate((0, 2))),
            sum((p[i] != "I") << j for j, i in enumerate((1, 3))))


def allowed(p, q):
    i, o = masks(p)
    j, r = masks(q)
    return p == q == ID or bool((i | j) & ~(o | r))


def forward(p, q):
    return allowed(p, q) and (masks(p)[1] | masks(q)[1]) & 2 == 0


def twirl():
    assert not commutes(U, V)
    group = [w for w in WORDS if commutes(w, U) and commutes(w, V)]
    keep = {p for p in WORDS if all(commutes(p, w) for w in group)}
    assert len(group) == 64 and keep == {ID, U, V, "ZZYZ"}
    result = set()
    free = 0
    for p, q in product(WORDS, repeat=2):
        if allowed(p, q):
            free += int(p != ID and q != ID)
            if p in keep and q in keep:
                result.add((p, q))
    assert free == 7281
    assert result == set(product((ID, U), repeat=2)) | set(product((ID, V), repeat=2))
    assert {k for k in result if forward(*k)} == set(product((ID, U), repeat=2))
    assert not allowed(U, V) and not allowed(V, U)
    print("Pauli pairs 65536; free 7281; commuting subgroup 64; survivors 7")
    print("opposing cross term rejected")


def det(a):
    s = 0
    for perm in permutations(range(4)):
        inv = sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
        term = (-1)**inv
        for i, j in enumerate(perm):
            term *= a[i][j]
        s += term
    return s


def polynomial():
    # Logical numerator before rotation. U is Z, V is X.
    # Two polynomials of degree <= 4 in each variable agree on a 5 x 5 x 5 grid.
    for t, x, z in product(range(-2, 3), repeat=3):
        a = [[0]*4 for _ in range(4)]
        for i in range(4):
            u, v = 1-2*(i & 1), 1-2*((i >> 1) & 1)
            a[i][i] = 1 + t*(u+v) + x*u*v - z
            a[i][i ^ 1] = t
            a[i][i ^ 2] = t
            a[i][i ^ 3] = x
        assert det(a) == ((1+x-z)**2 - 8*t*t - x*x)*(1-z)*(1-2*x-z)
        for i, j in product(range(2), repeat=2):
            target = 2*(1-z+t*(1-2*i)) if i == j else 2*t
            assert sum(a[2*i+k][2*j+k] for k in range(2)) == target
            assert sum(a[i+2*k][j+2*k] for k in range(2)) == target
    t = F(3,8)
    assert 4*t*t-F(1,2) == F(1,16)
    assert 2*t-F(1,2) == F(1,4)
    x = F(1,4)
    assert ((1+x)**2 - 8*t*t - x*x)/(1-2*x)**2 == F(3,2)
    for p, q in product((-1, 1), repeat=2):
        assert 1+2*t*(p+q)+2*x*p*q >= 0
    print("exact characteristic polynomial, partial traces and interval endpoints pass")


def evaluate():
    getcontext().prec = 52
    t = Q(3)/8
    ln2 = Q(2).ln()

    def eig(x):
        r = (8*t*t+x*x).sqrt()
        return r, 1+x+r, 1+x-r, 1-2*x

    def derivative(x):
        r, plus, minus, last = eig(x)
        return ((plus*minus/(last**2)).ln() + x/r*(plus/minus).ln())/(4*ln2)

    def cost(x):
        q = Q(2).sqrt()*t
        def zlog(z):
            return z*z.ln()/ln2
        return sum(zlog(z) for z in eig(x)[1:])/4-zlog(1+q)-zlog(1-q)

    lo, hi = Q("0.1"), Q("0.25")
    assert derivative(lo) < 0 < derivative(hi)
    for _ in range(120):
        mid = (lo+hi)/2
        if derivative(mid) > 0:
            hi = mid
        else:
            lo = mid
    x = (lo+hi)/2
    values = [x, cost(x), cost(Q(1)/4), cost(Q(1)/5)]
    rounded = [f"{v:.10f}" for v in values]
    print("numerical root, optimum, ordered, trial:", *rounded)
    assert rounded == ["0.1825323451", "0.0465660156", "0.0591769218", "0.0474396971"]


if __name__ == "__main__":
    twirl()
    polynomial()
    evaluate()
