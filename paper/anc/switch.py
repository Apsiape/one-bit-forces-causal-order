"""Sparse, integer checks for switch branches and the two local visit orders."""
import sys

if not sys.flags.isolated or not sys.dont_write_bytecode or not __debug__:
    raise SystemExit("Run python -I -B anc/switch.py with assertions enabled.")

from itertools import product

BIT = (0, 1)
PAULIS = tuple(map("".join, product("IXYZ", repeat=4)))
assert len(PAULIS)**2 == 65536


def branch(reverse, upstream, target, keep_f, f=0):
    """Equal amplitudes. Slots AI, AO, BI, BO, L, then optional F, PC, PT."""
    assert not target or upstream
    values = []
    for init, mid, out in product(BIT if target else (0,), BIT, BIT if keep_f else (f,)):
        w = (mid, out, init, mid) if reverse else (init, mid, mid, out)
        values.append(w+(reverse,)+(out,)*keep_f+(reverse,)*upstream+(init,)*target)
    assert len(set(values)) == len(values) == 2**(1+target+keep_f)
    return set(values)


def matrix_element(left, word, right):
    # Numerator in units of 1/len(right). Each real and imaginary sum is integral.
    assert len(left) == len(right)
    accum = [0]*4
    for v in right:
        assert len(word) <= len(v)
        target = list(v)
        phase = 0
        for j, pauli in enumerate(word):
            if pauli in "XY":
                target[j] ^= 1
            if pauli in "YZ":
                phase += 2*v[j]
            if pauli == "Y":
                phase += 1
        if tuple(target) in left:
            accum[phase % 4] += 1
    return (accum[0]-accum[2], accum[1]-accum[3])


def compressions():
    cases = 0
    for upstream, target in ((0, 0), (1, 0), (1, 1)):
        for keep_f in (1, 0):
            labels = list(product(BIT, (0,) if keep_f else BIT))
            vectors = {label: branch(label[0], upstream, target, keep_f, label[1])
                       for label in labels}
            for i, j in product(labels, repeat=2):
                v, w = vectors[i], vectors[j]
                for choice, link in enumerate(("IXXI", "XIIX")):
                    expected = len(v) if i == j and i[0] == choice else 0
                    assert matrix_element(v, link, w) == (expected, 0)
                    cases += 1
                if upstream:
                    pc = "I"*(5+keep_f)+"Z"
                    eigenvalue = (-1)**i[0]
                    assert matrix_element(v, pc, w) == (len(v)*eigenvalue*(i == j), 0)
                    assert eigenvalue**2 == 1
    print("exact link matrix elements", cases, "and upstream control tests pass")


def local_direction(first, second):
    # A nonconstant deterministic comb direction needs an output at its last active visit.
    last = second if second != "II" else first
    return last == "II" or last[1] != "I"


def comb_term(p, q, opposite):
    a, b = p[:2], q[:2]
    ok_a = local_direction(b, a) if opposite else local_direction(a, b)
    return ok_a and local_direction(p[2:], q[2:])


def joint_term(p, q):
    return all(p[i:i+2] == q[i:i+2] == "II" or p[i+1] != "I" or q[i+1] != "I"
               for i in (0, 2))


def visits():
    # Tracing L,F kills all cross terms. Test every AB Pauli pair.
    branches = [branch(j, 0, 0, 1) for j in BIT]
    coeff = {}
    for word in PAULIS:
        f, r = [matrix_element(v, word, v) for v in branches]
        assert f[1] == r[1] == 0
        coeff[word] = (f[0], r[0])
    assert coeff["IXXI"] == (4, 0) and coeff["XIIX"] == (0, 4)
    counts = [0, 0, 0]
    for p, q in product(PAULIS, repeat=2):
        if p == q == "IIII":
            continue
        a, b = coeff[p]
        c, d = coeff[q]
        if joint_term(p, q):
            assert a*c == b*d == 0  # mixtures of the two constant strings
        # Integer coefficients of p0^2, p0(1-p0), (1-p0)^2 for arbitrary weight p0.
        if (a*c, a*d+b*c, b*d) != (0, 0, 0):
            counts[0] += joint_term(p, q)
            counts[1] += comb_term(p, q, False)
            counts[2] += comb_term(p, q, True)
    assert counts == [72, 0, 36]
    assert joint_term("IXXI", "XIIX") and not comb_term("IXXI", "XIIX", False)
    assert comb_term("IXXI", "XIIX", True)
    print("65536 AB pairs; conflicting coefficients (joint, synchronized, opposite):", *counts)
    print("both the independent joint product and the reversed visit test are rejected")


if __name__ == "__main__":
    compressions()
    visits()
