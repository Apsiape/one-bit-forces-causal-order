"""Exact independent checks. Run python -I -B anc/check_quantum.py.
No external libraries, random sampling, input files or dense tensor powers.
"""
import sys
from fractions import Fraction as F
from itertools import product
from math import comb

if not sys.flags.isolated or not sys.dont_write_bytecode or not __debug__:
    raise SystemExit("Use python -I -B anc/check_quantum.py (without -O)")


def guard(count, size):
    if count * size > 900_000_000:
        raise MemoryError((count, size))


guard(256**2, 256)  # loose bound even for a fully populated integer matrix
# Sparse matrices as maps from (row,col) to exact entries, dimensions <= 256.
def eye(n):
    return {(j,j): 1 for j in range(n)}


def add(*args):
    out = {}
    for A in args:
        for ij, v in A.items():
            out[ij] = out.get(ij, 0) + v
    return {ij: v for ij, v in out.items() if v}


def scale(t, A):
    return {ij:t*v for ij,v in A.items() if t*v}


def mul(A, B):
    byrow = {}
    for (i,j),v in B.items():
        byrow.setdefault(i,[]).append((j,v))
    out = {}
    for (i,k),u in A.items():
        for j,v in byrow.get(k,()):
            out[i,j] = out.get((i,j),0) + u*v
    return {ij:v for ij,v in out.items() if v}


def pair(A,B):
    return sum(v*B.get((j,i),0) for (i,j),v in A.items())


def kron(A,B,d):
    guard(len(A)*len(B),256)
    return {(i*d+k,j*d+l):u*v for (i,j),u in A.items()
            for (k,l),v in B.items()}


def positive_definite(A, n):
    # Direct rational Schur elimination (independent of Pauli identities)
    assert all(A.get((j,i),0)==v for (i,j),v in A.items())
    a = {ij:F(x) for ij,x in A.items()}
    for i in range(n):
        p = a[i,i]
        assert p>0
        lower = [k for k in range(i+1,n) if a.get((k,i))]
        for j in lower:
            for k in lower:
                a[j,k] = a.get((j,k),0)-a[j,i]*a[i,k]/p


pauli = {"I":eye(2),"Z":{(0,0):1,(1,1):-1},"X":{(1,0):1,(0,1):1}}
def word(s):
    p = eye(1)
    for c in s:
        p = kron(p,pauli[c],2)
    return p


I,J = eye(16),eye(256)
U,V = word("IZZI"),word("ZIXZ")
S = add(U,V)
assert mul(U,U)==mul(V,V)==I and not add(mul(U,V),mul(V,U))
assert mul(S,S)==scale(2,I)
t=F(4,7)
c=t*t
states=[]
for a in (t,-t):
    r=scale(F(1,16),add(I,scale(a,S)))
    positive_definite(r,16)
    assert pair(r,I)==1 and pair(r,S)==2*a
    # Each basis perturbation containing an output, and identity.
    # Y directions vanish by orthogonality to the real I,X,Z factors.
    local = ["II"]+[x+y for x in "IXZ" for y in "XZ"]
    for x,y in product(local,repeat=2):
        assert pair(r,word(x+y))==int(x==y=="II")
    states.append(r)
r=states[0]
r2=kron(r,r,16)
avg=scale(F(1,2),add(r2,kron(states[1],states[1],16)))
SS=kron(S,S,16)
assert avg==scale(F(1,256),add(J,scale(c,SS)))
ordered=[]
for Q in (U,V):
    H=kron(S,Q,16)
    assert mul(H,H)==scale(2,J)
    o=scale(F(1,256),add(J,scale(2*c,H)))
    positive_definite(o,256)
    ordered.append(o)
assert avg==scale(F(1,2),add(*ordered))
assert pair(SS,avg)==4*c>1
# Opposite visits A: 2 then 1, B: 1 then 2. Independent local signs.
A=word("IZIIZIII")
B=word("IIZIIIXZ")
assert mul(A,B)==kron(U,V,16)
for a,b in product((1,-1),repeat=2):
    test=mul(add(J,scale(a,A)),add(J,scale(b,B)))
    assert pair(test,r2)==1+a*b*c
# A single inversion already excludes every correlated two-site extension.
P=mul(add(J,scale(-1,kron(U,I,16))),add(J,scale(-1,kron(I,V,16))))
assert mul(P,P)==scale(4,P)
assert pair(P,r2)-pair(mul(A,B),r2)==1-2*t==F(-1,7)
print("OCB marginal score",pair(S,r),"opposite-order product normalization",1+c)
print("CS two-trial S x S",pair(SS,avg),"Schur tests passed")
# Weak tester for recursive CS, on this line.
q=F(2,3)
T=scale(1/(1+q),add(I,scale(q,S)))
positive_definite(T,16)
for R,Q in ((U,V),(V,U)):
    upper=add(I,scale(q/(1+q),Q))
    assert add(upper,scale(-1,T))==scale(q/(1+q),add(I,scale(-1,R)))
assert pair(T,r)==F(37,35)
for N in range(3,10):
    eps=(1+2*t)**(-N)
    for n in range(1,N+1):
        total=eps*sum(comb(n,h)*2**h*t**h for h in range(1,n+1))
        assert total==eps*((1+2*t)**n-1)<1
    cubic=eps*(pair(S,r)**3-pair(S,r)**2)
    assert cubic==eps*(2*t)**2*(2*t-1)>0
print("weak tester",pair(T,r),"cutoff sums and moments passed")

# All 4 Pauli choices per wire, encoded without floating point.
# A,B are the input and output labels of each slot, zero = identity.
def row_allows(seq,order):
    for j in reversed(order):
        if seq[j]!=(0,0):
            return seq[j][1]!=0
    return True


slots=list(product(range(4),repeat=2))
for n in range(1,4):
    rotations=[tuple((j+s)%n for j in range(n)) for s in range(n)]
    dims=[0]*4
    for v in product(slots,repeat=n):
        allowed=[all(y or not x for x,y in v),row_allows(v,range(n)),
                 any(row_allows(v,o) for o in rotations),
                 all(x==y==0 for x,y in v) or any(y for x,y in v)]
        assert allowed[2]==allowed[3]
        dims=[a+int(b) for a,b in zip(dims,allowed)]
    assert dims==[13**n,1+12*(16**n-1)//15]+[1+4**n*(4**n-1)]*2
    print("qubit local spans",n,*dims)

# Independently multiply the four transition probabilities for a sign bit.
# x_j represents an eigenvalue of the local word. Interpolate at +/-1 and 0.
for n in range(1,7):
    for xs in product((-1,0,1),repeat=n):
        weights={1:F(1),-1:F(0)}
        parity=1
        for x in xs[:-1]:
            weights={b:sum(weights[a]*F(1+a*b*x,2) for a in (1,-1))
                     for b in (1,-1)}
            parity*=x
        for z in (-1,1):
            assert sum(weights[a]*(1+z*a*xs[-1]) for a in (1,-1))==1+z*parity*xs[-1]
print("two-state transition contraction passed")

# Four nonzero amplitudes, all 1/2, per normalized switch branch.
# Bit order is A_in,A_out,B_in,B_out,F,control.
u={(0,a,a,b,b,0) for a,b in product((0,1),repeat=2)}
v={(b,a,0,b,a,1) for a,b in product((0,1),repeat=2)}
for mask,expect in (((1,2),[[1,0],[0,0]]),((0,3),[[0,0],[0,1]])):
    def flip(state):
        return tuple(x ^ int(i in mask) for i,x in enumerate(state))
    projected=[[F(sum(flip(state) in bra for state in ket),4)
                for ket in (u,v)] for bra in (u,v)]
    assert projected==expect
print("single-inversion positivity and switch compressions passed")

# A violated marginal inequality and both fixed orders of the four distinct parties.
forward,reverse=(scale(F(1,16),add(I,Q)) for Q in (U,V))
assert pair(U,forward)+pair(V,reverse)==2
assert add(kron(U,I,16),kron(I,V,16),scale(-1,mul(A,B)))==add(J,scale(-1,P))
assert mul(P,P)==scale(4,P) and pair(P,J)>0
for first in [(0,1),(1,0)]:
    for Q,last in (("IZZI",(2,3)),("ZIXZ",(3,2))):
        for word1 in ("IZZI","ZIXZ"):
            w=word1+Q
            i=next(j for j in reversed(first+last) if w[2*j:2*j+2]!="II")
            assert w[2*i]!="I" and w[2*i+1]=="I"
print("unequal-marginal witness and separate-party order tests passed")

# Sum sign histories with independent bit flips. Fail intentionally if
# a perfectly randomizing link is mistaken for a usable memory.
for n in range(2,6):
    for bias in (F(2,3),F(-1,3),F(0)):
        for xs in product((-1,0,1),repeat=n):
            weights={1:F(1),-1:F(0)}
            target=F(xs[-1])
            for x in xs[:-1]:
                weights={b:sum(weights[a]*F(1+z*x,2)*(1+a*b*z*bias)/2
                               for a,z in product((1,-1),repeat=2))
                         for b in (1,-1)}
                target*=x*bias
            result=sum(weights[a]*(1+a*xs[-1]) for a in (1,-1))
            assert result==1+target
            if bias==0 and all(xs):
                assert result==1 and result!=1+xs[-1]
print("attenuated bit identity through length 5 and erasure control passed")
