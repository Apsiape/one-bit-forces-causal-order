"""python -I -B anc/check_schedules.py. Exact integer/Fraction and exhaustive small checks."""
import sys
from fractions import Fraction as F
from math import comb, factorial
from itertools import permutations, product, combinations

if not sys.flags.isolated or not sys.dont_write_bytecode or not __debug__:
    raise SystemExit("Run python -I -B anc/check_schedules.py")


def guard(count, size):
    if count*size>900_000_000:
        raise MemoryError(count)


# Equal marginal activation even at truncated endpoints. Check all local rows.
for n in range(1,8):
    guard(factorial(n),512)
    for w in range(n):
        b=w+1
        p=b+2*w
        q=2*w+1
        visits=[order for order in permutations(range(n))
                if all(abs(i-x)<=w for i,x in enumerate(order))]
        assert visits
        for j in range(n):
            assert sum((j+s)%q==0 for s in range(q))==1
            assert sum((j+s)%p<b for s in range(p))==b
        # Every b-window admits every permutation with outside labels fixed.
        for start in range(n-b+1):
            window=set(range(start,start+b))
            induced={v[start:start+b] for v in visits
                     if all(i==x for i,x in enumerate(v) if x not in window)}
            assert len(induced)==factorial(b)
        for v in visits:
            for s in range(q):
                active=[x for x in v if (x+s)%q==0]
                assert active==sorted(active)
            for s in range(p):
                tags=[(x+s)//p for x in v if (x+s)%p<b]
                assert tags==sorted(tags)
print("bounded displacement, all rows through n=7 passed")

# Three-party witness. Z = A output. B receives j, sends b. C receives k, sends c.
# A fixed-order vertex generates each input by earlier records, possibly stochastically.
# Check the vanished term for each ordering by averaging over the latest output.
for order in permutations('ABC'):
    forward=order.index('B')<order.index('C')
    for z,b,c,j,k,ga,gb,gc in product((-1,1),(-1,1),(-1,1),(-1,1),(-1,1),
                                     (0,1),(0,1),(0,1)):
        x,y=b*k,c*j
        W=ga*((1+z)*x+(1-z)*y-1)-2*(abs(ga-gb)+abs(ga-gc))
        # W <= gA * (+/-Z) + opposite term; replace gA by the early flag.
        upper=ga*z+gb*(1-z)*y if forward else -ga*z+gc*(1+z)*x
        assert W<=upper and abs(W)<=7
        # gA*z averages to 0 over A's own output. Opposite term uses the
        # earlier recipient's input/flag and a later output independent of them.
        if forward:
            assert sum(gb*u*j for u in (-1,1))==0
            assert sum(gb*u*j*v for u,v in product((-1,1),repeat=2))==0
        else:
            assert sum(gc*u*k for u in (-1,1))==0
            assert sum(gc*u*k*v for u,v in product((-1,1),repeat=2))==0
print("flagged witness inequalities passed")
for n in range(1,13):
    gain=0
    # Direct enumeration of the conditional means for a designated coordinate.
    for z in product((-1,1),repeat=n):
        s=sum(z)
        prob=1 if s>0 else 0 if s<0 else F(1,2)
        gain+=(1+z[0])*prob+(1-z[0])*(1-prob)-1
    gain=F(gain,2**n)
    # Independent count via the pivotal binomial coefficient.
    exact=F(comb(n-1,(n-1)//2),2**(n-1))
    assert gain==exact
    if n<=5:
        # Compute every coefficient by Walsh transform of the conditional
        # law on Z, X and Y. Conditioned on Z one vector is all +,
        # the other iid fair. A Walsh factor containing X and Y must vanish.
        size=1<<(3*n)
        guard(size,128)
        v=[0]*size
        for z in range(1<<n):
            s=n-2*z.bit_count()
            a=2 if s>0 else 0 if s<0 else 1
            for u in range(1<<n):
                v[z+(u<<(2*n))]+=a
                v[z+(u<<n)]+=2-a
        h=1
        while h<size:
            for i in range(0,size,2*h):
                for j in range(i,i+h):
                    v[j],v[j+h]=v[j]+v[j+h],v[j]-v[j+h]
            h*=2
        m=(1<<n)-1
        assert all(not val for idx,val in enumerate(v)
                   if (idx>>n)&m and idx>>(2*n))
        for k in range(n):
            z=1<<k
            x=z<<n
            y=z<<(2*n)
            assert F(v[x]+v[x+z]+v[y]-v[y+z]-v[0],v[0])==gain
print("majority gains through n=12 and all reduced transforms through n=5 passed")

# Check the disjoint-group probability bound via every possible set of tails.
# Pointwise: product(1_E - d) differs from product(1_E) by at most h*d.
for h in range(1,9):
    for j in range(17):
        d=F(j,16)
        for p in range(h+1):
            assert abs((1-d)**p*(-d)**(h-p)-int(p==h))<=h*d
# Additional check for symmetric tensor powers, independent of the block proof.
# The Haar dimension ratio is also the survival probability computed by
# multiplying successive projection-dimension ratios.
for d in (2,4,16):
    for m in range(1,12):
        for k in range(1,m+1):
            q=d*d
            ratio=F(comb(m+q-1,q-1),comb(m+k+q-1,q-1))
            y=F(1)
            for j in range(k):
                y*=F(m+j+1,m+j+q)
            assert ratio==y and 1-y<=F(k*(q-1),m+q)
print("centered tail and symmetric dimension ratios passed")

# Fixed-pair theorem. Compare dynamic coloring, exhaustive subsequence maximization,
# and the minimum chain partition via greedy patience sorting.
for n in range(1,8):
    for v in permutations(range(n)):
        colors=[]
        chains=[]
        for j,x in enumerate(v):
            colors.append(1+max((colors[i] for i in range(j) if v[i]>x),default=0))
            best=max((row for row in chains if row[-1]<x),key=lambda a:a[-1],default=None)
            if best is None:
                chains.append([x])
            else:
                best.append(x)
        for i,j in combinations(range(n),2):
            if colors[i]==colors[j]:
                assert v[i]<v[j]
        exact=next(k for k in range(n,0,-1)
                   if any(all(a>b for a,b in zip(s,s[1:])) for s in combinations(v,k)))
        assert len(chains)==max(colors)==exact
print("relative rankings, minimum chain coloring, descending subsequences through n=7 passed")

# The polynomial coefficient identities are multilinear, so binary evaluations suffice.
from math import prod
for n in range(1,10):
    for C in product((0,1),repeat=n):
        D=[1-x for x in C]
        score=0
        y=[0]*n
        x=[0]*n
        for i,j in combinations(range(n),2):
            middle=prod(D[i+1:j])
            score+=C[i]*middle*C[j]
            y[i]+=middle*C[j]
            x[j]+=C[i]*middle
        for i in range(n):
            future=prod(D[i+1:])
            past=prod(D[:i])
            score+=C[i]*(future+past)
            y[i]+=future
            x[i]+=past
        assert x==y==[1]*n and score==sum(C)+1-prod(D)
print("interval and boundary identities through n=9 passed")

# A return path for a noiseless bit has two assignments. A constant
# preparation at A breaks the path and leaves just one assignment.
for copy in (False,True):
    answer=sum(a==b and b==c and c==d and d==(a if copy else 0)
               for a,b,c,d in product((0,1),repeat=4))
    assert answer==1+int(copy)
print("open and closed paths have one and two consistent assignments")
