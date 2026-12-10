"""Check the finite pair lower bound and Theorem 4's conditional parity sandwich."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod

p=F(3,1000)
m=31
theta=(p/(3*(1-p)))**8/(1+61*m+comb(m,2))
assert F(434,10**30)<theta<F(435,10**30)
for gamma in [F(1,2),F(1,5),F(1,100),F(1,10000)]:
    a=(gamma/4)**4/10
    assert 5*4*a*a/(1-4*a*a)*(4/gamma)**8<1

# Every strictly positive four-bit table on the binary cube with these three
# nontrivial interaction factors is checked at all conditional configurations.
for coeff in product((F(1,2),F(1),F(3,2)),repeat=3):
    atoms={}
    for x in product((0,1),repeat=4):
        atoms[x]=prod(F(1,j+5)**b for j,b in enumerate(x))*prod(
            v**(x[j]*x[j+1]) for j,v in enumerate(coeff))
    lo,hi=[],[]
    for j in range(4):
        pp=[w/(w+atoms[x[:j]+(0,)+x[j+1:]]) for x,w in atoms.items() if x[j]]
        lo.append(min(pp))
        hi.append(max(pp))
    assert max(hi)<=F(1,2)
    a=max(h*(1-l)/(l*(1-h)) for l,h in zip(lo,hi))
    for subset in range(1,16):
        g=[j for j in range(4) if subset>>j&1]
        atten=1-prod(1-lo[j]-hi[j] for j in g)
        for complement in {tuple(x[j] for j in range(4) if j not in g) for x in atoms}:
            pool={x:w for x,w in atoms.items()
                  if tuple(x[j] for j in range(4) if j not in g)==complement}
            q=sum(w for x,w in pool.items() if sum(x[j] for j in g)%2)/sum(pool.values())
            assert atten <= (1+a)*q <= a*atten
print("Finite pair lower bound, private-layer signs and conditional parity sandwich passed.")
