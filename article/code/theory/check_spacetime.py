"""Check Proposition 5's spacetime bounds and Appendix I.3's interval scan."""
from fractions import Fraction as F
from itertools import product
from math import prod, log, exp, sqrt
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE/'device'))
from verify_willow import bernoulli_bound, parity_coupling_lower


def finite_models():
    # The unary penalty ensures the low branch even at the largest degree.
    # A pair potential is log(w)*f_i*f_j, with w or 1/w on each bond.
    n=6
    for w in [F(1),F(5,4),F(2),F(3)]:
        for pattern in [1,-1,0]:
            edges=[(i,(i+1)%n,pattern or (-1)**i) for i in range(n)]
            pi={x:F(1,10)**sum(x)*prod(w**(s*x[i]*x[j]) for i,j,s in edges)
                for x in product([0,1],repeat=n)}
            Z=sum(pi.values())
            # exp(2J), using two bonds at every vertex.
            R=w**4
            largest=[]
            for i in range(n):
                odds=[pi[x[:i]+(1,)+x[i+1:]]/p for x,p in pi.items() if x[i]==0]
                assert max(odds)<=1 and max(odds)<=min(odds)*R
                largest.append(max(odds)/(1+max(odds)))
            for mask in product([0,1],repeat=n):
                p=sum(m for x,m in pi.items() if sum(i*j for i,j in zip(mask,x))%2)/Z
                assert p<=R/(1+R)
                for i,on in enumerate(mask):
                    if on:
                        assert largest[i]<=min(F(1,2),R*p/(1-p+R*p))


def path_example():
    d=T=201
    # Upper envelope from exp(.2) < 1.221403 via a rational Taylor remainder.
    x=F(1,5)
    from math import factorial
    e=sum(x**j/factorial(j) for j in range(9))+x**9/factorial(9)/(1-x/10)
    m=F(6,1000)
    u=e*m/(1-m+e*m)
    z=F(852357378,10**9)
    assert u<F(1,2) and z*z>100*u*(1-u)
    assert 6*d*d*T*z**d/(5*(1-z)) < F(75,10**8)
    print("Repeated-round path bound",float(6*d*d*T*z**d/(5*(1-z))))


def intervals():
    data=json.loads((HERE/'device/results/willow_summary.json').read_text())
    N=50000
    assert all(row['shots']==N for row in data)
    count=sum(row['detectors'] for row in data)*N*(N+1)//2
    rate=max(max(row['max_detector_ten_block_rates']) for row in data)
    assert round(rate*5000)==4123
    q=bernoulli_bound(4123,5000,.05/count,upper=False)
    J=parity_coupling_lower(q)
    assert .77859<q<.77860 and .62874<J<.62875
    print("All contiguous intervals",count,q,J)


if __name__=='__main__':
    finite_models()
    path_example()
    intervals()

