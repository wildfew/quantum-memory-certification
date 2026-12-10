"""Independent rational verification of the inequalities quoted at d=61."""
from fractions import Fraction as F
from math import comb, isqrt

def calculate():
    d, p, n = 61,F(3,1000),61**2
    # G4 uses j=2, m=20, t=ceil(160/22)=8. x=1/500.
    x=2*p/3
    assert x==F(1,500)
    # Sum from zero through d-1 and collapse the remaining binomial tail.
    num=sum((d*d-(u*u if u>=8 else 0))*comb(n,u)*499**(n-u) for u in range(d))
    row=2*(d*d-F(num,500**n))
    assert F(92405,1000) < row < F(92415,1000)
    # G6 with i=20. q_0=6 sqrt(x(1-x)) is rounded upward.
    square=36*x*(1-x)
    precision=10**12
    q=F(isqrt(int(precision**2*square))+1,precision)
    assert q*q >= square and q<1
    def one(y,start):
        return y**start*(start-(start-1)*y)/(1-y)**2
    def two(y,start):
        return y**start*(start**2+(1+2*start-2*start**2)*y+(start-1)**2*y**2)/(1-y)**3
    A=12*x**2+q**6/(9*(1-q*q))+one(q,42)/3
    B=2*one(q*q,21)/9+two(q,d)/3
    upper=2*((d*A)**2+d*B)
    assert upper<F(636,10**7)
    m=(d+1)//2
    lower=(p/(3*(1-p)))**8/(1+61*m+comb(m,2))
    assert F(434,10**30)<lower
    print('Exact rational check (d=61)',float(row),float(upper),float(lower))

if __name__=='__main__':
    calculate()

