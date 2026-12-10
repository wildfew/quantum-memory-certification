"""Rigorous upper bounds for k-wise calibrated 2D and phenomenological 3D patches.

Python >= 3.10, standard library. Rates are fractions, not percentages. The final
syndrome is perfect. A time edge represents an independent-reference record flip.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import isqrt
import csv
from pathlib import Path


def bhattacharyya(x,scale=10**15):
    """Ceil 2 sqrt(x(1-x)) to the next multiple of 1/scale."""
    if not 0<x<F(1,2): raise ValueError("expected component probability strictly between 0 and 1/2")
    t=4*x*(1-x)*scale**2
    n=isqrt(t.numerator//t.denominator)
    if n*n<t:n+=1
    return F(n,scale)


def product(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def series(A,k):
    """Return A**k, I+...+A**(k-1) by doubling."""
    n=len(A)
    if not k:return [[int(i==j) for j in range(n)] for i in range(n)],[[0]*n for i in range(n)]
    P,S=series(A,k//2)
    Q=product(P,P)
    T=product(P,S)
    V=[[x+y for x,y in zip(row,col)] for row,col in zip(S,T)]
    if not k%2:return Q,V
    return product(Q,A),[[x+y for x,y in zip(row,col)] for row,col in zip(V,Q)]


def bound(d,k,p,rounds=1,readout=None,tolerance=F(0)):
    if not (d>=3 and d%2==1 and 1<=k<=d and rounds>=1):raise ValueError("invalid geometry or order")
    u=bhattacharyya(2*p/3)
    # For L>=d, ceil(L/k)<=L/k+1. Every piece has at least the following size.
    r=max(1,d*k//(d+k), (k+1)//2)
    if rounds==1:
        matrix=[[3*u]]
        first=[[4*d*d*u]]
    else:
        v=bhattacharyya(readout if readout is not None else p)
        matrix=[[3*u,2*v],[4*u,v]]
        first=[[4*d*d*rounds*u,2*(d*d-1)*(rounds-1)*v]]
    prefix,_=series(matrix,r-1)
    _,window=series(matrix,k-r+1)
    value=sum(product(product(first,prefix),window)[0])
    if not 0<=tolerance<=1: raise ValueError("expected a marginal TV tolerance in [0,1]")
    if tolerance==0:return min(F(3,4),F(k,d)*value)
    # One binary event per segment suffices at positive tolerance.
    count_matrix=[[3]] if rounds==1 else [[3,2],[4,1]]
    counts=[[4*d*d]] if rounds==1 else [[4*d*d*rounds,2*(d*d-1)*(rounds-1)]]
    power,_=series(count_matrix,r-1)
    _,tail=series(count_matrix,k-r+1)
    number=sum(product(product(counts,power),tail)[0])
    return min(F(3,4),value+tolerance*number)


def table():
    rows=[]
    for rounds in [False,True]:
        for p in map(F,("1/1000","1/200","1/100")):
            for d in [31,63,127,255,511,1023]:
                for k in [8,16,24,32,48,64,96,128,192,256]:
                    if k>d:continue
                    T=d if rounds else 1
                    result=bound(d,k,p,T,p)
                    # Conservative rounding to 5 significant digits.
                    n=len(str(result.denominator))-len(str(result.numerator))+5
                    scale=10**n
                    up=(scale*result.numerator+result.denominator-1)//result.denominator
                    rows.append([d,T,k,str(p),str(p) if rounds else '0',f"{up}e-{n}"])
    with (Path(__file__).resolve().parent/"checks/path_bounds.csv").open("w",newline="",encoding="utf8") as f:
        w=csv.writer(f)
        w.writerow(["distance","data_layers","order","depolarizing_p","readout_rate","upper_rounded_up"])
        w.writerows(rows)


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--table",action="store_true")
    ap.add_argument("--distance",type=int,default=127)
    ap.add_argument("--order",type=int,default=32)
    ap.add_argument("--p",type=F,default=F(1,1000))
    ap.add_argument("--layers",type=int,default=1)
    ap.add_argument("--readout",type=F)
    ap.add_argument("--tolerance",type=F,default=F(0),help="TV tolerance per tested marginal")
    a=ap.parse_args()
    if a.table:table()
    else:
        x=bound(a.distance,a.order,a.p,a.layers,a.readout,a.tolerance)
        print("Conservative upper bound (floating display)",f"{float(x):.12g}")
        print("Exact rational",x)
