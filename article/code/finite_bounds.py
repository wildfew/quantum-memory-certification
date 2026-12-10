"""Rotated patch, exact joint calibration. No fitting. Run --plot to rebuild Fig. 3."""
from math import comb, exp, sqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]


def row(d, p):
    # G4 for j=2. Sum by the first 3 falling moments of the truncated tail.
    from scipy.stats import binom
    m = d // 3
    t = 3 if d == 5 else min((d+1)//2, (8*m+m+1)//(m+2))
    n, x = d*d, 2*p/3
    # u^2 up to d inclusive, then d^2.
    def tail(a):
        return n*(n-1)*x*x*binom.sf(a-3,n-2,x)+n*x*binom.sf(a-2,n-1,x)
    if t > n*x:
        return float(2*(tail(t)-tail(d+1)+n*binom.sf(d,n,x)))
    # Use the finite expression directly for larger rates, avoiding cancellation.
    import numpy as np
    u = np.arange(t,d+1)
    return float(2*((u*u) @ binom.pmf(u,n,x)+n*binom.sf(d,n,x)))


def tails(q, a):
    # sums from s=a of s^j q^s, j=0,1,2
    r = q/(1-q)
    z = q**a/(1-q)
    return z, z*(a+r), z*(a*a+2*a*r+r+2*r*r)


def loops(d, p):
    """Pair upper bound using separated rows and edge-disjoint trails."""
    x = 2*p/3
    z = 2*sqrt(x*(1-x))
    q = 3*z
    if q >= 1:
        return .75
    # Minimize over symmetric rows i and d-1-i. Interior graph is a square lattice.
    A0 = 2*6*x*x + tails(q*q,3)[0]/9
    best = .75
    for i in range((d-1)//2):
        a, b = 2*(i+1), d-2*i
        A = A0 + tails(q,a)[1]/3
        # A common circuit must span both levels and return. A terminal
        # path between opposite terminals has length >= d, or returns to
        # the same boundary and then has length at least 2(d-i).
        j = max(2,(2*b+1)//2)
        B = 2*tails(q*q,j)[1]/9 + tails(q,d)[2]/3
        best = min(best, 2*((d*A)**2+d*B))
    return best


def adversary(d,p,k=2):
    if not (2*k < d and 0 < p < .75):
        raise ValueError
    if k == 2 and d >= 11:
        m=(d+1)//2
        return (p/(3*(1-p)))**8 / (1+61*m+comb(m,2))
    # number of downward-closed supports, with multiplicities, Möbius inversion
    return (p/(3*(1-p)))**(6*k) / sum(comb(d*d,j)*9**j for j in range(k+1))


def independent(d,p):
    # Pair every word with its translate by a length-d pure X logical.
    # On that support, restrict to I or X with a one-vote majority.
    b = (d+1)//2
    from math import log, log1p
    return exp(log(comb(d,b))+b*log(p/3)+(d-b)*log1p(-p))


def linear(d,p,delta=.1):
    return min(1,p*(1-p)/(d*d*(delta/2-p)**2))


def gibbs(d,p,J):
    u = exp(2*J)*p/(1-p+exp(2*J)*p)
    z = 6*sqrt(u*(1-u))
    if u >= .5 or z >= 1:
        return .75
    return min(.75,4*d*d*z**d/(3*(1-z)))


def point(d,p):
    w = row(d,p)
    c = loops(d,p)
    a = adversary(d,p)
    i = independent(d,p)
    assert max(a,i) <= min(w,c)
    return dict(d=d,p=p,G4=w,separated=c,joint_upper=min(w,c),
                translated=a,iid_lower=i,linear=linear(d,p),
                J025=gibbs(d,p,.25),J075=gibbs(d,p,.75))


def sample():
    return [point(d,p) for p in (.001,.003,.005)
            for d in (5,13,25,39,41,51,59,61,81,101,127,131)]


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'mathtext.fontset':'dejavusans','axes.titlelocation':'left'})
    fig, axes = plt.subplots(2,2,figsize=(10.1,6.7), constrained_layout=True)
    blue,red,teal,purple,gold = '#135C91','#AD3A22','#007966','#703B8A','#AC6200'
    ds = np.arange(5,132,2).tolist()
    ps = np.linspace(.001,.005,55).tolist()
    grid = np.array([[ [min(.75,row(d,p)),loops(d,p)] for d in ds] for p in ps])
    for ax, values, title in zip(axes[0],(grid[:,:,0],grid.min(axis=2)),
              ('a   Syndrome windows alone','b   Adding the separated rows')):
        im=ax.pcolormesh(ds,np.array(ps)*1000,np.log10(values),shading='nearest',
                         vmin=-8,vmax=0,cmap='viridis',rasterized=True)
        ax.set(xlabel='Patch distance  $d$',ylabel=r'Fault rate  $10^3 p$',yticks=[1,2,3,4,5])
        ax.set_title(title,weight='bold',fontsize=11)
        if values.max() > .74999:
            ax.contour(ds,np.array(ps)*1000,values,levels=[.74999],colors='white',linewidths=1.1)
        ax.set_xlim(5,131)
        ax.set_ylim(1,5)
    cb=fig.colorbar(im,ax=list(axes[0]),shrink=.91,extend='min')
    cb.set_label(r'$\log_{10}$ upper bound')
    ax,bx=axes[1]
    tab=[point(d,.003) for d in ds]
    for a in (ax,bx):
        a.set_yscale('log')
        a.set_xlim(5,131)
        a.set_xlabel('Patch distance  $d$')
        a.grid(axis='y',alpha=.2)
    ax.set_title(r'c   Joint calibration at $p=0.003$',weight='bold',fontsize=11)
    bx.set_title(r'd   Additional assumptions at $p=0.003$',weight='bold',fontsize=11)
    for a,key,name,color,style in [
           (ax,'joint_upper',r'$J_2$ upper',blue,'-'),
           (ax,'translated','Correlated lower',red,'-'),
           (ax,'iid_lower','Independent lower',purple,'--'),
           (bx,'joint_upper','Patch, pairs',blue,'-'),
           (bx,'linear',r'Linear distance, $\delta=0.1$',gold,'--'),
           (bx,'J025',r'Patch, $\Lambda_{\rm int}\leq 0.25$',teal,'-.'),
           (bx,'J075',r'Patch, $\Lambda_{\rm int}\leq 0.75$',purple,':')]:
        a.plot(ds,[r[key] for r in tab],style,color=color,label=name,lw=2)
    ax.set_ylim(1e-35,2)
    ax.set_yticks([10.**(-j) for j in range(0,36,7)])
    bx.set_ylim(1e-16,2)
    bx.set_yticks([10.**(-j) for j in range(0,17,4)])
    for a in (ax,bx):
        a.set_ylabel('Bound on block risk')
        a.legend(loc='lower right',fontsize=8.5,framealpha=.96)
    fig.savefig(ROOT/'figures'/'finite.png',dpi=350)
    plt.close(fig)


if __name__ == '__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--plot',action='store_true')
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    data=sample()
    dest=Path(__file__).with_name('finite_bounds.json')
    if args.write:
        dest.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf8')
    from math import isclose
    old=json.loads(dest.read_text())
    assert len(data)==len(old)
    for r,s in zip(data,old):
        assert r.keys()==s.keys() and all(isclose(r[k],s[k],rel_tol=1e-8,abs_tol=1e-280) for k in r)
    if args.plot:
        plot()
    print("Finite-patch snapshots match.")




