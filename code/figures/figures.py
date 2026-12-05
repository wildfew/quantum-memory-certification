"""Regenerate all five manuscript figures from the models and reference tables."""
from pathlib import Path
import csv
from fractions import Fraction as F
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

HERE = Path(__file__).resolve().parent
INK, SLATE, LIGHT = "#182c40", "#4d5f71", "#d7dfe7"
BLUE, VERMILION, PURPLE = "#0072b2", "#bd4e20", "#634486"
PALE_BLUE, MID_BLUE, PALE_GRAY = "#ccdef0", "#79a5cb", "#edf0f3"
CONNECTOR = "#919eac"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"text.color":INK,
                     "axes.labelcolor":INK,"xtick.color":SLATE,"ytick.color":SLATE,
                     "axes.spines.right":False,"axes.spines.top":False,"axes.edgecolor":LIGHT,
                     "axes.titleweight":"bold","axes.titlecolor":INK,"axes.titlesize":11.5,
                     "mathtext.fontset":"dejavusans"})


def save(fig, name):
    fig.savefig(HERE.parent.parent / "figures" / (name + ".png"), dpi=210, bbox_inches="tight", pad_inches=.14)
    plt.close(fig)


def title(a, tag, name):
    a.text(0, 1.07, tag, transform=a.transAxes, color=BLUE, fontsize=13, weight="bold")
    a.text(.092, 1.07, name, transform=a.transAxes, fontsize=11.5, weight="bold")


def geometry():
    fig, axes = plt.subplots(1, 3, figsize=(12.5,3.2),gridspec_kw={"wspace":.14})
    a,b,c = axes
    for ax in axes:
        ax.set_xlim(-.2,10.2); ax.set_ylim(-.2,7.2)
        ax.set_aspect("equal"); ax.axis("off")
    title(a,"a","A path inside a band")
    path = [(0,3),(1,3),(1,4),(2,4),(3,4),(3,3),(4,3),(5,3),
            (5,2),(6,2),(7,2),(7,3),(8,3),(8,4),(9,4)]
    for x in range(10):
        for y in range(7):
            near = min(max(abs(x-u),abs(y-v)) for u,v in path)
            a.add_patch(Rectangle((x+.025,y+.025),.95,.95,fc=[BLUE,PALE_BLUE][near] if near<2 else PALE_GRAY,ec="none"))
    a.plot([x+.5 for x,y in path],[y+.5 for x,y in path],c="white",lw=1.4,marker="o",ms=2)
    title(b,"b","A separating surface")
    def proj(x,y,z):
        return (4.9+.82*x-.72*y, .08+.36*(x+y)+.88*z)
    def face(xyz,color):
        b.add_patch(Polygon([proj(*pt) for pt in xyz], facecolor=color,edgecolor="white",lw=.6))
    def h(x,y):
        return 1+int(1<=x<=4 and 1<=y<=4)+int(2<=x<=3 and 2<=y<=3)
    for k in range(11,-1,-1):
        for x in range(6):
            y=k-x
            if y<0 or y>=6: continue
            z=h(x,y)
            for t in range(h(x-1,y) if x else 0,z):
                face([(x,y,t),(x,y+1,t),(x,y+1,t+1),(x,y,t+1)], "#a9c6e0")
            for t in range(h(x,y-1) if y else 0,z):
                face([(x,y,t),(x+1,y,t),(x+1,y,t+1),(x,y,t+1)], MID_BLUE)
            face([(x,y,z),(x+1,y,z),(x+1,y+1,z),(x,y+1,z)],BLUE if z>1 else "#2f81b7")
    title(c,"c","Local stabilizer cleaning")
    for shift in (0,3.75):
        mid=1.15+shift
        for i in range(10):
            c.plot([i+.5]*2,[mid-.84,mid+.84],c=LIGHT,lw=1,zorder=0)
        for yy in [-.84,0,.84]:
            c.plot([.5,9.5],[mid+yy]*2,c=LIGHT,lw=1,zorder=0)
            c.scatter([i+.5 for i in range(10)],[mid+yy]*10,s=10,c=CONNECTOR)
        c.add_patch(Rectangle((4.5,mid),1,.84,fc=PALE_BLUE,ec=PURPLE,lw=1.25,zorder=1))
        for i in range(10):
            c.scatter(i+.5,mid+(.84 if shift==0 and i in (4,5) else 0),s=31,c=BLUE,zorder=2)
        c.scatter(4.5,mid,s=112,facecolors="none",edgecolor=VERMILION,lw=1.7,zorder=3)
        c.text(.38,mid+1.26,"After multiplying by the check" if shift==0 else "Original logical support",fontsize=9.8,color=SLATE)
    save(fig,"geometry")


def bounds():
    with (HERE.parent/"checks/joint.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["p"]=="1/10000" and r["k"]=="2"]
    fig, (a,b) = plt.subplots(1,2,figsize=(10.5,3.45),gridspec_kw={"width_ratios":[.94,1.18],"wspace":.32})
    title(a,"a","Windows chosen from the syndrome")
    a.set_xlim(-.1,14.5);a.set_ylim(-.4,10.3);a.axis("off")
    for j in range(9):
        y=8-j
        for i in range(9):
            shade = PALE_BLUE if j<6 else PALE_GRAY
            if j in (1,4): shade=MID_BLUE
            a.add_patch(Rectangle((i+.04,y+.05),.92,.87,fc=shade,ec="none"))
    for i,j in [(2,3),(1,7),(7,6),(6,8)]:
        a.scatter(i+.5,8-j+.49,c=VERMILION,s=30)
    for j,cost in enumerate([0,1,3]):
        y=6-j*3
        a.plot([9.25,9.5,9.5,9.25],[y+.1,y+.1,y+2.9,y+2.9],c=SLATE,lw=1)
        a.text(9.95,y+1.6,str(cost)+" correction"+("s" if cost!=1 else ""),color=INK,va="center",fontsize=9.7)
        a.text(9.95,y+.79,"selected" if j<2 else "unused",color=BLUE if j<2 else SLATE,va="center",fontsize=9.3)
    a.text(.02,9.5,"Two middle rows supply a degree-two witness",color=SLATE,fontsize=9.5)
    title(b,"b","Certified separation at $p=10^{-4}$")
    b.set_yscale("log");b.set_ylim(4e-14,3e-6);b.set_xlim(4.1,13.9)
    b.set_xticks([5,7,9,11,13]);b.set_xlabel("Code distance");b.set_ylabel("Block entanglement infidelity")
    b.set_yticks([1e-7,1e-9,1e-11,1e-13]);b.grid(axis="y",color=LIGHT,lw=.75)
    for i,r in enumerate(rows):
        d=int(r["d"]);lo,up=[float(F(r[field])) for field in ("marginal_lower","joint_upper")]
        b.plot([d,d],[lo,up],c=CONNECTOR,lw=1.8,zorder=1)
        b.scatter(d,lo,c=VERMILION,marker="^",s=55,edgecolors="white",lw=.5,zorder=2,label="Pair marginals, lower bound" if i==0 else None)
        b.scatter(d,up,c=BLUE,marker="v",s=55,edgecolors="white",lw=.5,zorder=2,label="Pairs with syndrome, upper bound" if i==0 else None)
    b.legend(loc="lower left",fontsize=9,frameon=True,facecolor="white",edgecolor="none",framealpha=.97,handletextpad=.35)
    save(fig,"joint")


def bicycle():
    import json
    path=HERE.parent / "circuit"
    pairs=json.loads((path/"planning.json").read_text())
    weight=json.loads((path/"parallel_audit_exact.json").read_text())["cases"]
    events=json.loads((path/"replay_results.json").read_text())
    fig,(a,b)=plt.subplots(1,2,figsize=(11.5,3.7),gridspec_kw={"width_ratios":[.94,1.24],"wspace":.27})
    title(a,"a","Terminal recovery, planned")
    title(b,"b","Decoder replay, simulated")
    for ax in [a,b]:
        ax.set_yscale('log')
        ax.grid(axis="y",color=LIGHT,lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(axis='x',length=0,pad=8)
    a.set_ylabel('95% block upper limit')
    a.set_ylim(.0018,1.2)
    a.set_xticks(range(4),["Gross\n1","Gross\n2","Two-Gross\n1","Two-Gross\n2"],fontsize=9.2)
    a.set_xlim(-.5,3.5)
    b.set_ylim(.000035,1.73)
    b.set_yticks([.0001,.001,.01,.1,1])
    b.set_xlim(-.55,5.55)
    b.set_xticks(range(6),["G\n1","G\n2","TG\n1","TG\n2","G\n12","TG\n18"],fontsize=9.2)
    b.axvspan(3.5,5.55,color=PALE_GRAY,zorder=0)
    b.axhline(1,lw=.65,color=SLATE,ls="--")
    b.text(4.48,.21,"2,000 shots",ha="center",size=8.4,color=SLATE)
    b.text(1.5,.21,"100,000 shots",ha="center",size=8.4,color=SLATE)
    def connect(ax,i,upper,lower,labels):
        ax.plot([i,i],[lower,upper],color=CONNECTOR,lw=1.4)
        for y,c,m,lbl in zip([upper,lower],[PURPLE,BLUE],["s","o"],labels):
            ax.scatter(i,y,marker=m,s=46,color=c,edgecolors="white",lw=.7,zorder=4,label=lbl if i==0 else None)
    for i,r in enumerate(pairs):
        u=next(w for w in weight if w["p"]=="1/1000" and (w["data_qubits"],w["noisy_cycles"])==(r['n'],r['T']))
        connect(a,i,r['finite_shot_bound_at_design_count'],u["exact_additive_planning_block_cap"],
                (r"Pair, $2\times10^9$ shots",r"Weight, $10^5$ shots"))
    for i,r in enumerate(sorted(events,key=lambda z:(z['cycles']>2,z['n'],z['cycles']))):
        connect(b,i,r["terminal"]["upper95"],r["full"]["upper95"],("Terminal record","Full record"))
    for ax in a,b:
        ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.25),ncol=2,fontsize=9.3,
                  columnspacing=1.1,handletextpad=.35)
    save(fig,"bicycle")


def orders():
    import sys
    sys.path.insert(0,str(HERE.parent))
    from order_audit import centered_moment
    fig, (a,b)=plt.subplots(1,2,figsize=(11.3,3.65),gridspec_kw={"wspace":.30})
    title(a,"a","One linear-distance block")
    title(b,"b","Many blocks of length "+r"$n^\alpha$")
    orders=list(range(2,12))
    for n,c,m,style in [(100,VERMILION,"^","-"),(1000,BLUE,"o","--"),(10000,PURPLE,"s",":")]:
        moments={j:float(centered_moment(n,F(1,100),j)/F(9,100)**j)
                 for j in range(2,11,2)}
        ys=[moments[2*(j//2)] for j in orders]
        a.plot(orders,ys,color=c,marker=m,linestyle=style,ms=4.9,lw=1.7,label=f"$n={n:,}$")
    a.set_yscale("log");a.set_xticks(orders);a.set_xlim(1.6,11.4)
    a.set_yticks([10**(-j) for j in (2,5,8,11,14,17)])
    a.set_ylim(3e-18,.11);a.set_xlabel(r"Sites available per execution, $k$")
    a.set_ylabel("Moment upper bound")
    a.grid(axis="y",color=LIGHT,lw=.75)
    a.legend(frameon=False,loc="lower left",fontsize=9,handlelength=1.65)
    for r in range(1,6):
        critical=1/(1+r)
        y=2*r
        b.barh(y,critical,height=1.62,color=PALE_GRAY,edgecolor="none",zorder=1)
        b.barh(y,1-critical,left=critical,height=1.62,color="#b3cee6",edgecolor="none",zorder=1)
        b.scatter(critical,y,marker="o",s=25,color=INK,zorder=2)
        b.text(critical-.036,y,fr"$1/{r+1}$",ha="right",va="center",fontsize=9.3)
    b.set_ylim(.8,11.2);b.set_xlim(0,1)
    b.set_yticks([2,4,6,8,10],["2, 3","4, 5","6, 7","8, 9","10, 11"])
    b.set_ylabel(r"Query orders $k$")
    b.set_xlabel(r"Block-length exponent $\alpha$")
    b.set_xticks([0,.2,.4,.6,.8,1]);b.tick_params(axis="y",length=0)
    b.text(.754,6,r"$J_k \to 0$",ha="center",va="center",color=INK,fontsize=12,weight="bold")
    b.text(.245,2,r"$J_k \to 1$",ha="center",va="center",color=SLATE,fontsize=11.2)
    save(fig,"orders")


if __name__=="__main__":
    (HERE.parent.parent / "figures").mkdir(exist_ok=True)
    geometry()
    orders()
    bicycle()
    bounds()
    import runpy
    runpy.run_path(str(HERE / "overview.py"), run_name="__main__")
