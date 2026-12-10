"""Conceptual comparison for Fig. 1. Density schematic. Panel e shows the scaling envelope up to constants."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patheffects import withStroke
from matplotlib.patches import Rectangle,Circle
from math import exp
INK, SLATE, LIGHT = "#182c40", "#4d5f71", "#d7dfe7"
BLUE, VERMILION = "#0072b2", "#bd4e20"
PALE_BLUE, PALE_GRAY = "#ccdef0", "#edf0f3"
PALE_ORANGE = "#eeae7d"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"text.color":INK,
                     "mathtext.fontset":"dejavusans"})
fig,axes=plt.subplots(1,3,figsize=(12.2,3.62),gridspec_kw={"wspace":.16})
for j,(ax,heading) in enumerate(zip(axes,["Joint calibration","Linear distance","Rotated surface code"])):
    ax.set(xlim=(0,10),ylim=(0,9.2))
    ax.axis("off")
    ax.text(.04,8.66,"abc"[j],size=14,color=BLUE,weight="bold")
    ax.text(.99,8.66,heading,size=11.5,weight="bold")
    ax.plot([.07,9.93],[8.21,8.21],color=LIGHT,lw=.8)
    ax.plot([.07,9.93],[1.75,1.75],color=LIGHT,lw=.8)
a,b,c=axes
a.text(.08,7.28,"Physical Pauli errors",color=SLATE,fontsize=10)
for i,ch in enumerate("IXIIZIIY"):
    x=.59+i*1.25
    a.add_patch(Circle((x,6.25),.46,facecolor=PALE_BLUE if ch!="I" else PALE_GRAY,edgecolor=VERMILION if i in (1,5) else "none",lw=1.7))
    a.text(x,6.25,ch,ha="center",va="center",color=INK,weight="bold" if i in (1,5) else "normal")
a.text(.08,4.93,"Full syndrome",color=SLATE,fontsize=10)
for i,ch in enumerate("101001"):
    x=.16+i*.87
    a.add_patch(Rectangle((x,3.74),.73,.78,fc=BLUE if ch=="1" else PALE_GRAY,ec="none"))
    a.text(x+.365,4.13,ch,ha="center",va="center",color="white" if ch=="1" else INK,fontsize=9)
a.text(.1,2.56,r"One run gives $(S, E_i, E_j)$",size=10.5)
a.text(.1,.78,r"Compare joint laws with $Q$",weight="bold",size=10.8)
b.annotate("",xy=(9.85,2.98),xytext=(.15,2.98),arrowprops=dict(arrowstyle="->",color=SLATE,lw=1.0))
xs=[.35+i*9.15/400 for i in range(401)]
ys=[2.98+4.05*exp(-.5*((x-3.65)/1.38)**2) for x in xs]
b.fill_between(xs,2.98,ys,color=PALE_BLUE)
b.fill_between(xs,2.98,ys,where=[x>=5.75 for x in xs],color=PALE_ORANGE)
b.plot(xs,ys,c=BLUE,lw=1.8)
for x,h,col,style in [(3.65,7.13,BLUE,":"),(5.75,6.34,VERMILION,"--")]:
    b.plot([x,x],[2.98,h],color=col,lw=1,ls=style)
b.text(3.65,2.25,r"$p$",ha="center")
b.text(5.75,2.25,r"$d/(2n)$",ha="center")
b.text(9.48,2.25,r"$W/n$",ha="right")
b.annotate("Failure requires\nthis tail",xy=(6.31,3.22),xytext=(6.14,6.25),ha="left",va="center",fontsize=9.3,color=VERMILION,arrowprops=dict(arrowstyle="->",color=VERMILION,lw=1.0))
b.text(.1,.78,r"$J_2=\Theta(1/n)$",size=10.7,weight="bold")
path=[(0,2),(1,2),(2,2),(2,3),(3,3),(4,3),(4,4),(5,4),(6,4),(6,3),(7,3),(7,2),(8,2)]
for i in range(9):
    for j in range(7):
        x=.88+1.015*i
        y=2.58+.74*j
        r=min(max(abs(i-u),abs(j-v)) for u,v in path)
        c.add_patch(Rectangle((x-.48,y-.34),.96,.68,fc=[BLUE,PALE_BLUE,PALE_GRAY][min(r,2)],ec="none"))
        if (i,j) in [(2,2),(6,5)]:
            c.add_patch(Circle((x,y),.425,ec=VERMILION,fc="none",lw=1.8,zorder=5,
                               path_effects=[withStroke(linewidth=3.2,foreground="white")]))
c.plot([.88+1.015*x for x,y in path],[2.58+.74*y for x,y in path],c="white",lw=1.25,marker="o",ms=2.6)
c.text(.1,.78,r"$J_2=3/4$ at fixed $p$, large $d$",size=10.7,weight="bold")
d=fig.add_axes([.125,-.52,.775,.6])
d.set(xlim=(0,100),ylim=(0,10))
d.axis("off")
d.text(.08,9,"d",weight="bold",color=BLUE,size=14)
d.text(3,9,r"Rotated patch at $p=x\,d^{-\beta}$",weight="bold",size=11.5)
d.text(59,9,"e",weight="bold",color=BLUE,size=14)
d.text(62,9,"Sampling a pair",weight="bold",size=11.5)
d.plot([0,100],[8.25]*2,color=LIGHT,lw=.8)
for y,t,k in [(6,40,1),(3.6,27,2)]:
    d.text(.1,y,"One site" if k==1 else "Two sites",va="center",size=10)
    for l,r,color,txt in [(14,t,PALE_ORANGE,"Full loss"),(t,53,PALE_BLUE,"Vanishing")]:
        d.add_patch(Rectangle((l,y-.87),r-l,1.74,fc=color,ec="none"))
        d.text((r+l)/2,y,txt,ha="center",va="center",size=9)
    d.plot(t,y,"o",mec=INK,mfc="white",ms=6,lw=1.2)
    d.plot([t,t],[2.70,2.05],color=SLATE,lw=.7,ls=":")
    if k==1: d.plot([t,t],[5.13,4.5],color=SLATE,lw=.7,ls=":")
for x,lab in [(14,"0"),(27,"1/8"),(40,"1/4"),(53,r"$\beta$")]:
    d.text(x,1.1,lab,ha="center",size=10)
d.annotate("",xy=(54,2.05),xytext=(14,2.05),arrowprops=dict(arrowstyle="->",color=SLATE))
# Fixed confidence, p=d^(-1/6), N=d^nu. Plot the exponent, not a fitted law.
d.text(59,6.72,r"Pair limit at $p=d^{-1/6}$,  $N=d^\nu$",color=SLATE,fontsize=9.6)
d.annotate("",xy=(99,5.63),xytext=(67,5.63),arrowprops=dict(arrowstyle="->",color=SLATE,lw=.9))
d.annotate("",xy=(67,6.05),xytext=(67,1.45),arrowprops=dict(arrowstyle="->",color=SLATE,lw=.9))
d.plot([67,78,87,97.5],[5.63,5.63,2.65,2.65],lw=2.35,c=BLUE,solid_capstyle="butt")
d.plot([78,78],[5.63,1.5],c=SLATE,ls=":",lw=.8)
d.plot([87,87],[5.63,1.5],c=SLATE,ls=":",lw=.8)
d.plot([67,87],[2.65,2.65],c=SLATE,ls=":",lw=.8)
d.text(66.1,5.63,r"$1$",va="center",ha="right",size=9)
d.text(66.1,2.65,r"$d^{-1/3}$",va="center",ha="right",size=9)
d.text(77.0,3.68,r"$d/N$",ha="right",size=9.2,color=BLUE)
d.text(92.9,3.38,r"$R_2$",ha="center",size=9.0,color=BLUE)
for x,lab in [(78,"1"),(87,"4/3"),(98.1,r"$\nu$")]:
    d.text(x,1.05,lab,size=9.1,ha="center")
fig.savefig(Path(__file__).resolve().parents[2]/"figures"/"overview.png",dpi=230,bbox_inches="tight",pad_inches=.11)
plt.close(fig)
