"""Geometric construction in Appendix G. All coordinates are schematic."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
plt.rcdefaults()

ink, blue, orange, pale, gray = '#192e42','#086c99','#b6471a','#dfeef4','#a8bcca'
fig,axes=plt.subplots(1,3,figsize=(11.2,3.8))
fig.subplots_adjust(wspace=.14,left=.02,right=.98,bottom=.12,top=.85)
for ax, letter, title in zip(axes, 'abc', ('A crossing inside one slab','Two probes on one tile','Isolating a parity')):
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set(xlim=(0,10), ylim=(0,10))
    ax.text(0,10.4,letter,fontsize=14,color=blue,weight='bold')
    ax.text(.95,10.4,title,fontsize=11,color=ink,weight='bold')
a,b,c=axes
# w=4 is a scaled drawing of one chosen lane in every overlapping tile.
for j in range(4):
    a.add_patch(Rectangle((2.18,.45+2.27*j),5.6,2.27,facecolor=pale if j%2==0 else '#f2f6f8',edgecolor='white',lw=1))
def site(x,y):
    return 2.53+.7*x,9.25-.56*y
for i in range(8):
    for j in range(16):
        a.plot(*site(i,j),'.',ms=3,color=gray)
for j,col in enumerate((0,5,2)):
    a.plot(*zip(*(site(col,y) for y in range(j*4,j*4+8))),'-o',c=blue,ms=3,lw=2.4)
for y in (5,10):
    a.plot(*zip(*(site(x,y) for x in range(8))),'-o',c=orange,ms=3,lw=2.4)
a.text(.6,8.55,'I',color=blue,ha='center')
a.text(9.3,5.1,'II',color=blue,ha='center')
a.text(.6,1.55,'III',color=blue,ha='center')
a.text(5,-.35,'Overlapping vertical strips',ha='center',color=ink,size=9)
for i,j,txt in [(2.95,2.95,''),(7.05,7.05,''),(2.95,7.05,'A'),(7.05,2.95,'B')]:
    x,y=(i-2.05 if i<5 else i),(j-2.05 if j<5 else j)
    b.add_patch(Rectangle((x,y),2.05,2.05,fc=pale,ec=gray))
    if txt:b.text(x+1.025,y+1.025,txt,ha='center',va='center',color=ink,weight='bold')
b.add_patch(Rectangle((2.95,2.95),4.1,4.1,fc=blue))
b.text(5,5,'T',color='white',weight='bold',size=14,va='center',ha='center')
for x in (2.95,7.05):
    for y in (2.95,7.05):
        b.add_patch(Circle((x,y),.22,fc=ink,ec='white',lw=1))
        if x!=y:b.add_patch(Circle((x,y),.42,fc='none',ec=orange,lw=2.2))
b.text(5,-.35,r'Both letters see the same coin on $T$',ha='center',color=ink,size=9)
for y,mode,answer in [(7.45,r'$u=\{A,B\}$','1'),(3.95,r'$u\cup\{C,D\}$',r'$1-\frac{1}{2}-\frac{1}{2}=0$')]:
    c.text(0,y,mode,ha='left',va='center',color=ink,fontsize=12)
    c.text(9.85,y,answer,ha='right',va='center',color=blue,fontsize=12)
    c.plot([0,10],[y-1.53]*2,color=gray,lw=.75)
c.text(0,9.15,'Observed index',fontsize=9.3,color=ink)
c.text(9.85,9.15,'Response',fontsize=9.3,color=ink,ha='right')
c.plot([0,10],[8.78]*2,color=gray,lw=.75)
c.text(5,.95,r'$C,D$ are neighbors of $A,B$',color=ink,ha='center',fontsize=9)
c.text(5,-.35,'All other observed responses vanish',color=ink,ha='center',size=9)
fig.savefig(Path(__file__).resolve().parents[2]/'figures'/'crossing.png',dpi=250,bbox_inches='tight',pad_inches=.12)


