"""Regenerate the vector figures in the manuscript and README."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np
from scipy.special import j0, jn_zeros

out = Path(__file__).resolve().parent / 'figures'
out.mkdir(exist_ok=True)
plt.rcParams.update({'svg.hashsalt':'aging-v1','pdf.fonttype':42,'font.size':13,
                     'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans'})
ink, teal, rust, grey = '#152f48', '#006959', '#b14612', '#51687b'

def save(fig,name):
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(out/(name+'.svg'),metadata={'Date':None})
    plt.close(fig)

fig = plt.figure(figsize=(10,4.85))
ax = fig.add_axes([0,0,1,1],xlim=(0,10),ylim=(0,4.85))
ax.axis('off')

def box(x,y,w,title,subtitle,fill='#eef4fa',color=ink):
    ax.add_patch(FancyBboxPatch((x-w/2,y-.365),w,.73,
                 boxstyle='round,pad=0.01,rounding_size=0.09',
                 facecolor=fill,edgecolor='none'))
    ax.text(x,y+.122,title,ha='center',va='center',color=color,weight='bold',fontsize=13.4)
    ax.text(x,y-.14,subtitle,ha='center',va='center',color=color,fontsize=12.2)

def arrow(x,y,u,v):
    ax.add_patch(FancyArrowPatch((x,y),(u,v),lw=1.4,color=grey,
                 arrowstyle='-|>',mutation_scale=13,shrinkA=1,shrinkB=1))

box(1.35,4.38,2.6,'Aging law','Decreasing frequency')
box(4.78,4.38,3.04,'Renormalization','Choose center and width')
box(8.44,4.38,3.02,'Bessel comparison','Select the local order')
arrow(2.66,4.38,3.24,4.38)
arrow(6.32,4.38,6.91,4.38)
ax.plot([8.44,8.44,2.55],[4,3.78,3.78],color=grey,lw=1.4)
for x in [2.55,7.45]:
    arrow(x,3.80,x,3.50)
box(2.55,3.11,4.38,'Liouville–Green (WKB)','Control phase across many cycles','#fcf0e7',rust)
box(7.45,3.11,4.38,'Volterra equations','Control displacement and drift at infinity','#e3f4f0',teal)
arrow(2.55,2.73,3.38,2.19)
arrow(7.45,2.73,6.62,2.19)
box(5,1.8,5.52,'Connection theorem','Relate the two initial data to the two terminal data',ink,'white')
for x,t,u in [(1.6,'Zero count','Lift the phase'),(5,'Sharp cutoff','Use the bounded solution'),(8.4,'Near-resonant escape','Track the terminal slope')]:
    arrow(5+.61*(x-5),1.42,x,.87)
    box(x,.468,3.12,t,u)
save(fig,'methods')

fig=plt.figure(figsize=(10,4.35))
ax=fig.add_axes([.084,.18,.89,.68])
s=np.linspace(-3.3,2.55,3001)
z=np.exp(-s)
cut=-np.log(jn_zeros(0,1)[0])
ax.set(xlim=(s[0],s[-1]),ylim=(-.56,2.25))
ax.axhline(0,color='#93a5b4',lw=1)
ax.axvline(0,color='#9aaebb',lw=1,ls=':')
ax.grid(axis='y',color='#dbe4eb',linewidth=.8)
ax.set_axisbelow(True)
ax.plot(s,j0(z),color=ink,lw=2.8,label=r'Exact $J_0(e^{-s})$')
ax.plot(s,np.sqrt(2/(np.pi*z))*np.cos(z-np.pi/4),color=rust,lw=2,
        ls=(0,(4,2)),label='Leading WKB')
ax.plot(s[s>=0],(1-z**2/4)[s>=0],color=teal,lw=2.6,ls=(0,(1,1.5)),
        label=r'Tail $1-e^{-2s}/4$')
ax.scatter([cut],[0],color=ink,s=35,zorder=6)
ax.annotate('Last zero\n'+r'$s\approx-0.8775$',xy=(cut,0),xytext=(-1.86,.87),
            color=ink,ha='center',fontsize=12,arrowprops=dict(arrowstyle='->',color=ink))
ax.text(.07,1.98,'Scale match',color=grey,fontsize=12)
ax.set_xlabel(r'Scaled time $s=(t-T)/L$',color=ink)
ax.set_ylabel('Displacement',color=ink)
ax.tick_params(colors=grey,labelsize=12,length=3)
ax.spines[['top','right']].set_visible(False)
for k in ('left','bottom'):
    ax.spines[k].set_color('#b2c3d1')
ax.legend(loc='lower center',bbox_to_anchor=(.5,1.005),frameon=False,ncol=3,
          handlelength=2.6,fontsize=12.8,labelcolor=ink)
save(fig,'transition')
