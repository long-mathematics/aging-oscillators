"""Exact last-zero comparison for the power law in Section 5 of universality.tex."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":13,"svg.hashsalt":"last-zero"})
ink, teal, rust, grey = '#152f48', '#006959', '#b14612', '#51687b'
n = 24
pi = np.pi

def ratio(h, locked=False):
    # h in units of .001, to the right of the level n*pi/2.
    delta = h / 1000
    z = n*pi + 2*delta
    first = z*n*pi/(2*delta)
    if locked:
        w = z*z/pi
        remainder = 4*n*delta + 4*delta**2/pi
    else:
        w = z*z/2
        remainder = w % pi
    return first / (w*(w-remainder)/remainder)

h = np.linspace(.02,2.55,1400)
cross = brentq(lambda t:ratio(t)-1,.1,2)
fig, ax = plt.subplots(figsize=(10,4.4),dpi=110)
fig.subplots_adjust(left=.102,right=.972,top=.94,bottom=.195)
ax.set(xlim=(0,2.55),ylim=(.05,12),yscale='log')
ax.axvspan(0,cross,color='#e1f3ee')
ax.axhline(1, color=ink,linewidth=1.3,linestyle=(0,(4,3)))
ax.plot(h,ratio(h),color=teal,lw=3)
ax.plot(h,ratio(h,True),color=rust,lw=2.8)
ax.scatter([cross],[1],color=teal,s=48,zorder=5)
ax.text(.55,6.8,"Reversal",ha="center",color=teal,weight="bold",fontsize=12)
ax.text(1.03,1.25,"Equal crossing times",color=ink,fontsize=12)
ax.text(1.75,.65,"Unlocked pair",color=teal,weight="bold")
ax.text(1.75,.108,"Locked pair",color=rust,weight="bold")
ax.set_xlabel(r"Distance above resonance   $(\lambda-12\pi)\,\times\,1000$",labelpad=8,color=ink)
ax.set_ylabel("Last-zero time ratio",labelpad=8,color=ink)
ax.set_yticks([.1,.3,1,3,10],["0.1","0.3","1","3","10"])
ax.set_xticks([0,.5,1,1.5,2,2.5])
ax.minorticks_off()
ax.tick_params(colors=grey,length=0,pad=6)
ax.spines[['top','right']].set_visible(False)
for side in ['bottom','left']:
    ax.spines[side].set_color('#ccd9df')
ax.set_axisbelow(True)
ax.grid(axis='y',lw=.6,color='#cfdadd')
out = Path(__file__).resolve().parent / 'figures'
fig.savefig(out/'reversal.svg',metadata={'Date':None})
print("width, ratio at .0001, locked ratio",cross/1000,ratio(.1),ratio(.1,True))
