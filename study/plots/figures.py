from pathlib import Path
import os
import pandas as pd
import numpy as np
S=Path(os.environ["MRA_TABLES"])
D=Path(os.environ["MRA_STAND"])
def tab(p):return pd.read_csv(p,sep="\t")
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import FancyBboxPatch
from pathlib import Path

F = Path(os.environ["MRA_PLOTS"])
F.mkdir(exist_ok=True)
from matplotlib import font_manager
available = {x.name for x in font_manager.fontManager.ttflist}
sans=next(x for x in ['Arial','Liberation Sans','DejaVu Sans'] if x in available)
mono=next(x for x in ['Consolas','Liberation Mono','DejaVu Sans Mono'] if x in available)
ink = "#252426"
wine = "#8C3455"
ochre = "#A4782B"
muted = "#555456"
pale = "#F3F1F0"
grid = "#DAD7D5"
teal = wine
blue = ink
rust = ink
gold = ochre
cols = [ink, "#857669", ochre, wine]
names = ["Archive", "miRBase", "MirGeneDB", "Pool"]
rules = ["archive", "miRBase", "MirGeneDB", "pool"]
ds = ["GSE118125", "GSE199533", "GSE57780"]
labs = ["Plasma · 30", "Plasma · 13", "Thyroid · 9"]
plt.rcParams.update(
    {
        "font.family": [sans, 'DejaVu Sans'],
        "font.size": 8.5,
        "mathtext.fontset": "custom", "mathtext.rm": sans,
        "mathtext.it": sans+":italic", "mathtext.bf": sans+":bold",
        "axes.linewidth": .55, "lines.linewidth": 1,
        "xtick.major.width": .55, "ytick.major.width": .55,
        "legend.frameon": False, "legend.fontsize": 8.3,
        "axes.labelpad": 4,"xtick.major.pad": 3,"ytick.major.pad": 3,
        "ps.fonttype":42, "svg.hashsalt":"mira-04",
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": ink,
        "ytick.color": ink,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.labelsize": 8.8,
    }
)


def label(fig, x, y, s, desc):
    fig.text(x, y, s, va="top", weight="bold", fontsize=11.5, color=ink)
    fig.text(x + 0.036, y - 0.004, desc, weight="bold", va="top", fontsize=9.25)


def finish(fig, id):
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(F / (id + "." + ext), dpi=600, facecolor="white",metadata={"Date":None} if ext=="svg" else {"CreationDate":None} if ext=="pdf" else None)

    plt.close(fig)


def mat(ax, v, x, y, cmap, lo, hi, fmt="g", txt=None, sz=8):
    ax.imshow(v, aspect="auto", cmap=cmap, vmin=lo, vmax=hi)
    ax.set_xticks(range(len(x)), x)
    ax.set_yticks(range(len(y)), y)
    ax.tick_params(length=0, pad=4)
    for a in ax.spines.values():
        a.set_visible(False)
    for i, row in enumerate(v):
        for j, z in enumerate(row):
            if txt is not None:
                s = txt[i, j]
            else:
                s = format(z, fmt).replace("-", "−")
            rgba = cmap((z - lo) / (hi - lo))
            ax.text(
                j,
                i,
                s,
                ha="center",
                va="center",
                color="white" if sum(rgba[:3]) < 1.7 else ink,
                fontsize=sz,
            )
    ax.set_xticks(np.arange(-0.5, len(x)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(y)), minor=True)
    ax.grid(which="minor", color="white", lw=1.2)
    ax.tick_params(which="minor", length=0)



from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Patch
K=['TruSeq','NEBNext','4N_B']
sites=['Lab2','Lab4','Lab5']
def table(n):return tab(next(S.glob('S'+str(n)+'_*.tsv')))
def box(f,x,y,w,h,c,r=.008):
    f.add_artist(FancyBboxPatch((x,y),w,h,transform=f.transFigure,boxstyle=f'round,pad=0,rounding_size={r}',fc=c,ec='none',zorder=-1))
def text(f,x,y,s,sz=8.1,c=ink,b=False,align='left',**kw):
    f.text(x,y,s,ha=align,va='center',color=c,fontsize=sz,weight='bold' if b else 'normal',**kw)
def leg(names,colors,shapes=None):
    return [Line2D([0],[0],color=c,marker=shapes[i] if shapes else 'o',lw=0,label=n,markersize=6) for i,(n,c) in enumerate(zip(names,colors))]
def connect(ax,x,y,j,c1=rust,c2=teal,hollow=False):
    ax.plot([x,y],[j,j],lw=.9,color='#ABA6A6')
    for m,z,c,ms in [('s',x,c1,37),('o',y,c2,30)]:
        ax.scatter(z,j,s=ms,facecolors='white' if hollow or m=='s' else c,edgecolors=c if hollow or m=='s' else 'white',marker=m,lw=1.1 if hollow else .65,zorder=3)
def axes(ax):
    ax.set_axisbelow(True);ax.grid(axis='x',color=grid,lw=.6)

def rule(f,x1,x2,y,c=grid,lw=.55):
    f.add_artist(Line2D([x1,x2],[y,y],color=c,lw=lw,transform=f.transFigure,clip_on=False))
def openplot(ax):
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.set_axisbelow(True)
def fig(h=5.7): return plt.figure(figsize=(7.10,h))
