"""Redraw Fig. 1 from three observed inserts and six constructed library results."""
from pathlib import Path
import csv, hashlib, math, json
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import os
src=Path(os.environ["MRA_EXAMPLE"])/'full'
def read(p):
    with open(p,encoding='utf-8-sig') as f: return list(csv.DictReader(f,delimiter='\t'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
t=sorted([r for r in read(src/'inserts.tsv') if r['pair']=='hsa-miR-30e' and r['sample']=='A1' and r['rule']=='pool' and int(r['count'])>0],key=lambda r:(r['arm']!='5p',len(r['sequence'])))
z=sorted([r for r in read(src/'variant_libraries.tsv') if r['pair']=='hsa-miR-30e' and r['arm']=='5p' and len(r['removed'])==24],key=lambda r:r['sample'])
assert [r['sample'] for r in z]==['A1','A2','A3','B1','B2','B3']
assert [int(r['count']) for r in t]==[20,80,50] and [len(r['sequence']) for r in t]==[22,24,22]
assert t[1]['sequence']==t[0]['sequence']+'CT'
keys=['log2_first','log2_before','log2_after']
for r in z:
    assert r['removed']==t[1]['sequence'] and r['eligible_after']=='1'
    assert math.isclose(float(r['log2_after'])-float(r['log2_before']), math.log2(1-float(r['fraction'])))
    assert math.isclose(float(r['log2_after']), math.log2(int(r['n5_after'])/int(r['n3_after'])))
    assert r['log2_first']==r['log2_after']
assert [r['dominance_before'] for r in z]==['opposite']*3+['same']*3
assert [r['dominance_after'] for r in z]==['same']*6
W=170/25.4*72;H=410
mpl.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'Fig1-v12','axes.unicode_minus':True})
fig=plt.figure(figsize=(W/72,H/72));ax=fig.add_axes([0,0,1,1])
ax.set(xlim=(0,W),ylim=(H,0));ax.axis('off')
ink='#252426';wine='#8C3455';muted='#555456';grid='#CDCAC9';pale='#F4F2F1'
def tx(x,y,s,sz=8.8,c=ink,b=False,a='left',fam='Arial',**kw):
    return ax.text(x,y,s,va='center',ha=a,fontsize=sz,color=c,family=[fam,'DejaVu Sans'],weight='bold' if b else 'normal',**kw)
def line(x,y,v,u=None,c=grid,w=.65):
    ax.add_line(Line2D([x,v],[y,y if u is None else u],color=c,lw=w,solid_capstyle='butt'))
def bar(x,y,w,h,col):
    ax.add_patch(Rectangle((x,y-h/2),w,h,fc=col,ec='none',zorder=0))
def lab(x,y,k,t):
    tx(x,y,k,12.5,ink,True)
    tx(x+17,y,t,10.1,ink,True)
def signed(v):
    return f'{v:+.2f}'.replace('-','−') if abs(v)>.0001 else '0'
lab(2,9,'A','Two 5p sequences from the miR-30e precursor')
tx(W-5,9,'Constructed library A1',8.7,muted,False,'right')
for x,s in [(19,'Arm'),(63,'Length'),(133,'Insert sequence  (5′ to 3′)'),(350,'Reads per insert')]:
    tx(x,27,s,8.2,muted)
for j,r in enumerate(t):
    y=43+16*j; c=wine if j==1 else ink
    tx(19,y,r['arm'],9.1,c,True);tx(63,y,str(len(r['sequence']))+' nt',9,c)
    for k,n in enumerate(r['sequence']):
        tx(136+7.65*k,y,n,11.2,wine if k>=22 else ink,k>=22,'center','Consolas')
    if j==1:line(136+21.58*7.65,y+6.2,136+23.45*7.65,c=wine,w=1.05)
    n=int(r['count']);bar(350,y,1.22*n,6,c);tx(350+1.22*n+6,y,str(n),9,c,True)
line(2,89,W-2)
lab(2,102,'B','Pooling the two 5p sequences reverses the dominant arm')
for x,s,align in [(19,'Counting rule','left'),(171,'5p reads','center'),(226,'3p reads','center'),(297,'3p dominant','center'),(365,'0','center'),(433,'5p dominant','center')]:
    tx(x,120,s,8.2,muted,False,align)
line(365,128,365,174,muted,.7)
for j,(s,n5,vkey) in enumerate(zip(['Archived sequence','Intact pool','Pool without 24-nt 5p'],[20,100,20],keys)):
    y=135+j*16;c=wine if j==1 else ink
    v=float(z[0][vkey]);assert math.isclose(v, math.log2(n5/50))
    tx(19,y,s,8.9,c,j==1)
    for x,n in [(171,n5),(226,50)]:tx(x,y,str(n),9,c,j==1,'center')
    end=365+48*v
    line(365,y,end,c=c,w=1.45);ax.plot(end,y,marker='o' if j==1 else 's',ms=5.2,mfc=wine if j==1 else 'white',mec=c,mew=.95)
    tx(end+(7 if v>0 else -7),y,signed(v),9.1,c,True,'left' if v>0 else 'right')
tx(365,182,'R = log₂(5p reads / 3p reads)',8.6,muted,False,'center')
line(2,193,W-2)
lab(2,206,'C','Effect of omitting one sequence')
tx(19,224,'f is the fraction removed from its own arm.',8.8)
tx(19,242,'Omit from 5p',8.7,muted);tx(97,242,'ΔR = log₂(1 − f)',10.4,ink,True)
tx(19,259,'Omit from 3p',8.7,muted);tx(97,259,'ΔR = −log₂(1 − f)',10.4,ink,True)
tx(19,278,'A1',9,wine,True);tx(39,278,'f = 80/100',9,wine);tx(103,278,'ΔR = −2.32',9,wine,True)
lab(244,206,'D','Which sequences should be tested?')
tx(261,224,'Local screen',8.9,ink,True)
tx(261,237,'Test the most abundant extra insert on each arm.',8.65)
tx(261,249,'Can one omission change the sign comparison?',8.65,wine,True)
tx(261,265,'Full scan',8.9,ink,True)
tx(261,278,'Test each extra insert separately.',8.65)
tx(261,290,'Which sequences set the extremes?',8.65,wine,True)
line(2,302,W-2)
lab(2,315,'E','From raw FASTQ to sequence effects')
for j,(name,desc) in enumerate([('Input','FASTQ and a sample sheet'),('Trim','Verify adapter and filter inserts'),('Count','Match inserts to both arm definitions'),('Scan','Omit one extra sequence at a time'),('Report','Flag calls and trace both range limits')]):
    y=334+15*j
    if j<4:line(7,y,7,y+15,grid,1)
    ax.plot(7,y,'o',mfc='white',mec=wine,mew=.95,ms=4.2)
    tx(19,y,name,8.55,ink,True);tx(57,y,desc,8.45)
lab(244,315,'F','Dominant arm in six libraries')
for i,r in enumerate(z):
    x=338+i*25+(6 if i>2 else 0)
    tx(x,334,r['sample'],8.6,muted,False,'center')
    for j,key in enumerate(keys):
        y=349+15*j
        v=float(r[key])
        ax.plot(x,y,marker='^' if v>0 else 'v',ms=6.1,mfc=wine if v>0 else 'white',mec=wine if v>0 else ink,mew=.95)
for j,s in enumerate(['Archive','Intact pool','Omit 24-nt 5p']):tx(261,349+15*j,s,8.5)
for x,arm,marker,fc,ec in [(305,'5p dominant','^',wine,wine),(392,'3p dominant','v','white',ink)]:
    ax.plot(x,396,marker=marker,ms=5.5,mfc=fc,mec=ec,mew=.95);tx(x+8,396,arm,8.3,muted)
out=Path(os.environ['MRA_PLOTS'])/'Fig1_workflow'
for ext in ['pdf','png','svg']:
    fig.savefig(out.with_suffix('.'+ext),dpi=600,metadata={'Date':None} if ext=='svg' else {'CreationDate':None} if ext=='pdf' else None)
