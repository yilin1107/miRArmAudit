"""Evaluate defined measurement rules on matched libraries. Timings use equal input sizes."""
from figures import *
from matplotlib.ticker import NullLocator
def get(name):return tab(D/'comparators'/(name+'.tsv'))
s=get('iso_sequences').query("subset=='all'").set_index('series').loc[ds]
u=get('iso_arm_summary')
p=u.query("reconstruction=='sequence_and_arm'").set_index('series').loc[ds]
e=u.query("reconstruction=='exclusive_only'").set_index('series').loc[ds]
m=get('mirdeep_matched').pivot(index='series',columns='rule',values='median_abs_log2_difference').loc[ds]
g=get('mirdeep_drivers').groupby('series').sum(numeric_only=True).loc[ds]
t=table(48).query("series=='ALL'").set_index(['tool','metric'])
f=fig(5.84)
titles=['Plasma (30)','Plasma (13)','Thyroid (9)']
support=get('mirdeep_matched').query("rule=='pool'").set_index('series').loc[ds]
assert support.common_pairs.tolist()==[3,4,30]
label(f,.008,.99,'A','Agreement with IsoMiRmap for detected sequences')
a=f.add_axes([.357,.762,.25,.12])
for x,title in zip([.09,.243,.482,.734,.906],['Study','Identical counts','Ambiguous origin (%)','Identical ratios','Reversals after\nexclusion']):
    text(f,x,.917 if x==.906 else .908,title,8.45,ink,False,'center')
for j,n in enumerate(ds):
    y=.762+.12*(2.5-j)/3
    text(f,.045,y,n,8.7)
    assert s.shared_identical[n]==s.positive_cells[n] and p.equal_ratio[n]==p.observations[n]
    text(f,.243,y,f'{s.shared_identical[n]:,} / {s.positive_cells[n]:,}',8.5,ink,False,'center')
    text(f,.734,y,f'{p.equal_ratio[n]} / {p.observations[n]}',8.5,ink,False,'center')
    text(f,.906,y,f'{e.opposite[n]} / {e.observations[n]}',8.5,ink,False,'center')
    v=s.ambiguous_cells[n]/s.positive_cells[n]*100
    a.barh(2-j,v,height=.32,color=wine)
    a.text(v+.2,2-j,f'{v:.2f}',ha='left',va='center',size=8.2)
a.set(xlim=(0,8.7),xticks=[0,2,4,6,8],yticks=[],ylim=(-.5,2.5))
a.tick_params(labelsize=8)
label(f,.008,.69,'B','Arm ratios compared with miRDeep2')
label(f,.529,.69,'C','Dominant arm called by miRDeep2')
a=f.add_axes([.143,.422,.307,.17])
b=f.add_axes([.661,.422,.307,.17])
for j,n in enumerate(ds):
    connect(a,m.archive[n],m.pool[n],2-j,ink,wine)
    a.text(-.035,2-j-.11,str(int(support.at[n,'common_pairs']))+' pairs',transform=a.get_yaxis_transform(),ha='right',va='top',size=7.8,color=muted)
    r=g.loc[n];total=r.archive_pool_disagree
    assert total==r.deep_matches_archive+r.deep_matches_pool
    frac=r.deep_matches_pool/total
    b.barh(2-j,frac,height=.49,color=wine)
    b.barh(2-j,1-frac,height=.49,left=frac,edgecolor=ink,color='white',lw=.6)
    b.text(frac*.5,2-j,f'{int(r.deep_matches_pool)} / {int(total)}',size=8.35,ha='center',va='center',color='white')
for ax in [a,b]:
    ax.set(ylim=(-.5,2.5),yticks=[2,1,0],yticklabels=titles);openplot(ax)
a.set_yticks([2.13,1.13,.13],titles)
a.set(xlim=(0,1.22),xticks=np.arange(0,1.21,.3),xlabel='Median absolute difference (log₂)')
b.set(xlim=(0,1),xticks=[0,.25,.5,.75,1],xticklabels=['0','25','50','75','100'],xlabel='Agreement when archive and pool differ (%)')
for ax,handles in [(a,[Line2D([],[],marker=k,mfc=c,mec=o,lw=0,ms=5,label=l) for k,c,o,l in [('s','white',ink,'Archive'),('o',wine,wine,'Pool')]]),(b,[Patch(color=wine,label='Pool'),Patch(facecolor='white',ec=ink,lw=.6,label='Archive')])]:
    ax.legend(handles=handles,ncol=2,loc='lower center',bbox_to_anchor=(.5,1.015),borderaxespad=0,handletextpad=.4,handlelength=1.1,columnspacing=1.5)
label(f,.008,.316,'D','Matched screens on the same projected counts')
x=[.042,.257,.420,.585,.746,.914]
for j,c in enumerate(['Series','Affected / eligible','Tests','Events','Wall time (s)','Peak RAM (MiB)']):
    text(f,x[j],.259,c,8.5,muted,False,'center' if j else 'left')
rule(f,.042,.988,.237)
t=table(83).set_index(['series','mode'])
for j,n in enumerate(ds):
    a,b=[t.loc[(n,v)] for v in ('local-top1','all')]
    assert a.affected==b.affected and a.observations==b.observations and a.repeats==b.repeats==6
    y=.208-.052*j
    text(f,x[0],y,n,8.55)
    text(f,x[1],y,f'{a.affected} / {a.observations}',8.5,ink,False,'center')
    for xx,key,fmt in zip(x[2:],['tests','events','wall_s_median','peak_MiB_median'],[',d','d','.3f','.1f']):
        text(f,xx-.009,y,format(a[key],fmt),8.55,ink,False,'right')
        text(f,xx,y,'/',8,muted,False,'center')
        text(f,xx+.009,y,format(b[key],fmt),8.55,wine,True,'left')
rule(f,.042,.988,.079)
text(f,.044,.038,'Each comparison shows',8.5)
text(f,.24,.038,'local top 1',8.5,ink,True)
text(f,.335,.038,'/',8.5)
text(f,.349,.038,'full scan',8.5,wine,True)
text(f,.98,.038,'Six runs per series and mode, miRArmAudit 0.4.0',8.1,muted,False,'right')
finish(f,'Fig4_tools')
