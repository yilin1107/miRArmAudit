"""Generate matched calibration and complementary-oligo estimates from public synthetic library tables."""
from extract_real import D,QC,STUDY,tsv,read,check,digest,Counter
from pathlib import Path
from statistics import mean, median
from itertools import product
from math import log2
from collections import defaultdict
from tempfile import TemporaryDirectory
import argparse
METHODS=['direct','both','forward']
RC=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def p90(v):
    z=sorted(v);y=.9*(len(z)-1);i=int(y)
    return z[i]+(z[min(i+1,len(z)-1)]-z[i])*(y-i)
def effect(y):
    return mean(y[:4])-mean(y[4:])
def evaluate(out):
    meta=sorted(read(QC),key=lambda r:(r['lab'],r['protocol'],r['pool'],int(r['replicate'])))
    pairs=read(STUDY/'truth_pairs.tsv')
    ref={r['sequence']:r['ratio.seqID'] for r in read(STUDY/'oligos.tsv')}
    check(len(meta)==48 and len(pairs)==43 and len(ref)==334,'shape')
    libs=defaultdict(list)
    for r in meta:libs[r['lab'],r['protocol']].append(r)
    x=read(D/'counts.tsv')
    counts={(r['scope'],r['SRR'],r['sequence']):{k:int(r[k]) for k in METHODS} for r in x}
    check(len(counts)==len(x)==2*48*334,'count rows')
    route=[];results=[];summary=[];contrasts=[]
    for scope in ['primary','expanded']:
        for (lab,kit),cell in libs.items():
            check([r['pool'] for r in cell]==['SynthA']*4+['SynthB']*4 and len({r['SRR'] for r in cell})==8,'design')
            for r in cell:
                for a,b in [(s,RC(s)) for s in ref if s<RC(s) and RC(s) in ref]:
                    v=dict(scope=scope,lab=lab,protocol=kit,pool=r['pool'],SRR=r['SRR'],target=ref[a],partner=ref[b])
                    for k in METHODS:
                        n=counts[scope,r['SRR'],a][k];m=counts[scope,r['SRR'],b][k]
                        v[k+'_target']=n;v[k+'_partner']=m;v[k+'_share']=n/(n+m) if n+m else 'NA'
                    route.append(v)
            for p in pairs:
                nominal=log2((float(p['A5'])/float(p['B5']))/(float(p['A3'])/float(p['B3'])))
                check(abs(nominal-float(p['expected_log2_A_minus_B']))<1e-8,'nominal')
                v=dict(scope=scope,lab=lab,protocol=kit,pair=p['pair'],nominal=nominal,
                       flagged=int(any(RC(p[a])!=p[a] and RC(p[a]) in ref for a in ['seq5','seq3'])))
                for k in METHODS:
                    values=[(counts[scope,r['SRR'],p['seq5']][k],counts[scope,r['SRR'],p['seq3']][k]) for r in cell]
                    v['minimum_'+k]=min(min(s) for s in values)
                    if not v['minimum_'+k]:
                        for field in [k,'AE_'+k,'opposite_'+k,'loo_min_'+k,'loo_max_'+k]:v[field]='NA'
                        continue
                    z=[log2(a/b) for a,b in values]
                    y=effect(z)
                    v[k]=y;v['AE_'+k]=abs(y-nominal)
                    v['opposite_'+k]=int(y*nominal<0) if abs(nominal)>1e-12 else 'NA'
                    loo=[mean(x for j,x in enumerate(z[:4]) if j!=i)-mean(x for j,x in enumerate(z[4:],4) if j!=i) for i in range(8)]
                    v['loo_min_'+k]=min(loo);v['loo_max_'+k]=max(loo)
                v['minimum']=min(v['minimum_'+k] for k in METHODS)
                v['minimum_aligned']=min(v['minimum_both'],v['minimum_forward'])
                results.append(v)
        rows=[r for r in results if r['scope']==scope]
        for family,field,methods in [('three','minimum',METHODS),('aligned','minimum_aligned',METHODS[1:])]:
            for cut in [1,10,25]:
                available=[r for r in rows if r[field]>=cut]
                sets=Counter(r['pair'] for r in available)
                fixed=[r for r in available if sets[r['pair']]==6]
                for name,group in [('per_setting',available),('all_six',fixed)]:
                    for subset,g in [('all',group),('RC',[r for r in group if r['flagged']]),('other',[r for r in group if not r['flagged']])]:
                        if not g:continue
                        totals={}
                        for k in methods:
                            z=[r['AE_'+k] for r in g]
                            valid=[r for r in g if r['opposite_'+k]!='NA']
                            summary.append(dict(scope=scope,methods=family,cut=cut,support=name,subset=subset,method=k,
                                                pairs=len(set(r['pair'] for r in g)),estimates=len(g),median_AE=median(z),p90_AE=p90(z),
                                                mean_AE=mean(z),max_AE=max(z),nonzero=len(valid),opposite=sum(r['opposite_'+k] for r in valid)))
                        delta=[r['AE_forward']-r['AE_both'] for r in g]
                        contrasts.append(dict(scope=scope,methods=family,cut=cut,support=name,subset=subset,estimates=len(delta),median_delta_AE=median(delta),
                                            improved=sum(d< -1e-10 for d in delta),tied=sum(abs(d)<=1e-10 for d in delta),worse=sum(d>1e-10 for d in delta),
                                            observed_sign_changed=sum(r['forward']*r['both']<0 for r in g)))
    tsv(out/'pairs.tsv',results);tsv(out/'summary.tsv',summary);tsv(out/'dyads.tsv',route);tsv(out/'paired_errors.tsv',contrasts)
def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check',action='store_true',help='Compare all four derived tables against a new run.')
    if ap.parse_args().check:
        with TemporaryDirectory() as temp:
            root=Path(temp)
            evaluate(root)
            for p in root.glob('*.tsv'):
                a,b=read(p),read(D/p.name)
                check(len(a)==len(b),p.name)
                for x,y in zip(a,b):
                    for k,val in x.items():
                        if val!=y[k]:check(abs(float(val)-float(y[k]))<1e-9,(p.name,k))
                print('checked',p.name,len(a))
    else:evaluate(D)
if __name__=='__main__':run()
