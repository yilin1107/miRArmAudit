"""Compare ratios on the exact same archive–pool–miRDeep2 triple intersection, in public studies only."""
import argparse
from pathlib import Path
from statistics import median
from math import log2
from run_iso import ROOT,tab,write,SERIES,sha

def get_audit(base,s,ids):
    p=base/s/'counts.tsv'
    if p.is_file():
        rows=tab(p)
        return {(r['sample'],r['pair'],r['arm'],r['rule']):int(r['count']) for r in rows if r['rule'] in {'archive','pool'}}
    tags={}
    for r in tab(ROOT.parent/'armcheck/data/panel.tsv'):
        if r['rule'] in {'archive','pool'}:
            tags.setdefault((r['pair'],r['arm'],r['rule']),set()).add(r['sequence'])
    obs={}
    for i in ids:
        z={r['sequence']:int(r['count']) for r in tab(base/s/(i+'.tsv'))}
        for key,seqs in tags.items():obs[(i,*key)]=sum(z.get(q,0) for q in seqs)
    return obs
def run(args):
    stats=[];details=[];replay=[]
    rules=('archive','pool','miRDeep2')
    for s in SERIES:
        ids=sorted(t['sample'] for t in tab(ROOT.parent/'external_a'/s/'audit.tsv'))
        if args.deep_dir:
            data=tab(args.deep_dir/s/'aligned.tsv')
            for x in data:replay.append((s,x['sample'],x['pair'],x['arm'],x['count']))
        else:
            data=[v for v in tab(ROOT/'mirdeep_projected.tsv') if v['series']==s]
        obs=get_audit(args.inputs,s,ids)
        obs.update({(r['sample'],r['pair'],r['arm'],'miRDeep2'):int(r['count']) for r in data})
        assert {r['sample'] for r in data}==set(ids)
        allpairs=sorted(set(k[1] for k in obs))
        assert len(allpairs)==72 and len(data)==len(ids)*71*2
        eligible={k:{p for p in allpairs if min(obs.get((i,p,a,k),0) for i in ids for a in ('5p','3p'))>=10} for k in rules}
        matched=sorted(set.intersection(*eligible.values()))
        assert set(matched)==eligible['archive']&eligible['pool']
        t=[]
        for p in matched:
            point=[]
            for i in ids:
                y=[log2(obs[i,p,'5p',k]/obs[i,p,'3p',k]) for k in rules]
                point.append(y)
            a,b,d=zip(*point)
            discrep=[(u,v,w) for u,v,w in point if u*v<0]
            details.append([s,p,len(ids),len(discrep),sum(u*w>0 for u,v,w in discrep),sum(v*w>0 for u,v,w in discrep),sum(w==0 for _,_,w in discrep)])
            t+=point
        for i,k in enumerate(rules[:2]):
            stats.append([s,k,len(ids),len(matched),len(t),median(abs(v[i]-v[2]) for v in t),sum(v[i]*v[2]<0 for v in t),sum(v[i]*v[2]==0 for v in t)])
    if args.deep_dir:write(ROOT/'mirdeep_projected.tsv','series sample pair arm count',replay)
    write(ROOT/'mirdeep_matched.tsv','series rule libraries common_pairs observations median_abs_log2_difference opposite ties',stats)
    write(ROOT/'mirdeep_drivers.tsv','series pair libraries archive_pool_disagree deep_matches_archive deep_matches_pool deep_ties',details)
    for row in stats:print(*row)
    for s in SERIES:
        print(s,'discordances',*[sum(r[j] for r in details if r[0]==s) for j in [3,4,5,6]])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,default=ROOT.parent/'projection',help='Study results or distributed count projections')
    p.add_argument('--deep-dir',type=Path,help='Optional comparison/work with newly calculated miRDeep2 outputs')
    run(p.parse_args())
