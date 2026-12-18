"""Match positive exact sequence observations between miRArmAudit and IsoMiRmap. No double counting."""
import argparse,json,re
from collections import defaultdict
from statistics import median
from math import log2
from pathlib import Path
from run_iso import ROOT,W,panel,SERIES,records,tab,write,sha
def prepare(results):
    targets=set(r['sequence'] for r in tab(panel))
    out=[];qc=[]
    for g in SERIES:
        inputs={x['sample']:x for x in tab(ROOT.parent/'external_a'/g/'audit.tsv')}
        a={x['sample']:x for x in tab(results/g/'qc.tsv')}
        audit=defaultdict(dict)
        for r in tab(results/g/'inserts.tsv'):
            j,s,k=r['sample'],r['sequence'],int(r['count'])
            assert audit[j].setdefault(s,k)==k
        assert set(audit)==set(a)==set(inputs)
        for sample,v in sorted(audit.items()):
            assert set(v)==targets
            d=W/'runs'/sample
            meta=json.loads((d/'meta.json').read_text())
            iso={r['sequence']:r for r in tab(d/'counts.tsv')}
            assert v.keys()>=iso.keys() and len(iso)==meta['hits']
            assert inputs[sample]['sha256']==a[sample]['sha256']==meta['input_sha256']
            assert meta['panel_sha256']==sha(panel)
            assert int(inputs[sample]['retained_reads'])==int(a[sample]['reads'])==meta['total']
            assert all(v[s]>0 for s in iso)
            qc.append([g,sample,*[meta[k] for k in ('total','input_sha256','panel_sha256','fastq_sha256','exclusive','exclusive_tags','ambiguous','ambiguous_tags','hits')]])
            for seq,n in sorted(v.items()):
                if not n:continue
                row=iso.get(seq,{})
                ids='|'.join(sorted(set(re.findall('MIMAT[0-9]+',row.get('mature_meta','')))))
                out.append([g,sample,seq,n,row.get('count','NA'),row.get('category','unreported'),row.get('type','NA'),ids or 'none'])
    write(ROOT/'iso_public.tsv','series sample sequence audit_count iso_count iso_category iso_type iso_mimat',out)
    write(ROOT/'iso_library_qc.tsv','series sample reads count_sha256 panel_sha256 fastq_sha256 exclusive_reads exclusive_tags ambiguous_reads ambiguous_tags targets_returned',qc)
def run():
    sets=defaultdict(set)
    ids={(t['pair'],t['arm']):t['MIMAT'] for t in tab(panel.with_name('accessions.tsv'))}
    for r in tab(panel):
        if r['rule']=='pool':sets[r['pair'],r['arm']].add(r['sequence'])
    total=[];positive=[];redistribute=[];omissions=[];core=tab(ROOT/'iso_public.tsv')
    qc=tab(ROOT/'iso_library_qc.tsv')
    for g in SERIES:
        samples=sorted(r['sample'] for r in qc if r['series']==g)
        data={(r['sample'],r['sequence']):r for r in core if r['series']==g}
        for record in [r for r in qc if r['series']==g]:
            j=record['sample']
            assert sum(s==j and r['iso_count']!='NA' for (s,t),r in data.items())==int(record['targets_returned'])
        for scope in ['all','pool']:
            targets={r['sequence'] for r in tab(panel) if scope=='all' or r['rule']=='pool'}
            obs=[r for (j,s),r in data.items() if s in targets]
            hits=[r for r in obs if r['iso_count']!='NA']
            positive.append([g,scope,len(samples),len(targets),len(obs),len(hits),sum(t['iso_count']==t['audit_count'] for t in hits),sum(t['iso_category']=='ambiguous' for t in hits),sum(int(r['audit_count']) for r in obs),sum(int(r['audit_count']) for r in hits)])
        for s in sorted(set(seq for (_,seq),r in data.items() if r['iso_count']=='NA')):
            x=[int(r['audit_count']) for (_,seq),r in data.items() if seq==s and r['iso_count']=='NA']
            omissions.append([g,s,len(x),sum(x)])
        for key,strings in sorted(sets.items()):
            for s in sorted(strings):
                rows=[data[j,s] for j in samples if (j,s) in data]
                n=sum(int(r['audit_count']) for r in rows)
                hits=[t for t in rows if t['iso_count']!='NA']
                same=[t for t in hits if ids[key] in t['iso_mimat'].split('|')]
                redistribute.append([g,*key,ids[key],s,len(rows),n,len(hits),len(same),sum(int(r['iso_count']) for r in same)])
        for policy in ['sequence','sequence_and_arm','exclusive_only']:
            def read(k,a,s,t):
                r=data.get((k,t))
                if not r:return 0
                if s=='audit':return int(r['audit_count'])
                if r['iso_count']=='NA':return 0
                if policy=='exclusive_only' and r['iso_category']!='exclusive':return 0
                if policy=='sequence_and_arm' and ids[a] not in r['iso_mimat'].split('|'):return 0
                return int(r['iso_count'])
            z={}
            for rule in ['audit','iso']:
                d={};z[rule]=d
                for p in sorted(set(k[0] for k in sets)):
                    cells=[tuple(sum(read(k,(p,a),rule,t) for t in sets[p,a]) for a in ('5p','3p')) for k in samples]
                    if min(min(c) for c in cells)>=10:d[p]=[log2(n/m) for n,m in cells]
            common=sorted(z['audit'].keys()&z['iso'].keys())
            pairwise=[(x,y) for p in common for x,y in zip(z['audit'][p],z['iso'][p])]
            total.append([g,policy,len(z['audit']),len(z['iso']),len(common),len(pairwise),sum(x==y for x,y in pairwise),sum(x*y<0 for x,y in pairwise),sum(x*y==0 for x,y in pairwise),median(abs(x-y) for x,y in pairwise)])
    write(ROOT/'iso_sequences.tsv','series subset libraries target_strings positive_cells iso_returned shared_identical ambiguous_cells positive_reads shared_reads',positive)
    write(ROOT/'iso_arm_summary.tsv','series reconstruction eligible_audit eligible_iso common_pairs observations equal_ratio opposite ties median_abs_log2_difference',total)
    write(ROOT/'iso_target_summary.tsv','series pair arm MIMAT sequence observed_samples audit_reads iso_samples iso_mimat_samples iso_mimat_reads',redistribute)
    write(ROOT/'iso_unreported.tsv','series sequence observations reads',omissions)
    for r in positive+total:print(*r)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,help='Regenerate intermediate target tables from full runs and v3 result directories')
    x=p.parse_args()
    if x.results:prepare(x.results)
    run()
