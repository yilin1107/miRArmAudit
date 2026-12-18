"""Offline checks of published control tables. No FASTQ or executable dependency."""
from extract_real import D,QC,read,check,digest,STUDY,Counter
from align_real import reference
from math import log2,isclose
from statistics import mean
from collections import defaultdict
from pathlib import Path
import subprocess,sys,json
def check_set(deeper=False):
    pre='depth_' if deeper else ''
    depth=3000000 if deeper else 500000
    rows=read(QC)
    if deeper:rows=[r for r in rows if r['lab']=='Lab5' and r['protocol']=='TruSeq']
    ids={r['SRR'] for r in rows}
    meta={r['run_accession']:r for r in read(STUDY/'runs.tsv')}
    refs,form=reference()
    targets={s.decode() for s in form}
    other={s.decode() for s in refs.values()}-targets
    check(len(ids)==len(rows)==(8 if deeper else 48),'run IDs')
    files=read(D/(pre+'sampling.tsv'))
    checks={r['SRR']:r for r in files}
    check(set(checks)==ids and len(files)==len(ids),'sampling table')
    blocks=read(D/(pre+'windows.tsv'))
    check(len(blocks)==len(ids)*4,'windows')
    for r in rows:
        rid=r['SRR'];a=meta[rid];n=int(r['records'])
        check(a['read_count']==r['records'] and (r['protocol']+'.'+r['lab']+'.'+r['pool']) in a['experiment_title'],'sample mapping')
        check(len(checks[rid]['insert_sha256'])==64 and int(checks[rid]['n_primary'])==depth,'sampled digest and size')
        v=[b for b in blocks if b['SRR']==rid]
        check(len(v)==4 and sum(int(b['extra']) for b in v)+depth==int(checks[rid]['n_expanded']),'count totals')
        for i,b in enumerate(v):
            first=int(b['start']);last=int(b['last'])
            check(first==1+(2*i+1)*n//8-(500000 if deeper else 100000) and last<=n and int(b['main'])==depth//4,'window IDs')
            check(last-first+1==int(b['examined'])==sum(int(b[k]) for k in ['no_adapter','below_15','ambiguous','main','extra']),'dispositions')
            if i>0:check(int(v[i-1]['last'])<first,'window overlap')
    table=read(D/(pre+'counts.tsv'))
    xx={(r.get('scope','primary'),r['SRR'],r['sequence']):r for r in table}
    scopes=['primary'] if deeper else ['primary','expanded']
    check(len(xx)==len(table)==len(ids)*334*len(scopes),'count shape')
    extra=Counter();rc=Counter()
    if not deeper:
        for r in read(D/'other_references.tsv'):
            check(r['sequence'] in other,'off-panel reference')
            for m in ['both','forward']:extra[r['SRR'],r['scope'],m]+=int(r[m])
        for r in read(D/'reverse_routes.tsv'):
            s,t=r['direct_sequence'],r['assigned_sequence']
            check(s in targets and t in targets and s!=t and t==s.translate(str.maketrans('ACGT','TGCA'))[::-1] and r['policy']=='both','reverse assignment')
            rc[r['SRR'],r['scope']]+=int(r['reads'])
        proj=read(D/'direct_counts.tsv')
        check(len(proj)==334*48,'projection')
        for r in proj:
            for c in scopes:check(xx[c,r['SRR'],r['sequence']]['direct']==r[c],'direct projection')
    for c in scopes:
        for r in [v for v in read(D/('depth_qc.tsv' if deeper else 'alignment_qc.tsv')) if v.get('scope','primary')==c]:
            s=r['SRR'];method=r['policy']
            check(int(r['reads'])==int(checks[s]['n_'+c])==sum(int(r[k]) for k in ['unmapped','formulated','extra_ref']),'assignments')
            check(sum(int(xx[c,s,t][method]) for t in targets)==int(r['formulated']),'formulation counts')
            check(sum(int(xx[c,s,t]['direct']) for t in targets)==int(r['direct']),'direct counts')
            if method=='forward':check(int(r['reverse'])==int(r['perfect_rc'])==0,'forward flag')
            if not deeper:
                check(extra[s,c,method]==int(r['extra_ref']),'extra counts')
                if method=='both':check(rc[s,c]==int(r['perfect_rc']),'strand transfers')
    truth={r['pair']:r for r in read(STUDY/'truth_pairs.tsv')}
    pair_counts=read(D/(pre+'pairs.tsv'))
    check(len(pair_counts)==len(scopes)*43*len(rows)//8,'pair dimensions')
    for x in pair_counts:
        a=truth[x['pair']];c=x.get('scope','primary')
        check(abs(float(x['nominal'])-float(a['expected_log2_A_minus_B']))<1e-9,'expected effect')
        cell=[r for r in rows if r['lab']==x['lab'] and r['protocol']==x['protocol']]
        for m in ['direct','both','forward']:
            diff=0;low=10**8
            for pool,sgn in [('SynthA',1),('SynthB',-1)]:
                vv=[r['SRR'] for r in cell if r['pool']==pool]
                check(len(vv)==4,'pool size')
                for k,sign in [('seq5',1),('seq3',-1)]:
                    xk=[int(xx[c,s,a[k]][m]) for s in vv]
                    low=min(low,min(xk))
                    if low:diff+=sgn*sign*mean(map(log2,xk))
            check(low==int(x['minimum_'+m]),'minimum')
            if low:check(abs(float(x[m])-diff)<1e-9,'arm ratio')
            else:check(x[m]=='NA','nonestimable')
    print('Verified',len(ids),'runs,',len(table),'count rows,',len(pair_counts),'pair rows and',len(scopes),'length settings')
if __name__=='__main__':
    check_set()
    if (D/'depth_pairs.tsv').is_file():check_set(True)
    subprocess.run([sys.executable,str(D/'summarize.py'),'--check'],check=True)
