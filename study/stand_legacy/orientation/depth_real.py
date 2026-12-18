"""Post hoc depth check on all eight Lab5 TruSeq runs, using the same paired alignment pipeline."""
from extract_real import D, QC,STUDY,read,tsv,check,digest,process
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import extract_real as ex, argparse, subprocess, json,sys, tempfile, shutil
DEPTH=3000000
def sample(r,base,out,tool,targets):
    ex.PER=DEPTH//4
    ex.WINDOW=1000000
    result=process(r,base,out,tool,targets)
    check(result['n_primary']==DEPTH,'Depth mismatch, use a separate work directory')
    return result
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('task',choices=['extract','align','summarize'])
    ap.add_argument('--tool',default='fastq-dump')
    ap.add_argument('--base',type=Path,default=D.parent)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--wait',type=int,default=0)
    ap.add_argument('--work',type=Path,default=D/'deep_work')
    p=ap.parse_args()
    rows=[v for v in read(QC) if v['lab']=='Lab5' and v['protocol']=='TruSeq']
    check(len(rows)==8 and all(s['source']=='NCBI_SRA' for s in rows),'subset')
    out=p.work.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if p.task=='extract':
        oligos={x['sequence'].encode() for x in read(STUDY/'oligos.tsv')}
        with ProcessPoolExecutor(p.jobs) as pool:
            runs=[pool.submit(sample,r,p.base,out,p.tool,oligos) for r in rows]
            results=sorted([x.result() for x in as_completed(runs)],key=lambda r:r['SRR'])
        tsv(D/'depth_windows.tsv',[b for r in results for b in r['blocks']])
        tsv(D/'depth_sampling.tsv',[{k:v for k,v in r.items() if k not in {'blocks','primary','extra'}} for r in results])
    if p.task=='align':
        from align_real import run_one,FA,PIN
        v=subprocess.check_output(['bowtie2','--version']).decode().splitlines()[0].split()[-1]
        check(v==json.loads((D/'alignment_meta.json').read_text())['bowtie2'] and digest(FA)==PIN,'source version')
        with tempfile.TemporaryDirectory(prefix='mir_depth_') as td:
            root=Path(td)
            shutil.copyfile(FA,root/'combined.fa')
            subprocess.run(['bowtie2-build','--quiet','combined.fa','combined'],cwd=root,check=True)
            with ProcessPoolExecutor(p.jobs) as pool:
                tasks=[pool.submit(run_one,r['SRR'],out,root,4,v,p.wait) for r in rows]
                check(len({t.result() for t in as_completed(tasks)})==8,'depth run count')
    if p.task=='summarize':
        from summarize import log2,mean,effect
        counts=[];result=[];flow=[]
        for r in rows:
            rid=r['SRR'];x=json.loads((out/(rid+'.json')).read_text());y=json.loads((out/(rid+'.alignment.json')).read_text())
            check(x['insert_sha256']==y['input'] and x['n_primary']==DEPTH,'insert crosswalk')
            for k in ['both','forward']:
                a=y[k][0]['flow']
                check(a['reads']==DEPTH,'depth')
                flow.append(dict(SRR=rid,policy=k,**{field:a.get(field,0) for field in ['reads','direct','formulated','extra_ref','unmapped','reverse','different_from_direct','perfect_rc']}))
            for seq,n in x['primary'].items():counts.append(dict(SRR=rid,sequence=seq,direct=n,both=y['both'][0]['counts'].get(seq,0),forward=y['forward'][0]['counts'].get(seq,0)))
        tsv(D/'depth_counts.tsv',counts);tsv(D/'depth_qc.tsv',flow)
        by={(x['SRR'],x['sequence']):x for x in counts}
        rows.sort(key=lambda r:(r['pool'],int(r['replicate'])))
        for pair in read(STUDY/'truth_pairs.tsv'):
            truth=float(pair['expected_log2_A_minus_B'])
            item=dict(lab='Lab5',protocol='TruSeq',pair=pair['pair'],nominal=truth,reads_per_library=DEPTH)
            for m in ['direct','both','forward']:
                z=[(by[r['SRR'],pair['seq5']][m],by[r['SRR'],pair['seq3']][m]) for r in rows]
                low=min(min(a) for a in z)
                item['minimum_'+m]=low
                t=[log2(a/b) for a,b in z] if low else []
                item[m]=effect(t) if t else 'NA'
                item['AE_'+m]=abs(effect(t)-truth) if t else 'NA'
                loo=[mean(a for j,a in enumerate(t[:4]) if i!=j)-mean(a for j,a in enumerate(t[4:],4) if i!=j) for i in range(8)] if t else []
                item['loo_min_'+m]=min(loo) if t else 'NA';item['loo_max_'+m]=max(loo) if t else 'NA'
            item['minimum_aligned']=min(item['minimum_both'],item['minimum_forward'])
            result.append(item)
            if pair['pair']=='hsa-miR-3184':print(item)
        tsv(D/'depth_pairs.tsv',result)
if __name__=='__main__':main()
