"""Run unmodified IsoMiRmap on 52 complete public count exports re-expanded to FASTQ."""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, sys, shutil, subprocess, tempfile, json, time, os
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
W=ROOT/'work'; ISO=W/'iso'; panel=ROOT.parent/'armcheck/data/panel.tsv'
SERIES=['GSE118125','GSE199533','GSE57780']
def tab(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,cols,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def records(source):
    base=ROOT.parent/'external_a'
    out=[]
    for series in SERIES:
        for r in tab(base/series/'audit.tsv'):
            r['series']=series
            r['path']=source/series/'counts'/(r['sample']+'.tsv')
            out.append(r)
    assert len(out)==52 and len({r['sample'] for r in out})==52
    return out
def expand(row,dest):
    path=row['path']
    assert sha(path)==row['sha256']
    n=0
    with path.open('rb') as src,dest.open('wb',buffering=2**20) as f:
        assert next(src).strip()==b'sequence\tcount'
        for i,line in enumerate(src):
            seq,count=line.strip().split(b'\t')
            count=int(count)
            assert 17<=len(seq)<=30 and count>0
            # Each copy carries the same source-row ID, preserving exact sequence multiplicity.
            # Both programs ignore IDs and quality scores. Synthetic Q40 fills the required field.
            record=b'@row%d\n'%i + seq+b'\n+\n'+b'I'*len(seq)+b'\n'
            if count>=16384:
                block=record*16384
                for j in range(count//16384):f.write(block)
            f.write(record*(count%16384))
            n+=count
    assert n==int(row['retained_reads'])
def iso_cmd(path):
    return [sys.executable,'-X','utf8',str(ISO/'IsoMiRmap.py'),'--m',str(ISO/'MappingBundles/miRBase'),'--p','trial',str(path)]
def read_iso(d,targets,n):
    out={};stats=[]
    for k in ['exclusive','ambiguous']:
        pref=d/('trial-IsoMiRmap_v5-'+k+'-isomiRs')
        meta=Path(str(pref)+'.countsmeta.txt').read_text().splitlines()[-1].split('\t')
        assert int(meta[0])==n
        total=0;tags=0
        with Path(str(pref)+'.expression.txt').open('rb') as f:
            for x in f:
                if x.startswith((b'##',b'License Plate')):continue
                tok=x.split(b'\t',9)
                if len(tok)<9 and not x.strip():continue
                s=tok[1].decode()
                b=int(tok[3]);total+=b;tags+=1
                if s in targets:
                    assert s not in out
                    out[s]=(b,k,tok[2].decode(),tok[8].decode())
        assert total==int(meta[1])
        stats.extend([total,tags])
    return out,stats
def eval_one(row):
    sid=row['sample']
    path=W/'runs'/sid
    path.mkdir(exist_ok=True,parents=True)
    if (path/'meta.json').is_file():return
    start=time.perf_counter()
    targets={r['sequence'] for r in tab(panel)}
    with tempfile.TemporaryDirectory(prefix='iso_public_') as td:
        d=Path(td)
        p=d/'reads.fastq'
        expand(row,p)
        with (path/'run.log').open('w') as log:
            subprocess.run(iso_cmd(p),cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True)
        out,stats=read_iso(d,targets,int(row['retained_reads']))
        write(path/'counts.tsv','sequence count category type mature_meta',([s,*out[s]] for s in sorted(out)))
        result=dict(series=row['series'],sample=sid,total=int(row['retained_reads']),input_sha256=row['sha256'],panel_sha256=sha(panel),fastq_sha256=sha(p),exclusive=stats[0],exclusive_tags=stats[1],ambiguous=stats[2],ambiguous_tags=stats[3],hits=len(out))
        (path/'meta.json').write_text(json.dumps(result))
        print(sid,result['total'],len(out),round(time.perf_counter()-start,1),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=ROOT.parent/'external_a')
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    rows=sorted(records(args.source.resolve()),key=lambda r:-int(r['retained_reads']))
    with ProcessPoolExecutor(args.workers) as pool:list(pool.map(eval_one,rows))
