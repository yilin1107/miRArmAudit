"""Generate synthetic target assignments from complete single-end FASTQ records."""
from get_reads import D,read,subset,md5,CACHE
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,gzip,json,subprocess,tempfile,time,csv,os,hashlib
OUT=D/'counts'
SRA=D/'sra'
ADAPT={'TruSeq':b'TGGAATTCTCGG','NEBNext':b'AGATCGGAAGAG'}
def write(p,header,rows):
    with p.open('w',encoding='ascii',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)
def scan(inp,r,src,hashcode):
    targets={x['sequence'].encode():0 for x in read(D/'oligos.tsv')}
    assert len(targets)==334
    prefix=ADAPT[r['method']];n,missing,outs,bad,keep=0,0,0,0,0
    for h in inp:
        seq=next(inp).rstrip(b'\r\n')
        plus=next(inp)
        q=next(inp).rstrip(b'\r\n')
        if h[:1]!=b'@' or plus[:1]!=b'+' or len(q)!=len(seq):raise ValueError(f'Invalid FASTQ record {n}')
        n+=1
        k=seq.find(prefix)
        if k<0:missing+=1;continue
        if k<17 or k>30:outs+=1;continue
        s=seq[:k]
        if s in targets:targets[s]+=1
        elif s.strip(b'ACGT'):bad+=1;continue
        keep+=1
    assert n==int(r['read_count']) and n==keep+bad+outs+missing
    rid=r['run_accession']
    path=OUT/(rid+'.tsv')
    write(path,['sequence','count'],[(k.decode(),v) for k,v in sorted(targets.items())])
    row=dict(sample=rid,records=n,retained=keep,no_adapter=missing,outside_length=outs,ambiguous=bad,
             source=src,source_md5=hashcode,method=r['method'],lab=r['lab'],pool=r['pool'],adapter=prefix.decode(),
             assigned=sum(targets.values()),target_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    assert sum(targets.values())<=keep
    (OUT/(rid+'.json')).write_text(json.dumps(row,indent=2))
    return row
def process(r,tool):
    rid=r['run_accession']
    p=CACHE/(rid+'.fastq.gz');a=SRA/(rid+'.sra')
    if p.exists():
        assert md5(p)==r['fastq_md5']
        with gzip.open(p,'rb') as f:return scan(f,r,'ENA_FASTQ',r['fastq_md5'])
    if a.exists():
        info=json.loads((SRA/(rid+'.json')).read_text())
        assert info['accession']==rid and md5(a)==info['md5']
        with tempfile.TemporaryDirectory(dir=D) as directory:
            loc=Path(directory)
            os.link(a,loc/a.name)
            subprocess.run([tool,'--threads','2','-o',rid+'.fastq','./'+a.name],cwd=loc,check=True)
            with (loc/(rid+'.fastq')).open('rb',buffering=2**20) as f:return scan(f,r,'NCBI_SRA',info['md5'])
    raise FileNotFoundError(rid)
def run(args):
    OUT.mkdir(exist_ok=True)
    done={};jobs={};start=time.time()
    with ProcessPoolExecutor(args.workers) as pool:
        while len(done)<32:
            for r in subset():
                rid=r['run_accession']
                if rid in done or rid in jobs:continue
                if (OUT/(rid+'.json')).exists():
                    row=json.loads((OUT/(rid+'.json')).read_text())
                    assert hashlib.sha256((OUT/(rid+'.tsv')).read_bytes()).hexdigest()==row['target_sha256']
                    done[rid]=row;continue
                if (CACHE/(rid+'.fastq.gz')).exists() or (SRA/(rid+'.sra')).exists():
                    jobs[rid]=pool.submit(process,r,args.tool);print('start',rid,flush=True)
            for rid in list(jobs):
                if jobs[rid].done():
                    row=jobs.pop(rid).result();done[rid]=row
                    print('done',rid,row['records'],row['retained'],row['assigned'],flush=True)
            if len(done)==32 or (not jobs and time.time()-start>=args.wait):break
            time.sleep(4)
    if done:write(D/'qc.tsv',list(next(iter(done.values()))),[list(done[r].values()) for r in sorted(done)])
    if len(done)!=32:raise RuntimeError(f'{len(done)} runs processed. Resume after remaining archives arrive.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tool',default='fasterq-dump')
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--wait',type=int,default=0)
    run(p.parse_args())
