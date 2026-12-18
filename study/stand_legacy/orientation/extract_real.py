"""Sample real reads from the 48 archived ratiometric libraries, preserving insert qualities."""
import argparse, csv, gzip, hashlib, json, os, re, subprocess, sys, tempfile, time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
D=Path(__file__).resolve().parent
QC=D/'runs.tsv'
STUDY=D.parent/'study'
PER=125000
WINDOW=200000
def read(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def digest(path,algo='sha256'):
    h=hashlib.new(algo)
    with path.open('rb') as f:
        while s:=f.read(1<<20):h.update(s)
    return h.hexdigest()
def tsv(path,rows):
    with path.open('w',encoding='ascii',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def check(x,message):
    if not x:raise ValueError(message)
def windows(path,src,n,tool,srr):
    # Equally spaced blocks. Spot ordinals are one-based. Archive conventions are fixed in runs.tsv.
    starts=[1+(2*i+1)*n//8-WINDOW//2 for i in range(4)]
    if src=='NCBI_SRA':
        for lo in starts:
            p=subprocess.run([tool,'--split-spot','--skip-technical','-Z','-N',str(lo),'-X',str(lo+WINDOW-1),str(path)],capture_output=True,check=True)
            lines=p.stdout.splitlines()
            check(len(lines)==4*WINDOW,(srr,len(lines),lo))
            check(lines[0].split()[0]==f'@{srr}.{lo}'.encode() and lines[-4].split()[0]==f'@{srr}.{lo+WINDOW-1}'.encode(),(srr,lo,lines[0],lines[-4]))
            yield lo,lines
    else:
        check(src=='ENA_FASTQ',src)
        with gzip.open(path,'rb') as f:
            stream=zip(f,f,f,f)
            for lo in starts:
                from itertools import islice
                skip=lo-1 if lo==starts[0] else lo-previous-WINDOW
                coords=islice(stream,skip,skip+WINDOW)
                lines=[line.rstrip(b'\n\r') for record in coords for line in record]
                check(len(lines)==4*WINDOW,(srr,len(lines),lo))
                previous=lo
                yield lo,lines
def process(r,base,out,tool,targets):
    rid=r['SRR'];start=time.monotonic();p=out/(rid+'.fq')
    d=base/('fourN' if r['protocol']=='4N_B' else 'study')
    path=(d/'sra'/(rid+'.sra') if r['source']=='NCBI_SRA' else d/'cache'/(rid+'.fastq.gz')).resolve()
    meta=out/(rid+'.json')
    if meta.is_file() and p.is_file():
        info=json.loads(meta.read_text())
        if info['insert_sha256']==digest(p) and info['program_sha256']==digest(Path(__file__)):return info
    check(digest(path,'md5')==r['source_md5'],(rid,'archive digest mismatch'))
    n=int(r['records'])
    prefix=b'AGATCGGAAGAG' if r['protocol']=='NEBNext' else b'TGGAATTCTCGG'
    pad=4 if r['protocol']=='4N_B' else 0
    slices=[];counts=Counter();extras=Counter()
    with p.with_suffix('.tmp').open('wb',buffering=2**20) as f:
        for lo,lines in windows(path,r['source'],n,tool,rid):
            main=extra=adapter=short=bad=0
            for i in range(0,len(lines),4):
                head,seq,plus,qual=lines[i:i+4]
                check(head.startswith(b'@') and plus.startswith(b'+') and len(seq)==len(qual),(rid,lo,i))
                pos=seq.find(prefix)
                if pos<0:adapter+=1;continue
                if pos-2*pad<15:short+=1;continue
                s=seq[pad:pos-pad]
                if s.strip(b'ACGT'):bad+=1;continue
                q=qual[pad:pos-pad]
                check(len(s)==len(q) and len(s)>=15,'trimming failed')
                f.write(b'@'+rid.encode()+b'.'+str(lo+i//4).encode()+b'\n'+s+b'\n+\n'+q+b'\n')
                if 17<=len(s)<=30:
                    main+=1
                    if s in targets:counts[s]+=1
                else:
                    extra+=1
                    if s in targets:extras[s]+=1
                if main==PER:break
            total=i//4+1
            check(main==PER and main+extra+adapter+short+bad==total,(rid,lo,main,total))
            slices.append(dict(SRR=rid,start=lo,last=lo+i//4,examined=total,no_adapter=adapter,below_15=short,ambiguous=bad,main=main,extra=extra))
    p.with_suffix('.tmp').replace(p)
    info=dict(SRR=rid,insert_sha256=digest(p),program_sha256=digest(Path(__file__)),n_primary=4*PER,n_expanded=sum(v['main']+v['extra'] for v in slices),
              blocks=slices,primary={s.decode():counts[s] for s in sorted(targets)},extra={s.decode():extras[s] for s in sorted(targets)})
    meta.write_text(json.dumps(info,indent=2))
    print('extracted',rid,info['n_expanded'],round(time.monotonic()-start,1),flush=True)
    return info
def run():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--base',type=Path,default=D.parent)
    a.add_argument('--work',type=Path,default=D/'work')
    a.add_argument('--workers',type=int,default=4)
    a.add_argument('--tool',default='fastq-dump')
    opt=a.parse_args();opt.work.mkdir(exist_ok=True,parents=True)
    rows=read(QC)
    check(len(rows)==len({v['SRR'] for v in rows})==48,'run crosswalk')
    targets={v['sequence'].encode() for v in read(STUDY/'oligos.tsv')}
    check(len(targets)==334,'oligos')
    # Keep slow gzip reads interspersed with direct SRA seeks.
    with ProcessPoolExecutor(opt.workers) as e:
        jobs=[e.submit(process,v,opt.base,opt.work,opt.tool,targets) for v in rows]
        results=[f.result() for f in as_completed(jobs)]
    results.sort(key=lambda f:f['SRR'])
    tsv(D/'windows.tsv',[s for r in results for s in r['blocks']])
    tsv(D/'sampling.tsv',[{k:v for k,v in x.items() if k not in {'blocks','primary','extra'}} for x in results])
    tsv(D/'direct_counts.tsv',[dict(SRR=x['SRR'],sequence=s,primary=n,expanded=n+x['extra'][s]) for x in results for s,n in x['primary'].items()])
    ver=subprocess.run([opt.tool,'-V'],capture_output=True)
    cmd=(ver.stdout+ver.stderr).decode(errors='replace').strip().split()[-1]
    (D/'extract_meta.json').write_text(json.dumps(dict(fastq_dump=cmd,python=sys.version.split()[0],window=WINDOW,retained_per_block=PER,github_inputs='study/oligos.tsv and runs.tsv',source_list_sha256=digest(QC)),indent=2))
    print('done',len(results),flush=True)
if __name__=='__main__':run()
