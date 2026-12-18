"""Controlled alignments for actual inserts. Linux with Python 3.10+, bowtie2 and bowtie2-build."""
from extract_real import D,QC,STUDY,tsv,read,check,digest,Counter,Path
import subprocess,sys,hashlib,shutil,argparse,tempfile,time,json,os
from concurrent.futures import ProcessPoolExecutor,as_completed
FA=D.parent/'combined_control'/'20160915_SPIKE-IN_SYNTHETIC_POOL_FULL_CORRECTED.fa'
PIN='2d1cef495d8dfe345bb45aac82b63ed9b0bc64bff54f321c8b99f45ce583ae7f'
TR=bytes.maketrans(b'ACGT',b'TGCA')
def reference():
    check(digest(FA)==PIN,'combined FASTA hash')
    refs={}
    for line in FA.read_bytes().splitlines():
        if line.startswith(b'>'):
            label=line[1:].strip();refs[label]=b''
        else:refs[label]+=line.strip()
    check(len(refs)==len(set(refs.values()))==1237,'combined index length')
    form={r['sequence'].encode():r['new.seqID'].encode() for r in read(STUDY/'oligos.tsv')}
    check(len(form)==334 and all(refs[k]==s for s,k in form.items()),'oligo identifiers')
    return refs,form
def run_one(rid,base,scratch,threads,version,timeout):
    t=time.monotonic()
    dest=base/(rid+'.alignment.json')
    if dest.is_file():
        d=json.loads(dest.read_text())
        if d['script']==digest(Path(__file__)) and d['version']==version and d['input']==digest(base/(rid+'.fq')):return rid
    while not (base/(rid+'.json')).is_file():
        if time.monotonic()-t>timeout:raise TimeoutError(rid)
        time.sleep(1)
    meta=json.loads((base/(rid+'.json')).read_text())
    refs,form=reference()
    with tempfile.TemporaryDirectory(dir=scratch) as tmpd:
        tmp=Path(tmpd)
        fq=tmp/'reads.fq'
        shutil.copyfile(base/(rid+'.fq'),fq)
        check(digest(fq)==meta['insert_sha256'],(rid,'input hash differs'))
        result={'script':digest(Path(__file__)),'version':version,'input':meta['insert_sha256'],'SRR':rid}
        for policy,option in [('both',[]),('forward',['--norc'])]:
            cmd=['bowtie2','-p',str(threads),'--reorder','-x','../combined','-U','reads.fq',*option]
            hits=[Counter(),Counter()]
            check_exact=[Counter(),Counter()]
            flows=[Counter(),Counter()]
            routes=[Counter(),Counter()]
            hh=hashlib.sha256()
            with (tmp/'log').open('wb') as log:
                with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,cwd=tmp,bufsize=1024*1024) as proc:
                    for line in proc.stdout:
                        if line[0]==64:continue
                        fields=line.split(b'\t',11)
                        flag=int(fields[1]);key=fields[2]
                        seq=fields[9];qual=fields[10].rstrip(b'\r\n')
                        if flag not in {0,4,16} or (flag==16 and policy=='forward'):raise ValueError((rid,flag))
                        if flag==16:seq=seq.translate(TR)[::-1];qual=qual[::-1]
                        hh.update(b'@'+fields[0]+b'\n'+seq+b'\n+\n'+qual+b'\n')
                        subset=0 if 17<=len(seq)<=30 else 1
                        c=flows[subset]
                        c['reads']+=1
                        if seq in form:check_exact[subset][seq]+=1;c['direct']+=1
                        if flag==4:c['unmapped']+=1;continue
                        target=refs[key]
                        hits[subset][target]+=1
                        if flag==16:c['reverse']+=1
                        if target in form:c['formulated']+=1
                        else:c['extra_ref']+=1
                        if seq in form and seq!=target:
                            c['different_from_direct']+=1
                            if flag==16 and seq.translate(TR)[::-1]==target:
                                c['perfect_rc']+=1;routes[subset][seq,target]+=1
                    check(proc.wait()==0,(rid,cmd))
            check(hh.hexdigest()==meta['insert_sha256'],(rid,policy,'read names, order, bases or qualities changed'))
            details=[]
            for j in [0,1]:
                check(all(check_exact[j][s]==meta[['primary','extra'][j]][s.decode()] for s in form),(rid,'exact projection mismatch'))
                route=[dict(source=s.decode(),target=u.decode(),count=v) for (s,u),v in sorted(routes[j].items())]
                details.append(dict(flow=dict(flows[j]),rc=route,counts={s.decode():n for s,n in hits[j].items()}))
            result[policy]=details
    dest.write_text(json.dumps(result,separators=(',',':')))
    print('aligned',rid,round(time.monotonic()-t,1),flush=True)
    return rid
def merge(work,version,threads):
    refs,form=reference()
    flows=[];counts=[];rc=[];extra=[]
    for r in sorted(read(QC),key=lambda v:v['SRR']):
        rid=r['SRR'];d=json.loads((work/(rid+'.alignment.json')).read_text())
        m=json.loads((work/(rid+'.json')).read_text())
        check(m['insert_sha256']==d['input'] and d['version']==version,'version')
        for scope,n in [('primary',1),('expanded',2)]:
            values={}
            for policy in ['both','forward']:
                h=Counter();totals=Counter();routes=Counter()
                for v in d[policy][:n]:
                    h.update(v['counts']);totals.update(v['flow'])
                    for k in v['rc']:routes[k['source'],k['target']]+=k['count']
                check(totals['reads']==m['n_'+scope] and totals['formulated']+totals['extra_ref']+totals['unmapped']==totals['reads'],'read balance')
                row=dict(SRR=rid,scope=scope,policy=policy)
                for name in ['reads','direct','formulated','extra_ref','unmapped','reverse','different_from_direct','perfect_rc']:row[name]=totals[name]
                flows.append(row)
                for (s,t),v in routes.items():rc.append(dict(SRR=rid,scope=scope,policy=policy,direct_sequence=s,assigned_sequence=t,reads=v))
                values[policy]=h
            for s in sorted(form):
                k=s.decode()
                counts.append(dict(SRR=rid,scope=scope,sequence=k,direct=m['primary'][k]+(n-1)*m['extra'][k],
                                    both=values['both'][k],forward=values['forward'][k]))
            for s in sorted(set(refs.values())-set(form)):
                k=s.decode()
                if values['both'][k]+values['forward'][k]:extra.append(dict(SRR=rid,scope=scope,sequence=k,both=values['both'][k],forward=values['forward'][k]))
    tsv(D/'counts.tsv',counts);tsv(D/'alignment_qc.tsv',flows);tsv(D/'other_references.tsv',extra);tsv(D/'reverse_routes.tsv',rc)
    (D/'alignment_meta.json').write_text(json.dumps(dict(python=sys.version.split()[0],bowtie2=version,
        build='bowtie2-build --quiet combined.fa combined',commands=[f'bowtie2 -p {threads} --reorder -x ../combined -U reads.fq'+flag for flag in ['',' --norc']],
        reference_sha256=PIN,script_sha256=digest(Path(__file__)),read_order_and_qualities_verified='48 x 2 reconstructed FASTQ SHA256 checks passed'),indent=2))
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--work',type=Path,default=D/'work')
    parser.add_argument('--wait',type=int,default=0)
    p=parser.parse_args()
    version=subprocess.check_output(['bowtie2','--version']).decode().splitlines()[0].split()[-1]
    build=subprocess.check_output(['bowtie2-build','--version']).decode().splitlines()[0]
    check(version in build,build)
    work=p.work.resolve()
    with tempfile.TemporaryDirectory(prefix='mir_orientation_') as td:
        root=Path(td)
        shutil.copyfile(FA,root/'combined.fa')
        subprocess.run(['bowtie2-build','--quiet','combined.fa','combined'],cwd=root,check=True)
        ids=[r['SRR'] for r in read(QC)]
        ids.sort(key=lambda s:not (work/(s+'.json')).exists())
        with ProcessPoolExecutor(p.jobs) as pool:
            futures=[pool.submit(run_one,rid,work,root,p.threads,version,p.wait) for rid in ids]
            jobs=[v.result() for v in as_completed(futures)]
        check(len(set(jobs))==48,'incomplete')
    merge(work,version,p.threads)
    print('done',len(jobs),flush=True)
if __name__=='__main__':main()
