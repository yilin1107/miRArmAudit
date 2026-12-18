"""Optional fresh acquisition of the archived source types used in the paired control."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from extract_real import read,check,D,QC,STUDY,digest
import argparse,time,shutil,json
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=D/'inputs')
    p.add_argument('--jobs',type=int,default=3)
    args=p.parse_args()
    meta={r['run_accession']:r for r in read(STUDY/'runs.tsv')}
    def get(r):
        s=r['SRR'];m=meta[s]
        parent=args.base/('fourN' if r['protocol']=='4N_B' else 'study')
        if r['source']=='ENA_FASTQ':
            url='https://'+m['fastq_ftp'];dst=parent/'cache'/(s+'.fastq.gz')
            check(m['fastq_md5']==r['source_md5'],s)
        else:
            check(r['source']=='NCBI_SRA',s)
            url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+s+'/'+s
            dst=parent/'sra'/(s+'.sra')
        dst.parent.mkdir(parents=True,exist_ok=True)
        def sidecar():
            if r['source']=='NCBI_SRA':
                info=dict(accession=s,md5=r['source_md5'],size=dst.stat().st_size)
                path=dst.with_suffix('.json')
                if path.exists():
                    existing=json.loads(path.read_text(encoding='utf8'))
                    check(all(existing[k]==v for k,v in info.items()),'Sidecar mismatch '+s)
                else:
                    path.write_text(json.dumps(info,indent=2),encoding='utf8')
        if dst.exists():
            check(digest(dst,'md5')==r['source_md5'],s)
            sidecar()
            return
        tmp=dst.with_suffix('.download')
        for i in range(4):
            try:
                with urlopen(url,timeout=120) as f,tmp.open('wb') as h:shutil.copyfileobj(f,h,2**20)
                check(digest(tmp,'md5')==r['source_md5'],f'Source changed for {s}. Check release before replay.')
                tmp.replace(dst)
                sidecar()
                print('verified',s,flush=True)
                return
            except OSError:
                if i==3:raise
                time.sleep(2**i)
    with ThreadPoolExecutor(args.jobs) as t:list(t.map(get,read(QC)))
if __name__=='__main__':main()
