"""Choose an archive per run, resume partial downloads and verify source-specific digests."""
import concurrent.futures as cf
import argparse
from get_reads import D,subset,CACHE,get,md5
from archive_download import fetch,SRA
from pathlib import Path
ENA={'SRR6381040','SRR5234390','SRR5234470','SRR6381051','SRR6381050','SRR6381041','SRR5234389','SRR6381042','SRR5234469','SRR6381052'}
def run(x):
    rid=x['run_accession']
    if (SRA/(rid+'.sra')).is_file() or (CACHE/(rid+'.fastq.gz')).is_file():return
    action,backup=(get,fetch) if rid in ENA else (fetch,get)
    if action(x):return backup(x)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    CACHE.mkdir(exist_ok=True)
    jobs=sorted(subset(),key=lambda x:(0 if any((p/(x['run_accession']+'.part')).exists() for p in (SRA,CACHE)) else 1, -int(x['fastq_bytes'])))
    with cf.ThreadPoolExecutor(args.workers) as pool:
        missing=[v for v in pool.map(run,jobs) if v]
    if missing:raise RuntimeError(missing)
