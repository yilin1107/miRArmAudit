"""Rebuild the multicenter analysis from public count projections in an isolated working copy."""
import argparse,csv,hashlib,os,shutil,subprocess,sys,tempfile
from pathlib import Path
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))
def check(cwd):
    raw={r['run_accession']:r for r in read(cwd/'study/runs.tsv')}
    meta={r['srr']:r for r in read(cwd/'calibrators/run_manifest.tsv') if r["lab"] in ('Lab2','Lab5') and r["protocol"] in ("TruSeq","NEBNext","4N_B")}
    assert len(meta)==48
    seen=set()
    for folder,n in [('study',32),('fourN',16)]:
        q=read(cwd/folder/'qc.tsv')
        assert len(q)==n
        for r in q:
            rid=r['sample']
            assert rid not in seen
            seen.add(rid)
            m=meta[rid];v=raw[rid]
            assert v['sample_alias']==m['gsm'] and r['records']==v['read_count']==m['input_reads']
            assert m['ena_match']=='unique_read_total_and_stratum'
            assert m['adapter_warning']==m['authors_corrected_pool']=='0'
            assert m['lab']==r['lab'] and m['pool']==r['pool']
            assert m['protocol']==(r['method'] if folder=='study' else '4N_B')
            assert m['protocol']+'.'+m['lab']+'.'+m['pool'] in v['experiment_title']
            assert len(r['source_md5'])==32 and r['source'] in ['ENA_FASTQ','NCBI_SRA']
            if r['source']=='ENA_FASTQ':assert r['source_md5']==v['fastq_md5']
            f=cwd/folder/'counts'/(rid+'.tsv')
            assert sha(f)==r.get('target_sha256',r.get('output_sha256'))
            z=read(f)
            assert all(x['count'].isdigit() for x in z)
            assert sum(int(x['count']) for x in z)==int(r.get('assigned',r.get('standard_matches')))
    assert seen==set(meta)
    assert sum(int(v['input_reads']) for v in meta.values())==607367007
    print("Verified accession, library and sequence projection for each of 48 runs.",flush=True)
