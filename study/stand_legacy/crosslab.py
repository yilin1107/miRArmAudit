"""Reproduce ratios from mapped and directly counted standards using the study copy of miRArmAudit."""
import argparse, csv, json, sys, tempfile, itertools
from pathlib import Path
from argparse import Namespace
import pandas as pd
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'armcheck'))
import mirarmaudit as audit
S=D/'tables'; B=D/'study'; C=D/'calibrators'
def read(p):return pd.read_csv(p,sep='\t',keep_default_na=False,na_values=['NA'])
def save(t,name):
    p=S/(name+'.tsv')
    t.to_csv(p,sep='\t',index=False,lineterminator='\n',na_rep='NA',float_format='%.11g')
TRUTH=read(B/'truth_pairs.tsv').set_index('pair')
PANEL=D/'results/standard.tsv'
SEQ=read(B/'oligos.tsv')
assert len(TRUTH)==43 and len(SEQ)==334 and SEQ.sequence.is_unique
pairs=TRUTH.index.tolist()
assert set(read(PANEL).sequence)==set(TRUTH.seq3)|set(TRUTH.seq5)
TRUTH['nominal']=np.log2((TRUTH.A5/TRUTH.B5)/(TRUTH.A3/TRUTH.B3))
assert np.max(abs(TRUTH.nominal-TRUTH.expected_log2_A_minus_B))<1e-9
L3=['Lab2','Lab4','Lab5'];L2=['Lab2','Lab5'];K=['TruSeq','NEBNext','4N_B']
def estimate(records,source):
    """One unpaired contrast of technical replicates per cell. Check every arm count independently."""
    out=[]
    with tempfile.TemporaryDirectory() as temp:
        folder=Path(temp)
        for (lab,kit),g in records.groupby(['lab','protocol']):
            d=folder/f'{lab}_{kit}';d.mkdir()
            meta=[]
            for _,r in g.iterrows():
                name=r['sample'];path=d/(name+'.tsv')
                tags=[(s,int(r[s])) for s in SEQ.sequence]
                assert all(n>=0 for s,n in tags)
                audit.emit(path,'sequence count',tags)
                meta.append([name,r['pool'],path.name])
            audit.emit(d/'manifest.tsv','sample group path',meta)
            is_a=(g.pool=='SynthA').to_numpy();nA=sum(is_a);nB=sum(~is_a)
            counts5=g[list(TRUTH.seq5)].to_numpy(dtype=float)
            counts3=g[list(TRUTH.seq3)].to_numpy(dtype=float)
            for cut in [1,10,25]:
                loc=d/str(cut)
                audit.run(Namespace(panel=PANEL,manifest=d/'manifest.tsv',out=loc,format='auto',minimum=cut,shared='allow',inserts=False,variants=None,contrast=['SynthA','SynthB']))
                x=read(loc/'effects.tsv').set_index('pair').loc[pairs]
                ok=(np.minimum(counts5,counts3).min(axis=0)>=cut)
                assert np.array_equal(x.eligible,ok)
                q=np.log2(counts5[:,ok]/counts3[:,ok])
                diff=q[is_a].mean(0)-q[~is_a].mean(0)
                assert np.allclose(x.difference[ok],diff,rtol=0,atol=1e-9)
                x=x.rename(columns={'difference':'observed'})
                x['nominal']=TRUTH.nominal
                x['residual']=x.observed-x.nominal
                x['AE']=abs(x.residual)
                x['opposite']=np.where(ok&(abs(x.nominal)>1e-12), (x.observed*x.nominal<-1e-12).astype(float),np.nan)
                x['source']=source;x['lab']=lab;x['protocol']=kit;x['nA']=nA;x['nB']=nB;x['cut']=cut
                out.append(x.reset_index())
    return pd.concat(out,ignore_index=True)['source lab protocol nA nB cut pair nominal min_count eligible observed residual AE opposite loo_min loo_max'.split()]
def metrics(x,scope):
    rows=[]
    for key,g in x.groupby(['source','lab','protocol','nA','nB','cut']):
        v=g[g.eligible==1]
        rows.append([scope,*key,len(g),len(v),v.AE.median(),v.AE.mean(),v.AE.quantile(.9),v.residual.median(),int(v.opposite.sum()),int(v.opposite.notna().sum()),int((v.AE<=.5).sum())])
    return pd.DataFrame(rows,columns='scope source lab protocol nA nB cut denominator eligible MedAE MeanAE P90AE median_bias opposite nonzero_nominal within_half'.split())
def match(x,scope,n):
    assert len(x)==43*n*3
    a=x.groupby(['cut','pair']).eligible.transform('sum').eq(n)
    return metrics(x[a],scope),x[a].copy()
def design():
    manifest=read(C/'library_manifest.tsv')
    published=read(C/'library_counts.tsv')
    assert len(manifest)==len(published)==199 and manifest.lanes.sum()==223
    assert len(published.groupby(['lab','protocol']))==25 and set(published.columns[5:])==set(SEQ.sequence)
    assert manifest['sample'].is_unique and published['sample'].equals(manifest['sample'])
    return manifest,published
def check_initial(y):
    df=y.query("lab=='Lab1' and protocol=='TruSeq' and cut==10").set_index('pair')
    old=read(S/'S8_standard.tsv').set_index('pair')
    assert np.allclose(df.observed,old.published.loc[df.index],equal_nan=True,rtol=0,atol=1e-8)
def wide():
    meta,lib=design()
    y=estimate(lib,'mapped');check_initial(y)
    save(y,'S12_mapped_pairs')
    scope=y[y.lab.isin(L3)&y.protocol.isin(K)]
    full=metrics(y,'available')
    allshared,fixed=match(y,'all25',25)
    m,z=match(scope,'cross9',9)
    clean=y[~(((y.lab=='Lab1')&(y.protocol=='NEBNext'))|((y.lab=='Lab7')&(y.protocol=='4N_NEXTflex'))|((y.lab=='Lab8')&(y.protocol=='TruSeq')))]
    cleanstat,_=match(clean,'clean22',22)
    cleanrows=lib[~meta.adapter_warning.astype(bool)]
    warning=estimate(cleanrows[cleanrows.lab=='Lab7'],'mapped')
    measures=pd.concat([full,allshared,m,cleanstat,metrics(warning,'drop_warned_library')],ignore_index=True)
    save(measures,'S13_mapped_summary')
    save(z,'S14_mapped_crossed')
    print('All cells',full.query('cut==10')[['lab','protocol','eligible','MedAE','opposite']].round(3).to_string(index=False))
    print('Matched 9 cells',m.query('cut==10')[['lab','protocol','eligible','MedAE','opposite']].round(3).to_string(index=False))
    print('Support by cutoff',measures.groupby(['scope','cut']).eligible.agg(['min','max']).to_string())
    print('First-pass cross-platform QC complete')
    return y
def raw():
    from verify_extension import check
    check(D)
    md,lib=design()
    chosen=md[md.lab.isin(L2)&md.protocol.isin(K)].copy()
    assert len(chosen)==48 and chosen.srr.is_unique
    tt=[];auditqc=[]
    for path in [B,D/'fourN']:
        t=read(path/'qc.tsv')
        for _,v in t.iterrows():
            rid=v['sample']
            rawdf=read(path/'counts'/(rid+'.tsv'))
            assert rawdf.sequence.is_unique and set(rawdf.sequence)<=set(SEQ.sequence)
            tag=rawdf.set_index('sequence')['count'].reindex(SEQ.sequence,fill_value=0)
            r=chosen[chosen.srr==rid].iloc[0]
            assert v.records==r.input_reads and v.retained>=tag.sum()>0
            assert v.retained+v.no_adapter+v.outside_length+v.ambiguous==v.records
            tt.append({k:r[k] for k in ['lab','protocol','pool','replicate','sample']}|tag.to_dict())
            auditqc.append([r['sample'],r.lab,r.protocol,r.pool,r.replicate,rid,r.machine,v.records,v.no_adapter,v.outside_length,v.ambiguous,v.retained,tag.sum(),v.source,v.source_md5])
    check=pd.DataFrame(auditqc,columns='sample lab protocol pool replicate SRR instrument records no_adapter outside_length ambiguous retained formulated source source_md5'.split())
    assert set(check['sample'])==set(chosen['sample']) and len(check)==48
    save(check,'S15_raw_qc')
    w=pd.DataFrame(tt)
    y=estimate(w,'exact')
    save(y,'S16_exact_pairs')
    mapped=read(S/'S12_mapped_pairs.tsv')
    mapped=mapped[mapped.lab.isin(L2)&mapped.protocol.isin(K)]
    raw_shared,rs=match(y,'exact6',6)
    both,b=match(pd.concat([y,mapped]),'exact_mapped12',12)
    tot=pd.concat([metrics(y,'available'),raw_shared,both])
    save(tot,'S17_exact_summary')
    save(b,'S18_matched_workflows')
    print(tot.query('cut==10').round(3).to_string(index=False))
    print(check[['records','retained','formulated']].sum())
    return y
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('task',choices=['mapped','exact','both'])
    a=p.parse_args()
    if a.task in ['mapped','both']:wide()
    if a.task in ['exact','both']:raw()
