"""Derive figures and aggregate supplementary summaries from named analysis outputs."""

from pathlib import Path
import pandas as pd
import numpy as np
D=Path(__file__).resolve().parent

S = D / "tables"
S.mkdir(exist_ok=True)
R = D / "results"
geo = ["GSE118125", "GSE199533", "GSE57780"]


def tab(path):
    return pd.read_csv(path, sep="\t")


def save(x, name):
    x.to_csv(
        S / (name + ".tsv"),
        sep="\t",
        index=False,
        float_format="%.10g",
        na_rep="NA",
        lineterminator="\n",
    )


def support():
    E=tab(S/'S16_exact_pairs.tsv');M=tab(S/'S12_mapped_pairs.tsv')
    x=E.merge(M,on=['pair','lab','protocol','cut'],suffixes=('_exact','_mapped'),validate='one_to_one')
    assert len(x)==3*43*6 and np.allclose(x.nominal_exact,x.nominal_mapped)
    x=x.query('eligible_exact==1 and eligible_mapped==1').copy()
    x['settings']=x.groupby(['pair','cut']).lab.transform('size')
    x['has_sign']=x.nominal_exact.abs()>1e-9
    out=[]
    for mode in ['exact','mapped']:
        x['error_'+mode]=(x['observed_'+mode]-x.nominal_exact).abs()
        x['wrong_'+mode]=(x['observed_'+mode]*x.nominal_exact<0)&x.has_sign
        x['stable_'+mode]=(x['loo_min_'+mode]*x['loo_max_'+mode]>0)&(x['loo_min_'+mode]*x['observed_'+mode]>0)
    for cut,g in x.groupby('cut'):
        for label,a in [('six_common',g[g.settings==6]),('per_setting',g)]:
            for skip in ['none']+sorted(a.pair.unique()):
                b=a[a.pair!=skip]
                for source in ['exact','mapped']:
                    t=b['error_'+source]
                    out.append(dict(cut=cut,scope=label,excluded=skip,method=source,pairs=b.pair.nunique(),estimates=len(t),medAE=t.median(),P90AE=t.quantile(.9),direction_n=b.has_sign.sum(),wrong_sign=b['wrong_'+source].sum(),wrong_stable=(b['wrong_'+source]&b['stable_'+source]).sum()))
    save(pd.DataFrame(out),'S27_support')
    save(x.loc[x.wrong_exact|x.wrong_mapped,['pair','lab','protocol','cut','settings','nominal_exact','observed_exact','loo_min_exact','loo_max_exact','observed_mapped','loo_min_mapped','loo_max_mapped','wrong_exact','wrong_mapped','stable_exact','stable_mapped']],'S28_sign_errors')

if __name__=='__main__':support()
