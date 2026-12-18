"""Regenerate archived v0.3 benchmark summaries from per-run measurements."""
from pathlib import Path
from comparators.run_iso import tab,write,SERIES
import statistics
D=Path(__file__).resolve().parent
TASKS = ('miRArmAudit', 'miRArmAudit_variants', 'miRArmAudit_custom', 'IsoMiRmap')
METRICS = ('cpu_seconds', 'wall_seconds', 'peak_working_set_MiB')
LABEL='miRArmAudit_projected'
def summarize(rows, path):
    summaries=[]
    for method in (*TASKS,LABEL):
        for metric in METRICS:
            medians=[]
            for g in SERIES:
                x=[r for r in rows if r['series']==g and r['tool']==method]
                values=[float(r[metric]) for r in x]
                v=statistics.median(values)
                medians.append(v)
                summaries.append([method,g,x[0]['sample'],metric,'runs',len(values),min(values),v,max(values)])
            if method==LABEL:continue
            summaries.append([method,'ALL','ALL',metric,'sample_medians',len(medians),min(medians),
                              statistics.median(medians),max(medians)])
    write(path,'tool series sample metric unit n minimum median maximum',
          [r[:6]+[format(v,'.5f') for v in r[6:]] for r in summaries])

if __name__=="__main__":
    summarize(tab(D/"comparators/runtime.tsv"),D/"tables/S48_runtime_summary.tsv")
