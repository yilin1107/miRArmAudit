from extract_real import D,QC,STUDY,tsv,read
from summarize import log2,mean,effect
DEPTH=3000000
def main():
        rows=[r for r in read(QC) if r['lab']=='Lab5' and r['protocol']=='TruSeq']
        counts=read(D/'depth_counts.tsv')
        for row in counts:
            for m in ('both','forward','direct'):row[m]=int(row[m])
        result=[]
        by={(x['SRR'],x['sequence']):x for x in counts}
        rows.sort(key=lambda r:(r['pool'],int(r['replicate'])))
        for pair in read(STUDY/'truth_pairs.tsv'):
            truth=float(pair['expected_log2_A_minus_B'])
            item=dict(lab='Lab5',protocol='TruSeq',pair=pair['pair'],nominal=truth,reads_per_library=DEPTH)
            for m in ['direct','both','forward']:
                z=[(by[r['SRR'],pair['seq5']][m],by[r['SRR'],pair['seq3']][m]) for r in rows]
                low=min(min(a) for a in z)
                item['minimum_'+m]=low
                t=[log2(a/b) for a,b in z] if low else []
                item[m]=effect(t) if t else 'NA'
                item['AE_'+m]=abs(effect(t)-truth) if t else 'NA'
                loo=[mean(a for j,a in enumerate(t[:4]) if i!=j)-mean(a for j,a in enumerate(t[4:],4) if i!=j) for i in range(8)] if t else []
                item['loo_min_'+m]=min(loo) if t else 'NA';item['loo_max_'+m]=max(loo) if t else 'NA'
            item['minimum_aligned']=min(item['minimum_both'],item['minimum_forward'])
            result.append(item)
            if pair['pair']=='hsa-miR-3184':print(item)
        tsv(D/'depth_pairs.tsv',result)

if __name__=='__main__':main()
