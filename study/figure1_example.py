"""Reconstruct the single constructed pair shown in Figure 1 with miRArmAudit 0.5.0."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys

SOURCE = Path(__file__).resolve().parents[1]
PAIR = 'hsa-miR-30e'

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

def write(path, headings, rows):
    with path.open('x', encoding='utf8', newline='') as stream:
        w = csv.writer(stream, delimiter='\t', lineterminator='\n')
        w.writerow(headings.split())
        w.writerows(rows)

def check(value, message):
    if not value:
        raise ValueError(message)

def run(data, out):
    src = SOURCE
    exe = src/'armcheck'/'mirarmaudit.py'
    version = subprocess.check_output([sys.executable, '-B', str(exe), '--version'], text=True)
    check('0.5.0' in version, 'Use the source for miRArmAudit 0.5.0.')
    ref = {r['arm']:r for r in read(data/'tables'/'S26_arm_crosswalk.tsv') if r['pair']==PAIR}
    short, long = ref['5p']['archive'], ref['5p']['MirGeneDB']
    opp = ref['3p']['archive']
    check(long == short + 'CT' and opp == ref['3p']['MirGeneDB'], 'Check the pair endpoints in S26.')
    panel = []
    for arm, r in ref.items():
        for rule in ('archive', 'miRBase', 'MirGeneDB'):
            panel.append((PAIR, arm, rule, r[rule]))
        end = len(r['archive'])
        for k in range(max(18, end-3), end+4):
            panel.append((PAIR, arm, 'pool', r['template_ends'][:k]))
    out.mkdir(parents=True, exist_ok=False)
    write(out/'panel.tsv', 'pair arm rule sequence', panel)
    manifest = []
    counts = {}
    for group, n in [('A',20), ('B',80)]:
        for replicate in (1,2,3):
            name = f'{group}{replicate}'
            counts[name] = n
            manifest.append((name,group,name+'.tsv'))
            write(out/(name+'.tsv'), 'sequence count', [(short,n),(long,100-n),(opp,50)])
    write(out/'manifest.tsv','sample group path',manifest)
    args = ['--panel',str(out/'panel.tsv'),'--manifest',str(out/'manifest.tsv'),
            '--format','tsv','--minimum','10']
    full, local = out/'full', out/'local'
    subprocess.run([sys.executable,'-B',str(exe),*args,'--out',str(full),
                    '--contrast','A','B','--variants','archive','pool'],check=True)
    subprocess.run([sys.executable,'-B',str(src/'local_screen.py'),*args,
                    '--out',str(local),'--rules','archive','pool','--screen','local-top1'],check=True)
    rows = [r for r in read(full/'variant_libraries.tsv') if r['arm']=='5p' and r['removed']==long]
    check(len(rows)==6 and {r['sample'] for r in rows}==set(counts),'Expected six constructed libraries.')
    result = []
    for r in sorted(rows,key=lambda r:r['sample']):
        name = r['sample']
        n = counts[name]
        check([int(r[k]) for k in ['count','arm_count','n5_after','n3_after']]==[100-n,100,n,50],name)
        before, pool, after = [float(r[k]) for k in ('log2_first','log2_before','log2_after')]
        check(math.isclose(before,math.log2(n/50)) and pool==1 and after==before, name)
        check(math.isclose(after-pool,math.log2(n/100)), name)
        result.append((name,n,100-n,50,*[f'{v:+.2f}' for v in (before,pool,after,after-pool)]))
    diff = {r['rule']:float(r['difference']) for r in read(full/'effects.tsv')}
    for rule, target in [('archive',-2),('MirGeneDB',2),('pool',0)]:
        check(math.isclose(diff[rule],target,abs_tol=1e-10),rule)
    affected = sorted(r['library'] for r in read(local/'eligibility.tsv') if r['affected']=='1')
    check(affected==['A1','A2','A3'], 'Unexpected affected observations')
    write(out/'figure1.tsv','sample short5p long5p exact3p archive_R pool_R omit24_R delta_R',result)
    print('Verified all six ratios, all three A minus B contrasts and the local screen.')
    print('Affected libraries:',', '.join(affected))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True, help='Directory containing tables/S26_arm_crosswalk.tsv')
    parser.add_argument('--out', type=Path, required=True, help='New working directory to create')
    cli = parser.parse_args()
    run(cli.data.resolve(), cli.out.resolve())
