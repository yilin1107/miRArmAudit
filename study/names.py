"""Extract study pair names only, for examples/replay.py --names."""
import argparse
import csv
from pathlib import Path

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('crosswalk', type=Path)
    ap.add_argument('output', type=Path)
    a = ap.parse_args()
    with a.crosswalk.open(encoding='utf-8-sig') as f:
        keys = [(r['pair'], r['arm']) for r in csv.DictReader(f, delimiter='\t')]
    names = sorted({name for name, _ in keys})
    if len(names) != 72 or sorted(keys) != sorted((p, arm) for p in names for arm in ('5p', '3p')):
        ap.error('Expected both arms of each of the 72 distinct S26 pairs')
    with a.output.open('x', encoding='utf-8', newline='\n') as out:
        out.writelines(name + '\n' for name in names)

if __name__ == '__main__':
    main()
