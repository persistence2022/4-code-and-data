from pathlib import Path
import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / 'mechanics'))
from tower_radius import limit

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('fields', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    opt = parser.parse_args()
    with (opt.fields/'section_combinations.csv').open(encoding='utf-8-sig') as stream:
        src = {(int(d['CaseIndex']),int(d['Choice'])): d for d in csv.DictReader(stream)}
    files = sorted(opt.fields.glob('tower_*.bin'))
    assert len(files) == len(src) == 11
    with ProcessPoolExecutor(opt.workers) as pool:
        rows = list(pool.map(limit,files))
    for q in rows:
        case, choice = q['CaseIndex'], q.pop('Mask')
        q['Choice'] = choice
        q['Mass_kg'] = src[case,choice]['Mass_kg']
        print(case,choice,q['Lower'],q['AtUnit'])
    with opt.output.open('x',newline='',encoding='utf8') as out:
        writer = csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
