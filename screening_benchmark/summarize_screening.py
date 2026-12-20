import argparse
import csv
from pathlib import Path
from statistics import median


def aggregate(label, rows):
    def vals(key):
        return [float(row[key]) for row in rows]
    out = dict(Group=label, Towers=len(rows), PassAtUnit=sum(x['AtUnit']=='pass' for x in rows))
    for k in ('Members', 'Fields'):
        out[k+'Min'] = int(min(vals(k)))
        out[k+'Max'] = int(max(vals(k)))
    for k in ('Fields', 'OnCandidates', 'OnTestedFields', 'OnTests', 'OffTestedFields', 'OffTests'):
        out[k] = int(sum(vals(k)))
    out['InitialExcluded_pct'] = 100*(1 - out['OnCandidates']/out['Fields'])
    out['TestReduction_pct'] = 100*(1 - out['OnTests']/out['OffTests'])
    for label in ('Off', 'On'):
        t = vals(label+'Median_s')
        out[label+'Median_s'] = median(t)
        out[label+'Sum_s'] = sum(t)
    ratios = vals('RatioOffOn')
    out['RatioMin'] = min(ratios)
    out['RatioMedian'] = median(ratios)
    out['RatioMax'] = max(ratios)
    out['RatioSums'] = out['OffSum_s'] / out['OnSum_s']
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('timings', type=Path)
    parser.add_argument('summary', type=Path)
    args = parser.parse_args()
    with args.timings.open(encoding='utf-8-sig', newline='') as fp:
        rows = sorted(csv.DictReader(fp), key=lambda r: (int(r['Fields']), int(r['CaseIndex'])))
    assert len(rows)==42 and len(set(r['CaseIndex'] for r in rows))==42
    for row in rows:
        assert int(row['Fields'])==14*int(row['Members'])
        assert 0 < int(row['OnTestedFields']) <= int(row['OnCandidates']) <= int(row['Fields'])
        assert int(row['OffTestedFields']) == int(row['Fields'])
        assert float(row['Upper']) - float(row['Lower']) == 2**-30
        assert (float(row['Lower']) >= 1) == (row['AtUnit']=='pass')
        assert float(row['OffMedian_s'])/float(row['OnMedian_s']) == float(row['RatioOffOn'])
    data = [aggregate(f'{i+1}-{i+14}', rows[i:i+14]) for i in (0,14,28)]
    data.append(aggregate('All', rows))
    with args.summary.open('x', encoding='utf-8', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


if __name__ == '__main__':
    main()
