import argparse, random, math
from collections import defaultdict,Counter
from statistics import median
from pathlib import Path
from summarize import read,save
def quantile(v,p):
    x=(len(v)-1)*p
    return v[int(x)]+(x-int(x))*(v[math.ceil(x)]-v[int(x)])
def analyse(project,output):
    k=project/'results/continuous/kernel'
    dest=output/'statistics'
    dest.mkdir(exist_ok=True)
    rows=read(k/'benchmark_rows.csv')
    calls=defaultdict(dict)
    for r in rows:
        key=(r['Scenario'],int(r['FieldIndex']),int(r['Repeat']))
        assert r['Method'] not in calls[key]
        calls[key][r['Method']]=r
    assert len(calls)==4464 and len(rows)==22320
    measured=defaultdict(lambda:defaultdict(list))
    methods=['poly','norm','hybrid','poly_fast','hybrid_fast']
    outputs=[x for x in rows[0] if x.startswith(('J','R')) and 'Seconds' not in x]
    for (sc,i,t),block in calls.items():
        assert len({(r['Threshold'],r['JDecision'],r['RDecision'],r['ID']) for r in block.values()})==1
        for m,r in block.items():
            assert int(r['OrderPosition'])==1+(methods.index(m)+i+t-2)%5
            measured[sc,i][m].append(float(r['RuntimeSeconds']))
        for m in ['poly','hybrid']:
            assert all(block[m][x]==block[m+'_fast'][x] for x in outputs)
    ref={(v['Scenario'],int(v['FieldIndex'])):v for v in read(k/'paired_field_summary.csv')}
    assert set(ref)==set(measured)
    ci={r['CaseName']:int(r['CaseIndex']) for r in read(project/'vendor/computation/data/derived/response_tables/S4/all_searches.csv')}
    routing=defaultdict(set)
    for x in read(k/'hybrid_prefilter_rows.csv'):
        if '0' in (x['PrefilterJ'],x['PrefilterR']):
            routing[x['Scenario'],x['Method']].add(int(x['FieldIndex']))
    rng=random.Random(20261012)
    stats=[]
    for sc in ['nominal','near']:
        assert routing[sc,'hybrid']==routing[sc,'hybrid_fast']
        for metric,a,b in [('FastPolyOverPoly','poly_fast','poly'),('FastHybridOverHybrid','hybrid_fast','hybrid'),
                           ('FastPolyOverNorm','poly_fast','norm'),('PolyOverNorm','poly','norm')]:
            by=defaultdict(list)
            for (s,i),v in measured.items():
                if sc!=s:continue
                assert all(len(v[m])==3 for m in methods)
                f=median(v[a])/median(v[b]);r=ref[sc,i]
                assert math.isclose(f,float(r[metric]),rel_tol=2.e-14)
                by[r['CaseName']].append(f)
            assert len(by)==48 and all(len(q)==(28 if sc=='nominal' else 3)for q in by.values())
            templ=defaultdict(list)
            for c,z in by.items():templ[(ci[c]-1)%10-1].append(median(z))
            keys=sorted(templ)
            assert keys==list(range(1,9)) and all(len(z)==6 for z in templ.values())
            stat=lambda indices:median([z for n in indices for z in templ[n]])
            boot=sorted(stat([rng.choice(keys)for _ in keys])for _ in range(10000))
            leave=[stat([t for t in keys if t!=drop])for drop in keys]
            stats.append(dict(Scenario=sc,Metric=metric,FieldMedian=median([x for z in by.values() for x in z]),GeometryMedian=stat(keys),
                    P025=quantile(boot,.025),P975=quantile(boot,.975),LeaveMin=min(leave),LeaveMax=max(leave),
                    HybridContinuations=len(routing[sc,'hybrid'])))
    save(dest/'paired_ratios.csv',stats)
    work=defaultdict(float)
    for r in read(k/'fixed_basis_initialization_cost.csv') if (k/'fixed_basis_initialization_cost.csv').is_file() else []:work[r['Repeat']]+=float(r['Seconds'])
    if work:print('Construction, median seconds',median(work.values()))
    h=[]
    for path,timekey in [('benchmark/paired_timing_rows.csv','Seconds'),('integration/integration_timing_rows.csv','TotalSeconds')]:
        rc=read(project/'results/structure'/path)
        assert len(rc)==(288 if timekey=='Seconds' else 576)
        states=defaultdict(lambda:defaultdict(list)); checks=defaultdict(set)
        for r in rc:
            c=r['CaseIndex'];m=r['Method'];states[c][m].append(float(r[timekey]));checks[c].add(r['Decision'])
        assert len(states)==48 and all(len(z)==1 for z in checks.values())
        for m in sorted(next(iter(states.values()))):
            if m=='BR-threshold':continue
            medians=[median(z[m])/median(z['BR-threshold']) for z in states.values()]
            assert all(len(z[m])==len(z['BR-threshold'])==3 for z in states.values())
            h.append(dict(Method=m,Base='BR-threshold',MedianPairedRatio=median(medians),EarlyReject=sum(int(r.get('EarlyReject',0))for r in rc if r['Method']==m),
                        Fallback=sum(int(r.get('Fallback',0))for r in rc if r['Method']==m)))
    save(dest/'stopping_and_cascades.csv',h)
    print('Timing comparisons:',len(stats),len(h))
def measurement_sessions(root,project,output):
    source=root/'results/statistics';dest=output/'statistics'
    primary=read(dest/'paired_ratios.csv')
    info={(q['Scenario'],q['Metric']):q for q in primary}
    out=[]
    idx={(v['Scenario'],int(v['FieldIndex'])):v for v in read(project/'results/continuous/kernel/paired_field_summary.csv')}
    methods=['poly','norm','hybrid','poly_fast','hybrid_fast']
    fields=[('FastPolyOverPoly','poly_fast','poly'),('FastHybridOverHybrid','hybrid_fast','hybrid'),
            ('FastPolyOverNorm','poly_fast','norm'),('PolyOverNorm','poly','norm')]
    def sec(x):
        s=float(x)
        assert math.isfinite(s) and s>0
        return s
    def times(q,m):return median(sec(q[f'{m}_{k}_s']) for k in (1,2,3))
    def result(level,sc,a,b,n,label,v):
        out.append(dict(Unit=level,Comparison=sc,Numerator=a,Denominator=b,Units=n,Measurement=label,MedianPairedRatio=v))
    assert len(idx)==1488
    for sc,n in [('nominal',1344),('near',144)]:
        for metric,a,b in fields:
            result('field',sc,a,b,n,'primary',float(info[sc,metric]['FieldMedian']))
    for sample in ['a','b']:
        table=read(source/f'kernel_session_{sample}.csv')
        assert len(table)==len(idx) and {(v['Scenario'],int(v['FieldIndex']))for v in table}==set(idx)
        for sc,n in [('nominal',1344),('near',144)]:
            grp=[q for q in table if q['Scenario']==sc]
            assert len(grp)==n
            measured=[{m:times(q,m) for m in methods} for q in grp]
            for metric,a,b in fields:
                v=median(q[a]/q[b]for q in measured)
                result('field',sc,a,b,n,sample,v)
    fresh=read(source/'structural_session.csv')
    assert len(fresh)==864
    old={v['Method']:float(v['MedianPairedRatio'])for v in read(dest/'stopping_and_cascades.csv')}
    base='BR-threshold'
    for kind,file in [('stopping','benchmark/paired_timing_rows.csv'),('cascade','integration/integration_timing_rows.csv')]:
        cases=defaultdict(lambda:defaultdict(list))
        key=lambda r:(int(r['CaseIndex']),r['Method'],int(r['Repetition']),int(r['OrderPosition']))
        g=[r for r in fresh if r['Comparison']==kind]
        ref=read(project/'results/structure'/file)
        assert len(g)==len(ref)==len(set(map(key,g))) and set(map(key,g))==set(map(key,ref))
        for r in g:cases[r['CaseIndex']][r['Method']].append(sec(r['Elapsed_s']))
        assert len(cases)==48
        for a in sorted(set(r['Method'] for r in g)-{base}):
            assert all(len(q[base])==len(q[a])==3 for q in cases.values())
            result('geometry',kind,a,base,48,'primary',old[a])
            result('geometry',kind,a,base,48,'a',median(median(q[a])/median(q[base]) for q in cases.values()))
    assert len(out)==32
    save(dest/'measurement_sensitivity.csv',out)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--project',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();analyse(a.project,a.output)
    measurement_sessions(Path(__file__).resolve().parents[1],a.project,a.output)
