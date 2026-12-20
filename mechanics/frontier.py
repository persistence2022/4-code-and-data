from collections import defaultdict
from decimal import Decimal as D
from itertools import combinations
from pathlib import Path
import argparse
from summarize import read, save


def omission_summary(out,root):
    data=root/'results'
    contrasts=read(data/'structural_contrasts/comparison.csv')
    template={int(r['Geometry']):int(r['Template']) for r in contrasts}
    assert len(template)==48 and len(set(template.values()))==8
    fields=read(data/'rotations/moment_scale_by_template.csv')
    costs=read(data/'ordered/mass_order.csv')
    returns=read(data/'design/paired_a10_a11_all48.csv')
    effects=read(out/'geometry_effects.csv')
    cases=read(out/'geometry_limits.csv')
    limits=read(out/'directional_radius.csv')
    output=[]
    def compute(label,omit):
        dropped={i for i in template if i in omit}
        keep=set(template)-dropped
        use=lambda rows:[r for r in rows if int(r['CaseIndex']) in keep]
        pairs=use(effects)
        trials=use(costs)
        states=use(returns)
        controls=use(limits)
        towers=use(cases)
        assert len(trials)==len(states)==len(keep)
        totals=lambda values,col:sum(int(r[col]) for r in values)
        passes=lambda key:sum(x[key]=='pass' for x in states)
        falls=totals(pairs,'Fall')
        n=totals(pairs,'Pairs')
        fraction=sum(D(r['Fall'])/D(r['Pairs']) for r in pairs)/len(pairs)
        expense=totals(trials,'NewChecks')
        full=totals(trials,'AllNew')
        gap=['','']
        if label!='geometry':
            blocks={template[i] for i in keep}
            values=[r for r in fields if int(r['Template']) in blocks]
            for j,k in enumerate(('Original','EqualPeak')):
                gap[j]=sum(int(r[k])*(1 if r['MemberClass']=='2' else -1) for r in values)
        row=dict(Omission=label,Omitted=' '.join(map(str,sorted(dropped if label=='geometry' else {template[i] for i in dropped}))) or 'none',
                 Geometries=len(keep),Gains=passes('AfterStatus')-passes('BeforeStatus'),OriginalGap=gap[0],MatchedGap=gap[1],
                 FeasibleSets=len(towers),Ordered=expense,Enumeration=full,ReductionPercent=float(100*(1-D(expense)/full)),
                 FeasibleAssignments=len(controls),AtUnit=totals(towers,'PassAtUnit'),AtDouble=sum(D(r['Lower'])>=2 for r in controls),
                 PairGeometries=len(pairs),Pairs=n,Decreases=falls,PairPercent=100*falls/n,GeometryPercent=float(100*fraction))
        assert row['FeasibleSets']==sum(t['WinningMask'].isdigit() for t in trials)
        assert row['AtUnit']==sum(r['AtUnit']=='pass' for r in controls)
        output.append(row)
    compute('none',set())
    for i in sorted(template):compute('geometry',{i})
    for count in (1,2):
        for combination in combinations(sorted(set(template.values())),count):
            compute('template',{i for i,t in template.items() if t in combination})
    save(out/'omission_summary.csv',output)



def run(out, root):
    groups = defaultdict(list)
    raw = read(root/'results/combinations/section_combinations.csv')
    ordered = read(root/'results/ordered/mass_order.csv')
    feasible = {(int(a['CaseIndex']),int(a['Mask'])):a for a in raw if a['Status']=='pass'}
    optimal = {int(r['CaseIndex']):r for r in ordered if r['WinningMask'].isdigit()}
    left = 1 << 30
    for row in read(out/'directional_radius.csv'):
        case,mask = int(row['CaseIndex']),int(row['Mask'])
        s = feasible[case, mask]
        mass = D(s['Mass_kg'])
        assert abs(D(row['Mass_kg'])-mass)<D('0.000001')
        lo,hi = [round(D(row[k])*left) for k in ('Lower','Upper')]
        assert hi == lo+1 and all(D.from_float(float(row[k]))*left==j for k,j in [('Lower',lo),('Upper',hi)])
        parent = mask in (0,(1<<int(s['GroupsChanged']))-1)
        assert parent==bool(int(row['IsA10']) or int(row['IsA11']))
        groups[case].append(dict(case=case,mask=mask,mass=mass,lo=lo,hi=hi,parent=parent))
    assert len(feasible)==sum(map(len,groups.values()))==152
    assert len(groups)==len(optimal)==42
    full=[];summary=[]; comparisons=0; dm=[]; dl=[]; samples=0
    def low(a):return float(a['lo']/left)
    def high(a):return float(a['hi']/left)
    for case,items in sorted(groups.items()):
        ordered=sorted(items,key=lambda a:a['mass'])
        best=ordered[0]
        assert int(optimal[case]['WinningMask'])==best['mask']
        assert abs(best['mass']-D(optimal[case]['WinningMass_kg']))<D('0.000001')
        top=max(items,key=lambda a:a['lo'])
        parents=[a for a in items if a['parent']]
        base=max(parents,key=lambda a:a['lo'])
        for a,b in combinations(ordered,2):
            assert a['mass']<b['mass'] and (a['hi']<b['lo'] or a['lo']>b['hi'])
            comparisons+=1
            dm.append(b['mass']-a['mass'])
            dl.append((abs(a['lo']-b['lo'])-1)/left)
        pareto=[]; count=0
        for rank,a in enumerate(ordered,1):
            dominates=[b for b in items if b['mass']<a['mass'] and b['lo']>a['hi']]
            efficient=not dominates
            record=not pareto or a['lo']>pareto[-1]['hi']
            assert efficient==record
            if efficient:
                pareto.append(a)
            full.append(dict(CaseIndex=case,Mask=a['mask'],Parent=int(a['parent']),
                   MassRank=rank,Mass_kg=a['mass'],AddedMass_kg=a['mass']-best['mass'],
                   Lower=low(a),Upper=high(a),Dominators=len(dominates),
                   Efficient=int(efficient),FrontRank=len(pareto) if efficient else 0))
            count+=int(a['lo']>base['hi'] and a['mass']<base['mass'])
        for cut in sorted({0}|{a[k]for a in items for k in ('lo','hi')}):
            brute=min((a for a in items if a['lo']>=cut),key=lambda a:a['mass'],default=None)
            choice=next((a for a in pareto if a['lo']>=cut),None)
            assert choice==brute
            samples+=1
        summary.append(dict(CaseIndex=case,Feasible=len(items),Efficient=len(pareto),Changes=len(pareto)-1,
             LightMask=best['mask'],LightMass_kg=best['mass'],LightLower=low(best),LightUpper=high(best),
             BestMask=top['mask'],BestMass_kg=top['mass'],BestLower=low(top),BestUpper=high(top),
             AddedMass_kg=top['mass']-best['mass'],ParentMask=base['mask'],ParentMass_kg=base['mass'],
             ParentLower=low(base),ParentUpper=high(base),ParentGain=int(top['lo']>base['hi']),
             LighterWithHigherLimit=count))
        assert pareto[-1]==top
    print('Within-geometry comparisons and endpoint checks',comparisons,samples)
    print('Smallest mass gap (kg) and lower bound on limit separation',min(dm),min(dl))
    print('Feasible and nondominated',len(full),sum(a['Efficient']for a in full))
    print('Cases with larger limit than feasible parents',[a['CaseIndex']for a in summary if a['ParentGain']])
    save(out/'mass_capacity.csv',full)
    save(out/'frontiers.csv',summary)
    omission_summary(out,root)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True)
    args=p.parse_args()
    run(args.output,args.root)

