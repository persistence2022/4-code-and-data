from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from math import isfinite,fsum,pi
from statistics import median
from summarize import read,save
import argparse
def evaluate(base,output,reference,ordered):
    s=base/'vendor/computation/data/derived'
    c=base/'results/structure/common9'
    output.mkdir(exist_ok=True,parents=True)
    cohort={int(v['CaseIndex']):v for v in read(s/'cohort.csv') if v['Partition']=='test'}
    t={int(x['CaseIndex']):int(x['Slot'])-2 for x in cohort.values()}
    ids={int(v['InputRow']):v for v in read(c/'all_returned_comparisons.csv') if int(v['CaseIndex']) in cohort}
    raw=defaultdict(dict)
    for row in read(c/'fresh_nine_constraints.csv'):
        index=int(row['InputRow'])
        if index not in ids:continue
        low,hi=float(row['Lower']),float(row['Upper'])
        state='pass'if hi<=1.00000001 else 'violation' if low>1.00000001 else 'unresolved'
        assert low<=hi and state==row['Status']
        raw[index][row['Constraint']]=state
    assert len(raw)==192
    field={};returns={}
    for h,vals in raw.items():
        v=ids[h]
        assert len(vals)==9 and v['StoredStatus']==v['FreshStatus']
        k=int(v['PhysicalIndex']);i=int(v['CaseIndex'])
        a=vals.pop('Stability');b=vals.pop('MemberEndStabilityEnvelope')
        status='pass'if set(vals.values())=={'pass'} else 'violation'if 'violation' in vals.values() else 'unresolved'
        x=dict(PhysicalIndex=k,Geometry=i,Template=t[i],OtherSeven=status,Spatial=a,Endpoint=b)
        if k in field:assert field[k]==x
        else:field[k]=x
        assert (status==a==b=='pass')==(v['FreshStatus']=='pass')
        returns[i,v['Arm']]=int(v['FreshStatus']=='pass')
    assert len(field)==139
    save(output/'fixed_designs.csv',list(field.values()))
    n=Counter((x['Spatial'],x['Endpoint']) for x in field.values()if x['OtherSeven']=='pass')
    assert n=={('pass','pass'):52,('pass','violation'):10,('violation','pass'):23,('violation','violation'):40}
    selected,legs,layout=[],[],[]
    for j in range(1,9):
        rows=sorted([i for i in t if t[i]==j])
        assert len(rows)==6 and len({cohort[i]['Topology']for i in rows})==6
        assert len({(cohort[i]['Nseg'],cohort[i]['Eta'],cohort[i]['Db_mm'])for i in rows})==1
        v=[i for i in rows if cohort[i]['TopologyLabel']=='V']
        assert len(v)==1
        others=[i for i in rows if i not in v]
        low={int(cohort[i]['Nedge'])for i in others}
        assert len(low)==1
        n=low.pop();m=int(cohort[v[0]]['Nedge'])
        assert m==n+n%2
        selected+=others+(v if n==m else [])
        layout.append(dict(Template=j,Segments=cohort[v[0]]['Nseg'],TaperRatio=cohort[v[0]]['Eta'],Base_mm=cohort[v[0]]['Db_mm'],LegsOther=n,LegsV=m,CaseV=v[0]))
    assert set(cohort)-set(selected)=={53,55,57,59}
    for category,cases in [('all',list(t)),('common_legs',selected),('adjusted_legs',[i for i in t if i not in selected])]+[(cohort[i]['TopologyLabel'],[j for j in t if cohort[j]['Topology']==cohort[i]['Topology']])for i in sorted(t) if t[i]==1]:
        counts={arm:sum(returns[i,arm]for i in cases) for arm in ['a00','a01','a10','a11']}
        legs.append(dict(Set=category,Geometries=len(cases),**counts))
    assert legs[1]['a10']==29 and legs[1]['a11']==39
    save(output/'leg_sensitivity.csv',legs)
    save(output/'geometry_templates.csv',layout)
    templates=[];pmf=[];keep=[];summary=[]
    for a,b in [('a11','a10'),('a11','a01'),('a10','a00'),('a01','a00')]:
        diff={j:returns[j,a]-returns[j,b] for j in t}
        contrast=a+'-'+b
        net=[]
        for h in range(1,9):
            samples=[i for i in t if t[i]==h];assert len(samples)==6
            d=[diff[i]for i in samples]
            net.append(sum(d))
            templates.append(dict(Contrast=contrast,Template=h,PassA=sum(returns[i,a]for i in samples),PassB=sum(returns[i,b]for i in samples),Gains=d.count(1),Losses=d.count(-1),Net=sum(d)))
        counts=Counter({0:1})
        for _ in range(8):
            q=Counter()
            for j,v in counts.items():
                for x in net:q[j+x]+=v
            counts=q
        assert sum(counts.values())==8**8
        acc=0;lo=None;hi=None
        for j,v in sorted(counts.items()):
            acc+=v
            if acc*40>=8**8 and lo is None:lo=100*j/48
            if acc*40>=39*8**8 and hi is None:hi=100*j/48
            pmf.append(dict(Contrast=contrast,NetGainSum=j,Difference_pp=100*j/48,OrderedResampleCount=v,TotalOrderedResamples=8**8,Probability=v/8**8))
        deleted=[]
        for i,j in combinations(range(8),2):
            left=sum(net)-net[i]-net[j];deleted.append(100*left/36)
            keep.append(dict(Contrast=contrast,OmittedTemplate1=i+1,OmittedTemplate2=j+1,Net=left,Remaining=36,Difference_pp=deleted[-1]))
        summary.append(dict(Contrast=contrast,Gain=sum(v>0 for v in diff.values()),Loss=sum(v<0 for v in diff.values()),Difference_pp=100*sum(net)/48,Lower_pp=lo,Upper_pp=hi,DeleteTwoMin_pp=min(deleted),DeleteTwoMax_pp=max(deleted)))
    for name,table in [('exact_bootstrap_distribution',pmf),('template_effects',templates),('delete_two',keep),('paired_sensitivity',summary)]:save(output/(name+'.csv'),table)
    coeff=read(reference/'results/design/group_geometry_and_mass.csv')
    kg={(int(x['CaseIndex']),x['Arm'],int(x['GroupID'])):float(x['NodalLength_mm'])*pi*float(x['Thickness_mm'])*(float(x['Diameter_mm'])-float(x['Thickness_mm']))*float(x['Density_kg_per_mm3']) for x in coeff}
    states=defaultdict(list)
    for v in read(reference/'results/combinations/section_combinations.csv'):
        i=int(v['CaseIndex']);m=int(v['Mask'])
        groups=list(map(int,v['ChangedGroupOrder'].split(';')))if v['ChangedGroupOrder']else []
        new={h for k,h in enumerate(groups)if (m>>k)&1}
        mass=fsum(kg[i,'a11' if g in new else 'a10',g]for g in range(1,1+len(v['SectionIDs'].split(';'))))
        assert abs(mass-float(v['Mass_kg']))<1e-7
        states[i].append((mass,m,v['Status']))
    assert set(states)==set(t)
    popped=defaultdict(list);rowkey={}
    for v in read(ordered/'popped.csv'):
        i=int(v['CaseIndex']);m=int(v['Mask'])
        assert int(v['Rank'])==len(popped[i])+1
        popped[i].append((float(v['Mass_kg']),m,v['Status'],v['Source']))
        if v['Source']=='new':rowkey[i,m]=0
    allbounds={(int(a['CaseIndex']),int(a['Mask']),a['Constraint']):a for a in read(reference/'results/combinations/section_bounds.csv')}
    for x in read(ordered/'new_bounds.csv'):
        i,m=int(x['CaseIndex']),int(x['Mask'])
        rowkey[i,m]+=1
        y=allbounds[i,m,x['Constraint']]
        assert all(x[f]==y[f]for f in ('Lower','Upper','Status'))
    assert len(rowkey)==90 and set(rowkey.values())=={9}
    comp=[];minimal=[]
    for x in read(ordered/'mass_order.csv'):
        i=int(x['CaseIndex']);last=int(x['Combinations'])-1
        seq=sorted(states[i]);parents={0,last};ns=len(seq)
        assert ns==last+1 and set(r[1]for r in seq)==set(range(ns))
        assert all(u[0]-v[0]>1e-6 for v,u in zip(seq,seq[1:]))
        trace=popped[i];pp=next((j+1 for j,x in enumerate(seq) if x[2]=='pass'),ns)
        assert len(trace)==pp==int(x['Popped'])
        for j,(w,m,q,z) in enumerate(trace):
            mass,mask,label=seq[j]
            assert m==mask and q==label and abs(mass-w)<1e-7 and (z=='new')==(m not in parents)
        chosen=[r for r in seq if r[2]=='pass']
        parent=next((r for r in chosen if r[1]in parents),None)
        best=chosen[0]if chosen else None
        if best:assert int(x['WinningMask'])==best[1] and abs(float(x['WinningMass_kg'])-best[0])<1e-7
        else:assert not isfinite(float(x['WinningMask']))
        assert sum(y[3]=='new' for y in trace)==int(x['NewChecks'])
        single=parent;calls=0
        for r in seq:
            if r[1] in parents or (r[1]^last).bit_count()!=1:continue
            if single and r[0]>=single[0]:break
            calls+=1
            if r[2]=='pass':single=r;break
        cand=[a for a in seq if a[1]not in parents]
        available=[a for a in cand if not parent or a[0]<parent[0]]
        necessary=[a for a in cand if not best or a[0]<best[0]]
        assert all(a[2]=='violation'for a in necessary)
        needs_winner=int(best is not None and best[1]not in parents)
        assert len(necessary)+needs_winner==int(x['NewChecks'])
        minimal.append(dict(Geometry=i,All=len(cand),BelowIncumbent=len(available),LowerFailures=len(necessary),NewWinner=needs_winner,Ordered=int(x['NewChecks'])))
        cost=lambda a:'no pass'if not a else a[0]
        gap=lambda a:''if not best else a[0]-best[0]
        comp.append(dict(Geometry=i,Template=t[i],ChangedGroups=last.bit_count(),AllChecks=ns-len(parents),SortedChecks=int(x['NewChecks']),SingleChecks=calls,Minima=int(bool(best)),ParentMass_kg=cost(parent),SingleMass_kg=cost(single),Minimum_kg=cost(best),ParentGap_kg=gap(parent),SingleGap_kg=gap(single)))
    assert len(comp)==48
    save(output/'comparison.csv',comp)
    assert [sum(a[f]for a in minimal) for f in ['All','BelowIncumbent','LowerFailures','NewWinner','Ordered']]==[270,196,87,3,90]
    save(output/'ordered_counts.csv',minimal)
    assert [sum(v[h]for v in comp)for h in ('AllChecks','SortedChecks','SingleChecks','Minima')]==[270,90,21,42]
    print('Gap to within-pair minimum',[(v['Geometry'],v['ParentGap_kg'],v['SingleGap_kg'])for v in comp if v['ParentGap_kg']])
    print(summary)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--base',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--ordered',type=Path)
    a=p.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions.')
    evaluate(a.project,a.output,a.base,a.ordered or a.base/'results/ordered')
