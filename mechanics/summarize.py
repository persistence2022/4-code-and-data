from pathlib import Path
from collections import Counter,defaultdict
from statistics import median
import csv,math,sys,argparse
ROOT=Path(__file__).resolve().parents[1]
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def save(p,rows):
    with p.open('w',newline='',encoding='utf8') as fp:
        a=csv.DictWriter(fp,fieldnames=list(rows[0]));a.writeheader();a.writerows(rows)
def near(a,b,tol=1e-9):return math.isclose(float(a),float(b),abs_tol=tol,rel_tol=1e-10)
def cases(base):return {x['CaseName']:x for x in read(base/'results/design/paired_a10_a11_all48.csv')}
def rotations(base,path):
    o=read(path/'orderings.csv');a=read(path/'all_angles.csv');c=read(path/'rotation_cover.csv')
    lookup=cases(base)
    rows=[];summary=[];classes={};threshold=1.00000001
    grids={x['ID']:x for x in read(base/'project/results/mechanisms/cohort_grid_metrics.csv')}
    assert len(grids)==1344
    for g in '10':
        for l,label in [('1','Unit'),('2','Double')]:
            h={x['ID']:x['Below'] for x in c if x['Amplification']==g and x['Amplitude']==l}
            b={x['ID']:x['Result'] for x in a if x['Amplification']==g and x['Amplitude']==l and x['Test'].startswith('R')}
            exceed={x['ID']:x['Result'] for x in a if x['Amplification']==g and x['Amplitude']==l and x['Test']=='nominal'}
            assert len(h)==len(b)==1373 and len(exceed)==(1373 if g=='1' else 0)
            for x in o:
                if x['Amplification']!=g:continue
                key=x['ID'];gen=key in grids
                if gen and g=='1':
                    assert x['BaselineBand1em9']==grids[key]['GridControl'].replace('near_equal','band')
                above=(b[key]=='exceeds');below=(h[key] not in ('excluded','endpoint_floor'))
                cat='both' if above and below else 'J' if above else 'R' if below else 'band'
                if float(x['R'])-float(x['Jend'])<1.e-6:assert not below
                else:assert float(x['R'])-float(x['J0'])>1.001e-6
                z=[x['At'+label+suffix] for suffix in ['0','120','Minus120']]
                assert 'undecided' not in z
                assert ('R' not in z or below) and ('J' not in z or above)
                classes[key,g,l]=cat
                tau=threshold if gen else 1
                pe=max(float(x['R']),float(x[f'J{l}_0']))
                assert abs(pe-tau)>1e-8 and abs(float(x['R'])-1)>1.e-8
                ref=lookup.get(x['CaseName'],{})
                rows.append(dict(ID=key,Cohort='general' if gen else 'control',CaseName=x['CaseName'],CaseIndex=ref.get('CaseIndex',x['CaseName'].split('_')[0][4:]),
                   Template= int(ref['TemplateSlot'])-2 if gen else '',Topology=ref.get('TopologyLabel',''),Transition=ref.get('Transition',''),MemberClass=x['MemberClass'],
                   Amplification=g,Amplitude=l,AtZero=z[0],AtPlus120=z[1],AtMinus120=z[2],FullCircle=cat,
                   SwitchPlus120=int({z[0],z[1]}=={'R','J'}),SwitchMinus120=int({z[0],z[2]}=={'R','J'}),
                   SwitchThreeAngles=int({'R','J'}<=set(z)),JointAtZero='violation' if pe>tau else 'pass',
                   JointAnyRotation=('violation' if (exceed[key]=='exceeds' or float(x['R'])>threshold) else 'pass') if g=='1' and gen else ''))
            for kind in ['general','control']:
                q=[x for x in rows if x['Amplitude']==l and x['Amplification']==g and x['Cohort']==kind]
                sw=[x for x in q if x['FullCircle']=='both'];ct=Counter(x['FullCircle'] for x in q)
                sub=[x for x in sw if x['Transition']!='gained_pass']
                summary.append(dict(Cohort=kind,Amplification=g,Amplitude=l,Fields=len(q),Both=ct['both'],Jonly=ct['J'],Ronly=ct['R'],BandOnly=ct['band'],
                  FromR=sum(x['AtZero']=='R'for x in sw),FromJ=sum(x['AtZero']=='J'for x in sw),
                  AtPlus120=sum(x['SwitchPlus120']for x in q),AtMinus120=sum(x['SwitchMinus120']for x in q),
                  AtThree=sum(x['SwitchThreeAngles']for x in q),Geometries=len({x['CaseIndex']for x in sw}),
                  Templates=len({x['Template'] for x in sw}) if kind=='general' else '',BraceSwitches=sum(x['MemberClass']=='2' for x in sw) if kind=='general' else '',
                  OutsideGains=len(sub) if kind=='general' else '',OutsideGeometries=len({x['CaseIndex']for x in sub}) if kind=='general' else '',
                  BaselineViolations=sum(x['JointAtZero']=='violation' for x in q),
                  AnyRotationViolations=sum(x['JointAnyRotation']=='violation'for x in q) if g=='1'and kind=='general'else ''))
    assert len(rows)==5492
    save(path/'classification.csv',rows);save(path/'class_counts.csv',summary)
    moves=[]
    for left,right in [(('1','1'),('1','2')),(('1','1'),('0','1')),(('1','2'),('0','2'))]:
        counts=Counter((classes[k,*left],classes[k,*right]) for k in grids)
        for x in ['both','J','R','band']:
            for y in ['both','J','R','band']:
                moves.append(dict(Start_g=left[0],Start_lambda=left[1],End_g=right[0],End_lambda=right[1],Start_class=x,End_class=y,Fields=counts[x,y]))
    save(path/'class_transitions.csv',moves)
    for q in summary:print(q)
def combinations(base,path):
    z=read(path/'section_combinations.csv');q=read(path/'section_bounds.csv')
    info={int(x['CaseIndex']):x for x in cases(base).values()}
    geo={(int(x['CaseIndex']),x['Arm'],int(x['GroupID'])):x for x in read(base/'results/design/group_geometry_and_mass.csv')}
    rev=read(base/'results/design/group_reversion_effects.csv')
    tb=read(base/'results/design/paired_constraint_intervals_all48.csv')
    index={(int(x['CaseIndex']),x['Constraint']):x for x in tb}
    states=defaultdict(dict);bounds=defaultdict(dict);summary=[];edges=[];masserr=0
    for a in z:
        i=int(a['CaseIndex']);m=int(a['Mask'])
        assert m not in states[i];states[i][m]=a
    for a in q:
        i=int(a['CaseIndex']);m=int(a['Mask'])
        assert a['Constraint'] not in bounds[i,m];bounds[i,m][a['Constraint']]=a
        lo=float(a['Lower']);hi=float(a['Upper']);assert lo<=hi
        assert a['Status']==('pass' if hi<=1.00000001 else 'violation' if lo>1.00000001 else 'unresolved')
    assert set(states)==set(info)
    def violation(rows):return ';'.join(x['Constraint'] for x in rows.values() if x['Status']=='violation')
    for i in sorted(states):
        st=states[i];f=info[i];n=int(f['TotalGroups'])
        changes=[j for j in range(1,n+1) if geo[i,'a10',j]['SectionID']!=geo[i,'a11',j]['SectionID']]
        r=len(changes);last=2**r-1
        assert len(st)==2**r and len(set(x['SectionIDs']for x in st.values()))==2**r
        for m in range(last+1):
            x=st[m];u=bounds[i,m];assert len(u)==9
            assert x['ChangedGroupOrder']==';'.join(map(str,changes)) and m.bit_count()==int(x['GroupsAtA11'])
            sel={j for t,j in enumerate(changes)if (m>>t)&1}
            data=[geo[i,'a11' if j in sel else 'a10',j] for j in range(1,n+1)]
            assert [int(y['SectionID']) for y in data]==list(map(int,x['SectionIDs'].split(';')))
            mass=math.fsum(math.pi*float(v['Thickness_mm'])*(float(v['Diameter_mm'])-float(v['Thickness_mm']))*float(v['NodalLength_mm'])*float(v['Density_kg_per_mm3']) for v in data)
            masserr=max(masserr,abs(mass-float(x['Mass_kg'])))
            assert near(mass,x['Mass_kg'],1e-7)
            if x['Status']=='pass':
                assert all(t['Status']=='pass' for t in u.values()) and max(float(x[k])for k in ['DirectionGap','ElasticGap','EndpointGap'])<=1.00001e-5
            else:assert x['Status']=='violation'and violation(u)
            if m in [0,last]:
                for prefix in (['A10','A11'] if last==0 else ['A10' if m==0 else 'A11']):
                    for k,t in u.items():
                        orig=index[i,k]
                        assert t['Status']==orig[prefix+'Status']
                        for direction in ['Lower','Upper']:assert near(t[direction],orig[prefix+direction],1e-8)
        for a in [k for k in rev if int(k['CaseIndex'])==i]:
            t=changes.index(int(a['RestoredGroup']));x=st[last^(1<<t)]
            assert a['CommonStatus']==x['Status']and near(a['IndependentMass_kg'],x['Mass_kg'],1e-7)
            for k in ['MaximumLower','MaximumUpper']:assert near(a[k],x[k],1e-8)
        ok=[m for m,t in st.items()if t['Status']=='pass']
        best=min(ok,key=lambda m:float(st[m]['Mass_kg'])) if ok else None
        mandatory=[j for t,j in enumerate(changes) if ok and all(m>>t&1 for m in ok)]
        for m in sorted(st):
            for t,j in enumerate(changes):
                if m>>t&1:continue
                a=m|(1<<t)
                edges.append(dict(CaseIndex=i,Transition=f['Transition'],Group=j,SourceMask=m,DestinationMask=a,From=st[m]['Status'],To=st[a]['Status'],MassChange_kg=float(st[a]['Mass_kg'])-float(st[m]['Mass_kg']),ViolatedAtSource=violation(bounds[i,m]),ViolatedAtDestination=violation(bounds[i,a])))
        moves=[x for x in edges if x['CaseIndex']==i]
        assert len(moves)==r*(2**r)//2
        improvement=float(st[last]['Mass_kg'])-float(st[best]['Mass_kg']) if ok else None
        summary.append(dict(CaseIndex=i,Template=int(f['TemplateSlot'])-2,Topology=f['TopologyLabel'],Transition=f['Transition'],Changed=r,Designs=len(st),Feasible=len(ok),MinChanges=min((m.bit_count() for m in ok),default=''),Mandatory=';'.join(map(str,mandatory)),
              AllEdges=len(moves),LostPass=sum(x['From']=='pass' and x['To']=='violation'for x in moves),GainedPass=sum(x['From']=='violation'and x['To']=='pass'for x in moves),
              LightestMask=best,LightestMass_kg=st[best]['Mass_kg'] if ok else '',LightestGroups=';'.join(str(j) for t,j in enumerate(changes)if ok and (best>>t)&1),SavingVsA11_kg=improvement,
              SavingVsA11_percent=100*improvement/float(st[last]['Mass_kg'])if ok else '',BestVsA10_percent=100*(float(st[best]['Mass_kg'])/float(st[0]['Mass_kg'])-1) if ok else ''))
    save(path/'case_summary.csv',summary);save(path/'one_group_edges.csv',edges)
    print('Recombinations',len(z),'intervals',len(q),'maximum mass difference (kg)',masserr)
    for a in ['gained_pass','retained_pass','remaining_nonpass']:
        print(a,[(k,sum(x[k] for x in summary if x['Transition']==a))for k in ['Designs','Feasible','AllEdges','LostPass','GainedPass']])
    print('Edge pairs',Counter((x['From'],x['To'])for x in edges))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    p=argparse.ArgumentParser();p.add_argument('--base',type=Path,default=ROOT)
    p.add_argument('--rotations',type=Path);p.add_argument('--combinations',type=Path)
    a=p.parse_args()
    if a.rotations:rotations(a.base,a.rotations)
    if a.combinations:combinations(a.base,a.combinations)
