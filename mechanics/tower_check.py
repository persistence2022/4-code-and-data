import argparse,json,math
from decimal import Decimal as D,localcontext
from pathlib import Path
from collections import defaultdict
import numpy as np
from summarize import read,save

def evaluate(r,v):
    with localcontext() as ctx:
        ctx.prec=80
        scale=D(v['Denominator'])
        s=D(v['StationNumerator'])/scale
        t=D(v['AngleNumerator'])/scale
        sig=D(v['Chart'])
        ct=sig*(1-t*t)/(1+t*t)
        st=sig*2*t/(1+t*t)
        a=list(map(D.from_float,r.tolist()))
        assert abs(sig)==1 and -1<=t<=1 and 0<s<1
        def action(j):
            return a[j]+ct*a[j+3]+st*a[j+6]
        P,x,y=((1-s)*action(j)+s*action(j+9) for j in (2,3,4))
        P=max(-P,D(0))
        u,w,Ar,Br,NE=a[20:]
        size=((x*x+y*y)*(u*u+w*w)).sqrt()
        c=(x*u+y*w)/size
        z=(y*u-x*w)/size
        assert abs(c*c+z*z-1)<D('1e-70') and NE>P
        assert abs(math.degrees(math.atan2(float(z),float(c)))%360-float(v['Phi_deg']))%360 < 1e-7 or abs(360-abs(math.degrees(math.atan2(float(z),float(c)))%360-float(v['Phi_deg'])))<1e-7
        def F(l,co,si):
            dilation=4*s*(1-s)*l
            mx=x+dilation*(co*u-si*w)
            my=y+dilation*(si*u+co*w)
            return P/Ar+(mx*mx+my*my).sqrt()/(Br*(1-D('0.88')*P/NE))
        low,high=[D.from_float(float(v[k]))for k in ('Lower','Upper')]
        tau=D('1.00000001')
        assert high-low==D(2)**(-30)
        assert F(low,c,z)<=tau<F(high,c,z)
        assert (F(1,c,z)<=tau)==(v['AtUnit']=='pass') and F(1,1,0)<=tau
        for k,y0 in zip(('AlignedInteraction','UnrotatedInteraction','UnitAlignedAtWitness','UnitOriginalAtWitness'),
                        [F(high,c,z),F(high,1,0),F(1,c,z),F(1,1,0)]):
            assert abs(float(v[k])-float(y0))<5e-14

def coefficients(f):
    v=[]
    for j,k in enumerate(('M0','M1')):
        for p in range(3):
            v.extend([-f['P'][j][p],f[k][0][p],f[k][1][p]])
    v.extend([f['C'][0][0],f['C'][1][0],f['Ar'],f['Br'],f['NE']])
    return np.asarray(v)

def run(src,out,root):
    main=root/'results'
    raw=read(out/'directional_radius.csv')
    metadata={(int(a['CaseIndex']),int(a['Member'])):a for a in read(src/'tower_members.csv')}
    general={a['CaseName']:int(a['CaseIndex'])for a in read(main/'rotations/field_selection.csv')}
    selection=defaultdict(list)
    for sample in json.loads((root/'project/input/fields_unique.json').read_text('utf-8-sig')):
        selection[general[sample['CaseName']]].append(sample)
    subsets=defaultdict(list)
    for r in read(main/'rotations/classification.csv'):
        if r['Cohort']=='general' and r['Amplification']=='1':
            subsets[int(r['CaseIndex']),int(r['Amplitude'])].append(r['JointAnyRotation']=='pass')
    current={(int(row['CaseIndex']),int(row['Mask'])):row for row in raw}
    inputs=read(main/'combinations/section_combinations.csv')
    assert set(current)=={(int(a['CaseIndex']),int(a['Mask']))for a in inputs if a['Status']=='pass'}
    designs=defaultdict(list)
    matched=0
    witnesses=[]
    for (ci,mask),v in current.items():
        data=np.fromfile(src/f'tower_{ci:03d}_{mask:03d}.bin',dtype='<f8').reshape(-1,25)
        assert len(data)==int(v['Fields'])
        records={(int(a[0]),int(a[1])):a for a in data}
        assert len(records)==len(data)
        member=int(v['Member']);load=int(v['Load'])
        evaluate(records[member,load],v)
        m=metadata[ci,member]
        general_members={int(g['ElementIndex']) for g in selection[ci]}
        a11=int(v['IsA11'])
        if a11:
            assert len(selection[ci])==28 and len(general_members)==2
            for g in selection[ci]:
                b=coefficients(g)
                r=records[g['ElementIndex'],g['LoadCaseIndex']][2:]
                assert np.max(abs(r-b)/np.maximum(1,abs(b)))<=1e-7
                matched+=1
        witnesses.append(dict(CaseIndex=ci,Mask=mask,Member=member,Group=m['Group'],MemberClass=m['MemberClass'],
                               Load=load,SelectedMember=int(member in general_members),InGeneralSet=a11*int(member in general_members)))
        designs[ci].append(v)
    assert len(current)==152 and len(designs)==42 and matched==1176
    edges=[]
    for row in read(main/'combinations/one_group_edges.csv'):
        if row['From']!='pass' or row['To']!='pass':continue
        ci=int(row['CaseIndex'])
        a,b=[current[ci,int(row[k])]for k in ('SourceMask','DestinationMask')]
        difference=float(b['Mass_kg'])-float(a['Mass_kg'])
        assert abs(difference-float(row['MassChange_kg']))<1e-6 and difference
        if difference<0:a,b=b,a
        lower=float(b['Lower'])-float(a['Upper'])
        upper=float(b['Upper'])-float(a['Lower'])
        assert lower>0 or upper<0
        edges.append(dict(CaseIndex=ci,Group=row['Group'],Light=a['Mask'],Heavy=b['Mask'],AddedMass_kg=abs(difference),
                          LowerShift=lower,UpperShift=upper,Direction='rise'if lower>0 else 'fall',
                          LightAtUnit=a['AtUnit'],HeavyAtUnit=b['AtUnit']))
    assert len(edges)==243
    summary=[];profile=[]
    def accepted(x,amp):
        assert float(x['Lower'])>=amp or float(x['Upper'])<=amp
        return float(x['Lower'])>=amp
    for ci,group in designs.items():
        ranking=sorted(group,key=lambda x:float(x['Mass_kg']))
        best=ranking[0]
        full,=[x for x in group if int(x['IsA11'])]
        passed=[x for x in ranking if accepted(x,1)]
        z=passed[0]if passed else None
        d=dict(CaseIndex=ci,Assignments=len(group),Fields=sum(int(x['Fields'])for x in group),
               PassAtUnit=len(passed),LightMask=best['Mask'],LightMass_kg=best['Mass_kg'],LightLimit=float(best['Lower']),
               HighestLimit=max(float(x['Lower'])for x in group),UnitMask=z['Mask']if z else '',
               UnitMass_kg=z['Mass_kg']if z else '',UnitChange_kg=float(z['Mass_kg'])-float(best['Mass_kg'])if z else '',
               A11Limit=full['Lower'])
        for amp in (1,2):
            sub=subsets[ci,amp];assert len(sub)==28
            a,b=all(sub),accepted(full,amp)
            assert a or not b
            d['SelectedPass'+str(amp)]=int(a)
            d['FullPass'+str(amp)]=int(b)
        summary.append(d)
    for j in range(11):
        amp=j/4
        passes=[x for x in raw if accepted(x,amp)]
        p=dict(Amplitude=amp,Assignments=len(passes),Geometries=len({x['CaseIndex']for x in passes}),
               OriginalMinima=sum(x['LightLimit']>=amp for x in summary),
               A10=sum(int(x['IsA10'])for x in passes),A11=sum(int(x['IsA11'])for x in passes))
        profile.append(p)
    for fname,table in [('contacts',witnesses),('radius_changes',edges),('geometry_limits',summary),('survival',profile)]:
        save(out/(fname+'.csv'),table)
    geometry_effects(edges,out)
    print('Verified strict upper witnesses and unit classifications',len(raw))
    print('Fields compared with selected legs and braces',matched)
    print('Heavier choice raises / lowers limit',sum(x['Direction']=='rise'for x in edges),sum(x['Direction']=='fall'for x in edges))


def geometry_effects(edges,out):
    groups=defaultdict(list)
    for e in edges:groups[e['CaseIndex']].append(e)
    def count(items,t):return sum(r['Direction']==t for r in items)
    total=len(edges)
    rows=[]
    for case,items in sorted(groups.items()):
        n=len(items)
        rise=count(items,'rise');fall=count(items,'fall')
        assert rise+fall==n
        rows.append(dict(CaseIndex=case,Pairs=n,Rise=rise,Fall=fall,FallFraction=fall/n,
                 OtherPairs=total-n,OtherRise=count(edges,'rise')-rise,OtherFall=count(edges,'fall')-fall))
    assert len(groups)==14 and len(edges)==243
    save(out/'geometry_effects.csv',rows)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    p=argparse.ArgumentParser()
    for key in ('input','output','root'):p.add_argument('--'+key,required=True,type=Path)
    args=p.parse_args()
    run(args.input,args.output,args.root)

