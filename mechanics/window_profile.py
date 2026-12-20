import argparse,math
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict,Counter
from angular_enclosures import U,integer_field
from all_angles import certify
from direct_check import fields
from rotation_cover import classify
from rotation_windows import scale
from summarize import read,save
def sweep(iv):
    events=Counter()
    for a,b in iv:
        assert a<b
        events[a]+=1;events[b]-=1
    points=sorted(events)
    d=0;peak=0;plateaux=[]
    for a,b in zip(points,points[1:]):
        d+=events[a]
        if d>peak:peak=d;plateaux=[]
        if d==peak:plateaux.append((a,b))
    return peak,plateaux
def run(src,out,verify=True):
    lookup=dict(fields(src))
    classes={x['ID']:x for x in read(out/'classification.csv') if x['Cohort']=='general' and x['Amplification']=='1' and x['Amplitude']=='1'}
    m={x['ID']:x for x in read(out/'orderings.csv') if x['Amplification']=='1'}
    e={(x['ID'],x['Envelope']):(int(x['LowerNumerator']),int(x['UpperNumerator']))for x in read(out/'envelopes.csv')if x['Amplification']=='1'}
    for key in classes:
        if m[key]['Affine']!='R':assert (e[key,'R'][1]-e[key,'Jend'][0])*10**6<U
    assert len(classes)==1344
    peak=Q(151,200)
    inner={};outer={};results=[]
    for name in ('amplitude_windows','robust_windows'):
        data=read(out/(name+'.csv'));assert len(data)==736
        intv={}
        for r in data:
            a,b,v,w=[Q(r[k+'Fraction'])for k in ('MinLo','MinHi','MaxLo','MaxHi')]
            assert 0<a<b<v<w and (b-a)*2048<=a and (w-v)*2048<=v
            k=r['ID']
            if k in classes:intv[k]=(a,b,v,w)
        assert len(intv)==712
        inner[name]={k:(x[1],x[2])for k,x in intv.items()}
        outer[name]={k:(x[0],x[3])for k,x in intv.items()}
        for hr,sel in [('inner',inner[name]),('outer',outer[name])]:
            top,ranges=sweep(sel.values());assert top==205 and len(ranges)==1
            left,right=ranges[0]
            assert left<Q(753,1000)<peak<Q(758,1000)<right
            row=dict(Intervals=name,Cover=hr,Peak=top,Left=str(left),Right=str(right))
            for j in (1,2,3):
                row['At'+str(j)]=sum(a<j<b for a,b in sel.values())
                if j!=3:assert row['At'+str(j)]=={1:190,2:84}[j]
            results.append(row)
    save(out/'peak_counts.csv',results)
    dl=[]
    for k,(a,b)in outer['robust_windows'].items():
        l,r=inner['robust_windows'][k]
        a0,b0=outer['amplitude_windows'][k];l0,r0=inner['amplitude_windows'][k]
        assert b>=r and r0<=b0 and a0<=l and b0>=r
        x=classes[k]
        dl.append(dict(ID=k,CaseIndex=x['CaseIndex'],Class=x['MemberClass'],Template=x['Template'],EntryLower=float(a),EntryUpper=float(l),ExitLower=float(r),ExitUpper=float(b)))
    save(out/'window_data.csv',dl)
    if not verify:return
    reg=[]
    for i,k in enumerate(classes,1):
        z=lookup[k];t,v=scale(z,integer_field(z,1),peak)
        rl,rh=e[k,'R'];endlo,_=e[k,'Jend']
        y,n,d,pt=certify(v,1,rh*10**6+U,U*10**6)
        assert y!='unknown'
        if y=='bounded':
            yy,n,d,pt=certify(v,1,rl*10**6+U,U*10**6)
            assert yy=='bounded'
        floor=(rh-endlo)*10**6<=U
        if floor:exist,arcs='endpoint_floor',[]
        else:exist,arcs=classify(t,v,1,rl,rh)
        both=(exist=='exists' and y=='exceeds')
        for intervals in [inner['robust_windows'],outer['robust_windows']]:
            assert both==(k in intervals and intervals[k][0]<peak<intervals[k][1])
        reg.append(dict(ID=k,Amplitude=str(peak),Aligned=y,Cells=n,Depth=d,AboveChart=pt[0],AboveAngular=pt[1],AboveStation=pt[2],
          Below=exist,ArcCount=len(arcs),AngleChart=arcs[0][0]if exist=='exists' else '',AngleNumerator=arcs[0][1]if exist=='exists' else '',
          AngleDenominator=arcs[0][3]if exist=='exists' else '',Both=int(both)))
        if i%100==0:print('Independent fixed-amplitude comparisons',i,flush=True)
    assert sum(x['Both']for x in reg)==205
    save(out/'peak_direct.csv',reg)
    print('Maximum count',sum(x['Both']for x in reg))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.input,a.output)
