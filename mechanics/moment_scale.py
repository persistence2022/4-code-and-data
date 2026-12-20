from pathlib import Path
import argparse,json,math,heapq
from fractions import Fraction as Q
from statistics import median
from collections import Counter
import numpy as np
from angular_enclosures import transforms,integer_field,U
from rotation_windows import scale
from rotation_cover import classify
from all_angles import certify
from summarize import read,save

def moment_interval(f):
    m=f[0]
    assert all(a==b==0 for _,a,b in m[6:])
    csq=sum(c*c for c,_,_ in m[6:])
    assert csq>0
    lower=Q(0)
    heap=[]
    T,L,H=transforms(4)
    counter=0
    def push(x,y,depth):
        nonlocal lower,counter
        assert all(v>0 for v in y)
        lower=max(lower,Q(x[0],y[0]),Q(x[4],y[4]))
        upper=max(Q(a,b)for a,b in zip(x,y))
        if upper>lower:
            counter+=1
            heapq.heappush(heap,(-upper,counter,x,y,depth))
    for b in [2,4]:
        for sig in [1,-1]:
            nums=[];dens=[]
            for j in range(-2,3):
                q=4+j*j
                nums.append(sum((q*c+sig*((4-j*j)*x+4*j*y))**2 for c,x,y in m[b:b+2]))
                dens.append(q*q*csq)
            x=T@np.asarray(nums,dtype=object)
            y=T@np.asarray(dens,dtype=object)
            for mat in [L,H]:
                push(mat@x,mat@y,1)
    assert lower>0
    while heap and -heap[0][0]>lower*(1+Q(1,1<<36)):
        _,_,x,y,d=heapq.heappop(heap)
        assert d<45
        for mat in [L,H]:
            push(mat@x,mat@y,d+1)
    upper=max(lower,-heap[0][0]) if heap else lower
    assert upper>=lower and (upper-lower)*(1<<36)<=lower
    return lower,upper

def stationary(z):
    ratio=0.
    for k in ['M0','M1']:
        c,a,b=np.array(z[k],dtype=float).T
        for sig in (-1,1):
            v=np.stack((c+sig*a,sig*2*b,c-sig*a),axis=1)
            p=sum(np.convolve(x,x) for x in v)
            poly=np.polynomial.polynomial
            coeff=poly.polysub(poly.polymul(poly.polyder(p),[1,0,1]),poly.polymul(p,[0,4]))
            times=[-1.,0.,1.]+[t.real for t in poly.polyroots(coeff) if abs(t.imag)<1e-6 and abs(t.real)<1]
            ratio=max(ratio,*(np.linalg.norm(c+sig*(a*(1-t*t)+2*b*t)/(1+t*t)) for t in times))
    return ratio/np.linalg.norm(np.array(z['C'])[:,0])

def category(window,low,high):
    if window is None:return 'floor'
    l,L,u,U=window
    if high<l*l:return 'below'
    if low>U*U:return 'above'
    if low>L*L and high<u*u:return 'switch'
    raise ArithmeticError('Interval requires refinement')

def distinct(z,f,r,lam):
    lo,hi=r
    z1,f1=scale(z,f,lam)
    v,_,_,_=certify(f1,1,hi*10**6+U,U*10**6)
    assert v in ['exceeds','bounded']
    if v=='bounded':
        assert certify(f1,1,lo*10**6+U,U*10**6)[0]=='bounded'
        return False
    reply,_=classify(z1,f1,1,lo,hi)
    assert reply in ['exists','excluded']
    return reply=='exists'

def run(src,out,source_release,direct=True):
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    fields=json.loads(src.read_text(encoding='utf-8-sig'))
    windows={v['ID']:tuple(Q(v[k+'Fraction']) for k in ('MinLo','MinHi','MaxLo','MaxHi'))for v in read(out/'robust_windows.csv')}
    cls={v['ID']:v for v in read(out/'classification.csv')if v['Cohort']=='general' and v['Amplification']=='1'and v['Amplitude']=='1'}
    levels={(v['ID'],v['Envelope']):(int(v['LowerNumerator']),int(v['UpperNumerator']))for v in read(out/'envelopes.csv')if v['Amplification']=='1'}
    rel={(int(v['CaseIndex']),int(v['Element'])):v['ReleasePattern']for v in read(source_release)}
    rows=[];effects=[];scales=[Q(1,2),Q(3,4),Q(9,10),Q(1),Q(11,10),Q(5,4),Q(3,2),Q(2)]
    errs=[]
    assert len(cls)==len(fields)==1344
    for idx,z in enumerate(fields,1):
        key=z['ID'];v=cls[key];g=int(v['CaseIndex'])
        f=integer_field(z,1);w=windows.get(key)
        if w is None:assert (levels[key,'R'][1]-levels[key,'Jend'][0])*10**6<U
        a,b=moment_interval(f)
        c=stationary(z)
        errs.append(max(0.,math.sqrt(float(a))/c-1,c/math.sqrt(float(b))-1))
        assert errs[-1]<1e-10
        den=1<<48
        lam=Q(round(math.sqrt(float((a+b)/2))*den),den)
        m=f[0];q=sum(s*s for v0 in m[6:]for s in v0)
        fro=Q(max(sum(s*s for v0 in m[j:j+2]for s in v0)for j in (2,4)),q)
        perp=all(m[j][i]*m[6][0]+m[j+1][i]*m[7][0]==0 for j in [2,4]for i in range(3))
        sel=rel[g,int(z['ElementIndex'])]
        row=dict(ID=key,CaseIndex=g,Template=v['Template'],Topology=v['Topology'],MemberClass=z['MemberClass'],ReleasePattern=sel,Orthogonal=int(perp),EndToInteriorSquaredLower=str(a),EndToInteriorSquaredUpper=str(b),OriginalRatio=math.sqrt(2/float(a+b)),UnitStatus=category(w,Q(1),Q(1)),FrobeniusStatus=category(w,fro,fro))
        assert (row['UnitStatus']=='switch')==(v['FullCircle']=='both')
        for h in scales:
            row['Ratio'+str(int(h*100))]=category(w,a*h*h,b*h*h)
        chk=category(w,lam*lam,lam*lam)
        assert chk==row['Ratio100']
        if direct and w is not None:
            assert distinct(z,f,levels[key,'R'],lam)==(chk=='switch')
        rows.append(row)
        if idx%120==0:print('Moment ratios',idx,flush=True)
    def summary(u,h):
        ct=Counter(r[h] for r in u)
        return {k:int(ct[k])for k in ['below','switch','above','floor']}
    for grp in (1,2):
        u=[r for r in rows if r['MemberClass']==grp]
        for h in ['UnitStatus','FrobeniusStatus']+['Ratio'+str(int(z*100))for z in scales]:
            effects.append(dict(MemberClass=grp,Contrast=h,Fields=len(u),MedianOriginalRatio=median(r['OriginalRatio']for r in u),**summary(u,h)))
    save(out/'moment_ratios.csv',rows)
    save(out/'moment_scale_counts.csv',effects)
    pairs=[]
    for tpl in range(1,9):
        for grp in (1,2):
            u=[r for r in rows if r['MemberClass']==grp and int(r['Template'])==tpl]
            assert len(u)==84
            pairs.append(dict(Template=tpl,MemberClass=grp,Original=summary(u,'UnitStatus')['switch'],EqualPeak=summary(u,'Ratio100')['switch'],EqualFrobenius=summary(u,'FrobeniusStatus')['switch']))
    save(out/'moment_scale_by_template.csv',pairs)
    print('Largest relative distance of stationary-point estimate from enclosure',max(errs))
    print('Original and equal-peak counts',[(e['MemberClass'],e['Contrast'],e['switch'])for e in effects if e['Contrast']in ('UnitStatus','Ratio100')])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--releases',type=Path,required=True)
    a=p.parse_args()
    run(a.input,a.output,a.releases)
