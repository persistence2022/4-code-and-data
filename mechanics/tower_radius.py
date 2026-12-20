from pathlib import Path
from math import isqrt,hypot,atan2,degrees
import argparse,numpy as np
from angular_enclosures import integer_field,H
from all_angles import certify,signed
from summarize import save,read

NUM=100000001
DEN=100000000
UNIT=1<<30

def as_field(r):
    u=r[2:20].reshape(2,3,3).transpose(0,2,1)
    return {'P':(-u[:,0,:]).tolist(),'M0':u[0,1:,:].tolist(),'M1':u[1,1:,:].tolist(),
      'C':[[r[20],0.,0.],[r[21],0.,0.]],'Ar':r[22],'Br':r[23],'NE':r[24],'AlphaNumerator':22,'AlphaDenominator':25}

def ceilroot(a):
    if not a:return 0
    return isqrt(a-1)+1

def first_bound(f):
    m,ar,br,ne,g=f
    assert g==22
    P=max(0,*(a+ceilroot(b*b+c*c) for a,b,c in m[:2]))
    assert P<ne
    h=br*(25*ne-22*P)*(NUM*ar-DEN*P)
    k=25*ne*ar*DEN
    c=ceilroot(m[6][0]**2+m[7][0]**2)
    assert c>0 and not any(m[6][1:]+m[7][1:])
    lower=[]
    for j in (2,4):
        x,y=m[j:j+2]
        B=ceilroot(x[0]**2+y[0]**2)+ceilroot(sum(v*v for u in (x,y) for v in u[1:]))
        rem=h-k*B
        if rem<0:return -1
        lower.append(isqrt(rem))
    return sum(lower)**2*UNIT//(4*k*c)

def test(f,amp):
    assert isinstance(amp,int)and amp>=0
    a,b,c,d,g=f
    y=[[UNIT*v for v in row]for row in a[:6]]+[[amp*v for v in row]for row in a[6:]]
    z=(y,b*UNIT,c*UNIT,d*UNIT,g)
    outcome,n,dep,pt=certify(z,1,NUM,DEN)
    assert outcome in ('exceeds','bounded')
    if outcome=='exceeds':
        sig,t,s=pt
        assert min(signed(z,sig,t,H,s,H,1,NUM,DEN))<0
        return pt
    return None

def heuristic(r):
    z=as_field(r)
    d=np.deg2rad(np.arange(0,360,10))
    s=np.linspace(.025,.975,25)[:,None]
    v=np.array([np.ones_like(d),np.cos(d),np.sin(d)])
    a,b=z['P']@v
    p=np.maximum(0,(1-s)*a+s*b)
    x1,y1=z['M0']@v;x2,y2=z['M1']@v
    B=np.hypot((1-s)*x1+s*x2,(1-s)*y1+s*y2)
    w=z['Br']*(NUM/DEN-p/z['Ar'])*(1-.88*p/z['NE'])
    return float(((w-B)/(4*s*(1-s)*hypot(*r[20:22]))).min())

def point_values(r,pt,amp):
    sig,t,i=pt
    ct=sig*(H*H-t*t)/(H*H+t*t);st=sig*2*H*t/(H*H+t*t);s=i/H
    theta=degrees(atan2(st,ct))%360
    z=as_field(r);v=np.array([1,ct,st]);c=z['C']@v
    p=max(0.,np.array([1-s,s])@(z['P']@v))
    m=(1-s)*(z['M0']@v)+s*(z['M1']@v)
    phi=degrees(atan2(c[0]*m[1]-c[1]*m[0],c@m))%360
    al=amp/UNIT*4*s*(1-s)
    den=z['Br']*(1-.88*p/z['NE'])
    base=p/z['Ar']
    F=base+(hypot(*m)+al*hypot(*c))/den
    F0=base+hypot(*(m+al*c))/den
    return dict(Member=int(r[0]),Load=int(r[1]),Chart=sig,AngleNumerator=t,StationNumerator=i,Denominator=H,
                Station=s,Theta_deg=theta,Phi_deg=phi,AlignedInteraction=F,UnrotatedInteraction=F0)
def limit(fn):
    arr=np.fromfile(fn,dtype='<f8').reshape(-1,25)
    _,ci,mask=fn.stem.split('_');ci,mask=int(ci),int(mask)
    assert len(arr)%14==0 and len(set((int(a),int(b))for a,b in arr[:,:2]))==len(arr)
    grain=3*UNIT
    rough=[]
    for i,x in enumerate(arr):
        f=integer_field(as_field(x))
        lower=first_bound(f)
        if lower<grain:rough.append((heuristic(x),i,f,lower))
    rough.sort()
    high=grain
    checks=0
    event=None
    for est,i,f,lower in rough:
        if lower>=high-1:continue
        pt=test(f,high-1);checks+=1
        if pt is None:continue
        high-=1
        lo=max(0,lower)
        while high-lo>1:
            mid=(high+lo)//2
            got=test(f,mid);checks+=1
            if got is None:lo=mid
            else:high=mid;pt=got
        event=(i,pt,f)
    assert event is not None and high<grain and high>=2
    i,pt,f=event
    assert test(f,high-1) is None and test(f,high) is not None
    unit=high-1>=UNIT
    v=point_values(arr[i],pt,high)
    assert v['AlignedInteraction']>=NUM/DEN-2e-14
    ut=point_values(arr[i],pt,UNIT)
    return dict(CaseIndex=ci,Mask=mask,Fields=len(arr),InitialCandidates=len(rough),BoundsTested=checks,
      Lower=(high-1)/UNIT,Upper=high/UNIT,AtUnit='pass'if unit else 'violation',**v,
      UnitAlignedAtWitness=ut['AlignedInteraction'],UnitOriginalAtWitness=ut['UnrotatedInteraction'])

def run(src,out,workers,study):
    from multiprocessing import Pool
    data=[];files=sorted(src.glob('tower_*.bin'))
    if not out.exists():out.mkdir(parents=True)
    assert files
    model={(int(v['CaseIndex']),int(v['Mask'])):v for v in read(study/'section_combinations.csv')if v['Status']=='pass'}
    with Pool(workers)as pool:
        for row in pool.imap(limit,files):
            c,m=row['CaseIndex'],row['Mask']
            x=model[c,m];row['Mass_kg']=x['Mass_kg'];row['IsA10']=int(not m);row['IsA11']=int(m==(1<<int(x['GroupsChanged']))-1)
            data.append(row)
            if len(data)%10==0 or len(data)==len(files):print(len(data),len(files),flush=True)
    seen={(x['CaseIndex'],x['Mask'])for x in data}
    assert len(seen)==len(data)
    assert seen=={(i,m)for i,m in model if i in {j for j,k in seen}}
    save(out/'directional_radius.csv',data)
    print('Total fields, candidates, polynomial tests',*(sum(x[k]for x in data)for k in ['Fields','InitialCandidates','BoundsTested']))
    print('Unit survival',sum(x['AtUnit']=='pass'for x in data))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Python assertions must be enabled.')
    parser=argparse.ArgumentParser()
    for n in ('input','output','study'):parser.add_argument('--'+n,required=True,type=Path)
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    run(args.input,args.output,args.workers,args.study)
