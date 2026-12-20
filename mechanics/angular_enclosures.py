from fractions import Fraction
from functools import lru_cache
from math import comb,lcm,pi,sqrt
from pathlib import Path
import argparse,csv,json,math
import numpy as np
from collections import Counter
U=1<<34
H=1<<38
@lru_cache(None)
def transforms(n):
    if n==0:return np.ones((1,1),dtype=object),None,None
    a=[[Fraction(comb(n,j)*i**j*(n-i)**(n-j),n**n) for j in range(n+1)]+[Fraction(j==i) for j in range(n+1)] for i in range(n+1)]
    for j in range(n+1):
        d=a[j][j];assert d
        a[j]=[x/d for x in a[j]]
        for i,row in enumerate(a):
            if i!=j:a[i]=[x-row[j]*y for x,y in zip(row,a[j])]
    scale=lcm(*(x.denominator for row in a for x in row[n+1:]))
    b=np.array([[int(scale*x) for x in row[n+1:]] for row in a],dtype=object)
    check=np.array([[comb(n,j)*i**j*(n-i)**(n-j) for j in range(n+1)]for i in range(n+1)],dtype=object)
    assert np.array_equal(check@b,np.eye(n+1,dtype=object)*(n**n*scale))
    left=np.array([[comb(i,j)<<(n-i) for j in range(n+1)] for i in range(n+1)],dtype=object)
    return b,left,left[::-1,::-1]
def sign(a,b):
    if not b:return (a>0)-(a<0)
    if b>0:return 1 if a>=0 or a*a<3*b*b else -1
    return -1 if a<=0 or a*a<3*b*b else 1
def good(a,b):
    if b is None:return a.min()>=0
    return all(sign(x,y)>=0 for x,y in zip(a.flat,b.flat))
def integer_field(z,g=1):
    a=[float(x).as_integer_ratio() for k in ('P','M0','M1','C') for row in z[k] for x in row]
    a.extend(float(z[k]).as_integer_ratio()for k in ('Ar','Br','NE'))
    d=max(y for x,y in a);w=[x*(d//y) for x,y in a];m=[w[i:i+3] for i in range(0,24,3)]
    ar,br,ne=w[-3:]
    assert min(ar,br,ne)>0 and z['AlphaNumerator']==22 and z['AlphaDenominator']==25
    for c,r,t in m[:2]:assert ne>c and (ne-c)**2>r*r+t*t
    return m,ar,br,ne,22*g
def evaluate(f,k,sig,t,td,i,sd,pair=None):
    m,ar,br,ne,_=f
    u=td*td+t*t; xc=sig*(td*td-t*t); xs=sig*2*t*td
    def h(r):return r[0]*u+r[1]*xc+r[2]*xs
    pi,pj,x0,y0,x1,y1,cx,cy=map(h,m)
    if pair is None:
        scale=sd*sd
        p=((sd-i)*pi+i*pj)*sd
        ax=((sd-i)*x0+i*x1)*sd;ay=((sd-i)*y0+i*y1)*sd
        vx=4*i*(sd-i)*k[0]*cx;vy=4*i*(sd-i)*k[0]*cy
        if abs(k[1])==120:
            b0=ax*ax+ay*ay+vx*vx+vy*vy-ax*vx-ay*vy
            b1=(vx*ay-vy*ax)*(k[1]//120)
        elif k[1]==0:
            b0=(ax+vx)**2+(ay+vy)**2;b1=0
        else:raise ValueError(k)
    else:
        scale=1;p=(pi,pj)[pair[0]]
        b0=(x0*x0+y0*y0,x1*x1+y1*y1)[pair[1]];b1=0
    return u*scale,p,b0,b1
def residual(f,v,w):
    q,p,b,b1=v;_,ar,br,ne,num=f
    r=25*ne;g=w*ar*q-U*p
    h=br*(q*r-num*p)*g;d=(U*ar*r*q)**2
    d0=(U*q)**2
    return p,g,h*h-d*b,-d*b1,(br*w*q*q)**2-d0*b,-d0*b1
def exceeds(f,k,w,point,pair):
    sig,t,i=point
    p,g,c,r,a,b=residual(f,evaluate(f,k,sig,t,H,i,H,pair),w)
    if p>=0:return g<0 or sign(c,r)<0
    return sign(a,b)<0
def bernstein(f,k,w,sig,pair):
    n=0 if pair is not None else 4
    v=np.array([[residual(f,evaluate(f,k,sig,t,4,i,4,pair),w) for t in range(-4,5)]for i in range(n+1)],dtype=object)
    b=transforms(n)[0];c=transforms(8)[0].T
    use_sqrt=abs(k[1])==120 and pair is None
    return tuple((b@v[:,:,j])@c if use_sqrt or j not in (3,5) else None for j in range(6))
def verify_upper(f,k,w):
    if k[0]=='R':pairs=((0,0),(1,1),(0,1),(1,0))
    elif k[0]=='E':pairs=((0,0),(1,1))
    else:pairs=(None,)
    visited=deep=0
    for pair in pairs:
        for sig in (1,-1):
            packet=bernstein(f,k,w,sig,pair)
            stack=[(packet,0,0)]
            while stack:
                (p,g,c,r,z,b),ns,nt=stack.pop()
                visited+=1;deep=max(deep,ns+nt)
                if p.max()<=0:accept=good(z,b)
                else:accept=g.min()>=0 and good(c,r) and (p.min()>=0 or good(z,b))
                if accept:continue
                if ns+nt>=96 or visited>40000:return False,visited,deep
                if pair is not None or nt<=ns:
                    for x in transforms(8)[1:]:stack.append((tuple(a@x.T if a is not None else None for a in (p,g,c,r,z,b)),ns,nt+1))
                else:
                    for x in transforms(4)[1:]:stack.append((tuple(x@a if a is not None else None for a in (p,g,c,r,z,b)),ns+1,nt))
    return True,visited,deep
def guesses(z,k,g,refine=False):
    th=np.arange(360)*(pi/180)
    s=np.linspace(0,1,65)[:,None]
    m=np.vstack([np.array(z[q])for q in ('P','M0','M1','C')])
    def response(s,t):
        p0,p1,x0,y0,x1,y1,cx,cy=m@np.array([np.ones_like(t),np.cos(t),np.sin(t)])
        def F(p,x,y):
            p=np.maximum(0,p)
            return p/z['Ar']+np.hypot(x,y)/(z['Br']*(1-(g/25)*p/z['NE']))
        if k[0]=='R':
            p=np.maximum(p0,p1);return np.maximum(F(p,x0,y0),F(p,x1,y1))
        if k[0]=='E':return np.maximum(F(p0,x0,y0),F(p1,x1,y1))
        if k[1]:
            h=sqrt(3)*(k[1]//120)
            cx,cy=(-cx-h*cy)/2,(h*cx-cy)/2
        a=k[0]*4*s*(1-s)
        return F((1-s)*p0+s*p1,(1-s)*x0+s*x1+a*cx,(1-s)*y0+s*y1+a*cy)
    y=response(s,th)
    if y.ndim==1:y=y[None,:]
    mask=(y>=np.roll(y,1,axis=1))&(y>=np.roll(y,-1,axis=1))
    mask[:-1]&=(y[:-1]>=y[1:]);mask[1:]&=(y[1:]>=y[:-1])
    loc=np.nonzero(mask)
    keep=np.argsort(-y[loc])[:18];a=s[loc[0][keep],0];b=th[loc[1][keep]]
    dx=np.repeat(np.arange(-2,3),5);dt=np.tile(np.arange(-2,3),5)
    for j in range(1,22):
        aa=np.clip(a[:,None]+dx/(64*2**j),0,1)
        bb=b[:,None]+dt*(pi/(180*2**j))
        yy=response(aa.ravel(),bb.ravel()).reshape(aa.shape)
        ids=(np.arange(len(a)),np.argmax(yy,axis=1))
        a=aa[ids];b=bb[ids];y=yy[ids]
    if refine:


        for step in (1.e-3,1.e-4,2.e-5,1.e-5,5.e-6):
            d=step
            u=response(a+d,b);v=response(a-d,b)
            w=response(a,b+d);z0=response(a,b-d)
            f=(u-v)*d/2;g=(w-z0)*d/2
            aa=u+v-2*y;bb=w+z0-2*y
            ab=(response(a+d,b+d)-response(a+d,b-d)-response(a-d,b+d)+response(a-d,b-d))/4
            det=aa*bb-ab*ab
            ok=(aa<0)&(det>0)&(a>d)&(a<1-d)
            den=np.where(ok,det,1.)
            da=np.where(ok,(ab*g-bb*f)/den,0.)
            db=np.where(ok,(ab*f-aa*g)/den,0.)
            for scale in (1.,.5,.25):
                ca=np.clip(a+scale*da,0.,1.);cb=b+scale*db
                cy=response(ca,cb);use=cy>y
                a=np.where(use,ca,a);b=np.where(use,cb,b);y=np.maximum(y,cy)
    l=np.argmax(y);s=float(a[l]);t=float(b[l]);sig=1 if math.cos(t)>=0 else -1
    t=round(sig*math.sin(t)/(1+sig*math.cos(t))*H)
    return float(y[l]),(sig,min(H,max(-H,t)),round(s*H))
def certify(z,f,k,refine=False):
    approx,wit=guesses(z,k,f[-1],refine)
    low=round(approx*U)-1
    pairs=((0,0),(1,1),(0,1),(1,0)) if k[0]=='R' else ((0,0),(1,1)) if k[0]=='E' else (None,)
    pair=next((p for p in pairs if exceeds(f,k,low,wit,p)),False)
    assert pair is not False,(z['ID'],k,low,wit)
    for eps in [2]:
        high=low+eps
        ok,vis,dep=verify_upper(f,k,high)
        if ok:
            return low,high,vis,dep,wit,pair
    if not refine:return certify(z,f,k,True)
    raise ValueError((z['ID'],k,low,wit,vis,dep))
targets={'Jend':('E',0),'R':('R',0),'J1_0':(1,0),'J1_120':(1,120),'J2_0':(2,0),'J2_120':(2,120),'J1_m120':(1,-120),'J2_m120':(2,-120),'J0':(0,0)}
def classify(j,r,scale):
    if (j[0]-r[1])*scale>=U:return 'J'
    if (r[0]-j[1])*scale>=U:return 'R'
    if max(j[1]-r[0],r[1]-j[0])*scale<=U:return 'band'
    return 'undecided'
def run(src,out,limit=None):
    if not __debug__:raise RuntimeError('Enable Python assertions for the enclosure checks.')
    data=json.loads(src.read_text(encoding='utf-8-sig'))
    for path in sorted((src.parent/'gain_control_fields').glob('c*_a*_e*_l*.json')):
        r=json.loads(path.read_text(encoding='utf-8-sig'));z=r['CanonicalField']
        z.update(ID=f"case{r['CaseIndex']}_{r['Arm']}_E{r['ElementID']}_L{r['LoadCase']}",
                 CaseName=f"case{r['CaseIndex']}_{r['Arm']}",MemberClass='',ElementIndex=r['ElementID'],LoadCaseIndex=r['LoadCase'])
        data.append(z)
    assert len(data)==1373 and len({z['ID'] for z in data})==1373
    data=data[:limit]
    out.mkdir(parents=True,exist_ok=True)
    with (out/'envelopes.csv').open('w',newline='',encoding='utf8')as fp, (out/'orderings.csv').open('w',newline='',encoding='utf8')as gp:
        a=csv.writer(fp);b=csv.writer(gp)
        a.writerow(['ID','Amplification','Envelope','LowerNumerator','UpperNumerator','Denominator','Cells','Depth','Chart','AngularNumerator','StationNumerator','CoordinateDenominator','AxialEnd','MomentEnd'])
        b.writerow(['ID','CaseName','MemberClass','ElementIndex','LoadCaseIndex','Amplification',*targets,'AtUnit0','AtUnit120','AtDouble0','AtDouble120','AtUnitMinus120','AtDoubleMinus120','Affine','BaselineBand1em9','SpatialExcess1em9','MixingExcess1em9'])
        for i,z in enumerate(data,1):
          for g in (1,0):
            f=integer_field(z,g)
            results={}
            for name,k in targets.items():
                lo,hi,n,d,w,p=certify(z,f,k)
                results[name]=(lo,hi)
                a.writerow([z['ID'],g,name,lo,hi,U,n,d,*w,H,*(p if p is not None else ('',''))])
            baseline=results['J1_0'];r=results['R'];e=results['Jend']
            def excess(a):
                return {'J':'positive','band':'within_band','undecided':'undecided'}[classify(a,e,10**9)]
            b.writerow([z['ID'],z['CaseName'],z['MemberClass'],z['ElementIndex'],z['LoadCaseIndex'],g,*((l+h)/(2*U)for l,h in results.values()),*(classify(results[key],r,10**6) for key in list(targets)[2:]),classify(baseline,r,10**9),excess(baseline),excess(r)])
          if i%32==0 or i==len(data):fp.flush();gp.flush();print(f'Certified {i}/{len(data)} fields',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--limit',type=int,default=None)
    args=p.parse_args();run(args.input,args.output,args.limit)
