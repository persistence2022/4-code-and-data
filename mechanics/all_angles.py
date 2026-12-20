import argparse,csv,json,math
from pathlib import Path
import numpy as np
from angular_enclosures import integer_field,transforms,U,H
from direct_check import fields

def signed(f,sig,t,td,i,sd,lam,w,den):
    m,ar,br,ne,num=f
    k=td*td+t*t;ct=sig*(td*td-t*t);st=2*sig*t*td
    def h(x):return x[0]*k+x[1]*ct+x[2]*st
    pi,pj,x0,y0,x1,y1,cx,cy=map(h,m)
    q=k*sd*sd
    p=sd*((sd-i)*pi+i*pj)
    aa=sd**2*(((sd-i)*x0+i*x1)**2+((sd-i)*y0+i*y1)**2)
    vv=(4*lam*i*(sd-i))**2*(cx**2+cy**2)
    g=w*ar*q-den*p
    def test(z):
        r=25*ne
        b=(br*(q*r-num*z)*(w*ar*q-den*z))**2
        d=(den*ar*r*q)**2
        gap=b-d*(aa+vv)
        return gap,gap**2-4*d**2*aa*vv
    return (g,*test(p),*test(0))

def certify(f,lam,w,den,limit=25000):

    assert w>=0
    n,depth=0,0
    for sig in (1,-1):
        a=np.array([[signed(f,sig,t,8,i,8,lam,w,den) for t in range(-8,9)] for i in range(9)],dtype=object)
        if a.min()<0:
            i,j,_=np.argwhere(a<0)[0]
            return 'exceeds',n,depth,(sig,(int(j)-8)*(H//8),int(i)*(H//8))
        b=transforms(8)[0];c=transforms(16)[0].T
        stack=[([b@a[:,:,j]@c for j in range(5)],0,0,0,0)]
        while stack:
            arr,ns,nt,ss,tt=stack.pop();n+=1;depth=max(depth,ns+nt)
            arr=[x for x in arr if x.min()<0]
            if not arr:continue
            for x in arr:
                for i in [0,1]:
                    for j in [0,1]:
                        if x[i*8,j*16]<0:
                            xi=(ss+i)*(H>>ns);xj=2*(tt+j)*(H>>nt)-H
                            assert ns<=38 and nt<=38 and min(signed(f,sig,xj,H,xi,H,lam,w,den))<0
                            return 'exceeds',n,depth,(sig,xj,xi)
            if n>limit or max(ns,nt)>=38:return 'unknown',n,depth,('','','')
            if nt<=ns:
                for j,d in enumerate(transforms(16)[1:]):
                    stack.append(([x@d.T for x in arr],ns,nt+1,ss,2*tt+j))
            else:
                for i,d in enumerate(transforms(8)[1:]):
                    stack.append(([d@x for x in arr],ns+1,nt,ss*2+i,tt))
    return 'bounded',n,depth,('','','')
def run(src,out,limit=None):
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    q=list(fields(src))[:limit]
    with (out/'envelopes.csv').open(encoding='utf8') as fp:
        bounds={(r['ID'],int(r['Amplification']),r['Envelope']):(int(r['LowerNumerator']),int(r['UpperNumerator']))for r in csv.DictReader(fp)}
    with (out/'all_angles.csv').open('w',encoding='utf8',newline='') as fp:
        a=csv.writer(fp)
        a.writerow(['ID','Amplification','Amplitude','Test','Numerator','Denominator','Result','Cells','Depth','Chart','AngularNumerator','StationNumerator','CoordinateDenominator'])
        for idx,(key,z) in enumerate(q,1):
            for g in [1,0]:
                f=integer_field(z,g)
                rlo,rhi=bounds[key,g,'R']
                for lam in [1,2]:
                    above=(max(bounds[key,g,f'J{lam}_{ang}'][0]for ang in ['0','120','m120'])-rhi)*10**6>=U


                    cases=[('R_upper_plus',rhi*10**6+U,U*10**6)]
                    if g==1:cases.append(('nominal',100000001,100000000))
                    for name,w,d in cases:
                        sign,n,dep,point=certify(f,lam,w,d)
                        assert sign!='unknown',(key,name,lam,g,n)
                        if name=='R_upper_plus':
                            if sign=='exceeds':pass
                            else:
                                assert not above


                                name='R_lower_plus';w=rlo*10**6+U
                                sign,n,dep,point=certify(f,lam,w,d)
                                assert sign=='bounded',(key,lam,g)
                        elif above and rhi*100000000>=U*100000001:
                            assert sign=='exceeds'
                        a.writerow([key,g,lam,name,w,d,sign,n,dep,*point,H])
            if idx%32==0 or idx==len(q):fp.flush();print(f'All-angle tests {idx}/{len(q)}',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--limit',type=int)
    a=p.parse_args();run(a.input,a.output,a.limit)
