from pathlib import Path
import argparse,csv,math
from angular_enclosures import U,H,guesses,verify_upper,integer_field
from direct_check import fields

def rotate(f,sig,j,d):
    m,ar,br,ne,g=f
    q=d*d+j*j;c=sig*(d*d-j*j);s=2*sig*j*d
    z=[[x*q for x in a] for a in m[:6]]
    z+=[[c*x-s*y for x,y in zip(m[6],m[7])],[s*x+c*y for x,y in zip(m[6],m[7])]]
    return z,ar*q,br*q,ne*q,g

def positive(x,y,z,l,r,d):

    if min(x*l*l+y*l*d+z*d*d,x*r*r+y*r*d+z*d*d)<=0:return False
    if x>0 and 2*x*l< -y*d <2*x*r:return 4*x*z>y*y
    return True

def arc_witness(f,point,sig,l,r,d,lam,w):
    m,ar,br,ne,g=f;eps,t,i=point
    u=H*H+t*t;cos=eps*(H*H-t*t);sin=eps*2*t*H
    pi,pj,a,b,c,e,v,h=[x*u+y*cos+z*sin for x,y,z in m]
    q=u*H*H;p=max(0,H*((H-i)*pi+i*pj))
    ax,ay=H*((H-i)*a+i*c),H*((H-i)*b+i*e)
    vx,vy=4*lam*i*(H-i)*v,4*lam*i*(H-i)*h

    gu=w*ar*q-U*p
    if gu<0:return True
    nr=25*ne;mult=(U*ar*nr*q)**2
    base=(ax*ax+ay*ay+vx*vx+vy*vy)*mult-(br*(nr*q-g*p)*gu)**2
    dot=2*sig*(ax*vx+ay*vy)*mult;cross=4*sig*(ay*vx-ax*vy)*mult
    return positive(base-dot,cross,base+dot,l,r,d)

def classify(z,f,lam,lo,hi,margin=True):


    below=lo-((U+999999)//1000000 if margin else 0)
    above=hi-(U//1000000 if margin else 0)
    assert below>=0
    arcs=[];stack=[(sig,-1,1,1) for sig in [-1,1]]
    while stack:
        sig,l,r,d=stack.pop()
        if d>=1<<26 and not margin:return 'undecided',[]
        assert d<1<<32,(sig,l,r,d)
        j=l+r;den=2*d;cos=sig*(den*den-j*j)/(den*den+j*j);sin=sig*2*den*j/(den*den+j*j)
        cx,cy=z['C']
        case=dict(z,C=[[cos*x-sin*y for x,y in zip(cx,cy)],[sin*x+cos*y for x,y in zip(cx,cy)]])
        val,pt=guesses(case,(lam,0),f[-1])
        if val<below/U:
            ok,cells,depth=verify_upper(rotate(f,sig,j,den),(lam,0),below)
            if ok:return 'exists', [(sig,j,j,den,below,'','','',cells,depth)]
        if arc_witness(f,pt,sig,l,r,d,lam,above):
            arcs.append((sig,l,r,d,above,*pt,0,0));continue
        if not arc_witness(f,pt,sig,j,j,den,lam,above):
            val,pt=guesses(case,(lam,0),f[-1],True)
            if arc_witness(f,pt,sig,l,r,d,lam,above):
                arcs.append((sig,l,r,d,above,*pt,0,0));continue
        stack.extend([(sig,2*l,j,den),(sig,j,2*r,den)])
    return 'excluded',arcs

def run(src,out,limit=None):
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    data=list(fields(src))[:limit]
    with (out/'envelopes.csv').open(encoding='utf8') as fp:
        bounds={(r['ID'],int(r['Amplification']),r['Envelope']):(int(r['LowerNumerator']),int(r['UpperNumerator']))for r in csv.DictReader(fp)}
    with (out/'rotation_cover.csv').open('w',encoding='utf8',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['ID','Amplification','Amplitude','Below','Chart','Left','Right','Denominator','ThresholdNumerator','ActionChart','ActionNumerator','StationNumerator','Cells','Depth'])
        for idx,(key,z) in enumerate(data,1):
            for g in (1,0):
                f=integer_field(z,g)
                lo,hi=bounds[key,g,'R'];jl,ju=bounds[key,g,'Jend']
                for lam in (1,2):
                    sel=next((j for j in ['0','120','m120'] if (lo-bounds[key,g,f'J{lam}_{j}'][1])*10**6>=U),None)
                    if sel is not None:
                        writer.writerow([key,g,lam,'fixed_'+sel]+['']*10);continue
                    if (hi-jl)*10**6<=U:
                        writer.writerow([key,g,lam,'endpoint_floor']+['']*10);continue
                    status,arcs=classify(z,f,lam,lo,hi)
                    for a in arcs:writer.writerow([key,g,lam,status,*a])
            if idx%64==0 or idx==len(data):fp.flush();print(f'Angular cover {idx}/{len(data)}',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--limit',type=int)
    a=p.parse_args();run(a.input,a.output,a.limit)
