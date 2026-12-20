from fractions import Fraction as Q
from decimal import Decimal as D,localcontext
import argparse,csv,math,json
from pathlib import Path
from collections import defaultdict
from direct_check import fields

def rows(p):
    with p.open(encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
def direct(z,x,mode):
    make=lambda v:D.from_float(float(v))
    _,g,lam=(x['ID'],int(x['Amplification']),int(x['Amplitude']))
    sig=int(x['Chart' if mode=='aligned'else 'ActionChart'])
    a=D(x['AngularNumerator' if mode=='aligned'else 'ActionNumerator'])/(1<<38)
    s=D(x['StationNumerator'])/(1<<38)
    assert sig in (-1,1) and abs(a)<=1 and 0<=s<=1
    co=sig*(1-a*a)/(1+a*a);si=2*sig*a/(1+a*a)
    def vec(k):return [make(x0)+make(x1)*co+make(x2)*si for x0,x1,x2 in z[k]]
    p0,p1=vec('P');p=max(D(0),p0+s*(p1-p0))
    ar,br,ne=map(make,(z['Ar'],z['Br'],z['NE']))
    ax,ay=[u+s*(v-u) for u,v in zip(vec('M0'),vec('M1'))]
    vx,vy=[4*s*(1-s)*lam*t for t in vec('C')]
    if mode=='aligned':
        b=(ax*ax+ay*ay).sqrt()+(vx*vx+vy*vy).sqrt()
        threshold=D(x['Numerator'])/D(x['Denominator'])
    else:
        u=D(x['Left'])/D(x['Denominator']);v=D(x['Right'])/D(x['Denominator'])
        sig=int(x['Chart']);assert -1<=u<v<=1


        dot=ax*vx+ay*vy;cross=ay*vx-ax*vy
        pred=lambda t:((ax+sig*(vx*(1-t*t)-vy*2*t)/(1+t*t))**2+(ay+sig*(vy*(1-t*t)+vx*2*t)/(1+t*t))**2).sqrt()
        low=[pred(u),pred(v)];mag=(dot**2+cross**2).sqrt()
        if mag>0 and -sig*dot>=0:
            t=-sig*cross/(mag-sig*dot)
            if u<=t<=v:low.append(pred(t))
        b=min(low);threshold=D(x['ThresholdNumerator'])/(1<<34)
    f=p/ar+b/(br*(1-D('0.88')*g*p/ne))
    assert f>threshold,(x,f,threshold)
    return f-threshold
def run(src,out):
    if not __debug__:raise RuntimeError('Enable assertions.')
    lookup=dict(fields(src))
    z=rows(out/'rotation_cover.csv');allr=rows(out/'all_angles.csv')
    e={(x['ID'],x['Amplification'],x['Envelope']):(Q(int(x['LowerNumerator']),1<<34),Q(int(x['UpperNumerator']),1<<34)) for x in rows(out/'envelopes.csv')}
    assert len(e)==len(lookup)*18
    eps=Q(1,10**6);boxes=defaultdict(list);slack=[]
    for rec in z:boxes[rec['ID'],rec['Amplification'],rec['Amplitude']].append(rec)
    assert len(boxes)==len(lookup)*4
    with localcontext() as ctx:
        ctx.prec=72
        for key,block in boxes.items():
            field,g,l=key;what=block[0]['Below']
            assert len(set(rec['Below']for rec in block))==1
            a,b=e[field,g,'R']
            if what.startswith('fixed_'):
                assert e[field,g,'J'+l+'_'+what.split('_')[1]][1]<=a-eps
            elif what=='endpoint_floor':
                assert e[field,g,'Jend'][0]>=b-eps
            elif what=='exists':
                x=block[0];assert len(block)==1 and x['Left']==x['Right'] and int(x['Cells'])>0 and Q(int(x['ThresholdNumerator']),1<<34)<=a-eps
            else:
                assert what=='excluded'
                for sign in ('1','-1'):
                    q=sorted((Q(int(t['Left']),int(t['Denominator'])),Q(int(t['Right']),int(t['Denominator']))) for t in block if t['Chart']==sign)
                    assert q[0][0]==-1 and q[-1][1]==1 and all(y[0]==x[1] for x,y in zip(q,q[1:]))
                for x in block:
                    assert Q(int(x['ThresholdNumerator']),1<<34)>=b-eps
                    slack.append(direct(lookup[field],x,'arc'))
        for x in allr:
            key=x['ID'];g=x['Amplification'];l=x['Amplitude'];a,b=e[key,g,'R'];q=Q(int(x['Numerator']),int(x['Denominator']))
            if x['Test']=='nominal':assert q==Q(100000001,100000000)
            elif x['Result']=='bounded':assert q<=a+eps
            else:assert q>=b+eps
            if x['Result']=='exceeds':slack.append(direct(lookup[key],x,'aligned'))
            else:assert x['Result']=='bounded' and int(x['Cells'])>0
        assert len(allr)==len(lookup)*6
    print('Global rotation tests',len(boxes),'aligned comparisons',len(allr),'independent strict witness checks',len(slack),'minimum slack',float(min(slack)))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.input,a.output)
