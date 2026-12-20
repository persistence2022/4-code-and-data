from decimal import Decimal as D, localcontext
from pathlib import Path
import csv, json, argparse
def fields(src):
    for f in json.loads(src.read_text(encoding='utf-8-sig')):
        yield f['ID'],f
    for path in sorted((src.parent/'gain_control_fields').glob('c*_a*_e*_l*.json')):
        f=json.loads(path.read_text(encoding='utf-8-sig'))
        yield f"case{f['CaseIndex']}_{f['Arm']}_E{f['ElementID']}_L{f['LoadCase']}",f['CanonicalField']
def value(z,entry):
    h=D(entry['CoordinateDenominator'])
    t=D(entry['AngularNumerator'])/h
    ss=D(entry['StationNumerator'])/h
    sign=D(entry['Chart']);assert abs(t)<=1 and 0<=ss<=1 and abs(sign)==1
    ct=sign*(1-t*t)/(1+t*t);st=sign*2*t/(1+t*t)
    assert abs(ct*ct+st*st-1)<D('1e-70')
    def dot(row):
        a,b,c=map(D.from_float,map(float,row))
        return a+b*ct+c*st
    pp,m0,m1,C=[[dot(r) for r in z[name]]for name in ('P','M0','M1','C')]
    ar,br,ne=[D.from_float(float(z[name]))for name in ('Ar','Br','NE')]
    name=entry['Envelope']
    if name in ('R','Jend'):
        a,b=int(entry['AxialEnd']), int(entry['MomentEnd'])
        assert name=='R' or a==b
        p=pp[a];x,y=(m0,m1)[b]
    else:
        p=pp[0]*(1-ss)+pp[1]*ss
        vx,vy=C
        if name.endswith('120'):

            c=-D(1)/2;s=D(3).sqrt()/2
            if 'm120' in name:s=-s
            vx,vy=vx*c-vy*s,vx*s+vy*c
            assert abs(vx*vx+vy*vy-C[0]**2-C[1]**2)<=max(1,C[0]**2+C[1]**2)*D('1e-70')
        v=4*ss*(1-ss)*int(name[1])
        x,y=[a+(b-a)*ss+w*v for a,b,w in zip(m0,m1,(vx,vy))]
    p=max(D(0),p);assert p<ne
    return p/ar+(x*x+y*y).sqrt()/(br*(1-D(entry['Amplification'])*p*D('0.88')/ne))
def run(src,folder):
    if not __debug__:raise RuntimeError('Enable Python assertions for these checks.')
    lookup=dict(fields(src));count=0;maxgap=D(0);seen=set();intervals={}
    with localcontext() as ctx:
        ctx.prec=75
        with (folder/'envelopes.csv').open(encoding='utf-8-sig') as fp:
            for row in csv.DictReader(fp):
                key=row['ID'],int(row['Amplification']),row['Envelope']
                assert key not in seen
                seen.add(key)
                z=lookup[key[0]];lo=D(row['LowerNumerator'])/D(row['Denominator']);hi=D(row['UpperNumerator'])/D(row['Denominator'])
                v=value(z,row)
                assert lo<v<=hi and hi-lo==D(2)**-33,(key,lo,v,hi)
                intervals[key]=lo,hi
                count+=1;maxgap=max(maxgap,hi-v)
        assert count==len(lookup)*18
        for key in lookup:
            for a in [0,1]:
                L=lambda x:intervals[(key,a,x)][0]
                U=lambda x:intervals[(key,a,x)][1]
                assert L('J0')<=U('R') and L('Jend')<=U('J0')
                for v in ('0','120','m120'):
                    assert L('Jend')<=U('J1_'+v)
                    assert 2*L('J1_'+v)<=U('J0')+U('J2_'+v)
        historical=src.parent/'historical_field_bounds.csv'
        with historical.open(encoding='utf-8-sig') as fp:
            checked=0
            for row in csv.DictReader(fp):
                if row['ID'] not in lookup:continue
                for name,target in [('J','J1_0'),('R','R')]:
                    lo,hi=intervals[row['ID'],1,target]
                    for prefix in ('','Reference'):
                        a=D(row[prefix+name+'Lower']);b=D(row[prefix+name+'Upper'])
                        if prefix and row['ReferenceLabel']=='not_computed':
                            assert a.is_nan() and b.is_nan()
                            continue
                        assert a<=hi and b>=lo,(row['ID'],target,a,lo,hi,b)
                        checked+=1
            assert checked==2*(1344+96),checked
    affine_contacts(src,folder)
    print(f'Enclosed direct witnesses {count}, reference intervals {checked}, largest upper slack {maxgap:.4E}')

def affine_contacts(src,folder):
    import math
    with (folder/'envelopes.csv').open(encoding='utf8') as fp:
        env={(r['ID'],r['Amplification'],r['Envelope']):r for r in csv.DictReader(fp)}
    rows=[]
    with localcontext() as ctx:
        ctx.prec=82
        for z in json.loads(src.read_text(encoding='utf-8-sig')):
            name=z['ID']
            for g in ('0','1'):
                zero=env[name,g,'J0']
                end=env[name,g,'Jend']
                def lim(r,k):return D(r[k+'Numerator'])/D(r['Denominator'])
                lo=lim(zero,'Lower')-lim(end,'Upper')
                hi=lim(zero,'Upper')-lim(end,'Lower')
                assert D(0)<=hi and (lo>D('1e-9') or hi<=D('1e-9'))
                if hi<=D('1e-9'):continue
                t=D(zero['AngularNumerator'])/D(zero['CoordinateDenominator'])
                chart=D(zero['Chart']);ct=chart*(1-t*t)/(1+t*t);st=chart*2*t/(1+t*t)
                def val(x):return D(x[0])+D(x[1])*ct+D(x[2])*st
                p0,p1=[val(y)for y in z['P']]
                (m0x,m0y),(m1x,m1y)=([val(y)for y in z[k]]for k in ('M0','M1'))
                assert m0x==m1x==0 and m0y*m1y>0 and p0>p1>0
                b0,b1=abs(m0y),abs(m1y)
                ne,ar,br=[D(z[k])for k in ('NE','Ar','Br')]
                alpha=D('0.88')*D(g)/ne
                d=p1-p0;k=(b1-b0)*(1-alpha*p0)+alpha*d*b0
                def potential(s):
                    p=p0+d*s;u=b0+(b1-b0)*s
                    return p/ar+u/(br*(1-alpha*p))
                def slope(s):return d/ar+k/(br*(1-alpha*(p0+d*s))**2)
                assert k>0 and slope(0)>0 and slope(1)<0
                root=(1-alpha*p0-(-k*ar/(d*br)).sqrt())/(alpha*d)
                assert 0<root<1 and abs(slope(root))<D('1e-75')
                v=potential(root)
                assert lim(zero,'Lower')<v<=lim(zero,'Upper') and lim(end,'Upper')<v<lim(env[name,g,'R'],'Lower')
                s=D(0);other=D(1)
                for it in range(220):
                    mid=(s+other)/2
                    if slope(mid)<0:other=mid
                    else:s=mid
                assert abs(s-root)<D('1e-63')
                for point in [D(0),root,D(1)]:
                    h=D('1e-20')
                    assert abs((potential(point+h)-potential(point-h))/(2*h)-slope(point))<D('1e-40')
                rows.append(dict(ID=name,Amplification=g,Chart=zero['Chart'],AngularNumerator=zero['AngularNumerator'],
                    CoordinateDenominator=zero['CoordinateDenominator'],Theta_deg=math.degrees(math.atan2(float(st),float(ct)))%360,
                    P_I_N=p0,P_J_N=p1,B0_Nmm=b0,B1_Nmm=b1,K_B_Nmm=k,SlopeI=slope(0),SlopeJ=slope(1),
                    Station=root,Interaction=v,ExcessLower=lo,ExcessUpper=hi))
    assert len(rows)==1
    with (folder/'affine_contact.csv').open('w',newline='',encoding='utf8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.input,a.output)
