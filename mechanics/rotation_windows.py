from fractions import Fraction as Q
import argparse,csv,math
from pathlib import Path
from angular_enclosures import U,integer_field
from direct_check import fields
from all_angles import certify
from rotation_cover import classify
from summarize import read
def scale(z,f,x):
    p,q=x.numerator,x.denominator
    a,b,c,d,g=f
    n=[[v*q for v in row]for row in a[:6]]+[[v*p for v in row]for row in a[6:]]
    return dict(z,C=[[v*float(x) for v in row]for row in z['C']]),(n,b*q,c*q,d*q,g)
def bracket(test,tol,initial=Q(1)):
    hits={}
    def side(x):
        if x not in hits:hits[x]=test(x)
        return hits[x][0]

    x=initial
    while not side(x):x=x*Q(9,8)
    if side(x)==1:
        b=x;a=x/2
        while side(a)!=-1:a/=2;assert a>Q(1,2**32)
    else:
        a=x;b=2*x
        while side(b)!=1:b*=2;assert b<2**32
    while (b-a)*tol>a:
        for w in (Q(1,2),Q(7,16),Q(9,16),Q(5,8),Q(3,8)):
            m=a+(b-a)*w;s=side(m)
            if s:break
        else:raise ValueError((a,b))
        if s<0:a=m
        else:b=m
    assert side(a)==-1 and side(b)==1
    return a,b,hits[a][1],hits[b][1]
def solve(key,z,e,g,tol,scaled_margin):
    f=integer_field(z,g);lo,hi=e[key,g,'R']
    assert e[key,g,'J0'][1]<lo and any(any(k!=0 for k in row)for row in f[0][6:])
    a,b=scaled_margin.numerator//scaled_margin.denominator,math.ceil(scaled_margin)
    assert e[key,g,'J0'][1]<lo-b
    def left(x):
        _,v=scale(z,f,x)
        y,n,d,pt=certify(v,1,lo+a,U)
        if y=='bounded':return -1,n
        y,n,d,pt=certify(v,1,hi+b,U)
        if y=='exceeds':return 1,pt
        return 0,None
    def right(x):
        t,v=scale(z,f,x)
        y,w=classify(t,v,1,lo-b,hi-a,margin=False)
        if y=='exists':return -1,w[0][:4]
        if y=='excluded':return 1,len(w)
        return 0,None
    l1,l2,n,pt=bracket(left,tol)
    r1,r2,ang,k=bracket(right,tol,l1)
    assert l1<r2
    return [key,g,float(l1),float(l2),float(r1),float(r2),str(l1),str(l2),str(r1),str(r2),n,*pt,ang[0],ang[1],ang[3],k]
def run(src,out,tol=2048,workers=1,subset=None,margin=False):
    assert __debug__ and tol>=16
    lookup=dict(fields(src))
    e={(r['ID'],int(r['Amplification']),r['Envelope']):(int(r['LowerNumerator']),int(r['UpperNumerator']))for r in read(out/'envelopes.csv')}
    selection=[r['ID'] for r in read(out/'orderings.csv') if r['Amplification']=='1' and r['Affine']=='R']
    if subset is not None:selection=[x for x in selection if x in subset]
    path=out/('robust_windows.csv' if margin else 'amplitude_windows.csv')
    jobs=[(k,lookup[k],{idx:e[idx] for idx in ((k,1,'J0'),(k,1,'R'))},1,tol,Q(U,10**6) if margin else Q(0))for k in selection]
    from multiprocessing import Pool
    with Pool(workers)as pool,path.open('w',encoding='utf8',newline='')as fp:
        writer=csv.writer(fp)
        writer.writerow('ID Amplification MinLower MinUpper MaxLower MaxUpper MinLoFraction MinHiFraction MaxLoFraction MaxHiFraction AlignedCells AboveChart AboveAngular AboveStation BelowChart BelowRotation BelowDenominator ExcludedArcs'.split())
        for i,row in enumerate(pool.imap(worker,jobs),1):
            writer.writerow(row)
            if i%5==0 or i==len(jobs):fp.flush();print(f'Switch intervals: {i}/{len(jobs)}',flush=True)
    if subset is None:
        assert len(selection)==736
        check(out,path)
def worker(job):
    try:return solve(*job)
    except Exception as error:raise RuntimeError(job[0])from error
def check(out,path):
    rows=read(path)
    c={(r['ID'],int(r['Amplitude'])):r for r in read(out/'classification.csv') if r['Amplification']=='1'}
    assert len(rows)==len(set(r['ID']for r in rows))==736
    for row in rows:
        a,b,v,w=[Q(row[x+'Fraction']) for x in ('MinLo','MinHi','MaxLo','MaxHi')]
        assert a<b and v<w and a<w
        for l in (1,2):
            x=c[row['ID'],l]['FullCircle']
            if x in ('J','both'):assert a<l
            if x in ('R','both'):assert w>l
    print('Distinct endpoints:',sum(float(r['MaxLower'])>float(r['MinUpper'])for r in rows))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--workers',type=int,default=1);p.add_argument('--subset',nargs='+')
    p.add_argument('--margin',action='store_true')
    a=p.parse_args();run(a.input,a.output,workers=a.workers,subset=a.subset,margin=a.margin)
