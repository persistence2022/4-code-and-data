from __future__ import annotations
import argparse, csv, hashlib, json, math, random, sys, time
from datetime import datetime, timezone
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve()
OUT=HERE.parents[2]/'validation'
WORKSPACE=HERE.parents[4]
TOWER=HERE.parents[2]/'vendor/computation/data/derived/h1_general/tower_1536.json'
GAIN=HERE.parents[2]/'vendor/interaction/gain_trace/control_fields'
def frac(x):
    return x if isinstance(x,F) else F.from_float(x) if isinstance(x,float) else F(x)
def source_sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def add(a,b):
    c=a.copy()
    for k,v in b.items(): c[k]=c.get(k,F(0))+v
    return {k:v for k,v in c.items() if v}
def neg(a):return {k:-v for k,v in a.items()}
def sub(a,b):return add(a,neg(b))
def scale(a,b):return {k:v*frac(b) for k,v in a.items() if v*frac(b)}
def mul(a,b):
    c={}
    for (i,j),v in a.items():
        for (k,l),w in b.items(): c[i+k,j+l]=c.get((i+k,j+l),F(0))+v*w
    return {k:v for k,v in c.items() if v}
def square(a):return mul(a,a)
def evaluate(a,s,t):return sum(v*s**i*t**j for (i,j),v in a.items())
ONE={(0,0):F(1)};Q={(0,0):F(1),(0,2):F(1)};SS={(1,0):F(1)}
def angular(row,sigma):
    a,b,c=map(frac,row)
    return {(0,0):a+sigma*b,(0,1):2*sigma*c,(0,2):a-sigma*b}
def blend(a,b): return add(mul(sub(ONE,SS),a),mul(SS,b))
def exact_power(z,tau,kind,sigma,lam=F(1)):
    tau=frac(tau);ar=frac(z['Ar']);br=frac(z['Br'])
    alpha=frac(z.get('AlphaNumerator',22))/frac(z.get('AlphaDenominator',25))/frac(z['NE'])
    endpoint_p=[angular(row,sigma) for row in z['P']]
    endpoint_m=[[angular(z[key][d],sigma) for d in range(2)] for key in ['M0','M1']]
    if kind=='J':
        np=blend(*endpoint_p)
        nm=[add(blend(endpoint_m[0][d],endpoint_m[1][d]),scale(mul(mul(SS,sub(ONE,SS)),angular(z['C'][d],sigma)),4*lam)) for d in range(2)]
        pairs=[(np,nm)]
    else:pairs=[(endpoint_p[i],endpoint_m[j]) for i in range(2) for j in range(2)]
    answer=[]
    for np,nm in pairs:
        guard=sub(scale(Q,tau),scale(np,1/ar))
        domain=sub(Q,scale(np,alpha))
        nm2=add(square(nm[0]),square(nm[1]))
        compression=sub(scale(mul(square(domain),square(guard)),br*br),mul(square(Q),nm2))
        tension=mul(square(Q),sub(scale(square(Q),br*br*tau*tau),nm2))
        answer.append(dict(Raw=np,Guard=guard,Domain=domain,Compression=compression,Tension=tension))
    return answer
def point(z,s,t,sigma,lam=F(1)):
    q=1+t*t;co=sigma*(1-t*t)/q;si=2*sigma*t/q
    h=(F(1),co,si)
    dot=lambda row:sum(frac(x)*y for x,y in zip(row,h))
    pe=[dot(row) for row in z['P']]
    p0=(1-s)*pe[0]+s*pe[1];p=max(F(0),p0)
    a=[(1-s)*dot(z['M0'][d])+s*dot(z['M1'][d]) for d in range(2)]
    v=[4*s*(1-s)*dot(z['C'][d]) for d in range(2)]
    m=[x+lam*y for x,y in zip(a,v)]
    return p0,p,a,v,m
def bernstein_exact(poly,box,degree=None):
    a,b,c,d=map(frac,box)
    n=max((i for i,j in poly),default=0);m=max((j for i,j in poly),default=0)
    if degree: n,m=degree
    local={}
    for (i,j),v in poly.items():
        for k in range(i+1):
            for l in range(j+1):
                h=v*math.comb(i,k)*a**(i-k)*(b-a)**k*math.comb(j,l)*c**(j-l)*(d-c)**l
                local[k,l]=local.get((k,l),F(0))+h
    out=[]
    for i in range(n+1):
        row=[]
        for j in range(m+1):
            row.append(sum(v*F(math.comb(i,k),math.comb(n,k))*F(math.comb(j,l),math.comb(m,l)) for (k,l),v in local.items() if k<=i and l<=j))
        out.append(row)
    return out
def D(x):
    if isinstance(x,F):return Decimal(x.numerator)/Decimal(x.denominator)
    return Decimal(str(x))
def local_exit(a,v,w):
    aa=sum(x*x for x in a);vv=sum(x*x for x in v);b=sum(x*y for x,y in zip(a,v));gap=w*w-aa
    if gap<0:raise ValueError('Baseline outside ball')
    if vv==0:return Decimal('Infinity')
    if gap==0:return -2*b/vv if b<0 else Decimal(0)
    root=(b*b+vv*gap).sqrt()
    return gap/(b+root) if b>=0 else (-b+root)/vv
def jsonwrite(path,data):path.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
def csvwrite(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def run_algebra(fields):
    failures=[];checks=0;branch={'compression':0,'tension':0,'zero':0};max_degree=[0,0]
    stations=[F(0),F(1,4),F(1,2),F(3,4),F(1)]
    angles=[F(-1),F(-1,2),F(0),F(1,2),F(1)]
    for index,z in enumerate(fields):
        ar=frac(z['Ar']);br=frac(z['Br']);alpha=frac(z.get('AlphaNumerator',22))/frac(z.get('AlphaDenominator',25))/frac(z['NE'])
        for sigma in (-1,1):
            for s in stations:
                for t in angles:
                    raw,p,a,v,m=point(z,s,t,sigma)
                    branch['compression' if raw>0 else 'tension' if raw<0 else 'zero']+=1
                    tau=[F(19,20),F(1),F(21,20)][(index+int(s*4)+int(t*2))%3]
                    q=1+t*t;np=raw*q;nm=[x*q for x in m]
                    direct=(br*(1-alpha*p)*(tau-p/ar))**2-sum(x*x for x in m)
                    if raw>=0:poly=br**2*(q-alpha*np)**2*(tau*q-np/ar)**2-q*q*sum(x*x for x in nm);expected=q**4*direct
                    else:poly=br**2*tau**2*q*q-sum(x*x for x in nm);expected=q*q*direct
                    checks+=1
                    if poly!=expected:failures.append({'ID':z['ID'],'s':str(s),'t':str(t),'sigma':sigma})
        if index%16==0 or index==len(fields)-1:
            for sigma in (-1,1):
                for kind in ('J','R'):
                    polys=exact_power(z,F(1),kind,sigma)
                    for pkt in polys:
                        for key,poly in pkt.items():
                            if key=='Compression':
                                max_degree[0]=max(max_degree[0],max((i for i,j in poly),default=0));max_degree[1]=max(max_degree[1],max((j for i,j in poly),default=0))
                    if kind=='J':
                        for s,t in [(F(1,4),F(-1,2)),(F(3,4),F(1,2)),(F(1,2),F(0))]:
                            raw,p,a,v,m=point(z,s,t,sigma);q=1+t*t
                            value=evaluate(polys[0]['Compression'],s,t)
                            expected=q**4*((br*(1-alpha*raw)*(1-raw/ar))**2-sum(x*x for x in m))
                            checks+=1
                            if value!=expected:failures.append({'ID':z['ID'],'type':'expanded_power'})
    return dict(checked_fields=len(fields),exact_identities=checks,failures=failures,point_branch_counts=branch,observed_compression_degree=max_degree)
def run_analytic():
    records=[];cases=[];rng=random.Random(20261011)
    with localcontext() as ctx:
        ctx.prec=100
        named=[('zero_curvature',[1,0],[0,0],2,'Infinity'),('positive_parallel',[1,0],[1,0],2,'1'),('negative_parallel',[1,0],[-1,0],2,'3'),('orthogonal',[0,0],[3,4],2,'0.4'),('tangent_inward',[1,0],[-1,0],1,'2'),('tangent_outward',[1,0],[1,0],1,'0'),('tangent_orthogonal',[1,0],[0,1],1,'0')]
        for name,a,v,w,expected in named:
            got=local_exit(list(map(D,a)),list(map(D,v)),D(w));assert got==D(expected)
            cases.append({'name':name,'exit':str(got),'expected':expected,'passed':True})
        max_res=Decimal(0);outside_fail=0;initial_decrease=0
        for k in range(10000):
            a=[D(rng.randint(-1000,1000))/D(64) for _ in range(2)];v=[D(rng.randint(-1000,1000))/D(64) for _ in range(2)]
            aa=sum(x*x for x in a);w=(aa+D(rng.randint(1,1000))/D(32)).sqrt();x=local_exit(a,v,w)
            if not x.is_finite():continue
            res=sum((ai+x*vi)**2 for ai,vi in zip(a,v))-w*w
            max_res=max(max_res,abs(res)/(1+w*w))
            for ratio,side in [(D('0.999'),-1),(D('1.001'),1)]:
                diff=sum((ai+ratio*x*vi)**2 for ai,vi in zip(a,v))-w*w
                if side*diff<=0:outside_fail+=1
            initial_decrease+=sum(ai*vi for ai,vi in zip(a,v))<0
        for angle in range(0,181,2):
            c=D(math.cos(math.radians(angle)));sn=D(math.sin(math.radians(angle)))
            a=[D(1),D(0)];v=[c,sn];x=local_exit(a,v,D(2))
            records.append({'angle_deg':angle,'curvature_norm':float((c*c+sn*sn).sqrt()),'initial_norm_derivative':float(c),'exit_lambda':float(x),'threshold_radius':2})
    csvwrite(OUT/'mechanism_same_norm_direction.csv',records)
    plateau=[{'lambda':k/40,'J_exact':float(max(F(1),abs(1-F(k,40)))),'R_exact':1,'classification':'equal' if k<=80 else 'J_controls'} for k in range(161)]
    csvwrite(OUT/'mechanism_equality_plateau.csv',plateau)
    tau=F(1,2);p=F(4,5);alpha=F(11,25);wrong_squared=(1-alpha*p)**2*(tau-p)**2
    assert wrong_squared>0 and tau-p<0
    return {'analytic_cases':cases,'random_decimal_cases':10000,'precision_decimal_digits':100,'maximum_relative_boundary_residual':str(max_res),'inside_outside_failures':outside_fail,'initially_decreasing_norm_count':initial_decrease,'negative_guard_counterexample':{'tau':str(tau),'P_over_Ar':str(p),'positive_squared_residual':str(wrong_squared),'true_decision':'fail'},'qualification':'Decimal diagnostics verify local algebra and branch implementations; continuous-domain safety is checked separately.'}
def run_invariance(fields):
    checks=0;fail=[]
    for index in range(0,len(fields),16):
        z=fields[index];s=F(3,8);t=F(-3,4);sig=1
        raw,p,a,v,m=point(z,s,t,sig);ar=frac(z['Ar']);br=frac(z['Br']);alpha=F(22,25)/frac(z['NE'])
        fbase=(p/ar,(sum(x*x for x in m)/(br*(1-alpha*p))**2))
        mr=[F(3,5)*m[0]-F(4,5)*m[1],F(4,5)*m[0]+F(3,5)*m[1]]
        checks+=1
        if sum(x*x for x in mr)!=sum(x*x for x in m):fail.append(z['ID'])
        ps=p/1000;ars=ar/1000;nes=frac(z['NE'])/1000;ms=[x/1000000 for x in m];brs=br/1000000
        fs=(ps/ars,sum(x*x for x in ms)/(brs*(1-F(22,25)/nes*ps))**2)
        checks+=1
        if fs!=fbase:fail.append(z['ID'])
    return {'exact_rotation_and_unit_checks':checks,'failures':fail,'unit_map':{'P_Ar_NE':'N to kN','M_C_Br':'N mm to kN m','s_theta_lambda_F':'dimensionless'}}
def interval_fixtures():
    rng=random.Random(20261012);rows=[]
    edge=[0.0,math.ulp(0.0),-math.ulp(0.0),sys.float_info.min,-sys.float_info.min,1.,-1.,1e-200,-1e-200,1e200,-1e200,sys.float_info.max,-sys.float_info.max]
    for op in ('add','sub','mul','div','square','sqrt'):
        for k in range(220):
            if k<len(edge):a=edge[k]
            else:a=math.ldexp(rng.uniform(-1,1),rng.randint(-950,950))
            b=edge[(k*3+1)%len(edge)] if k<len(edge) else math.ldexp(rng.uniform(-1,1),rng.randint(-950,950))
            if op in ('sqrt','square'):b=1.
            if op=='sqrt':a=abs(a)
            if op=='div' and b==0:b=math.ulp(0.)
            rows.append({'id':len(rows)+1,'op':op,'a':[a,a],'b':[b,b]})
        for k in range(80):
            scale_a=math.ldexp(1.,rng.randint(-500,500));scale_b=math.ldexp(1.,rng.randint(-500,500))
            aa=sorted([rng.uniform(-2,2)*scale_a,rng.uniform(-2,2)*scale_a]);bb=sorted([rng.uniform(-2,2)*scale_b,rng.uniform(-2,2)*scale_b])
            if op=='sqrt':aa=sorted(map(abs,aa))
            if op=='div':bb=sorted([max(abs(x),math.ulp(0.)) for x in bb]);bb=[-bb[1],-bb[0]] if k%2 else bb
            rows.append({'id':len(rows)+1,'op':op,'a':aa,'b':bb})
    jsonwrite(OUT/'interval_operation_inputs.json',rows)
    return {'operation_fixtures':len(rows),'seed':20261012,'expected_export':'validation/matlab_interval_outputs.json'}
def check_interval_exports(path):
    data=json.loads(path.read_text(encoding='utf-8-sig'));fails=[];checked=0;skipped=0
    for row in data:
        if row.get('error'):skipped+=1;continue
        a,au=map(frac,row['a']);b,bu=map(frac,row['b']);lo,hi=row['result'];op=row['op']
        lf=-math.inf if lo is None or lo=='-Inf' else frac(lo);hf=math.inf if hi is None or hi=='Inf' else frac(hi)
        if op=='sqrt':ok=(lf<=0 or lf*lf<=a) and (hf==math.inf or hf*hf>=au)
        else:
            if op=='add':vl,vh=a+b,au+bu
            elif op=='sub':vl,vh=a-bu,au-b
            elif op=='mul':v=[x*y for x in (a,au) for y in (b,bu)];vl,vh=min(v),max(v)
            elif op=='div':v=[x/y for x in (a,au) for y in (b,bu)];vl,vh=min(v),max(v)
            else:v=[a*a,au*au];vl=F(0) if a<=0<=au else min(v);vh=max(v)
            ok=lf<=vl<=vh<=hf
        checked+=1
        if not ok:fails.append(row['id'])
    return {'source':str(path),'sha256':source_sha(path),'checked':checked,'rejected_or_undefined':skipped,'containment_failures':fails}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data',type=Path,default=TOWER);ap.add_argument('--export',type=Path);ap.add_argument('--quick',action='store_true');args=ap.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();data=json.loads(args.data.read_text(encoding='utf-8-sig'));fields=data[:16] if args.quick else data
    result={'schema':'independent_algebra','started_utc':datetime.now(timezone.utc).isoformat(),'python':sys.version,'source':str(args.data),'source_sha256':source_sha(args.data),'run_type':'smoke' if args.quick else 'formal_independent_algebra','scope':'mathematical verification of exact binary64 coefficient model'}
    result['algebra']=run_algebra(fields);result['analytic_and_mechanism']=run_analytic();result['invariance']=run_invariance(fields);result['interval_fixtures']=interval_fixtures()
    if args.export:result['matlab_interval_audit']=check_interval_exports(args.export)
    result['elapsed_seconds']=time.perf_counter()-start;result['passed']=not(result['algebra']['failures'] or result['invariance']['failures'] or result['analytic_and_mechanism']['inside_outside_failures'])
    name='independent_smoke.json' if args.quick else 'independent_algebra_results.json';jsonwrite(OUT/name,result)
    print(json.dumps({'output':str(OUT/name),'passed':result['passed'],'identities':result['algebra']['exact_identities'],'seconds':result['elapsed_seconds']},ensure_ascii=False))
if __name__=='__main__':main()
