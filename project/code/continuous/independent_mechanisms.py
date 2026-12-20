from pathlib import Path
import csv, json, math, hashlib, struct, collections, random, argparse, sys
from decimal import Decimal, localcontext
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'validation/continuous/mechanisms'
OUT.mkdir(parents=True,exist_ok=True)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,data):p.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def numeric_key(f):
    a=[]
    for name in ['P','M0','M1','C']:
        a.extend(x for row in f[name] for x in row)
    a.extend(f[x] for x in ['Ar','Br','NE','AlphaNumerator','AlphaDenominator'])
    return b''.join(struct.pack('<d',float(v)) for v in a)
def eval_point(f,s,theta,force=1.,moment=1.):
    h=np.array([1.,math.cos(theta),math.sin(theta)])
    pe=np.array(f['P'])*force@h
    p=max(0.,(1-s)*pe[0]+s*pe[1])
    a=((1-s)*np.array(f['M0'])+s*np.array(f['M1']))*moment@h
    v=4*s*(1-s)*np.array(f['C'])*moment@h
    return p/(f['Ar']*force)+math.hypot(*(a+v))/(f['Br']*moment*(1-(f['AlphaNumerator']/f['AlphaDenominator'])*p/(f['NE']*force)))
def fixtures():
    rng=random.Random(20261012);cases=[]
    basics=[([3.,0.],[-1.,0.],3.,'opposed_boundary'),([3.,0.],[1.,0.],3.,'outward_boundary'),([3.,0.],[0.,1.],3.,'tangent_boundary'),([0.,0.],[2.,0.],3.,'zero_affine'),([3.,0.],[0.,0.],3.,'zero_ray'),([0.,0.],[0.,0.],0.,'all_zero')]
    for a,v,w,label in basics:
        for exponent in [-180,-120,-80,-40,0,40,80,120,180]:
            sc=10.**exponent
            cases.append(dict(a=[x*sc for x in a],v=[x*sc for x in v],w=w*sc,Label=label,Exponent=exponent))
    for _ in range(500):
        a=[rng.uniform(-10,10),rng.uniform(-10,10)];v=[rng.uniform(-10,10),rng.uniform(-10,10)]
        w=math.hypot(*a)+10**rng.uniform(-8,2)
        sc=10.**rng.choice([-180,-120,-80,-40,0,40,80,120,180])
        cases.append(dict(a=[x*sc for x in a],v=[x*sc for x in v],w=w*sc,Label='random_inside',Exponent=round(math.log10(sc))))
    for a,v,w in [([0.,0.],[1e250,0.],1.),([1.,0.],[1e-250,0.],2.),([1e-250,0.],[1.,0.],2e-250),([1e250,0.],[1.,0.],2e250)]:
        cases.append(dict(a=a,v=v,w=w,Label='extreme_relative_ray',Exponent=0))
    with localcontext() as ctx:
        ctx.prec=220
        for c in cases:
            a=list(map(Decimal.from_float,c['a']));v=list(map(Decimal.from_float,c['v']));w=Decimal.from_float(c['w'])
            V=sum(x*x for x in v);b=sum(x*y for x,y in zip(a,v));cc=w*w-sum(x*x for x in a)
            assert cc>=0
            if V==0:c['ExpectedClass']='infinite';c['Expected']=0.
            else:
                d=(b*b+V*cc).sqrt()
                ray=cc/(d+b) if b>=0 and cc>0 else Decimal(0) if b>=0 else (d-b)/V
                c['ExpectedClass']='finite';c['Expected']=float(ray)
    write(OUT/'ray_decimal_fixtures.json',cases)
    write(OUT/'ray_fixture_metadata.json',dict(Cases=len(cases),DecimalPrecision=220,Seed=20261012,InputSemantics='Exact Decimal.from_float input coefficients; expected values are independently rounded from 220-digit roots.',SHA256=sha(OUT/'ray_decimal_fixtures.json')))
def audit():
    raw=json.loads((ROOT/'input/fields_all1536.json').read_text(encoding='utf-8'))
    unique=json.loads((ROOT/'input/fields_unique.json').read_text(encoding='utf-8'))
    rawkeys=[numeric_key(f) for f in raw];ukeys=[numeric_key(f) for f in unique]
    assert len(set(rawkeys))==len(unique)==len(set(ukeys)) and set(rawkeys)==set(ukeys)
    cases=collections.Counter(f['CaseName'] for f in unique)
    unitdiff=[]; clip=0
    for f in unique:
        p=np.array(f['P']);lo=min(p[:,0]-np.hypot(p[:,1],p[:,2]));hi=max(p[:,0]+np.hypot(p[:,1],p[:,2]));clip+=lo<0<hi
        for s,th in [(0.,0.),(.125,.7),(.5,2.1),(.875,4.3),(1.,5.9)]:
            unitdiff.append(abs(eval_point(f,s,th)-eval_point(f,s,th,1e-3,1e-6)))
    B=read(ROOT/'results/mechanisms/gain_base_grid_metrics.csv')
    states={(x['CaseIndex'],x['Arm']) for x in B};designs={x['CaseIndex'] for x in B}
    hierarchy=dict(RawFields=len(raw),UniqueCoefficientFields=len(unique),DuplicatesRemoved=len(raw)-len(unique),GeometryCount=len(cases),FieldsPerGeometry=sorted(set(cases.values())),ClippingCrossingFields=int(clip),SelectedControlFields=len(B),SelectedDesignStates=len(states),SelectedCaseIndices=len(designs),UnitChecks=len(unitdiff),MaxNmmToKNmAbsDifference=max(unitdiff),IndependentSampleInterpretation='Fields are nested observations within 48 geometries and eight templates; mechanism control fields are paired interventions within selected states, not independent sample replications.')
    assert len(cases)==48 and max(unitdiff)<1e-12
    write(OUT/'field_hierarchy_unit_audit.json',hierarchy)
    F=read(ROOT/'results/continuous/mechanisms/factorial_interventions.csv');groups=collections.defaultdict(list)
    for r in F:groups[(r['ID'],r['Rotation_deg'],r['Amplification'],r['CrossTerm'])].append(r)
    convex=[];minstep=math.inf
    for key,rows in groups.items():
        rows.sort(key=lambda r:float(r['Amplitude']))
        x=np.array([float(r['Amplitude']) for r in rows]);y=np.array([float(r['JGrid']) for r in rows]);sl=np.diff(y)/np.diff(x);ds=np.diff(sl)
        step=float(ds.min());minstep=min(minstep,step)
        convex.append(dict(ID=key[0],Rotation_deg=key[1],Amplification=key[2],CrossTerm=key[3],MinimumSecantSlopeIncrement=step,Violation=step < -1e-11))
    with (OUT/'convexity_curves.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(convex[0]));w.writeheader();w.writerows(convex)
    assert not any(r['Violation'] for r in convex)
    th=np.linspace(0,2*math.pi,181);s=np.linspace(0,1,65)[:,None];h=np.stack([np.ones_like(th),np.cos(th),np.sin(th)])
    maxjd=maxrd=0.;count=0
    for b in B:
        f=json.loads((ROOT/'input/gain_control_fields'/b['SourceFile']).read_text(encoding='utf-8'))['CanonicalField']
        pe=np.asarray(f['P'])@h;p=np.maximum((1-s)*pe[0]+s*pe[1],0);a0=np.asarray(f['M0'])@h;a1=np.asarray(f['M1'])@h;c=np.asarray(f['C'])@h
        ax=(1-s)*a0[0]+s*a1[0];ay=(1-s)*a0[1]+s*a1[1];vx=4*s*(1-s)*c[0];vy=4*s*(1-s)*c[1]
        pp=np.maximum(pe.max(axis=0),0);bb=np.maximum(np.hypot(a0[0],a0[1]),np.hypot(a1[0],a1[1]))
        for row in (r for r in F if r['ID']==b['ID']):
            angle=math.radians(float(row['Rotation_deg']));lam=float(row['Amplitude']);amp=float(row['Amplification']);cross=int(row['CrossTerm'])
            x=lam*(math.cos(angle)*vx-math.sin(angle)*vy);y=lam*(math.sin(angle)*vx+math.cos(angle)*vy)
            mag=np.hypot(ax+x,ay+y) if cross else np.sqrt(ax*ax+ay*ay+x*x+y*y)
            J=float(np.max(p/f['Ar']+mag/(f['Br']*(1-amp*.88*p/f['NE']))));R=float(np.max(pp/f['Ar']+bb/(f['Br']*(1-amp*.88*pp/f['NE']))))
            maxjd=max(maxjd,abs(J-float(row['JGrid'])));maxrd=max(maxrd,abs(R-float(row['RGrid'])));count+=1
    assert count==13572 and maxjd<1e-12 and maxrd<1e-12
    result=dict(IndependentFactorialRows=count,MaxJAbsDifference=maxjd,MaxRAbsDifference=maxrd,ConvexityCurves=len(convex),ConvexitySlopeComparisons=len(convex)*7,MinimumSlopeIncrement=minstep,ConvexityFailures=0,CodeSHA256=sha(Path(__file__)),SourceSHA256=sha(ROOT/'results/continuous/mechanisms/factorial_interventions.csv'),NumpyVersion=np.__version__,PythonVersion=sys.version,Interpretation='Repeated deterministic states are not counted as independent samples; convexity checks verify the registered implementation on the finite grid. The mathematical convexity argument applies continuously.')
    write(OUT/'independent_audit.json',result)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    fixtures()
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--fixtures-only',action='store_true');args=parser.parse_args()
    fixtures() if args.fixtures_only else audit()
