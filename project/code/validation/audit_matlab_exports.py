from __future__ import annotations
import argparse,json,time,math
from pathlib import Path
from fractions import Fraction as F
from independent_validate import OUT,TOWER,frac,exact_power,bernstein_exact,point,jsonwrite,source_sha,check_interval_exports
def matrix(x):return x if isinstance(x[0],list) else [x]
def contains(lo,hi,x):return frac(lo)<=x<=frac(hi)
def getfieldpoint(z,s,t,sig,kind):
    if kind=='J':
        raw,p,a,v,m=point(z,s,t,sig);mm=sum(x*x for x in m)
    else:
        _,p0,_,_,m0=point(z,F(0),t,sig);_,p1,_,_,m1=point(z,F(1),t,sig)
        p=max(p0,p1);mm=max(sum(x*x for x in m0),sum(x*x for x in m1))
    alpha=frac(z.get('AlphaNumerator',22))/frac(z.get('AlphaDenominator',25))/frac(z['NE'])
    base=p/frac(z['Ar']);den=frac(z['Br'])*(1-alpha*p)
    return base,mm/(den*den)
def fcontains(lo,hi,base,b2):
    dl=frac(lo)-base;dh=frac(hi)-base
    return (dl<=0 or dl*dl<=b2) and dh>=0 and dh*dh>=b2
def audit(path,data):
    records=json.loads(path.read_text(encoding='utf-8-sig'));failures=[];power_checks=0;bern_checks=0;point_checks=0;positive_polys=0;max_relative_width=0.
    for r in records:
        z=data[r['SourceIndex']-1];kind=r['Kind'];sig=r['Sigma'];tau=frac(r['Tau']);exact=exact_power(z,tau,kind,sig)
        assert z['ID']==r['ID']
        for key in ['Raw','Guard','Compression','Tension']:
            for pi,item in enumerate(r['Packet'][key]):
                lo=matrix(item['lo']);hi=matrix(item['hi']);pol=exact[pi][key]
                for i,row in enumerate(lo):
                    for j,l in enumerate(row):
                        x=pol.get((i,j),F(0));power_checks+=1
                        if not contains(l,hi[i][j],x):failures.append({'source':r['ID'],'target':kind,'key':key,'pair':pi,'type':'power','index':[i,j],'exact':str(x),'bounds':[l,hi[i][j]]})
                for cell in r['Boxes']+r.get('SplitPaths',[]):
                    mat=cell[key][pi];bl=matrix(mat['lo']);bh=matrix(mat['hi']);bc=bernstein_exact(pol,cell['Box'],degree=(len(bl)-1,len(bl[0])-1))
                    if min(min(row) for row in bl)>=0:positive_polys+=1
                    for i,row in enumerate(bl):
                        for j,l in enumerate(row):
                            x=bc[i][j];bern_checks+=1
                            if not contains(l,bh[i][j],x):failures.append({'source':r['ID'],'target':kind,'key':key,'pair':pi,'type':'bernstein','index':[i,j],'box':cell['Box'],'exact':str(x),'bounds':[l,bh[i][j]]})
                            if x: max_relative_width=max(max_relative_width,float((frac(bh[i][j])-frac(l))/abs(x)))
        for row in r['Points']:
            base,b2=getfieldpoint(z,frac(row['s']),frac(row['t']),sig,kind);point_checks+=1
            if not fcontains(row['F']['lo'],row['F']['hi'],base,b2):failures.append({'source':r['ID'],'type':'point','s':row['s'],'t':row['t'],'target':kind,'bounds':row['F']})
    return {'source':str(path),'sha256':source_sha(path),'kernel_records':len(records),'source_fields':len(set(r['ID'] for r in records)),'power_coefficient_checks':power_checks,'bernstein_coefficient_checks':bern_checks,'point_interaction_checks':point_checks,'nonnegative_exported_polynomials_checked':positive_polys,'maximum_relative_bernstein_interval_width_nonzero_exact_coefficient':max_relative_width,'failures':failures,'passed':not failures,'qualification':'Exact rational replay on prespecified exported fields/cells; this checks arithmetic and transformations, not exhaustive replay of every production certificate.'}
def main():
    p=argparse.ArgumentParser();p.add_argument('--kernel',type=Path,default=OUT/'matlab_kernel_outputs.json');p.add_argument('--interval',type=Path,default=OUT/'matlab_interval_outputs.json');p.add_argument('--data',type=Path,default=TOWER);args=p.parse_args();t=time.perf_counter()
    data=json.loads(args.data.read_text(encoding='utf-8-sig'));r={'kernel':audit(args.kernel,data),'interval':check_interval_exports(args.interval),'exact_input_model':'Every finite stored binary64 is converted with Fraction.from_float.'};r['passed']=r['kernel']['passed'] and not r['interval']['containment_failures'];r['elapsed_seconds']=time.perf_counter()-t
    jsonwrite(OUT/'matlab_exact_replay_results.json',r);print(json.dumps({'passed':r['passed'],'power':r['kernel']['power_coefficient_checks'],'bernstein':r['kernel']['bernstein_coefficient_checks'],'points':r['kernel']['point_interaction_checks'],'interval':r['interval']['checked'],'failures':len(r['kernel']['failures'])+len(r['interval']['containment_failures']),'seconds':r['elapsed_seconds']}))
if __name__=='__main__':main()
