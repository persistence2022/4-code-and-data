import argparse,sys
from pathlib import Path
from summarize import read,save
import math
def verify(project,output,reference):
    sys.path.insert(0,str(project/'code/continuous'))
    from read_mat5_kernel import load,canonical
    folder=project/'results/continuous/kernel'
    where=folder/'checkpoints'
    routing=[];pairs=0;groups=0
    tab=read(folder/'benchmark_rows.csv')
    columns=[k for k in tab[0] if 'Seconds' not in k]
    key=lambda r:(r['Scenario'],int(r['FieldIndex']),int(r['Repeat']),r['Method'])
    new={key(r):r for r in tab}
    old={key(r):r for r in read(reference/'benchmark_rows.csv')}
    assert len(tab)==len(new)==len(old)==22320 and set(old)==set(new)
    mismatch=[]
    for k,r in new.items():
        for col in columns:
            if r[col]==old[k][col]:continue
            try:
                if math.isclose(float(r[col]),float(old[k][col]),rel_tol=2e-14,abs_tol=1.e-14):continue
            except ValueError:pass
            mismatch.append([*k,col,r[col],old[k][col]])
    if mismatch:print('Differences in non-time columns',len(mismatch),mismatch[:5])
    for p in sorted(where.glob('*/field_*.mat')):
        z=load(p)['data'];sc=z['Scenario'];idx=int(z['FieldIndex'])
        assert z['Results']['cell_shape']==[3,5]
        q=z['Results']['items']
        for t in range(3):
            for a,b in [(0,9),(6,12)]:
                assert canonical(q[a+t])==canonical(q[b+t])
                pairs+=1
            for name,j in [('hybrid',6),('hybrid_fast',12)]:
                r=q[j+t]
                routing.append(dict(Scenario=sc,FieldIndex=idx,Method=name,Repeat=t+1,PrefilterJ=int(r['PrefilterJ']),PrefilterR=int(r['PrefilterR'])))
            groups+=1
    assert pairs==8928 and groups==4464
    save(folder/'hybrid_prefilter_rows.csv',routing)
    print('Decoded result pairs',pairs,'repetition blocks',groups)
    assert not mismatch
    from recompute_timings import analyse
    analyse(project,output)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--reference',type=Path,required=True)
    a=p.parse_args();verify(a.project,a.output,a.reference)
