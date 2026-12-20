import argparse,math
from collections import Counter
from pathlib import Path
from summarize import read,save
def run(root,out):
    study=root/'results/combinations'
    other=root/'project/results/structure/common9'
    fresh=read(other/'fresh_nine_constraints.csv')
    design=read(study/'section_bounds.csv')
    refinements={int(x['Mask']):x for x in read(out/'strength_refinement.csv')}
    assert set(refinements)=={1,3}
    fix={(int(x['CaseIndex']),int(x['Mask']),x['Constraint']):x for x in design}
    def assess(rows,common):
        ans=[]
        for row in rows:
            val=row['Status'];c=row['Constraint']
            z=row.copy();lo=row['Lower'];hi=row['Upper'];st=val
            if val=='unresolved':
                assert c=='Strength' and row['CaseIndex']=='3'
                if common:
                    assert row['Arm']in ['a01','a11'] and row['PhysicalIndex']=='8'
                    m=3
                    for entry in fresh:
                        if entry['InputRow']!=row['InputRow']:continue
                        u=fix[3,3,entry['Constraint']]
                        assert u['Status']==entry['Status']
                        for prop in ['Lower','Upper']:
                            assert math.isclose(float(u[prop]),float(entry[prop]),abs_tol=1e-10,rel_tol=1e-10)
                else:m=int(row['Mask'])
                a=refinements[m]
                assert a['CaseIndex']=='3' and a['Metric']==c and int(a['Converged'])
                l,h=a['LowerBound'],a['UpperBound']
                assert float(lo)-1.e-10<=float(l)<=float(h)<=min(float(hi)+1.e-10,1.00000001)
                lo,hi,st=l,h,'pass'
            assert st==('pass'if float(hi)<=1.00000001 else 'violation' if float(lo)>1.00000001 else 'unresolved')
            z.update(FinalLower=lo,FinalUpper=hi,FinalStatus=st)
            ans.append(z)
        return ans
    for block,label,expected in [(fresh,'returned',{ 'pass':1936,'violation':224}),(design,'paired',{'pass':2745,'violation':315})]:
        new=assess(block,label=='returned')
        assert Counter(x['FinalStatus']for x in new)==expected
        save(out/(label+'_decisions.csv'),new)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    run(args.root,args.output)

