from pathlib import Path
from csv import DictReader, DictWriter
import sys

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(DictReader(f))

def summarize(root, folder):
    def key(r):
        return int(r['CaseIndex']),int(r['Mask'])
    designs={key(r):r for r in read(root/'results/combinations/section_combinations.csv') if r['Status']=='pass'}
    radius={key(r):r for r in read(root/'results/towers/directional_radius.csv')}
    assert designs.keys()==radius.keys() and len(designs)==152
    phase=read(folder/'phase_designs.csv')
    assert len(phase)==760
    by_angle={a:set() for a in (60,75,90,105,120)}
    seen=set()
    for r in phase:
        k=int(r['Case']),int(r['Mask'])
        a=int(r['IncludedAngle_deg'])
        assert (k,a) not in seen and k in designs
        seen.add((k,a))
        assert abs(float(r['Mass_kg'])-float(designs[k]['Mass_kg']))<1e-6
        lo,hi=[max(float(r['J_'+s]),float(r['R_'+s])) for s in ('lower','upper')]
        assert lo<=hi and (lo>1.00000001 or hi<=1.00000001)
        assert (r['JointStatus']=='pass')==(hi<=1.00000001)
        if hi<=1.00000001:
            by_angle[a].add(k)
    base=set(designs)
    assert base==by_angle[90]
    rot={k for k,r in radius.items() if r['AtUnit']=='pass'}
    assert rot=={k for k,r in radius.items() if float(r['Lower'])>=1}
    five=set.intersection(*by_angle.values())
    three=by_angle[75]&by_angle[90]&by_angle[105]
    groups={'nominal':base,**{str(a):z for a,z in by_angle.items()},'central_three':three,
            'five_phases':five,'all_rotations':rot,'both_tests':rot&five,
            'rotations_only':rot-five,'phases_only':five-rot,'neither':base-rot-five}
    def best(keys):
        return min(keys,key=lambda k:float(designs[k]['Mass_kg']))
    def mass(k):
        return float(designs[k]['Mass_kg'])
    selected=[]
    counts=[]
    for label,z in groups.items():
        cases=sorted({k[0] for k in z})
        changes=0
        for c in cases:
            light=best(k for k in base if k[0]==c)
            win=best(k for k in z if k[0]==c)
            changes+=win!=light
            selected.append(dict(Screen=label,Case=c,Mask=win[1],Mass_kg=designs[win]['Mass_kg'],
                                 NominalMask=light[1],Added_kg=round(mass(win)-mass(light),6)))
        counts.append(dict(Screen=label,Assignments=len(z),Geometries=len(cases),ChangedMinima=changes))
    for name,rows in [('phase_selection',selected),('phase_totals',counts)]:
        with (folder/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
            out=DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
            out.writeheader()
            out.writerows(rows)

if __name__=='__main__':
    summarize(Path(sys.argv[1]), Path(sys.argv[2]))
