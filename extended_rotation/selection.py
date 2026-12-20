from pathlib import Path
import argparse
import csv
from collections import defaultdict

root = Path(__file__).resolve().parents[1]
def read(key):
    with (root/key).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def load(new):
    rotations = read('extended_rotation/limits.csv' if new else 'results/towers/directional_radius.csv')
    phase = read('phase_diagnostics/extension/phase_designs.csv' if new else 'phase_validation/phase_designs.csv')
    phases = defaultdict(dict)
    mass = {}
    for q in phase:
        k = int(q['Case']), int(q['Mask'])
        g = int(q['IncludedAngle_deg'])
        assert g not in phases[k] and q['JointStatus'] in ('pass','exceeds')
        phases[k][g] = q['JointStatus']=='pass'
        assert abs(mass.setdefault(k,float(q['Mass_kg'])) - float(q['Mass_kg'])) < 1e-5
    assert len(rotations)==len(phases)==(11 if new else 152)
    out = []
    for q in rotations:
        k = int(q['CaseIndex']), int(q['Choice' if new else 'Mask'])
        tested = phases.pop(k)
        assert sorted(tested)==[60,75,90,105,120] and tested[90]
        assert abs(float(q['Mass_kg'])-mass[k]) < 1e-5
        assert float(q['Upper'])-float(q['Lower']) == 2**-30
        r = q['AtUnit']=='pass'
        assert (float(q['Lower'])>=1 if r else float(q['Upper'])<=1)
        z = all(tested.values())
        out.append(dict(Case=k[0],Source='additional' if new else 'paired',Index=k[1],Mass_kg=float(q['Mass_kg']),
                        Nominal=1,Central=int(tested[75] and tested[105]),Five=int(z),Rotation=int(r),Both=int(r and z)))
    return out

def save(dest,rows):
    with dest.open('x',newline='',encoding='utf-8') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    dest=parser.parse_args().output
    dest.mkdir()
    paired = load(False)
    allrows = paired + load(True)
    inv = read('extended_choices/inventory.csv')
    assert len(inv)==374
    expected = sorted((int(q['CaseIndex']),float(q['Mass_kg'])) for q in inv if q['PassNine']=='1')
    actual = sorted((q['Case'],q['Mass_kg']) for q in allrows)
    assert len(actual)==len(expected)==163 and all(c==k and abs(m-x)<1e-5 for (c,m),(k,x) in zip(actual,expected))
    save(dest/'membership.csv',allrows)
    minima=[]
    counts=[]
    for label,arr in [('paired',paired),('expanded',allrows)]:
        for condition in ['Nominal','Central','Five','Rotation','Both']:
            best={}
            chosen=[x for x in arr if x[condition]]
            for q in sorted(chosen,key=lambda v:v['Mass_kg']):
                best.setdefault(q['Case'],q)
            if condition=='Nominal':
                original=best
            changed=0
            for ci,x in sorted(best.items()):
                delta=x['Mass_kg']-original[ci]['Mass_kg']
                changed+=int(delta>1e-6)
                minima.append(dict(Set=label,Requirement=condition,Case=ci,Source=x['Source'],Index=x['Index'],
                                  Minimum_kg=x['Mass_kg'],Added_kg=round(delta,6)))
            counts.append(dict(Set=label,Requirement=condition,Assignments=len(chosen),Geometries=len(best),ChangedMinima=changed))
    save(dest/'minima.csv',minima)
    save(dest/'survival.csv',counts)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
