from pathlib import Path
import argparse,math
import numpy as np
from summarize import read,save

def run(src,out,root):
    data=read(out/'directional_radius.csv')
    edges=read(out/'radius_changes.csv')
    changed=read(root/'results/design/changed_groups_all48.csv')
    contact=read(out/'contacts.csv')
    subset=[q for q in edges if q['LightAtUnit']!=q['HeavyAtUnit']]
    assert len(subset)==2
    cases=[]; curves=[]
    for pair in subset:
        ci=int(pair['CaseIndex']);group=pair['Group']
        anchor=pair['Heavy']if pair['HeavyAtUnit']=='violation'else pair['Light']
        def belongs(r):
            return int(r['CaseIndex'])==ci
        ref,=[r for r in data if belongs(r)and r['Mask']==anchor]
        sel,=[r for r in contact if belongs(r)and r['Mask']==anchor]
        row,=[r for r in changed if belongs(r)and r['GroupID']==group]
        member=int(ref['Member']);load=int(ref['Load'])
        s=float(ref['Station']);t=math.radians(float(ref['Theta_deg']))
        for label in ('Light','Heavy'):
            mask=pair[label]
            num=int(mask)
            entry,=[r for r in data if belongs(r)and r['Mask']==mask]
            bit=int(pair['Heavy'])^int(pair['Light'])
            assert bit.bit_count()==1
            arm='A11' if bit & num else 'A10'
            series=np.fromfile(src/f'tower_{ci:03d}_{num:03d}.bin',dtype='<f8').reshape(-1,25)
            point,=series[(series[:,0]==member)&(series[:,1]==load)]
            ai,aj=point[2:20].reshape(2,3,3)
            h=np.array([1,math.cos(t),math.sin(t)])@((1-s)*ai+s*aj)
            p=max(0.,-h[0]);ax=h[1:];vector=4*s*(1-s)*point[20:22]
            A,B,E=point[22:];k=B*(1-.88*p/E)
            ux,uy=vector
            def profile(phi):
                angle=math.radians(phi);c=math.cos(angle);z=math.sin(angle)
                return p/A+math.hypot(ax[0]+c*ux-z*uy,ax[1]+z*ux+c*uy)/k
            if anchor==mask:
                assert abs(profile(float(ref['Phi_deg']))-float(ref['UnitAlignedAtWitness']))<1e-12
            nominal=profile(0)
            val=profile(float(ref['Phi_deg']))
            assert nominal<=1.00000001 and (val>1.00000001)==(anchor==mask)
            cases.append(dict(CaseIndex=ci,Mask=num,MassRank=label,ChangedGroup=group,SectionArm=arm,
                 Diameter_mm=row[arm+'Diameter_mm'],Thickness_mm=row[arm+'Thickness_mm'],LimitLower=entry['Lower'],
                 Member=member,ContactGroup=sel['Group'],Load=load,Station=s,Theta_deg=ref['Theta_deg'],Phi_deg=ref['Phi_deg'],
                 P_N=p,Ar_N=A,Br_Nmm=B,NE_N=E,Affine_Nmm=math.hypot(*ax),Interior_Nmm=math.hypot(*vector),
                 Axial=p/A,Unrotated=nominal,Rotated=val,Peak=p/A+(math.hypot(*ax)+math.hypot(*vector))/k))
            for angle in range(361):
                curves.append(dict(CaseIndex=ci,Mask=num,MassRank=label,Phi_deg=angle,Interaction=profile(angle)))
    save(out/'unit_crossings.csv',cases)
    save(out/'rotation_traces.csv',curves)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    p=argparse.ArgumentParser()
    for key in ('input','output','root'):p.add_argument('--'+key,required=True,type=Path)
    args=p.parse_args()
    run(args.input,args.output,args.root)

