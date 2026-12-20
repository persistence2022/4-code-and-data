from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree
import argparse,csv,math,re
from summarize import read,save

def load_matrix(filename):
    grids=[]
    with ZipFile(filename) as archive:
        strings=[''.join(t.itertext())for t in ElementTree.fromstring(archive.read('xl/sharedStrings.xml'))]
        for n,key in enumerate(('My','Mz'),1):
            root=ElementTree.fromstring(archive.read('xl/worksheets/sheet%d.xml'%n))
            data={}
            for entry in root.iterfind('.//{*}c'):
                elem=entry.find('{*}v')
                if elem is None:continue
                text=elem.text
                if entry.get('t')=='s':text=strings[int(text)]
                name,num=re.fullmatch(r'([A-Z]+)(\d+)',entry.get('r')).groups()
                col=0
                for letter in name:col=26*col+ord(letter)-64
                data[int(num),col]=text
            assert 'Cycle range' in data[1,1] and 'Tower '+key in data[1,1]
            assert 'Cycle mean'in data[2,1]
            table=[]
            for i in range(3,131):
                for j in range(2,130):
                    count=float(data[i,j]);mean=abs(float(data[i,1]))*1e6;span=float(data[2,j])*1e6
                    assert count>=0 and span>=0 and all(math.isfinite(x)for x in (count,span,mean))
                    if count:table.append((count,mean,span))
            grids.append(table)
    return grids

def damage(cells,t,thick,leg):
    knee,a,b=(41.52,11.855,15.091)if leg else (26.32,11.261,14.101)
    mult=max(1,(thick/25)**.25)*1.1*1.15
    values=[]
    for n,mu,span in cells:
        assert t*mu<345
        s=(t*span)*mult/(1-t*mu/345)
        values.append(n*(s**5/10**b if s<knee else s**3/10**a))
    return math.fsum(values)

def run(base,folder,output):
    data=base/'project/vendor/computation/data'
    grids=load_matrix(data/'raw/workbooks/Markov矩阵.xlsx')
    geom=read(base/'results/design/group_geometry_and_mass.csv')
    thick={(r['CaseIndex'],r['GroupID'],r['SectionID']):float(r['Thickness_mm']) for r in geom}
    combos={(x['CaseIndex'],x['Mask']):x for x in read(folder/'section_combinations.csv')}
    constraints={(x['CaseIndex'],x['Mask']):x for x in read(folder/'section_bounds.csv')if x['Constraint']=='S1Fatigue'}
    results=[]
    for r in read(folder/'fatigue_resolution.csv'):
        i,m,g=r['CaseIndex'],r['Mask'],r['GroupLo']
        s=combos[i,m]['SectionIDs'].split(';')[int(g)-1]
        y,z=[damage(c,float(r[k+'Transfer'+('Lo'if k=='My'else '')+'_MPa_per_Nmm']),thick[i,g,s],r['ClassLo']=='1') for c,k in zip(grids,('My','Mz'))]
        original=constraints[i,m]
        lower=float(r['FatigueLo']);upper=float(r['FatigueHi'])

        assert lower-1e-10<=y+z<=upper+1e-10 and abs(z-float(r['MzDamage']))<1e-10 and y>=float(r['MyDamageLo'])-1e-10
        assert float(original['Lower'])-1e-10<=lower<=upper<=float(original['Upper'])+1e-10
        state='pass' if upper<=1.00000001 else 'violation' if lower>1.00000001 else 'unresolved'
        assert original['Status']==state
        results.append(dict(CaseIndex=i,Mask=m,Group=g,Member=r['MemberLo'],Thickness_mm=thick[i,g,s],RotatingDamage=y,TorsionalDamage=z,Sum=y+z,Lower=lower,Upper=upper,Class=state))
    assert len(results)==len(combos)
    save(output/'cycle_damage.csv',results)
    print('Cycle grids, nonzero counts',list(map(len,grids)),'assignments',len(results),'maximum sample minus lower',max(r['Sum']-r['Lower']for r in results))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable numerical assertions.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--combinations',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    a=parser.parse_args()
    run(a.base,a.combinations,a.output)
