import argparse
from collections import Counter
from pathlib import Path
from angular_enclosures import integer_field, bernstein, transforms
from direct_check import fields
from summarize import read,save
def check(f,level):
 m=f[0]
 u,v,w=[a-b for a,b in zip(m[0],m[1])]
 assert u*u>v*v+w*w
 e=0 if u>0 else 1
 x,a,b=m[e]
 if x<=0 and x*x>=a*a+b*b:return e,'all_inactive',0
 n=0
 for sig in (1,-1):
  raw,guard,res=bernstein(f,('R',0),level,sig,(e,1-e))[:3]
  stk=[(raw,guard,res,0)]
  while stk:
   p,g,c,d=stk.pop()
   n+=1
   if p.max()<=0 or (g.min()>=0 and c.min()>=0):continue
   if d>=56 or n>2000:return e,'open',n
   for mat in transforms(8)[1:]:stk.append((p@mat.T,g@mat.T,c@mat.T,d+1))
 return e,'below_on_compression',n
def run(src,out):
 lower={(r['ID'],int(r['Amplification'])):int(r['LowerNumerator'])for r in read(out/'envelopes.csv')if r['Envelope']=='Jend'}
 raw=dict(fields(src))
 ans=[]
 for a in read(out/'orderings.csv'):
  k=a['ID'];g=int(a['Amplification'])
  if a['Affine']!='band':continue
  z=raw[k]
  e,why,n=check(integer_field(z,g),lower[k,g])
  ans.append(dict(ID=k,Cohort='general' if 'MemberClass'in z else 'control',Amplification=g,MaxCompressionEnd=e,Reason=why,Cells=n))
 print(Counter((q['Cohort'],q['Amplification'],q['Reason'])for q in ans),max(r['Cells']for r in ans))
 assert all(x['Reason']!='open' for x in ans)
 save(out/'endpoint_equality.csv',ans)

if __name__=='__main__':
 if not __debug__:raise RuntimeError('Enable Python assertions.')
 p=argparse.ArgumentParser()
 p.add_argument('--input',type=Path,required=True)
 p.add_argument('--output',type=Path,required=True)
 args=p.parse_args()
 run(args.input,args.output)
