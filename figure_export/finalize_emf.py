from pathlib import Path
from collections import Counter
import struct,json,shutil,io
from PIL import Image
import argparse
parser=argparse.ArgumentParser()
parser.add_argument("--input",required=True,type=Path)
args=parser.parse_args()
R=args.input.resolve()
def record(typ,payload=b''):
 return struct.pack('<II',typ,len(payload)+8)+payload
def colorbar_vector(rec,handle,png):
 xd,yd,xs,ys,cxs,cys,obmi,cbmi,obits,cbits,usage,rop,cxd,cyd=struct.unpack_from('<iiiiiiIIIIIIii',rec,24)
 hd,w,h,planes,bpp,comp,sz,xp,yp,cu,ci=struct.unpack_from('<IiiHHIIiiII',rec,obmi)
 assert xs==ys==0 and cxs==w and cys==abs(h) and comp==0 and usage==0 and rop==0x00CC0020
 assert bpp in [8,16]
 stride=((w*bpp+31)//32)*4
 assert png.size==(w,abs(h))
 pix=list(png.get_flattened_data());colors=[]
 for row in range(abs(h)):
  rgba=pix[row*w:(row+1)*w];assert len(set(rgba))==1 and rgba[0][3]==255
  rr,gg,bb,aa=rgba[0];colors.append([rr+(gg<<8)+(bb<<16)]*w)
 bands=[]
 active={}
 for y,row in enumerate(colors):
  runs=[];xa=0
  for x in range(1,w+1):
   if x==w or row[x]!=row[xa]:runs.append((xa,x,row[xa]));xa=x
  current={}
  for xa,xb,c in runs:
   key=(xa,xb,c)
   if key in active:
    idx=active[key];bands[idx][3]=y+1
   else:
    idx=len(bands);bands.append([xa,y,xb,y+1,c])
   current[key]=idx
  active=current
 chunks=[record(33),record(37,struct.pack('<I',0x80000008)),record(36,struct.pack('<6fI',cxd/w,0,0,cyd/abs(h),xd,yd,2))]
 for xa,ya,xb,yb,color in bands:
  chunks.extend([record(39,struct.pack('<IIII',handle,0,color,0)),record(37,struct.pack('<I',handle)),record(43,struct.pack('<iiii',xa,ya,xb,yb)),record(37,struct.pack('<I',0x80000000)),record(40,struct.pack('<I',handle))])
 chunks.append(record(34,struct.pack('<i',-1)))
 return chunks,{'DIB_dimensions':[w,h],'bits_per_pixel':bpp,'rows':len(colors),'vector_rectangles':len(bands),'destination':[xd,yd,cxd,cyd]}
def plus_record(typ,flags,data):
 return struct.pack('<HHII',typ,flags,12+len(data),len(data))+data
def plus_fill_image(rec,image):
 typ,flags,size,data_size=struct.unpack_from('<HHII',rec)
 assert typ==0x401b and flags&0x4000
 attr,unit=struct.unpack_from('<II',rec,12);sx,sy,sw,sh=struct.unpack_from('<4f',rec,20)
 n=struct.unpack_from('<I',rec,36)[0];assert n==3 and unit==2
 x0,y0,x1,y1,x2,y2=struct.unpack_from('<6h',rec,40)
 assert y1==y0 and x2==x0
 w,h=image.size;assert (sw,sh)==(w,h) and sx==sy==-0.5
 pix=list(image.get_flattened_data());bands=[]
 for row in range(h):
  rgba=pix[row*w:(row+1)*w];assert len(set(rgba))==1 and rgba[0][3]==255
  if bands and bands[-1][2]==rgba[0]:bands[-1][1]=row+1
  else:bands.append([row,row+1,rgba[0]])
 out=[]
 for ya,yb,(rr,gg,bb,aa) in bands:
  color=(aa<<24)+(rr<<16)+(gg<<8)+bb
  out.append(plus_record(0x400a,0x8000,struct.pack('<II4f',color,1,x0,y0+ya/h*(y2-y0),x1-x0,(yb-ya)/h*(y2-y0))))
 return out
summary=[]
for f in sorted(R.glob('*.emf')):
 raw=R/'raw_emf'/f.name;raw.parent.mkdir(parents=True,exist_ok=True)
 if not raw.exists():shutil.copyfile(f,raw)
 b=raw.read_bytes();handle=struct.unpack_from('<H',b,56)[0];o=0;records=[];changes=[];images={};classic_images=[]
 while o<len(b):
  typ,n=struct.unpack_from('<II',b,o);r=b[o:o+n]
  if typ==70 and r[12:16]==b'EMF+':
   v=16;parts=[]
   while v+12<=len(r):
    t,fl,sz,ds=struct.unpack_from('<HHII',r,v);pr=r[v:v+sz]
    if t==0x4008 and ((fl>>8)&127)==5:
     ix=pr.find(b'\x89PNG');assert ix>0
     im=Image.open(io.BytesIO(pr[ix:])).convert('RGBA');images[fl&255]=im;classic_images.append(im)
    elif t in [0x401a,0x401b]:
     parts.extend(plus_fill_image(pr,images[fl&255]))
    else:parts.append(pr)
    v+=sz
   if parts:
    payload=b'EMF+'+b''.join(parts);records.append(record(70,struct.pack('<I',len(payload))+payload))
  elif typ==81:
   assert classic_images
   new,detail=colorbar_vector(r,handle,classic_images.pop(0));records.extend(new);changes.append(detail)
  else:records.append(r)
  o+=n
 hdr=bytearray(records[0]);struct.pack_into('<II',hdr,48,sum(len(x) for x in records),len(records))
 if changes:struct.pack_into('<H',hdr,56,handle+1)
 records[0]=bytes(hdr);f.write_bytes(b''.join(records))
 summary.append({'file':str(f.relative_to(R)),'colorbars_replaced':len(changes),'details':changes,'all_other_records_unchanged':True})
 print(f.name,len(changes),'colorbar DIBs converted to exact vector row bands')
