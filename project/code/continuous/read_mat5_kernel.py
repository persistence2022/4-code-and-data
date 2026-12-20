from pathlib import Path
import struct,zlib,math
TYPES={1:'b',2:'B',3:'h',4:'H',5:'i',6:'I',7:'f',9:'d',12:'q',13:'Q',16:'B',17:'H',18:'I'}
def element(buf,pos,endian='<'):
    assert pos+8<=len(buf),(pos,len(buf))
    a,b=struct.unpack_from(endian+'II',buf,pos)
    if a>>16:
        kind=a&65535;size=a>>16;return kind,buf[pos+4:pos+4+size],pos+8
    assert pos+8+b<=len(buf),(a,b,pos,len(buf))
    return a,buf[pos+8:pos+8+b],pos+8+((b+7)//8)*8
def nums(kind,b,endian):
    code=TYPES[kind];sz=struct.calcsize(code)
    assert len(b)%sz==0
    return list(struct.unpack(endian+code*(len(b)//sz),b))
def matrix(buf,endian):
    pos=0;kind,flags,pos=element(buf,pos,endian);cls=nums(kind,flags,endian)[0]&255
    kind,b,pos=element(buf,pos,endian);dims=nums(kind,b,endian);count=math.prod(dims)
    kind,b,pos=element(buf,pos,endian);name=b.decode('utf-8')
    if cls==2:
        kind,b,pos=element(buf,pos,endian);width=nums(kind,b,endian)[0]
        kind,b,pos=element(buf,pos,endian);fields=[b[k:k+width].split(b'\0',1)[0].decode('utf8') for k in range(0,len(b),width)]
        values=[]
        for _ in range(count):
            value={}
            for f in fields:
                k,b,pos=element(buf,pos,endian);assert k==14;_,value[f]=matrix(b,endian)
            values.append(value)
        return name,values[0] if count==1 else values
    if cls==1:
        values=[]
        for _ in range(count):
            k,b,pos=element(buf,pos,endian);assert k==14;_,v=matrix(b,endian);values.append(v)
        return name,{'cell_shape':dims,'items':values}
    if cls==4:
        if pos>=len(buf):return name,''
        kind,b,pos=element(buf,pos,endian)
        if kind in (1,2,16):return name,b.decode('utf8')
        if kind in (3,4,17):return name,b.decode('utf-16-le' if endian=='<' else 'utf-16-be')
        return name,''.join(chr(x) for x in nums(kind,b,endian))
    if cls in (6,7,8,9,10,11,12,13,14,15):
        if count==0:return name,{'shape':dims,'values':[]}
        kind,b,pos=element(buf,pos,endian);v=nums(kind,b,endian)
        assert len(v)==count
        return name,v[0] if count==1 else {'shape':dims,'values':v}
    raise ValueError(f'Unsupported mx class {cls}')
def load(path):
    buf=Path(path).read_bytes();assert buf.startswith(b'MATLAB 5.0 MAT-file')
    endian='<' if buf[126:128]==b'IM' else '>';pos=128;out={}
    while pos+8<=len(buf):
        kind,b,pos=element(buf,pos,endian)
        if kind==15:
            expanded=zlib.decompress(b);k,b,_=element(expanded,0,endian);assert k==14
        else:assert kind==14
        name,v=matrix(b,endian);out[name]=v
    return out
def canonical(x):
    if isinstance(x,float):return ('binary64',x.hex())
    if isinstance(x,dict):return tuple((k,canonical(v)) for k,v in sorted(x.items()) if k not in ('Seconds','SetupSeconds'))
    if isinstance(x,list):return tuple(canonical(v) for v in x)
    return x
if __name__=='__main__':
    import sys
    a=load(sys.argv[1])['data'];print(a['FieldIndex'],a['Scenario'],len(a['Rows']),a['Results']['cell_shape'])
    r=a['Results']['items']
    for rep in range(3):
        assert canonical(r[rep])==canonical(r[9+rep]);assert canonical(r[6+rep])==canonical(r[12+rep])
    print('Independent binary checkpoint equivalence passed.')
