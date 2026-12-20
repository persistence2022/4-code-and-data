from pathlib import Path
import sys,io,json,hashlib,re,struct,os
import fitz,numpy as np
from reportlab.pdfbase import ttfonts
from pypdf import PdfReader,PdfWriter
from pypdf.generic import NameObject as N,NumberObject as I,FloatObject as D,ArrayObject as A,DictionaryObject as KV,DecodedStreamObject as Stream

fonts={'Times-Roman':('times','tiro','NimbusRoman-Regular'),'Times-Bold':('timesbd','tibo','NimbusRoman-Bold'),'Times-Italic':('timesi','tiit','NimbusRoman-Italic'),'Times-BoldItalic':('timesbi','tibi','NimbusRoman-BoldItalic')}
def dictobj(**kw):
    return KV({N('/'+k):v for k,v in kw.items()})
def addbytes(writer,data,**kw):
    st=Stream();st.set_data(data);st.update(dictobj(**kw));return writer._add_object(st.flate_encode())
def ar(v):return A([D(f'{x:.6f}') for x in v])
def cmap(name,chars):
    rows=['/CIDInit /ProcSet findresource begin','12 dict begin','begincmap','/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def','/CMapName /'+name+' def','/CMapType 2 def','1 begincodespacerange','<00> <FF>','endcodespacerange']
    for left in range(0,len(chars),80):
        pairs=[f'<{k:02X}> <{v:04X}>' for k,v in enumerate(chars[left:left+80],start=left) if v>0]
        if pairs:rows+=[str(len(pairs))+' beginbfchar',*pairs,'endbfchar']
    rows+=['endcmap','CMapName currentdict /CMap defineresource pop','end','end']
    return '\n'.join(rows).encode('ascii')
def convert(src,dest,kind='times'):
    src=Path(src);dest=Path(dest)
    assert src.resolve()!=dest.resolve()
    writer=PdfWriter();reader=PdfReader(src);writer.clone_document_from_reader(reader)
    dest.parent.mkdir(parents=True,exist_ok=True)
    assert len(writer.pages)==1
    page=writer.pages[0]
    table=page['/Resources']['/Font']
    old=fitz.open(src);oldtxt=old[0].get_text()
    for key,ref in table.items():
        font=ref.get_object();base=str(font['/BaseFont']).lstrip('/')
        if '/FontDescriptor' in font:
            desc=font['/FontDescriptor'];assert any(k in desc for k in ('/FontFile','/FontFile2','/FontFile3'));continue
        assert base in fonts and str(font['/Encoding'])=='/WinAnsiEncoding' and str(font['/Subtype'])=='/Type1',(src,base)
        face,short,cffname=fonts[base];std=fitz.Font(fontname=short)
        chars=[ord(bytes([c]).decode('cp1252',errors='replace')) if c>=32 and c not in (127,129,141,143,144,157) else 0 for c in range(256)]
        widths=[round(std.glyph_advance(v)*1000) if v else 0 for v in chars]
        if kind=='times':
            ttf=ttfonts.TTFont(face,str(Path(os.environ['WINDIR'])/'Fonts'/(face+'.ttf'))).face
            fsType=struct.unpack('>H',ttf.get_table('OS/2')[8:10])[0]
            assert not fsType & (0x0002|0x0100|0x0200),fsType
            for v in chars:
                if v and chr(v) in oldtxt: assert v in ttf.charToGlyph
            b=ttf.makeSubset(chars)
            name=''.join(chr(65+(h%26)) for h in hashlib.sha256(b).digest()[:6])+'+'+ttf.name.decode('ascii')
            descriptor=dictobj(Type=N('/FontDescriptor'),FontName=N('/'+name),FontFile2=addbytes(writer,b,Length1=I(len(b))),Flags=I((ttf.flags&~32)|4),FontBBox=ar(ttf.bbox),ItalicAngle=D(ttf.italicAngle),Ascent=D(ttf.ascent),Descent=D(ttf.descent),CapHeight=D(ttf.capHeight),StemV=D(ttf.stemV),MissingWidth=D(ttf.defaultWidth))
            font[N('/Subtype')]=N('/TrueType');del font['/Encoding'];font[N('/BaseFont')]=N('/'+name)
        else:
            name=cffname
            assert name.encode() in std.buffer[:48]
            font[N('/BaseFont')]=N('/'+name)
            descriptor=dictobj(Type=N('/FontDescriptor'),FontName=N('/'+name),FontFile3=addbytes(writer,std.buffer,Subtype=N('/Type1C')),Flags=I(34+(64 if 'Italic' in base else 0)),FontBBox=ar([x*1000 for x in [std.bbox.x0,std.bbox.y0,std.bbox.x1,std.bbox.y1]]),ItalicAngle=I(-15 if 'Italic' in base else 0),Ascent=I(round(std.ascender*1000)),Descent=I(round(std.descender*1000)),CapHeight=I(662),StemV=I(139 if 'Bold' in base else 80))
        font.update(dictobj(FirstChar=I(32),LastChar=I(255),Widths=ar(widths[32:]),FontDescriptor=writer._add_object(descriptor),ToUnicode=addbytes(writer,cmap(name,chars))))
    with dest.open('wb') as f:writer.write(f)
    doc=fitz.open(dest);ft=doc[0].get_fonts();assert all(f[1]!='n/a' for f in ft),ft
    assert not doc[0].get_image_info()
    assert doc[0].read_contents()==old[0].read_contents()
    a=old[0].get_text('words');b=doc[0].get_text('words')
    def origins(p):
        return [(c['c'],c['origin']) for x in p.get_text('rawdict')['blocks'] for line in x.get('lines',[]) for sp in line['spans'] for c in sp['chars'] if c['c']!=' ']
    ola=origins(old[0]);olb=origins(doc[0]);same_chars=[e[0] for e in ola]==[e[0] for e in olb]
    same_words=[t[4] for t in a]==[t[4] for t in b]
    origindiff=float(np.abs(np.array([e[1] for e in ola])-np.array([e[1] for e in olb])).max()) if same_chars else None
    pix=old[0].get_pixmap(dpi=180);pix2=doc[0].get_pixmap(dpi=180)
    x=np.frombuffer(pix.samples,dtype=np.uint8).reshape((-1,3));y=np.frombuffer(pix2.samples,dtype=np.uint8).reshape((-1,3))
    diff=np.abs(x.astype(int)-y.astype(int))
    info={'file':str(dest),'pages':len(doc),'fonts':ft,'text_identical':oldtxt==doc[0].get_text(),'same_words':same_words,'same_chars':same_chars,'max_origin_change_points':origindiff,'nwords':len(b),'nchars':len(olb),'mean_abs_diff':float(diff.mean()),'changed_pixels_pct':float(100*np.mean(np.any(diff!=0,axis=1))),'pixel_max_diff':int(diff.max()),'fileBytes':dest.stat().st_size}
    print(json.dumps(info,ensure_ascii=True));return info
if __name__=='__main__':
    src=Path(sys.argv[1]);dest=Path(sys.argv[2]);kind=sys.argv[3] if len(sys.argv)>3 else 'times'
    if src.is_dir():
        for p in sorted(src.glob('*.pdf')):convert(p,dest/p.name,kind)
    else: convert(src,dest,kind)
