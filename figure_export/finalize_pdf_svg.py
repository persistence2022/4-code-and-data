from pathlib import Path
import sys,json,io,hashlib,shutil
import argparse
from embed_matlab_fonts import convert as embed_times
parser=argparse.ArgumentParser()
parser.add_argument("--input",required=True,type=Path)
parser.add_argument("--output",required=True,type=Path)
args=parser.parse_args()
import fitz,numpy as np
from PIL import Image
from pypdf import PdfReader,PdfWriter
from pypdf.generic import NameObject,DecodedStreamObject,ArrayObject,NumberObject,DictionaryObject
R=args.input.resolve();src=R;out=args.output.resolve()
out.mkdir(parents=True,exist_ok=True);records=[]
for p in sorted(src.glob('*.pdf')):
    folder=out
    reader=PdfReader(p);writer=PdfWriter();writer.clone_document_from_reader(reader);fdoc=fitz.open(p);changes=[]
    def convert(resources):
        xobjs=resources.get('/XObject',{}).get_object() if resources.get('/XObject') else {}
        for name,ref in list(xobjs.items()):
            obj=ref.get_object()
            if obj.get('/Subtype')=='/Form':convert(obj.get('/Resources',DictionaryObject()));continue
            if obj.get('/Subtype')!='/Image':continue
                                                                                                
            original=reader.pages[0]['/Resources']['/XObject'].get(name)
            assert original is not None,'Unexpected nested bitmap resource'
            raw=fdoc.extract_image(original.idnum);im=Image.open(io.BytesIO(raw['image'])).convert('RGB');a=np.asarray(im);h,w,_=a.shape
            assert w<h/2,(p.name,'Not a vertical colormap strip',w,h)
            rects=[];start=0
            while start<h:
                end=start+1
                while end<h and np.array_equal(a[start],a[end]):end+=1
                x=0
                while x<w:
                    xe=x+1
                    while xe<w and np.array_equal(a[start,x],a[start,xe]):xe+=1
                    rects.append((x,h-end,xe-x,end-start,a[start,x].tolist()));x=xe
                start=end
            assert sum(dx*dy for x,y,dx,dy,rgb in rects)==w*h
            content=[f'q {1/w:.14g} 0 0 {1/h:.14g} 0 0 cm 2.5 w']
            for x,y,dx,dy,rgb in rects:
                color=' '.join(f'{v/255:.10f}' for v in rgb)
                content.append(color+' rg '+color+f' RG {x} {y} {dx} {dy} re B')
            content.append('Q');form=DecodedStreamObject();form.set_data(('\n'.join(content)+'\n').encode('ascii'))
            form.update({NameObject('/Type'):NameObject('/XObject'),NameObject('/Subtype'):NameObject('/Form'),NameObject('/FormType'):NumberObject(1),NameObject('/BBox'):ArrayObject([NumberObject(0),NumberObject(0),NumberObject(1),NumberObject(1)]),NameObject('/Resources'):DictionaryObject()})
            xobjs[name]=writer._add_object(form)
            changes.append(dict(resource=str(name),source_width=w,source_height=h,vector_rectangles=len(rects),source_pixels_covered=w*h,source_image_sha256=hashlib.sha256(raw['image']).hexdigest(),component='Colorbar only; all RGB samples retained. Same-color edges suppress antialias seams while retaining every colormap sample color.'))
    convert(writer.pages[0]['/Resources']);dest=folder/p.name
    with dest.open('wb') as f:writer.write(f)
    import tempfile,contextlib
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        with contextlib.redirect_stdout(io.StringIO()):
            embed_times(dest,Path(tmp)/p.name,'times')
        shutil.copyfile(Path(tmp)/p.name,dest)
    d=fitz.open(dest);assert len(d[0].get_image_info())==0,(p,len(d[0].get_image_info()))
    svg=d[0].get_svg_image(text_as_path=True);dest.with_suffix('.svg').write_text(svg,'utf-8')
    pix=d[0].get_pixmap(matrix=fitz.Matrix(220/72,220/72),alpha=False);pix.save(dest.with_suffix('.png'))
    shutil.copy2(p.with_suffix('.fig'),dest.with_suffix('.fig'))
    records.append(dict(figure=p.stem,source=str(p.relative_to(R)),source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),pdf_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),image_draw_operations=0,path_objects=len(d[0].get_drawings()),page_points=list(d[0].rect),colorbar_conversions=changes,output_png_dpi=220))

print(json.dumps([dict(figure=r['figure'],paths=r['path_objects'],images=r['image_draw_operations'],colorbars=len(r['colorbar_conversions'])) for r in records],indent=2))
