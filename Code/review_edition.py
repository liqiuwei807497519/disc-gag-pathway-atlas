"""Export focussed reading copy and verify paper-facing letters in the rendered files."""
from pathlib import Path
from lxml import etree as ET
from PIL import Image, ImageFont, ImageDraw
import pymupdf as pdf
import json
import re
from string import ascii_lowercase

def output(root):
    with pdf.open(root/'Figures/Figure 3.pdf') as graph:
        page=graph[0]
        clip=pdf.Rect(0,0,page.rect.width,32*72/25.4)
        image=page.get_pixmap(matrix=pdf.Matrix(2,2),clip=clip,alpha=False)
        image.save(root/'Figure 3 opening.png')
    out=pdf.open();sheet=Image.new('RGB',(1510,740),'#EEF2F2');draw=ImageDraw.Draw(sheet)
    try:font=ImageFont.truetype('arialbd.ttf',16)
    except OSError:font=ImageFont.load_default()
    for i,n in enumerate([6,7,8]):
        with pdf.open(root/'Figures'/f'Figure {n}.pdf') as src:
            out.insert_pdf(src);pm=src[0].get_pixmap(matrix=pdf.Matrix(1.25,1.25),alpha=False)
            im=Image.frombytes('RGB',(pm.width,pm.height),pm.samples);im.thumbnail((490,700),Image.Resampling.LANCZOS)
            sheet.paste(im,(i*503+(503-im.width)//2,33));draw.text((i*503+9,8),f'Figure {n}',font=font,fill='#172E42')
    out.set_toc([[1,f'Figure {n}',i]for i,n in enumerate([6,7,8],1)]);out.save(root/'Figures 6 to 8.pdf',garbage=4,deflate=True);out.close()
    sheet.save(root/'Figures 6 to 8 preview.jpg',quality=94)
def verify_labels(root):
    total=0
    for f in (root/'Figures').glob('Figure *.svg'):
        n=f.stem.split()[-1];info=json.loads((root/'Proof'/(f.stem+' layout.json')).read_text('utf8'))
        with pdf.open(f.with_suffix('.pdf'))as src:
            spans=[s for b in src[0].get_text('dict')['blocks'] if 'lines' in b for ln in b['lines'] for s in ln['spans']]
        draw=ET.parse(str(f));positions=[]
        for i,(key,entry) in enumerate(info.items()):
            nodes=draw.xpath('//*[@id=$gid]',gid='fig'+n+key+'-panel-letter');assert len(nodes)==1,(n,key)
            words=nodes[0].xpath('./*[local-name()="text"]')
            assert len(words)==1 and ''.join(words[0].itertext())==key and len(nodes[0])==1
            x,y,_,_=entry['rect_mm'];unit=72/25.4
            hits=[s for s in spans if s['text']==key and abs(s['size']-9.8)<.02 and abs(s['bbox'][0]-(x+1)*unit)<1.2 and abs(s['bbox'][1]-y*unit)<2]
            assert len(hits)==1 and hits[0]['color']==0,(n,key,hits)
            positions.append((round(y,4),round(x,4)));assert key==ascii_lowercase[i];total+=1
        assert positions==sorted(positions),(n,positions)
    assert total==238,total

