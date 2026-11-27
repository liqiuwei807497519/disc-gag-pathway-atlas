"""Inspect the final native-resolution plates and assemble review prints."""
from pathlib import Path
import json
import pymupdf as pdf
from PIL import Image,ImageDraw,ImageFont
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
def main():
    result=pdf.open();reg={}
    pics={}
    for n in range(4,10):
        layout=json.loads((ROOT/'Proof'/f'Figure {n} layout.json').read_text('utf8'))
        with pdf.open(ROOT/'Figures'/f'Figure {n}.pdf')as doc:
            p=doc[0];width,height=p.rect.width*25.4/72,p.rect.height*25.4/72
            assert abs(width-180)<.005
            expected={4:240,5:220,6:214,7:239,8:246,9:249}[n]
            assert abs(height-expected)<.005
            assert len(layout)==(16 if n==9 else 15)
            result.insert_pdf(doc);reg[n]={'width_mm':round(width),'height_mm':round(height),'panels':len(layout)}
            for k in ('bcdko' if n==5 else 'op' if n==9 else ''):
                x,y,w,h=layout[k]['rect_mm']
                im=p.get_pixmap(matrix=pdf.Matrix(2.7,2.7),clip=pdf.Rect(x,y,x+w,y+h)*(72/25.4),alpha=False)
                pics[str(n)+k]=Image.frombytes('RGB',(im.width,im.height),im.samples)
    result.set_toc([[1,'Figure '+str(n),n-3]for n in range(4,10)]);result.save(ROOT/'Figures 4 to 9.pdf',garbage=4,deflate=True);result.close()
    sheet=Image.new('RGB',(1320,1400),'white');draw=ImageDraw.Draw(sheet)
    try:font=ImageFont.truetype('arialbd.ttf',17)
    except OSError:font=ImageFont.load_default()
    for key,(x,y,w,h)in {'5b':(0,0,1320,215),'5c':(0,225,796,373),'5d':(805,225,515,373),'5k':(0,609,425,210),'5o':(435,609,885,210),'9o':(0,833,682,567),'9p':(689,833,631,567)}.items():
        pic=pics[key];pic.thumbnail((w-28,h-26),Image.Resampling.LANCZOS)
        sheet.paste(pic,(x+(w-pic.width)//2,y+23));draw.text((x+8,y+2),'Figure '+key,font=font,fill='#1E4554')
    sheet.save(ROOT/'Spatial and turnover details.png')
    (ROOT/'Proof/Compact figure dimensions.json').write_text(json.dumps(reg,indent=2),encoding='utf8')
    assert sum(v['panels'] for v in reg.values())==91
if __name__=='__main__':main()

