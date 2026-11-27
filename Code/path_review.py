"""Publish a dedicated review copy of the genetics, cell and kinetic plates."""
from pathlib import Path
import json
import pymupdf as pdf
from PIL import Image,ImageDraw,ImageFont
def make(root):
    nums=['3','4','6','9','S8','S9'];d=pdf.open()
    for n in nums:
        with pdf.open(root/'Figures'/f'Figure {n}.pdf')as p:d.insert_pdf(p)
    d.set_toc([[1,'Figure '+n,i+1]for i,n in enumerate(nums)]);d.save(root/'Pathway and turnover figures.pdf',garbage=4,deflate=True)
    im=Image.new('RGB',(1410,782),'white');draw=ImageDraw.Draw(im)
    try:font=ImageFont.truetype('arialbd.ttf',17)
    except OSError:font=ImageFont.load_default()
    for n,k,x,y,w,h in [('4','d',0,0,790,547),('3','m',814,0,267,300),('S9','d',1081,0,320,300),('3','n',805,310,260,236),('9','b',1069,310,335,236),('3','l',0,557,428,216),('S9','i',438,557,468,216),('9','f',924,557,480,216)]:
        b=json.loads((root/'Proof'/f'Figure {n} layout.json').read_text())[k]['rect_mm']
        with pdf.open(root/'Figures'/f'Figure {n}.pdf')as z:
            xx,yy,ww,hh=b;pm=z[0].get_pixmap(matrix=pdf.Matrix(2.5,2.5),clip=pdf.Rect(xx,yy,xx+ww,yy+hh)*(72/25.4),alpha=False)
            pic=Image.frombytes('RGB',(pm.width,pm.height),pm.samples);pic.thumbnail((w-4,h-23),Image.Resampling.LANCZOS)
        im.paste(pic,(x+(w-pic.width)//2,y+24));draw.text((x+7,y+2),'Figure '+n+k,font=font,fill='#1D4055')
    im.save(root/'Pathway and turnover preview.jpg',quality=95)

