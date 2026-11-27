"""A compact reading copy of the updated evidence at original panel resolution."""
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
import pymupdf as pdf,json
def make(root):
    ids=['2','3','4','6','9','S8'];joined=pdf.open()
    for n in ids:
        with pdf.open(root/'Figures'/f'Figure {n}.pdf')as d:joined.insert_pdf(d)
    joined.set_toc([[1,'Figure '+n,i+1]for i,n in enumerate(ids)]);joined.save(root/'Age and turnover figures.pdf',garbage=4,deflate=True);joined.close()
    im=Image.new('RGB',(1530,845),'white');drawer=ImageDraw.Draw(im)
    try:font=ImageFont.truetype('arialbd.ttf',17)
    except OSError:font=ImageFont.load_default()
    panels=[('2','e',0,0,730,435),('3','i',746,0,376,227),('3','j',1132,0,392,227),('4','j',746,228,376,207),('9','f',1132,228,392,207),('9','g',0,459,445,360),('9','h',462,459,460,360),('S8','g',949,459,575,360)]
    for n,k,x,y,w,h in panels:
        dims=json.loads((root/'Proof'/f'Figure {n} layout.json').read_text('utf8'))[k]['rect_mm'];a,b,ww,hh=dims
        with pdf.open(root/'Figures'/f'Figure {n}.pdf')as d:
            pm=d[0].get_pixmap(matrix=pdf.Matrix(3,3),clip=pdf.Rect(a,b,a+ww,b+hh)*(72/25.4),alpha=False);pic=Image.frombytes('RGB',(pm.width,pm.height),pm.samples);pic.thumbnail((w-6,h-27),Image.Resampling.LANCZOS)
        im.paste(pic,(x+(w-pic.width)//2,y+26));drawer.text((x+13,y+4),'Figure '+n+k,font=font,fill='#173949')
    im.save(root/'Age and turnover preview.jpg',quality=95)

