from pathlib import Path
import pymupdf as pdf
from PIL import Image,ImageDraw,ImageFont
def make(root):
    out=pdf.open();imgs=[]
    for num in [1,2]:
        with pdf.open(root/'Figures'/f'Figure {num}.pdf')as d:
            pix=d[0].get_pixmap(matrix=pdf.Matrix(1.42,1.42),alpha=False)
            imgs.append(Image.frombytes('RGB',(pix.width,pix.height),pix.samples));out.insert_pdf(d)
    out.set_toc([[1,'Figure 1',1],[1,'Figure 2',2]])
    out.save(root/'GBD figures.pdf',deflate=True,garbage=4);out.close()
    page=Image.new('RGB',(sum(im.width for im in imgs)+18,max(im.height for im in imgs)+29),'#E9EEEE');draw=ImageDraw.Draw(page)
    try:font=ImageFont.truetype('arialbd.ttf',16)
    except OSError:font=None
    x=0
    for n,im in enumerate(imgs,1):
        draw.text((x+5,4),f'Figure {n}',font=font,fill='#203D4E');page.paste(im,(x,28));x+=im.width+18
    page.save(root/'GBD figures preview.jpg',quality=94)
if __name__=='__main__':make(Path(__file__).resolve().parents[1])

