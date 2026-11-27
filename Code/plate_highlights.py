"""Render the two featured results directly from the figure PDFs at their panel bounds."""
from pathlib import Path
import json
import pymupdf as pdf
from PIL import Image,ImageDraw,ImageFont
def make(root):
    out=Image.new('RGB',(1510,593),'white')
    draw=ImageDraw.Draw(out)
    try:font=ImageFont.truetype('arialbd.ttf',20)
    except OSError:font=ImageFont.load_default()
    from panel_sequence import letter_map
    for n,old_key,x,w in [('7','c',0,808),('9','a',822,676)]:
        k=letter_map(int(n))[old_key]
        info=json.loads((root/'Proof'/f'Figure {n} layout.json').read_text('utf8'))[k]
        left,top,width,height=info['rect_mm']
        clip=pdf.Rect(left,top,left+width,top+height)*(72/25.4)
        with pdf.open(root/'Figures'/f'Figure {n}.pdf')as d:
            pix=d[0].get_pixmap(matrix=pdf.Matrix(3.2,3.2),clip=clip,alpha=False)
            pic=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
        pic.thumbnail((w,542),Image.Resampling.LANCZOS)
        out.paste(pic,(x+(w-pic.width)//2,39))
        draw.text((x+19,9),'Figure '+n+k,fill='#1D4056',font=font)
    draw.line((814,42,814,567),fill='#CEDAE0',width=1)
    out.save(root/'Molecular highlights.png')
if __name__=='__main__':make(Path(__file__).resolve().parents[1])

