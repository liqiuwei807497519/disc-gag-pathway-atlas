"""Render each quantitative panel in its final physical footprint, then combine native vectors."""
from pathlib import Path
from functools import lru_cache
import io,json,re,base64,copy,textwrap
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from matplotlib.font_manager import FontProperties
from lxml import etree as ET
import pymupdf as pdf
from design import SPECS,NAMES
ROOT=Path(__file__).resolve().parents[1];SRC=ROOT/'Source';OUT=ROOT/'Figures';PROOF=ROOT/'Proof'
OUT.mkdir(exist_ok=True);PROOF.mkdir(exist_ok=True);(PROOF/'Tiles').mkdir(exist_ok=True)
NAVY='#153C68';C='#087F83';R='#C82C61';Y='#D69C25';B='#285B96';P='#744A91';G='#748590';INK='#172E42'
PAL=[C,R,Y,B,P,G]
DIV=LinearSegmentedColormap.from_list("balance",[(0,'#203875'),(.19,'#386BA9'),(.36,'#7DB9DE'),(.50,'#FAF7ED'),(.65,'#F4A27D'),(.82,'#DA5268'),(1,'#93234F')])
SEQ=LinearSegmentedColormap.from_list("sea",[(0,'#F9F0D3'),(.22,'#CAE3B5'),(.45,'#69C2AE'),(.65,'#19969D'),(.82,'#266A99'),(1,'#353470')])
CELL=['#1A83A9','#D1456A','#E0A131','#9D83AF','#278F7E','#5777AC','#AB96B1','#87569B','#ABB7BB']
def style():
    mpl.rcParams.update({'font.family':['Arial','DejaVu Sans'],'font.size':6.7,'axes.labelsize':6.7,'xtick.labelsize':6.2,'ytick.labelsize':6.2,'axes.labelcolor':INK,'text.color':INK,'axes.edgecolor':'#76848B','axes.linewidth':.55,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.size':2,'ytick.major.size':2,'xtick.major.pad':1.3,'ytick.major.pad':1.3,'xtick.color':INK,'ytick.color':INK,'legend.fontsize':6.05,'legend.frameon':False,'lines.linewidth':1.08,'pdf.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True,'savefig.bbox':None,'figure.facecolor':'white','svg.hashsalt':'disc-figure-portfolio'})
style()
@lru_cache(maxsize=120)
def t(name):return pd.read_csv(SRC/(name+'.tsv.gz'),sep='\t',na_values='NE')
table=t
def minileg(a,**kw):a.legend(handlelength=1.2,handletextpad=.35,columnspacing=.7,labelspacing=.25,borderpad=.1,**kw)
def clean(a):a.spines[:].set_visible(False);a.tick_params(length=0)
def heat(a,m,*,limit=None,label='',cmap=None):
    m=pd.DataFrame(m);v=m.to_numpy(float);cmap=(cmap or DIV).copy();cmap.set_bad('#E1E4E5')
    if limit is None:limit=max(abs(np.nanmin(v)),abs(np.nanmax(v))) or 1
    lo,hi=(-limit,limit) if np.isscalar(limit) else limit
    im=a.imshow(v,cmap=cmap,vmin=lo,vmax=hi,aspect='auto',interpolation='nearest')
    a.set_xticks(range(len(m.columns)),m.columns.astype(str),rotation=45,ha='right',rotation_mode='anchor')
    a.set_yticks(range(len(m)),m.index.astype(str));clean(a)
    a.set_xticks(np.arange(.5,len(m.columns)-.5),minor=True);a.set_yticks(np.arange(.5,len(m)-.5),minor=True);a.grid(which='minor',color='white',lw=.38);a.tick_params(which='minor',length=0)
    cb=a.figure.colorbar(im,ax=a,orientation='horizontal',fraction=.077,aspect=25,pad=.05,shrink=.63)
    cb.ax.tick_params(labelsize=5.9,length=1.2,pad=.5);cb.set_ticks([lo,0,hi] if lo<0<hi else [lo,hi]);cb.set_label(label,fontsize=6.0,labelpad=.1);cb.outline.set_visible(False)
    return im
def strip(a,groups,label,zero=True):
    for i,(k,v) in enumerate(groups.items()):
        s=np.sort(pd.Series(v).dropna().astype(float))
        if len(s):
            a.vlines(i,s.min(),s.max(),color=PAL[i%6],alpha=.5,lw=.8)
            a.scatter(i+np.linspace(-.12,.12,len(s)),s,c=PAL[i%6],s=10,alpha=.82,lw=.25,edgecolors='white',zorder=3)
            a.hlines(np.median(s),i-.20,i+.20,color=INK,lw=1.3,zorder=4)
    if zero:a.axhline(0,color=G,ls=':',lw=.55)
    a.set_xticks(range(len(groups)),list(groups),rotation=40,ha='right',rotation_mode='anchor');a.set_ylabel(label)
def dots(a,series,ylabel='',color=C,rotate=30):
    s=pd.Series(series).dropna()
    a.vlines(np.arange(len(s)),0,s,color=color,lw=1,alpha=.55);a.scatter(np.arange(len(s)),s,s=16,c=color,edgecolors='white',lw=.4,zorder=3);a.axhline(0,c=G,lw=.5)
    a.set_xticks(range(len(s)),s.index.astype(str),rotation=rotate,ha='right' if rotate else 'center',rotation_mode='anchor');a.set_ylabel(ylabel)
def text_note(a,x,y,txt,color=INK,**kw):a.text(x,y,txt,transform=a.transAxes,fontsize=6.7,color=color,weight='bold',**kw)
def ref(a,x=True,at=0):
    (a.axvline if x else a.axhline)(at,color=G,lw=.65,ls=(0,(2,2)),zorder=0)
def rectaxes(fig,left,top,w,h):
    return fig.add_axes([left,1-top-h,w,h])
def fit_title(fig,txt,w):
    px=fig.dpi*(w-8)/25.4;rend=fig.canvas.get_renderer();fp=FontProperties(family='Arial',size=7.25,weight='bold')
    if rend.get_text_width_height_descent(txt,fp,False)[0]<=px:return txt
    words=txt.split();lines=['']
    for word in words:
        trial=(lines[-1]+' '+word).strip()
        if lines[-1] and rend.get_text_width_height_descent(trial,fp,False)[0]>px:lines.append(word)
        else:lines[-1]=trial
    return '\n'.join(lines)
class Studio:
    def __init__(self,n):
        from edition_geometry import resize
        self.n=n;self.height,self.boxes=resize(n,*SPECS[n]);self.tiles={};self.audit={}
        from panel_sequence import letter_map
        self.letters=letter_map(n,self.boxes)
    def tile(self,key,auto=True):
        if key in self.tiles:return self.tiles[key]
        x,y,w,h=self.boxes[key];fig=plt.figure(figsize=(w/25.4,h/25.4),dpi=120)
        band=3.35
        if auto:fig.set_layout_engine('constrained',w_pad=.026,h_pad=.025,wspace=.055,hspace=.045,rect=(.012,.012,.976,1-band/h-.022))
        fig.text(1.0/w,1-.45/h,self.letters[key],weight='bold',fontsize=9.8,va='top',ha='left',color='#000000',gid='panel-letter')
        self.tiles[key]=(fig,band);return fig,band
    def axis(self,k):
        f,_=self.tile(k);a=f.add_subplot();a._key=k;a._plate=self.n;return a
    def custom(self,k):return self.tile(k,False)[0]
    def export(self):
        from atlas_layers import finish
        finish(self)
        from edition_polish import render
        render(self)
        assert set(self.tiles)==set(self.boxes),(self.n,set(self.boxes)-set(self.tiles))
        unit=72/25.4;doc=pdf.open();pg=doc.new_page(width=180*unit,height=self.height*unit)
        ns='http://www.w3.org/2000/svg';root=ET.Element('{%s}svg'%ns,nsmap={None:ns,'xlink':'http://www.w3.org/1999/xlink'})
        root.set('width','180mm');root.set('height',f'{self.height}mm');root.set('viewBox',f'0 0 {180*unit} {self.height*unit}')
        for k in self.letters:
            public=self.letters[k]
            fig,band=self.tiles[k];x,y,w,h=self.boxes[k]
            self.audit[public]={'input_key':k,'rect_mm':[x,y,w,h],'title':NAMES[self.n][ord(k)-97],'axes':len(fig.axes)}
            for text in fig.findobj(mpl.text.Text):
                if text.get_visible() and text.get_text().strip() and text.get_fontsize()<5.6:
                    text.set_fontsize(5.6)
            fig.canvas.draw()
            rend=fig.canvas.get_renderer();original_draw=rend.draw_text;drawn={}
            def record_text(*args,**kw):
                artist=kw.get('mtext') if 'mtext' in kw else args[7] if len(args)>7 else None
                if artist is not None:drawn[id(artist)]=artist
                return original_draw(*args,**kw)
            rend.draw_text=record_text
            try:fig.draw(rend)
            finally:rend.draw_text=original_draw
            canvas=fig.bbox;over=[]
            for txt in drawn.values():
                if not txt.get_text().strip():continue
                box=txt.get_window_extent(rend)
                if not np.isfinite(box.extents).all() or box.width<=0:continue
                # Invisible ticks outside the view interval are not drawn by the Axis artist.
                try:
                    if txt.axes:
                        if txt in txt.axes.get_xticklabels() and not min(txt.axes.get_xlim())-1e-8<=float(txt.get_position()[0])<=max(txt.axes.get_xlim())+1e-8:continue
                        if txt in txt.axes.get_yticklabels() and not min(txt.axes.get_ylim())-1e-8<=float(txt.get_position()[1])<=max(txt.axes.get_ylim())+1e-8:continue
                except (ValueError,TypeError):pass
                ext=max(canvas.x0-box.x0,box.x1-canvas.x1,canvas.y0-box.y0,box.y1-canvas.y1)*72/fig.dpi
                if ext>1.6:over.append([txt.get_text(),round(ext,1)])
            self.audit[public]['possible_outside_text_pt']=over
            self.audit[public]['drawn_text_artists']=len(drawn)
            collisions=[]
            for ax in fig.axes:
                for family in [ax.get_xticklabels(),ax.get_yticklabels()]:
                    live=[t for t in family if id(t) in drawn and t.get_text() and abs(t.get_rotation())<1]
                    for ta,tb in zip(live,live[1:]):
                        u=ta.get_window_extent(rend);v=tb.get_window_extent(rend)
                        ix=min(u.x1,v.x1)-max(u.x0,v.x0);iy=min(u.y1,v.y1)-max(u.y0,v.y0)
                        if ix>1.8*fig.dpi/72 and iy>.22*min(u.height,v.height):
                            collisions.append([ta.get_text(),tb.get_text()])
            self.audit[public]['adjacent_tick_collisions']=collisions
            for ext in ['pdf','svg']:
                buff=io.BytesIO();fig.savefig(buff,format=ext,dpi=450,facecolor='white')
                if ext=='pdf':
                    with pdf.open(stream=buff.getvalue(),filetype='pdf')as source:
                        assert abs(source[0].rect.width-w*unit)<.01
                        pg.show_pdf_page(pdf.Rect(x*unit,y*unit,(x+w)*unit,(y+h)*unit),source)
                else:
                    svg=ET.fromstring(buff.getvalue());prefix=f'fig{self.n}{public}-';ids={e.get('id'):prefix+e.get('id') for e in svg.iter() if e.get('id')}
                    for e in svg.iter():
                        for name,val in list(e.attrib.items()):
                            if name=='id':e.set(name,ids[val]);continue
                            if val.startswith('#') and val[1:] in ids:e.set(name,'#'+ids[val[1:]])
                            elif 'url(#' in val:e.set(name,re.sub(r'url\(#([^\)]+)\)',lambda m:'url(#'+ids.get(m[1],m[1])+')',val))
                    block=ET.SubElement(root,'{%s}g'%ns,id='panel-'+public,transform=f'translate({x*unit} {y*unit})')
                    defs=ET.SubElement(block,'{%s}defs'%ns);clip=ET.SubElement(defs,'{%s}clipPath'%ns,id=prefix+'physical')
                    ET.SubElement(clip,'{%s}rect'%ns,x='0',y='0',width=str(w*unit),height=str(h*unit))
                    group=ET.SubElement(block,'{%s}g'%ns,attrib={'clip-path':f'url(#{prefix}physical)'})
                    for e in svg:
                        if ET.QName(e).localname!='metadata':group.append(e)
            plt.close(fig)
        doc.save(OUT/f'Figure {self.n}.pdf',garbage=4,deflate=True);doc.close()
        (OUT/f'Figure {self.n}.svg').write_bytes(ET.tostring(root,xml_declaration=True,encoding='utf-8'))
        (PROOF/f'Figure {self.n} layout.json').write_text(json.dumps(self.audit,indent=2),encoding='utf8')
CURRENT=None
class Extra:
    def __init__(self,n,first,layout,height):self.first=first;self.i=0
    def panel(self,key,title,data,legend):
        letter=chr(97+self.first+self.i);self.i+=1
        return CURRENT.axis(letter)
    def finish(self):pass

