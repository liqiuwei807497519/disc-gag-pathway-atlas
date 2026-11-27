"""Build final plates from native subplot vectors; each old panel has one destination."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from copy import deepcopy
import json,io,re,string,sys,shutil
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont,FontProperties
import pymupdf as pdf
from lxml import etree as E
from edition_panels import ROOT,SRC,ED,make,style
F=ROOT/'Figures';P=ROOT/'Proof';B=P/'Native plates';U=72/25.4
NS='http://www.w3.org/2000/svg';Q=lambda n:'{%s}%s'%(NS,n)
BASE=list(map(str,range(1,10)))+['S'+str(i)for i in range(1,10)]
ALL=BASE+['S10']
def stage():
    B.mkdir(parents=True,exist_ok=True)
    for k in BASE:
        for src in [F/f'Figure {k}.pdf',F/f'Figure {k}.svg',P/f'Figure {k} layout.json']:
            shutil.copy2(src,B/src.name)
def layout(num):
    if num not in ('8','9'):
        key='8' if num=='S10' else num
        src=json.loads((B/f'Figure {key} layout.json').read_text('utf8'));bottom=max(v['rect_mm'][1]+v['rect_mm'][3]for v in src.values())
        items=[(k,key+k,None,tuple(v['rect_mm'])) for k,v in src.items()]
        k=string.ascii_lowercase[len(items)]
        from compact_layout import TAIL
        ht=36 if num not in ['S9','S1','S2','S7'] else 43
        items.append((k,None,num+k,TAIL.get(num,(0,bottom+1,180,ht))))
        return items
    from compact_layout import PLATE8,PLATE9
    rr=PLATE8 if num=='8' else PLATE9
    return [(string.ascii_lowercase[i],prev,None if prev else num+string.ascii_lowercase[i],rect)for i,(prev,rect) in enumerate(rr)]
def new_panel(tag,rect):
    x,y,w,h=rect;f=plt.figure(figsize=(w/25.4,h/25.4))
    d,cap=make(tag,f)
    for a in f.axes:
        if a.get_ylabel() and w<75 and len(a.get_ylabel())>16:
            import textwrap
            a.set_ylabel(textwrap.fill(a.get_ylabel(),17),fontsize=6)
        if a.get_xlabel() and w<85 and len(a.get_xlabel())>21:
            import textwrap
            a.set_xlabel(textwrap.fill(a.get_xlabel(),25 if w>52 else 16),fontsize=5.9)
    for _ in range(4):
        f.canvas.draw();ren=f.canvas.get_renderer()
        for a in f.axes:
            if not a.axison:continue
            box=a.get_tightbbox(ren).transformed(f.transFigure.inverted());pos=a.get_position()
            left=max(0,.012-box.x0);right=max(0,box.x1-.988);down=max(0,.008-box.y0);up=max(0,box.y1-.94)
            if max(left,right,down,up)>.001 and pos.width-left-right>.22 and pos.height-down-up>.21:
                a.set_position([pos.x0+left,pos.y0+down,pos.width-left-right,pos.height-down-up])
    buff=io.BytesIO();f.savefig(buff,format='pdf',dpi=350);svg=io.BytesIO();f.savefig(svg,format='svg',dpi=350);plt.close(f)
    return pdf.open(stream=buff.getvalue(),filetype='pdf'),E.fromstring(svg.getvalue()),cap
def native_data():
    cache={};fmt={};reg={}
    for n in BASE:
        info=json.loads((B/f'Figure {n} layout.json').read_text('utf8'));doc=pdf.open(B/f'Figure {n}.pdf');v=E.parse(str(B/f'Figure {n}.svg'));pg=doc[0]
        for char,item in info.items():
            x,y,w,h=item['rect_mm'];r=pdf.Rect(x*U,y*U,(x+w)*U,(y+h)*U)
            targets=[s for b in pg.get_text('dict',clip=r)['blocks'] if 'lines' in b for line in b['lines'] for s in line['spans'] if s['text']==char and abs(s['size']-9.8)<.05 and abs(s['bbox'][0]-(x+1)*U)<2]
            assert len(targets)==1,(n,char,targets)
            rect=pdf.Rect(targets[0]['bbox']);rect.x0+=.22;rect.x1-=.2;rect.y0+=2;rect.y1-=2
            pg.add_redact_annot(rect,fill=False)
            g=deepcopy(v.xpath('//*[@id=$t]',t='panel-'+char)[0]);g.attrib.pop('transform',None)
            for lab in g.xpath('.//*[@id=$t]',t='fig'+n+char+'-panel-letter'):lab.getparent().remove(lab)
            fmt[n+char]=g;reg[n+char]=item
        pg.apply_redactions(images=0,graphics=0,text=0);cache[n]=doc
    return cache,fmt,reg
def build():
    style();docs,svgs,reg=native_data();records=[];font=findfont(FontProperties(family='Arial',weight='bold'))
    for n in ALL:
        items=layout(n);ht=max(r[1]+r[3]for _,_,_,r in items);doc=pdf.open();pg=doc.new_page(width=180*U,height=ht*U)
        root=E.Element(Q('svg'),nsmap={None:NS,'xlink':'http://www.w3.org/1999/xlink'});root.attrib.update({'width':'180mm','height':f'{ht}mm','viewBox':f'0 0 {180*U} {ht*U}'})
        info={}
        for letter,prev,new,rect in items:
            x,y,w,h=rect;page_rect=pdf.Rect(x*U,y*U,(x+w)*U,(y+h)*U)
            group=E.SubElement(root,Q('g'),id='panel-'+letter,transform=f'translate({x*U} {y*U})')
            if prev:
                old=reg[prev];xx,yy,ww,hh=old['rect_mm'];clip=pdf.Rect(xx*U,yy*U,(xx+ww)*U,(yy+hh)*U)
                pg.show_pdf_page(page_rect,docs[prev[:-1]],clip=clip,keep_proportion=True)
                scale=min(w/ww,h/hh);mx=(w-ww*scale)/2;my=(h-hh*scale)/2
                child=deepcopy(svgs[prev]);child.set('id','art-'+letter);child.set('transform',f'translate({mx*U} {my*U}) scale({scale})');group.append(child)
                title=old['title'];cap='';key=old['input_key']
            else:
                src,svg,cap=new_panel(new,rect);pg.show_pdf_page(page_rect,src);src.close()
                inner=E.SubElement(group,Q('svg'),width=str(w*U),height=str(h*U),viewBox=svg.get('viewBox'))
                for elem in svg:
                    if E.QName(elem).localname!='metadata':inner.append(deepcopy(elem))
                # matplotlib IDs are otherwise identical across independently rendered panels.
                ids={e.get('id'):'extra'+n+letter+e.get('id') for e in inner.iter() if e.get('id')}
                for e in inner.iter():
                    for prop,val in list(e.attrib.items()):
                        if prop=='id':e.set(prop,ids[val])
                        elif val.startswith('#') and val[1:] in ids:e.set(prop,'#'+ids[val[1:]])
                        elif 'url(#' in val:e.set(prop,re.sub(r'url\(#([^)]+)\)',lambda m:'url(#'+ids.get(m[1],m[1])+')',val))
                title=cap.split('.')[0];key=new
            pg.insert_text(((x+1)*U,(y+3.38)*U),letter,fontname='hebo',fontsize=9.8,color=(0,0,0))
            lab=E.SubElement(group,Q('text'),id='fig'+n+letter+'-panel-letter',x=str(U),y=str(3.38*U),attrib={'font-size':'9.8','font-family':'Arial','font-weight':'bold','fill':'#000000'});lab.text=letter
            info[letter]=dict(input_key=key,rect_mm=rect,title=title,source_panel=prev,new_panel=new,caption=cap);records.append([n,letter,prev or '',new or '',title,cap])
        doc.save(F/f'Figure {n}.pdf',garbage=4,deflate=True);doc.close()
        E.ElementTree(root).write(str(F/f'Figure {n}.svg'),encoding='utf-8',xml_declaration=True)
        (P/f'Figure {n} layout.json').write_text(json.dumps(info,indent=1),encoding='utf8')
    for d in docs.values():d.close()
    out=pd.DataFrame(records,columns=['figure','panel','previous_panel','new_panel','description','caption'])
    assert out.previous_panel[out.previous_panel!=''].nunique()==238 and len(out)==272
    out.to_csv(ED/'Final panel correspondence.tsv',sep='\t',index=False)
if __name__=='__main__':
    if '--stage' in sys.argv:stage()
    build()

