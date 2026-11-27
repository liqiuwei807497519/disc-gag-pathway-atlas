"""Allocate physical millimetres to the focal panel without changing reading order."""
import numpy as np
from panel_sequence import letter_map
def resize(n,height,boxes):
    if n in (4,5,6,7):
        from compact_layout import native
        return native(n,boxes)
    hero={1:'e',2:'e',3:'d',4:'d',5:'c',6:'b',7:'d',8:'a','S1':'c','S2':'d','S3':'a','S4':'a','S5':'c','S6':'a','S7':'c','S8':'g','S9':'a'}.get(n)
    if not hero:return height,boxes
    keys=letter_map(n,boxes);key=next(k for k,v in keys.items() if v==hero)
    x,y,w,h=boxes[key]
    # A moderately taller print canvas preserves the information in neighbouring microplots.
    final=height+15
    target_w=max(w,min(w+16,139))
    target_h=.305*180*(final+(44 if n in ['S1','S2','S7','S9'] else 37))/target_w
    if n==8:
        final=height+25;target_w=108;target_h=120
    def map_axis(q,lo,sz,newsize,oldtotal,newtotal):
        factor=(newtotal-newsize)/(oldtotal-sz)
        if q<=lo:return q*factor
        if q>=lo+sz:return lo*factor+newsize+(q-lo-sz)*factor
        return lo*factor+(q-lo)*newsize/sz
    out={}
    for k,(xx,yy,ww,hh) in boxes.items():
        xx1,xx2=(map_axis(t,x,w,target_w,180,180) for t in (xx,xx+ww))
        yy1,yy2=(map_axis(t,y,h,target_h,height,final) for t in (yy,yy+hh))
        out[k]=(xx1,yy1,xx2-xx1,yy2-yy1)
    assert letter_map(n,out)==keys
    return final,out

