"""Resolve stable calculation keys into published letters by physical reading order."""
import re
from string import ascii_lowercase
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]

def row(y,h,items):
    x=0
    for key,width in items:
        yield key,(x,y,width,h)
        x+=width
    assert x==180
def layout(specs,names):
    def rows(entries):
        boxes={};y=0
        for height,items in entries:
            boxes.update(row(y,height,items));y+=height
        assert len(boxes)==14
        return y,boxes
    specs[3]=rows([(32,[('k',102),('f',78)]),(81,[('a',67),('c',113)]),(47,[('b',48),('d',48),('e',46),('i',38)]),
                   (40,[('m',65),('n',54),('g',61)]),(48,[('h',78),('j',55),('l',47)])])
    # Chemistry begins with the physical sites, then regional measurements and independent disc assays.
    specs[6]=(248,dict(a=(0,0,180,29),d=(0,29,102,87),b=(102,29,78,43),c=(102,72,78,44),
        j=(0,116,68,40),f=(68,116,63,40),g=(131,116,49,40),
        n=(0,156,85,40),l=(85,156,47,40),h=(132,156,48,40),
        i=(0,196,45,52),e=(45,196,45,52),k=(90,196,49,52),m=(139,196,41,52)))
    specs[7]=(253,dict(a=(0,0,61,40),b=(61,0,58,40),g=(119,0,61,40),
        c=(0,40,126,97),d=(126,40,54,47),l=(126,87,54,50),
        h=(0,137,85,41),n=(85,137,95,41),e=(0,178,54,38),f=(54,178,54,38),m=(108,178,72,38),
        i=(0,216,65,37),j=(65,216,61,37),k=(126,216,54,37)))
    specs[8]=(252,dict(b=(0,0,84,76),a=(84,0,96,76),k=(0,76,103,45),c=(103,76,77,45),
        j=(0,121,82,43),m=(82,121,58,43),f=(140,121,40,43),
        e=(0,164,66,39),g=(66,164,53,39),h=(119,164,61,39),
        d=(0,203,61,49),i=(61,203,47,49),n=(108,203,38,49),l=(146,203,34,49)))
    updates={3:{'k':'Clinical dorsalgia and disc-disorder associations'},
             6:{'d':'Paired product amounts and the positional ratio','j':'Regional 6S to 4S ratios across eight paired levels',
                'k':'Seven anatomical regions in published glycan score space','m':'Glycan class coefficients in the regional components'},
             7:{'c':'Quantified products and class totals by CHO genotype'},
             8:{'k':'Focal protein effects across the six rat preparations','n':'Leading-edge proteins on the ranked proteome'}}
    for n,items in updates.items():
        for k,v in items.items():names[n][ord(k)-97]=v

def letter_map(n,boxes=None):
    if boxes is None:
        from design import SPECS
        if isinstance(n,str) and n.startswith('S'):
            import support_design
        else:n=int(n)
        boxes=SPECS[n][1]
    order=sorted(boxes,key=lambda k:(round(boxes[k][1],4),round(boxes[k][0],4)))
    return dict(zip(order,ascii_lowercase))
def refs(s):
    # Rewrite only citations to our manuscript; the original published Table/Fig. links retain their source numbers.
    pattern=r'(?P<sup>Supplementary )?(?:Fig\.|Figure)\s+(?P<num>S?\d+)(?P<keys>[a-n](?:[–-][a-n])?(?:,\s*[a-n](?![A-Za-z])(?:[–-][a-n])?)*)(?![A-Za-z])'
    def change(m):
        n=m['num'];sup=bool(m['sup']) or n.startswith('S');n=n.lstrip('S');ident='S'+n if sup else int(n)
        keys=expand(m['keys']);mapping=letter_map(ident)
        if not all(k in mapping for k in keys):raise ValueError(m[0])
        return ('Supplementary Fig. S' if sup else 'Fig. ')+n+compact([mapping[k] for k in keys])
    s=re.sub(pattern,change,s)
    return re.sub(r'Supplementary (?:Fig\.|Figure) (?!S)([1-7])(?!\w)',r'Supplementary Fig. S\1',s)
def expand(s):
    keys=[]
    for part in s.replace(' ','').replace('–','-').split(','):
        if '-' in part:
            a,b=part.split('-');keys.extend(ascii_lowercase[ascii_lowercase.index(a):ascii_lowercase.index(b)+1])
        else:keys.append(part)
    return keys
def compact(keys):
    out=[]
    for k in sorted(set(keys)):
        if out and ord(out[-1][-1])+1==ord(k):out[-1]+=k
        else:out.append(k)
    return ','.join(z[0]+'–'+z[-1] if len(z)>2 else ','.join(z)for z in out)
def reorder_caption(n,text):
    keys=letter_map(n);hits=list(re.finditer(r'(?:^|(?<=\. ))([a-n](?:[,–][a-n])*)[,] ',text));blocks=[]
    assert hits and hits[0].start()==0,(n,text[:80])
    for i,h in enumerate(hits):
        desc=text[h.end():hits[i+1].start() if i+1<len(hits)else len(text)].strip()
        members=sorted(keys[k]for k in expand(h[1]))
        # Split discontiguous shared letter entries so that the whole legend follows the page.
        if len(members)>1 and max(map(ord,members))-min(map(ord,members))+1!=len(members):
            raise ValueError((n,members,desc))
        # References to sibling panels within the same caption also follow the new letters.
        def here(m):
            word=m[1];return word+compact([keys[k]for k in expand(m[2])])
        desc=re.sub(r'(same colour scale as |[Pp]anel |keyed in |[Pp]oints in |lines in |matrix in |In )([a-n](?:,[a-n])*)(?=[,. ])',here,desc)
        blocks.append((members[0],compact(members)+', '+desc))
    assert sorted(k for h in hits for k in expand(h[1]))==sorted(keys)
    return ' '.join(x[1] for x in sorted(blocks))

