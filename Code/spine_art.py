from studio import *
from math import cos,sin,radians
from fontTools.pens.basePen import BasePen
from fontTools.svgLib.path import parse_path
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
class Contours(BasePen):
    def __init__(self):super().__init__(None);self.v=[];self.codes=[];self.start=None
    def _moveTo(self,p):self.start=p;self.v.append(p);self.codes.append(MPath.MOVETO)
    def _lineTo(self,p):self.v.append(p);self.codes.append(MPath.LINETO)
    def _curveToOne(self,a,b,c):self.v.extend([a,b,c]);self.codes.extend([MPath.CURVE4]*3)
    def _qCurveToOne(self,a,b):self.v.extend([a,b]);self.codes.extend([MPath.CURVE3]*2)
    def _closePath(self):self.v.append(self.start);self.codes.append(MPath.CLOSEPOLY)
    def _endPath(self):pass
    def path(self):return MPath(np.asarray(self.v,float),self.codes)
def local_affine(value):
    mat=np.eye(3)
    for fn,params in re.findall(r'([a-zA-Z]+)\(([^)]*)\)',value):
        v=[float(s) for s in re.findall(r'[-+]?(?:\d*\.\d+|\d+\.?)(?:[eE][-+]?\d+)?',params)]
        M=np.eye(3)
        if fn=='translate':M[0,2]=v[0];M[1,2]=v[1]if len(v)>1 else 0.
        elif fn=='scale':M[0,0]=v[0];M[1,1]=v[1]if len(v)>1 else v[0]
        elif fn=='rotate':
            th=radians(v[0]);M[:2,:2]=[[cos(th),-sin(th)],[sin(th),cos(th)]]
            if len(v)==3:
                center=np.array(v[1:]);M[:2,2]=center-M[:2,:2]@center
        elif fn=='matrix':M=np.array([[v[0],v[2],v[4]],[v[1],v[3],v[5]],[0,0,1]])
        else:raise ValueError(fn)
        mat=mat@M
    return mat
def atrans(path,m):
    xy=path.vertices@m[:2,:2].T+m[:2,2]
    return MPath(xy,path.codes)

def spine(ax):
    root=ET.parse(str(SRC/'Lumbar spine.svg'))
    for group in root.xpath('//*[local-name()="g"]'):
        transform=local_affine(group.get('transform',''))
        for node in group.xpath('./*[local-name()="path"]'):
            pen=Contours();parse_path(node.get('d'),pen)
            path=atrans(pen.path(), transform)
            ax.add_patch(PathPatch(path,fc=node.get('fill','none'),ec=node.get('stroke','none'),lw=.33,joinstyle='round'))
    ax.set(xlim=(0,270),ylim=(584,0),aspect='equal');ax.axis('off')

from matplotlib import colors
from matplotlib.transforms import Bbox
@lru_cache(maxsize=None)
def component(name):
    xml=ET.parse(str(SRC/name));grad={}
    for element in xml.xpath('//*[local-name()="linearGradient" or local-name()="radialGradient"]'):
        stops=[]
        for s in element.xpath('./*[local-name()="stop"]'):
            v=s.get('offset','0');o=float(v.rstrip('%'))/(100 if '%'in v else 1)
            col=s.get('stop-color')or'#A3B5B9';stops.append((o,col))
        if stops:grad[element.get('id')]=min(stops,key=lambda row:abs(row[0]-.51))[1]
    def fill(v):
        match=re.fullmatch(r'url\(#([^)]*)\)',v)
        return grad[match[1]] if match else v
    result=[]
    def visit(node,parent,attrs):
        tag=ET.QName(node).localname
        if tag in {'defs','title','desc','metadata','clipPath'}:return
        M=parent@local_affine(node.get('transform',''))
        prop=dict(attrs)
        for k in ['fill','stroke','stroke-width','fill-opacity','stroke-opacity']:
            if node.get(k) is not None:prop[k]=node.get(k)
        if tag in ['g','svg']:
            for child in node:
                if isinstance(child.tag,str): visit(child,M,prop)
            return
        if tag=='path':
            pp=Contours();parse_path(node.get('d'),pp);ph=pp.path()
        elif tag in ('ellipse','circle'):
            u=MPath.unit_circle();a=float(node.get('rx',node.get('r','0')));b=float(node.get('ry',node.get('r','0')))
            ph=MPath(u.vertices*np.array([a,b])+np.array([float(node.get('cx','0')),float(node.get('cy','0'))]),u.codes)
        else:raise ValueError((name,tag))
        face=fill(prop.get('fill','black'));edge=fill(prop.get('stroke','none'))
        if face!='none':face=colors.to_rgba(face,float(prop.get('fill-opacity','1')))
        if edge!='none':edge=colors.to_rgba(edge,float(prop.get('stroke-opacity','1')))
        result.append((atrans(ph,M),face,edge,float(prop.get('stroke-width','1'))*np.linalg.norm(M[:2,0])))
    visit(xml.getroot(),np.eye(3),{})
    bounds=Bbox.union([el[0].get_extents()for el in result])
    return result,bounds

def draw_asset(ax,name):
    shapes,bbox=component(name)
    for path,fc,ec,lw in shapes:
        ax.add_patch(PathPatch(path,fc=fc,ec=ec,lw=max(.18,lw*.145),joinstyle='round'))
    ax.set(xlim=(bbox.x0,bbox.x1),ylim=(bbox.y1,bbox.y0),aspect='equal');ax.axis('off')
