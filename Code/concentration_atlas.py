from atlas_ink import *
from population import country
from matplotlib.collections import LineCollection
def draw(p):
    f=fresh(p,'i',True);t0=country().sort_values('n2023',ascending=False,kind='stable');v=t0.n2023.to_numpy(float)
    assert len(v)==204 and np.all(v>0)
    # Source counts are in thousands. Angular width is one location, and radial distance measures log10(1+cases).
    counts=1000*v;z=np.log10(1+counts);az=np.pi/2-2*np.pi*(np.arange(204)+.5)/204
    r0=.40;scale=.57/z.max();radius=r0+scale*z;pts=np.stack([np.cos(az),np.sin(az)],axis=1)
    a=f.add_axes([.03,.145,.94,.81]);a.set(xlim=(-1.03,1.03),ylim=(-1.03,1.03),aspect='equal');a.axis('off')
    for total in [1e3,1e5,1e7]:
        rr=r0+scale*np.log10(1+total);a.add_patch(plt.Circle((0,0),rr,fill=False,ec='#CFDADC',lw=.43,ls=(0,(2,2))))
    a.add_collection(LineCollection(np.stack([pts*r0,pts*radius[:,None]],axis=1),colors=[HOT]*10+[OCEAN]*194,linewidths=.69))
    a.add_patch(plt.Circle((0,0),r0-.022,fill=False,ec='#D9E2E1',lw=.55))
    top=100*v[:10].sum()/v.sum();a.text(0,.035,f'{top:.1f}%',color=HOT,weight='bold',fontsize=13.8,ha='center',va='center');a.text(0,-.145,'10 of 204',fontsize=6.2,ha='center',color=INKBLUE)
    f.text(.5,.062,'One spoke per location',ha='center',fontsize=5.75);f.text(.5,.020,'Rings: 10³, 10⁵ and 10⁷ cases',ha='center',fontsize=5.65,color=G)
    save('1i ranked caseload spokes',pd.DataFrame({'cases':counts,'rank':np.arange(1,205),'spoke_log10_1_plus_cases':z,'share_pct':100*v/v.sum()},index=t0.index))

