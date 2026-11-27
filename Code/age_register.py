"""Shared age coordinates. One final age axis applies to the whole vertical series."""
from studio import *
from details import fresh,value
from population import age,select
def tracks(p):
    num=p.n;keys=['f','g','k']if num==1 else ['f','g','k','l']
    for index,key in enumerate(keys):
        f=fresh(p,key,True)
        last=index==len(keys)-1
        if key=='k':
            off=.30 if last else .14;high=.57 if last else .73
        else:
            off=.33 if last else .12;high=.57 if last else .76
        a=f.add_axes([.18,off,.68,high]);a.set_xlim(2.5,97.5)
        a.set_xticks([5,25,45,65,85,95]);a.tick_params(axis='x',labelbottom=last,length=2 if last else 0,pad=.5)
        if last:a.set_xlabel('Age group start (years)',fontsize=6.3,labelpad=.8)
        if not last:a.spines['bottom'].set_visible(False)
        a.tick_params(axis='y',labelsize=5.7,pad=.6)
        if key=='k':
            m=value(num,key);v=m.to_numpy(float)
            lo,hi=(1.,2.)if num==1 else (-max(abs(v.min()),abs(v.max())),max(abs(v.min()),abs(v.max())))
            palette=SEQ if num==1 else DIV
            im=a.imshow(v,extent=(2.5,97.5,4.5,-.5),aspect='auto',interpolation='nearest',vmin=lo,vmax=hi,cmap=palette)
            a.set(yticks=range(5),yticklabels=['Low','Low-mid','Middle','High-mid','High']);a.set_ylabel('SDI',fontsize=6.1,labelpad=.6);a.spines[:].set_visible(False);a.tick_params(length=0)
            cb=f.colorbar(im,cax=f.add_axes([.885,off+.035,.013,high*.80]),orientation='vertical',ticks=[lo,hi]if num==1 else [lo,0,hi]);cb.ax.tick_params(labelsize=5.45,pad=.3,length=.8);cb.set_label('F/M'if num==1 else 'Δ DALY rate (%)',fontsize=5.7,labelpad=.3);continue
        for u in [25,45,65,85]:a.axvline(u,c='#D4E0E1',lw=.35,ls=(0,(2,2)),zorder=-2)
        if (num,key)in [(1,'f'),(2,'g')]:
            for sex,color,mk in [('Female',R,'o'),('Both',INK,None),('Male',B,'D')]:
                v=age(sex);y=v.r2023/1000 if num==1 else v.r_relative_change_pct
                if num==1:a.fill_between(v.index,v.r2023_lo/1000,v.r2023_hi/1000,fc=color,alpha=.09,lw=0)
                a.plot(v.index,y,color=color,lw=1.1,ls='--'if sex=='Male'else'-')
            a.set_ylabel('Prevalence\n(10³ / 100,000)'if num==1 else 'Prevalence\nchange (%)',fontsize=5.95)
            for j,(s,c)in enumerate([('Female',R),('Both',INK),('Male',B)]):f.text(.885,.73-j*.19,s,fontsize=5.75,color=c)
        elif (num,key)==(1,'g'):
            d=value(1,'g');a.stackplot(d.index,d.Male,d.Female,colors=[B,R],alpha=.83)
            peak=age('Both').n2023.idxmax()
            a.axvline(peak,c=INK,ls=':',lw=.7);a.annotate('50–54 y',(peak,d.loc[peak].sum()),xytext=(-4,0),textcoords='offset points',ha='right',fontsize=5.85)
            a.set_ylabel('Prevalent cases\n(millions)',fontsize=5.95)
            f.text(.885,.65,'Female',color=R,fontsize=5.75);f.text(.885,.39,'Male',color=B,fontsize=5.75)
        elif key=='f':
            d=value(2,'f').iloc[:,0];a.fill_between(d.index,0,d,color='#A5D4CB');a.plot(d.index,d,color=C,lw=.85);a.scatter(d.index,d,c=C,s=6,lw=0)
            a.scatter(d.idxmax(),d.max(),marker='D',c=R,s=15,zorder=4);f.text(.878,.58,f'{int(d.idxmax())}–{int(d.idxmax()+4)} y',color=R,fontsize=5.65)
            a.set_ylabel('Share of net\ngrowth (%)',fontsize=5.95)
        else:
            d=value(2,'l');a.fill_between(d.index,d.iloc[:,0],d.iloc[:,1],color=R,alpha=.12)
            for j,c,ls in [(0,G,'--'),(1,R,'-')]:a.plot(d.index,d.iloc[:,j],c=c,ls=ls)
            a.set_ylabel('Female share\nof cases (%)',fontsize=5.95);f.text(.885,.63,'1990',fontsize=5.7,color=G);f.text(.885,.40,'2023',fontsize=5.7,color=R)
        a.yaxis.set_major_locator(MaxNLocator(nbins=3));a.margins(x=0,y=.11)

