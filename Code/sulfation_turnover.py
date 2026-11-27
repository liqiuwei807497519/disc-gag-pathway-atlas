"""Conditional two-product turnover and ideal Donnan sensitivity, in normalized time."""
from pathlib import Path
import math
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq
from age_bridge import ROOT,SRC,OUT,source,write
def pressure_kpa(charges,salt=.15,temp=310.15):
    # 1 mol/L * R (J/mol/K) * K = 1 kPa
    return 8.314462618*temp*(np.sqrt(charges**2+4*salt**2)-2*salt)
def swelling(amount,weight=.6,cref=.2,salt=.15,stiffness=300):
    stock=1+weight*(amount-1)
    osm0=pressure_kpa(cref,salt)
    return brentq(lambda vol:pressure_kpa(cref*stock/vol,salt)-osm0-stiffness*(vol-1),1e-8,8)
def mix_half(f,h):
    return brentq(lambda tau:(1-f)*np.exp(-tau)+f*np.exp(-tau/h)-.5,0,1+math.log(2)*max(h,1))
def setup(baseline_ratio,h,en6,en4,supply,clamp,gamma=2):
    m60=baseline_ratio/(1+baseline_ratio);m40=1-m60;k4=1.;k6=1/h;J0=m40*k4+m60*k6
    p0=k6*m60/J0;p=en6*p0/(en6*p0+en4*(1-p0))
    if clamp:
        # x4+x6 is constrained by replacement of every degraded unit.
        A=np.array([[-p*k4,(1-p)*k6],[p*k4,-(1-p)*k6]])
        b=np.zeros(2);initial=np.array([m40,m60]);ratio=p*k4/((1-p)*k6);end=np.array([1/(1+ratio),ratio/(1+ratio)])
    else:
        # U is a normalized pool of available chains. U -> products competes for sites.
        J1=J0*supply;A=np.array([[-gamma,0.,0.],[(1-p)*gamma,-k4,0.],[p*gamma,0.,-k6]])
        b=np.array([J1,0.,0.]);initial=np.array([J0/gamma,m40,m60]);end=np.array([J1/gamma,J1*(1-p)/k4,J1*p/k6])
    return A,b,initial,end,p0,p
def trajectory(label,ratio,h,e6,e4,supply,clamp):
    A,b,x0,ss,p0,p=setup(ratio,h,e6,e4,supply,clamp)
    t=np.linspace(0,10,101);sol=solve_ivp(lambda _,x:A@x+b,(0,t[-1]),x0,t_eval=t,rtol=1e-10,atol=1e-12)
    assert sol.success
    aug=np.block([[A,b[:,None]],[np.zeros((1,len(x0)+1))]])
    chk=np.array([(expm(aug*t[i])@np.r_[x0,1])[:-1]for i in [0,1,10,50,100]])
    np.testing.assert_allclose(chk,sol.y.T[[0,1,10,50,100]],atol=3e-9);assert np.all(sol.y>=-1e-12)
    assert np.linalg.norm(A@ss+b)<1e-10
    if clamp:np.testing.assert_allclose(sol.y[-2:].sum(axis=0),1,atol=1e-10)
    rows=[]
    for tt,x in zip(t,sol.y.T):
        four,six=x[-2:];amount=four+six
        rows.append([label,h,tt,four,six,amount,six/four,six/four/ratio,pressure_kpa(.2*(1+.6*(amount-1))),swelling(amount)])
    four,six=ss[-2:];amount=four+six;f=six/amount
    return rows,[label,h,e6,e4,supply,clamp,p0,p,four/x0[-2],six/x0[-1],(six/four)/ratio,amount,mix_half(f,h),mix_half(f,h)/mix_half(x0[-1],h),.2*(1+.6*(amount-1)),pressure_kpa(.2*(1+.6*(amount-1))),swelling(amount)]
def run():
    rates=pd.read_csv(SRC/'Panel values/Figure 9g.tsv',sep='\t')
    h={'Equal loss':1.}
    for e,w in rates.groupby('enzyme'):
        z=w.set_index('substrate').efficiency;h[e]=z['CS-A']/z['CS-C']
    assert h['HYAL1']>8 and h['SPAM1']==12.5
    af=source('Gurr regional amounts').query("region=='AF' and level=='L2/3'").iloc[0];ratio=af.cs6_nmol_mg/af.cs4_nmol_mg
    fits=source('Acceptor fits');caps=[]
    for conc in [1,5,10,25,50]:
        for e,z in fits.groupby('enzyme'):
            z=z.set_index('state');v=z.apparent_Vmax*conc/(z.apparent_Km_uM+conc)
            caps.append([e,conc,v.phosphorylated,v.unphosphorylated,v.unphosphorylated/v.phosphorylated])
    cc=pd.DataFrame(caps,columns=['enzyme','acceptor_uM','rate_phosphorylated','rate_unmodified','relative_supply_if_sole_limiting_step'])
    write('Purified linker capacities',cc)
    regions=source('Gurr regional amounts');linked=[]
    for level,observations in regions.groupby('level',sort=False):
        tissue=observations.set_index('region')
        if tissue[['cs4_nmol_mg','cs6_nmol_mg']].isna().any().any():continue
        four=tissue.at['NP','cs4_nmol_mg']/tissue.at['AF','cs4_nmol_mg']
        six=tissue.at['NP','cs6_nmol_mg']/tissue.at['AF','cs6_nmol_mg']
        for anchor,hr in h.items():
            upstream=tissue.cs4_nmol_mg+tissue.cs6_nmol_mg/hr
            required=upstream.NP/upstream.AF
            assert min(four,six)-1e-12<=required<=max(four,six)+1e-12
            linked.append([level,anchor,hr,four,six,six/four,min(four,six),max(four,six),required,1/required])
    write('Human turnover feasibility',pd.DataFrame(linked,columns=['level','anchor','loss4_over_loss6','four_fold','six_fold','ratio_fold','input_lower_limit','input_upper_limit','required_relative_input_shared_rates','relative_common_loss_if_input_unchanged']))
    primary=[('Unperturbed',1.,1.,1.,False),('Pool clamped',.75,1.,1.,True),('Input unchanged',.75,1.,1.,False),('Input and 4S capacity ×1.5',.75,1.5,1.5,False)]
    for _,r in cc.query('acceptor_uM==50').iterrows():primary.append((r.enzyme+'-limited input',.75,1.,r.relative_supply_if_sole_limiting_step,False))
    rows=[];ends=[]
    for label,alpha,beta,s,clamp in primary:
        for name,hr in h.items():
            curve,end=trajectory(label,ratio,hr,alpha,beta,s,clamp);rows.extend(curve);ends.append(end)
    write('Turnover trajectories',pd.DataFrame(rows,columns=['scenario','loss4_over_loss6','dimensionless_time_k4t','four','six','pool','ratio','relative_ratio','fixed_water_ideal_pressure_kPa','equilibrium_relative_water']))
    labels=['scenario','loss4_over_loss6','factor_6','factor_4','relative_input','pool_clamped','baseline_flux6_fraction','perturbed_flux6_fraction','relative_four','relative_six','relative_ratio','relative_pool','mixture_half_time_k4t','relative_mixture_half_time','conditional_FCD_equiv_M','conditional_pressure_kPa','conditional_relative_water']
    ends=pd.DataFrame(ends,columns=labels);write('Turnover steady states',ends)
    out=[]
    for hratio in h.values():
        for r0 in [0.44,1.82,ratio]:
            for alpha in [.50,.75,1]:
                for beta in [1,1.25,1.5,2]:
                    for supply in [.75,1.,1.25,1.5,2]:
                        A,b,y,S,p0,p=setup(r0,hratio,alpha,beta,supply,False)
                        f4,f6=S[1:]/y[1:]
                        assert np.isclose(f6/f4,alpha/beta) and np.isclose(S[-1]/y[-1],supply*p/p0)
                        out.append([hratio,r0,alpha,beta,supply,p0/p,f4,f6,f6/f4,S[1:].sum(),f6>1+1e-8 and f6/f4<1-1e-8])
    write('Turnover parameter grid',pd.DataFrame(out,columns=['loss4_over_loss6','initial_ratio','factor_6','factor_4','supply','threshold_supply_for_increased_6S','relative_four','relative_six','relative_ratio','relative_pool','decoupled']))
    water=[]
    for name,grp in ends.groupby('scenario'):
        for _,row in grp.iterrows():
            for omega in [.25,.6,1.]:
                for baseline in [.1,.2,.3]:
                    for K in [100,300,900]:
                        stock=(1+omega*(row.relative_pool-1));volume=swelling(row.relative_pool,omega,baseline,.15,K)
                        assert abs(pressure_kpa(baseline*stock/volume)-pressure_kpa(baseline)-K*(volume-1))<1e-6
                        water.append([name,row.loss4_over_loss6,omega,baseline,K,baseline*stock,pressure_kpa(baseline*stock),volume])
    write('Conditional swelling grid',pd.DataFrame(water,columns=['scenario','loss4_over_loss6','charge_fraction_in_model','reference_FCD_M','restraint_kPa','fixed_water_FCD_M','fixed_water_pressure_kPa','relative_water_volume']))
    write('Human NP charge benchmarks',pd.DataFrame([['young disc',.28,.28],['old disc',.18,.24]],columns=['source_description','reported_FCD_lower_mequiv_per_g','reported_FCD_upper_mequiv_per_g']))
    # Sivan et al. published point estimates for A1, PMID 16537531; no isomer-specific time constants are inferred.
    write('Human aggrecan turnover',pd.DataFrame([['normal','NP',.059,12.,2.0],['normal','AF',.063,11.23,1.9],['degenerate','NP',.084,8.77,2.2],['degenerate','AF',.092,8.41,2.8]],columns=['tissue_status','region','reported_rate_per_year','reported_A1_half_life_years','reported_plus_minus_years']))
if __name__=='__main__':run()

