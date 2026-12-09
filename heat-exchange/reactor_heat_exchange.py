import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, solve_bvp, quad
from scipy.optimize import brentq, minimize_scalar
F,Cp,Cc,H,U=14.67,159,500*28,34500,5000
v=np.linspace(0,5,2001)
def kinetics(x,t):
    k=31.1*np.exp(7906*(t-360)/(t*360))
    K=3.03*np.exp(-H/8.314*(t-333)/(t*333))
    return K/(1+K),1.86*k*(1-(1+1/K)*x)
def rhs(v,y,mode):
    x,t,a=y
    r=kinetics(x,t)[1]
    q=(0 if mode=='adiabatic' else U)*(t-a)
    sign={'co':1,'counter':-1,'constant':0,'adiabatic':0}[mode]
    return np.array([r/F,(H*r-q)/(F*Cp),sign*q/Cc])
def iv(mode,a=315):
    s=solve_ivp(lambda v,y:rhs(v,y,mode),(0,5),[0,305,a],method='Radau',rtol=1e-10,atol=1e-12,dense_output=True)
    assert s.success
    return s
sols={m:iv(m) for m in ['co','constant','adiabatic']}
shot=iv('counter',340.3)
grid=np.linspace(0,5,201)
bvp=solve_bvp(lambda v,y:rhs(v,y,'counter'),lambda ya,yb:np.array([ya[0],ya[1]-305,yb[2]-315]),grid,shot.sol(grid),tol=1e-8,max_nodes=30000)
assert bvp.success
sols['counter']=bvp
refs={'co':[.7185996,336.7102,335.6949],'constant':[.7632038,317.4737,315],'adiabatic':[.3651629,384.2335,315],'counter':[.762033,318.359,314.9774]}
for mode,ref in refs.items():
    np.testing.assert_allclose((shot if mode=='counter' else sols[mode]).sol(5),ref,rtol=1e-5,atol=1e-6)
assert abs(bvp.sol(5)[2]-315)<1e-8
rows=[]; frames=[]
for mode,s in sols.items():
    x,t,a=s.sol(v); xe,r=kinetics(x,t)
    j=np.argmax(t); peakv=v[j]; peak=t[j]
    if 0<j<len(v)-1 and mode!='adiabatic':
        opt=minimize_scalar(lambda z:-s.sol(z)[1],bounds=(v[j-1],v[j+1]),method='bounded')
        peakv=opt.x; peak=-opt.fun
    idx=np.flatnonzero(t>=325)
    cross=brentq(lambda z:s.sol(z)[1]-325,v[idx[0]-1],v[idx[0]]) if len(idx) else np.nan
    duty=quad(lambda z:U*(s.sol(z)[1]-315),0,5)[0] if mode=='constant' else (0 if mode=='adiabatic' else (1 if mode=='co' else -1)*Cc*(a[-1]-a[0]))
    residual=F*Cp*(t[-1]-305)+duty-F*H*x[-1]
    assert abs(residual)/max(F*H*x[-1],1)<1e-7
    rows.append(dict(mode=mode,X=x[-1],Xe=xe[-1],T_out=t[-1],T_max=peak,V_peak=peakv,V_first_325=cross,energy_residual_kJ_h=residual))
    frames.append(pd.DataFrame(dict(mode=mode,V=v,X=x,Xe=xe,T=t,Ta=a,rate=r)))
    for name,curves,label in [('conversion',[(x,'X'),(xe,'Xe')],'Conversion'),('temperature',[(t,'T'),(a,'Ta (inactive if adiabatic)')],'Temperature (K)'),('rate',[(r,'Net rate')],'Rate (kmol/m³/h)')]:
        plt.figure(figsize=(8,4))
        for y,l in curves: plt.plot(v,y,label=l)
        if name=='temperature': plt.axhline(325,ls='--',label='Limit')
        plt.xlabel('Volume per reactor (m³)'); plt.ylabel(label); plt.legend(); plt.grid(alpha=.25); plt.tight_layout(); plt.savefig(mode+'_'+name+'.png'); plt.show()
summary=pd.DataFrame(rows)
print(summary.to_string(index=False))
summary.to_csv('reactor_summary.csv',index=False)
pd.concat(frames,ignore_index=True).to_csv('reactor_profiles.csv',index=False)
