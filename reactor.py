import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
import matplotlib.pyplot as plt
from pathlib import Path
FA0, CA0, R = 146.7, 9.3, 8.314

def temperature(x, t0=330): return t0+6900*x/(141+161/9)
def equilibrium(x,t0=330):
    return 3.03*np.exp(6900/R*(1/temperature(x,t0)-1/333.15))
def rate(x,t0=330):
    t=temperature(x,t0)
    return CA0*31.1*np.exp(65700/R*(1/360-1/t))*(1-x-x/equilibrium(x,t0))
def limit(t0=330): return brentq(lambda x:rate(x,t0),0,1)
def pfr(x,t0=330):
    if not 0<=x<limit(t0): raise ValueError('Conversion outside feasible range')
    return quad(lambda z:FA0/rate(z,t0),0,x)[0]
def cstr(x,t0=330):
    if not 0<=x<limit(t0): raise ValueError('Conversion outside feasible range')
    return FA0*x/rate(x,t0)

def main():
    v=pfr(.7); opt=minimize_scalar(lambda x:-rate(x),bounds=(0,.7),method='bounded').x
    combined=cstr(opt)+v-pfr(opt)
    print(f'PFR: {v:.6f} m3; CSTR: {cstr(.4):.6f} m3; equilibrium: {limit():.6f}; switch: {opt:.6f}; combined: {combined:.6f} m3')
    sol=solve_ivp(lambda v,y:[rate(y[0])/FA0],(0,v),[0],t_eval=np.linspace(0,v,300),rtol=1e-10,atol=1e-12)
    x=sol.y[0]; k=equilibrium(x); xe=k/(1+k)
    assert abs(x[-1]-.7)<1e-8
    assert np.all(x<xe) and np.all(rate(x)>0)
    assert combined<v
    out=Path(__file__).parent/'results'; out.mkdir(exist_ok=True)
    np.savetxt(out/'profiles.csv',np.column_stack([sol.t,x,xe,temperature(x),rate(x)]),delimiter=',',header='V_m3,X,Xe,T_K,rate_kmol_m3_h',comments='')
    for name,axis,curves,xlabel,ylabel in [('conversion',sol.t,[(x,'X'),(xe,'Xe')],'Volume (m³)','Conversion'),('temperature',sol.t,[(temperature(x),'T')],'Volume (m³)','Temperature (K)'),('rate',sol.t,[(rate(x),'Net rate')],'Volume (m³)','Rate (kmol/m³/h)'),('levenspiel',x,[(FA0/rate(x),'FA0/rate')],'Conversion','Levenspiel ordinate (m³)')]:
        plt.figure(figsize=(7,4))
        for y,label in curves: plt.plot(axis,y,label=label)
        plt.xlabel(xlabel); plt.ylabel(ylabel); plt.legend(); plt.grid(alpha=.25); plt.tight_layout(); plt.savefig(out/(name+'.png'),dpi=160); plt.close()
    with open(out/'sensitivity.csv','w') as f:
        f.write('T0_K,equilibrium_conversion,PFR_m3_at_70_percent\n')
        for t in range(310,361,5):
            e=limit(t); f.write(f'{t},{e:.8f},{pfr(.7,t) if e>.7 else "infeasible"}\n')
if __name__=='__main__': main()
