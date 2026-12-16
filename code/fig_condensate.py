import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
plt.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'dejavuserif',
                     'axes.linewidth':0.7,'lines.linewidth':1.3,'figure.dpi':160})
Ms=1.0
def Mf(e,r): return 0.5*Ms*(1+np.tanh(r*e))
def Mp(e,r): return 0.5*Ms*r/np.cosh(r*e)**2
def Mpp(e,r): return -Ms*r**2*np.tanh(r*e)/np.cosh(r*e)**2
def b2(k,r):
    w=np.hypot(k,Ms)
    return (np.cosh(np.pi*Ms/r)-np.cosh(np.pi*(w-k)/r))/(2*np.sinh(np.pi*k/r)*np.sinh(np.pi*w/r))

rho=2.0; eta0=-12.0/rho; etas=np.linspace(eta0,12.0,1500)
ks=np.concatenate([np.linspace(1e-3,3,320),np.linspace(3.01,80,520)])
full=np.zeros((len(ks),len(etas))); raw=np.zeros_like(full)
for i,k in enumerate(ks):
    w0=np.hypot(k,Mf(eta0,rho))
    y0=[Mf(eta0,rho)/w0,k/(2*w0),-k*Mp(eta0,rho)/(4*w0**3)]
    s=solve_ivp(lambda e,y:[-4*k*y[2],2*Mf(e,rho)*y[2],k*y[0]-2*Mf(e,rho)*y[1]],
                [eta0,etas[-1]],y0,t_eval=etas,rtol=1e-10,atol=1e-12)
    m=Mf(etas,rho); w=np.hypot(k,m)
    Dad=m/w-k**2*Mpp(etas,rho)/(4*w**5)+5*k**2*m*Mp(etas,rho)**2/(8*w**7)
    full[i]=k**2*(s.y[0]-Dad); raw[i]=k**2*(s.y[0]-m/w)
def I(arr,kmax):
    j=ks<=kmax; return -np.trapezoid(arr[j],ks[j],axis=0)/np.pi**2
cond=I(full,80); r20=I(raw,20); r80=I(raw,80)
late=2*Ms/np.pi**2*quad(lambda k:k**2*b2(k,rho)/np.hypot(k,Ms),0,150,limit=500)[0]
print('cutoff dependence of full subtraction:',I(full,20)[-200:].mean(),I(full,80)[-200:].mean())
print('cutoff dependence of zeroth-order at eta_c:',r20[np.argmin(abs(etas-0.0))],r80[np.argmin(abs(etas-0.0))])

fig,ax=plt.subplots(figsize=(3.4,2.65))
ax.plot(etas,r20,color='#c1121f',lw=0.85,alpha=.8,ls='-',label=r'0th order only, $k_{\rm max}=20M_\star$')
ax.plot(etas,r80,color='#f08c00',lw=0.85,alpha=.9,ls='-',label=r'0th order only, $k_{\rm max}=80M_\star$')
ax.plot(etas,cond,color='#0f766e',lw=1.5,label=r'full 2nd-order subtraction')
ax.axhline(late,ls='--',c='0.35',lw=0.9)
ax.plot(etas,0.05*Mf(etas,rho),ls=':',c='0.5',lw=1.0,label=r'$M_{\rm eff}(\eta)$ (scaled)')
ax.text(6.6,late+0.008,rf'$\to {late:.4f}\,M_\star^3$',fontsize=7,color='0.3')
ax.set_xlabel(r'$\eta-\eta_c$   $[M_\star^{-1}]$')
ax.set_ylabel(r'$a^3\langle\bar\Psi\Psi\rangle\ \ [M_\star^{3}]$')
ax.set_xlim(-3,12); ax.legend(frameon=False,fontsize=6.2,loc='lower right')
fig.tight_layout(); fig.savefig('fig_condensate.pdf')
