"""Independent time-marching Fourier pseudospectral reference for adaptive Electrogowdy."""
import json,time
import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.chebyshev import chebval,chebder
from pathlib import Path
p=Path(__file__).parent; a=json.loads((p/'adaptive.json').read_text()); n=128;z=np.arange(n)*2*np.pi/n;k=np.fft.fftfreq(n,1/n)
def dx(u,order=1):return np.fft.ifft((1j*k)**order*np.fft.fft(u)).real
def fun(t,Y):
    p,q,v,w,l=Y.reshape(5,n);px=dx(p);qx=dx(q);e=np.exp(2*p)
    return np.array([v,w,dx(p,2)-v/t+e*(w*w-qx*qx),dx(q,2)-w/t-2*(v*w-px*qx),t*(v*v+px*px+e*(w*w+qx*qx))]).ravel()
q=a['amp']*sum(w*np.cos((j+1)*z) for j,w in enumerate([1,.36,.18]));Y=np.array([z*0,q,z*0,z*0,z*0]).ravel();t=time.perf_counter();ref=solve_ivp(fun,(1,a['end']),Y,method='DOP853',rtol=2e-11,atol=2e-12,dense_output=True,max_step=.025);sec=time.perf_counter()-t
errs={k:0. for k in ['p','q','l','pt','qt']};
for t in np.linspace(1,a['end'],51):
    s=next(s for s in a['slabs'] if t<=s['end']+1e-12);x=1-2*(t-s['t0'])/(s['end']-s['t0']);C=np.cos(np.arange(s['K']+1)[:,None]*z);y=ref.sol(t).reshape(5,n)
    for key,i,d in [('p',0,0),('q',1,0),('l',4,0),('pt',2,1),('qt',3,1)]:
        b=np.array(s[key[0]]);val=(chebval(x,b.T) if not d else chebval(x,chebder(b,axis=1).T)*(-2/(s['end']-s['t0'])))@C;errs[key]=max(errs[key],float(np.max(abs(val-y[i]))))
a['reference']={'method':'DOP853 Fourier pseudospectral, 128 nodes','seconds':sec,'nfev':ref.nfev,'steps':len(ref.t)-1,'maxAbsoluteDifferences':errs,'events':51*n};(p/'adaptive.json').write_text(json.dumps(a,separators=(',',':')));print(a['reference']);assert ref.success and max(errs.values())<3e-6
