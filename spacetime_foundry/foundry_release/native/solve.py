"""Native TT solution of time-symmetric electrovac Hamiltonian constraint.
Sine pseudospectral Dirichlet cube. Unknown and nonlinear residual remain TT.
Dense reference is a separate benchmark, not part of native solve."""
import numpy as np, time, json, argparse
from pathlib import Path
from scipy.fft import dstn
from scipy.special import roots_legendre
from tt import TT
DEFAULT=[{'center':[-.22,.08,.13],'width':[.52,.43,.48],'vector':[.25,-.8,.35]},{'center':[.30,-.19,-.11],'width':[.41,.55,.38],'vector':[.64,.17,-.46]}]
def sumtt(t,tol):
    out=t[0]
    for a in t[1:]:out=out.add(a).round(tol)
    return out
def source(n,L,amp,lobes):
    x=-L+2*L*np.arange(1,n+1)/(n+1);terms=[[],[],[]]
    for l in lobes:
        w=np.asarray(l['width']);v=np.asarray(l['vector'])*amp;c=np.asarray(l['center']);
        if w.shape!=(3,) or c.shape!=(3,) or v.shape!=(3,) or np.any(w<=0) or not np.all(np.isfinite([*w,*v,*c])):raise ValueError('invalid lobe')
        f=[np.exp(-((x-c[i])/w[i])**2) for i in range(3)];d=[-2*(x-c[i])/w[i]**2*f[i] for i in range(3)]
        for i in range(3):
            j,k=(i+1)%3,(i+2)%3
            for ax,coef in [(j,v[k]),(k,-v[j])]:
                z=f.copy();z[ax]=d[ax];terms[i].append(TT.sep(*z).scale(coef))
    B=[sumtt(t,1e-13) for t in terms];return sumtt([b.mul(b) for b in B],1e-13).scale(.25)
def kernel(n,L,tol):
    lam=(np.pi*np.arange(1,n+1)/(2*L))**2;lo=3*lam[0];hi=3*lam[-1]
    a=np.log(tol/(20*hi));b=np.log(-np.log(tol/20)/lo);x,w=roots_legendre(120);z=(b+a)/2+(b-a)*x/2;t=np.exp(z);weight=w*(b-a)/2*t
    E=np.exp(-lam[:,None]*t[None,:]);K=TT.cp([E,E,E],weight).round(tol*.03)
    rng=np.random.default_rng(17);idx=np.vstack([rng.integers(0,n,(3000,3)),[0,0,0],[n-1]*3]);I=np.eye(n);val=K.values(*[I[idx[:,i]] for i in range(3)]);err=np.max(abs(val*lam[idx].sum(1)-1))
    return K,err,lam

def native(n=31,L=2,amp=.22,tol=1e-8,lobes=DEFAULT,maxiter=40):
    begin=time.perf_counter();Q=source(n,L,amp,lobes);K,kerr,lam=kernel(n,L,tol*.1);S=np.sqrt(2/(n+1))*np.sin(np.pi*np.outer(np.arange(1,n+1),np.arange(1,n+1))/(n+1));ones=TT.sep(*[np.ones(n)]*3);u=ones.scale(0);history=[]
    def poisson(f):
        for i in range(3):f=f.mode(S,i)
        f=f.mul(K).round(tol*.05)
        for i in range(3):f=f.mode(S,i)
        return f
    def inv3(u):
        # Conservative entrywise bound, used for a convergent binomial series.
        bound=float(np.max(np.abs(u.c[0])@np.max(np.abs(u.c[1]),axis=1)@np.max(np.abs(u.c[2]),axis=1)))
        if bound>=.8:raise ValueError(f'binomial bound {bound:g} outside supported regime')
        out=ones;term=ones;coef=1.;k=0
        while True:
            k+=1;coef*=-(k+2)/k;term=term.mul(u).round(tol*.015);out=out.add(term.scale(coef)).round(tol*.015)
            if abs(coef)*bound**k<tol*.01 or k>=80:break
        return out,bound,k
    for i in range(maxiter):
        inv,bound,degree=inv3(u);rhs=Q.mul(inv).round(tol*.05);v=poisson(rhs);err=v.add(u.scale(-1)).round(tol*.005).norm()/max(v.norm(),1e-100);u=v;history.append({'iteration':i+1,'relativeUpdate':err,'ranks':u.ranks,'coefficients':u.size,'binomialDegree':degree,'bound':bound})
        if err<tol:break
    if err>=tol:raise RuntimeError('native iteration did not converge')
    spec=u
    for i in range(3):spec=spec.mode(S,i)
    lap=sumtt([spec.mode(np.diag(lam),i) for i in range(3)],tol*.01);rr=Q.mul(inv3(u)[0]).round(tol*.05)
    for i in range(3):rr=rr.mode(S,i)
    residual=lap.add(rr.scale(-1)).round(tol*.001).norm()/max(rr.norm(),1e-100)
    seconds=time.perf_counter()-begin
    return dict(n=n,L=L,amp=amp,tol=tol,lobes=lobes,history=history,seconds=seconds,coefficients=spec.size,ranks=spec.ranks,denseCount=n**3,relativeResidual=residual,kernelSampleError=kerr,cores=[c.tolist() for c in spec.c]),u,Q

def dense_reference(n,L,Q,tol):
    start=time.perf_counter();lam=(np.pi*np.arange(1,n+1)/(2*L))**2;den=lam[:,None,None]+lam[None,:,None]+lam[None,None,:];u=np.zeros((n,)*3)
    for i in range(100):
        v=dstn(dstn(Q/(1+u)**3,type=1,norm='ortho')/den,type=1,norm='ortho');e=np.linalg.norm(v-u)/max(np.linalg.norm(v),1e-100);u=v
        if e<tol:break
    return u,time.perf_counter()-start,i+1

def analytic_b(points,lobes,amp):
    B=np.zeros_like(points)
    for l in lobes:
        w=np.asarray(l['width']);c=np.asarray(l['center']);v=np.asarray(l['vector'])*amp;d=points-c;g=-2*d/w**2*np.exp(-np.sum((d/w)**2,axis=1))[:,None];B+=np.cross(g,v)
    return B

def reference_check(m,u,Q):
    n,L=m['n'],m['L'];x=-L+2*L*np.arange(1,n+1)/(n+1);pts=np.stack(np.meshgrid(x,x,x,indexing='ij'),-1).reshape(-1,3);q=np.sum(analytic_b(pts,m['lobes'],m['amp'])**2,axis=1).reshape((n,)*3)/4
    ref,sec,it=dense_reference(n,L,q,m['tol']*.1);a=u.dense();m.update(referenceSeconds=sec,referenceIterations=it,relativeReferenceError=float(np.linalg.norm(a-ref)/max(np.linalg.norm(ref),1e-100)),sourceError=float(np.max(abs(Q.dense()-q))))
    return m

def offnode_check(m):
    n,L=m['n'],m['L'];spec=TT(*[np.asarray(c) for c in m['cores']]);rng=np.random.default_rng(2026);p=rng.uniform(-L*.8,L*.8,(1200,3));j=np.arange(1,n+1);lam=(np.pi*j/(2*L))**2;v=[np.sqrt(2/(n+1))*np.sin(np.pi*(p[:,i,None]+L)*j/(2*L)) for i in range(3)];val=spec.values(*v);lap=sum(spec.values(*[v[k]*lam if k==i else v[k] for k in range(3)]) for i in range(3));f=np.sum(analytic_b(p,m['lobes'],m['amp'])**2,axis=1)/4/(1+val)**3;r=lap-f;scale=max(np.max(abs(f)),1e-100);m.update(offnodeRMS=float(np.sqrt(np.mean(r*r))/scale),offnodeMax=float(np.max(abs(r))/scale),offnodeEvents=len(p),minPsi=float(1+val.min()),peakPsi=float(1+val.max()));return m
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,nargs='+',default=[23,39,63]);p.add_argument('--amp',type=float,default=.22);p.add_argument('--tol',type=float,default=1e-8);p.add_argument('--target',type=float,default=1e-5);p.add_argument('--source');p.add_argument('--native-only',action='store_true',help='Skip the independently expanded dense reference benchmark');p.add_argument('--out',default='native.json');a=p.parse_args();history=[]
    for n in a.n:
        m,u,Q=native(n,amp=a.amp,tol=a.tol,lobes=json.loads(Path(a.source).read_text()) if a.source else DEFAULT);offnode_check(m);
        if not a.native_only:reference_check(m,u,Q)
        summary={k:v for k,v in m.items() if k not in ['cores','history','lobes']};history.append(summary);print(summary,flush=True)
        if m['offnodeMax']<=a.target:break
    m['refinement']=history;m['target']=a.target;m['accepted']=m['offnodeMax']<=a.target;Path(a.out).write_text(json.dumps(m,separators=(',',':')))
