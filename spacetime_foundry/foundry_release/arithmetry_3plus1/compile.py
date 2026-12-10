"""Full-component local Einstein–Maxwell time-Taylor compiler, G=c=1 (Gaussian EM).
Synchronous chart, finite initial cube. No symmetry reduction or time marching.
Temporary Chebyshev collocation arrays, retained tensor-product coefficients.
"""
import numpy as np
from scipy.fft import dctn
from scipy.linalg import eig
from pathlib import Path
import json, time, argparse

def compile_field(n=17, order=6, amp=.25, extent=1.0, T=.18, coupling=1, freeze=False, source=None):
    start=time.perf_counter(); x=np.cos(np.pi*np.arange(n)/(n-1))*extent
    w=(-1.)**np.arange(n);w[[0,-1]]*=.5
    dx=x[:,None]-x[None,:]; np.fill_diagonal(dx,1)
    D=w[None,:]/w[:,None]/dx; np.fill_diagonal(D,0);np.fill_diagonal(D,-D.sum(1)); D2=D@D
    shape=(n,n,n); X,Y,Z=np.meshgrid(x,x,x,indexing='ij'); one=np.ones(shape); zero=np.zeros(shape)
    def der(a,i):
        ax=a.ndim-3+i; return np.moveaxis(np.tensordot(D,a,axes=(1,ax)),0,ax)
    def axmat(a,M,i):return np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
    def grad(a):return np.stack([der(a,i) for i in range(3)])
    def curl(a):return np.stack([der(a[2],1)-der(a[1],2),der(a[0],2)-der(a[2],0),der(a[1],0)-der(a[0],1)])
    def dot(a,b):return np.einsum('i...,i...->...',a,b,optimize=True)
    # Three unequal overlapping smooth vector-potential lobes, no imposed Killing direction.
    A0=amp*np.stack([(.6*Y+.22*Z+.17*X*Y)*np.exp(-1.7*((X-.16)**2+(Y+.12)**2+(Z-.08)**2)),
      (-.8*X+.21*Z+.13*Y*Z)*np.exp(-1.25*((X+.18)**2+1.3*(Y-.14)**2+.85*(Z+.13)**2)),
      (.37*X-.31*Y+.24*X*Z)*np.exp(-1.5*(1.1*(X+.07)**2+(Y+.22)**2+1.4*(Z-.15)**2))])
    if source is not None:
        A0=np.zeros((3,*shape)); coords=[X,Y,Z]; mon=[one,X,Y,Z,X*Y,X*Z,Y*Z,X*X,Y*Y,Z*Z]
        for lobe in source:
            center=np.asarray(lobe['center']); width=np.asarray(lobe['width']); coeffs=np.asarray(lobe['polynomial']);
            if center.shape!=(3,) or width.shape!=(3,) or coeffs.shape!=(3,10) or np.any(width<=0):raise ValueError('Expected center[3], width[3]>0, polynomial[3][10]')
            env=np.exp(-sum(((coords[i]-center[i])/width[i])**2 for i in range(3)))
            A0+=amp*env*np.einsum('ij,j...->i...',coeffs,np.stack(mon))
    # Analytic curl from spectral representation; divergence vanishes by commuting D's.
    B0=curl(A0); b2=dot(B0,B0)
    # Dirichlet psi=1 on initial cube; exact inverse of tensor sum of 1D interior operators.
    ev,V=eig(D2[1:-1,1:-1]);ev=ev.real;V=V.real;Vi=np.linalg.inv(V);den=ev[:,None,None]+ev[None,:,None]+ev[None,None,:]
    def poisson(rhs):
        a=rhs[1:-1,1:-1,1:-1];a=axmat(axmat(axmat(a,Vi,0),Vi,1),Vi,2)/den;a=axmat(axmat(axmat(a,V,0),V,1),V,2);out=np.zeros(shape);out[1:-1,1:-1,1:-1]=a;return out
    psi=one.copy(); count=0
    for count in range(100):
        nxt=1+poisson(-coupling*b2/(4*psi**3));err=np.max(abs(nxt-psi));psi=nxt
        if err<2e-14:break
    # time formal series with coefficients for tau=t/T; t0=0. Arithmetic truncation only, no time integration.
    eye=np.eye(3)[:,:,None,None,None]*one
    g=[eye*psi**4]; K=[np.zeros_like(g[0])]; A=[A0]; P=[np.zeros_like(A0)]
    def prod(a,b,m,op):return sum((op(a[i],b[m-i]) for i in range(m+1)),0)
    def mul(a,b,m):return prod(a,b,m,lambda x,y:x*y)
    def mm(a,b):return np.einsum('ik...,kj...->ij...',a,b,optimize=True)
    def mv(a,b):return np.einsum('ij...,j...->i...',a,b,optimize=True)
    def tr(a):return np.einsum('ii...->...',a)
    # Accumulate inverse, sqrt(det(g)) and reciprocal as coefficient series.
    Q=[eye/psi**4]; root=[psi**6]; invroot=[1/root[0]]
    for m in range(order):
        if m:
            Q.append(-mm(Q[0],sum((mm(g[i],Q[m-i]) for i in range(1,m+1)),0)))
            # det derivative: root' = root * tr(Q g')/2
            rr=0
            for j in range(m):
                v=sum((tr(mm(Q[i],(j-i+1)*g[j-i+1])) for i in range(j+1)),0)
                rr=rr+root[m-1-j]*v
            root.append(rr/(2*m));invroot.append(-sum((root[i]*invroot[m-i] for i in range(1,m+1)),0)/root[0])
        # gamma connection and Ricci; no reduced geometry equations.
        dg=[grad(v) for v in g]; gam=[]
        for k in range(m+1):
            gam.append(.5*prod(Q,dg,k,lambda q,d:np.einsum('ad...,bcd...->abc...',q,d+d.swapaxes(0,1)-d.transpose(1,2,0,3,4,5),optimize=True)))
            # d[b,c,d]=partial_b g_cd; d.swapaxes(0,1)=partial_c g_bd; transpose(1,2,0)=partial_d g_bc
        G=gam[m]; Ric=np.zeros_like(g[0]);
        for i in range(3):
            for j in range(3):
                Ric[i,j]=sum((der(G[k,i,j],k)-der(G[k,i,k],j) for k in range(3)),0)
        Ric+=prod(gam,gam,m,lambda a,b: np.einsum('kkl...,lij...->ij...',a,b,optimize=True)-np.einsum('kjl...,lik...->ij...',a,b,optimize=True))
        QK=[prod(Q,K,i,mm) for i in range(m+1)]; ktr=[tr(v) for v in QK]
        # Electric covector is -gamma P/root; magnetic covector gamma curl(A)/root.
        C=[curl(a) for a in A]; gp=[prod(g,P,i,mv) for i in range(m+1)]; gc=[prod(g,C,i,mv) for i in range(m+1)]
        E=[-mul(gp,invroot,i) for i in range(m+1)]; B=[mul(gc,invroot,i) for i in range(m+1)]
        QE=[prod(Q,E,i,mv) for i in range(m+1)]; QB=[prod(Q,B,i,mv) for i in range(m+1)]
        en=[prod(E,QE,i,dot)+prod(B,QB,i,dot) for i in range(m+1)]
        stress=.5*mul(g,en,m)-prod(E,E,m,lambda a,b:np.einsum('i...,j...->ij...',a,b))-prod(B,B,m,lambda a,b:np.einsum('i...,j...->ij...',a,b))
        # Maxwell flux sqrt(gamma) F^{ji}; F_ij = d_i A_j - d_j A_i.
        F=[grad(a)-grad(a).swapaxes(0,1) for a in A]
        QF=[prod(Q,F,i,mm) for i in range(m+1)]; FF=[prod(QF,Q,i,mm) for i in range(m+1)]; flux=mul(root,FF,m)
        pd=np.stack([sum((der(flux[j,i],j) for j in range(3)),0) for i in range(3)])
        g.append(-2*T*K[m]/(m+1));K.append(np.zeros_like(K[0]) if freeze else T*(Ric+mul(K,ktr,m)-2*prod(K,QK,m,mm)-2*coupling*stress)/(m+1)); A.append(-T*E[m]/(m+1));P.append(T*pd/(m+1))
    # Only metric and potential retained; coefficient basis is a continuous polynomial, not nodal volume.
    def coeff(a):
        out=dctn(a,type=1,axes=(-3,-2,-1))/(n-1)**3
        for i in range(3):
            ax=out.ndim-3+i; sl=[slice(None)]*out.ndim;sl[ax]=[0,-1];out[tuple(sl)]*=.5
        return out
    fields=[(f'g{i}{j}',np.stack([v[i,j] for v in g])) for i in range(3) for j in range(i,3)]+[(f'A{i}',np.stack([v[i] for v in A])) for i in range(3)]
    # Parity exactly zero, skip all odd orders; tiny coefficients are preserved for validation.
    c=np.stack([coeff(a[::2]) for _,a in fields]);
    initial=np.max(abs((der(der(psi,0),0)+der(der(psi,1),1)+der(der(psi,2),2)+coupling*b2/(4*psi**3))[1:-1,1:-1,1:-1]));
    return dict(n=n,order=order,amp=amp,extent=extent,T=T,coupling=coupling,freeze=freeze,source=source,fields=[k for k,_ in fields],coeff=c,initialResidual=float(initial),initialIterations=count+1,divB=float(np.max(abs(sum(der(B0[i],i) for i in range(3))))),seconds=time.perf_counter()-start)

def export(s,path):
    import base64
    out={k:v for k,v in s.items() if k!='coeff'};out['data']=base64.b64encode(np.asarray(s['coeff'],dtype='<f8').tobytes()).decode();Path(path).write_text(json.dumps(out,separators=(',',':')));return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=17);p.add_argument('--order',type=int,default=6);p.add_argument('--amp',type=float,default=.25);p.add_argument('--time',type=float,default=.18);p.add_argument('--coupling',type=float,default=1);p.add_argument('--output',default='solution.json');p.add_argument('--freeze',action='store_true');p.add_argument('--source',help='JSON list of Gaussian vector-potential lobes');a=p.parse_args();s=compile_field(a.n,a.order,a.amp,T=a.time,coupling=a.coupling,freeze=a.freeze,source=json.loads(Path(a.source).read_text()) if a.source else None);export(s,a.output);print({k:v for k,v in s.items() if k!='coeff'})
