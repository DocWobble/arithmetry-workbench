"""Three-core tensor train arithmetic. No full-field expansion in solve."""
import numpy as np
from scipy.linalg import svd, qr
class TT:
    def __init__(self,a,b,c): self.c=[a,b,c]
    @staticmethod
    def sep(a,b,c):return TT(np.asarray(a)[:,None],np.asarray(b)[None,:,None],np.asarray(c)[None,:])
    @staticmethod
    def cp(v,w):
        a,b,c=v;r=a.shape[1];mid=np.zeros((r,b.shape[0],r));i=np.arange(r);mid[i,:,i]=b.T
        return TT(a*np.asarray(w)[None,:],mid,c.T)
    def scale(self,k):return TT(self.c[0]*k,*self.c[1:])
    def add(self,o):
        a,b,c=self.c;d,e,f=o.c;r,n,q=b.shape;s,_,t=e.shape;m=np.zeros((r+s,n,q+t));m[:r,:,:q]=b;m[r:,:,q:]=e
        return TT(np.concatenate([a,d],1),m,np.concatenate([c,f],0))
    def mul(self,o):
        a,b,c=self.c;d,e,f=o.c
        return TT(np.einsum('ir,is->irs',a,d).reshape(a.shape[0],-1),np.einsum('rjq,sjt->rsjqt',b,e).reshape(b.shape[0]*e.shape[0],b.shape[1],b.shape[2]*e.shape[2]),np.einsum('qk,tk->qtk',c,f).reshape(-1,c.shape[1]))
    def mode(self,M,i):
        a,b,c=self.c
        if i==0:return TT(M@a,b,c)
        if i==1:return TT(a,np.einsum('ij,rjq->riq',M,b,optimize=True),c)
        return TT(a,b,c@M.T)
    def round(self,tol=1e-11):
        a,b,c=self.c;r,n,q=b.shape
        Q,R=qr(c.T,mode='economic');c=Q.T;b=np.einsum('rjq,qp->rjp',b,R.T,optimize=True)
        q=b.shape[2];Q,R=qr(b.reshape(r,n*q).T,mode='economic');b=Q.T.reshape(-1,n,q);a=a@R.T
        U,s,V=svd(a,full_matrices=False); threshold=tol*np.linalg.norm(s)/np.sqrt(2)
        def rank(s):
            tail=np.sqrt(np.r_[np.cumsum(s[::-1]**2)[::-1],0]);return max(1,int(np.flatnonzero(tail<=threshold)[0]))
        k=rank(s);a=U[:,:k];b=np.einsum('ir,rjq->ijq',s[:k,None]*V[:k],b,optimize=True)
        U,s,V=svd(b.reshape(k*n,-1),full_matrices=False);l=rank(s);b=U[:,:l].reshape(k,n,l);c=(s[:l,None]*V[:l])@c
        return TT(a,b,c)
    def values(self,x,y,z):return np.einsum('pr,rjq,pj,pq->p',x@self.c[0],self.c[1],y,z@self.c[2].T,optimize=True)
    def dense(self):return np.einsum('ir,rjq,qk->ijk',*self.c,optimize=True)
    def norm(self):return np.linalg.norm(self.round(0).c[2])
    @property
    def size(self):return sum(x.size for x in self.c)
    @property
    def ranks(self):return [self.c[0].shape[1],self.c[2].shape[0]]
