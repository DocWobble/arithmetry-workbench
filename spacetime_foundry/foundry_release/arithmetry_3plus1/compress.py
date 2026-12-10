"""Per-field/per-time tensor-train factorization of spatial spectral coefficients."""
import json,base64,numpy as np,sys
from pathlib import Path

def compress(src,dst,tol=2e-11):
 s=json.loads(Path(src).read_text()); n=s['n']; L=s['order']//2+1
 a=np.frombuffer(base64.b64decode(s.pop('data')),dtype='<f8').reshape(9,L,n,n,n)
 blocks=[]; vals=[]; err=0
 def rank(s):
  tail=np.r_[np.cumsum(s[::-1]**2)[::-1],0];return max(1,int(np.nonzero(tail<=tol**2/2)[0][0]))
 for f in range(9):
  for t in range(L):
   b=a[f,t];U,S,V=np.linalg.svd(b.reshape(n,n*n),full_matrices=False);r=rank(S);u=U[:,:r];m=(S[:r,None]*V[:r]).reshape(r*n,n);U,S,V=np.linalg.svd(m,full_matrices=False);q=rank(S);v=U[:,:q].reshape(r,n,q);w=S[:q,None]*V[:q];rr=np.einsum('ia,ajb,bk->ijk',u,v,w,optimize=True);err=max(err,float(np.linalg.norm(rr-b)));blocks.append([r,q,len(vals)]);vals.extend(u.ravel());vals.extend(v.ravel());vals.extend(w.ravel())
 s.update(blocks=blocks,encoding='tt-f64',denseCount=a.size,retainedCount=len(vals),compressionError=err,tol=tol,data=base64.b64encode(np.array(vals,dtype='<f8').tobytes()).decode());Path(dst).write_text(json.dumps(s,separators=(',',':')));print(dst,a.size,len(vals),err)
if __name__=='__main__':compress(sys.argv[1],sys.argv[2],float(sys.argv[3]) if len(sys.argv)>3 else 2e-11)
