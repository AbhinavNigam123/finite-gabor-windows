"""Finite even sides. Floating-point proposals, integer certification.
Every eliminated box is checked anew with exact Python integers.
"""
from math import pi
import numpy as np
if not __debug__:raise RuntimeError("enable assertions")
S=1<<54
PI=3141592653589793238462643383279502884197
def exact(x):
    assert np.max(abs(x))<100
    return np.rint(np.asarray(x)*S).astype(np.int64).astype(object)
def trig(x,k):
    # Floor at scale S^2 during Horner, then return at scale S
    assert abs(x).max()<11*S
    a=0*x+S*S
    for j in range(68+k,1,-2):
        a=S*S-(a*x*x)//(S*S*j*(j-1))
    return a*x//(S*S) if k else a//S
def basis(A):
    it=[]
    for R in A:
        j=np.nonzero(R)[0].tolist()
        end=A.shape[1]
        left=next((i for i in j[:-1] if R[i]==1),end)
        right=next((i for i in j[:-1] if R[i]==-1),end)
        it.append((left,right,j[-1],int(R[j[-1]])))
    m,n,h,v=map(np.array,zip(*it))
    def apply(p):
        q=np.concatenate((p,p[:,:1]*0),1)
        return q[:,m]-q[:,n]+q[:,h]*v.astype(object)
    return apply
def reference(d,A,C,z):
    # Round in units of pi, repair divergence with a tree, set means exactly.
    n=d*d
    H=A.astype(int).astype(object)
    z0=exact(z/pi)*n
    goal=np.array([2*((i==0)*n-1)*S for i in range(n-1)]+[S*n]*2,dtype=object)
    residual=goal-H.T@z0
    for i in range(n-1):
        j=i if i<n-d else n+i
        jump=residual[i]*H[j,i]
        z0[j]+=jump
        residual-=jump*H[j]
    z0=z0*n+H[:,-2:]@residual[-2:]
    assert np.array_equal(H.T@z0,goal*n)
    assert all(type(q)==int for q in z0)
    Z=z0*PI//(10**39*n*n)
    assert max(abs(Z))<2*S
    return Z
def certify(d,A,z,p,C):
    n=d*d
    Z=reference(d,A,C,z);P=exact(p);w=Z[C]
    apply=basis(A)
    assert abs(apply(P[None,:])[0]-trig(Z,1)).max()<S//(2*10**10)
    assert abs(np.delete(Z,C)).max()+1000<731*S//1000 and min(P[-2:])>6*S//1000
    assert min(w)>S+1000 and max(w)+1000<(1892 if d==4 else 1746)*S//1000
    if d==4:assert max(w[2:])+1000<1054*S//1000
    assert max(abs(w[::2]-w[1::2]))+1000<S//10
    energy=2*sum(S-trig(Z,0)+10)
    print('trial upper in 1e-6 units',energy*10**6//S+1)
    assert energy*10**6//S+1<=upper[d]
    t=trig(np.delete(Z,C),1)
    den=trig(np.delete(Z,C),0)
    assert min(den)>74*S//100 and max(abs(t))<68*S//100
    W=S*S//den+10000
    W3=t*S**3//(3*den**3)
    def filterbox(V,r,Y,cap):
        a=exact(Y);R=int(r*S)
        x=a@V.astype(object).T+w
        # all values of each center and radius are exactly dyadic
        return Y[(np.max(x,1)<int(round(cap*S))+2*R+1000)&((np.max(abs(a),1)+R)*100>S)]
    def check(V,r,pts,dual):
        V=V.astype(object);R=int(r*S)
        for j in range(0,len(pts),48):
            x=w+exact(pts[j:j+48])@V.T
            Q=exact(dual[j:j+48])
            assert Q[:,-2:].min()>0
            L=apply(Q);s=L[:,C];y=np.delete(L,C,1)
            assert abs(y).max()<724*S//1000 and abs(s).max()<25*S
            h=y-t
            pen=(h*h//S*(W+W3*h//S+115*h*h//(100*S))//S).sum(1)
            F=2*(trig(w,0)-trig(x,0)-s*(x-w)//S).sum(1)-pen
            assert all(type(v)==int for v in F)
            assert (F-2*R*abs((trig(x,1)-s)@V).sum(1)//S-8*R*R//S).min()>S//2000000
    return filterbox,check
upper={4:10017000,6:11881000,8:13402000,10:14657000,12:15718000,14:16632000,16:17435000,18:18149000,20:18793000,22:19377000}
def verify(d):
 n=d*d
 A=np.zeros((2*n,n+1))
 for i in range(n):
  m,j=divmod(i,d)
  for l,k in enumerate([(i+d)%n,m*d+(j+1)%d]):
   r=i+n*l
   if i<n-1:A[r,i]=1
   if k<n-1:A[r,k]=-1
   A[r,n-1+l]=1
 C=[0,n,n-d,n+d-1]
 A[C[2:]]*=-1
 c=A[C];o=np.delete(A,C,0)
 b=np.r_[2*pi*(np.eye(n)[0,:-1]-1/n),pi,pi]
 inv=np.linalg.inv(A.T@A)
 z=A@(inv@b)
 for _ in range(320):
  q=np.sin(z);z+=A@(inv@(A.T@q))-q
 z+=A@(inv@(b-A.T@z))
 p=inv@(A.T@np.sin(z));w=z[C]
 print(d,w,p[-2:],max(abs(A@p-np.sin(z))),max(abs(A.T@z-b)),2*sum(1-np.cos(z)))
 assert max(abs(A.T@z-b))<2e-13 and max(abs(A@p-np.sin(z)))<1e-12
 assert max(abs(np.delete(z,C)))<.731 and min(p[-2:])>.006 and max(w)<(1.892 if d==4 else 1.746)
 if d==4:assert max(w[2:])<1.054
 filterbox,check=certify(d,A,z,p,C)
 V=np.array([[1,1,0],[1,-1,0],[-1,0,1],[-1,0,-1]])
 t=o@p;H=o.T@(o/np.sqrt(1-t*t)[:,None])
 K=np.zeros((n+1,3));K[1:]=np.linalg.solve(H[1:,1:],c[:,1:].T@V)
 O=o@K;D=c@K
 cap={4:2.75,6:2.52}.get(d,2.48)
 r=4.;pts=np.zeros((1,3));total=0
 for _ in range(16):
  r/=2
  Y=(pts[:,None,:]+r*(2*np.array(list(np.ndindex(2,2,2)))-1)).reshape(-1,3)
  pts=filterbox(V,r,Y,cap)
  if len(pts)==0:break
  total+=len(pts)
  J=-pts@O.T
  l=np.minimum(1,((.7238-np.sign(J)*t)/(abs(J)+1e-12)).min(1))
  l=np.minimum(l,((p[-2:]-1e-6)/np.maximum(pts@K[-2:].T,1e-12)).min(1))
  x=w+pts@V.T;s=c@p-l[:,None]*(pts@D.T);y=t+l[:,None]*J
  assert abs(y).max()<.7239 and np.min(p[-2:]-l[:,None]*(pts@K[-2:].T))>1e-7
  F=2*((np.cos(w)-np.cos(x)-s*(x-w)).sum(1)-(.5*(y-t)**2*(1/np.sqrt(1-t*t)+t/(3*(1-t*t)**1.5)*(y-t)+1.15*(y-t)**2)).sum(1))
  mask=F-2*r*abs((np.sin(x)-s)@V).sum(1)-8*r*r<1e-6
  check(V,r,pts[~mask],p-l[~mask,None]*(pts[~mask]@K.T))
  pts=pts[mask]
  if len(pts)==0:break
  if len(pts)>5000:raise ValueError
 assert not len(pts)
 print('done',d,total,len(pts))
for d in range(4,23,2):verify(d)
