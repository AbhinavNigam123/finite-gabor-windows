"""Primal and dual integer bounds on the infinite-grid correction.
The FFT produces integers only. All subsequent assertions hold independently of its accuracy.
"""
import numpy as np
from scipy.fft import dstn
from math import isqrt
from fractions import Fraction as F
if not __debug__:raise RuntimeError("enable assertions")
def invert(n):
    t=4*np.sin(np.arange(1,n+1)*np.pi/(2*(n+1)))**2
    inv=1/(t[:,None]+t[None,:])
    def solve(b):
        def d(x):return dstn(x,type=1,norm='ortho')
        return d(inv*d(b))
    return solve
def trial(R):
    n=2*R
    x=np.arange(-R-1,R+1)+.5
    z=x[:,None]+1j*x[None,:]
    z/=abs(z)
    a=np.zeros(z.shape)
    solve=invert(n)
    for _ in range(24):
        f=z*np.exp(1j*a)
        h=(f[1:]*f[:-1].conj()).imag
        v=(f[:,1:]*f[:,:-1].conj()).imag
        b=np.diff(h,axis=0)[:,1:-1]+np.diff(v,axis=1)[1:-1,:]
        a[1:-1,1:-1]+=solve(b)
    x=x[:-1]+.5
    u=-np.log(np.maximum(1,abs(x[:,None]+1j*x[None,:])))
    b=np.diff(v,axis=0)-np.diff(h,axis=1)
    b[1:]+=u[:-1]
    b[:-1]+=u[1:]
    b[:,1:]+=u[:,:-1]
    b[:,:-1]+=u[:,1:]
    ub=-np.log(np.hypot(x,R+1))
    b[0]+=ub
    b[-1]+=ub
    b[:,0]+=ub
    b[:,-1]+=ub
    u+=invert(n+1)(b-4*u)
    return a,u
B=1<<88
P=1<<47
def atanh(p,q):
    return sum(B*p**j//(j*q**j) for j in range(1,66,2))
def logbound(n):
    m=n.bit_length()-1
    return -m*atanh(1,3)-atanh(n-(1<<m),n+(1<<m))
def certify(R):
    assert R==512
    a,u=trial(R)
    k=np.rint(P*np.tan(a[R+1:,R+1:]/2)).astype(np.int64)
    U=np.rint(u[R:,R:]*P).astype(np.int64)
    def field(i,j):
        x,y=abs(i),abs(j)
        if max(x,y)>R:return logbound(x*x+y*y)
        return int(U[max(x,y),min(x,y)])*(B//P)
    def site(i,j):
        x,y=2*i+1,2*j+1
        l,r=(abs(x)-1)//2,(abs(y)-1)//2
        z=int(k[max(l,r),min(l,r)]) if l!=r and max(l,r)<R else 0
        assert 10*abs(z)<=P
        if x*y*(l-r)<0:z=-z
        c,s=P*P-z*z,2*P*z
        return x,y,x*c-y*s,y*c+x*s,P*P+z*z
    gain=err=0
    for i in range(R+1):
        for j in range(R+1):
            x,y,a,b,l=site(i-1,j)
            z,t,c,d,r=site(i,j)
            N=(x*x+y*y)*(z*z+t*t)
            M=isqrt(N*B*B)
            def val(p,q):
                return (p*B*B)//(M*q)
            C=val(a*c+b*d,l*r)
            assert (i==j==0) or 25*(C-3)>=18*B
            factor=4 if i else 2
            gain+=factor*(C-val(x*z+y*t,1))
            res=val(a*d-b*c,l*r)-field(i,j+1)+field(i,j)
            err+=factor*(abs(res)+4096)**2
    L=(2*R+1)*(2*R+2)
    lo=F(4*(gain-6*L),B)
    hi=F(4*(gain+6*L),B)+F(25,18)*(F(2*err,B*B)+F(1,2*R**4))
    print(R,float(lo),float(hi))
    assert F(6291980688,10**11)<lo<hi<F(6291980691,10**11)
    print("PASS rational enclosure of infinite correction")
certify(512)
