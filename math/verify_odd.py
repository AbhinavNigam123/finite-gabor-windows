"""Direct interval check for the small odd sides of the classification theorem."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from finite_witness import S,PI,F,up,I,mul,div,plus,sub,rational,root,norm2,cm,csum,scalar,interval
from math import factorial
def roots(N):
    x=mul(PI,rational(F(2,N)))
    assert 0<x[0]<x[1]<S
    c=s=I(0)
    w=I(1)
    for j in range(60):
        if j%4==0:c=plus(c,w)
        if j%4==1:s=plus(s,w)
        if j%4==2:c=sub(c,w)
        if j%4==3:s=sub(s,w)
        w=div(mul(w,x),I(j+1))
    b=up(S,factorial(60))
    z=plus(c,(-b,b)),plus(s,(-b,b))
    u=[(I(1),I(0))]
    for j in range(N-1):u.append(cm(u[-1],z))
    return u

def torque(d):
    N=d*d
    J=(N-1)//2
    u=roots(N)
    a=[sub(I(4),mul(I(2),z[0])) for z in u[:J+1]]
    def ratios(t):
        R=[I(1)]*(J+2)
        for j in range(J,0,-1):
            R[j]=div(I(1),sub(sub(a[j],t),R[j+1]))
        return sub(plus(R[1],div(t,I(2))),I(1)),R
    lo,hi=0,up(7*S,N)
    for j in range(32):
        mid=(lo+hi)//2
        f,_=ratios((mid,mid))
        if f[1]<0:lo=mid
        else:
            assert f[0]>0
            hi=mid
    assert ratios((lo,lo))[0][1]<0<ratios((hi,hi))[0][0]
    _,R=ratios((lo,hi))
    g=[I(1)]
    for j in range(1,J+1):
        g.append(mul(g[-1],R[j]))
    g+=g[:0:-1]
    def v(m,n):
        z=csum(scalar(u[-d*n*j%N],g[m+d*j]) for j in range(d))
        r=root(norm2(z))
        return div(z[0],r),div(z[1],r)
    n=(d-1)//2
    m=n-1
    a0,b0=v(m,n)
    neighbors=csum([v(m-1,n),v(m+1,n),cm(u[m],v(m,n-1)),cm(u[-m],v(m,n+1))])
    return cm((a0,sub(I(0),b0)),neighbors)[1]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    for d in range(5,103,2):
        T=torque(d)
        assert T[0]>(1500 if d==5 else 1629)*S//10000
        print(d,interval(T,8))
    print('PASS 49 sizes')
