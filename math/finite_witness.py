"""A standalone interval counterexample in dimension 25. Python >= 3.9.
Only integers, exact rationals and integer square roots. No floating eigensolver.
Endpoint k denotes k / S. All comparisons are assertions on outward bounds.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from functools import lru_cache

S=10**72
def up(a,b):return -((-a)//b)
def I(a):return (a*S,a*S)
def rational(x):return (x.numerator*S//x.denominator,up(x.numerator*S,x.denominator))
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def mul(a,b):
    v=[x*y for x in a for y in b]
    return (min(v)//S,up(max(v),S))
def div(a,b):
    assert b[0]>0
    return (min((x*S)//y for x in a for y in b),max(up(x*S,y) for x in a for y in b))
def root(a):
    assert a[0]>0
    return isqrt(a[0]*S),isqrt(a[1]*S)+1
def sumI(a):
    v=I(0)
    for b in a:v=plus(v,b)
    return v
def interval(a,digits=14):
    base=10**digits
    def write(n):return ('-' if n<0 else '')+str(abs(n)//base)+'.'+str(abs(n)%base).zfill(digits)
    return '['+write((a[0]*base)//S)+', '+write(up(a[1]*base,S))+']'

def atan1(n):
    l=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(60))
    return l,l+F(1,121*n**121)
al,au=atan1(5)
bl,bu=atan1(239)
# Machin's identity and alternating series
PI=(rational(16*al-4*bu)[0],rational(16*au-4*bl)[1])
assert 3*S<PI[0]<=PI[1]<4*S

@lru_cache(None)
def phase(k):
    # exp(2 pi i k / 25). Both Taylor polynomials through degree 109.
    k=(k+12)%25-12
    x=mul(PI,rational(F(2*k,25)))
    assert max(map(abs,x))<4*S
    w=I(1)
    c=s=I(0)
    for j in range(110):
        if j%4==0:c=plus(c,w)
        if j%4==1:s=plus(s,w)
        if j%4==2:c=sub(c,w)
        if j%4==3:s=sub(s,w)
        w=div(mul(w,x),I(j+1))
    b=up(S*4**110,factorial(110))
    return plus(c,(-b,b)),plus(s,(-b,b))
def cp(z,w):return plus(z[0],w[0]),plus(z[1],w[1])
def cs(z,w):return sub(z[0],w[0]),sub(z[1],w[1])
def cm(z,w):
    return sub(mul(z[0],w[0]),mul(z[1],w[1])),plus(mul(z[0],w[1]),mul(z[1],w[0]))
def norm2(z):return plus(mul(z[0],z[0]),mul(z[1],z[1]))
def scalar(z,x):return mul(z[0],x),mul(z[1],x)
def csum(terms):
    z=(I(0),I(0))
    for t in terms:z=cp(z,t)
    return z

def ground(lam):
    # Even periodic solution, g[0]=1, final residual enforces g[13]=g[12].
    g=[I(1),sub(I(1),div(lam,I(2)))]
    for j in range(1,13):
        a=sub(sub(I(4),mul(I(2),phase(j)[0])),lam)
        g.append(sub(mul(a,g[-1]),g[-2]))
    return sub(g[13],g[12]),g[:13]+g[1:13][::-1]

def bracket():
    # Search within a small interval, recheck both signs independently.
    l,h=2435*S//10000,2436*S//10000
    for _ in range(130):
        m=(l+h)//2
        y=ground((m,m))[0]
        if y[0]>0:l=m
        elif y[1]<0:h=m
        else:raise ValueError('higher precision required')
    assert ground((l,l))[0][0]>0 and ground((h,h))[0][1]<0
    _,g=ground((l,h))
    assert len(g)==25 and min(z[0] for z in g)>0
    return (l,h),g

def zak(g):
    # Park's reindexed v[m,n]. Scaling the original g cancels.
    W={}
    minimum=10*S
    for m in range(5):
        for n in range(5):
            z=csum(scalar(phase(-5*n*b),g[5*b+m]) for b in range(5))
            mod=root(norm2(z))
            minimum=min(minimum,mod[0])
            W[m,n]=div(z[0],mod),div(z[1],mod)
    assert minimum>0
    return W

def repair(W):
    # Exact unit-modulus multiplier. Symmetric orbit and inverse on reflection.
    U=W.copy()
    visited=set()
    for sign in (-1,1):
        p,q=3,sign
        multiplier=rational(F(1300,1301)),rational(F(51*sign,1301))
        for j in range(4):
            site=((5+p)//2,(5+q)//2)
            assert site not in visited and site in W
            visited.add(site)
            U[site]=cm(multiplier,W[site])
            p,q=-q,p
    assert len(visited)==8 and 1300**2+51**2==1301**2
    return U

def magnetic(W):
    terms=[]
    for (m,n),v in W.items():
        right=W[(m+1)%5,n]
        if m==4:right=cm(phase(5*n),right)
        terms.append(norm2(cs(right,v)))
        terms.append(norm2(cs(W[m,(n+1)%5],cm(phase(m),v))))
    return sumI(terms)

def direct(W):
    # Invert the unitary finite Zak, then apply the positive-sign unitary DFT.
    f=[scalar(csum(cm(phase(5*b*n),W[m,n]) for n in range(5)),div(I(1),root(I(125))))
       for b in range(5) for m in range(5)]
    y=[scalar(csum(cm(phase(j*k),f[j]) for j in range(25)),rational(F(1,5))) for k in range(25)]
    for z in (f,y):
        v=sumI(norm2(w) for w in z)
        assert v[0]<=S<=v[1]
    for v,w in zip(f,y):
        assert v[1][0]<=0<=v[1][1]
        assert all(t[0]<=0<=t[1] for t in cs(v,w))
    return mul(I(25),sumI(norm2(cs(z[(j+1)%25],z[j])) for z in (f,y) for j in range(25)))

def check(W):
    a=magnetic(W)
    b=direct(W)
    assert max(a[0],b[0])<=min(a[1],b[1])
    assert max(a[1],b[1])-min(a[0],b[0])<S//10**20
    return min(a[0],b[0]),max(a[1],b[1])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    l,g=bracket()
    W=zak(g)
    A=check(W)
    B=check(repair(W))
    gap=sub(A,B)
    assert gap[0]>3*S//100
    print('ground eigenvalue',interval(l,28))
    print('old scaled energy',interval(A))
    print('new scaled energy',interval(B))
    print('strict decrease',interval(gap))
    print('PASS: N=25, positive ground-vector root, nonzero Zak entries, exact phase-only repair.')
    print('Both direct time/Fourier and magnetic evaluations certify a decrease greater than 0.03.')
