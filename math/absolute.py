"""Directed intervals for the radial, XY and torus constants. Python 3.11+.
All internal bounds are rational. Decimal output is rounded outwards.
"""
from fractions import Fraction as Q
from math import isqrt, factorial, comb
from functools import lru_cache

def show(name, lo, hi, n=15):
    D=10**n
    def dec(x):
        a,b=divmod(abs(x),D)
        return ('-' if x<0 else '')+f'{a}.{b:0{n}}'
    print(name, dec((lo*D)//1), dec(-((-hi*D)//1)),flush=True)

def atan(k):
    a=sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(42))
    return a,a+Q(1,85*k**85)
x,y=atan(5)
u,v=atan(239)
pl,pu=16*x-4*v,16*y-4*u

def atanh(z):
    # Enclose at nonnegative rational z <= 1/3; quantize before powers.
    assert 0<=z<=Q(1,3)
    D=10**36
    a=Q((z*D)//1,D)
    s=sum(a**(2*j+1)/(2*j+1) for j in range(42))
    return s,s+a**85/(85*(1-a*a))+Q(2,D)
a,b=atanh(Q(1,3))
ll,lu=2*a,2*b
cl=sum(Q((-1)**j*comb(k,j),2**(k+1)*(2*j+1)**2)
       for k in range(105) for j in range(k+1))
cu=cl+Q(1,2**105)
def expminus(t):
    D=10**34
    r=Q((D*t)//1,D)
    assert 6<=r<=7
    # Terms decrease from index seven. exp(-x) is 1-Lipschitz for x>=0.
    s=sum((-r)**j/factorial(j) for j in range(90))
    return Q((D*s)//1-1,D),Q((D*(s+r**90/factorial(90)))//1+1,D)
ql,qu=expminus(2*pu)[0],expminus(2*pl)[1]
assert 0<ql<qu<Q(1,500)
# log(2*pi)=3log2-2atanh((4-pi)/(4+pi)).
ml=3*ll-2*atanh((4-pl)/(4+pl))[1]
mu=3*lu-2*atanh((4-pu)/(4+pu))[0]
# log(2*pi*eta(i)^2)
sl=ml-pu/6
su=mu-pl/6
for j in range(1,13):
    sl-=4*atanh(qu**j/(2-qu**j))[1]
    su-=4*atanh(ql**j/(2-ql**j))[0]
sl-=2*qu**13/(1-qu)**2
assert 0<sl<su
hl,hu=-2*pu*su,-2*pl*sl
show("H",hl,hu)
@lru_cache(None)
def radial(N):
    # Horizontal cosine and midpoint formula. Include both directions.
    B=2**86
    rows=[j*(j+1) for j in range(N)]
    dy=[(2*j+1)**2 for j in range(N)]
    result=0
    for i in range(N+1):
        x=i*i
        total=0
        for a,b in zip(rows,dy):
            c=x+a
            s=4*c*c
            total+=B-isqrt((s<<172)//(s+b))
        result+=total*(8 if i in (0,N) else 16)
    print("T",N,result,flush=True)
    assert N==1<<(N.bit_length()-1)
    k=N.bit_length()
    return Q(result-16*N*N,B)-2*pu*k*lu+4*cl,Q(result,B)-2*pl*k*ll+4*cu
gl,gu=Q("0.06291980688"),Q("0.06291980691")
for N in (512,1024,2048):
    a,b=radial(N)
    c,d=radial(2*N)
    kl=(4*c-b)/3-Q(77,N**4)
    ku=(4*d-a)/3+Q(77,N**4)
    show("kappa",kl,ku)
show("gamma_XY",kl-gu,ku-gl)
show("H + kappa",hl+kl,hu+ku)
show("H + gamma_XY",hl+kl-gu,hu+ku-gl)
assert Q("8.17865970936")<kl<ku<Q("8.17865970938")
assert Q("8.11573990245")<kl-gu<ku-gl<Q("8.11573990250")
assert Q("-.11858132221")<hl+kl-gu<hu+ku-gl<Q("-.11858132216")
assert Q("-.05566151530")<hl+kl<hu+ku<Q("-.05566151528")

