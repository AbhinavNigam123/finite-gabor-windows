"""Independent rational enclosures for all delicate scalar tests at side five."""
from fractions import Fraction as F
from math import factorial
if not __debug__:raise RuntimeError('enable assertions')
import finite_witness as fw
# Each 'real' is a pair of rationals. Retain all endpoints in exact arithmetic.
def pt(x):return (F(x),F(x))
def add(*a):return (sum(x[0] for x in a),sum(x[1] for x in a))
def mul(a,b):
    w=[x*y for x in a for y in b]
    return min(w),max(w)
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def times(x,a):return mul(pt(x),a)
def trig(a,deg):
    # evaluate at midpoint, use global Lipschitz bound 1 plus Taylor remainder
    m=sum(a)/2
    assert abs(m)<5
    n=32
    y=sum((-1)**j*m**(2*j+deg)/factorial(2*j+deg) for j in range((n-deg)//2+1))
    e=abs(m)**(n+1)/factorial(n+1)+(a[1]-a[0])/2
    return y-e,y+e
def si(a):return trig(a,1)
def co(a):return trig(a,0)
pi=(F(fw.PI[0],fw.S),F(fw.PI[1],fw.S))
al=times(F(1,25),pi)
a=times(12,al)
def T(t):
    t=pt(t)
    return add(neg(si(t)),si(sub(times(4,al),t)),si(sub(times(3,al),t)),neg(si(times(2,add(t,al)))))
assert T('.121')[0]>F('.031') and T('.13')[1]<-F('.01')
assert T('.127')[0]>0>T('.128')[1]
p=[F(x) for x in ('4.37','3.87','3.38','2.92','2.54','2.24')]
q=[F(x) for x in ('.33','.31','.36','.44','.55','.71')]
prev=1
for j,b,c in zip(range(7,1,-1),p,q):
    assert 4-2*co(times(2*j,al))[1]>b
    assert 0<1/(b-F('.28')-prev)<c
    prev=c
assert q[5]*q[4]*q[3]<F('.172') and q[1]*q[2]<F('.112')
assert F('.59')*F('.172')/(1-F('.81')*F('1.112')*F('.172'))<F('.121')
assert si(times(20,al))[1]<F('.59') and co(times(20,al))[0]>-F('.81')
print('PASS analytic counterexample ratios, signs, angle bracket')
def rem(z,d):
    return times(2,sub(sub(co(z),co(add(z,d))),mul(d,si(z))))
def dr(z,d):return times(2,sub(si(add(z,d)),si(z)))
U=F('1.634')
assert 0<sub(pi,a)[0]<sub(pi,a)[1]<U
assert 4*(F('.7')*48*al[0]-F('1.08'))>12
# The minimum of 1-cos(x)-.7x on [0,pi] is an endpoint or asin(.7).
assert si(pt('.775'))[1]<F('.7')<si(pt('.776'))[0]
assert 1-co(pt('.775'))[1]-F('.7')*F('.776')>-F('.27')
assert 2-F('.7')*pi[1]>-F('.27')
assert rem(pt('.508'),sub(pi,pt('.508')))[0]>1
assert rem(pt('.508'),sub(pi,pt('.508')))[0]>F('.17')*(pi[1]-F('.508'))**2
assert F('.35142')/3+F('.266466')-F('.37')>F('.00084')
assert F('.35142')/3+F('.278')*F('1.4')/9+F('.266466')-F('.426')>F('.00084')
assert F('.35142')/2+F('.266466')-F('.426')>F('.016')
assert F('.00034')*(2*pi[0]/5)**2 > F(2,4000)
for z,x,y,b in [('.376','.514','.515','.200'),('.508','.602','.605','.225')]:
    z=pt(z);b=F(b)
    assert dr(z,pt(x))[1]<F('.82')<dr(z,pt(y))[0]
    m=(F(x)+F(y))/2
    # convex near root. Support at midpoint bounds true minimum.
    assert add(z,pt(y))[1]<pi[0]/2
    slope=max(map(abs,sub(dr(z,pt(m)),pt('.82'))))
    assert rem(z,pt(m))[0]-F('.82')*m-slope*(F(y)-F(x))/2>-b
    assert rem(z,pt(U))[0]-F('.82')*U>-b
assert F('.82')*U-F('.625')>F('.267')*U**2
def Q(z,v):
    return co(z)[0]*(1-v*v/12)+si(z)[0]*(v/3-v**3/60)
for v in [F(0),U]:
    for z in [pt('.37'),pt('.508')]:assert Q(z,v)>F('.87')
    assert Q(a,v)>F('.062')+F('.278')*v
for x,r in [(pt('1.4'),'.37'),(sub(pi,a),'.426')]:
    assert rem(a,x)[0]>-F(r)*x[0]**2
assert 2*si(a)[0]*(U-1)>F('.352')*U**2
assert 2*si(a)[0]*(pi[0]-1)>F('.352')*pi[1]**2
assert 2*si(a)[0]>F('.352')*(pi[1]+a[1])
assert F('.352')/3>F('.103') and F('.352')/3+F('.278')*F('1.4')/9>F('.159')
assert F('.352')/2>F('.159')
# Candidate wrapped cost with t in [.127,.128], by direct edge count.
t=(F('.127'),F('.128'))
g=sub(times(4,al),t);c=times(2,add(t,al))
assert F('.37')<g[0]<g[1]<F('.376') and F('.37')<c[0]<c[1]<F('.508')
bound=sum(2*k*(1-co(u)[0]) for k,u in [(4,a),(8,al),(8,t),(8,sub(times(3,al),t)),(8,g),(4,c)])
assert bound<11
print('PASS defect reduction and all tangent, path, Jensen and cost bounds')
