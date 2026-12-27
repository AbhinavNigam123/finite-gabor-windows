"""An independent scalar audit of the proposed dimension-49 extension."""
from scalar_checks import *
al=times(F(1,49),pi)
a=times(24,al)
def q(a,b):return(F(a),F(b))
p=q('.09402','.09406');t=q('.05553','.05557');r=q('.18247','.18251')
u=[al,p,t,sub(times(3,al),p),sub(times(4,al),p),sub(r,t),sub(add(times(2,al),p),t),sub(times(8,al),r),sub(times(9,al),r),times(2,add(t,al)),add(times(2,r),times(4,al)),a]
E=sum((16 if i<9 else 8)*(1-co(s)[0]) for i,s in enumerate(u))
assert E<F('12.34')<F('12.9')<4*(F('.7')*96*al[0]-F('1.08'))
print('upper E',float(E))
for i in [0,1]:
    pp=pt(p[i]);tt=pt(t[i]);rr=pt(r[i])
    T1=add(neg(si(pp)),si(sub(times(4,al),pp)),si(sub(times(3,al),pp)),si(sub(tt,add(times(2,al),pp))))
    T2=add(neg(si(tt)),si(sub(rr,tt)),si(sub(add(pp,times(2,al)),tt)),neg(si(times(2,add(tt,al)))))
    T3=add(si(sub(tt,rr)),si(sub(times(9,al),rr)),si(sub(times(8,al),rr)),neg(si(add(times(2,rr),times(4,al)))))
    for f in [T1,T2,T3]:assert times((-1)**i,f)[0]>F('.00003')
U=F('1.603')
assert sub(pi,a)[1]<U
assert u[8][0]>F('.394') and u[8][1]<F('.395')
assert u[10][0]>F('.621') and u[10][1]<F('.622')
assert u[5][0]>F('.126') and u[5][1]<F('.24')
assert u[9][0]>F('.126') and u[9][1]<F('.24')
assert all(j[0]>0 and j[1]<F('.622') for j in u[:-1])
for z,b in [('.622',0),('.395',1),('.24',1)]:
    z=pt(z)
    assert rem(z,sub(pi,z))[0]>b
assert 3*rem(z,pt(U/3))[0]>F('.30')*U**2
for z,v,k,b in [('.395','.575','0','.234'),('.622','.462','.30','.192')]:
    k=F(k);v=F(v);z=pt(z)
    slope=max(map(abs,add(dr(z,pt(v)),pt(2*k*v-F('.88')))))
    assert slope<F('.0005')
    assert rem(z,pt(v))[0]+k*v*v-F('.88')*v-slope*U>-F(b)
    assert rem(z,pt(U))[0]+k*U*U-F('.88')*U>-F(b)
assert F('.88')*U-F('.660')>F('.291')*U**2
for v in [F(0),U]:
    for z,b in [('.394','.9'),('.395','.9'),('.621','.81'),('.622','.81'),('.126','.825'),('.24','.825')]:assert Q(pt(z),v)>F(b)
    assert Q(a,v)>F('.032')+F('.285')*v
assert 1/(2/F('.9')+1/F('1.085'))>F('.318')
assert 2*si(a)[0]*(U-1)>F('.35')*U**2
assert 2*si(a)[0]*(pi[0]-1)>F('.35')*pi[1]**2
assert 2*si(a)[0]>F('.35')*(pi[1]+a[1])
for x,b in [(pt('1.3'),'.371'),(sub(pi,a),'.444')]:assert rem(a,x)[0]>-F(b)*x[0]**2
assert F('.35')/3>F('.08') and F('.35')/3+F('.285')*F('1.3')/9>F('.153')
assert F('.35')/2>F('.153')
print('PASS side 7')
