"""Rational tests of all delicate comparisons in the one-defect proof."""
from scalar_checks import *
def l(x):return si(pt(x))[0]
def h(x):return si(pt(x))[1]
def C(x):return co(pt(x))[0]
P=pi[1];U=F('1.603')
# all inequalities rounding outwards
assert 2*P/81<F('.078')
assert h((P/2-F('.74'))/2)*2<l('.135')+l('.74')
assert l('.47')-h('.135')>F('.318')>h('.323')
assert (P/2-F('.47'))/2-F('.323')<F('.2274')
assert C('.2274')>F('.974') and 2*h('.2274')-F('.318')<l('.134')
assert l('.47')>F('.4528') and F('.4954')-F('.4528')<F('3.8')*F('.0113')
assert l('.375')>2*(F('.5504')-F('.375'))
assert F('.4528')-3*F('.0113')>F('.3863')
assert (P/2-F('.76'))/2<F('.4054') and 2*h('.4054')-l('.76')<l('.101') and F('1.75')*C('.4054')>F('1.59')
assert P/2-F('.9')<F('.671')
assert 2*l('.45')-h('.671')>F('.248')>h('.25')
assert 2*l('.535')-h('.009')>1
assert h('.171')+h('.0855')-F('.248')<l('.009')
# Core
assert P*F(25,49)<U and l(pi[0]*F(24,49))>F('.999')
for x,b in [(P/2,'.463'),(F('1.3'),'.399')]:
    assert 2*(x-l(x))<F(b)*x*x
for y in [U,3*P/2]:
    assert 2*F('.999')*(y-h(y))>F('.46')*y*y
assert 2*F('.999')*(F(1,6)-U**2/120)>F('.29')
assert F('.463')*U*U<F('1.19')
assert F('.4243')+F('.29')*F('1.3')/9>F('.463')
assert min(F('.396')/2,F('.44')*F(9,13)**2)>F('.463')-F('.2726')
# Ordinary links and tangent bounds
assert rem(pt('.76'),sub(pi,pt('.76')))[0]>0
z=pt('.47')
assert rem(z,pt(U))[0]>F('1.19') and rem(z,sub(pi,z))[0]>F('1.19')
for v,k in [(U,'.263'),(F('2.2'),'.248')]:
    assert 3*rem(z,pt(v/3))[0]>F(k)*v*v
    assert rem(pt('.76'),pt(v))[0]+F('.248')*v*v>F('1.19')
assert F('.248')*F('2.2')**2>F('1.19')
assert dr(pt('.76'),pt(U))[0]+F('.496')*U>0
for b,V,k in [('.47',U,'.785'),('.76',U,'.724'),('.45',F('.9'),'.90')]:
    for z in [pt(0),pt(b)]:
        for v in [F(0),V]:assert Q(z,v)>F(k)
assert F('.724')+F('.785')/3>F('.985')
assert 1/(2/F('.785')+1/F('.985'))>F('.28')
for p,b,k in [('.35','.0341','.90'),('.12','.004','.90'),('.24','.0147','.985')]:
    assert F(p)**2<=4*F(b)*F(k)
assert F('.785')*F('.9')>F('.35')*U
for z,k,p,b,v in [('.45','0','.47','.068','.49701'),('.45','0','.50','.0775','.53943'),
                   ('.46','0','.11','.0035','.10109'),('.46','0','.12','.0041','.11059'),
                   ('.76','.263','.58','.101','.64005'),('.76','.263','.50','.0724','.51079')]:
    z=pt(z);k,p,b,v=map(F,(k,p,b,v))
    assert co(add(z,pt(v)))[0]+k>0 and p>2*b
    slope=max(map(abs,add(dr(z,pt(v)),pt(2*k*v-p*U))))
    for w in [v,U]:
        assert rem(z,pt(w))[0]+k*w*w-p*U*w+b*U**2>(slope*U if w==v else 0),(z,p)
assert 8200-2*680-2*341-4*40-1010-3*147-4*35-4*41==4243
assert 5000-2*775-724==2726
print("PASS universal estimates")
assert 2*P**2/576<F('.03427') and 2*P/576<F('.011')
assert co(pt('2.85'))[1]+F(7,6)-2*(F('.7')*F('2.839')-F('.81'))/9<0
assert F('.46')*F(7,11)**2>F('.186')
cap,cut,trial=map(F,('.33','1.1','.03427'))
assert (F('.2726')+F('.186')-F('.399'))*cut**2>trial
assert (F('.4243')+F('.29')*cut/9-F('.399'))*cut**2>trial
# S is the Euclidean norm of the positive deviations, not their sum.
# Jensen contributes .29/4 or .29/9 to the cubic coefficient.
for q,m in [('.4126',4),('.4243',9)]:
    for x in (cap,cut):
        assert (F(q)-(F(1,3)-F('.29')/m)*x)*x*x>trial
assert trial+cap**3/3<F('.04738')
for z,d,bnd in [('.76','.27','.048'),('.47','.24','.049')]:
    for y in [pt(d),sub(pi,pt(z))]:assert rem(pt(z),y)[0]>F(bnd)
assert F('1.571')+cap+F('.186')+3*F('1.216')<2*pi[0]-F('.011')
assert cap**2*F(7,12)<F('.255')**2 and F('.767')/3>F('.255')
print("PASS repaired even-side Euclidean norm, cubic endpoints and Hessian margins")
assert 2*(1-co(pt('.186'))[1])>F('.03427')
assert C('.69')>F('.771') and C('1.03')+C('.71')/3>F('.767')
assert si(times(3,al))[0]>F('.368') and si(times(4,al))[0]>F('.481')
assert si(times(2,al))[1]<F('.249')
assert co(times(3,al))[1]<F('.94') and co(times(4,al))[1]<F('.88')
assert si(times(20,al))[0]>F('.58')
print("PASS even branch and supplemental trigonometric tests")
