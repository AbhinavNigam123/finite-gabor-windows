"""Finite-side Hessian tests, combinatorial cuts and exact d=4 Schur form."""
from scalar_checks import *
upper={4:10017000,6:11881000,8:13402000,10:14657000,12:15718000,14:16632000,16:17435000,18:18149000,20:18793000,22:19377000}
def trial(d):
    # same endpoint table on the two sides, opposite signs
    a,b,c = [['.5','1/6','.075'],['.127','.067','.042']], [['.5','1/6','.047','.02'],['.17','.11','.05','.03'],['.045','.03','.02','.01']], [['.5','1/6','.043'],['.204','.118','.047'],['.079','.056','.026']]
    table=a if d==4 else b if d==6 else c
    def H(i,j):
        i%=d;j%=d
        sign=1 if (i==0 or i>d//2) else -1
        k,l=min(i-1 if i else 0,d-i),min(j,d-j)
        if i==0:k=0
        return sign*F(table[k][l]) if k<len(table) and l<len(table[k]) else F(0)
    return sum((H(i,j)-H(i+u,j+v))**2 for i in range(d) for j in range(d) for u,v in [(1,0),(0,1)])-1
def cut(d):
    w=times(F(2,d*d),pi)
    e=F(upper[d],10**6)
    cap=F('2.75' if d==4 else '2.52' if d==6 else '2.48')
    h=trial(d)
    assert co(pt(cap))[1]+h-(F('.7')*(2*pi[0]-2*w[1])-F('1.62'))/9<0
    if d<=6:
        assert 4*(F('.7')*(2*pi[0]-w[1])-F('1.08'))>e
        return
    assert co(pt('2.65'))[1]+h-2*(F('.7')*(F('2.65')-w[1])-F('.81'))/9<0
    A=2*(F('.86')*(4*pi[0]-2*w[1])-8*F('.41'))
    assert 3*A/2>e
    def C(j,extra=0):
        T=max(0,2*pi[0]*(1+extra)-w[1]*(4*j*(j+1)+2))
        b=16*j+8
        return 2*b*(1-co(pt(T/b))[1])
    gain=2*(F('.46')*(2*pi[0]+w[0]-F('2.65')*2)-2*F('.109'))
    base=A+sum(C(j) for j in range(1,d))
    assert min(gain,C(1,1)-C(1))>F('.468')
    assert base+F('.468')>e
    print('cut',d,float(base),float(e))
for d in range(4,23,2):cut(d)
for m,b,u,v in [('.86','.41','1.035','1.036'),('.46','.109','.47799','.47801')]:
    m=F(m);b=F(b)
    assert si(pt(u))[1]<m<si(pt(v))[0]
    assert 1-co(pt(u))[1]-m*F(v)>-b
    assert 1-co(pt('2.65'))[1]-m*F('2.65')>-b
assert rem(pt('.731'),pt('.069'))[0]>F('.00161')
assert rem(pt('.731'),sub(pi,pt('.731')))[0]>F('.00161')
assert co(pt('.8'))[0]>F('.69') and co(pt('1.766'))[0]>-F('.23')
assert co(pt('1.912'))[0]>-F('.34') and co(pt('1.074'))[0]>F('.46')
assert F('1.15')**2*144*(1-F('.724')**2)**5>(1+2*F('.724')**2)**2
# tangent to 1-cos at asin .724 still supports at pi
assert si(pt('.8095'))[1]<F('.724')<si(pt('.8097'))[0]
assert 1+co(pt('.8097'))[0]>F('.724')*(pi[1]-F('.8095'))
def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def tr(a):return list(zip(*a))
def solve(A,B,check=False):
    M=[list(map(F,i))+list(map(F,j)) for i,j in zip(A,B)]
    for i,row in enumerate(M):
        if check:assert row[i]>0
        M[i]=[x/row[i] for x in row]
        for j,w in enumerate(M):
            if i!=j:M[j]=[x-w[i]*y for x,y in zip(w,M[i])]
    return [r[len(M):] for r in M]
D=[];C=[]
for k in range(2):
    for i in range(16):
        j=(i+4)%16 if k==0 else 4*(i//4)+(i+1)%4
        r=[int(i==m)-int(j==m) for m in range(1,15)]+[1-k,k]
        if i==0:C.append(r)
        elif j==0:C.append([-v for v in r])
        else:D.append(r)
C=[C[i] for i in [0,2,1,3]]
V=[[1,1,0],[1,-1,0],[-1,0,1],[-1,0,-1]]
B=mm(tr(C),V)
G=mm(tr(B),solve(mm(tr(D),D),B,True))
assert G==[[F(20,7),0,0],[0,F(134,119),-F(36,119)],[0,-F(36,119),F(134,119)]]
J=mm(tr(V),[[F(w)*x for x in r] for w,r in zip(['-.34','-.34','.46','.46'],V)])
solve([[F('.69')*a+b for a,b in zip(r,s)] for r,s in zip(G,J)],[[0]]*3,True)
print('PASS small sides scalar, Hessian and cut comparisons')
