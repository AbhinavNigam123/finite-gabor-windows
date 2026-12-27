"""Classify the stationary correction at d=5. Exact integer interval checks."""
from finite_witness import (F, scalar, cm, I, norm2, phase, cp, cs, S, csum, plus, sub,
                            mul, div, rational, interval, check, bracket, zak, repair)
def conj(z): return z[0],sub(I(0),z[1])
def window(p):
    # p=tan(theta/2), z=exp(i theta). Positive-sign Fourier convention.
    sq=mul(p,p);den=plus(I(1),sq)
    z=(div(sub(I(1),sq),den),div(mul(I(2),p),den))
    A=phase(-12) # exp(-24 pi i/25), negate to obtain exp(pi i/25)
    W={}
    for m in range(5):
        for n in range(5):
            a=m if m<=2 else m-5
            b=n if n<=2 else n-5
            u,v=abs(a),abs(b)
            if u*v==0:w=phase(0)
            elif u==v:w=scalar(A,I(-1)) if u==1 else phase(2)
            elif u==1:w=z
            else:w=cm(phase(2),conj(z))
            if a*b<0:w=conj(w)
            if m!=a:w=cm(phase(5*n),w)
            W[m,n]=w
    return W
def adj(W):
    sites=list(W)
    B={a:{b:(I(0),I(0)) for b in sites} for a in sites}
    for (m,n),v in W.items():
        a=m,n
        for b,p in [(((m+1)%5,n),phase(5*n if m==4 else 0)),((m,(n+1)%5),phase(-m))]:
            B[a][b]=cm(conj(v),cm(p,W[b]))
            B[b][a]=conj(B[a][b])
    return B
def tor(p):
    return csum(adj(window((p,p)))[1,2].values())[1]
def solve():
    l,h=S*63//1000,S*65//1000
    assert tor(l)[0]>0>tor(h)[1]
    for step in range(100):
        m=(l+h)//2
        t=tor(m)
        if t[0]>0:l=m
        else:
            assert t[1]<0
            h=m
    assert tor(l)[0]>0>tor(h)[1]
    return l,h
def pivots(B,mode):
    sites=list(B)
    def orbit(a):
        m,n=a;items=[a]
        for i in range({'real':0,'even':1,'fourier':3}[mode]):
            m,n=(-n)%5,m
            if mode=='even':m,n=(-n)%5,m
            items.append((m,n))
        return min(items)
    # quotient x_a=x_-a or x_a=x_Ra. delete fixed origin for gauge.
    AA={a:orbit(a) for a in sites}
    if mode=='even':assert all(AA[m,n]==AA[(-m)%5,(-n)%5] for m,n in sites)
    reps=sorted(set(AA.values())-{(0,0)})
    assert len(reps)==dict(real=24,even=12,fourier=6)[mode]
    H={a:{b:(I(0),I(0)) for b in reps} for a in reps}
    for i,a in AA.items():
        r=csum(B[i].values())
        assert r[1][0]<=0<=r[1][1]
        if a not in H:continue
        H[a][a]=cp(H[a][a],(r[0],I(0)))
        for j,b in AA.items():
            if b in H:H[a][b]=cs(H[a][b],B[i][j])
    if mode=='real':
        for row in H.values():
            for k in row:row[k]=(row[k][0],I(0))
    out=[]
    for j,a in enumerate(reps):
        q=H[a][a][0]
        out.append(q)
        if q[1]<0:return out
        assert q[0]>0
        for b in reps[j+1:]:
            for c in reps[j+1:]:
                v=cm(H[b][a],H[a][c])
                H[b][c]=cs(H[b][c],(div(v[0],q),div(v[1],q)))
    return out
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    p=solve();W=window(p);B=adj(W)
    print('p',interval(p,25))
    print('stationary energy',interval(check(W),20))
    print('improvement over original',interval(sub(check(zak(bracket()[1])),check(W)),18))
    for mode in ['fourier','even','real']:
        out=pivots(B,mode)
        print(mode,len(out),'pivots. Smallest',interval(min(out),12))
        print(' '.join(interval(x,3) for x in out))
