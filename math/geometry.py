"""Symbolic checks of every link, seam and orbit used at sides five and seven."""
from collections import Counter
if not __debug__: raise RuntimeError("enable assertions")
def run(d):
    h=d//2
    z=(0,0,0,0)
    A=lambda n:(n,0,0,0)
    p,q,r=(0,1,0,0),(0,0,1,0),(0,0,0,1)
    def add(*u):return tuple(map(sum,zip(*u)))
    def neg(u):return tuple(-v for v in u)
    def sub(x,y):return add(x,neg(y))
    def twice(u):return add(u,u)
    def norm(u):
        v=(u[0]+d*d)%(2*d*d)-d*d
        return (v,)+u[1:]
    def angle(m,n):
        x=(m+h)%d-h;y=(n+h)%d-h
        a,b=abs(x),abs(y)
        if not a*b:t=z
        elif a==b:t=A(a*a)
        else:
            t={(1,2):p,(1,3):q,(2,3):r}[min(a,b),max(a,b)]
            if a>b:t=sub(A(2*a*b),t)
        return norm(add(neg(t) if x*y<0 else t,A(2*(m-x)*n)))
    def link(u,v):
        a,b=u;i,j=v
        assert abs(a-i)+abs(b-j)==1
        return norm(add(sub(angle(i,j),angle(a,b)),A(-2*a*(j-b))))
    def rot(u):return -u[1],u[0]
    sites=[(x,y) for x in range(d) for y in range(d)]
    edges=[(u,(u[0]+i,u[1]+j)) for u in sites for i,j in ((1,0),(0,1))]
    for u,v in edges:
        t=link(u,v)
        assert t==link(rot(u),rot(v))==neg(link(v,u))
    ab=lambda t:max(t,neg(t))
    actual=Counter(ab(link(u,v)) for u,v in edges)
    if d==5:
        all8=[A(1),p,sub(A(3),p),sub(A(4),p)]
        all4=[add(twice(p),A(2)),A(12)]
    else:
        all8=[A(1),p,q,sub(A(3),p),sub(A(4),p),sub(r,q),sub(add(A(2),p),q),sub(A(8),r),sub(A(9),r)]
        all4=[add(twice(q),A(2)),add(twice(r),A(4)),A(24)]
    assert actual==Counter([ab(t) for t in all8]*8+[ab(t) for t in all4]*4+[z]*(2*d))
    marked=set()
    groups=[[(h,h),(h+1,h)],[(h,h),(h,h-1),(h+1,h-1),(h+1,h)]]
    if d==7:groups.append([(h,h-1),(h,h-2),(h+1,h-2),(h+1,h-1)])
    for path in groups:
        for _ in range(4):
            for u,v in zip(path,path[1:]):
                key=frozenset((i%d,j%d) for i,j in (u,v))
                assert key not in marked
                marked.add(key)
            path=list(map(rot,path))
    assert len(marked)==(16 if d==5 else 28)
    for j,path in enumerate(groups):
        t=[link(u,v) for u,v in zip(path,path[1:])]
        side=all8[-1]
        assert t==[[all4[-1]],[side,all4[-2],side],[sub(r,q),all4[0],sub(r,q)]][j]
    print('PASS side',d,len(edges),'symbolic links,',len(marked),'distinct central and path edges')
if __name__=='__main__':
    run(5);run(7)
