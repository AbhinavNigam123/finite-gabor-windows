"""Independent dense 25-point check. NumPy inputs are numerical only.
No approximations here enter the formal theorem or rational certificates.
"""
import numpy as np
from math import pi
N=25
j=np.arange(N)
W=np.exp(2j*pi/N)
F=W**np.outer(j,j)/5
D=np.eye(N)-np.roll(np.eye(N),-1,axis=0)
D2=D.T@D
l,v=np.linalg.eigh(D2+(F.conj().T@D2@F).real)
g=v[:,0]*np.sign(v[0,0])
assert np.min(g)>0
# Park's coordinates: a positive exponent on the short transform.
Z=np.fft.ifft(g.reshape(5,5),axis=0)*np.sqrt(5)
p=Z/np.abs(Z)
edit=p.copy()
edit[3,1]*=(9999+200j)/10001
def cost(u):
    f=np.fft.fft(u/5,axis=0).reshape(25)/np.sqrt(5)
    basis=np.stack([np.roll(W**(5*m*j)*f,-5*k) for k in range(5) for m in range(5)])
    err=np.max(abs(basis.conj()@basis.T-np.eye(25)))
    assert err<1e-12
    return 25*(np.linalg.norm(D@f)**2+np.linalg.norm(D@F@f)**2),err
a,x=cost(p)
b,y=cost(edit)
print('lambda',l[0],'A(f)',a,'A(w)',b,'gain',a-b,'Gram errors',x,y)
assert .00460566<a-b<.00460567
assert abs(a-10.4057083351063)<1e-11
# TeX picture of the unedited phase plane with the single site circled.
print('array (paper order m,n), decreasing n by row')
for n in reversed(range(5)):
    print(' '.join('%+.8f'%np.angle(p[-n,m]) for m in range(5)))

