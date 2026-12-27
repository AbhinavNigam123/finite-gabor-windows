"""Independent numerical diagnostic of overlap, allowing an arbitrary common phase.
An eigensolve and reconstruction in ordinary floating point do not certify exact matches.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from math import pi
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from periods import run

def overlap(d):
    n=d*d
    m=n//2
    diag=4-2*np.cos(2*pi*np.arange(m+1)/n)
    diag[-1]-=1
    off=-np.ones(m); off[0]=-np.sqrt(2.)
    l,V=eigh_tridiagonal(diag,off,select='i',select_range=(0,0))
    g=V[:,0]*np.sign(V[0,0]);g[1:]/=np.sqrt(2.)
    g=np.r_[g,g[:0:-1]]
    Z=np.fft.fft(g.reshape(d,d),axis=0).T
    W=Z/np.abs(Z)
    z=run(d,field=True)
    phi=np.arange(d)*2*pi/n
    offset=np.r_[0,np.cumsum(z[0,:-1,0])]
    theta=np.c_[offset,offset[:,None]+np.cumsum(z[1,:,:-1]+phi[:,None],axis=1)]
    opt=np.exp(1j*theta)
    def links(v):
        right=np.roll(v,-1,axis=0)
        right[-1,:]*=np.exp(2j*pi*np.arange(d)/d)
        return np.array([right/v,np.roll(v,-1,axis=1)/v*np.exp(-1j*phi[:,None])])
    assert abs(links(opt)-np.exp(1j*z)).max()<1e-10
    a=links(W)
    cost=lambda L:np.sum(abs(L-1)**2)
    delta=np.angle(W/opt).ravel()
    angles=np.sort(delta)
    extended=np.r_[angles,angles+2*pi]
    def matches(tol):
        j=np.searchsorted(extended,angles+4*np.arcsin(tol/2),side="right")
        return int(np.max(j-np.arange(n)))
    torque=(a[0]-np.roll(a[0],1,axis=0)+a[1]-np.roll(a[1],1,axis=1)).imag
    gain=cost(a)-cost(links(opt))
    assert gain>0
    return d,n,matches(1e-10),matches(d**-4),matches(d**-4)/n,np.median(abs(torque))*d**4,gain
if __name__=='__main__':
    print('d,sites,max_matches_1e-10,max_matches_d^-4,fraction_d^-4,median_abs_torque_d^4,scaled_excess')
    for d in (7,9,13,17,25,33,49,65,97,129,193,257,385,513):
        print(','.join(map(str,overlap(d))),flush=True)

