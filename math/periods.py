"""Finite-side checks of asymptotic predictions, without a proof role.
A Fourier Poisson solve removes the linear constraint. Subsequent updates
are orthogonal projections of the sine gradient onto periodic gradients.
"""
import numpy as np
from scipy.fft import rfft2,irfft2
import math,sys
from math import pi
def run(n,field=False):
    axes=(1,2)
    f=np.fft.fftfreq(n)
    e=4*np.sin(pi*f)**2
    lap=e[:,None]+e[None,:n//2+1]
    lap[0,0]=1.
    def solve(u):
        w=rfft2(u)/lap
        w[0,0]=0.
        return irfft2(w,s=(n,n))
    def grad(u):
        return np.array([np.roll(u,-1,axis=k)-u for k in (0,1)])
    def adj(z):
        return (np.roll(z[0],1,axis=0)-z[0])+(np.roll(z[1],1,axis=1)-z[1])
    def curl(z):
        return z[0]-np.roll(z[0],-1,axis=1)+np.roll(z[1],-1,axis=0)-z[1]
    def project(z): return grad(solve(adj(z)))
    def energy(z):return (4*np.sin(.5*z)**2).sum()
    data=np.full((n,n),-2*pi/n**2)
    data[n//2,n//2]+=2*pi
    U=solve(data)
    z=np.array([U-np.roll(U,1,axis=1),np.roll(U,1,axis=0)-U])
    for k in range(180):
        residual=adj(np.sin(z))
        if np.abs(residual).max()<2e-14:break
        z-=grad(solve(residual))
    assert np.abs(curl(z)-data).max()<2e-12
    assert np.abs(residual).max()<2e-13
    assert np.max(abs(z))<pi/2 and np.max(abs(z.sum(axis=axes)))<1e-11
    if field:return z
    b=energy(z)
    C=b-2*pi*math.log(n)
    if n%2:return n,b,C,None,None,None,None,None
    s=pi/n**2
    # Solve for the correction t=s*v to the nearest uniform shift.
    v=0*z
    force=(np.cos(z)-1)*(math.sin(s)/s)
    for k in range(260):
        q=force+2*np.cos(z+s+s*v/2)*np.sin(s*v/2)/s
        if np.abs(adj(q)).max()<3e-13:break
        v-=project(q)
    assert np.abs(adj(q)).max()<5e-13
    t=s*v
    u=z+s+t
    assert np.abs(curl(u)-data).max()<2e-12
    assert abs(u.sum(axis=axes)-pi).max()<1e-10
    assert np.abs(adj(np.sin(u))).max()<2e-12
    # Compute gain without subtracting two nearly equal total energies.
    sine_err=(np.where(abs(t)<1e-4,t**3*(-1/6+t*t/120),np.sin(t)-t))
    gain=-2*np.sum(2*np.cos(z+s)*np.sin(t/2)**2+np.sin(z+s)*sine_err+s*force*t)
    chi=gain/s**2
    penalty=2*math.sin(s/2)**2*(4*n*n-b)-gain
    assert abs(energy(u)-b-penalty)<2e-11
    assert penalty>0 and gain>0
    # Quadratic response for the finite grid, independently of the shifted solve.
    w=0*z
    for k in range(300):
        q=np.cos(z)*w-(1-np.cos(z))
        if np.abs(adj(q)).max()<2e-13:break
        w-=project(q)
    assert np.abs(adj(q)).max()<5e-13
    chip=np.sum(w*(2*(1-np.cos(z))-np.cos(z)*w))
    scaled=(chi-chip)/s**2
    assert np.isfinite(scaled) and chip>0
    return n,b,C,penalty,n*n*penalty,chi,chip,scaled
if __name__=='__main__':
    print("d,b_d,b_d-2pi_log_d,even_penalty,d^2_even_penalty,gain_over_tau^2,chi_d,difference_over_tau^2",flush=True)
    for d in (7,16,25,32,49,64,127,128,255,256,511,512):
        print(','.join('' if x is None else str(x) for x in run(d)),flush=True)



