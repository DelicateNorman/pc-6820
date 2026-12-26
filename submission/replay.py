"""Independent numerical controls. Dimensionless finite matrices are tests only."""
import numpy as np
from scipy.integrate import quad
from scipy.special import jv
from math import pi, exp, log, sinh, cosh
if not __debug__: raise RuntimeError('requires assertions')
def thermal(N,T,s):
    # Direct integral on the positive real axis, with large arguments rescaled.
    kb=1.380649e-23
    hb=6.62607015e-34/(2*pi)
    Z=1.37e16**2/5.32e13
    c=299792458
    R=1.e-6
    V=pi*R**2*1.e-7
    rho=19300.
    b=hb/(kb*T)
    y=4*R*sinh(s/2)/c/b
    def integrand(x):
        if x<.01:
            return x**4*(np.sinc(.5j*y*x/pi).real**2-1)/np.expm1(x)
        return x**4*((1-exp(-y*x))**2/(y*x)**2*exp(-(1-y)*x)-exp(-x))/(1-exp(-x))
    K=hb*Z**2*N*exp(-s*N)*(1+2*cosh(s))**2
    K/=8*pi**3*rho*c**6*R**2*(1-exp(-s*(N-2)))**2
    return K*V/b**5*quad(integrand,0,np.inf,epsrel=1.e-11)[0]
for N,T,s,v in [(8,100,4.49,.0003341244797),(14,300,2.59,.009482280017),
                (16,300,2.61,5.975669451e-5),(20,300,2.65,1.980198320e-9),
                (30,600,1.60,3.990216444e-6),(60,1000,1.04,6.671978925e-11)]:
    value=thermal(N,T,s)
    assert abs(value/v-1)<1.e-9
    print("direct Planck integral",N,T,value)

def angular(x,s,N):
    # Build the orbital sequence by direct Bessel quadrature on the polar angle.
    r=np.array([.05,.48,.82,1.])
    v=np.array([.1,.3,.2,.4])
    m=np.arange(-100,101)
    t,w=np.polynomial.legendre.leggauss(80)
    weights=jv(m[:,None,None],x*r*np.sqrt(1-t[None,:,None]**2))**2
    a=(weights@v)@(w/2)
    z=2*x*r*sinh(s/2)
    H=v@(np.sinh(z)/z)
    assert abs(a@np.exp(s*m)/H-1)<1.e-11
    rm=np.convolve(a,np.ones(3))
    d=np.abs(np.subtract.outer(np.arange(len(rm)),np.arange(len(rm))))
    lhs=np.sum((d>=N)*d*rm[:,None]*rm[None,:])
    t=2*x*sinh(s/2)
    rhs=2*N*exp(-s*N)*(1+2*cosh(s))**2/(1-exp(-s*(N-2)))**2
    rhs*=((sinh(t)/t)**2-1)*(v@r**2)
    assert lhs<=rhs*(1+1.e-12)
for N in (3,5,8,15):
    for x in (.1,1.,3.,7.):
        for s in (.5,1.,2.):
            angular(x,s,N)
print('48 Bessel envelope checks')

def model(N,twist,k):
    rings=np.array([.4,.61,.89])
    a=np.arange(N)[None,:]*2*pi/N+twist*rings[:,None]
    xy=rings[:,None]*np.exp(1j*a)
    xyz=np.stack([xy.real,xy.imag,np.zeros_like(xy)],axis=-1).reshape(-1,3)
    nv=len(xyz)
    vol=.045/nv
    # Cartesian reciprocal vacuum dyadic sampled off diagonal.
    v=xyz[:,None,:]-xyz[None,:,:]
    d=np.linalg.norm(v,axis=2)
    d[np.diag_indices(nv)]=1.
    e=v/d[:,:,None]
    P=e[:,:,:,None]*e[:,:,None,:]
    x=k*d
    g=vol*np.exp(1j*x)/(4*pi*d**3)
    G=(g*(x*x+1j*x-1))[:,:,None,None]*np.eye(3)
    G+=(g*(3-3j*x-x*x))[:,:,None,None]*P
    G[np.diag_indices(nv)]=-np.eye(3)/3
    G=G.transpose(0,2,1,3).reshape(3*nv,3*nv).real
    # Transverse plane-wave channels in co-rotating spherical frames.
    M=12*N
    a=2*pi*np.arange(M)/M
    t,w=np.polynomial.legendre.leggauss(6)
    u=t[:,None]*np.ones((1,M))
    h=np.sqrt(1-u*u)
    n=np.stack([h*np.cos(a),h*np.sin(a),u],axis=-1)
    p1=np.stack([u*np.cos(a),u*np.sin(a),-h],axis=-1)
    p2=np.stack([-np.sin(a)+0*u,np.cos(a)+0*u,0*u],axis=-1)
    pol=np.stack([p1,p2],axis=2)
    r=np.exp(-1j*k*n@xyz.T)
    B=r[:,:,None,:,None]*pol[:,:,:,None,:]
    B*=np.sqrt(k**3*vol*w*2*pi/M)[:,None,None,None,None]/(4*pi)
    m=np.rint(np.fft.fftfreq(M)*M).astype(int)
    take=abs(m)<M/2
    R=np.fft.fft(B,axis=1,norm='ortho')[:,take,:,:,:].reshape(-1,3*nv)
    m=np.broadcast_to(m[take][None,:,None],(6,take.sum(),2)).reshape(-1)
    H=R.conj().T@R
    assert np.linalg.norm(H.imag)<1.e-12
    G=G+1j*H
    D=.17
    T=np.linalg.inv((-.32-1j*D)*np.eye(3*nv)-G)
    W=D*T@T.conj().T
    total=-np.trace((R.conj().T@(m[:,None]*R))@W).real
    A=R@T@R.conj().T
    d=m[:,None]-m[None,:]
    val=np.sum(d*abs(A)**2)/2
    assert abs(total-val)<1e-13
    assert np.linalg.norm(A[d%N!=0])<1.e-12
    assert abs(np.dot(m,np.diag(A).imag))<1.e-13
    return val
for N in (3,4,5):
    v=model(N,1.4,4)
    r=model(N,-1.4,4)
    zero=model(N,0.,4)
    assert abs(v+r)<1.e-13 and abs(zero)<1.e-13 and abs(v)>1.e-10
    print("dimensionless control, N and opposite twists",N,v,r)

# Mask comparison and inverse iteration in rotation-invariant matrix systems.
# A ring of sites at each radius has three repeated angular sectors.
rng=np.random.default_rng(6820)
M=24
j=np.arange(M)
I=np.eye(M*3)
idx=np.arange(M*3)
def averaged():
    x=rng.normal(size=(3*M,3*M))
    x=x+x.T
    y=sum(x[np.ix_(p,p)] for p in [
        (idx//M)*M+(idx+a)%M for a in range(M)])
    return y/np.linalg.norm(y,2)
G=.45*averaged()+1j*.08*(I+averaged())
g=np.linalg.norm(G,2)
delta=.65
invchi=-.1-1j*delta
A=invchi*I-G
Bmod=abs(invchi)+g
q=np.sqrt(1-(delta/Bmod)**2)
def solve(mask,b):
    u=np.zeros_like(b)
    u[mask]=np.linalg.solve(A[np.ix_(mask,mask)],b[mask])
    return u
hub=idx<M
full=idx>=0
wrong=0
count=0
for m in [-3,-1,0,2]:
    b=np.kron(rng.normal(size=3)+1j*rng.normal(size=3),np.exp(2j*pi*m*j/M))
    hub_U=solve(hub,b)
    full_U=solve(full,b)
    for width in [1,3,5,7]:
        f=width/8
        mask=hub|((idx-idx//M)%8<width)
        u=solve(mask,b)
        miss=(~mask)*full_U
        direct=(A@(u-mask*full_U))[mask]
        assert np.max(abs(direct+(G@miss)[mask]))<1.e-12
        wrong+=np.linalg.norm(direct-(G@miss)[mask])>1.e-5
        for ref,frac in [(hub_U,f),(full_U,1-f)]:
            assert np.linalg.norm(u-ref)<=np.linalg.norm(b)*(1+g/delta)*np.sqrt(frac)/delta
        v=np.zeros_like(b)
        for t in range(1,80):
            v+=1j*delta/Bmod**2*(b-A@v)*mask
            assert np.linalg.norm(v-u)<np.linalg.norm(b)*q**t/delta+1.e-12
        count+=1
assert wrong==count
print("hub, slot, inverse series controls",count,"wrong signs rejected",wrong)
