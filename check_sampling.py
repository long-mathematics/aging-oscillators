"""Numerical diagnostics, not interval bounds. Run with Python 3.10+, NumPy and SciPy."""
import math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import gamma, j0, j1, jn_zeros, y0, roots_legendre
from scipy.linalg import eigvalsh
from numpy.polynomial.legendre import legvander

def check(test, message):
    if not test:
        raise ArithmeticError(message)

def shoot(p, lam):
    # Physical slope v; independent coordinate u=t/lambda. Differentiation
    # of (x,v) at u=0 agrees with differentiation there at fixed time.
    def rhs(u, Y):
        x, v, dx, dv, _ = Y
        y = u**p
        q = math.exp(-2*y)
        return lam*v, -lam*q*x, v+lam*dv, -q*(x+lam*dx), -2*p*y*q*x*x
    sol=solve_ivp(rhs,(40**(1/p),0.),(1.,0.,0.,0.,0.),rtol=2e-12,
                  atol=1e-15, method="DOP853", max_step=1.0)
    check(sol.success,"integration failed")
    x,v,dx,dv,integral=sol.y[:,-1]
    det = x*dv-v*dx
    check(abs(det-integral)<5e-9*integral and integral>0,"Wronskian check failed")
    return x,v,det/(x*x+v*v)

def gaussian_roots(n, N, U):
    # Neumann problem on [0,U]. Basis functions have orthonormal Legendre
    # derivatives, making stiffness the identity. Remove the constant mode
    # by subtracting each weighted mean. Mass eigenvalues are 1/lambda^2.
    x,w=roots_legendre(2*N+12)
    u=U*(x+1)/2
    w=w*(U/2)*np.exp(-2*u*u)
    P=legvander(x,N)
    j=np.arange(1,N)
    V=np.empty((x.size,N))
    V[:,0]=np.sqrt(U)*x/2
    V[:,1:]=(P[:,2:]-P[:,:-2])*np.sqrt(U/(2*j+1))/2
    V-=(w@V)/w.sum()
    V*=np.sqrt(w[:,None])
    eig=eigvalsh(V.T@V,subset_by_index=[N-n,N-1])
    return 1/np.sqrt(eig[::-1])

def stress():
    n=np.arange(1,97)
    a=gaussian_roots(len(n),640,7)
    b=gaussian_roots(len(n),840,8)
    err=np.max(abs(a*a-b*b))
    print("Gaussian resonance grid, max squared-parameter change",err)
    check(err<5e-6,"refine the spectral grid")
    for k in [0, 11, 53, 95]:
        x,v,slope=shoot(2,b[k])
        check(abs(v/x)<2e-8,"spectral and shooting roots disagree")
    # At p0=2, p1=1 the leading arithmetic progression predicts
    # exactly the same phase mod pi for every n. Use the actual roots.
    t=b*b
    phases=np.arctan2(j1(t),j0(t))
    harmonic=abs(np.mean(np.exp(2j*phases)))
    print("First 96 Gaussian resonances, follower first harmonic",harmonic)
    print("Last scaled log correction (limit -1)",(t[-1]/np.pi-4*(n[-1]+.25)**2)
          *np.log(n[-1])/n[-1])
    check(np.max(t/np.pi-4*(n+.25)**2)<0,"log correction sign")
    # At p0=1 the half-power follower phase has irrational leading
    # coefficient. Test the reference derivative separately.
    for p in [.5,1.,2.,4.]:
        for lam in [10.,80.]:
            x,v,deriv=shoot(p,lam)
            if p==1:
                check(np.allclose([x,v],[j0(lam),j1(lam)],atol=1e-10),"exact model")
            print("p, lambda, phase derivative / limiting slope",p,lam,deriv/gamma(1+1/p))

def distribution():
    start=-np.log(jn_zeros(0,1)[0])
    def density(s):
        z=np.exp(-s)
        return 2/np.pi**2/(j0(z)**2+y0(z)**2)
    for s in [-.8,0.,1.,10.,100.,500.]:
        integral=quad(density,start,s,epsabs=5e-13,epsrel=5e-13)[0]
        z=np.exp(-s)
        exact=np.arctan2(j0(z),y0(z))/np.pi
        check(abs(integral-exact)<1e-11,"density vs exact CDF")
        print("s, cumulative mass",s,integral)
    roots=jn_zeros(1,1000)
    ratios=2/(np.pi*roots*j0(roots)**2)
    check(abs(ratios[-1]-1)<5e-8,"residue check")
    print("Exponential pole ratios (n=10,100,1000)",ratios[[9,99,999]])
    # Check the leading-width conversion by quadrature.
    for m0,m1 in [(1,2),(.5,1),(.8,1.25)]:
        d=m1-m0
        coef=m0**m0/(2*m1**m1)*2**(-d)*quad(lambda u:u**d,1,2)[0]
        q=m1/m0
        # x=lambda/E^(-m0), weight (2/m0)x^(-1-1/m0).
        transformed=m0**(-1-d)*m0/(2*q**m1)*quad(
            lambda x:(2/m0)*x**(-q-1/m0),1,2**m0)[0]
        check(abs(coef-transformed)<1e-12,"change of measure")
        if (m0,m1)==(1,2):
            check(abs(coef-3/32)<1e-14,"special coefficient")
    print("Sampling checks passed.")

if __name__=="__main__":
    stress()
    distribution()
