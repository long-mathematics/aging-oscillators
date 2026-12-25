"""Checks for matrix-springs.tex and independent tests for universality.tex."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv, yv, gamma

from math import pi


def require(cond, reason):
    if not cond:
        raise ArithmeticError(reason)


def integrate(K, t0, t1, X, V):
    def rhs(t, w):
        x, v = w.reshape(2, 2, 2)
        return np.array([v, -K(t)@x]).ravel()
    sol = solve_ivp(rhs, (t0,t1), np.array([X,V]).ravel(), method='DOP853',
                    rtol=4e-13, atol=3e-15, dense_output=True, max_step=.02)
    require(sol.success,sol.message)
    return lambda u:sol.sol(u).reshape(2,2,2)


def multiple():
    # r=t-tau. Choose a symmetric logarithmic derivative S on r>0.
    # It is diagonal near zero and infinity, with a twist between.
    a,b=.25,1.25
    c=np.array([1.,2.])
    def K(r):
        base = np.diag(3*c/(1+c*r*r)**2)
        if r<=a or r>=b:
            return base
        arg = pi*(r-a)/(b-a)
        theta = .15*np.sin(arg)**2
        dt = .15*pi*np.sin(2*arg)/(b-a)
        O = np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
        s = 1/(r*(1+c*r*r))
        base[0,1]=base[1,0]=-dt*(s[0]-s[1])
        return O@base@O.T
    def basis(r):
        # Bounded scalar solution and its Wronskian-one partner.
        u=r/np.sqrt(r*r+1/c)
        du=(1/c)/(r*r+1/c)**1.5
        v=u*(r-1/(c*r))
        dv=du*(r-1/(c*r))+u*(1+1/(c*r*r))
        return [np.diag(g) for g in (u,du,v,dv)]
    require(np.linalg.norm(K(.4)@K(.7)-K(.7)@K(.4))>.001,"commutator")
    B,dB,_,_=basis(b)
    A,V=integrate(K,b,a,B,dB)(a)
    B0,D=integrate(K,a,0,A,V)(0)
    require(np.linalg.norm(B0)<1e-10,"double zero")
    target=np.sort(1/np.linalg.eigvalsh(D.T@D))
    print("inverse squared singular values",target)
    for h in (1e-2,1e-3,1e-4,1e-5):
        X,W=integrate(K,-h,a,np.zeros((2,2)),np.eye(2))(a)
        Y,Z=integrate(K,a,b,X,W)(b)
        B,dB,P,dP=basis(b)
        # Exact diagonal propagation after the twist. No Riccati inversion.
        C = dP@Y-P@Z
        L = B@Z-dB@Y
        def det(u):
            U,_,V,_=basis(u/h)
            return np.linalg.det(U@C+V@L)
        mid=np.mean(target)
        vals=np.array([brentq(det,.1,mid),brentq(det,mid,2.)])
        print("h and scaled returns",h,vals)
    require(np.max(abs(vals-target))<1e-7,"return constants")


def coordinate():
    eta=.5
    def K(t):
        c,s=np.cos(t),np.sin(t)
        return np.exp(-t)*(np.eye(2)+eta*np.array([[c,s],[s,-c]]))
    sol=integrate(K,60,0,np.eye(2),np.zeros((2,2)))
    times=np.arange(2,9)*pi
    vals=np.array([sol(t)[0,1,0]*np.exp(t) for t in times])
    print("scaled transverse displacements",vals)
    require(np.all(np.diff(np.sign(vals))!=0) and abs(vals[-1]+eta/2)<1e-8,"tail signs")
    # A late full launch on the same noncommuting law.
    shot=integrate(K,2,40,np.zeros((2,2)),np.eye(2))
    v=np.array([.7,-.9])
    for t in np.linspace(2.01,40,250):
        X,V=shot(t)
        require((X@v)@(V@v)>0,"radial monotonicity")
    require(np.linalg.norm(shot(40)[1]-sol(2)[0].T)<1e-10,"velocity map")


def window_sweeps():
    # Independent angular test for kappa=1/2: inverse time H^-1=z/2,
    # z uniform in (0,pi), condition u < z/2. Midpoint quadrature.
    u=(np.arange(2048)+.5)*pi/2/2048
    phase=(np.arange(1021)+.5)*pi/1021
    for sweep in (0.,.7,32.125,10000.75):
        z=(phase[:,None]+sweep*u)%pi
        integral=np.mean(2*u<z)*pi/2
        print("sweep and integral",sweep,integral)
        require(abs(integral-pi/4)<.002,"angular averaging")
    # Fast sweep with a fixed central phase. The test has exact intervals
    # between successive wraps, solved algebraically.
    for speed in (50.3,500.3,5000.3):
        m=np.arange(int(speed/2)+1)
        length=np.maximum(0,np.minimum((m+1)*pi/speed,pi/2)-m*pi/(speed-2)).sum()
        print("fixed phase, speed and width",speed,length)
        require(abs(length-pi/4)<4/speed,"fast sweep")


def arithmetic():
    # Check normalizations used in the proof, not transcendence numerically.
    for nu in [1/6,1/3,2/3,7/6,11/5]:
        x=1.3
        def data(r):
            f=gamma(1+r)*(2/x)**r
            return np.array([f*jv(r,x),f*(-x*jv(r+1,x)+(.5+r)*jv(r,x))])
        det=np.linalg.det(np.column_stack((data(nu),data(-nu))))
        require(abs(det+2*nu)<1e-10,"Wronskian normalization")
        require(abs(yv(nu,x)*np.sin(pi*nu)-(np.cos(pi*nu)*jv(nu,x)-jv(-nu,x)))<1e-10,"Y connection")
        g=lambda t: gamma(t)/gamma(1-t)
        for p in [2,3,5]:
            ratio=np.prod([g((nu+j)/p) for j in range(p)])/g(nu)
            require(abs(ratio/(p**(1-2*nu))-1)<1e-10,"distribution relation")
    print("Bessel and gamma identities passed")


if __name__=="__main__":
    multiple()
    coordinate()
    window_sweeps()
    arithmetic()
