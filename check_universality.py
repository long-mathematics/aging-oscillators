"""Independent diagnostics for universality.tex. No numerical proof is inferred."""
import math
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import ai_zeros, jv, yv, j0, j1
from scipy.optimize import brentq
from scipy.linalg import expm
from sympy import Matrix, totient, primefactors

pi = np.pi


def check(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def ode(fun, interval, state, **kw):
    sol = solve_ivp(fun, interval, state, method="DOP853", rtol=2e-11, atol=2e-13, **kw)
    check(sol.success, sol.message)
    return sol


def phase():
    # R=1+y. Shoot the physical bounded column, without rotating coordinates.
    for lam in [40., 250., 1250.]:
        r = brentq(lambda y: y-np.log(lam*(1+y)), 1, 30)
        def rhs(y, state):
            x, v = state
            return lam*(1+y)*np.array([v, -np.exp(-2*y)*x])
        x, v = ode(rhs, (r+25, 0), [np.exp(r/2), 0]).y[:, -1]
        shift = np.angle((x+1j*v)*np.exp(-1j*(2*lam-pi/4)))
        print("R=1+y, lambda, normalized first correction",lam,-4*r*shift/pi)
        check(abs(4*r*shift/pi+1)<0.35, "bounded-column phase")


def joint():
    # Vertical data at the reference origin, y in [0,U].
    # For R=1+y, use basis v'_j=(1+y) P_j(2y/U-1), v_j(0)=0.
    # The stiffness weight is 1/R and the mass weight is R exp(-2y).
    from numpy.polynomial.legendre import legvander
    from scipy.special import roots_legendre
    from scipy.linalg import eigvalsh
    def levels(U,N,count):
        x,w = roots_legendre(2*N+10)
        y = U*(1+x)/2
        weight = (U/2)*w*(1+y)
        P = legvander(x,N+1)
        j = np.arange(N+1)
        I = (P[:,2:]-P[:,:-2])/(2*j[1:]+1)
        I = np.column_stack((1+x,I))
        V = (1+U/2)*I[:,:N]+(U/2)*I[:,1:]*((j[:N]+1)/(2*j[:N]+1))
        V[:,1:] += (U/2)*I[:,:N-1]*(j[1:N]/(2*j[1:N]+1))
        V *= U/2
        K = P[:,:N].T@(weight[:,None]*P[:,:N])
        M = V.T@((weight*np.exp(-2*y))[:,None]*V)
        eig = eigvalsh(M,K,subset_by_index=[N-count,N-1])
        return 1/np.sqrt(eig[::-1])
    n=128
    lo,hi=levels(19,1050,n),levels(23,1240,n)
    change=np.max(abs(hi**2-lo**2))
    print("vertical spectrum, max squared scale change",change)
    check(change<2e-5, "spectral convergence")
    for idx in (0, 31, 127):
        lam=hi[idx]
        def rhs(y,w):
            x,v=w
            return lam*(1+y)*np.array([v,-np.exp(-2*y)*x])
        x,v=ode(rhs,(32.,0),[1.,0.]).y[:,-1]
        check(abs(x/v)<1e-7,"independent shooting")
    # Pure power-law followers with order 1/2. Compute the exact initial
    # angle from the physical bounded column sin(z)/z.
    # With G_1=8/pi the leading quadratic gives a constant mod 1.
    def angle(z):
        return np.arctan2(np.sin(z)/z-np.cos(z),np.sin(z))/pi
    u=angle(8*hi**2/pi)
    v=angle(2*hi**1.5)
    for i,j in [(1,0),(0,1),(1,1),(2,-3)]:
        print("phase character",i,j,abs(np.mean(np.exp(2j*pi*(i*u+j*v)))))


def moments():
    for kappa in [0, .5, 2/3, .75, .8]:
        a = 1-kappa
        nu = kappa/(2*a)
        j = brentq(lambda z: jv(nu,z), .1, 5.4)
        def p(z):
            return 2/(pi*pi*z*(jv(nu,z)**2+yv(nu,z)**2))
        if kappa == 0:
            # Include the logarithmically long tail by its exact endpoint CDF.
            z = 1e-5
            mass = quad(p, z, j)[0] + np.arctan2(jv(0,z),-yv(0,z))/pi
            moment = mass
        else:
            mass = quad(p, 0, j)[0]
            moment = quad(lambda z:p(z)*(a*z)**(2*nu), 0, j)[0]
        print("kappa, mass, negative moment",kappa,mass,moment)
        check(abs(mass-1)<2e-8, "Bessel density mass")
        if kappa == .5:
            check(abs(moment-pi/4)<1e-9, "half-order moment")


def windows():
    # Reference Z=2*lambda. For positive detuning, no large phase subtraction.
    # X and 2X are both levels. Use midpoint quadrature on each right window.
    n = np.arange(1500.,3000.)[:,None]
    t = n*pi/2
    for b in [1., 17., 10000.]:
        delta = (np.arange(512)+.5)/512 * 3/(t*t*b)
        z = 2*(t+delta)
        t0 = z*(n*pi)/(2*delta)
        z1 = 2*(t+delta)**2
        rem = (2*t*t % pi + 4*t*delta+2*delta**2) % pi
        t1 = z1*z1/rem-z1
        width = np.sum(np.mean(t0>b*t1,axis=1)*3/(t[:,0]**2*b))
        norm = width*4*t[0,0]*b
        # Simultaneous zeros in the locked case have a small positive remainder.
        z2 = z*z/pi
        rem2 = 4*n*delta+4*delta**2/pi
        locked = np.max(t0/(z2*z2/rem2-z2))
        print("b, normalized width, largest locked ratio on grid", b,norm,locked)
        check(abs(norm-1)<.08 and locked<.002, "reversal-window test")


def airy():
    # Compare scaled equations with two different right cutoffs.
    alpha = 1.5
    for Y in [80., 2000., 1e5]:
        length = (2*Y/alpha)**(1/3)
        def rhs(x, state):
            u = Y+length*x
            d, dp = 1-alpha/u, alpha/u**2
            p = ((Y/u)**(2*alpha)-d*d)/4+dp/2
            return state[1], -length*length*p*state[0]
        roots = []
        for end in (9., 13.):
            sol = ode(rhs, (end,-5), [1.,-math.sqrt(end)], events=lambda x,s:s[0])
            roots.append(sol.t_events[0][0])
        check(abs(roots[1]-roots[0])<1e-7,"right cutoff")
        print("Y, scaled critical zero, Airy limit",Y,roots[-1],ai_zeros(1)[0][0])
    check(abs(roots[-1]-ai_zeros(1)[0][0])<.1,"Airy scaling")


def transport():
    # Two disjoint noncommuting pulses followed backwards in physical s.
    A = np.array([.9,-.5])
    B = np.array([[.45,0.],[0.,-.4]])
    C = np.array([[0.,.65],[.65,.1]])
    def pulse(u,left):
        return 10*np.sin(pi*(u-left)/.2)**2 if left<u<left+.2 else 0.
    def V(u):
        return pulse(u,.08)*B+pulse(u,.4)*C
    for mu in [0., .7]:
        def averaged(u,b):
            return -1j*(V(u)@b+mu*(2*np.vdot(b,b)*b+(b@b)*b.conj())/8)
        target = ode(averaged,(1,0),np.sqrt(2/pi)*A+0j,max_step=.01).y[:,-1]
        if mu == 0:
            check(np.linalg.norm(target-expm(1j*B)@expm(1j*C)@A*np.sqrt(2/pi))<1e-8,"pulse order")
        for lam in [80., 800., 3200.]:
            r = np.log(lam)
            def rhs(s,state):
                x,v = state[:2],state[2:]
                g = np.exp(-s)
                return np.r_[v,-g*g*x*(1+mu*(x@x)/r)-2*g/r*(V(1+s/r)@x)]
            shot = ode(rhs,(20,-r),np.r_[A,0*A],max_step=.09).y[:,-1]
            phi = np.angle(j0(lam)+1j*j1(lam))
            val = (np.sqrt(lam)*shot[:2]+1j*shot[2:]/np.sqrt(lam))*np.exp(-1j*phi)
            err = np.linalg.norm(val-target)
            print("mu, lambda, 2-channel transport error",mu,lam,err)
        check(err<.12, "transport scaling")


def saddle():
    # Real-axis quadrature of the Fourier coefficient, without contour rotation.
    mp.mp.dps = 45
    for n in (15, 48, 96):
        k = 2*mp.pi*n
        f = lambda u:mp.exp(-1/u-3/(1-u))*mp.cos(k*u) if 0<u<1 else 0
        val = mp.quad(f,mp.linspace(0,1,n+1),maxdegree=6)
        norm = mp.sqrt(mp.pi)*mp.exp(-3-mp.sqrt(2*k))*k**(-mp.mpf(3)/4)
        diff = val/norm-mp.cos(mp.sqrt(2*k)+3*mp.pi/8)
        print("n, additive normalized saddle error",n,float(diff))
    check(abs(diff)<.2, "saddle phase")
    for x in [1., 5.]:
        jump = 2j*mp.quad(lambda u:mp.exp(-x*(1+u*u/2))/mp.sqrt(1+u*u/4),[0,mp.inf])
        check(abs(jump-2j*mp.besselk(0,x))<mp.mpf("1e-36"), "lateral jump")


def distribution_rank():
    for D in range(3,37):
        rows = []
        for i in range(1,D):
            row = [0]*(D-1)
            row[i-1] += 1
            row[D-i-1] += 1
            rows.append(row)
            for p in primefactors(math.gcd(i,D)):
                row = [0]*(D-1)
                row[i-1] = 1
                for j in range(p):
                    row[(i+j*D)//p-1] -= 1
                rows.append(row)
        rank = D-1-Matrix(rows).rank()
        check(2*rank<=totient(D),"odd distribution quotient")
    print("Exact relation ranks checked for denominators 3 through 36")


if __name__ == "__main__":
    for test in (phase, joint, moments, windows, airy, transport, saddle, distribution_rank):
        test()
    print("Universality checks passed")
