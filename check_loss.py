"""Deterministic finite stress checks for loss.tex. Run with NumPy and SciPy."""
import numpy as np
from numpy.linalg import norm, eigvalsh
from scipy.optimize import brentq
from scipy.linalg import expm
from scipy.integrate import quad, solve_ivp

k = brentq(lambda t: 4*t/np.tan(t)+3*t*t-1, 1.58, 3.14)
b = (9+k**-2)/8
K = (np.sqrt(b)+np.sqrt(b-1))**2
rng = np.random.default_rng(721003)


def finite_horizons():
    for n in range(2, 8):
        I = np.eye(n)
        for _ in range(20):
            U = T = I
            for _ in range(8):
                B = np.zeros_like(I)
                for weight in rng.dirichlet(np.ones(3)):
                    V = rng.normal(size=(n,rng.integers(1,n+1)))
                    H = V @ V.T
                    H *= weight / norm(H, 2)
                    U = expm(-H) @ U
                    B += H
                T = (I-B/2) @ T
                X, Z = I-U.T@U, I-T.T@T
                E = (U-T).T @ (U-T)
                for D in (K*X-Z, K*Z-X, (b-1)*X-E, (b-1)*Z-E):
                    assert eigvalsh(D)[0] >= -1.e-11
    print("960 horizons with noncommuting pulses passed")


def extremizer(R):
    # Sample a controlled unit after the common seed. The full chain length
    # in the proof grows like delta**(-4.5), so check the local asymptotics.
    def p(s):
        return np.sin(k*s)
    def w(s):
        return k*np.cos(k*s)
    Z = quad(lambda s: w(s)**2,0,1)[0]-p(1)**2/4
    lam = np.sqrt(R*Z/(2*quad(lambda s: (3*w(s)-p(s))**2,0,1)[0]))
    def a(s):
        return lam*(3*w(s)-p(s)+3*p(s)+(np.cos(k*s)-1)/k)
    assert abs(quad(lambda s: lam*(3*w(s)-p(s))**2,0,1)[0]-(1+R)*Z)<1.e-10
    errors = []
    for delta in (.075, .05, .025):
        eps = delta**3
        start = np.array([1.,0.,0.])
        seed = np.array([delta,np.sqrt(1-delta**2),0.])
        x = start-(1-np.exp(-1))*delta*seed
        z = start-.5*delta*seed
        inv = np.linalg.inv(np.stack([x,z])[:,:2])
        def field(t):
            u = eps*(inv @ np.array([a(t),w(t)]))
            return np.r_[u, np.sqrt(1-u@u)]
        # Integrate flow and its energy, and quadrature for the discrete step.
        def rhs(t,Y):
            F = field(t)
            y = F @ Y[:3]
            return np.r_[-F*y,2*(y/eps)**2,F*w(t),w(t)**2]
        sol = solve_ivp(rhs,[0,1],np.r_[x,np.zeros(5)],method="DOP853",
                        rtol=1.e-12,atol=1.e-14)
        assert sol.success
        Y = sol.y[:,-1]
        ratio = Y[3]/(Y[7]-Y[4:7]@Y[4:7]/4)
        errors.append(abs(ratio-R))
    assert errors[-1]<2.e-4 and errors[-1]<errors[0]/30
    print("Controlled unit, target %.10f, final error %.3g" % (R,errors[-1]))


def log_rates():
    for q in (.1,.25,.5,.75,.9):
        th = 1.e-4
        A = np.array([[np.cos(th), -q*np.sin(th)],
                      [np.sin(th), q*np.cos(th)]])
        loss = 1-norm(A@A,2)**2
        actual = -np.log(max(abs(np.linalg.eigvals(A))))/loss
        target = (1+q*q)/(2*(1-q)**2)
        assert abs(actual/target-1)<2.e-5
        # Other endpoint, as length goes to infinity.
        d = 1.e-6
        assert abs(-.5*np.log1p(-d)/(2*d-d*d)-.25)<1.e-6
    flank = np.diag([np.exp(-100),1.])
    plus, minus = np.array([np.sqrt(.75),.5]),np.array([np.sqrt(.75),-.5])
    P, M = np.outer(plus,plus),np.outer(minus,minus)
    B = .5*(P+M)
    assert np.allclose(B,np.diag([.75,.25]))
    first = norm(flank @ expm(-B) @ flank[::-1,::-1],2)
    second = norm(flank @ expm(-M/2) @ expm(-P/2) @ flank[::-1,::-1],2)
    assert abs(second-(1-np.exp(-.5))**2*np.sqrt(3)/8)<1.e-12
    assert abs(first/np.exp(-100.25)-1)<1.e-12
    print("Log rate tests passed. Same Gramians, norms %.6g and %.6g"%(first,second))


def perturbations():
    # Verify the exact cancellation used to insert transverse excitation.
    for n in range(2,9):
        m = (n+1)*(n-1)
        A = rng.normal(size=(n,m))
        A[0] = 0
        W = np.zeros_like(A)
        for i in range(1,n):
            part = slice((i-1)*(n+1),i*(n+1))
            W[i,part] = np.linalg.svd(A[:,part],full_matrices=True)[2][-1]
        assert norm(A@W.T)<1.e-12
        assert norm(W@W.T-np.diag([0]+[1]*(n-1)))<1.e-12
    # Worst case for vanishing measurement errors.
    def f(t,x):
        a = np.sqrt(1+t)
        v = np.array([np.cos(a),np.sin(a)])
        return v*(-1/(2*a)-v@x)
    sol = solve_ivp(f,[0,10000],[-np.sin(1),np.cos(1)],rtol=1.e-9,
                    atol=1.e-11,method="DOP853")
    assert sol.success
    a = np.sqrt(1+sol.t)
    assert np.max(abs(sol.y-np.array([-np.sin(a),np.cos(a)])))<1.e-7
    print("Transverse construction and persistent response checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("k=%.12g K=%.12g"%(k,K))
    finite_horizons()
    extremizer(K)
    extremizer(1/K)
    log_rates()
    perturbations()
