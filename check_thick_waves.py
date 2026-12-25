"""Finite challenges to Paper VIII. Python 3.10+, NumPy and SciPy."""
from math import pi
import numpy as np
from numpy.testing import assert_allclose as close
from scipy.optimize import minimize
from scipy.special import roots_legendre


def caps():
    """Atomic spectral probabilities, including both edges and R < h."""
    rng = np.random.default_rng(2604)
    for d in [2, 3, 7]:
        for R in [.1, 1., 2., 7., 23.]:
            h = .7
            X = rng.normal(size=(180, d))
            X /= np.linalg.norm(X, axis=1)[:, None]
            offsets = np.r_[0., 1., rng.random(len(X)-2)] * min(R*R, 2*h*h)
            X *= np.sqrt(R*R-offsets)[:, None]
            mu = rng.random(len(X))
            mu /= mu.sum()

            def moments(k):
                psi = (offsets + ((X-k)**2).sum(axis=1))/h**2
                close(psi, (R**2+k@k-2*X@k)/h**2, atol=3e-12)
                w = mu*np.exp(-2*psi)
                return w.sum(), w

            def objective(k):
                val, w = moments(k)
                return -val, -4*(w@(X-k))/h**2

            start = max(X, key=lambda k: moments(k)[0])
            k = minimize(objective, start, method='BFGS', jac=True,
                         options={'gtol': 1e-10}).x
            val, w = moments(k)
            # Maximization is only a numerical stress test, not a certificate.
            assert val >= np.exp(-6)*h**d/((R+3*h)**d-max(0,R-3*h)**d)
            cov = ((X-k).T*w)@(X-k)/val
            assert np.linalg.eigvalsh(cov).max() <= h*h/4 + 1.e-8
            eps = h*1.e-4
            lap = sum(moments(k+v)[0]+moments(k-v)[0]-2*val
                      for v in eps*np.eye(d))/eps**2
            close(lap/val, 16*np.trace(cov)/h**4-4*d/h**2, atol=2e-5)
    print("15 cap moments, directional curvature bounds and Laplacians passed")


def boundary():
    """Periodic finite analogue. Integrate the Poisson weight between mask jumps."""
    # Shell |xi|^2 in [8,10], h=1. An asymmetric set detects reversed shifts.
    X = np.array([(i,j) for i in range(-3,4) for j in range(-3,4)
                  if 8 <= i*i+j*j <= 10])
    rng = np.random.default_rng(4327)
    a = rng.normal(size=len(X))+1j*rng.normal(size=len(X))
    a /= np.linalg.norm(a)
    k = np.array([3,1])
    v, c = 2*k, 10+k@k
    freq = c-X@v
    assert freq.min() == 0
    arcs = np.array([[.07, .29], [.52, .57], [.72,.91]])*2*pi
    nodes, weights = roots_legendre(48)
    for x in rng.uniform(0,2*pi,(11,2)):
        breaks = sorted({0.,2*pi} | {
            (x[0]-b+2*pi*j)/v[0] for j in range(v[0]+1)
            for b in arcs.ravel() if 0 < (x[0]-b+2*pi*j)/v[0] < 2*pi})
        left, right = np.array(breaks[:-1]), np.array(breaks[1:])
        t = ((right+left)[:,None]/2 + (right-left)[:,None]*nodes/2).ravel()
        w = ((right-left)[:,None]*weights/2).ravel()
        # Periodization of dt / (pi*(1+t^2)).
        w *= np.sinh(1)/(2*pi*(np.cosh(1)-np.cos(t)))
        close(w.sum(), 1., atol=2e-14, rtol=0)
        y = x-t[:,None]*v
        mask = np.logical_or.reduce([(y[:,0]%(2*pi)>l)&(y[:,0]%(2*pi)<r)
                                     for l,r in arcs])
        F = np.exp(1j*c*t)*(np.exp(1j*(y@X.T))@a)
        H = np.exp(1j*(X@x)-freq)@a
        close(w@F, H, atol=2e-12, rtol=0)
        for B in (1.001, 2., 25., 1.e7):
            assert abs(H)**2*B**(w@mask) <= w@(abs(F)**2*B**mask)+2e-11
    print("Poisson reproduction and 44 discontinuous boundary tests passed")


def costs():
    """Check the loss from the shell complement and the endpoint optimization."""
    for s in [.75, 1., 2., 3., 4., 9.]:
        for r in [0., 1., 1.1, 3., 60., 1.e5]:
            h = .2/np.log(np.e+r)
            center = max(1.,r**(4/s))
            kap = max(4/s-2,0.)
            # Stable evaluation of the symbol increment near the shell boundary.
            for delta in (h*h, -h*h):
                if center+delta < 1:
                    continue
                diff = center**(s/2)*np.expm1(s/2*np.log1p(delta/center))
                assert abs(diff)*(1+r)**kap >= h*h*s/2*2**(-abs(s/2-1))
        for beta in [1., 2., 10., 40.]:
            nu, j = 2*beta/s+2*max(4/s-2,0.), beta+4
            for logT in (100., 1000., 10000.):
                logK = (logT-j*np.log(logT))/(nu+2)
                if logK < 0:
                    continue
                close(nu*logK+j*np.log(logT)-logT,-2*logK,atol=1e-10)
                assert np.logaddexp(1.,logK) <= logT
    print("Fractional gaps and logarithmic balancing passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    caps()
    boundary()
    costs()
