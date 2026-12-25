"""Finite checks for Paper VII. Run with Python 3.10+, NumPy and SciPy."""
from math import pi
import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.linalg import expm, norm
from numpy.testing import assert_allclose as close


def schedules():
    """Integrate sine products and time phases exactly before truncation."""
    n = np.arange(1, 101)
    d = n[:, None] - n
    s = n[:, None] + n
    freq = d*s
    # Orthogonality of the two pieces is a congruence, with no cutoff.
    assert set((i*i-j*j) % 4 for i in range(4) for j in range(4)) == {0, 1, 3}
    for a, b, minimizer in [(1/24, 1/4, 1), (1/4, 3/4, 3)]:
        def prim(x):
            return x * (np.sinc(x*d) - np.sinc(x*s))
        space = prim(b) - prim(a)
        target = np.diag(space) / pi
        assert np.argmin(target) + 1 == minimizer
        values = []
        for m in (1, 2, 8):
            # m disjoint intervals of length 1/(2m) in period coordinates.
            h = 1/(2*m)
            time = sum(h*np.exp(-2j*pi*freq*(j/m + h/2))*np.sinc(h*freq)
                       for j in range(m))
            G = 2/pi * time * space
            if m == 2 or (m == 1 and minimizer == 3):
                close(G, np.diag(target), atol=1e-12)
            values.append(float(np.linalg.eigvalsh(G)[0]))
        assert values[2] < values[1]-0.001
        if minimizer == 1:
            assert values[0] < values[1]-0.001
        print("Spatial interval", (a, b), "minima for 1, 2, 8 pieces", values)


def windows():
    """Two independent Fourier integrals. Use Gaussians only to test identities."""
    # f and b are real Gaussians shifted off the origin, f also modulated.
    # A Gaussian is not an admissible localized observation window.
    def gauss(x, var):
        return np.exp(-x*x/(2*var))/np.sqrt(2*pi*var)
    def integrate(g):
        return quad_vec(g, -np.inf, np.inf, epsabs=1e-12, epsrel=1e-12)[0]
    a, c, r, q, p = 0.68, 0.23, 0.41, -0.36, 2.3
    def fhat(k):
        return np.exp(-1j*r*(k-p)-a*(k-p)**2/2)
    def bhat(k):
        return np.exp(-1j*q*k-c*k*k/2)
    def evolved(t, x):
        return np.exp(1j*p*x-1j*p*p*t)*gauss(x-r-2*t*p, a+2j*t)
    for k, y, t in [(1.1, 0.63, 0.37), (3.6, 1.3, -0.77), (-0.9, 0.15, -0.42)]:
        for interior in (False, True):
            tau = 1.2
            z = y+2*t*k
            heat = tau-1j*t if interior else 0
            time = -1j*tau if interior else t
            spatial = np.exp(1j*k*k*t)*integrate(
                lambda x: evolved(t, x)*np.exp(-1j*k*x)*gauss(x-z-q, c+2*heat))
            spectral = integrate(lambda l: fhat(k+l)*bhat(-l) *
                                 np.exp(1j*l*y-1j*time*l*l))/(2*pi)
            close(spatial, spectral, atol=3e-12, rtol=1e-11)
    # A nonnegative, asymmetric two-component compactly supported window.
    for tau in (0.125, 1., 10.):
        def weight(l):
            b = (0.8*np.sinc(0.25*l/pi)
                 + 0.2*np.exp(-2j*l)*np.sinc(0.75*l/pi))
            return abs(b)**2*np.exp(-2*tau*l*l)/pi
        D = quad(weight, 0, np.inf)[0]
        D1 = quad(lambda l: l*l*weight(l), 0, np.inf)[0]
        assert 0 < D1 < D/(4*tau)
    print("Moving-window signs, complex heat time and heat ratio passed")


def waves():
    """Massless Galerkin model with a kernel and noncommuting partial damping."""
    A = np.diag([0., 1e-3, 0.8, 1.9])
    a = np.eye(4) - 0.25*np.ones((4, 4))
    assert norm(A@a-a@A) > 0.1
    assert np.linalg.eigvalsh(A+a).min() > 0.1
    M = np.block([[np.zeros_like(A), np.eye(4)], [-A, -a]])
    initial = np.array([1., 2., -1., 0., -1., 2., 0., 1.])
    def fields(t):
        u, v = np.split(expm(t*M)@initial, 2)
        w = -A@u-a@v
        return np.array([u@A@u+v@v, v@A@v+w@w, v@u+0.5*u@a@u,
                         v@a@v, w@a@w, v@v-u@A@u])
    end = 20.
    delta = fields(end)-fields(0.)
    total = quad_vec(fields, 0., end, epsabs=1e-11)[0]
    close(delta[:3], [-2*total[3], -2*total[4], total[5]], atol=1e-10)
    # Continuous low-frequency shell. Use a cancellation-free slow root.
    for T in (16., 1000., 1e9):
        s = np.linspace(1., 2., 101)/T
        lam = -2*s/(1+np.sqrt(1-4*s))
        close(lam*lam+lam+s, 0., atol=1e-15)
        assert np.all(T*(s+lam**2)*np.exp(2*T*lam) >= np.exp(-8))
    print("Both dissipations, mixed energy identity and slow root passed")


def cutoff_identity():
    """Direct time integration of both sides of the velocity resolvent equation."""
    A = np.diag([0., 0.01, 1., 9.])
    a = np.eye(4) - 0.25*np.ones((4, 4))
    M = np.block([[np.zeros_like(A), np.eye(4)], [-A, -a]])
    y = np.array([2., 0., 0., 1., -1., 2., -2., 3.])
    # C^2 transition. The value and first two derivatives match at both ends.
    def step(t):
        if t >= 1:
            return 1., 0., 0.
        return (t**3*(10-15*t+6*t*t), 30*t*t*(1-t)**2, 60*t*(1-t)*(1-2*t))
    # Include zero, small frequencies, resonant frequencies, and both signs.
    freq = np.array([0., 1e-5, 0.1, -1., 3., -4.7])
    for R in (3., 13.):
        def transformed(t):
            u, v = np.split(expm(t*M) @ y, 2)
            vt = -A@u - a@v
            c, d, dd = step(min(t, R+1-t))
            if t > R:
                d = -d
            G = -c*(a@vt) + 2*d*vt + dd*v
            return np.exp(-1j*t*freq[:, None]) * np.r_[c*v, G][None, :]
        z = quad_vec(transformed, 0., R+1, points=[1., R], epsabs=1e-11,
                     epsrel=1e-11)[0]
        V, G = np.hsplit(z, 2)
        close(V@A - freq[:, None]**2*V, G, atol=2e-11, rtol=1e-10)
    print("Cutoff resolvent equation at zero and five nonzero frequencies passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    schedules()
    windows()
    waves()
    cutoff_identity()
