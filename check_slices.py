"""Numerical consistency checks for Paper IX. Python 3.10+ and NumPy."""
from itertools import product, combinations
import numpy as np
from numpy.testing import assert_allclose as close

pi = np.pi


def phase():
    # Delta frequencies test the exact signs. Smooth windows are replaced
    # by normalized intervals, with the same integral identities.
    rng = np.random.default_rng(260425)
    X = rng.uniform(-3, 3, (12, 2))
    a = rng.normal(size=12)+1j*rng.normal(size=12)
    nodes, weights = np.polynomial.legendre.leggauss(36)
    w, r = np.meshgrid(.3*nodes, .13*nodes)
    for _ in range(12):
        y, k = rng.normal(size=(2, 2))
        t = rng.normal()
        p = y + 2*t*k + np.stack([w, 0*w], axis=-1)
        solution = np.exp(1j*(p@X.T-(t+r[..., None])*(X*X).sum(1)))@a
        phase = np.exp(1j*((r-t)*(k@k)-w*k[0]))
        real = weights@(phase*solution)@weights/4
        coeff = (a * np.sinc(.3*(X[:, 0]-k[0])/pi)
                 * np.sinc(.13*((X*X).sum(1)-k@k)/pi))
        freq = ((X-k)**2).sum(1)
        spec = np.exp(1j*(X@y-t*freq))@coeff
        close(real, spec, atol=8e-13, rtol=1e-12)
    print("12 space-time phase and window tests passed")


def jacobian():
    # A two-sided Gaussian in energy. Quadrature directly in the normal frequency.
    x, w = np.polynomial.legendre.leggauss(480)
    for p in [0., .7, 2.]:
        for shift in [0., 3., 40.]:
            for t in [1., .3, .05]:
                upper = np.sqrt(shift+40/t)
                lam = (x+1)*upper/2
                val = upper*w@(lam*np.exp(-t*abs(p*p+lam**2-shift)))
                b = p*p-shift
                expected = np.exp(-t*b)/t if b >= 0 else (2-np.exp(t*b))/t
                # Handle the cusp by splitting the integration interval.
                if b < 0:
                    val = 0.
                    for lo,hi in [(0.,np.sqrt(-b)), (np.sqrt(-b),upper)]:
                        lam = lo+(x+1)*(hi-lo)/2
                        val += (hi-lo)*w@(lam*np.exp(-t*abs(b+lam**2)))
                close(val, expected, atol=1e-11, rtol=1e-11)
    print("27 two-branch change-of-variable tests passed")


def radial_loss():
    z, w = np.polynomial.legendre.leggauss(240)
    for d in [2,3,5]:
        values = []
        for R in [8.,16.,32.,64.]:
            # One cap centered on the outer sphere. h=1, normalized angular mass.
            theta = (z+1)*pi/2
            measure = w*np.sin(theta)**(d-2)
            mass = measure@np.exp(-8*R**2*np.sin(theta/2)**2)/measure.sum()
            values.append(mass*R**(d-1))
        assert min(values) > 0 and max(values)/min(values) < 1.02
        print("Scaled spherical cap masses", d, np.round(values, 6))


def matrices():
    # All 6^4 admissible masks on the two-dimensional side-two torus at half density.
    N, T = 2, 0.5
    p = np.array(list(product(range(-N*N,N*N+1), repeat=2)))*2*pi/N
    gaps = p[None,:,:]-p[:,None,:]
    E = (p*p).sum(1)
    diff = E[None,:]-E[:,None]
    time = T*np.exp(-.5j*T*diff)*np.sinc(T*diff/(2*pi))
    basis = np.prod(np.sinc(gaps/(2*pi*N)), axis=2)*time/N**4
    corners = np.array(list(product(range(N),repeat=2)))
    offsets = (corners+.5)/N
    cubes = np.array([[basis*np.exp(1j*(gaps@c)) for c in cell+offsets]
                      for cell in corners])
    close(cubes.sum(axis=(0,1)), np.eye(len(p))*T, atol=2e-15)
    blocks = np.array([cubes[:,i]+cubes[:,j] for i,j in combinations(range(4),2)])
    smallest = np.inf
    for mask in product(range(6), repeat=4):
        M = sum(blocks[q,i] for i,q in enumerate(mask))
        ev = np.linalg.eigvalsh(M)
        assert ev[0] > -1e-12 and ev[-1] <= T+1e-12
        if ev[0] < smallest:
            smallest, witness = ev[0], mask
    # Cross-check the minimizer with quadrature of the actual torus wave.
    M = sum(blocks[q,i] for i,q in enumerate(witness))
    _, vectors = np.linalg.eigh(M)
    coeff = vectors[:,0]
    z, w = np.polynomial.legendre.leggauss(18)
    grid = np.array(list(product(z,z)))/(2*N)
    wx = np.outer(w,w).ravel()/(2*N)**2
    tn, tw = np.polynomial.legendre.leggauss(48)
    amps = coeff[:,None]*np.exp(-1j*E[:,None]*(tn+1)*T/2)
    value = 0.
    for cell, pair in zip(corners,witness):
        for i in list(combinations(range(4),2))[pair]:
            u = np.exp(1j*((cell+offsets[i]+grid)@p.T))@amps/N
            value += wx@(np.abs(u)**2)@tw*T/2
    close(value,smallest,atol=1e-12,rtol=1e-10)
    print("1296 masks, m_2(1/2,1/2) =",smallest,"direct integral =",value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    phase()
    jacobian()
    radial_loss()
    matrices()
